# -*- coding: utf-8 -*-
"""
PONTE_FOURIER - Teste T0 (teste leve, passa/para)

Autor da ideia e do projeto: Jayme Rodini Filho (ORCID 0009-0001-6018-1507)
Codigo escrito com Claude (Anthropic).

PERGUNTA
  O ruido gaussiano usado na criptografia de reticulados empurra o
  "diapasao" quantico (amostragem de Fourier) para a configuracao
  CONTIGUA de frequencias - a mesma que o PNP_FRAME provou ser a de
  menor sigma_min (a pior para inverter)?

MODELO DE BRINQUEDO (1 dimensao, N = 2d pontos, como no PNP_FRAME)
  - Estado quantico: gaussiana periodizada de largura sigma centrada
    num segredo s (um "ponto do pomar com ruido").
  - Segredo s escondido entre d candidatos T = {0, ..., d-1}.
  - O atacante recebe 1 copia e usa a medicao "pretty good" (PGM)
    para adivinhar s. P_acerto da PGM = quanto o diapasao "ouve".
  - Matriz de Fourier parcial: F[s, f] = exp(-2*pi*i*f*s/N),
    linhas s em T (contiguas), colunas f num conjunto B de d frequencias.
    (SUPOSICAO: e a mesma definicao do PNP_FRAME; se nao for, avisar.)

CRITERIOS (definidos ANTES de rodar). PASSA so se os 3 derem OK.
  C1 (premissa): para todo d em 3..8 e todo sigma da grade, as d
      frequencias de maior peso do espectro com ruido formam um bloco
      CONTIGUO (ciclico).
  C2 (ponte): para cada d, a correlacao de Spearman entre P_acerto(PGM)
      e o sigma_min da matriz parcial ponderada (banda com 99% da massa)
      e >= 0.90.
  C3 (o teorema importa): com pesos iguais em d frequencias, entre TODOS
      os subconjuntos B de tamanho d, o bloco contiguo da o MENOR
      sigma_min E o MENOR P_acerto(PGM) (tolerancia 1e-10).

Saidas: resultados/T0_ponte/ (CSV + figura) e linha final RESULTADO.
"""

import itertools
import sys
from pathlib import Path

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

RAIZ = Path(__file__).resolve().parent.parent
SAIDA = RAIZ / "resultados" / "T0_ponte"
SAIDA.mkdir(parents=True, exist_ok=True)

D_LISTA = list(range(3, 9))          # d = 3..8  (N = 6..16)
N_SIGMA = 14
TOL = 1e-10
LIMIAR_SPEARMAN = 0.90
MASSA_BANDA = 0.99

anomalias = []


def avisa(msg):
    anomalias.append(msg)
    print("  [ANOMALIA] " + msg)


def gaussiana_periodizada(N, sigma, s=0):
    x = np.arange(N)
    psi = np.zeros(N)
    for k in range(-20, 21):
        psi += np.exp(-np.pi * (x - s - k * N) ** 2 / sigma ** 2)
    return psi / np.linalg.norm(psi)


def espectro(N, sigma):
    psi = gaussiana_periodizada(N, sigma)
    P = np.abs(np.fft.fft(psi)) ** 2
    return P / P.sum()


def gram_por_espectro(P, T):
    N = len(P)
    f = np.arange(N)
    G = np.empty((len(T), len(T)), dtype=complex)
    for a, s in enumerate(T):
        for b, t in enumerate(T):
            G[a, b] = np.sum(P * np.exp(-2j * np.pi * f * (t - s) / N))
    return G


def gram_por_posicao(N, sigma, T):
    estados = [gaussiana_periodizada(N, sigma, s) for s in T]
    return np.array([[np.dot(u, v) for v in estados] for u in estados])


def pgm_acerto(G):
    G = (G + G.conj().T) / 2
    w, V = np.linalg.eigh(G)
    if w.min() < -1e-9:
        avisa(f"Gram com autovalor negativo {w.min():.3e}")
    w = np.clip(w, 0, None)
    raiz = (V * np.sqrt(w)) @ V.conj().T
    m = G.shape[0]
    p = float(np.sum(np.abs(np.diag(raiz)) ** 2) / m)
    if not (1 / m - 1e-9 <= p <= 1 + 1e-9):
        avisa(f"P_acerto fora de [1/m, 1]: {p}")
    return p


def matriz_parcial(N, T, B):
    T = np.asarray(T)[:, None]
    B = np.asarray(B)[None, :]
    return np.exp(-2j * np.pi * B * T / N)


def sigma_min(M):
    return float(np.linalg.svd(M, compute_uv=False).min())


def contiguo_ciclico(B, N):
    B = sorted(B)
    if len(B) in (0, N):
        return True
    saltos = sum(1 for i in range(len(B))
                 if (B[(i + 1) % len(B)] - B[i]) % N != 1)
    return saltos == 1


def spearman(a, b):
    def postos(v):
        v = np.asarray(v, dtype=float)
        ordem = np.argsort(v, kind="mergesort")
        r = np.empty(len(v))
        r[ordem] = np.arange(len(v))
        for val in np.unique(v):
            idx = np.where(v == val)[0]
            r[idx] = r[idx].mean()
        return r
    ra, rb = postos(a), postos(b)
    if ra.std() == 0 or rb.std() == 0:
        return float("nan")
    return float(np.corrcoef(ra, rb)[0, 1])


print("=" * 64)
print("PONTE_FOURIER  T0  -  Autor: Jayme Rodini Filho")
print("=" * 64)

# ---------------- C1 e C2 ----------------
linhas_c12 = ["d,N,sigma,topd_contiguo,P_acerto_PGM,sigma_min_ponderado,tam_banda99"]
c1_ok = True
c2_ok = True
rho_por_d = {}
dados_fig_b = {}

for d in D_LISTA:
    N = 2 * d
    T = list(range(d))
    sigmas = np.geomspace(0.3, 0.6 * N, N_SIGMA)
    pgms, preds = [], []
    for sg in sigmas:
        P = espectro(N, sg)
        # premissa C1: top-d frequencias (desempate estavel)
        ordem = np.argsort(-P, kind="mergesort")
        topd = sorted(ordem[:d].tolist())
        cont = contiguo_ciclico(topd, N)
        if not cont:
            c1_ok = False
        # checagem cruzada da Gram (espectro x posicao)
        G1 = gram_por_espectro(P, T)
        G2 = gram_por_posicao(N, sg, T)
        dif = np.abs(G1 - G2).max()
        if dif > 1e-8:
            avisa(f"Gram diverge entre metodos (d={d}, sigma={sg:.3f}): {dif:.2e}")
        p = pgm_acerto(G1)
        # banda com 99% da massa
        acum = np.cumsum(P[ordem])
        k = int(np.searchsorted(acum, MASSA_BANDA) + 1)
        B99 = ordem[:k]
        M = matriz_parcial(N, T, B99) * np.sqrt(P[B99])[None, :]
        smin = sigma_min(M) if k >= d else 0.0
        pgms.append(p)
        preds.append(smin)
        linhas_c12.append(f"{d},{N},{sg:.6f},{int(cont)},{p:.12f},{smin:.12f},{k}")
    rho = spearman(pgms, preds)
    rho_por_d[d] = rho
    dados_fig_b[d] = (preds, pgms)
    if not (rho >= LIMIAR_SPEARMAN):
        c2_ok = False
    print(f"d={d}  N={N}  Spearman(PGM, sigma_min) = {rho:.4f}")

(SAIDA / "c1_c2_grade.csv").write_text("\n".join(linhas_c12), encoding="utf-8")

# ---------------- C3 ----------------
linhas_c3 = ["d,N,n_subconjuntos,smin_contiguo,smin_minimo_geral,pgm_contiguo,pgm_minimo_geral,contiguo_e_min_smin,contiguo_e_min_pgm"]
c3_ok = True
dados_fig_c = None

for d in D_LISTA:
    N = 2 * d
    T = list(range(d))
    smins, pgms_all, conts = [], [], []
    for B in itertools.combinations(range(N), d):
        F = matriz_parcial(N, T, B)
        smins.append(sigma_min(F))
        G = (F @ F.conj().T) / d          # pesos iguais 1/d
        pgms_all.append(pgm_acerto(G))
        conts.append(contiguo_ciclico(B, N))
    smins = np.array(smins)
    pgms_all = np.array(pgms_all)
    conts = np.array(conts)
    s_cont = smins[conts].max()           # todos os contiguos devem ser iguais
    if smins[conts].max() - smins[conts].min() > TOL:
        avisa(f"blocos contiguos com sigma_min diferentes (d={d})")
    p_cont = pgms_all[conts].max()
    ok_s = s_cont <= smins.min() + TOL
    ok_p = p_cont <= pgms_all.min() + TOL
    if not (ok_s and ok_p):
        c3_ok = False
    print(f"d={d}  subconj={len(smins):6d}  smin_cont={s_cont:.3e} (min geral {smins.min():.3e})"
          f"  PGM_cont={p_cont:.6f} (min geral {pgms_all.min():.6f})  "
          f"{'OK' if ok_s and ok_p else 'FALHA'}")
    linhas_c3.append(f"{d},{N},{len(smins)},{s_cont:.12e},{smins.min():.12e},"
                     f"{p_cont:.12f},{pgms_all.min():.12f},{int(ok_s)},{int(ok_p)}")
    if d == D_LISTA[-1]:
        dados_fig_c = (pgms_all, p_cont, d)

(SAIDA / "c3_todos_subconjuntos.csv").write_text("\n".join(linhas_c3), encoding="utf-8")

# ---------------- Figura ----------------
fig, ax = plt.subplots(1, 3, figsize=(15, 4.5))
d_ex = 6
N_ex = 2 * d_ex
for sg in [0.5, 1.0, 2.0, 4.0]:
    P = np.fft.fftshift(espectro(N_ex, sg))
    ax[0].plot(np.arange(N_ex) - N_ex // 2, P, marker="o", label=f"sigma={sg}")
ax[0].set_title(f"(a) O que o diapasao ouve (d={d_ex}, N={N_ex})")
ax[0].set_xlabel("frequencia f (centrada)")
ax[0].set_ylabel("probabilidade")
ax[0].legend()

for d, (pr, pg) in dados_fig_b.items():
    ax[1].plot(pr, pg, marker=".", label=f"d={d}")
ax[1].set_title("(b) P_acerto(PGM) x sigma_min ponderado")
ax[1].set_xlabel("sigma_min (banda 99%)")
ax[1].set_ylabel("P_acerto da PGM")
ax[1].legend()

pg_all, p_c, d_c = dados_fig_c
ax[2].hist(pg_all, bins=60, color="0.6")
ax[2].axvline(p_c, color="red", lw=2, label="bloco contiguo")
ax[2].set_title(f"(c) Todos os conjuntos B (d={d_c})")
ax[2].set_xlabel("P_acerto da PGM (pesos iguais)")
ax[2].set_ylabel("quantidade")
ax[2].legend()

fig.suptitle("PONTE_FOURIER T0 - Jayme Rodini Filho")
fig.tight_layout()
fig.savefig(SAIDA / "t0_ponte.png", dpi=150)

# ---------------- Veredito ----------------
print("-" * 64)
print(f"C1 premissa (top-d contiguo)        : {'OK' if c1_ok else 'FALHA'}")
print(f"C2 ponte (Spearman >= {LIMIAR_SPEARMAN})          : {'OK' if c2_ok else 'FALHA'}")
print(f"C3 contiguo e o pior caso           : {'OK' if c3_ok else 'FALHA'}")
print(f"Anomalias numericas                 : {len(anomalias)}")
print(f"Arquivos em: {SAIDA}")
passou = c1_ok and c2_ok and c3_ok and not anomalias
print("RESULTADO: " + ("PASSOU" if passou else "NAO PASSOU"))
sys.exit(0 if passou else 1)
