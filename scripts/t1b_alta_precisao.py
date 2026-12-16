# -*- coding: utf-8 -*-
"""
PONTE_FOURIER - Teste T1b (ruido forte, ALTA PRECISAO)

Autor da ideia e do projeto: Jayme Rodini Filho (ORCID 0009-0001-6018-1507)
Codigo escrito com Claude (Anthropic).

POR QUE EXISTE
  O T1 (rodado so na maquina do Claude, nao versionado) deu NAO PASSOU no C3
  em 2 de 18 casos, por diferencas de ~2e-9. Diagnostico: no ruido forte,
  autovalores da matriz de Gram caem a ~1e-16 (limite do double) e a raiz
  quadrada amplifica o erro para ~1e-8. A tolerancia do T1 (1e-10) era mais
  fina que a precisao do metodo. Erro de projeto do teste, nao da fisica.

O QUE MUDA (regra fixada ANTES de rodar)
  - C1/C2: TODA a grade e calculada com 60 casas decimais (mpmath).
    Regua: sigma_min(W) = raiz do menor autovalor de G = W W^*.
    Piso de validade: sigma_min(W) >= 1e-25 (bem acima do limite de 60 casas).
  - C3: o double so faz a TRIAGEM. Todo arranjo com P_acerto(double) menor que
    P_natural(double) + 1e-6 e recalculado com 60 casas. O veredito do C3 usa
    SO os valores de 60 casas, com tolerancia 1e-40.
  - Sanidade: double e 60 casas do arranjo natural devem concordar em 1e-6.

CRITERIOS (iguais ao T1). PASSA so se todos derem OK.
  C1: para cada d em 3..8, Spearman(P_acerto, sigma_min(W)) >= 0.90,
      com >= 10 pontos validos.
  C2: o mesmo so no ruido forte (vantagem < 0.5), com >= 6 pontos validos.
  C3: para cada d e sigma em {N/4, N/2, N}, o arranjo natural do ruido tem o
      MENOR P_acerto entre todos os arranjos testados.
      d = 3, 4: exaustivo (verificacao completa).
      d = 5..8: 3000 aleatorios + 8 descidas por trocas (evidencia, NAO prova).
  Nenhuma anomalia.

vantagem = (P_acerto - 1/d) / (1 - 1/d)   (0 = chute puro, 1 = acerta sempre)
"""

import itertools
import sys
import time
from pathlib import Path

import numpy as np
import mpmath as mp
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

mp.mp.dps = 60

RAIZ = Path(__file__).resolve().parent.parent
SAIDA = RAIZ / "resultados" / "T1b_alta_precisao"
SAIDA.mkdir(parents=True, exist_ok=True)

D_LISTA = list(range(3, 9))
N_SIGMA = 20
PISO_MP = mp.mpf("1e-25")
TOL_MP = mp.mpf("1e-40")
MARGEM_TRIAGEM = 1e-6
LIMIAR = 0.90
N_ALEAT = 3000
N_DESCIDAS = 8
SEMENTE = 20261130
MAX_VERIF = 20000

anomalias = []
rng = np.random.default_rng(SEMENTE)


def avisa(msg):
    anomalias.append(msg)
    print("  [ANOMALIA] " + msg)


# ======================= versao double (triagem) =======================
def espectro_f(N, sigma):
    x = np.arange(N)
    psi = np.zeros(N)
    for k in range(-40, 41):
        psi += np.exp(-np.pi * (x - k * N) ** 2 / sigma ** 2)
    psi /= np.linalg.norm(psi)
    P = np.abs(np.fft.fft(psi)) ** 2
    return P / P.sum()


def gram_f(P, d):
    N = len(P)
    c = np.fft.fft(P)
    idx = (np.arange(d)[None, :] - np.arange(d)[:, None]) % N
    return c[idx]


def pgm_f(G):
    G = (G + G.conj().T) / 2
    w, V = np.linalg.eigh(G)
    w = np.clip(w, 0, None)
    raiz = (V * np.sqrt(w)) @ V.conj().T
    return float(np.sum(np.abs(np.diag(raiz)) ** 2) / G.shape[0])


def pgm_arranjo_f(P, perm, d):
    return pgm_f(gram_f(P[perm], d))


def descida_f(P, d, perm):
    N = len(P)
    atual = pgm_arranjo_f(P, perm, d)
    melhorou = True
    while melhorou:
        melhorou = False
        for i in range(N):
            for j in range(i + 1, N):
                q = perm.copy()
                q[i], q[j] = q[j], q[i]
                v = pgm_arranjo_f(P, q, d)
                if v < atual - 1e-13:
                    perm, atual, melhorou = q, v, True
    return atual, perm


# ======================= versao 60 casas =======================
def espectro_mp(N, sigma):
    s2 = mp.mpf(sigma) ** 2
    psi = []
    for x in range(N):
        v = mp.mpf(0)
        for k in range(-40, 41):
            v += mp.exp(-mp.pi * (x - k * N) ** 2 / s2)
        psi.append(v)
    nr = mp.sqrt(mp.fsum(p * p for p in psi))
    psi = [p / nr for p in psi]
    P = []
    for f in range(N):
        a = mp.fsum(psi[x] * mp.expjpi(-2 * mp.mpf(f * x) / N) for x in range(N))
        P.append(abs(a) ** 2)
    s = mp.fsum(P)
    return [p / s for p in P]


def gram_mp(P, d):
    N = len(P)
    c = [mp.fsum(P[f] * mp.expjpi(-2 * mp.mpf(f * k) / N) for f in range(N))
         for k in range(N)]
    G = mp.matrix(d, d)
    for a in range(d):
        for b in range(d):
            G[a, b] = c[(b - a) % N]
    return G


def pgm_e_lmin_mp(G):
    d = G.rows
    E, Q = mp.eighe(G)
    E = [mp.re(e) for e in E]
    if min(E) < -mp.mpf("1e-50"):
        avisa(f"Gram (60 casas) com autovalor negativo {mp.nstr(min(E), 5)}")
    raizes = [mp.sqrt(max(e, 0)) for e in E]
    R = Q * mp.diag(raizes) * Q.transpose_conj()
    p = mp.fsum(abs(R[i, i]) ** 2 for i in range(d)) / d
    if not (mp.mpf(1) / d - mp.mpf("1e-30") <= p <= 1 + mp.mpf("1e-30")):
        avisa(f"P_acerto (60 casas) fora de [1/d,1]: {mp.nstr(p, 10)}")
    return p, max(min(E), mp.mpf(0))


# ======================= utilidades =======================
def vantagem(p, d):
    return (p - 1.0 / d) / (1 - 1.0 / d)


def spearman(a, b):
    def postos(v):
        v = np.array([float(f"{x:.10g}") for x in v])
        ordem = np.argsort(v, kind="mergesort")
        r = np.empty(len(v))
        r[ordem] = np.arange(len(v))
        for val in np.unique(v):
            i = np.where(v == val)[0]
            r[i] = r[i].mean()
        return r
    ra, rb = postos(a), postos(b)
    if ra.std() == 0 or rb.std() == 0:
        return float("nan")
    return float(np.corrcoef(ra, rb)[0, 1])


t_ini = time.time()
print("=" * 70)
print("PONTE_FOURIER  T1b (ruido forte, 60 casas)  -  Autor: Jayme Rodini Filho")
print("=" * 70)

# ---------------- C1 e C2 (tudo em 60 casas) ----------------
lin = ["d,N,sigma,P_acerto_mp,vantagem,sigma_min_W_mp,valido"]
c1_ok = c2_ok = True
fig_a = {}
for d in D_LISTA:
    N = 2 * d
    sigmas = np.geomspace(0.3, 1.5 * N, N_SIGMA)
    pg, rg, va = [], [], []
    for sg in sigmas:
        Pm = espectro_mp(N, sg)
        p, lmin = pgm_e_lmin_mp(gram_mp(Pm, d))
        smin = mp.sqrt(lmin)
        ok = smin >= PISO_MP
        lin.append(f"{d},{N},{sg:.6f},{mp.nstr(p, 30)},{vantagem(float(p), d):.15e},"
                   f"{mp.nstr(smin, 20)},{int(ok)}")
        if ok:
            pg.append(float(p)); rg.append(float(smin)); va.append(vantagem(float(p), d))
    pg, rg, va = map(np.array, (pg, rg, va))
    rho1 = spearman(pg, rg) if len(pg) >= 10 else float("nan")
    forte = va < 0.5
    rho2 = spearman(pg[forte], rg[forte]) if forte.sum() >= 6 else float("nan")
    if not (rho1 >= LIMIAR):
        c1_ok = False
    if not (rho2 >= LIMIAR):
        c2_ok = False
    fig_a[d] = (rg, va)
    print(f"d={d} N={N:2d}  validos={len(pg):2d} (excluidos: {N_SIGMA - len(pg)})"
          f"  Spearman total={rho1:.4f}  ruido forte={rho2:.4f} ({int(forte.sum())} pts)")
(SAIDA / "c1_c2_grade_mp.csv").write_text("\n".join(lin), encoding="utf-8")

# ---------------- C3 (triagem double + veredito 60 casas) ----------------
print("-" * 70)
lin3 = ["d,N,sigma,vantagem_nat,P_nat_mp,P_min_outros_mp,folga_mp,"
        "arranjos_triados,verificados_mp,modo,natural_e_min"]
c3_ok = True
fig_b = None
for d in D_LISTA:
    N = 2 * d
    for frac in (0.25, 0.5, 1.0):
        sg = frac * N
        Pf = espectro_f(N, sg)
        Pm = espectro_mp(N, sg)
        p_nat_f = pgm_f(gram_f(Pf, d))
        p_nat_mp, _ = pgm_e_lmin_mp(gram_mp(Pm, d))
        if abs(float(p_nat_mp) - p_nat_f) > 1e-6:
            avisa(f"double e 60 casas discordam no natural (d={d}, sigma={sg}): "
                  f"{p_nat_f} vs {mp.nstr(p_nat_mp, 15)}")

        candidatos = {}
        valores_f = []

        def registra(perm, v):
            valores_f.append(v)
            if v < p_nat_f + MARGEM_TRIAGEM:
                candidatos[tuple(int(i) for i in perm)] = v

        if d <= 4:
            modo = "exaustivo"
            for perm in itertools.permutations(range(N)):
                perm = np.array(perm)
                registra(perm, pgm_arranjo_f(Pf, perm, d))
        else:
            modo = "busca"
            for _ in range(N_ALEAT):
                perm = rng.permutation(N)
                registra(perm, pgm_arranjo_f(Pf, perm, d))
            for _ in range(N_DESCIDAS):
                v, perm = descida_f(Pf, d, rng.permutation(N))
                registra(perm, v)

        natural = tuple(range(N))
        candidatos.pop(natural, None)
        if len(candidatos) > MAX_VERIF:
            avisa(f"candidatos demais para 60 casas (d={d}, sigma={sg}): {len(candidatos)}")
        p_min_mp = None
        for perm in list(candidatos)[:MAX_VERIF]:
            p, _ = pgm_e_lmin_mp(gram_mp([Pm[i] for i in perm], d))
            if p_min_mp is None or p < p_min_mp:
                p_min_mp = p
        if p_min_mp is None:
            ok = True
            folga = "sem_candidatos"
            pmin_txt = "-"
        else:
            ok = p_nat_mp <= p_min_mp + TOL_MP
            folga = mp.nstr(p_min_mp - p_nat_mp, 6)
            pmin_txt = mp.nstr(p_min_mp, 25)
        if not ok:
            c3_ok = False
        print(f"d={d} sigma={sg:5.2f}  vant={vantagem(float(p_nat_mp), d):.4f}"
              f"  triados={len(valores_f):5d}  verif. 60 casas={len(candidatos):4d}"
              f"  folga(outro-natural)={folga}  {'OK' if ok else 'FALHA'}")
        lin3.append(f"{d},{N},{sg:.4f},{vantagem(float(p_nat_mp), d):.15e},"
                    f"{mp.nstr(p_nat_mp, 25)},{pmin_txt},{folga},{len(valores_f)},"
                    f"{len(candidatos)},{modo},{int(ok)}")
        if d == 4 and frac == 0.5:
            fig_b = (np.array(valores_f), float(p_nat_mp), d, sg)
(SAIDA / "c3_arranjos_mp.csv").write_text("\n".join(lin3), encoding="utf-8")

# ---------------- Figura ----------------
fig, ax = plt.subplots(1, 2, figsize=(12, 4.6))
for d, (rg, va) in fig_a.items():
    ax[0].semilogx(rg, va, marker=".", label=f"d={d}")
ax[0].axhline(0.5, color="0.5", ls="--", lw=1)
ax[0].set_xlabel("sigma_min(W)  (escala log, 60 casas)")
ax[0].set_ylabel("vantagem do atacante")
ax[0].set_title("(a) Regua nova; abaixo da linha = ruido forte")
ax[0].legend()
vals, p_nat, d_b, sg_b = fig_b
ax[1].hist(vals, bins=80, color="0.6")
ax[1].axvline(p_nat, color="red", lw=2, label="arranjo natural do ruido")
ax[1].set_xlabel("P_acerto da PGM")
ax[1].set_ylabel("quantidade de arranjos")
ax[1].set_title(f"(b) Todos os arranjos dos pesos (d={d_b}, sigma={sg_b:g})")
ax[1].legend()
fig.suptitle("PONTE_FOURIER T1b - Jayme Rodini Filho")
fig.tight_layout()
fig.savefig(SAIDA / "t1b_alta_precisao.png", dpi=150)

# ---------------- Veredito ----------------
print("-" * 70)
print(f"C1 regua W, grade toda (>= {LIMIAR})      : {'OK' if c1_ok else 'FALHA'}")
print(f"C2 regua W, ruido forte (>= {LIMIAR})     : {'OK' if c2_ok else 'FALHA'}")
print(f"C3 arranjo natural e o pior caso      : {'OK' if c3_ok else 'FALHA'}")
print(f"Anomalias numericas                   : {len(anomalias)}")
print(f"Tempo: {time.time() - t_ini:.1f} s")
print(f"Arquivos em: {SAIDA}")
passou = c1_ok and c2_ok and c3_ok and not anomalias
print("RESULTADO: " + ("PASSOU" if passou else "NAO PASSOU"))
sys.exit(0 if passou else 1)
