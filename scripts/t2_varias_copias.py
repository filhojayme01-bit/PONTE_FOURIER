# -*- coding: utf-8 -*-
"""
PONTE_FOURIER - Teste T2 (varias copias)

Autor da ideia e do projeto: Jayme Rodini Filho (ORCID 0009-0001-6018-1507)
Codigo escrito com Claude (Anthropic).

PERGUNTA
  No T1b o atacante recebia 1 copia do estado. Ataques reais juntam muitas.
  Com k copias, o arranjo natural do ruido gaussiano (pesos maiores juntos,
  bloco contiguo em volta de f = 0) continua sendo o PIOR para o atacante?

CONTA (por que fica barato)
  k copias do estado = |psi_s>^(x)k. A Gram vira a potencia elemento a
  elemento: G_k[a,b] = c(b-a)^k, com c = Fourier dos pesos P.
  Equivale a trocar o espectro P pela convolucao ciclica de P com ele
  mesmo k vezes: cada copia extra "espalha" a banda de frequencias.

METODO (mesmo do T1b)
  double faz a triagem; todo arranjo a menos de 1e-6 do natural e
  recalculado com 60 casas; o veredito usa SO as 60 casas (tol 1e-40).

CRITERIOS (definidos ANTES de rodar). PASSA so se todos derem OK.
  C1: para d em 3..8, k em {1, 2, 4, 8} e sigma em {N/4, N/2, N}, o arranjo
      natural tem o MENOR P_acerto entre todos os arranjos testados.
      d = 3, 4: exaustivo (verificacao completa).
      d = 5..8: 3000 aleatorios + 6 descidas por trocas para cada k
      (evidencia, NAO prova).
  C2: para cada d e k, Spearman(P_acerto, sigma_min(W_k)) >= 0.90 na grade
      de 20 sigmas (60 casas), com >= 10 pontos validos (sigma_min >= 1e-25).
      sigma_min(W_k) = raiz do menor autovalor de G_k.
  Nenhuma anomalia numerica.

INFORMATIVO (nao decide): se P_acerto do natural cresce com k.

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
SAIDA = RAIZ / "resultados" / "T2_varias_copias"
SAIDA.mkdir(parents=True, exist_ok=True)

D_LISTA = list(range(3, 9))
K_LISTA = [1, 2, 4, 8]
N_SIGMA = 20
PISO_MP = mp.mpf("1e-25")
TOL_MP = mp.mpf("1e-40")
MARGEM = 1e-6
LIMIAR = 0.90
N_ALEAT = 3000
N_DESCIDAS = 6
SEMENTE = 20261130
MAX_VERIF = 20000

anomalias = []
rng = np.random.default_rng(SEMENTE)


def avisa(msg):
    anomalias.append(msg)
    print("  [ANOMALIA] " + msg)


# ======================= double (triagem) =======================
def espectro_f(N, sigma):
    x = np.arange(N)
    psi = np.zeros(N)
    for k in range(-40, 41):
        psi += np.exp(-np.pi * (x - k * N) ** 2 / sigma ** 2)
    psi /= np.linalg.norm(psi)
    P = np.abs(np.fft.fft(psi)) ** 2
    return P / P.sum()


def idx_toeplitz(d, N):
    return (np.arange(d)[None, :] - np.arange(d)[:, None]) % N


def pgm_f(G):
    G = (G + G.conj().T) / 2
    w, V = np.linalg.eigh(G)
    w = np.clip(w, 0, None)
    raiz = (V * np.sqrt(w)) @ V.conj().T
    return float(np.sum(np.abs(np.diag(raiz)) ** 2) / G.shape[0])


def pgms_f(P, perm, d, ks):
    """P_acerto (double) do arranjo perm para cada k em ks."""
    N = len(P)
    c = np.fft.fft(P[perm])
    G1 = c[idx_toeplitz(d, N)]
    return [pgm_f(G1 ** k) for k in ks]


def descida_f(P, d, k, perm):
    N = len(P)
    atual = pgms_f(P, perm, d, [k])[0]
    melhorou = True
    while melhorou:
        melhorou = False
        for i in range(N):
            for j in range(i + 1, N):
                q = perm.copy()
                q[i], q[j] = q[j], q[i]
                v = pgms_f(P, q, d, [k])[0]
                if v < atual - 1e-13:
                    perm, atual, melhorou = q, v, True
    return atual, perm


# ======================= 60 casas =======================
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


def c_mp(P):
    N = len(P)
    return [mp.fsum(P[f] * mp.expjpi(-2 * mp.mpf(f * j) / N) for f in range(N))
            for j in range(N)]


def gram_k_mp(c, d, k):
    N = len(c)
    G = mp.matrix(d, d)
    for a in range(d):
        for b in range(d):
            G[a, b] = c[(b - a) % N] ** k
    return G


def pgm_e_lmin_mp(G):
    d = G.rows
    E, Q = mp.eighe(G)
    E = [mp.re(e) for e in E]
    if min(E) < -mp.mpf("1e-50"):
        avisa(f"Gram (60 casas) com autovalor negativo {mp.nstr(min(E), 5)}")
    R = Q * mp.diag([mp.sqrt(max(e, 0)) for e in E]) * Q.transpose_conj()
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
print("=" * 72)
print("PONTE_FOURIER  T2 (varias copias, 60 casas)  -  Autor: Jayme Rodini Filho")
print("=" * 72)

# ---------------- C1: arranjo natural e o pior, para cada k ----------------
lin1 = ["d,N,sigma,k,vantagem_nat,P_nat_mp,P_min_outros_mp,folga_mp,"
        "triados,verificados_mp,modo,natural_e_min"]
c1_ok = True
info_k = {}   # (d, sigma) -> lista de P_nat por k
fig_b = None
for d in D_LISTA:
    N = 2 * d
    natural = tuple(range(N))
    for frac in (0.25, 0.5, 1.0):
        sg = frac * N
        Pf = espectro_f(N, sg)
        Pm = espectro_mp(N, sg)
        cm_nat = c_mp(Pm)
        p_nat_f = pgms_f(Pf, np.arange(N), d, K_LISTA)
        p_nat_mp = [pgm_e_lmin_mp(gram_k_mp(cm_nat, d, k))[0] for k in K_LISTA]
        for i, k in enumerate(K_LISTA):
            if abs(float(p_nat_mp[i]) - p_nat_f[i]) > 1e-6:
                avisa(f"double e 60 casas discordam no natural (d={d}, sigma={sg}, k={k})")
        info_k[(d, sg)] = [float(p) for p in p_nat_mp]

        cand = {k: {} for k in K_LISTA}
        n_tri = {k: 0 for k in K_LISTA}
        hist_d4 = []

        def registra(perm, vals, ks):
            for v, k in zip(vals, ks):
                n_tri[k] += 1
                i = K_LISTA.index(k)
                if v < p_nat_f[i] + MARGEM:
                    cand[k][tuple(int(t) for t in perm)] = v

        if d <= 4:
            modo = "exaustivo"
            for perm in itertools.permutations(range(N)):
                perm = np.array(perm)
                vals = pgms_f(Pf, perm, d, K_LISTA)
                registra(perm, vals, K_LISTA)
                if frac == 0.5 and d == 4:
                    hist_d4.append(vals)
        else:
            modo = "busca"
            for _ in range(N_ALEAT):
                perm = rng.permutation(N)
                registra(perm, pgms_f(Pf, perm, d, K_LISTA), K_LISTA)
            for k in K_LISTA:
                for _ in range(N_DESCIDAS):
                    v, perm = descida_f(Pf, d, k, rng.permutation(N))
                    registra(perm, [v], [k])

        cache_c = {}
        for i, k in enumerate(K_LISTA):
            cand[k].pop(natural, None)
            if len(cand[k]) > MAX_VERIF:
                avisa(f"candidatos demais (d={d}, sigma={sg}, k={k}): {len(cand[k])}")
            p_min = None
            for perm in list(cand[k])[:MAX_VERIF]:
                if perm not in cache_c:
                    cache_c[perm] = c_mp([Pm[t] for t in perm])
                p, _ = pgm_e_lmin_mp(gram_k_mp(cache_c[perm], d, k))
                if p_min is None or p < p_min:
                    p_min = p
            if p_min is None:
                ok, folga, pmin_txt = True, "sem_candidatos", "-"
            else:
                ok = p_nat_mp[i] <= p_min + TOL_MP
                folga, pmin_txt = mp.nstr(p_min - p_nat_mp[i], 6), mp.nstr(p_min, 25)
            if not ok:
                c1_ok = False
            print(f"d={d} sigma={sg:5.2f} k={k}  vant={vantagem(float(p_nat_mp[i]), d):.4f}"
                  f"  triados={n_tri[k]:5d}  verif.60={len(cand[k]):4d}"
                  f"  folga={folga}  {'OK' if ok else 'FALHA'}")
            lin1.append(f"{d},{N},{sg:.4f},{k},{vantagem(float(p_nat_mp[i]), d):.15e},"
                        f"{mp.nstr(p_nat_mp[i], 25)},{pmin_txt},{folga},{n_tri[k]},"
                        f"{len(cand[k])},{modo},{int(ok)}")
        if hist_d4:
            fig_b = (np.array(hist_d4), [float(p) for p in p_nat_mp], sg)
(SAIDA / "c1_arranjos_por_k.csv").write_text("\n".join(lin1), encoding="utf-8")

# ---------------- C2: regua sigma_min(W_k) ----------------
print("-" * 72)
lin2 = ["d,N,k,sigma,P_acerto_mp,sigma_min_Wk_mp,valido"]
c2_ok = True
fig_a = {}
for d in D_LISTA:
    N = 2 * d
    sigmas = np.geomspace(0.3, 1.5 * N, N_SIGMA)
    cs = [c_mp(espectro_mp(N, sg)) for sg in sigmas]
    for k in K_LISTA:
        pg, rg = [], []
        for sg, c in zip(sigmas, cs):
            p, lmin = pgm_e_lmin_mp(gram_k_mp(c, d, k))
            smin = mp.sqrt(lmin)
            ok = smin >= PISO_MP
            lin2.append(f"{d},{N},{k},{sg:.6f},{mp.nstr(p, 30)},{mp.nstr(smin, 20)},{int(ok)}")
            if ok:
                pg.append(float(p)); rg.append(float(smin))
        rho = spearman(pg, rg) if len(pg) >= 10 else float("nan")
        if not (rho >= LIMIAR):
            c2_ok = False
        if d == 6:
            fig_a[k] = (np.array(rg), np.array([vantagem(p, d) for p in pg]))
        print(f"d={d} k={k}  validos={len(pg):2d}  Spearman={rho:.4f}")
(SAIDA / "c2_regua_por_k.csv").write_text("\n".join(lin2), encoding="utf-8")

# ---------------- Informativo: cresce com k? ----------------
print("-" * 72)
print("INFORMATIVO: P_acerto do arranjo natural por k (1, 2, 4, 8)")
nao_cresce = 0
for (d, sg), ps in info_k.items():
    cresce = all(ps[i + 1] >= ps[i] - 1e-30 for i in range(len(ps) - 1))
    if not cresce:
        nao_cresce += 1
    print(f"  d={d} sigma={sg:5.2f}: " + "  ".join(f"{p:.6f}" for p in ps)
          + ("" if cresce else "   <- nao cresce"))

# ---------------- Figura ----------------
fig, ax = plt.subplots(1, 2, figsize=(12, 4.6))
for k, (rg, va) in fig_a.items():
    ax[0].semilogx(rg, va, marker=".", label=f"k={k} copias")
ax[0].set_xlabel("sigma_min(W_k)  (escala log, 60 casas)")
ax[0].set_ylabel("vantagem do atacante")
ax[0].set_title("(a) Regua com k copias (d=6)")
ax[0].legend()
hist, pnat, sg_b = fig_b
cores = ["C0", "C1", "C2", "C3"]
for i, k in enumerate(K_LISTA):
    ax[1].hist(hist[:, i], bins=80, alpha=0.45, color=cores[i], label=f"k={k}")
    ax[1].axvline(pnat[i], color=cores[i], lw=2)
ax[1].set_xlabel("P_acerto da PGM (linha = arranjo natural)")
ax[1].set_ylabel("quantidade de arranjos")
ax[1].set_title(f"(b) Todos os arranjos, d=4, sigma={sg_b:g}")
ax[1].legend()
fig.suptitle("PONTE_FOURIER T2 - Jayme Rodini Filho")
fig.tight_layout()
fig.savefig(SAIDA / "t2_varias_copias.png", dpi=150)

# ---------------- Veredito ----------------
print("-" * 72)
print(f"C1 natural e o pior, k = 1,2,4,8       : {'OK' if c1_ok else 'FALHA'}")
print(f"C2 regua sigma_min(W_k) (>= {LIMIAR})      : {'OK' if c2_ok else 'FALHA'}")
print(f"Anomalias numericas                    : {len(anomalias)}")
print(f"Informativo: casos em que nao cresce   : {nao_cresce}")
print(f"Tempo: {time.time() - t_ini:.1f} s")
print(f"Arquivos em: {SAIDA}")
passou = c1_ok and c2_ok and not anomalias
print("RESULTADO: " + ("PASSOU" if passou else "NAO PASSOU"))
sys.exit(0 if passou else 1)
