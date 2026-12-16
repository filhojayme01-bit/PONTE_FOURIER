# -*- coding: utf-8 -*-
"""
PONTE_FOURIER - Teste T4 (degraus do perfil: hipotese H4 PRE-REGISTRADA)

Autor da ideia e do projeto: Jayme Rodini Filho (ORCID 0009-0001-6018-1507)
Codigo escrito com Claude (Anthropic).

ORIGEM DA HIPOTESE (declarada)
  No T3, DEPOIS de ver os dados (observacao exploratoria, nao pre-registrada),
  notou-se que as falhas do perfil "plato e penhasco" (d = 3) se concentravam
  quando o 2o degrau (em log) era bem menor que o 1o. A partir DESTE script a
  hipotese passa a ser testada prospectivamente, com tudo fixado abaixo.
  Formulacao: rho e testado como SEPARADOR PREDITIVO, nao como causa.

DEFINICOES (fixadas antes de rodar)
  Perfil por distancia ciclica n = |f| = min(f, N-f), N = 2d:
      log w(n) = - (delta_1 + ... + delta_n),  w(0) = 1,  todos delta > 0
  delta_1 = log(w0/w1),  delta_2 = log(w1/w2),  rho = delta_2 / delta_1
  delta_3 = tau * delta_2          (d >= 3)
  delta_4 = tau4 * delta_3         (d = 4)
  Normalizacao: os pesos no relogio de N posicoes somam 1.
  delta_1 = 0 (rho indefinido): EXCLUIDO por construcao (grade comeca em 0.05).
  Dominio declarado: soma dos deltas <= 60 (menor peso >= e^-60).
      Pontos fora sao pulados e contados.

GRADE (fixada)
  d = 3: delta_1 em {0.05, 0.1, 0.2, 0.5, 1, 2}
         rho     em geomspace(0.05, 20, 12)
         tau     em geomspace(0.05, 20, 9)
  d = 4: delta_1 em {0.1, 0.5, 2};  rho como acima;
         tau em geomspace(0.1, 10, 5);  tau4 = 1
  k = 1 decide (50 casas). k = 2, 4, 8: so double, INFORMATIVO.
  Referencia (nao entra nas taxas): familia exp(-alpha n^p), p em
  {0.5, 1, 2, 3}, alpha em {0.1, 0.5, 2}; nela rho = 2^p - 1.

CLASSIFICACAO DE CADA PERFIL (igual ao T3)
  g = min_{A nao equivalente} P_acerto(A) - P_acerto(natural)
  g < -1e-30: FALHA | |g| <= 1e-30: EMPATE (nao e falha) | g > 1e-30: OK
  double faz a triagem; arranjos a menos de 1e-7 do natural sao refeitos
  com 50 casas por classe de giro/espelho; > 1500 classes: INCONCLUSIVO
  (fica fora das taxas e e contado).

HIPOTESE H4 E CRITERIOS (fixados antes de rodar), para d = 3 e d = 4:
  H4a (associacao): taxa de FALHA com rho < 1 MAIOR que com rho > 1,
       teste exato de Fisher unilateral, p < 0.01.
  H4b (monotonia): Spearman entre o nivel de rho e a taxa de falha do
       nivel (media sobre delta_1 e tau) <= -0.70.
  RESULTADO: PASSOU se H4a e H4b valem em d = 3 E em d = 4, sem anomalias
  e com INCONCLUSIVOS <= 5% dos perfis. INCONCLUSIVO se so a ultima
  condicao falhar. Caso contrario NAO PASSOU.
  PASSOU = associacao confirmada. NAO quer dizer que rho e a causa.

CONCLUSOES INFORMADAS (as 4 possibilidades combinadas com o autor)
  1. associacao confirmada (H4a e H4b)
  2. limiar aproximado: menor nivel de rho a partir do qual TODOS os niveis
     acima tem taxa de falha <= 1%
  3. dependencia de escala: dentro de rho < 1, a taxa varia mais de 0.5
     entre niveis de delta_1 ou entre niveis de tau
  4. hipotese descartada: H4a falha em d = 3 e em d = 4

ARQUIVOS: resultados/T4_degraus/t4_perfis.csv, t4_taxas.csv, t4_degraus.png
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

mp.mp.dps = 50

RAIZ = Path(__file__).resolve().parent.parent
SAIDA = RAIZ / "resultados" / "T4_degraus"
SAIDA.mkdir(parents=True, exist_ok=True)

D_LISTA = [3, 4]
K_LISTA = [1, 2, 4, 8]
TOL_MP = mp.mpf("1e-30")
MARGEM_F = 1e-7
MAX_CLASSES = 1500
SEMENTE = 20261130

anomalias = []
rng = np.random.default_rng(SEMENTE)


def avisa(msg):
    anomalias.append(msg)
    print("  [ANOMALIA] " + msg)


# ---------------------------------------------------------------- double
PERMS = {d: np.array(list(itertools.permutations(range(2 * d)))) for d in D_LISTA}


def perfil_para_P(wdist, N):
    P = np.array([wdist[min(f, N - f)] for f in range(N)], dtype=float)
    return P / P.sum()


def gauss_f(N, sigma):
    x = np.arange(N)
    psi = np.zeros(N)
    for k in range(-40, 41):
        psi += np.exp(-np.pi * (x - k * N) ** 2 / sigma ** 2)
    psi /= np.linalg.norm(psi)
    P = np.abs(np.fft.fft(psi)) ** 2
    P = P / P.sum()
    return np.array([P[n] for n in range(N // 2 + 1)]) / P[0], P


def pgm_lote(W, d, ks):
    """P_acerto (double) de cada linha de W (arranjos), para cada k."""
    N = W.shape[1]
    C = np.fft.fft(W, axis=1)
    idx = (np.arange(d)[None, :] - np.arange(d)[:, None]) % N
    G1 = C[:, idx]
    saida = {}
    for k in ks:
        G = G1 ** k
        G = (G + np.conj(np.transpose(G, (0, 2, 1)))) / 2
        w, V = np.linalg.eigh(G)
        w = np.clip(w, 0, None)
        R = (V * np.sqrt(w)[:, None, :]) @ np.conj(np.transpose(V, (0, 2, 1)))
        diag = np.abs(np.diagonal(R, axis1=1, axis2=2)) ** 2
        saida[k] = diag.sum(axis=1) / d
    return saida


def mascara_equivalentes(W, P):
    N = len(P)
    m = np.zeros(W.shape[0], dtype=bool)
    for r in range(N):
        for s in (1, -1):
            v = P[[(s * f + r) % N for f in range(N)]]
            m |= np.all(np.abs(W - v[None, :]) <= 1e-12 * np.abs(v)[None, :], axis=1)
    return m


def chave_classe(v):
    N = len(v)
    melhores = []
    for r in range(N):
        for s in (1, -1):
            melhores.append(tuple(v[(s * f + r) % N] for f in range(N)))
    return min(melhores)


# ---------------------------------------------------------------- 50 casas
def pgm_mp(Pm, d, k):
    N = len(Pm)
    c = [mp.fsum(Pm[f] * mp.expjpi(-2 * mp.mpf(f * j) / N) for f in range(N))
         for j in range(N)]
    G = mp.matrix(d, d)
    for a in range(d):
        for b in range(d):
            G[a, b] = c[(b - a) % N] ** k
    E, Q = mp.eighe(G)
    E = [mp.re(e) for e in E]
    if min(E) < -mp.mpf("1e-40"):
        avisa(f"Gram (50 casas) com autovalor negativo {mp.nstr(min(E), 5)}")
    R = Q * mp.diag([mp.sqrt(max(e, 0)) for e in E]) * Q.transpose_conj()
    return mp.fsum(abs(R[i, i]) ** 2 for i in range(d)) / d


def gauss_mp(N, sigma):
    s2 = mp.mpf(sigma) ** 2
    psi = [mp.fsum(mp.exp(-mp.pi * (x - k * N) ** 2 / s2) for k in range(-40, 41))
           for x in range(N)]
    nr = mp.sqrt(mp.fsum(p * p for p in psi))
    psi = [p / nr for p in psi]
    P = [abs(mp.fsum(psi[x] * mp.expjpi(-2 * mp.mpf(f * x) / N) for x in range(N))) ** 2
         for f in range(N)]
    S = mp.fsum(P)
    return [p / S for p in P]


def perfil_para_Pmp(wdist_mp, N):
    P = [wdist_mp[min(f, N - f)] for f in range(N)]
    S = mp.fsum(P)
    return [p / S for p in P]


# ---------------------------------------------------------------- avaliacao
def avalia_perfil(d, P, Pm, ks, ks_mp):
    """Retorna dict k -> resultado (classe, g, rank, n_abaixo, pior_perm, precisao)."""
    perms = PERMS[d]
    W = P[perms]
    pg = pgm_lote(W, d, ks)
    eq = mascara_equivalentes(W, P)
    if not eq[0]:
        avisa("identidade nao reconhecida como equivalente ao natural")
    res = {}
    for k in ks:
        v = pg[k]
        p_nat = v[0]
        outros = np.where(~eq)[0]
        if len(outros) == 0:
            res[k] = dict(classe="EMPATE", g=0.0, n_abaixo=0, rank=1,
                          pior="-", prec="-", n_classes=0)
            continue
        i_min = outros[np.argmin(v[outros])]
        g_f = float(v[i_min] - p_nat)
        if k not in ks_mp:
            if g_f > MARGEM_F:
                cl = "OK"
            elif g_f < -MARGEM_F:
                cl = "FALHA"
            else:
                cl = "INDEFINIDO_DOUBLE"
            n_ab = int(np.sum(v[outros] < p_nat - MARGEM_F))
            res[k] = dict(classe=cl, g=g_f, n_abaixo=n_ab, rank=1 + n_ab,
                          pior=" ".join(map(str, perms[i_min])), prec="double",
                          n_classes=0)
            continue
        cand = outros[v[outros] < p_nat + MARGEM_F]
        if len(cand) == 0:
            res[k] = dict(classe="OK", g=g_f, n_abaixo=0, rank=1,
                          pior=" ".join(map(str, perms[i_min])), prec="double(>1e-7)",
                          n_classes=0)
            continue
        classes = {}
        contagem = {}
        for i in cand:
            ch = chave_classe(tuple(W[i]))
            if ch not in classes:
                classes[ch] = i
                contagem[ch] = 0
            contagem[ch] += 1
        if len(classes) > MAX_CLASSES:
            res[k] = dict(classe="INCONCLUSIVO", g=g_f, n_abaixo=-1, rank=-1,
                          pior="-", prec="-", n_classes=len(classes))
            continue
        p_nat_mp = pgm_mp(Pm, d, k)
        if abs(float(p_nat_mp) - p_nat) > 1e-6:
            avisa(f"double e 50 casas discordam no natural (d={d}, k={k})")
        g_mp, pior_i, n_ab = None, None, 0
        for ch, i in classes.items():
            p = pgm_mp([Pm[t] for t in perms[i]], d, k)
            dif = p - p_nat_mp
            if g_mp is None or dif < g_mp:
                g_mp, pior_i = dif, i
            if dif < -TOL_MP:
                n_ab += contagem[ch]
        if g_mp < -TOL_MP:
            cl = "FALHA"
        elif abs(g_mp) <= TOL_MP:
            cl = "EMPATE"
        else:
            cl = "OK"
        res[k] = dict(classe=cl, g=float(g_mp), g_txt=mp.nstr(g_mp, 6), n_abaixo=n_ab,
                      rank=1 + n_ab, pior=" ".join(map(str, perms[pior_i])),
                      prec="50_casas", n_classes=len(classes))
    return res




# ================================================================ T4
def fisher_unilateral(f_a, n_a, f_b, n_b):
    """P(X >= f_a) na hipergeometrica: chance de ver tanta falha no grupo a por acaso."""
    from math import comb
    F, M = f_a + f_b, n_a + n_b
    tot = comb(M, n_a)
    return sum(comb(F, x) * comb(M - F, n_a - x) for x in range(f_a, min(F, n_a) + 1)) / tot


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


def perfil(deltas):
    """deltas (lista de floats) -> (wdist double, wdist 50 casas)."""
    ld = np.concatenate([[0.0], -np.cumsum(deltas)])
    w = np.exp(ld)
    acc = mp.mpf(0)
    wmp = [mp.mpf(1)]
    for dl in deltas:
        acc += mp.mpf(repr(float(dl)))
        wmp.append(mp.e ** (-acc))
    return w, wmp


RHO = np.geomspace(0.05, 20, 12)
GRADE = {
    3: dict(d1=[0.05, 0.1, 0.2, 0.5, 1.0, 2.0], tau=np.geomspace(0.05, 20, 9), tau4=[None]),
    4: dict(d1=[0.1, 0.5, 2.0], tau=np.geomspace(0.1, 10, 5), tau4=[1.0]),
}

t0 = time.time()
print("=" * 78)
print("PONTE_FOURIER  T4 (degraus, H4 pre-registrada)  -  Autor: Jayme Rodini Filho")
print("=" * 78)

linhas = ["d,delta1,rho,tau,tau4,k,classe,folga_g,rank_natural,arranjos_abaixo,"
          "classes_verificadas,precisao"]
dados = {d: [] for d in D_LISTA}     # (d1, i_rho, tau, classe_k1, {k: classe})
pulados = 0
inconc = 0
total = 0
for d in D_LISTA:
    N = 2 * d
    G = GRADE[d]
    for d1 in G["d1"]:
        for ir, rho in enumerate(RHO):
            for tau in G["tau"]:
                for tau4 in G["tau4"]:
                    d2 = rho * d1
                    d3 = tau * d2
                    deltas = [d1, d2, d3] + ([tau4 * d3] if d == 4 else [])
                    if sum(deltas) > 60:
                        pulados += 1
                        continue
                    w, wmp = perfil(deltas)
                    P = perfil_para_P(w, N)
                    Pm = perfil_para_Pmp(wmp, N)
                    res = avalia_perfil(d, P, Pm, K_LISTA, [1])
                    total += 1
                    for k, r in res.items():
                        g_txt = r.get("g_txt", f"{r['g']:.6e}")
                        linhas.append(f"{d},{d1},{rho:.6f},{tau:.6f},{tau4},{k},{r['classe']},"
                                      f"{g_txt},{r['rank']},{r['n_abaixo']},{r['n_classes']},{r['prec']}")
                    if res[1]["classe"] == "INCONCLUSIVO":
                        inconc += 1
                        continue
                    dados[d].append((d1, ir, tau, res[1]["classe"],
                                     {k: res[k]["classe"] for k in K_LISTA}))
    print(f"  d={d}: {len(dados[d])} perfis validos   ({time.time() - t0:.0f} s)")

# referencia: familia exp(-alpha n^p)
ref = []
for d in D_LISTA:
    N = 2 * d
    for p in (0.5, 1.0, 2.0, 3.0):
        for alpha in (0.1, 0.5, 2.0):
            n = np.arange(d + 1)
            if alpha * d ** p > 60:
                continue
            w = np.exp(-alpha * n.astype(float) ** p)
            wmp = [mp.e ** (-mp.mpf(alpha) * mp.mpf(int(x)) ** mp.mpf(p)) for x in n]
            r = avalia_perfil(d, perfil_para_P(w, N), perfil_para_Pmp(wmp, N), [1], [1])[1]
            ref.append((d, p, alpha, 2 ** p - 1, r["classe"]))
            linhas.append(f"{d},REF_p={p}_alpha={alpha},{2 ** p - 1:.6f},-,-,1,{r['classe']},"
                          f"{r.get('g_txt', r['g'])},{r['rank']},{r['n_abaixo']},{r['n_classes']},{r['prec']}")
(SAIDA / "t4_perfis.csv").write_text("\n".join(linhas), encoding="utf-8")

# ---------------------------------------------------------------- analise
print("-" * 78)
lin_t = ["d,k,nivel_rho,rho,perfis,falhas,taxa"]
h4a, h4b, conc3, limiar = {}, {}, {}, {}
for d in D_LISTA:
    D = dados[d]
    for k in K_LISTA:
        for ir, rho in enumerate(RHO):
            sel = [x for x in D if x[1] == ir]
            f = sum(1 for x in sel if x[4][k] == "FALHA")
            lin_t.append(f"{d},{k},{ir},{rho:.6f},{len(sel)},{f},{f / max(len(sel), 1):.6f}")
    # k = 1 decide
    baixo = [x for x in D if RHO[x[1]] < 1]
    alto = [x for x in D if RHO[x[1]] > 1]
    fb = sum(x[3] == "FALHA" for x in baixo)
    fa = sum(x[3] == "FALHA" for x in alto)
    pval = fisher_unilateral(fb, len(baixo), fa, len(alto))
    h4a[d] = (fb / max(len(baixo), 1) > fa / max(len(alto), 1)) and pval < 0.01
    taxas = []
    for ir in range(len(RHO)):
        sel = [x for x in D if x[1] == ir]
        taxas.append(sum(x[3] == "FALHA" for x in sel) / max(len(sel), 1))
    sp = spearman(np.arange(len(RHO)), taxas)
    h4b[d] = sp <= -0.70
    lim = None
    for ir in range(len(RHO)):
        if all(t <= 0.01 for t in taxas[ir:]):
            lim = RHO[ir]
            break
    limiar[d] = lim
    # dependencia de escala dentro de rho < 1
    def var_por(chave):
        grupos = {}
        for x in baixo:
            grupos.setdefault(x[chave], []).append(x[3] == "FALHA")
        tx = [np.mean(v) for v in grupos.values() if v]
        return (max(tx) - min(tx)) if tx else 0.0
    v_d1, v_tau = var_por(0), var_por(2)
    conc3[d] = (v_d1 > 0.5) or (v_tau > 0.5)
    print(f"d={d}: rho<1: {fb}/{len(baixo)} falhas ({100 * fb / max(len(baixo), 1):.1f}%)"
          f" | rho>1: {fa}/{len(alto)} ({100 * fa / max(len(alto), 1):.1f}%) | Fisher p={pval:.2e}")
    print(f"      taxas por nivel de rho: " + " ".join(f"{t:.2f}" for t in taxas))
    print(f"      Spearman(nivel, taxa) = {sp:.3f}")
    print(f"      variacao da taxa (rho<1) entre delta_1: {v_d1:.2f} | entre tau: {v_tau:.2f}")
    print(f"      H4a {'OK' if h4a[d] else 'FALHA'} | H4b {'OK' if h4b[d] else 'FALHA'}"
          f" | limiar 1%: {('rho >= %.3f' % lim) if lim is not None else 'nao existe'}")
(SAIDA / "t4_taxas.csv").write_text("\n".join(lin_t), encoding="utf-8")

print("Referencia exp(-alpha n^p) (rho = 2^p - 1), k=1:")
for (d, p, a, rho, cl) in ref:
    print(f"  d={d} p={p} alpha={a}: rho={rho:.3f} -> {cl}")

# ---------------------------------------------------------------- figura
fig, ax = plt.subplots(2, 2, figsize=(13, 9))
for col, d in enumerate(D_LISTA):
    D = dados[d]
    d1s = GRADE[d]["d1"]
    M = np.full((len(d1s), len(RHO)), np.nan)
    for i, d1 in enumerate(d1s):
        for ir in range(len(RHO)):
            sel = [x for x in D if x[0] == d1 and x[1] == ir]
            if sel:
                M[i, ir] = np.mean([x[3] == "FALHA" for x in sel])
    im = ax[0, col].imshow(M, aspect="auto", origin="lower", cmap="Reds", vmin=0, vmax=1)
    ax[0, col].set_xticks(range(len(RHO)))
    ax[0, col].set_xticklabels([f"{r:.2g}" for r in RHO], rotation=60, fontsize=7)
    ax[0, col].set_yticks(range(len(d1s)))
    ax[0, col].set_yticklabels([str(x) for x in d1s])
    ax[0, col].set_xlabel("rho = delta_2 / delta_1")
    ax[0, col].set_ylabel("delta_1")
    ax[0, col].set_title(f"d={d}: taxa de falha (k=1), media sobre tau")
    fig.colorbar(im, ax=ax[0, col])
    for k in K_LISTA:
        tx = []
        for ir in range(len(RHO)):
            sel = [x for x in D if x[1] == ir]
            tx.append(np.mean([x[4][k] == "FALHA" for x in sel]) if sel else np.nan)
        ax[1, col].semilogx(RHO, tx, marker="o", label=f"k={k}" + (" (50 casas)" if k == 1 else " (double)"))
    for (dd, p, a, rho, cl) in ref:
        if dd == d:
            ax[1, col].axvline(rho, color="0.8", lw=1, zorder=0)
    ax[1, col].axvline(1, color="k", ls="--", lw=1)
    ax[1, col].set_xlabel("rho  (linhas cinza = rho da familia exp(-alpha n^p))")
    ax[1, col].set_ylabel("taxa de falha")
    ax[1, col].set_title(f"d={d}: taxa de falha por rho")
    ax[1, col].legend(fontsize=8)
fig.suptitle("PONTE_FOURIER T4 - Jayme Rodini Filho")
fig.tight_layout()
fig.savefig(SAIDA / "t4_degraus.png", dpi=150)

# ---------------------------------------------------------------- veredito
print("-" * 78)
print(f"Perfis avaliados: {total} | fora do dominio: {pulados} | INCONCLUSIVOS: {inconc}")
c1 = all(h4a[d] and h4b[d] for d in D_LISTA)
c4 = all(not h4a[d] for d in D_LISTA)
print("CONCLUSOES:")
print(f"  1. associacao confirmada (H4a e H4b em d=3 e d=4): {'SIM' if c1 else 'NAO'}")
for d in D_LISTA:
    print(f"  2. limiar aproximado d={d}: " +
          (f"rho >= {limiar[d]:.3f} -> taxa <= 1%" if limiar[d] is not None else "nao encontrado"))
print(f"  3. dependencia de escala (delta_1 ou tau pesam): " +
      ", ".join(f"d={d}: {'SIM' if conc3[d] else 'NAO'}" for d in D_LISTA))
print(f"  4. hipotese descartada (H4a falha em d=3 e d=4): {'SIM' if c4 else 'NAO'}")
print(f"Anomalias numericas: {len(anomalias)}")
print(f"Tempo: {time.time() - t0:.1f} s")
print(f"Arquivos em: {SAIDA}")
if inconc > 0.05 * max(total, 1):
    veredito = "INCONCLUSIVO"
elif c1 and not anomalias:
    veredito = "PASSOU"
else:
    veredito = "NAO PASSOU"
print("RESULTADO: " + veredito)
sys.exit(0 if veredito == "PASSOU" else 1)
