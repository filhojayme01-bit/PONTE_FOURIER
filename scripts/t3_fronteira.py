# -*- coding: utf-8 -*-
"""
PONTE_FOURIER - Teste T3 (mapa da fronteira: quais formatos de peso)

Autor da ideia e do projeto: Jayme Rodini Filho (ORCID 0009-0001-6018-1507)
Codigo escrito com Claude (Anthropic).

CONTEXTO
  Contas EXPLORATORIAS (nao pre-registradas, feitas pelo Claude em 30/11/2026)
  mostraram que em d = 3 o "arranjo natural e o pior caso" NAO e consequencia
  geral da desigualdade de rearranjo: falha para pesos decrescentes genericos
  e ate para alguns log-concavos ("plato e penhasco"). A gaussiana e a familia
  e^(-alpha |f|^p), 1 <= p <= 3, nao falharam. O registro dessas contas e
  gravado por este script em resultados/T3_exploratorio/ (NAO PRE-REGISTRADO).

PERGUNTA DO T3
  Para quais formatos de peso o arranjo natural minimiza P_acerto (PGM) entre
  TODAS as permutacoes? Objetivo principal: localizar a FRONTEIRA.

DEFINICOES (fixadas antes de rodar)
  - Perfil: pesos por distancia ciclica |f| = min(f, N-f), N = 2d,
    w(0) >= w(1) >= ... >= w(d), normalizados para somar 1 no relogio.
  - Arranjo natural: cada frequencia f recebe w(|f|) (bloco simetrico
    decrescente em volta de f = 0). E a permutacao identidade.
  - Arranjos equivalentes ao natural (giro e espelho do relogio, e trocas
    entre pesos iguais) NAO contam como outro arranjo.
  - FOLGA (com sinal):  g = min_{A nao equivalente} P_acerto(A) - P_acerto(natural)
        g > +1e-30  -> natural estritamente pior para o atacante (OK)
        |g| <= 1e-30 -> EMPATE estrutural (OK, mas registrado)
        g < -1e-30  -> FALHA (contraexemplo)
  - Precisao: double faz a triagem de TODOS os arranjos. Todo arranjo com
    P_acerto(double) < P_natural(double) + 1e-7 (margem 50x maior que o erro
    do double visto no T1) e recalculado com 50 casas, por classe de giro/
    espelho. Acima de 1500 classes a verificar: caso INCONCLUSIVO.
    50 casas so em k = 1 (todas as familias) e em todos os k na gaussiana.
    Nos demais (familias com k > 1) o valor e so double: informativo.
  - Rank do natural = 1 + numero de arranjos com P_acerto estritamente menor.

FAMILIAS (todas exaustivas: d = 3 -> 720 arranjos; d = 4 -> 40320)
  G : gaussiana periodizada (a do T0-T2), sigma em geomspace(0.3, 2N, 30).
  F1: w(n) = exp(-alpha n^p), p em {0.5, 0.75, ..., 4.0},
      alpha em geomspace(0.02, 5, 20). DOMINIO DECLARADO: alpha*d^p <= 60
      (menor peso >= e^-60); pontos fora sao pulados e contados.
      REFINO (regra fixa): entre dois vizinhos da grade (em p ou em alpha)
      com classificacao diferente em k = 1, inserir 4 pontos intermediarios.
  F2: "plato e penhasco" / perfis decrescentes gerais.
      d = 3: grade completa w = (1, a, b, e), 1 >= a >= b >= e >= 0.05,
             passo 0.05 em a, b, e.
      d = 4: 500 perfis aleatorios decrescentes (semente fixa), w(0) = 1.

HIPOTESES E RESULTADO (fixados antes de rodar)
  H1: gaussiana, d = 3 e 4, k = 1, 2, 4, 8: zero FALHAS (50 casas).
  H2: F1 com 1 <= p <= 3 (incluindo refino), d = 3 e 4, k = 1: zero FALHAS.
  H3 (controle): F2 em d = 3, k = 1: EXISTE pelo menos uma FALHA.
  RESULTADO: PASSOU se H1, H2, H3 valem, sem anomalias e sem INCONCLUSIVO
  dentro dos dominios de H1/H2. Se houver INCONCLUSIVO la: INCONCLUSIVO.
  Caso contrario: NAO PASSOU.

INFORMATIVO (nao decide): separadores candidatos, avaliados em k = 1:
  LC  = log-concavo (PF2): w(n)^2 >= w(n-1) w(n+1)
  PF3 = todos os menores 3x3 da matriz de Toeplitz da sequencia de dois lados
        (..., w(1), w(0), w(1), ...) com zeros fora, >= 0. (Heuristico: a
        sequencia de dois lados vive na reta, nao no relogio.)
  Para cada um: quantos perfis satisfazem e quantos desses FALHAM.

LINGUAGEM: tudo vale so para as familias, parametros e d testados.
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
SAIDA = RAIZ / "resultados" / "T3_fronteira"
SAIDA.mkdir(parents=True, exist_ok=True)
EXPLOR = RAIZ / "resultados" / "T3_exploratorio"
EXPLOR.mkdir(parents=True, exist_ok=True)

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


# ---------------------------------------------------------------- registro
(EXPLOR / "NAO_PREREGISTRADO.md").write_text(
    """# T3_exploratorio - NAO PRE-REGISTRADO

Autor do projeto: Jayme Rodini Filho. Contas feitas pelo Claude (Anthropic)
em 30/11/2026, no ambiente dele, SEM criterio fixado antes. Servem so para
rastrear como a hipotese do T3 surgiu. NAO sao confirmacao.

d = 3 (N = 6), 1 copia, todos os 720 arranjos, PGM:
- O natural maximiza |c(1)| (vizinhos mais parecidos), mas NAO |c(2)|:
  624 de 720 arranjos superam o natural em |c(1)| ou |c(2)| (gaussiana).
- Pesos decrescentes genericos: natural NAO e o pior em 134 de 400 perfis.
- Log-concavos aleatorios: 13-14 de 400 falharam; 8 conferidos com 50 casas,
  diferencas de 5.9e-6 a 4.4e-4 (reais). Padrao: "plato e penhasco",
  ex.: w/w0 = (1, 0.914, 0.794, 0.022).
- Gaussiana periodizada, 30 sigmas em [0.3, 12]: 0 falhas; o unico alarme
  (sigma = 12, double) era arredondamento: com 50 casas o natural continua
  o pior. Familia exp(-alpha n^p), p = 1, 1.5, 2, 3, 25 alphas: 0 falhas.
""", encoding="utf-8")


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


# ---------------------------------------------------------------- separadores
def eh_lc(w):
    return all(w[n] ** 2 >= w[n - 1] * w[n + 1] * (1 - 1e-12) for n in range(1, len(w) - 1))


def eh_pf3(w):
    seq = list(w[::-1]) + list(w[1:])          # dois lados
    L = len(seq) + 2
    a = {i - (len(w) - 1): seq[i] for i in range(len(seq))}
    T = np.array([[a.get(i - j, 0.0) for j in range(L)] for i in range(L)])
    esc = np.max(T) ** 3
    cols = np.array(list(itertools.combinations(range(L), 3)))
    for rows in itertools.combinations(range(L), 3):
        sub = T[list(rows), :][:, cols]          # (3, C, 3)
        dets = np.linalg.det(np.transpose(sub, (1, 0, 2)))
        if np.min(dets) < -1e-12 * esc:
            return False
    return True


# ---------------------------------------------------------------- execucao
t0 = time.time()
print("=" * 78)
print("PONTE_FOURIER  T3 (fronteira)  -  Autor: Jayme Rodini Filho")
print("=" * 78)

linhas = ["familia,d,param1,param2,param3,k,classe,folga_g,rank_natural,"
          "arranjos_abaixo,classes_verificadas,precisao,pior_perm,LC,PF3"]
H1_falha = H2_falha = 0
H1_inc = H2_inc = 0
H3_falhas = 0
sep = {"LC": [0, 0, 0, 0], "PF3": [0, 0, 0, 0]}   # [satisfaz, satisfaz&falha, nao, nao&falha]
mapa_F1 = {d: [] for d in D_LISTA}
mapa_F2 = []
pulados_dominio = 0


def registra(fam, d, prm, res, wdist):
    global H1_falha, H2_falha, H1_inc, H2_inc, H3_falhas
    lc = eh_lc(wdist)
    pf3 = eh_pf3(wdist)
    for k, r in res.items():
        g_txt = r.get("g_txt", f"{r['g']:.6e}")
        linhas.append(f"{fam},{d},{prm[0]},{prm[1]},{prm[2]},{k},{r['classe']},{g_txt},"
                      f"{r['rank']},{r['n_abaixo']},{r['n_classes']},{r['prec']},"
                      f"{r['pior']},{int(lc)},{int(pf3)}")
    r1 = res[1]
    falha1 = r1["classe"] == "FALHA"
    if fam in ("F1", "F2"):
        for nome, ok in (("LC", lc), ("PF3", pf3)):
            if ok:
                sep[nome][0] += 1
                sep[nome][1] += int(falha1)
            else:
                sep[nome][2] += 1
                sep[nome][3] += int(falha1)
    if fam == "G":
        for r in res.values():
            H1_falha += int(r["classe"] == "FALHA")
            H1_inc += int(r["classe"] == "INCONCLUSIVO")
    if fam == "F1" and 1.0 - 1e-9 <= float(prm[0]) <= 3.0 + 1e-9:
        H2_falha += int(falha1)
        H2_inc += int(r1["classe"] == "INCONCLUSIVO")
    if fam == "F2" and d == 3:
        H3_falhas += int(falha1)
    return r1["classe"]


# ---- G: gaussiana
print("[G] gaussiana periodizada")
for d in D_LISTA:
    N = 2 * d
    cont = {}
    for sg in np.geomspace(0.3, 2 * N, 30):
        wdist, P = gauss_f(N, sg)
        Pm = gauss_mp(N, sg)
        res = avalia_perfil(d, P, Pm, K_LISTA, K_LISTA)
        registra("G", d, (f"{sg:.6f}", "-", "-"), res, wdist)
        for r in res.values():
            cont[r["classe"]] = cont.get(r["classe"], 0) + 1
    print(f"  d={d}: {cont}   ({time.time() - t0:.0f} s)")


# ---- F1: exp(-alpha n^p) com refino
def roda_F1(d, p, alpha):
    N = 2 * d
    n = np.arange(d + 1)
    wdist = np.exp(-alpha * n.astype(float) ** p)
    P = perfil_para_P(wdist, N)
    wmp = [mp.e ** (-mp.mpf(alpha) * mp.mpf(int(x)) ** mp.mpf(p)) for x in n]
    Pm = perfil_para_Pmp(wmp, N)
    res = avalia_perfil(d, P, Pm, K_LISTA, [1])
    cl = registra("F1", d, (f"{p:.6f}", f"{alpha:.6e}", "-"), res, wdist)
    mapa_F1[d].append((p, alpha, cl))
    return cl


print("[F1] exp(-alpha n^p)")
P_GRADE = np.arange(0.5, 4.0001, 0.25)
A_GRADE = np.geomspace(0.02, 5, 20)
for d in D_LISTA:
    grade = {}
    for i, p in enumerate(P_GRADE):
        for j, a in enumerate(A_GRADE):
            if a * d ** p > 60:
                pulados_dominio += 1
                grade[(i, j)] = None
                continue
            grade[(i, j)] = roda_F1(d, p, a)
    # refino nas trocas de classificacao
    n_ref = 0
    for (i, j), cl in list(grade.items()):
        if cl is None:
            continue
        for (di, dj) in ((1, 0), (0, 1)):
            viz = grade.get((i + di, j + dj))
            if viz is None or viz == cl:
                continue
            p0, p1 = P_GRADE[i], P_GRADE[min(i + di, len(P_GRADE) - 1)]
            a0, a1 = A_GRADE[j], A_GRADE[min(j + dj, len(A_GRADE) - 1)]
            for t in (0.2, 0.4, 0.6, 0.8):
                p = p0 + t * (p1 - p0)
                a = float(np.exp(np.log(a0) + t * (np.log(a1) - np.log(a0))))
                if a * d ** p <= 60:
                    roda_F1(d, p, a)
                    n_ref += 1
    cont = {}
    for (_, _, cl) in mapa_F1[d]:
        cont[cl] = cont.get(cl, 0) + 1
    print(f"  d={d}: {cont}  (refino: {n_ref} pontos)   ({time.time() - t0:.0f} s)")

# ---- F2: plato e penhasco / decrescentes gerais
print("[F2] plato e penhasco / decrescentes gerais (k=1 em 50 casas; k>1 double)")
passo = 0.05
vals = np.round(np.arange(0.05, 1.0001, passo), 10)
cont = {}
for a in vals:
    for b in vals[vals <= a + 1e-12]:
        for e in vals[vals <= b + 1e-12]:
            wdist = np.array([1.0, a, b, e])
            P = perfil_para_P(wdist, 6)
            wmp = [mp.mpf(1), mp.mpf(str(a)), mp.mpf(str(b)), mp.mpf(str(e))]
            Pm = perfil_para_Pmp(wmp, 6)
            res = avalia_perfil(3, P, Pm, K_LISTA, [1])
            cl = registra("F2", 3, (f"{a:.2f}", f"{b:.2f}", f"{e:.2f}"), res, wdist)
            mapa_F2.append((a, b, e, cl))
            cont[cl] = cont.get(cl, 0) + 1
print(f"  d=3 (grade, {len(mapa_F2)} perfis): {cont}   ({time.time() - t0:.0f} s)")
cont = {}
for _ in range(500):
    w = np.sort(rng.uniform(0.02, 1.0, 4))[::-1]
    wdist = np.concatenate([[1.0], w])
    P = perfil_para_P(wdist, 8)
    wmp = [mp.mpf(repr(float(x))) for x in wdist]
    Pm = perfil_para_Pmp(wmp, 8)
    res = avalia_perfil(4, P, Pm, K_LISTA, [1])
    cl = registra("F2", 4, (" ".join(f"{x:.4f}" for x in wdist), "-", "-"), res, wdist)
    cont[cl] = cont.get(cl, 0) + 1
print(f"  d=4 (500 aleatorios): {cont}   ({time.time() - t0:.0f} s)")

(SAIDA / "t3_fronteira.csv").write_text("\n".join(linhas), encoding="utf-8")

# ---------------------------------------------------------------- figuras
cores = {"OK": "tab:green", "EMPATE": "0.5", "FALHA": "tab:red",
         "INCONCLUSIVO": "tab:orange", "INDEFINIDO_DOUBLE": "tab:purple"}
fig, ax = plt.subplots(1, 3, figsize=(17, 5))
for col, d in enumerate(D_LISTA):
    for cl, cor in cores.items():
        pts = [(p, a) for (p, a, c) in mapa_F1[d] if c == cl]
        if pts:
            ax[col].scatter([x[0] for x in pts], [x[1] for x in pts], c=cor, s=18, label=cl)
    ax[col].set_yscale("log")
    ax[col].axvspan(1, 3, color="0.9", zorder=0)
    ax[col].set_xlabel("p")
    ax[col].set_ylabel("alpha")
    ax[col].set_title(f"(F1) exp(-alpha n^p), d={d}, k=1 (faixa cinza = H2)")
    ax[col].legend(fontsize=8)
for cl, cor in cores.items():
    pts = [(a, e, b) for (a, b, e, c) in mapa_F2 if c == cl]
    if pts:
        ax[2].scatter([x[0] for x in pts], [x[1] for x in pts], c=cor,
                      s=[6 + 40 * x[2] for x in pts], alpha=0.6, label=cl)
ax[2].set_xlabel("a = w(1)/w(0)")
ax[2].set_ylabel("e = w(3)/w(0)  (penhasco)")
ax[2].set_title("(F2) d=3, k=1; tamanho do ponto = b = w(2)/w(0)")
ax[2].legend(fontsize=8)
fig.suptitle("PONTE_FOURIER T3 - Jayme Rodini Filho")
fig.tight_layout()
fig.savefig(SAIDA / "t3_fronteira.png", dpi=150)

# ---------------------------------------------------------------- veredito
print("-" * 78)
print(f"Pontos de F1 fora do dominio declarado (alpha*d^p > 60): {pulados_dominio}")
print("Separadores (k=1, F1+F2):  [satisfaz | desses FALHAM | nao satisfaz | desses FALHAM]")
for nome, s in sep.items():
    print(f"  {nome:4s}: {s[0]:5d} | {s[1]:4d} | {s[2]:5d} | {s[3]:4d}")
h1 = H1_falha == 0
h2 = H2_falha == 0
h3 = H3_falhas > 0
print(f"H1 gaussiana sem falha (d=3,4; k=1,2,4,8): {'OK' if h1 else 'FALHA'} "
      f"(falhas={H1_falha}, inconclusivos={H1_inc})")
print(f"H2 F1 com 1<=p<=3 sem falha (k=1)        : {'OK' if h2 else 'FALHA'} "
      f"(falhas={H2_falha}, inconclusivos={H2_inc})")
print(f"H3 controle: F2 d=3 tem falha (k=1)      : {'OK' if h3 else 'FALHA'} "
      f"(falhas={H3_falhas})")
print(f"Anomalias numericas                      : {len(anomalias)}")
print(f"Tempo: {time.time() - t0:.1f} s")
print(f"Arquivos em: {SAIDA}")
print(f"Registro exploratorio: {EXPLOR}")
if h1 and h2 and h3 and not anomalias and (H1_inc + H2_inc) == 0:
    veredito = "PASSOU"
elif h1 and h2 and h3 and not anomalias:
    veredito = "INCONCLUSIVO"
else:
    veredito = "NAO PASSOU"
print("RESULTADO: " + veredito)
sys.exit(0 if veredito == "PASSOU" else 1)
