# -*- coding: utf-8 -*-
"""
PONTE_FOURIER - L1_ponta_forte  (Lema 1, parte 1: EXPANSAO EXATA VALIDADA)

Autor da ideia e do projeto: Jayme Rodini Filho (ORCID 0009-0001-6018-1507)
Codigo escrito com Claude (Anthropic).

STATUS DESTE SCRIPT
  Valida a EXPANSAO EXATA da folga g(q) perto de q = 0 (ruido forte).
  NAO conclui o Lema 1. Faltam: (a) convergencia/analiticidade da serie;
  (c) limite explicito do resto e certificado de positividade em (0, q0].

LEMA 1 (alvo)
  Gaussiana, d = 3, N = 6, 1 copia. Classe concorrente dominante em q -> 0:
      natural     = (0,1,2,3,2,1)   (rotulo = distancia |f| na posicao f)
      concorrente = (0,1,2,2,3,1)
  g(q) = P_acerto(concorrente) - P_acerto(natural)   (g > 0: natural e pior p/ atacante)
  Afirmacao: g(q) > 0 para 0 < q <= q0, com q0 explicito.

DEFINICOES EXATAS
  q = exp(-pi sigma^2 / 36), q em (0,1) <-> sigma em (0, inf)  (soma de Poisson)
  theta_f(q) = sum_m q^((f+6m)^2);  w_f = theta_f^2 / sum_r theta_r^2
  G[a][b] = sum_f w_f omega^(f(a-b)),  omega = e^(2 pi i/6),  a,b em {0,1,2}
  P_acerto (PGM, 3 estados puros equiprovaveis) = (1/3) sum_i (sqrt(G))_ii^2
  sqrt(G) por Cayley-Hamilton: X = (e1 G + e3 I)(G + e2 I)^-1, com e1,e2,e3 as
  funcoes simetricas das raizes POSITIVAS dos autovalores, obtidas so de
  traco, menores principais e determinante:
      e3 = sqrt(det G),  e1^2 - 2 e2 = tr G,  e2^2 - 2 e1 e3 = sigma2(G)
  Truncamento de theta: theta0 = 1, theta1 = q, theta2 = q^4 + q^16,
  theta3 = 2 q^9 (termos omitidos comecam em q^25; series guardadas ate q^21).

CRITERIOS (fixados antes de rodar). VALIDADA so se todos derem OK.
  C1 sanidade algebrica: diag(G) = 1; G hermitiana; toda divisao por q^k
     exige coeficientes anteriores exatamente zero; X*X = G ate q^11.
  C2 coeficientes exatos: g_0 = ... = g_6 = 0, g_7 = 2/9, g_8 = 4/27.
  C3 verificacao independente (400 casas, autovalores numericos, sem serie):
     |serie - numerico| <= 10 q^12 para q em {1e-2, 1e-3, 1e-4},
     tanto para P_acerto(natural) quanto para g.

RESULTADO
  "EXPANSAO EXATA VALIDADA (Lema 1 NAO concluido: faltam resto e positividade)"
  ou "FALHA".
"""

import sys
import time
from fractions import Fraction
from pathlib import Path

import mpmath as mp

RAIZ = Path(__file__).resolve().parent.parent
SAIDA = RAIZ / "resultados" / "L1_ponta_forte"
SAIDA.mkdir(parents=True, exist_ok=True)
LOG = []

import sympy as sp
ORD = 22                      # guardamos q^0 .. q^21
R3, I = sp.sqrt(3), sp.I
def simp(x): return sp.nsimplify(sp.expand(x), [R3]) if x != 0 else sp.Integer(0)
class S:                      # serie truncada
    def __init__(s, c): s.c = [sp.expand(x) for x in (list(c) + [0] * ORD)[:ORD]]
    def __add__(s, o): o = o if isinstance(o, S) else S([o]); return S([a + b for a, b in zip(s.c, o.c)])
    __radd__ = __add__
    def __neg__(s): return S([-a for a in s.c])
    def __sub__(s, o): return s + (-(o if isinstance(o, S) else S([o])))
    def __rsub__(s, o): return S([o]) - s
    def __mul__(s, o):
        if not isinstance(o, S): return S([a * o for a in s.c])
        r = [0] * ORD
        for i, a in enumerate(s.c):
            if a == 0: continue
            for j in range(ORD - i):
                if o.c[j] != 0: r[i + j] += a * o.c[j]
        return S(r)
    __rmul__ = __mul__
    def conj(s): return S([sp.conjugate(a) for a in s.c])
    def shift(s, k):          # divide por q^k, EXIGINDO que os k primeiros coef. sejam zero
        for i in range(k):
            if sp.simplify(s.c[i]) != 0:
                raise ValueError(f"divisao por q^{k} invalida: coef q^{i} = {s.c[i]}")
        return S(s.c[k:])
    def inv(s):
        c0 = sp.simplify(s.c[0]); assert c0 != 0
        r = [sp.expand(1 / c0)] + [0] * (ORD - 1)
        for n in range(1, ORD):
            r[n] = sp.expand(-sum(s.c[k] * r[n - k] for k in range(1, n + 1)) / c0)
        return S(r)
    def sqrt(s):
        c0 = sp.simplify(s.c[0]); assert c0 != 0
        r = [sp.sqrt(c0)] + [0] * (ORD - 1)
        for n in range(1, ORD):
            r[n] = sp.expand((s.c[n] - sum(r[k] * r[n - k] for k in range(1, n))) / (2 * r[0]))
        return S(r)
    def mon(k, a=1):
        c = [0] * ORD; c[k] = a; return S(c)

def ompow(k):                 # omega^k, omega = e^{2 pi i/6}
    k %= 6
    return [1, sp.Rational(1,2) + I*R3/2, -sp.Rational(1,2) + I*R3/2, -1,
            -sp.Rational(1,2) - I*R3/2, sp.Rational(1,2) - I*R3/2][k]

# passo 2: pesos exatos (theta_f^2), validos ate q^21
th = {0: S([1]), 1: S.mon(1), 2: S.mon(4) + S.mon(16), 3: S.mon(9) * 2}
TH2 = {f: th[f] * th[f] for f in th}          # A, B, C, E
def pesos(rotulos):                           # rotulos: distancia |f| em cada posicao f
    Wn = [TH2[l] for l in rotulos]
    Z = Wn[0]
    for x in Wn[1:]: Z = Z + x
    Zi = Z.inv()
    return [x * Zi for x in Wn]

def gram(w):                                  # passo 3: G[a][b] = sum_f w_f omega^{f(a-b)}
    G = [[None]*3 for _ in range(3)]
    for a in range(3):
        for b in range(3):
            acc = S([0])
            for f in range(6): acc = acc + w[f] * ompow(f * (a - b))
            G[a][b] = acc
    return G

def det3(M):
    return (M[0][0]*(M[1][1]*M[2][2]-M[1][2]*M[2][1]) - M[0][1]*(M[1][0]*M[2][2]-M[1][2]*M[2][0])
            + M[0][2]*(M[1][0]*M[2][1]-M[1][1]*M[2][0]))
def adj3(M):
    c = lambda i, j: M[i][j]
    A = [[None]*3 for _ in range(3)]
    for i in range(3):
        for j in range(3):
            r = [x for x in range(3) if x != j]; s = [x for x in range(3) if x != i]
            m = c(r[0], s[0]) * c(r[1], s[1]) - c(r[0], s[1]) * c(r[1], s[0])
            A[i][j] = m if (i + j) % 2 == 0 else -m
    return A
def matmul(X, Y):
    return [[sum((X[i][k] * Y[k][j] for k in range(3)), S([0])) for j in range(3)] for i in range(3)]

def prob(rotulos, nome):
    w = pesos(rotulos)
    G = gram(w)
    # sanidade: diagonal 1, hermitiana
    for a in range(3):
        if not all(sp.simplify(x) == 0 for x in (G[a][a] - 1).c):
            raise ValueError("diagonal de G diferente de 1")
        for b in range(3):
            if not all(sp.simplify(x) == 0 for x in (G[a][b] - G[b][a].conj()).c):
                raise ValueError("G nao hermitiana")
    tr = G[0][0] + G[1][1] + G[2][2]
    s2 = (G[0][0]*G[1][1]-G[0][1]*G[1][0]) + (G[0][0]*G[2][2]-G[0][2]*G[2][0]) + (G[1][1]*G[2][2]-G[1][2]*G[2][1])
    dt = det3(G)
    r = dt.shift(4).sqrt()                    # e3 = q^2 r
    sg = s2.shift(2)                          # sigma_2 = q^2 sg
    LOG.append(f"[{nome}] det/q^4 em q=0: {sp.simplify(dt.shift(4).c[0])}   sigma2/q^2 em q=0: {sp.simplify(sg.c[0])}")
    # resolver e1^2 - 2 q u - 3 = 0 ; u^2 - 2 r e1 - sg = 0   (Newton em series)
    e1, u = S([R3]), S([4])
    q1 = S.mon(1)
    for _ in range(7):
        F1 = e1 * e1 - q1 * u * 2 - 3
        F2 = u * u - r * e1 * 2 - sg
        a11, a12, a21, a22 = e1 * 2, q1 * (-2), r * (-2), u * 2
        D = (a11 * a22 - a12 * a21).inv()
        de1 = (a22 * F1 - a12 * F2) * D
        du = (a11 * F2 - a21 * F1) * D
        e1, u = e1 - de1, u - du
    e2, e3 = q1 * u, S.mon(2) * r
    M = [[G[i][j] + (e2 if i == j else S([0])) for j in range(3)] for i in range(3)]
    dM = det3(M)
    low = 2
    Nn = matmul([[G[i][j] * e1 + (e3 if i == j else S([0])) for j in range(3)] for i in range(3)], adj3(M))
    Dinv = dM.shift(low).inv()
    X = [[Nn[i][j].shift(low) * Dinv for j in range(3)] for i in range(3)]
    # sanidade: X^2 = G
    X2 = matmul(X, X)
    VAL = 12
    for i in range(3):
        for j in range(3):
            bad = [k for k in range(VAL) if sp.simplify((X2[i][j] - G[i][j]).c[k]) != 0]
            if bad:
                raise ValueError(f"X^2 != G na entrada {i}{j}, ordens {bad}")
    P = (X[0][0]*X[0][0].conj() + X[1][1]*X[1][1].conj() + X[2][2]*X[2][2].conj()) * sp.Rational(1, 3)
    return [sp.nsimplify(sp.simplify(P.c[k])) for k in range(VAL)]



# ================================================================ execucao
t0 = time.time()
print("=" * 78)
print("PONTE_FOURIER  L1_ponta_forte  -  Autor: Jayme Rodini Filho")
print("=" * 78)
NAT = (0, 1, 2, 3, 2, 1)
CONC = (0, 1, 2, 2, 3, 1)

c1_ok = True
try:
    Pn = prob(NAT, "natural")
    Pc = prob(CONC, "concorrente")
except ValueError as e:
    c1_ok = False
    print("C1 FALHA:", e)
    print("RESULTADO: FALHA")
    sys.exit(1)
for linha in LOG:
    print(linha)
g = [sp.nsimplify(sp.simplify(a - b)) for a, b in zip(Pc, Pn)]
print(f"C1 sanidade algebrica                      : OK   ({time.time() - t0:.0f} s)")

def fr(x):
    x = sp.Rational(x)
    return Fraction(int(x.p), int(x.q))

alvo = [0] * 7 + [Fraction(2, 9), Fraction(4, 27)]
try:
    gf = [fr(x) for x in g]
    pnf = [fr(x) for x in Pn]
    c2_ok = gf[:9] == alvo
except TypeError:
    c2_ok = False
    gf, pnf = None, None
    print("  coeficientes nao racionais:", g)
print("g(q) = " + " + ".join(f"({x})q^{k}" for k, x in enumerate(g) if x != 0) + " + O(q^12)")
print(f"C2 g0..g6 = 0, g7 = 2/9, g8 = 4/27          : {'OK' if c2_ok else 'FALHA'}")

# ---------------- C3: verificacao independente em 400 casas ----------------
mp.mp.dps = 400
def P_num(rot, q):
    th = [mp.fsum(q ** ((f + 6 * m) ** 2) for m in range(-6, 7)) for f in range(4)]
    W = [th[l] ** 2 for l in rot]
    Z = mp.fsum(W)
    c = [mp.fsum(W[f] * mp.expjpi(2 * mp.mpf(f * j) / 6) for f in range(6)) / Z for j in range(-2, 3)]
    G = mp.matrix(3, 3)
    for a in range(3):
        for b in range(3):
            G[a, b] = c[(a - b) + 2]
    E, V = mp.eighe(G)
    R = V * mp.diag([mp.sqrt(max(mp.re(x), 0)) for x in E]) * V.transpose_conj()
    return mp.fsum(abs(R[i, i]) ** 2 for i in range(3)) / 3

def soma(coefs, q):
    return mp.fsum(mp.mpf(c.numerator) / c.denominator * q ** k for k, c in enumerate(coefs) if c)

c3_ok = gf is not None
linhas = ["q,P_nat_serie_menos_num,g_serie_menos_num,limite_10q12,ok"]
if c3_ok:
    for qs in ("1e-2", "1e-3", "1e-4"):
        q = mp.mpf(qs)
        pn_num = P_num(NAT, q)
        g_num = P_num(CONC, q) - pn_num
        e_p = soma(pnf, q) - pn_num
        e_g = soma(gf, q) - g_num
        lim = 10 * q ** 12
        ok = abs(e_p) <= lim and abs(e_g) <= lim
        c3_ok &= ok
        print(f"  q={qs}: |P_serie-P_num| = {mp.nstr(abs(e_p), 4)}  |g_serie-g_num| = {mp.nstr(abs(e_g), 4)}"
              f"  limite = {mp.nstr(lim, 3)}  {'OK' if ok else 'FALHA'}")
        linhas.append(f"{qs},{mp.nstr(e_p, 10)},{mp.nstr(e_g, 10)},{mp.nstr(lim, 5)},{int(ok)}")
print(f"C3 verificacao independente (400 casas)    : {'OK' if c3_ok else 'FALHA'}")

# ---------------- arquivos ----------------
(SAIDA / "verificacao_400casas.csv").write_text("\n".join(linhas), encoding="utf-8")
txt = ["L1_ponta_forte - coeficientes exatos (Autor: Jayme Rodini Filho)",
       "STATUS: expansao exata validada; Lema 1 NAO concluido (faltam resto e positividade).",
       "", "P_natural, coef. de q^0..q^11:"] + [f"  q^{k}: {x}" for k, x in enumerate(Pn)] + \
      ["", "P_concorrente, coef. de q^0..q^11:"] + [f"  q^{k}: {x}" for k, x in enumerate(Pc)] + \
      ["", "g = P_conc - P_nat, coef. de q^0..q^11:"] + [f"  q^{k}: {x}" for k, x in enumerate(g)] + \
      [""] + LOG
(SAIDA / "coeficientes_exatos.txt").write_text("\n".join(map(str, txt)), encoding="utf-8")

print("-" * 78)
print(f"Tempo: {time.time() - t0:.1f} s")
print(f"Arquivos em: {SAIDA}")
if c1_ok and c2_ok and c3_ok:
    print("RESULTADO: EXPANSAO EXATA VALIDADA (Lema 1 NAO concluido: faltam resto e positividade)")
    sys.exit(0)
print("RESULTADO: FALHA")
sys.exit(1)
