# -*- coding: utf-8 -*-
"""
L1_forte14_certificada.py  -  PONTE_FOURIER, Lema 1, ponta FORTE (q -> 0) para as 14 classes
restantes (a classe (0,1,2,2,3,1) ja' foi certificada no commit 783d194).

Autor: Jayme Rodini Filho (ORCID 0009-0001-6018-1507) - ideia e direcao da pesquisa
Script: escrito com Claude (Anthropic), sob direcao do autor.

TIPO: PROVA assistida por computador (aritmetica de bolas Arb / python-flint).

Mesma construcao analitica do commit 783d194, agora com constantes que dependem do arranjo:
  lambda1 = raiz de z^3 - 3z^2 + c2 z - c3 perto de 3;  a = (3-l1)/q^2,  b = c3/(l1 q^4)
  a(0) = tr Gam,  b(0) = det Gam   (Gam = Gram 2x2 das posicoes do rotulo 1; tabela d7244f4)
  p = sqrt(b), s = sqrt(a+2p), mu1 = sqrt(l1);  X = (e1 G + e3 I)(G + e2 I)^-1
  det(G + e2 I) = (den q s)^2,  den = l1 + mu1 q s + q^2 p;  P = (1/3) sum X_ii^2
  Polo em q=0 removivel (|X_ij| <= 1 para q real > 0).
Primeiro termo exato (tabela d7244f4):  g_X(q) = c1_X q + O(q^2),  c1_X = (2/9)(sqrt(R_X) - 4).
  h_X = g_X - c1_X q tem zero de ordem >= 2  =>  |h_X(q)| <= H_X (|q|/r)^2 no disco
  =>  g_X(q) >= c1_X q - H_X q^2 / r^2 > 0   para  0 < q < c1_X r^2 / H_X.

Raio: r = 1/5.  Escolha declarada: com r = 1/4 a condicao de Rouche (C2) falha nas classes de
traco alto (teste exploratorio: 4|c2|+|c3| ate' 5.85 > 4); com r = 1/5 o maximo foi 3.39.

CRITERIO FIXADO ANTES DA RODADA OFICIAL (r = 1/5, prec = 256 bits), para os 15 arranjos
usados (14 classes + natural), com a0 = tr Gam, b0 = det Gam de cada arranjo:
  C1  sup|S-1| < 1
  C2  4 > 4 sup|c2| + sup|c3|                       (Rouche em |z-3| = 1)
  C3  phi(Z0) contido em Z0 em todos os arcos
  C4  sup|b - b0| < b0                               (raiz principal de b analitica)
  C5  sup|a - a0| + 2 sup|b - b0|/sqrt(b0) < a0 + 2 sqrt(b0)   (raiz de a+2p analitica, s != 0)
  C6  sup|den - 3| < 3
  C7  q0_X = min(r, c1_X r^2 / H_X) > 0 para as 14 classes (c1_X por cota INFERIOR certificada)
  F3  conferencia numerica (NAO e' prova): coef q^0 = 0 e q^1 = c1_X (erro < 1e-20)
  Se C1..C7 passam: "ponta forte FECHADA para as 14 classes em (0, q0_X]".
  q0_X < 1/5 NAO e' falha: so' significa que o trecho do meio comeca em q0_X.
  "sup" no disco = sup no circulo (principio do maximo); reflexao: basta o semicirculo superior.

Rodar (de C:\\Users\\filho\\PONTE_FOURIER):  python scripts\\L1_forte14_certificada.py
Requer: pip install python-flint mpmath
"""
import os, sys, time, json
from fractions import Fraction as Fr
from itertools import combinations, permutations
from math import isqrt

try:
    from flint import arb, acb, acb_series, ctx
except ImportError:
    sys.exit("Falta python-flint:  pip install python-flint")

ctx.prec = 256

NAT = (0, 1, 2, 3, 2, 1)
JA_CERTIFICADA = (0, 1, 2, 2, 3, 1)
R_FR = Fr(1, 5)
K0 = 128
PROF_MAX = 16

R = arb(1) / 5
BOX = arb(7) / 10
SQ3 = arb(3).sqrt()
OM = [acb(arb(1) / 2, SQ3 / 2) ** j for j in range(6)]


# ------------------------------------------------- parte exata: classes, Gam, c1 (Q(omega))
class Qw:
    __slots__ = ("a", "b")

    def __init__(self, a, b=0):
        self.a, self.b = Fr(a), Fr(b)

    def __add__(s, o): return Qw(s.a + o.a, s.b + o.b)
    def __sub__(s, o): return Qw(s.a - o.a, s.b - o.b)
    def __mul__(s, o): return Qw(s.a * o.a - s.b * o.b, s.a * o.b + s.b * o.a + s.b * o.b)
    def conj(s): return Qw(s.a + s.b, -s.b)
    def escala(s, r): return Qw(s.a * r, s.b * r)

    def real_exato(s):
        if s.b != 0:
            raise ValueError("nao real")
        return s.a


def wpow(k):
    r_ = Qw(1)
    for _ in range(k % 6):
        r_ = r_ * Qw(0, 1)
    return r_


def gram_exato(lab):
    S1 = [f for f in range(6) if lab[f] == 1]
    v = {f: [wpow(f * a) for a in range(3)] for f in S1}
    s = {f: v[f][0] + v[f][1] + v[f][2] for f in S1}
    G = [[None, None], [None, None]]
    for i, f in enumerate(S1):
        for j, g in enumerate(S1):
            ip = Qw(0)
            for a in range(3):
                ip = ip + v[f][a].conj() * v[g][a]
            G[i][j] = ip - (s[f].conj() * s[g]).escala(Fr(1, 3))
    tr = (G[0][0] + G[1][1]).real_exato()
    det = (G[0][0] * G[1][1] - G[0][1] * G[1][0]).real_exato()
    return tr, det


def raiz_rac(x):
    n, d = x.numerator, x.denominator
    rn, rd = isqrt(n), isqrt(d)
    return Fr(rn, rd) if rn * rn == n and rd * rd == d else None


def imagens(a):
    out = []
    for s in range(6):
        out.append(tuple(a[(f + s) % 6] for f in range(6)))
        out.append(tuple(a[(-f + s) % 6] for f in range(6)))
    return out


# ------------------------------------------------- parte analitica (bolas)
def bola_erro(e):
    return acb(arb(0, e), arb(0, e))


def det3(M):
    return (M[0][0] * (M[1][1] * M[2][2] - M[1][2] * M[2][1])
            - M[0][1] * (M[1][0] * M[2][2] - M[1][2] * M[2][0])
            + M[0][2] * (M[1][0] * M[2][1] - M[1][1] * M[2][0]))


V = [[OM[(f * a) % 6] for f in range(6)] for a in range(3)]


def gram_det(T):
    k = len(T)
    Gm = [[sum((V[a][T[i]].conjugate() * V[a][T[j]] for a in range(3)), acb(0))
           for j in range(k)] for i in range(k)]
    if k == 2:
        return (Gm[0][0] * Gm[1][1] - Gm[0][1] * Gm[1][0]).real
    return det3(Gm).real


KAPPA2 = {T: gram_det(T) for T in combinations(range(6), 2)}     # Cauchy-Binet
KAPPA3 = {T: gram_det(T) for T in combinations(range(6), 3)}


def pw(x, m):
    r_ = None
    while m:
        if m & 1:
            r_ = x if r_ is None else r_ * x
        m >>= 1
        if m:
            x = x * x
    return r_


def theta(k, q, cauda):
    """|n|<=30 + cauda em todos os coeficientes (valor e derivadas ate ordem 2; ver 783d194)."""
    s = None
    for n in range(-30, 31):
        if (n - k) % 6 == 0:
            term = pw(q, n * n) if n else (q * 0 + 1)
            s = term if s is None else s + term
    if isinstance(s, acb_series):
        L_ = len(s.coeffs())
        return s + acb_series([bola_erro(cauda)] * L_, prec=L_)
    return s + bola_erro(cauda)


def cauda_theta(Rq):
    assert Rq < arb(1) / 2
    return (2 * Rq ** 480 / (1 - Rq ** 31)).upper()


def const(x):
    return x.coeffs()[0] if isinstance(x, acb_series) else x


def pecas(q, lab, cauda):
    th = [theta(k, q, cauda) for k in range(4)]
    S = th[lab[0]] ** 2
    for f in range(1, 6):
        S = S + th[lab[f]] ** 2
    w = [th[lab[f]] ** 2 / S for f in range(6)]
    c = {}
    for kk in range(-2, 3):
        acc = w[0] * OM[0]
        for f in range(1, 6):
            acc = acc + w[f] * OM[(f * kk) % 6]
        c[kk] = acc
    G = [[c[a - b] for b in range(3)] for a in range(3)]
    c2 = c3 = None
    for T, kap in KAPPA2.items():
        t_ = w[T[0]] * w[T[1]] * kap
        c2 = t_ if c2 is None else c2 + t_
    for T, kap in KAPPA3.items():
        t_ = w[T[0]] * w[T[1]] * w[T[2]] * kap
        c3 = t_ if c3 is None else c3 + t_
    return S, G, c2, c3


def lambda1_const(c2, c3):
    Z0 = acb(arb(3, BOX), arb(0, BOX))
    phi = lambda z: 3 - c2 / z + c3 / (z * z)
    Z = phi(Z0)
    if not Z0.contains(Z):
        return None
    for _ in range(40):
        Z = phi(Z)
    return Z


def P_e_mais(q, lab, cauda, ordem, a0, b0):
    Q = q if ordem == 0 else acb_series([q, 1], prec=ordem + 1)
    S, G, c2, c3 = pecas(Q, lab, cauda)
    l1c = lambda1_const(const(c2), const(c3))
    if l1c is None:
        return None
    if ordem == 0:
        L1 = l1c
    else:
        L1 = acb_series([l1c], prec=ordem + 1)
        for _ in range(3):
            chi = L1 * L1 * L1 - 3 * L1 * L1 + c2 * L1 - c3
            dchi = 3 * L1 * L1 - 6 * L1 + c2
            L1 = L1 - chi / dchi
            L1 = acb_series([l1c] + L1.coeffs()[1:], prec=ordem + 1)
    t = Q * Q
    a = (c2 / L1 - c3 / (L1 * L1)) / t
    b = c3 / (L1 * t * t)
    p = b.sqrt()
    s = (a + 2 * p).sqrt()
    m1 = L1.sqrt()
    e1 = m1 + Q * s
    e2 = m1 * Q * s + t * p
    e3 = m1 * t * p
    den = L1 + m1 * Q * s + t * p
    M = [[G[i][j] + e2 if i == j else G[i][j] for j in range(3)] for i in range(3)]
    N = [[e1 * G[i][j] + e3 if i == j else e1 * G[i][j] for j in range(3)] for i in range(3)]
    dM = (den * Q * s) ** 2          # identidade exata det(G+e2 I) = (e1e2-e3)^2

    def cof(i, j):
        r_ = [x for x in range(3) if x != i]
        c_ = [x for x in range(3) if x != j]
        m = M[r_[0]][c_[0]] * M[r_[1]][c_[1]] - M[r_[0]][c_[1]] * M[r_[1]][c_[0]]
        return m if (i + j) % 2 == 0 else -m

    Xd = []
    for i in range(3):
        acc = N[i][0] * cof(i, 0)
        for k in range(1, 3):
            acc = acc + N[i][k] * cof(i, k)
        Xd.append(acc / dM)
    P = (Xd[0] * Xd[0] + Xd[1] * Xd[1] + Xd[2] * Xd[2]) / 3
    aux = dict(S1=abs(const(S) - 1).upper(), c2=abs(const(c2)).upper(), c3=abs(const(c3)).upper(),
               a=abs(const(a) - a0).upper(), b=abs(const(b) - b0).upper(),
               den=abs(const(den) - 3).upper())
    return P, aux


def arco(f0, f1):
    a0 = arb(f0.numerator) / f0.denominator
    a1 = arb(f1.numerator) / f1.denominator
    fm = (a0 + a1) / 2
    c = acb(R * (arb.pi() * fm).cos(), R * (arb.pi() * fm).sin())
    eps = (R * arb.pi() * (a1 - a0) / 2).upper()
    return c, eps


def up(x):
    return Fr(arb(x).upper().mid().str(30, radius=False)) + Fr(1, 10 ** 25)


def down(x):
    return Fr(arb(x).lower().mid().str(30, radius=False)) - Fr(1, 10 ** 25)


def main():
    t0 = time.time()
    base = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
    pasta = os.path.join(base, "resultados", "L1_forte")
    os.makedirs(pasta, exist_ok=True)

    classes = {}
    for a in set(permutations((0, 1, 1, 2, 2, 3))):
        classes.setdefault(min(imagens(a)), []).append(a)
    alvo14 = sorted(X for X in classes if X not in (NAT, JA_CERTIFICADA))
    assert len(alvo14) == 14
    arranjos = [NAT] + alvo14

    const_ex, C1A = {}, {}
    for X in arranjos:
        tr, det = gram_exato(X)
        rd = raiz_rac(det)
        assert det > 0 and rd is not None
        const_ex[X] = (tr, det, rd)
    trN, detN, rdN = const_ex[NAT]
    assert 3 * trN + 6 * rdN == 16
    for X in alvo14:
        tr, det, rd = const_ex[X]
        Rx = 3 * tr + 6 * rd
        assert Rx > 16                                           # c1 > 0 (exato)
        C1A[X] = 2 * ((arb(Rx.numerator) / Rx.denominator).sqrt() - 4) / 9   # bola fina, exata
    A0 = {X: arb(const_ex[X][0].numerator) / const_ex[X][0].denominator for X in arranjos}
    B0 = {X: arb(const_ex[X][1].numerator) / const_ex[X][1].denominator for X in arranjos}

    chaves = ["S1", "c2", "c3", "a", "b", "den"]
    sup = {X: {k: arb(0) for k in chaves} for X in arranjos}
    H = {X: arb(0) for X in alvo14}
    fila = [(Fr(j, K0), Fr(j + 1, K0), 0) for j in range(K0)]
    aceitos, falhas, maxprof = 0, [], 0
    while fila:
        f0, f1, prof = fila.pop()
        c, eps = arco(f0, f1)
        bola = c + bola_erro(eps)
        ct = cauda_theta(abs(bola).upper())
        ok, res = True, {}
        try:
            for X in arranjos:
                r1 = P_e_mais(c, X, ct, 1, A0[X], B0[X])
                r2 = P_e_mais(bola, X, ct, 2, A0[X], B0[X])
                if r1 is None or r2 is None:
                    ok = False
                    break
                res[X] = (r1, r2)
        except ValueError:
            ok = False
        cotas = {}
        if ok:
            (P1n, _), (P2n, _) = res[NAT]
            for X in alvo14:
                (P1, _), (P2, _) = res[X]
                h1 = (P1 - P1n - acb_series([c, 1], prec=2) * C1A[X]).coeffs()
                h2 = (P2 - P2n - acb_series([bola, 1], prec=3) * C1A[X]).coeffs()
                centro = abs(h1[0])
                extra = eps * abs(h1[1]) + eps * eps * abs(h2[2])
                cot = centro + extra
                # aceita quando o excesso da forma de Taylor e' < 5% de c1 r^2 (fixo)
                if not (cot.is_finite() and extra < C1A[X] * R * R / 20):
                    ok = False
                    break
                cotas[X] = cot.upper()
        if not ok:
            if prof < PROF_MAX:
                m = (f0 + f1) / 2
                fila += [(f0, m, prof + 1), (m, f1, prof + 1)]
            else:
                falhas.append((str(f0), str(f1)))
            continue
        aceitos += 1
        maxprof = max(maxprof, prof)
        for X in alvo14:
            H[X] = max(H[X], cotas[X])
        for X in arranjos:
            for k in chaves:
                sup[X][k] = max(sup[X][k], res[X][1][1][k])

    L = ["L1_forte14_certificada   r = 1/5   prec = 256 bits",
         f"arcos aceitos no semicirculo superior: {aceitos} (prof. max {maxprof}); com falha: {len(falhas)}"]
    r = R_FR
    s = lambda X, k: up(sup[X][k])
    C1 = all(s(X, "S1") < 1 for X in arranjos)
    C2 = all(4 > 4 * s(X, "c2") + s(X, "c3") for X in arranjos)
    C3 = len(falhas) == 0
    C4 = all(s(X, "b") < const_ex[X][1] for X in arranjos)
    C5 = all(s(X, "a") + 2 * s(X, "b") / const_ex[X][2] < const_ex[X][0] + 2 * const_ex[X][2]
             for X in arranjos)
    C6 = all(s(X, "den") < 3 for X in arranjos)
    L.append("arranjo             trG    detG   4|c2|+|c3|   C5 lado esq. / dir.     |den-3|")
    for X in arranjos:
        tr, det, rd = const_ex[X]
        L.append(f"{str(X):18} {str(tr):>5} {str(det):>5}   {float(4 * s(X, 'c2') + s(X, 'c3')):8.4f}"
                 f"     {float(s(X, 'a') + 2 * s(X, 'b') / rd):7.4f} / {float(tr + 2 * rd):7.4f}"
                 f"      {float(s(X, 'den')):.4f}")
    q0 = {}
    L.append("classe              c1 (cota inf.)    H_X (circulo)   c1 r^2/H_X    q0_X")
    for X in alvo14:
        c1d = down(C1A[X])
        Hx = up(H[X])
        lim = c1d * r ** 2 / Hx
        q0[X] = r if lim > r else Fr(int(lim * 10 ** 12) - 1, 10 ** 12)
        L.append(f"{str(X):18} {float(c1d):.10f}    {float(Hx):.4e}     {float(lim):.5f}     {float(q0[X]):.6f}")
    C7 = C3 and all(q0[X] > 0 for X in alvo14)
    q0min = min(q0.values())
    L.append(f"menor q0_X = {q0min} = {float(q0min):.6f}")

    # F3: conferencia numerica (NAO faz parte da prova)
    F3 = True
    try:
        import mpmath as mp
        mp.mp.dps = 50
        K, rr = 16, arb(1) / 1000
        ct = cauda_theta(rr)
        pts = [acb(rr * (arb.pi() * 2 * j / K).cos(), rr * (arb.pi() * 2 * j / K).sin()) for j in range(K)]
        vn = [P_e_mais(pt, NAT, ct, 0, A0[NAT], B0[NAT])[0] for pt in pts]
        pior = mp.mpf(0)
        for X in alvo14:
            v = [P_e_mais(pts[j], X, ct, 0, A0[X], B0[X])[0] - vn[j] for j in range(K)]
            vm = [mp.mpc(x.real.mid().str(45, radius=False), x.imag.mid().str(45, radius=False)) for x in v]
            c1m = mp.mpf(C1A[X].mid().str(45, radius=False))
            for n in range(2):
                cn = mp.re(sum(vm[j] * mp.exp(-2j * mp.pi * n * j / K) for j in range(K)) / K) / mp.mpf("0.001") ** n
                pior = max(pior, abs(cn - (c1m if n == 1 else 0)))
        F3 = pior < mp.mpf("1e-20")
        L.append(f"F3 conferencia numerica: pior |coef(q^0,q^1) - exato| = {mp.nstr(pior, 3)}")
    except Exception as e:
        F3 = False
        L.append(f"F3 conferencia falhou: {e}")

    res_ = dict(C1=C1, C2=C2, C3=C3, C4=C4, C5=C5, C6=C6, C7=C7, F3=F3)
    for k, v in res_.items():
        L.append(f"{k}: {'PASSOU' if v else 'FALHOU'}")
    if falhas:
        L.append(f"arcos com falha (primeiros 10): {falhas[:10]}")
    L.append(f"tempo: {time.time() - t0:.1f} s")
    if all(res_.values()):
        L.append(f"RESULTADO: ponta forte FECHADA para as 14 classes - g_X > 0 em (0, q0_X], "
                 f"menor q0_X = {float(q0min):.6f}")
    else:
        L.append("RESULTADO: ponta forte (14 classes) NAO fechou - falhou " +
                 ",".join(k for k, v in res_.items() if not v))
    txt = "\n".join(L)
    print(txt)
    with open(os.path.join(pasta, "relatorio_forte14.txt"), "w", encoding="utf-8") as fh:
        fh.write(txt + "\n")
    with open(os.path.join(pasta, "resumo_forte14.json"), "w", encoding="utf-8") as fh:
        json.dump({**{k: bool(v) for k, v in res_.items()},
                   "q0": {str(X): str(q0[X]) for X in alvo14},
                   "H": {str(X): float(up(H[X])) for X in alvo14}}, fh, indent=2)


if __name__ == "__main__":
    main()
