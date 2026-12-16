# -*- coding: utf-8 -*-
"""
L1_meio_certificado.py  -  PONTE_FOURIER, Lema 1, TRECHO DO MEIO  q em [1/5, 0.8765], 15 classes

Autor: Jayme Rodini Filho (ORCID 0009-0001-6018-1507) - ideia e direcao da pesquisa
Script: escrito com Claude (Anthropic), sob direcao do autor.

TIPO: PROVA assistida por computador (aritmetica de bolas Arb / python-flint), eixo REAL.

Para q real em (0,1): todos os w_f > 0, G = V diag(w) V* e' hermitiana POSITIVA DEFINIDA,
tr G = 3.  Sejam lambda_k > 0 seus autovalores e mu_k = sqrt(lambda_k).
  e1 = mu1+mu2+mu3,  e2 = (e1^2 - 3)/2,  e3 = sqrt(det G)
  Eliminando e2 de  e1^2 - 2e2 = 3  e  e2^2 - 2 e1 e3 = sigma2(G):
     F(y) = (y^2-3)^2/4 - 2 e3 y - sigma2 = 0
  As 4 raizes de F sao  mu1+mu2+mu3, mu1-mu2-mu3, -mu1+mu2-mu3, -mu1-mu2+mu3.
  Como lambda_k <= 3, cada mu_k <= sqrt3, logo as tres ultimas sao < sqrt3; e e1 > sqrt3
  (e1^2 > mu1^2+mu2^2+mu3^2 = 3).  => e1 = UNICA raiz de F em (sqrt3, inf).
  Enclosure de e1: teste de Krawczyk numa caixa Y contida em (sqrt3, inf) (existencia e
  unicidade); vale para todos os q da bola ao mesmo tempo.
  sqrt(G) = (e1 G + e3 I)(G + e2 I)^-1   (Cayley-Hamilton),  det(G + e2 I) = (e1 e2 - e3)^2 > 0.
  P = (1/3) sum_i sqrt(G)_ii^2,   g_X = P_X - P_nat.
  sigma2(G), det G por Cauchy-Binet (sem cancelamento).

Em cada pedaco [c-delta, c+delta] (Taylor com resto de Lagrange, g analitica real):
  g_X(q) >= g_X(c) - |g_X'(c)| delta - |g_X''(c)/2| delta^2 - sup_pedaco |g_X'''/6| delta^3
  (g(c), g'(c), g''(c) por serie em ponto; g'''/6 por serie avaliada no pedaco inteiro).
Cauda de theta (|n| <= 60 explicito), valida para R <= 9/10 e coeficientes de ordem <= 3:
  sum_{|n|>60} C(n^2,k) R^(n^2-k) <= 2 sum_{n>=61} n^6 R^(n^2-3) <= 4 * 61^6 * R^3718
  (razao entre termos consecutivos <= (62/61)^6 R^123 <= 1/2; conferido no codigo).

COBERTURA (ligacao com as pontas ja provadas):
  ponta forte: (0,1,2,2,3,1) em (0,1/4] (783d194); demais 14 em (0,1/5] (forte14).
  ponta fraca: 15 classes em [q0, 1), q0 = exp(pi^2/(36 ln(1/8))) (1707370); este script
  recalcula q0 e confere que Q_FIM = 0.8765 >= q0.

CRITERIO FIXADO ANTES DE RODAR (prec = 192 bits, intervalo [1/5, 8765/10000]):
  M1  cota inferior certificada de g_X > 0 em TODO pedaco, para as 15 classes; nenhum pedaco
      com falha (profundidade maxima 22)
  M2  Krawczyk de e1 bem-sucedido em todos os pedacos e todos os 16 arranjos, com Y > sqrt3
  M3  cobertura: Q_INI = 1/5 <= limites da ponta forte; Q_FIM >= q0 da ponta fraca
  M4  conferencia numerica (NAO e' prova): g pela formula = g pela raiz PSD (autovetores)
  Se M1..M4 passam: "trecho do meio FECHADO" e, junto com as pontas, LEMA 1 COMPLETO.

Rodar (de C:\\Users\\filho\\PONTE_FOURIER):  python scripts\\L1_meio_certificado.py
Requer: pip install python-flint mpmath
"""
import os, sys, time, json
from fractions import Fraction as Fr
from itertools import combinations, permutations

try:
    from flint import arb, acb, acb_series, ctx
except ImportError:
    sys.exit("Falta python-flint:  pip install python-flint")

ctx.prec = 192

NAT = (0, 1, 2, 3, 2, 1)
Q_INI = Fr(1, 5)
Q_FIM = Fr(8765, 10000)
N0 = 64
PROF_MAX = 22
NMAX = 60

SQ3 = arb(3).sqrt()
OM = [acb(arb(1) / 2, SQ3 / 2) ** j for j in range(6)]


def imagens(a):
    out = []
    for s in range(6):
        out.append(tuple(a[(f + s) % 6] for f in range(6)))
        out.append(tuple(a[(-f + s) % 6] for f in range(6)))
    return out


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


KAPPA2 = {T: gram_det(T) for T in combinations(range(6), 2)}
KAPPA3 = {T: gram_det(T) for T in combinations(range(6), 3)}


def bola_erro(e):
    return acb(arb(0, e), arb(0, e))


def pw(x, m):
    r_ = None
    while m:
        if m & 1:
            r_ = x if r_ is None else r_ * x
        m >>= 1
        if m:
            x = x * x
    return r_


def cauda_theta(R):
    assert R <= arb(9) / 10
    razao = (arb(62) / 61) ** 6 * R ** 123
    assert razao <= arb(1) / 2
    return (4 * arb(61) ** 6 * R ** 3718).upper()      # vale para coeficientes k <= 3


def theta(k, q, cauda):
    s = None
    for n in range(-NMAX, NMAX + 1):
        if (n - k) % 6 == 0:
            term = pw(q, n * n) if n else (q * 0 + 1)
            s = term if s is None else s + term
    if isinstance(s, acb_series):
        L_ = len(s.coeffs())
        return s + acb_series([bola_erro(cauda)] * L_, prec=L_)
    return s + bola_erro(cauda)


def const(x):
    return x.coeffs()[0] if isinstance(x, acb_series) else x


def krawczyk_e1(s2, e3):
    """s2, e3: arb (enclosures validas para todo o pedaco). Retorna arb com a raiz unica de F
    em (sqrt3, inf), ou None.  Krawczyk: K(Y) = m - F(m)/F'(m) + (1 - F'(Y)/F'(m))(Y - m);
    se K(Y) esta no interior de Y, ha raiz unica em Y; e toda raiz em Y esta em K(Y)."""
    s2m, e3m = float(s2.mid()), float(e3.mid())
    y = 3.0
    for _ in range(60):                          # aproximacao (Newton a partir de 3)
        F = (y * y - 3) ** 2 / 4 - 2 * e3m * y - s2m
        dF = y * (y * y - 3) - 2 * e3m
        y -= F / dF
    m = arb(y)
    base = arb(1e-12) + 4 * (s2.rad() + e3.rad())
    for tent in range(12):
        w = base * 4 ** tent
        Y = arb(y, w.upper())
        if not (Y.lower() > SQ3):
            return None
        Fm = (m * m - 3) ** 2 / 4 - 2 * e3 * m - s2
        dFm = m * (m * m - 3) - 2 * e3
        dFY = Y * (Y * Y - 3) - 2 * e3
        K = m - Fm / dFm + (1 - dFY / dFm) * (Y - m)
        if (K - m).abs_upper() < w * arb(99) / 100:
            break
    else:
        return None
    for _ in range(8):                           # refinamento: a raiz continua em K(Y)
        Y = K
        mm = arb(Y.mid())
        Fm = (mm * mm - 3) ** 2 / 4 - 2 * e3 * mm - s2
        dFm = mm * (mm * mm - 3) - 2 * e3
        dFY = Y * (Y * Y - 3) - 2 * e3
        K2 = mm - Fm / dFm + (1 - dFY / dFm) * (Y - mm)
        if K2.rad() < K.rad():
            K = K2
    return K


def P_serie(q, lab, cauda, ordem):
    Q = acb_series([q, 1], prec=ordem + 1)
    th = [theta(k, Q, cauda) for k in range(4)]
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
    s2 = d3 = None
    for T, kap in KAPPA2.items():
        t_ = w[T[0]] * w[T[1]] * kap
        s2 = t_ if s2 is None else s2 + t_
    for T, kap in KAPPA3.items():
        t_ = w[T[0]] * w[T[1]] * w[T[2]] * kap
        d3 = t_ if d3 is None else d3 + t_
    # valores reais (q real): parte real da enclosure complexa contem o valor verdadeiro
    s2c, d3c = const(s2).real, const(d3).real
    if not (d3c > 0):
        return None
    e3c = d3c.sqrt()
    e1c = krawczyk_e1(s2c, e3c)
    if e1c is None:
        return None
    e3 = d3.sqrt()
    E1 = acb_series([acb(e1c)], prec=ordem + 1)
    for _ in range(3):                      # Newton em series (ordem 1->2->4->8), termo cte fixo
        Fs = (E1 * E1 - 3) ** 2 / 4 - 2 * e3 * E1 - s2
        dFs = E1 * (E1 * E1 - 3) - 2 * e3
        E1 = E1 - Fs / dFs
        E1 = acb_series([acb(e1c)] + E1.coeffs()[1:], prec=ordem + 1)
    e1 = E1
    e2 = (e1 * e1 - 3) / 2
    M = [[G[i][j] + e2 if i == j else G[i][j] for j in range(3)] for i in range(3)]
    N = [[e1 * G[i][j] + e3 if i == j else e1 * G[i][j] for j in range(3)] for i in range(3)]
    dM = (e1 * e2 - e3) ** 2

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
    return (Xd[0] * Xd[0] + Xd[1] * Xd[1] + Xd[2] * Xd[2]) / 3


def main():
    t0 = time.time()
    base = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
    pasta = os.path.join(base, "resultados", "L1_meio")
    os.makedirs(pasta, exist_ok=True)

    classes = {}
    for a in set(permutations((0, 1, 1, 2, 2, 3))):
        classes.setdefault(min(imagens(a)), []).append(a)
    conc = sorted(X for X in classes if X != NAT)
    assert len(conc) == 15
    todos = [NAT] + conc

    # M3: cobertura
    p0 = arb(1) / 8
    q0 = (arb.pi() ** 2 / (36 * p0.log())).exp()
    qfim = arb(Q_FIM.numerator) / Q_FIM.denominator
    M3 = bool(qfim >= q0) and Q_INI <= Fr(1, 5)

    fila = [(Q_INI + (Q_FIM - Q_INI) * j / N0, Q_INI + (Q_FIM - Q_INI) * (j + 1) / N0, 0) for j in range(N0)]
    aceitos, falhas, falhas_kraw, maxprof = 0, [], 0, 0
    minimo = {X: None for X in conc}          # (cota inferior, q) por classe
    M2 = True
    while fila:
        a, b, prof = fila.pop()
        cF = (a + b) / 2
        dF = (b - a) / 2
        c = acb(arb(cF.numerator) / cF.denominator)
        delta = arb(dF.numerator) / dF.denominator
        bola = acb(arb(arb(cF.numerator) / cF.denominator, delta.upper()))
        R = (arb(b.numerator) / b.denominator).upper()
        ct = cauda_theta(R)
        ok, res = True, {}
        for X in todos:
            try:
                s1 = P_serie(c, X, ct, 2)          # g(c), g'(c), g''(c)/2
                s2 = P_serie(bola, X, ct, 3)       # g'''/6 no pedaco inteiro
            except ValueError:
                s1 = s2 = None
            if s1 is None or s2 is None:
                ok = False
                falhas_kraw += 1
                break
            res[X] = (s1, s2)
        cotas = {}
        if ok:
            k1n = res[NAT][0].coeffs()
            k2n = res[NAT][1].coeffs()
            for X in conc:
                k1 = res[X][0].coeffs()
                k2 = res[X][1].coeffs()
                g0 = (k1[0] - k1n[0]).real
                g1 = (k1[1] - k1n[1]).real
                g2 = (k1[2] - k1n[2]).real
                g3 = (k2[3] - k2n[3]).real
                inf = g0 - abs(g1) * delta - abs(g2) * delta ** 2 - abs(g3) * delta ** 3
                if not (inf > 0):
                    ok = False
                    break
                cotas[X] = inf.lower()
        if not ok:
            if prof < PROF_MAX:
                m = (a + b) / 2
                fila += [(a, m, prof + 1), (m, b, prof + 1)]
            else:
                falhas.append((float(a), float(b)))
            continue
        aceitos += 1
        maxprof = max(maxprof, prof)
        for X in conc:
            if minimo[X] is None or cotas[X] < minimo[X][0]:
                minimo[X] = (cotas[X], float(cF))

    M1 = len(falhas) == 0 and aceitos > 0
    M2 = len(falhas) == 0      # todo pedaco aceito passou pelo Krawczyk de e1 nos 16 arranjos

    L = ["L1_meio_certificado   q em [1/5, 0.8765]   prec = 192 bits",
         f"pedacos aceitos: {aceitos} (prof. max {maxprof}); com falha: {len(falhas)};"
         f" tentativas com Krawczyk/serie nao conclusivo (refinadas): {falhas_kraw}",
         f"cobertura: q0 da ponta fraca = {float(q0.mid()):.7f} <= Q_FIM = 0.8765 ; Q_INI = 1/5",
         "classe              menor cota inferior certificada de g_X   (em q ~)"]
    for X in conc:
        if minimo[X] is not None:
            L.append(f"{str(X):18}  {float(minimo[X][0].mid()):.4e}          ({minimo[X][1]:.4f})")

    # M4: conferencia numerica (NAO faz parte da prova)
    try:
        import mpmath as mp
        mp.mp.dps = 40

        def P_v(qv, lab):
            th = [sum(qv ** ((k + 6 * m) ** 2) for m in range(-12, 13)) for k in range(4)]
            Sv = sum(th[lab[f]] ** 2 for f in range(6))
            w = [th[lab[f]] ** 2 / Sv for f in range(6)]
            om = mp.exp(2j * mp.pi / 6)
            G = mp.matrix(3, 3)
            for a_ in range(3):
                for b_ in range(3):
                    G[a_, b_] = sum(w[f] * om ** (f * (a_ - b_)) for f in range(6))
            E, Qm = mp.eighe(G)
            Xs = Qm * mp.diag([mp.sqrt(e) for e in E]) * Qm.H
            return mp.re(sum(Xs[i, i] ** 2 for i in range(3)) / 3)

        pior = mp.mpf(0)
        ct = cauda_theta(arb(88) / 100)     # cobre q <= 0.8765
        for qv in ("0.2", "0.5", "0.8765"):
            qa = acb(arb(qv))
            pn = P_serie(qa, NAT, ct, 1).coeffs()[0].real
            for X in conc[:5]:
                px = P_serie(qa, X, ct, 1).coeffs()[0].real
                gf = mp.mpf((px - pn).mid().str(35, radius=False))
                gv = P_v(mp.mpf(qv), X) - P_v(mp.mpf(qv), NAT)
                pior = max(pior, abs(gf - gv))
        M4 = pior < mp.mpf("1e-25")
        L.append(f"M4 conferencia numerica: pior |g(formula) - g(autovetores)| = {mp.nstr(pior, 3)}")
    except Exception as e:
        M4 = False
        L.append(f"M4 conferencia falhou: {e}")

    res_ = dict(M1=M1, M2=M2, M3=M3, M4=M4)
    for k, v in res_.items():
        L.append(f"{k}: {'PASSOU' if v else 'FALHOU'}")
    if falhas:
        L.append(f"pedacos com falha (primeiros 10): {falhas[:10]}")
    L.append(f"tempo: {time.time() - t0:.1f} s")
    if all(res_.values()):
        L.append("RESULTADO: trecho do meio FECHADO - g_X > 0 para as 15 classes em [1/5, 0.8765];"
                 " com as pontas: LEMA 1 COMPLETO (d=3, gaussiana, 1 copia)")
    else:
        L.append("RESULTADO: trecho do meio NAO fechou - falhou " + ",".join(k for k, v in res_.items() if not v))
    txt = "\n".join(L)
    print(txt)
    with open(os.path.join(pasta, "relatorio_meio.txt"), "w", encoding="utf-8") as fh:
        fh.write(txt + "\n")
    with open(os.path.join(pasta, "resumo_meio.json"), "w", encoding="utf-8") as fh:
        json.dump({**{k: bool(v) for k, v in res_.items()}, "pedacos": aceitos,
                   "minimos": {str(X): [float(minimo[X][0].mid()), minimo[X][1]] for X in conc if minimo[X]}},
                  fh, indent=2)


if __name__ == "__main__":
    main()
