# -*- coding: utf-8 -*-
"""
L1_fraca_certificada.py  -  PONTE_FOURIER, Lema 1, ponta FRACA (q -> 1), 15 classes de uma vez

Autor: Jayme Rodini Filho (ORCID 0009-0001-6018-1507) - ideia e direcao da pesquisa
Script: escrito com Claude (Anthropic), sob direcao do autor.

TIPO: PROVA assistida por computador (aritmetica de bolas Arb / python-flint).

Variavel: p = exp(-pi/sigma^2) = exp(pi^2/(36 ln q))  (Poisson exato; q -> 1  <=>  p -> 0).
  vt_k(p) = 1 + 2 sum_{j>=1} p^(j^2) cos(pi j k/3)   (theta_k = vt_k / sigma; o fator some em w)
  w_f = vt_{rot f}^2 / S,  S = sum_f vt_{rot f}^2,   G = I + E,  diag(E) = 0 exato (sum w = 1),
  E_ab = c_{a-b},  c_k = sum_f w_f omega^(f k).
  sqrt(G) = sum_n binom(1/2,n) E^n   (serie binomial; converge se ||E|| < 1)
  P = (1/3) sum_i sqrt(G)_ii^2,   g_X = P_X - P_nat,   c_{2,X} = (2/27)(|U2|^2+|U3|^2) exato
  (derivacao simbolica e tabela: commit e1ab2db).

PROVA (para cada uma das 15 classes X, disco fechado |p| <= rho = 1/8):
  (1) ||E|| <= ||E||_F < 1 no disco: cada entrada c_k e' analitica, |c_k| atinge o maximo no
      circulo; e S != 0 (|S-6| < 6).  Entao sqrt(I+E) e' analitica no disco e, para p real em
      (0,rho), e' a raiz PSD verdadeira (E hermitiana, I+E > 0).  Logo g_X e' analitica no disco.
  (2) h_X = g_X - c_{2,X} p^2 tem zero de ordem >= 3 em p=0 (conta simbolica, commit e1ab2db;
      conferencia numerica abaixo).
  (3) H_X = cota certificada de max|h_X| no circulo |p| = rho (arcos + forma de Taylor).
  (4) h_X/p^3 analitica => |h_X(p)| <= H_X (|p|/rho)^3 no disco (principio do maximo).
      Logo g_X(p) >= c_{2,X} p^2 - H_X p^3/rho^3 > 0  para  0 < p < c_{2,X} rho^3 / H_X.
  (5) p0 = min(rho, min_X c_{2,X} rho^3 / H_X) (fracao exata, arredondada para baixo).
  (6) p(q) = exp(pi^2/(36 ln q)) e' DECRESCENTE em q em (0,1) (derivada = p*(-pi^2/36)/(q ln^2 q) < 0).
      Logo p em (0, p0]  <=>  q em [q0, 1),  q0 = exp(pi^2/(36 ln p0));  usamos q0 arredondado
      para CIMA (intervalo coberto fica menor, nunca maior).
  Reflexao: S, h reais no eixo real; c_k(conj p) = conj(c_{-k}(p))  =>  basta o semicirculo
  superior, tomando max(|c_k|,|c_-k|).

Avaliacao no circulo: serie binomial truncada em n <= NB (funcao analitica h_N) + cauda
  |sum_{n>NB} binom(1/2,n) E^n| <= kap^(NB+1)/(1-kap), somada no fim como perturbacao de P.
  Em cada arco (centro c, raio eps >= distancia ao arco; corda dentro do disco):
  |h_N(p)| <= |h_N(c)| + eps |h_N'(c)| + eps^2 sup_bola |h_N''/2|.
  Cauda de theta em todos os coeficientes: j >= 13, R <= 1/2: <= 2 R^84/(1-R).

CRITERIO FIXADO ANTES DE RODAR (rho = 1/8, prec = 256 bits, NB = 60):
  F1  sup|S-6| < 6 no disco, para os 16 arranjos
  F2  kappa = sup ||E||_F < 1 no disco, para os 16 arranjos
  F3  zero de ordem >= 3 de h_X: conta simbolica (e1ab2db) + conferencia numerica
      (coeficientes p^0, p^1 nulos e p^2 = c_2 exato, erro < 1e-20)
  F4  H_X certificado para as 15 classes, nenhum arco com falha
  F5  p0 > 0 exato;  meta: p0 = rho = 1/8
  F6  q0 calculado pela relacao exata, orientacao invertida verificada (p(q0_up) <= p0)
  Se F1..F6 passam: "ponta fraca FECHADA: g_X(q) > 0 para as 15 classes, q em [q0, 1)".
  Coeficientes exploratorios de p^3 NAO sao usados.

Rodar (de C:\\Users\\filho\\PONTE_FOURIER):  python scripts\\L1_fraca_certificada.py
Requer: pip install python-flint mpmath
"""
import os, sys, time, json
from fractions import Fraction as Fr
from itertools import permutations

try:
    from flint import arb, acb, acb_series, ctx
except ImportError:
    sys.exit("Falta python-flint:  pip install python-flint")

ctx.prec = 256

RHO_FR = Fr(1, 8)
NB = 60                 # termos da serie binomial
JMAX = 12               # theta: j = 1..12 explicito, cauda j >= 13
K0 = 64                 # arcos iniciais no semicirculo
PROF_MAX = 14
NAT = (0, 1, 2, 3, 2, 1)

RHO = arb(1) / 8
OM = [acb(arb(1) / 2, arb(3).sqrt() / 2) ** j for j in range(6)]
COSJ = {(j, k): [arb(1), arb(1) / 2, arb(-1) / 2, arb(-1), arb(-1) / 2, arb(1) / 2][(j * k) % 6]
        for j in range(1, JMAX + 1) for k in range(4)}           # cos(pi j k / 3) exato
BINOM = [arb(1)]
for n in range(1, NB + 1):                                        # binom(1/2, n) exato
    BINOM.append(BINOM[-1] * (arb(1) / 2 - (n - 1)) / n)


# ------------------------------------------------------------------ classes e c2 exato
def imagens(a):
    out = []
    for s in range(6):
        out.append(tuple(a[(f + s) % 6] for f in range(6)))
        out.append(tuple(a[(-f + s) % 6] for f in range(6)))
    return out


_U = {0: Fr(1), 1: Fr(1, 2), 2: Fr(-1, 2), 3: Fr(-1)}
_C = [Fr(1), Fr(1, 2), Fr(-1, 2), Fr(-1), Fr(-1, 2), Fr(1, 2)]


def mod2(a, k):
    u = [_U[x] for x in a]
    return sum(u[f] * u[g] * _C[(k * (f - g)) % 6] for f in range(6) for g in range(6))


def c2_exato(a):
    return Fr(2, 27) * (mod2(a, 2) + mod2(a, 3))


# ------------------------------------------------------------------ funcoes analiticas
def bola_erro(e):
    return acb(arb(0, e), arb(0, e))


def mais_erro(x, e):
    if isinstance(x, acb_series):
        L_ = len(x.coeffs())
        return x + acb_series([bola_erro(e)] * L_, prec=L_)
    return x + bola_erro(e)


def pw(x, m):
    r_ = None
    while m:
        if m & 1:
            r_ = x if r_ is None else r_ * x
        m >>= 1
        if m:
            x = x * x
    return r_


def vtheta(p, cauda):
    """vt_k(p), k=0..3, com cauda rigorosa (j>=13) em todos os coeficientes."""
    pot = {j: pw(p, j * j) for j in range(1, JMAX + 1)}
    out = []
    for k in range(4):
        s = None
        for j in range(1, JMAX + 1):
            t = pot[j] * (2 * COSJ[(j, k)])
            s = t if s is None else s + t
        out.append(mais_erro(s + 1, cauda))
    return out


def const(x):
    return x.coeffs()[0] if isinstance(x, acb_series) else x


def entradas(p, lab, cauda):
    vt = vtheta(p, cauda)
    S = vt[lab[0]] ** 2
    for f in range(1, 6):
        S = S + vt[lab[f]] ** 2
    w = [vt[lab[f]] ** 2 / S for f in range(6)]
    c = {}
    for k in (-2, -1, 1, 2):
        acc = w[0] * OM[0]
        for f in range(1, 6):
            acc = acc + w[f] * OM[(f * k) % 6]
        c[k] = acc
    return S, c


def diag_raiz(c, zero):
    """diagonal de sum_{n<=NB} binom(1/2,n) E^n por Horner (E com diagonal 0)."""
    E = [[zero if a == b else c[a - b] for b in range(3)] for a in range(3)]
    X = [[zero + (BINOM[NB] if a == b else 0) for b in range(3)] for a in range(3)]
    for n in range(NB - 1, -1, -1):
        Y = [[None] * 3 for _ in range(3)]
        for a in range(3):
            for b in range(3):
                acc = E[a][0] * X[0][b] + E[a][1] * X[1][b] + E[a][2] * X[2][b]
                Y[a][b] = acc + BINOM[n] if a == b else acc
        X = Y
    return [X[i][i] for i in range(3)]


def avalia(p, lab, cauda, ordem):
    P_ = p if ordem == 0 else acb_series([p, 1], prec=ordem + 1)
    zero = P_ * 0
    S, c = entradas(P_, lab, cauda)
    Xd = diag_raiz(c, zero)
    Pn = (Xd[0] * Xd[0] + Xd[1] * Xd[1] + Xd[2] * Xd[2]) / 3
    m = {k: abs(const(c[k])).upper() for k in c}
    aux = dict(S6=abs(const(S) - 6).upper(),
               M1=max(m[1], m[-1]), M2=max(m[2], m[-2]),
               Y=max(abs(const(x)).upper() for x in Xd))
    return Pn, aux


def cauda_theta(R):
    assert R < arb(1) / 2
    return (2 * R ** 84 / (1 - R)).upper()


def arco(f0, f1):
    a0 = arb(f0.numerator) / f0.denominator
    a1 = arb(f1.numerator) / f1.denominator
    fm = (a0 + a1) / 2
    c = acb(RHO * (arb.pi() * fm).cos(), RHO * (arb.pi() * fm).sin())
    eps = (RHO * arb.pi() * (a1 - a0) / 2).upper()
    return c, eps


def up(x):
    return Fr(arb(x).upper().mid().str(30, radius=False)) + Fr(1, 10 ** 25)


def main():
    t0 = time.time()
    base = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
    pasta = os.path.join(base, "resultados", "L1_fraca")
    os.makedirs(pasta, exist_ok=True)

    classes = {}
    for a in set(permutations((0, 1, 1, 2, 2, 3))):
        classes.setdefault(min(imagens(a)), []).append(a)
    conc = sorted(r for r in classes if r != NAT)
    assert len(conc) == 15
    C2 = {X: c2_exato(X) for X in conc}
    assert all(C2[X] > 0 for X in conc) and c2_exato(NAT) == 0
    C2A = {X: arb(C2[X].numerator) / C2[X].denominator for X in conc}
    alvo = {X: C2A[X] * RHO ** 2 / 2 for X in conc}      # meta por arco (p0 = rho com folga 2)
    todos = [NAT] + conc

    sup = {X: dict(S6=arb(0), M1=arb(0), M2=arb(0)) for X in todos}
    H = {X: arb(0) for X in conc}
    fila = [(Fr(j, K0), Fr(j + 1, K0), 0) for j in range(K0)]
    aceitos, falhas, maxprof = 0, [], 0
    while fila:
        f0, f1, prof = fila.pop()
        c, eps = arco(f0, f1)
        bola = c + bola_erro(eps)
        Rb = abs(bola).upper()
        ct = cauda_theta(Rb)
        ok, res = True, {}
        try:
            for X in todos:
                P1, a1 = avalia(c, X, ct, 1)
                P2, a2 = avalia(bola, X, ct, 2)
                kap = (4 * a2["M1"] ** 2 + 2 * a2["M2"] ** 2).sqrt().upper()
                if not kap < 1:
                    ok = False
                    break
                tau = (kap ** (NB + 1) / (1 - kap)).upper()
                cauda_P = (tau * (2 * a2["Y"] + tau)).upper()    # (1/3)*3 termos
                res[X] = (P1, P2, a2, cauda_P)
        except ValueError:
            ok = False
        cotas = {}
        if ok:
            P1n, P2n, _, cpn = res[NAT]
            for X in conc:
                P1, P2, _, cp = res[X]
                h1 = (P1 - P1n - acb_series([c, 1], prec=2) ** 2 * C2A[X]).coeffs()
                h2 = (P2 - P2n - acb_series([bola, 1], prec=3) ** 2 * C2A[X]).coeffs()
                cot = abs(h1[0]) + eps * abs(h1[1]) + eps * eps * abs(h2[2]) + cp + cpn
                if not (cot.is_finite() and cot < alvo[X]):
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
        for X in conc:
            H[X] = max(H[X], cotas[X])
        for X in todos:
            a2 = res[X][2]
            for k in ("S6", "M1", "M2"):
                sup[X][k] = max(sup[X][k], a2[k])

    # ------------------------------------------------------------------ criterios
    L = ["L1_fraca_certificada   rho = 1/8   prec = 256 bits   NB = %d" % NB,
         f"arcos aceitos no semicirculo superior: {aceitos} (prof. max {maxprof}); com falha: {len(falhas)}"]
    rho = RHO_FR
    F1 = all(up(sup[X]["S6"]) < 6 for X in todos)
    kaps = {X: (4 * sup[X]["M1"] ** 2 + 2 * sup[X]["M2"] ** 2).sqrt() for X in todos}
    F2 = all(up(kaps[X]) < 1 for X in todos)
    lim = {}
    L.append("classe              c2 exato   H_X (circulo)     c2*rho^3/H_X     kappa_X")
    for X in conc:
        Hx = up(H[X])
        lim[X] = C2[X] * rho ** 3 / Hx if Hx > 0 else Fr(10 ** 9)
        L.append(f"{str(X):18} {str(C2[X]):>8}   {float(Hx):.4e}      {float(lim[X]):.5f}"
                 f"        {float(up(kaps[X])):.4f}")
    L.append(f"natural            kappa = {float(up(kaps[NAT])):.4f}   sup|S-6| = {float(up(sup[NAT]['S6'])):.4f}")
    F4 = (len(falhas) == 0 and aceitos > 0)
    p0 = min([rho] + [x for x in lim.values()])
    if p0 < rho:                                   # condicao estrita: p < c2 rho^3/H
        p0 = Fr(int(p0 * 10 ** 12) - 1, 10 ** 12)
    F5 = p0 > 0
    L.append(f"p0 = {p0} = {float(p0):.6f}   (meta: 1/8)")

    # F6: conversao p -> q (orientacao invertida)
    p0a = arb(p0.numerator) / p0.denominator
    q0 = (arb.pi() ** 2 / (36 * p0a.log())).exp()
    q0_up = Fr(q0.upper().mid().str(30, radius=False)) + Fr(1, 10 ** 25)
    q0u = arb(q0_up.numerator) / q0_up.denominator
    p_em_q0u = (arb.pi() ** 2 / (36 * q0u.log())).exp()
    F6 = bool(p_em_q0u <= p0a) and bool(q0u < 1)
    sig2 = arb.pi() / (1 / p0a).log()
    L.append(f"q0 = exp(pi^2/(36 ln p0)) <= {float(q0_up):.6f}   (sigma^2 <= {float(up(sig2)):.6f});"
             f"  p(q0_up) = {float(p_em_q0u.mid()):.6f} <= p0")

    # F3: conferencia numerica dos coeficientes (NAO e' prova; a ordem 3 vem da conta simbolica)
    F3 = True
    try:
        import mpmath as mp
        mp.mp.dps = 50
        K, r = 16, arb(1) / 1000
        ct = cauda_theta(r)
        vals_nat = []
        pts = []
        for j in range(K):
            ang = arb.pi() * 2 * j / K
            pts.append(acb(r * ang.cos(), r * ang.sin()))
        vals_nat = [avalia(pt, NAT, ct, 0)[0] for pt in pts]
        pior = mp.mpf(0)
        for X in conc:
            v = [avalia(pts[j], X, ct, 0)[0] - vals_nat[j] for j in range(K)]
            vm = [mp.mpc(x.real.mid().str(45, radius=False), x.imag.mid().str(45, radius=False)) for x in v]
            for n in range(3):
                cn = sum(vm[j] * mp.exp(-2j * mp.pi * n * j / K) for j in range(K)) / K / mp.mpf("0.001") ** n
                alvo_n = mp.mpf(C2[X].numerator) / C2[X].denominator if n == 2 else 0
                pior = max(pior, abs(mp.re(cn) - alvo_n))
        F3 = pior < mp.mpf("1e-20")
        L.append(f"F3 conferencia numerica: pior |coef(p^0,p^1,p^2) - exato| = {mp.nstr(pior, 3)}")
    except Exception as e:
        F3 = False
        L.append(f"F3 conferencia falhou: {e}")

    res = dict(F1=F1, F2=F2, F3=F3, F4=F4, F5=F5, F6=F6)
    for k, v in res.items():
        L.append(f"{k}: {'PASSOU' if v else 'FALHOU'}")
    if falhas:
        L.append(f"arcos com falha (primeiros 10): {falhas[:10]}")
    L.append(f"tempo: {time.time() - t0:.1f} s")
    if all(res.values()):
        L.append(f"RESULTADO: ponta fraca FECHADA - g_X > 0 para as 15 classes em p em (0, {p0}], "
                 f"isto e' q em [{float(q0_up):.6f}, 1)")
    else:
        L.append("RESULTADO: ponta fraca NAO fechou - falhou " + ",".join(k for k, v in res.items() if not v))
    txt = "\n".join(L)
    print(txt)
    with open(os.path.join(pasta, "relatorio_certificado.txt"), "w", encoding="utf-8") as fh:
        fh.write(txt + "\n")
    with open(os.path.join(pasta, "resumo_certificado.json"), "w", encoding="utf-8") as fh:
        json.dump({**{k: bool(v) for k, v in res.items()}, "p0": str(p0), "q0_up": str(float(q0_up)),
                   "H": {str(X): float(up(H[X])) for X in conc}}, fh, indent=2)


if __name__ == "__main__":
    main()
