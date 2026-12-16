# -*- coding: utf-8 -*-
"""
L1_cauda_certificada.py  -  PONTE_FOURIER, Lema 1 (ponta de ruido forte, q -> 0)

Autor: Jayme Rodini Filho (ORCID 0009-0001-6018-1507) - ideia e direcao da pesquisa
Script: escrito com Claude (Anthropic), sob direcao do autor.

TIPO: PROVA assistida por computador (aritmetica de bolas Arb / python-flint).

Modelo: d=3, N=6, 1 copia, gaussiana periodizada, q = exp(-pi*sigma^2/36).
g(q) = P_acerto(concorrente 0,1,2,2,3,1) - P_acerto(natural 0,1,2,3,2,1).

(a) g se estende como funcao ANALITICA ao disco fechado |q| <= r, r = 1/4, e
    coincide com a P_acerto verdadeira em (0, r).  Entao a serie formal ja
    validada (commit b6f7a82) E a serie de Taylor de g.
(c) h = g - T11 (T11 = serie ate q^11, coeficientes exatos) tem zero de ordem 12
    em q=0, logo |h(q)| <= H*(|q|/r)^12 no disco, H = max|h| no circulo |q|=r.
    Com isso: g(q) > 0 para todo q em (0, q0].

Construcao analitica (cada peca e' funcao analitica no disco):
  w_f = theta_{rot(f)}^2 / S,   G = V diag(w) V*,  V[a][f] = omega^(f a)
  c2 = sigma2(G) = sum_{|T|=2} w_T kappa2(T),  c3 = det G = sum_{|T|=3} w_T kappa3(T)
       (Cauchy-Binet: kappa constantes >= 0, sem cancelamento)
  lambda1 = raiz de z^3 - 3z^2 + c2 z - c3 perto de 3 (tr G = 3 exato)
  a = (3-lambda1)/q^2 = (c2/l1 - c3/l1^2)/q^2,   b = c3/(l1 q^4)
  p = sqrt(b), s = sqrt(a+2p), mu1 = sqrt(l1)
  e1 = mu1 + q s,  e2 = mu1 q s + q^2 p,  e3 = mu1 q^2 p
  X = (e1 G + e3 I)(G + e2 I)^-1   (= raiz PSD de G para q real em (0,r))
  det(G + e2 I) = (den*q*s)^2,  den = l1 + mu1 q s + q^2 p
  P = (X00^2 + X11^2 + X22^2)/3
  Em q=0 so' pode haver polo; e' removivel porque em q real > 0 vale |X_ij| <= 1.

CRITERIO FIXADO ANTES DA RODADA OFICIAL (r = 1/4, prec = 256 bits):
  C1  sup|S-1| < 1                      (S nao zera no disco)
  C2  4 > 4*sup|c2| + sup|c3|           (Rouche no circulo |z-3| = 1: lambda1 simples)
  C3  phi(Z0) contido em Z0 em todo arco (Z0 = caixa de meia-largura 0.7 em volta de 3)
  C4  sup|b-1| < 1                      (raiz principal de b analitica)
  C5  sup|a-10/3| + 2*sup|b-1| < 16/3   (raiz principal de a+2p analitica, s != 0)
  C6  sup|den-3| < 3                    (den != 0)
  C7  2/9 - (88/243) r^3 - (746/729) r^4 - H/r^7 > 0     (conta exata com fracoes)
      => g(q)/q^7 > 0 em todo (0, 1/4]
  "sup" = sup no disco = sup no circulo (principio do maximo); por reflexao
  (funcoes reais no eixo real) basta o semicirculo superior.
  Se C1..C7 passam: "Lema 1 (ponta forte) FECHADO em (0, 1/4]".
  Se algum falha: registrar a falha no Git, sem trocar o criterio depois.

Cobertura do circulo: arcos; em cada arco, centro c e raio eps (todo ponto do arco
esta a distancia <= eps de c; o segmento [c,q] e' corda, fica dentro do disco):
  |h(q)| <= |h(c)| + eps*|h'(c)| + eps^2 * sup_{bola}|h''/2|
  (h(c), h'(c) por serie de Taylor em ponto; h''/2 por serie avaliada na bola).

Conferencias numericas no final NAO fazem parte da prova.

Rodar (de C:\\Users\\filho\\PONTE_FOURIER):  python scripts\\L1_cauda_certificada.py
Requer: pip install python-flint mpmath
"""
import os, sys, time, json
from fractions import Fraction as Fr
from itertools import combinations

try:
    from flint import arb, acb, acb_series, ctx
except ImportError:
    sys.exit("Falta python-flint:  pip install python-flint")

ctx.prec = 256

# ------------------------------------------------------------------ dados fixos
NAT = (0, 1, 2, 3, 2, 1)
CON = (0, 1, 2, 2, 3, 1)
R_FR = Fr(1, 4)
T11 = {7: Fr(2, 9), 8: Fr(4, 27), 9: Fr(14, 27), 10: Fr(-88, 243), 11: Fr(-746, 729)}
H_ALVO = 1e-5          # meta de refinamento por arco (C7 exige H < ~1.297e-5)
K0 = 256               # arcos iniciais no semicirculo
PROF_MAX = 16

R = arb(1) / 4
BOX = arb(7) / 10
SQ3 = arb(3).sqrt()
OMEGA = acb(arb(1) / 2, SQ3 / 2)
OM = [OMEGA ** j for j in range(6)]
T11_ARB = {n: arb(c.numerator) / c.denominator for n, c in T11.items()}


def bola_erro(e):
    return acb(arb(0, e), arb(0, e))


def det3(M):
    return (M[0][0] * (M[1][1] * M[2][2] - M[1][2] * M[2][1])
            - M[0][1] * (M[1][0] * M[2][2] - M[1][2] * M[2][0])
            + M[0][2] * (M[1][0] * M[2][1] - M[1][1] * M[2][0]))


# constantes de Cauchy-Binet: kappa_k(T) = det(V_T^* V_T) (Gram das colunas T de V)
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


def pw(x, m):
    """x^m por quadrados sucessivos (serve para acb e acb_series)."""
    r_ = None
    while m:
        if m & 1:
            r_ = x if r_ is None else r_ * x
        m >>= 1
        if m:
            x = x * x
    return r_


def theta(k, q, cauda):
    """Soma |n|<=30 + cauda rigorosa em TODOS os coeficientes (valor e derivadas).
    Valor: sum_{|n|>30} |q|^(n^2) <= 2 R^961/(1-R^62).
    Coef. j<=2 de theta(q+x): <= 2 sum_{n>=31} C(n^2,j) R^(n^2-j) <= 2 sum n^4 R^(n^2-2)
    <= 2 sum R^(n^2/2) <= 2 R^480/(1-R^31)   (pois n^4 R^(n^2/2-2) <= 1 para n>=31, R<=1/2).
    'cauda' = o maior dos dois (o segundo)."""
    s = None
    for n in range(-30, 31):
        if (n - k) % 6 == 0:
            term = pw(q, n * n) if n else (q * 0 + 1)
            s = term if s is None else s + term
    if isinstance(s, acb_series):
        L_ = len(s.coeffs())
        return s + acb_series([bola_erro(cauda)] * L_, prec=L_)
    return s + bola_erro(cauda)


def const(x):
    return x.coeffs()[0] if isinstance(x, acb_series) else x


def pecas(q, lab, cauda):
    """Calcula S, G, c2, c3 (q pode ser acb ou acb_series)."""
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
    c2 = None
    for T, kap in KAPPA2.items():
        term = w[T[0]] * w[T[1]] * kap
        c2 = term if c2 is None else c2 + term
    c3 = None
    for T, kap in KAPPA3.items():
        term = w[T[0]] * w[T[1]] * w[T[2]] * kap
        c3 = term if c3 is None else c3 + term
    return S, G, c2, c3


def lambda1_const(c2, c3):
    """Enclosure de lambda1 (ponto fixo de phi). Retorna None se C3 falhar."""
    Z0 = acb(arb(3, BOX), arb(0, BOX))
    phi = lambda z: 3 - c2 / z + c3 / (z * z)
    Z = phi(Z0)
    if not Z0.contains(Z):
        return None
    for _ in range(40):
        Z = phi(Z)
    return Z


def P_e_mais(q, lab, cauda, ordem):
    """Avalia P (e pecas auxiliares) em q acb (ordem=0) ou como serie em q+x (ordem>=1)."""
    if ordem == 0:
        Q = q
    else:
        Q = acb_series([q, 1], prec=ordem + 1)
    S, G, c2, c3 = pecas(Q, lab, cauda)
    l1c = lambda1_const(const(c2), const(c3))
    if l1c is None:
        return None
    if ordem == 0:
        L1 = l1c
    else:
        L1 = acb_series([l1c], prec=ordem + 1)
        for _ in range(3):   # Newton em series: ordem dobra a cada passo (1->2->4->8)
            chi = L1 * L1 * L1 - 3 * L1 * L1 + c2 * L1 - c3
            dchi = 3 * L1 * L1 - 6 * L1 + c2
            L1 = L1 - chi / dchi
            # o passo exato de Newton preserva o termo constante (chi(lambda1)=0);
            # recolocar a enclosure l1c mantem a inclusao e evita alargamento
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
    # identidade exata: det(G + e2 I) = prod(mu_k^2 + e2) = (e1 e2 - e3)^2 = (den*q*s)^2
    # (evita o cancelamento do det direto de uma matriz quase de posto 1)
    dM = (den * Q * s) ** 2

    def cof(i, j):
        r_ = [x for x in range(3) if x != i]
        c_ = [x for x in range(3) if x != j]
        m = M[r_[0]][c_[0]] * M[r_[1]][c_[1]] - M[r_[0]][c_[1]] * M[r_[1]][c_[0]]
        return m if (i + j) % 2 == 0 else -m

    # so' a diagonal de X = N adj(M)/det(M):  X_ii = sum_k N_ik cof(i,k) / det(M)
    Xd = []
    for i in range(3):
        acc = N[i][0] * cof(i, 0)
        for k in range(1, 3):
            acc = acc + N[i][k] * cof(i, k)
        Xd.append(acc / dM)
    P = (Xd[0] * Xd[0] + Xd[1] * Xd[1] + Xd[2] * Xd[2]) / 3
    aux = dict(S1=abs(const(S) - 1).upper(), c2=abs(const(c2)).upper(), c3=abs(const(c3)).upper(),
               a=abs(const(a) - arb(10) / 3).upper(), b=abs(const(b) - 1).upper(),
               den=abs(const(den) - 3).upper())
    return P, aux


def T11_serie(Q):
    acc = None
    for n, c in T11_ARB.items():
        term = pw(Q, n) * c
        acc = term if acc is None else acc + term
    return acc


def cauda_theta(Rq):
    assert Rq < arb(1) / 2
    return (2 * Rq ** 480 / (1 - Rq ** 31)).upper()   # cobre valor e derivadas ate ordem 2


def arco(f0, f1):
    """centro c (bola fina) e eps >= distancia de c a qualquer ponto do arco."""
    a0 = arb(f0.numerator) / f0.denominator
    a1 = arb(f1.numerator) / f1.denominator
    fm = (a0 + a1) / 2
    c = acb(R * (arb.pi() * fm).cos(), R * (arb.pi() * fm).sin())
    eps = (R * arb.pi() * (a1 - a0) / 2).upper()   # meio comprimento de arco >= corda
    return c, eps


def avalia_arco(f0, f1):
    c, eps = arco(f0, f1)
    bola = c + bola_erro(eps)
    cauda = cauda_theta(abs(bola).upper())
    out = {}
    for nome, lab in (("NAT", NAT), ("CON", CON)):
        r1 = P_e_mais(c, lab, cauda, 1)       # serie no centro: h(c), h'(c)
        r2 = P_e_mais(bola, lab, cauda, 2)    # serie na bola: h''/2
        if r1 is None or r2 is None:
            return None, "C3"
        out[nome] = (r1, r2)
    h1 = out["CON"][0][0] - out["NAT"][0][0] - T11_serie(acb_series([c, 1], prec=2))
    h2 = out["CON"][1][0] - out["NAT"][1][0] - T11_serie(acb_series([bola, 1], prec=3))
    k1 = h1.coeffs()
    k2 = h2.coeffs()
    cota = abs(k1[0]) + eps * abs(k1[1]) + eps * eps * abs(k2[2])
    if not cota.is_finite():
        return None, "nao-finito"
    aux = {"NAT": out["NAT"][1][1], "CON": out["CON"][1][1]}
    return (cota.upper(), aux), None


def up(x):
    """arb (cota superior) -> Fraction >= x."""
    return Fr(x.upper().mid().str(30, radius=False)) + Fr(1, 10 ** 25)


def main():
    t0 = time.time()
    base = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
    pasta = os.path.join(base, "resultados", "L1_cauda")
    os.makedirs(pasta, exist_ok=True)

    chaves = ["S1", "c2", "c3", "a", "b", "den"]
    sup = {lab: {k: arb(0) for k in chaves} for lab in ("NAT", "CON")}
    H = arb(0)
    fila = [(Fr(j, K0), Fr(j + 1, K0), 0) for j in range(K0)]
    aceitos, falhas, maxprof = 0, [], 0
    while fila:
        f0, f1, prof = fila.pop()
        try:
            res_, motivo = avalia_arco(f0, f1)
        except ValueError:          # divisao por bola que contem 0: so' refinar
            res_, motivo = None, "nao-finito"
        ok = res_ is not None and res_[0] < H_ALVO
        if not ok:
            if prof < PROF_MAX:
                m = (f0 + f1) / 2
                fila += [(f0, m, prof + 1), (m, f1, prof + 1)]
                continue
            falhas.append((str(f0), str(f1), motivo or "H"))
            if res_ is None:
                continue
        cota, aux = res_
        aceitos += 1
        maxprof = max(maxprof, prof)
        H = max(H, cota)
        for lab in ("NAT", "CON"):
            for k in chaves:
                sup[lab][k] = max(sup[lab][k], aux[lab][k])

    L = []
    L.append("L1_cauda_certificada   r = 1/4   prec = 256 bits")
    L.append(f"arcos aceitos no semicirculo superior: {aceitos} (profundidade max {maxprof});"
             f" arcos com falha: {len(falhas)}")
    for lab in ("NAT", "CON"):
        L.append(f"{lab}: " + "  ".join(f"sup|{k}|<={float(up(sup[lab][k])):.4e}" for k in chaves))
    s = lambda k: max(up(sup["NAT"][k]), up(sup["CON"][k]))
    Hf = up(H)
    r = R_FR
    marg7 = Fr(2, 9) - Fr(88, 243) * r ** 3 - Fr(746, 729) * r ** 4 - Hf / r ** 7
    res = {
        "C1": s("S1") < 1,
        "C2": 4 > 4 * s("c2") + s("c3"),
        "C3": not any(m_ == "C3" for _, _, m_ in falhas),
        "C4": s("b") < 1,
        "C5": s("a") + 2 * s("b") < Fr(16, 3),
        "C6": s("den") < 3,
        "C7": marg7 > 0 and not falhas,
    }
    L.append(f"H = max|g - T11| no circulo |q|=1/4  <=  {float(Hf):.4e}")
    L.append(f"C2: 4*sup|c2| + sup|c3| = {float(4 * s('c2') + s('c3')):.4f}  (precisa < 4)")
    L.append(f"C5: sup|a-10/3| + 2 sup|b-1| = {float(s('a') + 2 * s('b')):.4f}  (precisa < 5.3333)")
    L.append(f"C7: cota inferior de g(q)/q^7 em (0, 1/4]  >=  {float(marg7):.6f}")
    for k, v in res.items():
        L.append(f"{k}: {'PASSOU' if v else 'FALHOU'}")
    if falhas:
        L.append(f"arcos com falha (primeiros 10): {falhas[:10]}")

    # ---------------- conferencias NUMERICAS (NAO fazem parte da prova) ----------------
    try:
        import mpmath as mp
        mp.mp.dps = 40
        L.append("--- conferencias numericas (NAO fazem parte da prova) ---")

        def P_verdadeira(qv, lab):
            th = [sum(qv ** ((k + 6 * m) ** 2) for m in range(-6, 7)) for k in range(4)]
            Sv = sum(th[lab[f]] ** 2 for f in range(6))
            w = [th[lab[f]] ** 2 / Sv for f in range(6)]
            om = mp.exp(2j * mp.pi / 6)
            G = mp.matrix(3, 3)
            for a_ in range(3):
                for b_ in range(3):
                    G[a_, b_] = sum(w[f] * om ** (f * (a_ - b_)) for f in range(6))
            E, Qm = mp.eighe(G)
            Xs = Qm * mp.diag([mp.sqrt(max(e, 0)) for e in E]) * Qm.H
            return mp.re(sum(Xs[i, i] ** 2 for i in range(3)) / 3)

        cz = cauda_theta(arb(1) / 4)
        for qv in ("0.05", "0.15", "0.24"):
            qa = acb(arb(qv))
            ga = P_e_mais(qa, CON, cz, 0)[0] - P_e_mais(qa, NAT, cz, 0)[0]
            gv = P_verdadeira(mp.mpf(qv), CON) - P_verdadeira(mp.mpf(qv), NAT)
            L.append(f"q={qv}: g(formula analitica)={ga.real.mid().str(15, radius=False)}"
                     f"   g(raiz PSD por autovetores)={mp.nstr(gv, 15)}")
        K = 128
        vals = []
        for j in range(K):
            ang = arb.pi() * 2 * j / K
            qa = acb(R * ang.cos(), R * ang.sin())
            gg = P_e_mais(qa, CON, cz, 0)[0] - P_e_mais(qa, NAT, cz, 0)[0]
            vals.append(mp.mpc(gg.real.mid().str(35, radius=False), gg.imag.mid().str(35, radius=False)))
        for n in range(12):
            cn = sum(vals[j] * mp.exp(-2j * mp.pi * n * j / K) for j in range(K)) / K * 4 ** n
            L.append(f"coef q^{n:<2}: integral de Cauchy = {mp.nstr(mp.re(cn), 12):>18}"
                     f"   exato = {float(T11.get(n, Fr(0))):.12g}")
    except Exception as e:
        L.append(f"(conferencias numericas puladas: {e})")

    tudo = all(res.values())
    L.append(f"tempo: {time.time() - t0:.1f} s")
    final = ("RESULTADO: L1 ponta forte FECHADO - g(q) > 0 em (0, 1/4] (C1..C7 passaram)"
             if tudo else
             "RESULTADO: L1 ponta forte NAO fechou - falhou " + ",".join(k for k, v in res.items() if not v))
    L.append(final)
    txt = "\n".join(L)
    print(txt)
    with open(os.path.join(pasta, "relatorio.txt"), "w", encoding="utf-8") as fh:
        fh.write(txt + "\n")
    with open(os.path.join(pasta, "resumo.json"), "w", encoding="utf-8") as fh:
        json.dump({**{k: bool(v) for k, v in res.items()}, "H_upper": float(Hf),
                   "q0": "1/4", "margem_C7": float(marg7), "arcos": aceitos}, fh, indent=2)


if __name__ == "__main__":
    main()
