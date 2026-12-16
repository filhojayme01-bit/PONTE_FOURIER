# -*- coding: utf-8 -*-
"""
E1_grade.py  -  PONTE_FOURIER, experimento E1 (extensao para d > 3), parte E1.2

Autor: Jayme Rodini Filho (ORCID 0009-0001-6018-1507) - ideia e direcao da pesquisa
Script: escrito com Claude (Anthropic), sob direcao do autor.

TIPO: experimento EXPLORATORIO pre-registrado (PROTOCOLO_E1.md). Conferencia NUMERICA em grade,
      NAO e' certificado nem prova. Nao usa nem altera scripts/resultados do Lema 1.

O QUE CALCULA:
  Para d dado (N = 2d, omega = exp(2 pi i/N), q in (0,1)):
    theta_k(q) = sum_m q^((k+N m)^2),  k = 0..d
    w_f = theta_{l(f)}^2 / sum_r theta_{l(r)}^2
    G[a][b] = sum_f w_f omega^(f(a-b)),  a,b = 0..d-1
    P = (1/d) sum_i ((sqrt G)_ii)^2,  sqrt G = raiz positiva semidefinida (autovalores/autovetores)
    g_X(q) = P_X(q) - P_nat(q)  para cada classe X != natural (modulo D_N)
  Hipotese H_d: g_X(q) > 0 em todos os pontos da grade (natural = menor acerto do atacante).

  Cada ponto e' calculado com 60 e com 90 digitos. Erro estimado: sep = |g60 - g90|.
    positivo confirmado: g90 > 0, g90 > 10*sep e g90 > 1e-50
    negativo confirmado: g90 < 0, |g90| > 10*sep e |g90| > 1e-50
    senao: sem separacao

CRITERIO (fixado antes de rodar, PROTOCOLO_E1.md):
  PASSA        : todos os pontos de todas as classes com positivo confirmado
  NAO PASSA    : algum negativo confirmado (contraexemplo numerico; registrar como esta)
  INCONCLUSIVO : nenhum negativo, mas algum ponto sem separacao
  PORTAO d=3   : tem de dar PASSA e a classe com menor g em q = 0,001 tem de ser (0,1,2,2,3,1)

Rodar (de C:\\Users\\filho\\PONTE_FOURIER), um por vez:
  python experimentos\\E1_extensao_d\\E1_grade.py 3
  python experimentos\\E1_extensao_d\\E1_grade.py 4
Requer: pip install mpmath sympy
"""
import sys, os, json, time
import mpmath as mp
from sympy.utilities.iterables import multiset_permutations

GRADE = ["0.001", "0.003", "0.01", "0.03", "0.05", "0.1", "0.15", "0.2", "0.3", "0.4", "0.5",
         "0.6", "0.7", "0.8", "0.85", "0.9", "0.93", "0.95", "0.97", "0.98", "0.99"]
DPS = (60, 90)
PISO = mp.mpf("1e-50")


def classes(d):
    N = 2 * d
    nat = tuple(min(f, N - f) for f in range(N))
    def imagens(a):
        out = []
        for s in range(N):
            out.append(tuple(a[(f + s) % N] for f in range(N)))
            out.append(tuple(a[(-f + s) % N] for f in range(N)))
        return out
    reps = set()
    for perm in multiset_permutations(list(nat)):
        reps.add(min(imagens(tuple(perm))))
    return nat, sorted(reps)


def thetas(q, d):
    N = 2 * d
    eps = mp.mpf(10) ** (-(mp.mp.dps + 15))
    out = []
    for k in range(d + 1):
        s = mp.mpf(0)
        m = 0
        while True:
            t = q ** ((k + N * m) ** 2)
            t2 = q ** ((k - N * (m + 1)) ** 2)
            s += t + t2
            if t < eps and t2 < eps and m > 0:
                break
            m += 1
        out.append(s)
    return out


def P_de(q, lab, d, th):
    N = 2 * d
    om = mp.exp(2j * mp.pi / N)
    t2 = [th[l] ** 2 for l in lab]
    den = mp.fsum(t2)
    w = [x / den for x in t2]
    G = mp.matrix(d, d)
    for a in range(d):
        for b in range(d):
            G[a, b] = mp.fsum(w[f] * om ** (f * (a - b)) for f in range(N))
    E, Q = mp.eighe(G)
    S = Q * mp.diag([mp.sqrt(max(mp.re(E[i]), 0)) for i in range(d)]) * Q.transpose_conj()
    return mp.fsum(mp.re(S[i, i]) ** 2 for i in range(d)) / d


def avalia(d, nat, reps, dps):
    mp.mp.dps = dps
    tab = {}
    for qs in GRADE:
        q = mp.mpf(qs)
        th = thetas(q, d)
        Pn = P_de(q, nat, d, th)
        for X in reps:
            if X == nat:
                continue
            tab[(X, qs)] = P_de(q, X, d, th) - Pn
    return tab


def main():
    if len(sys.argv) != 2 or sys.argv[1] not in ("3", "4"):
        sys.exit("uso: python E1_grade.py 3|4")
    d = int(sys.argv[1])
    t0 = time.time()
    base = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
    pasta = os.path.join(base, "resultados", "E1_extensao_d")
    os.makedirs(pasta, exist_ok=True)

    nat, reps = classes(d)
    conc = [X for X in reps if X != nat]
    A = avalia(d, nat, reps, DPS[0])
    B = avalia(d, nat, reps, DPS[1])
    mp.mp.dps = DPS[1]

    npos = nneg = nsep = 0
    negs, seps = [], []
    menor = {}
    for X in conc:
        for qs in GRADE:
            g60, g90 = A[(X, qs)], B[(X, qs)]
            sep = abs(g90 - g60)
            if g90 > 0 and g90 > 10 * sep and g90 > PISO:
                npos += 1
            elif g90 < 0 and -g90 > 10 * sep and -g90 > PISO:
                nneg += 1
                negs.append((X, qs, mp.nstr(g90, 8)))
            else:
                nsep += 1
                seps.append((X, qs, mp.nstr(g90, 8), mp.nstr(sep, 3)))
            if qs not in menor or g90 < menor[qs][1]:
                menor[qs] = (X, g90)

    L = [f"E1_grade   d = {d}   N = {2*d}   dps = {DPS}   (conferencia numerica; nao e' certificado)",
         f"classes concorrentes: {len(conc)}   pontos da grade: {len(GRADE)}   total: {len(conc)*len(GRADE)}",
         f"positivo confirmado: {npos}   negativo confirmado: {nneg}   sem separacao: {nsep}",
         "menor g por ponto (classe mais perto da natural):"]
    for qs in GRADE:
        X, g = menor[qs]
        L.append(f"  q = {qs:>5}:  {X}   g = {mp.nstr(g, 6)}")
    for r in negs[:20]:
        L.append(f"NEGATIVO: classe {r[0]}  q = {r[1]}  g = {r[2]}")
    for r in seps[:20]:
        L.append(f"SEM SEPARACAO: classe {r[0]}  q = {r[1]}  g = {r[2]}  sep = {r[3]}")

    if nneg:
        res = "NAO PASSA (contraexemplo numerico)"
    elif nsep:
        res = "INCONCLUSIVO (pontos sem separacao)"
    else:
        res = "PASSA (nos pontos testados)"
    if d == 3:
        ok = (res.startswith("PASSA") and menor["0.001"][0] == (0, 1, 2, 2, 3, 1))
        L.append(f"PORTAO d=3 (PASSA e classe mais proxima em q=0,001 = (0,1,2,2,3,1)): "
                 f"{'PASSOU' if ok else 'FALHOU'}")
        res = "PORTAO OK" if ok else "PORTAO FALHOU - parar e avisar (bug)"
    L.append(f"tempo: {time.time() - t0:.1f} s")
    L.append(f"RESULTADO E1.2 d={d}: {res}")
    txt = "\n".join(L)
    print(txt)
    with open(os.path.join(pasta, f"grade_d{d}.txt"), "w", encoding="utf-8") as fh:
        fh.write(txt + "\n")
    with open(os.path.join(pasta, f"grade_d{d}.json"), "w", encoding="utf-8") as fh:
        json.dump(dict(d=d, resultado=res, grade=GRADE,
                       g90={f"{list(X)}|{qs}": mp.nstr(B[(X, qs)], 20) for (X, qs) in B}), fh, indent=1)


if __name__ == "__main__":
    main()
