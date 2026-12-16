# -*- coding: utf-8 -*-
"""
E1b_forte_assintotica.py  -  PONTE_FOURIER, experimento E1b (ponta forte q -> 0, d = 4)

Autor: Jayme Rodini Filho (ORCID 0009-0001-6018-1507) - ideia e direcao da pesquisa
Script: escrito com Claude (Anthropic), sob direcao do autor.

TIPO: experimento EXPLORATORIO pre-registrado (PROTOCOLO_E1b.md). Conferencia NUMERICA de alta
      precisao do comportamento assintotico; NAO e' certificado nem prova. Nao usa nem altera
      scripts/resultados do Lema 1 nem do E1.

O QUE CALCULA (mesmo modelo do E1: N = 2d, theta_k(q) = sum_m q^((k+Nm)^2), w ~ theta^2, PGM):
  Para cada classe X != natural, g_X(q) = P_X(q) - P_nat(q) em q = 1e-3 ... 1e-12, com duas
  precisoes (DPS). Supondo g_X ~ c_X q^k_X perto de 0, estima:
    expoente local  k_j = log(g_j / g_{j+1}) / log(q_j / q_{j+1})
    coeficiente     c_X = g / q^k  no menor q
  Classe ASSINTOTICA-POSITIVA se:
    (a) g positivo confirmado em todos os pontos usados (|g| > 10*|gA - gB| e g > 0),
    (b) pelo menos 4 pontos confirmados,
    (c) os 3 ultimos k_j ficam a menos de 1e-3 do MESMO inteiro k >= 1,
    (d) c_X > 0 e |c(ultimo) - c(penultimo)| / c(ultimo) < 1e-6.
  NEGATIVA: algum g negativo confirmado.   SEM CONCLUSAO: o resto.

CRITERIO GLOBAL (fixado antes de rodar):
  PASSA (todas assintotica-positivas) / NAO PASSA (alguma negativa) / INCONCLUSIVO (o resto).

PORTAO d = 3 (obrigatorio; reproduz a tabela 9922e05 e o K3):
  classe (0,1,2,2,3,1): k = 7 e c = 2/9 (erro relativo < 1e-12);
  as outras 14: k = 1 e c = (2/9)(sqrt(R) - 4) com R em {20, 25, 26, 29, 36} (erro rel. < 1e-12),
  e os 5 valores de R aparecem.

Rodar (de C:\\Users\\filho\\PONTE_FOURIER), um por vez:
  python experimentos\\E1_extensao_d\\E1b_forte_assintotica.py 3
  python experimentos\\E1_extensao_d\\E1b_forte_assintotica.py 4
Requer: pip install mpmath sympy
"""
import sys, os, json, time
import mpmath as mp
from sympy.utilities.iterables import multiset_permutations

GRADE = ["1e-3", "1e-4", "1e-5", "1e-6", "1e-8", "1e-10", "1e-12"]
DPS = (250, 320)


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


def P_de(lab, d, th):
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


def avalia(d, nat, conc, dps):
    mp.mp.dps = dps
    tab = {}
    for qs in GRADE:
        q = mp.mpf(qs)
        th = thetas(q, d)
        Pn = P_de(nat, d, th)
        for X in conc:
            tab[(X, qs)] = P_de(X, d, th) - Pn
    return tab


def analisa(X, A, B):
    """devolve (estado, k, c, detalhes)"""
    pts = []
    for qs in GRADE:
        gA, gB = A[(X, qs)], B[(X, qs)]
        sep = abs(gB - gA)
        if gB < 0 and -gB > 10 * sep:
            return "NEGATIVA", None, None, f"g < 0 confirmado em q = {qs}: {mp.nstr(gB, 8)}"
        if gB > 0 and gB > 10 * sep:
            pts.append((mp.mpf(qs), gB))
    if len(pts) < 4:
        return "SEM CONCLUSAO", None, None, f"so {len(pts)} pontos confirmados"
    ks = [mp.log(pts[j][1] / pts[j + 1][1]) / mp.log(pts[j][0] / pts[j + 1][0])
          for j in range(len(pts) - 1)]
    ult = ks[-3:]
    k = int(mp.nint(ult[-1]))
    if k < 1 or any(abs(x - k) > mp.mpf("1e-3") for x in ult):
        return "SEM CONCLUSAO", None, None, "expoente nao estabilizou: " + ", ".join(mp.nstr(x, 6) for x in ult)
    c1 = pts[-1][1] / pts[-1][0] ** k
    c0 = pts[-2][1] / pts[-2][0] ** k
    if not (c1 > 0 and abs(c1 - c0) / c1 < mp.mpf("1e-6")):
        return "SEM CONCLUSAO", k, c1, "coeficiente nao estabilizou"
    return "ASSINTOTICA-POSITIVA", k, c1, f"{len(pts)} pontos"


def main():
    if len(sys.argv) != 2 or sys.argv[1] not in ("3", "4"):
        sys.exit("uso: python E1b_forte_assintotica.py 3|4")
    d = int(sys.argv[1])
    t0 = time.time()
    base = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
    pasta = os.path.join(base, "resultados", "E1_extensao_d")
    os.makedirs(pasta, exist_ok=True)

    nat, reps = classes(d)
    conc = [X for X in reps if X != nat]
    A = avalia(d, nat, conc, DPS[0])
    B = avalia(d, nat, conc, DPS[1])
    mp.mp.dps = DPS[1]

    res = {X: analisa(X, A, B) for X in conc}
    cont = {}
    for X in conc:
        cont[res[X][0]] = cont.get(res[X][0], 0) + 1
    porK = {}
    for X in conc:
        st, k, c, _ = res[X]
        if st == "ASSINTOTICA-POSITIVA":
            porK.setdefault(k, []).append((c, X))

    L = [f"E1b_forte_assintotica   d = {d}   N = {2*d}   dps = {DPS}   q = {GRADE[0]} ... {GRADE[-1]}",
         "(conferencia numerica de alta precisao; nao e' certificado)",
         f"classes concorrentes: {len(conc)}   " + "   ".join(f"{s}: {n}" for s, n in sorted(cont.items())),
         "expoente k de g ~ c q^k (quantas classes; menor c):"]
    for k in sorted(porK):
        cmin, Xmin = min(porK[k])
        L.append(f"  k = {k:>2}: {len(porK[k]):>4} classes   menor c = {mp.nstr(cmin, 15)}   em {Xmin}")
    for X in conc:
        if res[X][0] != "ASSINTOTICA-POSITIVA":
            L.append(f"{res[X][0]}: {X}  ({res[X][3]})")

    if any(r[0] == "NEGATIVA" for r in res.values()):
        glob = "NAO PASSA (classe com g < 0 perto de q = 0)"
    elif any(r[0] != "ASSINTOTICA-POSITIVA" for r in res.values()):
        glob = "INCONCLUSIVO"
    else:
        glob = "PASSA (todas as classes com g ~ c q^k, c > 0, nos pontos testados)"

    if d == 3:
        dom = (0, 1, 2, 2, 3, 1)
        ok = res[dom][0] == "ASSINTOTICA-POSITIVA" and res[dom][1] == 7 and \
            abs(res[dom][2] - mp.mpf(2) / 9) / (mp.mpf(2) / 9) < mp.mpf("1e-12")
        Rs = set()
        for X in conc:
            if X == dom:
                continue
            st, k, c, _ = res[X]
            achou = None
            if st == "ASSINTOTICA-POSITIVA" and k == 1:
                for R in (20, 25, 26, 29, 36):
                    alvo = mp.mpf(2) / 9 * (mp.sqrt(R) - 4)
                    if abs(c - alvo) / alvo < mp.mpf("1e-12"):
                        achou = R
            if achou is None:
                ok = False
                L.append(f"PORTAO: classe {X} nao bateu (k = {k}, c = {mp.nstr(c, 15) if c else c})")
            else:
                Rs.add(achou)
        ok = ok and Rs == {20, 25, 26, 29, 36}
        L.append(f"PORTAO d=3 (dominante k=7, c=2/9; 14 classes k=1, c=(2/9)(sqrt R - 4), R = 20,25,26,29,36): "
                 f"{'PASSOU' if ok else 'FALHOU'}")
        glob = "PORTAO OK" if ok else "PORTAO FALHOU - parar e avisar (bug)"

    L.append(f"tempo: {time.time() - t0:.1f} s")
    L.append(f"RESULTADO E1b d={d}: {glob}")
    txt = "\n".join(L)
    print(txt)
    with open(os.path.join(pasta, f"forte_assint_d{d}.txt"), "w", encoding="utf-8") as fh:
        fh.write(txt + "\n")
    with open(os.path.join(pasta, f"forte_assint_d{d}.json"), "w", encoding="utf-8") as fh:
        json.dump(dict(d=d, resultado=glob, grade=GRADE, classes=[
            dict(classe=list(X), estado=res[X][0], k=res[X][1],
                 c=(mp.nstr(res[X][2], 25) if res[X][2] is not None else None), nota=res[X][3])
            for X in conc]), fh, indent=1)


if __name__ == "__main__":
    main()
