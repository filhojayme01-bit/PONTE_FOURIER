# -*- coding: utf-8 -*-
"""
L1_forte_tabela.py  -  PONTE_FOURIER, Lema 1, ponta FORTE (q -> 0): tabela assintotica
do primeiro termo para as 15 classes concorrentes.

Autor: Jayme Rodini Filho (ORCID 0009-0001-6018-1507) - ideia e direcao da pesquisa
Script: escrito com Claude (Anthropic), sob direcao do autor.

TIPO: conta EXATA (fracoes em Q(omega)) + conferencia numerica independente.
      RESULTADO = tabela assintotica, NAO certificacao da ponta.

Conta simbolica (mesma estrutura analitica da ponta forte ja certificada, commit 783d194):
  w_0 ~ 1, w_1 ~ q^2, w_2 ~ q^8, w_3 ~ 4 q^18.  G = 3 e e^T + O(q^2), e = (1,1,1)/sqrt3.
  Termo q^2 de G no subespaco ortogonal a e:  M0 = P C P,  C = sum_{f in S1} v_f v_f^*,
  S1 = posicoes do rotulo 1, v_f = (omega^(f a))_{a=0,1,2}, P = I - e e^T.
  Os autovalores nao nulos de M0 sao os da Gram 2x2  Gam_fg = <v_f,v_g> - (1/3) conj(s_f) s_g,
  s_f = sum_a omega^(f a).  Se M0 > 0 (det Gam > 0):
     sqrt(G) = sqrt3 e e^T + q sqrt(M0) + O(q^2)
     P_acerto = 1/3 + (2/(3 sqrt3)) tr sqrt(M0) q + O(q^2),
     tr sqrt(M0) = sqrt(tr Gam + 2 sqrt(det Gam)).
  Natural (S1 = {1,5}): tr Gam = 10/3, det Gam = 1  ->  tr sqrt(M0) = 4/sqrt3.
  Logo, com R = 3 tr Gam + 6 sqrt(det Gam):
     g_X(q) = (2/9) (sqrt(R_X) - 4) q + O(q^2),   e c_1 > 0  <=>  R_X > 16  (comparacao exata).
  Se S1_X = S1_nat, o termo q^1 e' identicamente igual e a ordem sobe; a unica classe assim
  e' (0,1,2,2,3,1), cujo primeiro termo exato (2/9) q^7 foi validado no commit b6f7a82.

CRITERIO FIXADO ANTES DE RODAR:
  T1  todos os 15 concorrentes tem primeiro termo POSITIVO (comparacao exata com fracoes)
  T2  nenhum coeficiente obtido por ajuste numerico (tr, det, R exatos; det deve ser
      quadrado perfeito racional - se nao for, o script para e avisa)
  T3  classes de menor margem identificadas (maior ordem m; entre as de mesma ordem,
      menor coeficiente)
  T4  conferencia numerica independente (raiz PSD por autovetores, 80 casas):
      g/q^m bate com o coeficiente exato com erro relativo < 1e-4
  RESULTADO: tabela assintotica, NAO certificacao da ponta.

Rodar (de C:\\Users\\filho\\PONTE_FOURIER):  python scripts\\L1_forte_tabela.py
Requer: mpmath
"""
import os, json, time
from fractions import Fraction as Fr
from itertools import permutations
import mpmath as mp

NAT = (0, 1, 2, 3, 2, 1)
COEF_Q7_B6F7A82 = Fr(2, 9)        # (0,1,2,2,3,1): primeiro termo exato ja validado (commit b6f7a82)


# --------------------------- aritmetica exata em Q(omega), omega = e^(2 pi i/6), omega^2 = omega - 1
class Qw:
    __slots__ = ("a", "b")       # a + b*omega

    def __init__(self, a, b=0):
        self.a, self.b = Fr(a), Fr(b)

    def __add__(s, o): return Qw(s.a + o.a, s.b + o.b)
    def __sub__(s, o): return Qw(s.a - o.a, s.b - o.b)

    def __mul__(s, o):
        # (a+bw)(c+dw) = ac + (ad+bc) w + bd w^2,  w^2 = w - 1
        return Qw(s.a * o.a - s.b * o.b, s.a * o.b + s.b * o.a + s.b * o.b)

    def conj(s):                 # conj(omega) = 1 - omega
        return Qw(s.a + s.b, -s.b)

    def escala(s, r): return Qw(s.a * r, s.b * r)

    def real_exato(s):
        # a + b*omega = (a + b/2) + i b sqrt3/2 ; exige parte imaginaria nula
        if s.b != 0:
            raise ValueError("valor nao real: " + str((s.a, s.b)))
        return s.a


def wpow(k):
    r = Qw(1)
    for _ in range(k % 6):
        r = r * Qw(0, 1)
    return r


def imagens(a):
    out = []
    for s in range(6):
        out.append(tuple(a[(f + s) % 6] for f in range(6)))
        out.append(tuple(a[(-f + s) % 6] for f in range(6)))
    return out


def raiz_racional(x):
    """raiz exata de racional >= 0 se for quadrado perfeito; senao None."""
    from math import isqrt
    n, d = x.numerator, x.denominator
    if n < 0:
        return None
    rn, rd = isqrt(n), isqrt(d)
    return Fr(rn, rd) if rn * rn == n and rd * rd == d else None


def gram(S1):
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


# ------------------------------------------- conferencia numerica (NAO faz parte da conta)
mp.mp.dps = 80
OM = mp.exp(2j * mp.pi / 6)


def P_num(q, lab):
    th = [sum(q ** ((k + 6 * m) ** 2) for m in range(-5, 6)) for k in range(4)]
    S = sum(th[lab[f]] ** 2 for f in range(6))
    w = [th[lab[f]] ** 2 / S for f in range(6)]
    G = mp.matrix(3, 3)
    for a in range(3):
        for b in range(3):
            G[a, b] = sum(w[f] * OM ** (f * (a - b)) for f in range(6))
    E, Q = mp.eighe(G)
    X = Q * mp.diag([mp.sqrt(max(x, 0)) for x in E]) * Q.H
    return mp.re(sum(X[i, i] ** 2 for i in range(3)) / 3)


def main():
    t0 = time.time()
    base = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
    pasta = os.path.join(base, "resultados", "L1_forte")
    os.makedirs(pasta, exist_ok=True)

    classes = {}
    for a in set(permutations((0, 1, 1, 2, 2, 3))):
        classes.setdefault(min(imagens(a)), []).append(a)
    assert len(classes) == 16

    S1nat = [f for f in range(6) if NAT[f] == 1]
    trN, detN = gram(S1nat)
    RN = 3 * trN + 6 * raiz_racional(detN)
    assert (trN, detN, RN) == (Fr(10, 3), Fr(1), Fr(16)), "natural nao confere com a conta"

    T2 = True
    linhas = []
    for rep in sorted(classes):
        if rep == NAT:
            continue
        S1 = [f for f in range(6) if rep[f] == 1]
        tr, det = gram(S1)
        rd = raiz_racional(det)
        if det <= 0 or rd is None:
            T2 = False
            linhas.append(dict(rep=rep, S1=S1, tr=tr, det=det, m=None, coef="NAO EXATO", pos=False))
            continue
        R = 3 * tr + 6 * rd
        if S1 == S1nat:
            m, coef_txt, pos, cnum = 7, f"{COEF_Q7_B6F7A82} (commit b6f7a82)", COEF_Q7_B6F7A82 > 0, \
                mp.mpf(COEF_Q7_B6F7A82.numerator) / COEF_Q7_B6F7A82.denominator
            assert R == RN
        else:
            m = 1
            rR = raiz_racional(R)
            coef_txt = (f"{Fr(2, 9) * (rR - 4)}" if rR is not None
                        else f"(2/9)(sqrt({R}) - 4)")
            pos = R > 16                                  # exato
            cnum = mp.mpf(2) / 9 * (mp.sqrt(mp.mpf(R.numerator) / R.denominator) - 4)
        linhas.append(dict(rep=rep, S1=S1, tr=tr, det=det, R=R, m=m, coef=coef_txt, pos=pos,
                           cnum=cnum, orb=len(classes[rep])))

    # conferencia numerica
    T4 = True
    for L_ in linhas:
        if L_["m"] is None:
            continue
        q = mp.mpf("1e-8") if L_["m"] == 1 else mp.mpf("1e-5")
        g = P_num(q, L_["rep"]) - P_num(q, NAT)
        L_["num"] = g / q ** L_["m"]
        L_["err"] = abs(L_["num"] / L_["cnum"] - 1)
        T4 = T4 and L_["err"] < mp.mpf("1e-4")

    T1 = all(L_["pos"] for L_ in linhas) and len(linhas) == 15
    validas = [L_ for L_ in linhas if L_["m"] is not None]
    mmax = max(L_["m"] for L_ in validas)
    dominante = [L_["rep"] for L_ in validas if L_["m"] == mmax]
    ordem1 = [L_ for L_ in validas if L_["m"] == 1]
    cmin = min(L_["cnum"] for L_ in ordem1)
    menor1 = [(L_["rep"], L_["coef"]) for L_ in ordem1 if abs(L_["cnum"] - cmin) < mp.mpf("1e-40")]
    T3 = len(dominante) >= 1 and len(menor1) >= 1

    out = ["L1_forte_tabela   (g = P_classe - P_natural;  q -> 0)",
           "classe (rotulos)    S1      tr Gam  det Gam   R    ordem m   coef exato c_m"
           "                  ~decimal     | g/q^m numerico (erro rel.)"]
    for L_ in sorted(validas, key=lambda x: (-x["m"], x["cnum"])):
        out.append(f"{str(L_['rep']):18} {str(L_['S1']):7} {str(L_['tr']):>6} {str(L_['det']):>6}"
                   f" {str(L_['R']):>4}    q^{L_['m']:<3}   {L_['coef']:<28} {mp.nstr(L_['cnum'], 10):>12}"
                   f"   | {mp.nstr(L_['num'], 10)} ({mp.nstr(L_['err'], 2)})")
    out.append(f"classe dominante (maior ordem, menor margem para q -> 0): {dominante}  ordem q^{mmax}"
               f"  [e' a unica ja certificada: commit 783d194]")
    out.append(f"menor coeficiente entre as classes de ordem q^1: {menor1}  ~ {mp.nstr(cmin, 12)}")
    for nome, v in (("T1", T1), ("T2", T2), ("T3", T3), ("T4", T4)):
        out.append(f"{nome}: {'PASSOU' if v else 'FALHOU'}")
    out.append(f"tempo: {time.time() - t0:.1f} s")
    if T1 and T2 and T3 and T4:
        out.append("RESULTADO: tabela assintotica ponta forte OK - 15 concorrentes com 1o termo > 0 "
                   f"(14 em q^1, 1 em q^7); NAO e' certificacao da ponta")
    else:
        out.append("RESULTADO: tabela ponta forte FALHOU - " + ",".join(
            n for n, v in (("T1", T1), ("T2", T2), ("T3", T3), ("T4", T4)) if not v))
    txt = "\n".join(out)
    print(txt)
    with open(os.path.join(pasta, "tabela_forte.txt"), "w", encoding="utf-8") as fh:
        fh.write(txt + "\n")
    with open(os.path.join(pasta, "tabela_forte.json"), "w", encoding="utf-8") as fh:
        json.dump([{"classe": list(L_["rep"]), "S1": L_["S1"], "trGam": str(L_["tr"]),
                    "detGam": str(L_["det"]), "R": str(L_.get("R")), "ordem": L_["m"],
                    "coef": L_["coef"], "orbita": L_.get("orb")} for L_ in linhas], fh, indent=2)


if __name__ == "__main__":
    main()
