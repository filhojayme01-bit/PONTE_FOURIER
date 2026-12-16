# -*- coding: utf-8 -*-
"""
L1_fraca_tabela_p2.py  -  PONTE_FOURIER, Lema 1, ponta FRACA (q -> 1): tabela exata
do termo p^2 para as 16 classes de arranjos.

Autor: Jayme Rodini Filho (ORCID 0009-0001-6018-1507) - ideia e direcao da pesquisa
Script: escrito com Claude (Anthropic), sob direcao do autor.

TIPO: conta EXATA (fracoes) + conferencia numerica independente (NAO faz parte da conta).

Variavel pequena (Poisson): p = exp(-pi/sigma^2) = exp(pi^2/(36 ln q)).
  theta_f ~ 1 + 2p cos(pi f/3) + O(p^4)  ->  w_f = (1/6)(1 + 4p u_f) + O(p^2),
  u_f = cos(pi*rotulo_f/3) em {1, 1/2, -1/2, -1};  G = I + E, diag(E) = 0.
  P = 1 - tr(E^2)/12 + O(p^3),  tr(E^2) = 4|c1|^2 + 2|c2|^2,  c_k = (2p/3) U_k + O(p^2),
  U_k = sum_f u_f omega^(f k).
  Parseval (sum_k |U_k|^2 = 6 sum u_f^2 = 18, U_0 = 0):  4|U1|^2 + 2|U2|^2 = 36 - 2|U2|^2 - 2|U3|^2.
  Natural: U1 = 3, U2 = U3 = 0.  Logo, para cada classe X:
      g_X(p) = P_X - P_nat = (2/27) (|U2|^2 + |U3|^2) p^2 + O(p^3)
  (|U_k|^2 e' racional: |U_k|^2 = sum_{f,g} u_f u_g cos(pi k (f-g)/3).)

CRITERIO FIXADO ANTES DE RODAR:
  T1  180 arranjos distintos e 16 classes sob o grupo diedral (rotacoes e reflexoes de Z_6).
  T2  coeficiente de p^2 exato para cada classe; natural = 0.
  T3  classes "empatadas" = concorrentes com coeficiente 0. Se nenhuma: nenhuma classe
      precisa do termo p^3 para a POSITIVIDADE do primeiro termo.
  T4  conferencia independente: coeficiente de p^2 extraido do modelo COMPLETO (sem usar
      a formula de Parseval), por integral de Cauchy em 50 casas, bate com o exato
      com erro < 1e-25 em todas as 15 classes.
  O termo p^3 aparece so' como registro (exploratorio, identificado numericamente).
  Isto NAO certifica a ponta fraca (faltam analiticidade e cota do resto).

Rodar (de C:\\Users\\filho\\PONTE_FOURIER):  python scripts\\L1_fraca_tabela_p2.py
Requer: mpmath
"""
import os, json, time
from fractions import Fraction as Fr
from itertools import permutations
import mpmath as mp

NAT = (0, 1, 2, 3, 2, 1)
U = {0: Fr(1), 1: Fr(1, 2), 2: Fr(-1, 2), 3: Fr(-1)}           # cos(pi*rotulo/3)
COS = {j: [Fr(1), Fr(1, 2), Fr(-1, 2), Fr(-1), Fr(-1, 2), Fr(1, 2)][j] for j in range(6)}


def imagens(a):
    out = []
    for s in range(6):
        out.append(tuple(a[(f + s) % 6] for f in range(6)))
        out.append(tuple(a[(-f + s) % 6] for f in range(6)))
    return out


def mod2(a, k):
    u = [U[x] for x in a]
    return sum(u[f] * u[g] * COS[(k * (f - g)) % 6] for f in range(6) for g in range(6))


# ---------------------------------------------------- conferencia numerica independente
mp.mp.dps = 50
OM = mp.exp(2j * mp.pi / 6)


def P_modelo(p, lab):
    """P_acerto do modelo completo como funcao de p (Poisson exato, raiz por serie binomial)."""
    vt = [1 + sum(2 * p ** (j * j) * mp.cos(mp.pi * j * k / 3) for j in range(1, 8)) for k in range(4)]
    S = sum(vt[lab[f]] ** 2 for f in range(6))
    w = [vt[lab[f]] ** 2 / S for f in range(6)]
    E = mp.matrix(3, 3)
    for a in range(3):
        for b in range(3):
            if a != b:
                E[a, b] = sum(w[f] * OM ** (f * (a - b)) for f in range(6))
    X, Ek = mp.eye(3), mp.eye(3)
    for k in range(1, 40):
        Ek = Ek * E
        X += mp.binomial(mp.mpf(1) / 2, k) * Ek
    return sum(X[i, i] ** 2 for i in range(3)) / 3


def coefs_cauchy(lab, vals_nat, r, K):
    vals = [P_modelo(r * mp.exp(2j * mp.pi * j / K), lab) - vals_nat[j] for j in range(K)]
    return [mp.re(sum(vals[j] * mp.exp(-2j * mp.pi * n * j / K) for j in range(K)) / K / r ** n)
            for n in range(4)]


def main():
    t0 = time.time()
    base = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
    pasta = os.path.join(base, "resultados", "L1_fraca")
    os.makedirs(pasta, exist_ok=True)

    arranjos = set(permutations((0, 1, 1, 2, 2, 3)))
    classes = {}
    for a in arranjos:
        classes.setdefault(min(imagens(a)), []).append(a)
    T1 = (len(arranjos) == 180 and len(classes) == 16)

    linhas = []
    for rep, membros in classes.items():
        u1, u2, u3 = mod2(rep, 1), mod2(rep, 2), mod2(rep, 3)
        c2 = Fr(2, 27) * (u2 + u3)
        linhas.append((c2, rep, len(membros), u1, u2, u3))
    linhas.sort()

    r, K = mp.mpf("0.001"), 24
    vals_nat = [P_modelo(r * mp.exp(2j * mp.pi * j / K), NAT) for j in range(K)]

    L = ["L1_fraca_tabela_p2   (g = P_classe - P_natural;  p = exp(-pi/sigma^2))",
         f"arranjos distintos: {len(arranjos)}   classes: {len(classes)}",
         "classe (rotulos)   |orbita|  |U1|^2  |U2|^2  |U3|^2   coef p^2 exato  ~decimal   "
         "| Cauchy p^2 (erro)   | p^3 (exploratorio)"]
    T2 = T4 = True
    empatadas = []
    pior_erro = mp.mpf(0)
    tabela = []
    for c2, rep, n, u1, u2, u3 in linhas:
        cs = coefs_cauchy(rep, vals_nat, r, K)
        erro = abs(cs[2] - mp.mpf(c2.numerator) / c2.denominator)
        pior_erro = max(pior_erro, erro)
        if rep == NAT:
            T2 = T2 and c2 == 0
        else:
            T4 = T4 and erro < mp.mpf("1e-25")
            if c2 == 0:
                empatadas.append(rep)
        p3 = mp.identify(cs[3]) if abs(cs[3]) > 1e-30 else "0"
        L.append(f"{str(rep):18} {n:6}  {str(u1):>6}  {str(u2):>6}  {str(u3):>6}   {str(c2):>8}"
                 f"   {float(c2):.6f}   | {mp.nstr(erro, 3):>10}   | {p3}  ({mp.nstr(cs[3], 15)})")
        tabela.append({"classe": list(rep), "orbita": n, "U1": str(u1), "U2": str(u2), "U3": str(u3),
                       "coef_p2": str(c2), "p3_numerico": mp.nstr(cs[3], 20)})
    T3 = (len(empatadas) == 0)
    minimo = min(c for c, rep, *_ in linhas if rep != NAT)
    quem = [rep for c, rep, *_ in linhas if c == minimo and rep != NAT]
    L.append(f"menor coeficiente entre os 15 concorrentes: {minimo} = {float(minimo):.6f}  em {quem}")
    L.append(f"   em Delta = w0 - w3 = (4/3)p + O(p^3):  {minimo * Fr(9, 16)} = {float(minimo * Fr(9, 16)):.7f}")
    L.append(f"classes empatadas com o natural no termo p^2: {empatadas if empatadas else 'NENHUMA'}")
    L.append(f"pior erro Cauchy vs exato (p^2): {mp.nstr(pior_erro, 3)}")
    for nome, v in (("T1", T1), ("T2", T2), ("T3", T3), ("T4", T4)):
        L.append(f"{nome}: {'PASSOU' if v else 'FALHOU'}")
    L.append(f"tempo: {time.time() - t0:.1f} s")
    if T1 and T2 and T3 and T4:
        L.append("RESULTADO: tabela p^2 OK - os 15 concorrentes tem coef p^2 > 0 (min "
                 f"{minimo}); nenhuma classe empatada; ponta fraca AINDA NAO certificada")
    else:
        L.append("RESULTADO: tabela p^2 FALHOU - " + ",".join(n for n, v in
                 (("T1", T1), ("T2", T2), ("T3", T3), ("T4", T4)) if not v))
    txt = "\n".join(L)
    print(txt)
    with open(os.path.join(pasta, "tabela_p2.txt"), "w", encoding="utf-8") as fh:
        fh.write(txt + "\n")
    with open(os.path.join(pasta, "tabela_p2.json"), "w", encoding="utf-8") as fh:
        json.dump(tabela, fh, indent=2)


if __name__ == "__main__":
    main()
