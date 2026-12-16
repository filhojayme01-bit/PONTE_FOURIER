# -*- coding: utf-8 -*-
r"""
C1_confere_G.py  -  PONTE_FOURIER, Pacote C (diagnostico do C1)

Autor da ideia e do projeto: Jayme Rodini Filho (ORCID 0009-0001-6018-1507)
Script escrito com Claude (Anthropic).

O que faz:
  1. Calcula a matriz de Gram G pela DEFINICAO do pedido cego
     (G[a][b] = sum_f w_f * omega^(f(a-b)), omega = e^(2 pi i/6), a,b em {0,1,2})
     no arranjo natural, q = 0,5, e mostra a matriz.
  2. Testa se G e circulante 3x3 (exigiria G[0][1] = G[0][2]).
  3. Compara P pela definicao (raiz PSD de G) com a formula "circulante"
     usada pelas duas sessoes do C1:  P = (sum_r sqrt(A_r))^2 / (3 sum_r A_r),
     A_r = soma de theta^2 nas posicoes f = r (mod 3).

Natureza: DIAGNOSTICO do erro das sessoes do C1. Nao e conferencia
independente do Lema 1 e nao usa nenhum script congelado.

Rodar:  python scripts\C1_confere_G.py
"""
import mpmath as mp

mp.mp.dps = 40
OMEGA = mp.exp(2j * mp.pi / 6)


def theta(k, q):
    return mp.fsum([q ** ((k + 6 * m) ** 2) for m in range(-20, 21)])


def gram(arranjo, q):
    A = [theta(k, q) ** 2 for k in arranjo]
    Z = mp.fsum(A)
    w = [a / Z for a in A]
    G = mp.matrix(3, 3)
    for a in range(3):
        for b in range(3):
            G[a, b] = mp.fsum([w[f] * OMEGA ** (f * (a - b)) for f in range(6)])
    return G


def P_definicao(arranjo, q):
    G = gram(arranjo, q)
    E, Q = mp.eighe(G)
    S = Q * mp.diag([mp.sqrt(max(mp.re(e), 0)) for e in E]) * Q.transpose_conj()
    residuo = mp.mnorm(S * S - G, 1)          # confere que S e mesmo a raiz de G
    P = mp.fsum([abs(S[i, i]) ** 2 for i in range(3)]) / 3
    return P, residuo


def P_formula_circulante(arranjo, q):
    t2 = [theta(k, q) ** 2 for k in arranjo]
    A = [t2[r] + t2[r + 3] for r in range(3)]
    return mp.fsum([mp.sqrt(x) for x in A]) ** 2 / (3 * mp.fsum(A))


def nome(arr):
    return "".join(str(x) for x in arr)


natural = (0, 1, 2, 3, 2, 1)
q = mp.mpf("0.5")

print("=" * 70)
print("1) Matriz G pela definicao - arranjo natural 012321, q = 0,5")
print("=" * 70)
G = gram(natural, q)
for a in range(3):
    print("   " + "   ".join(mp.nstr(mp.re(G[a, b]), 12).rjust(16) for b in range(3)))
parte_imag = max(abs(mp.im(G[a, b])) for a in range(3) for b in range(3))
print("   maior parte imaginaria:", mp.nstr(parte_imag, 3))

print()
print("=" * 70)
print("2) Teste de circulante (exigiria G[0][1] = G[0][2])")
print("=" * 70)
g01, g02 = mp.re(G[0, 1]), mp.re(G[0, 2])
dif = abs(g01 - g02)
print("   G[0][1] =", mp.nstr(g01, 12))
print("   G[0][2] =", mp.nstr(g02, 12))
print("   |diferenca| =", mp.nstr(dif, 12))
circulante = dif < mp.mpf("1e-30")
print("   G e circulante?", "SIM" if circulante else "NAO")

print()
print("=" * 70)
print("3) P pela definicao  x  P pela formula circulante")
print("=" * 70)
arranjos = [(0, 1, 2, 3, 2, 1), (0, 1, 2, 2, 3, 1), (0, 1, 1, 3, 2, 2), (0, 1, 2, 1, 2, 3)]
max_res = mp.mpf(0)
max_dif = mp.mpf(0)
for qq in (mp.mpf("0.1"), mp.mpf("0.5")):
    print("   q =", mp.nstr(qq, 3))
    for arr in arranjos:
        Pd, res = P_definicao(arr, qq)
        Pc = P_formula_circulante(arr, qq)
        max_res = max(max_res, res)
        max_dif = max(max_dif, abs(Pd - Pc))
        print("     %s   definicao = %s   circulante = %s" %
              (nome(arr), mp.nstr(Pd, 15).ljust(18), mp.nstr(Pc, 15)))
print("   maior residuo |S*S - G| (raiz bem calculada se pequeno):", mp.nstr(max_res, 3))

print()
ok_raiz = max_res < mp.mpf("1e-30")
if not ok_raiz:
    print("RESULTADO: FALHA DO PROPRIO DIAGNOSTICO (raiz de G mal calculada) - avisar")
elif (not circulante) and max_dif > mp.mpf("1e-6"):
    print("RESULTADO: G NAO e circulante (|G01-G02| = %s); formula circulante difere "
          "da definicao (maior diferenca em P = %s). Erro das sessoes do C1 confirmado."
          % (mp.nstr(dif, 6), mp.nstr(max_dif, 6)))
else:
    print("RESULTADO: formula circulante NAO foi refutada neste teste - avisar")
