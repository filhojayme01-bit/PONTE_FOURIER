# -*- coding: utf-8 -*-
"""
E1_fraca_exata.py  -  PONTE_FOURIER, experimento E1 (extensao para d > 3), parte E1.1

Autor: Jayme Rodini Filho (ORCID 0009-0001-6018-1507) - ideia e direcao da pesquisa
Script: escrito com Claude (Anthropic), sob direcao do autor.

TIPO: experimento EXPLORATORIO pre-registrado (PROTOCOLO_E1.md). NAO e' prova do caso d > 3.
      Nao usa nem altera nenhum script ou resultado do Lema 1 (tag congela-L1-T6).

O QUE CALCULA (exato, sem decimais na decisao):
  Ponta fraca (q -> 1, variavel dual p): para cada classe X de arranjos (modulo o grupo diedral
  D_{2d}), o coeficiente de p^2 de g_X = P_X - P_nat:
      alpha_X = 2 * D_X / (d N^2),   D_X = T_nat - T_X,
      T_X = sum_{k=1}^{d-1} (d-k) |2 U_k^X|^2,   2 U_k^X = sum_f (z^(l(f)+fk) + z^(-l(f)+fk)),
  com N = 2d, z = exp(2 pi i / N), l(f) = rotulo da posicao f.
  (Derivacao no PROTOCOLO_E1.md, secao 3. Para d = 3 reproduz alpha_X = (2/27)(|U2|^2+|U3|^2).)

  Aritmetica: inteiros no anel Z[z]/Phi_N(z) (Phi_N = polinomio ciclotomico). O teste de zero e'
  EXATO (resto todo nulo). O sinal de um elemento nao nulo e' certificado com bolas Arb
  (python-flint), aumentando a precisao ate a bola nao conter 0.

PORTAO (d = 3), obrigatorio antes de interpretar d = 4, 5:
  16 classes; so a natural com alpha = 0; minimo 7/54 nas classes (0,1,1,2,3,2) e (0,1,2,2,3,1).

Rodar (de C:\\Users\\filho\\PONTE_FOURIER):
  python experimentos\\E1_extensao_d\\E1_fraca_exata.py 3
  python experimentos\\E1_extensao_d\\E1_fraca_exata.py 4
  python experimentos\\E1_extensao_d\\E1_fraca_exata.py 5
Requer: pip install sympy python-flint
"""
import sys, os, json, time
from fractions import Fraction
from sympy import cyclotomic_poly, Poly, symbols
from sympy.utilities.iterables import multiset_permutations

try:
    from flint import arb, acb, ctx
except ImportError:
    sys.exit("Falta python-flint:  pip install python-flint")


def classes(d):
    N = 2 * d
    nat = tuple(min(f, N - f) for f in range(N))
    def imagens(a):
        out = []
        for s in range(N):
            out.append(tuple(a[(f + s) % N] for f in range(N)))
            out.append(tuple(a[(-f + s) % N] for f in range(N)))
        return out
    reps = {}
    for perm in multiset_permutations(list(nat)):
        a = tuple(perm)
        r = min(imagens(a))
        reps[r] = reps.get(r, 0) + 1
    return nat, reps          # reps: representante -> tamanho da orbita


def phi_coeffs(N):
    z = symbols('z')
    c = Poly(cyclotomic_poly(N, z), z).all_coeffs()[::-1]   # c[0] + c[1] z + ...
    return [int(x) for x in c]


def reduz(v, phi):
    """v: lista de inteiros (coef. de z^0..z^{m}); devolve resto mod Phi (monico)."""
    v = list(v)
    g = len(phi) - 1
    for i in range(len(v) - 1, g - 1, -1):
        a = v[i]
        if a:
            for j in range(g + 1):
                v[i - g + j] -= a * phi[j]
    r = v[:g] + [0] * max(0, g - len(v))
    return r[:g]


def T_elemento(lab, d):
    """T_X = sum_k (d-k)|2U_k|^2 como vetor de inteiros em z^0..z^{N-1} (z^N = 1)."""
    N = 2 * d
    tot = [0] * N
    for k in range(1, d):
        v = [0] * N
        for f in range(N):
            l = lab[f]
            v[(l + f * k) % N] += 1
            v[(-l + f * k) % N] += 1
        # |v|^2 = v * conj(v), conj: z^e -> z^-e ; convolucao ciclica mod N
        for e1 in range(N):
            if v[e1]:
                for e2 in range(N):
                    if v[e2]:
                        tot[(e1 - e2) % N] += (d - k) * v[e1] * v[e2]
    return tot


def sinal(r, N):
    """sinal exato de um elemento real nao nulo dado pelo resto r (base z^j)."""
    if all(x == 0 for x in r):
        return 0, "0"
    prec = 128
    while prec <= 8192:
        ctx.prec = prec
        z = (acb(0, 2 * arb.pi() / N)).exp()
        s = acb(0)
        zp = acb(1)
        for c in r:
            if c:
                s += c * zp
            zp *= z
        re = s.real
        if re > 0:
            return 1, re.str(20)
        if re < 0:
            return -1, re.str(20)
        prec *= 2
    raise RuntimeError("sinal nao separado ate 8192 bits (anomalia: avisar o autor)")


def main():
    if len(sys.argv) != 2 or sys.argv[1] not in ("3", "4", "5"):
        sys.exit("uso: python E1_fraca_exata.py 3|4|5")
    d = int(sys.argv[1])
    N = 2 * d
    t0 = time.time()
    base = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
    pasta = os.path.join(base, "resultados", "E1_extensao_d")
    os.makedirs(pasta, exist_ok=True)

    nat, reps = classes(d)
    phi = phi_coeffs(N)
    Tn = T_elemento(nat, d)
    fator = Fraction(2, d * N * N)            # alpha = fator * D

    linhas = []
    pos, zer, neg = [], [], []
    for X in sorted(reps):
        TX = T_elemento(X, d)
        D = reduz([a - b for a, b in zip(Tn, TX)], phi)
        s, txt = sinal(D, N)
        alpha_coef = [fator * c for c in D]
        val = float(fator) * float(txt.split(" ")[0].strip("[")) if s != 0 else 0.0
        reg = dict(classe=X, orbita=reps[X], sinal=s,
                   alpha_base_z=[str(c) for c in alpha_coef], alpha_aprox=val)
        linhas.append(reg)
        if X == nat:
            continue
        (pos if s > 0 else zer if s == 0 else neg).append(reg)

    L = [f"E1_fraca_exata   d = {d}   N = {N}   (experimento exploratorio; nao e' prova)",
         f"classes (modulo D_{N}): {len(reps)}   concorrentes: {len(reps) - 1}",
         f"alpha_X > 0: {len(pos)}    alpha_X = 0 (empate exato): {len(zer)}    alpha_X < 0: {len(neg)}"]
    nat_reg = [r for r in linhas if r["classe"] == nat][0]
    L.append(f"natural {nat}: sinal {nat_reg['sinal']} (deve ser 0)")
    if pos:
        mn = min(pos, key=lambda r: r["alpha_aprox"])
        mins = [r for r in pos if r["alpha_base_z"] == mn["alpha_base_z"]]
        L.append(f"menor alpha_X > 0 ~ {mn['alpha_aprox']:.12g}  (base z: {mn['alpha_base_z']})")
        L.append("  classes com esse minimo: " + ", ".join(str(r["classe"]) for r in mins))
    for r in zer[:20]:
        L.append(f"EMPATE: {r['classe']}")
    for r in neg[:20]:
        L.append(f"NEGATIVO (natural NAO e' o pior caso perto de q->1): {r['classe']}  alpha ~ {r['alpha_aprox']:.6g}")

    gate = None
    if d == 3:
        ok = (len(reps) == 16 and nat_reg["sinal"] == 0 and not zer and not neg)
        alvo = [str(Fraction(7, 54))] + ["0"] * (len(phi) - 2)
        mins3 = sorted(str(r["classe"]) for r in pos if r["alpha_base_z"] == alvo)
        ok = ok and mins3 == sorted(["(0, 1, 1, 2, 3, 2)", "(0, 1, 2, 2, 3, 1)"])
        gate = ok
        L.append(f"PORTAO d=3 (16 classes, so natural zero, minimo 7/54 nas 2 classes certas): "
                 f"{'PASSOU' if ok else 'FALHOU'}")

    if d == 3:
        res = "PORTAO OK" if gate else "PORTAO FALHOU - parar e avisar (bug)"
    elif neg:
        res = "FALHA da hipotese perto de q->1 (ha classe com alpha < 0) - resultado informativo"
    elif zer:
        res = "INCONCLUSIVO nesta ordem (empates exatos em p^2)"
    else:
        res = "PASSA nesta ordem (todas as concorrentes com alpha > 0)"
    L.append(f"tempo: {time.time() - t0:.1f} s")
    L.append(f"RESULTADO E1.1 d={d}: {res}")
    txt = "\n".join(L)
    print(txt)
    with open(os.path.join(pasta, f"fraca_d{d}.txt"), "w", encoding="utf-8") as fh:
        fh.write(txt + "\n")
    with open(os.path.join(pasta, f"fraca_d{d}.json"), "w", encoding="utf-8") as fh:
        json.dump(dict(d=d, resultado=res, classes=[dict(r, classe=list(r["classe"])) for r in linhas]),
                  fh, indent=1)


if __name__ == "__main__":
    main()
