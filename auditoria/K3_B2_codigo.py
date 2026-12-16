# Sessao B2: ChatGPT, 04/12/2026. Codigo entregue pela sessao, montado pelo Claude a partir do texto colado pelo autor, sem alteracao (so esta linha foi acrescentada).

import sympy as sp
import mpmath as mp

# ============================================================
# 0. Precisao numerica
# ============================================================

mp.mp.dps = 80

# ============================================================
# 1. Dados exatos
# ============================================================

x, z, q = sp.symbols("x z q")
I = sp.I
sqrt3 = sp.sqrt(3)

omega = sp.Rational(1, 2) + I * sqrt3 / 2

labels = {
    "X": (0, 1, 2, 2, 3, 1),
    "N": (0, 1, 2, 3, 2, 1)
}

U = [
    sp.Matrix([omega**(f*a) for a in range(3)])
    for f in range(6)
]

def trunc(expr, order):
    """Mantem potencias x^0,...,x^(order-1)."""
    return sp.series(
        sp.expand_complex(sp.expand(expr)),
        x, 0, order
    ).removeO().expand()

# ============================================================
# 2. Verificacao da matriz efetiva em x=0
# ============================================================

u0, u1, u5 = U[0], U[1], U[5]

Qperp = sp.eye(3) - u0*u0.conjugate().T/3

Bfull = (
    Qperp
    * (u1*u1.conjugate().T + u5*u5.conjugate().T)
    * Qperp
).applyfunc(sp.simplify)

print("Matriz efetiva projetada:")
sp.pprint(Bfull)

print("Espectro da matriz projetada:")
print(Bfull.eigenvals())

# Os dois autovalores no complemento sao 3 e 1/3.

# ============================================================
# 3. Theta ao quadrado e construcao exata de G
# ============================================================

def build_G(name, theta_sq, order_G):
    L = labels[name]

    raw = [theta_sq[k] for k in L]
    denominator = sum(raw)

    weights = [
        trunc(r/denominator, order_G)
        for r in raw
    ]

    G = sp.zeros(3)

    for f in range(6):
        G += weights[f] * U[f]*U[f].conjugate().T

    G = G.applyfunc(lambda e: trunc(e, order_G))

    return G, weights

# Theta_k^2 ate x^8:
theta_low = [
    sp.Integer(1),
    x,
    x**4,
    sp.Integer(0)
]

# Theta_k^2 ate x^9:
# theta_3^2 = 4*x^9 + ...
theta_high = [
    sp.Integer(1),
    x,
    x**4,
    4*x**9
]

# ============================================================
# 4. Resolucao formal de uma raiz simples
# ============================================================

def root_series(poly, root0, order):
    """
    Resolve poly(z,x)=0 por coeficientes sucessivos,
    partindo de uma raiz simples em x=0.
    """
    coeffs = sp.symbols(f"a1:{order+1}")

    root = root0 + sum(
        coeffs[k-1]*x**k
        for k in range(1, order+1)
    )

    for n in range(1, order+1):
        expr = sp.series(
            poly.subs(z, root),
            x, 0, n+1
        ).removeO().expand()

        equation = sp.expand(expr).coeff(x, n)

        solution = sp.solve(
            sp.Eq(equation, 0),
            coeffs[n-1]
        )[0]

        root = sp.expand(
            root.subs(coeffs[n-1], solution)
        )

    return sp.expand(root)

# ============================================================
# 5. Raizes quadradas formais
# ============================================================

def sqrt_series(expr, order):
    return sp.series(
        sp.sqrt(expr), x, 0, order
    ).removeO().expand()

# ============================================================
# 6. Projetores com cancelamento explicito de x
# ============================================================

def projector_series(G, big, mu3, mu13, k, order):
    """
    Autovalores:
        lambda0 = big
        lambda1 = x*mu3
        lambda2 = x*mu13

    Para os projetores pequenos, o fator x do numerador
    e cancelado antes da divisao.
    """

    eye = sp.eye(3)

    if k == 0:
        num = (
            (G - x*mu3*eye)
            * (G - x*mu13*eye)
        )

        num = num.applyfunc(
            lambda e: trunc(e, order+1)
        )

        den = (
            (big-x*mu3)
            * (big-x*mu13)
        )

    elif k == 1:
        num = (
            (G-big*eye)
            * (G-x*mu13*eye)
        )

        num = num.applyfunc(
            lambda e: trunc(e, order+2)
        )

        # Cancelamento explicito do fator x.
        num = num.applyfunc(
            lambda e: sp.cancel(e/x)
        )

        den = (x*mu3-big)*(mu3-mu13)

    else:
        num = (
            (G-big*eye)
            * (G-x*mu3*eye)
        )

        num = num.applyfunc(
            lambda e: trunc(e, order+2)
        )

        # Cancelamento explicito do fator x.
        num = num.applyfunc(
            lambda e: sp.cancel(e/x)
        )

        den = (x*mu13-big)*(mu13-mu3)

    return num.applyfunc(
        lambda e: sp.series(
            sp.cancel(e/den),
            x, 0, order+1
        ).removeO().expand()
    )

# ============================================================
# 7. Calculo completo de uma passada
# ============================================================

def symbolic_pass(
    name,
    theta_sq,
    order_G,
    order_roots,
    order_projectors
):
    G, weights = build_G(
        name, theta_sq, order_G
    )

    charpoly = sp.expand(
        (z*sp.eye(3)-G).det()
    )

    # Maior autovalor, simples em x=0.
    big = root_series(
        charpoly,
        sp.Integer(3),
        order_roots
    )

    # Substituicao lambda=x*mu.
    # Divisao por x^2 antes da resolucao.
    small_poly = sp.series(
        charpoly.subs(z, x*z)/x**2,
        x, 0, order_roots+1
    ).removeO().expand()

    # Dois ramos efetivos distintos.
    mu3 = root_series(
        small_poly,
        sp.Integer(3),
        order_roots
    )

    mu13 = root_series(
        small_poly,
        sp.Rational(1, 3),
        order_roots
    )

    projectors = [
        projector_series(
            G, big, mu3, mu13,
            k, order_projectors
        )
        for k in range(3)
    ]

    # Ramos positivos das raizes.
    sb = sqrt_series(
        big, order_projectors+1
    )

    sm3 = sqrt_series(
        mu3, order_projectors+1
    )

    sm13 = sqrt_series(
        mu13, order_projectors+1
    )

    even = sp.Integer(0)
    odd = sp.Integer(0)
    small_square = sp.Integer(0)

    for i in range(3):

        A = trunc(
            sb*projectors[0][i, i],
            order_projectors+1
        )

        B = trunc(
            sm3*projectors[1][i, i]
            + sm13*projectors[2][i, i],
            order_projectors+1
        )

        even += trunc(
            A*A, order_projectors+1
        )

        odd += trunc(
            2*A*B, order_projectors+1
        )

        small_square += trunc(
            B*B, order_projectors
        )

    P0 = trunc(
        even/3, order_projectors+1
    )

    P1 = trunc(
        odd/3, order_projectors+1
    )

    P2 = trunc(
        small_square/3, order_projectors
    )

    return {
        "G": G,
        "weights": weights,
        "charpoly": charpoly,
        "big": big,
        "mu3": mu3,
        "mu13": mu13,
        "projectors": projectors,
        "P0": P0,
        "P1": P1,
        "P2": P2
    }

# ============================================================
# 8. Primeira passada
# ============================================================

low = {}

for name in ("X", "N"):
    low[name] = symbolic_pass(
        name,
        theta_low,
        order_G=7,          # ate x^6
        order_roots=6,      # ate x^6
        order_projectors=5  # ate x^5
    )

    print("\nARRANJO", name)
    print("lambda_max =", low[name]["big"])
    print("mu(0)=3 =", low[name]["mu3"])
    print("mu(0)=1/3 =", low[name]["mu13"])

    for k in range(3):
        print("Diagonal do projetor", k)
        print([
            sp.factor(low[name]["projectors"][k][i,i])
            for i in range(3)
        ])

# ============================================================
# 9. Montagem de g(q)
# ============================================================

def make_g(data):
    d0 = sp.expand(data["X"]["P0"] - data["N"]["P0"])
    d1 = sp.expand(data["X"]["P1"] - data["N"]["P1"])
    d2 = sp.expand(data["X"]["P2"] - data["N"]["P2"])

    expression = (
        d0.subs(x, q**2)
        + q*d1.subs(x, q**2)
        + q**2*d2.subs(x, q**2)
    )

    return sp.Poly(sp.expand(expression), q), (d0,d1,d2)

poly_low, differences_low = make_g(low)

print("\nDiferencas P0, P1, P2:")
for item in differences_low:
    print(item)

print("\nCoeficientes da primeira passada:")
for n in range(12):
    print(f"c{n} =", poly_low.coeff_monomial(q**n))

# ============================================================
# 10. Repeticao com uma ordem adicional
# ============================================================

high = {}

for name in ("X", "N"):
    high[name] = symbolic_pass(
        name,
        theta_high,
        order_G=8,          # ate x^7
        order_roots=7,      # ate x^7
        order_projectors=6  # ate x^6
    )

poly_high, differences_high = make_g(high)

same = all(
    sp.simplify(
        poly_low.coeff_monomial(q**n)
        - poly_high.coeff_monomial(q**n)
    ) == 0
    for n in range(12)
)

print("\nRepeticao de ordem superior:")
print("Coeficientes iguais ate c11:", same)

for n in range(12):
    print(
        f"c{n}:",
        poly_low.coeff_monomial(q**n),
        poly_high.coeff_monomial(q**n)
    )

# ============================================================
# 11. Verificacao numerica direta de G
# ============================================================

def numeric_G_residual(qv, L):
    om = mp.exp(2j*mp.pi/6)

    theta = [
        mp.fsum(
            qv**((k+6*m)**2)
            for m in range(-3,4)
        )
        for k in range(4)
    ]

    ts = [v*v for v in theta]
    den = mp.fsum(ts[l] for l in L)
    w = [ts[l]/den for l in L]

    GD = mp.matrix(3)
    GR = mp.matrix(3)

    for a in range(3):
        for b in range(3):
            GD[a,b] = mp.fsum(
                w[f]*om**(f*(a-b))
                for f in range(6)
            )

    for f in range(6):
        uf = mp.matrix([
            om**(f*a) for a in range(3)
        ])

        GR += w[f]*uf*uf.transpose_conj()

    return max(
        abs(GD[a,b]-GR[a,b])
        for a in range(3)
        for b in range(3)
    )

for name in ("X", "N"):
    print(
        "Residuo da representacao G,",
        name,
        mp.nstr(
            numeric_G_residual(
                mp.mpf("0.1"), labels[name]
            ), 15
        )
    )

# ============================================================
# 12. P direto por autovalores E autovetores numericos
# ============================================================

def direct_P(qv, L):
    om = mp.exp(2j*mp.pi/6)

    theta = [
        mp.fsum(
            qv**((k+6*m)**2)
            for m in range(-3,4)
        )
        for k in range(4)
    ]

    ts = [v*v for v in theta]

    den = mp.fsum(ts[l] for l in L)
    w = [ts[l]/den for l in L]

    G = mp.matrix(3)

    for a in range(3):
        for b in range(3):
            G[a,b] = mp.fsum(
                w[f]*om**(f*(a-b))
                for f in range(6)
            )

    # Autovalores e autovetores complexos.
    vals, V = mp.eig(G)

    # Ordenacao dos autovalores e colunas correspondentes.
    order = sorted(
        range(3),
        key=lambda j: mp.re(vals[j])
    )

    vals = [
        mp.re(vals[j]) for j in order
    ]

    V = mp.matrix([
        [V[i,j] for j in order]
        for i in range(3)
    ])

    # Raiz quadrada positiva da matriz.
    S = (
        V
        * mp.diag([mp.sqrt(v) for v in vals])
        * (V**-1)
    )

    P = mp.fsum(
        S[i,i]**2 for i in range(3)
    )/3

    return P, vals

# ============================================================
# 13. Comparacao com a serie truncada
# ============================================================

def rational_to_mp(c):
    c = sp.Rational(c)
    return mp.mpf(int(c.p))/int(c.q)

coefficients = [
    poly_low.coeff_monomial(q**n)
    for n in range(12)
]

for qstr in ("0.05", "0.1"):

    qv = mp.mpf(qstr)

    PX, eigX = direct_P(qv, labels["X"])
    PN, eigN = direct_P(qv, labels["N"])

    g_direct = PX-PN

    g_series = mp.fsum(
        rational_to_mp(coefficients[n])*qv**n
        for n in range(12)
    )

    difference = g_series-g_direct

    print("\nq =", qstr)
    print("Autovalores X:", [
        mp.nstr(v, 55) for v in eigX
    ])
    print("Autovalores N:", [
        mp.nstr(v, 55) for v in eigN
    ])
    print("g direto =", mp.nstr(g_direct, 65))
    print("g serie  =", mp.nstr(g_series, 65))
    print("diferenca =", mp.nstr(difference, 65))
