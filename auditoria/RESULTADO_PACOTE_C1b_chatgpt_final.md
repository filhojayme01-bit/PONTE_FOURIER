RESULTADO_PACOTE_C1b
Estado: Tarefa 1(c) e Tarefa 3 concluídas; Tarefa 2 parcialmente concluída. A primeira ordem em \(q\) foi obtida exatamente para 14 órbitas não naturais. A órbita #7 tem cancelamento até ordens baixas; seu termo líder e a expansão até \(q^{11}\) ficam explicitamente pendentes por não terem sido demonstrados simbolicamente.

Todos os cálculos abaixo partem exclusivamente das definições fornecidas. Foi usado mpmath para avaliações numéricas e sympy para expressões algébricas exatas; python-flint não foi usado.
Matriz inicial obrigatória: arranjo natural em \(q=0{,}5\)
A matriz foi calculada diretamente pela soma finita em \(f\), com os pesos definidos a partir das séries θ. A raiz quadrada matricial não foi usada para formar \(G\). Valores identificados numericamente, 15 casas decimais:
\[
G(0{,}5)=
\begin{pmatrix}
1.000000000000000 & 0.826403018553660 & 0.494821208701384 \\
0.826403018553660 & 1.000000000000000 & 0.826403018553660 \\
0.494821208701384 & 0.826403018553660 & 1.000000000000000
\end{pmatrix}.
\]
A maior parte imaginária observada foi menor que \(1.2\times10^{-61}\) na aritmética usada. Os valores não são apresentados como exatos.
Identidade usada para a expansão em \(p\): conferência
Para q=e^{-lpha}, a soma de Poisson dá
\[
\theta_k(q)=\frac{\sqrt{\pi/\alpha}}{6}\left(1+2\sum_{n\ge1}p^{n^2}\cos\frac{\pi nk}{3}\right),\qquad p=e^{-\pi^2/(36\alpha)}.
\]
Como lpha=\pi\sigma^2/36, este \(p\) é exatamente \(e^{-\pi/\sigma^2}\), o parâmetro definido no enunciado. A identidade foi conferida comparando a série original em \(m\) com a série dual em \(n\), para os quatro valores de \(k\):
\(q\)	maior erro absoluto entre \(k=0,1,2,3\)
0,1	\(1.56\times10^{-61}\)
0,5	\(1.56\times10^{-61}\)
0,9	\(1.56\times10^{-61}\)


Esses erros são identificados numericamente em 60 dígitos. A identidade de Poisson é exata.
Tarefa 1 — classes
(a) Contagem
\(\frac{6!}{2!\,2!}=180\) sequências distintas — simbólico/exato.
(b) Órbitas de \(D_6\)
As órbitas abaixo foram obtidas por enumeração exaustiva das 180 permutações e aplicação das 12 transformações do grupo. Representantes são os mínimos lexicográficos. Sequências são escritas como strings de seis algarismos.
#	representante	tamanho
1	011223	12
2	011232	12
3	011322	12
4	012123	12
5	012132	12
6	012213	12
7	012231	12
8	012312	12
9	012321	6
10	013122	12
11	013212	12
12	021123	12
13	021132	12
14	021213	12
15	021312	6
16	022113	12


A soma dos tamanhos é \(14\cdot12+2\cdot6=180\), exato. O arranjo natural é a órbita #9.
(c) Invariância e conferência numérica de todas as sequências
A invariância é simbólica/exata. Uma rotação \(f\mapsto f+s\) multiplica cada estado por uma fase global dependente de \(a\); portanto \(G\) sofre conjugação diagonal unitária. Uma reflexão \(f\mapsto -f+s\) produz conjugação complexa, além das fases diagonais. A raiz positiva semidefinida respeita essas transformações; em particular, os módulos quadrados dos elementos diagonais de \(\sqrt G\) e \(P\) permanecem iguais.

A tabela seguinte inclui todas as 180 sequências (coluna “membros”). Para cada membro, o valor numérico de \(P\) coincide com o valor da órbita mostrado, a 30 algarismos significativos. Cada \(P\) foi obtido por raiz quadrada matricial direta de \(G\), sem usar a invariância para substituir o cálculo. A maior discrepância observada entre os membros de uma mesma órbita foi:
\(q\)	maior discrepância absoluta
0,1	\(3.52\times10^{-61}\)
0,5	\(2.34\times10^{-61}\)
0,9	\(1.56\times10^{-61}\)


Valores e discrepâncias: identificados numericamente em 60 dígitos; a igualdade matemática é garantida pelo argumento anterior.
#	todos os membros da órbita	\(P(0{,}1)\)	\(P(0{,}5)\)	\(P(0{,}9)\)
1	011223, 032211, 103221, 110322, 112230, 122301, 211032, 221103, 223011, 230112, 301122, 322110	0.43318044504200161483253909711099	0.7259583273852126127810788641575	0.9946721980243826060927394911257
2	011232, 023211, 102321, 110232, 112320, 123201, 201123, 211023, 232011, 232110, 320112, 321102	0.43318036872300878142752934357579	0.72114732614109441606181110904315	0.99343154452839800969886196465245
3	011322, 022311, 102231, 110223, 113220, 132201, 201132, 220113, 223110, 231102, 311022, 322011	0.43318041368625500593974865636967	0.7245223520773668285058804961547	0.99437355038667723458478485288911
4	012123, 032121, 103212, 121032, 121230, 123012, 210321, 212103, 212301, 230121, 301212, 321210	0.44687693239684432920796487159145	0.79387776202752302528052854157336	0.9954977889477091295335725274239
5	012132, 023121, 102312, 121023, 121320, 132012, 201213, 210231, 213201, 231210, 312102, 320121	0.44687691252656759333007411968659	0.79307955517537979813963235839914	0.99530939109348990891141664746069
6	012213, 031221, 103122, 122103, 122130, 130122, 210312, 213012, 221031, 221301, 301221, 312210	0.4489907802987237156491942175956	0.7999467697250491290116223900803	0.99652135942391074795866514596693
7	012231, 013221, 101223, 101322, 122310, 132210, 210132, 221013, 223101, 231012, 310122, 322101	0.42349284190724827755531812633193	0.70153928216389878159881602560093	0.99351788538072344901555216845926
8	012312, 021321, 102132, 120123, 123120, 132102, 201231, 210213, 213210, 231201, 312012, 321021	0.4489907520673520750880090761994	0.79803047074945403597341664469301	0.99559674216843947970278697592916
9	012321, 101232, 123210, 210123, 232101, 321012	0.42349281773057283818676084797808	0.6991474755982349044658039864263	0.99277444234899773080195302463837
10	013122, 022131, 102213, 122013, 131022, 131220, 201312, 213102, 220131, 221310, 310221, 312201	0.44687692407226290880416857365175	0.7941885685541479312686194921922	0.99593761110298008571571284044997
11	013212, 021231, 102123, 120132, 123102, 132120, 201321, 212013, 212310, 231021, 310212, 321201	0.44899074218523614416165736917699	0.79736732683388951642388687642615	0.995287991781400952442664118093
12	021123, 032112, 112032, 112302, 120321, 123021, 203211, 211203, 211230, 230211, 302112, 321120	0.4553275763368205672962566420936	0.81438581230996920669820684733522	0.99645776313404478942454623577106
13	021132, 023112, 112023, 113202, 120231, 132021, 202113, 202311, 211320, 231120, 311202, 320211	0.45532755051720486332194293868785	0.81292967859123387986024728147071	0.99585247023554137885795881811878
14	021213, 031212, 120312, 121203, 121302, 130212, 203121, 212031, 212130, 213021, 302121, 312120	0.47058828489041585483310283890351	0.89022557804141194047281607299679	0.99949502114066749851902660935035
15	021312, 120213, 131202, 202131, 213120, 312021	0.47058827312571157176263944785827	0.88965314148621930362941141741016	0.99920070046140682566649632607998
16	022113, 031122, 112203, 113022, 122031, 130221, 203112, 211302, 220311, 221130, 302211, 311220	0.45532758713837837341235567828792	0.81544698949470588023756397936476	0.99708378934064958840702789103181


Tarefa 2 — ruído forte \(q\to0\)
Termos líderes obtidos
Quando \(q\to0\), θ₀\(\to1\), θ₁\(\sim q\), θ₂\(\sim q^4\) e θ₃\(\sim2q^9\). Logo os pesos de rótulo 1 começam em \(q^2\). Projetando os dois vetores de rótulo 1 no complemento ortogonal do vetor dominante (rótulo 0), obtém-se uma matriz de Gram \(K\) de ordem 2. O coeficiente linear de \(P\) é \(2\operatorname{tr}\sqrt K/(3\sqrt3)\). Subtraindo o valor natural, resulta:
#	representante	coeficiente exato do primeiro termo	valor decimal (40 dígitos)
1	011223	\(\frac{4\sqrt5-8}{9}\,q\)	0.1049191011110176428485216305472338824181
2	011232	\(\frac{4\sqrt5-8}{9}\,q\)	0.1049191011110176428485216305472338824181
3	011322	\(\frac{4\sqrt5-8}{9}\,q\)	0.1049191011110176428485216305472338824181
4	012123	\(\frac{2}{9}\,q\)	0.2222222222222222222222222222222222222222
5	012132	\(\frac{2}{9}\,q\)	0.2222222222222222222222222222222222222222
6	012213	\(\frac{2\sqrt{26}-8}{9}\,q\)	0.2442265585761744066729386908939515532364
7	012231	pendente; ajuste numérico sugere \(\frac{2}{9}q^7\)	0.222222... (não validado)
8	012312	\(\frac{2\sqrt{26}-8}{9}\,q\)	0.2442265585761744066729386908939515532364
10	013122	\(\frac{2}{9}\,q\)	0.2222222222222222222222222222222222222222
11	013212	\(\frac{2\sqrt{26}-8}{9}\,q\)	0.2442265585761744066729386908939515532364
12	021123	\(\frac{2\sqrt{29}-8}{9}\,q\)	0.3078144015854453402779356647867399013989
13	021132	\(\frac{2\sqrt{29}-8}{9}\,q\)	0.3078144015854453402779356647867399013989
14	021213	\(\frac{4}{9}\,q\)	0.4444444444444444444444444444444444444444
15	021312	\(\frac{4}{9}\,q\)	0.4444444444444444444444444444444444444444
16	022113	\(\frac{2\sqrt{29}-8}{9}\,q\)	0.3078144015854453402779356647867399013989


Para a órbita #7, os cálculos diretos em \(q=10^{-4}\) e \(10^{-6}\) dão \(g_7(q)/q^7\) aproximadamente \(0.2222370422\) e \(0.2222223704\), respectivamente. Isso é compatível com \(2/9\), mas não constitui prova exata do expoente nem do coeficiente. O termo líder dessa órbita permanece pendente.

A expansão é em potências inteiras de \(q\): as séries θₖ são séries de potências inteiras; os pesos têm denominador com termo constante não nulo; e, após separar o autovalor dominante, os autovalores pequenos começam em \(q^2\), de modo que suas raízes começam em \(q\). Isso produz uma expansão de Puiseux que, neste caso, tem expoentes inteiros. A afirmação geral sobre a série completa é sustentada pela estrutura analítica local do subespaço degenerado; os coeficientes além dos líderes listados não foram todos calculados.
Maior expoente e coeficientes até \(q^{11}\)
A maior ordem líder observada é \(q^7\), para a órbita #7. Pendente: não foi validada simbolicamente a série completa de \(g_7\) até \(q^{11}\); nenhum coeficiente dessa série é afirmado como exato.
Tarefa 3 — ruído fraco \(q\to1\), expansão em \(p\)
A série dual de Poisson fornece, no primeiro grau, θₖ proporcional a \(1+2p\cos(\pi k/3)+O(p^4)\). Após normalizar os pesos, escreva \(G=I+pH+O(p^2)\). Como \(H_{aa}=0\), a expansão \(\sqrt G=I+\frac12pH-\frac18p^2H^2+\cdots\) não tem termo diagonal linear. Consequentemente, o coeficiente de \(p^1\) em \(P\), e em todo \(g_X\), é zero. O coeficiente de \(p^2\) é obtido exatamente de \(-\operatorname{tr}(H^2)/12\) para \(P\), e subtraído do valor natural.
#	representante	coef. de \(p^1\)	coef. de \(p^2\) em \(g_X\)
1	011223	0 (exato)	\(\frac{19}{54}\) = 0.3518518518518518518518518518518518518519
2	011232	0 (exato)	\(\frac{7}{54}\) = 0.1296296296296296296296296296296296296296
3	011322	0 (exato)	\(\frac{8}{27}\) = 0.2962962962962962962962962962962962962963
4	012123	0 (exato)	\(\frac{1}{2}\) = 0.5000000000000000000000000000000000000000
5	012132	0 (exato)	\(\frac{25}{54}\) = 0.4629629629629629629629629629629629629630
6	012213	0 (exato)	\(\frac{37}{54}\) = 0.6851851851851851851851851851851851851852
7	012231	0 (exato)	\(\frac{7}{54}\) = 0.1296296296296296296296296296296296296296
8	012312	0 (exato)	\(\frac{14}{27}\) = 0.5185185185185185185185185185185185185185
9	012321	0 (exato)	\(0\) = 0
10	013122	0 (exato)	\(\frac{31}{54}\) = 0.5740740740740740740740740740740740740741
11	013212	0 (exato)	\(\frac{25}{54}\) = 0.4629629629629629629629629629629629629630
12	021123	0 (exato)	\(\frac{37}{54}\) = 0.6851851851851851851851851851851851851852
13	021132	0 (exato)	\(\frac{31}{54}\) = 0.5740740740740740740740740740740740740741
14	021213	0 (exato)	\(\frac{67}{54}\) = 1.240740740740740740740740740740740740741
15	021312	0 (exato)	\(\frac{32}{27}\) = 1.185185185185185185185185185185185185185
16	022113	0 (exato)	\(\frac{43}{54}\) = 0.7962962962962962962962962962962962962963


Todos os coeficientes da tabela são simbólicos/exatos; os decimais são suas representações identificadas numericamente com 40 algarismos. A menor contribuição \(p^2\) entre as órbitas diferentes da natural é \(7/54=0.1296296296296296296296296296296296296296\ldots\), e ocorre nas órbitas #2 e #7.

Assim, para cada órbita, \(g_X(p)=c_Xp^2+O(p^3)\), com \(c_X\) na tabela. Na órbita natural (#9), \(g_9\equiv0\), pois é a própria referência.
Dúvidas e limitações
1. Não foi identificada ambiguidade nas definições do modelo.
2. A matriz \(G\) foi calculada diretamente, sem supor que seja circulante.
3. A invariância em \(D_6\) foi provada e conferida numericamente para as 180 sequências nos três valores de \(q\) solicitados.
4. Na Tarefa 2, os termos líderes de 14 órbitas não naturais foram obtidos simbolicamente. Para a órbita #7, o cancelamento do termo \(q\) é exato pela fórmula projetada, e o ajuste numérico sugere \(2q^7/9\), mas o primeiro termo não nulo não foi demonstrado.
5. Por consequência, a expansão da órbita #7 até \(q^{11}\), exigida para a órbita de maior expoente líder, permanece pendente. Não foram preenchidos coeficientes não validados.
Código completo utilizado
O código abaixo reproduz a enumeração, a avaliação direta de \(G\), a raiz quadrada positiva semidefinida via diagonalização hermitiana, a conferência numérica de invariância, a conferência da transformação de Poisson e os coeficientes simbólicos de \(p^2\) e dos termos líderes em \(q\). A parte pendente da série \(q^7\) a \(q^{11}\) não é simulada nem apresentada como concluída.
import itertools
import mpmath as mp
import sympy as sp

# Dependências: mpmath e sympy. python-flint não é usado.
mp.mp.dps = 70
I = sp.I
NAT = (0, 1, 2, 3, 2, 1)
ALL = sorted(set(itertools.permutations((0, 1, 1, 2, 2, 3))))

def dihedral_orbit(x):
    out = set()
    for s in range(6):
        out.add(tuple(x[(f-s) % 6] for f in range(6)))
        out.add(tuple(x[(s-f) % 6] for f in range(6)))
    return out

unseen = set(ALL)
ORBITS = []
while unseen:
    rep = min(unseen)
    members = sorted(dihedral_orbit(rep))
    ORBITS.append((rep, members))
    unseen.difference_update(members)
ORBITS.sort()

def theta_direct(k, q):
    # Corte amplo; em q<=0.9 o erro de cauda é muito menor que a precisão exibida.
    return mp.fsum(q**((k + 6*m)**2) for m in range(-50, 51))

def gram_direct(q, arrangement):
    th = [theta_direct(k, q) for k in range(4)]
    raw = [th[arrangement[f]]**2 for f in range(6)]
    den = mp.fsum(raw)
    w = [x/den for x in raw]
    omega = mp.e**(2j*mp.pi/6)
    G = mp.matrix(3, 3)
    for a in range(3):
        for b in range(3):
            G[a,b] = mp.fsum(w[f]*omega**(f*(a-b)) for f in range(6))
    return G

def positive_sqrt_hermitian(G):
    # Diagonalização hermitiana direta; sem fórmula especial para G.
    eigvals, U = mp.eighe(G)
    D = mp.diag([mp.sqrt(max(mp.mpf(0), mp.re(x))) for x in eigvals])
    return U * D * U.transpose_conj()

def success_probability(q, arrangement):
    G = gram_direct(q, arrangement)
    S = positive_sqrt_hermitian(G)
    return mp.re(mp.fsum(S[i,i]**2 for i in range(3))/3)

# Matriz G inicial, calculada pela definição no arranjo natural.
G05 = gram_direct(mp.mpf("0.5"), NAT)
print("G(q=0.5), 15 casas:")
for row in G05.tolist():
    print([mp.nstr(mp.re(x), 15) for x in row])

# Tarefa 1(c): P diretamente para todas as 180 sequências.
QCHECK = [mp.mpf("0.1"), mp.mpf("0.5"), mp.mpf("0.9")]
P_ALL = {}
for q in QCHECK:
    for seq in ALL:
        P_ALL[(q, seq)] = success_probability(q, seq)

for q in QCHECK:
    max_orbit_error = mp.mpf("0")
    for rep, members in ORBITS:
        base = P_ALL[(q, rep)]
        for seq in members:
            max_orbit_error = max(max_orbit_error,
                                  abs(P_ALL[(q, seq)] - base))
    print("q =", q, "max orbit discrepancy =", mp.nstr(max_orbit_error, 12))
    for rep, members in ORBITS:
        print("rep", rep, "P =", mp.nstr(P_ALL[(q, rep)], 32),
              "members =", members)

# Conferência numérica da soma de Poisson.
def theta_poisson(k, q):
    alpha = -mp.log(q)
    p = mp.e**(-mp.pi**2/(36*alpha))
    return mp.sqrt(mp.pi/alpha)/6 * (
        1 + 2*mp.fsum(p**(n*n)*mp.cos(mp.pi*n*k/3)
                      for n in range(1, 100))
    )

for q in QCHECK:
    err = max(abs(theta_direct(k, q)-theta_poisson(k, q))
              for k in range(4))
    print("Poisson check", q, mp.nstr(err, 12))

# Tarefa 2: coeficiente linear exato por projeção no complemento
# ortogonal do vetor dominante. D3(d) = sum_{a=0}^2 exp(2*pi*i*d*a/6).
def D3(d):
    return sp.simplify(sp.expand_complex(
        sum(sp.exp(2*sp.pi*I*d*a/6) for a in range(3))
    ))

def q_linear_coefficient(arrangement):
    t0 = arrangement.index(0)
    t1 = [f for f,x in enumerate(arrangement) if x == 1]
    K = sp.Matrix(2, 2, lambda i,j: sp.simplify(sp.expand_complex(
        D3(t1[i]-t1[j]) - D3(t1[i]-t0)*D3(t0-t1[j])/3
    )))
    trK = sp.simplify(sp.trace(K))
    detK = sp.simplify(K.det())
    # P linear coefficient = 2 tr(sqrt(K))/(3 sqrt(3)).
    return sp.simplify(2*sp.sqrt(trK + 2*sp.sqrt(detK))/(3*sp.sqrt(3))), K

Cnat, _ = q_linear_coefficient(NAT)
for rep, members in ORBITS:
    C, K = q_linear_coefficient(rep)
    print("q-leading difference", rep, sp.simplify(C-Cnat),
          "K =", K)

# Tarefa 3: coeficiente de p^2.
c = [sp.Integer(1), sp.Rational(1,2),
     -sp.Rational(1,2), -sp.Integer(1)]

def H_matrix(arrangement):
    return sp.Matrix(3, 3, lambda a,b: sp.simplify(sp.expand_complex(
        sp.Rational(2,3) * sum(
            c[arrangement[f]] * sp.exp(sp.pi*I*f*(a-b)/3)
            for f in range(6)
        )
    )))

def P_p2_coefficient(arrangement):
    H = H_matrix(arrangement)
    return sp.simplify(sp.expand_complex(-sp.trace(H*H)/12))

P2nat = P_p2_coefficient(NAT)
for rep, members in ORBITS:
    delta = sp.simplify(P_p2_coefficient(rep)-P2nat)
    print("p^2 coefficient", rep, delta, sp.N(delta, 40))

# Para a órbita #7, o termo q^7 e os coeficientes q^8,...,q^11
# não foram demonstrados neste cálculo; permanecem pendentes.

Complemento solicitado — órbita #7 (012231): tentativa de validação
Estado: pendente. A análise numérica abaixo é compatível com expoente líder \(7\) e coeficiente \(2/9\), mas não constitui uma demonstração exata. Portanto, não declaro como concluídos nem o expoente nem os coeficientes até \(q^{11}\).
Cálculo numérico direto da raiz PSD
Para cada \(q\), formei \(G(q)\) pela soma de seis termos da definição e calculei a raiz positiva semidefinida por diagonalização hermitiana:
\[
G=U\operatorname{diag}(\lambda_1,\lambda_2,\lambda_3)U^\dagger,
\qquad
\sqrt G=U\operatorname{diag}(\sqrt{\lambda_1},\sqrt{\lambda_2},\sqrt{\lambda_3})U^\dagger.
\]
Em seguida calculei \(g_7(q)=P_{012231}(q)-P_{\rm nat}(q)\). Os valores seguintes são identificados numericamente com 90 dígitos internos; são apresentados com 35 algarismos significativos:
\(q\)	\(g_7(q)\)	\(g_7(q)/q^7\)
\(10^{-2}\)	\(2.2375518328117555349704463675938987\times10^{-15}\)	\(0.22375518328117555349704463675938987\)
\(3\times10^{-3}\)	\(4.8698218443524890824771561601386333\times10^{-19}\)	\(0.22267132347290759407760201921072855\)
\(10^{-3}\)	\(2.2237088852572664416857401147584471\times10^{-22}\)	\(0.22237088852572664416857401147584471\)
\(3\times10^{-4}\)	\(4.8609730203859787747708644067198997\times10^{-26}\)	\(0.22226671332354726907960056729400547\)
\(10^{-4}\)	\(2.2223704222185997998249602338225058\times10^{-29}\)	\(0.22223704222185997998249602338225058\)
\(3\times10^{-5}\)	\(4.8600972102057861418727277872785286\times10^{-33}\)	\(0.22222666713332355472669079960121301\)


A convergência numérica é compatível com
\[
g_7(q)\sim \frac{2}{9}q^7,
\]
onde \(2/9\) é uma conjectura identificada numericamente, não um coeficiente simbólico/exato validado.
Coeficientes até \(q^{11}\)
potência	coeficiente
\(q^0,\ldots,q^6\)	cancelamento compatível com zero; não certificado simbolicamente
\(q^7\)	conjectura numérica \(2/9\); não certificado simbolicamente
\(q^8\)	pendente
\(q^9\)	pendente
\(q^{10}\)	pendente
\(q^{11}\)	pendente


Não foi feita uma identificação decimal-a-expressão algébrica dos coeficientes \(q^8,\ldots,q^{11}\). Fazer um ajuste polinomial de dados numéricos e rotular as frações ou radicais resultantes como exatos não seria validação independente. Também não foi possível provar, a partir da raiz PSD, que os termos de \(q^0\) a \(q^6\) se anulam identicamente.
Código adicional reproduzível para o diagnóstico numérico
O código a seguir calcula a raiz PSD diretamente da matriz \(G\), sem usar forma especial para \(G\). Os resultados são diagnósticos numéricos, não uma prova da série assintótica.
import mpmath as mp

mp.mp.dps = 90
ARR7 = (0, 1, 2, 2, 3, 1)
NAT = (0, 1, 2, 3, 2, 1)

def theta_cut(k, q):
    return mp.fsum(q**((k + 6*m)**2) for m in range(-8, 9))

def gram_from_definition(q, arrangement):
    theta = [theta_cut(k, q) for k in range(4)]
    raw = [theta[arrangement[f]]**2 for f in range(6)]
    denom = mp.fsum(raw)
    weights = [x/denom for x in raw]
    omega = mp.e**(2j*mp.pi/6)
    return mp.matrix([
        [mp.fsum(weights[f]*omega**(f*(a-b)) for f in range(6))
         for b in range(3)]
        for a in range(3)
    ])

def positive_semidefinite_sqrt(G):
    eigenvalues, U = mp.eighe(G)
    D = mp.diag([
        mp.sqrt(max(mp.mpf(0), mp.re(value)))
        for value in eigenvalues
    ])
    return U * D * U.transpose_conj()

def P_direct(q, arrangement):
    G = gram_from_definition(q, arrangement)
    sqrtG = positive_semidefinite_sqrt(G)
    return mp.re(mp.fsum(sqrtG[i,i]**2 for i in range(3))/3)

def g7_direct(q):
    return P_direct(q, ARR7) - P_direct(q, NAT)

for q_text in ("1e-2", "3e-3", "1e-3",
               "3e-4", "1e-4", "3e-5"):
    q = mp.mpf(q_text)
    value = g7_direct(q)
    print(q_text,
          mp.nstr(value, 35),
          mp.nstr(value/q**7, 35))
Limitação específica
A pendência não foi resolvida de forma exata. O expoente \(7\), o coeficiente \(2/9\) e todos os coeficientes de \(q^8\) a \(q^{11}\) permanecem não validados simbolicamente. Conforme solicitado, ficam pendentes em vez de serem apresentados como resultados exatos.