RESULTADO_PACOTE_C1.md
Projeto PONTE_FOURIER — cálculo independente a partir exclusivamente das definições fornecidas.
Redução usada
Defina \(A_r=\sum_{f\equiv r\pmod 3}\theta_{\ell(f)}^2\), para \(r=0,1,2\). A matriz de Gram é circulante e seus autovalores são \(3A_r/\sum_s A_s\). Portanto

\(P_\ell(q)=\frac{(\sqrt{A_0}+\sqrt{A_1}+\sqrt{A_2})^2}{3(A_0+A_1+A_2)}.\)

Esta fórmula foi usada tanto para as contas simbólicas quanto para a verificação numérica.
Tarefa 1 — classes e invariância
(a) O número de sequências distintas é \(6!/(2!2!)=180\).

(b) A ação de \(D_6\) produz 16 órbitas: 14 de tamanho 12 e 2 de tamanho 6.
Representante lexicograficamente mínimo	Tamanho
(0,1,1,2,2,3)	12
(0,1,1,2,3,2)	12
(0,1,1,3,2,2)	12
(0,1,2,1,2,3)	12
(0,1,2,1,3,2)	12
(0,1,2,2,1,3)	12
(0,1,2,2,3,1)	12
(0,1,2,3,1,2)	12
(0,1,2,3,2,1)	6
(0,1,3,1,2,2)	12
(0,1,3,2,1,2)	12
(0,2,1,1,2,3)	12
(0,2,1,1,3,2)	12
(0,2,1,2,1,3)	12
(0,2,1,3,1,2)	6
(0,2,2,1,1,3)	12


(c) Invariância exata em cada órbita: sim. Uma rotação/reflexão das posições induz uma permutação dos três resíduos \(f\bmod 3\) (a transformação é \(r\mapsto \pm r+s\pmod 3\)). Logo apenas permuta \(A_0,A_1,A_2\), e a expressão de \(P\) é simétrica nesses três argumentos.

Verificação numérica com 85 dígitos internos, somando a série theta em \(m=-100,\ldots,100\), para todas as 180 sequências. A tabela dá o valor de \(P\) do representante (40 dígitos); a maior diferença máximo-mínimo observada dentro de qualquer órbita está indicada abaixo.
q	P do representante natural (40 dígitos)	Maior dispersão dentro de órbita (80 dígitos)
0.1	0.4705883044982521992504373863919661185941	1.6086117e-86
0.5	0.8911771984040495248812326264949052634748	1.6086117e-86
0.9	0.9999849504462171123909365301297950429344	1.6086117e-86


Assim, todas as sequências em cada órbita coincidem a pelo menos 30 casas decimais; a dispersão residual exibida é erro de arredondamento numérico, não uma diferença matemática.
Tarefa 2 — ruído forte (q → 0)
As séries \(\theta_0=1+O(q^{36})\), \(\theta_1=q+O(q^{25})\), \(\theta_2=q^4+O(q^{16})\), \(\theta_3=2q^9+O(q^{81})\) implicam que os \(A_r\) têm expoentes inteiros. Quando \(A_r\) começa em \(q^2\) ou \(q^8\), sua raiz quadrada começa em \(q\) ou \(q^4\), multiplicada pela raiz de uma série analítica com termo constante positivo. Portanto as expansões de \(P\) e \(g_X\) são potências inteiras de q, não séries de Puiseux.
Representante	Primeiro termo não nulo de g_X(q)	Expoente	Coeficiente exato	Coeficiente (40 dígitos)
(0,1,1,2,2,3)	\(- \frac{1}{3}q^{7}+\cdots\)	7	\(- \frac{1}{3}\)	-0.3333333333333333333333333333333333333333
(0,1,1,2,3,2)	\(- \frac{1}{3}q^{7}+\cdots\)	7	\(- \frac{1}{3}\)	-0.3333333333333333333333333333333333333333
(0,1,1,3,2,2)	\(0\) identicamente	—	\(0\)	0
(0,1,2,1,2,3)	\(- \frac{2}{3}q^{1}+\cdots\)	1	\(- \frac{2}{3}\)	-0.6666666666666666666666666666666666666667
(0,1,2,1,3,2)	\(- \frac{2}{3}q^{1}+\cdots\)	1	\(- \frac{2}{3}\)	-0.6666666666666666666666666666666666666667
(0,1,2,2,1,3)	\(- \frac{4}{3} + \frac{2 \sqrt{2}}{3}q^{1}+\cdots\)	1	\(- \frac{4}{3} + \frac{2 \sqrt{2}}{3}\)	-0.3905242917512699674655408505268679476202
(0,1,2,2,3,1)	\(- \frac{1}{3}q^{7}+\cdots\)	7	\(- \frac{1}{3}\)	-0.3333333333333333333333333333333333333333
(0,1,2,3,1,2)	\(- \frac{4}{3} + \frac{2 \sqrt{2}}{3}q^{1}+\cdots\)	1	\(- \frac{4}{3} + \frac{2 \sqrt{2}}{3}\)	-0.3905242917512699674655408505268679476202
(0,1,2,3,2,1)	\(0\) identicamente	—	\(0\)	0
(0,1,3,1,2,2)	\(- \frac{2}{3}q^{1}+\cdots\)	1	\(- \frac{2}{3}\)	-0.6666666666666666666666666666666666666667
(0,1,3,2,1,2)	\(- \frac{4}{3} + \frac{2 \sqrt{2}}{3}q^{1}+\cdots\)	1	\(- \frac{4}{3} + \frac{2 \sqrt{2}}{3}\)	-0.3905242917512699674655408505268679476202
(0,2,1,1,2,3)	\(- \frac{2}{3}q^{1}+\cdots\)	1	\(- \frac{2}{3}\)	-0.6666666666666666666666666666666666666667
(0,2,1,1,3,2)	\(- \frac{2}{3}q^{1}+\cdots\)	1	\(- \frac{2}{3}\)	-0.6666666666666666666666666666666666666667
(0,2,1,2,1,3)	\(- \frac{1}{3}q^{7}+\cdots\)	7	\(- \frac{1}{3}\)	-0.3333333333333333333333333333333333333333
(0,2,1,3,1,2)	\(0\) identicamente	—	\(0\)	0
(0,2,2,1,1,3)	\(- \frac{2}{3}q^{1}+\cdots\)	1	\(- \frac{2}{3}\)	-0.6666666666666666666666666666666666666667


Os três representantes com \(g_X\equiv0\) são aqueles para os quais o multiconjunto dos pares de rótulos nas três classes residuais é o mesmo que no arranjo natural, a menos de permutação das classes. Nesses casos a igualdade é exata para todo q, não apenas até a ordem calculada.

O maior expoente de primeiro aparecimento entre as órbitas não idênticas é 7. Ele ocorre nas quatro órbitas abaixo. Os coeficientes exatos de \(q^1,\ldots,q^{11}\) são:
Representante	Expansão exata de g_X(q) até q¹¹
(0,1,1,2,2,3)	\((- \frac{1}{3})q^{7}\) + \((- \frac{1}{3})q^{8}\) + \((\frac{4}{3})q^{9}\) + \((\frac{2}{3})q^{10}\) + \((- \frac{8}{3})q^{11}\)
(0,1,1,2,3,2)	\((- \frac{1}{3})q^{7}\) + \((- \frac{1}{3})q^{8}\) + \((\frac{4}{3})q^{9}\) + \((\frac{2}{3})q^{10}\) + \((- \frac{8}{3})q^{11}\)
(0,1,2,2,3,1)	\((- \frac{1}{3})q^{7}\) + \((- \frac{1}{3})q^{8}\) + \((\frac{4}{3})q^{9}\) + \((\frac{2}{3})q^{10}\) + \((- \frac{8}{3})q^{11}\)
(0,2,1,2,1,3)	\((- \frac{1}{3})q^{7}\) + \((- \frac{1}{3})q^{8}\) + \((\frac{4}{3})q^{9}\) + \((\frac{2}{3})q^{10}\) + \((- \frac{8}{3})q^{11}\)


Os coeficientes acima são simbólicos/exatos. Os coeficientes ausentes entre as potências mostradas são exatamente zero.
Tarefa 3 — ruído fraco (q → 1, p → 0)
Pela transformação de Poisson,

\(\theta_k(q)=\frac1\sigma\sum_{n\in\mathbb Z}p^{n^2}e^{2\pi i nk/6},\qquad p=e^{-\pi/\sigma^2}.\)

Até a ordem necessária, \(\sigma^2\theta_k^2=1+4c_kp+4c_k^2p^2+O(p^3)\), com \(c_k=\cos(\pi k/3)\). O fator comum \(\sigma^{-2}\) cancela em P. Os coeficientes abaixo são os de \(g_X=P_X-P_{nat}\).
Representante	Coeficiente exato de p¹	p¹ (40 dígitos)	Coeficiente exato de p²	p² (40 dígitos)
(0,1,1,2,2,3)	\(0\)	0.0	\(- \frac{1}{6}\)	-0.1666666666666666666666666666666666666667
(0,1,1,2,3,2)	\(0\)	0.0	\(- \frac{1}{6}\)	-0.1666666666666666666666666666666666666667
(0,1,1,3,2,2)	\(0\)	0.0	\(0\)	0.0
(0,1,2,1,2,3)	\(0\)	0.0	\(- \frac{3}{2}\)	-1.5
(0,1,2,1,3,2)	\(0\)	0.0	\(- \frac{7}{6}\)	-1.166666666666666666666666666666666666667
(0,1,2,2,1,3)	\(0\)	0.0	\(- \frac{7}{6}\)	-1.166666666666666666666666666666666666667
(0,1,2,2,3,1)	\(0\)	0.0	\(- \frac{1}{6}\)	-0.1666666666666666666666666666666666666667
(0,1,2,3,1,2)	\(0\)	0.0	\(- \frac{2}{3}\)	-0.6666666666666666666666666666666666666667
(0,1,2,3,2,1)	\(0\)	0.0	\(0\)	0.0
(0,1,3,1,2,2)	\(0\)	0.0	\(- \frac{3}{2}\)	-1.5
(0,1,3,2,1,2)	\(0\)	0.0	\(- \frac{7}{6}\)	-1.166666666666666666666666666666666666667
(0,2,1,1,2,3)	\(0\)	0.0	\(- \frac{7}{6}\)	-1.166666666666666666666666666666666666667
(0,2,1,1,3,2)	\(0\)	0.0	\(- \frac{3}{2}\)	-1.5
(0,2,1,2,1,3)	\(0\)	0.0	\(- \frac{1}{6}\)	-0.1666666666666666666666666666666666666667
(0,2,1,3,1,2)	\(0\)	0.0	\(0\)	0.0
(0,2,2,1,1,3)	\(0\)	0.0	\(- \frac{3}{2}\)	-1.5


O coeficiente de \(p^1\) é zero em todas as 16 órbitas. O menor (mais negativo) coeficiente de \(p^2\) entre as órbitas diferentes da natural é \(-3/2\), atingido por:
- (0,1,2,1,2,3)
- (0,1,3,1,2,2)
- (0,2,1,1,3,2)
- (0,2,2,1,1,3)
Dúvidas e limitações
- A expressão “menor coeficiente” foi interpretada na ordem usual dos números reais (isto é, o mais negativo).
- Para a tarefa 2, “primeiro termo não nulo” foi entendido como o primeiro coeficiente não nulo da série assintótica em potências de q. Três órbitas têm diferença identicamente nula, portanto não possuem primeiro termo não nulo.
- A verificação numérica de invariância usa truncamento da soma theta em \(|m|\le100\) e aritmética de 85 dígitos. O argumento algébrico acima estabelece a invariância exatamente.
- Os decimais são aproximações numéricas dos coeficientes exatos; quando a expressão exata é zero, o decimal é zero.
- Não foi consultada nenhuma fonte externa nem utilizado python-flint.
Código completo utilizado
Dependências: sympy e mpmath. O script enumera sequências/órbitas, deriva a fórmula espectral, calcula as expansões simbólicas e verifica numericamente as órbitas.
import itertools
from collections import Counter
import sympy as sp
import mpmath as mp

labels = [0, 1, 1, 2, 2, 3]
seqs = sorted(set(itertools.permutations(labels)))

def act(seq, typ, s):
    out = [None] * 6
    for f, v in enumerate(seq):
        nf = (f+s) % 6 if typ == 0 else (-f+s) % 6
        out[nf] = v
    return tuple(out)

unseen = set(seqs)
orbits = []
while unseen:
    x = min(unseen)
    orb = {act(x, t, s) for t in (0, 1) for s in range(6)}
    orbits.append(sorted(orb))
    unseen -= orb
nat = (0, 1, 2, 3, 2, 1)

# A matriz de Gram é circulante; seus autovalores são 3*A_r/sum(A).
# Daí P = (sum_r sqrt(A_r))**2 / (3*sum_r A_r).
q, p = sp.symbols('q p', positive=True)
def theta_poly(k, N=30):
    return sum(q**((k+6*m)**2) for m in range(-3, 4)
               if (k+6*m)**2 <= N)
th = {k: theta_poly(k) for k in range(4)}
t2 = {k: sp.series(th[k]**2, q, 0, 20).removeO().expand()
      for k in range(4)}

def P_expr(seq, td):
    A = [sum(td[seq[f]] for f in range(6) if f % 3 == r)
         for r in range(3)]
    return sp.Add(*[sp.sqrt(x) for x in A])**2 / (3*sum(A))

Pn = P_expr(nat, t2)
expansions = {o[0]: sp.series(P_expr(o[0], t2)-Pn, q, 0, 12)
                    .removeO().expand() for o in orbits}

# Transformação de Poisson: c_k = cos(pi*k/3);
# sigma**2 * theta_k**2 = 1 + 4*c_k*p + 4*c_k**2*p**2 + O(p**3).
c = {0: sp.Integer(1), 1: sp.Rational(1,2),
     2: sp.Rational(-1,2), 3: sp.Integer(-1)}
t2p = {k: 1 + 4*c[k]*p + 4*c[k]**2*p**2 for k in range(4)}
Pp = {o[0]: sp.series(P_expr(o[0], t2p), p, 0, 3)
            .removeO().expand() for o in orbits}
natp = Pp[nat]
gcoeff = {s: (sp.simplify((v-natp).coeff(p,1)),
              sp.simplify((v-natp).coeff(p,2)))
          for s,v in Pp.items()}

# Verificação numérica de todas as sequências em q=0.1, 0.5, 0.9.
mp.mp.dps = 85
def theta_mp(k, qq):
    return mp.fsum(qq**((k+6*m)**2) for m in range(-100,101))
def P_mp(seq, qq):
    vals = [theta_mp(k,qq)**2 for k in range(4)]
    A = [sum(vals[seq[f]] for f in range(6) if f%3 == r)
         for r in range(3)]
    return sum(mp.sqrt(x) for x in A)**2 / (3*sum(A))
for qq in map(mp.mpf, ['0.1','0.5','0.9']):
    spreads = []
    for orb in orbits:
        values = [P_mp(s,qq) for s in orb]
        spreads.append(max(values)-min(values))
    print('q =', qq, 'max orbit spread =', max(spreads))

print('sequences:', len(seqs), 'orbits:', len(orbits),
      'orbit-size counts:', Counter(map(len,orbits)))
for orb in orbits:
    s = orb[0]
    print(s, len(orb), 'q-series:', expansions[s],
          'p coefficients:', gcoeff[s])