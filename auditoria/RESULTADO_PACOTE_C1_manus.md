RESULTADO_PACOTE_C1

Projeto PONTE_FOURIER — cálculo independente a partir exclusivamente das definições fornecidas.
Convenção numérica: interpretei q = 0,1 como q = 0.1, usando vírgula como separador decimal.

Resumo estrutural

•
Número de sequências distintas: 180, obtido exatamente como 6!/(2!2!).

•
Número de órbitas D₆: 16.

•
Para o cálculo, usei a identidade espectral exata: se A_f = θ_{ℓ(f)}², Z=Σ_f A_f e B_j=A_j+A_{j+3}, então os autovalores de G são 3B_j/Z e, portanto, P=(Σ_j√B_j)²/(3Z).

Tarefa 1 — classes e invariância

A ação foi calculada por f ↦ f+s e f ↦ -f+s em Z₆. O representante é o menor em ordem lexicográfica.

#
Representante
tamanho
sequências da órbita
P(q=0.1) (30 dígitos)
P(q=0.5) (30 dígitos)
P(q=0.9) (30 dígitos)
variação máxima na órbita
1
011223
12
011223, 032211, 103221, 110322, 112230, 122301, 211032, 221103, 223011, 230112, 301122, 322110
0.470588269204142772982199372644
0.889461888888657847106920747839
0.999102506707260545166020137832
0.0
2
011232
12
011232, 023211, 102321, 110232, 112320, 123201, 201123, 211023, 232011, 232110, 320112, 321102
0.470588269204142772982199372644
0.889461888888657847106920747839
0.999102506707260545166020137832
0.0
3
011322
12
011322, 022311, 102231, 110223, 113220, 132201, 201132, 220113, 223110, 231102, 311022, 322011
0.470588304498252199250437386392
0.891177198404049524881232626495
0.99998495044621711239093653013
0.0
4
012123
12
012123, 032121, 103212, 121032, 121230, 123012, 210321, 212103, 212301, 230121, 301212, 321210
0.399091047875213351188051845432
0.627337192590177593308862870361
0.991859126029745935305200604404
0.0
5
012132
12
012132, 023121, 102312, 121023, 121320, 132012, 201213, 210231, 213201, 231210, 312102, 320121
0.399120930115843415101368962056
0.643750711369645927775180998177
0.993760604499655035718995125269
0.0
6
012213
12
012213, 031221, 103122, 122103, 122130, 130122, 210312, 213012, 221031, 221301, 301221, 312210
0.425840193663632122450592245855
0.693911989000266400171799365527
0.993566671419616321509835523295
0.0
7
012231
12
012231, 013221, 101223, 101322, 122310, 132210, 210132, 221013, 223101, 231012, 310122, 322101
0.470588269204142772982199372644
0.889461888888657847106920747839
0.999102506707260545166020137832
0.0
8
012312
12
012312, 021321, 102132, 120123, 123120, 132102, 201231, 210213, 213210, 231201, 312012, 321021
0.425871094651904664033733473906
0.712702869854470415561985852298
0.996350623513743120075997550611
0.0
9
012321
6
012321, 101232, 123210, 210123, 232101, 321012
0.470588304498252199250437386392
0.891177198404049524881232626495
0.99998495044621711239093653013
0.0
10
013122
12
013122, 022131, 102213, 122013, 131022, 131220, 201312, 213102, 220131, 221310, 310221, 312201
0.399091047875213351188051845432
0.627337192590177593308862870361
0.991859126029745935305200604404
0.0
11
013212
12
013212, 021231, 102123, 120132, 123102, 132120, 201321, 212013, 212310, 231021, 310212, 321201
0.425840193663632122450592245855
0.693911989000266400171799365527
0.993566671419616321509835523295
0.0
12
021123
12
021123, 032112, 112032, 112302, 120321, 123021, 203211, 211203, 211230, 230211, 302112, 321120
0.399120930115843415101368962056
0.643750711369645927775180998177
0.993760604499655035718995125269
0.0
13
021132
12
021132, 023112, 112023, 113202, 120231, 132021, 202113, 202311, 211320, 231120, 311202, 320211
0.399091047875213351188051845432
0.627337192590177593308862870361
0.991859126029745935305200604404
0.0
14
021213
12
021213, 031212, 120312, 121203, 121302, 130212, 203121, 212031, 212130, 213021, 302121, 312120
0.470588269204142772982199372644
0.889461888888657847106920747839
0.999102506707260545166020137832
0.0
15
021312
6
021312, 120213, 131202, 202131, 213120, 312021
0.470588304498252199250437386392
0.891177198404049524881232626495
0.99998495044621711239093653013
0.0
16
022113
12
022113, 031122, 112203, 113022, 122031, 130221, 203112, 211302, 220311, 221130, 302211, 311220
0.399091047875213351188051845432
0.627337192590177593308862870361
0.991859126029745935305200604404
0.0




Argumento de invariância. Uma rotação/reflexão apenas permuta os pesos w_f. Em G, isso equivale a uma conjugação unitária (a rotação dá fases diagonais; a reflexão dá conjugação/permutação compatível), logo preserva os autovalores de G e a raiz PSD transformada unitariamente. Como, nesta família, G é circulante e todos os elementos diagonais de √G são iguais, a expressão dada para P depende apenas do espectro; portanto é constante em cada órbita. A coluna “variação máxima” confirma numericamente isso para todas as sequências, com 100 dígitos internos.

Tarefa 2 — ruído forte (q → 0)

As séries são em potências inteiras de q: cada θ_k é uma série em potências inteiras (expoentes quadrados inteiros), e a fórmula espectral contém raízes de séries cujo expoente líder é par, produzindo novamente potências inteiras.

Representante
primeiro termo não nulo de g_X
expoente
coeficiente exato
coeficiente (40 dígitos)
011223
(-1/3) q^7
7
-1/3
-0.3333333333333333333333333333333333333333
011232
(-1/3) q^7
7
-1/3
-0.3333333333333333333333333333333333333333
011322
nenhum (g_X é identicamente zero)
—
—
—
012123
(-2/3) q^1
1
-2/3
-0.6666666666666666666666666666666666666667
012132
(-2/3) q^1
1
-2/3
-0.6666666666666666666666666666666666666667
012213
(-4/3 + 2*sqrt(2)/3) q^1
1
-4/3 + 2*sqrt(2)/3
-0.3905242917512699674655408505268679476202
012231
(-1/3) q^7
7
-1/3
-0.3333333333333333333333333333333333333333
012312
(-4/3 + 2*sqrt(2)/3) q^1
1
-4/3 + 2*sqrt(2)/3
-0.3905242917512699674655408505268679476202
013122
(-2/3) q^1
1
-2/3
-0.6666666666666666666666666666666666666667
013212
(-4/3 + 2*sqrt(2)/3) q^1
1
-4/3 + 2*sqrt(2)/3
-0.3905242917512699674655408505268679476202
021123
(-2/3) q^1
1
-2/3
-0.6666666666666666666666666666666666666667
021132
(-2/3) q^1
1
-2/3
-0.6666666666666666666666666666666666666667
021213
(-1/3) q^7
7
-1/3
-0.3333333333333333333333333333333333333333
021312
nenhum (g_X é identicamente zero)
—
—
—
022113
(-2/3) q^1
1
-2/3
-0.6666666666666666666666666666666666666667




O maior expoente líder encontrado é 7.

Representante
expansão de g_X(q) até q¹¹ (coeficientes exatos)
011223
(-1/3)q^7 - (1/3)q^8 + (4/3)q^9 + (2/3)q^10 - (8/3)q^11
011232
(-1/3)q^7 - (1/3)q^8 + (4/3)q^9 + (2/3)q^10 - (8/3)q^11
012231
(-1/3)q^7 - (1/3)q^8 + (4/3)q^9 + (2/3)q^10 - (8/3)q^11
021213
(-1/3)q^7 - (1/3)q^8 + (4/3)q^9 + (2/3)q^10 - (8/3)q^11




Tarefa 3 — ruído fraco (q → 1, p → 0)

Usei Poisson exatamente na forma θ_k = C[1+Σ_{n≥1}2 cos(πnk/3)p^{n²}], com C comum cancelando nos pesos.

Representante
coeficiente exato de p¹ em g_X
valor de p¹ (40 dígitos)
coeficiente exato de p² em g_X
valor de p² (40 dígitos)
011223
0
0
-1/6
-0.1666666666666666666666666666666666666667
011232
0
0
-1/6
-0.1666666666666666666666666666666666666667
011322
0
0
0
0
012123
0
0
-3/2
-1.500000000000000000000000000000000000000
012132
0
0
-7/6
-1.166666666666666666666666666666666666667
012213
0
0
-7/6
-1.166666666666666666666666666666666666667
012231
0
0
-1/6
-0.1666666666666666666666666666666666666667
012312
0
0
-2/3
-0.6666666666666666666666666666666666666667
012321
0
0
0
0
013122
0
0
-3/2
-1.500000000000000000000000000000000000000
013212
0
0
-7/6
-1.166666666666666666666666666666666666667
021123
0
0
-7/6
-1.166666666666666666666666666666666666667
021132
0
0
-3/2
-1.500000000000000000000000000000000000000
021213
0
0
-1/6
-0.1666666666666666666666666666666666666667
021312
0
0
0
0
022113
0
0
-3/2
-1.500000000000000000000000000000000000000




O menor coeficiente de p² entre as órbitas diferentes da natural é -3/2 ≈ -1.500000000000000000000000000000000000000, ocorrendo em: 012123, 013122, 021132, 022113.

Dúvidas e limitações

•
A notação q = 0,1 foi tratada como o decimal 0.1; se pretendia q=0 ou outra convenção, essa linha precisa ser recalculada.

•
Em q=0 exatamente, vários pesos são zero e a fórmula original envolve normalização por Σ θ²; os resultados assintóticos são limites q→0+, não uma avaliação literal em q=0.

•
As expressões “exatas” das séries são coeficientes algébricos/racionais obtidos simbolicamente por SymPy; os valores decimais foram apenas aproximações de exibição.

•
A checagem numérica de invariância foi feita com 100 dígitos internos e exibida com 30 dígitos; a variação máxima reportada é entre sequências da mesma órbita.

Código completo usado

Python


import itertools, math
from fractions import Fraction
import sympy as sp
import mpmath as mp

mp.mp.dps = 100
q, p = sp.symbols('q p', positive=True)
labels = (0,1,1,2,2,3)
natural = (0,1,2,3,2,1)

# ---------- combinatória D6 ----------
def rotations(x):
    return [tuple(x[(f-s)%6] for f in range(6)) for s in range(6)]
def dihedral_images(x):
    ans = set()
    for s in range(6):
        ans.add(tuple(x[(f-s)%6] for f in range(6)))       # f -> f+s
        ans.add(tuple(x[(s-f)%6] for f in range(6)))       # f -> -f+s
    return ans
allseq = sorted(set(itertools.permutations(labels)))
unseen = set(allseq)
orbits = []
while unseen:
    x = min(unseen)
    orb = dihedral_images(x)
    orbits.append((x, tuple(sorted(orb))))
    unseen -= orb
orbits.sort(key=lambda z:z[0])

# ---------- theta and P ----------
def theta_series(k, var=q, maxexp=100):
    # exact finite truncation of sum over m, enough through maxexp
    terms=[]
    for m in range(-20,21):
        e=(k+6*m)**2
        if e <= maxexp: terms.append(var**e)
    return sum(terms)

def P_expr_from_A(A):
    B=[A[j]+A[j+3] for j in range(3)]
    Z=sum(A)
    return (sum(sp.sqrt(x) for x in B)**2)/(3*Z)

def P_series_q(x, order):
    A=[theta_series(k,q,order+30)**2 for k in x]
    # series each root jointly; sympy handles integer leading powers here
    return sp.series(P_expr_from_A(A), q, 0, order+1).removeO().expand()

def P_series_p(x, order=3):
    # Poisson form, common factor omitted. Terms n^2 <= order.
    T=[]
    for k in range(4):
        T.append(sum(p**(n*n)*sp.exp(2*sp.pi*sp.I*n*k/6) for n in range(-3,4) if n*n<=order))
    A=[sp.expand_complex(T[k])**2 for k in x]
    A=[sp.series(sp.expand(a),p,0,order+1).removeO() for a in A]
    return sp.series(P_expr_from_A(A),p,0,order+1).removeO().expand()

# More robust exact p series using cos formula (avoids complex residuals)
def theta_p(k, order):
    return 1 + sum(2*sp.cos(sp.pi*n*k/3)*p**(n*n) for n in range(1, int(math.sqrt(order))+1) if n*n<=order)
def P_series_p2(x):
    A=[theta_p(k,2)**2 for k in x]
    return sp.series(P_expr_from_A(A),p,0,3).removeO().expand()

Pq_cache={}
for x,_ in orbits:
    Pq_cache[x]=P_series_q(x,11)
Pnat_q=Pq_cache[natural]
Pp_cache={x:P_series_p2(x) for x,_ in orbits}
Pnat_p=Pp_cache[natural]

# ---------- numerical P ----------
def theta_num(k, qq):
    # convergent direct sum, high precision
    return mp.fsum([qq**((k+6*m)**2) for m in range(-20,21)])
def P_num(x, qq):
    A=[theta_num(k,qq)**2 for k in x]
    Z=mp.fsum(A)
    B=[A[j]+A[j+3] for j in range(3)]
    return (mp.fsum([mp.sqrt(v) for v in B])**2)/(3*Z)
def fmt_mp(v, n=40):
    return mp.nstr(v, n)
def fmt_sp(v, n=40):
    if v is None: return '0'
    v=sp.simplify(v)
    return str(v) + '  (≈ ' + sp.N(v,n) .__str__() + ')' if False else str(v)
def decimal_sp(v,n=40):
    return sp.N(sp.simplify(v),n).__str__()

def series_terms(expr, var, maxpow):
    poly=sp.Poly(sp.expand(expr),var)
    return [(e[0], sp.simplify(poly.coeff_monomial(var**e[0]))) for e in sorted(poly.monoms(), key=lambda z:z[0]) if e[0]<=maxpow]

def coeff(expr,var,n): return sp.simplify(sp.expand(expr).coeff(var,n))

# ---------- Markdown ----------
out=[]
out.append('# RESULTADO_PACOTE_C1\n')
out.append('Projeto PONTE_FOURIER — cálculo independente a partir exclusivamente das definições fornecidas.\n')
out.append('**Convenção numérica:** interpretei `q = 0,1` como `q = 0.1`, usando vírgula como separador decimal.\n')
out.append('## Resumo estrutural\n')
out.append(f'- Número de sequências distintas: **{len(allseq)}**, obtido exatamente como `6!/(2!2!)`.\n')
out.append(f'- Número de órbitas D₆: **{len(orbits)}**.\n')
out.append('- Para o cálculo, usei a identidade espectral exata: se `A_f = θ_{ℓ(f)}²`, `Z=Σ_f A_f` e `B_j=A_j+A_{j+3}`, então os autovalores de `G` são `3B_j/Z` e, portanto, `P=(Σ_j√B_j)²/(3Z)`.\n')

out.append('## Tarefa 1 — classes e invariância\n')
out.append('A ação foi calculada por `f ↦ f+s` e `f ↦ -f+s` em `Z₆`. O representante é o menor em ordem lexicográfica.\n')
out.append('| # | Representante | tamanho | sequências da órbita | P(q=0.1) (30 dígitos) | P(q=0.5) (30 dígitos) | P(q=0.9) (30 dígitos) | variação máxima na órbita |\n|---:|:---:|---:|:---|---:|---:|---:|---:|\n')
for i,(rep,orb) in enumerate(orbits,1):
    vals=[]; maxdev=mp.mpf('0')
    for qq in [mp.mpf('0.1'),mp.mpf('0.5'),mp.mpf('0.9')]:
        vv=[P_num(x,qq) for x in orb]
        vals.append(fmt_mp(vv[0],30))
        maxdev=max(maxdev,max(abs(v-vv[0]) for v in vv))
    seqs=', '.join(''.join(map(str,x)) for x in orb)
    out.append(f'| {i} | `{"".join(map(str,rep))}` | {len(orb)} | `{seqs}` | {vals[0]} | {vals[1]} | {vals[2]} | {fmt_mp(maxdev,5)} |\n')
out.append('\n**Argumento de invariância.** Uma rotação/reflexão apenas permuta os pesos `w_f`. Em `G`, isso equivale a uma conjugação unitária (a rotação dá fases diagonais; a reflexão dá conjugação/permutação compatível), logo preserva os autovalores de `G` e a raiz PSD transformada unitariamente. Como, nesta família, `G` é circulante e todos os elementos diagonais de `√G` são iguais, a expressão dada para `P` depende apenas do espectro; portanto é constante em cada órbita. A coluna “variação máxima” confirma numericamente isso para todas as sequências, com 100 dígitos internos.\n')

out.append('## Tarefa 2 — ruído forte (`q → 0`)\n')
out.append('As séries são em potências inteiras de `q`: cada `θ_k` é uma série em potências inteiras (expoentes quadrados inteiros), e a fórmula espectral contém raízes de séries cujo expoente líder é par, produzindo novamente potências inteiras.\n')
out.append('| Representante | primeiro termo não nulo de `g_X` | expoente | coeficiente exato | coeficiente (40 dígitos) |\n|:---:|:---|---:|:---|---:|\n')
strong_info={}
for rep,_ in orbits:
    if rep==natural: continue
    d=sp.series(Pq_cache[rep]-Pnat_q,q,0,12).removeO().expand()
    terms=[(ee,cc) for ee,cc in series_terms(d,q,11) if cc != 0]
    if terms:
        e,c=terms[0]
    else: e,c='—',sp.Integer(0)
    strong_info[rep]=(e,c,d)
    if e == '—':
        first='nenhum (g_X é identicamente zero)'
        exptext='—'
    else:
        first=f'({c}) q^{e}'
        exptext=str(e)
    ctext = str(c) if e != '—' else '—'
    dtext = decimal_sp(c,40) if e != '—' else '—'
    out.append(f'| `{"".join(map(str,rep))}` | `{first}` | {exptext} | `{ctext}` | {dtext} |\n')
maxe=max(e for e,c,d in strong_info.values() if e != '—')
out.append(f'\nO maior expoente líder encontrado é **{maxe}**.\n\n')
out.append('| Representante | expansão de `g_X(q)` até `q¹¹` (coeficientes exatos) |\n|:---:|:---|\n')
for rep,(e,c,d) in strong_info.items():
    if e==maxe:
        terms=series_terms(d,q,11)
        text=' + '.join([f'({cc})q^{ee}' for ee,cc in terms]).replace('+ (-','- (')
        out.append(f'| `{"".join(map(str,rep))}` | `{text}` |\n')

out.append('\n## Tarefa 3 — ruído fraco (`q → 1`, `p → 0`)\n')
out.append('Usei Poisson exatamente na forma `θ_k = C[1+Σ_{n≥1}2 cos(πnk/3)p^{n²}]`, com `C` comum cancelando nos pesos.\n')
out.append('| Representante | coeficiente exato de `p¹` em `g_X` | valor de `p¹` (40 dígitos) | coeficiente exato de `p²` em `g_X` | valor de `p²` (40 dígitos) |\n|:---:|:---|---:|:---|---:|\n')
weak_rows=[]
for rep,_ in orbits:
    d=sp.series(Pp_cache[rep]-Pnat_p,p,0,3).removeO().expand()
    c1=sp.simplify(coeff(d,p,1)); c2=sp.simplify(coeff(d,p,2))
    weak_rows.append((rep,c1,c2))
    out.append(f'| `{"".join(map(str,rep))}` | `{c1}` | {decimal_sp(c1,40)} | `{c2}` | {decimal_sp(c2,40)} |\n')
non_nat=[r for r in weak_rows if r[0]!=natural]
minc=min(r[2] for r in non_nat)
mins=[r[0] for r in non_nat if sp.simplify(r[2]-minc)==0]
out.append(f'\nO menor coeficiente de `p²` entre as órbitas diferentes da natural é **`{minc}` ≈ {decimal_sp(minc,40)}**, ocorrendo em: {", ".join("`"+"".join(map(str,r))+"`" for r in mins)}.\n')

out.append('\n## Dúvidas e limitações\n')
out.append('- A notação `q = 0,1` foi tratada como o decimal `0.1`; se pretendia `q=0` ou outra convenção, essa linha precisa ser recalculada.\n')
out.append('- Em `q=0` exatamente, vários pesos são zero e a fórmula original envolve normalização por `Σ θ²`; os resultados assintóticos são limites `q→0+`, não uma avaliação literal em `q=0`.\n')
out.append('- As expressões “exatas” das séries são coeficientes algébricos/racionais obtidos simbolicamente por SymPy; os valores decimais foram apenas aproximações de exibição.\n')
out.append('- A checagem numérica de invariância foi feita com 100 dígitos internos e exibida com 30 dígitos; a variação máxima reportada é entre sequências da mesma órbita.\n')

out.append('\n## Código completo usado\n\n```python\n')
with open('/home/ubuntu/calcula_c1.py') as f: out.append(f.read())
out.append('```\n')
open('/home/ubuntu/RESULTADO_PACOTE_C1.md','w').write(''.join(out))
print('done',len(orbits),len(allseq))



