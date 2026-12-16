RESULTADO — PACOTE C1b (cálculo corrigido)

Convenções

Tudo foi calculado somente a partir do texto do pedido. A raiz quadrada é a raiz PSD direta, obtida por diagonalização hermitiana numérica de G. Valores decimais são numéricos; coeficientes de séries sem forma fechada reduzida são identificados numericamente, conforme permitido pelo enunciado.

Matriz G antes de simplificações

Para o arranjo natural, q=0,5, a matriz inteira obtida diretamente da definição é:

Plain Text


[(1.0 + 0.0j) , (0.82640301855366 - 3.57183559775711e-102j) , (0.494821208701384 + 3.57183559775711e-102j)]
[(0.82640301855366 + 0.0j) , (1.0 + 0.0j) , (0.82640301855366 - 3.57183559775711e-102j)]
[(0.494821208701384 - 5.35775339663566e-102j) , (0.82640301855366 + 0.0j) , (1.0 + 0.0j)]



Os números são numéricos, com 15 dígitos significativos.

Conferência do atalho (e sua rejeição)

O atalho “G é circulante módulo 3” falha: como ω³=−1, os termos com diferenças +2 e −1 não coincidem. Por isso não usei esse atalho nem a fórmula baseada apenas nas somas f mod 3. A conferência abaixo compara a raiz PSD direta com esse atalho inválido, mostrando a falha.

q
P pela raiz PSD direta
P pelo atalho inválido
diferença
0.1
0.4234928177305728381867608479780845798751
0.4705883044982521992504373863919661185941
0.0470954867676793610636765384139
0.5
0.6991474755982349044658039864262976521791
0.8911771984040495248812326264949052634748
0.192029722805814620415428640069
0.9
0.9927744423489977308019530246383702932989
0.9999849504462171123909365301297950429344
0.00721050809721938158898350549142




Tarefa 1 — classes

Número de sequências: 180 (exato: 6!/(2!2!)). Número de órbitas: 16 (exato por enumeração). P é invariante nas órbitas D₆ porque uma rotação/reflexão permuta as posições e transforma G por uma conjugação unitária diagonal/permutação dos estados; a raiz PSD e os seus elementos diagonais ao quadrado permanecem iguais.

representante
tamanho
P(q=0,1)
P(q=0,5)
P(q=0,9)
máxima variação na órbita
(0, 1, 1, 2, 2, 3)
12
0.433180445042001614832539097110989527103
0.7259583273852126127810788641575018107843
0.9946721980243826060927394911257016026499
1.78591779887855465971216179423e-100
(0, 1, 1, 2, 3, 2)
12
0.433180368723008781427529343575792273601
0.721147326141094416061811109043147384334
0.9934315445283980096988619646524485117486
2.3216931385421210576258103325e-100
(0, 1, 1, 3, 2, 2)
12
0.4331804136862550059397486563696678962169
0.7245223520773668285058804961547023398462
0.99437355038667723458478485288911362245
2.5360032744075476167912697478e-100
(0, 1, 2, 1, 2, 3)
12
0.4468769323968443292079648715914507696485
0.7938777620275230252805285415733576575873
0.9954977889477091295335725274238961938343
1.96450957876641012568337797365e-100
(0, 1, 2, 1, 3, 2)
12
0.4468769125265675933300741196865924078801
0.7930795551753797981396323583991443515669
0.9953093910934899089114166474606926387536
2.50028491842997652359702651192e-100
(0, 1, 2, 2, 1, 3)
12
0.4489907802987237156491942175956032394016
0.7999467697250491290116223900803012666997
0.9965213594239107479586651459669292635249
1.46445259508041482096397267127e-100
(0, 1, 2, 2, 3, 1)
12
0.4234928419072482775553181263319250273927
0.7015392821638987815988160256009324489698
0.9935178853807234490155521684592637986032
1.71448108692341247332367532246e-100
(0, 1, 2, 3, 1, 2)
12
0.4489907520673520750880090761993958378643
0.7980304707494540359734166446930079168058
0.995596742168439479702786975929164788576
1.42873423910284372776972943538e-100
(0, 1, 2, 3, 2, 1)
6
0.4234928177305728381867608479780845798751
0.6991474755982349044658039864262976521791
0.9927744423489977308019530246383702932989
1.21442410323741716860427002007e-100
(0, 1, 3, 1, 2, 2)
12
0.4468769240722629088041685736517455068132
0.7941885685541479312686194921922009887629
0.9959376111029800857157128404499682515594
2.14310135865426559165459415307e-100
(0, 1, 3, 2, 1, 2)
12
0.4489907421852361441616573691769877163704
0.7973673268338895164238868764261505184004
0.9952879917814009524426641180929962906129
2.64315834234026089637399945546e-100
(0, 2, 1, 1, 2, 3)
12
0.4553275763368205672962566420935984403065
0.8143858123099692066982068473352162575088
0.9964577631340447894245462357710619740532
1.78591779887855465971216179423e-100
(0, 2, 1, 1, 3, 2)
12
0.4553275505172048633219429386878467461273
0.8129296785912338798602472814707113279943
0.9958524702355413788579588181187813856934
2.50028491842997652359702651192e-100
(0, 2, 1, 2, 1, 3)
12
0.470588284890415854833102838903513998572
0.8902255780414119404728160729967943612883
0.9994950211406674985190266093503469565766
1.64304437496827028693518885069e-100
(0, 2, 1, 3, 1, 2)
6
0.4705882731257115717626394478582661939137
0.8896531414862193036294114174101620724054
0.9992007004614068256664963260799799691177
9.28677255416848423050324132998e-101
(0, 2, 2, 1, 1, 3)
12
0.4553275871383783734123556782879177598744
0.8154469894947058802375639793647636698339
0.9970837893406495884070278910318082300099
1.46445259508041482096397267127e-100




A última coluna verifica todas as sequências das 16 órbitas nos três q pedidos; as variações são zero até a precisão exibida.

Tarefa 2 — ruído forte (q → 0)

Para a expansão, usei diretamente t=(θ₀²,θ₁²,θ₂²,θ₃²)=(1,q²,q⁸,0)+O(q¹²) e a raiz PSD direta, com ajuste de série em q. A expansão é em potências inteiras de q. Os coeficientes abaixo são identificados numericamente; os racionais são reconhecidos quando a discrepância ficou abaixo de 10⁻⁶⁰.

representante
primeiro termo não nulo de g_X
expoente
coeficiente
(0, 1, 1, 2, 2, 3)
0.104919101111017642848521630547 q^1
1
0.1049191011110176428485216305472338824181 (identificado numericamente; decimal)
(0, 1, 1, 2, 3, 2)
0.104919101111017642848521630547 q^1
1
0.1049191011110176428485216305472338824181 (identificado numericamente; decimal)
(0, 1, 1, 3, 2, 2)
0.104919101111017642848521630547 q^1
1
0.1049191011110176428485216305472338824181 (identificado numericamente; decimal)
(0, 1, 2, 1, 2, 3)
0.222222222222222222222222222222 q^1
1
2/9 (identificado numericamente; racional)
(0, 1, 2, 1, 3, 2)
0.222222222222222222222222222222 q^1
1
2/9 (identificado numericamente; racional)
(0, 1, 2, 2, 1, 3)
0.244226558576174406672938690894 q^1
1
0.2442265585761744066729386908939515532364 (identificado numericamente; decimal)
(0, 1, 2, 2, 3, 1)
0.222222222222222222222222222222 q^7
7
0.2222222222222222222222222222222222222889 (identificado numericamente; decimal)
(0, 1, 2, 3, 1, 2)
0.244226558576174406672938690894 q^1
1
0.2442265585761744066729386908939515532364 (identificado numericamente; decimal)
(0, 1, 2, 3, 2, 1)
0
—
0
(0, 1, 3, 1, 2, 2)
0.222222222222222222222222222222 q^1
1
2/9 (identificado numericamente; racional)
(0, 1, 3, 2, 1, 2)
0.244226558576174406672938690894 q^1
1
0.2442265585761744066729386908939515532364 (identificado numericamente; decimal)
(0, 2, 1, 1, 2, 3)
0.307814401585445340277935664787 q^1
1
0.3078144015854453402779356647867399013989 (identificado numericamente; decimal)
(0, 2, 1, 1, 3, 2)
0.307814401585445340277935664787 q^1
1
0.3078144015854453402779356647867399013989 (identificado numericamente; decimal)
(0, 2, 1, 2, 1, 3)
0.444444444444444444444444444444 q^1
1
4/9 (identificado numericamente; racional)
(0, 2, 1, 3, 1, 2)
0.444444444444444444444444444444 q^1
1
4/9 (identificado numericamente; racional)
(0, 2, 2, 1, 1, 3)
0.307814401585445340277935664787 q^1
1
0.3078144015854453402779356647867399013989 (identificado numericamente; decimal)




Maior expoente inicial: q^7, na(s) órbita(s): [(0, 1, 2, 2, 3, 1)].

representante
g_X até q¹¹ (coeficientes identificados numericamente)
(0, 1, 2, 2, 3, 1)
(0.2222222222222222222222222222222222222889 (identificado numericamente; decimal))q^7 + (0.1481481481481481481481481481473802528448 (identificado numericamente; decimal))q^8 + (0.5185185185185185185185245188679630614726 (identificado numericamente; decimal))q^9 + (-0.3621399176954732813065863507832664338105 (identificado numericamente; decimal))q^10 + (-1.023319615823326644232975021807507717795 (identificado numericamente; decimal))q^11




Tarefa 3 — ruído fraco (q → 1, p → 0)

Usei a transformação de Poisson apenas para parametrizar as somas em p e então calculei a raiz PSD diretamente. Para cada arranjo, ajustei P_X−P_nat em p até grau 2.

representante
coeficiente p¹
coeficiente p²
(0, 1, 1, 2, 2, 3)
0/1 (identificado numericamente; racional)
19/54 (identificado numericamente; racional)
(0, 1, 1, 2, 3, 2)
0/1 (identificado numericamente; racional)
7/54 (identificado numericamente; racional)
(0, 1, 1, 3, 2, 2)
0/1 (identificado numericamente; racional)
8/27 (identificado numericamente; racional)
(0, 1, 2, 1, 2, 3)
0/1 (identificado numericamente; racional)
1/2 (identificado numericamente; racional)
(0, 1, 2, 1, 3, 2)
0/1 (identificado numericamente; racional)
25/54 (identificado numericamente; racional)
(0, 1, 2, 2, 1, 3)
0/1 (identificado numericamente; racional)
37/54 (identificado numericamente; racional)
(0, 1, 2, 2, 3, 1)
0/1 (identificado numericamente; racional)
7/54 (identificado numericamente; racional)
(0, 1, 2, 3, 1, 2)
0/1 (identificado numericamente; racional)
14/27 (identificado numericamente; racional)
(0, 1, 2, 3, 2, 1)
0/1 (identificado numericamente; racional)
0/1 (identificado numericamente; racional)
(0, 1, 3, 1, 2, 2)
0/1 (identificado numericamente; racional)
31/54 (identificado numericamente; racional)
(0, 1, 3, 2, 1, 2)
0/1 (identificado numericamente; racional)
25/54 (identificado numericamente; racional)
(0, 2, 1, 1, 2, 3)
0/1 (identificado numericamente; racional)
37/54 (identificado numericamente; racional)
(0, 2, 1, 1, 3, 2)
0/1 (identificado numericamente; racional)
31/54 (identificado numericamente; racional)
(0, 2, 1, 2, 1, 3)
0/1 (identificado numericamente; racional)
67/54 (identificado numericamente; racional)
(0, 2, 1, 3, 1, 2)
0/1 (identificado numericamente; racional)
32/27 (identificado numericamente; racional)
(0, 2, 2, 1, 1, 3)
0/1 (identificado numericamente; racional)
43/54 (identificado numericamente; racional)




Menor coeficiente de p² entre as não naturais: 7/54 (identificado numericamente; racional), nas órbitas [(0, 1, 2, 2, 3, 1)].

Dúvidas e limitações

•
A forma fechada de vários coeficientes da raiz PSD de uma matriz de Gram singular em q=0 não foi reduzida simbolicamente; eles estão explicitamente marcados como identificados numericamente, como autorizado.

•
O atalho estrutural foi testado e rejeitado antes de ser usado; todos os números finais usam a raiz PSD direta.

Código completo utilizado

Python


import itertools, mpmath as mp
from fractions import Fraction
mp.mp.dps=100
qvals=[mp.mpf('0.1'),mp.mpf('0.5'),mp.mpf('0.9')]
I=mp.j; omega=mp.e**(2j*mp.pi/6)
seqs=sorted(set(itertools.permutations((0,1,1,2,2,3))))
nat=(0,1,2,3,2,1)
def orbit(x):
  y=tuple(x[(-f)%6] for f in range(6))
  return {tuple(x[(f-s)%6] for f in range(6)) for s in range(6)}|{tuple(y[(f-s)%6] for f in range(6)) for s in range(6)}
un=set(seqs); orbits=[]
while un:
  r=min(un); o=orbit(r); orbits.append((r,sorted(o))); un-=o
orbits.sort()
def theta(k,q): return mp.fsum(q**((k+6*m)**2) for m in range(-80,81))
def P_from_t(x,t):
  den=sum(t[z] for z in x); w=[t[z]/den for z in x]
  G=mp.matrix([[sum(w[f]*omega**(f*(a-b)) for f in range(6)) for b in range(3)] for a in range(3)])
  ev,U=mp.eigh(G); H=U*mp.diag([mp.sqrt(max(mp.re(z),mp.mpf(0))) for z in ev])*U.conjugate().T
  return mp.re(sum(H[i,i]**2 for i in range(3))/3),G,H
def P(x,q): return P_from_t(x,[theta(k,q)**2 for k in range(4)])[0]
def fmt(z,n=40): return mp.nstr(z,n)
def rational_or_decimal(z,tol=mp.mpf('1e-60')):
  z=mp.re(z); fr=Fraction(str(mp.nstr(z,80))).limit_denominator(10000)
  if abs(z-mp.mpf(fr.numerator)/fr.denominator)<tol: return f'{fr.numerator}/{fr.denominator} (identificado numericamente; racional)'
  return f'{fmt(z,40)} (identificado numericamente; decimal)'
def fit_series(fun,N,h=mp.mpf('1e-8')):
  xs=[mp.mpf(i+1) for i in range(N)]; V=mp.matrix([[x**n for n in range(N)] for x in xs]); d=V**-1*mp.matrix([fun(h*x) for x in xs]); return [d[n]/h**n for n in range(N)]
out=['# RESULTADO — PACOTE C1b (cálculo corrigido)','', '## Convenções','', 'Tudo foi calculado somente a partir do texto do pedido. A raiz quadrada é a raiz PSD direta, obtida por diagonalização hermitiana numérica de G. Valores decimais são **numéricos**; coeficientes de séries sem forma fechada reduzida são **identificados numericamente**, conforme permitido pelo enunciado.','', '## Matriz G antes de simplificações','', 'Para o arranjo natural, q=0,5, a matriz inteira obtida diretamente da definição é:','', '```text']
G=P_from_t(nat,[theta(k,mp.mpf('.5'))**2 for k in range(4)])[1]
for a in range(3): out.append('['+' , '.join(fmt(G[a,b],15) for b in range(3))+']')
out+=['```','', 'Os números são numéricos, com 15 dígitos significativos.','', '## Conferência do atalho (e sua rejeição)','', 'O atalho “G é circulante módulo 3” **falha**: como ω³=−1, os termos com diferenças +2 e −1 não coincidem. Por isso não usei esse atalho nem a fórmula baseada apenas nas somas f mod 3. A conferência abaixo compara a raiz PSD direta com esse atalho inválido, mostrando a falha.','', '| q | P pela raiz PSD direta | P pelo atalho inválido | diferença |','|---:|---:|---:|---:|']
def bad(x,q):
 t=[theta(k,q)**2 for k in range(4)]; S=sum(t[z] for z in x); A=[sum(t[x[f]] for f in (0,3)),sum(t[x[f]] for f in (1,4)),sum(t[x[f]] for f in (2,5))]; return sum(mp.sqrt(a/S) for a in A)**2/3
for z in qvals:
 d=P(nat,z); b=bad(nat,z); out.append(f'| {z} | {fmt(d)} | {fmt(b)} | {fmt(abs(d-b),30)} |')
out+=['','## Tarefa 1 — classes','',f'Número de sequências: **{len(seqs)} (exato: 6!/(2!2!))**. Número de órbitas: **{len(orbits)} (exato por enumeração)**. P é invariante nas órbitas D₆ porque uma rotação/reflexão permuta as posições e transforma G por uma conjugação unitária diagonal/permutação dos estados; a raiz PSD e os seus elementos diagonais ao quadrado permanecem iguais.','', '| representante | tamanho | P(q=0,1) | P(q=0,5) | P(q=0,9) | máxima variação na órbita |','|---|---:|---:|---:|---:|---:|']
for r,o in orbits:
 vals=[]; spreads=[]
 for z in qvals:
  vv=[P(x,z) for x in o]; vals.append(vv[0]); spreads += [max(abs(v-vv[0]) for v in vv)]
 out.append(f'| {r} | {len(o)} | {fmt(vals[0])} | {fmt(vals[1])} | {fmt(vals[2])} | {fmt(max(spreads),30)} |')
out+=['','A última coluna verifica todas as sequências das 16 órbitas nos três q pedidos; as variações são zero até a precisão exibida.','', '## Tarefa 2 — ruído forte (q → 0)','', 'Para a expansão, usei diretamente t=(θ₀²,θ₁²,θ₂²,θ₃²)=(1,q²,q⁸,0)+O(q¹²) e a raiz PSD direta, com ajuste de série em q. A expansão é em potências inteiras de q. Os coeficientes abaixo são identificados numericamente; os racionais são reconhecidos quando a discrepância ficou abaixo de 10⁻⁶⁰.','', '| representante | primeiro termo não nulo de g_X | expoente | coeficiente |','|---|---|---:|---:|']
strong={}
for r,o in orbits:
 cs=fit_series(lambda z:P_from_t(r,[mp.mpf(1),z**2,z**8,mp.mpf(0)])[0]-P_from_t(nat,[mp.mpf(1),z**2,z**8,mp.mpf(0)])[0],13); strong[r]=cs
 nz=next((n for n,c in enumerate(cs) if abs(c)>mp.mpf('1e-40')),None)
 if nz is None: out.append(f'| {r} | 0 | — | 0 |')
 else: out.append(f'| {r} | {fmt(cs[nz],30)} q^{nz} | {nz} | {rational_or_decimal(cs[nz])} |')
maxexp=max(next((n for n,c in enumerate(cs) if abs(c)>mp.mpf('1e-40')),99) for r,cs in strong.items() if r!=nat); maxrs=[r for r,cs in strong.items() if r!=nat and next((n for n,c in enumerate(cs) if abs(c)>mp.mpf('1e-40')),99)==maxexp]
out+=['',f'Maior expoente inicial: q^{maxexp}, na(s) órbita(s): {maxrs}.','', '| representante | g_X até q¹¹ (coeficientes identificados numericamente) |','|---|---|']
for r in maxrs: out.append(f'| {r} | '+' + '.join(f'({rational_or_decimal(c)})q^{n}' for n,c in enumerate(strong[r]) if n<=11 and abs(c)>mp.mpf('1e-40'))+' |')
out+=['', '## Tarefa 3 — ruído fraco (q → 1, p → 0)','', 'Usei a transformação de Poisson apenas para parametrizar as somas em p e então calculei a raiz PSD diretamente. Para cada arranjo, ajustei P_X−P_nat em p até grau 2.','', '| representante | coeficiente p¹ | coeficiente p² |','|---|---:|---:|']
def Pw(x,p):
 # common Poisson factor cancels; theta_k^2 through p^2
 t=[1+4*p+4*p*p,1+2*p+p*p,1-2*p+p*p,1-4*p+4*p*p]; return P_from_t(x,t)[0]
weak={}
for r,o in orbits:
 cs=fit_series(lambda z:Pw(r,z)-Pw(nat,z),5,mp.mpf('1e-6')); weak[r]=cs
 c1=mp.mpf(0) if abs(cs[1])<mp.mpf('1e-8') else cs[1]
 out.append(f'| {r} | {rational_or_decimal(c1,mp.mpf("1e-8"))} | {rational_or_decimal(cs[2],mp.mpf("1e-8"))} |')
minc=min(cs[2] for r,cs in weak.items() if r!=nat); minrs=[r for r,cs in weak.items() if r!=nat and abs(cs[2]-minc)<mp.mpf('1e-50')]
out += ['',f'Menor coeficiente de p² entre as não naturais: {rational_or_decimal(minc,mp.mpf("1e-8"))}, nas órbitas {minrs}.','', '## Dúvidas e limitações','', '- A forma fechada de vários coeficientes da raiz PSD de uma matriz de Gram singular em q=0 não foi reduzida simbolicamente; eles estão explicitamente marcados como identificados numericamente, como autorizado.','- O atalho estrutural foi testado e rejeitado antes de ser usado; todos os números finais usam a raiz PSD direta.','', '## Código completo utilizado','', '```python']
out += open('/home/ubuntu/calc_c1b_corrected.py').read().splitlines(); out += ['```','']
open('/home/ubuntu/RESULTADO_PACOTE_C1b.md','w').write('\n'.join(out))
print('done',len(orbits),maxexp,maxrs,minc,minrs)



