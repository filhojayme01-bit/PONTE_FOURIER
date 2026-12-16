Sessão B3: Manus, 04/12/2026. Sessão extra (o protocolo previa até 2). Memória desligada (conferido pelo autor). Montado pelo Claude a partir do texto colado pelo autor na conversa, sem alteração. A parte 1 veio com a formatação matemática quebrada pela cópia; foi mantida como veio.

--- PARTE 1: RESPOSTA DA SESSAO (texto copiado) ---
O cálculo foi concluído exatamente com SymPy. Os scripts reproduzíveis estão disponíveis em:
Código da expansão exata
Código da autoverificação numérica
Estrutura em 
x
=
q
2
x=q 
2
 
Embora 
θ
1
θ 
1
​
  e 
θ
3
θ 
3
​
  contenham potências ímpares de 
q
q, os quadrados 
θ
k
2
θ 
k
2
​
 , os pesos e, portanto, 
G
G, dependem somente de 
x
=
q
2
x=q 
2
 . Por exemplo,
θ
0
2
=
1
+
4
x
18
+
4
x
36
+
⋯
 
,
θ 
0
2
​
 =1+4x 
18
 +4x 
36
 +⋯,
θ
1
2
=
x
+
2
x
13
+
x
25
+
⋯
 
,
θ 
1
2
​
 =x+2x 
13
 +x 
25
 +⋯,
θ
2
2
=
x
4
+
2
x
10
+
x
16
+
⋯
 
,
θ 
2
2
​
 =x 
4
 +2x 
10
 +x 
16
 +⋯,
θ
3
2
=
4
x
9
+
⋯
 
.
θ 
3
2
​
 =4x 
9
 +⋯.
Em 
x
=
0
x=0,
G
(
0
)
=
(
1
1
1
1
1
1
1
1
1
)
,
G(0)= 
​
  
1
1
1
​
  
1
1
1
​
  
1
1
1
​
  
​
 ,
cujos autovalores são 
3
,
0
,
0
3,0,0. Logo, o maior autovalor é simples.
A parte de primeira ordem é, para os dois arranjos,
G
1
=
(
0
−
1
−
3
−
1
0
−
1
−
3
−
1
0
)
.
G 
1
​
 = 
​
  
0
−1
−3
​
  
−1
0
−1
​
  
−3
−1
0
​
  
​
 .
Usando a base ortonormal
u
1
=
(
1
,
−
1
,
0
)
2
,
u
2
=
(
1
,
1
,
−
2
)
6
u 
1
​
 = 
2
​
 
(1,−1,0)
​
 ,u 
2
​
 = 
6
​
 
(1,1,−2)
​
 
do complemento de 
(
1
,
1
,
1
)
(1,1,1), a matriz efetiva é
H
e
f
=
(
1
2
3
3
2
3
3
7
3
)
.
H 
ef
​
 = 
​
  
1
3
2 
3
​
 
​
 
​
  
3
2 
3
​
 
​
 
3
7
​
 
​
  
​
 .
Seu polinômio característico é
−
(
b
−
3
)
(
3
b
−
1
)
,
−(b−3)(3b−1),
portanto os autovalores efetivos em 
x
=
0
x=0 são distintos:
1
3
,
3.
3
1
​
 ,3.
Assim, a redução efetiva exigida é não degenerada.
As séries dos autovalores foram calculadas antes da construção dos projetores. Por exemplo, para o arranjo 
X
X,
λ
1
(
X
)
=
3
−
10
3
x
+
188
27
x
2
−
3440
243
x
3
+
49855
2187
x
4
−
779234
19683
x
5
+
3903136
59049
x
6
+
⋯
 
,
λ 
1
(X)
​
 =
​
  
3− 
3
10
​
 x+ 
27
188
​
 x 
2
 − 
243
3440
​
 x 
3
 + 
2187
49855
​
 x 
4
 
− 
19683
779234
​
 x 
5
 + 
59049
3903136
​
 x 
6
 +⋯,
​
 
e os dois autovalores pequenos são
λ
1
/
3
(
X
)
=
1
3
x
−
26
27
x
2
+
524
243
x
3
−
1295
4374
x
4
+
11597
19683
x
5
−
5902
59049
x
6
+
⋯
 
,
λ 
1/3
(X)
​
 =
​
  
3
1
​
 x− 
27
26
​
 x 
2
 + 
243
524
​
 x 
3
 − 
4374
1295
​
 x 
4
 
+ 
19683
11597
​
 x 
5
 − 
59049
5902
​
 x 
6
 +⋯,
​
 
λ
3
(
X
)
=
3
x
−
6
x
2
+
12
x
3
−
45
2
x
4
+
39
x
5
−
66
x
6
+
⋯
 
.
λ 
3
(X)
​
 =3x−6x 
2
 +12x 
3
 − 
2
45
​
 x 
4
 +39x 
5
 −66x 
6
 +⋯.
Para 
N
N,
λ
1
(
N
)
=
3
−
10
3
x
+
188
27
x
2
−
3440
243
x
3
+
49126
2187
x
4
−
754448
19683
x
5
+
3722344
59049
x
6
+
⋯
 
,
λ 
1
(N)
​
 =
​
  
3− 
3
10
​
 x+ 
27
188
​
 x 
2
 − 
243
3440
​
 x 
3
 + 
2187
49126
​
 x 
4
 
− 
19683
754448
​
 x 
5
 + 
59049
3722344
​
 x 
6
 +⋯,
​
 
λ
1
/
3
(
N
)
=
1
3
x
−
26
27
x
2
+
524
243
x
3
−
3199
2187
x
4
+
45860
19683
x
5
−
179404
59049
x
6
+
⋯
 
,
λ 
1/3
(N)
​
 =
​
  
3
1
​
 x− 
27
26
​
 x 
2
 + 
243
524
​
 x 
3
 − 
2187
3199
​
 x 
4
 
+ 
19683
45860
​
 x 
5
 − 
59049
179404
​
 x 
6
 +⋯,
​
 
λ
3
(
N
)
=
3
x
−
6
x
2
+
12
x
3
−
21
x
4
+
36
x
5
−
60
x
6
+
⋯
 
.
λ 
3
(N)
​
 =3x−6x 
2
 +12x 
3
 −21x 
4
 +36x 
5
 −60x 
6
 +⋯.
Foram usadas as raízes
λ
1
(
x
)
λ 
1
​
 (x)
​
 
para o ramo grande e
λ
j
(
x
)
=
q
λ
j
(
x
)
/
x
λ 
j
​
 (x)
​
 =q 
λ 
j
​
 (x)/x
​
 
para os dois ramos pequenos, sempre escolhendo a raiz positiva no ponto 
x
=
0
x=0.
Os projetores espectrais foram calculados pela fórmula
Π
k
=
∏
j
≠
k
G
−
λ
j
I
λ
k
−
λ
j
,
Π 
k
​
 = 
j

=k
∏
​
  
λ 
k
​
 −λ 
j
​
 
G−λ 
j
​
 I
​
 ,
após a redução efetiva. Como os termos pequenos aparecem multiplicados por 
q
q, projetores até 
x
5
x 
5
  são suficientes para obter os termos até 
q
11
q 
11
 . No cálculo principal, 
θ
k
2
θ 
k
2
​
 , os pesos e 
G
G foram calculados até 
x
6
x 
6
 ; os autovalores foram calculados até 
x
6
x 
6
  ou 
x
7
x 
7
 , conforme o ramo; e os projetores até 
x
5
x 
5
 . O procedimento foi repetido com uma ordem adicional, isto é, até 
x
7
x 
7
  para 
θ
k
2
θ 
k
2
​
 , pesos e 
G
G. Todos os coeficientes até 
q
11
q 
11
  permaneceram iguais.
A expansão começa em 
q
7
q 
7
 :
g
(
q
)
=
2
9
q
7
+
4
27
q
8
+
14
27
q
9
−
88
243
q
10
−
746
729
q
11
+
O
(
q
12
)
.
g(q)= 
9
2
​
 q 
7
 + 
27
4
​
 q 
8
 + 
27
14
​
 q 
9
 − 
243
88
​
 q 
10
 − 
729
746
​
 q 
11
 +O(q 
12
 ).
As tentativas que falharam foram apenas operacionais: a instalação global do SymPy não tinha permissão de escrita, corrigida com um ambiente virtual; houve inicialmente um conflito de nome com o módulo padrão inspect; e mp.eigsy não aceita diretamente matrizes complexas, sendo substituído por mp.eig na autoverificação.
A diferença numérica abaixo é definida como
(
∑
n
=
0
11
c
n
q
n
)
−
g
d
i
r
e
t
o
(
q
)
.
( 
n=0
∑
11
​
 c 
n
​
 q 
n
 )−g 
direto
​
 (q).
--- PARTE 2: BLOCO FINAL ---
RESULTADO: COMPLETO
c0 = 0
c1 = 0
c2 = 0
c3 = 0
c4 = 0
c5 = 0
c6 = 0
c7 = 2/9
c8 = 4/27
c9 = 14/27
c10 = -88/243
c11 = -746/729
autoverificacao q=0,05: diferenca = -2.3362287897344052065240416670511189516045264585685860996477368682037119e-16
autoverificacao q=0,1:  diferenca = -9.0040507500446628250985766851985336382129839847700500809436923370293e-13
ordem de truncamento usada: x^6   repetida com: x^7   (coeficientes iguais: sim)
autovalores da matriz efetiva em x=0 (arranjo X): 1/3, 3   (arranjo N): 1/3, 3

--- PARTE 3: CODIGO EXATO (como entregue) ---
```python
import sympy as s
from mpmath import mp
x,q,lam=s.symbols('x q lam')
I=s.I; rt3=s.sqrt(3); omega=s.Rational(1,2)+I*rt3/2
ARRS={'X':(0,1,2,2,3,1),'N':(0,1,2,3,2,1)}
ORD=7

def trunc(z,n=ORD):
    return s.series(s.expand(z),x,0,n).removeO().expand()

def theta2(k):
    # enough terms: theta_k^2, then only even q powers -> x^j
    th=sum(q**((k+6*m)**2) for m in range(-3,4) if (k+6*m)**2 <= 2*ORD)
    return s.expand(th**2).subs(q**2,x).subs(q,s.sqrt(x)) # all exponents even here

def makeG(arr):
    A=[theta2(k) for k in range(4)]
    den=sum(A[arr[f]] for f in range(6))
    ws=[trunc(A[arr[f]]/den) for f in range(6)]
    # use exact powers table
    G=s.zeros(3)
    for a in range(3):
      for b in range(3):
        z=sum(ws[f]*omega**(f*(a-b)) for f in range(6))
        G[a,b]=trunc(s.simplify(s.expand_complex(z)))
    return G,A,ws

def coeffpoly(G):
    cp=s.Poly(s.det(lam*s.eye(3)-G),lam)
    return [s.simplify(c) for c in cp.all_coeffs()]

def root_series(G, base, n=6):
    cs=s.symbols('c0:'+str(n+1))
    L=base+sum(cs[i]*x**(i+1) for i in range(n)) if base!=0 else sum(cs[i]*x**(i+1) for i in range(n+1))
    p=s.det(lam*s.eye(3)-G).subs(lam,L)
    p=s.series(p,x,0,n+4).removeO().expand()
    sol={}
    start=0
    # solve sequential coefficient, choose given c0 externally for small
    for power in range(1,n+4):
      expr=s.expand(p.subs(sol)).coeff(x,power)
      unknown=[c for c in cs if c in expr.free_symbols]
      if unknown:
        v=unknown[-1]
        rr=s.solve(expr,v)
        if rr: sol[v]=s.simplify(rr[0])
    return s.expand(L.subs(sol)),sol

def small_roots(G,n=6):
    # b=lambda/x. get b0 from coefficient x^2 characteristic
    b=s.symbols('b')
    p=s.det(lam*s.eye(3)-G).subs(lam,x*b)
    p=s.series(p,x,0,4).removeO().expand()
    eq=s.factor(p.coeff(x,2))
    roots=s.solve(eq,b)
    out=[]
    for r in roots:
      cs=s.symbols('d0:'+str(n))
      B=r+sum(cs[i]*x**(i+1) for i in range(n))
      pp=s.series(s.det(lam*s.eye(3)-G).subs(lam,x*B),x,0,n+4).removeO().expand()
      sol={}
      # coefficient x2 determines d0 but r already; next coefficients determine sequentially
      for power in range(3,n+3):
        ex=s.expand(pp.subs(sol)).coeff(x,power)
        unk=[z for z in cs if z in ex.free_symbols]
        if unk:
          rr=s.solve(ex,unk[0])
          if rr: sol[unk[0]]=s.simplify(rr[0])
      out.append(s.expand(x*B.subs(sol)))
    return out,roots,eq

def projectors(G, roots):
    Ps=[]
    for k,L in enumerate(roots):
      P=s.eye(3)
      for j,M in enumerate(roots):
        if j!=k: P=P*(G-M*s.eye(3))/(L-M)
      Ps.append(P.applyfunc(lambda z: trunc(s.simplify(z),6)))
    return Ps

def calc(name,ordx=7):
    global ORD
    ORD=ordx
    G,A,ws=makeG(ARRS[name])
    L,sol=root_series(G,3,n=6)
    ss,roots,eq=small_roots(G,n=6)
    eig=[L]+ss
    Ps=projectors(G,eig)
    # sqrt branches in q; use series in x
    sq=[trunc(s.sqrt(L),6)]
    for z in ss:
      sq.append(trunc(s.sqrt(z/x),6)) # coefficient, q multiplies
    # diagonal S = sqrtL Pi0 + q sqrtb Pi
    D=[]
    for i in range(3):
      z=sq[0]*Ps[0][i,i] + q*sum(sq[k]*Ps[k][i,i] for k in (1,2))
      D.append(s.series(z,q,0,12).removeO())
    P=s.expand(sum(z*z for z in D)/3)
    P=s.series(P,q,0,12).removeO().expand()
    return G,A,ws,eig,Ps,roots,eq,s.factor(P)

if __name__=='__main__':
  results={}
  for n in ('X','N'):
    results[n]=calc(n,7)
    G,A,w,eig,Ps,roots,eq,P=results[n]
    print('\n',n,'G1=',G.applyfunc(lambda z:s.expand(z).coeff(x,1)))
    print('effective eq=',eq,'roots=',roots)
    print('eig=',[s.collect(z,x) for z in eig])
    print('P=',P)
  g=s.expand(results['X'][-1]-results['N'][-1])
  print('G=',g)
  print('COEFFS')
  for n in range(12): print(n,s.simplify(g.coeff(q,n)))
# end
```

--- PARTE 4: CODIGO DA AUTOVERIFICACAO (como entregue) ---
```python
import mpmath as mp
mp.mp.dps=80
N=6
omega=mp.e**(2j*mp.pi/N)
A=(0,1,2,2,3,1); B=(0,1,2,3,2,1)
cs=[mp.mpf(0),mp.mpf(0),mp.mpf(0),mp.mpf(0),mp.mpf(0),mp.mpf(0),mp.mpf(0),mp.mpf(2)/9,mp.mpf(4)/27,mp.mpf(14)/27,-mp.mpf(88)/243,-mp.mpf(746)/729]
def theta(q,k): return mp.nsum(lambda m:q**((k+6*m)**2),[-mp.inf,mp.inf])
def direct(q,arr):
    t=[theta(q,k)**2 for k in range(4)]
    den=sum(t[arr[f]] for f in range(6)); ww=[t[arr[f]]/den for f in range(6)]
    G=mp.matrix(3)
    for a in range(3):
      for b in range(3): G[a,b]=sum(ww[f]*omega**(f*(a-b)) for f in range(6))
    ev,V=mp.eig(G); ev=[mp.re(ev[k]) for k in range(3)]
    R=V*mp.diag([mp.sqrt(ev[k]) for k in range(3)])*V.conjugate().T
    return sum(R[i,i]**2 for i in range(3))/3
def poly(q): return sum(cs[n]*q**n for n in range(12))
for z in ('0.05','0.1'):
    q=mp.mpf(z); gd=direct(q,A)-direct(q,B); gp=poly(q)
    print(z)
    print('g direct =',mp.nstr(gd,70))
    print('g series =',mp.nstr(gp,70))
    print('difference =',mp.nstr(gp-gd,70))

```
