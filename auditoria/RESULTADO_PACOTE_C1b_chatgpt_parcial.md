RESULTADO_PACOTE_C1b.md
Status: cálculo parcial — não é uma entrega completa das Tarefas 1–3.

Não vou apresentar coeficientes assintóticos ou verificações numéricas que não consegui validar. A matriz inicial, a classificação das órbitas e a prova de invariância abaixo foram obtidas diretamente das definições. As partes quantitativas exigidas nas Tarefas 1(c), 2 e 3 permanecem pendentes.

Matriz inicial obrigatória: arranjo natural em \(q=0{,}5\)
Usei a soma definida para \(\theta_k\), formei os seis pesos normalizados e avaliei cada entrada de \(G\) diretamente por
\[
G_{ab}=\sum_{f=0}^5 w_f e^{2\pi i f(a-b)/6}.
\]
Aritmética de 80 dígitos; abaixo, 15 casas decimais:
\[
G(0{,}5)=
\begin{pmatrix}
1.000000000000000 & 0.826403018553660 & 0.494821208701384\\
0.826403018553660 & 1.000000000000000 & 0.826403018553660\\
0.494821208701384 & 0.826403018553660 & 1.000000000000000
\end{pmatrix}.
\]
As partes imaginárias calculadas foram inferiores a \(10^{-75}\) em módulo. Os números desta matriz são identificados numericamente, não expressões exatas.
Teste do atalho estrutural — rejeitado
Uma tentativa de tratar \(G\) como uma matriz circulante de ordem 3 e obter seus autovalores por uma DFT de ordem 3 não é válida: os fatores da definição são \(\omega^f\), com \(\omega=e^{2\pi i/6}\), e não as raízes cúbicas da unidade. A matriz calculada acima, por exemplo, é Toeplitz real simétrica, mas não circulante de ordem 3.

Para documentar a falha, comparei a probabilidade obtida pela raiz matricial positiva semidefinida calculada diretamente com a expressão que resultaria daquela hipótese circulante, \(\frac13(\sum_{r=0}^2\sqrt{w_r+w_{r+3}})^2\):
\(q\)	\(P\), raiz matricial direta	expressão do atalho inválido
0,1	0.4234928177305728381867608479780846	0.4705883044982521992504373863919661
0,5	0.6991474755982349044658039864262977	0.8911771984040495248812326264949053
0,9	0.9927744423489977308019530246383703	0.9999849504462171123909365301297950


Portanto, o atalho falha nos três pontos e não foi usado para inferir os resultados assintóticos.
Tarefa 1 — classes de arranjos
(a) Número de sequências
O número de sequências distintas do multiconjunto \(\{0,1,1,2,2,3\}\) é
\[
\frac{6!}{2!\,2!}=180.
\]
Valor simbólico/exato.
(b) Órbitas de \(D_6\)
A enumeração exaustiva das 180 permutações e o fechamento sob as 12 transformações \(f\mapsto f+s\) e \(f\mapsto -f+s\) dão 16 órbitas:
#	Representante lexicograficamente mínimo	Tamanho
1	(0,1,1,2,2,3)	12
2	(0,1,1,2,3,2)	12
3	(0,1,1,3,2,2)	12
4	(0,1,2,1,2,3)	12
5	(0,1,2,1,3,2)	12
6	(0,1,2,2,1,3)	12
7	(0,1,2,2,3,1)	12
8	(0,1,2,3,1,2)	12
9	(0,1,2,3,2,1)	6
10	(0,1,3,1,2,2)	12
11	(0,1,3,2,1,2)	12
12	(0,2,1,1,2,3)	12
13	(0,2,1,1,3,2)	12
14	(0,2,1,2,1,3)	12
15	(0,2,1,3,1,2)	6
16	(0,2,2,1,1,3)	12


A soma dos tamanhos é \(14\cdot12+2\cdot6=180\). A órbita natural é a #9.
(c) Invariância em cada órbita
A invariância é exata, não apenas numérica.
- Para uma rotação \(f\mapsto f+s\), os estados transformam-se por \(|\psi_a\rangle\mapsto \omega^{sa}|\psi_a\rangle\). Isso equivale a uma conjugação diagonal unitária da matriz de Gram.
- Para uma reflexão \(f\mapsto -f+s\), há, além de fases diagonais, conjugação complexa (equivalentemente, conjugação antiunitária dos estados). A raiz positiva semidefinida transforma-se da mesma maneira; os módulos quadrados de seus elementos diagonais, e portanto \(P\), permanecem iguais.
Assim, \(P\) é constante em cada órbita. A conferência numérica de 30 dígitos para todas as 180 sequências em \(q=0{,}1,0{,}5,0{,}9\) não foi concluída e não é alegada aqui.
Tarefa 2 — ruído forte
Pendente. Não apresento expoentes nem coeficientes como resultados validados. Em particular, a expressão baseada em uma suposta estrutura circulante foi testada e falhou; seus coeficientes não podem ser usados.
Tarefa 3 — ruído fraco
Pendente. Não apresento coeficientes de \(p\) sem uma expansão da raiz matricial positiva semidefinida diretamente derivada da matriz \(G\).
Dúvidas e limitações
1. Não há ambiguidade nas definições de \(\theta_k\), dos pesos, dos estados ou de \(G\).
2. A matriz \(G\) não deve ser confundida com uma matriz circulante \(3\times3\): a frequência é uma sexta raiz da unidade e os índices dos estados percorrem apenas \(0,1,2\).
3. A prova de invariância dihedral é exata e independe de qualquer expansão.
4. Este arquivo é deliberadamente parcial. Não satisfaz as exigências de coeficientes exatos e aproximações de 40 dígitos das Tarefas 2 e 3, nem a varredura numérica exaustiva pedida em 1(c).
Código utilizado
O código abaixo reproduz a enumeração de órbitas, a matriz \(G\) em \(q=0{,}5\), a raiz matricial direta para a tabela de diagnóstico e a comparação com o atalho rejeitado. Usa mpmath e bibliotecas padrão; não usa python-flint.
import itertools
import mpmath as mp

mp.mp.dps = 80
NAT = (0, 1, 2, 3, 2, 1)
ALL = sorted(set(itertools.permutations((0, 1, 1, 2, 2, 3))))

def orbit_transforms(x):
    ans = set()
    for s in range(6):
        ans.add(tuple(x[(f-s) % 6] for f in range(6)))
        ans.add(tuple(x[(s-f) % 6] for f in range(6)))
    return ans

unseen = set(ALL)
orbits = []
while unseen:
    rep = min(unseen)
    orb = orbit_transforms(rep)
    orbits.append((rep, sorted(orb)))
    unseen -= orb

def theta(k, q):
    return mp.nsum(lambda m: q ** ((k + 6*m)**2), [-mp.inf, mp.inf])

def gram(q, arrangement):
    th = [theta(k, q) for k in range(4)]
    raw = [th[arrangement[f]]**2 for f in range(6)]
    den = sum(raw)
    w = [z/den for z in raw]
    omega = mp.e ** (2j*mp.pi/6)
    G = mp.matrix(3, 3)
    for a in range(3):
        for b in range(3):
            G[a, b] = sum(w[f] * omega**(f*(a-b))
                          for f in range(6))
    return G, w

def p_direct(q, arrangement):
    G, _ = gram(q, arrangement)
    root = mp.sqrtm(G)
    return sum(root[i, i]**2 for i in range(3)) / 3

def p_wrong_circulant_shortcut(q, arrangement):
    _, w = gram(q, arrangement)
    S = [w[r] + w[r+3] for r in range(3)]
    return (sum(mp.sqrt(z) for z in S)**2) / 3

if __name__ == "__main__":
    print("sequencias:", len(ALL))
    print("orbitas:", len(orbits))
    for rep, orb in orbits:
        print(rep, len(orb))

    G, _ = gram(mp.mpf("0.5"), NAT)
    print("G(q=0.5), 15 casas:")
    for i in range(3):
        print([mp.nstr(G[i, j], 15) for j in range(3)])

    print("comparacao direta / atalho rejeitado:")
    for qs in ("0.1", "0.5", "0.9"):
        qv = mp.mpf(qs)
        direct = p_direct(qv, NAT)
        wrong = p_wrong_circulant_shortcut(qv, NAT)
        print(qs, mp.nstr(direct, 40), mp.nstr(wrong, 40))