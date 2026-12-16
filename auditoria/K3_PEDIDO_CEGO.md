# Pedido de cálculo exato (série de potências)

Preciso de um cálculo **exato** de coeficientes de uma série de potências. Use Python com
SymPy (ou outra ferramenta de álgebra exata) e mostre o código completo.

## Definições

- N = 6, ω = e^(2πi/6). Índices f ∈ {0,…,5}; a, b ∈ {0,1,2}.
- Para q ∈ (0,1) e k = 0, 1, 2, 3:
  θ_k(q) = Σ_{m ∈ Z} q^((k+6m)²).
- Um "arranjo" é uma sequência de rótulos ℓ = (ℓ(0), …, ℓ(5)), com ℓ(f) ∈ {0,1,2,3}.
  Pesos: w_f = θ_{ℓ(f)}² / Σ_{r=0..5} θ_{ℓ(r)}².
- Matriz 3×3 (complexa, hermitiana): G[a][b] = Σ_f w_f · ω^(f(a−b)).
- P(q) = (1/3) · Σ_{i=0..2} ((√G)_ii)², onde √G é a **raiz quadrada positiva semidefinida** de G.
- Dois arranjos: X = (0,1,2,2,3,1) e N = (0,1,2,3,2,1).
- g(q) = P_X(q) − P_N(q).

## Tarefa

Calcular os coeficientes **exatos** c₀, c₁, …, c₁₁ da expansão g(q) = Σ c_n qⁿ em torno de
q = 0 (q > 0). "Exato" quer dizer frações, ou números algébricos em forma fechada (por exemplo
a + b√3 com a, b frações). Decimais não servem como resposta.

## Método obrigatório

1. Use x = q². Confira se os pesos e G dependem só de x.
2. Calcule o maior autovalor λ₁(x) como série exata em x e confira se ele é simples em x = 0.
3. Para os outros dois autovalores (que vão a zero quando x → 0), faça uma **redução efetiva**
   antes de calcular projetores (por exemplo: matriz efetiva 2×2 no complemento do autovetor
   do maior autovalor, dividida por x). Não divida diretamente por diferenças de autovalores
   que se anulam em x = 0.
4. Confira explicitamente se os dois autovalores dessa matriz efetiva, em x = 0, são distintos.
   **Se não forem, pare e responda INCONCLUSIVO**, explicando.
5. Raízes com ramo explícito: √λ₁ é a raiz positiva; para os pequenos,
   √λ_j = q·√(λ_j/x), usando a raiz positiva de λ_j(x)/x em x = 0.
6. Calcule os projetores espectrais Π_k em série exata e use
   P = (1/3) Σ_i (Σ_k √λ_k · (Π_k)_ii)².
7. **Truncamento:** diga até que potência de x cada objeto (θ, pesos, G, autovalores,
   projetores) foi calculado e por que isso basta para chegar a q¹¹. Depois **repita com uma
   ordem a mais** e mostre que c₀…c₁₁ não mudam.
8. **Autoverificação numérica:** em q = 0,05 e q = 0,1, compare Σ_{n=0..11} c_n qⁿ com g(q)
   calculado direto pelas definições (autovalores e autovetores numéricos, com pelo menos 50
   dígitos, por exemplo mpmath). Informe as duas diferenças.
9. **Atalhos:** qualquer simplificação (simetria, estrutura especial de G etc.) deve ser
   conferida numericamente contra a definição de G, num q concreto, **antes** de ser usada.

## Regras

- Não procure estes valores em nenhuma fonte; calcule.
- Não arredonde nem "ajuste" resultados.
- Se não conseguir terminar, responda INCONCLUSIVO e diga onde parou. Isso é aceitável.
- Inclua na resposta as tentativas que falharam.

## Formato final da resposta (no fim, exatamente assim)

```
RESULTADO: COMPLETO   (ou: INCONCLUSIVO)
c0 = ...
c1 = ...
...
c11 = ...
autoverificacao q=0,05: diferenca = ...
autoverificacao q=0,1:  diferenca = ...
ordem de truncamento usada: ...   repetida com: ...   (coeficientes iguais: sim/nao)
autovalores da matriz efetiva em x=0 (arranjo X): ...   (arranjo N): ...
```
