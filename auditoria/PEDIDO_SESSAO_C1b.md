# Pedido de cálculo independente (Pacote C1b)

Projeto PONTE_FOURIER — autor: Jayme Rodini Filho (ORCID 0009-0001-6018-1507).

Você vai fazer cálculos **do zero**, a partir só das definições abaixo. Não há
resultado esperado anexado de propósito: queremos o seu cálculo, não uma confirmação.

## Regras

- Use só este texto. Não procure o projeto, repositório ou artigos sobre ele.
- Ferramenta: sympy, mpmath ou código seu. **Não use python-flint.**
- Para cada número, diga como foi obtido: **simbólico/exato** ou **identificado
  numericamente** (ex.: ajuste de um valor decimal a uma fração ou raiz). Os dois
  servem, mas precisam vir marcados.
- Se algo não fechar, ou se você achar que uma definição está ambígua, **diga isso**
  em vez de escolher uma interpretação em silêncio.
- **Antes de qualquer simplificação**, calcule G numericamente **pela definição**
  no arranjo natural em q = 0,5 e mostre a matriz inteira (9 entradas, 15 dígitos).
- Se usar **qualquer** identidade ou atalho para simplificar o cálculo (por exemplo,
  dizer que G tem alguma estrutura especial), confira-o contra a definição em
  q = 0,1, 0,5 e 0,9 e mostre a conferência. Se a conferência falhar, **não use** o
  atalho: calcule √G diretamente.
- Entregue **um único arquivo** `RESULTADO_PACOTE_C1b.md` com as tabelas pedidas e,
  no fim, o código completo que você usou.

## Definições (modelo)

- Relógio: N = 6 posições, f ∈ Z₆. ω = e^(2πi/6).
- Segredo: a ∈ {0, 1, 2}, equiprováveis.
- Parâmetro de ruído σ > 0. Variável q = exp(−πσ²/36) ∈ (0, 1).
- θ_k(q) = Σ_{m∈Z} q^((k+6m)²), para k = 0, 1, 2, 3.
- Rótulos: cada posição f recebe um rótulo ℓ(f) ∈ {0, 1, 1, 2, 2, 3} — ou seja, o
  rótulo 0 uma vez, 1 duas vezes, 2 duas vezes, 3 uma vez. Um "arranjo" é uma
  sequência ℓ = (ℓ(0), …, ℓ(5)) com esse multiconjunto.
- Arranjo natural: ℓ = (0, 1, 2, 3, 2, 1).
- Pesos: w_f = θ_{ℓ(f)}² / Σ_{r=0..5} θ_{ℓ(r)}².
- Estados: |ψ_a⟩ = Σ_f √w_f · ω^(f·a) |f⟩.
- Matriz de Gram 3×3: G[a][b] = ⟨ψ_b|ψ_a⟩ = Σ_f w_f · ω^(f(a−b)), a, b ∈ {0, 1, 2}.
- Probabilidade de acerto (PGM, 1 cópia):
  P(q) = (1/3) Σ_{i=0..2} ((√G)_ii)², com √G a raiz quadrada positiva semidefinida.
- Diferença: g_X(q) = P_X(q) − P_nat(q).
- Variável do ruído fraco: p = exp(−π/σ²).

## Tarefas

**Tarefa 1 — Classes.**
(a) Conte as sequências distintas ℓ.
(b) Agrupe-as em órbitas do grupo diedral D₆ (f ↦ f + s e f ↦ −f + s, s ∈ Z₆).
Para cada órbita: representante = menor sequência em ordem lexicográfica; tamanho.
(c) Diga se P é invariante em cada órbita: dê o argumento e confira numericamente
(30 dígitos) para todas as sequências em q = 0,1, 0,5 e 0,9.

**Tarefa 2 — Ruído forte (q → 0).**
Para cada órbita X diferente da natural: o primeiro termo não nulo da expansão de
g_X perto de q = 0 — expoente e coeficiente **exato** (forma fechada). Diga que tipo
de expansão é (potências inteiras de q ou outra) e por quê.
Para a(s) órbita(s) cujo primeiro termo não nulo tem o **maior** expoente: dê os
coeficientes exatos da expansão até q¹¹.

**Tarefa 3 — Ruído fraco (q → 1).**
Escreva g_X como expansão em p perto de p = 0. Para **todas** as 16 órbitas (incluindo
a natural), dê o coeficiente exato de p² (e de p¹, se não for zero). Diga qual é o
menor coeficiente de p² entre as órbitas diferentes da natural, e em quais órbitas
ele ocorre.

## Formato da entrega

Primeiro a matriz G pedida nas regras e as conferências de atalhos (se houver). Depois, uma tabela por tarefa, com o representante da órbita em cada linha, o valor exato e
o valor com 40 dígitos. Depois, uma seção "Dúvidas e limitações". Depois, o código.
