# PROTOCOLO D1 — A diagonal de √G é constante no arranjo natural? (pré-registro)

Autor: Jayme Rodini Filho (ORCID 0009-0001-6018-1507)
Data do pré-registro: 16/12/2026 (revisão 1, antes do commit: correções de redação
na seção 1 e da regra de decisão na seção 7)
Projeto: PONTE_FOURIER
Pasta: `experimentos/D1_diagonal_sqrtG/`

> Este protocolo é registrado no Git **antes** de o script existir e antes de qualquer
> cálculo dos valores da diagonal. Nenhum arquivo congelado do Lema 1 é alterado. O D1 **não**
> faz parte da prova do Lema 1.

---

## 1. Motivação

- Para estados puros linearmente independentes e equiprováveis, a PGM comum é a medição
  ótima **se e somente se** os elementos da diagonal de √G são todos iguais (Sasaki, Kato,
  Izutsu e Hirota, Phys. Rev. A 58, 146 (1998); citado por Mochon, Phys. Rev. A 73, 032328
  (2006)).
- A probabilidade de acerto da PGM, objeto do Lema 1, é P = (1/3) Σᵢ (√G)ᵢᵢ². A mesma diagonal
  decide, portanto, se a PGM é ótima.
- O revisor humano do item 1 observou que a PGM não é automaticamente a medição ótima neste
  problema (MAPA, seção 8). O T6/T6b indicou numericamente uma margem ótima diferente da margem
  da PGM. O D1 testa essa observação diretamente, pelo critério de Sasaki et al.

## 2. Definições (iguais às do MAPA_DA_PROVA_L1.md, seção 1)

- N = 6, ω = e^(2πi/6), segredos a ∈ {0, 1, 2}, equiprováveis.
- q = exp(−πσ²/36) ∈ (0, 1); θ_k(q) = Σ_{m∈Z} q^((k+6m)²), k = 0, 1, 2, 3.
- Arranjo **natural**: ℓ = (0, 1, 2, 3, 2, 1).
- w_f = θ_{ℓ(f)}² / Σ_r θ_{ℓ(r)}².
- G = V·diag(w)·V*, com V[a][f] = ω^(f a); isto é, G[a][b] = Σ_f w_f ω^(f(a−b)).
- √G = raiz quadrada positiva semidefinida. dᵢ = (√G)ᵢᵢ, i = 0, 1, 2.

Observação: o critério de Sasaki et al. usa a Gram com as prioris (G/3). Como √(G/3) = √G/√3,
"diagonal constante" é a mesma condição nas duas escalas.

## 3. Pergunta e hipótese (fixadas agora)

- **Pergunta:** no arranjo natural, a diagonal (d₀, d₁, d₂) é constante?
- **Hipótese H-D1:** **não** é constante em nenhum dos pontos da grade da seção 4.
- **Previsão por simetria (portão, não hipótese):** como ℓ natural é simétrico (w_f = w_{−f}),
  G é real e vale G[2−a][2−b] = G[a][b]; logo d₀ = d₂. O script confere isso (portão P2).
  A pergunta reduz-se, então, a d₀ ≠ d₁.

## 4. Grade de q (fixada agora)

26 pontos:
- q = 10⁻⁵, 10⁻⁴, 10⁻³, 10⁻²;
- q = 0,05; 0,10; 0,15; …; 0,95 (19 pontos, passo 0,05);
- q = 0,97; 0,98; 0,99.

Os valores de q são frações exatas (ex.: 1/100000, 1/20), convertidas em bolas Arb exatas.

**Limite declarado:** nos dois extremos (q → 0 e q → 1) as diferenças da diagonal tendem a zero
(G → 3·eeᵀ e G → I), então ficam muito pequenas perto das pontas. A grade para em 0,99 porque,
acima disso, a diferença cai abaixo de ~10⁻²⁴ e exigiria precisão muito maior. Uma grade finita
mostra a não-otimalidade **só nos pontos testados**, não para todo σ > 0.

## 5. Método (o script segue isto, sem mudar)

1. Aritmética de bolas Arb (python-flint 0.9.0), precisão de 256 bits.
2. θ_k: soma de |n| < K com n ≡ ±k (mod 6), mais uma bola de cauda de raio
   2·q^(K²)/(1 − q^(2K+1)) somada a cada θ_k. K é escolhido para a cauda ficar abaixo de 2⁻³⁰⁰.
   (Justificativa: para n ≥ K, n² ≥ K² + (n − K)(2K + 1).)
3. G montada pela fórmula da seção 2, em `acb_mat`.
4. Autovalores λ₁, λ₂, λ₃ de G por rotina certificada de autovalores (`acb_mat.eig`, com bolas).
   Exige-se: os três isolados e com parte real certificadamente > 0 (portão P1).
5. μ_k = √λ_k (ramo principal), e₁ = μ₁ + μ₂ + μ₃, e₂ = μ₁μ₂ + μ₁μ₃ + μ₂μ₃, e₃ = μ₁μ₂μ₃.
6. √G = (e₁G + e₃I)(G + e₂I)⁻¹ (mesma fórmula do MAPA, seções 4.1 e 4.2).
7. dᵢ = parte real de (√G)ᵢᵢ; Δ = d₀ − d₁ (bola).

## 6. Portões (se algum falhar, o ponto é inválido)

- **P1:** autovalores isolados, com parte real > 0 certificada.
- **P2:** |d₀ − d₂| contém 0 (previsão por simetria; se a bola **excluir** 0, há erro no script).
- **P3:** (√G)² contém G, entrada por entrada (a bola de (√G)² − G contém 0).
- **P4:** parte imaginária de cada dᵢ contém 0.
- **Controle C (antes da grade):** pesos w = (1/2, 0, 1/4, 0, 1/4, 0) nas posições f = 0..5.
  Aqui G depende de a − b só mod 3 (circulante), logo a diagonal de √G é **exatamente
  constante**. Exige-se que a bola de Δ do controle **contenha 0**. Se excluir 0, o teste
  inteiro é inválido (o script estaria inventando diferença).

## 7. Critério (fixado agora)

Para cada ponto válido da grade há só dois resultados possíveis:
- **NÃO CONSTANTE (certificado):** a bola de Δ exclui 0.
- **INCONCLUSIVO:** a bola de Δ contém 0. Nesse caso, e **só nesse**, o ponto é repetido uma vez
  a 1024 bits (regra fixada agora). Se continuar contendo 0, fica INCONCLUSIVO.

**Não existe o resultado "CONSTANTE (certificado)".** Aritmética de bolas pode provar que um
número é diferente de zero (bola que exclui 0), mas **nunca** pode provar que ele é exatamente
zero: uma bola que contém 0 é compatível tanto com Δ = 0 quanto com Δ muito pequeno. Por isso a
hipótese H-D1 não pode ser refutada por este teste; um ponto que continue INCONCLUSIVO a
1024 bits é apenas registrado e, se for o caso, analisado depois por outro método (conta exata
ou simbólica), em protocolo novo.

Veredito do D1:
- **PASSA:** controle C OK, todos os portões OK e os 26 pontos NÃO CONSTANTE.
- **INCONCLUSIVO:** controle C OK, portões OK, mas um ou mais pontos INCONCLUSIVOS mesmo a
  1024 bits.
- **INVÁLIDO:** o controle C falha (bola de Δ do controle exclui 0) ou algum portão P1–P4 falha
  num ponto. Nesse caso o script está errado, e nenhum valor do D1 é usado.

## 8. O que se pode escrever no artigo, conforme o resultado

- **PASSA:** "At each of the 26 tested noise levels, the diagonal of √G for the natural
  arrangement is not constant (certified with ball arithmetic); by the criterion of Sasaki et al.,
  the pretty good measurement is therefore not the optimal measurement at these levels. The
  optimal measurement is a weighted square-root measurement [Belavkin; Mochon], which is the
  family searched numerically in our tests of the optimal measurement."
- **INCONCLUSIVO:** a frase fica restrita aos pontos certificados, com o número deles.
- **INVÁLIDO:** a frase sobre a não-otimalidade sai do artigo; o erro é registrado e
  corrigido em script novo, com protocolo novo.

## 9. Saídas

- Script: `experimentos/D1_diagonal_sqrtG/d1_diagonal_sqrtG.py` (novo; não altera os congelados).
- Resultados: `resultados/D1_diagonal_sqrtG/` (relatório .txt e resumo .json).
- Última linha impressa: `RESULTADO: ...`, com o veredito da seção 7.
- Ambiente: o mesmo `repro_l1` (Python 3.14.6, python-flint 0.9.0, FLINT 3.6.0).
