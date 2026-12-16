# MAPA DA PROVA — Lema 1 (PONTE_FOURIER)

**Autor:** Jayme Rodini Filho (ORCID 0009-0001-6018-1507) — ideia e direção da pesquisa
**Elaboração:** com Claude (Anthropic), sob direção do autor
**Data:** 01/12/2026 — **revisado em 04/12/2026** (seções 4.1, 4.3, 5 e 10–11; K3 na seção 11; ver seção 7) e **em 16/12/2026** (seção 7: IA das revisões externas identificada; seções 8 e 11: D1 e item 7)

> **Estado:** Lema 1 completo por prova assistida por computador, registrado no Git e
> **aguardando auditoria independente**. Ainda **não** foi validado por ninguém que não tenha
> produzido a cadeia.

Este documento existe para que um auditor (humano ou agente separado) possa conferir cada
afirmação sem depender da conversa em que ela foi produzida. Cada passo aponta para um script,
um critério fixado antes de rodar e um commit.

---

## 1. Modelo, matriz de Gram e fórmula da PGM

- **Relógio:** N = 2d = 6 frequências, f ∈ Z₆. ω = e^(2πi/6).
- **Segredo:** a ∈ {0, 1, 2} (d = 3 candidatos contíguos), equiprováveis (1/3 cada).
- **Ruído (gaussiana periodizada):** com q = exp(−πσ²/36) ∈ (0,1),

  θ_k(q) = Σ_{m∈Z} q^((k+6m)²),  k = 0,1,2,3  (θ_k = θ_{6−k}).

- **Rótulos e arranjo:** cada posição f recebe um rótulo ℓ(f) ∈ {0,1,1,2,2,3} (cada rótulo
  aparece tantas vezes quanto no arranjo natural). O peso na posição f é

  w_f = θ_{ℓ(f)}² / Σ_{r=0..5} θ_{ℓ(r)}²   (Σ_f w_f = 1).

  - Arranjo **natural**: ℓ = (0,1,2,3,2,1), ou seja, ℓ(f) = distância circular de f até 0.
- **Estados:** |ψ_a⟩ = Σ_f √w_f · ω^(f a) |f⟩.
- **Matriz de Gram (3×3, hermitiana, diagonal = 1):**

  G[a][b] = ⟨ψ_b|ψ_a⟩ = Σ_f w_f ω^(f(a−b)),  a, b ∈ {0,1,2}.

  Escrita equivalente usada nos scripts: G = V·diag(w)·V*, com V[a][f] = ω^(f a).
- **Ataque (1 cópia, medição PGM, prioris iguais):**

  P_acerto = (1/3) Σ_{i=0..2} (√G)_ii²,  com √G a raiz quadrada positiva semidefinida.

- **Pergunta do Lema 1:** para toda classe X ≠ natural, g_X(q) = P_X(q) − P_nat(q) > 0 para todo q ∈ (0,1)?
  (Isto é: o arranjo natural é o pior caso **estrito** para o atacante — ele dá ao atacante a
  **menor probabilidade de acerto**, estritamente menor que a de cada uma das 15 classes
  concorrentes.)

## 2. Redução 720 → 180 → 16 classes

1. **720 → 180.** São 6! = 720 maneiras de pôr os seis pesos nas seis posições, tratando as duas
   cópias de w₁ e as duas de w₂ como distintas. Pesos iguais não se distinguem, então sobram
   720 / (2!·2!) = **180** sequências de rótulos distintas.
2. **180 → 16.** O grupo diedral D₆ (12 elementos: f ↦ f+s e f ↦ −f+s) não muda P_acerto:
   - translação f ↦ f+s: G ↦ D G D*, com D = diag(ω^(s a)) unitária e diagonal; então
     √G ↦ D √G D* e a diagonal de √G não muda;
   - reflexão f ↦ −f: G ↦ Ḡ = Gᵀ; então √G ↦ conj(√G), e a diagonal (real) não muda.

   As órbitas são **enumeradas diretamente** nos scripts (não só contadas pela fórmula de
   Burnside): **16 classes**, sendo 2 órbitas de tamanho 6 (a natural e (0,2,1,3,1,2)) e
   14 de tamanho 12 (2·6 + 14·12 = 180). Representante de cada classe = a menor sequência da
   órbita em ordem lexicográfica. Conferido em `L1_fraca_tabela_p2.py` (T1).
3. Restam **15 classes concorrentes** a comparar com a natural.

## 3. Parametrizações

- **q = exp(−πσ²/36):** bijeção estritamente decrescente de σ ∈ (0,∞) para q ∈ (0,1).
  Então "para todo σ > 0" ⇔ "para todo q ∈ (0,1)". Ruído forte (σ→∞) ⇔ q→0; ruído fraco (σ→0) ⇔ q→1.
- **p (dual de Poisson), usado na ponta fraca:** pela fórmula de soma de Poisson, exata,
  θ_k ∝ 1 + 2 Σ_{j≥1} p^(j²) cos(πjk/3), com

  p = exp(−π/σ²) = exp(π²/(36 ln q)).

  - p(q) é **estritamente decrescente** em q ∈ (0,1); a derivada é p·(−π²/36)/(q ln²q) < 0.
  - Por isso p ∈ (0, p₀] ⇔ q ∈ [q₀, 1), com q₀ = exp(π²/(36 ln p₀)). **O intervalo inverte.**
  - Na variável 1−q, g é "plana": todos os coeficientes em (1−q) são zero. A variável certa é p.

## 4. As três regiões

### 4.1 Ponta forte (q → 0)

- Estrutura: G = 3·eeᵀ + O(q²), com e = (1,1,1)/√3. Os autovalores são ≈ 3 (um) e O(q²) (dois).
- Construção analítica de √G, sem autovalores individuais:
  - λ₁ = raiz de z³ − 3z² + c₂z − c₃ perto de 3;
  - a = (3−λ₁)/q² e b = det G/(λ₁q⁴), ambas analíticas (singularidade removível em q=0);
  - p = √b, s = √(a+2p), μ₁ = √λ₁ (nesta seção, p = √b; **não** confundir com a variável p da
    ponta fraca, seção 4.3);
  - e₁ = μ₁ + qs, e₂ = μ₁qs + q²p, e₃ = μ₁q²p;
  - √G = (e₁G + e₃I)(G + e₂I)⁻¹, usando a identidade det(G + e₂I) = (den·q·s)², den = λ₁ + μ₁qs + q²p.
  - c₂ = σ₂(G) e c₃ = det G vêm de Cauchy–Binet (constantes κ ≥ 0, sem cancelamento).
  - **Removibilidade em q = 0 (redação de 04/12/2026; complementa a justificativa anterior).**
    A justificativa anterior usava só a cota |(√G)_ij| ≤ 1 no eixo real. Sozinha ela não basta,
    porque limitação no eixo real não exclui singularidade essencial. Ela continua sendo usada,
    mas **depois** de provar que a única singularidade possível em q = 0 é no máximo um polo
    (passos A–C abaixo).

    **Passo A — a e b não têm singularidade.** Os numeradores de a e b já têm os fatores q² e q⁴:
    1. *Tudo depende de x = q².* θ_k(−q) = (−1)^(k²) θ_k(q), porque (k+6m)² tem a paridade de
       k; logo cada θ_k² é par em q. O denominador Σ_r θ_{ℓ(r)}² vale 1 em q = 0 (não se anula
       perto de 0; no disco, isso é o critério C1). Então os pesos w_f e a matriz G são funções
       analíticas de x = q².
    2. *a é analítica.* λ₁ é autovalor simples de G(0) (autovalores 3, 0, 0). Perto de 0, pelo
       teorema da função implícita aplicado ao polinômio característico, λ₁ é analítica em x com
       λ₁(0) = 3; no disco |q| ≤ r, a analiticidade e a simplicidade de λ₁ vêm de C2–C3. Como
       3 − λ₁ é função analítica de x que se anula em x = 0, vale 3 − λ₁ = x·h(x), com h
       analítica. Logo a = (3 − λ₁)/q² = h(q²) é analítica no disco.
    3. *b é analítica.* Por Cauchy–Binet, com G = V·diag(w)·V*,
       det G = Σ_{f<g<h} w_f w_g w_h · κ_{fgh},  κ_{fgh} = |det V_{fgh}|² ≥ 0 (constantes).
       Só uma posição tem rótulo 0; então cada trio contém pelo menos duas posições de rótulo
       ≥ 1, cujos pesos são O(q²) (θ₁² = q² + …, θ₂² = q⁸ + …, θ₃² = 4q¹⁸ + …). Cada parcela é
       O(q⁴), logo det G = q⁴·k(q²), com k analítica. Como λ₁ ≠ 0 no disco (C3: caixa de λ₁
       em torno de 3), b = det G/(λ₁q⁴) = k(q²)/λ₁ é analítica no disco.
    4. *Conferência numérica já registrada (não faz parte da prova):*
       `resultados/L1_ponta_forte/coeficientes_exatos.txt` (b6f7a82) dá, para a classe dominante e
       para a natural, det/q⁴ → 3 e σ₂/q² → 10 em q = 0, coerente com os itens 2 e 3.

    **Passo B — ramos principais (papel de cada critério).** O ramo principal de √z é analítico
    fora do semieixo (−∞, 0]; por isso cada critério precisa manter o valor **fora desse
    semieixo**, não só longe de 0.
    - C2 (+ C3): C2 é o teste de Rouché no círculo |z − 3| = 1, verificado com o sup sobre todo
      o disco em q, nos dois scripts (`scripts/L1_cauda_certificada.py`, linha 35;
      `scripts/L1_forte14_certificada.py`, linha 27). Em |z − 3| = 1 vale |z²(z − 3)| = |z|² ≥ 4
      e |c₂z − c₃| ≤ 4|c₂| + |c₃| < 4; logo z³ − 3z² + c₂z − c₃ tem exatamente uma raiz (simples)
      em |z − 3| < 1, que é λ₁. Portanto λ₁ ∈ {|z − 3| < 1} ⊂ {Re z > 2}, fora de (−∞, 0] →
      μ₁ = √λ₁ (ramo principal) é analítica no disco e λ₁ ≠ 0. (Na classe dominante, C3 ainda
      localiza λ₁ numa caixa de meia-largura 0,7 em volta de 3 — `L1_cauda_certificada.py`,
      linha 36; a garantia do ramo não depende disso.)
    - C4: |b − b₀| < b₀ com b₀ > 0 → b fica num disco aberto de centro b₀ > 0 e raio b₀, que
      está inteiro em Re z > 0, fora de (−∞, 0] → p = √b (ramo principal) é analítica, com
      Re p > 0.
    - C5: |a − a₀| + 2|b − b₀|/√b₀ < a₀ + 2√b₀ → a + 2p fica num disco aberto de centro
      a₀ + 2√b₀ > 0 e raio menor que o centro, inteiro em Re z > 0 → s = √(a + 2p) (ramo
      principal) é analítica e s ≠ 0.
    - C6: |den − 3| < 3 → den = λ₁ + μ₁qs + q²p ≠ 0 no disco.
    Para q real > 0: b = λ₂λ₃/q⁴ > 0, p = √(λ₂λ₃)/q², s = (√λ₂ + √λ₃)/q e
    e₁ = μ₁ + qs = √λ₁ + √λ₂ + √λ₃, isto é, os ramos principais coincidem com os da raiz PSD.

    **Passo C — a inversa (G + e₂I)⁻¹: meromorfia e depois a cota real.**
    - As entradas da fórmula são adj(G + e₂I)·(e₁G + e₃I) ÷ det(G + e₂I), com numerador
      analítico no disco (passos A e B) e det(G + e₂I) = (den·q·s)².
    - *A identidade vale no disco complexo.* Para q real > 0, com μ_k = √λ_k:
      den = λ₁ + μ₁qs + q²p = (μ₁+μ₂)(μ₁+μ₃) e q·s = μ₂+μ₃, e
      det(G + e₂I) = Π_k(μ_k² + e₂) = [(μ₁+μ₂)(μ₁+μ₃)(μ₂+μ₃)]² = (den·q·s)².
      Os dois lados são analíticos no disco sem o ponto 0 (passos A e B) e coincidem em (0, r];
      pelo princípio da identidade, coincidem em todo o disco perfurado.
    - No disco, den ≠ 0 (C6) e s ≠ 0 (C5). Logo o único zero do denominador é q = 0, de ordem
      exatamente 2: as entradas são **meromorfas** no disco, com no máximo um polo de ordem ≤ 2
      em q = 0, e analíticas em 0 < |q| ≤ r.
    - Um polo faz |f(q)| → ∞ quando q → 0 por **qualquer** direção, inclusive pelo eixo real.
      Para q real > 0 a fórmula dá a raiz PSD S = √G (passo B), cujas entradas satisfazem
      |S_ij| ≤ 1: como S é PSD, |S_ij|² ≤ S_ii·S_jj; e S_ii² ≤ Σ_k |S_ik|² = (S²)_ii = G_ii = 1,
      logo 0 ≤ S_ii ≤ 1 e |S_ij| ≤ 1. Logo não há polo: a singularidade em q = 0 é **removível**, e as entradas
      de √G (e portanto g) são analíticas no disco |q| ≤ r.
    - **Natureza:** argumento analítico escrito por quem produziu a cadeia, completado (passo C
      e papel de C3–C6) após revisão externa por IA (Gemini); **não** verificado por script; aguardando
      auditoria humana independente (item 4 do roteiro, seção 10).
- Primeiro termo (tabela exata, 9922e05):
  - classe dominante **(0,1,2,2,3,1)**: g = (2/9)q⁷ + O(q⁸), coeficientes exatos até q¹¹ (b6f7a82);
  - demais 14 classes: g = (2/9)(√R − 4)·q + O(q²), com R = 3·trΓ + 6·√detΓ > 16, onde Γ é a
    Gram 2×2 das posições do rótulo 1. Os valores de R são 20, 25, 26, 29 e 36.
- Certificado: g é analítica no disco |q| ≤ r. h = g − (parte exata) tem zero de ordem k, logo
  |h(q)| ≤ H·(|q|/r)^k, com H = máx|h| no círculo, calculado com bolas Arb.

### 4.2 Trecho intermediário q ∈ [1/5, 0,8765]

- q real ⇒ G é hermitiana **positiva definida**. Autovalores λ₁, λ₂, λ₃ > 0, com
  λ₁ + λ₂ + λ₃ = tr G = 3; μ_k = √λ_k > 0.
- e₁ = μ₁+μ₂+μ₃ é a **única** raiz em (√3, ∞) de F(y) = (y²−3)²/4 − 2e₃y − σ₂,
  com e₃ = μ₁μ₂μ₃ = √det G e σ₂ = σ₂(G) = λ₁λ₂ + λ₁λ₃ + λ₂λ₃. Justificativa completa:
  - **F(e₁) = 0.** Com e₂ = μ₁μ₂ + μ₁μ₃ + μ₂μ₃: e₁² = 3 + 2e₂ (porque Σμ_k² = tr G = 3) e
    e₂² = σ₂ + 2e₃e₁. Logo ((e₁² − 3)/2)² = σ₂ + 2e₃e₁, isto é, F(e₁) = 0.
  - **Quais são as quatro raízes.** As mesmas duas identidades valem para
    y = s₁μ₁ + s₂μ₂ + s₃μ₃ com sinais s_k = ±1 e **s₁s₂s₃ = +1** (quatro escolhas:
    μ₁+μ₂+μ₃, μ₁−μ₂−μ₃, −μ₁+μ₂−μ₃, −μ₁−μ₂+μ₃). Como F tem grau 4, essas são todas as raízes.
    Combinações com um único sinal "−" (ex.: μ₁+μ₂−μ₃) **não** são raízes de F.
    Exemplo de conferência: μ = (1,1,1) dá F(3) = 0, F(−1) = 0 e F(1) = −4 ≠ 0.
  - **Separação.** e₁² = 3 + 2e₂ > 3, logo e₁ > √3. Cada uma das outras três raízes tem a forma
    μ_i − μ_j − μ_k, com μ_j, μ_k > 0 (G positiva definida) e λ_i ≤ tr G = 3; então
    μ_i − μ_j − μ_k < μ_i ≤ √3.
  - **Conclusão.** F tem exatamente uma raiz em (√3, ∞), e ela é e₁.
  - **Papel do certificado.** O teste de Krawczyk (M2) prova, em cada pedaço, que existe
    exatamente uma raiz de F na caixa Y ⊂ (√3, ∞). Pelo item anterior, essa raiz é e₁.
  - **O que é analítico e o que é do script.** A separação das raízes (itens acima) é argumento
    analítico escrito aqui; **o script não a verifica**. O script verifica a existência e a
    unicidade da raiz dentro de Y. Ponto de auditoria: item 4 do roteiro (seção 10).
- √G = (e₁G + e₃I)(G + e₂I)⁻¹, com e₂ = (e₁²−3)/2.
- Forma de Taylor de 3ª ordem por pedaço:

  g ≥ g(c) − |g′(c)|δ − |g″(c)/2|δ² − sup|g‴/6|δ³.

### 4.3 Ponta fraca (q → 1, variável p)

- Estrutura: G = I + E, com diagonal de E exatamente zero e E(0) = 0. Em p = 0 todos os pesos
  valem 1/6 e G = I: **não há degenerescência nem singularidade a remover** (diferente da 4.1).
- √G = Σ_n binom(1/2,n)·Eⁿ. Justificativa completa nos passos A–E abaixo.
- **Notação desta seção:** c_k (k = ±1, ±2) são as entradas de E; o coeficiente de p² de g_X
  chama-se **α_X** (no script: `C2[X]`). Não confundir com c₂ = σ₂(G) da seção 4.1.
- **Justificativa da série binomial (redação de 04/12/2026).** Script
  `scripts/L1_fraca_certificada.py` (899c022), critérios F1–F6.

  **Passo A — G é analítica em p no disco |p| ≤ ρ = 1/8.**
  1. Pela soma de Poisson (exata para q real), θ_k = ϑ_k(p)/σ, com
     ϑ_k(p) = 1 + 2 Σ_{j≥1} p^(j²) cos(πjk/3). O fator 1/σ é o mesmo para todos os rótulos e
     **se cancela** em w_f = ϑ_{ℓ(f)}²/S, S = Σ_r ϑ_{ℓ(r)}².
  2. Daqui em diante g é tratada como função de p definida por essas fórmulas (não pela
     variável q); a ligação com q só é usada no fim, para p real (F6). Cada ϑ_k é série de
     potências com coeficientes de módulo ≤ 2, analítica em |p| < 1.
  3. S − 6 é analítica e vale 0 em p = 0. F1 dá |S − 6| < 6 no círculo |p| = ρ e, pelo
     princípio do máximo, no disco inteiro. Logo S ≠ 0 no disco, e os pesos w_f e as entradas
     c_k = Σ_f w_f ω^(fk) de E (E_ab = c_{a−b}) são analíticas no disco.
  4. Σ_f w_f = 1 é identidade algébrica (vale também para p complexo): G_ii = 1 e diag(E) = 0
     em todo o disco. Em p = 0, w_f = 1/6 e c_k = (1/6) Σ_f ω^(fk) = 0 (k = ±1, ±2): E(0) = 0,
     logo E = p·Ẽ(p) com Ẽ analítica.
  5. Cauda de θ (j ≥ 13, isto é, potências p^n com n ≥ 169): o script soma uma bola de raio
     2R⁸⁴/(1−R) (R = cota de |p| na bola, R < 1/2) a **todos** os coeficientes da série local
     (valor e derivadas até a 2ª). Vale porque, para m ≤ 2 e n ≥ 169,
     C(n,m)·R^(n−m) ≤ n²R^(n−2) = R⁸⁴·n²R^(n−86), e Σ_{n≥169} n²R^(n−86) < 10⁻¹⁹ para R ≤ 1/2.
     (Ponto de auditoria do item 6, seção 10.)

  **Passo B — a série converge e dá função analítica.**
  1. Norma usada: Frobenius. Ela é submultiplicativa (‖AB‖_F ≤ ‖A‖_F‖B‖_F), logo
     ‖Eⁿ‖_F ≤ ‖E‖_Fⁿ, e cada entrada de uma matriz tem módulo ≤ a norma de Frobenius dela.
  2. ‖E‖_F² = 2|c₁|² + 2|c₋₁|² + |c₂|² + |c₋₂|² ≤ 4M₁² + 2M₂², com M_k = máx(|c_k|, |c₋ₖ|).
     O princípio do máximo é aplicado a **cada c_k** (analítica), não a ‖E‖_F (que não é
     analítica): κ := sup_disco ‖E‖_F ≤ √(4·sup M₁² + 2·sup M₂²), sups no círculo
     (`L1_fraca_certificada.py`, linhas 235 e 277). F2: κ < 1.
  3. |binom(1/2, n)| ≤ 1/2 para n ≥ 1 (o script usa a cota ≤ 1). Então a série
     Σ_n binom(1/2,n) Eⁿ converge uniformemente no disco (majorada por Σ κⁿ). Pelo teorema de
     Weierstrass (limite uniforme de funções analíticas é analítico), suas entradas são
     analíticas no disco; P e g_X, polinômios nas entradas diagonais, também.
  4. Cauda: cada entrada de Σ_{n>NB} binom(1/2,n)Eⁿ tem módulo ≤ κ^(NB+1)/(1−κ) =: τ. Com
     (√G)_ii = X_i + t_i, |t_i| ≤ τ: |P − P_NB| ≤ τ(2Y + τ), Y = máx|X_i|. O script soma esse
     termo para a classe X e para a natural (linha 240).

  **Passo C — para p real em (0, ρ], a série dá a raiz PSD verdadeira.**
  - p real ⇒ ϑ_k e w_f reais ⇒ c₋ₖ = conj(c_k): E é hermitiana, com autovalores reais ε_i,
    |ε_i| ≤ ‖E‖₂ ≤ ‖E‖_F < 1.
  - Com E = U·diag(ε)·U*, a série dá U·diag(√(1+ε_i))·U*, porque a série escalar de √(1+ε)
    dá a raiz positiva para |ε| < 1. Como 1 + ε_i > 0, é a raiz positiva semidefinida de G
    (que é única).

  **Passo D — por que não há termo em p⁰ nem em p¹ (reforça F3).**
  - √(I+E) = I + E/2 − E²/8 + (termos com Eⁿ, n ≥ 3). Como diag(E) = 0:
    (√G)_ii² = 1 − (E²)_ii/4 + (resto).
  - Logo P = 1 − tr(E²)/12 + (resto). Como E = p·Ẽ, tr(E²) = p²·(analítica) e o resto é
    p³·(analítica). Então P = 1 + O(p²) **para toda classe**, e g_X = P_X − P_nat não tem
    termo em p⁰ nem em p¹.
  - O coeficiente de p² é α_X = (2/27)(|U₂|² + |U₃|²) (e1ab2db; confirmado de forma exata e
    cega, K4). Logo h_X = g_X − α_X·p² tem zero de ordem ≥ 3 em p = 0.

  **Passo E — cota do resto e conclusão.**
  - h_X/p³ é analítica no disco; pelo princípio do máximo, |h_X(p)| ≤ H_X·(|p|/ρ)³, com
    H_X = máx|h_X| no círculo.
  - H_X é calculado em arcos do semicírculo superior (reflexão: c_k(p̄) = conj(c₋ₖ(p)), por isso
    M_k = máx(|c_k|, |c₋ₖ|)). Cada arco é coberto por uma bola de centro c e raio ε; todo ponto do
    arco está a distância ≤ ε de c. Na bola o script confirma κ < 1 e S ≠ 0 (divisão com
    resultado finito), logo a função truncada h_N é analítica na bola. A bola é convexa: o
    segmento de c até qualquer ponto p do arco fica dentro dela, e pela fórmula de Taylor com
    resto integral, |h_N(p) − h_N(c) − h_N′(c)(p−c)| ≤ |p−c|²·sup_bola|h_N″|/2. Daí
    |h_N(p)| ≤ |h_N(c)| + ε|h_N′(c)| + ε²·sup_bola|h_N″/2|. Somando as caudas do passo B.4,
    obtém-se a cota de |h_X| no arco.
  - Para p real em (0, ρ]: g_X(p) ≥ α_X·p² − H_X·p³/ρ³ > 0 sempre que p < α_X·ρ³/H_X. O script
    exige, em cada arco, cota < α_X·ρ²/2; logo H_X < α_X·ρ²/2 e α_X·ρ³/H_X > 2ρ: p₀ = ρ = 1/8,
    com folga 2 (F5; o relatório `resultados/L1_fraca/relatorio_certificado.txt` mostra
    "p0 = 1/8").
  - F6 converte p ∈ (0, 1/8] em q ∈ [q₀, 1), q₀ = 0,876480… (orientação invertida, seção 3).
  - **Natureza:** os passos A–E são argumento analítico escrito por quem produziu a cadeia; os
    números (F1, F2, H_X, p₀) vêm do certificado 899c022. Não verificado por auditor humano
    (item 4 do roteiro, seção 10).
- Primeiro termo exato (Parseval, e1ab2db): g_X = α_X·p² + O(p³), α_X = (2/27)(|U₂|² + |U₃|²),
  com U_k = Σ_f cos(π·ℓ(f)/3)·ω^(fk).
  - Mínimo: **7/54**, nas classes (0,1,1,2,3,2) e (0,1,2,2,3,1).
  - Em Δ = w₀ − w₃ = (4/3)p + O(p³): **(7/96)Δ²** + O(Δ³).
  - Só a natural tem coeficiente zero: nenhuma classe empata com ela.

## 5. Scripts, critérios e commits

| Etapa | Script | Critério (fixado antes de rodar) | Tipo | Commit |
|---|---|---|---|---|
| Série exata da classe dominante até q¹¹ | `scripts/L1_ponta_forte.py` | coeficientes exatos + conferência independente em 400 casas | conta exata | **b6f7a82** |
| Ponta forte, (0,1,2,2,3,1), q ∈ (0, 1/4] | `scripts/L1_cauda_certificada.py` | C1–C7 (r = 1/4) | **certificado** | **783d194** |
| Tabela 1º termo, ponta forte, 15 classes | `scripts/L1_forte_tabela.py` | T1–T4 | conta exata | **9922e05** |
| Ponta forte, 14 classes, q ∈ (0, 1/5] | `scripts/L1_forte14_certificada.py` | C1–C7 (r = 1/5) | **certificado** | **67f354f** |
| Tabela termo p², ponta fraca, 16 classes | `scripts/L1_fraca_tabela_p2.py` | T1–T4 | conta exata | **e1ab2db** |
| Ponta fraca, 15 classes, p ∈ (0, 1/8] | `scripts/L1_fraca_certificada.py` | F1–F6 (ρ = 1/8) | **certificado** | **899c022** |
| Trecho do meio, 15 classes, q ∈ [1/5, 0,8765] | `scripts/L1_meio_certificado.py` | M1–M4 | **certificado** | **00de3f2** |

Resumo dos critérios:
- **C1–C7 (ponta forte):**
  - C1: |S−1| < 1;
  - C2: Rouché (4 > 4·sup|c₂| + sup|c₃|);
  - C3: caixa de λ₁ estável em todos os arcos;
  - C4: |b−b₀| < b₀;
  - C5: |a−a₀| + 2|b−b₀|/√b₀ < a₀ + 2√b₀;
  - C6: |den−3| < 3;
  - C7: margem final positiva (q₀ > 0).
  - Na classe dominante: a₀ = 10/3, b₀ = 1. Nas outras: a₀ = trΓ, b₀ = detΓ.
- **F1–F6 (ponta fraca):**
  - F1: |S−6| < 6;
  - F2: ‖E‖_F < 1 no disco;
  - F3: zero de ordem ≥ 3 (conta simbólica, mais conferência);
  - F4: H_X certificado;
  - F5: p₀ = mín(ρ, mín α_X·ρ³/H_X) > 0 (α_X = coeficiente de p², seção 4.3; deu p₀ = 1/8);
  - F6: conversão p ↦ q com a orientação invertida verificada.
- **M1–M4 (meio):**
  - M1: cota inferior > 0 em todos os pedaços;
  - M2: Krawczyk de e₁ com Y > √3;
  - M3: cobertura das bordas;
  - M4: conferência numérica.

Ferramentas: Python, `fractions.Fraction` (exato), **python-flint 0.9.0 (Arb, aritmética de bolas)**
e mpmath, este só nas conferências.

## 6. Cobertura sem lacunas e bordas

| Classe | Ponta forte | Meio | Ponta fraca |
|---|---|---|---|
| (0,1,2,2,3,1) | (0, 1/4] — 783d194 | [1/5, 0,8765] — 00de3f2 | [q₀, 1) — 899c022 |
| as outras 14 | (0, 1/5] — 67f354f | [1/5, 0,8765] — 00de3f2 | [q₀, 1) — 899c022 |

- q₀ = exp(π²/(36·ln(1/8))) = 0,876480333… < 0,8765. O certificado usa q₀ arredondado para
  **cima** (0,876480…), e o M3 confere que q₀ ≤ 0,8765.
- Em 1/5, os intervalos vizinhos são **fechados** e se sobrepõem. Para a classe dominante, a
  sobreposição é [1/5, 1/4].
- Os extremos q = 0 e q = 1 não fazem parte do modelo (σ = ∞ e σ = 0). Por isso a afirmação
  vale em (0,1) aberto. Nos dois extremos g = 0 (limite), e por isso a positividade perto
  deles precisa do argumento analítico, não de intervalos.
- Toda cota "sup no disco" vem do **círculo**, pelo princípio do máximo. Basta o semicírculo
  superior por reflexão: as funções são reais no eixo real, e na ponta fraca vale
  c_k(p̄) = conj(c_{−k}(p)).

## 7. O que é certificado e o que é só conferência

**Faz parte da prova:**
- cálculos com `Fraction` (classes, Γ, R, α_X, coeficientes exatos);
- enclosures Arb (bolas) com caudas explícitas:
  - θ: cauda somada em **todos** os coeficientes da série (valor e derivadas);
  - série binomial: cauda κ^(NB+1)/(1−κ);
- testes de inclusão de Rouché, ponto fixo e Krawczyk;
- desigualdades finais com frações exatas, cotas arredondadas para cima e c₁ arredondado para baixo;
- argumentos analíticos escritos neste mapa (ex.: removibilidade, seção 4.1; separação das
  raízes de F, seção 4.2; série binomial, seção 4.3).

**Não faz parte da prova (conferência numérica, mpmath):**
- g pela fórmula comparado com g calculado por autovetores (erro ≤ 4·10⁻³⁷);
- coeficientes de Taylor por integral de Cauchy (erros de 10⁻⁴⁵ a 10⁻⁴⁶);
- os coeficientes p³ (±1/9 etc.), identificados numericamente, **não são usados** na prova.

**Decisões declaradas e correções registradas:**
- r = 1/4 (ponta forte, classe dominante): escolhido após um protótipo exploratório.
- r = 1/5 (14 classes): com r = 1/4 o teste de Rouché falha (4|c₂|+|c₃| chega a 5,85).
- ρ = 1/8 (ponta fraca): fixado pelo autor antes da execução.
- Antes da entrega do 783d194, foi corrigida a falta da cauda de θ nas derivadas.
- Antes da entrega do 00de3f2, foi corrigido o raio usado só na conferência M4.
- No STATUS.md, a linha "Lema 1 completo" citava commits de STATUS por engano. Foi corrigida
  para os hashes desta tabela.
- 01/12/2026: uma revisão externa por IA (Gemini) apontou que a justificativa da separação das raízes
  de F (seção 4.2) estava curta demais ("porque cada λ_k ≤ 3"). A justificativa foi escrita por
  completo e marcada como argumento analítico (não verificado por script). **Nenhum script
  nem resultado foi alterado.**
- 04/12/2026: a justificativa da removibilidade em q = 0 (seção 4.1) usava só a cota
  |(√G)_ij| ≤ 1 no eixo real, o que não basta para excluir singularidade essencial. Foi
  completada em duas etapas: (1) pelo produtor — a e b analíticas (pesos funções de x = q²;
  3 − λ₁ = O(q²); det G = O(q⁴) por Cauchy–Binet); (2) após **revisão externa por IA (Gemini)** — a
  inversa (G + e₂I)⁻¹ ainda tinha denominador nulo em q = 0; acrescentada a meromorfia (polo de
  ordem ≤ 2, via det(G + e₂I) = (den·q·s)²), depois a qual a cota real exclui o polo; e
  explicitado o papel de C3–C6 nos ramos principais; (3) após uma segunda revisão externa por
  IA (Gemini) — ramo principal exige valor fora de (−∞, 0] (λ₁: Rouché de C2 em |z − 3| = 1, conferido
  nos dois scripts, dá Re λ₁ > 2; C4 e C5: discos em Re z > 0), extensão da identidade
  det(G + e₂I) = (den·q·s)² ao disco pelo princípio da identidade, e prova em duas linhas da
  cota |S_ij| ≤ 1. Também foi esclarecida a notação p = √b
  (seção 4.1) e a frase "pior caso" (seção 1). Argumentos analíticos, não verificados por
  script; aguardando auditoria humana independente. **Nenhum script nem resultado foi
  alterado.**
- 04/12/2026: a justificativa da série binomial (seção 4.3) tinha só duas linhas. Foi escrita
  por extenso (passos A–E) por quem produziu a cadeia, conferida contra o script
  `L1_fraca_certificada.py` (899c022): analiticidade no disco (F1), convergência pela norma de
  Frobenius com o princípio do máximo aplicado a cada entrada c_k (F2), identificação com a raiz
  PSD para p real, ausência dos termos p⁰ e p¹, cota do resto e p₀ = 1/8 (confirmado no
  relatório do certificado). Uma revisão externa por IA (Gemini) não achou falha estrutural e sugeriu
  dois ajustes de clareza, aplicados: o coeficiente de p² passou a se chamar α_X (antes c₂, que
  colidia com as entradas c_k de E e com c₂ = σ₂(G) da seção 4.1; renomeado também nas seções
  5, 10 e 11) e foi explicitado que o segmento do centro ao ponto fica dentro da bola na forma
  de Taylor. Argumento analítico, não verificado por script; **não é auditoria humana**.
  **Nenhum script nem resultado foi alterado.**
- 04/12/2026: K3 (coeficientes q⁷–q¹¹ da classe dominante, T11) fechado por protocolo
  pré-registrado (`auditoria/PROTOCOLO_K3.md`, fa5509b): pedido cego a sessões novas de IA, sem
  memória, por rota espectral (autovalores e projetores) diferente da rota original (e₁, e₂, e₃).
  B1 (Gemini) inconclusiva; B2 (ChatGPT) deu os cinco coeficientes exatos, **iguais** aos de
  b6f7a82; B3 (Manus, sessão extra) também. Desvio registrado: as saídas foram para o Git (26fc967)
  depois da abertura do arquivo original, embora seu conteúdo tenha sido colado na conversa antes.
  Detalhes em `auditoria/COMPARACAO_K3.md`. **Não é auditoria humana.** Nenhum script nem
  resultado da prova foi alterado.

- 16/12/2026: as revisões externas por IA registradas acima (01/12 e 04/12) foram todas feitas
  pelo **Gemini** (Google); o nome foi acrescentado a cada registro, a pedido do autor. Também foi
  registrado o experimento D1 (seção 8) e atualizado o item 7 da seção 11 (reprodução feita em
  14/12/2026). **Nenhum script nem resultado da prova foi alterado.**

## 8. Limitações (escopo exato)

O resultado vale **somente** para:
- d = 3 candidatos contíguos, N = 6;
- **uma cópia** do estado;
- ruído **gaussiano periodizado** (θ de Jacobi), pesos w ∝ θ²;
- atacante usando a **medição PGM** (não a medição ótima geral). A PGM **não** é a medição
  ótima neste problema: no arranjo natural a diagonal de √G não é constante (certificado com
  bolas Arb em 26 valores de q; experimento D1, pré-registro 333c835, resultado b173d8a), e
  pelo critério de Sasaki et al. (Phys. Rev. A 58, 146 (1998); ver Mochon, Phys. Rev. A 73,
  032328 (2006)) isso equivale a a PGM não ser ótima. O D1 **não** faz parte da prova;
- comparação entre os 180 arranjos dos mesmos pesos.

"Nos testes realizados" e nesta prova, isto **não** é um resultado de segurança criptográfica.

## 9. Contraexemplo do T2 (por que não generalizar para várias cópias)

No T2, com várias cópias, apareceu um contraexemplo real em d = 6: um arranjo com
quase-duplicação de chave (aliasing) é pior que o natural. Por isso a afirmação **não vale**
automaticamente para várias cópias. O T2b só passou depois de restringir aos arranjos
admissíveis, sem chave duplicada. Detalhes no STATUS.md e no commit do T2.

## 10. Roteiro para o auditor (pontos prioritários)

1. **Definições.** G e a fórmula da PGM batem com a literatura? A diagonal = 1? A normalização de w?
2. **Classes.** As 16 órbitas de D₆ estão corretas? A invariância de P por D₆ (seção 2) está certa?
3. **Coeficientes exatos que a prova usa.** Se algum estiver errado, o zero de ordem k de h falha
   e a estimativa do resto (pelo princípio do máximo aplicado a h(q)/q^k:
   |h(q)| ≤ H·(|q|/r)^k — seção 4.1) deixa de estar justificada:
   - T11 da classe dominante (b6f7a82);
   - c₁ = (2/9)(√R−4) (9922e05);
   - α_X = (2/27)(|U₂|²+|U₃|²), coeficiente de p² da ponta fraca (e1ab2db).
4. **Analiticidade.** Os argumentos de singularidade removível (ponta forte; redação nova de
   04/12/2026 na seção 4.1), convergência da série binomial (ponta fraca) e identificação de
   ramos e raízes (C4/C5; Krawczyk com Y > √3; separação analítica das raízes de F na seção 4.2).
5. **Cobertura.** Bordas 1/5 e 0,8765, orientação p ↦ q, arredondamentos para o lado seguro.
6. **Aritmética intervalar.** Caudas de θ (incluindo derivadas), cauda binomial, forma de Taylor
   (o segmento [c,q] fica dentro do disco), uso correto de `.upper()` e `.lower()`.
7. **Reprodução.** Rodar os 7 scripts num ambiente limpo com python-flint 0.9.0 e conferir as
   linhas `RESULTADO`.

## 11. Estado das conferências (atualizado em 16/12/2026)

| Item | Estado | Onde |
|---|---|---|
| 1 — Definições (Gram, PGM) | Conferido por revisor humano (01/12/2026, por e-mail) | STATUS.md |
| 2 — Classes | Confirmado de forma exata por cálculo independente e cego (K1) — **não é auditoria humana** | `auditoria/COMPARACAO_C1b.md` |
| 3 — Coeficientes exatos | c₁ (K2), α_X (K4) e T11 (K3) confirmados de forma exata por cálculo independente e cego com IA — **não é auditoria humana**. K3 por protocolo pré-registrado (fa5509b), rota espectral diferente da original, com desvio de procedimento registrado | `auditoria/COMPARACAO_C1b.md`, `auditoria/COMPARACAO_K3.md` |
| 4 — Analiticidade | Sem auditoria humana; removibilidade (seção 4.1) e série binomial (seção 4.3) escritas por extenso em 04/12/2026, com revisões externas por IA (Gemini) | este mapa |
| 5, 6 — Cobertura e aritmética intervalar | Sem auditoria | — |
| 7 — Reprodução em ambiente limpo | **Feita em 14/12/2026**: 7/7 scripts reproduzidos em ambiente conda novo (Python 3.14.6, python-flint 0.9.0, FLINT 3.6.0); diferenças só nas linhas de tempo. Mesma máquina — **não é auditoria humana** | `reproducao/REPRODUCAO_L1.md` (7e42b0f) |
