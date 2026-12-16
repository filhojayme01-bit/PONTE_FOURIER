# PROTOCOLO E1 — extensão do Lema 1 para d = 4 e d = 5 (experimento separado, exploratório)

**Autor:** Jayme Rodini Filho (ORCID 0009-0001-6018-1507) — ideia e direção da pesquisa
**Elaboração:** com Claude (Anthropic), sob direção do autor
**Data do pré-registro:** 08/12/2026

> Este protocolo é registrado no Git **antes** de rodar d = 4 e d = 5. Depois do registro, critérios
> e grade não mudam em função dos resultados. Mudança antes de rodar → `PROTOCOLO_E1_v2.md` com motivo.

---

## 0. O que fica preservado

- **Lema 1 (d = 3)**: continua exatamente como está — prova assistida por computador, registrada no
  Git, aguardando auditoria independente. Tag `congela-L1-T6`. Nenhum script ou resultado do Lema 1 é
  usado, alterado ou reaberto aqui.
- **K3**: confirmado por rota independente e cega com IA (não é auditoria humana) — inalterado.
- O E1 vive em pasta própria: `experimentos/E1_extensao_d/` e `resultados/E1_extensao_d/`.
- **Regra anterior respeitada:** nada de *certificado* para d = 4 antes da auditoria do Lema 1. O E1 é
  exploração **numérica** e **assintótica exata de 1ª ordem**, não cadeia de certificados.
- Tudo o que o E1 concluir é **condicional** à auditoria do Lema 1 e vale só "nos testes realizados".

## 1. Pergunta (hipótese H_d)

Mesmo modelo do Lema 1, com d candidatos contíguos, N = 2d, ω = e^(2πi/N), ruído gaussiano
periodizado θ_k(q) = Σ_m q^((k+Nm)²), k = 0..d, pesos w ∝ θ², 1 cópia, ataque PGM:

> **H_d:** para toda classe X ≠ natural, g_X(q) = P_X(q) − P_nat(q) > 0
> (o arranjo natural dá ao atacante a **menor** probabilidade de acerto).

Classes = arranjos dos rótulos do natural módulo o grupo diedral D_N (mesma redução da seção 2 do MAPA).

## 2. Por que é ambicioso e por que é o próximo passo

- É o primeiro passo de "d = 3" para "todo d". Se H_4 e H_5 passarem, a conjectura geral ganha base;
  se falharem, aprendemos **onde** o padrão quebra (resultado tão informativo quanto).
- O T2 (várias cópias) já mostrou um contraexemplo em d = 6: a hipótese **pode** falhar. Por isso o
  E1 é desenhado para falhar de forma clara, e não para "confirmar".

## 3. Parte E1.1 — ponta fraca exata (q → 1), 1ª ordem

Variável dual p = exp(π²/(N² ln q)) (Poisson exato; generaliza a seção 3 do MAPA). Com
c_ℓ = cos(πℓ/d): w_f = (1 + 4p·c_{ℓ(f)})/N + O(p²) (porque Σ_f c_{ℓ(f)} = 0), logo
E_ab = (4p/N)·U_{a−b} + O(p²), U_k = Σ_f c_{ℓ(f)} ω^(fk), e P = 1 − tr(E²)/(4d) + O(p³). Daí

  **α_X = coeficiente de p² de g_X = 2·D_X/(d·N²),  D_X = T_nat − T_X,  T_X = Σ_{k=1}^{d−1} (d−k)·|2U_k|².**

- Para d = 3 a fórmula coincide com α_X = (2/27)(|U₂|² + |U₃|²) (e1ab2db).
- Aritmética **exata** em Z[ζ]/Φ_N (ciclotômico): zero testado exatamente; sinal de não nulo
  certificado com bolas Arb. Nenhum decimal decide.
- Script: `E1_fraca_exata.py` (d = 3, 4, 5).

**Critério E1.1 (d = 4, 5):**
- PASSA nesta ordem: todas as concorrentes com α_X > 0.
- INCONCLUSIVO nesta ordem: nenhuma negativa, mas algum empate exato α_X = 0.
- FALHA: alguma α_X < 0 → a natural **não** é o pior caso perto de q → 1 (contraexemplo
  assintótico exato).

## 4. Parte E1.2 — grade numérica (d = 4)

- Grade fixa de 21 pontos: q = 0,001; 0,003; 0,01; 0,03; 0,05; 0,1; 0,15; 0,2; 0,3; 0,4; 0,5; 0,6;
  0,7; 0,8; 0,85; 0,9; 0,93; 0,95; 0,97; 0,98; 0,99.
- Cada ponto com 60 e 90 dígitos (mpmath); raiz PSD por autovalores/autovetores hermitianos.
- Positivo/negativo **confirmado** só se |g90| > 10·|g90 − g60| e |g90| > 10⁻⁵⁰.
- Script: `E1_grade.py` (d = 3, 4).

**Critério E1.2 (d = 4):** PASSA (tudo positivo confirmado) / NÃO PASSA (algum negativo confirmado) /
INCONCLUSIVO (sem negativo, algum ponto sem separação).

## 5. Portão (d = 3) — obrigatório antes de olhar d = 4, 5

- E1.1 com d = 3: 16 classes, só a natural com α = 0, mínimo **7/54** em (0,1,1,2,3,2) e (0,1,2,2,3,1).
- E1.2 com d = 3: PASSA, e a classe mais próxima em q = 0,001 é (0,1,2,2,3,1).
- Se o portão falhar: **parar**, registrar e corrigir antes de qualquer interpretação.
- (Nota do produtor, antes do registro: o portão d = 3 foi rodado no ambiente do Claude para testar
  o código e passou; os valores de g em q = 0,05 e 0,1 coincidem com os da sessão B2 do K3. **d = 4 e
  d = 5 não foram rodados por ninguém antes deste registro.**)

## 6. Riscos

| Risco | Efeito | Mitigação |
|---|---|---|
| H_d é falsa (como o T2 em várias cópias) | resultado negativo | é resultado válido; registrar como está |
| Crescimento combinatório (d = 5: 226.800 arranjos; d = 6: ~15 milhões) | d ≥ 6 inviável em Python | E1.1 até d = 5; E1.2 só d = 4 |
| g muito pequeno nas pontas | sinal numérico incerto | duas precisões + piso 10⁻⁵⁰; pontas cobertas por E1.1 (exato) |
| 1ª ordem não decide (empates) | inconclusivo perto de q → 1 | próximo experimento E1b (ordem p³) só se acontecer |
| Confundir E1 com prova | afirmação exagerada | texto fixo: "nos testes realizados; não é prova; condicional à auditoria do Lema 1" |
| Bug no código novo | conclusão falsa | portão d = 3 reproduz resultados conhecidos (e1ab2db; K3/B2) |

## 7. Plano de validação (depois de rodar)

1. Registrar no Git as saídas (`resultados/E1_extensao_d/`) **antes** de interpretar.
2. Se E1.1 PASSA para d = 4, 5: conferência **cega** da tabela de α_X por sessão nova de IA (mesmo
   modelo do K3), com igualdade exata dos mínimos e das contagens.
3. Se E1.1 FALHA: conferir a classe negativa à parte, em precisão maior e por avaliação direta de g
   perto de q = 1 (sinal deve bater com α_X); registrar o contraexemplo.
4. Se E1.2 INCONCLUSIVO: experimento E1c só nos pontos sem separação (como o T6b), pré-registrado.
5. Certificados (Arb, como no Lema 1) para d = 4: **só depois** da auditoria humana do Lema 1.

## 8. Ordem de execução (um por vez)

1. `E1_fraca_exata.py 3` → portão. 2. `E1_grade.py 3` → portão.
3. `E1_fraca_exata.py 4`. 4. `E1_grade.py 4`. 5. `E1_fraca_exata.py 5`.
Após cada passo: colar a linha `RESULTADO`.
