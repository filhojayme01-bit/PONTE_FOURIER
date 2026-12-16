# COMPARAÇÃO K3 — coeficientes q⁷–q¹¹ da classe dominante (Lema 1, PONTE_FOURIER)

**Autor:** Jayme Rodini Filho (ORCID 0009-0001-6018-1507) — ideia e direção da pesquisa
**Elaboração:** com Claude (Anthropic), sob direção do autor
**Data:** 04/12/2026

| Referência | Commit |
|---|---|
| Valores originais (`resultados/L1_ponta_forte/coeficientes_exatos.txt`) | b6f7a82 |
| Protocolo pré-registrado (`auditoria/PROTOCOLO_K3.md`) e pedido cego | fa5509b |
| Saídas integrais das sessões B1, B2, B3 | 26fc967 |

## 1. Classificação final

> **K3 confirmado por rota computacional independente e cega com IA — não é auditoria humana.**
> Com um **desvio de procedimento registrado** (seção 4, item D1).

Com isso, os coeficientes exatos usados pela prova (item 3 do roteiro do MAPA) ficam todos
conferidos por cálculo independente e cego com IA: c₁ (K2), α_X (K4) e T11 (K3).
**Nada disso é auditoria humana.** Os itens 4–7 do roteiro continuam como estavam.

## 2. Sessões

| Sessão | Ferramenta | Memória | Dentro do protocolo? | Resultado | Classificação |
|---|---|---|---|---|---|
| B1 | Gemini | desligada (conferido pelo autor) | sim | parou num erro do próprio código (conjugação complexa no SymPy) antes dos autovalores | INCONCLUSIVO |
| B2 | ChatGPT | memória e histórico desligados (conferido pelo autor) | sim | c₀…c₁₁ exatos, autoverificação e repetição de ordem OK | **CONFIRMADO** |
| B3 | Manus | desligada (conferido pelo autor) | **não** (sessão extra; o protocolo previa até 2) | mesmos c₀…c₁₁ da B2 | concordância suplementar |

A classificação final se apoia na **B2**. A B3 só acrescenta concordância; pela regra da seção 4
do protocolo, um valor diferente dela teria contado como divergência.

## 3. Comparação exata

| Coeficiente de g | Original (b6f7a82) | B2 (ChatGPT) | B3 (Manus) | Igual? |
|---|---|---|---|---|
| q⁰ … q⁶ | 0 | 0 | 0 | sim |
| q⁷ | 2/9 | 2/9 | 2/9 | sim |
| q⁸ | 4/27 | 4/27 | 4/27 | sim |
| q⁹ | 14/27 | 14/27 | 14/27 | sim |
| q¹⁰ | −88/243 | −88/243 | −88/243 | sim |
| q¹¹ | −746/729 | −746/729 | −746/729 | sim |

- Igualdade **exata** de frações (critério da seção 4 do protocolo), não decimal.
- Conferência interna do arquivo original: g = P_conc − P_nat termo a termo, por exemplo
  q¹¹: (−8974006 + 8430172)/531441 = −543834/531441 = −746/729.
- **Alarme estrutural (protocolo, seção 5):** todos os coeficientes são racionais, sem parte em
  √3, tanto no original quanto em B2 e B3. Sem alarme.

## 4. Desvios e anomalias (registrados por transparência)

- **D1 — Ordem do registro.** O protocolo (seção 3.4) exigia o commit das saídas **antes** de
  abrir `coeficientes_exatos.txt`. Por erro de procedimento, o arquivo foi aberto antes do commit
  26fc967. Atenuante: as respostas completas de B2 e B3 foram coladas pelo autor na conversa com
  o Claude **antes** da abertura, e o Claude executou os códigos delas antes da abertura. O que se
  perdeu foi a prova da ordem **pelo histórico do Git**.
- **D2 — Arquivos montados pelo Claude.** `K3_B2_saida.md`, `K3_B2_codigo.py` e
  `K3_B3_saida.md` foram montados pelo Claude a partir do texto colado pelo autor, sem alteração
  (aviso na primeira linha de cada um). O texto da B3 veio com a formatação matemática quebrada
  pela cópia e foi mantido como veio.
- **D3 — B3 é sessão extra** (protocolo: até duas sessões). Registrada inteira; não muda a
  classificação.
- **D4 — Código da B3 com erro no último passo.** Como entregue, o código imprime a lista final
  sem trocar x por q²; a saída impressa não são os coeficientes informados. O Claude executou o
  código e fez só essa troca (x = q²): saem exatamente os coeficientes informados.
- **D5 — B3 dividiu direto por diferenças de autovalores** (proibido pela regra 3 do pedido).
  Como a conta é simbólica exata, o fator x cancela e o resultado não muda; é desvio de método.
  A repetição com uma ordem a mais, que a B3 afirma, não aparece no código entregue.
- **D6 — B2 usou primeiro o atalho "circulante" falso** (o mesmo do C1) e chegou a escrever
  INCONCLUSIVO; a própria regra 9 do pedido (conferir atalhos com números) detectou o erro
  (resíduo 1,96·10⁻²) e a B2 descartou o atalho. O resultado final não usa o atalho.
- **D7 — B1:** a justificativa de que θ_k² só tem potências pares estava errada ("o dobro de um
  inteiro é par"); a conclusão está certa por outro motivo (os dois expoentes têm a paridade de k).

## 5. Conferências feitas pelo Claude (não são independentes; só checam as sessões)

- Executou `K3_B2_codigo.py` como entregue: reproduz c₀…c₁₁, a repetição de ordem ("iguais:
  True") e as duas autoverificações, dígito por dígito.
- Executou o código exato da B3 (com a troca x = q² do item D4): mesmos c₀…c₁₁.
- Comportamento do erro: a diferença série − direto cresce ≈ 3854 vezes de q = 0,05 para
  q = 0,1; para resto de ordem q¹² o esperado é ≈ 2¹² = 4096. Coerente.
- Coerência com o MAPA: os autovalores efetivos 3 e 1/3 (B2, B3) dão 3 + 1/3 = 10/3 = a₀ e
  3 · 1/3 = 1 = b₀ (seção 5 do MAPA); e det/q⁴ → 3, σ₂/q² → 10 do arquivo original batem com
  λ₁(0) = 3 e esses valores.
- As séries dos autovalores da B2 e da B3 coincidem termo a termo.

## 6. O que fica pendente

- **Rota A** (produtor, rota espectral) — prevista na seção 7 do protocolo; não executada. Se
  for feita, entra como "reprodução interna por rota alternativa do produtor", sem mudar esta
  classificação.
- Itens 4–7 do roteiro do MAPA (analiticidade, cobertura, aritmética intervalar, reprodução em
  ambiente limpo): **sem auditoria humana**.
- Status oficial do Lema 1 **não muda**: prova assistida por computador, registrada no Git e
  aguardando auditoria independente.
