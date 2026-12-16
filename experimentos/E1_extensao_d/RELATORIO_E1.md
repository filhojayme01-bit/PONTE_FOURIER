# Relatório E1 — extensão exploratória do Lema 1 para d = 4 e d = 5

**Autor:** Jayme Rodini Filho (ORCID 0009-0001-6018-1507) — pesquisador independente
**Data:** 10/12/2026
**Projeto:** PONTE_FOURIER (Git, branch master)

> **Aviso.** Este é um experimento **exploratório**. **Não é prova.** Ele depende do Lema 1 (d = 3), que está completo por prova assistida por computador (tag `congela-L1-T6`) mas **ainda aguarda auditoria independente**. As conclusões valem só "nos testes realizados".

## 1. O que foi testado

O Lema 1 diz que, em d = 3 (gaussiana, 1 cópia, PGM), a ordem natural (0,1,2,3,2,1) é a única ótima: toda outra classe concorrente X tem folga g_X > 0. O E1 pergunta se o mesmo padrão aparece em d = 4 (N = 8) e d = 5 (N = 10). Foram feitos três testes:

- **E1.1 — ponta fraca, exata:** o sinal do coeficiente alpha_X de p² (variável da ponta fraca definida no protocolo). O cálculo usa aritmética ciclotômica exata + Arb. Foi feito para d = 3, 4 e 5.
- **E1.2 — grade numérica:** g_X em 21 valores de q, de 0,001 a 0,99, com 60 e 90 dígitos. Foi feito para d = 3 e 4.
- **E1b — ponta forte:** o ajuste g_X ~ c·q^k para q de 10⁻³ a 10⁻¹², com 250 e 320 dígitos. Foi feito para d = 3 e 4.

## 2. Como foi feito

- **Protocolos registrados no Git antes de rodar:** `f843b3c` (E1.1 e E1.2) e `ae87052` (E1b). Os resultados foram commitados antes de serem interpretados: `95c9d8c` (E1) e `7c53ec8` (E1b).
- **Portão d = 3:** cada script primeiro reproduz os valores já conhecidos de d = 3 e só depois roda d = 4 e 5. Os três portões passaram.
- **Classes contadas módulo o grupo diedral D_N.** O Lema 1 e todos os scripts e resultados congelados ficaram inalterados.

## 3. Resultados

| | d = 3 (portão) | d = 4 | d = 5 |
|---|---|---|---|
| Classes (concorrentes) | 16 (15) | 318 (317) | 11352 (11351) |
| E1.1: alpha_X > 0 / = 0 / < 0 | 15 / 0 / 0 | 317 / 0 / 0 | 11351 / 0 / 0 |
| E1.1: menor alpha_X | 7/54 ≈ 0,12963 | ≈ 0,039752 | ≈ 0,014865 |
| E1.2: pontos positivos confirmados | 315 de 315 | 6657 de 6657 | não feito |
| E1b: classes com g ~ c·q^k, c > 0 | 15 de 15 | 317 de 317 | não feito |
| E1b: expoentes k (nº de classes) | k=1 (14), k=7 (1) | k=1 (302), k=4 (14), k=14 (1) | — |

Em todos os testes, a ordem natural deu sinal exatamente 0, como esperado, e nenhum ponto ficou "sem separação".

**Classes mais próximas da natural (os "piores casos"):**

- **Ponta fraca (E1.1):** em cada d há duas classes empatadas no mínimo.
  - d = 3: (0,1,1,2,3,2) e (0,1,2,2,3,1)
  - d = 4: (0,1,1,2,3,4,3,2) e (0,1,2,3,3,4,2,1)
  - d = 5: (0,1,1,2,3,4,5,4,3,2) e (0,1,2,3,4,4,5,3,2,1)
- **Ponta forte (E1b):** a classe dominante é a de maior k.
  - d = 3: (0,1,2,2,3,1), com k = 7 e c = 2/9 (como no Lema 1).
  - d = 4: (0,1,2,3,3,4,2,1), com k = 14 e c ≈ 0,23097.
- **Grade (E1.2):** a classe mais próxima muda ao longo de q.
  - Para q pequeno, é a classe dominante da ponta forte.
  - Para q perto de 1, é uma das classes mínimas da ponta fraca.
  - A troca acontece entre q = 0,7 e 0,8 (d = 3) e entre q = 0,8 e 0,85 (d = 4).

**Conferência cruzada.** Os testes concordam entre si.

- Em q = 0,001 a grade dá g = 2,31·10⁻⁴³ (d = 4) e 2,22·10⁻²² (d = 3).
- A ponta forte prevê c·q^k = 0,2310·10⁻⁴² e (2/9)·10⁻²¹. Os valores batem.
- Em d = 3, o menor c com k = 1 (0,104919) é igual a (2/9)(√20 − 4).

## 4. Padrões observados (observação, não lei)

1. **Os rivais mais perigosos são a natural com dois vizinhos trocados.** Todas as classes mínimas listadas acima saem da ordem natural (girada ou refletida) trocando duas posições vizinhas. Na ponta forte, a troca é no pico. Na ponta fraca, a troca é no vale, ou é a do pico sem o termo de ordem alta.
2. **A folga mínima cai mais ou menos como 1/d⁴.** O produto alpha_mín · d⁴ vale 10,5 (d = 3), 10,2 (d = 4) e 9,3 (d = 5). Esse produto também cai devagar, então a queda real é um pouco mais rápida que 1/d⁴. Com só três pontos não dá para afirmar a lei.

## 5. Limites

- **A grade é uma amostra:** nada garante o sinal de g_X entre os 21 pontos.
- **Os números de E1.2 e E1b são conferências de alta precisão, não certificados.** A ponta forte foi vista até q = 10⁻¹², e não há prova do limite q → 0.
- **E1.1 é exato, mas só diz o sinal no limite da ponta fraca.** Ele não diz nada sobre valores finitos.
- **Em d = 5 só foi feita a ponta fraca.**
- **Certificados com Arb para d = 4 ficam para depois da auditoria humana do Lema 1.**

## 6. Reprodução

- Scripts e protocolos: `experimentos\E1_extensao_d`
- Saídas (`.txt` e `.json`): `resultados\E1_extensao_d`, com os arquivos `fraca_d3/4/5`, `grade_d3/4` e `forte_assint_d3/4`.
- Commits: protocolo `f843b3c`, resultados `95c9d8c`, protocolo E1b `ae87052`, resultados E1b `7c53ec8`.
- Tempos de execução numa máquina pessoal: E1.1 levou menos de 8 s, E1.2 d = 4 levou 74 s e E1b d = 4 levou 57 s.

## 7. Uso de ferramentas

Este trabalho usou ferramentas computacionais (Python, aritmética exata e intervalar com Arb) e teve assistência de IA (Claude, Anthropic) na escrita dos scripts e deste texto. Todo o material está no Git para revisão independente.
