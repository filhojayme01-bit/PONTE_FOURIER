# Comparação oficial — Pacote C1 / C1b

Projeto PONTE_FOURIER — autor da ideia e do projeto: **Jayme Rodini Filho**
(ORCID 0009-0001-6018-1507). Comparação escrita com Claude (Anthropic), 02/12/2026.

**Natureza:** conferência independente por computador (sessões separadas, cegas).
**Não é auditoria humana.** Critérios K1–K4 fixados antes, em
`auditoria/PROTOCOLO_PACOTE_C.md` (commit `55c23ed`), e **não alterados** depois de
ver os resultados.

**Referência (congelada, tag `congela-L1-T6`):**
- `resultados/L1_forte/tabela_forte.txt` (`9922e05`) — 1º termo, 15 classes;
- `resultados/L1_ponta_forte/coeficientes_exatos.txt` (`b6f7a82`) — g da classe
  dominante até q¹¹: 2/9, 4/27, 14/27, −88/243, −746/729;
- `resultados/L1_fraca/tabela_p2.txt` (`e1ab2db`) — coeficiente de p², 16 classes.

Nota: a mensagem do commit `b6f7a82` cita só até q⁸; o arquivo tem até q¹¹, como
diz o MAPA (seção 4.1). Não há inconsistência no conteúdo.

---

## 1. Todas as tentativas (nenhuma omitida)

| Tentativa | Pedido | Resultado | Causa / observação |
|---|---|---|---|
| C1 — Manus | C1 | **NÃO PASSOU** (K2–K4) | Trocou a definição de G por identidade circulante falsa (resolveu outro problema). K1 contagem OK |
| C1 — ChatGPT | C1 | **NÃO PASSOU** (K2–K4) | Mesmo erro do Manus. K1 contagem OK |
| Diagnóstico | — | confirmado | `scripts/C1_confere_G.py`: G não é circulante (\|G01−G02\| = 0,3316); erro das sessões confirmado na máquina do autor |
| C1b — ChatGPT (parcial → parte 2 → final, mesma conversa) | C1b | **INCONCLUSIVO** | K1, K2, K4 exatos; K3 deixado pendente pela própria sessão |
| C1b — Manus | C1b | **INCONCLUSIVO** | K1 OK; K2 numérico ≥ 40 dígitos; K3 e K4 abaixo da precisão combinada |

Uma sessão adicional com o mesmo modelo do produtor (Claude), provavelmente não
cega, foi feita só para inspeção informal e **não faz parte** deste registro por
não ser uma tentativa válida do protocolo.

## 2. Comparação por critério (sessões C1b)

| Critério | ChatGPT C1b | Manus C1b |
|---|---|---|
| **K1** — 16 órbitas, tamanhos, representantes | PASSOU (exato) | PASSOU (exato) |
| **K2** — 14 classes em q¹, classe a classe | **PASSOU (exato)**: R = 20 (011223, 011232, 011322), 25 (012123, 012132, 013122), 26 (012213, 012312, 013212), 29 (021123, 021132, 022113), 36 (021213, 021312) — igual à referência | PASSOU (numérico): diferença < 10⁻⁴⁰ das formas fechadas da referência |
| **K3** — classe dominante 012231 até q¹¹ | INCONCLUSIVO (pendente pela sessão) | INCONCLUSIVO por precisão: concorda com a referência em 37, 30, 23, 16, 10 dígitos (q⁷…q¹¹) |
| **K4** — p² das 16 classes; mínimo e onde | **PASSOU (exato)**: os 16 valores iguais à referência; mínimo 7/54 em 011232 e 012231 | INCONCLUSIVO: valores iguais à referência, mas reconhecidos com tolerância 10⁻⁸; resumo lista só uma das duas classes do mínimo (defeito de tolerância do código da sessão) |

**Divergências encontradas: nenhuma**, em tudo o que foi calculado pela definição.

## 3. Veredito pelo protocolo

- **C1b: INCONCLUSIVO** (o veredito exige K1–K4 na mesma sessão; K3 não fechou).
- Por critério: **K1, K2 e K4 confirmados de forma exata** por cálculo independente e
  cego (ChatGPT C1b). **K3 aberto.**

## 4. Observação sobre K3 (não muda o veredito)

Os valores brutos de g₇(q)/q⁷ calculados pelo ChatGPT (raiz PSD direta, 90 dígitos,
q = 10⁻² … 3·10⁻⁵) foram comparados com a série de referência
2/9 + (4/27)q + (14/27)q² − (88/243)q³ − (746/729)q⁴. O resíduo dividido por q⁵ tende
a uma constante (≈ 0,993 em todos os seis pontos). Se qualquer um dos cinco
coeficientes estivesse errado, essa razão divergiria quando q → 0.
**Isto é evidência numérica forte, mas não cumpre o critério K3** (exato ou 40
dígitos), e a análise foi feita pelo produtor sobre dados da sessão. Fica registrada
como observação, não como PASSOU.

## 5. Próximo passo

K3 continua aberto. Fechá-lo exige cálculo exato da série (em sessão nova,
pré-registrada como C1c, só para K3) ou a auditoria humana (Pacote A). Decisão do
autor.
