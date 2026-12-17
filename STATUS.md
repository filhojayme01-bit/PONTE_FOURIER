# STATUS — PONTE_FOURIER

Autor da ideia e do projeto: **Jayme Rodini Filho** (ORCID 0009-0001-6018-1507)
Código e análises escritos com Claude (Anthropic).
Atualizado em: 17/12/2026 (v1.0.2, D1 e encerramento da frente). Antes: 16/12/2026 (repositório público com DOI). Versão de 14/12/2026: auditoria por pacotes, K3, E1/E1b, rascunho do artigo, reprodução em ambiente limpo.
Versão anterior: 02/12/2026 (consolidação após T6 + T6b).

---

## 0. Estado atual (quatro coisas separadas)

- **Lema 1 (d = 3, gaussiana, 1 cópia, PGM):** prova assistida por computador (Arb),
  registrada no Git e **aguardando auditoria independente**. Scripts congelados
  (tag `congela-L1-T6`).
- **Auditoria do Lema 1 (itens do `MAPA_DA_PROVA_L1.md`):**
  - item 1 (definição da Gram e fórmula da PGM): confirmado por **revisor humano**;
  - itens 2–3 (Pacote C): K1, K2, K4 e K3 confirmados de forma exata por **rota
    independente e cega com IA — não é auditoria humana**;
  - item 4 (Pacote A, análise complexa): **pendente de revisor humano**; seções 4.1 e 4.3
    do MAPA completadas após revisão externa por IA;
  - itens 5–6 (Pacote B, aritmética intervalar): **pendentes de revisor humano**;
  - item 7 (reprodução em ambiente limpo): **feito em 14/12/2026**, 7/7 scripts
    reproduzidos (seção 2b).
- **Medição ótima (T6 + T6b):** 405 pontos testados por piso/teto, sem
  contraexemplo — **teste numérico, não prova global, e ainda sem auditoria
  independente**. O T6/T6b não substitui nem valida a auditoria do Lema 1.
- **Extensão d = 4, 5 (E1 + E1b):** experimento **exploratório** pré-registrado,
  separado da prova. **Não é prova** (seção 2c).

Em todo este documento, "o natural é o pior caso" significa: **o arranjo natural dá
ao atacante a menor probabilidade de acerto** entre os arranjos comparados.

**Congelamento:** os scripts da prova do Lema 1 estão **congelados** a partir do
commit `8a0cb34` (tag `congela-L1-T6`). Nenhuma alteração neles até o fim da
auditoria; correções, se houver, entram como arquivos novos e declarados.
Conferido em 14/12/2026: os 7 scripts rodaram sem alteração (SHA-256 igual antes e
depois; ver `reproducao/REPRODUCAO_L1.md`).

---

## 1. Pergunta da frente

O ruído gaussiano usado na criptografia de reticulados coloca o atacante quântico
(amostragem de Fourier) na configuração **contígua** de frequências — a mesma que o
PNP_FRAME provou ser a de menor σ_min — e isso dá ao atacante a **menor probabilidade
de acerto**?

**Modelo de brinquedo:** 1 dimensão, relógio de N = 2d posições, segredo escondido
entre d candidatos contíguos, estado = gaussiana periodizada, atacante = medição PGM
(e, a partir do T6, também a medição ótima).
Matriz de Fourier parcial: a mesma do PNP_FRAME, sem o fator 1/√d
(conferido pelo autor: os 6 valores de σ_min batem, d = 3..8).

**Alcance:** a correspondência com o σ_min do PNP_FRAME é uma **ponte no modelo de
brinquedo**. Não é uma consequência demonstrada para o esquema criptográfico real.

---

## 2. Placar

| Teste | Pergunta | Resultado | Observação |
|---|---|---|---|
| T0 | A ponte existe no brinquedo? | PASSOU | Spearman variou entre máquinas por empates (corrigido do T1b em diante) |
| T1 | Ruído forte, 1 cópia | NÃO PASSOU | Falha de **precisão do double** (tolerância 1e-10 abaixo da precisão do método). Não versionado; descrito no cabeçalho do T1b |
| T1b | Idem, com 60 casas | PASSOU | d = 3, 4 exaustivo; d = 5..8 busca |
| T2 | Várias cópias (k = 1, 2, 4, 8) | NÃO PASSOU | **Contraexemplo real**: d = 6, σ = 6, k = 4 e 8 ("chave duplicada" / aliasing no sub-relógio {0, 4, 8}) |
| T2b | Pergunta NOVA: só arranjos admissíveis, sem quase-duplicação (nenhum par de segredos mais parecido que o pior par do natural) | PASSOU | Exclusão efetiva só em d = 6 e 8; d ≥ 5 é busca |
| T3 | Quais formatos de peso? (mapa) | PASSOU | H1 gaussiana, H2 e^(−α n^p), H3 controle platô-penhasco falha |
| T4 | H4: ρ = δ₂/δ₁ separa as falhas? | NÃO PASSOU | H4a OK (d = 3, 4); H4b OK em d = 3, FALHA em d = 4. O NÃO PASSOU vem da falha de H4b em d = 4, **não** da falta de associação: a associação foi forte nos dois d |
| L1 | Prova do caso de 1 cópia, gaussiana, d = 3 (PGM) | COMPLETO (prova assistida por computador) | Aguardando auditoria independente. Mapa: `MAPA_DA_PROVA_L1.md` |
| Repr. L1 | Reprodução numérica independente do Lema 1 | v1 NÃO PASSOU; v2 PASSOU | v1: falha do `mpmath.sqrtm` + acoplamento R2/R3. v2: conferência numérica em grade — **não** é certificado nem auditoria humana |
| T6 | Medição ótima (piso/teto, critérios S1–S4) | INCONCLUSIVO | 400/405 em S2, 0 contraexemplos, 5 em S4 (todos em q ≤ 1e-4; Newton não convergiu em 28 casos, G quase singular). De q = 1e-3 em diante piso = teto |
| T6b | Só os pontos q = 1e-5 e 1e-4 | PASSOU | Ajuste da medição: Newton amortecido próprio nas variáveis x_j = ln d_j, partindo da PGM (d_j = 1) — d_j são parâmetros da medição, não a dimensão d = 3 (cabeçalho de `scripts/t6b_medicao_otima_q_pequeno.py`). 30/30 em S2; controle C1 (q = 1e-3) OK. Critérios S1–S4 iguais ao T6 |
| C1 | Pacote C, recálculo cego (itens 2–3), 2 sessões de IA | NÃO PASSOU | Só a contagem de classes bateu; as duas sessões trocaram G por uma fórmula "circulante" falsa. Conferido pelo autor (`C1_confere_G.py`): G não é circulante |
| C1b | Idem + regra de conferir atalhos contra a definição | INCONCLUSIVO | K1, K2, K4 confirmados de forma exata; K3 (coeficientes q⁷–q¹¹ da classe dominante) ficou aberto |
| K3 | Protocolo pré-registrado, conferência cega e exata de q⁷–q¹¹ | PASSOU | Os 5 coeficientes bateram exatamente com o original. Rota independente e cega com IA — **não é auditoria humana**. Desvio anotado: arquivo original aberto antes do commit das saídas; sessão B3 extra (fora do número previsto) |
| Item 7 | Reprodução em ambiente limpo (7 scripts do Lema 1) | PASSOU | 7/7 reproduzidos; diferenças só nas linhas de tempo. Seção 2b |
| E1 | Extensão para d = 4, 5 (exploratório) | PASSOU (exploratório) | Portões d = 3 OK; ponta fraca exata passa em d = 4 e 5; grade numérica passa em d = 4. **Não é prova** |
| E1b | Ponta forte exata de d = 4, q até 1e-12 (exploratório) | PASSOU (exploratório) | Portão d = 3 OK; d = 4 passa. **Não é prova** |
| D1 | A PGM é a medição ótima para o arranjo natural? (d = 3, diagonal de √G) | PASSOU | Diagonal não constante nos 26 níveis testados; pelo critério de Sasaki, a PGM não é ótima nesses níveis. **Não faz parte da prova do Lema 1.** Commits `333c835`, `b173d8a` |

Commits conhecidos: T0 `a45ba08` · T2b `eb719c1` · T3 `af6c0c5` · T4 `35f915e` ·
Lema 1 `b6f7a82`, `783d194`, `9922e05`, `67f354f`, `e1ab2db`, `899c022`, `00de3f2` ·
reprodução numérica `5ef1d89`, `824c08a` · T6 `396d612` · T6b pré-registro `53e8664` ·
T6b resultado `0d6df1e` · STATUS T6+T6b `8a0cb34` · MAPA seção 4.3 `34afe8d` ·
K3 pré-registro `fa5509b` · K3 saídas `26fc967` · K3 comparação e MAPA `e6fe385` ·
E1 pré-registro `f843b3c` · E1 resultados `95c9d8c` · E1b `7c53ec8` ·
relatório E1 `fe27f81` · rascunho do artigo `fe19567` · item 7 `7e42b0f`
(os demais: `git log --oneline`).

---

## 2b. Reprodução em ambiente limpo (item 7, 14/12/2026)

- Ambiente conda novo `repro_l1`: Python 3.14.6, python-flint 0.9.0 (FLINT 3.6.0),
  mpmath 1.3.0, sympy 1.14.0 — as mesmas versões do ambiente onde a prova foi feita.
- Cópia limpa do repositório na tag `congela-L1-T6`; scripts rodados um por vez, na
  ordem dos commits.
- Resultado: **7/7 reproduzidos**, código 0, scripts inalterados, todos os números e
  arquivos `.json` iguais ao commit; só mudou a linha de tempo de 4 relatórios.
  Tempo total ≈ 343 s (Intel Core i5-13450HX, 15,7 GB).
- Desvio registrado: a 1ª tentativa falhou por falta do sympy no ambiente (o plano
  previa só python-flint e mpmath); instalada a mesma versão do ambiente original.
- Limite: mesma máquina, mesmas versões. **Não é auditoria humana.**
- Detalhes, SHA-256 dos scripts e logs: `reproducao/REPRODUCAO_L1.md`.

## 2c. Extensão d = 4, 5 (E1 + E1b, 10/12/2026)

- Decidida em 08/12/2026 pelo autor como **experimento separado e exploratório**,
  pré-registrado, sem alterar nada do Lema 1 (pasta `experimentos/E1_extensao_d`).
- Relatório: `experimentos/E1_extensao_d/RELATORIO_E1.md`.
- Desvio em relação à seção 8 de 02/12/2026 ("não fazer d = 4 antes da auditoria"):
  o E1 não é certificado nem prova, não cria segunda cadeia de certificados e não
  depende da auditoria; por isso foi feito como exploratório, declarado aqui.

## 2d. Repositório público (16/12/2026)

- GitHub: https://github.com/filhojayme01-bit/PONTE_FOURIER (público).
- Conteúdo: cópia do estado do commit privado `d2776219`, exportada com `git archive`, sem o
  rascunho do manuscrito; mais README.md, CITATION.cff, LICENSE (MIT para código, CC BY 4.0
  para o resto) e HISTORICO.md.
- O histórico privado não foi publicado (notas de contato com terceiros); pode ser entregue
  ao editor e aos revisores como `git bundle`.
- Os 7 scripts da prova têm o mesmo blob id do Git nos commits originais, em `d2776219` e na
  cópia pública (conferido em 16/12/2026; tabela em HISTORICO.md).
- Zenodo: v1.0.0 **falhou** (CITATION.cff com duas licenças; o Zenodo aceita uma) e não tem
  DOI. v1.0.1 (só o CITATION.cff corrigido) arquivada:
  - DOI da versão v1.0.1: **10.5281/zenodo.25290851**
  - DOI de todas as versões: 10.5281/zenodo.25290850
- v1.0.2 (16/12/2026): acrescenta o D1 e o `verifica_tudo.py`. DOI:
  **10.5281/zenodo.25296283**. A v1.0.1 fica como histórico.
- 17/12/2026: `verifica_tudo.py --integrity-only` na pasta pública: integridade 8/8 OK
  (só confere os arquivos, não refaz as contas).

---

## 3. O que vale (nos casos testados)

- **Lema 1 (d = 3, gaussiana, 1 cópia, PGM):** o arranjo natural tem probabilidade
  de acerto do atacante (com PGM) **estritamente menor** que a de cada uma das 15
  classes concorrentes, para todo σ > 0 — **por prova assistida por computador,
  aguardando auditoria independente**. Reproduzida em ambiente limpo (14/12/2026).
- **Medição ótima (d = 3, 1 cópia):** nos 405 pontos da grade testados (T6 + T6b),
  o arranjo natural apresentou a menor probabilidade de acerto do atacante (com
  medição ótima), sem contraexemplo. **Teste numérico, não prova global.**
- **d = 4, 5 (E1 + E1b, exploratório):** ponta fraca exata passa em d = 4 e 5; ponta
  forte exata e grade numérica passam em d = 4. **Não é prova.**
- **1 cópia, d = 3..8 (PGM):** nos testes realizados, o ruído gaussiano deu ao
  atacante a menor probabilidade de acerto entre os arranjos examinados (exaustivo
  em d = 3, 4; busca em d ≥ 5).
- **Várias cópias, entre os arranjos admissíveis segundo o critério do T2b**
  (sem quase-duplicação): nenhum contraexemplo encontrado.
- **Família e^(−α|f|^p):** nenhuma falha para p de 0,5 a 4, d = 3 e 4, k = 1,
  **nos pontos dentro do domínio declarado** (α·d^p ≤ 60; 84 pontos ficaram fora) (T3).
- **d = 2:** **provado** (à mão): com 2 segredos, o natural dá ao atacante a menor
  probabilidade de acerto para qualquer peso e qualquer k. A prova é a desigualdade
  do rearranjo ("mais forte contra o mais fraco" nas duplas de posições opostas).

## 4. O que caiu

- "O natural é o pior entre **todos** os arranjos com várias cópias" — **refutado** (T2).
- "Qualquer peso decrescente basta" — **falso** (exploratório + T3).
- "Qualquer peso log-côncavo basta" — **falso** (T3: 68 falhas entre os log-côncavos).
- "ρ sozinho separa as falhas" — **falso em d = 4** (T4).

## 5. Pistas (não confirmadas)

- Há **dois mecanismos de falha**: **platô** (ρ pequeno) e **penhasco** (τ = δ₃/δ₂
  grande). Leitura feita **depois** do T4, não pré-registrada.
- PF3 teve 0 falhas entre 157 perfis no T3, mas o teste usado completa com zeros
  e cria "penhasco artificial". É só uma pista.
- Medição ótima perto de q = 0: a margem da classe 012231 parece se comportar como
  (1/9)q⁷, cerca de **metade** da margem com PGM. Observação numérica, não provada.

## 6. Linguagem correta

- Usar: "nos testes realizados…", "entre os casos examinados…", "busca, não prova"
  (d ≥ 5), "teste numérico, não prova global" (medição ótima), "Lema 1 completo por
  prova assistida por computador, registrado no Git e aguardando auditoria
  independente", "menor probabilidade de acerto do atacante" (no lugar de "pior
  caso" sem explicação), "confirmado por cálculo independente e cego com IA — não é
  auditoria humana" (itens 2–3, K3), "exploratório, não é prova" (E1, E1b),
  "reproduzido em ambiente limpo" (item 7).
- **Não** usar: "o ruído gaussiano é o pior caso" sem qualificação; "ρ causa a falha";
  "Lema 1 validado/auditado"; "PGM globalmente certificada"; "medição ótima
  confirmada/provada"; "o T6 valida o Lema 1"; "a reprodução valida a prova";
  "resultado provado para d = 4".
- Isto **não** é resultado de segurança criptográfica: modelo 1D, d ≤ 8, Lema 1 só
  em d = 3.

## 7. Literatura relacionada (ingredientes conhecidos)

- Desigualdades de rearranjo para Fourier: Hardy–Littlewood, Montgomery (1976),
  Donoho–Stark, Jaming (2011).
- Super-resolução / σ_min de Vandermonde com nós agrupados: Moitra; Batenkov et al.;
  Kunis–Nagel; Li & Liao.
- PGM no problema do subgrupo escondido / deslocamento escondido: Bacon, Childs,
  van Dam; Montanaro (limites via Gram).
- A ligação completa (ruído gaussiano → bloco contíguo → menor acerto do atacante
  medido pelo σ_min do PNP_FRAME) **não foi encontrada** na busca feita; isso não
  prova que seja nova.

## 8. Próximos passos (histórico até 14/12/2026; frente encerrada em 16/12/2026)

**Decisão de 16/12/2026: frente encerrada.** Não haverá submissão a revista nem novos
contatos com revisores. O calendário abaixo está cancelado e fica só como histórico.
O Lema 1 continua **aguardando auditoria independente**.

Sequência fixada em 02/12/2026:

1. **Consolidar** — feito (02/12/2026).
2. **Congelar** — feito (tag `congela-L1-T6`).
3. **Auditar o Lema 1** — em andamento: item 1 (humano), itens 2–3 (IA cega) e
   item 7 (reprodução) feitos; item 4 (Pacote A) e itens 5–6 (Pacote B) aguardando
   revisores humanos.
4. **Testar a viabilidade** de uma prova intervalar da medição ótima — teste
   pré-registrado, 1 classe, 1 intervalo de q longe de zero. (Em espera.)
5. **Só então decidir** se vale tentar o certificado global da medição ótima.

Decisão de 10/12/2026: como os revisores humanos não respondem, submeter o Lema 1
a revista com revisão por pares (alvo: *Experimental Mathematics*), com declaração
transparente do uso de IA. Rascunho em `ARTIGO_RASCUNHO.md`.

Calendário:
- 16/12/2026: lembrete ao revisor do Pacote A;
- 18/12/2026: lembrete ao revisor do Pacote B;
- 23/12/2026: decisão — sem resposta, submeter assim mesmo;
- repositório público com DOI: **feito em 16/12/2026** (seção 2d);
- tabela de reprodutibilidade no artigo: feita (seção 6b do rascunho).

**Não fazer antes da auditoria do Lema 1:** certificado da medição ótima, outra
família de ruído, T5 (mapa 2D ρ, τ — em espera), prova de d = 4. Motivo: não acumular
uma segunda cadeia complexa de certificados enquanto a primeira aguarda auditoria.
(O E1/E1b exploratório está declarado na seção 2c.)

## 9. Regras de trabalho da frente

- Critério fixado **antes** de rodar; mudanças de pergunta declaradas por escrito.
- Falhas ficam registradas no Git (nada é apagado ou "ajeitado").
- Casos limítrofes confirmados em 50–60 casas decimais.
- Contas exploratórias ficam separadas e marcadas como **não pré-registradas**
  (`resultados/T3_exploratorio/`) ou **exploratórias** (`experimentos/`).
- Scripts da prova do Lema 1 congelados (ver seção 0).
- Descrição de método no STATUS só com as palavras do cabeçalho do script ou do
  pré-registro.
- Nome de revisor só entra em material público com autorização dele.
- Conferência por IA: a sessão recebe só os materiais do protocolo, sem narrativa
  nem resultados esperados; sessões sem memória.

---

## 10. Registro cronológico do Lema 1 (notas originais, mantidas)

- L1 ponta forte (q em (0,1/4], sigma2 >= 15.9): PROVADO (Arb, C1..C7). L1 completo: falta ponta fraca e trecho do meio.
- L1 ponta fraca: g = (7/54)p2 + O(p3) = (7/96)(w0-w3)2 + O(Delta3); p = exp(-pi/sigma2). 15 concorrentes com coef p2 > 0, nenhuma empatada. NAO certificada: falta analiticidade e cota do resto.
- L1 ponta forte, tabela: 15 concorrentes com 1o termo > 0 (14 em q1, min (2/9)(sqrt20-4); dominante (0,1,2,2,3,1) em q7, ja certificada). Faltam as 14 certificacoes.
- L1 ponta fraca: PROVADA para as 15 classes, q em [0.87648, 1) (p em (0,1/8], Arb, F1..F6).
- L1 ponta forte: PROVADA para as 15 classes ((0,1,2,2,3,1) em (0,1/4]; demais 14 em (0,1/5]). Falta so' o trecho do meio [1/5; 0.87648].
- LEMA 1 COMPLETO (prova assistida por computador, Arb): para d=3, gaussiana, 1 copia, o arranjo natural e' o pior caso estrito contra as 15 classes, para todo sigma > 0. Commits b6f7a82, 783d194, 9922e05, 67f354f, e1ab2db, 899c022, 00de3f2.
- Lema 1 completo por prova assistida por computador, registrado no Git e aguardando auditoria independente. Mapa: MAPA_DA_PROVA_L1.md.
- Auditoria: pergunta pontual (Gram e formula da PGM) enviada a revisor humano (UFMG) em 01/12/2026. Se nao houver resposta ate ~15/12, proximo contato: outro professor da UFMG.
- 01/12/2026: Item 1 do roteiro (Gram e PGM) confirmado por revisor humano (UFMG, por e-mail). Ressalva: o conjunto nao e ciclico completo, entao a PGM nao e automaticamente a medicao otima - ja declarado na secao 8 do MAPA. Itens 2 a 7 seguem sem auditoria humana; conferencia numerica independente em 5ef1d89 e 824c08a. Decisao: caminho B (so testes numericos pre-registrados; tudo que depende do Lema 1 e condicional).
- 01/12/2026: T6 (INCONCLUSIVO, 400/405) + T6b (PASSOU, 30/30): com medicao otima, o natural segue o pior caso nos 405 pontos testados. Observacao numerica: margem otima da classe 012231 perto de q=0 parece (1/9)q7, metade da PGM. Teste, nao prova.
- 02/12/2026: nota de redacao. Nas notas acima, "pior caso" = menor probabilidade de acerto do atacante (secao 0). O T6/T6b nao depende logicamente dos itens 2-7 do Lema 1; a palavra "condicional" da nota de 01/12 vale para o que usa o Lema 1, nao para o T6/T6b.
- 02/12/2026: auditoria dividida em pacotes: C (recalculo independente por computador, itens 2-3), A (item 4, analise complexa, revisor humano), B (itens 5-6, aritmetica intervalar, revisor humano). C1 cego (2 sessoes de IA): NAO PASSOU (G trocada por formula circulante falsa). C1b: INCONCLUSIVO (K1, K2, K4 exatos; K3 aberto).
- 02/12/2026: primeiro contato do Pacote A enviado a revisor humano (UFMG).
- 04/12/2026: revisao externa por IA apontou o caso da inversa (G + e2 I)^-1 em q = 0 na secao 4.1 do MAPA; secao completada. Secao 4.3 (serie binomial, ponta fraca) escrita por extenso (34afe8d). Scripts e resultados inalterados.
- 04/12/2026: K3 pre-registrado (fa5509b) e fechado: q7..q11 da classe dominante iguais aos originais de forma exata (26fc967, e6fe385). Confirmado por rota independente e cega com IA - nao e auditoria humana.
- 10/12/2026: E1 + E1b (d = 4, 5) exploratorios, pre-registrados, fora da prova (f843b3c, 95c9d8c, 7c53ec8, fe27f81). Nao e prova.
- 10/12/2026: decisao de submeter a Experimental Mathematics para ter revisao humana por pares, com declaracao transparente do uso de IA.
- 14/12/2026: rascunho do artigo no Git (fe19567). Item 7 do MAPA: reproducao em ambiente limpo, 7/7 scripts reproduzidos, diferencas so na linha de tempo (7e42b0f; reproducao/REPRODUCAO_L1.md).
- 16/12/2026: repositorio publico (GitHub filhojayme01-bit/PONTE_FOURIER), copia de d2776219 sem o rascunho do artigo; blob ids dos 7 scripts conferidos. Zenodo: v1.0.0 falhou (licenca dupla no CITATION.cff); v1.0.1 DOI 10.5281/zenodo.25290851 (todas as versoes: 10.5281/zenodo.25290850).
- 17/12/2026: STATUS atualizado com a v1.0.2 (DOI 10.5281/zenodo.25296283), o D1 e o encerramento da frente (decisao de 16/12/2026).
