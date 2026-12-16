# Protocolo — Pacote C (conferência independente por computador)

Projeto PONTE_FOURIER — autor da ideia e do projeto: **Jayme Rodini Filho**
(ORCID 0009-0001-6018-1507). Protocolo escrito com Claude (Anthropic).
Data: 02/12/2026. Fixado **antes** de qualquer execução.

**Natureza:** conferência independente por computador, feita por uma sessão separada.
**Não é auditoria humana** e não substitui os Pacotes A e B.

---

## 1. Divisão

- **C1 (cego):** itens 2 e 3 do roteiro do `MAPA_DA_PROVA_L1.md` — classes e
  coeficientes exatos, recalculados do zero.
- **C2 (depois do C1):** item 7 — rodar os 7 scripts da prova num ambiente limpo
  com python-flint 0.9.0 e conferir as linhas `RESULTADO`. Fica separado do C1
  porque quem lê os scripts deixa de ser cego para os itens 2 e 3.

## 2. Regras de cegueira (C1)

- A sessão separada recebe **só** o arquivo `auditoria/PEDIDO_SESSAO_C.md`.
- Não recebe: este protocolo, o MAPA, o STATUS, os scripts, os resultados, nem a
  história do projeto.
- A sessão é aberta em **chat anônimo/incógnito** (sem memória e sem acesso a
  conversas anteriores) e **fora de qualquer projeto**.
- O pedido não contém os valores esperados nem diz qual classe é a dominante.

## 3. Valores de referência (congelados, tag `congela-L1-T6`)

| Item | Referência | Commit |
|---|---|---|
| 180 sequências; 16 órbitas (2 de tamanho 6, 14 de tamanho 12) | `scripts/L1_fraca_tabela_p2.py` (T1) | `e1ab2db` |
| 1º termo em q → 0, 15 classes | `scripts/L1_forte_tabela.py` | `9922e05` |
| Coeficientes até q¹¹ da classe dominante | `scripts/L1_ponta_forte.py` | `b6f7a82` |
| Coeficiente de p², 16 classes; mínimo 7/54 | `scripts/L1_fraca_tabela_p2.py` | `e1ab2db` |

## 4. Critérios (fixados agora)

- **K1 — Classes.** Mesmo conjunto de 16 representantes e mesmos tamanhos.
- **K2 — Ponta forte.** Para cada uma das 15 classes: mesmo expoente e coeficiente
  exato igual (igualdade simbólica) ao da referência.
- **K3 — Classe dominante.** Mesma classe com o maior expoente; coeficientes até q¹¹
  iguais aos da referência.
- **K4 — Ponta fraca.** Coeficiente de p² igual ao da referência nas 16 classes;
  mesmo mínimo e mesmas classes no mínimo; coeficiente de p¹ igual a zero se a
  referência diz zero.

**Rótulos do resultado (por critério):**
- **PASSOU (exato):** igualdade simbólica.
- **PASSOU (numérico):** a sessão só identificou o valor numericamente e ele bate em
  pelo menos 40 dígitos. Vale menos que o exato e fica registrado assim.
- **NÃO PASSOU:** qualquer divergência. Nesse caso: registrar no Git, investigar
  **qual lado** está errado, e **não** alterar os scripts congelados (correção, se
  houver, entra como arquivo novo e declarado).
- **INCONCLUSIVO:** a sessão não conseguiu calcular o item ou declarou ambiguidade.

**Veredito do C1:** PASSOU só se K1–K4 passarem (exato ou numérico).

## 5. Comparação

A comparação é feita **depois**, lado a lado, com a saída da sessão separada
(`auditoria/RESULTADO_PACOTE_C1.md`, guardada sem edição) e os valores de
referência acima. Divergência de convenção (ex.: outra escolha de representante)
é reportada como tal antes de qualquer conclusão.
