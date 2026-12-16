# HISTORICO — ligação entre esta cópia pública e o histórico original

Autor: Jayme Rodini Filho (ORCID 0009-0001-6018-1507)

## 1. O que é esta cópia

Este repositório público é uma **cópia do estado** do repositório de trabalho privado:
- v1.0.0 e v1.0.1: commit `d2776219d4b364b655466282646fa59294dd4e8f` (14/12/2026), exportado com
  `git archive`;
- **v1.0.2**: commit `2d71a70033ec13cccd43841e2bbe526b658df94b` (16/12/2026). Mudanças em relação
  à v1.0.1, conferidas com `git diff --name-status` (nenhum arquivo foi apagado):
  - alterados: `MAPA_DA_PROVA_L1.md`, `STATUS.md`;
  - novos: `experimentos/D1_diagonal_sqrtG/PROTOCOLO_D1.md`,
    `experimentos/D1_diagonal_sqrtG/d1_diagonal_sqrtG.py`,
    `resultados/D1_diagonal_sqrtG/relatorio_D1.txt`, `resultados/D1_diagonal_sqrtG/resumo_D1.json`,
    `verifica_tudo.py`.
  Nesta versão os arquivos públicos README.md, HISTORICO.md e CITATION.cff também foram atualizados.

- Foi deixado de fora **1 arquivo**: o rascunho do manuscrito (ainda não submetido).
- Nada mais foi alterado.
- O histórico completo não é publicado porque contém notas pessoais de contato com
  terceiros. Ele está guardado e pode ser entregue ao editor e aos revisores do
  artigo, se pedirem (como `git bundle`).

Os códigos de commit citados no manuscrito, no `STATUS.md`, no `MAPA_DA_PROVA_L1.md` e
nos logs de `reproducao/` (por exemplo `b6f7a82`, `af9630e`) são do histórico privado.

## 2. Os 7 scripts da prova são os mesmos dos commits originais

O Git identifica cada arquivo por um código próprio (blob id), que depende só do
conteúdo. O código abaixo é **o mesmo** em três lugares: no commit original de cada
script, no commit `d2776219` e nesta cópia pública. Ou seja, os scripts não mudaram.

| # | Script | Commit original | Blob id |
|---|---|---|---|
| 1 | scripts/L1_ponta_forte.py | b6f7a82 | 8e0a9dae0b59fa290eaca539abfd043462a827ae |
| 2 | scripts/L1_cauda_certificada.py | 783d194 | 8bfb4522a13c5c3eca442d38e0f96ef5eb1d5af8 |
| 3 | scripts/L1_fraca_tabela_p2.py | e1ab2db | a6769f7687dd9b012d980356b7a2f008f3bdf689 |
| 4 | scripts/L1_forte_tabela.py | 9922e05 | 14485dd721a3b98f8fcf5f52aca8402d1b189133 |
| 5 | scripts/L1_fraca_certificada.py | 899c022 | 8f33142002a86a90cb00e4553af2cf1e492b180f |
| 6 | scripts/L1_forte14_certificada.py | 67f354f | bb239505b70846388d0aae136b11010fa00cd5dc |
| 7 | scripts/L1_meio_certificado.py | 00de3f2 | cbfd4ea5d8158795fafdde535babffa70344875e |

Script suplementar (não faz parte da prova), desde a v1.0.2:

| — | Script | Commit original | Blob id |
|---|---|---|---|
| D1 | experimentos/D1_diagonal_sqrtG/d1_diagonal_sqrtG.py | b173d8a | af4fe48a1b4afe9cf406de1bdd1fba6aa5734e52 |

O `verifica_tudo.py` faz esta conferência automaticamente (`python verifica_tudo.py --integrity-only`).

Como conferir (na raiz desta cópia, depois de clonar):

```
git rev-parse HEAD:scripts/L1_ponta_forte.py
```

ou, direto no arquivo:

```
git hash-object scripts/L1_ponta_forte.py
```

(repetir para os outros 6 scripts).

## 3. Sobre o SHA-256 em reproducao/REPRODUCAO_L1.md

Os SHA-256 de `reproducao/REPRODUCAO_L1.md` foram medidos no Windows, com
`core.autocrlf=true` (fim de linha CRLF). Numa cópia com fim de linha LF (Linux, macOS,
GitHub) o SHA-256 dá outro valor, sem que o conteúdo tenha mudado. Para conferir que os
scripts são os mesmos, use o blob id da seção 2, que não depende do fim de linha.

---

## English summary

This public repository is a snapshot of the private working repository: commit
`d2776219d4b364b655466282646fa59294dd4e8f` (14 Dec 2026) for v1.0.0/v1.0.1, and commit
`2d71a70033ec13cccd43841e2bbe526b658df94b` (16 Dec 2026) for v1.0.2, which adds the supplementary
experiment D1 and `verifica_tudo.py`. One file was left out (the unsubmitted manuscript draft);
nothing else was changed. The full history is not public
because it contains personal notes about contacts with third parties; it is available to
the editor and referees on request (as a `git bundle`).

Commit ids cited in the manuscript and in the documents refer to that private history.
The seven proof scripts have the **same Git blob ids** (table in section 2) in their
original commits, in commit `d2776219` and in this snapshot, so they are byte-identical
(up to line-ending normalization). Check with `git rev-parse HEAD:<path>` or
`git hash-object <path>`. The SHA-256 values in `reproducao/REPRODUCAO_L1.md` were computed
on Windows CRLF checkouts and differ on LF checkouts; use the blob ids instead.
