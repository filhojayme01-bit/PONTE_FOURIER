# Reprodução do Lema 1 em ambiente limpo (item 7 do MAPA_DA_PROVA_L1)

Autor: Jayme Rodini Filho (ORCID 0009-0001-6018-1507)
Data da execução: 14/12/2026
Projeto: PONTE_FOURIER

## 1. Objetivo

Verificar se os 7 scripts congelados do Lema 1 (d = 3, gaussiana, 1 cópia) rodam do zero
num ambiente conda novo, a partir da tag congelada, e se produzem os mesmos resultados
registrados no Git. Os scripts NÃO foram alterados.

## 2. Ambiente

| Item | Valor |
|---|---|
| Sistema | Windows (cmd / Miniconda) |
| Processador | 13th Gen Intel(R) Core(TM) i5-13450HX |
| Memória | 15,7 GB |
| Ambiente conda | `repro_l1` (criado do zero em 14/12/2026) |
| Python | 3.14.6 |
| python-flint | 0.9.0 |
| FLINT | 3.6.0 |
| mpmath | 1.3.0 |
| sympy | 1.14.0 (usado só no script 1) |

As versões são as mesmas do ambiente `base`, onde a prova foi produzida.

Pacotes por script:
- scripts 1, 3, 4: mpmath (o script 1 também usa sympy);
- scripts 2, 5, 6, 7 (certificados): python-flint (`arb`, `acb`, `acb_series`, `ctx`; aritmética de bolas Arb).
Todos também usam só a biblioteca padrão do Python (`fractions`, `itertools`, `math`, `json` etc.).

## 3. Procedimento

1. Cópia limpa por `git clone` da pasta original para `C:\Users\filho\REPRO_L1`.
2. `git checkout congela-L1-T6` (HEAD = af9630e). Os 7 commits da prova estão dentro da tag
   (conferido com `git log --oneline congela-L1-T6`).
3. Cada script rodado UM POR VEZ, na raiz da cópia, pelo executor `roda_cronometrado.py`
   (ferramenta nova, fora da cópia; não altera os scripts). O executor:
   - confere o SHA-256 do script antes e depois;
   - mede o tempo de relógio;
   - guarda a saída completa num log;
   - compara `resultados/` com o commit (`git status --porcelain`).
4. Para cada arquivo de `resultados/` que saiu diferente do commit, a diferença foi
   conferida com `git diff`.

## 4. Resultados

Ordem de execução = ordem histórica dos commits.

| # | Commit | Script | SHA-256 do script (início) | Código | Tempo (s) | Saídas vs. commit | RESULTADO |
|---|---|---|---|---|---|---|---|
| 1 | b6f7a82 | L1_ponta_forte.py | 1f4c5d9f…5ee987 | 0 | 5,98 | idênticas | expansão exata validada (g₇ = 2/9, g₈ = 4/27) |
| 2 | 783d194 | L1_cauda_certificada.py | b27e87eb…6a13 | 0 | 83,62 | só a linha `tempo:` | ponta forte fechada, g > 0 em (0, 1/4], C1–C7 |
| 3 | e1ab2db | L1_fraca_tabela_p2.py | 4ffcabea…aea4 | 0 | 6,27 / 6,24 | só a linha `tempo:` | tabela p² OK, mín. 7/54, nenhuma empatada |
| 4 | 9922e05 | L1_forte_tabela.py | c84c3a8e…b4b4 | 0 | 0,16 | idênticas | tabela assintótica ponta forte OK |
| 5 | 899c022 | L1_fraca_certificada.py | 097e8766…5b39 | 0 | 3,83 | idênticas | ponta fraca fechada, q ∈ [0,876480; 1), F1–F6 |
| 6 | 67f354f | L1_forte14_certificada.py | 551d464d…9059 | 0 | 225,02 | só a linha `tempo:` | ponta forte fechada p/ 14 classes, menor q0 = 0,2, C1–C7 e F3 |
| 7 | 00de3f2 | L1_meio_certificado.py | 54b74230…b272 | 0 | 18,09 | só a linha `tempo:` | trecho do meio fechado em [1/5; 0,8765] → **Lema 1 completo** |

SHA-256 completos dos scripts:

```
1f4c5d9fda73ce7561e7f3dc4c8d33b5bd7be37d080b50c0abbc5f791a5ee987  scripts/L1_ponta_forte.py
b27e87eb0f255a2f794823e9247c139eb17af3aa1988bf51f8dd3920598a6a13  scripts/L1_cauda_certificada.py
4ffcabeac774bf965ac8478584ce89fd3dcbad2ef70fb6354a3c8c2cd171aea4  scripts/L1_fraca_tabela_p2.py
c84c3a8e9a0f360e1a27ac3b559660c1b3da86e7f24d1bfaff177b2ba9f3b4b4  scripts/L1_forte_tabela.py
097e87660ccdd38cf0df689172533791a78d63d74ec61b970b36cba051235b39  scripts/L1_fraca_certificada.py
551d464dd831a6a73a8948a9dc1673dc649a49e277bf9e5d6051a6884a739059  scripts/L1_forte14_certificada.py
54b74230a366b8b0771950a093a1dbc56bbf38cbe027d7ad164a557c1520b272  scripts/L1_meio_certificado.py
```

Em todos os 7: código de saída 0 e script inalterado (SHA-256 igual antes e depois).
Tempo total (uma execução de cada): cerca de 343 s.

Diferenças encontradas (`git diff`), todas apenas no tempo gravado no relatório:

| Arquivo | Commit | Reprodução |
|---|---|---|
| resultados/L1_cauda/relatorio.txt | tempo: 85.8 s | tempo: 83.5 s |
| resultados/L1_fraca/tabela_p2.txt | tempo: 6.5 s | tempo: 6.1 s |
| resultados/L1_forte/relatorio_forte14.txt | tempo: 227.1 s | tempo: 224.9 s |
| resultados/L1_meio/relatorio_meio.txt | tempo: 18.9 s | tempo: 18.0 s |

Nenhum número da prova mudou. Todos os arquivos `.json` e os demais arquivos de resultado
saíram idênticos ao commit (comparação do Git, após a normalização de fim de linha).

**Conclusão: 7 de 7 scripts reproduzidos em ambiente limpo.**

## 5. Desvios e observações (registro honesto)

- D1. A 1ª tentativa do script 1 falhou (código 1, `ModuleNotFoundError: sympy`): o plano
  inicial previa só python-flint e mpmath. Foi instalado `sympy==1.14.0` (mesma versão do
  `base`), sem trocar o mpmath (conferido: 1.3.0). A tentativa ficou registrada na tabela
  do executor.
- D2. O script 3 foi executado duas vezes (11:50:19 e 11:51:09), com o mesmo resultado e
  tempos de 6,27 s e 6,24 s.
- D3. A coluna `n_resultados_diferentes` da tabela do executor é acumulada desde a cópia
  (conta também os arquivos já regravados por scripts anteriores). Por isso cada arquivo
  foi conferido com `git diff` (seção 4).
- D4. O executor define `PYTHONIOENCODING=utf-8` para o script filho (evita erro de
  impressão de símbolos no Windows quando a saída vai para um log). Isso não afeta as contas.
- D5. No script 1, a coluna `resultado` da tabela também capturou a linha "Arquivos em:
  ...resultados...", porque a busca por "RESULTADO" ignora maiúsculas/minúsculas. Defeito
  só de exibição; a linha RESULTADO correta está presente.

## 6. Limites

- Isto mostra que os scripts reproduzem os mesmos resultados num ambiente NOVO, na MESMA
  máquina e com as MESMAS versões. Não testa outra máquina, outro sistema operacional nem
  outras versões de python-flint/FLINT.
- NÃO é auditoria humana da prova. O Lema 1 continua: "completo por prova assistida por
  computador, registrado no Git e aguardando auditoria independente".

## 7. Como repetir

```
conda create -n repro_l1 python=3.14.6 -y
conda activate repro_l1
pip install python-flint==0.9.0 mpmath==1.3.0 sympy==1.14.0
git clone <repositorio> REPRO_L1
cd REPRO_L1
git checkout congela-L1-T6
python <caminho>\roda_cronometrado.py scripts\L1_ponta_forte.py
(repetir para os outros 6 scripts, na ordem da tabela da seção 4)
```

Arquivos desta reprodução (nesta pasta `reproducao/`):
- `roda_cronometrado.py` (executor; SHA-256 b4d9fef6cee61370cfeac2308edaae3addd636ec4c146429627fbee487b65339);
- `logs/` (log completo e resumo JSON de cada execução, e `tabela_repro.csv`).

## 8. Tabela para o artigo (inglês)

| Step | Script | Library | Exit | Wall time (s) | Outputs vs. archived |
|---|---|---|---|---|---|
| 1 | L1_ponta_forte.py | mpmath, SymPy | 0 | 6.0 | identical |
| 2 | L1_cauda_certificada.py | python-flint (Arb) | 0 | 83.6 | identical except timing line |
| 3 | L1_fraca_tabela_p2.py | mpmath | 0 | 6.3 | identical except timing line |
| 4 | L1_forte_tabela.py | mpmath | 0 | 0.2 | identical |
| 5 | L1_fraca_certificada.py | python-flint (Arb) | 0 | 3.8 | identical |
| 6 | L1_forte14_certificada.py | python-flint (Arb) | 0 | 225.0 | identical except timing line |
| 7 | L1_meio_certificado.py | python-flint (Arb) | 0 | 18.1 | identical except timing line |

Environment: fresh conda environment, Python 3.14.6, python-flint 0.9.0 (FLINT 3.6.0),
mpmath 1.3.0, SymPy 1.14.0; Intel Core i5-13450HX, 15.7 GB RAM, Windows. Repository at tag
`congela-L1-T6`. Total wall time ≈ 343 s.
