# PONTE_FOURIER — Lemma 1

**A rearrangement inequality for the pretty good measurement: d = 3 states on N = 6 frequencies (computer-assisted proof)**

Author: **Jayme Rodini Filho** — independent researcher, Curitiba, Brazil
ORCID: [0009-0001-6018-1507](https://orcid.org/0009-0001-6018-1507) · contact: jayme@logosphotonics.com.br

---

## Status

Lemma 1 is **complete by computer-assisted proof, archived, and awaiting independent audit**.
It has not been independently validated. A manuscript is in preparation for peer review.

## Statement (Lemma 1)

Three equiprobable pure states (d = 3) are encoded on N = 6 Fourier frequencies with
periodized Gaussian noise weights. Among all 180 arrangements of these weights
(16 dihedral classes), the natural (symmetric, decreasing) arrangement **strictly minimizes**
the success probability of the pretty good measurement (PGM), for every noise level σ > 0.

The proof has three regions:

| Region | Method | Script |
|---|---|---|
| strong noise, q ∈ (0, 1/4] or (0, 1/5] | exact series + Rouché/analyticity + Arb tail bounds | `L1_ponta_forte.py`, `L1_cauda_certificada.py`, `L1_forte_tabela.py`, `L1_forte14_certificada.py` |
| weak noise, q ∈ [0.87648, 1) | exact p² coefficients + binomial series + Arb bounds | `L1_fraca_tabela_p2.py`, `L1_fraca_certificada.py` |
| middle, q ∈ [1/5, 0.8765] | certified ball arithmetic (Arb), Krawczyk | `L1_meio_certificado.py` |

The full roadmap of the proof is in `MAPA_DA_PROVA_L1.md` (Portuguese).

## Scope

This is a mathematical result about one copy and the PGM in a one-dimensional toy model.
It is **not** a cryptographic security claim. Results for d = 4, 5 (`experimentos/E1_extensao_d`)
are exploratory and are **not** proofs.

## Reproduce

Requirements: Python 3.14, python-flint 0.9.0 (FLINT 3.6.0), mpmath 1.3.0, SymPy 1.14.0.

```
conda create -n repro_l1 python=3.14.6 -y
conda activate repro_l1
pip install python-flint==0.9.0 mpmath==1.3.0 sympy==1.14.0
```

Run the seven scripts one at a time, from the repository root, in this order:

| # | Script | Expected last line (begins with) | Time* |
|---|---|---|---|
| 1 | `python scripts/L1_ponta_forte.py` | `RESULTADO: EXPANSAO EXATA VALIDADA` | 6 s |
| 2 | `python scripts/L1_cauda_certificada.py` | `RESULTADO: L1 ponta forte FECHADO` | 84 s |
| 3 | `python scripts/L1_fraca_tabela_p2.py` | `RESULTADO: tabela p^2 OK` | 6 s |
| 4 | `python scripts/L1_forte_tabela.py` | `RESULTADO: tabela assintotica ponta forte OK` | < 1 s |
| 5 | `python scripts/L1_fraca_certificada.py` | `RESULTADO: ponta fraca FECHADA` | 4 s |
| 6 | `python scripts/L1_forte14_certificada.py` | `RESULTADO: ponta forte FECHADA para as 14 classes` | 225 s |
| 7 | `python scripts/L1_meio_certificado.py` | `RESULTADO: trecho do meio FECHADO ... LEMA 1 COMPLETO` | 18 s |

\*Intel Core i5-13450HX, Windows. Total ≈ 6 minutes.

A clean-environment reproduction (7/7 reproduced; only timing lines differ) is documented in
`reproducao/REPRODUCAO_L1.md`, with logs.

**One-command check for referees.** `verifica_tudo.py` (repository root) checks that the proof
scripts are byte-identical to the archived versions (Git blob ids, no git needed), runs the seven
scripts in order and compares each final `RESULTADO:` line with the archived one, and then runs the
supplementary experiment D1. The scripts overwrite `resultados/`, so use a fresh copy.

```
python verifica_tudo.py                    (about 6 minutes)
python verifica_tudo.py --integrity-only   (a few seconds)
```

## Supplementary result D1 (not part of the proof)

The PGM is **not** the optimal measurement for this ensemble. For the natural arrangement, the
diagonal of √G is not constant at each of 26 tested noise levels (certified with Arb ball
arithmetic, pre-registered protocol). By the criterion of Sasaki et al. (Phys. Rev. A 58, 146
(1998); see Mochon, Phys. Rev. A 73, 032328 (2006)), the PGM is therefore not optimal at these
levels. Protocol, script and results: `experimentos/D1_diagonal_sqrtG/`,
`resultados/D1_diagonal_sqrtG/`.

## Integrity

This public repository is a snapshot of a private working repository. The seven proof
scripts are byte-identical (same Git blob ids) to the versions in the original commits
cited in the manuscript. See `HISTORICO.md` for the table and the commands to check it.

## Repository layout

| Folder / file | Content |
|---|---|
| `scripts/` | all scripts (Lemma 1 and earlier tests T0–T6b) |
| `resultados/` | archived outputs |
| `auditoria/` | pre-registered audit protocols and blind recomputations (including failed and inconclusive attempts) |
| `experimentos/` | pre-registered experiments: E1, E1b (d = 4, 5; exploratory) and D1 (diagonal of √G) |
| `reproducao/` | clean-environment reproduction (item 7 of the roadmap) |
| `MAPA_DA_PROVA_L1.md` | roadmap of the proof |
| `STATUS.md` | full status: what holds, what failed, what is open |
| `HISTORICO.md` | link between this snapshot and the original commits |
| `verifica_tudo.py` | one-command integrity check and full rerun, for referees |

Working documents are in Portuguese; the manuscript is in English.

## Use of AI

Claude (Anthropic) acted as **copilot**: it wrote the verification scripts and drafted
documentation under the author's direction. The idea, the direction of the work and all
decisions are the author's. Exact coefficients were independently recomputed in blind
sessions of ChatGPT (OpenAI), Gemini (Google) and Manus; all attempts, including failed
and inconclusive ones, are archived in `auditoria/`. No AI tool is an author; the author
takes full responsibility for the content.

## License

Code: MIT. Text, data and results: CC BY 4.0. See `LICENSE`.

## Citation

See `CITATION.cff`. Zenodo DOI (all versions, always resolves to the latest): 10.5281/zenodo.25290850.

---

### Resumo em português

Prova assistida por computador do Lema 1 (d = 3 estados em N = 6 frequências, ruído
gaussiano periodizado, medição PGM): o arranjo natural dá ao atacante a menor
probabilidade de acerto, estritamente, para todo σ > 0. Prova completa, registrada e
**aguardando auditoria independente**. Não é afirmação de segurança criptográfica.
Autor: Jayme Rodini Filho (ORCID 0009-0001-6018-1507), com o Claude (Anthropic) como copiloto.
