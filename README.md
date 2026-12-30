# A temporal benchmark of via-align for remote homology detection

How well does a learned protein structure search find distant relatives among structures released after it was developed? This repository holds the code, domain lists and result tables of a benchmark that compares [via-align](https://github.com/anthropics/via-align) v0.3.1 with ten other tools: DaliLite, Foldseek, LoL-align, US-align, GTalign, Reseek, TM-Vec, FoldExplorer, Progres and pLM-BLAST.

The raw outputs of the tools are on Zenodo: https://doi.org/10.5281/zenodo.25665321

## Main results
All values are at a 0.5% false-positive rate unless stated.

- **Later proteins against each other (Test 1, 1,708 domains).** via-align search found 64.5% of the pairs that share an ECOD homology group but differ in family code. LoL-align found 45.0%. The lead of 19.5 points falls to 10.4 when every homology group has equal weight.
- **Later proteins against known ones (Test 2, 800 queries, 2,070 targets).** In groups with 1 to 36 known members, via-align search found 79.5% on average, 8.1 to 13.7 points more than four aligners. With one target per group, the lead over LoL-align falls to 5.8 points.
- **Hit lists.** Among the first 2,764 hits of each tool, 75.5% were confirmed relatives for via-align search and 59.7% for Foldseek. At 800 hits the difference was inconclusive, and Foldseek covered more queries.
- **Pairwise alignment.** The via-align aligner was 4.3 points ahead of DaliLite and behind LoL-align. Its difference from Foldseek was inconclusive.

## Read before you use the numbers
- "Released later" does not mean "unseen". The tool was fitted partly on predicted models whose list is not public, so overlap with its training data cannot be excluded.
- Every Test 1 domain belongs to a homology group that already had a known structure, so this is not a test on new folds.
- More than half of the Test 1 pairs involve a domain that ECOD has not assigned to a family. `results_v1/sensitivity/` holds the results without them.
- Four homology groups hold two thirds of the Test 1 pairs.
- Test 2 reuses queries of Test 1. It is a planned follow-up, not an independent confirmation.
- The LoL-align ranking used here was chosen after seeing the results. It is the one that favours LoL-align.

## Quick start
Rebuild the Test 2 tables from stored scores, without running any alignment tool. You need Linux or WSL, Python with numpy and pandas, 16 GB of memory, 2 GB of disk, and `test2_scores.tar.gz` from Zenodo.

```bash
git clone https://github.com/damitheswitch/via-align-benchmark
export REPO=$PWD/via-align-benchmark
export DATA=/absolute/path/to/folder_with_test2_scores
PYTHON=python bash "$REPO/scripts/reproduce_test2.sh" "$DATA" "$HOME/bench_test2"
```

The script compares every rebuilt table with the one in this repository. `REPRODUCE.md` covers the full environment, the Test 1 tables, the figures, and what cannot be rebuilt.

## Where to find things
| Path | Contents |
|---|---|
| `results_v1/` | Tables of Test 1 and the smaller suites. `CONFIGURATIONS.tsv` explains every row label: version, mode, score and cut-off |
| `results/confirmation/new_vs_known_r1/` | Test 2: protocol written before scoring, amendments, scripts and tables, including the embedding tools |
| `results/confirmation/review_checks_r1/`, `review_checks_r2/` | Exploratory follow-up checks |
| `results/confirmation/flag_audit_r1/` | The exact settings of every tool, and why |
| `results/confirmation/b2_provenance_audit_r1/` | Which run made which file, and known limits |
| `data/` | Domain tables, circular-permutation pairs, checksums of inputs that are not redistributed |
| `scripts/` | Build the sets, run the tools, analyse, draw the figures |
| `analysis/` | Domain cutting and its independent check, engine runs, embedding tools, shuffled-name controls |

## Test sets
The folders and tables use these short names.

| Name | What it holds | Size |
|---|---|---|
| B2 (Test 1) | ECOD v296 domains from PDB entries released after the tool's documented ECOD development snapshot | 1,708 domains, 18,433 hard pairs |
| N (Test 2) | 800 of the B2 domains searched against domains from entries released up to that snapshot | 2,070 targets, 451 homology groups |
| B | 2026 entries only; 435 of its domains are also in B2 | 442 domains, 1,326 hard pairs |
| H | B2 under other run settings, one-hop help, sequence baselines | |
| A | SCOPe40, seen during development, for reference only | |
| C, C2, C3 | Low-confidence tails and loops | |
| D1 | Circular permutations and controls | 92 + 37 pairs |
| D2, F | Whether a result changes with the other structures in the run | |
| E | Rotation, symmetry, reversed helical chains | |
| G | Alignment accuracy on MALIDUP and MALISAM | 350 pairs |

A *hard pair* shares an ECOD homology group and has different family codes, including unassigned codes.

The final B2 and B files are made by `analysis/corrected_holdout/cut.py` and checked by `verify.py` in the same folder. `scripts/suiteB/04_extract_domains.py` and `scripts/suiteB2/build.sh` made earlier sets that cut some domains at the wrong residues. They are kept as a record only; no reported result uses those sets.

## Citation and licence
Please cite the dataset; `CITATION.cff` has the details.

Code is under the MIT licence (`LICENSE`). Tables, raw outputs, domain lists, figures and text are under CC BY 4.0 (`LICENSE-CC-BY-4.0.txt`). Third-party data are covered by neither and are mostly not included; `DATA_SOURCES.md` lists each source, its terms and how to fetch it.

AI tools helped with the design, code, analysis, figures, writing and review.

Contact: Imad Charradi, School of Artificial Intelligence, Xidian University ([ORCID](https://orcid.org/0009-0006-3334-6157)).
