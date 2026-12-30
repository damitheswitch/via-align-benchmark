# Tool-flag audit

2026-12-25. Our commands: `analysis/corrected_holdout/runner.sh`, `scripts/run_gtalign.sh`, `scripts/dali_pairs.sh`. Scope: Suites B and B2. Recall is for hard pairs on B2, pooled, at 0.5% FPR unless stated.

| Tool | Ours | Authors' script | Verdict |
|---|---|---|---|
| LoL-align | `--alignment-type 3`, mode 1 | mode 0 on SCOPe [1] | **FAIL, B2 rerun done** |
| Foldseek iterative | `--num-iterations 3` | README recommends 0 [2] | **FAIL, measured** |
| Foldseek TM mode | ranked by `evalue`, labelled "TM, longer" | `evalue` is the mean of the two TM-scores [2] | **FAIL, wrong label or column** |
| Reseek | 2.6, `-verysensitive -evalue 1e9`, ranked by AQ | ranked by E-value [3]; since 3.0, P-value with `-stats` [4] | **FAIL, outdated and not the authors' ranking** |
| GTalign | `--speed=1 --pre-score=0` | `--speed=0` or 9 or 13, always with `--add-search-by-ss` [5] | **Setting harmless, sentence wrong** |
| Foldseek default | exhaustive, `-e inf`, bits | `-s 9.5 --max-seqs 2000 -e 10` [6] | PASS. Ours aligns every pair, so it cannot miss one at the prefilter |
| US-align | defaults, `-outfmt 2`, smaller TM | TM-align at defaults, query TM [6] | PASS. Our choice is the stronger one here (35.0% against 28.6% for the larger TM) |
| DaliLite | `--oneway` in both directions, best Z | symmetric default [6] | PASS. Same pairs covered. The -O2 build is already disclosed |
| VIA search and aligner | defaults; `--exhaustive --min-z off` | README [7] | PASS. The aligner has no adjusting step, as the paper says |

The [6] scripts are the Foldseek group's, not Holm's or Zhang's own.

## What each failure changes

**Foldseek iterative.** With 0, recall is 43.9% against 41.2% (+2.7, CI 0.8 to 4.4); at 0.434%, 42.7% against 40.0%. Mean over H-groups: no clear change (+1.5, CI -1.3 to 3.7).
- It ties LoL-align pooled at 0.434% (42.7% against 42.6%). **"The best other tool was LoL-align" no longer holds pooled.** Over H-groups LoL-align is still ahead by 5.7 (CI 1.5 to 10.9).
- VIA search still leads it by 20.6 (CI 13.0 to 29.7).
- With one-hop help, 0 is weaker than 3 (45.8% against 52.9%), so keep 3 rounds as the hardest test there. Report both.

**Foldseek TM mode.** On 5,124 rows `evalue` matches neither TM-score; the README and source define it as their mean. Either relabel the row "mean TM", or rerun with `--tmalign-hit-order 3`. `audit_from_stored.py` estimates the effect from stored outputs (`bits` is 100 x query TM, so to two decimals only).

**Reseek.** Version 3.01, `-sensitive -stats superfamily`, ranked by P-value, finds 25.3% against 10.7% for our 2.6 run. It still trails iterative Foldseek (15.8 points, CI 8.7 to 22.6). "Reseek was lowest at 10.7%" is true only of the old version. It lists 1.8% of pairs.

**GTalign.** On 60 domains (3,540 ordered pairs, 60 hard pairs), `--speed=0` and `--add-search-by-ss` changed no call at our cut-off: 23 hard pairs and 5 negatives in every setting. Largest change 0.052. No rerun needed. But the paper calls `--speed=1` "its most sensitive settings", and 0, a, b and c search deeper. Fix that sentence.

## Paper sentences to change
1. Methods, GTalign: "with its most sensitive settings" -> "with a high-sensitivity setting (`--speed=1 --pre-score=0`)", and cite this test.
2. Methods, LoL-align: state the mode.
3. Abstract and Results: "the best other tool, LoL-align" -> name both LoL-align and iterative Foldseek, or give the H-group mean.
4. Tables: rename or rerun the Foldseek TM row; add iterative with 0; replace or add Reseek 3.01.

## Not covered
Suites A, C, D, E, F and G were not audited for flags beyond a listing. The pairwise accuracy runs (Suite G) also use Foldseek TM mode.

## Sources
1. https://github.com/soedinglab/LoLalign-analysis (0a8bd12), `scope_benchmark/runLoLalign.sh`
2. https://github.com/steineggerlab/foldseek (b853a93), `README.md` lines 160 to 185; `src/strucclustutils/tmalign.cpp`
3. https://github.com/rcedgar/reseek_bench (f850c33), `scripts/reseek_search_verysensitive.bash`
4. https://github.com/rcedgar/reseek (792cc65), `README.md`
5. https://github.com/minmarg/gtalign-evaluation (a996e7d), `commands-run-scope20840.sh`; options in gtalign_alpha 852f491
6. https://github.com/steineggerlab/foldseek-analysis (654100b), `scopbenchmark/scripts/`
7. https://github.com/anthropics/via-align (429759f), `README.md`
