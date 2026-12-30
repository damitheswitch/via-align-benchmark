# Rebuilding the tables, figures and numbers

Use Linux or WSL and a **case-sensitive** file system. Two pairs of B2 domains differ only in the case of the chain letter (`e8zdjM1` and `e8zdjm1`, `e9ijjH4` and `e9ijjh4`). On a normal Windows or macOS disk one silently overwrites the other, and you get 1,706 files instead of 1,708.

## 1. Environment
Use bash. Set two absolute paths first; every command below uses them, so it does not matter which folder you are in:
```bash
export REPO=/absolute/path/to/via-align-benchmark     # this repository
export DATA=/absolute/path/to/download_folder         # files of the data record
```
Make the environment once, then activate it. The setup script runs in a shell of its own, so it cannot activate anything in yours; repeat the second line in every new shell:
```bash
bash "$REPO/scripts/setup_env.sh"
export BENCH_ROOT="$REPO"; source "$REPO/scripts/env.sh"
```
The environment is **version-specified, not build-locked**. `scripts/setup_env.sh` names the version of every main package and the via-align commit. It downloads the latest micromamba, and package builds and dependencies that it does not name come from the live conda channels. DaliLite, GTalign and Reseek 3.01 are not installed by it; its last line names their versions. Sections 3 to 6 need none of the three.

## 2. Files of the data record
Download all files of the DOI in `README.md` into `$DATA` (`raw_holdout.tar.gz`, `raw_other_suites.tar.gz`, `suiteB2_domains.tar.gz`, `suiteB_domains.tar.gz`, `test2_scores.tar.gz`, two domain tables, two checksum lists and `SHA256SUMS`) and check them:
```bash
(cd "$DATA" && sha256sum -c SHA256SUMS)
```
Check that no domain was lost when unpacking (must print nothing and exit 0):
```bash
mkdir "$DATA/b2" && tar -xzf "$DATA/suiteB2_domains.tar.gz" -C "$DATA/b2" && (cd "$DATA/b2/domains" && sha256sum -c --quiet "$REPO/data/suiteB2_domains.sha256")
```

## 3. Holdout tables from raw scores (no engine is run)
```bash
bash "$REPO/scripts/reproduce_tables.sh" "$DATA" "$HOME/bench_tables"     # the last folder must not exist yet
```
It rebuilds the B2, B, H and GTalign tables, the headline tables and the sensitivity tables, and compares every cell with `results_v1/`. A table that is missing counts as an error. It also rebuilds the Test 1 tables of `results/confirmation/review_checks_r2/` (achieved false hits, ties). It needs 16 GB of memory and takes about 25 minutes.

## 4. Test 2 and the follow-up checks from stored scores (no engine is run)
```bash
PYTHON=python bash "$REPO/scripts/reproduce_test2.sh" "$DATA" "$HOME/bench_test2"     # the last folder must not exist yet
```
It needs only this repository, `test2_scores.tar.gz`, Python with numpy and pandas, 16 GB of memory and 2 GB of disk. `JOBS` sets how many analyses run at once (default 4). It rebuilds in `$HOME/bench_test2/rebuilt/`:

| Rebuilt tables | Script | Scores used (inside the archive, folder `test2/scores`) |
|---|---|---|
| `tables`, the main result, with its printed form | `analyze.py` | via, exh, fs, lol, us |
| `tables_noseq`, without pairs found by sequence | `analyze.py` with the list `id_e3.m8` | the same |
| `tables_alone`, one query per call | `analyze.py` | alone/via and the same pair scores |
| `tables_alt1` to `tables_alt3`, three other query orders | `alt_merge.py`, `analyze.py` | the same plus alt |
| `tables_embed`, embedding tools | `embed/score.py` | emb |
| `tables_practical`: `false_hits.tsv`, `false_hits_ci.tsv`, `case_candidates.tsv` | `practical.py`, `practical_ci.py` | alone |
| follow-up checks A1 to A5 | `subset.py`, `analyze.py` | one-target databases, pair scores of the full run |
| follow-up `contributions.tsv`, `assigned.tsv`, `slope_leave_bin_out.tsv` | `contrib.py` | the full run |
| follow-up `lists.tsv`, `two_tools.tsv` | `lists.py` | alone |
| follow-up `one_target_20_draws.tsv` | `draws.py` | A2 to A4 and R4 to R20 |
| second follow-up: achieved false hits, ties, change with one target per group, false hits per query | `ties.py` | the full run, alone, A2 to A4 and R4 to R20 |
| second follow-up: counts quoted in the paper | `facts.py` | none; it reads `data/` |

The scripts of the first seven rows are in `results/confirmation/new_vs_known_r1/`, the next four rows use `results/confirmation/review_checks_r1/` and the last two `results/confirmation/review_checks_r2/`. At the end `scripts/compare_test2.py` compares the two sets of tables in both directions: a shipped table that was not rebuilt, a rebuilt table that was not shipped, or a cell that differs by more than 0.0001 is an error. The exact calls are the lines that start with `job` in `scripts/reproduce_test2.sh`.

The files of the archive are `data/` (query and target lists, the three other query lists, the pairs found by sequence, and for every prepared input structure its SHA-256, the SHA-256 of the file it was cut to and the translation applied) and `scores/` and `review_checks/`. `id.m8` holds every MMseqs2 hit between queries and targets (the file amendment 2 names); `id_e3.m8` is its part with E < 1e-3, which the check leaves out. Two score tables are shortened: `exh.tsv` keeps the columns query, target, z and aligned, and `us.tsv` has the folder of each structure path removed. All other score tables are as the tools wrote them.

**What this does not rebuild.**
- `tables_practical/cases.tsv` (four worked cases) needs the structures and both engines (`cases.py`).
- `results/confirmation/review_checks_r2/tables/large_coordinate_ledger.tsv` needs the B2 domain files (`results/confirmation/review_checks_r2/large_coordinate_ledger.py`).
- Scores themselves: that needs the input structures and the engines, see section 7.
- The exploratory test of the paper on finding any relative (one to six relatives in the database, top five hits). Its raw output was deleted after scoring, so its counts of unreadable lines cannot be checked, and it cannot be replayed. Neither its tables nor its outputs are part of this release.
- The calibration of the intervals on made-up data (`calibrate.py`, `audit_stats.py`) uses no stored score and is not part of the script.

## 5. Regenerate the figures
```bash
mkdir -p "$REPO/paper/figures"
python "$REPO/scripts/make_figures.py" "$REPO"
python "$REPO/scripts/make_figures_revision.py" "$REPO"
python "$REPO/scripts/make_figure_overview.py" "$REPO"
python "$REPO/scripts/make_figure_design.py" "$REPO"
python "$REPO/scripts/make_figure_known.py" "$REPO"
python "$REPO/scripts/make_figure_use.py" "$REPO"
```
The scripts read results_v1/ and results/confirmation/ and write to paper/figures/. This release excludes the submission documents and the checks that require their LaTeX source.
