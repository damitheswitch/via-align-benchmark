# LoL-align in single-domain mode on B2 (run lol_md0_r1)

Written 2026-12-25, after a 12-query label-free check and before any recall was computed on the full set.

**Already seen (added 2026-12-25, before scoring).** A pilot on 420 B2 domains was scored on 2026-12-24 in both modes. At 0.5% FPR, pooled: bits 51.4% (mode 1) and 52.1% (mode 0); own score 27.5% and 40.2%; VIA search 66.8%. This run is therefore a full-set rerun, not a blind test, and the rules below were written knowing that pilot.

**Why.** All earlier LoL-align runs used the default `--lolalign-multidomain 1`. The authors' own SCOPe benchmark uses 0 (`soedinglab/LoLalign-analysis`, commit 0a8bd12, `scope_benchmark/runLoLalign.sh`). Our inputs are single domains, so 0 is the matching setting.

**Run.** Foldseek 11.b853a93 (bioconda he833c27_0), all 1,708 x 1,708 ordered pairs, `--exhaustive-search 1 -e inf --alignment-type 3 --lolalign-multidomain 0`, other options default. The 26 files beyond 999 A are moved to the origin first (project rule). The run stops if a row is missing or a score does not parse.

**Scores.** Both are always reported: own score (`evalue` column; the authors rank by it) and `bits` (homology probability). Better of the two directions.

**Endpoints.** Hard-pair recall, pooled and mean over H-groups, at 0.434% and 0.5% FPR; also 0.1%, 0.25% and 1%. Bootstrap: same H-group draws (seed 0, 1,000) as `headline.py`.

**Rule fixed now**
- LoL-align's main row becomes the mode-0 run. The mode-1 numbers stay in the supplement.
- The score column used for the headline is whichever is stronger for LoL-align (pooled, 0.5% FPR), so the choice cannot favour VIA. It is stated as such.
- VIA search lead, 95% interval above zero in both measures: keep the headline with new numbers. Includes zero in either: "among the best". LoL-align ahead with the interval excluding zero: the comparison becomes the headline.
- The result is reported whatever it shows.

**Known limit.** The probability behind `bits` is a trained classifier. Whether the authors fitted it on mode-0 or mode-1 alignments is not checked here.
