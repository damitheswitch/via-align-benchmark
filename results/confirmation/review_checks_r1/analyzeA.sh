#!/bin/bash
# Analysis of part A with the unchanged analyze.py. Usage: analyzeA.sh SET...
export PATH=$HOME/micromamba/envs/vabench/bin:$PATH OPENBLAS_NUM_THREADS=2; R="$(cd "$(dirname "$0")" && pwd)"; D=$HOME/vabench/data/nvk_r1; X=$HOME/vabench/results/nvk_r1; O=$HOME/vabench/results/review_checks_r1
for k in "$@"; do [ -s $O/$k/via.tsv ] || { echo "no search scores for $k"; exit 1; }; done
python -I "$R/subset.py" $X $O "$@" || exit 1
for k in "$@"; do python -I "$R/../new_vs_known_r1/analyze.py" $D/queries.tsv $O/$k/targets.tsv $O/$k "$R/tables/$k" 2000 > $O/$k/print.txt 2>&1 & done; wait
for k in "$@"; do echo "== $k"; grep -vE '^main +(1-10|11-36|37|105|>408)' $O/$k/print.txt | cut -c1-230; done
