#!/bin/bash
export PATH=$HOME/micromamba/envs/vabench/bin:$PATH OPENBLAS_NUM_THREADS=2; R="$(cd "$(dirname "$0")" && pwd)"; N="$R/../new_vs_known_r1"; D=$HOME/vabench/data/nvk_r1; X=$HOME/vabench/results/nvk_r1; mkdir -p "$R/tables"
case $1 in
c) python -I "$R/contrib.py" "$N/analyze.py" $D/queries.tsv $D/targets.tsv $X "$R/tables";;
b) python -I "$R/lists.py" "$N/practical.py" $D $X "$R/tables";;
esac
