#!/bin/bash
# Scores the extra queries of the three other orders with every tool; a finished part is not repeated.
set -euo pipefail; R="$(cd "$(dirname "$0")" && pwd)"; W=$HOME/vabench; O=$W/data/nvk_r1; X=$W/results/nvk_r1/alt; mkdir -p $X
[ -d $O/alt/q ] || $HOME/micromamba/envs/vabench/bin/python -I "$R/alt_prep.py" $W $O
bash "$R/run.sh" $O/alt/q $O/t $X us 10 & b=$!
for s in via fs lol; do bash "$R/run.sh" $O/alt/q $O/t $X $s 6; done; wait $b; echo "all tools done $(date +%T)"
