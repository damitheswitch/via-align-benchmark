#!/bin/bash
# Amendment 5: via-align search with one query per call. A finished query is not repeated.
set -uo pipefail; export PATH=$HOME/micromamba/envs/vabench/bin:$PATH OPENBLAS_NUM_THREADS=4; R="$(cd "$(dirname "$0")" && pwd)"; D=$HOME/vabench/data/nvk_r1; X=$HOME/vabench/results/nvk_r1; export D X A=$X/alone; mkdir -p $A/one
one(){ o=$A/one/$1.tsv; [ -s $o ] && return; t=$(mktemp -d); mkdir $t/q; cp $D/q/$1 $t/q/; via-align createdb $t/q $t/db >/dev/null 2>&1; via-align search $t/db $X/dbt $t/o --min-score -20 -t 1 >/dev/null 2>$t/e; [ -s $t/o ] && mv $t/o $o || { echo "no table: $1"; tail -2 $t/e; }; rm -rf $t; }; export -f one
ls $D/q | nice -n 10 xargs -P 16 -I{} bash -c 'one {}'
n=$(ls $A/one/*.tsv | wc -l); echo "queries with a table: $n of 800"; [ $n = 800 ] || exit 1
awk 'FNR>1||NR==1' $A/one/*.tsv > $A/via.tsv; for f in exh.tsv fs.m8 lol.m8 us.tsv; do ln -sf $X/$f $A/$f; done
nice python -I "$R/analyze.py" $D/queries.tsv $D/targets.tsv $A "$R/tables_alone"
