#!/bin/bash
# Part A. Finished steps are kept. Usage: runA.sh
set -uo pipefail; export PATH=$HOME/micromamba/envs/vabench/bin:$PATH OPENBLAS_NUM_THREADS=2; R="$(cd "$(dirname "$0")" && pwd)"; D=$HOME/vabench/data/nvk_r1; X=$HOME/vabench/results/nvk_r1; O=$HOME/vabench/results/review_checks_r1; export D O; mkdir -p $O
python -I "$R/guard.py" $D $O || exit 1
va(){ via-align "$@" >/dev/null 2>>$O/err.txt; [ $? -le 1 ]; }; export -f va
db(){ [ -e $O/$1/db.ok ] || { rm -rf $O/$1/db; va createdb $O/$1/t $O/$1/db && touch $O/$1/db.ok; }; [ -s $O/$1/via.tsv ] || { va search $X/dbq $O/$1/db $O/$1/v.t --min-score -20 -t 4 && mv $O/$1/v.t $O/$1/via.tsv; }; }
t0=$SECONDS; for k in A1 A2 A3 A4; do db $k & done; wait; for k in A1 A2 A3 A4; do [ -s $O/$k/via.tsv ] || { echo "FAILED $k"; tail -5 $O/err.txt; exit 1; }; done; echo "searches done, $((SECONDS-t0)) s"
mkdir -p $O/A5/one; cp $O/A1/targets.tsv $O/A5/
one(){ o=$O/A5/one/$1.tsv; [ -s $o ] && return; t=$(mktemp -d); mkdir $t/q; cp $D/q/$1 $t/q/; va createdb $t/q $t/db; va search $t/db $O/A1/db $t/o --min-score -20 -t 1; [ -s $t/o ] && mv $t/o $o || echo "no table: $1"; rm -rf $t; }; export -f one
ls $D/q | nice -n 10 xargs -P 16 -I{} bash -c 'one {}'; n=$(ls $O/A5/one/*.tsv | wc -l); echo "one query per call: $n of 800, $((SECONDS-t0)) s"; [ $n = 800 ] || exit 1; awk 'FNR>1||NR==1' $O/A5/one/*.tsv > $O/A5/via.tsv
