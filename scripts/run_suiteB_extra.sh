#!/usr/bin/env bash
# Suite B extra baselines (added after review): Foldseek TM-align mode, Foldseek iterative (profile) search, Reseek.
set -uo pipefail
source "${BENCH_ROOT:?set BENCH_ROOT to the repository folder}/scripts/env.sh"
O="$W/results/suiteB"; D="$W/data/suiteB/dom"; NT=$(nproc)
TM() { local n=$1; shift; /usr/bin/time -v "$@" 2> "$O/$n.time" > "$O/$n.stdout"; }
FMT="query,target,evalue,bits,alntmscore,prob,alnlen,qlen,tlen"
[ -s "$O/fs_tm.m8" ] || TM fs_tm foldseek easy-search "$D" "$D" "$O/fs_tm.m8" "$O/fs_tmp_tm" --exhaustive-search 1 -e inf \
     --alignment-type 1 --format-output "$FMT"
[ -s "$O/fs_iter.m8" ] || TM fs_iter foldseek easy-search "$D" "$D" "$O/fs_iter.m8" "$O/fs_tmp_it" --num-iterations 3 -e 10 \
     --max-seqs 2000 --format-output "$FMT"
if command -v reseek >/dev/null; then
  [ -s "$O/reseek.bca" ] || reseek -convert "$D/" -bca "$O/reseek.bca" > "$O/reseek_convert.log" 2>&1
  [ -s "$O/reseek.tsv" ] || TM reseek reseek -search "$O/reseek.bca" -db "$O/reseek.bca" -output "$O/reseek.tsv" \
     -columns query+target+evalue+aq+qlo+qhi+ql+tlo+thi+tl -evalue 1e9 -verysensitive -threads "$NT"
fi
ls -la "$O"/fs_tm.m8 "$O"/fs_iter.m8 "$O"/reseek.tsv 2>&1
cp "$O"/fs_tm.time "$O"/fs_iter.time "$O"/reseek.time "$P/results/suiteB/" 2>/dev/null
