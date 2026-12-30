#!/usr/bin/env bash
# Suite A: SCOPe40 2.08 all-vs-all (in-distribution reference; SCOPe was used in via-align tuning).
set -uo pipefail
source "${BENCH_ROOT:?set BENCH_ROOT to the repository folder}/scripts/env.sh"
O="$W/results/suiteA"; mkdir -p "$O" "$P/results/suiteA"
DB="$W/db/scope40_via"; D="$W/data/scope/dom"
T() { /usr/bin/time -v "$@" 2> "$O/$1_$(date +%s).time"; }

# 1. via-align all-vs-all, adjust on (default) and off
for adj in on off; do
  [ -s "$O/via_allvsall_adj$adj.tsv" ] && continue
  /usr/bin/time -v via-align allvsall "$DB" "$O/via_allvsall_adj$adj.tsv" --adjust $adj \
     2> "$O/via_allvsall_adj$adj.time"
done
# 2. foldseek all-vs-all: default sensitivity and exhaustive
if [ ! -s "$O/fs_default.m8" ]; then
  /usr/bin/time -v foldseek easy-search "$D" "$W/db/scope40_fs" "$O/fs_default.m8" "$O/fs_tmp" \
     -e 10 --max-seqs 2000 --format-output query,target,evalue,bits,alntmscore,prob \
     2> "$O/fs_default.time" > /dev/null
fi
if [ ! -s "$O/fs_exh.m8" ]; then
  /usr/bin/time -v foldseek easy-search "$D" "$W/db/scope40_fs" "$O/fs_exh.m8" "$O/fs_tmp2" \
     --exhaustive-search 1 -e 10 --format-output query,target,evalue,bits,alntmscore,prob \
     2> "$O/fs_exh.time" > /dev/null
fi
cp "$O"/*.time "$P/results/suiteA/"
grep -E "Elapsed|User time|System time|Maximum resident" "$O"/*.time
wc -l "$O"/*.tsv "$O"/*.m8
echo done
