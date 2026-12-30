#!/usr/bin/env bash
# Suite B: post-cutoff ECOD v296 holdout (369 domains), all-vs-all with every tool.
set -uo pipefail
source "${BENCH_ROOT:?set BENCH_ROOT to the repository folder}/scripts/env.sh"
O="$W/results/suiteB"; mkdir -p "$O" "$P/results/suiteB"
D="$W/data/suiteB/dom"; mkdir -p "$D"
cp -n "$P/data/suiteB/domains/"*.pdb "$D/" 2>/dev/null
NT=$(nproc)
TM() { local n=$1; shift; /usr/bin/time -v "$@" 2> "$O/$n.time" > "$O/$n.stdout"; }
[ -d "$W/db/suiteB_via" ] || TM createdb_via via-align createdb "$D" "$W/db/suiteB_via"
[ -s "$O/via_allvsall.tsv" ] || TM via_allvsall via-align allvsall "$W/db/suiteB_via" "$O/via_allvsall.tsv"
[ -s "$O/via_exh.tsv" ] || TM via_exh via-align search "$W/db/suiteB_via" "$W/db/suiteB_via" "$O/via_exh.tsv" --exhaustive --min-z off
[ -s "$O/fs_exh.m8" ] || TM fs_exh foldseek easy-search "$D" "$D" "$O/fs_exh.m8" "$O/fs_tmp" --exhaustive-search 1 -e inf \
     --format-output query,target,evalue,bits,alntmscore,prob,alnlen,qlen,tlen
if [ ! -s "$O/us.tsv" ]; then
  ls "$D" > "$O/list.txt"
  TM us bash -c "cat '$O/list.txt' | xargs -P $NT -I{} sh -c 'USalign $D/{} -dir2 $D/ $O/list.txt -outfmt 2 > $O/us_{}.out 2>/dev/null'"
  cat "$O"/us_*.out | grep -v '^#' > "$O/us.tsv"; rm -f "$O"/us_*.out
fi
if [ ! -s "$O/dali/dali_results.tsv" ]; then
  python -I -c "
import os
f=sorted(os.listdir('$D'))
with open('$O/dali_pairs.tsv','w') as o:
    for a in f:
        for b in f:
            if a!=b: o.write(a+'\t'+b+'\n')"
  TM dali bash "$P/scripts/dali_pairs.sh" "$D" "$O/dali_pairs.tsv" "$O/dali" "$NT"
fi
cp "$O"/*.time "$P/results/suiteB/"
echo done
