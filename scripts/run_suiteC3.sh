#!/usr/bin/env bash
# Suite C3: all tools on the hard-pair tail series (build_suiteC3.py). via-align and Foldseek score every query against every target; the analysis keeps the listed pairs.
set -euo pipefail
source "${BENCH_ROOT:?set BENCH_ROOT to the repository folder}/scripts/env.sh"; O="$W/suiteC3"; R="$O/res"; mkdir -p "$R"; cd "$O"
# exit code 1 = finished, but some file was unusable (named in the log)
va() { local o=$1 rc=0; shift; [ -s "$R/$o.tsv" ] && return; via-align search "$1" "$2" "$R/$o.part" "${@:3}" > "$R/$o.log" 2>&1 || rc=$?; [ $rc -le 1 ] || { tail -3 "$R/$o.log"; return 1; }; mv "$R/$o.part" "$R/$o.tsv"; echo "$o $(date +%T)"; }
rm -f $R/x.tsv; [ -s $R/via_exh.log ] || rm -f $R/via_exh.tsv
( va via_exh q t --exhaustive --min-z off -t 6; va via_pred q000 t --exhaustive --min-z off --query-kind predicted -t 6; for t in 000 025 050 100 200 400; do va search_$t q$t "$W/db/scope40_via" -t 6; done ) & p1=$!
( [ -s $R/fs.m8 ] || foldseek easy-search q t $R/fs.m8 $R/tmp --exhaustive-search 1 -e inf --threads 4 --format-output query,target,evalue,bits -v 1
  [ -s $R/us.tsv ] || { xargs -a dali_pairs.tsv -P 4 -L 1 bash -c 'USalign all/$0 all/$1 -outfmt 2 2>/dev/null | tail -n +2' > $R/us.tmp; mv $R/us.tmp $R/us.tsv; }; echo "fs us $(date +%T)" ) & p2=$!
( [ -s $R/dali/dali_results.tsv ] || bash "$P/scripts/dali_pairs.sh" all dali_pairs.tsv $R/dali 10 > $R/dali.log 2>&1; echo "dali $(date +%T)" ) & p3=$!
wait $p1; wait $p2; wait $p3
wc -l $R/*.tsv $R/fs.m8 $R/dali/dali_results.tsv dali_pairs.tsv; grep -ihE "unusable|skipp|could not|no chain|error" $R/*.log | sort | uniq -c | head; echo C3 DONE