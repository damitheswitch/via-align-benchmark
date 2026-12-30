#!/usr/bin/env bash
# DaliLite with the two proteins of every pair swapped (Suites C, C2, C3, D1, G were run in one direction only; A, B, B2 and E have both).
set -uo pipefail
source "${BENCH_ROOT:?set BENCH_ROOT to the repository folder}/scripts/env.sh"; R="$W/results"
one() { local o=$1 d=$2 l=$3 nt=$4; [ -s "$o/dali_rev/dali_results.tsv" ] && return; awk -F'\t' '{print $2"\t"$1}' "$l" > "$o/dali_rev.pairs"; bash "$P/scripts/dali_pairs.sh" "$d" "$o/dali_rev.pairs" "$o/dali_rev" $nt > "$o/dali_rev.log" 2>&1; }
one "$W/suiteC3/res" "$W/suiteC3/all" "$W/suiteC3/dali_pairs.tsv" 12 &
one $R/suiteC $R/suiteC/dali_in $R/suiteC/dali_pairs.tsv 4 &
one $R/suiteC2 "$W/suiteC2/all" $R/suiteC2/dali.pairs 3 &
one $R/suiteD1 "$W/suiteD/structs" $R/suiteD1/dali_pairs.tsv 1 &
one $R/suiteG "$W/suiteG/all" $R/suiteG/dali.pairs 2 &
wait
python -I - "$W" <<'E'
import pandas as pd,sys
W=sys.argv[1]
for n,o in(("C",W+"/results/suiteC"),("C2",W+"/results/suiteC2"),("C3",W+"/suiteC3/res"),("D1",W+"/results/suiteD1"),("G",W+"/results/suiteG")):
    a=pd.read_csv(o+"/dali/dali_results.tsv",sep="\t",low_memory=False).drop_duplicates(["file1","file2"]).set_index(["file1","file2"]).z; b=pd.read_csv(o+"/dali_rev/dali_results.tsv",sep="\t",low_memory=False).drop_duplicates(["file1","file2"]).set_index(["file2","file1"]).z; b.index.names=a.index.names; b=b.reindex(a.index)
    print(n,"pairs",len(a),"both",(a.notna()&b.notna()).sum(),"forward only",(a.notna()&b.isna()).sum(),"swapped only",(a.isna()&b.notna()).sum(),"none",(a.isna()&b.isna()).sum(),"max of swapped-only",b[a.isna()].max())
E