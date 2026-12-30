#!/usr/bin/env bash
# Suite G: alignment accuracy on MALIDUP + MALISAM manual reference alignments, all tools, listed pairs, query->target as in the reference.
# Inputs: build_suiteG.py check (q/, t/, pairs.tsv). Not a timing run. At most 4 threads, nice 10.
# Usage: run_suiteG.sh [via fs us dali]
set -euo pipefail
source "${BENCH_ROOT:?set BENCH_ROOT to the repository folder}/scripts/env.sh"
E="${G_E:-$W/suiteG}"; O="${G_O:-$W/results/suiteG}"; mkdir -p "$O" "$O/log"; NT=${G_NT:-4}; NI="nice -n 10"
ok() { "$@" > "$O/log/last.log" 2>&1 || { rc=$?; [ $rc -eq 1 ] && [ "$4" = via-align ] || { echo "FAILED rc=$rc: $*"; tail -5 "$O/log/last.log"; exit 1; }; }; }  # via-align exits 1 when a query has no hit
tail -n +2 "$E/pairs.tsv" | awk -F'\t' '{print $3"\t"$3}' > "$O/g.pairs"   # column 3 = name; same name in q/ and t/
via() {
  for d in q t; do [ -d "$E/db_$d" ] || ok nice -n 10 via-align createdb "$E/$d" "$E/db_$d" --threads $NT; done
  ok nice -n 10 via-align align --pairs "$O/g.pairs" "$E/db_q" "$E/db_t" "$O/via.tsv" --threads $NT
}
fs() {
  F="query,target,evalue,bits,alnlen,qlen,tlen,qstart,tstart,cigar"; T="$O/fs_tmp"
  ok nice -n 10 foldseek easy-search "$E/q" "$E/t" "$O/fs_aa.m8" "$T" --exhaustive-search 1 -e inf --threads $NT --format-output $F
  ok nice -n 10 foldseek easy-search "$E/q" "$E/t" "$O/fs_tm.m8" "$T" --exhaustive-search 1 -e inf --alignment-type 1 --threads $NT --format-output $F
  rm -rf "$T"
}
us() { nice -n 10 python -I "$P/scripts/us_pairs.py" "$E" "$O/g.pairs" q t "$O/us.tsv" $NT; }
dali() {
  mkdir -p "$E/all"; for f in "$E"/q/*.ent; do ln -sf "$f" "$E/all/Q_$(basename "$f")"; done; for f in "$E"/t/*.ent; do ln -sf "$f" "$E/all/T_$(basename "$f")"; done
  awk -F'\t' '{print "Q_"$1".ent\tT_"$2".ent"}' "$O/g.pairs" > "$O/dali.pairs"
  nice -n 10 bash "$P/scripts/dali_pairs.sh" "$E/all" "$O/dali.pairs" "$O/dali" $NT > "$O/log/dali.log" 2>&1; tail -4 "$O/log/dali.log"
}
for s in ${*:-via fs us dali}; do t0=$SECONDS; $s; echo "$s done $((SECONDS-t0)) s"; done
