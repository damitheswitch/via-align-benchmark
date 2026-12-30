#!/usr/bin/env bash
# Suite E: rotation (E1), A-B symmetry (E2), reversed all-alpha chains (E3). Inputs: build_suiteE.py. Not a timing run.
# Usage: run_suiteE.sh [via fs us dali]
set -euo pipefail
source "${BENCH_ROOT:?set BENCH_ROOT to the repository folder}/scripts/env.sh"
E="$W/suiteE"; O="$W/results/suiteE"; mkdir -p "$O" "$O/log"; NT=$(nproc)
SC="$W/db/scope40_via"; FS="$W/db/scope40_fs"; ARMS="ref copy ex1 ex2 rnd1 rnd2 rnd3 rot1 rot2 rot3"
ok() { "$@" > "$O/log/last.log" 2>&1 || { rc=$?; [ $rc -eq 1 ] && [ "$1" = via-align ] || { echo "FAILED rc=$rc: $*"; tail -5 "$O/log/last.log"; exit 1; }; }; }  # via-align exits 1 when a query has no hit
# pair lists (names without extension)
awk -v A="$ARMS" 'BEGIN{n=split(A,a," ")} NR>1{for(i=1;i<=n;i++) print $1"-"a[i]"\t"$2}' "$E/e1_pairs.tsv" > "$O/e1.pairs"
awk 'NR>1{print $2"\t"$1"-ref"}' "$E/e1_pairs.tsv" > "$O/e2.pairs"
for a in $ARMS; do mkdir -p "$E/arm/$a"; for f in "$E"/q/*-"$a".ent; do ln -sf "$f" "$E/arm/$a/"; done; done
for k in fwd rev; do mkdir -p "$E/arm/$k"; for f in "$E"/rq/*-$k.ent; do ln -sf "$f" "$E/arm/$k/"; done; done

via() {
  for d in q t core db4k rq rt; do [ -d "$E/db_$d" ] || ok via-align createdb "$E/$d" "$E/db_$d"; done
  ok via-align align --pairs "$O/e1.pairs" "$E/db_q" "$E/db_t" "$O/e1_via.tsv"
  ok via-align align --pairs "$O/e2.pairs" "$E/db_t" "$E/db_q" "$O/e2_via.tsv"
  ok via-align search "$E/db_rq" "$E/db_rt" "$O/e3_via.tsv" --exhaustive --min-z off
  for adj in on off; do
    for a in $ARMS fwd rev; do ok via-align search "$E/arm/$a" "$SC" "$O/search_via_${a}_$adj.tsv" --adjust $adj; done
  done
  for d in core db4k full; do
    if [ $d = full ]; then src="$SC"; else src="$E/db_$d"; fi
    [ -d "$E/idx_$d" ] || { cp -r "$src" "$E/idx_$d"; ok via-align createindex "$E/idx_$d"; }
    for adj in on off; do
      ok via-align search "$E/db_core" "$src" "$O/sym_via_${d}_noidx_$adj.tsv" --adjust $adj
      ok via-align search "$E/db_core" "$E/idx_$d" "$O/sym_via_${d}_idx_$adj.tsv" --adjust $adj
    done
  done
}
fs() {
  F="query,target,evalue,bits,alnlen,qlen,tlen,qstart,tstart,cigar"; T="$O/fs_tmp"
  ok foldseek easy-search "$E/q" "$E/t" "$O/e1_fs.m8" "$T" --exhaustive-search 1 -e inf --format-output $F
  ok foldseek easy-search "$E/t" "$E/arm/ref" "$O/e2_fs.m8" "$T" --exhaustive-search 1 -e inf --format-output $F
  ok foldseek easy-search "$E/rq" "$E/rt" "$O/e3_fs.m8" "$T" --exhaustive-search 1 -e inf --format-output $F
  for a in $ARMS fwd rev; do ok foldseek easy-search "$E/arm/$a" "$FS" "$O/search_fs_$a.m8" "$T" -e 10 --max-seqs 2000 --format-output $F; done
  for d in core db4k; do ok foldseek easy-search "$E/core" "$E/$d" "$O/sym_fs_$d.m8" "$T" -e 10 --max-seqs 2000 --format-output $F; done
  ok foldseek easy-search "$E/core" "$FS" "$O/sym_fs_full.m8" "$T" -e 10 --max-seqs 2000 --format-output $F
  rm -rf "$T"
}
us() {
  python -I "$P/scripts/us_pairs.py" "$E" "$O/e1.pairs" q t "$O/e1_us.tsv" $NT
  python -I "$P/scripts/us_pairs.py" "$E" "$O/e2.pairs" t q "$O/e2_us.tsv" $NT
  ls "$E/rt" > "$O/rt.list"; mkdir -p "$O/us3"
  ls "$E/rq" | xargs -P $NT -I{} sh -c "USalign '$E/rq/{}' -dir2 '$E/rt/' '$O/rt.list' -outfmt 2 > '$O/us3/{}.out'"
  cat "$O"/us3/*.out | grep -v '^#' > "$O/e3_us.tsv"; rm -rf "$O/us3"
}
dali() {
  mkdir -p "$E/all"; for d in q t rq rt; do find "$E/$d" -name '*.ent' -exec ln -sf {} "$E/all/" \; ; done
  awk -F'\t' '{print $1".ent\t"$2".ent"}' "$O/e1.pairs" "$O/e2.pairs" > "$O/dali12.pairs"
  awk 'NR==FNR{t[++n]=$1;next}{for(i=1;i<=n;i++)print $1"\t"t[i]}' <(ls "$E/rt") <(ls "$E/rq") > "$O/dali3.pairs"
  for k in 12 3; do bash "$P/scripts/dali_pairs.sh" "$E/all" "$O/dali$k.pairs" "$O/dali$k" $NT > "$O/log/dali$k.log" 2>&1; tail -4 "$O/log/dali$k.log"; done
}
for s in ${*:-via fs us dali}; do t0=$SECONDS; $s; echo "$s done $((SECONDS-t0)) s"; done
