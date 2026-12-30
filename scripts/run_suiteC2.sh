#!/usr/bin/env bash
# Suite C2: internal disordered loops, listed pairs, all four tools. Inputs: build_suiteC2.py. Not a timing run.
set -euo pipefail
source "${BENCH_ROOT:?set BENCH_ROOT to the repository folder}/scripts/env.sh"
E="$W/suiteC2"; O="$W/results/suiteC2"; mkdir -p "$O" "$E/all"; NT=$(nproc)
[ -e "$O/DONE" ] && { echo "Suite C2 already done"; exit 0; }
tail -n +2 "$E/pairs.tsv" | cut -f1,2 > "$O/c2.pairs"
for d in q t; do
  for k in predicted solved; do [ -d "$E/db_${d}_$k" ] || via-align createdb "$E/$d" "$E/db_${d}_$k" --input-kind $k; done   # the kind is fixed by createdb
  mkdir -p "$E/ent/$d"; for f in "$E/$d"/*.pdb; do b=$(basename "$f" .pdb); ln -sf "$f" "$E/all/$b.ent"; ln -sf "$f" "$E/ent/$d/$b.ent"; done
done
via-align align --pairs "$O/c2.pairs" "$E/db_q_predicted" "$E/db_t_predicted" "$O/via_default.tsv"
via-align align --pairs "$O/c2.pairs" "$E/db_q_predicted" "$E/db_t_predicted" "$O/via_filteroff.tsv" --plddt-filter off
via-align align --pairs "$O/c2.pairs" "$E/db_q_solved" "$E/db_t_solved" "$O/via_solved.tsv"
foldseek easy-search "$E/ent/q" "$E/ent/t" "$O/fs.m8" "$O/fs_tmp" --exhaustive-search 1 -e inf --format-output query,target,evalue,bits,alnlen,qlen,tlen,qstart,tstart,cigar > "$O/fs.log" 2>&1; rm -rf "$O/fs_tmp"
python -I "$P/scripts/us_pairs.py" "$E/ent" "$O/c2.pairs" q t "$O/us.tsv" $NT
awk -F'\t' '{print $1".ent\t"$2".ent"}' "$O/c2.pairs" > "$O/dali.pairs"
bash "$P/scripts/dali_pairs.sh" "$E/all" "$O/dali.pairs" "$O/dali" $NT > "$O/dali.log" 2>&1; tail -4 "$O/dali.log"; wc -l "$O"/*.tsv
touch "$O/DONE"
