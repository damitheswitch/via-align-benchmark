#!/usr/bin/env bash
# Suite E2 with an index: via-align uses an index only for up to 200 queries per call (README line 125), so the 1,000-domain core is
# searched in 5 random batches of 200, with and without the index (same batches), adjust on and off.
set -euo pipefail
source "${BENCH_ROOT:?set BENCH_ROOT to the repository folder}/scripts/env.sh"
E="$W/suiteE"; O="$W/results/suiteE"; B="$E/b200"
# the 1,000-query runs did not use the index for these two databases (output identical to noidx): set them aside
mkdir -p "$O/unused"; for f in "$O"/sym_via_{core,db4k,full}_idx_{on,off}.tsv; do [ -f "$f" ] && mv "$f" "$O/unused/"; done
if [ ! -d "$B" ]; then
  i=0; ls "$E/core" | shuf --random-source=<(yes 2027) | while read -r f; do d="$B/$((i/200))"; mkdir -p "$d"; ln -s "$(readlink -f "$E/core/$f")" "$d/$f"; i=$((i+1)); done
fi
[ "$(ls "$B" | wc -l)" = 5 ]
for d in core db4k full; do for k in noidx idx; do for adj in on off; do
  db="$E/idx_$d"; [ $k = idx ] || { if [ $d = full ]; then db="$W/db/scope40_via"; else db="$E/db_$d"; fi; }
  out="$O/sym_via_${d}_b200${k}_$adj.tsv"; : > "$out.tmp"
  for b in 0 1 2 3 4; do
    rc=0; via-align search "$B/$b" "$db" "$O/_b.tsv" --adjust $adj > "$O/log/b200.log" 2>&1 || rc=$?; [ $rc -le 1 ] || { tail -5 "$O/log/b200.log"; exit 1; }
    if [ $b = 0 ]; then cat "$O/_b.tsv"; else tail -n +2 "$O/_b.tsv"; fi >> "$out.tmp"
  done
  mv "$out.tmp" "$out"; echo "$(basename "$out") $(wc -l < "$out") $(md5sum < "$out" | cut -c1-8)"
done; done; done
rm -f "$O/_b.tsv"
