#!/usr/bin/env bash
# Suite B2: every tool on the larger holdout, with the Suite B scripts; only the folder names change. Analysed with the same analyze_suiteB2.py.
set -euo pipefail
source "${BENCH_ROOT:?set BENCH_ROOT to the repository folder}/scripts/env.sh"
T=$(mktemp -d); for s in run_suiteB run_suiteB_extra; do sed 's/suiteB\b/suiteB2/g; s/suiteB_via/suiteB2_via/g' "$P/scripts/$s.sh" | grep -v "^cp -n" > "$T/$s.sh"; done
# fast tools first (dali and US-align last, they take hours)
O="$W/results/suiteB2"; D="$W/data/suiteB2/dom"; mkdir -p "$O" "$D" "$P/results/suiteB2"; 
# Copy from the Linux build folder: three pairs of names differ only in case (chains M/m, H/h, A/a) and overwrite each other on a Windows drive.
SRC="$W/data/suiteB2/domains_all"; TAB="$P/data/suiteB2/suiteB_domains.tsv"
c=$(head -1 "$TAB" | tr '\t' '\n' | grep -nx domain_file | cut -d: -f1); tail -n +2 "$TAB" | cut -f"$c" | tr -d '\r' > "$O/files.txt"
while read -r f; do cp "$SRC/$f" "$D/$f"; cmp -s "$SRC/$f" "$D/$f" || { echo "copy failed: $f"; exit 1; }; done < "$O/files.txt"
tar -czf "$P/data/suiteB2/domains.tar.gz" -C "$D" -T "$O/files.txt"
[ "$(ls "$D" | wc -l)" = "$(($(wc -l < "$P/data/suiteB2/suiteB_domains.tsv") - 1))" ] || { echo "domain files and table differ"; exit 1; }
bash "$T/run_suiteB_extra.sh"
# fast half of run_suiteB.sh (via-align, Foldseek) before the slow tools; FAST marks it complete, so an interrupted start is redone
if [ ! -e "$O/FAST" ]; then
  rm -rf "$W/db/suiteB2_via" "$O"/via_*.tsv "$O/fs_exh.m8"; sed '/us.tsv" \]; then/,$d' "$T/run_suiteB.sh" > "$T/fast.sh"; bash "$T/fast.sh"
  for f in via_allvsall.tsv via_exh.tsv fs_exh.m8; do [ -s "$O/$f" ] || { echo "MISSING $f"; exit 1; }; done; touch "$O/FAST"; wc -l "$O"/via_*.tsv "$O/fs_exh.m8"
fi
# The two slow tools, same commands as run_suiteB.sh but resumable; run_suiteB.sh skips any output that exists.
NT=$(nproc); ls "$D" > "$O/list.txt"
if [ ! -s "$O/us.tsv" ]; then
  mkdir -p "$O/us"; export D O
  xargs -a "$O/list.txt" -P "$NT" -I{} bash -c '[ -s "$O/us/{}.out" ] || { USalign "$D/{}" -dir2 "$D/" "$O/list.txt" -outfmt 2 > "$O/us/{}.tmp" 2>/dev/null && mv "$O/us/{}.tmp" "$O/us/{}.out"; }'
  [ "$(ls "$O/us" | grep -c 'out$')" = "$(wc -l < "$O/list.txt")" ] || { echo "US-align incomplete"; exit 1; }
  find "$O/us" -name '*.out' -exec cat {} + | grep -v '^#' > "$O/us.tmp"; mv "$O/us.tmp" "$O/us.tsv"; echo "US-align done $(date +%T)"
fi
if [ ! -s "$O/dali/dali_results.tsv" ]; then
  mkdir -p "$O/dali"; split -l 40 -d "$O/list.txt" "$O/dali/q."
  for q in "$O"/dali/q.??; do
    c="$O/dali/c${q##*.}"; [ -e "$c/OK" ] && continue
    rm -rf "$c"
    awk 'NR==FNR{q[$1];next}{t[++n]=$1} END{for(a in q) for(i=1;i<=n;i++) if(a!=t[i]) print a"\t"t[i]}' "$q" "$O/list.txt" > "$c.pairs"
    bash "$P/scripts/dali_pairs.sh" "$D" "$c.pairs" "$c" "$NT" > "$c.log" 2>&1
    [ "$(wc -l < "$c/dali_results.tsv")" = "$(($(wc -l < "$c.pairs") + 1))" ] || { echo "DALI chunk $c incomplete"; exit 1; }
    if grep -q "DALI_FAIL" "$c.log"; then echo "DALI failures in $c"; grep -c DALI_FAIL "$c.log"; fi
    rm -rf "$c/DAT" "$c/work" "$c/q"; touch "$c/OK"; echo "DALI ${c##*/} done $(date +%T)"
  done
  awk 'FNR>1||NR==1' "$O"/dali/c??/dali_results.tsv > "$O/dali/r.tmp"; mv "$O/dali/r.tmp" "$O/dali/dali_results.tsv"
fi
bash "$T/run_suiteB.sh"
for f in via_allvsall.tsv via_exh.tsv fs_exh.m8 fs_tm.m8 fs_iter.m8 reseek.tsv us.tsv dali/dali_results.tsv; do [ -s "$O/$f" ] || { echo "MISSING $f"; exit 1; }; done
python -I "$P/scripts/analyze_suiteB2.py" "$P/data/suiteB2/suiteB_domains.tsv" "$O" "$P/results/suiteB2"; echo "SUITE B2 DONE"
