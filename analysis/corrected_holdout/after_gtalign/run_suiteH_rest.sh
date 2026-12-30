#!/usr/bin/env bash
# Rest of Suite H on the recut B2: sequence searches, similarity to SCOPe40 (same command as the published run), sections 1 to 6, rounds 2 and 3. Restartable.
set -uo pipefail
source "${BENCH_ROOT:?set BENCH_ROOT to the repository folder}/scripts/env.sh"
A="$P/analysis/corrected_holdout/after_gtalign"; H="$W/results/suiteH_b2fix"; O="$A/suiteH_tables"; cd "$A"; mkdir -p "$O"
bash run_suiteH_seq_b2fix.sh > suiteH_seq.txt 2>&1 & s=$!
( [ -s "$H/scope_tm.m8" ] || { T=$(mktemp -d /tmp/sctm.XXXX); foldseek easy-search "$W/data/b2fix/dom" "$W/db/scope40_fs" "$H/scope_tm.part" "$T" --alignment-type 1 -s 9.5 --max-seqs 300 -e 1000 --threads 10 --format-output query,target,qtmscore -v 1 && mv "$H/scope_tm.part" "$H/scope_tm.m8"; r=$?; rm -rf "$T"; exit $r; } ) & t=$!
wait $s || { echo "sequence search failed"; exit 1; }; wait $t || { echo "SCOPe40 search failed"; exit 1; }; echo "searches done $(date +%T) $(wc -l < "$H/scope_tm.m8") rows"
python -I analyze_suiteH_b2fix.py "$P" "$W" "$O" > analyze_suiteH.txt 2>&1 || { echo "sections 1-6 failed"; tail -5 analyze_suiteH.txt; exit 1; }; echo "sections 1-6 done $(date +%T)"
for r in 2 3; do ( python -I analyze_suiteH_round${r}_b2fix.py "$P" "$W" "$O" > analyze_suiteH_round$r.txt 2>&1; echo "round $r rc $? $(date +%T)" ) & done; wait
