#!/usr/bin/env bash
# Rebuilds the tables of Test 2 and of the follow-up checks from stored pair scores (no engine is run), and compares them with the shipped tables.
# Usage: bash scripts/reproduce_test2.sh FOLDER_WITH_test2_scores.tar.gz NEW_WORK_FOLDER     (Linux or WSL, 16 GB of memory, 2 GB of disk)
# Reads only this repository and that archive. PYTHON names the interpreter (default python); it needs numpy and pandas. JOBS sets how many analyses run at once (default 4).
set -euo pipefail
R="$(cd "$(dirname "$0")/.." && pwd)"; Z="$(cd "$1" && pwd)"; mkdir "$2"; D="$(cd "$2" && pwd)"; L="$D/logs"; mkdir "$L"
PY="${PYTHON:-python}"; JOBS="${JOBS:-4}"; export OPENBLAS_NUM_THREADS=2 OMP_NUM_THREADS=2 MKL_NUM_THREADS=2
die() { echo "STOPPED: $*"; exit 1; }
N="$R/results/confirmation/new_vs_known_r1"; C="$R/results/confirmation/review_checks_r1"; C2="$R/results/confirmation/review_checks_r2"

# the archive must be the one this repository was built with
want=$(awk '$2 == "test2_scores.tar.gz" {print $1}' "$R/data/DATA_RECORD_SHA256SUMS"); [ -n "$want" ] || die "no checksum for test2_scores.tar.gz in data/DATA_RECORD_SHA256SUMS"
[ "$(sha256sum < "$Z/test2_scores.tar.gz" | cut -d' ' -f1)" = "$want" ] || die "test2_scores.tar.gz does not match data/DATA_RECORD_SHA256SUMS"
tar -xzf "$Z/test2_scores.tar.gz" -C "$D"; W="$D/test2"
(cd "$W" && sha256sum -c --quiet SHA256SUMS) || die "files damaged"

# the layout the analysis scripts expect
I="$W/data"; X="$W/scores"; Q="$I/queries.tsv"; T="$I/targets.tsv"
for f in exh.tsv fs.m8 lol.m8 us.tsv; do ln -s "$X/$f" "$X/alone/$f"; done
B="$D/rebuilt/new_vs_known"; V="$D/rebuilt/review_checks"; V2="$D/rebuilt/review_checks_2"; mkdir -p "$B" "$V" "$V2"
A1to5="A1 A2 A3 A4 A5"; for k in $A1to5; do mkdir -p "$W/run/$k"; cp "$W/review_checks/$k/targets.tsv" "$W/review_checks/$k/via.tsv" "$W/run/$k/"; done

# every step is one line: name, then the command; up to $JOBS run at once, and one failure stops the script
pids=(); names=()
job() { local n=$1; shift; while [ "$(jobs -rp | wc -l)" -ge "$JOBS" ]; do sleep 2; done; "$@" > "$L/$n.txt" 2>&1 & pids+=($!); names+=("$n"); }
finish() { local i bad=0; for i in "${!pids[@]}"; do if wait "${pids[$i]}"; then echo "$(date +%T) ${names[$i]} ok"; else echo "FAILED ${names[$i]}"; tail -5 "$L/${names[$i]}.txt"; bad=1; fi; done; pids=(); names=(); [ $bad = 0 ] || die "see $L"; }

# other query orders: join main and extra scores first
for i in 1 2 3; do job merge_alt$i "$PY" -I "$N/alt_merge.py" "$I" "$X" alt$i; done
job subset "$PY" -I "$C/subset.py" "$X" "$W/run" $A1to5
finish

# Test 2
job main     "$PY" -I "$N/analyze.py" "$Q" "$T" "$X" "$B/tables"
job noseq    "$PY" -I "$N/analyze.py" "$Q" "$T" "$X" "$B/tables_noseq" 2000 "$I/aud/id_e3.m8"
job alone    "$PY" -I "$N/analyze.py" "$Q" "$T" "$X/alone" "$B/tables_alone"
for i in 1 2 3; do job alt$i "$PY" -I "$N/analyze.py" "$I/alt/alt$i/queries.tsv" "$T" "$X/alt/alt$i" "$B/tables_alt$i"; done
job embed    "$PY" -I "$N/embed/score.py" "$Q" "$T" "$X" "$B/tables_embed" "$X/emb" "$X/emb/control" "$X/emb/plm_recheck.npy"
job practical "$PY" -I "$N/practical.py" "$I" "$X" "$B/tables_practical"
# follow-up checks
for k in $A1to5; do job $k "$PY" -I "$N/analyze.py" "$Q" "$W/run/$k/targets.tsv" "$W/run/$k" "$V/$k" 2000; done
job contrib  "$PY" -I "$C/contrib.py" "$N/analyze.py" "$Q" "$T" "$X" "$V"
job reader   "$PY" -I "$C2/strict.py"
job facts    "$PY" -I "$C2/facts.py" "$I" "$V2"
job ties     "$PY" -I "$C2/ties.py" test2 "$I" "$X" "$W/review_checks" "$V2"
job lists    "$PY" -I "$C/lists.py" "$N/practical.py" "$I" "$X" "$V"
finish
job practical_ci "$PY" -I "$N/practical_ci.py" "$N" "$I" "$X" "$B/tables_practical"
finish
# 20 random one-target databases (runs 6 processes of its own)
OPENBLAS_NUM_THREADS=1 job draws "$PY" -I "$C/draws.py" "$I" "$X" "$W/review_checks" "$V"
finish

grep -E 'control pairs|NOT REPORTED|earlier batches' "$L/embed.txt" || die "the embedding control did not run"
"$PY" -I "$R/scripts/compare_test2.py" "$R/results/confirmation" "$D/rebuilt" "$L/main.txt" | tee "$L/compare.txt"
