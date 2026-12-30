#!/usr/bin/env bash
# GTalign 1.1.2 (CPU) on Suite G (each pair on its own, both directions) and Suite B2 (every query against every domain). Restartable: finished parts are kept.
# Settings fixed in EXPERIMENT_LOG.md before scoring: main = --speed=1 --pre-score=0; def = program defaults (--speed=9 --pre-score=0.4). All results reported (-s 0).
# Always 6 threads per process: scores change slightly with the thread count. OMP_WAIT_POLICY=passive only stops idle threads from spinning.
# Usage: run_gtalign.sh g | b2 main | b2 def | repeat | b
# b = Suite B (369 domains, all-vs-all, main setting), added for the "2026" column of Table S5: 19 of its domains are not in B2
set -uo pipefail
source "${BENCH_ROOT:?set BENCH_ROOT to the repository folder}/scripts/env.sh"
export LD_LIBRARY_PATH="$CONDA_PREFIX/lib" OMP_WAIT_POLICY=passive GOMP_SPINCOUNT=0 P W; export GT=~/src/gtalign_mp D="$W/data/suiteB2/dom" O="$W/results/gtalign"; mkdir -p "$O/part" "$O/batch" "$O/tmp"
export COMMON="-s 0 --mol=0 --outfmt=1 --dev-min-length=3 --dev-mem=4000 --cpu-threads=6 --cpu-threads-reading=1"
opt() { [ "$1" = main ] && echo "--speed=1 --pre-score=0" || echo "--speed=9 --pre-score=0.4"; }; export -f opt
# GTalign sometimes freezes for good (no CPU use; the same input works when run again): restart it if its CPU time stands still for 40 s, at most 6 tries
guard() { local log=$1 try pid c0 c1 rc; shift
  for try in 1 2 3 4 5 6; do
    "$@" > "$log" 2>&1 & pid=$!; c0=-1
    for ((k=0;;k++)); do
      sleep 0.2; kill -0 $pid 2>/dev/null || break
      if (( k % 200 == 199 )); then c1=$(awk '{print $14+$15}' /proc/$pid/stat 2>/dev/null || echo x); [ "$c1" = "$c0" ] && { kill -9 $pid; echo "$(date +%T) froze, try $try: $log" >> "$O/freezes.log"; break; }; c0=$c1; fi
    done
    wait $pid 2>/dev/null; rc=$?; [ $rc -eq 0 ] && return 0
  done; return 1; }; export -f guard
b2one() { # setting batch outname
  local o="$O/part/$3.tsv"; [ -s "$o" ] && return 0; local t="$O/tmp/$3"; rm -rf "$t"; mkdir -p "$t"
  guard "$t.log" nice -n 5 $GT --qrs="${BD:-$O/batch}/$2" --rfs="$D" -o "$t" $(opt $1) $COMMON --nhits=5000 --nalns=1 || { echo "FAILED $3"; return 1; }
  python -I "$P/scripts/gtalign_parse.py" summary "$t" "$o" && rm -rf "$t"; }
gone() { # setting direction name
  local a=q b=t; [ $2 = rev ] && { a=t; b=q; }; local t="$O/g_$1_$2/$3"; compgen -G "$t/*.json" >/dev/null && return 0; mkdir -p "$t"
  guard "$t.log" $GT --qrs="$W/suiteG/$a/$3.ent" --rfs="$W/suiteG/$b/$3.ent" -o "$t" $(opt $1) $COMMON || echo "FAILED $1 $2 $3"; }
export -f b2one gone
if [ ! -d "$O/batch/b99" ]; then ls "$D" | shuf --random-source=<(yes 11) | awk -v D="$D" -v O="$O" '{d=sprintf("%s/batch/b%02d",O,NR%100); print "mkdir -p " d "; cp " D "/" $1 " " d "/"}' | bash; fi
echo "batches $(ls "$O/batch" | wc -l), queries $(ls "$O"/batch/* | grep -c pdb)"
case $1 in
  g) for s in main def; do for x in fwd rev; do tail -n +2 "$W/suiteG/pairs.tsv" | cut -f3 | xargs -P 3 -I{} bash -c "gone $s $x {}"; python -I "$P/scripts/gtalign_parse.py" aln "$O/g_${s}_$x" "$O/g_${s}_$x.tsv"; done; done ;;
  b2) ls "$O/batch" | xargs -P 3 -I{} bash -c "b2one $2 {} $2_{}"; echo "parts $(ls "$O"/part/$2_b*.tsv | wc -l)/100" ;;
  b) export D="$W/data/suiteB/dom" BD="$O/batchB"; [ -d "$BD/b09" ] || ls "$D" | shuf --random-source=<(yes 11) | awk -v D="$D" -v O="$BD" '{d=sprintf("%s/b%02d",O,NR%10); print "mkdir -p " d "; cp " D "/" $1 " " d "/"}' | bash
     echo "B queries $(ls "$BD"/* | grep -c pdb)"; ls "$BD" | xargs -P 3 -I{} bash -c "b2one main {} sB_{}"; echo "parts $(ls "$O"/part/sB_b*.tsv | wc -l)/10" ;;
  repeat) for i in 00 01 02; do echo "b$i"; done | xargs -P 3 -I{} bash -c "b2one main {} rep_{}" ;;
esac
echo "DONE $* $(date +%T)"