#!/usr/bin/env bash
# Rebuilds tables of suites C, C2, C3, D1, D2, E, F and G from the stored raw outputs, without running an engine, and compares them with results_v1/.
# Usage: bash scripts/reproduce_other_suites.sh FOLDER_WITH_raw_other_suites.tar.gz NEW_WORK_FOLDER [THIRD_PARTY_FOLDER]
# THIRD_PARTY_FOLDER is the work folder in which you fetched and prepared SCOPe, MALIDUP and MALISAM (DATA_SOURCES.md). It must hold data/scope/labels.tsv, suiteE/domains.tsv and suiteG/ref.tsv.
# Without it only suites C, C2 and D1 (DaliLite directions) are rebuilt, because the others need those labels or reference alignments.
set -euo pipefail
R="$(cd "$(dirname "$0")/.." && pwd)"; Z="$(cd "$1" && pwd)"; mkdir "$2"; D="$(cd "$2" && pwd)"; X="${3:-}"; L="$D/logs"; O="$D/out"; mkdir -p "$L" "$O"
die() { echo "STOPPED: $*"; exit 1; }; run() { local n=$1; shift; "$@" > "$L/$n.txt" 2>&1 || { tail -5 "$L/$n.txt"; die "$n"; }; echo "$(date +%T) $n ok"; }
tar -xzf "$Z/raw_other_suites.tar.gz" -C "$D"; W="$D/raw_other_suites"; (cd "$W" && sha256sum -c --quiet SHA256SUMS) || die "raw files damaged"
S="python -I $R/scripts"; p=(); go() { run "$@" & p+=($!); }
ln -sfn "$W/results/suiteC/dali_rev" "$W/suiteC/dali_rev" ; ln -sfn "$W/results/suiteC2/dali_rev" "$W/suiteC2/dali_rev"; ln -sfn "$W/results/suiteD1/dali_rev" "$W/suiteD1/dali_rev"
mkdir -p "$O/suiteC" "$O/suiteD1"
go C $S/analyze_suiteC.py "$W/suiteC" "$O/suiteC"
go C2 $S/analyze_suiteC2.py "$W/suiteC2/pairs.tsv" "$W/suiteC2" "$O/suiteC2"
go D1 $S/analyze_suiteD1_directions.py "$R" "$W/suiteD1" "$O/suiteD1/d1_directions.tsv"
if [ -n "$X" ]; then
  mkdir -p "$W/data/scope"; cp "$X/data/scope/labels.tsv" "$W/data/scope/"; cp "$X/suiteE/domains.tsv" "$W/suiteE/"; mkdir -p "$W/suiteG"; cp "$X/suiteG/ref.tsv" "$W/suiteG/"
  # the scripts look up which structures were in a set; empty files with the listed names are enough
  zcat "$R/data/input_manifests/not_redistributed.tsv.gz" | cut -f1 | grep -E '^suite(C3/t|E/core|E/rq|E/rt)/' | while read -r f; do mkdir -p "$W/$(dirname "$f")"; : > "$W/$f"; done
  go C3 $S/analyze_suiteC3.py "$W" "$O/suiteC3"
  go D2 $S/analyze_suiteD2.py "$W/suiteD2" "$W/data/scope/labels.tsv" "$O/suiteD2_summary.tsv"
  go E $S/analyze_suiteE.py "$W/suiteE" "$W/suiteE" "$R/results_v1/suiteB/suiteB2_summary.tsv" "$O/suiteE" "$W/data/scope/labels.tsv"
  go F $S/analyze_suiteF.py "$W/results/suiteF" "$W/data/scope/labels.tsv" "$O/suiteF"
  go G $S/analyze_suiteG.py "$W/suiteG" "$W/results/suiteG" "$O/suiteG"
  go G_both $S/analyze_suiteG_bidir.py "$W/suiteG" "$W/results/suiteG" "$W/results/suiteG_swap" "$R/scripts/analyze_suiteG.py" "$O/suiteG_both"
fi
for q in "${p[@]}"; do wait "$q" || die "a suite failed, see above"; done
M="$D/matched/results/suiteC"; mkdir -p "$M"; cp "$O/suiteC/suiteC_merged.tsv" "$M/"; run C_matched $S/analyze_suiteC_matched.py "$D/matched"; mv "$M"/suiteC_{detection_matched,lengths,arms}.tsv "$O/suiteC/"
if [ -n "$X" ]; then run C3_borderline $S/analyze_suiteC3_borderline.py "$O/suiteC3" "$O/suiteC3/c3_borderline.tsv"; mkdir -p "$O/suiteD2"; mv "$O/suiteD2_summary.tsv" "$O/suiteD2/"; mv "$O/suiteG_both"/g_{direction,f1_bidir,pairs_bidir}.tsv "$O/suiteG/"; rm -r "$O/suiteG_both"; fi
python -I "$R/scripts/compare_tables.py" "$R/results_v1" "$O" "$([ -n "$X" ] && echo other || echo other_free)" | tee "$L/compare.txt"
