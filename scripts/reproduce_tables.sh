#!/usr/bin/env bash
# Rebuilds every B2, B, H and GTalign table of results_v1/ from the raw scores of the data record, without running an engine, and compares them with the shipped tables.
# Usage: bash scripts/reproduce_tables.sh FOLDER_WITH_raw_holdout.tar.gz NEW_WORK_FOLDER     (Linux or WSL, a case-sensitive file system, 16 GB of memory, 15 GB of disk, about 25 minutes)
# Reads only this repository and that archive. Needs python 3.11 with numpy, pandas, scipy, scikit-learn, statsmodels.
set -euo pipefail
R="$(cd "$(dirname "$0")/.." && pwd)"; Z="$(cd "$1" && pwd)"; mkdir "$2"; D="$(cd "$2" && pwd)"; L="$D/logs"; mkdir "$L"
die() { echo "STOPPED: $*"; exit 1; }; run() { local n=$1; shift; "$@" > "$L/$n.txt" 2>&1 || { tail -5 "$L/$n.txt"; die "$n"; }; echo "$(date +%T) $n ok"; }
touch "$D/aB"; [ ! -e "$D/ab" ] || die "$D ignores case; domain names such as e8zdjM1 and e8zdjm1 would overwrite each other"
tar -xzf "$Z/raw_holdout.tar.gz" -C "$D"; W="$D/raw_holdout"; (cd "$W" && sha256sum -c --quiet SHA256SUMS) || die "raw files damaged"
# Three views of the raw files. Only iterative Foldseek, Reseek and LoL-align differ: final = settings 0, 3.01, mode 0; md0 = 3 rounds, 2.6, mode 0; recut = 3 rounds, 2.6, mode 1
view() { local v="$D/view_$1" s f b; mkdir -p "$v/results/suiteH_b2fix/seq"; ln -s "$W/data" "$v/data"
  for s in b2fix bfix; do ln -s "$W/results/gt_$s" "$v/results/gt_$s"; mkdir "$v/results/$s"
    for f in "$W/results/$s"/*; do b=$(basename "$f"); case $b in lol|fs_iter.m8|reseek.tsv) ;; *) ln -s "$f" "$v/results/$s/$b";; esac; done
    if [ "$1" = final ]; then ln -s "$W/final_rows/$s/fs_iter0.m8" "$v/results/$s/fs_iter.m8"; ln -s "$W/final_rows/$s/reseek3.tsv" "$v/results/$s/reseek.tsv"; else ln -s "$W/results/$s/fs_iter.m8" "$W/results/$s/reseek.tsv" "$v/results/$s/"; fi
    if [ "$1" = recut ]; then ln -s "$W/results/$s/lol" "$v/results/$s/lol"; else ln -s "$W/md0/lol/$s/part" "$v/results/$s/lol"; fi; done
  cat "$v"/results/b2fix/lol/*.m8 > "$v/results/b2fix/lol_all.m8"; for f in "$W"/results/suiteH_b2fix/*; do [ -d "$f" ] || ln -s "$f" "$v/results/suiteH_b2fix/"; done; ln -s "$W"/results/suiteH_b2fix/seq/*.m8 "$v/results/suiteH_b2fix/seq/"; }
C="$D/rebuilt"; A="$C/results/confirmation/v1_audit_fixes_r1"; S="$A/suiteB2"; T="$R/scripts/holdout_tables"; mkdir -p "$S" "$C/results/confirmation/final_rows_r1/headline" "$C/results/confirmation/lol_md0_r1/headline" "$C/analysis/corrected_holdout/after_gtalign"
for v in final md0 recut; do view $v; done
for v in final md0 recut; do N="$C/results_$v"; O="$D/view_$v"; mkdir -p "$N/suiteH" "$N/gtalign"
  run h_$v python -I "$T/h.py" "$R" "$O" "$N/suiteH"
  p=(); for n in matched round2 round3; do run ${n}_$v python -I "$T/$n.py" "$R" "$O" "$N/suiteH" & p+=($!); done; for q in "${p[@]}"; do wait $q || die "a step of view $v"; done
  run gt_b2_$v python -I "$T/gt_b2.py" "$R" "$O" "$N/gtalign"; run recall_ci_$v python -I "$T/recall_ci.py" "$R" "$O" "$N/gtalign"; done
# summary tables with coverage; the extra tool settings are added as further runs
set_() { run "summary_$3" python -I "$R/scripts/analyze_suiteB2.py" "$W/data/$1/final/$2" "$D/view_final/results/$1" "$S/fixed/$3" "lol:LoL-align mode 0 (bits)=$W/md0/lol/$1/part/*.m8" "lol:LoL-align mode 1 (bits)=$W/results/$1/lol/*.m8" "gt:GTalign (TM, longer)=$W/results/gt_$1/part/main_b*.tsv" "fs:Foldseek iterative 3 (bits)=$W/results/$1/fs_iter.m8" "reseek:Reseek 2.6 (AQ)=$W/results/$1/reseek.tsv"; }
set_ bfix suiteB_domains.tsv suiteB; set_ b2fix suiteB_domains.tsv suiteB2; set_ b2fix indep_domains.tsv suiteB2_indep
# headline tables (search with the print cut-off lowered)
hd() { run "headline_$1_$2_${4:-alone}" env BENCH_WORK="$D/view_$1" BENCH_OUT="$C/$3" python -I "$R/scripts/headline_tables.py" $2 ${4:-}; }
H=results/confirmation; for s in bfix b2fix; do hd final $s $H/final_rows_r1/headline; hd md0 $s $H/lol_md0_r1/headline; hd md0 $s $H/lol_md0_r1/headline hop; hd recut $s analysis/corrected_holdout/after_gtalign; done
# sensitivity tables
cp "$R/results_v1/sensitivity/excluded_domains.tsv" "$S/"   # an input: made from the coordinate files by scripts/sensitivity/exclusions.py
for s in b2fix bfix; do run load_$s python -I "$R/scripts/sensitivity/load_scores.py" "$W" $s "$D/cache_$s"; run audit_$s python -I "$R/scripts/sensitivity/b2_audit.py" "$W" $s "$D/cache_$s" "$S" 6; done
run low_fpr python -I "$R/scripts/sensitivity/low_fpr_conflicts.py" "$W" "$D/cache_b2fix" "$S"; run easy_pairs python -I "$R/scripts/sensitivity/easy_pairs.py" "$W/data/b2fix/final/suiteB_domains.tsv" "$S/easy_pairs.tsv"
N="$C/results/confirmation/review_fixes_r1"; mkdir -p "$N"; for s in b2fix bfix; do run mean_tm_$s python -I "$R/scripts/sensitivity/mean_tm.py" "$D/view_final" $s "$N"; done
run assemble python -I "$R/scripts/build_results_v1.py" "$C" holdout
# achieved false hits and ties of Test 1
K="$R/results/confirmation/review_checks_r2"; run ties python -I "$K/ties.py" test1 "$W" "$D/ties"
for f in budgets_test1 ties_test1; do cmp "$K/tables/$f.tsv" "$D/ties/$f.tsv" || die "$f.tsv differs from the shipped table"; echo "same    $f.tsv"; done
python -I "$R/scripts/compare_tables.py" "$R/results_v1" "$C/results_v1" holdout | tee "$L/compare.txt"
