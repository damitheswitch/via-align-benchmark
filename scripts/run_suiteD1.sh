#!/usr/bin/env bash
# Suite D1: circular permutation pairs, all tools.
set -euo pipefail
source "${BENCH_ROOT:?set BENCH_ROOT to the repository folder}/scripts/env.sh"
D="$W/suiteD"; O="$W/results/suiteD1"; mkdir -p "$O"
RP() { python -I "$P/scripts/run_pairs.py" "$@"; }
RP "$D/pairs.tsv" "$O/main" --tools via,usalign,foldseek
RP "$D/pairs.tsv" "$O/us_cp" --tools usalign --us-extra="-mm 3"
# DALI wants one folder; files already live in $D/structs
awk -F'\t' '{n=split($1,a,"/"); m=split($2,b,"/"); print a[n]"\t"b[m]}' "$D/pairs.tsv" > "$O/dali_pairs.tsv"
bash "$P/scripts/dali_pairs.sh" "$D/structs" "$O/dali_pairs.tsv" "$O/dali" "$(nproc)"
mkdir -p "$P/results/suiteD1"; cp -r "$O"/main "$O"/us_cp "$P/results/suiteD1/"; cp "$O"/dali/dali_results.tsv "$O"/dali/timing.txt "$P/results/suiteD1/"
cp "$D/pairs_meta.tsv" "$P/results/suiteD1/"
echo done
