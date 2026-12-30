#!/usr/bin/env bash
# One arm of the hidden-names test, lowest priority. Usage: run_arm.sh ARM [threads]
source "${BENCH_ROOT:?set BENCH_ROOT to the repository folder}/scripts/env.sh"; set -euo pipefail
A=$1; T=${2:-2}; D="$W/data/early_arms/$A"; O="$W/results/early_names"; mkdir -p "$O/db"
[ -e "$O/$A.done" ] && exit 0
/usr/bin/time -f "createdb %U user s %e s wall" nice -n 19 via-align createdb "$D" "$O/db/$A" -t $T >"$O/$A.log" 2>&1 || nice -n 19 via-align createdb "$D" "$O/db/$A" >>"$O/$A.log" 2>&1
/usr/bin/time -f "search %U user s %e s wall" nice -n 19 via-align search "$O/db/$A" "$O/db/$A" "$O/$A.tsv" --min-score -20 -t $T >>"$O/$A.log" 2>&1
touch "$O/$A.done"; tail -4 "$O/$A.log"
