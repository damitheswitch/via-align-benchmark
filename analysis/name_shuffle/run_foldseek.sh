#!/usr/bin/env bash
# Exhaustive Foldseek, lowest priority. Usage: run_foldseek.sh NAME TYPE DIR [threads]   (TYPE 0 = structure letters only, 2 = structure letters + amino acids)
source "${BENCH_ROOT:?set BENCH_ROOT to the repository folder}/scripts/env.sh"; set -euo pipefail
N=$1; O="$W/results/early_names"; mkdir -p "$O"; [ -s "$O/$N.m8" ] && exit 0
/usr/bin/time -f "%U user s %e s wall" nice -n 19 foldseek easy-search "$3" "$3" "$O/$N.part" "$O/tmp_$N" --exhaustive-search 1 -e inf --alignment-type $2 --threads ${4:-1} --format-output query,target,evalue,bits -v 1 >"$O/$N.log" 2>&1
mv "$O/$N.part" "$O/$N.m8"; rm -rf "$O/tmp_$N"; tail -1 "$O/$N.log"
