#!/usr/bin/env bash
# Suite G with query and target swapped for Foldseek, US-align and via-align (DaliLite: run_dali_swapped.sh). q/ and t/ are exchanged through links.
set -uo pipefail
source "${BENCH_ROOT:?set BENCH_ROOT to the repository folder}/scripts/env.sh"; E="$W/suiteG_swap"; mkdir -p "$E" "$W/results/suiteG_swap"; ln -sfn "$W/suiteG/t" "$E/q"; ln -sfn "$W/suiteG/q" "$E/t"; cp "$W/suiteG/pairs.tsv" "$W/suiteG/ref.tsv" "$E/"
export G_E="$E" G_O="$W/results/suiteG_swap"; for s in via fs us; do G_NT=5 bash "$P/scripts/run_suiteG.sh" $s; done; wc -l "$G_O"/*.tsv "$G_O"/*.m8