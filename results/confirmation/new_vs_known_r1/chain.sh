#!/bin/bash
# Everything after select.py, in order; stops at the first failure. Finished parts are not repeated.
set -euo pipefail; R="$(cd "$(dirname "$0")" && pwd)"; W=$HOME/vabench; O=$W/data/nvk_r1; X=$W/results/nvk_r1; mkdir -p $X; say(){ echo "$(date +%T) $*"; }
while pgrep -f "new_vs_known_r1/fetch.sh" >/dev/null; do sleep 15; done; bash "$R/fetch.sh"
[ -s $O/cut/cut.tsv ] || nice $HOME/micromamba/envs/suiteb/bin/python -I "$W/cut_nvk.py" $O/target_candidates.tsv $W/data/suiteB/pdb_seqres.txt.gz $O/cif $O/cut; say "cut"
[ -s $O/targets.tsv ] || $HOME/micromamba/envs/vabench/bin/python -I "$R/prep.py" $W $O
( for s in via fs lol; do bash "$R/run.sh" $O/q $O/t $X $s 4 || exit 1; done ) & a=$!; bash "$R/run.sh" $O/q $O/t $X us 4 & b=$!; wait $a; say "via, fs, lol done"
ORDER=tac PART=1 bash "$R/run.sh" $O/q $O/t $X us 4 & c=$!; wait $c; wait $b; say "all tools done"
nice $HOME/micromamba/envs/vabench/bin/python -I "$R/analyze.py" $O/queries.tsv $O/targets.tsv $X $X/tables
