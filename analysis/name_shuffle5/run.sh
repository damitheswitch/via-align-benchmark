#!/bin/bash
# run.sh ARM : via-align search on one arm; ARM=fs3di runs structure-letter Foldseek on the true names
set -uo pipefail
v=$1; D=$HOME/vabench/data/shuffle5_r1; O=$HOME/vabench/results/shuffle5_r1/$v; mkdir -p "$O"; export PATH=$HOME/micromamba/envs/vabench/bin:$PATH
if [ "$v" = fs3di ]; then nice -n 15 foldseek easy-search $D/true $D/true $O/fs.m8 $O/tmp --exhaustive-search 1 -e inf --alignment-type 0 --threads 4 -v 1 --format-output query,target,evalue,bits || exit 1
else va(){ nice -n 15 via-align "$@"; [ $? -le 1 ]; }; va createdb $D/$v $O/db && va search $O/db $O/db $O/via.tsv --min-score -20 -t 4 || exit 1; fi
echo done > $O/ok
