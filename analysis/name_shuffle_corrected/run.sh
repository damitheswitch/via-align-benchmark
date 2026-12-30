#!/bin/bash
# run.sh VARIANT : VIA search and Foldseek on one version of the files
v=$1; D=$HOME/vabench/data/why/$v; O=$HOME/vabench/results/why/$v; mkdir -p "$O"; export PATH=$HOME/micromamba/envs/vabench/bin:$PATH
va() { nice -n 5 via-align "$@"; [ $? -le 1 ]; }
[ -s "$O/ok" ] && exit; command -v via-align foldseek >/dev/null || { echo "tools not on path"; exit 1; }
va createdb "$D" "$O/db" && va search "$O/db" "$O/db" "$O/via.tsv" --min-score -20 -t 4 && nice -n 5 foldseek easy-search "$D" "$D" "$O/fs.m8" "$O/tmp" --exhaustive-search 1 -e inf --threads 4 -v 1 --format-output query,target,evalue,bits && echo done > "$O/ok"
