#!/usr/bin/env bash
# Reseek on Suite B with normal settings (the first run used -evalue 1e9, which lists spurious ~7-residue alignments).
set -uo pipefail
source "${BENCH_ROOT:?set BENCH_ROOT to the repository folder}/scripts/env.sh"
O="$W/results/suiteB"; B="$O/reseek.bca"
reseek -help 2>&1 | grep -A22 -- "-columns"
C="-columns query+target+evalue+aq+qlo+qhi+ql+tlo+thi+tl"
reseek -search "$B" -db "$B" -output "$O/reseek_sens.tsv" $C -sensitive -threads 22 > "$O/reseek_sens.log" 2>&1; echo "sens rc=$?"
reseek -search "$B" -db "$B" -output "$O/reseek_vs.tsv" $C -verysensitive -threads 22 > "$O/reseek_vs.log" 2>&1; echo "vs rc=$?"
reseek -search "$B" -db "$B" -output "$O/reseek_vs10.tsv" $C -verysensitive -evalue 10 -threads 22 > "$O/reseek_vs10.log" 2>&1; echo "vs10 rc=$?"
for f in reseek_sens reseek_vs reseek_vs10; do
  echo "$f rows=$(wc -l < "$O/$f.tsv")"
  awk -F'\t' '$1!=$2{print $3}' "$O/$f.tsv" | sort -g | awk '{a[NR]=$1} END{print "  E min/median/max", a[1], a[int((NR+1)/2)], a[NR]}'
  python -I "$P/scripts/check_reseek.py" "$P/data/suiteB/suiteB_domains.tsv" "$O/$f.tsv" | sed 's/^/  /'
done
