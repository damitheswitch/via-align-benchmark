#!/usr/bin/env bash
# Reruns DaliLite for the 26 corrected-B2 files with coordinates >= 1000 A, moved by whole angstroms towards the origin, against all 1,708 domains in both directions (3% of the original run).
# Writes only reruns/dali_corrected_rows.tsv.gz; published results are not touched.
source "${BENCH_ROOT:?set BENCH_ROOT to the repository folder}/scripts/env.sh"; set -euo pipefail; A="$P/results/confirmation/b2_provenance_audit_r1"; T=/tmp/b2dalifix; renice -n 19 $$ >/dev/null
mkdir $T $T/dom; cp "$W"/data/b2fix/dom/*.pdb $T/dom/; tail -n +2 "$A/reruns/large_coordinates/files.tsv" | tr -d '\r' > $T/big; while read -r f; do cp /tmp/b2large/moved/$f $T/dom/$f; done < $T/big
ls $T/dom | awk 'NR==FNR{b[$1]=1;l[++n]=$1;next} {for(i=1;i<=n;i++) if(l[i]!=$1){print l[i]"\t"$1; if(!($1 in b)) print $1"\t"l[i]}}' $T/big - > $T/pairs; wc -l $T/pairs
bash "$P/scripts/dali_pairs.sh" $T/dom $T/pairs $T/out ${1:-9} 2>&1 | tail -6; gzip -nc $T/out/dali_results.tsv > "$A/reruns/dali_corrected_rows.tsv.gz"; echo done
