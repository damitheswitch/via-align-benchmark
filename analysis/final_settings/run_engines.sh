#!/usr/bin/env bash
# Foldseek iterative with the recommended --num-iterations 0, and Reseek 3.01. Usage: run_engines.sh DOMDIR OUTDIR THREADS RESEEK_BINARY
# DOMDIR must satisfy the project rule (every coordinate within +-999 A). Stops on a bad coordinate, a repeated pair, a score that is not a number, or more than about 1% of queries without a hit.
set -euo pipefail; D=$1 O=$2 T=$3 R=$4; mkdir -p "$O"; N=$(ls "$D" | wc -l); NUM='^-?[0-9]+([.][0-9]+)?([eE][-+]?[0-9]+)?$'
awk 'substr($0,1,6)=="ATOM  "||substr($0,1,6)=="HETATM"{for(j=31;j<=47;j+=8){v=substr($0,j,8)+0;if(v>999||v<-999){print FILENAME;exit 1}}}' "$D"/*.pdb || { echo "STOPPED: coordinate rule broken"; exit 3; }
parse() { local b; b=$(awk -F'\t' -v c="$2" -v re="$NUM" 'BEGIN{n=split(c,k,",")} {for(i=1;i<=n;i++) if($k[i] !~ re){b++;break}} END{print b+0}' "$1"); [ "$b" = 0 ] || { echo "STOPPED: $b unparsable rows in $1"; exit 4; }; }
once() { [ "$(cut -f1,2 "$1" | sort | uniq -d | wc -l)" = 0 ] || { echo "STOPPED: repeated pairs in $1"; exit 5; }; local m=$((N-$(cut -f1 "$1" | sort -u | wc -l))); [ "$m" = 0 ] || echo "note: $m of $N queries have no hit in $1 (scored as not found)"; [ "$m" -le $((N/100+1)) ] || { echo "STOPPED: too many queries missing"; exit 6; }; }
if [ ! -s "$O/fs_iter0.m8" ]; then rm -rf "${O:?}/tmp"; foldseek easy-search "$D" "$D" "$O/fs_iter0.t" "$O/tmp" --num-iterations 0 -e 10 --max-seqs 2000 --threads "$T" --format-output query,target,evalue,bits,alntmscore,prob,alnlen,qlen,tlen > "$O/fs_iter0.log" 2>&1; rm -rf "${O:?}/tmp"; parse "$O/fs_iter0.t" 3,4,5,6,7,8,9; once "$O/fs_iter0.t"; mv "$O/fs_iter0.t" "$O/fs_iter0.m8"; fi
if [ ! -s "$O/reseek3.tsv" ]; then "$R" -convert "$D" -bcb "$O/r3.bcb" > "$O/reseek3_convert.log" 2>&1
  "$R" -search "$O/r3.bcb" -db "$O/r3.bcb" -sensitive -stats superfamily -pvalue 1 -columns query+target+pvalue+qlo+qhi+ql+tlo+thi+tl -output "$O/reseek3.p" -threads "$T" > "$O/reseek3.log" 2>&1; parse "$O/reseek3.p" 3,4,5,6,7,8,9; once "$O/reseek3.p"
  # same columns as the 2.6 file (query target evalue aq qlo qhi ql tlo thi tl), with -log10(P) where AQ was, so the paper scripts can read it unchanged
  awk -F'\t' -v OFS='\t' '{p=$3+0; if(p<1e-300)p=1e-300; print $1,$2,$3,sprintf("%.6f",-log(p)/log(10)),$4,$5,$6,$7,$8,$9}' "$O/reseek3.p" > "$O/reseek3.t"; mv "$O/reseek3.t" "$O/reseek3.tsv"; fi
echo "$N domains: iterative 0 $(wc -l < "$O/fs_iter0.m8") rows, Reseek 3.01 $(wc -l < "$O/reseek3.tsv") rows"
