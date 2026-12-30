#!/usr/bin/env bash
# LoL-align, single-domain mode, exhaustive. Usage: run_md0.sh DOMDIR OUTDIR THREADS [MULTIDOMAIN=0]. Restartable: finished batches are kept.
# DOMDIR must already satisfy the project rule (every coordinate within +-999 A); the script checks it and stops otherwise.
set -uo pipefail; D=$1 O=$2 T=$3 MD=${4:-0}; FS=${FS:-foldseek}; mkdir -p "$O/part"; F=query,target,evalue,bits,qtmscore,ttmscore,lddt,alnlen,qlen,tlen
awk 'substr($0,1,6)=="ATOM  "||substr($0,1,6)=="HETATM"{for(j=31;j<=47;j+=8){v=substr($0,j,8)+0;if(v>999||v<-999){print FILENAME;exit 1}}}' "$D"/*.pdb || { echo "coordinate rule broken"; exit 3; }
"$FS" version > "$O/version.txt"; mapfile -t A < <(LC_ALL=C ls "$D"); N=${#A[@]}; echo "$N domains, multidomain=$MD, threads=$T" | tee "$O/config.txt"
for ((i=0;i<N;i+=100)); do n=$(printf %02d $((i/100))); p="$O/part/$n.m8"; [ -s "$p" ] && continue; q="$O/q_$n"; rm -rf "${O:?}/q_$n" "${O:?}/tmp_$n"; mkdir -p "$q"; for f in "${A[@]:i:100}"; do cp "$D/$f" "$q/$f"; done; want=$(( $(ls "$q"|wc -l)*N )); s=$SECONDS
  "$FS" easy-search "$q" "$D" "$p.t" "$O/tmp_$n" --exhaustive-search 1 -e inf --alignment-type 3 --lolalign-multidomain $MD --threads $T --format-output $F > "$O/part/$n.log" 2>&1
  got=$(wc -l < "$p.t"); bad=$(awk -F'\t' '{for(i=3;i<=10;i++) if($i !~ /^-?[0-9]+(\.[0-9]+)?([eE][-+]?[0-9]+)?$/){b++;break}} END{print b+0}' "$p.t"); grep -q -- "MultiDomain Mode *.*$MD" "$O/part/$n.log" || echo "note: flag not echoed in log $n"
  if [ "$got" = "$want" ] && [ "$bad" = 0 ]; then mv "$p.t" "$p"; echo "batch $n ok $got rows $((SECONDS-s)) s"; else echo "BATCH $n STOPPED: $got of $want rows, $bad unparsable"; exit 4; fi; rm -rf "${O:?}/q_$n" "${O:?}/tmp_$n"; done; echo "COMPLETE $(cat "$O"/part/*.m8 | wc -l) rows"
