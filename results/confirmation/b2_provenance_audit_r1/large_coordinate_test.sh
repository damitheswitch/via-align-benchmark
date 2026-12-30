#!/usr/bin/env bash
# ARCHIVAL. This diagnostic was run in December 2026. Its "orig" arm reads files with coordinates of 1000 A or more on purpose, to see which engines misread them. Never score a benchmark that way.
# The engine steps now use only the "moved" files and stop if a coordinate lies outside +-999 A. ARMS="orig moved" repeats the old comparison (needed by "sum").
# 26 corrected B2 files have coordinates >= 1000 A, which fill their 8-character PDB column. Does any engine misread them?
# Same pairs twice: files as used ("orig") and with these files moved by whole angstroms towards the origin ("moved": same shape, same decimals). Only the affected hard pairs. Usage: large_coordinate_test.sh prep|fast|us|dali|gt|sum
source "${BENCH_ROOT:?set BENCH_ROOT to the repository folder}/scripts/env.sh"; set -uo pipefail; A="$P/results/confirmation/b2_provenance_audit_r1"; O="$A/reruns/large_coordinates"; mkdir -p "$O"; T=/tmp/b2large; NT=6; renice -n 19 $$ >/dev/null
ARMS="${ARMS:-moved}"
within() { for d in "$@"; do python -I - "$d" <<'PY' || exit 1
import os,sys
for f in sorted(os.listdir(sys.argv[1])):
    for l in open(f"{sys.argv[1]}/{f}"):
        if l[:6] in("ATOM  ","HETATM") and not all(abs(float(l[30+8*i:38+8*i]))<=999 for i in range(3)): sys.exit(f"STOPPED: {f} has a coordinate outside +-999 A")
PY
done; }
case $1 in fast|us|dali|gt|gtrepeat) within $T/moved $T/moved_q;; esac
case $1 in
prep) rm -rf $T; mkdir -p $T; python -I - "$W" $T "$O" <<'PY'
import os,sys,numpy as np,pandas as pd
W,T,O=sys.argv[1:]; D=f"{W}/data/b2fix/dom"; t=pd.read_csv(f"{W}/data/b2fix/final/suiteB_domains.tsv",sep="\t",dtype=str); big=[]
xyz=lambda l:[float(l[30+8*i:38+8*i]) for i in range(3)]
for f in sorted(os.listdir(D)):
    if any(max(xyz(l))>=1000 or min(xyz(l))<=-1000 for l in open(f"{D}/{f}") if l[:6] in("ATOM  ","HETATM")): big.append(f)
B=t[t.domain_file.isin(big)]; R=[]
for r in B.itertuples():
    for o in t[(t.h_id==r.h_id)&(t.f_id!=r.f_id)].itertuples(): R+=[(r.domain_file,o.domain_file),(o.domain_file,r.domain_file)]
R=sorted(set(R)); pd.DataFrame(R).to_csv(f"{T}/pairs",sep="\t",index=False,header=False); need=sorted({x for p in R for x in p}|set(big))
for k in ("orig","moved"):
    os.makedirs(f"{T}/{k}"); os.makedirs(f"{T}/{k}_q")
    for f in need:
        L=open(f"{D}/{f}").read().split("\n")
        if k=="moved" and f in big:
            s=np.round(np.mean([xyz(l) for l in L if l[:4]=="ATOM"],0)); L=[l[:30]+"".join("%8.3f"%(c-m) for c,m in zip(xyz(l),s))+l[54:] if l[:6] in("ATOM  ","HETATM") else l for l in L]
        open(f"{T}/{k}/{f}","w").write("\n".join(L)); f in big and open(f"{T}/{k}_q/{f}","w").write("\n".join(L))
pd.DataFrame(dict(file=big)).to_csv(O+"/files.tsv",sep="\t",index=False); print("files",len(big),"affected hard pairs",len({tuple(sorted(p)) for p in R}),"domains needed",len(need))
PY
;;
fast) for k in $ARMS; do foldseek easy-search $T/${k}_q $T/$k "$O/fs_$k.m8" $T/tf_$k --exhaustive-search 1 -e inf --format-output query,target,bits,evalue --threads $NT -v 1; foldseek easy-search $T/${k}_q $T/$k "$O/lol_$k.m8" $T/tl_$k --exhaustive-search 1 -e inf --alignment-type 3 --format-output query,target,bits,evalue --threads $NT -v 1
  foldseek easy-search $T/${k}_q $T/$k "$O/fstm_$k.m8" $T/tt_$k --exhaustive-search 1 -e inf --alignment-type 1 --format-output query,target,evalue,bits --threads $NT -v 1
  via-align createdb $T/$k $T/v_$k > /dev/null 2>&1; via-align search $T/${k}_q $T/v_$k $T/ve_$k.tsv --exhaustive --min-z off -t $NT >/dev/null 2>&1; tail -n +2 $T/ve_$k.tsv | cut -f1,2,4,5 > "$O/viaz_$k.m8"; via-align search $T/${k}_q $T/v_$k $T/vs_$k.tsv --min-score -20 -t $NT > /dev/null 2>&1; tail -n +2 $T/vs_$k.tsv | cut -f1,2,15,4 > "$O/vias_$k.m8"
  reseek -convert $T/$k/ -bca $T/$k.bca 2>/dev/null; reseek -convert $T/${k}_q/ -bca $T/${k}_q.bca 2>/dev/null; reseek -search $T/${k}_q.bca -db $T/$k.bca -output "$O/reseek_$k.m8" -columns query+target+aq+evalue -evalue 1e9 -verysensitive -threads $NT 2>/dev/null; done ;;
us) for k in $ARMS; do awk -F'\t' '{print $1" "$2}' $T/pairs | xargs -P 8 -L 1 sh -c "USalign $T/$k/\$0 $T/$k/\$1 -outfmt 2 | grep -v '^#' | awk '{m=(\$3<\$4)?\$3:\$4; print \$1\"\t\"\$2\"\t\"m\"\t\"\$5}'" > "$O/us_$k.m8"; done ;;
dali) for k in $ARMS; do bash "$P/scripts/dali_pairs.sh" $T/$k $T/pairs $T/d_$k 8 2>&1 | tail -1; cp $T/d_$k/dali_results.tsv "$O/dali_$k.tsv"; done ;;
sum) python -I "$A/large_coordinate_summary.py" "$W" "$A/reruns" ;;
gt|gtrepeat) export LD_LIBRARY_PATH="$CONDA_PREFIX/lib" OMP_WAIT_POLICY=passive GOMP_SPINCOUNT=0  # all 26 files as queries, two hard partners of each as targets; fast setting: this tests reading, not accuracy
  sort -u $T/pairs | awk -F'\t' 'NR==FNR{b[$1]=1;next} ($1 in b)&&n[$1]++<2{print $2}' <(tail -n +2 "$O/files.tsv" | tr -d '\r') - | sort -u > $T/gt_refs
  [ $1 = gt ] && K="$ARMS" || K=orig; for k in $K; do N=$k; [ $1 = gtrepeat ] && N=repeat; rm -rf $T/r_$k $T/g_$k; mkdir $T/r_$k $T/g_$k; while read -r f; do cp $T/$k/$f $T/r_$k/; done < $T/gt_refs; for t in 1 2 3; do timeout 100 ~/src/gtalign_mp --qrs=$T/${k}_q --rfs=$T/r_$k -o $T/g_$k --speed=9 --pre-score=0 -s 0 --mol=0 --outfmt=1 --dev-min-length=3 --dev-mem=4000 --cpu-threads=6 --cpu-threads-reading=1 --nhits=5000 --nalns=1 >/dev/null 2>&1 && break; echo "try $t failed"; done
    python -I "$P/scripts/gtalign_parse.py" summary $T/g_$k $T/g_$k.tsv; tail -n +2 $T/g_$k.tsv | awk '{m=($3<$4)?$3:$4; print $1"\t"$2"\t"m"\t"$6}' > "$O/gt_$N.m8"; done ;;
esac; echo "$1 done $(date +%T)"
