#!/bin/bash
# Foldseek given the same databases as via-align search: (1) B2 domains plus all SCOPe40 domain files, (2) the 20 two-member databases. Coordinates within +-999 A.
set -euo pipefail; export PATH=$HOME/micromamba/envs/vabench/bin:$PATH; W=$HOME/vabench; O=$W/results/revision_r1/fs; D=$W/data/revision_r1; mkdir -p $O $D; T=6
[ "$(foldseek version)" = 11.b853a93 ]
python -I - $W/data/b2fix/dom $D/dom <<'P'
import sys,os,numpy as np
S,Q=sys.argv[1:]; os.makedirs(Q,exist_ok=True); k=0
for f in sorted(os.listdir(S)):
    L=open(f"{S}/{f}").read().splitlines(True); a=[i for i,l in enumerate(L) if l[:6] in("ATOM  ","HETATM")]; x=np.array([[float(L[i][j:j+8]) for j in(30,38,46)] for i in a])
    if np.abs(x).max()>999:
        x-=np.round((x.max(0)+x.min(0))/2); k+=1; L=[l for l in L if l[:6]!="ANISOU"]; a=[i for i,l in enumerate(L) if l[:6] in("ATOM  ","HETATM")]
        for i,c in zip(a,x): L[i]=L[i][:30]+"%8.3f%8.3f%8.3f"%tuple(c)+L[i][54:]
    assert np.abs(x).max()<=999,f; open(f"{Q}/{f}","w").writelines(L)
print("domains",len(os.listdir(Q)),"moved",k)
P
F="query,target,evalue,bits"; mkdir -p $D/big; ls $D/dom | sed "s|^|$D/dom/|" > $D/big.list; ls $W/data/scope/dom | sed "s|^|$W/data/scope/dom/|" >> $D/big.list
awk '{print}' $D/big.list | xargs -n 500 ln -sf -t $D/big; echo "big database files: $(ls $D/big | wc -l)"
run(){ nice -n 15 foldseek easy-search "$1" "$2" "$O/$3.t" "$O/tmp_$3" "${@:4}" --max-seqs 60000 --threads $T -v 1 --format-output $F > "$O/$3.log" 2>&1; mv "$O/$3.t" "$O/$3.m8"; rm -rf "$O/tmp_$3"; echo "$3 $(wc -l < $O/$3.m8)"; }
if [ "$1" = big ]; then for i in 0 3; do run $D/dom $D/big big_it$i --num-iterations $i -e 100; done; run $D/dom $D/dom check_it0 --num-iterations 0 -e 10; fi
if [ "$1" = two ]; then for r in $(seq 1 20); do d=$D/two/$r; mkdir -p $d; awk -v r=$r 'NR>1&&$1==r{print $2}' $W/results/suiteH_b2fix/two_members.tsv | sed "s|^|$D/dom/|" | xargs ln -sf -t $d; run $d $d two_it0_$r --num-iterations 0 -e 10; done; fi
