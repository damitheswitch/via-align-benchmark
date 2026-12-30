#!/bin/bash
# Part A control: Foldseek and the via aligner run on the A1 database must give the pair scores of the full run.
export PATH=$HOME/micromamba/envs/vabench/bin:$PATH; O=$HOME/vabench/results/review_checks_r1; D=$HOME/vabench/data/nvk_r1; X=$HOME/vabench/results/nvk_r1; mkdir -p $O/ctl
foldseek easy-search $D/q $O/A1/t $O/ctl/fs.m8 $O/ctl/tmp --exhaustive-search 1 -e inf --threads 4 -v 1 --format-output query,target,evalue,bits &
via-align search $X/dbq $O/A1/db $O/ctl/exh.tsv --exhaustive --min-z off -t 6 >/dev/null 2>&1 & wait
python -I - <<'P'
import pandas as pd,os
h=os.path.expanduser("~/vabench/results/"); b=lambda s:s.str.replace(r"^.*/","",regex=True).str.replace(r":.*$","",regex=True).str.replace(r"\.pdb$","",regex=True)
for f,hd,c in (("fs.m8",None,3),("exh.tsv",0,"z")):
    r=[]
    for p in ("review_checks_r1/ctl/","nvk_r1/"):
        d=pd.read_csv(h+p+f,sep="\t",header=hd,dtype=str,keep_default_na=False); s=pd.Series(pd.to_numeric(d[c].replace("-","-1e9"),errors="raise").to_numpy(),pd.MultiIndex.from_arrays([b(d.iloc[:,0]),b(d.iloc[:,1])])); assert s.index.is_unique; r.append(s)
    assert len(r[0])==800*451,len(r[0]); x=r[1].reindex(r[0].index); assert x.notna().all(); print(f,len(x),"pairs, equal",int((x==r[0]).sum()),"largest difference",(x-r[0]).abs().max())
P
