#!/bin/bash
# Part A6: seeds 4 to 20, four searches at a time. Seeds 1 to 3 are A2 to A4.
export PATH=$HOME/micromamba/envs/vabench/bin:$PATH OPENBLAS_NUM_THREADS=2; D=$HOME/vabench/data/nvk_r1; X=$HOME/vabench/results/nvk_r1; O=$HOME/vabench/results/review_checks_r1; export D X O
python -I - <<'P'
import os,pandas as pd
D,O=os.path.expanduser("~/vabench/data/nvk_r1"),os.path.expanduser("~/vabench/results/review_checks_r1"); t=pd.read_csv(D+"/targets.tsv",sep="\t",dtype=str,keep_default_na=False)
for i in range(4,21):
    s=t.sample(frac=1,random_state=i).drop_duplicates("h_id").sort_values("h_id").copy(); assert len(s)==451; s["n"]="0"; r=f"{O}/R{i}"; os.makedirs(r+"/t",exist_ok=True); s.to_csv(r+"/targets.tsv",sep="\t",index=False)
    for f in s.file:
        if not os.path.lexists(f"{r}/t/{f}"): os.symlink(f"{D}/t/{f}",f"{r}/t/{f}")
P
one(){ r=$O/$1; [ -s $r/via.tsv ] && return; rm -rf $r/db; via-align createdb $r/t $r/db >/dev/null 2>&1; via-align search $X/dbq $r/db $r/v.t --min-score -20 -t 4 >/dev/null 2>&1; [ -s $r/v.t ] && mv $r/v.t $r/via.tsv || echo "FAILED $1"; }; export -f one
t0=$SECONDS; seq 4 20 | sed s/^/R/ | xargs -P 4 -I{} bash -c 'one {}'; echo "searches: $(ls $O/R*/via.tsv | wc -l) of 17, $((SECONDS-t0)) s"
