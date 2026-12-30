"""Amendment 3: do the 95% intervals of the leads hold 0 on made-up null data, and which common widening factor gives 95% in the worst case? Usage: python -I calibrate.py DIR (files of audit_stats.py, seeds from 1000)"""
import sys,numpy as np,pandas as pd
D=sys.argv[1]; r=lambda k:pd.concat([pd.read_csv(f"{D}/{k}_{o}_False.tsv",sep="\t") for o in (1000,1075)]); L,S=r("leads"),r("slopes"); assert L.seed.nunique()==75 and len(L)==150*16,len(L)
S=S.rename(columns={"points_per_tenfold_known":"lead"}); L["key"]=L.known+" | "+L.similarity; S["key"]="slope "+S.model; out=[]
for n,A in (("lead",L),("slope",S)):
    for k,g in A.groupby("key",sort=False):
        need=np.where(g.lead>0,g.lead/(g.lead-g.lo),g.lead/(g.lead-g.hi)); need=np.where(g.lead==0,0,need); out.append(dict(kind=n,key=k,n=len(g),holds_0=((g.lo<=0)&(g.hi>=0)).mean(),factor_for_95=np.quantile(need,.95,method="higher")))
o=pd.DataFrame(out); print(o.round(3).to_string()); l=o[o.kind=="lead"]; w=l.holds_0.min()<.93; print("lead intervals widened:",w,"factor",round(max(1,l.factor_for_95.max()),3) if w else 1)
