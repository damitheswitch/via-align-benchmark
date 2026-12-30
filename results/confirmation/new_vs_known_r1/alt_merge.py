"""Joins main and extra scores for one other query order, after checking that the 20 control queries got the same scores twice. Usage: python -I alt_merge.py DATA RESULTS ORDER"""
import sys,os,numpy as np,pandas as pd
D,X,s=sys.argv[1:4]; O=f"{X}/alt/{s}"; os.makedirs(O,exist_ok=True); b=lambda c:c.str.replace(r"^.*/","",regex=True).str.replace(r":.*$","",regex=True).str.replace(r"\.pdb$","",regex=True)
q=pd.read_csv(f"{D}/alt/{s}/queries.tsv",sep="\t",dtype=str); need=set(b(q.domain_file)); assert len(need)==800
for f,h,c in (("via.tsv",0,"score_plus_z"),("exh.tsv",0,"z"),("fs.m8",None,3),("lol.m8",None,3),("us.tsv",None,2)):
    m,a=[pd.read_csv(p,sep="\t",header=h,dtype=str,keep_default_na=False) for p in (f"{X}/{f}",f"{X}/alt/{f}")]; km,ka=b(m.iloc[:,0]),b(a.iloc[:,0]); ctl=set(km)&set(ka)
    one=lambda d,k:pd.Series(pd.to_numeric(d[c][k.isin(ctl)].replace("-","-1e9"),errors="raise").to_numpy(),pd.MultiIndex.from_arrays([k[k.isin(ctl)],b(d.iloc[:,1])[k.isin(ctl)]]))
    x,y=one(m,km).align(one(a,ka)); print(s,f,"control queries",len(ctl),"pairs",len(x),"in both",int((x.notna()&y.notna()).sum()),"equal",round(float((x==y).mean()),5),"largest difference",float((x-y).abs().max()))
    o=pd.concat([m[km.isin(need)],a[ka.isin(need-set(km))]]); u=set(b(o.iloc[:,0])); assert u<=need and (f=="via.tsv" or (u==need and len(o)==800*a.iloc[:,1].nunique())),(f,len(u),len(o)); o.to_csv(f"{O}/{f}",sep="\t",index=False,header=h==0)
