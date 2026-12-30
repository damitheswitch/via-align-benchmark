"""Pair scores of the full run, kept for the reduced target sets; each large file is read once. python -I subset.py FULL OUT SET..."""
import sys,pandas as pd
F,O,*K=sys.argv[1:]; b=lambda s:s.str.replace(r"^.*/","",regex=True).str.replace(r":.*$","",regex=True).str.replace(r"\.pdb$","",regex=True); T={k:set(b(pd.read_csv(f"{O}/{k}/targets.tsv",sep="\t",dtype=str).file)) for k in K}
for f,h,u in (("us.tsv",None,None),("lol.m8",None,None),("fs.m8",None,None),("exh.tsv",0,["query","target","z","aligned"])):
    d=pd.read_csv(f"{F}/{f}",sep="\t",header=h,usecols=u,dtype=str,keep_default_na=False); n=b(d.iloc[:,1])
    for k in K: e=d[n.isin(T[k])]; assert len(e)==800*451,(f,k,len(e)); e.to_csv(f"{O}/{k}/{f}",sep="\t",index=False,header=h is not None)
