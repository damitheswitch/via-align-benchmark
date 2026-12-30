import numpy as np, polars as pl
import os
S=os.environ["NAMES_WORK"]; P=os.environ["NAMES_PROJECT"].rstrip("/")+"/"
dom=pl.read_csv(P+"data/suiteB2/suiteB_domains.tsv",separator="\t",infer_schema=False).sort("domain_id"); n=len(dom)
fac=lambda c: np.unique(dom[c].to_numpy().astype(str),return_inverse=True)[1]
X,H,F,T=fac("x_id"),fac("h_id"),fac("f_id"),fac("t_id"); I,J=np.triu_indices(n,1); hid=dom["h_id"].to_numpy().astype(str); fid=dom["f_id"].to_numpy().astype(str); L=dom["length"].cast(pl.Int32).to_numpy()
hard=(H[I]==H[J])&(F[I]!=F[J]); neg=X[I]!=X[J]; easy=F[I]==F[J]; amb=(X[I]==X[J])&(H[I]!=H[J]); hh=H[I][hard]; nh=H.max()+1
M={}
for k in "abc":
    z=np.load(f"{S}/w/m_{k}.npz")
    for q in z.files: M[q]=z[q]
sy=lambda m: np.maximum(m,m.T)
fstm=np.minimum(M["fstm_q"],M["fstm_q"].T)
V={"se":sy(M["se"])[I,J],"own":sy(M["own"])[I,J],"al":sy(M["al"])[I,J],"fs":sy(M["fs"])[I,J],"it":sy(M["it"])[I,J],"fstm":fstm[I,J],"us":sy(M["us"])[I,J],"us_short":sy(M["us_short"])[I,J],"dali":sy(M["dali"])[I,J],"reseek":sy(M["reseek"])[I,J]}
def thr(v,a):
    k=int(a*len(v)); return max(np.partition(v,len(v)-1-k)[len(v)-1-k],-1e9)
cnt=np.bincount(hh,minlength=nh); has=cnt>0
def rec(v,a): t=thr(v[neg],a); h=v[hard]>t; g=np.bincount(hh,h,minlength=nh)[has]/cnt[has]; return h.mean(),g.mean(),(v[neg]>t).mean(),t
