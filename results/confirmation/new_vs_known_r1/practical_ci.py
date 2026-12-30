"""Intervals for practical.py: 2,000 resamples of the H-groups of the queries, cut-off set again each time (a query's false hits get its group's weight). Usage: python -I practical_ci.py HERE DATA RESULTS OUT"""
import sys,numpy as np,pandas as pd
H,D,X,O=sys.argv[1:5]; s=open(H+"/practical.py",encoding="utf8").read(); sys.argv=["practical.py",D,X,O]; exec(s[:s.index("pos=q.h_id")]); exec(s[s.index("pos=q.h_id"):s.index("for k,m in M.items()")])
g=pd.factorize(q.h_id)[0]; ng=g.max()+1; W=np.random.default_rng(0).multinomial(ng,np.ones(ng)/ng,2000); A,B=np.nonzero(neg); out={}
for k,m in M.items():
    v=m[A,B]; K=20*nq; top=np.argpartition(-v,K)[:K]; top=top[np.argsort(-v[top],kind="stable")]; vt=v[top]; gt=g[A[top]]; best=np.where(pos,m,-np.inf).max(1); srt=[np.sort(m[i][pos[i]]) for i in range(nq)]
    def stat(w):
        c=np.cumsum(w[gt]); cut=vt[min(np.searchsorted(c,w[g].sum(),side="right"),K-1)]; tp=((m>cut)&pos).sum(1); fp=((m>cut)&neg).sum(1); u=w[g]; return 100*(u*tp).sum()/(u*(tp+fp)).sum(), 100*(u*(best>cut))[hasp].sum()/u[hasp].sum()
    out[k]=(np.array(stat(np.ones(ng,int))),np.array([stat(w) for w in W]))
r=[]; 
for k,(p,z) in out.items():
    p0,z0=out["search"]
    for i,n in enumerate(("precision","queries_with_a_true_hit")): d=z0[:,i]-z[:,i]; r.append((k,n,p[i],p0[i]-p[i],np.percentile(d,2.5),np.percentile(d,97.5)))
r=pd.DataFrame(r,columns="tool measure value lead lo hi".split()); r.to_csv(O+"/false_hits_ci.tsv",sep="\t",index=False,float_format="%.4f"); print(r.round(1).to_string())
