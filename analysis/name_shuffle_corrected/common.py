import sys,os,glob,numpy as np,pandas as pd
R=__import__("os").path.expanduser("~")+"/vabench/results/"; O=R+"b2fix"; tab=__import__("os").path.expanduser("~")+"/vabench/data/b2fix/final/suiteB_domains.tsv"
dom=pd.read_csv(tab,sep="\t",dtype=str).sort_values("domain_id"); ids=dom.domain_id.to_numpy(); n=len(ids); K=pd.Series(np.arange(n),ids)
fac=lambda c:np.unique(dom[c].to_numpy().astype(str),return_inverse=True)[1]; X,H,F=fac("x_id"),fac("h_id"),fac("f_id"); I,J=np.triu_indices(n,1); hard=(H[I]==H[J])&(F[I]!=F[J]); neg=X[I]!=X[J]; nh=H.max()+1
def ix(x):
    c,u=pd.factorize(x.astype(str)); u=pd.Series(u).str.replace(r"^.*/","",regex=True).str.replace(r"\.pdb.*$","",regex=True).str.replace(r"_A$","",regex=True); return K.reindex(u).to_numpy()[c]
def mats(q,t,vs):
    q,t=ix(q),ix(t); ok=~(np.isnan(q)|np.isnan(t)); q,t=q[ok].astype(int),t[ok].astype(int); out=[]
    for v in vs: m=np.full((n,n),np.nan,np.float32); m[q,t]=pd.to_numeric(v,errors="coerce").to_numpy(np.float32)[ok]; out.append(m)
    return out
def stats(V,SE,FP=(.001,.005,.01),B=1000):
    g=H[I][hard]; c0=np.bincount(g,minlength=nh); hh=c0>0; ga,gb=H[I][neg],H[J][neg]; nn=int(neg.sum())
    Wt=np.random.default_rng(0).multinomial(nh,np.ones(nh)/nh,B).astype(float); pr=np.bincount(ga*nh+gb); w0=np.flatnonzero(pr); tot=np.concatenate([(w[:,w0//nh]*w[:,w0%nh])@pr[w0] for w in np.array_split(Wt,20)]); KK=int(.09*nn); P,Q={},{}
    for k,v in V.items():
        vn,vh=v[neg],v[hard]; top=np.argpartition(-vn,KK)[:KK]; top=top[np.argsort(-vn[top],kind="stable")]; vt=vn[top]; a,b=ga[top],gb[top]; pg=lambda y:np.bincount(g,vh>y,minlength=nh)/np.maximum(c0,1)
        for f in FP: r=pg(max(vt[int(f*nn)],-1e9)); P[k,f]=((c0@r)/c0.sum(),r[hh].mean()); Q[k,f]=np.empty((B,2))
        for i,w in enumerate(Wt):
            cs=np.cumsum(w[a]*w[b])
            for f in FP: r=pg(max(vt[min(np.searchsorted(cs,f*tot[i],side="right"),KK-1)],-1e9)); Q[k,f][i]=((w*c0)@r)/(w@c0),((w*hh)@r)/(w@hh)
    D=pd.DataFrame([(m,k,f,P[k,f][j],P[SE,f][j]-P[k,f][j],*np.percentile(Q[SE,f][:,j]-Q[k,f][:,j],[2.5,97.5])) for f in FP for j,m in enumerate(("pooled","group mean")) for k in V],columns="measure tool fpr recall ref_minus lo hi".split())
    D["c"]=["%5.1f  %+5.1f (%.1f, %.1f)"%tuple(100*x for x in r) for r in zip(D.recall,D.ref_minus,D.lo,D.hi)]; pd.set_option("display.width",250); print("each cell: recall %, then ["+SE+"] minus this (95% interval)"); print(D.pivot_table(index=["measure","tool"],columns="fpr",values="c",aggfunc="first",sort=False).to_string(),flush=True); return D
sym=lambda m,how=np.fmax:how(m,m.T)[I,J]
inf=lambda v:np.where(np.isnan(v),-np.inf,v).astype(float)
def viaS(p,c="score_plus_z"): d=pd.read_csv(p,sep="\t",usecols=["query","target",c]); return inf(sym(mats(d["query"],d["target"],[d[c]])[0]))
def m8(p,c): return pd.concat([pd.read_csv(x,sep="\t",header=None,usecols=[0,1]+c) for x in sorted(glob.glob(p))],ignore_index=True)
