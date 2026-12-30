"""Score the hidden-names test against the locked protocol. Needs NAMES_WORK/names/{ARM}.tsv and {fs*}.m8. H-group bootstrap, thresholds reset each time."""
import sys,pathlib; HERE=pathlib.Path(__file__).resolve().parent; sys.path.insert(0,str(HERE.parent/"code")); from c import *; import pandas as pd
K=pl.DataFrame({"k":dom["domain_id"].to_list(),"i":np.arange(n)}); OUT=HERE/"out"; OUT.mkdir(exist_ok=True)
def mat(f,c,hdr):
    x=pl.read_csv(f,separator="\t",has_header=hdr,infer_schema=False,**({} if hdr else {"new_columns":["query","target","evalue","bits"]})).select(pl.col("query","target").str.replace(r"\.pdb.*$",""),pl.col(c).cast(pl.Float64).alias("v"))
    d=x.join(K,left_on="query",right_on="k").join(K,left_on="target",right_on="k",suffix="2"); assert len(d)==len(x),f
    m=np.full((n,n),-np.inf); np.maximum.at(m,(d["i"].to_numpy(),d["i2"].to_numpy()),d["v"].to_numpy()); return sy(m)[I,J]
SH=[f"perm100_s{s}" for s in range(1,6)]; ARMS=["orig","perm25_s1","perm50_s1","perm75_s1",*SH,"ala"]; N=S+"/names/"
V={a:mat(N+a+".tsv","score",True) for a in ARMS}|{"Foldseek 3Di only":mat(N+"fs3di_full.m8","bits",False),"Foldseek 3Di only, shuffled s1":mat(N+"fs3di_perm1.m8","bits",False),"Foldseek 3Di+AA, shuffled s1":mat(N+"fsaa_perm1.m8","bits",False),"Foldseek 3Di+AA":sy(np.where(np.isnan(M["fs"]),-np.inf,M["fs"]).astype(float))[I,J]}
FP=(.001,.0025,.005,.01,.02); B=1000; W=np.random.default_rng(0).multinomial(nh,np.ones(nh)/nh,B).astype(float); ga,gb=H[I][neg],H[J][neg]; nn=neg.sum()
pr=np.bincount(ga*nh+gb); z=np.flatnonzero(pr); tot=np.concatenate([(w[:,z//nh]*w[:,z%nh])@pr[z] for w in np.array_split(W,20)]); P,Q,E={}, {}, {}
for k,v in V.items():
    vn,vh=v[neg],v[hard]; KK=int(.09*nn); top=np.argpartition(-vn,KK)[:KK]; top=top[np.argsort(-vn[top],kind="stable")]; vt=vn[top]; a,b=ga[top],gb[top]; pg=lambda t:np.bincount(hh,vh>t,minlength=nh)/np.maximum(cnt,1)
    for f in FP: t=max(vt[int(f*nn)],-1e9); r=pg(t); P[k,f]=np.array([(cnt@r)/cnt.sum(),r[has].mean()]); E[k,f]=(vn>t).mean(); Q[k,f]=np.empty((B,2))
    for i,w in enumerate(W):
        cs=np.cumsum(w[a]*w[b])
        for f in FP: r=pg(max(vt[min(np.searchsorted(cs,f*tot[i],side="right"),KK-1)],-1e9)); Q[k,f][i]=((w*cnt)@r)/(w@cnt),((w*has)@r)/(w@has)
for f in FP: P["shuffled, mean of 5",f]=np.mean([P[a,f] for a in SH],0); Q["shuffled, mean of 5",f]=np.mean([Q[a,f] for a in SH],0); E["shuffled, mean of 5",f]=np.mean([E[a,f] for a in SH])
R="Foldseek 3Di only"; rows=[]
for k in [*V,"shuffled, mean of 5"]:
    for f in FP:
        for j,m in enumerate(("pooled","group mean")): d=Q[k,f][:,j]-Q[R,f][:,j]; rows.append((k,f,m,E[k,f],P[k,f][j],P[k,f][j]-P[R,f][j],*np.percentile(d,[2.5,97.5])))
D=pd.DataFrame(rows,columns="arm fpr measure realised_fpr recall minus_fs3di lo hi".split()); D.to_csv(OUT/"names.csv",index=False,float_format="%.5f")
D["c"]=["%.3f %+.3f [%.3f,%.3f]"%t for t in zip(D.recall,D.minus_fs3di,D.lo,D.hi)]; pd.set_option("display.width",250); print(D.pivot_table(index=["measure","arm"],columns="fpr",values="c",aggfunc="first",sort=False).to_string()); print("realised FPR at 0.5% target:",{k:round(100*E[k,.005],3) for k in E for _ in [0] if False} or {k:round(100*E[k,.005],3) for k in [*V]})
s="shuffled, mean of 5"
for j,m in ((1,"PRIMARY group mean"),(0,"secondary pooled")):
    o=Q["orig",.005][:,j]-Q[R,.005][:,j]; q=Q[s,.005][:,j]-Q[R,.005][:,j]; lead=P[s,.005][j]-P[R,.005][j]; ol=P["orig",.005][j]-P[R,.005][j]; lo,hi=np.percentile(q,[2.5,97.5])
    print(m,"original lead %.3f, shuffled lead %.3f [%.3f,%.3f], kept %.0f%% [%s]"%(ol,lead,lo,hi,100*lead/ol,", ".join("%.0f"%x for x in np.percentile(100*q/o,[2.5,97.5]))),"=>","mostly structural" if lo>0 and lead>=.8*ol else "depends on names" if lead<=.03 else "partly dependent")
