"""Audited version of 2026-12-26 (v1_audit_fixes_r1). Changes: every tool must be present; US-align uses the rule of analyze_suiteB2.py; a value that is not a number, or an id that is not in the domain table, stops the run.
Recall on Suite B2/B for every tool that has finished. Usage: BENCH_WORK=work_folder BENCH_OUT=folder python headline_tables.py b2fix|bfix [hop]
hop = also give each rival one-hop help: a pair may score the weaker of its two links through any third protein (no parameters; same rule as Suite H4).
'old' = the published run, used as a check that this script reproduces the earlier numbers. Threshold, tie handling, symmetrisation and bootstrap follow step5_lolalign/score.py."""
import sys,glob,os,pathlib,numpy as np,pandas as pd
s=sys.argv[1]; HERE=pathlib.Path(__file__).resolve().parent; W=os.environ["BENCH_WORK"].rstrip("/")+"/"; R=W+"results/"
if s=="old": tab=str(HERE.parents[2]/"data/suiteB2/suiteB_domains.tsv"); O=R+"suiteB2"; nat=R+"early_native/all_-20.tsv"; lol=R+"early_lol/part/*.m8"
else: tab=W+f"data/{s}/final/suiteB_domains.tsv"; O=R+s; nat=O+"/via_native20.tsv"; lol=O+"/lol/*.m8"
dom=pd.read_csv(tab,sep="\t",dtype=str).sort_values("domain_id"); ids=dom.domain_id.to_numpy(); n=len(ids); K=pd.Series(np.arange(n),ids)
fac=lambda c:np.unique(dom[c].to_numpy().astype(str),return_inverse=True)[1]; X,H,F=fac("x_id"),fac("h_id"),fac("f_id"); I,J=np.triu_indices(n,1); hard=(H[I]==H[J])&(F[I]!=F[J]); neg=X[I]!=X[J]; nh=H.max()+1
ix=lambda x:K.reindex(x.astype(str).str.replace(r"^.*/","",regex=True).str.replace(r"\.pdb.*$","",regex=True).str.replace(r"_A$","",regex=True)).to_numpy()
def mat(d,how="max",none=()):  # none: texts that mean "no alignment"; anything else that is not a finite number stops the run
    d=d.set_axis(["q","t","s"],axis=1); q,t=ix(d.q),ix(d.t); assert not np.isnan(q).any() and not np.isnan(t).any(),"id not in the domain table"; v=pd.to_numeric(d.s.where(~d.s.isin(none)),errors="raise").to_numpy(float); assert not np.isinf(v).any(); assert none or not np.isnan(v).any(),"blank score"; ok=~np.isnan(v); m=np.full((n,n),-np.inf); np.maximum.at(m,(q[ok].astype(int),t[ok].astype(int)),v[ok]); return (np.maximum if how=="max" else np.minimum)(m,m.T)[I,J]
via=lambda p,c:pd.read_csv(p,sep="\t",usecols=["query","target",c])[["query","target",c]]
m8=lambda p,i:pd.concat([pd.read_csv(x,sep="\t",header=None,usecols=[0,1,i])[[0,1,i]] for x in sorted(glob.glob(p))])
def gt(k):  # as published (scripts/analyze_gtalign_b2.py): smaller of the two TM-scores, better direction; an unreported pair is never a hit
    G=R+("gtalign" if s=="old" else "gt_"+s); d=pd.concat([pd.read_csv(x,sep="\t") for x in sorted(glob.glob(f"{G}/part/{k}_b*.tsv"))]); d["s"]=d[["tm_query","tm_target"]].min(axis=1); assert k=="def" or len(d)==n*n,(len(d),n*n); return d[["query","target","s"]]
def us(f): d=pd.read_csv(O+"/us.tsv",sep="\t",header=None,comment="#",usecols=[0,1,2,3]); assert len(d)==n*n; d["s"]=d[[2,3]].agg(f.__name__,axis=1); return d[[0,1,"s"]]  # as in analyze_suiteB2.py: smaller (or larger) of the two TM-scores, better direction
fin=lambda x:True  # a missing file stops the run by itself
T=[("VIA search",'via',lambda:mat(via(nat,"score_plus_z"))),("LoL-align bits",'lol',lambda:mat(m8(lol,3))),("LoL-align own score",'lol',lambda:mat(m8(lol,2))),("VIA aligner",'via',lambda:mat(via(O+"/via_exh.tsv","z"),none=("-",))),("Foldseek",'fsexh',lambda:mat(m8(O+"/fs_exh.m8",3))),("Foldseek iterative",'fsiter',lambda:mat(m8(O+"/fs_iter.m8",3))),("Foldseek TM",'fstm',lambda:mat(m8(O+"/fs_tm.m8",2),"min")),("Reseek",'reseek',lambda:mat(m8(O+"/reseek.tsv",3))),("US-align",'us',lambda:mat(us(min))),("US-align max",'us',lambda:mat(us(max))),("DaliLite",'dali',lambda:mat(pd.read_csv(O+("/dali/dali_results_corrected.tsv" if s=="b2fix" else "/dali/dali_results.tsv"),sep="\t",usecols=["file1","file2","z"],low_memory=False)[["file1","file2","z"]],none=("NA",))),("GTalign",'gtmain',lambda:mat(gt("main"))),("GTalign default",'gtdef',lambda:mat(gt("def")))]
V={}
for k,x,fn in T:
    if not fin(x): sys.exit(f"{k}: not finished")
    V[k]=fn()
assert list(V)==[k for k,_,_ in T]
HOP=sys.argv[2:]==["hop"]
if HOP:
    def hop(v):
        m=np.full((n,n),-np.inf,np.float32); m[I,J]=v; m[J,I]=v; o=m.copy()
        for i in range(n):
            k=np.flatnonzero(np.isfinite(m[i]))
            if len(k): o[i]=np.maximum(o[i],np.minimum(m[i,k][:,None],m[k]).max(0))
        return o[I,J].astype(float)
    V={"VIA search":V["VIA search"]}|{k+" + one hop":hop(v) for k,v in V.items() if k!="LoL-align own score"}
SE="VIA search"; FP=(.001,.005,.01); B=1000; g=H[I][hard]; c0=np.bincount(g,minlength=nh); hh=c0>0; ga,gb=H[I][neg],H[J][neg]; nn=int(neg.sum())
print(s,"domains",n,"hard pairs",len(g),"groups",hh.sum(),"negatives",nn)
Wt=np.random.default_rng(0).multinomial(nh,np.ones(nh)/nh,B).astype(float); pr=np.bincount(ga*nh+gb); w0=np.flatnonzero(pr); tot=np.concatenate([(w[:,w0//nh]*w[:,w0%nh])@pr[w0] for w in np.array_split(Wt,20)]); KK=int(.09*nn); P,Q={},{}
for k,v in V.items():
    vn,vh=v[neg],v[hard]; top=np.argpartition(-vn,KK)[:KK]; top=top[np.argsort(-vn[top],kind="stable")]; vt=vn[top]; a,b=ga[top],gb[top]; pg=lambda y:np.bincount(g,vh>y,minlength=nh)/np.maximum(c0,1)
    for f in FP: r=pg(max(vt[int(f*nn)],-1e9)); P[k,f]=((c0@r)/c0.sum(),r[hh].mean()); Q[k,f]=np.empty((B,2))
    for i,w in enumerate(Wt):
        cs=np.cumsum(w[a]*w[b])
        for f in FP: r=pg(max(vt[min(np.searchsorted(cs,f*tot[i],side="right"),KK-1)],-1e9)); Q[k,f][i]=((w*c0)@r)/(w@c0),((w*hh)@r)/(w@hh)
rows=[(s,f,m,k,P[k,f][j],P[SE,f][j]-P[k,f][j],*np.percentile(Q[SE,f][:,j]-Q[k,f][:,j],[2.5,97.5])) for f in FP for j,m in enumerate(("pooled","group mean")) for k in V]
D=pd.DataFrame(rows,columns="set fpr measure tool recall via_minus lo hi".split())
if s!="old": D.to_csv(pathlib.Path(os.environ["BENCH_OUT"])/f"headline_{s}{'_hop' if HOP else ''}.csv",index=False,float_format="%.5f")
D["c"]=["%5.1f  %+5.1f (%.1f, %.1f)"%tuple(100*x for x in r) for r in zip(D.recall,D.via_minus,D.lo,D.hi)]; pd.set_option("display.width",250); print(D.pivot_table(index=["measure","tool"],columns="fpr",values="c",aggfunc="first",sort=False).to_string())
