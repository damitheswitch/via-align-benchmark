"""Analysis of PROTOCOL.md. Usage: python -I analyze.py QUERIES.tsv TARGETS.tsv SCORE_DIR OUT_DIR [resamples] [PAIRS_TO_LEAVE_OUT.m8]. Stops if an id is unmapped, a pair is doubled or a score is not a number."""
import sys,os,numpy as np,pandas as pd
QF,TF,S,O=sys.argv[1:5]; NB=int(sys.argv[5]) if len(sys.argv)>5 else 2000; os.makedirs(O,exist_ok=True); R=lambda f:pd.read_csv(f,sep="\t",dtype=str,keep_default_na=False)
q,t=R(QF),R(TF); b=lambda s:s.str.replace(r"^.*/","",regex=True).str.replace(r":.*$","",regex=True).str.replace(r"\.pdb$","",regex=True); qi=pd.Series(range(len(q)),b(q.domain_file)); ti=pd.Series(range(len(t)),b(t.file)); assert qi.index.is_unique and ti.index.is_unique
def mat(d,c,full):
    a,z=qi.reindex(b(d.iloc[:,0])).to_numpy(),ti.reindex(b(d.iloc[:,1])).to_numpy(); assert np.isfinite(a).all() and np.isfinite(z).all(),"unmapped id"; v=pd.to_numeric(d[c]).to_numpy(float); assert np.isfinite(v).all(),"score not a number"
    a,z=a.astype(int),z.astype(int); assert len(np.unique(a*len(t)+z))==len(a),"pair twice"; assert not full or len(a)==len(q)*len(t),"pairs missing"; M=np.full((len(q),len(t)),-1e9); M[a,z]=v; return M
rd=lambda f,h,u:pd.read_csv(f"{S}/{f}",sep="\t",header=h,usecols=u)
us=rd("us.tsv",None,[0,1,2,3]); us["m"]=(us[2]+us[3])/2; tm=mat(us,"m",True)
ex=pd.read_csv(f"{S}/exh.tsv",sep="\t",usecols=["query","target","z","aligned"],dtype={"z":str}); no=ex.z=="-"; assert ((ex.aligned==0)==no).all(),"odd empty row"; ex.loc[no,"z"]="-1e9"; print("via aligner: no alignment for",int(no.sum()),"pairs")
M={"search":mat(rd("via.tsv",0,["query","target","score_plus_z"]),"score_plus_z",False),"LoL-align":mat(rd("lol.m8",None,[0,1,3]),3,True),"Foldseek":mat(rd("fs.m8",None,[0,1,3]),3,True),"US-align":tm,"via aligner":mat(ex[["query","target","z"]],"z",True)}
hn=np.array(sorted(set(q.h_id)|set(t.h_id))); ix=pd.Series(range(len(hn)),hn); hq,ht=ix[q.h_id].to_numpy(),ix[t.h_id].to_numpy(); xq,xt=q.f_id.str.split(".").str[0].to_numpy(),t.f_id.str.split(".").str[0].to_numpy(); kn=np.zeros(len(hn)); kn[ht]=t.known.astype(int)
pos=hq[:,None]==ht; neg=xq[:,None]!=xt; drop=np.zeros_like(pos)
if len(sys.argv)>6:
    e=pd.read_csv(sys.argv[6],sep="\t",header=None); a,z=qi.reindex(b(e[0])),ti.reindex(b(e[1])); assert a.notna().all() and z.notna().all(); drop[a.astype(int),z.astype(int)]=True; print("positive pairs left out",int((drop&pos).sum()))
I,J=np.nonzero(pos&~drop); A,B=np.nonzero(neg); nn=len(A); g=hq[I]; nh=len(hn); has=np.unique(g); TM=tm[I,J]; other=(q.f_id.to_numpy()[I]!=t.f_id.to_numpy()[J]); first=t.n.astype(int).to_numpy()[J]==0
W=np.random.default_rng(0).multinomial(nh,np.ones(nh)/nh,NB).astype(float); FP=(.001,.0025,.005,.01); cq=np.bincount(hq,minlength=nh); ct=np.bincount(ht,minlength=nh); xo=np.zeros(nh,int); u=np.unique(np.r_[xq,xt],return_inverse=True)[1]; xo[hq]=u[:len(q)]; xo[ht]=u[len(q):]
tot=(W@cq)*(W@ct)-np.stack([np.bincount(xo,w*cq)*np.bincount(xo,w*ct) for w in W]).sum(1)
def prep(m):
    v=m[A,B]; K=int(.04*nn); top=np.argpartition(-v,K)[:K]; top=top[np.argsort(-v[top],kind="stable")]; vt=v[top]; y={f:max(vt[int(f*nn)],-1e8) for f in FP}; a,z=hq[A[top]],ht[B[top]]; Y={f:np.empty(NB) for f in FP}
    for i,w in enumerate(W):
        c=np.cumsum(w[a]*w[z])
        for f in FP: Y[f][i]=max(vt[min(np.searchsorted(c,f*tot[i],side="right"),K-1)],-1e8)
    s=np.sort(np.where(neg,m,-1e9),1)[:,::-1]; return m[I,J],y,Y,{k:np.maximum(s[:,k],-1e8)[I] for k in (0,4)}
Z={k:prep(m) for k,m in M.items()}
def wt(mask):  # weight of each positive pair: mean inside a query, then inside its group
    n=np.bincount(I[mask],minlength=len(q)); nqh=np.bincount(hq[n>0],minlength=nh); w=np.zeros(len(I)); w[mask]=1/n[I[mask]]/nqh[g[mask]]; return w
def rec(k,mask,cut):
    w=wt(mask); v,y,Y,own=Z[k]
    if isinstance(cut,str): h=np.bincount(g,(v>own[int(cut[3:])])*w,minlength=nh); return h,None
    h=np.bincount(g,(v>y[cut])*w,minlength=nh); o=np.argsort(v); vs,gs,ws=v[o],g[o],w[o]; return h,np.stack([np.bincount(gs[(j:=np.searchsorted(vs,c,side="right")):],ws[j:],minlength=nh) for c in Y[cut]])
def lead(mask,cut,lab,rows):
    G=np.unique(g[mask]); e=dict(**lab,groups=len(G),pairs=int(mask.sum()))
    if len(G)<5: return
    r={k:rec(k,mask,cut) for k in M}; w=W[:,G]; d=np.maximum(w.sum(1),1)
    for k in M:
        z=(w*(r["search"][0][G]-r[k][0][G])).sum(1)/d if r[k][1] is None else (w*(r["search"][1][:,G]-r[k][1][:,G])).sum(1)/d; rows.append(dict(**e,tool=k,recall=r[k][0][G].mean(),lead=(r["search"][0][G]-r[k][0][G]).mean(),lo=np.percentile(z,2.5),hi=np.percentile(z,97.5)))
KN=(("1-36",1,36),("1-10",1,10),("11-36",11,36),("37-104",37,104),("105-408",105,408),(">408",409,1e9),("all",0,1e9)); TB=(("all",-1,2),("TM < 0.45",-1,.45),("TM 0.45-0.55",.45,.55),("TM >= 0.55",.55,2)); rows=[]; al=np.ones(len(I),bool)
for kl,a,z in KN:
    km=(kn[g]>=a)&(kn[g]<=z)
    for tl,c,e in TB: lead(km&(TM>=c)&(TM<e),.005,dict(test="main",known=kl,similarity=tl,cut="0.5% FPR"),rows)
    for f in (.001,.0025,.01): 
        for tl,c,e in TB[:2]: lead(km&(TM>=c)&(TM<e),f,dict(test="other FPR",known=kl,similarity=tl,cut=f"{100*f:g}% FPR"),rows)
    for o in ("own0","own4"):
        for tl,c,e in TB[:2]: lead(km&(TM>=c)&(TM<e),o,dict(test="own cut-off per query",known=kl,similarity=tl,cut=f"{o[3:]} false hits"),rows)
    for n,m in (("one target per group",first),("other F-group only",other)):
        for tl,c,e in TB[:2]: lead(km&m&(TM>=c)&(TM<e),.005,dict(test=n,known=kl,similarity=tl,cut="0.5% FPR"),rows)
L=pd.DataFrame(rows); L.to_csv(O+"/leads.tsv",sep="\t",index=False,float_format="%.5f"); rows=[]; w=wt(al); lk=np.log10(np.maximum(kn[g],1)); X1=np.column_stack([np.ones(len(g)),lk]); X2=np.column_stack([X1,TM,TM**2,TM**3])
for k in list(M)[1:]:
    for lab,X in (("no adjustment",X1),("at equal similarity",X2)):
        p=X.shape[1]; XX=np.stack([np.bincount(g,w*X[:,i]*X[:,j],minlength=nh) for i in range(p) for j in range(p)],1)
        def fit(W_,ys,yk):
            y=(Z["search"][0]>ys).astype(float)-(Z[k][0]>yk); XY=np.stack([np.bincount(g,w*X[:,i]*y,minlength=nh) for i in range(p)],1); return np.linalg.solve((W_@XX).reshape(p,p),W_@XY)[1]
        z=[fit(W[i],Z["search"][2][.005][i],Z[k][2][.005][i]) for i in range(NB)]; rows.append(dict(lead_over=k,model=lab,points_per_tenfold_known=100*fit(np.ones(nh),Z["search"][1][.005],Z[k][1][.005]),lo=100*np.percentile(z,2.5),hi=100*np.percentile(z,97.5)))
T=pd.DataFrame(rows); T.to_csv(O+"/slopes.tsv",sep="\t",index=False,float_format="%.3f")
print("queries",len(q),"targets",len(t),"positive pairs",len(I),"negative pairs",nn,"groups",len(has)); print("search list reaches FPR",round((M["search"][A,B]>-1e8).mean(),5))
L["cell"]=[f"{100*x:.1f} ({100*a:.1f} to {100*c:.1f})" for x,a,c in zip(L.lead,L.lo,L.hi)]; key=["test","known","similarity","cut","groups","pairs"]; P=L[L.tool!="search"].pivot_table(index=key,columns="tool",values="cell",aggfunc="first",sort=False); P.insert(0,"search",(100*L[L.tool=="search"].set_index(key).recall).round(1)); print(P[P.index.get_level_values(0)=="main"].to_string()); print(T.round(1).to_string())
