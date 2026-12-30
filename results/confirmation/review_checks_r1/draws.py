"""Part A6: 20 random one-target databases, averaged. Written apart from analyze.py. Also recomputes part B at one list length with other code. python -I draws.py DATA FULL OUT TABLES"""
import sys,numpy as np,pandas as pd
from multiprocessing import Pool
D,X,O,TB=sys.argv[1:5]; R=lambda f:pd.read_csv(f,sep="\t",dtype=str,keep_default_na=False); q,t=R(D+"/queries.tsv"),R(D+"/targets.tsv"); nm=lambda s:[v.split("/")[-1].split(":")[0].removesuffix(".pdb") for v in s]
Q={v:i for i,v in enumerate(nm(q.domain_file))}; T={v:i for i,v in enumerate(nm(t.file))}
def ids(col,look): u,inv=np.unique(col.to_numpy(str),return_inverse=True); return np.array([look[v] for v in nm(u)])[inv]
def mat(f,h,c,full=True):  # "-" is allowed only in exh.tsv with 0 aligned residues
    e=["aligned"] if f.endswith("/exh.tsv") else []; d=pd.read_csv(f,sep="\t",header=h,usecols=([0,1]+c) if h is None else ["query","target"]+c+e,dtype={k:str for k in c+e},keep_default_na=False)
    if e: no=d[c[0]]=="-"; assert (no==(d.aligned=="0")).all(),"odd empty row"; d.loc[no,c[0]]="-1e9"
    v=np.mean([d[k].astype(float) for k in c],0); a,b=ids(d[d.columns[0]] if h is None else d["query"],Q),ids(d[d.columns[1]] if h is None else d["target"],T); assert np.isfinite(v).all() and len(np.unique(a*len(t)+b))==len(a) and (not full or len(a)==len(q)*len(t)); M=np.full((len(q),len(t)),-1e9); M[a,b]=v; return M
P={"LoL-align":mat(X+"/lol.m8",None,[3]),"Foldseek":mat(X+"/fs.m8",None,[3]),"US-align":mat(X+"/us.tsv",None,[2,3]),"via aligner":mat(X+"/exh.tsv",0,["z"])}
hs={h:i for i,h in enumerate(sorted(set(q.h_id)|set(t.h_id)))}; hq=q.h_id.map(hs).to_numpy(); ht=t.h_id.map(hs).to_numpy(); xq=q.f_id.str.split(".").str[0].to_numpy(); xt=t.f_id.str.split(".").str[0].to_numpy(); nh=len(hs); kn=np.zeros(nh); kn[ht]=t.known.astype(int); lit=(kn>=1)&(kn<=36); W=np.random.default_rng(11).multinomial(nh,np.ones(nh)/nh,2000).astype(float); TM=P["US-align"]
def draw(k):
    s=np.sort(ids(R(f"{O}/{k}/targets.tsv").file,T)); assert len(s)==451; sm=mat(f"{O}/{k}/via.tsv",0,["score_plus_z"],False)[:,s]; neg=xq[:,None]!=xt[s]; pos=hq[:,None]==ht[s]; A,B=np.nonzero(neg); I,J=np.nonzero(pos); tot=np.array([(np.outer(w[hq],w[ht[s]])*neg).sum() for w in W]); out={}
    for n,m in {"search":sm,**{a:b[:,s] for a,b in P.items()}}.items():
        v=m[A,B]; o=np.argsort(-v,kind="stable")[:15000]; vs=v[o]; a,b=hq[A[o]],ht[s][B[o]]; y=vs[int(.005*len(v))]; Y=np.array([vs[np.searchsorted(np.cumsum(w[a]*w[b]),.005*z,side="right")] for w,z in zip(W,tot)]); pv=m[I,J]
        for lab,mk in (("all",np.ones(len(I),bool)),("TM < 0.45",TM[:,s][I,J]<.45)):
            c=np.bincount(hq[I][mk],minlength=nh); w1=mk/np.maximum(c,1)[hq[I]]; H0=np.bincount(hq[I],(pv>y)*w1,minlength=nh); H=np.zeros((2000,nh))
            for i in range(len(I)):
                if mk[i]: H[:,hq[I[i]]]+=(pv[i]>Y)*w1[i]
            out[n,lab]=(H0,H,c>0)
    return out
if __name__=="__main__":
    K=["A2","A3","A4"]+[f"R{i}" for i in range(4,21)]
    with Pool(6) as p: r=p.map(draw,K,chunksize=1)
    rows=[]
    for lab in ("all","TM < 0.45"):
        for n in P:
            for g,G in (("1-36",lit),("all",np.ones(nh,bool))):
                pt=[];num=0;den=0
                for d in r:
                    S,U=d["search",lab],d[n,lab]; m=G&S[2]; pt.append(100*(S[0]-U[0])[m].mean()); num=num+(W*(S[1]-U[1])*m).sum(1)/(W*m).sum(1)
                z=100*num/len(r); rows.append((g,lab,n,np.mean(pt),np.percentile(z,2.5),np.percentile(z,97.5),min(pt),max(pt),pt[0],pt[1],pt[2]))
    F=pd.DataFrame(rows,columns="known similarity tool mean_lead lo hi lowest_draw highest_draw A2 A3 A4".split()); F.to_csv(TB+"/one_target_20_draws.tsv",sep="\t",index=False,float_format="%.3f"); print(F.round(1).to_string())
    a=mat(X+"/alone/via.tsv",0,["score_plus_z"],False); pos=hq[:,None]==ht; und=(xq[:,None]==xt)&~pos; no=xt!="304"
    for lab,cols in (("all targets",np.ones(len(t),bool)),("without X-group 304",no)):
        for K_ in (800,2764,3997): print(lab,K_,"hits, confirmed %:",{n:round(100*pos[:,cols].ravel()[np.argsort(-m[:,cols].ravel(),kind="stable")[:K_]].mean(),1) for n,m in {"search":a,**P}.items()})
