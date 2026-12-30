"""Exploratory, after the main result: what a user sees. Search scores come from one query per call. Usage: python -I practical.py DATA RESULTS OUT"""
import sys,os,numpy as np,pandas as pd
D,X,O=sys.argv[1:4]; os.makedirs(O,exist_ok=True); R=lambda f:pd.read_csv(f,sep="\t",dtype=str,keep_default_na=False); q,t=R(D+"/queries.tsv"),R(D+"/targets.tsv"); b=lambda s:s.str.replace(r"^.*/","",regex=True).str.replace(r":.*$","",regex=True).str.replace(r"\.pdb$","",regex=True)
qi=pd.Series(range(len(q)),b(q.domain_file)); ti=pd.Series(range(len(t)),b(t.file))
def mat(f,h,c):  # stops on an unknown id, a pair listed twice, a missing pair (all tools but search) and any score that is not a number; "-" is allowed only in exh.tsv with 0 aligned residues
    e=["aligned"] if f=="exh.tsv" else []; d=pd.read_csv(f"{X}/alone/{f}",sep="\t",header=h,usecols=[0,1]+c if h is None else ["query","target"]+c+e,dtype=str,keep_default_na=False); k0=list(d.columns[:2]); a,z=qi.reindex(b(d[k0[0]])).to_numpy(),ti.reindex(b(d[k0[1]])).to_numpy(); assert np.isfinite(a).all() and np.isfinite(z).all(),f+": unknown id"; a,z=a.astype(int),z.astype(int)
    assert len(np.unique(a*len(t)+z))==len(d),f+": pair twice"; assert f=="via.tsv" or len(d)==len(q)*len(t),f+": pairs missing"
    if e: no=d[c[0]]=="-"; assert (no==(d.aligned=="0")).all(),f+": odd empty row"; d.loc[no,c[0]]="-1e9"
    v=np.mean([pd.to_numeric(d[k],errors="raise").to_numpy(float) for k in c],0); assert np.isfinite(v).all(),f+": score not finite"
    M=np.full((len(q),len(t)),-1e9); M[a,z]=v; return M
M={"search":mat("via.tsv",0,["score_plus_z"]),"LoL-align":mat("lol.m8",None,[3]),"Foldseek":mat("fs.m8",None,[3]),"US-align":mat("us.tsv",None,[2,3]),"via aligner":mat("exh.tsv",0,["z"])}
pos=q.h_id.to_numpy()[:,None]==t.h_id.to_numpy(); x=lambda d:d.f_id.str.split(".").str[0].to_numpy(); neg=x(q)[:,None]!=x(t); kn=t.known.astype(int).to_numpy(); hasp=pos.any(1); nq=len(q); rows=[]; ok=[]
for k,m in M.items():
    v=np.sort(m[neg])[::-1]
    for f in (.1,.5,1,2,5,10):
        cut=v[int(f*nq)]; tp=((m>cut)&pos).sum(); fp=((m>cut)&neg).sum(); rows.append((k,f,tp,fp,tp/pos.sum(),tp/(tp+fp),((m>cut)&pos).any(1)[hasp].mean()))
    ok.append(m>v[int(.005*len(v))])
d=pd.DataFrame(rows,columns="tool false_hits_per_query true_hits false_hits pooled_recall precision queries_with_a_true_hit".split()); d.to_csv(O+"/false_hits.tsv",sep="\t",index=False,float_format="%.4f")
print("true relatives per query",round(pos.sum()/nq,2),"of",len(t),"targets"); print((100*d.pivot(index="false_hits_per_query",columns="tool",values="precision")[list(M)]).round(1)); print((100*d.pivot(index="false_hits_per_query",columns="tool",values="queries_with_a_true_hit")[list(M)]).round(1))
tm=M["US-align"]; only=pos&ok[0]&~ok[1]&~ok[2]&~ok[3]&~ok[4]&(kn<=36); miss=pos&~ok[0]&(ok[1]|ok[2]|ok[3]|ok[4])&(kn<=36); print("1-36 known: found by search alone",only.sum(),"pairs in",len(set(q.h_id[only.any(1)])),"groups; missed by search, found by another",miss.sum(),"pairs in",len(set(q.h_id[miss.any(1)])),"groups")
nm=[c for c in ("h_name","f_name","x_name") if c in t.columns]; C=[]
for lab,w in (("search alone",only),("search misses",miss)):
    for i,j in np.argwhere(w): C.append(dict(kind=lab,query=q.domain_id[i],target=t.ecod_domain_id[j],h_id=q.h_id[i],known=kn[j],mean_tm=tm[i,j],search=M["search"][i,j],**{n:t[n][j] for n in nm}))
C=pd.DataFrame(C); C.to_csv(O+"/case_candidates.tsv",sep="\t",index=False,float_format="%.3f"); u=C.sort_values("search",ascending=False).drop_duplicates(["kind","h_id"]); print(u[u.kind=="search alone"].head(8).to_string()); print(u[u.kind=="search misses"].head(4).to_string())
