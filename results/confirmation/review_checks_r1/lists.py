"""Parts B and F. python -I lists.py PRACTICAL.py DATA RESULTS OUT"""
import sys; src=open(sys.argv[1],encoding="utf8").read(); OUT=sys.argv[4]; sys.argv=["p",*sys.argv[2:5]]; exec(src[:src.index("for k,m in M.items()")])
g=pd.factorize(q.h_id)[0]; ng=g.max()+1; W=np.random.default_rng(0).multinomial(ng,np.ones(ng)/ng,2000); rng=np.random.default_rng(7); jit=rng.random(pos.shape); und=~pos&~neg; print("true",pos.sum(),"false",neg.sum(),"undecided",und.sum())
ci=lambda z:(np.percentile(z,2.5),np.percentile(z,97.5)); KS=(800,1600,2450,2764,3997); res={}; pq={}
for k,m in M.items():
    o=np.lexsort((jit.ravel(),-m.ravel()))[:40000]; a=o//m.shape[1]; assert m.ravel()[o[:12000]].min()>-1e8; p,f=pos.ravel()[o],neg.ravel()[o]
    def stat(w):
        u=w[g[a]]; c=np.cumsum(u); out=[]
        for K in KS:
            j=np.searchsorted(c,K*w[g].sum()/nq,side="left")+1; assert j<=len(a); s=u[:j]; hit=np.zeros(nq,bool); hit[a[:j][p[:j]&(s>0)]]=True; out.append((100*(s*p[:j]).sum()/s.sum(),100*(s*f[:j]).sum()/s.sum(),100*(w[g]*hit)[hasp].sum()/w[g][hasp].sum()))
        return np.array(out)
    res[k]=(stat(np.ones(ng,int)),np.stack([stat(w) for w in W]))
    r=np.lexsort((jit,-m),axis=1)[:,:10]; lst=np.take_along_axis(m,r,1)>-1e8; pq[k]=(np.take_along_axis(pos,r,1)&lst,np.take_along_axis(neg,r,1)&lst,lst)
rows=[]
for i,K in enumerate(KS):
    for k,(p,z) in res.items():
        for j,n in enumerate(("confirmed","false","queries_with_true_hit")): rows.append((f"{K} hits in all",k,n,p[i,j],res["search"][0][i,j]-p[i,j],*ci(res["search"][1][:,i,j]-z[:,i,j])))
wq=W[:,g]
for d in (1,3,5,10):
    for k in M:
        for n,ix in (("confirmed",0),("false",1)):
            y=100*pq[k][ix][:,:d].mean(1); s=100*pq["search"][ix][:,:d].mean(1); b=(wq@(s-y))/wq.sum(1); rows.append((f"top {d} per query",k,n,y.mean(),(s-y).mean(),*ci(b)))
B=pd.DataFrame(rows,columns="list tool measure value search_minus_tool lo hi".split()); B.to_csv(OUT+"/lists.tsv",sep="\t",index=False,float_format="%.3f"); print(B[B.measure!="false"].round(1).to_string())
# what the undecided hits of search are
cut=np.sort(M["search"][neg])[::-1][800]; hu=(M["search"]>cut)&und; oth=np.zeros_like(hu)
for k in list(M)[1:]: oth|=M[k]>np.sort(M[k][neg])[::-1][800]
xs=pd.Series(x(q)[np.nonzero(hu)[0]]).value_counts(); print("undecided hits of search",hu.sum(),"| also hit by another tool",(hu&oth).sum(),"| mean TM >= 0.5",(hu&(M["US-align"]>=.5)).sum(),"| X-groups",len(xs),"largest",xs.head(6).to_dict(),"| share of all undecided pairs %.1f%%"%(100*hu.sum()/und.sum()))
# F
xh=pd.factorize(np.r_[q.h_id,t.h_id])[0]; kq=t.known.astype(int).to_numpy(); lt=pos&(kq<=36); I,J=np.nonzero(lt); n=np.bincount(I,minlength=nq); w=1/n[I]; w/=np.bincount(g[np.unique(I)],minlength=ng)[g[I]]; w/=w.sum()
nr={k:np.searchsorted(-np.sort(-m[neg]),-m,side="left") if False else (np.sort(m[neg]).size-np.searchsorted(np.sort(m[neg]),m,side="right")) for k,m in M.items()}; N=neg.sum(); rows=[]
for c in ("search","LoL-align","Foldseek","US-align","via aligner"):
    s=np.minimum(nr["search"],nr[c])
    for f in (800/N,.001,.005): cut=np.sort(s[neg])[int(f*N)]; rows.append((c,f"{100*f:.3f}%",100*(w*(s[I,J]<cut)).sum(),100*(s[pos]<cut).mean(),int((s[neg]<cut).sum())))
F=pd.DataFrame(rows,columns="search_with budget recall_1_36 pooled_recall_all false_hits".split()); F.to_csv(OUT+"/two_tools.tsv",sep="\t",index=False,float_format="%.3f"); print(F.round(1).to_string())
