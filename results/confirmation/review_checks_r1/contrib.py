"""Parts C, D, E. Uses the loading, thresholds and resamples of the frozen analyze.py. python -I contrib.py ANALYZE.py QUERIES TARGETS SCORES OUT"""
import sys; src=open(sys.argv[1],encoding="utf8").read(); OUT=sys.argv[5]; sys.argv=["a",*sys.argv[2:5],OUT]; exec(src[:src.index("KN=((")])
lt=(kn[g]>=1)&(kn[g]<=36); rows=[]; Hb={}
def per(k,w):  # hits per group, and per group and resample
    v,y,Y,_=Z[k]; o=np.argsort(v); vs,gs,ws=v[o],g[o],w[o]; return np.bincount(g,(v>y[.005])*w,minlength=nh),np.stack([np.bincount(gs[(j:=np.searchsorted(vs,c,side="right")):],ws[j:],minlength=nh) for c in Y[.005]])
def diff(w,G):
    s=per("search",w); d=W[:,G].sum(1); return {k:(100*(s[0]-(p:=per(k,w))[0])[G].sum()/len(G),100*(W[:,G]*(s[1]-p[1])[:,G]).sum(1)/d) for k in list(M)[1:]}
ci=lambda z:(np.percentile(z,2.5),np.percentile(z,97.5)); BN=(("<0.45",-1,.45),("0.45-0.55",.45,.55),(">=0.55",.55,2))
for lab,mask in (("1-36",lt),("all",np.ones(len(I),bool))):
    w=wt(mask); G=np.unique(g[mask]); T=diff(w,G); parts={b_:diff(w*((TM>=a)&(TM<z)),G) for b_,a,z in BN}
    for k in T:
        assert abs(sum(parts[b_][k][0] for b_ in parts)-T[k][0])<1e-9; rows.append((lab,k,"total",T[k][0],*ci(T[k][1]),100.,100.,100.))
        for b_ in parts: rows.append((lab,k,b_,parts[b_][k][0],*ci(parts[b_][k][1]),100*parts[b_][k][0]/T[k][0],*ci(100*parts[b_][k][1]/T[k][1])))
C=pd.DataFrame(rows,columns="known tool similarity points lo hi share_pct share_lo share_hi".split()); C.to_csv(OUT+"/contributions.tsv",sep="\t",index=False,float_format="%.3f"); print(C.round(1).to_string())
# E
fq,ft=q.f_id.to_numpy()[I].astype(str),t.f_id.to_numpy()[J].astype(str); un=lambda s:np.char.endswith(s,".0"); two=(fq!=ft)&~un(fq)&~un(ft); rows=[]
for lab,m in (("1-36, two assigned different families",lt&two),("1-36, same, TM < 0.45",lt&two&(TM<.45)),("all, two assigned different families",two)): lead(m,.005,dict(test=lab),rows)
E=pd.DataFrame(rows); E.to_csv(OUT+"/assigned.tsv",sep="\t",index=False,float_format="%.4f"); print(E.round(3).to_string())
# D
lk=np.log10(np.maximum(kn[g],1)); X=np.column_stack([np.ones(len(g)),lk,TM,TM**2,TM**3]); rows=[]; KB=(("none",-1,-1),("1-10",1,10),("11-36",11,36),("37-104",37,104),("105-408",105,408),(">408",409,1e9))
for lab,a,z in KB:
    w=wt(~((kn[g]>=a)&(kn[g]<=z))); XX=np.stack([np.bincount(g,w*X[:,i]*X[:,j],minlength=nh) for i in range(5) for j in range(5)],1)
    for k in ("LoL-align","Foldseek","US-align","via aligner"):
        def fit(u,ys,yk):
            y=(Z["search"][0]>ys)*1.-(Z[k][0]>yk); return 100*np.linalg.solve((u@XX).reshape(5,5),u@np.stack([np.bincount(g,w*X[:,i]*y,minlength=nh) for i in range(5)],1))[1]
        r=[fit(W[i],Z["search"][2][.005][i],Z[k][2][.005][i]) for i in range(NB)]; rows.append((lab,k,fit(np.ones(nh),Z["search"][1][.005],Z[k][1][.005]),*ci(r)))
S_=pd.DataFrame(rows,columns="bin_left_out tool slope lo hi".split()); S_.to_csv(OUT+"/slope_leave_bin_out.tsv",sep="\t",index=False,float_format="%.3f"); print(S_.round(1).to_string())
