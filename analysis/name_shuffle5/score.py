"""Score the five-shuffle control by PROTOCOL.md. Writes names.csv."""
import os; os.environ.setdefault("OMP_NUM_THREADS","4")
import sys,pathlib; sys.path.insert(0,str(pathlib.Path(__file__).resolve().parents[3]/"analysis/step11_why")); from common import *
W=R+"shuffle5_r1/"; SH=[f"perm{s}" for s in range(1,6)]; A=["true",*SH]
def load(p,c,hdr):
    d=pd.read_csv(p,sep="\t",usecols=["query","target",c]) if hdr else pd.read_csv(p,sep="\t",header=None,names=["query","target","evalue","bits"])
    v=pd.to_numeric(d[c],errors="raise"); assert np.isfinite(v).all(),p
    assert not (np.isnan(ix(d["query"])).any() or np.isnan(ix(d["target"])).any()),p
    return inf(sym(mats(d["query"],d["target"],[v])[0]))
V={a:load(W+a+"/via.tsv","score_plus_z",True) for a in A}|{"fs3di":load(W+"fs3di/fs.m8","bits",False)}
V["true_fullfile_check"]=viaS(O+"/via_native20.tsv")
FP=(.001,.0025,.005,.01); B=1000; g=H[I][hard]; c0=np.bincount(g,minlength=nh); hh=c0>0; ga,gb=H[I][neg],H[J][neg]; nn=int(neg.sum())
print("hard pairs",len(g),"negatives",nn,"groups",hh.sum())
Wt=np.random.default_rng(0).multinomial(nh,np.ones(nh)/nh,B).astype(float); pr=np.bincount(ga*nh+gb); z=np.flatnonzero(pr); tot=np.concatenate([(w[:,z//nh]*w[:,z%nh])@pr[z] for w in np.array_split(Wt,20)])
def one(v):
    vn,vh=v[neg],v[hard]; KK=int(.09*nn); top=np.argpartition(-vn,KK)[:KK]; top=top[np.argsort(-vn[top],kind="stable")]; vt=vn[top]; a,b=ga[top],gb[top]; P,Q={},{}
    pg=lambda t:np.bincount(g,vh>t,minlength=nh)/np.maximum(c0,1)
    for f in FP: r=pg(max(vt[int(f*nn)],-1e9)); P[f]=np.array([(c0@r)/c0.sum(),r[hh].mean()]); Q[f]=np.empty((B,2))
    for i,w in enumerate(Wt):
        cs=np.cumsum(w[a]*w[b])
        for f in FP: r=pg(max(vt[min(np.searchsorted(cs,f*tot[i],side="right"),KK-1)],-1e9)); Q[f][i]=((w*c0)@r)/(w@c0),((w*hh)@r)/(w@hh)
    return P,Q
from multiprocessing import get_context
with get_context("fork").Pool(4) as p: Z=dict(zip(V,p.map(one,V.values())))
Z["shuffled_mean5"]=tuple({f:np.mean([Z[a][k][f] for a in SH],0) for f in FP} for k in(0,1)); rows=[]
for k,(P,Q) in Z.items():
    for f in FP:
        for j,m in enumerate(("pooled","group mean")):
            L=lambda ref:(P[f][j]-Z[ref][0][f][j],*np.percentile(Q[f][:,j]-Z[ref][1][f][:,j],[2.5,97.5])); rows.append((k,f,m,P[f][j],*L("fs3di"),*L("true")))
D=pd.DataFrame(rows,columns="arm fpr measure recall minus_fs3di fs_lo fs_hi minus_true true_lo true_hi".split()); D.to_csv(pathlib.Path(__file__).with_name("names.csv"),index=False,float_format="%.5f")
pd.set_option("display.width",250); print(D[D.fpr==.005].to_string(float_format="%.4f"))
s=Z["shuffled_mean5"]; f=.005
for j,m in ((1,"PRIMARY group mean"),(0,"secondary pooled")):
    ol=Z["true"][0][f][j]-Z["fs3di"][0][f][j]; l=s[0][f][j]-Z["fs3di"][0][f][j]; o=Z["true"][1][f][:,j]-Z["fs3di"][1][f][:,j]; q=s[1][f][:,j]-Z["fs3di"][1][f][:,j]; lo,hi=np.percentile(q,[2.5,97.5])
    print(m,"true lead %.4f shuffled lead %.4f [%.4f, %.4f] kept %.0f%% [%s]"%(ol,l,lo,hi,100*l/ol,", ".join("%.0f"%x for x in np.percentile(100*q/o,[2.5,97.5]))),"=>","mostly structural" if lo>0 and l>=.8*ol else "depends on names" if l<=.03 else "partly dependent")
