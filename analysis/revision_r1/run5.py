"""Intervals for the lead by known members and by hard pairs in the group, with the threshold set again in each of 1,000 resamples of all H-groups, as in the main comparison. Point values must equal run.py and run2.py. Writes results_v1/revision/B2_precutoff_size.tsv and B2_group_size.tsv (the versions in this folder hold the threshold fixed). Run in WSL."""
import sys,numpy as np,pandas as pd
P=__import__("os").environ["BENCH_ROOT"]; WK=__import__("os").path.expanduser("~")+"/vabench"; CA=WK+"/results/revision_r1/cache"
src=open(f"{P}/scripts/sensitivity/b2_audit.py",encoding="utf8").read(); src=src[:src.index("ST = {k: setup")]; sys.argv=["x",WK,"b2fix",CA,f"{P}/results_v1/sensitivity","2"]; exec(src)
X,H,Fa=F(xid),F(hid),F(dom.f_id.to_numpy()); hard=(H[I]==H[J])&(Fa[I]!=Fa[J]); neg=X[I]!=X[J]; nh=H.max()+1; g=H[I][hard]; c0=np.bincount(g,minlength=nh); hn=np.array(sorted(set(hid)))
h=pd.read_csv(f"{P}/results_v1/revision/h_group_table.tsv",sep="\t",dtype={"h_id":str}); pre=h.set_index("h_id").pre_cutoff_domains.reindex(hn).fillna(0).to_numpy()
has=np.flatnonzero(c0); z=pre[has]; q=np.quantile(z,[0,.25,.5,.75,1]); Q=[has[(z>=q[i])&((z<q[i+1])|(i==3))] for i in range(4)]
W_=np.random.default_rng(0).multinomial(nh,np.ones(nh)/nh,1000).astype(float); hx=np.zeros(nh,int); hx[H]=X; nd=np.bincount(H,minlength=nh); a_=H[I][neg]; b_=H[J][neg]
nn=int(neg.sum()); KK=int(.05*nn); res={}
for t in ("VIA search (score+Z)","LoL-align mode 1 (bits)","Foldseek (bits)","VIA aligner (Z)","US-align (mean TM)"):
    v=pairs((ld("us","TM1")+ld("us","TM2"))/2) if t=="US-align (mean TM)" else T[t](); vn,vh=v[neg],v[hard]; top=np.argpartition(-vn,KK)[:KK]; top=top[np.argsort(-vn[top],kind="stable")]; vt=vn[top]; a1,b1=a_[top],b_[top]; o=np.argsort(vh,kind="stable"); vs,gs=vh[o],g[o]; R=np.empty((1000,nh))
    for i,w in enumerate(W_):
        a=w*nd; tot=(a.sum()**2-(np.bincount(hx,a)**2).sum())/2; cs=np.cumsum(w[a1]*w[b1]); y=max(vt[min(np.searchsorted(cs,.005*tot,side="right"),KK-1)],-1e9); R[i]=np.bincount(gs[np.searchsorted(vs,y,side="right"):],minlength=nh)/np.maximum(c0,1)
    res[t]=R
S="VIA search (score+Z)"; b=c0[has]; BINS={"1-5":has[b<=5],"6-50":has[(b>5)&(b<=50)],"51-500":has[(b>50)&(b<=500)],">500":has[b>500]}
def full(t):
    v=pairs((ld("us","TM1")+ld("us","TM2"))/2) if t=="US-align (mean TM)" else T[t](); vn=v[neg]; k=int(.005*nn); y=max(np.partition(vn,nn-1-k)[nn-1-k],-1e9); return np.bincount(g[v[hard]>y],minlength=nh)/np.maximum(c0,1)
PT={t:full(t) for t in res}; R5=f"{P}/results/confirmation/revision_r1/"
for name,col,ST in (("B2_precutoff_size","quarter",{str(i+1):k for i,k in enumerate(Q)}),("B2_group_size","hard_pairs_in_group",BINS)):
    o=pd.read_csv(R5+name+".tsv",sep="\t",dtype={col:str}); o=o[o.tool.isin(res)].copy(); L,Hh=[],[]
    for q_,t in zip(o[col],o.tool):
        k=ST[q_]; ref=o[(o[col]==q_)&(o.tool==t)].iloc[0]; lead=(PT[S][k]-PT[t][k]).mean(); assert abs(lead-ref.search_minus)<2e-4 and len(k)==ref.groups,(name,q_,t,lead,ref.search_minus)
        den=W_[:,k].sum(1); ok=den>0; d=((W_[:,k]*(res[S][:,k]-res[t][:,k])).sum(1)[ok]/den[ok]); L.append(np.percentile(d,2.5)); Hh.append(np.percentile(d,97.5))
    lo,hi=("lo","hi") if "lo" in o else ("search_minus_lo","search_minus_hi"); o[lo],o[hi]=np.round(L,4),np.round(Hh,4); o.to_csv(f"{P}/results_v1/revision/{name}.tsv",sep="\t",index=False,lineterminator="\n"); print(o.to_string())
