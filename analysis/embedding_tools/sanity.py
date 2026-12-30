import numpy as np, pandas as pd, os
h=os.path.expanduser("~"); S=h+"/embed_r1/scores/"; ids=[x.strip() for x in open(S+"ids.txt")]; d=pd.read_csv(h+"/release_data/suiteB2_domains.tsv",sep="\t",dtype=str).set_index("domain_id").loc[ids]
n=len(ids); I,J=np.triu_indices(n,1); f,hh,x=[np.unique(d[c].astype(str),return_inverse=True)[1] for c in ("f_id","h_id","x_id")]; un=d.f_id.str.endswith(".0").to_numpy()
fam=(f[I]==f[J])&~un[I]&~un[J]; hard=(hh[I]==hh[J])&(f[I]!=f[J]); neg=x[I]!=x[J]; L=d.seq.str.len().to_numpy()
def auc(p,q):
    a=np.concatenate([p,q]); o=np.argsort(a,kind="stable"); r=np.empty(len(a)); r[o]=np.arange(1,len(a)+1); return (r[:len(p)].sum()-len(p)*(len(p)+1)/2)/len(p)/len(q)
for k in ("TM-Vec","FoldExplorer","Progres","pLM-BLAST"):
    M=np.load(S+k+".npy"); v=np.nan_to_num((M[I,J]+M[J,I])/2,nan=-9); t=np.quantile(v[neg],.995); print(k,"same family pairs",fam.sum(),"recall@0.5%%: family %.1f hard %.1f"%(100*(v[fam]>t).mean(),100*(v[hard]>t).mean()),"AUC family %.3f hard %.3f"%(auc(v[fam],v[neg]),auc(v[hard],v[neg])),"threshold %.3f"%t,"diag min",np.nanmin(np.diag(M)))
    for a,b in ((0,1),(5,900),(37,1500)): print("  ",ids[a],ids[b],round(float(M[a,b]),6),end="")
    print()
rows=pd.DataFrame(dict(i=I[fam],j=J[fam])).sample(3,random_state=1); P=np.load(S+"Progres.npy"); print([(ids[a],ids[b],round(float(P[a,b]),6)) for a,b in rows.to_numpy()])
