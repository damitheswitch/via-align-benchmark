"""Takes the cut targets, keeps the first five usable ones per H-group in the frozen order, moves every structure so that all coordinates lie within +-999 A, and writes the query and target folders. Usage: python -I prep.py WORK OUT"""
import sys,os,numpy as np,pandas as pd
W,O=sys.argv[1:3]; R=lambda f:pd.read_csv(f,sep="\t",dtype=str,keep_default_na=False)
c=R(O+"/target_candidates.tsv"); c["k"]=c.k.astype(int); x=R(O+"/cut/cut.tsv"); c=c.merge(x[["ecod_domain_id","length","file","observed"]],on="ecod_domain_id",how="inner"); 
def full(f):  # share of residues with N, CA, C and O (amendment 1)
    z={}
    for l in open(f"{O}/cut/pdb/{f}"):
        if l[:6] in("ATOM  ","HETATM"): z.setdefault(l[21:27],set()).add(l[12:16].strip())
    return sum({"N","CA","C","O"}<=v for v in z.values()),len(z)
B=c.file.map(full); c["full"]=[a for a,_ in B]; bad=(c.full<40)|(c.full<.8*np.array([b for _,b in B])); print("left out, backbone incomplete:",int(bad.sum()),c.ecod_domain_id[bad].tolist()); c=c[~bad]
c=c[(c.length.astype(int)>=40)&(c.observed.astype(float)>=.8)].sort_values(["h_id","k"]); c["n"]=c.groupby("h_id").cumcount(); c=c[c.n<5]
q=R(O+"/queries.tsv"); moved=0; most=0
def put(s,t):
    global moved,most
    L=open(s).read().splitlines(True); a=[i for i,l in enumerate(L) if l[:6] in("ATOM  ","HETATM")]; X=np.array([[float(L[i][j:j+8]) for j in(30,38,46)] for i in a])
    if np.abs(X).max()>999:
        X-=np.round((X.max(0)+X.min(0))/2); moved+=1; L=[l for l in L if l[:6]!="ANISOU"]; a=[i for i,l in enumerate(L) if l[:6] in("ATOM  ","HETATM")]
        for i,z in zip(a,X): L[i]=L[i][:30]+"%8.3f%8.3f%8.3f"%tuple(z)+L[i][54:]
    assert np.isfinite(X).all() and np.abs(X).max()<=999,s; most=max(most,np.abs(X).max()); open(t,"w").writelines(L)
for d in("q","t"): os.makedirs(f"{O}/{d}",exist_ok=True); assert not os.listdir(f"{O}/{d}"),d+" is not empty"
for f in q.domain_file: put(f"{W}/data/b2fix/dom/{f}",f"{O}/q/{f}")
for f in c.file: put(f"{O}/cut/pdb/{f}",f"{O}/t/{f}")
assert not set(q.domain_file)&set(c.file); c.to_csv(O+"/targets.tsv",sep="\t",index=False); g=c.groupby("h_id").size()
print("queries",len(q),"targets",len(c),"groups",len(g),"targets per group",g.value_counts().sort_index().to_dict(),"moved",moved,"largest coordinate",most)
k=c.drop_duplicates("h_id").set_index("h_id").known.astype(int); u=set(q.h_id)&set(k.index); print("groups with queries and targets",len(u),"| known 1-10:",sum(k[h]<=10 for h in u),"1-36:",sum(k[h]<=36 for h in u)); print("positive pairs",int(q.h_id.map(g).fillna(0).sum()))
