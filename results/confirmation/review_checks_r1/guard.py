"""Coordinate guard and target subsets. python -I guard.py DATA OUT"""
import sys,os,numpy as np,pandas as pd
D,O=sys.argv[1:3]; os.makedirs(O,exist_ok=True); big=0
for d in "qt":
    fs=sorted(os.listdir(f"{D}/{d}"))
    for f in fs:
        X=np.array([[float(l[a:a+8]) for a in (30,38,46)] for l in open(f"{D}/{d}/{f}") if l[:6] in ("ATOM  ","HETATM")]); assert np.isfinite(X).all() and np.abs(X).max()<=999,f; big=max(big,np.abs(X).max())
    print(d,len(fs),"files, largest coordinate so far",big)
t=pd.read_csv(D+"/targets.tsv",sep="\t",dtype=str,keep_default_na=False)
def put(s,k):
    assert len(s)==451 and s.h_id.is_unique; r=f"{O}/{k}"; os.makedirs(r+"/t",exist_ok=True); s=s.copy(); s["n"]="0"; s.to_csv(r+"/targets.tsv",sep="\t",index=False)
    for f in s.file:
        if not os.path.lexists(f"{r}/t/{f}"): os.symlink(f"{D}/t/{f}",f"{r}/t/{f}")
    assert len(os.listdir(r+"/t"))==451
put(t[t.n=="0"],"A1")
for i in (1,2,3): put(t.sample(frac=1,random_state=i).drop_duplicates("h_id").sort_values("h_id"),f"A{i+1}")
