"""Queries of the three other SHA-1 orders (salts alt1, alt2, alt3) that are not in the main set, plus 20 of the main set as a control. Every coordinate is brought within +-999 A. Usage: python -I alt_prep.py WORK OUT"""
import sys,os,shutil,numpy as np,pandas as pd
W,O=sys.argv[1:3]; R=lambda f:pd.read_csv(f,sep="\t",dtype=str,keep_default_na=False); d=O+"/alt/q"; os.makedirs(d,exist_ok=True); assert not os.listdir(d),"not empty"
s0=R(O+"/queries.tsv").domain_file.tolist(); new=sorted(set().union(*[R(f"{O}/alt/alt{i}/queries.tsv").domain_file for i in(1,2,3)])-set(s0)); ctl=sorted(s0)[::40]; moved=0; most=0
for f in new:
    L=open(f"{W}/data/b2fix/dom/{f}").read().splitlines(True); a=[i for i,l in enumerate(L) if l[:6] in("ATOM  ","HETATM")]; X=np.array([[float(L[i][j:j+8]) for j in(30,38,46)] for i in a])
    if np.abs(X).max()>999:
        X-=np.round((X.max(0)+X.min(0))/2); moved+=1; L=[l for l in L if l[:6]!="ANISOU"]; a=[i for i,l in enumerate(L) if l[:6] in("ATOM  ","HETATM")]
        for i,z in zip(a,X): L[i]=L[i][:30]+"%8.3f%8.3f%8.3f"%tuple(z)+L[i][54:]
    assert np.isfinite(X).all() and np.abs(X).max()<=999,f; most=max(most,np.abs(X).max()); open(f"{d}/{f}","w").writelines(L)
for f in ctl: shutil.copy(f"{O}/q/{f}",f"{d}/{f}")
print("new",len(new),"control",len(ctl),"files",len(os.listdir(d)),"moved",moved,"largest coordinate",most)
