"""Inputs for the embedding tools: the 800 queries exactly as in embed_r1, and the 2,070 targets in the same form (chain A, resolved residues, coordinates within +-999 A). Usage: python -I inputs.py DATA OLD_IN OUT"""
import sys,os,shutil,json,numpy as np,pandas as pd
D,Q,O=sys.argv[1:4]; os.makedirs(O+"/pdb",exist_ok=True); assert not os.listdir(O+"/pdb"); R=lambda f:pd.read_csv(f,sep="\t",dtype=str,keep_default_na=False); st=lambda f:os.path.basename(f)[:-4]
T={"ALA":"A","ARG":"R","ASN":"N","ASP":"D","CYS":"C","GLN":"Q","GLU":"E","GLY":"G","HIS":"H","ILE":"I","LEU":"L","LYS":"K","MET":"M","PHE":"F","PRO":"P","SER":"S","THR":"T","TRP":"W","TYR":"Y","VAL":"V","MSE":"M","SEC":"U","PYL":"O"}
old={}; 
for l in open(Q+"/b2.fasta"):
    if l[0]==">": k=l[1:].strip()
    else: old[k]=l.strip()
q=[st(f) for f in R(D+"/queries.tsv").domain_file]; t=[st(f) for f in R(D+"/targets.tsv").file]; assert not set(q)&set(t) and set(q)<=set(old); fa=[(k,old[k]) for k in sorted(q)]; most=0
for k in q: shutil.copy(f"{Q}/pdb/{k}.pdb",f"{O}/pdb/{k}.pdb")
for k in sorted(t):
    A=[l for l in open(f"{D}/t/{k}.pdb").read().splitlines() if l.startswith(("ATOM","HETATM"))]; X=np.array([[float(l[a:a+8]) for a in(30,38,46)] for l in A]); assert np.isfinite(X).all() and np.abs(X).max()<=999,k; most=max(most,np.abs(X).max()); s,last=[],None
    for l in A:
        if l[12:16].strip()=="CA" and l[21:27]!=last: s.append(T.get(l[17:20].strip(),"X")); last=l[21:27]
    assert len(s)>=40,k; open(f"{O}/pdb/{k}.pdb","w",newline="\n").write("\n".join(l[:21]+"A"+l[22:] for l in A)+"\nTER\nEND\n"); fa.append((k,"".join(s)))
open(O+"/b2.fasta","w",newline="\n").write("".join(f">{k}\n{s}\n" for k,s in fa)); print(json.dumps(dict(queries=len(q),targets=len(t),largest_coordinate=float(most),residues=sum(len(s) for _,s in fa),over_512=sum(len(s)>512 for _,s in fa),with_X=sum("X" in s for _,s in fa))))
