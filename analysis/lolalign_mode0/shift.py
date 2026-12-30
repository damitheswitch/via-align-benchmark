"""Copy a domain folder, moving files with any |coordinate| > 999 by whole angstroms toward the origin (shape and decimals kept)."""
import sys,os
a,b=sys.argv[1:3]; os.makedirs(b,exist_ok=True); n=0
for f in sorted(os.listdir(a)):
    L=open(f"{a}/{f}").read().splitlines(True); A=[i for i,l in enumerate(L) if l[:6] in("ATOM  ","HETATM")]
    X=[[float(L[i][j:j+8]) for j in(30,38,46)] for i in A]
    if max(abs(v) for x in X for v in x)>999:
        s=[round(sum(x[k] for x in X)/len(X)) for k in range(3)]; n+=1
        for i,x in zip(A,X):
            c="".join("%8.3f"%(v-w) for v,w in zip(x,s)); assert len(c)==24; L[i]=L[i][:30]+c+L[i][54:]
        assert max(abs(v-w) for x in X for v,w in zip(x,s))<=999
    open(f"{b}/{f}","w").write("".join(L))
print("files",len(os.listdir(b)),"moved",n)
