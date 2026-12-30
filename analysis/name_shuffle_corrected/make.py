"""Write four backbone-only versions of every corrected B2 domain: true / perm / rand / ala residue names. Coordinates never change."""
import os,sys,zlib,numpy as np
S=__import__("os").path.expanduser("~")+"/vabench/data/b2fix/dom/"; W=__import__("os").path.expanduser("~")+"/vabench/data/why/"; BB={" N  "," CA "," C  "," O  "}
D={}
for f in sorted(os.listdir(S)):
    L=[l for l in open(S+f) if l[:6] in("ATOM  ","HETATM") and l[12:16] in BB]; k=[l[21:27] for l in L]; u=list(dict.fromkeys(k)); nm=dict(zip(k,(l[17:20] for l in L))); D[f]=(L,k,u,[nm[x] for x in u])
pool=np.array([a for v in D.values() for a in v[3]])
for v in ("true","perm","rand","ala"):
    os.makedirs(W+v,exist_ok=True)
    for f,(L,k,u,a) in D.items():
        r=np.random.default_rng(zlib.crc32(f.encode())); b=a if v=="true" else list(r.permutation(a)) if v=="perm" else list(r.choice(pool,len(a))) if v=="rand" else ["ALA"]*len(a); m=dict(zip(u,b))
        open(W+v+"/"+f,"w").write("".join("ATOM  "+l[6:17]+m[x]+l[20:] for l,x in zip(L,k))+"TER\nEND\n")
xyz=lambda p:[l[30:54] for l in open(p) if l[:4]=="ATOM"]; nam=lambda p:[l[17:20] for l in open(p) if l[12:16]==" CA "]
for f in list(D)[::50]:
    a=xyz(W+"true/"+f); assert all(xyz(W+v+"/"+f)==a for v in("perm","rand","ala")); assert sorted(nam(W+"true/"+f))==sorted(nam(W+"perm/"+f))
print("ok",{v:len(os.listdir(W+v)) for v in("true","perm","rand","ala")},"names changed by perm %.2f"%np.mean([x!=y for f in D for x,y in zip(nam(W+"true/"+f),nam(W+"perm/"+f))]))
