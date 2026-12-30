"""True and five shuffled-name versions of the corrected B2 domains, backbone only, coordinates within +-999 A."""
import os,zlib,numpy as np
S=__import__("os").path.expanduser("~")+"/vabench/data/b2fix/dom/"; W=__import__("os").path.expanduser("~")+"/vabench/data/shuffle5_r1/"; BB={" N  "," CA "," C  "," O  "}
moved=[]; ch=tot=0
for v in ["true"]+[f"perm{s}" for s in range(1,6)]: os.makedirs(W+v)
for f in sorted(os.listdir(S)):
    L=[l for l in open(S+f) if l[:6] in("ATOM  ","HETATM") and l[12:16] in BB]
    x=np.array([[float(l[i:i+8]) for i in(30,38,46)] for l in L]); assert np.isfinite(x).all(),f
    if np.abs(x).max()>999:
        y=x-np.round((x.max(0)+x.min(0))/2); moved.append(f)
        assert np.abs(np.linalg.norm(y-y[0],axis=1)-np.linalg.norm(x-x[0],axis=1)).max()<1e-6; x=y
    assert np.abs(x).max()<=999,f
    k=[l[21:27] for l in L]; u=list(dict.fromkeys(k)); nm=dict(zip(k,(l[17:20] for l in L))); a=[nm[r] for r in u]
    for v in ["true"]+[f"perm{s}" for s in range(1,6)]:
        b=a if v=="true" else list(np.random.default_rng([int(v[4:]),zlib.crc32(f.encode())]).permutation(a)); assert sorted(a)==sorted(b)
        if v!="true": ch+=sum(p!=q for p,q in zip(a,b)); tot+=len(a)
        m=dict(zip(u,b)); open(W+v+"/"+f,"w").write("".join("ATOM  "+l[6:17]+m[r]+l[20:30]+"%8.3f%8.3f%8.3f"%tuple(c)+l[54:] for l,r,c in zip(L,k,x))+"TER\nEND\n")
print("domains",len(os.listdir(W+"true")),"moved",len(moved),"names changed %.3f"%(ch/tot))
