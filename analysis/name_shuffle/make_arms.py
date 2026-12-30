"""Hidden-names test inputs: backbone atoms only, coordinates untouched, residue names changed. No scoring. Usage: make_arms.py SRC OUT"""
import sys,os,random,hashlib,collections
src,out=sys.argv[1:3]; arms=[("orig",0,0)]+[(f"perm100_s{s}",1,s) for s in range(1,6)]+[(f"perm{int(100*f)}_s1",f,1) for f in (.25,.5,.75)]+[("ala",None,0)]; tot=collections.Counter(); same=collections.Counter()
for a,_,_ in arms: os.makedirs(f"{out}/{a}",exist_ok=True)
for fn in sorted(os.listdir(src)):
    L=[l for l in open(f"{src}/{fn}") if l.startswith("ATOM") and l[12:16].strip() in ("N","CA","C","O") and l[16] in " A"]
    keys=list(dict.fromkeys(l[21:27] for l in L)); nm={l[21:27]:l[17:20] for l in L}; h0=None
    for a,f,s in arms:
        r=random.Random(f"{fn}|{s}"); new=dict(nm)
        if f is None: new={k:"ALA" for k in keys}
        elif f>0:
            k=r.sample(keys,round(f*len(keys))); v=[nm[x] for x in k]; r.shuffle(v); new.update(zip(k,v))
        T=[l[:17]+new[l[21:27]]+l[20:] for l in L]; h=hashlib.md5("".join(l[:17]+l[20:] for l in T).encode()).hexdigest(); h0=h0 or h; assert h==h0
        if f is not None: assert sorted(new.values())==sorted(nm.values())
        tot[a]+=len(keys); same[a]+=sum(new[k]==nm[k] for k in keys); open(f"{out}/{a}/{fn}","w").write("".join(T)+"TER\nEND\n")
for a,_,_ in arms: print(a,len(os.listdir(f"{out}/{a}")),"residues",tot[a],"name unchanged %.1f%%"%(100*same[a]/tot[a]))
print("coordinates identical in every arm: PASS")
