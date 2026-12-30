"""Per PDB chain: do ECOD range ends fall on observed residues, and inside the chain, under sequence vs author numbering? Uses ALL single-chain ranges of each chain in ECOD, not only our candidates."""
import sys,re,os,gzip,gemmi,pandas as pd,collections; from multiprocessing import Pool
cand,ec,cif,out=sys.argv[1:5]; d=pd.read_csv(cand,sep="\t",dtype=str,keep_default_na=False); P=set(d.pdb); R=collections.defaultdict(list)
for l in open(ec,encoding="utf8",errors="replace"):
    a=l.split("\t",9)
    if len(a)>8 and a[4] in P:
        for x in a[7].split(","):
            m=re.match(r"([^:]+):(-?\d+)-(-?\d+)$",x.strip())
            if m: R[a[4]].append((a[1],m[1],int(m[2]),int(m[3])))
def f(p):
    q=f"{cif}/{p}.cif.gz"; o=[]
    if not os.path.exists(q): return o
    st=gemmi.read_structure(q); st.setup_entities(); L=collections.defaultdict(set); A=collections.defaultdict(set); same=collections.defaultdict(list)
    for c in st[0]:
        for x in c:
            t=gemmi.find_tabulated_residue(x.name)
            if x.label_seq and t and t.is_amino_acid(): L[c.name].add(x.label_seq); A[c.name].add(x.seqid.num); same[c.name].append(x.label_seq-x.seqid.num)
    for i,c,a,b in R[p]:
        if c in L and any(same[c]): o.append((p,c,i,a,b,a in L[c],b in L[c],a in A[c],b in A[c],collections.Counter(same[c]).most_common(1)[0][0]))
    return o
if __name__=="__main__":
    with Pool(6) as pool: r=[x for y in pool.map(f,sorted(P),chunksize=8) for x in y]
    D=pd.DataFrame(r,columns="pdb chain d a b sa sb aa ab shift".split()); D.to_csv(out+"/ends.tsv",sep="\t",index=False); print("range pieces in chains where the numberings differ:",len(D)); print("both ends observed: sequence %.1f%%, author %.1f%%"%(100*(D.sa&D.sb).mean(),100*(D.aa&D.ab).mean())); g=D.assign(s=D.sa.astype(int)+D.sb,u=D.aa.astype(int)+D.ab).groupby(["pdb","chain"]).agg(n=("s","size"),s=("s","sum"),u=("u","sum")); print("chains",len(g),"| sequence fits all ends:",(g.s==2*g.n).sum(),"| author fits all ends:",(g.u==2*g.n).sum(),"| ONLY sequence fits all:",((g.s==2*g.n)&(g.u<2*g.n)).sum(),"| ONLY author fits all:",((g.u==2*g.n)&(g.s<2*g.n)).sum()); g["mode"]=["seq" if a==2*k and b<2*k else "auth" if b==2*k and a<2*k else "both" if a==b==2*k else "seq more" if a>b else "auth more" if b>a else "tie" for k,a,b in zip(g.n,g.s,g.u)]; g.to_csv(out+"/modes.tsv",sep="\t"); print(g["mode"].value_counts().to_dict())
    old="e9ep5D1 e9meyB1 e9vujL1 e9tp5A1 e9yd8B1 e9h6hB3 e9n47A1 e8y9dA01 e9ow2B1 e9kn2A1 e9kqgB2 e9bvkA2 e9c38A1 e9ldyA2 e9h4xA1 e9lklI1 e9mg4A1 e8z7aC1 e9urzD2 e9ll2A1 e9g8sk1 e8r5nA02 e9l7lA1 e9qdtA1 e9oeeA1 e9h1qA3 e9jwyA2 e9k6mB1 e9w9eA3 e9ccgA1 e9rdhC2 e9lfnB1".split(); x=D[D.d.isin(old)].copy(); x["mode"]=[g.loc[(p,c),"mode"] for p,c in zip(x.pdb,x.chain)]; print("the 'old better' files:",x["mode"].value_counts().to_dict())
