"""Independent check of the final sets. Shares no code with cut.py: reads raw mmCIF text (no gemmi), compares every CA atom.
Usage: verify.py NAME FINAL_TABLE DOMDIR CIFDIR SEQRES.gz ECOD_LIST. Exit 1 on any failure."""
import sys,gzip,csv,os,re,shlex,collections; from multiprocessing import Pool
name,tab,dom,cif,sr,ec=sys.argv[1:7]; R=list(csv.DictReader(open(tab),delimiter="\t")); T3=dict(zip("ALA ARG ASN ASP CYS GLN GLU GLY HIS ILE LEU LYS MET PHE PRO SER THR TRP TYR VAL MSE".split(),"ARNDCQEGHILKMFPSTWYVM"))
KNOWN={('e9kf6A1',1),('e8zt4B1',1)}  # one modified residue each (HS8, 4HH) that gemmi does not list as an amino acid; left out of the file
def atoms(p,want):
    out=collections.defaultdict(dict); cols=[]; on=False; model=None
    for l in gzip.open(p,"rt"):
        if l.startswith("_atom_site."): cols.append(l.split(".")[1].strip()); on=True; continue
        if on:
            if l[0] in "#_l": break
            f=l.split() if '"' not in l and "'" not in l else shlex.split(l) if l.count("'")%2==0 else l.replace('"',"").split()
            if len(f)!=len(cols): f=l.replace('"',"").split()
            c=dict(zip(cols,f)); model=model or c["pdbx_PDB_model_num"]
            if c["pdbx_PDB_model_num"]!=model or c["label_atom_id"]!="CA" or c["label_seq_id"] in ".?" or c["auth_asym_id"] not in want: continue
            out[c["auth_asym_id"]].setdefault(int(c["label_seq_id"]),[]).append((c["label_comp_id"],float(c["Cartn_x"]),float(c["Cartn_y"]),float(c["Cartn_z"])))
    return out
def go(g):
    p,rs=g; A=atoms(f"{cif}/{p}.cif.gz",{r["chain"] for r in rs}); e=[]
    for r in rs:
        ch,a,b=re.match(r"(.+):(\d+)-(\d+)$",E[r["domain_id"]]).groups(); a,b=int(a),int(b); exp=[v for k,v in sorted(A[r["chain"]].items()) if a<=k<=b]
        L=[(l[17:20].strip(),float(l[30:38]),float(l[38:46]),float(l[46:54])) for l in open(f"{dom}/{r['domain_file']}") if l[:6] in("ATOM  ","HETATM") and l[12:16].strip()=="CA"]
        if len(L)!=int(r["length"]) or len(L)!=len(r["seq"]): e.append((r["domain_id"],"file/table length differ",len(L),r["length"]))
        elif len(L)!=len(exp) and (r["domain_id"],len(exp)-len(L)) not in KNOWN: e.append((r["domain_id"],"residue count differs from mmCIF",len(L),len(exp)))
        elif len(L)==len(exp) and any(not any(x[0]==y[0] and max(abs(x[i]-y[i]) for i in(1,2,3))<.002 for y in v) for x,v in zip(L,exp)): e.append((r["domain_id"],"CA atoms differ"))
        elif len(L)>b-a+1: e.append((r["domain_id"],"longer than ECOD range"))
        elif any(T3.get(x[0],"X")!=s and T3.get(x[0]) for x,s in zip(L,r["seq"])): e.append((r["domain_id"],"sequence differs"))
    return e
ids={r["domain_id"] for r in R}; E={}; F={}
for l in open(ec,encoding="utf8",errors="replace"):
    a=l.split("\t",8)
    if len(a)>7 and a[1] in ids: E[a[1]]=a[7]; F[a[1]]=a[3]
if __name__=="__main__":
    G=collections.defaultdict(list); [G[r["pdb"]].append(r) for r in R]
    with Pool(8) as P: bad=[x for y in P.map(go,G.items(),chunksize=4) for x in y]
    fs=os.listdir(dom); q=collections.defaultdict(list); [q[r["seq"]].append(r) for r in R]
    X=[("rows vs files",len(R),len(fs))] if len(R)!=len(fs) or set(fs)!={r["domain_file"] for r in R} else []
    X+=[("duplicate ids",)] if len(ids)!=len(R) else []; X+=[("label differs from ECOD",r["domain_id"]) for r in R if F.get(r["domain_id"])!=r["f_id"]]; X+=[("identical sequence twice",[r["domain_id"] for r in v]) for v in q.values() if len(v)>1]
    print(name,"domains",len(R),"| atom-level failures",len(bad),bad[:8],"| set-level failures",len(X),X[:8]); sys.exit(int(bool(bad or X)))
