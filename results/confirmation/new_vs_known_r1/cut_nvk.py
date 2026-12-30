"""Cut ECOD domains from mmCIF by SEQUENCE numbering (label_seq) and check every file. Offline: uses cached mmCIFs only.
Usage: cut.py CAND.tsv SEQRES.gz CIFDIR OUTDIR   (writes OUTDIR/pdb/*.pdb, OUTDIR/cut.tsv, OUTDIR/rejected.tsv). Exit 1 if any written file fails a check."""
import sys,re,os,gzip,gemmi,pandas as pd; from multiprocessing import Pool
cand,sr,cif,out=sys.argv[1:5]; os.makedirs(out+"/pdb",exist_ok=True); d=pd.read_csv(cand,sep="\t",dtype=str,keep_default_na=False); want={(p,c) for p,c in zip(d.pdb,d.chain)}; S={}; k=None
for l in gzip.open(sr,"rt"):
    if l[0]==">": h=l[1:].split()[0]; k=(h[:4].lower(),h.split("_",1)[1]); k=k if k in want else None
    elif k: S[k]=S.get(k,"")+l.strip()
rx=re.compile(r"^([^:]+):(\d+)-(\d+)$")
def aa(n): t=gemmi.find_tabulated_residue(n); return t is not None and t.is_amino_acid()
def one(n): c=gemmi.find_tabulated_residue(n).one_letter_code.upper(); return c if c.isalpha() else "X"
def entry(g):
    pdb,rs=g; ok=[]; bad=[]; f=f"{cif}/{pdb}.cif.gz"
    if not os.path.exists(f): return ok,[(r["ecod_domain_id"],"no mmCIF") for r in rs]
    st=gemmi.read_structure(f); st.remove_hydrogens(); st.remove_alternative_conformations(); st.setup_entities()
    for r in rs:
        i=r["ecod_domain_id"]; m=rx.match(r["seqid_range"]); s=S.get((pdb,r["chain"]))
        if not m or not s: bad.append((i,"range or SEQRES missing")); continue
        ch,a,b=m[1],int(m[2]),int(m[3])
        if ch!=r["chain"] or b>len(s) or a<1: bad.append((i,"range outside sequence")); continue
        res=[]; auth=[]; seen=set()
        for c in st[0]:
            if c.name!=ch: continue
            for x in c:
                if x.label_seq is None or not a<=x.label_seq<=b or not aa(x.name) or x.label_seq in seen: continue
                if x.find_atom("CA","*") is None: continue
                seen.add(x.label_seq); res.append(x); auth.append(x.seqid.num)
        if not res: bad.append((i,"no residues observed")); continue
        o=[x.label_seq for x in res]; mism=sum(one(x.name)!=s[x.label_seq-1] and s[x.label_seq-1]!="X" and one(x.name)!="X" for x in res)
        if o!=sorted(o): bad.append((i,"residues out of order")); continue
        if mism>max(1,.02*len(res)): bad.append((i,f"sequence mismatch {mism}/{len(res)}")); continue
        ns=gemmi.Structure(); ns.cell=st.cell; ns.spacegroup_hm=st.spacegroup_hm; nm=gemmi.Model("1"); nc=gemmi.Chain("A")
        for j,x in enumerate(res,1):
            y=gemmi.Residue(); y.name=x.name; y.seqid=gemmi.SeqId(j," "); y.het_flag="A"
            for q in x: y.add_atom(q)
            nc.add_residue(y)
        nm.add_chain(nc); ns.add_model(nm); ns.setup_entities(); fn=f"{i}.pdb"; ns.write_pdb(f"{out}/pdb/{fn}")
        seq="".join(one(x.name) for x in res); same=sum(p==q for p,q in zip(o,auth))/len(o)
        # read the file back: count and sequence must match what was selected
        t=gemmi.read_structure(f"{out}/pdb/{fn}")[0][0]; back="".join(one(x.name) for x in t)
        ok.append(dict(ecod_domain_id=i,length=len(res),seq=seq,file=fn,range_len=b-a+1,observed=len(res)/(b-a+1),label_first=o[0],label_last=o[-1],author_equals_label=round(same,3),chain_len=len(s),pass_check=back==seq and len(res)<=b-a+1 and a<=o[0] and o[-1]<=b))
    return ok,bad
if __name__=="__main__":
    G=[(p,g.to_dict("records")) for p,g in d.groupby("pdb")]
    with Pool(6) as p: R=p.map(entry,G,chunksize=8)
    o=pd.DataFrame([x for a,_ in R for x in a]).sort_values("ecod_domain_id"); b=pd.DataFrame([x for _,a in R for x in a],columns=["d","why"]); o.to_csv(out+"/cut.tsv",sep="\t",index=False); b.to_csv(out+"/rejected.tsv",sep="\t",index=False)
    print("candidates",len(d),"cut",len(o),"rejected",len(b),b.why.str.replace(r"\d+/\d+","",regex=True).value_counts().to_dict()); print("author numbering differs from sequence numbering in",(o.author_equals_label<.5).sum()); print("observed share of range",o.observed.describe().round(3).to_dict()); print("FAILED CHECKS",(~o.pass_check).sum()); sys.exit(int((~o.pass_check).any()))
