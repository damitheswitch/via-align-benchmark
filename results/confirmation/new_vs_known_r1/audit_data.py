"""Checks the inputs of the test against the original files; reads no score. Usage: python -I audit_data.py WORK (needs gemmi)"""
import sys,gzip,re,os,random,numpy as np,pandas as pd,gemmi
from multiprocessing import Pool
W=sys.argv[1]; O=W+"/data/nvk_r1"; R=lambda f,**k:pd.read_csv(f,sep="\t",dtype=str,keep_default_na=False,**k); q,t=R(O+"/queries.tsv"),R(O+"/targets.tsv")
def say(n,ok,x=""): print("PASS" if ok else "FAIL",n,x)
def date(p):  # reads only up to the end of the revision history table
    on=False; H=[]; D=[]
    with gzip.open(f"{O}/cif/{p}.cif.gz","rt",errors="replace") as f:
        for l in f:
            if l.startswith("_pdbx_audit_revision_history."): on=True; H.append(l.split()[0].split(".")[1]); D+=re.findall(r"\d{4}-\d\d-\d\d",l)
            elif on and l[0]=="#": break
            elif on: D+=re.findall(r"\d{4}-\d\d-\d\d",l)
    return p,min(D) if D else "9999"
def xyz(f):
    X=[];n=0
    for l in open(f):
        if l[:6] in("ATOM  ","HETATM"): X+= [float(l[30:38]),float(l[38:46]),float(l[46:54])]
    return f,np.abs(X).max()
def main():
    with Pool(3) as P: d=dict(P.imap_unordered(date,sorted(set(t.pdb.str.lower())),chunksize=20)); c=P.map(xyz,[f"{O}/q/{f}" for f in q.domain_file]+[f"{O}/t/{f}" for f in t.file],chunksize=50)
    late=[(p,x) for p,x in d.items() if x>"2024-04-12"]; say("every target entry released up to 2024-04-12 (dates from the mmCIF files)",not late,f"latest {max(d.values())} late {late[:5]}")
    say("coordinates within 999 A",max(x for _,x in c)<=999,f"{len(c)} files, max {max(x for _,x in c)}")
    e=R(W+"/data/suiteB/ecod.v296.F99.domains.txt",skiprows=4,quoting=3).set_index("ecod_domain_id"); j=t.ecod_domain_id.map(e.f_id); say("target labels equal ECOD",(j==t.f_id).all() and (t.f_id.str.split(".").str[:2].str.join(".")==t.h_id).all())
    s=q.f_id.str.split(".").str[:2].str.join("."); say("query H-group agrees with its F-group",(s==q.h_id).all(),f"{(s!=q.h_id).sum()} differ")
    k=q.domain_id; f=k.map(e.f_id); say("query labels equal ECOD",f.notna().all() and (f==q.f_id).all(),f"unfound {f.isna().sum()} differ {(f.notna()&(f!=q.f_id)).sum()}")
    say("no domain or PDB entry in both sets",not set(q.domain_file.str[1:5])&set(t.pdb.str.lower())); say("at most 3 queries and 5 targets per group",q.groupby("h_id").size().max()<=3 and t.groupby("h_id").size().max()<=5)
    os.makedirs(O+"/aud",exist_ok=True); sc=[c for c in q.columns if "seq" in c.lower()]; print("query columns",list(q.columns))
    def fa(rows,p): open(p,"w").write("".join(f">{n}\n{s}\n" for n,s in rows))
    def seq(p): return "".join(gemmi.find_tabulated_residue(r.name).one_letter_code.upper().replace(" ","X") for r in gemmi.read_structure(p)[0][0])
    fa([(f,seq(f"{O}/q/{f}")) for f in q.domain_file],O+"/aud/q.fa"); fa([(f,seq(f"{O}/t/{f}")) for f in t.file],O+"/aud/t.fa")
if __name__=="__main__": main()
