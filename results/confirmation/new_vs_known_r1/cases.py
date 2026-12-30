"""Worked cases: for each pair the rank and false hits above it in the query's own list for every tool, and the residue pairs that via-align search shares with US-align. Search: one query per call. Usage: python -I cases.py DATA RESULTS OUT"""
import sys,os,subprocess as sp,tempfile,shutil,numpy as np,pandas as pd
D,X,O=sys.argv[1:4]; R=lambda f,**k:pd.read_csv(f,sep="\t",dtype=str,keep_default_na=False,**k); b=lambda s:s.str.replace(r"^.*/","",regex=True).str.replace(r":.*$","",regex=True).str.replace(r"\.pdb$","",regex=True)
C=[("gain","e9if7SC2","e6bk8O2"),("gain","e9ycvC3","e1rniA1"),("gain","e8rdeD1","e6z3mc1"),("miss","e9ivcD1","e8esvB01"),("miss","e12duL1","e5fmnB1"),("label","e9n8gA3","e5xljA1")]
q,t=R(D+"/queries.tsv"),R(D+"/targets.tsv"); q.index,t.index=q.domain_id,t.ecod_domain_id; qx,tx=dict(zip(b(q.domain_file),q.x_id)),dict(zip(b(t.file),t.f_id.str.split(".").str[0])); th=dict(zip(b(t.file),t.h_id)); need={b(q.domain_file[[a]]).iloc[0] for _,a,_ in C}
qxx=dict(zip(b(q.domain_file),q.f_id.str.split(".").str[0])); S={}
for k,(f,h,c) in {"search":("alone/via.tsv",0,["score_plus_z"]),"LoL-align":("lol.m8",None,[3]),"Foldseek":("fs.m8",None,[3]),"US-align":("us.tsv",None,[2,3]),"via aligner":("exh.tsv",0,["z"])}.items():
    d=R(f"{X}/{f}",header=h); a=b(d.iloc[:,0]); m=a.isin(need); d,a=d[m],a[m]; S[k]=pd.DataFrame(dict(a=a,c=b(d.iloc[:,1]),s=np.mean([pd.to_numeric(d[z].replace("-","-1e9"),errors="raise") for z in c],0)))
def ca(f): return [l[22:27].strip() for l in open(f) if l[:4] in("ATOM","HETA") and l[12:16].strip()=="CA" and l[16] in " A1"]
rows=[]
for kind,x,y in C:
    fq,ft=q.domain_file[x],t.file[y]; a,c=b(pd.Series([fq,ft])); r=dict(kind=kind,query=x,target=y,query_h=q.h_id[x],target_h=t.h_id[y],known=t.known[y],query_name=q.h_name[x] or q.f_name[x],target_name=t.h_name[y] or t.f_name[y],query_family=q.f_name[x],target_family=t.f_name[y])
    for k,e in S.items():
        g=e[e.a==a]; i=g[g.c==c]; s=float(i.s.iloc[0]) if len(i) else np.nan; w=g.c.map(tx)!=qxx[a]; w&=g.c!=c; r[k+"_score"]=s; r[k+"_rank"]=int((g.s>s).sum()+1) if len(i) else "not listed"; r[k+"_false_above"]=int((g.s[w]>=s).sum()) if len(i) else ""
    T=tempfile.mkdtemp(); os.makedirs(T+"/q"); os.makedirs(T+"/t"); shutil.copy(f"{D}/q/{fq}",T+"/q"); shutil.copy(f"{D}/t/{ft}",T+"/t"); u=sp.run(["USalign",f"{D}/q/{fq}",f"{D}/t/{ft}","-outfmt","1"],capture_output=True,text=True).stdout.split("\n"); s1,s2=[l.strip() for l in u if l and l[0] not in ">#$"][:2]; i=j=0; U=set()
    for p,z in zip(s1,s2):
        if p!="-" and z!="-": U.add((i,j))
        i+=p!="-"; j+=z!="-"
    v=sp.run(["via-align","search",f"{X}/alone/one/{fq}" if 0 else T+"/q",f"{X}/dbt",T+"/o","--min-score","-20","--residues","-t","4"],capture_output=True,text=True); d=R(T+"/o"); d=d[b(d.target)==c]
    rq,rt=ca(f"{D}/q/{fq}"),ca(f"{D}/t/{ft}")
    if len(d):
        z=d[[n for n in d.columns if "residue" in n and "aligned" in n or n in("residues","pairs")][0]].iloc[0]; V=[tuple(p.split(":")) for p in z.split(",") if ":" in p]; cl=lambda s:s.split("/")[-1].strip(); P=[(rq.index(cl(m)),rt.index(cl(n))) for m,n in V if cl(m) in rq and cl(n) in rt]
        r.update(search_pairs=len(P),usalign_pairs=len(U),shared=len(set(P)&U),shared_within_4=sum(any((m+k,n) in U for k in range(-4,5)) for m,n in P),rmsd=d.rmsd.iloc[0],identity=d.identity.iloc[0])
    rows.append(r); shutil.rmtree(T)
z=pd.DataFrame(rows); z.to_csv(O+"/cases.tsv",sep="\t",index=False,float_format="%.3f"); print(z.T.to_string())
