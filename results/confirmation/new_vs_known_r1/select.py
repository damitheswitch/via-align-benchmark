"""Queries and target candidates of PROTOCOL.md. Usage: python -I select.py PROJECT WORK OUT [salt]   (salt changes the SHA-1 order, for the stress test)"""
import sys,os,hashlib,pandas as pd
P,W,O=sys.argv[1:4]; salt=sys.argv[4] if len(sys.argv)>4 else ""; os.makedirs(O,exist_ok=True); sha=lambda s:hashlib.sha1((salt+s).encode()).hexdigest()
q=pd.read_csv(W+"/data/b2fix/final/suiteB_domains.tsv",sep="\t",dtype=str,keep_default_na=False); assert len(q)==1708
q["o"]=q.domain_id.map(sha); q=q.sort_values(["h_id","o"]); q["k"]=q.groupby("h_id").cumcount(); q[q.k<3].drop(columns=["o"]).to_csv(O+"/queries.tsv",sep="\t",index=False)
e=pd.read_csv(W+"/data/suiteB/ecod.v296.F99.domains.txt",sep="\t",skiprows=4,dtype=str,keep_default_na=False,quoting=3); post=set(pd.read_csv(W+"/data/suiteB2/post_entries.tsv",sep="\t",dtype=str,keep_default_na=False).iloc[:,0].str.lower())
e=e[(e.pdb.str.len()==4)&~e.pdb.str.lower().isin(post)].copy(); e["h_id"]=e.f_id.str.split(".").str[:2].str.join("."); n=e.h_id.value_counts()
e=e[e.h_id.isin(set(q.h_id))&(e.valid_structure=="True")].copy(); r=e.seqid_range.str.extract(r"^([^:,]+):(\d+)-(\d+)$"); L=r[2].astype(float)-r[1].astype(float)+1; e=e[(r[0]==e.chain)&(L>=40)&(L<=1000)].copy()
e["o"]=e.ecod_domain_id.map(lambda s:hashlib.sha1(s.encode()).hexdigest()); e=e.sort_values(["h_id","f_id","o"]); e["rank_in_f"]=e.groupby(["h_id","f_id"]).cumcount(); e["fo"]=e.f_id.map(lambda s:hashlib.sha1(s.encode()).hexdigest()); e=e.sort_values(["h_id","rank_in_f","fo"]); e["k"]=e.groupby("h_id").cumcount(); c=e[e.k<9].copy(); c["known"]=c.h_id.map(n)
c.drop(columns=["o","fo"]).to_csv(O+"/target_candidates.tsv",sep="\t",index=False)
k=q[q.k<3]; g=k.h_id.map(n); print("queries",len(k),"groups",k.h_id.nunique(),"target candidates",len(c),"entries",c.pdb.nunique(),"groups with targets",c.h_id.nunique()); print("little-known (1-36):",(k.drop_duplicates("h_id").h_id.map(n)<=36).sum(),"groups; targets after cap",c[(c.k<5)].shape[0])
