import pandas as pd, json
from rcsb_fetch import *
c=json.load(open('../data/raw_sources/rcsb_cache_cpdb.json'))
d=pd.read_csv('../data/raw_sources/cpdbfull.csv'); d['gain']=d.tmscore_cp_min-d.tmscore_min
s=d[(d.gain>=0.1)&(d.tmscore_cp_min>=0.55)].copy()
rows=[]
for r in s.itertuples():
    a=chain_info(c.get(r.Protein1[:4].upper()),r.Protein1[4:]); b=chain_info(c.get(r.Protein2[:4].upper()),r.Protein2[4:])
    if not a or not b: continue
    if a['type']!='Protein' or b['type']!='Protein': continue
    same=bool(set(a['uniprot'])&set(b['uniprot']))
    rows.append(dict(sc1=r.Protein1_sccs,sc2=r.Protein2_sccs,p1=r.Protein1,p2=r.Protein2,gain=r.gain,cp=r.tmscore_cp_min,tm=r.tmscore_min,c1=a['cl30'],c2=b['cl30'],same=same,l1=a['len'],l2=b['len'],d1=a['desc'],d2=b['desc'],o1=a['org'],o2=b['org'],u1=a['uniprot'],u2=b['uniprot'],s1=a['seq'],s2=b['seq']))
x=pd.DataFrame(rows); print(len(x), x.same.sum())
def fam(sc,u,dsc):
    if isinstance(sc,str): return 'S:'+'.'.join(sc.split('.')[:3])
    if u: return 'U:'+u[0]
    return 'D:'+dsc.lower()[:25]
x['f1']=[fam(a,b,c_) for a,b,c_ in zip(x.sc1,x.u1,x.d1)]
x['f2']=[fam(a,b,c_) for a,b,c_ in zip(x.sc2,x.u2,x.d2)]
x['key']=x.apply(lambda r:'|'.join(sorted([r.f1,r.f2])),axis=1)
print(x.key.nunique())
x=x.sort_values('cp',ascending=False)
y=x.drop_duplicates('key'); print(len(y), y.same.sum())
x.to_pickle('cpdb_cand.pkl')
pd.set_option('display.width',250,'display.max_colwidth',34,'display.max_rows',500)
print(y[['p1','p2','gain','cp','same','l1','l2','d1','d2']].head(130).to_string())
