import json,re,pandas as pd
from rcsb_fetch import *
R='../data/raw_sources/'
DOI_MAYR='doi:10.1186/1472-6807-7-50'; DOI_CPDB='doi:10.1093/nar/gkn679'; DOI_CIRPIN='doi:10.1073/pnas.2605178123'
URL_RIPC='https://pbwww.services.came.sbg.ac.at/?p=148'
GH='https://github.com/aidenkoloj/CIRPIN/tree/main/'
des={}
for l in open(R+'scopedes.txt'):
    f=l.rstrip('\n').split('\t')
    if len(f)>=5 and f[1]=='px': des[f[3].strip()]=(f[2],f[4])
fam_names={}
for l in open(R+'scopedes.txt'):
    f=l.rstrip('\n').split('\t')
    if len(f)>=5 and f[1] in('fa','sf'): fam_names[f[2]]=f[4]
def sid2pc(sid):
    sid=sid.strip()
    if sid not in des:
        alt=[k for k in des if k[:6]==sid[:6]]
        if alt: sid=alt[0]
        else: return sid[1:5].upper(),sid[5].upper(),'n/a','(not in SCOPe 2.08; chain from sid)'
    sc,reg=des[sid]; m=re.match(r'(\w{4}) (\w):(.*)',reg)
    return m.group(1).upper(),m.group(2),sc,m.group(3)
rows=[]  # dict
def add(p1,c1,p2,c2,t,fam,src,note):
    rows.append(dict(pdb1=p1.upper(),chain1=c1,pdb2=p2.upper(),chain2=c2,cp_type=t,family=fam,source_reference=src,note=note))
def famname(sc): 
    return fam_names.get(sc,fam_names.get(sc.rsplit('.',1)[0],''))
# A. RIPC P-class
ripc=[('d1nkla_','d1qdma1'),('d1nlsa_','d2bqpa_'),('d1qasa2','d1rsya_'),('d1b5ta_','d1k87a2'),('d1jwyb_','d1puja_'),('d1jwyb_','d1u0la2'),('d1nw5a_','d2adma1'),('d1gsaa1','d2hgsa1'),('d1qq5a_','d3chya_'),('d1kiaa_','d1nw5a_')]
cls={'d1nkla_':'P','d1b5ta_':'R+P','d1jwyb_':'I+P','d1nw5a_':'I+P','d1gsaa1':'P+C','d1qq5a_':'I+P','d1kiaa_':'I+P'}
for a,b in ripc:
    pa,ca,sa,ra=sid2pc(a); pb,cb,sb,rb=sid2pc(b)
    add(pa,ca,pb,cb,'natural',f'{sa} / {sb}: {famname(sa)}',f'{DOI_MAYR}; {URL_RIPC}',f'RIPC benchmark case flagged P (circular permutation) in RIPC table; SCOP domains {a}({ra}) vs {b}({rb}); domain-level pair, use residue ranges to trim')
# B. CIRPIN literature benchmark
bench=pd.read_csv(R+'bench.csv',header=0).iloc[:11]
for r in bench.itertuples(index=False):
    qs,ts=str(r[1]).strip(),str(r[4]).strip()
    if qs.startswith('nan'): continue
    if not qs.startswith('d'): continue
    pa,ca,sa,ra=sid2pc(qs); pb,cb,sb,rb=sid2pc(ts)
    add(pa,ca,pb,cb,'natural',f'{sa} / {sb}: {famname(sa)}',f'{DOI_CIRPIN}; {GH}scope40/benchmark/cp_benchmark_db.csv; orig. ref: {str(r[8])[:110]}',f'CIRPIN literature-derived benchmark ({str(r[7]) if str(r[7])!="nan" else "no comment"}); SCOP domains {qs}({ra}) vs {ts}({rb})')
# special: 2gtg/1qdm row uses qz/k8 odd row
for qs,ts,ref in [('d1qzya1','d2dk8a1','Structure and computational analysis of a novel protein with metallopeptidase-like and circularly permuted winged-helix-turn-helix domains (CIRPIN benchmark ref)')]:
    pass
# C. engineered parent/CP pairs
e=pd.read_csv('eng_candidates.csv')
e=e.sort_values('cov',ascending=False)
seen={}
for r in e.itertuples():
    if seen.get(r.acc,0)>=2: continue
    seen[r.acc]=seen.get(r.acc,0)+1
    d=f'doi:{r.doi}' if isinstance(r.doi,str) else 'no-doi'
    add(r.cp,r.cpch,r.parent,r.pch,'engineered',r.title.split(' ')[0]+'...' if False else f'UniProt {r.acc}',f'https://www.rcsb.org/structure/{r.cp} ({d}); CP rotation verified by exact 5-mer anchor test of SEQRES vs parent {r.parent} (this work)',f'{r.title}; parent cut point at parent residue index ~{r.cut}; cp_len={r.lcp} parent_len={r.lpar}; permuted entry first, wild-type/parent second')
# D. CPDB-derived
x=pd.read_pickle('cpdb_cand.pkl')
x=x[x.sc1.notna()&x.sc2.notna()].copy()
x['sf1']=x.sc1.str.rsplit('.',n=1).str[0]; x['sf2']=x.sc2.str.rsplit('.',n=1).str[0]
z=x[(x.sf1==x.sf2)&(x.l1>=50)&(x.l2>=50)&(x.cp>=0.6)&(x.gain>=0.1)].copy()
z['key']=z.apply(lambda r:'|'.join(sorted([r.sc1,r.sc2])),axis=1)
z=z.sort_values('cp',ascending=False)
used={}; per={}; 
for r in z.itertuples():
    if per.get(r.key,0)>=3: continue
    if used.get(r.p1[:4],0)>=2 or used.get(r.p2[:4],0)>=2: continue
    if r.p1[:4]==r.p2[:4]: continue
    per[r.key]=per.get(r.key,0)+1; used[r.p1[:4]]=used.get(r.p1[:4],0)+1; used[r.p2[:4]]=used.get(r.p2[:4],0)+1
    eng = r.same or bool(re.search('permut',r.d1+' '+r.d2,re.I))
    add(r.p1[:4],r.p1[4:],r.p2[:4],r.p2[4:],'engineered' if eng else 'natural',f'{r.sc1} / {r.sc2}: {famname(r.sc1)}',f'{DOI_CPDB}; {GH}cpdb_comparison/foldseek_CPDB_comparison/cpdb_pdbs_2/CPDB_full_data_ark.csv',f'CPDB pair; TM-align {r.tm:.2f} vs TM-align -cp {r.cp:.2f} (min-normalised, via CIRPIN repo); {r.d1[:35]} vs {r.d2[:35]}'+('; same UniProt -> permuted variant of same gene' if r.same else ''))
df=pd.DataFrame(rows)
df.to_pickle('final_cp_raw.pkl'); print(df.cp_type.value_counts(), len(df))
