import pandas as pd, json, re
from rcsb_fetch import *
from Bio import Align
exec(open('build_final.py').read().split("# A. RIPC")[0])  # helpers/consts
df=pd.read_pickle('final_cp_raw.pkl')
rows=df.to_dict('records')
def add(p1,c1,p2,c2,t,fam,src,note):
    rows.append(dict(pdb1=p1.upper(),chain1=c1,pdb2=p2.upper(),chain2=c2,cp_type=t,family=fam,source_reference=src,note=note))
cpdb=pd.read_csv(R+'cpdbfull.csv')
for a,b,why in [('2cnaA','2bqpA','classic: concanavalin A vs pea lectin'),('1gbgA','1ajkA','classic: beta-glucanase vs engineered CP beta-glucanase'),('1gbgA','1ajoA','classic: beta-glucanase vs engineered CP beta-glucanase'),('2cnaA','1g9fA','legume lectin'),]:
    m=cpdb[(cpdb.Protein1==a)&(cpdb.Protein2==b)|(cpdb.Protein1==b)&(cpdb.Protein2==a)]
    if len(m)==0: print('not in CPDB',a,b); continue
    r=m.iloc[0]
    eng=('1gbg' in a)
    add(r.Protein1[:4],r.Protein1[4:],r.Protein2[:4],r.Protein2[4:],'engineered' if eng else 'natural',f'{r.Protein1_sccs} / {r.Protein2_sccs}',f'{DOI_CPDB}; {GH}cpdb_comparison/foldseek_CPDB_comparison/cpdb_pdbs_2/CPDB_full_data_ark.csv',f'CPDB pair ({why}); TM-align {min(r.tmscore_min,r.tmscore_max):.2f} vs TM-align -cp {r.tmscore_cp_min:.2f}')
df=pd.DataFrame(rows)
for col,pc in [('chain1','pdb1'),('chain2','pdb2')]:
    m=(df[pc]=='1JWY')&(df[col]=='B'); df.loc[m,col]='A'
# natural pre-translational CP: pro-ConA precursor (6XT6) vs mature ConA already via engineered? relabel
df.loc[(df.pdb1=='6XT6'),'cp_type']='natural'
df.loc[(df.pdb1=='6XT6'),'note']=df.loc[(df.pdb1=='6XT6'),'note']+'; NOTE: ConA is permuted post-translationally in the plant (natural), 6XT6 is the unpermuted precursor'
# dedupe unordered
df['k']=df.apply(lambda r:'|'.join(sorted([r.pdb1+r.chain1,r.pdb2+r.chain2])),axis=1)
dup=df[df.duplicated('k',keep=False)]
merged=[]
for k,g in df.groupby('k',sort=False):
    r=g.iloc[0].to_dict()
    if len(g)>1:
        r['source_reference']=' ; '.join(dict.fromkeys(g.source_reference)); r['note']=' || '.join(dict.fromkeys(g.note))[:600]
    merged.append(r)
df=pd.DataFrame(merged).drop(columns='k')
# reclassify CPDB pairs involving a known engineered CP entry
hits=json.load(open(R+'rcsb_cache_cphits.json'))
eng_set={k for k,v in hits.items() if v and re.search('permut',v['struct']['title'],re.I)}-{'1MVE','6XT6','1T9H','2XHH','2XHJ','2GA8','2GAA'}
m=(df.cp_type=='natural')&df.source_reference.str.contains('gkn679')&(df.pdb1.isin(eng_set)|df.pdb2.isin(eng_set))
print('reclassified',m.sum()); df.loc[m,'cp_type']='engineered'
df.loc[m,'note']=df.loc[m,'note']+'; one partner is an engineered CP entry per RCSB title'
# controls
des2=des
o=pd.read_csv(R+'other.tsv',sep='\t')
ctr=[]
for r in o.itertuples():
    try: pa,ca,sa,ra=sid2pc(r.query); pb,cb,sb,rb=sid2pc(r.target)
    except Exception as ex: continue
    if sa.rsplit('.',1)[0]!=sb.rsplit('.',1)[0] or pa==pb: continue
    ctr.append(dict(pdb1=pa,chain1=ca,pdb2=pb,chain2=cb,cp_type='control',family=f'{sa} / {sb}: {famname(sa)}',source_reference=f'{DOI_CIRPIN}; {GH}scope40/other_homologous_pairs_scope40_dedup_asym.tsv',note=f'non-CP homolog control (same SCOPe superfamily; insertion/extension/rewiring, TM-align -cp gives no gain: TM {r.tm_score:.2f} vs -cp {r.tm_score_cp:.2f}); domains {r.query}({ra}) vs {r.target}({rb}); label derived from TM-align (CIRPIN pipeline) NOT literature-curated'))
df=pd.concat([df,pd.DataFrame(ctr)],ignore_index=True)
# RCSB verification
ids=sorted(set(df.pdb1)|set(df.pdb2))
cache=R+'rcsb_final_cache.json'
c=fetch(ids,cache)
al=Align.PairwiseAligner(); al.mode='global'; al.open_gap_score=-10; al.extend_gap_score=-0.5
from Bio.Align import substitution_matrices
al.substitution_matrix=substitution_matrices.load('BLOSUM62')
ok=[]; 
for r in df.itertuples():
    a=chain_info(c.get(r.pdb1),r.chain1); b=chain_info(c.get(r.pdb2),r.chain2)
    if not a or not b or a['type']!='Protein' or b['type']!='Protein':
        ok.append(('FAIL',None,None,None)); continue
    s1,s2=a['seq'],b['seq']
    try:
        aln=al.align(s1,s2)[0]; 
        m=sum(1 for (i,j) in zip(*[ [x for r_ in aln.aligned[0] for x in range(*r_)], [x for r_ in aln.aligned[1] for x in range(*r_)] ]) if s1[i]==s2[j])
        ident=100*m/min(len(s1),len(s2))
    except Exception as ex: ident=None
    ok.append(('OK',a['len'],b['len'],ident))
df['ver']=[o_[0] for o_ in ok]; df['len1']=[o_[1] for o_ in ok]; df['len2']=[o_[2] for o_ in ok]; df['ident']=[o_[3] for o_ in ok]
print(df.ver.value_counts()); print(df[df.ver=='FAIL'][['pdb1','chain1','pdb2','chain2','cp_type']])
df=df[df.ver=='OK'].copy()
df['note']=df.apply(lambda r:r.note+f'; seqid~{r.ident:.0f}% (global BLOSUM62, over shorter chain; ignores CP so underestimates for CPs); len {r.len1}/{r.len2}' if r.ident is not None else r.note,axis=1)
def tier(r):
    s=r.source_reference
    if r.cp_type=='control': return 'tier=control'
    if 'rotation verified' in s: return 'tier=B (engineered; CP sequence rotation verified by k-mer test vs parent; cited RCSB entry)'
    if '1472-6807' in s or 'cp_benchmark_db' in s: return 'tier=A (literature-curated benchmark)'
    return 'tier=C (CPDB/CPSARST-detected + same SCOPe superfamily + TM-align -cp gain; not independently literature-verified)'
df['note']=df.apply(lambda r: '['+tier(r)+'] '+r.note,axis=1)
df.loc[(df.pdb1=='1JWY')|(df.pdb2=='1JWY'),'note']+='; source SCOP id d1jwyb_ (chain B in SCOP) but current RCSB entry 1JWY has single chain A'
df['note']=df.note.str.replace('\t',' ').str.replace('\n',' ')
df['family']=df.family.str.replace('\t',' ')
df.to_pickle('final_df.pkl')
df[['pdb1','chain1','pdb2','chain2','cp_type','family','source_reference','note']].to_csv('../data/cp_pairs.tsv',sep='\t',index=False)
print(df.cp_type.value_counts(),len(df))
print(df.groupby('cp_type').ident.describe())
