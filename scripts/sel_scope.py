import pandas as pd
des={}
for l in open('../data/raw_sources/scopedes.txt'):
    f=l.rstrip('\n').split('\t')
    if len(f)>=5 and f[1]=='px': des[f[3]]=(f[2],f[4])
s=pd.read_csv('../data/raw_sources/cpscope.tsv',sep='\t')
s['q_sc']=s['query'].map(lambda k:des.get(k,('',''))[0]); s['t_sc']=s['target'].map(lambda k:des.get(k,('',''))[0])
s['q_rg']=s['query'].map(lambda k:des.get(k,('',''))[1]); s['t_rg']=s['target'].map(lambda k:des.get(k,('',''))[1])
print(len(s),(s.q_sc=='').sum())
s['sfq']=s.q_sc.str.rsplit('.',n=1).str[0]; s['sft']=s.t_sc.str.rsplit('.',n=1).str[0]
print((s.sfq==s.sft).sum(), s[s.sfq==s.sft].sfq.nunique())
s['sfkey']=s.apply(lambda r:'|'.join(sorted([r.sfq,r.sft])),axis=1)
print(s.sfkey.nunique())
s.to_pickle('scope_cp.pkl')
print(s.sort_values('tm_score_cp',ascending=False).head(3).T)
