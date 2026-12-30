import numpy as np,pandas as pd
ids=[l[1:].strip() for l in open("/content/in/b2.fasta") if l[0]==">"]; n=len(ids); K={d:i for i,d in enumerate(ids)}
d=pd.read_csv("/content/out/tmvec.csv"); assert len(d)==n*(n-1)//2; i=d.seq1_id.map(K).to_numpy(); j=d.seq2_id.map(K).to_numpy(); assert np.isfinite(d.tm_score).all()
M=np.full((n,n),np.nan,np.float32); M[i,j]=d.tm_score; M[j,i]=d.tm_score; np.fill_diagonal(M,1); assert np.isfinite(M).all(); np.save("/content/out/TM-Vec.npy",M[:800]); print("TMDONE",M.shape)
