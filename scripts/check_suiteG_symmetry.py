import pandas as pd,numpy as np
a=pd.read_csv("results/suiteG/g_pairs_bidir.tsv",sep="\t")
import subprocess
for t,f1,f2 in (("via-align","via.tsv","via.tsv"),("US-align","us.tsv","us.tsv")):
    x=pd.read_csv(f"{__import__('os').path.expanduser('~')}/vabench/results/suiteG/{f1}",sep="\t");y=pd.read_csv(f"{__import__('os').path.expanduser('~')}/vabench/results/suiteG_swap/{f2}",sep="\t")
    c="z" if t=="via-align" else "tm1"; m=x.merge(y,on=["query","target"],suffixes=("_f","_s"))
    if t=="US-align":
        d=(m[["tm1_f","tm2_f"]].min(axis=1)-m[["tm1_s","tm2_s"]].min(axis=1)).abs()
    else: d=(pd.to_numeric(m[c+"_f"],errors="coerce")-pd.to_numeric(m[c+"_s"],errors="coerce")).abs()
    print(t,"pairs",len(m),"score differs",(d>1e-9).sum(),"max",round(float(d.max()),4),"| alignment blocks differ",(m.blocks_f.astype(str)!=m.blocks_s.astype(str)).sum() if "blocks_f" in m else "n/a")
print(a.groupby("tool").direction.value_counts().unstack(fill_value=0))
