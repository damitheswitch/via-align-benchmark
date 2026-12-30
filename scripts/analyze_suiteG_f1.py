"""Suite G: F1 per tool with paired CIs. Run from the project folder after analyze_suiteG.py."""
import pandas as pd,numpy as np
key=["set","pair"]; out=[]
for n,f in(("better direction","results/suiteG/g_pairs.tsv"),):
    d=pd.read_csv(f,sep="\t"); d["f1"]=(2*d.recall*d.precision/(d.recall+d.precision)).fillna(0); c=d[d.groupby(key).rep.transform("min")==1]; r=np.random.default_rng(0)
    for sc,x in(("all",d),("reported by all",c)):
        g=x.groupby("tool")[["recall","precision","f1","rep"]].mean(); w={m:x.pivot_table(index=key,columns="tool",values=m) for m in("recall","f1")}
        ix=r.integers(0,len(w["f1"]),(2000,len(w["f1"])))
        for t in g.index:
            row=dict(dali=n,scope=sc,n=len(w["f1"]),tool=t,**g.loc[t].round(4))
            for m in w: z=(w[m]["via-align"]-w[m][t]).values; b=np.percentile(z[ix].mean(1),[2.5,97.5]); row["via-"+m]=f"{z.mean():+.3f} [{b[0]:.3f},{b[1]:.3f}]"
            out.append(row)
o=pd.DataFrame(out); pd.set_option("display.width",220); print(o.to_string(index=False)); o[o.dali=="better direction"].drop(columns="dali").to_csv("results/suiteG/g_f1.tsv",sep="\t",index=False)
