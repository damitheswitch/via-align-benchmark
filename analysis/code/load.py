import polars as pl, numpy as np, sys
import os
S=os.environ["NAMES_WORK"]; R=S+"/raw2/results/"; P=os.environ["NAMES_PROJECT"].rstrip("/")+"/"
dom=pl.read_csv(P+"data/suiteB2/suiteB_domains.tsv",separator="\t",infer_schema=False).sort("domain_id")
ids=dom["domain_id"].to_list(); ix={d:i for i,d in enumerate(ids)}; n=len(ids)
K=pl.DataFrame({"k":ids,"i":np.arange(n,dtype=np.int32)})
def mat(df,q,t,v,agg="max"):
    f=lambda c: pl.col(c).str.replace(r"^.*/","").str.replace(r"\.pdb.*$","")
    d=df.select(f(q).alias("q"),f(t).alias("t"),pl.col(v).cast(pl.Float32,strict=False).alias("v"))
    bad=~d["q"].is_in(ids)
    if bad.any(): d=d.with_columns(pl.col("q").str.replace(r"_[A-Za-z0-9]+$",""),pl.col("t").str.replace(r"_[A-Za-z0-9]+$",""))
    d=d.join(K,left_on="q",right_on="k").join(K,left_on="t",right_on="k",suffix="2").drop_nulls("v")
    m=np.full((n,n),-np.inf,np.float32); np.maximum.at(m,(d["i"].to_numpy(),d["i2"].to_numpy()),d["v"].to_numpy()); return m
rd=lambda f,h=True,names=None: pl.read_csv(R+f,separator="\t",has_header=h,new_columns=names,infer_schema=False)
FS="q t evalue bits alntm prob alnlen qlen tlen".split(); D={}
which=sys.argv[1]
if which=="a":
    for k,f in (("fs","suiteB2/fs_exh.m8"),("it","suiteB2/fs_iter.m8")): D[k]=mat(rd(f,False,FS),"q","t","bits")
    D["fstm_q"]=mat(rd("suiteB2/fs_tm.m8",False,FS),"q","t","evalue")
    x=rd("suiteB2/reseek.tsv",False,"q t evalue aq qlo qhi ql tlo thi tl".split()); D["reseek"]=mat(x,"q","t","aq")
if which=="b":
    x=rd("suiteB2/us.tsv",False,"q t TM1 TM2 RMSD ID1 ID2 IDali L1 L2 Lali".split()); 
    x=x.with_columns(pl.min_horizontal(pl.col("TM1").cast(pl.Float32),pl.col("TM2").cast(pl.Float32)).cast(pl.String).alias("mn"),pl.max_horizontal(pl.col("TM1").cast(pl.Float32),pl.col("TM2").cast(pl.Float32)).cast(pl.String).alias("mx"))
    D["us"]=mat(x,"q","t","mn"); D["us_short"]=mat(x,"q","t","mx"); D["us_id"]=mat(x,"q","t","IDali"); D["us_lali"]=mat(x,"q","t","Lali")
    x=rd("suiteB2/dali/dali_results.tsv"); D["dali"]=mat(x,"file1","file2","z")
if which=="c":
    x=rd("suiteB2/via_exh.tsv"); D["al"]=mat(x,"query","target","z"); D["al_aligned"]=mat(x,"query","target","aligned")
    x=rd("suiteB2/via_allvsall.tsv"); 
    for k,c in (("se","score_plus_z"),("se_score","score"),("se_z","z")): D[k]=mat(x,"query","target",c)
    x=rd("suiteH/candidates.txt",False,"query target blocks fam own".split()).with_columns(pl.col("own").str.replace("stub:",""),pl.col("fam").str.replace("stub:",""))
    D["own"]=mat(x,"query","target","own"); D["fam"]=mat(x,"query","target","fam")
    D["single"]=mat(rd("suiteH/single.tsv"),"query","target","score_plus_z")
    m=["query","target","evalue","bits","alnlen"]; D["mm"]=mat(rd("suiteH/seq/mm.m8",False,m),"query","target","bits"); D["mmp"]=mat(rd("suiteH/seq/mmprof.m8",False,m),"query","target","bits")
np.savez(f"{S}/w/m_{which}.npz",**D); print(which,{k:int(np.isfinite(v).sum()) for k,v in D.items()})
