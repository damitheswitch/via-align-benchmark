"""Steps 3/5: length filter, remove >=30% id to pre-cutoff PDB (mmseqs2), cluster at 30%, one per cluster, labels."""
import pandas as pd, subprocess, sys, os, json
wd = sys.argv[1]; os.chdir(wd)
cand = pd.read_csv("cand1.tsv", sep="\t", dtype=str, keep_default_na=False)
ext = pd.read_csv("extracted.tsv", sep="\t", dtype=str, keep_default_na=False)
df = cand.merge(ext, on="ecod_domain_id"); df["length"] = df.length.astype(int)
stats = {"ecod_v296_F99_rows_total": 1504016, "ecod_rows_in_post_cutoff_entries": 10454, "single_chain_single_segment": len(cand), "coordinates_extracted": len(df)}
df = df[(df.length >= 40) & (df.length <= 600)].copy(); stats["length_40_600"] = len(df)
df = df[~df.seq.str.contains("XXXXXXXXXX")]; df["seq"] = df.seq
stats["after_polyX_drop"] = len(df)
with open("dom.fa", "w") as f:
    for r in df.itertuples(): f.write(f">{r.ecod_domain_id}\n{r.seq}\n")
def sh(c): print(c); subprocess.run(c, shell=True, check=True)
mm = "mmseqs"
sh(f"{mm} easy-search dom.fa precut.fa hits_pre.m8 tmp1 --min-seq-id 0.3 -c 0.5 --cov-mode 2 -e 1e-3 -s 7.5 --threads 8 -v 1 --format-output query,target,pident,qcov,tcov,evalue")
hits = pd.read_csv("hits_pre.m8", sep="\t", header=None, names=["q","t","pid","qcov","tcov","e"])
bad = set(hits.q); stats["removed_ge30pct_id_to_precutoff_PDB"] = len(bad & set(df.ecod_domain_id))
df = df[~df.ecod_domain_id.isin(bad)].copy(); stats["after_precutoff_identity_filter"] = len(df)
with open("dom2.fa", "w") as f:
    for r in df.itertuples(): f.write(f">{r.ecod_domain_id}\n{r.seq}\n")
sh(f"{mm} easy-cluster dom2.fa clu tmp2 --min-seq-id 0.3 -c 0.8 --cov-mode 0 --threads 8 -v 1")
cl = pd.read_csv("clu_cluster.tsv", sep="\t", header=None, names=["rep","mem"])
df = df.set_index("ecod_domain_id")
cl["manual"] = cl.mem.map(df.manual_rep).eq("True")
cl["date"] = cl.mem.map(df.release_date)
pick = cl.sort_values(["rep","manual","date","mem"], ascending=[True,False,True,True]).groupby("rep").head(1)
stats["clusters_30pct"] = cl.rep.nunique()
sel = df.loc[pick.mem].reset_index()
stats["after_30pct_cluster_one_per_cluster"] = len(sel)
sel.to_csv("selected_all.tsv", sep="\t", index=False)
g = sel.f_id.str.split(".", expand=True); sel["x"], sel["h"], sel["t"], sel["f"] = g[0], g[0]+"."+g[1], g[0]+"."+g[1]+"."+g[2], sel.f_id
print(json.dumps(stats, indent=1))
json.dump(stats, open("stats.json", "w"), indent=1)
print("n X:", sel.x.nunique(), "n H:", sel.h.nunique(), "n T:", sel.t.nunique(), "n F:", sel.f.nunique())
hs = sel.groupby("h").size(); print("H groups with >=2 domains:", (hs>=2).sum(), "domains in them:", hs[hs>=2].sum())
