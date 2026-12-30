"""Step 2: ECOD v296 domains whose PDB entry was released after cutoff; single-chain, single-segment."""
import pandas as pd, sys
ecod, post, out = sys.argv[1:4]
df = pd.read_csv(ecod, sep="\t", comment="#", dtype=str, keep_default_na=False)
print("ECOD rows", len(df), list(df.columns)[:8])
post = pd.read_csv(post, sep="\t", dtype=str, keep_default_na=False)
n0 = len(df)
df = df[df.pdb.isin(set(post.pdb))].copy()
print("rows in post-cutoff PDB entries:", len(df), "entries:", df.pdb.nunique())
df = df.merge(post, on="pdb")
df["range_count"] = df.range_count.astype(int)
print("range_count dist", df.range_count.value_counts().to_dict())
# single chain + single segment (simple cutting)
df = df[(df.range_count == 1) & (~df.chain.str.contains("-"))]
print("single-segment single-chain:", len(df))
df = df[df.f_id.str.count(r"\.") == 3]
print("with 4-part f_id:", len(df))
df.to_csv(out, sep="\t", index=False)
print(df.manual_rep.value_counts().to_dict())
