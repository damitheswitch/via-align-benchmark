"""Suite C follow-up (after review): like-for-like detection, mechanism columns, pLDDT-filter arm differences.
A query unit is (query accession, Pfam family): O94851 enters under two families.
Usage: python analyze_suiteC_matched.py PROJECT_DIR
"""
import sys
import numpy as np, pandas as pd

P = sys.argv[1]; R = f"{P}/results/suiteC"
m = pd.read_csv(f"{R}/suiteC_merged.tsv", sep="\t")
pos = m[m.same_family == 1].copy()
key = ["query", "family", "target"]
calls = {"via Z>=4": lambda d: d.z_default >= 4, "via Z>=3.69": lambda d: d.z_default >= 3.69,
         "DaliLite Z>=4": lambda d: d.z_dali >= 4, "DaliLite Z>=4.6": lambda d: d.z_dali >= 4.6,
         "US TM(target)>=0.5": lambda d: d.tm2 >= 0.5, "Foldseek E<=1e-3": lambda d: d.fs_score >= 3}
rows = []
base = pos[pos["tail"] == 0].set_index(key)
for t in sorted(pos["tail"].unique()):
    if t == 0: continue
    g = pos[pos["tail"] == t].set_index(key)
    b = base.loc[base.index.intersection(g.index)]; g = g.loc[b.index]
    r = dict(tail=t, n_pairs=len(g), n_queries=g.reset_index()[["query", "family"]].drop_duplicates().shape[0],
             n_families=g.reset_index().family.nunique())
    for nm, f in calls.items():
        r[f"{nm} t0"] = f(b).mean(); r[f"{nm} t"] = f(g).mean()
    rows.append(r)
mt = pd.DataFrame(rows); mt.to_csv(f"{R}/suiteC_detection_matched.tsv", sep="\t", index=False, float_format="%.3f")

mech = pos.groupby("tail").agg(n=("z_default", "size"), qlen=("qlen_default", "median"), aln=("aln_default", "median"),
                               tlen=("tlen_default", "median"), z=("z_default", "median"), z_dali=("z_dali", "median"))
mech.to_csv(f"{R}/suiteC_lengths.tsv", sep="\t", float_format="%.2f")

d = (m.z_default - m.z_solved).abs(); da = (m.aln_default - m.aln_solved).abs()
arm = dict(pairs=len(m), default_ne_solved=int((d > 0).sum()), max_abs_dz=float(d.max()), max_abs_daln=float(da.max()),
           filteroff_ne_solved=int(((m.z_filter_off - m.z_solved).abs() > 0).sum()),
           median_dz_t100_default=float(pos[pos["tail"] == 100].z_default.median() - 0),
           n_query_units=int(m[["query", "family"]].drop_duplicates().shape[0]), n_accessions=int(m["query"].nunique()),
           n_families=int(m.family.nunique()))
pd.Series(arm).to_csv(f"{R}/suiteC_arms.tsv", sep="\t", header=False)
pd.set_option("display.width", 250)
print(mt.round(3).to_string(index=False)); print(mech.round(1)); print(arm)
