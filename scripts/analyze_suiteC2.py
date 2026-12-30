"""Suite C2 analysis: matched pairs vs the loop-free version (k = 0). Usage: python -I analyze_suiteC2.py PAIRS.tsv RAW_DIR OUT_DIR"""
import os, sys
import numpy as np, pandas as pd
P, R, OUT = sys.argv[1:4]; os.makedirs(OUT, exist_ok=True); pd.set_option("display.width", 230); pd.set_option("display.max_columns", 40)
p = pd.read_csv(P, sep="\t", dtype={"k": str}); key = ["query", "target"]; nm = lambda s: s.str.replace(r"\.(ent|pdb).*$", "", regex=True); n0 = len(p)
for a in ("default", "filteroff", "solved"):
    d = pd.read_csv(f"{R}/via_{a}.tsv", sep="\t"); p = p.merge(d[key + ["z", "aligned", "query_length"]].rename(columns=dict(z=f"via_{a}", aligned=f"aln_{a}", query_length=f"qlen_{a}")), how="left", on=key)
f = pd.read_csv(f"{R}/fs.m8", sep="\t", names="query target e bits aln ql tl qs ts cigar".split()); f["query"] = nm(f["query"]); f["target"] = nm(f.target)
p = p.merge(f.groupby(key).bits.max().reset_index().rename(columns=dict(bits="fs")), how="left", on=key)
u = pd.read_csv(f"{R}/us.tsv", sep="\t"); u["us_longer"] = u[["tm1", "tm2"]].min(axis=1); p = p.merge(u[key + ["us_longer", "tm2"]].rename(columns=dict(tm2="us_target")), how="left", on=key)
d = pd.read_csv(f"{R}/dali/dali_results.tsv", sep="\t"); d["query"] = nm(d.file1); d["target"] = nm(d.file2)
# better of the two directions: DaliLite often misses a pair when the tailed protein is the query but finds it when swapped (run_dali_swapped.sh)
e = pd.read_csv(f"{R}/dali_rev/dali_results.tsv", sep="\t"); e["query"] = nm(e.file2); e["target"] = nm(e.file1); d = pd.concat([d, e]).sort_values("z", ascending=False).drop_duplicates(key); p = p.merge(d[key + ["z", "lali"]].rename(columns=dict(z="dali", lali="aln_dali")), how="left", on=key); assert len(p) == n0
print("missing per tool", p[["via_default", "fs", "us_longer", "dali"]].isna().sum().to_dict())
p.to_csv(f"{OUT}/suiteC2_merged.tsv", sep="\t", index=False); kn = lambda k, L: L if k == "full" else int(k); p["loop"] = [kn(k, L) for k, L in zip(p.k, p.loop_len)]
CUT = {"via_default": 3.69, "via_filteroff": 3.69, "via_solved": 3.69, "dali": 4.6, "fs": 17, "us_longer": .3590, "us_target": .5}; FLOOR = {"dali": 2.0}; rows = []; ux = ["family", "acc", "target"]; rng = np.random.default_rng(0)
for same in (1, 0):
    b = p[(p.k == "0") & (p.same_family == same)].set_index(ux)
    for k in ("25", "50", "100", "200", "full"):
        g = p[(p.k == k) & (p.same_family == same)].set_index(ux); b1 = b.loc[g.index]
        if not len(g): continue
        for t, c in CUT.items():
            x0, x1 = b1[t].fillna(FLOOR.get(t, 0)), g[t].fillna(FLOOR.get(t, 0)); dl = x1 - x0; fam = dl.groupby(level="family"); G = [v.values for _, v in fam]
            bs = [np.median(np.concatenate([G[i] for i in rng.integers(len(G), size=len(G))])) for _ in range(1000)]
            rows.append(dict(same_family=same, k=k, tool=t, pairs=len(g), queries=g.reset_index()[["family", "acc"]].drop_duplicates().shape[0], families=len(G), median_loop=g.loop.median(), med0=x0.median(), med=x1.median(), med_diff=dl.median(), lo=np.percentile(bs, 2.5), hi=np.percentile(bs, 97.5), recall0=(x0 > c).mean(), recall=(x1 > c).mean(), lost=int(((x0 > c) & ~(x1 > c)).sum()), gained=int((~(x0 > c) & (x1 > c)).sum())))
r = pd.DataFrame(rows); r.to_csv(f"{OUT}/suiteC2_matched.tsv", sep="\t", index=False, float_format="%.4f"); print(r.round(3).to_string(index=False))
print(p[p.same_family == 1].groupby("k")[["qlen_default", "aln_default", "aln_filteroff", "aln_dali"]].median().to_string())
