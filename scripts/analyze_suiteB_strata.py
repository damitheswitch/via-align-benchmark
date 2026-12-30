"""Extra analyses of existing outputs: (1) hard recall by H-group size, (2) overlap between tools and strata, (3) null tails across datasets.
Usage: python -I analyze_suiteB_strata.py DOMAINS.tsv SUITEB_DIR SUITEASUB_DIR SUITEE_DIR LABELS.tsv SUITEE_DOMAINS.tsv OUT_DIR
"""
import sys, os, re, io, contextlib
import numpy as np, pandas as pd
A = sys.argv[:]; OUT = A[7]; os.makedirs(OUT, exist_ok=True); pd.set_option("display.width", 220); pd.set_option("display.max_columns", 40)
src = open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "analyze_suiteB2.py")).read()
src = src[:src.index("rows, HITS = [], {}")]; sys.argv = ["x", A[1], A[2], OUT]; exec(src)  # same loaders, pairs and hit rule as the main analysis
T = {"via search": "via search (score+z)", "via aligner": "via aligner (Z)", "Foldseek": "Foldseek (bits)", "Foldseek iter": "Foldseek iterative (bits)", "US-align": "US-align (TM, longer)", "DaliLite": "DaliLite (Z)"}
al = P.index == P.index; hit = pd.DataFrame({k: evaluate(v, al, .005)[1] for k, v in T.items()}); D = P.join(hit)
size = dom.h_id.astype(str).value_counts(); hard = D[D.cls == "hard"].copy(); hard["n"] = hard.hgrp.map(size)
hard["size"] = pd.cut(hard.n, [1, 3, 10, 30, 999], labels=["2-3", "4-10", "11-30", ">30"])
rng = np.random.default_rng(0)
def ci(x, a, b):
    g = [v for _, v in (x[a].astype(float) - x[b].astype(float)).groupby(x.hgrp)]
    if len(g) < 5: return "(<5 groups)"
    s = np.array([v.sum() for v in g]); c = np.array([len(v) for v in g]); w = rng.multinomial(len(g), np.ones(len(g)) / len(g), 2000); q = (w @ s) / np.maximum(w @ c, 1)
    return "[%.1f, %.1f]" % tuple(100 * np.percentile(q, [2.5, 97.5]))
def table(by):
    r = []
    for k, x in hard.groupby(by, observed=True):
        r.append({by: k, "pairs": len(x), "H-groups": x.hgrp.nunique(), **{t: round(x[t].mean(), 3) for t in T}, "search-aligner": ci(x, "via search", "via aligner"), "search-FS": ci(x, "via search", "Foldseek"), "aligner-FS": ci(x, "via aligner", "Foldseek")})
    r = pd.DataFrame(r); r.to_csv(f"{OUT}/strata_{by}.tsv", sep="\t", index=False); print(f"\n== hard recall at 0.5% FPR by {by}"); print(r.to_string(index=False))
table("size")
g = hard.groupby(["hgrp", "n"])[list(T)].mean().reset_index(); g["gain"] = g["via search"] - g["via aligner"]
from scipy.stats import spearmanr
print("per-group gain vs size, Spearman", spearmanr(g.n, g.gain), "groups", len(g)); print(g.groupby(pd.cut(g.n, [1, 3, 10, 30, 999]), observed=True)[["via search", "via aligner", "Foldseek", "gain"]].agg("mean").round(3).to_string())
u2 = u.groupby(["a", "b"])[["IDali"]].max(); hard = hard.join(u2); hard["identity"] = pd.cut(hard.IDali, [-1, .05, .10, .15, 1], labels=["<5%", "5-10%", "10-15%", ">15%"])
i1, i2 = hard.index.get_level_values(0), hard.index.get_level_values(1); ml = np.minimum(i1.map(L), i2.map(L)); hard["minlen"] = pd.cut(ml, [0, 80, 120, 200, 999], labels=["<=80", "81-120", "121-200", ">200"]).astype(str)
em = dom.method.str.contains("ELECTRON MIC"); ne = em.reindex(i1).values.astype(int) + em.reindex(i2).values.astype(int); hard["cryoEM"] = [f"{k} of 2" for k in ne]
for b in ("identity", "minlen", "cryoEM"): table(b)
print("\n== overlap, hard pairs (and negatives)"); rows = []
neg = D[D.cls == "neg"]
for a, b in itertools.combinations(T, 2):
    h, n = hard, neg
    rows.append(dict(a=a, b=b, both=(h[a] & h[b]).mean(), only_a=(h[a] & ~h[b]).mean(), only_b=(h[b] & ~h[a]).mean(), union=(h[a] | h[b]).mean(), union_fpr=(n[a] | n[b]).mean()))
r = pd.DataFrame(rows); thr = {}
for k, v in T.items():  # best single tool at the union's FPR, for a fair comparison
    thr[k] = v
r["best_single_same_fpr"] = [max(evaluate(T[a], al, f)[0]["recall_hard"], evaluate(T[b], al, f)[0]["recall_hard"]) for a, b, f in zip(r.a, r.b, r.union_fpr)]
r.to_csv(f"{OUT}/overlap.tsv", sep="\t", index=False); print(r.round(3).to_string(index=False))
# ---- null tails, exhaustive pairwise scores only (never search lists)
lab = pd.read_csv(A[5], sep="\t").set_index("sid"); ed = pd.read_csv(A[6], sep="\t").set_index("sid"); N = {}
for t, f, q, c in (("via-align", f"{A[3]}/via_exh.tsv", ("query", "target"), "z"), ("DaliLite", f"{A[3]}/dali/dali_results.tsv", ("file1", "file2"), "z")):
    d = pd.read_csv(f, sep="\t", low_memory=False); a = d[q[0]].str.replace(".ent", "", regex=False); b = d[q[1]].str.replace(".ent", "", regex=False)
    a, b = a.map(lab.fold), b.map(lab.fold); ok = a.notna() & b.notna() & (a != b); N[(t, "SCOPe40, 30 queries")] = pd.to_numeric(d[c], errors="coerce")[ok].fillna(-9)
    k = T["via aligner" if t == "via-align" else "DaliLite"]; N[(t, "ECOD 2026 (max of 2 directions)")] = P[P.cls == "neg"].join(S[k]).s.fillna(-9)
d = pd.read_csv(f"{A[4]}/e3_via.tsv", sep="\t"); d["k"] = d["query"].str[-3:]; ok = d["query"].str[:-4].map(ed.fold) != d.target.map(ed.fold); al_ = d.target.map(ed["class"]) == "a"
for k in ("fwd", "rev"): N[("via-align", f"helix vs helix, {k}")] = d[ok & al_ & (d.k == k)].z.astype(float)
r = pd.DataFrame([dict(tool=t, null=n, pairs=len(v), z_at_1pct=v.quantile(.99), z_at_0p5pct=v.quantile(.995), **{f"Z>={x}": 1000 * (v >= x).mean() for x in (2, 4, 6, 8)}) for (t, n), v in N.items()])
r.to_csv(f"{OUT}/null_tails.tsv", sep="\t", index=False, float_format="%.4f"); print("\n== unrelated pairs passing each Z, per 1,000"); print(r.round(2).to_string(index=False))
