"""Weakest-third analysis of Suite C3 with the corrected Foldseek rows and with every cut-off read from c3_tails.tsv (1% FPR). The first version typed the cut-offs in and used 2.6 for DaliLite, which is the cut-off of one direction, for a score that takes the better of two (2.8).
Usage: python -I borderline_fixed.py C3_TABLES_DIR OUT.tsv"""
import sys, numpy as np, pandas as pd
D, OUT = sys.argv[1:3]; m = pd.read_csv(f"{D}/c3_pairs.tsv", sep="\t"); c = pd.read_csv(f"{D}/c3_tails.tsv", sep="\t"); c = c[(c.fpr == .01) & (c["tail"] == 0)].set_index("tool"); key = ["acc", "family", "target"]
T = ["via aligner (Z)", "DaliLite (Z)", "Foldseek (bits)", "US-align (TM, target)"]; neg = m[(m.hard == 0) & (m["tail"] == 0)]; C = {}
for k in T:
    v = np.sort(neg[k].fillna(-np.inf).values)[::-1]; C[k] = max(v[int(.01 * len(v))], -1e9); assert abs(C[k] - c.cutoff[k]) < 1e-4, (k, C[k], c.cutoff[k])
p = m[m.hard == 1]; b = p[p["tail"] == 0].set_index(key); rng = np.random.default_rng(0); out = []
def ci(d, f): g = pd.DataFrame(dict(f=f, d=d)).groupby("f").d.agg(["sum", "count"]).values; w = rng.multinomial(len(g), np.ones(len(g)) / len(g), 4000); q = (w @ g[:, 0]) / (w @ g[:, 1]); return np.percentile(q, [2.5, 97.5])
ranks = pd.concat([b[k].fillna(-99).rank(pct=True) for k in T], axis=1).mean(axis=1)
subs = {"weakest third by mean rank over the 4 tools": ranks <= ranks.quantile(1 / 3), "US-align TM(target) < 0.5 at t=0": b["US-align (TM, target)"] < .5, "via Z < 5 at t=0": b["via aligner (Z)"] < 5}
for n, s in subs.items():
    idx = b.index[s.values]
    for t in (50, 100, 200):
        g = p[p["tail"] == t].set_index(key); i = idx.intersection(g.index)
        for k in T: h0, h = (b.loc[i, k] > C[k]).astype(int), (g.loc[i, k] > C[k]).astype(int); d = (h - h0).values; lo, hi = ci(d, i.get_level_values(1)); out.append(dict(subset=n, tail=t, pairs=len(i), families=i.get_level_values(1).nunique(), tool=k, cutoff=C[k], recall_t0=h0.mean(), recall=h.mean(), change=d.mean(), ci=f"[{lo:.3f} {hi:.3f}]", lost=(d < 0).sum(), gained=(d > 0).sum()))
o = pd.DataFrame(out); o.to_csv(OUT, sep="\t", index=False, float_format="%.4f"); print(o[o.subset.str.startswith("weak")].drop(columns="subset").to_string(index=False))
