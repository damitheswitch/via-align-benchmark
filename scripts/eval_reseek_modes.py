"""Suite B hard recall at 0.5% FPR for Reseek modes. Usage: eval_reseek_modes.py DOMAINS.tsv RESULTS_DIR OUT.tsv"""
import sys, itertools, numpy as np, pandas as pd
d = pd.read_csv(sys.argv[1], sep="\t").set_index("domain_id"); ids = sorted(d.index)
F, H, X = (d[c].astype(str).to_dict() for c in ("f_id", "h_id", "x_id"))
P = {}
for a, b in itertools.combinations(ids, 2):
    c = "easy" if F[a] == F[b] else "hard" if H[a] == H[b] else "neg" if X[a] != X[b] else None
    if c: P[(a, b)] = c
P = pd.Series(P); rows = []
for mode in ("reseek_sens", "reseek_vs"):
    r = pd.read_csv(f"{sys.argv[2]}/{mode}.tsv", sep="\t", header=None, names="q t e aq qlo qhi ql tlo thi tl".split())
    for c in "qt": r[c] = r[c].str.replace(r"_[A-Za-z0-9]+$", "", regex=True)
    r = r[r.q != r.t]; r["a"] = r[["q", "t"]].min(axis=1); r["b"] = r[["q", "t"]].max(axis=1)
    r["span"] = r.qhi - r.qlo + 1; r["mE"] = -np.log10(r.e.clip(lower=1e-300))
    for flt, sub in (("none", r), ("span>=30", r[r.span >= 30])):
        for sc in ("aq", "mE"):
            v = sub.groupby(["a", "b"])[sc].max().reindex(P.index).fillna(-np.inf)
            neg = np.sort(v[P == "neg"].values)[::-1]; thr = neg[int(0.005 * len(neg))]; hit = v > thr
            rows.append(dict(mode=mode, filter=flt, score=sc, thr=thr, eff_fpr=hit[P == "neg"].mean(),
                             hard=hit[P == "hard"].mean(), easy=hit[P == "easy"].mean(), malformed=int((r.span <= 0).sum())))
o = pd.DataFrame(rows); o.to_csv(sys.argv[3], sep="\t", index=False, float_format="%.4f"); print(o.round(4).to_string(index=False))
