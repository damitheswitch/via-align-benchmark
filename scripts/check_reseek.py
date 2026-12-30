"""Are Reseek's top-scoring Suite B negatives short alignments? Usage: check_reseek.py DOMAINS.tsv reseek.tsv"""
import sys, pandas as pd, numpy as np
dom = pd.read_csv(sys.argv[1], sep="\t").set_index("domain_id")
r = pd.read_csv(sys.argv[2], sep="\t", header=None, names="q t e aq qlo qhi ql tlo thi tl".split())
for c in "qt": r[c] = r[c].str.replace(r"_[A-Za-z0-9]+$", "", regex=True)
assert r.q.isin(dom.index).all() and r.t.isin(dom.index).all()
r = r[r.q < r.t].copy()
g = lambda c, k: r[c].map(dom[k].astype(str))
r["cls"] = np.select([g("q", "f_id") == g("t", "f_id"), g("q", "h_id") == g("t", "h_id"), g("q", "x_id") != g("t", "x_id")],
                     ["easy", "hard", "neg"], "drop")
r["span"] = (r.qhi - r.qlo + 1); r["cov"] = r.span / r[["ql", "tl"]].min(axis=1); r["minL"] = r[["ql", "tl"]].min(axis=1)
n = r[r.cls == "neg"].sort_values("aq", ascending=False); k = int(0.005 * len(n))
for name, d in (("top 0.5% negatives", n.head(k)), ("all negatives", n), ("hard", r[r.cls == "hard"])):
    print(name, len(d), "median span", d.span.median(), "median cov", round(d["cov"].median(), 2),
          "cov<0.5:", round((d["cov"] < 0.5).mean(), 2), "median min length", d.minL.median(), "median aq", round(d.aq.median(), 3))
