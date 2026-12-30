"""Suite B sanity checks: effective FPR of via search, H-group concentration, leave-largest-H-out.
Usage: python check_suiteB.py DOMAINS.tsv RESULTS_DIR
"""
import itertools, os, re, sys
import numpy as np, pandas as pd

dom = pd.read_csv(sys.argv[1], sep="\t").set_index("domain_id"); R = sys.argv[2]
X, H, F = (dom[c].astype(str).to_dict() for c in ("x_id", "h_id", "f_id"))
nm = lambda s: re.sub(r"(_[A-Za-z0-9]+)?$", "", re.sub(r"\.pdb$", "", os.path.basename(str(s)))) if str(s) not in X else str(s)
cls = {}
for a, b in itertools.combinations(sorted(dom.index), 2):
    c = "easy" if F[a] == F[b] else "hard" if H[a] == H[b] else "neg" if X[a] != X[b] else None
    if c: cls[(a, b)] = c
hard_h = pd.Series([H[a] for (a, b), c in cls.items() if c == "hard"]).value_counts()
print("hard pairs per H-group (top 8):"); print(hard_h.head(8).to_string())
print("H-group names:", {h: dom[dom.h_id.astype(str) == h].h_name.iloc[0] for h in hard_h.index[:5]})

d = pd.read_csv(f"{R}/via_allvsall.tsv", sep="\t", usecols=["query", "target", "score", "z", "score_plus_z"], low_memory=False)
d["q"] = d["query"].map(lambda s: s if s in X else nm(s)); d["t"] = d["target"].map(lambda s: s if s in X else nm(s))
d = d[d.q != d.t]
d["k"] = [tuple(sorted(p)) for p in zip(d.q, d.t)]
d["c"] = d.k.map(cls)
d["sz"] = pd.to_numeric(d.score_plus_z, errors="coerce")
rep = d.groupby("k").agg(c=("c", "first"), sz=("sz", "max"))
n = pd.Series(cls).value_counts()
print("\nvia search: pairs reported by class / total:", (rep.c.value_counts() / n).round(4).to_dict())
for thr in [0, 4, 8, 12, 20]:
    r = rep[rep.sz >= thr]
    print(f"score+z>={thr}: FPR={len(r[r.c=='neg'])/n['neg']:.4f} hard={len(r[r.c=='hard'])/n['hard']:.3f} easy={len(r[r.c=='easy'])/n['easy']:.3f}")
big = hard_h.index[0]
keep_hard = [k for k, c in cls.items() if c == "hard" and H[k[0]] != big]
r = rep.reindex(keep_hard)
print(f"\nleave out H-group {big}: via search hard recall (reported, sz>=0) = {(r.sz >= 0).mean():.3f} over {len(keep_hard)} pairs")
