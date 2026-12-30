"""At 0.01% FPR: how many of each tool's top false positives touch the three domains whose sequence profile contradicts their ECOD group (step 6, found on the first version of the set), and recall without them.
Also the sizes of the largest H-groups. Usage: python -I low_fpr_conflicts.py WORK_DIR CACHE_DIR OUT_DIR"""
import os, sys; HERE = os.path.dirname(os.path.abspath(__file__)); W, C, O = sys.argv[1:4]; sys.argv = ["x", W, "b2fix", C, O, "1"]; import numpy as np, pandas as pd
src = open(HERE + "/b2_audit.py", encoding="utf8").read().split("F = lambda v:")[0]; exec(src)
ids = dom.domain_id; three = [d for d in ids if any(k.lower() in d.lower() for k in ("9if7ST2", "9fqrNo2", "9fqrNo3"))]; print("found", three, dom[ids.isin(three)][["domain_id", "h_id", "f_id"]].to_string()); bad = ids.isin(three).to_numpy()
h, f, x = (dom[c].to_numpy() for c in ("h_id", "f_id", "x_id")); hard = (h[I] == h[J]) & (f[I] != f[J]); neg = x[I] != x[J]; t3 = bad[I] | bad[J]; g = pd.factorize(h)[0][I]; rows = []
def rec(v, k, fp): vn = np.sort(v[neg & k])[::-1]; y = max(vn[int(fp * len(vn))], -1e9); z = v > y; hk = hard & k; r = pd.Series(z[hk]).groupby(g[hk]).mean().mean(); return z[hk].mean(), r
for t, fn in T.items():
    v = fn(); vn = np.sort(v[neg])[::-1]; m = int(1e-4 * len(vn)); top = np.flatnonzero(neg)[np.argpartition(-v[neg], m)[:m]]; a, b = {}, {}
    for fp in (1e-4, .001, .00434, .005): a[fp], b[fp] = rec(v, np.ones(len(v), bool), fp), rec(v, ~t3, fp)
    rows.append(dict(tool=t, top_false=m, touching_three=int(t3[top].sum()), **{f"{n}_{fp}_{w}": s[fp][i] for fp in a for i, n in enumerate(("pooled", "mean")) for w, s in (("all", a), ("without3", b))}))
d = pd.DataFrame(rows); d.to_csv(O + "/low_fpr_conflicts.tsv", sep="\t", index=False, float_format="%.5f"); pd.set_option("display.width", 250); print(d.iloc[:, :11].round(4).to_string())
s = pd.Series(h[I][hard]).value_counts(); q = pd.DataFrame(dict(hard_pairs=s, share=s / s.sum(), cumulative=s.cumsum() / s.sum())); q.index.name = "h_id"; q.to_csv(O + "/hgroup_sizes.tsv", sep="\t", float_format="%.5f"); print(q.head(6)); z = dom.f_id.str.endswith(".0").to_numpy(); ez = (f[I] == f[J]); u = z[I] | z[J]; print("hard with .0", (hard & u).sum(), hard.sum(), (hard & u).sum() / hard.sum(), "| easy sharing .0", (ez & u).sum(), ez.sum(), (ez & u).sum() / ez.sum(), "| .0 domains", z.sum())
