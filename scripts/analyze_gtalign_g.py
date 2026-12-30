"""Suite G with GTalign added, both directions; same scoring, bootstrap and scopes as analyze_suiteG_bidir.py / analyze_suiteG_f1.py. The other tools' rows are reused unchanged.
'reported by all' keeps the published set of pairs that the first five tools all report, so their numbers do not move; GTalign (main) reports every pair.
Usage: python -I analyze_gtalign_g.py WORK_DIR PROJECT_DIR"""
import sys, numpy as np, pandas as pd
W, PD = sys.argv[1:3]; src = open(f"{PD}/scripts/analyze_suiteG.py").read(); sys.argv = ["x", f"{W}/suiteG", f"{W}/results/suiteG", "/tmp"]
exec(src[:src.index("TOOLS = {")])
OUT = f"{PD}/results/suiteG"; G = f"{W}/results/gtalign"; old = pd.read_csv(f"{OUT}/g_pairs_bidir.tsv", sep="\t"); L = pr.set_index("name"); rows = []
for s, lab in (("main", "GTalign"), ("def", "GTalign default")):
    f, r = us(f"{G}/g_{s}_fwd.tsv").set_index("query"), us(f"{G}/g_{s}_rev.tsv").set_index("query")
    raw = pd.read_csv(f"{G}/g_{s}_fwd.tsv", sep="\t").set_index("query"); bad = [n for n in raw.index if (raw.qlen[n], raw.tlen[n]) != (L.len1[n], L.len2[n])]; print(lab, "length mismatches:", len(bad), bad[:5])
    r = r.assign(b=[canon([(y, x, n) for x, y, n in z]) for z in r.b])
    for n in pr.name:
        c = [(x.s[n], -k, x.b[n], d) for k, (d, x) in enumerate((("forward", f), ("swapped", r))) if n in x.index]
        b = max(c, key=lambda z: z[:2]) if c else None
        rows.append(dict(tool=lab, name=n, direction=b[3] if b else "none", score=b[0] if b else -np.inf, **score(rp(b[2]) if b else None, REF[n])))
g = pd.DataFrame(rows).merge(pr[["set", "name"]], on="name"); g["f1"] = (2 * g.recall * g.precision / (g.recall + g.precision)).fillna(0)
S = pd.concat([old, g], ignore_index=True); g.to_csv(f"{OUT}/g_pairs_gtalign.tsv", sep="\t", index=False, float_format="%.5f")
com = old.groupby("name").rep.min(); com = set(com[com == 1].index); out = []; rng = np.random.default_rng(0)
for st in ("both", "malidup", "malisam"):
    for sc in ("all", "reported by all"):
        x = S if st == "both" else S[S.set == st]; x = x if sc == "all" else x[x.name.isin(com)]
        w = {m: x.pivot(index="name", columns="tool", values=m) for m in ("recall", "precision", "f1", "rep")}; n = len(w["f1"]); ix = rng.integers(0, n, (2000, n))
        for t in w["f1"]:
            r = dict(set=st, scope=sc, n=n, tool=t, reported=int(w["rep"][t].sum()), **{m: w[m][t].mean() for m in ("recall", "precision", "f1")})
            z = (w["f1"]["GTalign"] - w["f1"][t]).values; r["gt_minus"], (r["lo"], r["hi"]) = z.mean(), np.percentile(z[ix].mean(1), [2.5, 97.5]); out.append(r)
o = pd.DataFrame(out); o.to_csv(f"{OUT}/g_gtalign.tsv", sep="\t", index=False, float_format="%.4f"); pd.set_option("display.width", 200); print(o.round(3).to_string(index=False))