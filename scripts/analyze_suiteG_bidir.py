"""Suite G, both directions for every tool (second review round). Each tool's own score picks the direction, never the reference alignment.
Reuses the parsers of analyze_suiteG.py. FIXED COPY: DaliLite forward = R/dali only, swapped = R/dali_rev only (the original passed dali2(), the already merged result, as both).
Usage: python -I analyze_suiteG_bidir_fixed.py SUITEG_DIR FWD_RAW_DIR SWAP_RAW_DIR ANALYZE_SUITEG_PY OUT_DIR
"""
import sys, numpy as np, pandas as pd
E_DIR, FWD, R2, SRC, OUT = sys.argv[1:6]; src = open(SRC).read(); sys.argv = ["x", E_DIR, FWD, OUT]
exec(src[:src.index("BL = {}")])  # defines parsers, REF, P, TOOLS (forward), pr
F = TOOLS; F["DaliLite"] = dali(f"{R}/dali", P)
B = {"via-align": via(f"{R2}/via.tsv"), "Foldseek 3Di+AA": fs(f"{R2}/fs_aa.m8", P), "Foldseek TM": fs(f"{R2}/fs_tm.m8", P), "US-align": us(f"{R2}/us.tsv"), "DaliLite": dali(f"{R}/dali_rev", P)}
rows = []
for t in F:
    a = F[t].set_index("name" if "name" in F[t] else "query"); b = B[t].set_index("name" if "name" in B[t] else "query")
    b = b.assign(b=[canon([(y, x, n) for x, y, n in z]) if z else None for z in b.b])  # swapped run: flip the blocks back
    for n in pr.name:
        pick, s = None, -np.inf
        for d, x in (("forward", a), ("swapped", b)):
            if n in x.index:
                r = x.loc[n]; v = r.s if pd.notna(r.s) else -np.inf
                if v > s or (v == s and pick is None): s, pick, bl, dd = v, r, r.b, d
        sc = score(rp(bl) if pick is not None and bl else None, REF[n]); rows.append(dict(tool=t, name=n, direction=dd if pick is not None else "none", score=s, **sc))
S2 = pd.DataFrame(rows).merge(pr[["set", "name"]], on="name"); S2["f1"] = (2 * S2.recall * S2.precision / (S2.recall + S2.precision)).fillna(0)
S2.to_csv(f"{OUT}/g_pairs_bidir.tsv", sep="\t", index=False, float_format="%.5f"); rng = np.random.default_rng(0); out = []
com = S2.groupby("name").rep.transform("min") == 1
for sc, x in (("all", S2), ("reported by all", S2[com])):
    w = {m: x.pivot(index="name", columns="tool", values=m) for m in ("recall", "precision", "f1")}; ix = rng.integers(0, len(w["f1"]), (2000, len(w["f1"])))
    for t in F:
        r = dict(scope=sc, n=len(w["f1"]), tool=t, coverage=x[x.tool == t].rep.mean(), **{m: w[m][t].mean() for m in w}, swapped_used=(x[x.tool == t].direction == "swapped").mean())
        for m in ("recall", "f1"): z = (w[m]["via-align"] - w[m][t]).values; lo, hi = np.percentile(z[ix].mean(1), [2.5, 97.5]); r["via-" + m] = f"{z.mean():+.3f} [{lo:.3f},{hi:.3f}]"
        out.append(r)
# information only: accuracy of each direction on its own, since via-align and US-align score both directions alike and so cannot choose
rows = []
for t in F:
    k = "name" if "name" in F[t] else "query"; a = F[t].set_index(k); b = B[t].set_index("name" if "name" in B[t] else "query")
    b = b.assign(b=[canon([(y, x, n) for x, y, n in z]) if z else None for z in b.b])
    for d, x in (("forward", a), ("swapped", b)):
        s = pd.DataFrame([score(rp(x.loc[n].b) if n in x.index and x.loc[n].b else None, REF[n]) for n in pr.name])
        rows.append(dict(tool=t, direction=d, coverage=s.rep.mean(), recall=s.recall.mean(), f1=(2 * s.recall * s.precision / (s.recall + s.precision)).fillna(0).mean()))
e = pd.DataFrame(rows); e.to_csv(f"{OUT}/g_direction.tsv", sep="\t", index=False, float_format="%.4f"); print(e.round(3).to_string(index=False))
o = pd.DataFrame(out); o.to_csv(f"{OUT}/g_f1_bidir.tsv", sep="\t", index=False, float_format="%.4f"); pd.set_option("display.width", 230); print(o.round(3).to_string(index=False))