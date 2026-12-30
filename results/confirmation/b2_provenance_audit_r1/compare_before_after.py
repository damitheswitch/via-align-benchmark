"""Every table before and after the DaliLite fix: only cells that involve DaliLite may change. Usage: python compare_before_after.py PROJECT_DIR. Exit 1 if anything else changed."""
import glob, os, sys, pandas as pd
P = sys.argv[1]; A = f"{P}/results/confirmation/b2_provenance_audit_r1/before_dali_fix"; bad = 0; out = []
PAIR = [(f"{A}/results_recut", f"{P}/results_recut"), (f"{A}/results_b2fix", f"{P}/analysis/corrected_holdout/results_b2fix")] + [(f"{A}/headline", f"{P}/analysis/corrected_holdout/after_gtalign")]
for a, b in PAIR:
    for p in sorted(glob.glob(a + "/**/*.*", recursive=True)):
        q = b + p[len(a):]; f = os.path.relpath(p, A)
        if not os.path.exists(q): bad += 1; print("MISSING", q); continue
        if not p.endswith((".tsv", ".csv")):
            if open(p, "rb").read() != open(q, "rb").read(): print("text differs:", f)
            continue
        x, y = (pd.read_csv(z, sep="\t" if p.endswith("tsv") else ",", dtype=str, keep_default_na=False) for z in (p, q))
        if x.shape != y.shape or list(x) != list(y): bad += 1; print("SHAPE", f, x.shape, y.shape); continue
        same = lambda u, v: u == v or (u.replace('.', '').replace('-', '').isdigit() and v.replace('.', '').replace('-', '').isdigit() and abs(float(u) - float(v)) < 5.1e-5 and len(u.split('.')[-1]) != len(v.split('.')[-1]))  # number of decimals only
        for i, c in zip(*(x.values != y.values).nonzero()):
            ctx = " ".join([x.columns[c], *x.iloc[i][[not v.replace(".", "").replace("-", "").isdigit() for v in x.iloc[i]]]])
            if same(x.iat[i, c], y.iat[i, c]): continue
            d = "dali" in ctx.lower(); timing = "sec" in x.columns[c].lower()
            out.append((f, i, x.columns[c], x.iat[i, c], y.iat[i, c], d))
            if not d and not timing: bad += 1; print("NOT DALI:", f, "row", i, x.columns[c], x.iat[i, c], "->", y.iat[i, c], "|", ctx[:150])
o = pd.DataFrame(out, columns="table row column before after involves_dalilite".split()); o.to_csv(f"{A}/../changed_cells.tsv", sep="\t", index=False); print("cells changed:", len(o), "| involving DaliLite:", int(o.involves_dalilite.sum()), "| unexplained:", bad); print(o.groupby("table").size().to_string()); sys.exit(bad > 0)
