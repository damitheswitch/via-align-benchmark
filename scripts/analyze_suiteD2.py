"""Suite D2 analysis: run-context dependence of via-align search results.
Reference = batch_all. For each other context: row-level changes in score / z, hit-set changes,
top-10 overlap, threshold flips, and fold-level FPs above common cut-offs, split by query group.
Usage: python analyze_suiteD2.py D2DIR LABELS.tsv OUT.tsv
"""
import os, re, sys
import numpy as np, pandas as pd

D, LAB, OUT = sys.argv[1:4]
lab = pd.read_csv(LAB, sep="\t").set_index("sid")
Q = [l.strip() for l in open(f"{D}/queries.txt")]
grp = {s: ("TIM c.1" if lab.fold[s] == "c.1" else "Rossmann c.2" if lab.fold[s] == "c.2" else "other") for s in Q}


def norm(s):
    s = re.sub(r"\.ent$", "", str(s))
    return s if s in lab.index else re.sub(r"_[A-Za-z0-9]+$", "", s)


def load(name):
    d = pd.read_csv(f"{D}/{name}.tsv", sep="\t", usecols=["query", "target", "score", "z", "score_plus_z"])
    d["q"] = d["query"].map(norm); d["t"] = d["target"].map(norm)
    d = d[(d.q != d.t) & d.q.isin(Q) & d.t.isin(lab.index)]
    for c in ["score", "z", "score_plus_z"]:
        d[c] = pd.to_numeric(d[c], errors="coerce")
    d = d.sort_values("score_plus_z", ascending=False).drop_duplicates(["q", "t"])
    d["fp"] = [lab.fold[a] != lab.fold[b] for a, b in zip(d.q, d.t)]
    return d.set_index(["q", "t"])


ref = load("batch_all")
rows = []
ctxs = [c for c in ["single"] + [f"batch_rand{k}" for k in range(1, 21)] + ["adj_off", "block5k", "nocopy", "batch_all_rep1", "batch_all_rep2"]
        if os.path.exists(f"{D}/{c}.tsv")]
for name in ["batch_all"] + ctxs:
    d = load(name)
    for g in ["all", "TIM c.1", "Rossmann c.2", "other"]:
        ran = set(Q[::5]) if name == "single" else set(Q)
        qs = [s for s in Q if s in ran and (g == "all" or grp[s] == g)]
        a = ref[ref.index.get_level_values(0).isin(qs)]
        b = d[d.index.get_level_values(0).isin(qs)]
        j = a.join(b, how="inner", lsuffix="_r", rsuffix="_c")
        dz = (j.z_c - j.z_r).abs(); ds = (j.score_c - j.score_r).abs()
        A4 = set(a.index[a.score_plus_z >= 20]); B4 = set(b.index[b.score_plus_z >= 20])
        top = []
        for q in qs:
            ta = list(a.loc[q].sort_values("score_plus_z", ascending=False).index[:10]) if q in a.index.get_level_values(0) else []
            tb = list(b.loc[q].sort_values("score_plus_z", ascending=False).index[:10]) if q in b.index.get_level_values(0) else []
            if ta or tb:
                top.append(len(set(ta) & set(tb)) / max(len(set(ta) | set(tb)), 1))
        rows.append(dict(context=name, group=g, n_rows=len(b), shared_rows=len(j),
                         frac_dz_gt_0p1=round(float((dz > 0.1).mean()), 4), frac_dz_gt_1=round(float((dz > 1).mean()), 4),
                         max_dz=round(float(dz.max()), 2), frac_dscore_gt_0p01=round(float((ds > 0.01).mean()), 4),
                         frac_dscore_gt_1=round(float((ds > 1).mean()), 4),
                         rows_only_ref=len(a) - len(j), rows_only_ctx=len(b) - len(j),
                         jacc_sz20=round(len(A4 & B4) / max(len(A4 | B4), 1), 4),
                         top10_jaccard_mean=round(float(np.mean(top)), 4),
                         fp_sz20=int((b.fp & (b.score_plus_z >= 20)).sum()), fp_sz20_ref=int((a.fp & (a.score_plus_z >= 20)).sum()), fp_z8=int((b.fp & (b.z >= 8)).sum()),
                         tp_sz20=int((~b.fp & (b.score_plus_z >= 20)).sum())))
r = pd.DataFrame(rows)
r.to_csv(OUT, sep="\t", index=False)
pd.set_option("display.width", 250); pd.set_option("display.max_columns", 30)
print(r[r.group == "all"].to_string(index=False))
print(r[r.group != "all"][["context", "group", "frac_dz_gt_1", "top10_jaccard_mean", "fp_sz20", "tp_sz20"]].to_string(index=False))
