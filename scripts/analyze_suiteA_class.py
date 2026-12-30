"""Suite A follow-up: false positives by structural class (tests the authors' 'simple shapes look alike' note).
Rate = ordered pairs with different SCOP folds whose score passes a threshold / all ordered different-fold pairs,
within SCOP classes a (all-alpha), b (all-beta), c (alpha/beta) and d (alpha+beta). The via-align README reports, for AFDB models with
different folds, Z >= 6 in 8/1000 mainly-helical pairs, 6/1000 mainly-beta and 0.3/1000 mixed.
Usage: python analyze_suiteA_class.py LABELS SUITEA_RESULTS_DIR OUT_TSV
"""
import sys
import numpy as np, pandas as pd

lab = pd.read_csv(sys.argv[1], sep="\t"); R = sys.argv[2]
lab = lab[lab["class"].isin(list("abcdefg"))]
cls = lab.set_index("sid")["class"].map(lambda c: {"a": "all-alpha", "b": "all-beta", "c": "alpha/beta", "d": "alpha+beta"}.get(c))
fold = lab.set_index("sid").fold
grp = cls.dropna()

# denominators: ordered different-fold pairs within each class group (chains present in the DB only)
def denoms(present):
    out = {}
    g = grp[grp.index.isin(present)]
    for c in ["all-alpha", "all-beta", "alpha/beta", "alpha+beta"]:
        ids = g[g == c].index
        fc = fold[ids].value_counts()
        n = len(ids); out[c] = n * (n - 1) - int((fc * (fc - 1)).sum())
    return out


def rates(path, sep, names, qcol, tcol, scol, thrs, usecols=None, transform=None, header="infer"):
    counts = {(c, t): 0 for c in ["all-alpha", "all-beta", "alpha/beta", "alpha+beta"] for t in thrs}
    present = set()
    for ch in pd.read_csv(path, sep=sep, names=names, usecols=usecols, header=header, chunksize=2_000_000):
        q, t = ch[qcol].str.replace(r"\.ent$", "", regex=True), ch[tcol].str.replace(r"\.ent$", "", regex=True)
        present.update(q.unique())
        s = transform(ch[scol]) if transform else ch[scol]
        cq, ct = q.map(grp), t.map(grp)
        keep = (q != t) & cq.notna() & (cq == ct) & (q.map(fold) != t.map(fold))
        for thr in thrs:
            hit = keep & (s >= thr)
            for c, n in cq[hit].value_counts().items():
                counts[(c, thr)] += int(n)
    d = denoms(present)
    return [dict(score=scol, thr=thr, cls=c, fp=counts[(c, thr)], pairs=d[c], per_1000=1000 * counts[(c, thr)] / d[c])
            for (c, thr) in counts]


# Source is via-align all-vs-all (search mode: pairs the search stage skips are not listed), not the exhaustive aligner.
# Foldseek is not analysed here: its all-alpha count was exactly zero, which we could not explain.
rows = []
for adj in ("on", "off"):
    f = f"{R}/via_allvsall_adj{adj}.tsv"
    for col, thrs in (("z", [4, 6, 8]), ("score_plus_z", [12, 20])):
        for r in rates(f, "\t", None, "query", "target", col, thrs, usecols=["query", "target", col]):
            rows.append(dict(adjust=adj, **r))
out = pd.DataFrame(rows); out.to_csv(sys.argv[3], sep="\t", index=False, float_format="%.3f")
print(out.pivot_table(index=["adjust", "cls"], columns=["score", "thr"], values="per_1000").round(2).to_string())
