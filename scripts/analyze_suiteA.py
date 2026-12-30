"""Suite A evaluation on SCOPe40 2.08 (Foldseek-paper protocol + pooled ROC).

Per query: hits ranked by a score; TP levels: family (same sccs), superfamily (same sf, other family),
fold (same fold, other sf); FP = other fold. Sensitivity up to the 1st FP = TPs ranked above the first
FP / members at that level. Queries with no member at a level are skipped for that level.
Also: pooled pairs -> threshold at 1% FPR (FP = other fold) and recall at that threshold per level.

Usage: python analyze_suiteA.py LABELS.tsv OUTPREFIX name=path:fmt:col [...]
  fmt via -> via-align table (query,target,score,z,score_plus_z); col in {z,score,score_plus_z}
  fmt fs  -> foldseek m8 (query,target,evalue,bits,alntmscore,prob); col in {bits,evalue,prob,alntmscore}
"""
import json, os, re, sys
import numpy as np, pandas as pd

lab = pd.read_csv(sys.argv[1], sep="\t")
lab = lab[lab["class"].isin(list("abcdefg"))].set_index("sid")
prefix = sys.argv[2]
sids = set(lab.index)
fam, sf, fold = lab.family.to_dict(), lab.superfamily.to_dict(), lab.fold.to_dict()
n_fam = lab.groupby("family").size().to_dict()
n_sf = lab.groupby("superfamily").size().to_dict()
n_fold = lab.groupby("fold").size().to_dict()


def norm(s):
    s = re.sub(r"\.ent$", "", str(s))
    if s in sids:
        return s
    s2 = re.sub(r"_[A-Za-z0-9]+$", "", s)
    return s2 if s2 in sids else None


def load(path, fmt, col):
    if fmt == "via":
        d = pd.read_csv(path, sep="\t", usecols=lambda c: c in ("query", "target", "score", "z", "score_plus_z"))
    else:
        d = pd.read_csv(path, sep="\t", names=["query", "target", "evalue", "bits", "alntmscore", "prob"])
    d["q"] = d["query"].map(norm); d["t"] = d["target"].map(norm)
    d = d.dropna(subset=["q", "t"]); d = d[d.q != d.t]
    v = pd.to_numeric(d[col], errors="coerce")
    d["s"] = -np.log10(v.clip(lower=1e-300)) if col == "evalue" else v
    d = d.dropna(subset=["s"])
    # one row per (q,t): best
    return d.sort_values("s", ascending=False).drop_duplicates(["q", "t"])[["q", "t", "s"]]


def level(q, t):
    if fam[q] == fam[t]: return "family"
    if sf[q] == sf[t]: return "superfamily"
    if fold[q] == fold[t]: return "fold"
    return "FP"


def evaluate(d):
    d = d.copy()
    d["lvl"] = [level(q, t) for q, t in zip(d.q, d.t)]
    res = {"family": [], "superfamily": [], "fold": []}
    for q, g in d.groupby("q", sort=False):
        g = g.sort_values("s", ascending=False)
        isfp = (g.lvl == "FP").values
        first = np.argmax(isfp) if isfp.any() else len(g)
        top = g.lvl.values[:first]
        tot = dict(family=n_fam[fam[q]] - 1, superfamily=n_sf[sf[q]] - n_fam[fam[q]],
                   fold=n_fold[fold[q]] - n_sf[sf[q]])
        for L in res:
            if tot[L] > 0:
                res[L].append((top == L).sum() / tot[L])
    # queries with no hits at all count as 0
    for L, members in (("family", n_fam), ("superfamily", None), ("fold", None)):
        pass
    queries_all = [s for s in lab.index]
    out = {}
    for L in res:
        tot_q = sum(1 for s in queries_all if dict(family=n_fam[fam[s]] - 1,
                    superfamily=n_sf[sf[s]] - n_fam[fam[s]], fold=n_fold[fold[s]] - n_sf[sf[s]])[L] > 0)
        out[f"sens1FP_{L}"] = float(np.sum(res[L]) / tot_q)
    # pooled: threshold at 1% FPR among FP pairs reported... FPR denominator = all different-fold pairs
    n_neg = sum(len(lab)  - n_fold[fold[s]] for s in lab.index)
    neg = np.sort(d.s[d.lvl == "FP"].values)[::-1]
    k = int(0.01 * n_neg)
    thr = neg[k] if k < len(neg) else -np.inf
    out["thr_1pctFPR"] = float(thr)
    out["thr_0.1pctFPR"] = float(neg[int(0.001 * n_neg)]) if int(0.001 * n_neg) < len(neg) else None
    for L, tot in (("family", sum(n_fam[fam[s]] - 1 for s in lab.index)),
                   ("superfamily", sum(n_sf[sf[s]] - n_fam[fam[s]] for s in lab.index)),
                   ("fold", sum(n_fold[fold[s]] - n_sf[sf[s]] for s in lab.index))):
        out[f"recall@1%FPR_{L}"] = float(((d.lvl == L) & (d.s > thr)).sum() / tot)
    out["n_pairs_reported"] = int(len(d))
    return out, d


summary = {}
for spec in sys.argv[3:]:
    name, rest = spec.split("=", 1)
    path, fmt, col = rest.rsplit(":", 2)
    d = load(path, fmt, col)
    o, dd = evaluate(d)
    summary[name] = o
    dd.to_parquet(f"{prefix}_{name}.parquet") if False else None
    print(name, json.dumps({k: (round(v, 4) if isinstance(v, float) else v) for k, v in o.items()}), flush=True)
json.dump(summary, open(f"{prefix}_summary.json", "w"), indent=1)
