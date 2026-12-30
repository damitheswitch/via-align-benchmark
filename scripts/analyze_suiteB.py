"""Suite B evaluation (post-cutoff ECOD v296 holdout).
Unordered pairs; each tool's pair score = max over the two directions (missing = not found).
Classes: easy = same F; hard = same H, other F; negative = other X; same X/other H dropped.
Metrics: recall at the threshold giving 1% FPR on negatives (optionally requiring alignment
coverage >= 0.5 of the shorter domain), ROC AUC, and via-minus-DALI differences with a
cluster bootstrap over H-groups.
Usage: python analyze_suiteB.py DOMAINS.tsv RESULTS_DIR OUT_DIR
"""
import os, re, sys, itertools
import numpy as np, pandas as pd
from sklearn.metrics import roc_auc_score

dom = pd.read_csv(sys.argv[1], sep="\t")
R, O = sys.argv[2], sys.argv[3]; os.makedirs(O, exist_ok=True)
dom = dom.set_index("domain_id")
ids = sorted(dom.index)
X, H, F = dom.x_id.astype(str).to_dict(), dom.h_id.astype(str).to_dict(), dom.f_id.astype(str).to_dict()
L = dom.length.to_dict()


def nm(s):
    s = os.path.basename(str(s)); s = re.sub(r":.*$", "", s); s = re.sub(r"\.pdb$", "", s)
    return s if s in X else re.sub(r"_[A-Za-z0-9]+$", "", s)


pairs = []
for a, b in itertools.combinations(ids, 2):
    if F[a] == F[b]: c = "easy"
    elif H[a] == H[b]: c = "hard"
    elif X[a] != X[b]: c = "neg"
    else: continue
    pairs.append((a, b, c, H[a] if c != "neg" else "neg"))
P = pd.DataFrame(pairs, columns=["a", "b", "cls", "hgrp"]).set_index(["a", "b"])


def sym(df, score, cov=None):
    """df with q,t,score[,aln] -> Series over unordered pairs (max over directions)."""
    df = df.copy(); df["q"] = df.q.map(nm); df["t"] = df.t.map(nm)
    df = df[(df.q != df.t) & df.q.isin(X) & df.t.isin(X)]
    df["a"] = np.where(df.q < df.t, df.q, df.t); df["b"] = np.where(df.q < df.t, df.t, df.q)
    df["s"] = pd.to_numeric(df[score], errors="coerce")
    if cov is not None:
        df["cov"] = pd.to_numeric(df[cov], errors="coerce") / np.minimum(df.a.map(L), df.b.map(L))
    g = df.groupby(["a", "b"])
    out = pd.DataFrame({"s": g.s.max()})
    if cov is not None:
        out["cov"] = g["cov"].max()
    return out


def via(p):
    d = pd.read_csv(p, sep="\t", usecols=lambda c: c in ("query", "target", "z", "score_plus_z", "aligned"))
    return d.rename(columns={"query": "q", "target": "t"})


scores = {}
d = via(f"{R}/via_allvsall.tsv")
scores["via search score+z"] = sym(d, "score_plus_z", "aligned"); scores["via search z"] = sym(d, "z", "aligned")
d = via(f"{R}/via_exh.tsv"); scores["via exhaustive z"] = sym(d, "z", "aligned")
fs = pd.read_csv(f"{R}/fs_exh.m8", sep="\t", names="q t evalue bits alntmscore prob alnlen qlen tlen".split())
fs["mlogE"] = -np.log10(fs.evalue.clip(lower=1e-300)); scores["Foldseek bits"] = sym(fs, "bits", "alnlen")
us = pd.read_csv(f"{R}/us.tsv", sep="\t", header=None, comment="#",
                 names="q t TM1 TM2 RMSD ID1 ID2 IDali L1 L2 Lali".split())
us["TMmax"] = us[["TM1", "TM2"]].max(axis=1); us["TMmin"] = us[["TM1", "TM2"]].min(axis=1)
scores["US-align TM (shorter)"] = sym(us, "TMmax", "Lali"); scores["US-align TM (longer)"] = sym(us, "TMmin", "Lali")
da = pd.read_csv(f"{R}/dali/dali_results.tsv", sep="\t").rename(columns={"file1": "q", "file2": "t"})
scores["DaliLite Z"] = sym(da, "z", "lali")

rows, per = [], {}
for name, s in scores.items():
    for covreq in (False, True):
        df = P.join(s, how="left")
        v = df.s.copy()
        if covreq:
            v = v.where(df["cov"] >= 0.5)
        v = v.fillna(-1e9)
        neg = np.sort(v[df.cls == "neg"].values)[::-1]
        thr = neg[int(0.01 * len(neg))]
        hit = v > thr
        per[(name, covreq)] = pd.DataFrame({"hit": hit, "cls": df.cls, "hgrp": df.hgrp, "v": v})
        r = dict(tool=name, cov50=covreq, thr_1pct=round(float(thr), 3),
                 recall_hard=round(float(hit[df.cls == "hard"].mean()), 4),
                 recall_easy=round(float(hit[df.cls == "easy"].mean()), 4))
        y = df.cls.isin(["hard"]); m = df.cls.isin(["hard", "neg"])
        r["auc_hard"] = round(float(roc_auc_score(y[m], v[m])), 4)
        rows.append(r)
res = pd.DataFrame(rows)

# cluster bootstrap over H-groups for (tool - DALI) recall on hard pairs
rng = np.random.default_rng(0)
hg = sorted(set(P.hgrp[P.cls == "hard"]))
boot_rows = []
for covreq in (False, True):
    dref = per[("DaliLite Z", covreq)]
    for name in scores:
        if name == "DaliLite Z": continue
        dt = per[(name, covreq)]
        hard_t = dt[dt.cls == "hard"].groupby("hgrp").hit.agg(["sum", "size"])
        hard_r = dref[dref.cls == "hard"].groupby("hgrp").hit.agg(["sum", "size"])
        diffs = []
        for _ in range(2000):
            s = rng.choice(hg, len(hg))
            diffs.append(hard_t.loc[s, "sum"].sum() / hard_t.loc[s, "size"].sum()
                         - hard_r.loc[s, "sum"].sum() / hard_r.loc[s, "size"].sum())
        obs = hard_t["sum"].sum() / hard_t["size"].sum() - hard_r["sum"].sum() / hard_r["size"].sum()
        boot_rows.append(dict(tool=name, cov50=covreq, diff_vs_dali_hard=round(obs, 4),
                              ci_lo=round(float(np.percentile(diffs, 2.5)), 4), ci_hi=round(float(np.percentile(diffs, 97.5)), 4)))
bt = pd.DataFrame(boot_rows)
res.to_csv(f"{O}/suiteB_summary.tsv", sep="\t", index=False); bt.to_csv(f"{O}/suiteB_vs_dali.tsv", sep="\t", index=False)
pd.set_option("display.width", 200)
print("pairs:", P.cls.value_counts().to_dict(), "H-groups with hard pairs:", len(hg))
print(res.to_string(index=False)); print(bt.to_string(index=False))
