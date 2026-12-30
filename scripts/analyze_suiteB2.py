"""Audited version of 2026-12-26 (v1_audit_fixes_r1). Changes: the coverage of a pair is that of the direction whose score is kept; a value that is not a number, or an id that is not in the domain table, stops the run.
Suite B evaluation, revised after review.
Changes vs analyze_suiteB.py:
- pairs a tool did not report are 'not found' (never hits), instead of a -1e9 sentinel that could become the threshold;
- recall at a common 0.5% FPR (reachable by every tool, incl. via search which reports only 0.53% of negatives),
  plus 1% FPR for tools that reach it; effective FPR reported;
- ROC-AUC and average precision (hard vs negative), macro (per-H-group) recall;
- cluster-bootstrap CIs vs DaliLite, Foldseek and US-align;
- extra baselines: Foldseek TM-align mode, Foldseek iterative, Reseek;
- sensitivity sets: coverage >= 0.5; drop pairs involving unassigned ECOD F-groups ('.0');
  drop negatives with clear sequence-level homology (US-align IDali >= 0.3 over >= 40 aligned); drop H-group 11.1.
Usage: python analyze_suiteB2.py DOMAINS.tsv RESULTS_DIR OUT_DIR [KIND:LABEL=FILES ...]
"""
import glob, os, re, sys, itertools
import numpy as np, pandas as pd
from sklearn.metrics import roc_auc_score, average_precision_score

# ECOD ids must stay text: read as numbers, H-group 3.10 becomes 3.1 and two groups merge
dom = pd.read_csv(sys.argv[1], sep="\t", dtype={"x_id": str, "h_id": str, "f_id": str}).set_index("domain_id")
R, O = sys.argv[2], sys.argv[3]; os.makedirs(O, exist_ok=True)
ids = sorted(dom.index)
X, H, F = (dom[c].astype(str).to_dict() for c in ("x_id", "h_id", "f_id"))
L = dom.length.to_dict()
F0 = {d for d, f in F.items() if f.endswith(".0")}


def nm(s):
    s = os.path.basename(str(s)); s = re.sub(r":.*$", "", s); s = re.sub(r"\.pdb$", "", s)
    return s if s in X else re.sub(r"_[A-Za-z0-9]+$", "", s)


ALL = set(pd.read_csv(os.path.join(os.path.dirname(os.path.abspath(sys.argv[1])), "suiteB_domains.tsv"), sep="\t", dtype=str).domain_id)  # every id that a score file may hold


class Names(dict):
    def __missing__(self, s):
        v = os.path.basename(str(s)); v = re.sub(r":.*$", "", v); v = re.sub(r"\.pdb$", "", v); v = v if v in ALL else re.sub(r"_[A-Za-z0-9]+$", "", v)
        if v not in ALL: raise ValueError(f"id not in the domain table: {s}")
        self[s] = v; return v


NM = Names()


def number(x, what):  # blank (NA) = not reported; any other text that is not a finite number stops the run
    v = pd.to_numeric(x, errors="raise").astype(float)
    if np.isinf(v).any(): raise ValueError(f"{what}: infinite value")
    return v


pairs = []
for a, b in itertools.combinations(ids, 2):
    if F[a] == F[b]: c = "easy"
    elif H[a] == H[b]: c = "hard"
    elif X[a] != X[b]: c = "neg"
    else: continue
    pairs.append((a, b, c, H[a] if c != "neg" else "neg", (a in F0) or (b in F0)))
P = pd.DataFrame(pairs, columns=["a", "b", "cls", "hgrp", "f0"]).set_index(["a", "b"])


def sym(df, score, cov=None, agg="max"):
    df = df.copy(); df["q"] = df.q.map(NM); df["t"] = df.t.map(NM)
    df = df[(df.q != df.t) & df.q.isin(X) & df.t.isin(X)].copy()
    df["a"] = np.where(df.q < df.t, df.q, df.t); df["b"] = np.where(df.q < df.t, df.t, df.q)
    df["s"] = number(df[score], score)
    df["cov"] = (number(df[cov], cov) / np.minimum(df.a.map(L), df.b.map(L))) if cov else np.nan
    df = df[df.s.notna()].sort_values(["s", "cov"], ascending=[agg != "max", False], kind="stable")  # the kept direction first; equal scores: the larger coverage
    return df.drop_duplicates(["a", "b"]).set_index(["a", "b"])[["s", "cov"]]


def via(p):
    return pd.read_csv(p, sep="\t").rename(columns={"query": "q", "target": "t"})


FS = "q t evalue bits alntmscore prob alnlen qlen tlen".split()
S = {}
d = via(f"{R}/via_allvsall.tsv"); S["via search (score+z)"] = sym(d, "score_plus_z", "aligned")
d = via(f"{R}/via_exh.tsv"); no = d.z.astype(str) == "-"; assert (pd.to_numeric(d.aligned[no]) == 0).all(); d["z"] = pd.to_numeric(d.z.where(~no), errors="raise")  # "-" = no alignment found
S["via aligner (Z)"] = sym(d, "z", "aligned")
fs = pd.read_csv(f"{R}/fs_exh.m8", sep="\t", names=FS); S["Foldseek (bits)"] = sym(fs, "bits", "alnlen")
fs = pd.read_csv(f"{R}/fs_tm.m8", sep="\t", names=FS); # TM mode: the 'evalue' column holds the mean of the two TM-scores (bits = 100 x the query TM-score); the smaller of the two search directions is kept
S["Foldseek TM mode (TM, longer)"] = sym(fs, "evalue", "alnlen", agg="min")
fs = pd.read_csv(f"{R}/fs_iter.m8", sep="\t", names=FS); S["Foldseek iterative (bits)"] = sym(fs, "bits", "alnlen")
rs = pd.read_csv(f"{R}/reseek.tsv", sep="\t", header=None, names="q t evalue aq qlo qhi ql tlo thi tl".split())
rs["mlogE"] = -np.log10(number(rs.evalue, "evalue").clip(lower=1e-300)); rs["alen"] = rs.qhi - rs.qlo + 1
S["Reseek (AQ)"] = sym(rs, "aq", "alen")  # E-values saturate at 2.3 for most pairs; AQ is Reseek's ranking score
us = pd.read_csv(f"{R}/us.tsv", sep="\t", header=None, comment="#", names="q t TM1 TM2 RMSD ID1 ID2 IDali L1 L2 Lali".split()); assert len(us) == len(ALL) ** 2, "US-align: a pair is missing"
us["TMmin"] = us[["TM1", "TM2"]].min(axis=1); S["US-align (TM, longer)"] = sym(us, "TMmin", "Lali")
dp = f"{R}/dali/dali_results_corrected.tsv"  # B2 only: made by build_dali_b2_corrected.py
da = pd.read_csv(dp if os.path.exists(dp) else f"{R}/dali/dali_results.tsv", sep="\t").rename(columns={"file1": "q", "file2": "t"})
da["z"] = pd.to_numeric(da.z, errors="raise")  # a Z that does not parse must stop the run, not count as "not found"
S["DaliLite (Z)"] = sym(da, "z", "lali")
for x in sys.argv[4:]:  # further runs, one per argument: KIND:LABEL=FILES with KIND lol, gt, fs or reseek
    kind, rest = x.split(":", 1); label, pat = rest.rsplit("=", 1); fl = sorted(glob.glob(pat)); assert fl, f"no file: {pat}"
    head = {"lol": "q t evalue bits qtm ttm lddt alnlen qlen tlen", "fs": " ".join(FS), "reseek": "q t evalue aq qlo qhi ql tlo thi tl"}.get(kind)
    e = pd.concat([pd.read_csv(f, sep="\t", names=head.split()) if head else via(f) for f in fl])
    if kind == "gt": e["TMmin"] = e[["tm_query", "tm_target"]].min(axis=1)
    if kind == "reseek": e["alen"] = e.qhi - e.qlo + 1
    S[label] = sym(e, *{"lol": ("bits", "alnlen"), "fs": ("bits", "alnlen"), "gt": ("TMmin", "aligned"), "reseek": ("aq", "alen")}[kind]); del e

# negatives with clear sequence-level homology (structure-aligned identity), flagged for a sensitivity set
u = us.copy(); u["q"] = u.q.map(NM); u["t"] = u.t.map(NM)
u["a"] = np.where(u.q < u.t, u.q, u.t); u["b"] = np.where(u.q < u.t, u.t, u.q)
seqhom = set(map(tuple, u[(u.IDali >= 0.3) & (u.Lali >= 40)][["a", "b"]].values))
P["seqhom"] = [k in seqhom for k in P.index]

SETS = {"all": P.index == P.index, "no .0 F-groups": ~P.f0.values,
        "no seq-homologous negatives": ~(P.seqhom.values & (P.cls == "neg").values),
        "without H-group 11.1": (P.hgrp != "11.1").values}


def evaluate(name, sub, alpha, cov50=False):
    df = P[sub].join(S[name], how="left")
    v = df.s.where(df["cov"] >= 0.5) if cov50 else df.s
    found = v.notna(); vv = v.fillna(-np.inf)
    negv = np.sort(vv[df.cls == "neg"].values)[::-1]; k = int(alpha * len(negv))
    thr = negv[k] if k < len(negv) else -np.inf
    hit = found & (vv > thr)
    fpr = hit[df.cls == "neg"].mean()
    m = df.cls.isin(["hard", "neg"]); y = (df.cls == "hard")[m]; sc = vv[m].replace(-np.inf, vv[np.isfinite(vv)].min() - 1)
    hh = df.cls == "hard"
    macro = pd.Series(hit[hh].values, index=df.hgrp[hh].values).groupby(level=0).mean().mean()
    return dict(tool=name, thr=thr, eff_fpr=fpr, recall_hard=hit[hh].mean(), recall_easy=hit[df.cls == "easy"].mean(),
                macro_hard=macro, auc=roc_auc_score(y, sc), ap=average_precision_score(y, sc)), hit, df


rows, HITS = [], {}
for sname, sub in SETS.items():
    for alpha in (0.005, 0.01):
        for cov50 in (False, True):
            if cov50 and sname != "all": continue
            for name in S:
                r, hit, df = evaluate(name, sub, alpha, cov50)
                r.update(set=sname, alpha=alpha, cov50=cov50); rows.append(r)
                HITS[(sname, alpha, cov50, name)] = (hit, df)
res = pd.DataFrame(rows)
cols = ["set", "alpha", "cov50", "tool", "thr", "eff_fpr", "recall_hard", "recall_easy", "macro_hard", "auc", "ap"]
res = res[cols]; res.to_csv(f"{O}/suiteB2_summary.tsv", sep="\t", index=False, float_format="%.6f")  # 4 decimals shift some values at the third digit

# cluster bootstrap (H-groups) for differences in hard recall
rng = np.random.default_rng(0); B = 2000
refs = ["DaliLite (Z)", "Foldseek (bits)", "US-align (TM, longer)"]
brows = []
for (sname, alpha, cov50) in [("all", 0.005, False), ("all", 0.01, False), ("all", 0.01, True), ("all", 0.005, True)]:
    hd = {n: HITS[(sname, alpha, cov50, n)][0][HITS[(sname, alpha, cov50, n)][1].cls == "hard"] for n in S}
    hg = HITS[(sname, alpha, cov50, "DaliLite (Z)")][1].hgrp[HITS[(sname, alpha, cov50, "DaliLite (Z)")][1].cls == "hard"]
    groups = sorted(set(hg)); idx = {g: np.where(hg.values == g)[0] for g in groups}
    draws = [np.concatenate([idx[g] for g in rng.choice(groups, len(groups))]) for _ in range(B)]
    for ref in refs:
        for name in S:
            if name == ref: continue
            dlt = hd[name].values.astype(float) - hd[ref].values.astype(float)
            bs = [dlt[ix].mean() for ix in draws]
            brows.append(dict(alpha=alpha, cov50=cov50, tool=name, ref=ref, diff=dlt.mean(),
                              lo=np.percentile(bs, 2.5), hi=np.percentile(bs, 97.5)))
bt = pd.DataFrame(brows); bt.to_csv(f"{O}/suiteB2_diffs.tsv", sep="\t", index=False, float_format="%.4f")

pd.set_option("display.width", 220)
print("seq-homologous negatives:", int((P.seqhom & (P.cls == "neg")).sum()), " pairs with .0 F:",
      P.groupby("cls").f0.sum().to_dict())
print(res[(res.set == "all") & (~res.cov50)].round(3).to_string(index=False))
print(res[(res.set != "all") & (res.alpha == 0.005)][["set", "tool", "recall_hard", "macro_hard"]].round(3).to_string(index=False))
print(res[res.cov50 & (res.alpha == 0.005)][["tool", "recall_hard"]].round(3).to_string(index=False))
print(bt[(bt.alpha == 0.005) & (~bt.cov50)].round(3).to_string(index=False))
