"""Suite H, second part: via search lists end before 0.5% FPR, so runs are compared again at 0.25% FPR, which every run reaches; group-level CI for the 'two' databases.
Usage: python -I analyze_suiteH_matched.py PROJECT_DIR WORK_DIR OUT_DIR   (after analyze_suiteH.py, which writes the score cache)
"""
import sys, numpy as np, pandas as pd
src = open(f"{sys.argv[1]}/scripts/holdout_tables/h.py").read(); exec(src[:src.index("base = S[SE][I, J]")])
SC = {k: S[k][I, J] for k in (SE, AL, FO, "Foldseek iterative (bits)", "DaliLite (Z)", "LoL-align (bits)", "GTalign (TM, longer)")}; A25 = .0025; base = SC[SE]; tb = thr(base[neg], A25); hb = base > tb; rows = []
runs = ["all", "block50", "block200", "b200_r1", "b200_r2", "b200_r3", "b200_r4", "b200_r5", "b20_r1", "b20_r2", "b20_r3", "single", "big_b200"]; hh = hg[hard]; gs = np.unique(hh); W0 = rng.multinomial(len(gs), np.ones(len(gs)) / len(gs), 2000); gi = np.searchsorted(gs, hh); cn = np.bincount(gi)
def ci(d): s = np.bincount(gi, d.astype(float)); return np.percentile((W0 @ s) / (W0 @ cn), [2.5, 97.5])
fs = SC[FO] > thr(SC[FO][neg], A25)
for r in runs:
    v = load(f"{H1}/{r}.tsv")[I, J]; h = v > thr(v[neg], A25); hf = v > tb; lo, hi = ci(h[hard].astype(int) - fs[hard])
    rows.append(dict(run=r, recall=h[hard].mean(), eff_fpr=h[neg].mean(), minus_FS=h[hard].mean() - fs[hard].mean(), lo=lo, hi=hi, recall_same_score=hf[hard].mean(), fpr_same_score=hf[neg].mean(), hits_shared_with_all=(h & hb).sum() / (h | hb).sum()))
for k in list(SC)[1:]: h = SC[k] > thr(SC[k][neg], A25); rows.append(dict(run=k, recall=h[hard].mean(), eff_fpr=h[neg].mean()))
d = pd.DataFrame(rows); d.to_csv(f"{OUT}/h_context_matched.tsv", sep="\t", index=False, float_format="%.4f"); print(d.round(4).to_string(index=False))
tm = pd.read_csv(f"{H1}/two_members.tsv", sep="\t"); f2i = {f: i for i, f in enumerate(dom.domain_file)}; acc = {}
for r in range(1, 21):
    A = np.zeros(n, bool); A[[f2i[f] for f in tm.file[tm.r == r]]] = True; sel = A[I] & A[J]; hs = hard & sel
    for k, v in {"search, no third relative": load(f"{H1}/two_r{r}.tsv")[I, J], "search, full run": base, **{k: SC[k] for k in list(SC)[1:]}}.items():
        t = max(thr(v[neg & sel]), -1e9); acc.setdefault(k, []).append(pd.Series((v[hs] > t).astype(float), index=hg[hs]))
m = pd.DataFrame({k: pd.concat(x).groupby(level=0).mean() for k, x in acc.items()}); ref = "search, no third relative"; w = rng.multinomial(len(m), np.ones(len(m)) / len(m), 5000) / len(m); rows = []
for k in m: q = w @ (m[ref] - m[k]).values; rows.append(dict(tool=k, recall=m[k].mean(), restricted_minus_tool=(m[ref] - m[k]).mean(), lo=np.percentile(q, 2.5), hi=np.percentile(q, 97.5)))
d = pd.DataFrame(rows); d.to_csv(f"{OUT}/h_two_groupci.tsv", sep="\t", index=False, float_format="%.4f"); print(len(m), "H-groups, one pair each, 20 draws"); print(d.round(3).to_string(index=False))
