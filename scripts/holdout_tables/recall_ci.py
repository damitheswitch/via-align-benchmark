"""Recall of GTalign and LoL-align with a 95% interval that includes the uncertainty of the cut-off: same H-group draws and seed as h.py. US-align's interval must reproduce h_recall.tsv.
Run after h.py and gt_b2.py. Usage: python -I recall_ci.py PROJECT_DIR WORK_DIR OUT_DIR"""
import glob, os, sys
import numpy as np, pandas as pd
PD, WD, OUT = sys.argv[1:4]; os.makedirs(OUT, exist_ok=True); GT, US = "GTalign (TM, longer)", "US-align (TM, longer)"; PART = f"{WD}/results"

def gparts(pat):
    fs = sorted(glob.glob(f"{PART}/{pat}")); d = pd.concat([pd.read_csv(f, sep="\t") for f in fs]); d["TMmin"] = d[["tm_query", "tm_target"]].min(axis=1)
    return len(fs), d.rename(columns={"query": "q", "target": "t"})


dom = pd.read_csv(f"{WD}/data/b2fix/final/suiteB_domains.tsv", sep="\t", dtype=str).set_index("domain_id").sort_index(); ids = list(dom.index); ix = {d: i for i, d in enumerate(ids)}; n = len(ids)
S = dict(np.load(f"{WD}/results/suiteH_b2fix/scores.npz")); X, H, F = (pd.factorize(dom[c])[0] for c in ("x_id", "h_id", "f_id")); I, J = np.triu_indices(n, 1)
hard = (H[I] == H[J]) & (F[I] != F[J]); neg = X[I] != X[J]; hg = H[I]; rng = np.random.default_rng(0)
_, gd = gparts("gt_b2fix/part/main_b*.tsv"); a = gd.q.astype(str).str.replace(".pdb", "", regex=False).map(ix); b = gd.t.astype(str).str.replace(".pdb", "", regex=False).map(ix); ok = a.notna() & b.notna() & (a != b)
m = np.full((n, n), -np.inf, np.float32); np.maximum.at(m, (a[ok].astype(int).values, b[ok].astype(int).values), gd.TMmin[ok].values.astype(np.float32)); m = np.maximum(m, m.T)
def thr(v, a=.005): s = np.partition(v, len(v) - 1 - int(a * len(v))); return s[len(v) - 1 - int(a * len(v))]
V = {US: S[US][I, J], GT: m[I, J], "LoL-align (bits)": np.load(f"{WD}/results/suiteH_b2fix/scores_extra.npz")["LoL-align (bits)"][I, J]}
nh = H.max() + 1; hx = np.zeros(nh, int); hx[H] = X; hn = np.bincount(H, minlength=nh); hh = hg[hard]; hi, hj = H[I][neg], H[J][neg]; B = 1000
WT = rng.multinomial(nh, np.ones(nh) / nh, B).astype(np.float32); tot = []
for w in WT: a_ = w * hn; tot.append((a_.sum() ** 2 - (np.bincount(hx, a_) ** 2).sum()) / 2)
res = []
for k, v in V.items():
    vn = v[neg]; K = int(.05 * len(vn)); top = np.argpartition(-vn, K)[:K]; top = top[np.argsort(-vn[top], kind="stable")]; vt, a_, b_ = vn[top], hi[top], hj[top]; o = np.argsort(v[hard]); vh, gh = v[hard][o], hh[o]
    for al in (.005, .01):
        q = []
        for w, T in zip(WT, tot):
            cs = np.cumsum(w[a_] * w[b_]); t = max(vt[min(np.searchsorted(cs, al * T, side="right"), K - 1)], -1e9); wh = w[gh]; s = np.searchsorted(vh, t, side="right"); q.append(wh[s:].sum() / wh.sum())
        t = max(thr(vn, al), -1e9); h = v[hard] > t
        res.append(dict(tool=k, alpha=al, recall=h.mean(), lo=np.percentile(q, 2.5), hi=np.percentile(q, 97.5), eff_fpr=(vn > t).mean()))
res = pd.DataFrame(res); old = pd.read_csv(f"{OUT}/../suiteH/h_recall.tsv", sep="\t").set_index(["tool", "alpha"])
u = res[res.tool == US].set_index(["tool", "alpha"]); e = np.abs(u[["recall", "lo", "hi"]].round(4).values - old.loc[u.index, ["recall", "lo", "hi"]].values).max(); print("US-align CI reproduces h_recall.tsv: largest difference", e); assert e < 1e-4
res[res.tool != US].to_csv(f"{OUT}/gt_recall_ci.tsv", sep="\t", index=False, float_format="%.4f"); print(res.round(4).to_string(index=False))
