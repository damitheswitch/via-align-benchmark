"""GTalign columns of the supplementary table of analysis choices that analyze_gtalign_b2.py does not give: recall CI with cut-off uncertainty, coverage >= 0.5,
no '.0' F-groups, the 1,144 new domains, and Suite B (2026). Reuses analyze_suiteB2.py and the bootstrap of analyze_suiteH.py unchanged;
the other tools' values must come out exactly as published (asserted), and US-align's CI must reproduce h_recall.tsv.
Usage: python analyze_gtalign_s5.py PROJECT_DIR WORK_DIR OUT_DIR"""
import glob, os, sys
import numpy as np, pandas as pd
PD, WD, OUT = sys.argv[1:4]; os.makedirs(OUT, exist_ok=True); GT, US = "GTalign (TM, longer)", "US-align (TM, longer)"; PART = f"{WD}/results/gtalign/part"
B2SRC = open(f"{PD}/scripts/analyze_suiteB2.py").read(); HOOK = 'S["DaliLite (Z)"] = sym(da, "z", "lali")\n'; assert B2SRC.count(HOOK) == 1


def gparts(pat):
    fs = sorted(glob.glob(f"{PART}/{pat}")); d = pd.concat([pd.read_csv(f, sep="\t") for f in fs]); d["TMmin"] = d[["tm_query", "tm_target"]].min(axis=1)
    return len(fs), d.rename(columns={"query": "q", "target": "t"})


# 1 the sets of analyze_suiteB2.py, with GTalign added after DaliLite
rows = []
for name, doms, res, pat, nparts, old in (("all B2", "suiteB2/suiteB_domains.tsv", "suiteB2", "main_b*.tsv", 100, "suiteB2/suiteB2_summary.tsv"),
                                          ("new", "suiteB2/suiteB2_indep_domains.tsv", "suiteB2", "main_b*.tsv", 100, "suiteB2_indep/suiteB2_summary.tsv"),
                                          ("2026", "suiteB/suiteB_domains.tsv", "suiteB", "sB_b*.tsv", 10, "suiteB/suiteB2_summary.tsv")):
    k, gd = gparts(pat); assert k == nparts, (name, k)
    o = f"{WD}/gt_s5/{name.replace(' ', '_')}"; ns = {"GTD": gd}; av = sys.argv; sys.argv = ["x", f"{PD}/data/{doms}", f"{WD}/results/{res}", o]
    exec(B2SRC.replace(HOOK, HOOK + 'S["GTalign (TM, longer)"] = sym(GTD, "TMmin", "aligned")\n'), ns); sys.argv = av
    new = pd.read_csv(f"{o}/suiteB2_summary.tsv", sep="\t"); ref = pd.read_csv(f"{PD}/results/{old}", sep="\t")
    key = ["set", "alpha", "cov50", "tool"]; m = ref.merge(new, on=key, suffixes=("", "_n")); num = [c for c in ref.columns if c not in key]
    e = np.nanmax(np.abs(m[num].values.astype(float) - m[[c + "_n" for c in num]].values.astype(float))); print(name, "other tools: rows", len(m), "of", len(ref), "largest difference", e); assert len(m) == len(ref) and e < 1e-9
    g = new[new.tool == GT].copy(); g.insert(0, "domains", name); rows.append(g)
s5 = pd.concat(rows); s5.to_csv(f"{OUT}/gt_s5_sets.tsv", sep="\t", index=False, float_format="%.4f"); print(s5[s5.alpha == .005].round(4).to_string(index=False))

# 2 recall CI with the cut-off re-estimated and negatives resampled: section 4 of analyze_suiteH.py, same seed and draws
dom = pd.read_csv(f"{PD}/data/suiteB2/suiteB_domains.tsv", sep="\t", dtype=str).set_index("domain_id").sort_index(); ids = list(dom.index); ix = {d: i for i, d in enumerate(ids)}; n = len(ids)
S = dict(np.load(f"{WD}/results/suiteH/scores.npz")); X, H, F = (pd.factorize(dom[c])[0] for c in ("x_id", "h_id", "f_id")); I, J = np.triu_indices(n, 1)
hard = (H[I] == H[J]) & (F[I] != F[J]); neg = X[I] != X[J]; hg = H[I]; rng = np.random.default_rng(0)
_, gd = gparts("main_b*.tsv"); a = gd.q.astype(str).str.replace(".pdb", "", regex=False).map(ix); b = gd.t.astype(str).str.replace(".pdb", "", regex=False).map(ix); ok = a.notna() & b.notna() & (a != b)
m = np.full((n, n), -np.inf, np.float32); np.maximum.at(m, (a[ok].astype(int).values, b[ok].astype(int).values), gd.TMmin[ok].values.astype(np.float32)); m = np.maximum(m, m.T)
def thr(v, a=.005): s = np.partition(v, len(v) - 1 - int(a * len(v))); return s[len(v) - 1 - int(a * len(v))]
V = {US: S[US][I, J], GT: m[I, J]}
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
res = pd.DataFrame(res); old = pd.read_csv(f"{PD}/results/suiteH/h_recall.tsv", sep="\t").set_index(["tool", "alpha"])
u = res[res.tool == US].set_index(["tool", "alpha"]); e = np.abs(u[["recall", "lo", "hi"]].round(4).values - old.loc[u.index, ["recall", "lo", "hi"]].values).max(); print("US-align CI reproduces h_recall.tsv: largest difference", e); assert e < 1e-4
res[res.tool == GT].to_csv(f"{OUT}/gt_recall_ci.tsv", sep="\t", index=False, float_format="%.4f"); print(res.round(4).to_string(index=False))
