"""Suite H analysis (requested by three external AI reviews). All on the 1,708 recut B2 domains; hits use the same rule as analyze_suiteB2.py.
1 context  : via search under different calls, recall at each run's own 0.5% cut-off and at the cut-off of the single all-vs-all run
2 half/two : databases without the queries; databases with at most two members per H-group (no third relative to help)
3 one-hop  : the same kind of help given to every pairwise tool: s'(a,b) = max(s(a,b), max_c min(s(a,c), s(c,b))) (no parameters)
4 stats    : H-group bootstrap that also resamples negatives and re-estimates the cut-off; calibration and test on disjoint X-groups
5 novelty  : hard recall by whether the H-/F-group had a PDB member before 2024-04-13, and by structural similarity to SCOPe40
6 sequence : MMseqs2 plain and with profiles
Usage: python -I analyze_suiteH.py PROJECT_DIR WORK_DIR OUT_DIR
"""
import glob, os, sys, itertools
import numpy as np, pandas as pd
PRJ, W, OUT = sys.argv[1:4]; os.makedirs(OUT, exist_ok=True); H1 = f"{W}/results/suiteH_b2fix"; cache = f"{H1}/scores.npz"
dom = pd.read_csv(f"{W}/data/b2fix/final/suiteB_domains.tsv", sep="\t", dtype=str).set_index("domain_id").sort_index()
ids = list(dom.index); ix = {d: i for i, d in enumerate(ids)}; n = len(ids)
if not os.path.exists(cache):
    src = open(f"{PRJ}/scripts/analyze_suiteB2.py").read(); src = src[:src.index("# negatives with clear")]
    ns = {}; av = sys.argv; sys.argv = ["x", f"{W}/data/b2fix/final/suiteB_domains.tsv", f"{W}/results/b2fix", OUT]; exec(src, ns); sys.argv = av; M = {}
    for k, d in ns["S"].items():
        m = np.full((n, n), -np.inf, np.float32); a = d.index.get_level_values(0).map(ix).values.astype(int); b = d.index.get_level_values(1).map(ix).values.astype(int); v = d.s.fillna(-np.inf).values
        m[a, b] = v; m[b, a] = v; M[k] = m
    np.savez(cache, **M)
S = dict(np.load(cache))
xc = f"{H1}/scores_extra.npz"  # LoL-align (bits, better direction) and GTalign (smaller TM-score, better direction), added after the other tools
if not os.path.exists(xc):
    def _m(fs, rd, k):
        d = pd.concat([rd(f) for f in sorted(fs)]); f = lambda x: x.astype(str).str.replace(r"^.*/", "", regex=True).str.replace(".pdb", "", regex=False).map(ix); a, b = f(d.q), f(d.t); assert a.notna().all() and b.notna().all() and len(d) == n * n, (k, len(d)); m = np.full((n, n), -np.inf, np.float32); np.maximum.at(m, (a.astype(int).values, b.astype(int).values), d.s.values.astype(np.float32)); return np.maximum(m, m.T)
    np.savez(xc, **{"LoL-align (bits)": _m(glob.glob(f"{W}/results/b2fix/lol/*.m8"), lambda f: pd.read_csv(f, sep="\t", header=None, usecols=[0, 1, 3]).set_axis(["q", "t", "s"], axis=1), "lol"),
        "GTalign (TM, longer)": _m(glob.glob(f"{W}/results/gt_b2fix/part/main_b*.tsv"), lambda f: pd.read_csv(f, sep="\t").pipe(lambda d: pd.DataFrame(dict(q=d["query"], t=d.target, s=d[["tm_query", "tm_target"]].min(axis=1)))), "gt")})
S.update(np.load(xc)); X, H, F = (pd.factorize(dom[c])[0] for c in ("x_id", "h_id", "f_id")); I, J = np.triu_indices(n, 1)
hard = (H[I] == H[J]) & (F[I] != F[J]); neg = X[I] != X[J]; hg = H[I]; rng = np.random.default_rng(0)
print("hard", hard.sum(), "neg", neg.sum())
def thr(v, a=.005): s = np.partition(v, len(v) - 1 - int(a * len(v))); return s[len(v) - 1 - int(a * len(v))]
def macro(h, g): return pd.Series(h).groupby(g).mean().mean()
def load(p, col="score_plus_z"):
    d = pd.read_csv(p, sep="\t"); a = d["query"].astype(str).str.replace(".pdb", "", regex=False).map(ix); b = d["target"].astype(str).str.replace(".pdb", "", regex=False).map(ix)
    ok = a.notna() & b.notna() & (a != b); a, b, v = a[ok].astype(int).values, b[ok].astype(int).values, d[col][ok].values.astype(np.float32); m = np.full((n, n), -np.inf, np.float32)
    np.maximum.at(m, (a, b), v); return np.maximum(m, m.T)
SE, AL, FO = "via search (score+z)", "via aligner (Z)", "Foldseek (bits)"
base = S[SE][I, J]; t0 = thr(base[neg]); rows = []
runs = ["all", "adjoff", "block50", "block200", "block5000", *[f"b200_r{r}" for r in range(1, 6)], *[f"b20_r{r}" for r in range(1, 4)], "single", "big_b200"]
SV = {}
for r in runs:
    if not os.path.exists(f"{H1}/{r}.tsv"): print("missing", r); continue
    m = load(f"{H1}/{r}.tsv"); SV[r] = m; v = m[I, J]; t = max(thr(v[neg]), -1e9); h = v > t; h0 = v > t0; f = np.isfinite(v) & np.isfinite(base); b0 = base > t0
    rows.append(dict(run=r, pairs=np.isfinite(v).sum(), eff_fpr=h[neg].mean(), recall=h[hard].mean(), macro=macro(h[hard], hg[hard]), recall_fixed=h0[hard].mean(), fpr_fixed=h0[neg].mean(),
        changed_gt1=(abs(v[f] - base[f]) > 1).mean(), hits_jaccard=(h0 & b0).sum() / (h0 | b0).sum()))
c = pd.DataFrame(rows); c.to_csv(f"{OUT}/h_context.tsv", sep="\t", index=False, float_format="%.4f"); print("\n== 1 context\n", c.round(4).to_string(index=False))
tools = [k for k in S if k != SE]; ref = ["Foldseek iterative (bits)", FO, AL, "US-align (TM, longer)", "DaliLite (Z)", "LoL-align (bits)", "GTalign (TM, longer)"]
def rec(v, sel): t = max(thr(v[neg & sel]), -1e9); return (v[hard & sel] > t).mean(), (v[neg & sel] > t).mean()
import random; rows = []; files = sorted(dom.domain_file); f2i = {f: i for i, f in enumerate(dom.domain_file)}
for r in range(1, 6):
    fs = files[:]; random.Random(200 + r).shuffle(fs); A = np.zeros(n, bool); A[[f2i[f] for f in fs[:n//2]]] = True; sel = A[I] != A[J]; d = dict(kind="half", r=r, hard=(hard & sel).sum())
    for k, v in {"search, queries absent": load(f"{H1}/half_r{r}.tsv")[I, J], "search, all-vs-all": base, **{k: S[k][I, J] for k in ref}}.items(): d[k] = rec(v, sel)[0]
    rows.append(d)
tm = pd.read_csv(f"{H1}/two_members.tsv", sep="\t"); pool = []
for r in range(1, 21):
    A = np.zeros(n, bool); A[[f2i[f] for f in tm.file[tm.r == r]]] = True; sel = A[I] & A[J]; d = dict(kind="two", r=r, hard=(hard & sel).sum())
    for k, v in {"search, queries absent": load(f"{H1}/two_r{r}.tsv")[I, J], "search, all-vs-all": base, **{k: S[k][I, J] for k in ref}}.items(): d[k] = rec(v, sel)[0]
    rows.append(d)
c = pd.DataFrame(rows); c.to_csv(f"{OUT}/h_noquery_nothird.tsv", sep="\t", index=False, float_format="%.4f")
print("\n== 2 half (query not in database) and two (<=2 per H-group); 'search, queries absent' = the restricted run; mean (sd)"); g = c.drop(columns="r").groupby("kind"); print(g.mean().round(3).T.join(g.std().round(3).T, rsuffix="_sd").to_string())
two = c[c.kind == "two"]; print("two: restricted search minus Foldseek", (two["search, queries absent"] - two[FO]).describe()[["mean", "std", "min", "max"]].round(3).to_dict(), "minus aligner", round((two["search, queries absent"] - two[AL]).mean(), 3))
def hop(m):
    o = m.copy(); np.fill_diagonal(m := m.copy(), -np.inf)
    for i in range(n): o[i] = np.maximum(o[i], np.minimum(m[i][:, None], m).max(0))
    return np.maximum(o, o.T)
from concurrent.futures import ThreadPoolExecutor
with ThreadPoolExecutor(4) as p: hp = dict(zip([f"{k} + one hop" for k in S], p.map(hop, S.values())))
V = {k: m[I, J] for k, m in {**S, **hp}.items()}
for k in ("mm", "mmprof"):
    p = f"{H1}/seq/{k}.m8"
    if os.path.exists(p): d = pd.read_csv(p, sep="\t", names="query target evalue bits alnlen".split()); q = f"{H1}/seq/{k}.tsv"; d.to_csv(q, sep="\t", index=False); V["MMseqs2" + (" profile" if k == "mmprof" else "")] = load(q, "bits")[I, J]
if os.path.exists(f"{H1}/candidates.txt"):
    d = pd.read_csv(f"{H1}/candidates.txt", sep="\t", header=None, names="query target blocks fam own".split(), dtype=str); own = pd.to_numeric(d.own.str.replace("stub:", "")); d["own"] = own; d["fam"] = pd.to_numeric(d.fam.str.replace("stub:", "")); d.to_csv(f"{H1}/cand.tsv", sep="\t", index=False)
    V["via search stage, own score"] = load(f"{H1}/cand.tsv", "own")[I, J]; V["via search stage, family score"] = load(f"{H1}/cand.tsv", "fam")[I, J]
# 4 bootstrap with cut-off re-estimated and negatives resampled; split calibration on X-groups
nh = H.max() + 1; hx = np.zeros(nh, int); hx[H] = X; hn = np.bincount(H, minlength=nh); hh = hg[hard]; hi, hj = H[I][neg], H[J][neg]; B = 1000
WT = rng.multinomial(nh, np.ones(nh) / nh, B).astype(np.float32); tot = []
for w in WT: a = w * hn; tot.append((a.sum() ** 2 - (np.bincount(hx, a) ** 2).sum()) / 2)
R, res = {}, []
for k, v in V.items():
    vn = v[neg]; K = int(.05 * len(vn)); top = np.argpartition(-vn, K)[:K]; top = top[np.argsort(-vn[top], kind="stable")]; vt, a, b = vn[top], hi[top], hj[top]; o = np.argsort(v[hard]); vh, gh = v[hard][o], hh[o]
    for al in (.005, .01):
        q = []
        for w, T in zip(WT, tot):
            cs = np.cumsum(w[a] * w[b]); t = max(vt[min(np.searchsorted(cs, al * T, side="right"), K - 1)], -1e9); wh = w[gh]; s = np.searchsorted(vh, t, side="right"); q.append(wh[s:].sum() / wh.sum())
        t = max(thr(vn, al), -1e9); R[k, al] = np.array(q); h = v[hard] > t
        res.append(dict(tool=k, alpha=al, recall=h.mean(), lo=np.percentile(q, 2.5), hi=np.percentile(q, 97.5), macro=macro(h, hh), eff_fpr=(vn > t).mean()))
res = pd.DataFrame(res); res.to_csv(f"{OUT}/h_recall.tsv", sep="\t", index=False, float_format="%.4f"); print("\n== 3/4/6 hard recall; CI with cut-off uncertainty\n", res[res.alpha == .005].round(3).to_string(index=False))
pairs = [(SE, "Foldseek iterative (bits)"), (SE, FO), (SE, FO + " + one hop"), (SE, "Foldseek TM mode (TM, longer) + one hop"), (SE, AL + " + one hop"), (SE, "US-align (TM, longer) + one hop"), (SE, "DaliLite (Z) + one hop"), (AL, "DaliLite (Z)"), (AL, FO), (AL, "US-align (TM, longer)"), (FO, "DaliLite (Z)"), (SE, "LoL-align (bits)"), (SE, "LoL-align (bits)" + " + one hop"), (SE, "GTalign (TM, longer)"), (SE, "GTalign (TM, longer)" + " + one hop"), (AL, "LoL-align (bits)"), ("LoL-align (bits)", FO), ("LoL-align (bits)", "Foldseek iterative (bits)"), ("LoL-align (bits)", "DaliLite (Z)"), ("LoL-align (bits)", "GTalign (TM, longer)")]
nx = X.max() + 1; hxh = X[I][hard]; xi, xj = X[I][neg], X[J][neg]; sp = {p: [] for p in pairs}; fp = {}
for s in range(100):
    A = np.zeros(nx, bool); A[rng.permutation(nx)[:nx // 2]] = True; ca, te = A[xi] & A[xj], ~A[xi] & ~A[xj]; th = ~A[hxh]; q = {}
    for k in {k for p in pairs for k in p}: v = V[k]; vn = v[neg]; t = max(thr(vn[ca]), -1e9); q[k] = (v[hard][th] > t).mean(); fp.setdefault(k, []).append((vn[te] > t).mean())
    for p in pairs: sp[p].append(q[p[0]] - q[p[1]])
rows = []
for (a, b) in pairs:
    for al in (.005, .01):
        d = R[a, al] - R[b, al]; g = res[res.alpha == al].set_index("tool").recall; r = dict(a=a, b=b, alpha=al, diff=g[a] - g[b], lo=np.percentile(d, 2.5), hi=np.percentile(d, 97.5))
        if al == .005: z = np.array(sp[a, b]); r.update(split_median=np.median(z), split_a_wins=(z > 0).mean(), test_fpr_a=np.median(fp[a]), test_fpr_b=np.median(fp[b]))
        rows.append(r)
d = pd.DataFrame(rows); d.to_csv(f"{OUT}/h_diffs.tsv", sep="\t", index=False, float_format="%.4f"); print("\n== 4 differences\n", d.round(3).to_string(index=False))
# 5 novelty
pre = pd.read_csv(f"{PRJ}/data/precutoff_groups.tsv", sep="\t", dtype=str)  # ECOD v296 F99 groups of our domains that had a PDB member before the cut-off
preF, preH = (set(pre.group[pre.level == k]) for k in ("family", "h_group"))
oldH = dom.h_id.isin(preH).values; f0 = dom.f_id.str.endswith(".0").values; oldF = dom.f_id.isin(preF).values & ~f0
dom["pre_H"], dom["pre_F"] = oldH, oldF; print("domains: H new", (~oldH).sum(), "F new or unassigned", (~oldF).sum(), "of them .0", f0.sum())
key = [SE, AL, "Foldseek iterative (bits)", FO, "US-align (TM, longer)", "DaliLite (Z)", "LoL-align (bits)", "GTalign (TM, longer)"]; ST = {"H-group new": ~oldH[I], "H old, both F old": oldH[I] & oldF[I] & oldF[J], "H old, one F new": oldH[I] & (oldF[I] != oldF[J]), "H old, both F new": oldH[I] & ~oldF[I] & ~oldF[J]}
p = f"{H1}/scope_tm.m8"
if os.path.exists(p):
    q = pd.read_csv(p, sep="\t", names=["q", "t", "tm"]); q["q"] = q.q.str.replace(".pdb", "", regex=False); mx = q.groupby("q").tm.max().reindex(ids).fillna(0).values; dom["max_tm_scope40"] = mx; mn = np.maximum(mx[I], mx[J])
    for lo, hi in ((0, .5), (.5, .6), (.6, .7), (.7, .8), (.8, 1.01)): ST[f"closest SCOPe40 TM {lo}-{min(hi, 1)}"] = (mn >= lo) & (mn < hi)
rows = []
for k, s in ST.items():
    s = s & hard; r = dict(stratum=k, pairs=s.sum(), hgroups=len(set(hg[s])))
    for t in key:
        r[t] = ((V[t][s] > max(thr(V[t][neg]), -1e9)).mean()) if s.sum() else np.nan
    if r["hgroups"] >= 5:
        hS = (V[SE][s] > t0).astype(float) - (V[FO][s] > thr(V[FO][neg])); gg = pd.DataFrame(dict(g=hg[s], d=hS)).groupby("g").d.agg(["sum", "count"]).values; w = rng.multinomial(len(gg), np.ones(len(gg)) / len(gg), 2000); z = (w @ gg[:, 0]) / (w @ gg[:, 1]); r["search-FS CI"] = "%.3f..%.3f" % tuple(np.percentile(z, [2.5, 97.5]))
    rows.append(r)
d = pd.DataFrame(rows); d.to_csv(f"{OUT}/h_novelty.tsv", sep="\t", index=False, float_format="%.4f"); print(d.round(3).to_string(index=False))
dom[[c for c in ("h_id", "f_id", "pre_H", "pre_F", "max_tm_scope40") if c in dom]].to_csv(f"{OUT}/h_domain_novelty.tsv", sep="\t")
