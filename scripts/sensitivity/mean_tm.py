"""US-align and GTalign ranked by the mean of the two TM-scores (as Foldseek TM mode is) instead of the TM-score of the longer chain; the ROC-AUC of every score with the search list run to --min-score -20.
Loaders, pairs, thresholds and bootstrap draws are those of headline_tables.py. Usage: python -I mean_tm.py VIEW_FOLDER b2fix|bfix OUT_FOLDER    (VIEW_FOLDER: LoL-align mode 0 and the main settings)
In the tables a lead is the recall of via search, or of the via aligner, minus that of the row.
Outputs: <set>_mean_tm.tsv, <set>_auc.tsv, and for B2 also B2_two_members_mean_tm.tsv and B2_directed_mean_tm.tsv (rules of holdout_tables/matched.py and round3.py)."""
import os, sys, pathlib; HERE = pathlib.Path(__file__).resolve().parent; W, SET, OUT = sys.argv[1:4]; os.environ["BENCH_WORK"] = W
src = open(HERE.parent / "headline_tables.py", encoding="utf8").read(); src = src[:src.index("fin=lambda")].replace("HERE=pathlib.Path(__file__).resolve().parent;", ""); sys.argv = ["x", SET]; exec(src)
from concurrent.futures import ThreadPoolExecutor
from scipy.stats import rankdata
def gtm(): d = pd.concat([pd.read_csv(x, sep="\t") for x in sorted(glob.glob(f"{R}/gt_{s}/part/main_b*.tsv"))]); assert len(d) == n * n; d["s"] = d[["tm_query", "tm_target"]].mean(axis=1); return d[["query", "target", "s"]]
def usm(): d = pd.read_csv(O + "/us.tsv", sep="\t", header=None, comment="#", usecols=[0, 1, 2, 3]); assert len(d) == n * n; d["s"] = d[[2, 3]].mean(axis=1); return d[[0, 1, "s"]]
S1, S2, AL, UM, GM = "via search (score+z), print cut-off lowered", "via search (score+z)", "via aligner (Z)", "US-align (mean TM)", "GTalign (mean TM)"
V = {S1: mat(via(nat, "score_plus_z")), S2: mat(via(O + "/via_allvsall.tsv", "score_plus_z")), AL: mat(via(O + "/via_exh.tsv", "z"), none=("-",)), UM: mat(usm()), GM: mat(gtm()), "US-align (TM, longer)": mat(us(min)), "GTalign (TM, longer)": mat(gt("main")),
     "Foldseek TM mode (mean TM)": mat(m8(O + "/fs_tm.m8", 2), "min"), "LoL-align mode 0 (bits)": mat(m8(lol, 3)), "LoL-align mode 0 (pre-specified score)": mat(m8(lol, 2)), "Foldseek (bits)": mat(m8(O + "/fs_exh.m8", 3)), "Foldseek iterative 0 (bits)": mat(m8(O + "/fs_iter.m8", 3))}
def auc(v): r = rankdata(np.concatenate([v[hard], v[neg]])); k = int(hard.sum()); return (r[:k].sum() - k * (k + 1) / 2) / k / int(neg.sum())
with ThreadPoolExecutor(4) as ex: a = list(ex.map(auc, V.values()))
name = "B2" if s == "b2fix" else "B"; pd.DataFrame(dict(tool=list(V), auc=a)).to_csv(f"{OUT}/{name}_auc.tsv", sep="\t", index=False, float_format="%.4f"); print(dict(zip(V, np.round(a, 4))))
def hop(v):  # as in headline_tables.py
    m = np.full((n, n), -np.inf, np.float32); m[I, J] = v; m[J, I] = v; o = m.copy()
    for i in range(n):
        k = np.flatnonzero(np.isfinite(m[i]))
        if len(k): o[i] = np.maximum(o[i], np.minimum(m[i, k][:, None], m[k]).max(0))
    return o[I, J].astype(float)
if s == "b2fix":  # the two places where headline_tables.py is not used: databases with at most two members per H-group, and one query at a time
    HD = R + "suiteH_b2fix/"; both = lambda v: (lambda m: (m.__setitem__((I, J), v), m.__setitem__((J, I), v), m)[2])(np.full((n, n), -np.inf)); cut = lambda v, a: max(np.partition(v, len(v) - 1 - int(a * len(v)))[len(v) - 1 - int(a * len(v))], -1e9)
    tm = pd.read_csv(HD + "two_members.tsv", sep="\t"); f2i = {f: i for i, f in enumerate(dom.domain_file)}; acc = {}
    for r in range(1, 21):
        A = np.zeros(n, bool); A[[f2i[f] for f in tm.file[tm.r == r]]] = True; sel = A[I] & A[J]; hs = hard & sel
        for k, v in {"search, no third relative": mat(via(f"{HD}two_r{r}.tsv", "score_plus_z")), **{k: V[k] for k in V if not k.startswith("via search")}}.items(): acc.setdefault(k, []).append(pd.Series((v[hs] > cut(v[neg & sel], .005)).astype(float), index=H[I][hs]))
    M = pd.DataFrame({k: pd.concat(x).groupby(level=0).mean() for k, x in acc.items()}); ref = M["search, no third relative"]; w = np.random.default_rng(0).multinomial(len(M), np.ones(len(M)) / len(M), 5000) / len(M)
    T2 = pd.DataFrame([dict(tool=k, recall=M[k].mean(), search_lead=(ref - M[k]).mean(), lo=np.percentile(w @ (ref - M[k]).values, 2.5), hi=np.percentile(w @ (ref - M[k]).values, 97.5)) for k in M]); T2.to_csv(f"{OUT}/B2_two_members_mean_tm.tsv", sep="\t", index=False, float_format="%.4f"); print(T2.round(4).to_string())
    HM = (H[:, None] == H) & (F[:, None] != F); NM_ = X[:, None] != X; qs = np.flatnonzero(HM.any(1)); gi = np.unique(H[qs], return_inverse=True)[1]; W0 = np.random.default_rng(0).multinomial(gi.max() + 1, np.ones(gi.max() + 1) / (gi.max() + 1), 2000); gc = np.bincount(gi); per = {}
    d = pd.read_csv(HD + "single.tsv", sep="\t"); sg = np.full((n, n), -np.inf); np.maximum.at(sg, (ix(d["query"]).astype(int), ix(d.target).astype(int)), d.score_plus_z.to_numpy(float)); np.fill_diagonal(sg, -np.inf)
    for k, m in {S2: sg, **{k + ", better direction": both(V[k]) for k in (UM, GM, "US-align (TM, longer)", "GTalign (TM, longer)")}, "Foldseek TM mode (mean TM), weaker direction": both(V["Foldseek TM mode (mean TM)"])}.items():
        t = cut(m[NM_], .0025); hit = m > t; u = np.where(HM | NM_, m, -np.inf)[qs]; o = np.argsort(-u, 1, kind="stable")[:, :5]; ok = np.take_along_axis(HM[qs], o, 1) & np.isfinite(np.take_along_axis(u, o, 1)); nq = HM[qs].sum(1); ff = np.where(NM_[qs], m[qs], -np.inf).max(1)
        per[k] = ((hit & HM).sum(1)[qs] / nq, ok[:, 0].astype(float), hit[NM_].mean(), (hit & NM_).sum(1).mean(), ((m[qs] > ff[:, None]) & HM[qs]).sum(1) / nq, ok.sum(1) / np.minimum(5, nq))
    rows = []
    for k, (rq, t1, fp, fq, bf, t5) in per.items(): z = (W0 @ np.bincount(gi, per[S2][0] - rq)) / (W0 @ gc); rows.append(dict(tool=k, fpr=fp, per_query=rq.mean(), search_lead=(per[S2][0] - rq).mean(), lo=np.percentile(z, 2.5), hi=np.percentile(z, 97.5), per_query_groupmean=(np.bincount(gi, rq) / gc).mean(), top1=t1.mean(), false_hits_per_query=fq, before_first_fp=bf.mean(), top5=t5.mean()))
    D1 = pd.DataFrame(rows); D1.to_csv(f"{OUT}/B2_directed_mean_tm.tsv", sep="\t", index=False, float_format="%.5f"); print(D1.round(4).to_string())
V = {k: v for k, v in V.items() if "pre-specified" not in k and not (k.startswith("Foldseek (") or "iterative" in k)}
if s == "b2fix": V |= {k + " + one hop": hop(V[k]) for k in (UM, GM)}
zero = dom.f_id.str.endswith(".0").to_numpy(); FP = (.001, .0025, .00434, .005, .01); B = 1000; rows = []
Wt = np.random.default_rng(0).multinomial(nh, np.ones(nh) / nh, B).astype(float)
two_big = dom.h_id.isin(["11.1", "109.4"]).to_numpy(); SETS = {"all": zero & False, "assigned families only": zero}
if s == "b2fix": SETS |= {"without H-groups 11.1 and 109.4": two_big, "assigned only, without 11.1 and 109.4": zero | two_big, "without 49 problem files": dom.domain_id.isin(pd.read_csv(HERE.parents[1] / "results_v1/sensitivity/excluded_domains.tsv", sep="\t").domain_id).to_numpy()}; assert SETS["without 49 problem files"].sum() == 49
for what, out in SETS.items():
    keep = ~(out[I] | out[J])
    hd, ng = hard & keep, neg & keep; g = H[I][hd]; c0 = np.bincount(g, minlength=nh); hh = c0 > 0; ga, gb = H[I][ng], H[J][ng]; nn = int(ng.sum()); KK = int(.09 * nn)
    pr = np.bincount(ga * nh + gb); w0 = np.flatnonzero(pr); tot = np.concatenate([(w[:, w0 // nh] * w[:, w0 % nh]) @ pr[w0] for w in np.array_split(Wt, 20)])
    def one(v):
        vn, vh = v[ng], v[hd]; top = np.argpartition(-vn, KK)[:KK]; top = top[np.argsort(-vn[top], kind="stable")]; vt = vn[top]; a, b = ga[top], gb[top]; P, Q = {}, {}
        o = np.argsort(vh, kind="stable"); sv, sg = vh[o], g[o]
        def pg(y): return np.bincount(sg[np.searchsorted(sv, y, side="right"):], minlength=nh) / np.maximum(c0, 1)
        for f in FP: r = pg(max(vt[int(f * nn)], -1e9)); P[f] = ((c0 @ r) / c0.sum(), r[hh].mean()); Q[f] = np.empty((B, 2))
        for i, w in enumerate(Wt):
            cs = np.cumsum(w[a] * w[b])
            for f in FP: r = pg(max(vt[min(np.searchsorted(cs, f * tot[i], side="right"), KK - 1)], -1e9)); Q[f][i] = ((w * c0) @ r) / (w @ c0), ((w * hh) @ r) / (w @ hh)
        return P, Q
    with ThreadPoolExecutor(5) as ex: Z = dict(zip(V, ex.map(one, V.values())))
    for f in FP:
        se = S2 if f <= .00434 else S1  # the default list ends at 0.434%
        for j, m in enumerate(("pooled", "group mean")):
            for k, (P, Q) in Z.items():
                r = dict(pairs=what, fpr=f, measure=m, tool=k, recall=P[f][j])
                for lab, ref in (("search", se), ("aligner", AL)): r |= {f"{lab}_lead": Z[ref][0][f][j] - P[f][j], f"{lab}_lo": np.percentile(Z[ref][1][f][:, j] - Q[f][:, j], 2.5), f"{lab}_hi": np.percentile(Z[ref][1][f][:, j] - Q[f][:, j], 97.5)}
                rows.append(r)
D = pd.DataFrame(rows); D.to_csv(f"{OUT}/{name}_mean_tm.tsv", sep="\t", index=False, float_format="%.5f"); pd.set_option("display.width", 250); D.iloc[:, 4:] *= 100; print(D[D.fpr.isin((.00434, .005))].round(1).to_string(index=False))
