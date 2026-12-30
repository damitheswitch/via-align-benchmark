"""Extra tables for the 2026-12-28 revision, from stored scores only (no engine). Exploratory.
Uses the sets, thresholds, draws and pair rules of scripts/sensitivity/b2_audit.py. Usage: python -I run.py PROJECT WORK CACHE drop|curves
drop:   B2_largest_groups.tsv (recall and leads without the 2 and the 4 largest H-groups; the 2-group rows must equal B2_sensitivity.tsv), B2_leave_one_group.tsv
curves: B2_curves.tsv (recall from 0.01 to 1% FPR, both measures, search with its print cut-off lowered), B2_group_size.tsv"""
import sys, os
P, WK, CA, MODE = sys.argv[1:5]; O_ = f"{P}/results/confirmation/revision_r1"; SENS = f"{P}/results_v1/sensitivity"
src = open(f"{P}/scripts/sensitivity/b2_audit.py", encoding="utf8").read(); src = src[:src.index("ST = {k: setup")]; sys.argv = ["x", WK, "b2fix", CA, SENS, "4"]; exec(src)
mean2 = lambda t: (ld(t, "TM1") + ld(t, "TM2")) / 2
T = {k: T[k] for k in ("VIA search (score+Z)", "VIA aligner (Z)", "Foldseek (bits)", "Foldseek iterative 0 (bits)", "Foldseek iterative 3 (bits)", "Foldseek TM mode (mean TM, weaker direction)", "LoL-align mode 0 (bits)", "LoL-align mode 1 (bits)", "Reseek 3.01 (-log10 P)", "DaliLite (Z)")}
T |= {"US-align (mean TM)": lambda: pairs(mean2("us")), "GTalign (mean TM)": lambda: pairs(mean2("gt_main"))}
pub = pd.read_csv(f"{SENS}/B2_sensitivity.tsv", sep="\t"); pub = pub[(pub.resampled == "H-groups") & (pub.fpr_target == .005)].set_index(["set", "measure", "tool"])
mt = pd.read_csv(f"{SENS}/B2_mean_tm.tsv", sep="\t"); mt = mt[mt.fpr == .005].set_index(["pairs", "measure", "tool"]); SE, AL = REF; big = ["11.1", "109.4", "1.1", "2004.1"]
if MODE == "drop":
    FP = (.001, .005, .01); N2, N4 = "without H-groups 11.1 and 109.4", "without the 4 largest H-groups"; ST = {N2: setup(np.isin(hid, big[:2])), N4: setup(np.isin(hid, big))}
    for S in ST.values(): del S["boot"]["X"]
    with get_context("fork").Pool(4) as p: R = dict(p.imap_unordered(one, T, chunksize=1))
    rows = []
    for sn, S in ST.items():
        for q, f in enumerate(FP):
            for m, mn_ in enumerate(("pooled", "group mean")):
                for t in T:
                    r = dict(set=sn, domains=int((~np.isin(hid, big[:2 if sn == N2 else 4])).sum()), hard_pairs=int(S["hard"].sum()), h_groups=int(S["hh"].sum()), fpr=f, measure=mn_, tool=t, recall=R[t][sn, "P", f][m])
                    for z, c in zip(REF, ("search_minus", "aligner_minus")): d = R[z][sn, "QH"][q, :, m] - R[t][sn, "QH"][q, :, m]; r |= {c: R[z][sn, "P", f][m] - r["recall"], c + "_lo": np.nanpercentile(d, 2.5), c + "_hi": np.nanpercentile(d, 97.5)}
                    rows.append(r)
    D = pd.DataFrame(rows)
    for x in D[(D.set == N2) & (D.fpr == .005)].itertuples():  # must reproduce the published two-group rows
        if "mean TM)" not in x.tool: y = pub.loc[(N2, x.measure, x.tool)]; assert max(abs(x.recall - y.recall), abs(x.search_minus_lo - y.search_minus_lo), abs(x.search_minus_hi - y.search_minus_hi)) < 2e-6, x.tool
        else: assert abs(x.recall - mt.recall[N2, x.measure, x.tool]) < 2e-5, x.tool
    D.to_csv(f"{O_}/B2_largest_groups.tsv", sep="\t", index=False, float_format="%.5f"); print("two-group rows reproduced"); print(D[(D.fpr == .005) & (D.set == N4)].round(3).to_string())
else:
    X, H, Fa = F(xid), F(hid), F(dom.f_id.to_numpy()); hard = (H[I] == H[J]) & (Fa[I] != Fa[J]); neg = X[I] != X[J]; nh = H.max() + 1; g = H[I][hard]; c0 = np.bincount(g, minlength=nh); hh = c0 > 0; nn = int(neg.sum()); G = np.unique(np.round(np.logspace(-4, -2, 61), 6))
    def hop(v):
        m = np.full((n, n), -np.inf, np.float32); m[I, J] = v; m[J, I] = v; o = m.copy()
        for i in range(n):
            k = np.flatnonzero(np.isfinite(m[i]))
            if len(k): o[i] = np.maximum(o[i], np.minimum(m[i, k][:, None], m[k]).max(0))
        return o[I, J].astype(float)
    L = dict(T); L["Foldseek iterative 3 (bits) + one hop"] = lambda: hop(T["Foldseek iterative 3 (bits)"]()); L[SE + " + one hop"] = lambda: hop(T[SE]())
    def cur(t):
        v = L[t](); vn, vh = v[neg], v[hard]; k = int(.0105 * nn); top = np.sort(-np.partition(-vn, k)[:k + 1])[::-1]; out = []
        for f in [*G, .005]: y = max(top[int(f * nn)], -1e9); r = np.bincount(g, vh > y, minlength=nh); out.append((f, r.sum() / c0.sum(), (r[hh] / c0[hh]).mean(), r))
        return t, out
    with get_context("fork").Pool(4) as p: R = dict(p.imap_unordered(cur, L, chunksize=1))
    pd.DataFrame([(t, f, a, b) for t in L for f, a, b, _ in R[t][:-1]], columns="tool fpr pooled group_mean".split()).to_csv(f"{O_}/B2_curves.tsv", sep="\t", index=False, float_format="%.6f")
    A = {t: R[t][-1] for t in T}
    for t in T: y = mt.recall["all", "pooled", t] if "mean TM)" in t and t in mt.index.get_level_values(2) else pub.recall["all", "pooled", t]; assert abs(A[t][1] - y) < 2e-5, t
    print("published recall reproduced"); rows = []; rng = np.random.default_rng(0)
    for lab, lo, hi in (("1-5", 1, 5), ("6-50", 6, 50), ("51-500", 51, 500), (">500", 501, 10**9)):
        k = np.flatnonzero((c0 >= lo) & (c0 <= hi)); w = rng.multinomial(len(k), np.ones(len(k)) / len(k), 5000) / len(k)
        for t in T: d = (A[SE][3][k] - A[t][3][k]) / c0[k]; b = w @ d; rows.append(dict(hard_pairs_in_group=lab, groups=len(k), hard_pairs=int(c0[k].sum()), tool=t, recall=(A[t][3][k] / c0[k]).mean(), search_minus=d.mean(), lo=np.percentile(b, 2.5), hi=np.percentile(b, 97.5)))
    D = pd.DataFrame(rows); D.to_csv(f"{O_}/B2_group_size.tsv", sep="\t", index=False, float_format="%.5f"); print(D.round(3).to_string())
