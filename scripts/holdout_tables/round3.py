"""Suite H, fourth part (reviews of the rewritten draft). Everything from stored outputs; no aligner is run.
1 parts    : the search stage's pair score alone, family score, and the aligner on the same candidate pairs, at the FPRs all of them reach
2 robust   : lead of search as a mean over H-groups and without H-group 11.1, cut-off re-estimated in every resample
3 directed : one query per call against the fixed database, no better-of-two-directions; pooled and per-query measures
4 lookalike: calls among negatives that look alike, and among same-X / different-H pairs (uncertain ancestry, left out of the main test)
5 stability: hits kept when the reference cut-off is reused, by strength of the hit
6 thresholds, listed pairs, low-FPR curves; time of the one-hop step
Usage: python -I analyze_suiteH_round3.py PROJECT_DIR WORK_DIR OUT_DIR
"""
import sys, time, numpy as np, pandas as pd
src = open(f"{sys.argv[1]}/scripts/holdout_tables/h.py").read(); exec(src[:src.index("base = S[SE][I, J]")])
IT = "Foldseek iterative (bits)"; TM = "Foldseek TM mode (TM, longer)"; US = "US-align (TM, longer)"; DA = "DaliLite (Z)"; RS = "Reseek (AQ)"; OW, FA, AC = "search stage, pair score only", "search stage, family score", "via aligner on the search candidates"
save = lambda r, f: (pd.DataFrame(r).to_csv(f"{OUT}/{f}.tsv", sep="\t", index=False, float_format="%.5f"), print("\n==", f, "\n", pd.DataFrame(r).round(4).to_string(index=False)))
def hop(m):
    np.fill_diagonal(m := m.copy(), -np.inf); o = m.copy()
    for i in range(n): o[i] = np.maximum(o[i], np.minimum(m[i][:, None], m).max(0))
    return np.maximum(o, o.T)
V = {k: m[I, J] for k, m in S.items()}; tm = {}
for k in (IT, FO, "LoL-align (bits)", "GTalign (TM, longer)"): t0 = time.time(); V[k + " + one hop"] = hop(S[k])[I, J]; tm[k] = time.time() - t0
print("one-hop seconds", tm)
own, fam = load(f"{H1}/cand.tsv", "own")[I, J], load(f"{H1}/cand.tsv", "fam")[I, J]; V[OW], V[FA] = own, fam; V[AC] = np.where(np.isfinite(own), V[AL], -np.inf)
end = np.isfinite(V[SE][neg]).mean(); AS = {"0.25%": .0025, "0.434%": end}; cut = {(k, a): max(thr(v[neg], x), -1e9) for k, v in V.items() for a, x in {**AS, "0.5%": .005, "1%": .01}.items()}
save([dict(tool=k, pairs_listed=np.isfinite(v).mean(), **{f"cutoff_{a}": cut[k, a] for a in ("0.25%", "0.434%", "0.5%", "1%")}, **{f"fpr_{a}": (v[neg] > cut[k, a]).mean() for a in ("0.25%", "0.434%", "0.5%", "1%")}) for k, v in V.items()], "h_thresholds")
# bootstrap, same resamples for all tools and measures
nh = H.max() + 1; hx = np.zeros(nh, int); hx[H] = X; hn = np.bincount(H, minlength=nh); hh = hg[hard]; hi, hj = H[I][neg], H[J][neg]; B = 1000; WT = rng.multinomial(nh, np.ones(nh) / nh, B).astype(np.float32); tot = []
big = H[ids.index(next(d for d in ids if dom.h_id[d] == "11.1"))]; cnt = np.bincount(hh, minlength=nh); has = cnt > 0
for w in WT: a = w * hn; tot.append((a.sum() ** 2 - (np.bincount(hx, a) ** 2).sum()) / 2)
def meas(w, r):  # r = recall per group
    wp = w * cnt; wm = w * has; nb = np.arange(nh) != big; return (wp @ r) / wp.sum(), (wm @ r) / wm.sum(), (wp[nb] @ r[nb]) / wp[nb].sum()
Q, P0 = {}, {}; one = np.ones(nh)
for k, v in V.items():
    vn = v[neg]; K = int(.05 * len(vn)); top = np.argpartition(-vn, K)[:K]; top = top[np.argsort(-vn[top], kind="stable")]; vt, a, b = vn[top], hi[top], hj[top]; vh = v[hard]; q = {x: [] for x in AS}
    pg = lambda t: np.bincount(hh, vh > t, minlength=nh) / np.maximum(cnt, 1)
    for w, T in zip(WT, tot):
        cs = np.cumsum(w[a] * w[b])
        for x, al in AS.items(): q[x].append(meas(w, pg(max(vt[min(np.searchsorted(cs, al * T, side="right"), K - 1)], -1e9))))
    for x in AS: Q[k, x] = np.array(q[x]); P0[k, x] = meas(one, pg(cut[k, x]))
rows = []
for x in AS:
    for k in V:
        for i, nm in enumerate(("pooled", "mean over H-groups", "without H-group 11.1")): z = (Q[SE, x] - Q[k, x])[:, i]; rows.append(dict(at=x, measure=nm, tool=k, recall=P0[k, x][i], search_minus=P0[SE, x][i] - P0[k, x][i], lo=np.percentile(z, 2.5), hi=np.percentile(z, 97.5)))
save(rows, "h_robust"); rows = []
for x in AS:
    for a, b in ((OW, AC), (OW, AL), (OW, FO), (OW, IT), (SE, OW), (AC, AL), (OW, "LoL-align (bits)"), (AC, "LoL-align (bits)"), (SE, "LoL-align (bits)"), (AL, "LoL-align (bits)")): z = (Q[a, x] - Q[b, x])[:, 0]; rows.append(dict(at=x, a=a, b=b, recall_a=P0[a, x][0], recall_b=P0[b, x][0], diff=P0[a, x][0] - P0[b, x][0], lo=np.percentile(z, 2.5), hi=np.percentile(z, 97.5)))
save(rows, "h_parts")
# 3 directed
R2 = f"{W}/results/b2fix"; nm = lambda s: s.astype(str).str.replace(r"^.*/", "", regex=True).str.replace(".pdb", "", regex=False)
def dload(p, col, names=None):  # stops on an unknown id, a pair listed twice and a score that is not a number; "-" is allowed only in rows with 0 aligned residues or for a domain with itself
    d = pd.read_csv(p, sep="\t", names=names, dtype=str, keep_default_na=False).rename(columns={"query": "q", "target": "t"}); a, b = nm(d.q).map(ix), nm(d.t).map(ix); assert a.notna().all() and b.notna().all(), f"{p}: unknown id"
    a, b = a.to_numpy(int), b.to_numpy(int); assert len(np.unique(a * n + b)) == len(d), f"{p}: pair twice"; s, k = d[col].to_numpy(str), a != b; no = k & (s == "-"); assert not no.any() or (d.aligned.to_numpy(str)[no] == "0").all(), f"{p}: odd empty row"
    k &= ~no; v = s[k].astype(float); assert np.isfinite(v).all(), f"{p}: score not finite"; m = np.full((n, n), -np.inf, np.float32); m[a[k], b[k]] = v.astype(np.float32); return m
FS = "q t evalue bits alntmscore prob alnlen qlen tlen".split()
D = {SE: dload(f"{H1}/single.tsv", "score_plus_z"), AL: dload(f"{R2}/via_exh.tsv", "z"), FO: dload(f"{R2}/fs_exh.m8", "bits", FS), IT: dload(f"{R2}/fs_iter.m8", "bits", FS), "US-align (better direction)": S[US], "DaliLite (better direction)": S[DA], "GTalign (better direction)": S["GTalign (TM, longer)"], "LoL-align (bits)": dload(f"{W}/results/b2fix/lol_all.m8", "bits", "q t evalue bits qtm ttm lddt alnlen qlen tlen".split())}
off = ~np.eye(n, dtype=bool); sH, sF, sX = H[:, None] == H, F[:, None] == F, X[:, None] == X; HD, NG = sH & ~sF, ~sX; qs = np.where(HD.any(1))[0]; G = H[qs]; gu, gi = np.unique(G, return_inverse=True); W0 = rng.multinomial(len(gu), np.ones(len(gu)) / len(gu), 2000); gc_ = np.bincount(gi); per = {}
for k, m in D.items():
    vn = m[NG]; t = max(thr(vn, .0025), -1e9); hit = m > t; rq = (hit & HD).sum(1)[qs] / HD.sum(1)[qs]; use = np.where(HD | NG, m, -np.inf); o = np.argsort(-use[qs], 1, kind="stable")[:, :10]; ok = np.take_along_axis(HD[qs], o, 1) & np.isfinite(np.take_along_axis(use[qs], o, 1))
    ff = np.where(NG[qs], m[qs], -np.inf).max(1); r1 = ((m[qs] > ff[:, None]) & HD[qs]).sum(1) / HD[qs].sum(1); per[k] = dict(pooled=(hit & HD).sum() / HD.sum(), per_query=rq, before_first_fp=r1, top1=ok[:, 0].astype(float), top5=ok[:, :5].sum(1) / np.minimum(5, HD[qs].sum(1)), fp_per_query=(hit & NG).sum(1).mean(), fpr=hit[NG].mean())
gm = lambda v: np.bincount(gi, v) / gc_; rows = []
for k, d in per.items():
    r = dict(tool=k, fpr=d["fpr"], false_hits_per_query=d["fp_per_query"], pooled_recall=d["pooled"])
    for c in ("per_query", "before_first_fp", "top1", "top5"):
        r[c] = d[c].mean(); r[c + "_groupmean"] = gm(d[c]).mean()
        if k != SE: z = (W0 @ np.bincount(gi, per[SE][c] - d[c])) / (W0 @ gc_); r[c + "_search_minus"] = "%.3f [%.3f, %.3f]" % ((per[SE][c] - d[c]).mean(), *np.percentile(z, [2.5, 97.5]))
    rows.append(r)
print("queries with a hard relative", len(qs), "groups", len(gu)); save(rows, "h_directed")
# 4 lookalikes
u = V[US]; am = X[I] == X[J]; am &= H[I] != H[J]; rows = []
for nm_, s in (("all negatives", neg), ("negatives, US-align TM >= 0.4", neg & (u >= .4)), ("negatives, US-align TM >= 0.5", neg & (u >= .5)), ("same X-group, different H-group", am)):
    for x in AS: rows.append(dict(at=x, pairs_kind=nm_, pairs=s.sum(), **{k: (V[k][s] > cut[k, x]).mean() for k in (SE, AL, FO, IT, DA, US, "LoL-align (bits)", "GTalign (TM, longer)")}))
save(rows, "h_lookalike")
# 5 stability at the reference cut-off
b0 = V[SE]; rows = []; lv = {"all hits": .0025, "0.1% FPR": .001, "0.01% FPR": .0001}; ct = {a: thr(b0[neg], x) for a, x in lv.items()}; t = ct["all hits"]; RD = {r: load(f"{H1}/{r}.tsv") for r in ("b200_r1", "b20_r1", "single", "big_b200", "block200", "block50")}; A0 = load(f"{H1}/all.tsv"); np.fill_diagonal(A0, -np.inf); o0 = np.argsort(-A0, 1)[:, :10]
for r, m in RD.items():
    v = m[I, J]; np.fill_diagonal(m, -np.inf); o1 = np.argsort(-m, 1)[:, :10]; f0, f1 = np.take_along_axis(A0, o0, 1) > t, np.take_along_axis(m, o1, 1) > t
    j = [len(set(a[x]) & set(b[y])) / len(set(a[x]) | set(b[y])) for a, x, b, y in zip(o0, f0, o1, f1) if x.any() or y.any()]; both = f0[:, 0] & f1[:, 0]
    rows.append(dict(run=r, new_hits_share=((v > t) & ~(b0 > t)).sum() / (v > t).sum(), **{"kept: " + a: (v[b0 > c] > t).mean() for a, c in ct.items()}, top10_overlap=np.mean(j), same_top1=(o0[both, 0] == o1[both, 0]).mean()))
save(rows, "h_stability")
# 6 curves
g = np.unique(np.round(np.logspace(-4, -2, 41), 6)); rows = []
for k in (SE, FO, FO + " + one hop", IT, IT + " + one hop", AL, US, DA, OW, "LoL-align (bits)", "LoL-align (bits)" + " + one hop"):
    sv = np.sort(V[k][neg])[::-1]
    for x in g:
        c = sv[int(x * len(sv))]
        if np.isfinite(c): rows.append(dict(tool=k, fpr=x, recall=(V[k][hard] > c).mean()))
pd.DataFrame(rows).to_csv(f"{OUT}/h_curves.tsv", sep="\t", index=False, float_format="%.5f")