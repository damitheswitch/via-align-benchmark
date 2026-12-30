"""Suite H, third part (second round of external reviews): via search against one-hop-boosted tools at equal effective FPR; new vs unassigned F-groups.
Cut-off re-estimated in every H-group bootstrap resample (negatives resampled too), as in analyze_suiteH.py.
0.43% is the FPR at which the list of the all-in-one-call run ends, so via search keeps everything it lists there; one hop is tested for search too.
Usage: python -I analyze_suiteH_round2.py PROJECT_DIR WORK_DIR OUT_DIR
"""
import sys, numpy as np, pandas as pd
src = open(f"{sys.argv[1]}/scripts/holdout_tables/h.py").read(); exec(src[:src.index("base = S[SE][I, J]")]); d = src.index("def hop(m):"); exec(src[d:src.index('for k in ("mm", "mmprof")')])
IT = "Foldseek iterative (bits)"; TM = "Foldseek TM mode (TM, longer)"; US = "US-align (TM, longer)"; DA = "DaliLite (Z)"; keep = [SE, FO, IT, TM, AL, US, DA, "LoL-align (bits)", "GTalign (TM, longer)"]; V = {k: V[k] for k in V if k.replace(" + one hop", "") in keep}
nh = H.max() + 1; hx = np.zeros(nh, int); hx[H] = X; hn = np.bincount(H, minlength=nh); hh = hg[hard]; hi, hj = H[I][neg], H[J][neg]; B = 1000; WT = rng.multinomial(nh, np.ones(nh) / nh, B).astype(np.float32); tot = []
for w in WT: a = w * hn; tot.append((a.sum() ** 2 - (np.bincount(hx, a) ** 2).sum()) / 2)
end = np.isfinite(V[SE][neg]).mean(); AS = {"0.25%": .0025, "search list end (%.3f%%)" % (100 * end): end}; Q, P0, fp = {}, {}, {}
for k, v in V.items():
    vn = v[neg]; K = int(.05 * len(vn)); top = np.argpartition(-vn, K)[:K]; top = top[np.argsort(-vn[top], kind="stable")]; vt, a, b = vn[top], hi[top], hj[top]; o = np.argsort(v[hard]); vh, gh = v[hard][o], hh[o]
    CS = [np.cumsum(w[a] * w[b]) for w in WT]
    for n0, al in AS.items():
        q = []
        for w, T, cs in zip(WT, tot, CS): t = max(vt[min(np.searchsorted(cs, al * T, side="right"), K - 1)], -1e9); wh = w[gh]; q.append(wh[np.searchsorted(vh, t, side="right"):].sum() / wh.sum())
        t = max(thr(vn, al), -1e9); Q[k, n0] = np.array(q); P0[k, n0] = (v[hard] > t).mean(); fp[k, n0] = (vn > t).mean()
rows = []
for n0 in AS:
    for k in V: z = Q[SE, n0] - Q[k, n0]; rows.append(dict(at=n0, tool=k, recall=P0[k, n0], eff_fpr=fp[k, n0], search_minus=P0[SE, n0] - P0[k, n0], lo=np.percentile(z, 2.5), hi=np.percentile(z, 97.5)))
r = pd.DataFrame(rows); r.to_csv(f"{OUT}/h_matched_onehop.tsv", sep="\t", index=False, float_format="%.5f"); print(r.round(4).to_string(index=False))
nov = pd.read_csv(f"{OUT}/h_domain_novelty.tsv", sep="\t", dtype=str).set_index("domain_id").reindex(ids); un = nov.f_id.str.endswith(".0").values; old = (nov.pre_F == "True").values; new = ~old & ~un
print("domains: known", old.sum(), "new, assigned", new.sum(), "unassigned", un.sum()); st = np.where(old, 0, np.where(new, 1, 2)); lo_, hi_ = np.minimum(st[I], st[J]), np.maximum(st[I], st[J]); nm = ["known", "new", "unassigned"]; rows = []
for x in range(3):
    for y in range(x, 3):
        s = hard & (lo_ == x) & (hi_ == y)
        if not s.any(): continue
        row = dict(pair=f"{nm[x]} + {nm[y]}", pairs=s.sum(), hgroups=len(set(hg[s])))
        hit = {k: V[k][s] > max(thr(V[k][neg], .005), -1e9) for k in keep}; row.update({k: h.mean() for k, h in hit.items()})
        g = pd.DataFrame(dict(g=hg[s], d=hit[SE].astype(float) - hit[FO])).groupby("g").d.agg(["sum", "count"]).values
        if len(g) >= 5: w = rng.multinomial(len(g), np.ones(len(g)) / len(g), 4000); z = (w @ g[:, 0]) / (w @ g[:, 1]); row["search-FS CI"] = "%.3f..%.3f" % tuple(np.percentile(z, [2.5, 97.5]))
        rows.append(row)
r = pd.DataFrame(rows); r.to_csv(f"{OUT}/h_novelty_split.tsv", sep="\t", index=False, float_format="%.4f"); print(r.round(3).to_string(index=False))