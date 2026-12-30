"""Hard-pair recall of DaliLite, and its difference from the VIA aligner and search, when the rows of the 26 large-coordinate files are replaced by the rerun with moved files.
Same statistics as scripts/analyze_suiteH.py section 4 (same seed; the published interval must come out first). Usage: python -I dali_corrected_effect.py WORK_DIR RERUNS_DIR"""
import sys, re, gzip; import numpy as np, pandas as pd
W, RR = sys.argv[1:]; dom = pd.read_csv(f"{W}/data/b2fix/final/suiteB_domains.tsv", sep="\t", dtype={"x_id": str, "h_id": str, "f_id": str}).sort_values("domain_id"); ids = list(dom.domain_id); n = len(ids); ix = {d: i for i, d in enumerate(ids)}
S = np.load(f"{W}/results/suiteH_b2fix/scores_before_dali_fix.npz"); X, H, F = (pd.factorize(dom[c])[0] for c in ("x_id", "h_id", "f_id")); I, J = np.triu_indices(n, 1); hard = (H[I] == H[J]) & (F[I] != F[J]); neg = X[I] != X[J]
D, AL, SE = "DaliLite (Z)", "via aligner (Z)", "via search (score+z)"
def rows(p):
    d = pd.read_csv(p, sep="\t", dtype=str); d["z"] = pd.to_numeric(d.z.astype(str).str.extract(r"^(\d+\.\d)")[0]); d["a"], d["b"] = (d[c].str.replace(".pdb", "", regex=False).map(ix) for c in ("file1", "file2")); return d.dropna(subset=["a", "b"]).astype({"a": int, "b": int})
new = rows(f"{RR}/dali_corrected_rows.tsv.gz"); big = np.zeros(n, bool); big[[ix[f.strip()[:-4]] for f in open(f"{RR}/large_coordinates/files.tsv").read().split("\n")[1:] if f.strip()]] = True
want = 2 * (big.sum() * (n - big.sum())) + big.sum() * (big.sum() - 1); assert len(new) == want == len(new.drop_duplicates(["a", "b"])), (len(new), want)
m = S[D].copy(); m[big, :] = -np.inf; m[:, big] = -np.inf; g = new.z.notna(); np.maximum.at(m, (new.a[g].values, new.b[g].values), new.z[g].values.astype(np.float32)); m = np.maximum(m, m.T)
V = {SE: S[SE][I, J], AL: S[AL][I, J], D: S[D][I, J], D + " corrected": m[I, J]}
drop = ~(big[I] | big[J])  # sensitivity: leave the 26 domains out for every tool
def thr(v, a): s = np.partition(v, len(v) - 1 - int(a * len(v))); return s[len(v) - 1 - int(a * len(v))]
rng = np.random.default_rng(0); nh = H.max() + 1; hx = np.zeros(nh, int); hx[H] = X; B = 1000; WT = rng.multinomial(nh, np.ones(nh) / nh, B).astype(np.float32); out = []
def stat(sel, tag, hn):
    ng, hd = neg & sel, hard & sel; hh, hi, hj = H[I][hd], H[I][ng], H[J][ng]; tot = []; R = {}; rec = {}
    for w in WT: a = w * hn; tot.append((a.sum() ** 2 - (np.bincount(hx, a) ** 2).sum()) / 2)
    for k, v in V.items():
        vn = v[ng]; K = int(.05 * len(vn)); top = np.argpartition(-vn, K)[:K]; top = top[np.argsort(-vn[top], kind="stable")]; vt, a, b = vn[top], hi[top], hj[top]; o = np.argsort(v[hd]); vh, gh = v[hd][o], hh[o]
        for al in (.005, .01):
            q = []
            for w, T in zip(WT, tot): cs = np.cumsum(w[a] * w[b]); t = max(vt[min(np.searchsorted(cs, al * T, side="right"), K - 1)], -1e9); wh = w[gh]; q.append(wh[np.searchsorted(vh, t, side="right"):].sum() / wh.sum())
            t = max(thr(vn, al), -1e9); R[k, al] = np.array(q); h = v[hd] > t; rec[k, al] = h.mean(); out.append(dict(set=tag, what=k, alpha=al, cutoff=t, value=h.mean(), lo=np.percentile(q, 2.5), hi=np.percentile(q, 97.5), macro=pd.Series(h).groupby(hh).mean().mean()))
    for a in (AL, SE):
        for b in (D, D + " corrected"):
            for al in (.005, .01): d = R[a, al] - R[b, al]; out.append(dict(set=tag, what=f"{a} minus {b}", alpha=al, value=rec[a, al] - rec[b, al], lo=np.percentile(d, 2.5), hi=np.percentile(d, 97.5)))
stat(np.ones(len(I), bool), "all 1,708 domains", np.bincount(H, minlength=nh)); stat(drop, "without the 26 domains", np.bincount(H[~big], minlength=nh))
r = pd.DataFrame(out); r.to_csv(f"{RR}/dali_corrected_effect.tsv", sep="\t", index=False, float_format="%.4f"); print(r.round(4).to_string(index=False))
p = pd.read_csv(f"{sys.argv[2]}/../before_dali_fix/results_recut/suiteH/h_diffs.tsv", sep="\t"); p = p[(p.a == AL) & (p.b == D)].set_index("alpha"); g = r[(r.set == "all 1,708 domains") & (r.what == f"{AL} minus {D}")].set_index("alpha")
ok = all(abs(p.loc[a, c1] - g.loc[a, c2]) < 6e-5 for a in (.005, .01) for c1, c2 in (("diff", "value"), ("lo", "lo"), ("hi", "hi"))); print("published difference and interval reproduced:", ok); sys.exit(not ok)
