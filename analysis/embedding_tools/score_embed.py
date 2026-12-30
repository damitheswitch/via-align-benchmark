"""Scores the embedding tools on the main holdout with the loaders, pairs, thresholds and H-group draws of scripts/headline_tables.py (see PROTOCOL.md).
Usage: python -I score_embed.py PROJECT WORK_VIEW EMBED_FOLDER OUT_FOLDER main|assigned|groups      EMBED_FOLDER holds ids.txt and <tool>.npy (n x n, row = query, nan = not reported)
Stops if an old tool does not reproduce its published recall, if ids differ, or if a score is not a finite number."""
import sys, os
from concurrent.futures import ThreadPoolExecutor
P, W, EM, OUT, MODE = sys.argv[1:6]; os.environ["BENCH_WORK"] = W
src = open(f"{P}/scripts/headline_tables.py", encoding="utf8").read(); src = src[:src.index("fin=lambda")].replace("HERE=pathlib.Path(__file__).resolve().parent;", "")
sys.argv = ["x", "b2fix"]; exec(src)
S = "via-align search"; NEW = ["TM-Vec", "FoldExplorer", "Progres", "pLM-BLAST"]; REP = {}
def usm(): d = pd.read_csv(O + "/us.tsv", sep="\t", header=None, comment="#", usecols=[0, 1, 2, 3]); assert len(d) == n * n; d["s"] = d[[2, 3]].mean(axis=1); return d[[0, 1, "s"]]
def emb(k):
    order = [x.strip() for x in open(f"{EM}/ids.txt")]; assert order == list(ids), "id order differs"
    M = np.load(f"{EM}/{k}.npy").astype(float); assert M.shape == (n, n), k; assert not np.isinf(M).any(), k
    a, b = M[I, J], M[J, I]; na, nb = np.isnan(a), np.isnan(b); v = np.where(na, b, np.where(nb, a, (a + b) / 2)); miss = na & nb
    if k != "pLM-BLAST": assert not miss.any() and np.allclose(a, b, atol=1e-4), k
    REP[k] = dict(pairs_not_reported=int(miss.sum()), hard_not_reported=int((miss & hard).sum()), one_direction_only=int((na ^ nb).sum())); return np.where(miss, -np.inf, v)
L = {S: lambda: mat(via(nat, "score_plus_z")), "via-align aligner": lambda: mat(via(O + "/via_exh.tsv", "z"), none=("-",)), "LoL-align mode 0": lambda: mat(m8(lol, 3)), "Foldseek": lambda: mat(m8(O + "/fs_exh.m8", 3)), "US-align (mean TM)": lambda: mat(usm())}
L |= {k: (lambda k=k: emb(k)) for k in NEW if os.path.exists(f"{EM}/{k}.npy")}
with ThreadPoolExecutor(6) as ex: V = dict(zip(L, ex.map(lambda f: f(), L.values())))
print("tools", list(V)); print("not reported", REP); NEW = [k for k in NEW if k in V]
CHECK = {S: 64.49, "via-align aligner": 34.88, "LoL-align mode 0": 44.38, "Foldseek": 38.12, "US-align (mean TM)": 40.59}  # pooled recall at 0.5% FPR, from samechain.tsv
if MODE in ("main", "assigned"):
    zero = dom.f_id.str.endswith(".0").to_numpy(); keep = ~(zero[I] | zero[J]) if MODE == "assigned" else np.ones(len(I), bool)
    FP = (.001, .005, .01); B = 1000; Wt = np.random.default_rng(0).multinomial(nh, np.ones(nh) / nh, B).astype(float)
    hd, ng = hard & keep, neg & keep; g = H[I][hd]; c0 = np.bincount(g, minlength=nh); hh = c0 > 0; ga, gb = H[I][ng], H[J][ng]; nn = int(ng.sum()); KK = int(.09 * nn)
    pr = np.bincount(ga * nh + gb); w0 = np.flatnonzero(pr); tot = np.concatenate([(w[:, w0 // nh] * w[:, w0 % nh]) @ pr[w0] for w in np.array_split(Wt, 20)])
    def one(v):  # as in scripts/sensitivity/mean_tm.py
        vn, vh = v[ng], v[hd]; top = np.argpartition(-vn, KK)[:KK]; top = top[np.argsort(-vn[top], kind="stable")]; vt = vn[top]; a, b = ga[top], gb[top]; P_, Q = {}, {}
        o = np.argsort(vh, kind="stable"); sv, sg = vh[o], g[o]; pg = lambda y: np.bincount(sg[np.searchsorted(sv, y, side="right"):], minlength=nh) / np.maximum(c0, 1)
        for f in FP: r = pg(max(vt[int(f * nn)], -1e9)); P_[f] = ((c0 @ r) / c0.sum(), r[hh].mean()); Q[f] = np.empty((B, 2))
        for i, w in enumerate(Wt):
            cs = np.cumsum(w[a] * w[b])
            for f in FP: r = pg(max(vt[min(np.searchsorted(cs, f * tot[i], side="right"), KK - 1)], -1e9)); Q[f][i] = ((w * c0) @ r) / (w @ c0), ((w * hh) @ r) / (w @ hh)
        return P_, Q
    with ThreadPoolExecutor(6) as ex: Z = dict(zip(V, ex.map(one, V.values())))
    if MODE == "main":
        for k, x in CHECK.items(): assert abs(100 * Z[k][0][.005][0] - x) < .02, (k, Z[k][0][.005], x)
        print("published recalls reproduced")
    rows = []
    for f in FP:
        for j, m in enumerate(("pooled", "group mean")):
            for k, (P_, Q) in Z.items(): d = Z[S][1][f][:, j] - Q[f][:, j]; rows.append(dict(fpr=f, measure=m, tool=k, recall=100 * P_[f][j], search_lead=100 * (Z[S][0][f][j] - P_[f][j]), lo=100 * np.percentile(d, 2.5), hi=100 * np.percentile(d, 97.5)))
    D = pd.DataFrame(rows); D.to_csv(f"{OUT}/recall_{MODE}.tsv", sep="\t", index=False, float_format="%.3f"); print(MODE, "hard", int(hd.sum()), "neg", nn); print(D.round(1).to_string(index=False))
else:
    HD = R + "suiteH_b2fix/"; tm = pd.read_csv(HD + "two_members.tsv", sep="\t"); f2i = {f: i for i, f in enumerate(dom.domain_file)}
    cut = lambda v, a: max(np.partition(v, len(v) - 1 - int(a * len(v)))[len(v) - 1 - int(a * len(v))], -1e9); size = np.bincount(H[I][hard], minlength=nh); acc = {}; S2 = S + ", two-member database"
    def one(r):
        A = np.zeros(n, bool); A[[f2i[f] for f in tm.file[tm.r == r]]] = True; sel = A[I] & A[J]; hs, ns = hard & sel, neg & sel
        return {k: pd.Series((v[hs] > cut(v[ns], .005)).astype(float), index=H[I][hs]) for k, v in {S2: mat(via(f"{HD}two_r{r}.tsv", "score_plus_z")), **V}.items()}
    with ThreadPoolExecutor(6) as ex:
        for o in ex.map(one, range(1, 21)):
            for k, s_ in o.items(): acc.setdefault(k, []).append(s_)
    M = pd.DataFrame({k: pd.concat(x).groupby(level=0).mean() for k, x in acc.items()}); z = size[M.index]; assert abs(100 * M[S2].mean() - 66.7) < .06 and abs(100 * M["Foldseek"].mean() - 53.5) < .06
    small, big = np.flatnonzero(z <= 5), np.flatnonzero(z > 5); assert (len(small), len(big)) == (106, 71); rng = np.random.default_rng(0); ds, db = small[rng.integers(0, len(small), (5000, len(small)))], big[rng.integers(0, len(big), (5000, len(big)))]
    print("two-member recall, group mean:", (100 * M.mean()).round(1).to_dict()); rows = []; q = lambda x: (100 * np.percentile(x, 2.5), 100 * np.percentile(x, 97.5))
    for a in [S2] + NEW + ["via-align aligner"]:
        for b in ([k for k in M if k not in (S, S2)] if a == S2 else ["Foldseek", "US-align (mean TM)", "LoL-align mode 0"]):
            if a == b: continue
            x = (M[a] - M[b]).to_numpy(); s1, b1 = x[ds].mean(1), x[db].mean(1); l = q(s1) + q(b1) + q(b1 - s1)
            rows.append(dict(tool=a, over=b, small=100 * x[small].mean(), small_lo=l[0], small_hi=l[1], large=100 * x[big].mean(), large_lo=l[2], large_hi=l[3], change=100 * (x[big].mean() - x[small].mean()), change_lo=l[4], change_hi=l[5]))
    D = pd.DataFrame(rows); D.to_csv(f"{OUT}/group_size.tsv", sep="\t", index=False, float_format="%.3f"); print(D.round(1).to_string(index=False)); (100 * M).assign(hard_pairs=z).to_csv(f"{OUT}/two_member_per_group.tsv", sep="\t", index_label="h_index", float_format="%.3f")
