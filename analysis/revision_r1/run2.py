"""Additional checks from stored scores (exploratory, 2026-12-28). Usage: python -I run2.py PROJECT WORK CACHE
B2_precision.tsv: share of true pairs among the calls at each FPR. B2_per_query_cut.tsv: recall per query when every query gets its own cut-off (at most k false hits), which removes any gain from scores being comparable between queries.
B2_group_robust.tsv: effective number of groups, leave-one-group-out range of the pooled lead, group mean over groups with >=5 and >=10 hard pairs, groups won, tied and lost. B2_precutoff_size.tsv: lead by the number of pre-cut-off ECOD domains in the H-group. B2_adjust_off.tsv: search without its third-chain adjustment."""
import sys
P, WK, CA = sys.argv[1:4]; O_ = f"{P}/results/confirmation/revision_r1"
src = open(f"{O_}/run.py", encoding="utf8").read(); a, b = src.index("src = open"), src.index("SE, AL = REF"); SENS = f"{P}/results_v1/sensitivity"; exec(src[a:b] + "SE, AL = REF")  # tools and pair rules of run.py
X, H, Fa = F(xid), F(hid), F(dom.f_id.to_numpy()); hard = (H[I] == H[J]) & (Fa[I] != Fa[J]); neg = X[I] != X[J]; nh = H.max() + 1; g = H[I][hard]; c0 = np.bincount(g, minlength=nh); has = np.flatnonzero(c0); nn = int(neg.sum()); hn = np.array(sorted(set(hid)))
assert (np.unique(hid) == hn).all()
HM = (H[:, None] == H) & (Fa[:, None] != Fa); NM = X[:, None] != X; qs = np.flatnonzero(HM.any(1)); gi = np.unique(H[qs], return_inverse=True)[1]; ng = gi.max() + 1; W0 = np.random.default_rng(0).multinomial(ng, np.ones(ng) / ng, 2000); gc = np.bincount(gi)
cut = lambda v, f: max(np.partition(v, len(v) - 1 - int(f * nn))[len(v) - 1 - int(f * nn)], -1e9)
adj = f"{WK}/results/suiteH_b2fix/"
def lst(f):
    d = pd.read_csv(adj + f, sep="\t", usecols=["query", "target", "score_plus_z"]); K = pd.Series(np.arange(n), dom.domain_id); q, t = K[d["query"]].to_numpy(), K[d.target].to_numpy(); assert np.isfinite(d.score_plus_z).all(); M = np.full((n, n), np.nan); M[q, t] = d.score_plus_z; return pairs(M)
L = {**T, "search, default list, adjustment on": lambda: lst("all.tsv"), "search, default list, adjustment off": lambda: lst("adjoff.tsv")}
def one_(t):
    v = L[t](); vn = v[neg]; r = {f: (np.bincount(g, v[hard] > cut(vn, f), minlength=nh), int((vn > cut(vn, f)).sum())) for f in (.001, .0025, .005, .01)}
    if t not in T: return t, r, None
    M = np.full((n, n), -np.inf); M[I, J] = v; M[J, I] = v; Mq = M[qs]; s = np.sort(np.where(NM[qs], Mq, -np.inf), 1)[:, ::-1]; pq = {}
    for k in (0, 1, 4, 9, 19): c = np.maximum(s[:, k], -1e9)[:, None]; pq[k] = ((Mq > c) & HM[qs]).sum(1) / HM[qs].sum(1)
    return t, r, pq
with get_context("fork").Pool(3) as p: R = {t: (r, q) for t, r, q in p.imap_unordered(one_, L, chunksize=1)}
w = lambda rows, name: (pd.DataFrame(rows).to_csv(f"{O_}/{name}.tsv", sep="\t", index=False, float_format="%.5f"), print("\n" + name), print(pd.DataFrame(rows).round(3).to_string()))
w([dict(tool=t, fpr=f, true_pairs=int(r.sum()), false_pairs=e, precision=r.sum() / (r.sum() + e)) for t in T for f, (r, e) in R[t][0].items() if f in (.001, .005)], "B2_precision")
rows = []
for k in (0, 1, 4, 9, 19):
    for t in T: d = R[SE][1][k] - R[t][1][k]; z = (W0 @ np.bincount(gi, d)) / (W0 @ gc); rows.append(dict(false_hits_allowed=k, tool=t, recall=R[t][1][k].mean(), search_minus=d.mean(), lo=np.percentile(z, 2.5), hi=np.percentile(z, 97.5), group_mean=(np.bincount(gi, R[t][1][k]) / gc).mean()))
w(rows, "B2_per_query_cut")
r = {t: R[t][0][.005][0] for t in T}; N = c0.sum(); rows = []
for t in T:
    if t == SE: continue
    d = (r[SE] - r[t])[has]; loo = (d.sum() - d) / (N - c0[has]); q = d / c0[has]; e = dict(tool=t, effective_groups=N ** 2 / (c0.astype(float) ** 2).sum(), lead=d.sum() / N, loo_min=loo.min(), loo_min_without=hn[has[loo.argmin()]], loo_max=loo.max(), won=int((d > 0).sum()), tied=int((d == 0).sum()), lost=int((d < 0).sum()))
    for m in (5, 10): z = q[c0[has] >= m]; b = np.random.default_rng(0).integers(0, len(z), (5000, len(z))); e |= {f"groups_ge{m}": len(z), f"lead_ge{m}": z.mean(), f"lo_ge{m}": np.percentile(z[b].mean(1), 2.5), f"hi_ge{m}": np.percentile(z[b].mean(1), 97.5)}
    rows.append(e)
w(rows, "B2_group_robust")
E = f"{WK}/data/suiteB/ecod.v296.F99.domains.txt"; ec = pd.read_csv(E, sep="\t", skiprows=4, dtype=str, usecols=["ecod_domain_id", "f_id", "pdb"], quoting=3); post = set(pd.read_csv(f"{WK}/data/suiteB2/post_entries.tsv", sep="\t", dtype=str).iloc[:, 0].str.lower())
ec = ec[ec.pdb.notna() & (ec.pdb.str.len() == 4)]; old = ec[~ec.pdb.str.lower().isin(post)]; cnt = old.f_id.str.split(".").str[:2].str.join(".").value_counts(); pre = cnt.reindex(hn).fillna(0).to_numpy(); assert (pre[has] > 0).all(), hn[has][pre[has] == 0]; print("pre-cut-off F99 domains", len(old), "post", len(ec) - len(old))
z = pre[has]; b = np.quantile(z, [0, .25, .5, .75, 1]); rows = []; rng = np.random.default_rng(0)
for i in range(4):
    k = has[(z >= b[i]) & ((z < b[i + 1]) | (i == 3))]; u = rng.multinomial(len(k), np.ones(len(k)) / len(k), 5000) / len(k)
    for t in T: q = (r[SE] - r[t])[k] / c0[k]; s_ = u @ q; rows.append(dict(quarter=i + 1, pre_domains=f"{int(pre[k].min())}-{int(pre[k].max())}", groups=len(k), hard_pairs=int(c0[k].sum()), tool=t, recall=(r[t][k] / c0[k]).mean(), search_minus=q.mean(), lo=np.percentile(s_, 2.5), hi=np.percentile(s_, 97.5)))
w(rows, "B2_precutoff_size")
w([dict(run=t, fpr=f, pooled=R[t][0][f][0].sum() / N, group_mean=(R[t][0][f][0][has] / c0[has]).mean()) for t in L if t not in T for f in (.001, .0025)], "B2_adjust_off")
