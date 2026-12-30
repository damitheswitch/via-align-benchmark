"""(1) Foldseek with the same enlarged and two-member databases as via-align search. (2) Is the lead tied to how many pre-cut-off ECOD domains an H-group has, or only to relatives in the database? Exploratory, 2026-12-28.
Usage: python -I run3.py PROJECT WORK CACHE. Outputs: B2_foldseek_enlarged.tsv, B2_two_member_fair.tsv, B2_two_member_by_precutoff.tsv, B2_precutoff_trend.tsv, h_group_table.tsv"""
import sys, io, subprocess
P, WK, CA = sys.argv[1:4]; O_ = f"{P}/results/confirmation/revision_r1"; s2 = open(f"{O_}/run2.py", encoding="utf8").read()
exec(s2[s2.index("src = open"):s2.index("adj = f")]); i0 = s2.index('E = f"{WK}'); exec(s2[i0:s2.index("z = pre[has]")])
ix = pd.Series(np.arange(n), dom.domain_id); N = c0.sum()
def tomat(q, t, v): a, b = q.map(ix), t.map(ix); assert a.notna().all() and b.notna().all() and np.isfinite(v).all(); M = np.full((n, n), -np.inf); np.maximum.at(M, (a.astype(int), b.astype(int)), v); return np.maximum(M, M.T)[I, J]
def fs(f): t = subprocess.run(["awk", "-F\t", '$2 ~ /^e/ {print $1"\t"$2"\t"$4}', f"{WK}/results/revision_r1/fs/{f}.m8"], capture_output=True, text=True, check=True).stdout; d = pd.read_csv(io.StringIO(t), sep="\t", header=None); assert not d.duplicated([0, 1]).any(); return tomat(d[0], d[1], d[2].to_numpy(float))
def via_(f): d = pd.read_csv(f"{WK}/results/suiteH_b2fix/{f}.tsv", sep="\t", usecols=["query", "target", "score_plus_z"]); d = d[d.target.isin(ix.index) & d["query"].isin(ix.index)]; return tomat(d["query"], d.target, d.score_plus_z.to_numpy(float))
V = {"search, holdout only": via_("all"), "search, enlarged": via_("big_b200"), "Foldseek iterative 0, holdout only": T["Foldseek iterative 0 (bits)"](), "Foldseek iterative 0, holdout only, rerun": fs("check_it0"), "Foldseek iterative 0, enlarged": fs("big_it0"), "Foldseek iterative 3, holdout only": T["Foldseek iterative 3 (bits)"](), "Foldseek iterative 3, enlarged": fs("big_it3")}
W1 = np.random.default_rng(0).multinomial(len(has), np.ones(len(has)) / len(has), 2000); rows = []
for f in (.001, .0025):
    r = {k: np.bincount(g, v[hard] > cut(v[neg], f), minlength=nh)[has] for k, v in V.items()}; c = c0[has]; b = r["search, enlarged"]
    for k, x in r.items(): z = (W1 @ (b - x)) / (W1 @ c); y = W1 @ ((b - x) / c) / len(has); rows.append(dict(run=k, fpr=f, realised=(V[k][neg] > cut(V[k][neg], f)).mean(), pooled=x.sum() / N, enlarged_search_minus=(b - x).sum() / N, lo=np.percentile(z, 2.5), hi=np.percentile(z, 97.5), group_mean=(x / c).mean(), gm_minus=((b - x) / c).mean(), gm_lo=np.percentile(y, 2.5), gm_hi=np.percentile(y, 97.5)))
w = lambda rows, name: (pd.DataFrame(rows).to_csv(f"{O_}/{name}.tsv", sep="\t", index=False, float_format="%.5f"), print("\n" + name), print(pd.DataFrame(rows).round(3).to_string()))
w(rows, "B2_foldseek_enlarged"); del V
tm = pd.read_csv(f"{WK}/results/suiteH_b2fix/two_members.tsv", sep="\t"); acc = {}; L = {t: T[t]() for t in T if t != SE}
def cs(v): k = int(.005 * len(v)); return max(np.partition(v, len(v) - 1 - k)[len(v) - 1 - k], -1e9)
for r in range(1, 21):
    A = dom.domain_file.isin(tm.file[tm.r == r]).to_numpy(); sel = A[I] & A[J]; hs = hard & sel
    for k, v in {"search": via_(f"two_r{r}"), "Foldseek iterative 0, same databases": fs(f"two_it0_{r}"), **L}.items(): acc.setdefault(k, []).append(pd.Series((v[hs] > cs(v[neg & sel])).astype(float), index=H[I][hs]))
M = pd.DataFrame({k: pd.concat(x).groupby(level=0).mean() for k, x in acc.items()}); assert (M.index.to_numpy() == has).all()
def tab(M, lab, x): u = np.random.default_rng(0).multinomial(len(M), np.ones(len(M)) / len(M), 5000) / len(M); return [dict(**x, groups=len(M), tool=k, recall=M[k].mean(), search_minus=(M.search - M[k]).mean(), lo=np.percentile(u @ (M.search - M[k]).to_numpy(), 2.5), hi=np.percentile(u @ (M.search - M[k]).to_numpy(), 97.5)) for k in M]
w(tab(M, "", {}), "B2_two_member_fair"); z = pre[has]; q = np.quantile(z, [0, .25, .5, .75, 1]); rows = []
for i in range(4): k = (z >= q[i]) & ((z < q[i + 1]) | (i == 3)); rows += tab(M[k], "", dict(quarter=i + 1, pre_domains=f"{int(z[k].min())}-{int(z[k].max())}"))
w(rows, "B2_two_member_by_precutoff")
full = {t: np.bincount(g, v[hard] > cut(v[neg], .005), minlength=nh)[has] / c0[has] for t, v in {SE: T[SE](), **L}.items()}
rk = lambda x: pd.Series(x).rank().to_numpy(); sp = lambda a, b: np.corrcoef(rk(a), rk(b))[0, 1]
def part(a, b, c): a, b, c = rk(a), rk(b), rk(c); res = lambda y: y - np.polyval(np.polyfit(c, y, 1), c); return np.corrcoef(res(a), res(b))[0, 1]
rng = np.random.default_rng(0); B = rng.integers(0, len(has), (2000, len(has))); rows = []
for t in L:
    for lab, d in (("full database", full[SE] - full[t]), ("two-member databases", (M.search - M[t]).to_numpy())):
        for nm, fn in (("spearman", lambda k: sp(d[k], z[k])), ("partial, given hard pairs in group", lambda k: part(d[k], z[k], c0[has][k]))):
            b = [fn(k) for k in B]; rows.append(dict(rival=t, test=lab, stat=nm, r=fn(np.arange(len(has))), lo=np.percentile(b, 2.5), hi=np.percentile(b, 97.5)))
w(rows, "B2_precutoff_trend")
pd.DataFrame(dict(h_id=hn[has], pre_cutoff_domains=z.astype(int), hard_pairs=c0[has], **{f"recall {t}": full[t] for t in full}, **{f"two-member {k}": M[k].to_numpy() for k in M})).to_csv(f"{O_}/h_group_table.tsv", sep="\t", index=False, float_format="%.4f")
