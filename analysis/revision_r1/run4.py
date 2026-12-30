"""Is the larger lead in well-known H-groups only a matter of harder pairs? Two-member databases, 0.5% FPR; pairs are put in bins of structural similarity (US-align mean TM) and the better-known half of the 177 groups (more pre-cut-off ECOD domains than the median) is compared with the other half inside each bin. Exploratory, 2026-12-28.
Usage: python -I run4.py PROJECT WORK CACHE. Outputs: B2_similarity_bins.tsv, B2_similarity_adjusted.tsv"""
import sys
P, WK, CA = sys.argv[1:4]; O_ = f"{P}/results/confirmation/revision_r1"; s2 = open(f"{O_}/run2.py", encoding="utf8").read()
exec(s2[s2.index("src = open"):s2.index("adj = f")]); exec(s2[s2.index('E = f"{WK}'):s2.index("z = pre[has]")]); s3 = open(f"{O_}/run3.py", encoding="utf8").read(); ix = pd.Series(np.arange(n), dom.domain_id); N = c0.sum(); exec("\n".join(l for l in s3.splitlines() if l.startswith(("def tomat", "def via_", "def cs("))))
K = {"Foldseek": "Foldseek (bits)", "LoL-align mode 1": "LoL-align mode 1 (bits)", "US-align (mean TM)": "US-align (mean TM)", "VIA aligner": AL}; L = {k: T[t]() for k, t in K.items()}; tmv = L["US-align (mean TM)"]
tm = pd.read_csv(f"{WK}/results/suiteH_b2fix/two_members.tsv", sep="\t"); R = []
for r in range(1, 21):
    A = dom.domain_file.isin(tm.file[tm.r == r]).to_numpy(); sel = A[I] & A[J]; hs = hard & sel; d = dict(h=H[I][hs], tm=tmv[hs])
    for k, v in {"search": via_(f"two_r{r}"), **L}.items(): d[k] = (v[hs] > cs(v[neg & sel])).astype(float)
    R.append(pd.DataFrame(d))
D = pd.concat(R, ignore_index=True); med = np.median(pre[has]); D["known"] = pre[D.h] > med; ed = [0, .35, .45, .55, 1.01]; D["bin"] = np.digitize(D.tm, ed[1:-1]); tl = ["search", *L]; rows = []
for b in range(4):
    for kn in (False, True): x = D[(D.bin == b) & (D.known == kn)]; rows.append(dict(similarity=f"{ed[b]}-{min(ed[b+1],1)}", better_known=kn, draws=len(x), groups=x.h.nunique(), **{t: x.groupby("h")[t].mean().mean() for t in tl}))
B = pd.DataFrame(rows); B.to_csv(f"{O_}/B2_similarity_bins.tsv", sep="\t", index=False, float_format="%.4f"); print(B.round(3).to_string())
# least squares on the draws: outcome ~ better known + smooth function of similarity (cubic) ; 95% intervals from 2,000 H-group resamples
gid = np.unique(D.h, return_inverse=True)[1]; X_ = np.column_stack([np.ones(len(D)), D.known, *[D.tm ** p for p in (1, 2, 3)]]); X0 = X_[:, :2]; ng = gid.max() + 1; rng = np.random.default_rng(0); wb = rng.multinomial(ng, np.ones(ng) / ng, 2000); rows = []
for t in ["search", *L, *[f"search minus {k}" for k in L]]:
    y = D["search"] - D[t[13:]] if t.startswith("search minus") else D[t]
    for lab, Z in (("as it is", X0), ("at equal similarity", X_)):
        XX = np.stack([np.bincount(gid, Z[:, i] * Z[:, j], minlength=ng) for i in range(Z.shape[1]) for j in range(Z.shape[1])], 1); XY = np.stack([np.bincount(gid, Z[:, i] * y, minlength=ng) for i in range(Z.shape[1])], 1); f = lambda w: np.linalg.solve((w @ XX).reshape(Z.shape[1], -1), w @ XY)[1]; b = [f(w) for w in wb]
        rows.append(dict(outcome=t, model=lab, better_known_minus_rest=f(np.ones(ng)), lo=np.percentile(b, 2.5), hi=np.percentile(b, 97.5)))
B = pd.DataFrame(rows); B.to_csv(f"{O_}/B2_similarity_adjusted.tsv", sep="\t", index=False, float_format="%.5f"); print("median pre-cut-off domains", med); print(B.round(3).to_string())
