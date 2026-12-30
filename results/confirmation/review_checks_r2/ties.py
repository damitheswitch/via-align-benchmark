"""PROTOCOL.md T1 to T5. Reads stored scores only.
Usage: python -I ties.py test2 DATA SCORES ONE_TARGET_DIR OUT      (T1 to T5 on Test 2; folders as in test2_scores.tar.gz)
       python -I ties.py test1 WORK OUT                            (T1 and T2 on Test 1; WORK as in raw_holdout.tar.gz)
Boundary rule. b = floor(rate x negatives). Strict: a pair counts if it scores above the first score at which more than b negatives would pass. Shared: pairs tied at that score count with the share that makes the negatives add up to b."""
import glob, os, sys; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, pandas as pd
from strict import read, NONE
R = lambda f: pd.read_csv(f, sep="\t", dtype=str, keep_default_na=False); B = 2000; ci = lambda z: (np.percentile(z, 2.5), np.percentile(z, 97.5))
def out(rows, cols, f): d = pd.DataFrame(rows, columns=cols.split()); d.to_csv(f, sep="\t", index=False, float_format="%.4f"); print("\n==", os.path.basename(f)); print(d.round(2).to_string(index=False))
class Neg:
    """Scores of the negatives above any threshold we need, grouped into blocks of equal score."""
    def __init__(s, v, ga, gb, keep):
        o = np.argpartition(-v, keep)[:keep]; o = o[np.argsort(-v[o], kind="stable")]; s.v = v[o]; s.a, s.b = ga[o], None if gb is None else gb[o]; s.end = np.flatnonzero(np.r_[s.v[1:] != s.v[:-1], False]); s.val = s.v[s.end]  # last, possibly cut, block is left out
    def cut(s, w, budget):  # threshold, share of the tied pairs, negatives above, negatives tied
        c = np.cumsum(w[s.a] if s.b is None else w[s.a] * w[s.b])[s.end]; k = int(np.searchsorted(c, budget, side="right")); assert k < len(c), "threshold below the stored range"
        lo = c[k - 1] if k else 0; return s.val[k], (budget - lo) / (c[k] - lo), lo, c[k] - lo
def f12(p, c): y, fr = c[0], c[1]; return (p > y).astype(float), (p > y) + fr * (p == y)
if sys.argv[1] == "test2":
    D, X, ONE, O = sys.argv[2:6]; os.makedirs(O, exist_ok=True); q, t = R(D + "/queries.tsv"), R(D + "/targets.tsv"); strip = lambda s: [x.removesuffix(".pdb") for x in s]; Q, T = strip(q.domain_file), strip(t.file)
    ex = lambda f, c, h=None: read(f"{X}/{f}", h, c, Q, T, True); P = {"LoL-align": ex("lol.m8", [3]), "Foldseek": ex("fs.m8", [3]), "US-align": ex("us.tsv", [2, 3]), "via aligner": ex("exh.tsv", ["z"], 0)}; via = lambda f: read(f, 0, ["score_plus_z"], Q, T, False)
    hs = {h: i for i, h in enumerate(sorted(set(q.h_id) | set(t.h_id)))}; nh = len(hs); hq, ht = q.h_id.map(hs).to_numpy(), t.h_id.map(hs).to_numpy(); xo = np.zeros(nh, int); xs = {}
    for h, f in [*zip(q.h_id, q.f_id), *zip(t.h_id, t.f_id)]: xo[hs[h]] = xs.setdefault(f.split(".")[0], len(xs))
    kn = np.zeros(nh, int); kn[ht] = t.known.astype(int); W = np.vstack([np.ones(nh, int), np.random.default_rng(20261229).multinomial(nh, np.ones(nh) / nh, B)]); TM = P["US-align"]; nq = len(q)
    pos, neg = hq[:, None] == ht, xo[hq][:, None] != xo[ht]; budgets = []
    def leads(cols, M, note=None):  # recall in groups with 1-36 known members, by similarity part; fixed weights
        p, n = pos[:, cols], neg[:, cols]; A, C = np.nonzero(n); I, J = np.nonzero(p); lit = kn[hq[I]] <= 36; I, J = I[lit], J[lit]; g = hq[I]; cq, ct = np.bincount(hq, minlength=nh), np.bincount(ht[cols], minlength=nh)
        tot = [int((w * cq).sum() * (w * ct).sum() - (np.bincount(xo, w * cq) * np.bincount(xo, w * ct)).sum()) for w in W]; assert tot[0] == len(A)
        w1 = 1 / np.bincount(I, minlength=nq)[I]; w1 = w1 / np.bincount(g, w1, minlength=nh)[g]; G = np.unique(g); part = np.digitize(TM[:, cols][I, J], [.45, .55]); den = W[:, G].sum(1); r = {}
        for k, m in M.items():
            s = Neg(m[A, C], hq[A], ht[cols][C], int(.05 * len(A))); v = m[I, J]; z = np.zeros((2, 3, B + 1))
            for i, w in enumerate(W):
                c = s.cut(w, int(.005 * tot[i]))
                if i == 0 and note: budgets.append((note, k, "0.5% FPR", int(.005 * tot[0]), c[2], c[3], c[0], c[1]))
                for j, h in enumerate(f12(v, c)): z[j, :, i] = np.bincount(part, h * w1 * w[g], minlength=3) / den[i]
            r[k] = 100 * z
        return r
    full = leads(np.arange(len(t)), {"search": via(X + "/via.tsv"), **P}, "Test 2, all queries in one call"); rows = []
    for k in full:
        for j, n in enumerate(("strict", "ties shared")): z = full[k][j].sum(0); d = full["search"][j].sum(0) - z; rows.append(("recall, 1-36 known, 0.5% FPR", n, k, z[0], d[0], *ci(d[1:])))
    acc = {k: 0 for k in full}; sets = ["A2", "A3", "A4"] + [f"R{i}" for i in range(4, 21)]
    for s in sets:
        u = strip(R(f"{ONE}/{s}/targets.tsv").file); at = {x: i for i, x in enumerate(T)}; c = np.array(sorted(at[x] for x in u)); assert len(c) == 451 == len(set(ht[c])); r = leads(c, {"search": via(f"{ONE}/{s}/via.tsv")[:, c], **{k: m[:, c] for k, m in P.items()}})
        for k in acc: acc[k] = acc[k] + r[k] / len(sets)
    ch = []
    for j, n in enumerate(("strict", "ties shared")):
        for k in P:
            f, o = full["search"][j] - full[k][j], acc["search"][j] - acc[k][j]
            for lab, ix in (("whole lead", [0, 1, 2]), ("TM < 0.45", [0]), ("TM 0.45-0.55", [1]), ("TM >= 0.55", [2])):
                for db, z in (("full database", f), ("one target per group, mean of 20", o), ("full minus one target", f - o)): y = z[ix].sum(0); ch.append((db, k, n, lab, y[0], *ci(y[1:]), 100 * y[0] / z.sum(0)[0]))
    out(ch, "database lead_over rule part lead lo hi share_percent", O + "/one_target_change.tsv")
    # one query per call, one threshold per tool: one false hit per query on average
    M = {"search": via(X + "/alone/via.tsv"), **P}; A, C = np.nonzero(neg); I, J = np.nonzero(pos); has = pos.any(1); res = {}; per = []
    for k, m in M.items():
        s = Neg(m[A, C], hq[A], None, 25 * nq); v = m[I, J]; z = np.zeros((2, 2, B + 1))
        for i, w in enumerate(W):
            u = w[hq]; c = s.cut(w, u.sum())
            for j, h in enumerate(f12(v, c)): tp = (h * u[I]).sum(); miss = np.ones(nq); np.multiply.at(miss, I, 1 - h); z[j, :, i] = tp / (tp + (c[2] if j == 0 else u.sum())), (u * (1 - miss))[has].sum() / u[has].sum()
            if i == 0:
                budgets.append(("Test 2, one query per call", k, "one false hit per query", nq, c[2], c[3], c[0], c[1])); n = ((m > c[0]) & neg).sum(1); assert n.sum() == c[2]; e = ((m > c[0]) & ~pos & ~neg).sum(); tp = int(((m > c[0]) & pos).sum())
                per.append((k, int(n.sum()), int((n == 0).sum()), np.median(n), int(n.max()), 100 * np.sort(n)[::-1][:nq // 10].sum() / n.sum(), tp, int(e), 100 * e / (e + tp + n.sum())))
        res[k] = 100 * z
    for i, lab in enumerate(("true share of decided hits", "queries with a true hit")):
        for k in M:
            for j, n in enumerate(("strict", "ties shared")): z = res[k][j, i]; d = res["search"][j, i] - z; rows.append((lab + ", one false hit per query", n, k, z[0], d[0], *ci(d[1:])))
    out(rows, "measure rule tool value lead_of_search lo hi", O + "/ties_test2.tsv"); out(budgets, "test tool budget allowed above_threshold tied_at_threshold threshold share_of_ties", O + "/budgets_test2.tsv")
    out(per, "tool false_hits queries_without median_per_query largest share_in_worst_tenth_percent true_hits undecided undecided_percent", O + "/false_hits_by_query.tsv")
else:
    W0, O = sys.argv[2:4]; os.makedirs(O, exist_ok=True); d = R(W0 + "/data/b2fix/final/suiteB_domains.tsv"); N = list(d.domain_id); n = len(N); h, x = pd.factorize(d.h_id)[0], pd.factorize(d.x_id)[0]; fam = d.f_id.to_numpy(); a, b = np.triu_indices(n, 1); neg = x[a] != x[b]; hard = (h[a] == h[b]) & (fam[a] != fam[b]); assert (hard.sum(), neg.sum()) == (18433, 1425222)
    nh = h.max() + 1; xo = np.zeros(nh, int); xo[h] = x; cn = np.bincount(h); W = np.vstack([np.ones(nh, int), np.random.default_rng(20261230).multinomial(nh, np.ones(nh) / nh, B)]); tot = [int((w * cn).sum() ** 2 - (np.bincount(xo, w * cn) ** 2).sum()) // 2 for w in W]; assert tot[0] == neg.sum(); g = h[a[hard]]; cg = np.bincount(g, minlength=nh)
    S = f"{W0}/results/b2fix"; both = lambda m: np.maximum(m, m.T)[a, b]
    def lol():
        m = np.full((n, n), np.nan); L = pd.concat([pd.read_csv(f, sep="\t", header=None, usecols=[0, 1, 3], dtype=str, keep_default_na=False) for f in sorted(glob.glob(S + "/lol/*.m8"))]); p = f"{O}/.lol.tmp"; L.to_csv(p, sep="\t", header=False, index=False); r = read(p, None, [2], N, N, True); os.unlink(p); return r
    M = {"via aligner (Z)": lambda: read(S + "/via_exh.tsv", 0, ["z"], N, N, True), "DaliLite (Z)": lambda: read(S + "/dali/dali_results_corrected.tsv", 0, ["z"], N, N, True, True, ("file1", "file2"), ("NA", "lali", "NA")), "Foldseek (bits)": lambda: read(S + "/fs_exh.m8", None, [3], N, N, True), "LoL-align mode 1 (bits)": lol}; r, bu = {}, []
    for k, f in M.items():
        v = both(f()); s = Neg(v[neg], h[a[neg]], h[b[neg]], int(.06 * neg.sum())); v = v[hard]
        for al in (.005, .01):
            z = np.zeros((2, 2, B + 1))
            for i, w in enumerate(W):
                c = s.cut(w, int(al * tot[i]))
                if i == 0: bu.append((k, f"{100 * al:g}% FPR", int(al * tot[0]), c[2], c[3], c[0], c[1]))
                for j, y in enumerate(f12(v, c)): e = np.bincount(g, y, minlength=nh); u = w * (cg > 0); z[j, :, i] = (w * e).sum() / (w * cg).sum(), (u * e / np.maximum(cg, 1)).sum() / u.sum()
            r[k, al] = 100 * z
    rows = []; pairs = [("via aligner (Z)", k) for k in list(M)[1:]] + [("Foldseek (bits)", "DaliLite (Z)")]
    for p, k in pairs:
        for al in (.005, .01):
            for i, me in enumerate(("pooled", "averaged")):
                for j, ru in enumerate(("strict", "ties shared")): e = r[p, al][j, i] - r[k, al][j, i]; rows.append((p, k, f"{100 * al:g}% FPR", me, ru, r[p, al][j, i, 0], r[k, al][j, i, 0], e[0], *ci(e[1:])))
    out(bu, "tool budget allowed above_threshold tied_at_threshold threshold share_of_ties", O + "/budgets_test1.tsv"); out(rows, "a b budget measure rule recall_a recall_b lead_of_a lo hi", O + "/ties_test1.tsv")
