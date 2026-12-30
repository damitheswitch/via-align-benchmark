"""B2 (or B) recall, cut-offs and paired cluster-bootstrap intervals from stored scores, over exclusion sets and with H-group or X-group resampling.
Statistic, draws (seed 0, 1,000) and cut-off rule are those of headline_gt.py; for the set "all" with H-group draws the numbers must equal headline_<set>.csv (checked by check_against_final.py).
Usage: python -I b2_audit.py WORK_DIR SET CACHE_DIR OUT_DIR PROCESSES"""
import os, sys; from multiprocessing import get_context; import numpy as np, pandas as pd
W, s, C, O, NP = sys.argv[1:6]; dom = pd.read_csv(f"{W}/data/{s}/final/suiteB_domains.tsv", sep="\t", dtype=str).sort_values("domain_id").reset_index(drop=True); n = len(dom); I, J = np.triu_indices(n, 1); FP = (.0001, .001, .00434, .005, .01); B = 1000
ln = dom.length.astype(float).to_numpy(); mn = np.minimum(ln[I], ln[J]); ld = lambda t, m="s": np.load(f"{C}/{t}.{m}.npy")
def pairs(M, how="max"):  # unreported = -inf, never a hit
    M = np.where(np.isnan(M), -np.inf, M); return (np.maximum if how == "max" else np.minimum)(M, M.T)[I, J]
two = lambda t: np.fmin(ld(t, "TM1"), ld(t, "TM2"))
T = {"VIA search (score+Z)": lambda: pairs(ld("via_search")), "VIA aligner (Z)": lambda: pairs(ld("via_aligner")), "Foldseek (bits)": lambda: pairs(ld("fs_exh")), "Foldseek iterative 0 (bits)": lambda: pairs(ld("fs_iter0")), "Foldseek iterative 3 (bits)": lambda: pairs(ld("fs_iter3")),
 "Foldseek TM mode (mean TM, weaker direction)": lambda: pairs(ld("fs_tm"), "min"), "Foldseek TM mode (mean TM, better direction)": lambda: pairs(ld("fs_tm")), "Foldseek TM mode (query TM, weaker direction)": lambda: pairs(ld("fs_tm", "q100"), "min"),
 "LoL-align mode 0 (bits)": lambda: pairs(ld("lol_md0")), "LoL-align mode 0 (own score)": lambda: pairs(ld("lol_md0", "own")), "LoL-align mode 1 (bits)": lambda: pairs(ld("lol_md1")), "LoL-align mode 1 (own score)": lambda: pairs(ld("lol_md1", "own")),
 "Reseek 3.01 (-log10 P)": lambda: pairs(ld("reseek301")), "Reseek 2.6 (AQ)": lambda: pairs(ld("reseek26")), "US-align (smaller TM, better direction)": lambda: pairs(two("us")), "US-align (query TM, weaker direction)": lambda: pairs(ld("us", "TM1"), "min"),
 "DaliLite (Z)": lambda: pairs(ld("dali")), "GTalign speed 1 (smaller TM, better direction)": lambda: pairs(two("gt_main")), "GTalign default (smaller TM, better direction)": lambda: pairs(two("gt_def"))}
REF = ("VIA search (score+Z)", "VIA aligner (Z)")
fam = dom.f_id.str.endswith(".0").to_numpy(); hid, xid = dom.h_id.to_numpy(), dom.x_id.to_numpy(); none = np.zeros(n, bool)
SETS = {"all": none, "assigned only (no .0)": fam, "without H-group 11.1": hid == "11.1", "without H-group 109.4": hid == "109.4", "without H-groups 11.1 and 109.4": np.isin(hid, ["11.1", "109.4"]), "assigned only, without 11.1 and 109.4": fam | np.isin(hid, ["11.1", "109.4"])}
if s == "b2fix":
    e = pd.read_csv(f"{O}/excluded_domains.tsv", sep="\t").set_index("domain_id"); inc = dom.domain_id.isin(e.index[e.incomplete_backbone]).to_numpy(); big = dom.domain_id.isin(e.index[e.large_coordinate]).to_numpy(); SETS |= {"without 23 incomplete-backbone": inc, "without 26 large-coordinate": big, "without either (union)": inc | big}
F = lambda v: np.unique(v.astype(str), return_inverse=True)[1]
def setup(drop):
    k = ~drop; idx = np.flatnonzero(k); pos = np.full(n, -1); pos[idx] = np.arange(len(idx)); sel = k[I] & k[J]; i, j = pos[I[sel]], pos[J[sel]]; X, H, Fa = F(xid[k]), F(hid[k]), F(dom.f_id.to_numpy()[k]); nh, nx = H.max() + 1, X.max() + 1; hx = np.zeros(nh, int); hx[H] = X
    hard = (H[i] == H[j]) & (Fa[i] != Fa[j]); neg = X[i] != X[j]; g = H[i][hard]; c0 = np.bincount(g, minlength=nh); r = dict(sel=sel, hard=hard, neg=neg, g=g, c0=c0, hh=c0 > 0, nh=nh, nn=int(neg.sum()), boot={})
    for cl, lab, m in (("H", H, nh), ("X", X, nx)):
        w = np.random.default_rng(0).multinomial(m, np.ones(m) / m, B).astype(float); nd = np.bincount(lab, minlength=m); a = w * nd; within = a ** 2 if cl == "X" else np.stack([np.bincount(hx, q, minlength=nx) for q in a]) ** 2; tot = (a.sum(1) ** 2 - within.sum(1)) / 2
        r["boot"][cl] = dict(w=w, a=lab[i][neg].astype(np.int32), b=lab[j][neg].astype(np.int32), tot=tot, wh=w if cl == "H" else w[:, hx])
    return r
def one(tool):
    v_all = T[tool](); out = {}
    for sn, S in ST.items():
        v = v_all[S["sel"]]; vn, vh = v[S["neg"]], v[S["hard"]]; nn, nh, c0, hh, g = S["nn"], S["nh"], S["c0"], S["hh"], S["g"]; KK = int(.09 * nn); top = np.argpartition(-vn, KK)[:KK]; top = top[np.argsort(-vn[top], kind="stable")]; vt = vn[top]
        o = np.argsort(vh, kind="stable"); vs, gs = vh[o], g[o]; pg = lambda y: np.bincount(gs[np.searchsorted(vs, y, side="right"):], minlength=nh) / np.maximum(c0, 1)
        for f in FP: y = max(vt[int(f * nn)], -1e9); r = pg(y); out[sn, "P", f] = ((c0 @ r) / c0.sum(), r[hh].mean(), y, (vn > y).mean())
        for cl, b in S["boot"].items():
            a1, b1 = b["a"][top], b["b"][top]; Q = np.empty((len(FP), B, 2))
            for i in range(B):
                w = b["w"][i]; cs = np.cumsum(w[a1] * w[b1]); wh = b["wh"][i]
                for q, f in enumerate(FP): r = pg(max(vt[min(np.searchsorted(cs, f * b["tot"][i], side="right"), KK - 1)], -1e9)); den = (wh * hh).sum(); Q[q, i] = ((wh * c0) @ r) / (wh @ c0) if wh @ c0 else np.nan, ((wh * hh) @ r) / den if den else np.nan
            out[sn, "Q" + cl] = Q
    return tool, out
ST = {k: setup(v) for k, v in SETS.items()}
if __name__ == "__main__":
    pd.DataFrame([(k, int(v.sum()), int((~v).sum()), int(ST[k]["hard"].sum()), int(ST[k]["hh"].sum()), ST[k]["nn"]) for k, v in SETS.items()], columns="set domains_removed domains hard_pairs h_groups negatives".split()).to_csv(f"{O}/{s}_set_sizes.tsv", sep="\t", index=False)
    with get_context("fork").Pool(int(NP)) as p: R = dict(p.imap_unordered(one, T, chunksize=1))
    rows = []
    for sn in SETS:
        for q, f in enumerate(FP):
            for m, mn_ in enumerate(("pooled", "group mean")):
                for t in T:
                    p = R[t][sn, "P", f]
                    for cl in "HX":
                        Q = R[t][sn, "Q" + cl][q, :, m]; row = dict(set=sn, fpr_target=f, measure=mn_, tool=t, resampled=cl + "-groups", recall=p[m], recall_lo=np.nanpercentile(Q, 2.5), recall_hi=np.nanpercentile(Q, 97.5), cutoff=p[2], realised_fpr=p[3])
                        for z, c in zip(REF, ("search_minus", "aligner_minus")): d = R[z][sn, "Q" + cl][q, :, m] - Q; row |= {c: R[z][sn, "P", f][m] - p[m], c + "_lo": np.nanpercentile(d, 2.5), c + "_hi": np.nanpercentile(d, 97.5)}
                        rows.append(row)
    pd.DataFrame(rows).to_csv(f"{O}/{s}_sensitivity.tsv", sep="\t", index=False, float_format="%.6f"); print("rows", len(rows))
