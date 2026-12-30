"""GTalign on the domains whose files are identical in the old and corrected sets: how many pair scores differ between the two full runs, and what that does to recall at 0.5% FPR (cut-off set within these domains). Usage: python -I gtalign_run_stability.py WORK_DIR OUT.tsv"""
import glob, os, sys; import numpy as np, pandas as pd; from concurrent.futures import ProcessPoolExecutor
W, OUT = sys.argv[1:]; N, D = f"{W}/data/b2fix/dom", f"{W}/data/suiteB2/dom"; T = pd.read_csv(f"{W}/data/b2fix/final/suiteB_domains.tsv", sep="\t", dtype=str).set_index("domain_id")
ids = sorted(f[:-4] for f in os.listdir(N) if os.path.exists(f"{D}/{f}") and open(f"{N}/{f}", "rb").read() == open(f"{D}/{f}", "rb").read()); ix = {d: i for i, d in enumerate(ids)}; n = len(ids); i, j = np.triu_indices(n, 1); X, H, F = (T.loc[ids, c].values for c in ("x_id", "h_id", "f_id")); hard = (H[i] == H[j]) & (F[i] != F[j]); neg = X[i] != X[j]
def m(a):
    d = pd.concat(pd.read_csv(f, sep="\t", usecols=["query", "target", "tm_query", "tm_target"]) for f in glob.glob(f"{W}/results/{a[0]}/part/{a[1]}_b*.tsv")); q, t = d["query"].map(ix), d.target.map(ix); k = q.notna() & t.notna(); o = np.full((n, n), -np.inf); o[q[k].astype(int), t[k].astype(int)] = d[["tm_query", "tm_target"]].min(axis=1)[k]; return o
def rec(o): v = np.maximum(o, o.T)[i, j]; s = np.sort(v[neg])[::-1]; h = v > s[int(.005 * len(s))]; return h[hard]
if __name__ == "__main__":
    R = []
    with ProcessPoolExecutor(4) as p: M = list(p.map(m, [(r, s) for s in ("main", "def") for r in ("gtalign", "gt_b2fix")]))
    for k, s in enumerate(("main", "default")): a, b = M[2 * k:2 * k + 2]; g = np.isfinite(a) & np.isfinite(b); e = abs(a[g] - b[g]); x, y = rec(a), rec(b); R.append(dict(setting=s, domains=n, hard_pairs=len(x), directed_pairs_in_both=int(g.sum()), share_changed=(e > 1e-6).mean(), median_change_if_changed=np.median(e[e > 1e-6]), largest_change=e.max(), recall_first_run=x.mean(), recall_corrected_run=y.mean(), hard_hits_that_differ=int((x != y).sum())))
    r = pd.DataFrame(R).round(5); r.to_csv(OUT, sep="\t", index=False); print(r.T.to_string())
