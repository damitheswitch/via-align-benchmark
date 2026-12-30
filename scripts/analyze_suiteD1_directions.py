"""Suite D1: DaliLite was run with the two proteins of each pair in both orders, but the published table reads one order only, while the other suites take the better one.
Counts the natural permutations found under each choice. Usage: python -I d1_directions.py PROJECT_DIR SUITE_D1_RUN_DIR OUT.tsv"""
import os, sys, numpy as np, pandas as pd
from statsmodels.stats.contingency_tables import mcnemar
P, R, OUT = sys.argv[1:4]; b = os.path.basename
m = pd.read_csv(f"{P}/results_v1/suiteD1/suiteD1_merged.tsv", sep="\t"); sb = pd.read_csv(f"{P}/results_v1/suiteB/suiteB_summary.tsv", sep="\t"); sb = sb[~sb.cov50.astype(bool)].set_index("tool").thr_1pct
def read(d):
    x = pd.read_csv(f"{R}/{d}/dali_results.tsv", sep="\t"); assert np.isfinite(pd.to_numeric(x.z.dropna(), errors="raise")).all(); return {(b(q), b(t)): z for q, t, z in zip(x.file1, x.file2, x.z) if z == z}
f, r = read("dali"), read("dali_rev"); m["one order (published)"] = [f.get((a, c), 0) for a, c in zip(m.k1, m.k2)]; m["other order"] = [r.get((c, a), 0) for a, c in zip(m.k1, m.k2)]; m["better of the two"] = m[["one order (published)", "other order"]].max(axis=1)
assert (m["one order (published)"] - m.dali_z).abs().max() == 0; rows = []
for cut, zv, zd in (("shared Z>=4", 4, 4), ("1% FPR on Suite B", sb["via exhaustive z"], sb["DaliLite Z"])):
    for g, n in m.groupby("grp"):
        for c in ("one order (published)", "other order", "better of the two"):
            v, d = n.via_z >= zv, n[c] >= zd; t = [[(v & d).sum(), (v & ~d).sum()], [(~v & d).sum(), (~v & ~d).sum()]]
            rows.append(dict(cutoff=cut, group=g, pairs=len(n), dali_order=c, via_found=v.sum(), dali_found=d.sum(), via_share=v.mean(), dali_share=d.mean(), only_via=t[0][1], only_dali=t[1][0], mcnemar_p=mcnemar(t, exact=True).pvalue))
o = pd.DataFrame(rows); o.to_csv(OUT, sep="\t", index=False, float_format="%.6f"); print(o.to_string(index=False))
