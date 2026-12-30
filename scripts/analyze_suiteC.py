"""Suite C analysis: Z deflation by natural disordered tails.
Usage: python analyze_suiteC.py RUN_DIR OUT_DIR
RUN_DIR has pairs_meta.tsv, via_{default,filter_off,solved}/via.tsv, baselines/{usalign,foldseek}.tsv, dali/dali_results.tsv
"""
import os, sys
import numpy as np, pandas as pd

R, O = sys.argv[1], sys.argv[2]
os.makedirs(O, exist_ok=True)
meta = pd.read_csv(f"{R}/pairs_meta.tsv", sep="\t")
key = ["file1", "file2"]


def rd(p, cols, ren):
    d = pd.read_csv(p, sep="\t")
    return d[key + cols].rename(columns=ren).drop_duplicates(key)


m = meta
for c in ["default", "filter_off", "solved"]:
    m = m.merge(rd(f"{R}/via_{c}/via.tsv", ["z", "aligned", "qlen", "tlen"],
                   {"z": f"z_{c}", "aligned": f"aln_{c}", "qlen": f"qlen_{c}", "tlen": f"tlen_{c}"}), on=key, how="left")
m = m.merge(rd(f"{R}/baselines/usalign.tsv", ["tm1", "tm2", "len1", "len2"], {}), on=key, how="left")
m = m.merge(rd(f"{R}/baselines/foldseek.tsv", ["evalue", "bits", "prob"], {}), on=key, how="left")
da = pd.read_csv(f"{R}/dali/dali_results.tsv", sep="\t")
da["file1"] = da.file1.map(os.path.basename); da["file2"] = da.file2.map(os.path.basename)
# better of the two directions: DaliLite often misses a pair when the tailed protein is the query but finds it when swapped (run_dali_swapped.sh)
dr = pd.read_csv(f"{R}/dali_rev/dali_results.tsv", sep="\t").rename(columns={"file1": "file2", "file2": "file1"}); dr["file1"] = dr.file1.map(os.path.basename); dr["file2"] = dr.file2.map(os.path.basename)
da = pd.concat([da, dr])[["file1", "file2", "z"]].groupby(["file1", "file2"]).z.max().reset_index()
m["b1"], m["b2"] = m.file1.map(os.path.basename), m.file2.map(os.path.basename)
m = m.merge(da[["file1", "file2", "z"]].rename(columns={"file1": "b1", "file2": "b2", "z": "z_dali"}), on=["b1", "b2"], how="left")
for c in [c for c in m.columns if c.startswith(("z_", "aln_", "qlen", "tlen", "tm", "len", "bits", "evalue", "prob"))]:
    m[c] = pd.to_numeric(m[c], errors="coerce")
for c in ["z_default", "z_filter_off", "z_solved", "z_dali"]:
    m[c] = m[c].fillna(0.0)  # no row = no alignment reported (DALI: Z<2)
m["fs_score"] = -np.log10(m.evalue.clip(lower=1e-300)).fillna(-1)
m.to_csv(f"{O}/suiteC_merged.tsv", sep="\t", index=False)

# --- m(L) from METHODS.md (linear interpolation; +1 per residue beyond 400; first piece extended below 20)
LX, LY = [20, 100, 200, 400], [22.2, 79.5, 145.3, 212.0]
def mL(L):
    L = np.asarray(L, float)
    y = np.interp(L, LX, LY)
    y = np.where(L > 400, 212.0 + (L - 400), y)
    y = np.where(L < 20, 22.2 + (L - 20) * (79.5 - 22.2) / 80, y)
    return y

pos = m[m.same_family == 1].copy()
base = pos[pos["tail"] == 0].set_index(["query", "target"])
rows = []
for c in ["z_default", "z_filter_off", "z_solved", "z_dali", "tm1", "tm2", "fs_score"]:
    b0 = base[c]
    for t, g in pos.groupby("tail"):
        g = g.set_index(["query", "target"])
        d = (g[c] - b0.reindex(g.index)).dropna()
        fam = g.family.reindex(d.index).values; by = [d.values[fam == f] for f in np.unique(fam)]  # pairs of one Pfam family are not independent: resample families
        boot = [np.median(np.concatenate([by[j] for j in np.random.default_rng(i).integers(0, len(by), len(by))])) for i in range(1000)] if len(d) else [np.nan]
        rows.append(dict(metric=c, tail=t, n=len(d), families=len(by), median_delta=round(float(d.median()), 3),
                         ci_lo=round(float(np.percentile(boot, 2.5)), 3), ci_hi=round(float(np.percentile(boot, 97.5)), 3),
                         frac_drop=round(float((d < 0).mean()), 3), median_value=round(float(g[c].median()), 3)))
delta = pd.DataFrame(rows)
delta.to_csv(f"{O}/suiteC_delta.tsv", sep="\t", index=False)

# predicted Z if the tail counts fully in the query's domain size and S is unchanged
b = base.reset_index()[["query", "target", "z_default", "qlen_solved", "tlen_default"]]
pp = pos.merge(b.rename(columns={"z_default": "z0", "qlen_solved": "lq0", "tlen_default": "ltgt"}), on=["query", "target"])
L0 = np.sqrt(pp.lq0 * pp.ltgt); L1 = np.sqrt((pp.lq0 + pp["tail"]) * pp.ltgt)
S = mL(L0) * (1 + 0.5 * pp.z0)
pp["z_pred_counted"] = (S - mL(L1)) / (0.5 * mL(L1))
pred = pp.groupby("tail").agg(z_obs=("z_default", "median"), z_pred=("z_pred_counted", "median"),
                              z0=("z0", "median"), n=("z0", "size")).round(3)
pred.to_csv(f"{O}/suiteC_mechanism.tsv", sep="\t")

# detection at thresholds, positives vs negatives, per tail
det = []
for t, g in m.groupby("tail"):
    for c, thr in [("z_default", 4), ("z_default", 6), ("z_filter_off", 4), ("z_solved", 4), ("z_dali", 4),
                   ("tm2", 0.5), ("tm1", 0.5), ("fs_score", 3)]:
        P = g[g.same_family == 1][c]; N = g[g.same_family == 0][c]
        det.append(dict(tail=t, metric=c, thr=thr, recall=round(float((P >= thr).mean()), 3),
                        fpr=round(float((N >= thr).mean()), 3), nP=len(P), nN=len(N)))
pd.DataFrame(det).to_csv(f"{O}/suiteC_detection.tsv", sep="\t", index=False)
pd.set_option("display.width", 200)
print(delta[delta.metric.isin(["z_default", "z_filter_off", "z_solved", "z_dali", "tm2"])].to_string(index=False))
print(pred.to_string())
print(pd.DataFrame(det).pivot_table(index=["metric", "thr"], columns="tail", values="recall").to_string())
