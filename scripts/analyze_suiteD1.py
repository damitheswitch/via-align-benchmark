"""Suite D1 analysis: circular permutations vs non-CP homolog controls.
Usage: python analyze_suiteD1.py RESULTS_DIR   (results/suiteD1 on Windows side)
"""
import os, sys
import numpy as np, pandas as pd

R = sys.argv[1]
meta = pd.read_csv(os.path.join(R, "pairs_meta.tsv"), sep="\t")
meta["k1"] = meta.file1.map(os.path.basename); meta["k2"] = meta.file2.map(os.path.basename)


def load(path, cols, rename):
    d = pd.read_csv(path, sep="\t")
    d["k1"] = d[cols[0]].map(lambda s: os.path.basename(str(s)))
    d["k2"] = d[cols[1]].map(lambda s: os.path.basename(str(s)))
    return d.drop(columns=list(cols)).rename(columns=rename)


via = load(os.path.join(R, "main/via.tsv"), ("file1", "file2"), dict(z="via_z", aligned="via_aln"))
us = load(os.path.join(R, "main/usalign.tsv"), ("file1", "file2"), dict(tm1="us_tm1", tm2="us_tm2", aligned="us_aln"))
uscp = load(os.path.join(R, "us_cp/usalign.tsv"), ("file1", "file2"), dict(tm1="uscp_tm1", tm2="uscp_tm2", aligned="uscp_aln"))
fs = load(os.path.join(R, "main/foldseek.tsv"), ("file1", "file2"), dict(evalue="fs_e", prob="fs_prob", alntmscore="fs_tm", alnlen="fs_aln"))
da = load(os.path.join(R, "dali_results.tsv"), ("file1", "file2"), dict(z="dali_z", lali="dali_aln"))
m = meta
for d, keep in [(via, ["via_z", "via_aln", "qlen", "tlen"]), (us, ["us_tm1", "us_tm2", "us_aln", "len1", "len2"]),
                (uscp, ["uscp_tm1", "uscp_tm2", "uscp_aln"]), (fs, ["fs_e", "fs_prob", "fs_tm", "fs_aln"]),
                (da, ["dali_z", "dali_aln"])]:
    m = m.merge(d[["k1", "k2"] + keep].drop_duplicates(["k1", "k2"]), on=["k1", "k2"], how="left")
for c in ["via_z", "dali_z", "via_aln", "dali_aln", "fs_aln", "us_aln", "uscp_aln", "fs_e", "len1", "len2"]:
    m[c] = pd.to_numeric(m[c], errors="coerce")
m["Lmin"] = m[["len1", "len2"]].min(axis=1)
m["us_tm"] = m[["us_tm1", "us_tm2"]].max(axis=1)        # normalised by shorter chain
m["uscp_tm"] = m[["uscp_tm1", "uscp_tm2"]].max(axis=1)
for t in ["via", "dali", "us", "uscp", "fs"]:
    m[f"{t}_cov"] = m[f"{t}_aln"] / m["Lmin"]
m["dali_z"] = m["dali_z"].fillna(0)   # DALI reports nothing below Z 2
m["via_z"] = m["via_z"].fillna(0)
m["grp"] = np.where(m.cp_type == "control", "control", "CP-" + m.cp_type)
m.to_csv(os.path.join(R, "suiteD1_merged.tsv"), sep="\t", index=False)

hit = dict(via=lambda d: d.via_z >= 4, dali=lambda d: d.dali_z >= 4, us=lambda d: d.us_tm >= 0.5,
           uscp=lambda d: d.uscp_tm >= 0.5, fs=lambda d: d.fs_e <= 1e-3)
rows = []
for g, d in m.groupby("grp"):
    r = dict(group=g, n=len(d))
    for t in ["via", "dali", "us", "uscp", "fs"]:
        r[f"{t}_cov_med"] = round(d[f"{t}_cov"].median(), 3)
        r[f"{t}_hit"] = round(hit[t](d).mean(), 3)
    r["via_z_med"] = round(d.via_z.median(), 2); r["dali_z_med"] = round(d.dali_z.median(), 2)
    r["us_tm_med"] = round(d.us_tm.median(), 3); r["uscp_tm_med"] = round(d.uscp_tm.median(), 3)
    rows.append(r)
summ = pd.DataFrame(rows)
summ.to_csv(os.path.join(R, "suiteD1_summary.tsv"), sep="\t", index=False)
pd.set_option("display.width", 250)
print(summ.T.to_string())
# coverage loss for CP pairs: sequential tools vs CP-aware US-align
cp = m[m.grp != "control"]
print("\nCP pairs: median coverage gap (US-align -mm3 minus tool):")
for t in ["via", "dali", "us", "fs"]:
    print(t, round((cp.uscp_cov - cp[f"{t}_cov"]).median(), 3))
print("\nnatural CP, via_z vs dali_z (Wilcoxon):")
from scipy.stats import wilcoxon
nat = m[m.grp == "CP-natural"]
print(wilcoxon(nat.via_z, nat.dali_z))
