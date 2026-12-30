"""Corrected DaliLite table for B2: results/b2fix/dali/dali_results_corrected.tsv. The raw table next to it is not changed.
1 rows of the 26 files with coordinates >= 1000 A come from the rerun with these files moved to the origin (DaliLite misreads the originals);
2 where RMSD >= 100 is printed without a space after Z ('2.2394.7'), the two values are separated and the later columns moved back.
Stops if any value still does not parse. Usage: python -I build_dali_b2_corrected.py PROJECT_DIR WORK_DIR"""
import os, sys; import pandas as pd
P, W = sys.argv[1:]; RR = f"{P}/results/confirmation/b2_provenance_audit_r1/reruns"; O = f"{W}/results/b2fix/dali"; NUM = ["z", "rmsd", "lali", "nres1", "nres2", "pid"]
def read(p):
    d = pd.read_csv(p, sep="\t", dtype=str); m = d.z.str.extract(r"^(\d+\.\d)(\d+\.\d)$"); f = m[0].notna(); x = d.loc[f]
    d.loc[f, "z"], d.loc[f, "rmsd"], d.loc[f, "lali"], d.loc[f, "nres2"], d.loc[f, "pid"] = m.loc[f, 0], m.loc[f, 1], x.rmsd, x.lali, x.nres2
    for c in NUM: pd.to_numeric(d[c], errors="raise")
    assert (d[NUM].isna().any(axis=1) == d.z.isna()).all(); return d, int(f.sum())
raw, f1 = read(f"{O}/dali_results.tsv"); new, f2 = read(f"{RR}/dali_corrected_rows.tsv.gz"); big = {x.strip() for x in open(f"{RR}/large_coordinates/files.tsv").read().split("\n")[1:] if x.strip()}; K = ["file1", "file2"]
hit = raw.file1.isin(big) | raw.file2.isin(big); a, b = (set(map(tuple, d[K].values)) for d in (raw[hit], new)); assert len(big) == 26 and a == b and len(new) == len(b) == hit.sum(), (len(a), len(b))
out = raw[K].merge(pd.concat([raw[~hit], new]), on=K, how="left", validate="1:1"); assert len(out) == len(raw) == 1708 * 1707
print("fused rows repaired: raw", f1, "rerun", f2, "| rows replaced", int(hit.sum()), "| reported pairs", int(raw.z.notna().sum()), "->", int(out.z.notna().sum()), "| largest Z", pd.to_numeric(out.z).max())
t = f"{O}/dali_results_corrected.tmp"; out.to_csv(t, sep="\t", index=False, na_rep="NA"); os.replace(t, f"{O}/dali_results_corrected.tsv")
