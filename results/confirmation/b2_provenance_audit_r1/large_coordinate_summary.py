"""Compares scores of the same pairs with the files as used and with the 26 large-coordinate files moved to the origin (large_coordinate_test.sh), and bounds the effect on DaliLite's B2 recall. Usage: python -I large_coordinate_summary.py WORK_DIR RERUNS_DIR"""
import os, sys
import numpy as np, pandas as pd
W, RR = sys.argv[1:]; O = f"{RR}/large_coordinates"; nm = lambda s: s.astype(str).str.replace(r"^.*/", "", regex=True).str.replace(r":.*$", "", regex=True).str.replace(r"(\.pdb)?(_A)?$", "", regex=True)
P = set(map(tuple, pd.read_csv("/tmp/b2large/pairs", sep="\t", header=None).apply(nm).values)); R = []; big = set(nm(pd.read_csv(f"{O}/files.tsv").file))
def rd(k, v):
    d = pd.read_csv(f"{O}/{k}_{v}.m8", sep="\t", header=None, names="q t s x".split()); d["q"], d["t"] = nm(d.q), nm(d.t); return d.assign(s=pd.to_numeric(d.s, errors="coerce")).drop_duplicates(["q", "t"]).set_index(["q", "t"]).s
def dali(v): d = pd.read_csv(f"{O}/dali_{v}.tsv", sep="\t"); z = pd.to_numeric(d.z.astype(str).str.extract(r"^(\d+\.\d)")[0]); return pd.Series(z.values, index=pd.MultiIndex.from_arrays([nm(d.file1), nm(d.file2)], names=["q", "t"]))
for n, k in (("VIA aligner (Z)", "viaz"), ("VIA search (score+z)", "vias"), ("Foldseek (bits)", "fs"), ("Foldseek TM mode", "fstm"), ("LoL-align (bits)", "lol"), ("US-align (TM, longer)", "us"), ("GTalign (TM, longer; speed 9; 2 partners per file)", "gt"), ("Reseek (AQ)", "reseek"), ("DaliLite", None)):
    if k and not os.path.exists(f"{O}/{k}_moved.m8"): print("missing:", n); continue
    a, b = (dali("orig"), dali("moved")) if k is None else (rd(k, "orig"), rd(k, "moved")); j = pd.concat([a.rename("a"), b.rename("b")], axis=1); j = j if k == 'gt' else j[[i in P for i in j.index]]; x = j.a.fillna(0) - j.b.fillna(0); e = x.abs() > 1e-6
    R.append(dict(engine=n, pairs=len(j), pairs_changed=int(e.sum()), reported_as_used=int(j.a.notna().sum()), reported_moved=int(j.b.notna().sum()), median_change_if_changed=round(float(x.abs()[e].median()), 4) if e.any() else 0, largest_change=round(float(x.abs().max()), 4)))
    if k is None: D = j
r = pd.DataFrame(R); r.to_csv(f"{O}/summary.tsv", sep="\t", index=False); print(r.to_string(index=False))
# effect on DaliLite's recall: replace the affected hard pairs by their score with the moved files; cut-offs as published (negatives with these files were not rerun)
d = pd.read_csv(f"{W}/results/b2fix/dali/dali_results.tsv", sep="\t", dtype=str); d["q"], d["t"] = nm(d.file1), nm(d.file2); d["s"] = pd.to_numeric(d.z, errors="coerce"); lab = pd.read_csv(f"{W}/data/b2fix/final/suiteB_domains.tsv", sep="\t", dtype=str).set_index("domain_id"); hard = (d.q.map(lab.h_id) == d.t.map(lab.h_id)) & (d.q.map(lab.f_id) != d.t.map(lab.f_id)); h = d[hard]; pk = lambda x: ["|".join(sorted(i)) for i in x]; pub = h.s.groupby(np.array(pk(zip(h.q, h.t)))).max(); mv = D.b.groupby(np.array(pk(D.index))).max(); new = pub.copy(); new.loc[mv.index] = mv; E = []
for z, f in ((5.0, "0.434%"), (4.8, "0.5%"), (4.1, "1%")): E.append(dict(fpr=f, cutoff_z=z, hard_pairs=len(pub), affected_hard_pairs=len(mv), affected_found_as_used=int((pub[mv.index] > z).sum()), affected_found_moved=int((mv > z).sum()), recall_published=round(float((pub > z).mean()), 5), recall_with_moved_files=round(float((new > z).mean()), 5)))
e = pd.DataFrame(E); e.to_csv(f"{O}/dali_effect.tsv", sep="\t", index=False); print(e.to_string(index=False))
