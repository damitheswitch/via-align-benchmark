"""Write suiteB_domains.tsv, copy domain files, pair statistics."""
import pandas as pd, shutil, os, sys, itertools
wd, out = sys.argv[1:3]
s = pd.read_csv(os.path.join(wd, "selected_all.tsv"), sep="\t", dtype=str, keep_default_na=False)
g = s.f_id.str.split(".", expand=True)
s["x_id"], s["h_id"], s["t_id"], s["f_id_full"] = g[0], g[0]+"."+g[1], g[0]+"."+g[1]+"."+g[2], s.f_id
s["domain_id"] = s.ecod_domain_id
s["range"] = s.seqid_range  # ECOD ranges are sequence numbering; pdb_range holds the same text in ECOD v296 (all but 1 of 161,287 rows)
t = s[["domain_id","pdb","chain","range","release_date","method","uid","manual_rep","x_id","x_name","h_id","h_name","t_id","t_name","f_id_full","f_name","length","seq","file"]].rename(columns={"uid":"ecod_uid","manual_rep":"ecod_manual_rep","f_id_full":"f_id","file":"domain_file"})
t = t.sort_values(["x_id","h_id","t_id","f_id","domain_id"])
os.makedirs(os.path.join(out, "domains"), exist_ok=True)
t.to_csv(os.path.join(out, "suiteB_domains.tsv"), sep="\t", index=False)
for f in t.domain_file: shutil.copy(os.path.join(wd, "domains_all", f), os.path.join(out, "domains", f))
# pair counts
n = len(t); X=t.x_id.values; H=t.h_id.values; F=t.f_id.values
pos_f = pos_hard = neg = 0
for i, j in itertools.combinations(range(n), 2):
    if H[i] == H[j]:
        if F[i] == F[j]: pos_f += 1
        else: pos_hard += 1
    elif X[i] != X[j]: neg += 1
print(f"domains {n}; X {t.x_id.nunique()} H {t.h_id.nunique()} T {t.t_id.nunique()} F {t.f_id.nunique()}")
print(f"pairs: same-F easy {pos_f}, same-H diff-F hard {pos_hard}, diff-X negatives {neg}")
print("domains in H-groups>=2:", (t.groupby('h_id').size()>=2).sum(), t.groupby('h_id').size().loc[lambda x:x>=2].sum())
print("method", t.method.value_counts().to_dict(), "manual", t.ecod_manual_rep.value_counts().to_dict())
print("length", t.length.astype(int).describe().round(0).to_dict()); print("release", t.release_date.min(), t.release_date.max())
