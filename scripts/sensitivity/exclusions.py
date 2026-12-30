"""Lists the B2 domains with an incomplete backbone and with |coordinate| >= 1000 A, and repeats the DaliLite length check on the corrected table.
DaliLite leaves out residues without N, CA, C and O, so its length must equal the number of complete residues. Usage: python -I exclusions.py WORK_DIR PROJECT_DIR OUT_DIR"""
import collections, json, os, sys; import pandas as pd
W, P, O = sys.argv[1:4]; D = f"{W}/data/b2fix/dom"; r = []
for f in sorted(os.listdir(D)):
    bb = collections.defaultdict(set); big = 0.0
    for l in open(f"{D}/{f}"):
        if l[:6] in ("ATOM  ", "HETATM"): bb[l[22:27]].add(l[12:16].strip()); big = max(big, *(abs(float(l[k:k + 8])) for k in (30, 38, 46)))
    r.append((f[:-4], sum("CA" in x for x in bb.values()), sum({"N", "CA", "C", "O"} <= x for x in bb.values()), big))
d = pd.DataFrame(r, columns="domain_id residues_with_CA complete_backbone_residues max_abs_coord".split()).set_index("domain_id"); d["incomplete_backbone"] = d.residues_with_CA != d.complete_backbone_residues; d["large_coordinate"] = d.max_abs_coord >= 1000
L = {x.strip()[:-4] for x in open(f"{P}/results/confirmation/b2_provenance_audit_r1/reruns/large_coordinates/files.tsv").read().split("\n")[1:] if x.strip()}
assert len(d) == 1708 and set(d.index[d.large_coordinate]) == L and d.incomplete_backbone.sum() == 23 and d.large_coordinate.sum() == 26
d[d.incomplete_backbone | d.large_coordinate].to_csv(f"{O}/excluded_domains.tsv", sep="\t", float_format="%.3f")
def lengths(p):
    x = pd.read_csv(p, sep="\t", dtype=str, keep_default_na=False, usecols=["file1", "file2", "z", "nres1", "nres2"]); x = x[(x.z != "NA") & (x.z.str.count(r"\.") == 1)]
    u = pd.concat([x[["file1", "nres1"]].set_axis(["i", "l"], axis=1), x[["file2", "nres2"]].set_axis(["i", "l"], axis=1)]); u["i"] = u.i.str[:-4]; u["l"] = u.l.astype(int); g = u.groupby(["i", "l"]).size().reset_index(name="rows"); g["complete"] = g.i.map(d.complete_backbone_residues); g["ca"] = g.i.map(d.residues_with_CA)
    b = g[g.l != g.complete]; return dict(ids_with_a_length=int(g.i.nunique()), ids_with_two_lengths=int((g.groupby("i").size() > 1).sum()), mismatched_ids=b.to_dict("records"))
five = ["e9e5c0t1", "e9e5c0u1", "e9e5c5d2", "e9sobR1", "e9y6s7L2"]; R = f"{W}/results/b2fix/dali"
res = dict(incomplete=int(d.incomplete_backbone.sum()), large=int(d.large_coordinate.sum()), both=int((d.incomplete_backbone & d.large_coordinate).sum()), union=int((d.incomplete_backbone | d.large_coordinate).sum()), five_ids=d.loc[five].reset_index().to_dict("records"), raw_table=lengths(f"{R}/dali_results.tsv"), corrected_table=lengths(f"{R}/dali_results_corrected.tsv"))
json.dump(res, open(f"{O}/dali_length_check.json", "w"), indent=1, default=str); print(json.dumps(res, indent=1, default=str))
