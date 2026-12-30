"""Suite B2: cut each candidate ECOD domain out of its SEQRES (seqid_range) and drop those with >= 30% identity over >= 50% of the domain
to any chain in PDB entries released up to the cut-off, so that only novel domains are downloaded. The same filter is applied again later to
the residues seen in the coordinates (suiteB/05). Domains whose SEQRES is not found are KEPT (decided by the later filter).
Usage: python -I prefilter.py CAND1 SEQRES_GZ PRECUT_FA OUT_CAND"""
import gzip, re, subprocess, sys
import pandas as pd
cand, seqres, pre, out = sys.argv[1:5]
d = pd.read_csv(cand, sep="\t", dtype=str, keep_default_na=False); want = {f"{p}_{c}" for p, c in zip(d.pdb, d.chain)}; S = {}; h = None
with gzip.open(seqres, "rt") as f:
    for l in f:
        if l[0] == ">": h = l[1:].split()[0]; h = h.split("_")[0].lower() + "_" + h.split("_", 1)[1]
        elif h in want: S[h] = l.strip()
rx = re.compile(r"^[^:]+:(\d+)-(\d+)$"); seq = {}
for i, p, c, r in zip(d.ecod_domain_id, d.pdb, d.chain, d.seqid_range):
    m = rx.match(r); s = S.get(f"{p}_{c}")
    if m and s: seq[i] = s[int(m[1]) - 1:int(m[2])]
seq = {i: s for i, s in seq.items() if s}
short = {i for i, s in seq.items() if len(s) < 40}
with open("pre_dom.fa", "w") as f: f.writelines(f">{i}\n{s}\n" for i, s in seq.items() if i not in short)
subprocess.run(f"mmseqs easy-search pre_dom.fa {pre} pre_hits.m8 tmp_pre --min-seq-id 0.3 -c 0.5 --cov-mode 2 -e 1e-3 -s 7.5 --threads 16 -v 1 --format-output query,target,pident,qcov,tcov,evalue", shell=True, check=True)
bad = {l.split("\t", 1)[0] for l in open("pre_hits.m8")}; k = d[~d.ecod_domain_id.isin(bad | short)]
print(f"candidates {len(d)}; SEQRES found {len(seq)}; shorter than 40 {len(short)}; similar to older PDB {len(bad)}; kept {len(k)} in {k.pdb.nunique()} entries"); k.to_csv(out, sep="\t", index=False)
