"""Inputs for the embedding tools: the 1,708 corrected main-holdout domains, moved so that every coordinate fits within +-999 A, chain id A, plus the FASTA of resolved residues.
Usage: python -I prepare_inputs.py RELEASE_DATA OUT"""
import sys, tarfile, io, os, hashlib, json
import numpy as np, csv
csv.field_size_limit(10**9)
R, O = sys.argv[1:3]; os.makedirs(O + "/pdb", exist_ok=True)
T = {"ALA":"A","ARG":"R","ASN":"N","ASP":"D","CYS":"C","GLN":"Q","GLU":"E","GLY":"G","HIS":"H","ILE":"I","LEU":"L","LYS":"K","MET":"M","PHE":"F","PRO":"P","SER":"S","THR":"T","TRP":"W","TYR":"Y","VAL":"V","MSE":"M","SEC":"U","PYL":"O"}
dom = {r["domain_id"]: r for r in csv.DictReader(open(R + "/suiteB2_domains.tsv", encoding="utf8"), delimiter="\t")}
rep = dict(domains=0, shifted=[], max_abs_after=0.0, seq_differs=[], non_atom_lines=0, chains_in=set()); fa = []; seen = set()
with tarfile.open(R + "/suiteB2_domains.tar.gz") as t:
    for m in t:
        if not m.isfile() or not m.name.endswith(".pdb"): continue
        d = os.path.basename(m.name)[:-4]; assert d in dom and d not in seen, d; seen.add(d)
        L = [l for l in t.extractfile(m).read().decode().splitlines()]; A = [l for l in L if l.startswith(("ATOM", "HETATM"))]; rep["non_atom_lines"] += len(L) - len(A)
        xyz = np.array([[float(l[30:38]), float(l[38:46]), float(l[46:54])] for l in A]); assert np.isfinite(xyz).all()
        if np.abs(xyz).max() > 999: s = np.round(xyz.mean(0)); xyz = xyz - s; rep["shifted"].append(d)
        rep["max_abs_after"] = max(rep["max_abs_after"], float(np.abs(xyz).max())); assert np.abs(xyz).max() <= 999, d
        rep["chains_in"].add(len({l[21] for l in A})); seq, last = [], None
        for l in A:
            if l[12:16].strip() == "CA" and l[21:27] != last: seq.append(T.get(l[17:20].strip(), "X")); last = l[21:27]
        seq = "".join(seq)
        if seq != dom[d]["seq"]: rep["seq_differs"].append([d, len(seq), len(dom[d]["seq"]), sum(a != b for a, b in zip(seq, dom[d]["seq"]))])
        out = "\n".join(l[:21] + "A" + l[22:30] + "%8.3f%8.3f%8.3f" % tuple(c) + l[54:] for l, c in zip(A, xyz)) + "\nTER\nEND\n"
        open(f"{O}/pdb/{d}.pdb", "w", newline="\n").write(out); fa.append((d, seq)); rep["domains"] += 1
assert seen == set(dom) and len(seen) == 1708
fa.sort(); open(O + "/b2.fasta", "w", newline="\n").write("".join(f">{d}\n{s}\n" for d, s in fa))
rep["chains_in"] = sorted(rep["chains_in"]); rep["max_len"] = max(len(s) for _, s in fa); rep["over_512"] = sum(len(s) > 512 for _, s in fa); rep["over_1022"] = sum(len(s) > 1022 for _, s in fa); rep["with_X"] = sum("X" in s for _, s in fa)
rep["fasta_sha256"] = hashlib.sha256(open(O + "/b2.fasta", "rb").read()).hexdigest(); h = hashlib.sha256()
for d, _ in fa: h.update(open(f"{O}/pdb/{d}.pdb", "rb").read())
rep["pdb_sha256_concat"] = h.hexdigest(); json.dump(rep, open(O + "/inputs.json", "w"), indent=1); print({k: (len(v) if isinstance(v, list) and len(v) > 12 else v) for k, v in rep.items()})
