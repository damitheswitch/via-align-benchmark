"""Ledger of the 26 B2 files whose coordinates reach 1000 A: checksum of the file every tool but DaliLite read, the whole-angstrom translation, and checksum of the moved file that DaliLite read in the corrected run.
The moved files are made here again with the rule of large_coordinate_test.sh (rounded mean of the ATOM records); the run itself kept no checksums. Usage: python -I large_coordinate_ledger.py FILES.tsv DOMAIN_FOLDER OUT.tsv"""
import sys, hashlib, numpy as np, pandas as pd
F, D, O = sys.argv[1:4]; h = lambda b: hashlib.sha256(b).hexdigest(); xyz = lambda l: [float(l[i:i + 8]) for i in (30, 38, 46)]; rows = []
for f in pd.read_csv(F, sep="\t").file:
    raw = open(f"{D}/{f}", "rb").read(); L = raw.decode("ascii").splitlines(True); at = [l for l in L if l[:6] in ("ATOM  ", "HETATM")]; A = np.array([xyz(l) for l in at]); s = np.round(np.mean([xyz(l) for l in L if l[:4] == "ATOM"], 0))
    M = [l[:30] + "".join("%8.3f" % (c - m) for c, m in zip(xyz(l), s)) + l[54:] if l[:6] in ("ATOM  ", "HETATM") else l for l in L]; B = np.array([xyz(l) for l in M if l[:6] in ("ATOM  ", "HETATM")])
    assert np.abs(A).max() >= 999.9995 and np.abs(B).max() <= 999 and np.abs(A - s - B).max() < 1e-6, f
    rows.append((f, h(raw), *(-s).astype(int), h("".join(M).encode()), round(np.abs(A).max(), 3), round(np.abs(B).max(), 3)))
d = pd.DataFrame(rows, columns="file sha256_original shift_x shift_y shift_z sha256_moved largest_coordinate_original largest_coordinate_moved".split()); d.insert(1, "read_by_original", "every tool except DaliLite"); d.insert(6, "read_by_moved", "DaliLite, corrected run"); assert len(d) == 26; d.to_csv(O, sep="\t", index=False); print(d.iloc[:4].to_string())
