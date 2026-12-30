"""Suite G (alignment accuracy vs manual reference alignments, MALIDUP + MALISAM) - input builder.
Stages (run with python -I):
  parse  SUITEG_DIR                 raw/pg/*/*.html  -> pairs_raw.tsv   (pair, domain files, manual alignment strings)
  check  SUITEG_DIR                 after the domain PDBs are in pdb/ : residue-letter check, writes pairs.tsv (used), excluded.tsv,
                                    q/ t/ (renumbered 1..n CA-complete .ent copies of each domain), ref.tsv (reference residue pairs, 1-based indices)
Downloaded files are untrusted data: only parsed as text here, never executed.
"""
import glob, os, re, sys
import pandas as pd

AA3 = {"ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C", "GLN": "Q", "GLU": "E", "GLY": "G", "HIS": "H", "ILE": "I", "LEU": "L", "LYS": "K",
       "MET": "M", "PHE": "F", "PRO": "P", "SER": "S", "THR": "T", "TRP": "W", "TYR": "Y", "VAL": "V", "MSE": "M"}


def parse(D):
    rows = []
    for s in ("malidup", "malisam"):
        for f in sorted(glob.glob(f"{D}/raw/pg/{s}/*.html")):
            h = open(f, errors="replace").read()
            m = re.search(r"pdbid1=([^&'\"]+)&(?:amp;)?pdbid2=([^&'\"]+)&(?:amp;)?aln=[^'\"]*\.manual\.ali", h)
            i0 = re.search(r"MANUAL alignment", h, re.I); i1 = re.search(r"(?:DALI|TM|FAST) alignment", h, re.I)
            if not (i0 and i1 and m):
                rows.append(dict(set=s, pair=os.path.basename(f)[:-5], note=f"parse failure: marker/link missing ({len(h)} bytes)")); continue
            txt = re.sub(r"<[^>]+>", "\n", h[i0.start():i1.start()])
            lines = [x.strip() for x in txt.splitlines() if x.strip() and not x.strip().startswith(("MANUAL", "superposition", "PDB format", "colored", "aligned motifs", "whole structures"))]
            seqs = [x for x in lines if len(x.split()) == 2 and re.fullmatch(r"[A-Za-z-]+", x.split()[1])]
            if not m or len(seqs) != 2:
                rows.append(dict(set=s, pair=os.path.basename(f)[:-5], note=f"parse failure m={bool(m)} seqs={len(seqs)}")); continue
            (n1, s1), (n2, s2) = (x.split() for x in seqs)
            rows.append(dict(set=s, pair=os.path.basename(f)[:-5], url1=m[1], url2=m[2], name1=n1, name2=n2, aln1=s1, aln2=s2, note=""))
    d = pd.DataFrame(rows); d.to_csv(f"{D}/pairs_raw.tsv", sep="\t", index=False)
    print(d.groupby("set").size(), "\nparse failures:", (d.note != "").sum())


def read_ca(path):
    """Residues of the first chain in file order, with N, CA, C, O (and CB) records kept for the output copy. Returns list of (aa, [atom lines])."""
    res, key, chain0 = [], None, None
    for l in open(path, errors="replace"):
        if not l.startswith(("ATOM", "HETATM")): continue
        if l.startswith("HETATM") and l[17:20] != "MSE": continue
        alt = l[16]
        if alt not in " A": continue
        ch = l[21]
        if chain0 is None: chain0 = ch
        if ch != chain0: continue
        k = (l[22:27], l[17:20])
        if k != key: res.append((AA3.get(l[17:20], "X"), [])); key = k
        res[-1][1].append(l)
    return res


def check(D):
    P = pd.read_csv(f"{D}/pairs_raw.tsv", sep="\t", dtype=str).fillna("")
    P = P[P.note == ""]
    for d in ("q", "t"): os.makedirs(f"{D}/{d}", exist_ok=True)
    used, excl, ref = [], [], []
    for r in P.itertuples():
        f1, f2 = [f"{D}/pdb/{r.set}/{x.split('/')[-1]}" for x in (r.url1, r.url2)]
        why = None
        if not (os.path.exists(f1) and os.path.exists(f2)): why = "domain PDB not downloaded (40 MB download cap)"
        else:
            R1, R2 = read_ca(f1), read_ca(f2)
            a1, a2 = r.aln1, r.aln2
            if len(a1) != len(a2): why = "alignment strings differ in length"
            else:
                i = j = 0; pairs = []; bad = 0
                s1 = "".join(x[0] for x in R1); s2 = "".join(x[0] for x in R2)
                for c1, c2 in zip(a1, a2):
                    if c1 != "-": i += 1
                    if c2 != "-": j += 1
                    if c1 != "-" and c2 != "-" and c1.isupper() and c2.isupper():  # upper-case = aligned in the manual alignment
                        pairs.append((i, j))
                if i != len(R1) or j != len(R2): why = f"residue count mismatch: aln {i}/{j} vs pdb {len(R1)}/{len(R2)}"
                else:
                    g1 = a1.replace("-", ""); g2 = a2.replace("-", "")
                    mm = sum(1 for k, (x, y) in enumerate(zip(g1.upper(), s1)) if x != y and y != "X") + sum(1 for k, (x, y) in enumerate(zip(g2.upper(), s2)) if x != y and y != "X")
                    pm = sum(1 for p, q in pairs if g1[p - 1].upper() != s1[p - 1] and s1[p - 1] != "X") + sum(1 for p, q in pairs if g2[q - 1].upper() != s2[q - 1] and s2[q - 1] != "X")
                    if mm: why = f"letter mismatch at {mm} residues ({pm} at aligned positions)"
                    elif not pairs: why = "no aligned pairs in reference"
        if why: excl.append(dict(set=r.set, pair=r.pair, reason=why)); continue
        name = f"{r.set[3:7]}_{r.pair}"
        for R, d, tag in ((R1, "q", "1"), (R2, "t", "2")):
            with open(f"{D}/{d}/{name}.ent", "w") as o:
                n = 0
                for aa, at in R:
                    n += 1
                    for l in at: o.write(l[:22] + f"{n:4d}" + " " + l[27:])  # renumber 1..n, no insertion codes
                o.write("END\n")
        used.append(dict(set=r.set, pair=r.pair, name=name, len1=len(R1), len2=len(R2), n_ref=len(pairs)))
        ref += [dict(name=name, i=p, j=q) for p, q in pairs]
    pd.DataFrame(used).to_csv(f"{D}/pairs.tsv", sep="\t", index=False)
    pd.DataFrame(excl, columns=["set", "pair", "reason"]).to_csv(f"{D}/excluded.tsv", sep="\t", index=False)
    pd.DataFrame(ref).to_csv(f"{D}/ref.tsv", sep="\t", index=False)
    U = pd.DataFrame(used)
    print("used:\n", U.groupby("set").size(), "\nexcluded:", len(excl)); print(pd.DataFrame(excl, columns=["set", "pair", "reason"]).assign(r=lambda x: x.reason.str.split(":").str[0].str.replace(r"\d+", "N", regex=True)).groupby(["set", "r"]).size())


if __name__ == "__main__":
    {"parse": parse, "check": check}[sys.argv[1]](sys.argv[2])
