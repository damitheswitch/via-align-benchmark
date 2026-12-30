"""Suite C3: natural disordered tails on HARD pairs (external review: Suite C used same-family targets, where the signal is strong).
Fixed before any tool was run:
- queries: the Suite C truncation series (same files: domain core + first t residues of the natural AlphaFold tail);
- superfamily of a Pfam family: best MMseqs2 hit of the query cores in SCOPe40 (E <= 1e-3, covering at least half of both: without this rule the UBA domain PF00627 was labelled kinase, found before any score was read), majority vote over queries; no structure tool is used;
- hard targets: SCOPe40 domains of that superfamily but another SCOP family, up to 12 per Pfam family (random), 40-600 residues;
- negatives: 30 random SCOPe40 domains per query from another fold (classes a-d);
- cut-off: 1% false positives on the tail-free (t=0) negatives, then held fixed; main outcome: recall at tail t minus recall of the same pairs at t=0,
  CI by resampling Pfam families; secondary: cut-off set again at each t, and score change.
Usage: python -I build_suiteC3.py WORK_DIR   (needs mmseqs on PATH)
"""
import json, os, random, re, subprocess, sys, collections
import pandas as pd
W = sys.argv[1]; O = f"{W}/suiteC3"; os.makedirs(O, exist_ok=True); rng = random.Random(41)
AA = dict(zip("ALA ARG ASN ASP CYS GLN GLU GLY HIS ILE LEU LYS MET PHE PRO SER THR TRP TYR VAL".split(), "ARNDCQEGHILKMFPSTWYV"))
seq = lambda p: "".join(AA.get(l[17:20], "X") for l in open(p) if l.startswith("ATOM") and l[12:16].strip() == "CA")
q = [m for m in json.load(open(f"{W}/suiteC/suiteC_manifest.json")) if m["role"] == "query"]
lab = pd.read_csv(f"{W}/data/scope/labels.tsv", sep="\t").set_index("sid"); have = {f[:-4] for f in os.listdir(f"{W}/data/scope/dom")}; lab = lab[lab.index.isin(have)]
with open(f"{O}/core.fa", "w") as f:
    for m in q: f.write(f">{m['family']}_{m['acc']}\n{seq(m['files']['0'])}\n")
subprocess.run(["mmseqs", "easy-search", f"{O}/core.fa", f"{W}/data/scope/astral-40.fa", f"{O}/core.m8", f"{O}/tmp", "-s", "7.5", "-e", "0.001", "--format-output", "query,target,evalue,bits", "--cov-mode", "0", "-c", "0.5", "-v", "1"], check=True)
h = pd.read_csv(f"{O}/core.m8", sep="\t", names="q t e bits".split()); h = h[h.t.isin(lab.index)].sort_values("e").drop_duplicates("q"); h["sf"] = h.t.map(lab.superfamily); h["pf"] = h.q.str[:7]
sf = h.groupby("pf").sf.agg(lambda s: s.value_counts().index[0]).to_dict(); fam = h[h.sf == h.pf.map(sf)].assign(f=lambda d: d.t.map(lab.family)).groupby("pf").f.agg(set).to_dict()
size = {s: sum(1 for l in open(f"{W}/data/scope/dom/{s}.ent") if l.startswith("ATOM") and l[12:16].strip() == "CA") for s in lab.index[lab.superfamily.isin(sf.values())]}
hard = {}
for pf, s in sorted(sf.items()):
    c = sorted(x for x in lab.index[(lab.superfamily == s) & ~lab.family.isin(fam[pf])] if 40 <= size[x] <= 600); hard[pf] = rng.sample(c, min(12, len(c)))
neg_all = sorted(lab.index[lab["class"].isin(list("abcd"))]); rows = []
for m in q:
    pf = m["family"]
    if not hard.get(pf): continue
    fold = sf[pf].rsplit(".", 1)[0]; neg = []
    while len(neg) < 30:
        x = rng.choice(neg_all)
        if lab.fold[x] != fold and x not in neg: neg.append(x)
    for t, p in m["files"].items():
        for x, k in [(x, 1) for x in hard[pf]] + [(x, 0) for x in neg]: rows.append((os.path.basename(p), x, pf, m["acc"], int(t), k, sf[pf]))
d = pd.DataFrame(rows, columns="qfile target family acc tail hard superfamily".split()); d.to_csv(f"{O}/pairs_meta.tsv", sep="\t", index=False)
for sub, names, src, ext in (("q", d.qfile.unique(), f"{W}/suiteC/queries", ""), ("t", d.target.unique(), f"{W}/data/scope/dom", ".ent"), ("all", [], "", "")):
    os.makedirs(f"{O}/{sub}", exist_ok=True)
    for n in names:
        for s2 in (sub, "all"):
            os.makedirs(f"{O}/{s2}", exist_ok=True); l = f"{O}/{s2}/{n}{'.pdb' if ext else ''}"
            if not os.path.lexists(l): os.symlink(os.path.realpath(f"{src}/{n}{ext}"), l)
for t, g in d.groupby("tail"):
    os.makedirs(f"{O}/q{t:03d}", exist_ok=True)
    for n in g.qfile.unique():
        if not os.path.lexists(f"{O}/q{t:03d}/{n}"): os.symlink(os.path.realpath(f"{W}/suiteC/queries/{n}"), f"{O}/q{t:03d}/{n}")
(d.qfile + "\t" + d.target + ".pdb").to_csv(f"{O}/dali_pairs.tsv", index=False, header=False)
print("families without an assignment:", sorted({m["family"] for m in q} - set(sf)), "| without another SCOP family:", [p for p in sf if not hard[p]])
print(d[d["tail"] == 0].groupby("hard").size().to_dict(), "pairs at t=0;", len(d), "in total;", d.acc.nunique(), "proteins,", d.family.nunique(), "families,", d.superfamily.nunique(), "superfamilies"); print(d[d.hard == 1].groupby("tail").agg(pairs=("target", "size"), proteins=("acc", "nunique"), families=("family", "nunique")))
print({p: (sf[p], len(hard[p])) for p in hard})