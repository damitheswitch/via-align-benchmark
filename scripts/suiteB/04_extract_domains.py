"""HISTORICAL, DO NOT USE FOR NEW SETS. Step 4 of the first version of suites B and B2: download mmCIFs, cut ECOD domain ranges -> observed-residue sequence + PDB file.
It reads the ECOD ranges as author numbering. They are sequence numbering, so about a third of its domains hold wrong residues.
The published sets are cut by analysis/corrected_holdout/cut.py; see DATA_SOURCES.md. Kept as a record of the first version; runs only with HISTORICAL=1."""
import zlib, gemmi, pandas as pd, requests, re, sys, os, gzip, concurrent.futures as cf
if os.environ.get("HISTORICAL") != "1": sys.exit("historical extractor (author numbering): use analysis/corrected_holdout/cut.py, or set HISTORICAL=1 to repeat the first version")
cand, outdir, outtsv = sys.argv[1:4]
shard, nshard = (int(sys.argv[4]), int(sys.argv[5])) if len(sys.argv) > 5 else (0, 1)
hash_ = lambda x: zlib.crc32(x.encode())
cifdir = os.path.join(outdir, "cif"); pdbdir = os.path.join(outdir, "domains_all")
os.makedirs(cifdir, exist_ok=True); os.makedirs(pdbdir, exist_ok=True)
df = pd.read_csv(cand, sep="\t", dtype=str, keep_default_na=False).sort_values(["pdb","chain"])
df = df[df.pdb.map(lambda x: hash_(x) % nshard == shard)]
rx = re.compile(r"^([^:]+):(-?\d+)([A-Za-z]?)-(-?\d+)([A-Za-z]?)$")
def fetch(pdb):
    p = os.path.join(cifdir, pdb + ".cif.gz")
    if os.path.exists(p) and os.path.getsize(p) > 0: return p
    for _ in range(4):
        try:
            r = requests.get(f"https://files.rcsb.org/download/{pdb.upper()}.cif.gz", timeout=120)
            if r.status_code == 200:
                open(p, "wb").write(r.content); return p
        except Exception: pass
    return None
pdbs = sorted(df.pdb.unique())
with cf.ThreadPoolExecutor(8) as ex: paths = dict(zip(pdbs, ex.map(fetch, pdbs)))
print("downloaded", sum(v is not None for v in paths.values()), "/", len(pdbs))
rows = []
cache = {}
for r in df.itertuples():
    m = rx.match(r.pdb_range)
    p = paths.get(r.pdb)
    if not m or not p: continue
    if r.pdb not in cache:
        cache.clear()
        try:
            st = gemmi.read_structure(p); st.remove_hydrogens(); st.remove_alternative_conformations(); st.setup_entities()
            cache[r.pdb] = st
        except Exception as e:
            cache[r.pdb] = None
    st = cache[r.pdb]
    if st is None: continue
    ch, n1, i1, n2, i2 = m.groups()
    chain = next((c for c in st[0] if c.name == ch), None)
    if chain is None: continue
    s1 = (int(n1), i1.strip() or " "); s2 = (int(n2), i2.strip() or " ")
    inr = False; res = []
    for rr in chain:
        k = (rr.seqid.num, rr.seqid.icode)
        if k == s1: inr = True
        if inr and gemmi.find_tabulated_residue(rr.name) and gemmi.find_tabulated_residue(rr.name).is_amino_acid():
            res.append(rr)
        if k == s2 and inr: break
    else:
        if not inr: continue
    if not res: continue
    seq = "".join(gemmi.find_tabulated_residue(x.name).one_letter_code.upper() for x in res)
    seq = "".join(c if c.isalpha() else "X" for c in seq)
    # new structure, chain A, renumbered 1..N
    ns = gemmi.Structure(); ns.cell = st.cell; ns.spacegroup_hm = st.spacegroup_hm
    nm = gemmi.Model("1"); nc = gemmi.Chain("A")
    for i, x in enumerate(res, 1):
        y = gemmi.Residue(); y.name = x.name; y.seqid = gemmi.SeqId(i, " "); y.het_flag = "A"
        for a in x: y.add_atom(a)
        nc.add_residue(y)
    nm.add_chain(nc); ns.add_model(nm); ns.setup_entities()
    fn = f"{r.ecod_domain_id}.pdb"
    ns.write_pdb(os.path.join(pdbdir, fn))
    rows.append(dict(ecod_domain_id=r.ecod_domain_id, length=len(res), seq=seq, auth_first=f"{n1}{i1}", auth_last=f"{n2}{i2}", file=fn))
pd.DataFrame(rows).to_csv(outtsv, sep="\t", index=False)
print("extracted", len(rows), "of", len(df))
