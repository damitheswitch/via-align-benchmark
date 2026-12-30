"""Suite D1: cut the circular-permutation (and control) pairs into single-chain PDB files.

Reads data/cp_pairs.tsv; downloads mmCIF from RCSB; keeps the named author chain,
optionally trimmed to the SCOP domain range given in the note ("dXXXXn(626-756)");
writes OUT/structs/<pdb>_<chain>[_<range>].pdb and OUT/pairs_meta.tsv.
Usage: python build_suiteD.py CP_PAIRS.tsv OUTDIR
"""
import gzip, io, os, re, sys, time
import gemmi, requests
import pandas as pd

src, out = sys.argv[1], sys.argv[2]
sdir = os.path.join(out, "structs"); cdir = os.path.join(out, "cif")
os.makedirs(sdir, exist_ok=True); os.makedirs(cdir, exist_ok=True)
df = pd.read_csv(src, sep="\t")


def fetch(pdb):
    p = os.path.join(cdir, f"{pdb.lower()}.cif.gz")
    if not os.path.exists(p):
        for i in range(4):
            r = requests.get(f"https://files.rcsb.org/download/{pdb.upper()}.cif.gz", timeout=60)
            if r.ok:
                open(p, "wb").write(r.content); break
            time.sleep(2 * (i + 1))
    return p


def parse_rng(s):
    """'626-756' or '1S-104S' or '' -> (start, icode, end, icode) or None."""
    if not s or s == "-":
        return None
    m = re.match(r"^(-?\d+)([A-Z]?)-(-?\d+)([A-Z]?)$", s.split(",")[0])
    return (int(m.group(1)), m.group(2), int(m.group(3)), m.group(4)) if m else None


def domain_ranges(note, pdb1, pdb2):
    """Pull SCOP domain ranges for each pdb from the note, if any."""
    rng = {}
    for sid, r in re.findall(r"d(\w{4})\w\w?\(([^)]*)\)", note or ""):
        rng.setdefault(sid.upper(), r)
    return rng.get(pdb1.upper()), rng.get(pdb2.upper())


def cut(pdb, chain, rng):
    st = gemmi.read_structure(fetch(pdb))
    st.setup_entities(); st.remove_ligands_and_waters(); st.remove_hydrogens()
    model = st[0]
    names = [c.name for c in model]
    ch = chain if chain in names else None
    if ch is None:  # author vs label chain mismatch: try subchain match
        for c in model:
            if c.get_polymer() and c.get_polymer().subchain_id() == chain:
                ch = c.name; break
    if ch is None:
        return None, f"chain {chain} not in {names}"
    r = parse_rng(rng)
    tag = f"{pdb.lower()}_{ch}" + (f"_{rng.replace('-', 'to')}" if r else "")
    path = os.path.join(sdir, tag + ".pdb")
    if not os.path.exists(path):
        ns = gemmi.Structure(); ns.cell = st.cell; ns.spacegroup_hm = st.spacegroup_hm
        nm = gemmi.Model("1"); nc = gemmi.Chain("A")
        on = r is None
        for res in model[ch]:
            if r and res.seqid.num == r[0] and (res.seqid.icode.strip() == r[1]):
                on = True
            if on and res.het_flag != "H":
                nc.add_residue(res)
            if r and res.seqid.num == r[2] and (res.seqid.icode.strip() == r[3]):
                on = False
        if len(nc) < 20:
            return None, f"only {len(nc)} residues after cut {rng}"
        nm.add_chain(nc); ns.add_model(nm)
        ns.write_pdb(path)
    return path, ""


rows = []
for x in df.itertuples():
    r1, r2 = domain_ranges(x.note, x.pdb1, x.pdb2)
    p1, e1 = cut(x.pdb1, str(x.chain1), r1)
    p2, e2 = cut(x.pdb2, str(x.chain2), r2)
    rows.append(dict(file1=p1, file2=p2, pdb1=x.pdb1, pdb2=x.pdb2, cp_type=x.cp_type,
                     family=x.family, tier=re.search(r"tier=(\w+)", x.note).group(1) if "tier=" in str(x.note) else "",
                     err=(e1 + " " + e2).strip()))
m = pd.DataFrame(rows)
m.to_csv(os.path.join(out, "pairs_meta.tsv"), sep="\t", index=False)
ok = m.dropna(subset=["file1", "file2"])
ok[["file1", "file2"]].to_csv(os.path.join(out, "pairs.tsv"), sep="\t", index=False, header=False)
print(len(ok), "of", len(m), "pairs built"); print(m[m.err != ""][["pdb1", "pdb2", "err"]].to_string())
