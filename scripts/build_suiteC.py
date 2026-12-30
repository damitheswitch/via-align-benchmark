"""Suite C dataset: natural disordered-tail dose response.

For each Pfam family, find
  * tailed queries: reviewed UniProt proteins whose AFDB model has the Pfam domain
    and a contiguous low-pLDDT (<60) terminal stretch >= MIN_TAIL residues adjacent to it;
  * targets: other reviewed proteins in the same family whose AFDB model is compact
    (domain covers >= 60% of the chain, mean pLDDT >= 80).
Queries are written as truncation series: domain core (Pfam span +-10) plus the first
t residues of the natural tail, t in TAILS. Coordinates and pLDDT are untouched, header
(TITLE line naming AlphaFold) kept so via-align treats the file as a model.

Usage: python build_suiteC.py OUTDIR
"""
import json, os, sys, time, random
import requests
import numpy as np

FAMILIES = ["PF00069", "PF00076", "PF00018", "PF00595", "PF00046", "PF00439", "PF00013",
            "PF00071", "PF00240", "PF00085", "PF00169", "PF00017", "PF00498", "PF00533",
            "PF00307", "PF00250", "PF01852", "PF00385", "PF00168", "PF00917", "PF00651",
            "PF00619", "PF00531", "PF00036", "PF00042", "PF00102", "PF00010", "PF00412",
            "PF00627", "PF02178"]
TAILS = [0, 25, 50, 100, 200, 400]
MIN_TAIL = 100
CUT = 60.0
PAD = 10
MAX_PROT = 120         # proteins scanned per family
MAX_Q, MAX_T = 4, 3    # per family
S = requests.Session()
S.headers["User-Agent"] = "structure-benchmark-script"
random.seed(7)


def get(url, **kw):
    for i in range(10):
        try:
            r = S.get(url, timeout=60, **kw)
            if r.status_code == 404 and "interpro" not in url:
                return None
            r.raise_for_status()
            return r
        except Exception:
            time.sleep(min(60, 3 * (i + 1)))
    print("WARN giving up on", url, flush=True)
    return None


def family_members(pf):
    url = f"https://www.ebi.ac.uk/interpro/api/protein/reviewed/entry/pfam/{pf}/?page_size=50"
    out = []
    while url and len(out) < 300:
        r = get(url)
        if r is None:
            break
        js = r.json()
        for res in js["results"]:
            md = res["metadata"]
            locs = []
            for e in res.get("entries", []):
                for loc in e.get("entry_protein_locations") or []:
                    for fr in loc["fragments"]:
                        locs.append((fr["start"], fr["end"]))
            if locs:
                out.append(dict(acc=md["accession"], length=int(md["length"]),
                                org=(md.get("source_organism") or {}).get("scientificName", ""),
                                doms=sorted(locs)))
        url = js.get("next")
    return out


def afdb_pdb(acc, cache):
    path = os.path.join(cache, f"{acc}.pdb")
    if os.path.exists(path):
        return path
    r = get(f"https://alphafold.ebi.ac.uk/api/prediction/{acc}")
    if r is None:
        return None
    js = r.json()
    if not js:
        return None
    rec = js[0]
    if rec.get("uniprotAccession") != acc or rec.get("uniprotStart", 1) != 1:
        return None  # fragment models of long proteins: skip
    p = get(rec["pdbUrl"])
    if p is None:
        return None
    with open(path, "w") as f:
        f.write(p.text)
    return path


def read_model(path):
    header, atoms = [], []
    for line in open(path):
        if line.startswith(("ATOM", "HETATM")):
            atoms.append(line)
        elif line.startswith(("HEADER", "TITLE", "COMPND", "SOURCE", "REMARK", "EXPDTA")):
            header.append(line)
    resnum = np.array([int(l[22:26]) for l in atoms])
    plddt = {}
    for l in atoms:
        if l[12:16].strip() == "CA":
            plddt[int(l[22:26])] = float(l[60:66])
    return header, atoms, resnum, plddt


def write_sub(header, atoms, resnum, lo, hi, out):
    keep = [a for a, r in zip(atoms, resnum) if lo <= r <= hi]
    with open(out, "w") as f:
        f.writelines(header)
        f.writelines(keep)
        f.write("TER\nEND\n")


def low_run(plddt, start, step, n):
    """Length of contiguous low-pLDDT run starting at residue `start`, walking by step."""
    k, r = 0, start
    while 1 <= r <= n and plddt.get(r, 100) < CUT:
        k += 1
        r += step
    return k


def main(outdir):
    cache = os.path.join(outdir, "afdb_cache"); os.makedirs(cache, exist_ok=True)
    qdir = os.path.join(outdir, "queries"); os.makedirs(qdir, exist_ok=True)
    tdir = os.path.join(outdir, "targets"); os.makedirs(tdir, exist_ok=True)
    manifest = []
    for pf in FAMILIES:
        mem = family_members(pf)
        random.shuffle(mem)
        # single-domain-of-this-family proteins only
        mem = [m for m in mem if len(m["doms"]) == 1][:MAX_PROT]
        nq = nt = 0
        for m in mem:
            if nq >= MAX_Q and nt >= MAX_T:
                break
            ds, de = m["doms"][0]
            dlen = de - ds + 1
            want_q = nq < MAX_Q and m["length"] - dlen >= MIN_TAIL + PAD
            want_t = nt < MAX_T
            if m["length"] > 2700:
                continue
            path = afdb_pdb(m["acc"], cache)
            if path is None:
                continue
            header, atoms, resnum, plddt = read_model(path)
            n = m["length"]
            core_lo, core_hi = max(1, ds - PAD), min(n, de + PAD)
            core_pl = np.mean([plddt.get(r, 0) for r in range(ds, de + 1)])
            if core_pl < 70:
                continue
            tail, side = 0, "C"
            if want_q:
                c_tail = low_run(plddt, core_hi + 1, +1, n)
                n_tail = low_run(plddt, core_lo - 1, -1, n)
                side, tail = ("C", c_tail) if c_tail >= n_tail else ("N", n_tail)
            if want_q and tail >= MIN_TAIL:
                files = {}
                for t in TAILS:
                    if t > tail:
                        continue
                    lo, hi = (core_lo, core_hi + t) if side == "C" else (core_lo - t, core_hi)
                    out = os.path.join(qdir, f"{pf}_{m['acc']}_t{t:03d}.pdb")
                    write_sub(header, atoms, resnum, lo, hi, out)
                    files[t] = out
                manifest.append(dict(role="query", family=pf, acc=m["acc"], org=m["org"],
                                     dom=[ds, de], length=n, side=side, natural_tail=tail,
                                     core_plddt=round(float(core_pl), 1), files=files))
                nq += 1
            elif want_t and core_pl >= 80:
                # target = the confident domain alone, cut out of the model
                out = os.path.join(tdir, f"{pf}_{m['acc']}_dom.pdb")
                write_sub(header, atoms, resnum, core_lo, core_hi, out)
                manifest.append(dict(role="target", family=pf, acc=m["acc"], org=m["org"],
                                     dom=[ds, de], length=n, core_plddt=round(float(core_pl), 1), file=out))
                nt += 1
        print(pf, "queries", nq, "targets", nt, flush=True)
    with open(os.path.join(outdir, "suiteC_manifest.json"), "w") as f:
        json.dump(manifest, f, indent=1)
    print("total", sum(m["role"] == "query" for m in manifest), "queries,",
          sum(m["role"] == "target" for m in manifest), "targets")


if __name__ == "__main__":
    main(sys.argv[1])
