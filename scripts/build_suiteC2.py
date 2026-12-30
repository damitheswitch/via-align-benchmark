"""Suite C2 inputs: natural disordered loops INSIDE a domain (Suite C tested terminal tails).
Query: reviewed protein whose Pfam domain (one match, AFDB model) holds a contiguous internal stretch of >= 50 residues with pLDDT < 60,
  >= 40 residues from both domain ends, the rest of the domain having mean pLDDT >= 80. The query is the domain +-10 residues.
  Versions k = 0, 25, 50, 100, 200, full: the loop is shortened from its middle to k residues (k = 0: loop removed); nothing else changes.
  full = the whole loop when it is longer than the largest k written.
Target: same family, domain mean pLDDT >= 80, no internal low stretch >= 15 residues. Only labels and pLDDT are used to choose, never tool output.
Members are scanned from the longest domain match down for queries (insertions lengthen the match) and at random for targets.
Usage: python -I build_suiteC2.py OUT_DIR AFDB_CACHE
"""
import json, os, random, sys
from concurrent.futures import ThreadPoolExecutor
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from build_suiteC import afdb_pdb, family_members, read_model

FAMS = ("PF00069 PF00443 PF00102 PF00270 PF00176 PF00063 PF00225 PF00454 PF00149 PF00503 PF00122 PF00012 PF00782 PF00617 PF00621 "
        "PF00620 PF00566 PF00169 PF00168 PF00071 PF00017 PF00595 PF00651 PF00004 PF00089 PF00067 PF00413 PF00481 PF00648 PF00856 "
        "PF00628 PF00104 PF00233 PF00211 PF00091 PF00118 PF00133 PF00152 PF00179 PF00704").split()
# second list, added before any tool was run on these inputs because the first gave only 23 queries from 9 families
FAMS += ("PF00001 PF00002 PF00003 PF00083 PF07690 PF00664 PF00005 PF00209 PF00324 PF00999 PF01061 PF00916 PF01490 PF00955 PF00474 PF01699 PF00153 PF00520 "
         "PF00860 PF00854 PF00023 PF00271 PF00632 PF00616 PF00610 PF00625 PF00373 PF00702 PF01433 PF00675 PF00082 PF00112 PF00026 PF00656 PF00145 PF00136 "
         "PF00562 PF00580 PF00773 PF01131 PF00204 PF00521 PF00488 PF00493 PF00587 PF00749 PF00535 PF00675 PF00388 PF00787").split()
FAMS = list(dict.fromkeys(FAMS))
KS, MINLOOP, EDGE, CUT, PAD, MAXQ, MAXT = [0, 25, 50, 100, 200], 50, 40, 60.0, 10, 5, 4


def low_runs(pl, lo, hi):
    runs, s = [], None
    for r in range(lo, hi + 2):
        low = r <= hi and pl.get(r, 100) < CUT
        if low and s is None: s = r
        if not low and s is not None: runs.append((r - s, s, r - 1)); s = None
    return sorted(runs, reverse=True)


def write(header, atoms, resnum, keep, path):
    with open(path, "w") as f:
        f.writelines(header); f.writelines(a for a, r in zip(atoms, resnum) if r in keep); f.write("TER\nEND\n")


def family(pf):
    rng = random.Random(pf); out = []; nq = nt = 0
    mem = [m for m in family_members(pf) if len(m["doms"]) == 1 and m["length"] <= 2700]
    dl = lambda m: m["doms"][0][1] - m["doms"][0][0] + 1
    if len(mem) < 5: return pf, out, len(mem)
    med = float(np.median([dl(m) for m in mem])); longest = [m for m in sorted(mem, key=dl, reverse=True) if dl(m) >= med + 40][:40]; used = set()
    for m in longest:
        if nq >= MAXQ: break
        p = afdb_pdb(m["acc"], cache)
        if p is None: continue
        h, a, rn, pl = read_model(p); ds, de = m["doms"][0]; runs = low_runs(pl, ds, de)
        if not runs or runs[0][0] < MINLOOP: continue
        n, s, e = runs[0]
        if s - ds < EDGE or de - e < EDGE: continue
        core = np.mean([pl.get(r, 0) for r in range(ds, de + 1) if not s <= r <= e])
        if core < 80: continue
        base = {r for r in pl if ds - PAD <= r <= de + PAD and not s <= r <= e}; files = {}
        for k in [k for k in KS if k <= n] + (["full"] if n > max(k for k in KS if k <= n) else []):
            kk = n if k == "full" else k; left = (kk + 1) // 2; loop = set(range(s, s + left)) | set(range(e - (kk - left) + 1, e + 1))
            f = f"{out_dir}/q/{pf}_{m['acc']}-k{k}.pdb"; write(h, a, rn, base | loop, f); files[str(k)] = os.path.basename(f)[:-4]
        out.append(dict(role="query", family=pf, acc=m["acc"], dom=[ds, de], loop=[s, e], loop_len=n, core_plddt=round(float(core), 1), core_len=len(base), files=files)); used.add(m["acc"]); nq += 1
    if nq:
        rng.shuffle(mem)
        for m in [m for m in mem if m["acc"] not in used and abs(dl(m) - med) <= 0.3 * med][:40]:
            if nt >= MAXT: break
            p = afdb_pdb(m["acc"], cache)
            if p is None: continue
            h, a, rn, pl = read_model(p); ds, de = m["doms"][0]; runs = low_runs(pl, ds, de)
            if np.mean([pl.get(r, 0) for r in range(ds, de + 1)]) < 80 or (runs and runs[0][0] >= 15): continue
            f = f"{out_dir}/t/{pf}_{m['acc']}-t.pdb"; write(h, a, rn, {r for r in pl if ds - PAD <= r <= de + PAD}, f)
            out.append(dict(role="target", family=pf, acc=m["acc"], dom=[ds, de], file=os.path.basename(f)[:-4])); nt += 1
    return pf, out, len(mem)


if __name__ == "__main__":
    out_dir, cache = sys.argv[1:3]
    for d in ("q", "t"): os.makedirs(f"{out_dir}/{d}", exist_ok=True)
    man, failed = [], []
    with ThreadPoolExecutor(5) as ex:
        for pf, o, n in ex.map(family, FAMS):
            q, t = (sum(x["role"] == r for x in o) for r in ("query", "target")); print(pf, "members", n, "queries", q, "targets", t, flush=True)
            if n < 5: failed.append(pf)
            if q and t: man += o
    fam = sorted({x["family"] for x in man}); tg = {f: [x["file"] for x in man if x["role"] == "target" and x["family"] == f] for f in fam}; rng = random.Random(11); rows = []
    for x in [x for x in man if x["role"] == "query"]:
        others = rng.sample([f for f in fam if f != x["family"]], min(6, len(fam) - 1)); neg = [rng.choice(tg[f]) for f in others]
        for k, f in x["files"].items(): rows += [(f, t, x["family"], x["acc"], k, x["loop_len"], 1) for t in tg[x["family"]]] + [(f, t, x["family"], x["acc"], k, x["loop_len"], 0) for t in neg]
    open(f"{out_dir}/pairs.tsv", "w").write("query\ttarget\tfamily\tacc\tk\tloop_len\tsame_family\n" + "".join("\t".join(map(str, r)) + "\n" for r in rows))
    json.dump(dict(items=man, families_without_members=failed), open(f"{out_dir}/manifest.json", "w"), indent=1)
    print("families", len(fam), "queries", sum(x["role"] == "query" for x in man), "targets", sum(map(len, tg.values())), "pairs", len(rows), "no members returned:", failed)
