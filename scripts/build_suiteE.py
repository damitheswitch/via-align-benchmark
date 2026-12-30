"""Suite E inputs (SCOPe40 domains, single chain, one model, complete backbone).

E1 rotation: 300 queries x 10 targets = 3,000 pairs (4 same superfamily, 3 same fold/other superfamily, 3 other fold,
   chosen from SCOP labels only, never from tool output). Query versions (targets are never changed):
     ref, copy      the original file (copy = same content, other name: checks name/order effects)
     ex1, ex2       exact rotations that only permute or flip axes, so NO rounding: (x,y,z)->(z,x,y) and ->(-x,-y,z)
     rnd1..3        NO rotation; each coordinate moved by +-0.001 A with probability 1/12, which has the same variance
                    (0.001^2/12) as rounding a rotated coordinate to the 3 decimals of a PDB file
     rot1..3        random rotation about the centroid, rounded to 3 decimals (rotation AND rounding)
E2 symmetry: the same 3,000 pairs in both directions, plus a 1,000-domain core searched against nested DBs of
   1,000 / 4,000 / all chains.
E3 reversal: 100 all-alpha domains (>= 75% helix by CA(i)-CA(i+3), one per superfamily), backbone atoms only, forwards and backwards,
   against 1,000 native domains (600 all-alpha, 400 from classes b, c, d). Backwards: residue order reversed, N and C swap roles, O rebuilt.
Usage: python -I build_suiteE.py SCOPE_DOM_DIR LABELS.tsv OUT_DIR
"""
import os, random, sys
import numpy as np, pandas as pd
from concurrent.futures import ProcessPoolExecutor

DOM, LAB, OUT = sys.argv[1:4]
AA = set("ALA ARG ASN ASP CYS GLN GLU GLY HIS ILE LEU LYS MET PHE PRO SER THR TRP TYR VAL MSE".split())


def atoms(sid):
    return [l.rstrip("\n").ljust(80) for l in open(f"{DOM}/{sid}.ent") if l.startswith(("ATOM  ", "HETATM"))]


def residues(lines):
    """Backbone per residue, in file order; None if the file is not a clean single chain."""
    if len({l[21] for l in lines}) != 1:
        return None
    res, order = {}, []
    for l in lines:
        if l[17:20] not in AA or l[16] not in " A":
            continue
        k = l[22:27]
        if k not in res:
            res[k] = {"name": l[17:20]}; order.append(k)
        a = l[12:16].strip()
        if a in ("N", "CA", "C", "O") and a not in res[k]:
            res[k][a] = np.array([float(l[30:38]), float(l[38:46]), float(l[46:54])])
    r = [res[k] for k in order]
    return r if all(all(a in x for a in ("N", "CA", "C", "O")) for x in r) else None


def info(sid):
    txt = open(f"{DOM}/{sid}.ent").read()
    if txt.count("\nMODEL ") > 1:
        return sid, None
    try:
        r = residues(atoms(sid))
    except ValueError:
        return sid, None
    if r is None or len(r) < 40 or len(r) > 600:
        return sid, None
    ca = np.array([x["CA"] for x in r]); bond = np.linalg.norm(np.array([x["C"] for x in r[:-1]]) - np.array([x["N"] for x in r[1:]]), axis=1)
    d3 = np.linalg.norm(ca[3:] - ca[:-3], axis=1); h = np.zeros(len(r), bool)
    for i in np.where((d3 > 4.5) & (d3 < 6.0))[0]:
        h[i:i + 4] = True
    return sid, (len(r), float(h.mean()), int((bond > 2.0).sum()))


def rewrite(sid, fn, path):
    L = atoms(sid); xyz = np.array([[float(l[30:38]), float(l[38:46]), float(l[46:54])] for l in L])
    new = fn(xyz)
    assert np.abs(new).max() < 999.9, sid
    with open(path, "w") as f:
        for l, v in zip(L, new):
            f.write(l[:30] + "%8.3f%8.3f%8.3f" % tuple(v) + l[54:] + "\n")
        f.write("TER\nEND\n")


def rotation(rng):
    q = rng.normal(size=4); w, x, y, z = q / np.linalg.norm(q)
    return np.array([[1 - 2*(y*y+z*z), 2*(x*y-z*w), 2*(x*z+y*w)], [2*(x*y+z*w), 1 - 2*(x*x+z*z), 2*(y*z-x*w)],
                     [2*(x*z-y*w), 2*(y*z+x*w), 1 - 2*(x*x+y*y)]])


def version(sid, arm, seed):
    rng = np.random.default_rng(seed)
    if arm in ("ref", "copy"): return lambda x: x
    if arm == "ex1": return lambda x: x[:, [2, 0, 1]]
    if arm == "ex2": return lambda x: x * np.array([-1, -1, 1])
    if arm.startswith("rnd"):
        return lambda x: x + 0.001 * rng.choice([-1, 0, 1], size=x.shape, p=[1/24, 11/12, 1/24])
    R = rotation(rng)
    return lambda x: (x - x.mean(0).round(3)) @ R.T + x.mean(0).round(3)


def write_bb(r, path):
    with open(path, "w") as f:
        n = 0
        for i, x in enumerate(r, 1):
            for a in ("N", "CA", "C", "O"):
                n += 1
                f.write("ATOM  %5d  %-3s %3s A%4d    %8.3f%8.3f%8.3f  1.00 20.00           %s  \n" % (n, a, "MET" if x["name"] == "MSE" else x["name"], i, *x[a], a[0]))
        f.write("TER\nEND\n")


def backwards(r):
    out = [dict(name=x["name"], N=x["C"], CA=x["CA"], C=x["N"]) for x in r[::-1]]
    for i, x in enumerate(out):
        u = x["C"] - x["CA"]; u = u / np.linalg.norm(u)
        if i + 1 < len(out) and np.linalg.norm(out[i + 1]["N"] - x["C"]) < 2.0:
            v = x["C"] - out[i + 1]["N"]; d = u + v / np.linalg.norm(v)
        else:  # chain end or break: any direction at 120 degrees from CA-C
            p = np.cross(u, x["N"] - x["CA"]); p = np.cross(p, u); d = 0.5 * u - 0.866 * p / np.linalg.norm(p)
        x["O"] = x["C"] + 1.23 * d / np.linalg.norm(d)
    return out


if __name__ == "__main__":
    rng = random.Random(2027)
    lab = pd.read_csv(LAB, sep="\t"); lab = lab[lab["class"].isin(list("abcd"))]
    with ProcessPoolExecutor() as ex:
        inf = dict(ex.map(info, lab.sid, chunksize=100))
    lab = lab[lab.sid.map(lambda s: inf[s] is not None)].copy()
    lab["L"], lab["helix"], lab["breaks"] = zip(*lab.sid.map(inf))
    print("clean domains", len(lab), lab["class"].value_counts().to_dict(), flush=True)
    for d in ("q", "t", "core", "db4k", "rq", "rt"):
        os.makedirs(f"{OUT}/{d}", exist_ok=True)
    # ---- E1/E2 pairs
    sf = lab.groupby("superfamily").sid.apply(list).to_dict(); fo = lab.groupby("fold").sid.apply(list).to_dict()
    S = lab.set_index("sid"); allsid = sorted(S.index); cand = allsid[:]; rng.shuffle(cand); pairs, Q = [], []
    for q in cand:
        a = [s for s in sf[S.superfamily[q]] if s != q]; b = [s for s in fo[S.fold[q]] if S.superfamily[s] != S.superfamily[q]]
        if len(a) < 4 or len(b) < 3: continue
        o = []
        while len(o) < 3:
            s = rng.choice(allsid)
            if S.fold[s] != S.fold[q] and s not in o: o.append(s)
        for cls, ts in (("superfamily", rng.sample(a, 4)), ("fold", rng.sample(b, 3)), ("other", o)):
            pairs += [(q, t, cls) for t in ts]
        Q.append(q)
        if len(Q) == 300: break
    assert len(Q) == 300, len(Q)
    pd.DataFrame(pairs, columns=["query", "target", "rel"]).to_csv(f"{OUT}/e1_pairs.tsv", sep="\t", index=False)
    arms = ["ref", "copy", "ex1", "ex2", "rnd1", "rnd2", "rnd3", "rot1", "rot2", "rot3"]
    for i, q in enumerate(Q):
        for j, arm in enumerate(arms):
            rewrite(q, version(q, arm, 1000 * i + j), f"{OUT}/q/{q}-{arm}.ent")
    for t in sorted({p[1] for p in pairs}):
        rewrite(t, lambda x: x, f"{OUT}/t/{t}.ent")
    # ---- E2 core: whole superfamilies with >= 4 members, at most 12 each, until 1,000 domains; then a random fill to 4,000
    core, names = [], sorted(k for k, v in sf.items() if len(v) >= 4); rng.shuffle(names)
    for k in names:
        core += rng.sample(sf[k], min(12, len(sf[k])))
        if len(core) >= 1000: break
    core = core[:1000]; rest = [s for s in allsid if s not in set(core)]
    for d, ids in (("core", core), ("db4k", core + rng.sample(rest, 3000))):
        for s in ids:
            p = f"{OUT}/{d}/{s}.ent"
            if not os.path.lexists(p): os.symlink(os.path.realpath(f"{DOM}/{s}.ent"), p)
    # ---- E3
    al = lab[(lab["class"] == "a") & (lab.helix >= 0.75) & lab.L.between(60, 300) & (lab.breaks == 0)].sample(frac=1, random_state=7)
    al = al.drop_duplicates("superfamily").head(100); assert len(al) == 100, len(al)
    for s in al.sid:
        r = residues(atoms(s)); write_bb(r, f"{OUT}/rq/{s}-fwd.ent"); write_bb(backwards(r), f"{OUT}/rq/{s}-rev.ent")
    pool = lab[~lab.sid.isin(al.sid)]
    tg = pd.concat([pool[pool["class"] == c].sample(n, random_state=8) for c, n in (("a", 600), ("b", 133), ("c", 133), ("d", 134))])
    for s in tg.sid:
        os.path.lexists(f"{OUT}/rt/{s}.ent") or os.symlink(os.path.realpath(f"{DOM}/{s}.ent"), f"{OUT}/rt/{s}.ent")
    lab.to_csv(f"{OUT}/domains.tsv", sep="\t", index=False)
    print("E1 pairs", len(pairs), "targets", len({p[1] for p in pairs}), "core", len(core), "E3 queries", len(al), "helix", al.helix.median(), "targets", len(tg))
