"""Run via-align, US-align and Foldseek on an explicit list of structure pairs.

Usage:
  python run_pairs.py PAIRS.tsv OUTDIR [--tools via,usalign,foldseek] [--threads N] [--via-extra "..."]

PAIRS.tsv: two columns (absolute paths of file1, file2), no header.
Writes OUTDIR/<tool>.tsv (one row per pair, columns normalised to
  file1 file2 + tool metrics) and OUTDIR/timing.json (wall and CPU seconds per tool).
Pairwise mode only: each pair is judged alone (no search, no third chains).
"""
import argparse, json, os, re, resource, shutil, subprocess, sys, tempfile, time
from concurrent.futures import ThreadPoolExecutor
import pandas as pd


def child_cpu():
    r = resource.getrusage(resource.RUSAGE_CHILDREN)
    return r.ru_utime + r.ru_stime


def timed(fn):
    w0, c0 = time.time(), child_cpu()
    out = fn()
    return out, dict(wall_s=time.time() - w0, cpu_s=child_cpu() - c0)


# ---------------------------------------------------------------- via-align
def run_via(pairs, out, threads, extra):
    """One via-align call per pair: `via-align a b` (two files => Z alone, no adjust)."""
    def one(p):
        a, b = p
        cmd = ["via-align", a, b, "--no-cache", "--threads", "1"] + extra
        r = subprocess.run(cmd, capture_output=True, text=True)
        rows = [l.split("\t") for l in r.stdout.strip().splitlines()]
        if len(rows) < 2:
            return dict(file1=a, file2=b, z=None, err=r.stderr.strip()[-300:])
        head = rows[0]
        best = None
        for row in rows[1:]:
            d = dict(zip(head, row))
            z = float(d["z"]) if d.get("z") not in (None, "-", "") else None
            if best is None or (z is not None and (best["z"] is None or z > best["z"])):
                best = dict(file1=a, file2=b, z=z, aligned=d.get("aligned"), rmsd=d.get("rmsd"),
                            identity=d.get("identity"), qlen=d.get("query_length"),
                            tlen=d.get("target_length"), cover=d.get("cover"))
        return best
    with ThreadPoolExecutor(threads) as ex:
        res = list(ex.map(one, pairs))
    pd.DataFrame(res).to_csv(out, sep="\t", index=False)


# ---------------------------------------------------------------- US-align
TM_RE = re.compile(r"TM-score= ([\d.]+) \(normalized by length of Structure_(\d)")


def run_usalign(pairs, out, threads, extra):
    def one(p):
        a, b = p
        r = subprocess.run(["USalign", a, b] + extra, capture_output=True, text=True)
        tm = {k: float(v) for v, k in TM_RE.findall(r.stdout)}
        m = re.search(r"Aligned length=\s*(\d+), RMSD=\s*([\d.]+), Seq_ID=n_identical/n_aligned=\s*([\d.]+)", r.stdout)
        L = re.findall(r"Length of Structure_\d:.*?(\d+) residues", r.stdout)
        return dict(file1=a, file2=b, tm1=tm.get("1"), tm2=tm.get("2"),
                    aligned=m and int(m.group(1)), rmsd=m and float(m.group(2)),
                    seqid=m and float(m.group(3)), len1=L[0] if L else None, len2=L[1] if len(L) > 1 else None)
    with ThreadPoolExecutor(threads) as ex:
        res = list(ex.map(one, pairs))
    pd.DataFrame(res).to_csv(out, sep="\t", index=False)


# ---------------------------------------------------------------- Foldseek
def run_foldseek(pairs, out, threads, extra):
    """Exhaustive all-vs-all over the files involved, then keep the listed pairs."""
    tmp = tempfile.mkdtemp(prefix="fs_")
    qd, td = os.path.join(tmp, "q"), os.path.join(tmp, "t")
    os.makedirs(qd); os.makedirs(td)
    name = {}
    for a, b in pairs:
        for f, d in ((a, qd), (b, td)):
            n = os.path.basename(f)
            if not os.path.exists(os.path.join(d, n)):
                os.symlink(f, os.path.join(d, n))
            name[f] = n
    res = os.path.join(tmp, "res.m8")
    cmd = ["foldseek", "easy-search", qd, td, res, os.path.join(tmp, "work"),
           "--exhaustive-search", "1", "-e", "inf", "--threads", str(threads),
           "--format-output", "query,target,evalue,bits,alntmscore,qtmscore,ttmscore,prob,alnlen,qlen,tlen"] + extra
    subprocess.run(cmd, capture_output=True, text=True, check=True)
    cols = "query,target,evalue,bits,alntmscore,qtmscore,ttmscore,prob,alnlen,qlen,tlen".split(",")
    df = pd.read_csv(res, sep="\t", names=cols)
    strip = lambda s: re.sub(r"(_[A-Za-z0-9]+)?$", "", s)  # foldseek appends chain ids for multi-chain files
    df["q0"], df["t0"] = df["query"], df["target"]
    best = df.sort_values("bits", ascending=False).drop_duplicates(["q0", "t0"])
    look = {(r.q0, r.t0): r for r in best.itertuples()}
    rows = []
    for a, b in pairs:
        qa, tb = name[a], name[b]
        r = look.get((qa, tb))
        if r is None:  # try without extension / chain suffix
            cand = best[(best.q0.str.startswith(os.path.splitext(qa)[0])) & (best.t0.str.startswith(os.path.splitext(tb)[0]))]
            r = next(cand.itertuples(), None)
        rows.append(dict(file1=a, file2=b, **({c: getattr(r, c) for c in cols[2:]} if r is not None else {})))
    pd.DataFrame(rows).to_csv(out, sep="\t", index=False)
    shutil.rmtree(tmp, ignore_errors=True)


TOOLS = dict(via=run_via, usalign=run_usalign, foldseek=run_foldseek)

if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("pairs"); ap.add_argument("outdir")
    ap.add_argument("--tools", default="via,usalign,foldseek")
    ap.add_argument("--threads", type=int, default=os.cpu_count())
    ap.add_argument("--via-extra", default=""); ap.add_argument("--us-extra", default="")
    ap.add_argument("--fs-extra", default="")
    a = ap.parse_args()
    os.makedirs(a.outdir, exist_ok=True)
    pairs = [tuple(l.rstrip("\n").split("\t")[:2]) for l in open(a.pairs) if l.strip()]
    timing = {}
    extra = dict(via=a.via_extra.split(), usalign=a.us_extra.split(), foldseek=a.fs_extra.split())
    for t in a.tools.split(","):
        _, tm = timed(lambda: TOOLS[t](pairs, os.path.join(a.outdir, f"{t}.tsv"), a.threads, extra[t]))
        tm["pairs"] = len(pairs); timing[t] = tm
        print(t, tm, flush=True)
    json.dump(timing, open(os.path.join(a.outdir, "timing.json"), "w"), indent=1)
