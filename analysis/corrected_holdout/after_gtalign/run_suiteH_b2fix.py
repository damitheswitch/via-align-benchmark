"""Suite H1: does the B2 result of via-align search depend on how the search is run? Every run searches the 1,708 recut B2 domains (copy of scripts/run_suiteH.py; only the paths and the half size differ); only the call changes.
all: one call. b200/b20: random batches. single: one query per call. half: queries and database are disjoint halves (no query in the database).
block: --block-size. adjoff: --adjust off. two: database of at most two domains per H-group (one hard pair, no third family member).
big: B2 plus 15,000 SCOPe40 domains as the database, batches of 200.
Usage: python -I run_suiteH.py PART   (PART: fast | single | big)
"""
import os, random, shutil, subprocess, sys, tempfile
from concurrent.futures import ThreadPoolExecutor
import pandas as pd
W = os.path.expanduser("~/vabench"); DB = f"{W}/db/b2fix_via"; DOM = f"{W}/data/b2fix/dom"; O = f"{W}/results/suiteH_b2fix"; os.makedirs(O, exist_ok=True)
PRJ = __import__("os").environ["BENCH_ROOT"]
dom = pd.read_csv(f"{W}/data/b2fix/final/suiteB_domains.tsv", sep="\t", dtype=str); files = sorted(dom.domain_file); assert files == sorted(os.listdir(DOM)) and len(files) == 1708; TMP = tempfile.mkdtemp(prefix="suiteH_")


def folder(fs, name, src=DOM):
    d = f"{TMP}/{name}"; os.makedirs(d, exist_ok=True)
    for f in fs: os.symlink(f"{src}/{f}", f"{d}/{f}")
    return d


def va(*a, ok=(0, 1)):
    r = subprocess.run(["via-align", *map(str, a)], capture_output=True, text=True)
    if r.returncode not in ok: raise RuntimeError(f"{a}: {r.stderr[-400:]}")


def run(name, calls, workers, threads):
    """calls: list of (query, database, extra options); the tables are joined into one."""
    dst = f"{O}/{name}.tsv"
    if os.path.exists(dst): return
    os.makedirs(f"{TMP}/{name}_o")
    def one(i):
        q, db, ex = calls[i]; va("search", q, db, f"{TMP}/{name}_o/{i}.tsv", "-t", threads, *ex)
        return f"{TMP}/{name}_o/{i}.tsv"
    with ThreadPoolExecutor(workers) as p: out = list(p.map(one, range(len(calls))))
    pd.concat([pd.read_csv(f, sep="\t", dtype=str) for f in out]).to_csv(dst + ".tmp", sep="\t", index=False); os.rename(dst + ".tmp", dst)
    print(name, len(calls), "calls", flush=True)


def batches(n, seed, tag):
    fs = files[:]; random.Random(seed).shuffle(fs)
    return [folder(fs[i:i + n], f"{tag}_{i}") for i in range(0, len(fs), n)]


try:
    part = sys.argv[1]
    if part == "fast":
        run("all", [(DB, DB, ())], 1, 22); run("adjoff", [(DB, DB, ("--adjust", "off"))], 1, 22)
        for b in (50, 200, 5000): run(f"block{b}", [(DB, DB, ("--block-size", b))], 1, 22)
        if not os.path.exists(f"{O}/candidates.txt"): va("search", DB, DB, f"{TMP}/c.tsv", "--candidates", f"{O}/candidates.txt", "--min-score", "-20")
        for r in range(1, 6): run(f"b200_r{r}", [(q, DB, ()) for q in batches(200, r, f"b200_{r}")], 4, 5)
        for r in range(1, 4): run(f"b20_r{r}", [(q, DB, ()) for q in batches(20, 100 + r, f"b20_{r}")], 7, 3)
        for r in range(1, 6):
            fs = files[:]; random.Random(200 + r).shuffle(fs); dbs = []
            for k, h in enumerate((fs[:len(fs)//2], fs[len(fs)//2:])): d = f"{TMP}/h{r}{k}db"; va("createdb", folder(h, f"h{r}{k}"), d); dbs.append(d)
            run(f"half_r{r}", [(dbs[0], dbs[1], ()), (dbs[1], dbs[0], ())], 2, 11)
        # at most two domains per H-group, from different F-groups where the group has any; all other domains are single representatives
        rows = []
        for r in range(1, 21):
            rng = random.Random(300 + r); keep = []
            for h, g in dom.groupby("h_id"):
                a = g.sample(1, random_state=rng.randrange(2**31)).iloc[0]; o = g[g.f_id != a.f_id]; keep.append(a.domain_file)
                if len(o): keep.append(o.sample(1, random_state=rng.randrange(2**31)).iloc[0].domain_file)
            d = f"{TMP}/t{r}db"; va("createdb", folder(sorted(keep), f"t{r}"), d); run(f"two_r{r}", [(d, d, ())], 1, 22); rows += [(r, f) for f in keep]
        pd.DataFrame(rows, columns=["r", "file"]).to_csv(f"{O}/two_members.tsv", sep="\t", index=False)
    if part == "single": run("single", [(f"{DOM}/{f}", DB, ()) for f in files], 11, 2)
    if part == "big":
        d = f"{O}/bigdb"
        if not os.path.exists(d):
            q = folder(files, "big"); s = f"{W}/data/scope/dom"
            for f in os.listdir(s): os.symlink(os.path.realpath(f"{s}/{f}"), f"{q}/{f}")
            va("createdb", q, d + "_tmp"); os.rename(d + "_tmp", d)
        run("big_b200", [(q, d, ()) for q in batches(200, 1, "big200")], 1, 22)
finally: shutil.rmtree(TMP, ignore_errors=True)
