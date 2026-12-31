"""Suite D2: does a query's result depend on who else is in the run?

Fixed query set Q (SCOPe40 domains: 60 TIM barrels c.1.*, 60 Rossmann-like c.2.*, 80 random others)
searched against the SCOPe40 via-align DB under these contexts:
  batch_all     : all 200 queries in one call (adjust on, default)
  batch_rand{k} : queries split into random batches of 20, three different random splits (k=1..3)
  single        : each of 40 queries (every 5th) alone, one call per query
  adj_off       : all 200 in one call, --adjust off
  nocopy        : all 200 in one call against a DB rebuilt WITHOUT the query domains (copy rule, METHODS line 47)
  block5k       : all in one call, --block-size 5000 (different partition of the search stage)
Writes one TSV per context to OUT/. Analysis is done in analyze_suiteD2.py.
Usage: python run_suiteD2.py OUT
"""
import os, random, shutil, subprocess, sys, time
import pandas as pd

W = os.path.expanduser("~/vabench")
DB = f"{W}/db/scope40_via"
DOM = f"{W}/data/scope/dom"
out = sys.argv[1]; os.makedirs(out, exist_ok=True)
lab = pd.read_csv(f"{W}/data/scope/labels.tsv", sep="\t")
lab = lab[lab["class"].isin(list("abcdefg"))]
rng = random.Random(2026)
tim = lab[lab.fold == "c.1"].sid.tolist(); ros = lab[lab.fold == "c.2"].sid.tolist()
rest = lab[~lab.fold.isin(["c.1", "c.2"])].sid.tolist()
Q = rng.sample(tim, 60) + rng.sample(ros, 60) + rng.sample(rest, 80)
pd.Series(Q).to_csv(f"{out}/queries.txt", index=False, header=False)
qdir = f"{out}/qfiles"; os.makedirs(qdir, exist_ok=True)
for s in Q:
    if not os.path.exists(f"{qdir}/{s}.ent"):
        os.symlink(os.path.realpath(f"{DOM}/{s}.ent"), f"{qdir}/{s}.ent")


def search(files, db, dst, extra=()):
    tmp = dst + ".q"; os.makedirs(tmp, exist_ok=True)
    for f in files:
        l = f"{tmp}/{os.path.basename(f)}"
        if not os.path.exists(l):
            os.symlink(os.path.realpath(f), l)
    t0 = time.time()
    r = subprocess.run(["via-align", "search", tmp, db, dst, *extra], capture_output=True, text=True)
    shutil.rmtree(tmp)
    if r.returncode not in (0, 1):  # 1 = some query had no hits
        raise RuntimeError(f"via-align failed on {dst}: {r.stderr[-500:]}")
    return time.time() - t0


def concat(parts, dst):
    missing = [p for p in parts if not os.path.exists(p)]
    if missing:
        raise RuntimeError(f"missing part files: {missing[:3]}")
    dfs = [pd.read_csv(p, sep="\t") for p in parts if os.path.getsize(p) > 0]
    pd.concat(dfs).to_csv(dst, sep="\t", index=False)
    for p in parts:
        os.remove(p)


qf = [f"{qdir}/{s}.ent" for s in Q]
log = {}
if not os.path.exists(f"{out}/batch_all.tsv"):
    log["batch_all"] = search(qf, DB, f"{out}/batch_all.tsv")
if not os.path.exists(f"{out}/adj_off.tsv"):
    log["adj_off"] = search(qf, DB, f"{out}/adj_off.tsv", ["--adjust", "off"])
if not os.path.exists(f"{out}/block5k.tsv"):
    log["block5k"] = search(qf, DB, f"{out}/block5k.tsv", ["--block-size", "5000"])
for k in range(1, int(os.environ.get("NSPLITS", "3")) + 1):  # 3 in the first run; 10 in a later run
    dst = f"{out}/batch_rand{k}.tsv"
    if os.path.exists(dst):
        continue
    order = qf[:]; random.Random(k).shuffle(order)
    parts = []
    for i in range(0, len(order), 20):
        p = f"{out}/_r{k}_{i}.tsv"; search(order[i:i + 20], DB, p); parts.append(p)
    concat(parts, dst)
if not os.path.exists(f"{out}/single.tsv"):
    parts = []
    for i, f in enumerate(qf[::5]):  # every 5th query (40): each call re-reads the DB, ~1.5 min
        p = f"{out}/_s{i}.tsv"; search([f], DB, p); parts.append(p)
    concat(parts, f"{out}/single.tsv")
# DB without the queries
nodb = f"{W}/db/scope40_noQ_via"
if not os.path.exists(nodb):
    nd = f"{W}/data/scope/dom_noQ"; os.makedirs(nd, exist_ok=True)
    qs = set(Q)
    for f in os.listdir(DOM):
        if f[:-4] not in qs and not os.path.exists(f"{nd}/{f}"):
            os.symlink(os.path.realpath(f"{DOM}/{f}"), f"{nd}/{f}")
    subprocess.run(["via-align", "createdb", nd, nodb], capture_output=True)
if not os.path.exists(f"{out}/nocopy.tsv"):
    log["nocopy"] = search(qf, nodb, f"{out}/nocopy.tsv")
print(log)
