"""Suite F: what else is in the batch (via-align search against SCOPe40).
F1 companions: a fixed panel of 30 queries (10 TIM c.1, 10 Rossmann c.2, 10 other folds) is searched in every call; only the 50 companion
   queries change. Companions: none; or 50 drawn from Rossmann-like c.2, all-alpha, all-beta, the panel's own superfamilies, or any domain
   (random = control). 5 draws each. Also every panel query alone.
F2 query count: the same 200 queries with 199, 200 or 201 in the call, with and without an index (the README says an index is used for up to 200).
Usage: python -I run_suiteF.py OUT_DIR
"""
import os, random, shutil, subprocess, sys
import pandas as pd
W = os.path.expanduser("~/vabench"); DB = f"{W}/db/scope40_via"; IDX = f"{W}/suiteE/idx_full"; DOM = f"{W}/data/scope/dom"; out = sys.argv[1]; os.makedirs(out, exist_ok=True)
lab = pd.read_csv(f"{W}/data/scope/labels.tsv", sep="\t"); good = set(pd.read_csv(f"{W}/suiteE/domains.tsv", sep="\t").sid)
lab = lab[lab.sid.isin(good)]; rng = random.Random(31)
pick = lambda m, n, ex=(): rng.sample(sorted(set(lab[m].sid) - set(ex)), n)
panel = pick(lab.fold == "c.1", 10) + pick(lab.fold == "c.2", 10) + pick(~lab.fold.isin(["c.1", "c.2"]), 10)
sf = set(lab[lab.sid.isin(panel)].superfamily); every = lab["class"].isin(list("abcd"))
KIND = {"rossmann": lab.fold == "c.2", "alpha": lab["class"] == "a", "beta": lab["class"] == "b", "homologs": lab.superfamily.isin(sf), "random": every}


def search(ids, name, db=DB, extra=()):
    dst = f"{out}/{name}.tsv"
    if os.path.exists(dst): return
    q = f"{out}/_q"; shutil.rmtree(q, ignore_errors=True); os.makedirs(q)
    for s in ids: os.symlink(os.path.realpath(f"{DOM}/{s}.ent"), f"{q}/{s}.ent")
    r = subprocess.run(["via-align", "search", q, db, dst + ".tmp", *extra], capture_output=True, text=True)
    if r.returncode not in (0, 1) or not os.path.exists(dst + ".tmp"): raise RuntimeError(f"{name}: {r.stderr[-400:]}")
    os.rename(dst + ".tmp", dst); print(name, len(ids), flush=True)


log = [dict(run="panel", sids=" ".join(panel))]
search(panel, "f1_none"); search(panel, "f1_none_repeat")
for d in range(1, 6):
    for k, m in KIND.items():
        c = pick(m, 50, panel); log.append(dict(run=f"f1_{k}{d}", sids=" ".join(c))); search(panel + c, f"f1_{k}{d}")
for i, s in enumerate(panel): search([s], f"f1_alone{i:02d}")
q200 = pick(every, 201); log.append(dict(run="f2", sids=" ".join(q200)))
for n in (199, 200, 201):
    for k, db in (("noidx", DB), ("idx", IDX)):
        for adj in ("on", "off"): search(q200[:n], f"f2_{n}_{k}_{adj}", db, ["--adjust", adj])
pd.DataFrame(log).to_csv(f"{out}/f_inputs.tsv", sep="\t", index=False); shutil.rmtree(f"{out}/_q")
