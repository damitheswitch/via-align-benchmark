"""Suite C runner: tail-length series x targets, under several via-align pLDDT settings.

Pairs: every query file (all tail lengths) against every target of the SAME family
(positives) and against 1 target from each of NNEG other families (negatives).
Conditions (via-align, pair mode = no search, no adjust):
  default      : model detected, low-pLDDT stretches cut from alignment, still counted in L
  filter_off   : --plddt-filter off (tail residues may align, counted in L)
  solved       : --input-kind solved (pLDDT ignored altogether)
Baselines: US-align, Foldseek (exhaustive), DaliLite v5.
Usage: python run_suiteC.py SUITEC_DIR OUTDIR
"""
import json, os, random, subprocess, sys

HERE = os.path.dirname(os.path.abspath(__file__))
NNEG = 6
random.seed(11)

sdir, out = sys.argv[1], sys.argv[2]
os.makedirs(out, exist_ok=True)
man = json.load(open(os.path.join(sdir, "suiteC_manifest.json")))
targets = [m for m in man if m["role"] == "target"]
queries = [m for m in man if m["role"] == "query"]
by_fam = {}
for t in targets:
    by_fam.setdefault(t["family"], []).append(t)
fams = sorted(by_fam)

rows = []
for q in queries:
    pos = by_fam.get(q["family"], [])
    if not pos:
        continue
    others = [f for f in fams if f != q["family"]]
    neg = [random.choice(by_fam[f]) for f in random.sample(others, min(NNEG, len(others)))]
    for t_len, f in sorted(q["files"].items(), key=lambda kv: int(kv[0])):
        for t in pos:
            rows.append((f, t["file"], q["acc"], q["family"], int(t_len), t["acc"], 1))
        for t in neg:
            rows.append((f, t["file"], q["acc"], q["family"], int(t_len), t["acc"], 0))

meta = os.path.join(out, "pairs_meta.tsv")
with open(meta, "w") as fh:
    fh.write("file1\tfile2\tquery\tfamily\ttail\ttarget\tsame_family\n")
    for r in rows:
        fh.write("\t".join(map(str, r)) + "\n")
plist = os.path.join(out, "pairs.tsv")
with open(plist, "w") as fh:
    for r in rows:
        fh.write(f"{r[0]}\t{r[1]}\n")
print(len(rows), "pairs,", len(queries), "queries,", len(targets), "targets", flush=True)

rp = [sys.executable, "-I", os.path.join(HERE, "run_pairs.py"), plist]
for cond, extra in [("default", ""), ("filter_off", "--plddt-filter off"), ("solved", "--input-kind solved")]:
    subprocess.run(rp + [os.path.join(out, f"via_{cond}"), "--tools", "via", f"--via-extra={extra}"], check=True)
subprocess.run(rp + [os.path.join(out, "baselines"), "--tools", "usalign,foldseek"], check=True)

# DaliLite: all query + target files live in two dirs; the wrapper needs one dir of files
dd = os.path.join(out, "dali_in"); os.makedirs(dd, exist_ok=True)
names = {}
for r in rows:
    for f in r[:2]:
        n = os.path.basename(f)
        if not os.path.exists(os.path.join(dd, n)):
            os.symlink(f, os.path.join(dd, n))
dp = os.path.join(out, "dali_pairs.tsv")
with open(dp, "w") as fh:
    for r in rows:
        fh.write(f"{os.path.basename(r[0])}\t{os.path.basename(r[1])}\n")
subprocess.run(["bash", os.path.join(HERE, "dali_pairs.sh"), dd, dp, os.path.join(out, "dali"), str(os.cpu_count())], check=True)
print("done")
