"""Checks fetched and built input structures against the checksums of the published run. Usage: python verify_inputs.py WORK_DIR [PATH_PREFIX]     e.g. verify_inputs.py ~/vabench suiteC3/
Prints missing and different files; exit 1 if there are any."""
import gzip, hashlib, os, sys
W = sys.argv[1]; pre = sys.argv[2] if len(sys.argv) > 2 else ""; here = os.path.dirname(os.path.abspath(__file__)); n = bad = 0
for l in gzip.open(f"{here}/../data/input_manifests/not_redistributed.tsv.gz", "rt").read().splitlines()[1:]:
    p, src, i, size, h = l.split("\t")
    if not p.startswith(pre): continue
    n += 1; f = f"{W}/{p}"
    if not os.path.exists(f): bad += 1; print("missing", p, "|", src, i); continue
    if hashlib.sha256(open(f, "rb").read()).hexdigest() != h: bad += 1; print("different", p)
print(n, "listed,", bad, "missing or different"); sys.exit(bad > 0 or n == 0)
