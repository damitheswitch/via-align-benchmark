"""US-align on listed pairs, keeping the alignment as q-t:len blocks. Usage: us_pairs.py ROOT PAIRS QDIR TDIR OUT NT"""
import re, subprocess, sys
from concurrent.futures import ThreadPoolExecutor
root, pairs, qd, td, out, nt = sys.argv[1:7]
TM = re.compile(r"TM-score= ([\d.]+) \(normalized by length of Structure_(\d)")


def one(l):
    a, b = l.split()
    s = subprocess.run(["USalign", f"{root}/{qd}/{a}.ent", f"{root}/{td}/{b}.ent"], capture_output=True, text=True).stdout
    tm = {k: v for v, k in TM.findall(s)}; L = s.splitlines()
    i = next((i for i, x in enumerate(L) if x.startswith('(":" denotes')), None)
    if i is None or len(tm) != 2:
        return f"{a}\t{b}\t\t\t\t"
    x, y = L[i + 1], L[i + 3]; blocks, qi, ti = [], 0, 0
    for c, d in zip(x, y):
        if c == "*" or d == "*": continue
        qi += c != "-"; ti += d != "-"
        if c != "-" and d != "-":
            if blocks and blocks[-1][0] + blocks[-1][2] == qi and blocks[-1][1] + blocks[-1][2] == ti: blocks[-1][2] += 1
            else: blocks.append([qi, ti, 1])
    return "\t".join([a, b, tm["1"], tm["2"], str(sum(z[2] for z in blocks)), ",".join(f"{q}-{t}:{n}" for q, t, n in blocks)])


with ThreadPoolExecutor(int(nt)) as ex, open(out, "w") as f:
    f.write("query\ttarget\ttm1\ttm2\taligned\tblocks\n")
    for r in ex.map(one, open(pairs)):
        f.write(r + "\n")
