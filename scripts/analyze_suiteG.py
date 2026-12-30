"""Suite G analysis: accuracy of each tool's alignment against the MALIDUP / MALISAM manual reference alignments.
Parsers (canon, parse, cig, via, fs, us, dali) are the tested ones from analyze_suiteE.py (copied, because that file runs on import).
Metrics (fixed before any result was seen): per pair
  recall    = reference residue pairs the tool aligns identically / reference pairs   (main metric; pair not reported -> 0)
  precision = the same count / residue pairs the tool aligned (undefined, left NaN, if not reported)
  recall4   = reference pairs (i,j) for which the tool aligns i to some j' with |j'-j| <= 4 / reference pairs
Usage: python -I analyze_suiteG.py SUITEG_DIR RAW_DIR OUT_DIR
"""
import glob, os, re, sys, warnings
import numpy as np, pandas as pd
from scipy.stats import wilcoxon
warnings.simplefilter("ignore")
E, R, OUT = sys.argv[1:4]; os.makedirs(OUT, exist_ok=True)
pd.set_option("display.width", 250); pd.set_option("display.max_columns", 40); pd.set_option("display.max_rows", 200)
nm = lambda s: s.str.replace(r"\.ent.*$", "", regex=True)


def canon(b):  # list of (q, t, n) -> maximal ungapped runs
    o = []
    for q, t, n in sorted(b):
        if o and o[-1][0] + o[-1][2] == q and o[-1][1] + o[-1][2] == t: o[-1][2] += n
        else: o.append([q, t, n])
    return tuple(map(tuple, o))


def parse(s): return canon([tuple(map(int, re.split("[-:]", x))) for x in s.split(",")]) if isinstance(s, str) and s else None


def cig(c, q, t):
    b = []
    for n, o in re.findall(r"(\d+)([MIDP=X])", c):
        n = int(n)
        if o == "M": b.append((q, t, n)); q += n; t += n
        elif o == "I": q += n
        else: t += n
    return canon(b)


FC = "query,target,evalue,bits,alnlen,qlen,tlen,qstart,tstart,cigar".split(",")
def via(f):
    d = pd.read_csv(f, sep="\t"); return d.assign(s=pd.to_numeric(d.z, errors="coerce"), b=d.blocks.map(parse))[["query", "target", "s", "b"]]
def fs(f, pairs=None):
    d = pd.read_csv(f, sep="\t", names=FC); d["query"] = nm(d["query"]); d["target"] = nm(d["target"])
    if pairs is not None: d = d.merge(pairs, on=["query", "target"])
    d = d.sort_values("bits", ascending=False).drop_duplicates(["query", "target"])
    return d.assign(s=d.bits, b=[cig(*x) for x in zip(d.cigar, d.qstart, d.tstart)])[["query", "target", "s", "b"]]
def us(f):
    d = pd.read_csv(f, sep="\t"); return d.assign(s=d[["tm1", "tm2"]].min(axis=1), b=d.blocks.map(parse))[["query", "target", "s", "b"]]
def dali(D, pairs):
    m = pd.read_csv(f"{D}/id_map.tsv", sep="\t", header=None, names=["f", "i", "c"]); back = dict(zip(m.c, nm(m.f)))
    r = pd.read_csv(f"{D}/dali_results.tsv", sep="\t"); r["query"] = nm(r.file1).str[2:]; r["target"] = nm(r.file2).str[2:]  # strip Q_ / T_
    r = r.merge(pairs, on=["query", "target"]).dropna(subset=["z"]).drop_duplicates(["query", "target"]); r["s"] = r.z; B = {}
    pat = re.compile(r"^\s*(\d+): (\w+)-(\w) (\w+)-(\w)\s+(\d+)\s*-\s*(\d+)\s*<=>\s*(\d+)\s*-\s*(\d+)")
    for p in glob.glob(f"{D}/work/*/*.txt"):
        first = {}
        for l in open(p):
            x = pat.match(l)
            if x:
                k = (back[x[2] + x[3]][2:], back[x[4] + x[5]][2:])
                if first.setdefault(k, x[1]) == x[1]:  # best-ranked alignment of the pair only
                    B.setdefault(k, []).append((int(x[6]), int(x[8]), int(x[7]) - int(x[6]) + 1))
    r["b"] = [canon(B[k]) if k in B else None for k in zip(r["query"], r.target)]
    return r[["query", "target", "s", "b"]]


def rp(b): return {(q + i, t + i) for q, t, n in b for i in range(n)}


def score(A, ref):
    """A: set of (i,j) aligned by the tool or None if not reported; ref: set of reference (i,j)."""
    if A is None: return dict(rep=0, recall=0.0, precision=np.nan, recall4=0.0, n_al=0)
    hit = len(A & ref); by_i = {}
    for i, j in A: by_i.setdefault(i, []).append(j)
    h4 = sum(any(abs(j2 - j) <= 4 for j2 in by_i.get(i, ())) for i, j in ref)
    return dict(rep=1, recall=hit / len(ref), precision=hit / len(A) if A else 0.0, recall4=h4 / len(ref), n_al=len(A))


pr = pd.read_csv(f"{E}/pairs.tsv", sep="\t"); rf = pd.read_csv(f"{E}/ref.tsv", sep="\t")
REF = {n: set(zip(g.i, g.j)) for n, g in rf.groupby("name")}
P = pr[["name"]].assign(query=pr.name, target=pr.name)
# better of the two directions: DaliLite often misses a pair when the tailed protein is the query but finds it when swapped (run_dali_swapped.sh)
def dali2(D, pairs):
    a, r = dali(D, pairs), dali(D + "_rev", pairs); r["b"] = [canon([(t, q, n) for q, t, n in b]) if b else None for b in r.b]
    return pd.concat([a, r]).sort_values("s", ascending=False, kind="stable").drop_duplicates(["query", "target"])
TOOLS = {"via-align": via(f"{R}/via.tsv"), "Foldseek 3Di+AA": fs(f"{R}/fs_aa.m8", P), "Foldseek TM": fs(f"{R}/fs_tm.m8", P),
         "US-align": us(f"{R}/us.tsv"), "DaliLite": dali2(f"{R}/dali", P)}
BL = {}
for t, d in TOOLS.items():
    d = d.merge(P, on=["query", "target"]); assert not d.duplicated("name").any(), t
    BL[t] = {n: (rp(b) if b else None) for n, b in zip(d.name, d.b)}   # None: pair not reported / no alignment

# ---- check: scoring the reference against itself gives 1.0
selfs = [score(a, a)["recall"] for a in REF.values()]; assert min(selfs) == 1.0 and max(selfs) == 1.0
print(f"CHECK self-score: reference vs itself recall = {np.mean(selfs):.3f} on {len(selfs)} pairs (min {min(selfs)}, max {max(selfs)})")
# ---- check: every tool ran on every pair
miss = {t: sorted(set(pr.name) - {n for n, a in BL[t].items() if a}) for t in TOOLS}
for t in TOOLS: print(f"CHECK coverage {t}: reported {len(pr) - len(miss[t])}/{len(pr)}; missing {len(miss[t])}: {miss[t][:12]}{' ...' if len(miss[t]) > 12 else ''}")
pd.DataFrame([(t, n) for t in TOOLS for n in miss[t]], columns=["tool", "name"]).to_csv(f"{OUT}/g_missing.tsv", sep="\t", index=False)

rows = []
for t in TOOLS:
    for n in pr.name: rows.append(dict(tool=t, name=n, **score(BL[t].get(n), REF[n])))
S = pd.DataFrame(rows).merge(pr[["set", "name", "pair", "len1", "len2", "n_ref"]], on="name"); S.to_csv(f"{OUT}/g_pairs.tsv", sep="\t", index=False, float_format="%.5f")
common = set(pr.name)
for t in TOOLS: common &= {n for n, a in BL[t].items() if a}
S["common"] = S.name.isin(common)
print(f"pairs reported by all tools: {len(common)}")

rng = np.random.default_rng(0)
W = lambda n, k: rng.integers(0, n, size=(2000, n))
rows = []
for sname, sub in [("MALIDUP", S[S.set == "malidup"]), ("MALISAM", S[S.set == "malisam"]), ("both", S)]:
    for scope, ss in [("all pairs", sub), ("reported by all tools", sub[sub["common"]])]:
        names = sorted(ss.name.unique()); n = len(names)
        if n == 0: continue
        idx = rng.integers(0, n, size=(2000, n))  # resample pairs; the same resamples for every tool (paired)
        M = {m: ss.pivot(index="name", columns="tool", values=m).loc[names] for m in ("recall", "precision", "recall4", "rep")}
        base = "via-align"
        for t in TOOLS:
            row = dict(set=sname, scope=scope, tool=t, n_pairs=n, coverage=M["rep"][t].mean())
            for m in ("recall", "precision", "recall4"):
                v = M[m][t].values
                row[m] = np.nanmean(v)
                if t == base: continue
                d = M[m][t].values - M[m][base].values  # precision: only pairs where both report
                ok = ~np.isnan(d); dd = d[ok]
                if m == "precision":  # bootstrap over the pairs where both tools report
                    ii = rng.integers(0, len(dd), size=(2000, len(dd))); bs = dd[ii].mean(axis=1)
                else: bs = d[idx].mean(axis=1)
                row[f"{m}_diff"] = np.nanmean(d); row[f"{m}_lo"], row[f"{m}_hi"] = np.percentile(bs, [2.5, 97.5])
                try: row[f"{m}_p"] = wilcoxon(dd).pvalue if np.any(dd != 0) else np.nan
                except Exception: row[f"{m}_p"] = np.nan
            rows.append(row)
T = pd.DataFrame(rows); T.to_csv(f"{OUT}/g_summary.tsv", sep="\t", index=False, float_format="%.5f")
print(T[T.scope == "all pairs"][["set", "tool", "n_pairs", "coverage", "recall", "recall_diff", "recall_lo", "recall_hi", "recall_p", "precision", "recall4", "recall4_diff", "recall4_lo", "recall4_hi"]].round(4).to_string())
print(T[T.scope != "all pairs"][["set", "tool", "n_pairs", "recall", "recall_diff", "recall_lo", "recall_hi", "recall_p", "precision", "recall4"]].round(4).to_string())

# ---- check: independent recompute of recall for 5 random pairs per tool, straight from the raw output files with separate, simple code
def indep(tool, n):
    ref = REF[n]; A = set()
    if tool == "via-align":
        for l in open(f"{R}/via.tsv").read().splitlines()[1:]:
            c = l.split("\t")
            if c[0] == n and c[1] == n:
                for blk in c[13].split(","):
                    a, rest = blk.split("-"); b, k = rest.split(":")
                    A |= {(int(a) + x, int(b) + x) for x in range(int(k))}
    elif tool.startswith("Foldseek"):
        for l in open(f"{R}/fs_{'aa' if 'AA' in tool else 'tm'}.m8"):
            c = l.rstrip("\n").split("\t")
            if c[0].replace(".ent", "") == n and c[1].replace(".ent", "") == n:
                if A: continue  # first (best) line only
                q, t = int(c[7]), int(c[8])
                for cnt, op in re.findall(r"(\d+)(\D)", c[9]):
                    for _ in range(int(cnt)):
                        if op == "M": A.add((q, t)); q += 1; t += 1
                        elif op == "I": q += 1
                        elif op == "D": t += 1
    elif tool == "US-align":
        for l in open(f"{R}/us.tsv").read().splitlines()[1:]:
            c = l.split("\t")
            if c[0] == n and len(c) > 5 and c[5]:
                for blk in c[5].split(","):
                    a, rest = blk.split("-"); b, k = rest.split(":")
                    A |= {(int(a) + x, int(b) + x) for x in range(int(k))}
    else:  # DaliLite: read the id map and the query's own summary file again
        best = {}  # direction with the higher Z, read again from the raw tables (ties: first direction)
        for dd, w0, w1 in (("dali", "Q", "T"), ("dali_rev", "T", "Q")):
            for l in open(f"{R}/{dd}/dali_results.tsv"):
                c = l.split("\t")
                if c[0] == f"{w0}_{n}.ent" and c[1] == f"{w1}_{n}.ent" and c[2] != "NA": best[dd] = float(c[2])
        if not best: return 0.0
        dd = max(best, key=best.get); rev = dd == "dali_rev"; idm = {}
        for l in open(f"{R}/{dd}/id_map.tsv"):
            f_, i_, c_ = l.rstrip("\n").split("\t"); idm[c_] = f_
        want = (f"T_{n}.ent", f"Q_{n}.ent") if rev else (f"Q_{n}.ent", f"T_{n}.ent"); seen = None
        for p in glob.glob(f"{R}/{dd}/work/*/*.txt"):
            for l in open(p):
                m = re.match(r"\s*(\d+): (\w{4})-(\w) (\w{4})-(\w)\s+.*?(\d+)\s*-\s*(\d+)\s*<=>\s*(\d+)\s*-\s*(\d+)", l)
                if m and idm.get(m[2] + m[3]) == want[0] and idm.get(m[4] + m[5]) == want[1]:
                    if seen is None: seen = m[1]
                    if m[1] == seen:
                        a0, a1, b0, b1 = map(int, (m[6], m[7], m[8], m[9])); A |= {(b0 + x, a0 + x) if rev else (a0 + x, b0 + x) for x in range(a1 - a0 + 1)}
    return len(A & ref) / len(ref) if A else 0.0


rs = np.random.default_rng(7); bad = 0
for t in TOOLS:
    pick = list(rs.choice(pr.name.values, 25 if t == "DaliLite" else 5, replace=False)); out = []
    for n in pick:
        a = S[(S.tool == t) & (S.name == n)].recall.iloc[0]; b = indep(t, n); out.append((n, round(a, 4), round(b, 4))); bad += abs(a - b) > 1e-9
    print(f"CHECK independent recompute {t}:", out)
print("CHECK independent recompute mismatches:", bad)
