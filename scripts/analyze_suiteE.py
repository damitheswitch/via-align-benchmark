"""Suite E analysis. Decision cut-offs are Suite B's (suiteB2_summary.tsv, aligner scores), so they were fixed before Suite E was run.
Usage: python -I analyze_suiteE.py SUITE_E_DIR RAW_DIR SUITEB2_SUMMARY OUT_DIR [SCOPE_LABELS]
SUITEB2_SUMMARY is results_v1/suiteB/suiteB2_summary.tsv: suiteB2 in the file name is the name of the analysis, not of the B2 domain set.
"""
import glob, os, re, sys, warnings
import numpy as np, pandas as pd
warnings.simplefilter("ignore")
E, R, SB, OUT = sys.argv[1:5]; os.makedirs(OUT, exist_ok=True)
LABELS = sys.argv[5] if len(sys.argv) > 5 else os.path.expanduser("~/vabench/data/scope/labels.tsv")
pd.set_option("display.width", 250); pd.set_option("display.max_columns", 40); pd.set_option("display.max_rows", 200)
dom = pd.read_csv(f"{E}/domains.tsv", sep="\t").set_index("sid")
sb = pd.read_csv(SB, sep="\t"); sb = sb[(sb.iloc[:, 0] == "all") & (sb.iloc[:, 2].astype(str) == "False")]
KEY = {"via-align": "via aligner", "Foldseek": "Foldseek (bits)", "US-align": "US-align (TM, longer)", "DaliLite": "DaliLite"}
CUT = {t: {a: float(g.iloc[0, 4]) for a, g in sb[sb.iloc[:, 3].str.startswith(k)].groupby(sb.columns[1])} for t, k in KEY.items()}
print("cut-offs", CUT)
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
def dali(D, pairs, blocks=True):
    m = pd.read_csv(f"{D}/id_map.tsv", sep="\t", header=None, names=["f", "i", "c"]); back = dict(zip(m.c, nm(m.f)))
    r = pd.read_csv(f"{D}/dali_results.tsv", sep="\t"); r["query"] = nm(r.file1); r["target"] = nm(r.file2)
    r = r.merge(pairs, on=["query", "target"]).dropna(subset=["z"]).drop_duplicates(["query", "target"]); r["s"] = r.z; B = {}
    if blocks:
        pat = re.compile(r"^\s*(\d+): (\w+)-(\w) (\w+)-(\w)\s+(\d+)\s*-\s*(\d+)\s*<=>\s*(\d+)\s*-\s*(\d+)")
        for p in glob.glob(f"{D}/work/*/*.txt"):
            first = {}
            for l in open(p):
                x = pat.match(l)
                if x:
                    k = (back[x[2] + x[3]], back[x[4] + x[5]])
                    if first.setdefault(k, x[1]) == x[1]:  # best-ranked alignment of the pair only
                        B.setdefault(k, []).append((int(x[6]), int(x[8]), int(x[7]) - int(x[6]) + 1))
    r["b"] = [canon(B[k]) if k in B else None for k in zip(r["query"], r.target)]
    return r[["query", "target", "s", "b"]]


def rp(b): return {(q + i, t + i) for q, t, n in b for i in range(n)}
def jac(a, b):
    a, b = rp(a), rp(b); return len(a & b) / max(len(a | b), 1)
def compare(m, n_all, cut):
    """m: both versions of each pair (s0,b0,s1,b1); pairs not reported by a tool are NaN."""
    both = m.dropna(subset=["s0", "s1"]); d = (both.s1 - both.s0).abs(); bb = both.dropna(subset=["b0", "b1"])
    J = np.array([1.0 if x == y else jac(x, y) for x, y in zip(bb.b0, bb.b1)])
    f = lambda s: s.fillna(-np.inf) > cut  # strict, as in Suite B
    return dict(pairs=n_all, both=len(both), one_only=int((m.s0.isna() != m.s1.isna()).sum()), blocks_changed=np.mean([x != y for x, y in zip(bb.b0, bb.b1)]),
                lost_half=np.mean(J < 0.5), mean_jaccard=J.mean(), med_d=d.median(), p99_d=d.quantile(.99), max_d=d.max(),
                score_changed=(d > 1e-9).mean(), call_flips=(f(m.s0) != f(m.s1)).mean())


ep = pd.read_csv(f"{E}/e1_pairs.tsv", sep="\t"); rel = ep.set_index(["query", "target"]).rel
p1 = pd.read_csv(f"{R}/e1.pairs", sep="\t", names=["query", "target"]); p2 = pd.read_csv(f"{R}/e2.pairs", sep="\t", names=["query", "target"])
T1 = {"via-align": via(f"{R}/e1_via.tsv"), "Foldseek": fs(f"{R}/e1_fs.m8", p1), "US-align": us(f"{R}/e1_us.tsv"), "DaliLite": dali(f"{R}/dali12", p1)}
T2 = {"via-align": via(f"{R}/e2_via.tsv"), "Foldseek": fs(f"{R}/e2_fs.m8", p2), "US-align": us(f"{R}/e2_us.tsv"), "DaliLite": dali(f"{R}/dali12", p2)}
base = {}; rows = []
for t, d in T1.items():
    assert not d.duplicated(["query", "target"]).any(), t
    d[["q0", "arm"]] = d["query"].str.rsplit("-", n=1, expand=True)
    base[t] = d[d.arm == "ref"].rename(columns=dict(s="s0", b="b0"))[["q0", "target", "s0", "b0"]]
    for arm in "copy ex1 ex2 rnd1 rnd2 rnd3 rot1 rot2 rot3".split():
        m = ep.rename(columns=dict(query="q0")).merge(base[t], how="left", on=["q0", "target"]).merge(
            d[d.arm == arm].rename(columns=dict(s="s1", b="b1"))[["q0", "target", "s1", "b1"]], how="left", on=["q0", "target"])
        for g, x in [("all", m)] + list(m.groupby("rel")):
            rows.append(dict(tool=t, arm=arm, rel=g, **compare(x, len(x), CUT[t][0.005])))
r1 = pd.DataFrame(rows); r1.to_csv(f"{OUT}/e1_rotation_pairs.tsv", sep="\t", index=False, float_format="%.5f")
r1["kind"] = r1.arm.str.replace(r"\d", "", regex=True)
print("\n== E1 pairs, all relations, mean over seeds"); print(r1[r1.rel == "all"].groupby(["tool", "kind"]).mean(numeric_only=True).round(4).to_string())

# ---- E1 search: top-10 lists and rows
def top(d, col): return d.sort_values([col, "target"], ascending=[False, True]).groupby("query").target.apply(lambda s: set(s.head(10))).to_dict()
def sload(kind, arm):
    if kind == "Foldseek":
        d = fs(f"{R}/search_fs_{arm}.m8"); c = "s"
    else:
        d = pd.read_csv(f"{R}/search_via_{arm}_{kind[-3:].strip()}.tsv", sep="\t"); d["b"] = d.blocks.map(parse); d["s"] = d.z; c = "score_plus_z"
    d["query"] = d["query"].str.rsplit("-", n=1).str[0]; d = d[d["query"] != d.target]
    return d, top(d, c)
rows = []
for kind in ("via adj  on", "via adj off", "Foldseek"):
    d0, t0 = sload(kind, "ref")
    for arm in "copy ex1 ex2 rnd1 rnd2 rnd3 rot1 rot2 rot3".split():
        d1, t1 = sload(kind, arm); m = d0.merge(d1, on=["query", "target"], suffixes=("0", "1"))
        row = dict(tool=kind, arm=arm, kind=arm.rstrip("123"), rows_ref=len(d0), only_one=(len(d0) + len(d1) - 2 * len(m)) / (len(d0) + len(d1) - len(m)),
                   top10=np.mean([len(t0.get(q, set()) & t1.get(q, set())) / len(t0.get(q, set()) | t1.get(q, set())) for q in set(t0) | set(t1)]),
                   blocks_changed=np.mean([x != y for x, y in zip(m.b0, m.b1)]), med_d=(m.s1 - m.s0).abs().median(), gt1=((m.s1 - m.s0).abs() > 1).mean())
        if "via" in kind: row["med_dscore"] = (m.score1 - m.score0).abs().median()
        rows.append(row)
r = pd.DataFrame(rows); r.to_csv(f"{OUT}/e1_rotation_search.tsv", sep="\t", index=False, float_format="%.5f")
print("\n== E1 search vs SCOPe40"); print(r.groupby(["tool", "kind"]).mean(numeric_only=True).round(4).to_string())

# ---- E2 symmetry, pairs
rows = []
for t, d in T2.items():
    d = d.assign(q0=d.target.str.rsplit("-", n=1).str[0], target=d["query"], s1=d.s, b1=d.b.map(lambda b: canon([(y, x, n) for x, y, n in b]) if b else None))
    m = ep.rename(columns=dict(query="q0")).merge(base[t], how="left", on=["q0", "target"]).merge(d[["q0", "target", "s1", "b1"]], how="left", on=["q0", "target"])
    for g, x in [("all", m)] + list(m.groupby("rel")): rows.append(dict(tool=t, rel=g, **compare(x, len(x), CUT[t][0.005])))
r = pd.DataFrame(rows); r.to_csv(f"{OUT}/e2_symmetry_pairs.tsv", sep="\t", index=False, float_format="%.5f"); print("\n== E2 pairs"); print(r.round(4).to_string())
core = {x[:-4] for x in os.listdir(f"{E}/core")}; rows = []
for f in sorted(glob.glob(f"{R}/sym_*")):
    v = "sym_via" in f
    d = pd.read_csv(f, sep="\t").assign(b=lambda x: x.blocks.map(parse), s=lambda x: x.z) if v else fs(f)
    d = d[(d["query"] != d.target) & d.target.isin(core)]
    a = d[d["query"] < d.target]; z = d[d["query"] > d.target].rename(columns=dict(query="target", target="query"))
    m = a.merge(z, on=["query", "target"], suffixes=("0", "1"), how="outer"); bo = m.dropna(subset=["s0", "s1"])
    ch = np.array([x != canon([(j, i, n) for i, j, n in y]) for x, y in zip(bo.b0, bo.b1)])
    row = dict(run=os.path.basename(f).rsplit(".", 1)[0][4:], pairs=len(m), one_way=1 - len(bo) / len(m), blocks_differ=ch.mean(), med_d=(bo.s0 - bo.s1).abs().median(), gt1=((bo.s0 - bo.s1).abs() > 1).mean())
    if v:
        k = m[["score_plus_z0", "score_plus_z1"]].max(axis=1) >= 20; row["one_way_sz20"] = m[k][["s0", "s1"]].isna().any(axis=1).mean(); row["med_dscore"] = (bo.score0 - bo.score1).abs().median()
    rows.append(row)
r = pd.DataFrame(rows); r.to_csv(f"{OUT}/e2_symmetry_search.tsv", sep="\t", index=False, float_format="%.5f"); print("\n== E2 search (pairs within the 1,000-domain core)"); print(r.round(4).to_string())

# ---- E3 reversed helices
qs = sorted({x[:-8] for x in os.listdir(f"{E}/rq")}); tg = sorted(x[:-4] for x in os.listdir(f"{E}/rt"))
p3 = pd.DataFrame([(f"{q}-{k}", t) for q in qs for k in ("fwd", "rev") for t in tg], columns=["query", "target"])
u = pd.read_csv(f"{R}/e3_us.tsv", sep="\t", header=None); u = pd.DataFrame(dict(query=u[0].map(os.path.basename), target=u[1].map(os.path.basename), s=u[[2, 3]].min(axis=1))); u["query"] = nm(u["query"]); u["target"] = nm(u.target)
v = pd.read_csv(f"{R}/e3_via.tsv", sep="\t"); v["s"] = v.z
T3 = {"via-align": v, "Foldseek": fs(f"{R}/e3_fs.m8"), "US-align": u, "DaliLite": dali(f"{R}/dali3", p3, False)}
rng = np.random.default_rng(1); W = rng.multinomial(len(qs), np.ones(len(qs)) / len(qs), size=2000); rows = []
for t, d in T3.items():
    m = p3.merge(d[["query", "target", "s"]], how="left", on=["query", "target"]); assert len(m) == len(p3), t
    m[["q0", "k"]] = m["query"].str.rsplit("-", n=1, expand=True); m["alpha"] = m.target.map(dom["class"]) == "a"
    m = m[m.q0.map(dom.fold) != m.target.map(dom.fold)]  # every remaining pair is a false positive if it passes, in both directions
    cuts = [(f"suiteB {100*a:g}% FPR", c) for a, c in CUT[t].items()] + ([("Z>=6", 6.0), ("Z>=8", 8.0)] if t in ("via-align", "DaliLite") else [("TM>=0.5", 0.5)] if t == "US-align" else [("bits>=50", 50.0)])
    for tset, mm in (("all", m), ("all-alpha", m[m.alpha]), ("b, c, d", m[~m.alpha])):
      for lab, c in cuts:
        h = mm.assign(h=(mm.s.fillna(-np.inf) > c) if "suiteB" in lab else (mm.s.fillna(-np.inf) >= c)).groupby(["k", "q0"]).h.agg(["sum", "size"]); f, v_ = h.loc["fwd"].loc[qs], h.loc["rev"].loc[qs]
        rr = lambda w, x: 1000 * (w @ x["sum"].values) / (w @ x["size"].values); one = np.ones(len(qs)); bf, bv = rr(W, f), rr(W, v_); ci = lambda x: np.percentile(x, [2.5, 97.5])
        rows.append(dict(tool=t, targets=tset, cut=lab, value=c, fwd=rr(one, f), fwd_lo=ci(bf)[0], fwd_hi=ci(bf)[1], rev=rr(one, v_), rev_lo=ci(bv)[0], rev_hi=ci(bv)[1],
                         diff=rr(one, v_) - rr(one, f), lo=ci(bv - bf)[0], hi=ci(bv - bf)[1], queries_hit_fwd=int((f["sum"] > 0).sum()), queries_hit_rev=int((v_["sum"] > 0).sum())))
r = pd.DataFrame(rows); r.to_csv(f"{OUT}/e3_reversed_pairs.tsv", sep="\t", index=False, float_format="%.4f"); print("\n== E3 pairs (different fold from the parent)"); print(r.round(3).to_string())
rows = []
for adj in ("on", "off"):
    for k in ("fwd", "rev"):
        d = pd.read_csv(f"{R}/search_via_{k}_{adj}.tsv", sep="\t"); q = d["query"].str.rsplit("-", n=1).str[0]
        d = d[q.map(dom.fold) != d.target.map(pd.read_csv(LABELS, sep="\t").set_index("sid").fold)]
        w = lambda c: int(d[c]["query"].nunique())
        rows.append(dict(tool="via search", adjust=adj, k=k, rows=len(d), z6=(d.z >= 6).sum(), z6_lowscore=((d.z >= 6) & (d.score < 4)).sum(), z8=(d.z >= 8).sum(), score4=(d.score >= 4).sum(),
                         sz20=(d.score_plus_z >= 20).sum(), q_z8=w(d.z >= 8), q_score4=w(d.score >= 4), q_sz20=w(d.score_plus_z >= 20)))
r = pd.DataFrame(rows); r.to_csv(f"{OUT}/e3_reversed_search.tsv", sep="\t", index=False); print("\n== E3 via search vs SCOPe40"); print(r.to_string())
rows = []
for k in ("fwd", "rev"):
    d = pd.read_csv(f"{R}/search_fs_{k}.m8", sep="\t", names=FC); d["target"] = nm(d.target); q = nm(d["query"]).str.rsplit("-", n=1).str[0]
    d = d[q.map(dom.fold) != d.target.map(pd.read_csv(LABELS, sep="\t").set_index("sid").fold)]
    rows.append(dict(k=k, rows=len(d), **{f"E<={e}": int((d.evalue <= e).sum()) for e in (1e-3, 0.1, 1)}, q_E0p001=int(d[d.evalue <= 1e-3]["query"].nunique())))
r = pd.DataFrame(rows); r.to_csv(f"{OUT}/e3_reversed_search_fs.tsv", sep="\t", index=False); print("\n== E3 Foldseek search"); print(r.to_string())
