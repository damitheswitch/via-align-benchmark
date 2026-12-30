import sys, os, pathlib
P, W, OUT = sys.argv[1:4]; os.environ["BENCH_WORK"] = W
src = open(f"{P}/scripts/headline_tables.py", encoding="utf8").read(); src = src[:src.index("fin=lambda")].replace("HERE=pathlib.Path(__file__).resolve().parent;", "")
sys.argv = ["x", "b2fix"]; exec(src)
S1, S2 = "search 0.5% run", "search default"
def tmm(): d = pd.read_csv(O + "/us.tsv", sep="\t", header=None, comment="#", usecols=[0,1,2,3]); d["s"] = d[[2,3]].mean(axis=1); return d[[0,1,"s"]]
V = {S1: mat(via(nat, "score_plus_z")), "via aligner": mat(via(O + "/via_exh.tsv", "z"), none=("-",)), "LoL mode0": mat(m8(lol, 3)), "Foldseek": mat(m8(O + "/fs_exh.m8", 3)), "Foldseek 3 rounds": mat(m8(O + "/fs_iter.m8", 3)), "US mean TM": mat(tmm())}
pdb = dom.pdb.str.lower().to_numpy(); ch = (dom.pdb.str.lower() + "_" + dom.chain).to_numpy()
sp = pdb[I] == pdb[J]; sc = ch[I] == ch[J]
q = lambda m: len(np.unique(np.r_[I[m], J[m]]))
print("hard", hard.sum(), "same chain", (hard & sc).sum(), "same entry", (hard & sp).sum(), "| neg same chain", (neg & sc).sum(), "same entry", (neg & sp).sum())
print("queries with a hard relative: all", q(hard), "without same-chain", q(hard & ~sc), "without same-entry", q(hard & ~sp))
Wt = np.random.default_rng(0).multinomial(nh, np.ones(nh) / nh, 1000).astype(float); rows = []
def rec(v, hd, ng, f=.005):
    vn = v[ng]; k = int(f * ng.sum()); t = max(np.partition(vn, len(vn) - 1 - k)[len(vn) - 1 - k], -1e9)
    g = H[I][hd]; c = np.bincount(g, minlength=nh); r = np.bincount(g, v[hd] > t, minlength=nh); return r, c
base = {}
for lab, drop in (("all", sc & False), ("no same chain", sc), ("no same entry", sp)):
    hd, ng = hard & ~drop, neg & ~drop
    for k, v in V.items():
        r, c = rec(v, hd, ng); ok = c > 0; rows.append(dict(pairs=lab, tool=k, pooled=100*r.sum()/c.sum(), mean=100*(r[ok]/c[ok]).mean()))
        if lab == "all": base[k] = (r, c)
D = pd.DataFrame(rows); print(D.round(2).to_string(index=False)); D.to_csv(OUT, sep="\t", index=False)
c = base[S1][1]
for lo, hi in ((1,1),(2,5),(6,20),(21,100),(101,1000),(1001,10**9)):
    m = (c >= lo) & (c <= hi); print(f"hard pairs per group {lo}-{hi}: groups {m.sum()}, pairs {c[m].sum()}", {k: (round(100*base[k][0][m].sum()/max(c[m].sum(),1),1), round(100*(base[k][0][m]/c[m]).mean(),1)) for k in base} if m.any() else "")
