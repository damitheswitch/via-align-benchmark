import sys, os
from concurrent.futures import ThreadPoolExecutor
P, W, OUT = sys.argv[1:4]; os.environ["BENCH_WORK"] = W
src = open(f"{P}/scripts/headline_tables.py", encoding="utf8").read(); src = src[:src.index("fin=lambda")].replace("HERE=pathlib.Path(__file__).resolve().parent;", "")
sys.argv = ["x", "b2fix"]; exec(src)
def tmm(): d = pd.read_csv(O + "/us.tsv", sep="\t", header=None, comment="#", usecols=[0,1,2,3]); d["s"] = d[[2,3]].mean(axis=1); return d[[0,1,"s"]]
L = {"search full (0.5% run)": lambda: mat(via(nat, "score_plus_z")), "via aligner": lambda: mat(via(O + "/via_exh.tsv", "z"), none=("-",)), "LoL mode0": lambda: mat(m8(lol, 3)), "Foldseek": lambda: mat(m8(O + "/fs_exh.m8", 3)), "US mean TM": lambda: mat(tmm())}
with ThreadPoolExecutor(5) as ex: V = dict(zip(L, ex.map(lambda f: f(), L.values())))
HD = R + "suiteH_b2fix/"; tm = pd.read_csv(HD + "two_members.tsv", sep="\t"); f2i = {f: i for i, f in enumerate(dom.domain_file)}
cut = lambda v, a: max(np.partition(v, len(v)-1-int(a*len(v)))[len(v)-1-int(a*len(v))], -1e9)
size = np.bincount(H[I][hard], minlength=nh); acc = {}
def one(r):
    A = np.zeros(n, bool); A[[f2i[f] for f in tm.file[tm.r == r]]] = True; sel = A[I] & A[J]; hs, ns = hard & sel, neg & sel; o = {}
    for k, v in {"search, two-member database": mat(via(f"{HD}two_r{r}.tsv", "score_plus_z")), **V}.items(): o[k] = pd.Series((v[hs] > cut(v[ns], .005)).astype(float), index=H[I][hs])
    return o
with ThreadPoolExecutor(6) as ex:
    for o in ex.map(one, range(1, 21)):
        for k, s_ in o.items(): acc.setdefault(k, []).append(s_)
M = pd.DataFrame({k: pd.concat(x).groupby(level=0).mean() for k, x in acc.items()}); z = size[M.index]
ref = M["search, two-member database"]; print("check, all groups (paper 66.7 / 53.5 / 53.4 / 50.6 / US 52.6):", (100*M.mean()).round(1).to_dict())
rng = np.random.default_rng(0); rows = []
bins = [("1", z == 1), ("2-5", (z >= 2) & (z <= 5)), ("6-20", (z >= 6) & (z <= 20)), ("21-100", (z >= 21) & (z <= 100)), (">100", z > 100), ("1-5", z <= 5), (">5", z > 5)]
for lab, m in bins:
    for k in M:
        if k.startswith("search, two"): continue
        x = (ref - M[k])[m].to_numpy(); b = x[rng.integers(0, len(x), (5000, len(x)))].mean(1)
        rows.append(dict(hard_pairs_in_group=lab, groups=len(x), rival=k, search2=100*ref[m].mean(), rival_recall=100*M[k][m].mean(), lead=100*x.mean(), lo=100*np.percentile(b, 2.5), hi=100*np.percentile(b, 97.5)))
D = pd.DataFrame(rows).round(1); D.to_csv(OUT, sep="\t", index=False); print(D.to_string(index=False))
# trend: change in lead from small to large groups, groups resampled within each side
for k in M:
    if k.startswith("search, two"): continue
    x = (ref - M[k]).to_numpy(); a, b = x[z > 5], x[z <= 5]; q = a[rng.integers(0, len(a), (5000, len(a)))].mean(1) - b[rng.integers(0, len(b), (5000, len(b)))].mean(1)
    from scipy.stats import spearmanr
    r = spearmanr(z, x); print(k, "lead(>5) - lead(<=5):", round(100*(a.mean()-b.mean()), 1), np.round(100*np.percentile(q, [2.5, 97.5]), 1), "spearman", round(r[0], 2), "p", round(r[1], 4))
