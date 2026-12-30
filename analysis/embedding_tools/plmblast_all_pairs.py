"""pLM-BLAST global mode for all ordered pairs: residue cosine matrix on the GPU, then the authors' own compiled alignment and traceback, then the authors' score (mean similarity along the path) and length rules.
Usage: python plmrun.py test|full"""
import sys, time, glob, random, torch, numpy as np, csv; csv.field_size_limit(10**9)
sys.path.insert(0, "/content/pLM-BLAST"); import numba; numba.set_num_threads(2)
import alntools as aln
from alntools.numeric import fill_matrix_global, traceback_from_point_opt2
from alntools.numeric import embedding_local_similarity
@numba.njit(parallel=True)
def row(D, st, out):
    h = D.shape[0]
    for k in numba.prange(len(st) - 1):
        sub = D[:, st[k]:st[k + 1]].copy(); w = sub.shape[1]; H = fill_matrix_global(sub, np.float32(0.5)); p = traceback_from_point_opt2(H, (h, w), 0.5); m = len(p)
        ylen, xlen = p[0, 0] - p[m - 1, 0], p[0, 1] - p[m - 1, 1]
        if m < 25 or min(ylen, xlen) <= 25: out[k] = np.nan; continue
        s = 0.0
        for i in range(m): s += sub[p[i, 0] - 1, p[i, 1] - 1]
        out[k] = s / m
rows = list(csv.DictReader(open("/content/plm/b2.csv"))); ids = [r["id"] for r in rows]; assert ids == [l[1:].strip() for l in open("/content/in/b2.fasta") if l[0] == ">"] and [int(r["queryid"]) for r in rows] == list(range(1708))
E = [torch.load(f"/content/plm/b2/{i}.emb").float() for i in range(1708)]; assert all(len(e) == int(r["seqlens"]) == len(r["sequence"]) for e, r in zip(E, rows)); assert all(torch.isfinite(e).all() for e in E)
random.seed(7); n = 1708; pick = list(range(n)) if sys.argv[1] == "full" else random.sample(range(n), 40); st = np.r_[0, np.cumsum([len(E[i]) for i in pick])].astype(np.int64)
G = torch.cat([E[i] for i in pick]).cuda(); G = G / G.norm(dim=1, keepdim=True); M = np.full((len(pick), len(pick)), np.nan, np.float32); t = time.time()
for a, i in enumerate(pick):
    D = (G[st[a]:st[a + 1]] @ G.T).cpu().numpy(); row(D, st, M[a])
    if a == 0: t = time.time()
    if a % 50 == 0: print(a, round(time.time() - t, 1), flush=True)
print("ms per pair", 1000 * (time.time() - t) / max(1, (len(pick) - 1) * len(pick)))
if sys.argv[1] == "test":
    m = aln.Extractor(enh=False, norm=False, bfactor="global", sigma_factor=2.0, gap_penalty=0.5, min_spanlen=25, window_size=15); m.FILTER_RESULTS = True; O = np.full_like(M, np.nan); c = 0
    for a in range(0, 40):
        for b in random.sample(range(40), 12):
            r = m.full_compare(E[pick[a]].numpy(), E[pick[b]].numpy()); c += 1; O[a, b] = np.nan if r is None or len(r) == 0 else r.score.max()
            assert np.isnan(O[a, b]) == np.isnan(M[a, b]), (a, b)
    d = np.abs(O - M); print("compared", c, "with score", int(np.isfinite(d).sum()), "largest difference", np.nanmax(d), "above 1e-5:", int((d > 1e-5).sum())); print("TESTDONE")
else: np.save("/content/out/pLM-BLAST.npy", M); print("missing", int(np.isnan(M).sum()), "PLMDONE")
