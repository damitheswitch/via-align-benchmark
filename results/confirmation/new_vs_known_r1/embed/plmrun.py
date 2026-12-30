"""pLM-BLAST global mode for the 800 queries against the 2,070 targets, and every fourth query against all queries as a control: residue cosine matrix on the GPU, then the authors' own compiled alignment and traceback, then the authors' score (mean similarity along the path) and length rules.
Usage: python plmrun.py test|full"""
import os, sys, time, glob, random, torch, numpy as np, csv; csv.field_size_limit(10**9)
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
rows = list(csv.DictReader(open("/content/plm/b2.csv"))); ids = [r["id"] for r in rows]; assert ids == [l[1:].strip() for l in open("/content/in/b2.fasta") if l[0] == ">"] and [int(r["queryid"]) for r in rows] == list(range(2870))
E = [torch.load(f"/content/plm/b2/{i}.emb").float() for i in range(2870)]; assert all(len(e) == int(r["seqlens"]) == len(r["sequence"]) for e, r in zip(E, rows)); assert all(torch.isfinite(e).all() for e in E)
random.seed(7); n = 2870; pick = list(range(n)) if sys.argv[1] == "full" else random.sample(range(n), 40); st = np.r_[0, np.cumsum([len(E[i]) for i in pick])].astype(np.int64)
G = torch.cat([E[i] for i in pick]).cuda(); G = G / G.norm(dim=1, keepdim=True); M = np.full((800 if sys.argv[1] == 'full' else 40, len(pick)), np.nan, np.float32); t = time.time()
full = sys.argv[1] == 'full'; os.makedirs('/content/rows', exist_ok=True)
for a, i in enumerate(pick[:len(M)]):
    B = f'/content/rows/{a // 50:02d}.npy'  # finished blocks of 50 queries are kept and not computed again
    if full and os.path.exists(B):
        if a % 50 == 0: M[a:a + 50] = np.load(B)
        continue
    c = 0 if len(pick) == 40 or a % 4 == 0 else 800
    D = (G[st[a]:st[a + 1]] @ G[st[c]:].T).cpu().numpy(); row(D, st[c:] - st[c], M[a, c:])
    if full and a % 50 == 49: np.save('/content/block_tmp.npy', M[a - 49:a + 1]); os.replace('/content/block_tmp.npy', B)
    if a == 0: t = time.time()
    if a % 50 == 0: print(a, round(time.time() - t, 1), flush=True)
print("ms per pair", 1000 * (time.time() - t) / max(1, (len(M) - 1) * len(pick)))
if sys.argv[1] == "test":
    m = aln.Extractor(enh=False, norm=False, bfactor="global", sigma_factor=2.0, gap_penalty=0.5, min_spanlen=25, window_size=15); m.FILTER_RESULTS = True; O = np.full_like(M, np.nan); c = 0
    for a in range(0, 40):
        for b in random.sample(range(40), 12):
            r = m.full_compare(E[pick[a]].numpy(), E[pick[b]].numpy()); c += 1; O[a, b] = np.nan if r is None or len(r) == 0 else r.score.max()
            assert np.isnan(O[a, b]) == np.isnan(M[a, b]), (a, b)
    d = np.abs(O - M); print("compared", c, "with score", int(np.isfinite(d).sum()), "largest difference", np.nanmax(d), "above 1e-5:", int((d > 1e-5).sum())); print("TESTDONE")
else: np.save("/content/out/pLM-BLAST.npy", M); print("missing", int(np.isnan(M[:, 800:]).sum()), "PLMDONE")
