"""Control for pLM-BLAST: the earlier 1,708 domains, embedded again in their earlier order, 200 queries against 800. The alignment code is that of plmrun.py. Can be started again; finished steps are skipped."""
import subprocess
if not __import__("os").path.exists("/content/old/ok"):
    subprocess.run(["/content/v/bin/python", "embeddings.py", "start", "/content/old/b2.fasta", "/content/old/emb", "-embedder", "pt", "--gpu", "-bs", "0", "--asdir"], cwd="/content/pLM-BLAST", check=True); open("/content/old/ok", "w").close()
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
old = [l[1:].strip() for l in open("/content/old/b2.fasta") if l[0] == ">"]; new = [l[1:].strip() for l in open("/content/in/b2.fasta") if l[0] == ">"][:800]; ix = {x: i for i, x in enumerate(old)}; assert len(old) == 1708
rows = list(csv.DictReader(open("/content/old/emb.csv"))); assert [r["id"] for r in rows] == old
E = [torch.load(f"/content/old/emb/{ix[x]}.emb").float() for x in new]; assert all(len(e) == int(rows[ix[x]]["seqlens"]) for e, x in zip(E, new))
F = [torch.load(f"/content/plm/b2/{i}.emb").float() for i in range(800)]; print("largest embedding difference between the two batchings", max(float((x - y).abs().max()) for x, y in zip(E, F)), "domains equal", sum(torch.equal(x, y) for x, y in zip(E, F)))
st = np.r_[0, np.cumsum([len(e) for e in E])].astype(np.int64); G = torch.cat(E).cuda(); G = G / G.norm(dim=1, keepdim=True); M = np.full((200, 800), np.nan, np.float32)
for a in range(200):
    i = 4 * a; row((G[st[i]:st[i + 1]] @ G.T).cpu().numpy(), st, M[a])
    if a % 25 == 0: print("row", a, flush=True)
np.save("/content/old/control.npy", M); print("RECHECKDONE")
