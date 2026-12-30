"""FoldExplorer's own functions called one after another in a single process (its worker pool hangs when a worker is killed). Run inside the FoldExplorer folder."""
import os, pickle, torch, numpy as np
from util import GetFasta, ESM, GAT
from extract import generate_descriptors
if __name__ == "__main__":
    ids = [l[1:].strip() for l in open("/content/in/b2.fasta") if l[0] == ">"]; q = [d + ".pdb" for d in ids]; tmp = "/content/fetmp1"; os.makedirs(tmp, exist_ok=True); os.makedirs("/content/out/fe", exist_ok=True); dev = torch.device("cuda")
    fa = GetFasta("/content/in/pdb", q, tmp, 1).run_get_single_fasta(q); assert "".join(fa).replace(".pdb", "") == open("/content/in/b2.fasta").read(), "sequences differ"; open(tmp + "/p.fasta", "w").writelines(fa); print("fasta same as input", flush=True)
    r = dict(esm_feature_dict=ESM(tmp + "/p.fasta", tmp, dev).run_esm2(tmp + "/p.fasta")); print("esm", len(r["esm_feature_dict"]), flush=True); torch.cuda.empty_cache()
    r["raw_data_dict"] = GAT("/content/in/pdb", q, 1).run_single_proc(q); print("graphs", len(r["raw_data_dict"]), flush=True); assert set(r["esm_feature_dict"]) == set(r["raw_data_dict"]) == set(q)
    generate_descriptors(r, "/content/out/fe", dev); d = pickle.load(open("/content/out/fe/descriptors.pkl", "rb")); assert set(d) == set(q)
    X = np.stack([d[x] for x in q]).astype(np.float64); assert np.isfinite(X).all(); X /= np.linalg.norm(X, axis=1, keepdims=True); M = (X[:800] @ X.T).astype(np.float32); np.save("/content/out/FoldExplorer.npy", M); print("FEDONE", X.shape, float(M.min()), float(M.mean()))
