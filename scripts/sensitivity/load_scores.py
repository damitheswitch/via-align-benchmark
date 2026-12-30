"""Fail-closed loader: every stored B2 (or B) score file -> directed n x n matrices (row = query, column = target).
A missing file, a repeated ordered pair, an unknown id, or a value that is neither a finite number nor a listed sentinel stops the run.
Usage: python -I load_scores.py WORK_DIR SET(b2fix|bfix) CACHE_DIR"""
import glob, json, os, sys; import numpy as np, pandas as pd
W, s, C = sys.argv[1:4]; R = f"{W}/results/{s}"; os.makedirs(C, exist_ok=True)
dom = pd.read_csv(f"{W}/data/{s}/final/suiteB_domains.tsv", sep="\t", dtype=str).sort_values("domain_id"); ids = dom.domain_id.to_numpy(); n = len(ids); K = pd.Series(np.arange(n), ids)
def ix(x):
    v = K.reindex(x.str.replace(r"^.*/", "", regex=True).str.replace(r"\.pdb.*$", "", regex=True).str.replace(r"_A$", "", regex=True)).to_numpy()
    if np.isnan(v).any(): raise ValueError(f"{int(np.isnan(v).sum())} ids not in the domain table, e.g. {x[np.isnan(v)].iloc[0]}")
    return v.astype(int)
def num(x, sent, what):
    m = x.isin(sent); v = np.full(len(x), np.nan)
    try: v[~m.to_numpy()] = x[~m].astype(float).to_numpy()
    except ValueError as e: raise ValueError(f"{what}: {e}")
    if not np.isfinite(v[~m.to_numpy()]).all(): raise ValueError(f"{what}: a value is not finite")
    return v, int(m.sum())
FS = "q t evalue bits alntm prob alnlen ql tl".split(); LO = "q t evalue bits qtm ttm lddt alnlen ql tl".split(); RS = "q t evalue aq qlo qhi ql tlo thi tl".split(); US = "q t TM1 TM2 RMSD ID1 ID2 IDali ql tl alnlen".split()
V = ("query", "target"); DA = "dali_results_corrected.tsv" if s == "b2fix" else "dali_results.tsv"
# tool: (files, column names or None for a header, query/target columns, {matrix: column}, sentinels meaning "not reported", every ordered pair expected)
T = {"via_search": (f"{R}/via_native20.tsv", None, V, dict(s="score_plus_z", al="aligned"), (), 0), "via_allvsall": (f"{R}/via_allvsall.tsv", None, V, dict(s="score_plus_z", al="aligned"), (), 0),
 "via_aligner": (f"{R}/via_exh.tsv", None, V, dict(s="z", al="aligned"), ("-",), 1), "fs_exh": (f"{R}/fs_exh.m8", FS, None, dict(s="bits", al="alnlen"), (), 1), "fs_iter3": (f"{R}/fs_iter.m8", FS, None, dict(s="bits", al="alnlen"), (), 0),
 "fs_iter0": (f"{W}/final_rows/{s}/fs_iter0.m8", FS, None, dict(s="bits", al="alnlen"), (), 0), "fs_tm": (f"{R}/fs_tm.m8", FS, None, dict(s="evalue", q100="bits", al="alnlen"), (), 1),
 "lol_md0": (f"{W}/md0/lol/{s}/part/*.m8", LO, None, dict(s="bits", own="evalue", al="alnlen"), (), 1), "lol_md1": (f"{R}/lol/*.m8", LO, None, dict(s="bits", own="evalue", al="alnlen"), (), 1),
 "reseek301": (f"{W}/final_rows/{s}/reseek3.tsv", RS, None, dict(s="aq", qlo="qlo", qhi="qhi"), (), 0), "reseek26": (f"{R}/reseek.tsv", RS, None, dict(s="aq", qlo="qlo", qhi="qhi"), (), 0),
 "us": (f"{R}/us.tsv", US, None, dict(TM1="TM1", TM2="TM2", al="alnlen"), (), 1), "dali": (f"{R}/dali/{DA}", None, ("file1", "file2"), dict(s="z", al="lali"), ("NA",), 0),
 "gt_main": (f"{W}/results/gt_{s}/part/main_b*.tsv", None, V, dict(TM1="tm_query", TM2="tm_target", al="aligned"), (), 1), "gt_def": (f"{W}/results/gt_{s}/part/def_b*.tsv", None, V, dict(TM1="tm_query", TM2="tm_target", al="aligned"), (), 0)}
rep = {}
for t in (sys.argv[4].split(",") if len(sys.argv) > 4 else T):
    pat, names, qt, cols, sent, full = T[t]; fs = sorted(glob.glob(pat)); assert fs, f"{t}: no file {pat}"
    want = list(qt or ("q", "t")) + list(cols.values())
    d = pd.concat([pd.read_csv(f, sep="\t", header=0 if names is None else None, names=names, usecols=want, dtype=str, keep_default_na=False, comment="#" if t == "us" else None) for f in fs]); q, u = ix(d[want[0]]), ix(d[want[1]]); key = q * n + u
    assert len(np.unique(key)) == len(d), f"{t}: repeated ordered pairs"; assert not full or len(d) == n * n, f"{t}: {len(d)} rows, expected {n * n}"
    rep[t] = dict(files=len(fs), rows=len(d), first_file=fs[0])
    if t == "via_aligner": assert (d.loc[d.z == "-", "aligned"] == "0").all(), "a '-' Z on a pair that has an alignment"  # "-" = no alignment found
    for m, c in cols.items():
        v, k = num(d[c], sent, f"{t}.{c}"); M = np.full(n * n, np.nan); M[key] = v; np.save(f"{C}/{t}.{m}.npy", M.reshape(n, n)); rep[t][f"sentinels_{c}"] = k
    print(t, rep[t], flush=True)
    json.dump(rep[t], open(f"{C}/{t}.load.json", "w"), indent=1); del d
