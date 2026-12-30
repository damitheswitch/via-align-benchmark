"""Suite F analysis. Usage: python -I analyze_suiteF.py RAW_DIR LABELS.tsv OUT_DIR
Cross-fold hit = target in another SCOP fold with score+z >= 20 (README: 'about 19 of 20' such hits share family or fold)."""
import os, sys, glob
import warnings
import numpy as np, pandas as pd
warnings.filterwarnings("ignore")
R, LAB, OUT = sys.argv[1:4]; os.makedirs(OUT, exist_ok=True); pd.set_option("display.width", 230); pd.set_option("display.max_columns", 40)
fold = pd.read_csv(LAB, sep="\t").set_index("sid").fold; inp = pd.read_csv(f"{R}/f_inputs.tsv", sep="\t").set_index("run").sids.str.split()
panel = inp["panel"]


def load(n, qs):
    d = pd.read_csv(f"{R}/{n}.tsv", sep="\t", low_memory=False); d = d[d["query"].isin(qs) & (d["query"] != d.target)]
    assert not d.duplicated(["query", "target"]).any(), n
    d["cross"] = d["query"].map(fold) != d.target.map(fold); return d.set_index(["query", "target"])


def top(d): return d.sort_values("score_plus_z", ascending=False).groupby("query").head(10).reset_index().groupby("query").target.apply(set)
def diff(a, b, qs):
    m = a.join(b, how="outer", lsuffix="0", rsuffix="1"); bo = m.dropna(subset=["z0", "z1"]); r = dict(rows0=len(a), rows1=len(b), only_one=1 - len(bo) / len(m), blocks_changed=(bo.blocks0 != bo.blocks1).mean(),
        dz_gt1=((bo.z0 - bo.z1).abs() > 1).mean(), dscore_gt1=((bo.score0 - bo.score1).abs() > 1).mean(), med_dsz=(bo.score_plus_z0 - bo.score_plus_z1).abs().median())
    ta, tb = top(a), top(b); r["top10"] = np.mean([len(ta.get(q, set()) & tb.get(q, set())) / len(ta.get(q, set()) | tb.get(q, set())) for q in set(ta.index) | set(tb.index)])  # queries with no hit in either run are skipped
    for lab, c in (("cross", True), ("same", False)):
        A, B = (set(x.index[(x.score_plus_z >= 20) & (x.cross == c)]) for x in (a, b)); r.update({f"{lab}0": len(A), f"{lab}1": len(B), f"{lab}_gained": len(B - A), f"{lab}_lost": len(A - B), f"{lab}_q_affected": len({q for q, _ in A ^ B})})
    return r


base = load("f1_none", panel); rows = [dict(kind="repeat", draw=0, **diff(base, load("f1_none_repeat", panel), panel))]; sets = {"none": base}
for f in sorted(glob.glob(f"{R}/f1_*[1-5].tsv")):
    n = os.path.basename(f)[:-4]
    if "alone" in n: continue
    d = load(n, panel); sets[n[3:]] = d; rows.append(dict(kind=n[3:-1], draw=int(n[-1]), **diff(base, d, panel)))
al = pd.concat([load(f"f1_alone{i:02d}", [s]) for i, s in enumerate(panel)]); sets["alone"] = al; rows.append(dict(kind="alone", draw=0, **diff(base, al, panel)))
r = pd.DataFrame(rows); assert (r.kind.value_counts().drop(["repeat", "alone"]) == 5).all(); r.to_csv(f"{OUT}/f1_companions.tsv", sep="\t", index=False, float_format="%.4f")
print("== F1 vs the 30-query panel alone in the call (mean of draws)"); print(r.drop(columns="draw").groupby("kind").mean().round(3).T.to_string())
print("range of cross-fold hits over draws:", r.groupby("kind").cross1.agg(["min", "max"]).T.to_dict())
S = pd.DataFrame({k: d.score_plus_z for k, d in sets.items()}); cross = S.index.get_level_values(0).map(fold) != S.index.get_level_values(1).map(fold); hit = S >= 20; H = []
for lab, m in (("cross-fold", cross), ("same fold", ~cross)):
    for g, qm in (("all", np.ones(len(S), bool)), ("Rossmann queries", S.index.get_level_values(0).map(fold) == "c.2"), ("TIM queries", S.index.get_level_values(0).map(fold) == "c.1"), ("other queries", ~S.index.get_level_values(0).map(fold).isin(["c.1", "c.2"]))):
        h = hit[m & qm]; a = h.any(axis=1); x = S[m & qm][a]; H.append(dict(pairs=lab, queries=g, hit_in_any=int(a.sum()), hit_in_all=int(h.all(axis=1).sum()), unstable=1 - h.all(axis=1).sum() / max(a.sum(), 1), median_range=(x.max(axis=1) - x.min(axis=1)).median() if len(x) else np.nan, absent_somewhere=int(x.isna().any(axis=1).sum())))
H = pd.DataFrame(H); H.to_csv(f"{OUT}/f1_stability.tsv", sep="\t", index=False, float_format="%.4f"); print(f"\n== pairs with score+z >= 20 in at least one of {S.shape[1]} contexts"); print(H.round(3).to_string(index=False))
x = S[cross & hit.any(axis=1)]; x = x.assign(lo=x.min(axis=1), hi=x.max(axis=1), n_hit=hit.loc[x.index].sum(axis=1)); x["range"] = x.hi - x.lo; x = x.sort_values("range", ascending=False); x.round(2).to_csv(f"{OUT}/f1_crossfold_pairs.tsv", sep="\t"); print(x[["lo", "hi", "range", "n_hit"]].head(8).round(1).to_string())
rows = []; q199 = inp["f2"][:199]
for adj in ("on", "off"):
    for k in ("noidx", "idx"):
        D = {n: load(f"f2_{n}_{k}_{adj}", q199) for n in (199, 200, 201)}
        for a, b in ((199, 200), (200, 201)): rows.append(dict(adjust=adj, db=k, step=f"{a}->{b}", **diff(D[a], D[b], q199)))
    for n in (200, 201): rows.append(dict(adjust=adj, db="idx vs noidx", step=str(n), **diff(load(f"f2_{n}_noidx_{adj}", q199), load(f"f2_{n}_idx_{adj}", q199), q199)))
r = pd.DataFrame(rows); r.to_csv(f"{OUT}/f2_query_count.tsv", sep="\t", index=False, float_format="%.4f"); print("\n== F2 (same 199 queries compared)"); print(r.round(3).to_string(index=False))
