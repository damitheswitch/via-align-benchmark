"""Audited version of 2026-12-26 (v1_audit_fixes_r1): the names Foldseek gives to NMR models are read, so its pairs with 128 multi-model targets are no longer lost.
Suite C3 analysis: natural tails on hard pairs. Outcomes as fixed in build_suiteC3.py.
Usage: python -I analyze_suiteC3.py WORK_DIR OUT_DIR
"""
import os, sys, numpy as np, pandas as pd
W, OUT = sys.argv[1:3]; O = f"{W}/suiteC3"; R = f"{O}/res"; os.makedirs(OUT, exist_ok=True); rng = np.random.default_rng(0)
base = lambda s: s.astype(str).str.replace(r"^.*/", "", regex=True).str.replace(r":.*$", "", regex=True).str.replace(r"\.(pdb|ent)$", "", regex=True)
m = pd.read_csv(f"{O}/pairs_meta.tsv", sep="\t"); m["q"] = base(m.qfile); m["t"] = m.target; n0 = len(m)
def add(name, d, col):
    d = d.assign(q=base(d.q), t=base(d.t)); d[col] = pd.to_numeric(d[col], errors="coerce"); s = d.groupby(["q", "t"])[col].max().rename(name)
    global m; m = m.join(s, on=["q", "t"]); print(f"{name}: scored {m[name].notna().sum()} of {len(m)} listed pairs")
v = pd.read_csv(f"{R}/via_exh.tsv", sep="\t", low_memory=False).rename(columns={"query": "q", "target": "t"}); add("via aligner (Z)", v, "z"); add("query length used", v, "query_length")
p = pd.read_csv(f"{R}/via_pred.tsv", sep="\t", low_memory=False).rename(columns={"query": "q", "target": "t"}); x = v[["q", "t", "z"]].merge(p[["q", "t", "z"]], on=["q", "t"]); print("auto vs --query-kind predicted, t=0:", len(x), "pairs,", int((pd.to_numeric(x.z_x, errors="coerce").fillna(-99) != pd.to_numeric(x.z_y, errors="coerce").fillna(-99)).sum()), "differ")
# Foldseek names the models of an NMR file <id>_MODEL_<n>_<chain>. Only the first model counts, which is what the other tools read. A name that is still unknown stops the run.
f = pd.read_csv(f"{R}/fs.m8", sep="\t", names=["q", "t", "e", "bits"]); y = f.t.str.extract(r"^(.*)_MODEL_(\d+)_[^_]*$"); k = y[0].notna(); y[1] = y[1].astype(float); first = y[k].groupby(0)[1].min(); keep = ~k | (y[1] == y[0].map(first)); f.loc[k, "t"] = y.loc[k, 0]; f = f[keep]
known = {x[:-4] for x in os.listdir(f"{O}/t")}; bad = set(base(f.t)) - known; bad = {x for x in bad if x.rsplit("_", 1)[0] not in known}; assert not bad, sorted(bad)[:5]; print("models read as first:", len(first), "numbers", sorted(set(first))[:5]); add("Foldseek (bits)", f, "bits")
u = pd.read_csv(f"{R}/us.tsv", sep="\t", header=None, names="q t TM1 TM2 RMSD ID1 ID2 IDali L1 L2 Lali".split()); u["mn"] = u[["TM1", "TM2"]].min(axis=1); add("US-align (TM, target)", u, "TM2"); add("US-align (TM, longer)", u, "mn")
# better of the two directions: DaliLite often misses a pair when the tailed protein is the query but finds it when swapped (run_dali_swapped.sh)
dl = lambda d, a, b: pd.read_csv(f"{R}/{d}/dali_results.tsv", sep="\t", low_memory=False).rename(columns={"file1": a, "file2": b})[["q", "t", "z"]]
add("DaliLite, tailed protein as query (Z)", dl("dali", "q", "t"), "z"); add("DaliLite (Z)", pd.concat([dl("dali", "q", "t"), dl("dali_rev", "t", "q")]), "z"); assert len(m) == n0
T = ["via aligner (Z)", "DaliLite (Z)", "DaliLite, tailed protein as query (Z)", "Foldseek (bits)", "US-align (TM, target)", "US-align (TM, longer)"]
key = ["acc", "family", "target"]; fams = sorted(m.family.unique()); BW = rng.multinomial(len(fams), np.ones(len(fams)) / len(fams), 4000)
def cut(v, a): v = np.sort(v.fillna(-np.inf).values)[::-1]; return max(v[int(a * len(v))], -1e9)
def boot(d, fam):  # d per pair, resample Pfam families
    g = pd.DataFrame(dict(f=fam, d=d.astype(float))).groupby("f").d.agg(["sum", "count"]).reindex(fams).fillna(0).values; c = BW @ g[:, 1]; q = (BW @ g[:, 0])[c > 0] / c[c > 0]; return np.percentile(q, [2.5, 97.5])
rows, D = [], {}
for a in (.01, .05):
    for k in T:
        neg, pos = m[m.hard == 0], m[m.hard == 1]; t0 = cut(neg[neg["tail"] == 0][k], a); b = pos[pos["tail"] == 0].set_index(key)[k]
        for t in sorted(m["tail"].unique()):
            g = pos[pos["tail"] == t].set_index(key); bb = b.reindex(g.index); h, h0 = (g[k] > t0).values, (bb > t0).values; nt = neg[neg["tail"] == t]; tt = cut(nt[k], a); fam = g.index.get_level_values("family"); lo, hi = boot(h.astype(int) - h0, fam); D[a, k, t] = (h.astype(int) - h0, fam)
            both = g[k].notna().values & bb.notna().values
            rows.append(dict(fpr=a, tool=k, tail=t, pairs=len(g), families=fam.nunique(), cutoff=t0, recall_t0=h0.mean(), recall=h.mean(), change=(h.astype(int) - h0).mean(), lo=lo, hi=hi, lost=(h0 & ~h).sum(), gained=(h & ~h0).sum(), kept_of_found=h[h0].mean() if h0.any() else np.nan,
                             fpr_at_t=(nt[k] > t0).mean(), recall_recut=(g[k] > tt).mean(), median_score_change=np.median(g[k].values[both] - bb.values[both]), median_t0=bb.median()))
r = pd.DataFrame(rows); r.to_csv(f"{OUT}/c3_tails.tsv", sep="\t", index=False, float_format="%.4f"); pd.set_option("display.width", 260)
print(r.drop(columns=["families", "median_t0"]).round(3).to_string(index=False)); rows = []
for a in (.01, .05):
    for k in T[1:]:
        for t in (100, 200, 400):
            d = D[a, T[0], t][0] - D[a, k, t][0]; lo, hi = boot(d, D[a, k, t][1]); rows.append(dict(fpr=a, tail=t, via_minus=k, diff_in_change=d.mean(), lo=lo, hi=hi))
d = pd.DataFrame(rows); d.to_csv(f"{OUT}/c3_via_minus.tsv", sep="\t", index=False, float_format="%.4f"); print("\nchange with the tail: via aligner minus other tool\n", d.round(3).to_string(index=False))
# search mode against all of SCOPe40; false positives = domains of another fold, classes a-d
S = {t: f"{R}/search_{t:03d}.tsv" for t in (0, 25, 50, 100, 200, 400)}
if all(os.path.exists(f) for f in S.values()):
    lab = pd.read_csv(f"{W}/data/scope/labels.tsv", sep="\t").set_index("sid"); lab = lab[lab["class"].isin(list("abcd"))]; fold = (m.drop_duplicates("q").set_index("q").superfamily.str.rsplit(".", n=1).str[0]).to_dict(); Z = {}
    for t, f in S.items(): d = pd.read_csv(f, sep="\t", low_memory=False); d["q"], d["t"] = base(d["query"]), base(d["target"]); d = d[d.t.isin(lab.index) & d.q.isin(fold)]; d["neg"] = d.t.map(lab.fold) != d.q.map(fold); Z[t] = d
    rows = []; N = len(lab)
    for a in (.001, .002):
        z = Z[0]; s = np.sort(z[z.neg].score_plus_z)[::-1]; nq = m[m["tail"] == 0].q.nunique(); i = int(a * N * nq); c = s[i] if i < len(s) else -1e9
        b0 = Z[0].assign(k=Z[0].q.str[:-5] + "|" + Z[0].t).set_index("k").score_plus_z
        for t, z in Z.items():
            g = m[(m.hard == 1) & (m["tail"] == t)]; s = z.assign(k=z.q.str[:-5] + "|" + z.t).set_index("k").score_plus_z; k = g.q.str[:-5] + "|" + g.t; h, h0 = (k.map(s) > c).values, (k.map(b0) > c).values; lo, hi = boot(h.astype(int) - h0, g.family.values); nt = z[z.neg]
            rows.append(dict(fpr=a, tail=t, pairs=len(g), cutoff=c, recall_t0=h0.mean(), recall=h.mean(), change=h.mean() - h0.mean(), lo=lo, hi=hi, fpr_at_t=(nt.score_plus_z > c).sum() / (N * g.q.nunique())))
    d = pd.DataFrame(rows); d.to_csv(f"{OUT}/c3_search.tsv", sep="\t", index=False, float_format="%.5f"); print("\nvia search vs SCOPe40\n", d.round(4).to_string(index=False))
else: print("search runs not complete")
m.to_csv(f"{OUT}/c3_pairs.tsv", sep="\t", index=False)