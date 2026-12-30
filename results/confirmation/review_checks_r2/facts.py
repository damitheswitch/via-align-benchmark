"""Counts quoted in the paper about Test 2: sequence matches between queries and targets, family codes, unobserved residues. Reads the data folder of test2_scores.tar.gz.
Usage: python -I facts.py DATA OUT"""
import sys, pandas as pd
D, O = sys.argv[1:3]; R = lambda f: pd.read_csv(f, sep="\t", dtype=str, keep_default_na=False); q, t = R(D + "/queries.tsv"), R(D + "/targets.tsv"); rows = []; add = lambda k, v: rows.append((k, f"{v:g}"))
s = lambda c: c.str.replace(".pdb", "", regex=False); q["n"], t["n"] = s(q.domain_file), s(t.file); assert q.n.is_unique and t.n.is_unique
p = q[["n", "h_id", "f_id"]].merge(t[["n", "h_id", "f_id", "known"]], on="h_id", suffixes=("_q", "_t")); p["known"] = p.known.astype(int); little = p[p.known <= 36]; code = little[little.f_id_q != little.f_id_t]
zero = code.f_id_q.str.endswith(".0").astype(int) + code.f_id_t.str.endswith(".0").astype(int)
add("related pairs", len(p)); add("related pairs, 1-36 known", len(little)); add("different family codes, 1-36 known", len(code))
for k, n in ((0, "none"), (1, "one"), (2, "both")): add(f"different family codes, 1-36 known: {n} unassigned", int((zero == k).sum()))
h = pd.read_csv(D + "/aud/id.m8", sep="\t", header=None, names="q t identity length coverage e".split()); h["q"], h["t"] = s(h.q), s(h.t); assert h.q.isin(q.n).all() and h.t.isin(t.n).all() and h[["identity", "coverage", "e"]].notna().all().all()
h = h.merge(p[["n_q", "n_t", "known"]], left_on=["q", "t"], right_on=["n_q", "n_t"], how="left"); lim = h[(h.identity >= .3) & (h.coverage >= .5)]; m = lim[lim.e < 1e-3]
add("sequence matches within the holdout limits (30% identity, half of the domain, E < 0.001)", len(m)); add("their queries", m.q.nunique()); add("of them related", int(m.known.notna().sum())); add("of them in groups with 1-36 known", int((m.known <= 36).sum()))
add("lowest identity, percent", round(100 * m.identity.min(), 1)); add("highest identity, percent", round(100 * m.identity.max(), 1)); add("matches within the limits at any E", len(lim)); add("related pairs with E < 0.001", int(((h.e < 1e-3) & h.known.notna()).sum()))
add("targets", len(t)); add("targets with unobserved residues", int((t.observed.astype(float) < 1).sum())); add("lowest observed share, percent", round(100 * t.observed.astype(float).min(), 1))
pd.DataFrame(rows, columns=["count", "value"]).to_csv(O + "/facts.tsv", sep="\t", index=False); print(pd.DataFrame(rows).to_string(index=False, header=False))
