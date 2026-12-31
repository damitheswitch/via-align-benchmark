"""Paired interval for the drop in the lead of via-align search when H-groups, not pairs, get equal weight (Test 1, 0.5% FPR). Exploratory, made after all results were known. No engine is run.
Uses the sets, cut-offs, seed and 1,000 H-group draws of scripts/sensitivity/b2_audit.py; pooled and averaged recall come from the same draw. Stops unless the published leads and intervals are reproduced.
Usage: python -I run6.py PROJECT WORK CACHE"""
import os, sys
P, WK, CA = sys.argv[1:4]; OUT = f"{P}/results/confirmation/revision_r1"; os.makedirs(OUT, exist_ok=True); SENS = f"{P}/results_v1/sensitivity"
src = open(f"{P}/scripts/sensitivity/b2_audit.py", encoding="utf8").read(); src = src[:src.index("ST = {k: setup")]; sys.argv = ["x", WK, "b2fix", CA, SENS, "4"]; exec(src)
mean2 = lambda t: (ld(t, "TM1") + ld(t, "TM2")) / 2
T = {k: T[k] for k in ("VIA search (score+Z)", "VIA aligner (Z)", "Foldseek (bits)", "LoL-align mode 1 (bits)")} | {"US-align (mean TM)": lambda: pairs(mean2("us"))}
ST = {"all": setup(none)}; del ST["all"]["boot"]["X"]; SE = REF[0]; q = FP.index(.005)
with get_context("fork").Pool(4) as p: R = dict(p.imap_unordered(one, T, chunksize=1))
pub = pd.read_csv(f"{SENS}/B2_sensitivity.tsv", sep="\t"); pub = pub[(pub.set == "all") & (pub.resampled == "H-groups") & (pub.fpr_target == .005)].set_index(["measure", "tool"]); rows = []
for t in T:
    if t == SE: continue
    L = R[SE]["all", "QH"][q] - R[t]["all", "QH"][q]; pt = np.array(R[SE]["all", "P", .005][:2]) - np.array(R[t]["all", "P", .005][:2]); assert np.isfinite(L).all()
    if t in pub.index.get_level_values(1):
        for m, nm in enumerate(("pooled", "group mean")): y = pub.loc[nm, t]; assert max(abs(pt[m] - y.search_minus), *abs(np.percentile(L[:, m], [2.5, 97.5]) - [y.search_minus_lo, y.search_minus_hi])) < 2e-6, (t, nm)
    d = L[:, 0] - L[:, 1]; rows.append(dict(tool=t, fpr=.005, lead_pooled=pt[0], lead_group_mean=pt[1], drop=pt[0] - pt[1], drop_lo=np.percentile(d, 2.5), drop_hi=np.percentile(d, 97.5), share_of_draws_with_drop=(d > 0).mean()))
D = pd.DataFrame(rows); D.to_csv(f"{OUT}/B2_weighting_drop.tsv", sep="\t", index=False, float_format="%.5f"); print("published leads and intervals reproduced"); print(D.round(4).to_string())
