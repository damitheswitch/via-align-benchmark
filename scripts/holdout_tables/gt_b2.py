"""Suite B2 with GTalign added. Reuses the scores, cut-off rule, seeds and bootstrap of analyze_suiteH_round3.py; the other tools' numbers must come out unchanged (asserted).
Score: TM by the longer chain (smaller of the two TM-scores), better of the two directions; a pair GTalign does not report is never a hit.
Usage: python -I analyze_gtalign_b2.py PROJECT_DIR WORK_DIR OUT_DIR [test]    test = US-align scores stand in for GTalign (checks the code without looking at GTalign)
"""
import glob, sys, numpy as np, pandas as pd
from sklearn.metrics import roc_auc_score, average_precision_score
PD, WD, FINAL = sys.argv[1:4]; TEST = len(sys.argv) > 4; SRC = open(f"{PD}/scripts/holdout_tables/round3.py").read(); SRC = SRC[SRC.index("import sys"):]
CUT1, CUT2 = SRC.index("end = np.isfinite"), SRC.index("# 3 directed"); sys.argv = ["x", PD, WD, FINAL]; exec(SRC[:CUT1])
OUT = FINAL; GT, GD = "GTalign (TM, longer)", "GTalign default (TM, longer)"; MS = {}
def gload(pat):
    m = np.full((n, n), -np.inf, np.float32)
    for f in sorted(glob.glob(pat)):
        d = pd.read_csv(f, sep="\t"); i, j = d["query"].map(ix), d.target.map(ix); assert i.notna().all() and j.notna().all(), f
        m[i.astype(int), j.astype(int)] = d[["tm_query", "tm_target"]].min(axis=1)
    return m
if TEST: V[GT] = V[US].copy(); V[GD] = np.where(V[US] >= .3, V[US], -np.inf)
else:
    for k, s in ((GT, "main"), (GD, "def")):
        fs_ = glob.glob(f"{WD}/results/gt_b2fix/part/{s}_b*.tsv"); print(k, "parts", len(fs_))
        if len(fs_) < 100: continue
        m = gload(f"{WD}/results/gt_b2fix/part/{s}_b*.tsv"); off_ = ~np.eye(n, dtype=bool); print("  directed pairs reported", np.isfinite(m[off_]).mean()); assert s == "def" or np.isfinite(m).all()
        z = np.abs(m - m.T)[off_ & np.isfinite(m) & np.isfinite(m.T)]; print("  |forward - swapped|: median %.4f, 99%% %.4f, max %.4f, share > 0.01 %.4f" % (np.median(z), np.percentile(z, 99), z.max(), (z > .01).mean())); MS[k] = m; V[k] = np.maximum(m, m.T)[I, J]
KEEP = [k for k in (SE, AL, FO, IT, TM, US, DA, RS, OW, GT, GD, "LoL-align (bits)") if k in V]; V = {k: V[k] for k in KEEP}; ren = {"h_thresholds": "gt_thresholds", "h_robust": "gt_robust", "h_parts": "gt_parts"}; body = SRC[CUT1:CUT2]
for k, v in ren.items(): body = body.replace(f'"{k}"', f'"{v}"')
body = body.replace("(AC, AL), (OW, \"LoL-align (bits)\"), (AC, \"LoL-align (bits)\"), (SE, \"LoL-align (bits)\"), (AL, \"LoL-align (bits)\")):", "(SE, GT), (AL, GT), (OW, GT), (GT, US), (GT, DA), (GT, FO), (GT, IT), (GT, TM), (AL, \"LoL-align (bits)\"), (\"LoL-align (bits)\", FO), (\"LoL-align (bits)\", IT), (\"LoL-align (bits)\", US), (\"LoL-align (bits)\", DA)):").replace("(OW, AC), ", "").replace('"0.434%": end}; cut', '"0.434%": end, "0.5%": .005, "1%": .01}; cut')
exec(body)
old = pd.read_csv(f"{FINAL}/../suiteH/h_robust.tsv", sep="\t").set_index(["at", "measure", "tool"]); new = pd.read_csv(f"{OUT}/gt_robust.tsv", sep="\t").set_index(["at", "measure", "tool"]); c = old.index.intersection(new.index); e = np.abs(old.loc[c].values - new.loc[c].values).max(); print("CHECK other tools unchanged: rows", len(c), "largest difference", e); assert e < 2e-5
if TEST: assert (P0[GT, "0.434%"] == np.array(P0[US, "0.434%"])).all(); print("TEST ok: stand-in equals US-align"); sys.exit()
rows = []; hv = hard | neg; am = X[I] == X[J]; am &= H[I] != H[J]; easy = F[I] == F[J]
for k, v in V.items():
    w = np.where(np.isfinite(v[hv]), v[hv], v[hv][np.isfinite(v[hv])].min() - 1); r = dict(tool=k, auc=roc_auc_score(hard[hv], w), ap=average_precision_score(hard[hv], w))
    for x in (.0001, .001, .0025, end, .005, .01): r[f"hard@{100*x:.3g}%"] = (v[hard] > max(thr(v[neg], x), -1e9)).mean()
    r["easy@0.434%"] = (v[easy] > cut[k, "0.434%"]).mean(); r["negTM05@0.434%"] = (v[neg & (V[US] >= .5)] > cut[k, "0.434%"]).mean(); r["sameX@0.434%"] = (v[am] > cut[k, "0.434%"]).mean(); rows.append(r)
save(rows, "gt_summary"); g = np.unique(np.round(np.logspace(-4, -2, 41), 6)); rows = []
for k in (GT, GD):
    if k in V:
        sv = np.sort(V[k][neg])[::-1]
        for x in g:
            q = sv[int(x * len(sv))]
            if np.isfinite(q): rows.append(dict(tool=k, fpr=x, recall=(V[k][hard] > q).mean()))
pd.DataFrame(rows).to_csv(f"{OUT}/gt_curves.tsv", sep="\t", index=False, float_format="%.5f")
R_ = glob.glob(f"{WD}/results/gt_b2fix/part/rep_b*.tsv")
if R_ and GT in MS:  # same command, same thread count, run twice
    r = gload(f"{WD}/results/gt_b2fix/part/rep_b*.tsv"); q = np.isfinite(r).all(1); z = np.abs(r[q] - MS[GT][q]); t = cut[GT, "0.434%"]; f = ((r[q] > t) != (MS[GT][q] > t)); print("repeat: queries", q.sum(), "share changed %.4f, > 0.01 %.4f, max %.3f, calls flipped %d of %d hits" % ((z > 5e-5).mean(), (z > .01).mean(), z.max(), f.sum(), (r[q] > t).sum()))
    save([dict(queries=q.sum(), changed=(z > 5e-5).mean(), gt001=(z > .01).mean(), max=z.max(), flipped=f.sum(), hits=(r[q] > t).sum())], "gt_repeat")