"""All paper figures, drawn from results_v1/, the final tables (PDF for the paper, PNG to look at). Usage: python make_figures.py PROJECT_DIR"""
import json, os, sys
import numpy as np, pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager as fm
from statsmodels.stats.contingency_tables import mcnemar

P = sys.argv[1]; R = f"{P}/results_v1"; F = f"{P}/paper/figures"; os.makedirs(F, exist_ok=True)
for x in ("arial.ttf", "arialbd.ttf", "ariali.ttf"):
    for d0 in ("C:/Windows/Fonts", "/mnt/c/Windows/Fonts"):
        if os.path.exists(f"{d0}/{x}"): fm.fontManager.addfont(f"{d0}/{x}")
# one colour per tool in every figure (Okabe-Ito); each tool also has its own marker and is labelled in place
BLUE, SKY, ORANGE, GREEN, AMBER, PINK = "#0072B2", "#56B4E9", "#D55E00", "#009E73", "#E69F00", "#CC79A7"
INK, MUTE, LINE = "#222222", "#6f6f6f", "#d9d9d9"; LOL = "#7B3F99"
plt.rcParams.update({"font.family": ["Arial", "DejaVu Sans"], "font.size": 8, "axes.edgecolor": MUTE, "axes.linewidth": .7, "axes.labelcolor": INK, "axes.labelsize": 8,
    "text.color": INK, "xtick.color": MUTE, "ytick.color": MUTE, "xtick.labelcolor": INK, "ytick.labelcolor": INK, "xtick.labelsize": 7.5, "ytick.labelsize": 8, "xtick.major.width": .7, "ytick.major.width": .7,
    "xtick.major.size": 3, "ytick.major.size": 3, "axes.spines.top": False, "axes.spines.right": False, "legend.frameon": False, "mathtext.fontset": "custom", "mathtext.bf": "Arial:bold", "savefig.dpi": 300, "pdf.fonttype": 42})
tsv = lambda p: pd.read_csv(f"{R}/{p}", sep="\t")


def save(fig, name): fig.savefig(f"{F}/{name}.pdf"); fig.savefig(f"{F}/{name}.png"); plt.close(fig)
def title(ax, letter, text, x=0): ax.set_title(f"$\\bf{{{letter}}}$   {text}", loc="left", fontsize=8.5, pad=8, x=x)
BOX = dict(fc="white", ec="none", pad=1)  # keeps guide lines out of the numbers
def rows_axis(ax, n, labels=None):
    ax.set_ylim(-.6, n - .4); ax.set_yticks(range(n)[::-1]); ax.set_yticklabels(labels if labels else [""] * n); ax.tick_params(axis="y", length=0); ax.spines["left"].set_visible(False)


# ---------------- Fig 1: B2 at the FPR where the search list ends; each tool alone and with one hop
d = tsv("suiteH/h_matched_onehop.tsv"); d = d[d["at"].str.startswith("search list")].set_index("tool")
GT = "GTalign (TM, longer)";
T1 = [("via-align search", "via search (score+z)"), ("Foldseek iterative (auto)", "Foldseek iterative 0 (bits)"), ("Foldseek iterative (3 rounds)", "Foldseek iterative 3 (bits)"), ("Foldseek", "Foldseek (bits)"), ("Foldseek TM mode", "Foldseek TM mode (mean TM)"),
      ("via-align aligner", "via aligner (Z)"), ("GTalign", GT), ("US-align", "US-align (TM, longer)"), ("DaliLite", "DaliLite (Z)")]; T1.insert(2, ("LoL-align", "LoL-align mode 0 (bits)")); d = d.drop("Foldseek iterative 0 (bits) + one hop")  # its value with help is given in the text
fig, ax = plt.subplots(1, 2, figsize=(6.6, 3.7), gridspec_kw=dict(width_ratios=[1.1, 1]), layout="constrained"); n = len(T1)
a = ax[0]; rows_axis(a, n, [t for t, _ in T1])
for i, (t, k) in enumerate(T1):
    y = n - 1 - i; c = BLUE if t.startswith("via") else INK; r = 100 * d.recall[k]; a.plot([0, 76], [y, y], color=LINE, lw=.6, zorder=0)
    if i and k + " + one hop" in d.index:
        h = 100 * d.recall[k + " + one hop"]
        if abs(h - r) > 1.2: a.annotate("", (h, y), (r, y), arrowprops=dict(arrowstyle="-", color=c, lw=1.1, alpha=.55, shrinkA=0, shrinkB=3))
        a.plot(h, y, "o", ms=6, mfc="white", mec=c, mew=1.2, zorder=2); a.text(max(h, r) + 1.8, y, f"{r:.0f}" + (f" → {h:.0f}" if round(h) != round(r) else ""), va="center", fontsize=7.5, bbox=BOX)
    else: a.text(r + 1.8, y, f"{r:.0f}", va="center", fontsize=7.5, bbox=BOX)
    a.plot(r, y, "o", ms=6, color=c, zorder=3)
a.set_xlim(20, 74); a.set_xlabel("Hard pairs found (%)")
a.plot([], [], "o", ms=5.5, color=INK, label="alone"); a.plot([], [], "o", ms=5.5, mfc="white", mec=INK, mew=1.2, label="with help from a third domain"); a.legend(loc="lower right", fontsize=7, handletextpad=.2, borderpad=.1, bbox_to_anchor=(1.03, -.01), frameon=True, framealpha=1, edgecolor="none")
title(a, "a", "Recall at the same false-positive rate"); a = ax[1]; rows_axis(a, n); a.axvline(0, color=MUTE, lw=.8)
for i, (t, k) in enumerate(T1):
    if not i: continue
    y = n - 1 - i; c = BLUE if t.startswith("via") else INK; a.plot([-10, 70], [y, y], color=LINE, lw=.6, zorder=0)
    for q, dy, kw in ((k, .15, dict(color=c)), (k + " + one hop", -.15, dict(mfc="white", mec=c, mew=1.1))):
        if q not in d.index: continue
        r = d.loc[q]; a.plot([100 * r.lo, 100 * r.hi], [y + dy] * 2, color=c, lw=1.1, zorder=1); a.plot(100 * r.search_minus, y + dy, "o", ms=4.8, zorder=3, **kw)
a.set_xlim(-6, 56); a.set_xlabel("Lead of via-align search (points, 95% CI)"); title(a, "b", "Lead over each tool"); save(fig, "fig1_holdout")

# ---------------- Fig 2: overall recall is stable, single hits are not
c = tsv("suiteH/h_context_matched.tsv").set_index("run"); G2 = [("All in one call (reference)", ["all"]), ("Batches of 200", [f"b200_r{i}" for i in range(1, 6)]), ("Batches of 20", [f"b20_r{i}" for i in range(1, 4)]), ("One query per call", ["single"]),
     ("Database 10× larger", ["big_b200"]), ("Block size 200", ["block200"]), ("Block size 50", ["block50"])]
fig, ax = plt.subplots(1, 2, figsize=(6.6, 2.7), gridspec_kw=dict(width_ratios=[1.1, 1]), layout="constrained"); n = len(G2)
for a, col, lab in ((ax[0], "recall", "Hard pairs found (%)"), (ax[1], "hits_shared_with_all", "Hits shared with the reference (%)")):
    rows_axis(a, n, [g for g, _ in G2] if a is ax[0] else None)
    for i, (g, q) in enumerate(G2):
        y = n - 1 - i; v = 100 * c.loc[q, col]; m = v.mean(); a.plot([0, 100], [y, y], color=LINE, lw=.6, zorder=0); a.plot(m, y, "o", ms=6, color=BLUE if i else "white", mec=BLUE, mew=1.2, zorder=3); a.text(m + (1.5 if a is ax[0] else 2.6), y, f"{m:.0f}", va="center", fontsize=7.5, bbox=BOX)
    a.set_xlabel(lab)
a = ax[0]; a.set_xlim(27, 66)
for k, t in (("Foldseek (bits)", "Foldseek"), ("Foldseek iterative 0 (bits)", "Foldseek\niterative")): v = 100 * c.recall[k]; a.axvline(v, color=GREEN, lw=1, ls=(0, (4, 2)) if "iter" in t else "-", zorder=1); a.text(v + (.4 if "iter" in t else -.4), n - .55, t, color=GREEN, fontsize=7, ha="left" if "iter" in t else "right", va="top", linespacing=.95, bbox=BOX)
ax[1].set_xlim(50, 106); ax[1].set_xticks([50, 60, 70, 80, 90, 100]); title(ax[0], "a", "Recall holds across batches"); title(ax[1], "b", "Hits near the threshold change"); a.set_xlim(23, 66); save(fig, "fig2_context")

# ---------------- Fig 3: where the lead comes from
t2 = tsv("suiteH/h_two_groupci.tsv").set_index("tool").recall * 100; nv = tsv("suiteH/h_novelty.tsv"); nv = nv[nv.stratum.str.startswith("closest")]
fig, ax = plt.subplots(1, 2, figsize=(6.6, 2.75), gridspec_kw=dict(width_ratios=[1, 1.15]), layout="constrained"); a = ax[0]
B3 = [("via-align search,\nall relatives present", "search, full run", BLUE, 1), ("via-align search,\nno third relative", "search, no third relative", BLUE, 0), ("Foldseek", "Foldseek (bits)", GREEN, 1), ("LoL-align", "LoL-align mode 0 (bits)", LOL, 1), ("Foldseek iterative", "Foldseek iterative 0 (bits)", GREEN, 1), ("via-align aligner", "via aligner (Z)", SKY, 1), ("DaliLite", "DaliLite (Z)", ORANGE, 1)]
for i, (t, k, col, full) in enumerate(B3): y = len(B3) - 1 - i; a.barh(y, t2[k], .62, color=col if full else "white", edgecolor=col, linewidth=1.2); a.text(t2[k] + 1.2, y, f"{t2[k]:.0f}", va="center", fontsize=7.5)
rows_axis(a, len(B3), [b[0] for b in B3]); a.set_xlim(0, 78); a.set_xlabel("Hard pairs found (%)"); title(a, "a", "No third relative in the database")
a = ax[1]; x = np.arange(len(nv)); L3 = [("via-align search", "via search (score+z)", BLUE, "o"), ("LoL-align", "LoL-align mode 0 (bits)", LOL, "X"), ("Foldseek", "Foldseek (bits)", GREEN, "s"), ("via-align aligner", "via aligner (Z)", SKY, "D"), ("US-align", "US-align (TM, longer)", AMBER, "v"), ("DaliLite", "DaliLite (Z)", ORANGE, "^")]
off = {"Foldseek": 3.4, "US-align": 1.0, "via-align aligner": -1.4, "DaliLite": -1.2}
for t, k, col, mk in L3: v = 100 * nv[k].values; a.plot(x, v, color=col, lw=1.6, marker=mk, ms=5, mec="white", mew=.6); a.text(x[-1] + .18, v[-1] + off.get(t, 0), t, color=INK, fontsize=7.5, va="center")
a.set_xticks(x); a.set_xticklabels([f"{l}\n{int(p):,}" for l, p in zip(["<0.5", "0.5–0.6", "0.6–0.7", "0.7–0.8", "≥0.8"], nv.pairs)]); a.set_xlim(-.3, 5.75); a.spines["bottom"].set_bounds(-.3, 4.3); a.set_ylim(0, 75); a.set_ylabel("Hard pairs found (%)")
a.set_xlabel("TM-score to the closest pre-cut-off SCOPe40 domain\n(second row: number of pairs)", x=.4); title(a, "b", "From unfamiliar to familiar structures"); save(fig, "fig3_source")

# ---------------- Fig 4: disordered tails
dl = tsv("suiteC/suiteC_delta.tsv"); me = tsv("suiteC/suiteC_mechanism.tsv").sort_values("tail"); c3 = tsv("suiteC3/c3_tails.tsv"); c3 = c3[(c3.fpr == .01) & (c3["tail"] <= 200)]
fig, ax = plt.subplots(1, 2, figsize=(6.6, 2.7), layout="constrained"); a = ax[0]
for k, t, col, mk in (("z_default", "via-align", BLUE, "o"), ("z_dali", "DaliLite", ORANGE, "^")):
    q = dl[dl.metric == k].sort_values("tail"); a.fill_between(q["tail"], q.ci_lo, q.ci_hi, color=col, alpha=.16, lw=0); a.plot(q["tail"], q.median_delta, color=col, marker=mk, ms=5, mec="white", mew=.6, lw=1.6); a.text(412, q.median_delta.iloc[-1], t, fontsize=7.5, va="center")
v = (me.z_pred - me.z0).values; a.plot(me["tail"], v, color=MUTE, lw=1.2, ls=(0, (2, 2))); a.text(412, v[-1], "expected if the\ntail counted", fontsize=7.5, color=MUTE, va="center", linespacing=1); a.plot([0, 400], [0, 0], color=LINE, lw=.6, zorder=0)
a.set_xlim(-10, 530); a.set_xticks([0, 100, 200, 300, 400]); a.spines["bottom"].set_bounds(-10, 400); a.set_xlabel("Low-confidence tail kept (residues)", x=.4); a.set_ylabel("Median change in Z"); title(a, "a", "Close relatives: score")
a = ax[1]
for k, t, col, mk, o in (("via aligner (Z)", "via-align aligner", BLUE, "o", .4), ("Foldseek (bits)", "Foldseek", GREEN, "s", .1), ("US-align (TM, target)", "US-align (by target)", AMBER, "v", -.4), ("DaliLite (Z)", "DaliLite", ORANGE, "^", 0)):
    q = c3[c3.tool == k].sort_values("tail"); y = 100 * q.change.values
    if k.startswith("Dali"): a.fill_between(q["tail"], 100 * q.lo, 100 * q.hi, color=col, alpha=.16, lw=0)
    a.plot(q["tail"], y, color=col, marker=mk, ms=5, mec="white", mew=.6, lw=1.6); a.text(207, {"via-align aligner": 1.9, "Foldseek": 0, "US-align (by target)": -1.9}.get(t, y[-1]), t, fontsize=7.5, va="center")
a.plot([0, 200], [0, 0], color=LINE, lw=.6, zorder=0); a.set_xlim(-5, 290); a.set_xticks([0, 50, 100, 150, 200]); a.spines["bottom"].set_bounds(-5, 200); a.set_ylim(-22, 4); a.set_xlabel("Low-confidence tail kept (residues)", x=.36); a.set_ylabel("Change in pairs found (points)"); title(a, "b", "Distant relatives: detection"); save(fig, "fig4_tails")

# ---------------- Fig S1: recall at low false-positive rates
q = pd.concat([tsv("suiteH/h_curves.tsv"), tsv("gtalign/gt_curves.tsv")]); q["fpr"] *= 100; fig, a = plt.subplots(figsize=(4.8, 3.1), layout="constrained")
for k, t, col, dy in (("via search (score+z)", "via-align search", BLUE, 0), ("search stage, pair score only", "its pair score only", SKY, 0), ("LoL-align mode 0 (bits)", "LoL-align", LOL, 0), ("Foldseek iterative 3 (bits)", "Foldseek iterative", GREEN, 3.2), ("Foldseek (bits)", "Foldseek", MUTE, 1.8), ("via aligner (Z)", "via-align aligner", PINK, -1.0), ("US-align (TM, longer)", "US-align", AMBER, -5.0), (GT, "GTalign", INK, -1.6), ("DaliLite (Z)", "DaliLite", ORANGE, -2.2)):
    x = q[q.tool == k]; assert len(x), k; a.plot(x.fpr, 100 * x.recall, color=col, lw=1.6); e = x.iloc[-1]; se = k.startswith("via search")
    if se: a.plot(e.fpr, 100 * e.recall, "o", ms=5, color=col)
    LY = {"LoL-align": 53.5, "Foldseek iterative": 48.9, "Foldseek": 45.4, "via-align aligner": 41.9, "GTalign": 38.4, "DaliLite": 34.9}  # spaced labels; GTalign and US-align overlap, so one label
    yl = 100 * e.recall + 2 if se else LY.get(t, 100 * e.recall + dy)
    if t == "GTalign": a.plot([1.03, 1.13], [yl - .9] * 2, color=AMBER, lw=1.8, clip_on=False, solid_capstyle="butt"); a.plot([1.03, 1.13], [yl + .9] * 2, color=col, lw=1.8, clip_on=False, solid_capstyle="butt")
    elif not se and t != "US-align": a.plot([1.03, 1.13], [yl] * 2, color=col, lw=1.8, clip_on=False, solid_capstyle="butt")
    if t != "US-align": a.text(e.fpr * (.93 if se else 1.17), yl, "GTalign, US-align" if t == "GTalign" else t, fontsize=7.5, va="center", ha="right" if se else "left")
    x = q[q.tool == k + " + one hop"]
    if len(x): a.plot(x.fpr, 100 * x.recall, color=col, lw=1.2, ls=(0, (4, 2)))
a.set_xscale("log"); a.set_xlim(.01, 1); a.set_xticks([.01, .03, .1, .3, 1]); a.set_xticklabels(["0.01", "0.03", "0.1", "0.3", "1"]); a.minorticks_off(); a.set_ylim(0, 75); a.set_xlabel("False-positive rate (%)"); a.set_ylabel("Hard pairs found (%)"); save(fig, "figS1_curves")

# ---------------- Suite D1 table at the 1% FPR cut-offs of Suite B (also used in the text)
sb = tsv("suiteB/suiteB_summary.tsv"); thr = dict(zip(sb[~sb.cov50].tool, sb[~sb.cov50].thr_1pct)); m = tsv("suiteD1/suiteD1_merged.tsv")
m["us"] = m[["us_tm1", "us_tm2"]].min(axis=1); m["uscp"] = m[["uscp_tm1", "uscp_tm2"]].min(axis=1); fs = tsv("suiteD1/main/foldseek.tsv"); fs["k1"] = fs.file1.map(os.path.basename); fs["k2"] = fs.file2.map(os.path.basename)
m = m.merge(fs[["k1", "k2", "bits"]].drop_duplicates(["k1", "k2"]), on=["k1", "k2"], how="left"); tu = thr["US-align TM (longer)"]
calls = {"via-align": m.via_z >= thr["via exhaustive z"], "DaliLite": m.dali_z >= thr["DaliLite Z"], "Foldseek": m.bits.fillna(0) >= thr["Foldseek bits"], "US-align": m.us >= tu, "US-align -mm 3": m.uscp >= tu}
grp = [("CP-natural", "Natural CP"), ("CP-engineered", "Engineered CP"), ("control", "Non-CP homologs")]; tab = pd.DataFrame({t: [x[m.grp == g].mean() for g, _ in grp] for t, x in calls.items()}, index=[g for _, g in grp]); tab.to_csv(f"{R}/suiteD1/suiteD1_calibrated.tsv", sep="\t")
nat = m.grp == "CP-natural"; b = pd.crosstab(calls["via-align"][nat], calls["DaliLite"][nat]); mc = mcnemar(b.reindex(index=[False, True], columns=[False, True], fill_value=0).values, exact=True)
json.dump({"thresholds": {k: float(v) for k, v in thr.items()}, "mcnemar_via_vs_dali_natural_p": float(mc.pvalue), "table": {str(k): {str(i): int(j) for i, j in v.items()} for k, v in b.to_dict().items()}}, open(f"{R}/suiteD1/suiteD1_calibrated.json", "w"), indent=1)

# ---------------- Fig 5: alignment accuracy and circular permutations
g = tsv("suiteG/g_f1_bidir.tsv"); al = g[g.scope == "all"].set_index("tool"); co = g[g.scope != "all"].set_index("tool"); gg = tsv("suiteG/g_gtalign.tsv"); gg = gg[(gg.set == "both") & (gg.tool == "GTalign")].set_index("scope")
al.loc["GTalign", ["f1", "coverage"]] = [gg.f1["all"], gg.reported["all"] / 350]; co.loc["GTalign", "f1"] = gg.f1["reported by all"]; fig, ax = plt.subplots(1, 3, figsize=(6.6, 2.75), gridspec_kw=dict(width_ratios=[1.15, 1, 1.15]), layout="constrained"); a = ax[0]
T5 = [("via-align", "via-align", BLUE), ("DaliLite", "DaliLite", ORANGE), ("GTalign", "GTalign", INK), ("US-align", "US-align", AMBER), ("Foldseek TM", "Foldseek\nTM mode", GREEN), ("Foldseek 3Di+AA", "Foldseek", GREEN)]
for i, (k, t, col) in enumerate(T5):
    y = len(T5) - 1 - i; p, q = al.f1[k], co.f1[k]; a.plot([p, q], [y, y], color=col, lw=1.3, zorder=1); a.plot(p, y, "o", ms=6, color=col, zorder=2); a.plot(q, y, "o", ms=6, mfc="white", mec=col, mew=1.3, zorder=3)
    a.text(max(p, q) + .02, y, f"{al.coverage[k]*350:.0f}", fontsize=7.5, va="center", color=MUTE)
rows_axis(a, len(T5), [t for _, t, _ in T5]); a.set_xlim(.45, .9); a.set_ylim(-1.35, 5.6); a.set_xlabel("Alignment accuracy (F1)"); a.text(.845, 5.52, "pairs\nanswered", fontsize=6.5, color=MUTE, ha="center", va="bottom", linespacing=.95)
a.plot(.475, -.95, "o", ms=5, color=INK); a.text(.49, -.95, "all 350", fontsize=7, va="center"); a.plot(.635, -.95, "o", ms=5, mfc="white", mec=INK, mew=1.1); a.text(.65, -.95, "303 all tools answer", fontsize=7, va="center"); title(a, "a", "Accuracy")
a = ax[1]; z4 = {"via-align": (m.via_z[nat] >= 4).mean(), "DaliLite": (m.dali_z[nat] >= 4).mean()}
for t, col, mk in (("via-align", BLUE, "o"), ("DaliLite", ORANGE, "^")): v = [100 * z4[t], 100 * tab.loc["Natural CP", t]]; a.plot([0, 1], v, color=col, marker=mk, ms=6, mec="white", mew=.6, lw=1.6); a.text(1.08, v[1], f"{t}\n{v[1]:.0f}", fontsize=7.5, va="center", linespacing=1); a.text(-.08, v[0], f"{v[0]:.0f}", fontsize=7.5, va="center", ha="right")
a.set_xticks([0, 1]); a.set_xticklabels(["same cut-off\n(Z ≥ 4)", "cut-offs at\n1% FPR"]); a.set_xlim(-.35, 1.75); a.set_ylim(50, 100); a.spines["bottom"].set_bounds(-.1, 1.1); a.set_ylabel("Natural CP pairs found (%)"); title(a, "b", "Permutations: found")
a = ax[2]; cov = [("via-align", "via_cov", BLUE), ("DaliLite", "dali_cov", ORANGE), ("US-align", "us_cov", AMBER), ("US-align\n-mm 3", "uscp_cov", PINK)]; rng = np.random.default_rng(1)
for i, (t, k, col) in enumerate(cov): v = 100 * m[k][nat].dropna().values; a.plot(i + rng.uniform(-.17, .17, len(v)), v, "o", ms=2.8, color=col, alpha=.5, mew=0); a.plot([i - .3, i + .3], [np.median(v)] * 2, color=INK, lw=1.6)
a.set_xticks(range(4)); a.set_xticklabels([t for t, _, _ in cov], fontsize=6.8); a.set_ylim(0, 103); a.set_ylabel("Shorter chain aligned (%)"); title(a, "c", "Permutations: covered"); save(fig, "fig5_align")
print(tab.round(3).to_string()); print("McNemar p", mc.pvalue, "| medians natural CP", {t: round(float(m[k][nat].median()), 3) for t, k, _ in cov}, "| n", {t: int(m[k][nat].notna().sum()) for t, k, _ in cov})