"""Figures r1 to r5 and rS of the paper, from results_v1/ only. Usage: python -I make_figures_revision.py PROJECT_DIR. Style: figstyle.py; tables: results_v1/ (as in make_figures.py). Writes figures/r*.pdf and .png; no table is changed."""
import sys
P = sys.argv[1]; sys.path.insert(0, P + "/scripts")
import numpy as np, pandas as pd
from figstyle import *
from matplotlib.lines import Line2D
R, F = f"{P}/results_v1", f"{P}/paper/figures"; tsv = lambda p: pd.read_csv(f"{R}/{p}", sep="\t"); X = lambda f: tsv(f"revision/{f}.tsv")
W = 6.8  # figure width in inches; all positions below are inches from the top left corner
def new(H): return plt.figure(figsize=(W, H))
def place(fig, x, y, w, h):
    H = fig.get_figheight(); a = fig.add_axes([x / W, 1 - (y + h) / H, w / W, h / H], facecolor="none"); a.box = (x, y, w, h); return a
def head(a, letter, text, left, gap=.13): x, y, w, h = a.box; panel(a, letter, text, x=(left - x) / w, y=1 + gap / h)
def spread(v, gap):
    """Move label positions apart until neighbours are at least gap apart."""
    o = np.argsort(v); y = np.array(v, float)[o]
    for _ in range(500):
        for i in range(len(y) - 1):
            if y[i + 1] - y[i] < gap: m = (y[i] + y[i + 1]) / 2; y[i], y[i + 1] = m - gap / 2, m + gap / 2
    r = np.empty(len(y)); r[o] = y; return r
WHITE = dict(mec="white", mew=.6)
def rows(a, n, labels=None, bold=0):
    a.set_ylim(-.5, n - .5); a.set_yticks(range(n)[::-1]); a.set_yticklabels(labels or [""] * n)
    if labels and bold is not None: a.get_yticklabels()[bold].set_fontweight("bold")
def dot(a, x, y, c, full=True, tag=None, ms=6, mk="o"): a.plot(x, y, mk, ms=ms, mfc=c if full else "white", mec=c, mew=1.3, zorder=3, gid=tag)
def band(fig, a, y0, y1):
    """Pale stripe behind one row, over the whole figure width."""
    H = fig.get_figheight(); p, q = (fig.transFigure.inverted().transform(a.transData.transform((0, y)))[1] for y in (y0, y1)); fig.add_artist(FancyBboxPatch((.003, p), .994, q - p, boxstyle="round,pad=0,rounding_size=.006", mutation_aspect=W / H, fc=T_BLUE, ec="none", zorder=-5))
def ends(a, E, gap, x0, x1, x2):
    """Direct labels at the end of lines: E holds (y, tool)."""
    for y, (y0, t) in zip(spread([e[0] for e in E], gap), E): a.plot([x0, x1], [y0, y], color=TOOL[t.replace(" with help", "").replace(" iterative", "")], lw=.9, clip_on=False); a.text(x2, y, t, fontsize=7.5, va="center", fontweight="bold" if t == "via-align search" else "normal")
FULLOPEN = lambda p, q: [Line2D([], [], marker="o", ls="", ms=5.8, mew=1.3, mec=INK, mfc=c, label=l) for c, l in ((INK, p), ("white", q))]
LEG = dict(borderpad=.1, handletextpad=.15, columnspacing=1.4)

# ---------------- r1: every tool at 0.5% FPR, both measures
mt = tsv("sensitivity/B2_mean_tm.tsv"); mt = mt[(mt.pairs == "all") & (mt.fpr == .005)].rename(columns=dict(search_lead="d", search_lo="lo", search_hi="hi")); se = tsv("sensitivity/B2_sensitivity.tsv"); se = se[(se.set == "all") & (se.resampled == "H-groups") & (se.fpr_target == .005)].rename(columns=dict(search_minus="d", search_minus_lo="lo", search_minus_hi="hi"))
em = X("embedding_main"); em = em[em.fpr == .005].rename(columns=dict(search_lead="d")); em[["recall", "d", "lo", "hi"]] /= 100
A = pd.concat([x[["measure", "tool", "recall", "d", "lo", "hi"]] for x in (se, mt, em)]).drop_duplicates(["measure", "tool"]).set_index(["measure", "tool"])
T = [("via-align search", "VIA search (score+Z)"), ("LoL-align", "LoL-align mode 1 (bits)"), ("Foldseek iterative", "Foldseek iterative 0 (bits)"), ("GTalign", "GTalign (mean TM)"), ("US-align", "US-align (mean TM)"), ("Foldseek TM mode", "Foldseek TM mode (mean TM)"), ("Foldseek", "Foldseek (bits)"), ("via-align aligner", "VIA aligner (Z)"), ("DaliLite", "DaliLite (Z)"), ("Reseek", "Reseek 3.01 (-log10 P)"), ("FoldExplorer", "FoldExplorer"), ("pLM-BLAST", "pLM-BLAST"), ("Progres", "Progres"), ("TM-Vec", "TM-Vec")]
col = lambda t: TOOL[t.replace(" iterative", "").replace(" TM mode", "")]
fig = new(4.75); a, b = place(fig, 1.2, .55, 2.75, 3.72), place(fig, 4.2, .55, 2.5, 3.72); n = len(T); Y = [n - i + (0 if i >= 10 else .8) for i in range(n)]
head(a, "a", "Recall at a 0.5% false-positive rate", .02, gap=.33); head(b, "b", "Lead of via-align search", 4.2, gap=.33)
for z in (a, b): z.set_ylim(.45, Y[0] + .5); z.set_yticks(Y); z.set_yticklabels([t for t, _ in T] if z is a else [""] * n); z.grid(axis="x")
a.get_yticklabels()[0].set_fontweight("bold"); ys = (Y[9] + Y[10]) / 2
for i, (t, k) in enumerate(T):
    y, c = Y[i], col(t); p, q = A.loc[("pooled", k)], A.loc[("group mean", k)]; a.plot([100 * p.recall, 100 * q.recall], [y, y], color=c, lw=1.6, alpha=.4, zorder=1)
    for r, m, s, ha in ((p, "pooled", -2, "right"), (q, "mean", 2, "left")): dot(a, 100 * r.recall, y, c, m == "pooled", f"a|{t}|{m}"); a.text(100 * r.recall + s, y - .03, f"{100 * r.recall + 1e-6:.1f}", ha=ha, va="center", fontsize=7.5, fontweight="normal" if i else "bold", bbox=dict(fc="white" if i else T_BLUE, ec="none", pad=.6))
    for r, m, dy in ((p, "pooled", .19), (q, "mean", -.19)):
        if i: b.plot([100 * r.lo, 100 * r.hi], [y + dy] * 2, color=c, lw=1.3, zorder=2, gid=f"b|{t}|{m}|ci"); dot(b, 100 * r.d, y + dy, c, m == "pooled", f"b|{t}|{m}", 5)
a.set_xlim(14, 80); a.set_xlabel("Hard pairs found (%)"); b.set_xlim(-2, 55); b.axvline(0, color=MUTE, lw=.8); b.set_xticks(range(0, 51, 10)); b.set_xlabel("Lead (points, 95% CI)"); b.text(1.2, Y[0] - .03, "reference", fontsize=7.5, color=MUTE, va="center")
for z, x in ((a, -1.18 / 2.75), (b, 0)): z.plot([x, 1], [ys, ys], transform=z.get_yaxis_transform(), color=FAINT, lw=.8, ls=(0, (3, 2.5)), clip_on=False)
a.annotate("Learned embeddings", (-1.18 / 2.75, ys - .08), xycoords=("axes fraction", "data"), fontsize=7, color=MUTE, va="top"); band(fig, a, Y[0] - .45, Y[0] + .45)
a.legend(handles=FULLOPEN("pooled over pairs", "averaged over H-groups"), loc="lower left", bbox_to_anchor=(-.02, .995), ncol=2, **LEG); save(fig, F, "r1_main")

# ---------------- r2: recall against the error rate
cv = X("B2_curves"); S = {"via-align search": "-", "LoL-align": "-", "Foldseek iterative": (0, (6, 1.2, 1.2, 1.2)), "US-align": "-", "Foldseek": "-", "via-align aligner": "-", "DaliLite": "-", "Foldseek with help": (0, (3, 1.6))}
KEY = {**dict(T), "Foldseek with help": "Foldseek iterative 3 (bits) + one hop"}; MK = {**MARK, "DaliLite": "^", "Foldseek iterative": "s", "Foldseek with help": "s"}
fig = new(3.35)
for a, c, t0, l in ((place(fig, .5, .45, 1.9, 2.42), "pooled", "Pooled over pairs", "a"), (place(fig, 3.9, .45, 1.72, 2.42), "group_mean", "Averaged over H-groups", "b")):
    head(a, l, t0, .02 if l == "a" else 3.55, gap=.24); a.axvspan(.01, .03, color=T_GREY, lw=0, zorder=0); a.axvline(.5, color=INK, lw=.9, ls=(0, (1, 1.6)), zorder=1); E = []
    for t, ls in S.items():
        x = cv[cv.tool == KEY[t]]; assert len(x), t; f = 100 * x.fpr.values; me = [int(abs(np.log(f / v)).argmin()) for v in (.1, .5)]; op = t.startswith("Foldseek ")
        a.plot(f, 100 * x[c], color=col(t.replace(" with help", "")), lw=2.2 if t == "via-align search" else 1.3, ls=ls, marker=MK[t], markevery=me, ms=4.6, mfc="white" if op else None, mec=TOOL["Foldseek"] if op else "white", mew=.9 if op else .5, zorder={"via-align search": 4, "LoL-align": 3.5}.get(t, 3), gid=f"{l}|{t}|curve"); E.append((100 * x[c].iloc[-1], t))
    ends(a, E, 4.6, 1.04, 1.32, 1.42); a.set_xscale("log"); a.set_xlim(.01, 1); a.set_xticks([.01, .03, .1, .3, 1]); a.set_xticklabels(["0.01", "0.03", "0.1", "0.3", "1"]); a.minorticks_off(); a.set_ylim(0, 80); a.grid(axis="y"); a.set_xlabel("False-positive rate (%)")
    a.set_ylabel("Hard pairs found (%)" if l == "a" else ""); a.text(.5, 81, "main rate", fontsize=7, color=MUTE, ha="center", va="bottom")
    if l == "a": a.text(.0111, 78, "too few\nfalse\npairs\nto rank", fontsize=7, color=MUTE, va="top", linespacing=1.1, bbox=dict(fc=T_GREY, ec="none", pad=.5))
save(fig, F, "r2_curves")

# ---------------- r3: where the lead is found
f2 = X("B2_two_member_fair").set_index("tool"); pq = X("B2_precutoff_size"); nv = tsv("suiteH/h_novelty.tsv"); nv = nv[nv.stratum.str.startswith("closest")]; fig = new(5.0)
B3 = [("via-align search", "search"), ("Foldseek TM mode", "Foldseek TM mode (mean TM, weaker direction)"), ("LoL-align", "LoL-align mode 1 (bits)"), ("Foldseek", "Foldseek (bits)"), ("US-align", "US-align (mean TM)"), ("Foldseek iterative", "Foldseek iterative 0, same databases"), ("via-align aligner", "VIA aligner (Z)"), ("DaliLite", "DaliLite (Z)")]; B3 = [B3[0], *sorted(B3[1:], key=lambda z: -f2.recall[z[1]])]
a = place(fig, 1.2, .33, 1.75, 1.95); head(a, "a", "No other relatives in the database", .02); rows(a, len(B3), [t for t, _ in B3])
for i, (t, k) in enumerate(B3): v = 100 * f2.recall[k]; a.barh(len(B3) - 1 - i, v, .62, color=col(t), gid=f"a|{t}"); a.text(v + 1.5, len(B3) - 1.04 - i, f"{v:.0f}", va="center", fontsize=7.5, fontweight="normal" if i else "bold")
a.set_xlim(0, 80); a.set_xticks([0, 25, 50, 75]); a.set_xlabel("Hard pairs found (%)")
b = place(fig, 3.85, .33, 2.85, 1.95); head(b, "b", "Lead by how well known the group was", 3.4); qn = pq.drop_duplicates("quarter").pre_domains.str.replace("-", "–").tolist()
for j, t in enumerate(("LoL-align", "US-align", "Foldseek", "via-align aligner")): r = pq[pq.tool == KEY[t]]; x = np.arange(4) + (j - 1.5) * .17; b.vlines(x, 100 * r.lo, 100 * r.hi, color=TOOL[t], lw=1.3, gid=f"b|{t}|ci"); b.plot(x, 100 * r.search_minus, MARK[t], color=TOOL[t], ms=5.4, label=t, gid=f"b|{t}|lead", **WHITE)
b.axhline(0, color=MUTE, lw=.8); b.set_xticks(range(4)); b.set_xticklabels([*qn[:3], "≥" + qn[3].split("–")[0]]); b.tick_params(axis="x", length=0); b.spines["bottom"].set_visible(False); b.set_xlabel("Known members before the snapshot (quarters)"); b.set_ylabel("Lead of search (points)", labelpad=2); b.set_xlim(-.5, 3.5); b.set_ylim(-17, 57); b.set_yticks(range(-10, 41, 10)); b.grid(axis="y"); b.legend(loc="upper left", bbox_to_anchor=(0, 1.02), ncol=2, columnspacing=1.6, labelspacing=.3, title="Lead over", title_fontsize=7.5, alignment="left", borderpad=.2, handletextpad=.2)
c = place(fig, .5, 3.07, 5.05, 1.4); head(c, "c", "Recall by similarity to older structures", .02); x = np.arange(len(nv)); E = []
for t, k in (("DaliLite", "DaliLite (Z)"), ("via-align aligner", "via aligner (Z)"), ("Foldseek", "Foldseek (bits)"), ("LoL-align", "LoL-align mode 1 (bits)"), ("via-align search", "via search (score+z)")): v = 100 * nv[k].values; c.plot(x, v, color=TOOL[t], lw=2.2 if "search" in t else 1.3, marker=MK[t], ms=5.4, gid=f"c|{t}|recall", **WHITE); E.append((v[-1], t))
ends(c, E, 8.4, 4.07, 4.17, 4.21); c.set_xticks(x); c.set_xticklabels([f"{s}\n{int(m):,} pairs" for s, m in zip(["<0.5", "0.5–0.6", "0.6–0.7", "0.7–0.8", "≥0.8"], nv.pairs)], linespacing=1.3); c.tick_params(axis="x", length=0); c.set_xlim(-.3, 4.1); c.set_ylim(0, 78); c.set_yticks([0, 25, 50, 75]); c.grid(axis="y"); c.set_ylabel("Hard pairs found (%)"); c.set_xlabel("TM-score to the closest SCOPe40 domain"); save(fig, F, "r3_source")

# ---------------- r4: the same queries in different run contexts
q = tsv("suiteH/h_context_matched.tsv").set_index("run"); G = [("All in one call (reference)", ["all"]), ("Batches of 200", [f"b200_r{i}" for i in range(1, 6)]), ("Batches of 20", [f"b20_r{i}" for i in range(1, 4)]), ("One query per call", ["single"]), ("Database 10× larger", ["big_b200"]), ("Block size 200", ["block200"]), ("Block size 50", ["block50"])]
fig = new(2.7); ax = [place(fig, 1.65, .55, 2.35, 1.65), place(fig, 4.3, .55, 2.35, 1.65)]; c = BLUE; n = len(G)
for a, k, xl, l, t0, lx in ((ax[0], "recall", "Hard pairs found (%)", "a", "Recall", .02), (ax[1], "hits_shared_with_all", "Hits shared with the reference (%)", "b", "Hits in common", 4.3)):
    head(a, l, t0, lx, gap=.33); rows(a, n, [g for g, _ in G] if l == "a" else None, None); a.grid(axis="x"); a.set_xlabel(xl)
    for i, (g, r) in enumerate(G): v = (100 * q.loc[r, k]).mean(); y = n - 1 - i; dot(a, v, y, c, i > 0, f"{l}|{g}"); a.text(v + (1.3 if l == "a" else 1.75), y - .03, f"{v:.0f}", va="center", fontsize=7.5, bbox=dict(fc="white", ec="none", pad=.6))
a = ax[0]; a.set_xlim(27, 65); a.set_xticks([30, 40, 50, 60]); ax[1].set_xlim(56, 107); ax[1].set_xticks([60, 70, 80, 90, 100])
for k, t, ls, ha, dx in (("Foldseek (bits)", "Foldseek", "-", "right", 1), ("Foldseek iterative 0 (bits)", "Foldseek iterative", (0, (3, 1.6)), "left", -1)): v = 100 * q.recall[k]; a.axvline(v, color=GREEN, lw=1.3, ls=ls, zorder=1, gid=f"a|{t}"); a.annotate(t, (v + dx, 1.02), xycoords=("data", "axes fraction"), fontsize=7.5, color="#007A59", ha=ha, va="bottom")
save(fig, F, "r4_context")

# ---------------- r5: alignment accuracy and low-confidence tails
g = tsv("suiteG/g_f1_bidir.tsv"); al = g[g.scope == "all"].set_index("tool"); co = g[g.scope != "all"].set_index("tool"); gg = tsv("suiteG/g_gtalign.tsv"); gg = gg[(gg.set == "both") & (gg.tool == "GTalign")].set_index("scope"); al.loc["GTalign", ["f1", "coverage"]] = [gg.f1["all"], gg.reported["all"] / 350]; co.loc["GTalign", "f1"] = gg.f1["reported by all"]
fig = new(2.95); a = place(fig, 1.2, .55, 1.75, 1.9); T5 = [("via-align", "via-align aligner", SKY), ("DaliLite", "DaliLite", ORANGE), ("GTalign", "GTalign", INK), ("US-align", "US-align", AMBER), ("Foldseek TM", "Foldseek TM mode", GREEN), ("Foldseek 3Di+AA", "Foldseek", GREEN)]; head(a, "a", "Alignment accuracy", .02, gap=.33); rows(a, 6, [t for _, t, _ in T5], None); a.grid(axis="x")
for i, (k, t, c) in enumerate(T5): p, r = al.f1[k], co.f1[k]; y = 5 - i; a.plot([p, r], [y, y], color=c, lw=1.6, alpha=.4, zorder=1); dot(a, p, y, c, True, f"a|{t}|all"); dot(a, r, y, c, False, f"a|{t}|common"); a.annotate(f"{al.coverage[k] * 350:.0f}", (1.13, y - .03), xycoords=("axes fraction", "data"), fontsize=7.5, ha="center", va="center", gid=f"a|{t}|n")
a.annotate("Pairs\nreported", (1.13, 1.015), xycoords="axes fraction", fontsize=7, color=MUTE, ha="center", va="bottom", linespacing=1.1); a.set_xlim(.46, .82); a.set_xticks([.5, .6, .7, .8]); a.set_xlabel("Agreement with manual alignments (F1)"); a.legend(handles=FULLOPEN("all 350 pairs", "303 pairs all report"), loc="lower right", bbox_to_anchor=(1.0, .995), ncol=2, **{**LEG, "columnspacing": .9})
b = place(fig, 4.2, .55, 1.6, 1.9); head(b, "b", "Low-confidence tails, distant pairs", 3.72, gap=.33); c3 = tsv("suiteC3/c3_tails.tsv"); c3 = c3[(c3.fpr == .01) & (c3["tail"] <= 200)]; E = []
for k, t in (("DaliLite (Z)", "DaliLite"), ("US-align (TM, target)", "US-align"), ("Foldseek (bits)", "Foldseek"), ("via aligner (Z)", "via-align aligner")):
    r = c3[c3.tool == k].sort_values("tail"); y = 100 * r.change.values
    if t == "DaliLite": b.fill_between(r["tail"], 100 * r.lo, 100 * r.hi, color=ORANGE, alpha=.14, lw=0, gid="b|DaliLite|ci")
    b.plot(r["tail"], y, color=TOOL[t], marker=MK[t], ms=5.4, lw=1.3, clip_on=False, gid=f"b|{t}|change", zorder=3, **WHITE); E.append((y[-1] + {"via-align aligner": .01}.get(t, 0), t))
ends(b, E, 1.75, 206, 216, 220); b.axhline(0, color=MUTE, lw=.8, zorder=1); b.set_xlim(-10, 200); b.set_xticks([0, 50, 100, 150, 200]); b.set_ylim(-21.5, 3); b.set_yticks(range(-20, 1, 5)); b.grid(axis="y"); b.set_xlabel("Tail kept (residues)"); b.set_ylabel("Change in pairs found (points)", labelpad=2); save(fig, F, "r5_align")

# ---------------- rS: close-relative tails and circular permutations
m = tsv("suiteD1/suiteD1_merged.tsv"); nat = m.grp == "CP-natural"; dl = tsv("suiteC/suiteC_delta.tsv"); me = tsv("suiteC/suiteC_mechanism.tsv").sort_values("tail"); du = tsv("suiteD1/d1_directions.tsv"); du = du[du.group == "CP-natural"].set_index(["cutoff", "dali_order"]); two = (("z_default", "via-align aligner"), ("z_dali", "DaliLite"))
fig = new(4.75); a = place(fig, .5, .33, 1.9, 1.95); head(a, "a", "Tails: score of close pairs", .02)
v = (me.z_pred - me.z0).values; a.plot(me["tail"], v, color=MUTE, lw=1.3, ls=(0, (3, 1.6)), gid="a|expected"); a.text(420, v[-1], "expected if the\ntail counted", fontsize=7.5, color=MUTE, va="center", linespacing=1.1)
for k, t in two: r = dl[dl.metric == k].sort_values("tail"); a.fill_between(r["tail"], r.ci_lo, r.ci_hi, color=TOOL[t], alpha=.14 if t == "DaliLite" else .25, lw=0, gid=f"a|{t}|ci"); a.plot(r["tail"], r.median_delta, color=TOOL[t], marker=MK[t], ms=5.4, lw=1.3, clip_on=False, zorder=3, gid=f"a|{t}|delta", **WHITE); a.text(420, r.median_delta.iloc[-1], t, fontsize=7.5, va="center")
a.axhline(0, color=MUTE, lw=.8, zorder=1); a.set_xlim(-18, 400); a.set_xticks(range(0, 401, 100)); a.set_ylim(-6.5, .5); a.set_yticks(range(-6, 1)); a.grid(axis="y"); a.set_xlabel("Tail kept (residues)"); a.set_ylabel("Median change in Z")
b = place(fig, 4.35, .33, 1.4, 1.95); head(b, "b", "Circular permutations found", 3.85); k = ("1% FPR on Suite B", "better of the two")
for t, v in (("via-align aligner", [(m.via_z[nat] >= 4).mean(), du.via_share[k]]), ("DaliLite", [(m.dali_z[nat] >= 4).mean(), du.dali_share[k]])): v = [100 * z for z in v]; b.plot([0, 1], v, color=TOOL[t], marker=MK[t], ms=6, lw=1.6, zorder=3, gid=f"b|{t}", **WHITE); b.text(1.09, v[1], f"{v[1]:.0f}  {t}", fontsize=7.5, va="center"); b.text(-.09, v[0], f"{v[0]:.0f}", fontsize=7.5, va="center", ha="right")
b.set_xticks([0, 1]); b.set_xticklabels(["both cut at\nZ ≥ 4", "each cut at\n1% FPR"]); b.tick_params(axis="x", length=0); b.set_xlim(-.3, 1.05); b.set_ylim(0, 100); b.set_yticks(range(0, 101, 25)); b.grid(axis="y"); b.set_ylabel("Natural pairs found (%)", labelpad=2)
c = place(fig, 1.2, 3.17, 5.0, 1.1); head(c, "c", "Circular permutations: share of the shorter chain aligned", .02); cov = [("via-align aligner", "via_cov", SKY), ("DaliLite", "dali_cov", ORANGE), ("US-align", "us_cov", AMBER), ("US-align -mm 3", "uscp_cov", AMBER)]; rng = np.random.default_rng(1); rows(c, 4, [t for t, *_ in cov], None)
for i, (t, k, h) in enumerate(cov): v = 100 * m[k][nat].dropna().values; y = 3 - i; c.plot(v, y + rng.uniform(-.2, .2, len(v)), "o", ms=3.4, color=h, alpha=.55, mew=0, gid=f"c|{t}|values"); c.plot([np.median(v)] * 2, [y - .36, y + .36], color=INK, lw=2, solid_capstyle="butt", gid=f"c|{t}|median"); c.annotate(f"{np.median(v):.0f}", (1.05, y - .03), xycoords=("axes fraction", "data"), fontsize=7.5, ha="center", va="center")
c.annotate("Median", (1.05, 1.015), xycoords="axes fraction", fontsize=7, color=MUTE, ha="center", va="bottom"); c.set_xlim(30, 101); c.set_xticks(range(30, 101, 10)); c.grid(axis="x"); c.set_xlabel("Shorter chain aligned (%)"); save(fig, F, "rS_perm_tail"); print("figures written")
