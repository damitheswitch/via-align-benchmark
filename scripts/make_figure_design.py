"""Schematic of the study design (set sizes only). One dot is one domain. Usage: python -I make_figure_design.py PROJECT_DIR. Writes figures/n0_design.pdf and .png."""
import sys
P = sys.argv[1]; sys.path.insert(0, P + "/scripts")
import numpy as np
from figstyle import *
from matplotlib.patches import FancyArrowPatch
N_LATER, N_GROUPS, N_QUERY, N_TARGET = 1708, 458, 800, 2070
W, H = 6.8, 3.2; fig = plt.figure(figsize=(W, H)); a = fig.add_axes([0, 0, 1, 1]); a.set_xlim(0, W); a.set_ylim(H, 0); a.axis("off")  # units are inches, y runs down
def t(x, y, s, size=7.5, color=INK, ha="left", va="baseline", **k): return a.text(x, y, s, fontsize=size, color=color, ha=ha, va=va, **k)
def title(x, letter, s): t(x, .2, letter, 9.5, fontweight="bold"); t(x + 13 / 72, .2, s, 8.5, fontweight="bold")
def pill(x, y, s): card(a, x - .22, y - .085, .44, .17, fc=BLUE, ec=BLUE, r=.085, zorder=5); t(x, y + .004, s, 7, PAPER, "center", "center", fontweight="bold", zorder=6)
def arrow(p, q, **k): a.add_patch(FancyArrowPatch(p, q, arrowstyle="-|>", mutation_scale=8, color=BLUE, lw=1.3, shrinkA=0, shrinkB=0, zorder=4, **k))
D, ROWS = .027, 35  # distance between dots, dots per column
def dots(x0, y0, first, last, color, tag): i = np.arange(first, last); a.plot(x0 + (i // ROWS + .5) * D, y0 + (i % ROWS + .5) * D, "o", ms=1.45, mew=0, color=color, gid=tag)

# ---- a: the two sets around the snapshot, and what each test compares
title(0.02, "a", "Two tests around one snapshot")
XT, XL, Y0 = .06, 2.33, 1.2; wt, wl = np.ceil(N_TARGET / ROWS) * D, np.ceil(N_LATER / ROWS) * D; h = ROWS * D; xs = (XT + wt + XL) / 2
a.add_patch(FancyArrowPatch((XT, .62), (4.1, .62), arrowstyle="-|>", mutation_scale=8, color=FAINT, lw=1.1, shrinkA=0, shrinkB=0))
a.plot([xs, xs], [.62, Y0 + h], color=FAINT, lw=.8, ls=(0, (3, 2.5)), zorder=1); a.plot(xs, .62, "o", ms=6, color=PAPER, mec=INK, mew=1.4, zorder=5); t(xs, .5, "Development snapshot, 2024-04-12", ha="center", fontweight="bold")
t(XT, .8, "Released by the snapshot", 7, MUTE); t(XL, .8, "Released after the snapshot", 7, MUTE)
t(XT, 1.0, f"{N_TARGET:,} earlier targets", 8, fontweight="bold"); t(XT, 1.13, "up to 5 per H-group", 7, MUTE); t(XL, 1.0, f"{N_LATER:,} later domains", 8, fontweight="bold"); t(XL, 1.13, f"in {N_GROUPS} H-groups", 7, MUTE)
dots(XT, Y0, 0, N_TARGET, FAINT, "targets"); dots(XL, Y0, 0, N_QUERY, BLUE, "queries"); dots(XL, Y0, N_QUERY, N_LATER, "#A9CDE9", "other later")
ym = Y0 + h / 2; arrow((XL - .04, ym), (XT + wt + .04, ym)); pill(xs, ym - .17, "Test 2")
xr = XL + wl + .04; a.add_patch(FancyArrowPatch((xr, ym - .3), (xr, ym + .3), connectionstyle="arc3,rad=-.75", arrowstyle="-|>", mutation_scale=8, color=BLUE, lw=1.3, shrinkA=0, shrinkB=0, zorder=4)); pill(xr + .25, ym, "Test 1")
wq = N_QUERY / ROWS * D; yb = Y0 + h + .06; a.plot([XL, XL, XL + wq, XL + wq], [yb, yb + .04, yb + .04, yb], color=BLUE, lw=1)
t(XL, yb + .17, f"{N_QUERY} of them are the queries of Test 2,", 7, BLUE); t(XL, yb + .29, "up to 3 per H-group", 7, BLUE); t(XT, yb + .17, "One dot is one domain", 7, MUTE)
for x, w, k, s in ((.02, 1.98, "Test 1", "unordered domain pairs"), (2.12, 1.98, "Test 2", f"{N_QUERY} queries against {N_TARGET:,} targets")):
    card(a, x, 2.72, w, .4, r=.05); t(x + .08, 2.875, k, 7.5, BLUE, fontweight="bold"); t(x + .08, 3.03, s, 7)

# ---- b: label of a pair by the lowest shared ECOD level
X0 = 4.4; title(X0, "b", "How a pair is labelled"); C1, C2, cw, ch, y1, step = 5.4, 6.12, .66, .5, .74, .61
t(X0, .62, "Two domains in", 7, MUTE); t(C1 + cw / 2, .62, "Test 1", ha="center", fontweight="bold"); t(C2 + cw / 2, .62, "Test 2", ha="center", fontweight="bold")
KIND = {"hard pair": (T_BLUE, BLUE, "bold"), "related": (T_BLUE, BLUE, "bold"), "negative": (T_ORANGE, "#A84700", "bold")}
for i, (l1, l2, p, q) in enumerate((("the same", "family code", "not in\nmain result", "related"), ("the same H-group,", "other family code", "hard pair", "related"), ("the same X-group,", "other H-groups", "left out", "left out"), ("different", "X-groups", "negative", "negative"))):
    y = y1 + i * step; t(X0, y + ch / 2 - .03, l1, 7.5); t(X0, y + ch / 2 + .1, l2, 7.5)
    for v, x in ((p, C1), (q, C2)): fc, tc, fw = KIND.get(v, (T_GREY, MUTE, "normal")); card(a, x, y, cw, ch, fc=fc, ec="none", r=.05); t(x + cw / 2, y + ch / 2, v, 7.5 if fw == "bold" else 7, tc, "center", "center", fontweight=fw, linespacing=1.15)
save(fig, f"{P}/paper/figures", "n0_design")
