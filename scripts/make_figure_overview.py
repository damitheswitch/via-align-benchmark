"""Graphical overview of the paper. Usage: python -I scripts/make_figure_overview.py PROJECT_DIR [OUTPUT_DIR]. Writes g0_overview (page, 6.9 x 4.4 in) and g0_overview_wide (16:9) as .pdf and .png.
Every result is read from the tables and must round (half up) to the value in the text; the run stops if one does not, or if two texts overlap or leave their box."""
import sys, re
from decimal import Decimal, ROUND_HALF_UP
P = sys.argv[1]; OUT = sys.argv[2] if len(sys.argv) > 2 else f"{P}/paper/figures"; sys.path.insert(0, f"{P}/scripts")
from figstyle import *
import numpy as np, pandas as pd
from matplotlib.patches import Polygon, Circle, FancyArrowPatch
from matplotlib.path import Path
from matplotlib.patches import PathPatch

# ---------------- numbers
tab = lambda f: pd.read_csv(f"{P}/{f}", sep="\t", dtype=str); NV, RC = "results/confirmation/new_vs_known_r1/", "results/confirmation/review_checks_r1/tables/"
def r1(v, k=1): return str((Decimal(v) * k).quantize(Decimal("0.1"), ROUND_HALF_UP))
def expect(name, got, want): assert got == want, f"{name}: tables give {got}, text says {want}"
s = tab("results_v1/sensitivity/B2_sensitivity.tsv"); s = s[(s.set == "all") & (s.resampled == "H-groups") & (s.fpr_target.astype(float) == .005) & (s.measure == "pooled")].set_index("tool").recall
A = [("via-align search", r1(s["VIA search (score+Z)"], 100)), ("LoL-align", r1(s["LoL-align mode 1 (bits)"], 100)), ("Foldseek", r1(s["Foldseek (bits)"], 100))]
expect("Test 1", [v for _, v in A], ["64.5", "45.0", "38.1"])
m = tab("results_v1/sensitivity/B2_mean_tm.tsv"); m = m[(m.pairs == "all") & (m.fpr.astype(float) == .005) & (m.measure == "pooled")].set_index("tool").recall.astype(float); o = pd.concat([s.astype(float), m]); o = o[~o.index.str.lower().str.startswith("via")]
em = tab("results_v1/revision/embedding_main.tsv"); em = em[(em.measure == "pooled") & (em.fpr.astype(float) == .005) & ~em.tool.str.startswith("via-align")].recall.astype(float); assert len(em) and em.max() < 45, em
best = float(s["LoL-align mode 1 (bits)"]); assert o.max() == best or o.idxmax().startswith("LoL"), ("LoL-align is not the best other tool", o.idxmax(), o.max())
al = float(s["VIA aligner (Z)"]); assert al < float(s["Foldseek (bits)"]) and al < best
L = tab(NV + "tables_embed/leads.tsv"); L = L[(L.test == "main") & (L.known == "1-36")]; n = L[L.similarity == "all"].set_index("tool")
B = [(t, r1(n.recall[k], 100)) for t, k in (("via-align search", "search"), ("LoL-align", "LoL-align"), ("US-align", "US-align"), ("Foldseek", "Foldseek"), ("via-align aligner", "via aligner"))]
expect("Test 2", [v for _, v in B], ["79.5", "71.4", "70.1", "66.5", "65.9"])
h = tab(RC + "lists.tsv"); h = h[h.measure == "confirmed"].set_index(["list", "tool"]).value; hit = lambda k, t: r1(h[f"{k} hits in all", t])
C = [("via-align search", hit(2764, "search")), ("Foldseek", hit(2764, "Foldseek")), ("LoL-align", hit(2764, "LoL-align"))]; expect("2,764 hits", [v for _, v in C], ["75.5", "59.7", "56.5"])
C8 = [hit(800, "search"), hit(800, "Foldseek")]; expect("800 hits", C8, ["95.1", "94.5"])
d = tab(RC + "one_target_20_draws.tsv").set_index(["known", "similarity", "tool"]).mean_lead; LEAD = [r1(n.lead["LoL-align"], 100), r1(d["1-36", "all", "LoL-align"])]; expect("one relative", LEAD, ["8.1", "5.8"])
hi = L[L.similarity == "TM >= 0.55"].set_index("tool").lead.astype(float); assert hi["LoL-align"] <= 0 and hi["US-align"] <= 0, hi
z = tab("results_v1/sensitivity/B2_set_sizes.tsv").set_index("set").domains; N1 = int(z["all"]); NQ, NT = map(int, re.search(r"queries (\d+) targets (\d+)", open(f"{P}/{NV}tables/printout.txt", encoding="utf8").read()).groups()); expect("set sizes", [N1, NQ, NT], [1708, 800, 2070])

# ---------------- drawing kit; all positions in inches from the top left
OTHER, TRACK, WARM = "#A9B4C2", "#EBEEF3", "#FDF4EE"
class Board:
    def __init__(b, W, H, f): b.W, b.H, b.f = W, H, f; b.fig = plt.figure(figsize=(W, H)); b.ax = b.fig.add_axes([0, 0, 1, 1]); b.ax.set_xlim(0, W); b.ax.set_ylim(H, 0); b.ax.axis("off"); b.T = []
    def text(b, x, y, t, size=7, box=None, color=INK, **k): 
        if "\n" in t: return [b.text(x, y + i * size * b.f * 1.22 / 72, u, size, box, color, **k) for i, u in enumerate(t.split("\n"))]
        k = dict(va="baseline") | k; q = b.ax.text(x, y, t, fontsize=size * b.f, color=color, **k); b.T.append((q, box)); return q
    def card(b, x, y, w, h, fc=PAPER, ec=LINE): card(b.ax, x, y, w, h, fc=fc, ec=ec, r=.07, lw=.8); return (x, y, w, h)
    def bars(b, x, y, w, rows, pitch, box):
        f = b.f; x0, x1 = x + .86 * f, x + w - .3 * f
        for i, (t, v) in enumerate(rows):
            yc = y + i * pitch; top = i == 0; g = .05 * f; k = dict(va="center_baseline", color=INK if top else MUTE, fontweight="bold" if top else "normal", box=box); b.text(x, yc, t, **k); b.text(x + w, yc, v, ha="right", **k | dict(color=BLUE if top else INK))
            b.ax.barh(yc, x1 - x0, 2 * g, left=x0, color=TRACK, lw=0); b.ax.barh(yc, (x1 - x0) * float(v) / 100, 2 * g, left=x0, color=BLUE if top else OTHER, lw=0)
    def check(b, name):
        r = b.fig.canvas.get_renderer(); e = [(q.get_text(), q.get_window_extent(r), bx) for q, bx in b.T]; D = b.fig.dpi; bad = []
        for i, (t, q, bx) in enumerate(e):
            X0, Y0, X1, Y1 = q.x0 / D, b.H - q.y1 / D, q.x1 / D, b.H - q.y0 / D; x, y, w, h = bx or (0, 0, b.W, b.H); p = .06 if bx else 0
            if X0 < x + p - 1e-3 or Y0 < y + p - 1e-3 or X1 > x + w - p + 1e-3 or Y1 > y + h - p + 1e-3: bad.append(("outside", t, [round(v, 2) for v in (X0 - x, Y0 - y, x + w - X1, y + h - Y1)]))
            bad += [("overlap", t, u) for u, q2, _ in e[i + 1:] if q.overlaps(q2)]
        small = min(q.get_fontsize() for q, _ in b.T); print(f"{name}: {len(e)} texts, smallest {small:.1f} pt, {len(bad)} problems"); msg = "\n".join(map(str, bad))
        if any(v.name == "Arial" for v in fm.fontManager.ttflist): assert not bad and small >= 7 - 1e-9, msg
        elif bad: print("NOTE: Arial is not installed, so the text is wider than in the published figure:\n" + msg)

def glyph(b, x, y, s, col, dark, tilt=(0, 0, 0, 0), size=(1, 1, 1, 1)):
    """Protein domain, strand-helix-strand-helix, in a box of side s."""
    ax = b.ax; U = lambda p: [(x + s * u, y + s * v) for u, v in p]; ends = []
    for i, (cx, up, kind) in enumerate(((.12, 1, "s"), (.38, 0, "h"), (.64, 1, "s"), (.88, 0, "h"))):
        L0 = .56 * size[i]; a = np.radians(tilt[i]); ux = np.array([np.sin(a), np.cos(a)]) * (-1 if up else 1); px = np.array([-ux[1], ux[0]]); c = np.array([cx, .5]); p0, p1 = c - ux * L0 / 2, c + ux * L0 / 2; ends.append((p0, p1, ux, kind))
    for (_, q, u, _), (p, _, v, _) in zip(ends, ends[1:]): ax.add_patch(PathPatch(Path(U([q, q + u * .2, p - v * .2, p]), [1, 4, 4, 4]), fc="none", ec=dark, lw=1.3, capstyle="round", zorder=2))
    for q, u in ((ends[0][0], -ends[0][2]), (ends[-1][1], ends[-1][2])): ax.add_patch(PathPatch(Path(U([q, q + u * .12]), [1, 2]), fc="none", ec=dark, lw=1.3, capstyle="round", zorder=2))
    for p0, p1, u, kind in ends:
        px = np.array([-u[1], u[0]]); l = np.linalg.norm(p1 - p0)
        if kind == "s": w, hd = .055, .2; g = [p0 - px * w, p0 + px * w, p1 - u * hd + px * w, p1 - u * hd + px * .115, p1, p1 - u * hd - px * .115, p1 - u * hd - px * w]; ax.add_patch(Polygon(U(g), fc=col, ec=PAPER, lw=.6, zorder=3))
        else:
            k = 4; st = l / (k + .35); w = .085; th = .5 * st
            for j in range(k):
                c0 = p0 + u * st * j; q = [c0 - px * w, c0 - px * w + u * th, c0 + px * w + u * (th + st * .85), c0 + px * w + u * st * .85]; ax.add_patch(Polygon(U(q), fc=col, ec=PAPER, lw=.5, zorder=4))
                if j < k - 1: c1 = c0 + u * st; q = [c0 + px * w + u * st * .85, c0 + px * w + u * (th + st * .85), c1 - px * w + u * th, c1 - px * w]; ax.add_patch(Polygon(U(q), fc=dark, ec=PAPER, lw=.4, zorder=3))
def dots(b, x, y, n, p, col, rows=9, cut=10**9, shift=0):
    for i in range(n): b.ax.add_patch(Circle((x + p * (i // rows + .5) + shift * (i >= cut), y + p * (i % rows + .5)), p * .36, fc=col(i), lw=0))
def arrow(b, p, q, c=INK, lw=1.2, **k): b.ax.add_patch(FancyArrowPatch(p, q, arrowstyle="-|>,head_length=3.6,head_width=2", color=c, lw=lw, shrinkA=0, shrinkB=0, joinstyle="miter", **k))

def board(name, W, H, M, f, y, h, gap, head):
    """y: tops of header, design, results, strip; h: heights of the last three."""
    b = Board(W, H, f); w = W - 2 * M; X = M; R = W - M; pad = .12 * f
    # header, with the one term a reader from outside needs
    for i, t in enumerate(("Benchmarking via-align on protein structures", "released after its development snapshot")): b.text(X, y[0] + (.2 + .245 * i) * f, t, head / f, fontweight="bold")
    b.text(X, y[0] + .66 * f, "Pair recall, group-averaged recall and hit-list composition", 8, color=MUTE)
    s = .5 * f; gx = R - 2 * s - .2 * f; glyph(b, gx, y[0], s, BLUE, "#7FB0D6"); glyph(b, R - s, y[0], s, OTHER, "#CDD4DD", (12, -10, -8, 14), (.85, 1.1, .95, .8))
    b.text(R, y[0] + .66 * f, "Hard pair: same ECOD H-group, other family code", color=MUTE, ha="right")
    # design: one dot is ten domains
    bx = b.card(X, y[1], w, h[0], CARD, CARD); p = .07 * f; c1, c2 = round(NT / 10), round(N1 / 10); q = round(NQ / 10); e = p * .28; wk, wl = p * np.ceil(c1 / 9), p * np.ceil(c2 / 9) + 2 * e; yd = y[1] + .36 * f; hd = 9 * p; ym = yd + hd / 2
    xk = X + .98 * f; xs = xk + wk + (w - .98 * f - wk - wl - 1.5 * f) / 2; xl = R - 1.5 * f - wl; ya = y[1] + .27 * f
    arrow(b, (X + pad, ya), (R - pad, ya), FAINT, 1); [b.ax.plot([xs, xs], v, color=FAINT, lw=1, ls=(0, (2.5, 2))) for v in ([ya, ym - .2 * f], [ym + .33 * f, yd + hd + .18 * f])]; b.ax.add_patch(Circle((xs, ya), .035 * f, fc=INK, lw=0, zorder=5))
    b.text(xs, y[1] + .17 * f, "Development snapshot, 2024-04-12", ha="center", fontweight="bold", box=bx); b.text(X + pad, y[1] + .17 * f, "Known before", color=MUTE, box=bx); b.text(R - pad, y[1] + .17 * f, "Released later", color=MUTE, ha="right", box=bx)
    dots(b, xk, yd, c1, p, lambda i: OTHER); dots(b, xl, yd, c2, p, lambda i: BLUE if i < q else "#9CC4E4", cut=q, shift=2 * e)
    b.text(X + pad, ym, f"{NT:,}", 13, fontweight="bold", box=bx); b.text(X + pad, ym + .14 * f, "known domains", box=bx)
    b.ax.add_patch(Polygon([(xl - e, yd - e), (xl + 9 * p + e, yd - e), (xl + 9 * p + e, yd + 8 * p), (xl + 8 * p + e, yd + 8 * p), (xl + 8 * p + e, yd + 9 * p + e), (xl - e, yd + 9 * p + e)], fc="none", ec=BLUE, lw=.9, joinstyle="round"))
    b.text(xl - e, yd + hd + .16 * f, f"{NQ} of the {N1:,}", color=BLUE, box=bx); b.text(xk, yd + hd + .16 * f, "1 dot = 10 domains", color=MUTE, box=bx)
    return b, dict(X=X, R=R, w=w, pad=pad, xk=xk, wk=wk, xl=xl, wl=wl, ym=ym, xs=xs, bx=bx, e=e, hd=hd)

def finish(b, g, name, y, h, gap):
    f, X, R, w, pad = b.f, g["X"], g["R"], g["w"], g["pad"]; ym, bx = g["ym"], g["bx"]
    arrow(b, (g["xl"] - g["e"] - .04 * f, ym), (g["xk"] + g["wk"] + .06 * f, ym), INK)
    lab = dict(ha="center", box=bx); b.text(g["xs"], ym - .07 * f, "Test 2", 8, fontweight="bold", **lab); b.text(g["xs"], ym + .15 * f, "800 later against\n2,070 known", **lab)
    xr = g["xl"] + g["wl"]; arrow(b, (xr + .05 * f, ym + .2 * f), (xr + .05 * f, ym - .2 * f), INK, connectionstyle="arc3,rad=.9")
    tx = xr + .36 * f; b.text(tx, ym - .12 * f, "Test 1", 8, fontweight="bold", box=bx); b.text(tx, ym + .04 * f, f"{N1:,} later domains,\neach against all others", box=bx)
    # three results
    cw = (w - 2 * gap) / 3
    for i, (k, t, u, rows, note) in enumerate((("Test 1", "More hard pairs found", "% of pairs found, 0.5% false-positive rate", A, "LoL-align: best of the ten other tools"),
            ("Test 2", "Also in little-known groups", "% found per group, 1–36 known members", B, None),
            ("Test 2", "Confirmed hits by list length", "% confirmed among the first 2,764 hits", C, f"First 800 hits: {C8[0]}, Foldseek {C8[1]}"))):
        x = X + i * (cw + gap); c = b.card(x, y[2], cw, h[1]); b.text(x + pad, y[2] + .19 * f, t, 8.5, fontweight="bold", box=c); b.text(x + cw - pad, y[2] + .19 * f, k, color=MUTE, ha="right", box=c); b.text(x + pad, y[2] + .33 * f, u, color=MUTE, box=c)
        b.bars(x + pad, y[2] + .5 * f, cw - 2 * pad, rows, .152 * f, c)
        if note: b.text(x + pad, y[2] + h[1] - .12 * f, note, color=MUTE, box=c)
    # limits
    c = b.card(X, y[3], w, h[2], WARM, "#F3D9C8"); b.text(X + pad, y[3] + .2 * f, "Limits of the lead", 8.5, fontweight="bold", box=c, color="#A84900"); q = (w - 2 * pad) / 4
    for i, (t, u) in enumerate((("Similar structures", "No clear lead over LoL-align\nat mean TM-score 0.55 or more"), ("One relative per group", f"Lead over LoL-align shrinks\nfrom {LEAD[0]} to {LEAD[1]} points"), ("Aligning two structures", "via-align’s own aligner does not\nbeat Foldseek or LoL-align"), ("Undisclosed training data", "Lists are not public: exposure to\nrelatives cannot be excluded"))):
        b.text(X + pad + i * q, y[3] + .38 * f, t, 7.5, fontweight="bold", box=c); b.text(X + pad + i * q, y[3] + .51 * f, u, box=c)
    b.fig.canvas.draw(); b.check(name); save(b.fig, OUT, name)

for name, W, H, M, f, y, h, gap, head in (("g0_overview", 6.9, 4.4, .03, 1, (.04, .87, 2.23, 3.61), (1.25, 1.27, .76), .11, 15.5), ("g0_overview_wide", 8.8, 4.95, .32, 1.04, (.23, 1.08, 2.5, 3.92), (1.3, 1.3, .78), .12, 17)):
    b, g = board(name, W, H, M, f, y, h, gap, head); finish(b, g, name, y, h, gap)
