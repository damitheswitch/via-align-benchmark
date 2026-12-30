"""Figure on practical use (Test 2), from results/confirmation: review_checks_r1/tables/lists.tsv (a); new_vs_known_r1/tables_embed/leads.tsv, review_checks_r1/tables/one_target_20_draws.tsv and review_checks_r1/tables/A5/leads.tsv (b). Usage: python -I make_figure_use.py PROJECT_DIR. Writes figures/n2_use.pdf and .png."""
import sys
P = sys.argv[1]; sys.path.insert(0, P + "/scripts")
import numpy as np, pandas as pd
from figstyle import *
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
C = f"{P}/results/confirmation"; read = lambda f: pd.read_csv(f"{C}/{f}", sep="\t"); KEY = {"via-align search": "search", "via-align aligner": "via aligner"}; key = lambda t: KEY.get(t, t); r1 = lambda v: f"{v + 1e-6:.1f}"
fig = new(5.15); X0, GAP = 1.13, .45; w = (W - .4 - X0 - 2 * GAP) / 3

# ---- a: what is in the list when every tool returns the same number of hits
Q = read("review_checks_r1/tables/lists.tsv").set_index(["list", "tool", "measure"]).value; T = ["via-align search", "LoL-align", "Foldseek", "US-align", "via-align aligner"]
for j, n in enumerate((800, 2764, 3997)):
    a = place(fig, X0 + j * (w + GAP), .66, w, 1.3)
    if j == 0: head(a, "a", "What a list holds when every tool returns the same number of hits", .02, gap=.44); first = a
    a.annotate(f"{n:,} hits", (0, 1.03), xycoords="axes fraction", fontsize=8, fontweight="bold", va="bottom")
    for i, t in enumerate(T):
        y = 4 - i; ok, bad = (Q[f"{n} hits in all", key(t), m] for m in ("confirmed", "false")); left = 0; assert ok + bad <= 100
        for v, col, s in ((ok, C_TRUE, "confirmed"), (100 - ok - bad, C_OPEN, "undecided"), (bad, C_FALSE, "false")): a.barh(y, v, .68, left=left, color=col, ec="white", lw=.7, gid=f"a{n}|{t}|{s}"); left += v
        a.text(3, y - .03, r1(ok), color="white", fontsize=7.5, fontweight="bold", va="center"); a.text(103, y - .03, r1(bad), color="#A84700", fontsize=7.5, va="center")
    a.set_xlim(0, 100); a.set_ylim(-.5, 4.5); a.set_yticks(range(5)[::-1]); a.set_yticklabels(T if j == 0 else [""] * 5); a.set_xticks([0, 50, 100])
    if j == 0: a.get_yticklabels()[0].set_fontweight("bold")
    if j == 1: a.set_xlabel("Share of the list (%)")
h = [plt.Rectangle((0, 0), 1, 1, fc=k, ec="none") for k in (C_TRUE, C_OPEN, C_FALSE)]; a.legend(h, ["confirmed relative", "undecided", "false hit"], loc="lower right", bbox_to_anchor=(1.23, 1.13), ncol=3, handlelength=1, handleheight=.9, handletextpad=.4, columnspacing=1.2, borderpad=.1)

# ---- b: lead in groups with 1 to 36 known members when the help from relatives is taken away
d1 = read("new_vs_known_r1/tables_embed/leads.tsv"); d1 = d1[(d1.test == "main") & (d1.known == "1-36") & (d1.similarity == "all")].set_index("tool")[["lead", "lo", "hi"]] * 100
d2 = read("review_checks_r1/tables/one_target_20_draws.tsv"); d2 = d2[(d2.known == "1-36") & (d2.similarity == "all")].set_index("tool")[["mean_lead", "lo", "hi"]].rename(columns=dict(mean_lead="lead"))
d3 = read("review_checks_r1/tables/A5/leads.tsv"); d3 = d3[(d3.test == "main") & (d3.known == "1-36") & (d3.similarity == "all") & (d3.cut == "0.5% FPR")].set_index("tool")[["lead", "lo", "hi"]] * 100
b = place(fig, X0, 2.93, W - .4 - X0, 1.78); head(b, "b", "Lead of via-align search in groups with 1–36 known members", .02, gap=.33); LAB = ["full database", "one target per group (mean of 20 databases)", "one target per group, one query per call"]
def look(k, c): return [dict(color=c, mec=c), dict(mfc=matplotlib.colors.to_rgba(c, .35), mec=c), dict(mfc="white", mec=c)][k]
for i, t in enumerate(("LoL-align", "US-align", "Foldseek", "via-align aligner")):
    for k, d in enumerate((d1, d2, d3)):
        y = 3 - i + (1 - k) * .27; r = d.loc[key(t)]; b.plot([r.lo, r.hi], [y, y], color=TOOL[t], lw=1.3, zorder=2, gid=f"b|{t}|{k}|ci"); b.plot(r.lead, y, MARK[t], ms=5.4, mew=1.1, color="white", zorder=2.5); b.plot(r.lead, y, MARK[t], ms=5.4, mew=1.1, zorder=3, gid=f"b|{t}|{k}|lead", **look(k, TOOL[t]))
        b.annotate(r1(r.lead), (1.055, y - .015), xycoords=("axes fraction", "data"), fontsize=7.5, ha="right", va="center")
for y in (.5, 1.5, 2.5): b.axhline(y, color=LINE, lw=.6)
b.axvline(0, color=MUTE, lw=.8); b.set_xlim(-.5, 19); b.set_ylim(-.5, 3.5); b.set_yticks(range(4)[::-1]); b.set_yticklabels(["LoL-align", "US-align", "Foldseek", "via-align aligner"]); b.grid(axis="x"); b.set_xticks([0, 5, 10, 15]); b.set_xlabel("Lead (points, 95% CI)")
h = [plt.Line2D([], [], marker="o", ls="", ms=5.4, mew=1.1, **look(k, INK)) for k in range(3)]; b.legend(h, LAB, loc="lower left", bbox_to_anchor=(-.012, 1), ncol=3, handletextpad=.1, columnspacing=1.2, borderpad=.1)
save(fig, f"{P}/paper/figures", "n2_use")
