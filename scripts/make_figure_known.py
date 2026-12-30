"""Figure of the new-against-known test (Test 2), from results/confirmation: new_vs_known_r1/tables_embed/leads.tsv (a, b) and review_checks_r1/tables/contributions.tsv (c). Usage: python -I make_figure_known.py PROJECT_DIR. Writes figures/n1_known.pdf and .png."""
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
C = f"{P}/results/confirmation"; L = pd.read_csv(f"{C}/new_vs_known_r1/tables_embed/leads.tsv", sep="\t"); L = L[L.test == "main"].set_index(["known", "similarity", "tool"]).sort_index()
KEY = {"via-align search": "search", "via-align aligner": "via aligner"}; key = lambda t: KEY.get(t, t)
fig = new(5.2)

# ---- a: lead by known members
a = place(fig, .5, .33, 3.05, 2.35); K = ["1-10", "11-36", "37-104", "105-408", ">408"]; head(a, "a", "Recall difference by prior group size", .02)
for j, t in enumerate(("LoL-align", "US-align", "Foldseek", "via-align aligner")):
    r = L.loc[[(b, "all", key(t)) for b in K]]; x = np.arange(5) + (j - 1.5) * .17; a.vlines(x, 100 * r.lo, 100 * r.hi, color=TOOL[t], lw=1.3, gid=f"a|{t}|ci"); a.plot(x, 100 * r.lead, MARK[t], color=TOOL[t], ms=5.4, label=t, gid=f"a|{t}|lead", **WHITE)
n = [int(L.groups[b, "all", "search"]) for b in K]; a.axhline(0, color=MUTE, lw=.8); a.set_xticks(range(5)); a.set_xticklabels([f"{b.replace('-', '–')}\n{m}" for b, m in zip(K, n)], linespacing=1.35); a.tick_params(axis="x", length=0)
a.set_xlim(-.5, 4.5); a.set_ylim(-1.5, 51); a.set_yticks(range(0, 51, 10)); a.grid(axis="y"); a.spines["bottom"].set_visible(False); a.set_ylabel("Lead of via-align search (points)"); a.set_xlabel("Known members before the snapshot (below: number of groups)", fontsize=7.5)
a.legend(loc="upper left", bbox_to_anchor=(0, 1), frameon=True, framealpha=1, edgecolor="none", handletextpad=.2, borderpad=.1, labelspacing=.35, title="Lead over", title_fontsize=7.5, alignment="left")

# ---- b: recall by similarity in groups with 1 to 36 known members; the embedding tools were added after the main result
b = place(fig, 4.25, .33, 1.42, 2.35); S = ["TM < 0.45", "TM 0.45-0.55", "TM >= 0.55"]; head(b, "b", "Recall in groups with 1–36 known members", 3.77); E = []
for t in ("FoldExplorer", "pLM-BLAST", "via-align aligner", "Foldseek", "via-align search", "LoL-align"):
    v = [100 * L.recall["1-36", s, key(t)] for s in S]; ex = t in ("FoldExplorer", "pLM-BLAST")
    b.plot(range(3), v, color=TOOL[t], lw=2.2 if t == "via-align search" else 1.3, ls=(0, (3, 1.6)) if ex else "-", marker=MARK[t], ms=5.4, gid=f"b|{t}|recall", **WHITE); E.append((v[-1], t))
for y, (y0, t) in zip(spread([e[0] for e in E], 6.2), E): b.plot([2.1, 2.27], [y0, y], color=TOOL[t], lw=.9, clip_on=False); b.text(2.33, y, t, fontsize=7.5, va="center", fontweight="bold" if t == "via-align search" else "normal")
b.text(2.33, min(spread([e[0] for e in E], 6.2)) - 6.2, "(dashed: exploratory)", fontsize=7, color=MUTE, va="center")
g = [int(L.groups["1-36", s, "search"]) for s in S]; assert g == [105, 124, 172], g
b.set_xticks(range(3)); b.set_xticklabels([f"{s}\n{m}" for s, m in zip(("<0.45", "0.45–0.55", "≥0.55"), g)], linespacing=1.35); b.tick_params(axis="x", length=0); b.set_xlim(-.2, 2.2); b.set_ylim(-3.2, 108); b.axhline(0, color=MUTE, lw=.8); b.set_yticks([0, 25, 50, 75, 100]); b.grid(axis="y"); b.spines["bottom"].set_visible(False); b.set_ylabel("Pairs found (%)", labelpad=2); b.set_xlabel("Mean TM-score of the pair\n(below: number of groups)", fontsize=7.5)

# ---- c: which similarity bins the lead comes from
Q = pd.read_csv(f"{C}/review_checks_r1/tables/contributions.tsv", sep="\t"); Q = Q[Q.known == "1-36"].set_index(["tool", "similarity"]); B = ["<0.45", "0.45-0.55", ">=0.55"]; RAMP = [BLUE, "#7DB4DC", "#D2E4F3"]; T = ["LoL-align", "Foldseek", "via-align aligner"]
c = place(fig, 1.13, 3.88, 3.95, .93); head(c, "c", "Contribution by similarity in groups with 1–36 known members", .02, gap=.33); want = {"LoL-align": (8.1, 77), "Foldseek": (13.1, 36), "via-align aligner": (13.7, 51)}
for i, t in enumerate(T):
    y = 2 - i; r = Q.loc[key(t)]; v = [r.points[s] for s in B]; tot = r.points["total"]; sh = r.share_pct["<0.45"]; assert abs(sum(v) - tot) < .002 and (round(tot, 1), round(sh)) == want[t], (t, v, tot, sh); left = 0
    for q, col, s in zip(v, RAMP, B):
        c.barh(y, q, .62, left=left if q > 0 else 0, color=col, ec="white", lw=.8, gid=f"c|{t}|{s}")
        if q > 0: c.text(left + q / 2, y - .02, f"{q:.1f}", ha="center", va="center", fontsize=7.5, color="white" if col == BLUE else INK); left += q
        else: c.text(q - .12, y - .02, f"{q:.1f}".replace("-", "−"), ha="right", va="center", fontsize=7.5)
    for x, s in ((5.45, f"{tot:.1f}"), (6.3, f"{sh:.0f}%")): c.annotate(s, ((x - 1.13) / 3.95, y - .02), xycoords=("axes fraction", "data"), ha="center", va="center", fontsize=8, fontweight="bold")
assert round(Q.points["LoL-align", ">=0.55"], 1) == -.3
for x, s in ((5.45, "Total lead\n(points)"), (6.3, "Share from pairs\nbelow 0.45")): c.annotate(s, ((x - 1.13) / 3.95, 1.03), xycoords="axes fraction", ha="center", va="bottom", fontsize=7, color=MUTE, linespacing=1.1)
c.axvline(0, color=MUTE, lw=.8); c.set_yticks([2, 1, 0]); c.set_yticklabels(T); c.set_ylim(-.5, 2.5); c.set_xlim(-1.7, 14.2); c.set_xticks(range(0, 15, 2)); c.set_xlabel("Contribution to the lead of via-align search (points)")
h = [plt.Rectangle((0, 0), 1, 1, fc=k, ec="none") for k in RAMP]; c.legend(h, ["below 0.45", "0.45–0.55", "0.55 and above"], title=None, loc="lower left", bbox_to_anchor=(.095, .97), ncol=3, fontsize=7.5, handlelength=1, handleheight=.9, handletextpad=.4, columnspacing=1.2, borderpad=.1)
c.annotate("TM-score", (-.012, 1.03), xycoords="axes fraction", fontsize=7.5, color=MUTE, ha="right", va="bottom")
save(fig, f"{P}/paper/figures", "n1_known")
