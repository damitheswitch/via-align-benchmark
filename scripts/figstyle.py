"""One visual system for every figure of the paper (2026-12-29). Usage in a figure script: import sys; sys.path.insert(0, P + "/scripts"); from figstyle import *"""
import os, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager as fm
from matplotlib.patches import FancyBboxPatch
for x in ("arial.ttf", "arialbd.ttf", "ariali.ttf"):
    for d0 in ("C:/Windows/Fonts", "/mnt/c/Windows/Fonts"):
        if os.path.exists(f"{d0}/{x}"): fm.fontManager.addfont(f"{d0}/{x}")
# neutrals
INK, MUTE, FAINT, LINE, CARD, PAPER = "#16202E", "#5B6675", "#98A2B0", "#E3E7ED", "#F6F8FB", "#FFFFFF"
# one colour per tool, everywhere; via-align search is the only strong blue (Okabe-Ito based, safe for colour-blind readers)
BLUE, SKY, ORANGE, GREEN, AMBER, PINK, PURPLE, GREY = "#0067B1", "#56B4E9", "#D55E00", "#009E73", "#E69F00", "#CC79A7", "#7B3F99", "#8A8A8A"
TOOL = {"via-align search": BLUE, "via-align aligner": SKY, "LoL-align": PURPLE, "Foldseek": GREEN, "US-align": AMBER, "DaliLite": ORANGE, "GTalign": INK, "Reseek": GREY, "FoldExplorer": PINK, "pLM-BLAST": GREY, "TM-Vec": PINK, "Progres": PINK}
MARK = {"via-align search": "o", "via-align aligner": "D", "LoL-align": "X", "Foldseek": "s", "US-align": "v", "FoldExplorer": "^", "pLM-BLAST": "P"}
# meaning of pair labels, everywhere
C_TRUE, C_OPEN, C_FALSE = BLUE, "#C3CBD6", ORANGE   # confirmed relative, undecided, false hit
T_BLUE, T_GREY, T_ORANGE = "#E3EFF9", "#EEF1F5", "#FBE9DD"  # light card fills
plt.rcParams.update({"font.family": ["Arial", "DejaVu Sans"], "font.size": 8, "axes.edgecolor": FAINT, "axes.linewidth": .7, "axes.labelcolor": INK, "axes.labelsize": 8, "text.color": INK,
    "xtick.color": FAINT, "ytick.color": FAINT, "xtick.labelcolor": INK, "ytick.labelcolor": INK, "xtick.labelsize": 7.5, "ytick.labelsize": 7.5, "xtick.major.width": .7, "ytick.major.width": .7, "xtick.major.size": 3, "ytick.major.size": 0,
    "axes.spines.top": False, "axes.spines.right": False, "axes.spines.left": False, "axes.grid": False, "grid.color": LINE, "grid.linewidth": .6, "axes.axisbelow": True, "legend.frameon": False, "legend.fontsize": 7.5, "savefig.dpi": 300, "pdf.fonttype": 42})
def panel(ax, letter, text, x=0, y=1.03):
    """Bold panel letter, then a short title that says what is shown."""
    ax.annotate(letter, (x, y), xycoords="axes fraction", fontsize=9.5, fontweight="bold", va="bottom"); ax.annotate(text, (x, y), xytext=(13, 0), xycoords="axes fraction", textcoords="offset points", fontsize=8.5, fontweight="bold", color=INK, va="bottom")
def card(ax, x, y, w, h, fc=CARD, ec=LINE, r=.12, lw=.8, **k):
    p = FancyBboxPatch((x, y), w, h, boxstyle=f"round,pad=0,rounding_size={r}", fc=fc, ec=ec, lw=lw, **k); ax.add_patch(p); return p
def save(fig, folder, name, dpi=300):
    fig.savefig(f"{folder}/{name}.pdf"); fig.savefig(f"{folder}/{name}.png", dpi=dpi); plt.close(fig)
