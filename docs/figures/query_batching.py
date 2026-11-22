"""Schematic (docs/blast_bugs.md 2.1; docs/plans/parts_parallel.md C5): two queries
in one batch share diagonals in the concatenated coordinates, so a seed of
query A pairs with query B's first seed and B gets an extension it would
not get alone. `python3 docs/figures/query_batching.py` regenerates
query_batching.png and .svg next to this script.

The example follows the evidence case frag100-dc-plus: 100-base fragments
of one transposable element, cut with a one-base gap, so that B's offset in
the batch (A's 100 bases + 1 sentinel) equals its offset in the element;
dc-megablast, two-hit window 40.
"""
import os

import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle

GREY, BLUE, RED, INK, GREEN = "#9aa3ad", "#2b6cb0", "#c53030", "#1a202c", "#2f855a"
A_FILL, B_FILL = "#e2e8f0", "#fefcbf"


def query_strip(ax, y, parts):
    for x0, x1, fill, label in parts:
        ax.add_patch(Rectangle((x0, y), x1 - x0, 6, facecolor=fill, edgecolor="#718096", lw=0.8))
        ax.text((x0 + x1) / 2, y + 3, label, ha="center", va="center", fontsize=7.5, color=INK)


def seed(ax, q, color, label=None, dy=6, ha="center"):
    ax.plot([q], [q], "o", ms=6.5, color=color, zorder=5)
    if label:
        ax.text(q, q + dy, label, fontsize=6.8, ha=ha, va="bottom", color=color)


fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(8.5, 4.6), gridspec_kw={"width_ratios": [2, 1.05]})
fig.subplots_adjust(left=0.07, right=0.98, top=0.86, bottom=0.27, wspace=0.18)

# --- in a batch ------------------------------------------------------------------
ax = ax1
ax.set_title("Stock BLAST: A and B searched in one batch", fontsize=9.5, loc="left", fontweight="bold")
ax.set_xlim(-5, 206)
ax.set_ylim(-22, 206)
ax.plot([0, 201], [0, 201], ls=(0, (3, 3)), color=GREY, lw=1)
ax.text(196, 186, "one diagonal", fontsize=6.8, color="#718096", ha="right")
query_strip(ax, -20, [(0, 100, A_FILL, "query A (100 b)"), (100, 101, "#1a202c", ""),
                      (101, 201, B_FILL, "query B (100 b)")])
ax.annotate("sentinel", (100.5, -14), (100.5, 12), fontsize=6.5, ha="center", color="#4a5568",
            arrowprops=dict(arrowstyle="-", color="#4a5568", lw=0.6))
seed(ax, 88, RED)
ax.text(83, 90, "A's last seed", fontsize=6.8, ha="right", va="center", color=RED)
seed(ax, 113, RED)
ax.text(109, 121, "B's first seed", fontsize=6.8, ha="right", va="bottom", color=RED)
ax.annotate("", (113, 74), (88, 74), arrowprops=dict(arrowstyle="<->", color=RED, lw=1))
ax.text(100.5, 58, "25 bases apart\non one diagonal:\na two-hit pair", fontsize=6.6, ha="center", va="top",
        color=RED)
ax.plot([101, 174], [101, 174], color=RED, lw=4, alpha=0.55, solid_capstyle="butt")
ax.text(150, 128, "extension of B\n(stops at the sentinel)", fontsize=6.8, color=RED, ha="left", va="top")
ax.set_xlabel("position in the batch (A, sentinel, B concatenated)", fontsize=7.5)
ax.set_ylabel("subject position", fontsize=7.5)
ax.tick_params(labelsize=6.5)

# --- B alone ----------------------------------------------------------------------
ax = ax2
ax.set_title("B searched alone", fontsize=9.5, loc="left", fontweight="bold")
ax.set_xlim(-5, 106)
ax.set_ylim(-22, 206)
ax.plot([0, 100], [101, 201], ls=(0, (3, 3)), color=GREY, lw=1)
query_strip(ax, -20, [(0, 100, B_FILL, "query B (100 b)")])
ax.plot([12], [113], "o", ms=6.5, color=GREY, zorder=5)
ax.text(16, 113, "the same seed, no partner\nwithin 40 bases on its\ndiagonal: no extension", fontsize=6.8,
        va="center", color="#4a5568")
ax.set_xlabel("position in B", fontsize=7.5)
ax.tick_params(labelsize=6.5)

fig.text(0.07, 0.035,
         "Two-hit seeding (here dc-megablast, window 40) extends a seed only when a second seed lands on the same "
         "diagonal within the window.\nBLAST keeps diagonals in the batch's concatenated coordinates, so A's "
         "last seed and B's first can form a pair: B is extended on the\nstrength of a seed in a different "
         "query. Evidence (stock 2.17.0, 418 fragments of one element): 37 output lines on 2 queries exist only\n"
         "in the batched run. Which queries share a batch depends on the input order and on earlier batches.",
         fontsize=7.2, va="bottom", color="#2d3748")

here = os.path.dirname(os.path.abspath(__file__))
for ext in ("png", "svg"):
    fig.savefig(os.path.join(here, f"query_batching.{ext}"), dpi=200)
