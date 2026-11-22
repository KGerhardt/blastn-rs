"""Schematic (docs/blast_bugs.md 2.2, 2.3; `python3 docs/figures/culling_tree.py` regenerates
culling_tree.png and .svg next to this script) of BLAST's culling tree (hspfilter_culling.c, ported in
blast_rs src/hits/hspfilter.rs) and blast-rs's exact culling.

Query positions 0-100. A node covers [b, e) with midpoint m; it holds the
HSPs that cross m, and its children hold HSPs wholly left / right of m.
"""
import os

import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle, FancyArrowPatch

GREY, BLUE, RED, ORANGE, INK = "#9aa3ad", "#2b6cb0", "#c53030", "#dd6b20", "#1a202c"
NODE_FILL, PATH_EDGE = "#f4f6f8", "#2d3748"
ROW = 1.6  # vertical distance between tree levels


def node(ax, b, e, lvl, x0=0, path=False, label=True):
    y = -lvl * ROW
    ax.add_patch(Rectangle((x0 + b, y - 0.55), e - b, 1.1, facecolor=NODE_FILL,
                           edgecolor=PATH_EDGE if path else "#cbd2d9", lw=2.2 if path else 0.8, zorder=1))
    m = (b + e) / 2
    ax.plot([x0 + m, x0 + m], [y - 0.55, y + 0.55], ls=(0, (3, 3)), color="#718096", lw=0.8, zorder=2)
    if label:
        ax.text(x0 + b + 0.4, y + 0.58, f"[{b:g}, {e:g})", fontsize=6.3, color="#4a5568", va="bottom", zorder=5)


def hsp(ax, b, e, lvl, k, color=GREY, x0=0, name=None, lw=3.2, note=None, note_side="right"):
    """k = slot inside the node (0 = lowest)."""
    y = -lvl * ROW - 0.36 + k * 0.24
    ax.plot([x0 + b, x0 + e], [y, y], color=color, lw=lw, solid_capstyle="butt", zorder=3)
    if name:
        ax.text(x0 + b - 0.6, y, name, fontsize=6.5, ha="right", va="center", color=color, zorder=5,
                fontweight="bold")
    if note:
        x = x0 + e + 0.8 if note_side == "right" else x0 + b - 4
        ax.text(x, y, note, fontsize=6.3, ha="left" if note_side == "right" else "right", va="center",
                color=color, zorder=5)


def newcomer(ax, b, e, name, x0=0, lvl=-0.85):
    y = -lvl * ROW
    ax.plot([x0 + b, x0 + e], [y, y], color=INK, lw=4.5, solid_capstyle="butt", zorder=3)
    ax.text(x0 + b - 0.8, y, name, fontsize=8, ha="right", va="center", fontweight="bold", color=INK)


def frame(ax, title, xmax=100, levels=3):
    ax.set_xlim(-8, xmax + 8)
    ax.set_ylim(-(levels - 1) * ROW - 0.9, 2.1)
    ax.axis("off")
    ax.set_title(title, fontsize=9.5, loc="left", fontweight="bold", color=INK)


def caption(ax, text, y=None):
    ax.text(0.0, -0.02, text, transform=ax.transAxes, fontsize=7.3, va="top", ha="left", color="#2d3748",
            wrap=True)


fig, axes = plt.subplots(5, 1, figsize=(7.5, 15.5))
fig.subplots_adjust(hspace=0.55, left=0.03, right=0.97, top=0.97, bottom=0.04)

# --- A: building --------------------------------------------------------------
ax = axes[0]
frame(ax, "A. Building the tree: a leaf forks when it holds 20 HSPs", xmax=215, levels=2)
cross = [(40, 62), (30, 55), (45, 70)]
left = [(5, 20), (10, 22), (3, 14), (28, 46), (30, 44), (26, 40), (12, 35), (20, 30), (33, 48), (6, 18)]
right = [(55, 80), (60, 90), (70, 95), (52, 66), (75, 88), (62, 78), (85, 99)]
node(ax, 0, 100, 0)
for i, (b, e) in enumerate(sorted(cross + left + right)):
    y = -0.48 + (i % 10) * 0.105
    ax.plot([b, e], [y, y], color=GREY, lw=1.6, solid_capstyle="butt", zorder=3)
ax.text(50, 0.95, "one leaf, the whole query: 20 HSPs", fontsize=7, ha="center", color="#4a5568")
ax.add_patch(FancyArrowPatch((103, 0), (113, 0), arrowstyle="-|>", mutation_scale=12, color=INK))
X = 115
node(ax, 0, 100, 0, x0=X)
node(ax, 0, 50, 1, x0=X)
node(ax, 50, 100, 1, x0=X)
for k, (b, e) in enumerate(cross):
    hsp(ax, b, e, 0, k + 1, BLUE, x0=X, lw=2.2)
for k, (b, e) in enumerate(left):
    y = -ROW - 0.46 + k * 0.1
    ax.plot([X + b, X + e], [y, y], color=GREY, lw=1.6, solid_capstyle="butt", zorder=3)
for k, (b, e) in enumerate(right):
    y = -ROW - 0.42 + k * 0.14
    ax.plot([X + b, X + e], [y, y], color=GREY, lw=1.6, solid_capstyle="butt", zorder=3)
ax.text(X + 50, 0.95, "after the fork", fontsize=7, ha="center", color="#4a5568")
caption(ax, "HSPs crossing the midpoint (dashed) stay in the node (blue); HSPs wholly left or right of it move "
            "to a new child covering that half.\nA child forks the same way once it holds 20. The tree's shape "
            "therefore depends on how many HSPs arrived and in what order.")

# --- B: arrival order ------------------------------------------------------------
ax = axes[1]
frame(ax, "B. Arrival order decides which HSPs ever meet", xmax=215, levels=2)
# left: N is the 12th arrival, the root is still one leaf
node(ax, 0, 100, 0)
for k, (b, e) in enumerate([(5, 20), (60, 85), (40, 62)]):
    hsp(ax, b, e, 0, k, GREY, lw=2.2)
hsp(ax, 28, 48, 0, 1, RED, name="D", lw=3.2)
newcomer(ax, 35, 58, "N", lvl=-0.75)
ax.text(50, -1.05, "N arrives 12th: the root is still a leaf.\nD and N share it, so D is tested against N\n"
        "and rejects it.", fontsize=6.8, ha="center", va="top", color="#2d3748")
ax.text(108, -0.3, "vs", fontsize=9, ha="center", va="center", color="#4a5568", fontweight="bold")
# right: N is the 25th arrival, the root forked at the 20th
X = 115
node(ax, 0, 100, 0, x0=X, path=True)
node(ax, 0, 50, 1, x0=X)
node(ax, 50, 100, 1, x0=X)
hsp(ax, 40, 62, 0, 0, GREY, x0=X, lw=2.2)
hsp(ax, 5, 20, 1, 0, GREY, x0=X, lw=2.2)
hsp(ax, 28, 48, 1, 2, RED, x0=X, name="D", lw=3.2)
hsp(ax, 60, 85, 1, 1, GREY, x0=X, lw=2.2)
newcomer(ax, 35, 58, "N", x0=X, lvl=-0.75)
caption(ax, "The same two HSPs, D (stronger) and N, overlapping on the same bases. Right: N arrives 25th. The root "
            "forked at the 20th arrival and D,\nwholly left of the midpoint, moved down to [0, 50). N crosses the "
            "midpoint, so it stops at the root (outlined) and is never tested\nagainst D: N is kept. Whether D "
            "can reject N depends on how many HSPs arrived before N.")

# shared tree for C-E
def base_tree(ax, path=(), dim=False):
    node(ax, 0, 100, 0, path=0 in path)
    node(ax, 0, 50, 1, path=1 in path)
    node(ax, 50, 100, 1)
    node(ax, 0, 25, 2, path=2 in path)
    node(ax, 25, 50, 2, path=3 in path)
    for k, (b, e) in enumerate([(60, 85), (55, 70), (72, 96)]):
        hsp(ax, b, e, 1, k, GREY)

# --- B: the tree-path test ----------------------------------------------------
ax = axes[2]
frame(ax, "C. A newcomer is tested only against HSPs on its path down the tree")
base_tree(ax, path=(0, 1))
newcomer(ax, 22, 45, "N")
hsp(ax, 40, 62, 0, 0, BLUE, name="R1", note="tested as a rejecter of N")
hsp(ax, 30, 55, 0, 2, RED, name="R2", note="can reject N, but N can never cull it")
hsp(ax, 20, 30, 1, 0, BLUE, name="L1", note="both ways")
hsp(ax, 12, 35, 1, 2, BLUE, name="L2", note="both ways")
hsp(ax, 3, 14, 2, 0, GREY, name="A")
hsp(ax, 5, 20, 2, 2, GREY, name="B")
hsp(ax, 29, 46, 2, 0, RED, name="D", note="N can cull it, but it can never reject N")
hsp(ax, 40, 48, 2, 2, BLUE, name="E", note="N can cull it")
caption(ax, "N lies wholly left of the root's midpoint, so it descends to [0, 50); it crosses that node's "
            "midpoint, so it stops there (path outlined).\nOnly HSPs on the path may reject N (R1, L1, L2). "
            "Below the stop, N may cull stored HSPs (E), but they never get to reject N:\nD, a stronger "
            "alignment over the same bases, is skipped. Above it, N culls nothing: R2 keeps its merit.")

# --- C: markdown --------------------------------------------------------------
ax = axes[3]
frame(ax, "D. Envelopment: covering a whole node culls its HSPs without a test")
base_tree(ax, path=(0, 1))
newcomer(ax, 0, 30, "M")
hsp(ax, 40, 62, 0, 1, GREY, name="R1")
hsp(ax, 20, 30, 1, 0, BLUE, name="L1", note="both ways")
hsp(ax, 12, 35, 1, 2, BLUE, name="L2", note="both ways")
hsp(ax, 3, 14, 2, 0, ORANGE, name="A")
hsp(ax, 5, 20, 2, 2, ORANGE, name="S", lw=4.2)
hsp(ax, 29, 46, 2, 0, GREY, name="D")
ax.text(52, -2 * ROW, "A and S (orange) each lose a merit, untested", fontsize=7, color=ORANGE, va="center")
caption(ax, "M (long, weak) stops at [0, 50) and covers [0, 25) entirely, so every HSP stored in that "
            "subtree loses one merit without the dominance test,\neven S, a short high-scoring alignment that "
            "the test says dominates M. Had the tree forked differently, the same two\nHSPs would have been "
            "compared normally.")

# --- D: exact -----------------------------------------------------------------
ax = axes[4]
frame(ax, "E. blast-rs (default): every overlapping stored HSP, both directions", levels=1)
ax.set_ylim(-1.0, 2.1)
ax.add_patch(Rectangle((0, -0.75), 100, 1.5, facecolor=NODE_FILL, edgecolor="#cbd2d9", lw=0.8))
ax.text(0.4, 0.8, "all stored HSPs of the query (indexed by position and length)", fontsize=6.5,
        color="#4a5568", va="bottom")
newcomer(ax, 22, 45, "N", lvl=-0.95)
for k, (b, e, n, c) in enumerate([(3, 14, "A", GREY), (40, 62, "R1", BLUE), (30, 55, "R2", BLUE),
                                  (20, 30, "L1", BLUE), (12, 35, "L2", BLUE), (29, 46, "D", BLUE),
                                  (40, 48, "E", BLUE)]):
    y = -0.62 + k * 0.185
    ax.plot([b, e], [y, y], color=c, lw=2.6, solid_capstyle="butt")
    ax.text(b - 0.6, y, n, fontsize=6.5, ha="right", va="center", color=c, fontweight="bold")
caption(ax, "N is tested against every stored HSP it overlaps (blue): each one that dominates N costs N a "
            "merit, and each one N dominates loses a merit.\nWith -culling_limit k, an HSP is removed once k "
            "stored HSPs dominate it. The same test BLAST uses (s_DominateTest), applied to every pair.")

for ext in ("png", "svg"):
    fig.savefig(os.path.join(os.path.dirname(os.path.abspath(__file__)), f"culling_tree.{ext}"), dpi=200)
