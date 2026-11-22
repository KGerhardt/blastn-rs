"""Schematic (docs/blast_bugs.md 1.2): DUST's back-only merge
(symdust.cpp:194-200). `python3 docs/figures/dust_merge.py` regenerates
dust_merge.png and .svg next to this script.

symdust runs restart passes over the sequence tail. An interval saved on a
restart pass can start before the last saved interval; the merge looks only
at that last interval and extends its end, so the new interval's front is
dropped. Real example (docs/history/dust_compat_plan.md section 5, syn r60, default 20 64 1):
BLAST 2845-2966, 2968-2992; a proper union 2845-2992. The restart interval's
start (2940) is illustrative; any start at or before 2967 gives that result.
"""
import os

import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle

BLUE, RED, INK, GREEN = "#2b6cb0", "#c53030", "#1a202c", "#2f855a"
LO, HI = 2820, 3010

fig, ax = plt.subplots(figsize=(8, 3.9))
fig.subplots_adjust(left=0.2, right=0.97, top=0.9, bottom=0.25)
ax.set_xlim(LO, HI)
ax.set_ylim(-0.4, 4.1)
ax.set_yticks([])
for side in ("left", "right", "top"):
    ax.spines[side].set_visible(False)
ax.tick_params(labelsize=7)
ax.set_xlabel("query position", fontsize=7.5)
ax.set_title("DUST: an interval found on a restart pass loses its front", fontsize=9.5, loc="left",
             fontweight="bold")


def iv(y, b, e, color, text=None, h=0.42, hatch=None):
    ax.add_patch(Rectangle((b, y), e - b + 1, h, facecolor=color if not hatch else "none",
                           edgecolor=color, hatch=hatch, lw=1))
    if text:
        ax.text((b + e) / 2, y + h + 0.06, text, ha="center", va="bottom", fontsize=6.8, color=color)


def row(y, label):
    ax.text(LO - 4, y + 0.21, label, ha="right", va="center", fontsize=7.5, color=INK)


row(3.4, "saved so far")
iv(3.4, 2845, 2966, BLUE, "2845-2966")
iv(3.4, 2968, 2975, BLUE, "last: 2968-...")
row(2.4, "restart pass finds")
iv(2.4, 2940, 2992, INK, "2940-2992 (starts before the last interval)")
row(1.2, "BLAST (back-only)")
iv(1.2, 2845, 2966, BLUE)
iv(1.2, 2968, 2992, BLUE, "last interval's end moved to 2992")
ax.add_patch(Rectangle((2940, 1.15), 28, 0.52, fill=False, edgecolor=RED, hatch="////", lw=1.1))
ax.text(2938, 1.41, "dropped front 2940-2967", ha="right", va="center", fontsize=6.8, color=RED,
        bbox=dict(facecolor="white", edgecolor="none", pad=1))
ax.plot([2967.5], [1.0], "^", ms=6, color=RED)
ax.text(2970, 0.92, "base 2967 left unmasked", fontsize=6.8, color=RED, va="center")
row(0.0, "blast-rs (union)")
iv(0.0, 2845, 2992, GREEN, "2845-2992")
fig.text(0.02, 0.02,
         "After a pass ends, DUST restarts on the sequence's tail. The merge only compares the new interval with the "
         "last saved one and\nextends that one's end, so the new interval's front is dropped (here only the base "
         "between two masks). About 1% of 3 kb queries\nlose masked bases at the default 20 64 1. Real case: BLAST "
         "masks 2845-2966 and 2968-2992; the union is 2845-2992 (the restart interval's start, 2940, is illustrative).",
         fontsize=7.2, va="bottom", color="#2d3748")

here = os.path.dirname(os.path.abspath(__file__))
for ext in ("png", "svg"):
    fig.savefig(os.path.join(here, f"dust_merge.{ext}"), dpi=200)
