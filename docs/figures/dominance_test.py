"""BLAST's culling dominance test (s_DominateTest, hspfilter_culling.c; blast_rs
src/hits/hspfilter.rs `dominates`), docs/blast_bugs.md 2.2-2.3.
`python3 docs/figures/dominance_test.py` regenerates dominance_test.png and
.svg next to this script.

HSP 1 dominates HSP 2 when
  (1) their overlap on the query is at least half of HSP 2's length, and
  (2) 4*s1*l1 + 2*s1*l2 - 2*s2*l1 - 4*s2*l2 >= 0,
i.e. with r = l1/l2: s1/s2 >= (r + 2) / (2r + 1).
Exact ties (d == 0, or identical HSPs) go to the higher score, then the lower
subject number, then the earlier subject offset.
"""
import os

import numpy as np
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle

BLUE, ORANGE, INK, GREY, GREEN, RED = "#2b6cb0", "#dd6b20", "#1a202c", "#9aa3ad", "#2f855a", "#c53030"


def d(s1, l1, s2, l2):
    return 4 * s1 * l1 + 2 * s1 * l2 - 2 * s2 * l1 - 4 * s2 * l2


fig = plt.figure(figsize=(8.6, 6.4))
gs = fig.add_gridspec(2, 2, height_ratios=[0.62, 1.25], width_ratios=[1.15, 1], hspace=0.42, wspace=0.28,
                      left=0.04, right=0.97, top=0.94, bottom=0.16)

# --- A: the overlap condition -----------------------------------------------------
ax = fig.add_subplot(gs[0, :])
ax.set_title("A. Condition 1: the overlap must cover at least half of the HSP being dominated", fontsize=9.5,
             loc="left", fontweight="bold")
ax.set_xlim(-60, 520)
ax.set_ylim(0.6, 2.4)
ax.axis("off")


def bar(y, b, e, color, label, h=0.32):
    ax.add_patch(Rectangle((b, y), e - b, h, facecolor=color, edgecolor="none"))
    ax.text(b - 6, y + h / 2, label, ha="right", va="center", fontsize=7.5, color=color, fontweight="bold")


# passes
bar(1.9, 20, 220, BLUE, "HSP 1")
bar(1.4, 140, 240, ORANGE, "HSP 2")
ax.add_patch(Rectangle((140, 1.35), 80, 0.92, facecolor="#c6f6d5", edgecolor="none", zorder=0))
ax.text(180, 1.17, "overlap 80 of HSP 2's 100: passes", ha="center", va="top", fontsize=7, color=GREEN)
# fails
bar(1.9, 290, 490, BLUE, "")
bar(1.4, 450, 550 - 0, ORANGE, "")
ax.add_patch(Rectangle((450, 1.35), 40, 0.92, facecolor="#fed7d7", edgecolor="none", zorder=0))
ax.text(470, 1.17, "overlap 40 of 100: fails", ha="center", va="top", fontsize=7, color=RED)
ax.text(0.0, -0.02, "If the overlap is too small, the scores are never compared: HSP 1 cannot dominate HSP 2, "
                   "whatever they score. The condition is not symmetric:\nhalf of HSP 2's length is not half of "
                   "HSP 1's, so the test runs separately in each direction.",
        transform=ax.transAxes, fontsize=7.2, va="top", color="#2d3748")

# --- B: two outcomes ------------------------------------------------------------------
ax = fig.add_subplot(gs[1, 0])
ax.set_title("B. Condition 2: score weighed against length", fontsize=9.5, loc="left", fontweight="bold")
ax.set_xlim(-150, 215)
ax.set_ylim(-0.2, 4.4)
ax.axis("off")
cases = [(3.0, 80, 95), (0.95, 80, 105)]
for y, s1, s2 in cases:
    ax.add_patch(Rectangle((0, y + 0.45), 200, 0.3, facecolor=BLUE))
    ax.add_patch(Rectangle((50, y), 100, 0.3, facecolor=ORANGE))
    ax.text(-6, y + 0.6, f"HSP 1: length 200, score {s1}", ha="right", va="center", fontsize=6.8, color=BLUE)
    ax.text(-6, y + 0.15, f"HSP 2: length 100, score {s2}", ha="right", va="center", fontsize=6.8,
            color=ORANGE)
d12 = d(80, 200, 95, 100)
ax.text(100, 2.55, f"d = {d12:+,} ≥ 0: HSP 1 dominates,\nalthough HSP 2 scores more", ha="center", va="top",
        fontsize=7.2, color=GREEN)
d12b, d21b = d(80, 200, 105, 100), d(105, 100, 80, 200)
ax.text(100, 0.5, f"d = {d12b:+,} < 0: HSP 1 does not dominate.\nReversed, d = {d21b:+,} ≥ 0: HSP 2 dominates "
                  "HSP 1\n(the overlap is exactly half of HSP 1)", ha="center", va="top", fontsize=7.2, color=RED)
ax.text(-150, 4.35, "d = 4·s₁l₁ + 2·s₁l₂ − 2·s₂l₁ − 4·s₂l₂;  HSP 1 dominates when d ≥ 0", fontsize=7.6, color=INK,
        va="top")

# --- C: the boundary ----------------------------------------------------------------
ax = fig.add_subplot(gs[1, 1])
ax.set_title("C. The score HSP 1 needs, by length ratio", fontsize=9.5, loc="left", fontweight="bold")
r = np.logspace(np.log10(0.5), np.log10(8), 300)
need = (r + 2) / (2 * r + 1)
ax.fill_between(r, need, 1.6, color="#c6f6d5", alpha=0.7, lw=0)
ax.fill_between(r, 0.3, need, color="#edf2f7", lw=0)
ax.plot(r, need, color=INK, lw=1.4)
ax.axhline(0.5, color=GREY, lw=0.8, ls=(0, (3, 3)))
ax.text(7.6, 0.53, "limit ½", fontsize=6.6, color="#4a5568", ha="right")
ax.axhline(1, color=GREY, lw=0.6)
ax.axvline(1, color=GREY, lw=0.6)
for s2, c in [(95, GREEN), (105, RED)]:
    ax.plot([2], [80 / s2], "o", color=c, ms=6, zorder=5)
ax.text(2.15, 80 / 95 + 0.02, "B, top", fontsize=6.6, color=GREEN, va="bottom")
ax.text(2.15, 80 / 105 - 0.02, "B, bottom", fontsize=6.6, color=RED, va="top")
for rr, lab in [(0.5, "1.25"), (2, "0.8")]:
    ax.plot([rr], [(rr + 2) / (2 * rr + 1)], "s", color=INK, ms=3.5)
    ax.text(rr * 1.07, (rr + 2) / (2 * rr + 1) + 0.03, lab, fontsize=6.6, color=INK)
ax.text(3.2, 1.3, "HSP 1 dominates", fontsize=7.5, color=GREEN, ha="center")
ax.text(3.2, 0.38, "it does not", fontsize=7.5, color="#4a5568", ha="center")
ax.set_xscale("log")
ax.set_xticks([0.5, 1, 2, 4, 8])
ax.set_xticklabels(["½", "1", "2", "4", "8"])
ax.minorticks_off()
ax.set_xlim(0.5, 8)
ax.set_ylim(0.3, 1.6)
ax.set_xlabel("length ratio  l₁ / l₂", fontsize=7.5)
ax.set_ylabel("score ratio  s₁ / s₂  needed", fontsize=7.5)
ax.tick_params(labelsize=6.8)

fig.text(0.04, 0.012,
         "s₁/s₂ ≥ (r + 2)/(2r + 1), with r = l₁/l₂. At equal length the higher score wins; twice as long needs 80% of "
         "the other's score; half as long needs\n125%; shorter than half, it cannot cover half of HSP 2 at all. "
         "However long HSP 1 is, it needs more than half the other's score.\nExact ties go to the higher score, "
         "then a fixed order (subject, position).",
         fontsize=7.2, va="bottom", color="#2d3748")

here = os.path.dirname(os.path.abspath(__file__))
for ext in ("png", "svg"):
    fig.savefig(os.path.join(here, f"dominance_test.{ext}"), dpi=200)
