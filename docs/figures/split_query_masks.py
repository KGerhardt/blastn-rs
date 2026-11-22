"""Schematic (docs/blast_bugs.md 1.5, 1.6): how BLAST cuts a split query's
masks to each chunk. `python3 docs/figures/split_query_masks.py`
regenerates split_query_masks.png and .svg next to this script.

A: TMaskedQueryRegions::RestrictToSeqInt reads the chunk's inclusive end as
exclusive and writes the clipped exclusive end back as inclusive, so each
mask ending inside the chunk grows by one base.
B: with -query_loc, masks (record coordinates) are cut to the chunk's
interval without the -query_loc offset (s_SetSplitQuerySeqInterval(..., 0,
...)), so each chunk loses the masks over its last `from` bases.
"""
import os

import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle

GREY, BLUE, RED, INK, ORANGE = "#9aa3ad", "#2b6cb0", "#c53030", "#1a202c", "#dd6b20"

fig, (ax1, ax2) = plt.subplots(2, 1, figsize=(8, 7.4), gridspec_kw={"height_ratios": [0.8, 1.15]})
fig.subplots_adjust(left=0.03, right=0.97, top=0.95, bottom=0.10, hspace=0.45)

# --- A: off by one ----------------------------------------------------------------
ax = ax1
ax.set_title("A. Masks grow by one base when cut to a chunk", fontsize=9.5, loc="left", fontweight="bold")
N = 20
ax.set_xlim(-6.5, N + 0.5)
ax.set_ylim(-0.6, 3.6)
ax.axis("off")
masks = [(3, 8), (9, 14)]  # half-open: bases 3-7 and 9-13, base 8 unmasked between them
rows = [
    (2.4, "the masker found", [(b, e, BLUE) for b, e in masks], []),
    (1.2, "BLAST, after the cut", [(b, e + 1, BLUE) for b, e in masks], [e for _, e in masks]),
    (0.0, "blast-rs", [(b, e, BLUE) for b, e in masks], []),
]
for y, label, ivs, grown in rows:
    ax.text(-0.6, y + 0.4, label, ha="right", va="center", fontsize=7.5, color=INK)
    for i in range(N):
        masked = any(b <= i < e for b, e, _ in ivs)
        color = RED if i in grown else (BLUE if masked else "#edf2f7")
        ax.add_patch(Rectangle((i, y), 0.92, 0.8, facecolor=color, edgecolor="white"))
    for b, e, _ in ivs:
        ax.add_patch(Rectangle((b, y - 0.04), e - b - 0.08, 0.88, fill=False, edgecolor=INK, lw=1.1))
for i in range(N):
    ax.text(i + 0.46, -0.32, str(i), ha="center", va="center", fontsize=6, color="#718096")
ax.text(8.46, 3.32, "1 unmasked base", ha="center", fontsize=6.8, color="#4a5568")
ax.text(N + 0.3, 1.6, "", fontsize=6.8)
ax.text(0.0, -0.04, 
         "Each mask ending inside the chunk gains one base (red). Two masks one base apart now touch but stay "
         "two intervals (outlined),\nwhich leaves an empty segment between them in the lookup table. 13 of 17 "
         "split-query test cases differ.",
         fontsize=7.3, va="top", color="#2d3748", transform=ax.transAxes)

# --- B: -query_loc ----------------------------------------------------------------
ax = ax2
ax.set_title("B. With -query_loc, each chunk loses the masks over its last `from` bases", fontsize=9.5,
             loc="left", fontweight="bold")
L, FROM = 1000, 300
ax.set_xlim(-170, L + 20)
ax.set_ylim(-1.0, 4.2)
ax.axis("off")


def bar(y, b, e, color, h=0.5, **kw):
    ax.add_patch(Rectangle((b, y), e - b, h, facecolor=color, edgecolor="none", **kw))


def label(y, text):
    ax.text(-12, y + 0.25, text, ha="right", va="center", fontsize=7.5, color=INK)


# record and -query_loc
label(3.3, "query record")
bar(3.3, 0, L, "#edf2f7")
bar(3.3, FROM, L, "#cbd5e0")
ax.text(FROM + 6, 3.95, "-query_loc 301-1000 (from = 300)", fontsize=6.8, color="#4a5568")
for b, e in [(120, 150), (330, 350), (450, 480), (600, 640), (680, 695)]:
    bar(3.3, b, e, BLUE)
ax.text(L + 5, 3.55, "masks", fontsize=6.8, color=BLUE, va="center")

# the chunk: searched positions 0-400 = record 300-700
label(2.2, "chunk 1 (should be)")
bar(2.2, FROM, FROM + 400, "#c6f6d5")
ax.text(FROM + 200, 2.45, "searched bases 0-400 = record 300-700", fontsize=6.6, ha="center", va="center",
        color="#22543d")
label(1.2, "BLAST cuts to")
bar(1.2, 0, 400, "#fed7d7")
ax.text(200, 1.45, "record 0-400: the offset is missing", fontsize=6.6, ha="center", va="center", color=RED)

label(0.0, "chunk 1's masks")
bar(0.0, FROM, FROM + 400, "#edf2f7")
bar(0.0, 330, 350, BLUE)
for b, e in [(450, 480), (600, 640), (680, 695)]:
    bar(0.0, b, e, RED)
ax.plot([400, 400], [-0.15, 2.75], ls=(0, (3, 3)), color="#718096", lw=0.8)
ax.annotate("", (700, -0.35), (400, -0.35), arrowprops=dict(arrowstyle="<->", color=RED, lw=1))
ax.text(550, -0.85, "the chunk's last 300 (= from) bases: masks lost (red)", fontsize=6.8, ha="center",
        color=RED)
fig.text(0.03, 0.012,
         "The masks are kept in the record's coordinates, but cut to the chunk's interval in searched coordinates. "
         "DUST is rerun per chunk,\nso its masks come back; lower-case (-lcase_masking) and other stored masks there "
         "are lost. In one test case, 12,846 seeds survive under\nBLAST's masks against 7,622 under the correct "
         "ones. blast-rs cuts every mask in one coordinate system.",
         fontsize=7.3, va="bottom", color="#2d3748")

here = os.path.dirname(os.path.abspath(__file__))
for ext in ("png", "svg"):
    fig.savefig(os.path.join(here, f"split_query_masks.{ext}"), dpi=200)
