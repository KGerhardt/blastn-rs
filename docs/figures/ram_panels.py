#!/usr/bin/env python3
"""Peak RAM, blast-rs vs stock blastn, threads mode, linear panels by job size
(stock peak RAM under 16 GB and over 16 GB; every core count in each), from the run table. Stock runs that ran out of
memory are drawn hollow at the RAM they reached when killed, with an arrow:
their true need is higher. Stock runs killed at their time limit have no RAM
and are not drawn.

    ram_panels.py run_table.txt out.png
"""
import re, sys
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

src, out = sys.argv[1], sys.argv[2]
NS = {16: ("#86b6ef", "o"), 32: ("#2a78d6", "s"), 64: ("#104281", "^")}
INK, MUTED, GRID = "#222", "#777", "#e6e6e6"


def gb(s):
    return float(s[:-1]) / 1024 if s.endswith("M") else float(s[:-1])


pts, skipped = [], []  # (wid, n, stock GB, blast-rs GB, stock OOM)
SKIP = ()
for line in (l for l in open(src) if not l.startswith(SKIP)):
    m = re.match(r"(w\d\d)\s+thr\s+(\d+)\s+\|\s+(\S+)\s+(\S+)\s+\|\s+(\S+)\s+(\S+)\s+\|", line)
    if not m:
        continue
    w, n, sw, sr, bw, br = m.groups()
    if bw == "OOM" or sr == "TIMEOUT":
        skipped.append(f"{w} {n}T")
        continue
    pts.append((w, int(n), gb(sr), gb(br), sw == "OOM"))

RANGES = [("A", 0, 16, "laptop or workstation"), ("B", 16, None, "node-sized")]
fig, axes = plt.subplots(1, 2, figsize=(11.5, 5.6), dpi=150)
for ax, (tag, lo, hi_r, what) in zip(axes, RANGES):
    sub = [p for p in pts if p[2] >= lo and (hi_r is None or p[2] < hi_r)]
    xhi = hi_r if hi_r is not None else max(p[2] for p in sub) * 1.15
    yhi = max([xhi] + [p[3] * 1.1 for p in sub])
    for f, lab in [(1, "same"), (0.5, "½"), (0.25, "¼")]:
        ax.plot([0, xhi], [0, xhi * f], color="#444" if f == 1 else "#aaa", lw=1.6 if f == 1 else 1,
                ls="-" if f == 1 else (0, (4, 3)), zorder=1)
        ax.text(xhi * 0.985, xhi * f * 0.985 if xhi * f < yhi else yhi * 0.97, lab, color=MUTED, fontsize=8,
                ha="right", va="top")
    below = 0
    for w, n, s, b, oom in sub:
        c, mk = NS[n]
        below += b < s
        if oom:
            ax.scatter([s], [b], s=70, marker=mk, facecolors="white", edgecolors=c, linewidths=2, zorder=3)
            ax.annotate("", xy=(s + (xhi - lo) * 0.1, b), xytext=(s + (xhi - lo) * 0.015, b),
                        arrowprops=dict(arrowstyle="->", color=c, lw=1.4), zorder=2)
            if s > (lo + xhi) / 2:  # far right: above the arrow (under it met the 16T labels)
                ax.text(s, b + yhi * 0.03, f"{w} {n}T: OOM at {s:.0f} GB", ha="center", va="bottom",
                        fontsize=7.5, color=INK)
            else:
                # w01 and w06 at 16T sit on one spot (killed near 30 GB, ~7 GB blast-rs): w01's label a line lower
                dy = -yhi * 0.03 if (w, n) == ("w01", 16) else 0
                ax.text(s + (xhi - lo) * 0.11, b + dy, f"{w} {n}T: OOM at {s:.0f} GB", ha="left", va="center",
                        fontsize=7.5, color=INK)
        else:
            ax.scatter([s], [b], s=60, marker=mk, color=c, edgecolors="white", linewidths=1.2, zorder=3)
    ax.set_xlim(lo, xhi); ax.set_ylim(0, yhi)
    rng = f"{lo}-{hi_r} GB" if hi_r is not None else f"over {lo} GB"
    ax.set_title(f"{tag}. stock needs {rng} ({what}):\nblast-rs uses less in {below} of {len(sub)}",
                 fontsize=10, color=INK)
    ax.set_xlabel("stock BLAST+ 2.17, peak RAM (GB)", color=INK)
    ax.grid(True, color=GRID, lw=0.8); ax.set_axisbelow(True)
    for sp in ("top", "right"):
        ax.spines[sp].set_visible(False)
handles = [plt.Line2D([], [], color=c, marker=mk, lw=0, markersize=7, label=f"N = {n} threads")
           for n, (c, mk) in NS.items()]
handles.append(plt.Line2D([], [], color=MUTED, marker="o", lw=0, markersize=7, markerfacecolor="white",
                          label="stock out of memory"))
fig.legend(handles=handles, loc="upper center", ncol=4, frameon=False, fontsize=10, bbox_to_anchor=(0.5, 0.995))
axes[0].set_ylabel("blast-rs, peak RAM (GB)", color=INK)
note = "Hollow: stock ran out of memory (drawn at the RAM it reached; it needed more)."
if skipped:
    note += f"  Not drawn (no RAM measured: stock timed out, or blast-rs OOM): {', '.join(skipped)}."
fig.text(0.01, 0.01, note, fontsize=8, color=MUTED)
fig.tight_layout(rect=(0, 0.08, 1, 0.95))
fig.savefig(out)
print(len(pts), "points; skipped", skipped)
