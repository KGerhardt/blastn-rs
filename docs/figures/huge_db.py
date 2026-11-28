#!/usr/bin/env python3
"""Huge-database search on Anvil: wall time and peak RAM against database
size, stock blastn 2.17 vs blast-rs, 500 16S records (megablast), 16 threads,
32 GB budget (2 GB per thread). Every blast-rs output is byte-identical to
stock's. Numbers from the Anvil big-database runs.

    huge_db.py out.png [--linear]
"""
import sys
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

out = sys.argv[1]
loglog = "--linear" not in sys.argv[2:]   # wall time on log-log axes unless --linear
# database (.nsq GB), stock wall s, stock RSS GB, blast-rs wall s, blast-rs RSS GB, blast-rs build
ROWS = [
    ("nt_1", 3.0, 201.1, 3.19, 61.6, 3.62, "barrier"),
    ("nt_10", 30.0, 1383.8, 30.36, 699.1, 5.76, "barrier"),
    ("nt_50", 149.8, 2363.5, 30.80, 1216.3, 6.00, "barrier"),
    ("nt_100", 299.6, 2732.2, 30.93, 1328.0, 7.85, "free"),
    ("all of nt", 1242.1, 12558.0, 30.92, 3248.6, 9.32, "free"),
]
STOCK, BRS = "#8a9099", "#6a35c9"   # gray baseline, violet: unused by the other figures
INK, MUTED, GRID = "#222", "#777", "#e6e6e6"
BUDGET = 32.0

x = [r[1] for r in ROWS]
fig, (a1, a2) = plt.subplots(1, 2, figsize=(12.5, 5.0), dpi=150)

# wall time
a1.plot(x, [r[2] / 3600 for r in ROWS], color=STOCK, lw=2, marker="s", ms=8, mec="white", mew=1.2,
        label="stock BLAST+ 2.17", zorder=3)
a1.plot(x, [r[4] / 3600 for r in ROWS], color=BRS, lw=2, marker="o", ms=8, mec="white", mew=1.2,
        label="blast-rs", zorder=3)
a1.set_ylabel("wall time (hours)", color=INK)

# peak RAM
a2.plot(x, [r[3] for r in ROWS], color=STOCK, lw=2, marker="s", ms=8, mec="white", mew=1.2, zorder=3)
a2.plot(x, [r[5] for r in ROWS], color=BRS, lw=2, marker="o", ms=8, mec="white", mew=1.2, zorder=3)
a2.axhline(BUDGET, color="#444", lw=1, ls=(0, (4, 3)), zorder=1)
a2.text(x[0], BUDGET + 0.8, "job memory: 32 GB (2 GB x 16 threads)", fontsize=8.5, color=MUTED, va="bottom")
a2.set_ylim(0, 40)
a2.set_ylabel("peak RAM (GB)", color=INK)

for ax in (a1, a2):
    ax.set_xscale("log")
    ax.set_xticks(x)
    ax.set_xticklabels([f"{r[0]}\n{r[1]:,.0f} GB" for r in ROWS], fontsize=8.5)
    ax.minorticks_off()
    ax.set_xlim(x[0] / 1.4, x[-1] * 1.4)
    ax.grid(True, axis="y", color=GRID, lw=0.8); ax.set_axisbelow(True)
    for sp in ("top", "right"):
        ax.spines[sp].set_visible(False)
if loglog:
    a1.set_yscale("log")
    ticks = [0.02, 0.05, 0.1, 0.25, 0.5, 1, 2, 4]
    a1.set_yticks(ticks); a1.set_yticklabels([f"{t:g}" for t in ticks]); a1.minorticks_off()
    a1.set_ylim(0.012, 5)
else:
    a1.set_ylim(0, None)

a1.legend(loc="upper left", frameon=False, fontsize=9, bbox_to_anchor=(0.0, 1.0))
fig.suptitle("BLAST+ vs blast-rs on large search databases", fontsize=12, color=INK, x=0.01, ha="left")
fig.tight_layout(rect=(0, 0, 1, 0.95))
fig.savefig(out)
print(out)
