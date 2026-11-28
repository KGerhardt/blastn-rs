#!/usr/bin/env python3
"""Stock BLAST+ 2.17: disk partitions against threads on the same job, as
log2 fold change (threads / partitions: right of 0 = partitions better) of
wall time and peak RAM, one line per workload up the core counts. Runs where
either strategy failed (memory or time limit) are left out.

    stock_relative.py run_table.relabeled.txt out.png
"""
import math, re, sys
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
plt.rcParams.update({"font.size": 12, "axes.labelsize": 13, "xtick.labelsize": 12, "ytick.labelsize": 12})

src, out = sys.argv[1], sys.argv[2]
TASK = {"w01": "blastn", "w02": "dc-megablast", "w04": "blastn", "w05": "megablast", "w06": "megablast",
        "w07": "megablast", "w08": "megablast", "w09": "rmblastn", "w10": "megablast"}
COL = {"megablast": "#0f766e", "other": "#a3307a"}
INK, MUTED, GRID = "#222", "#777", "#e6e6e6"
NS = (16, 32, 64)


def mins(s):
    return None if s == "OOM" or s.startswith(">") else float(s.rstrip("m"))


def gb(s):
    if s in ("TIMEOUT", "OOM"):
        return None
    v = float(s[:-1]); return v / 1024 if s.endswith("M") else v


d = {}
for line in open(src):
    m = re.match(r"(w\d\d)\s+(thr|part)\s+(\d+)\s+\|\s+(\S+)\s+(\S+)\s+\|", line)
    if m:
        w, k, n, t, r = m.groups()
        d.setdefault((w, k), {})[int(n)] = (mins(t), gb(r))
wids = [w for w in sorted(TASK) if (w, "thr") in d and (w, "part") in d]

fig, axes = plt.subplots(1, 2, figsize=(12, 5.2), dpi=150, sharey=True)
for ax, idx, what in [(axes[0], 0, "Wall time"), (axes[1], 1, "RAM")]:
    tops = []
    for w in wids:
        c = COL["megablast" if TASK[w] == "megablast" else "other"]
        pts = []
        for n in NS:
            t, p = d[(w, "thr")].get(n), d[(w, "part")].get(n)
            if t and p and t[0] is not None and p[0] is not None and t[idx] and p[idx]:
                pts.append((math.log2(t[idx] / p[idx]), math.log2(n)))
        if not pts:
            continue
        ax.plot([x for x, _ in pts], [y for _, y in pts], color=c, lw=1.8, marker="o", ms=5, mec="white", mew=1,
                zorder=2, alpha=0.9)
        tops.append([pts[-1][0], pts[-1][1], w])
    # labels above each line's last point, nudged apart along x
    for y in {t[1] for t in tops}:
        row = sorted(t for t in tops if t[1] == y)
        xs = [t[0] for t in row]
        for i in range(1, len(xs)):
            xs[i] = max(xs[i], xs[i - 1] + 0.62)
        shift = (sum(t[0] for t in row) - sum(xs)) / len(xs)   # keep the group centred
        for t, x in zip(row, xs):
            ax.annotate(t[2], (t[0], y), xytext=(x + shift, y + 0.22), textcoords="data", fontsize=10.5,
                        color=INK, ha="center", va="bottom",
                        arrowprops=dict(arrowstyle="-", color="#bbb", lw=0.6, shrinkA=0, shrinkB=3))
    ax.axvline(0, color="#444", lw=1)
    ax.set_xlim(-3.2, 4.4)
    ax.set_xlabel("Log2 fold change", color=INK)
    lo, hi = ax.get_xlim(); ax.xaxis.set_label_coords(-lo / (hi - lo), -0.11)
    ax.text(0, 7.12, what, fontsize=14, color=INK, ha="center", va="bottom", clip_on=False)
    ax.text(-0.22, 6.78, "Threads better", fontsize=12, color="#444", ha="right")
    ax.text(0.22, 6.78, "Partitions better", fontsize=12, color="#444", ha="left")
    ax.grid(True, axis="x", color=GRID, lw=0.8); ax.set_axisbelow(True)
    for sp in ("top", "right"):
        ax.spines[sp].set_visible(False)
axes[0].set_yticks([math.log2(n) for n in NS]); axes[0].set_yticklabels([str(n) for n in NS])
axes[0].set_ylim(3.75, 6.95)
axes[0].set_ylabel("Cores", color=INK)
handles = [plt.Line2D([], [], color=COL["megablast"], lw=2, label="megablast"),
           plt.Line2D([], [], color=COL["other"], lw=2, label="blastn, dc-megablast, rmblastn")]
fig.legend(handles=handles, loc="lower center", ncol=2, frameon=False, fontsize=12)
fig.tight_layout(rect=(0, 0.06, 1, 1))
fig.savefig(out)
print(out)
