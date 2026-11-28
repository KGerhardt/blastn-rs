#!/usr/bin/env python3
"""Wall time by strategy, one row per workload on a shared x axis (stock
threads, stock partitions, blast-rs partitions, blast-rs threads) and a
shared core-count legend. Each row has its own y scale, ticked at its
minimum, middle and maximum. Failed runs (memory or time limit) are left out.

    strategy_stack.py run_table.relabeled.txt out.png
"""
import re, sys
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
plt.rcParams.update({"font.size": 13, "xtick.labelsize": 13, "ytick.labelsize": 12})

src, out = sys.argv[1], sys.argv[2]
LABEL = {
    "w01": ("blastn", "8,301 TEs, 16.9 Mb", "alligator genome, 2.35 Gb"),
    "w02": ("dc-megablast", "8,301 TEs, 16.9 Mb", "zebra finch genome, 1.06 Gb"),
    "w03": ("blastn-short", "10k probes, 33 bp", "alligator genome, 2.35 Gb"),
    "w04": ("blastn", "20k 16S records, 29 Mb", "NCBI 16S, 40 Mb"),
    "w05": ("megablast", "4M RNA-seq reads, 75 bp", "alligator genome, 2.35 Gb"),
    "w06": ("megablast", "10M RNA-seq reads, 75 bp", "alligator genome, 2.35 Gb"),
    "w07": ("megablast", "4M WGS reads, 150 bp", "A. thaliana genome, 120 Mb"),
    "w08": ("megablast", "100M NovaSeq reads, 150 bp", "E. coli genome, 4.6 Mb"),
    "w09": ("rmblastn", "600 genome slices, 60 kb", "EDTA TE library, 16.9 Mb"),
    "w10": ("megablast", "10k HiFi reads, 22 kb", "alligator genome, 2.35 Gb"),
}
STRAT = ["Stock\nthreads", "Stock\nparts", "blast-rs\nparts", "blast-rs\nthreads"]
NS = {16: ("#86b6ef", "o"), 32: ("#2a78d6", "s"), 64: ("#104281", "^")}
INK, MUTED, GRID = "#222", "#777", "#e6e6e6"

data = {}   # data[w][n] = [st, sp, bp, bt] minutes, None = failed or not run
for line in open(src):
    m = re.match(r"(w\d\d)\s+(thr|part)\s+(\d+)\s+\|\s+(\S+)\s+\S+\s+\|\s+(\S+)\s+\S+", line)
    if not m:
        continue
    w, kind, n, st, br = m.groups()
    v = lambda s: None if s == "OOM" or s.startswith(">") else float(s.rstrip("m"))
    row = data.setdefault(w, {}).setdefault(int(n), [None] * 4)
    if kind == "thr":
        row[0], row[3] = v(st), v(br)
    else:
        row[1], row[2] = v(st), v(br)
ws = [w for w in LABEL if w in data]


def fmt(x):
    return f"{x:.0f}" if x >= 10 else f"{x:.1f}" if x >= 1 else f"{x:.2f}"


fig, grid = plt.subplots(len(ws), 2, figsize=(11.8, 1.2 * len(ws) + 1.6), dpi=150, sharex="col",
                         gridspec_kw={"width_ratios": [1, 0.92], "wspace": 0.78})
axes, effs = grid[:, 0], grid[:, 1]
EFF = {(16, 32): ("#2a78d6", "16 → 32"), (32, 64): ("#104281", "32 → 64")}
for ax, ex, w in zip(axes, effs, ws):
    vals = [x for r in data[w].values() for x in r if x is not None]
    lo, hi = min(vals), max(vals)
    ax.axvspan(1.5, 3.5, color="#f2f5fa", zorder=0)
    for n, (c, mk) in NS.items():
        r = data[w].get(n)
        if not r:
            continue
        seg = []
        for i, x in enumerate(r + [None]):
            if x is not None:
                seg.append((i, x)); continue
            if seg:
                xs, ys = zip(*seg)
                ax.plot(xs, ys, color=c, lw=2, zorder=2)
                ax.scatter(xs, ys, s=34, color=c, marker=mk, edgecolors="white", linewidths=1.2, zorder=3)
            seg = []
    pad = (hi - lo) * 0.12
    ax.set_ylim(lo - pad, hi + pad)
    ax.set_yticks([lo, (lo + hi) / 2, hi])
    ax.set_yticklabels([fmt(lo), fmt((lo + hi) / 2), fmt(hi)])
    ax.grid(True, axis="y", color=GRID, lw=0.8); ax.set_axisbelow(True)
    # scaling efficiency on doubling the cores: wall(a) / (2 x wall(b)); 1 = linear
    ex.axvspan(1.5, 3.5, color="#f2f5fa", zorder=0)
    for k, ((a, b), (c, _)) in enumerate(EFF.items()):
        for i in range(4):
            ra, rb = data[w].get(a), data[w].get(b)
            if not ra or not rb or ra[i] is None or rb[i] is None:
                # a run failed (memory or time limit): no comparison
                ex.plot(i + (k - 0.5) * 0.36, 0.06, marker="x", color=c, markersize=7, mew=2, zorder=3, clip_on=False)
                continue
            e = ra[i] / (2 * rb[i])
            x = i + (k - 0.5) * 0.36
            ex.bar(x, min(e, 1), width=0.34, color=c, zorder=2, edgecolor="white", linewidth=1)
            if e > 1:
                ex.plot(x, 1.0, marker="^", color=c, markersize=5, clip_on=False, zorder=3)
    ex.set_ylim(0, 1); ex.set_yticks([0, 0.5, 1]); ex.set_yticklabels(["0", "0.5", "1"])
    ex.grid(True, axis="y", color=GRID, lw=0.8); ex.set_axisbelow(True)
    task, q, t = LABEL[w]
    ax.text(1.05, 0.5, f"{w} - {task}\n{q}\n{t}", transform=ax.transAxes, ha="left", va="center", fontsize=12,
            color=INK, linespacing=1.2)
    for sp in ("top", "right"):
        ax.spines[sp].set_visible(False)
    for sp in ("top", "left"):
        ex.spines[sp].set_visible(False)
    ex.yaxis.tick_right()
for a_ in (axes[-1], effs[-1]):
    a_.set_xticks(range(4)); a_.set_xticklabels(STRAT)
    a_.set_xlim(-0.45, 3.45)
fig.text(0.012, 0.5, "Wall time (min)", rotation=90, va="center", fontsize=14, color=INK)
fig.subplots_adjust(left=0.075, right=0.91, bottom=0.075, top=0.95, hspace=0.3)
pa, pe = axes[0].get_position(), effs[0].get_position()
handles = [plt.Line2D([], [], color=c, marker=mk, lw=2, markersize=7, label=f"{n} cores") for n, (c, mk) in NS.items()]
fig.legend(handles=handles, loc="upper center", ncol=3, frameon=False, fontsize=13,
           bbox_to_anchor=((pa.x0 + pa.x1) / 2, 1.0), handlelength=1.6, columnspacing=1.0)
bars = [plt.Rectangle((0, 0), 1, 1, color=c, label=lab) for c, lab in EFF.values()]
bars.append(plt.Line2D([], [], color=MUTED, marker="x", lw=0, markersize=7, mew=2, label="failed"))
fig.legend(handles=bars, loc="upper center", ncol=3, frameon=False, fontsize=13,
           bbox_to_anchor=((pe.x0 + pe.x1) / 2, 1.0), handlelength=1.2, columnspacing=1.0)
fig.text(pe.x1 + 0.055, 0.5, "Scaling efficiency", rotation=270, va="center", ha="center", fontsize=14, color=INK)
fig.savefig(out)
print(out)
