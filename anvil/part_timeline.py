#!/usr/bin/env python3
"""Where a threads run's idle time goes, from its per-part timing lines
(BLAST_RS_TIMING=1 err.txt: `timing part K recs F+N bases B ... start S secs X by W`).

    python3 part_timeline.py RUN_DIR_OR_ERR_TXT [...]

Per run: parts in flight over the wall (10 slices; = threads busy on parts),
when the in-flight count first falls below T for good (the tail) and which
parts are still running then, the part-seconds distribution, the heaviest
parts, and the spread of seconds per kb (how unequal equal-sized parts are).
Lower bound on wall = max(part-seconds / T, longest part): if the longest
part is near the wall, one part sets it.
"""
import os
import re
import sys

PART = re.compile(r"^timing part (\d+) recs (\d+)\+(\d+) bases (\d+) .*?start ([\d.]+) secs ([\d.]+) by (\w+)")
PARTS = re.compile(r"^timing parts G (\d+) parts (\d+) .*?threads (\d+)")


def pct(xs, q):
    return xs[min(len(xs) - 1, int(q * len(xs)))]


def one(path):
    if os.path.isdir(path):
        path = os.path.join(path, "err.txt")
    parts, T = [], None
    for line in open(path, errors="replace"):
        m = PARTS.match(line)
        if m and int(m.group(2)) > 1:
            T = int(m.group(3))
        m = PART.match(line)
        if m:
            k, f, n, b, s, x, w = m.groups()
            parts.append((int(k), int(f), int(n), int(b), float(s), float(x), w))
    if not parts or not T:
        print(f"== {path}: no per-part lines / threads line")
        return
    parts = [p for p in parts if p[2] > 0]
    wall = max(p[4] + p[5] for p in parts)
    tot = sum(p[5] for p in parts)
    print(f"== {path}")
    print(f"threads {T}  parts {len(parts)}  wall(parts) {wall:.1f} s  part-seconds {tot:.0f}  "
          f"mean in flight {tot / wall:.1f} = {100 * tot / (T * wall):.0f}% of T")
    longest = max(p[5] for p in parts)
    print(f"lower bound wall max(sum/T {tot / T:.1f}, longest part {longest:.1f}) = {max(tot / T, longest):.1f} s")
    # in flight per slice
    ev = sorted([(p[4], 1) for p in parts] + [(p[4] + p[5], -1) for p in parts])
    nsl = 10
    acc = [0.0] * nsl
    for p in parts:   # each part's overlap with each slice (no float stepping)
        s0, s1 = p[4], p[4] + p[5]
        for i in range(nsl):
            lo, hi = i * wall / nsl, (i + 1) * wall / nsl
            if s1 > lo and s0 < hi:
                acc[i] += min(s1, hi) - max(s0, lo)
    cur, tail = 0, None
    for t, d in ev:   # the last time in flight falls below T for good
        cur += d
        if cur < T and tail is None:
            tail = t
        elif cur >= T:
            tail = None
    print("in flight per tenth of the wall: " + " ".join(f"{a / (wall / nsl):.1f}" for a in acc))
    if tail is not None:
        running = [p for p in parts if p[4] <= tail < p[4] + p[5]]
        lost = 0.0
        # thread-seconds idle after the tail starts
        cur, t0 = 0, 0.0
        for t, d in ev:
            if t0 >= tail:
                lost += (T - cur) * (t - t0)
            elif t > tail:
                lost += (T - cur) * (t - tail)
            cur += d
            t0 = t
        print(f"tail: below {T} in flight from {tail:.1f} s ({100 * tail / wall:.0f}% of wall) to {wall:.1f} s; "
              f"idle thread-seconds in it {lost:.0f} ({100 * lost / (T * wall):.0f}% of T x wall); "
              f"{len(running)} parts running at its start:")
        for p in sorted(running, key=lambda p: -(p[4] + p[5]))[:8]:
            print(f"   part {p[0]:5d} recs {p[2]:4d} bases {p[3]:8d} start {p[4]:8.1f} secs {p[5]:7.1f} ends {p[4] + p[5]:8.1f} by {p[6]}")
    xs = sorted(p[5] for p in parts)
    print(f"part secs: min {xs[0]:.1f} p50 {pct(xs, .5):.1f} p90 {pct(xs, .9):.1f} p99 {pct(xs, .99):.1f} max {xs[-1]:.1f}")
    spk = sorted(p[5] / max(1, p[3]) * 1000 for p in parts)
    print(f"secs per kb: p10 {pct(spk, .1):.3f} p50 {pct(spk, .5):.3f} p90 {pct(spk, .9):.3f} max {spk[-1]:.3f} "
          f"(max/p50 {spk[-1] / pct(spk, .5):.1f}x)")
    print("heaviest parts:")
    for p in sorted(parts, key=lambda p: -p[5])[:10]:
        print(f"   part {p[0]:5d} recs {p[1]}+{p[2]} bases {p[3]:8d} start {p[4]:8.1f} secs {p[5]:7.1f} by {p[6]}")
    late = sorted(parts, key=lambda p: -p[4])[:5]
    print("last parts to start: " + ", ".join(f"{p[0]}@{p[4]:.0f}s({p[5]:.0f}s)" for p in late))


for a in sys.argv[1:] or ["."]:
    one(a)
