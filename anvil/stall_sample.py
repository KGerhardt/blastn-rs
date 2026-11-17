#!/usr/bin/env python3
"""Per-thread state sampler for one process (stall_diag.sh).

    stall_sample.py PID OUT_PREFIX [INTERVAL_S]

Every INTERVAL_S (default 0.5) reads /proc/PID/task/*/{stat,wchan,syscall}
until the process exits, then writes:

  OUT_PREFIX.samples.tsv  one line per sample: t, threads, R, S, D, futex,
                          other blocked, top 3 blocked (state:syscall:wchan)
  OUT_PREFIX.summary.txt  thread-sample shares by class over the whole run,
                          the blocked (state, syscall, wchan) kinds ranked,
                          and per-thread CPU seconds (busy spread)

Classes: run (state R), futex (blocked in syscall 202: a lock, condvar,
channel or park), D (uninterruptible: page faults on mmap_sem, I/O), other
(sleeping in another syscall: read, write, poll, ...). A sleeping thread
inside a page fault shows syscall -1 (or "running") with state D.
Standard library only.
"""
import collections
import os
import sys
import time

FUTEX = "202"
CLK = os.sysconf("SC_CLK_TCK")


def read(p):
    try:
        with open(p) as f:
            return f.read().strip()
    except OSError:
        return None


def sample(pid):
    base = f"/proc/{pid}/task"
    try:
        tids = os.listdir(base)
    except OSError:
        return None
    out = []
    for tid in tids:
        st = read(f"{base}/{tid}/stat")
        if st is None:
            continue
        rest = st[st.rfind(")") + 2:].split()
        state, ut, stime = rest[0], int(rest[11]), int(rest[12])
        comm = st[st.find("(") + 1:st.rfind(")")]
        wchan = read(f"{base}/{tid}/wchan") or "?"
        sc = read(f"{base}/{tid}/syscall") or "?"
        out.append((tid, comm, state, (sc.split() or ["?"])[0], wchan, ut + stime))
    return out


def klass(state, sc, wchan):
    if state == "R":
        return "run"
    if state == "D":
        return "D"
    if sc == FUTEX or (sc == "?" and "futex" in wchan):   # syscall unreadable: ptrace_scope > 0
        return "futex"
    return "other"


def main():
    pid = int(sys.argv[1])
    pre = sys.argv[2]
    dt = float(sys.argv[3]) if len(sys.argv) > 3 else 0.5
    t0 = time.time()
    shares = collections.Counter()
    kinds = collections.Counter()
    cpu = {}
    n = 0
    with open(pre + ".samples.tsv", "w") as f:
        f.write("t\tthreads\trun\tS\tD\tfutex\tother\ttop_blocked\n")
        while True:
            s = sample(pid)
            if not s:
                break
            n += 1
            c = collections.Counter()
            k = collections.Counter()
            st = collections.Counter(x[2] for x in s)
            for tid, comm, state, sc, wchan, ticks in s:
                cl = klass(state, sc, wchan)
                c[cl] += 1
                if cl != "run":
                    k[f"{state}:{sc}:{wchan}"] += 1
                cpu[tid] = (comm, ticks)
            shares.update(c)
            kinds.update(k)
            top = " ".join(f"{a}={b}" for a, b in k.most_common(3))
            f.write(f"{time.time() - t0:.1f}\t{len(s)}\t{c['run']}\t{st['S']}\t{c['D']}\t{c['futex']}\t{c['other']}\t{top}\n")
            f.flush()
            time.sleep(dt)
    tot = sum(shares.values()) or 1
    with open(pre + ".summary.txt", "w") as f:
        f.write(f"samples {n} interval {dt} s, thread-samples {tot}\n")
        for cl in ("run", "futex", "D", "other"):
            f.write(f"  {cl:6s} {100 * shares[cl] / tot:6.1f}%\n")
        f.write("blocked kinds (state:syscall:wchan), share of all thread-samples:\n")
        for a, b in kinds.most_common(15):
            f.write(f"  {100 * b / tot:6.2f}%  {a}\n")
        v = sorted((t / CLK, comm) for comm, t in cpu.values())
        if v:
            secs = [x[0] for x in v]
            f.write(f"per-thread CPU s (last sample): threads {len(v)} min {secs[0]:.1f} "
                    f"median {secs[len(v) // 2]:.1f} max {secs[-1]:.1f} sum {sum(secs):.1f}\n")
            names = collections.Counter(comm for _, comm in v)
            f.write("  thread names: " + ", ".join(f"{a} x{b}" for a, b in names.most_common(5)) + "\n")
            f.write("  lowest: " + ", ".join(f"{c}:{s:.0f}" for s, c in v[:5]) + "\n")


if __name__ == "__main__":
    main()
