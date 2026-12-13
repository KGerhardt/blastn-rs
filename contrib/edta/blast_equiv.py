#!/usr/bin/env python3
"""Search-level equivalence: one batched blastn vs one blastn per query.

  blast_equiv.py perseq  BLASTN QUERIES.fa OUT.tsv JOBS [--raw] -- BLASTN-ARGS...
      One single-threaded process per query (JOBS at a time), as EDTA's per-sequence
      loops run them. Rows are written in query order; OUT.tsv.time gets
      "<query>\t<seconds>\t<exit status>" per query. --raw writes each query file
      as the bare sequence (no defline), as TE_purifier.pl's `echo -e "$seq"` does.
      An argument "{q}" in BLASTN-ARGS becomes the query file (-subject {q}: self-alignment).
  blast_equiv.py batch   BLASTN QUERIES.fa OUT.tsv THREADS -- BLASTN-ARGS...
      One process over every query, -num_threads THREADS.
  blast_equiv.py compare QUERIES.fa A.tsv B.tsv [--ignore-qseqid]
      Groups both outputs by query (A and B may be per-query or batched; in a batched
      file a query's rows must be contiguous and in query order) and reports, per query,
      whether the row lists are identical, in order. --ignore-qseqid compares from the
      second column on and maps rows to queries by position (for --raw per-query files,
      whose qseqid is Query_1): then A must be the batched file.
"""
import os, subprocess, sys, tempfile, time
from concurrent.futures import ThreadPoolExecutor


def read_fa(path):
    name, buf = None, []
    with open(path) as fh:
        for line in fh:
            if line.startswith('>'):
                if name is not None:
                    yield name, ''.join(buf)
                name, buf = line[1:].rstrip('\n'), []
            else:
                buf.append(line.strip())
    if name is not None:
        yield name, ''.join(buf)


def split_args(argv):
    i = argv.index('--')
    return argv[:i], argv[i + 1:]


def store_args(blastn, path):
    """blast-rs keeps a result file behind text output; send it to a temp path."""
    v = subprocess.run([blastn, '-version'], capture_output=True).stdout
    return ['-store', path] if b'blast_rs' in v else []


def perseq(argv):
    (blastn, qfa, out, jobs, *flags), bargs = split_args(argv)
    raw = '--raw' in flags
    recs = list(read_fa(qfa))
    tmp = tempfile.mkdtemp(prefix='perseq.', dir='/dev/shm' if os.path.isdir('/dev/shm') else None)
    rs = bool(store_args(blastn, 'x'))
    sa = lambda p: ['-store', p + '.parquet'] if rs else []

    def one(i):
        name, seq = recs[i]
        p = os.path.join(tmp, f"{i}.fa")
        with open(p, 'w') as fh:
            fh.write(f"{seq}\n" if raw else f">{name}\n{seq}\n")
        t = time.perf_counter()
        r = subprocess.run([blastn, '-query', p] + [p if a == '{q}' else a for a in bargs] + sa(p),
                           stdout=subprocess.PIPE, stderr=subprocess.DEVNULL)
        dt = time.perf_counter() - t
        os.unlink(p)
        if os.path.exists(p + '.parquet'):
            os.unlink(p + '.parquet')
        return r.stdout, dt, r.returncode

    with ThreadPoolExecutor(int(jobs)) as ex:
        res = list(ex.map(one, range(len(recs))))
    os.rmdir(tmp)
    with open(out, 'wb') as fh:
        for o, _, _ in res:
            fh.write(o)
    with open(out + '.time', 'w') as fh:
        for (name, _), (_, dt, rc) in zip(recs, res):
            fh.write(f"{name.split()[0]}\t{dt:.3f}\t{rc}\n")
    tot = sum(r[1] for r in res)
    print(f"perseq: {len(recs)} queries, sum of per-query times {tot:.1f} s, max {max(r[1] for r in res):.2f} s, "
          f"nonzero exits {sum(1 for r in res if r[2])}")


def batch(argv):
    (blastn, qfa, out, threads), bargs = split_args(argv)
    t = time.perf_counter()
    with open(out, 'wb') as fh:
        r = subprocess.run([blastn, '-query', qfa, '-num_threads', threads] + bargs
                           + store_args(blastn, out + '.parquet'), stdout=fh)
    if os.path.exists(out + '.parquet'):
        os.unlink(out + '.parquet')
    print(f"batch: exit {r.returncode}, {time.perf_counter() - t:.1f} s")
    sys.exit(r.returncode)


def groups(path, ids):
    """rows grouped by qseqid; also checks contiguity and query order."""
    g, order = {}, []
    with open(path) as fh:
        for line in fh:
            q = line.split('\t', 1)[0]
            if not order or order[-1] != q:
                if q in g:
                    raise SystemExit(f"{path}: rows of {q} are not contiguous")
                order.append(q); g[q] = []
            g[q].append(line)
    pos = {q: i for i, q in enumerate(ids)}
    unknown = [q for q in order if q not in pos]
    if unknown:
        raise SystemExit(f"{path}: qseqid not among the queries: {unknown[:3]}")
    if [pos[q] for q in order] != sorted(pos[q] for q in order):
        raise SystemExit(f"{path}: queries are not in input order")
    return g


def compare(argv):
    qfa, a, b, *flags = argv
    ids = [n.split()[0] for n, _ in read_fa(qfa)]
    if '--ignore-qseqid' in flags:
        ga = groups(a, ids)
        # B: per-query files concatenated, no usable qseqid: split by the .time file's
        # order and each query's row count is unknown, so compare the multiset per query
        # through the concatenation, in order.
        rows_b = [l.split('\t', 1)[1] for l in open(b)]
        rows_a = [l.split('\t', 1)[1] for q in ids for l in ga.get(q, [])]
        same = rows_a == rows_b
        print(f"compare(--ignore-qseqid): {len(ids)} queries, {len(ga)} with hits, rows {len(rows_a)} vs {len(rows_b)}: "
              f"{'IDENTICAL' if same else 'DIFFERENT'}")
        sys.exit(0 if same else 1)
    ga, gb = groups(a, ids), groups(b, ids)
    diff = [q for q in ids if ga.get(q, []) != gb.get(q, [])]
    nrows = sum(len(v) for v in ga.values())
    multi = sum(1 for v in ga.values() if len(v) > 1)
    print(f"compare: {len(ids)} queries, {len(ga)} with hits ({multi} with >1 row), {nrows} rows; "
          f"identical per query: {len(ids) - len(diff)}, different: {len(diff)}"
          + (f" e.g. {diff[:3]}" if diff else ""))
    sys.exit(1 if diff else 0)


if __name__ == '__main__':
    {'perseq': perseq, 'batch': batch, 'compare': compare}[sys.argv[1]](sys.argv[2:])
