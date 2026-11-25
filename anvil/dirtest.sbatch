#!/bin/bash
#SBATCH --job-name=dirtest
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --time=0:20:00
#SBATCH --partition=shared
#SBATCH --account=bio250178
#SBATCH --output=/anvil/scratch/x-gerhardt/blastrs/work/dirtest/dirtest_%j.out
#SBATCH --error=/anvil/scratch/x-gerhardt/blastrs/work/dirtest/dirtest_%j.err
# RepeatMasker's search shape, three ways (w09's inputs: 36 Mb of gator in
# 60 kb slices, the EDTA library; RepeatMasker's settings WITHOUT
# -complexity_adjust, which scores by the query side's composition and so
# can't be compared across directions), blast-rs rmblastn, default mode,
# 16 threads, one job per run:
#   A  RepeatMasker's direction: genome slices = query, library = database
#   B  reversed: library = query, genome slices = database, 20p43g TRANSPOSED
#      (the matrix is asymmetric: rows = query = genome, columns = consensus)
#   W  RepeatMasker's direction with the slices joined back into whole
#      sequences (no 60 kb parceling: blast-rs splits long queries itself)
# The report maps every hit to genome coordinates and compares the runs:
# alignments in common, genome bases covered (a mask proxy), time, memory.
#
#   mkdir -p work/dirtest && for r in A B W; do sbatch --export=ALL,RUN=$r dirtest.sbatch; done
#   then: bash dirtest.sbatch report
set -u
BT_HOME=${BT_HOME:-/anvil/scratch/x-gerhardt/blastrs}
source "$BT_HOME/bt_env.sh"
W=${W:-$BT_HOME/work/dirtest}
D=$BT_DATA
# env Q, LIB, LIBDB: other inputs (the local check)
Q=${Q:-$D/q/gator_slices.36M.fa}; LIB=${LIB:-$D/fa/edta.fa}; LIBDB=${LIBDB:-$D/db/edta/edta}
RM_ARGS="-num_alignments 9999999 -gapopen 24 -gapextend 6 -mask_level 101 -word_size 8 -xdrop_ungap 450 -xdrop_gap_final 225 -xdrop_gap 112 -min_raw_gapped_score 225 -dust no -matrix 20p43g.matrix"
FMT='6 qseqid sseqid qstart qend sstart send score pident'
N=${N:-16}
RUN=${RUN:-report}; [[ ${1:-} == report ]] && RUN=report

run() { # NAME QUERY DB [BLASTMAT]
  local name=$1 q=$2 db=$3 mat=${4:-$BLASTMAT}
  echo "[$(date)] $name: -query $q -db $db (BLASTMAT $mat)"
  # shellcheck disable=SC2086
  BLASTMAT=$mat /usr/bin/time -v -o "$W/$name.time" "$BT_BRS_BIN/rmblastn" -query "$q" -db "$db" -outfmt "$FMT" \
    $RM_ARGS -num_threads "$N" -out "$W/$name.tsv" 2> "$W/$name.err"
  echo "  exit $?"
}

mkdir -p "$W"
case $RUN in
  A)
    head -2 "$BT_HOME/BUILD_INFO" | tee "$W/build_info.txt"
    run A "$Q" "$LIBDB" ;;
  B)
    # the transposed matrix, in its own BLASTMAT directory
    mkdir -p "$W/mat" "$W/db"
    python3 - "$BLASTMAT/20p43g.matrix" "$W/mat/20p43g.matrix" <<'PY'
import sys
lines = open(sys.argv[1]).read().split('\n')
head = [l for l in lines if l.startswith('#')]
rows = [l.split() for l in lines if l.strip() and not l.startswith('#')]
cols, m = rows[0], {r[0]: r[1:] for r in rows[1:]}
with open(sys.argv[2], 'w') as f:
    f.write('\n'.join(head) + '\n')
    f.write('    ' + '   '.join(cols) + '\n')
    for i, r in enumerate(cols):
        f.write(r + ' ' + ' '.join(f'{m[c][i]:>3}' for c in cols) + '\n')
PY
    /usr/bin/time -f "makeblastdb (slices) wall %e s" "$BT_BRS_BIN/makeblastdb" -dbtype nucl -in "$Q" -out "$W/db/slices" \
      -title slices > "$W/makeblastdb.log"
    run B "$LIB" "$W/db/slices" "$W/mat" ;;
  W)
    # the slices (name:start-end, contiguous, no overlap) joined back
    python3 - "$Q" "$W/whole.fa" <<'PY'
import sys
seqs, order, cur = {}, [], None
for line in open(sys.argv[1]):
    if line.startswith('>'):
        name, rng = line[1:].split()[0].rsplit(':', 1)
        start = int(rng.split('-')[0])
        if name not in seqs:
            seqs[name] = []; order.append(name)
        assert start == 1 + sum(len(s) for s in seqs[name]), (name, start)
        cur = seqs[name]
    else:
        cur.append(line.strip())
with open(sys.argv[2], 'w') as f:
    for n in order:
        s = ''.join(seqs[n])
        f.write(f'>{n}\n')
        for i in range(0, len(s), 60):
            f.write(s[i:i + 60] + '\n')
        print(f'whole: {n} {len(s)} bp', file=sys.stderr)
PY
    run W "$W/whole.fa" "$LIBDB" ;;
  report) ;;
  *) echo "RUN must be A, B or W" >&2; exit 2 ;;
esac
[[ $RUN != report ]] && exit 0

cat "$W/build_info.txt" 2>/dev/null
for x in A B W; do
  [[ -f $W/$x.time ]] || { echo "$x  not run yet"; continue; }
  printf '%s  wall %s  user %s s  maxrss %s kB  rows %s\n' "$x" \
    "$(awk -F': ' '/Elapsed/ {print $2}' "$W/$x.time")" "$(awk -F': ' '/User time/ {print $2}' "$W/$x.time")" \
    "$(awk -F': ' '/Maximum resident/ {print $2}' "$W/$x.time")" "$(wc -l < "$W/$x.tsv")"
done
python3 - "$W" <<'EOF'
import os, sys
from collections import defaultdict
W = sys.argv[1]
def gpos(name):
    # a slice "chr:start-end" -> (chr, offset); a whole sequence -> (name, 0)
    if ':' in name:
        n, rng = name.rsplit(':', 1)
        return n, int(rng.split('-')[0]) - 1
    return name, 0
# one alignment in genome coordinates: (chr, lo, hi, library seq, lo, hi, strand) -> score
def load(path, genome_is_query):
    hits = {}
    for line in open(path):
        q, s, qs, qe, ss, se, score, _ = line.rstrip('\n').split('\t')
        qs, qe, ss, se = int(qs), int(qe), int(ss), int(se)
        strand = '+' if ss <= se else '-'
        sl, sh = min(ss, se), max(ss, se)
        if genome_is_query:
            g, off = gpos(q); key = (g, qs + off, qe + off, s, sl, sh, strand)
        else:
            g, off = gpos(s); key = (g, sl + off, sh + off, q, qs, qe, strand)
        hits[key] = int(float(score))
    return hits
runs = {x: load(f'{W}/{x}.tsv', x != 'B') for x in 'ABW' if os.path.exists(f'{W}/{x}.time')}
def cover(hits):
    iv = defaultdict(list)
    for g, lo, hi, *_ in hits:
        iv[g].append((lo, hi))
    out = {}
    for g, v in iv.items():
        v.sort(); m = []
        for lo, hi in v:
            if m and lo <= m[-1][1] + 1:
                m[-1][1] = max(m[-1][1], hi)
            else:
                m.append([lo, hi])
        out[g] = m
    return out
def length(c):
    return sum(hi - lo + 1 for v in c.values() for lo, hi in v)
def inter(a, b):
    n = 0
    for g in a.keys() & b.keys():
        x, y, i, j = a[g], b[g], 0, 0
        while i < len(x) and j < len(y):
            lo, hi = max(x[i][0], y[j][0]), min(x[i][1], y[j][1])
            if lo <= hi:
                n += hi - lo + 1
            if x[i][1] < y[j][1]:
                i += 1
            else:
                j += 1
    return n
cov = {x: cover(h) for x, h in runs.items()}
for x, y in (('A', 'B'), ('A', 'W'), ('B', 'W')):
    if x not in runs or y not in runs:
        continue
    X, Y = runs[x], runs[y]
    c = X.keys() & Y.keys()
    print(f"== {x} vs {y}")
    print(f"  alignments: {x} {len(X)}  {y} {len(Y)}  in both {len(c)} ({100 * len(c) / max(len(X), 1):.2f}% of {x}, "
          f"{100 * len(c) / max(len(Y), 1):.2f}% of {y}), same score {sum(X[k] == Y[k] for k in c)}")
    for name, P, R in ((f"{x} only", X, Y), (f"{y} only", Y, X)):
        only = sorted(P[k] for k in P.keys() - R.keys())
        if only:
            print(f"  {name}: {len(only)} alignments, score median {only[len(only) // 2]}, max {only[-1]}")
    if (x, y) == ('A', 'W'):
        # the 60 kb cuts: alignments of the whole sequences that cross one,
        # and slice alignments that end on a slice edge (a cut piece)
        S = 60000
        cross = lambda k: (k[1] - 1) // S != (k[2] - 1) // S
        edge = lambda k: k[1] % S == 1 or k[2] % S == 0
        w_only, a_only = Y.keys() - X.keys(), X.keys() - Y.keys()
        print(f"  slice cuts: W alignments crossing a cut {sum(map(cross, Y))} "
              f"(of those only in W {sum(map(cross, w_only))}); "
              f"A-only alignments ending on a slice edge {sum(map(edge, a_only))} of {len(a_only)}; "
              f"W-only alignments not crossing a cut {sum(not cross(k) for k in w_only)}")
    lx, ly, b = length(cov[x]), length(cov[y]), inter(cov[x], cov[y])
    print(f"  genome bases covered: {x} {lx}  {y} {ly}  both {b}  {x} only {lx - b}  {y} only {ly - b}  "
          f"Jaccard {b / max(lx + ly - b, 1):.5f}")
EOF
