#!/usr/bin/env python3
"""seed_fm_query.py <corpus> <spec> <out.fa>: a gate query.

spec: <file>            a corpus query file as is (q/<file>)
      <file>:start:len[:amb]   the first record's bases [start, start+len);
                         with amb, every 41st base becomes an IUPAC code
                         (N R Y K M S W B D H V in turn)
"""
import sys

corpus, spec, out = sys.argv[1:4]
f = spec.split(':')
text = open(f'{corpus}/q/{f[0]}').read()
if len(f) == 1:
    open(out, 'w').write(text)
    sys.exit()
rec = text.split('>')[1]
seq = ''.join(rec.split('\n')[1:])
start, n = int(f[1]), int(f[2])
s = list(seq[start:start + n])
assert len(s) == n, 'source too short'
if len(f) > 3 and f[3] == 'amb':
    codes = 'NRYKMSWBDHV'
    for k, i in enumerate(range(20, n, 41)):
        s[i] = codes[k % len(codes)]
with open(out, 'w') as o:
    o.write(f'>{spec}\n')
    for i in range(0, n, 70):
        o.write(''.join(s[i:i + 70]) + '\n')
