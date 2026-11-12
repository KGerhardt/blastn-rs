#!/usr/bin/env python3
"""M1 database-layer gate: blast-rs's SeqDb against BLAST, case by case.

    python3 -I tests/gates/db.py [--ids] [--seqs] [--filter REGEX]

For each case (a -db string, a working directory and an optional $BLASTDB),
BLAST's view comes from stock blastdbcmd (-info: title, sequence count,
total length, longest sequence, version, volumes; -entry all with --seqs:
OID, length and sequence of every searched OID) and from the instrumented
blastn (blastn.digest: the D line of totals the search reads, see
instrument_dbtotals.py) and the K lines of subject chunks
(instrument_chunks.py). With --ids, also one line per definition line of
every searched OID: taxid, the preferred Seq-id (FASTA form and bare),
the gi and the stored title (blastdbcmd -outfmt '%o %T %i %a %g %t'). blast-rs's view comes from `dbcheck`. A case
passes when every field agrees, or when both refuse the database.

Fixtures (alias files, symlinked volumes) are written to
<corpus>/db_alias, and cover docs/spec/seqdb_semantics.md's edge cases.
"""
import os
import re
import subprocess
import sys

HOME = os.path.expanduser('~')
C = os.environ.get('CORPUS', f'{HOME}/rmfast-work/blastn-corpus')
BIN = f'{HOME}/rmfast-work/tools/ncbi-blast-2.17.0/ncbi-blast-2.17.0+/bin'
DIGEST = f'{HOME}/rmfast-work/tools/rmblast-src/blastn.digest'
DBCHECK = os.environ.get('DBCHECK', f'{HOME}/rmfast-work/build/blast_rs-target/release/dbcheck')
SCRATCH = os.environ.get('SCRATCH', os.path.expanduser('~/rmfast-work/scratch/db_gate'))
A = f'{C}/db_alias'
DB = f'{C}/db'
M1 = f'{C}/db_m1'
seqs = '--seqs' in sys.argv
ids = '--ids' in sys.argv
filt = re.compile(sys.argv[sys.argv.index('--filter') + 1]) if '--filter' in sys.argv else None


def write(path, text):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path, 'w', newline='') as f:
        f.write(text)


def link_volume(src_base, dst_base, exts=('nin', 'nsq', 'nhr', 'ndb', 'nos', 'not', 'ntf', 'nto', 'njs')):
    for e in exts:
        s, d = f'{src_base}.{e}', f'{dst_base}.{e}'
        if not os.path.exists(s):
            continue
        if os.path.islink(d) and os.readlink(d) != s:
            os.unlink(d)  # a fixture from an earlier layout
        if not os.path.lexists(d):
            os.makedirs(os.path.dirname(d), exist_ok=True)
            os.symlink(s, d)


def fixtures():
    write(f'{A}/two.nal', f'TITLE two dbs\nDBLIST {DB}/viral {DB}/bact3\n')
    write(f'{A}/rel.nal', 'DBLIST ../db/viral ../db_m1/adv\n')                 # relative to the alias
    write(f'{A}/counts.nal', f'DBLIST {DB}/viral\nNSEQ 5\nLENGTH 1000\n')
    write(f'{A}/stats.nal', f'DBLIST {DB}/viral\nSTATS_NSEQ 100\nSTATS_TOTLEN 5000000\n')
    write(f'{A}/nested_sum.nal', f'DBLIST counts {DB}/bact3\n')                # inner override + sibling
    write(f'{A}/nested_over.nal', 'DBLIST counts stats\nNSEQ 9\n')            # outer override
    write(f'{A}/stats_mix.nal', f'DBLIST stats {DB}/bact3\n')                 # stats from one branch only
    write(f'{A}/range.nal', f'DBLIST {DB}/viral\nFIRST_OID 3\nLAST_OID 10\n')
    write(f'{A}/range_multi.nal', f'DBLIST {DB}/bact3 range\n')               # a range in a sub-alias
    write(f'{A}/syntax.nal', '# comment\r\n  # indented comment\r\nTITLE\tfirst\r\nTITLE  \tsecond  title\t\r\n'
                             f'DBLIST {DB}/viral\r\nUNKNOWN_KEY x\r\n')
    write(f'{A}/notitle.nal', f'TITLE\nDBLIST {DB}/viral\n')
    write(f'{A}/empty_list.nal', 'DBLIST\n')
    write(f'{A}/missing.nal', 'DBLIST no_such_volume\n')
    write(f'{A}/mixed.nal', f'DBLIST {DB}/viral {M1}/viral_v4\n')             # v4 + v5
    write(f'{A}/loop_a.nal', 'DBLIST loop_b\n')
    write(f'{A}/loop_b.nal', 'DBLIST loop_a\n')
    write(f'{A}/gilist.nal', f'DBLIST {DB}/viral\nGILIST x.gil\n')            # not supported
    # symlinked volumes are version 4 (no LMDB: a version-5 .nin names its
    # .ndb, so it can't be renamed)
    v4v, v4b = f'{M1}/viral_v4', f'{M1}/bact3_v4'
    # an alias that names itself: the volume beside it
    link_volume(v4v, f'{A}/self/zeta')
    write(f'{A}/self/zeta.nal', 'TITLE zeta alias\nDBLIST zeta\n')
    # alias and volume of the same name in one directory: the alias wins
    link_volume(v4b, f'{A}/both/both')
    write(f'{A}/both/both.nal', f'DBLIST {v4v}\n')
    # a working directory holding a volume named like one in an alias
    link_volume(v4v, f'{A}/cwd_hijack/bact3')
    write(f'{A}/cwd_hijack/sub/uses_bact3.nal', 'DBLIST bact3\n')
    link_volume(v4b, f'{A}/cwd_hijack/sub/bact3')
    # a directory with a space; volumes in $BLASTDB
    link_volume(v4v, f'{A}/with space/vsp')
    link_volume(v4v, f'{A}/blastdb_dir/inpath')
    write(f'{A}/blastdb_dir/inpath_alias.nal', 'DBLIST inpath\nTITLE via BLASTDB\n')
    # version 5 under its own name: without its LMDB, and with only the
    # files SeqDB needs
    link_volume(f'{DB}/viral', f'{A}/no_ndb/viral', exts=('nin', 'nsq', 'nhr'))
    link_volume(f'{DB}/viral', f'{A}/min_files/viral', exts=('nin', 'nsq', 'nhr', 'ndb'))

# (label, -db string, working directory, $BLASTDB or None)
CASES = [
    ('single', f'{DB}/viral', None, None),
    ('multivolume', f'{DB}/bact_mv', None, None),
    ('one_volume_of_mv', f'{DB}/bact_mv.01', None, None),
    ('parse_seqids', f'{DB}/viral_ps', None, None),
    ('mv_parse_seqids', f'{M1}/bact_mv_ps', None, None),
    ('v4', f'{M1}/viral_v4', None, None),
    ('adversarial', f'{M1}/adv', None, None),
    ('longid', f'{M1}/longid', None, None),
    ('ids_ps', f'{M1}/ids_ps', None, None),
    ('ids2_ps', f'{M1}/ids2_ps', None, None),
    ('empty_title', f'{M1}/empty_title', None, None),
    ('16S', f'{C}/db16S/16S_ribosomal_RNA', None, None),
    ('two_names', f'{DB}/viral {DB}/bact3', None, None),
    ('two_names_reversed', f'{DB}/bact3 {DB}/viral', None, None),
    ('duplicate_volume', f'{DB}/viral {DB}/viral', None, None),
    ('duplicate_alias', f'{DB}/bact_mv {DB}/bact_mv', None, None),
    ('alias_and_its_volume', f'{DB}/bact_mv {DB}/bact_mv.00', None, None),
    ('spaces_around', f'  {DB}/viral   {DB}/bact3  ', None, None),
    ('relative_cwd', 'viral', DB, None),
    ('dot_slash', './viral', DB, None),
    ('with_extension', f'{DB}/viral.nin', None, None),
    ('missing', f'{DB}/nothing_here', None, None),
    ('alias_two', f'{A}/two', None, None),
    ('alias_relative', f'{A}/rel', None, None),
    ('alias_counts', f'{A}/counts', None, None),
    ('alias_stats', f'{A}/stats', None, None),
    ('alias_nested_sum', f'{A}/nested_sum', None, None),
    ('alias_nested_override', f'{A}/nested_over', None, None),
    ('alias_stats_mix', f'{A}/stats_mix', None, None),
    ('alias_range', f'{A}/range', None, None),
    ('alias_range_multi', f'{A}/range_multi', None, None),
    ('alias_syntax', f'{A}/syntax', None, None),
    ('alias_empty_title', f'{A}/notitle', None, None),
    ('alias_empty_dblist', f'{A}/empty_list', None, None),
    ('alias_missing_volume', f'{A}/missing', None, None),
    ('alias_mixed_versions', f'{A}/mixed', None, None),
    ('alias_loop', f'{A}/loop_a', None, None),
    ('alias_self', f'{A}/self/zeta', None, None),
    ('alias_beats_volume', f'{A}/both/both', None, None),
    ('cwd_hijack', 'sub/uses_bact3', f'{A}/cwd_hijack', None),
    ('cwd_hijack_abs', f'{A}/cwd_hijack/sub/uses_bact3', f'{A}/cwd_hijack', None),
    ('quoted_space', f'"{A}/with space/vsp" {M1}/bact3_v4', None, None),
    ('blastdb_env', 'inpath', None, f'{A}/blastdb_dir'),
    ('blastdb_env_alias', 'inpath_alias', None, f'{A}/blastdb_dir'),
    ('blastdb_env_multi', 'inpath', None, f'/nonexistent::{A}/blastdb_dir'),
    ('v5_without_ndb', f'{A}/no_ndb/viral', None, None),
    ('v5_minimal_files', f'{A}/min_files/viral', None, None),
]


def run(cmd, cwd, blastdb, extra_env=None):
    env = dict(os.environ)
    env.pop('BLASTDB', None)
    if blastdb is not None:
        env['BLASTDB'] = blastdb
    env.update(extra_env or {})
    return subprocess.run(cmd, cwd=cwd or SCRATCH, env=env, capture_output=True)


def blast_view(db, cwd, blastdb):
    r = run([f'{BIN}/blastdbcmd', '-db', db, '-info'], cwd, blastdb)
    if r.returncode != 0:
        return None, r.stderr.decode(errors='replace').strip().splitlines()[-1:]
    info = r.stdout.decode(errors='replace')
    out = []
    m = re.search(r'^Database: (.*)$', info, re.M)
    out.append('title\t' + (m.group(1) if m else ''))
    m = re.search(r'^\t([\d,]+) sequences; ([\d,]+) total bases', info, re.M)
    out.append('num_seqs\t' + m.group(1).replace(',', ''))
    out.append('total_length\t' + m.group(2).replace(',', ''))
    m = re.search(r'Longest sequence: ([\d,]+) bases', info)
    out.append('max_len\t' + m.group(1).replace(',', ''))
    m = re.search(r'BLASTDB Version: (\d+)', info)
    out.append('version\t' + m.group(1))
    vols = info.split('Volumes:')[1].split('\n')
    out += ['volume\t' + v.strip() for v in vols if v.strip()]
    dg = os.path.join(SCRATCH, 'gate.dg')
    open(dg, 'w').close()
    q = os.path.join(SCRATCH, 'q.fa')
    r = run([DIGEST, '-task', 'blastn', '-query', q, '-db', db, '-outfmt', '6'], cwd, blastdb, {'RMB_DIGEST': dg})
    d = [l.rstrip('\n') for l in open(dg) if l.startswith('D\t')]
    out.append(d[0] if d else f'D\t(blastn failed: {r.stderr.decode(errors="replace").strip()[:120]})')
    seen = set()
    for l in open(dg):   # K lines (subject chunks) of the first query batch
        if l.startswith('K\t') and l not in seen:
            seen.add(l)
            out.append(l.rstrip('\n'))
    if ids:
        r = run([f'{BIN}/blastdbcmd', '-db', db, '-entry', 'all', '-outfmt', '%o\t%T\t%i\t%a\t%g\t%t'], cwd, blastdb)
        out += ['id\t' + l for l in r.stdout.decode(errors='replace').splitlines()]
    if seqs:
        r = run([f'{BIN}/blastdbcmd', '-db', db, '-entry', 'all', '-outfmt', '%o\t%l\t%s'], cwd, blastdb)
        out += r.stdout.decode(errors='replace').splitlines()
    return out, None


def ours(db, cwd, blastdb):
    r = run([DBCHECK, db, '--chunks'] + (['--ids'] if ids else []) + (['--seqs'] if seqs else []), cwd, blastdb)
    if r.returncode != 0:
        return None, r.stderr.decode(errors='replace').strip().splitlines()[-1:]
    return r.stdout.decode(errors='replace').splitlines(), None


def main():
    os.makedirs(SCRATCH, exist_ok=True)
    with open(os.path.join(SCRATCH, 'q.fa'), 'w') as f:
        f.write('>q\nACGTACGTTGCATGCAAGCTTGCA\n')
    fixtures()
    bad = 0
    for label, db, cwd, blastdb in CASES:
        if filt and not filt.search(label):
            continue
        b, berr = blast_view(db, cwd, blastdb)
        o, oerr = ours(db, cwd, blastdb)
        if b is None and o is None:
            print(f'ok      {label:24} both refuse  (blast: {berr[0][:70] if berr else ""})')
        elif b is None or o is None:
            bad += 1
            print(f'DIFFER  {label:24} blast {"refuses: " + berr[0][:80] if b is None else "opens"}; '
                  f'ours {"refuses: " + oerr[0][:80] if o is None else "opens"}')
        elif b == o:
            print(f'ok      {label:24} {len(b)} lines')
        else:
            bad += 1
            diffs = [(x, y) for x, y in zip(b, o) if x != y][:3]
            print(f'DIFFER  {label:24} {len(b)} vs {len(o)} lines; first differences:')
            for x, y in diffs:
                print(f'          blast: {x[:150]}\n          ours:  {y[:150]}')
    print(f'{bad} case(s) differ')
    sys.exit(1 if bad else 0)


if __name__ == '__main__':
    main()
