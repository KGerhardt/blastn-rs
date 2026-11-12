#!/usr/bin/env python3
"""Add the RMB_DIGEST stage digests to RMBlast's na_ungapped.c (blast_rs).

Usage: instrument_na_ungapped.py <path/to/na_ungapped.c>
       (edits in place; the first run keeps the pristine file as .orig, and
       later runs start again from that .orig)

Replaces the per-record RMB_TRACE (instrument_na_ungapped_trace.py), which
wrote ~650 MB per EDTA call. With RMB_DIGEST=<path>, rmblastn appends one
TSV line per (query batch, subject) that had any seed:

  batch  qlen  oid  seeds  seed_hash  exts  ext_hash  saved

- seeds / seed_hash: every word hit reaching the diagonal logic, in order,
  hashed as (oid, q_off, s_off). This is the seeding stage's output.
- exts / ext_hash: every ungapped extension performed, in order, hashed as
  (q_off, s_off, saved, q_start, s_start, length, score).
- saved: extensions kept (good_init_extends; drives query batching).
- batch counts from 0; a new batch starts when the query buffer or its
  length changes, or the oid goes down. qlen is query->length.

At the start of each batch, before its first subject line, parameter lines
(tagged, so they never look like subject lines):

  P  batch  context  cutoff_score  x_dropoff  query_offset  query_length
  M  batch  m[0][0] ... m[15][15]      (matrix[q][s] as the extension reads it)

Hash: h = mix(h ^ v) per 32-bit value v, from h = 0, where mix is the
splitmix64 finalizer. Hashes print as 16 hex digits.

With RMB_DUMP_OID=<oid> as well, full records for that one subject go to
<path>.dump, 8 little-endian int32 each:
  batch, oid, q_off, s_off, kind, q_start, s_start, score
kind: 0 seed, 2 extension failed, 3 extension saved (extension fields 0
for seeds). Use it only to localize a digest mismatch.

The gapped stage's G lines come from instrument_gapalign.py, through
RMB_DgFile() defined here.

Assumes one search thread (the harness runs -num_threads 1).
"""
import os, shutil, sys

path = sys.argv[1]
orig = path + '.orig'
if not os.path.exists(orig) or os.path.getsize(orig) == 0:
    shutil.copyfile(path, orig)
src = open(orig).read()
if 'RMB_' in src:
    sys.exit(f'{orig} is already instrumented; restore the pristine file first')

def sub(old, new, count=1):
    global src
    n = src.count(old)
    if n != count:
        sys.exit(f'expected {count} match(es), found {n}:\n{old}')
    src = src.replace(old, new)

# --- digest state and helpers, before the first diagonal function ---
sub('''static void
s_NuclUngappedExtendExact(BLAST_SequenceBlk * query,''', '''/* -RMB_DIGEST- (blast_rs): see instrument_na_ungapped.py */
#include <stdio.h>
#include <stdlib.h>
static FILE *s_DgFile, *s_DgDump;
static int s_DgInit, s_DgDumpOid = -1;
static const Uint1 *s_DgQuery;
static Int4 s_DgQLen = -1, s_DgLastOid = -1, s_DgBatch = -1;
static Uint8 s_DgSeedHash, s_DgExtHash;
static Int8 s_DgSeeds, s_DgExts, s_DgSaved;
static void s_DgClose(void)
{
    if (s_DgFile) fclose(s_DgFile);
    if (s_DgDump) fclose(s_DgDump);
}
static FILE *s_DgOpen(void)
{
    if (!s_DgInit) {
        const char *p = getenv("RMB_DIGEST"), *o = getenv("RMB_DUMP_OID");
        s_DgInit = 1;
        if (p && *p && (s_DgFile = fopen(p, "a")) != NULL) {
            if (o && *o) {
                char buf[4096];
                snprintf(buf, sizeof buf, "%s.dump", p);
                s_DgDumpOid = atoi(o);
                if ((s_DgDump = fopen(buf, "wb")) == NULL) abort();
            }
            atexit(s_DgClose);
        }
    }
    return s_DgFile;
}
/* shared with blast_gapalign.c (instrument_gapalign.py), so both stages
   append to one stream in order */
FILE *RMB_DgFile(void) { return s_DgOpen(); }
static NCBI_INLINE Uint8 s_DgMix(Uint8 h, Uint4 v)
{
    h ^= v;
    h ^= h >> 30; h *= 0xbf58476d1ce4e5b9ULL;
    h ^= h >> 27; h *= 0x94d049bb133111ebULL;
    h ^= h >> 31;
    return h;
}
static void s_DgDumpRec(Int4 oid, Int4 q_off, Int4 s_off, Int4 kind,
                        const BlastUngappedData *u)
{
    Int4 r[8] = { s_DgBatch, oid, q_off, s_off, kind,
                  u ? u->q_start : 0, u ? u->s_start : 0, u ? u->score : 0 };
    fwrite(r, sizeof r, 1, s_DgDump);
}
static void s_DgSeed(const BLAST_SequenceBlk *subject, Int4 q_off, Int4 s_off)
{
    if (!s_DgOpen()) return;
    s_DgSeedHash = s_DgMix(s_DgMix(s_DgMix(s_DgSeedHash, (Uint4)subject->oid),
                                   (Uint4)q_off), (Uint4)s_off);
    ++s_DgSeeds;
    if (subject->oid == s_DgDumpOid) s_DgDumpRec(subject->oid, q_off, s_off, 0, NULL);
}
static void s_DgExt(const BLAST_SequenceBlk *subject, Int4 q_off, Int4 s_off,
                    Int4 saved, const BlastUngappedData *u)
{
    if (!s_DgFile) return;
    Uint8 h = s_DgExtHash;
    h = s_DgMix(h, (Uint4)q_off); h = s_DgMix(h, (Uint4)s_off);
    h = s_DgMix(h, (Uint4)saved); h = s_DgMix(h, (Uint4)u->q_start);
    h = s_DgMix(h, (Uint4)u->s_start); h = s_DgMix(h, (Uint4)u->length);
    s_DgExtHash = s_DgMix(h, (Uint4)u->score);
    ++s_DgExts;
    s_DgSaved += saved != 0;
    if (subject->oid == s_DgDumpOid)
        s_DgDumpRec(subject->oid, q_off, s_off, saved ? 3 : 2, u);
}
/* called once per subject at the end of BlastNaWordFinder */
static void s_DgSubjectDone(const BLAST_SequenceBlk *query,
                            const BLAST_SequenceBlk *subject,
                            const BlastQueryInfo *query_info,
                            const BlastInitialWordParameters *word_params,
                            Int4 **matrix)
{
    if (!s_DgOpen()) return;
    if (query->sequence != s_DgQuery || query->length != s_DgQLen ||
        subject->oid <= s_DgLastOid) {
        Int4 c, i, j;
        ++s_DgBatch;
        s_DgQuery = query->sequence;
        s_DgQLen = query->length;
        for (c = query_info->first_context; c <= query_info->last_context; c++)
            fprintf(s_DgFile, "P\\t%d\\t%d\\t%d\\t%d\\t%d\\t%d\\n", s_DgBatch, c,
                    word_params->cutoffs[c].cutoff_score,
                    word_params->cutoffs[c].x_dropoff,
                    query_info->contexts[c].query_offset,
                    query_info->contexts[c].query_length);
        fprintf(s_DgFile, "M\\t%d", s_DgBatch);
        for (i = 0; i < BLASTNA_SIZE; i++)
            for (j = 0; j < BLASTNA_SIZE; j++)
                fprintf(s_DgFile, "\\t%d", matrix[i][j]);
        fputc('\\n', s_DgFile);
    }
    s_DgLastOid = subject->oid;
    if (s_DgSeeds)
        fprintf(s_DgFile, "%d\\t%d\\t%d\\t%lld\\t%016llx\\t%lld\\t%016llx\\t%lld\\n",
                s_DgBatch, query->length, subject->oid, (long long)s_DgSeeds,
                (unsigned long long)s_DgSeedHash, (long long)s_DgExts,
                (unsigned long long)s_DgExtHash, (long long)s_DgSaved);
    s_DgSeedHash = s_DgExtHash = 0;
    s_DgSeeds = s_DgExts = s_DgSaved = 0;
}

static void
s_NuclUngappedExtendExact(BLAST_SequenceBlk * query,''')

# --- every seed reaching either diagonal function (table, then hash) ---
sub('''    /* hit within the explored area should be rejected*/
    if (s_off_pos < last_hit) return 0;''', '''    s_DgSeed(subject, q_off, s_off);
    /* hit within the explored area should be rejected*/
    if (s_off_pos < last_hit) return 0;''', count=2)

# --- extension outcome, both functions (q_off/s_off as extended) ---
for tail in ('''                s_end_pos = ungapped_data->length + ungapped_data->s_start
                          + diag_table->offset;
            } else {
                hit_ready = 0;
            }''', '''                s_end_pos = ungapped_data->length + ungapped_data->s_start 
                          + hash_table->offset;
            } else {
                hit_ready = 0;
            }'''):
    sub(tail, tail + '''
            s_DgExt(subject, q_off, s_off, hit_ready, ungapped_data);''')

# --- per-subject line ---
sub('''    Blast_ExtendWordExit(ewp, subject->length);

    Blast_UngappedStatsUpdate(ungapped_stats, total_hits, hits_extended,''',
    '''    s_DgSubjectDone(query, subject, query_info, word_params, matrix);
    Blast_ExtendWordExit(ewp, subject->length);

    Blast_UngappedStatsUpdate(ungapped_stats, total_hits, hits_extended,''')

open(path, 'w').write(src)
print('instrumented', path)
