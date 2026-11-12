#!/usr/bin/env python3
"""Add the RMB_TRACE seed/extension trace to RMBlast's na_ungapped.c (blast_rs phase 0).

Usage: instrument_na_ungapped.py <path/to/na_ungapped.c>   (edits in place, keeps .orig)

With RMB_TRACE=<path> set, every seed that reaches the diagonal logic writes one
record of 12 little-endian int32 to <path>:

  0 subject oid      1 q_off          2 s_off          3 kind
  4 q_start          5 s_start        6 length         7 score
  8 left steps       9 right steps   10 cutoff_score  11 s_off_pos - last_hit

kind: 0 skipped by last_hit (fields 4-9: a speculative extension, not used by
BLAST), 1 rejected by the mask check, 2 extended and failed, 3 extended and
saved; +16 when the diagonal hash (not the table) was used.  Steps count loop
iterations of each pass, including the one that breaks.  Output of rmblastn
is unchanged: the speculative extension writes to a local only.

<path>.seq gets what's needed to replay the extensions outside BLAST, as
tagged little-endian records: 'Q' int32 n + n bytes (the query buffer from its
leading sentinel: q_off k is byte k+1), 'M' 16x16 int32 (matrix[q][s]),
'X' int32 per context (x_dropoff), and per subject, when first seen,
'S' int32 oid, int32 length (bases), then (length+3)/4 packed bytes.
"""
import sys, shutil

path = sys.argv[1]
src = open(path).read()
shutil.copyfile(path, path + '.orig')

def sub(old, new, count=1):
    global src
    n = src.count(old)
    if n != count:
        sys.exit(f'expected {count} match(es), found {n}:\n{old}')
    src = src.replace(old, new)

# --- trace support, placed before the exact extender ---
sub('''static void
s_NuclUngappedExtendExact(BLAST_SequenceBlk * query,''', '''/* -RMB_TRACE- (blast_rs phase 0): see instrument_na_ungapped.py */
#include <stdio.h>
#include <stdlib.h>
static __thread Int4 s_TraceLSteps, s_TraceRSteps;
static FILE *s_TraceFile;
static int s_TraceInit;
static void s_TraceClose(void) { if (s_TraceFile) fclose(s_TraceFile); }
static void s_TraceSeqClose(void);
static FILE *s_TraceOpen(void)
{
    if (!s_TraceInit) {
        const char *p = getenv("RMB_TRACE");
        s_TraceInit = 1;
        if (p && *p && (s_TraceFile = fopen(p, "wb")) != NULL) {
            setvbuf(s_TraceFile, NULL, _IOFBF, 1 << 22);
            atexit(s_TraceClose);
            atexit(s_TraceSeqClose);
        }
    }
    return s_TraceFile;
}
static void s_TraceEmit(FILE *f, const BLAST_SequenceBlk *subject,
                        Int4 q_off, Int4 s_off, Int4 kind,
                        const BlastUngappedData *u, Int4 cutoff, Int4 gap)
{
    Int4 r[12] = { subject->oid, q_off, s_off, kind,
                   u ? u->q_start : 0, u ? u->s_start : 0,
                   u ? u->length : 0, u ? u->score : 0,
                   u ? s_TraceLSteps : 0, u ? s_TraceRSteps : 0,
                   cutoff, gap };
    fwrite(r, sizeof r, 1, f);
}
static FILE *s_TraceSeqFile;
static Int4 s_TraceLastOid = -1;
static const Uint1 *s_TraceQuery;
static void s_TraceSeqs(const BLAST_SequenceBlk *query,
                        const BLAST_SequenceBlk *subject, Int4 **matrix,
                        const BlastInitialWordParameters *word_params,
                        const BlastQueryInfo *query_info)
{
    if (!s_TraceSeqFile) {
        char buf[4096];
        snprintf(buf, sizeof buf, "%s.seq", getenv("RMB_TRACE"));
        if ((s_TraceSeqFile = fopen(buf, "wb")) == NULL) abort();
        setvbuf(s_TraceSeqFile, NULL, _IOFBF, 1 << 22);
    }
    if (s_TraceQuery != query->sequence) {
        Int4 n = query->length + 2, i, j, m[BLASTNA_SIZE * BLASTNA_SIZE];
        s_TraceQuery = query->sequence;
        fputc('Q', s_TraceSeqFile);
        fwrite(&n, 4, 1, s_TraceSeqFile);
        fwrite(query->sequence - 1, 1, n, s_TraceSeqFile);
        for (i = 0; i < BLASTNA_SIZE; i++)
            for (j = 0; j < BLASTNA_SIZE; j++)
                m[i * BLASTNA_SIZE + j] = matrix[i][j];
        fputc('M', s_TraceSeqFile);
        fwrite(m, sizeof m, 1, s_TraceSeqFile);
        for (i = query_info->first_context; i <= query_info->last_context; i++) {
            fputc('X', s_TraceSeqFile);
            fwrite(&word_params->cutoffs[i].x_dropoff, 4, 1, s_TraceSeqFile);
        }
    }
    if (subject->oid != s_TraceLastOid) {
        Int4 hdr[2] = { subject->oid, subject->length };
        s_TraceLastOid = subject->oid;
        fputc('S', s_TraceSeqFile);
        fwrite(hdr, sizeof hdr, 1, s_TraceSeqFile);
        fwrite(subject->sequence, 1, (subject->length + 3) / 4, s_TraceSeqFile);
    }
}
static void s_TraceSeqClose(void) { if (s_TraceSeqFile) fclose(s_TraceSeqFile); }

static void
s_NuclUngappedExtendExact(BLAST_SequenceBlk * query,''')

# --- step counters in the exact extender ---
sub('''    Int4 q_avail, s_avail;

    base = 3 - (s_off % 4);''', '''    Int4 q_avail, s_avail;
    Int4 lsteps = 0, rsteps = 0;

    base = 3 - (s_off % 4);''')
sub('''    while ((s > start) || (s == start && base < remainder)) {
        if (base == 3) {''', '''    while ((s > start) || (s == start && base < remainder)) {
        ++lsteps;
        if (base == 3) {''')
sub('''    while (s < sf || (s == sf && base > remainder)) {
        ch = *s;
        if ((sum += matrix[*q++][NCBI2NA_UNPACK_BASE(ch, base)]) > 0) {
            q_end = q;
            score += sum;
	    X_current''', '''    while (s < sf || (s == sf && base > remainder)) {
        ++rsteps;
        ch = *s;
        if ((sum += matrix[*q++][NCBI2NA_UNPACK_BASE(ch, base)]) > 0) {
            q_end = q;
            score += sum;
	    X_current''')
sub('''    ungapped_data->length = (Int4)(q_end - q_beg);
    ungapped_data->score = score;
}''', '''    ungapped_data->length = (Int4)(q_end - q_beg);
    ungapped_data->score = score;
    s_TraceLSteps = lsteps;
    s_TraceRSteps = rsteps;
}''')

# --- the two seed/diagonal functions (table, then hash) ---
def seed_fn(table):
    H = 0 if table else 16
    # skipped by last_hit: speculative extension
    sub('''    /* hit within the explored area should be rejected*/
    if (s_off_pos < last_hit) return 0;
''' + ('''
    if (two_hits && (hit_saved || s_end_pos > last_hit + window_size )) {
        /* check the masks for the word; also check to see if this
           first hit qualifies for a double-word */''' if table else '''
    if (two_hits && (hit_saved || s_end_pos > last_hit + window_size )) {
        /* check the masks for the word; also check to see if this
           first hit qualifies for a double-hit */'''),
    f'''    if (s_TraceOpen())
        s_TraceSeqs(query, subject, matrix, word_params, query_info);
    /* hit within the explored area should be rejected*/
    if (s_off_pos < last_hit) {{
        FILE *tf = s_TraceOpen();
        if (tf && word_params->ungapped_extension) {{
            BlastUngappedCutoffs *tc = word_params->cutoffs
                                     + BSearchContextInfo(q_off, query_info);
            BlastUngappedData spec;
            s_NuclUngappedExtendExact(query, subject, matrix, q_off, s_off,
                                      -(tc->x_dropoff), &spec);
            s_TraceEmit(tf, subject, q_off, s_off, {0 + H}, &spec,
                        tc->cutoff_score, s_off_pos - last_hit);
        }}
        return 0;
    }}
''' + ('''
    if (two_hits && (hit_saved || s_end_pos > last_hit + window_size )) {
        /* check the masks for the word; also check to see if this
           first hit qualifies for a double-word */''' if table else '''
    if (two_hits && (hit_saved || s_end_pos > last_hit + window_size )) {
        /* check the masks for the word; also check to see if this
           first hit qualifies for a double-hit */'''))

seed_fn(True)
seed_fn(False)

# mask rejection in the one-hit branch (both functions; the indentation differs)
# (the hash version first: the table's pattern is a substring of it)
sub('''                          word_length, lut_word_length, lut, FALSE, &extended)) return 0;''',
    '''                          word_length, lut_word_length, lut, FALSE, &extended)) {
            FILE *tf = s_TraceOpen();
            if (tf) s_TraceEmit(tf, subject, q_off, s_off, 17, NULL, 0,
                                s_off_pos - last_hit);
            return 0;
        }''')

sub('''                        word_length, lut_word_length, lut, FALSE, &extended)) return 0;''',
    '''                        word_length, lut_word_length, lut, FALSE, &extended)) {
            FILE *tf = s_TraceOpen();
            if (tf) s_TraceEmit(tf, subject, q_off, s_off, 1, NULL, 0,
                                s_off_pos - last_hit);
            return 0;
        }''')
# extension outcome: saved / failed (both functions)
for H, tail in ((0, '''                s_end_pos = ungapped_data->length + ungapped_data->s_start
                          + diag_table->offset;
            } else {
                hit_ready = 0;
            }'''), (16, '''                s_end_pos = ungapped_data->length + ungapped_data->s_start 
                          + hash_table->offset;
            } else {
                hit_ready = 0;
            }''')):
    sub(tail, tail + f'''
            {{
                FILE *tf = s_TraceOpen();
                if (tf) s_TraceEmit(tf, subject, q_off, s_off,
                                    (hit_ready ? 3 : 2) + {H}, ungapped_data,
                                    cutoffs->cutoff_score, s_off_pos - last_hit);
            }}''')

open(path, 'w').write(src)
print('instrumented', path)
