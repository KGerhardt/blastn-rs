#!/usr/bin/env python3
"""Add an RMB_DIGEST per-chunk line to blast_engine.c (blast_rs, M1 step 4).

Usage: instrument_chunks.py <path/to/blast_engine.c>
       Run AFTER instrument_subjects.py on the same file: it edits the file
       in place as it is (it does not restart from .orig), and refuses to
       run twice.

With RMB_DIGEST=<path>, s_BlastSearchEngineOneContext appends one line per
subject chunk it scans (after s_GetNextSubjectChunk returns OK):

  K  oid  chunk  offset  length  num_ranges  ranges

offset/length: the chunk in subject coordinates; ranges: the chunk's
seq_ranges (chunk coordinates) as left-right pairs joined by ",". Chunks
that s_GetNextSubjectChunk reports as wholly masked are skipped by BLAST
and not printed (their chunk index is still used).
"""
import sys

path = sys.argv[1]
src = open(path).read()
if 'instrument_chunks.py' in src:
    sys.exit('already instrumented with instrument_chunks.py')
anchor = '''        if (status == SUBJECT_SPLIT_NO_RANGE) continue;
        ASSERT(status == SUBJECT_SPLIT_OK);'''
if src.count(anchor) != 1:
    sys.exit('anchor not found exactly once')
src = src.replace(anchor, '''        if (status == SUBJECT_SPLIT_NO_RANGE) continue;
        {   /* -RMB_DIGEST- (blast_rs): see instrument_chunks.py */
            extern FILE *RMB_DgFile(void);
            FILE *f = RMB_DgFile();
            if (f) {
                Int4 k;
                fprintf(f, "K\\t%d\\t%d\\t%d\\t%d\\t%d\\t", subject->oid, subject->chunk,
                        backup.offset, subject->length, (int)subject->num_seq_ranges);
                for (k = 0; k < (Int4)subject->num_seq_ranges; k++)
                    fprintf(f, "%s%d-%d", k ? "," : "", subject->seq_ranges[k].left,
                            subject->seq_ranges[k].right);
                fputc('\\n', f);
                fflush(f);
            }
        }
        ASSERT(status == SUBJECT_SPLIT_OK);''')
open(path, 'w').write(src)
print('instrumented', path)
