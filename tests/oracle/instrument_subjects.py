#!/usr/bin/env python3
"""Add an RMB_DIGEST per-subject line to blast_engine.c (blast_rs, M1 step 3).

Usage: instrument_subjects.py <path/to/blast_engine.c>
       (edits in place; the first run keeps the pristine file as .orig, and
       later runs start again from that .orig)

With RMB_DIGEST=<path>, BLAST_PreliminarySearchEngine appends one line per
subject (per query batch) just before searching it:

  S  oid  length  packed_hash  blastna_hash  mask_type  num_ranges  ranges

- packed_hash: FNV-1a 64 of the packed 2-bit sequence the scan reads
  (length/4 + 1 bytes; the last byte's low 2 bits hold length % 4);
- blastna_hash: FNV-1a 64 of the true-code sequence the traceback reads
  (sequence_start + 1, length bytes), only when RMB_SUBJECT_NA=1 is also
  set (two-sequence mode, where that buffer exists); else "-";
- ranges: the seq_ranges (scanned subject ranges under soft masking) as
  left-right pairs joined by ",", or "-".

This is the oracle for blast-rs's in-memory subject database (-subject,
-subject_loc, -lcase_masking). Writes through RMB_DgFile()
(instrument_na_ungapped.py).
"""
import os, shutil, sys

path = sys.argv[1]
orig = path + '.orig'
if not os.path.exists(orig) or os.path.getsize(orig) == 0:
    shutil.copyfile(path, orig)
src = open(orig).read()
if 'RMB_' in src:
    sys.exit(f'{orig} is already instrumented; restore the pristine file first')

anchor = '''      status =
          s_BlastSearchEngineCore(program_number, query, query_info,
                                  seq_arg.seq, lookup_wrap, gap_align,'''
if src.count(anchor) != 1:
    sys.exit('anchor not found exactly once')
src = src.replace(anchor, '''      {   /* -RMB_DIGEST- (blast_rs): see instrument_subjects.py */
          extern FILE *RMB_DgFile(void);
          FILE *f = RMB_DgFile();
          if (f) {
              const BLAST_SequenceBlk *s = seq_arg.seq;
              const char *na = getenv("RMB_SUBJECT_NA");
              Uint8 h = 0xcbf29ce484222325ULL, hn = 0xcbf29ce484222325ULL;
              Int4 k, nbytes = s->length / 4 + 1;
              for (k = 0; k < nbytes; k++) {
                  h ^= s->sequence[k]; h *= 0x100000001b3ULL;
              }
              fprintf(f, "S\\t%d\\t%d\\t%016llx\\t", seq_arg.oid, s->length,
                      (unsigned long long)h);
              if (na && na[0] == '1' && s->sequence_start) {
                  for (k = 0; k < s->length; k++) {
                      hn ^= s->sequence_start[k + 1]; hn *= 0x100000001b3ULL;
                  }
                  fprintf(f, "%016llx", (unsigned long long)hn);
              } else {
                  fputc('-', f);
              }
              fprintf(f, "\\t%d\\t%d\\t", (int)s->mask_type, (int)s->num_seq_ranges);
              if (s->num_seq_ranges > 0 && s->seq_ranges) {
                  for (k = 0; k < (Int4)s->num_seq_ranges; k++)
                      fprintf(f, "%s%d-%d", k ? "," : "", s->seq_ranges[k].left,
                              s->seq_ranges[k].right);
              } else {
                  fputc('-', f);
              }
              fputc('\\n', f);
              fflush(f);
          }
      }
''' + anchor)
if '#include <stdio.h>' not in src:
    src = '#include <stdio.h>\n#include <stdlib.h>\n' + src
open(path, 'w').write(src)
print('instrumented', path)
