#!/usr/bin/env python3
"""Add an RMB_DIGEST database-totals line to blast_setup.c.

Usage: instrument_dbtotals.py <path/to/blast_setup.c>
       Edits in place. The first run saves the original as .orig and later
       runs start again from it.

With RMB_DIGEST=<path>, BLAST_GapAlignSetUp appends one line with every
total the search reads from the sequence source, plus the two used for the
statistics, just before the effective lengths are computed:

  D  totlen  totlen_stats  numseqs  numseqs_stats  maxlen  minlen  avglen
     used_total_length  used_num_seqs

The values come from BlastSeqSrcGetTotLen, ...TotLenStats, ...NumSeqs,
...NumSeqsStats, ...MaxSeqLen, ...MinSeqLen and ...AvgSeqLen. They cover
alias-file overrides (NSEQ, LENGTH, STATS_*) and multi-volume and
multi-name totals.

Writes through RMB_DgFile() from instrument_na_ungapped.py.
"""
import os, shutil, sys

path = sys.argv[1]
orig = path + '.orig'
if not os.path.exists(orig) or os.path.getsize(orig) == 0:
    shutil.copyfile(path, orig)
src = open(orig).read()
if 'RMB_' in src:
    sys.exit(f'{orig} is already instrumented; restore the pristine file first')

old = '''   /* Initialize the effective length parameters with real values of
      database length and number of sequences */
   BlastEffectiveLengthsParametersNew(eff_len_options, total_length, num_seqs, '''
new = '''   if (seq_src) {   /* -RMB_DIGEST- (blast_rs): see instrument_dbtotals.py */
        extern FILE *RMB_DgFile(void);
        FILE *f = RMB_DgFile();
        if (f) {
            fprintf(f, "D\\t%lld\\t%lld\\t%d\\t%d\\t%d\\t%d\\t%d\\t%lld\\t%d\\n",
                    (long long)BlastSeqSrcGetTotLen(seq_src),
                    (long long)BlastSeqSrcGetTotLenStats(seq_src),
                    (int)BlastSeqSrcGetNumSeqs(seq_src),
                    (int)BlastSeqSrcGetNumSeqsStats(seq_src),
                    (int)BlastSeqSrcGetMaxSeqLen(seq_src),
                    (int)BlastSeqSrcGetMinSeqLen(seq_src),
                    (int)BlastSeqSrcGetAvgSeqLen(seq_src),
                    (long long)total_length, (int)num_seqs);
            fflush(f);
        }
   }
   /* Initialize the effective length parameters with real values of
      database length and number of sequences */
   BlastEffectiveLengthsParametersNew(eff_len_options, total_length, num_seqs, '''
if src.count(old) != 1:
    sys.exit('anchor not found exactly once')
src = src.replace(old, new)
if '#include <stdio.h>' not in src:
    src = '#include <stdio.h>\n' + src
open(path, 'w').write(src)
print('instrumented', path)
