#!/usr/bin/env python3
"""Add the RMB_DIGEST post-gapped and traceback digests to RMBlast (blast_rs).

Usage: instrument_traceback.py <path/to/core dir>
       (edits blast_engine.c and blast_traceback.c in place; the first run
       keeps pristine copies as .orig, later runs start again from them)

Needs na_ungapped.c instrumented by instrument_na_ungapped.py (RMB_DgFile()).
Lines, appended to the RMB_DIGEST stream in order:

  U   oid  hsps  hash          one per subject, the preliminary HSP list as
                                written to the HSP stream (after the common-
                                endpoint purge, the score sort and the raw-
                                score reap): per HSP (context, score, q.off,
                                q.end, s.off, s.end, q.gapped_start,
                                s.gapped_start)
  EP  x_dropoff_final  expect  gbp  round_down  complexity  mask_level
      per_subject_masklevel  matrix_lambda          once per traceback call
  E   context  q_offset  q_length  eff_searchsp  length_adj  valid  cutoff
      Lambda  K  logK  H         per context, gapped Karlin block (%.17g)
  T   oid  query_index  hsps  hash  tries  try_hash
                                one per HSP list after traceback (and the
                                per-subject mask level): per final HSP
                                (context, score, q.off, q.end, s.off, s.end,
                                q.gapped_start, s.gapped_start, num_ident,
                                edit script size and (op, num)..., evalue
                                and bit_score as 64-bit patterns); per HSP
                                tried, in order: contained -> (index, -1),
                                else (index, kept, q_start, s_start,
                                start_shift, raw score, adjusted score,
                                query_start, query_stop, subject_start,
                                subject_stop, edit script size and ops)

Hash as in instrument_na_ungapped.py (splitmix64 finalizer of h ^ v); a
64-bit value is folded as its low then high 32 bits.
"""
import os, re, shutil, sys

core = sys.argv[1]

def load(name):
    path = os.path.join(core, name)
    orig = path + '.orig'
    if not os.path.exists(orig) or os.path.getsize(orig) == 0:
        shutil.copyfile(path, orig)
    src = open(orig).read()
    if 'RMB_' in src:
        sys.exit(f'{orig} is already instrumented; restore the pristine file first')
    return path, src

def sub(src, old, new, count=1):
    """Replace `old` (blank lines between its lines allowed) by `new`."""
    pat = re.compile(re.escape(old).replace('\\\n', '\n(?:[ \t]*\n)*'))
    n = len(pat.findall(src))
    if n != count:
        sys.exit(f'expected {count} match(es), found {n}:\n{old}')
    return pat.sub(lambda m: new, src)

HELPERS = '''/* -RMB_DIGEST- (blast_rs): see instrument_traceback.py */
#include <stdio.h>
#include <string.h>
extern FILE *RMB_DgFile(void);
static __attribute__((unused)) Uint8 s_TbMix(Uint8 h, Int4 v)
{
    h ^= (Uint4)v;
    h ^= h >> 30; h *= 0xbf58476d1ce4e5b9ULL;
    h ^= h >> 27; h *= 0x94d049bb133111ebULL;
    h ^= h >> 31;
    return h;
}
static __attribute__((unused)) Uint8 s_TbMixD(Uint8 h, double d)
{
    Uint8 b;
    memcpy(&b, &d, sizeof b);
    h = s_TbMix(h, (Int4)(Uint4)(b & 0xFFFFFFFFu));
    return s_TbMix(h, (Int4)(Uint4)(b >> 32));
}
static __attribute__((unused)) Uint8 s_TbMixEsp(Uint8 h, const GapEditScript *esp)
{
    Int4 i;
    if (!esp) return s_TbMix(h, -1);
    h = s_TbMix(h, esp->size);
    for (i = 0; i < esp->size; i++) {
        h = s_TbMix(h, (Int4)esp->op_type[i]);
        h = s_TbMix(h, esp->num[i]);
    }
    return h;
}
'''

# ---------------- blast_engine.c: U lines
path, src = load('blast_engine.c')
src = sub(src, '''/** Structure to be passed to s_BlastSearchEngineCore, containing pointers''',
          HELPERS + '''
/** Structure to be passed to s_BlastSearchEngineCore, containing pointers''')
src = sub(src, '''         /* Save the results. */
         status = BlastHSPStreamWrite(hsp_stream, &hsp_list);''', '''         /* Save the results. */
         {
            FILE *rmb_f = RMB_DgFile();
            if (rmb_f) {
               Uint8 h = 0;
               Int4 i;
               for (i = 0; i < hsp_list->hspcnt; i++) {
                  const BlastHSP *x = hsp_list->hsp_array[i];
                  h = s_TbMix(h, x->context); h = s_TbMix(h, x->score);
                  h = s_TbMix(h, x->query.offset); h = s_TbMix(h, x->query.end);
                  h = s_TbMix(h, x->subject.offset); h = s_TbMix(h, x->subject.end);
                  h = s_TbMix(h, x->query.gapped_start); h = s_TbMix(h, x->subject.gapped_start);
               }
               fprintf(rmb_f, "U\\t%d\\t%d\\t%016llx\\n", hsp_list->oid, hsp_list->hspcnt, (unsigned long long)h);
            }
         }
         status = BlastHSPStreamWrite(hsp_stream, &hsp_list);''')
open(path, 'w').write(src)
print('instrumented', path)

# ---------------- blast_traceback.c: EP/E, TT (folded into T), T lines
path, src = load('blast_traceback.c')
src = sub(src, '''static Int2
s_HSPListPostTracebackUpdate(EBlastProgramType program_number,''', HELPERS + '''
/* tries of the current Blast_TracebackFromHSPList call (read through
   functions: the traceback loop is an OpenMP region with default(none);
   the harness runs one thread) */
static Uint8 s_TbTryHash;
static Int4 s_TbTries;
static Uint8 s_TbGetTryHash(void) { return s_TbTryHash; }
static Int4 s_TbGetTries(void) { return s_TbTries; }

static Int2
s_HSPListPostTracebackUpdate(EBlastProgramType program_number,''')
# reset per list
src = sub(src, '''   if (num_initial_hsps == 0) {
      return 0;
   }''', '''   if (num_initial_hsps == 0) {
      return 0;
   }
   s_TbTryHash = 0;
   s_TbTries = 0;''')
# raw score right after the gapped alignment
src = sub(src, '''         fence_error = (fence_hit && *fence_hit);
         if (fence_error) {
             break;
         }''', '''         fence_error = (fence_hit && *fence_hit);
         if (fence_error) {
             break;
         }
         Int4 rmb_raw = gap_align->score;''')
# one try record, after the complexity adjustment (edit script still in gap_align)
src = sub(src, '''         if ( hsp_array[index] )
         {
           Blast_HSPUpdateWithTraceback(gap_align, hsp);''', '''         if (RMB_DgFile()) {
             Uint8 h = s_TbTryHash;
             h = s_TbMix(h, index); h = s_TbMix(h, hsp_array[index] != NULL);
             h = s_TbMix(h, q_start); h = s_TbMix(h, s_start); h = s_TbMix(h, start_shift);
             h = s_TbMix(h, rmb_raw); h = s_TbMix(h, gap_align->score);
             h = s_TbMix(h, gap_align->query_start); h = s_TbMix(h, gap_align->query_stop);
             h = s_TbMix(h, gap_align->subject_start); h = s_TbMix(h, gap_align->subject_stop);
             s_TbTryHash = s_TbMixEsp(h, hsp_array[index] ? gap_align->edit_script : NULL);
             ++s_TbTries;
         }
         if ( hsp_array[index] )
         {
           Blast_HSPUpdateWithTraceback(gap_align, hsp);''')
src = sub(src, '''      } else {
         /* Contained within another HSP, delete. */''', '''      } else {
         if (RMB_DgFile()) {
             s_TbTryHash = s_TbMix(s_TbMix(s_TbTryHash, index), -1);
             ++s_TbTries;
         }
         /* Contained within another HSP, delete. */''')
# parameters once per traceback call
src = sub(src, '''    s_SThreadLocalDataArraySetGapXDropoffFinal(thread_data);''', '''    s_SThreadLocalDataArraySetGapXDropoffFinal(thread_data);
    {
        FILE *rmb_f = RMB_DgFile();
        if (rmb_f) {
            const BlastScoreBlk *s = gap_align->sbp;
            Int4 c;
            fprintf(rmb_f, "EP\\t%d\\t%.17g\\t%d\\t%d\\t%d\\t%d\\t%d\\t%.17g\\n",
                    gap_align->gap_x_dropoff, hit_params->options->expect_value,
                    s->gbp != NULL, (int)s->round_down, (int)s->complexity_adjusted_scoring,
                    hit_params->mask_level, (int)hit_params->per_subject_masklevel,
                    s->matrix ? s->matrix->lambda : 0.0);
            for (c = query_info->first_context; c <= query_info->last_context; c++) {
                const Blast_KarlinBlk *k = s->kbp_gap ? s->kbp_gap[c] : NULL;
                fprintf(rmb_f, "E\\t%d\\t%d\\t%d\\t%lld\\t%d\\t%d\\t%d\\t%.17g\\t%.17g\\t%.17g\\t%.17g\\n", c,
                        query_info->contexts[c].query_offset, query_info->contexts[c].query_length,
                        (long long)query_info->contexts[c].eff_searchsp,
                        query_info->contexts[c].length_adjustment,
                        (int)query_info->contexts[c].is_valid, hit_params->cutoffs[c].cutoff_score,
                        k ? k->Lambda : 0.0, k ? k->K : 0.0, k ? k->logK : 0.0, k ? k->H : 0.0);
            }
        }
    }''')
# one T line per list, after traceback and the per-subject mask level
src = sub(src, '''                // -RMH-: end of per-subject masklevel
''', '''                // -RMH-: end of per-subject masklevel
                {
                    FILE *rmb_f = RMB_DgFile();
                    if (rmb_f && perform_traceback) {
                        Uint8 h = 0;
                        Int4 i;
                        for (i = 0; i < hsp_list->hspcnt; i++) {
                            const BlastHSP *x = hsp_list->hsp_array[i];
                            h = s_TbMix(h, x->context); h = s_TbMix(h, x->score);
                            h = s_TbMix(h, x->query.offset); h = s_TbMix(h, x->query.end);
                            h = s_TbMix(h, x->subject.offset); h = s_TbMix(h, x->subject.end);
                            h = s_TbMix(h, x->query.gapped_start); h = s_TbMix(h, x->subject.gapped_start);
                            h = s_TbMix(h, x->num_ident);
                            h = s_TbMixEsp(h, x->gap_info);
                            h = s_TbMixD(h, x->evalue);
                            h = s_TbMixD(h, x->bit_score);
                        }
                        fprintf(rmb_f, "T\\t%d\\t%d\\t%d\\t%016llx\\t%d\\t%016llx\\n", hsp_list->oid,
                                hsp_list->query_index, hsp_list->hspcnt, (unsigned long long)h,
                                s_TbGetTries(), (unsigned long long)s_TbGetTryHash());
                    }
                }
''')
open(path, 'w').write(src)
print('instrumented', path)
