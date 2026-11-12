#!/usr/bin/env python3
"""Add the RMB_DIGEST gapped-stage digest to RMBlast's blast_gapalign.c (blast_rs).

Usage: instrument_gapalign.py <path/to/blast_gapalign.c>
       (edits in place; the first run keeps the pristine file as .orig, and
       later runs start again from that .orig)

Needs na_ungapped.c instrumented by instrument_na_ungapped.py, which defines
RMB_DgFile(): both stages write to one stream, so each subject's G line
follows its ungapped line. BLAST_GetGappedScore appends, per call (one per
subject with saved ungapped extensions):

  G  oid  inits  in_hash  tries  try_hash  hsps  out_hash
     xdrop  gap_open  gap_extend  min_diag_sep  greedy  cut_lo  cut_hi  cut_hash

- inits / in_hash: the initial HSP list as sorted (the stage's input), per
  entry (q_off, s_off, q_start, s_start, length, score), concatenated-query
  coordinates.
- tries / try_hash: every gapped extension performed (the interval tree
  did not contain it), in order: (index into the sorted list, context,
  q_off, s_off as the start point used (context coordinates), score,
  query_start, query_stop, subject_start, subject_stop, saved).
- hsps / out_hash: the returned HSP list, in order: (context, score,
  query.offset, query.end, subject.offset, subject.end, query.gapped_start,
  subject.gapped_start). This is the stage's output, before
  Blast_HSPListPurgeHSPsWithCommonEndpoints.
- the parameters: ext_params->gap_x_dropoff, score_params gap costs,
  hit_options->min_diag_separation, the greedy flag, and the hit-saving
  cutoffs over the contexts (min, max, hash in context order).

Hash as in instrument_na_ungapped.py (splitmix64 finalizer of h ^ v).

With RMB_TIME set, the wall time spent in BLAST_GetGappedScore (calls with
initial HSPs) is summed and printed to stderr at exit: "RMB_TIME gapped <s>
<calls>".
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

# --- helpers, before BLAST_GetGappedScore ---
sub('''Int2 BLAST_GetGappedScore (EBlastProgramType program_number,''',
'''/* -RMB_DIGEST- (blast_rs): see instrument_gapalign.py */
#include <stdio.h>
extern FILE *RMB_DgFile(void);
#include <stdlib.h>
#include <time.h>
static double s_GdTime;
static long s_GdCalls;
static int s_GdTimeOn = -1;
static void s_GdTimeReport(void)
{
    fprintf(stderr, "RMB_TIME gapped %.6f %ld\\n", s_GdTime, s_GdCalls);
}
static double s_GdNow(void)
{
    struct timespec t;
    clock_gettime(CLOCK_MONOTONIC, &t);
    return t.tv_sec + 1e-9 * t.tv_nsec;
}
static Uint8 s_GdMix(Uint8 h, Int4 v)
{
    h ^= (Uint4)v;
    h ^= h >> 30; h *= 0xbf58476d1ce4e5b9ULL;
    h ^= h >> 27; h *= 0x94d049bb133111ebULL;
    h ^= h >> 31;
    return h;
}

Int2 BLAST_GetGappedScore (EBlastProgramType program_number,''')

# --- input: the sorted initial HSP list ---
sub('''   ASSERT(Blast_InitHitListIsSortedByScore(init_hitlist));
''', '''   ASSERT(Blast_InitHitListIsSortedByScore(init_hitlist));

   if (s_GdTimeOn < 0) {
      s_GdTimeOn = getenv("RMB_TIME") != NULL;
      if (s_GdTimeOn) atexit(s_GdTimeReport);
   }
   double rmb_t0 = s_GdTimeOn ? s_GdNow() : 0;
   FILE *rmb_f = RMB_DgFile();
   Uint8 rmb_in = 0, rmb_try = 0, rmb_out = 0;
   Int4 rmb_tries = 0;
   if (rmb_f) {
      Int4 i;
      for (i = 0; i < init_hitlist->total; i++) {
         const BlastInitHSP *h = &init_hitlist->init_hsp_array[i];
         rmb_in = s_GdMix(rmb_in, h->offsets.qs_offsets.q_off);
         rmb_in = s_GdMix(rmb_in, h->offsets.qs_offsets.s_off);
         rmb_in = s_GdMix(rmb_in, h->ungapped_data ? h->ungapped_data->q_start : -1);
         rmb_in = s_GdMix(rmb_in, h->ungapped_data ? h->ungapped_data->s_start : -1);
         rmb_in = s_GdMix(rmb_in, h->ungapped_data ? h->ungapped_data->length : -1);
         rmb_in = s_GdMix(rmb_in, h->ungapped_data ? h->ungapped_data->score : -1);
      }
   }
''')

# --- each gapped extension performed ---
sub('''         if (gap_align->score >= cutoff) {
             Int2 query_frame = 0;''', '''         if (rmb_f) {
             Int4 v[11] = { index, context, init_hsp->offsets.qs_offsets.q_off,
                            init_hsp->offsets.qs_offsets.s_off, gap_align->score,
                            gap_align->query_start, gap_align->query_stop,
                            gap_align->subject_start, gap_align->subject_stop,
                            gap_align->score >= cutoff, 0 };
             Int4 k;
             for (k = 0; k < 10; k++) rmb_try = s_GdMix(rmb_try, v[k]);
             ++rmb_tries;
         }
         if (gap_align->score >= cutoff) {
             Int2 query_frame = 0;''')

# --- output: the HSP list, plus the G line ---
sub('''   tree = Blast_IntervalTreeFree(tree);
   if (rpsblast_pssms) {
       gap_align->sbp->psi_matrix->pssm->data = rpsblast_pssms;
   }

   *hsp_list_ptr = hsp_list;
   return status;''', '''   tree = Blast_IntervalTreeFree(tree);
   if (rpsblast_pssms) {
       gap_align->sbp->psi_matrix->pssm->data = rpsblast_pssms;
   }

   if (rmb_f) {
      Int4 i, lo = INT4_MAX, hi = INT4_MIN;
      Uint8 ch = 0;
      for (i = 0; i < hsp_list->hspcnt; i++) {
         const BlastHSP *h = hsp_list->hsp_array[i];
         rmb_out = s_GdMix(rmb_out, h->context);
         rmb_out = s_GdMix(rmb_out, h->score);
         rmb_out = s_GdMix(rmb_out, h->query.offset);
         rmb_out = s_GdMix(rmb_out, h->query.end);
         rmb_out = s_GdMix(rmb_out, h->subject.offset);
         rmb_out = s_GdMix(rmb_out, h->subject.end);
         rmb_out = s_GdMix(rmb_out, h->query.gapped_start);
         rmb_out = s_GdMix(rmb_out, h->subject.gapped_start);
      }
      for (i = query_info->first_context; i <= query_info->last_context; i++) {
         Int4 c = hit_params->cutoffs[i].cutoff_score;
         lo = MIN(lo, c); hi = MAX(hi, c);
         ch = s_GdMix(ch, c);
      }
      fprintf(rmb_f, "G\\t%d\\t%d\\t%016llx\\t%d\\t%016llx\\t%d\\t%016llx"
              "\\t%d\\t%d\\t%d\\t%d\\t%d\\t%d\\t%d\\t%016llx\\n",
              subject->oid, init_hitlist->total, (unsigned long long)rmb_in,
              rmb_tries, (unsigned long long)rmb_try,
              hsp_list->hspcnt, (unsigned long long)rmb_out,
              ext_params->gap_x_dropoff, score_params->gap_open,
              score_params->gap_extend, hit_options->min_diag_separation,
              (int)is_greedy, lo, hi, (unsigned long long)ch);
   }
   if (s_GdTimeOn) {
      s_GdTime += s_GdNow() - rmb_t0;
      ++s_GdCalls;
   }

   *hsp_list_ptr = hsp_list;
   return status;''')

open(path, 'w').write(src)
print('instrumented', path)
