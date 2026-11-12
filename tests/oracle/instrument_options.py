#!/usr/bin/env python3
"""Add an RMB_DIGEST option dump to blast_options_local_priv.cpp (blast_rs).

Usage: instrument_options.py <path/to/blast_options_local_priv.cpp>
       (edits in place; the first run keeps the pristine file as .orig, and
       later runs start again from that .orig)

With RMB_DIGEST=<path>, every CBlastOptionsLocal::Validate() call appends one
line, BEFORE BLAST_ValidateOptions runs (so refused option sets are recorded
too):

  O  key=value  key=value  ...

holding every field of the core option structs as BLAST resolved them from
the command line and task defaults: extension (ext.*), scoring (score.*),
lookup table (lut.*), initial word (word.*), hit saving (hit.*, including the
best-hit / culling / subject-besthit filters), query setup (query.*, with
DUST / SEG / repeat / window-masker / read-quality filters), effective
lengths (efflen.*) and database (db.*). Doubles print with %.17g; absent
sub-structs print as "-". Validate() may run more than once per search: the
LAST O line is the one the search used.

This is the oracle for blast-rs's blastn front end (M0.6): for every option
set, the front end must reach BLAST's accept/refuse verdict and, when it
accepts, these exact values.

Writes through RMB_DgFile() (instrument_na_ungapped.py), so the O lines are
in the same stream as the stage digests.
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

sub('''#include "blast_options_local_priv.hpp"
''', '''#include "blast_options_local_priv.hpp"

/* -RMB_DIGEST- (blast_rs): see instrument_options.py */
#include <stdio.h>
extern "C" FILE *RMB_DgFile(void);
static void s_DgStr(FILE *f, const char *k, const char *v)
{ fprintf(f, "\\t%s=%s", k, v ? v : "-"); }
static void s_DgInt(FILE *f, const char *k, long long v)
{ fprintf(f, "\\t%s=%lld", k, v); }
static void s_DgDbl(FILE *f, const char *k, double v)
{ fprintf(f, "\\t%s=%.17g", k, v); }
static void s_DgOptions(const BlastExtensionOptions *e,
                        const BlastScoringOptions *s,
                        const LookupTableOptions *l,
                        const BlastInitialWordOptions *w,
                        const BlastHitSavingOptions *h,
                        const QuerySetUpOptions *q,
                        const BlastEffectiveLengthsOptions *el,
                        const BlastDatabaseOptions *d)
{
    FILE *f = RMB_DgFile();
    if (!f) return;
    fputs("O", f);
    if (e) {
        s_DgDbl(f, "ext.gap_x_dropoff", e->gap_x_dropoff);
        s_DgDbl(f, "ext.gap_x_dropoff_final", e->gap_x_dropoff_final);
        s_DgInt(f, "ext.ePrelimGapExt", e->ePrelimGapExt);
        s_DgInt(f, "ext.eTbackExt", e->eTbackExt);
        s_DgInt(f, "ext.compositionBasedStats", e->compositionBasedStats);
        s_DgInt(f, "ext.unifiedP", e->unifiedP);
        s_DgInt(f, "ext.max_mismatches", e->max_mismatches);
        s_DgInt(f, "ext.mismatch_window", e->mismatch_window);
        s_DgInt(f, "ext.chaining", e->chaining);
        s_DgInt(f, "ext.program_number", e->program_number);
    }
    if (s) {
        s_DgStr(f, "score.matrix", s->matrix);
        s_DgInt(f, "score.reward", s->reward);
        s_DgInt(f, "score.penalty", s->penalty);
        s_DgInt(f, "score.gapped_calculation", s->gapped_calculation);
        s_DgInt(f, "score.complexity_adjusted_scoring", s->complexity_adjusted_scoring);
        s_DgInt(f, "score.gap_open", s->gap_open);
        s_DgInt(f, "score.gap_extend", s->gap_extend);
        s_DgInt(f, "score.is_ooframe", s->is_ooframe);
        s_DgInt(f, "score.shift_pen", s->shift_pen);
        s_DgDbl(f, "score.matrix_lambda", s->matrix_lambda);
        s_DgDbl(f, "score.matrix_k", s->matrix_k);
        s_DgDbl(f, "score.matrix_alpha", s->matrix_alpha);
        s_DgDbl(f, "score.matrix_beta", s->matrix_beta);
    }
    if (l) {
        s_DgDbl(f, "lut.threshold", l->threshold);
        s_DgInt(f, "lut.lut_type", l->lut_type);
        s_DgInt(f, "lut.word_size", l->word_size);
        s_DgInt(f, "lut.mb_template_length", l->mb_template_length);
        s_DgInt(f, "lut.mb_template_type", l->mb_template_type);
        s_DgStr(f, "lut.phi_pattern", l->phi_pattern);
        s_DgInt(f, "lut.stride", l->stride);
        s_DgInt(f, "lut.db_filter", l->db_filter);
        s_DgInt(f, "lut.max_db_word_count", l->max_db_word_count);
    }
    if (w) {
        s_DgDbl(f, "word.gap_trigger", w->gap_trigger);
        s_DgInt(f, "word.window_size", w->window_size);
        s_DgInt(f, "word.scan_range", w->scan_range);
        s_DgDbl(f, "word.x_dropoff", w->x_dropoff);
    }
    if (h) {
        const BlastHSPFilteringOptions *fo = h->hsp_filt_opt;
        s_DgDbl(f, "hit.expect_value", h->expect_value);
        s_DgInt(f, "hit.cutoff_score", h->cutoff_score);
        s_DgInt(f, "hit.cutoff_score_fun0", h->cutoff_score_fun[0]);
        s_DgInt(f, "hit.cutoff_score_fun1", h->cutoff_score_fun[1]);
        s_DgDbl(f, "hit.percent_identity", h->percent_identity);
        s_DgInt(f, "hit.max_edit_distance", h->max_edit_distance);
        s_DgInt(f, "hit.hitlist_size", h->hitlist_size);
        s_DgInt(f, "hit.hsp_num_max", h->hsp_num_max);
        s_DgInt(f, "hit.total_hsp_limit", h->total_hsp_limit);
        s_DgInt(f, "hit.culling_limit", h->culling_limit);
        s_DgInt(f, "hit.mask_level", h->mask_level);
        s_DgInt(f, "hit.per_subject_masklevel", h->per_subject_masklevel);
        s_DgInt(f, "hit.do_sum_stats", h->do_sum_stats);
        s_DgInt(f, "hit.longest_intron", h->longest_intron);
        s_DgInt(f, "hit.min_hit_length", h->min_hit_length);
        s_DgInt(f, "hit.min_diag_separation", h->min_diag_separation);
        s_DgDbl(f, "hit.low_score_perc", h->low_score_perc);
        s_DgDbl(f, "hit.query_cov_hsp_perc", h->query_cov_hsp_perc);
        s_DgInt(f, "hit.max_hsps_per_subject", h->max_hsps_per_subject);
        s_DgInt(f, "hit.paired", h->paired);
        s_DgInt(f, "hit.splice", h->splice);
        if (fo && fo->best_hit) {
            s_DgDbl(f, "hit.best_hit.overhang", fo->best_hit->overhang);
            s_DgDbl(f, "hit.best_hit.score_edge", fo->best_hit->score_edge);
            s_DgInt(f, "hit.best_hit.stage", fo->best_hit_stage);
        } else s_DgStr(f, "hit.best_hit", NULL);
        if (fo && fo->culling_opts) {
            s_DgInt(f, "hit.culling.max_hits", fo->culling_opts->max_hits);
            s_DgInt(f, "hit.culling.stage", fo->culling_stage);
        } else s_DgStr(f, "hit.culling", NULL);
        if (fo && fo->subject_besthit_opts)
            s_DgInt(f, "hit.subject_besthit.max_range_diff",
                    fo->subject_besthit_opts->max_range_diff);
        else s_DgStr(f, "hit.subject_besthit", NULL);
    }
    if (q) {
        const SBlastFilterOptions *fo = q->filtering_options;
        s_DgStr(f, "query.filter_string", q->filter_string);
        s_DgInt(f, "query.strand_option", q->strand_option);
        s_DgInt(f, "query.genetic_code", q->genetic_code);
        if (fo) {
            s_DgInt(f, "query.mask_at_hash", fo->mask_at_hash);
            if (fo->dustOptions) {
                s_DgInt(f, "query.dust.level", fo->dustOptions->level);
                s_DgInt(f, "query.dust.window", fo->dustOptions->window);
                s_DgInt(f, "query.dust.linker", fo->dustOptions->linker);
            } else s_DgStr(f, "query.dust", NULL);
            if (fo->segOptions) {
                s_DgInt(f, "query.seg.window", fo->segOptions->window);
                s_DgDbl(f, "query.seg.locut", fo->segOptions->locut);
                s_DgDbl(f, "query.seg.hicut", fo->segOptions->hicut);
            } else s_DgStr(f, "query.seg", NULL);
            s_DgStr(f, "query.repeat.database",
                    fo->repeatFilterOptions ? fo->repeatFilterOptions->database : NULL);
            if (fo->windowMaskerOptions) {
                s_DgInt(f, "query.wmask.taxid", fo->windowMaskerOptions->taxid);
                s_DgStr(f, "query.wmask.database", fo->windowMaskerOptions->database);
            } else s_DgStr(f, "query.wmask", NULL);
            if (fo->readQualityOptions) {
                s_DgDbl(f, "query.readq.frac_ambig", fo->readQualityOptions->frac_ambig);
                s_DgInt(f, "query.readq.entropy", fo->readQualityOptions->entropy);
            } else s_DgStr(f, "query.readq", NULL);
        } else s_DgStr(f, "query.filtering", NULL);
    }
    if (el) {
        int i;
        s_DgInt(f, "efflen.db_length", el->db_length);
        s_DgInt(f, "efflen.dbseq_num", el->dbseq_num);
        s_DgInt(f, "efflen.num_searchspaces", el->num_searchspaces);
        for (i = 0; i < el->num_searchspaces && el->searchsp_eff; i++) {
            char k[64];
            snprintf(k, sizeof k, "efflen.searchsp_eff%d", i);
            s_DgInt(f, k, el->searchsp_eff[i]);
        }
    }
    if (d) s_DgInt(f, "db.genetic_code", d->genetic_code);
    fputc('\\n', f);
    fflush(f);
}
''')

sub('''    Blast_Message* blmsg = NULL;

    if (BLAST_ValidateOptions(GetProgramType(), m_ExtnOpts, ''',
    '''    Blast_Message* blmsg = NULL;

    s_DgOptions(m_ExtnOpts, m_ScoringOpts, m_LutOpts, m_InitWordOpts,
                m_HitSaveOpts, m_QueryOpts, m_EffLenOpts, m_DbOpts);
    if (BLAST_ValidateOptions(GetProgramType(), m_ExtnOpts, ''')

open(path, 'w').write(src)
print('instrumented', path)
