/* harness: scoring/statistics setup for a blastn query, via libblast core */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <algo/blast/core/blast_setup.h>
#include <algo/blast/core/blast_stat.h>
#include <algo/blast/core/blast_options.h>
#include <algo/blast/core/blast_encoding.h>
#include <algo/blast/core/blast_query_info.h>
#include <algo/blast/core/blast_util.h>
#include <algo/blast/core/blast_parameters.h>
#include <algo/blast/core/blast_message.h>

static Uint1 comp(Uint1 c){ static const Uint1 t[16]={3,2,1,0,5,4,7,6,8,9,13,12,11,10,14,15}; return t[c]; }

int main(int argc, char **argv) {
    /* ka reward penalty gap_open gap_extend gapped seqfile [dblen nseqs evalue] */
    int reward = atoi(argv[1]), penalty = atoi(argv[2]);
    int go = atoi(argv[3]), ge = atoi(argv[4]), gapped = atoi(argv[5]);
    FILE *f = fopen(argv[6], "r");
    long long dblen = argc > 7 ? atoll(argv[7]) : 1000000;
    int nseqs = argc > 8 ? atoi(argv[8]) : 1;
    double evalue = argc > 9 ? atof(argv[9]) : 10;
    static char raw[20000000]; size_t n = 0; int c; int inhdr = 0;
    while ((c = fgetc(f)) != EOF) { if (c == '>') { inhdr = 1; continue; } if (c == '\n') { inhdr = 0; continue; } if (!inhdr && c > ' ') raw[n++] = c; }
    Uint1 *buf = calloc(2*n + 3, 1);
    buf[0] = 15; for (size_t i = 0; i < n; i++) buf[1+i] = IUPACNA_TO_BLASTNA[(int)raw[i]];
    buf[n+1] = 15; for (size_t i = 0; i < n; i++) buf[n+2+i] = comp(buf[n-i]);
    buf[2*n+2] = 15;
    BLAST_SequenceBlk *q = NULL; BlastSeqBlkNew(&q); q->sequence = buf + 1; q->length = 2*n+1;
    BlastQueryInfo *qi = BlastQueryInfoNew(eBlastTypeBlastn, 1);
    qi->contexts[0].query_offset = 0; qi->contexts[0].query_length = n;
    qi->contexts[1].query_offset = n+1; qi->contexts[1].query_length = n;
    qi->contexts[0].is_valid = qi->contexts[1].is_valid = n > 0;
    BlastScoringOptions *so; BlastScoringOptionsNew(eBlastTypeBlastn, &so);
    so->reward = reward; so->penalty = penalty; so->gap_open = go; so->gap_extend = ge; so->gapped_calculation = gapped;
    BlastScoreBlk *sbp = NULL; Blast_Message *msg = NULL;
    int st = BlastSetup_ScoreBlkInit(q, qi, so, eBlastTypeBlastn, &sbp, 1.0, &msg, NULL);
    printf("status %d round_down %d lo %d hi %d\n", st, sbp ? sbp->round_down : -1, sbp?sbp->loscore:0, sbp?sbp->hiscore:0);
    for (Blast_Message *m = msg; m; m = m->next) printf("msg sev %d ctx %d: %s\n", m->severity, m->context, m->message);
    if (!sbp) return 0;
    if (getenv("MATRIX")) for (int i = 0; i < 16; i++) { for (int j = 0; j < 16; j++) printf(" %d", sbp->matrix->data[i][j] < -1000 ? -99 : sbp->matrix->data[i][j]); printf("\n"); }
    Blast_KarlinBlk *k = sbp->kbp_ideal;
    if (k) printf("ideal %.17g %.17g %.17g %.17g\n", k->Lambda, k->K, k->logK, k->H);
    for (int ctx = 0; ctx < 2; ctx++) {
        Blast_ScoreFreq *s = sbp->sfp[ctx];
        if (s) printf("sfp %d avg %.17g obs %d..%d\n", ctx, s->score_avg, s->obs_min, s->obs_max);
        k = sbp->kbp_std[ctx];
        if (k) printf("ungapped %d %.17g %.17g %.17g %.17g\n", ctx, k->Lambda, k->K, k->logK, k->H);
        else printf("ungapped %d NULL valid=%d\n", ctx, qi->contexts[ctx].is_valid);
        k = sbp->kbp_gap_std ? sbp->kbp_gap_std[ctx] : NULL;
        if (gapped && k) printf("gapped %d %.17g %.17g %.17g %.17g\n", ctx, k->Lambda, k->K, k->logK, k->H);
        if (sbp->kbp_std[ctx]) {
            double a, b; Blast_GetNuclAlphaBeta(reward, penalty, go, ge, sbp->kbp_std[ctx], gapped, &a, &b);
            printf("alphabeta %d %.17g %.17g\n", ctx, a, b);
        }
    }
    /* effective lengths */
    BlastEffectiveLengthsOptions *eo; BlastEffectiveLengthsOptionsNew(&eo);
    BlastEffectiveLengthsParameters *ep; BlastEffectiveLengthsParametersNew(eo, dblen, nseqs, &ep);
    if (getenv("SEARCHSP")) { eo->num_searchspaces = 1; eo->searchsp_eff = calloc(1, sizeof(Int8)); eo->searchsp_eff[0] = atoll(getenv("SEARCHSP")); }
    if (getenv("DBSIZE")) eo->db_length = atoll(getenv("DBSIZE"));
    st = BLAST_CalcEffLengths(eBlastTypeBlastn, so, ep, sbp, qi, &msg);
    for (int ctx = 0; ctx < 2; ctx++) printf("efflen %d adj %d searchsp %lld\n", ctx, qi->contexts[ctx].length_adjustment, (long long)qi->contexts[ctx].eff_searchsp);
    return 0;
}
