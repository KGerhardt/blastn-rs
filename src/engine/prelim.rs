//! The preliminary stage's per-chunk work: one subject chunk's seeds,
//! initial HSPs and unpacked bases, between the scan and the gapped waves.

#![allow(unused_imports)]
use super::*;

/// One subject chunk between the two phases of a group (`run_on`).
pub(crate) struct ChunkWork {
    pub(crate) offset: i32,
    pub(crate) overlap: i32,
    pub(crate) clen: usize,
    pub(crate) unpacked: Option<Vec<u8>>,
    pub(crate) inits: Vec<InitHsp>,
    pub(crate) digest: Option<ChunkDigest>,
    pub(crate) had_inits: bool,
    /// the gapped DPs ran in the group's lanes
    pub(crate) in_lanes: bool,
}

/// Readable padding around an unpacked subject chunk (the SIMD ungapped
/// kernel reads fixed-width blocks past both ends).
pub(crate) const PAD: usize = crate::seq::packed::PAD;

/// A subject chunk's 2-bit bases unpacked to one byte each, with `PAD`
/// zero bytes before and after.
pub(crate) fn unpack_padded(packed: &[u8], len: usize) -> Vec<u8> {
    let mut v = Vec::with_capacity(len + 2 * PAD);
    v.resize(PAD, 0);
    v.extend((0..len).map(|i| crate::seq::packed::base_at(packed, i)));
    v.resize(len + 2 * PAD, 0);
    v
}

/// One setup's preliminary search over every subject: the scan and the
/// ungapped stage per subject chunk (diagonal state carried in order), the
/// gapped stage in SIMD waves per group of subjects, each subject's chunk
/// merge, prelim e-values and reap, and the HSP writer. `dg`: the digest
/// gates' (batch, last oid) count; `saved_total`: saved ungapped
/// extensions (the batch-size chain). `None` under `prelim_only`.
#[allow(clippy::too_many_arguments)]
pub(crate) fn run_setup(r: &Resolved, run: &Run, tgt: &Target, oids: &[usize], setup: &QueryBatch, bp: &BatchParams,
                        opts: RunOptions, obs: &mut impl Observer, dg: &mut (i64, i64), saved_total: &mut i64)
                        -> Result<Option<Vec<Vec<List<PHsp>>>>, String> {
    let o = &r.core;
    let q = &setup.query;
    let (matrix, user_matrix) = (run.matrix, &run.user_matrix);
    let (mut digest_batch, mut last_oid) = *dg;
    let nq = setup.records.len();
    let mut writer = Writer::new(o, nq, r.warts_and_all);
    let lookup = build_lookup(q, o, &setup.segments)?;
    obs.lookup(&lookup.plan);
    let (lut_wl, wl) = lookup.word_lengths();
    let wp = NaWordParams {
        word_length: wl as i32,
        lut_word_length: lut_wl as i32,
        window: o.window_size,
        scan_range: o.scan_range,
        masked_locations: wl > lut_wl && (lookup.plan.table == LutType::SmallNa || o.mask_at_hash),
        check_masks: true,
        exact_extension: user_matrix.is_some() || wl < 11,
    };
    let cut = NaCutoffs {
        x_dropoff: bp.context.x_dropoff.clone(),
        cutoff: bp.context.cutoff.clone(),
        reduced: bp.context.reduced_cutoff.clone(),
    };
    let mut wf = WordFinder::new(q, &lookup, wp, matrix, o.reward, o.penalty, cut.clone());
    if r.perf_mode {
        wf.exact_diagonals();
    }
    // measurement (M9 design): a shadow word finder running each
    // unit of subject chunks speculatively, compared with the real one
    let mut hs = hashstat::Stat::new(&mut wf, || WordFinder::new(q, &lookup, wp, matrix, o.reward, o.penalty,
                                                                cut.clone()));
    let first_ctx = usize::from(r.strand == Strand::Minus);
    let cuts = &bp.hit_cutoff[first_ctx..];
    let gs = GapSetup {
        gp: GappedParams {
            dp: matrix,
            gap_open: o.gap_open,
            gap_extend: o.gap_extend,
            x_dropoff: bp.gap_x_dropoff,
            cutoff: bp.hit_cutoff.clone(),
            min_diag_separation: o.min_diag_separation,
            greedy: (o.prelim_gap_ext == GREEDY).then_some(GreedyScoring {
                reward: o.reward,
                penalty: o.penalty,
                gap_open: o.gap_open,
                gap_extend: o.gap_extend,
            }),
        },
        cut: (*cuts.iter().min().unwrap(), *cuts.iter().max().unwrap(),
              cuts.iter().fold(0u64, |h, &c| mix(h, c as u32))),
    };
    let mut ws = gapped::Workspace::default();
    let cq = CompressedQuery::new(q);
    // Subjects run in groups: phase A scans each subject in order
    // (the word finder's diagonal state carries over), keeping each
    // chunk's seeds digest, initial HSPs and unpacked bases; phase B
    // runs the group's gapped DPs (in SIMD lanes when they are DPs,
    // gapped::run_subjects_waves, identical by construction), then
    // each subject's chunk merge and tail in the same order as one
    // subject at a time (observer events too).
    let lanes = o.gapped_calculation && gs.gp.greedy.is_none() && !opts.prelim_only;
    // Lanes run in waves (gapped::run_subjects_waves): one pending
    // extension per chunk per round, so no DP runs that BLAST's
    // containment test would skip; a round too small to fill a SIMD
    // register runs on the scalar DP.
    let mut lane_engine = crate::extend::gapped::lanes::Engine::default();
    const GROUP_BYTES: usize = 64 << 20;
    const GROUP_SUBJECTS: usize = 4096;
    let want_digests = digests(obs);
    let mut next_oid = 0usize;
    loop {
        let mut group: Vec<(usize, Vec<ChunkWork>)> = Vec::new();
        let mut group_bytes = 0usize;
        while next_oid < oids.len() && group_bytes < GROUP_BYTES && group.len() < GROUP_SUBJECTS {
            let oid = oids[next_oid];
            next_oid += 1;
            let packed = tgt.packed(oid);
            let (cks, masked) = tgt.subject_chunks(oid);
            let mut works = Vec::with_capacity(cks.len());
            for (c, overlap) in cks {
                if let Some(h) = hs.as_mut() {
                    h.chunk_start(&mut wf, c.length.max(0) as u64);
                }
                let s = &packed[c.offset as usize / 4..];
                let ranges = masked.then_some(&c.ranges[..]);
                // a hard-masked stretch can be empty (or, with
                // overlapping masks, of negative length)
                let clen = c.length.max(0) as usize;
                let (mut nseeds, mut sh, mut ne, mut eh, mut saved) = (0u64, 0u64, 0u64, 0u64, 0u64);
                let mut inits: Vec<InitHsp> = Vec::new();
                // the chunk unpacked and padded (PAD readable bytes
                // each side), made on its first seed when the word
                // finder extends exactly (the SIMD kernel reads it),
                // and reused by the gapped stage
                let mut unpacked: Option<Vec<u8>> = None;
                if clen > 0 {
                    lookup.scan(q, &cq, s, clen, ranges, |qo, so, range| {
                        if want_digests {
                            nseeds += 1;
                            sh = mix(mix(mix(sh, oid as u32), qo), so);
                        }
                        let view = if wp.exact_extension {
                            let b = unpacked.get_or_insert_with(|| unpack_padded(s, clen));
                            SubjectView { packed: s, len: clen, bases: Some(&b[PAD..PAD + clen]),
                                          padded: Some((&b[..], PAD)) }
                        } else {
                            SubjectView::packed(s, clen)
                        };
                        let real = wf.hit(&view, qo, so, range);
                        if let Some(h) = hs.as_mut() {
                            h.seed(&view, qo, so, range, real);
                        }
                        if let Some(e) = real {
                            if want_digests {
                                let mut x = eh;
                                for v in [e.q_off, e.s_off, e.saved as i32, e.q_start, e.s_start, e.length] {
                                    x = mix(x, v as u32);
                                }
                                eh = mix(x, e.score as u32);
                                ne += 1;
                            }
                            saved += e.saved as u64;
                            if e.saved {
                                inits.push(InitHsp { q_off: e.q_off, s_off: e.s_off, q_start: e.q_start,
                                                     s_start: e.s_start, length: e.length, score: e.score });
                            }
                        }
                    });
                }
                wf.subject_done_len(c.length);
                if let Some(h) = hs.as_mut() {
                    h.chunk_end(&wf, c.length);
                }
                if oid as i64 <= last_oid || digest_batch < 0 {
                    digest_batch += 1;
                }
                last_oid = oid as i64;
                *saved_total += saved as i64;
                let digest = (nseeds > 0).then(|| ChunkDigest { batch: digest_batch, qlen: q.blast_len(), oid,
                                                                seeds: nseeds, seed_hash: sh, exts: ne,
                                                                ext_hash: eh, saved });
                if o.gapped_calculation && !inits.is_empty() && unpacked.is_none() {
                    unpacked = Some(unpack_padded(s, clen));
                }
                group_bytes += unpacked.as_ref().map_or(0, |b| b.len());
                let had_inits = !inits.is_empty();
                works.push(ChunkWork { offset: c.offset, overlap, clen, unpacked, inits, digest, had_inits, in_lanes: false });
            }
            group.push((oid, works));
        }
        if group.is_empty() {
            break;
        }
        // phase B: the group's DPs in waves, in subject/chunk order
        let mut lane_results = if lanes {
            let mut subjects: Vec<(&[u8], Vec<InitHsp>)> = Vec::new();
            for (_, works) in group.iter_mut() {
                for w in works.iter_mut().filter(|w| w.had_inits) {
                    let b = w.unpacked.as_ref().unwrap();
                    subjects.push((&b[PAD..PAD + w.clen], std::mem::take(&mut w.inits)));
                }
            }
            let res = gapped::run_subjects_waves(&mut lane_engine, &mut ws, &gs.gp, q, &mut subjects);
            // the sorted initial HSPs go back to their chunks
            let back: Vec<Vec<InitHsp>> = subjects.into_iter().map(|(_, v)| v).collect();
            let mut back = back.into_iter();
            for (_, works) in group.iter_mut() {
                for w in works.iter_mut().filter(|w| w.had_inits && w.inits.is_empty()) {
                    w.inits = back.next().unwrap();
                    w.in_lanes = true;
                }
            }
            res.into_iter()
        } else {
            Vec::new().into_iter()
        };
        for (oid, works) in group {
            // the merged prelim list over the subject's chunks
            let mut combined: Option<Vec<Hsp>> = None;
            for mut w in works {
                if let Some(d) = &w.digest {
                    obs.chunk(d);
                }
                // s_BlastSearchEngineOneContext, per chunk: the
                // chunk's HSP list (gapped: purged and sorted;
                // ungapped: BLAST_GetUngappedHSPList), shifted to
                // subject coordinates and merged
                let mut chunk_hsps: Vec<Hsp> = Vec::new();
                if o.gapped_calculation && !w.inits.is_empty() {
                    let (tries, mut hsps) = if w.in_lanes {
                        lane_results.next().unwrap()
                    } else {
                        let b = w.unpacked.as_ref().unwrap();
                        w.inits.sort_by(gapped::compare_init);
                        gapped::run_subject::<false>(&mut ws, &gs.gp, q, &b[PAD..PAD + w.clen], &mut w.inits)
                    };
                    obs.gapped(oid, &w.inits, &tries, &hsps, &gs.gp, gs.cut);
                    if !opts.prelim_only && !hsps.is_empty() {
                        gapped::purge_common_endpoints(&mut hsps);
                        hsps.sort_by(gapped::cmp_score);
                        chunk_hsps = hsps;
                    }
                } else if !o.gapped_calculation && !w.inits.is_empty() && !opts.prelim_only {
                    w.inits.sort_by(gapped::compare_init);
                    chunk_hsps = gapped::ungapped_hsps(q, &w.inits);
                }
                if !chunk_hsps.is_empty() {
                    for h in chunk_hsps.iter_mut() {
                        h.s_off += w.offset;
                        h.s_end += w.offset;
                        h.s_gapped_start += w.offset;
                    }
                    gapped::merge_subject_chunk(&mut combined, chunk_hsps, w.offset, w.overlap,
                                                o.gapped_calculation);
                    // per-chunk Blast_HSPListSubjectBestHit on
                    // preliminary scores and extents: BLAST's, only
                    // under -warts-and-all (decisions.md); by default
                    // best-hit runs once, on final scores
                    // (s_FilterBlastResults)
                    let early = o.subject_besthit.filter(|_| r.warts_and_all);
                    if let (Some(rd), Some(v)) = (early, combined.as_mut()) {
                        subject_besthit(v, rd as i32, |h| (h.context, h.q_off, h.q_end),
                                        |c| q.contexts[c as usize].len as i32);
                    }
                }
            }
            let Some(subject_hsps) = combined else { continue };
            if opts.prelim_only || subject_hsps.is_empty() {
                continue;
            }
            // s_BlastSearchEngineCore: prelim e-values (round-down only
            // when gapped) and the e-value reap, on the preliminary
            // scores, ungapped searches included
            let prelim_e = |h: &Hsp| {
                let c = h.context as usize;
                params::evalue(bp.stats.karlin[c].as_ref(), h.score, bp.stats.eff_searchsp[c],
                               o.gapped_calculation && bp.round_down)
            };
            let mut list: Vec<PHsp> = subject_hsps
                .into_iter()
                .map(|h| PHsp { evalue: prelim_e(&h), h, num_ident: 0 })
                .filter(|p| !(p.evalue > o.expect_value))
                .collect();
            if !o.gapped_calculation && !list.is_empty() {
                // s_BlastSearchEngine, ungapped: re-evaluation with
                // ambiguities on the whole subject, e-values again
                let sb = tgt.blastna_search(oid as usize);
                let hsps: Vec<Hsp> = list.iter().map(|p| p.h).collect();
                list = traceback::reevaluate_ungapped_list(&matrix, &bp.context.cutoff, o.percent_identity, q,
                                                           setup.nomask.as_deref(), &sb, &hsps)
                    .into_iter()
                    .map(|t| {
                        let h = t.coords();
                        PHsp { evalue: prelim_e(&h), h, num_ident: t.num_ident }
                    })
                    .collect();
            }
            list.retain(|p| !(p.evalue > o.expect_value));
            if !o.gapped_calculation && o.query_cov_hsp_perc > 0.0 {
                // Blast_HSPListReapByQueryCoverage (ungapped: here too)
                list.retain(|p| {
                    let ql = q.contexts[p.h.context as usize].len as i32;
                    !(query_coverage(p.h.q_off, p.h.q_end, ql) < o.query_cov_hsp_perc)
                });
            }
            if list.is_empty() {
                continue;
            }
            obs.prelim(oid as u32, &list.iter().map(|p| p.h).collect::<Vec<_>>());
            writer.write(oid as u32, list, &|c| q.contexts[c as usize].len as i32);
        }
    }
    // the measurement's last unit closes here
    drop(hs);
    *dg = (digest_batch, last_oid);
    if opts.prelim_only {
        return Ok(None);
    }
    Ok(Some(writer.finish(nq)))
}
