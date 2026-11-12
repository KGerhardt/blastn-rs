//! seedscan: the blastn engine's preliminary stages for a blastn command
//! line (src/blastn/engine.rs, run prelim-only), written as the
//! instrumented blastn's RMB_DIGEST lines:
//!
//!   I  the first setup's lookup table (table, lut, step, scanner, ...)
//!   batch qlen oid seeds seed_hash exts ext_hash saved   (per subject chunk)
//!   G  oid inits in_hash tries try_hash hsps out_hash xdrop go ge sep greedy cut_lo cut_hi cut_hash
//!
//! Scope (docs/research/seed_scan_findings.md): run BLAST with BATCH_SIZE large so
//! the query file is one batch. SEEDSCAN_PROGRAM=rmblastn resolves the
//! command line as RMBlast's rmblastn program.

use blast_rs::engine::{self, ChunkDigest, Observer, RunOptions};
use blast_rs::cli::frontend;
use blast_rs::engine::observer::mix;
use blast_rs::extend::gapped::{GappedParams, Hsp, InitHsp, Try};
use std::{env, process::exit, time::Instant};

fn die(msg: impl std::fmt::Display) -> ! {
    eprintln!("seedscan: {msg}");
    exit(2);
}

struct Printer {
    task: String,
    first: bool,
    seeds: u64,
}

impl Observer for Printer {
    const DIGESTS: bool = true;

    fn lookup(&mut self, p: &blast_rs::seed::scan::Plan) {
        if !self.first {
            return;
        }
        self.first = false;
        println!(
            "I\ttask={}\tword_size={}\ttable={:?}\tlut={}\tstep={}\tscanner={}\textender={}\tapprox={}\tmax_q_off={}\ttemplates={}",
            self.task,
            p.word_size,
            p.table,
            p.lut,
            p.step,
            p.scanner,
            p.extender_name,
            p.approx,
            p.max_q_off,
            p.templates.iter().map(|t| t.name).collect::<Vec<_>>().join(",")
        );
    }

    fn chunk(&mut self, d: &ChunkDigest) {
        self.seeds += d.seeds;
        println!("{}\t{}\t{}\t{}\t{:016x}\t{}\t{:016x}\t{}", d.batch, d.qlen, d.oid, d.seeds, d.seed_hash, d.exts,
                 d.ext_hash, d.saved);
    }

    fn gapped(&mut self, oid: usize, inits: &[InitHsp], tries: &[Try], hsps: &[Hsp], gp: &GappedParams,
              cut: (i32, i32, u64)) {
        let h_in = inits.iter().fold(0u64, |h, i| {
            [i.q_off, i.s_off, i.q_start, i.s_start, i.length, i.score].iter().fold(h, |h, &v| mix(h, v as u32))
        });
        let h_try = tries.iter().fold(0u64, |h, t| {
            [t.index, t.context, t.q_off, t.s_off, t.score, t.q_start, t.q_stop, t.s_start, t.s_stop, t.saved as i32]
                .iter()
                .fold(h, |h, &v| mix(h, v as u32))
        });
        let h_out = hsps.iter().fold(0u64, |h, x| {
            [x.context, x.score, x.q_off, x.q_end, x.s_off, x.s_end, x.q_gapped_start, x.s_gapped_start]
                .iter()
                .fold(h, |h, &v| mix(h, v as u32))
        });
        println!(
            "G\t{oid}\t{}\t{h_in:016x}\t{}\t{h_try:016x}\t{}\t{h_out:016x}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{:016x}",
            inits.len(),
            tries.len(),
            hsps.len(),
            gp.x_dropoff,
            gp.gap_open,
            gp.gap_extend,
            gp.min_diag_separation,
            gp.greedy.is_some() as i32,
            cut.0,
            cut.1,
            cut.2
        );
    }
}

fn main() {
    let argv: Vec<String> = env::args().skip(1).collect();
    let program = match env::var("SEEDSCAN_PROGRAM").as_deref() {
        Ok("rmblastn") => frontend::Program::Rmblastn,
        _ => frontend::Program::Blastn,
    };
    let res = frontend::resolve_program(program, &argv).unwrap_or_else(|r| die(r.msg));
    let t0 = Instant::now();
    let mut p = Printer { task: res.task.name().to_string(), first: true, seeds: 0 };
    engine::run(&res, RunOptions { prelim_only: true }, &mut p).unwrap_or_else(|e| die(e));
    // the gate parses this line: "build <t> scan <t> seeds <n>"
    eprintln!("seedscan: build 0s scan {:.3?} seeds {}", t0.elapsed(), p.seeds);
}
