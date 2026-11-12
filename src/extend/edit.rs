//! Edit scripts: BLAST's operation codes, ALIGN_EX's per-cell script
//! bytes, preliminary edit blocks and the finished gapped alignment
//! (shared by the traceback, the SIMD lanes and the greedy aligner).

/// Edit operations, with BLAST's `EGapAlignOpType` values.
pub const OP_DEL: u8 = 0;
pub const OP_SUB: u8 = 3;
pub const OP_INS: u8 = 6;
pub(crate) const OP_INVALID: u8 = 8;

/// ALIGN_EX's per-cell script: an operation plus "extend the gap" flags.
pub(crate) const SCRIPT_GAP_IN_A: u8 = OP_DEL;
pub(crate) const SCRIPT_GAP_IN_B: u8 = OP_INS;
pub(crate) const SCRIPT_OP_MASK: u8 = 0x07;
pub(crate) const SCRIPT_EXTEND_GAP_A: u8 = 0x10;
pub(crate) const SCRIPT_EXTEND_GAP_B: u8 = 0x40;

/// An edit script: (operation, count) runs in alignment order
/// (`GapEditScript`).
pub type EditScript = Vec<(u8, i32)>;

/// A preliminary edit block: runs appended one step at a time, merging a
/// step into the last run when the operation repeats
/// (`GapPrelimEditBlockAdd`).
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct Prelim {
    pub ops: Vec<(u8, i32)>,
}

impl Prelim {
    pub fn add(&mut self, op: u8) {
        match self.ops.last_mut() {
            Some(last) if last.0 == op => last.1 += 1,
            _ => self.ops.push((op, 1)),
        }
    }
    pub(crate) fn last_op(&self) -> u8 {
        self.ops.last().map_or(OP_INVALID, |o| o.0)
    }
}

/// A gapped alignment with traceback, context/subject coordinates
/// (`BlastGapAlignStruct` after `BLAST_GappedAlignmentWithTraceback`).
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Aligned {
    pub score: i32,
    pub q_start: i32,
    pub q_stop: i32,
    pub s_start: i32,
    pub s_stop: i32,
    pub edit: EditScript,
}
