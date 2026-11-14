//! Arrow column builders for one table, by schema.

use arrow_array::builder::{Float64Builder, Int32Builder, Int64Builder, StringBuilder, UInt32Builder};
use arrow_array::{ArrayRef, RecordBatch};
use arrow_schema::{DataType, SchemaRef};
use std::sync::Arc;

pub enum ColB {
    U32(UInt32Builder),
    I32(Int32Builder),
    I64(Int64Builder),
    F64(Float64Builder),
    Str(StringBuilder),
}

impl ColB {
    fn new(t: &DataType) -> Result<ColB, String> {
        Ok(match t {
            DataType::UInt32 => ColB::U32(UInt32Builder::new()),
            DataType::Int32 => ColB::I32(Int32Builder::new()),
            DataType::Int64 => ColB::I64(Int64Builder::new()),
            DataType::Float64 => ColB::F64(Float64Builder::new()),
            DataType::Utf8 => ColB::Str(StringBuilder::new()),
            t => return Err(format!("unsupported column type {t}")),
        })
    }

    fn finish(&mut self) -> ArrayRef {
        match self {
            ColB::U32(b) => Arc::new(b.finish()),
            ColB::I32(b) => Arc::new(b.finish()),
            ColB::I64(b) => Arc::new(b.finish()),
            ColB::F64(b) => Arc::new(b.finish()),
            ColB::Str(b) => Arc::new(b.finish()),
        }
    }

    #[inline]
    pub fn null(&mut self) {
        match self {
            ColB::U32(b) => b.append_null(),
            ColB::I32(b) => b.append_null(),
            ColB::I64(b) => b.append_null(),
            ColB::F64(b) => b.append_null(),
            ColB::Str(b) => b.append_null(),
        }
    }

    /// An integer into an integer column (u32 / i32 / i64), a float into a
    /// float column; `None` = null. Panics on a type mismatch (a bug).
    #[inline]
    pub fn int(&mut self, v: Option<i64>) {
        match (self, v) {
            (ColB::U32(b), v) => b.append_option(v.map(|x| x as u32)),
            (ColB::I32(b), v) => b.append_option(v.map(|x| x as i32)),
            (ColB::I64(b), v) => b.append_option(v),
            (c, None) => c.null(),
            _ => panic!("integer into a non-integer column"),
        }
    }

    #[inline]
    pub fn f64(&mut self, v: Option<f64>) {
        match self {
            ColB::F64(b) => b.append_option(v),
            _ => panic!("float into a non-float column"),
        }
    }

    #[inline]
    pub fn str(&mut self, v: Option<&str>) {
        match self {
            ColB::Str(b) => b.append_option(v),
            _ => panic!("text into a non-text column"),
        }
    }

    #[inline]
    pub fn bytes(&mut self, v: &[u8]) {
        // letters, digits and IUPAC codes: ASCII
        self.str(Some(std::str::from_utf8(v).expect("ASCII")))
    }
}

/// Builders for every column of `schema`, in its order.
pub struct Builders {
    pub schema: SchemaRef,
    pub cols: Vec<ColB>,
    pub rows: usize,
}

impl Builders {
    pub fn new(schema: SchemaRef) -> Result<Self, String> {
        let cols = schema.fields().iter().map(|f| ColB::new(f.data_type())).collect::<Result<_, _>>()?;
        Ok(Builders { schema, cols, rows: 0 })
    }

    pub fn index(&self, name: &str) -> Option<usize> {
        self.schema.index_of(name).ok()
    }

    /// The rows so far as a batch; the builders start over.
    pub fn take(&mut self) -> Result<RecordBatch, String> {
        let arrays: Vec<ArrayRef> = self.cols.iter_mut().map(|c| c.finish()).collect();
        self.rows = 0;
        RecordBatch::try_new(self.schema.clone(), arrays).map_err(|e| e.to_string())
    }
}
