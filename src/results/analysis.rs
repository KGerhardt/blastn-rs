//! The usual questions about a result file, as tables; writing, converting
//! and merging files.

use arrow_array::cast::AsArray;
use arrow_array::types::Float64Type;
use arrow_array::{Array, ArrayRef, RecordBatch, StringArray, UInt32Array};
use arrow_schema::{DataType, Field, Schema, SchemaRef};
use std::collections::HashMap;
use std::path::Path;
use std::sync::Arc;

use super::{Filter, Format, Results, schema};
use crate::output::store::build::Builders;

/// All rows passing `f` as one batch (`extra`: columns read besides
/// `f.columns`, dropped again by the caller's projection).
fn gather(res: &Results, f: &Filter, extra: &[&str]) -> Result<(RecordBatch, usize), String> {
    let mut f = f.clone();
    let mut keep = 0;
    if let Some(cols) = f.columns.as_mut() {
        keep = cols.len();
        for e in extra {
            if res.has(e) && !cols.iter().any(|c| c == e) {
                cols.push(e.to_string());
            }
        }
    }
    let batches = res.read(&f)?;
    let s = match batches.first() {
        Some(b) => b.schema(),
        None => return Err("no rows".into()),
    };
    let b = arrow_select::concat::concat_batches(&s, &batches).map_err(|e| e.to_string())?;
    let keep = if f.columns.is_some() { keep } else { b.num_columns() };
    Ok((b, keep))
}

/// The subject id column a file has (`sseqid`, else `saccver`, else `sacc`).
fn subject_key(res: &Results) -> Result<&'static str, String> {
    ["sseqid", "saccver", "sacc"].into_iter().find(|c| res.has(c)).ok_or_else(|| "the file has no subject id column".into())
}

fn query_key(res: &Results) -> Result<&'static str, String> {
    ["qseqid", "qaccver", "qacc"].into_iter().find(|c| res.has(c)).ok_or_else(|| "the file has no query id column".into())
}

fn f64s(b: &RecordBatch, c: &str) -> Option<arrow_array::Float64Array> {
    b.column_by_name(c).map(|a| a.as_primitive::<Float64Type>().clone())
}

fn strs(b: &RecordBatch, c: &str) -> Option<StringArray> {
    b.column_by_name(c).map(|a| a.as_string::<i32>().clone())
}

/// The best `n` rows of each query: highest bit score first, then lowest
/// e-value, then BLAST's own order (for blast-rs files, BLAST's ranking:
/// `n = 1` is each query's first row). `per_subject`: the best `n`
/// subjects, one row (its best HSP) each.
pub fn best_hits(res: &Results, f: &Filter, n: usize, per_subject: bool) -> Result<RecordBatch, String> {
    let sk = subject_key(res)?;
    let (b, keep) = match gather(res, f, &["run", "query_index", "bitscore", "evalue", sk]) {
        Ok(x) => x,
        Err(e) if e == "no rows" => return Ok(RecordBatch::new_empty(res.schema())),
        Err(e) => return Err(e),
    };
    let run = super::u32s(&b, "run").ok_or("no run column")?;
    let qi = super::u32s(&b, "query_index").ok_or("no query_index column")?;
    let bits = f64s(&b, "bitscore");
    let ev = f64s(&b, "evalue");
    let subj = strs(&b, sk).unwrap();
    let val = |a: &Option<arrow_array::Float64Array>, i: usize, d: f64| a.as_ref().filter(|a| a.is_valid(i)).map_or(d, |a| a.value(i));
    let mut idx: Vec<usize> = (0..b.num_rows()).collect();
    idx.sort_by(|&x, &y| {
        (run.value(x), qi.value(x))
            .cmp(&(run.value(y), qi.value(y)))
            .then(val(&bits, y, f64::NEG_INFINITY).total_cmp(&val(&bits, x, f64::NEG_INFINITY)))
            .then(val(&ev, x, f64::INFINITY).total_cmp(&val(&ev, y, f64::INFINITY)))
            .then(x.cmp(&y))
    });
    let mut out: Vec<u32> = Vec::new();
    let mut seen: std::collections::HashSet<&str> = Default::default();
    let mut cur = None;
    let mut taken = 0;
    for i in idx {
        let key = (run.value(i), qi.value(i));
        if cur != Some(key) {
            cur = Some(key);
            taken = 0;
            seen.clear();
        }
        if taken >= n {
            continue;
        }
        if per_subject && !seen.insert(subj.value(i)) {
            continue;
        }
        out.push(i as u32);
        taken += 1;
    }
    let t = arrow_select::take::take_record_batch(&b, &UInt32Array::from(out)).map_err(|e| e.to_string())?;
    t.project(&(0..keep).collect::<Vec<_>>()).map_err(|e| e.to_string())
}

/// Covered bases of intervals (1-based inclusive, either orientation).
fn covered(mut v: Vec<(u32, u32)>) -> u64 {
    v.sort_unstable();
    let (mut total, mut end) = (0u64, 0u32);
    for (a, b) in v {
        if a > end {
            total += (b - a + 1) as u64;
            end = b;
        } else if b > end {
            total += (b - end) as u64;
            end = b;
        }
    }
    total
}

fn table(fields: Vec<(&str, DataType)>) -> SchemaRef {
    Arc::new(Schema::new(fields.into_iter().map(|(n, t)| Field::new(n, t, true)).collect::<Vec<_>>()))
}

/// Per subject: how many queries and HSPs hit it, the best e-value and
/// bit score, and how much of it the HSPs cover (bases, and the fraction
/// of `slen`). Ordered by run, then best bit score.
pub fn subject_summary(res: &Results, f: &Filter) -> Result<RecordBatch, String> {
    let sk = subject_key(res)?;
    let s = table(vec![("run", DataType::UInt32), (sk, DataType::Utf8), ("slen", DataType::UInt32),
                       ("queries", DataType::UInt32), ("hsps", DataType::UInt32), ("best_evalue", DataType::Float64),
                       ("best_bitscore", DataType::Float64), ("covered", DataType::UInt32), ("coverage", DataType::Float64)]);
    let mut f = f.clone();
    f.columns = Some(["run", "query_index", sk, "slen", "sstart", "send", "evalue", "bitscore"]
        .iter().filter(|c| res.has(c)).map(|c| c.to_string()).collect());
    #[derive(Default)]
    struct Acc {
        slen: Option<u32>,
        queries: std::collections::HashSet<u32>,
        hsps: u32,
        ev: Option<f64>,
        bits: Option<f64>,
        iv: Vec<(u32, u32)>,
        /// where the subject first appears in BLAST's order: (query
        /// index, row); rows may come in any query order
        first: (u32, u64),
    }
    let mut acc: HashMap<(u32, String), Acc> = HashMap::new();
    let mut order: Vec<(u32, String)> = Vec::new();
    let mut seq = 0u64;
    for b in res.scan(&f)? {
        let b = b?;
        let (run, qi, id) = (super::u32s(&b, "run").unwrap(), super::u32s(&b, "query_index").unwrap(), strs(&b, sk).unwrap());
        let (slen, ss, se) = (super::u32s(&b, "slen"), super::u32s(&b, "sstart"), super::u32s(&b, "send"));
        let (ev, bits) = (f64s(&b, "evalue"), f64s(&b, "bitscore"));
        for i in 0..b.num_rows() {
            let k = (run.value(i), id.value(i).to_string());
            seq += 1;
            let a = acc.entry(k.clone()).or_insert_with(|| {
                order.push(k);
                Acc { first: (u32::MAX, 0), ..Default::default() }
            });
            if qi.value(i) < a.first.0 {
                a.first = (qi.value(i), seq);
            }
            a.slen = slen.as_ref().filter(|x| x.is_valid(i)).map(|x| x.value(i)).or(a.slen);
            a.queries.insert(qi.value(i));
            a.hsps += 1;
            if let Some(e) = ev.as_ref().filter(|x| x.is_valid(i)) {
                a.ev = Some(a.ev.map_or(e.value(i), |v| v.min(e.value(i))));
            }
            if let Some(e) = bits.as_ref().filter(|x| x.is_valid(i)) {
                a.bits = Some(a.bits.map_or(e.value(i), |v| v.max(e.value(i))));
            }
            if let (Some(x), Some(y)) = (&ss, &se) {
                let (p, q) = (x.value(i), y.value(i));
                a.iv.push((p.min(q), p.max(q)));
            }
        }
    }
    order.sort_by(|x, y| {
        x.0.cmp(&y.0)
            .then(acc[y].bits.unwrap_or(f64::NEG_INFINITY).total_cmp(&acc[x].bits.unwrap_or(f64::NEG_INFINITY)))
            .then(acc[x].first.cmp(&acc[y].first))
    });
    let mut bl = Builders::new(s)?;
    for k in order {
        let a = acc.remove(&k).unwrap();
        let cov = covered(a.iv);
        let c = &mut bl.cols;
        c[0].int(Some(k.0 as i64));
        c[1].str(Some(&k.1));
        c[2].int(a.slen.map(|x| x as i64));
        c[3].int(Some(a.queries.len() as i64));
        c[4].int(Some(a.hsps as i64));
        c[5].f64(a.ev);
        c[6].f64(a.bits);
        c[7].int(Some(cov as i64));
        c[8].f64(a.slen.filter(|&l| l > 0).map(|l| cov as f64 / l as f64));
        bl.rows += 1;
    }
    bl.take()
}

/// Per query (every searched query when the file has its queries table,
/// else those with hits): its subjects and HSPs, the best e-value and bit
/// score, and how much of it the HSPs cover (bases, and the fraction of
/// `qlen`).
pub fn query_coverage(res: &Results, f: &Filter) -> Result<RecordBatch, String> {
    let qk = query_key(res)?;
    let sk = subject_key(res)?;
    let s = table(vec![("run", DataType::UInt32), ("query_index", DataType::UInt32), (qk, DataType::Utf8),
                       ("qlen", DataType::UInt32), ("subjects", DataType::UInt32), ("hsps", DataType::UInt32),
                       ("best_evalue", DataType::Float64), ("best_bitscore", DataType::Float64),
                       ("covered", DataType::UInt32), ("coverage", DataType::Float64)]);
    #[derive(Default)]
    struct Acc {
        id: String,
        qlen: Option<u32>,
        subjects: std::collections::HashSet<String>,
        hsps: u32,
        ev: Option<f64>,
        bits: Option<f64>,
        iv: Vec<(u32, u32)>,
    }
    let mut acc: std::collections::BTreeMap<(u32, u32), Acc> = Default::default();
    // every searched query first (none filtered by id unless asked)
    for b in res.queries()? {
        let (run, qi, id, ql) = (super::u32s(&b, "run").unwrap(), super::u32s(&b, "query_index").unwrap(),
                                 strs(&b, "qseqid").unwrap(), super::u32s(&b, "qlen").unwrap());
        for i in 0..b.num_rows() {
            if f.queries.as_ref().is_some_and(|q| !q.iter().any(|x| x == id.value(i))) {
                continue;
            }
            acc.insert((run.value(i), qi.value(i)),
                       Acc { id: id.value(i).into(), qlen: ql.is_valid(i).then(|| ql.value(i)), ..Default::default() });
        }
    }
    let mut f = f.clone();
    f.columns = Some(["run", "query_index", qk, sk, "qlen", "qstart", "qend", "evalue", "bitscore"]
        .iter().filter(|c| res.has(c)).map(|c| c.to_string()).collect());
    for b in res.scan(&f)? {
        let b = b?;
        let (run, qi, id, sid) = (super::u32s(&b, "run").unwrap(), super::u32s(&b, "query_index").unwrap(),
                                  strs(&b, qk).unwrap(), strs(&b, sk).unwrap());
        let (ql, qs, qe) = (super::u32s(&b, "qlen"), super::u32s(&b, "qstart"), super::u32s(&b, "qend"));
        let (ev, bits) = (f64s(&b, "evalue"), f64s(&b, "bitscore"));
        for i in 0..b.num_rows() {
            let a = acc.entry((run.value(i), qi.value(i))).or_default();
            if a.id.is_empty() {
                a.id = id.value(i).into();
            }
            a.qlen = a.qlen.or(ql.as_ref().filter(|x| x.is_valid(i)).map(|x| x.value(i)));
            a.subjects.insert(sid.value(i).to_string());
            a.hsps += 1;
            if let Some(e) = ev.as_ref().filter(|x| x.is_valid(i)) {
                a.ev = Some(a.ev.map_or(e.value(i), |v| v.min(e.value(i))));
            }
            if let Some(e) = bits.as_ref().filter(|x| x.is_valid(i)) {
                a.bits = Some(a.bits.map_or(e.value(i), |v| v.max(e.value(i))));
            }
            if let (Some(x), Some(y)) = (&qs, &qe) {
                a.iv.push((x.value(i).min(y.value(i)), x.value(i).max(y.value(i))));
            }
        }
    }
    let mut bl = Builders::new(s)?;
    for ((run, qi), a) in acc {
        let cov = covered(a.iv);
        let c = &mut bl.cols;
        c[0].int(Some(run as i64));
        c[1].int(Some(qi as i64));
        c[2].str(Some(&a.id));
        c[3].int(a.qlen.map(|x| x as i64));
        c[4].int(Some(a.subjects.len() as i64));
        c[5].int(Some(a.hsps as i64));
        c[6].f64(a.ev);
        c[7].f64(a.bits);
        c[8].int(Some(cov as i64));
        c[9].f64(a.qlen.filter(|&l| l > 0).map(|l| cov as f64 / l as f64));
        bl.rows += 1;
    }
    bl.take()
}

/// Writes tables into a result file (`fmt`; else from `path`'s extension);
/// `queries` `None`: no queries table.
pub fn write(path: &Path, fmt: Option<Format>, hits_schema: SchemaRef,
             hits: impl Iterator<Item = Result<RecordBatch, String>>, queries: Option<&[RecordBatch]>,
             meta: &HashMap<String, String>) -> Result<(), String> {
    let fmt = match fmt.or_else(|| Format::from_path(path)) {
        Some(f) => f,
        None => return Err(format!("{}: say the format (parquet, arrow, sqlite) or use its extension", path.display())),
    };
    let mut kv: Vec<(String, String)> =
        meta.iter().filter(|(k, _)| k.starts_with("blast_rs.") && *k != schema::KEY_TABLE && *k != schema::KEY_ORDER)
            .map(|(k, v)| (k.clone(), v.clone())).collect();
    kv.sort();
    let start: HashMap<String, String> = kv.iter().cloned().collect();
    let hs = Arc::new(hits_schema.as_ref().clone().with_metadata(start.clone()));
    let qnames: Vec<&str> = schema::QUERIES.iter().map(|c| c.0).collect();
    let qs = schema::schema(&qnames, start)?;
    let mut sink = crate::output::store::sink::create(fmt, path, hs.clone(), queries.is_some().then(|| qs.clone()))?;
    let plain = |s: &SchemaRef| Arc::new(s.as_ref().clone().with_metadata(HashMap::<String, String>::new()));
    let (hs0, qs0) = (plain(&hs), plain(&qs));
    for b in hits {
        let b = b?;
        sink.hits(&b.with_schema(hs0.clone()).map_err(|e| e.to_string())?)?;
    }
    for b in queries.unwrap_or_default() {
        sink.queries(&b.clone().with_schema(qs0.clone()).map_err(|e| e.to_string())?)?;
    }
    sink.finish(&kv)
}

/// Copies a result file into another format (or the same): every column,
/// row and metadata entry, unchanged.
pub fn convert(res: &Results, path: &Path, fmt: Option<Format>) -> Result<(), String> {
    let q = res.queries()?;
    let q = res.has_queries().then_some(q.as_slice());
    write(path, fmt, res.schema(), res.scan(&Filter::default())?, q, res.metadata())
}

/// `b` with `schema`'s columns (absent ones null) and `run` shifted by
/// `offset`.
fn widen(b: &RecordBatch, s: &SchemaRef, offset: u32) -> Result<RecordBatch, String> {
    let n = b.num_rows();
    let cols: Vec<ArrayRef> = s
        .fields()
        .iter()
        .map(|f| match b.column_by_name(f.name()) {
            Some(a) if f.name() == "run" => {
                let r = a.as_primitive::<arrow_array::types::UInt32Type>();
                Arc::new(r.iter().map(|v| v.map(|x| x + offset)).collect::<UInt32Array>()) as ArrayRef
            }
            Some(a) => a.clone(),
            None => arrow_array::new_null_array(f.data_type(), n),
        })
        .collect();
    RecordBatch::try_new(s.clone(), cols).map_err(|e| e.to_string())
}

/// Merges result files into one: the union of their columns (null where a
/// file lacks one), each file's runs renumbered after the previous files'
/// (the `run` column and `blast_rs.runs` agree).
pub fn merge(inputs: &[Results], path: &Path, fmt: Option<Format>) -> Result<(), String> {
    let mut names: Vec<String> = Vec::new();
    for r in inputs {
        names.extend(r.column_names());
    }
    schema::canonical_order(&mut names);
    let refs: Vec<&str> = names.iter().map(|s| s.as_str()).collect();
    let s = schema::schema(&refs, HashMap::new())?;
    let qnames: Vec<&str> = schema::QUERIES.iter().map(|c| c.0).collect();
    let qs = schema::schema(&qnames, HashMap::new())?;
    let mut runs: Vec<serde_json::Value> = Vec::new();
    let mut offsets = Vec::new();
    for r in inputs {
        offsets.push(runs.len() as u32);
        let mut rr = r.runs();
        if rr.is_empty() {
            rr.push(serde_json::json!({"source": "unknown", "path": r.path().display().to_string()}));
        }
        runs.extend(rr);
    }
    // a queries table only when every input has one (a partial one would
    // tell some runs' no-hit queries and not others')
    let all_q = inputs.iter().all(|r| r.has_queries());
    let mut q = Vec::new();
    for (r, &o) in inputs.iter().zip(&offsets).filter(|_| all_q) {
        for b in r.queries()? {
            q.push(widen(&b, &qs, o)?);
        }
    }
    let mut meta = HashMap::new();
    meta.insert(schema::KEY_SCHEMA.to_string(), schema::SCHEMA_VERSION.to_string());
    meta.insert(schema::KEY_RUNS.to_string(), serde_json::Value::Array(runs).to_string());
    let mut iters: Vec<Box<dyn Iterator<Item = Result<RecordBatch, String>>>> = Vec::new();
    for (r, &o) in inputs.iter().zip(&offsets) {
        let s2 = s.clone();
        iters.push(Box::new(r.scan(&Filter::default())?.map(move |b| widen(&b?, &s2, o))));
    }
    write(path, fmt, s, iters.into_iter().flatten(), all_q.then_some(q.as_slice()), &meta)
}

/// How two result files differ (empty: the same columns, types, rows,
/// queries and `blast_rs.*` metadata).
pub fn differences(a: &Results, b: &Results) -> Result<Vec<String>, String> {
    let mut d = Vec::new();
    let all = |r: &Results, q: bool| -> Result<Option<RecordBatch>, String> {
        let v = if q { r.queries()? } else { r.read(&Filter::default())? };
        match v.first() {
            None => Ok(None),
            Some(f) => Ok(Some(arrow_select::concat::concat_batches(&f.schema(), &v).map_err(|e| e.to_string())?)),
        }
    };
    let plain = |s: SchemaRef| s.as_ref().clone().with_metadata(HashMap::<String, String>::new());
    if plain(a.schema()) != plain(b.schema()) {
        d.push(format!("columns differ: {:?} vs {:?}", a.schema().fields(), b.schema().fields()));
    }
    if a.has_queries() != b.has_queries() {
        d.push(format!("queries table: {} vs {}", a.has_queries(), b.has_queries()));
    }
    for (q, what) in [(false, "hits"), (true, "queries")] {
        let (x, y) = (all(a, q)?, all(b, q)?);
        let rows = |r: &Option<RecordBatch>| r.as_ref().map_or(0, |r| r.num_rows());
        if rows(&x) != rows(&y) {
            d.push(format!("{what}: {} vs {} rows", rows(&x), rows(&y)));
            continue;
        }
        if let (Some(x), Some(y)) = (x, y) {
            for (i, f) in x.schema().fields().iter().enumerate() {
                match y.column_by_name(f.name()) {
                    Some(c) if c.as_ref() == x.column(i).as_ref() => {}
                    Some(_) => d.push(format!("{what}: column {} differs", f.name())),
                    None => d.push(format!("{what}: column {} missing", f.name())),
                }
            }
        }
    }
    let kv = |r: &Results| {
        let mut v: Vec<(String, String)> = r.metadata().iter()
            .filter(|(k, _)| k.starts_with("blast_rs.") && *k != schema::KEY_TABLE && *k != schema::KEY_ORDER)
            .map(|(k, v)| (k.clone(), v.clone())).collect();
        v.sort();
        v
    };
    if kv(a) != kv(b) {
        d.push(format!("metadata differs: {:?} vs {:?}", kv(a), kv(b)));
    }
    Ok(d)
}
