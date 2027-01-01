//! Result tables as the Python poa's dataset scripts build and write them: rows of Python values
//! made into a pandas DataFrame, which types each column from its values, then (through
//! common/io_utils.py) merged into the table already on disk and written with integral columns
//! made integers. Checked against pandas 2.3.3, the golden environment's.

use std::collections::HashSet;
use std::fs;
use std::path::Path;

use anyhow::{Context, Result};

use crate::pyfmt;
use crate::tsv;

/// A Python value in a row: None, bool, int, float (NaN included) or str.
#[derive(Clone, Debug, PartialEq)]
pub enum V {
    Na,
    Bool(bool),
    Int(i64),
    Float(f64),
    Str(String),
}

impl V {
    pub fn str(s: impl Into<String>) -> V {
        V::Str(s.into())
    }

    /// `Some(s)` as a string, None as None.
    pub fn opt_str(s: Option<impl Into<String>>) -> V {
        s.map_or(V::Na, |s| V::Str(s.into()))
    }

    pub fn opt_int(n: Option<i64>) -> V {
        n.map_or(V::Na, V::Int)
    }

    pub fn opt_float(x: Option<f64>) -> V {
        x.map_or(V::Na, V::Float)
    }

    /// pandas' isna: None or a NaN float.
    pub fn is_na(&self) -> bool {
        matches!(self, V::Na) || matches!(self, V::Float(x) if x.is_nan())
    }

    /// The value as a number (an int, float or bool), else None.
    pub fn num(&self) -> Option<f64> {
        match self {
            V::Int(n) => Some(*n as f64),
            V::Float(x) => Some(*x),
            V::Bool(b) => Some(f64::from(u8::from(*b))),
            _ => None,
        }
    }

    pub fn as_str(&self) -> Option<&str> {
        if let V::Str(s) = self { Some(s) } else { None }
    }
}

/// A column's dtype.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Dtype {
    Int,
    Float,
    Bool,
    Object,
}

/// The dtype pandas gives a column of these values when it builds a frame from Python objects
/// (records, or the rows a groupby-apply stacks): lib.maybe_convert_objects. Any str: object;
/// bools alone: bool (with anything else, object); ints alone: int64; ints and floats, or
/// numbers with None: float64; only None: object; no values: object.
pub fn infer(vals: &[&V]) -> Dtype {
    let (mut none, mut b, mut i, mut f, mut s) = (false, false, false, false, false);
    for v in vals {
        match v {
            V::Na => none = true,
            V::Bool(_) => b = true,
            V::Int(_) => i = true,
            V::Float(_) => f = true,
            V::Str(_) => s = true,
        }
    }
    if s || (b && (none || i || f)) {
        Dtype::Object
    } else if b {
        Dtype::Bool
    } else if f || (i && none) {
        Dtype::Float
    } else if i {
        Dtype::Int
    } else {
        Dtype::Object
    }
}

/// A value as `to_csv` writes it from a column of `dtype` (missing values empty, floats as
/// Python's repr, ints in a float64 column as floats).
pub fn cell_text(v: &V, dtype: Dtype) -> String {
    if v.is_na() {
        return String::new();
    }
    match (v, dtype) {
        (V::Int(n), Dtype::Float) => pyfmt::repr(*n as f64),
        (V::Bool(b), _) => if *b { "True".into() } else { "False".into() },
        (V::Int(n), _) => n.to_string(),
        (V::Float(x), _) => pyfmt::repr(*x),
        (V::Str(s), _) => tsv::csv_field(s),
        (V::Na, _) => String::new(),
    }
}

/// `pd.to_numeric(..., errors="coerce")` of one value: a number, or None for NaN.
fn to_numeric(v: &V) -> Option<f64> {
    match v {
        V::Int(n) => Some(*n as f64),
        V::Float(x) if !x.is_nan() => Some(*x),
        // in an object column a bool coerces to 1.0 or 0.0 (pandas 2.3.3)
        V::Bool(b) => Some(f64::from(u8::from(*b))),
        V::Str(s) => {
            let t = s.trim();
            t.parse::<i64>().ok().map(|n| n as f64).or_else(|| pyfmt::pandas_float(t)).filter(|x| !x.is_nan())
        }
        _ => None,
    }
}

/// A column's cells as written: `tidy` applies io_utils._tidy_numeric_dtypes first (an object or
/// float64 column whose values are all integral numbers or missing - missing exactly where the
/// column was - is written as integers).
pub fn column_text(vals: &[&V], tidy: bool) -> Vec<String> {
    let dtype = infer(vals);
    if tidy && matches!(dtype, Dtype::Object | Dtype::Float) {
        let numeric: Vec<Option<f64>> = vals.iter().map(|v| to_numeric(v)).collect();
        let same_na = vals.iter().zip(&numeric).all(|(v, n)| v.is_na() == n.is_none());
        if same_na && numeric.iter().flatten().all(|x| x.fract() == 0.0) {
            return numeric.iter().map(|n| n.map_or(String::new(), |x| format!("{}", x as i64))).collect();
        }
    }
    vals.iter().map(|v| cell_text(v, dtype)).collect()
}

/// A table of Python values under named columns.
#[derive(Clone, Debug, Default)]
pub struct Table {
    pub cols: Vec<String>,
    pub rows: Vec<Vec<V>>,
}

impl Table {
    pub fn new(cols: &[&str]) -> Table {
        Table { cols: cols.iter().map(|c| c.to_string()).collect(), rows: Vec::new() }
    }

    pub fn idx(&self, col: &str) -> Option<usize> {
        self.cols.iter().position(|c| c == col)
    }

    /// `df.to_csv(sep="\t", index=False)` of the frame `pd.DataFrame(rows, columns=cols)` builds
    /// (each column typed from its values); `tidy` as io_utils.atomic_write_tsv.
    pub fn to_csv(&self, tidy: bool) -> String {
        let n = self.cols.len();
        let cols: Vec<Vec<String>> =
            (0..n).map(|c| column_text(&self.rows.iter().map(|r| &r[c]).collect::<Vec<_>>(), tidy)).collect();
        let mut s = self.cols.iter().map(|c| tsv::csv_field(c)).collect::<Vec<_>>().join("\t");
        s.push('\n');
        for r in 0..self.rows.len() {
            s += &cols.iter().map(|c| c[r].as_str()).collect::<Vec<_>>().join("\t");
            s.push('\n');
        }
        s
    }

    /// `pd.read_csv(path, sep="\t", dtype=str)`: every cell text, or None where pandas reads a
    /// missing value; blank lines skipped, short lines padded with missing values.
    pub fn read_str(path: &Path) -> Result<Table> {
        let text = fs::read_to_string(path).with_context(|| format!("reading {}", path.display()))?;
        let mut lines = text.lines().filter(|l| !l.is_empty());
        let Some(header) = lines.next() else { return Ok(Table::default()) };
        let cols: Vec<String> = header.split('\t').map(str::to_string).collect();
        let mut rows = Vec::new();
        for l in lines {
            let mut row: Vec<V> = l.split('\t').map(|f| if tsv::is_na(f) { V::Na } else { V::str(f) }).collect();
            row.resize(cols.len(), V::Na);
            rows.push(row);
        }
        Ok(Table { cols, rows })
    }

    /// The row's values in `cols`' order (missing for a column the table lacks).
    pub fn select(&self, row: &[V], cols: &[&str]) -> Vec<V> {
        cols.iter().map(|c| self.idx(c).map_or(V::Na, |i| row[i].clone())).collect()
    }

    /// The row's key: its values in `key_cols`, as text ("" where missing).
    pub fn key(&self, row: &[V], key_cols: &[&str]) -> Vec<String> {
        key_cols.iter().map(|c| self.idx(c).and_then(|i| row[i].as_str()).unwrap_or("").to_string()).collect()
    }
}

/// io_utils.load_existing: the table on disk (as text) and its keys; empty if there is none.
pub fn load_existing(path: &Path, key_cols: &[&str]) -> Result<(Table, HashSet<Vec<String>>)> {
    if !path.exists() {
        return Ok((Table::default(), HashSet::new()));
    }
    let t = Table::read_str(path)?;
    let keys = t.rows.iter().map(|r| t.key(r, key_cols)).collect();
    Ok((t, keys))
}

/// A file's modification time as Python's st_mtime holds it (seconds, a double).
pub fn mtime(path: &Path) -> Option<f64> {
    use std::os::unix::fs::MetadataExt;
    let m = fs::metadata(path).ok()?;
    Some(m.mtime() as f64 + m.mtime_nsec() as f64 * 1e-9)
}

/// io_utils.needs_recompute: always with --force or for a key not in the table yet; otherwise
/// only if the input is newer than the output (or either is missing).
pub fn needs_recompute(key: &[String], keys: &HashSet<Vec<String>>, output: &Path, input: &Path, force: bool) -> bool {
    if force || !keys.contains(key) {
        return true;
    }
    match (mtime(output), mtime(input)) {
        (Some(o), Some(i)) => i > o,
        _ => true,
    }
}

/// The rows as `pd.DataFrame(rows).to_dict("records")` gives them back: an int in a column that
/// pandas makes float64 (ints with None or floats) becomes a float.
pub fn typed(mut rows: Vec<Vec<V>>) -> Vec<Vec<V>> {
    let n = rows.first().map_or(0, Vec::len);
    for c in 0..n {
        if infer(&rows.iter().map(|r| &r[c]).collect::<Vec<_>>()) == Dtype::Float {
            for r in &mut rows {
                if let V::Int(i) = r[c] {
                    r[c] = V::Float(i as f64);
                }
            }
        }
    }
    rows
}

/// A frame's column as pandas holds it: its dtype, and its values with ints made floats in a
/// float64 column.
pub fn column(mut vals: Vec<V>) -> (Dtype, Vec<V>) {
    let dtype = infer(&vals.iter().collect::<Vec<_>>());
    if dtype == Dtype::Float {
        for v in &mut vals {
            if let V::Int(i) = *v {
                *v = V::Float(i as f64);
            }
        }
    }
    (dtype, vals)
}

/// `pd.concat` of frames' columns (as [`column`] makes them): int64 with int64 stays int64, with
/// float64 becomes float64 (ints made floats), bool with bool stays bool, anything else is
/// object (each value as it was). Columns of frames with no rows don't count.
pub fn concat_columns(cols: Vec<(Dtype, Vec<V>)>) -> (Dtype, Vec<V>) {
    let dtypes: Vec<Dtype> = cols.iter().filter(|(_, v)| !v.is_empty()).map(|(d, _)| *d).collect();
    let dtype = match dtypes.split_first() {
        None => cols.first().map_or(Dtype::Object, |c| c.0),
        Some((&first, rest)) => rest.iter().fold(first, |a, &b| match (a, b) {
            _ if a == b => a,
            (Dtype::Int, Dtype::Float) | (Dtype::Float, Dtype::Int) => Dtype::Float,
            _ => Dtype::Object,
        }),
    };
    let vals: Vec<V> = cols.into_iter().flat_map(|(_, v)| v).collect();
    if dtype == Dtype::Float { column(vals) } else { (dtype, vals) }
}

/// io_utils.merge_rows: the existing rows but those whose key a new row has, then the new rows
/// (typed as pandas types a frame of them), in `cols`' order.
pub fn merge_rows(existing: &Table, new: Vec<Vec<V>>, key_cols: &[&str], cols: &[&str]) -> Table {
    let new = typed(new);
    let mut out = Table::new(cols);
    if existing.rows.is_empty() || existing.cols.is_empty() {
        out.rows = new;
        return out;
    }
    if new.is_empty() {
        out.rows = existing.rows.iter().map(|r| existing.select(r, cols)).collect();
        return out;
    }
    let at: Vec<usize> = key_cols.iter().map(|k| cols.iter().position(|c| c == k).expect("key column")).collect();
    let new_keys: HashSet<Vec<String>> =
        new.iter().map(|r| at.iter().map(|&i| r[i].as_str().unwrap_or("").to_string()).collect()).collect();
    for r in &existing.rows {
        if !new_keys.contains(&existing.key(r, key_cols)) {
            out.rows.push(existing.select(r, cols));
        }
    }
    out.rows.extend(new);
    out
}

/// Writes `text` to `path` by way of `path.tmp` (io_utils.atomic_write_tsv), making the directory.
pub fn write_atomic(path: &Path, text: &str) -> Result<()> {
    if let Some(d) = path.parent() {
        fs::create_dir_all(d).with_context(|| format!("creating {}", d.display()))?;
    }
    let mut tmp = path.as_os_str().to_owned();
    tmp.push(".tmp");
    fs::write(&tmp, text).with_context(|| format!("writing {}", Path::new(&tmp).display()))?;
    fs::rename(&tmp, path).with_context(|| format!("writing {}", path.display()))?;
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    fn texts(vals: &[V], tidy: bool) -> Vec<String> {
        column_text(&vals.iter().collect::<Vec<_>>(), tidy)
    }

    #[test]
    fn columns_typed_as_pandas() {
        // ints with None: float64, written as floats; tidied back to integers
        let v = [V::Int(1), V::Na];
        assert_eq!(texts(&v, false), ["1.0", ""]);
        assert_eq!(texts(&v, true), ["1", ""]);
        // integral strings become integers when tidied; others stay as they are
        assert_eq!(texts(&[V::str("007"), V::Na], true), ["7", ""]);
        assert_eq!(texts(&[V::str("0.5"), V::str("2")], true), ["0.5", "2"]);
        assert_eq!(texts(&[V::str("true"), V::Na], true), ["true", ""]);
        // bools with None are an object column; bools alone a bool one
        assert_eq!(texts(&[V::Bool(true), V::Na], false), ["True", ""]);
        assert_eq!(infer(&[&V::Bool(true), &V::Na]), Dtype::Object);
        assert_eq!(infer(&[&V::Bool(true)]), Dtype::Bool);
        assert_eq!(texts(&[V::Float(0.1), V::Int(3)], false), ["0.1", "3.0"]);
        assert_eq!(texts(&[V::Na, V::Na], true), ["", ""]);
    }

    #[test]
    fn merge_keeps_old_rows_then_new() {
        let mut old = Table::new(&["species", "organelle", "x"]);
        old.rows = vec![
            vec![V::str("a"), V::str("mito"), V::str("1")],
            vec![V::str("b"), V::str("mito"), V::str("2")],
            vec![V::str("a"), V::str("pltd"), V::str("3")],
        ];
        let new = vec![vec![V::str("a"), V::str("mito"), V::Int(9)]];
        let m = merge_rows(&old, new, &["species", "organelle"], &["species", "organelle", "x"]);
        assert_eq!(m.to_csv(true), "species\torganelle\tx\nb\tmito\t2\na\tpltd\t3\na\tmito\t9\n");
    }
}
