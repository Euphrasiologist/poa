//! Tables as pandas holds them in the Python poa: named columns of text, each cell there or
//! missing (NaN), with the pandas rules its output depends on - which columns a concatenation
//! keeps and in what order, and what selecting rows with an empty list does. (Checked against
//! pandas 2.3.3, the golden environment's.)

use std::fs;
use std::path::Path;

use anyhow::{Context, Result};

use crate::tsv;

#[derive(Clone, Debug, Default, PartialEq)]
pub struct Frame {
    pub cols: Vec<String>,
    pub rows: Vec<Vec<Option<String>>>,
}

impl Frame {
    /// A table with these columns and no rows.
    pub fn new<S: AsRef<str>>(cols: &[S]) -> Frame {
        Frame { cols: cols.iter().map(|c| c.as_ref().to_string()).collect(), rows: Vec::new() }
    }

    /// A TSV as `pd.read_csv(path, sep="\t")` reads it, kept as text: the header's columns, then
    /// a row for each non-blank line, its fields missing where pandas reads them so (or where the
    /// line is short). For tables written without quoting.
    pub fn read_tsv(path: &Path) -> Result<Frame> {
        let text = fs::read_to_string(path).with_context(|| format!("reading {}", path.display()))?;
        let mut lines = text.lines().filter(|l| !l.is_empty());
        let Some(header) = lines.next() else { return Ok(Frame::default()) };
        let mut f = Frame::new(&header.split('\t').collect::<Vec<_>>());
        for l in lines {
            let mut cells: Vec<String> = l.split('\t').map(str::to_string).collect();
            cells.resize(f.cols.len(), String::new());
            f.push_text(cells);
        }
        Ok(f)
    }

    pub fn len(&self) -> usize {
        self.rows.len()
    }

    /// pandas' `df.empty`: no rows, or no columns.
    pub fn is_empty(&self) -> bool {
        self.rows.is_empty() || self.cols.is_empty()
    }

    pub fn idx(&self, col: &str) -> Option<usize> {
        self.cols.iter().position(|c| c == col)
    }

    /// Row `r`'s cell in column `col`: None if it is missing, or there is no such column.
    pub fn get(&self, r: usize, col: &str) -> Option<&str> {
        self.idx(col).and_then(|i| self.rows[r][i].as_deref())
    }

    /// Adds a row of text cells (the ones pandas would read as missing, missing).
    pub fn push_text(&mut self, cells: Vec<String>) {
        debug_assert_eq!(cells.len(), self.cols.len());
        self.rows.push(cells.into_iter().map(tsv::cell).collect());
    }

    /// `df[mask]` with a boolean Series: the rows `keep` takes. The columns stay, rows or not.
    pub fn filter(&self, keep: impl Fn(usize) -> bool) -> Frame {
        Frame { cols: self.cols.clone(), rows: (0..self.len()).filter(|&r| keep(r)).map(|r| self.rows[r].clone()).collect() }
    }

    /// `df[[...]]` with a Python list of booleans, one per row: as `filter`, except that for a
    /// table with no rows the list is empty, and pandas reads an empty list as selecting no
    /// columns - the result has neither rows nor columns.
    pub fn filter_list(&self, keep: impl Fn(usize) -> bool) -> Frame {
        if self.rows.is_empty() { Frame::default() } else { self.filter(keep) }
    }

    /// `df[col] = values` (or `df.assign(col=...)`): the column replaced where it is, else added
    /// last.
    pub fn set_col(&mut self, col: &str, values: Vec<Option<String>>) {
        assert_eq!(values.len(), self.rows.len(), "a value for every row");
        match self.idx(col) {
            Some(i) => {
                for (row, v) in self.rows.iter_mut().zip(values) {
                    row[i] = v;
                }
            }
            None => {
                self.cols.push(col.to_string());
                for (row, v) in self.rows.iter_mut().zip(values) {
                    row.push(v);
                }
            }
        }
    }

    /// `pd.concat(frames, ignore_index=True)`: the tables with neither rows nor columns are left
    /// out (unless they are all there is), the columns are the others' in the order first seen,
    /// and a table's rows are missing the columns it lacks.
    pub fn concat(frames: &[&Frame]) -> Frame {
        let some: Vec<&Frame> = frames.iter().copied().filter(|f| !(f.rows.is_empty() && f.cols.is_empty())).collect();
        let used = if some.is_empty() { frames.to_vec() } else { some };
        let mut out = Frame::default();
        for f in &used {
            for c in &f.cols {
                if !out.cols.contains(c) {
                    out.cols.push(c.clone());
                }
            }
        }
        for f in &used {
            let at: Vec<Option<usize>> = out.cols.iter().map(|c| f.idx(c)).collect();
            for row in &f.rows {
                out.rows.push(at.iter().map(|i| i.and_then(|i| row[i].clone())).collect());
            }
        }
        out
    }

    /// The table as `to_csv(sep="\t", index=False)` writes it, missing cells empty, but
    /// unquoted (tsv::pandas_str_roundtrip quotes, as pandas does on the final write).
    pub fn to_tsv(&self) -> String {
        let mut s = self.cols.join("\t");
        s.push('\n');
        for row in &self.rows {
            s += &row.iter().map(|c| c.as_deref().unwrap_or("")).collect::<Vec<_>>().join("\t");
            s.push('\n');
        }
        s
    }

    /// Each column's dtype as `pd.read_csv` (no dtype given) infers it from the text.
    pub fn kinds(&self) -> Vec<Kind> {
        (0..self.cols.len()).map(|i| Kind::infer(self.rows.iter().map(|r| r[i].as_deref()))).collect()
    }

    /// The table as `pd.read_csv(path, sep="\t").to_csv(path, sep="\t", index=False)` writes it,
    /// each column typed as `kinds` says (from [`Frame::kinds`]): integers canonical, floats as
    /// Python's repr, booleans `True`/`False`, text as it is, missing cells empty; fields quoted
    /// as to_csv quotes them.
    pub fn to_csv_typed(&self, kinds: &[Kind]) -> String {
        let mut s = self.cols.iter().map(|c| tsv::csv_field(c)).collect::<Vec<_>>().join("\t");
        s.push('\n');
        for row in &self.rows {
            let cells: Vec<String> = row.iter().zip(kinds).map(|(c, k)| c.as_deref().map_or(String::new(), |t| k.write(t))).collect();
            s += &cells.join("\t");
            s.push('\n');
        }
        s
    }
}

/// A column's dtype as pandas' C parser infers it: int64 if every cell is an integer (none
/// missing), else float64 if every cell there is a number, else bool if every cell there is
/// True/TRUE/true/False/FALSE/false, else object (text). A column with every cell missing is
/// float64.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Kind {
    Int,
    Float,
    Bool,
    Object,
}

impl Kind {
    fn int(t: &str) -> Option<i64> {
        t.trim().parse().ok()
    }

    /// As read_csv reads a float64 cell: not always the nearest double (see `pyfmt::pandas_float`).
    fn float(t: &str) -> Option<f64> {
        crate::pyfmt::pandas_float(t)
    }

    fn boolean(t: &str) -> Option<bool> {
        match t {
            "True" | "TRUE" | "true" => Some(true),
            "False" | "FALSE" | "false" => Some(false),
            _ => None,
        }
    }

    /// The dtype of a column with these cells (None: missing).
    pub fn infer<'a>(cells: impl Iterator<Item = Option<&'a str>>) -> Kind {
        let cells: Vec<Option<&str>> = cells.collect();
        if cells.is_empty() {
            return Kind::Object;
        }
        let there: Vec<&str> = cells.iter().flatten().copied().collect();
        if there.len() == cells.len() && there.iter().all(|t| Kind::int(t).is_some()) {
            Kind::Int
        } else if there.iter().all(|t| Kind::float(t).is_some()) {
            Kind::Float
        } else if there.iter().all(|t| Kind::boolean(t).is_some()) {
            Kind::Bool
        } else {
            Kind::Object
        }
    }

    /// A cell there, as to_csv writes it from a column of this dtype.
    pub fn write(self, t: &str) -> String {
        match self {
            Kind::Int => Kind::int(t).map_or_else(|| t.to_string(), |v| v.to_string()),
            Kind::Float => Kind::float(t).map_or_else(|| t.to_string(), crate::pyfmt::repr),
            Kind::Bool => Kind::boolean(t).map_or_else(|| t.to_string(), |b| if b { "True".into() } else { "False".into() }),
            Kind::Object => tsv::csv_field(t),
        }
    }

    /// A cell holding the integer `v` (`df.at[i, col] = v`) in a column of this dtype: an int in
    /// an int64 or object column, a float in a float64 one.
    pub fn int_cell(self, v: i64) -> String {
        if self == Kind::Float { crate::pyfmt::repr(v as f64) } else { v.to_string() }
    }

    /// The integer a cell there holds (`int(row[col])`), for a numeric or text cell.
    pub fn as_int(self, t: &str) -> Option<i64> {
        match self {
            Kind::Float => Kind::float(t).filter(|x| x.is_finite()).map(|x| x.trunc() as i64),
            _ => Kind::int(t),
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn frame(cols: &[&str], rows: &[&[&str]]) -> Frame {
        let mut f = Frame::new(cols);
        for r in rows {
            f.push_text(r.iter().map(|s| s.to_string()).collect());
        }
        f
    }

    #[test]
    fn concat_as_pandas() {
        // pandas 2.3.3, build/pkgenv: a = DataFrame({"x": ["1"], "y": ["2"]}).iloc[0:0]
        let a = frame(&["x", "y"], &[]);
        let b = frame(&["y", "x"], &[&["3", "4"]]);
        // a[[]] has neither rows nor columns, and concat leaves it out: ['y', 'x']
        let none = a.filter_list(|_| true);
        assert_eq!(none, Frame::default());
        assert_eq!(Frame::concat(&[&none, &b]).cols, ["y", "x"]);
        // a table with columns but no rows still orders them: ['x', 'y']
        assert_eq!(Frame::concat(&[&a, &b]).cols, ["x", "y"]);
        // DataFrame(columns=["d"]) + b: ['d', 'y', 'x'], one row, d missing
        let d = frame(&["d"], &[]);
        let c = Frame::concat(&[&d, &b]);
        assert_eq!(c.cols, ["d", "y", "x"]);
        assert_eq!(c.rows, vec![vec![None, Some("3".into()), Some("4".into())]]);
        assert_eq!(c.to_tsv(), "d\ty\tx\n\t3\t4\n");
    }

    #[test]
    fn set_col_replaces_or_appends() {
        let mut f = frame(&["a", "b"], &[&["1", "NA"]]);
        assert_eq!(f.get(0, "b"), None);
        f.set_col("a", vec![Some("9".into())]);
        f.set_col("c", vec![Some(String::new())]);
        assert_eq!(f.cols, ["a", "b", "c"]);
        assert_eq!(f.to_tsv(), "a\tb\tc\n9\t\t\n");
        let mut e = Frame::default();
        e.set_col("dtol_assemblies", vec![]);
        assert_eq!(e.cols, ["dtol_assemblies"]);
    }

    #[test]
    fn typed_round_trip_as_pandas() {
        // pandas 2.3.3: read_csv then to_csv of
        // i\tf\tn\tb\tbn\ts\n+5\t0.10\t7\ttrue\tFalse\tx\n6\t1e-05\t\tFALSE\t\t1
        // gives i\tf\tn\tb\tbn\ts\n5\t0.1\t7.0\tTrue\tFalse\tx\n6\t1e-05\t\tFalse\t\t1
        let f = frame(&["i", "f", "n", "b", "bn", "s"], &[&["+5", "0.10", "7", "true", "False", "x"], &["6", "1e-05", "", "FALSE", "", "1"]]);
        let k = f.kinds();
        assert_eq!(k, [Kind::Int, Kind::Float, Kind::Float, Kind::Bool, Kind::Bool, Kind::Object]);
        assert_eq!(f.to_csv_typed(&k), "i\tf\tn\tb\tbn\ts\n5\t0.1\t7.0\tTrue\tFalse\tx\n6\t1e-05\t\tFalse\t\t1\n");
        assert_eq!((Kind::Float.int_cell(12), Kind::Int.int_cell(12), Kind::Object.int_cell(12)), ("12.0".into(), "12".into(), "12".into()));
        assert_eq!(Kind::infer([None, None].into_iter()), Kind::Float);
    }
}
