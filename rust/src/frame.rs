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
}
