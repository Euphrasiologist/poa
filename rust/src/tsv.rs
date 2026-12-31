//! Tables as the Python poa writes them through pandas.

/// The strings `pandas.read_csv` reads as missing by default (pandas 2), which `to_csv` then
/// writes as empty fields.
const PANDAS_NA: &[&str] = &[
    "", "#N/A", "#N/A N/A", "#NA", "-1.#IND", "-1.#QNAN", "-NaN", "-nan", "1.#IND", "1.#QNAN", "<NA>",
    "N/A", "NA", "NULL", "NaN", "None", "n/a", "nan", "null",
];

/// Whether `pandas.read_csv` reads the field `s` as a missing value.
pub fn is_na(s: &str) -> bool {
    PANDAS_NA.contains(&s)
}

/// A field as `pandas.read_csv(dtype=str)` holds it: the text, or nothing for a missing value.
pub fn cell(s: String) -> Option<String> {
    if is_na(&s) { None } else { Some(s) }
}

/// A field as `to_csv` (tab-separated, minimal quoting) writes it.
pub fn csv_field(f: &str) -> String {
    if f.contains(['\t', '"', '\n', '\r']) {
        format!("\"{}\"", f.replace('"', "\"\""))
    } else {
        f.to_string()
    }
}

/// A TSV's text after `pd.read_csv(sep="\t", dtype=str).to_csv(sep="\t", index=False)`, as
/// `io_utils.merge_species_scoped_tsv` does to a whole table: every field kept as text, but the
/// ones pandas reads as missing (`nan`, `NA`, empty...) written empty, and empty lines dropped.
/// For text written unquoted (no field holds a tab, quote or line break).
pub fn pandas_str_roundtrip(text: &str) -> String {
    let mut out = String::with_capacity(text.len());
    let mut lines = text.lines().filter(|l| !l.is_empty());
    let Some(header) = lines.next() else { return out };
    let cols: Vec<&str> = header.split('\t').collect();
    out += &cols.iter().map(|c| csv_field(c)).collect::<Vec<_>>().join("\t");
    out.push('\n');
    for line in lines {
        let mut fields: Vec<&str> = line.split('\t').collect();
        fields.resize(cols.len(), "");
        let row: Vec<String> = fields.iter().map(|f| if is_na(f) { String::new() } else { csv_field(f) }).collect();
        out += &row.join("\t");
        out.push('\n');
    }
    out
}

#[cfg(test)]
mod tests {
    #[test]
    fn missing_values_written_empty() {
        let t = "a\tb\tc\nx\tnan\t\nNA\t1e-05\t2\n\n";
        assert_eq!(super::pandas_str_roundtrip(t), "a\tb\tc\nx\t\t\n\t1e-05\t2\n");
        assert_eq!(super::pandas_str_roundtrip("a\tb\n"), "a\tb\n");
    }
}
