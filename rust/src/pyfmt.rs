//! Numbers as Python, numpy and pandas compute and format them, where the Python poa's output
//! depends on it.

/// Python's `repr(float)` (and `str(float)`): the shortest digits that read back as `x`, in
/// positional notation when the decimal exponent is from -4 to 15, else as `1e-05` or `1.5e+16`;
/// a whole number keeps a `.0`.
pub fn repr(x: f64) -> String {
    if x.is_nan() {
        return "nan".into();
    }
    if x.is_infinite() {
        return if x > 0.0 { "inf" } else { "-inf" }.into();
    }
    if x == 0.0 {
        return if x.is_sign_negative() { "-0.0" } else { "0.0" }.into();
    }
    // Rust's `{:e}` is the shortest round-trip form too ("6.6e-227", "1e-5", "5.2e1")
    let s = format!("{x:e}");
    let (mant, exp) = s.split_once('e').expect("{:e} has an exponent");
    let exp: i32 = exp.parse().expect("{:e} exponent");
    let sign = if mant.starts_with('-') { "-" } else { "" };
    let digits: String = mant.trim_start_matches('-').chars().filter(|c| *c != '.').collect();
    let n = digits.len() as i32;
    if (-4..16).contains(&exp) {
        let body = if exp >= 0 {
            let int_len = exp + 1;
            if n <= int_len {
                format!("{digits}{}.0", "0".repeat((int_len - n) as usize))
            } else {
                format!("{}.{}", &digits[..int_len as usize], &digits[int_len as usize..])
            }
        } else {
            format!("0.{}{digits}", "0".repeat((-exp - 1) as usize))
        };
        format!("{sign}{body}")
    } else {
        let m = if n > 1 { format!("{}.{}", &digits[..1], &digits[1..]) } else { digits };
        format!("{sign}{m}e{}{:02}", if exp < 0 { '-' } else { '+' }, exp.abs())
    }
}

/// Python's `round(x, ndigits)` of a float: the decimal correctly rounded to `ndigits` places
/// (exact ties to even, as `format!("{:.N}")` rounds), read back as a float.
pub fn py_round(x: f64, ndigits: usize) -> f64 {
    if !x.is_finite() {
        return x;
    }
    format!("{x:.ndigits$}").parse().expect("a formatted float reads back")
}

/// The lines of a text as Python's text mode reads them (universal newlines: `\n`, `\r\n` and
/// `\r` each end a line), without their ends; no empty line after a final line end.
pub fn py_lines(text: &str) -> Vec<&str> {
    let b = text.as_bytes();
    let (mut out, mut start, mut i) = (Vec::new(), 0, 0);
    while i < b.len() {
        match b[i] {
            b'\n' => {
                out.push(&text[start..i]);
                i += 1;
                start = i;
            }
            b'\r' => {
                out.push(&text[start..i]);
                i += if b.get(i + 1) == Some(&b'\n') { 2 } else { 1 };
                start = i;
            }
            _ => i += 1,
        }
    }
    if start < b.len() {
        out.push(&text[start..]);
    }
    out
}

/// `numpy.float32(s)` of a string: the string read as a double, then rounded to single precision
/// (twice rounded, as numpy does, not once as Rust's `parse::<f32>`).
pub fn np_f32(s: &str) -> Option<f32> {
    s.trim().parse::<f64>().ok().map(|x| x as f32)
}

/// CPython's `sum()` of floats (3.12 on): Neumaier's compensated summation, from 0 (so nearly
/// independent of the order, which over a Python set depends on string hashing).
pub fn py_sum(xs: impl IntoIterator<Item = f64>) -> f64 {
    let (mut s, mut c) = (0.0f64, 0.0f64);
    for x in xs {
        let t = s + x;
        c += if s.abs() >= x.abs() { (s - t) + x } else { (x - t) + s };
        s = t;
    }
    if c != 0.0 && c.is_finite() { s + c } else { s }
}

/// numpy's sum of a float64 array (`np.add.reduce`): 0 plus numpy's pairwise sum (fewer than 8
/// values added in turn, up to 128 in eight running sums, more split in two).
pub fn np_sum(xs: &[f64]) -> f64 {
    0.0 + pairwise(xs)
}

fn pairwise(a: &[f64]) -> f64 {
    let n = a.len();
    if n < 8 {
        let mut r = -0.0;
        for x in a {
            r += x;
        }
        r
    } else if n <= 128 {
        let mut r = [a[0], a[1], a[2], a[3], a[4], a[5], a[6], a[7]];
        let mut i = 8;
        while i < n - n % 8 {
            for j in 0..8 {
                r[j] += a[i + j];
            }
            i += 8;
        }
        let mut res = ((r[0] + r[1]) + (r[2] + r[3])) + ((r[4] + r[5]) + (r[6] + r[7]));
        while i < n {
            res += a[i];
            i += 1;
        }
        res
    } else {
        let mut n2 = n / 2;
        n2 -= n2 % 8;
        pairwise(&a[..n2]) + pairwise(&a[n2..])
    }
}

/// pandas' `Series.mean()` of floats, none missing: numpy's sum over the count.
pub fn np_mean(xs: &[f64]) -> f64 {
    np_sum(xs) / xs.len() as f64
}

/// Powers of ten as C literals give them (correctly rounded), 1e0 to 1e308.
static POW10: std::sync::LazyLock<Vec<f64>> = std::sync::LazyLock::new(|| (0..=308).map(|k| format!("1e{k}").parse().unwrap()).collect());

/// How pandas' `read_csv` reads a cell of a float64 column (pandas 2.3.3's default parser,
/// `precise_xstrtod` in pandas/_libs/src/parser/tokenizer.c, with the inf fallback of
/// `_try_double_nogil` in parsers.pyx); None where it would not read the cell as a float.
///
/// It is not correctly rounded: it adds up to 17 digits in a double and then multiplies or
/// divides by one power of ten, so "2.1e-227" reads as 2.1000000000000002e-227 and "3e-91" as
/// 2.9999999999999997e-91, which `to_csv` then writes out in full (22% of 200,000 random cells,
/// checked against pandas 2.3.3). Spaces around the number are allowed; an exponent over 308, or
/// a result that overflows, is not a float (unless the cell is inf, +inf, -inf, Infinity,
/// +Infinity or -Infinity, in any case); one under -616 is 0.
pub fn pandas_float(t: &str) -> Option<f64> {
    let b = t.as_bytes();
    let n = b.len();
    let space = |c: u8| matches!(c, b' ' | b'\t' | b'\n' | b'\r' | 0x0b | 0x0c);
    let digit = |p: usize| p < n && b[p].is_ascii_digit();
    let fallback = || match t.to_ascii_lowercase().as_str() {
        "inf" | "+inf" | "infinity" | "+infinity" => Some(f64::INFINITY),
        "-inf" | "-infinity" => Some(f64::NEG_INFINITY),
        _ => None,
    };
    let mut p = 0;
    while p < n && space(b[p]) {
        p += 1;
    }
    let mut negative = false;
    match b.get(p) {
        Some(b'-') => {
            negative = true;
            p += 1;
        }
        Some(b'+') => p += 1,
        _ => {}
    }
    let (mut number, mut exponent, mut num_digits, mut num_decimals) = (0f64, 0i64, 0, 0i64);
    while digit(p) {
        if num_digits < 17 {
            number = number * 10.0 + f64::from(b[p] - b'0');
            num_digits += 1;
        } else {
            exponent += 1;
        }
        p += 1;
    }
    if b.get(p) == Some(&b'.') {
        p += 1;
        while num_digits < 17 && digit(p) {
            number = number * 10.0 + f64::from(b[p] - b'0');
            p += 1;
            num_digits += 1;
            num_decimals += 1;
        }
        if num_digits >= 17 {
            while digit(p) {
                p += 1;
            }
        }
        exponent -= num_decimals;
    }
    if num_digits == 0 {
        return fallback();
    }
    if negative {
        number = -number;
    }
    if matches!(b.get(p), Some(b'e' | b'E')) {
        p += 1;
        let mut neg = false;
        match b.get(p) {
            Some(b'-') => {
                neg = true;
                p += 1;
            }
            Some(b'+') => p += 1,
            _ => {}
        }
        let (mut nd, mut v) = (0, 0i64);
        while nd < 17 && digit(p) {
            v = v.saturating_mul(10).saturating_add(i64::from(b[p] - b'0'));
            nd += 1;
            p += 1;
        }
        exponent = if neg { exponent - v } else { exponent + v };
        if nd == 0 {
            p -= 1; // un-consume the e (and so fail on what follows it)
        }
    }
    if exponent > 308 {
        return fallback();
    } else if exponent > 0 {
        number *= POW10[exponent as usize];
    } else if exponent < -308 {
        if exponent < -616 {
            number = 0.0;
        } else {
            number /= POW10[(-308 - exponent) as usize];
            number /= POW10[308];
        }
    } else {
        number /= POW10[(-exponent) as usize];
    }
    if number.is_infinite() {
        return fallback();
    }
    while p < n && space(b[p]) {
        p += 1;
    }
    if p != n { fallback() } else { Some(number) }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn repr_as_python() {
        // from Python 3: repr(x) for each
        let cases: &[(f64, &str)] = &[
            (750.2, "750.2"),
            (52.0, "52.0"),
            (2376.235, "2376.235"),
            (1e-5, "1e-05"),
            (0.0001, "0.0001"),
            (0.00012, "0.00012"),
            (6.6e-227, "6.6e-227"),
            (1e16, "1e+16"),
            (1.5e16, "1.5e+16"),
            (123456789012345.0, "123456789012345.0"),
            (1234567890123456.0, "1234567890123456.0"),
            (0.1, "0.1"),
            (-3.25, "-3.25"),
            (100.0, "100.0"),
            (1e22, "1e+22"),
            (5e-324, "5e-324"),
            (0.0, "0.0"),
            (f64::NAN, "nan"),
        ];
        for &(x, want) in cases {
            assert_eq!(repr(x), want, "repr({x:e})");
        }
    }

    #[test]
    fn fixed_places_round_half_to_even_as_python() {
        // from build/pkgenv's Python 3.14: f"{x:.2f}" / f"{x:.3f}" round the exact binary value,
        // ties (12.125, 12.375, 0.125 are exact) to even
        assert_eq!(format!("{:.2}", 12.125f64), "12.12");
        assert_eq!(format!("{:.2}", 12.375f64), "12.38");
        assert_eq!(format!("{:.2}", 0.125f64), "0.12");
        assert_eq!(format!("{:.3}", -0.0001f64), "-0.000");
        // -407.4365 is -407.43650000000002..., 1.0005 is 1.00049999999999994...
        assert_eq!(format!("{:.3}", -407.4365f64), "-407.437");
        assert_eq!(format!("{:.3}", 2.0005f64), "2.001");
        assert_eq!(format!("{:.3}", 1.0005f64), "1.000");
    }

    #[test]
    fn round_and_lines_as_python() {
        // build/pkgenv's Python 3.14: round(99.875, 2), round(0.0125, 3), round(2.25, 1)
        assert_eq!(py_round(99.875, 2), 99.88);
        assert_eq!(py_round(0.0125, 3), 0.013);
        assert_eq!(py_round(2.25, 1), 2.2);
        assert_eq!(repr(py_round(100.0, 2)), "100.0");
        // open(...).read().splitlines() and iteration in text mode agree on these
        assert_eq!(py_lines("a\nb\r\nc\rd\n"), ["a", "b", "c", "d"]);
        assert_eq!(py_lines("a\n\nb"), ["a", "", "b"]);
        assert!(py_lines("").is_empty());
    }

    #[test]
    fn sums_as_cpython_and_numpy() {
        // values, CPython 3.14's sum() and numpy 2.5's np.sum of them (tests/data/sum_vectors.txt,
        // written by build/pkgenv's Python)
        for line in include_str!("../tests/data/sum_vectors.txt").lines() {
            let f: Vec<&str> = line.split('\t').collect();
            let xs: Vec<f64> = f[0].split(' ').map(|x| x.parse().unwrap()).collect();
            let (py, np): (f64, f64) = (f[1].parse().unwrap(), f[2].parse().unwrap());
            assert_eq!(py_sum(xs.iter().copied()).to_bits(), py.to_bits(), "py_sum of {} values", xs.len());
            assert_eq!(np_sum(&xs).to_bits(), np.to_bits(), "np_sum of {} values", xs.len());
        }
    }

    #[test]
    fn floats_read_as_pandas() {
        // cells and pandas 2.3.3's read_csv of them (tests/data/pandas_floats.tsv, written by
        // build/pkgenv's Python; 305 of the 420 are not correctly rounded)
        let mut off = 0;
        for line in include_str!("../tests/data/pandas_floats.tsv").lines().filter(|l| !l.starts_with('#')) {
            let (cell, want) = line.split_once('\t').unwrap();
            let got = pandas_float(cell).unwrap_or_else(|| panic!("{cell:?} not read"));
            assert_eq!(repr(got), want, "{cell:?}");
            off += usize::from(cell.parse::<f64>().is_ok_and(|x| x != got));
        }
        assert!(off >= 300, "the fixture tests the rounding ({off} cells off)");
        for cell in ["1e400", "1e", "1e+", "nan", "", "1.5x", "e5", "."] {
            assert_eq!(pandas_float(cell), None, "{cell:?}");
        }
        assert_eq!(pandas_float(" 1.5 "), Some(1.5));
    }
}
