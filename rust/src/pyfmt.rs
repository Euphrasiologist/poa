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
}
