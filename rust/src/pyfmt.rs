//! Numbers formatted as Python formats them, where the Python poa's output depends on it.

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
    fn fixed_two_places_rounds_half_to_even_as_python() {
        // Python: f"{12.125:.2f}" == "12.12", f"{12.375:.2f}" == "12.38" (exact binary ties)
        assert_eq!(format!("{:.2}", 12.125f64), "12.12");
        assert_eq!(format!("{:.2}", 12.375f64), "12.38");
        assert_eq!(format!("{:.2}", 0.125f64), "0.12");
    }
}
