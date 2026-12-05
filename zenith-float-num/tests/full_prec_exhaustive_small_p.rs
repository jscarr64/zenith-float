//! Exhaustive `add_full_prec` / `sub_full_prec` for `p = 1..=8` against an `i128` oracle.
//!
//! Enumerated: every `p`-bit mantissa pair (top bit set), exponent gaps `0..=p + 3`, all four sign
//! pairs, add and sub, both operand orders. The expected value is computed in `i128` from the
//! integers, never from the library: sums keep every bit (no rounding), exact cancellation is `+0`
//! (never `-0`), no result is NaN, Inf or flagged inexact.
//!
//! Case count: `sum_p 2^(2(p-1)) * (p + 4) * 16 = 4,077,776` (asserted below, so the target cannot
//! silently shrink). Source: Cassie's PR #57 review probe (`exh.rs`, 4,077,776 cases, 0 mismatches,
//! 0 negative zeros on `d7465d6d`), committed here as a registered, non-empty test target.

use zenith_float_num::{ExactNum, RawKind, RawParts};

const EXPECTED_CASES: u64 = 4_077_776;

/// `m * 2^e` with `m` of exactly `p` bits (top bit set), stored in one 64-bit word.
fn mk(m: u64, e: i64, neg: bool, p: usize) -> Result<ExactNum, String> {
    let w = [m << (64 - p)];
    let parts = RawParts {
        kind: RawKind::Finite,
        words: &w,
        precision: 64,
        negative: neg,
        exponent: e + i64::try_from(p).map_err(|e| e.to_string())?,
        inexact: false,
        op_inexact: false,
    };
    ExactNum::from_raw_parts(&parts).map_err(|e| format!("from_raw_parts: {e:?}"))
}

/// `(negative, odd mantissa, exponent of its lowest bit)` of a finite non-zero result.
fn norm(x: &ExactNum) -> Result<(bool, u128, i64), String> {
    let rp = x.as_raw_parts();
    if !matches!(rp.kind, RawKind::Finite) {
        return Err(format!("not finite: {:?}", rp.kind));
    }
    if rp.words.len() > 2 {
        return Err(format!(
            "result wider than 128 bits: {} words",
            rp.words.len()
        ));
    }
    let mut m: u128 = 0;
    for (i, w) in rp.words.iter().enumerate() {
        m |= u128::from(*w) << (64 * i);
    }
    if m == 0 {
        return Err("zero mantissa in a finite result".to_string());
    }
    let tz = m.trailing_zeros();
    let words = i64::try_from(rp.words.len()).map_err(|e| e.to_string())?;
    Ok((
        rp.negative,
        m >> tz,
        rp.exponent - words * 64 + i64::from(tz),
    ))
}

#[test]
fn full_prec_exhaustive_small_p_matches_i128_oracle() -> Result<(), String> {
    let (mut n, mut bad, mut zero_results) = (0u64, Vec::new(), 0u64);
    for p in 1..=8usize {
        let gaps = i64::try_from(p).map_err(|e| e.to_string())? + 3;
        for m1 in (1u64 << (p - 1))..(1u64 << p) {
            for m2 in (1u64 << (p - 1))..(1u64 << p) {
                for gap in 0..=gaps {
                    for (s1, s2) in [(false, false), (false, true), (true, false), (true, true)] {
                        for add in [true, false] {
                            for swap in [false, true] {
                                let (e1, e2) = if swap { (-gap, 0) } else { (0, -gap) };
                                let a = mk(m1, e1, s1, p)?;
                                let b = mk(m2, e2, s2, p)?;
                                let emin = e1.min(e2);
                                let v1 = i128::from(m1) << (e1 - emin);
                                let v2 = i128::from(m2) << (e2 - emin);
                                let v1 = if s1 { -v1 } else { v1 };
                                let v2 = if s2 { -v2 } else { v2 };
                                let sum = if add { v1 + v2 } else { v1 - v2 };
                                let r = if add { a.add_full_prec(&b) } else { a.sub_full_prec(&b) };
                                n += 1;
                                let fail = |what: &str| {
                                    format!(
                                        "p={p} m1={m1} m2={m2} gap={gap} s=({s1},{s2}) add={add} swap={swap}: {what}"
                                    )
                                };
                                if r.is_nan() || r.is_inf() {
                                    bad.push(fail(&format!("NaN/Inf, want {sum}")));
                                    continue;
                                }
                                if r.inexact() {
                                    bad.push(fail("flagged inexact"));
                                }
                                if sum == 0 {
                                    zero_results += 1;
                                    if !r.is_zero() {
                                        bad.push(fail("want exact zero, got a non-zero value"));
                                    } else if r.is_negative() {
                                        bad.push(fail("cancellation is -0, contract wants +0"));
                                    }
                                    continue;
                                }
                                let want_neg = sum < 0;
                                let mut mag = sum.unsigned_abs();
                                let tz = mag.trailing_zeros();
                                mag >>= tz;
                                let want = (want_neg, mag, emin + i64::from(tz));
                                match norm(&r) {
                                    Ok(got) if got == want => {}
                                    Ok(got) => {
                                        bad.push(fail(&format!("got {got:?} want {want:?}")))
                                    }
                                    Err(e) => bad.push(fail(&e)),
                                }
                            }
                        }
                    }
                }
            }
        }
    }
    if n != EXPECTED_CASES {
        bad.push(format!("enumerated {n} cases, expected {EXPECTED_CASES}"));
    }
    if zero_results == 0 {
        bad.push("vacuous: no cancellation case was enumerated".to_string());
    }
    if bad.is_empty() {
        eprintln!("cases={n} cancellations={zero_results} mismatches=0");
        Ok(())
    } else {
        let first: Vec<&str> = bad.iter().take(20).map(String::as_str).collect();
        Err(format!(
            "{} mismatches of {n} cases; first:\n{}",
            bad.len(),
            first.join("\n")
        ))
    }
}
