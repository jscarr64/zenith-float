//! B3 (PR #63, Cassie): Ieee16::to_exact and Bfloat16::to_exact (ieee_soft/half.rs) at p = 0, 1, MAX_PRECISION and
//! MAX_PRECISION + 1.
//!
//! Rename note: the 5 half.rs sites (from_u8_body, from_u64_body x2, ldexp_body x2 in to_exact) run at the caller's
//! p. Through the public door p <= MAX_PRECISION, where door and body agree, so no public call can tell a revert apart.
//! These tests pin the door's values at its boundaries; they are not rename kills.
//!
//! The precision is rounded up to whole words, so every finite pattern is exact at any accepted p, p = 1 included
//! (doc of to_exact). Reference: the 64-bit conversion, which fp16_bf16.rs checks against exact values.

use zenith_float_num::{Bfloat16, Error, ExactNum, Ieee16, MAX_PRECISION};

fn same(a: &ExactNum, b: &ExactNum) -> bool {
    if a.is_nan() || b.is_nan() {
        return a.is_nan() && b.is_nan();
    }
    if a.is_inf() || b.is_inf() {
        return a.is_inf() && b.is_inf() && a.is_negative() == b.is_negative();
    }
    a.compare(b) == Some(0) && a.is_negative() == b.is_negative()
}

fn describe(x: &ExactNum) -> String {
    if x.is_nan() {
        format!("NaN({:?})", x.err())
    } else {
        format!("{x:?}")
    }
}

fn verdict(bad: Vec<String>) -> Result<(), String> {
    if bad.is_empty() {
        Ok(())
    } else {
        Err(bad.join("\n"))
    }
}

type ToExact = fn(u16, usize) -> ExactNum;

const FORMATS: [(&str, ToExact, [u16; 15]); 2] = [
    (
        "Ieee16",
        |b, p| Ieee16::from_bits(b).to_exact(p),
        [
            0x0000, 0x8000, 0x0001, 0x8001, 0x03FF, 0x83FF, 0x0400, 0x8400, 0x3C00, 0xBC00, 0x7BFF,
            0xFBFF, 0x7C00, 0xFC00, 0x7E00,
        ],
    ),
    (
        "Bfloat16",
        |b, p| Bfloat16::from_bits(b).to_exact(p),
        [
            0x0000, 0x8000, 0x0001, 0x8001, 0x007F, 0x807F, 0x0080, 0x8080, 0x3F80, 0xBF80, 0x7F7F,
            0xFF7F, 0x7F80, 0xFF80, 0x7FC0,
        ],
    ),
];

#[test]
fn to_exact_refuses_outside_the_range() -> Result<(), String> {
    let mut bad = Vec::new();
    for (name, f, pats) in FORMATS {
        for b in pats {
            for p in [0, MAX_PRECISION + 1] {
                let got = f(b, p);
                if got.err() != Some(Error::InvalidArgument) {
                    bad.push(format!(
                        "{name}({b:#06x}).to_exact({p}): got {}",
                        describe(&got)
                    ));
                }
            }
        }
    }
    verdict(bad)
}

/// Every one of the 65,536 patterns of both formats, at each precision below one word
/// (1, 7, 8, 15, 16, 63), equals its 64-bit conversion (sign of zero included), and a finite
/// one is not flagged inexact. Those precisions are accepted and stored rounded up to 64 bits.
#[test]
fn to_exact_below_one_word_is_exact_for_every_pattern() -> Result<(), String> {
    let mut bad = Vec::new();
    let mut n = 0usize;
    let mut shown = 0usize;
    for p in [1usize, 7, 8, 15, 16, 63] {
        for (name, f, _) in FORMATS {
            for b in 0..=u16::MAX {
                n += 1;
                let got = f(b, p);
                let want = f(b, 64);
                if !same(&got, &want) || (!got.is_nan() && !got.is_inf() && got.inexact()) {
                    if shown < 8 {
                        bad.push(format!(
                            "{name}({b:#06x}).to_exact({p}): got {}, want {}",
                            describe(&got),
                            describe(&want)
                        ));
                        shown += 1;
                    } else {
                        bad.push(String::new());
                    }
                }
            }
        }
    }
    let mismatches = bad.len();
    bad.retain(|s| !s.is_empty());
    if mismatches > bad.len() {
        bad.push(format!("{mismatches} mismatches in total"));
    }
    if n != 6 * 2 * 65_536 {
        bad.push(format!("{n} patterns checked, want 786432"));
    }
    verdict(bad)
}

/// Zero, the smallest and largest subnormal, the smallest normal, 1, the largest finite, infinity (both signs) and
/// NaN at p = MAX_PRECISION: equal to the 64-bit conversion, a finite nonzero result stored at MAX_PRECISION.
#[test]
fn to_exact_at_max_spot_patterns() -> Result<(), String> {
    let mut bad = Vec::new();
    for (name, f, pats) in FORMATS {
        for b in pats {
            let got = f(b, MAX_PRECISION);
            let want = f(b, 64);
            let finite_nonzero = !got.is_nan() && !got.is_inf() && !got.is_zero();
            let prec_ok = !finite_nonzero || got.precision() == Some(MAX_PRECISION);
            if !same(&got, &want) || !prec_ok || (finite_nonzero && got.inexact()) {
                bad.push(format!(
                    "{name}({b:#06x}).to_exact(MAX): got {} precision {:?}",
                    describe(&got),
                    got.precision()
                ));
            }
        }
    }
    let one = ExactNum::from_u8(1, 64);
    if !same(&Ieee16::from_bits(0x3C00).to_exact(MAX_PRECISION), &one) {
        bad.push("Ieee16 1.0 at MAX is not 1".to_string());
    }
    if !same(
        &Bfloat16::from_bits(0xBF80).to_exact(MAX_PRECISION),
        &(-one),
    ) {
        bad.push("Bfloat16 -1.0 at MAX is not -1".to_string());
    }
    verdict(bad)
}
