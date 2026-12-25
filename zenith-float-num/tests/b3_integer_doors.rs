//! B3 (PR #63, Cassie): ExactInt::to_exact_num and ExactInt::from_exact_num (integer.rs) at p = 0, 1, MAX_PRECISION
//! and MAX_PRECISION + 1.
//!
//! Rename note: of the 10 integer.rs sites, 6 are in to_exact_num_accum, which runs only when the packed conversion
//! fails to allocate (to_exact_num_body falls back to it on Err), so no test without an allocation failure reaches
//! them. The zero site (to_exact_num_accum) and the from_exact_num / truncated_limbs sites run at the caller's p or at
//! the stored precision of the argument, never above MAX_PRECISION through the public API, so door and body agree
//! there and a revert cannot be told apart. These tests pin the door's values at its boundaries; they are not rename
//! kills.
//!
//! p = 1 note: the precision is rounded up to whole words, so p = 1 may round at 64 bits. The checks below hold
//! whether p = 1 rounds at 1 bit or at 64 bits: exact values are powers of two, and 2^64 + 1 is only checked for
//! the side of the rounding.

use zenith_float_num::{Error, ExactInt, ExactNum, RoundingMode, MAX_PRECISION};

const MODES: [RoundingMode; 7] = [
    RoundingMode::None,
    RoundingMode::Up,
    RoundingMode::Down,
    RoundingMode::ToZero,
    RoundingMode::FromZero,
    RoundingMode::ToEven,
    RoundingMode::ToOdd,
];

fn pow2(k: i64, neg: bool) -> ExactNum {
    let m = ExactNum::from_u8(1, 64).ldexp(k, 64, RoundingMode::None);
    if neg {
        -m
    } else {
        m
    }
}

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

fn heavy_on(var: &str, what: &str) -> Result<bool, String> {
    match std::env::var(var) {
        Ok(v) if !v.is_empty() => Ok(true),
        Ok(_) | Err(std::env::VarError::NotPresent) => {
            println!("SKIP {what}: {var} unset, nothing run");
            Ok(false)
        }
        Err(std::env::VarError::NotUnicode(v)) => Err(format!("{var} is not unicode: {v:?}")),
    }
}

fn verdict(bad: Vec<String>) -> Result<(), String> {
    if bad.is_empty() {
        Ok(())
    } else {
        Err(bad.join("\n"))
    }
}

fn ints() -> Vec<(&'static str, ExactInt)> {
    vec![
        ("0", ExactInt::zero()),
        ("1", ExactInt::one()),
        ("-1", ExactInt::from_i64(-1)),
        ("2^64 + 1", ExactInt::from_u128((1u128 << 64) + 1)),
        ("-(2^128 - 1)", ExactInt::from_u128(u128::MAX).neg()),
        (
            "(2^128 - 1)(2^64 - 1)",
            ExactInt::from_u128(u128::MAX).mul(&ExactInt::from_u64(u64::MAX)),
        ),
    ]
}

#[test]
fn to_exact_num_refuses_outside_the_range() -> Result<(), String> {
    let mut bad = Vec::new();
    for (label, v) in ints() {
        for p in [0, MAX_PRECISION + 1] {
            for rm in MODES {
                let got = v.to_exact_num(p, rm);
                if got.err() != Some(Error::InvalidArgument) {
                    bad.push(format!(
                        "to_exact_num({label}) p={p} {rm:?}: got {}",
                        describe(&got)
                    ));
                }
            }
        }
    }
    verdict(bad)
}

/// p = 1: powers of two of 1 to 128 bits, both signs, are exact and not flagged inexact.
#[test]
fn to_exact_num_at_p1_powers_of_two_are_exact() -> Result<(), String> {
    let mut bad = Vec::new();
    let cases: [(&str, ExactInt, i64, bool); 6] = [
        ("1", ExactInt::one(), 0, false),
        ("-1", ExactInt::from_i64(-1), 0, true),
        ("2^63", ExactInt::from_u64(1 << 63), 63, false),
        ("-2^63", ExactInt::from_i64(i64::MIN), 63, true),
        ("2^100", ExactInt::from_u128(1 << 100), 100, false),
        ("-2^127", ExactInt::from_i128(i128::MIN), 127, true),
    ];
    for (label, v, k, neg) in &cases {
        let want = pow2(*k, *neg);
        for rm in MODES {
            let got = v.to_exact_num(1, rm);
            if !same(&got, &want) || got.inexact() {
                bad.push(format!(
                    "to_exact_num({label}) p=1 {rm:?}: got {}",
                    describe(&got)
                ));
            }
        }
    }
    let z = ExactInt::zero();
    for rm in MODES {
        let got = z.to_exact_num(1, rm);
        if !got.is_zero() || got.is_nan() || got.inexact() {
            bad.push(format!(
                "to_exact_num(0) p=1 {rm:?}: got {}",
                describe(&got)
            ));
        }
    }
    verdict(bad)
}

/// p = 1: ±(2^64 + 1) needs rounding at 1 bit and at 64 bits. Toward zero it is ±2^64; away from zero it lies
/// strictly beyond ±(2^64 + 1) and within ±2^65; to nearest-even it is ±2^64 (below the 1-bit midpoint, and the
/// 64-bit tie goes to the even 2^64). Every rounded result is flagged inexact. ToOdd and None: either side.
#[test]
fn to_exact_num_at_p1_rounds_two_limbs() -> Result<(), String> {
    let mut bad = Vec::new();
    for neg in [false, true] {
        let v = if neg {
            ExactInt::from_u128((1u128 << 64) + 1).neg()
        } else {
            ExactInt::from_u128((1u128 << 64) + 1)
        };
        let lo = pow2(64, neg);
        let hi = pow2(65, neg);
        let exact = ExactNum::add_ref(&pow2(64, neg), &pow2(0, neg), 128, RoundingMode::None);
        for rm in MODES {
            let got = v.to_exact_num(1, rm);
            let toward_zero = match rm {
                RoundingMode::ToZero | RoundingMode::ToEven => Some(true),
                RoundingMode::FromZero => Some(false),
                RoundingMode::Up => Some(neg),
                RoundingMode::Down => Some(!neg),
                _ => None,
            };
            let mag_ok = match toward_zero {
                Some(true) => same(&got, &lo),
                Some(false) => {
                    got.abs_ref().compare(&exact.abs_ref()) == Some(1)
                        && got.abs_ref().compare(&hi.abs_ref()) != Some(1)
                        && got.is_negative() == neg
                }
                None => {
                    got.abs_ref().compare(&lo.abs_ref()) != Some(-1)
                        && got.abs_ref().compare(&hi.abs_ref()) != Some(1)
                        && got.is_negative() == neg
                }
            };
            if !mag_ok || (toward_zero.is_some() && !got.inexact()) {
                bad.push(format!(
                    "to_exact_num(±(2^64+1)) neg={neg} p=1 {rm:?}: got {}",
                    describe(&got)
                ));
            }
        }
    }
    verdict(bad)
}

/// p = MAX_PRECISION: integers of 1 to 192 bits, both signs, are exact at the ceiling (value equal to the 256-bit
/// conversion, precision MAX_PRECISION, not flagged inexact), all 7 modes.
#[test]
fn to_exact_num_at_max_is_exact() -> Result<(), String> {
    let mut bad = Vec::new();
    for (label, v) in ints() {
        let want = v.to_exact_num(256, RoundingMode::ToEven);
        for rm in MODES {
            let got = v.to_exact_num(MAX_PRECISION, rm);
            let prec_ok = v.is_zero() || got.precision() == Some(MAX_PRECISION);
            if !same(&got, &want) || got.inexact() || !prec_ok {
                bad.push(format!(
                    "to_exact_num({label}) p=MAX {rm:?}: got {} precision {:?}",
                    describe(&got),
                    got.precision()
                ));
            }
        }
    }
    verdict(bad)
}

/// The exact overflow point at the ceiling: 2^MAX - 1 has bit length MAX and converts exactly in every mode;
/// 2^MAX + 1 has bit length MAX + 1 and rounds to 2^MAX (ToZero, Down, ToEven: the tie goes to the even 2^MAX) or
/// 2^MAX + 2 (Up, FromZero, ToOdd), flagged inexact. from_exact_num of a 128-bit value stored at MAX_PRECISION
/// returns that integer, both signs. Building 2^MAX goes through from_exact_num (2^18 + 1 limbs) and the checks
/// divide at 2^24 bits; cost not measured, so ignored by default.
#[test]
#[ignore = "heavy: 2^24-bit integers; set ZF_B3_INT_HEAVY=1, run under popslot"]
fn integer_doors_at_the_max_overflow_point() -> Result<(), String> {
    if !heavy_on("ZF_B3_INT_HEAVY", "integer_doors_at_the_max_overflow_point")? {
        return Ok(());
    }
    let p = MAX_PRECISION;
    let e = i64::try_from(p).map_err(|_| "MAX_PRECISION as i64".to_string())?;
    let mut bad = Vec::new();
    // from_exact_num: (2^64 - 1) * 2^64 + 5 stored at MAX_PRECISION, both signs.
    let want = (u128::from(u64::MAX) << 64) | 5;
    let x = || {
        ExactNum::add_ref(
            &ExactNum::from_u64(u64::MAX, p).ldexp(64, p, RoundingMode::None),
            &ExactNum::from_u8(5, p),
            p,
            RoundingMode::None,
        )
    };
    for (neg, xv) in [(false, x()), (true, -x())] {
        let w = if neg { ExactInt::from_u128(want).neg() } else { ExactInt::from_u128(want) };
        match ExactInt::from_exact_num(&xv) {
            Some(got) if got == w => {}
            other => bad.push(format!(
                "from_exact_num(±(2^128 - 2^64 + 5) at MAX) neg={neg}: got {other:?}"
            )),
        }
    }
    let two_max = ExactNum::from_u8(1, 64).ldexp(e, 64, RoundingMode::None);
    let Some(big) = ExactInt::from_exact_num(&two_max) else {
        return Err("from_exact_num(2^MAX) returned None".to_string());
    };
    if big.bit_length() != p + 1 {
        return Err(format!(
            "2^MAX has bit length {}, want MAX + 1",
            big.bit_length()
        ));
    }
    let below = big.sub(&ExactInt::one());
    let above = big.add(&ExactInt::one());
    let exact_below = ExactNum::sub_ref(&two_max, &ExactNum::from_u8(1, 64), p, RoundingMode::None);
    let two_max_plus_two =
        ExactNum::add_ref(&two_max, &ExactNum::from_u8(2, 64), p, RoundingMode::None);
    for rm in MODES {
        let got = below.to_exact_num(p, rm);
        if !same(&got, &exact_below) || got.inexact() {
            bad.push(format!(
                "to_exact_num(2^MAX - 1) p=MAX {rm:?}: got {}",
                describe(&got)
            ));
        }
        let got = above.to_exact_num(p, rm);
        let want = match rm {
            RoundingMode::ToZero | RoundingMode::Down | RoundingMode::ToEven => Some(&two_max),
            RoundingMode::Up | RoundingMode::FromZero | RoundingMode::ToOdd => {
                Some(&two_max_plus_two)
            }
            _ => None,
        };
        let ok = match want {
            Some(w) => same(&got, w) && got.inexact(),
            None => same(&got, &two_max) || same(&got, &two_max_plus_two),
        };
        if !ok {
            bad.push(format!(
                "to_exact_num(2^MAX + 1) p=MAX {rm:?}: got {}",
                describe(&got)
            ));
        }
    }
    verdict(bad)
}
