//! `rem_pi` when the remainder is `self` itself (`|x| < 2π`) or lies next to it (Jeff 2026-11-28 6:12 PM CT).
//! For an exactly representable `x` with `4 <= |x| < 2π` the reduction `x - 2πk` has `k = 0`, so the remainder is exact
//! and no working precision can separate it from a rounding boundary: the old Ziv loop grew its working precision
//! without limit under Up, Down, ToZero and FromZero (the mpfr gate step's OOM). Every call runs under a timeout, so
//! a loop that does not return fails the test instead of hanging it. Expected values come from MPFR (through `rug`):
//! `x - 2πk` with `k = trunc(x / 2π)`, computed with π at two widths far past the result's precision.

use crate::mpfr::common::{assert_exact_eq, conv_to_mpfr, mpfr_reference_with};
use crate::mpfr::exact_bit_functions::MODES;
use crate::mpfr::retry_budget::{round_of, ternary};
use rug::float::Constant;
use rug::ops::AssignRound;
use rug::Float;
use std::ops::Neg;
use std::sync::mpsc;
use std::time::Duration;
use zenith_float_num::{Consts, ExactNum, Exponent, Radix, RoundingMode, WORD_BIT_SIZE};
use zenith_float_testkit::test_time;

type Res = Result<(), Box<dyn std::error::Error>>;

/// Seconds one `rem_pi` call (all 7 modes of one argument) may take. The slowest row (100032 bits) needs well
/// under a second; the unbounded loop at f051a9c3 had reached 1.5 million working bits after 1 s.
const TIMEOUT_S: u64 = 20;

fn storage(p: usize) -> usize {
    p.div_ceil(WORD_BIT_SIZE) * WORD_BIT_SIZE
}

/// `rem_pi(x, p, rm)` for every mode in [`MODES`], on a worker thread (which hands `x` and `cc` back); an error if
/// the thread does not answer within [`TIMEOUT_S`] seconds.
type Answer = (Vec<ExactNum>, Consts, ExactNum);
fn rem_pi_all_modes(
    x: ExactNum,
    p: usize,
    cc: Consts,
    info: &str,
) -> Result<Answer, Box<dyn std::error::Error>> {
    let (tx, rx) = mpsc::channel();
    std::thread::spawn(move || {
        let mut cc = cc;
        let out: Vec<ExactNum> = MODES.iter().map(|&rm| x.rem_pi(p, rm, &mut cc)).collect();
        let _ = tx.send((out, cc, x));
    });
    test_time::wait_row(&rx, Duration::from_secs(TIMEOUT_S)).map_err(|w| {
        format!("rem_pi({info}) at p={p} did not return within {TIMEOUT_S} s (unbounded reduction loop): {w:?}").into()
    })
}

/// `x - 2πk`, `k = trunc(x / 2π)`, with 2π at `hi` bits (exact `x` when `k = 0`).
fn mp_rem_2pi(fx: &Float, hi: u32) -> Float {
    let two_pi = Float::with_val(hi, Constant::Pi) * 2u32;
    let q = Float::with_val(hi, fx / &two_pi).trunc();
    if q.is_zero() {
        return Float::with_val(fx.prec(), fx);
    }
    let qt = Float::with_val(hi, &q * &two_pi);
    Float::with_val(hi, fx - &qt)
}

/// Checks every mode of `rem_pi(x, p)` against MPFR bit for bit (the result is at the word precision `storage(p)`).
fn check_point(
    x: ExactNum,
    p: usize,
    info: &str,
    cc: Consts,
) -> Result<Consts, Box<dyn std::error::Error>> {
    let (got, mut cc, x) = rem_pi_all_modes(x, p, cc, info)?;
    let x = &x;
    let px = x.mantissa_max_bit_len().ok_or("x is not a number")?;
    let fx = conv_to_mpfr(px, x, &mut cc)?;
    let e = x.exponent().ok_or("x is not a number")?.max(0) as u32;
    let sp = storage(p) as u32;
    let hi = px as u32 + e + sp + 256;
    let (r1, r2) = (mp_rem_2pi(&fx, hi), mp_rem_2pi(&fx, hi + 256));
    for (rm, got) in MODES.iter().zip(&got) {
        let (w1, _) = mpfr_reference_with(sp, *rm, |r, rnd| {
            ternary(r.assign_round(&r1, round_of(rnd)))
        })?;
        let (w2, _) = mpfr_reference_with(sp, *rm, |r, rnd| {
            ternary(r.assign_round(&r2, round_of(rnd)))
        })?;
        assert_eq!(
            w1, w2,
            "reference for rem_pi({info}) p={p} {rm:?} is not settled at {hi} bits"
        );
        assert!(
            !got.is_nan(),
            "rem_pi({info}) p={p} {rm:?}: zenith NaN {got:?}, MPFR {w1}"
        );
        assert_exact_eq(
            got,
            &w1,
            sp as usize,
            &format!("rem_pi({info}) p={p} {rm:?}"),
            &mut cc,
        )?;
    }
    Ok(cc)
}

fn pow2(p: usize, k: Exponent) -> ExactNum {
    ExactNum::from_u8(1, p).ldexp(k, p, RoundingMode::ToEven)
}

/// The names of the points [`named_point`] builds.
const NAMES: [&str; 10] =
    ["4", "4.5", "5", "6", "2pi-ulp", "2pi+ulp", "6.5", "4-ulp", "4+ulp", "6.2832"];

/// Named point `i` of [`NAMES`] at `px` bits, negated when `neg`.
fn named_point(i: usize, neg: bool, px: usize, cc: &mut Consts) -> ExactNum {
    let ev = RoundingMode::ToEven;
    let four = || ExactNum::from_u8(4, px);
    let x = match i {
        0 => four(),
        1 => ExactNum::from_u8(9, px).ldexp(-1, px, ev),
        2 => ExactNum::from_u8(5, px),
        3 => ExactNum::from_u8(6, px),
        4 => cc.pi(px, RoundingMode::Down).ldexp(1, px, ev),
        5 => cc.pi(px, RoundingMode::Up).ldexp(1, px, ev),
        6 => ExactNum::from_u8(13, px).ldexp(-1, px, ev),
        7 => four().sub(&pow2(px, 2 - px as Exponent), px, ev),
        8 => four().add(&pow2(px, 3 - px as Exponent), px, ev),
        _ => ExactNum::parse("6.2832", Radix::Dec, px, ev, cc),
    };
    if neg {
        x.neg()
    } else {
        x
    }
}

/// Precisions: 1 (the minimum), the word boundaries at 32 and 64, 128, 1024, and 100032 bits in the full tier.
fn precisions() -> Vec<usize> {
    let mut ps = vec![1, 31, 32, 33, 63, 64, 65, 127, 128, 129, 1024];
    if !crate::mpfr::common::fast_tier_skips_100032_bits(
        "rem_pi_named_points_all_modes (100032 bits)",
    ) {
        ps.push(100_032);
    }
    ps
}

/// Every named point, both signs, every mode, every precision; each point at the word precision of `p` (the result
/// is the point itself or its exact neighbour) and one word wider (the result is the point rounded to `p`).
#[test]
fn rem_pi_named_points_all_modes() -> Res {
    let mut cc = Consts::new()?;
    let mut n = 0;
    for p in precisions() {
        for px in [storage(p), storage(p) + WORD_BIT_SIZE] {
            for (i, name) in NAMES.iter().enumerate() {
                for neg in [false, true] {
                    let x = named_point(i, neg, px, &mut cc);
                    let info = format!("{}{name} at {px} bits", if neg { "-" } else { "" });
                    cc = check_point(x, p, &info, cc)?;
                    n += 1;
                }
            }
        }
    }
    eprintln!(
        "rem_pi_named_points_all_modes: {n} points x {} modes",
        MODES.len()
    );
    assert_eq!(n, precisions().len() * 2 * 20);
    Ok(())
}

/// Exhaustive at small precision: every `x = ±(M / 2^8 + t / 2^68) * 2^3` with `M` in `128..256` (an 8-bit
/// leading part covering `[4, 8)`, both sides of 2π) and `t` in `0..16` (4 bits just below a 64-bit rounding
/// point: exact, below, at and above the midpoint), stored at 128 bits, every mode, at p = 1 and 64 (the tail is
/// rounded away) and 128 (exact).
#[test]
fn rem_pi_exhaustive_small_grid() -> Res {
    let ev = RoundingMode::ToEven;
    let mut cc = Consts::new()?;
    let mut n = 0;
    for m in 128u8..=255 {
        for t in 0u8..16 {
            for neg in [false, true] {
                for p in [1, 64, 128] {
                    let lead = ExactNum::from_u8(m, 128).ldexp(3 - 8, 128, ev);
                    let tail = ExactNum::from_u8(t, 128).ldexp(3 - 68, 128, ev);
                    let x = lead.add(&tail, 128, ev);
                    let x = if neg { x.neg() } else { x };
                    let info = format!("{}(M={m}, t={t})", if neg { "-" } else { "+" });
                    cc = check_point(x, p, &info, cc)?;
                    n += 1;
                }
            }
        }
    }
    eprintln!(
        "rem_pi_exhaustive_small_grid: {n} points x {} modes",
        MODES.len()
    );
    assert_eq!(n, 128 * 16 * 2 * 3);
    Ok(())
}

/// Mantissa kinds used by the large-argument rem_pi tests: `2^e`, a π/4-like significand,
/// a significand just under 1, and π rounded down or up (so `π · 2^e` sits next to a
/// multiple of 2π).
fn large_arg(k: usize, e: i64, neg: bool, px: usize, cc: &mut Consts) -> ExactNum {
    let ev = RoundingMode::ToEven;
    let x = match k {
        0 => ExactNum::from_u8(1, px).ldexp(e, px, ev),
        1 => ExactNum::parse(
            "0.78539816339744830961566084581987572104929234984377",
            Radix::Dec,
            px,
            ev,
            cc,
        )
        .ldexp(e, px, ev),
        2 => ExactNum::parse(
            "0.99999999999999999999999999999999999999999999999999",
            Radix::Dec,
            px,
            ev,
            cc,
        )
        .ldexp(e, px, ev),
        3 => cc.pi(px, RoundingMode::Down).ldexp(e, px, ev),
        _ => cc.pi(px, RoundingMode::Up).ldexp(e, px, ev),
    };
    if neg {
        x.neg()
    } else {
        x
    }
}

/// An argument whose mantissa is wider than `p + 16384` bits and `|x| >= 2π`. Replacing
/// `p.max(self.mantissa_max_bit_len())` at util.rs:21 with `p` makes `p_max` fall below
/// the first working precision, so rem_pi returns `PrecisionRetryExhausted` (NaN) instead
/// of the MPFR value. `px = 16512` is just past that bound at `p = 1`; `32768` is a full
/// extra word-block wider.
#[test]
fn rem_pi_wide_argument_all_modes() -> Res {
    let mut cc = Consts::new()?;
    let mut n = 0;
    for p in [1usize, 64] {
        for px in [16512usize, 32768] {
            for e in [3i64, 5, 66_000] {
                for k in 0..5 {
                    for neg in [false, true] {
                        let x = large_arg(k, e, neg, px, &mut cc);
                        let info = format!("k{k} e{e} {} px{px}", if neg { "neg" } else { "pos" });
                        cc = check_point(x, p, &info, cc)?;
                        n += 1;
                    }
                }
            }
        }
    }
    eprintln!(
        "rem_pi_wide_argument_all_modes: {n} points x {} modes",
        MODES.len()
    );
    assert_eq!(n, 2 * 2 * 3 * 5 * 2);
    Ok(())
}

/// Bit-for-bit rem_pi against MPFR for `|x| >> 2π`, covering the bounded Ziv loop and the
/// truncated reduced argument (util.rs:40-68 and :107-108). Value tests otherwise stop at
/// `|x| < 8`. Each point is stored at the word precision of `p` and one word wider.
#[test]
fn rem_pi_large_exponents_all_modes() -> Res {
    let mut cc = Consts::new()?;
    let mut n = 0;
    for p in [1usize, 32, 33, 64, 65, 128, 1024] {
        for px in [storage(p), storage(p) + WORD_BIT_SIZE] {
            for e in [3i64, 4, 5, 64, 65, 128, 129, 1000, 66_000] {
                for k in 0..5 {
                    for neg in [false, true] {
                        let x = large_arg(k, e, neg, px, &mut cc);
                        let info = format!("k{k} e{e} {} px{px}", if neg { "neg" } else { "pos" });
                        cc = check_point(x, p, &info, cc)?;
                        n += 1;
                    }
                }
            }
        }
    }
    eprintln!(
        "rem_pi_large_exponents_all_modes: {n} points x {} modes",
        MODES.len()
    );
    assert_eq!(n, 7 * 2 * 9 * 5 * 2);
    Ok(())
}

/// rem_pi of arguments at exponent `2^20` (full tier): both signs, every mantissa kind, at
/// `p = 1` and `64`. Completes the large-exponent value check past 66000.
#[test]
fn rem_pi_two_to_the_20_all_modes() -> Res {
    if crate::mpfr::common::fast_tier_skips_100032_bits("rem_pi_two_to_the_20_all_modes") {
        return Ok(());
    }
    let mut cc = Consts::new()?;
    let mut n = 0;
    let e = 1i64 << 20;
    for p in [1usize, 64] {
        let px = storage(p);
        for k in 0..5 {
            for neg in [false, true] {
                let x = large_arg(k, e, neg, px, &mut cc);
                let info = format!("k{k} e{e} {} px{px}", if neg { "neg" } else { "pos" });
                cc = check_point(x, p, &info, cc)?;
                n += 1;
            }
        }
    }
    eprintln!(
        "rem_pi_two_to_the_20_all_modes: {n} points x {} modes",
        MODES.len()
    );
    assert_eq!(n, 2 * 5 * 2);
    Ok(())
}
