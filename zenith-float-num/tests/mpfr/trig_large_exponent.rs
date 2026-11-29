//! sin, cos, tan and sin_cos of `2^E` far past main's old 2^16 π cap (Jeff 2026-11-28 6:12 PM CT). π carries the full
//! exponent, so the reduced argument is right; it must then be rounded back to the working precision before the
//! series, or the series runs at `p + E` bits (sin(2^(10^6)) took 15 s at f051a9c3, MPFR 0.1 s; sin(2^(2^24)) did
//! not finish in 900 s, MPFR 3.6 s). Expected values from MPFR (through `rug`); every argument runs under a time
//! bound, so the slow path fails the test.

use crate::mpfr::common::{assert_exact_eq, conv_to_mpfr, mpfr_reference_with};
use crate::mpfr::exact_bit_functions::MODES;
use crate::mpfr::retry_budget::{round_of, ternary};
use rug::ops::AssignRound;
use rug::Float;
use std::ops::Neg;
use std::sync::mpsc;
use std::time::{Duration, Instant};
use zenith_float_num::{Consts, ExactNum, Radix, RoundingMode, WORD_BIT_SIZE};
use zenith_float_testkit::test_time;

type Res = Result<(), Box<dyn std::error::Error>>;

const P: usize = 64;

/// sin, cos, tan and the two halves of sin_cos of `2^e` in `modes`, on a worker thread; an error past `limit`.
type Rows = Vec<(RoundingMode, [ExactNum; 5])>;
fn trig_of_pow2(
    e: i64,
    modes: &'static [RoundingMode],
    limit: Duration,
) -> Result<Rows, Box<dyn std::error::Error>> {
    let (tx, rx) = mpsc::channel();
    std::thread::spawn(move || {
        let run = || -> Result<Rows, zenith_float_num::Error> {
            let mut cc = Consts::new()?;
            let x = ExactNum::from_u8(1, P).ldexp(e, P, RoundingMode::ToEven);
            let mut rows = Vec::new();
            for &rm in modes {
                let (s, c) = x.sin_cos(P, rm, &mut cc);
                rows.push((
                    rm,
                    [x.sin(P, rm, &mut cc), x.cos(P, rm, &mut cc), x.tan(P, rm, &mut cc), s, c],
                ));
            }
            Ok(rows)
        };
        let _ = tx.send(run());
    });
    let t = Instant::now();
    let rows = test_time::wait_row(&rx, limit).map_err(|w| {
        format!(
            "trig of 2^{e} did not finish within {} s (series at the π width?): {w:?}",
            limit.as_secs()
        )
    })??;
    eprintln!(
        "trig of 2^{e}: {} modes in {} ms",
        modes.len(),
        t.elapsed().as_millis()
    );
    Ok(rows)
}

/// Checks the rows against MPFR at 64 bits (sin_cos's halves against sin and cos).
fn check_rows(e: i64, rows: Rows) -> Res {
    let mut cc = Consts::new()?;
    let mut x = Float::with_val(64, 1);
    x <<= e as isize;
    const NAME: [&str; 5] = ["sin", "cos", "tan", "sin_cos.0", "sin_cos.1"];
    for (rm, f) in &rows {
        for (i, got) in f.iter().enumerate() {
            let (w, _) = mpfr_reference_with(P as u32, *rm, |r, rnd| {
                let o = match i {
                    1 | 4 => r.assign_round(x.cos_ref(), round_of(rnd)),
                    2 => r.assign_round(x.tan_ref(), round_of(rnd)),
                    _ => r.assign_round(x.sin_ref(), round_of(rnd)),
                };
                ternary(o)
            })?;
            assert_exact_eq(got, &w, P, &format!("{}(2^{e}) {rm:?}", NAME[i]), &mut cc)?;
        }
    }
    Ok(())
}

/// 2^66000 (just past main's cap) and 2^(10^6), every mode, 60 s per exponent (f051a9c3: about 15 s per call).
#[test]
fn trig_of_two_to_the_e_matches_mpfr() -> Res {
    for e in [66_000i64, 1_000_000] {
        let rows = trig_of_pow2(e, &MODES, Duration::from_secs(60))?;
        check_rows(e, rows)?;
    }
    Ok(())
}

/// 2^(2^24), every mode, within 300 s (f051a9c3: one sin call did not finish in 900 s). Full tier only.
#[test]
fn trig_of_two_to_the_2_24_is_bounded() -> Res {
    if crate::mpfr::common::fast_tier_skips_100032_bits("trig_of_two_to_the_2_24_is_bounded") {
        return Ok(());
    }
    let rows = trig_of_pow2(1 << 24, &MODES, Duration::from_secs(300))?;
    check_rows(1 << 24, rows)
}

fn storage(p: usize) -> usize {
    p.div_ceil(WORD_BIT_SIZE) * WORD_BIT_SIZE
}

/// Same mantissa kinds as the large rem_pi tests: `2^e`, π/4-like, just under 1, and π↓/π↑ · 2^e.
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

/// sin, cos, tan and both halves of sin_cos of `x` in every mode, on a worker thread;
/// an error if the row does not finish within `limit`.
type TrigRow = (Vec<[ExactNum; 5]>, Consts, ExactNum);
fn trig_all_modes(
    x: ExactNum,
    p: usize,
    limit: Duration,
    info: &str,
) -> Result<TrigRow, Box<dyn std::error::Error>> {
    let (tx, rx) = mpsc::channel();
    std::thread::spawn(move || {
        let run = || -> Result<TrigRow, zenith_float_num::Error> {
            let mut cc = Consts::new()?;
            let mut rows = Vec::new();
            for &rm in &MODES {
                let (s, c) = x.sin_cos(p, rm, &mut cc);
                rows.push([
                    x.sin(p, rm, &mut cc),
                    x.cos(p, rm, &mut cc),
                    x.tan(p, rm, &mut cc),
                    s,
                    c,
                ]);
            }
            Ok((rows, cc, x))
        };
        let _ = tx.send(run());
    });
    let (rows, cc, x) = test_time::wait_row(&rx, limit).map_err(|w| {
        format!(
            "trig({info}) at p={p} did not finish within {} s (series at the π width?): {w:?}",
            limit.as_secs()
        )
    })??;
    Ok((rows, cc, x))
}

/// Checks every mode of sin, cos, tan and sin_cos against MPFR at `p` bits (trig rounds at
/// `p` itself; rem_pi rounds at the word precision).
fn check_trig_arg(x: ExactNum, p: usize, info: &str, limit: Duration) -> Res {
    let (rows, mut cc, x) = trig_all_modes(x, p, limit, info)?;
    let mpx = x.mantissa_max_bit_len().ok_or("x is not a number")?;
    let fx = conv_to_mpfr(mpx, &x, &mut cc)?;
    const NAME: [&str; 5] = ["sin", "cos", "tan", "sin_cos.0", "sin_cos.1"];
    for (rm, f) in MODES.iter().zip(&rows) {
        for (i, got) in f.iter().enumerate() {
            let (w, _) = mpfr_reference_with(p as u32, *rm, |r, rnd| {
                let o = match i {
                    1 | 4 => r.assign_round(fx.cos_ref(), round_of(rnd)),
                    2 => r.assign_round(fx.tan_ref(), round_of(rnd)),
                    _ => r.assign_round(fx.sin_ref(), round_of(rnd)),
                };
                ternary(o)
            })?;
            assert_exact_eq(got, &w, p, &format!("{}({info}) {rm:?}", NAME[i]), &mut cc)?;
        }
    }
    Ok(())
}

/// sin, cos, tan and sin_cos of large arguments, both signs, several precisions, multi-bit
/// mantissas and near-multiples of π, every mode, against MPFR. The earlier tests in this
/// file cover only `+2^e` at 64 bits.
#[test]
fn trig_large_both_signs_precisions() -> Res {
    let mut cc = Consts::new()?;
    let mut n = 0;
    let limit = Duration::from_secs(60);
    for p in [1usize, 32, 33, 64, 128, 1024] {
        let px = storage(p).max(64);
        for e in [3i64, 64, 66_000] {
            for k in 0..5 {
                for neg in [false, true] {
                    let x = large_arg(k, e, neg, px, &mut cc);
                    let info =
                        format!("k{k} e{e} {} px{px} p={p}", if neg { "neg" } else { "pos" });
                    check_trig_arg(x, p, &info, limit)?;
                    n += 1;
                }
            }
        }
    }
    eprintln!(
        "trig_large_both_signs_precisions: {n} arguments x {} modes x 5 functions",
        MODES.len()
    );
    assert_eq!(n, 6 * 3 * 5 * 2);
    Ok(())
}

/// Wider mantissas (one word above the stored precision) at exponent 66000, and both signs
/// plus every mantissa kind of `2^(10^6)` at 64 bits (the `+2^e` 64-bit cases are already
/// in [`trig_of_two_to_the_e_matches_mpfr`]).
#[test]
fn trig_large_wider_mantissas_and_1e6() -> Res {
    let mut cc = Consts::new()?;
    let mut n = 0;
    let limit = Duration::from_secs(60);
    for p in [1usize, 64, 1024] {
        let px = storage(p).max(64) + WORD_BIT_SIZE;
        let e = 66_000i64;
        for k in 0..5 {
            for neg in [false, true] {
                let x = large_arg(k, e, neg, px, &mut cc);
                let info = format!(
                    "wide k{k} e{e} {} px{px} p={p}",
                    if neg { "neg" } else { "pos" }
                );
                check_trig_arg(x, p, &info, limit)?;
                n += 1;
            }
        }
    }
    let p = 64usize;
    let px = storage(p);
    let e = 1_000_000i64;
    for k in 0..5 {
        for neg in [false, true] {
            let x = large_arg(k, e, neg, px, &mut cc);
            let info = format!("k{k} e{e} {} px{px} p={p}", if neg { "neg" } else { "pos" });
            check_trig_arg(x, p, &info, limit)?;
            n += 1;
        }
    }
    eprintln!(
        "trig_large_wider_mantissas_and_1e6: {n} arguments x {} modes x 5 functions",
        MODES.len()
    );
    assert_eq!(n, 3 * 5 * 2 + 5 * 2);
    Ok(())
}
