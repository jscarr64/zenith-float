//! sin, cos, tan and sin_cos of `2^E` far past main's old 2^16 π cap (Jeff 2026-11-28 6:12 PM CT). π carries the full
//! exponent, so the reduced argument is right; it must then be rounded back to the working precision before the
//! series, or the series runs at `p + E` bits (sin(2^(10^6)) took 15 s at f051a9c3, MPFR 0.1 s; sin(2^(2^24)) did
//! not finish in 900 s, MPFR 3.6 s). Expected values from MPFR (through `rug`); every argument runs under a time
//! bound, so the slow path fails the test.

use crate::mpfr::common::{assert_exact_eq, mpfr_reference_with};
use crate::mpfr::exact_bit_functions::MODES;
use crate::mpfr::retry_budget::{round_of, ternary};
use rug::ops::AssignRound;
use rug::Float;
use std::sync::mpsc;
use std::time::{Duration, Instant};
use zenith_float_num::{Consts, ExactNum, RoundingMode};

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
    let rows = rx.recv_timeout(limit).map_err(|_| {
        format!(
            "trig of 2^{e} did not finish within {} s (series at the π width?)",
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

/// 2^(2^24), ToEven and Up, within 300 s (f051a9c3: one sin call did not finish in 900 s). Full tier only.
#[test]
fn trig_of_two_to_the_2_24_is_bounded() -> Res {
    if crate::mpfr::common::fast_tier_skips_100032_bits("trig_of_two_to_the_2_24_is_bounded") {
        return Ok(());
    }
    const M: [RoundingMode; 2] = [RoundingMode::ToEven, RoundingMode::Up];
    let rows = trig_of_pow2(1 << 24, &M, Duration::from_secs(300))?;
    check_rows(1 << 24, rows)
}
