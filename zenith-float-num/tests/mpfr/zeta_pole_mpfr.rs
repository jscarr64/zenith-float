//! POLE-08 against MPFR: `riemann_zeta(1)` is `+Inf` in every rounding mode, and the p-bit neighbours of 1
//! (`1 + 2^(1-p)` above, `1 - 2^-p` below) are finite and match `mpfr_zeta` at the same precision and mode.
//! Also: `1 ± 2^-(p+40)` stored at precision `p+128`, and an exact 1 stored at `p+128` with the inexact flag
//! set (MPFR's exact-input semantics: the value is 1, so the result is `+Inf`).
//! `RoundingMode::None` is checked against the strict None oracle (MPFR toward zero at the storage precision).

use crate::mpfr::common::{assert_exact_eq, conv_to_mpfr, mpfr_reference_with};
use crate::mpfr::retry_budget::{round_of, ternary};
use rug::ops::AssignRound;
use zenith_float_num::{Consts, ExactNum, RoundingMode};

fn describe(z: &ExactNum) -> String {
    format!(
        "{z:?} inf_pos={} inf_neg={} nan={} err={:?}",
        z.is_inf_pos(),
        z.is_inf_neg(),
        z.is_nan(),
        z.err()
    )
}

type Res = Result<(), Box<dyn std::error::Error>>;

const MODES: [RoundingMode; 7] = [
    RoundingMode::None,
    RoundingMode::ToEven,
    RoundingMode::ToOdd,
    RoundingMode::Up,
    RoundingMode::Down,
    RoundingMode::ToZero,
    RoundingMode::FromZero,
];

const PRECS: &[usize] = &[
    1, 2, 3, 4, 7, 8, 9, 15, 16, 31, 32, 33, 53, 63, 64, 65, 113, 127, 128, 129, 255, 256, 257,
    511, 512, 513, 1024, 2048, 4096, 8192,
];

fn pow2(p: usize, k: i64) -> ExactNum {
    ExactNum::from_word(1, p).ldexp(k, p, RoundingMode::None)
}

fn neighbour(p: usize, up: bool) -> ExactNum {
    let one = ExactNum::from_word(1, p);
    let d = pow2(p, if up { 1 - p as i64 } else { -(p as i64) });
    if up {
        ExactNum::add_ref(&one, &d, p, RoundingMode::None)
    } else {
        ExactNum::sub_ref(&one, &d, p, RoundingMode::None)
    }
}

#[test]
fn zeta_pole_and_neighbours_match_mpfr() -> Res {
    let mut cc = Consts::new()?;
    let mut fails = Vec::new();
    let mut pole_cases = 0usize;
    let mut neighbour_cases = 0usize;
    for &p in PRECS {
        let p32 = u32::try_from(p)?;
        let inputs: [(&str, ExactNum, bool); 3] = [
            ("s=1", ExactNum::from_word(1, p), true),
            ("neighbour above", neighbour(p, true), false),
            ("neighbour below", neighbour(p, false), false),
        ];
        for (name, s, pole) in &inputs {
            let fs = conv_to_mpfr(p, s, &mut cc)?;
            for &rm in &MODES {
                let got = s.riemann_zeta(p, rm, &mut cc);
                let (want, _) = mpfr_reference_with(p32, rm, |r, rnd| {
                    ternary(r.assign_round(fs.zeta_ref(), round_of(rnd)))
                })?;
                if *pole {
                    pole_cases += 1;
                } else {
                    neighbour_cases += 1;
                }
                let info = format!("zeta({name}) p={p} {rm:?}");
                if *pole && !(want.is_infinite() && want.is_sign_positive()) {
                    fails.push(format!("{info}: MPFR itself is not +Inf: {want}"));
                }
                let same = if want.is_infinite() {
                    got.is_inf() && got.is_negative() == want.is_sign_negative()
                } else if want.is_nan() {
                    got.is_nan()
                } else {
                    !got.is_inf()
                        && !got.is_nan()
                        && assert_exact_eq(&got, &want, p, &info, &mut cc).is_ok()
                };
                if !same {
                    fails.push(format!("{info}: MPFR {want}, zenith {}", describe(&got)));
                }
            }
        }
    }
    eprintln!("mpfr zeta pole cases {pole_cases}, neighbour cases {neighbour_cases}");
    if fails.is_empty() {
        Ok(())
    } else {
        Err(format!(
            "POLE-08 MPFR: {} mismatches:\n{}",
            fails.len(),
            fails.join("\n")
        )
        .into())
    }
}

/// Wide-stored near-1 coverage (Cassie POLE-08 review finding 3).
///
/// `s = 1 ± 2^-(p+40)` is built at operand precision `p+128` and evaluated at `p`. The value is
/// not 1, so the result is finite: positive above 1 and negative below, matching `mpfr_zeta`.
/// An exact 1 stored at `p+128` with the inexact flag set is still the pole: `+Inf`, exact,
/// because MPFR (and the library) look at the stored value, not the flag.
#[test]
fn zeta_pole_wide_stored_near_one_and_inexact_one_match_mpfr() -> Res {
    const WIDE_PRECS: &[usize] = &[1, 2, 64, 8192];
    let mut cc = Consts::new()?;
    let mut fails = Vec::new();
    let mut near_cases = 0usize;
    let mut inexact_one_cases = 0usize;
    for &p in WIDE_PRECS {
        let p32 = u32::try_from(p)?;
        let sp = p + 128;
        let one_wide = ExactNum::from_word(1, sp);
        let delta = pow2(sp, -((p as i64) + 40));
        let above = ExactNum::add_ref(&one_wide, &delta, sp, RoundingMode::None);
        let below = ExactNum::sub_ref(&one_wide, &delta, sp, RoundingMode::None);
        match above.compare(&one_wide) {
            Some(c) if c > 0 => {}
            c => {
                fails.push(format!(
                    "p={p}: 1+2^-(p+40) at p+128 is not above 1 (compare={c:?})"
                ));
                continue;
            }
        }
        match below.compare(&one_wide) {
            Some(c) if c < 0 => {}
            c => {
                fails.push(format!(
                    "p={p}: 1-2^-(p+40) at p+128 is not below 1 (compare={c:?})"
                ));
                continue;
            }
        }
        let sides: [(&str, ExactNum, bool); 2] =
            [("1+2^-(p+40)", above, true), ("1-2^-(p+40)", below, false)];
        for (name, s, expect_pos) in &sides {
            // Operand is stored at p+128; convert at that precision, then zeta into p bits.
            let fs = conv_to_mpfr(sp, s, &mut cc)?;
            for &rm in &MODES {
                near_cases += 1;
                let got = s.riemann_zeta(p, rm, &mut cc);
                let (want, _) = mpfr_reference_with(p32, rm, |r, rnd| {
                    ternary(r.assign_round(fs.zeta_ref(), round_of(rnd)))
                })?;
                let info = format!("zeta({name}) stored_at={sp} eval_p={p} {rm:?}");
                if got.is_inf() || got.is_nan() {
                    fails.push(format!(
                        "{info}: expected finite, zenith {}",
                        describe(&got)
                    ));
                    continue;
                }
                if got.is_negative() == *expect_pos {
                    fails.push(format!(
                        "{info}: expected sign {}, zenith {}",
                        if *expect_pos { "positive" } else { "negative" },
                        describe(&got)
                    ));
                    continue;
                }
                if want.is_infinite() || want.is_nan() {
                    fails.push(format!("{info}: MPFR itself is not finite: {want}"));
                    continue;
                }
                if assert_exact_eq(&got, &want, p, &info, &mut cc).is_err() {
                    fails.push(format!("{info}: MPFR {want}, zenith {}", describe(&got)));
                }
            }
        }
        let mut inexact_one = ExactNum::from_word(1, sp);
        inexact_one.set_inexact(true);
        if !inexact_one.inexact() {
            fails.push(format!("p={p}: could not mark the wide-stored 1 inexact"));
            continue;
        }
        let fs_one = conv_to_mpfr(sp, &inexact_one, &mut cc)?;
        for &rm in &MODES {
            inexact_one_cases += 1;
            let got = inexact_one.riemann_zeta(p, rm, &mut cc);
            let (want, _) = mpfr_reference_with(p32, rm, |r, rnd| {
                ternary(r.assign_round(fs_one.zeta_ref(), round_of(rnd)))
            })?;
            let info = format!("zeta(inexact exact-1) stored_at={sp} eval_p={p} {rm:?}");
            if !(want.is_infinite() && want.is_sign_positive()) {
                fails.push(format!("{info}: MPFR itself is not +Inf: {want}"));
            }
            let exact = !got.inexact() && !got.inexact_accumulated();
            if !(got.is_inf_pos() && exact) {
                fails.push(format!(
                    "{info}: expected +Inf exact, zenith {}",
                    describe(&got)
                ));
            }
        }
    }
    eprintln!(
        "mpfr zeta wide-stored near-1 cases {near_cases}, inexact-one cases {inexact_one_cases}"
    );
    if fails.is_empty() {
        Ok(())
    } else {
        Err(format!(
            "POLE-08 wide-stored MPFR: {} mismatches:\n{}",
            fails.len(),
            fails.join("\n")
        )
        .into())
    }
}
