//! `riemann_zeta(1)` is `+Inf`, exact, in every rounding mode (POLE-08).
//!
//! On main the kernel returns `NaN(InvalidArgument)` at the pole (`zeta_real` → `InvalidArgument`;
//! `specials_oracle::POLE08_ZETA_HELD` still expects NaN). The pole tests fail until the public result
//! is `+Inf` and exact. Precision lists include `MIN_PRECISION`, the `from_u8` 8-bit threshold, the
//! 32-bit word/usize boundary and the F5 NOVERDICT precisions up to 8192. Uses `from_word`, not
//! `from_u8`, at `p < 8`.
//!
//! Neighbours of 1 at precision `p` (ulp of 1 is `2^(1-p)`; ulp just below 1 is `2^-p`):
//! `1 + 2^(1-p)` and `1 - 2^-p`. Both are finite; `tests/mpfr/zeta_pole_mpfr.rs` compares them with MPFR.

use zenith_float_num::{Consts, Error, ExactNum, RoundingMode, INF_NEG, INF_POS, NAN};

const MODES: [RoundingMode; 7] = [
    RoundingMode::ToEven,
    RoundingMode::ToOdd,
    RoundingMode::Up,
    RoundingMode::Down,
    RoundingMode::ToZero,
    RoundingMode::FromZero,
    RoundingMode::None,
];

/// A-to-Z precision list for the pole.
const PRECS: &[usize] = &[
    1, 2, 3, 4, 7, 8, 9, 15, 16, 31, 32, 33, 53, 63, 64, 65, 113, 127, 128, 129, 255, 256, 257,
    511, 512, 513, 1024, 2048, 4096, 8192,
];

fn pole_ok(z: &ExactNum) -> bool {
    z.is_inf_pos() && !z.inexact() && !z.inexact_accumulated() && !z.is_nan()
}

fn describe(z: &ExactNum) -> String {
    format!(
        "got {z:?} inf_pos={} inexact={} acc={} nan={} err={:?}",
        z.is_inf_pos(),
        z.inexact(),
        z.inexact_accumulated(),
        z.is_nan(),
        z.err()
    )
}

fn report(what: &str, fails: Vec<String>) -> Result<(), String> {
    if fails.is_empty() {
        Ok(())
    } else {
        Err(format!(
            "POLE-08: {what}; {} failures:\n{}",
            fails.len(),
            fails.join("\n")
        ))
    }
}

#[test]
fn riemann_zeta_at_one_is_pos_inf_exact_in_every_mode() -> Result<(), String> {
    let mut cc = Consts::new().map_err(|e| format!("{e:?}"))?;
    let mut fails = Vec::new();
    for &p in PRECS {
        let one = ExactNum::from_word(1, p);
        for &rm in &MODES {
            let z = one.riemann_zeta(p, rm, &mut cc);
            if !pole_ok(&z) {
                fails.push(format!("p={p} {rm:?}: {}", describe(&z)));
            }
        }
    }
    report("zeta(1) must be +Inf and exact in every mode", fails)
}

#[test]
fn riemann_zeta_at_inexact_stored_one_is_pos_inf_exact() -> Result<(), String> {
    let mut cc = Consts::new().map_err(|e| format!("{e:?}"))?;
    let mut fails = Vec::new();
    for &p in PRECS {
        let mut one = ExactNum::from_word(1, p);
        one.set_inexact(true);
        if !one.inexact() {
            return Err(format!("p={p}: could not mark the stored 1 inexact"));
        }
        for &rm in &MODES {
            let z = one.riemann_zeta(p, rm, &mut cc);
            if !pole_ok(&z) {
                fails.push(format!("p={p} {rm:?}: {}", describe(&z)));
            }
        }
    }
    report(
        "zeta of an inexact stored 1 (value exactly 1) must be +Inf and exact in every mode",
        fails,
    )
}

/// `2^k` at precision `p` (exact).
fn pow2(p: usize, k: i64) -> ExactNum {
    ExactNum::from_word(1, p).ldexp(k, p, RoundingMode::None)
}

/// The p-bit neighbour of 1 above (`up`) or below.
fn neighbour(p: usize, up: bool) -> ExactNum {
    let one = ExactNum::from_word(1, p);
    let k = if up { 1 - p as i64 } else { -(p as i64) };
    let d = pow2(p, k);
    if up {
        ExactNum::add_ref(&one, &d, p, RoundingMode::None)
    } else {
        ExactNum::sub_ref(&one, &d, p, RoundingMode::None)
    }
}

fn check_neighbour(p: usize, up: bool, cc: &mut Consts, fails: &mut Vec<String>) {
    let s = neighbour(p, up);
    let one = ExactNum::from_word(1, p);
    let side = if up { "above" } else { "below" };
    match s.compare(&one) {
        Some(c) if (up && c > 0) || (!up && c < 0) => {}
        c => {
            fails.push(format!(
                "p={p} neighbour {side}: construction wrong, cmp={c:?}"
            ));
            return;
        }
    }
    for &rm in &MODES {
        let z = s.riemann_zeta(p, rm, cc);
        let sign_ok = if up { z.is_positive() } else { z.is_negative() };
        if z.is_inf() || z.is_nan() || z.is_zero() || !sign_ok {
            fails.push(format!("p={p} {rm:?} neighbour {side}: {}", describe(&z)));
        }
    }
}

/// One quarter of the precisions (index mod 4). Sequential in one test this was the
/// straggler of this binary in debug (116 s measured 2026-12-24, threads=4; unfinished
/// in the logs4 90 min debug step); split, RUST_TEST_THREADS=4 runs parts in parallel.
fn riemann_zeta_neighbours_of_one_are_finite(part: usize) -> Result<(), String> {
    let mut cc = Consts::new().map_err(|e| format!("{e:?}"))?;
    let mut fails = Vec::new();
    let mut n_precs = 0usize;
    for &p in PRECS
        .iter()
        .enumerate()
        .filter(|(i, _)| i % 4 == part)
        .map(|(_, p)| p)
    {
        n_precs += 1;
        check_neighbour(p, true, &mut cc, &mut fails);
        check_neighbour(p, false, &mut cc, &mut fails);
    }
    assert_eq!(
        n_precs,
        [8, 8, 7, 7][part],
        "part {part} ran {n_precs} precisions of 30"
    );
    report(
        "zeta of the p-bit neighbours of 1 must be finite, positive above 1 and negative below 1",
        fails,
    )
}

#[test]
fn riemann_zeta_neighbours_of_one_are_finite_0() -> Result<(), String> {
    riemann_zeta_neighbours_of_one_are_finite(0)
}

#[test]
fn riemann_zeta_neighbours_of_one_are_finite_1() -> Result<(), String> {
    riemann_zeta_neighbours_of_one_are_finite(1)
}

#[test]
fn riemann_zeta_neighbours_of_one_are_finite_2() -> Result<(), String> {
    riemann_zeta_neighbours_of_one_are_finite(2)
}

#[test]
fn riemann_zeta_neighbours_of_one_are_finite_3() -> Result<(), String> {
    riemann_zeta_neighbours_of_one_are_finite(3)
}

/// Exhaustive small-p sweep: every p in 1..=16, every mode; the pole, both neighbours, and the
/// controls +0, -0, -1, +2 (which must not become Inf).
#[test]
fn riemann_zeta_small_p_exhaustive_pole_neighbours_controls() -> Result<(), String> {
    let mut cc = Consts::new().map_err(|e| format!("{e:?}"))?;
    let mut fails = Vec::new();
    let mut pole_cases = 0usize;
    let mut other_cases = 0usize;
    for p in 1..=16usize {
        let zero = ExactNum::new(p);
        let controls: [(&str, ExactNum, i32); 4] = [
            ("+0", ExactNum::new(p), -1),
            ("-0", zero.neg_ref(), -1),
            ("-1", ExactNum::from_word(1, p).neg_ref(), -1),
            ("+2", ExactNum::from_word(2, p), 1),
        ];
        for up in [true, false] {
            other_cases += MODES.len();
            check_neighbour(p, up, &mut cc, &mut fails);
        }
        for &rm in &MODES {
            let z = ExactNum::from_word(1, p).riemann_zeta(p, rm, &mut cc);
            pole_cases += 1;
            if !pole_ok(&z) {
                fails.push(format!("p={p} {rm:?} s=1: {}", describe(&z)));
            }
            for (name, s, want_sign) in &controls {
                other_cases += 1;
                let z = s.riemann_zeta(p, rm, &mut cc);
                let sign_ok = if *want_sign < 0 { z.is_negative() } else { z.is_positive() };
                if z.is_inf() || z.is_nan() || z.is_zero() || !sign_ok {
                    fails.push(format!("p={p} {rm:?} s={name}: {}", describe(&z)));
                }
            }
        }
    }
    eprintln!("small-p sweep: pole cases {pole_cases}, neighbour/control cases {other_cases}");
    report("small-p exhaustive sweep p=1..=16", fails)
}

/// Special inputs and controls that must not take the pole branch.
#[test]
fn riemann_zeta_special_inputs_and_controls() -> Result<(), String> {
    let mut cc = Consts::new().map_err(|e| format!("{e:?}"))?;
    let mut fails = Vec::new();
    for &p in &[1usize, 8, 32, 53, 64, 256, 1024] {
        for &rm in &MODES {
            // zeta(+Inf) = 1.
            let z = INF_POS.riemann_zeta(p, rm, &mut cc);
            if z.compare(&ExactNum::from_word(1, p)) != Some(0) {
                fails.push(format!("p={p} {rm:?} s=+Inf: {}", describe(&z)));
            }
            // NaN in: NaN out.
            let z = NAN.riemann_zeta(p, rm, &mut cc);
            if !z.is_nan() {
                fails.push(format!("p={p} {rm:?} s=NaN: {}", describe(&z)));
            }
            let z = INF_NEG.riemann_zeta(p, rm, &mut cc);
            if z.is_inf_pos() {
                fails.push(format!("p={p} {rm:?} s=-Inf gave +Inf: {}", describe(&z)));
            }
            // Trivial zeros.
            for n in [2u64, 4] {
                let z = ExactNum::from_word(n, p)
                    .neg_ref()
                    .riemann_zeta(p, rm, &mut cc);
                if !z.is_zero() || z.is_negative() {
                    fails.push(format!("p={p} {rm:?} s={n}: {}", describe(&z)));
                }
            }
            // Large positive s: 1 up to rounding (directed modes at tiny p may give 2).
            let z = ExactNum::from_word(400, p).riemann_zeta(p, rm, &mut cc);
            if z.is_inf() || z.is_nan() || !z.is_positive() {
                fails.push(format!("p={p} {rm:?} s=400: {}", describe(&z)));
            }
            // Large negative odd integer: |s| = 2^64 + 1 overflows by the reflection formula;
            // not the pole (+Inf). (Negative even integers are the trivial zeros.)
            let wide = p.max(128);
            let big_odd = ExactNum::add_ref(
                &pow2(wide, 64),
                &ExactNum::from_word(1, wide),
                wide,
                RoundingMode::None,
            )
            .neg_ref();
            let z = big_odd.riemann_zeta(p, rm, &mut cc);
            if z.is_inf_pos() || (!z.is_inf_neg() && (z.is_nan() || !z.is_negative())) {
                fails.push(format!("p={p} {rm:?} s=-2^64: {}", describe(&z)));
            }
        }
        // p = 0 stays NaN(InvalidArgument), even at the pole.
        let z = ExactNum::from_word(1, p).riemann_zeta(0, RoundingMode::ToEven, &mut cc);
        if !z.is_nan() || z.err() != Some(Error::InvalidArgument) {
            fails.push(format!("p=0 (operand p={p}): {}", describe(&z)));
        }
    }
    report(
        "special inputs and controls must not become the +Inf pole",
        fails,
    )
}
