//! Mutation kill rows for the Clebsch-Gordan / Wigner 3j/6j kernels.
//!
//! Manifest (bound-layer column style: fn_path, mutant_id, mutation, suite).
//! `scripts/check_wigner_mutants.py` applies each mutation, runs this suite
//! plus `wigner_public`, the fast `specials_oracle` wigner rows, and the
//! bound `wigner` test, and requires every mutant KILLED. D328+ continues
//! the shared D numbering (Carlson D301-D327).
//!
//! zenith-float-num/src/wigner.rs:valid_pair        D328 parity check inverted       wigner_mutant_kills
//! zenith-float-num/src/wigner.rs:valid_pair        D329 |m| = j rejected            wigner_mutant_kills
//! zenith-float-num/src/wigner.rs:is_triad          D330 triangle boundary strict    wigner_mutant_kills
//! zenith-float-num/src/wigner.rs:is_triad          D331 triad parity inverted       wigner_mutant_kills
//! zenith-float-num/src/wigner.rs:three_j_kernel    D332 m-sum check inverted        wigner_mutant_kills
//! zenith-float-num/src/wigner.rs:three_j_kernel    D333 phase sign flipped          wigner_mutant_kills
//! zenith-float-num/src/wigner.rs:three_j_kernel    D334 sum m2 sign flipped         wigner_mutant_kills
//! zenith-float-num/src/wigner.rs:delta_terms       D335 delta denominator +1 dropped wigner_mutant_kills
//! zenith-float-num/src/wigner.rs:delta_terms       D336 delta denominator inverted  wigner_mutant_kills
//! zenith-float-num/src/wigner.rs:racah_value       D337 sum alternation flipped     wigner_mutant_kills
//! zenith-float-num/src/wigner.rs:racah_value       D338 common denom max -> min     wigner_mutant_kills
//! zenith-float-num/src/wigner.rs:racah_value       D339 term exponent sign          wigner_mutant_kills
//! zenith-float-num/src/wigner.rs:racah_value       D340 squared denom exponent      wigner_mutant_kills
//! zenith-float-num/src/wigner.rs:racah_value       D341 radicand num/den swapped    wigner_mutant_kills
//! zenith-float-num/src/wigner.rs:clebsch_gordan    D342 2j+1 factor dropped         wigner_mutant_kills
//! zenith-float-num/src/wigner.rs:clebsch_gordan    D343 CG phase sign flipped       wigner_mutant_kills
//! zenith-float-num/src/wigner.rs:six_j_kernel      D344 first triad check inverted        wigner_mutant_kills
//! zenith-float-num/src/wigner.rs:six_j_kernel      D345 (t+1)! -> t!                wigner_mutant_kills
//! zenith-float-num/src/wigner.rs:six_j_kernel      D346 sum bound shifted           wigner_mutant_kills
//! zenith-float-num/src/wigner.rs:round_sqrt        D347 directed floor branch dropped   wigner_mutant_kills
//! zenith-float-num/src/wigner.rs:round_sqrt        D348 nearest midpoint inverted   wigner_mutant_kills
//! zenith-float-num/src/wigner.rs:cmp_midpoint      D349 midpoint factor 4 -> 2      wigner_mutant_kills
//! zenith-float-num/src/wigner.rs:finish            D350 negative directed swap lost wigner_mutant_kills
//! zenith-float-num/src/wigner.rs:MAX_FACTORIAL_ARG D351 substrate bound shrunk      wigner_mutant_kills
//! zenith-float-num/src/wigner.rs:three_j_kernel    D352 selection zero -> invalid   wigner_mutant_kills
//! zenith-float-bound/src/wigner.rs:enclose         D353 radius max -> min           wigner (bound)
//! zenith-float-bound/src/wigner.rs:enclose         D354 domain/resource swapped     wigner (bound)
//! zenith-float-bound/src/wigner.rs:check_prec      D355 prec check inverted         wigner (bound)
//! zenith-float-bound/src/wigner.rs:wigner_3j       D356 prec check dropped        wigner (bound)
//! zenith-float-bound/src/wigner.rs:MID_RM          D357 radius below end dropped    wigner (bound)

use zenith_float_num::{Consts, Error, ExactNum, Radix, RoundingMode};

fn parse(text: &str, p: usize, cc: &mut Consts) -> ExactNum {
    ExactNum::parse(text, Radix::Dec, p, RoundingMode::ToEven, cc)
}

fn same_bits(a: &ExactNum, b: &ExactNum) -> bool {
    a.sign() == b.sign()
        && a.exponent() == b.exponent()
        && a.mantissa_digits() == b.mantissa_digits()
}

#[test]
fn wigner_mutant_kill_rows() -> Result<(), Box<dyn std::error::Error>> {
    let mut cc = Consts::new()?;
    let p = 128;
    let rm = RoundingMode::ToEven;
    // Boundary |m| = j and triangle equality are valid and nonzero.
    assert!(!ExactNum::wigner_3j([2, 2, 4], [2, 0, -2], p, rm).is_zero());
    assert!(!ExactNum::wigner_3j([2, 2, 4], [2, 0, -2], p, rm).is_nan());
    // Parity: valid half-integer pair answers, mismatched pair is NaN.
    assert!(!ExactNum::wigner_3j([1, 1, 2], [1, -1, 0], p, rm).is_nan());
    assert!(ExactNum::wigner_3j([1, 1, 2], [0, 0, 0], p, rm).is_nan());
    // Triad parity: 6j all-half-integer triads are selection zeros.
    assert!(ExactNum::wigner_6j([1, 1, 1, 1, 1, 1], p, rm).is_zero());
    assert!(!ExactNum::wigner_6j([1, 1, 2, 1, 1, 2], p, rm).is_zero());
    // A failing triad is a selection zero.
    assert!(ExactNum::wigner_6j([1, 1, 0, 0, 2, 1], p, rm).is_zero());
    // Phase signs: 3j (1 1 0; 0 0 0) < 0, CG <1 1 1 0 | 2 1> > 0.
    assert!(ExactNum::wigner_3j([2, 2, 0], [0, 0, 0], p, rm).is_negative());
    assert!(!ExactNum::clebsch_gordan([2, 2, 4], [2, 0, 2], p, rm).is_negative());
    // Values with several Racah terms and a nontrivial prefactor.
    let v = ExactNum::wigner_6j([6, 4, 4, 4, 6, 4], p, rm);
    let mut want = parse("6", p + 64, &mut cc)
        .sqrt(p + 64, rm)
        .div(&parse("70", p + 64, &mut cc), p + 64, rm)
        .neg_ref();
    let _ = want.set_precision(p, rm);
    assert!(same_bits(&v, &want));
    // Directed and nearest rounding at a non-word precision.
    let down = ExactNum::wigner_6j([2, 2, 2, 2, 2, 2], 53, RoundingMode::Down);
    let up = ExactNum::wigner_6j([2, 2, 2, 2, 2, 2], 53, RoundingMode::Up);
    let near = ExactNum::wigner_6j([2, 2, 2, 2, 2, 2], 53, rm);
    assert_eq!(down.compare(&up), Some(-1));
    assert!(same_bits(&near, &down) || same_bits(&near, &up));
    assert!(!near.is_zero());
    // Word-aligned directed modes reach the kernel rounding directly.
    let down64 = ExactNum::wigner_6j([2, 2, 2, 2, 2, 2], 64, RoundingMode::Down);
    let up64 = ExactNum::wigner_6j([2, 2, 2, 2, 2, 2], 64, RoundingMode::Up);
    assert_eq!(down64.compare(&up64), Some(-1));
    let neg_down64 = ExactNum::wigner_3j([2, 2, 0], [0, 0, 0], 64, RoundingMode::Down);
    let neg_up64 = ExactNum::wigner_3j([2, 2, 0], [0, 0, 0], 64, RoundingMode::Up);
    assert_eq!(neg_down64.compare(&neg_up64), Some(-1));
    // Negative directed modes swap.
    let neg_down = ExactNum::wigner_3j([2, 2, 0], [0, 0, 0], 53, RoundingMode::Down);
    let neg_up = ExactNum::wigner_3j([2, 2, 0], [0, 0, 0], 53, RoundingMode::Up);
    assert_eq!(neg_down.compare(&neg_up), Some(-1));
    // Selection zero is zero, invalid is typed NaN, bound is resource.
    assert!(ExactNum::wigner_3j([2, 2, 6], [0, 0, 0], p, rm).is_zero());
    let bad = ExactNum::wigner_3j([-2, 2, 0], [0, 0, 0], p, rm);
    assert!(bad.is_nan() && bad.err() == Some(Error::InvalidArgument));
    let big = ExactNum::wigner_3j([20000, 20000, 0], [0, 0, 0], p, rm);
    assert!(big.is_nan() && big.err() == Some(Error::MemoryAllocation));
    // A moderately large symbol still answers (substrate bound is 4096).
    assert!(!ExactNum::wigner_3j([400, 400, 0], [0, 0, 0], p, rm).is_nan());
    Ok(())
}
