//! Mutation kill rows for the spherical-harmonic kernels.
//!
//! Manifest (bound-layer column style: fn_path, mutant_id, mutation, suite).
//! `scripts/check_spherical_mutants.py` applies each mutation, runs this
//! suite plus `spherical_public`, the fast `specials_oracle` spherical
//! rows, and the bound `spherical` test, and requires every mutant
//! KILLED. D358+ continues the shared D numbering (Wigner D328-D357).
//!
//! zenith-float-num/src/spherical.rs:finish_part       D358 word width floor      spherical_mutant_kills
//! zenith-float-num/src/spherical.rs:assoc_legendre_sin D359 |sin| sign flipped   spherical_mutant_kills
//! zenith-float-num/src/spherical.rs:assoc_legendre_sin D360 Condon-Shortley lost spherical_mutant_kills
//! zenith-float-num/src/spherical.rs:assoc_legendre_sin D361 odd factor start     spherical_mutant_kills
//! zenith-float-num/src/spherical.rs:assoc_legendre_sin D362 odd factor step      spherical_mutant_kills
//! zenith-float-num/src/spherical.rs:assoc_legendre_sin D363 l=am exit shifted    spherical_mutant_kills
//! zenith-float-num/src/spherical.rs:assoc_legendre_sin D364 2am+1 coefficient    spherical_mutant_kills
//! zenith-float-num/src/spherical.rs:assoc_legendre_sin D365 l=am+1 exit shifted  spherical_mutant_kills
//! zenith-float-num/src/spherical.rs:assoc_legendre_sin D366 2k+1 coefficient     spherical_mutant_kills
//! zenith-float-num/src/spherical.rs:assoc_legendre_sin D367 k+am coefficient     spherical_mutant_kills
//! zenith-float-num/src/spherical.rs:assoc_legendre_sin D368 recurrence denom     spherical_mutant_kills
//! zenith-float-num/src/spherical.rs:assoc_legendre_sin D369 recurrence sign      spherical_mutant_kills
//! zenith-float-num/src/spherical.rs:amplitude         D370 4pi factor           spherical_mutant_kills
//! zenith-float-num/src/spherical.rs:amplitude         D371 2l+1 factor          spherical_mutant_kills
//! zenith-float-num/src/spherical.rs:amplitude         D372 ratio product start  spherical_mutant_kills
//! zenith-float-num/src/spherical.rs:amplitude         D373 ratio product end    spherical_mutant_kills
//! zenith-float-num/src/spherical.rs:amplitude         D374 normalization sqrt   spherical_mutant_kills
//! zenith-float-num/src/spherical.rs:amplitude         D375 negative-order phase spherical_mutant_kills
//! zenith-float-num/src/spherical.rs:spherical_harmonic_y D376 |m|=l rejected    spherical_mutant_kills
//! zenith-float-num/src/spherical.rs:spherical_harmonic_y D377 cap boundary      spherical_mutant_kills
//! zenith-float-num/src/spherical.rs:spherical_harmonic_y D378 cap error tag     spherical_mutant_kills
//! zenith-float-num/src/spherical.rs:spherical_harmonic_y D379 inf angle check   spherical_mutant_kills
//! zenith-float-num/src/spherical.rs:spherical_harmonic_y D380 phase sign        spherical_mutant_kills
//! zenith-float-num/src/spherical.rs:spherical_harmonic_y D381 cos/sin phase     spherical_mutant_kills
//! zenith-float-bound/src/spherical.rs:L_MAX           D382 degree cap shrunk    spherical (bound)
//! zenith-float-bound/src/spherical.rs:check_prec      D383 prec check inverted  spherical (bound)
//! zenith-float-bound/src/spherical.rs:spherical_harmonic_y D384 |m|=l domain    spherical (bound)
//! zenith-float-bound/src/spherical.rs:spherical_harmonic_y D385 cap boundary    spherical (bound)
//! zenith-float-bound/src/spherical.rs:spherical_harmonic_y D386 phase sign        spherical (bound)
//! zenith-float-bound/src/spherical.rs:assoc_legendre_ball D387 Condon-Shortley  spherical (bound)
//! zenith-float-bound/src/spherical.rs:spherical_harmonic_y D388 m=0 branch      spherical (bound)
//! zenith-float-bound/src/spherical.rs:spherical_harmonic_y D389 finish prec     spherical (bound)

use zenith_float_num::{Consts, Error, ExactComplex, ExactNum, Radix, RoundingMode, INF_POS};

fn parse(text: &str, p: usize, cc: &mut Consts) -> ExactNum {
    ExactNum::parse(text, Radix::Dec, p, RoundingMode::ToEven, cc)
}

fn near(a: &ExactNum, b: &ExactNum, bits: i64) -> bool {
    let diff = ExactNum::sub_ref(a, b, 1024, RoundingMode::None);
    diff.is_zero() || diff.exponent().is_some_and(|e| e < -bits)
}

#[test]
fn spherical_mutant_kill_rows() -> Result<(), Box<dyn std::error::Error>> {
    let mut cc = Consts::new()?;
    let rm = RoundingMode::ToEven;
    let th = parse("0.7", 256, &mut cc);
    let ph = parse("1.3", 256, &mut cc);
    // Tight known value at 256 bits: Y_1^1 closed form.
    let wp = 512;
    let amp = parse("3", wp, &mut cc)
        .div(&parse("8", wp, &mut cc).mul(&cc.pi(wp, rm), wp, rm), wp, rm)
        .sqrt(wp, rm)
        .mul(&th.sin(wp, rm, &mut cc), wp, rm)
        .neg_ref();
    let y11 = ExactComplex::spherical_harmonic_y(1, 1, &th, &ph, 256, rm, &mut cc);
    assert!(near(
        y11.re(),
        &ExactNum::mul_ref(&amp, &ph.cos(wp, rm, &mut cc), wp, rm),
        230
    ));
    assert!(near(
        y11.im(),
        &ExactNum::mul_ref(&amp, &ph.sin(wp, rm, &mut cc), wp, rm),
        230
    ));
    // Word-width finish: p = 53 parts carry one 64-bit limb.
    let y53 = ExactComplex::spherical_harmonic_y(3, 2, &th, &ph, 53, rm, &mut cc);
    assert_eq!(y53.re().mantissa_digits().map(<[u64]>::len), Some(1));
    assert_eq!(y53.im().mantissa_digits().map(<[u64]>::len), Some(1));
    // Boundary |m| = l answers; the cap answers at 256, refuses at 257
    // with the resource tag; an infinite angle is invalid.
    assert!(
        !ExactComplex::spherical_harmonic_y(4, 4, &th, &ph, 64, rm, &mut cc)
            .re()
            .is_nan()
    );
    assert!(
        !ExactComplex::spherical_harmonic_y(4, -4, &th, &ph, 64, rm, &mut cc)
            .re()
            .is_nan()
    );
    assert!(
        !ExactComplex::spherical_harmonic_y(256, 256, &th, &ph, 64, rm, &mut cc)
            .re()
            .is_nan()
    );
    let over = ExactComplex::spherical_harmonic_y(257, 0, &th, &ph, 64, rm, &mut cc);
    assert_eq!(over.re().err(), Some(Error::MemoryAllocation));
    let inf = ExactComplex::spherical_harmonic_y(2, 1, &INF_POS, &ph, 64, rm, &mut cc);
    assert_eq!(inf.re().err(), Some(Error::InvalidArgument));
    // Theta past pi: the |sin theta| reading keeps Y_1^1 negative at
    // phi = 0 (the P_l^m(cos theta) extension, as mpmath).
    let th35 = parse("3.5", 128, &mut cc);
    let zero = parse("0", 128, &mut cc);
    let y = ExactComplex::spherical_harmonic_y(1, 1, &th35, &zero, 128, rm, &mut cc);
    assert!(y.re().is_negative());
    assert!(y.im().is_zero());
    // Near the south pole the value is tiny but nonzero and relative:
    // theta is pi to 35 decimal digits, so |Y_5^-3| is about 2^-338.
    let th_pi = parse("3.14159265358979323846264338327950288", 113, &mut cc);
    let ph2 = parse("2.0", 113, &mut cc);
    let pole = ExactComplex::spherical_harmonic_y(5, -3, &th_pi, &ph2, 113, rm, &mut cc);
    assert!(!pole.re().is_zero());
    assert!(pole
        .re()
        .exponent()
        .is_some_and(|e| (-345..=-330).contains(&e)));
    // A recurrence-heavy value against the addition theorem scale:
    // |Y_10^7| is below sqrt(21/(4pi)) and nonzero.
    let y107 = ExactComplex::spherical_harmonic_y(10, 7, &th, &ph, 128, rm, &mut cc);
    assert!(!y107.re().is_zero() && !y107.im().is_zero());
    assert!(y107.re().exponent().is_some_and(|e| e <= 1));
    Ok(())
}
