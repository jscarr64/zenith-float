//! Public spherical harmonics `Y_l^m` on `ExactComplex`: convention,
//! poles, the negative-order relation, the addition theorem, domain
//! and the degree cap. Values are pinned against mpmath `spherharm`
//! golds in `specials_oracle` (spherical rows); these hand rows cover
//! what a golden row cannot state.

use zenith_float_num::{Consts, Error, ExactComplex, ExactNum, Radix, RoundingMode, INF_POS};

fn parse(text: &str, p: usize, cc: &mut Consts) -> ExactNum {
    ExactNum::parse(text, Radix::Dec, p, RoundingMode::ToEven, cc)
}

/// `|a - b| < 2^-bits`, decided by the difference's exponent.
fn near(a: &ExactNum, b: &ExactNum, bits: i64) -> bool {
    let diff = ExactNum::sub_ref(a, b, 512, RoundingMode::None);
    diff.is_zero() || diff.exponent().is_some_and(|e| e < -bits)
}

fn is_invalid(z: &ExactComplex) -> bool {
    z.re().is_nan()
        && z.im().is_nan()
        && z.re().err() == Some(Error::InvalidArgument)
        && z.im().err() == Some(Error::InvalidArgument)
}

#[test]
fn spherical_known_values() -> Result<(), Box<dyn std::error::Error>> {
    let mut cc = Consts::new()?;
    let p = 128;
    let rm = RoundingMode::ToEven;
    let th = parse("0.7", p, &mut cc);
    let ph = parse("1.3", p, &mut cc);
    let wp = p + 128;
    let pi = cc.pi(wp, rm);
    // Y_0^0 = 1/sqrt(4pi), purely real, angle independent.
    let y00 = ExactComplex::spherical_harmonic_y(0, 0, &th, &ph, p, rm, &mut cc);
    let want00 = parse("1", wp, &mut cc).div(
        &parse("4", wp, &mut cc).mul(&pi, wp, rm).sqrt(wp, rm),
        wp,
        rm,
    );
    assert!(near(y00.re(), &want00, 100));
    assert!(y00.im().is_zero());
    // Y_1^0 = sqrt(3/(4pi)) cos theta.
    let y10 = ExactComplex::spherical_harmonic_y(1, 0, &th, &ph, p, rm, &mut cc);
    let want10 = parse("3", wp, &mut cc)
        .div(&parse("4", wp, &mut cc).mul(&pi, wp, rm), wp, rm)
        .sqrt(wp, rm)
        .mul(&th.cos(wp, rm, &mut cc), wp, rm);
    assert!(near(y10.re(), &want10, 100));
    assert!(y10.im().is_zero());
    // Y_1^1 = -sqrt(3/(8pi)) sin theta e^(i phi): Condon-Shortley sign.
    let y11 = ExactComplex::spherical_harmonic_y(1, 1, &th, &ph, p, rm, &mut cc);
    let amp = parse("3", wp, &mut cc)
        .div(&parse("8", wp, &mut cc).mul(&pi, wp, rm), wp, rm)
        .sqrt(wp, rm)
        .mul(&th.sin(wp, rm, &mut cc), wp, rm)
        .neg_ref();
    assert!(near(
        y11.re(),
        &ExactNum::mul_ref(&amp, &ph.cos(wp, rm, &mut cc), wp, rm),
        100
    ));
    assert!(near(
        y11.im(),
        &ExactNum::mul_ref(&amp, &ph.sin(wp, rm, &mut cc), wp, rm),
        100
    ));
    Ok(())
}

#[test]
fn spherical_poles_and_negative_order() -> Result<(), Box<dyn std::error::Error>> {
    let mut cc = Consts::new()?;
    let p = 128;
    let rm = RoundingMode::ToEven;
    let zero = parse("0", p, &mut cc);
    let ph = parse("2.0", p, &mut cc);
    // North pole: m != 0 vanishes exactly; m = 0 is sqrt((2l+1)/(4pi)).
    let pole_m = ExactComplex::spherical_harmonic_y(5, 3, &zero, &ph, p, rm, &mut cc);
    assert!(pole_m.re().is_zero() && pole_m.im().is_zero());
    let pole_0 = ExactComplex::spherical_harmonic_y(5, 0, &zero, &ph, p, rm, &mut cc);
    let wp = p + 128;
    let want = parse("11", wp, &mut cc)
        .div(&parse("4", wp, &mut cc).mul(&cc.pi(wp, rm), wp, rm), wp, rm)
        .sqrt(wp, rm);
    assert!(near(pole_0.re(), &want, 100));
    assert!(pole_0.im().is_zero());
    // Y_l^(-m) = (-1)^m conj(Y_l^m), even and odd m.
    let th = parse("0.7", p, &mut cc);
    let ph = parse("1.3", p, &mut cc);
    let pos2 = ExactComplex::spherical_harmonic_y(3, 2, &th, &ph, p, rm, &mut cc);
    let neg2 = ExactComplex::spherical_harmonic_y(3, -2, &th, &ph, p, rm, &mut cc);
    assert!(near(neg2.re(), pos2.re(), 110));
    assert!(near(neg2.im(), &pos2.im().neg_ref(), 110));
    let pos1 = ExactComplex::spherical_harmonic_y(3, 1, &th, &ph, p, rm, &mut cc);
    let neg1 = ExactComplex::spherical_harmonic_y(3, -1, &th, &ph, p, rm, &mut cc);
    assert!(near(neg1.re(), &pos1.re().neg_ref(), 110));
    assert!(near(neg1.im(), pos1.im(), 110));
    // m = 0 is real at any azimuth.
    let y40 = ExactComplex::spherical_harmonic_y(4, 0, &th, &ph, p, rm, &mut cc);
    assert!(y40.im().is_zero());
    Ok(())
}

#[test]
fn spherical_addition_theorem() -> Result<(), Box<dyn std::error::Error>> {
    let mut cc = Consts::new()?;
    let p = 128;
    let rm = RoundingMode::ToEven;
    let th = parse("0.9", p, &mut cc);
    let ph = parse("2.4", p, &mut cc);
    // sum_m |Y_l^m|^2 = (2l+1)/(4pi), independent of the angles.
    let wp = p + 128;
    let mut sum = parse("0", wp, &mut cc);
    for m in -4..=4 {
        let y = ExactComplex::spherical_harmonic_y(4, m, &th, &ph, p, rm, &mut cc);
        let sq = ExactNum::mul_ref(y.re(), y.re(), wp, rm).add(
            &ExactNum::mul_ref(y.im(), y.im(), wp, rm),
            wp,
            rm,
        );
        sum = sum.add(&sq, wp, rm);
    }
    let want =
        parse("9", wp, &mut cc).div(&parse("4", wp, &mut cc).mul(&cc.pi(wp, rm), wp, rm), wp, rm);
    assert!(near(&sum, &want, 90));
    Ok(())
}

#[test]
fn spherical_domain_and_cap() -> Result<(), Box<dyn std::error::Error>> {
    let mut cc = Consts::new()?;
    let p = 64;
    let rm = RoundingMode::ToEven;
    let th = parse("0.7", p, &mut cc);
    let ph = parse("1.3", p, &mut cc);
    // |m| > l is invalid in both parts.
    assert!(is_invalid(&ExactComplex::spherical_harmonic_y(
        2, 3, &th, &ph, p, rm, &mut cc
    )));
    assert!(is_invalid(&ExactComplex::spherical_harmonic_y(
        2, -3, &th, &ph, p, rm, &mut cc
    )));
    assert!(is_invalid(&ExactComplex::spherical_harmonic_y(
        0, 1, &th, &ph, p, rm, &mut cc
    )));
    // Non-finite angles are invalid; a NaN angle keeps its tag.
    assert!(is_invalid(&ExactComplex::spherical_harmonic_y(
        2, 1, &INF_POS, &ph, p, rm, &mut cc
    )));
    assert!(is_invalid(&ExactComplex::spherical_harmonic_y(
        2, 1, &th, &INF_POS, p, rm, &mut cc
    )));
    let nan_angle = ExactNum::nan(Some(Error::DivisionByZero));
    let z = ExactComplex::spherical_harmonic_y(2, 1, &nan_angle, &ph, p, rm, &mut cc);
    assert_eq!(z.re().err(), Some(Error::DivisionByZero));
    // The degree cap answers at 256 and refuses above it as a resource.
    let at_cap = ExactComplex::spherical_harmonic_y(256, 0, &th, &ph, p, rm, &mut cc);
    assert!(!at_cap.re().is_nan());
    let over = ExactComplex::spherical_harmonic_y(257, 0, &th, &ph, p, rm, &mut cc);
    assert!(over.re().is_nan() && over.re().err() == Some(Error::MemoryAllocation));
    assert!(over.im().is_nan() && over.im().err() == Some(Error::MemoryAllocation));
    // Directed rounding brackets each part.
    let down = ExactComplex::spherical_harmonic_y(3, 2, &th, &ph, 53, RoundingMode::Down, &mut cc);
    let up = ExactComplex::spherical_harmonic_y(3, 2, &th, &ph, 53, RoundingMode::Up, &mut cc);
    assert!(down.re().compare(up.re()).is_some_and(|c| c <= 0));
    assert!(down.im().compare(up.im()).is_some_and(|c| c <= 0));
    Ok(())
}
