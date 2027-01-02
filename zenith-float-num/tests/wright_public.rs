//! Public Wright omega on `ExactNum`/`ExactComplex`: known values,
//! the defining residual, conjugate symmetry, the cut jump and
//! continuity across `Im z = pi` for `Re z > -1`, directed
//! rounding, and the NaN/infinity contract. Values are pinned
//! against mpmath `lambertw` golds in `specials_oracle` (wright
//! rows); these hand rows cover what a golden row cannot state.

use zenith_float_num::{Consts, Error, ExactComplex, ExactNum, Radix, RoundingMode, INF_POS};

fn parse(text: &str, p: usize, cc: &mut Consts) -> ExactNum {
    ExactNum::parse(text, Radix::Dec, p, RoundingMode::ToEven, cc)
}

fn cplx(re: &str, im: &str, p: usize, cc: &mut Consts) -> ExactComplex {
    ExactComplex::new(parse(re, p, cc), parse(im, p, cc))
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
fn wright_known_values() -> Result<(), Box<dyn std::error::Error>> {
    let mut cc = Consts::new()?;
    let p = 128;
    let rm = RoundingMode::ToEven;
    // omega(1) = 1 exactly, real and complex.
    let one = parse("1", p, &mut cc).wright_omega(p, rm, &mut cc);
    assert!(one.compare(&ExactNum::from(1i64)) == Some(0));
    let cone = cplx("1", "0", p, &mut cc).wright_omega(p, rm, &mut cc);
    assert!(cone.re().compare(&ExactNum::from(1i64)) == Some(0));
    assert!(cone.im().is_zero());
    // omega(0) is the omega constant.
    let zero = parse("0", p, &mut cc).wright_omega(p, rm, &mut cc);
    let omega_const = parse("0.5671432904097838729999686622", p, &mut cc);
    assert!(near(&zero, &omega_const, 80));
    // Real omega is positive and strictly increasing.
    let mut prev = parse("-20", p, &mut cc).wright_omega(p, rm, &mut cc);
    assert!(prev.is_positive());
    for x in ["-5", "-1", "0", "2", "20", "100"] {
        let v = parse(x, p, &mut cc).wright_omega(p, rm, &mut cc);
        assert!(v.is_positive());
        assert!(v.compare(&prev).is_some_and(|c| c > 0));
        prev = v;
    }
    Ok(())
}

#[test]
fn wright_residual_and_conjugate() -> Result<(), Box<dyn std::error::Error>> {
    let mut cc = Consts::new()?;
    let p = 128;
    let rm = RoundingMode::ToEven;
    for (re, im) in [
        ("0", "1"),
        ("2", "-3"),
        ("-2", "3.15"),
        ("-5", "7"),
        ("10", "20"),
        ("-1", "3.14"),
    ] {
        let z = cplx(re, im, p, &mut cc);
        let w = z.wright_omega(p, rm, &mut cc);
        // w + Log w - z vanishes to working precision.
        let wp = p + 128;
        let back = ExactComplex::add_ref(&w, &w.ln(wp, rm, &mut cc), wp, rm).sub(&z, wp, rm);
        assert!(
            near(back.re(), &ExactNum::from(0i64), 90),
            "residual re {re} {im}"
        );
        assert!(
            near(back.im(), &ExactNum::from(0i64), 90),
            "residual im {re} {im}"
        );
        // Conjugate symmetry away from the cuts.
        let zc = cplx(re, im, p, &mut cc);
        let neg_im = zc.im().neg_ref();
        let zconj = ExactComplex::new(zc.re().add_full_prec(&ExactNum::from(0i64)), neg_im);
        let wc = zconj.wright_omega(p, rm, &mut cc);
        assert!(near(wc.re(), w.re(), 90), "conj re {re} {im}");
        assert!(near(wc.im(), &w.im().neg_ref(), 90), "conj im {re} {im}");
    }
    Ok(())
}

#[test]
fn wright_cut_jump_and_continuity() -> Result<(), Box<dyn std::error::Error>> {
    let mut cc = Consts::new()?;
    let p = 128;
    let rm = RoundingMode::ToEven;
    // Across the upper cut at Re z = -2 the value jumps by more
    // than 1 in the real part (about -0.159 below, -3.15 above).
    let below = cplx("-2", "3.14", p, &mut cc).wright_omega(p, rm, &mut cc);
    let above = cplx("-2", "3.15", p, &mut cc).wright_omega(p, rm, &mut cc);
    let jump = ExactNum::sub_ref(below.re(), above.re(), p, rm);
    assert!(jump.compare(&ExactNum::from(1i64)).is_some_and(|c| c > 0));
    assert!(below.re().is_negative() && above.re().is_negative());
    // At Re z = -0.5 there is no cut: the two sides nearly agree.
    let c_below = cplx("-0.5", "3.14", p, &mut cc).wright_omega(p, rm, &mut cc);
    let c_above = cplx("-0.5", "3.15", p, &mut cc).wright_omega(p, rm, &mut cc);
    let step = ExactNum::sub_ref(c_below.re(), c_above.re(), p, rm);
    let step_abs = if step.is_negative() { step.neg_ref() } else { step };
    assert!(step_abs
        .compare(&parse("0.05", p, &mut cc))
        .is_some_and(|c| c < 0));
    Ok(())
}

#[test]
fn wright_rounding_and_domain() -> Result<(), Box<dyn std::error::Error>> {
    let mut cc = Consts::new()?;
    let p = 128;
    // Directed rounding brackets the ToEven value.
    let x = parse("0.5", p, &mut cc);
    let down = x.wright_omega(p, RoundingMode::Down, &mut cc);
    let even = x.wright_omega(p, RoundingMode::ToEven, &mut cc);
    let up = x.wright_omega(p, RoundingMode::Up, &mut cc);
    assert!(down.compare(&even).is_some_and(|c| c <= 0));
    assert!(even.compare(&up).is_some_and(|c| c <= 0));
    // NaN keeps its tag; infinity is InvalidArgument, both parts.
    let nan = ExactNum::nan(Some(Error::PrecisionRetryExhausted));
    let z = ExactComplex::new(nan, parse("1", p, &mut cc));
    let w = z.wright_omega(p, RoundingMode::ToEven, &mut cc);
    assert!(w.re().err() == Some(Error::PrecisionRetryExhausted));
    assert!(w.im().err() == Some(Error::PrecisionRetryExhausted));
    let zinf = ExactComplex::new(INF_POS, parse("1", p, &mut cc));
    assert!(is_invalid(&zinf.wright_omega(
        p,
        RoundingMode::ToEven,
        &mut cc
    )));
    let rinf = INF_POS.wright_omega(p, RoundingMode::ToEven, &mut cc);
    assert!(rinf.err() == Some(Error::InvalidArgument));
    let rnan = ExactNum::nan(Some(Error::PrecisionRetryExhausted)).wright_omega(
        p,
        RoundingMode::ToEven,
        &mut cc,
    );
    assert!(rnan.err() == Some(Error::PrecisionRetryExhausted));
    Ok(())
}
