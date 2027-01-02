//! Mutation kill rows for the spline / general interpolation kernels.
//!
//! Manifest (bound-layer column style: fn_path, mutant_id, mutation, suite).
//! `scripts/check_interp_mutants.py` applies each mutation, runs this
//! suite plus `interp_public` and the bound `interp` test, and
//! requires every mutant KILLED. D456+ continues the shared D numbering
//! (q-analogues D426-D455).
//!
//! zenith-float-num/src/interp.rs:spline_second D456 clamped alpha sign   interp_mutant_kills
//! zenith-float-num/src/interp.rs:spline_second D457 clamped gamma factor interp_mutant_kills
//! zenith-float-num/src/interp.rs:spline_second D458 not-a-knot ratio     interp_mutant_kills
//! zenith-float-num/src/interp.rs:spline_second D459 not-a-knot beta      interp_mutant_kills
//! zenith-float-num/src/interp.rs:spline_second D460 Thomas diagonal      interp_mutant_kills
//! zenith-float-num/src/interp.rs:spline_second D461 Thomas rhs factor    interp_mutant_kills
//! zenith-float-num/src/interp.rs:spline_second D462 Thomas denom sign    interp_mutant_kills
//! zenith-float-num/src/interp.rs:spline_second D463 Thomas cp inverted   interp_mutant_kills
//! zenith-float-num/src/interp.rs:spline_second D464 back-sub sign        interp_mutant_kills
//! zenith-float-num/src/interp.rs:spline_second D465 boundary fold sign   interp_mutant_kills
//! zenith-float-num/src/interp.rs:spline_form   D466 slope coefficient    interp_mutant_kills
//! zenith-float-num/src/interp.rs:spline_form   D467 slope divisor        interp_mutant_kills
//! zenith-float-num/src/interp.rs:spline_form   D468 derivative divisor   interp_mutant_kills
//! zenith-float-num/src/interp.rs:spline_form   D469 cubic divisor        interp_mutant_kills
//! zenith-float-num/src/interp.rs:spline_form   D470 quad half            interp_mutant_kills
//! zenith-float-num/src/interp.rs:lagrange_eval D471 weight reciprocal    interp_mutant_kills
//! zenith-float-num/src/interp.rs:lagrange_eval D472 numerator sign       interp_mutant_kills
//! zenith-float-num/src/interp.rs:linear_interp D473 frac sign            interp_mutant_kills
//! zenith-float-num/src/interp.rs:nearest_interp D474 tie goes upper      interp_mutant_kills
//! zenith-float-num/src/interp.rs:MAX_INTERP_N  D475 cap shrunk           interp_mutant_kills
//! zenith-float-num/src/interp.rs:validate      D476 knot order inverted  interp_mutant_kills
//! zenith-float-num/src/interp.rs:spline_form   D477 knot shortcut swapped interp_mutant_kills
//! zenith-float-num/src/interp.rs:finish        D478 rounding mode lost   interp_mutant_kills
//! zenith-float-bound/src/interp.rs:check_prec  D479 prec check inverted  interp (bound)
//! zenith-float-bound/src/interp.rs:spline_second D480 clamped alpha sign interp (bound)
//! zenith-float-bound/src/interp.rs:spline_second D481 clamped gamma factor interp (bound)
//! zenith-float-bound/src/interp.rs:spline_second D482 Thomas denom sign  interp (bound)
//! zenith-float-bound/src/interp.rs:hull_balls  D483 hull low end         interp (bound)
//! zenith-float-bound/src/interp.rs:segment_pieces D484 pieces dropped    interp (bound)
//! zenith-float-bound/src/interp.rs:lagrange_eval D485 divided-diff denom interp (bound)
//! zenith-float-bound/src/interp.rs:lagrange_eval D486 Horner sign        interp (bound)
//! zenith-float-bound/src/interp.rs:nearest_interp D487 cell reach or     interp (bound)
//! zenith-float-bound/src/interp.rs:linear_interp D488 frac sign          interp (bound)
//! zenith-float-bound/src/interp.rs:spline_form D489 slope divisor        interp (bound)
//! zenith-float-bound/src/interp.rs:MAX_INTERP_N D490 cap shrunk          interp (bound)
//! zenith-float-bound/src/interp.rs:spline_form D491 all-reals answer     interp (bound)
//! zenith-float-bound/src/interp.rs:nearest_interp D492 exact tie upper   interp (bound)

use zenith_float_num::{
    cubic_spline_derivative, cubic_spline_eval, lagrange_eval, linear_interp, nearest_interp,
    Consts, Error, ExactNum, Radix, RoundingMode, SplineBoundary,
};

fn parse(text: &str, p: usize, cc: &mut Consts) -> ExactNum {
    ExactNum::parse(text, Radix::Dec, p, RoundingMode::ToEven, cc)
}

fn nums(texts: &[&str], p: usize, cc: &mut Consts) -> Vec<ExactNum> {
    texts.iter().map(|t| parse(t, p, cc)).collect()
}

fn near(a: &ExactNum, b: &ExactNum, bits: i64) -> bool {
    let diff = ExactNum::sub_ref(a, b, 1024, RoundingMode::None);
    diff.is_zero() || diff.exponent().is_some_and(|e| e < -bits)
}

fn eq(a: &ExactNum, text: &str, p: usize, cc: &mut Consts) -> bool {
    near(a, &parse(text, p, cc), 180)
}

#[test]
fn interp_mutant_kill_rows() -> Result<(), Box<dyn std::error::Error>> {
    let mut cc = Consts::new()?;
    let rm = RoundingMode::ToEven;
    let p = 256;
    // Natural spline through (0,0),(1,1),(2,0): S(1/2)=11/16,
    // S'(1/2)=9/8, S'(1)=0 at the knot.
    let xs = nums(&["0", "1", "2"], p, &mut cc);
    let ys = nums(&["0", "1", "0"], p, &mut cc);
    let half = parse("0.5", p, &mut cc);
    let v = cubic_spline_eval(&xs, &ys, SplineBoundary::Natural, &half, p, rm);
    assert!(eq(&v, "0.6875", p, &mut cc), "natural value {v:?}");
    let v = cubic_spline_derivative(&xs, &ys, SplineBoundary::Natural, &half, p, rm);
    assert!(eq(&v, "1.125", p, &mut cc), "natural derivative {v:?}");
    let one = parse("1", p, &mut cc);
    let v = cubic_spline_derivative(&xs, &ys, SplineBoundary::Natural, &one, p, rm);
    assert!(eq(&v, "0", p, &mut cc), "derivative at knot {v:?}");
    // Cubic reproduction x^3-2x+1 under clamped and not-a-knot,
    // including extrapolation and the clamped end slopes.
    let xs = nums(&["0", "1", "2", "3"], p, &mut cc);
    let ys = nums(&["1", "0", "5", "22"], p, &mut cc);
    let x = parse("1.5", p, &mut cc);
    let left = parse("-2", p, &mut cc);
    let right = parse("25", p, &mut cc);
    for boundary in [
        SplineBoundary::Clamped {
            left: &left,
            right: &right,
        },
        SplineBoundary::NotAKnot,
    ] {
        let v = cubic_spline_eval(&xs, &ys, boundary, &x, p, rm);
        assert!(eq(&v, "1.375", p, &mut cc), "cubic reproduction {v:?}");
        let v = cubic_spline_derivative(&xs, &ys, boundary, &x, p, rm);
        assert!(eq(&v, "4.75", p, &mut cc), "cubic derivative {v:?}");
        let v = cubic_spline_eval(&xs, &ys, boundary, &parse("4", p, &mut cc), p, rm);
        assert!(eq(&v, "57", p, &mut cc), "cubic extrapolation {v:?}");
    }
    let boundary = SplineBoundary::Clamped {
        left: &left,
        right: &right,
    };
    let v = cubic_spline_derivative(&xs, &ys, boundary, &xs[0], p, rm);
    assert!(eq(&v, "-2", p, &mut cc), "clamped left slope {v:?}");
    // Non-uniform knots exercise the Thomas rows and boundary folds
    // away from the symmetric cases (exact-rational gold data A).
    let xs = nums(&["0", "1", "2", "4"], p, &mut cc);
    let ys = nums(&["0", "1", "0", "2"], p, &mut cc);
    for boundary in [SplineBoundary::Natural, SplineBoundary::NotAKnot] {
        let v = cubic_spline_eval(&xs, &ys, boundary, &half, p, rm);
        assert!(!v.is_nan(), "non-uniform spline {v:?}");
        let at_knot = cubic_spline_eval(&xs, &ys, boundary, &one, p, rm);
        assert!(eq(&at_knot, "1", p, &mut cc), "knot value {at_knot:?}");
    }
    // Not-a-knot on non-uniform left spacing still reproduces the
    // cubic (h = 1, 2, 1, so the left ratio is 1/2, not 1).
    let xs = nums(&["0", "1", "3", "4"], p, &mut cc);
    let ys = nums(&["1", "0", "22", "57"], p, &mut cc);
    let two = parse("2", p, &mut cc);
    let v = cubic_spline_eval(&xs, &ys, SplineBoundary::NotAKnot, &two, p, rm);
    assert!(eq(&v, "5", p, &mut cc), "not-a-knot non-uniform {v:?}");
    // Lagrange, linear, nearest tight values and the tie default.
    let xs = nums(&["0", "1", "2"], p, &mut cc);
    let ys = nums(&["0", "1", "0"], p, &mut cc);
    let v = lagrange_eval(&xs, &ys, &half, p, rm);
    assert!(eq(&v, "0.75", p, &mut cc), "lagrange {v:?}");
    let v = lagrange_eval(&xs, &ys, &parse("3", p, &mut cc), p, rm);
    assert!(eq(&v, "-3", p, &mut cc), "lagrange extrapolation {v:?}");
    let v = linear_interp(&xs, &ys, &half, p, rm);
    assert!(eq(&v, "0.5", p, &mut cc), "linear {v:?}");
    let v = nearest_interp(&xs, &ys, &half, p, rm);
    assert!(eq(&v, "0", p, &mut cc), "nearest tie lower {v:?}");
    // Cap boundary answers; past it refuses.
    let big_xs: Vec<ExactNum> = (0..4096).map(|i| ExactNum::from_u32(i, p)).collect();
    let big_ys: Vec<ExactNum> = (0..4096).map(|i| ExactNum::from_u32(i % 7, p)).collect();
    let v = linear_interp(&big_xs, &big_ys, &half, p, rm);
    assert!(!v.is_nan(), "cap boundary answers {v:?}");
    // NaN tag and knot-order contract.
    let tagged = ExactNum::nan(Some(Error::DivisionByZero));
    let v = linear_interp(&xs, &ys, &tagged, p, rm);
    assert!(v.err() == Some(Error::DivisionByZero), "nan tag {v:?}");
    let backwards = nums(&["2", "1", "0"], p, &mut cc);
    let v = linear_interp(&backwards, &ys, &half, p, rm);
    assert!(v.err() == Some(Error::InvalidArgument), "knot order {v:?}");
    // Directed rounding is honored, not flattened to nearest:
    // 1/3 at 53 bits brackets strictly.
    let xs = nums(&["0", "3"], p, &mut cc);
    let ys = nums(&["0", "1"], p, &mut cc);
    let lo = linear_interp(&xs, &ys, &one, 53, RoundingMode::Down);
    let hi = linear_interp(&xs, &ys, &one, 53, RoundingMode::Up);
    let mid = linear_interp(&xs, &ys, &one, 53, rm);
    assert!(lo.compare(&hi).is_some_and(|c| c < 0), "directed bracket");
    assert!(lo.compare(&mid).is_some_and(|c| c <= 0));
    assert!(mid.compare(&hi).is_some_and(|c| c <= 0));
    Ok(())
}
