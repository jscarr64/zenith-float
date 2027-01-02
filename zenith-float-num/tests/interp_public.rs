//! Public spline / general interpolation on `ExactNum`: known
//! values, cubic reproduction under clamped and not-a-knot
//! boundaries, knot exactness, extrapolation and tie defaults, and
//! the NaN/infinity/cap contract. Values are pinned against
//! exact-rational golds in `specials_oracle` (interp rows); these
//! hand rows cover what a golden row cannot state.

use zenith_float_num::{
    cubic_spline_derivative, cubic_spline_eval, lagrange_eval, linear_interp, nearest_interp,
    Consts, Error, ExactNum, Radix, RoundingMode, SplineBoundary, INF_POS, NAN,
};

fn parse(text: &str, p: usize, cc: &mut Consts) -> ExactNum {
    ExactNum::parse(text, Radix::Dec, p, RoundingMode::ToEven, cc)
}

fn nums(texts: &[&str], p: usize, cc: &mut Consts) -> Vec<ExactNum> {
    texts.iter().map(|t| parse(t, p, cc)).collect()
}

fn near(a: &ExactNum, b: &ExactNum, bits: i64) -> bool {
    let diff = ExactNum::sub_ref(a, b, 512, RoundingMode::None);
    diff.is_zero() || diff.exponent().is_some_and(|e| e < -bits)
}

fn eq(a: &ExactNum, text: &str, p: usize, cc: &mut Consts) -> bool {
    near(a, &parse(text, p, cc), 100)
}

#[test]
fn interp_known_values() -> Result<(), Box<dyn std::error::Error>> {
    let mut cc = Consts::new()?;
    let p = 128;
    let rm = RoundingMode::ToEven;
    let xs = nums(&["0", "1", "2"], p, &mut cc);
    let ys = nums(&["0", "1", "0"], p, &mut cc);
    // Natural spline through (0,0),(1,1),(2,0): M = (0,-3,0), so
    // S(1/2) = 11/16 and S'(1/2) = 9/8.
    let half = parse("0.5", p, &mut cc);
    let v = cubic_spline_eval(&xs, &ys, SplineBoundary::Natural, &half, p, rm);
    assert!(eq(&v, "0.6875", p, &mut cc), "natural value {v:?}");
    let v = cubic_spline_derivative(&xs, &ys, SplineBoundary::Natural, &half, p, rm);
    assert!(eq(&v, "1.125", p, &mut cc), "natural derivative {v:?}");
    // Lagrange through the same points is 2x - x^2.
    let v = lagrange_eval(&xs, &ys, &half, p, rm);
    assert!(eq(&v, "0.75", p, &mut cc), "lagrange {v:?}");
    let v = lagrange_eval(&xs, &ys, &parse("3", p, &mut cc), p, rm);
    assert!(eq(&v, "-3", p, &mut cc), "lagrange extrapolation {v:?}");
    // Linear and nearest on the same data.
    let v = linear_interp(&xs, &ys, &half, p, rm);
    assert!(eq(&v, "0.5", p, &mut cc), "linear {v:?}");
    let v = nearest_interp(&xs, &ys, &half, p, rm);
    assert!(eq(&v, "0", p, &mut cc), "nearest tie goes lower {v:?}");
    let v = nearest_interp(&xs, &ys, &parse("0.75", p, &mut cc), p, rm);
    assert!(eq(&v, "1", p, &mut cc), "nearest {v:?}");
    Ok(())
}

#[test]
fn interp_cubic_reproduction_and_knots() -> Result<(), Box<dyn std::error::Error>> {
    let mut cc = Consts::new()?;
    let p = 192;
    let rm = RoundingMode::ToEven;
    // f(x) = x^3 - 2x + 1 on 0..3, f' = 3x^2 - 2.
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
        // Extrapolation of a reproduced cubic is the cubic itself.
        let v = cubic_spline_eval(&xs, &ys, boundary, &parse("4", p, &mut cc), p, rm);
        assert!(eq(&v, "57", p, &mut cc), "cubic extrapolation {v:?}");
    }
    // Clamped end derivatives answer the clamped slopes.
    let boundary = SplineBoundary::Clamped {
        left: &left,
        right: &right,
    };
    let v = cubic_spline_derivative(&xs, &ys, boundary, &xs[0], p, rm);
    assert!(eq(&v, "-2", p, &mut cc), "clamped left slope {v:?}");
    let v = cubic_spline_derivative(&xs, &ys, boundary, &xs[3], p, rm);
    assert!(eq(&v, "25", p, &mut cc), "clamped right slope {v:?}");
    // Every method answers the knot value exactly at a knot.
    let xs = nums(&["0", "1", "2", "4"], p, &mut cc);
    let ys = nums(&["0", "1", "0", "2"], p, &mut cc);
    for (k, want) in [(0usize, "0"), (1, "1"), (2, "0"), (3, "2")] {
        for v in [
            cubic_spline_eval(&xs, &ys, SplineBoundary::Natural, &xs[k], p, rm),
            lagrange_eval(&xs, &ys, &xs[k], p, rm),
            linear_interp(&xs, &ys, &xs[k], p, rm),
            nearest_interp(&xs, &ys, &xs[k], p, rm),
        ] {
            assert!(eq(&v, want, p, &mut cc), "knot {k} value {v:?}");
        }
    }
    // Two-point natural spline and linear agree; two-point clamped
    // is the Hermite cubic (slopes 0 and 0 on (0,0),(1,1): 3x^2-2x^3).
    let xs = nums(&["0", "1"], p, &mut cc);
    let ys = nums(&["0", "1"], p, &mut cc);
    let quarter = parse("0.25", p, &mut cc);
    let v = cubic_spline_eval(&xs, &ys, SplineBoundary::Natural, &quarter, p, rm);
    assert!(eq(&v, "0.25", p, &mut cc), "two-point natural {v:?}");
    let zero = parse("0", p, &mut cc);
    let v = cubic_spline_eval(
        &xs,
        &ys,
        SplineBoundary::Clamped {
            left: &zero,
            right: &zero,
        },
        &quarter,
        p,
        rm,
    );
    assert!(eq(&v, "0.15625", p, &mut cc), "two-point clamped {v:?}");
    // One-point Lagrange is the constant; nearest clamps outside.
    let v = lagrange_eval(&xs[..1], &ys[..1], &parse("9", p, &mut cc), p, rm);
    assert!(eq(&v, "0", p, &mut cc), "one-point lagrange {v:?}");
    let v = nearest_interp(&xs, &ys, &parse("-9", p, &mut cc), p, rm);
    assert!(eq(&v, "0", p, &mut cc), "nearest clamp left {v:?}");
    let v = nearest_interp(&xs, &ys, &parse("9", p, &mut cc), p, rm);
    assert!(eq(&v, "1", p, &mut cc), "nearest clamp right {v:?}");
    // Linear extrapolation follows the end segment.
    let v = linear_interp(&xs, &ys, &parse("3", p, &mut cc), p, rm);
    assert!(eq(&v, "3", p, &mut cc), "linear extrapolation {v:?}");
    Ok(())
}

#[test]
fn interp_contract() -> Result<(), Box<dyn std::error::Error>> {
    let mut cc = Consts::new()?;
    let p = 128;
    let rm = RoundingMode::ToEven;
    let xs = nums(&["0", "1", "2", "4"], p, &mut cc);
    let ys = nums(&["0", "1", "0", "2"], p, &mut cc);
    let x = parse("0.5", p, &mut cc);
    let invalid = |v: &ExactNum| v.is_nan() && v.err() == Some(Error::InvalidArgument);
    // Length mismatch, too few points, not-a-knot under four points,
    // non-increasing knots, infinite data or point.
    assert!(invalid(&linear_interp(&xs, &ys[..3], &x, p, rm)));
    assert!(invalid(&linear_interp(&xs[..1], &ys[..1], &x, p, rm)));
    assert!(invalid(&cubic_spline_eval(
        &xs[..3],
        &ys[..3],
        SplineBoundary::NotAKnot,
        &x,
        p,
        rm
    )));
    let flat = nums(&["0", "1", "1", "4"], p, &mut cc);
    assert!(invalid(&cubic_spline_eval(
        &flat,
        &ys,
        SplineBoundary::Natural,
        &x,
        p,
        rm
    )));
    let backwards = nums(&["4", "2", "1", "0"], p, &mut cc);
    assert!(invalid(&lagrange_eval(&backwards, &ys, &x, p, rm)));
    assert!(invalid(&nearest_interp(&xs, &ys, &INF_POS, p, rm)));
    let mut ys_inf = nums(&["0", "1", "0", "2"], p, &mut cc);
    ys_inf[1] = INF_POS;
    assert!(invalid(&linear_interp(&xs, &ys_inf, &x, p, rm)));
    // A NaN input keeps its tag.
    let tagged = ExactNum::nan(Some(Error::DivisionByZero));
    let v = linear_interp(&xs, &ys, &tagged, p, rm);
    assert!(
        v.is_nan() && v.err() == Some(Error::DivisionByZero),
        "nan tag {v:?}"
    );
    let mut ys_nan = nums(&["0", "1", "0", "2"], p, &mut cc);
    ys_nan[2] = NAN;
    assert!(linear_interp(&xs, &ys_nan, &x, p, rm).is_nan());
    // Past the caps is a resource refusal.
    let big_xs: Vec<ExactNum> = (0..4097).map(|i| ExactNum::from_u32(i, p)).collect();
    let big_ys: Vec<ExactNum> = (0..4097).map(|i| ExactNum::from_u32(i % 7, p)).collect();
    for v in [
        cubic_spline_eval(&big_xs, &big_ys, SplineBoundary::Natural, &x, p, rm),
        linear_interp(&big_xs, &big_ys, &x, p, rm),
        nearest_interp(&big_xs, &big_ys, &x, p, rm),
        lagrange_eval(&big_xs[..1025], &big_ys[..1025], &x, p, rm),
    ] {
        assert!(
            v.is_nan() && v.err() == Some(Error::MemoryAllocation),
            "cap refusal {v:?}"
        );
    }
    // Directed rounding brackets the value.
    let lo = cubic_spline_eval(
        &xs,
        &ys,
        SplineBoundary::Natural,
        &x,
        53,
        RoundingMode::Down,
    );
    let hi = cubic_spline_eval(&xs, &ys, SplineBoundary::Natural, &x, 53, RoundingMode::Up);
    assert!(lo.compare(&hi).is_some_and(|c| c <= 0));
    Ok(())
}
