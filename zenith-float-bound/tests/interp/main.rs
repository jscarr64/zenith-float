//! Ball spline / general interpolation rows (`src/interp.rs`):
//! enclosure containment against the exact kernels, knot-straddle
//! hulls, wide-ball radius growth, all-reals policy agreement, and
//! cap / prec / data errors.
//! COVERS: interp::cubic_spline_eval
//! COVERS: interp::cubic_spline_derivative
//! COVERS: interp::lagrange_eval
//! COVERS: interp::linear_interp
//! COVERS: interp::nearest_interp
//! COVERS: BallSplineBoundary::Natural
//! COVERS: BallSplineBoundary::Clamped
//! COVERS: BallSplineBoundary::NotAKnot

use zenith_float_bound::ball::Ball;
use zenith_float_bound::error::BoundError;
use zenith_float_bound::interp::{
    cubic_spline_derivative, cubic_spline_eval, lagrange_eval, linear_interp, nearest_interp,
    BallSplineBoundary,
};
use zenith_float_bound::mag::Mag;
use zenith_float_bound::policy::DomainPolicy;
use zenith_float_bound::MAX_PRECISION;
use zenith_float_num::{Consts, ExactNum, Radix, RoundingMode, SplineBoundary};

const PREC: usize = 128;

type TestResult = Result<(), Box<dyn std::error::Error>>;

fn check(cond: bool, what: &str) -> TestResult {
    if cond {
        Ok(())
    } else {
        Err(what.into())
    }
}

fn parse(text: &str, cc: &mut Consts) -> ExactNum {
    ExactNum::parse(text, Radix::Dec, PREC, RoundingMode::ToEven, cc)
}

fn exact_ball(text: &str, cc: &mut Consts) -> Result<Ball, Box<dyn std::error::Error>> {
    Ok(Ball::exact(parse(text, cc), PREC)?)
}

fn wide_ball(text: &str, cc: &mut Consts) -> Result<Ball, Box<dyn std::error::Error>> {
    Ok(Ball::from_mid_rad(
        parse(text, cc),
        Mag::finite(0x8000_0000_0000_0000, -39)?,
        PREC,
    )?)
}

fn contains(part: &Ball, value: &ExactNum) -> bool {
    let rad = match part.rad().to_exact_num() {
        Ok(r) => r,
        Err(_) => return false,
    };
    let wide = PREC + 256;
    let diff = value.add_full_prec(&part.mid().neg_ref());
    let slack = ExactNum::from(1i64).ldexp(-200, wide, RoundingMode::ToEven);
    let bound = rad.add(&slack, wide, RoundingMode::Up);
    let mag = if diff.is_negative() {
        diff.neg_ref()
    } else {
        diff
    };
    mag.compare(&bound).is_some_and(|c| c <= 0)
}

fn knots(cc: &mut Consts) -> Vec<ExactNum> {
    ["0", "1", "2", "4"].iter().map(|t| parse(t, cc)).collect()
}

fn values(cc: &mut Consts) -> Result<Vec<Ball>, Box<dyn std::error::Error>> {
    ["0", "1", "0", "2"]
        .iter()
        .map(|t| exact_ball(t, cc))
        .collect()
}

#[test]
fn interp_ball_enclosure() -> TestResult {
    let mut cc = Consts::new().map_err(|_| "consts")?;
    let strict = DomainPolicy::Strict;
    let xs = knots(&mut cc);
    let ys = values(&mut cc)?;
    let x = exact_ball("0.5", &mut cc)?;
    // Exact-kernel values at the same data enclose inside the balls.
    let exact_xs = knots(&mut cc);
    let exact_ys: Vec<ExactNum> = ["0", "1", "0", "2"]
        .iter()
        .map(|t| parse(t, &mut cc))
        .collect();
    let exact_x = parse("0.5", &mut cc);
    let want = zenith_float_num::cubic_spline_eval(
        &exact_xs,
        &exact_ys,
        SplineBoundary::Natural,
        &exact_x,
        256,
        RoundingMode::ToEven,
    );
    let v = cubic_spline_eval(&xs, &ys, BallSplineBoundary::Natural, &x, PREC, &strict)?;
    check(contains(&v, &want), "spline contains exact")?;
    let want = zenith_float_num::cubic_spline_derivative(
        &exact_xs,
        &exact_ys,
        SplineBoundary::Natural,
        &exact_x,
        256,
        RoundingMode::ToEven,
    );
    let v = cubic_spline_derivative(&xs, &ys, BallSplineBoundary::Natural, &x, PREC, &strict)?;
    check(contains(&v, &want), "spline derivative contains exact")?;
    let left = exact_ball("0.5", &mut cc)?;
    let right = exact_ball("-1", &mut cc)?;
    let v = cubic_spline_eval(
        &xs,
        &ys,
        BallSplineBoundary::Clamped {
            left: &left,
            right: &right,
        },
        &x,
        PREC,
        &strict,
    )?;
    let exact_left = parse("0.5", &mut cc);
    let exact_right = parse("-1", &mut cc);
    let want = zenith_float_num::cubic_spline_eval(
        &exact_xs,
        &exact_ys,
        SplineBoundary::Clamped {
            left: &exact_left,
            right: &exact_right,
        },
        &exact_x,
        256,
        RoundingMode::ToEven,
    );
    check(contains(&v, &want), "clamped contains exact")?;
    let v = cubic_spline_eval(&xs, &ys, BallSplineBoundary::NotAKnot, &x, PREC, &strict)?;
    let want = zenith_float_num::cubic_spline_eval(
        &exact_xs,
        &exact_ys,
        SplineBoundary::NotAKnot,
        &exact_x,
        256,
        RoundingMode::ToEven,
    );
    check(contains(&v, &want), "not-a-knot contains exact")?;
    let v = lagrange_eval(&xs, &ys, &x, PREC, &strict)?;
    let want =
        zenith_float_num::lagrange_eval(&exact_xs, &exact_ys, &exact_x, 256, RoundingMode::ToEven);
    check(contains(&v, &want), "lagrange contains exact")?;
    let v = linear_interp(&xs, &ys, &x, PREC, &strict)?;
    check(contains(&v, &parse("0.5", &mut cc)), "linear contains")?;
    // A later segment, where the segment origin is not zero.
    let x15 = exact_ball("1.5", &mut cc)?;
    let v = linear_interp(&xs, &ys, &x15, PREC, &strict)?;
    check(
        contains(&v, &parse("0.5", &mut cc)),
        "linear later segment contains",
    )?;
    check(
        !contains(&v, &parse("-1.5", &mut cc)),
        "linear later segment excludes shifted",
    )?;
    let v = nearest_interp(&xs, &ys, &x, PREC, &strict)?;
    check(
        contains(&v, &parse("0", &mut cc)),
        "nearest tie contains lower",
    )?;
    check(v.rad().is_zero(), "nearest exact radius zero")?;
    Ok(())
}

#[test]
fn interp_ball_straddle_and_wide() -> TestResult {
    let mut cc = Consts::new().map_err(|_| "consts")?;
    let strict = DomainPolicy::Strict;
    let xs = knots(&mut cc);
    let ys = values(&mut cc)?;
    // A ball x straddling the knot at 1 encloses the spline values
    // on both sides of it.
    let x = wide_ball("1", &mut cc)?;
    let v = cubic_spline_eval(&xs, &ys, BallSplineBoundary::Natural, &x, PREC, &strict)?;
    check(
        contains(&v, &parse("1", &mut cc)),
        "straddle contains knot value",
    )?;
    check(
        v.rad().exp().is_some_and(|e| e < -30),
        "straddle radius stays small",
    )?;
    // Wide ys balls widen the answer but still enclose the centre.
    let wide_ys: Vec<Ball> = ["0", "1", "0", "2"]
        .iter()
        .map(|t| wide_ball(t, &mut cc))
        .collect::<Result<_, _>>()?;
    let x = exact_ball("0.5", &mut cc)?;
    let v = linear_interp(&xs, &wide_ys, &x, PREC, &strict)?;
    check(contains(&v, &parse("0.5", &mut cc)), "wide linear contains")?;
    check(
        v.rad().exp().is_some_and(|e| e > -45),
        "wide linear radius grows",
    )?;
    // Nearest over a wide x hulls the reached values.
    let x = wide_ball("1.5", &mut cc)?;
    let v = nearest_interp(&xs, &ys, &x, PREC, &strict)?;
    check(contains(&v, &parse("0", &mut cc)), "nearest hull low")?;
    check(contains(&v, &parse("1", &mut cc)), "nearest hull high")?;
    check(
        !contains(&v, &parse("2", &mut cc)),
        "nearest hull excludes far value",
    )?;
    Ok(())
}

#[test]
fn interp_ball_policy_and_errors() -> TestResult {
    let mut cc = Consts::new().map_err(|_| "consts")?;
    let strict = DomainPolicy::Strict;
    let clip = DomainPolicy::Clip;
    let xs = knots(&mut cc);
    let ys = values(&mut cc)?;
    // All-reals x: spline/linear/lagrange answer all reals under
    // both policies; nearest answers the hull of the values.
    let all = Ball::all_reals(PREC)?;
    for policy in [&strict, &clip] {
        let v = cubic_spline_eval(&xs, &ys, BallSplineBoundary::Natural, &all, PREC, policy)?;
        check(!v.is_informative(), "spline all-reals")?;
        let v = linear_interp(&xs, &ys, &all, PREC, policy)?;
        check(!v.is_informative(), "linear all-reals")?;
        let v = lagrange_eval(&xs, &ys, &all, PREC, policy)?;
        check(!v.is_informative(), "lagrange all-reals")?;
        let v = nearest_interp(&xs, &ys, &all, PREC, policy)?;
        check(
            contains(&v, &parse("0", &mut cc)),
            "nearest hull contains 0",
        )?;
        check(
            contains(&v, &parse("2", &mut cc)),
            "nearest hull contains 2",
        )?;
    }
    // Errors: prec first, then shape, count, knots, cap.
    let x = exact_ball("0.5", &mut cc)?;
    let err = linear_interp(&xs, &ys, &x, 0, &strict).err();
    check(
        matches!(err, Some(BoundError::InvalidArgument { .. })),
        "prec error",
    )?;
    let short_ys = ys.get(..3).ok_or("short ys")?;
    let err = linear_interp(&xs, short_ys, &x, PREC, &strict).err();
    check(
        matches!(err, Some(BoundError::DimensionMismatch { .. })),
        "dimension error",
    )?;
    let err = cubic_spline_eval(
        xs.get(..3).ok_or("short xs")?,
        short_ys,
        BallSplineBoundary::NotAKnot,
        &x,
        PREC,
        &strict,
    )
    .err();
    check(
        matches!(err, Some(BoundError::InvalidArgument { .. })),
        "not-a-knot count error",
    )?;
    let flat: Vec<ExactNum> = ["0", "1", "1", "4"]
        .iter()
        .map(|t| parse(t, &mut cc))
        .collect();
    let err = linear_interp(&flat, &ys, &x, PREC, &strict).err();
    check(
        matches!(err, Some(BoundError::InvalidArgument { .. })),
        "knot order error",
    )?;
    let big_xs: Vec<ExactNum> = (0..4097).map(|i| ExactNum::from_u32(i, PREC)).collect();
    let big_ys: Vec<Ball> = (0..4097)
        .map(|_| exact_ball("1", &mut cc))
        .collect::<Result<_, _>>()?;
    let err = linear_interp(&big_xs, &big_ys, &x, PREC, &strict).err();
    check(
        matches!(err, Some(BoundError::Resource { .. })),
        "cap error",
    )?;
    // The ceiling answers an exact point.
    let v = linear_interp(&xs, &ys, &x, MAX_PRECISION, &strict)?;
    check(contains(&v, &parse("0.5", &mut cc)), "ceiling contains")?;
    Ok(())
}
