//! Ball cubature rows (`src/cubature.rs`): certified box enclosure
//! and tensor Boole containment against analytic integrals, radius
//! shrinkage with prec, orientation, and cap / prec / shape errors.
//! COVERS: cubature::integrate_box
//! COVERS: cubature::integrate_box_boole

use std::cell::Cell;
use std::ops::Neg;
use zenith_float_bound::ball::Ball;
use zenith_float_bound::cubature::{integrate_box, integrate_box_boole};
use zenith_float_bound::error::{BoundError, BoundResult};
use zenith_float_bound::mag::Mag;
use zenith_float_bound::policy::DomainPolicy;
use zenith_float_bound::quadrature::QuadOpts;
use zenith_float_bound::{Precision, MAX_PRECISION};
use zenith_float_num::{Consts, ExactNum, Radix, RoundingMode, INF_POS};

type TestResult = Result<(), Box<dyn std::error::Error>>;

fn check(cond: bool, what: &str) -> TestResult {
    if cond {
        Ok(())
    } else {
        Err(what.into())
    }
}

fn parse(text: &str, cc: &mut Consts) -> ExactNum {
    ExactNum::parse(text, Radix::Dec, 512, RoundingMode::ToEven, cc)
}

fn num(v: i64) -> ExactNum {
    ExactNum::from(v)
}

fn again(x: &ExactNum) -> ExactNum {
    x.add_full_prec(&ExactNum::from(0i64))
}

fn ball_again(b: &Ball) -> BoundResult<Ball> {
    let rad = match (b.rad().mant(), b.rad().exp()) {
        (Some(m), Some(e)) => Mag::finite(m, e)?,
        _ => Mag::infinity(),
    };
    Ball::from_mid_rad(again(b.mid()), rad, b.prec())
}

fn contains(part: &Ball, value: &ExactNum) -> bool {
    let rad = match part.rad().to_exact_num() {
        Ok(r) => r,
        Err(_) => return false,
    };
    let diff = value.add_full_prec(&part.mid().neg_ref());
    let mag = if diff.is_negative() {
        diff.neg_ref()
    } else {
        diff
    };
    mag.compare(&rad).is_some_and(|c| c <= 0)
}

fn rad_exp(part: &Ball) -> i64 {
    part.rad().exp().unwrap_or(i64::MIN)
}

fn coord(point: &[Ball], i: usize) -> BoundResult<&Ball> {
    point.get(i).ok_or(BoundError::DimensionMismatch {
        op: "cubature test coord",
        detail: "coordinate index out of range",
    })
}

fn exp_sum(point: &[Ball], prec: Precision) -> BoundResult<Ball> {
    let mut sum = Ball::exact(num(0), prec)?;
    for x in point {
        sum = sum.add(x, prec)?;
    }
    sum.exp(prec)
}

fn unit(d: usize) -> Vec<(ExactNum, ExactNum)> {
    (0..d).map(|_| (num(0), num(1))).collect()
}

fn const_bounds(m: i64, d: usize) -> impl Fn(&[Ball], Precision) -> BoundResult<Vec<Mag>> {
    move |_panel, _prec| Ok((0..d).map(|_| Mag::from_exact_num(&num(m))).collect())
}

#[test]
fn boole_enclosure() -> TestResult {
    let mut cc = Consts::new().map_err(|_| "consts")?;
    let e = parse(
        "2.7182818284590452353602874713526624977572470936999595749669676277240766303535",
        &mut cc,
    );
    let em1 = again(&e).sub(&num(1), 512, RoundingMode::ToEven);
    let want2 = again(&em1).mul(&em1, 512, RoundingMode::ToEven);
    // d^6/dx^6 exp(x+y) = exp(x+y) <= e^2 < 8 on the unit square.
    let coarse = integrate_box_boole(
        exp_sum,
        const_bounds(8, 2),
        &unit(2),
        20,
        &QuadOpts::default(),
    )?;
    let fine = integrate_box_boole(
        exp_sum,
        const_bounds(8, 2),
        &unit(2),
        32,
        &QuadOpts::default(),
    )?;
    check(
        contains(&coarse, &want2),
        "boole 2d coarse contains (e-1)^2",
    )?;
    check(contains(&fine, &want2), "boole 2d fine contains (e-1)^2")?;
    check(
        rad_exp(&fine) < rad_exp(&coarse),
        "radius shrinks with prec",
    )?;
    check(fine.prec() == 32, "prec kept")?;
    // Three dimensions: bound e^3 < 21.
    let want3 = again(&want2).mul(&em1, 512, RoundingMode::ToEven);
    let v = integrate_box_boole(
        exp_sum,
        const_bounds(21, 3),
        &unit(3),
        24,
        &QuadOpts::default(),
    )?;
    check(contains(&v, &want3), "boole 3d contains (e-1)^3")?;
    // Polynomial with zero sixth derivatives: x^2 y^2, integral 1/9,
    // remainder exactly zero, radius is rounding only.
    let poly = |point: &[Ball], prec: Precision| -> BoundResult<Ball> {
        let x2 = ball_again(coord(point, 0)?)?.mul(coord(point, 0)?, prec)?;
        let y2 = ball_again(coord(point, 1)?)?.mul(coord(point, 1)?, prec)?;
        x2.mul(&y2, prec)
    };
    let v = integrate_box_boole(poly, const_bounds(0, 2), &unit(2), 40, &QuadOpts::default())?;
    let ninth = parse(
        "0.111111111111111111111111111111111111111111111111111111111111111111",
        &mut cc,
    );
    check(contains(&v, &ninth), "boole poly contains 1/9")?;
    check(rad_exp(&v) < -32, "zero remainder radius is rounding only")?;
    Ok(())
}

#[test]
fn box_enclosure() -> TestResult {
    let mut cc = Consts::new().map_err(|_| "consts")?;
    let e = parse(
        "2.7182818284590452353602874713526624977572470936999595749669676277240766303535",
        &mut cc,
    );
    let em1 = again(&e).sub(&num(1), 512, RoundingMode::ToEven);
    let want2 = again(&em1).mul(&em1, 512, RoundingMode::ToEven);
    let mut budget = QuadOpts::default();
    // Variation only in y: cycling the split dimension reaches the
    // target within a small budget; splitting x forever cannot.
    let exp_y = |point: &[Ball], prec: Precision| coord(point, 1)?.exp(prec);
    budget.max_panels = 2048;
    let v = integrate_box(exp_y, &unit(2), 3, &budget)?;
    check(contains(&v, &em1), "box exp(y) contains e-1")?;
    budget.max_panels = 4096;
    let coarse = integrate_box(exp_sum, &unit(2), 2, &budget)?;
    let fine = integrate_box(exp_sum, &unit(2), 3, &budget)?;
    check(contains(&coarse, &want2), "box coarse contains")?;
    check(contains(&fine, &want2), "box fine contains")?;
    check(rad_exp(&fine) < rad_exp(&coarse), "box radius shrinks")?;
    // Singular derivative: sqrt(x) over the unit square is 2/3.
    let sqrt_x =
        |point: &[Ball], prec: Precision| coord(point, 0)?.sqrt(prec, &DomainPolicy::Strict);
    budget.max_panels = 16384;
    let v = integrate_box(sqrt_x, &unit(2), 3, &budget)?;
    let two_thirds = parse(
        "0.666666666666666666666666666666666666666666666666666666666666666666",
        &mut cc,
    );
    check(contains(&v, &two_thirds), "box sqrt contains 2/3")?;
    Ok(())
}

#[test]
fn orientation_and_degenerate() -> TestResult {
    let mut cc = Consts::new().map_err(|_| "consts")?;
    let e = parse(
        "2.7182818284590452353602874713526624977572470936999595749669676277240766303535",
        &mut cc,
    );
    let em1 = again(&e).sub(&num(1), 512, RoundingMode::ToEven);
    let want2 = again(&em1).mul(&em1, 512, RoundingMode::ToEven).neg();
    let reversed = [(num(1), num(0)), (num(0), num(1))];
    let v = integrate_box_boole(
        exp_sum,
        const_bounds(8, 2),
        &reversed,
        32,
        &QuadOpts::default(),
    )?;
    check(contains(&v, &want2), "reversed bound negates")?;
    let calls = Cell::new(0u64);
    let counting = |point: &[Ball], prec: Precision| {
        calls.set(calls.get() + 1);
        exp_sum(point, prec)
    };
    let degenerate = [(num(1), num(1)), (num(0), num(1))];
    let v = integrate_box(counting, &degenerate, MAX_PRECISION, &QuadOpts::default())?;
    check(
        v.is_exact() && v.mid().is_zero() && calls.get() == 0,
        "zero width exact, f uncalled, ceiling",
    )?;
    Ok(())
}

#[test]
fn cubature_errors() -> TestResult {
    let opts = QuadOpts::default();
    check(
        matches!(
            integrate_box(exp_sum, &unit(2), 0, &opts),
            Err(BoundError::InvalidArgument { .. })
        ),
        "prec 0",
    )?;
    check(
        matches!(
            integrate_box(exp_sum, &[], 53, &opts),
            Err(BoundError::InvalidArgument { .. })
        ),
        "dim 0",
    )?;
    check(
        matches!(
            integrate_box(exp_sum, &unit(9), 53, &opts),
            Err(BoundError::Resource { .. })
        ),
        "box dim cap",
    )?;
    check(
        matches!(
            integrate_box_boole(exp_sum, const_bounds(8, 5), &unit(5), 53, &opts),
            Err(BoundError::Resource { .. })
        ),
        "boole dim cap",
    )?;
    let mut zero_panels = QuadOpts::default();
    zero_panels.max_panels = 0;
    check(
        matches!(
            integrate_box(exp_sum, &unit(2), 53, &zero_panels),
            Err(BoundError::InvalidArgument { .. })
        ),
        "max_panels 0",
    )?;
    check(
        matches!(
            integrate_box_boole(exp_sum, const_bounds(8, 1), &unit(2), 53, &opts),
            Err(BoundError::DimensionMismatch { .. })
        ),
        "bound count mismatch",
    )?;
    let infinite = [(num(0), INF_POS), (num(0), num(1))];
    check(
        matches!(
            integrate_box(exp_sum, &infinite, 53, &opts),
            Err(BoundError::Representation { .. })
        ),
        "infinite endpoint",
    )?;
    check(
        matches!(
            integrate_box(exp_sum, &unit(2), MAX_PRECISION, &opts),
            Err(BoundError::Resource { .. })
        ),
        "ceiling working precision",
    )?;
    // A tiny panel budget at high prec is Resource, never a loose answer.
    let mut tiny = QuadOpts::default();
    tiny.max_panels = 1;
    check(
        matches!(
            integrate_box(exp_sum, &unit(2), 53, &tiny),
            Err(BoundError::Resource { .. })
        ),
        "budget",
    )?;
    Ok(())
}

#[test]
fn cubature_dim_caps_and_radii() -> TestResult {
    let mut cc = Consts::new().map_err(|_| "consts")?;
    // Dimension caps are inclusive: Boole at d=4, box at d=8, with a
    // constant integrand (one panel, exact).
    let one = |_point: &[Ball], prec: Precision| Ball::exact(num(1), prec);
    let v = integrate_box_boole(one, const_bounds(0, 4), &unit(4), 16, &QuadOpts::default())?;
    check(contains(&v, &num(1)), "boole d=4 contains 1")?;
    let v = integrate_box(one, &unit(8), 8, &QuadOpts::default())?;
    check(contains(&v, &num(1)), "box d=8 contains 1")?;
    // Radius magnitudes pin the remainder and target constants: a
    // tenfold remainder or an eightfold target moves these.
    let v = integrate_box_boole(
        exp_sum,
        const_bounds(8, 2),
        &unit(2),
        32,
        &QuadOpts::default(),
    )?;
    check(rad_exp(&v) <= -30, "boole radius exponent")?;
    let mut budget = QuadOpts::default();
    budget.max_panels = 4096;
    let v = integrate_box(exp_sum, &unit(2), 3, &budget)?;
    check(rad_exp(&v) <= -1, "box radius exponent")?;
    // x^6: the Boole remainder is exact (sixth derivative 720 in x, 0
    // in y), so the radius must cover the full remainder; a tenfold
    // denominator or an eighth power under-widens and loses 1/7.
    let x6 = |point: &[Ball], prec: Precision| -> BoundResult<Ball> {
        let x2 = ball_again(coord(point, 0)?)?.mul(coord(point, 0)?, prec)?;
        let x3 = ball_again(&x2)?.mul(coord(point, 0)?, prec)?;
        ball_again(&x3)?.mul(&x3, prec)
    };
    let x6_bounds = |_panel: &[Ball], _prec: Precision| -> BoundResult<Vec<Mag>> {
        Ok(vec![Mag::from_exact_num(&num(720)), Mag::zero()])
    };
    let v = integrate_box_boole(x6, x6_bounds, &unit(2), 32, &QuadOpts::default())?;
    let seventh = parse(
        "0.142857142857142857142857142857142857142857142857142857142857142857",
        &mut cc,
    );
    check(contains(&v, &seventh), "boole x^6 contains 1/7")?;
    Ok(())
}
