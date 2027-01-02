//! Ball q-analogue rows (`src/qanalogue.rs`): enclosure containment
//! against the exact kernel, exact constant cases, wide-ball radius
//! growth, all-reals policy agreement, cap and prec errors.
//! COVERS: Ball::q_pochhammer
//! COVERS: Ball::q_factorial
//! COVERS: Ball::gaussian_binomial

use zenith_float_bound::ball::Ball;
use zenith_float_bound::error::BoundError;
use zenith_float_bound::mag::Mag;
use zenith_float_bound::policy::DomainPolicy;
use zenith_float_bound::MAX_PRECISION;
use zenith_float_num::{Consts, ExactNum, Radix, RoundingMode};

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
    // Radius 2^-40 around the midpoint.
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

#[test]
fn qanalogue_ball_enclosure() -> TestResult {
    let mut cc = Consts::new().map_err(|_| "consts")?;
    let strict = DomainPolicy::Strict;
    let a = exact_ball("0.25", &mut cc)?;
    let q = exact_ball("0.5", &mut cc)?;
    let v = a.q_pochhammer(&q, 3, PREC, &strict)?;
    check(
        contains(&v, &parse("0.615234375", &mut cc)),
        "pochhammer contains",
    )?;
    let v = q.q_factorial(4, PREC, &strict)?;
    check(
        contains(&v, &parse("4.921875", &mut cc)),
        "factorial contains",
    )?;
    let v = q.q_factorial(5, PREC, &strict)?;
    let exact = parse("0.5", &mut cc).q_factorial(5, 256, RoundingMode::ToEven);
    check(contains(&v, &exact), "factorial odd contains")?;
    let v = q.gaussian_binomial(4, 2, PREC, &strict)?;
    check(contains(&v, &parse("2.1875", &mut cc)), "gaussian contains")?;
    // Root of unity encloses the polynomial value.
    let neg_one = exact_ball("-1", &mut cc)?;
    let v = neg_one.gaussian_binomial(4, 2, PREC, &strict)?;
    check(contains(&v, &parse("2", &mut cc)), "gaussian q=-1 contains")?;
    // Wide q: radius grows, exact value at the midpoint still inside.
    let qw = wide_ball("0.5", &mut cc)?;
    let v = qw.gaussian_binomial(6, 3, PREC, &strict)?;
    let exact = parse("0.5", &mut cc).gaussian_binomial(6, 3, 256, RoundingMode::ToEven);
    check(contains(&v, &exact), "wide gaussian contains")?;
    check(!v.rad().is_zero(), "wide gaussian radius")?;
    let v = qw.q_factorial(6, PREC, &strict)?;
    let exact = parse("0.5", &mut cc).q_factorial(6, 256, RoundingMode::ToEven);
    check(contains(&v, &exact), "wide factorial contains")?;
    let aw = wide_ball("0.25", &mut cc)?;
    let v = aw.q_pochhammer(&qw, 5, PREC, &strict)?;
    let exact =
        parse("0.25", &mut cc).q_pochhammer(&parse("0.5", &mut cc), 5, 256, RoundingMode::ToEven);
    check(contains(&v, &exact), "wide pochhammer contains")?;
    Ok(())
}

#[test]
fn qanalogue_ball_contract() -> TestResult {
    let mut cc = Consts::new().map_err(|_| "consts")?;
    let strict = DomainPolicy::Strict;
    let clip = DomainPolicy::Clip;
    let q = exact_ball("0.5", &mut cc)?;
    // Constant cases are exact under both policies, even all-reals q.
    let all = Ball::all_reals(PREC)?;
    for policy in [&strict, &clip] {
        let v = all.gaussian_binomial(5, 0, PREC, policy)?;
        check(v.rad().is_zero(), "gaussian k=0 exact")?;
        let v = all.gaussian_binomial(3, 7, PREC, policy)?;
        check(v.rad().is_zero() && v.mid().is_zero(), "gaussian k>n exact")?;
        let v = all.q_factorial(1, PREC, policy)?;
        check(v.rad().is_zero(), "factorial n=1 exact")?;
        // Non-constant all-reals encloses to all reals, both policies.
        let v = all.q_factorial(4, PREC, policy)?;
        check(v.rad().is_infinity(), "factorial all-reals")?;
        let v = all.gaussian_binomial(5, 2, PREC, policy)?;
        check(v.rad().is_infinity(), "gaussian all-reals")?;
    }
    // Finish width is prec; cap boundary answers; constant case at any n.
    let v = q.q_factorial(4, PREC, &strict)?;
    check(v.prec() == PREC, "finish prec")?;
    check(q.q_factorial(4096, PREC, &strict).is_ok(), "cap boundary")?;
    let v = q.gaussian_binomial(2000, 0, PREC, &strict)?;
    check(v.rad().is_zero(), "gaussian constant any n")?;
    // Caps are Resource; bad prec is InvalidArgument, checked first.
    check(
        matches!(
            q.q_factorial(4097, PREC, &strict),
            Err(BoundError::Resource { .. })
        ),
        "factorial cap",
    )?;
    check(
        matches!(
            q.gaussian_binomial(1025, 2, PREC, &strict),
            Err(BoundError::Resource { .. })
        ),
        "gaussian cap",
    )?;
    check(
        matches!(
            q.q_pochhammer(&q, 4097, PREC, &strict),
            Err(BoundError::Resource { .. })
        ),
        "pochhammer cap",
    )?;
    check(
        matches!(
            q.q_factorial(4, MAX_PRECISION + 1, &strict),
            Err(BoundError::InvalidArgument { .. })
        ),
        "prec ceiling",
    )?;
    // The ceiling itself answers.
    let v = q.q_factorial(4, MAX_PRECISION, &strict)?;
    check(contains(&v, &parse("4.921875", &mut cc)), "ceiling answers")?;
    Ok(())
}
