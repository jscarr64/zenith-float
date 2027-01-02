//! Ball spherical harmonics rows (`src/spherical.rs`): enclosure
//! containment against the exact kernel, wide and all-reals angle
//! balls, the pole and m = 0 rows, and domain/resource/ceiling errors
//! under both policies. Values are pinned against mpmath `spherharm`
//! golds on the num side in `specials_oracle` (spherical rows).
//! COVERS: CBall::spherical_harmonic_y

use zenith_float_bound::ball::Ball;
use zenith_float_bound::cball::CBall;
use zenith_float_bound::error::BoundError;
use zenith_float_bound::mag::Mag;
use zenith_float_bound::policy::DomainPolicy;
use zenith_float_bound::MAX_PRECISION;
use zenith_float_num::{Consts, ExactComplex, ExactNum, Radix, RoundingMode};

const PREC: usize = 128;
const TOP: u64 = 0x8000_0000_0000_0000;

type TestResult = Result<(), Box<dyn std::error::Error>>;

fn check(cond: bool, what: &str) -> TestResult {
    if cond {
        Ok(())
    } else {
        Err(what.into())
    }
}

fn parse(text: &str, p: usize, cc: &mut Consts) -> ExactNum {
    ExactNum::parse(text, Radix::Dec, p, RoundingMode::ToEven, cc)
}

fn exact_ball(text: &str, cc: &mut Consts) -> Result<Ball, Box<dyn std::error::Error>> {
    Ok(Ball::exact(parse(text, PREC, cc), PREC)?)
}

/// The ball part contains `value` up to a `2^-200` slack for the exact
/// kernel's own working-precision error at 256 bits.
fn contains(part: &Ball, value: &ExactNum) -> bool {
    let rad = match part.rad().to_exact_num() {
        Ok(r) => r,
        Err(_) => return false,
    };
    let wide = PREC + 256;
    let diff = ExactNum::sub_ref(value, part.mid(), wide, RoundingMode::None);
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
fn spherical_enclosure_rows() -> TestResult {
    let mut cc = Consts::new().map_err(|e| format!("consts: {e:?}"))?;
    for policy in [DomainPolicy::Strict, DomainPolicy::Clip] {
        for (l, m) in [
            (0i64, 0i64),
            (1, 1),
            (1, -1),
            (3, 2),
            (3, -1),
            (10, -10),
            (64, 32),
        ] {
            let theta = exact_ball("0.7", &mut cc)?;
            let phi = exact_ball("1.3", &mut cc)?;
            let z = CBall::spherical_harmonic_y(l, m, &theta, &phi, PREC, &policy)?;
            let th = parse("0.7", PREC, &mut cc);
            let ph = parse("1.3", PREC, &mut cc);
            let want = ExactComplex::spherical_harmonic_y(
                u32::try_from(l)?,
                i32::try_from(m)?,
                &th,
                &ph,
                256,
                RoundingMode::ToEven,
                &mut cc,
            );
            check(contains(z.re(), want.re()), "re enclosure")?;
            check(contains(z.im(), want.im()), "im enclosure")?;
            check(z.prec() == PREC, "prec")?;
        }
        // m = 0 is exactly real.
        let theta = exact_ball("0.7", &mut cc)?;
        let phi = exact_ball("1.3", &mut cc)?;
        let z = CBall::spherical_harmonic_y(4, 0, &theta, &phi, PREC, &policy)?;
        check(z.im().is_exact() && z.im().mid().is_zero(), "m=0 real")?;
        // North pole with m != 0: the midpoint vanishes.
        let theta = exact_ball("0", &mut cc)?;
        let phi = exact_ball("2.0", &mut cc)?;
        let z = CBall::spherical_harmonic_y(5, 3, &theta, &phi, PREC, &policy)?;
        check(z.re().mid().is_zero(), "pole re mid")?;
        check(z.im().mid().is_zero(), "pole im mid")?;
    }
    Ok(())
}

#[test]
fn spherical_wide_angle_rows() -> TestResult {
    let mut cc = Consts::new().map_err(|e| format!("consts: {e:?}"))?;
    for policy in [DomainPolicy::Strict, DomainPolicy::Clip] {
        // A wide theta ball still encloses the value at its midpoint,
        // with a visibly larger radius than the exact-angle ball.
        let wide_theta =
            Ball::from_mid_rad(parse("0.7", PREC, &mut cc), Mag::finite(TOP, -9)?, PREC)?;
        let phi = exact_ball("1.3", &mut cc)?;
        let wide = CBall::spherical_harmonic_y(3, 2, &wide_theta, &phi, PREC, &policy)?;
        let th = parse("0.7", PREC, &mut cc);
        let ph = parse("1.3", PREC, &mut cc);
        let want =
            ExactComplex::spherical_harmonic_y(3, 2, &th, &ph, 256, RoundingMode::ToEven, &mut cc);
        check(contains(wide.re(), want.re()), "wide re enclosure")?;
        check(contains(wide.im(), want.im()), "wide im enclosure")?;
        let theta = exact_ball("0.7", &mut cc)?;
        let phi = exact_ball("1.3", &mut cc)?;
        let narrow = CBall::spherical_harmonic_y(3, 2, &theta, &phi, PREC, &policy)?;
        let wide_rad = wide.re().rad().to_exact_num()?;
        let narrow_rad = narrow.re().rad().to_exact_num()?;
        check(
            wide_rad.compare(&narrow_rad).is_some_and(|c| c > 0),
            "wide radius grows",
        )?;
        // All-reals angles enclose through the trigonometric hulls:
        // finite radii, no domain error under either policy.
        let theta = Ball::all_reals(PREC)?;
        let phi = Ball::all_reals(PREC)?;
        let z = CBall::spherical_harmonic_y(2, 1, &theta, &phi, PREC, &policy)?;
        check(!z.re().rad().is_infinity(), "all-reals re finite")?;
        check(!z.im().rad().is_infinity(), "all-reals im finite")?;
    }
    Ok(())
}

#[test]
fn spherical_error_rows() -> TestResult {
    let mut cc = Consts::new().map_err(|e| format!("consts: {e:?}"))?;
    for policy in [DomainPolicy::Strict, DomainPolicy::Clip] {
        let theta = exact_ball("0.7", &mut cc)?;
        let phi = exact_ball("1.3", &mut cc)?;
        check(
            matches!(
                CBall::spherical_harmonic_y(2, 3, &theta, &phi, PREC, &policy),
                Err(BoundError::Domain { .. })
            ),
            "|m| > l domain",
        )?;
        check(
            matches!(
                CBall::spherical_harmonic_y(-1, 0, &theta, &phi, PREC, &policy),
                Err(BoundError::Domain { .. })
            ),
            "negative l domain",
        )?;
        check(
            matches!(
                CBall::spherical_harmonic_y(257, 0, &theta, &phi, PREC, &policy),
                Err(BoundError::Resource { .. })
            ),
            "cap resource",
        )?;
        // The cap itself answers.
        let z = CBall::spherical_harmonic_y(256, 0, &theta, &phi, PREC, &policy)?;
        check(!z.re().rad().is_infinity(), "cap answers")?;
        // Precision is checked first.
        check(
            matches!(
                CBall::spherical_harmonic_y(2, 1, &theta, &phi, 0, &policy),
                Err(BoundError::InvalidArgument { .. })
            ),
            "prec zero",
        )?;
        check(
            matches!(
                CBall::spherical_harmonic_y(2, 1, &theta, &phi, MAX_PRECISION + 1, &policy),
                Err(BoundError::InvalidArgument { .. })
            ),
            "prec ceiling",
        )?;
    }
    Ok(())
}
