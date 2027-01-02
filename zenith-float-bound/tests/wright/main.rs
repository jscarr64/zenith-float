//! Ball Wright omega rows (`src/wright.rs`): real endpoint
//! enclosure, complex Krawczyk enclosure containment against the
//! exact kernel, wide-ball radius growth, exact-real delegation,
//! cut-straddle and all-reals policy rows, and prec errors.
//! Values are pinned against mpmath `lambertw` golds on the num
//! side in `specials_oracle` (wright rows).
//! COVERS: Ball::wright_omega
//! COVERS: CBall::wright_omega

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

/// The ball part contains `value` up to a `2^-200` slack for the
/// exact kernel's own working-precision error at 256 bits.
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
fn wright_real_enclosure_rows() -> TestResult {
    let mut cc = Consts::new().map_err(|e| format!("consts: {e:?}"))?;
    for policy in [DomainPolicy::Strict, DomainPolicy::Clip] {
        for x in ["-20", "-1", "0", "0.5", "2", "20"] {
            let ball = exact_ball(x, &mut cc)?;
            let got = ball.wright_omega(PREC, &policy)?;
            let want = parse(x, PREC, &mut cc).wright_omega(256, RoundingMode::ToEven, &mut cc);
            check(contains(&got, &want), "real enclosure")?;
            check(got.prec() == PREC, "prec")?;
            check(!got.rad().is_infinity(), "finite radius")?;
        }
        // omega(1) = 1 exactly, even at the ceiling.
        let one = exact_ball("1", &mut cc)?;
        let got = one.wright_omega(MAX_PRECISION, &policy)?;
        check(
            got.is_exact() && got.mid().compare(&ExactNum::from(1i64)) == Some(0),
            "exact one",
        )?;
        // A wide ball still encloses the midpoint value, wider.
        let wide = Ball::from_mid_rad(parse("0.5", PREC, &mut cc), Mag::finite(TOP, -9)?, PREC)?;
        let got_wide = wide.wright_omega(PREC, &policy)?;
        let want = parse("0.5", PREC, &mut cc).wright_omega(256, RoundingMode::ToEven, &mut cc);
        check(contains(&got_wide, &want), "wide enclosure")?;
        let narrow = exact_ball("0.5", &mut cc)?.wright_omega(PREC, &policy)?;
        check(
            got_wide
                .rad()
                .to_exact_num()?
                .compare(&narrow.rad().to_exact_num()?)
                .is_some_and(|c| c > 0),
            "wide radius grows",
        )?;
    }
    // All-reals: Strict Domain, Clip all reals.
    let all = Ball::all_reals(PREC)?;
    check(
        matches!(
            all.wright_omega(PREC, &DomainPolicy::Strict),
            Err(BoundError::Domain { .. })
        ),
        "all-reals strict",
    )?;
    let clipped = all.wright_omega(PREC, &DomainPolicy::Clip)?;
    check(clipped.rad().is_infinity(), "all-reals clip")?;
    Ok(())
}

#[test]
fn wright_complex_enclosure_rows() -> TestResult {
    let mut cc = Consts::new().map_err(|e| format!("consts: {e:?}"))?;
    for policy in [DomainPolicy::Strict, DomainPolicy::Clip] {
        for (re, im) in [
            ("0", "1"),
            ("2", "-3"),
            ("-2", "3.15"),
            ("-0.5", "3.14"),
            ("-5", "7"),
            ("10", "20"),
        ] {
            let z = CBall::new(exact_ball(re, &mut cc)?, exact_ball(im, &mut cc)?)?;
            let got = z.wright_omega(PREC, &policy)?;
            let want = ExactComplex::new(parse(re, PREC, &mut cc), parse(im, PREC, &mut cc))
                .wright_omega(256, RoundingMode::ToEven, &mut cc);
            check(contains(got.re(), want.re()), "complex re enclosure")?;
            check(contains(got.im(), want.im()), "complex im enclosure")?;
            check(!got.re().rad().is_infinity(), "finite re radius")?;
            check(got.prec() == PREC, "complex prec")?;
            check(
                got.re().rad().exp().is_some_and(|e| e < -60),
                "tight re radius",
            )?;
            check(
                got.im().rad().exp().is_some_and(|e| e < -60),
                "tight im radius",
            )?;
            check(!got.im().rad().is_infinity(), "finite im radius")?;
        }
        // Exact-real input delegates: imaginary part exact zero.
        let z = CBall::new(exact_ball("2", &mut cc)?, exact_ball("0", &mut cc)?)?;
        let got = z.wright_omega(PREC, &policy)?;
        check(
            got.im().is_exact() && got.im().mid().is_zero(),
            "exact real delegation",
        )?;
        // Wide complex ball: radius grows over the exact ball.
        let wide_re = Ball::from_mid_rad(parse("0", PREC, &mut cc), Mag::finite(TOP, -9)?, PREC)?;
        let z_wide = CBall::new(wide_re, exact_ball("1", &mut cc)?)?;
        let got_wide = z_wide.wright_omega(PREC, &policy)?;
        let z_narrow = CBall::new(exact_ball("0", &mut cc)?, exact_ball("1", &mut cc)?)?;
        let got_narrow = z_narrow.wright_omega(PREC, &policy)?;
        check(
            got_wide
                .re()
                .rad()
                .to_exact_num()?
                .compare(&got_narrow.re().rad().to_exact_num()?)
                .is_some_and(|c| c > 0),
            "wide complex radius grows",
        )?;
        // The wide enclosure contains the endpoint values and
        // stays proportional to the input radius.
        for end in ["-0.0009765625", "0.0009765625"] {
            let want_end = ExactComplex::new(parse(end, PREC, &mut cc), parse("1", PREC, &mut cc))
                .wright_omega(256, RoundingMode::ToEven, &mut cc);
            check(contains(got_wide.re(), want_end.re()), "wide endpoint re")?;
            check(contains(got_wide.im(), want_end.im()), "wide endpoint im")?;
        }
        check(
            got_wide.re().rad().exp().is_some_and(|e| e <= -9),
            "wide radius proportional",
        )?;
    }
    Ok(())
}

#[test]
fn wright_policy_and_prec_rows() -> TestResult {
    let mut cc = Consts::new().map_err(|e| format!("consts: {e:?}"))?;
    // Cut straddle: Re reaches -2, Im interval covers pi.
    let im = Ball::from_mid_rad(parse("3.14", PREC, &mut cc), Mag::finite(TOP, -6)?, PREC)?;
    let z = CBall::new(exact_ball("-2", &mut cc)?, im)?;
    check(
        matches!(
            z.wright_omega(PREC, &DomainPolicy::Strict),
            Err(BoundError::Domain { .. })
        ),
        "cut straddle strict",
    )?;
    let clipped = z.wright_omega(PREC, &DomainPolicy::Clip)?;
    check(
        clipped.re().rad().is_infinity() && clipped.im().rad().is_infinity(),
        "cut straddle clip",
    )?;
    // All-reals part: Strict Domain, Clip all complex.
    let z = CBall::new(Ball::all_reals(PREC)?, exact_ball("1", &mut cc)?)?;
    check(
        matches!(
            z.wright_omega(PREC, &DomainPolicy::Strict),
            Err(BoundError::Domain { .. })
        ),
        "all-reals part strict",
    )?;
    let clipped = z.wright_omega(PREC, &DomainPolicy::Clip)?;
    check(clipped.re().rad().is_infinity(), "all-reals part clip")?;
    // Bad prec is InvalidArgument, checked first, both layers.
    let ball = exact_ball("0.5", &mut cc)?;
    for bad_prec in [0, MAX_PRECISION + 1] {
        check(
            matches!(
                ball.wright_omega(bad_prec, &DomainPolicy::Strict),
                Err(BoundError::InvalidArgument { .. })
            ),
            "real bad prec",
        )?;
        let z = CBall::new(exact_ball("0", &mut cc)?, exact_ball("1", &mut cc)?)?;
        check(
            matches!(
                z.wright_omega(bad_prec, &DomainPolicy::Strict),
                Err(BoundError::InvalidArgument { .. })
            ),
            "complex bad prec",
        )?;
    }
    Ok(())
}
