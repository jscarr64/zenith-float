//! Ball distribution pdf/pmf rows (`src/dist.rs`, slice (a)).
//! Oracle: tests/goldens/slices/dist/dist_rows.txt (scripts/gen_dist_goldens.py:
//! mpmath at 80 digits from the definitions, exact dyadic inputs, 256-bit values),
//! plus hand rows for parameter validation, support straddles, singularities,
//! degenerate masses and the precision ceiling.
//! COVERS: Ball::normal_pdf, Ball::gamma_pdf, Ball::beta_pdf, Ball::chi_squared_pdf, Ball::student_t_pdf, Ball::exponential_pdf, Ball::uniform_pdf, Ball::f_pdf, Ball::weibull_pdf, Ball::lognormal_pdf, Ball::cauchy_pdf, Ball::laplace_pdf, Ball::logistic_pdf, Ball::pareto_pdf, Ball::rayleigh_pdf, Ball::poisson_pmf, Ball::binomial_pmf, Ball::geometric_pmf, Ball::negative_binomial_pmf, Ball::hypergeometric_pmf

use std::fs;
use std::path::PathBuf;

use zenith_float_bound::ball::Ball;
use zenith_float_bound::enclosure::Enclosure;
use zenith_float_bound::error::{BoundError, BoundResult};
use zenith_float_bound::mag::Mag;
use zenith_float_bound::policy::DomainPolicy;
use zenith_float_bound::tri::Tri;
use zenith_float_bound::MAX_PRECISION;
use zenith_float_num::{ExactNum, RoundingMode};

const PREC: usize = 128;
const GOLD_ROWS: usize = 85;

fn rat(n: i64, d: i64) -> ExactNum {
    ExactNum::from(n).div(&ExactNum::from(d), 256, RoundingMode::ToEven)
}

fn pt(n: i64, d: i64) -> Result<Ball, String> {
    Ball::exact(rat(n, d), PREC).map_err(|e| format!("exact ball: {e:?}"))
}

fn ball(mn: i64, md: i64, rn: i64, rd: i64) -> Result<Ball, String> {
    Ball::from_mid_rad(rat(mn, md), Mag::from_exact_num(&rat(rn, rd)), PREC)
        .map_err(|e| format!("ball: {e:?}"))
}

fn strict() -> DomainPolicy {
    DomainPolicy::Strict
}

fn clip() -> DomainPolicy {
    DomainPolicy::Clip
}

fn contains(b: &Ball, n: i64, d: i64) -> bool {
    b.contains(&rat(n, d)) == Tri::True
}

fn excludes(b: &Ball, n: i64, d: i64) -> bool {
    b.contains(&rat(n, d)) == Tri::False
}

fn expect_domain(r: BoundResult<Ball>, op: &str) -> Result<(), String> {
    match r {
        Err(BoundError::Domain { op: got, .. }) if got == op => Ok(()),
        other => Err(format!("want Domain {op}, got {other:?}")),
    }
}

fn expect_all_reals(r: BoundResult<Ball>, what: &str) -> Result<(), String> {
    match r {
        Ok(b) if !b.is_informative() => Ok(()),
        other => Err(format!("want all reals {what}, got {other:?}")),
    }
}

fn expect_exact(r: BoundResult<Ball>, n: i64, d: i64, what: &str) -> Result<(), String> {
    match r {
        Ok(b) if b.is_exact() && contains(&b, n, d) => Ok(()),
        other => Err(format!("want exact {n}/{d} {what}, got {other:?}")),
    }
}

/// `SIGN EXP MANT` (scripts/gen_dist_goldens.py): value = (-1)^SIGN * MANT * 2^(EXP - bitlen(MANT)).
fn gold_val(sign: &str, exp: &str, hex: &str) -> Result<ExactNum, String> {
    let e: i64 = exp.parse().map_err(|_| format!("bad exponent {exp:?}"))?;
    let first = hex
        .chars()
        .next()
        .ok_or("empty mantissa")?
        .to_digit(16)
        .ok_or("bad digit")?;
    if first == 0 {
        return if hex == "0" && sign == "0" && e == 0 {
            Ok(ExactNum::from(0i64))
        } else {
            Err(format!("non-canonical zero {sign} {exp} {hex}"))
        };
    }
    let len = i64::try_from(hex.len()).map_err(|_| "mantissa length")?;
    let top_bits = i64::from(32_u32.saturating_sub(first.leading_zeros()));
    let bitlen = len
        .checked_sub(1)
        .and_then(|v| v.checked_mul(4))
        .and_then(|v| v.checked_add(top_bits))
        .ok_or("mantissa length")?;
    let base = e.checked_sub(bitlen).ok_or("exponent")?;
    let mut acc = ExactNum::from(0i64);
    let bytes = hex.as_bytes();
    let mut shift = 0i64;
    for chunk_bytes in bytes.rchunks(16) {
        let chunk = std::str::from_utf8(chunk_bytes).map_err(|_| "utf8")?;
        let c = u64::from_str_radix(chunk, 16).map_err(|_| format!("bad hex {chunk:?}"))?;
        if c != 0 {
            let lz = i64::from(c.leading_zeros());
            let part = ExactNum::from_mag_parts(
                c.checked_shl(u32::try_from(lz).map_err(|_| "shift")?)
                    .ok_or("shift")?,
                base.checked_add(shift)
                    .and_then(|v| v.checked_add(64))
                    .and_then(|v| v.checked_sub(lz))
                    .ok_or("exponent")?,
                64,
            )
            .map_err(|e| format!("from_mag_parts: {e:?}"))?;
            acc = acc.add_full_prec(&part);
        }
        shift = shift.checked_add(64).ok_or("shift")?;
    }
    if sign == "0" {
        Ok(acc)
    } else if sign == "1" {
        Ok(ExactNum::from(0i64).sub_full_prec(&acc))
    } else {
        Err(format!("bad sign {sign:?}"))
    }
}

fn parse_rat(s: &str) -> Result<Option<(i64, i64)>, String> {
    if s == "-" {
        return Ok(None);
    }
    let (n, d) = s
        .split_once('/')
        .ok_or_else(|| format!("bad rational {s:?}"))?;
    Ok(Some((
        n.parse().map_err(|_| format!("bad numerator {s:?}"))?,
        d.parse().map_err(|_| format!("bad denominator {s:?}"))?,
    )))
}

fn arg(v: Option<(i64, i64)>) -> Result<Ball, String> {
    match v {
        Some((n, d)) => pt(n, d),
        None => pt(0, 1),
    }
}

fn count(v: Option<(i64, i64)>) -> Result<u64, String> {
    match v {
        Some((n, 1)) => u64::try_from(n).map_err(|_| format!("bad count {n}")),
        other => Err(format!("bad count {other:?}")),
    }
}

fn call(
    op: &str,
    x: Option<(i64, i64)>,
    a: Option<(i64, i64)>,
    b: Option<(i64, i64)>,
    c: Option<(i64, i64)>,
) -> Result<BoundResult<Ball>, String> {
    let (xb, ab, bb) = (arg(x)?, arg(a)?, arg(b)?);
    let p = PREC;
    let pol = strict();
    Ok(match op {
        "normal_pdf" => xb.normal_pdf(&ab, &bb, p, &pol),
        "gamma_pdf" => xb.gamma_pdf(&ab, &bb, p, &pol),
        "beta_pdf" => xb.beta_pdf(&ab, &bb, p, &pol),
        "chi_squared_pdf" => xb.chi_squared_pdf(&ab, p, &pol),
        "student_t_pdf" => xb.student_t_pdf(&ab, p, &pol),
        "exponential_pdf" => xb.exponential_pdf(&ab, p, &pol),
        "uniform_pdf" => xb.uniform_pdf(&ab, &bb, p, &pol),
        "f_pdf" => xb.f_pdf(&ab, &bb, p, &pol),
        "weibull_pdf" => xb.weibull_pdf(&ab, &bb, p, &pol),
        "lognormal_pdf" => xb.lognormal_pdf(&ab, &bb, p, &pol),
        "cauchy_pdf" => xb.cauchy_pdf(&ab, &bb, p, &pol),
        "laplace_pdf" => xb.laplace_pdf(&ab, &bb, p, &pol),
        "logistic_pdf" => xb.logistic_pdf(&ab, &bb, p, &pol),
        "pareto_pdf" => xb.pareto_pdf(&ab, &bb, p, &pol),
        "rayleigh_pdf" => xb.rayleigh_pdf(&ab, p, &pol),
        "poisson_pmf" => Ball::poisson_pmf(count(x)?, &ab, p, &pol),
        "binomial_pmf" => Ball::binomial_pmf(count(x)?, count(a)?, &bb, p, &pol),
        "geometric_pmf" => Ball::geometric_pmf(count(x)?, &ab, p, &pol),
        "negative_binomial_pmf" => Ball::negative_binomial_pmf(count(x)?, &ab, &bb, p, &pol),
        "hypergeometric_pmf" => {
            Ball::hypergeometric_pmf(count(x)?, count(a)?, count(b)?, count(c)?, p)
        }
        other => return Err(format!("unknown op {other:?}")),
    })
}

#[test]
fn gold_rows_contained_with_sane_radius() -> Result<(), String> {
    let root = std::env::var_os("CARGO_MANIFEST_DIR")
        .map(PathBuf::from)
        .ok_or("CARGO_MANIFEST_DIR")?;
    let path = root.join("tests/goldens/slices/dist/dist_rows.txt");
    let text = fs::read_to_string(&path).map_err(|e| format!("read {path:?}: {e}"))?;
    let mut rows = 0usize;
    for line in text.lines() {
        if line.starts_with('#') || line.is_empty() {
            continue;
        }
        rows = rows.checked_add(1).ok_or("row count")?;
        let f: Vec<&str> = line.split_whitespace().collect();
        let get = |i: usize| match f.get(i) {
            Some(s) => Ok(*s),
            None => Err(format!("short row {line:?}")),
        };
        let op = get(0)?;
        let want = gold_val(get(5)?, get(6)?, get(7)?)?;
        let got = call(
            op,
            parse_rat(get(1)?)?,
            parse_rat(get(2)?)?,
            parse_rat(get(3)?)?,
            parse_rat(get(4)?)?,
        )?
        .map_err(|e| format!("{op} row {line:?}: {e:?}"))?;
        if got.contains(&want) != Tri::True {
            return Err(format!(
                "{op} row {line:?}: enclosure {got:?} misses the mpmath value"
            ));
        }
        // Radius sanity at prec 128: composition of a handful of leaves, each with its
        // own guard width, stays far inside 2^-90 relative (absolute for a zero value).
        let sane = if got.rad().is_zero() {
            true
        } else if want.is_zero() {
            got.rad().exp().is_some_and(|e| e <= -90)
        } else {
            match (got.mid().exponent(), got.rad().exp()) {
                (Some(me), Some(re)) => me.checked_sub(90).is_some_and(|bound| re <= bound),
                _ => false,
            }
        };
        if !sane {
            return Err(format!(
                "{op} row {line:?}: radius of {got:?} is not sane at prec {PREC}"
            ));
        }
        if got.prec() != PREC {
            return Err(format!("{op} row {line:?}: prec not kept"));
        }
    }
    if rows != GOLD_ROWS {
        return Err(format!("gold rows {rows}, want {GOLD_ROWS}"));
    }
    Ok(())
}

#[test]
fn parameter_validation_and_policy() -> Result<(), String> {
    let sigma = ball(1, 2, 1, 2)?;
    expect_domain(
        pt(0, 1)?.normal_pdf(&pt(0, 1)?, &sigma, PREC, &strict()),
        "Ball::normal_pdf",
    )?;
    expect_all_reals(
        pt(0, 1)?.normal_pdf(&pt(0, 1)?, &sigma, PREC, &clip()),
        "normal sigma clip",
    )?;
    for pol in [strict(), clip()] {
        expect_domain(
            pt(0, 1)?.normal_pdf(&pt(0, 1)?, &pt(0, 1)?, PREC, &pol),
            "Ball::normal_pdf",
        )?;
        expect_domain(
            pt(1, 1)?.exponential_pdf(&pt(-1, 1)?, PREC, &pol),
            "Ball::exponential_pdf",
        )?;
        expect_domain(
            Ball::geometric_pmf(0, &pt(2, 1)?, PREC, &pol),
            "Ball::geometric_pmf",
        )?;
    }
    let prob = ball(1, 2, 1, 1)?;
    expect_domain(
        Ball::binomial_pmf(1, 2, &prob, PREC, &strict()),
        "Ball::binomial_pmf",
    )?;
    let clipped = Ball::binomial_pmf(1, 2, &prob, PREC, &clip())
        .map_err(|e| format!("binomial clip: {e:?}"))?;
    if !contains(&clipped, 1, 2) || clipped.gt(&pt(1, 1)?) == Tri::True {
        return Err(format!("binomial clip enclosure {clipped:?}"));
    }
    // prob over all of [0, 1]: the direct form overestimates past 1 and clip_unit
    // is what brings the hull back inside the unit interval.
    let wide = Ball::binomial_pmf(1, 2, &ball(1, 2, 1, 2)?, PREC, &strict())
        .map_err(|e| format!("binomial wide prob: {e:?}"))?;
    if !contains(&wide, 1, 2) || !excludes(&wide, 3, 2) {
        return Err(format!("binomial wide prob enclosure {wide:?}"));
    }
    expect_domain(
        Ball::binomial_pmf(5, 2, &pt(2, 1)?, PREC, &strict()),
        "Ball::binomial_pmf",
    )?;
    expect_exact(
        Ball::binomial_pmf(5, 2, &pt(1, 2)?, PREC, &strict()),
        0,
        1,
        "binomial k > n",
    )?;
    let lambda = ball(1, 2, 1, 1)?;
    expect_domain(
        Ball::poisson_pmf(0, &lambda, PREC, &strict()),
        "Ball::poisson_pmf",
    )?;
    let clipped =
        Ball::poisson_pmf(0, &lambda, PREC, &clip()).map_err(|e| format!("poisson clip: {e:?}"))?;
    if !contains(&clipped, 9, 10) || !contains(&clipped, 1, 4) || !excludes(&clipped, 2, 1) {
        return Err(format!("poisson clip enclosure {clipped:?}"));
    }
    let (a, b) = (ball(1, 2, 1, 2)?, ball(1, 1, 1, 2)?);
    expect_domain(
        pt(3, 4)?.uniform_pdf(&a, &b, PREC, &strict()),
        "Ball::uniform_pdf",
    )?;
    expect_all_reals(pt(3, 4)?.uniform_pdf(&a, &b, PREC, &clip()), "uniform clip")?;
    expect_exact(
        pt(5, 1)?.uniform_pdf(&a, &b, PREC, &clip()),
        0,
        1,
        "uniform outside clip",
    )?;
    expect_domain(
        pt(5, 1)?.uniform_pdf(&a, &b, PREC, &strict()),
        "Ball::uniform_pdf",
    )?;
    for pol in [strict(), clip()] {
        expect_domain(
            pt(1, 2)?.uniform_pdf(&pt(1, 1)?, &pt(1, 1)?, PREC, &pol),
            "Ball::uniform_pdf",
        )?;
    }
    expect_domain(
        Ball::hypergeometric_pmf(1, 2, 30, 20, PREC),
        "Ball::hypergeometric_pmf",
    )?;
    expect_exact(
        Ball::hypergeometric_pmf(6, 5, 10, 20, PREC),
        0,
        1,
        "hyper k above support",
    )?;
    expect_exact(
        Ball::hypergeometric_pmf(0, 18, 10, 20, PREC),
        0,
        1,
        "hyper k below support",
    )?;
    Ok(())
}

#[test]
fn support_straddles_and_singularities() -> Result<(), String> {
    for pol in [strict(), clip()] {
        let v = ball(0, 1, 1, 2)?
            .gamma_pdf(&pt(2, 1)?, &pt(1, 1)?, PREC, &pol)
            .map_err(|e| format!("gamma straddle: {e:?}"))?;
        if !excludes(&v, -1, 1) || !contains(&v, 303, 1000) || !excludes(&v, 1, 1) {
            return Err(format!("gamma straddle enclosure {v:?}"));
        }
        let v = ball(0, 1, 1, 2)?
            .gamma_pdf(&pt(3, 2)?, &pt(1, 1)?, PREC, &pol)
            .map_err(|e| format!("gamma alpha 3/2: {e:?}"))?;
        if !v.is_informative() || !excludes(&v, -1, 1) {
            return Err(format!("gamma alpha 3/2 enclosure {v:?}"));
        }
        expect_all_reals(
            ball(0, 1, 1, 2)?.gamma_pdf(&pt(1, 2)?, &pt(1, 1)?, PREC, &pol),
            "gamma singular",
        )?;
        expect_all_reals(
            pt(0, 1)?.beta_pdf(&pt(1, 2)?, &pt(2, 1)?, PREC, &pol),
            "beta singular at 0",
        )?;
        expect_all_reals(
            pt(1, 1)?.beta_pdf(&pt(2, 1)?, &pt(1, 2)?, PREC, &pol),
            "beta singular at 1",
        )?;
        let v = pt(1, 1)?
            .beta_pdf(&pt(2, 1)?, &pt(3, 2)?, PREC, &pol)
            .map_err(|e| format!("beta edge: {e:?}"))?;
        if !v.is_informative() || !excludes(&v, -1, 1) {
            return Err(format!("beta edge enclosure {v:?}"));
        }
        expect_all_reals(
            ball(0, 1, 1, 2)?.weibull_pdf(&pt(1, 2)?, &pt(1, 1)?, PREC, &pol),
            "weibull singular",
        )?;
        expect_all_reals(
            ball(0, 1, 1, 2)?.chi_squared_pdf(&pt(1, 1)?, PREC, &pol),
            "chi singular",
        )?;
        expect_all_reals(
            ball(0, 1, 1, 2)?.f_pdf(&pt(1, 1)?, &pt(5, 1)?, PREC, &pol),
            "f singular",
        )?;
    }
    expect_exact(
        pt(-1, 1)?.gamma_pdf(&pt(2, 1)?, &pt(1, 1)?, PREC, &strict()),
        0,
        1,
        "gamma below support",
    )?;
    expect_exact(
        pt(2, 1)?.beta_pdf(&pt(2, 1)?, &pt(2, 1)?, PREC, &strict()),
        0,
        1,
        "beta above support",
    )?;
    expect_exact(
        pt(-1, 1)?.lognormal_pdf(&pt(0, 1)?, &pt(1, 1)?, PREC, &strict()),
        0,
        1,
        "lognormal below",
    )?;
    expect_exact(
        pt(1, 2)?.pareto_pdf(&pt(1, 1)?, &pt(2, 1)?, PREC, &strict()),
        0,
        1,
        "pareto below xm",
    )?;
    let v = ball(0, 1, 1, 2)?
        .beta_pdf(&pt(2, 1)?, &pt(2, 1)?, PREC, &strict())
        .map_err(|e| format!("beta straddle: {e:?}"))?;
    if !excludes(&v, -1, 1) || !contains(&v, 7, 5) || !excludes(&v, 4, 1) {
        return Err(format!("beta straddle enclosure {v:?}"));
    }
    let v = ball(0, 1, 1, 1)?
        .exponential_pdf(&pt(1, 1)?, PREC, &strict())
        .map_err(|e| format!("exponential straddle: {e:?}"))?;
    if !excludes(&v, -1, 1) || !contains(&v, 9, 10) || !excludes(&v, 2, 1) {
        return Err(format!("exponential straddle enclosure {v:?}"));
    }
    let v = ball(0, 1, 1, 1)?
        .rayleigh_pdf(&pt(1, 1)?, PREC, &strict())
        .map_err(|e| format!("rayleigh straddle: {e:?}"))?;
    if !excludes(&v, -1, 1) || !contains(&v, 3, 5) {
        return Err(format!("rayleigh straddle enclosure {v:?}"));
    }
    let v = ball(0, 1, 1, 2)?
        .uniform_pdf(&pt(0, 1)?, &pt(1, 1)?, PREC, &strict())
        .map_err(|e| format!("uniform straddle: {e:?}"))?;
    if !excludes(&v, -1, 1) || !contains(&v, 1, 2) || !excludes(&v, 2, 1) {
        return Err(format!("uniform straddle enclosure {v:?}"));
    }
    let v = ball(0, 1, 1, 2)?
        .lognormal_pdf(&pt(0, 1)?, &pt(1, 1)?, PREC, &strict())
        .map_err(|e| format!("lognormal straddle: {e:?}"))?;
    if !excludes(&v, -1, 1) || !contains(&v, 1, 2) || !excludes(&v, 1, 1) {
        return Err(format!("lognormal straddle enclosure {v:?}"));
    }
    let v = ball(1, 1, 1, 2)?
        .pareto_pdf(&pt(1, 1)?, &pt(2, 1)?, PREC, &strict())
        .map_err(|e| format!("pareto straddle: {e:?}"))?;
    if !excludes(&v, -1, 1) || !contains(&v, 1, 1) || !excludes(&v, 3, 1) {
        return Err(format!("pareto straddle enclosure {v:?}"));
    }
    Ok(())
}

#[test]
fn degenerate_masses_and_unit_hull() -> Result<(), String> {
    expect_exact(
        Ball::geometric_pmf(3, &pt(0, 1)?, PREC, &strict()),
        0,
        1,
        "geometric prob 0",
    )?;
    expect_exact(
        Ball::geometric_pmf(0, &pt(1, 1)?, PREC, &strict()),
        1,
        1,
        "geometric prob 1 k 0",
    )?;
    expect_exact(
        Ball::geometric_pmf(2, &pt(1, 1)?, PREC, &strict()),
        0,
        1,
        "geometric prob 1 k 2",
    )?;
    expect_exact(
        Ball::negative_binomial_pmf(0, &pt(2, 1)?, &pt(1, 1)?, PREC, &strict()),
        1,
        1,
        "nb prob 1 k 0",
    )?;
    expect_exact(
        Ball::negative_binomial_pmf(3, &pt(2, 1)?, &pt(0, 1)?, PREC, &strict()),
        0,
        1,
        "nb prob 0",
    )?;
    let prob = ball(1, 4, 1, 4)?;
    let v = Ball::negative_binomial_pmf(1, &pt(2, 1)?, &prob, PREC, &strict())
        .map_err(|e| format!("nb unit hull: {e:?}"))?;
    if !excludes(&v, -1, 1) || !excludes(&v, 2, 1) {
        return Err(format!("nb unit hull {v:?}"));
    }
    let r = ball(1, 2, 1, 2)?;
    expect_domain(
        Ball::negative_binomial_pmf(1, &r, &pt(1, 2)?, PREC, &strict()),
        "Ball::negative_binomial_pmf",
    )?;
    let v = Ball::negative_binomial_pmf(1, &r, &pt(1, 2)?, PREC, &clip())
        .map_err(|e| format!("nb r clip: {e:?}"))?;
    if !excludes(&v, -1, 1) || !excludes(&v, 2, 1) {
        return Err(format!("nb r clip unit hull {v:?}"));
    }
    Ok(())
}

#[test]
fn enclosure_over_ball_inputs() -> Result<(), String> {
    let v = ball(1, 8, 1, 8)?
        .normal_pdf(&pt(0, 1)?, &pt(1, 1)?, PREC, &strict())
        .map_err(|e| format!("normal x ball: {e:?}"))?;
    if !contains(&v, 3989, 10000) || !contains(&v, 3867, 10000) || v.is_exact() {
        return Err(format!("normal x ball enclosure {v:?}"));
    }
    let v = pt(0, 1)?
        .normal_pdf(&pt(0, 1)?, &ball(1, 1, 1, 4)?, PREC, &strict())
        .map_err(|e| format!("normal sigma ball: {e:?}"))?;
    if !contains(&v, 39, 100) || !contains(&v, 32, 100) {
        return Err(format!("normal sigma ball enclosure {v:?}"));
    }
    let v = pt(0, 1)?
        .cauchy_pdf(&pt(0, 1)?, &pt(1, 1)?, PREC, &strict())
        .map_err(|e| format!("cauchy point: {e:?}"))?;
    if !excludes(&v, 318, 1000)
        || !excludes(&v, 319, 1000)
        || v.rad().exp().is_none_or(|e| e > -100)
    {
        return Err(format!("cauchy point enclosure {v:?}"));
    }
    let v = pt(0, 1)?
        .logistic_pdf(&pt(0, 1)?, &pt(1, 1)?, PREC, &strict())
        .map_err(|e| format!("logistic point: {e:?}"))?;
    if !contains(&v, 1, 4) {
        return Err(format!("logistic point enclosure {v:?}"));
    }
    let v = pt(0, 1)?
        .laplace_pdf(&pt(0, 1)?, &pt(1, 1)?, PREC, &strict())
        .map_err(|e| format!("laplace point: {e:?}"))?;
    if !contains(&v, 1, 2) {
        return Err(format!("laplace point enclosure {v:?}"));
    }
    let v = pt(0, 1)?
        .student_t_pdf(&pt(1, 1)?, PREC, &strict())
        .map_err(|e| format!("student point: {e:?}"))?;
    if !excludes(&v, 318, 1000)
        || !excludes(&v, 319, 1000)
        || v.rad().exp().is_none_or(|e| e > -100)
    {
        return Err(format!("student point enclosure {v:?}"));
    }
    let r64 = pt(1, 2)?
        .normal_pdf(&pt(0, 1)?, &pt(1, 1)?, 64, &strict())
        .map_err(|e| format!("normal prec 64: {e:?}"))?;
    let r256 = pt(1, 2)?
        .normal_pdf(&pt(0, 1)?, &pt(1, 1)?, 256, &strict())
        .map_err(|e| format!("normal prec 256: {e:?}"))?;
    match (r64.rad().exp(), r256.rad().exp()) {
        (Some(a), Some(b)) if b < a => Ok(()),
        other => Err(format!("radius does not shrink: {other:?}")),
    }
}

#[test]
fn precision_ceiling_and_invalid_prec() -> Result<(), String> {
    for bad in [0, MAX_PRECISION.checked_add(1).ok_or("prec")?] {
        match pt(0, 1)?.normal_pdf(&pt(0, 1)?, &pt(1, 1)?, bad, &strict()) {
            Err(BoundError::InvalidArgument {
                op: "Ball::normal_pdf",
                ..
            }) => {}
            other => return Err(format!("normal prec {bad}: {other:?}")),
        }
        match Ball::hypergeometric_pmf(1, 2, 3, 10, bad) {
            Err(BoundError::InvalidArgument {
                op: "Ball::hypergeometric_pmf",
                ..
            }) => {}
            other => return Err(format!("hyper prec {bad}: {other:?}")),
        }
    }
    for prec in [MAX_PRECISION, MAX_PRECISION.checked_sub(63).ok_or("prec")?] {
        match pt(1, 1)?.gamma_pdf(&pt(2, 1)?, &pt(1, 1)?, prec, &strict()) {
            Err(BoundError::Resource {
                op: "Ball::gamma_pdf",
                ..
            }) => {}
            other => return Err(format!("gamma ceiling {prec}: {other:?}")),
        }
        match Ball::hypergeometric_pmf(1, 2, 3, 10, prec) {
            Err(BoundError::Resource {
                op: "Ball::hypergeometric_pmf",
                ..
            }) => {}
            other => return Err(format!("hyper ceiling {prec}: {other:?}")),
        }
    }
    let v = pt(1, 2)?
        .uniform_pdf(&pt(0, 1)?, &pt(1, 1)?, MAX_PRECISION, &strict())
        .map_err(|e| format!("uniform ceiling: {e:?}"))?;
    if !contains(&v, 1, 1) {
        return Err(format!("uniform ceiling enclosure {v:?}"));
    }
    let v = Ball::geometric_pmf(3, &pt(1, 2)?, MAX_PRECISION, &strict())
        .map_err(|e| format!("geometric ceiling: {e:?}"))?;
    if !contains(&v, 1, 16) {
        return Err(format!("geometric ceiling enclosure {v:?}"));
    }
    Ok(())
}
