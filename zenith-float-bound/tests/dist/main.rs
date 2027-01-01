//! Ball distribution pdf/pmf/CDF/quantile/multivariate rows (`src/dist.rs`, slices (a)/(b)/(c)/(d)).
//! Oracle: tests/goldens/slices/dist/dist_rows.txt (scripts/gen_dist_goldens.py:
//! mpmath at 80 digits from the definitions, exact dyadic inputs, 256-bit values),
//! plus hand rows for parameter validation, support straddles, singularities, CDF
//! degenerate masses, quantile `q` ends and ball-input ranges, and the precision ceiling.
//! COVERS: Ball::normal_pdf, Ball::gamma_pdf, Ball::beta_pdf, Ball::chi_squared_pdf, Ball::student_t_pdf, Ball::exponential_pdf, Ball::uniform_pdf, Ball::f_pdf, Ball::weibull_pdf, Ball::lognormal_pdf, Ball::cauchy_pdf, Ball::laplace_pdf, Ball::logistic_pdf, Ball::pareto_pdf, Ball::rayleigh_pdf, Ball::poisson_pmf, Ball::binomial_pmf, Ball::geometric_pmf, Ball::negative_binomial_pmf, Ball::hypergeometric_pmf, Ball::gammainc, Ball::gammainc_upper, Ball::betainc, Ball::normal_cdf, Ball::gamma_cdf, Ball::beta_cdf, Ball::chi_squared_cdf, Ball::student_t_cdf, Ball::exponential_cdf, Ball::uniform_cdf, Ball::f_cdf, Ball::weibull_cdf, Ball::lognormal_cdf, Ball::cauchy_cdf, Ball::laplace_cdf, Ball::logistic_cdf, Ball::pareto_cdf, Ball::rayleigh_cdf, Ball::poisson_cdf, Ball::binomial_cdf, Ball::geometric_cdf, Ball::negative_binomial_cdf, Ball::hypergeometric_cdf, Ball::normal_quantile, Ball::gamma_quantile, Ball::beta_quantile, Ball::chi_squared_quantile, Ball::student_t_quantile, Ball::exponential_quantile, Ball::uniform_quantile, Ball::f_quantile, Ball::weibull_quantile, Ball::lognormal_quantile, Ball::cauchy_quantile, Ball::laplace_quantile, Ball::logistic_quantile, Ball::pareto_quantile, Ball::rayleigh_quantile, Ball::poisson_quantile, Ball::binomial_quantile, Ball::geometric_quantile, Ball::negative_binomial_quantile, Ball::hypergeometric_quantile, BallVec::multivariate_normal_pdf, BallVec::multivariate_normal_log_pdf, BallVec::dirichlet_pdf, BallVec::dirichlet_log_pdf, BallMat::wishart_pdf, BallMat::wishart_log_pdf

use std::fs;
use std::path::PathBuf;

use zenith_float_bound::array::{BallMat, BallVec};
use zenith_float_bound::ball::Ball;
use zenith_float_bound::enclosure::Enclosure;
use zenith_float_bound::error::{BoundError, BoundResult};
use zenith_float_bound::mag::Mag;
use zenith_float_bound::policy::DomainPolicy;
use zenith_float_bound::tri::Tri;
use zenith_float_bound::MAX_PRECISION;
use zenith_float_num::{ExactNum, RoundingMode};

const PREC: usize = 128;
const GOLD_ROWS: usize = 288;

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
        "gammainc" => xb.gammainc(&ab, p, &pol),
        "gammainc_upper" => xb.gammainc_upper(&ab, p, &pol),
        "betainc" => xb.betainc(&ab, &bb, p, &pol),
        "normal_cdf" => xb.normal_cdf(&ab, &bb, p, &pol),
        "gamma_cdf" => xb.gamma_cdf(&ab, &bb, p, &pol),
        "beta_cdf" => xb.beta_cdf(&ab, &bb, p, &pol),
        "chi_squared_cdf" => xb.chi_squared_cdf(&ab, p, &pol),
        "student_t_cdf" => xb.student_t_cdf(&ab, p, &pol),
        "exponential_cdf" => xb.exponential_cdf(&ab, p, &pol),
        "uniform_cdf" => xb.uniform_cdf(&ab, &bb, p, &pol),
        "f_cdf" => xb.f_cdf(&ab, &bb, p, &pol),
        "weibull_cdf" => xb.weibull_cdf(&ab, &bb, p, &pol),
        "lognormal_cdf" => xb.lognormal_cdf(&ab, &bb, p, &pol),
        "cauchy_cdf" => xb.cauchy_cdf(&ab, &bb, p, &pol),
        "laplace_cdf" => xb.laplace_cdf(&ab, &bb, p, &pol),
        "logistic_cdf" => xb.logistic_cdf(&ab, &bb, p, &pol),
        "pareto_cdf" => xb.pareto_cdf(&ab, &bb, p, &pol),
        "rayleigh_cdf" => xb.rayleigh_cdf(&ab, p, &pol),
        "poisson_cdf" => Ball::poisson_cdf(count(x)?, &ab, p, &pol),
        "binomial_cdf" => Ball::binomial_cdf(count(x)?, count(a)?, &bb, p, &pol),
        "geometric_cdf" => Ball::geometric_cdf(count(x)?, &ab, p, &pol),
        "negative_binomial_cdf" => Ball::negative_binomial_cdf(count(x)?, &ab, &bb, p, &pol),
        "hypergeometric_cdf" => {
            Ball::hypergeometric_cdf(count(x)?, count(a)?, count(b)?, count(c)?, p)
        }
        "normal_quantile" => xb.normal_quantile(&ab, &bb, p, &pol),
        "gamma_quantile" => xb.gamma_quantile(&ab, &bb, p, &pol),
        "beta_quantile" => xb.beta_quantile(&ab, &bb, p, &pol),
        "chi_squared_quantile" => xb.chi_squared_quantile(&ab, p, &pol),
        "student_t_quantile" => xb.student_t_quantile(&ab, p, &pol),
        "exponential_quantile" => xb.exponential_quantile(&ab, p, &pol),
        "uniform_quantile" => xb.uniform_quantile(&ab, &bb, p, &pol),
        "f_quantile" => xb.f_quantile(&ab, &bb, p, &pol),
        "weibull_quantile" => xb.weibull_quantile(&ab, &bb, p, &pol),
        "lognormal_quantile" => xb.lognormal_quantile(&ab, &bb, p, &pol),
        "cauchy_quantile" => xb.cauchy_quantile(&ab, &bb, p, &pol),
        "laplace_quantile" => xb.laplace_quantile(&ab, &bb, p, &pol),
        "logistic_quantile" => xb.logistic_quantile(&ab, &bb, p, &pol),
        "pareto_quantile" => xb.pareto_quantile(&ab, &bb, p, &pol),
        "rayleigh_quantile" => xb.rayleigh_quantile(&ab, p, &pol),
        "poisson_quantile" => xb.poisson_quantile(&ab, p, &pol),
        "binomial_quantile" => xb.binomial_quantile(count(a)?, &bb, p, &pol),
        "geometric_quantile" => xb.geometric_quantile(&ab, p, &pol),
        "negative_binomial_quantile" => xb.negative_binomial_quantile(&ab, &bb, p, &pol),
        "hypergeometric_quantile" => {
            xb.hypergeometric_quantile(count(a)?, count(b)?, count(c)?, p, &pol)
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
        let mv = matches!(
            op,
            "multivariate_normal_pdf"
                | "multivariate_normal_log_pdf"
                | "dirichlet_pdf"
                | "dirichlet_log_pdf"
                | "wishart_pdf"
                | "wishart_log_pdf"
        );
        let (want, got) = if mv {
            let tail = f.len().checked_sub(3).ok_or("short mv row")?;
            let want = gold_val(get(tail)?, get(tail + 1)?, get(tail + 2)?)?;
            let mut vals: Vec<(i64, i64)> = Vec::new();
            for field in f.get(1..tail).ok_or("mv fields")? {
                vals.push(parse_rat(field)?.ok_or("mv rational")?);
            }
            let got = call_mv(op, &vals)?.map_err(|e| format!("{op} row {line:?}: {e:?}"))?;
            (want, got)
        } else {
            let want = gold_val(get(5)?, get(6)?, get(7)?)?;
            let got = call(
                op,
                parse_rat(get(1)?)?,
                parse_rat(get(2)?)?,
                parse_rat(get(3)?)?,
                parse_rat(get(4)?)?,
            )?
            .map_err(|e| format!("{op} row {line:?}: {e:?}"))?;
            (want, got)
        };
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

fn expect_unit_hull(r: BoundResult<Ball>, what: &str) -> Result<(), String> {
    match r {
        Ok(b)
            if contains(&b, 0, 1)
                && contains(&b, 1, 1)
                && excludes(&b, -1, 1)
                && excludes(&b, 2, 1) =>
        {
            Ok(())
        }
        other => Err(format!("want unit hull {what}, got {other:?}")),
    }
}

#[test]
fn cdf_parameter_validation_and_policy() -> Result<(), String> {
    let sigma = ball(1, 2, 1, 2)?;
    expect_domain(
        pt(0, 1)?.normal_cdf(&pt(0, 1)?, &sigma, PREC, &strict()),
        "Ball::normal_cdf",
    )?;
    expect_unit_hull(
        pt(0, 1)?.normal_cdf(&pt(0, 1)?, &sigma, PREC, &clip()),
        "normal sigma clip",
    )?;
    for pol in [strict(), clip()] {
        expect_domain(
            pt(0, 1)?.normal_cdf(&pt(0, 1)?, &pt(0, 1)?, PREC, &pol),
            "Ball::normal_cdf",
        )?;
        expect_domain(
            pt(1, 1)?.gamma_cdf(&pt(-1, 1)?, &pt(1, 1)?, PREC, &pol),
            "Ball::gamma_cdf",
        )?;
        expect_domain(
            Ball::geometric_cdf(0, &pt(2, 1)?, PREC, &pol),
            "Ball::geometric_cdf",
        )?;
        expect_domain(
            pt(1, 1)?.gammainc(&pt(-1, 1)?, PREC, &pol),
            "Ball::gammainc",
        )?;
        expect_domain(pt(0, 1)?.gammainc(&pt(1, 1)?, PREC, &pol), "Ball::gammainc")?;
        expect_domain(
            pt(1, 1)?.betainc(&pt(1, 1)?, &pt(2, 1)?, PREC, &pol),
            "Ball::betainc",
        )?;
    }
    let prob = ball(1, 2, 1, 1)?;
    expect_domain(
        Ball::binomial_cdf(1, 2, &prob, PREC, &strict()),
        "Ball::binomial_cdf",
    )?;
    let clipped = Ball::binomial_cdf(1, 2, &prob, PREC, &clip())
        .map_err(|e| format!("binomial cdf clip: {e:?}"))?;
    if !contains(&clipped, 3, 4) || !excludes(&clipped, 2, 1) {
        return Err(format!("binomial cdf clip enclosure {clipped:?}"));
    }
    let lambda = ball(1, 2, 1, 1)?;
    expect_domain(
        Ball::poisson_cdf(0, &lambda, PREC, &strict()),
        "Ball::poisson_cdf",
    )?;
    let clipped = Ball::poisson_cdf(0, &lambda, PREC, &clip())
        .map_err(|e| format!("poisson cdf clip: {e:?}"))?;
    if !contains(&clipped, 1, 1) || !contains(&clipped, 1, 4) || !excludes(&clipped, 2, 1) {
        return Err(format!("poisson cdf clip enclosure {clipped:?}"));
    }
    let (a, b) = (ball(1, 2, 1, 2)?, ball(1, 1, 1, 2)?);
    expect_domain(
        pt(3, 4)?.uniform_cdf(&a, &b, PREC, &strict()),
        "Ball::uniform_cdf",
    )?;
    expect_unit_hull(
        pt(3, 4)?.uniform_cdf(&a, &b, PREC, &clip()),
        "uniform cdf clip",
    )?;
    expect_exact(
        pt(-1, 1)?.uniform_cdf(&a, &b, PREC, &clip()),
        0,
        1,
        "uniform cdf below clip",
    )?;
    expect_exact(
        pt(5, 1)?.uniform_cdf(&a, &b, PREC, &clip()),
        1,
        1,
        "uniform cdf above clip",
    )?;
    expect_domain(
        pt(5, 1)?.uniform_cdf(&a, &b, PREC, &strict()),
        "Ball::uniform_cdf",
    )?;
    expect_domain(
        Ball::hypergeometric_cdf(1, 2, 30, 20, PREC),
        "Ball::hypergeometric_cdf",
    )?;
    expect_exact(
        Ball::hypergeometric_cdf(6, 5, 10, 20, PREC),
        1,
        1,
        "hyper cdf above support",
    )?;
    expect_exact(
        Ball::hypergeometric_cdf(0, 18, 10, 20, PREC),
        0,
        1,
        "hyper cdf below support",
    )?;
    match Ball::hypergeometric_cdf(500000, 1000000, 1000000, 2000000, PREC) {
        Err(BoundError::Resource {
            op: "Ball::hypergeometric_cdf",
            ..
        }) => Ok(()),
        other => Err(format!("hyper cdf term cap: {other:?}")),
    }
}

#[test]
fn cdf_support_straddles_and_degenerate() -> Result<(), String> {
    for pol in [strict(), clip()] {
        let v = ball(0, 1, 1, 2)?
            .gamma_cdf(&pt(2, 1)?, &pt(1, 1)?, PREC, &pol)
            .map_err(|e| format!("gamma cdf straddle: {e:?}"))?;
        if !excludes(&v, -1, 1) || !contains(&v, 9, 100) || !excludes(&v, 1, 2) {
            return Err(format!("gamma cdf straddle enclosure {v:?}"));
        }
        let v = ball(1, 1, 1, 1)?
            .beta_cdf(&pt(2, 1)?, &pt(2, 1)?, PREC, &pol)
            .map_err(|e| format!("beta cdf straddle: {e:?}"))?;
        if !contains(&v, 1, 1) || !contains(&v, 1, 2) || !excludes(&v, 2, 1) {
            return Err(format!("beta cdf straddle enclosure {v:?}"));
        }
        let v = ball(0, 1, 1, 2)?
            .lognormal_cdf(&pt(0, 1)?, &pt(1, 1)?, PREC, &pol)
            .map_err(|e| format!("lognormal cdf straddle: {e:?}"))?;
        if !contains(&v, 0, 1) || !contains(&v, 1, 5) || !excludes(&v, 1, 1) {
            return Err(format!("lognormal cdf straddle enclosure {v:?}"));
        }
        let v = ball(1, 1, 1, 2)?
            .pareto_cdf(&pt(1, 1)?, &pt(2, 1)?, PREC, &pol)
            .map_err(|e| format!("pareto cdf straddle: {e:?}"))?;
        if !contains(&v, 0, 1) || !contains(&v, 1, 2) || !excludes(&v, 2, 1) || !excludes(&v, -1, 1)
        {
            return Err(format!("pareto cdf straddle enclosure {v:?}"));
        }
        let v = ball(0, 1, 1, 1)?
            .student_t_cdf(&pt(5, 1)?, PREC, &pol)
            .map_err(|e| format!("student cdf straddle: {e:?}"))?;
        if !contains(&v, 1, 2) || !contains(&v, 4, 5) || !contains(&v, 1, 5) || !excludes(&v, 1, 1)
        {
            return Err(format!("student cdf straddle enclosure {v:?}"));
        }
        let v = ball(0, 1, 1, 1)?
            .laplace_cdf(&pt(0, 1)?, &pt(1, 1)?, PREC, &pol)
            .map_err(|e| format!("laplace cdf straddle: {e:?}"))?;
        if !contains(&v, 1, 2) || !contains(&v, 4, 5) || !excludes(&v, 11, 10) {
            return Err(format!("laplace cdf straddle enclosure {v:?}"));
        }
    }
    expect_exact(
        pt(-1, 1)?.gamma_cdf(&pt(2, 1)?, &pt(1, 1)?, PREC, &strict()),
        0,
        1,
        "gamma cdf below",
    )?;
    expect_exact(
        pt(2, 1)?.beta_cdf(&pt(2, 1)?, &pt(2, 1)?, PREC, &strict()),
        1,
        1,
        "beta cdf above",
    )?;
    expect_exact(
        pt(0, 1)?.lognormal_cdf(&pt(0, 1)?, &pt(1, 1)?, PREC, &strict()),
        0,
        1,
        "lognormal cdf at 0",
    )?;
    expect_exact(
        pt(1, 2)?.pareto_cdf(&pt(1, 1)?, &pt(2, 1)?, PREC, &strict()),
        0,
        1,
        "pareto cdf below xm",
    )?;
    expect_exact(
        Ball::poisson_cdf(0, &pt(0, 1)?, PREC, &strict()),
        1,
        1,
        "poisson cdf lambda 0",
    )?;
    expect_exact(
        Ball::binomial_cdf(5, 5, &pt(1, 2)?, PREC, &strict()),
        1,
        1,
        "binomial cdf k = n",
    )?;
    expect_exact(
        Ball::binomial_cdf(9, 5, &pt(1, 2)?, PREC, &strict()),
        1,
        1,
        "binomial cdf k > n",
    )?;
    expect_exact(
        Ball::geometric_cdf(3, &pt(0, 1)?, PREC, &strict()),
        0,
        1,
        "geometric cdf prob 0",
    )?;
    expect_exact(
        Ball::geometric_cdf(3, &pt(1, 1)?, PREC, &strict()),
        1,
        1,
        "geometric cdf prob 1",
    )?;
    expect_unit_hull(
        Ball::geometric_cdf(u64::MAX, &pt(1, 2)?, PREC, &strict()),
        "geometric cdf k max",
    )?;
    expect_exact(
        Ball::negative_binomial_cdf(3, &pt(2, 1)?, &pt(0, 1)?, PREC, &strict()),
        0,
        1,
        "nb cdf prob 0",
    )?;
    expect_exact(
        Ball::negative_binomial_cdf(3, &pt(2, 1)?, &pt(1, 1)?, PREC, &strict()),
        1,
        1,
        "nb cdf prob 1",
    )?;
    let r = ball(1, 2, 1, 2)?;
    expect_domain(
        Ball::negative_binomial_cdf(1, &r, &pt(1, 2)?, PREC, &strict()),
        "Ball::negative_binomial_cdf",
    )?;
    expect_unit_hull(
        Ball::negative_binomial_cdf(1, &r, &pt(1, 2)?, PREC, &clip()),
        "nb cdf r clip",
    )?;
    Ok(())
}

#[test]
fn substrate_rows() -> Result<(), String> {
    expect_exact(
        pt(2, 1)?.gammainc(&pt(0, 1)?, PREC, &strict()),
        0,
        1,
        "gammainc x 0",
    )?;
    let v = pt(1, 1)?
        .gammainc_upper(&pt(0, 1)?, PREC, &strict())
        .map_err(|e| format!("gammainc_upper x 0: {e:?}"))?;
    if !contains(&v, 1, 1) || !(v.rad().is_zero() || v.rad().exp().is_some_and(|e| e <= -100)) {
        return Err(format!("gammainc_upper x 0 enclosure {v:?}"));
    }
    // Wide shape ball: P is decreasing in the shape, so the corner enclosure
    // of I_x / P over a in [1, 3] must contain both endpoint values.
    let a = ball(2, 1, 1, 1)?;
    let v = a
        .betainc(&pt(2, 1)?, &pt(1, 2)?, PREC, &strict())
        .map_err(|e| format!("betainc wide a: {e:?}"))?;
    if !contains(&v, 3, 4) || !contains(&v, 5, 16) || !excludes(&v, 1, 1) {
        return Err(format!("betainc wide a enclosure {v:?}"));
    }
    let s = ball(1, 2, 1, 2)?;
    expect_domain(s.gammainc(&pt(1, 1)?, PREC, &strict()), "Ball::gammainc")?;
    expect_all_reals(s.gammainc(&pt(1, 1)?, PREC, &clip()), "gammainc shape clip")?;
    expect_exact(
        s.gammainc(&pt(0, 1)?, PREC, &clip()),
        0,
        1,
        "gammainc shape clip x 0",
    )?;
    expect_unit_hull(
        s.betainc(&pt(2, 1)?, &pt(1, 2)?, PREC, &clip()),
        "betainc shape clip",
    )?;
    expect_exact(
        pt(2, 1)?.betainc(&pt(3, 1)?, &pt(0, 1)?, PREC, &strict()),
        0,
        1,
        "betainc x 0",
    )?;
    expect_exact(
        pt(2, 1)?.betainc(&pt(3, 1)?, &pt(1, 1)?, PREC, &strict()),
        1,
        1,
        "betainc x 1",
    )?;
    let wide_x = ball(1, 2, 1, 2)?;
    let v = pt(2, 1)?
        .betainc(&pt(2, 1)?, &wide_x, PREC, &strict())
        .map_err(|e| format!("betainc wide x: {e:?}"))?;
    if !contains(&v, 1, 2) || !contains(&v, 0, 1) || !contains(&v, 1, 1) {
        return Err(format!("betainc wide x enclosure {v:?}"));
    }
    let x = ball(1, 2, 1, 1)?;
    expect_domain(
        pt(2, 1)?.betainc(&pt(2, 1)?, &x, PREC, &strict()),
        "Ball::betainc",
    )?;
    let v = pt(2, 1)?
        .betainc(&pt(2, 1)?, &x, PREC, &clip())
        .map_err(|e| format!("betainc x clip: {e:?}"))?;
    if !contains(&v, 1, 1) || !contains(&v, 0, 1) || !excludes(&v, 2, 1) {
        return Err(format!("betainc x clip enclosure {v:?}"));
    }
    Ok(())
}

#[test]
fn cdf_enclosure_over_ball_inputs() -> Result<(), String> {
    let v = pt(1, 1)?
        .gamma_cdf(&ball(2, 1, 1, 1)?, &pt(1, 1)?, PREC, &strict())
        .map_err(|e| format!("gamma cdf wide alpha: {e:?}"))?;
    if !contains(&v, 63, 100) || !contains(&v, 9, 100) || !excludes(&v, 1, 1) {
        return Err(format!("gamma cdf wide alpha enclosure {v:?}"));
    }
    let v = ball(1, 1, 1, 2)?
        .beta_cdf(&pt(2, 1)?, &pt(2, 1)?, PREC, &strict())
        .map_err(|e| format!("beta cdf above straddle: {e:?}"))?;
    if !contains(&v, 1, 1) || !excludes(&v, 1, 4) {
        return Err(format!("beta cdf above straddle enclosure {v:?}"));
    }
    let v = ball(0, 1, 1, 1)?
        .normal_cdf(&pt(0, 1)?, &pt(1, 1)?, PREC, &strict())
        .map_err(|e| format!("normal cdf x ball: {e:?}"))?;
    if !contains(&v, 84, 100) || !contains(&v, 16, 100) || v.is_exact() {
        return Err(format!("normal cdf x ball enclosure {v:?}"));
    }
    let v = pt(0, 1)?
        .student_t_cdf(&pt(5, 1)?, PREC, &strict())
        .map_err(|e| format!("student cdf at 0: {e:?}"))?;
    if !contains(&v, 1, 2) || !(v.rad().is_zero() || v.rad().exp().is_some_and(|e| e <= -100)) {
        return Err(format!("student cdf at 0 enclosure {v:?}"));
    }
    let v = pt(0, 1)?
        .cauchy_cdf(&pt(0, 1)?, &pt(1, 1)?, PREC, &strict())
        .map_err(|e| format!("cauchy cdf at 0: {e:?}"))?;
    if !contains(&v, 1, 2) || !(v.rad().is_zero() || v.rad().exp().is_some_and(|e| e <= -100)) {
        return Err(format!("cauchy cdf at 0 enclosure {v:?}"));
    }
    let r64 = pt(1, 2)?
        .normal_cdf(&pt(0, 1)?, &pt(1, 1)?, 64, &strict())
        .map_err(|e| format!("normal cdf prec 64: {e:?}"))?;
    let r256 = pt(1, 2)?
        .normal_cdf(&pt(0, 1)?, &pt(1, 1)?, 256, &strict())
        .map_err(|e| format!("normal cdf prec 256: {e:?}"))?;
    match (r64.rad().exp(), r256.rad().exp()) {
        (Some(a), Some(b)) if b < a => Ok(()),
        other => Err(format!("cdf radius does not shrink: {other:?}")),
    }
}

#[test]
fn cdf_precision_ceiling_and_invalid_prec() -> Result<(), String> {
    for bad in [0, MAX_PRECISION.checked_add(1).ok_or("prec")?] {
        match pt(0, 1)?.normal_cdf(&pt(0, 1)?, &pt(1, 1)?, bad, &strict()) {
            Err(BoundError::InvalidArgument {
                op: "Ball::normal_cdf",
                ..
            }) => {}
            other => return Err(format!("normal cdf prec {bad}: {other:?}")),
        }
        match Ball::hypergeometric_cdf(1, 2, 3, 10, bad) {
            Err(BoundError::InvalidArgument {
                op: "Ball::hypergeometric_cdf",
                ..
            }) => {}
            other => return Err(format!("hyper cdf prec {bad}: {other:?}")),
        }
    }
    for prec in [MAX_PRECISION, MAX_PRECISION.checked_sub(63).ok_or("prec")?] {
        match pt(1, 1)?.gamma_cdf(&pt(2, 1)?, &pt(1, 1)?, prec, &strict()) {
            Err(BoundError::Resource {
                op: "Ball::gamma_cdf",
                ..
            }) => {}
            other => return Err(format!("gamma cdf ceiling {prec}: {other:?}")),
        }
        match pt(2, 1)?.gammainc(&pt(1, 1)?, prec, &strict()) {
            Err(BoundError::Resource {
                op: "Ball::gammainc",
                ..
            }) => {}
            other => return Err(format!("gammainc ceiling {prec}: {other:?}")),
        }
        match Ball::hypergeometric_cdf(1, 2, 3, 10, prec) {
            Err(BoundError::Resource {
                op: "Ball::hypergeometric_cdf",
                ..
            }) => {}
            other => return Err(format!("hyper cdf ceiling {prec}: {other:?}")),
        }
    }
    let v = pt(1, 2)?
        .uniform_cdf(&pt(0, 1)?, &pt(1, 1)?, MAX_PRECISION, &strict())
        .map_err(|e| format!("uniform cdf ceiling: {e:?}"))?;
    if !contains(&v, 1, 2) {
        return Err(format!("uniform cdf ceiling enclosure {v:?}"));
    }
    let v = Ball::geometric_cdf(3, &pt(1, 2)?, 4096, &strict())
        .map_err(|e| format!("geometric cdf ceiling: {e:?}"))?;
    if !contains(&v, 15, 16) {
        return Err(format!("geometric cdf ceiling enclosure {v:?}"));
    }
    Ok(())
}

fn rad_tiny(v: &Ball) -> bool {
    v.rad().exp().is_some_and(|e| e <= -100)
}

#[test]
fn cdf_formula_spot_rows() -> Result<(), String> {
    let v = pt(2, 1)?
        .chi_squared_cdf(&pt(2, 1)?, PREC, &strict())
        .map_err(|e| format!("chi cdf spot: {e:?}"))?;
    if !excludes(&v, 63, 100) || !excludes(&v, 64, 100) || !rad_tiny(&v) {
        return Err(format!("chi cdf spot enclosure {v:?}"));
    }
    let v = pt(1, 1)?
        .exponential_cdf(&pt(1, 1)?, PREC, &strict())
        .map_err(|e| format!("exponential cdf spot: {e:?}"))?;
    if !excludes(&v, 63, 100) || !excludes(&v, 64, 100) || !rad_tiny(&v) {
        return Err(format!("exponential cdf spot enclosure {v:?}"));
    }
    let v = pt(1, 1)?
        .f_cdf(&pt(2, 1)?, &pt(2, 1)?, PREC, &strict())
        .map_err(|e| format!("f cdf spot: {e:?}"))?;
    if !contains(&v, 1, 2) || !excludes(&v, 1, 1) {
        return Err(format!("f cdf spot enclosure {v:?}"));
    }
    let v = pt(0, 1)?
        .logistic_cdf(&pt(0, 1)?, &pt(1, 1)?, PREC, &strict())
        .map_err(|e| format!("logistic cdf spot: {e:?}"))?;
    if !contains(&v, 1, 2) || !excludes(&v, 1, 1) {
        return Err(format!("logistic cdf spot enclosure {v:?}"));
    }
    let v = pt(1, 1)?
        .rayleigh_cdf(&pt(1, 1)?, PREC, &strict())
        .map_err(|e| format!("rayleigh cdf spot: {e:?}"))?;
    if !excludes(&v, 39, 100) || !excludes(&v, 40, 100) || !rad_tiny(&v) {
        return Err(format!("rayleigh cdf spot enclosure {v:?}"));
    }
    let v = pt(1, 1)?
        .weibull_cdf(&pt(1, 1)?, &pt(1, 1)?, PREC, &strict())
        .map_err(|e| format!("weibull cdf spot: {e:?}"))?;
    if !excludes(&v, 63, 100) || !excludes(&v, 64, 100) || !rad_tiny(&v) {
        return Err(format!("weibull cdf spot enclosure {v:?}"));
    }
    Ok(())
}

#[test]
fn quantile_parameter_validation_and_policy() -> Result<(), String> {
    let sigma = ball(1, 2, 1, 2)?;
    expect_domain(
        pt(1, 2)?.normal_quantile(&pt(0, 1)?, &sigma, PREC, &strict()),
        "Ball::normal_quantile",
    )?;
    expect_all_reals(
        pt(1, 2)?.normal_quantile(&pt(0, 1)?, &sigma, PREC, &clip()),
        "normal quantile sigma clip",
    )?;
    for pol in [strict(), clip()] {
        expect_domain(
            pt(1, 2)?.normal_quantile(&pt(0, 1)?, &pt(0, 1)?, PREC, &pol),
            "Ball::normal_quantile",
        )?;
        expect_domain(
            pt(2, 1)?.exponential_quantile(&pt(1, 1)?, PREC, &pol),
            "Ball::exponential_quantile",
        )?;
        expect_domain(
            pt(-1, 2)?.geometric_quantile(&pt(1, 2)?, PREC, &pol),
            "Ball::geometric_quantile",
        )?;
    }
    // A q ball straddling an end: Domain under Strict, clipped under Clip.
    let q = ball(1, 4, 1, 2)?;
    expect_domain(
        q.exponential_quantile(&pt(1, 1)?, PREC, &strict()),
        "Ball::exponential_quantile",
    )?;
    let v = q
        .exponential_quantile(&pt(1, 1)?, PREC, &clip())
        .map_err(|e| format!("exponential quantile q clip: {e:?}"))?;
    if !contains(&v, 0, 1) || !contains(&v, 138, 100) || !excludes(&v, 2, 1) || !excludes(&v, -1, 1)
    {
        return Err(format!("exponential quantile q clip enclosure {v:?}"));
    }
    // A probability ball over all of [0, 1] under Clip: the full k range.
    let prob = ball(1, 2, 1, 1)?;
    expect_domain(
        pt(1, 2)?.binomial_quantile(10, &prob, PREC, &strict()),
        "Ball::binomial_quantile",
    )?;
    let v = pt(1, 2)?
        .binomial_quantile(10, &prob, PREC, &clip())
        .map_err(|e| format!("binomial quantile prob clip: {e:?}"))?;
    if !contains(&v, 0, 1) || !contains(&v, 5, 1) || !contains(&v, 10, 1) || !excludes(&v, 11, 1) {
        return Err(format!("binomial quantile prob clip enclosure {v:?}"));
    }
    // Uniform width reaching 0 under Clip: the endpoint hull.
    let (a, b) = (ball(1, 2, 1, 2)?, ball(1, 1, 1, 2)?);
    expect_domain(
        pt(1, 2)?.uniform_quantile(&a, &b, PREC, &strict()),
        "Ball::uniform_quantile",
    )?;
    let v = pt(1, 2)?
        .uniform_quantile(&a, &b, PREC, &clip())
        .map_err(|e| format!("uniform quantile clip: {e:?}"))?;
    if !contains(&v, 0, 1) || !contains(&v, 3, 2) || !excludes(&v, 2, 1) || !excludes(&v, -1, 1) {
        return Err(format!("uniform quantile clip enclosure {v:?}"));
    }
    for pol in [strict(), clip()] {
        expect_domain(
            pt(1, 2)?.uniform_quantile(&pt(1, 1)?, &pt(1, 1)?, PREC, &pol),
            "Ball::uniform_quantile",
        )?;
    }
    // Beta shape reaching 0 under Clip: the unit hull (bounded support).
    let alpha = ball(1, 2, 1, 2)?;
    expect_domain(
        pt(1, 2)?.beta_quantile(&alpha, &pt(2, 1)?, PREC, &strict()),
        "Ball::beta_quantile",
    )?;
    expect_unit_hull(
        pt(1, 2)?.beta_quantile(&alpha, &pt(2, 1)?, PREC, &clip()),
        "beta quantile alpha clip",
    )?;
    expect_domain(
        pt(1, 2)?.hypergeometric_quantile(2, 30, 20, PREC, &strict()),
        "Ball::hypergeometric_quantile",
    )?;
    Ok(())
}

#[test]
fn quantile_q_ends_and_degenerate() -> Result<(), String> {
    for pol in [strict(), clip()] {
        expect_exact(
            pt(0, 1)?.exponential_quantile(&pt(2, 1)?, PREC, &pol),
            0,
            1,
            "exponential q 0",
        )?;
        expect_all_reals(
            pt(1, 1)?.exponential_quantile(&pt(2, 1)?, PREC, &pol),
            "exponential q 1",
        )?;
        expect_all_reals(
            ball(3, 4, 1, 4)?.exponential_quantile(&pt(1, 1)?, PREC, &pol),
            "exponential q reaching 1",
        )?;
        expect_all_reals(
            pt(0, 1)?.normal_quantile(&pt(0, 1)?, &pt(1, 1)?, PREC, &pol),
            "normal q 0",
        )?;
        expect_all_reals(
            ball(1, 4, 1, 4)?.student_t_quantile(&pt(5, 1)?, PREC, &pol),
            "student q reaching 0",
        )?;
        expect_all_reals(
            ball(3, 4, 1, 4)?.logistic_quantile(&pt(0, 1)?, &pt(1, 1)?, PREC, &pol),
            "logistic q reaching 1",
        )?;
        expect_all_reals(
            ball(1, 4, 1, 4)?.laplace_quantile(&pt(0, 1)?, &pt(1, 1)?, PREC, &pol),
            "laplace q reaching 0",
        )?;
        expect_all_reals(
            ball(3, 4, 1, 4)?.cauchy_quantile(&pt(0, 1)?, &pt(1, 1)?, PREC, &pol),
            "cauchy q reaching 1",
        )?;
        expect_exact(
            pt(0, 1)?.gamma_quantile(&pt(2, 1)?, &pt(1, 1)?, PREC, &pol),
            0,
            1,
            "gamma q 0",
        )?;
        expect_exact(
            pt(0, 1)?.beta_quantile(&pt(2, 1)?, &pt(3, 1)?, PREC, &pol),
            0,
            1,
            "beta q 0",
        )?;
        expect_exact(
            pt(1, 1)?.beta_quantile(&pt(2, 1)?, &pt(3, 1)?, PREC, &pol),
            1,
            1,
            "beta q 1",
        )?;
        expect_exact(
            pt(0, 1)?.uniform_quantile(&pt(-1, 1)?, &pt(3, 1)?, PREC, &pol),
            -1,
            1,
            "uniform q 0",
        )?;
        expect_exact(
            pt(1, 1)?.uniform_quantile(&pt(-1, 1)?, &pt(3, 1)?, PREC, &pol),
            3,
            1,
            "uniform q 1",
        )?;
        expect_exact(
            pt(0, 1)?.pareto_quantile(&pt(2, 1)?, &pt(3, 1)?, PREC, &pol),
            2,
            1,
            "pareto q 0",
        )?;
        expect_exact(
            pt(3, 4)?.poisson_quantile(&pt(0, 1)?, PREC, &pol),
            0,
            1,
            "poisson lambda 0",
        )?;
        expect_exact(
            pt(0, 1)?.poisson_quantile(&pt(5, 1)?, PREC, &pol),
            0,
            1,
            "poisson q 0",
        )?;
        expect_all_reals(
            ball(3, 4, 1, 4)?.poisson_quantile(&pt(2, 1)?, PREC, &pol),
            "poisson q reaching 1",
        )?;
        expect_exact(
            pt(1, 2)?.binomial_quantile(10, &pt(0, 1)?, PREC, &pol),
            0,
            1,
            "binomial prob 0",
        )?;
        expect_exact(
            pt(1, 2)?.binomial_quantile(10, &pt(1, 1)?, PREC, &pol),
            10,
            1,
            "binomial prob 1",
        )?;
        expect_exact(
            pt(0, 1)?.binomial_quantile(10, &pt(1, 1)?, PREC, &pol),
            0,
            1,
            "binomial q 0 prob 1",
        )?;
        expect_exact(
            pt(1, 1)?.binomial_quantile(10, &pt(1, 2)?, PREC, &pol),
            10,
            1,
            "binomial q 1",
        )?;
        expect_exact(
            pt(1, 2)?.geometric_quantile(&pt(1, 1)?, PREC, &pol),
            0,
            1,
            "geometric prob 1",
        )?;
        expect_all_reals(
            pt(1, 2)?.geometric_quantile(&pt(0, 1)?, PREC, &pol),
            "geometric prob 0",
        )?;
        expect_all_reals(
            pt(1, 2)?.geometric_quantile(&ball(1, 4, 1, 4)?, PREC, &pol),
            "geometric prob reaching 0",
        )?;
        expect_exact(
            pt(1, 2)?.negative_binomial_quantile(&pt(2, 1)?, &pt(1, 1)?, PREC, &pol),
            0,
            1,
            "nb prob 1",
        )?;
        expect_all_reals(
            pt(1, 2)?.negative_binomial_quantile(&pt(2, 1)?, &pt(0, 1)?, PREC, &pol),
            "nb prob 0",
        )?;
        expect_exact(
            pt(0, 1)?.hypergeometric_quantile(18, 10, 20, PREC, &pol),
            8,
            1,
            "hyper q 0 support bottom",
        )?;
        expect_exact(
            pt(1, 1)?.hypergeometric_quantile(18, 10, 20, PREC, &pol),
            10,
            1,
            "hyper q 1 support top",
        )?;
    }
    // The exact q = 0 answer comes before a Clip parameter-boundary answer.
    expect_exact(
        pt(0, 1)?.exponential_quantile(&ball(1, 2, 1, 2)?, PREC, &clip()),
        0,
        1,
        "exponential q 0 lambda clip",
    )?;
    // An r ball reaching 0 under Clip is the all-reals ball.
    expect_domain(
        pt(1, 2)?.negative_binomial_quantile(&ball(1, 2, 1, 2)?, &pt(1, 2)?, PREC, &strict()),
        "Ball::negative_binomial_quantile",
    )?;
    expect_all_reals(
        pt(1, 2)?.negative_binomial_quantile(&ball(1, 2, 1, 2)?, &pt(1, 2)?, PREC, &clip()),
        "nb r clip",
    )?;
    Ok(())
}

#[test]
fn quantile_enclosure_over_ball_inputs() -> Result<(), String> {
    let v = ball(1, 2, 1, 8)?
        .normal_quantile(&ball(0, 1, 1, 4)?, &ball(1, 1, 1, 4)?, PREC, &strict())
        .map_err(|e| format!("normal quantile ball: {e:?}"))?;
    if !contains(&v, 0, 1) || !contains(&v, 1, 2) || !contains(&v, -1, 2) || !excludes(&v, 2, 1) {
        return Err(format!("normal quantile ball enclosure {v:?}"));
    }
    let v = ball(1, 2, 1, 8)?
        .gamma_quantile(&ball(2, 1, 1, 2)?, &ball(1, 1, 1, 4)?, PREC, &strict())
        .map_err(|e| format!("gamma quantile ball: {e:?}"))?;
    if !contains(&v, 3, 2) || !excludes(&v, 0, 1) || !excludes(&v, 5, 1) {
        return Err(format!("gamma quantile ball enclosure {v:?}"));
    }
    let v = ball(1, 2, 1, 8)?
        .beta_quantile(&ball(2, 1, 1, 2)?, &ball(2, 1, 1, 2)?, PREC, &strict())
        .map_err(|e| format!("beta quantile ball: {e:?}"))?;
    if !contains(&v, 1, 2) || !excludes(&v, 0, 1) || !excludes(&v, 1, 1) {
        return Err(format!("beta quantile ball enclosure {v:?}"));
    }
    let v = ball(1, 2, 1, 8)?
        .exponential_quantile(&ball(1, 1, 1, 4)?, PREC, &strict())
        .map_err(|e| format!("exponential quantile ball: {e:?}"))?;
    if !contains(&v, 69, 100) || !excludes(&v, 0, 1) || !excludes(&v, 3, 1) {
        return Err(format!("exponential quantile ball enclosure {v:?}"));
    }
    let v = ball(1, 2, 1, 8)?
        .uniform_quantile(&ball(-1, 1, 1, 4)?, &ball(3, 1, 1, 4)?, PREC, &strict())
        .map_err(|e| format!("uniform quantile ball: {e:?}"))?;
    if !contains(&v, 1, 1) || !excludes(&v, -1, 1) || !excludes(&v, 3, 1) {
        return Err(format!("uniform quantile ball enclosure {v:?}"));
    }
    let v = pt(1, 2)?
        .chi_squared_quantile(&pt(2, 1)?, PREC, &strict())
        .map_err(|e| format!("chi quantile: {e:?}"))?;
    if !excludes(&v, 1, 1) || !excludes(&v, 2, 1) {
        return Err(format!("chi quantile enclosure {v:?}"));
    }
    let v = pt(1, 2)?
        .f_quantile(&pt(2, 1)?, &pt(2, 1)?, PREC, &strict())
        .map_err(|e| format!("f quantile: {e:?}"))?;
    if !contains(&v, 1, 1) || !excludes(&v, 0, 1) || !excludes(&v, 4, 1) {
        return Err(format!("f quantile enclosure {v:?}"));
    }
    let v = pt(1, 2)?
        .lognormal_quantile(&pt(0, 1)?, &pt(1, 1)?, PREC, &strict())
        .map_err(|e| format!("lognormal quantile: {e:?}"))?;
    if !contains(&v, 1, 1) || !excludes(&v, 0, 1) || !excludes(&v, 3, 1) {
        return Err(format!("lognormal quantile enclosure {v:?}"));
    }
    let v = pt(1, 2)?
        .weibull_quantile(&pt(2, 1)?, &pt(1, 1)?, PREC, &strict())
        .map_err(|e| format!("weibull quantile: {e:?}"))?;
    if !excludes(&v, 1, 2) || !excludes(&v, 1, 1) {
        return Err(format!("weibull quantile enclosure {v:?}"));
    }
    let v = pt(1, 2)?
        .rayleigh_quantile(&pt(1, 1)?, PREC, &strict())
        .map_err(|e| format!("rayleigh quantile: {e:?}"))?;
    if !excludes(&v, 1, 1) || !excludes(&v, 2, 1) {
        return Err(format!("rayleigh quantile enclosure {v:?}"));
    }
    // A wide parameter ball forces bracket expansion: the certified
    // bracket must reach the whole quantile range over mu in [-10, 10].
    let v = pt(1, 2)?
        .normal_quantile(&ball(0, 1, 10, 1)?, &pt(1, 1)?, PREC, &strict())
        .map_err(|e| format!("normal quantile wide mu: {e:?}"))?;
    if !contains(&v, 9, 1) || !contains(&v, -9, 1) || !excludes(&v, 26, 1) || !excludes(&v, -26, 1)
    {
        return Err(format!("normal quantile wide mu enclosure {v:?}"));
    }
    // Discrete k ranges over ball q and ball parameters, exact ends.
    let v = ball(1, 2, 1, 8)?
        .poisson_quantile(&ball(3, 2, 1, 2)?, PREC, &strict())
        .map_err(|e| format!("poisson quantile ball: {e:?}"))?;
    if !contains(&v, 1, 1) || !contains(&v, 2, 1) || !excludes(&v, 0, 1) || !excludes(&v, 3, 1) {
        return Err(format!("poisson quantile ball enclosure {v:?}"));
    }
    let v = ball(1, 2, 1, 8)?
        .binomial_quantile(10, &ball(1, 2, 1, 8)?, PREC, &strict())
        .map_err(|e| format!("binomial quantile ball: {e:?}"))?;
    if !contains(&v, 5, 1) || !excludes(&v, 0, 1) || !excludes(&v, 10, 1) {
        return Err(format!("binomial quantile ball enclosure {v:?}"));
    }
    let v = ball(1, 2, 1, 8)?
        .geometric_quantile(&ball(1, 2, 1, 8)?, PREC, &strict())
        .map_err(|e| format!("geometric quantile ball: {e:?}"))?;
    if !contains(&v, 0, 1) || !contains(&v, 2, 1) || !excludes(&v, 3, 1) || !excludes(&v, -1, 1) {
        return Err(format!("geometric quantile ball enclosure {v:?}"));
    }
    let v = ball(1, 2, 1, 8)?
        .hypergeometric_quantile(5, 10, 20, PREC, &strict())
        .map_err(|e| format!("hyper quantile ball: {e:?}"))?;
    if !contains(&v, 2, 1) || !contains(&v, 3, 1) || !excludes(&v, 1, 1) || !excludes(&v, 4, 1) {
        return Err(format!("hyper quantile ball enclosure {v:?}"));
    }
    Ok(())
}

#[test]
fn quantile_precision_ceiling_and_invalid_prec() -> Result<(), String> {
    for bad in [0, MAX_PRECISION.checked_add(1).ok_or("prec")?] {
        match pt(1, 2)?.normal_quantile(&pt(0, 1)?, &pt(1, 1)?, bad, &strict()) {
            Err(BoundError::InvalidArgument {
                op: "Ball::normal_quantile",
                ..
            }) => {}
            other => return Err(format!("normal quantile prec {bad}: {other:?}")),
        }
        match pt(1, 2)?.hypergeometric_quantile(2, 3, 10, bad, &strict()) {
            Err(BoundError::InvalidArgument {
                op: "Ball::hypergeometric_quantile",
                ..
            }) => {}
            other => return Err(format!("hyper quantile prec {bad}: {other:?}")),
        }
    }
    for prec in [MAX_PRECISION, MAX_PRECISION.checked_sub(63).ok_or("prec")?] {
        match pt(1, 2)?.gamma_quantile(&pt(2, 1)?, &pt(1, 1)?, prec, &strict()) {
            Err(BoundError::Resource {
                op: "Ball::gamma_quantile",
                ..
            }) => {}
            other => return Err(format!("gamma quantile ceiling {prec}: {other:?}")),
        }
        match pt(1, 2)?.exponential_quantile(&pt(1, 1)?, prec, &strict()) {
            Err(BoundError::Resource {
                op: "Ball::exponential_quantile",
                ..
            }) => {}
            other => return Err(format!("exponential quantile ceiling {prec}: {other:?}")),
        }
        match pt(1, 2)?.poisson_quantile(&pt(3, 2)?, prec, &strict()) {
            Err(BoundError::Resource {
                op: "Ball::poisson_quantile",
                ..
            }) => {}
            other => return Err(format!("poisson quantile ceiling {prec}: {other:?}")),
        }
        match pt(1, 2)?.hypergeometric_quantile(2, 3, 10, prec, &strict()) {
            Err(BoundError::Resource {
                op: "Ball::hypergeometric_quantile",
                ..
            }) => {}
            other => return Err(format!("hyper quantile ceiling {prec}: {other:?}")),
        }
    }
    let v = pt(1, 2)?
        .uniform_quantile(&pt(0, 1)?, &pt(1, 1)?, MAX_PRECISION, &strict())
        .map_err(|e| format!("uniform quantile ceiling: {e:?}"))?;
    if !contains(&v, 1, 2) {
        return Err(format!("uniform quantile ceiling enclosure {v:?}"));
    }
    let v = pt(5, 8)?
        .geometric_quantile(&pt(1, 2)?, 4096, &strict())
        .map_err(|e| format!("geometric quantile ceiling: {e:?}"))?;
    if !contains(&v, 1, 1) || !excludes(&v, 0, 1) || !excludes(&v, 2, 1) {
        return Err(format!("geometric quantile ceiling enclosure {v:?}"));
    }
    Ok(())
}

fn vec_pt(vals: &[(i64, i64)]) -> Result<BallVec, String> {
    let mut balls: Vec<Ball> = Vec::new();
    for &(n, d) in vals {
        balls.push(pt(n, d)?);
    }
    Ok(BallVec::from_balls(balls))
}

fn mat_pt(n: usize, vals: &[(i64, i64)]) -> Result<BallMat, String> {
    let mut balls: Vec<Ball> = Vec::new();
    for &(num, den) in vals {
        balls.push(pt(num, den)?);
    }
    BallMat::from_balls(n, n, balls).map_err(|e| format!("mat: {e:?}"))
}

fn mat_balls(n: usize, balls: Vec<Ball>) -> Result<BallMat, String> {
    BallMat::from_balls(n, n, balls).map_err(|e| format!("mat: {e:?}"))
}

fn expect_mismatch(r: BoundResult<Ball>, op: &str) -> Result<(), String> {
    match r {
        Err(BoundError::DimensionMismatch { op: got, .. }) if got == op => Ok(()),
        other => Err(format!("want DimensionMismatch {op}, got {other:?}")),
    }
}

fn expect_resource(r: BoundResult<Ball>, op: &str) -> Result<(), String> {
    match r {
        Err(BoundError::Resource { op: got, .. }) if got == op => Ok(()),
        other => Err(format!("want Resource {op}, got {other:?}")),
    }
}

/// Multivariate gold row call: inputs in signature order, dimension from count.
fn call_mv(op: &str, vals: &[(i64, i64)]) -> Result<BoundResult<Ball>, String> {
    let p = PREC;
    let pol = strict();
    Ok(match op {
        "multivariate_normal_pdf" | "multivariate_normal_log_pdf" => {
            let n = if vals.len() == 8 { 2 } else { 3 };
            let x = vec_pt(vals.get(..n).ok_or("mv x")?)?;
            let mean = vec_pt(vals.get(n..2 * n).ok_or("mv mean")?)?;
            let cov = mat_pt(n, vals.get(2 * n..).ok_or("mv cov")?)?;
            if op.ends_with("log_pdf") {
                x.multivariate_normal_log_pdf(&mean, &cov, p, &pol)
            } else {
                x.multivariate_normal_pdf(&mean, &cov, p, &pol)
            }
        }
        "dirichlet_pdf" | "dirichlet_log_pdf" => {
            let k = vals.len() / 2;
            let x = vec_pt(vals.get(..k).ok_or("mv x")?)?;
            let alpha = vec_pt(vals.get(k..).ok_or("mv alpha")?)?;
            if op.ends_with("log_pdf") {
                x.dirichlet_log_pdf(&alpha, p, &pol)
            } else {
                x.dirichlet_pdf(&alpha, p, &pol)
            }
        }
        "wishart_pdf" | "wishart_log_pdf" => {
            let n = if vals.len() == 9 { 2 } else { 3 };
            let x = mat_pt(n, vals.get(..n * n).ok_or("mv x")?)?;
            let &(num, den) = vals.get(n * n).ok_or("mv nu")?;
            let nu = pt(num, den)?;
            let scale = mat_pt(n, vals.get(n * n + 1..).ok_or("mv scale")?)?;
            if op.ends_with("log_pdf") {
                x.wishart_log_pdf(&nu, &scale, p, &pol)
            } else {
                x.wishart_pdf(&nu, &scale, p, &pol)
            }
        }
        other => return Err(format!("unknown mv op {other:?}")),
    })
}

#[test]
fn multivariate_normal_validation_and_enclosure() -> Result<(), String> {
    let x = vec_pt(&[(0, 1), (0, 1)])?;
    let mean = vec_pt(&[(0, 1), (0, 1)])?;
    let ident = mat_pt(2, &[(1, 1), (0, 1), (0, 1), (1, 1)])?;
    // Shape: n < 2, mean length, rectangular cov.
    expect_mismatch(
        vec_pt(&[(0, 1)])?.multivariate_normal_pdf(
            &vec_pt(&[(0, 1)])?,
            &mat_pt(1, &[(1, 1)])?,
            PREC,
            &strict(),
        ),
        "BallVec::multivariate_normal_pdf",
    )?;
    expect_mismatch(
        x.multivariate_normal_pdf(&vec_pt(&[(0, 1)])?, &ident, PREC, &strict()),
        "BallVec::multivariate_normal_pdf",
    )?;
    let rect = BallMat::from_balls(
        2,
        3,
        vec![
            pt(1, 1)?,
            pt(0, 1)?,
            pt(0, 1)?,
            pt(0, 1)?,
            pt(1, 1)?,
            pt(0, 1)?,
        ],
    )
    .map_err(|e| format!("rect: {e:?}"))?;
    expect_mismatch(
        x.multivariate_normal_log_pdf(&mean, &rect, PREC, &strict()),
        "BallVec::multivariate_normal_log_pdf",
    )?;
    // Certified non-SPD / asymmetric cov: Domain under both policies.
    for cov in [
        mat_pt(2, &[(1, 1), (1, 1), (1, 1), (1, 1)])?,
        mat_pt(2, &[(1, 1), (2, 1), (2, 1), (1, 1)])?,
        mat_pt(2, &[(1, 1), (0, 1), (1, 1), (1, 1)])?,
    ] {
        for pol in [strict(), clip()] {
            expect_domain(
                x.multivariate_normal_pdf(&mean, &cov, PREC, &pol),
                "BallVec::multivariate_normal_pdf",
            )?;
            expect_domain(
                x.multivariate_normal_log_pdf(&mean, &cov, PREC, &pol),
                "BallVec::multivariate_normal_log_pdf",
            )?;
        }
    }
    // Undecided pivot (diag entry 1/2 +- 1/2 reaches 0): Strict Domain, Clip all reals.
    let undecided = mat_balls(2, vec![ball(1, 2, 1, 2)?, pt(0, 1)?, pt(0, 1)?, pt(1, 1)?])?;
    expect_domain(
        x.multivariate_normal_pdf(&mean, &undecided, PREC, &strict()),
        "BallVec::multivariate_normal_pdf",
    )?;
    expect_all_reals(
        x.multivariate_normal_pdf(&mean, &undecided, PREC, &clip()),
        "mvn cov clip",
    )?;
    expect_all_reals(
        x.multivariate_normal_log_pdf(&mean, &undecided, PREC, &clip()),
        "mvn log cov clip",
    )?;
    // Ball x enclosure: x1 in [-1/8, 1/8], density 1/(2 pi) at 0 down to
    // exp(-1/128)/(2 pi) at the ends; log density -ln(2 pi) - quad/2.
    let xb = BallVec::from_balls(vec![ball(0, 1, 1, 8)?, pt(0, 1)?]);
    let v = xb
        .multivariate_normal_pdf(&mean, &ident, PREC, &strict())
        .map_err(|e| format!("mvn x ball: {e:?}"))?;
    if !contains(&v, 159, 1000)
        || !contains(&v, 158, 1000)
        || !excludes(&v, 157, 1000)
        || !excludes(&v, 1, 5)
        || !excludes(&v, 0, 1)
        || v.is_exact()
    {
        return Err(format!("mvn x ball enclosure {v:?}"));
    }
    let v = xb
        .multivariate_normal_log_pdf(&mean, &ident, PREC, &strict())
        .map_err(|e| format!("mvn log x ball: {e:?}"))?;
    if !contains(&v, -184, 100)
        || !excludes(&v, -183, 100)
        || !excludes(&v, -186, 100)
        || !excludes(&v, -2, 1)
    {
        return Err(format!("mvn log x ball enclosure {v:?}"));
    }
    // Ball cov enclosure: cov11 in [3/4, 5/4], density at the mean between
    // 1/(2 pi sqrt(5/4)) and 1/(2 pi sqrt(3/4)).
    let covb = mat_balls(2, vec![ball(1, 1, 1, 4)?, pt(0, 1)?, pt(0, 1)?, pt(1, 1)?])?;
    let v = x
        .multivariate_normal_pdf(&mean, &covb, PREC, &strict())
        .map_err(|e| format!("mvn cov ball: {e:?}"))?;
    if !contains(&v, 183, 1000)
        || !contains(&v, 143, 1000)
        || !excludes(&v, 1, 4)
        || !excludes(&v, 1, 8)
    {
        return Err(format!("mvn cov ball enclosure {v:?}"));
    }
    Ok(())
}

#[test]
fn dirichlet_validation_support_and_enclosure() -> Result<(), String> {
    let x = vec_pt(&[(1, 2), (1, 2)])?;
    let alpha = vec_pt(&[(1, 1), (1, 1)])?;
    expect_mismatch(
        vec_pt(&[(1, 1)])?.dirichlet_pdf(&vec_pt(&[(1, 1)])?, PREC, &strict()),
        "BallVec::dirichlet_pdf",
    )?;
    expect_mismatch(
        x.dirichlet_log_pdf(&vec_pt(&[(1, 1)])?, PREC, &strict()),
        "BallVec::dirichlet_log_pdf",
    )?;
    // Alpha missing (0, inf): Domain both; reaching 0: Strict Domain, Clip all reals;
    // a miss wins over a Clip straddle.
    for pol in [strict(), clip()] {
        expect_domain(
            x.dirichlet_pdf(&vec_pt(&[(0, 1), (1, 1)])?, PREC, &pol),
            "BallVec::dirichlet_pdf",
        )?;
        expect_domain(
            x.dirichlet_log_pdf(&vec_pt(&[(1, 1), (-1, 1)])?, PREC, &pol),
            "BallVec::dirichlet_log_pdf",
        )?;
    }
    let straddle = BallVec::from_balls(vec![ball(1, 2, 1, 2)?, pt(1, 1)?]);
    expect_domain(
        x.dirichlet_pdf(&straddle, PREC, &strict()),
        "BallVec::dirichlet_pdf",
    )?;
    expect_all_reals(
        x.dirichlet_pdf(&straddle, PREC, &clip()),
        "dirichlet alpha clip",
    )?;
    expect_all_reals(
        x.dirichlet_log_pdf(&straddle, PREC, &clip()),
        "dirichlet log alpha clip",
    )?;
    let miss_and_straddle = BallVec::from_balls(vec![ball(1, 2, 1, 2)?, pt(-1, 1)?]);
    expect_domain(
        x.dirichlet_pdf(&miss_and_straddle, PREC, &clip()),
        "BallVec::dirichlet_pdf",
    )?;
    // x cannot meet the simplex: exact 0 pdf, all-reals log.
    for pol in [strict(), clip()] {
        expect_exact(
            vec_pt(&[(1, 2), (1, 4)])?.dirichlet_pdf(&alpha, PREC, &pol),
            0,
            1,
            "dirichlet off simplex",
        )?;
        expect_all_reals(
            vec_pt(&[(1, 2), (1, 4)])?.dirichlet_log_pdf(&alpha, PREC, &pol),
            "dirichlet log off simplex",
        )?;
    }
    let low = BallVec::from_balls(vec![ball(1, 4, 1, 8)?, ball(1, 4, 1, 8)?]);
    expect_exact(
        low.dirichlet_pdf(&alpha, PREC, &strict()),
        0,
        1,
        "dirichlet low ball",
    )?;
    // Exact simplex boundary: vanishing, singular, and alpha_i = 1 factors.
    let corner = vec_pt(&[(0, 1), (1, 1)])?;
    expect_exact(
        corner.dirichlet_pdf(&vec_pt(&[(2, 1), (1, 1)])?, PREC, &strict()),
        0,
        1,
        "dirichlet corner vanishing",
    )?;
    expect_all_reals(
        corner.dirichlet_log_pdf(&vec_pt(&[(2, 1), (1, 1)])?, PREC, &strict()),
        "dirichlet log corner vanishing",
    )?;
    expect_all_reals(
        corner.dirichlet_pdf(&vec_pt(&[(1, 2), (1, 1)])?, PREC, &strict()),
        "dirichlet corner singular",
    )?;
    expect_all_reals(
        corner.dirichlet_log_pdf(&vec_pt(&[(1, 2), (1, 1)])?, PREC, &strict()),
        "dirichlet log corner singular",
    )?;
    let v = corner
        .dirichlet_pdf(&vec_pt(&[(1, 1), (2, 1)])?, PREC, &strict())
        .map_err(|e| format!("dirichlet corner unit: {e:?}"))?;
    if !contains(&v, 2, 1) || !excludes(&v, 1, 1) || !excludes(&v, 3, 1) {
        return Err(format!("dirichlet corner unit enclosure {v:?}"));
    }
    let v = corner
        .dirichlet_log_pdf(&vec_pt(&[(1, 1), (2, 1)])?, PREC, &strict())
        .map_err(|e| format!("dirichlet log corner unit: {e:?}"))?;
    if !excludes(&v, 69, 100) || !excludes(&v, 70, 100) || !excludes(&v, 1, 1) {
        return Err(format!("dirichlet log corner unit enclosure {v:?}"));
    }
    // Ball x straddling the simplex, uniform alpha: pdf hulls 0 with 1, log is 0.
    let xb = BallVec::from_balls(vec![ball(1, 2, 1, 8)?, pt(1, 2)?]);
    let v = xb
        .dirichlet_pdf(&alpha, PREC, &strict())
        .map_err(|e| format!("dirichlet x ball: {e:?}"))?;
    if !contains(&v, 0, 1) || !contains(&v, 1, 1) || !excludes(&v, -1, 1) || !excludes(&v, 3, 2) {
        return Err(format!("dirichlet x ball enclosure {v:?}"));
    }
    let v = xb
        .dirichlet_log_pdf(&alpha, PREC, &strict())
        .map_err(|e| format!("dirichlet log x ball: {e:?}"))?;
    if !contains(&v, 0, 1) || !excludes(&v, 1, 2) || !excludes(&v, -1, 2) {
        return Err(format!("dirichlet log x ball enclosure {v:?}"));
    }
    // Ball x reaching 0 with alpha_1 = 2: pdf hulls 0 with the direct form
    // (max 1 at x1 = 1/2), log all reals.
    let xb = BallVec::from_balls(vec![ball(1, 4, 1, 4)?, pt(3, 4)?]);
    let a2 = vec_pt(&[(2, 1), (1, 1)])?;
    let v = xb
        .dirichlet_pdf(&a2, PREC, &strict())
        .map_err(|e| format!("dirichlet edge ball: {e:?}"))?;
    if !contains(&v, 0, 1) || !contains(&v, 1, 1) || !excludes(&v, -1, 1) || !excludes(&v, 3, 2) {
        return Err(format!("dirichlet edge ball enclosure {v:?}"));
    }
    expect_all_reals(
        xb.dirichlet_log_pdf(&a2, PREC, &strict()),
        "dirichlet log edge ball",
    )?;
    // Ball alpha enclosure at the centre.
    let ab = BallVec::from_balls(vec![ball(2, 1, 1, 4)?, pt(2, 1)?]);
    let v = x
        .dirichlet_pdf(&ab, PREC, &strict())
        .map_err(|e| format!("dirichlet alpha ball: {e:?}"))?;
    if !contains(&v, 3, 2) || !contains(&v, 1, 1) || !excludes(&v, 1, 2) || !excludes(&v, 3, 1) {
        return Err(format!("dirichlet alpha ball enclosure {v:?}"));
    }
    Ok(())
}

#[test]
fn wishart_validation_support_and_enclosure() -> Result<(), String> {
    let ident = mat_pt(2, &[(1, 1), (0, 1), (0, 1), (1, 1)])?;
    expect_mismatch(
        mat_pt(1, &[(1, 1)])?.wishart_pdf(&pt(3, 1)?, &mat_pt(1, &[(1, 1)])?, PREC, &strict()),
        "BallMat::wishart_pdf",
    )?;
    expect_mismatch(
        ident.wishart_log_pdf(
            &pt(3, 1)?,
            &mat_pt(
                3,
                &[
                    (1, 1),
                    (0, 1),
                    (0, 1),
                    (0, 1),
                    (1, 1),
                    (0, 1),
                    (0, 1),
                    (0, 1),
                    (1, 1),
                ],
            )?,
            PREC,
            &strict(),
        ),
        "BallMat::wishart_log_pdf",
    )?;
    // nu missing (n - 1, inf) and certified non-SPD scale: Domain both policies.
    for pol in [strict(), clip()] {
        expect_domain(
            ident.wishart_pdf(&pt(1, 1)?, &ident, PREC, &pol),
            "BallMat::wishart_pdf",
        )?;
        expect_domain(
            ident.wishart_log_pdf(&pt(1, 2)?, &ident, PREC, &pol),
            "BallMat::wishart_log_pdf",
        )?;
        expect_domain(
            ident.wishart_pdf(
                &pt(3, 1)?,
                &mat_pt(2, &[(1, 1), (1, 1), (1, 1), (1, 1)])?,
                PREC,
                &pol,
            ),
            "BallMat::wishart_pdf",
        )?;
    }
    // nu straddle and undecided scale pivot: Strict Domain, Clip all reals;
    // a scale miss wins over a nu Clip straddle.
    let nu_straddle = ball(3, 2, 1, 2)?;
    expect_domain(
        ident.wishart_pdf(&nu_straddle, &ident, PREC, &strict()),
        "BallMat::wishart_pdf",
    )?;
    expect_all_reals(
        ident.wishart_pdf(&nu_straddle, &ident, PREC, &clip()),
        "wishart nu clip",
    )?;
    expect_all_reals(
        ident.wishart_log_pdf(&nu_straddle, &ident, PREC, &clip()),
        "wishart log nu clip",
    )?;
    let scale_undecided = mat_balls(2, vec![ball(1, 2, 1, 2)?, pt(0, 1)?, pt(0, 1)?, pt(1, 1)?])?;
    expect_domain(
        ident.wishart_pdf(&pt(3, 1)?, &scale_undecided, PREC, &strict()),
        "BallMat::wishart_pdf",
    )?;
    expect_all_reals(
        ident.wishart_pdf(&pt(3, 1)?, &scale_undecided, PREC, &clip()),
        "wishart scale clip",
    )?;
    expect_domain(
        ident.wishart_pdf(
            &nu_straddle,
            &mat_pt(2, &[(1, 1), (1, 1), (1, 1), (1, 1)])?,
            PREC,
            &clip(),
        ),
        "BallMat::wishart_pdf",
    )?;
    // x outside the support: asymmetric and indefinite exact x.
    let asym = mat_pt(2, &[(1, 1), (0, 1), (1, 1), (1, 1)])?;
    expect_exact(
        asym.wishart_pdf(&pt(3, 1)?, &ident, PREC, &strict()),
        0,
        1,
        "wishart asym x",
    )?;
    expect_all_reals(
        asym.wishart_log_pdf(&pt(3, 1)?, &ident, PREC, &strict()),
        "wishart log asym x",
    )?;
    let indef = mat_pt(2, &[(1, 1), (0, 1), (0, 1), (-1, 1)])?;
    expect_exact(
        indef.wishart_pdf(&pt(3, 1)?, &ident, PREC, &strict()),
        0,
        1,
        "wishart indef x",
    )?;
    expect_all_reals(
        indef.wishart_log_pdf(&pt(3, 1)?, &ident, PREC, &strict()),
        "wishart log indef x",
    )?;
    // Singular exact x diag(1, 0) by nu regime against n + 1 = 3.
    let singular = mat_pt(2, &[(1, 1), (0, 1), (0, 1), (0, 1)])?;
    let v = singular
        .wishart_pdf(&pt(5, 1)?, &ident, PREC, &strict())
        .map_err(|e| format!("wishart singular nu5: {e:?}"))?;
    if !contains(&v, 0, 1) || !excludes(&v, 1, 100) || !excludes(&v, -1, 1) || !v.is_informative() {
        return Err(format!("wishart singular nu5 enclosure {v:?}"));
    }
    expect_all_reals(
        singular.wishart_log_pdf(&pt(5, 1)?, &ident, PREC, &strict()),
        "wishart log singular nu5",
    )?;
    let v = singular
        .wishart_pdf(&pt(3, 1)?, &ident, PREC, &strict())
        .map_err(|e| format!("wishart singular nu3: {e:?}"))?;
    if !contains(&v, 1, 25) || !excludes(&v, 1, 10) || !excludes(&v, -1, 1) {
        return Err(format!("wishart singular nu3 enclosure {v:?}"));
    }
    let v = singular
        .wishart_log_pdf(&pt(3, 1)?, &ident, PREC, &strict())
        .map_err(|e| format!("wishart log singular nu3: {e:?}"))?;
    if !excludes(&v, -3, 1) || !excludes(&v, -31, 10) {
        return Err(format!("wishart log singular nu3 enclosure {v:?}"));
    }
    expect_all_reals(
        singular.wishart_pdf(&pt(2, 1)?, &ident, PREC, &strict()),
        "wishart singular nu2",
    )?;
    expect_all_reals(
        singular.wishart_log_pdf(&pt(2, 1)?, &ident, PREC, &strict()),
        "wishart log singular nu2",
    )?;
    // Ball x around the identity, nu = 3: certified SPD, no zero hull.
    let xb = mat_balls(2, vec![ball(1, 1, 1, 8)?, pt(0, 1)?, pt(0, 1)?, pt(1, 1)?])?;
    let v = xb
        .wishart_pdf(&pt(3, 1)?, &ident, PREC, &strict())
        .map_err(|e| format!("wishart x ball: {e:?}"))?;
    if !contains(&v, 29, 1000)
        || !contains(&v, 7, 250)
        || !excludes(&v, 0, 1)
        || !excludes(&v, 1, 20)
        || v.is_exact()
    {
        return Err(format!("wishart x ball enclosure {v:?}"));
    }
    let v = xb
        .wishart_log_pdf(&pt(3, 1)?, &ident, PREC, &strict())
        .map_err(|e| format!("wishart log x ball: {e:?}"))?;
    if !contains(&v, -353, 100) || !excludes(&v, -3, 1) || !excludes(&v, -4, 1) {
        return Err(format!("wishart log x ball enclosure {v:?}"));
    }
    // Ball scale and ball nu enclosures at x = scale = I, nu = 3.
    let scaleb = mat_balls(2, vec![ball(1, 1, 1, 4)?, pt(0, 1)?, pt(0, 1)?, pt(1, 1)?])?;
    let v = ident
        .wishart_pdf(&pt(3, 1)?, &scaleb, PREC, &strict())
        .map_err(|e| format!("wishart scale ball: {e:?}"))?;
    if !contains(&v, 3, 80) || !contains(&v, 1, 40) || !excludes(&v, 1, 8) || !excludes(&v, 0, 1) {
        return Err(format!("wishart scale ball enclosure {v:?}"));
    }
    let v = ident
        .wishart_pdf(&ball(3, 1, 1, 4)?, &ident, PREC, &strict())
        .map_err(|e| format!("wishart nu ball: {e:?}"))?;
    if !contains(&v, 3, 100)
        || !contains(&v, 27, 1000)
        || !excludes(&v, 1, 25)
        || !excludes(&v, 0, 1)
    {
        return Err(format!("wishart nu ball enclosure {v:?}"));
    }
    Ok(())
}

#[test]
fn multivariate_precision_ceiling_and_invalid_prec() -> Result<(), String> {
    let x = vec_pt(&[(0, 1), (0, 1)])?;
    let ident = mat_pt(2, &[(1, 1), (0, 1), (0, 1), (1, 1)])?;
    for bad in [0, MAX_PRECISION.checked_add(1).ok_or("prec")?] {
        match x.multivariate_normal_pdf(&x, &ident, bad, &strict()) {
            Err(BoundError::InvalidArgument {
                op: "BallVec::multivariate_normal_pdf",
                ..
            }) => {}
            other => return Err(format!("mvn prec {bad}: {other:?}")),
        }
        match ident.wishart_pdf(&pt(3, 1)?, &ident, bad, &strict()) {
            Err(BoundError::InvalidArgument {
                op: "BallMat::wishart_pdf",
                ..
            }) => {}
            other => return Err(format!("wishart prec {bad}: {other:?}")),
        }
    }
    let simplex = vec_pt(&[(1, 2), (1, 2)])?;
    let alpha = vec_pt(&[(1, 1), (1, 1)])?;
    for prec in [MAX_PRECISION, MAX_PRECISION.checked_sub(63).ok_or("prec")?] {
        expect_resource(
            x.multivariate_normal_pdf(&x, &ident, prec, &strict()),
            "BallVec::multivariate_normal_pdf",
        )?;
        expect_resource(
            x.multivariate_normal_log_pdf(&x, &ident, prec, &strict()),
            "BallVec::multivariate_normal_log_pdf",
        )?;
        expect_resource(
            simplex.dirichlet_pdf(&alpha, prec, &strict()),
            "BallVec::dirichlet_pdf",
        )?;
        expect_resource(
            simplex.dirichlet_log_pdf(&alpha, prec, &strict()),
            "BallVec::dirichlet_log_pdf",
        )?;
        expect_resource(
            ident.wishart_pdf(&pt(3, 1)?, &ident, prec, &strict()),
            "BallMat::wishart_pdf",
        )?;
        expect_resource(
            ident.wishart_log_pdf(&pt(3, 1)?, &ident, prec, &strict()),
            "BallMat::wishart_log_pdf",
        )?;
    }
    // Exact support decisions answer before the ceiling leaf refusal.
    expect_exact(
        vec_pt(&[(1, 2), (1, 4)])?.dirichlet_pdf(&alpha, MAX_PRECISION, &strict()),
        0,
        1,
        "dirichlet ceiling support",
    )?;
    expect_exact(
        mat_pt(2, &[(1, 1), (0, 1), (1, 1), (1, 1)])?.wishart_pdf(
            &pt(3, 1)?,
            &ident,
            MAX_PRECISION,
            &strict(),
        ),
        0,
        1,
        "wishart ceiling support",
    )?;
    Ok(())
}
