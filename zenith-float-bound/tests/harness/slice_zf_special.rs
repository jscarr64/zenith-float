//! Slice S4c harness rows (`src/zf_special.rs`). Owned by slice S4c alone.
//! CONTRACT 16.S4c.1 onward: special functions on `Ball`, gamma family first.
//! Oracle: tests/goldens/slices/zf_special/zf_special_rows.txt
//! (scripts/gen_zf_special_goldens.py: python-flint arb/acb corner brackets over the clipped input
//! rectangle, mpmath sampled inside), plus hand rows for domain edges, the precision ceiling and
//! radius shrinkage.
//! COVERS: Ball::gamma, Ball::ln_gamma, Ball::digamma, Ball::beta, Ball::erf, Ball::erfc, Ball::riemann_zeta, Ball::bessel_j, Ball::bessel_y, Ball::bessel_i, Ball::bessel_k, Ball::elliptic_k, Ball::elliptic_e_complete, Ball::elliptic_pi_complete, Ball::elliptic_f, Ball::elliptic_e, Ball::elliptic_pi, Ball::carlson_rf, Ball::carlson_rd, Ball::carlson_rj, Ball::carlson_rc, Ball::polylog

use std::fs;

use crate::common::goldens::golden_dir;
use zenith_float_bound::ball::Ball;
use zenith_float_bound::enclosure::Enclosure;
use zenith_float_bound::error::BoundError;
use zenith_float_bound::mag::Mag;
use zenith_float_bound::policy::DomainPolicy;
use zenith_float_bound::tri::Tri;
use zenith_float_bound::MAX_PRECISION;
use zenith_float_num::ExactNum;

const GOLD_ROWS: usize = 775;

fn num(v: i64) -> ExactNum {
    ExactNum::from(v)
}

fn ball(m: ExactNum, r: Mag, prec: usize) -> Result<Ball, String> {
    Ball::from_mid_rad(m, r, prec).map_err(|e| format!("Ball::from_mid_rad: {:?}", e))
}

fn exact(m: ExactNum, prec: usize) -> Result<Ball, String> {
    ball(m, Mag::zero(), prec)
}

/// `SIGN EXP MANT` (scripts/gen_zf_special_goldens.py): value = (-1)^SIGN * MANT * 2^(EXP - bitlen(MANT)), MANT hex.
fn gold_val(sign: &str, exp: &str, hex: &str) -> Result<ExactNum, String> {
    let e: i64 = exp.parse().map_err(|_| format!("bad exponent {:?}", exp))?;
    let first = hex
        .chars()
        .next()
        .ok_or("empty mantissa")?
        .to_digit(16)
        .ok_or("bad digit")?;
    if first == 0 {
        return if hex == "0" && sign == "0" && e == 0 {
            Ok(num(0))
        } else {
            Err(format!("non-canonical zero {} {} {}", sign, exp, hex))
        };
    }
    let len = i64::try_from(hex.len()).map_err(|_| "mantissa length")?;
    let bitlen = 4 * (len - 1) + i64::from(32 - first.leading_zeros());
    let base = e - bitlen;
    let mut acc = num(0);
    let digits = hex.as_bytes();
    let mut shift = 0i64;
    for bytes in digits.rchunks(16) {
        let chunk = std::str::from_utf8(bytes).map_err(|_| "utf8")?;
        let c = u64::from_str_radix(chunk, 16).map_err(|_| format!("bad hex {:?}", chunk))?;
        if c != 0 {
            let lz = i64::from(c.leading_zeros());
            let part = ExactNum::from_mag_parts(c << lz, base + shift + 64 - lz, 64)
                .map_err(|e| format!("from_mag_parts: {:?}", e))?;
            acc = acc.add_full_prec(&part);
        }
        shift += 64;
    }
    if sign == "0" {
        Ok(acc)
    } else if sign == "1" {
        Ok(num(0).sub_full_prec(&acc))
    } else {
        Err(format!("bad sign {:?}", sign))
    }
}

fn take_val(f: &[&str], i: &mut usize) -> Result<ExactNum, String> {
    let v = gold_val(
        f.get(*i).ok_or("short row")?,
        f.get(*i + 1).ok_or("short row")?,
        f.get(*i + 2).ok_or("short row")?,
    )?;
    *i += 3;
    Ok(v)
}

fn take_ball(f: &[&str], i: &mut usize, prec: usize) -> Result<Option<Ball>, String> {
    if f.get(*i) == Some(&"-") {
        *i += 1;
        if f.get(*i) != Some(&"-") {
            return Err("absent argument with a radius".into());
        }
        *i += 1;
        return Ok(None);
    }
    let m = take_val(f, i)?;
    if f.get(*i) == Some(&"inf") {
        *i += 1;
        return Ball::all_reals(prec)
            .map(Some)
            .map_err(|e| format!("all reals: {:?}", e));
    }
    let r = take_val(f, i)?;
    ball(m, Mag::from_exact_num(&r), prec).map(Some)
}

fn want_contains(what: &str, b: &Ball, x: &ExactNum) -> Result<(), String> {
    match b.contains(x) {
        Tri::True => Ok(()),
        t @ (Tri::False | Tri::Unknown) => Err(format!(
            "{}: {:?} does not contain {:?} ({:?})",
            what, b, x, t
        )),
    }
}

fn call(
    fn_name: &str,
    args: &[Option<Ball>],
    prec: usize,
    policy: &DomainPolicy,
) -> Result<Ball, BoundError> {
    let bad = || BoundError::InvalidArgument {
        op: "slice_zf_special harness",
        detail: "unknown gold row function or arity",
    };
    let a = args.first().and_then(|o| o.as_ref()).ok_or_else(bad)?;
    let b = args.get(1).and_then(|o| o.as_ref());
    let c = args.get(2).and_then(|o| o.as_ref());
    let d = args.get(3).and_then(|o| o.as_ref());
    match fn_name {
        "gamma" => a.gamma(prec, policy),
        "ln_gamma" => a.ln_gamma(prec, policy),
        "digamma" => a.digamma(prec, policy),
        "beta" => a.beta(b.ok_or_else(bad)?, prec, policy),
        "erf" => a.erf(prec),
        "erfc" => a.erfc(prec),
        "riemann_zeta" => a.riemann_zeta(prec, policy),
        "elliptic_k" => a.elliptic_k(prec, policy),
        "elliptic_e_complete" => a.elliptic_e_complete(prec, policy),
        "elliptic_pi_complete" => a.elliptic_pi_complete(b.ok_or_else(bad)?, prec, policy),
        "elliptic_f" => a.elliptic_f(b.ok_or_else(bad)?, prec, policy),
        "elliptic_e" => a.elliptic_e(b.ok_or_else(bad)?, prec, policy),
        "elliptic_pi" => a.elliptic_pi(b.ok_or_else(bad)?, c.ok_or_else(bad)?, prec, policy),
        "carlson_rf" => a.carlson_rf(b.ok_or_else(bad)?, c.ok_or_else(bad)?, prec, policy),
        "carlson_rd" => a.carlson_rd(b.ok_or_else(bad)?, c.ok_or_else(bad)?, prec, policy),
        "carlson_rj" => a.carlson_rj(
            b.ok_or_else(bad)?,
            c.ok_or_else(bad)?,
            d.ok_or_else(bad)?,
            prec,
            policy,
        ),
        "carlson_rc" => a.carlson_rc(b.ok_or_else(bad)?, prec, policy),
        _ => match order_of(fn_name) {
            Some(("bessel_j", n)) => a.bessel_j(n, prec),
            Some(("bessel_y", n)) => a.bessel_y(n, prec, policy),
            Some(("bessel_i", n)) => a.bessel_i(n, prec),
            Some(("bessel_k", n)) => a.bessel_k(n, prec, policy),
            Some(("polylog", n)) => a.polylog(n, prec, policy),
            _ => Err(bad()),
        },
    }
}

/// Split an order-carrying gold name (`bessel_j2`, `polylog3`) into base and order.
fn order_of(fn_name: &str) -> Option<(&str, usize)> {
    let split = fn_name.find(|c: char| c.is_ascii_digit())?;
    let (base, digits) = fn_name.split_at(split);
    digits.parse::<usize>().ok().map(|n| (base, n))
}

enum Want {
    Ok {
        llo: ExactNum,
        hhi: ExactNum,
        tb: ExactNum,
    },
    Domain,
    AllReals,
    Resource,
}

struct Row {
    line: usize,
    fn_name: String,
    policy: DomainPolicy,
    prec: usize,
    args: Vec<Option<Ball>>,
    want: Want,
}

fn parse_row(line: usize, text: &str) -> Result<Row, String> {
    let f: Vec<&str> = text.split_whitespace().collect();
    let fn_name = f.first().ok_or("empty row")?.to_string();
    let policy = match f.get(1) {
        Some(&"strict") => DomainPolicy::Strict,
        Some(&"clip") => DomainPolicy::Clip,
        Some(&"none") => DomainPolicy::Strict,
        other => return Err(format!("line {}: policy {:?}", line, other)),
    };
    let prec: usize = f
        .get(2)
        .ok_or("short row")?
        .parse()
        .map_err(|_| format!("line {}: prec", line))?;
    let mut i = 3;
    let mut args = Vec::new();
    for _ in 0..4 {
        args.push(take_ball(&f, &mut i, prec)?);
    }
    let want = match f.get(i) {
        Some(&"ok") => {
            i += 1;
            let llo = take_val(&f, &mut i)?;
            let hhi = take_val(&f, &mut i)?;
            let tb = take_val(&f, &mut i)?;
            Want::Ok { llo, hhi, tb }
        }
        Some(&"domain") => Want::Domain,
        Some(&"allreals") => Want::AllReals,
        Some(&"resource") => Want::Resource,
        other => return Err(format!("line {}: outcome {:?}", line, other)),
    };
    Ok(Row {
        line,
        fn_name,
        policy,
        prec,
        args,
        want,
    })
}

fn gold_rows() -> Result<Vec<Row>, String> {
    let path = golden_dir()
        .join("slices")
        .join("zf_special")
        .join("zf_special_rows.txt");
    let text = fs::read_to_string(&path).map_err(|e| format!("{}: {}", path.display(), e))?;
    let mut rows = Vec::new();
    for (n, l) in text.lines().enumerate() {
        if l.starts_with('#') || l.trim().is_empty() {
            continue;
        }
        rows.push(parse_row(n + 1, l)?);
    }
    if rows.len() != GOLD_ROWS {
        return Err(format!("{} gold rows, expected {}", rows.len(), GOLD_ROWS));
    }
    Ok(rows)
}

fn check_row(r: &Row) -> Result<(), String> {
    let what = format!("line {} {} prec {}", r.line, r.fn_name, r.prec);
    let got = call(&r.fn_name, &r.args, r.prec, &r.policy);
    match (&r.want, got) {
        (Want::Domain, Err(BoundError::Domain { .. })) => Ok(()),
        (Want::Resource, Err(BoundError::Resource { .. })) => Ok(()),
        (Want::AllReals, Ok(b)) if !b.is_informative() && b.prec() == r.prec => Ok(()),
        (Want::Ok { llo, hhi, tb }, Ok(b)) => {
            if b.prec() != r.prec {
                return Err(format!("{}: prec {} kept as {}", what, r.prec, b.prec()));
            }
            want_contains(&format!("{} LLO", what), &b, llo)?;
            want_contains(&format!("{} HHI", what), &b, hhi)?;
            let bound = Mag::from_exact_num(tb);
            if b.rad() > &bound {
                return Err(format!(
                    "{}: rad {:?} above TB {:?} (16.S4c)",
                    what,
                    b.rad(),
                    bound
                ));
            }
            Ok(())
        }
        (Want::Domain, got) => Err(format!("{}: want Domain, got {:?}", what, got)),
        (Want::Resource, got) => Err(format!("{}: want Resource, got {:?}", what, got)),
        (Want::AllReals, got) => Err(format!("{}: want all reals, got {:?}", what, got)),
        (Want::Ok { .. }, got) => Err(format!("{}: want a ball, got {:?}", what, got)),
    }
}

/// 16.S4c: every gold row (outcome, `prec`, LLO and HHI contained, rad <= TB).
#[test]
fn zf_special_gold_rows() -> Result<(), String> {
    let rows = gold_rows()?;
    let mut bad = Vec::new();
    for r in &rows {
        if let Err(e) = check_row(r) {
            bad.push(e);
        }
    }
    if bad.is_empty() {
        Ok(())
    } else {
        Err(format!(
            "{} of {} rows failed:\n{}",
            bad.len(),
            rows.len(),
            bad.join("\n")
        ))
    }
}

/// 16.S4c.2: `InvalidArgument` for `prec` 0 and `MAX_PRECISION + 1`, before any domain check.
#[test]
fn zf_special_bad_prec() -> Result<(), String> {
    let x = exact(num(0), 53)?;
    for prec in [0, MAX_PRECISION + 1] {
        for pol in [DomainPolicy::Strict, DomainPolicy::Clip] {
            match x.gamma(prec, &pol) {
                Err(BoundError::InvalidArgument { .. }) => {}
                got => return Err(format!("prec {} {:?}: {:?}", prec, pol, got)),
            }
        }
    }
    Ok(())
}

/// 16.S4c.2 ceiling: at `MAX_PRECISION` an in-domain `gamma` is `Resource`, an exact pole stays
/// `Domain`, `gamma(1)` is exact, and `beta(1, 2)` still inverts exactly.
#[test]
fn zf_special_ceiling() -> Result<(), String> {
    let two = exact(num(3), 53)?;
    match two.gamma(MAX_PRECISION, &DomainPolicy::Strict) {
        Err(BoundError::Resource { .. }) => {}
        got => return Err(format!("gamma(3) at MAX_PRECISION: {:?}", got)),
    }
    let pole = exact(num(0), 53)?;
    match pole.gamma(MAX_PRECISION, &DomainPolicy::Clip) {
        Err(BoundError::Domain { .. }) => {}
        got => return Err(format!("gamma(0) at MAX_PRECISION: {:?}", got)),
    }
    let one = exact(num(1), 53)?;
    match one.gamma(MAX_PRECISION, &DomainPolicy::Strict) {
        Ok(b) if b.is_exact() && b.prec() == MAX_PRECISION => {}
        got => return Err(format!("gamma(1) at MAX_PRECISION: {:?}", got)),
    }
    let two = exact(num(2), 53)?;
    match one.beta(&two, MAX_PRECISION, &DomainPolicy::Strict) {
        Ok(b) if b.prec() == MAX_PRECISION => Ok(()),
        got => Err(format!("beta(1, 2) at MAX_PRECISION: {:?}", got)),
    }
}

/// 16.S4c.3: the radius of `gamma(3/2 +- 0)` and `digamma(3/2 +- 0)` shrinks as `prec` grows
/// (the independent enclosure oracle is the gold rows; this checks shrinkage only).
#[test]
fn zf_special_radius_shrinks() -> Result<(), String> {
    let half3 = num(3).ldexp(-1, 64, zenith_float_num::RoundingMode::ToEven);
    let x = exact(half3, 53)?;
    type Unary = fn(&Ball, usize, &DomainPolicy) -> Result<Ball, BoundError>;
    let fns: [(&str, Unary); 2] = [("gamma", Ball::gamma), ("digamma", Ball::digamma)];
    for (name, f) in fns {
        let mut prev: Option<Mag> = None;
        for prec in [8, 53, 113, 256] {
            let b = f(&x, prec, &DomainPolicy::Strict)
                .map_err(|e| format!("{} prec {}: {:?}", name, prec, e))?;
            if let Some(p) = &prev {
                if b.rad() >= p {
                    return Err(format!("{} prec {}: rad did not shrink", name, prec));
                }
            }
            let (_, r, _) = b.into_parts();
            prev = Some(r);
        }
    }
    Ok(())
}

/// 16.S4c.4: erf/erfc exact values and hulls at the ceiling; zeta pole, exact values, the
/// containing-0 `Resource`, and radius shrinkage of `zeta(2)`.
#[test]
fn zf_special_erf_zeta_edges() -> Result<(), String> {
    let zero = exact(num(0), 53)?;
    match zero.erf(MAX_PRECISION) {
        Ok(b) if b.is_exact() && b.contains(&num(0)) == Tri::True => {}
        got => return Err(format!("erf(0) at MAX_PRECISION: {:?}", got)),
    }
    match zero.erfc(MAX_PRECISION) {
        Ok(b) if b.is_exact() && b.contains(&num(1)) == Tri::True => {}
        got => return Err(format!("erfc(0) at MAX_PRECISION: {:?}", got)),
    }
    let all = Ball::all_reals(53).map_err(|e| format!("{:?}", e))?;
    match all.erf(MAX_PRECISION) {
        Ok(b) if b.contains(&num(-1)) == Tri::True && b.contains(&num(1)) == Tri::True => {}
        got => return Err(format!("erf(all reals): {:?}", got)),
    }
    let one = exact(num(1), 53)?;
    for pol in [DomainPolicy::Strict, DomainPolicy::Clip] {
        match one.riemann_zeta(53, &pol) {
            Err(BoundError::Domain { .. }) => {}
            got => return Err(format!("zeta(1) {:?}: {:?}", pol, got)),
        }
    }
    match zero.riemann_zeta(MAX_PRECISION, &DomainPolicy::Strict) {
        Ok(b) if b.is_exact() => {}
        got => return Err(format!("zeta(0) at MAX_PRECISION: {:?}", got)),
    }
    let rad = Mag::finite(0x8000_0000_0000_0000, -1).map_err(|e| format!("{:?}", e))?;
    let around_zero = ball(num(0), rad, 53)?;
    match around_zero.riemann_zeta(53, &DomainPolicy::Clip) {
        Err(BoundError::Resource { .. }) => {}
        got => return Err(format!("zeta(0 +- 1/4): {:?}", got)),
    }
    let two = exact(num(2), 53)?;
    let mut prev: Option<Mag> = None;
    for prec in [8, 53, 113, 256] {
        let b = two
            .riemann_zeta(prec, &DomainPolicy::Strict)
            .map_err(|e| format!("zeta(2) prec {}: {:?}", prec, e))?;
        if let Some(p) = &prev {
            if b.rad() >= p {
                return Err(format!("zeta(2) prec {}: rad did not shrink", prec));
            }
        }
        let (_, r, _) = b.into_parts();
        prev = Some(r);
    }
    Ok(())
}

#[test]
fn zf_special_bessel_edges() -> Result<(), String> {
    let strict = DomainPolicy::Strict;
    let clip = DomainPolicy::Clip;
    let zero = exact(num(0), 53)?;
    let one = exact(num(1), 53)?;
    let two = exact(num(2), 53)?;
    // Exact values at 0, at the ceiling too.
    match zero.bessel_j(0, MAX_PRECISION) {
        Ok(b) if b.is_exact() && b.contains(&num(1)) == Tri::True => {}
        got => return Err(format!("J0(0) at MAX_PRECISION: {:?}", got)),
    }
    match zero.bessel_i(2, MAX_PRECISION) {
        Ok(b) if b.is_exact() && b.contains(&num(0)) == Tri::True => {}
        got => return Err(format!("I2(0) at MAX_PRECISION: {:?}", got)),
    }
    // Order caps are Resource.
    if !matches!(one.bessel_j(4097, 53), Err(BoundError::Resource { .. })) {
        return Err("bessel_j order cap".to_string());
    }
    if !matches!(
        one.bessel_y(257, 53, &strict),
        Err(BoundError::Resource { .. })
    ) {
        return Err("bessel_y order cap".to_string());
    }
    // Y/K domain: exact 0 Domain under both policies.
    for pol in [DomainPolicy::Strict, DomainPolicy::Clip] {
        if !matches!(zero.bessel_y(0, 53, &pol), Err(BoundError::Domain { .. })) {
            return Err("Y0(0) domain".to_string());
        }
        if !matches!(zero.bessel_k(1, 53, &pol), Err(BoundError::Domain { .. })) {
            return Err("K1(0) domain".to_string());
        }
    }
    // Reaching 0: Strict Domain, Clip all reals.
    let rad = Mag::finite(0x8000_0000_0000_0000, -1).map_err(|e| format!("{:?}", e))?;
    let reaching = ball(num(0), rad, 53)?;
    if !matches!(
        reaching.bessel_y(0, 53, &strict),
        Err(BoundError::Domain { .. })
    ) {
        return Err("Y0 reaching 0 strict".to_string());
    }
    match reaching.bessel_y(0, 53, &clip) {
        Ok(b) if b.rad().is_infinity() => {}
        got => return Err(format!("Y0 reaching 0 clip: {:?}", got)),
    }
    // Radius shrinks with prec at a point, J and Y.
    let mut prev: Option<Mag> = None;
    for prec in [8, 53, 113, 256] {
        let b = two
            .bessel_j(1, prec)
            .map_err(|e| format!("J1(2) prec {}: {:?}", prec, e))?;
        if let Some(p) = &prev {
            if b.rad() >= p {
                return Err(format!("J1(2) prec {}: rad did not shrink", prec));
            }
        }
        let (_, r, _) = b.into_parts();
        prev = Some(r);
    }
    let mut prev: Option<Mag> = None;
    for prec in [8, 53, 113, 256] {
        let b = two
            .bessel_y(1, prec, &strict)
            .map_err(|e| format!("Y1(2) prec {}: {:?}", prec, e))?;
        if let Some(p) = &prev {
            if b.rad() >= p {
                return Err(format!("Y1(2) prec {}: rad did not shrink", prec));
            }
        }
        let (_, r, _) = b.into_parts();
        prev = Some(r);
    }
    Ok(())
}

#[test]
fn zf_special_elliptic_carlson_edges() -> Result<(), String> {
    let strict = DomainPolicy::Strict;
    let clip = DomainPolicy::Clip;
    let one = exact(num(1), 53)?;
    let two = exact(num(2), 53)?;
    let zero = exact(num(0), 53)?;
    // E_complete(1) = 1 exact at the ceiling; F(0 | m) = 0 exact.
    match one.elliptic_e_complete(MAX_PRECISION, &strict) {
        Ok(b) if b.is_exact() && b.contains(&num(1)) == Tri::True => {}
        got => return Err(format!("E(1) at MAX_PRECISION: {:?}", got)),
    }
    match zero.elliptic_f(&one, MAX_PRECISION, &strict) {
        Ok(b) if b.is_exact() && b.contains(&num(0)) == Tri::True => {}
        got => return Err(format!("F(0|1) at MAX_PRECISION: {:?}", got)),
    }
    // K(1): Domain Strict, all reals Clip. RF(0,0,1): Domain both.
    if !matches!(one.elliptic_k(53, &strict), Err(BoundError::Domain { .. })) {
        return Err("K(1) strict".to_string());
    }
    if !matches!(one.elliptic_k(53, &clip), Err(BoundError::Domain { .. })) {
        return Err("K(1) clip exact domain".to_string());
    }
    let reaching_one = ball(
        num(1),
        Mag::finite(0x8000_0000_0000_0000, -1).map_err(|e| format!("{:?}", e))?,
        53,
    )?;
    match reaching_one.elliptic_k(53, &clip) {
        Ok(b) if b.rad().is_infinity() => {}
        got => return Err(format!("K reaching 1 clip: {:?}", got)),
    }
    for pol in [DomainPolicy::Strict, DomainPolicy::Clip] {
        if !matches!(
            zero.carlson_rf(&zero, &one, 53, &pol),
            Err(BoundError::Domain { .. })
        ) {
            return Err("RF(0,0,1) domain".to_string());
        }
    }
    // Radius shrinks with prec: K(1/2) via a half ball, RF(1,2,3).
    let half = exact(
        num(1).ldexp(-1, 64, zenith_float_num::RoundingMode::ToEven),
        53,
    )?;
    let mut prev: Option<Mag> = None;
    for prec in [8, 53, 113, 256] {
        let b = half
            .elliptic_k(prec, &strict)
            .map_err(|e| format!("K prec {}: {:?}", prec, e))?;
        if let Some(p) = &prev {
            if b.rad() >= p {
                return Err(format!("K prec {}: rad did not shrink", prec));
            }
        }
        let (_, r, _) = b.into_parts();
        prev = Some(r);
    }
    let three = exact(num(3), 53)?;
    let mut prev: Option<Mag> = None;
    for prec in [8, 53, 113, 256] {
        let b = one
            .carlson_rf(&two, &three, prec, &strict)
            .map_err(|e| format!("RF prec {}: {:?}", prec, e))?;
        if let Some(p) = &prev {
            if b.rad() >= p {
                return Err(format!("RF prec {}: rad did not shrink", prec));
            }
        }
        let (_, r, _) = b.into_parts();
        prev = Some(r);
    }
    Ok(())
}

#[test]
fn zf_special_polylog_edges() -> Result<(), String> {
    let strict = DomainPolicy::Strict;
    let clip = DomainPolicy::Clip;
    let zero = exact(num(0), 53)?;
    let one = exact(num(1), 53)?;
    let two = exact(num(2), 53)?;
    // Li_n(0) = 0 exact at the ceiling; order cap Resource.
    match zero.polylog(3, MAX_PRECISION, &strict) {
        Ok(b) if b.is_exact() && b.contains(&num(0)) == Tri::True => {}
        got => return Err(format!("Li3(0) at MAX_PRECISION: {:?}", got)),
    }
    if !matches!(
        one.polylog(4097, 53, &strict),
        Err(BoundError::Resource { .. })
    ) {
        return Err("polylog order cap".to_string());
    }
    // Li_1(1) Domain both; Li_2(2) Domain both; Li_3 near 1 non-exact Resource.
    for pol in [DomainPolicy::Strict, DomainPolicy::Clip] {
        if !matches!(one.polylog(1, 53, &pol), Err(BoundError::Domain { .. })) {
            return Err("Li1(1) domain".to_string());
        }
        if !matches!(two.polylog(2, 53, &pol), Err(BoundError::Domain { .. })) {
            return Err("Li2(2) domain".to_string());
        }
    }
    let near_one = ball(
        num(1),
        Mag::finite(0x8000_0000_0000_0000, -3).map_err(|e| format!("{:?}", e))?,
        53,
    )?;
    if !matches!(
        near_one.polylog(3, 53, &clip),
        Err(BoundError::Resource { .. })
    ) {
        return Err("Li3 near 1 resource".to_string());
    }
    // Radius shrinks with prec: Li_2(1/2), Li_3(1/2).
    let half = exact(
        num(1).ldexp(-1, 64, zenith_float_num::RoundingMode::ToEven),
        53,
    )?;
    for order in [2usize, 3] {
        let mut prev: Option<Mag> = None;
        for prec in [8, 53, 113, 256] {
            let b = half
                .polylog(order, prec, &strict)
                .map_err(|e| format!("Li{} prec {}: {:?}", order, prec, e))?;
            if let Some(p) = &prev {
                if b.rad() >= p {
                    return Err(format!("Li{} prec {}: rad did not shrink", order, prec));
                }
            }
            let (_, r, _) = b.into_parts();
            prev = Some(r);
        }
    }
    Ok(())
}

/// Direct-call rows for the S4c functions the gold dispatch reaches only through `call`
/// (pubfn coverage counts a name only inside a `#[test]` body): exact known values.
#[test]
fn zf_special_direct_ln_gamma_elliptic_carlson() -> Result<(), String> {
    let strict = DomainPolicy::Strict;
    let zero = exact(num(0), 53)?;
    let one = exact(num(1), 53)?;
    let lg = one.ln_gamma(53, &strict).map_err(|e| format!("{:?}", e))?;
    want_contains("ln_gamma(1) contains 0", &lg, &num(0))?;
    let e = zero
        .elliptic_e(&zero, 53, &strict)
        .map_err(|e| format!("{:?}", e))?;
    want_contains("elliptic_e(0|0) contains 0", &e, &num(0))?;
    let pi = zero
        .elliptic_pi(&zero, &zero, 53, &strict)
        .map_err(|e| format!("{:?}", e))?;
    want_contains("elliptic_pi(0;0|0) contains 0", &pi, &num(0))?;
    // Pi(0|0) = K(0) = pi/2, strictly between 1 and 2 at this precision.
    let pic = zero
        .elliptic_pi_complete(&zero, 53, &strict)
        .map_err(|e| format!("{:?}", e))?;
    if pic.contains(&num(1)) != Tri::False || pic.contains(&num(2)) != Tri::False {
        return Err(format!(
            "elliptic_pi_complete(0|0) not inside (1, 2): {:?}",
            pic
        ));
    }
    let rc = one
        .carlson_rc(&one, 53, &strict)
        .map_err(|e| format!("{:?}", e))?;
    want_contains("carlson_rc(1,1) contains 1", &rc, &num(1))?;
    let rd = one
        .carlson_rd(&one, &one, 53, &strict)
        .map_err(|e| format!("{:?}", e))?;
    want_contains("carlson_rd(1,1,1) contains 1", &rd, &num(1))?;
    let rj = one
        .carlson_rj(&one, &one, &one, 53, &strict)
        .map_err(|e| format!("{:?}", e))?;
    want_contains("carlson_rj(1,1,1,1) contains 1", &rj, &num(1))
}
