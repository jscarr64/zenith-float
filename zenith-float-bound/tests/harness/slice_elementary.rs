//! Slice S3 harness rows (`src/elementary.rs`). Owned by slice S3 alone.
//! CONTRACT 16.S3.1 to 16.S3.3: elementary functions on `Ball`, `ln` first.
//! Oracle: tests/goldens/slices/elementary/elementary_rows.txt
//! (scripts/gen_elementary_goldens.py: python-flint arb image enclosures, mpmath sampled inside),
//! plus hand rows for domain edges, the precision ceiling and radius shrinkage.
//! COVERS: Ball::ln, Ball::log2, Ball::log10, Ball::log1p, Ball::exp, Ball::expm1, Ball::sin, Ball::cos, Ball::tan, Ball::asin, Ball::acos, Ball::atan, Ball::sinh, Ball::cosh, Ball::tanh, Ball::asinh, Ball::acosh, Ball::atanh, Ball::atan2, Ball::pow

use std::fs;

use crate::common::goldens::golden_dir;
use zenith_float_bound::ball::Ball;
use zenith_float_bound::enclosure::Enclosure;
use zenith_float_bound::error::BoundError;
use zenith_float_bound::mag::Mag;
use zenith_float_bound::policy::DomainPolicy;
use zenith_float_bound::tri::Tri;
use zenith_float_bound::MAX_PRECISION;
use zenith_float_num::{Consts, ExactNum, RoundingMode};

const GOLD_ROWS: usize = 1590;

fn num(v: i64) -> ExactNum {
    ExactNum::from(v)
}

fn ball(m: ExactNum, r: Mag, prec: usize) -> Result<Ball, String> {
    Ball::from_mid_rad(m, r, prec).map_err(|e| format!("Ball::from_mid_rad: {:?}", e))
}

fn exact(m: ExactNum, prec: usize) -> Result<Ball, String> {
    ball(m, Mag::zero(), prec)
}

/// `SIGN EXP MANT` (scripts/gen_elementary_goldens.py): value = (-1)^SIGN * MANT * 2^(EXP - bitlen(MANT)), MANT hex.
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
    // Least significant 16 hex digits (64 bits) first.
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
            return Err("unary row with a second radius".into());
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
    x: &Ball,
    y: Option<&Ball>,
    prec: usize,
    policy: &DomainPolicy,
) -> Result<Ball, BoundError> {
    match (fn_name, y) {
        ("ln", None) => x.ln(prec, policy),
        ("log2", None) => x.log2(prec, policy),
        ("log10", None) => x.log10(prec, policy),
        ("log1p", None) => x.log1p(prec, policy),
        ("exp", None) => x.exp(prec),
        ("expm1", None) => x.expm1(prec),
        ("sin", None) => x.sin(prec),
        ("cos", None) => x.cos(prec),
        ("tan", None) => x.tan(prec, policy),
        ("asin", None) => x.asin(prec, policy),
        ("acos", None) => x.acos(prec, policy),
        ("atan", None) => x.atan(prec),
        ("sinh", None) => x.sinh(prec),
        ("cosh", None) => x.cosh(prec),
        ("tanh", None) => x.tanh(prec),
        ("asinh", None) => x.asinh(prec),
        ("acosh", None) => x.acosh(prec, policy),
        ("atanh", None) => x.atanh(prec, policy),
        ("atan2", Some(y)) => x.atan2(y, prec, policy),
        ("pow", Some(y)) => x.pow(y, prec, policy),
        _ => Err(BoundError::InvalidArgument {
            op: "slice_elementary harness",
            detail: "unknown gold row function",
        }),
    }
}

enum Want {
    Ok {
        llo: ExactNum,
        hhi: ExactNum,
        tb: ExactNum,
    },
    Domain,
    AllReals,
}

struct Row {
    line: usize,
    fn_name: String,
    policy: DomainPolicy,
    prec: usize,
    x: Ball,
    y: Option<Ball>,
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
    let x = take_ball(&f, &mut i, prec)?.ok_or("missing input ball")?;
    let y = take_ball(&f, &mut i, prec)?;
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
        other => return Err(format!("line {}: outcome {:?}", line, other)),
    };
    Ok(Row {
        line,
        fn_name,
        policy,
        prec,
        x,
        y,
        want,
    })
}

fn gold_rows() -> Result<Vec<Row>, String> {
    let path = golden_dir()
        .join("slices")
        .join("elementary")
        .join("elementary_rows.txt");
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
    let got = call(&r.fn_name, &r.x, r.y.as_ref(), r.prec, &r.policy);
    match (&r.want, got) {
        (Want::Domain, Err(BoundError::Domain { .. })) => Ok(()),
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
                    "{}: rad {:?} above TB {:?} (16.S3.3)",
                    what,
                    b.rad(),
                    bound
                ));
            }
            Ok(())
        }
        (Want::Domain, got) => Err(format!("{}: want Domain, got {:?}", what, got)),
        (Want::AllReals, got) => Err(format!("{}: want all reals, got {:?}", what, got)),
        (Want::Ok { .. }, got) => Err(format!("{}: want a ball, got {:?}", what, got)),
    }
}

/// 16.S3.3: every gold row (outcome, `prec`, LLO and HHI contained, rad <= TB).
#[test]
fn elementary_gold_rows() -> Result<(), String> {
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

/// 16.S3.1: `InvalidArgument` for `prec` 0 and `MAX_PRECISION + 1`, before any domain check.
#[test]
fn elementary_bad_prec() -> Result<(), String> {
    let x = exact(num(-5), 53)?;
    for prec in [0, MAX_PRECISION + 1] {
        for pol in [DomainPolicy::Strict, DomainPolicy::Clip] {
            match x.ln(prec, &pol) {
                Err(BoundError::InvalidArgument { .. }) => {}
                got => return Err(format!("prec {} {:?}: {:?}", prec, pol, got)),
            }
        }
    }
    Ok(())
}

/// 16.S3.3 domain edges: `ln(1 +- 1)` reaches 0 (Strict `Domain`, Clip all reals, 10.2a);
/// `ln(0 +- 0)` and `ln(-1 +- 0)` are `Domain` under both policies; `ln(2 +- 1)` is a finite ball
/// containing 0 (ln 1) and ln 3 bracketed at 512 bits by the kernel (consistency; the independent
/// enclosure oracle is the gold rows).
#[test]
fn elementary_ln_domain_edges() -> Result<(), String> {
    let one_rad = Mag::finite(0x8000_0000_0000_0000, 1).map_err(|e| format!("{:?}", e))?;
    let touch = ball(num(1), one_rad, 53)?;
    match touch.ln(53, &DomainPolicy::Strict) {
        Err(BoundError::Domain { .. }) => {}
        got => return Err(format!("ln(1+-1) strict: {:?}", got)),
    }
    match touch.ln(53, &DomainPolicy::Clip) {
        Ok(b) if !b.is_informative() => {}
        got => return Err(format!("ln(1+-1) clip: {:?}", got)),
    }
    for m in [0, -1] {
        let x = exact(num(m), 53)?;
        for pol in [DomainPolicy::Strict, DomainPolicy::Clip] {
            match x.ln(53, &pol) {
                Err(BoundError::Domain { .. }) => {}
                got => return Err(format!("ln({}) {:?}: {:?}", m, pol, got)),
            }
        }
    }
    let one_rad = Mag::finite(0x8000_0000_0000_0000, 1).map_err(|e| format!("{:?}", e))?;
    let wide = ball(num(2), one_rad, 53)?
        .ln(53, &DomainPolicy::Strict)
        .map_err(|e| format!("{:?}", e))?;
    want_contains("ln(2+-1) contains ln 1", &wide, &num(0))?;
    let mut cc = Consts::new().map_err(|e| format!("Consts::new: {:?}", e))?;
    let ln3_lo = num(3).ln(512, RoundingMode::Down, &mut cc);
    let ln3_hi = num(3).ln(512, RoundingMode::Up, &mut cc);
    want_contains("ln(2+-1) contains ln 3 down", &wide, &ln3_lo)?;
    want_contains("ln(2+-1) contains ln 3 up", &wide, &ln3_hi)
}

/// 16.S3.2 ceiling: at `MAX_PRECISION` an in-domain `ln` is `Resource` (working width above the
/// ceiling), a truly out-of-domain one stays `Domain`, `ln(1)` is exact, and `MAX_PRECISION - 63`
/// already refuses (its working width is `MAX_PRECISION + 1`).
#[test]
fn elementary_ln_ceiling() -> Result<(), String> {
    let two = exact(num(2), 53)?;
    match two.ln(MAX_PRECISION, &DomainPolicy::Strict) {
        Err(BoundError::Resource { .. }) => {}
        got => return Err(format!("ln(2) at MAX_PRECISION: {:?}", got)),
    }
    match two.ln(MAX_PRECISION - 63, &DomainPolicy::Strict) {
        Err(BoundError::Resource { .. }) => {}
        got => return Err(format!("ln(2) at MAX_PRECISION - 63: {:?}", got)),
    }
    let neg = exact(num(-1), 53)?;
    match neg.ln(MAX_PRECISION, &DomainPolicy::Strict) {
        Err(BoundError::Domain { .. }) => {}
        got => return Err(format!("ln(-1) at MAX_PRECISION: {:?}", got)),
    }
    let one = exact(num(1), 53)?;
    match one.ln(MAX_PRECISION, &DomainPolicy::Strict) {
        Ok(b) if b.is_exact() && b.prec() == MAX_PRECISION => Ok(()),
        got => Err(format!("ln(1) at MAX_PRECISION: {:?}", got)),
    }
}

/// 16.S3.3 tightness in `prec`: the radius of `ln(2 +- 0)` shrinks as `prec` grows, and every
/// result contains the 512-bit kernel bracket of ln 2 (consistency; gold rows are the oracle).
#[test]
fn elementary_ln_radius_shrinks() -> Result<(), String> {
    let x = exact(num(2), 53)?;
    let mut cc = Consts::new().map_err(|e| format!("Consts::new: {:?}", e))?;
    let lo = num(2).ln(512, RoundingMode::Down, &mut cc);
    let hi = num(2).ln(512, RoundingMode::Up, &mut cc);
    let mut prev: Option<Mag> = None;
    for prec in [8, 53, 113, 256] {
        let b = x
            .ln(prec, &DomainPolicy::Strict)
            .map_err(|e| format!("prec {}: {:?}", prec, e))?;
        want_contains("ln(2) bracket lo", &b, &lo)?;
        want_contains("ln(2) bracket hi", &b, &hi)?;
        if let Some(p) = &prev {
            if b.rad() >= p {
                return Err(format!(
                    "prec {}: rad {:?} did not shrink below {:?}",
                    prec,
                    b.rad(),
                    p
                ));
            }
        }
        let (m, r, _) = b.into_parts();
        let _ = m;
        prev = Some(r);
    }
    Ok(())
}

/// 16.S3.3 exp/log family edges: exact values at 0 and 1, `log1p(-1)` is `Domain` under both
/// policies, exp overflow is all reals (10.4), exp underflow contains 0, and `log2(8)` contains 3.
#[test]
fn elementary_exp_log_edges() -> Result<(), String> {
    let zero = exact(num(0), 53)?;
    match zero.exp(53) {
        Ok(b) if b.is_exact() && b.contains(&num(1)) == Tri::True => {}
        got => return Err(format!("exp(0): {:?}", got)),
    }
    match zero.expm1(53) {
        Ok(b) if b.is_exact() && b.contains(&num(0)) == Tri::True => {}
        got => return Err(format!("expm1(0): {:?}", got)),
    }
    let neg_one = exact(num(-1), 53)?;
    for pol in [DomainPolicy::Strict, DomainPolicy::Clip] {
        match neg_one.log1p(53, &pol) {
            Err(BoundError::Domain { .. }) => {}
            got => return Err(format!("log1p(-1) {:?}: {:?}", pol, got)),
        }
    }
    // 2^65: exp of it is far past the exponent range; exp of -2^65 underflows to a ball around 0.
    let big = num(1).ldexp(65, 64, RoundingMode::ToEven);
    let big_ball = exact(big, 53)?;
    match big_ball.exp(53) {
        Ok(b) if !b.is_informative() => {}
        got => return Err(format!("exp(2^65): {:?}", got)),
    }
    let neg_big = num(0).sub_full_prec(&num(1).ldexp(65, 64, RoundingMode::ToEven));
    let under = exact(neg_big, 53)?
        .exp(53)
        .map_err(|e| format!("{:?}", e))?;
    want_contains("exp(-2^65) contains 0", &under, &num(0))?;
    let eight = exact(num(8), 53)?;
    let l = eight
        .log2(53, &DomainPolicy::Strict)
        .map_err(|e| format!("{:?}", e))?;
    want_contains("log2(8) contains 3", &l, &num(3))
}

/// 16.S3.2 ceiling for the unrestricted family: `exp(1)` at `MAX_PRECISION` is `Resource`,
/// `exp(0)` is exact there.
#[test]
fn elementary_exp_ceiling() -> Result<(), String> {
    let one = exact(num(1), 53)?;
    match one.exp(MAX_PRECISION) {
        Err(BoundError::Resource { .. }) => {}
        got => return Err(format!("exp(1) at MAX_PRECISION: {:?}", got)),
    }
    let zero = exact(num(0), 53)?;
    match zero.exp(MAX_PRECISION) {
        Ok(b) if b.is_exact() && b.prec() == MAX_PRECISION => Ok(()),
        got => Err(format!("exp(0) at MAX_PRECISION: {:?}", got)),
    }
}

/// 16.S3.4 trig edges: a peak inside the ball is contained exactly (sin over [1, 2] contains 1,
/// cos over [5/2, 7/2] contains -1), a tan pole is Domain/all-reals, asin clips, acos decreases.
#[test]
fn elementary_trig_edges() -> Result<(), String> {
    let half = Mag::finite(0x8000_0000_0000_0000, 0).map_err(|e| format!("{:?}", e))?;
    let peak = ball(num(3).div(&num(2), 64, RoundingMode::ToEven), half, 53)?;
    let s = peak.sin(53).map_err(|e| format!("{:?}", e))?;
    want_contains("sin([1,2]) contains 1", &s, &num(1))?;
    let half = Mag::finite(0x8000_0000_0000_0000, 0).map_err(|e| format!("{:?}", e))?;
    let trough = ball(num(3), half, 53)?;
    let c = trough.cos(53).map_err(|e| format!("{:?}", e))?;
    want_contains("cos([5/2,7/2]) contains -1", &c, &num(-1))?;
    let half = Mag::finite(0x8000_0000_0000_0000, 0).map_err(|e| format!("{:?}", e))?;
    let pole = ball(num(3).div(&num(2), 64, RoundingMode::ToEven), half, 53)?;
    match pole.tan(53, &DomainPolicy::Strict) {
        Err(BoundError::Domain { .. }) => {}
        got => return Err(format!("tan([1,2]) strict: {:?}", got)),
    }
    match pole.tan(53, &DomainPolicy::Clip) {
        Ok(b) if !b.is_informative() => {}
        got => return Err(format!("tan([1,2]) clip: {:?}", got)),
    }
    let two = exact(num(2), 53)?;
    match two.asin(53, &DomainPolicy::Strict) {
        Err(BoundError::Domain { .. }) => {}
        got => return Err(format!("asin(2) strict: {:?}", got)),
    }
    match two.asin(53, &DomainPolicy::Clip) {
        Err(BoundError::Domain { .. }) => {}
        got => return Err(format!("asin(2) clip: {:?}", got)),
    }
    let one = exact(num(1), 53)?;
    let a = one
        .acos(53, &DomainPolicy::Strict)
        .map_err(|e| format!("{:?}", e))?;
    if !a.is_exact() {
        return Err(format!("acos(1) not exact: {:?}", a));
    }
    Ok(())
}

/// 16.S3.4 ceiling: sin(1) at MAX_PRECISION is Resource, the all-reals sin hull and a tan pole
/// still decide exactly there.
#[test]
fn elementary_trig_ceiling() -> Result<(), String> {
    let one = exact(num(1), 53)?;
    match one.sin(MAX_PRECISION) {
        Err(BoundError::Resource { .. }) => {}
        got => return Err(format!("sin(1) at MAX_PRECISION: {:?}", got)),
    }
    let all = Ball::all_reals(53).map_err(|e| format!("{:?}", e))?;
    match all.sin(MAX_PRECISION) {
        Ok(b) if b.is_informative() && b.prec() == MAX_PRECISION => {}
        got => return Err(format!("sin(all reals) at MAX_PRECISION: {:?}", got)),
    }
    let half = Mag::finite(0x8000_0000_0000_0000, 0).map_err(|e| format!("{:?}", e))?;
    let pole = ball(num(3).div(&num(2), 64, RoundingMode::ToEven), half, 53)?;
    match pole.tan(MAX_PRECISION, &DomainPolicy::Strict) {
        Err(BoundError::Domain { .. }) => Ok(()),
        got => Err(format!("tan pole at MAX_PRECISION: {:?}", got)),
    }
}

/// 16.S3.5 hyperbolic edges: cosh over a ball containing 0 contains 1, acosh(1) is exact,
/// atanh(1) is Domain under both policies, tanh of all reals is the [-1, 1] hull, sinh overflow
/// is all reals.
#[test]
fn elementary_hyperbolic_edges() -> Result<(), String> {
    let one_rad = Mag::finite(0x8000_0000_0000_0000, 1).map_err(|e| format!("{:?}", e))?;
    let wide = ball(num(0), one_rad, 53)?;
    let c = wide.cosh(53).map_err(|e| format!("{:?}", e))?;
    want_contains("cosh(0+-1) contains 1", &c, &num(1))?;
    let one = exact(num(1), 53)?;
    let a = one
        .acosh(53, &DomainPolicy::Strict)
        .map_err(|e| format!("{:?}", e))?;
    if !a.is_exact() {
        return Err(format!("acosh(1) not exact: {:?}", a));
    }
    for pol in [DomainPolicy::Strict, DomainPolicy::Clip] {
        match one.atanh(53, &pol) {
            Err(BoundError::Domain { .. }) => {}
            got => return Err(format!("atanh(1) {:?}: {:?}", pol, got)),
        }
    }
    let all = Ball::all_reals(53).map_err(|e| format!("{:?}", e))?;
    let t = all.tanh(53).map_err(|e| format!("{:?}", e))?;
    want_contains("tanh(all reals) contains -1", &t, &num(-1))?;
    want_contains("tanh(all reals) contains 1", &t, &num(1))?;
    let big = exact(num(1).ldexp(65, 64, RoundingMode::ToEven), 53)?;
    match big.sinh(53) {
        Ok(b) if !b.is_informative() => Ok(()),
        got => Err(format!("sinh(2^65): {:?}", got)),
    }
}

/// 16.S3.5 ceiling: tanh(1) at MAX_PRECISION is Resource, the tanh hull returns there.
#[test]
fn elementary_hyperbolic_ceiling() -> Result<(), String> {
    let one = exact(num(1), 53)?;
    match one.tanh(MAX_PRECISION) {
        Err(BoundError::Resource { .. }) => {}
        got => return Err(format!("tanh(1) at MAX_PRECISION: {:?}", got)),
    }
    let all = Ball::all_reals(53).map_err(|e| format!("{:?}", e))?;
    match all.tanh(MAX_PRECISION) {
        Ok(b) if b.is_informative() && b.prec() == MAX_PRECISION => Ok(()),
        got => Err(format!("tanh(all reals) at MAX_PRECISION: {:?}", got)),
    }
}

/// 16.S3.6 binary edges: atan2 quadrants and origin, pow exact integer/zero-exponent paths and
/// the real-exponent domain rules (10.2e).
#[test]
fn elementary_binary_edges() -> Result<(), String> {
    let zero = exact(num(0), 53)?;
    let one = exact(num(1), 53)?;
    match zero.atan2(&zero, 53, &DomainPolicy::Strict) {
        Err(BoundError::Domain { .. }) => {}
        got => return Err(format!("atan2(0,0) strict: {:?}", got)),
    }
    // The exact origin rectangle minus the origin is empty: Domain under Clip too (10.2).
    match zero.atan2(&zero, 53, &DomainPolicy::Clip) {
        Err(BoundError::Domain { .. }) => {}
        got => return Err(format!("atan2(0,0) clip: {:?}", got)),
    }
    let one_rad = Mag::finite(0x8000_0000_0000_0000, 1).map_err(|e| format!("{:?}", e))?;
    let wide_y = ball(num(0), one_rad, 53)?;
    let one_rad = Mag::finite(0x8000_0000_0000_0000, 1).map_err(|e| format!("{:?}", e))?;
    let wide_x = ball(num(0), one_rad, 53)?;
    let hull = wide_y
        .atan2(&wide_x, 53, &DomainPolicy::Clip)
        .map_err(|e| format!("{:?}", e))?;
    want_contains("atan2 origin-interior clip contains 3", &hull, &num(3))?;
    want_contains("atan2 origin-interior clip contains -3", &hull, &num(-3))?;
    let q = one
        .atan2(&zero, 53, &DomainPolicy::Strict)
        .map_err(|e| format!("{:?}", e))?;
    // pi/2 = 1.5707963..., bracketed by 157/100 and 158/100 (hand bounds).
    if q.contains(&num(157).div(&num(100), 128, RoundingMode::Down)) == Tri::True
        || q.contains(&num(158).div(&num(100), 128, RoundingMode::Up)) == Tri::True
    {
        return Err(format!("atan2(1,0) not tight around pi/2: {:?}", q));
    }
    let neg_two = exact(num(-2), 53)?;
    let three = exact(num(3), 53)?;
    let p = neg_two
        .pow(&three, 53, &DomainPolicy::Strict)
        .map_err(|e| format!("{:?}", e))?;
    want_contains("pow(-2,3) contains -8", &p, &num(-8))?;
    let zz = zero
        .pow(&zero, 53, &DomainPolicy::Strict)
        .map_err(|e| format!("{:?}", e))?;
    if !zz.is_exact() || zz.contains(&num(1)) != Tri::True {
        return Err(format!("pow(0,0) not exact 1: {:?}", zz));
    }
    let four = exact(num(4), 53)?;
    let half = exact(num(1).div(&num(2), 64, RoundingMode::ToEven), 53)?;
    let r = four
        .pow(&half, 53, &DomainPolicy::Strict)
        .map_err(|e| format!("{:?}", e))?;
    want_contains("pow(4,1/2) contains 2", &r, &num(2))?;
    match neg_two.pow(&half, 53, &DomainPolicy::Clip) {
        Err(BoundError::Domain { .. }) => Ok(()),
        got => Err(format!("pow(-2,1/2) clip: {:?}", got)),
    }
}

/// 16.S3.6 ceiling: atan2(1,1) at MAX_PRECISION is Resource; the integer pow path still returns
/// there through powi working widths.
#[test]
fn elementary_binary_ceiling() -> Result<(), String> {
    let one = exact(num(1), 53)?;
    match one.atan2(&one, MAX_PRECISION, &DomainPolicy::Strict) {
        Err(BoundError::Resource { .. }) => {}
        got => return Err(format!("atan2(1,1) at MAX_PRECISION: {:?}", got)),
    }
    let two = exact(num(2), 53)?;
    let three = exact(num(3), 53)?;
    let p = two
        .pow(&three, MAX_PRECISION, &DomainPolicy::Strict)
        .map_err(|e| format!("{:?}", e))?;
    if p.prec() != MAX_PRECISION {
        return Err(format!("pow(2,3) prec at MAX_PRECISION: {:?}", p));
    }
    want_contains("pow(2,3) at MAX_PRECISION contains 8", &p, &num(8))
}

/// Direct-call rows for the three S3 functions the gold dispatch reaches only through `call`
/// (pubfn coverage counts a name only inside a `#[test]` body): exact known values.
#[test]
fn elementary_direct_log10_atan_asinh() -> Result<(), String> {
    let hundred = exact(num(100), 53)?;
    let l = hundred
        .log10(53, &DomainPolicy::Strict)
        .map_err(|e| format!("{:?}", e))?;
    want_contains("log10(100) contains 2", &l, &num(2))?;
    let zero = exact(num(0), 53)?;
    let a = zero.atan(53).map_err(|e| format!("{:?}", e))?;
    want_contains("atan(0) contains 0", &a, &num(0))?;
    let h = zero.asinh(53).map_err(|e| format!("{:?}", e))?;
    want_contains("asinh(0) contains 0", &h, &num(0))
}
