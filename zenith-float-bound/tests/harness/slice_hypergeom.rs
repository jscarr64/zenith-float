//! Slice S4a harness rows (`src/hypergeom.rs`). Owned by slice S4a alone.
//! CONTRACT 16.S4a.1 onward: hypergeometric, exponential-integral and Airy functions on `Ball`.
//! Oracle: tests/goldens/slices/hypergeom/hypergeom_rows.txt
//! (scripts/gen_hypergeom_goldens.py: python-flint arb corner brackets over the clipped input
//! rectangle, mpmath sampled inside), plus hand rows for domain edges, the precision ceiling
//! and radius shrinkage.
//! COVERS: Ball::ei, Ball::e1, Ball::expint_en, Ball::airy_ai, Ball::airy_bi, Ball::airy_ai_prime, Ball::airy_bi_prime, Ball::hyp2f1, Ball::hyp_pfq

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

const GOLD_ROWS: usize = 404;

fn num(v: i64) -> ExactNum {
    ExactNum::from(v)
}

fn ball(m: ExactNum, r: Mag, prec: usize) -> Result<Ball, String> {
    Ball::from_mid_rad(m, r, prec).map_err(|e| format!("Ball::from_mid_rad: {:?}", e))
}

fn exact(m: ExactNum, prec: usize) -> Result<Ball, String> {
    ball(m, Mag::zero(), prec)
}

fn half() -> ExactNum {
    num(1).ldexp(-1, 64, zenith_float_num::RoundingMode::ToEven)
}

fn rad_pow2(e: i64) -> Result<Mag, String> {
    // 2^e as a Mag: mantissa 0.1b, exponent e + 1.
    Mag::finite(0x8000_0000_0000_0000, e + 1).map_err(|err| format!("{:?}", err))
}

/// `SIGN EXP MANT` (scripts/gen_hypergeom_goldens.py): value = (-1)^SIGN * MANT * 2^(EXP - bitlen(MANT)), MANT hex.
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

fn take_ball(f: &[&str], i: &mut usize, prec: usize) -> Result<Ball, String> {
    let m = take_val(f, i)?;
    if f.get(*i) == Some(&"inf") {
        *i += 1;
        return Ball::all_reals(prec).map_err(|e| format!("all reals: {:?}", e));
    }
    let r = take_val(f, i)?;
    ball(m, Mag::from_exact_num(&r), prec)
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

/// A copy of a ball (`Ball` is not `Clone`), for building parameter slices in `call`.
fn clone_for_call(x: &Ball) -> Result<Ball, BoundError> {
    let rad = if x.rad().is_infinity() {
        Mag::infinity()
    } else if x.rad().is_zero() {
        Mag::zero()
    } else {
        match (x.rad().mant(), x.rad().exp()) {
            (Some(mant), Some(exp)) => Mag::finite(mant, exp)?,
            _ => Mag::infinity(),
        }
    };
    Ball::from_mid_rad(x.mid().add_full_prec(&num(0)), rad, x.prec())
}

fn bad_call() -> BoundError {
    BoundError::InvalidArgument {
        op: "slice_hypergeom harness",
        detail: "unknown gold row function or arity",
    }
}

fn call(
    fn_name: &str,
    args: &[Ball],
    prec: usize,
    policy: &DomainPolicy,
) -> Result<Ball, BoundError> {
    let a = args.first().ok_or_else(bad_call)?;
    match fn_name {
        "ei" => a.ei(prec, policy),
        "e1" => a.e1(prec, policy),
        _ if fn_name.starts_with("expint_en") => {
            let n: usize = fn_name
                .get("expint_en".len()..)
                .and_then(|s| s.parse().ok())
                .ok_or_else(bad_call)?;
            a.expint_en(n, prec, policy)
        }
        "airy_ai" => a.airy_ai(prec),
        "airy_bi" => a.airy_bi(prec),
        "airy_ai_prime" => a.airy_ai_prime(prec),
        "airy_bi_prime" => a.airy_bi_prime(prec),
        "hyp2f1" => {
            let b = args.get(1).ok_or_else(bad_call)?;
            let c = args.get(2).ok_or_else(bad_call)?;
            let z = args.get(3).ok_or_else(bad_call)?;
            a.hyp2f1(b, c, z, prec, policy)
        }
        _ if fn_name.starts_with("hyp_pfq_") => {
            let mut parts = fn_name.split('_');
            let shape = (
                parts.next(),
                parts.next(),
                parts.next().and_then(|s| s.parse::<usize>().ok()),
                parts.next().and_then(|s| s.parse::<usize>().ok()),
            );
            let (p, q) = match shape {
                (Some("hyp"), Some("pfq"), Some(p), Some(q)) => (p, q),
                _ => return Err(bad_call()),
            };
            let a_params: Vec<Ball> = args
                .iter()
                .skip(1)
                .take(p)
                .map(clone_for_call)
                .collect::<Result<Vec<Ball>, BoundError>>()?;
            let b_params: Vec<Ball> = args
                .iter()
                .skip(1 + p)
                .take(q)
                .map(clone_for_call)
                .collect::<Result<Vec<Ball>, BoundError>>()?;
            if a_params.len() != p || b_params.len() != q {
                return Err(bad_call());
            }
            a.hyp_pfq(&a_params, &b_params, prec, policy)
        }
        _ => Err(bad_call()),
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
    Resource,
}

struct Row {
    line: usize,
    fn_name: String,
    policy: DomainPolicy,
    prec: usize,
    args: Vec<Ball>,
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
    let nargs: usize = f
        .get(3)
        .ok_or("short row")?
        .parse()
        .map_err(|_| format!("line {}: nargs", line))?;
    let mut i = 4;
    let mut args = Vec::new();
    for _ in 0..nargs {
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
        .join("hypergeom")
        .join("hypergeom_rows.txt");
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
                    "{}: rad {:?} above TB {:?} (16.S4a)",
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

/// 16.S4a: every gold row (outcome, `prec`, LLO and HHI contained, rad <= TB).
#[test]
fn hypergeom_gold_rows() -> Result<(), String> {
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

/// Radius of `f(prec)` strictly shrinks over prec 8, 53, 113, 256 (shrinkage only; the
/// independent enclosure oracle is the gold rows).
fn shrink_check<F>(name: &str, mut f: F) -> Result<(), String>
where
    F: FnMut(usize) -> Result<Ball, BoundError>,
{
    let mut prev: Option<Mag> = None;
    for prec in [8, 53, 113, 256] {
        let b = f(prec).map_err(|e| format!("{} prec {}: {:?}", name, prec, e))?;
        if let Some(p) = &prev {
            if b.rad() >= p {
                return Err(format!("{} prec {}: rad did not shrink", name, prec));
            }
        }
        let (_, r, _) = b.into_parts();
        prev = Some(r);
    }
    Ok(())
}

/// 16.S4a.2/16.S4a.3: `InvalidArgument` for bad `prec` before any domain check, the ceiling
/// (`Resource` in domain, `Domain` at the pole), domain/clip edges, order cap, and radius
/// shrinkage of Ei, E1 and En.
#[test]
fn hypergeom_expint_edges() -> Result<(), String> {
    let strict = DomainPolicy::Strict;
    let clip = DomainPolicy::Clip;
    let zero = exact(num(0), 53)?;
    let one = exact(num(1), 53)?;
    for prec in [0, MAX_PRECISION + 1] {
        if !matches!(
            zero.ei(prec, &strict),
            Err(BoundError::InvalidArgument { .. })
        ) {
            return Err(format!("ei(0) prec {} not InvalidArgument first", prec));
        }
        if !matches!(
            one.e1(prec, &strict),
            Err(BoundError::InvalidArgument { .. })
        ) {
            return Err(format!("e1(1) prec {} not InvalidArgument", prec));
        }
        if !matches!(
            one.expint_en(2, prec, &strict),
            Err(BoundError::InvalidArgument { .. })
        ) {
            return Err(format!("expint_en(2, 1) prec {} not InvalidArgument", prec));
        }
    }
    // Ceiling: in-domain Resource, pole stays Domain.
    if !matches!(
        one.ei(MAX_PRECISION, &strict),
        Err(BoundError::Resource { .. })
    ) {
        return Err("ei(1) at MAX_PRECISION not Resource".to_string());
    }
    if !matches!(
        zero.ei(MAX_PRECISION, &clip),
        Err(BoundError::Domain { .. })
    ) {
        return Err("ei(0) at MAX_PRECISION not Domain".to_string());
    }
    if !matches!(
        one.e1(MAX_PRECISION, &strict),
        Err(BoundError::Resource { .. })
    ) {
        return Err("e1(1) at MAX_PRECISION not Resource".to_string());
    }
    if !matches!(
        one.expint_en(2, MAX_PRECISION, &strict),
        Err(BoundError::Resource { .. })
    ) {
        return Err("expint_en(2, 1) at MAX_PRECISION not Resource".to_string());
    }
    // Order cap is Resource.
    if !matches!(
        one.expint_en(4097, 53, &strict),
        Err(BoundError::Resource { .. })
    ) {
        return Err("expint_en order cap".to_string());
    }
    // Domain: Ei exact 0 both policies; E1/En missing (0, inf) both; reaching 0 clip all reals.
    for pol in [DomainPolicy::Strict, DomainPolicy::Clip] {
        if !matches!(zero.ei(53, &pol), Err(BoundError::Domain { .. })) {
            return Err("ei(0) domain".to_string());
        }
        if !matches!(zero.e1(53, &pol), Err(BoundError::Domain { .. })) {
            return Err("e1(0) domain".to_string());
        }
        if !matches!(zero.expint_en(0, 53, &pol), Err(BoundError::Domain { .. })) {
            return Err("expint_en(0, 0) domain".to_string());
        }
    }
    let reaching = ball(half(), rad_pow2(-1)?, 53)?;
    if !matches!(reaching.e1(53, &strict), Err(BoundError::Domain { .. })) {
        return Err("e1 reaching 0 strict".to_string());
    }
    match reaching.e1(53, &clip) {
        Ok(b) if b.rad().is_infinity() => {}
        got => return Err(format!("e1 reaching 0 clip: {:?}", got)),
    }
    match reaching.ei(53, &clip) {
        Ok(b) if b.rad().is_infinity() => {}
        got => return Err(format!("ei reaching 0 clip: {:?}", got)),
    }
    // Radius shrinks with prec.
    shrink_check("ei(1)", |prec| one.ei(prec, &strict))?;
    let neg_one = exact(num(-1), 53)?;
    shrink_check("ei(-1)", |prec| neg_one.ei(prec, &strict))?;
    shrink_check("e1(1)", |prec| one.e1(prec, &strict))?;
    shrink_check("expint_en(2, 1)", |prec| one.expint_en(2, prec, &strict))?;
    let two = exact(num(2), 53)?;
    shrink_check("expint_en(5, 2)", |prec| two.expint_en(5, prec, &strict))?;
    Ok(())
}

/// 16.S4a.2/16.S4a.4: `InvalidArgument` for bad `prec`, the ceiling, unbounded radius all
/// reals, and radius shrinkage on both half-lines (subdivision and monotone endpoints).
#[test]
fn hypergeom_airy_edges() -> Result<(), String> {
    let one = exact(num(1), 53)?;
    for prec in [0, MAX_PRECISION + 1] {
        if !matches!(one.airy_ai(prec), Err(BoundError::InvalidArgument { .. })) {
            return Err(format!("airy_ai(1) prec {} not InvalidArgument", prec));
        }
        if !matches!(
            one.airy_bi_prime(prec),
            Err(BoundError::InvalidArgument { .. })
        ) {
            return Err(format!(
                "airy_bi_prime(1) prec {} not InvalidArgument",
                prec
            ));
        }
    }
    if !matches!(one.airy_ai(MAX_PRECISION), Err(BoundError::Resource { .. })) {
        return Err("airy_ai(1) at MAX_PRECISION not Resource".to_string());
    }
    if !matches!(one.airy_bi(MAX_PRECISION), Err(BoundError::Resource { .. })) {
        return Err("airy_bi(1) at MAX_PRECISION not Resource".to_string());
    }
    let all = Ball::all_reals(53).map_err(|e| format!("{:?}", e))?;
    match all.airy_ai(53) {
        Ok(b) if b.rad().is_infinity() && b.prec() == 53 => {}
        got => return Err(format!("airy_ai(all reals): {:?}", got)),
    }
    match all.airy_bi_prime(53) {
        Ok(b) if b.rad().is_infinity() => {}
        got => return Err(format!("airy_bi_prime(all reals): {:?}", got)),
    }
    let neg_two = exact(num(-2), 53)?;
    let neg_five = exact(num(-5), 53)?;
    shrink_check("airy_ai(-2)", |prec| neg_two.airy_ai(prec))?;
    shrink_check("airy_bi(1)", |prec| one.airy_bi(prec))?;
    shrink_check("airy_ai_prime(-5)", |prec| neg_five.airy_ai_prime(prec))?;
    let two = exact(num(2), 53)?;
    shrink_check("airy_bi_prime(2)", |prec| two.airy_bi_prime(prec))?;
    // A wide negative ball still encloses the endpoint values (subdivision hull).
    let wide = ball(num(-2), rad_pow2(-1)?, 53)?;
    let b = wide
        .airy_ai(53)
        .map_err(|e| format!("airy_ai(-2 +- 1/2): {:?}", e))?;
    let at_lo = exact(
        num(-5).ldexp(-1, 64, zenith_float_num::RoundingMode::ToEven),
        53,
    )?
    .airy_ai(113)
    .map_err(|e| format!("airy_ai(-5/2): {:?}", e))?;
    if b.contains(at_lo.mid()) != Tri::True {
        return Err("airy_ai wide ball misses Ai(-5/2) midpoint".to_string());
    }
    Ok(())
}

/// 16.S4a.2/16.S4a.5: `InvalidArgument` for bad `prec` before domain checks, exact specials at
/// the ceiling, in-domain ceiling `Resource`, domain/clip/resource edges, and radius shrinkage
/// in the exact-point, series, Pfaff and connection regions (shrink balls have radius 2^-300
/// so the input radius does not dominate the prec rounding).
#[test]
fn hypergeom_hyp2f1_edges() -> Result<(), String> {
    let strict = DomainPolicy::Strict;
    let clip = DomainPolicy::Clip;
    let zero = exact(num(0), 53)?;
    let one = exact(num(1), 53)?;
    let two = exact(num(2), 53)?;
    let three = exact(num(3), 53)?;
    let half_ball = exact(half(), 53)?;
    for prec in [0, MAX_PRECISION + 1] {
        if !matches!(
            zero.hyp2f1(&one, &zero, &two, prec, &strict),
            Err(BoundError::InvalidArgument { .. })
        ) {
            return Err(format!(
                "hyp2f1 special prec {} not InvalidArgument first",
                prec
            ));
        }
    }
    match zero.hyp2f1(&one, &zero, &two, MAX_PRECISION, &strict) {
        Ok(b) if b.is_exact() && b.prec() == MAX_PRECISION && b.contains(&num(1)) == Tri::True => {}
        got => return Err(format!("hyp2f1(0,1;0;2) at MAX_PRECISION: {:?}", got)),
    }
    if !matches!(
        one.hyp2f1(&one, &two, &half_ball, MAX_PRECISION, &strict),
        Err(BoundError::Resource { .. })
    ) {
        return Err("hyp2f1(1,1;2;1/2) at MAX_PRECISION not Resource".to_string());
    }
    for pol in [DomainPolicy::Strict, DomainPolicy::Clip] {
        if !matches!(
            one.hyp2f1(&one, &zero, &half_ball, 53, &pol),
            Err(BoundError::Domain { .. })
        ) {
            return Err("hyp2f1 c pole domain".to_string());
        }
        if !matches!(
            one.hyp2f1(&one, &two, &two, 53, &pol),
            Err(BoundError::Domain { .. })
        ) {
            return Err("hyp2f1 z > 1 domain".to_string());
        }
        if !matches!(
            one.hyp2f1(&one, &two, &one, 53, &pol),
            Err(BoundError::Domain { .. })
        ) {
            return Err("hyp2f1 z = 1 divergent domain".to_string());
        }
    }
    let a_neg = ball(
        num(-1).ldexp(-1, 64, zenith_float_num::RoundingMode::ToEven),
        rad_pow2(-10)?,
        53,
    )?;
    let z_near_one = ball(
        num(15).ldexp(-4, 64, zenith_float_num::RoundingMode::ToEven),
        rad_pow2(-8)?,
        53,
    )?;
    if !matches!(
        a_neg.hyp2f1(&one, &two, &z_near_one, 53, &strict),
        Err(BoundError::Resource { .. })
    ) {
        return Err("hyp2f1 near 1 not Resource".to_string());
    }
    let z_straddle = ball(num(-15), rad_pow2(-1)?, 53)?;
    if !matches!(
        one.hyp2f1(&two, &three, &z_straddle, 53, &strict),
        Err(BoundError::Resource { .. })
    ) {
        return Err("hyp2f1 straddling -15 not Resource".to_string());
    }
    let z_clip = ball(num(1), rad_pow2(-8)?, 53)?;
    if !matches!(
        a_neg.hyp2f1(&one, &two, &z_clip, 53, &clip),
        Err(BoundError::Resource { .. })
    ) {
        return Err("hyp2f1 clip above 1 not Resource".to_string());
    }
    if !matches!(
        a_neg.hyp2f1(&one, &two, &z_clip, 53, &strict),
        Err(BoundError::Domain { .. })
    ) {
        return Err("hyp2f1 strict above 1 not Domain".to_string());
    }
    let neg_one = exact(num(-1), 53)?;
    shrink_check("hyp2f1(1,1;2;-1)", |prec| {
        one.hyp2f1(&one, &two, &neg_one, prec, &strict)
    })?;
    let a_ball = ball(half(), rad_pow2(-300)?, 53)?;
    let b_ball = ball(
        num(3).ldexp(-1, 64, zenith_float_num::RoundingMode::ToEven),
        rad_pow2(-300)?,
        53,
    )?;
    let c_ball = ball(
        num(5).ldexp(-2, 64, zenith_float_num::RoundingMode::ToEven),
        rad_pow2(-300)?,
        53,
    )?;
    let z_half = ball(half(), rad_pow2(-300)?, 53)?;
    shrink_check("hyp2f1 series ball", |prec| {
        a_ball.hyp2f1(&b_ball, &c_ball, &z_half, prec, &strict)
    })?;
    let z_pfaff = ball(num(-2), rad_pow2(-300)?, 53)?;
    shrink_check("hyp2f1 Pfaff ball", |prec| {
        one.hyp2f1(&two, &three, &z_pfaff, prec, &strict)
    })?;
    let b_conn = ball(
        num(5).ldexp(-2, 64, zenith_float_num::RoundingMode::ToEven),
        rad_pow2(-300)?,
        53,
    )?;
    let c_conn = ball(
        num(5).ldexp(-1, 64, zenith_float_num::RoundingMode::ToEven),
        rad_pow2(-300)?,
        53,
    )?;
    let z_conn = ball(num(-20), rad_pow2(-300)?, 53)?;
    shrink_check("hyp2f1 connection ball", |prec| {
        a_ball.hyp2f1(&b_conn, &c_conn, &z_conn, prec, &strict)
    })?;
    Ok(())
}

/// 16.S4a.2/16.S4a.6: `InvalidArgument` for bad `prec` first, exact specials at the ceiling,
/// parameter cap, divergent `p > q + 1`, continuation `Resource`, and radius shrinkage in the
/// entire and unit-disk series regions.
#[test]
fn hypergeom_pfq_edges() -> Result<(), String> {
    let strict = DomainPolicy::Strict;
    let clip = DomainPolicy::Clip;
    let zero = exact(num(0), 53)?;
    let one = exact(num(1), 53)?;
    let two = exact(num(2), 53)?;
    let half_ball = exact(half(), 53)?;
    for prec in [0, MAX_PRECISION + 1] {
        if !matches!(
            two.hyp_pfq(
                std::slice::from_ref(&zero),
                std::slice::from_ref(&zero),
                prec,
                &strict
            ),
            Err(BoundError::InvalidArgument { .. })
        ) {
            return Err(format!(
                "hyp_pfq special prec {} not InvalidArgument first",
                prec
            ));
        }
    }
    match two.hyp_pfq(
        std::slice::from_ref(&zero),
        std::slice::from_ref(&zero),
        MAX_PRECISION,
        &strict,
    ) {
        Ok(b) if b.is_exact() && b.prec() == MAX_PRECISION && b.contains(&num(1)) == Tri::True => {}
        got => return Err(format!("hyp_pfq a_i = 0 at MAX_PRECISION: {:?}", got)),
    }
    if !matches!(
        one.hyp_pfq(
            std::slice::from_ref(&one),
            std::slice::from_ref(&two),
            MAX_PRECISION,
            &strict
        ),
        Err(BoundError::Resource { .. })
    ) {
        return Err("hyp_pfq 1F1 at MAX_PRECISION not Resource".to_string());
    }
    let many: Vec<Ball> = (0..65)
        .map(|_| exact(num(1), 53))
        .collect::<Result<Vec<Ball>, String>>()?;
    if !matches!(
        half_ball.hyp_pfq(&many, &[], 53, &strict),
        Err(BoundError::Resource { .. })
    ) {
        return Err("hyp_pfq parameter cap".to_string());
    }
    let div_params = [exact(num(1), 53)?, exact(num(2), 53)?];
    if !matches!(
        half_ball.hyp_pfq(&div_params, &[], 53, &clip),
        Err(BoundError::Domain { .. })
    ) {
        return Err("hyp_pfq divergent domain".to_string());
    }
    let around_zero = ball(num(0), rad_pow2(-8)?, 53)?;
    if !matches!(
        around_zero.hyp_pfq(&div_params, &[], 53, &strict),
        Err(BoundError::Domain { .. })
    ) {
        return Err("hyp_pfq divergent containing 0 strict".to_string());
    }
    match around_zero.hyp_pfq(&div_params, &[], 53, &clip) {
        Ok(b) if b.is_exact() && b.contains(&num(1)) == Tri::True => {}
        got => return Err(format!("hyp_pfq divergent containing 0 clip: {:?}", got)),
    }
    let neg_two = exact(num(-2), 53)?;
    let cont_a = [exact(num(1), 53)?, exact(half(), 53)?, exact(num(3), 53)?];
    let cont_b = [exact(num(2), 53)?, exact(num(5), 53)?];
    if !matches!(
        neg_two.hyp_pfq(&cont_a, &cont_b, 53, &strict),
        Err(BoundError::Resource { .. })
    ) {
        return Err("hyp_pfq continuation not Resource".to_string());
    }
    let b_three_half = exact(
        num(3).ldexp(-1, 64, zenith_float_num::RoundingMode::ToEven),
        53,
    )?;
    shrink_check("hyp_pfq 0F1(2)", |prec| {
        two.hyp_pfq(&[], std::slice::from_ref(&b_three_half), prec, &strict)
    })?;
    shrink_check("hyp_pfq 1F1(1)", |prec| {
        one.hyp_pfq(
            std::slice::from_ref(&one),
            std::slice::from_ref(&two),
            prec,
            &strict,
        )
    })?;
    let a_params = [
        exact(num(1), 53)?,
        exact(half(), 53)?,
        exact(
            num(3).ldexp(-1, 64, zenith_float_num::RoundingMode::ToEven),
            53,
        )?,
    ];
    let b_params = [
        exact(num(2), 53)?,
        exact(
            num(5).ldexp(-2, 64, zenith_float_num::RoundingMode::ToEven),
            53,
        )?,
    ];
    shrink_check("hyp_pfq 3F2(1/2)", |prec| {
        half_ball.hyp_pfq(&a_params, &b_params, prec, &strict)
    })?;
    Ok(())
}
