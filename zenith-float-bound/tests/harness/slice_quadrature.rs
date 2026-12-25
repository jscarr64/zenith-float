//! Slice S5 harness rows (`src/quadrature.rs`). Owned by slice S5 alone.
//! CONTRACT 16.S5.1 to 16.S5.5: certified quadrature, adaptive interval baseline and
//! adaptive Boole's rule with a caller-supplied sixth-derivative bound.
//! Oracle: tests/goldens/slices/quadrature/quadrature_rows.txt
//! (scripts/gen_quadrature_goldens.py: analytic closed forms at mpmath dps 60, mpmath 1.3.0,
//! cross-checked against mpmath quad; the generator selftest also pins the Boole remainder
//! constant and the sixth-derivative bounds supplied below), plus hand rows for radius
//! shrinkage, domain propagation, budget refusals and the precision ceiling.
//! COVERS: quadrature::integrate, quadrature::integrate_boole, Default for QuadOpts, Eq for Panel, Ord for Panel, PartialEq for Panel, PartialOrd for Panel

use std::fs;

use crate::common::goldens::golden_dir;
use zenith_float_bound::ball::Ball;
use zenith_float_bound::enclosure::Enclosure;
use zenith_float_bound::error::{BoundError, BoundResult};
use zenith_float_bound::mag::Mag;
use zenith_float_bound::policy::DomainPolicy;
use zenith_float_bound::quadrature::{integrate, integrate_boole, QuadOpts};
use zenith_float_bound::tri::Tri;
use zenith_float_bound::{Precision, MAX_PRECISION};
use zenith_float_num::{Consts, ExactNum, Radix, RoundingMode};

const TOP: u64 = 0x8000_0000_0000_0000;
const GOLD_ROWS: usize = 5;

type Integrand = fn(&Ball, Precision) -> BoundResult<Ball>;

fn num(v: i64) -> ExactNum {
    ExactNum::from(v)
}

fn half() -> ExactNum {
    num(1).ldexp(-1, 64, RoundingMode::ToEven)
}

fn exact(v: ExactNum, prec: Precision) -> BoundResult<Ball> {
    Ball::exact(v, prec)
}

// Integrands. Each meets the enclosure obligation: the returned ball contains f(x) for every
// x in the input ball (elementary and arithmetic enclosures of slices S1/S3).
fn f_exp(x: &Ball, prec: Precision) -> BoundResult<Ball> {
    x.exp(prec)
}

fn f_sin(x: &Ball, prec: Precision) -> BoundResult<Ball> {
    x.sin(prec)
}

fn f_recip(x: &Ball, prec: Precision) -> BoundResult<Ball> {
    let one = exact(num(1), prec)?;
    x.sqr(prec)?.add(&one, prec)?.inv(prec)
}

fn f_sqrt(x: &Ball, prec: Precision) -> BoundResult<Ball> {
    x.sqrt(prec, &DomainPolicy::Strict)
}

fn f_peaked(x: &Ball, prec: Precision) -> BoundResult<Ball> {
    let centre = exact(half(), prec)?;
    let one = exact(num(1), prec)?;
    exact(num(0), prec)?
        .add(x, prec)?
        .sub(&centre, prec)?
        .sqr(prec)?
        .mul_exact(&num(100), prec)?
        .add(&one, prec)?
        .inv(prec)
}

fn f_ln(x: &Ball, prec: Precision) -> BoundResult<Ball> {
    x.ln(prec, &DomainPolicy::Strict)
}

/// A constant sixth-derivative bound closure. Bounds on [0, 1] (generator selftest):
/// exp^(6) = e^x <= 3; sin^(6) = -sin x, |.| <= 1; (1 / (1 + x^2))^(6) has |.| <= 720
/// (value -720 at 0, sampled maximum 720); peaked = g(10 (x - 1/2)) with g = 1 / (1 + u^2),
/// so |f^(6)| = 10^6 |g^(6)| <= 720 * 10^6.
fn const_bound(v: i64) -> impl Fn(&Ball, Precision) -> BoundResult<Mag> {
    move |_panel, _prec| Ok(Mag::from_exact_num(&num(v)))
}

fn gold_rows() -> Result<Vec<(String, ExactNum)>, String> {
    let path = golden_dir()
        .join("slices")
        .join("quadrature")
        .join("quadrature_rows.txt");
    let text = fs::read_to_string(&path).map_err(|e| format!("read {path:?}: {e}"))?;
    let mut rows = Vec::new();
    for line in text.lines() {
        if line.starts_with('#') || line.is_empty() {
            continue;
        }
        let mut parts = line.split_whitespace();
        let name = parts.next().ok_or("gold row without a name")?;
        let value = parts.next().ok_or("gold row without a value")?;
        if parts.next().is_some() {
            return Err(format!("gold row {line:?} has extra fields"));
        }
        let mut cc = Consts::new().map_err(|e| format!("Consts::new: {e:?}"))?;
        let v = ExactNum::parse(value, Radix::Dec, 256, RoundingMode::ToEven, &mut cc);
        if v.is_nan() || v.is_inf() {
            return Err(format!("gold value {value} did not parse"));
        }
        rows.push((name.to_string(), v));
    }
    if rows.len() != GOLD_ROWS {
        return Err(format!("{} gold rows, want {GOLD_ROWS}", rows.len()));
    }
    Ok(rows)
}

fn gold<'a>(rows: &'a [(String, ExactNum)], name: &str) -> Result<&'a ExactNum, String> {
    rows.iter()
        .find(|(n, _)| n == name)
        .map(|(_, v)| v)
        .ok_or_else(|| format!("no gold row {name}"))
}

fn want_contains(what: &str, b: &Ball, x: &ExactNum) -> Result<(), String> {
    match b.contains(x) {
        Tri::True => Ok(()),
        t @ (Tri::False | Tri::Unknown) => Err(format!(
            "{what}: {b:?} does not contain the oracle value ({t:?})"
        )),
    }
}

/// `rad <= 2^e`.
fn want_rad_le(what: &str, b: &Ball, e: i64) -> Result<(), String> {
    let bound = Mag::finite(TOP, e + 1).map_err(|err| format!("{err:?}"))?;
    if *b.rad() <= bound {
        Ok(())
    } else {
        Err(format!("{what}: radius {:?} above 2^{e}", b.rad()))
    }
}

fn opts(max_panels: usize) -> QuadOpts {
    let mut o = QuadOpts::default();
    o.max_panels = max_panels;
    o
}

#[test]
fn gold_rows_boole_prec53() -> Result<(), String> {
    let rows = gold_rows()?;
    let (a, b) = (num(0), num(1));
    let cases: [(&str, Integrand, i64); 4] = [
        ("exp", f_exp, 3),
        ("sin", f_sin, 1),
        ("recip", f_recip, 720),
        ("peaked", f_peaked, 720_000_000),
    ];
    for (name, f, bound) in cases {
        let got = integrate_boole(f, const_bound(bound), &a, &b, 53, &QuadOpts::default())
            .map_err(|e| format!("boole {name}: {e:?}"))?;
        if got.prec() != 53 {
            return Err(format!("boole {name}: prec {} kept, want 53", got.prec()));
        }
        want_contains(name, &got, gold(&rows, name)?)?;
        want_rad_le(name, &got, -50)?;
    }
    Ok(())
}

#[test]
fn gold_rows_baseline() -> Result<(), String> {
    // The interval baseline at low prec, including sqrt (singular derivative at 0, where
    // Boole's rule does not apply) and the peaked integrand (adaptive concentration).
    let rows = gold_rows()?;
    let (a, b) = (num(0), num(1));
    let cases: [(&str, Integrand, Precision, i64); 5] = [
        ("exp", f_exp, 8, -7),
        ("sin", f_sin, 8, -7),
        ("recip", f_recip, 8, -7),
        ("sqrt", f_sqrt, 8, -7),
        ("peaked", f_peaked, 8, -8),
    ];
    for (name, f, prec, rad_exp) in cases {
        let got = integrate(f, &a, &b, prec, &QuadOpts::default())
            .map_err(|e| format!("baseline {name}: {e:?}"))?;
        if got.prec() != prec {
            return Err(format!("baseline {name}: prec not kept"));
        }
        want_contains(name, &got, gold(&rows, name)?)?;
        want_rad_le(name, &got, rad_exp)?;
    }
    Ok(())
}

#[test]
fn radius_shrinks_with_prec() -> Result<(), String> {
    let rows = gold_rows()?;
    let want = gold(&rows, "exp")?;
    let (a, b) = (num(0), num(1));
    let coarse = integrate_boole(f_exp, const_bound(3), &a, &b, 32, &QuadOpts::default())
        .map_err(|e| format!("{e:?}"))?;
    let fine = integrate_boole(f_exp, const_bound(3), &a, &b, 64, &QuadOpts::default())
        .map_err(|e| format!("{e:?}"))?;
    want_contains("boole32", &coarse, want)?;
    want_contains("boole64", &fine, want)?;
    want_rad_le("boole32", &coarse, -29)?;
    want_rad_le("boole64", &fine, -61)?;
    if !(fine.rad() < coarse.rad()) {
        return Err(format!(
            "boole radius did not shrink: {:?} -> {:?}",
            coarse.rad(),
            fine.rad()
        ));
    }
    let coarse = integrate(f_exp, &a, &b, 6, &QuadOpts::default()).map_err(|e| format!("{e:?}"))?;
    let fine = integrate(f_exp, &a, &b, 8, &QuadOpts::default()).map_err(|e| format!("{e:?}"))?;
    want_contains("baseline6", &coarse, want)?;
    want_contains("baseline8", &fine, want)?;
    if !(fine.rad() < coarse.rad()) {
        return Err(format!(
            "baseline radius did not shrink: {:?} -> {:?}",
            coarse.rad(),
            fine.rad()
        ));
    }
    Ok(())
}

#[test]
fn reversed_zero_and_constant() -> Result<(), String> {
    let rows = gold_rows()?;
    let (a, b) = (num(0), num(1));
    // Reversed limits negate.
    let got = integrate_boole(f_exp, const_bound(3), &b, &a, 53, &QuadOpts::default())
        .map_err(|e| format!("{e:?}"))?;
    let neg = num(0).sub_full_prec(gold(&rows, "exp")?);
    want_contains("reversed", &got, &neg)?;
    want_rad_le("reversed", &got, -50)?;
    // Empty interval is exactly zero at MAX_PRECISION and the integrand is not called.
    let got = integrate(
        |_x: &Ball, _p: Precision| {
            Err(BoundError::Domain {
                op: "test integrand",
                detail: "must not be called",
            })
        },
        &a,
        &a,
        MAX_PRECISION,
        &QuadOpts::default(),
    )
    .map_err(|e| format!("{e:?}"))?;
    if !got.is_exact() || !got.mid().is_zero() || got.prec() != MAX_PRECISION {
        return Err(format!("empty interval: {got:?}, want exact 0 at MAX"));
    }
    // Constant integrand: one panel already meets the target.
    let three = num(3);
    for got in [
        integrate(
            |_x: &Ball, p: Precision| exact(num(2), p),
            &a,
            &three,
            53,
            &QuadOpts::default(),
        ),
        integrate_boole(
            |_x: &Ball, p: Precision| exact(num(2), p),
            const_bound(0),
            &a,
            &three,
            53,
            &QuadOpts::default(),
        ),
    ] {
        let got = got.map_err(|e| format!("{e:?}"))?;
        want_contains("constant", &got, &num(6))?;
        want_rad_le("constant", &got, -50)?;
    }
    Ok(())
}

#[test]
fn domain_propagates() -> Result<(), String> {
    let (a, b) = (num(0), num(1));
    // ln Strict over a panel reaching 0: Domain, op renamed to the public entry point.
    match integrate(f_ln, &a, &b, 53, &QuadOpts::default()) {
        Err(BoundError::Domain {
            op: "quadrature::integrate",
            ..
        }) => {}
        other => return Err(format!("baseline ln: {other:?}, want Domain")),
    }
    match integrate_boole(f_ln, const_bound(1), &a, &b, 53, &QuadOpts::default()) {
        Err(BoundError::Domain {
            op: "quadrature::integrate_boole",
            ..
        }) => {}
        other => return Err(format!("boole ln: {other:?}, want Domain")),
    }
    // A bound closure refusal propagates with detail kept.
    let no_bound = |_panel: &Ball, _p: Precision| {
        Err(BoundError::Domain {
            op: "test bound",
            detail: "no bound here",
        })
    };
    match integrate_boole(f_exp, no_bound, &a, &b, 53, &QuadOpts::default()) {
        Err(BoundError::Domain {
            op: "quadrature::integrate_boole",
            detail: "no bound here",
        }) => {}
        other => return Err(format!("bound refusal: {other:?}, want Domain kept")),
    }
    Ok(())
}

#[test]
fn budget_refusals() -> Result<(), String> {
    // The internal Panel heap ordering (largest contribution radius first) is what spends
    // the budget; QuadOpts::default() is the 65536-panel budget the gold rows run under.
    if QuadOpts::default().max_panels != 65536 {
        return Err(String::from("QuadOpts default max_panels changed"));
    }
    let (a, b) = (num(0), num(1));
    // Baseline first-order convergence cannot reach prec 53 in 8 panels: honest Resource.
    match integrate(f_exp, &a, &b, 53, &opts(8)) {
        Err(BoundError::Resource {
            op: "quadrature::integrate",
            ..
        }) => {}
        other => return Err(format!("baseline budget: {other:?}, want Resource")),
    }
    match integrate_boole(f_exp, const_bound(3), &a, &b, 64, &opts(2)) {
        Err(BoundError::Resource {
            op: "quadrature::integrate_boole",
            ..
        }) => {}
        other => return Err(format!("boole budget: {other:?}, want Resource")),
    }
    match integrate(f_exp, &a, &b, 53, &opts(0)) {
        Err(BoundError::InvalidArgument { .. }) => {}
        other => return Err(format!("max_panels 0: {other:?}, want InvalidArgument")),
    }
    match integrate(f_exp, &a, &b, 53, &opts((1 << 24) + 1)) {
        Err(BoundError::Resource { .. }) => {}
        other => return Err(format!("max_panels cap: {other:?}, want Resource")),
    }
    Ok(())
}

#[test]
fn ceiling_and_invalid() -> Result<(), String> {
    let (a, b) = (num(0), num(1));
    let nan = ExactNum::nan(Some(zenith_float_num::Error::InvalidArgument));
    let inf = num(1).div(&num(0), 64, RoundingMode::ToEven);
    if !inf.is_inf() {
        return Err(String::from("1/0 should be infinite in this harness"));
    }
    // prec checked first, even against a NaN endpoint.
    for prec in [0, MAX_PRECISION + 1] {
        match integrate(f_exp, &nan, &b, prec, &QuadOpts::default()) {
            Err(BoundError::InvalidArgument {
                op: "quadrature::integrate",
                ..
            }) => {}
            other => return Err(format!("prec {prec}: {other:?}, want InvalidArgument")),
        }
    }
    // At and near the ceiling the working width prec + 64 exceeds MAX_PRECISION: Resource,
    // never a capped width (the empty interval above is the exact exception).
    for prec in [MAX_PRECISION, MAX_PRECISION - 63] {
        match integrate(f_exp, &a, &b, prec, &QuadOpts::default()) {
            Err(BoundError::Resource { .. }) => {}
            other => return Err(format!("ceiling prec {prec}: {other:?}, want Resource")),
        }
        match integrate_boole(f_exp, const_bound(3), &a, &b, prec, &QuadOpts::default()) {
            Err(BoundError::Resource { .. }) => {}
            other => {
                return Err(format!(
                    "boole ceiling prec {prec}: {other:?}, want Resource"
                ))
            }
        }
    }
    for bad in [&nan, &inf] {
        match integrate(f_exp, bad, &b, 53, &QuadOpts::default()) {
            Err(BoundError::Representation { .. }) => {}
            other => return Err(format!("bad endpoint: {other:?}, want Representation")),
        }
    }
    Ok(())
}
