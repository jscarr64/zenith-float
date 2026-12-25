//! Slice S3: Elementary functions on `Ball` (CONTRACT 16.S3.1 to 16.S3.3): `ln` first, then the exp/log,
//! trigonometric, hyperbolic and binary (`atan2`, `pow`) families in later commits of this slice.
//!
//! Owner: slice S3. Only that slice edits this file.
//! Every enclosure is built from a certified interval `[L, H]` for the image of the (clipped) input ball:
//! a monotone function is evaluated at the outward-rounded endpoints with directed rounding (`Down` for
//! the lower end, `Up` for the upper end) through the zenith-float-num kernel, whose elementary
//! operations are correctly rounded in every rounding mode (Ziv retry; each kernel documents
//! `Accuracy: correctly-rounded`), so `f_down(lo) <= f(lo)` and `f(hi) <= f_up(hi)` hold exactly.
//! The result is `round((L + H) / 2, prec) +- max(H - mid, mid - L)` rounded outward, as in slice S4b.
//! No heuristic radius is used anywhere. Contract text: `docs/CONTRACT.md` section "Slice S3";
//! harness rows: `tests/harness/slice_elementary.rs`; goldens: `tests/goldens/slices/elementary/`;
//! mutants: `tools/mutants/manifest.d/elementary.txt`.

use core::cmp::Ordering;

use zenith_float_num::working_width::WorkingWidth;
use zenith_float_num::{Consts, ExactNum, RoundingMode, EXPONENT_MIN};

use crate::ball::Ball;
use crate::error::{BoundError, BoundResult};
use crate::mag::Mag;
use crate::policy::DomainPolicy;
use crate::precision::{Precision, MAX_PRECISION, MIN_PRECISION};

/// Every Ball midpoint rounds to nearest, ties to even (CONTRACT 15.1, O19).
const MID_RM: RoundingMode = RoundingMode::ToEven;
/// Guard bits of the working precision over `prec` (16.S3.2). The kernel evaluations run at
/// `prec + GUARD_BITS`; zenith-float-num has no working-width elementary forms, so a working width
/// above `MAX_PRECISION` is an honest `Resource`, never a capped or wrong value (16.S3.2).
const GUARD_BITS: Precision = 64;
/// Endpoints `m +- r` are computed exactly when the exponents of `m` and `r` differ by at most this;
/// otherwise they are rounded outward at `prec + 2 * GUARD_BITS` bits (as in slice S4b).
const EXACT_GAP: i64 = 1 << 16;
/// `0.1b` as a `Mag`/`from_mag_parts` mantissa.
const TOP: u64 = 0x8000_0000_0000_0000;

impl Ball {
    /// Natural logarithm of the ball, domain `(0, inf)` (CONTRACT 10.2b, 16.S3.3). `Strict` returns
    /// `Domain` when any point of the ball is `<= 0`; `Clip` returns `Domain` when the ball misses
    /// `(0, inf)` and the all-reals ball when it reaches `0` (the image is unbounded below, 10.2a).
    /// `ln(1 +- 0)` is exactly `0 +- 0` at every valid `prec`, including `MAX_PRECISION`.
    ///
    /// # Errors
    /// `InvalidArgument` when `prec` is outside `MIN_PRECISION..=MAX_PRECISION` (checked first);
    /// `Domain` per `policy`; `Resource` when the working precision `prec + 64` exceeds
    /// `MAX_PRECISION` and no exact value applies (16.S3.2).
    pub fn ln(&self, prec: Precision, policy: &DomainPolicy) -> BoundResult<Ball> {
        const OP: &str = "Ball::ln";
        check_prec(OP, prec)?;
        if self.rad().is_zero() && cmp(self.mid(), &num(1)) == Some(Ordering::Equal) {
            return Ball::exact(num(0), prec);
        }
        let (lo_sign, hi_sign) = endpoint_signs(self, 0);
        if hi_sign != Ordering::Greater {
            return Err(domain(OP, "the ball misses (0, inf)"));
        }
        if lo_sign != Ordering::Greater {
            return unbounded(OP, prec, is_strict(policy));
        }
        let wp = working_prec(OP, prec)?;
        let (lo, hi) = endpoints(OP, self, prec)?.ok_or_else(|| resource(OP, "unbounded input"))?;
        if !is_positive(&lo) || !is_positive(&hi) {
            return Err(resource(
                OP,
                "endpoint cannot be represented inside (0, inf)",
            ));
        }
        let mut cc = consts(OP)?;
        let l = lo.ln(wp, RoundingMode::Down, &mut cc);
        let h = hi.ln(wp, RoundingMode::Up, &mut cc);
        result_interval(OP, &l, &h, prec)
    }
}

fn check_prec(op: &'static str, prec: Precision) -> BoundResult<()> {
    if (MIN_PRECISION..=MAX_PRECISION).contains(&prec) {
        Ok(())
    } else {
        Err(BoundError::InvalidArgument {
            op,
            detail: "prec outside MIN_PRECISION..=MAX_PRECISION",
        })
    }
}

fn domain(op: &'static str, detail: &'static str) -> BoundError {
    BoundError::Domain { op, detail }
}

fn resource(op: &'static str, detail: &'static str) -> BoundError {
    BoundError::Resource { op, detail }
}

fn is_strict(policy: &DomainPolicy) -> bool {
    match policy {
        DomainPolicy::Strict => true,
        DomainPolicy::Clip => false,
    }
}

/// `Strict`: `Domain`; `Clip`: all reals (CONTRACT 10.2a, an unbounded image).
fn unbounded(op: &'static str, prec: Precision, strict: bool) -> BoundResult<Ball> {
    if strict {
        Err(domain(op, "input reaches outside the domain"))
    } else {
        Ball::all_reals(prec)
    }
}

/// The working precision `prec + GUARD_BITS`; `Resource` when it exceeds the ceiling (16.S3.2).
/// The caller has already checked `prec <= MAX_PRECISION` and decided the domain exactly, so a
/// truly out-of-domain ball at the ceiling stays `Domain` and an in-domain one is never a wrong value.
fn working_prec(op: &'static str, prec: Precision) -> BoundResult<Precision> {
    match prec.checked_add(GUARD_BITS) {
        Some(wp) if wp <= MAX_PRECISION => Ok(wp),
        Some(_) | None => Err(resource(
            op,
            "working precision prec + 64 exceeds MAX_PRECISION",
        )),
    }
}

fn consts(op: &'static str) -> BoundResult<Consts> {
    Consts::new().map_err(|_| resource(op, "zf constants cache"))
}

fn num(v: i64) -> ExactNum {
    ExactNum::from(v)
}

fn finite(x: &ExactNum) -> bool {
    !x.is_nan() && !x.is_inf()
}

fn is_positive(x: &ExactNum) -> bool {
    finite(x) && !x.is_zero() && !x.is_negative()
}

/// `a` compared with `b`; `None` when either is NaN.
fn cmp(a: &ExactNum, b: &ExactNum) -> Option<Ordering> {
    a.compare(b).map(|s| s.cmp(&0))
}

/// `x` rounded once to `p` bits with `rm` at a working width (`x` itself when it fits).
fn round_w(x: &ExactNum, p: Precision, rm: RoundingMode) -> ExactNum {
    num(1).mul_w(x, p, rm)
}

/// `2^EXPONENT_MIN`, the widening for a radius below zenith-float's range (as in slice S4b):
/// such a radius is below `2^(EXPONENT_MIN - 63)`, so this only widens the ball.
fn tiny_radius() -> Option<ExactNum> {
    let e = EXPONENT_MIN.checked_add(1)?;
    ExactNum::from_mag_parts(TOP, e, 64).ok()
}

/// The exact signs of `lo - c` and `hi - c` for `lo = m - r`, `hi = m + r` and a small integer `c`
/// (CONTRACT 10.2c: decided exactly through `Mag::cmp_exact_num`, never with a rounded sum).
/// An infinite radius gives `(Less, Greater)`.
fn endpoint_signs(x: &Ball, c: i64) -> (Ordering, Ordering) {
    let r = x.rad();
    if r.is_infinity() {
        return (Ordering::Less, Ordering::Greater);
    }
    let d = x.mid().sub_full_prec(&num(c));
    // `ord` compares `|d|` with `r`; the midpoint of a Ball is finite, so the comparison decides.
    let ord = match r.cmp_exact_num(&d) {
        Some(o) => o.reverse(),
        None => Ordering::Less,
    };
    let neg = d.is_negative() && !d.is_zero();
    let pos = !d.is_negative() && !d.is_zero();
    let lo = match (neg, pos, ord) {
        (false, true, Ordering::Greater) => Ordering::Greater,
        (false, true, Ordering::Equal) => Ordering::Equal,
        (false, false, Ordering::Equal) => Ordering::Equal,
        _ => Ordering::Less,
    };
    let hi = match (neg, pos, ord) {
        (true, false, Ordering::Greater) => Ordering::Less,
        (true, false, Ordering::Equal) => Ordering::Equal,
        (false, false, Ordering::Equal) => Ordering::Equal,
        _ => Ordering::Greater,
    };
    (lo, hi)
}

/// `(m - r, m + r)` rounded outward, or `None` when the interval is unbounded in zenith-float's
/// range (an infinite radius, or a radius above the range). Exact when the exponents are close,
/// else rounded outward at `prec + 2 * GUARD_BITS` bits through the working-width bodies, so the
/// endpoints still enclose the ball near the ceiling (as in slice S4b).
fn endpoints(
    op: &'static str,
    x: &Ball,
    prec: Precision,
) -> BoundResult<Option<(ExactNum, ExactNum)>> {
    let m = x.mid();
    let r = x.rad();
    if r.is_infinity() {
        return Ok(None);
    }
    if r.is_zero() {
        let v = m.add_full_prec(&num(0));
        let w = m.add_full_prec(&num(0));
        return Ok(Some((v, w)));
    }
    let rn = match r.to_exact_num() {
        Ok(v) => v,
        Err(_) => match r.exp() {
            Some(e) if e > 0 => return Ok(None),
            Some(_) | None => tiny_radius().ok_or_else(|| resource(op, "tiny radius"))?,
        },
    };
    let gap = match (m.exponent(), rn.exponent()) {
        (Some(a), Some(b)) => a.checked_sub(b).map(i64::abs),
        (Some(_), None) | (None, Some(_)) | (None, None) => None,
    };
    let close = m.is_zero() || gap.is_some_and(|g| g <= EXACT_GAP);
    if close {
        Ok(Some((m.sub_full_prec(&rn), m.add_full_prec(&rn))))
    } else {
        let p = GUARD_BITS
            .checked_mul(2)
            .and_then(|g| prec.checked_add(g))
            .ok_or_else(|| resource(op, "endpoint precision"))?;
        let neg = num(0).sub_w(&rn, p, RoundingMode::Up);
        Ok(Some((
            neg.add_w(m, p, RoundingMode::Down),
            rn.add_w(m, p, RoundingMode::Up),
        )))
    }
}

/// The ball enclosing `[l, h]`: `mid = round((l + h) / 2, prec)` (`ToEven`),
/// `rad = max(|h - mid|, |mid - l|)` rounded up (as in slice S4b). An infinite end is the
/// all-reals ball (midpoint overflow, CONTRACT 10.4); a NaN end is `Resource`, never a value.
fn result_interval(
    op: &'static str,
    l: &ExactNum,
    h: &ExactNum,
    prec: Precision,
) -> BoundResult<Ball> {
    if l.is_nan() || h.is_nan() {
        return Err(resource(op, "kernel returned NaN"));
    }
    if !finite(l) || !finite(h) {
        return Ball::all_reals(prec);
    }
    if cmp(l, h) == Some(Ordering::Greater) {
        return Err(resource(op, "kernel bounds are inverted"));
    }
    let wide = prec
        .checked_add(2)
        .ok_or_else(|| resource(op, "midpoint precision"))?;
    let mid = round_w(l, wide, MID_RM)
        .add_w(h, wide, MID_RM)
        .ldexp_w(-1, prec, MID_RM);
    if !finite(&mid) {
        return Ball::all_reals(prec);
    }
    let above = round_w(&h.sub_full_prec(&mid), 64, RoundingMode::Up);
    let below = round_w(&mid.sub_full_prec(l), 64, RoundingMode::Up);
    if above.is_nan() || below.is_nan() {
        return Err(resource(op, "radius"));
    }
    let rad = Mag::from_exact_num(&above).max(Mag::from_exact_num(&below));
    Ball::from_mid_rad(mid, rad, prec)
}

/// In-module checks of private helpers (mutate.sh runs only integration suites, so these back the
/// harness, they do not replace it).
#[cfg(test)]
mod slice_elementary_unit {
    use super::{endpoint_signs, num, result_interval, Ball, Mag, Ordering};
    use crate::enclosure::Enclosure;
    use crate::tri::Tri;

    fn ball(m: i64, r: Mag) -> Result<Ball, String> {
        Ball::from_mid_rad(num(m), r, 53).map_err(|e| format!("Ball::from_mid_rad: {:?}", e))
    }

    /// Exact touches are decided exactly (10.2c): `1 +- 1` reaches 0, `2 +- 1` is above 0,
    /// `-2 +- 1` is below 0, and `0 +- 0` is exactly 0 at both ends.
    #[test]
    fn endpoint_signs_exact_touches() -> Result<(), String> {
        // no-source: hand-derived endpoint signs of the four balls named above.
        let one = || Mag::finite(0x8000_0000_0000_0000, 1).map_err(|e| format!("{:?}", e));
        let cases = [
            (ball(1, one()?)?, (Ordering::Equal, Ordering::Greater)),
            (ball(2, one()?)?, (Ordering::Greater, Ordering::Greater)),
            (ball(-2, one()?)?, (Ordering::Less, Ordering::Less)),
            (ball(0, Mag::zero())?, (Ordering::Equal, Ordering::Equal)),
        ];
        for (x, want) in cases {
            let got = endpoint_signs(&x, 0);
            if got != want {
                return Err(format!("{:?}: signs {:?}, want {:?}", x, got, want));
            }
        }
        Ok(())
    }

    /// The ball from `result_interval` contains its certified `[l, h]`, here `l = -1`,
    /// `h = -1 + k/7` at 400 bits, where `mid - l` needs more than 64 bits.
    #[test]
    fn result_interval_contains_endpoints() -> Result<(), String> {
        use zenith_float_num::RoundingMode;
        let mut bad = Vec::new();
        // no-source: hand-chosen inputs: l = -1, h = k/7 - 1 (non-dyadic, so mid - l needs
        // > 64 bits); the expected outcome is the enclosure property, not a computed number.
        for prec in [2, 53, 100, 300] {
            for k in 1..17 {
                let l = num(-1);
                let h = num(k)
                    .div(&num(7), 400, RoundingMode::Down)
                    .sub_full_prec(&num(1));
                match result_interval("Ball::ln", &l, &h, prec) {
                    Ok(b) if b.contains(&l) == Tri::True && b.contains(&h) == Tri::True => {}
                    got => bad.push(format!("prec {} k {}: {:?}", prec, k, got)),
                }
            }
        }
        if bad.is_empty() {
            Ok(())
        } else {
            Err(format!(
                "{} lose an endpoint:\n{}",
                bad.len(),
                bad.join("\n")
            ))
        }
    }
}
