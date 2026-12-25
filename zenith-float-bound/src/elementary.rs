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

/// The monotone kernels of this slice, evaluated with directed rounding at the working precision.
#[derive(Debug, PartialEq, Eq)]
enum Kernel {
    Exp,
    Expm1,
    Ln,
    Log1p,
    Log2,
    Log10,
}

impl Kernel {
    fn eval(&self, x: &ExactNum, wp: Precision, rm: RoundingMode, cc: &mut Consts) -> ExactNum {
        match self {
            Kernel::Exp => x.exp(wp, rm, cc),
            Kernel::Expm1 => x.expm1(wp, rm, cc),
            Kernel::Ln => x.ln(wp, rm, cc),
            Kernel::Log1p => x.log1p(wp, rm, cc),
            Kernel::Log2 => x.log2(wp, rm, cc),
            Kernel::Log10 => x.log10(wp, rm, cc),
        }
    }
}

/// The domain of a monotone function in this slice (CONTRACT 10.2b).
#[derive(Debug, PartialEq, Eq)]
enum DomainKind {
    /// No restriction (`exp`, `expm1`): no `DomainPolicy` parameter (16.S3.1).
    All,
    /// `(0, inf)` (`ln`, `log2`, `log10`).
    PosOpen,
    /// `(-1, inf)` (`log1p`).
    GtMinusOne,
}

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
        monotone(
            "Ball::ln",
            &Kernel::Ln,
            self,
            prec,
            Some(policy),
            &DomainKind::PosOpen,
            Some((1, 0)),
        )
    }

    /// Base-2 logarithm of the ball, domain `(0, inf)`; domain rules and errors as [`Ball::ln`].
    /// `log2(1 +- 0)` is exactly `0 +- 0`.
    pub fn log2(&self, prec: Precision, policy: &DomainPolicy) -> BoundResult<Ball> {
        monotone(
            "Ball::log2",
            &Kernel::Log2,
            self,
            prec,
            Some(policy),
            &DomainKind::PosOpen,
            Some((1, 0)),
        )
    }

    /// Base-10 logarithm of the ball, domain `(0, inf)`; domain rules and errors as [`Ball::ln`].
    /// `log10(1 +- 0)` is exactly `0 +- 0`.
    pub fn log10(&self, prec: Precision, policy: &DomainPolicy) -> BoundResult<Ball> {
        monotone(
            "Ball::log10",
            &Kernel::Log10,
            self,
            prec,
            Some(policy),
            &DomainKind::PosOpen,
            Some((1, 0)),
        )
    }

    /// `ln(1 + x)` on the ball, domain `(-1, inf)` (CONTRACT 10.2b, 16.S3.3). `Strict` returns
    /// `Domain` when any point of the ball is `<= -1`; `Clip` returns `Domain` when the ball misses
    /// `(-1, inf)` and the all-reals ball when it reaches `-1` (unbounded below, 10.2a).
    /// `log1p(0 +- 0)` is exactly `0 +- 0`.
    ///
    /// # Errors
    /// As [`Ball::ln`].
    pub fn log1p(&self, prec: Precision, policy: &DomainPolicy) -> BoundResult<Ball> {
        monotone(
            "Ball::log1p",
            &Kernel::Log1p,
            self,
            prec,
            Some(policy),
            &DomainKind::GtMinusOne,
            Some((0, 0)),
        )
    }

    /// Exponential of the ball (CONTRACT 16.S3.3); no domain restriction, so no `DomainPolicy`
    /// (16.S3.1). An all-reals input, an unbounded radius, or an image past zenith-float's exponent
    /// range is the all-reals ball (10.4). `exp(0 +- 0)` is exactly `1 +- 0`.
    ///
    /// # Errors
    /// `InvalidArgument` for a bad `prec`; `Resource` at the ceiling (16.S3.2).
    pub fn exp(&self, prec: Precision) -> BoundResult<Ball> {
        monotone(
            "Ball::exp",
            &Kernel::Exp,
            self,
            prec,
            None,
            &DomainKind::All,
            Some((0, 1)),
        )
    }

    /// `exp(x) - 1` on the ball; no domain restriction, so no `DomainPolicy` (16.S3.1). Overflow
    /// and unbounded inputs are the all-reals ball (10.4). `expm1(0 +- 0)` is exactly `0 +- 0`.
    ///
    /// # Errors
    /// As [`Ball::exp`].
    pub fn expm1(&self, prec: Precision) -> BoundResult<Ball> {
        monotone(
            "Ball::expm1",
            &Kernel::Expm1,
            self,
            prec,
            None,
            &DomainKind::All,
            Some((0, 0)),
        )
    }
}

/// A monotone increasing function on its domain: exact domain decision (10.2c), then the certified
/// endpoint enclosure of 16.S3.2. `special` is an exact point value `(a, b)` with `f(a) = b`,
/// returned exactly at every valid `prec` including the ceiling. `policy` is `None` exactly for
/// the unrestricted domain, matching the public signatures (16.S3.1).
fn monotone(
    op: &'static str,
    kernel: &Kernel,
    x: &Ball,
    prec: Precision,
    policy: Option<&DomainPolicy>,
    kind: &DomainKind,
    special: Option<(i64, i64)>,
) -> BoundResult<Ball> {
    check_prec(op, prec)?;
    if let Some((a, b)) = special {
        if x.rad().is_zero() && cmp(x.mid(), &num(a)) == Some(Ordering::Equal) {
            return Ball::exact(num(b), prec);
        }
    }
    let strict = policy.is_some_and(is_strict);
    let threshold = match kind {
        DomainKind::All => None,
        DomainKind::PosOpen => Some(0),
        DomainKind::GtMinusOne => Some(-1),
    };
    if let Some(c) = threshold {
        let (lo_sign, hi_sign) = endpoint_signs(x, c);
        if hi_sign != Ordering::Greater {
            return Err(domain(op, "the ball misses the domain"));
        }
        if lo_sign != Ordering::Greater {
            return unbounded(op, prec, strict);
        }
    }
    let wp = working_prec(op, prec)?;
    let Some((lo, hi)) = endpoints(op, x, prec)? else {
        // An infinite or out-of-range radius: the image is unbounded above for this family.
        return Ball::all_reals(prec);
    };
    if let Some(c) = threshold {
        // A rounded endpoint across the open boundary cannot be evaluated; that needs the exact
        // endpoint within one endpoint-ulp of the boundary at a huge exponent gap. Honest refusal.
        if cmp(&lo, &num(c)) != Some(Ordering::Greater)
            || cmp(&hi, &num(c)) != Some(Ordering::Greater)
        {
            return Err(resource(
                op,
                "endpoint cannot be represented inside the domain",
            ));
        }
    }
    let mut cc = consts(op)?;
    let l = kernel.eval(&lo, wp, RoundingMode::Down, &mut cc);
    let h = kernel.eval(&hi, wp, RoundingMode::Up, &mut cc);
    result_interval(op, &l, &h, prec)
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
