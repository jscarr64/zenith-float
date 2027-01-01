//! Ball distribution densities and mass functions (slice (a) of the ball-variants family,
//! Jeff 2027-01-01): the twenty univariate `pdf`/`pmf` kernels of `zenith-float-num`
//! `dist.rs`, enclosed over ball `x` and ball parameters by composition of the certified
//! ball operations (arithmetic, elementary, gamma family). No incomplete gamma/beta is
//! needed for any of the twenty, so none is deferred from this slice; CDFs (slice (b),
//! on a ball incomplete gamma/beta substrate), quantiles (slice (c)) and the multivariate
//! densities (slice (d)) are later slices. Univariate log densities are not part of the
//! exact 66-kernel family and are not added here.
//!
//! Semantics. The result encloses the exact kernel's value at every point of the input
//! balls at which that value is a finite real. Parameter validation comes first, as on
//! the exact side: a parameter ball that misses its valid set entirely is `Domain`
//! under both policies; one that straddles the validity boundary is `Domain` under
//! `Strict` and, under `Clip`, encloses over the valid part -- by clipping to the valid
//! set where the formula is regular at the boundary (a probability in `[0, 1]`, a Poisson
//! rate at `0`), and by the all-reals ball where the density is unbounded or the composed
//! formula is singular at the boundary (a scale or shape reaching `0`, as `Ball::ln` and
//! `Ball::beta` already answer at their boundaries). The one bounded exception is
//! `negative_binomial_pmf`, whose boundary-straddling answers are the unit hull `[0, 1]`
//! every mass function lies in. `x` itself is never a domain error: outside its support
//! a density is the true `0` (the exact contract), so an `x` ball straddling a support
//! edge encloses the hull of `0` and the formula over the clipped inside part, an `x`
//! ball clear of the support is exactly `0`, and a support-edge singularity inside the
//! `x` ball (gamma/beta/chi-squared/Weibull/F shape below the threshold at `0` or `1`)
//! is the all-reals ball under both policies, the image being unbounded. Count
//! parameters (`k`, binomial `n`, the hypergeometric counts) are exact `u64` integers,
//! never balls: a count is not a real parameter to enclose over. Composition runs at
//! `prec`; each leaf carries its own guard width, so a kernel using `ln`/`exp`/
//! `ln_gamma`/`pow` is `Resource` when `prec + 64` exceeds `MAX_PRECISION` (the
//! elementary/special ceiling), while the arithmetic-only kernels (`uniform_pdf`,
//! `geometric_pmf`) answer at every valid `prec`. Densities are intersected with
//! `[0, inf)` and mass functions with `[0, 1]`, which only tightens the enclosure.

use core::cmp::Ordering;

use zenith_float_num::working_width::WorkingWidth;
use zenith_float_num::{Consts, ExactNum, RoundingMode, EXPONENT_MIN};

use crate::ball::Ball;
use crate::bridge::{constant_ball, Constant};
use crate::error::{BoundError, BoundResult};
use crate::mag::Mag;
use crate::policy::DomainPolicy;
use crate::precision::{Precision, MAX_PRECISION, MIN_PRECISION};
use crate::tri::Tri;

/// Every Ball midpoint rounds to nearest, ties to even (CONTRACT 15.1, O19).
const MID_RM: RoundingMode = RoundingMode::ToEven;
/// Endpoints `m +- r` are computed exactly when the exponents of `m` and `r` differ by at most this;
/// otherwise they are rounded outward at `prec + 128` bits (as in slices S3/S4b/S4c).
const EXACT_GAP: i64 = 1 << 16;
/// `0.1b` as a `Mag`/`from_mag_parts` mantissa.
const TOP: u64 = 0x8000_0000_0000_0000;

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

/// The internal composition policy: parameters and `x` are validated/clipped by this
/// module first, so inner operations clip at support boundaries they were handed.
fn clip() -> DomainPolicy {
    DomainPolicy::Clip
}

fn num(v: i64) -> ExactNum {
    ExactNum::from(v)
}

/// An exact copy of `x` (`ExactNum` is not `Clone`; adding exact zero keeps the value).
fn num_value(x: &ExactNum) -> ExactNum {
    x.add_full_prec(&num(0))
}

/// `a` compared with `b`; `None` when either is NaN.
fn cmp(a: &ExactNum, b: &ExactNum) -> Option<Ordering> {
    a.compare(b).map(|s| s.cmp(&0))
}

/// A copy of the ball `x` at precision `prec` (`Ball` and `Mag` are not `Clone`; the midpoint is
/// copied exactly and the radius rebuilt from its canonical parts, so the set is unchanged).
fn clone_ball(x: &Ball, prec: Precision) -> BoundResult<Ball> {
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
    Ball::from_mid_rad_w(num_value(x.mid()), rad, prec)
}

fn exact_ball(v: i64, prec: Precision) -> BoundResult<Ball> {
    Ball::exact_w(num(v), prec)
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

/// `2^EXPONENT_MIN`, the widening for a radius below zenith-float's range (as in slice S4b): such
/// a radius is below `2^(EXPONENT_MIN - 63)`, so this only widens the ball.
fn tiny_radius() -> Option<ExactNum> {
    let e = EXPONENT_MIN.checked_add(1)?;
    ExactNum::from_mag_parts(TOP, e, 64).ok()
}

/// `(m - r, m + r)` rounded outward, or `None` when the interval is unbounded in zenith-float's
/// range (an infinite radius, or a radius above the range). Exact when the exponents are close,
/// else rounded outward at `prec + 128` bits through the working-width bodies, so the endpoints
/// still enclose the ball near the ceiling (as in slices S3/S4b/S4c).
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
        return Ok(Some((num_value(m), num_value(m))));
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
        let p = prec
            .checked_add(128)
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
fn interval_ball(
    op: &'static str,
    l: &ExactNum,
    h: &ExactNum,
    prec: Precision,
) -> BoundResult<Ball> {
    if l.is_nan() || h.is_nan() {
        return Err(resource(op, "kernel returned NaN"));
    }
    if l.is_inf() || h.is_inf() {
        return Ball::all_reals(prec);
    }
    if cmp(l, h) == Some(Ordering::Greater) {
        return Err(resource(op, "kernel bounds are inverted"));
    }
    let wide = prec
        .checked_add(2)
        .ok_or_else(|| resource(op, "midpoint precision"))?;
    let mid = num(1)
        .mul_w(l, wide, MID_RM)
        .add_w(h, wide, MID_RM)
        .ldexp_w(-1, prec, MID_RM);
    if mid.is_nan() || mid.is_inf() {
        return Ball::all_reals(prec);
    }
    let above = num(1).mul_w(&h.sub_full_prec(&mid), 64, RoundingMode::Up);
    let below = num(1).mul_w(&mid.sub_full_prec(l), 64, RoundingMode::Up);
    if above.is_nan() || below.is_nan() {
        return Err(resource(op, "radius"));
    }
    let rad = Mag::from_exact_num(&above).max(Mag::from_exact_num(&below));
    Ball::from_mid_rad_w(mid, rad, prec)
}

/// `x` intersected with `[lo, hi]` (either end open when `None`), as a ball containing the
/// intersection; `None` when the intersection is empty. An unbounded `x` clipped on one side
/// only is the all-reals ball, the only ball that contains a half-line.
fn clip_ball(
    op: &'static str,
    x: &Ball,
    lo: Option<&ExactNum>,
    hi: Option<&ExactNum>,
    prec: Precision,
) -> BoundResult<Option<Ball>> {
    match endpoints(op, x, prec)? {
        None => match (lo, hi) {
            (Some(l), Some(h)) => interval_ball(op, l, h, prec).map(Some),
            _ => Ball::all_reals(prec).map(Some),
        },
        Some((mut l, mut h)) => {
            if let Some(b) = lo {
                if cmp(&l, b) == Some(Ordering::Less) {
                    l = num_value(b);
                }
            }
            if let Some(b) = hi {
                if cmp(&h, b) == Some(Ordering::Greater) {
                    h = num_value(b);
                }
            }
            if cmp(&l, &h) == Some(Ordering::Greater) {
                Ok(None)
            } else {
                interval_ball(op, &l, &h, prec).map(Some)
            }
        }
    }
}

/// The hull of `0` and `x`: the support-straddle answer, `0` outside and the formula inside.
fn hull_zero(op: &'static str, x: &Ball, prec: Precision) -> BoundResult<Ball> {
    match endpoints(op, x, prec)? {
        None => Ball::all_reals(prec),
        Some((l, h)) => {
            let l = if cmp(&l, &num(0)) == Some(Ordering::Greater) {
                num(0)
            } else {
                l
            };
            let h = if cmp(&h, &num(0)) == Some(Ordering::Less) {
                num(0)
            } else {
                h
            };
            interval_ball(op, &l, &h, prec)
        }
    }
}

/// `x` intersected with `[0, inf)`: a density is never negative, so this only tightens.
fn clip_nonneg(op: &'static str, x: &Ball, prec: Precision) -> BoundResult<Ball> {
    match endpoints(op, x, prec)? {
        None => Ball::all_reals(prec),
        Some((l, h)) => {
            if cmp(&h, &num(0)) == Some(Ordering::Less) {
                return Err(resource(op, "negative density enclosure"));
            }
            let l = if cmp(&l, &num(0)) == Some(Ordering::Less) {
                num(0)
            } else {
                l
            };
            interval_ball(op, &l, &h, prec)
        }
    }
}

/// The unit hull `[0, 1]`, which contains every mass-function value.
fn unit_ball(op: &'static str, prec: Precision) -> BoundResult<Ball> {
    interval_ball(op, &num(0), &num(1), prec)
}

/// `x` intersected with `[0, 1]`: a mass is never outside it, so this only tightens.
fn clip_unit(op: &'static str, x: &Ball, prec: Precision) -> BoundResult<Ball> {
    match endpoints(op, x, prec)? {
        None => unit_ball(op, prec),
        Some((l, h)) => {
            if cmp(&h, &num(0)) == Some(Ordering::Less)
                || cmp(&l, &num(1)) == Some(Ordering::Greater)
            {
                return Err(resource(op, "mass enclosure outside [0, 1]"));
            }
            let l = if cmp(&l, &num(0)) == Some(Ordering::Less) {
                num(0)
            } else {
                l
            };
            let h = if cmp(&h, &num(1)) == Some(Ordering::Greater) {
                num(1)
            } else {
                h
            };
            interval_ball(op, &l, &h, prec)
        }
    }
}

/// A strictly positive parameter (shape/scale/degrees of freedom): `Domain` under both
/// policies when the ball misses `(0, inf)`; `Domain` under `Strict` and `None` under
/// `Clip` when it reaches `0` (the caller answers the boundary case); else a copy.
fn require_pos(
    op: &'static str,
    x: &Ball,
    prec: Precision,
    policy: &DomainPolicy,
) -> BoundResult<Option<Ball>> {
    let (lo, hi) = endpoint_signs(x, 0);
    if hi != Ordering::Greater {
        return Err(domain(op, "a parameter ball misses (0, inf)"));
    }
    if lo != Ordering::Greater {
        if is_strict(policy) {
            return Err(domain(op, "a parameter ball reaches 0 under Strict"));
        }
        return Ok(None);
    }
    clone_ball(x, prec).map(Some)
}

/// A probability parameter: `Domain` under both policies when the ball misses `[0, 1]`;
/// `Domain` under `Strict` and the clipped ball under `Clip` when it straddles an end.
fn require_prob(
    op: &'static str,
    x: &Ball,
    prec: Precision,
    policy: &DomainPolicy,
) -> BoundResult<Ball> {
    let (lo0, hi0) = endpoint_signs(x, 0);
    let (lo1, hi1) = endpoint_signs(x, 1);
    if hi0 == Ordering::Less || lo1 == Ordering::Greater {
        return Err(domain(op, "a probability ball misses [0, 1]"));
    }
    if lo0 == Ordering::Less || hi1 == Ordering::Greater {
        if is_strict(policy) {
            return Err(domain(
                op,
                "a probability ball straddles [0, 1] under Strict",
            ));
        }
        return match clip_ball(op, x, Some(&num(0)), Some(&num(1)), prec)? {
            Some(b) => Ok(b),
            None => Err(domain(op, "a probability ball misses [0, 1]")),
        };
    }
    clone_ball(x, prec)
}

/// The exact point `x = v +- 0`.
fn exact_point(x: &Ball, v: i64) -> bool {
    x.rad().is_zero() && cmp(x.mid(), &num(v)) == Some(Ordering::Equal)
}

/// `ln(x)` composed at `prec` (the caller validated/clipped `x` into the domain).
fn ln_of(x: &Ball, prec: Precision) -> BoundResult<Ball> {
    x.ln(prec, &clip())
}

/// `ln Gamma(x)` composed at `prec` (the caller validated `x > 0`).
fn ln_gamma_of(x: &Ball, prec: Precision) -> BoundResult<Ball> {
    x.ln_gamma(prec, &clip())
}

/// `exp(log_value)` intersected with `[0, inf)`: the log-form density finish.
fn exp_density(op: &'static str, log_value: &Ball, prec: Precision) -> BoundResult<Ball> {
    let v = log_value.exp(prec)?;
    clip_nonneg(op, &v, prec)
}

/// A constant ball (`pi`, `ln 2`) at `prec` through the bridge (16.S2.6).
fn const_of(op: &'static str, c: &Constant, prec: Precision) -> BoundResult<Ball> {
    let mut cc = Consts::new().map_err(|_| resource(op, "zf constants cache"))?;
    constant_ball(&mut cc, c, prec)
}

/// `(1/2) ln(2 pi)`, composed from the `pi` constant ball.
fn half_ln_two_pi(op: &'static str, prec: Precision) -> BoundResult<Ball> {
    let pi = const_of(op, &Constant::Pi, prec)?;
    let two_pi = pi.mul_exact(&num(2), prec)?;
    ln_of(&two_pi, prec)?.mul_2exp(-1, prec)
}

/// `x - 1` at `prec`.
fn minus_one(x: &Ball, prec: Precision) -> BoundResult<Ball> {
    clone_ball(x, prec)?.sub(&exact_ball(1, prec)?, prec)
}

/// `x + 1` at `prec`.
fn plus_one(x: &Ball, prec: Precision) -> BoundResult<Ball> {
    clone_ball(x, prec)?.add(&exact_ball(1, prec)?, prec)
}

/// `x / 2` at `prec`.
fn half_of(x: &Ball, prec: Precision) -> BoundResult<Ball> {
    clone_ball(x, prec)?.mul_2exp(-1, prec)
}

impl Ball {
    /// Normal density `exp(-(x-mu)^2/(2 sigma^2)) / (sigma sqrt(2 pi))` over the `x`, `mu`
    /// and `sigma` balls, by the log form. Support all reals.
    ///
    /// # Errors
    /// `InvalidArgument` for a bad `prec` (checked first); `Domain` when the `sigma` ball
    /// misses `(0, inf)` (both policies) or reaches `0` under `Strict` (under `Clip` the
    /// all-reals ball: the density is unbounded as `sigma -> 0+` at `x = mu`); `Resource`
    /// at the ceiling (`prec + 64 > MAX_PRECISION`).
    pub fn normal_pdf(
        &self,
        mu: &Ball,
        sigma: &Ball,
        prec: Precision,
        policy: &DomainPolicy,
    ) -> BoundResult<Ball> {
        const OP: &str = "Ball::normal_pdf";
        let body = || -> BoundResult<Ball> {
            check_prec(OP, prec)?;
            let Some(sigma) = require_pos(OP, sigma, prec, policy)? else {
                return Ball::all_reals(prec);
            };
            let z = clone_ball(self, prec)?.sub(mu, prec)?.div(&sigma, prec)?;
            let quad = half_of(&z.sqr(prec)?, prec)?;
            let log_value = ln_of(&sigma, prec)?.negated();
            let log_value = log_value.sub(&half_ln_two_pi(OP, prec)?, prec)?;
            let log_value = log_value.sub(&quad, prec)?;
            exp_density(OP, &log_value, prec)
        };
        body().map_err(|e| e.with_op(OP))
    }

    /// Gamma density `x^(alpha-1) e^(-x/beta) / (beta^alpha Gamma(alpha))` (scale `beta`)
    /// over the `x`, `alpha` and `beta` balls: log form for `x` clear of `0`, direct form
    /// over the clipped support at the edge. Support `x >= 0`, `0` below it.
    ///
    /// # Errors
    /// As [`Ball::normal_pdf`], with `alpha`/`beta` the positive parameters; an `x` ball
    /// reaching `0` with `alpha` possibly below `1` is the all-reals ball (unbounded at
    /// the support edge) under both policies.
    pub fn gamma_pdf(
        &self,
        alpha: &Ball,
        beta: &Ball,
        prec: Precision,
        policy: &DomainPolicy,
    ) -> BoundResult<Ball> {
        const OP: &str = "Ball::gamma_pdf";
        let body = || -> BoundResult<Ball> {
            check_prec(OP, prec)?;
            let (Some(alpha), Some(beta)) = (
                require_pos(OP, alpha, prec, policy)?,
                require_pos(OP, beta, prec, policy)?,
            ) else {
                return Ball::all_reals(prec);
            };
            let (lo, hi) = endpoint_signs(self, 0);
            if hi == Ordering::Less {
                return exact_ball(0, prec);
            }
            if lo == Ordering::Greater {
                let head = minus_one(&alpha, prec)?.mul(&ln_of(self, prec)?, prec)?;
                let tail = clone_ball(self, prec)?.div(&beta, prec)?;
                let norm = clone_ball(&alpha, prec)?.mul(&ln_of(&beta, prec)?, prec)?;
                let log_value = head.sub(&tail, prec)?.sub(&norm, prec)?;
                let log_value = log_value.sub(&ln_gamma_of(&alpha, prec)?, prec)?;
                return exp_density(OP, &log_value, prec);
            }
            if endpoint_signs(&alpha, 1).0 == Ordering::Less {
                return Ball::all_reals(prec);
            }
            let Some(x) = clip_ball(OP, self, Some(&num(0)), None, prec)? else {
                return exact_ball(0, prec);
            };
            let pow = x.pow(&minus_one(&alpha, prec)?, prec, &clip())?;
            let tail = clone_ball(&x, prec)?.div(&beta, prec)?;
            let value = pow.mul(&tail.negated().exp(prec)?, prec)?;
            let den = beta
                .pow(&alpha, prec, &clip())?
                .mul(&alpha.gamma(prec, &clip())?, prec)?;
            let value = value.div(&den, prec)?;
            let value = clip_nonneg(OP, &value, prec)?;
            if lo == Ordering::Less {
                hull_zero(OP, &value, prec)
            } else {
                Ok(value)
            }
        };
        body().map_err(|e| e.with_op(OP))
    }

    /// Beta density `x^(alpha-1) (1-x)^(beta-1) / B(alpha, beta)` over the `x`, `alpha`
    /// and `beta` balls: log form inside `(0, 1)`, direct form over the clipped support
    /// at the edges. Support `x in [0, 1]`, `0` outside it.
    ///
    /// # Errors
    /// As [`Ball::gamma_pdf`]; an `x` ball reaching `0` with `alpha` possibly below `1`,
    /// or reaching `1` with `beta` possibly below `1`, is the all-reals ball.
    pub fn beta_pdf(
        &self,
        alpha: &Ball,
        beta: &Ball,
        prec: Precision,
        policy: &DomainPolicy,
    ) -> BoundResult<Ball> {
        const OP: &str = "Ball::beta_pdf";
        let body = || -> BoundResult<Ball> {
            check_prec(OP, prec)?;
            let (Some(alpha), Some(beta)) = (
                require_pos(OP, alpha, prec, policy)?,
                require_pos(OP, beta, prec, policy)?,
            ) else {
                return Ball::all_reals(prec);
            };
            let (lo0, hi0) = endpoint_signs(self, 0);
            let (lo1, hi1) = endpoint_signs(self, 1);
            if hi0 == Ordering::Less || lo1 == Ordering::Greater {
                return exact_ball(0, prec);
            }
            let singular = (lo0 != Ordering::Greater
                && endpoint_signs(&alpha, 1).0 == Ordering::Less)
                || (hi1 != Ordering::Less && endpoint_signs(&beta, 1).0 == Ordering::Less);
            if singular {
                return Ball::all_reals(prec);
            }
            let log_norm = ln_gamma_of(&alpha, prec)?
                .add(&ln_gamma_of(&beta, prec)?, prec)?
                .sub(
                    &ln_gamma_of(&clone_ball(&alpha, prec)?.add(&beta, prec)?, prec)?,
                    prec,
                )?;
            if lo0 == Ordering::Greater && hi1 == Ordering::Less {
                let one_minus = exact_ball(1, prec)?.sub(self, prec)?;
                let head = minus_one(&alpha, prec)?.mul(&ln_of(self, prec)?, prec)?;
                let tail = minus_one(&beta, prec)?.mul(&ln_of(&one_minus, prec)?, prec)?;
                let log_value = head.add(&tail, prec)?.sub(&log_norm, prec)?;
                return exp_density(OP, &log_value, prec);
            }
            let Some(x) = clip_ball(OP, self, Some(&num(0)), Some(&num(1)), prec)? else {
                return exact_ball(0, prec);
            };
            let one_minus = exact_ball(1, prec)?.sub(&x, prec)?;
            let value = x.pow(&minus_one(&alpha, prec)?, prec, &clip())?.mul(
                &one_minus.pow(&minus_one(&beta, prec)?, prec, &clip())?,
                prec,
            )?;
            let value = value.div(&log_norm.exp(prec)?, prec)?;
            let value = clip_nonneg(OP, &value, prec)?;
            if lo0 == Ordering::Less || hi1 == Ordering::Greater {
                hull_zero(OP, &value, prec)
            } else {
                Ok(value)
            }
        };
        body().map_err(|e| e.with_op(OP))
    }

    /// Chi-squared density `x^(k/2-1) e^(-x/2) / (2^(k/2) Gamma(k/2))` over the `x` and
    /// `k` balls: log form for `x` clear of `0`, direct form at the edge.
    /// Support `x >= 0`, `0` below it.
    ///
    /// # Errors
    /// As [`Ball::gamma_pdf`], with `k` the positive parameter and the support-edge
    /// singularity at `k` possibly below `2`.
    pub fn chi_squared_pdf(
        &self,
        k: &Ball,
        prec: Precision,
        policy: &DomainPolicy,
    ) -> BoundResult<Ball> {
        const OP: &str = "Ball::chi_squared_pdf";
        let body = || -> BoundResult<Ball> {
            check_prec(OP, prec)?;
            let Some(k) = require_pos(OP, k, prec, policy)? else {
                return Ball::all_reals(prec);
            };
            let (lo, hi) = endpoint_signs(self, 0);
            if hi == Ordering::Less {
                return exact_ball(0, prec);
            }
            let half_k = half_of(&k, prec)?;
            if lo == Ordering::Greater {
                let head = minus_one(&half_k, prec)?.mul(&ln_of(self, prec)?, prec)?;
                let tail = half_of(self, prec)?;
                let norm =
                    clone_ball(&half_k, prec)?.mul(&const_of(OP, &Constant::Ln2, prec)?, prec)?;
                let log_value = head.sub(&tail, prec)?.sub(&norm, prec)?;
                let log_value = log_value.sub(&ln_gamma_of(&half_k, prec)?, prec)?;
                return exp_density(OP, &log_value, prec);
            }
            if endpoint_signs(&k, 2).0 == Ordering::Less {
                return Ball::all_reals(prec);
            }
            let Some(x) = clip_ball(OP, self, Some(&num(0)), None, prec)? else {
                return exact_ball(0, prec);
            };
            let pow = x.pow(&minus_one(&half_k, prec)?, prec, &clip())?;
            let value = pow.mul(&half_of(&x, prec)?.negated().exp(prec)?, prec)?;
            let den = exact_ball(2, prec)?
                .pow(&half_k, prec, &clip())?
                .mul(&half_k.gamma(prec, &clip())?, prec)?;
            let value = value.div(&den, prec)?;
            let value = clip_nonneg(OP, &value, prec)?;
            if lo == Ordering::Less {
                hull_zero(OP, &value, prec)
            } else {
                Ok(value)
            }
        };
        body().map_err(|e| e.with_op(OP))
    }

    /// Student-`t` density `Gamma((nu+1)/2) (1 + x^2/nu)^(-(nu+1)/2) /
    /// (sqrt(nu pi) Gamma(nu/2))` over the `x` and `nu` balls, by the log form.
    /// Support all reals.
    ///
    /// # Errors
    /// As [`Ball::normal_pdf`], with `nu` the positive parameter.
    pub fn student_t_pdf(
        &self,
        nu: &Ball,
        prec: Precision,
        policy: &DomainPolicy,
    ) -> BoundResult<Ball> {
        const OP: &str = "Ball::student_t_pdf";
        let body = || -> BoundResult<Ball> {
            check_prec(OP, prec)?;
            let Some(nu) = require_pos(OP, nu, prec, policy)? else {
                return Ball::all_reals(prec);
            };
            let half_np1 = half_of(&plus_one(&nu, prec)?, prec)?;
            let half_n = half_of(&nu, prec)?;
            let t = self.sqr(prec)?.div(&nu, prec)?;
            let body_term = clone_ball(&half_np1, prec)?.mul(&t.log1p(prec, &clip())?, prec)?;
            let log_value =
                ln_gamma_of(&half_np1, prec)?.sub(&ln_gamma_of(&half_n, prec)?, prec)?;
            let norm = half_of(
                &ln_of(&nu, prec)?.add(&ln_of(&const_of(OP, &Constant::Pi, prec)?, prec)?, prec)?,
                prec,
            )?;
            let log_value = log_value.sub(&norm, prec)?.sub(&body_term, prec)?;
            exp_density(OP, &log_value, prec)
        };
        body().map_err(|e| e.with_op(OP))
    }
}

impl Ball {
    /// Exponential density `lambda e^(-lambda x)` (rate `lambda`) over the `x` and
    /// `lambda` balls. Support `x >= 0`, `0` below it.
    ///
    /// # Errors
    /// As [`Ball::normal_pdf`], with `lambda` the positive parameter.
    pub fn exponential_pdf(
        &self,
        lambda: &Ball,
        prec: Precision,
        policy: &DomainPolicy,
    ) -> BoundResult<Ball> {
        const OP: &str = "Ball::exponential_pdf";
        let body = || -> BoundResult<Ball> {
            check_prec(OP, prec)?;
            let Some(lambda) = require_pos(OP, lambda, prec, policy)? else {
                return Ball::all_reals(prec);
            };
            let (lo, hi) = endpoint_signs(self, 0);
            if hi == Ordering::Less {
                return exact_ball(0, prec);
            }
            let Some(x) = clip_ball(OP, self, Some(&num(0)), None, prec)? else {
                return exact_ball(0, prec);
            };
            let arg = clone_ball(&lambda, prec)?.mul(&x, prec)?;
            let value = lambda.mul(&arg.negated().exp(prec)?, prec)?;
            let value = clip_nonneg(OP, &value, prec)?;
            if lo == Ordering::Less {
                hull_zero(OP, &value, prec)
            } else {
                Ok(value)
            }
        };
        body().map_err(|e| e.with_op(OP))
    }

    /// Uniform density `1 / (b - a)` on `[a, b]` (endpoints included), `0` outside it,
    /// over the `x`, `a` and `b` balls. Arithmetic only: answers at every valid `prec`.
    ///
    /// # Errors
    /// `InvalidArgument` for a bad `prec` (checked first); `Domain` when no pair
    /// `a < b` exists in the endpoint balls (both policies) or some pair has `a >= b`
    /// under `Strict`; under `Clip` a width that can reach `0` with `x` possibly inside
    /// is the all-reals ball (unbounded density), and `x` clear of every valid interval
    /// is exactly `0`.
    pub fn uniform_pdf(
        &self,
        a: &Ball,
        b: &Ball,
        prec: Precision,
        policy: &DomainPolicy,
    ) -> BoundResult<Ball> {
        const OP: &str = "Ball::uniform_pdf";
        let body = || -> BoundResult<Ball> {
            check_prec(OP, prec)?;
            if a.ge(b) == Tri::True {
                return Err(domain(OP, "no pair a < b in the endpoint balls"));
            }
            let outside = self.lt(a) == Tri::True || self.gt(b) == Tri::True;
            if a.lt(b) != Tri::True {
                if is_strict(policy) {
                    return Err(domain(OP, "an endpoint pair has a >= b under Strict"));
                }
                return if outside {
                    exact_ball(0, prec)
                } else {
                    Ball::all_reals(prec)
                };
            }
            if outside {
                return exact_ball(0, prec);
            }
            let width = clone_ball(b, prec)?.sub(a, prec)?;
            let value = clip_nonneg(OP, &width.inv(prec)?, prec)?;
            if self.ge(a) == Tri::True && self.le(b) == Tri::True {
                Ok(value)
            } else {
                hull_zero(OP, &value, prec)
            }
        };
        body().map_err(|e| e.with_op(OP))
    }

    /// F density `(d1/d2)^(d1/2) x^(d1/2-1) (1 + (d1/d2) x)^(-(d1+d2)/2) /
    /// B(d1/2, d2/2)` over the `x`, `d1` and `d2` balls: log form for `x` clear of `0`,
    /// direct form at the edge. Support `x >= 0`, `0` below it.
    ///
    /// # Errors
    /// As [`Ball::gamma_pdf`], with `d1`/`d2` the positive parameters and the
    /// support-edge singularity at `d1` possibly below `2`.
    pub fn f_pdf(
        &self,
        d1: &Ball,
        d2: &Ball,
        prec: Precision,
        policy: &DomainPolicy,
    ) -> BoundResult<Ball> {
        const OP: &str = "Ball::f_pdf";
        let body = || -> BoundResult<Ball> {
            check_prec(OP, prec)?;
            let (Some(d1), Some(d2)) = (
                require_pos(OP, d1, prec, policy)?,
                require_pos(OP, d2, prec, policy)?,
            ) else {
                return Ball::all_reals(prec);
            };
            let (lo, hi) = endpoint_signs(self, 0);
            if hi == Ordering::Less {
                return exact_ball(0, prec);
            }
            if lo != Ordering::Greater && endpoint_signs(&d1, 2).0 == Ordering::Less {
                return Ball::all_reals(prec);
            }
            let half_d1 = half_of(&d1, prec)?;
            let half_d2 = half_of(&d2, prec)?;
            let half_sum = clone_ball(&half_d1, prec)?.add(&half_d2, prec)?;
            let log_beta = ln_gamma_of(&half_d1, prec)?
                .add(&ln_gamma_of(&half_d2, prec)?, prec)?
                .sub(&ln_gamma_of(&half_sum, prec)?, prec)?;
            let ratio = clone_ball(&d1, prec)?.div(&d2, prec)?;
            if lo == Ordering::Greater {
                let head = clone_ball(&half_d1, prec)?.mul(&ln_of(&ratio, prec)?, prec)?;
                let mid = minus_one(&half_d1, prec)?.mul(&ln_of(self, prec)?, prec)?;
                let t = clone_ball(&ratio, prec)?.mul(self, prec)?;
                let tail = clone_ball(&half_sum, prec)?.mul(&t.log1p(prec, &clip())?, prec)?;
                let log_value = head
                    .add(&mid, prec)?
                    .sub(&tail, prec)?
                    .sub(&log_beta, prec)?;
                return exp_density(OP, &log_value, prec);
            }
            let Some(x) = clip_ball(OP, self, Some(&num(0)), None, prec)? else {
                return exact_ball(0, prec);
            };
            let value = ratio
                .pow(&half_d1, prec, &clip())?
                .mul(&x.pow(&minus_one(&half_d1, prec)?, prec, &clip())?, prec)?;
            let base = exact_ball(1, prec)?.add(&clone_ball(&ratio, prec)?.mul(&x, prec)?, prec)?;
            let den = log_beta
                .exp(prec)?
                .mul(&base.pow(&half_sum, prec, &clip())?, prec)?;
            let value = value.div(&den, prec)?;
            let value = clip_nonneg(OP, &value, prec)?;
            if lo == Ordering::Less {
                hull_zero(OP, &value, prec)
            } else {
                Ok(value)
            }
        };
        body().map_err(|e| e.with_op(OP))
    }

    /// Weibull density `(k/lambda) (x/lambda)^(k-1) e^(-(x/lambda)^k)` (shape `k`, scale
    /// `lambda`) over the `x`, `k` and `lambda` balls: log form for `x` clear of `0`,
    /// direct form at the edge. Support `x >= 0`, `0` below it.
    ///
    /// # Errors
    /// As [`Ball::gamma_pdf`], with `k`/`lambda` the positive parameters and the
    /// support-edge singularity at `k` possibly below `1`.
    pub fn weibull_pdf(
        &self,
        k: &Ball,
        lambda: &Ball,
        prec: Precision,
        policy: &DomainPolicy,
    ) -> BoundResult<Ball> {
        const OP: &str = "Ball::weibull_pdf";
        let body = || -> BoundResult<Ball> {
            check_prec(OP, prec)?;
            let (Some(k), Some(lambda)) = (
                require_pos(OP, k, prec, policy)?,
                require_pos(OP, lambda, prec, policy)?,
            ) else {
                return Ball::all_reals(prec);
            };
            let (lo, hi) = endpoint_signs(self, 0);
            if hi == Ordering::Less {
                return exact_ball(0, prec);
            }
            if lo == Ordering::Greater {
                let log_t = ln_of(self, prec)?.sub(&ln_of(&lambda, prec)?, prec)?;
                let tail = clone_ball(self, prec)?
                    .div(&lambda, prec)?
                    .pow(&k, prec, &clip())?;
                let head = ln_of(&k, prec)?.sub(&ln_of(&lambda, prec)?, prec)?;
                let mid = minus_one(&k, prec)?.mul(&log_t, prec)?;
                let log_value = head.add(&mid, prec)?.sub(&tail, prec)?;
                return exp_density(OP, &log_value, prec);
            }
            if endpoint_signs(&k, 1).0 == Ordering::Less {
                return Ball::all_reals(prec);
            }
            let Some(x) = clip_ball(OP, self, Some(&num(0)), None, prec)? else {
                return exact_ball(0, prec);
            };
            let t = clone_ball(&x, prec)?.div(&lambda, prec)?;
            let value = clone_ball(&k, prec)?.div(&lambda, prec)?;
            let value = value.mul(&t.pow(&minus_one(&k, prec)?, prec, &clip())?, prec)?;
            let tail = clone_ball(&t, prec)?.pow(&k, prec, &clip())?;
            let value = value.mul(&tail.negated().exp(prec)?, prec)?;
            let value = clip_nonneg(OP, &value, prec)?;
            if lo == Ordering::Less {
                hull_zero(OP, &value, prec)
            } else {
                Ok(value)
            }
        };
        body().map_err(|e| e.with_op(OP))
    }

    /// Log-normal density `exp(-(ln x - mu)^2/(2 sigma^2)) / (x sigma sqrt(2 pi))` over
    /// the `x`, `mu` and `sigma` balls, by the log form. Support `x > 0`, `0` at and
    /// below it; an `x` ball straddling `0` encloses by the density's global maximum
    /// `exp(-mu + sigma^2/2) / (sigma sqrt(2 pi))` hulled with `0`.
    ///
    /// # Errors
    /// As [`Ball::normal_pdf`], with `sigma` the positive parameter.
    pub fn lognormal_pdf(
        &self,
        mu: &Ball,
        sigma: &Ball,
        prec: Precision,
        policy: &DomainPolicy,
    ) -> BoundResult<Ball> {
        const OP: &str = "Ball::lognormal_pdf";
        let body = || -> BoundResult<Ball> {
            check_prec(OP, prec)?;
            let Some(sigma) = require_pos(OP, sigma, prec, policy)? else {
                return Ball::all_reals(prec);
            };
            let (lo, hi) = endpoint_signs(self, 0);
            if hi != Ordering::Greater {
                return exact_ball(0, prec);
            }
            if lo != Ordering::Greater {
                let quad = half_of(&sigma.sqr(prec)?, prec)?;
                let log_bound = quad.sub(mu, prec)?;
                let log_bound = log_bound.sub(&ln_of(&sigma, prec)?, prec)?;
                let log_bound = log_bound.sub(&half_ln_two_pi(OP, prec)?, prec)?;
                let bound = log_bound.exp(prec)?;
                return match endpoints(OP, &bound, prec)? {
                    None => Ball::all_reals(prec),
                    Some((_, h)) => interval_ball(OP, &num(0), &h, prec),
                };
            }
            let ln_x = ln_of(self, prec)?;
            let z = clone_ball(&ln_x, prec)?.sub(mu, prec)?.div(&sigma, prec)?;
            let quad = half_of(&z.sqr(prec)?, prec)?;
            let log_value = ln_x.negated();
            let log_value = log_value.sub(&ln_of(&sigma, prec)?, prec)?;
            let log_value = log_value.sub(&half_ln_two_pi(OP, prec)?, prec)?;
            let log_value = log_value.sub(&quad, prec)?;
            exp_density(OP, &log_value, prec)
        };
        body().map_err(|e| e.with_op(OP))
    }

    /// Cauchy density `1 / (pi gamma (1 + ((x - x0)/gamma)^2))` over the `x`, `x0` and
    /// `gamma` balls. Support all reals.
    ///
    /// # Errors
    /// As [`Ball::normal_pdf`], with `gamma` the positive parameter; the `pi` constant
    /// ball is composed at `prec`, so this kernel answers at `MAX_PRECISION` in
    /// principle and at the cost of a `pi` enclosure that wide.
    pub fn cauchy_pdf(
        &self,
        x0: &Ball,
        gamma: &Ball,
        prec: Precision,
        policy: &DomainPolicy,
    ) -> BoundResult<Ball> {
        const OP: &str = "Ball::cauchy_pdf";
        let body = || -> BoundResult<Ball> {
            check_prec(OP, prec)?;
            let Some(gamma) = require_pos(OP, gamma, prec, policy)? else {
                return Ball::all_reals(prec);
            };
            let z = clone_ball(self, prec)?.sub(x0, prec)?.div(&gamma, prec)?;
            let shape = exact_ball(1, prec)?.add(&z.sqr(prec)?, prec)?;
            let den = const_of(OP, &Constant::Pi, prec)?
                .mul(&gamma, prec)?
                .mul(&shape, prec)?;
            clip_nonneg(OP, &den.inv(prec)?, prec)
        };
        body().map_err(|e| e.with_op(OP))
    }

    /// Laplace density `e^(-|x - mu|/b) / (2 b)` over the `x`, `mu` and `b` balls.
    /// Support all reals.
    ///
    /// # Errors
    /// As [`Ball::normal_pdf`], with `b` the positive parameter.
    pub fn laplace_pdf(
        &self,
        mu: &Ball,
        b: &Ball,
        prec: Precision,
        policy: &DomainPolicy,
    ) -> BoundResult<Ball> {
        const OP: &str = "Ball::laplace_pdf";
        let body = || -> BoundResult<Ball> {
            check_prec(OP, prec)?;
            let Some(b) = require_pos(OP, b, prec, policy)? else {
                return Ball::all_reals(prec);
            };
            let d = clone_ball(self, prec)?
                .sub(mu, prec)?
                .abs(prec)?
                .div(&b, prec)?;
            let norm = clone_ball(&b, prec)?.mul_exact(&num(2), prec)?.inv(prec)?;
            let value = d.negated().exp(prec)?.mul(&norm, prec)?;
            clip_nonneg(OP, &value, prec)
        };
        body().map_err(|e| e.with_op(OP))
    }

    /// Logistic density `e^(-|z|) / (s (1 + e^(-|z|))^2)`, `z = (x - mu)/s` (the symmetric
    /// form, so the exponential argument is never positive), over the `x`, `mu` and `s`
    /// balls. Support all reals.
    ///
    /// # Errors
    /// As [`Ball::normal_pdf`], with `s` the positive parameter.
    pub fn logistic_pdf(
        &self,
        mu: &Ball,
        s: &Ball,
        prec: Precision,
        policy: &DomainPolicy,
    ) -> BoundResult<Ball> {
        const OP: &str = "Ball::logistic_pdf";
        let body = || -> BoundResult<Ball> {
            check_prec(OP, prec)?;
            let Some(s) = require_pos(OP, s, prec, policy)? else {
                return Ball::all_reals(prec);
            };
            let z = clone_ball(self, prec)?
                .sub(mu, prec)?
                .div(&s, prec)?
                .abs(prec)?;
            let e = z.negated().exp(prec)?;
            let shape = exact_ball(1, prec)?.add(&e, prec)?.sqr(prec)?;
            let den = s.mul(&shape, prec)?;
            clip_nonneg(OP, &e.div(&den, prec)?, prec)
        };
        body().map_err(|e| e.with_op(OP))
    }

    /// Pareto (type I) density `alpha xm^alpha / x^(alpha+1)` over the `x`, `xm` and
    /// `alpha` balls, by the log form. Support `x >= xm`, `0` below it; an `x` ball
    /// straddling `xm` encloses by the density's maximum `alpha / xm` hulled with `0`.
    ///
    /// # Errors
    /// As [`Ball::normal_pdf`], with `xm`/`alpha` the positive parameters.
    pub fn pareto_pdf(
        &self,
        xm: &Ball,
        alpha: &Ball,
        prec: Precision,
        policy: &DomainPolicy,
    ) -> BoundResult<Ball> {
        const OP: &str = "Ball::pareto_pdf";
        let body = || -> BoundResult<Ball> {
            check_prec(OP, prec)?;
            let (Some(xm), Some(alpha)) = (
                require_pos(OP, xm, prec, policy)?,
                require_pos(OP, alpha, prec, policy)?,
            ) else {
                return Ball::all_reals(prec);
            };
            if self.lt(&xm) == Tri::True {
                return exact_ball(0, prec);
            }
            if self.ge(&xm) != Tri::True {
                let bound = clone_ball(&alpha, prec)?.div(&xm, prec)?;
                return match endpoints(OP, &bound, prec)? {
                    None => Ball::all_reals(prec),
                    Some((_, h)) => interval_ball(OP, &num(0), &h, prec),
                };
            }
            let head = ln_of(&alpha, prec)?.add(
                &clone_ball(&alpha, prec)?.mul(&ln_of(&xm, prec)?, prec)?,
                prec,
            )?;
            let tail = plus_one(&alpha, prec)?.mul(&ln_of(self, prec)?, prec)?;
            let log_value = head.sub(&tail, prec)?;
            exp_density(OP, &log_value, prec)
        };
        body().map_err(|e| e.with_op(OP))
    }

    /// Rayleigh density `(x / sigma^2) e^(-x^2/(2 sigma^2))` over the `x` and `sigma`
    /// balls. Support `x >= 0`, `0` below it and at `0`.
    ///
    /// # Errors
    /// As [`Ball::normal_pdf`], with `sigma` the positive parameter.
    pub fn rayleigh_pdf(
        &self,
        sigma: &Ball,
        prec: Precision,
        policy: &DomainPolicy,
    ) -> BoundResult<Ball> {
        const OP: &str = "Ball::rayleigh_pdf";
        let body = || -> BoundResult<Ball> {
            check_prec(OP, prec)?;
            let Some(sigma) = require_pos(OP, sigma, prec, policy)? else {
                return Ball::all_reals(prec);
            };
            let (lo, hi) = endpoint_signs(self, 0);
            if hi == Ordering::Less {
                return exact_ball(0, prec);
            }
            let Some(x) = clip_ball(OP, self, Some(&num(0)), None, prec)? else {
                return exact_ball(0, prec);
            };
            let sig2 = sigma.sqr(prec)?;
            let head = clone_ball(&x, prec)?.div(&sig2, prec)?;
            let quad = x.sqr(prec)?.div(&sig2, prec)?;
            let value = head.mul(&half_of(&quad, prec)?.negated().exp(prec)?, prec)?;
            let value = clip_nonneg(OP, &value, prec)?;
            if lo == Ordering::Less {
                hull_zero(OP, &value, prec)
            } else {
                Ok(value)
            }
        };
        body().map_err(|e| e.with_op(OP))
    }
}

/// `ln Gamma(v)` for an exact count `v >= 1`, composed at `prec`.
fn ln_gamma_count(op: &'static str, v: u128, prec: Precision) -> BoundResult<Ball> {
    let point = Ball::exact_w(ExactNum::from(v), prec).map_err(|e| e.with_op(op))?;
    ln_gamma_of(&point, prec)
}

/// `ln Gamma(v + 1)` for an exact count `v` (a log factorial).
fn ln_factorial(op: &'static str, v: u64, prec: Precision) -> BoundResult<Ball> {
    let vp1 = u128::from(v)
        .checked_add(1)
        .ok_or_else(|| resource(op, "count overflow"))?;
    ln_gamma_count(op, vp1, prec)
}

/// `ln C(n, k)` for exact counts `k <= n`, from log factorials.
fn ln_binom(op: &'static str, n: u64, k: u64, prec: Precision) -> BoundResult<Ball> {
    let nmk = n
        .checked_sub(k)
        .ok_or_else(|| domain(op, "k above n in a binomial coefficient"))?;
    ln_factorial(op, n, prec)?
        .sub(&ln_factorial(op, k, prec)?, prec)?
        .sub(&ln_factorial(op, nmk, prec)?, prec)
}

impl Ball {
    /// Poisson mass `lambda^k e^(-lambda) / k!` at the exact count `k` over the `lambda`
    /// ball: log form for `lambda` clear of `0`, direct form at the degenerate edge
    /// (`lambda = 0` is the mass at `k = 0`).
    ///
    /// # Errors
    /// `InvalidArgument` for a bad `prec` (checked first); `Domain` when the `lambda`
    /// ball misses `[0, inf)` (both policies) or straddles `0` under `Strict` (under
    /// `Clip` it is clipped to `[0, inf)` and enclosed by the direct form); `Resource`
    /// at the ceiling.
    pub fn poisson_pmf(
        k: u64,
        lambda: &Ball,
        prec: Precision,
        policy: &DomainPolicy,
    ) -> BoundResult<Ball> {
        const OP: &str = "Ball::poisson_pmf";
        let body = || -> BoundResult<Ball> {
            check_prec(OP, prec)?;
            let (lo, hi) = endpoint_signs(lambda, 0);
            if hi == Ordering::Less {
                return Err(domain(OP, "a lambda ball misses [0, inf)"));
            }
            let lambda = if lo == Ordering::Less {
                if is_strict(policy) {
                    return Err(domain(OP, "a lambda ball straddles 0 under Strict"));
                }
                match clip_ball(OP, lambda, Some(&num(0)), None, prec)? {
                    Some(b) => b,
                    None => return Err(domain(OP, "a lambda ball misses [0, inf)")),
                }
            } else {
                clone_ball(lambda, prec)?
            };
            if endpoint_signs(&lambda, 0).0 == Ordering::Greater {
                let head = ln_of(&lambda, prec)?.mul_exact(&ExactNum::from(k), prec)?;
                let log_value = head.sub(&lambda, prec)?;
                let log_value = log_value.sub(&ln_factorial(OP, k, prec)?, prec)?;
                let value = log_value.exp(prec)?;
                return clip_unit(OP, &value, prec);
            }
            let value = clone_ball(&lambda, prec)?
                .negated()
                .exp(prec)?
                .mul(&lambda.powi(k, prec)?, prec)?;
            let value = value.div(&ln_factorial(OP, k, prec)?.exp(prec)?, prec)?;
            clip_unit(OP, &value, prec)
        };
        body().map_err(|e| e.with_op(OP))
    }

    /// Binomial mass `C(n, k) prob^k (1 - prob)^(n - k)` at the exact counts `k`, `n`
    /// over the `prob` ball: log form for `prob` inside `(0, 1)`, direct form at the
    /// degenerate ends. `k > n` is exactly `0` (parameter validation first).
    ///
    /// # Errors
    /// `InvalidArgument` for a bad `prec` (checked first); `Domain` when the `prob` ball
    /// misses `[0, 1]` (both policies) or straddles an end under `Strict` (under `Clip`
    /// it is clipped to `[0, 1]`); `Resource` at the ceiling.
    pub fn binomial_pmf(
        k: u64,
        n: u64,
        prob: &Ball,
        prec: Precision,
        policy: &DomainPolicy,
    ) -> BoundResult<Ball> {
        const OP: &str = "Ball::binomial_pmf";
        let body = || -> BoundResult<Ball> {
            check_prec(OP, prec)?;
            let prob = require_prob(OP, prob, prec, policy)?;
            if k > n {
                return exact_ball(0, prec);
            }
            let nmk = n
                .checked_sub(k)
                .ok_or_else(|| resource(OP, "count overflow"))?;
            let one_minus = exact_ball(1, prec)?.sub(&prob, prec)?;
            if endpoint_signs(&prob, 0).0 == Ordering::Greater
                && endpoint_signs(&prob, 1).1 == Ordering::Less
            {
                let head = ln_of(&prob, prec)?.mul_exact(&ExactNum::from(k), prec)?;
                let tail = ln_of(&one_minus, prec)?.mul_exact(&ExactNum::from(nmk), prec)?;
                let log_value = ln_binom(OP, n, k, prec)?
                    .add(&head, prec)?
                    .add(&tail, prec)?;
                let value = log_value.exp(prec)?;
                return clip_unit(OP, &value, prec);
            }
            let coeff = ln_binom(OP, n, k, prec)?.exp(prec)?;
            let value = coeff
                .mul(&prob.powi(k, prec)?, prec)?
                .mul(&one_minus.powi(nmk, prec)?, prec)?;
            clip_unit(OP, &value, prec)
        };
        body().map_err(|e| e.with_op(OP))
    }

    /// Geometric mass `prob (1 - prob)^k` (failures before the first success) at the
    /// exact count `k` over the `prob` ball. Arithmetic only: answers at every valid
    /// `prec`, degenerate ends included (`prob = 0` is `0`, `prob = 1` the mass at `0`).
    ///
    /// # Errors
    /// `InvalidArgument` for a bad `prec` (checked first); `Domain` when the `prob` ball
    /// misses `[0, 1]` (both policies) or straddles an end under `Strict` (under `Clip`
    /// it is clipped to `[0, 1]`).
    pub fn geometric_pmf(
        k: u64,
        prob: &Ball,
        prec: Precision,
        policy: &DomainPolicy,
    ) -> BoundResult<Ball> {
        const OP: &str = "Ball::geometric_pmf";
        let body = || -> BoundResult<Ball> {
            check_prec(OP, prec)?;
            let prob = require_prob(OP, prob, prec, policy)?;
            let one_minus = exact_ball(1, prec)?.sub(&prob, prec)?;
            let value = prob.mul(&one_minus.powi(k, prec)?, prec)?;
            clip_unit(OP, &value, prec)
        };
        body().map_err(|e| e.with_op(OP))
    }

    /// Negative-binomial mass `C(k + r - 1, k) prob^r (1 - prob)^k` (failures before
    /// the `r`-th success, `r > 0` real) at the exact count `k` over the `r` and `prob`
    /// balls, by the log form. Degenerate `prob` ends are exact (`prob = 0` is `0`,
    /// `prob = 1` the mass at `0`); a non-exact `prob` ball reaching an end, or an `r`
    /// ball reaching `0` under `Clip`, is the unit hull `[0, 1]` (the log form is
    /// singular there and the mass is bounded).
    ///
    /// # Errors
    /// `InvalidArgument` for a bad `prec` (checked first); `Domain` when the `r` ball
    /// misses `(0, inf)` or the `prob` ball misses `[0, 1]` (both policies), or either
    /// straddles its boundary under `Strict`; `Resource` at the ceiling.
    pub fn negative_binomial_pmf(
        k: u64,
        r: &Ball,
        prob: &Ball,
        prec: Precision,
        policy: &DomainPolicy,
    ) -> BoundResult<Ball> {
        const OP: &str = "Ball::negative_binomial_pmf";
        let body = || -> BoundResult<Ball> {
            check_prec(OP, prec)?;
            let Some(r) = require_pos(OP, r, prec, policy)? else {
                return unit_ball(OP, prec);
            };
            let prob = require_prob(OP, prob, prec, policy)?;
            if exact_point(&prob, 0) {
                return exact_ball(0, prec);
            }
            if exact_point(&prob, 1) {
                return exact_ball(if k == 0 { 1 } else { 0 }, prec);
            }
            if endpoint_signs(&prob, 0).0 != Ordering::Greater
                || endpoint_signs(&prob, 1).1 != Ordering::Less
            {
                return unit_ball(OP, prec);
            }
            let kpr = clone_ball(&r, prec)?.add(&Ball::exact_w(ExactNum::from(k), prec)?, prec)?;
            let log_coeff = ln_gamma_of(&kpr, prec)?
                .sub(&ln_gamma_of(&r, prec)?, prec)?
                .sub(&ln_factorial(OP, k, prec)?, prec)?;
            let head = clone_ball(&r, prec)?.mul(&ln_of(&prob, prec)?, prec)?;
            let one_minus = exact_ball(1, prec)?.sub(&prob, prec)?;
            let tail = ln_of(&one_minus, prec)?.mul_exact(&ExactNum::from(k), prec)?;
            let log_value = log_coeff.add(&head, prec)?.add(&tail, prec)?;
            let value = log_value.exp(prec)?;
            clip_unit(OP, &value, prec)
        };
        body().map_err(|e| e.with_op(OP))
    }

    /// Hypergeometric mass `C(successes, k) C(population - successes, draws - k) /
    /// C(population, draws)` (successes in `draws` draws without replacement) at the
    /// exact counts, by log factorials. Every input is an exact count, so there is no
    /// domain to clip and no `DomainPolicy`: invalid counts are `Domain`, a `k` outside
    /// the support `max(0, draws - (population - successes)) ..= min(draws, successes)`
    /// is exactly `0`.
    ///
    /// # Errors
    /// `InvalidArgument` for a bad `prec` (checked first); `Domain` when
    /// `successes > population` or `draws > population`; `Resource` at the ceiling.
    pub fn hypergeometric_pmf(
        k: u64,
        draws: u64,
        successes: u64,
        population: u64,
        prec: Precision,
    ) -> BoundResult<Ball> {
        const OP: &str = "Ball::hypergeometric_pmf";
        let body = || -> BoundResult<Ball> {
            check_prec(OP, prec)?;
            if successes > population || draws > population {
                return Err(domain(OP, "successes or draws above population"));
            }
            let failures = population
                .checked_sub(successes)
                .ok_or_else(|| resource(OP, "count overflow"))?;
            // k below the support bottom max(0, draws - failures), stated
            // without the subtraction: k + failures < draws.
            let below = k.checked_add(failures).is_some_and(|s| s < draws);
            let hi = draws.min(successes);
            if below || k > hi {
                return exact_ball(0, prec);
            }
            let nmk = draws
                .checked_sub(k)
                .ok_or_else(|| resource(OP, "count overflow"))?;
            let log_value = ln_binom(OP, successes, k, prec)?
                .add(&ln_binom(OP, failures, nmk, prec)?, prec)?
                .sub(&ln_binom(OP, population, draws, prec)?, prec)?;
            let value = log_value.exp(prec)?;
            clip_unit(OP, &value, prec)
        };
        body().map_err(|e| e.with_op(OP))
    }
}
