//! Ball distribution densities, mass functions, CDFs and quantiles (slices
//! (a)/(b)/(c) of the ball-variants family, Jeff 2027-01-01): the twenty univariate
//! `pdf`/`pmf` kernels
//! of `zenith-float-num` `dist.rs` enclosed over ball `x` and ball parameters by
//! composition of the certified ball operations (arithmetic, elementary, gamma
//! family), and the twenty CDFs on a ball incomplete gamma/beta substrate
//! (`Ball::gammainc`, `Ball::gammainc_upper`, `Ball::betainc`, mirroring the num
//! names and argument order). The substrate's regularized ratios `P`/`Q` are both
//! evaluated internally by directed corner evaluation of the correctly rounded num
//! kernels (monotone in each argument); the public unregularized incomplete gammas
//! are `P * Gamma` / `Q * Gamma` by composition, the unregularized function not
//! being monotone in its shape. Quantiles (slice (c)) are methods on the `q` ball:
//! the elementary closed forms by composition, the inverse-special forms
//! (normal/lognormal/gamma/chi-squared/beta/student-t/F) by a bracket certified
//! against the ball CDF enclosures of slice (b) (the num quantile kernel only
//! seeds the bracket; it is not correctly rounded, so no corner value of it is
//! trusted), and the discrete forms as the exact `k` range whose ends are
//! certified against the ball CDF enclosures. The multivariate densities
//! (slice (d)) are methods on the `x` container (`BallVec` for multivariate normal
//! and Dirichlet, `BallMat` for Wishart), parameter order as the exact kernels:
//! multivariate normal by the ball Cholesky factor of the covariance
//! (`logdet_spd` plus `quad_form`), Dirichlet by the direct pow-factor form (pdf)
//! and the log-gamma/log sum (log-pdf) over the component box, which contains the
//! simplex, and Wishart by the Cholesky factor of the scale matrix (trace solve
//! and log-determinant) with the determinant factor from `logdet_spd` when `x` is
//! certified positive definite and from the symmetric eigenvalue enclosures
//! otherwise. Univariate log densities are not part of the exact
//! 66-kernel family and are not added here.
//!
//! Semantics. The result encloses the exact kernel's value at every point of the input
//! balls at which that value is a finite real. Parameter validation comes first, as on
//! the exact side: a parameter ball that misses its valid set entirely is `Domain`
//! under both policies; one that straddles the validity boundary is `Domain` under
//! `Strict` and, under `Clip`, encloses over the valid part -- by clipping to the valid
//! set where the formula is regular at the boundary (a probability in `[0, 1]`, a Poisson
//! rate at `0`), and by the all-reals ball where a density is unbounded or the composed
//! formula is singular at the boundary (a scale or shape reaching `0`, as `Ball::ln` and
//! `Ball::beta` already answer at their boundaries). Bounded answers take the bounded
//! hull instead: a CDF or mass function at a boundary straddle is the unit hull `[0, 1]`
//! where no sharper regular form applies. `x` itself is never a domain error: outside
//! its support a density is the true `0` and a CDF the true `0` or `1` (the exact
//! contract), so an `x` ball straddling a support edge encloses the hull of the exterior
//! value and the formula over the clipped inside part, an `x` ball clear of the support
//! is exact, and a density support-edge singularity inside the `x` ball (gamma/beta/
//! chi-squared/Weibull/F shape below the threshold at `0` or `1`) is the all-reals ball
//! under both policies, the image being unbounded; CDFs are continuous at their support
//! edges, so no CDF answer is unbounded. Count parameters (`k`, binomial `n`, the
//! hypergeometric counts) are exact `u64` integers, never balls: a count is not a real
//! parameter to enclose over. Composition runs at `prec`; each leaf carries its own
//! guard width, so a kernel using `ln`/`exp`/`ln_gamma`/`pow` or the substrate is
//! `Resource` when `prec + 64` exceeds `MAX_PRECISION` (the elementary/special
//! ceiling), while the arithmetic-only kernels (`uniform_pdf`, `geometric_pmf`,
//! `uniform_cdf`, `geometric_cdf`, `uniform_quantile`, `geometric_quantile`)
//! answer at every valid `prec`. Densities are
//! intersected with `[0, inf)`, mass functions and CDFs with `[0, 1]`, which only
//! tightens the enclosure. Radius is honest by construction; no tightness factor is
//! claimed where composition or a hull loses correlation.
//!
//! Multivariate semantics (slice (d)). Shape first after `prec`: a dimension
//! mismatch or `n < 2` is `DimensionMismatch`. Parameters validate next: a
//! covariance/scale ball certified to hold no symmetric positive-definite matrix
//! (disjoint symmetry pair or a certified non-positive Cholesky pivot), a
//! Dirichlet `alpha` ball missing `(0, inf)`, or a Wishart `nu` ball missing
//! `(n - 1, inf)` is `Domain` under both policies. A parameter ball that straddles
//! validity -- an `alpha` reaching `0`, a `nu` reaching `n - 1`, or a
//! covariance/scale whose Cholesky pivot is undecided, so positive-definiteness
//! can neither be certified for the whole ball nor refuted -- is `Domain` under
//! `Strict` and the all-reals ball under `Clip` (the density is unbounded or the
//! composed formula singular at the boundary, as in 16.DIST.3). The symmetric
//! reading of a matrix ball is the lower triangle with overlapping symmetry pairs
//! (16.LA1.2), a superset of the symmetric matrices in the ball, so enclosures
//! over it enclose the valid part. `x` is never a domain error: a Dirichlet `x`
//! ball that cannot meet the simplex and a Wishart `x` ball holding no symmetric
//! matrix (or a certified negative determinant) are exact `0` for the pdf and
//! all reals for the log-pdf (no finite value); a Dirichlet pdf hulls `0` with
//! the direct form unless every component is exact on the simplex, and a Wishart
//! pdf hulls `0` unless `x` is certified positive definite. A log-pdf encloses
//! the finite values in the balls: a Dirichlet log-pdf with a component reaching
//! `0` (and `alpha_i` not exactly `1`) and a Wishart log-pdf whose `x` is not
//! certified positive definite (unless `nu` is exactly `n + 1`, when the
//! determinant factor is `1` and the remaining formula encloses the finite
//! values on the positive-semidefinite part) are all reals, the finite values
//! being unbounded or uncertified at the support boundary. Box/simplex and
//! lower-triangle supersets lose correlation; no tightness factor is claimed.

use core::cmp::Ordering;

use zenith_float_num::working_width::WorkingWidth;
use zenith_float_num::{Consts, ExactNum, RoundingMode, EXPONENT_MIN};

use crate::array::{BallMat, BallVec};
use crate::ball::Ball;
use crate::bridge::{constant_ball, Constant};
use crate::cholesky::BallCholesky;
use crate::error::{BoundError, BoundResult};
use crate::mag::Mag;
use crate::policy::{DomainPolicy, EigOpts};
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

/// Guard bits of the substrate working precision over `prec` (as 16.S4c.2): the
/// correctly rounded num kernels are evaluated directed at `prec + GUARD_BITS`;
/// a working width above `MAX_PRECISION` is an honest `Resource`.
const GUARD_BITS: Precision = 64;

fn working_prec(op: &'static str, prec: Precision) -> BoundResult<Precision> {
    match prec.checked_add(GUARD_BITS) {
        Some(wp) if wp <= MAX_PRECISION => Ok(wp),
        _ => Err(resource(op, "working precision above MAX_PRECISION")),
    }
}

fn consts(op: &'static str) -> BoundResult<Consts> {
    Consts::new().map_err(|_| resource(op, "zf constants cache"))
}

/// The hull of two balls: `[min lo, max hi]` through outward endpoints; an
/// unbounded end is the all-reals ball.
fn hull_balls(op: &'static str, a: &Ball, b: &Ball, prec: Precision) -> BoundResult<Ball> {
    match (endpoints(op, a, prec)?, endpoints(op, b, prec)?) {
        (Some((al, ah)), Some((bl, bh))) => {
            let l = if cmp(&al, &bl) == Some(Ordering::Greater) {
                bl
            } else {
                al
            };
            let h = if cmp(&ah, &bh) == Some(Ordering::Less) {
                bh
            } else {
                ah
            };
            interval_ball(op, &l, &h, prec)
        }
        _ => Ball::all_reals(prec),
    }
}

/// The hull of `1` and `x`: the above-support answer of a CDF straddling its
/// upper support edge, `1` outside and the formula inside.
fn hull_one(op: &'static str, x: &Ball, prec: Precision) -> BoundResult<Ball> {
    match endpoints(op, x, prec)? {
        None => Ball::all_reals(prec),
        Some((l, h)) => {
            let l = if cmp(&l, &num(1)) == Some(Ordering::Greater) {
                num(1)
            } else {
                l
            };
            let h = if cmp(&h, &num(1)) == Some(Ordering::Less) {
                num(1)
            } else {
                h
            };
            interval_ball(op, &l, &h, prec)
        }
    }
}

/// A CDF enclosure finished into `[0, 1]`: the interval clamped at both ends.
/// The caller has already hulled any support-exterior value (`0` below, `1`
/// above) into `x`, so clamping only tightens; a formula ball clear below `0`
/// (its support-exterior part) finishes as exactly `0`, clear above `1` as
/// exactly `1`.
fn cdf_finish(op: &'static str, x: &Ball, prec: Precision) -> BoundResult<Ball> {
    match endpoints(op, x, prec)? {
        None => unit_ball(op, prec),
        Some((l, h)) => {
            let clamp = |v: ExactNum| {
                if cmp(&v, &num(0)) == Some(Ordering::Less) {
                    num(0)
                } else if cmp(&v, &num(1)) == Some(Ordering::Greater) {
                    num(1)
                } else {
                    v
                }
            };
            interval_ball(op, &clamp(l), &clamp(h), prec)
        }
    }
}

/// The exact point ball at an endpoint value.
fn point_ball(v: &ExactNum, prec: Precision) -> BoundResult<Ball> {
    Ball::exact_w(num_value(v), prec)
}

/// The exact point ball at a count (counts past `u64` arrive as `u128`).
fn count_ball(op: &'static str, v: u128, prec: Precision) -> BoundResult<Ball> {
    Ball::exact_w(ExactNum::from(v), prec).map_err(|e| e.with_op(op))
}

/// `Phi(z) = erfc(-z / sqrt(2)) / 2` composed at `prec` (the erfc form keeps
/// the lower tail as the computed quantity).
fn phi_of_z(op: &'static str, z: &Ball, prec: Precision) -> BoundResult<Ball> {
    let sqrt2 = const_of(op, &Constant::Sqrt2, prec)?;
    let arg = clone_ball(z, prec)?.negated().div(&sqrt2, prec)?;
    arg.erfc(prec)?.mul_2exp(-1, prec)
}

/// One directed point value of the regularized incomplete gamma ratio:
/// `P(a, x) = gamma_inc(a, x) / Gamma(a)` (`upper` false) or
/// `Q(a, x) = Gamma_inc(a, x) / Gamma(a)` (`upper` true), rounded toward
/// `rm` at `wp`. Both num kernels and the division are correctly rounded, so
/// evaluating the numerator and denominator toward opposite ends and dividing
/// toward `rm` bounds the exact ratio on the `rm` side.
fn reg_gamma_point(
    a: &ExactNum,
    x: &ExactNum,
    upper: bool,
    wp: Precision,
    rm: RoundingMode,
    cc: &mut Consts,
) -> ExactNum {
    let (num_rm, den_rm) = match rm {
        RoundingMode::Down => (RoundingMode::Down, RoundingMode::Up),
        RoundingMode::Up
        | RoundingMode::None
        | RoundingMode::ToZero
        | RoundingMode::FromZero
        | RoundingMode::ToEven
        | RoundingMode::ToOdd => (RoundingMode::Up, RoundingMode::Down),
    };
    let n = if upper {
        a.gammainc_upper(x, wp, num_rm, cc)
    } else {
        a.gammainc(x, wp, num_rm, cc)
    };
    let d = a.gamma(wp, den_rm, cc);
    ExactNum::div_ref(&n, &d, wp, rm)
}

/// The regularized incomplete gamma over the `a` and `x` balls by directed
/// corner evaluation: `P(a, x)` is increasing in `x` and decreasing in `a`
/// (a gamma shape increase shifts the distribution right), `Q = 1 - P` the
/// reverse, so the image of the rectangle is the interval between the two
/// named corners. The caller validated `a` clear of `0`; `x` is clipped to
/// `[0, inf)` here (composition enclosures of a non-negative quantity can
/// dip below `0`). An unbounded end is the unit hull.
fn reg_gamma_ball(
    op: &'static str,
    upper: bool,
    a: &Ball,
    x: &Ball,
    prec: Precision,
) -> BoundResult<Ball> {
    let Some(x) = clip_ball(op, x, Some(&num(0)), None, prec)? else {
        return exact_ball(if upper { 1 } else { 0 }, prec);
    };
    if exact_point(&x, 0) {
        return exact_ball(if upper { 1 } else { 0 }, prec);
    }
    let wp = working_prec(op, prec)?;
    let (Some((a_lo, a_hi)), Some((x_lo, x_hi))) =
        (endpoints(op, a, prec)?, endpoints(op, &x, prec)?)
    else {
        return unit_ball(op, prec);
    };
    let mut cc = consts(op)?;
    // The clipped ball's outward endpoints can dip below 0 by the interval
    // rounding; the corner argument is clamped back into the domain (the
    // regularized ratio is monotone in x, so clamping only tightens).
    let x_lo = if cmp(&x_lo, &num(0)) == Some(Ordering::Less) {
        num(0)
    } else {
        x_lo
    };
    let (lo_a, lo_x, hi_a, hi_x) = if upper {
        (&a_lo, &x_hi, &a_hi, &x_lo)
    } else {
        (&a_hi, &x_lo, &a_lo, &x_hi)
    };
    let l = reg_gamma_point(lo_a, lo_x, upper, wp, RoundingMode::Down, &mut cc);
    let h = reg_gamma_point(hi_a, hi_x, upper, wp, RoundingMode::Up, &mut cc);
    cdf_finish(op, &interval_ball(op, &l, &h, prec)?, prec)
}

/// The regularized incomplete beta `I_x(a, b)` over the `a`, `b` and `x`
/// balls by directed corner evaluation: increasing in `x` and `b`, decreasing
/// in `a`, so the image of the box is the interval between the two named
/// corners, each a directed value of the correctly rounded num `betainc`
/// kernel. The caller validated `a`/`b` clear of `0` and clipped `x` to
/// `[0, 1]` (a composition enclosure is clipped here again, harmlessly). An
/// unbounded end is the unit hull.
fn betainc_ball(
    op: &'static str,
    a: &Ball,
    b: &Ball,
    x: &Ball,
    prec: Precision,
) -> BoundResult<Ball> {
    let Some(x) = clip_ball(op, x, Some(&num(0)), Some(&num(1)), prec)? else {
        return unit_ball(op, prec);
    };
    if exact_point(&x, 0) {
        return exact_ball(0, prec);
    }
    if exact_point(&x, 1) {
        return exact_ball(1, prec);
    }
    let wp = working_prec(op, prec)?;
    let (Some((a_lo, a_hi)), Some((b_lo, b_hi)), Some((x_lo, x_hi))) = (
        endpoints(op, a, prec)?,
        endpoints(op, b, prec)?,
        endpoints(op, &x, prec)?,
    ) else {
        return unit_ball(op, prec);
    };
    // As in reg_gamma_ball, the clipped ball's outward endpoints can leave
    // [0, 1] by the interval rounding; clamp the corner arguments back
    // into the domain (monotone in x, so clamping only tightens).
    let x_lo = if cmp(&x_lo, &num(0)) == Some(Ordering::Less) {
        num(0)
    } else {
        x_lo
    };
    let x_hi = if cmp(&x_hi, &num(1)) == Some(Ordering::Greater) {
        num(1)
    } else {
        x_hi
    };
    let mut cc = consts(op)?;
    let l = a_hi.betainc(&b_lo, &x_lo, wp, RoundingMode::Down, &mut cc);
    let h = a_lo.betainc(&b_hi, &x_hi, wp, RoundingMode::Up, &mut cc);
    cdf_finish(op, &interval_ball(op, &l, &h, prec)?, prec)
}

impl Ball {
    /// Lower incomplete gamma `gamma_inc(self, x) = int_0^x t^(self-1) e^-t dt`
    /// over the shape and `x` balls (slice (b) substrate, CONTRACT 16.DIST.7),
    /// enclosed as `P(self, x) * Gamma(self)`: the regularized ratio by
    /// directed corner evaluation (monotone in each argument), `Gamma` by the
    /// certified ball op, the product by ball multiplication. The
    /// unregularized function is not monotone in the shape, so no corner form
    /// exists; correlation loss between the two factors is accepted and the
    /// radius is honest, with no tightness claim. Domain `self > 0`,
    /// `x >= 0` (the num kernel's `gammainc_upper` shape-`0` exponential-
    /// integral case is a stated restriction of this slice, not enclosed).
    /// `x = 0` is exactly `0`.
    ///
    /// # Errors
    /// `InvalidArgument` for a bad `prec` (checked first); `Domain` when a
    /// ball misses its valid set (both policies) or straddles its boundary
    /// under `Strict`; under `Clip` an `x` straddle is clipped to `[0, inf)`
    /// and a shape straddle is the all-reals ball (unbounded as shape -> 0+
    /// at any `x > 0`); `Resource` at the ceiling (`prec + 64 >
    /// MAX_PRECISION`), after the exact `x = 0` answer.
    pub fn gammainc(&self, x: &Ball, prec: Precision, policy: &DomainPolicy) -> BoundResult<Ball> {
        const OP: &str = "Ball::gammainc";
        let body = || -> BoundResult<Ball> {
            check_prec(OP, prec)?;
            let shape = require_pos(OP, self, prec, policy)?;
            let (lo, hi) = endpoint_signs(x, 0);
            if hi == Ordering::Less {
                return Err(domain(OP, "an x ball misses [0, inf)"));
            }
            let x = if lo == Ordering::Less {
                if is_strict(policy) {
                    return Err(domain(OP, "an x ball straddles 0 under Strict"));
                }
                match clip_ball(OP, x, Some(&num(0)), None, prec)? {
                    Some(b) => b,
                    None => return Err(domain(OP, "an x ball misses [0, inf)")),
                }
            } else {
                clone_ball(x, prec)?
            };
            if exact_point(&x, 0) {
                return exact_ball(0, prec);
            }
            let Some(shape) = shape else {
                return Ball::all_reals(prec);
            };
            let p = reg_gamma_ball(OP, false, &shape, &x, prec)?;
            let value = p.mul(&shape.gamma(prec, &clip())?, prec)?;
            clip_nonneg(OP, &value, prec)
        };
        body().map_err(|e| e.with_op(OP))
    }

    /// Upper incomplete gamma `Gamma_inc(self, x) = int_x^inf t^(self-1)
    /// e^-t dt` over the shape and `x` balls, enclosed as
    /// `Q(self, x) * Gamma(self)` as [`Ball::gammainc`]. `x = 0` is
    /// `Gamma(self)` through the certified ball op.
    ///
    /// # Errors
    /// As [`Ball::gammainc`].
    pub fn gammainc_upper(
        &self,
        x: &Ball,
        prec: Precision,
        policy: &DomainPolicy,
    ) -> BoundResult<Ball> {
        const OP: &str = "Ball::gammainc_upper";
        let body = || -> BoundResult<Ball> {
            check_prec(OP, prec)?;
            let shape = require_pos(OP, self, prec, policy)?;
            let (lo, hi) = endpoint_signs(x, 0);
            if hi == Ordering::Less {
                return Err(domain(OP, "an x ball misses [0, inf)"));
            }
            let x = if lo == Ordering::Less {
                if is_strict(policy) {
                    return Err(domain(OP, "an x ball straddles 0 under Strict"));
                }
                match clip_ball(OP, x, Some(&num(0)), None, prec)? {
                    Some(b) => b,
                    None => return Err(domain(OP, "an x ball misses [0, inf)")),
                }
            } else {
                clone_ball(x, prec)?
            };
            let Some(shape) = shape else {
                return Ball::all_reals(prec);
            };
            if exact_point(&x, 0) {
                return clip_nonneg(OP, &shape.gamma(prec, &clip())?, prec);
            }
            let q = reg_gamma_ball(OP, true, &shape, &x, prec)?;
            let value = q.mul(&shape.gamma(prec, &clip())?, prec)?;
            clip_nonneg(OP, &value, prec)
        };
        body().map_err(|e| e.with_op(OP))
    }

    /// Regularized incomplete beta `I_x(self, b)` over the `self`, `b` and
    /// `x` balls (slice (b) substrate, CONTRACT 16.DIST.7), by directed
    /// corner evaluation of the correctly rounded num `betainc` kernel
    /// (increasing in `x` and `b`, decreasing in `self`). Domain `self > 0`,
    /// `b > 0`, `x in [0, 1]`; `x = 0` is exactly `0`, `x = 1` exactly `1`.
    ///
    /// # Errors
    /// `InvalidArgument` for a bad `prec` (checked first); `Domain` when a
    /// ball misses its valid set (both policies) or straddles its boundary
    /// under `Strict`; under `Clip` an `x` straddle is clipped to `[0, 1]`
    /// and a shape straddle is the unit hull `[0, 1]` (the value is bounded,
    /// the corner form singular at shape `0`); `Resource` at the ceiling,
    /// after the exact end answers.
    pub fn betainc(
        &self,
        b: &Ball,
        x: &Ball,
        prec: Precision,
        policy: &DomainPolicy,
    ) -> BoundResult<Ball> {
        const OP: &str = "Ball::betainc";
        let body = || -> BoundResult<Ball> {
            check_prec(OP, prec)?;
            let a = require_pos(OP, self, prec, policy)?;
            let b = require_pos(OP, b, prec, policy)?;
            let (lo0, hi0) = endpoint_signs(x, 0);
            let (lo1, hi1) = endpoint_signs(x, 1);
            if hi0 == Ordering::Less || lo1 == Ordering::Greater {
                return Err(domain(OP, "an x ball misses [0, 1]"));
            }
            let x = if lo0 == Ordering::Less || hi1 == Ordering::Greater {
                if is_strict(policy) {
                    return Err(domain(OP, "an x ball straddles [0, 1] under Strict"));
                }
                match clip_ball(OP, x, Some(&num(0)), Some(&num(1)), prec)? {
                    Some(v) => v,
                    None => return Err(domain(OP, "an x ball misses [0, 1]")),
                }
            } else {
                clone_ball(x, prec)?
            };
            if exact_point(&x, 0) {
                return exact_ball(0, prec);
            }
            if exact_point(&x, 1) {
                return exact_ball(1, prec);
            }
            let (Some(a), Some(b)) = (a, b) else {
                return unit_ball(OP, prec);
            };
            betainc_ball(OP, &a, &b, &x, prec)
        };
        body().map_err(|e| e.with_op(OP))
    }
}

impl Ball {
    /// Normal CDF `Phi((x - mu) / sigma)` over the `x`, `mu` and `sigma`
    /// balls, by the erfc form. Support all reals.
    ///
    /// # Errors
    /// `InvalidArgument` for a bad `prec` (checked first); `Domain` when the
    /// `sigma` ball misses `(0, inf)` (both policies) or reaches `0` under
    /// `Strict` (under `Clip` the unit hull: a CDF is bounded, the step limit
    /// at `sigma = 0` is not a formula value); `Resource` at the ceiling
    /// (`prec + 64 > MAX_PRECISION`).
    pub fn normal_cdf(
        &self,
        mu: &Ball,
        sigma: &Ball,
        prec: Precision,
        policy: &DomainPolicy,
    ) -> BoundResult<Ball> {
        const OP: &str = "Ball::normal_cdf";
        let body = || -> BoundResult<Ball> {
            check_prec(OP, prec)?;
            let Some(sigma) = require_pos(OP, sigma, prec, policy)? else {
                return unit_ball(OP, prec);
            };
            let z = clone_ball(self, prec)?.sub(mu, prec)?.div(&sigma, prec)?;
            cdf_finish(OP, &phi_of_z(OP, &z, prec)?, prec)
        };
        body().map_err(|e| e.with_op(OP))
    }

    /// Gamma CDF `P(alpha, x / beta)` (scale `beta`) over the `x`, `alpha`
    /// and `beta` balls, on the regularized incomplete gamma substrate.
    /// Support `x >= 0`, `0` below it.
    ///
    /// # Errors
    /// As [`Ball::normal_cdf`], with `alpha`/`beta` the positive parameters.
    pub fn gamma_cdf(
        &self,
        alpha: &Ball,
        beta: &Ball,
        prec: Precision,
        policy: &DomainPolicy,
    ) -> BoundResult<Ball> {
        const OP: &str = "Ball::gamma_cdf";
        let body = || -> BoundResult<Ball> {
            check_prec(OP, prec)?;
            let (Some(alpha), Some(beta)) = (
                require_pos(OP, alpha, prec, policy)?,
                require_pos(OP, beta, prec, policy)?,
            ) else {
                return unit_ball(OP, prec);
            };
            let (lo, hi) = endpoint_signs(self, 0);
            if hi == Ordering::Less {
                return exact_ball(0, prec);
            }
            let Some(x) = clip_ball(OP, self, Some(&num(0)), None, prec)? else {
                return exact_ball(0, prec);
            };
            let t = clone_ball(&x, prec)?.div(&beta, prec)?;
            let value = reg_gamma_ball(OP, false, &alpha, &t, prec)?;
            let value = if lo == Ordering::Less {
                hull_zero(OP, &value, prec)?
            } else {
                value
            };
            cdf_finish(OP, &value, prec)
        };
        body().map_err(|e| e.with_op(OP))
    }

    /// Beta CDF `I_x(alpha, beta)` over the `x`, `alpha` and `beta` balls,
    /// on the regularized incomplete beta substrate. Support `x in [0, 1]`,
    /// `0` below it and `1` above it.
    ///
    /// # Errors
    /// As [`Ball::normal_cdf`], with `alpha`/`beta` the positive parameters.
    pub fn beta_cdf(
        &self,
        alpha: &Ball,
        beta: &Ball,
        prec: Precision,
        policy: &DomainPolicy,
    ) -> BoundResult<Ball> {
        const OP: &str = "Ball::beta_cdf";
        let body = || -> BoundResult<Ball> {
            check_prec(OP, prec)?;
            let (Some(alpha), Some(beta)) = (
                require_pos(OP, alpha, prec, policy)?,
                require_pos(OP, beta, prec, policy)?,
            ) else {
                return unit_ball(OP, prec);
            };
            let (lo0, hi0) = endpoint_signs(self, 0);
            let (lo1, hi1) = endpoint_signs(self, 1);
            if hi0 == Ordering::Less {
                return exact_ball(0, prec);
            }
            if lo1 == Ordering::Greater {
                return exact_ball(1, prec);
            }
            let Some(x) = clip_ball(OP, self, Some(&num(0)), Some(&num(1)), prec)? else {
                return unit_ball(OP, prec);
            };
            let value = betainc_ball(OP, &alpha, &beta, &x, prec)?;
            let value = if lo0 == Ordering::Less {
                hull_zero(OP, &value, prec)?
            } else {
                value
            };
            let value = if hi1 == Ordering::Greater {
                hull_one(OP, &value, prec)?
            } else {
                value
            };
            cdf_finish(OP, &value, prec)
        };
        body().map_err(|e| e.with_op(OP))
    }

    /// Chi-squared CDF `P(k / 2, x / 2)` over the `x` and `k` balls, on the
    /// regularized incomplete gamma substrate. Support `x >= 0`, `0` below
    /// it.
    ///
    /// # Errors
    /// As [`Ball::normal_cdf`], with `k` the positive parameter.
    pub fn chi_squared_cdf(
        &self,
        k: &Ball,
        prec: Precision,
        policy: &DomainPolicy,
    ) -> BoundResult<Ball> {
        const OP: &str = "Ball::chi_squared_cdf";
        let body = || -> BoundResult<Ball> {
            check_prec(OP, prec)?;
            let Some(k) = require_pos(OP, k, prec, policy)? else {
                return unit_ball(OP, prec);
            };
            let (lo, hi) = endpoint_signs(self, 0);
            if hi == Ordering::Less {
                return exact_ball(0, prec);
            }
            let Some(x) = clip_ball(OP, self, Some(&num(0)), None, prec)? else {
                return exact_ball(0, prec);
            };
            let value = reg_gamma_ball(OP, false, &half_of(&k, prec)?, &half_of(&x, prec)?, prec)?;
            let value = if lo == Ordering::Less {
                hull_zero(OP, &value, prec)?
            } else {
                value
            };
            cdf_finish(OP, &value, prec)
        };
        body().map_err(|e| e.with_op(OP))
    }

    /// Student-`t` CDF over the `x` and `nu` balls: with
    /// `x_b = nu / (nu + x^2)`, `I_{x_b}(nu / 2, 1 / 2) / 2` at and below
    /// `0`, `1` minus that at and above `0`, on the incomplete beta
    /// substrate; an `x` ball straddling `0` encloses by the endpoint values
    /// (the CDF is increasing in `x`). Support all reals.
    ///
    /// # Errors
    /// As [`Ball::normal_cdf`], with `nu` the positive parameter.
    pub fn student_t_cdf(
        &self,
        nu: &Ball,
        prec: Precision,
        policy: &DomainPolicy,
    ) -> BoundResult<Ball> {
        const OP: &str = "Ball::student_t_cdf";
        let body = || -> BoundResult<Ball> {
            check_prec(OP, prec)?;
            let Some(nu) = require_pos(OP, nu, prec, policy)? else {
                return unit_ball(OP, prec);
            };
            let (lo, hi) = endpoint_signs(self, 0);
            if lo == Ordering::Less && hi == Ordering::Greater {
                let Some((x_lo, x_hi)) = endpoints(OP, self, prec)? else {
                    return unit_ball(OP, prec);
                };
                let lower = point_ball(&x_lo, prec)?.student_t_cdf(&nu, prec, policy)?;
                let upper = point_ball(&x_hi, prec)?.student_t_cdf(&nu, prec, policy)?;
                return cdf_finish(OP, &hull_balls(OP, &lower, &upper, prec)?, prec);
            }
            let den = clone_ball(&nu, prec)?.add(&self.sqr(prec)?, prec)?;
            let x_b = clone_ball(&nu, prec)?.div(&den, prec)?;
            let half = exact_ball(1, prec)?.mul_2exp(-1, prec)?;
            let tail =
                betainc_ball(OP, &half_of(&nu, prec)?, &half, &x_b, prec)?.mul_2exp(-1, prec)?;
            let value = if hi != Ordering::Greater {
                tail
            } else {
                exact_ball(1, prec)?.sub(&tail, prec)?
            };
            cdf_finish(OP, &value, prec)
        };
        body().map_err(|e| e.with_op(OP))
    }

    /// Exponential CDF `1 - e^(-lambda x)` (rate `lambda`) over the `x` and
    /// `lambda` balls, by `-expm1(-lambda x)`. Support `x >= 0`, `0` below
    /// it.
    ///
    /// # Errors
    /// As [`Ball::normal_cdf`], with `lambda` the positive parameter.
    pub fn exponential_cdf(
        &self,
        lambda: &Ball,
        prec: Precision,
        policy: &DomainPolicy,
    ) -> BoundResult<Ball> {
        const OP: &str = "Ball::exponential_cdf";
        let body = || -> BoundResult<Ball> {
            check_prec(OP, prec)?;
            let Some(lambda) = require_pos(OP, lambda, prec, policy)? else {
                return unit_ball(OP, prec);
            };
            let (lo, hi) = endpoint_signs(self, 0);
            if hi == Ordering::Less {
                return exact_ball(0, prec);
            }
            let Some(x) = clip_ball(OP, self, Some(&num(0)), None, prec)? else {
                return exact_ball(0, prec);
            };
            let arg = clone_ball(&lambda, prec)?.mul(&x, prec)?;
            let value = arg.negated().expm1(prec)?.negated();
            let value = if lo == Ordering::Less {
                hull_zero(OP, &value, prec)?
            } else {
                value
            };
            cdf_finish(OP, &value, prec)
        };
        body().map_err(|e| e.with_op(OP))
    }

    /// Uniform CDF on `[a, b]`: `0` at and below `a`, `(x - a) / (b - a)`
    /// inside, `1` at and above `b`, over the `x`, `a` and `b` balls.
    /// Arithmetic only: answers at every valid `prec`.
    ///
    /// # Errors
    /// `InvalidArgument` for a bad `prec` (checked first); `Domain` when no
    /// pair `a < b` exists in the endpoint balls (both policies) or some
    /// pair has `a >= b` under `Strict`; under `Clip` a width that can reach
    /// `0` is the unit hull, except `x` clear at or below every `a` is
    /// exactly `0` and `x` clear at or above every `b` is exactly `1`.
    pub fn uniform_cdf(
        &self,
        a: &Ball,
        b: &Ball,
        prec: Precision,
        policy: &DomainPolicy,
    ) -> BoundResult<Ball> {
        const OP: &str = "Ball::uniform_cdf";
        let body = || -> BoundResult<Ball> {
            check_prec(OP, prec)?;
            if a.ge(b) == Tri::True {
                return Err(domain(OP, "no pair a < b in the endpoint balls"));
            }
            if self.le(a) == Tri::True {
                if a.lt(b) != Tri::True && is_strict(policy) {
                    return Err(domain(OP, "an endpoint pair has a >= b under Strict"));
                }
                return exact_ball(0, prec);
            }
            if self.ge(b) == Tri::True {
                if a.lt(b) != Tri::True && is_strict(policy) {
                    return Err(domain(OP, "an endpoint pair has a >= b under Strict"));
                }
                return exact_ball(1, prec);
            }
            if a.lt(b) != Tri::True {
                if is_strict(policy) {
                    return Err(domain(OP, "an endpoint pair has a >= b under Strict"));
                }
                return unit_ball(OP, prec);
            }
            let width = clone_ball(b, prec)?.sub(a, prec)?;
            let value = clone_ball(self, prec)?.sub(a, prec)?.div(&width, prec)?;
            let value = if self.lt(a) != Tri::False {
                hull_zero(OP, &value, prec)?
            } else {
                value
            };
            let value = if self.gt(b) != Tri::False {
                hull_one(OP, &value, prec)?
            } else {
                value
            };
            cdf_finish(OP, &value, prec)
        };
        body().map_err(|e| e.with_op(OP))
    }

    /// F-distribution CDF `I_z(d1 / 2, d2 / 2)` at `z = d1 x / (d1 x + d2)`
    /// over the `x`, `d1` and `d2` balls, on the incomplete beta substrate.
    /// Support `x >= 0`, `0` below it.
    ///
    /// # Errors
    /// As [`Ball::normal_cdf`], with `d1`/`d2` the positive parameters.
    pub fn f_cdf(
        &self,
        d1: &Ball,
        d2: &Ball,
        prec: Precision,
        policy: &DomainPolicy,
    ) -> BoundResult<Ball> {
        const OP: &str = "Ball::f_cdf";
        let body = || -> BoundResult<Ball> {
            check_prec(OP, prec)?;
            let (Some(d1), Some(d2)) = (
                require_pos(OP, d1, prec, policy)?,
                require_pos(OP, d2, prec, policy)?,
            ) else {
                return unit_ball(OP, prec);
            };
            let (lo, hi) = endpoint_signs(self, 0);
            if hi == Ordering::Less {
                return exact_ball(0, prec);
            }
            let Some(x) = clip_ball(OP, self, Some(&num(0)), None, prec)? else {
                return exact_ball(0, prec);
            };
            let t = clone_ball(&d1, prec)?.mul(&x, prec)?;
            let z = clone_ball(&t, prec)?.div(&t.add(&d2, prec)?, prec)?;
            let value = betainc_ball(OP, &half_of(&d1, prec)?, &half_of(&d2, prec)?, &z, prec)?;
            let value = if lo == Ordering::Less {
                hull_zero(OP, &value, prec)?
            } else {
                value
            };
            cdf_finish(OP, &value, prec)
        };
        body().map_err(|e| e.with_op(OP))
    }
}

impl Ball {
    /// Weibull CDF `1 - e^(-(x / lambda)^k)` (shape `k`, scale `lambda`)
    /// over the `x`, `k` and `lambda` balls, by `-expm1(-(x / lambda)^k)`.
    /// Support `x >= 0`, `0` below it.
    ///
    /// # Errors
    /// As [`Ball::normal_cdf`], with `k`/`lambda` the positive parameters.
    pub fn weibull_cdf(
        &self,
        k: &Ball,
        lambda: &Ball,
        prec: Precision,
        policy: &DomainPolicy,
    ) -> BoundResult<Ball> {
        const OP: &str = "Ball::weibull_cdf";
        let body = || -> BoundResult<Ball> {
            check_prec(OP, prec)?;
            let (Some(k), Some(lambda)) = (
                require_pos(OP, k, prec, policy)?,
                require_pos(OP, lambda, prec, policy)?,
            ) else {
                return unit_ball(OP, prec);
            };
            let (lo, hi) = endpoint_signs(self, 0);
            if hi == Ordering::Less {
                return exact_ball(0, prec);
            }
            let Some(x) = clip_ball(OP, self, Some(&num(0)), None, prec)? else {
                return exact_ball(0, prec);
            };
            let t = clone_ball(&x, prec)?
                .div(&lambda, prec)?
                .pow(&k, prec, &clip())?;
            let value = t.negated().expm1(prec)?.negated();
            let value = if lo == Ordering::Less {
                hull_zero(OP, &value, prec)?
            } else {
                value
            };
            cdf_finish(OP, &value, prec)
        };
        body().map_err(|e| e.with_op(OP))
    }

    /// Log-normal CDF `Phi((ln x - mu) / sigma)` over the `x`, `mu` and
    /// `sigma` balls. Support `x > 0`, `0` at and below it; an `x` ball
    /// straddling `0` encloses by `0` and the value at its upper endpoint
    /// (the CDF is increasing in `x`, `ln` singular at the edge).
    ///
    /// # Errors
    /// As [`Ball::normal_cdf`], with `sigma` the positive parameter.
    pub fn lognormal_cdf(
        &self,
        mu: &Ball,
        sigma: &Ball,
        prec: Precision,
        policy: &DomainPolicy,
    ) -> BoundResult<Ball> {
        const OP: &str = "Ball::lognormal_cdf";
        let body = || -> BoundResult<Ball> {
            check_prec(OP, prec)?;
            let Some(sigma) = require_pos(OP, sigma, prec, policy)? else {
                return unit_ball(OP, prec);
            };
            let (lo, hi) = endpoint_signs(self, 0);
            if hi != Ordering::Greater {
                return exact_ball(0, prec);
            }
            if lo != Ordering::Greater {
                let Some((_, x_hi)) = endpoints(OP, self, prec)? else {
                    return unit_ball(OP, prec);
                };
                let upper = point_ball(&x_hi, prec)?.lognormal_cdf(mu, &sigma, prec, policy)?;
                return cdf_finish(OP, &hull_zero(OP, &upper, prec)?, prec);
            }
            let z = ln_of(self, prec)?.sub(mu, prec)?.div(&sigma, prec)?;
            cdf_finish(OP, &phi_of_z(OP, &z, prec)?, prec)
        };
        body().map_err(|e| e.with_op(OP))
    }

    /// Cauchy CDF `1 / 2 + atan((x - x0) / gamma) / pi` over the `x`, `x0`
    /// and `gamma` balls. Support all reals.
    ///
    /// # Errors
    /// As [`Ball::normal_cdf`], with `gamma` the positive parameter.
    pub fn cauchy_cdf(
        &self,
        x0: &Ball,
        gamma: &Ball,
        prec: Precision,
        policy: &DomainPolicy,
    ) -> BoundResult<Ball> {
        const OP: &str = "Ball::cauchy_cdf";
        let body = || -> BoundResult<Ball> {
            check_prec(OP, prec)?;
            let Some(gamma) = require_pos(OP, gamma, prec, policy)? else {
                return unit_ball(OP, prec);
            };
            let z = clone_ball(self, prec)?.sub(x0, prec)?.div(&gamma, prec)?;
            let tail = z
                .atan(prec)?
                .div(&const_of(OP, &Constant::Pi, prec)?, prec)?;
            let half = exact_ball(1, prec)?.mul_2exp(-1, prec)?;
            cdf_finish(OP, &half.add(&tail, prec)?, prec)
        };
        body().map_err(|e| e.with_op(OP))
    }

    /// Laplace CDF over the `x`, `mu` and `b` balls: `e^((x - mu) / b) / 2`
    /// at and below `mu`, `1 - e^(-(x - mu) / b) / 2` at and above it; a
    /// standardized ball straddling `0` encloses by the hull of the two
    /// branch formulas. Support all reals.
    ///
    /// # Errors
    /// As [`Ball::normal_cdf`], with `b` the positive parameter.
    pub fn laplace_cdf(
        &self,
        mu: &Ball,
        b: &Ball,
        prec: Precision,
        policy: &DomainPolicy,
    ) -> BoundResult<Ball> {
        const OP: &str = "Ball::laplace_cdf";
        let body = || -> BoundResult<Ball> {
            check_prec(OP, prec)?;
            let Some(b) = require_pos(OP, b, prec, policy)? else {
                return unit_ball(OP, prec);
            };
            let d = clone_ball(self, prec)?.sub(mu, prec)?.div(&b, prec)?;
            let (lo, hi) = endpoint_signs(&d, 0);
            let lower = clone_ball(&d, prec)?.exp(prec)?.mul_2exp(-1, prec)?;
            if hi != Ordering::Greater {
                return cdf_finish(OP, &lower, prec);
            }
            let upper = exact_ball(1, prec)?.sub(
                &clone_ball(&d, prec)?
                    .negated()
                    .exp(prec)?
                    .mul_2exp(-1, prec)?,
                prec,
            )?;
            if lo != Ordering::Less {
                return cdf_finish(OP, &upper, prec);
            }
            cdf_finish(OP, &hull_balls(OP, &lower, &upper, prec)?, prec)
        };
        body().map_err(|e| e.with_op(OP))
    }

    /// Logistic CDF `1 / (1 + e^(-z))`, `z = (x - mu) / s`, over the `x`,
    /// `mu` and `s` balls, by the branch whose exponential argument is
    /// non-positive (the two forms are identical, so a straddling `z`
    /// encloses by their hull). Support all reals.
    ///
    /// # Errors
    /// As [`Ball::normal_cdf`], with `s` the positive parameter.
    pub fn logistic_cdf(
        &self,
        mu: &Ball,
        s: &Ball,
        prec: Precision,
        policy: &DomainPolicy,
    ) -> BoundResult<Ball> {
        const OP: &str = "Ball::logistic_cdf";
        let body = || -> BoundResult<Ball> {
            check_prec(OP, prec)?;
            let Some(s) = require_pos(OP, s, prec, policy)? else {
                return unit_ball(OP, prec);
            };
            let z = clone_ball(self, prec)?.sub(mu, prec)?.div(&s, prec)?;
            let (lo, hi) = endpoint_signs(&z, 0);
            let e = clone_ball(&z, prec)?.exp(prec)?;
            let lower = clone_ball(&e, prec)?.div(&exact_ball(1, prec)?.add(&e, prec)?, prec)?;
            if hi != Ordering::Greater {
                return cdf_finish(OP, &lower, prec);
            }
            let upper = exact_ball(1, prec)?.div(
                &exact_ball(1, prec)?.add(&clone_ball(&z, prec)?.negated().exp(prec)?, prec)?,
                prec,
            )?;
            if lo != Ordering::Less {
                return cdf_finish(OP, &upper, prec);
            }
            cdf_finish(OP, &hull_balls(OP, &lower, &upper, prec)?, prec)
        };
        body().map_err(|e| e.with_op(OP))
    }

    /// Pareto (type I) CDF `1 - (xm / x)^alpha` over the `x`, `xm` and
    /// `alpha` balls. Support `x >= xm`, `0` below it; an `x` ball possibly
    /// below `xm` encloses by the hull of `0` and the formula (an `x` ball
    /// reaching `0` is the unit hull, the formula singular there).
    ///
    /// # Errors
    /// As [`Ball::normal_cdf`], with `xm`/`alpha` the positive parameters.
    pub fn pareto_cdf(
        &self,
        xm: &Ball,
        alpha: &Ball,
        prec: Precision,
        policy: &DomainPolicy,
    ) -> BoundResult<Ball> {
        const OP: &str = "Ball::pareto_cdf";
        let body = || -> BoundResult<Ball> {
            check_prec(OP, prec)?;
            let (Some(xm), Some(alpha)) = (
                require_pos(OP, xm, prec, policy)?,
                require_pos(OP, alpha, prec, policy)?,
            ) else {
                return unit_ball(OP, prec);
            };
            if self.lt(&xm) == Tri::True {
                return exact_ball(0, prec);
            }
            if endpoint_signs(self, 0).0 != Ordering::Greater {
                return unit_ball(OP, prec);
            }
            let ratio = clone_ball(&xm, prec)?.div(self, prec)?;
            let value = exact_ball(1, prec)?.sub(&ratio.pow(&alpha, prec, &clip())?, prec)?;
            let value = if self.ge(&xm) != Tri::True {
                hull_zero(OP, &value, prec)?
            } else {
                value
            };
            cdf_finish(OP, &value, prec)
        };
        body().map_err(|e| e.with_op(OP))
    }

    /// Rayleigh CDF `1 - e^(-x^2 / (2 sigma^2))` over the `x` and `sigma`
    /// balls, by `-expm1(-x^2 / (2 sigma^2))`. Support `x >= 0`, `0` below
    /// it.
    ///
    /// # Errors
    /// As [`Ball::normal_cdf`], with `sigma` the positive parameter.
    pub fn rayleigh_cdf(
        &self,
        sigma: &Ball,
        prec: Precision,
        policy: &DomainPolicy,
    ) -> BoundResult<Ball> {
        const OP: &str = "Ball::rayleigh_cdf";
        let body = || -> BoundResult<Ball> {
            check_prec(OP, prec)?;
            let Some(sigma) = require_pos(OP, sigma, prec, policy)? else {
                return unit_ball(OP, prec);
            };
            let (lo, hi) = endpoint_signs(self, 0);
            if hi == Ordering::Less {
                return exact_ball(0, prec);
            }
            let Some(x) = clip_ball(OP, self, Some(&num(0)), None, prec)? else {
                return exact_ball(0, prec);
            };
            let quad = x.sqr(prec)?.div(&sigma.sqr(prec)?, prec)?;
            let value = half_of(&quad, prec)?.negated().expm1(prec)?.negated();
            let value = if lo == Ordering::Less {
                hull_zero(OP, &value, prec)?
            } else {
                value
            };
            cdf_finish(OP, &value, prec)
        };
        body().map_err(|e| e.with_op(OP))
    }
}

impl Ball {
    /// Poisson CDF `P(X <= k) = Q(k + 1, lambda)` at the exact count `k`
    /// over the `lambda` ball, on the regularized incomplete gamma
    /// substrate (`lambda = 0` is the degenerate mass at `0`, CDF exactly
    /// `1`).
    ///
    /// # Errors
    /// `InvalidArgument` for a bad `prec` (checked first); `Domain` when the
    /// `lambda` ball misses `[0, inf)` (both policies) or straddles `0`
    /// under `Strict` (under `Clip` it is clipped to `[0, inf)`);
    /// `Resource` at the ceiling.
    pub fn poisson_cdf(
        k: u64,
        lambda: &Ball,
        prec: Precision,
        policy: &DomainPolicy,
    ) -> BoundResult<Ball> {
        const OP: &str = "Ball::poisson_cdf";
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
            let a = count_ball(
                OP,
                u128::from(k)
                    .checked_add(1)
                    .ok_or_else(|| resource(OP, "count overflow"))?,
                prec,
            )?;
            reg_gamma_ball(OP, true, &a, &lambda, prec)
        };
        body().map_err(|e| e.with_op(OP))
    }

    /// Binomial CDF `P(X <= k) = I_{1 - prob}(n - k, k + 1)` at the exact
    /// counts `k`, `n` over the `prob` ball, on the incomplete beta
    /// substrate. `k >= n` is exactly `1` (parameter validation first).
    ///
    /// # Errors
    /// `InvalidArgument` for a bad `prec` (checked first); `Domain` when the
    /// `prob` ball misses `[0, 1]` (both policies) or straddles an end under
    /// `Strict` (under `Clip` it is clipped to `[0, 1]`); `Resource` at the
    /// ceiling.
    pub fn binomial_cdf(
        k: u64,
        n: u64,
        prob: &Ball,
        prec: Precision,
        policy: &DomainPolicy,
    ) -> BoundResult<Ball> {
        const OP: &str = "Ball::binomial_cdf";
        let body = || -> BoundResult<Ball> {
            check_prec(OP, prec)?;
            let prob = require_prob(OP, prob, prec, policy)?;
            if k >= n {
                return exact_ball(1, prec);
            }
            let a = count_ball(
                OP,
                u128::from(
                    n.checked_sub(k)
                        .ok_or_else(|| resource(OP, "count overflow"))?,
                ),
                prec,
            )?;
            let b = count_ball(
                OP,
                u128::from(k)
                    .checked_add(1)
                    .ok_or_else(|| resource(OP, "count overflow"))?,
                prec,
            )?;
            let x = exact_ball(1, prec)?.sub(&prob, prec)?;
            betainc_ball(OP, &a, &b, &x, prec)
        };
        body().map_err(|e| e.with_op(OP))
    }

    /// Geometric CDF `P(X <= k) = 1 - (1 - prob)^(k + 1)` (failures before
    /// the first success) at the exact count `k` over the `prob` ball.
    /// Arithmetic only: answers at every valid `prec`, degenerate ends
    /// included (`prob = 0` is `0`, `prob = 1` is `1`). At `k = u64::MAX`
    /// the exponent itself overflows the count type and a non-degenerate
    /// `prob` ball is the unit hull.
    ///
    /// # Errors
    /// `InvalidArgument` for a bad `prec` (checked first); `Domain` when the
    /// `prob` ball misses `[0, 1]` (both policies) or straddles an end under
    /// `Strict` (under `Clip` it is clipped to `[0, 1]`).
    pub fn geometric_cdf(
        k: u64,
        prob: &Ball,
        prec: Precision,
        policy: &DomainPolicy,
    ) -> BoundResult<Ball> {
        const OP: &str = "Ball::geometric_cdf";
        let body = || -> BoundResult<Ball> {
            check_prec(OP, prec)?;
            let prob = require_prob(OP, prob, prec, policy)?;
            if exact_point(&prob, 0) {
                return exact_ball(0, prec);
            }
            if exact_point(&prob, 1) {
                return exact_ball(1, prec);
            }
            let Some(exp) = k.checked_add(1) else {
                return unit_ball(OP, prec);
            };
            let one_minus = exact_ball(1, prec)?.sub(&prob, prec)?;
            let value = exact_ball(1, prec)?.sub(&one_minus.powi(exp, prec)?, prec)?;
            cdf_finish(OP, &value, prec)
        };
        body().map_err(|e| e.with_op(OP))
    }

    /// Negative-binomial CDF `P(X <= k) = I_prob(r, k + 1)` (failures before
    /// the `r`-th success, `r > 0` real) at the exact count `k` over the
    /// `r` and `prob` balls, on the incomplete beta substrate. Degenerate
    /// `prob` ends are exact (`prob = 0` is `0`, `prob = 1` is `1`); an `r`
    /// ball reaching `0` under `Clip` is the unit hull.
    ///
    /// # Errors
    /// `InvalidArgument` for a bad `prec` (checked first); `Domain` when the
    /// `r` ball misses `(0, inf)` or the `prob` ball misses `[0, 1]` (both
    /// policies), or either straddles its boundary under `Strict`;
    /// `Resource` at the ceiling.
    pub fn negative_binomial_cdf(
        k: u64,
        r: &Ball,
        prob: &Ball,
        prec: Precision,
        policy: &DomainPolicy,
    ) -> BoundResult<Ball> {
        const OP: &str = "Ball::negative_binomial_cdf";
        let body = || -> BoundResult<Ball> {
            check_prec(OP, prec)?;
            let r = require_pos(OP, r, prec, policy)?;
            let prob = require_prob(OP, prob, prec, policy)?;
            if exact_point(&prob, 0) {
                return exact_ball(0, prec);
            }
            if exact_point(&prob, 1) {
                return exact_ball(1, prec);
            }
            let Some(r) = r else {
                return unit_ball(OP, prec);
            };
            let b = count_ball(
                OP,
                u128::from(k)
                    .checked_add(1)
                    .ok_or_else(|| resource(OP, "count overflow"))?,
                prec,
            )?;
            betainc_ball(OP, &r, &b, &prob, prec)
        };
        body().map_err(|e| e.with_op(OP))
    }

    /// Hypergeometric CDF `P(X <= k)` (successes in `draws` draws without
    /// replacement from a `population` holding `successes` success items) at
    /// the exact counts, by the mass recurrence
    /// `P(i + 1) / P(i) = (successes - i)(draws - i) / ((i + 1)(failures -
    /// draws + i + 1))` summed from the support bottom, the first mass by
    /// [`Ball::hypergeometric_pmf`]. Every input is an exact count, so there
    /// is no domain to clip and no `DomainPolicy`: invalid counts are
    /// `Domain`, a `k` below the support is exactly `0`, a `k` at or above
    /// the support top is exactly `1`. The term count is capped at
    /// `64 * prec + 65536` (the hypergeom series-cap form); past it the
    /// answer is a stated `Resource` refusal, never a partial sum.
    ///
    /// # Errors
    /// `InvalidArgument` for a bad `prec` (checked first); `Domain` when
    /// `successes > population` or `draws > population`; `Resource` at the
    /// ceiling or past the term cap.
    pub fn hypergeometric_cdf(
        k: u64,
        draws: u64,
        successes: u64,
        population: u64,
        prec: Precision,
    ) -> BoundResult<Ball> {
        const OP: &str = "Ball::hypergeometric_cdf";
        let body = || -> BoundResult<Ball> {
            check_prec(OP, prec)?;
            if successes > population || draws > population {
                return Err(domain(OP, "successes or draws above population"));
            }
            let failures = population
                .checked_sub(successes)
                .ok_or_else(|| resource(OP, "count overflow"))?;
            let below = k.checked_add(failures).is_some_and(|s| s < draws);
            let hi = draws.min(successes);
            if below {
                return exact_ball(0, prec);
            }
            if k >= hi {
                return exact_ball(1, prec);
            }
            let lo = if draws >= failures {
                draws
                    .checked_sub(failures)
                    .ok_or_else(|| resource(OP, "count overflow"))?
            } else {
                0
            };
            let terms = k
                .checked_sub(lo)
                .and_then(|v| v.checked_add(1))
                .ok_or_else(|| resource(OP, "count overflow"))?;
            let cap = prec
                .checked_mul(64)
                .and_then(|v| v.checked_add(65536))
                .ok_or_else(|| resource(OP, "term cap"))?;
            let cap = u64::try_from(cap).map_err(|_| resource(OP, "term cap"))?;
            if terms > cap {
                return Err(resource(OP, "hypergeometric CDF term cap"));
            }
            let mut term = Ball::hypergeometric_pmf(lo, draws, successes, population, prec)?;
            let mut sum = clone_ball(&term, prec)?;
            let mut i = lo;
            while i < k {
                let overflow = || resource(OP, "count overflow");
                let num = u128::from(successes.checked_sub(i).ok_or_else(overflow)?)
                    .checked_mul(u128::from(draws.checked_sub(i).ok_or_else(overflow)?))
                    .ok_or_else(overflow)?;
                let den_tail = u128::from(failures)
                    .checked_add(u128::from(i))
                    .and_then(|v| v.checked_add(1))
                    .and_then(|v| v.checked_sub(u128::from(draws)))
                    .ok_or_else(overflow)?;
                let den = u128::from(i.checked_add(1).ok_or_else(overflow)?)
                    .checked_mul(den_tail)
                    .ok_or_else(overflow)?;
                term = term
                    .mul_exact(&ExactNum::from(num), prec)?
                    .div(&count_ball(OP, den, prec)?, prec)?;
                sum = sum.add(&term, prec)?;
                i = i
                    .checked_add(1)
                    .ok_or_else(|| resource(OP, "count overflow"))?;
            }
            cdf_finish(OP, &sum, prec)
        };
        body().map_err(|e| e.with_op(OP))
    }
}

/// The `q` ball of a quantile kernel, validated as a probability parameter
/// (parameter validation of the distribution parameters themselves comes
/// first, at the call site, mirroring the exact side): `Domain` under both
/// policies when it misses `[0, 1]`, `Domain` under `Strict` and the clipped
/// ball under `Clip` when it straddles an end.
fn require_q(
    op: &'static str,
    q: &Ball,
    prec: Precision,
    policy: &DomainPolicy,
) -> BoundResult<Ball> {
    require_prob(op, q, prec, policy)
}

/// Whether the clipped `q` ball reaches the end `c` (`0` or `1`): its upper
/// endpoint is `1`, or its lower endpoint is `0`. The exact point cases are
/// answered before this is asked, so reaching an end here means the image
/// includes values arbitrarily close to the support bound.
fn q_reaches(q: &Ball, c: i64) -> bool {
    let (lo, hi) = endpoint_signs(q, c);
    if c == 0 {
        lo == Ordering::Equal
    } else {
        hi == Ordering::Equal
    }
}

/// `-ln(1 - q)` composed at `prec` (the caller checked `q` clear of `1`, so
/// `-q` is clear of the `log1p` singularity at `-1`; `q` reaching `0` is
/// regular and gives a ball containing `0`).
fn neg_log1m_q(q: &Ball, prec: Precision) -> BoundResult<Ball> {
    Ok(clone_ball(q, prec)?
        .negated()
        .log1p(prec, &clip())?
        .negated())
}

/// `1 - x` at `prec`.
fn one_minus(x: &Ball, prec: Precision) -> BoundResult<Ball> {
    exact_ball(1, prec)?.sub(x, prec)
}

/// The exact half ball.
fn half_ball(prec: Precision) -> BoundResult<Ball> {
    exact_ball(1, prec)?.mul_2exp(-1, prec)
}

/// The midpoint of the clipped `q` ball as a seed probability, kept inside
/// `(0, 1)`: the endpoint mean, or `1 / 2` when that mean is an end (a `q`
/// ball reaching only one end still seeds from its interior mean).
fn q_seed(op: &'static str, q: &Ball, prec: Precision) -> BoundResult<ExactNum> {
    let half = num(1).ldexp_w(-1, 64, MID_RM);
    match endpoints(op, q, prec)? {
        Some((lo, hi)) => {
            let mean = lo.add_full_prec(&hi).ldexp_w(-1, prec, MID_RM);
            if cmp(&mean, &num(0)) == Some(Ordering::Greater)
                && cmp(&mean, &num(1)) == Some(Ordering::Less)
            {
                Ok(mean)
            } else {
                Ok(half)
            }
        }
        None => Ok(half),
    }
}

/// A finite seed value, or the fallback when the num kernel answered a
/// non-finite value at the seed point (the seed is never trusted; it only
/// starts the certified bracket, so any finite start is sound).
fn finite_seed(v: ExactNum, fallback: i64) -> ExactNum {
    if v.is_nan() || v.is_inf() {
        num(fallback)
    } else {
        v
    }
}

/// The CDF enclosure at a point, as outward endpoints; an unbounded CDF ball
/// (which the slice (b) finishes never produce) reads as the unit interval.
fn cdf_endpoints(
    op: &'static str,
    cdf: &Ball,
    prec: Precision,
) -> BoundResult<(ExactNum, ExactNum)> {
    match endpoints(op, cdf, prec)? {
        Some(pair) => Ok(pair),
        None => Ok((num(0), num(1))),
    }
}

/// The precision at which bracket CDF decisions are evaluated: `prec + 64`
/// where the CDF kernels' own `+64` guard still fits under the ceiling, so
/// the undecidable bracket width stays far inside the `prec` scale even
/// where the CDF enclosure radius is a square root of the working radius
/// (student-t at the median); plain `prec` near the ceiling.
fn decision_prec(prec: Precision) -> Precision {
    match prec.checked_add(64) {
        Some(dp) if dp.checked_add(64).is_some_and(|wp| wp <= MAX_PRECISION) => dp,
        _ => prec,
    }
}

/// The inverse-special quantile enclosure by a CDF-certified bracket. The
/// bracket `[l, h]` is certified when the ball CDF at `h` (over the whole
/// parameter balls) has lower endpoint at least `q_hi` -- every parameter
/// value then has `CDF(h) >= q` for every `q` in the ball, so every quantile
/// is at most `h` -- and the ball CDF at `l` has upper endpoint below `q_lo`
/// -- every quantile is above `l`. A support bound certifies its side
/// outright. The seed (a num quantile value at the midpoints) only starts
/// the bracket: expansion by doubling certifies the ends, then bisection
/// narrows the bracket (dyadic candidates, midpoint first, since a candidate
/// whose CDF enclosure straddles the `q` ball decides nothing) until its
/// width is at the `prec` scale or no candidate decision is possible, in
/// which case the current certified bracket is the answer. The radius is
/// therefore honest by construction and no tightness factor is claimed.
/// Expansion past the representable range is the all-reals ball.
fn bracket_quantile<F>(
    op: &'static str,
    q: &Ball,
    seed: &ExactNum,
    lo_bound: Option<&ExactNum>,
    hi_bound: Option<&ExactNum>,
    prec: Precision,
    cdf: F,
) -> BoundResult<Ball>
where
    F: Fn(&ExactNum) -> BoundResult<Ball>,
{
    let decision_prec = decision_prec(prec);
    let Some((q_lo, q_hi)) = endpoints(op, q, prec)? else {
        return Ball::all_reals(prec);
    };
    let seed = match (lo_bound, hi_bound) {
        (Some(b), _) if cmp(seed, b) == Some(Ordering::Less) => num_value(b),
        (_, Some(b)) if cmp(seed, b) == Some(Ordering::Greater) => num_value(b),
        _ => num_value(seed),
    };
    let abs_seed = if seed.is_negative() && !seed.is_zero() {
        num(0).sub_full_prec(&seed)
    } else {
        num_value(&seed)
    };
    let initial_step = if cmp(&abs_seed, &num(1)) == Some(Ordering::Less) {
        num(1)
    } else {
        abs_seed.ldexp_w(-1, prec, MID_RM)
    };
    let mut step = num_value(&initial_step);
    let clamp_lo = |v: ExactNum| match lo_bound {
        Some(b) if cmp(&v, b) == Some(Ordering::Less) => num_value(b),
        _ => v,
    };
    let clamp_hi = |v: ExactNum| match hi_bound {
        Some(b) if cmp(&v, b) == Some(Ordering::Greater) => num_value(b),
        _ => v,
    };
    let at_bound = |v: &ExactNum, bound: Option<&ExactNum>| match bound {
        Some(b) => cmp(v, b) == Some(Ordering::Equal),
        None => false,
    };
    let mut l = clamp_lo(seed.sub_full_prec(&step));
    let mut h = clamp_hi(seed.add_full_prec(&step));
    // Certify the upper end by doubling the step.
    let mut expansions = 0usize;
    loop {
        if at_bound(&h, hi_bound) {
            break;
        }
        let (cdf_lo, _) = cdf_endpoints(op, &cdf(&h)?, decision_prec)?;
        if cmp(&cdf_lo, &q_hi) != Some(Ordering::Less) {
            break;
        }
        expansions = expansions
            .checked_add(1)
            .ok_or_else(|| resource(op, "bracket"))?;
        if expansions > 4096 || h.is_inf() || step.is_inf() {
            return Ball::all_reals(prec);
        }
        step = step.ldexp_w(1, prec, MID_RM);
        h = clamp_hi(seed.add_full_prec(&step));
    }
    // Certify the lower end by doubling the step.
    let mut step = num_value(&initial_step);
    let mut expansions = 0usize;
    loop {
        if at_bound(&l, lo_bound) {
            break;
        }
        let (_, cdf_hi) = cdf_endpoints(op, &cdf(&l)?, decision_prec)?;
        if cmp(&cdf_hi, &q_lo) == Some(Ordering::Less) {
            break;
        }
        expansions = expansions
            .checked_add(1)
            .ok_or_else(|| resource(op, "bracket"))?;
        if expansions > 4096 || l.is_inf() || step.is_inf() {
            return Ball::all_reals(prec);
        }
        step = step.ldexp_w(1, prec, MID_RM);
        l = clamp_lo(seed.sub_full_prec(&step));
    }
    // Bisect to the prec scale or an undecidable midpoint.
    let prec_i64 = i64::try_from(prec).map_err(|_| resource(op, "prec"))?;
    let cap = prec
        .checked_add(256)
        .ok_or_else(|| resource(op, "bracket"))?;
    let mut iterations = 0usize;
    loop {
        iterations = iterations
            .checked_add(1)
            .ok_or_else(|| resource(op, "bracket"))?;
        if iterations > cap {
            break;
        }
        let width = h.sub_full_prec(&l);
        if width.is_zero() {
            break;
        }
        let scale_exp = match (l.exponent(), h.exponent()) {
            (Some(a), Some(b)) => a.max(b),
            (Some(a), None) => a,
            (None, Some(b)) => b,
            (None, None) => break,
        };
        if let Some(width_exp) = width.exponent() {
            // Width at the prec - 24 relative scale: far inside the gold
            // radius sanity (2^-90 relative at prec 128), without paying
            // for bracket bits the enclosure radius does not need.
            let target = scale_exp
                .checked_sub(prec_i64)
                .and_then(|v| v.checked_add(24));
            if target.is_some_and(|t| width_exp <= t) {
                break;
            }
        }
        // Dyadic candidates, midpoint first: a candidate whose CDF
        // enclosure straddles the q ball decides nothing (the seed itself
        // is such a point, accurate far past prec), so the quarter and
        // eighth points are tried before giving up; each decidable
        // candidate narrows the certified bracket, and no decidable
        // candidate means the bracket is at the undecidable width.
        let mut progressed = false;
        for (num_frac, den_shift) in [
            (1i64, -1i64),
            (1, -2),
            (3, -2),
            (1, -3),
            (3, -3),
            (5, -3),
            (7, -3),
        ] {
            let offset = num_value(&width)
                .mul_w(&num(num_frac), prec, MID_RM)
                .ldexp_w(den_shift, prec, MID_RM);
            let cand = l.add_full_prec(&offset);
            if cmp(&cand, &l) != Some(Ordering::Greater) || cmp(&cand, &h) != Some(Ordering::Less) {
                continue;
            }
            let (cdf_lo, cdf_hi) = cdf_endpoints(op, &cdf(&cand)?, decision_prec)?;
            if cmp(&cdf_lo, &q_hi) != Some(Ordering::Less) {
                h = cand;
                progressed = true;
                break;
            } else if cmp(&cdf_hi, &q_lo) == Some(Ordering::Less) {
                l = cand;
                progressed = true;
                break;
            }
        }
        if !progressed {
            break;
        }
    }
    interval_ball(op, &l, &h, prec)
}

/// The discrete quantile enclosure as the exact `k` range `[k_lo, k_hi]`
/// certified against the ball CDF enclosures: `k_hi` is the smallest count
/// whose CDF enclosure lower endpoint reaches `q_hi` (every quantile is at
/// most `k_hi`), or the support top where the support is bounded; `k_lo` is
/// the smallest count whose CDF enclosure upper endpoint reaches `q_lo`
/// (every smaller count has `CDF(k) < q` for every parameter and `q` value,
/// so every quantile is at least `k_lo`), or the support bottom when `q`
/// reaches `0`. The caller answered the exact `q` ends, the degenerate
/// masses and the unbounded cases; a search that cannot certify an upper
/// count inside the count type is the all-reals ball.
fn discrete_quantile_range<F>(
    op: &'static str,
    q: &Ball,
    support_lo: u64,
    support_hi: Option<u64>,
    prec: Precision,
    cdf: F,
) -> BoundResult<Ball>
where
    F: Fn(u64) -> BoundResult<Ball>,
{
    let Some((q_lo, q_hi)) = endpoints(op, q, prec)? else {
        return Ball::all_reals(prec);
    };
    let reaches_hi = |k: u64| -> BoundResult<bool> {
        let (cdf_lo, _) = cdf_endpoints(op, &cdf(k)?, prec)?;
        Ok(cmp(&cdf_lo, &q_hi) != Some(Ordering::Less))
    };
    let reaches_lo = |k: u64| -> BoundResult<bool> {
        let (_, cdf_hi) = cdf_endpoints(op, &cdf(k)?, prec)?;
        Ok(cmp(&cdf_hi, &q_lo) != Some(Ordering::Less))
    };
    // The upper count: bisection inside a bounded support, doubling
    // expansion then bisection on an unbounded one.
    let k_hi = match support_hi {
        Some(top) => {
            if !reaches_hi(top)? {
                top
            } else {
                let (mut lo, mut hi) = (support_lo, top);
                while lo < hi {
                    let mid = lo.midpoint(hi);
                    if reaches_hi(mid)? {
                        hi = mid;
                    } else {
                        lo = mid.checked_add(1).ok_or_else(|| resource(op, "count"))?;
                    }
                }
                lo
            }
        }
        None => {
            if reaches_hi(support_lo)? {
                support_lo
            } else {
                let mut below = support_lo;
                let mut step = 1u64;
                let mut expansions = 0usize;
                let top = loop {
                    expansions = expansions
                        .checked_add(1)
                        .ok_or_else(|| resource(op, "search"))?;
                    if expansions > 128 {
                        return Ball::all_reals(prec);
                    }
                    let Some(k) = below.checked_add(step) else {
                        return Ball::all_reals(prec);
                    };
                    if reaches_hi(k)? {
                        break k;
                    }
                    below = k;
                    let Some(next) = step.checked_mul(2) else {
                        return Ball::all_reals(prec);
                    };
                    step = next;
                };
                let (mut lo, mut hi) = (
                    below.checked_add(1).ok_or_else(|| resource(op, "count"))?,
                    top,
                );
                while lo < hi {
                    let mid = lo.midpoint(hi);
                    if reaches_hi(mid)? {
                        hi = mid;
                    } else {
                        lo = mid.checked_add(1).ok_or_else(|| resource(op, "count"))?;
                    }
                }
                lo
            }
        }
    };
    // The lower count: the support bottom when q reaches 0, else bisection
    // in [support_lo, k_hi] (the upper count reaches q_lo on its CDF upper
    // endpoint whenever it was certified, and a bounded support top has
    // CDF exactly 1).
    let k_lo = if cmp(&q_lo, &num(0)) == Some(Ordering::Equal) || reaches_lo(support_lo)? {
        support_lo
    } else {
        let (mut lo, mut hi) = (
            support_lo
                .checked_add(1)
                .ok_or_else(|| resource(op, "count"))?,
            k_hi,
        );
        while lo < hi {
            let mid = lo.midpoint(hi);
            if reaches_lo(mid)? {
                hi = mid;
            } else {
                lo = mid.checked_add(1).ok_or_else(|| resource(op, "count"))?;
            }
        }
        lo
    };
    interval_ball(
        op,
        &ExactNum::from(u128::from(k_lo)),
        &ExactNum::from(u128::from(k_hi)),
        prec,
    )
}

impl Ball {
    /// Exponential quantile `-ln(1 - q) / lambda` (rate `lambda`) over the
    /// `q` and `lambda` balls, by `-log1p(-q) / lambda`. `q = 0` is exactly
    /// `0`; a `q` ball reaching `1` is the all-reals ball (the image is
    /// unbounded above).
    ///
    /// # Errors
    /// `InvalidArgument` for a bad `prec` (checked first); `Domain` when a
    /// parameter ball misses its valid set (both policies) or straddles its
    /// boundary under `Strict` (parameters validated before `q`, as on the
    /// exact side); under `Clip` a `lambda` ball reaching `0` is the
    /// all-reals ball after the exact `q = 0` answer, and a `q` straddle is
    /// clipped to `[0, 1]`; `Resource` at the ceiling (`prec + 64 >
    /// MAX_PRECISION`), after the exact and unbounded answers.
    pub fn exponential_quantile(
        &self,
        lambda: &Ball,
        prec: Precision,
        policy: &DomainPolicy,
    ) -> BoundResult<Ball> {
        const OP: &str = "Ball::exponential_quantile";
        let body = || -> BoundResult<Ball> {
            check_prec(OP, prec)?;
            let lambda = require_pos(OP, lambda, prec, policy)?;
            let q = require_q(OP, self, prec, policy)?;
            if exact_point(&q, 0) {
                return exact_ball(0, prec);
            }
            let Some(lambda) = lambda else {
                return Ball::all_reals(prec);
            };
            if q_reaches(&q, 1) {
                return Ball::all_reals(prec);
            }
            let value = neg_log1m_q(&q, prec)?.div(&lambda, prec)?;
            clip_nonneg(OP, &value, prec)
        };
        body().map_err(|e| e.with_op(OP))
    }

    /// Uniform quantile `a + q (b - a)` on `[a, b]` over the `q`, `a` and
    /// `b` balls. Arithmetic only: answers at every valid `prec`. `q = 0`
    /// is the `a` ball, `q = 1` the `b` ball.
    ///
    /// # Errors
    /// `InvalidArgument` for a bad `prec` (checked first); `Domain` when no
    /// pair `a < b` exists in the endpoint balls (both policies), some pair
    /// has `a >= b` under `Strict`, or the `q` ball misses `[0, 1]` (both
    /// policies) or straddles an end under `Strict`; under `Clip` a width
    /// that can reach `0` encloses by the endpoint hull `[a_lo, b_hi]`
    /// (the quantile of every valid pair lies in it) and a `q` straddle is
    /// clipped to `[0, 1]`.
    pub fn uniform_quantile(
        &self,
        a: &Ball,
        b: &Ball,
        prec: Precision,
        policy: &DomainPolicy,
    ) -> BoundResult<Ball> {
        const OP: &str = "Ball::uniform_quantile";
        let body = || -> BoundResult<Ball> {
            check_prec(OP, prec)?;
            if a.ge(b) == Tri::True {
                return Err(domain(OP, "no pair a < b in the endpoint balls"));
            }
            let q = require_q(OP, self, prec, policy)?;
            if exact_point(&q, 0) {
                if a.lt(b) != Tri::True && is_strict(policy) {
                    return Err(domain(OP, "an endpoint pair has a >= b under Strict"));
                }
                return clone_ball(a, prec);
            }
            if exact_point(&q, 1) {
                if a.lt(b) != Tri::True && is_strict(policy) {
                    return Err(domain(OP, "an endpoint pair has a >= b under Strict"));
                }
                return clone_ball(b, prec);
            }
            if a.lt(b) != Tri::True {
                if is_strict(policy) {
                    return Err(domain(OP, "an endpoint pair has a >= b under Strict"));
                }
                return match (endpoints(OP, a, prec)?, endpoints(OP, b, prec)?) {
                    (Some((a_lo, _)), Some((_, b_hi))) => interval_ball(OP, &a_lo, &b_hi, prec),
                    _ => Ball::all_reals(prec),
                };
            }
            let width = clone_ball(b, prec)?.sub(a, prec)?;
            let value = clone_ball(a, prec)?.add(&q.mul(&width, prec)?, prec)?;
            match (endpoints(OP, a, prec)?, endpoints(OP, b, prec)?) {
                (Some((a_lo, _)), Some((_, b_hi))) => {
                    match clip_ball(OP, &value, Some(&a_lo), Some(&b_hi), prec)? {
                        Some(v) => Ok(v),
                        None => Ok(value),
                    }
                }
                _ => Ok(value),
            }
        };
        body().map_err(|e| e.with_op(OP))
    }

    /// Weibull quantile `lambda (-ln(1 - q))^(1 / k)` (shape `k`, scale
    /// `lambda`) over the `q`, `k` and `lambda` balls. `q = 0` is exactly
    /// `0`; a `q` ball reaching `1` is the all-reals ball.
    ///
    /// # Errors
    /// As [`Ball::exponential_quantile`], with `k`/`lambda` the positive
    /// parameters.
    pub fn weibull_quantile(
        &self,
        k: &Ball,
        lambda: &Ball,
        prec: Precision,
        policy: &DomainPolicy,
    ) -> BoundResult<Ball> {
        const OP: &str = "Ball::weibull_quantile";
        let body = || -> BoundResult<Ball> {
            check_prec(OP, prec)?;
            let k = require_pos(OP, k, prec, policy)?;
            let lambda = require_pos(OP, lambda, prec, policy)?;
            let q = require_q(OP, self, prec, policy)?;
            if exact_point(&q, 0) {
                return exact_ball(0, prec);
            }
            let (Some(k), Some(lambda)) = (k, lambda) else {
                return Ball::all_reals(prec);
            };
            if q_reaches(&q, 1) {
                return Ball::all_reals(prec);
            }
            let t = neg_log1m_q(&q, prec)?;
            let Some(t) = clip_ball(OP, &t, Some(&num(0)), None, prec)? else {
                return exact_ball(0, prec);
            };
            let inv_k = exact_ball(1, prec)?.div(&k, prec)?;
            let value = lambda.mul(&t.pow(&inv_k, prec, &clip())?, prec)?;
            clip_nonneg(OP, &value, prec)
        };
        body().map_err(|e| e.with_op(OP))
    }

    /// Rayleigh quantile `sigma sqrt(-2 ln(1 - q))` over the `q` and
    /// `sigma` balls. `q = 0` is exactly `0`; a `q` ball reaching `1` is
    /// the all-reals ball.
    ///
    /// # Errors
    /// As [`Ball::exponential_quantile`], with `sigma` the positive
    /// parameter.
    pub fn rayleigh_quantile(
        &self,
        sigma: &Ball,
        prec: Precision,
        policy: &DomainPolicy,
    ) -> BoundResult<Ball> {
        const OP: &str = "Ball::rayleigh_quantile";
        let body = || -> BoundResult<Ball> {
            check_prec(OP, prec)?;
            let sigma = require_pos(OP, sigma, prec, policy)?;
            let q = require_q(OP, self, prec, policy)?;
            if exact_point(&q, 0) {
                return exact_ball(0, prec);
            }
            let Some(sigma) = sigma else {
                return Ball::all_reals(prec);
            };
            if q_reaches(&q, 1) {
                return Ball::all_reals(prec);
            }
            let t = neg_log1m_q(&q, prec)?.mul_2exp(1, prec)?;
            let Some(t) = clip_ball(OP, &t, Some(&num(0)), None, prec)? else {
                return exact_ball(0, prec);
            };
            let value = sigma.mul(&t.sqrt(prec, &clip())?, prec)?;
            clip_nonneg(OP, &value, prec)
        };
        body().map_err(|e| e.with_op(OP))
    }

    /// Pareto (type I) quantile `xm (1 - q)^(-1 / alpha)` over the `q`,
    /// `xm` and `alpha` balls, by `xm exp(-ln(1 - q) / alpha)`. `q = 0` is
    /// the `xm` ball (clipped to `[0, xm_hi]` when the `xm` ball reaches
    /// `0` under `Clip`); a `q` ball reaching `1` is the all-reals ball.
    ///
    /// # Errors
    /// As [`Ball::exponential_quantile`], with `xm`/`alpha` the positive
    /// parameters.
    pub fn pareto_quantile(
        &self,
        xm: &Ball,
        alpha: &Ball,
        prec: Precision,
        policy: &DomainPolicy,
    ) -> BoundResult<Ball> {
        const OP: &str = "Ball::pareto_quantile";
        let body = || -> BoundResult<Ball> {
            check_prec(OP, prec)?;
            let xm_pos = require_pos(OP, xm, prec, policy)?;
            let alpha = require_pos(OP, alpha, prec, policy)?;
            let q = require_q(OP, self, prec, policy)?;
            if exact_point(&q, 0) {
                return match xm_pos {
                    Some(v) => Ok(v),
                    None => match clip_ball(OP, xm, Some(&num(0)), None, prec)? {
                        Some(v) => Ok(v),
                        None => Ball::all_reals(prec),
                    },
                };
            }
            let (Some(xm), Some(alpha)) = (xm_pos, alpha) else {
                return Ball::all_reals(prec);
            };
            if q_reaches(&q, 1) {
                return Ball::all_reals(prec);
            }
            let t = neg_log1m_q(&q, prec)?.div(&alpha, prec)?;
            let value = xm.mul(&t.exp(prec)?, prec)?;
            clip_nonneg(OP, &value, prec)
        };
        body().map_err(|e| e.with_op(OP))
    }

    /// Logistic quantile `mu + s ln(q / (1 - q))` over the `q`, `mu` and
    /// `s` balls, by `ln q - ln(1 - q)`. A `q` ball reaching either end is
    /// the all-reals ball (the image is unbounded on that side).
    ///
    /// # Errors
    /// As [`Ball::exponential_quantile`], with `s` the positive parameter.
    pub fn logistic_quantile(
        &self,
        mu: &Ball,
        s: &Ball,
        prec: Precision,
        policy: &DomainPolicy,
    ) -> BoundResult<Ball> {
        const OP: &str = "Ball::logistic_quantile";
        let body = || -> BoundResult<Ball> {
            check_prec(OP, prec)?;
            let s = require_pos(OP, s, prec, policy)?;
            let q = require_q(OP, self, prec, policy)?;
            let Some(s) = s else {
                return Ball::all_reals(prec);
            };
            if q_reaches(&q, 0) || q_reaches(&q, 1) {
                return Ball::all_reals(prec);
            }
            let logit = ln_of(&q, prec)?.sub(&ln_of(&one_minus(&q, prec)?, prec)?, prec)?;
            clone_ball(mu, prec)?.add(&s.mul(&logit, prec)?, prec)
        };
        body().map_err(|e| e.with_op(OP))
    }

    /// Laplace quantile `mu + b ln(2 q)` below the median and
    /// `mu - b ln(2 (1 - q))` at and above it, over the `q`, `mu` and `b`
    /// balls; a `q` ball straddling the median encloses by the hull of the
    /// two branch formulas over the clipped halves. A `q` ball reaching
    /// either end is the all-reals ball.
    ///
    /// # Errors
    /// As [`Ball::exponential_quantile`], with `b` the positive parameter.
    pub fn laplace_quantile(
        &self,
        mu: &Ball,
        b: &Ball,
        prec: Precision,
        policy: &DomainPolicy,
    ) -> BoundResult<Ball> {
        const OP: &str = "Ball::laplace_quantile";
        let body = || -> BoundResult<Ball> {
            check_prec(OP, prec)?;
            let b = require_pos(OP, b, prec, policy)?;
            let q = require_q(OP, self, prec, policy)?;
            let Some(b) = b else {
                return Ball::all_reals(prec);
            };
            if q_reaches(&q, 0) || q_reaches(&q, 1) {
                return Ball::all_reals(prec);
            }
            let half = num(1).ldexp_w(-1, 64, MID_RM);
            let (q_lo, q_hi) = match endpoints(OP, &q, prec)? {
                Some(pair) => pair,
                None => return Ball::all_reals(prec),
            };
            let lower = match clip_ball(OP, &q, None, Some(&half), prec)? {
                Some(ql) if cmp(&q_lo, &half) == Some(Ordering::Less) => {
                    let arg = ql.mul_2exp(1, prec)?;
                    let offset = clone_ball(&b, prec)?.mul(&ln_of(&arg, prec)?, prec)?;
                    Some(clone_ball(mu, prec)?.add(&offset, prec)?)
                }
                _ => None,
            };
            let upper = match clip_ball(OP, &q, Some(&half), None, prec)? {
                Some(qh) if cmp(&q_hi, &half) != Some(Ordering::Less) => {
                    let arg = one_minus(&qh, prec)?.mul_2exp(1, prec)?;
                    let offset = clone_ball(&b, prec)?.mul(&ln_of(&arg, prec)?, prec)?;
                    Some(clone_ball(mu, prec)?.sub(&offset, prec)?)
                }
                _ => None,
            };
            match (lower, upper) {
                (Some(l), Some(u)) => hull_balls(OP, &l, &u, prec),
                (Some(v), None) | (None, Some(v)) => Ok(v),
                (None, None) => Ball::all_reals(prec),
            }
        };
        body().map_err(|e| e.with_op(OP))
    }

    /// Cauchy quantile `x0 + gamma tan(pi (q - 1 / 2))` over the `q`, `x0`
    /// and `gamma` balls. A `q` ball reaching either end is the all-reals
    /// ball.
    ///
    /// # Errors
    /// As [`Ball::exponential_quantile`], with `gamma` the positive
    /// parameter.
    pub fn cauchy_quantile(
        &self,
        x0: &Ball,
        gamma: &Ball,
        prec: Precision,
        policy: &DomainPolicy,
    ) -> BoundResult<Ball> {
        const OP: &str = "Ball::cauchy_quantile";
        let body = || -> BoundResult<Ball> {
            check_prec(OP, prec)?;
            let gamma = require_pos(OP, gamma, prec, policy)?;
            let q = require_q(OP, self, prec, policy)?;
            let Some(gamma) = gamma else {
                return Ball::all_reals(prec);
            };
            if q_reaches(&q, 0) || q_reaches(&q, 1) {
                return Ball::all_reals(prec);
            }
            let shifted = clone_ball(&q, prec)?.sub(&half_ball(prec)?, prec)?;
            let arg = const_of(OP, &Constant::Pi, prec)?.mul(&shifted, prec)?;
            let value = gamma.mul(&arg.tan(prec, &clip())?, prec)?;
            clone_ball(x0, prec)?.add(&value, prec)
        };
        body().map_err(|e| e.with_op(OP))
    }
}

impl Ball {
    /// Normal quantile `mu + sigma Phi^-1(q)` over the `q`, `mu` and
    /// `sigma` balls, by a bracket certified against [`Ball::normal_cdf`]
    /// enclosures (the num `normal_quantile` value at the midpoints only
    /// seeds the bracket). A `q` ball reaching either end is the all-reals
    /// ball.
    ///
    /// # Errors
    /// As [`Ball::exponential_quantile`], with `sigma` the positive
    /// parameter; an unbounded parameter ball is the all-reals ball.
    pub fn normal_quantile(
        &self,
        mu: &Ball,
        sigma: &Ball,
        prec: Precision,
        policy: &DomainPolicy,
    ) -> BoundResult<Ball> {
        const OP: &str = "Ball::normal_quantile";
        let body = || -> BoundResult<Ball> {
            check_prec(OP, prec)?;
            let sigma = require_pos(OP, sigma, prec, policy)?;
            let q = require_q(OP, self, prec, policy)?;
            let Some(sigma) = sigma else {
                return Ball::all_reals(prec);
            };
            if q_reaches(&q, 0) || q_reaches(&q, 1) {
                return Ball::all_reals(prec);
            }
            if endpoints(OP, mu, prec)?.is_none() || endpoints(OP, &sigma, prec)?.is_none() {
                return Ball::all_reals(prec);
            }
            let wp = working_prec(OP, prec)?;
            let mut cc = consts(OP)?;
            let seed = finite_seed(
                q_seed(OP, &q, prec)?.normal_quantile(mu.mid(), sigma.mid(), wp, MID_RM, &mut cc),
                0,
            );
            bracket_quantile(OP, &q, &seed, None, None, prec, |x| {
                point_ball(x, decision_prec(prec))?.normal_cdf(
                    mu,
                    &sigma,
                    decision_prec(prec),
                    &clip(),
                )
            })
        };
        body().map_err(|e| e.with_op(OP))
    }

    /// Log-normal quantile `exp(mu + sigma Phi^-1(q))` over the `q`, `mu`
    /// and `sigma` balls, by a bracket certified against
    /// [`Ball::lognormal_cdf`] enclosures. `q = 0` is exactly `0`; a `q`
    /// ball reaching `1` is the all-reals ball.
    ///
    /// # Errors
    /// As [`Ball::normal_quantile`].
    pub fn lognormal_quantile(
        &self,
        mu: &Ball,
        sigma: &Ball,
        prec: Precision,
        policy: &DomainPolicy,
    ) -> BoundResult<Ball> {
        const OP: &str = "Ball::lognormal_quantile";
        let body = || -> BoundResult<Ball> {
            check_prec(OP, prec)?;
            let sigma = require_pos(OP, sigma, prec, policy)?;
            let q = require_q(OP, self, prec, policy)?;
            if exact_point(&q, 0) {
                return exact_ball(0, prec);
            }
            let Some(sigma) = sigma else {
                return Ball::all_reals(prec);
            };
            if q_reaches(&q, 1) {
                return Ball::all_reals(prec);
            }
            if endpoints(OP, mu, prec)?.is_none() || endpoints(OP, &sigma, prec)?.is_none() {
                return Ball::all_reals(prec);
            }
            let wp = working_prec(OP, prec)?;
            let mut cc = consts(OP)?;
            let seed = finite_seed(
                q_seed(OP, &q, prec)?.lognormal_quantile(
                    mu.mid(),
                    sigma.mid(),
                    wp,
                    MID_RM,
                    &mut cc,
                ),
                1,
            );
            let value = bracket_quantile(OP, &q, &seed, Some(&num(0)), None, prec, |x| {
                point_ball(x, decision_prec(prec))?.lognormal_cdf(
                    mu,
                    &sigma,
                    decision_prec(prec),
                    &clip(),
                )
            })?;
            clip_nonneg(OP, &value, prec)
        };
        body().map_err(|e| e.with_op(OP))
    }

    /// Gamma quantile, the inverse of `P(alpha, x / beta) = q` (scale
    /// `beta`), over the `q`, `alpha` and `beta` balls, by a bracket
    /// certified against [`Ball::gamma_cdf`] enclosures. `q = 0` is
    /// exactly `0`; a `q` ball reaching `1` is the all-reals ball.
    ///
    /// # Errors
    /// As [`Ball::normal_quantile`], with `alpha`/`beta` the positive
    /// parameters.
    pub fn gamma_quantile(
        &self,
        alpha: &Ball,
        beta: &Ball,
        prec: Precision,
        policy: &DomainPolicy,
    ) -> BoundResult<Ball> {
        const OP: &str = "Ball::gamma_quantile";
        let body = || -> BoundResult<Ball> {
            check_prec(OP, prec)?;
            let alpha = require_pos(OP, alpha, prec, policy)?;
            let beta = require_pos(OP, beta, prec, policy)?;
            let q = require_q(OP, self, prec, policy)?;
            if exact_point(&q, 0) {
                return exact_ball(0, prec);
            }
            let (Some(alpha), Some(beta)) = (alpha, beta) else {
                return Ball::all_reals(prec);
            };
            if q_reaches(&q, 1) {
                return Ball::all_reals(prec);
            }
            if endpoints(OP, &alpha, prec)?.is_none() || endpoints(OP, &beta, prec)?.is_none() {
                return Ball::all_reals(prec);
            }
            let wp = working_prec(OP, prec)?;
            let mut cc = consts(OP)?;
            let seed = finite_seed(
                q_seed(OP, &q, prec)?.gamma_quantile(alpha.mid(), beta.mid(), wp, MID_RM, &mut cc),
                1,
            );
            let value = bracket_quantile(OP, &q, &seed, Some(&num(0)), None, prec, |x| {
                point_ball(x, decision_prec(prec))?.gamma_cdf(
                    &alpha,
                    &beta,
                    decision_prec(prec),
                    &clip(),
                )
            })?;
            clip_nonneg(OP, &value, prec)
        };
        body().map_err(|e| e.with_op(OP))
    }

    /// Chi-squared quantile, the inverse of `P(k / 2, x / 2) = q`, over
    /// the `q` and `k` balls, by a bracket certified against
    /// [`Ball::chi_squared_cdf`] enclosures. `q = 0` is exactly `0`; a `q`
    /// ball reaching `1` is the all-reals ball.
    ///
    /// # Errors
    /// As [`Ball::normal_quantile`], with `k` the positive parameter.
    pub fn chi_squared_quantile(
        &self,
        k: &Ball,
        prec: Precision,
        policy: &DomainPolicy,
    ) -> BoundResult<Ball> {
        const OP: &str = "Ball::chi_squared_quantile";
        let body = || -> BoundResult<Ball> {
            check_prec(OP, prec)?;
            let k = require_pos(OP, k, prec, policy)?;
            let q = require_q(OP, self, prec, policy)?;
            if exact_point(&q, 0) {
                return exact_ball(0, prec);
            }
            let Some(k) = k else {
                return Ball::all_reals(prec);
            };
            if q_reaches(&q, 1) {
                return Ball::all_reals(prec);
            }
            if endpoints(OP, &k, prec)?.is_none() {
                return Ball::all_reals(prec);
            }
            let wp = working_prec(OP, prec)?;
            let mut cc = consts(OP)?;
            let seed = finite_seed(
                q_seed(OP, &q, prec)?.chi_squared_quantile(k.mid(), wp, MID_RM, &mut cc),
                1,
            );
            let value = bracket_quantile(OP, &q, &seed, Some(&num(0)), None, prec, |x| {
                point_ball(x, decision_prec(prec))?.chi_squared_cdf(
                    &k,
                    decision_prec(prec),
                    &clip(),
                )
            })?;
            clip_nonneg(OP, &value, prec)
        };
        body().map_err(|e| e.with_op(OP))
    }

    /// Beta quantile, the inverse of `I_x(alpha, beta) = q`, over the `q`,
    /// `alpha` and `beta` balls, by a bracket certified against
    /// [`Ball::beta_cdf`] enclosures inside the support `[0, 1]`. `q = 0`
    /// is exactly `0`, `q = 1` exactly `1`; a parameter ball reaching `0`
    /// under `Clip` is the unit hull (the support is bounded).
    ///
    /// # Errors
    /// As [`Ball::normal_quantile`], with `alpha`/`beta` the positive
    /// parameters and the bounded answer at a boundary straddle.
    pub fn beta_quantile(
        &self,
        alpha: &Ball,
        beta: &Ball,
        prec: Precision,
        policy: &DomainPolicy,
    ) -> BoundResult<Ball> {
        const OP: &str = "Ball::beta_quantile";
        let body = || -> BoundResult<Ball> {
            check_prec(OP, prec)?;
            let alpha = require_pos(OP, alpha, prec, policy)?;
            let beta = require_pos(OP, beta, prec, policy)?;
            let q = require_q(OP, self, prec, policy)?;
            if exact_point(&q, 0) {
                return exact_ball(0, prec);
            }
            if exact_point(&q, 1) {
                return exact_ball(1, prec);
            }
            let (Some(alpha), Some(beta)) = (alpha, beta) else {
                return unit_ball(OP, prec);
            };
            if endpoints(OP, &alpha, prec)?.is_none() || endpoints(OP, &beta, prec)?.is_none() {
                return unit_ball(OP, prec);
            }
            let wp = working_prec(OP, prec)?;
            let mut cc = consts(OP)?;
            let seed = finite_seed(
                q_seed(OP, &q, prec)?.beta_quantile(alpha.mid(), beta.mid(), wp, MID_RM, &mut cc),
                0,
            );
            let seed = if cmp(&seed, &num(0)) == Some(Ordering::Greater)
                && cmp(&seed, &num(1)) == Some(Ordering::Less)
            {
                seed
            } else {
                num(1).ldexp_w(-1, 64, MID_RM)
            };
            let value = bracket_quantile(OP, &q, &seed, Some(&num(0)), Some(&num(1)), prec, |x| {
                point_ball(x, decision_prec(prec))?.beta_cdf(
                    &alpha,
                    &beta,
                    decision_prec(prec),
                    &clip(),
                )
            })?;
            clip_unit(OP, &value, prec)
        };
        body().map_err(|e| e.with_op(OP))
    }

    /// Student-`t` quantile with `nu` degrees of freedom over the `q` and
    /// `nu` balls, by a bracket certified against [`Ball::student_t_cdf`]
    /// enclosures. A `q` ball reaching either end is the all-reals ball.
    ///
    /// # Errors
    /// As [`Ball::normal_quantile`], with `nu` the positive parameter.
    pub fn student_t_quantile(
        &self,
        nu: &Ball,
        prec: Precision,
        policy: &DomainPolicy,
    ) -> BoundResult<Ball> {
        const OP: &str = "Ball::student_t_quantile";
        let body = || -> BoundResult<Ball> {
            check_prec(OP, prec)?;
            let nu = require_pos(OP, nu, prec, policy)?;
            let q = require_q(OP, self, prec, policy)?;
            let Some(nu) = nu else {
                return Ball::all_reals(prec);
            };
            if q_reaches(&q, 0) || q_reaches(&q, 1) {
                return Ball::all_reals(prec);
            }
            if endpoints(OP, &nu, prec)?.is_none() {
                return Ball::all_reals(prec);
            }
            let wp = working_prec(OP, prec)?;
            let mut cc = consts(OP)?;
            let seed = finite_seed(
                q_seed(OP, &q, prec)?.student_t_quantile(nu.mid(), wp, MID_RM, &mut cc),
                0,
            );
            bracket_quantile(OP, &q, &seed, None, None, prec, |x| {
                point_ball(x, decision_prec(prec))?.student_t_cdf(&nu, decision_prec(prec), &clip())
            })
        };
        body().map_err(|e| e.with_op(OP))
    }

    /// F-distribution quantile, the inverse of
    /// `I_{d1 x / (d1 x + d2)}(d1 / 2, d2 / 2) = q`, over the `q`, `d1`
    /// and `d2` balls, by a bracket certified against [`Ball::f_cdf`]
    /// enclosures. `q = 0` is exactly `0`; a `q` ball reaching `1` is the
    /// all-reals ball.
    ///
    /// # Errors
    /// As [`Ball::normal_quantile`], with `d1`/`d2` the positive
    /// parameters.
    pub fn f_quantile(
        &self,
        d1: &Ball,
        d2: &Ball,
        prec: Precision,
        policy: &DomainPolicy,
    ) -> BoundResult<Ball> {
        const OP: &str = "Ball::f_quantile";
        let body = || -> BoundResult<Ball> {
            check_prec(OP, prec)?;
            let d1 = require_pos(OP, d1, prec, policy)?;
            let d2 = require_pos(OP, d2, prec, policy)?;
            let q = require_q(OP, self, prec, policy)?;
            if exact_point(&q, 0) {
                return exact_ball(0, prec);
            }
            let (Some(d1), Some(d2)) = (d1, d2) else {
                return Ball::all_reals(prec);
            };
            if q_reaches(&q, 1) {
                return Ball::all_reals(prec);
            }
            if endpoints(OP, &d1, prec)?.is_none() || endpoints(OP, &d2, prec)?.is_none() {
                return Ball::all_reals(prec);
            }
            let wp = working_prec(OP, prec)?;
            let mut cc = consts(OP)?;
            let seed = finite_seed(
                q_seed(OP, &q, prec)?.f_quantile(d1.mid(), d2.mid(), wp, MID_RM, &mut cc),
                1,
            );
            let value = bracket_quantile(OP, &q, &seed, Some(&num(0)), None, prec, |x| {
                point_ball(x, decision_prec(prec))?.f_cdf(&d1, &d2, decision_prec(prec), &clip())
            })?;
            clip_nonneg(OP, &value, prec)
        };
        body().map_err(|e| e.with_op(OP))
    }
}

impl Ball {
    /// Poisson quantile over the `q` and `lambda` balls: the exact `k`
    /// range enclosing the smallest integer `k >= 0` with
    /// `poisson_cdf(k, lambda) >= q` for every `q` and `lambda` value in
    /// the balls (the generalized inverse, no interpolation), certified
    /// against [`Ball::poisson_cdf`] enclosures. `q = 0` and the
    /// degenerate `lambda = 0` mass are exactly `0`; a `q` ball reaching
    /// `1` with a non-degenerate `lambda` ball is the all-reals ball.
    ///
    /// # Errors
    /// `InvalidArgument` for a bad `prec` (checked first); `Domain` when
    /// the `lambda` ball misses `[0, inf)` (both policies) or straddles
    /// `0` under `Strict` (under `Clip` it is clipped to `[0, inf)`), or
    /// the `q` ball misses `[0, 1]` (both policies) or straddles an end
    /// under `Strict` (under `Clip` it is clipped), parameters validated
    /// before `q`; `Resource` at the ceiling, after the exact and
    /// unbounded answers.
    pub fn poisson_quantile(
        &self,
        lambda: &Ball,
        prec: Precision,
        policy: &DomainPolicy,
    ) -> BoundResult<Ball> {
        const OP: &str = "Ball::poisson_quantile";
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
            let q = require_q(OP, self, prec, policy)?;
            if exact_point(&q, 0) || exact_point(&lambda, 0) {
                return exact_ball(0, prec);
            }
            if q_reaches(&q, 1) {
                return Ball::all_reals(prec);
            }
            discrete_quantile_range(OP, &q, 0, None, prec, |k| {
                Ball::poisson_cdf(k, &lambda, prec, &clip())
            })
        };
        body().map_err(|e| e.with_op(OP))
    }

    /// Binomial quantile over the `q` ball, the exact count `n` and the
    /// `prob` ball: the exact `k` range enclosing the smallest integer
    /// `0 <= k <= n` with `binomial_cdf(k, n, prob) >= q`, certified
    /// against [`Ball::binomial_cdf`] enclosures. `q = 0` and the
    /// degenerate `prob = 0` mass are exactly `0`; `q = 1` and the
    /// degenerate `prob = 1` mass are exactly `n` (the `q = 0` answer
    /// first, as on the exact side).
    ///
    /// # Errors
    /// As [`Ball::poisson_quantile`], with `prob` the probability
    /// parameter.
    pub fn binomial_quantile(
        &self,
        n: u64,
        prob: &Ball,
        prec: Precision,
        policy: &DomainPolicy,
    ) -> BoundResult<Ball> {
        const OP: &str = "Ball::binomial_quantile";
        let body = || -> BoundResult<Ball> {
            check_prec(OP, prec)?;
            let prob = require_prob(OP, prob, prec, policy)?;
            let q = require_q(OP, self, prec, policy)?;
            if exact_point(&q, 0) || exact_point(&prob, 0) {
                return exact_ball(0, prec);
            }
            if exact_point(&q, 1) || exact_point(&prob, 1) {
                return count_ball(OP, u128::from(n), prec);
            }
            discrete_quantile_range(OP, &q, 0, Some(n), prec, |k| {
                Ball::binomial_cdf(k, n, &prob, prec, &clip())
            })
        };
        body().map_err(|e| e.with_op(OP))
    }

    /// Geometric quantile over the `q` and `prob` balls (failures before
    /// the first success): the exact `k` range enclosing the smallest
    /// integer `k >= 0` with `geometric_cdf(k, prob) >= q`, certified
    /// against [`Ball::geometric_cdf`] enclosures. Arithmetic only:
    /// answers at every valid `prec`. `q = 0` and the degenerate
    /// `prob = 1` mass are exactly `0`; `prob = 0`, a `prob` ball
    /// reaching `0` with `q` above `0`, and a `q` ball reaching `1` are
    /// the all-reals ball (no finite `k` reaches `q`).
    ///
    /// # Errors
    /// As [`Ball::poisson_quantile`], with `prob` the probability
    /// parameter and no ceiling.
    pub fn geometric_quantile(
        &self,
        prob: &Ball,
        prec: Precision,
        policy: &DomainPolicy,
    ) -> BoundResult<Ball> {
        const OP: &str = "Ball::geometric_quantile";
        let body = || -> BoundResult<Ball> {
            check_prec(OP, prec)?;
            let prob = require_prob(OP, prob, prec, policy)?;
            let q = require_q(OP, self, prec, policy)?;
            if exact_point(&q, 0) || exact_point(&prob, 1) {
                return exact_ball(0, prec);
            }
            if exact_point(&prob, 0)
                || endpoint_signs(&prob, 0).0 == Ordering::Equal
                || q_reaches(&q, 1)
            {
                return Ball::all_reals(prec);
            }
            discrete_quantile_range(OP, &q, 0, None, prec, |k| {
                Ball::geometric_cdf(k, &prob, prec, &clip())
            })
        };
        body().map_err(|e| e.with_op(OP))
    }

    /// Negative-binomial quantile over the `q`, `r` and `prob` balls
    /// (failures before the `r`-th success, `r > 0` real): the exact `k`
    /// range enclosing the smallest integer `k >= 0` with
    /// `negative_binomial_cdf(k, r, prob) >= q`, certified against
    /// [`Ball::negative_binomial_cdf`] enclosures. `q = 0` and the
    /// degenerate `prob = 1` mass are exactly `0`; `prob = 0`, a `prob`
    /// ball reaching `0` with `q` above `0`, an `r` ball reaching `0`
    /// under `Clip`, and a `q` ball reaching `1` are the all-reals ball.
    ///
    /// # Errors
    /// As [`Ball::poisson_quantile`], with `r` the positive parameter and
    /// `prob` the probability parameter.
    pub fn negative_binomial_quantile(
        &self,
        r: &Ball,
        prob: &Ball,
        prec: Precision,
        policy: &DomainPolicy,
    ) -> BoundResult<Ball> {
        const OP: &str = "Ball::negative_binomial_quantile";
        let body = || -> BoundResult<Ball> {
            check_prec(OP, prec)?;
            let r = require_pos(OP, r, prec, policy)?;
            let prob = require_prob(OP, prob, prec, policy)?;
            let q = require_q(OP, self, prec, policy)?;
            if exact_point(&q, 0) || exact_point(&prob, 1) {
                return exact_ball(0, prec);
            }
            if exact_point(&prob, 0)
                || endpoint_signs(&prob, 0).0 == Ordering::Equal
                || q_reaches(&q, 1)
            {
                return Ball::all_reals(prec);
            }
            let Some(r) = r else {
                return Ball::all_reals(prec);
            };
            discrete_quantile_range(OP, &q, 0, None, prec, |k| {
                Ball::negative_binomial_cdf(k, &r, &prob, prec, &clip())
            })
        };
        body().map_err(|e| e.with_op(OP))
    }

    /// Hypergeometric quantile over the `q` ball and the exact counts
    /// (successes in `draws` draws without replacement from a
    /// `population` holding `successes` success items): the exact `k`
    /// range enclosing the smallest support integer `k` with
    /// `hypergeometric_cdf(k, draws, successes, population) >= q`,
    /// certified against [`Ball::hypergeometric_cdf`] enclosures (its
    /// term cap applies, so a huge support is a stated `Resource`).
    /// `q = 0` is exactly the support bottom, `q = 1` exactly the support
    /// top.
    ///
    /// # Errors
    /// `InvalidArgument` for a bad `prec` (checked first); `Domain` when
    /// `successes > population` or `draws > population`, or the `q` ball
    /// misses `[0, 1]` (both policies) or straddles an end under
    /// `Strict` (under `Clip` it is clipped), counts validated before
    /// `q`; `Resource` at the ceiling or past the CDF term cap, after
    /// the exact `q` ends.
    pub fn hypergeometric_quantile(
        &self,
        draws: u64,
        successes: u64,
        population: u64,
        prec: Precision,
        policy: &DomainPolicy,
    ) -> BoundResult<Ball> {
        const OP: &str = "Ball::hypergeometric_quantile";
        let body = || -> BoundResult<Ball> {
            check_prec(OP, prec)?;
            if successes > population || draws > population {
                return Err(domain(OP, "successes or draws above population"));
            }
            let q = require_q(OP, self, prec, policy)?;
            let failures = population
                .checked_sub(successes)
                .ok_or_else(|| resource(OP, "count overflow"))?;
            let lo = if draws >= failures {
                draws
                    .checked_sub(failures)
                    .ok_or_else(|| resource(OP, "count overflow"))?
            } else {
                0
            };
            let hi = draws.min(successes);
            if exact_point(&q, 0) {
                return count_ball(OP, u128::from(lo), prec);
            }
            if exact_point(&q, 1) {
                return count_ball(OP, u128::from(hi), prec);
            }
            discrete_quantile_range(OP, &q, lo, Some(hi), prec, |k| {
                Ball::hypergeometric_cdf(k, draws, successes, population, prec)
            })
        };
        body().map_err(|e| e.with_op(OP))
    }
}

/// A shape refusal (slice (d)): `DimensionMismatch`, as the container ops answer.
fn mismatch(op: &'static str, detail: &'static str) -> BoundError {
    BoundError::DimensionMismatch { op, detail }
}

/// `n` as an exact integer ball coefficient, or `Resource` past `i64`.
fn dim_i64(op: &'static str, n: usize) -> BoundResult<i64> {
    i64::try_from(n).map_err(|_| resource(op, "dimension exceeds i64"))
}

fn vec_entry<'a>(op: &'static str, v: &'a BallVec, i: usize) -> BoundResult<&'a Ball> {
    v.get(i).ok_or_else(|| resource(op, "index out of range"))
}

fn mat_entry<'a>(op: &'static str, m: &'a BallMat, i: usize, j: usize) -> BoundResult<&'a Ball> {
    m.get(i, j)
        .ok_or_else(|| resource(op, "index out of range"))
}

/// The certified classification of a matrix parameter ball (slice (d)).
enum SpdFactor {
    /// Every symmetric matrix in the lower-triangle ball is positive definite.
    Certified(BallCholesky),
    /// Certified to hold no symmetric positive-definite matrix.
    Miss,
    /// A Cholesky pivot straddles `0`: neither certified nor refuted.
    Undecided,
}

/// Classify `m` through its ball Cholesky factorisation (16.LA1.2): a disjoint
/// symmetry pair or a certified non-positive pivot is `Miss`, an undecided pivot
/// is `Undecided`, and any other refusal propagates renamed to `op`.
fn spd_factor(op: &'static str, m: &BallMat, prec: Precision) -> BoundResult<SpdFactor> {
    match m.cholesky(prec) {
        Ok(f) => Ok(SpdFactor::Certified(f)),
        Err(BoundError::NotPositiveDefinite { .. } | BoundError::NotSymmetric { .. }) => {
            Ok(SpdFactor::Miss)
        }
        Err(BoundError::Resource {
            detail: "undecided_pivot",
            ..
        }) => Ok(SpdFactor::Undecided),
        Err(e) => Err(e.with_op(op)),
    }
}

/// A positive-definite matrix parameter (covariance/scale): `Domain` under both
/// policies on a certified miss, `Domain` under `Strict` and `None` under `Clip`
/// when positive-definiteness is undecided (the caller answers all reals, the
/// density being unbounded at the singular boundary), else the factor.
fn require_spd(
    op: &'static str,
    m: &BallMat,
    prec: Precision,
    policy: &DomainPolicy,
) -> BoundResult<Option<BallCholesky>> {
    match spd_factor(op, m, prec)? {
        SpdFactor::Certified(f) => Ok(Some(f)),
        SpdFactor::Miss => Err(domain(
            op,
            "a parameter ball holds no symmetric positive-definite matrix",
        )),
        SpdFactor::Undecided if is_strict(policy) => Err(domain(
            op,
            "a parameter ball is not certified positive-definite under Strict",
        )),
        SpdFactor::Undecided => Ok(None),
    }
}

/// `ln pi` composed from the `pi` constant ball.
fn ln_pi(op: &'static str, prec: Precision) -> BoundResult<Ball> {
    ln_of(&const_of(op, &Constant::Pi, prec)?, prec)
}

/// The sum of `balls` at `prec` by composition (`0` for none).
fn sum_balls(op: &'static str, balls: &[Ball], prec: Precision) -> BoundResult<Ball> {
    let mut acc = exact_ball(0, prec)?;
    for b in balls {
        acc = acc.add(b, prec).map_err(|e| e.with_op(op))?;
    }
    Ok(acc)
}

/// The leaf ceiling (16.DIST.5): every multivariate kernel uses `ln`/`exp`/
/// `ln_gamma`, so `prec + 64 > MAX_PRECISION` is `Resource` -- checked after
/// the exact shape/parameter/support decisions that need no leaf and no
/// factorisation, and before the Cholesky/eigensolver work at `prec`, whose
/// working width would otherwise be the ceiling itself.
fn ceiling(op: &'static str, prec: Precision) -> BoundResult<()> {
    match prec.checked_add(64) {
        Some(w) if w <= MAX_PRECISION => Ok(()),
        _ => Err(resource(
            op,
            "working precision prec + 64 exceeds MAX_PRECISION",
        )),
    }
}

/// Cheap certified miss of the symmetric positive-definite cone, decided
/// without factorisation: a disjoint symmetry pair, or a diagonal ball
/// reaching no positive value (every symmetric matrix in the ball then has a
/// non-positive diagonal entry). Used before the ceiling refusal; the full
/// Cholesky classification follows it.
fn spd_cheap_miss(op: &'static str, m: &BallMat, n: usize) -> BoundResult<bool> {
    if no_symmetric(op, m, n)? {
        return Ok(true);
    }
    for i in 0..n {
        if endpoint_signs(mat_entry(op, m, i, i)?, 0).1 != Ordering::Greater {
            return Ok(true);
        }
    }
    Ok(false)
}

/// Multivariate normal log density over the ball inputs, or `None` for the
/// `Clip` all-reals answer at an undecided covariance. Shape, then the
/// covariance parameter, then the formula (slice (d) semantics above).
fn mvn_log_value(
    op: &'static str,
    x: &BallVec,
    mean: &BallVec,
    cov: &BallMat,
    prec: Precision,
    policy: &DomainPolicy,
) -> BoundResult<Option<Ball>> {
    let n = x.len();
    if n < 2 {
        return Err(mismatch(op, "n < 2"));
    }
    if mean.len() != n || cov.nrows() != n || cov.ncols() != n {
        return Err(mismatch(op, "shape"));
    }
    if spd_cheap_miss(op, cov, n)? {
        return Err(domain(
            op,
            "a parameter ball holds no symmetric positive-definite matrix",
        ));
    }
    ceiling(op, prec)?;
    let Some(factor) = require_spd(op, cov, prec, policy)? else {
        return Ok(None);
    };
    let mut r: Vec<Ball> = Vec::new();
    for i in 0..n {
        r.push(clone_ball(vec_entry(op, x, i)?, prec)?.sub(vec_entry(op, mean, i)?, prec)?);
    }
    let quad = factor
        .quad_form(&BallVec::from_balls(r), prec)
        .map_err(|e| e.with_op(op))?;
    let quad = clip_nonneg(op, &quad, prec)?;
    let logdet = factor.logdet_spd(prec).map_err(|e| e.with_op(op))?;
    let norm = half_ln_two_pi(op, prec)?.mul_exact(&num(dim_i64(op, n)?), prec)?;
    let value = norm
        .negated()
        .sub(&half_of(&logdet, prec)?, prec)?
        .sub(&half_of(&quad, prec)?, prec)?;
    Ok(Some(value))
}

impl BallVec {
    /// Multivariate normal density `(2 pi)^(-n/2) |cov|^(-1/2)
    /// exp(-(x-mean)^T cov^-1 (x-mean)/2)` over the `x` and `mean` ball vectors
    /// and the `cov` ball matrix (`n >= 2`), by the log form through the ball
    /// Cholesky factor of `cov`. Support all reals.
    ///
    /// # Errors
    /// `InvalidArgument` for a bad `prec` (checked first); `DimensionMismatch`
    /// for `n < 2` or a shape mismatch; `Domain` when the `cov` ball is
    /// certified to hold no symmetric positive-definite matrix (both policies)
    /// or its positive-definiteness is undecided under `Strict` (under `Clip`
    /// the all-reals ball: the density is unbounded at the singular boundary);
    /// `Resource` at the ceiling (`prec + 64 > MAX_PRECISION`) or for an
    /// undecided stored factor diagonal.
    pub fn multivariate_normal_pdf(
        &self,
        mean: &BallVec,
        cov: &BallMat,
        prec: Precision,
        policy: &DomainPolicy,
    ) -> BoundResult<Ball> {
        const OP: &str = "BallVec::multivariate_normal_pdf";
        let body = || -> BoundResult<Ball> {
            check_prec(OP, prec)?;
            match mvn_log_value(OP, self, mean, cov, prec, policy)? {
                Some(log_value) => exp_density(OP, &log_value, prec),
                None => Ball::all_reals(prec),
            }
        };
        body().map_err(|e| e.with_op(OP))
    }

    /// Log of the multivariate normal density; see
    /// [`BallVec::multivariate_normal_pdf`] for the contract. The finite values
    /// in the balls are enclosed; at an undecided covariance under `Clip` the
    /// answer is all reals.
    ///
    /// # Errors
    /// As [`BallVec::multivariate_normal_pdf`].
    pub fn multivariate_normal_log_pdf(
        &self,
        mean: &BallVec,
        cov: &BallMat,
        prec: Precision,
        policy: &DomainPolicy,
    ) -> BoundResult<Ball> {
        const OP: &str = "BallVec::multivariate_normal_log_pdf";
        let body = || -> BoundResult<Ball> {
            check_prec(OP, prec)?;
            match mvn_log_value(OP, self, mean, cov, prec, policy)? {
                Some(value) => Ok(value),
                None => Ball::all_reals(prec),
            }
        };
        body().map_err(|e| e.with_op(OP))
    }
}

/// Dirichlet `alpha` parameters: every component strictly positive, as
/// `require_pos` per component. A component missing `(0, inf)` is `Domain`
/// under both policies (and wins over a `Clip` straddle elsewhere); a
/// component reaching `0` is `Domain` under `Strict` and `None` under `Clip`
/// (the caller answers all reals, the composed formula being singular there).
fn dirichlet_alpha(
    op: &'static str,
    alpha: &BallVec,
    policy: &DomainPolicy,
) -> BoundResult<Option<()>> {
    let mut straddle = false;
    for i in 0..alpha.len() {
        // Classification only: the caller composes over the original balls,
        // so no clone at `prec` is made before the ceiling refusal.
        let a = vec_entry(op, alpha, i)?;
        let (lo, hi) = endpoint_signs(a, 0);
        if hi != Ordering::Greater {
            return Err(domain(op, "a parameter ball misses (0, inf)"));
        }
        if lo != Ordering::Greater {
            if is_strict(policy) {
                return Err(domain(op, "a parameter ball reaches 0 under Strict"));
            }
            straddle = true;
        }
    }
    if straddle {
        Ok(None)
    } else {
        Ok(Some(()))
    }
}

/// Whether the `x` balls can meet the simplex `x_i in [0, 1]`, `sum x_i = 1`:
/// every component meets `[0, 1]` and the endpoint sums bracket `1` (an
/// unbounded component brackets it trivially). Decided from the outward
/// endpoints, so a `false` answer is certified and a `true` answer may be a
/// box over-approximation near the boundary.
fn simplex_possible(op: &'static str, x: &BallVec, prec: Precision) -> BoundResult<bool> {
    let mut sum_lo: Option<ExactNum> = Some(num(0));
    let mut sum_hi: Option<ExactNum> = Some(num(0));
    for i in 0..x.len() {
        match endpoints(op, vec_entry(op, x, i)?, prec)? {
            None => {
                sum_lo = None;
                sum_hi = None;
            }
            Some((lo, hi)) => {
                if cmp(&hi, &num(0)) == Some(Ordering::Less)
                    || cmp(&lo, &num(1)) == Some(Ordering::Greater)
                {
                    return Ok(false);
                }
                if let Some(s) = sum_lo {
                    sum_lo = Some(s.add_full_prec(&lo));
                }
                if let Some(s) = sum_hi {
                    sum_hi = Some(s.add_full_prec(&hi));
                }
            }
        }
    }
    let lo_ok = match &sum_lo {
        None => true,
        Some(s) => cmp(s, &num(1)) != Some(Ordering::Greater),
    };
    let hi_ok = match &sum_hi {
        None => true,
        Some(s) => cmp(s, &num(1)) != Some(Ordering::Less),
    };
    Ok(lo_ok && hi_ok)
}

/// Every component exact and the midpoints summing to exactly `1`: the only
/// `x` ball holding no off-simplex point (component validity is the caller's
/// `simplex_possible` check).
fn exact_on_simplex(x: &BallVec) -> bool {
    let mut sum = num(0);
    for i in 0..x.len() {
        match x.get(i) {
            Some(b) if b.rad().is_zero() => {
                sum = sum.add_full_prec(b.mid());
            }
            _ => return false,
        }
    }
    cmp(&sum, &num(1)) == Some(Ordering::Equal)
}

/// `ln Gamma(sum alpha) - sum ln Gamma(alpha_i)`, the Dirichlet log norm.
fn dirichlet_log_norm(op: &'static str, alpha: &BallVec, prec: Precision) -> BoundResult<Ball> {
    let mut total = exact_ball(0, prec)?;
    for i in 0..alpha.len() {
        total = total.add(vec_entry(op, alpha, i)?, prec)?;
    }
    let mut value = ln_gamma_of(&total, prec)?;
    for i in 0..alpha.len() {
        value = value.sub(&ln_gamma_of(vec_entry(op, alpha, i)?, prec)?, prec)?;
    }
    Ok(value)
}

impl BallVec {
    /// Dirichlet density `Gamma(alpha_0) prod x_i^(alpha_i - 1) / Gamma(alpha_i)`
    /// over the `x` and `alpha` ball vectors (`k >= 2`, `alpha_0 = sum alpha_i`),
    /// by the direct pow-factor form over the component box clipped to
    /// `[0, 1]^k`, which contains the simplex. Support is the simplex
    /// `x_i in [0, 1]`, `sum x_i = 1`; outside it the density is the true `0`.
    ///
    /// # Errors
    /// `InvalidArgument` for a bad `prec` (checked first); `DimensionMismatch`
    /// for `k < 2` or a shape mismatch; `Domain` when an `alpha` ball misses
    /// `(0, inf)` (both policies) or reaches `0` under `Strict` (under `Clip`
    /// the all-reals ball). An `x` ball that cannot meet the simplex is exact
    /// `0`; otherwise `0` is hulled with the direct form unless every component
    /// is exact on the simplex, and a component reaching `0` with `alpha_i`
    /// possibly below `1` is all reals (unbounded at the boundary). `Resource`
    /// at the ceiling (`prec + 64 > MAX_PRECISION`), after the exact support
    /// decision.
    pub fn dirichlet_pdf(
        &self,
        alpha: &BallVec,
        prec: Precision,
        policy: &DomainPolicy,
    ) -> BoundResult<Ball> {
        const OP: &str = "BallVec::dirichlet_pdf";
        let body = || -> BoundResult<Ball> {
            check_prec(OP, prec)?;
            let k = self.len();
            if k < 2 {
                return Err(mismatch(OP, "n < 2"));
            }
            if alpha.len() != k {
                return Err(mismatch(OP, "shape"));
            }
            let Some(()) = dirichlet_alpha(OP, alpha, policy)? else {
                return Ball::all_reals(prec);
            };
            if !simplex_possible(OP, self, prec)? {
                return exact_ball(0, prec);
            }
            for i in 0..k {
                let a = vec_entry(OP, alpha, i)?;
                if endpoint_signs(vec_entry(OP, self, i)?, 0).0 != Ordering::Greater
                    && endpoint_signs(a, 1).0 == Ordering::Less
                {
                    return Ball::all_reals(prec);
                }
            }
            ceiling(OP, prec)?;
            let mut value = dirichlet_log_norm(OP, alpha, prec)?.exp(prec)?;
            for i in 0..k {
                let xi = vec_entry(OP, self, i)?;
                let Some(clipped) = clip_ball(OP, xi, Some(&num(0)), Some(&num(1)), prec)? else {
                    return exact_ball(0, prec);
                };
                let a = vec_entry(OP, alpha, i)?;
                let factor = clipped.pow(&minus_one(a, prec)?, prec, &clip())?;
                value = value.mul(&factor, prec)?;
            }
            let value = clip_nonneg(OP, &value, prec)?;
            if exact_on_simplex(self) {
                Ok(value)
            } else {
                hull_zero(OP, &value, prec)
            }
        };
        body().map_err(|e| e.with_op(OP))
    }

    /// Log of the Dirichlet density; see [`BallVec::dirichlet_pdf`] for the
    /// contract. The finite values in the balls are enclosed by the
    /// log-gamma/log sum over the component box; an `x` ball that cannot meet
    /// the simplex, or a component reaching `0` with `alpha_i` not exactly
    /// `1` (the finite values are unbounded at that boundary), is all reals.
    ///
    /// # Errors
    /// As [`BallVec::dirichlet_pdf`].
    pub fn dirichlet_log_pdf(
        &self,
        alpha: &BallVec,
        prec: Precision,
        policy: &DomainPolicy,
    ) -> BoundResult<Ball> {
        const OP: &str = "BallVec::dirichlet_log_pdf";
        let body = || -> BoundResult<Ball> {
            check_prec(OP, prec)?;
            let k = self.len();
            if k < 2 {
                return Err(mismatch(OP, "n < 2"));
            }
            if alpha.len() != k {
                return Err(mismatch(OP, "shape"));
            }
            let Some(()) = dirichlet_alpha(OP, alpha, policy)? else {
                return Ball::all_reals(prec);
            };
            if !simplex_possible(OP, self, prec)? {
                return Ball::all_reals(prec);
            }
            for i in 0..k {
                let a = vec_entry(OP, alpha, i)?;
                if !exact_point(a, 1)
                    && endpoint_signs(vec_entry(OP, self, i)?, 0).0 != Ordering::Greater
                {
                    return Ball::all_reals(prec);
                }
            }
            ceiling(OP, prec)?;
            let mut value = dirichlet_log_norm(OP, alpha, prec)?;
            for i in 0..k {
                let xi = vec_entry(OP, self, i)?;
                let a = vec_entry(OP, alpha, i)?;
                if exact_point(a, 1) {
                    continue;
                }
                if endpoint_signs(xi, 0).0 != Ordering::Greater {
                    return Ball::all_reals(prec);
                }
                let term = minus_one(a, prec)?.mul(&ln_of(xi, prec)?, prec)?;
                value = value.add(&term, prec)?;
            }
            Ok(value)
        };
        body().map_err(|e| e.with_op(OP))
    }
}

/// A Wishart parameter classification: valid value, certified miss of the
/// valid set (`Domain` under both policies), or boundary straddle / undecided
/// (`Domain` under `Strict`, all reals under `Clip`). A miss wins over a
/// straddle when both parameters are classified before either is resolved.
enum Param<T> {
    Valid(T),
    Miss,
    Straddle,
}

/// Wishart `nu` against `(n - 1, inf)`, decided from the outward endpoints.
fn wishart_nu(op: &'static str, nu: &Ball, n: usize, prec: Precision) -> BoundResult<Param<()>> {
    let bound = num(dim_i64(op, n)?
        .checked_sub(1)
        .ok_or_else(|| resource(op, "dimension"))?);
    match endpoints(op, nu, prec)? {
        None => Ok(Param::Straddle),
        Some((lo, hi)) => {
            if cmp(&hi, &bound) != Some(Ordering::Greater) {
                Ok(Param::Miss)
            } else if cmp(&lo, &bound) != Some(Ordering::Greater) {
                Ok(Param::Straddle)
            } else {
                Ok(Param::Valid(()))
            }
        }
    }
}

/// Whether the matrix ball holds no symmetric matrix: some symmetry pair is
/// disjoint (16.LA1.2). Overlapping pairs pass; the lower triangle is read.
fn no_symmetric(op: &'static str, m: &BallMat, n: usize) -> BoundResult<bool> {
    for i in 0..n {
        for j in 0..i {
            let lower = mat_entry(op, m, i, j)?;
            let upper = mat_entry(op, m, j, i)?;
            if lower.overlaps(upper) == Tri::False {
                return Ok(true);
            }
        }
    }
    Ok(false)
}

/// `ln Gamma_n(nu/2) = n(n-1)/4 ln pi + sum_{j=0}^{n-1} ln Gamma(nu/2 - j/2)`,
/// the multivariate gamma of the Wishart norm. The caller validated
/// `nu > n - 1`, so every gamma argument ball is positive.
fn ln_gamma_multi(op: &'static str, nu: &Ball, n: usize, prec: Precision) -> BoundResult<Ball> {
    let half_nu = half_of(nu, prec)?;
    let mut value = exact_ball(0, prec)?;
    for j in 0..n {
        let shift = exact_ball(dim_i64(op, j)?, prec)?.mul_2exp(-1, prec)?;
        let arg = clone_ball(&half_nu, prec)?.sub(&shift, prec)?;
        value = value.add(&ln_gamma_of(&arg, prec)?, prec)?;
    }
    let ni = dim_i64(op, n)?;
    let coeff = ni
        .checked_mul(ni.checked_sub(1).ok_or_else(|| resource(op, "dimension"))?)
        .ok_or_else(|| resource(op, "dimension"))?;
    let pi_term = ln_pi(op, prec)?
        .mul_exact(&num(coeff), prec)?
        .mul_2exp(-2, prec)?;
    value.add(&pi_term, prec).map_err(|e| e.with_op(op))
}

/// `tr(scale^-1 x)` through the scale factor: one triangular solve per column
/// of `x`, summing the diagonal of the result. Linear in `x`, so it encloses
/// the trace over the whole `x` ball, support or not.
fn wishart_trace(
    op: &'static str,
    x: &BallMat,
    factor: &BallCholesky,
    n: usize,
    prec: Precision,
) -> BoundResult<Ball> {
    let mut diag: Vec<Ball> = Vec::new();
    for j in 0..n {
        let mut col: Vec<Ball> = Vec::new();
        for i in 0..n {
            col.push(clone_ball(mat_entry(op, x, i, j)?, prec)?);
        }
        let y = factor
            .solve(&BallVec::from_balls(col), prec)
            .map_err(|e| e.with_op(op))?;
        diag.push(clone_ball(vec_entry(op, &y, j)?, prec)?);
    }
    sum_balls(op, &diag, prec)
}

/// The Wishart log density without the determinant factor:
/// `-tr(scale^-1 x)/2 - (nu n/2) ln 2 - (nu/2) ln|scale| - ln Gamma_n(nu/2)`.
fn wishart_rest(
    op: &'static str,
    x: &BallMat,
    nu: &Ball,
    factor: &BallCholesky,
    n: usize,
    prec: Precision,
) -> BoundResult<Ball> {
    let trace = wishart_trace(op, x, factor, n, prec)?;
    let logdet = factor.logdet_spd(prec).map_err(|e| e.with_op(op))?;
    let ln2_term = clone_ball(nu, prec)?
        .mul_exact(&num(dim_i64(op, n)?), prec)?
        .mul_2exp(-1, prec)?
        .mul(&const_of(op, &Constant::Ln2, prec)?, prec)?;
    let scale_term = half_of(nu, prec)?.mul(&logdet, prec)?;
    let gamma_term = ln_gamma_multi(op, nu, n, prec)?;
    half_of(&trace, prec)?
        .negated()
        .sub(&ln2_term, prec)?
        .sub(&scale_term, prec)?
        .sub(&gamma_term, prec)
        .map_err(|e| e.with_op(op))
}

/// `(nu - n - 1)/2`, the Wishart determinant exponent.
fn wishart_exponent(op: &'static str, nu: &Ball, n: usize, prec: Precision) -> BoundResult<Ball> {
    let shift = dim_i64(op, n)?
        .checked_add(1)
        .ok_or_else(|| resource(op, "dimension"))?;
    half_of(
        &clone_ball(nu, prec)?.sub(&exact_ball(shift, prec)?, prec)?,
        prec,
    )
}

/// Wishart setup outcome: the scale factor, or an early answer that needs no
/// leaf or factorisation (the `Clip` all-reals boundary answer, or exact `0`
/// for an `x` ball holding no symmetric matrix; the log form answers that
/// case all reals).
enum WishartSetup {
    Ready(BallCholesky),
    AllReals,
    ExactZero,
}

/// Validated Wishart parameters and support, in ceiling order: `nu` and the
/// cheap scale miss classify first (a miss is `Domain` under both policies
/// even beside a straddle), then the `nu` straddle, then the asymmetric-`x`
/// support decision, then the leaf ceiling, and only then the scale Cholesky
/// classification (miss `Domain` both, undecided `Domain` under `Strict` and
/// all reals under `Clip`). Shape is the caller's check.
fn wishart_setup(
    op: &'static str,
    x: &BallMat,
    nu: &Ball,
    scale: &BallMat,
    n: usize,
    prec: Precision,
    policy: &DomainPolicy,
) -> BoundResult<WishartSetup> {
    let nu_p = wishart_nu(op, nu, n, prec)?;
    if matches!(nu_p, Param::Miss) || spd_cheap_miss(op, scale, n)? {
        return Err(domain(op, "a parameter ball misses its valid set"));
    }
    if matches!(nu_p, Param::Straddle) {
        // A certified scale miss is Domain even beside the Clip straddle;
        // classify at a capped precision for the miss check only (a miss
        // certified there is a miss at any precision, and every other
        // outcome resolves by the straddle), so the ceiling order holds.
        if matches!(spd_factor(op, scale, prec.min(256))?, SpdFactor::Miss) {
            return Err(domain(op, "a parameter ball misses its valid set"));
        }
        if is_strict(policy) {
            return Err(domain(
                op,
                "a parameter ball straddles its valid set under Strict",
            ));
        }
        return Ok(WishartSetup::AllReals);
    }
    if no_symmetric(op, x, n)? {
        return Ok(WishartSetup::ExactZero);
    }
    ceiling(op, prec)?;
    match spd_factor(op, scale, prec)? {
        SpdFactor::Certified(factor) => Ok(WishartSetup::Ready(factor)),
        SpdFactor::Miss => Err(domain(op, "a parameter ball misses its valid set")),
        SpdFactor::Undecided if is_strict(policy) => Err(domain(
            op,
            "a parameter ball straddles its valid set under Strict",
        )),
        SpdFactor::Undecided => Ok(WishartSetup::AllReals),
    }
}

impl BallMat {
    /// Wishart density `|x|^((nu-n-1)/2) exp(-tr(scale^-1 x)/2) /
    /// (2^(nu n/2) |scale|^(nu/2) Gamma_n(nu/2))` over the `x` and `scale`
    /// ball matrices and the `nu` ball (`n >= 2`, scale-`V` parameterisation,
    /// mean `nu scale`), by the log form through the Cholesky factors when
    /// `x` is certified positive definite and by the direct determinant-factor
    /// form (eigenvalue-enclosure determinant, `0` hulled) otherwise. Support
    /// is the symmetric positive-semidefinite cone; outside it the density is
    /// the true `0`, and a singular positive-semidefinite `x` answers by the
    /// determinant-factor limit (`0` for `nu > n + 1`, finite at `nu = n + 1`,
    /// unbounded for `n - 1 < nu < n + 1`).
    ///
    /// # Errors
    /// `InvalidArgument` for a bad `prec` (checked first); `DimensionMismatch`
    /// for `n < 2` or a shape mismatch; `Domain` when the `nu` ball misses
    /// `(n - 1, inf)` or the `scale` ball is certified to hold no symmetric
    /// positive-definite matrix (both policies), or either straddles validity
    /// (an undecided scale pivot) under `Strict` (under `Clip` the all-reals
    /// ball). An `x` ball holding no symmetric matrix, or with a certified
    /// negative determinant, is exact `0`. `Resource` at the ceiling
    /// (`prec + 64 > MAX_PRECISION`), after the exact support decisions.
    pub fn wishart_pdf(
        &self,
        nu: &Ball,
        scale: &BallMat,
        prec: Precision,
        policy: &DomainPolicy,
    ) -> BoundResult<Ball> {
        const OP: &str = "BallMat::wishart_pdf";
        let body = || -> BoundResult<Ball> {
            check_prec(OP, prec)?;
            let n = self.nrows();
            if n < 2 {
                return Err(mismatch(OP, "n < 2"));
            }
            if self.ncols() != n || scale.nrows() != n || scale.ncols() != n {
                return Err(mismatch(OP, "shape"));
            }
            let factor = match wishart_setup(OP, self, nu, scale, n, prec, policy)? {
                WishartSetup::Ready(factor) => factor,
                WishartSetup::AllReals => return Ball::all_reals(prec),
                WishartSetup::ExactZero => return exact_ball(0, prec),
            };
            let exponent = wishart_exponent(OP, nu, n, prec)?;
            if let SpdFactor::Certified(x_factor) = spd_factor(OP, self, prec)? {
                let rest = wishart_rest(OP, self, nu, &factor, n, prec)?;
                let log_value = if exponent.rad().is_zero()
                    && cmp(exponent.mid(), &num(0)) == Some(Ordering::Equal)
                {
                    rest
                } else {
                    let logdet = x_factor.logdet_spd(prec).map_err(|e| e.with_op(OP))?;
                    exponent.mul(&logdet, prec)?.add(&rest, prec)?
                };
                return exp_density(OP, &log_value, prec);
            }
            // Not certified positive definite: the determinant over the
            // eigenvalue enclosures, clipped to the positive-semidefinite
            // range, in the direct pow-factor form. An eigenvalue refusal is
            // the conservative all-reals answer, never a loose value.
            let eigs = match self.eig_sym(&EigOpts::default(), prec) {
                Ok(eigs) => eigs,
                Err(BoundError::NotSymmetric { .. }) => return exact_ball(0, prec),
                Err(_) => return Ball::all_reals(prec),
            };
            let mut det = exact_ball(1, prec)?;
            for i in 0..n {
                det = det.mul(vec_entry(OP, &eigs, i)?, prec)?;
            }
            let Some(det) = clip_ball(OP, &det, Some(&num(0)), None, prec)? else {
                return exact_ball(0, prec);
            };
            let rest = wishart_rest(OP, self, nu, &factor, n, prec)?;
            let value = rest
                .exp(prec)?
                .mul(&det.pow(&exponent, prec, &clip())?, prec)?;
            let value = clip_nonneg(OP, &value, prec)?;
            hull_zero(OP, &value, prec)
        };
        body().map_err(|e| e.with_op(OP))
    }

    /// Log of the Wishart density; see [`BallMat::wishart_pdf`] for the
    /// contract. The finite values in the balls are enclosed: by the log form
    /// when `x` is certified positive definite, and by the determinant-free
    /// formula when `nu` is exactly `n + 1`. Otherwise (including an `x` ball
    /// holding no symmetric matrix) the answer is all reals, the finite values
    /// being unbounded or uncertified at the singular boundary.
    ///
    /// # Errors
    /// As [`BallMat::wishart_pdf`].
    pub fn wishart_log_pdf(
        &self,
        nu: &Ball,
        scale: &BallMat,
        prec: Precision,
        policy: &DomainPolicy,
    ) -> BoundResult<Ball> {
        const OP: &str = "BallMat::wishart_log_pdf";
        let body = || -> BoundResult<Ball> {
            check_prec(OP, prec)?;
            let n = self.nrows();
            if n < 2 {
                return Err(mismatch(OP, "n < 2"));
            }
            if self.ncols() != n || scale.nrows() != n || scale.ncols() != n {
                return Err(mismatch(OP, "shape"));
            }
            let factor = match wishart_setup(OP, self, nu, scale, n, prec, policy)? {
                WishartSetup::Ready(factor) => factor,
                WishartSetup::AllReals | WishartSetup::ExactZero => return Ball::all_reals(prec),
            };
            let exponent = wishart_exponent(OP, nu, n, prec)?;
            let exponent_zero =
                exponent.rad().is_zero() && cmp(exponent.mid(), &num(0)) == Some(Ordering::Equal);
            if let SpdFactor::Certified(x_factor) = spd_factor(OP, self, prec)? {
                let rest = wishart_rest(OP, self, nu, &factor, n, prec)?;
                if exponent_zero {
                    return Ok(rest);
                }
                let logdet = x_factor.logdet_spd(prec).map_err(|e| e.with_op(OP))?;
                return exponent
                    .mul(&logdet, prec)?
                    .add(&rest, prec)
                    .map_err(|e| e.with_op(OP));
            }
            if !exponent_zero {
                return Ball::all_reals(prec);
            }
            // nu exactly n + 1: the determinant factor is 1, and the rest
            // formula encloses the finite values on the positive-semidefinite
            // part. A certified negative top eigenvalue means there is none,
            // as does an exact indefinite `x` (certified negative bottom
            // eigenvalue with no ball width to reach the cone).
            if let Ok(eigs) = self.eig_sym(&EigOpts::default(), prec) {
                let top = vec_entry(
                    OP,
                    &eigs,
                    n.checked_sub(1).ok_or_else(|| resource(OP, "dimension"))?,
                )?;
                if endpoint_signs(top, 0).1 == Ordering::Less {
                    return Ball::all_reals(prec);
                }
                let exact_x = self.as_array().as_slice().iter().all(|b| b.rad().is_zero());
                if exact_x && endpoint_signs(vec_entry(OP, &eigs, 0)?, 0).1 == Ordering::Less {
                    return Ball::all_reals(prec);
                }
            }
            wishart_rest(OP, self, nu, &factor, n, prec)
        };
        body().map_err(|e| e.with_op(OP))
    }
}
