//! Ball spherical harmonics `Y_l^m(theta, phi)` (survey rows R058/C290,
//! family `spherical-harmonics`): the physics convention of
//! `zenith-float-num` `spherical.rs`, enclosed over ball angles.
//!
//! Semantics. `l` and `m` are exact discrete inputs (`i64`, the bound
//! layer's integer width), never balls: a count-like argument is not a
//! real parameter to enclose over, as with the Wigner quantum numbers.
//! `theta` and `phi` are balls; an all-reals angle is a valid input and
//! encloses through the bounded trigonometric hulls. There is no domain
//! restriction on the angles, so `Strict` and `Clip` agree: an invalid
//! pair (negative `l`, `|m| > l`) is `Domain` under both policies, and
//! `l` above the degree cap 256 is `Resource`. The internal
//! normalization square root is clipped at zero: its true argument is
//! positive, and a ball reaching below zero there is an enclosure
//! artifact, so the clipped enclosure still contains the true value
//! under either policy. The pole factor enters as `|sin theta|^am`
//! from the sine ball directly, not through `sqrt(1 - cos^2 theta)`,
//! which would lose the enclosure width near the poles.
//!
//! Enclosure. Every factor is a ball operation at a working width of
//! `prec + 64` (capped at `MAX_PRECISION`, so the ceiling itself
//! answers): `cos theta`, the associated Legendre recurrence in ball
//! arithmetic (Condon-Shortley, as the exact kernel), the normalization
//! `sqrt((2l+1)/(4pi) * (l-am)!/(l+am)!)` as exact small-integer
//! divisions of a directed-rounding pi bracket, and `cos`/`sin` of
//! `m * phi`. The negative order folds in the `(-1)^am` of
//! `Y_l^(-m) = (-1)^m conj(Y_l^m)`. Radius is honest by construction;
//! it grows with the recurrence when the input balls are wide.

use zenith_float_num::working_width::WorkingWidth;
use zenith_float_num::{Consts, ExactNum, RoundingMode};

use crate::ball::Ball;
use crate::cball::CBall;
use crate::error::{BoundError, BoundResult};
use crate::mag::Mag;
use crate::policy::DomainPolicy;
use crate::precision::{Precision, MAX_PRECISION, MIN_PRECISION};

/// Degree cap, matching `ORTHOPOLY_N_MAX` on the exact side.
const L_MAX: i64 = 256;
/// Guard bits over `prec` for the ball composition (capped at the ceiling).
const GUARD_BITS: Precision = 64;
/// Every Ball midpoint rounds to nearest, ties to even (CONTRACT 15.1, O19).
const MID_RM: RoundingMode = RoundingMode::ToEven;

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

/// The exact integer ball `v` at width `wp`.
fn exact_int(v: i64, wp: Precision) -> BoundResult<Ball> {
    Ball::exact(ExactNum::from(v), wp)
}

/// A fresh `Mag` equal to `r`, rebuilt from its canonical parts (the
/// `cball` precedent): exact for every finite `Mag`.
fn mag_again(r: &Mag) -> BoundResult<Mag> {
    match (r.mant(), r.exp()) {
        (Some(m), Some(e)) => Mag::finite(m, e),
        (None, _) | (_, None) => Ok(Mag::infinity()),
    }
}

/// A ball equal to `b`, rebuilt from its public parts so it can feed two
/// ball operations (the first operand of the arithmetic ops is owned).
fn ball_again(b: &Ball) -> BoundResult<Ball> {
    let mid = b.mid().add_full_prec(&ExactNum::from(0i64));
    Ball::from_mid_rad(mid, mag_again(b.rad())?, b.prec())
}

/// Pi enclosed at `wp` by its directed roundings: midpoint the mean of
/// the bracket ends, radius the larger distance to an end.
fn pi_ball(op: &'static str, wp: Precision) -> BoundResult<Ball> {
    let mut cc = Consts::new().map_err(|_| resource(op, "zf constants cache"))?;
    let lo = cc.pi(wp, RoundingMode::Down);
    let hi = cc.pi(wp, RoundingMode::Up);
    let mid = lo.add_full_prec(&hi).ldexp_w(-1, wp, MID_RM);
    let above = hi.sub_full_prec(&mid);
    let below = mid.sub_full_prec(&lo);
    let rad = Mag::from_exact_num(&above).max(Mag::from_exact_num(&below));
    Ball::from_mid_rad(mid, rad, wp)
}

/// `P_l^am(cos theta)` for `am >= 0` by the associated Legendre
/// recurrence in ball arithmetic, Condon-Shortley phase included:
/// `P_am^am = (-1)^am (2am-1)!! |sin theta|^am`,
/// `P_(am+1)^am = (2am+1) cos theta P_am^am`, then the three-term
/// recurrence in `x = cos theta`.
fn assoc_legendre_ball(
    l: i64,
    am: i64,
    x: &Ball,
    sin_abs: &Ball,
    wp: Precision,
) -> BoundResult<Ball> {
    let mut pmm = exact_int(1, wp)?;
    if am > 0 {
        let root = sin_abs;
        for j in 0..am {
            let odd = j
                .checked_mul(2)
                .and_then(|v| v.checked_add(1))
                .ok_or_else(|| resource("CBall::spherical_harmonic_y", "recurrence coefficient"))?;
            pmm = pmm
                .mul_exact(&ExactNum::from(odd), wp)?
                .mul(root, wp)?
                .negated();
        }
    }
    if l == am {
        return Ok(pmm);
    }
    let two_am_1 = am
        .checked_mul(2)
        .and_then(|v| v.checked_add(1))
        .ok_or_else(|| resource("CBall::spherical_harmonic_y", "recurrence coefficient"))?;
    let mut cur = ball_again(x)?
        .mul_exact(&ExactNum::from(two_am_1), wp)?
        .mul(&pmm, wp)?;
    if l.checked_sub(am) == Some(1) {
        return Ok(cur);
    }
    let mut prev = pmm;
    let k_start = am
        .checked_add(1)
        .ok_or_else(|| resource("CBall::spherical_harmonic_y", "recurrence coefficient"))?;
    for k in k_start..l {
        let two_k_1 = k
            .checked_mul(2)
            .and_then(|v| v.checked_add(1))
            .ok_or_else(|| resource("CBall::spherical_harmonic_y", "recurrence coefficient"))?;
        let term1 = ball_again(x)?
            .mul_exact(&ExactNum::from(two_k_1), wp)?
            .mul(&cur, wp)?;
        let k_plus_am = k
            .checked_add(am)
            .ok_or_else(|| resource("CBall::spherical_harmonic_y", "recurrence coefficient"))?;
        let term2 = prev.mul_exact(&ExactNum::from(k_plus_am), wp)?;
        let den = k
            .checked_sub(am)
            .and_then(|v| v.checked_add(1))
            .ok_or_else(|| resource("CBall::spherical_harmonic_y", "recurrence coefficient"))?;
        let next = term1.sub(&term2, wp)?.div(&exact_int(den, wp)?, wp)?;
        prev = cur;
        cur = next;
    }
    Ok(cur)
}

/// The signed real amplitude ball: normalization times
/// `P_l^am(cos theta)`, with the `(-1)^am` of the negative-order
/// relation folded in when `neg_order` holds.
fn amplitude_ball(
    op: &'static str,
    l: i64,
    am: i64,
    neg_order: bool,
    theta: &Ball,
    wp: Precision,
) -> BoundResult<Ball> {
    let two_l_1 = l
        .checked_mul(2)
        .and_then(|v| v.checked_add(1))
        .ok_or_else(|| resource(op, "normalization coefficient"))?;
    let four_pi = pi_ball(op, wp)?.mul_exact(&ExactNum::from(4i64), wp)?;
    let mut radicand = exact_int(two_l_1, wp)?.div(&four_pi, wp)?;
    let k_lo = l
        .checked_sub(am)
        .and_then(|v| v.checked_add(1))
        .ok_or_else(|| resource(op, "normalization coefficient"))?;
    let k_hi = l
        .checked_add(am)
        .ok_or_else(|| resource(op, "normalization coefficient"))?;
    for k in k_lo..=k_hi {
        radicand = radicand.div(&exact_int(k, wp)?, wp)?;
    }
    let norm = radicand.sqrt(wp, &DomainPolicy::Clip)?;
    let x = theta.cos(wp)?;
    let sin_abs = theta.sin(wp)?.abs(wp)?;
    let leg = assoc_legendre_ball(l, am, &x, &sin_abs, wp)?;
    let amp = norm.mul(&leg, wp)?;
    if neg_order && am % 2 == 1 {
        Ok(amp.negated())
    } else {
        Ok(amp)
    }
}

/// One part rounded from the working width to `prec`: adding the exact
/// zero ball at `prec` rounds the midpoint and charges the rounding to
/// the radius, so the enclosure is kept.
fn finish_part(part: Ball, prec: Precision) -> BoundResult<Ball> {
    let zero = Ball::exact(ExactNum::from(0i64), prec)?;
    part.add(&zero, prec)
}

impl CBall {
    /// Spherical harmonic `Y_l^m(theta, phi)` enclosed at `prec`, physics
    /// convention `sqrt((2l+1)/(4pi) * (l-m)!/(l+m)!) P_l^m(cos theta)
    /// e^(i m phi)` with the Condon-Shortley phase inside `P_l^m`, as
    /// the exact kernel. `l`/`m` are exact discrete inputs; `theta` and
    /// `phi` are balls (an all-reals angle encloses through the
    /// trigonometric hulls). Signed `m` with `|m| <= l`, and
    /// `Y_l^(-m) = (-1)^m conj(Y_l^m)`.
    ///
    /// # Errors
    /// `InvalidArgument` for a bad `prec` (checked first); `Domain`
    /// under both policies for a negative `l` or `|m| > l` (the angles
    /// have no domain restriction, so the policies agree); `Resource`
    /// for `l` above the degree cap 256.
    pub fn spherical_harmonic_y(
        l: i64,
        m: i64,
        theta: &Ball,
        phi: &Ball,
        prec: Precision,
        policy: &DomainPolicy,
    ) -> BoundResult<CBall> {
        let op = "CBall::spherical_harmonic_y";
        check_prec(op, prec)?;
        let _ = policy;
        let am = m.checked_abs().ok_or_else(|| domain(op, "|m| > l"))?;
        if l < 0 || am > l {
            return Err(domain(op, "negative l or |m| > l"));
        }
        if l > L_MAX {
            return Err(resource(op, "l above the degree cap 256"));
        }
        let wp = prec
            .checked_add(GUARD_BITS)
            .filter(|w| *w <= MAX_PRECISION)
            .unwrap_or(prec);
        let amp = amplitude_ball(op, l, am, m < 0, theta, wp)?;
        if m == 0 {
            return CBall::new(finish_part(amp, prec)?, exact_int(0, prec)?);
        }
        let phase = ball_again(phi)?.mul_exact(&ExactNum::from(m), wp)?;
        let re = ball_again(&amp)?.mul(&phase.cos(wp)?, wp)?;
        let im = amp.mul(&phase.sin(wp)?, wp)?;
        CBall::new(finish_part(re, prec)?, finish_part(im, prec)?)
    }
}
