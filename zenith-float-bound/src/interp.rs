//! Ball spline and general interpolation (survey family
//! `interpolation-approximation`): the cubic spline, Lagrange,
//! linear and nearest-neighbour kernels of `zenith-float-num`
//! `interp.rs`, enclosed over ball values and a ball evaluation
//! point by composition.
//!
//! Semantics. The knots `xs` are exact `ExactNum` grid points, never
//! balls: a knot is where the pieces join, and an uncertain knot
//! makes the piece selection itself uncertain (the exact-endpoint
//! precedent of ball quadrature, 16.S5). The values `ys`, the
//! clamped slopes and the evaluation point `x` are balls. The
//! result encloses the exact kernel's value at every point of the
//! input balls. There is no domain restriction -- the exact kernels
//! extrapolate -- so `Strict` and `Clip` agree. An all-reals `x`
//! encloses to all reals for the spline, Lagrange (past one point)
//! and linear forms, and to the hull of the `ys` balls for nearest,
//! whose image is that finite set. Invalid data (length mismatch,
//! too few points, non-increasing or non-finite knots, not-a-knot
//! under four points) is refused before any composition; past the
//! caps (4096 points, 1024 for Lagrange) the answer is `Resource`.
//!
//! Enclosure. The tridiagonal second-derivative solve, the
//! barycentric quotient and the segment forms are composed from
//! ball operations at a working width of `prec + 64` (capped at
//! `MAX_PRECISION`, so the ceiling itself answers), then finished
//! at `prec`. A ball `x` straddling knots is clipped to each
//! segment it reaches, that segment's piece is evaluated over the
//! clipped ball, and the pieces are hulled, so no piece is ever
//! extrapolated over a neighbour's territory. Radius is honest by
//! construction and grows with the input widths and the point
//! count; no tightness factor is claimed (the same `ys` balls feed
//! every coefficient, so correlation is lost, as in the
//! distribution slices).
//!
//! Deferred from the family rows, as on the exact side: Pade
//! approximants, minimax / least-squares approximation and
//! numerical differentiation are separate kernels, not in this
//! slice.

use core::cmp::Ordering;

use zenith_float_num::working_width::WorkingWidth;
use zenith_float_num::{ExactNum, RoundingMode, EXPONENT_MIN};

use crate::ball::Ball;
use crate::error::{BoundError, BoundResult};
use crate::mag::Mag;
use crate::policy::DomainPolicy;
use crate::precision::{Precision, MAX_PRECISION, MIN_PRECISION};

/// Guard bits over `prec` for the ball composition (capped at the ceiling).
const GUARD_BITS: Precision = 64;
/// Largest point count the spline / linear / nearest forms build.
const MAX_INTERP_N: usize = 4096;
/// Largest point count the quadratic barycentric weights build.
const MAX_LAGRANGE_N: usize = 1024;
/// Every Ball midpoint rounds to nearest, ties to even (CONTRACT 15.1).
const MID_RM: RoundingMode = RoundingMode::ToEven;
/// Endpoints `m +- r` are exact when the exponents differ by at most
/// this; otherwise outward at `prec + 128` (the dist.rs form).
const EXACT_GAP: i64 = 1 << 16;
/// `0.1b` as a `Mag` / `from_mag_parts` mantissa.
const TOP: u64 = 0x8000_0000_0000_0000;

/// Boundary condition of [`cubic_spline_eval`] and
/// [`cubic_spline_derivative`], with ball clamped slopes.
#[derive(Debug)]
pub enum BallSplineBoundary<'a> {
    /// Second derivative zero at both ends.
    Natural,
    /// First derivative fixed at both ends, as balls.
    Clamped {
        /// The derivative at the first knot.
        left: &'a Ball,
        /// The derivative at the last knot.
        right: &'a Ball,
    },
    /// Third derivative continuous at the second and the
    /// second-to-last knot. Needs at least four points.
    NotAKnot,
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

fn invalid(op: &'static str, detail: &'static str) -> BoundError {
    BoundError::InvalidArgument { op, detail }
}

fn resource(op: &'static str, detail: &'static str) -> BoundError {
    BoundError::Resource { op, detail }
}

/// Checked indexing: the bound layer denies `indexing_slicing`, and
/// every index here is in range by the validated lengths, so a miss
/// is a resource refusal, never a panic.
fn at<'a, T>(op: &'static str, v: &'a [T], i: usize) -> BoundResult<&'a T> {
    v.get(i).ok_or_else(|| resource(op, "index out of range"))
}

fn at_mut<'a, T>(op: &'static str, v: &'a mut [T], i: usize) -> BoundResult<&'a mut T> {
    v.get_mut(i)
        .ok_or_else(|| resource(op, "index out of range"))
}

/// Checked index arithmetic: the bound layer bans `saturating_*`
/// and clippy denies plain arithmetic, and every index here is in
/// range by the validated lengths.
fn plus(op: &'static str, a: usize, b: usize) -> BoundResult<usize> {
    a.checked_add(b)
        .ok_or_else(|| resource(op, "index overflow"))
}

fn minus(op: &'static str, a: usize, b: usize) -> BoundResult<usize> {
    a.checked_sub(b)
        .ok_or_else(|| resource(op, "index underflow"))
}

fn work_prec(prec: Precision) -> Precision {
    match prec.checked_add(GUARD_BITS) {
        Some(v) => v.min(MAX_PRECISION),
        None => MAX_PRECISION,
    }
}

/// The exact integer ball `v` at width `wp`.
fn exact_int(v: i64, wp: Precision) -> BoundResult<Ball> {
    Ball::exact(ExactNum::from(v), wp)
}

/// A fresh `Mag` equal to `r`, rebuilt from its canonical parts.
fn mag_again(r: &Mag) -> BoundResult<Mag> {
    match (r.mant(), r.exp()) {
        (Some(m), Some(e)) => Mag::finite(m, e),
        (None, _) | (_, None) => Ok(Mag::infinity()),
    }
}

/// A ball equal to `b`, rebuilt from its public parts so it can feed
/// two ball operations (the first operand of the arithmetic ops is
/// owned).
fn ball_again(b: &Ball) -> BoundResult<Ball> {
    let mid = b.mid().add_full_prec(&ExactNum::from(0i64));
    Ball::from_mid_rad(mid, mag_again(b.rad())?, b.prec())
}

fn finish(part: Ball, prec: Precision) -> BoundResult<Ball> {
    part.add(&exact_int(0, prec)?, prec)
}

/// The shared data contract: lengths, count, cap, finite strictly
/// increasing exact knots. `prec` was checked by the caller first.
fn validate(
    op: &'static str,
    xs: &[ExactNum],
    ys: &[Ball],
    min_n: usize,
    cap: usize,
) -> BoundResult<usize> {
    if xs.len() != ys.len() {
        return Err(BoundError::DimensionMismatch {
            op,
            detail: "xs and ys lengths differ",
        });
    }
    if xs.len() < min_n {
        return Err(invalid(op, "too few points"));
    }
    if xs.len() > cap {
        return Err(resource(op, "point count above the cap"));
    }
    for v in xs {
        if v.is_nan() || v.is_inf() {
            return Err(invalid(op, "knot is not finite"));
        }
    }
    for pair in xs.windows(2) {
        if let [a, b] = pair {
            if a.compare(b) != Some(-1) {
                return Err(invalid(op, "knots are not strictly increasing"));
            }
        }
    }
    Ok(xs.len())
}

fn cmp(a: &ExactNum, b: &ExactNum) -> Option<Ordering> {
    a.compare(b).map(|s| s.cmp(&0))
}

fn num_value(x: &ExactNum) -> ExactNum {
    x.add_full_prec(&ExactNum::from(0i64))
}

/// `2^EXPONENT_MIN`, the widening for a radius below the range.
fn tiny_radius() -> Option<ExactNum> {
    let e = EXPONENT_MIN.checked_add(1)?;
    ExactNum::from_mag_parts(TOP, e, 64).ok()
}

/// `(m - r, m + r)` rounded outward, or `None` when the interval is
/// unbounded in range (the dist.rs endpoint form).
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
        let neg = ExactNum::from(0i64).sub_w(&rn, p, RoundingMode::Up);
        Ok(Some((
            neg.add_w(m, p, RoundingMode::Down),
            rn.add_w(m, p, RoundingMode::Up),
        )))
    }
}

/// The ball enclosing `[l, h]` (the dist.rs interval form).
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
    let mid = ExactNum::from(1i64)
        .mul_w(l, wide, MID_RM)
        .add_w(h, wide, MID_RM)
        .ldexp_w(-1, prec, MID_RM);
    if mid.is_nan() || mid.is_inf() {
        return Ball::all_reals(prec);
    }
    let above = ExactNum::from(1i64).mul_w(&h.sub_full_prec(&mid), 64, RoundingMode::Up);
    let below = ExactNum::from(1i64).mul_w(&mid.sub_full_prec(l), 64, RoundingMode::Up);
    if above.is_nan() || below.is_nan() {
        return Err(resource(op, "radius"));
    }
    let rad = Mag::from_exact_num(&above).max(Mag::from_exact_num(&below));
    Ball::from_mid_rad_w(mid, rad, prec)
}

/// The hull of two balls: `[min lo, max hi]` through outward
/// endpoints; an unbounded end is the all-reals ball.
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

/// An exact difference of knots; a difference that leaves the range
/// is `Resource`, never a rounded coefficient.
fn exact_diff(op: &'static str, a: &ExactNum, b: &ExactNum) -> BoundResult<ExactNum> {
    let d = a.sub_full_prec(b);
    if d.is_nan() || d.is_inf() || d.inexact() {
        Err(resource(op, "knot difference is not exact"))
    } else {
        Ok(d)
    }
}

fn exact_ball_of(v: &ExactNum, wp: Precision) -> BoundResult<Ball> {
    Ball::exact(num_value(v), wp)
}

/// Knot spacings and value slopes: `at(op, &h, i)? = at(op, xs, i + 1)? - at(op, xs, i)?` exact,
/// `at(op, &delta, i)? = (at(op, ys, i + 1)? - at(op, ys, i)?) / at(op, &h, i)?` enclosed.
fn spacings(
    op: &'static str,
    xs: &[ExactNum],
    ys: &[Ball],
    wp: Precision,
) -> BoundResult<(Vec<ExactNum>, Vec<Ball>)> {
    let n = xs.len();
    let mut h: Vec<ExactNum> = Vec::with_capacity(minus(op, n, 1)?);
    let mut delta: Vec<Ball> = Vec::with_capacity(minus(op, n, 1)?);
    for i in 0..minus(op, n, 1)? {
        let hi = exact_diff(op, at(op, xs, plus(op, i, 1)?)?, at(op, xs, i)?)?;
        let dy = ball_again(at(op, ys, plus(op, i, 1)?)?)?.sub(at(op, ys, i)?, wp)?;
        delta.push(dy.div(&exact_ball_of(&hi, wp)?, wp)?);
        h.push(hi);
    }
    Ok((h, delta))
}

/// Second-derivative balls of the spline, by the same Thomas
/// elimination with folded boundary relations as the exact kernel,
/// composed from ball operations. The data is already validated.
fn spline_second_derivatives(
    op: &'static str,
    xs: &[ExactNum],
    ys: &[Ball],
    boundary: BallSplineBoundary<'_>,
    wp: Precision,
) -> BoundResult<Vec<Ball>> {
    let n = xs.len();
    if matches!(boundary, BallSplineBoundary::NotAKnot) && n < 4 {
        return Err(invalid(op, "not-a-knot needs at least four points"));
    }
    let (h, delta) = spacings(op, xs, ys, wp)?;
    if n == 2 {
        return Ok(match boundary {
            BallSplineBoundary::Natural | BallSplineBoundary::NotAKnot => {
                vec![exact_int(0, wp)?, exact_int(0, wp)?]
            }
            BallSplineBoundary::Clamped { left, right } => {
                let hb = exact_ball_of(at(op, &h, 0)?, wp)?;
                let m0 = ball_again(at(op, &delta, 0)?)?
                    .mul(&exact_int(6, wp)?, wp)?
                    .sub(&ball_again(left)?.mul(&exact_int(4, wp)?, wp)?, wp)?
                    .sub(&ball_again(right)?.mul(&exact_int(2, wp)?, wp)?, wp)?
                    .div(&hb, wp)?;
                let m1 = ball_again(right)?
                    .mul(&exact_int(4, wp)?, wp)?
                    .sub(
                        &ball_again(at(op, &delta, 0)?)?.mul(&exact_int(6, wp)?, wp)?,
                        wp,
                    )?
                    .add(&ball_again(left)?.mul(&exact_int(2, wp)?, wp)?, wp)?
                    .div(&hb, wp)?;
                vec![m0, m1]
            }
        });
    }
    let half = exact_int(1, wp)?.div(&exact_int(2, wp)?, wp)?;
    let (alpha_l, beta_l, gamma_l, alpha_r, beta_r, gamma_r) = match boundary {
        BallSplineBoundary::Natural => (
            exact_int(0, wp)?,
            exact_int(0, wp)?,
            exact_int(0, wp)?,
            exact_int(0, wp)?,
            exact_int(0, wp)?,
            exact_int(0, wp)?,
        ),
        BallSplineBoundary::Clamped { left, right } => (
            exact_int(0, wp)?.sub(&half, wp)?,
            exact_int(0, wp)?,
            ball_again(at(op, &delta, 0)?)?
                .sub(left, wp)?
                .mul(&exact_int(3, wp)?, wp)?
                .div(&exact_ball_of(at(op, &h, 0)?, wp)?, wp)?,
            exact_int(0, wp)?.sub(&half, wp)?,
            exact_int(0, wp)?,
            ball_again(right)?
                .sub(at(op, &delta, minus(op, n, 2)?)?, wp)?
                .mul(&exact_int(3, wp)?, wp)?
                .div(&exact_ball_of(at(op, &h, minus(op, n, 2)?)?, wp)?, wp)?,
        ),
        BallSplineBoundary::NotAKnot => {
            let ratio_l =
                exact_ball_of(at(op, &h, 0)?, wp)?.div(&exact_ball_of(at(op, &h, 1)?, wp)?, wp)?;
            let ratio_r = exact_ball_of(at(op, &h, minus(op, n, 2)?)?, wp)?
                .div(&exact_ball_of(at(op, &h, minus(op, n, 3)?)?, wp)?, wp)?;
            (
                exact_int(1, wp)?.add(&ratio_l, wp)?,
                exact_int(0, wp)?.sub(&ratio_l, wp)?,
                exact_int(0, wp)?,
                exact_int(1, wp)?.add(&ratio_r, wp)?,
                exact_int(0, wp)?.sub(&ratio_r, wp)?,
                exact_int(0, wp)?,
            )
        }
    };
    let m = minus(op, n, 2)?;
    let mut cp: Vec<Ball> = Vec::with_capacity(m);
    let mut dp: Vec<Ball> = Vec::with_capacity(m);
    for j in 0..m {
        let jp1 = plus(op, j, 1)?;
        let diag_exact =
            ExactNum::from(2i64).mul_full_prec(&at(op, &h, j)?.add_full_prec(at(op, &h, jp1)?));
        let mut bj = exact_ball_of(&diag_exact, wp)?;
        let mut cj = exact_ball_of(at(op, &h, jp1)?, wp)?;
        let mut aj = exact_ball_of(at(op, &h, j)?, wp)?;
        let mut dj = ball_again(at(op, &delta, jp1)?)?
            .sub(at(op, &delta, j)?, wp)?
            .mul(&exact_int(6, wp)?, wp)?;
        if j == 0 {
            bj = bj.add(&exact_ball_of(at(op, &h, 0)?, wp)?.mul(&alpha_l, wp)?, wp)?;
            cj = cj.add(&exact_ball_of(at(op, &h, 0)?, wp)?.mul(&beta_l, wp)?, wp)?;
            dj = dj.sub(&exact_ball_of(at(op, &h, 0)?, wp)?.mul(&gamma_l, wp)?, wp)?;
        }
        if j == minus(op, m, 1)? {
            bj = bj.add(&exact_ball_of(at(op, &h, jp1)?, wp)?.mul(&alpha_r, wp)?, wp)?;
            aj = aj.add(&exact_ball_of(at(op, &h, jp1)?, wp)?.mul(&beta_r, wp)?, wp)?;
            dj = dj.sub(&exact_ball_of(at(op, &h, jp1)?, wp)?.mul(&gamma_r, wp)?, wp)?;
        }
        let denom = if j == 0 {
            bj
        } else {
            bj.sub(
                &ball_again(&aj)?.mul(at(op, &cp, minus(op, j, 1)?)?, wp)?,
                wp,
            )?
        };
        cp.push(if jp1 < m {
            cj.div(&denom, wp)?
        } else {
            exact_int(0, wp)?
        });
        dp.push(if j == 0 {
            dj.div(&denom, wp)?
        } else {
            dj.sub(&aj.mul(at(op, &dp, minus(op, j, 1)?)?, wp)?, wp)?
                .div(&denom, wp)?
        });
    }
    let mut second: Vec<Ball> = Vec::with_capacity(n);
    for _ in 0..n {
        second.push(exact_int(0, wp)?);
    }
    *at_mut(op, &mut second, minus(op, n, 2)?)? =
        core::mem::replace(at_mut(op, &mut dp, minus(op, m, 1)?)?, exact_int(0, wp)?);
    for j in (0..minus(op, m, 1)?).rev() {
        let value = ball_again(at(op, &dp, j)?)?.sub(
            &ball_again(at(op, &cp, j)?)?.mul(at(op, &second, plus(op, j, 2)?)?, wp)?,
            wp,
        )?;
        *at_mut(op, &mut second, plus(op, j, 1)?)? = value;
    }
    let m0 = ball_again(&alpha_l)?
        .mul(at(op, &second, 1)?, wp)?
        .add(&ball_again(&beta_l)?.mul(at(op, &second, 2)?, wp)?, wp)?
        .add(&gamma_l, wp)?;
    let mn = ball_again(&alpha_r)?
        .mul(at(op, &second, minus(op, n, 2)?)?, wp)?
        .add(
            &ball_again(&beta_r)?.mul(at(op, &second, minus(op, n, 3)?)?, wp)?,
            wp,
        )?
        .add(&gamma_r, wp)?;
    *at_mut(op, &mut second, 0)? = m0;
    *at_mut(op, &mut second, minus(op, n, 1)?)? = mn;
    Ok(second)
}

/// The segments the ball `x` reaches, each with `x` clipped to that
/// segment (the end segments are open on the outside, which is the
/// extrapolation default). `None` when `x` is unbounded.
fn segment_pieces(
    op: &'static str,
    xs: &[ExactNum],
    x: &Ball,
    wp: Precision,
) -> BoundResult<Option<Vec<(usize, Ball)>>> {
    let Some((lo, hi)) = endpoints(op, x, wp)? else {
        return Ok(None);
    };
    let n = xs.len();
    let mut pieces: Vec<(usize, Ball)> = Vec::new();
    for i in 0..minus(op, n, 1)? {
        let mut l = num_value(&lo);
        let mut h = num_value(&hi);
        if i > 0 && cmp(&l, at(op, xs, i)?) == Some(Ordering::Less) {
            l = num_value(at(op, xs, i)?);
        }
        if plus(op, i, 2)? < n && cmp(&h, at(op, xs, plus(op, i, 1)?)?) == Some(Ordering::Greater) {
            h = num_value(at(op, xs, plus(op, i, 1)?)?);
        }
        if cmp(&l, &h) != Some(Ordering::Greater) {
            pieces.push((i, interval_ball(op, &l, &h, wp)?));
        }
    }
    Ok(Some(pieces))
}

/// The spline value (or derivative) enclosure over the segments
/// `x` reaches, hulled. The data is already validated.
fn spline_form(
    op: &'static str,
    xs: &[ExactNum],
    ys: &[Ball],
    boundary: BallSplineBoundary<'_>,
    x: &Ball,
    prec: Precision,
    derivative: bool,
) -> BoundResult<Ball> {
    let wp = work_prec(prec);
    let second = spline_second_derivatives(op, xs, ys, boundary, wp)?;
    let (h, delta) = spacings(op, xs, ys, wp)?;
    let Some(pieces) = segment_pieces(op, xs, x, wp)? else {
        return Ball::all_reals(prec);
    };
    let mut acc: Option<Ball> = None;
    for (i, piece_x) in pieces {
        let ip1 = plus(op, i, 1)?;
        let t = piece_x.sub(&exact_ball_of(at(op, xs, i)?, wp)?, wp)?;
        let slope = ball_again(at(op, &delta, i)?)?.sub(
            &exact_ball_of(at(op, &h, i)?, wp)?
                .mul(
                    &ball_again(at(op, &second, i)?)?
                        .mul(&exact_int(2, wp)?, wp)?
                        .add(at(op, &second, ip1)?, wp)?,
                    wp,
                )?
                .div(&exact_int(6, wp)?, wp)?,
            wp,
        )?;
        let dm = ball_again(at(op, &second, ip1)?)?.sub(at(op, &second, i)?, wp)?;
        let value = if derivative {
            let inner = ball_again(at(op, &second, i)?)?.add(
                &ball_again(&t)?.mul(
                    &dm.div(
                        &exact_ball_of(at(op, &h, i)?, wp)?.mul(&exact_int(2, wp)?, wp)?,
                        wp,
                    )?,
                    wp,
                )?,
                wp,
            )?;
            slope.add(&t.mul(&inner, wp)?, wp)?
        } else {
            let cubic = dm.div(
                &exact_ball_of(at(op, &h, i)?, wp)?.mul(&exact_int(6, wp)?, wp)?,
                wp,
            )?;
            let quad = ball_again(at(op, &second, i)?)?
                .div(&exact_int(2, wp)?, wp)?
                .add(&ball_again(&t)?.mul(&cubic, wp)?, wp)?;
            let linear = slope.add(&ball_again(&t)?.mul(&quad, wp)?, wp)?;
            ball_again(at(op, ys, i)?)?.add(&t.mul(&linear, wp)?, wp)?
        };
        acc = Some(match acc {
            None => value,
            Some(prev) => hull_balls(op, &prev, &value, wp)?,
        });
    }
    match acc {
        Some(v) => finish(v, prec),
        None => Ball::all_reals(prec),
    }
}

/// Cubic spline interpolation enclosed at `prec`: exact knots `xs`,
/// ball values `ys`, ball point `x`, under `boundary`. Outside the
/// knot range the end cubic pieces extrapolate.
///
/// # Errors
/// `InvalidArgument` for a bad `prec` (checked first), too few
/// points, non-finite or non-increasing knots, or not-a-knot under
/// four points; `DimensionMismatch` when `xs` and `ys` lengths
/// differ; `Resource` past 4096 points. No domain restriction: both
/// policies agree, and an all-reals `x` answers all reals.
pub fn cubic_spline_eval(
    xs: &[ExactNum],
    ys: &[Ball],
    boundary: BallSplineBoundary<'_>,
    x: &Ball,
    prec: Precision,
    policy: &DomainPolicy,
) -> BoundResult<Ball> {
    let op = "interp::cubic_spline_eval";
    check_prec(op, prec)?;
    let _ = policy;
    validate(op, xs, ys, 2, MAX_INTERP_N)?;
    spline_form(op, xs, ys, boundary, x, prec, false)
}

/// First derivative of the cubic spline of [`cubic_spline_eval`],
/// enclosed at `prec` under the same contract.
///
/// # Errors
/// As [`cubic_spline_eval`].
pub fn cubic_spline_derivative(
    xs: &[ExactNum],
    ys: &[Ball],
    boundary: BallSplineBoundary<'_>,
    x: &Ball,
    prec: Precision,
    policy: &DomainPolicy,
) -> BoundResult<Ball> {
    let op = "interp::cubic_spline_derivative";
    check_prec(op, prec)?;
    let _ = policy;
    validate(op, xs, ys, 2, MAX_INTERP_N)?;
    spline_form(op, xs, ys, boundary, x, prec, true)
}

/// Lagrange interpolation enclosed at `prec`: the interpolating
/// polynomial through exact knots `xs` and ball values `ys`, at
/// ball point `x`, by Newton divided differences (the same
/// polynomial as the exact kernel's barycentric form, with no
/// division by `x - at(op, xs, j)?`). One point is the constant `at(op, ys, 0)?`.
///
/// # Errors
/// `InvalidArgument` for a bad `prec` (checked first), no points,
/// or non-finite / non-increasing knots; `DimensionMismatch` when
/// lengths differ; `Resource` past 1024 points. No domain
/// restriction: both policies agree, and an all-reals `x` answers
/// all reals past one point.
pub fn lagrange_eval(
    xs: &[ExactNum],
    ys: &[Ball],
    x: &Ball,
    prec: Precision,
    policy: &DomainPolicy,
) -> BoundResult<Ball> {
    let op = "interp::lagrange_eval";
    check_prec(op, prec)?;
    let _ = policy;
    let n = validate(op, xs, ys, 1, MAX_LAGRANGE_N)?;
    let wp = work_prec(prec);
    if n == 1 {
        return finish(ball_again(at(op, ys, 0)?)?, prec);
    }
    if !x.is_informative() {
        return Ball::all_reals(prec);
    }
    if x.is_exact() {
        for (k, knot) in xs.iter().enumerate() {
            if cmp(x.mid(), knot) == Some(Ordering::Equal) {
                return finish(ball_again(at(op, ys, k)?)?, prec);
            }
        }
    }
    let mut coef: Vec<Ball> = Vec::with_capacity(n);
    for y in ys {
        coef.push(ball_again(y)?);
    }
    for j in 1..n {
        for i in (j..n).rev() {
            let denom = exact_diff(op, at(op, xs, i)?, at(op, xs, minus(op, i, j)?)?)?;
            let value = ball_again(at(op, &coef, i)?)?
                .sub(at(op, &coef, minus(op, i, 1)?)?, wp)?
                .div(&exact_ball_of(&denom, wp)?, wp)?;
            *at_mut(op, &mut coef, i)? = value;
        }
    }
    let mut acc = core::mem::replace(at_mut(op, &mut coef, minus(op, n, 1)?)?, exact_int(0, wp)?);
    for i in (0..minus(op, n, 1)?).rev() {
        let t = ball_again(x)?.sub(&exact_ball_of(at(op, xs, i)?, wp)?, wp)?;
        acc = acc.mul(&t, wp)?.add(at(op, &coef, i)?, wp)?;
    }
    finish(acc, prec)
}

/// Piecewise linear interpolation enclosed at `prec`: exact knots
/// `xs`, ball values `ys`, ball point `x`. Outside the knot range
/// the end segments extrapolate; a ball `x` straddling knots is
/// clipped per segment and hulled, as the spline.
///
/// # Errors
/// `InvalidArgument` for a bad `prec` (checked first), too few
/// points, or non-finite / non-increasing knots;
/// `DimensionMismatch` when lengths differ; `Resource` past 4096
/// points. No domain restriction: both policies agree, and an
/// all-reals `x` answers all reals.
pub fn linear_interp(
    xs: &[ExactNum],
    ys: &[Ball],
    x: &Ball,
    prec: Precision,
    policy: &DomainPolicy,
) -> BoundResult<Ball> {
    let op = "interp::linear_interp";
    check_prec(op, prec)?;
    let _ = policy;
    validate(op, xs, ys, 2, MAX_INTERP_N)?;
    let wp = work_prec(prec);
    let Some(pieces) = segment_pieces(op, xs, x, wp)? else {
        return Ball::all_reals(prec);
    };
    let mut acc: Option<Ball> = None;
    for (i, piece_x) in pieces {
        let ip1 = plus(op, i, 1)?;
        let hi = exact_diff(op, at(op, xs, ip1)?, at(op, xs, i)?)?;
        let frac = piece_x
            .sub(&exact_ball_of(at(op, xs, i)?, wp)?, wp)?
            .div(&exact_ball_of(&hi, wp)?, wp)?;
        let value = ball_again(at(op, ys, i)?)?.add(
            &frac.mul(&ball_again(at(op, ys, ip1)?)?.sub(at(op, ys, i)?, wp)?, wp)?,
            wp,
        )?;
        acc = Some(match acc {
            None => value,
            Some(prev) => hull_balls(op, &prev, &value, wp)?,
        });
    }
    match acc {
        Some(v) => finish(v, prec),
        None => Ball::all_reals(prec),
    }
}

/// Nearest-neighbour interpolation enclosed at `prec`: the hull of
/// `at(op, ys, i)?` over every knot whose nearest-cell the ball `x` reaches
/// (a tie at a midpoint answers the lower index, as the exact
/// kernel; an exact `x` answers its single nearest value).
/// Outside the knot range the answer clamps to the end values.
///
/// # Errors
/// `InvalidArgument` for a bad `prec` (checked first), too few
/// points, or non-finite / non-increasing knots;
/// `DimensionMismatch` when lengths differ; `Resource` past 4096
/// points. No domain restriction: both policies agree, and an
/// all-reals `x` answers the hull of every `ys` ball.
pub fn nearest_interp(
    xs: &[ExactNum],
    ys: &[Ball],
    x: &Ball,
    prec: Precision,
    policy: &DomainPolicy,
) -> BoundResult<Ball> {
    let op = "interp::nearest_interp";
    check_prec(op, prec)?;
    let _ = policy;
    let n = validate(op, xs, ys, 2, MAX_INTERP_N)?;
    let wp = work_prec(prec);
    if x.is_exact() {
        let mut best = 0usize;
        let mut best_dist = exact_diff(op, x.mid(), at(op, xs, 0)?)?;
        if best_dist.is_negative() {
            best_dist = best_dist.neg_ref();
        }
        for (k, knot) in xs.iter().enumerate().skip(1) {
            let mut dist = exact_diff(op, x.mid(), knot)?;
            if dist.is_negative() {
                dist = dist.neg_ref();
            }
            if cmp(&dist, &best_dist) == Some(Ordering::Less) {
                best = k;
                best_dist = dist;
            }
        }
        return finish(ball_again(at(op, ys, best)?)?, prec);
    }
    let Some((lo, hi)) = endpoints(op, x, wp)? else {
        let mut acc = ball_again(at(op, ys, 0)?)?;
        for y in ys.iter().skip(1) {
            acc = hull_balls(op, &acc, y, wp)?;
        }
        return finish(acc, prec);
    };
    // Cell i is [mid(at(op, xs, i-1)?, at(op, xs, i)?), mid(at(op, xs, i)?, at(op, xs, i+1)?)], tested
    // doubled so no midpoint is ever rounded: 2 hi >= at(op, xs, i-1)? + at(op, xs, i)?
    // and 2 lo <= at(op, xs, i)? + at(op, xs, i+1)?, exact at full precision.
    let two_hi = ExactNum::from(2i64).mul_full_prec(&hi);
    let two_lo = ExactNum::from(2i64).mul_full_prec(&lo);
    let mut acc: Option<Ball> = None;
    for i in 0..n {
        let reaches_lo = i == 0
            || cmp(
                &two_hi,
                &at(op, xs, minus(op, i, 1)?)?.add_full_prec(at(op, xs, i)?),
            ) != Some(Ordering::Less);
        let reaches_hi = plus(op, i, 1)? == n
            || cmp(
                &two_lo,
                &at(op, xs, i)?.add_full_prec(at(op, xs, plus(op, i, 1)?)?),
            ) != Some(Ordering::Greater);
        if reaches_lo && reaches_hi {
            acc = Some(match acc {
                None => ball_again(at(op, ys, i)?)?,
                Some(prev) => hull_balls(op, &prev, at(op, ys, i)?, wp)?,
            });
        }
    }
    match acc {
        Some(v) => finish(v, prec),
        None => Ball::all_reals(prec),
    }
}
