//! Spline and general interpolation (survey family
//! `interpolation-approximation`, rows R230/C197 in the first place):
//! cubic splines with natural, clamped and not-a-knot boundary
//! conditions, barycentric Lagrange interpolation, and piecewise
//! linear / nearest-neighbour interpolation, as free functions on
//! [`ExactNum`] slices in the shape of `chebyshev.rs`
//! (`clenshaw(coeffs, x, p, rm)`).
//!
//! Data contract, the same for every entry point: `xs` and `ys` have
//! the same length, every `xs`/`ys` entry and the evaluation point
//! `x` are finite, and `xs` is strictly increasing. A NaN input keeps
//! its error tag (the first NaN in `xs`, then `ys`, then the boundary
//! slopes, then `x`); an infinite input, a length mismatch, too few
//! points, or a non-increasing `xs` is `NaN(InvalidArgument)`. Past
//! the caps ([`MAX_INTERP_N`] points, [`MAX_LAGRANGE_N`] for the
//! quadratic barycentric weights) the result is
//! `NaN(MemoryAllocation)`, a resource refusal, never a wrong value.
//!
//! Extrapolation defaults, documented because libraries differ: the
//! cubic spline extrapolates its end cubic pieces, linear
//! interpolation extrapolates its end segments, Lagrange evaluates
//! the interpolating polynomial everywhere, and nearest-neighbour
//! clamps to the end values. A nearest-neighbour tie at a midpoint
//! answers the lower index. Evaluation exactly at a knot answers
//! that knot's `ys` value (rounded once), for every method.
//!
//! Accuracy is working-precision: the tridiagonal solve, the
//! barycentric weights and the evaluation forms are computed at
//! `p + 128` bits and rounded once to the word width at or above `p`
//! under `rm`; 32 lost bits against the largest intermediate
//! magnitude, no correct-rounding claim. Ill-conditioned data (nearly
//! coincident knots, high-degree equispaced Lagrange) loses more
//! against the result, as with every interpolation formula; the
//! claim is against the intermediates the formula actually forms.
//!
//! Deferred from the family rows, named so the gap is not silent:
//! Pade approximants (R188, C208), minimax / least-squares
//! approximation (C208) and numerical differentiation with
//! Richardson extrapolation / automatic differentiation (C198,
//! R346, W14) are separate kernels, not interpolation of tabulated
//! data, and are not approximated here. Chebyshev interpolation
//! already lives in `chebyshev.rs`. There are no `expr!` leaves: the
//! arguments are data slices, not scalar expressions (the Wigner
//! precedent).

use alloc::vec::Vec;

use crate::defs::Error;
use crate::defs::RoundingMode;
use crate::defs::WORD_BIT_SIZE;
use crate::ExactNum;

/// Guard bits over the caller's precision for the solves and forms.
const GUARD_BITS: usize = 128;

/// Largest point count the spline / linear / nearest forms build.
const MAX_INTERP_N: usize = 4096;

/// Largest point count the quadratic barycentric weights build.
const MAX_LAGRANGE_N: usize = 1024;

/// Boundary condition of [`cubic_spline_eval`] and
/// [`cubic_spline_derivative`].
#[derive(Clone, Copy, Debug)]
pub enum SplineBoundary<'a> {
    /// Second derivative zero at both ends (`M_0 = M_{n-1} = 0`).
    Natural,
    /// First derivative fixed at both ends: `left` is `S'(xs[0])`,
    /// `right` is `S'(xs[n - 1])`.
    Clamped {
        /// The derivative at the first knot.
        left: &'a ExactNum,
        /// The derivative at the last knot.
        right: &'a ExactNum,
    },
    /// Third derivative continuous at the second and the
    /// second-to-last knot, so the first two (and last two) pieces
    /// are one cubic. Needs at least four points.
    NotAKnot,
}

fn nan(err: Error) -> ExactNum {
    ExactNum::nan(Some(err))
}

fn zero_at(p: usize) -> ExactNum {
    ExactNum::from_u8_body(0, p)
}

fn one_at(p: usize) -> ExactNum {
    ExactNum::from_u8_body(1, p)
}

fn int_at(v: u8, p: usize) -> ExactNum {
    ExactNum::from_u8_body(v, p)
}

/// One value rounded once to the word width at or above `p` under `rm`.
fn finish(mut y: ExactNum, p: usize, rm: RoundingMode) -> ExactNum {
    let w = WORD_BIT_SIZE.max(1);
    let _ = y.set_precision_body(p.div_ceil(w).saturating_mul(w), rm);
    y
}

/// The shared data contract. `Ok(n)` is the point count; `Err` is the
/// NaN value to return.
fn validate(xs: &[ExactNum], ys: &[ExactNum], min_n: usize, cap: usize) -> Result<usize, ExactNum> {
    if xs.len() != ys.len() {
        return Err(nan(Error::InvalidArgument));
    }
    if xs.len() < min_n {
        return Err(nan(Error::InvalidArgument));
    }
    if xs.len() > cap {
        return Err(nan(Error::MemoryAllocation));
    }
    for v in xs.iter().chain(ys.iter()) {
        if v.is_nan() {
            return Err(nan(v.err().unwrap_or(Error::InvalidArgument)));
        }
        if v.is_inf() {
            return Err(nan(Error::InvalidArgument));
        }
    }
    for pair in xs.windows(2) {
        if pair[0].compare(&pair[1]) != Some(-1) {
            return Err(nan(Error::InvalidArgument));
        }
    }
    Ok(xs.len())
}

/// The evaluation-point contract: a NaN `x` keeps its tag, an
/// infinite `x` is `InvalidArgument`.
fn validate_x(x: &ExactNum) -> Result<(), ExactNum> {
    if x.is_nan() {
        return Err(nan(x.err().unwrap_or(Error::InvalidArgument)));
    }
    if x.is_inf() {
        return Err(nan(Error::InvalidArgument));
    }
    Ok(())
}

/// The index of the knot `x` sits exactly on, if any.
fn knot_index(xs: &[ExactNum], x: &ExactNum) -> Option<usize> {
    let mut lo = 0usize;
    let mut hi = xs.len();
    while lo < hi {
        let mid = lo + (hi - lo) / 2;
        match xs[mid].compare(x) {
            Some(-1) => lo = mid + 1,
            Some(1) => hi = mid,
            _ => return Some(mid),
        }
    }
    None
}

/// The segment `i` (between `xs[i]` and `xs[i + 1]`) holding `x`,
/// clamped to the end segments outside the knot range, which is
/// what makes the end pieces extrapolate. Needs at least two knots.
fn segment(xs: &[ExactNum], x: &ExactNum) -> usize {
    let last = xs.len() - 2;
    if x.compare(&xs[0]) != Some(1) {
        return 0;
    }
    if x.compare(&xs[xs.len() - 1]) != Some(-1) {
        return last;
    }
    let mut lo = 0usize;
    let mut hi = last;
    while lo < hi {
        let mid = lo + (hi - lo).div_ceil(2);
        if xs[mid].compare(x) == Some(1) {
            hi = mid - 1;
        } else {
            lo = mid;
        }
    }
    lo
}

fn add(a: &ExactNum, b: &ExactNum, wp: usize) -> ExactNum {
    ExactNum::add_ref_body(a, b, wp, RoundingMode::None)
}

fn sub(a: &ExactNum, b: &ExactNum, wp: usize) -> ExactNum {
    ExactNum::sub_ref_body(a, b, wp, RoundingMode::None)
}

fn mul(a: &ExactNum, b: &ExactNum, wp: usize) -> ExactNum {
    ExactNum::mul_ref_body(a, b, wp, RoundingMode::None)
}

fn div(a: &ExactNum, b: &ExactNum, wp: usize) -> ExactNum {
    ExactNum::div_ref_body(a, b, wp, RoundingMode::None)
}

fn scale(v: &ExactNum, k: u8, wp: usize) -> ExactNum {
    mul(v, &int_at(k, wp), wp)
}

/// The boundary slopes' contract, as [`validate_x`].
fn validate_boundary(boundary: SplineBoundary<'_>) -> Result<(), ExactNum> {
    if let SplineBoundary::Clamped { left, right } = boundary {
        validate_x(left)?;
        validate_x(right)?;
    }
    Ok(())
}

/// Second derivatives `M_i = S''(xs[i])` of the cubic spline through
/// `(xs, ys)` under `boundary`, at working width `wp`. The data is
/// already validated; `NotAKnot` with fewer than four points is the
/// one refusal left. The interior rows
/// `h[i-1] M[i-1] + 2 (h[i-1] + h[i]) M[i] + h[i] M[i+1] =
/// 6 (delta[i] - delta[i-1])` are solved by the Thomas algorithm
/// after each boundary condition is folded into the first / last
/// row as an affine relation `M_0 = alpha M_1 + beta M_2 + gamma`
/// (and its mirror), so no row ever reaches past its neighbours:
/// natural is `alpha = beta = gamma = 0`, clamped is
/// `alpha = -1/2`, `gamma = 3 (delta[0] - left) / h[0]`, not-a-knot
/// is `alpha = 1 + h[0] / h[1]`, `beta = -h[0] / h[1]`.
fn spline_second_derivatives(
    xs: &[ExactNum],
    ys: &[ExactNum],
    boundary: SplineBoundary<'_>,
    wp: usize,
) -> Result<Vec<ExactNum>, ExactNum> {
    let n = xs.len();
    if matches!(boundary, SplineBoundary::NotAKnot) && n < 4 {
        return Err(nan(Error::InvalidArgument));
    }
    let mut h: Vec<ExactNum> = Vec::with_capacity(n - 1);
    let mut delta: Vec<ExactNum> = Vec::with_capacity(n - 1);
    for i in 0..n - 1 {
        let hi = sub(&xs[i + 1], &xs[i], wp);
        delta.push(div(&sub(&ys[i + 1], &ys[i], wp), &hi, wp));
        h.push(hi);
    }
    if n == 2 {
        return Ok(match boundary {
            SplineBoundary::Natural | SplineBoundary::NotAKnot => {
                alloc::vec![zero_at(wp), zero_at(wp)]
            }
            SplineBoundary::Clamped { left, right } => {
                // The two clamped rows solved directly:
                // M_0 = (6 delta - 4 left - 2 right) / h,
                // M_1 = (-6 delta + 2 left + 4 right) / h.
                let m0 = div(
                    &sub(
                        &sub(&scale(&delta[0], 6, wp), &scale(left, 4, wp), wp),
                        &scale(right, 2, wp),
                        wp,
                    ),
                    &h[0],
                    wp,
                );
                let m1 = div(
                    &add(
                        &sub(&scale(right, 4, wp), &scale(&delta[0], 6, wp), wp),
                        &scale(left, 2, wp),
                        wp,
                    ),
                    &h[0],
                    wp,
                );
                alloc::vec![m0, m1]
            }
        });
    }
    let half = div(&one_at(wp), &int_at(2, wp), wp);
    let (alpha_l, beta_l, gamma_l, alpha_r, beta_r, gamma_r) = match boundary {
        SplineBoundary::Natural => (
            zero_at(wp),
            zero_at(wp),
            zero_at(wp),
            zero_at(wp),
            zero_at(wp),
            zero_at(wp),
        ),
        SplineBoundary::Clamped { left, right } => (
            half.neg_ref(),
            zero_at(wp),
            div(&scale(&sub(&delta[0], left, wp), 3, wp), &h[0], wp),
            half.neg_ref(),
            zero_at(wp),
            div(&scale(&sub(right, &delta[n - 2], wp), 3, wp), &h[n - 2], wp),
        ),
        SplineBoundary::NotAKnot => {
            let ratio_l = div(&h[0], &h[1], wp);
            let ratio_r = div(&h[n - 2], &h[n - 3], wp);
            (
                add(&one_at(wp), &ratio_l, wp),
                ratio_l.neg_ref(),
                zero_at(wp),
                add(&one_at(wp), &ratio_r, wp),
                ratio_r.neg_ref(),
                zero_at(wp),
            )
        }
    };
    // Thomas elimination over the interior unknowns M_1..M_{n-2}.
    let m = n - 2;
    let mut cp: Vec<ExactNum> = Vec::with_capacity(m);
    let mut dp: Vec<ExactNum> = Vec::with_capacity(m);
    for j in 0..m {
        let mut bj = scale(&add(&h[j], &h[j + 1], wp), 2, wp);
        let mut cj = add(&h[j + 1], &zero_at(wp), wp);
        let mut dj = scale(&sub(&delta[j + 1], &delta[j], wp), 6, wp);
        let mut aj = add(&h[j], &zero_at(wp), wp);
        if j == 0 {
            bj = add(&bj, &mul(&h[0], &alpha_l, wp), wp);
            cj = add(&cj, &mul(&h[0], &beta_l, wp), wp);
            dj = sub(&dj, &mul(&h[0], &gamma_l, wp), wp);
        }
        if j == m - 1 {
            bj = add(&bj, &mul(&h[j + 1], &alpha_r, wp), wp);
            aj = add(&aj, &mul(&h[j + 1], &beta_r, wp), wp);
            dj = sub(&dj, &mul(&h[j + 1], &gamma_r, wp), wp);
        }
        let denom = if j == 0 { bj } else { sub(&bj, &mul(&aj, &cp[j - 1], wp), wp) };
        cp.push(if j + 1 < m { div(&cj, &denom, wp) } else { zero_at(wp) });
        dp.push(if j == 0 {
            div(&dj, &denom, wp)
        } else {
            div(&sub(&dj, &mul(&aj, &dp[j - 1], wp), wp), &denom, wp)
        });
    }
    let mut second: Vec<ExactNum> = Vec::with_capacity(n);
    for _ in 0..n {
        second.push(zero_at(wp));
    }
    second[n - 2] = core::mem::replace(&mut dp[m - 1], zero_at(wp));
    for j in (0..m - 1).rev() {
        let value = sub(&dp[j], &mul(&cp[j], &second[j + 2], wp), wp);
        second[j + 1] = value;
    }
    // The end values from the affine boundary relations. At n = 3
    // the beta terms read a placeholder zero, and beta is zero
    // there (not-a-knot needs n >= 4), so the product is exact.
    let m0 = add(
        &add(
            &mul(&alpha_l, &second[1], wp),
            &mul(&beta_l, &second[2], wp),
            wp,
        ),
        &gamma_l,
        wp,
    );
    let mn = add(
        &add(
            &mul(&alpha_r, &second[n - 2], wp),
            &mul(&beta_r, &second[n - 3], wp),
            wp,
        ),
        &gamma_r,
        wp,
    );
    second[0] = m0;
    second[n - 1] = mn;
    Ok(second)
}

/// The spline value (or, with `derivative`, its first derivative)
/// at `x`, before the precision door: the segment form
/// `S = ys[i] + t (b + t (M_i / 2 + t (M[i+1] - M_i) / (6 h)))`
/// with `t = x - xs[i]` and `b = delta[i] - h (2 M_i + M[i+1]) / 6`,
/// and `S' = b + t (M_i + t (M[i+1] - M_i) / (2 h))`.
fn spline_form(
    xs: &[ExactNum],
    ys: &[ExactNum],
    boundary: SplineBoundary<'_>,
    x: &ExactNum,
    p: usize,
    rm: RoundingMode,
    derivative: bool,
) -> ExactNum {
    match validate(xs, ys, 2, MAX_INTERP_N) {
        Ok(_) => {}
        Err(v) => return v,
    };
    if let Err(v) = validate_boundary(boundary) {
        return v;
    }
    if let Err(v) = validate_x(x) {
        return v;
    }
    if !derivative {
        if let Some(k) = knot_index(xs, x) {
            return finish(ExactNum::add_ref_body(&ys[k], &zero_at(p), p, rm), p, rm);
        }
    }
    let wp = p.saturating_add(GUARD_BITS);
    let second = match spline_second_derivatives(xs, ys, boundary, wp) {
        Ok(v) => v,
        Err(v) => return v,
    };
    let i = segment(xs, x);
    let hi = sub(&xs[i + 1], &xs[i], wp);
    let delta_i = div(&sub(&ys[i + 1], &ys[i], wp), &hi, wp);
    let t = sub(x, &xs[i], wp);
    let slope = sub(
        &delta_i,
        &div(
            &mul(&hi, &add(&scale(&second[i], 2, wp), &second[i + 1], wp), wp),
            &int_at(6, wp),
            wp,
        ),
        wp,
    );
    let dm = sub(&second[i + 1], &second[i], wp);
    if derivative {
        let inner = add(
            &second[i],
            &mul(&t, &div(&dm, &scale(&hi, 2, wp), wp), wp),
            wp,
        );
        finish(add(&slope, &mul(&t, &inner, wp), wp), p, rm)
    } else {
        let cubic = div(&dm, &scale(&hi, 6, wp), wp);
        let quad = add(
            &div(&second[i], &int_at(2, wp), wp),
            &mul(&t, &cubic, wp),
            wp,
        );
        let linear = add(&slope, &mul(&t, &quad, wp), wp);
        finish(add(&ys[i], &mul(&t, &linear, wp), wp), p, rm)
    }
}

/// Cubic spline interpolation: the piecewise cubic through
/// `(xs[i], ys[i])` with continuous first and second derivatives,
/// under `boundary`, evaluated at `x`. Outside the knot range the
/// end cubic pieces extrapolate. At a knot the answer is that
/// knot's `ys` value. `NotAKnot` needs at least four points;
/// `Natural` with two points is the straight line and `Clamped`
/// with two points is the Hermite cubic of the two slopes.
///
/// # Precision
///
/// - Algorithm: second derivatives from the tridiagonal system
///   (Thomas elimination, boundary conditions folded into the end
///   rows) at `p + 128` bits, then the segment Horner form.
/// - Bound: working precision, 32 lost bits against the largest
///   intermediate magnitude; no correct-rounding claim.
/// - MPFR oracle: no (independent exact-rational golds; GNU MPFR
///   has no spline interpolation).
///
/// Accuracy: working-precision, 32 bits
pub fn cubic_spline_eval(
    xs: &[ExactNum],
    ys: &[ExactNum],
    boundary: SplineBoundary<'_>,
    x: &ExactNum,
    p: usize,
    rm: RoundingMode,
) -> ExactNum {
    if !crate::defs::precision_in_range(p) {
        return crate::defs::Refuse::refused();
    }
    spline_form(xs, ys, boundary, x, p, rm, false)
}

/// First derivative of the cubic spline of [`cubic_spline_eval`]
/// at `x`, under the same data contract and extrapolation default.
/// At an interior knot the derivative is the common value of the
/// two meeting pieces; at the end knots a `Clamped` spline answers
/// its clamped slope.
///
/// # Precision
///
/// - Algorithm: the same tridiagonal second-derivative solve at
///   `p + 128` bits, then the derivative segment form.
/// - Bound: working precision, 32 lost bits against the largest
///   intermediate magnitude; no correct-rounding claim.
/// - MPFR oracle: no (independent exact-rational golds; GNU MPFR
///   has no spline interpolation).
///
/// Accuracy: working-precision, 32 bits
pub fn cubic_spline_derivative(
    xs: &[ExactNum],
    ys: &[ExactNum],
    boundary: SplineBoundary<'_>,
    x: &ExactNum,
    p: usize,
    rm: RoundingMode,
) -> ExactNum {
    if !crate::defs::precision_in_range(p) {
        return crate::defs::Refuse::refused();
    }
    spline_form(xs, ys, boundary, x, p, rm, true)
}

/// Lagrange interpolation: the unique polynomial of degree below
/// `xs.len()` through `(xs[i], ys[i])`, evaluated at `x` in
/// barycentric form. One point is the constant polynomial. At a
/// knot the answer is that knot's `ys` value. Past
/// [`MAX_LAGRANGE_N`] points, or when a barycentric weight leaves
/// the exponent range, the result is `NaN(MemoryAllocation)`.
///
/// # Precision
///
/// - Algorithm: barycentric weights `1 / prod (xs[j] - xs[k])`
///   rescaled by a common power of two, then the barycentric
///   quotient, at `p + 128` bits.
/// - Bound: working precision, 32 lost bits against the largest
///   intermediate magnitude; no correct-rounding claim. The
///   conditioning of the polynomial itself (Runge phenomenon on
///   equispaced knots) is the caller's data, not rounding.
/// - MPFR oracle: no (independent exact-rational golds; GNU MPFR
///   has no polynomial interpolation).
///
/// Accuracy: working-precision, 32 bits
pub fn lagrange_eval(
    xs: &[ExactNum],
    ys: &[ExactNum],
    x: &ExactNum,
    p: usize,
    rm: RoundingMode,
) -> ExactNum {
    if !crate::defs::precision_in_range(p) {
        return crate::defs::Refuse::refused();
    }
    let n = match validate(xs, ys, 1, MAX_LAGRANGE_N) {
        Ok(n) => n,
        Err(v) => return v,
    };
    if let Err(v) = validate_x(x) {
        return v;
    }
    if let Some(k) = knot_index(xs, x) {
        return finish(ExactNum::add_ref_body(&ys[k], &zero_at(p), p, rm), p, rm);
    }
    let wp = p.saturating_add(GUARD_BITS);
    let mut weights: Vec<ExactNum> = Vec::with_capacity(n);
    let mut max_exp: Option<i64> = None;
    for j in 0..n {
        let mut prod = one_at(wp);
        for k in 0..n {
            if k != j {
                prod = mul(&prod, &sub(&xs[j], &xs[k], wp), wp);
            }
        }
        let w = div(&one_at(wp), &prod, wp);
        if w.is_nan() || w.is_inf() || w.is_zero() {
            return nan(Error::MemoryAllocation);
        }
        if let Some(e) = w.exponent() {
            max_exp = Some(match max_exp {
                Some(m) if m >= e => m,
                _ => e,
            });
        }
        weights.push(w);
    }
    let shift = max_exp.unwrap_or(0);
    let mut num = zero_at(wp);
    let mut den = zero_at(wp);
    for j in 0..n {
        let scaled = core::mem::replace(&mut weights[j], zero_at(wp)).ldexp_body(
            -shift,
            wp,
            RoundingMode::None,
        );
        let term = div(&scaled, &sub(x, &xs[j], wp), wp);
        num = add(&num, &mul(&term, &ys[j], wp), wp);
        den = add(&den, &term, wp);
    }
    finish(div(&num, &den, wp), p, rm)
}

/// Piecewise linear interpolation through `(xs[i], ys[i])` at `x`.
/// Outside the knot range the end segments extrapolate. At a knot
/// the answer is that knot's `ys` value.
///
/// # Precision
///
/// - Algorithm: the segment form `ys[i] + (x - xs[i]) / h *
///   (ys[i + 1] - ys[i])` at `p + 128` bits.
/// - Bound: working precision, 32 lost bits against the largest
///   intermediate magnitude; no correct-rounding claim.
/// - MPFR oracle: no (independent exact-rational golds; GNU MPFR
///   has no interpolation).
///
/// Accuracy: working-precision, 32 bits
pub fn linear_interp(
    xs: &[ExactNum],
    ys: &[ExactNum],
    x: &ExactNum,
    p: usize,
    rm: RoundingMode,
) -> ExactNum {
    if !crate::defs::precision_in_range(p) {
        return crate::defs::Refuse::refused();
    }
    if let Err(v) = validate(xs, ys, 2, MAX_INTERP_N) {
        return v;
    }
    if let Err(v) = validate_x(x) {
        return v;
    }
    if let Some(k) = knot_index(xs, x) {
        return finish(ExactNum::add_ref_body(&ys[k], &zero_at(p), p, rm), p, rm);
    }
    let wp = p.saturating_add(GUARD_BITS);
    let i = segment(xs, x);
    let frac = div(&sub(x, &xs[i], wp), &sub(&xs[i + 1], &xs[i], wp), wp);
    finish(
        add(&ys[i], &mul(&frac, &sub(&ys[i + 1], &ys[i], wp), wp), wp),
        p,
        rm,
    )
}

/// Nearest-neighbour interpolation: `ys[i]` for the knot `xs[i]`
/// nearest `x`. A tie at a midpoint answers the lower index;
/// outside the knot range the answer clamps to the end values.
///
/// # Precision
///
/// - Algorithm: exact knot comparisons; the selected `ys` value is
///   rounded once to the word width at or above `p` under `rm`.
/// - Bound: working precision, 32 lost bits against the largest
///   intermediate magnitude; no correct-rounding claim.
/// - MPFR oracle: no (independent exact-rational golds; GNU MPFR
///   has no interpolation).
///
/// Accuracy: working-precision, 32 bits
pub fn nearest_interp(
    xs: &[ExactNum],
    ys: &[ExactNum],
    x: &ExactNum,
    p: usize,
    rm: RoundingMode,
) -> ExactNum {
    if !crate::defs::precision_in_range(p) {
        return crate::defs::Refuse::refused();
    }
    if let Err(v) = validate(xs, ys, 2, MAX_INTERP_N) {
        return v;
    }
    if let Err(v) = validate_x(x) {
        return v;
    }
    let i = segment(xs, x);
    let wp = p.saturating_add(GUARD_BITS);
    let left = sub(x, &xs[i], wp);
    let right = sub(&xs[i + 1], x, wp);
    let k = if left.compare(&right) == Some(1) { i + 1 } else { i };
    finish(ExactNum::add_ref_body(&ys[k], &zero_at(p), p, rm), p, rm)
}
