//! Certified cubature over a box (survey family `quadrature`, rows
//! R227/R228/R421, Contract 16.CUBATURE): [`integrate_box`],
//! adaptive subdivision with a rigorous interval (Riemann)
//! enclosure per panel, and [`integrate_box_boole`], adaptive
//! tensor-product Boole's rule with rigorous sixth-derivative
//! remainder bounds supplied by the caller. The
//! multi-dimensional forms of `quadrature::{integrate,
//! integrate_boole}` (16.S5), with the same options, target and
//! error rules.
//!
//! The integrand is a closure `Fn(&[Ball], Precision) ->
//! BoundResult<Ball>`: for every panel box it is handed (one ball
//! per dimension; exact point balls for Boole's rule) it must
//! return a ball containing `f(x)` for every `x` in the box, or
//! refuse (a `Domain` refusal propagates). That enclosure
//! obligation is the caller's, exactly as in 16.S5; the library
//! cannot verify it. Given it, every panel contribution encloses
//! the panel integral and so does the sum: no heuristic radius
//! anywhere.
//!
//! What is not offered, and why: a ball tensor Gauss-Legendre or
//! Smolyak enclosure whose radius covered only rounding would be
//! false tightness, because the truncation error of those rules
//! has no bound without derivative information. The exact-layer
//! forms (`zenith_float_num::tensor_gauss_legendre`,
//! `smolyak_gauss_legendre`) answer the rule value with, for
//! Smolyak, a level-difference estimate that is not a bound. The
//! certified high-order form here is tensor Boole, whose nodes are
//! exact dyadic points and whose remainder is a proven closed form
//! once per-dimension sixth-derivative bounds are supplied.

use core::cmp::Ordering;
use std::collections::BinaryHeap;

use zenith_float_num::{ExactNum, RoundingMode};

use crate::ball::Ball;
use crate::error::{BoundError, BoundResult};
use crate::mag::Mag;
use crate::precision::{Precision, MAX_PRECISION, MIN_PRECISION};
use crate::quadrature::QuadOpts;

/// Guard bits of the working precision over `prec` (16.S5.2).
const GUARD_BITS: Precision = 64;
/// Default panel budget, as `QuadOpts` (16.S5.2).
const DEFAULT_MAX_PANELS: usize = 1 << 16;
/// Stated cap on `QuadOpts::max_panels` (16.S5.2).
const MAX_PANELS_CAP: usize = 1 << 24;
/// Extra bits below the scale-relative target (16.S5.3).
const TARGET_EXTRA_BITS: i64 = 3;
/// Boole remainder denominator (16.S5.4): in one dimension the
/// panel error is at most `M * H^7 / BOOLE_DENOM`.
const BOOLE_DENOM: i64 = 1_935_360;
/// Largest box dimension of [`integrate_box`].
const MAX_BOX_DIM: usize = 8;
/// Largest box dimension of [`integrate_box_boole`]: a panel holds
/// `5^d` nodes, so `d = 4` is 625 evaluations per panel.
const MAX_BOOLE_DIM: usize = 4;
/// `0.1b` as a `Mag` mantissa: `Mag::finite(TOP, e + 1)` is `2^e`.
const TOP: u64 = 0x8000_0000_0000_0000;

/// One panel box with its certified contribution ball. Ordered by
/// contribution radius (largest first out of the heap), ties by
/// insertion sequence, so the subdivision order is deterministic
/// for a deterministic integrand. `depth` chooses the split
/// dimension cyclically, so every dimension shrinks.
#[derive(Debug)]
struct Panel {
    lo: Vec<ExactNum>,
    hi: Vec<ExactNum>,
    contrib: Ball,
    seq: u64,
    depth: usize,
}

impl PartialEq for Panel {
    fn eq(&self, other: &Self) -> bool {
        self.seq == other.seq && self.contrib.rad() == other.contrib.rad()
    }
}

impl Eq for Panel {}

impl PartialOrd for Panel {
    fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
        Some(self.cmp(other))
    }
}

impl Ord for Panel {
    fn cmp(&self, other: &Self) -> Ordering {
        self.contrib
            .rad()
            .cmp(other.contrib.rad())
            .then_with(|| self.seq.cmp(&other.seq))
    }
}

/// Certified integral of `f` over the box `bounds` by adaptive
/// subdivision with a rigorous interval enclosure per panel
/// (Contract 16.CUBATURE.2): each panel contributes
/// `volume * f(panel balls)`, which encloses the panel integral
/// for every integrand meeting the enclosure obligation in the
/// module docs. The panel with the largest contribution radius is
/// bisected (cycling through the dimensions) until the summed
/// panel radii reach `scale * 2^-(prec + 3)`, as in 16.S5.3, or
/// the panel budget runs out.
///
/// Convergence is first order in the panel widths: this is the
/// sound baseline for any ball-evaluable integrand, not a
/// high-precision rule. For smooth integrands at high `prec` use
/// [`integrate_box_boole`]. Reaching `opts.max_panels` first is
/// `Resource`, never a silently loose answer.
///
/// A reversed bound (`a > b`) integrates in the decreasing
/// direction and flips the sign, per dimension; a zero-width
/// dimension is exactly `0 +- 0` at every valid `prec` (the
/// integrand is not called). Dimension 1 is `quadrature::integrate`.
///
/// # Errors
/// `InvalidArgument` when `prec` is outside
/// `MIN_PRECISION..=MAX_PRECISION` (checked first), the dimension
/// is 0, or `opts.max_panels == 0`; `Resource` when the dimension
/// is past 8, `opts.max_panels` exceeds the stated cap, `prec + 64`
/// exceeds `MAX_PRECISION` on a non-degenerate box, or the panel
/// budget runs out before the radius target; `Representation`
/// when an endpoint is NaN or infinite. A refusal from `f`
/// propagates with its variant and detail kept and `op` renamed to
/// `"cubature::integrate_box"`.
pub fn integrate_box<F>(
    f: F,
    bounds: &[(ExactNum, ExactNum)],
    prec: Precision,
    opts: &QuadOpts,
) -> BoundResult<Ball>
where
    F: Fn(&[Ball], Precision) -> BoundResult<Ball>,
{
    const OP: &str = "cubature::integrate_box";
    run(OP, bounds, prec, opts, MAX_BOX_DIM, |lo, hi, wp| {
        let volume = box_volume(OP, lo, hi)?;
        let panel = panel_balls(OP, lo, hi, wp)?;
        let y = f(&panel, wp).map_err(|e| e.with_op(OP))?;
        y.mul_exact(&volume, wp).map_err(|e| e.with_op(OP))
    })
}

/// Certified integral of `f` over the box `bounds` by adaptive
/// tensor-product Boole's rule (Contract 16.CUBATURE.3): each
/// panel contributes the tensor Boole sum over its `5^d` exact
/// dyadic nodes (per dimension `(H / 90) * (7, 32, 12, 32, 7)`),
/// widened by the rigorous remainder
/// `sum_i M_i * H_i^7 * prod_{j != i} H_j / 1935360`, where `M_i`
/// is the `i`-th value `sixth_derivative_bounds` returns for the
/// panel balls. The caller obligation is that `M_i` bounds
/// `|d^6 f / d x_i^6|` on the panel box and that `f` is six times
/// continuously differentiable in each variable there; the library
/// cannot verify either, and a false bound voids the enclosure.
/// (The tensor remainder bound holds because the Boole weights
/// are positive: the one-dimensional remainder in dimension `i`,
/// bounded pointwise in the other variables, is then averaged by
/// positive rules of total weight `prod_{j != i} H_j`.) Given the
/// bounds, convergence is sixth order in the panel widths.
/// Subdivision, target, orientation and error rules are exactly
/// as in [`integrate_box`], with dimension at most 4. Dimension 1
/// is `quadrature::integrate_boole`.
///
/// # Errors
/// As [`integrate_box`], with `op` `"cubature::integrate_box_boole"`;
/// a bound vector of the wrong length is `DimensionMismatch`; a
/// refusal from either closure propagates with its variant and
/// detail kept and `op` renamed.
pub fn integrate_box_boole<F, G>(
    f: F,
    sixth_derivative_bounds: G,
    bounds: &[(ExactNum, ExactNum)],
    prec: Precision,
    opts: &QuadOpts,
) -> BoundResult<Ball>
where
    F: Fn(&[Ball], Precision) -> BoundResult<Ball>,
    G: Fn(&[Ball], Precision) -> BoundResult<Vec<Mag>>,
{
    const OP: &str = "cubature::integrate_box_boole";
    run(OP, bounds, prec, opts, MAX_BOOLE_DIM, |lo, hi, wp| {
        boole_panel(OP, &f, &sixth_derivative_bounds, lo, hi, wp)
    })
}

/// The exact volume of a panel box: the product of its widths,
/// each step checked exact.
fn box_volume(op: &'static str, lo: &[ExactNum], hi: &[ExactNum]) -> BoundResult<ExactNum> {
    let mut volume = ExactNum::from(1i64);
    for (l, h) in lo.iter().zip(hi.iter()) {
        let width = exact_sub(op, h, l)?;
        let next = volume.mul_full_prec(&width);
        if next.inexact() || next.is_nan() || next.is_inf() {
            return Err(resource(op, "panel volume is not exact"));
        }
        volume = next;
    }
    Ok(volume)
}

/// The panel balls: one ball per dimension containing that
/// dimension's panel interval.
fn panel_balls(
    op: &'static str,
    lo: &[ExactNum],
    hi: &[ExactNum],
    wp: Precision,
) -> BoundResult<Vec<Ball>> {
    let mut panel: Vec<Ball> = Vec::with_capacity(lo.len());
    for (l, h) in lo.iter().zip(hi.iter()) {
        panel.push(panel_ball(op, l, h, wp)?);
    }
    Ok(panel)
}

/// One tensor Boole panel contribution (16.CUBATURE.3).
fn boole_panel<F, G>(
    op: &'static str,
    f: &F,
    sixth_derivative_bounds: &G,
    lo: &[ExactNum],
    hi: &[ExactNum],
    wp: Precision,
) -> BoundResult<Ball>
where
    F: Fn(&[Ball], Precision) -> BoundResult<Ball>,
    G: Fn(&[Ball], Precision) -> BoundResult<Vec<Mag>>,
{
    let d = lo.len();
    let mut widths: Vec<ExactNum> = Vec::with_capacity(d);
    let mut quarters: Vec<ExactNum> = Vec::with_capacity(d);
    for (l, h) in lo.iter().zip(hi.iter()) {
        let width = exact_sub(op, h, l)?;
        quarters.push(exact_half(op, &exact_half(op, &width)?)?);
        widths.push(width);
    }
    // Odometer over the 5^d nodes, last dimension fastest.
    let coeffs = [7i64, 32, 12, 32, 7];
    let mut sum = Ball::exact_w(ExactNum::from(0i64), wp)?;
    let mut index: Vec<usize> = vec![0; d];
    loop {
        let mut point: Vec<Ball> = Vec::with_capacity(d);
        let mut coeff: i64 = 1;
        for dim in 0..d {
            let j = *index.get(dim).ok_or_else(|| resource(op, "index"))?;
            let c = coeffs.get(j).ok_or_else(|| resource(op, "index"))?;
            coeff = coeff
                .checked_mul(*c)
                .ok_or_else(|| resource(op, "coefficient overflow"))?;
            let quarter = quarters.get(dim).ok_or_else(|| resource(op, "index"))?;
            let j_i64 = i64::try_from(j).map_err(|_e| resource(op, "index"))?;
            let offset = quarter.mul_full_prec(&ExactNum::from(j_i64));
            if offset.inexact() || offset.is_nan() || offset.is_inf() {
                return Err(resource(op, "panel node is not exact"));
            }
            let base = lo.get(dim).ok_or_else(|| resource(op, "index"))?;
            let node = exact_add(op, base, &offset)?;
            point.push(Ball::exact_w(node, wp)?);
        }
        let y = f(&point, wp).map_err(|e| e.with_op(op))?;
        let term = y
            .mul_exact(&ExactNum::from(coeff), wp)
            .map_err(|e| e.with_op(op))?;
        sum = sum.add_w(&term, wp)?;
        let mut dim = d;
        loop {
            if dim == 0 {
                return finish_boole_panel(op, sixth_derivative_bounds, lo, hi, &widths, sum, wp);
            }
            dim = dim.checked_sub(1).ok_or_else(|| resource(op, "index"))?;
            let slot = index.get_mut(dim).ok_or_else(|| resource(op, "index"))?;
            *slot = slot.checked_add(1).ok_or_else(|| resource(op, "index"))?;
            if *slot < 5 {
                break;
            }
            *slot = 0;
        }
    }
}

/// Scale the tensor Boole node sum by `volume / 90^d` and widen by
/// the rigorous remainder (16.CUBATURE.3).
fn finish_boole_panel<G>(
    op: &'static str,
    sixth_derivative_bounds: &G,
    lo: &[ExactNum],
    hi: &[ExactNum],
    widths: &[ExactNum],
    sum: Ball,
    wp: Precision,
) -> BoundResult<Ball>
where
    G: Fn(&[Ball], Precision) -> BoundResult<Vec<Mag>>,
{
    let volume = box_volume(op, lo, hi)?;
    let scaled = sum.mul_exact(&volume, wp).map_err(|e| e.with_op(op))?;
    let mut denom: i64 = 1;
    for _ in 0..lo.len() {
        denom = denom
            .checked_mul(90)
            .ok_or_else(|| resource(op, "denominator"))?;
    }
    let denom_ball = Ball::exact_w(ExactNum::from(denom), wp)?;
    let rule = scaled.div(&denom_ball, wp).map_err(|e| e.with_op(op))?;
    let panel = panel_balls(op, lo, hi, wp)?;
    let bounds = sixth_derivative_bounds(&panel, wp).map_err(|e| e.with_op(op))?;
    if bounds.len() != lo.len() {
        return Err(BoundError::DimensionMismatch {
            op,
            detail: "sixth-derivative bound count differs from the dimension",
        });
    }
    // sum_i M_i * H_i^7 * prod_{j != i} H_j / 1935360, every factor
    // rounded up in Mag arithmetic, so the widening covers the
    // exact remainder.
    let denom_mag = Mag::from_exact_num(&ExactNum::from(BOOLE_DENOM));
    let mut err = Mag::zero();
    for (i, m) in bounds.iter().enumerate() {
        let mut term = mag_again(m)?;
        for (j, width) in widths.iter().enumerate() {
            let w = Mag::from_exact_num(width);
            let power = if i == j { 7 } else { 1 };
            for _ in 0..power {
                term = term.mul_up(&w);
            }
        }
        err = err.add_up(&term.div_up(&denom_mag));
    }
    let (mid, rad, _) = rule.into_parts();
    Ball::from_mid_rad_w(mid, rad.add_up(&err), wp)
}

/// The shared adaptive engine (16.CUBATURE.2): validation in the
/// stated order, then largest-radius-first bisection (cycling the
/// split dimension by panel depth) until the summed panel radii
/// reach the scale-relative target or the panel budget runs out,
/// then the panel sum rounded once to `prec`.
fn run<P>(
    op: &'static str,
    bounds: &[(ExactNum, ExactNum)],
    prec: Precision,
    opts: &QuadOpts,
    max_dim: usize,
    panel_contrib: P,
) -> BoundResult<Ball>
where
    P: Fn(&[ExactNum], &[ExactNum], Precision) -> BoundResult<Ball>,
{
    check_prec(op, prec)?;
    if bounds.is_empty() {
        return Err(BoundError::InvalidArgument {
            op,
            detail: "dimension must be at least 1",
        });
    }
    if bounds.len() > max_dim {
        return Err(resource(op, "dimension above the stated cap"));
    }
    for (a, b) in bounds {
        if a.is_nan() || a.is_inf() || b.is_nan() || b.is_inf() {
            return Err(BoundError::Representation {
                op,
                detail: "NaN or infinite endpoint",
            });
        }
    }
    if opts.max_panels == 0 {
        return Err(BoundError::InvalidArgument {
            op,
            detail: "max_panels must be at least 1",
        });
    }
    if opts.max_panels > MAX_PANELS_CAP {
        return Err(resource(op, "max_panels above the stated cap"));
    }
    if bounds
        .iter()
        .any(|(a, b)| cmp_exact(a, b) == Some(Ordering::Equal))
    {
        return Ball::exact_w(ExactNum::from(0i64), prec);
    }
    let wp = prec
        .checked_add(GUARD_BITS)
        .filter(|w| *w <= MAX_PRECISION)
        .ok_or_else(|| resource(op, "working precision above MAX_PRECISION"))?;
    let d = bounds.len();
    let mut lo: Vec<ExactNum> = Vec::with_capacity(d);
    let mut hi: Vec<ExactNum> = Vec::with_capacity(d);
    let mut negate = false;
    for (a, b) in bounds {
        match cmp_exact(a, b) {
            Some(Ordering::Less) => {
                lo.push(copy_exact(op, a)?);
                hi.push(copy_exact(op, b)?);
            }
            Some(Ordering::Greater) => {
                lo.push(copy_exact(op, b)?);
                hi.push(copy_exact(op, a)?);
                negate = !negate;
            }
            _ => return Err(resource(op, "endpoint comparison undecided")),
        }
    }
    let first = panel_contrib(&lo, &hi, wp)?;
    let mut heap: BinaryHeap<Panel> = BinaryHeap::new();
    heap.try_reserve(opts.max_panels.min(DEFAULT_MAX_PANELS))
        .map_err(|_e| resource(op, "panel storage cannot be reserved"))?;
    heap.push(Panel {
        lo,
        hi,
        contrib: first,
        seq: 0,
        depth: 0,
    });
    let mut next_seq: u64 = 1;
    let mut total_rad: Option<ExactNum> = total_radius(&heap);
    let mut target: Option<Mag> = None;
    let mut next_scale_at: usize = 1;
    loop {
        if heap.len() >= next_scale_at {
            // Refresh the exact total and the scale target only at
            // panel-count doublings: recomputing the total after
            // every split is quadratic in the panel count when the
            // incremental total goes inexact (wide radius ranges).
            if total_rad.is_none() {
                total_rad = total_radius(&heap);
            }
            let fresh = scale_target(&heap, prec);
            target = Some(match target {
                Some(old) if old <= fresh => old,
                _ => fresh,
            });
            next_scale_at = heap.len().saturating_mul(2);
        }
        if let (Some(t), Some(total)) = (&target, &total_rad) {
            if Mag::from_exact_num(total) <= *t {
                break;
            }
        }
        if heap.len() >= opts.max_panels {
            // One fresh exact check before refusing: the total may
            // be stale-inexact between doubling refreshes.
            if total_rad.is_none() {
                total_rad = total_radius(&heap);
            }
            let fresh = scale_target(&heap, prec);
            target = Some(match target {
                Some(old) if old <= fresh => old,
                _ => fresh,
            });
            match (&target, &total_rad) {
                (Some(t), Some(total)) if Mag::from_exact_num(total) <= *t => break,
                _ => {
                    return Err(resource(op, "max_panels reached before the radius target"));
                }
            }
        }
        let panel = heap
            .pop()
            .ok_or_else(|| resource(op, "panel heap empty before the radius target"))?;
        let dim = panel
            .depth
            .checked_rem(d)
            .ok_or_else(|| resource(op, "index"))?;
        let lo_d = panel.lo.get(dim).ok_or_else(|| resource(op, "index"))?;
        let hi_d = panel.hi.get(dim).ok_or_else(|| resource(op, "index"))?;
        let mid = midpoint(op, lo_d, hi_d)?;
        let mut left_hi: Vec<ExactNum> = Vec::with_capacity(d);
        let mut right_lo: Vec<ExactNum> = Vec::with_capacity(d);
        for (i, (l, h)) in panel.lo.iter().zip(panel.hi.iter()).enumerate() {
            left_hi.push(copy_exact(op, if i == dim { &mid } else { h })?);
            right_lo.push(copy_exact(op, if i == dim { &mid } else { l })?);
        }
        let left = panel_contrib(&panel.lo, &left_hi, wp)?;
        let right = panel_contrib(&right_lo, &panel.hi, wp)?;
        total_rad = match total_rad {
            Some(total) => match (
                panel.contrib.rad().to_exact_num(),
                left.rad().to_exact_num(),
                right.rad().to_exact_num(),
            ) {
                (Ok(parent), Ok(l), Ok(r)) => {
                    let t = total.sub_full_prec(&parent);
                    let t = t.add_full_prec(&l);
                    let t = t.add_full_prec(&r);
                    if t.inexact() || t.is_nan() || t.is_inf() {
                        None
                    } else {
                        Some(t)
                    }
                }
                _ => None,
            },
            // Refreshed at the next panel-count doubling (loop top),
            // never by a full heap scan after every split.
            None => None,
        };
        let child_depth = panel
            .depth
            .checked_add(1)
            .ok_or_else(|| resource(op, "panel depth overflow"))?;
        let mut left_lo: Vec<ExactNum> = Vec::with_capacity(d);
        let mut right_hi: Vec<ExactNum> = Vec::with_capacity(d);
        for (l, h) in panel.lo.iter().zip(panel.hi.iter()) {
            left_lo.push(copy_exact(op, l)?);
            right_hi.push(copy_exact(op, h)?);
        }
        for (plo, phi, contrib) in [(left_lo, left_hi, left), (right_lo, right_hi, right)] {
            heap.push(Panel {
                lo: plo,
                hi: phi,
                contrib,
                seq: next_seq,
                depth: child_depth,
            });
            next_seq = next_seq
                .checked_add(1)
                .ok_or_else(|| resource(op, "panel sequence overflow"))?;
        }
    }
    // Sum in lexicographic panel order (canonical for a
    // deterministic integrand), then one outward rounding to prec.
    let mut panels: Vec<Panel> = heap.into_vec();
    panels.sort_by(|x, y| cmp_box(&x.lo, &y.lo));
    let mut sum = Ball::exact_w(ExactNum::from(0i64), wp)?;
    for panel in &panels {
        sum = sum.add_w(&panel.contrib, wp)?;
    }
    let rounded = Ball::exact_w(ExactNum::from(0i64), prec)?.add_w(&sum, prec)?;
    if negate {
        Ok(rounded.negated())
    } else {
        Ok(rounded)
    }
}

/// Lexicographic comparison of two panel corners.
fn cmp_box(a: &[ExactNum], b: &[ExactNum]) -> Ordering {
    for (x, y) in a.iter().zip(b.iter()) {
        match cmp_exact(x, y) {
            Some(Ordering::Equal) | None => {}
            Some(order) => return order,
        }
    }
    Ordering::Equal
}

/// The exact summed radius of every panel in the heap, or `None`
/// when a radius is infinite or has no exact zenith-float value.
fn total_radius(heap: &BinaryHeap<Panel>) -> Option<ExactNum> {
    sum_radii(heap.iter().map(|p| &p.contrib))
}

/// The exact sum of the radii of `balls`, or `None` as in
/// [`total_radius`].
fn sum_radii<'a>(balls: impl Iterator<Item = &'a Ball>) -> Option<ExactNum> {
    let mut total = ExactNum::from(0i64);
    for ball in balls {
        let r = ball.rad().to_exact_num().ok()?;
        total = total.add_full_prec(&r);
        if total.inexact() || total.is_nan() || total.is_inf() {
            return None;
        }
    }
    Some(total)
}

/// `scale * 2^-(prec + 3)` (16.S5.3), where `scale` is the summed
/// `|mid| + rad` of the panel contributions, rounded up at every
/// step.
fn scale_target(heap: &BinaryHeap<Panel>, prec: Precision) -> Mag {
    let shift = i64::try_from(prec)
        .ok()
        .and_then(|p| p.checked_add(TARGET_EXTRA_BITS));
    let mut target = Mag::zero();
    for panel in heap.iter() {
        let term = Mag::from_exact_num(panel.contrib.mid()).add_up(panel.contrib.rad());
        target = target.add_up(&mag_shift_down(&term, shift));
    }
    target
}

/// `m * 2^-shift` exactly (same mantissa, exponent lowered); the
/// smallest positive `Mag` when the exponent would underflow,
/// which the subdivision then honestly fails to reach within the
/// panel budget. Zero stays zero.
fn mag_shift_down(m: &Mag, shift: Option<i64>) -> Mag {
    if m.is_zero() {
        return Mag::zero();
    }
    let smallest = Mag::finite(TOP, i64::MIN).unwrap_or(Mag::zero());
    let (Some(mant), Some(exp), Some(shift)) = (m.mant(), m.exp(), shift) else {
        return smallest;
    };
    match exp.checked_sub(shift) {
        Some(e) => Mag::finite(mant, e).unwrap_or(smallest),
        None => smallest,
    }
}

/// A fresh `Mag` equal to `r`, rebuilt from its canonical parts.
fn mag_again(r: &Mag) -> BoundResult<Mag> {
    match (r.mant(), r.exp()) {
        (Some(m), Some(e)) => Mag::finite(m, e),
        (None, _) | (_, None) => Ok(Mag::infinity()),
    }
}

/// The ball containing the panel interval `[lo, hi]`: exact
/// midpoint, radius the half-width rounded up to a `Mag`.
fn panel_ball(op: &'static str, lo: &ExactNum, hi: &ExactNum, wp: Precision) -> BoundResult<Ball> {
    let mid = midpoint(op, lo, hi)?;
    let half_width = exact_half(op, &exact_sub(op, hi, lo)?)?;
    Ball::from_mid_rad_w(mid, Mag::from_exact_num(&half_width), wp)
}

/// `(lo + hi) / 2`, exact, and strictly between `lo` and `hi`;
/// otherwise `Resource`.
fn midpoint(op: &'static str, lo: &ExactNum, hi: &ExactNum) -> BoundResult<ExactNum> {
    let mid = exact_half(op, &exact_add(op, lo, hi)?)?;
    let above_lo = cmp_exact(lo, &mid) == Some(Ordering::Less);
    let below_hi = cmp_exact(&mid, hi) == Some(Ordering::Less);
    if above_lo && below_hi {
        Ok(mid)
    } else {
        Err(resource(op, "panel cannot be subdivided"))
    }
}

/// `x / 2`, exact; inexactness is `Resource`.
fn exact_half(op: &'static str, x: &ExactNum) -> BoundResult<ExactNum> {
    let half = ExactNum::from(1i64).ldexp(-1, 64, RoundingMode::ToEven);
    let y = x.mul_full_prec(&half);
    if y.inexact() || y.is_nan() || y.is_inf() {
        Err(resource(op, "panel halving is not exact"))
    } else {
        Ok(y)
    }
}

/// `a + b` at full precision, exact; overflow or inexactness is
/// `Resource`.
fn exact_add(op: &'static str, a: &ExactNum, b: &ExactNum) -> BoundResult<ExactNum> {
    let s = a.add_full_prec(b);
    if s.inexact() || s.is_nan() || s.is_inf() {
        Err(resource(op, "panel endpoint sum is not exact"))
    } else {
        Ok(s)
    }
}

/// `a - b` at full precision, exact; overflow or inexactness is
/// `Resource`.
fn exact_sub(op: &'static str, a: &ExactNum, b: &ExactNum) -> BoundResult<ExactNum> {
    let d = a.sub_full_prec(b);
    if d.inexact() || d.is_nan() || d.is_inf() {
        Err(resource(op, "panel width is not exact"))
    } else {
        Ok(d)
    }
}

/// An owned copy of the exact value `x`: `x + 0` at full precision.
fn copy_exact(op: &'static str, x: &ExactNum) -> BoundResult<ExactNum> {
    exact_add(op, x, &ExactNum::from(0i64))
}

/// `a` compared with `b`; `None` when either is NaN.
fn cmp_exact(a: &ExactNum, b: &ExactNum) -> Option<Ordering> {
    a.compare(b).map(|s| s.cmp(&0))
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

fn resource(op: &'static str, detail: &'static str) -> BoundError {
    BoundError::Resource { op, detail }
}
