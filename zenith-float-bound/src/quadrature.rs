//! Slice S5: Certified numerical integration over a finite interval (CONTRACT 16.S5.1 to
//! 16.S5.5): [`integrate`], adaptive subdivision with a rigorous interval (Riemann) enclosure
//! per panel, and [`integrate_boole`], adaptive composite Boole's rule with a rigorous
//! sixth-derivative remainder bound supplied by the caller.
//!
//! Owner: slice S5. Only that slice edits this file. Contract text: `docs/CONTRACT.md`
//! section "Slice S5"; harness rows: `tests/harness/slice_quadrature.rs`; goldens:
//! `tests/goldens/slices/quadrature/` (`scripts/gen_quadrature_goldens.py`, mpmath oracle);
//! mutants: `tools/mutants/manifest.d/quadrature.txt`, ids 800 to 899.
//!
//! The integrand is a closure `Fn(&Ball, Precision) -> BoundResult<Ball>`: for every ball `B`
//! it is handed (a whole panel, or an exact point for Boole's rule) it must return a ball
//! containing `f(x)` for every `x` in `B`, or refuse (a `Domain` refusal propagates). That
//! enclosure obligation is the caller's, exactly as a `Ball` operation's enclosure is this
//! crate's; the library cannot verify it. Given it, every panel contribution encloses the
//! panel integral and so does the sum: no heuristic radius anywhere. Gauss-Legendre with
//! certified nodes and Petras quadrature over analytic integrands are deferred (16.S5.5);
//! Boole's rule is the named rule taken live because its nodes are exact dyadic points and
//! its remainder is a proven closed form once a sixth-derivative bound is supplied.

use core::cmp::Ordering;
use std::collections::BinaryHeap;

use zenith_float_num::{ExactNum, RoundingMode};

use crate::ball::Ball;
use crate::error::{BoundError, BoundResult};
use crate::mag::Mag;
use crate::precision::{Precision, MAX_PRECISION, MIN_PRECISION};

/// Guard bits of the working precision over `prec` (16.S5.2). Integrand and bound closures are
/// called at `prec + GUARD_BITS`; a working width above `MAX_PRECISION` is an honest
/// `Resource`, never a capped or wrong value.
const GUARD_BITS: Precision = 64;
/// Default panel budget of [`QuadOpts`] (16.S5.2).
const DEFAULT_MAX_PANELS: usize = 1 << 16;
/// Stated cap on [`QuadOpts::max_panels`]; above it the call is `Resource` (16.S5.2).
const MAX_PANELS_CAP: usize = 1 << 24;
/// Extra bits below the scale-relative target the panel radii must reach, leaving room for the
/// summation and final-rounding terms (16.S5.3).
const TARGET_EXTRA_BITS: i64 = 3;
/// Boole remainder denominator: panel error at most `M * H^7 / BOOLE_DENOM` for panel width
/// `H` and `M` a bound on `|f^(6)|` (16.S5.4).
const BOOLE_DENOM: i64 = 1_935_360;
/// `0.1b` as a `Mag` mantissa: `Mag::finite(TOP, e + 1)` is `2^e`.
const TOP: u64 = 0x8000_0000_0000_0000;

/// Options of the quadrature entry points (CONTRACT 10.1, 16.S5.2). Start from
/// `QuadOpts::default()` and set fields.
#[non_exhaustive]
#[derive(Debug, PartialEq, Eq)]
pub struct QuadOpts {
    /// Maximum number of panels the adaptive subdivision may hold at once (default 65536).
    /// Reaching it before the radius target is `Resource`, never a silently loose answer.
    /// Zero is `InvalidArgument`; above `2^24` is `Resource` (stated cap).
    pub max_panels: usize,
}

impl Default for QuadOpts {
    fn default() -> Self {
        QuadOpts {
            max_panels: DEFAULT_MAX_PANELS,
        }
    }
}

/// One panel `[lo, hi]` with its certified contribution ball. Ordered by contribution radius
/// (largest first out of the heap), ties by insertion sequence, so the subdivision order is
/// deterministic for a deterministic integrand.
#[derive(Debug)]
struct Panel {
    lo: ExactNum,
    hi: ExactNum,
    contrib: Ball,
    seq: u64,
}

impl PartialEq for Panel {
    fn eq(&self, other: &Panel) -> bool {
        self.seq == other.seq && self.contrib.rad() == other.contrib.rad()
    }
}

impl Eq for Panel {}

impl PartialOrd for Panel {
    fn partial_cmp(&self, other: &Panel) -> Option<Ordering> {
        Some(self.cmp(other))
    }
}

impl Ord for Panel {
    fn cmp(&self, other: &Panel) -> Ordering {
        self.contrib
            .rad()
            .cmp(other.contrib.rad())
            .then_with(|| self.seq.cmp(&other.seq))
    }
}

/// Certified integral of `f` over `[a, b]` by adaptive subdivision with a rigorous interval
/// enclosure per panel (CONTRACT 16.S5.3): each panel `[lo, hi]` contributes
/// `(hi - lo) * f(panel ball)`, which encloses the panel integral for every integrand meeting
/// the enclosure obligation in the module docs, including integrands whose derivative is
/// singular (for example `sqrt` on `[0, 1]`). The panel with the largest contribution radius
/// is bisected until the summed panel radii reach `scale * 2^-(prec + 3)`, where `scale` is
/// the summed `|mid| + rad` of the contributions, recomputed (and the target only tightened)
/// when the panel count doubles, or the panel budget runs out.
///
/// Convergence is first order in the panel width (`O(1/N)` in the panel count for a Lipschitz
/// integrand): this is the sound baseline for any ball-evaluable integrand, not a high-
/// precision rule. For smooth integrands at high `prec` use [`integrate_boole`]. Reaching
/// [`QuadOpts::max_panels`] first is `Resource`.
///
/// `a > b` integrates over `[b, a]` and negates; `a == b` is exactly `0 +- 0` at every valid
/// `prec` (the integrand is not called). The result midpoint is rounded to `prec` bits
/// (`ToEven`); its radius is the summed panel radii plus the summation terms at the working
/// precision plus the final rounding term.
///
/// # Errors
/// `InvalidArgument` when `prec` is outside `MIN_PRECISION..=MAX_PRECISION` (checked first) or
/// `opts.max_panels == 0`; `Representation` when an endpoint is NaN or infinite; `Resource`
/// when `opts.max_panels` exceeds the stated cap, when `prec + 64` exceeds `MAX_PRECISION`
/// and `a != b`, when the panel budget or subdivision runs out before the radius target, or
/// when a panel cannot be bisected exactly. A refusal from `f` propagates with its variant
/// and detail kept and `op` renamed to `"quadrature::integrate"`.
pub fn integrate<F>(
    f: F,
    a: &ExactNum,
    b: &ExactNum,
    prec: Precision,
    opts: &QuadOpts,
) -> BoundResult<Ball>
where
    F: Fn(&Ball, Precision) -> BoundResult<Ball>,
{
    const OP: &str = "quadrature::integrate";
    run(OP, a, b, prec, opts, |lo, hi, wp| {
        let width = exact_sub(OP, hi, lo)?;
        let panel = panel_ball(OP, lo, hi, wp)?;
        let y = f(&panel, wp).map_err(|e| e.with_op(OP))?;
        y.mul_exact(&width, wp).map_err(|e| e.with_op(OP))
    })
}

/// Certified integral of `f` over `[a, b]` by adaptive composite Boole's rule (CONTRACT
/// 16.S5.4): each panel `[lo, hi]` of width `H` contributes
/// `(H / 90) * (7 f(lo) + 32 f(lo + H/4) + 12 f(lo + H/2) + 32 f(lo + 3H/4) + 7 f(hi))`,
/// evaluated in ball arithmetic at the exact dyadic nodes, widened by the rigorous remainder
/// `M * H^7 / 1935360`, where `M` is the value `sixth_derivative_bound` returns for the panel
/// ball. The caller obligation is that `M` bounds `|f^(6)|` on the panel ball handed to the
/// bound closure and that `f` is six times continuously differentiable there; the library
/// cannot verify either, and a false bound voids the enclosure. Given the bound, convergence
/// is sixth order in the panel width. Subdivision, target, endpoint and error rules are
/// exactly as in [`integrate`].
///
/// # Errors
/// As [`integrate`], with `op` `"quadrature::integrate_boole"`; a refusal from either closure
/// propagates with its variant and detail kept and `op` renamed.
pub fn integrate_boole<F, G>(
    f: F,
    sixth_derivative_bound: G,
    a: &ExactNum,
    b: &ExactNum,
    prec: Precision,
    opts: &QuadOpts,
) -> BoundResult<Ball>
where
    F: Fn(&Ball, Precision) -> BoundResult<Ball>,
    G: Fn(&Ball, Precision) -> BoundResult<Mag>,
{
    const OP: &str = "quadrature::integrate_boole";
    run(OP, a, b, prec, opts, |lo, hi, wp| {
        boole_panel(OP, &f, &sixth_derivative_bound, lo, hi, wp)
    })
}

/// One Boole panel contribution (16.S5.4). The remainder constant is the closed Newton-Cotes
/// `n = 4` error term `-8 h^7 f^(6)(xi) / 945` at subinterval width `h = H / 4`, i.e.
/// `H^7 / 1935360` in panel width; checked exactly on `x^6` over `[0, 4]` in the generator.
fn boole_panel<F, G>(
    op: &'static str,
    f: &F,
    sixth_derivative_bound: &G,
    lo: &ExactNum,
    hi: &ExactNum,
    wp: Precision,
) -> BoundResult<Ball>
where
    F: Fn(&Ball, Precision) -> BoundResult<Ball>,
    G: Fn(&Ball, Precision) -> BoundResult<Mag>,
{
    let width = exact_sub(op, hi, lo)?;
    let quarter = exact_half(op, &exact_half(op, &width)?)?;
    // Nodes lo + j * H/4 for j = 0..=4, each exact (dyadic offsets of exact endpoints).
    let mut sum = Ball::exact_w(ExactNum::from(0i64), wp)?;
    for (j, coeff) in [(0i64, 7i64), (1, 32), (2, 12), (3, 32), (4, 7)] {
        let offset = quarter.mul_full_prec(&ExactNum::from(j));
        if offset.inexact() || offset.is_nan() || offset.is_inf() {
            return Err(resource(op, "panel node is not exact"));
        }
        let node = exact_add(op, lo, &offset)?;
        let point = Ball::exact_w(node, wp)?;
        let y = f(&point, wp).map_err(|e| e.with_op(op))?;
        let term = y
            .mul_exact(&ExactNum::from(coeff), wp)
            .map_err(|e| e.with_op(op))?;
        sum = sum.add_w(&term, wp)?;
    }
    let scaled = sum.mul_exact(&width, wp).map_err(|e| e.with_op(op))?;
    let ninety = Ball::exact_w(ExactNum::from(90i64), wp)?;
    let rule = scaled.div(&ninety, wp).map_err(|e| e.with_op(op))?;
    let panel = panel_ball(op, lo, hi, wp)?;
    let m = sixth_derivative_bound(&panel, wp).map_err(|e| e.with_op(op))?;
    // M * H^7 / 1935360, every factor rounded up: Mag::from_exact_num is the least Mag at or
    // above |width|, mul_up and div_up round up, so the widening covers the exact remainder.
    let w = Mag::from_exact_num(&width);
    let w2 = w.mul_up(&w);
    let w4 = w2.mul_up(&w2);
    let w7 = w4.mul_up(&w2).mul_up(&w);
    let err = m
        .mul_up(&w7)
        .div_up(&Mag::from_exact_num(&ExactNum::from(BOOLE_DENOM)));
    let (mid, rad, _) = rule.into_parts();
    Ball::from_mid_rad_w(mid, rad.add_up(&err), wp)
}

/// The shared adaptive engine (16.S5.2, 16.S5.3): validation in the stated order, then
/// largest-radius-first bisection until the summed panel radii reach the scale-relative
/// target or the panel budget runs out, then the panel sum rounded once to `prec`.
fn run<P>(
    op: &'static str,
    a: &ExactNum,
    b: &ExactNum,
    prec: Precision,
    opts: &QuadOpts,
    panel_contrib: P,
) -> BoundResult<Ball>
where
    P: Fn(&ExactNum, &ExactNum, Precision) -> BoundResult<Ball>,
{
    check_prec(op, prec)?;
    if a.is_nan() || a.is_inf() || b.is_nan() || b.is_inf() {
        return Err(BoundError::Representation {
            op,
            detail: "NaN or infinite endpoint",
        });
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
    let order = cmp_exact(a, b).ok_or_else(|| resource(op, "endpoint comparison undecided"))?;
    if order == Ordering::Equal {
        return Ball::exact_w(ExactNum::from(0i64), prec);
    }
    let wp = prec
        .checked_add(GUARD_BITS)
        .filter(|w| *w <= MAX_PRECISION)
        .ok_or_else(|| resource(op, "working precision above MAX_PRECISION"))?;
    let (lo, hi, negate) = if order == Ordering::Less {
        (copy_exact(op, a)?, copy_exact(op, b)?, false)
    } else {
        (copy_exact(op, b)?, copy_exact(op, a)?, true)
    };
    let first = panel_contrib(&lo, &hi, wp)?;
    let mut heap: BinaryHeap<Panel> = BinaryHeap::new();
    heap.try_reserve(opts.max_panels.min(DEFAULT_MAX_PANELS))
        .map_err(|_e| resource(op, "panel storage cannot be reserved"))?;
    heap.push(Panel {
        lo,
        hi,
        contrib: first,
        seq: 0,
    });
    let mut next_seq: u64 = 1;
    // Exact summed panel radius, or None while some panel radius is infinite or outside
    // zenith-float's exponent range. Maintained exactly across splits (16.S5.3).
    let mut total_rad: Option<ExactNum> = total_radius(&heap);
    let mut target: Option<Mag> = None;
    let mut next_scale_at: usize = 1;
    loop {
        // The scale (and so the target) is recomputed when the panel count doubles and only
        // ever tightens: an early scale can be inflated by a loose panel radius (a Boole
        // panel whose derivative bound is huge on the whole interval), and the true scale
        // emerges as subdivision shrinks those radii. Doubling keeps the recomputation
        // cost linear in the final panel count.
        if total_rad.is_some() && heap.len() >= next_scale_at {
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
            return Err(resource(op, "max_panels reached before the radius target"));
        }
        let panel = heap
            .pop()
            .ok_or_else(|| resource(op, "panel heap empty before the radius target"))?;
        let mid = midpoint(op, &panel.lo, &panel.hi)?;
        let left = panel_contrib(&panel.lo, &mid, wp)?;
        let right = panel_contrib(&mid, &panel.hi, wp)?;
        // Exact total update: subtract the parent radius, add the children's. When the total
        // was unknown, recompute only once every remaining panel is known finite (the heap
        // top is the largest radius, so a finite top and finite children decide it).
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
            None => {
                let rest_finite = heap.peek().is_none_or(|p| !p.contrib.rad().is_infinity());
                if rest_finite && !left.rad().is_infinity() && !right.rad().is_infinity() {
                    let mut panels: Vec<&Ball> = heap.iter().map(|p| &p.contrib).collect();
                    panels.push(&left);
                    panels.push(&right);
                    sum_radii(panels.iter().copied())
                } else {
                    None
                }
            }
        };
        for (plo, phi, contrib) in [
            (panel.lo, copy_exact(op, &mid)?, left),
            (mid, panel.hi, right),
        ] {
            heap.push(Panel {
                lo: plo,
                hi: phi,
                contrib,
                seq: next_seq,
            });
            next_seq = next_seq
                .checked_add(1)
                .ok_or_else(|| resource(op, "panel sequence overflow"))?;
        }
    }
    // Sum in interval order (canonical for a deterministic integrand), then one outward
    // rounding to prec: 0 + sum rounds the midpoint ToEven and adds the rounding term.
    let mut panels: Vec<Panel> = heap.into_vec();
    panels.sort_by(|x, y| cmp_exact(&x.lo, &y.lo).unwrap_or(Ordering::Equal));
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

/// The exact summed radius of every panel in the heap, or `None` when a radius is infinite or
/// has no exact zenith-float value.
fn total_radius(heap: &BinaryHeap<Panel>) -> Option<ExactNum> {
    sum_radii(heap.iter().map(|p| &p.contrib))
}

/// The exact sum of the radii of `balls`, or `None` as in [`total_radius`].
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

/// `scale * 2^-(prec + 3)` (16.S5.3), where `scale` is the summed `|mid| + rad` of the panel
/// contributions, rounded up at every step. A zero scale gives a zero target (the summed
/// radius is then already zero); an exponent underflow gives the smallest positive `Mag`,
/// which the subdivision then honestly fails to reach within the panel budget.
fn scale_target(heap: &BinaryHeap<Panel>, prec: Precision) -> Mag {
    // Shift each term down before summing, so a huge scale cannot overflow to Infinity and
    // turn the target into "stop at once".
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

/// `m * 2^-shift` exactly (same mantissa, exponent lowered); the smallest positive `Mag` when
/// the exponent would underflow `i64`, which the subdivision then honestly fails to reach
/// within the panel budget. Zero stays zero; an infinite `m` or an unrepresentable shift
/// (a `prec` above `i64::MAX`, impossible under the ceiling) also gives the smallest
/// positive `Mag`, never a loose target.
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

/// The ball containing the panel `[lo, hi]`: exact midpoint, radius the half-width rounded up
/// to a `Mag` (so the ball may exceed the panel by under `2^-63` relative when the half-width
/// needs more than 64 mantissa bits; dyadic panels are exact).
fn panel_ball(op: &'static str, lo: &ExactNum, hi: &ExactNum, wp: Precision) -> BoundResult<Ball> {
    let mid = midpoint(op, lo, hi)?;
    let half_width = exact_half(op, &exact_sub(op, hi, lo)?)?;
    Ball::from_mid_rad_w(mid, Mag::from_exact_num(&half_width), wp)
}

/// `(lo + hi) / 2`, exact, and strictly between `lo` and `hi`; otherwise `Resource` (a panel
/// at the bottom of the exponent range cannot be bisected).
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

/// `x / 2`, exact; inexactness (subnormal underflow) is `Resource`.
fn exact_half(op: &'static str, x: &ExactNum) -> BoundResult<ExactNum> {
    let half = ExactNum::from(1i64).ldexp(-1, 64, RoundingMode::ToEven);
    let y = x.mul_full_prec(&half);
    if y.inexact() || y.is_nan() || y.is_inf() {
        Err(resource(op, "panel halving is not exact"))
    } else {
        Ok(y)
    }
}

/// `a + b` at full precision, exact; overflow or inexactness is `Resource`.
fn exact_add(op: &'static str, a: &ExactNum, b: &ExactNum) -> BoundResult<ExactNum> {
    let s = a.add_full_prec(b);
    if s.inexact() || s.is_nan() || s.is_inf() {
        Err(resource(op, "panel endpoint sum is not exact"))
    } else {
        Ok(s)
    }
}

/// `a - b` at full precision, exact; overflow or inexactness is `Resource`.
fn exact_sub(op: &'static str, a: &ExactNum, b: &ExactNum) -> BoundResult<ExactNum> {
    let d = a.sub_full_prec(b);
    if d.inexact() || d.is_nan() || d.is_inf() {
        Err(resource(op, "panel width is not exact"))
    } else {
        Ok(d)
    }
}

/// An owned copy of the exact value `x` (`ExactNum` is not `Clone`): `x + 0` at full precision.
pub(crate) fn copy_exact(op: &'static str, x: &ExactNum) -> BoundResult<ExactNum> {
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

#[cfg(test)]
mod tests {
    use super::{midpoint, scale_target, Panel};
    use crate::ball::Ball;
    use crate::mag::Mag;
    use std::collections::BinaryHeap;
    use zenith_float_num::ExactNum;

    #[test]
    fn midpoint_is_exact_and_strict() -> Result<(), String> {
        let m = midpoint("t", &ExactNum::from(0i64), &ExactNum::from(1i64))
            .map_err(|e| format!("{e:?}"))?;
        // 2m == 1 exactly.
        let twice = m.add_full_prec(&m);
        if twice.compare(&ExactNum::from(1i64)) != Some(0) {
            return Err(format!("midpoint {m:?} is not 1/2"));
        }
        if midpoint("t", &ExactNum::from(1i64), &ExactNum::from(1i64)).is_ok() {
            return Err(String::from("empty panel must not subdivide"));
        }
        Ok(())
    }

    #[test]
    fn scale_target_shifts_by_prec_plus_three() -> Result<(), String> {
        // One panel contributing 8 +- 0: scale 8, target at prec 5 is 8 * 2^-8 = 2^-5.
        let contrib = Ball::exact_w(ExactNum::from(8i64), 64).map_err(|e| format!("{e:?}"))?;
        let mut heap = BinaryHeap::new();
        heap.push(Panel {
            lo: ExactNum::from(0i64),
            hi: ExactNum::from(1i64),
            contrib,
            seq: 0,
        });
        let want = Mag::finite(super::TOP, -4).map_err(|e| format!("{e:?}"))?;
        let got = scale_target(&heap, 5);
        if got != want {
            return Err(format!("target {got:?}, want {want:?} (2^-5)"));
        }
        Ok(())
    }
}
