//! Slice S4a: hypergeometric functions, exponential integrals and Airy functions on `Ball`
//! (CONTRACT 16.S4a.1 onward), taken live family by family: the exponential integrals
//! (`ei`, `e1`, `expint_en`) first, then Airy (`airy_ai`, `airy_bi` and derivatives), then
//! `hyp2f1` and the generalised `hyp_pfq`.
//!
//! Owner: slice S4a. Only that slice edits this file.
//! Every enclosure is certified, never heuristic. The methods, per family, are: directed-rounding
//! endpoint or corner evaluation through a zenith-float-num kernel documented `Accuracy:
//! correctly-rounded` (`ei`, `hypergeom_2f1`, `ai`, `bi`, `ai_prime`, `bi_prime`, `exp`, `ln`)
//! for a function monotone in each argument on the (clipped) input rectangle; subdivision with a
//! proven second-derivative bound where the function oscillates or is not monotone (Airy on the
//! negative half-line, `E_n` for `n >= 2`); composition of certified ball operations under an
//! exact identity (Pfaff and `1/z` connection transformations for `hyp2f1`, `E_1 = -Ei(-x)`);
//! and own series in ball arithmetic with a proven geometric tail bound where the num kernel is
//! documented `Accuracy: unspecified` (`hypergeom_pfq`, `hypergeom_0f1`, `hypergeom_1f1`), so
//! its directed values are never trusted. A function or region that none of these certifies is
//! refused plainly (`Resource`, or a stated domain restriction in CONTRACT 16.S4a), never
//! enclosed with a guessed radius. Meijer G and Fox H ball variants are outside this slice's
//! scope and belong to their own slice, not silently absorbed here.
//! Contract text: `docs/CONTRACT.md` section "Slice S4a"; harness rows:
//! `tests/harness/slice_hypergeom.rs`; goldens: `tests/goldens/slices/hypergeom/`;
//! mutants: `tools/mutants/manifest.d/hypergeom.txt`.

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
/// Guard bits of the working precision over `prec` (16.S4a.2, as 16.S3.2). Kernel evaluations run
/// at `prec + GUARD_BITS`; zenith-float-num has no working-width special-function forms, so a
/// working width above `MAX_PRECISION` is an honest `Resource`, never a capped or wrong value.
const GUARD_BITS: Precision = 64;
/// Endpoints `m +- r` are computed exactly when the exponents of `m` and `r` differ by at most
/// this; otherwise they are rounded outward at `prec + 2 * GUARD_BITS` bits (as in slices
/// S3/S4b/S4c).
const EXACT_GAP: i64 = 1 << 16;
/// `0.1b` as a `Mag`/`from_mag_parts` mantissa.
const TOP: u64 = 0x8000_0000_0000_0000;
/// Subdivision cap: at most this many subintervals in one enclosure (16.S4a.2).
const MAX_SUBDIVISIONS: usize = 8192;

/// A directed interval `[lo, hi]` of exact endpoints.
type Interval = (ExactNum, ExactNum);

/// The correctly rounded kernels of this slice, evaluated with directed rounding at the working
/// precision. Every kernel named here is documented `Accuracy: correctly-rounded` in
/// zenith-float-num, so `f_down(x) <= f(x) <= f_up(x)` holds exactly. The unspecified-accuracy
/// kernels (`hypergeom_pfq`, `hypergeom_0f1`, `hypergeom_1f1`, `meijer_g`, `fox_h`) are
/// deliberately absent.
#[derive(Debug, PartialEq, Eq)]
enum Kernel {
    Ei,
    Exp,
    Ln,
    LnGamma,
    Ai,
    Bi,
    AiPrime,
    BiPrime,
}

impl Kernel {
    fn eval(&self, x: &ExactNum, wp: Precision, rm: RoundingMode, cc: &mut Consts) -> ExactNum {
        match self {
            Kernel::Ei => x.ei(wp, rm, cc),
            Kernel::Exp => x.exp(wp, rm, cc),
            Kernel::Ln => x.ln(wp, rm, cc),
            Kernel::LnGamma => x.ln_gamma(wp, rm, cc),
            Kernel::Ai => x.ai(wp, rm, cc),
            Kernel::Bi => x.bi(wp, rm, cc),
            Kernel::AiPrime => x.ai_prime(wp, rm, cc),
            Kernel::BiPrime => x.bi_prime(wp, rm, cc),
        }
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

/// The working precision `prec + GUARD_BITS`; `Resource` when it exceeds the ceiling (16.S4a.2).
/// The caller has already checked `prec <= MAX_PRECISION` and decided the domain exactly, so a
/// truly out-of-domain ball at the ceiling stays `Domain` and an in-domain one is never a wrong
/// value.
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

/// An exact copy of `x` (`ExactNum` is not `Clone`; adding exact zero keeps the value).
fn copy_num(x: &ExactNum) -> ExactNum {
    x.add_full_prec(&num(0))
}

/// `|x|`, exact.
fn abs_num(x: &ExactNum) -> ExactNum {
    if x.is_negative() {
        num(0).sub_full_prec(x)
    } else {
        copy_num(x)
    }
}

/// `-x`, exact.
fn neg_num(x: &ExactNum) -> ExactNum {
    num(0).sub_full_prec(x)
}

fn max_num(a: ExactNum, b: ExactNum) -> ExactNum {
    if cmp(&a, &b) == Some(Ordering::Less) {
        b
    } else {
        a
    }
}

fn min_num(a: ExactNum, b: ExactNum) -> ExactNum {
    if cmp(&a, &b) == Some(Ordering::Greater) {
        b
    } else {
        a
    }
}

/// `x` rounded once to `p` bits with `rm` at a working width (`x` itself when it fits).
fn round_w(x: &ExactNum, p: Precision, rm: RoundingMode) -> ExactNum {
    num(1).mul_w(x, p, rm)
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
    Ball::from_mid_rad_w(copy_num(x.mid()), rad, prec)
}

/// A ball at working precision `wp` re-expressed at public `prec` through its outward endpoints.
fn ball_to_prec(op: &'static str, x: &Ball, prec: Precision) -> BoundResult<Ball> {
    match endpoints(op, x, prec)? {
        Some((lo, hi)) => result_interval(op, &lo, &hi, prec),
        None => Ball::all_reals(prec),
    }
}

/// `exp` of a ball at working precision `wp`, by directed kernel evaluation at the outward
/// endpoints (monotone), for composition inside this slice without a second guard width.
fn exp_ball(x: &Ball, wp: Precision) -> BoundResult<Ball> {
    const OP: &str = "Ball::exp";
    let Some((lo, hi)) = endpoints(OP, x, wp)? else {
        return Ball::all_reals(wp);
    };
    let mut cc = consts(OP)?;
    let l = Kernel::Exp.eval(&lo, wp, RoundingMode::Down, &mut cc);
    let h = Kernel::Exp.eval(&hi, wp, RoundingMode::Up, &mut cc);
    result_interval(OP, &l, &h, wp)
}

/// `ln` of a ball known to lie in `(0, inf)`, at working precision `wp`, by directed kernel
/// evaluation at the outward endpoints, for composition without a second guard width.
fn ln_ball(x: &Ball, wp: Precision) -> BoundResult<Ball> {
    const OP: &str = "Ball::ln";
    let Some((lo, hi)) = endpoints(OP, x, wp)? else {
        return Ball::all_reals(wp);
    };
    if cmp(&lo, &num(0)) != Some(Ordering::Greater) {
        return Err(resource(
            OP,
            "endpoint cannot be represented inside (0, inf)",
        ));
    }
    let mut cc = consts(OP)?;
    let l = Kernel::Ln.eval(&lo, wp, RoundingMode::Down, &mut cc);
    let h = Kernel::Ln.eval(&hi, wp, RoundingMode::Up, &mut cc);
    result_interval(OP, &l, &h, wp)
}

/// `2^EXPONENT_MIN`, the widening for a radius below zenith-float's range (as in slice S4b): such
/// a radius is below `2^(EXPONENT_MIN - 63)`, so this only widens the ball.
fn tiny_radius() -> Option<ExactNum> {
    let e = EXPONENT_MIN.checked_add(1)?;
    ExactNum::from_mag_parts(TOP, e, 64).ok()
}

/// The exact point `x = v +- 0`.
fn exact_point(x: &Ball, v: i64) -> bool {
    x.rad().is_zero() && cmp(x.mid(), &num(v)) == Some(Ordering::Equal)
}

/// The exact signs of `lo - c` and `hi - c` for `lo = m - r`, `hi = m + r` and a small integer
/// `c` (CONTRACT 10.2c: decided exactly through `Mag::cmp_exact_num`, never with a rounded sum).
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

/// `(m - r, m + r)` rounded outward, or `None` when the interval is unbounded in zenith-float's
/// range (an infinite radius, or a radius above the range). Exact when the exponents are close,
/// else rounded outward at `prec + 2 * GUARD_BITS` bits through the working-width bodies, so the
/// endpoints still enclose the ball near the ceiling (as in slice S4b).
fn endpoints(op: &'static str, x: &Ball, prec: Precision) -> BoundResult<Option<Interval>> {
    let m = x.mid();
    let r = x.rad();
    if r.is_infinity() {
        return Ok(None);
    }
    if r.is_zero() {
        return Ok(Some((copy_num(m), copy_num(m))));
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
    Ball::from_mid_rad_w(mid, rad, prec)
}

/// The radius of `x` as an `ExactNum` upper bound at `wp` (a tiny radius below zenith-float's
/// range is widened to `2^EXPONENT_MIN`, as in `endpoints`).
fn radius_up(op: &'static str, x: &Ball, wp: Precision) -> BoundResult<ExactNum> {
    if x.rad().is_zero() {
        return Ok(num(0));
    }
    match x.rad().to_exact_num() {
        Ok(v) => Ok(round_w(&v, wp, RoundingMode::Up)),
        Err(_) => match x.rad().exp() {
            Some(e) if e > 0 => Ok(num(1).ldexp_w(1 << 20, wp, RoundingMode::Up)),
            Some(_) | None => tiny_radius().ok_or_else(|| resource(op, "tiny radius")),
        },
    }
}

/// The ball `x` widened by `delta >= 0` (a proven tail or remainder bound), at precision `prec`.
fn widen_ball(op: &'static str, x: &Ball, delta: &ExactNum, prec: Precision) -> BoundResult<Ball> {
    let b = clone_ball(x, prec)?;
    let (mid, rad, _) = b.into_parts();
    if !finite(delta) || delta.is_negative() {
        return Err(resource(
            op,
            "widening bound is not a finite nonnegative value",
        ));
    }
    Ball::from_mid_rad_w(mid, rad.add_up(&Mag::from_exact_num(delta)), prec)
}

/// Certified enclosure of a function over `[lo, hi]` by subdivision (16.S4a.2): split into `2^k`
/// subintervals of width `h`, take directed point brackets `eval` at every subinterval endpoint,
/// and expand the hull by `m2 * h^2 / 8`, where `m2` bounds `|f''|` on `[lo, hi]` (Taylor
/// interpolation error). `k` is the smallest count making the expansion at most an eighth of a
/// proven lower bound on the image width (from the endpoint brackets) plus `2^-(prec + 16)` of
/// the endpoint value scale, capped at `MAX_SUBDIVISIONS`; a wider expansion at the cap is still
/// sound. The result is a ball at working precision `wp`; the caller re-expresses it at `prec`.
fn subdivision_enclosure(
    op: &'static str,
    lo: &ExactNum,
    hi: &ExactNum,
    m2: &ExactNum,
    prec_wp: (Precision, Precision),
    eval: &mut dyn FnMut(&ExactNum, &mut Consts) -> BoundResult<Interval>,
) -> BoundResult<Ball> {
    let (prec, wp) = prec_wp;
    if !finite(m2) {
        return Ball::all_reals(wp);
    }
    let width = hi.sub_full_prec(lo);
    let mut cc = consts(op)?;
    if width.is_zero() {
        let (l, h) = eval(lo, &mut cc)?;
        return result_interval(op, &l, &h, wp);
    }
    // Proven lower bound on the image width from the endpoint brackets, and the value scale.
    let (lo_down, lo_up) = eval(lo, &mut cc)?;
    let (hi_down, hi_up) = eval(hi, &mut cc)?;
    let inner_lo = max_num(copy_num(&lo_down), copy_num(&hi_down));
    let inner_hi = min_num(copy_num(&lo_up), copy_num(&hi_up));
    let image_lb = inner_lo.sub_w(&inner_hi, wp, RoundingMode::Down);
    let scale = [
        abs_num(&lo_down),
        abs_num(&lo_up),
        abs_num(&hi_down),
        abs_num(&hi_up),
    ]
    .into_iter()
    .fold(num(0), max_num);
    let prec_i = i64::try_from(prec).unwrap_or(i64::MAX);
    let ulp_target = scale.ldexp_w(
        prec_i
            .checked_add(16)
            .and_then(|v| v.checked_neg())
            .unwrap_or(i64::MIN),
        wp,
        RoundingMode::Down,
    );
    let target = if cmp(&image_lb, &num(0)) == Some(Ordering::Greater) {
        image_lb
            .ldexp_w(-3, wp, RoundingMode::Down)
            .add_w(&ulp_target, wp, RoundingMode::Down)
    } else {
        ulp_target
    };
    // Smallest k with m2 * width^2 / (8 * 4^k) <= target, from exponents (each positive value is
    // below twice its exponent power of two; target is above half of its), plus one for safety.
    let m2_exp = m2.exponent().unwrap_or(i64::MIN / 2);
    let width_exp = width.exponent().unwrap_or(0);
    let target_exp = target.exponent().unwrap_or(i64::MIN / 2);
    let need = m2_exp
        .checked_add(width_exp.checked_mul(2).unwrap_or(i64::MAX))
        .and_then(|v| v.checked_sub(target_exp))
        .unwrap_or(i64::MAX);
    let k = if need <= 0 {
        0usize
    } else {
        usize::try_from(need.saturating_add(3) / 2).unwrap_or(usize::MAX)
    };
    let subdiv = 1usize
        .checked_shl(u32::try_from(k).unwrap_or(u32::MAX))
        .unwrap_or(usize::MAX)
        .min(MAX_SUBDIVISIONS);
    let h = width.ldexp_w(
        0i64.saturating_sub(i64::from(subdiv.trailing_zeros())),
        wp.saturating_add(128),
        RoundingMode::Up,
    );
    let mut l: Option<ExactNum> = None;
    let mut h_max: Option<ExactNum> = None;
    let mut point = copy_num(lo);
    for i in 0..=subdiv {
        let p = if i == subdiv { hi } else { &point };
        let (down, up) = eval(p, &mut cc)?;
        l = Some(match l {
            None => down,
            Some(v) => min_num(v, down),
        });
        h_max = Some(match h_max {
            None => up,
            Some(v) => max_num(v, up),
        });
        point = point.add_full_prec(&h);
    }
    // Expansion m2 * h^2 / 8, directed up; h itself was rounded up, so every point of [lo, hi]
    // lies in a segment between consecutive evaluated points of length at most h (the last
    // evaluated point is hi exactly).
    let expansion = copy_num(m2)
        .mul_w(&h, wp, RoundingMode::Up)
        .mul_w(&h, wp, RoundingMode::Up)
        .ldexp_w(-3, wp, RoundingMode::Up);
    match (l, h_max) {
        (Some(l), Some(h)) => result_interval(
            op,
            &l.sub_w(&expansion, wp, RoundingMode::Down),
            &h.add_w(&expansion, wp, RoundingMode::Up),
            wp,
        ),
        _ => Err(resource(op, "subdivision hull")),
    }
}

impl Ball {
    /// Exponential integral `Ei(self)` (CONTRACT 16.S4a.3), domain the reals minus `0`
    /// (`Ei(x) ~ gamma + ln|x|` at `0`, so the image of a ball containing `0` is unbounded
    /// below). An exact `0` point is `Domain` under both policies; a ball containing `0`
    /// (including an unbounded radius) is `Domain` under `Strict` and the all-reals ball under
    /// `Clip`. `Ei' = e^x / x`, so `Ei` is decreasing on `(-inf, 0)` and increasing on
    /// `(0, inf)`; the enclosure is directed endpoint evaluation through the correctly rounded
    /// `ei` kernel, endpoints swapped on the negative side.
    ///
    /// # Errors
    /// `InvalidArgument` when `prec` is outside `MIN_PRECISION..=MAX_PRECISION` (checked first);
    /// `Domain` per `policy`; `Resource` when the working precision `prec + 64` exceeds
    /// `MAX_PRECISION` and no domain outcome applies (16.S4a.2).
    pub fn ei(&self, prec: Precision, policy: &DomainPolicy) -> BoundResult<Ball> {
        const OP: &str = "Ball::ei";
        check_prec(OP, prec)?;
        if exact_point(self, 0) {
            return Err(domain(OP, "Ei pole at 0"));
        }
        let (lo_sign, hi_sign) = endpoint_signs(self, 0);
        if lo_sign != Ordering::Greater && hi_sign != Ordering::Less {
            return unbounded(OP, prec, is_strict(policy));
        }
        let wp = working_prec(OP, prec)?;
        let Some((lo, hi)) = endpoints(OP, self, prec)? else {
            return unbounded(OP, prec, is_strict(policy));
        };
        let mut cc = consts(OP)?;
        let (l, h) = if lo_sign == Ordering::Greater {
            (
                Kernel::Ei.eval(&lo, wp, RoundingMode::Down, &mut cc),
                Kernel::Ei.eval(&hi, wp, RoundingMode::Up, &mut cc),
            )
        } else {
            (
                Kernel::Ei.eval(&hi, wp, RoundingMode::Down, &mut cc),
                Kernel::Ei.eval(&lo, wp, RoundingMode::Up, &mut cc),
            )
        };
        result_interval(OP, &l, &h, prec)
    }

    /// Exponential integral `E1(self) = -Ei(-self)` for `self > 0` (CONTRACT 16.S4a.3), the
    /// stated real domain (the negative half-line is the branch cut of the complex `E1`). A ball
    /// missing `(0, inf)` is `Domain` under both policies; one reaching `0` is `Domain` under
    /// `Strict` and all reals under `Clip` (`E1 -> +inf` at `0+`). `E1` is decreasing
    /// (`E1' = -e^-x / x`), so the enclosure is directed endpoint evaluation through the
    /// correctly rounded `ei` kernel at the negated endpoints.
    ///
    /// # Errors
    /// As [`Ball::ei`].
    pub fn e1(&self, prec: Precision, policy: &DomainPolicy) -> BoundResult<Ball> {
        expint_like("Ball::e1", 1, self, prec, policy)
    }

    /// Generalised exponential integral `E_n(self) = int_1^inf e^(-self t) / t^n dt` for
    /// `self > 0` at integer order `n` (CONTRACT 16.S4a.3), the stated real domain; `n = 0` is
    /// `e^-x / x` and `n = 1` is [`Ball::e1`]. Domain rules as [`Ball::e1`]. Orders above 4096
    /// are `Resource`, a stated cap. For `n >= 2` the enclosure is subdivision of the input
    /// interval with directed point values from the recurrence `E_{k+1} = (e^-x - x E_k) / k`
    /// in directed interval arithmetic at an adaptively widened precision that covers the
    /// recurrence amplification `x^(n-1) / (n-1)!` (when that width would exceed
    /// `MAX_PRECISION` the call is `Resource`, a stated uncertified region), expanded by the
    /// proven second-derivative bound `|E_n''| = E_{n-2} <= max(E_1(lo), e^-lo / lo)` on
    /// `[lo, hi]` (`E_m` decreases in both `m` and `x`).
    ///
    /// # Errors
    /// `InvalidArgument` for a bad `prec` (checked first); `Domain` per `policy`; `Resource` at
    /// the ceiling, for `n > 4096`, and in the stated amplification region.
    pub fn expint_en(&self, n: usize, prec: Precision, policy: &DomainPolicy) -> BoundResult<Ball> {
        expint_like("Ball::expint_en", n, self, prec, policy)
    }
}

/// Stated integer-order cap for `expint_en` (16.S4a.3).
const MAX_EN_ORDER: usize = 4096;

/// `E_n(x)` at public `prec` (16.S4a.3); `op` is the public name the caller invoked.
fn expint_like(
    op: &'static str,
    n: usize,
    x: &Ball,
    prec: Precision,
    policy: &DomainPolicy,
) -> BoundResult<Ball> {
    check_prec(op, prec)?;
    if n > MAX_EN_ORDER {
        return Err(resource(op, "order above 4096 is not certified (16.S4a.3)"));
    }
    let (lo_sign, hi_sign) = endpoint_signs(x, 0);
    if hi_sign != Ordering::Greater {
        return Err(domain(op, "the ball misses (0, inf)"));
    }
    if lo_sign != Ordering::Greater {
        return unbounded(op, prec, is_strict(policy));
    }
    let wp = working_prec(op, prec)?;
    let Some((lo, hi)) = endpoints(op, x, prec)? else {
        return unbounded(op, prec, is_strict(policy));
    };
    if cmp(&lo, &num(0)) != Some(Ordering::Greater) {
        return Err(resource(
            op,
            "endpoint cannot be represented inside (0, inf)",
        ));
    }
    if n <= 1 {
        let mut cc = consts(op)?;
        let (l, h) = expint_point(op, n, &hi, wp, &mut cc)
            .and_then(|(l, _)| expint_point(op, n, &lo, wp, &mut cc).map(|(_, h)| (l, h)))?;
        return result_interval(op, &l, &h, prec);
    }
    // sup |E_n''| on [lo, hi]: E_n'' = E_{n-2} (E_2'' = E_0 = e^-x / x), decreasing in x, and
    // E_m(x) <= E_1(x) for m >= 1 (the integrand t^-m <= t^-1 on [1, inf)).
    let mut cc = consts(op)?;
    let m2 = if n == 2 {
        Kernel::Exp
            .eval(&neg_num(&lo), wp, RoundingMode::Up, &mut cc)
            .div_w(&lo, wp, RoundingMode::Up)
    } else {
        neg_num(&Kernel::Ei.eval(&neg_num(&lo), wp, RoundingMode::Down, &mut cc))
    };
    let mut eval = |p: &ExactNum, cc: &mut Consts| expint_point(op, n, p, wp, cc);
    let b = subdivision_enclosure(op, &lo, &hi, &m2, (prec, wp), &mut eval)?;
    ball_to_prec(op, &b, prec)
}

/// Directed bracket of `E_n(x)` at an exact point `x > 0`, at working precision `wp`
/// (16.S4a.3). `n = 0` is `e^-x / x` directed; `n = 1` is `-Ei(-x)` directed; `n >= 2` runs
/// the recurrence `E_{k+1} = (e^-x - x E_k) / k` in directed interval arithmetic at
/// `wp + extra` bits, where `extra` covers the width amplification `x^(n-1) / (n-1)!` of the
/// recurrence (each step multiplies an interval width by `x / k`), so the returned bracket is
/// at most a few `wp`-bit ulps of the `E_1(x)` scale wide. `Resource` when `wp + extra` would
/// exceed `MAX_PRECISION`.
fn expint_point(
    op: &'static str,
    n: usize,
    x: &ExactNum,
    wp: Precision,
    cc: &mut Consts,
) -> BoundResult<Interval> {
    let neg_x = neg_num(x);
    if n == 0 {
        let l =
            Kernel::Exp
                .eval(&neg_x, wp, RoundingMode::Down, cc)
                .div_w(x, wp, RoundingMode::Down);
        let h = Kernel::Exp
            .eval(&neg_x, wp, RoundingMode::Up, cc)
            .div_w(x, wp, RoundingMode::Up);
        return Ok((l, h));
    }
    if n == 1 {
        let l = neg_num(&Kernel::Ei.eval(&neg_x, wp, RoundingMode::Up, cc));
        let h = neg_num(&Kernel::Ei.eval(&neg_x, wp, RoundingMode::Down, cc));
        return Ok((l, h));
    }
    let extra = expint_amplification_bits(op, n, x, wp, cc)?;
    let wp2 = wp
        .checked_add(extra)
        .and_then(|w| w.checked_add(n))
        .and_then(|w| w.checked_add(16))
        .filter(|w| *w <= MAX_PRECISION)
        .ok_or_else(|| {
            resource(
                op,
                "recurrence amplification width exceeds MAX_PRECISION (16.S4a.3)",
            )
        })?;
    let e_lo = Kernel::Exp.eval(&neg_x, wp2, RoundingMode::Down, cc);
    let e_hi = Kernel::Exp.eval(&neg_x, wp2, RoundingMode::Up, cc);
    let mut v_lo = neg_num(&Kernel::Ei.eval(&neg_x, wp2, RoundingMode::Up, cc));
    let mut v_hi = neg_num(&Kernel::Ei.eval(&neg_x, wp2, RoundingMode::Down, cc));
    for k in 1..n {
        let k_num = num(i64::try_from(k).unwrap_or(i64::MAX));
        let prod_lo = copy_num(x).mul_w(&v_lo, wp2, RoundingMode::Down);
        let prod_hi = copy_num(x).mul_w(&v_hi, wp2, RoundingMode::Up);
        v_lo = copy_num(&e_lo)
            .sub_w(&prod_hi, wp2, RoundingMode::Down)
            .div_w(&k_num, wp2, RoundingMode::Down);
        v_hi = copy_num(&e_hi)
            .sub_w(&prod_lo, wp2, RoundingMode::Up)
            .div_w(&k_num, wp2, RoundingMode::Up);
        if v_lo.is_nan() || v_hi.is_nan() {
            return Err(resource(op, "kernel returned NaN"));
        }
    }
    Ok((
        round_w(&v_lo, wp, RoundingMode::Down),
        round_w(&v_hi, wp, RoundingMode::Up),
    ))
}

/// Bits covering the `E_n` recurrence amplification `x^(n-1) / (n-1)!` at `x > 0`, `n >= 2`:
/// `ceil(((n-1) ln(max(x, 1)) - ln_gamma(n)) / ln 2)` directed up, floored at 0 (16.S4a.3).
fn expint_amplification_bits(
    op: &'static str,
    n: usize,
    x: &ExactNum,
    wp: Precision,
    cc: &mut Consts,
) -> BoundResult<Precision> {
    let base = max_num(copy_num(x), num(1));
    let ln_base_up = Kernel::Ln.eval(&base, wp, RoundingMode::Up, cc);
    let ln_gamma_down = Kernel::LnGamma.eval(
        &num(i64::try_from(n).unwrap_or(i64::MAX)),
        wp,
        RoundingMode::Down,
        cc,
    );
    let ln_amp_up = num(i64::try_from(n.saturating_sub(1)).unwrap_or(i64::MAX))
        .mul_w(&ln_base_up, wp, RoundingMode::Up)
        .sub_w(&ln_gamma_down, wp, RoundingMode::Up);
    if cmp(&ln_amp_up, &num(0)) != Some(Ordering::Greater) {
        return Ok(0);
    }
    let ln2_down = Kernel::Ln.eval(&num(2), wp, RoundingMode::Down, cc);
    let bits = ln_amp_up.div_w(&ln2_down, wp, RoundingMode::Up);
    let v = bits
        .to_u64(RoundingMode::Up)
        .map_err(|_| resource(op, "recurrence amplification bits"))?;
    Precision::try_from(v).map_err(|_| resource(op, "recurrence amplification bits"))
}

/// Which Airy function an enclosure is for (16.S4a.4).
#[derive(Clone, Copy, PartialEq, Eq)]
enum AiryKind {
    Ai,
    Bi,
    AiPrime,
    BiPrime,
}

impl AiryKind {
    fn kernel(self) -> Kernel {
        match self {
            AiryKind::Ai => Kernel::Ai,
            AiryKind::Bi => Kernel::Bi,
            AiryKind::AiPrime => Kernel::AiPrime,
            AiryKind::BiPrime => Kernel::BiPrime,
        }
    }

    /// The `(y, y')` kernel pair of the underlying solution (`Ai` or `Bi`), for the energy bound.
    fn pair(self) -> (Kernel, Kernel) {
        match self {
            AiryKind::Ai | AiryKind::AiPrime => (Kernel::Ai, Kernel::AiPrime),
            AiryKind::Bi | AiryKind::BiPrime => (Kernel::Bi, Kernel::BiPrime),
        }
    }

    fn is_derivative(self) -> bool {
        matches!(self, AiryKind::AiPrime | AiryKind::BiPrime)
    }
}

impl Ball {
    /// Airy function `Ai(self)` (CONTRACT 16.S4a.4), entire, so no policy. On `[0, inf)` `Ai` is
    /// positive and decreasing (`Ai' < 0` there) and the enclosure is directed endpoint
    /// evaluation through the correctly rounded `ai` kernel; on `(-inf, 0]` it oscillates and
    /// the enclosure is subdivision with a proven second-derivative bound from the Airy energy
    /// `E(x) = y'^2 - x y^2` (see `airy_second_bound`); a ball straddling `0` is split there and
    /// the two enclosures hulled. An unbounded radius is the all-reals ball, a stated loose
    /// enclosure.
    ///
    /// # Errors
    /// `InvalidArgument` when `prec` is outside `MIN_PRECISION..=MAX_PRECISION` (checked first);
    /// `Resource` when the working precision `prec + 64` exceeds `MAX_PRECISION` (16.S4a.2).
    pub fn airy_ai(&self, prec: Precision) -> BoundResult<Ball> {
        airy_like("Ball::airy_ai", AiryKind::Ai, self, prec)
    }

    /// Airy function `Bi(self)` (CONTRACT 16.S4a.4), entire, so no policy. On `[0, inf)` `Bi` is
    /// increasing and the enclosure is directed endpoint evaluation through the correctly
    /// rounded `bi` kernel (overflow past the exponent range is the all-reals ball, 10.4); on
    /// `(-inf, 0]` subdivision with the energy second-derivative bound, as [`Ball::airy_ai`].
    ///
    /// # Errors
    /// As [`Ball::airy_ai`].
    pub fn airy_bi(&self, prec: Precision) -> BoundResult<Ball> {
        airy_like("Ball::airy_bi", AiryKind::Bi, self, prec)
    }

    /// Derivative `Ai'(self)` (CONTRACT 16.S4a.4), entire, so no policy. On `[0, inf)` `Ai'` is
    /// increasing (`Ai'' = x Ai >= 0` there) and the enclosure is directed endpoint evaluation
    /// through the correctly rounded `ai_prime` kernel; on `(-inf, 0]` subdivision with the
    /// energy bound on `|Ai'''| = |Ai + x Ai'|`, as [`Ball::airy_ai`].
    ///
    /// # Errors
    /// As [`Ball::airy_ai`].
    pub fn airy_ai_prime(&self, prec: Precision) -> BoundResult<Ball> {
        airy_like("Ball::airy_ai_prime", AiryKind::AiPrime, self, prec)
    }

    /// Derivative `Bi'(self)` (CONTRACT 16.S4a.4), entire, so no policy. On `[0, inf)` `Bi'` is
    /// increasing (`Bi'' = x Bi >= 0` there) and the enclosure is directed endpoint evaluation
    /// through the correctly rounded `bi_prime` kernel; on `(-inf, 0]` subdivision with the
    /// energy bound on `|Bi'''| = |Bi + x Bi'|`, as [`Ball::airy_ai`].
    ///
    /// # Errors
    /// As [`Ball::airy_ai`].
    pub fn airy_bi_prime(&self, prec: Precision) -> BoundResult<Ball> {
        airy_like("Ball::airy_bi_prime", AiryKind::BiPrime, self, prec)
    }
}

/// An Airy function at public `prec` (16.S4a.4); `op` is the public name the caller invoked.
fn airy_like(op: &'static str, kind: AiryKind, x: &Ball, prec: Precision) -> BoundResult<Ball> {
    check_prec(op, prec)?;
    if x.rad().is_infinity() {
        return Ball::all_reals(prec);
    }
    let wp = working_prec(op, prec)?;
    let Some((lo, hi)) = endpoints(op, x, prec)? else {
        return Ball::all_reals(prec);
    };
    let zero = num(0);
    if cmp(&lo, &zero) != Some(Ordering::Less) {
        // [0, inf): monotone directed endpoints.
        let mut cc = consts(op)?;
        let (l, h) = airy_monotone(kind, &lo, &hi, wp, &mut cc);
        return result_interval(op, &l, &h, prec);
    }
    if cmp(&hi, &zero) != Some(Ordering::Greater) {
        let b = airy_interval(op, kind, &lo, &hi, prec, wp)?;
        return ball_to_prec(op, &b, prec);
    }
    // Straddling 0: split there and hull the two working-precision enclosures.
    let neg = airy_interval(op, kind, &lo, &zero, prec, wp)?;
    let mut cc = consts(op)?;
    let (l, h) = airy_monotone(kind, &zero, &hi, wp, &mut cc);
    let pos = result_interval(op, &l, &h, wp)?;
    match (endpoints(op, &neg, wp)?, endpoints(op, &pos, wp)?) {
        (Some((nl, nh)), Some((pl, ph))) => {
            result_interval(op, &min_num(nl, pl), &max_num(nh, ph), prec)
        }
        _ => Ball::all_reals(prec),
    }
}

/// Directed endpoint values on `[0, inf)`: `Ai` decreasing, the other three increasing.
fn airy_monotone(
    kind: AiryKind,
    lo: &ExactNum,
    hi: &ExactNum,
    wp: Precision,
    cc: &mut Consts,
) -> Interval {
    let k = kind.kernel();
    if kind == AiryKind::Ai {
        (
            k.eval(hi, wp, RoundingMode::Down, cc),
            k.eval(lo, wp, RoundingMode::Up, cc),
        )
    } else {
        (
            k.eval(lo, wp, RoundingMode::Down, cc),
            k.eval(hi, wp, RoundingMode::Up, cc),
        )
    }
}

/// Enclosure over `[lo, hi]` with `hi <= 0` at working precision `wp`, by subdivision with the
/// energy second-derivative bound.
fn airy_interval(
    op: &'static str,
    kind: AiryKind,
    lo: &ExactNum,
    hi: &ExactNum,
    prec: Precision,
    wp: Precision,
) -> BoundResult<Ball> {
    let mut cc = consts(op)?;
    let m2 = airy_second_bound(kind, lo, hi, wp, &mut cc);
    let k = kind.kernel();
    subdivision_enclosure(op, lo, hi, &m2, (prec, wp), &mut |p, cc| {
        Ok((
            k.eval(p, wp, RoundingMode::Down, cc),
            k.eval(p, wp, RoundingMode::Up, cc),
        ))
    })
}

/// A proven bound on `|f''|` over `[lo, hi]`, `hi <= 0`, for the Airy function `f` of `kind`,
/// directed up at `wp` (16.S4a.4). For a solution `y` of `y'' = x y` the energy
/// `E(x) = y'^2 - x y^2` has `E' = -y^2 <= 0`, so `E(x) <= E(lo)` on the interval and
/// `sup |y'| <= sqrt(E(lo))`. Also `sup |y|` is at most `|y(hi)| + sup|y'| (hi - lo)`, and,
/// away from zero, at most `sqrt(E(lo) / |hi|)` when `hi <= -1` (from `-x y^2 <= E(lo)`), or
/// `max(sqrt(E(lo)), |y(hi)| + sup|y'|)` when the interval crosses `-1` (the first term on
/// `[lo, -1]`, the second on `[-1, hi]`, a span of at most 1). Then `|y''| = |x| |y|` and
/// `|(y')''| = |y + x y'| <= sup|y| + |lo| sup|y'|`. Every quantity is an outward kernel
/// bracket or directed-up arithmetic, so the bound is rigorous; a non-finite bound makes the
/// subdivision enclosure the all-reals ball.
fn airy_second_bound(
    kind: AiryKind,
    lo: &ExactNum,
    hi: &ExactNum,
    wp: Precision,
    cc: &mut Consts,
) -> ExactNum {
    let (yk, ypk) = kind.pair();
    let abs_up = |k: &Kernel, x: &ExactNum, cc: &mut Consts| {
        max_num(
            abs_num(&k.eval(x, wp, RoundingMode::Down, cc)),
            abs_num(&k.eval(x, wp, RoundingMode::Up, cc)),
        )
    };
    let y_lo = abs_up(&yk, lo, cc);
    let yp_lo = abs_up(&ypk, lo, cc);
    let y_hi = abs_up(&yk, hi, cc);
    let abs_lo = abs_num(lo);
    let abs_hi = abs_num(hi);
    // E(lo) directed up: yp_lo^2 + |lo| * y_lo^2.
    let energy = copy_num(&yp_lo).mul_w(&yp_lo, wp, RoundingMode::Up).add_w(
        &copy_num(&abs_lo)
            .mul_w(&y_lo, wp, RoundingMode::Up)
            .mul_w(&y_lo, wp, RoundingMode::Up),
        wp,
        RoundingMode::Up,
    );
    let sup_yp = energy.sqrt_w(wp, RoundingMode::Up);
    let width = hi.sub_full_prec(lo);
    let near = copy_num(&y_hi).add_w(
        &copy_num(&sup_yp).mul_w(&width, wp, RoundingMode::Up),
        wp,
        RoundingMode::Up,
    );
    let sup_y = if cmp(hi, &num(-1)) != Some(Ordering::Greater) {
        // hi <= -1: sup |y| <= sqrt(E(lo) / |hi|).
        let far = energy
            .div_w(&abs_hi, wp, RoundingMode::Up)
            .sqrt_w(wp, RoundingMode::Up);
        min_num(near, far)
    } else if cmp(lo, &num(-1)) == Some(Ordering::Less) {
        // lo < -1 < hi <= 0: split at -1.
        let far = max_num(
            energy.sqrt_w(wp, RoundingMode::Up),
            copy_num(&y_hi).add_w(&sup_yp, wp, RoundingMode::Up),
        );
        min_num(near, far)
    } else {
        near
    };
    if kind.is_derivative() {
        copy_num(&sup_y).add_w(
            &copy_num(&abs_lo).mul_w(&sup_yp, wp, RoundingMode::Up),
            wp,
            RoundingMode::Up,
        )
    } else {
        abs_lo.mul_w(&sup_y, wp, RoundingMode::Up)
    }
}

/// Stated terminating-series cap: an exact numerator parameter `-n` with `n` above this is
/// certified only when every argument is an exact point (16.S4a.5, 16.S4a.6).
const MAX_TERMINATING: usize = 4096;

/// Whether the ball contains a non-positive integer, decided on outward endpoints at 64 bits
/// (an unbounded ball contains one). Outward endpoints only widen, so a `false` answer is
/// exact; a `true` answer near a pole is the stated conservative outcome.
fn contains_nonpos_int(op: &'static str, x: &Ball) -> bool {
    match endpoints(op, x, 64) {
        Ok(Some((lo, hi))) => {
            if cmp(&lo, &num(0)) == Some(Ordering::Greater) {
                return false;
            }
            let k = ceil_num(&lo);
            cmp(&k, &num(0)) != Some(Ordering::Greater) && cmp(&k, &hi) != Some(Ordering::Greater)
        }
        _ => true,
    }
}

/// Least integer `>= x`.
fn ceil_num(x: &ExactNum) -> ExactNum {
    neg_num(&neg_num(x).floor_ref())
}

/// Whether `[lo, hi]` contains an integer.
fn interval_contains_int(lo: &ExactNum, hi: &ExactNum) -> bool {
    cmp(&ceil_num(lo), hi) != Some(Ordering::Greater)
}

/// The exact point `-n` with `n <= MAX_TERMINATING`, as `Some(n)`.
fn terminating_n(x: &Ball) -> Option<usize> {
    if !x.rad().is_zero() || !x.mid().is_int() || cmp(x.mid(), &num(0)) == Some(Ordering::Greater) {
        return None;
    }
    let n = neg_num(x.mid()).to_u64(RoundingMode::None).ok()?;
    usize::try_from(n).ok().filter(|n| *n <= MAX_TERMINATING)
}

/// The exact point of a non-positive integer (any size).
fn exact_nonpos_int(x: &Ball) -> bool {
    x.rad().is_zero() && x.mid().is_int() && cmp(x.mid(), &num(0)) != Some(Ordering::Greater)
}

/// Whether the ball contains an integer in `{0, -1, ..., -(n - 1)}`, the poles a terminating
/// series of length `n + 1` actually divides by. Outward endpoints, as
/// [`contains_nonpos_int`].
fn contains_terminating_pole(op: &'static str, x: &Ball, n: usize) -> bool {
    if n == 0 {
        return false;
    }
    match endpoints(op, x, 64) {
        Ok(Some((lo, hi))) => {
            let bottom = neg_num(&num(i64::try_from(n.saturating_sub(1)).unwrap_or(i64::MAX)));
            let start = max_num(lo, bottom);
            let top = min_num(hi, num(0));
            cmp(&start, &top) != Some(Ordering::Greater) && interval_contains_int(&start, &top)
        }
        _ => true,
    }
}

/// Which convergence regime a `pFq` series enclosure is proved in (16.S4a.5).
#[derive(Clone, Copy, PartialEq, Eq)]
enum SeriesMode {
    /// `p <= q`: entire, ratio majorant with target `1/2`.
    Entire,
    /// `p = q + 1` with `sup |z| < 1` certified by the caller: ratio majorant with target
    /// `(1 + sup |z|) / 2`.
    UnitDisk,
}

/// `sup |x|` over the ball, directed up at 160 bits; `Resource` when unbounded.
fn sup_abs(op: &'static str, x: &Ball, wp: Precision) -> BoundResult<ExactNum> {
    match endpoints(op, x, wp)? {
        Some((lo, hi)) => Ok(round_w(
            &max_num(abs_num(&lo), abs_num(&hi)),
            160,
            RoundingMode::Up,
        )),
        None => Err(resource(op, "unbounded series parameter or argument")),
    }
}

/// `|x|` upper bound over the ball at `wp`, directed up.
fn abs_ball_up(op: &'static str, x: &Ball, wp: Precision) -> BoundResult<ExactNum> {
    let rad = radius_up(op, x, wp)?;
    Ok(round_w(&abs_num(x.mid()), wp, RoundingMode::Up).add_w(&rad, wp, RoundingMode::Up))
}

/// The ratio majorant `M(k)` of the series tail proof, directed up at 160 bits, or `None`
/// when `k <= B` (the majorant is not yet valid). For every `j >= k > B`, with
/// `A = max sup |a_i|`, `B = max sup |b_j|`, `Z = sup |z|` over the input balls,
/// `|t_{j+1} / t_j| <= Z (j + A)^p / ((j - B)^q (j + 1))` termwise. In the entire regime
/// `p <= q` that is at most `Z ((j + A) / (j - B))^q / (j + 1)` (since `j + A >= 1`), and in
/// the unit-disk regime `p = q + 1` it is `Z ((j + A) / (j - B))^q (j + A) / (j + 1)`, at most
/// the same with `(j + A) / (j + 1)` replaced by `max(1, (k + A) / (k + 1))`. Each factor is
/// decreasing in `j`, so `M(k)` bounds every later ratio and the tail from `t_k` is at most
/// `|t_k| M(k) / (1 - M(k))` when `M(k) < 1`.
fn ratio_majorant(
    mode: SeriesMode,
    q: usize,
    sups: (&ExactNum, &ExactNum, &ExactNum),
    k: usize,
) -> Option<ExactNum> {
    let (a_sup, b_sup, z_sup) = sups;
    let k_num = num(i64::try_from(k).unwrap_or(i64::MAX));
    let k_minus_b = copy_num(&k_num).sub_w(b_sup, 160, RoundingMode::Down);
    if cmp(&k_minus_b, &num(0)) != Some(Ordering::Greater) {
        return None;
    }
    let k_plus_a = k_num.add_w(a_sup, 160, RoundingMode::Up);
    let base = copy_num(&k_plus_a).div_w(&k_minus_b, 160, RoundingMode::Up);
    let pow = base.powi(q, 160, RoundingMode::Up);
    let head = copy_num(z_sup).mul_w(&pow, 160, RoundingMode::Up);
    let k1 = num(i64::try_from(k).unwrap_or(i64::MAX).saturating_add(1));
    match mode {
        SeriesMode::Entire => Some(head.div_w(&k1, 160, RoundingMode::Up)),
        SeriesMode::UnitDisk => {
            let ratio = k_plus_a.div_w(&k1, 160, RoundingMode::Up);
            Some(head.mul_w(&max_num(num(1), ratio), 160, RoundingMode::Up))
        }
    }
}

/// Certified `pFq` series enclosure at working precision `wp` (16.S4a.5): terms
/// `t_{k+1} = t_k prod(a_i + k) / prod(b_j + k) * z / (k + 1)` in ball arithmetic at `wp`,
/// summed with the accumulated term scale `sum |t_k|`. With `finite_n = Some(n)` exactly the
/// first `n + 1` terms are summed (a terminating polynomial, any `z`, tail zero). Otherwise
/// summation stops when the proven tail bound `|t_k| M(k) / (1 - M(k))` (see
/// [`ratio_majorant`]) is at most `scale * 2^-(wp + 8)`, and the sum is widened by that bound
/// explicitly. The term cap `64 * wp + 65536` is a stated `Resource` refusal.
fn pfq_series(
    op: &'static str,
    a: &[Ball],
    b: &[Ball],
    z: &Ball,
    wp: Precision,
    mode: SeriesMode,
    finite_n: Option<usize>,
) -> BoundResult<Ball> {
    let (a_sup, b_sup, z_sup, rho) = if finite_n.is_some() {
        (num(0), num(0), num(0), num(0))
    } else {
        let mut a_sup = num(0);
        for x in a {
            a_sup = max_num(a_sup, sup_abs(op, x, wp)?);
        }
        let mut b_sup = num(0);
        for x in b {
            b_sup = max_num(b_sup, sup_abs(op, x, wp)?);
        }
        let z_sup = sup_abs(op, z, wp)?;
        let rho = match mode {
            SeriesMode::Entire => num(1).ldexp_w(-1, 160, RoundingMode::Up),
            SeriesMode::UnitDisk => {
                if cmp(&z_sup, &num(1)) != Some(Ordering::Less) {
                    return Err(resource(
                        op,
                        "series argument not certified inside the unit disk",
                    ));
                }
                num(1)
                    .add_w(&z_sup, 160, RoundingMode::Up)
                    .ldexp_w(-1, 160, RoundingMode::Up)
            }
        };
        (a_sup, b_sup, z_sup, rho)
    };
    let cap = wp
        .checked_mul(64)
        .and_then(|v| v.checked_add(65536))
        .ok_or_else(|| resource(op, "series term cap"))?;
    let mut sum = Ball::exact(num(1), wp)?;
    let mut term = Ball::exact(num(1), wp)?;
    let mut scale = num(1);
    let mut k = 0usize;
    loop {
        if finite_n == Some(k) {
            return Ok(sum);
        }
        if finite_n.is_none() {
            if let Some(m) = ratio_majorant(mode, b.len(), (&a_sup, &b_sup, &z_sup), k) {
                if cmp(&m, &rho) != Some(Ordering::Greater) {
                    let denom = num(1).sub_w(&m, 160, RoundingMode::Down);
                    if cmp(&denom, &num(0)) == Some(Ordering::Greater) {
                        let tail = abs_ball_up(op, &term, wp)?.mul_w(
                            &m.div_w(&denom, 192, RoundingMode::Up),
                            192,
                            RoundingMode::Up,
                        );
                        let shift = i64::try_from(wp)
                            .unwrap_or(i64::MAX)
                            .checked_add(8)
                            .and_then(|v| v.checked_neg())
                            .unwrap_or(i64::MIN);
                        let target = copy_num(&scale).ldexp_w(shift, 192, RoundingMode::Down);
                        if cmp(&tail, &target) != Some(Ordering::Greater) {
                            return widen_ball(op, &sum, &tail, wp);
                        }
                    }
                }
            }
        }
        if k >= cap {
            return Err(resource(op, "series term cap (16.S4a.5)"));
        }
        let k_ball = Ball::exact(num(i64::try_from(k).unwrap_or(i64::MAX)), wp)?;
        let k1_ball = Ball::exact(
            num(i64::try_from(k).unwrap_or(i64::MAX).saturating_add(1)),
            wp,
        )?;
        let mut ratio = clone_ball(z, wp)?;
        for x in a {
            ratio = ratio.mul_w(&clone_ball(x, wp)?.add_w(&k_ball, wp)?, wp)?;
        }
        for x in b {
            ratio = ratio.div_w(&clone_ball(x, wp)?.add_w(&k_ball, wp)?, wp)?;
        }
        ratio = ratio.div_w(&k1_ball, wp)?;
        term = term.mul_w(&ratio, wp)?;
        if !term.is_informative() {
            // A denominator factor ball containing 0 (or overflow) makes every later term and
            // the sum all reals, which encloses the value where it is defined.
            return Ball::all_reals(wp);
        }
        scale = scale.add_w(&abs_ball_up(op, &term, wp)?, wp, RoundingMode::Up);
        sum = sum.add_w(&clone_ball(&term, wp)?, wp)?;
        if !sum.is_informative() {
            return Ball::all_reals(wp);
        }
        k = k.saturating_add(1);
    }
}

impl Ball {
    /// Gauss hypergeometric function `2F1(self, b; c; z)` (CONTRACT 16.S4a.5), real stated
    /// domain `z <= 1` (`z = 1` needs `c - a - b > 0`), `c` not a non-positive integer unless a
    /// numerator parameter terminates the series first. Exact specials `a = 0`, `b = 0` or
    /// `z = 0` return exactly `1` at every valid `prec`, stated convention even where another
    /// argument sits on a pole or past the cut. A terminating exact `a = -n` or `b = -n`
    /// (`n <= 4096`) is the finite polynomial series at any `z`, with `c` pole rules for the
    /// poles actually divided by. Four exact points enclose by directed evaluation through the
    /// correctly rounded `hypergeom_2f1` kernel, which carries the analytic continuation
    /// `z < 1` and the Gauss value at `z = 1`. Non-exact balls enclose in the certified regions
    /// of 16.S4a.5: the positive corner region (all sixteen directed corners), the series region
    /// `|z| <= 15/16` (own series, proven tail), the Pfaff region `-15 <= z <= -1/2`, and the
    /// `1/z` connection region `z <= -15` under its stated parameter conditions. Outside them
    /// (non-exact near `1` outside the positive corner, straddling `z = -15`, connection
    /// conditions failing) the call is a stated `Resource` refusal, never a heuristic radius.
    ///
    /// # Errors
    /// `InvalidArgument` when `prec` is outside `MIN_PRECISION..=MAX_PRECISION` (checked first);
    /// `Domain` per `policy` (exact pole or past-cut point under both, containing one under
    /// `Strict`, all reals under `Clip` where the clipped image is unbounded); `Resource` at
    /// the ceiling and in the stated uncertified regions.
    pub fn hyp2f1(
        &self,
        b: &Ball,
        c: &Ball,
        z: &Ball,
        prec: Precision,
        policy: &DomainPolicy,
    ) -> BoundResult<Ball> {
        const OP: &str = "Ball::hyp2f1";
        let a = self;
        check_prec(OP, prec)?;
        let strict = is_strict(policy);
        if exact_point(a, 0) || exact_point(b, 0) || exact_point(z, 0) {
            return Ball::exact(num(1), prec);
        }
        let ta = terminating_n(a);
        let tb = terminating_n(b);
        if ta.is_some() || tb.is_some() {
            let n = match (ta, tb) {
                (Some(x), Some(y)) => x.min(y),
                (Some(x), None) => x,
                (None, Some(y)) => y,
                (None, None) => 0,
            };
            if exact_nonpos_int(c) && contains_terminating_pole(OP, c, n) {
                return Err(domain(OP, "c pole divided by the terminating series"));
            }
            if contains_terminating_pole(OP, c, n) {
                return unbounded(OP, prec, strict);
            }
            let wp = working_prec(OP, prec)?;
            let sum = pfq_series(
                OP,
                &[clone_ball(a, wp)?, clone_ball(b, wp)?],
                &[clone_ball(c, wp)?],
                z,
                wp,
                SeriesMode::Entire,
                Some(n),
            )?;
            return ball_to_prec(OP, &sum, prec);
        }
        if (exact_nonpos_int(a) || exact_nonpos_int(b))
            && !(a.rad().is_zero() && b.rad().is_zero() && c.rad().is_zero() && z.rad().is_zero())
        {
            return Err(resource(
                OP,
                "terminating parameter beyond the stated cap with a non-exact argument",
            ));
        }
        if exact_nonpos_int(c) {
            return Err(domain(OP, "c is a non-positive integer"));
        }
        if contains_nonpos_int(OP, c) {
            return unbounded(OP, prec, strict);
        }
        let (z_lo_sign, z_hi_sign) = endpoint_signs(z, 1);
        if z_lo_sign == Ordering::Greater {
            return Err(domain(OP, "z past the branch cut (z > 1)"));
        }
        let clip_above = z_hi_sign == Ordering::Greater;
        if clip_above && strict {
            return Err(domain(OP, "z reaches past the branch cut (z > 1)"));
        }
        if exact_point(z, 1) && a.rad().is_zero() && b.rad().is_zero() && c.rad().is_zero() {
            let diff = c.mid().sub_full_prec(a.mid()).sub_full_prec(b.mid());
            if cmp(&diff, &num(0)) != Some(Ordering::Greater) {
                return Err(domain(OP, "z = 1 with c - a - b <= 0 diverges"));
            }
        }
        let wp = working_prec(OP, prec)?;
        if a.rad().is_zero() && b.rad().is_zero() && c.rad().is_zero() && z.rad().is_zero() {
            let mut cc = consts(OP)?;
            let l =
                a.mid()
                    .hypergeom_2f1(b.mid(), c.mid(), z.mid(), wp, RoundingMode::Down, &mut cc);
            let h = a
                .mid()
                .hypergeom_2f1(b.mid(), c.mid(), z.mid(), wp, RoundingMode::Up, &mut cc);
            return result_interval(OP, &l, &h, prec);
        }
        let (Some(ai), Some(bi), Some(ci), Some(zi)) = (
            endpoints(OP, a, prec)?,
            endpoints(OP, b, prec)?,
            endpoints(OP, c, prec)?,
            endpoints(OP, z, prec)?,
        ) else {
            return unbounded(OP, prec, strict);
        };
        // Positive corner region: series terms are nonnegative and monotone in each argument
        // (increasing in a, b, z; decreasing in c); all sixteen corners are evaluated so the
        // hull does not rely on the sign of any one monotonicity.
        let gauss = ci.0.sub_full_prec(&ai.1).sub_full_prec(&bi.1);
        let gauss_ok = cmp(&gauss, &num(0)) == Some(Ordering::Greater);
        if cmp(&ai.0, &num(0)) != Some(Ordering::Less)
            && cmp(&bi.0, &num(0)) != Some(Ordering::Less)
            && cmp(&ci.0, &num(0)) == Some(Ordering::Greater)
            && cmp(&zi.0, &num(0)) != Some(Ordering::Less)
            && (cmp(&zi.1, &num(1)) == Some(Ordering::Less) || gauss_ok)
        {
            if clip_above && !gauss_ok {
                return Err(resource(
                    OP,
                    "clipped above z = 1 without the Gauss condition (16.S4a.5)",
                ));
            }
            return corner_hull_hyp2f1(OP, &ai, &bi, &ci, &zi, wp, prec);
        }
        if clip_above {
            return Err(resource(
                OP,
                "clipped above z = 1 outside the positive corner region (16.S4a.5)",
            ));
        }
        let fifteen_sixteenths = num(15).ldexp_w(-4, 64, RoundingMode::Down);
        if cmp(&zi.0, &neg_num(&fifteen_sixteenths)) != Some(Ordering::Less)
            && cmp(&zi.1, &fifteen_sixteenths) != Some(Ordering::Greater)
        {
            let sum = pfq_series(
                OP,
                &[clone_ball(a, wp)?, clone_ball(b, wp)?],
                &[clone_ball(c, wp)?],
                z,
                wp,
                SeriesMode::UnitDisk,
                None,
            )?;
            return ball_to_prec(OP, &sum, prec);
        }
        if cmp(&zi.0, &num(-15)) != Some(Ordering::Less)
            && cmp(&zi.1, &num(-1).ldexp_w(-1, 64, RoundingMode::Down)) != Some(Ordering::Greater)
        {
            let v = hyp2f1_pfaff(OP, a, b, c, z, wp)?;
            return ball_to_prec(OP, &v, prec);
        }
        if cmp(&zi.1, &num(-15)) != Some(Ordering::Greater) {
            let v = hyp2f1_connection(OP, a, b, c, z, wp)?;
            return ball_to_prec(OP, &v, prec);
        }
        Err(resource(
            OP,
            "non-exact ball outside the certified regions (16.S4a.5)",
        ))
    }
}

/// Hull of the sixteen directed corner values in the positive corner region, `z` clipped at 1.
fn corner_hull_hyp2f1(
    op: &'static str,
    ai: &Interval,
    bi: &Interval,
    ci: &Interval,
    zi: &Interval,
    wp: Precision,
    prec: Precision,
) -> BoundResult<Ball> {
    let z_hi = min_num(copy_num(&zi.1), num(1));
    let mut cc = consts(op)?;
    let mut l: Option<ExactNum> = None;
    let mut h: Option<ExactNum> = None;
    for av in [&ai.0, &ai.1] {
        for bv in [&bi.0, &bi.1] {
            for cv in [&ci.0, &ci.1] {
                for zv in [&zi.0, &z_hi] {
                    let down = av.hypergeom_2f1(bv, cv, zv, wp, RoundingMode::Down, &mut cc);
                    let up = av.hypergeom_2f1(bv, cv, zv, wp, RoundingMode::Up, &mut cc);
                    if down.is_nan() || up.is_nan() {
                        return Err(resource(op, "kernel returned NaN at a corner"));
                    }
                    l = Some(match l {
                        None => down,
                        Some(v) => min_num(v, down),
                    });
                    h = Some(match h {
                        None => up,
                        Some(v) => max_num(v, up),
                    });
                }
            }
        }
    }
    match (l, h) {
        (Some(l), Some(h)) => result_interval(op, &l, &h, prec),
        _ => Err(resource(op, "corner hull")),
    }
}

/// Pfaff transformation `2F1(a,b;c;z) = (1-z)^-a 2F1(a,c-b;c;z/(z-1))` composed from certified
/// balls at `wp`, for `-15 <= z <= -1/2` so `w = z/(z-1)` lies in `[1/3, 15/16]`.
fn hyp2f1_pfaff(
    op: &'static str,
    a: &Ball,
    b: &Ball,
    c: &Ball,
    z: &Ball,
    wp: Precision,
) -> BoundResult<Ball> {
    let one = Ball::exact(num(1), wp)?;
    let w = clone_ball(z, wp)?.div_w(&clone_ball(z, wp)?.sub_w(&one, wp)?, wp)?;
    let one_minus_z = Ball::exact(num(1), wp)?.sub_w(&clone_ball(z, wp)?, wp)?;
    let exponent = clone_ball(a, wp)?
        .negated()
        .mul_w(&ln_ball(&one_minus_z, wp).map_err(|e| e.with_op(op))?, wp)?;
    let prefactor = exp_ball(&exponent, wp).map_err(|e| e.with_op(op))?;
    let c_minus_b = clone_ball(c, wp)?.sub_w(&clone_ball(b, wp)?, wp)?;
    let inner = pfq_series(
        op,
        &[clone_ball(a, wp)?, c_minus_b],
        &[clone_ball(c, wp)?],
        &w,
        wp,
        SeriesMode::UnitDisk,
        None,
    )?;
    prefactor.mul_w(&inner, wp).map_err(|e| e.with_op(op))
}

/// A certified `Gamma(x)` ball at `wp` for the connection formula; a gamma `Domain` (argument
/// reaching a pole the caller already excluded on outward endpoints) becomes `Resource`, since
/// the hypergeometric value itself may be defined.
fn gamma_ball(op: &'static str, x: &Ball, wp: Precision) -> BoundResult<Ball> {
    clone_ball(x, wp)?
        .gamma(wp, &DomainPolicy::Strict)
        .map_err(|e| {
            if matches!(e, BoundError::Domain { .. }) {
                resource(op, "connection gamma argument reaches a pole (16.S4a.5)")
            } else {
                e.with_op(op)
            }
        })
}

/// `1/z` connection formula (DLMF 15.8.2) for `z <= -15`, composed from certified gamma balls
/// (slice S4c), `exp(-a ln(-z))` / `exp(-b ln(-z))`, and own series at `1/z` in `[-1/15, 0)`.
/// Stated conditions, checked here: every gamma argument (`c`, `b-a`, `b`, `c-a`, `a-b`, `a`,
/// `c-b`) excludes non-positive integers and `a - b` contains no integer; failure is
/// `Resource`. Gamma composition runs at `wp`, so within 64 bits of the ceiling this region is
/// `Resource` (16.S4a.5).
fn hyp2f1_connection(
    op: &'static str,
    a: &Ball,
    b: &Ball,
    c: &Ball,
    z: &Ball,
    wp: Precision,
) -> BoundResult<Ball> {
    let b_minus_a = clone_ball(b, wp)?.sub_w(&clone_ball(a, wp)?, wp)?;
    let a_minus_b = clone_ball(a, wp)?.sub_w(&clone_ball(b, wp)?, wp)?;
    let c_minus_a = clone_ball(c, wp)?.sub_w(&clone_ball(a, wp)?, wp)?;
    let c_minus_b = clone_ball(c, wp)?.sub_w(&clone_ball(b, wp)?, wp)?;
    for x in [c, &b_minus_a, b, &c_minus_a, &a_minus_b, a, &c_minus_b] {
        if contains_nonpos_int(op, x) {
            return Err(resource(
                op,
                "connection gamma argument contains a non-positive integer (16.S4a.5)",
            ));
        }
    }
    match endpoints(op, &a_minus_b, 64)? {
        Some((lo, hi)) if !interval_contains_int(&lo, &hi) => {}
        _ => {
            return Err(resource(
                op,
                "connection requires a - b to contain no integer (16.S4a.5)",
            ))
        }
    }
    let g_c = gamma_ball(op, c, wp)?;
    let pref1 = clone_ball(&g_c, wp)?
        .mul_w(&gamma_ball(op, &b_minus_a, wp)?, wp)?
        .div_w(&gamma_ball(op, b, wp)?, wp)?
        .div_w(&gamma_ball(op, &c_minus_a, wp)?, wp)?;
    let pref2 = g_c
        .mul_w(&gamma_ball(op, &a_minus_b, wp)?, wp)?
        .div_w(&gamma_ball(op, a, wp)?, wp)?
        .div_w(&gamma_ball(op, &c_minus_b, wp)?, wp)?;
    let inv_z = Ball::exact(num(1), wp)?.div_w(&clone_ball(z, wp)?, wp)?;
    let neg_z = clone_ball(z, wp)?.negated();
    let ln_neg_z = ln_ball(&neg_z, wp).map_err(|e| e.with_op(op))?;
    let pow_a = exp_ball(&clone_ball(a, wp)?.negated().mul_w(&ln_neg_z, wp)?, wp)
        .map_err(|e| e.with_op(op))?;
    let pow_b = exp_ball(
        &clone_ball(b, wp)?
            .negated()
            .mul_w(&clone_ball(&ln_neg_z, wp)?, wp)?,
        wp,
    )
    .map_err(|e| e.with_op(op))?;
    let a_minus_c1 = clone_ball(a, wp)?
        .sub_w(&clone_ball(c, wp)?, wp)?
        .add_w(&Ball::exact(num(1), wp)?, wp)?;
    let a_minus_b1 = clone_ball(&a_minus_b, wp)?.add_w(&Ball::exact(num(1), wp)?, wp)?;
    let b_minus_c1 = clone_ball(b, wp)?
        .sub_w(&clone_ball(c, wp)?, wp)?
        .add_w(&Ball::exact(num(1), wp)?, wp)?;
    let b_minus_a1 = clone_ball(&b_minus_a, wp)?.add_w(&Ball::exact(num(1), wp)?, wp)?;
    let series1 = pfq_series(
        op,
        &[clone_ball(a, wp)?, a_minus_c1],
        &[a_minus_b1],
        &inv_z,
        wp,
        SeriesMode::UnitDisk,
        None,
    )?;
    let series2 = pfq_series(
        op,
        &[clone_ball(b, wp)?, b_minus_c1],
        &[b_minus_a1],
        &inv_z,
        wp,
        SeriesMode::UnitDisk,
        None,
    )?;
    let term1 = pref1.mul_w(&pow_a, wp)?.mul_w(&series1, wp)?;
    let term2 = pref2.mul_w(&pow_b, wp)?.mul_w(&series2, wp)?;
    term1.add_w(&term2, wp).map_err(|e| e.with_op(op))
}

/// Stated parameter-count cap for `hyp_pfq` (16.S4a.6).
const MAX_PFQ_PARAMS: usize = 64;

impl Ball {
    /// Generalised hypergeometric function `pFq(a; b; self)` (CONTRACT 16.S4a.6), `self` is
    /// `z`, parameter counts at most 64 each (stated cap, `Resource` above). The num
    /// `hypergeom_pfq`/`hypergeom_0f1`/`hypergeom_1f1` kernels are documented
    /// `Accuracy: unspecified`, so no directed kernel value is ever trusted here: every region
    /// is the own series with the proven tail bound of 16.S4a.5, an exact identity, or a stated
    /// refusal. Exact specials `z = 0` or any `a_i = 0` return exactly `1` at every valid
    /// `prec`. A terminating exact `a_i = -n` (`n <= 4096`) is the finite polynomial series at
    /// any `p`, `q`, `z`, with denominator pole rules for the poles actually divided by.
    /// `0F0` is `exp(z)`; `1F0` is `(1-z)^-a` by exact identity (integer `a >= 1` at any `z`
    /// ball not containing 1, otherwise the stated real domain `z < 1`). `p <= q` (including
    /// `0F1`, `1F1`) is entire and encloses by series at any bounded ball. `p = q + 1`, `q >= 1`
    /// encloses by series only for `|z| <= 15/16`; continuation outside the unit disk and the
    /// near-1 region are deferred (`Resource`, use [`Ball::hyp2f1`] for `2F1`, whose kernel is
    /// correctly rounded). `p > q + 1` non-terminating diverges except at `z = 0`: a ball
    /// missing 0 is `Domain` under both policies, one containing 0 is `Domain` under `Strict`
    /// and exactly `1` under `Clip` (the clipped intersection is `{0}`).
    ///
    /// # Errors
    /// `InvalidArgument` when `prec` is outside `MIN_PRECISION..=MAX_PRECISION` (checked first);
    /// `Domain` per `policy`; `Resource` at the ceiling, above the parameter cap, and in the
    /// stated deferred regions.
    pub fn hyp_pfq(
        &self,
        a: &[Ball],
        b: &[Ball],
        prec: Precision,
        policy: &DomainPolicy,
    ) -> BoundResult<Ball> {
        const OP: &str = "Ball::hyp_pfq";
        let z = self;
        check_prec(OP, prec)?;
        let strict = is_strict(policy);
        if a.len() > MAX_PFQ_PARAMS || b.len() > MAX_PFQ_PARAMS {
            return Err(resource(OP, "parameter count above 64 (16.S4a.6)"));
        }
        if exact_point(z, 0) || a.iter().any(|x| exact_point(x, 0)) {
            return Ball::exact(num(1), prec);
        }
        let terms: Vec<usize> = a.iter().filter_map(terminating_n).collect();
        if let Some(n) = terms.iter().min() {
            let n = *n;
            for x in b {
                if exact_nonpos_int(x) && contains_terminating_pole(OP, x, n) {
                    return Err(domain(
                        OP,
                        "denominator pole divided by the terminating series",
                    ));
                }
                if contains_terminating_pole(OP, x, n) {
                    return unbounded(OP, prec, strict);
                }
            }
            let wp = working_prec(OP, prec)?;
            let a_wp: Vec<Ball> = a
                .iter()
                .map(|x| clone_ball(x, wp))
                .collect::<BoundResult<Vec<Ball>>>()?;
            let b_wp: Vec<Ball> = b
                .iter()
                .map(|x| clone_ball(x, wp))
                .collect::<BoundResult<Vec<Ball>>>()?;
            let sum = pfq_series(OP, &a_wp, &b_wp, z, wp, SeriesMode::Entire, Some(n))?;
            return ball_to_prec(OP, &sum, prec);
        }
        if a.iter().any(exact_nonpos_int) {
            return Err(resource(
                OP,
                "terminating parameter beyond the stated cap (16.S4a.6)",
            ));
        }
        for x in b {
            if exact_nonpos_int(x) {
                return Err(domain(
                    OP,
                    "denominator parameter is a non-positive integer",
                ));
            }
            if contains_nonpos_int(OP, x) {
                return unbounded(OP, prec, strict);
            }
        }
        let (p, q) = (a.len(), b.len());
        if p > q.saturating_add(1) {
            let (lo_sign, hi_sign) = endpoint_signs(z, 0);
            if lo_sign != Ordering::Greater && hi_sign != Ordering::Less {
                if strict {
                    return Err(domain(OP, "divergent p > q + 1 containing z = 0"));
                }
                return Ball::exact(num(1), prec);
            }
            return Err(domain(OP, "divergent p > q + 1 away from z = 0"));
        }
        let wp = working_prec(OP, prec)?;
        if p == 0 && q == 0 {
            let v = exp_ball(z, wp).map_err(|e| e.with_op(OP))?;
            return ball_to_prec(OP, &v, prec);
        }
        if p == 1 && q == 0 {
            let a0 = a.first().ok_or_else(|| resource(OP, "1F0 parameter"))?;
            let v = hyp_1f0(OP, z, a0, wp, strict, prec)?;
            return ball_to_prec(OP, &v, prec);
        }
        if p <= q {
            if z.rad().is_infinity() || a.iter().chain(b.iter()).any(|x| x.rad().is_infinity()) {
                return unbounded(OP, prec, strict);
            }
            let a_wp: Vec<Ball> = a
                .iter()
                .map(|x| clone_ball(x, wp))
                .collect::<BoundResult<Vec<Ball>>>()?;
            let b_wp: Vec<Ball> = b
                .iter()
                .map(|x| clone_ball(x, wp))
                .collect::<BoundResult<Vec<Ball>>>()?;
            let sum = pfq_series(OP, &a_wp, &b_wp, z, wp, SeriesMode::Entire, None)?;
            return ball_to_prec(OP, &sum, prec);
        }
        // p = q + 1, q >= 1: series region only; continuation deferred.
        let (z_lo_sign, z_hi_sign) = endpoint_signs(z, 1);
        if z_lo_sign == Ordering::Greater {
            return Err(domain(OP, "z past the branch cut (z > 1)"));
        }
        if z_hi_sign == Ordering::Greater {
            if strict {
                return Err(domain(OP, "z reaches past the branch cut (z > 1)"));
            }
            return Err(resource(
                OP,
                "clipped above z = 1 is deferred for hyp_pfq (16.S4a.6)",
            ));
        }
        let Some((z_lo, z_hi)) = endpoints(OP, z, prec)? else {
            return unbounded(OP, prec, strict);
        };
        let bound = num(15).ldexp_w(-4, 64, RoundingMode::Down);
        if cmp(&z_lo, &neg_num(&bound)) == Some(Ordering::Less)
            || cmp(&z_hi, &bound) == Some(Ordering::Greater)
        {
            return Err(resource(
                OP,
                "continuation and near-1 regions are deferred for hyp_pfq (16.S4a.6)",
            ));
        }
        if a.iter().chain(b.iter()).any(|x| x.rad().is_infinity()) {
            return unbounded(OP, prec, strict);
        }
        let a_wp: Vec<Ball> = a
            .iter()
            .map(|x| clone_ball(x, wp))
            .collect::<BoundResult<Vec<Ball>>>()?;
        let b_wp: Vec<Ball> = b
            .iter()
            .map(|x| clone_ball(x, wp))
            .collect::<BoundResult<Vec<Ball>>>()?;
        let sum = pfq_series(OP, &a_wp, &b_wp, z, wp, SeriesMode::UnitDisk, None)?;
        ball_to_prec(OP, &sum, prec)
    }
}

/// `1F0(a; z) = (1-z)^-a` at working precision `wp` (16.S4a.6). Exact `z = 1` is `Domain`
/// under both policies. An exact integer `a >= 1` is `1 / (1-z)^a` at any `z` ball not
/// containing 1. Otherwise the stated real domain is `z < 1` by `exp(-a ln(1-z))`
/// composition. Unbounded outcomes are returned at `wp` for the caller to re-express.
fn hyp_1f0(
    op: &'static str,
    z: &Ball,
    a: &Ball,
    wp: Precision,
    strict: bool,
    prec: Precision,
) -> BoundResult<Ball> {
    if exact_point(z, 1) {
        return Err(domain(op, "1F0 pole at z = 1"));
    }
    let (lo_sign, hi_sign) = endpoint_signs(z, 1);
    let contains_one = lo_sign != Ordering::Greater && hi_sign != Ordering::Less;
    if a.rad().is_zero() && a.mid().is_int() && cmp(a.mid(), &num(0)) == Some(Ordering::Greater) {
        if contains_one {
            return unbounded(op, prec, strict).and_then(|b| ball_to_prec(op, &b, wp));
        }
        let v = a
            .mid()
            .to_u64(RoundingMode::None)
            .map_err(|_| resource(op, "1F0 integer parameter beyond u64"))?;
        let one_minus_z = Ball::exact(num(1), wp)?.sub_w(&clone_ball(z, wp)?, wp)?;
        let power = one_minus_z.powi(v, wp).map_err(|e| e.with_op(op))?;
        return Ball::exact(num(1), wp)?
            .div_w(&power, wp)
            .map_err(|e| e.with_op(op));
    }
    if lo_sign != Ordering::Less {
        return Err(domain(op, "1F0 stated real domain is z < 1"));
    }
    if contains_one {
        return unbounded(op, prec, strict).and_then(|b| ball_to_prec(op, &b, wp));
    }
    if z.rad().is_infinity() || a.rad().is_infinity() {
        return unbounded(op, prec, strict).and_then(|b| ball_to_prec(op, &b, wp));
    }
    let one_minus_z = Ball::exact(num(1), wp)?.sub_w(&clone_ball(z, wp)?, wp)?;
    let exponent = clone_ball(a, wp)?
        .negated()
        .mul_w(&ln_ball(&one_minus_z, wp).map_err(|e| e.with_op(op))?, wp)?;
    exp_ball(&exponent, wp).map_err(|e| e.with_op(op))
}

/// In-module checks of private helpers (mutate.sh runs only integration suites, so these back
/// the harness, they do not replace it).
#[cfg(test)]
mod slice_hypergeom_unit {
    use super::{contains_nonpos_int, interval_contains_int, num, result_interval, Ball, Mag};
    use crate::enclosure::Enclosure;
    use crate::tri::Tri;

    /// The ball from `result_interval` contains its certified `[l, h]`, here `l = -1`,
    /// `h = -1 + k/7` at 400 bits, where `mid - l` needs more than 64 bits.
    #[test]
    fn result_interval_contains_endpoints() -> Result<(), String> {
        use zenith_float_num::RoundingMode;
        let mut bad = Vec::new();
        // no-source: hand-chosen inputs as in slice S3; the expected outcome is the enclosure
        // property, not a computed number.
        for prec in [2, 53, 100, 300] {
            for k in 1..17 {
                let l = num(-1);
                let h = num(k)
                    .div(&num(7), 400, RoundingMode::Down)
                    .sub_full_prec(&num(1));
                match result_interval("Ball::ei", &l, &h, prec) {
                    Ok(b) if b.contains(&l) == Tri::True && b.contains(&h) == Tri::True => {}
                    got => bad.push(format!("prec {} k {}: {:?}", prec, k, got)),
                }
            }
        }
        if bad.is_empty() {
            Ok(())
        } else {
            Err(format!("{} lose an endpoint", bad.len()))
        }
    }

    #[test]
    fn contains_nonpos_int_exact_touches() -> Result<(), String> {
        use zenith_float_num::RoundingMode;
        let mag =
            |e: i64| Mag::finite(0x8000_0000_0000_0000, e).map_err(|err| format!("{:?}", err));
        let mk = |m: i64, e: i64| -> Result<Ball, String> {
            Ball::from_mid_rad(num(m), mag(e)?, 53).map_err(|err| format!("{:?}", err))
        };
        // [0, 2] contains 0; [1, 3] does not; exact -1 does; [-7/4, -5/4] does not.
        if !contains_nonpos_int("test", &mk(1, 1)?) {
            return Err("[0, 2] should contain 0".to_string());
        }
        if contains_nonpos_int("test", &mk(2, 1)?) {
            return Err("[1, 3] should not contain a non-positive integer".to_string());
        }
        let exact_neg_one =
            Ball::from_mid_rad(num(-1), Mag::zero(), 53).map_err(|err| format!("{:?}", err))?;
        if !contains_nonpos_int("test", &exact_neg_one) {
            return Err("exact -1 should contain itself".to_string());
        }
        let mid = num(-3).ldexp(-1, 64, RoundingMode::ToEven);
        let b = Ball::from_mid_rad(mid, mag(-1)?, 53).map_err(|err| format!("{:?}", err))?;
        if contains_nonpos_int("test", &b) {
            return Err("[-7/4, -5/4] should not contain an integer".to_string());
        }
        if !interval_contains_int(&num(-3).ldexp(-1, 64, RoundingMode::ToEven), &num(-1)) {
            return Err("[-3/2, -1] should contain -1".to_string());
        }
        if interval_contains_int(
            &num(-7).ldexp(-2, 64, RoundingMode::ToEven),
            &num(-5).ldexp(-2, 64, RoundingMode::ToEven),
        ) {
            return Err("[-7/4, -5/4] should not contain an integer".to_string());
        }
        Ok(())
    }
}
