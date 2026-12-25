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

/// A ball at working precision `wp` re-expressed at public `prec` through its outward endpoints.
fn ball_to_prec(op: &'static str, x: &Ball, prec: Precision) -> BoundResult<Ball> {
    match endpoints(op, x, prec)? {
        Some((lo, hi)) => result_interval(op, &lo, &hi, prec),
        None => Ball::all_reals(prec),
    }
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

/// In-module checks of private helpers (mutate.sh runs only integration suites, so these back
/// the harness, they do not replace it).
#[cfg(test)]
mod slice_hypergeom_unit {
    use super::{num, result_interval};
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
}
