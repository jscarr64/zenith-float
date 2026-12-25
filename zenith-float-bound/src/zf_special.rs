//! Slice S4c: special functions on `Ball` (CONTRACT 16.S4c.1 onward), taken live family by family:
//! gamma family first (`gamma`, `ln_gamma`, `digamma`, `beta`), then erf/zeta, Bessel, elliptic/Carlson
//! and polylog in later commits of this slice. Lambert W is slice S4b (`src/carlson.rs`), already live.
//!
//! Owner: slice S4c. Only that slice edits this file.
//! Every enclosure is certified, never heuristic. The methods, per family, are: directed-rounding
//! endpoint or corner evaluation through a zenith-float-num kernel documented `Accuracy:
//! correctly-rounded` for a function monotone in each argument on the (clipped) input rectangle;
//! subdivision with a proven second-derivative bound where the function oscillates; composition of
//! certified ball operations where an exact identity reduces the function to live ball operations;
//! Carlson duplication with a proven remainder bound; and own series with a proven tail bound where
//! the num kernel is documented `Accuracy: unspecified` (zeta, polylog), so its directed values are
//! never trusted. A function or region that none of these certifies is refused plainly (`Resource`
//! or a stated domain restriction in CONTRACT 16.S4c), never enclosed with a guessed radius.
//! Contract text: `docs/CONTRACT.md` section "Slice S4c"; harness rows:
//! `tests/harness/slice_zf_special.rs`; goldens: `tests/goldens/slices/zf_special/`;
//! mutants: `tools/mutants/manifest.d/zf_special.txt`.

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
/// Guard bits of the working precision over `prec` (16.S4c.2, as 16.S3.2). Kernel evaluations run at
/// `prec + GUARD_BITS`; zenith-float-num has no working-width special-function forms, so a working
/// width above `MAX_PRECISION` is an honest `Resource`, never a capped or wrong value.
const GUARD_BITS: Precision = 64;
/// Endpoints `m +- r` are computed exactly when the exponents of `m` and `r` differ by at most this;
/// otherwise they are rounded outward at `prec + 2 * GUARD_BITS` bits (as in slices S3/S4b).
const EXACT_GAP: i64 = 1 << 16;
/// `0.1b` as a `Mag`/`from_mag_parts` mantissa.
const TOP: u64 = 0x8000_0000_0000_0000;
/// Sign-precision cap for derivative-sign decisions: signs are evaluated at doubling precision from
/// 128 bits to this cap; a sign still undecided there is treated as an extremum/pole that cannot be
/// excluded (CONTRACT 10.2d), with the documented fallback of each family.
const SIGN_CAP: Precision = 1 << 16;

/// The correctly rounded kernels of this slice, evaluated with directed rounding at the working
/// precision. Every kernel named here is documented `Accuracy: correctly-rounded` in
/// zenith-float-num, so `f_down(x) <= f(x) <= f_up(x)` holds exactly. The unspecified-accuracy
/// kernels (`riemann_zeta`, `hurwitz_zeta`, `polygamma`, `polylog`) are deliberately absent.
#[derive(Debug, PartialEq, Eq)]
enum Kernel {
    Gamma,
    LnGamma,
    Digamma,
    Exp,
}

impl Kernel {
    fn eval(&self, x: &ExactNum, wp: Precision, rm: RoundingMode, cc: &mut Consts) -> ExactNum {
        match self {
            Kernel::Gamma => x.gamma(wp, rm, cc),
            Kernel::LnGamma => x.ln_gamma(wp, rm, cc),
            Kernel::Digamma => x.digamma(wp, rm, cc),
            Kernel::Exp => x.exp(wp, rm, cc),
        }
    }
}

impl Ball {
    /// Gamma function `Gamma(self)` (CONTRACT 16.S4c.3), domain the reals minus the non-positive
    /// integers (poles). A ball containing a pole is `Domain` under `Strict` and the all-reals ball
    /// under `Clip` (the image is unbounded in both directions at a pole, 10.2a); an exact pole
    /// point is `Domain` under both policies. On a pole-free interval `Gamma` has at most one
    /// extremum (where `digamma` vanishes, `digamma` being increasing there): the enclosure is
    /// directed endpoint evaluation when the sign of `digamma` at an endpoint proves monotonicity,
    /// else endpoint evaluation plus the extremum bracketed by bisection on the sign of `digamma`
    /// and bounded by `sup |Gamma'| = sup |Gamma| * sup |digamma|` on the bracket. `Gamma(1)` and
    /// `Gamma(2)` are exactly `1` at every valid `prec`.
    ///
    /// # Errors
    /// `InvalidArgument` when `prec` is outside `MIN_PRECISION..=MAX_PRECISION` (checked first);
    /// `Domain` per `policy`; `Resource` when the working precision `prec + 64` exceeds
    /// `MAX_PRECISION` and no exact value or domain outcome applies (16.S4c.2).
    pub fn gamma(&self, prec: Precision, policy: &DomainPolicy) -> BoundResult<Ball> {
        gamma_like("Ball::gamma", false, self, prec, policy)
    }

    /// `ln |Gamma(self)|` (CONTRACT 16.S4c.3); domain, pole rules and enclosure method as
    /// [`Ball::gamma`], with `sup |digamma|` as the extremum Lipschitz bound. `ln_gamma(1)` and
    /// `ln_gamma(2)` are exactly `0`.
    ///
    /// # Errors
    /// As [`Ball::gamma`].
    pub fn ln_gamma(&self, prec: Precision, policy: &DomainPolicy) -> BoundResult<Ball> {
        gamma_like("Ball::ln_gamma", true, self, prec, policy)
    }

    /// Digamma `psi(self) = Gamma'(self) / Gamma(self)` (CONTRACT 16.S4c.3), domain the reals minus
    /// the non-positive integers. `psi` is increasing on every pole-free interval (`psi'` is the
    /// trigamma function, positive wherever defined), so the enclosure is directed endpoint
    /// evaluation. Pole rules as [`Ball::gamma`].
    ///
    /// # Errors
    /// As [`Ball::gamma`].
    pub fn digamma(&self, prec: Precision, policy: &DomainPolicy) -> BoundResult<Ball> {
        const OP: &str = "Ball::digamma";
        check_prec(OP, prec)?;
        if exact_pole(self) {
            return Err(domain(OP, "digamma pole at a non-positive integer"));
        }
        if contains_pole(self) {
            return unbounded(OP, prec, is_strict(policy));
        }
        let wp = working_prec(OP, prec)?;
        let Some((lo, hi)) = endpoints(OP, self, prec)? else {
            return unbounded(OP, prec, is_strict(policy));
        };
        let mut cc = consts(OP)?;
        let l = Kernel::Digamma.eval(&lo, wp, RoundingMode::Down, &mut cc);
        let h = Kernel::Digamma.eval(&hi, wp, RoundingMode::Up, &mut cc);
        result_interval(OP, &l, &h, prec)
    }

    /// Beta function `B(self, other) = Gamma(self) Gamma(other) / Gamma(self + other)` for
    /// `self > 0`, `other > 0` (CONTRACT 16.S4c.3), enclosed by the exact identity
    /// `exp(ln_gamma(self) + ln_gamma(other) - ln_gamma(self + other))` composed from the certified
    /// ball operations of this slice (the num `beta` kernel carries no accuracy line, so it is not
    /// trusted). An argument ball missing `(0, inf)` is `Domain` under both policies; one reaching
    /// `0` is `Domain` under `Strict` and all reals under `Clip` (`B(a, b)` is unbounded as
    /// `a -> 0+` at any fixed `b > 0`). `B(1, b) = 1 / b` and `B(a, 1) = 1 / a` go through ball
    /// inversion, so `B(1, 1)` is exactly `1`. Negative arguments (analytic continuation) are a
    /// stated domain restriction of this slice, not silently enclosed.
    ///
    /// # Errors
    /// `InvalidArgument` for a bad `prec` (checked first); `Domain` per `policy`; `Resource` at the
    /// ceiling (16.S4c.2).
    pub fn beta(&self, other: &Ball, prec: Precision, policy: &DomainPolicy) -> BoundResult<Ball> {
        const OP: &str = "Ball::beta";
        check_prec(OP, prec)?;
        let strict = is_strict(policy);
        for x in [self, other] {
            let (lo_sign, hi_sign) = endpoint_signs(x, 0);
            if hi_sign != Ordering::Greater {
                return Err(domain(OP, "an argument ball misses (0, inf)"));
            }
            if lo_sign != Ordering::Greater {
                return unbounded(OP, prec, strict);
            }
        }
        if exact_point(self, 1) {
            return clone_ball(other, prec)?.inv(prec);
        }
        if exact_point(other, 1) {
            return clone_ball(self, prec)?.inv(prec);
        }
        let wp = working_prec(OP, prec)?;
        let a = ln_gamma_ball(self, wp)?;
        let b = ln_gamma_ball(other, wp)?;
        let sum = clone_ball(self, wp)?.add_w(other, wp)?;
        let c = ln_gamma_ball(&sum, wp)?;
        let t = a.add_w(&b, wp)?.sub_w(&c, wp)?;
        let e = exp_ball(&t, wp)?;
        ball_to_prec(OP, &e, prec)
    }
}

/// `gamma` (`ln` false) or `ln_gamma` (`ln` true) at public `prec` (16.S4c.3).
fn gamma_like(
    op: &'static str,
    ln: bool,
    x: &Ball,
    prec: Precision,
    policy: &DomainPolicy,
) -> BoundResult<Ball> {
    check_prec(op, prec)?;
    if exact_pole(x) {
        return Err(domain(op, "gamma pole at a non-positive integer"));
    }
    if x.rad().is_zero()
        && (cmp(x.mid(), &num(1)) == Some(Ordering::Equal)
            || cmp(x.mid(), &num(2)) == Some(Ordering::Equal))
    {
        return Ball::exact(num(if ln { 0 } else { 1 }), prec);
    }
    if contains_pole(x) {
        return unbounded(op, prec, is_strict(policy));
    }
    let wp = working_prec(op, prec)?;
    let b = gamma_ball(op, ln, x, wp)?;
    ball_to_prec(op, &b, prec)
}

/// `ln |Gamma(x)|` as a ball at working precision `wp` (the caller checked the ceiling and the
/// domain: `x` is pole-free). Used by `beta` composition.
fn ln_gamma_ball(x: &Ball, wp: Precision) -> BoundResult<Ball> {
    gamma_ball("Ball::ln_gamma", true, x, wp)
}

/// The certified `gamma`/`ln_gamma` ball at working precision `wp` over a pole-free ball `x`.
fn gamma_ball(op: &'static str, ln: bool, x: &Ball, wp: Precision) -> BoundResult<Ball> {
    let kernel = if ln { Kernel::LnGamma } else { Kernel::Gamma };
    let Some((lo, hi)) = endpoints(op, x, wp)? else {
        return Ball::all_reals(wp);
    };
    let mut cc = consts(op)?;
    let lo_down = kernel.eval(&lo, wp, RoundingMode::Down, &mut cc);
    let lo_up = kernel.eval(&lo, wp, RoundingMode::Up, &mut cc);
    let hi_down = kernel.eval(&hi, wp, RoundingMode::Down, &mut cc);
    let hi_up = kernel.eval(&hi, wp, RoundingMode::Up, &mut cc);
    if cmp(&lo, &hi) == Some(Ordering::Equal) {
        return result_interval(op, &lo_down, &lo_up, wp);
    }
    let sign_lo = kernel_sign(&Kernel::Digamma, &lo, &mut cc);
    let sign_hi = kernel_sign(&Kernel::Digamma, &hi, &mut cc);
    // ln|Gamma|' = digamma; Gamma' = Gamma * digamma, so Gamma's direction also needs its sign
    // (constant on a pole-free interval, read off the directed endpoint value).
    let gamma_positive = ln || (!lo_down.is_negative() && !lo_down.is_zero());
    let gamma_negative = !ln && lo_up.is_negative();
    if sign_lo == Some(Ordering::Greater) && gamma_positive {
        return result_interval(op, &lo_down, &hi_up, wp);
    }
    if sign_lo == Some(Ordering::Greater) && gamma_negative {
        return result_interval(op, &hi_down, &lo_up, wp);
    }
    if sign_hi == Some(Ordering::Less) && gamma_positive {
        return result_interval(op, &hi_down, &lo_up, wp);
    }
    if sign_hi == Some(Ordering::Less) && gamma_negative {
        return result_interval(op, &lo_down, &hi_up, wp);
    }
    // One extremum inside (a minimum of |Gamma|, hence of ln|Gamma| and the extremum of Gamma
    // nearest zero): bracket it by bisection on the sign of digamma. The value error over the
    // bracket is quadratic in its width (sup |digamma| on the bracket shrinks with the width),
    // so bisecting to about wp/2 bits below the scale settles the extremum at wp bits.
    let (mut a, mut b) = (copy_num(&lo), copy_num(&hi));
    let scale_exp = [lo.exponent(), hi.exponent(), Some(1)]
        .into_iter()
        .flatten()
        .max()
        .unwrap_or(1);
    let half_wp = i64::try_from(wp / 2).unwrap_or(i64::MAX);
    let target_exp = scale_exp
        .checked_sub(half_wp)
        .and_then(|e| e.checked_sub(16))
        .unwrap_or(i64::MIN);
    let max_iter = wp.saturating_add(256);
    for _ in 0..max_iter {
        let width = b.sub_full_prec(&a);
        if width.is_zero() || width.exponent().is_some_and(|e| e <= target_exp) {
            break;
        }
        let mid = a
            .add_full_prec(&b)
            .ldexp_w(-1, wp.saturating_add(128), MID_RM);
        if cmp(&a, &mid) != Some(Ordering::Less) || cmp(&mid, &b) != Some(Ordering::Less) {
            break;
        }
        match kernel_sign(&Kernel::Digamma, &mid, &mut cc) {
            Some(Ordering::Less) => a = mid,
            Some(Ordering::Greater) => b = mid,
            Some(Ordering::Equal) | None => break,
        }
    }
    let a_down = kernel.eval(&a, wp, RoundingMode::Down, &mut cc);
    let a_up = kernel.eval(&a, wp, RoundingMode::Up, &mut cc);
    let b_down = kernel.eval(&b, wp, RoundingMode::Down, &mut cc);
    let b_up = kernel.eval(&b, wp, RoundingMode::Up, &mut cc);
    // sup |digamma| on [a, b] (digamma increasing): the larger endpoint magnitude, directed up.
    let psi_a_down = Kernel::Digamma.eval(&a, wp, RoundingMode::Down, &mut cc);
    let psi_a_up = Kernel::Digamma.eval(&a, wp, RoundingMode::Up, &mut cc);
    let psi_b_down = Kernel::Digamma.eval(&b, wp, RoundingMode::Down, &mut cc);
    let psi_b_up = Kernel::Digamma.eval(&b, wp, RoundingMode::Up, &mut cc);
    let sup_psi = [psi_a_down, psi_a_up, psi_b_down, psi_b_up]
        .into_iter()
        .fold(num(0), |acc, v| max_num(acc, abs_num(&v)));
    let width_up = round_w(&b.sub_full_prec(&a), wp, RoundingMode::Up);
    let lip = if ln {
        sup_psi
    } else {
        // sup |Gamma| on [a, b] is at an endpoint: ln|Gamma| is convex (its derivative digamma is
        // increasing), so |Gamma| is maximal at an end of the bracket.
        let sup_gamma = [
            copy_num(&a_down),
            copy_num(&a_up),
            copy_num(&b_down),
            copy_num(&b_up),
        ]
        .into_iter()
        .fold(num(0), |acc, v| max_num(acc, abs_num(&v)));
        sup_gamma.mul_w(&sup_psi, wp, RoundingMode::Up)
    };
    let err = lip.mul_w(&width_up, wp, RoundingMode::Up);
    let l = [lo_down, hi_down, a_down, b_down]
        .into_iter()
        .fold(None, |acc: Option<ExactNum>, v| {
            Some(match acc {
                None => v,
                Some(u) => min_num(u, v),
            })
        })
        .map(|v| v.sub_w(&err, wp, RoundingMode::Down));
    let h = [lo_up, hi_up, a_up, b_up]
        .into_iter()
        .fold(None, |acc: Option<ExactNum>, v| {
            Some(match acc {
                None => v,
                Some(u) => max_num(u, v),
            })
        })
        .map(|v| {
            if ln {
                v
            } else {
                v.add_w(&err, wp, RoundingMode::Up)
            }
        });
    match (l, h) {
        (Some(l), Some(h)) => result_interval(op, &l, &h, wp),
        _ => Err(resource(op, "extremum bracket")),
    }
}

/// An exact non-positive integer point (a gamma/digamma pole with empty clipped image).
fn exact_pole(x: &Ball) -> bool {
    x.rad().is_zero() && x.mid().is_int() && cmp(x.mid(), &num(0)) != Some(Ordering::Greater)
}

/// Whether the ball contains (or cannot be proved to exclude, 10.2d) a non-positive integer.
/// Decided on the outward-rounded endpoints, so a pole within one endpoint ulp of the ball counts
/// as contained; an infinite or out-of-range radius contains every pole.
fn contains_pole(x: &Ball) -> bool {
    let (lo_sign, hi_sign) = endpoint_signs(x, 0);
    if lo_sign == Ordering::Greater {
        return false;
    }
    if hi_sign != Ordering::Less {
        return true; // reaches 0 or above from at or below 0: 0 is in the ball
    }
    // Entirely below 0: a pole is present iff floor(hi) >= lo for the outward endpoints.
    match endpoints("Ball::gamma", x, 64) {
        Ok(Some((lo, hi))) => {
            let f = hi.floor_ref();
            cmp(&f, &lo) != Some(Ordering::Less)
        }
        Ok(None) | Err(_) => true,
    }
}

/// The exact point `x = v +- 0`.
fn exact_point(x: &Ball, v: i64) -> bool {
    x.rad().is_zero() && cmp(x.mid(), &num(v)) == Some(Ordering::Equal)
}

/// The decided sign of a kernel value at `x`, or `None` when undecided up to `SIGN_CAP`: positive
/// when the `Down` value is positive, negative when the `Up` value is negative (correct rounding
/// makes both tests exact).
fn kernel_sign(kernel: &Kernel, x: &ExactNum, cc: &mut Consts) -> Option<Ordering> {
    let mut wp: Precision = 128;
    loop {
        let down = kernel.eval(x, wp, RoundingMode::Down, cc);
        if finite(&down) && !down.is_zero() && !down.is_negative() {
            return Some(Ordering::Greater);
        }
        let up = kernel.eval(x, wp, RoundingMode::Up, cc);
        if finite(&up) && up.is_negative() {
            return Some(Ordering::Less);
        }
        if wp >= SIGN_CAP {
            return None;
        }
        wp = wp.checked_mul(2).map_or(SIGN_CAP, |w| w.min(SIGN_CAP));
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

/// The working precision `prec + GUARD_BITS`; `Resource` when it exceeds the ceiling (16.S4c.2).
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

/// `2^EXPONENT_MIN`, the widening for a radius below zenith-float's range (as in slice S4b): such
/// a radius is below `2^(EXPONENT_MIN - 63)`, so this only widens the ball.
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

/// In-module checks of private helpers (mutate.sh runs only integration suites, so these back the
/// harness, they do not replace it).
#[cfg(test)]
mod slice_zf_special_unit {
    use super::{contains_pole, num, result_interval, Ball, Mag};
    use crate::enclosure::Enclosure;
    use crate::tri::Tri;

    fn ball(m: i64, r: Mag) -> Result<Ball, String> {
        Ball::from_mid_rad(num(m), r, 53).map_err(|e| format!("Ball::from_mid_rad: {:?}", e))
    }

    /// Pole containment is decided exactly at touches: `1 +- 1` reaches the pole at 0, `2 +- 1`
    /// is pole-free, `-1 +- 0` is a pole, and `-2 +- 1` reaches both -1 and -3's neighbour -1.
    #[test]
    fn contains_pole_exact_touches() -> Result<(), String> {
        // no-source: hand-derived pole containment of the four balls named above.
        let one = || Mag::finite(0x8000_0000_0000_0000, 1).map_err(|e| format!("{:?}", e));
        let cases = [
            (ball(1, one()?)?, true),
            (ball(2, one()?)?, false),
            (ball(-1, Mag::zero())?, true),
            (ball(-2, one()?)?, true),
        ];
        for (x, want) in cases {
            if contains_pole(&x) != want {
                return Err(format!("{:?}: contains_pole != {}", x, want));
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
        // no-source: hand-chosen inputs as in slice S3; the expected outcome is the enclosure
        // property, not a computed number.
        for prec in [2, 53, 100, 300] {
            for k in 1..17 {
                let l = num(-1);
                let h = num(k)
                    .div(&num(7), 400, RoundingMode::Down)
                    .sub_full_prec(&num(1));
                match result_interval("Ball::gamma", &l, &h, prec) {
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
