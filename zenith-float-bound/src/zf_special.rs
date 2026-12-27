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

/// A directed interval `[lo, hi]` of exact endpoints.
type Interval = (ExactNum, ExactNum);

/// The correctly rounded kernels of this slice, evaluated with directed rounding at the working
/// precision. Every kernel named here is documented `Accuracy: correctly-rounded` in
/// zenith-float-num, so `f_down(x) <= f(x) <= f_up(x)` holds exactly. The unspecified-accuracy
/// kernels (`riemann_zeta`, `hurwitz_zeta`, `polygamma`, `polylog`) are deliberately absent.
#[derive(Debug, PartialEq, Eq)]
enum Kernel {
    Gamma,
    LnGamma,
    Digamma,
    Erf,
    Erfc,
    Exp,
    Ln,
    Atan,
    Atanh,
}

impl Kernel {
    fn eval(&self, x: &ExactNum, wp: Precision, rm: RoundingMode, cc: &mut Consts) -> ExactNum {
        match self {
            Kernel::Gamma => x.gamma(wp, rm, cc),
            Kernel::LnGamma => x.ln_gamma(wp, rm, cc),
            Kernel::Digamma => x.digamma(wp, rm, cc),
            Kernel::Erf => x.erf(wp, rm, cc),
            Kernel::Erfc => x.erfc(wp, rm, cc),
            Kernel::Exp => x.exp(wp, rm, cc),
            Kernel::Ln => x.ln(wp, rm, cc),
            Kernel::Atan => x.atan(wp, rm, cc),
            Kernel::Atanh => x.atanh(wp, rm, cc),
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

impl Ball {
    /// Error function `erf(self)` (CONTRACT 16.S4c.4); no domain restriction, so no `DomainPolicy`
    /// (16.S4c.1). Increasing, so the enclosure is directed endpoint evaluation; an unbounded
    /// radius is the exact hull `[-1, 1]`. `erf(0 +- 0)` is exactly `0 +- 0`.
    ///
    /// # Errors
    /// `InvalidArgument` for a bad `prec`; `Resource` at the ceiling (16.S4c.2), except the exact
    /// hull and `erf(0)`, which return at every valid `prec`.
    pub fn erf(&self, prec: Precision) -> BoundResult<Ball> {
        erf_like("Ball::erf", false, self, prec)
    }

    /// Complementary error function `erfc(self) = 1 - erf(self)` (CONTRACT 16.S4c.4); decreasing,
    /// enclosure as [`Ball::erf`], unbounded radius the exact hull `[0, 2]`, `erfc(0 +- 0)`
    /// exactly `1 +- 0`.
    ///
    /// # Errors
    /// As [`Ball::erf`].
    pub fn erfc(&self, prec: Precision) -> BoundResult<Ball> {
        erf_like("Ball::erfc", true, self, prec)
    }

    /// Riemann zeta `zeta(self)` for real `self` (CONTRACT 16.S4c.4), pole at `1`: an exact `1`
    /// is `Domain` under both policies, a ball containing `1` is `Domain` under `Strict` and all
    /// reals under `Clip`. The num `riemann_zeta` kernel is documented `Accuracy: unspecified`,
    /// so it is not trusted: for `s > 0`, `s != 1`, the enclosure is the Euler transform of the
    /// alternating eta series, `zeta(s) = eta(s) / (1 - 2^(1-s))` with
    /// `eta(s) = sum_n 2^-(n+1) (-1)^n Delta^n f(1)`, `f(k) = k^-s`, summed in ball arithmetic
    /// with the proven tail bound `2^-N` after `N` terms (`|Delta^n f(1)| <= 1` for `s > 0` by
    /// the integral representation of `k^-s`); for `s < 0` it is the functional equation
    /// `zeta(s) = 2^s pi^(s-1) sin(pi s / 2) Gamma(1 - s) zeta(1 - s)` composed from certified
    /// balls. `zeta(0) = -1/2` and `zeta(-2k) = 0` are exact at every valid `prec`. A non-exact
    /// ball containing `0` is `Resource`: the functional-equation factors `sin(pi s / 2)` and
    /// `zeta(1 - s)` are separately singular there and this slice does not certify their product
    /// across `0` (a stated uncertified region, 16.S4c.2). Hurwitz zeta and polygamma of order
    /// at least 1 are deferred for the same unspecified-kernel reason (16.S4c.7).
    ///
    /// # Errors
    /// `InvalidArgument` for a bad `prec` (checked first); `Domain` per `policy` at the pole;
    /// `Resource` at the ceiling and for a non-exact ball containing `0`.
    pub fn riemann_zeta(&self, prec: Precision, policy: &DomainPolicy) -> BoundResult<Ball> {
        const OP: &str = "Ball::riemann_zeta";
        check_prec(OP, prec)?;
        if exact_point(self, 1) {
            return Err(domain(OP, "zeta pole at 1"));
        }
        if exact_point(self, 0) {
            let half = num(-1).ldexp_w(-1, 64, MID_RM);
            return Ball::exact(half, prec);
        }
        if self.rad().is_zero() && self.mid().is_int() && self.mid().is_negative() {
            if let Ok(n) = self.mid().to_i64(RoundingMode::ToZero) {
                if n % 2 == 0 {
                    return Ball::exact(num(0), prec);
                }
            }
        }
        let (lo_vs_1, hi_vs_1) = endpoint_signs(self, 1);
        if lo_vs_1 != Ordering::Greater && hi_vs_1 != Ordering::Less {
            return unbounded(OP, prec, is_strict(policy));
        }
        let (lo_sign, hi_sign) = endpoint_signs(self, 0);
        if lo_sign != Ordering::Greater && hi_sign != Ordering::Less {
            return Err(resource(
                OP,
                "non-exact ball containing 0 is not certified (16.S4c.4)",
            ));
        }
        let wp = working_prec(OP, prec)?;
        let b = if lo_sign == Ordering::Greater {
            zeta_positive(self, wp)?
        } else {
            zeta_negative(self, wp)?
        };
        ball_to_prec(OP, &b, prec)
    }
}

/// `erf` (`comp` false) or `erfc` (`comp` true) at public `prec` (16.S4c.4).
fn erf_like(op: &'static str, comp: bool, x: &Ball, prec: Precision) -> BoundResult<Ball> {
    check_prec(op, prec)?;
    if exact_point(x, 0) {
        return Ball::exact(num(if comp { 1 } else { 0 }), prec);
    }
    let Some((lo, hi)) = endpoints(op, x, prec)? else {
        let (l, h) = if comp { (0, 2) } else { (-1, 1) };
        return result_interval(op, &num(l), &num(h), prec);
    };
    let wp = working_prec(op, prec)?;
    let kernel = if comp { Kernel::Erfc } else { Kernel::Erf };
    let mut cc = consts(op)?;
    let (l, h) = if comp {
        (
            kernel.eval(&hi, wp, RoundingMode::Down, &mut cc),
            kernel.eval(&lo, wp, RoundingMode::Up, &mut cc),
        )
    } else {
        (
            kernel.eval(&lo, wp, RoundingMode::Down, &mut cc),
            kernel.eval(&hi, wp, RoundingMode::Up, &mut cc),
        )
    };
    result_interval(op, &l, &h, prec)
}

/// `zeta(s)` for a ball `s` in `(0, inf)` not containing `1`, at working precision `wp`
/// (16.S4c.4). An exact point goes through the eta series directly. A ball with radius uses the
/// Taylor enclosure `zeta(mid) + zeta'(mid) (s - mid) +- sup|zeta''| r^2 / 2`: summing the eta
/// series in ball arithmetic over a wide `s` ball would lose the correlation between terms and
/// overstate the radius, while the Taylor form is tight to second order. `sup|zeta''|` is the
/// proven quotient bound of `zeta_second_deriv_bound`.
fn zeta_positive(s: &Ball, wp: Precision) -> BoundResult<Ball> {
    const OP: &str = "Ball::riemann_zeta";
    if s.rad().is_zero() {
        return zeta_positive_point(s, wp);
    }
    let Some((lo, hi)) = endpoints(OP, s, wp)? else {
        return Ball::all_reals(wp);
    };
    let mid = Ball::exact_w(copy_num(s.mid()), wp)?;
    let z_mid = zeta_positive_point(&mid, wp)?;
    let zp_mid = zeta_deriv_positive_point(&mid, wp)?;
    let delta = clone_ball(s, wp)?.sub_w(&mid, wp)?;
    let lin = z_mid.add_w(&zp_mid.mul_w(&delta, wp)?, wp)?;
    let sup = zeta_second_deriv_bound(&lo, &hi, wp)?;
    let r_up = radius_up(s, wp)?;
    let err = sup
        .mul_w(&r_up, wp, RoundingMode::Up)
        .mul_w(&r_up, wp, RoundingMode::Up)
        .ldexp_w(-1, wp, RoundingMode::Up);
    widen_ball(OP, &lin, &err, wp)
}

/// `zeta(s)` at an exact point `s > 0`, `s != 1`, by the eta series and the quotient
/// `eta(s) / (1 - 2^(1-s))` (16.S4c.4).
fn zeta_positive_point(s: &Ball, wp: Precision) -> BoundResult<Ball> {
    let eta = eta_series(s, false, wp)?;
    let denom = zeta_denom(s, wp)?;
    eta.div_w(&denom, wp)
}

/// `zeta'(s)` at an exact point `s > 0`, `s != 1`, by the eta derivative series and the quotient
/// rule (16.S4c.4).
fn zeta_deriv_positive_point(s: &Ball, wp: Precision) -> BoundResult<Ball> {
    let eta = eta_series(s, false, wp)?;
    let eta_p = eta_series(s, true, wp)?;
    let d = zeta_denom(s, wp)?;
    // d' = ln(2) * 2^(1-s)
    let ln2 = ln_int_ball(2, wp)?;
    let one_minus_s = Ball::exact_w(num(1), wp)?.sub_w(s, wp)?;
    let pow2 = exp_ball(&one_minus_s.mul_w(&ln2, wp)?, wp)?;
    let d_p = ln2.mul_w(&pow2, wp)?;
    let numer = eta_p.mul_w(&d, wp)?.sub_w(&eta.mul_w(&d_p, wp)?, wp)?;
    numer.div_w(&d.sqr_w(wp)?, wp)
}

/// The denominator `1 - 2^(1-s)` as a ball at `wp`.
fn zeta_denom(s: &Ball, wp: Precision) -> BoundResult<Ball> {
    let ln2 = ln_int_ball(2, wp)?;
    let one_minus_s = Ball::exact_w(num(1), wp)?.sub_w(s, wp)?;
    let pow2 = exp_ball(&one_minus_s.mul_w(&ln2, wp)?, wp)?;
    Ball::exact_w(num(1), wp)?.sub_w(&pow2, wp)
}

/// Proven bound on `|zeta''(s)|` for `s` in `[lo, hi]` inside `(0, inf)` not containing `1`
/// (16.S4c.4): with `zeta = eta / d`, `d = 1 - 2^(1-s)`,
/// `zeta'' = eta''/d - 2 eta' d'/d^2 - eta d''/d^2 + 2 eta (d')^2/d^3`, bounded termwise from
/// `0 < eta < 1`, `|eta'| <= sqrt(1/lo + 1/lo^2)` and `|eta''| <= 2 (1/lo + 1/lo^2)` (the Euler
/// transform terms obey `|Delta^n f(1)| <= 1`, `|Delta^n f'(1)| <= sqrt(psi'(s))` and
/// `|Delta^n f''(1)| <= 2 psi'(s)` by the integral representation of `k^-s`, and
/// `psi'(s) <= 1/s + 1/s^2`), `|d| >= dmin` from the endpoints (`d` is increasing), and
/// `|d'| <= ln2 * 2^(1-lo)`, `|d''| <= ln2^2 * 2^(1-lo)`. All arithmetic directed up.
fn zeta_second_deriv_bound(lo: &ExactNum, hi: &ExactNum, wp: Precision) -> BoundResult<ExactNum> {
    const OP: &str = "Ball::riemann_zeta";
    let mut cc = consts(OP)?;
    let up = RoundingMode::Up;
    let down = RoundingMode::Down;
    // dmin = min(|d(lo)|, |d(hi)|), each |d| bounded below by directed evaluation.
    let d_abs_lower = |x: &ExactNum, cc: &mut Consts| -> ExactNum {
        // 2^(1-x) = exp((1-x) ln 2), directed both ways; |1 - v| lower from the bracket.
        let ln2_down = Kernel::Ln.eval(&num(2), wp, down, cc);
        let ln2_up = Kernel::Ln.eval(&num(2), wp, up, cc);
        let t_down = num(1).sub_full_prec(x).mul_w(&ln2_down, wp, down);
        let t_up = num(1).sub_full_prec(x).mul_w(&ln2_up, wp, up);
        let (t_lo, t_hi) = if cmp(&t_down, &t_up) == Some(Ordering::Greater) {
            (t_up, t_down)
        } else {
            (t_down, t_up)
        };
        let v_lo = Kernel::Exp.eval(&t_lo, wp, down, cc);
        let v_hi = Kernel::Exp.eval(&t_hi, wp, up, cc);
        // d in [1 - v_hi, 1 - v_lo]; |d| >= distance from that interval to 0, rounded down.
        let d_lo = num(1).sub_w(&v_hi, wp, down);
        let d_hi = num(1).sub_w(&v_lo, wp, up);
        if cmp(&d_lo, &num(0)) == Some(Ordering::Greater) {
            round_w(&d_lo, wp, down)
        } else if cmp(&d_hi, &num(0)) == Some(Ordering::Less) {
            round_w(&abs_num(&d_hi), wp, down)
        } else {
            num(0)
        }
    };
    let dmin = min_num(d_abs_lower(lo, &mut cc), d_abs_lower(hi, &mut cc));
    if cmp(&dmin, &num(0)) != Some(Ordering::Greater) {
        return Ok(num(1).ldexp_w(1 << 20, wp, up));
    }
    let inv_lo = num(1).div_w(lo, wp, up);
    let psi_bound = copy_num(&inv_lo).add_w(&copy_num(&inv_lo).mul_w(&inv_lo, wp, up), wp, up);
    let a1 = psi_bound.sqrt(wp, up);
    let a2 = psi_bound.ldexp_w(1, wp, up);
    let ln2_up = Kernel::Ln.eval(&num(2), wp, up, &mut cc);
    let t_up = num(1).sub_full_prec(lo).mul_w(&ln2_up, wp, up);
    let pow2_up = Kernel::Exp.eval(&t_up, wp, up, &mut cc);
    let d1 = copy_num(&ln2_up).mul_w(&pow2_up, wp, up);
    let d2 = ln2_up.mul_w(&d1, wp, up);
    let inv_d = num(1).div_w(&dmin, wp, up);
    let inv_d2 = copy_num(&inv_d).mul_w(&inv_d, wp, up);
    let inv_d3 = copy_num(&inv_d2).mul_w(&inv_d, wp, up);
    let term1 = a2.mul_w(&inv_d, wp, up);
    let term2 = a1
        .mul_w(&d1, wp, up)
        .mul_w(&inv_d2, wp, up)
        .ldexp_w(1, wp, up);
    let term3 = d2.mul_w(&inv_d2, wp, up);
    let term4 = copy_num(&d1)
        .mul_w(&d1, wp, up)
        .mul_w(&inv_d3, wp, up)
        .ldexp_w(1, wp, up);
    Ok(term1
        .add_w(&term2, wp, up)
        .add_w(&term3, wp, up)
        .add_w(&term4, wp, up))
}

/// The radius of `x` as an `ExactNum` upper bound at `wp` (a tiny radius below zenith-float's
/// range is widened to `2^EXPONENT_MIN`, as in `endpoints`).
fn radius_up(x: &Ball, wp: Precision) -> BoundResult<ExactNum> {
    const OP: &str = "Ball::riemann_zeta";
    if x.rad().is_zero() {
        return Ok(num(0));
    }
    match x.rad().to_exact_num() {
        Ok(v) => Ok(round_w(&v, wp, RoundingMode::Up)),
        Err(_) => match x.rad().exp() {
            Some(e) if e > 0 => Ok(num(1).ldexp_w(1 << 20, wp, RoundingMode::Up)),
            Some(_) | None => tiny_radius().ok_or_else(|| resource(OP, "tiny radius")),
        },
    }
}

/// `eta(s)` (`deriv` false) or `eta'(s)` (`deriv` true) at an exact point `s > 0`, by the Euler
/// transform (16.S4c.4): `sum_n 2^-(n+1) (-1)^n Delta^n f(1)` with `f(k) = k^-s` resp.
/// `f(k) = -ln(k) k^-s`, summed in ball arithmetic over a difference table. The tail after
/// `N = wp + 8` terms is at most `2^-N` resp. `2^-N sqrt(1/s + 1/s^2)`, widened for explicitly.
fn eta_series(s: &Ball, deriv: bool, wp: Precision) -> BoundResult<Ball> {
    const OP: &str = "Ball::riemann_zeta";
    let n_terms = wp
        .checked_add(8)
        .ok_or_else(|| resource(OP, "term count"))?;
    let mut table: Vec<Ball> = Vec::new();
    for k in 0..=n_terms {
        let v = if k == 0 {
            // f(1) = 1, resp. -ln(1) = 0.
            Ball::exact_w(num(if deriv { 0 } else { 1 }), wp)?
        } else {
            let kk = i64::try_from(k)
                .ok()
                .and_then(|k| k.checked_add(1))
                .ok_or_else(|| resource(OP, "eta index"))?;
            let lnk = ln_int_ball(kk, wp)?;
            let t = clone_ball(s, wp)?.mul_w(&lnk, wp)?.negated();
            let pow = exp_ball(&t, wp)?;
            if deriv {
                lnk.mul_w(&pow, wp)?.negated()
            } else {
                pow
            }
        };
        table.push(v);
    }
    let mut eta = Ball::exact_w(num(0), wp)?;
    for n in 0..n_terms {
        let head = table
            .first()
            .ok_or_else(|| resource(OP, "eta difference table"))?;
        let shift = i64::try_from(n)
            .ok()
            .and_then(|n| n.checked_add(1))
            .ok_or_else(|| resource(OP, "eta shift"))?;
        let term = clone_ball(head, wp)?.mul_2exp_w(shift.checked_neg().unwrap_or(i64::MIN), wp)?;
        eta = if n % 2 == 0 {
            eta.add_w(&term, wp)?
        } else {
            eta.sub_w(&term, wp)?
        };
        let mut next: Vec<Ball> = Vec::new();
        let mut iter = table.into_iter();
        let mut prev = iter
            .next()
            .ok_or_else(|| resource(OP, "eta difference table"))?;
        for cur in iter {
            let d = clone_ball(&cur, wp)?.sub_w(&prev, wp)?;
            next.push(d);
            prev = cur;
        }
        table = next;
    }
    let mut tail = num(1).ldexp_w(
        i64::try_from(n_terms)
            .unwrap_or(i64::MAX)
            .checked_neg()
            .unwrap_or(i64::MIN),
        wp,
        RoundingMode::Up,
    );
    if deriv {
        // Multiply by sqrt(1/s + 1/s^2), directed up (s is an exact point here).
        let inv_s = num(1).div_w(s.mid(), wp, RoundingMode::Up);
        let psi_bound = copy_num(&inv_s).add_w(
            &copy_num(&inv_s).mul_w(&inv_s, wp, RoundingMode::Up),
            wp,
            RoundingMode::Up,
        );
        tail = tail.mul_w(&psi_bound.sqrt(wp, RoundingMode::Up), wp, RoundingMode::Up);
    }
    widen_ball(OP, &eta, &tail, wp)
}

/// `zeta(s)` for a ball `s` in `(-inf, 0)`, at working precision `wp`, by the functional equation
/// composed from certified balls (16.S4c.4). The `sin` factor goes through `Ball::sin` at `wp`,
/// so within 128 bits of the ceiling this path is `Resource` (16.S4c.2).
fn zeta_negative(s: &Ball, wp: Precision) -> BoundResult<Ball> {
    const OP: &str = "Ball::riemann_zeta";
    let ln2 = ln_int_ball(2, wp)?;
    let pi = pi_ball(wp)?;
    let ln_pi = ln_ball(&pi, wp)?;
    let one_minus_s = Ball::exact_w(num(1), wp)?.sub_w(s, wp)?;
    let z1 = zeta_positive(&one_minus_s, wp)?;
    let g = gamma_ball(OP, false, &one_minus_s, wp)?;
    let pow2 = exp_ball(&clone_ball(s, wp)?.mul_w(&ln2, wp)?, wp)?;
    let s_minus_1 = clone_ball(s, wp)?.sub_w(&Ball::exact_w(num(1), wp)?, wp)?;
    let pow_pi = exp_ball(&s_minus_1.mul_w(&ln_pi, wp)?, wp)?;
    let arg = pi.mul_w(s, wp)?.mul_2exp_w(-1, wp)?;
    let sin = arg.sin(wp)?;
    pow2.mul_w(&pow_pi, wp)?
        .mul_w(&sin, wp)?
        .mul_w(&g, wp)?
        .mul_w(&z1, wp)
}

/// `ln(k)` for a positive integer `k` as a ball at `wp`, by directed kernel evaluation.
fn ln_int_ball(k: i64, wp: Precision) -> BoundResult<Ball> {
    const OP: &str = "Ball::ln";
    let mut cc = consts(OP)?;
    let l = Kernel::Ln.eval(&num(k), wp, RoundingMode::Down, &mut cc);
    let h = Kernel::Ln.eval(&num(k), wp, RoundingMode::Up, &mut cc);
    result_interval(OP, &l, &h, wp)
}

/// `pi` as a ball at `wp`, from the directed zenith-float constant.
fn pi_ball(wp: Precision) -> BoundResult<Ball> {
    const OP: &str = "Ball::riemann_zeta";
    let mut cc = consts(OP)?;
    let l = cc.pi(wp, RoundingMode::Down);
    let h = cc.pi(wp, RoundingMode::Up);
    result_interval(OP, &l, &h, wp)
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

impl Ball {
    /// Bessel function of the first kind `J_n(self)` at integer order `n` (CONTRACT 16.S4c.5); no
    /// domain restriction, so no `DomainPolicy`. The enclosure is subdivision of the input
    /// interval with the proven bound `|J_n''| <= 1/2` (integral representation
    /// `J_n(x) = (1/pi) int_0^pi cos(n t - x sin t) dt`, differentiated twice under the integral):
    /// directed kernel values at the subinterval endpoints, hull expanded by `h^2 / 16` for
    /// subinterval width `h`. An unbounded radius is the exact hull `[-1, 1]` (`|J_n| <= 1`);
    /// `J_0(0) = 1`, `J_n(0) = 0` for `n >= 1`, exact. Orders above 4096 are `Resource` (a stated
    /// cap, 16.S4c.5); real (non-integer) order is deferred.
    ///
    /// # Errors
    /// `InvalidArgument` for a bad `prec` (checked first); `Resource` at the ceiling (16.S4c.2)
    /// and for `n > 4096`.
    pub fn bessel_j(&self, n: usize, prec: Precision) -> BoundResult<Ball> {
        const OP: &str = "Ball::bessel_j";
        check_prec(OP, prec)?;
        if n > MAX_BESSEL_ORDER {
            return Err(resource(OP, "order above 4096 is not certified (16.S4c.5)"));
        }
        if exact_point(self, 0) {
            return Ball::exact(num(if n == 0 { 1 } else { 0 }), prec);
        }
        let Some((lo, hi)) = endpoints(OP, self, prec)? else {
            return result_interval(OP, &num(-1), &num(1), prec);
        };
        let wp = working_prec(OP, prec)?;
        let m2 = num(1).ldexp_w(-1, wp, RoundingMode::Up);
        let b = subdivision_enclosure(OP, BesselKind::J, n, &lo, &hi, &m2, (prec, wp))?;
        ball_to_prec(OP, &b, prec)
    }

    /// Bessel function of the second kind `Y_n(self)` at integer order `n`, domain `(0, inf)`
    /// (CONTRACT 16.S4c.5). A ball missing `(0, inf)` is `Domain` under both policies; one
    /// reaching `0` is `Domain` under `Strict` and all reals under `Clip` (`Y_n -> -inf` at
    /// `0+`). The enclosure is subdivision as [`Ball::bessel_j`], with `|Y_n''|` bounded through
    /// the Bessel equation from proven bounds on `|Y_n|` and `|Y_n'|` on the interval
    /// (`bound_y`: the DLMF 10.8 series bound, and for `x > n` the DLMF 10.9 integral bound
    /// `|Y_n(x)| <= 1 + (1/pi) (1/(x-n) + 1/x)`; `Y_n' = (Y_{n-1} - Y_{n+1}) / 2`,
    /// `Y_0' = -Y_1`). Orders above 256 are `Resource` (the series bound is `O(n^2)` directed
    /// operations); real order is deferred.
    ///
    /// # Errors
    /// `InvalidArgument` for a bad `prec` (checked first); `Domain` per `policy`; `Resource` at
    /// the ceiling and for `n > 256`.
    pub fn bessel_y(&self, n: usize, prec: Precision, policy: &DomainPolicy) -> BoundResult<Ball> {
        const OP: &str = "Ball::bessel_y";
        check_prec(OP, prec)?;
        if n > MAX_BESSEL_Y_ORDER {
            return Err(resource(OP, "order above 256 is not certified (16.S4c.5)"));
        }
        let (lo_sign, hi_sign) = endpoint_signs(self, 0);
        if hi_sign != Ordering::Greater {
            return Err(domain(OP, "the ball misses (0, inf)"));
        }
        if lo_sign != Ordering::Greater {
            return unbounded(OP, prec, is_strict(policy));
        }
        let wp = working_prec(OP, prec)?;
        let Some((lo, hi)) = endpoints(OP, self, prec)? else {
            return unbounded(OP, prec, is_strict(policy));
        };
        if cmp(&lo, &num(0)) != Some(Ordering::Greater) {
            return Err(resource(
                OP,
                "endpoint cannot be represented inside (0, inf)",
            ));
        }
        let m2 = bound_y_second(n, &lo, &hi, wp)?;
        let b = subdivision_enclosure(OP, BesselKind::Y, n, &lo, &hi, &m2, (prec, wp))?;
        ball_to_prec(OP, &b, prec)
    }

    /// Modified Bessel function `I_n(self)` at integer order `n` (CONTRACT 16.S4c.5); no domain
    /// restriction. For odd `n`, `I_n` is increasing on the whole line (`I_n' = (I_{n-1} +
    /// I_{n+1}) / 2 > 0`, the even-order factors being positive); for even `n` it decreases on
    /// `(-inf, 0]` and increases on `[0, inf)` with minimum `I_n(0)` at `0`. The enclosure is
    /// directed endpoint evaluation plus that exact extremum when the ball contains `0`.
    /// `I_0(0) = 1`, `I_n(0) = 0` for `n >= 1`, exact. Orders above 4096 are `Resource`.
    ///
    /// # Errors
    /// As [`Ball::bessel_j`].
    pub fn bessel_i(&self, n: usize, prec: Precision) -> BoundResult<Ball> {
        const OP: &str = "Ball::bessel_i";
        check_prec(OP, prec)?;
        if n > MAX_BESSEL_ORDER {
            return Err(resource(OP, "order above 4096 is not certified (16.S4c.5)"));
        }
        if exact_point(self, 0) {
            return Ball::exact(num(if n == 0 { 1 } else { 0 }), prec);
        }
        let Some((lo, hi)) = endpoints(OP, self, prec)? else {
            return Ball::all_reals(prec);
        };
        let wp = working_prec(OP, prec)?;
        let mut cc = consts(OP)?;
        let lo_down = bessel_eval(BesselKind::I, n, &lo, wp, RoundingMode::Down, &mut cc);
        let lo_up = bessel_eval(BesselKind::I, n, &lo, wp, RoundingMode::Up, &mut cc);
        let hi_down = bessel_eval(BesselKind::I, n, &hi, wp, RoundingMode::Down, &mut cc);
        let hi_up = bessel_eval(BesselKind::I, n, &hi, wp, RoundingMode::Up, &mut cc);
        let (l, h) = if n % 2 == 1 {
            (lo_down, hi_up)
        } else {
            let mut l = min_num(lo_down, hi_down);
            let h = max_num(lo_up, hi_up);
            let (lo_sign, hi_sign) = endpoint_signs(self, 0);
            if lo_sign != Ordering::Greater && hi_sign != Ordering::Less {
                l = min_num(l, num(if n == 0 { 1 } else { 0 }));
            }
            (l, h)
        };
        result_interval(OP, &l, &h, prec)
    }

    /// Modified Bessel function `K_n(self)` at integer order `n`, domain `(0, inf)`
    /// (CONTRACT 16.S4c.5), decreasing there (`K_n' = -(K_{n-1} + K_{n+1}) / 2 < 0`), so the
    /// enclosure is directed endpoint evaluation. Domain rules as [`Ball::bessel_y`]
    /// (`K_n -> +inf` at `0+`). Orders above 4096 are `Resource`.
    ///
    /// # Errors
    /// `InvalidArgument` for a bad `prec` (checked first); `Domain` per `policy`; `Resource` at
    /// the ceiling and for `n > 4096`.
    pub fn bessel_k(&self, n: usize, prec: Precision, policy: &DomainPolicy) -> BoundResult<Ball> {
        const OP: &str = "Ball::bessel_k";
        check_prec(OP, prec)?;
        if n > MAX_BESSEL_ORDER {
            return Err(resource(OP, "order above 4096 is not certified (16.S4c.5)"));
        }
        let (lo_sign, hi_sign) = endpoint_signs(self, 0);
        if hi_sign != Ordering::Greater {
            return Err(domain(OP, "the ball misses (0, inf)"));
        }
        if lo_sign != Ordering::Greater {
            return unbounded(OP, prec, is_strict(policy));
        }
        let wp = working_prec(OP, prec)?;
        let Some((lo, hi)) = endpoints(OP, self, prec)? else {
            return unbounded(OP, prec, is_strict(policy));
        };
        if cmp(&lo, &num(0)) != Some(Ordering::Greater) {
            return Err(resource(
                OP,
                "endpoint cannot be represented inside (0, inf)",
            ));
        }
        let mut cc = consts(OP)?;
        let l = bessel_eval(BesselKind::K, n, &hi, wp, RoundingMode::Down, &mut cc);
        let h = bessel_eval(BesselKind::K, n, &lo, wp, RoundingMode::Up, &mut cc);
        result_interval(OP, &l, &h, prec)
    }
}

/// Stated integer-order cap for `bessel_j/i/k` (16.S4c.5).
const MAX_BESSEL_ORDER: usize = 4096;
/// Stated integer-order cap for `bessel_y` (its proven bound is `O(n^2)` directed operations).
const MAX_BESSEL_Y_ORDER: usize = 256;
/// Subdivision cap: at most this many subintervals in one enclosure.
const MAX_SUBDIVISIONS: usize = 8192;

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum BesselKind {
    J,
    Y,
    I,
    K,
}

/// Directed kernel evaluation of an integer-order Bessel function (all four kernels are
/// documented `Accuracy: correctly-rounded`; `Y/I/K` take the order as an `ExactNum`).
fn bessel_eval(
    kind: BesselKind,
    n: usize,
    x: &ExactNum,
    wp: Precision,
    rm: RoundingMode,
    cc: &mut Consts,
) -> ExactNum {
    match kind {
        BesselKind::J => x.bessel_j(n, wp, rm, cc),
        BesselKind::Y => x.bessel_y(&num(i64::try_from(n).unwrap_or(i64::MAX)), wp, rm, cc),
        BesselKind::I => x.bessel_i(&num(i64::try_from(n).unwrap_or(i64::MAX)), wp, rm, cc),
        BesselKind::K => x.bessel_k(&num(i64::try_from(n).unwrap_or(i64::MAX)), wp, rm, cc),
    }
}

/// Certified enclosure of a Bessel function over `[lo, hi]` by subdivision (16.S4c.5): split into
/// `2^k` subintervals of width `h`, take directed kernel values at every subinterval endpoint,
/// and expand the hull by `m2 * h^2 / 8`, where `m2` bounds `|f''|` on `[lo, hi]` (Taylor
/// interpolation error). `k` is the smallest count making the expansion at most an eighth of a
/// proven lower bound on the image width (from the endpoint values) plus `2^-(prec + 16)` of the
/// value scale, capped at `MAX_SUBDIVISIONS`; a wider expansion at the cap is still sound.
fn subdivision_enclosure(
    op: &'static str,
    kind: BesselKind,
    n: usize,
    lo: &ExactNum,
    hi: &ExactNum,
    m2: &ExactNum,
    prec_wp: (Precision, Precision),
) -> BoundResult<Ball> {
    let (prec, wp) = prec_wp;
    let width = hi.sub_full_prec(lo);
    let mut cc = consts(op)?;
    if width.is_zero() {
        let l = bessel_eval(kind, n, lo, wp, RoundingMode::Down, &mut cc);
        let h = bessel_eval(kind, n, lo, wp, RoundingMode::Up, &mut cc);
        return result_interval(op, &l, &h, wp);
    }
    // Proven lower bound on the image width from the endpoint brackets, and the value scale.
    let lo_down = bessel_eval(kind, n, lo, wp, RoundingMode::Down, &mut cc);
    let lo_up = bessel_eval(kind, n, lo, wp, RoundingMode::Up, &mut cc);
    let hi_down = bessel_eval(kind, n, hi, wp, RoundingMode::Down, &mut cc);
    let hi_up = bessel_eval(kind, n, hi, wp, RoundingMode::Up, &mut cc);
    let inner_lo = max_num(copy_num(&lo_down), copy_num(&hi_down));
    let inner_hi = min_num(copy_num(&lo_up), copy_num(&hi_up));
    let image_lb = inner_lo.sub_w(&inner_hi, wp, RoundingMode::Down);
    let scale = max_num(num(1), max_num(abs_num(&lo_up), abs_num(&hi_up)));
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
    let m2_exp = m2.exponent().unwrap_or(0);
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
        let down = bessel_eval(kind, n, p, wp, RoundingMode::Down, &mut cc);
        let up = bessel_eval(kind, n, p, wp, RoundingMode::Up, &mut cc);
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

/// Proven bound on `|Y_n''(x)|` for `x` in `[lo, hi]`, `lo > 0` (16.S4c.5), through the Bessel
/// equation `Y_n'' = -(1/x) Y_n' - (1 - n^2/x^2) Y_n` and `bound_y` bounds on `|Y_n|`, `|Y_n'|`.
fn bound_y_second(n: usize, lo: &ExactNum, hi: &ExactNum, wp: Precision) -> BoundResult<ExactNum> {
    let up = RoundingMode::Up;
    let b_n = bound_y(n, lo, hi, wp)?;
    let b_deriv = if n == 0 {
        bound_y(1, lo, hi, wp)?
    } else {
        let b_lo = bound_y(n.saturating_sub(1), lo, hi, wp)?;
        let b_hi = bound_y(n.saturating_add(1), lo, hi, wp)?;
        b_lo.add_w(&b_hi, wp, up).ldexp_w(-1, wp, up)
    };
    let inv_lo = num(1).div_w(lo, wp, up);
    let n_num = num(i64::try_from(n).unwrap_or(i64::MAX));
    let n2_over_lo2 = copy_num(&n_num)
        .mul_w(&n_num, wp, up)
        .mul_w(&inv_lo, wp, up)
        .mul_w(&inv_lo, wp, up);
    let coeff = num(1).add_w(&n2_over_lo2, wp, up);
    Ok(b_deriv
        .mul_w(&inv_lo, wp, up)
        .add_w(&coeff.mul_w(&b_n, wp, up), wp, up))
}

/// Proven bound on `|Y_n(x)|` for `x` in `[lo, hi]`, `lo > 0` (16.S4c.5), the smaller of:
/// (a) the DLMF 10.8.1 series bound, termwise: the finite `1/x` polynomial part at whichever
/// endpoint maximises each term, `(2/pi) |ln(x/2)|` at an endpoint (`|J_n| <= 1`), and the
/// infinite series bounded by `(1/pi) * 2 a^n e^(2a) / (n-1)!` with `a = hi/2` (resp.
/// `(1/pi) * 2 a^2 e^(2a)` for `n = 0`), from `H_k + H_{k+n} <= 2(k+n)` and
/// `sum_k a^(2k) / (k!)^2 <= e^(2a)`;
/// (b) when `lo > n`, the DLMF 10.9.2 integral bound `1 + (1/pi) (1/(lo-n) + 1/lo)`.
/// All arithmetic is directed up (factorial denominators directed down), so the result is an
/// upper bound, possibly infinite for extreme inputs (then the enclosure is all reals).
fn bound_y(n: usize, lo: &ExactNum, hi: &ExactNum, wp: Precision) -> BoundResult<ExactNum> {
    const OP: &str = "Ball::bessel_y";
    let up = RoundingMode::Up;
    let down = RoundingMode::Down;
    let mut cc = consts(OP)?;
    let pi_down = cc.pi(wp, down);
    let inv_pi_up = num(1).div_w(&pi_down, wp, up);
    let a = copy_num(hi).ldexp_w(-1, wp, up); // hi / 2, up
    let exp_2a = Kernel::Exp.eval(&copy_num(&a).ldexp_w(1, wp, up), wp, up, &mut cc);
    // Infinite-series part.
    let series = if n == 0 {
        copy_num(&a)
            .mul_w(&a, wp, up)
            .mul_w(&exp_2a, wp, up)
            .ldexp_w(1, wp, up)
    } else {
        let a_pow_n = a.powi(n, wp, up);
        let fact_down = factorial(n.saturating_sub(1), wp, down);
        a_pow_n
            .mul_w(&exp_2a, wp, up)
            .ldexp_w(1, wp, up)
            .div_w(&fact_down, wp, up)
    };
    let mut total = copy_num(&inv_pi_up).mul_w(&series, wp, up);
    // (2/pi) |ln(x/2)| at the endpoints.
    let ln_abs = |x: &ExactNum, cc: &mut Consts| -> ExactNum {
        let half = copy_num(x).ldexp_w(-1, wp, RoundingMode::ToEven);
        let l = Kernel::Ln.eval(&half, wp, down, cc);
        let h = Kernel::Ln.eval(&half, wp, up, cc);
        max_num(abs_num(&l), abs_num(&h))
    };
    let ln_term = copy_num(&inv_pi_up)
        .mul_w(&max_num(ln_abs(lo, &mut cc), ln_abs(hi, &mut cc)), wp, up)
        .ldexp_w(1, wp, up);
    total = total.add_w(&ln_term, wp, up);
    // Finite polynomial part (1/pi) sum_{k=0}^{n-1} (n-k-1)!/k! * max (x/2)^(2k-n).
    for k in 0..n {
        let ratio = factorial(n.saturating_sub(k).saturating_sub(1), wp, up).div_w(
            &factorial(k, wp, down),
            wp,
            up,
        );
        let e = i64::try_from(k)
            .unwrap_or(i64::MAX)
            .checked_mul(2)
            .and_then(|v| v.checked_sub(i64::try_from(n).unwrap_or(i64::MAX)))
            .unwrap_or(i64::MIN);
        let base = if e >= 0 { hi } else { lo };
        let half = copy_num(base).ldexp_w(-1, wp, if e >= 0 { up } else { down });
        let pow = if e >= 0 {
            half.powi(usize::try_from(e).unwrap_or(usize::MAX), wp, up)
        } else {
            let p = half.powi(
                usize::try_from(e.checked_neg().unwrap_or(i64::MAX)).unwrap_or(usize::MAX),
                wp,
                down,
            );
            num(1).div_w(&p, wp, up)
        };
        total = total.add_w(
            &copy_num(&inv_pi_up)
                .mul_w(&ratio, wp, up)
                .mul_w(&pow, wp, up),
            wp,
            up,
        );
    }
    // Integral bound when lo > n.
    let n_num = num(i64::try_from(n).unwrap_or(i64::MAX));
    if cmp(lo, &n_num) == Some(Ordering::Greater) {
        let denom = lo.sub_full_prec(&n_num);
        let integral = num(1).add_w(
            &copy_num(&inv_pi_up).mul_w(
                &num(1)
                    .div_w(&denom, wp, up)
                    .add_w(&num(1).div_w(lo, wp, up), wp, up),
                wp,
                up,
            ),
            wp,
            up,
        );
        total = min_num(total, integral);
    }
    Ok(total)
}

/// `n!` rounded in direction `rm` at `wp` by successive multiplication (each factor exact, so
/// the directed product bounds the true factorial on the `rm` side).
fn factorial(n: usize, wp: Precision, rm: RoundingMode) -> ExactNum {
    let mut acc = num(1);
    for k in 2..=n {
        acc = acc.mul_w(&num(i64::try_from(k).unwrap_or(i64::MAX)), wp, rm);
    }
    acc
}

impl Ball {
    /// Complete elliptic integral `K(m)` with `self = m = k^2`, domain `m < 1`
    /// (CONTRACT 16.S4c.6), enclosed by directed endpoint evaluation through the correctly
    /// rounded kernel as `F(1 | m)` (`K` is increasing in `m`). A ball with `lo >= 1` is
    /// `Domain` under both policies; one reaching `1` is `Domain` under `Strict` and all reals
    /// under `Clip` (`K -> +inf` at `1-`).
    ///
    /// # Errors
    /// `InvalidArgument` for a bad `prec` (checked first); `Domain` per `policy`; `Resource` at
    /// the ceiling (16.S4c.2).
    pub fn elliptic_k(&self, prec: Precision, policy: &DomainPolicy) -> BoundResult<Ball> {
        const OP: &str = "Ball::elliptic_k";
        check_prec(OP, prec)?;
        let (lo_sign, hi_sign) = endpoint_signs(self, 1);
        if lo_sign != Ordering::Less {
            return Err(domain(OP, "the ball misses m < 1"));
        }
        if hi_sign != Ordering::Less {
            return unbounded(OP, prec, is_strict(policy));
        }
        let wp = working_prec(OP, prec)?;
        let Some(iv) = endpoints(OP, self, prec)? else {
            return unbounded(OP, prec, is_strict(policy));
        };
        corner_hull(OP, &[iv], (prec, wp), |args, rm, cc| match args {
            [m] => num(1).elliptic_f(m, wp, rm, cc),
            _ => ExactNum::nan(None),
        })
    }

    /// Complete elliptic integral `E(m)` with `self = m = k^2`, domain `m <= 1`
    /// (CONTRACT 16.S4c.6), enclosed by directed endpoint evaluation through the correctly
    /// rounded kernel as `E(1 | m)` (`E` is decreasing in `m`). A ball with `lo > 1` is
    /// `Domain` under both policies; one reaching above `1` is `Domain` under `Strict` and
    /// clipped to `m <= 1` under `Clip`. `E(1) = 1` exact.
    ///
    /// # Errors
    /// As [`Ball::elliptic_k`].
    pub fn elliptic_e_complete(&self, prec: Precision, policy: &DomainPolicy) -> BoundResult<Ball> {
        const OP: &str = "Ball::elliptic_e_complete";
        check_prec(OP, prec)?;
        let (lo_sign, hi_sign) = endpoint_signs(self, 1);
        if lo_sign == Ordering::Greater {
            return Err(domain(OP, "the ball misses m <= 1"));
        }
        if hi_sign == Ordering::Greater && is_strict(policy) {
            return Err(domain(OP, "the ball reaches above m = 1"));
        }
        if exact_point(self, 1) {
            return Ball::exact(num(1), prec);
        }
        let wp = working_prec(OP, prec)?;
        let Some((lo, hi)) = endpoints(OP, self, prec)? else {
            return unbounded(OP, prec, is_strict(policy));
        };
        let hi = min_num(hi, num(1));
        corner_hull(OP, &[(lo, hi)], (prec, wp), |args, rm, cc| match args {
            [m] => num(1).elliptic_e(m, wp, rm, cc),
            _ => ExactNum::nan(None),
        })
    }

    /// Complete elliptic integral `Pi(n | m)` with `self = n`, domain `n < 1`, `m < 1`
    /// (CONTRACT 16.S4c.6), enclosed by directed corner evaluation (`Pi` is increasing in each
    /// argument on the domain). An argument ball with `lo >= 1` is `Domain` under both
    /// policies; one reaching `1` is `Domain` under `Strict` and all reals under `Clip`
    /// (unbounded as either argument tends to `1-`).
    ///
    /// # Errors
    /// As [`Ball::elliptic_k`].
    pub fn elliptic_pi_complete(
        &self,
        m: &Ball,
        prec: Precision,
        policy: &DomainPolicy,
    ) -> BoundResult<Ball> {
        const OP: &str = "Ball::elliptic_pi_complete";
        check_prec(OP, prec)?;
        for arg in [self, m] {
            let (lo_sign, hi_sign) = endpoint_signs(arg, 1);
            if lo_sign != Ordering::Less {
                return Err(domain(OP, "an argument ball misses (-inf, 1)"));
            }
            if hi_sign != Ordering::Less {
                return unbounded(OP, prec, is_strict(policy));
            }
        }
        let wp = working_prec(OP, prec)?;
        let (Some(n_iv), Some(m_iv)) = (endpoints(OP, self, prec)?, endpoints(OP, m, prec)?) else {
            return unbounded(OP, prec, is_strict(policy));
        };
        corner_hull(OP, &[n_iv, m_iv], (prec, wp), |args, rm, cc| match args {
            [n, m] => n.elliptic_pi_complete(m, wp, rm, cc),
            _ => ExactNum::nan(None),
        })
    }

    /// Incomplete elliptic integral `F(x | m)` with `self = x = sin(phi)`, stated domain
    /// `|x| <= 1`, `m <= 1` (CONTRACT 16.S4c.6; the `m > 1` region is a stated restriction,
    /// deferred), enclosed by directed corner evaluation (`F` is increasing in each argument on
    /// the domain). A ball missing the domain is `Domain` under both policies; one reaching
    /// outside is `Domain` under `Strict` and clipped under `Clip`; the singular corner
    /// `|x| = 1`, `m = 1` is `Domain` under `Strict` and all reals under `Clip`.
    /// `F(0 | m) = 0` exact.
    ///
    /// # Errors
    /// As [`Ball::elliptic_k`].
    pub fn elliptic_f(
        &self,
        m: &Ball,
        prec: Precision,
        policy: &DomainPolicy,
    ) -> BoundResult<Ball> {
        const OP: &str = "Ball::elliptic_f";
        check_prec(OP, prec)?;
        let Some((x_iv, m_iv)) = elliptic_xm_intervals(OP, self, m, prec, policy)? else {
            return unbounded(OP, prec, is_strict(policy));
        };
        if exact_point(self, 0) {
            return Ball::exact(num(0), prec);
        }
        if cmp(&m_iv.1, &num(1)) == Some(Ordering::Equal)
            && (cmp(&x_iv.1, &num(1)) == Some(Ordering::Equal)
                || cmp(&x_iv.0, &num(-1)) == Some(Ordering::Equal))
        {
            return unbounded(OP, prec, is_strict(policy));
        }
        let wp = working_prec(OP, prec)?;
        corner_hull(OP, &[x_iv, m_iv], (prec, wp), |args, rm, cc| match args {
            [x, m] => x.elliptic_f(m, wp, rm, cc),
            _ => ExactNum::nan(None),
        })
    }

    /// Incomplete elliptic integral `E(x | m)` with `self = x = sin(phi)`, stated domain
    /// `|x| <= 1`, `m <= 1` (CONTRACT 16.S4c.6), enclosed by directed corner evaluation (`E` is
    /// increasing in `x`, decreasing in `m`). Domain rules as [`Ball::elliptic_f`] without the
    /// singular corner. `E(0 | m) = 0` exact.
    ///
    /// # Errors
    /// As [`Ball::elliptic_k`].
    pub fn elliptic_e(
        &self,
        m: &Ball,
        prec: Precision,
        policy: &DomainPolicy,
    ) -> BoundResult<Ball> {
        const OP: &str = "Ball::elliptic_e";
        check_prec(OP, prec)?;
        let Some((x_iv, m_iv)) = elliptic_xm_intervals(OP, self, m, prec, policy)? else {
            return unbounded(OP, prec, is_strict(policy));
        };
        if exact_point(self, 0) {
            return Ball::exact(num(0), prec);
        }
        let wp = working_prec(OP, prec)?;
        corner_hull(OP, &[x_iv, m_iv], (prec, wp), |args, rm, cc| match args {
            [x, m] => x.elliptic_e(m, wp, rm, cc),
            _ => ExactNum::nan(None),
        })
    }

    /// Incomplete elliptic integral `Pi(n; x | m)` with `self = n`, `x = sin(phi)`, stated
    /// domain `|x| <= 1`, `m <= 1`, `n x^2 < 1` over the rectangle (CONTRACT 16.S4c.6),
    /// enclosed by directed corner evaluation (`Pi` is increasing in each argument where
    /// `n x^2 < 1`). Domain rules as [`Ball::elliptic_f`]; a rectangle not provably inside
    /// `n x^2 < 1` is `Domain` under `Strict` and all reals under `Clip` (unbounded at the
    /// singularity). `Pi(n; 0 | m) = 0` exact.
    ///
    /// # Errors
    /// As [`Ball::elliptic_k`].
    pub fn elliptic_pi(
        &self,
        x: &Ball,
        m: &Ball,
        prec: Precision,
        policy: &DomainPolicy,
    ) -> BoundResult<Ball> {
        const OP: &str = "Ball::elliptic_pi";
        check_prec(OP, prec)?;
        let Some((x_iv, m_iv)) = elliptic_xm_intervals(OP, x, m, prec, policy)? else {
            return unbounded(OP, prec, is_strict(policy));
        };
        if exact_point(x, 0) {
            return Ball::exact(num(0), prec);
        }
        let Some(n_iv) = endpoints(OP, self, prec)? else {
            return unbounded(OP, prec, is_strict(policy));
        };
        // Singularity check n_hi * max(x_lo^2, x_hi^2) < 1, exact arithmetic.
        if cmp(&n_iv.1, &num(0)) == Some(Ordering::Greater) {
            let xmax2 = max_num(x_iv.0.mul_full_prec(&x_iv.0), x_iv.1.mul_full_prec(&x_iv.1));
            let prod = n_iv.1.mul_full_prec(&xmax2);
            if cmp(&prod, &num(1)) != Some(Ordering::Less) {
                return unbounded(OP, prec, is_strict(policy));
            }
        }
        let wp = working_prec(OP, prec)?;
        corner_hull(
            OP,
            &[n_iv, x_iv, m_iv],
            (prec, wp),
            |args, rm, cc| match args {
                [n, x, m] => n.elliptic_pi(x, m, wp, rm, cc),
                _ => ExactNum::nan(None),
            },
        )
    }

    /// Carlson symmetric integral `RF(x, y, z)` with `self = x`, domain `x, y, z >= 0` with at
    /// most one of them zero (CONTRACT 16.S4c.6), enclosed by Carlson duplication in ball
    /// arithmetic with the proven remainder bound of `carlson_duplication`. A negative argument
    /// ball missing `[0, inf)` is `Domain` under both policies; one reaching below `0` is
    /// `Domain` under `Strict` and clipped at `0` under `Clip`; two clipped arguments reaching
    /// `0` are `Domain` (exact points, both policies) or `Domain`/`all reals`
    /// (`Strict`/`Clip`). `RF(a, a, a) = 1 / sqrt(a)` by ball composition.
    ///
    /// # Errors
    /// As [`Ball::elliptic_k`].
    pub fn carlson_rf(
        &self,
        y: &Ball,
        z: &Ball,
        prec: Precision,
        policy: &DomainPolicy,
    ) -> BoundResult<Ball> {
        const OP: &str = "Ball::carlson_rf";
        check_prec(OP, prec)?;
        let ivs = carlson_intervals(OP, &[self, y, z], None, prec, policy)?;
        let Some(ivs) = ivs else {
            return unbounded(OP, prec, is_strict(policy));
        };
        if let Some(a) = equal_exact_positive(&[self, y, z]) {
            return inv_sqrt_ball(OP, &a, prec);
        }
        carlson_enclosure(OP, CarlsonKind::Rf, &ivs, prec, 0)
    }

    /// Carlson integral `RD(x, y, z)` with `self = x` and `z` distinguished, domain `x, y >= 0`
    /// not both zero, `z > 0` (CONTRACT 16.S4c.6). Domain rules as [`Ball::carlson_rf`], with
    /// `z` reaching `0` `Domain` under `Strict` and all reals under `Clip`.
    /// `RD(a, a, a) = a^(-3/2)` by ball composition.
    ///
    /// # Errors
    /// As [`Ball::elliptic_k`].
    pub fn carlson_rd(
        &self,
        y: &Ball,
        z: &Ball,
        prec: Precision,
        policy: &DomainPolicy,
    ) -> BoundResult<Ball> {
        const OP: &str = "Ball::carlson_rd";
        check_prec(OP, prec)?;
        let ivs = carlson_intervals(OP, &[self, y, z], Some(2), prec, policy)?;
        let Some(ivs) = ivs else {
            return unbounded(OP, prec, is_strict(policy));
        };
        if let Some(a) = equal_exact_positive(&[self, y, z]) {
            return inv_pow_three_half_ball(OP, &a, prec);
        }
        carlson_enclosure(OP, CarlsonKind::Rd, &ivs, prec, 0)
    }

    /// Carlson integral `RJ(x, y, z, p)` with `self = x`, domain `x, y, z >= 0` with at most one
    /// zero, `p > 0` (CONTRACT 16.S4c.6). Domain rules as [`Ball::carlson_rd`] with `p` the
    /// distinguished positive argument. `RJ(a, a, a, a) = a^(-3/2)` by ball composition.
    ///
    /// # Errors
    /// As [`Ball::elliptic_k`].
    pub fn carlson_rj(
        &self,
        y: &Ball,
        z: &Ball,
        p: &Ball,
        prec: Precision,
        policy: &DomainPolicy,
    ) -> BoundResult<Ball> {
        const OP: &str = "Ball::carlson_rj";
        check_prec(OP, prec)?;
        let ivs = carlson_intervals(OP, &[self, y, z, p], Some(3), prec, policy)?;
        let Some(ivs) = ivs else {
            return unbounded(OP, prec, is_strict(policy));
        };
        if let Some(a) = equal_exact_positive(&[self, y, z, p]) {
            return inv_pow_three_half_ball(OP, &a, prec);
        }
        carlson_enclosure(OP, CarlsonKind::Rj, &ivs, prec, 0)
    }

    /// Carlson integral `RC(x, y)` with `self = x`, domain `x >= 0`, `y != 0`
    /// (CONTRACT 16.S4c.6; `y < 0` is the real principal-value branch
    /// `RC(x, y) = sqrt(x / (x - y)) RC(x - y, -y)`). For `y > 0` the enclosure is directed
    /// corner evaluation of the elementary form (`atan`/`atanh` over a square root; `RC` is
    /// decreasing in each argument); for `y < 0` that identity composed from certified balls.
    /// `x` reaching below `0` is `Domain` under `Strict` and clipped under `Clip`; `y` exact
    /// `0` is `Domain` under both policies, a `y` ball containing `0` is `Domain` under
    /// `Strict` and all reals under `Clip`. `RC(a, a) = 1 / sqrt(a)` by ball composition.
    ///
    /// # Errors
    /// As [`Ball::elliptic_k`].
    pub fn carlson_rc(
        &self,
        y: &Ball,
        prec: Precision,
        policy: &DomainPolicy,
    ) -> BoundResult<Ball> {
        const OP: &str = "Ball::carlson_rc";
        check_prec(OP, prec)?;
        if exact_point(y, 0) {
            return Err(domain(OP, "y = 0"));
        }
        let (y_lo_sign, y_hi_sign) = endpoint_signs(y, 0);
        if y_lo_sign != Ordering::Greater && y_hi_sign != Ordering::Less {
            return unbounded(OP, prec, is_strict(policy));
        }
        let Some(x_iv) = clip_nonnegative(OP, self, prec, policy)? else {
            return unbounded(OP, prec, is_strict(policy));
        };
        if let Some(a) = equal_exact_positive(&[self, y]) {
            return inv_sqrt_ball(OP, &a, prec);
        }
        let wp = working_prec(OP, prec)?;
        let Some(y_iv) = endpoints(OP, y, prec)? else {
            return unbounded(OP, prec, is_strict(policy));
        };
        if cmp(&y_iv.0, &num(0)) == Some(Ordering::Greater) {
            let b = rc_corners(OP, &x_iv, &y_iv, wp)?;
            return ball_to_prec(OP, &b, prec);
        }
        // y < 0: sqrt(x / (x - y)) * RC(x - y, -y), composed from certified balls at wp.
        let x_ball = result_interval(OP, &x_iv.0, &x_iv.1, wp)?;
        let y_ball = result_interval(OP, &y_iv.0, &y_iv.1, wp)?;
        let a = clone_ball(&x_ball, wp)?.sub_w(&y_ball, wp)?;
        let b_arg = y_ball.negated();
        let rc = rc_ball_internal(OP, &a, &b_arg, wp)?;
        let factor = x_ball.div_w(&a, wp)?.sqrt_w(wp, &DomainPolicy::Clip)?;
        let out = factor.mul_w(&rc, wp)?;
        ball_to_prec(OP, &out, prec)
    }
}

/// Directed corner hull: evaluate `eval` at every corner of the rectangle `ivs` rounding down
/// and up at working precision `wp`, hull the values, and round the certified interval to
/// `prec`. Sound for a function monotone in each argument on the rectangle (the extreme values
/// are then at corners); evaluating every corner avoids relying on the sign of each
/// monotonicity.
fn corner_hull(
    op: &'static str,
    ivs: &[Interval],
    prec_wp: (Precision, Precision),
    eval: impl Fn(&[ExactNum], RoundingMode, &mut Consts) -> ExactNum,
) -> BoundResult<Ball> {
    let (prec, _wp) = prec_wp;
    let mut corners: Vec<Vec<ExactNum>> = vec![Vec::new()];
    for (lo, hi) in ivs {
        let mut next: Vec<Vec<ExactNum>> = Vec::new();
        for corner in &corners {
            for end in [lo, hi] {
                let mut c: Vec<ExactNum> = corner.iter().map(copy_num).collect();
                c.push(copy_num(end));
                next.push(c);
            }
        }
        corners = next;
    }
    let mut cc = consts(op)?;
    let mut l: Option<ExactNum> = None;
    let mut h: Option<ExactNum> = None;
    for corner in &corners {
        let down = eval(corner, RoundingMode::Down, &mut cc);
        let up = eval(corner, RoundingMode::Up, &mut cc);
        l = Some(match l {
            None => down,
            Some(v) => min_num(v, down),
        });
        h = Some(match h {
            None => up,
            Some(v) => max_num(v, up),
        });
    }
    match (l, h) {
        (Some(l), Some(h)) => result_interval(op, &l, &h, prec),
        _ => Err(resource(op, "corner hull")),
    }
}

/// Clipped `x = sin(phi)` and `m` intervals for the incomplete elliptic integrals
/// (16.S4c.6): domain `|x| <= 1`, `m <= 1`. A ball missing the domain is `Domain` under both
/// policies; reaching outside is `Domain` under `Strict`, clipped under `Clip`. An unbounded
/// radius is `Domain` under `Strict` and `None` (all reals) under `Clip`: as `m -> -inf` the
/// integrals are unbounded for `x != 0`, so no finite clipped hull exists.
fn elliptic_xm_intervals(
    op: &'static str,
    x: &Ball,
    m: &Ball,
    prec: Precision,
    policy: &DomainPolicy,
) -> BoundResult<Option<(Interval, Interval)>> {
    let strict = is_strict(policy);
    if endpoint_signs(x, -1).1 == Ordering::Less
        || endpoint_signs(x, 1).0 == Ordering::Greater
        || endpoint_signs(m, 1).0 == Ordering::Greater
    {
        return Err(domain(op, "a ball misses |x| <= 1, m <= 1"));
    }
    let x_outside =
        endpoint_signs(x, -1).0 == Ordering::Less || endpoint_signs(x, 1).1 == Ordering::Greater;
    let m_outside = endpoint_signs(m, 1).1 == Ordering::Greater;
    if strict && (x_outside || m_outside) {
        return Err(domain(op, "a ball reaches outside |x| <= 1, m <= 1"));
    }
    let (Some((xlo, xhi)), Some((mlo, mhi))) = (endpoints(op, x, prec)?, endpoints(op, m, prec)?)
    else {
        return Ok(None);
    };
    Ok(Some((
        (max_num(xlo, num(-1)), min_num(xhi, num(1))),
        (mlo, min_num(mhi, num(1))),
    )))
}

/// The common exact positive point of `args`, when every argument is that exact point.
fn equal_exact_positive(args: &[&Ball]) -> Option<ExactNum> {
    let first = args.first()?;
    if !first.rad().is_zero() || cmp(first.mid(), &num(0)) != Some(Ordering::Greater) {
        return None;
    }
    for arg in args {
        if !arg.rad().is_zero() || cmp(arg.mid(), first.mid()) != Some(Ordering::Equal) {
            return None;
        }
    }
    Some(copy_num(first.mid()))
}

/// `1 / sqrt(a)` by ball composition at `prec` (exact-argument Carlson special).
fn inv_sqrt_ball(op: &'static str, a: &ExactNum, prec: Precision) -> BoundResult<Ball> {
    let _ = op;
    Ball::exact(copy_num(a), prec)?
        .sqrt(prec, &DomainPolicy::Strict)?
        .inv(prec)
}

/// `a^(-3/2)` by ball composition at `prec` (exact-argument Carlson special).
fn inv_pow_three_half_ball(op: &'static str, a: &ExactNum, prec: Precision) -> BoundResult<Ball> {
    let _ = op;
    let base = Ball::exact(copy_num(a), prec)?;
    let root = base.sqrt(prec, &DomainPolicy::Strict)?;
    base.mul(&root, prec)?.inv(prec)
}

/// Clipped nonnegative interval for one Carlson argument (16.S4c.6): `Domain` when the ball
/// misses `[0, inf)`, `Domain` under `Strict` / clipped at `0` under `Clip` when it reaches
/// below `0`, and `None` (all reals) for an unbounded radius under `Clip`.
fn clip_nonnegative(
    op: &'static str,
    arg: &Ball,
    prec: Precision,
    policy: &DomainPolicy,
) -> BoundResult<Option<Interval>> {
    let (lo_sign, hi_sign) = endpoint_signs(arg, 0);
    if hi_sign == Ordering::Less {
        return Err(domain(op, "an argument ball misses [0, inf)"));
    }
    if lo_sign == Ordering::Less && is_strict(policy) {
        return Err(domain(op, "an argument ball reaches below 0"));
    }
    match endpoints(op, arg, prec)? {
        Some((lo, hi)) => Ok(Some((max_num(lo, num(0)), hi))),
        None => Ok(None),
    }
}

/// Clipped intervals for a Carlson RF/RD/RJ call (16.S4c.6), or `None` for the all-reals
/// outcome under `Clip`. `pos_idx` names the distinguished positive argument (`RD` `z`, `RJ`
/// `p`): reaching `0` there is `Domain` under `Strict`, all reals under `Clip`, and missing
/// `(0, inf)` is `Domain` under both. Two of `x, y, z` reaching `0` after clipping are
/// `Domain` for exact points under both policies, else `Domain`/`all reals`.
fn carlson_intervals(
    op: &'static str,
    args: &[&Ball],
    pos_idx: Option<usize>,
    prec: Precision,
    policy: &DomainPolicy,
) -> BoundResult<Option<Vec<Interval>>> {
    let strict = is_strict(policy);
    if let Some(idx) = pos_idx {
        if let Some(arg) = args.get(idx) {
            let (lo_sign, hi_sign) = endpoint_signs(arg, 0);
            if hi_sign != Ordering::Greater {
                return Err(domain(op, "the distinguished argument misses (0, inf)"));
            }
            if lo_sign != Ordering::Greater {
                if strict {
                    return Err(domain(op, "the distinguished argument reaches 0"));
                }
                return Ok(None);
            }
        }
    }
    let mut ivs: Vec<Interval> = Vec::new();
    for arg in args {
        match clip_nonnegative(op, arg, prec, policy)? {
            Some(iv) => ivs.push(iv),
            None => return Ok(None),
        }
    }
    let zeros = ivs
        .iter()
        .take(3)
        .filter(|(lo, _)| cmp(lo, &num(0)) == Some(Ordering::Equal))
        .count();
    if zeros >= 2 {
        let exact_point = args.iter().take(3).all(|arg| arg.rad().is_zero());
        if exact_point || strict {
            return Err(domain(op, "two of x, y, z reach 0"));
        }
        return Ok(None);
    }
    Ok(Some(ivs))
}

/// Directed `RC(x, y)` at an exact point `x >= 0`, `y > 0` (16.S4c.6), by the elementary form:
/// `atan(sqrt((y-x)/x)) / sqrt(y-x)` for `y > x`, `atanh(sqrt((x-y)/x)) / sqrt(x-y)` for
/// `0 < y < x`, `1 / sqrt(x)` for `y = x`, `pi / (2 sqrt(y))` for `x = 0`. Every factor is
/// directed so the result bounds the true value on the `rm` side (numerator factors in
/// direction `rm`, denominator factors opposite).
fn rc_point(
    x: &ExactNum,
    y: &ExactNum,
    wp: Precision,
    rm: RoundingMode,
    cc: &mut Consts,
) -> ExactNum {
    let opp = match rm {
        RoundingMode::Down => RoundingMode::Up,
        RoundingMode::Up
        | RoundingMode::None
        | RoundingMode::ToZero
        | RoundingMode::FromZero
        | RoundingMode::ToEven
        | RoundingMode::ToOdd => RoundingMode::Down,
    };
    if x.is_zero() {
        let pi = cc.pi(wp, rm);
        let den = y.sqrt(wp, opp).ldexp_w(1, wp, opp);
        return pi.div_w(&den, wp, rm);
    }
    match cmp(y, x) {
        Some(Ordering::Equal) => num(1).div_w(&x.sqrt(wp, opp), wp, rm),
        Some(Ordering::Greater) => {
            let d = y.sub_full_prec(x);
            let t = copy_num(&d).div_w(x, wp, rm).sqrt(wp, rm);
            let numer = Kernel::Atan.eval(&t, wp, rm, cc);
            numer.div_w(&d.sqrt(wp, opp), wp, rm)
        }
        _ => {
            let d = x.sub_full_prec(y);
            let t = copy_num(&d).div_w(x, wp, rm).sqrt(wp, rm);
            let numer = Kernel::Atanh.eval(&t, wp, rm, cc);
            numer.div_w(&d.sqrt(wp, opp), wp, rm)
        }
    }
}

/// `RC` over the rectangle `x_iv x y_iv` (`y_lo > 0`) at working precision `wp`: `RC` is
/// decreasing in each argument, so the lower bound is the directed value at `(x_hi, y_hi)` and
/// the upper at `(x_lo, y_lo)`.
fn rc_corners(
    op: &'static str,
    x_iv: &Interval,
    y_iv: &Interval,
    wp: Precision,
) -> BoundResult<Ball> {
    let mut cc = consts(op)?;
    let l = rc_point(&x_iv.1, &y_iv.1, wp, RoundingMode::Down, &mut cc);
    let h = rc_point(&x_iv.0, &y_iv.0, wp, RoundingMode::Up, &mut cc);
    result_interval(op, &l, &h, wp)
}

/// `RC(x, y)` for balls with `y > 0` over the whole ball, at working precision `wp` (internal
/// form for the `RJ` duplication accumulator and the `y < 0` transform).
fn rc_ball_internal(op: &'static str, x: &Ball, y: &Ball, wp: Precision) -> BoundResult<Ball> {
    let (Some(x_iv), Some(y_iv)) = (endpoints(op, x, wp)?, endpoints(op, y, wp)?) else {
        return Ball::all_reals(wp);
    };
    let x_iv = (max_num(x_iv.0, num(0)), x_iv.1);
    if cmp(&y_iv.0, &num(0)) != Some(Ordering::Greater) {
        return Ball::all_reals(wp);
    }
    rc_corners(op, &x_iv, &y_iv, wp)
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum CarlsonKind {
    Rf,
    Rd,
    Rj,
}

/// Copy an interval (ExactNum is not Clone).
fn iv_clone(a: &Interval) -> Interval {
    (copy_num(&a.0), copy_num(&a.1))
}

/// Carlson enclosure entry (16.S4c.6): subdivide the input rectangle (split the widest
/// argument interval at its midpoint, depth at most 12) until the relative half-width is at
/// most `1/32`, then `carlson_duplication` on each piece and hull. Duplication over a wide
/// rectangle alone would leave a scaled deviation near the input relative width and a loose
/// remainder; subdivision keeps the remainder comparable to the image width.
fn carlson_enclosure(
    op: &'static str,
    kind: CarlsonKind,
    ivs: &[Interval],
    prec: Precision,
    depth: usize,
) -> BoundResult<Ball> {
    let wp = working_prec(op, prec)?;
    let mut mu_lo = num(0);
    let mut widest: Option<(usize, ExactNum)> = None;
    for (i, (lo, hi)) in ivs.iter().enumerate() {
        if i < 3 {
            mu_lo = mu_lo.add_w(lo, wp, RoundingMode::Down);
        }
        let width = copy_num(hi).sub_w(lo, wp, RoundingMode::Up);
        let better = match &widest {
            None => true,
            Some((_, w)) => cmp(&width, w) == Some(Ordering::Greater),
        };
        if better {
            widest = Some((i, width));
        }
    }
    mu_lo = mu_lo.div_w(&num(3), wp, RoundingMode::Down);
    if depth < 12 {
        if let Some((idx, width)) = widest {
            // Split when width / 2 > mu_lo / 32, i.e. width * 16 > mu_lo (mu_lo > 0 here: at
            // most one of x, y, z reaches 0).
            let scaled = width.ldexp_w(4, wp, RoundingMode::Down);
            if cmp(&mu_lo, &num(0)) == Some(Ordering::Greater)
                && cmp(&scaled, &mu_lo) == Some(Ordering::Greater)
            {
                if let Some((lo, hi)) = ivs.get(idx) {
                    let mid = copy_num(lo).add_w(hi, wp, RoundingMode::ToEven).ldexp_w(
                        -1,
                        wp,
                        RoundingMode::ToEven,
                    );
                    if cmp(&mid, lo) == Some(Ordering::Greater)
                        && cmp(&mid, hi) == Some(Ordering::Less)
                    {
                        let mut left: Vec<Interval> = ivs
                            .iter()
                            .map(|(l, h)| (copy_num(l), copy_num(h)))
                            .collect();
                        let mut right: Vec<Interval> = left
                            .iter()
                            .map(|(l, h)| (copy_num(l), copy_num(h)))
                            .collect();
                        if let Some(slot) = left.get_mut(idx) {
                            *slot = (copy_num(lo), copy_num(&mid));
                        }
                        if let Some(slot) = right.get_mut(idx) {
                            *slot = (mid, copy_num(hi));
                        }
                        let a = carlson_enclosure(op, kind, &left, prec, depth.saturating_add(1))?;
                        let b = carlson_enclosure(op, kind, &right, prec, depth.saturating_add(1))?;
                        let (Some(a_iv), Some(b_iv)) =
                            (endpoints(op, &a, prec)?, endpoints(op, &b, prec)?)
                        else {
                            return Ball::all_reals(prec);
                        };
                        return result_interval(
                            op,
                            &min_num(a_iv.0, b_iv.0),
                            &max_num(a_iv.1, b_iv.1),
                            prec,
                        );
                    }
                }
            }
        }
    }
    carlson_duplication(op, kind, ivs, prec)
}

/// Interval addition, directed outward at `wp`.
fn iv_add(a: &Interval, b: &Interval, wp: Precision) -> Interval {
    (
        copy_num(&a.0).add_w(&b.0, wp, RoundingMode::Down),
        copy_num(&a.1).add_w(&b.1, wp, RoundingMode::Up),
    )
}

/// Interval multiplication for nonnegative intervals, directed outward at `wp`.
fn iv_mul_pos(a: &Interval, b: &Interval, wp: Precision) -> Interval {
    (
        copy_num(&a.0).mul_w(&b.0, wp, RoundingMode::Down),
        copy_num(&a.1).mul_w(&b.1, wp, RoundingMode::Up),
    )
}

/// Interval square root for a nonnegative interval, directed outward at `wp`.
fn iv_sqrt(a: &Interval, wp: Precision) -> Interval {
    (
        max_num(copy_num(&a.0), num(0)).sqrt(wp, RoundingMode::Down),
        max_num(copy_num(&a.1), num(0)).sqrt(wp, RoundingMode::Up),
    )
}

/// Carlson duplication enclosure (16.S4c.6): iterate
/// `lambda = sqrt(xy) + sqrt(yz) + sqrt(zx)`, `x' = (x + lambda) / 4` (likewise `y, z`, and
/// `p` for `RJ`) in directed interval arithmetic at `wp = prec + 64` (interval, not ball,
/// arithmetic: ball radius arithmetic would inflate the state width through the correlated
/// `lambda`), accumulating the `RD`/`RJ` correction terms as intervals, until the scaled
/// deviation bound `r` (see `carlson_deviation`) is below 1 and either at most `2^-(wp + 3)`
/// or at the input-radius floor. The remainder over the final rectangle is
/// `mu^(-1/2) (1 +- (1/2) (1-r)^(-3/2) r)` for `RF` (no `4^-n` factor: `RF` is invariant
/// under duplication) and `4^-n mu^(-3/2) (1 +- (3/2) (1-r)^(-5/2) r)` for `RD`/`RJ`, from the
/// scaled integral and its partial-derivative bounds on the deviation box; sound at any
/// stopping point with `r < 1`, and `Resource` if `r` never drops below 1 within the cap.
fn carlson_duplication(
    op: &'static str,
    kind: CarlsonKind,
    ivs: &[Interval],
    prec: Precision,
) -> BoundResult<Ball> {
    let wp = working_prec(op, prec)?;
    let up = RoundingMode::Up;
    let down = RoundingMode::Down;
    let mut state: Vec<Interval> = ivs
        .iter()
        .map(|(l, h)| (copy_num(l), copy_num(h)))
        .collect();
    let mut acc: Interval = (num(0), num(0));
    let mut factor_exp: i64 = 0;
    let mut prev_r: Option<ExactNum> = None;
    let cap = wp.checked_div(2).unwrap_or(0).saturating_add(128);
    let target = num(1).ldexp_w(
        0i64.saturating_sub(i64::try_from(wp).unwrap_or(i64::MAX).saturating_add(3)),
        wp,
        down,
    );
    // Input-radius floor estimate: 4 * max half-width / mu_lo; r cannot fall far below it.
    let rho0 = {
        let mut mu_lo0 = num(0);
        let mut half_max = num(0);
        for (lo, hi) in ivs.iter().take(3) {
            mu_lo0 = mu_lo0.add_w(lo, wp, down);
            half_max = max_num(half_max, copy_num(hi).sub_w(lo, wp, up).ldexp_w(-1, wp, up));
        }
        mu_lo0 = mu_lo0.div_w(&num(3), wp, down);
        if cmp(&mu_lo0, &num(0)) == Some(Ordering::Greater) {
            half_max.div_w(&mu_lo0, wp, up).ldexp_w(2, wp, up)
        } else {
            num(1).ldexp_w(-3, wp, up)
        }
    };
    for iter in 0..cap {
        let (mu_lo, mu_hi, r) = carlson_deviation(&state, wp);
        let half = num(1).ldexp_w(-1, wp, down);
        let plateau = match &prev_r {
            Some(prev) => {
                iter >= 16
                    && cmp(&r, &half) == Some(Ordering::Less)
                    && cmp(
                        &copy_num(&r).mul_w(&num(4), wp, up),
                        &copy_num(prev).mul_w(&num(3), wp, down),
                    ) != Some(Ordering::Less)
            }
            None => false,
        };
        let tight = cmp(&r, &target) != Some(Ordering::Greater);
        let floored = cmp(&r, &half) == Some(Ordering::Less)
            && (cmp(&r, &rho0) != Some(Ordering::Greater) || plateau);
        if cmp(&r, &num(1)) == Some(Ordering::Less) && (tight || floored) {
            let rem_factor = match kind {
                CarlsonKind::Rf => 0,
                CarlsonKind::Rd | CarlsonKind::Rj => factor_exp,
            };
            return carlson_remainder(op, kind, &acc, rem_factor, (&mu_lo, &mu_hi), &r, (prec, wp));
        }
        prev_r = Some(r);
        // One duplication step in interval arithmetic (all quantities nonnegative).
        let x = iv_clone(state.first().ok_or_else(|| resource(op, "carlson state"))?);
        let y = iv_clone(state.get(1).ok_or_else(|| resource(op, "carlson state"))?);
        let z = iv_clone(state.get(2).ok_or_else(|| resource(op, "carlson state"))?);
        let sx = iv_sqrt(&x, wp);
        let sy = iv_sqrt(&y, wp);
        let sz = iv_sqrt(&z, wp);
        let lambda = iv_add(
            &iv_add(&iv_mul_pos(&sx, &sy, wp), &iv_mul_pos(&sy, &sz, wp), wp),
            &iv_mul_pos(&sz, &sx, wp),
            wp,
        );
        match kind {
            CarlsonKind::Rf => {}
            CarlsonKind::Rd => {
                // acc += 4^-n * 3 / (sqrt(z) (z + lambda)), interval form.
                let den = iv_mul_pos(&sz, &iv_add(&z, &lambda, wp), wp);
                let term = (
                    num(3).div_w(&den.1, wp, down).ldexp_w(factor_exp, wp, down),
                    num(3).div_w(&den.0, wp, up).ldexp_w(factor_exp, wp, up),
                );
                acc = iv_add(&acc, &term, wp);
            }
            CarlsonKind::Rj => {
                // acc += 4^-n * 3 * RC(alpha, beta), alpha = (p (sx+sy+sz) + sx sy sz)^2,
                // beta = p (p + lambda)^2, interval form.
                let p = iv_clone(state.get(3).ok_or_else(|| resource(op, "carlson state"))?);
                let ssum = iv_add(&iv_add(&sx, &sy, wp), &sz, wp);
                let prod = iv_mul_pos(&iv_mul_pos(&sx, &sy, wp), &sz, wp);
                let alpha_base = iv_add(&iv_mul_pos(&p, &ssum, wp), &prod, wp);
                let alpha = iv_mul_pos(&alpha_base, &alpha_base, wp);
                let p_lambda = iv_add(&p, &lambda, wp);
                let beta = iv_mul_pos(&p, &iv_mul_pos(&p_lambda, &p_lambda, wp), wp);
                let mut cc = consts(op)?;
                let rc_lo = rc_point(&alpha.1, &beta.1, wp, down, &mut cc);
                let rc_hi = rc_point(&alpha.0, &beta.0, wp, up, &mut cc);
                let term = (
                    rc_lo.mul_w(&num(3), wp, down).ldexp_w(factor_exp, wp, down),
                    rc_hi.mul_w(&num(3), wp, up).ldexp_w(factor_exp, wp, up),
                );
                acc = iv_add(&acc, &term, wp);
            }
        }
        state = state
            .iter()
            .map(|arg| {
                let s = iv_add(arg, &lambda, wp);
                (s.0.ldexp_w(-2, wp, down), s.1.ldexp_w(-2, wp, up))
            })
            .collect();
        factor_exp = factor_exp.saturating_sub(2);
    }
    Err(resource(op, "carlson duplication did not converge"))
}

/// Mean interval `[mu_lo, mu_hi]` of `x, y, z` over the state rectangle and the scaled deviation
/// bound `r >= max |mu - arg| / mu` over the rectangle (including `p` for `RJ`), all directed
/// outward (16.S4c.6). `r` is a huge sentinel when `mu_lo <= 0`.
fn carlson_deviation(state: &[Interval], wp: Precision) -> (ExactNum, ExactNum, ExactNum) {
    let up = RoundingMode::Up;
    let down = RoundingMode::Down;
    let mut mu_lo = num(0);
    let mut mu_hi = num(0);
    for (lo, hi) in state.iter().take(3) {
        mu_lo = mu_lo.add_w(lo, wp, down);
        mu_hi = mu_hi.add_w(hi, wp, up);
    }
    mu_lo = mu_lo.div_w(&num(3), wp, down);
    mu_hi = mu_hi.div_w(&num(3), wp, up);
    if cmp(&mu_lo, &num(0)) != Some(Ordering::Greater) {
        return (mu_lo, mu_hi, num(1).ldexp_w(1 << 20, wp, up));
    }
    let mut dev = num(0);
    for (lo, hi) in state {
        let d1 = abs_num(&copy_num(&mu_hi).sub_w(lo, wp, up));
        let d2 = abs_num(&copy_num(hi).sub_w(&mu_lo, wp, up));
        dev = max_num(dev, max_num(d1, d2));
    }
    let r = dev.div_w(&mu_lo, wp, up);
    (mu_lo, mu_hi, r)
}

/// Remainder interval and final assembly for `carlson_duplication` (16.S4c.6): the accumulator
/// interval plus `2^factor_exp` times the remainder interval, rounded to `prec`.
fn carlson_remainder(
    op: &'static str,
    kind: CarlsonKind,
    acc: &Interval,
    factor_exp: i64,
    mu: (&ExactNum, &ExactNum),
    r: &ExactNum,
    prec_wp: (Precision, Precision),
) -> BoundResult<Ball> {
    let (prec, wp) = prec_wp;
    let up = RoundingMode::Up;
    let down = RoundingMode::Down;
    let (mu_lo, mu_hi) = mu;
    // coeff = c * (1 - r)^(-e) * r directed up, c = 1/2, e = 3/2 (RF) or c = 3/2, e = 5/2.
    let t = num(1).sub_w(r, wp, down);
    let sqrt_t_down = t.sqrt(wp, down);
    let coeff = match kind {
        CarlsonKind::Rf => {
            let den = copy_num(&t).mul_w(&sqrt_t_down, wp, down);
            num(1)
                .div_w(&den, wp, up)
                .mul_w(r, wp, up)
                .ldexp_w(-1, wp, up)
        }
        CarlsonKind::Rd | CarlsonKind::Rj => {
            let den = copy_num(&t)
                .mul_w(&t, wp, down)
                .mul_w(&sqrt_t_down, wp, down);
            num(3)
                .div_w(&den, wp, up)
                .mul_w(r, wp, up)
                .ldexp_w(-1, wp, up)
        }
    };
    let (pow_lo, pow_hi) = match kind {
        CarlsonKind::Rf => (
            num(1).div_w(&mu_hi.sqrt(wp, up), wp, down),
            num(1).div_w(&mu_lo.sqrt(wp, down), wp, up),
        ),
        CarlsonKind::Rd | CarlsonKind::Rj => (
            num(1).div_w(
                &copy_num(mu_hi).mul_w(&mu_hi.sqrt(wp, up), wp, up),
                wp,
                down,
            ),
            num(1).div_w(
                &copy_num(mu_lo).mul_w(&mu_lo.sqrt(wp, down), wp, down),
                wp,
                up,
            ),
        ),
    };
    let one_minus = num(1).sub_w(&coeff, wp, down);
    let one_plus = num(1).add_w(&coeff, wp, up);
    let rem_lo = pow_lo
        .mul_w(&one_minus, wp, down)
        .ldexp_w(factor_exp, wp, down);
    let rem_hi = pow_hi.mul_w(&one_plus, wp, up).ldexp_w(factor_exp, wp, up);
    let total_lo = copy_num(&acc.0).add_w(&rem_lo, wp, down);
    let total_hi = copy_num(&acc.1).add_w(&rem_hi, wp, up);
    result_interval(op, &total_lo, &total_hi, prec)
}

impl Ball {
    /// Polylogarithm `Li_n(self)` at integer order `n` (CONTRACT 16.S4c.7). General real order
    /// `Li_s` is deferred; orders above 4096 are `Resource`, a stated cap. The num `polylog`
    /// kernel is documented `Accuracy: unspecified` and is not trusted.
    ///
    /// `Li_0(z) = z / (1 - z)` and `Li_1(z) = -ln(1 - z)` are composed from certified balls
    /// (`Li_1` domain `z < 1`; exact `z = 1` is `Domain` under both policies for both, a ball
    /// containing `1` is `Domain` under `Strict` and all reals under `Clip`). `Li_2` covers
    /// `z <= 1` by the series on `|z| <= 15/16`, the reflection
    /// `Li_2(z) = pi^2/6 - ln(z) ln(1-z) - Li_2(1-z)` for `z >= 1/2`, the inversion
    /// `Li_2(z) = -Li_2(1/z) - pi^2/6 - ln^2(-z)/2` for `z <= -2`, and the Landen identity
    /// `Li_2(z) = -Li_2(z/(z-1)) - ln^2(1-z)/2` between, subdividing a ball that straddles a
    /// region boundary. For `n >= 3` the certified region is the series on `|z| <= 15/16` plus
    /// the exact points `z = 1` (`zeta(n)`) and `z = -1` (`-(1 - 2^(1-n)) zeta(n)`); a non-exact
    /// ball reaching outside `|z| <= 15/16` is `Resource`, a stated uncertified region. For
    /// `n >= 2`, `z > 1` is `Domain`: a ball with `lo > 1` under both policies, one reaching
    /// above `1` `Domain` under `Strict`, clipped to `z <= 1` under `Clip` for `n = 2` and
    /// `Resource` under `Clip` for `n >= 3`. `Li_n(0) = 0` exact at every valid `prec`.
    ///
    /// # Errors
    /// `InvalidArgument` for a bad `prec` (checked first); `Domain` per `policy`; `Resource` at
    /// the ceiling, for `n > 4096`, and in the stated uncertified region.
    pub fn polylog(&self, n: usize, prec: Precision, policy: &DomainPolicy) -> BoundResult<Ball> {
        const OP: &str = "Ball::polylog";
        check_prec(OP, prec)?;
        if n > MAX_POLYLOG_ORDER {
            return Err(resource(OP, "order above 4096 is not certified (16.S4c.7)"));
        }
        if exact_point(self, 0) {
            return Ball::exact(num(0), prec);
        }
        let strict = is_strict(policy);
        let (lo_sign, hi_sign) = endpoint_signs(self, 1);
        if n <= 1 {
            if exact_point(self, 1) {
                return Err(domain(OP, "z = 1"));
            }
            if lo_sign != Ordering::Greater && hi_sign != Ordering::Less {
                return unbounded(OP, prec, strict);
            }
            if n == 1 && lo_sign == Ordering::Greater {
                return Err(domain(OP, "the ball misses z < 1"));
            }
            let wp = working_prec(OP, prec)?;
            let one_minus = Ball::exact_w(num(1), wp)?.sub_w(self, wp)?;
            let out = if n == 0 {
                clone_ball(self, wp)?.div_w(&one_minus, wp)?
            } else {
                ln_ball(&one_minus, wp)?.negated()
            };
            return ball_to_prec(OP, &out, prec);
        }
        if lo_sign == Ordering::Greater {
            return Err(domain(OP, "the ball misses z <= 1"));
        }
        if hi_sign == Ordering::Greater {
            if strict {
                return Err(domain(OP, "the ball reaches above z = 1"));
            }
            if n >= 3 {
                return Err(resource(
                    OP,
                    "clip above z = 1 is not certified for n >= 3 (16.S4c.7)",
                ));
            }
        }
        let wp = working_prec(OP, prec)?;
        let Some((lo, hi)) = endpoints(OP, self, prec)? else {
            return unbounded(OP, prec, strict);
        };
        let hi = min_num(hi, num(1));
        if n == 2 {
            if exact_point(self, 1) {
                let pi = pi_ball(wp)?;
                let out = pi.sqr_w(wp)?.div_w(&Ball::exact_w(num(6), wp)?, wp)?;
                return ball_to_prec(OP, &out, prec);
            }
            if exact_point(self, -1) {
                let pi = pi_ball(wp)?;
                let out = pi
                    .sqr_w(wp)?
                    .div_w(&Ball::exact_w(num(12), wp)?, wp)?
                    .negated();
                return ball_to_prec(OP, &out, prec);
            }
            let out = polylog2_interval(OP, &lo, &hi, wp, 0)?;
            return ball_to_prec(OP, &out, prec);
        }
        // n >= 3: exact +-1 through zeta, else the certified series region.
        if exact_point(self, 1) || exact_point(self, -1) {
            let zeta = Ball::exact_w(num(i64::try_from(n).unwrap_or(i64::MAX)), wp)?
                .riemann_zeta(wp, &DomainPolicy::Strict)?;
            if exact_point(self, 1) {
                return ball_to_prec(OP, &zeta, prec);
            }
            let ln2 = ln_int_ball(2, wp)?;
            let one_minus_n = Ball::exact_w(
                num(1).sub_full_prec(&num(i64::try_from(n).unwrap_or(i64::MAX))),
                wp,
            )?;
            let pow2 = exp_ball(&one_minus_n.mul_w(&ln2, wp)?, wp)?;
            let factor = Ball::exact_w(num(1), wp)?.sub_w(&pow2, wp)?;
            let out = factor.mul_w(&zeta, wp)?.negated();
            return ball_to_prec(OP, &out, prec);
        }
        let bound = num(15).div_w(&num(16), wp, RoundingMode::Down);
        let neg_bound = num(0).sub_w(&bound, wp, RoundingMode::Up);
        if cmp(&hi, &bound) == Some(Ordering::Greater)
            || cmp(&lo, &neg_bound) == Some(Ordering::Less)
        {
            return Err(resource(
                OP,
                "outside the certified series region |z| <= 15/16 for n >= 3 (16.S4c.7)",
            ));
        }
        let z = result_interval(OP, &lo, &hi, wp)?;
        let out = polylog_series(OP, n, &z, (&lo, &hi), wp)?;
        ball_to_prec(OP, &out, prec)
    }
}

/// Stated integer-order cap for `polylog` (16.S4c.7).
const MAX_POLYLOG_ORDER: usize = 4096;

/// `Li_2` over the interval `[lo, hi]` with `hi <= 1`, at working precision `wp` (16.S4c.7):
/// series, reflection, inversion, or Landen identity by region, subdividing at the midpoint
/// when the interval straddles a region boundary (depth at most 64, then `Resource`).
fn polylog2_interval(
    op: &'static str,
    lo: &ExactNum,
    hi: &ExactNum,
    wp: Precision,
    depth: usize,
) -> BoundResult<Ball> {
    let bound = num(15).div_w(&num(16), wp, RoundingMode::Down);
    let neg_bound = num(0).sub_w(&bound, wp, RoundingMode::Up);
    let z = result_interval(op, lo, hi, wp)?;
    if cmp(hi, &bound) != Some(Ordering::Greater) && cmp(lo, &neg_bound) != Some(Ordering::Less) {
        return polylog_series(op, 2, &z, (lo, hi), wp);
    }
    if cmp(lo, &bound) != Some(Ordering::Less) {
        // [15/16, 1]: Li_2 is increasing there, hull of Li_2(lo) and pi^2/6 (the reflection
        // log term is singular at z = 1 although its product tends to 0).
        let lower = polylog_series(op, 2, &result_interval(op, lo, lo, wp)?, (lo, lo), wp)?;
        let pi = pi_ball(wp)?;
        let upper = pi.sqr_w(wp)?.div_w(&Ball::exact_w(num(6), wp)?, wp)?;
        let (Some(a_iv), Some(b_iv)) = (endpoints(op, &lower, wp)?, endpoints(op, &upper, wp)?)
        else {
            return Ball::all_reals(wp);
        };
        return result_interval(op, &min_num(a_iv.0, b_iv.0), &max_num(a_iv.1, b_iv.1), wp);
    }
    let half = num(1).ldexp_w(-1, wp, RoundingMode::Down);
    if cmp(lo, &half) != Some(Ordering::Less) && cmp(hi, &num(1)) == Some(Ordering::Less) {
        // Reflection: pi^2/6 - ln(z) ln(1-z) - Li_2(1-z), 1-z in [0, 1/2].
        let pi = pi_ball(wp)?;
        let pi2_6 = pi.sqr_w(wp)?.div_w(&Ball::exact_w(num(6), wp)?, wp)?;
        let one_minus = Ball::exact_w(num(1), wp)?.sub_w(&z, wp)?;
        let inner = polylog_series(op, 2, &one_minus, (&num(0), &half), wp)?;
        let log_term = ln_ball(&z, wp)?.mul_w(&ln_ball(&one_minus, wp)?, wp)?;
        return pi2_6.sub_w(&log_term, wp)?.sub_w(&inner, wp);
    }
    if cmp(hi, &num(-2)) != Some(Ordering::Greater) {
        // Inversion: -Li_2(1/z) - pi^2/6 - ln^2(-z)/2, 1/z in [-1/2, 0].
        let pi = pi_ball(wp)?;
        let pi2_6 = pi.sqr_w(wp)?.div_w(&Ball::exact_w(num(6), wp)?, wp)?;
        let inv_z = Ball::exact_w(num(1), wp)?.div_w(&z, wp)?;
        let neg_half = num(-1).ldexp_w(-1, wp, RoundingMode::Up);
        let inner = polylog_series(op, 2, &inv_z, (&neg_half, &num(0)), wp)?;
        let ln_neg = ln_ball(&z.negated(), wp)?;
        let log_term = ln_neg.sqr_w(wp)?.mul_2exp_w(-1, wp)?;
        return inner.negated().sub_w(&pi2_6, wp)?.sub_w(&log_term, wp);
    }
    if cmp(lo, &num(-2)) != Some(Ordering::Less) && cmp(hi, &num(0)) == Some(Ordering::Less) {
        // Landen: -Li_2(z/(z-1)) - ln^2(1-z)/2, z/(z-1) in [0, 2/3].
        let z_minus_one = clone_ball(&z, wp)?.sub_w(&Ball::exact_w(num(1), wp)?, wp)?;
        let ratio = clone_ball(&z, wp)?.div_w(&z_minus_one, wp)?;
        let two_thirds = num(2).div_w(&num(3), wp, RoundingMode::Up);
        let inner = polylog_series(op, 2, &ratio, (&num(0), &two_thirds), wp)?;
        let one_minus = Ball::exact_w(num(1), wp)?.sub_w(&z, wp)?;
        let ln_term = ln_ball(&one_minus, wp)?.sqr_w(wp)?.mul_2exp_w(-1, wp)?;
        return inner.negated().sub_w(&ln_term, wp);
    }
    if depth >= 64 {
        return Err(resource(op, "polylog2 subdivision depth"));
    }
    let mid =
        copy_num(lo)
            .add_w(hi, wp, RoundingMode::ToEven)
            .ldexp_w(-1, wp, RoundingMode::ToEven);
    if cmp(&mid, lo) != Some(Ordering::Greater) || cmp(&mid, hi) != Some(Ordering::Less) {
        return Err(resource(op, "polylog2 subdivision midpoint"));
    }
    let a = polylog2_interval(op, lo, &mid, wp, depth.saturating_add(1))?;
    let b = polylog2_interval(op, &mid, hi, wp, depth.saturating_add(1))?;
    let (Some(a_iv), Some(b_iv)) = (endpoints(op, &a, wp)?, endpoints(op, &b, wp)?) else {
        return Ball::all_reals(wp);
    };
    result_interval(op, &min_num(a_iv.0, b_iv.0), &max_num(a_iv.1, b_iv.1), wp)
}

/// `Li_n(z) = sum_{k>=1} z^k / k^n` in ball arithmetic at `wp`, for a ball `z` whose interval
/// `[lo, hi]` lies inside `|z| <= q < 1` (16.S4c.7). Terms are summed until the proven tail
/// bound `q^(N+1) / ((N+1)^n (1-q))` is at most `2^-(wp + 8)`, then widened for explicitly.
/// Each denominator `k^n` enters as a directed interval ball, so no rounded denominator is
/// trusted.
fn polylog_series(
    op: &'static str,
    n: usize,
    z: &Ball,
    iv: (&ExactNum, &ExactNum),
    wp: Precision,
) -> BoundResult<Ball> {
    let up = RoundingMode::Up;
    let down = RoundingMode::Down;
    let (lo, hi) = iv;
    let q = max_num(abs_num(lo), abs_num(hi));
    if cmp(&q, &num(1)) != Some(Ordering::Less) {
        return Err(resource(op, "polylog series outside |z| < 1"));
    }
    let target = num(1).ldexp_w(
        0i64.saturating_sub(i64::try_from(wp).unwrap_or(i64::MAX).saturating_add(8)),
        wp,
        down,
    );
    let cap = wp.saturating_mul(16).saturating_add(1024);
    let mut sum = Ball::exact_w(num(0), wp)?;
    let mut power = Ball::exact_w(num(1), wp)?;
    let mut tail = num(1).ldexp_w(1 << 20, wp, up);
    for k in 1..=cap {
        power = power.mul_w(z, wp)?;
        let k_num = num(i64::try_from(k).unwrap_or(i64::MAX));
        let den_lo = k_num.powi(n, wp, down);
        let den_hi = k_num.powi(n, wp, up);
        let den = result_interval(op, &den_lo, &den_hi, wp)?;
        let term = clone_ball(&power, wp)?.div_w(&den, wp)?;
        sum = sum.add_w(&term, wp)?;
        tail = polylog_tail(op, n, k, &q, wp)?;
        if cmp(&tail, &target) != Some(Ordering::Greater) {
            break;
        }
        if k == cap {
            return Err(resource(op, "polylog series term cap"));
        }
    }
    widen_ball(op, &sum, &tail, wp)
}

/// Proven tail bound after `k` terms: `q^(k+1) / ((k+1)^n (1-q))`, directed up through
/// `exp((k+1) ln q - n ln(k+1)) / (1-q)` (16.S4c.7). Zero `q` has zero tail.
fn polylog_tail(
    op: &'static str,
    n: usize,
    k: usize,
    q: &ExactNum,
    wp: Precision,
) -> BoundResult<ExactNum> {
    let up = RoundingMode::Up;
    let down = RoundingMode::Down;
    if q.is_zero() {
        return Ok(num(0));
    }
    let mut cc = consts(op)?;
    let kp1 = k.saturating_add(1);
    let kp1_num = num(i64::try_from(kp1).unwrap_or(i64::MAX));
    let ln_q_up = Kernel::Ln.eval(q, wp, up, &mut cc);
    let ln_kp1_down = Kernel::Ln.eval(&kp1_num, wp, down, &mut cc);
    let exponent = kp1_num.mul_w(&ln_q_up, wp, up).sub_w(
        &num(i64::try_from(n).unwrap_or(i64::MAX)).mul_w(&ln_kp1_down, wp, down),
        wp,
        up,
    );
    let numer = Kernel::Exp.eval(&exponent, wp, up, &mut cc);
    let den = num(1).sub_w(q, wp, down);
    Ok(numer.div_w(&den, wp, up))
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
