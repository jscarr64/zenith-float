//! Ball Wright omega (survey row R087, family `wright-omega`):
//! enclosures of `omega(z)`, the solution of `omega + Log omega = z`
//! with the principal logarithm, over real and complex balls. Only
//! Wright omega is in this slice: the generalized Lambert function
//! and polylog multi-valued branch continuation named in R087 are
//! deferred.
//!
//! Semantics. The real restriction `omega(x) = W_0(e^x) > 0` is
//! strictly increasing, so `Ball::wright_omega` encloses by
//! endpoint evaluation of the exact kernel, inflated for its
//! working-precision class. An all-reals input has image
//! `(0, inf)`: `Strict` is `Domain`, `Clip` is all reals (the
//! Lambert unbounded precedent). `CBall::wright_omega` delegates
//! to the real enclosure when the imaginary part is exact zero.
//! Otherwise it certifies by the Krawczyk interval-Newton operator
//! for `F(w, z) = w + Log w - z` over the input rectangle, with
//! the complex logarithm enclosed as `ln|w| + i atan2`. An input
//! rectangle straddling a branch cut (`Im z = +-pi`, `Re z <= -1`)
//! has a discontinuous image: `Strict` is `Domain`, `Clip` is all
//! complex. When Krawczyk cannot certify (a wide or near-branch
//! rectangle), the answer is all complex under both policies: an
//! honest wide enclosure, never a false tight one. `omega(1) = 1`
//! is exact, so the ceiling precision answers at that point.

use zenith_float_num::{Consts, ExactComplex, ExactNum, RoundingMode, EXPONENT_MIN};

use crate::ball::Ball;
use crate::cball::CBall;
use crate::error::{BoundError, BoundResult};
use crate::mag::Mag;
use crate::policy::DomainPolicy;
use crate::precision::{Precision, MAX_PRECISION, MIN_PRECISION};

/// Guard bits over `prec` for ball composition (capped at the ceiling).
const GUARD_BITS: Precision = 64;
/// Guard bits over `prec` for exact-kernel endpoint/midpoint values.
const KERNEL_GUARD: Precision = 128;
/// Inflation exponent shift covering the kernel's 32 lost bits.
const INFLATE_SHIFT: i64 = 48;
/// `0.1b` as a `from_mag_parts` mantissa.
const TOP: u64 = 0x8000_0000_0000_0000;
/// Every Ball midpoint rounds to nearest, ties to even.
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

fn is_strict(policy: &DomainPolicy) -> bool {
    matches!(policy, DomainPolicy::Strict)
}

/// A fresh `Mag` equal to `r`, rebuilt from its canonical parts.
fn mag_again(r: &Mag) -> BoundResult<Mag> {
    match (r.mant(), r.exp()) {
        (Some(m), Some(e)) => Mag::finite(m, e),
        (None, _) | (_, None) => Ok(Mag::infinity()),
    }
}

/// A ball equal to `b`, rebuilt from its public parts.
fn ball_again(b: &Ball) -> BoundResult<Ball> {
    let mid = b.mid().add_full_prec(&ExactNum::from(0i64));
    Ball::from_mid_rad(mid, mag_again(b.rad())?, b.prec())
}

/// A complex ball equal to `b`, rebuilt part by part.
fn cball_again(b: &CBall) -> BoundResult<CBall> {
    CBall::new(ball_again(b.re())?, ball_again(b.im())?)
}

/// The exact integer ball `v` at width `wp`.
fn exact_int(v: i64, wp: Precision) -> BoundResult<Ball> {
    Ball::exact(ExactNum::from(v), wp)
}

/// `2^k` as an exact value, floored at the exponent range.
fn pow2(op: &'static str, k: i64) -> BoundResult<ExactNum> {
    let e = k
        .max(EXPONENT_MIN)
        .checked_add(1)
        .ok_or_else(|| resource(op, "power of two"))?;
    ExactNum::from_mag_parts(TOP, e, 64).map_err(|_| resource(op, "power of two"))
}

/// Inflation covering the exact kernel's working-precision error
/// for a value of exponent `exp` delivered at `prec`.
fn inflate(op: &'static str, exp: i64, prec: Precision) -> BoundResult<ExactNum> {
    let p = i64::try_from(prec).unwrap_or(i64::MAX);
    let k = exp
        .checked_sub(p)
        .and_then(|v| v.checked_add(INFLATE_SHIFT))
        .ok_or_else(|| resource(op, "inflation exponent"))?;
    pow2(op, k)
}

fn finite(x: &ExactNum) -> bool {
    !x.is_nan() && !x.is_inf()
}

/// `(mid - rad, mid + rad)` exactly, or `None` when unbounded.
fn endpoints(x: &Ball) -> Option<(ExactNum, ExactNum)> {
    if x.rad().is_infinity() {
        return None;
    }
    if x.rad().is_zero() {
        return Some((
            x.mid().add_full_prec(&ExactNum::from(0i64)),
            x.mid().add_full_prec(&ExactNum::from(0i64)),
        ));
    }
    let rn = x.rad().to_exact_num().ok()?;
    Some((x.mid().sub_full_prec(&rn), x.mid().add_full_prec(&rn)))
}

/// The ball `[l, h]` at `prec`: midpoint rounded to nearest,
/// radius the larger exact distance to an end, rounded up.
fn interval_ball(
    op: &'static str,
    l: &ExactNum,
    h: &ExactNum,
    prec: Precision,
) -> BoundResult<Ball> {
    if !finite(l) || !finite(h) {
        return Ball::all_reals(prec);
    }
    let mid = l.add_full_prec(h).ldexp(-1, prec, MID_RM);
    if !finite(&mid) {
        return Ball::all_reals(prec);
    }
    let above = h.sub_full_prec(&mid);
    let below = mid.sub_full_prec(l);
    let rad = Mag::from_exact_num(&above).max(Mag::from_exact_num(&below));
    let _ = op;
    Ball::from_mid_rad(mid, rad, prec)
}

/// One part rounded from the working width to `prec`, charging
/// the rounding to the radius.
fn finish_part(part: Ball, prec: Precision) -> BoundResult<Ball> {
    let zero = Ball::exact(ExactNum::from(0i64), prec)?;
    part.add(&zero, prec)
}

/// Working width `prec + guard`, capped at the ceiling.
fn capped(prec: Precision, guard: Precision) -> Precision {
    prec.checked_add(guard)
        .filter(|w| *w <= MAX_PRECISION)
        .unwrap_or(prec)
}

impl Ball {
    /// Wright omega `omega(x) = W_0(e^x)` enclosed at `prec`: the
    /// positive real solution of `omega + ln omega = x`, strictly
    /// increasing, enclosed by inflated endpoint evaluation of the
    /// exact kernel. `omega(1) = 1` exactly.
    ///
    /// # Errors
    /// `InvalidArgument` for a bad `prec` (checked first); an
    /// all-reals input is `Domain` under `Strict` and all reals
    /// under `Clip` (its image is `(0, inf)`); `Resource` when the
    /// exact kernel refuses.
    pub fn wright_omega(&self, prec: Precision, policy: &DomainPolicy) -> BoundResult<Ball> {
        let op = "Ball::wright_omega";
        check_prec(op, prec)?;
        if self.rad().is_zero() && self.mid().compare(&ExactNum::from(1i64)) == Some(0) {
            return Ball::exact(ExactNum::from(1i64), prec);
        }
        let Some((lo, hi)) = endpoints(self) else {
            return if is_strict(policy) {
                Err(domain(op, "all-reals input has unbounded image"))
            } else {
                Ball::all_reals(prec)
            };
        };
        if !finite(&lo) || !finite(&hi) {
            return if is_strict(policy) {
                Err(domain(op, "unbounded input"))
            } else {
                Ball::all_reals(prec)
            };
        }
        let mut cc = Consts::new().map_err(|_| resource(op, "zf constants cache"))?;
        let kp = capped(prec, KERNEL_GUARD);
        let v_lo = lo.wright_omega(kp, RoundingMode::Down, &mut cc);
        let v_hi = hi.wright_omega(kp, RoundingMode::Up, &mut cc);
        if v_lo.is_nan() || v_hi.is_nan() {
            return Err(resource(op, "exact kernel refused"));
        }
        let d_lo = inflate(op, v_lo.exponent().unwrap_or(0), prec)?;
        let d_hi = inflate(op, v_hi.exponent().unwrap_or(0), prec)?;
        let l = v_lo.sub_full_prec(&d_lo);
        let h = v_hi.add_full_prec(&d_hi);
        interval_ball(op, &l, &h, prec)
    }
}

/// Complex logarithm of a box avoiding the negative real axis:
/// `ln|w| + i atan2(im, re)` in ball arithmetic.
fn clog(w: &CBall, wp: Precision) -> BoundResult<CBall> {
    let re = ball_again(w.re())?
        .hypot(w.im(), wp)?
        .ln(wp, &DomainPolicy::Strict)?;
    let im = ball_again(w.im())?.atan2(w.re(), wp, &DomainPolicy::Strict)?;
    CBall::new(re, im)
}

/// The box centered at `w0` with radius `r` in both parts.
fn box_around(w0: &ExactComplex, r: &ExactNum, wp: Precision) -> BoundResult<CBall> {
    let rad = Mag::from_exact_num(r);
    CBall::new(
        Ball::from_mid_rad(
            w0.re().add_full_prec(&ExactNum::from(0i64)),
            mag_again(&rad)?,
            wp,
        )?,
        Ball::from_mid_rad(w0.im().add_full_prec(&ExactNum::from(0i64)), rad, wp)?,
    )
}

/// True when the part interval contains `v`.
fn part_contains(part: &Ball, v: i64) -> bool {
    match endpoints(part) {
        Some((lo, hi)) => {
            let target = ExactNum::from(v);
            lo.compare(&target).is_some_and(|c| c <= 0)
                && hi.compare(&target).is_some_and(|c| c >= 0)
        }
        None => true,
    }
}

/// True when `inner` lies strictly inside `outer` in both parts.
fn strictly_inside(inner: &CBall, outer: &CBall) -> bool {
    for (a, b) in [(inner.re(), outer.re()), (inner.im(), outer.im())] {
        let (Some((a_lo, a_hi)), Some((b_lo, b_hi))) = (endpoints(a), endpoints(b)) else {
            return false;
        };
        if !(a_lo.compare(&b_lo).is_some_and(|c| c > 0)
            && a_hi.compare(&b_hi).is_some_and(|c| c < 0))
        {
            return false;
        }
    }
    true
}

/// Intersection of two boxes, part by part.
fn intersect(op: &'static str, a: &CBall, b: &CBall, wp: Precision) -> BoundResult<Option<CBall>> {
    let mut parts = Vec::new();
    for (x, y) in [(a.re(), b.re()), (a.im(), b.im())] {
        let (Some((x_lo, x_hi)), Some((y_lo, y_hi))) = (endpoints(x), endpoints(y)) else {
            return Ok(None);
        };
        let lo = if x_lo.compare(&y_lo).is_some_and(|c| c >= 0) {
            x_lo
        } else {
            y_lo
        };
        let hi = if x_hi.compare(&y_hi).is_some_and(|c| c <= 0) {
            x_hi
        } else {
            y_hi
        };
        if lo.compare(&hi).is_some_and(|c| c > 0) {
            return Ok(None);
        }
        parts.push(interval_ball(op, &lo, &hi, wp)?);
    }
    let mut it = parts.into_iter();
    match (it.next(), it.next()) {
        (Some(re), Some(im)) => Ok(Some(CBall::new(re, im)?)),
        _ => Ok(None),
    }
}

impl CBall {
    /// Wright omega `omega(z)` enclosed at `prec`: the solution of
    /// `omega + Log omega = z` with the principal logarithm
    /// (branch cuts `Im z = +-pi`, `Re z <= -1`). An exact-zero
    /// imaginary part delegates to the real enclosure. Otherwise
    /// the enclosure is certified by the Krawczyk interval-Newton
    /// operator; when it cannot certify, the answer is all complex
    /// under both policies.
    ///
    /// # Errors
    /// `InvalidArgument` for a bad `prec` (checked first); an
    /// all-reals part or a cut-straddling rectangle is `Domain`
    /// under `Strict` and all complex under `Clip`; `Resource`
    /// when the exact kernel refuses at the midpoint.
    pub fn wright_omega(&self, prec: Precision, policy: &DomainPolicy) -> BoundResult<CBall> {
        let op = "CBall::wright_omega";
        check_prec(op, prec)?;
        if self.im().rad().is_zero() && self.im().mid().is_zero() {
            let re = self.re().wright_omega(prec, policy)?;
            return CBall::new(re, exact_int(0, prec)?);
        }
        let strict = is_strict(policy);
        let (Some((re_lo, re_hi)), Some((im_lo, im_hi))) =
            (endpoints(self.re()), endpoints(self.im()))
        else {
            return if strict {
                Err(domain(op, "all-reals part has unbounded image"))
            } else {
                CBall::all_complex(prec)
            };
        };
        let wp = capped(prec, GUARD_BITS);
        // Cut straddle: Re reaches <= -1 and Im reaches +-pi
        // (directed pi bracket, so the test is conservative).
        let mut cc = Consts::new().map_err(|_| resource(op, "zf constants cache"))?;
        let pi_lo = cc.pi(wp, RoundingMode::Down);
        let pi_hi = cc.pi(wp, RoundingMode::Up);
        let reaches_cut_re = re_lo
            .compare(&ExactNum::from(-1i64))
            .is_some_and(|c| c <= 0);
        let hits_pi = im_lo.compare(&pi_hi).is_some_and(|c| c <= 0)
            && im_hi.compare(&pi_lo).is_some_and(|c| c >= 0);
        let neg_pi_lo = pi_hi.neg_ref();
        let neg_pi_hi = pi_lo.neg_ref();
        let hits_neg_pi = im_lo.compare(&neg_pi_hi).is_some_and(|c| c <= 0)
            && im_hi.compare(&neg_pi_lo).is_some_and(|c| c >= 0);
        if reaches_cut_re && (hits_pi || hits_neg_pi) {
            return if strict {
                Err(domain(op, "rectangle straddles a Wright omega branch cut"))
            } else {
                CBall::all_complex(prec)
            };
        }
        let _ = (re_hi, im_lo, im_hi);
        // Midpoint value from the exact kernel.
        let z0 = ExactComplex::new(
            self.re().mid().add_full_prec(&ExactNum::from(0i64)),
            self.im().mid().add_full_prec(&ExactNum::from(0i64)),
        );
        let kp = capped(prec, KERNEL_GUARD);
        let w0 = z0.wright_omega(kp, MID_RM, &mut cc);
        if w0.re().is_nan() || w0.im().is_nan() {
            return Err(resource(op, "exact kernel refused"));
        }
        // Derivative magnitude |w0 / (1 + w0)| for the first radius.
        let one = ExactComplex::new(ExactNum::from(1i64), ExactNum::from(0i64));
        let denom = ExactComplex::add_ref(&one, &w0, kp, MID_RM);
        let deriv = w0.div(&denom, kp, MID_RM).abs(kp, RoundingMode::Up);
        let rad_in = match (
            self.re().rad().to_exact_num(),
            self.im().rad().to_exact_num(),
        ) {
            (Ok(a), Ok(b)) => a.add_full_prec(&b),
            _ => return CBall::all_complex(prec),
        };
        let delta = inflate(op, w0.abs(kp, MID_RM).exponent().unwrap_or(0), prec)?;
        let mut radius = deriv
            .mul(&rad_in, wp, RoundingMode::Up)
            .add_full_prec(&delta)
            .mul(&ExactNum::from(4i64), wp, RoundingMode::Up);
        // Y = w0 / (1 + w0), the approximate inverse Jacobian.
        let y_c = w0.div(&denom, kp, MID_RM);
        let y_ball = CBall::new(
            Ball::from_mid_rad(
                y_c.re().add_full_prec(&ExactNum::from(0i64)),
                Mag::from_exact_num(&delta),
                wp,
            )?,
            Ball::from_mid_rad(
                y_c.im().add_full_prec(&ExactNum::from(0i64)),
                Mag::from_exact_num(&delta),
                wp,
            )?,
        )?;
        let z_ball = CBall::new(ball_again(self.re())?, ball_again(self.im())?)?;
        for _attempt in 0..12 {
            let w_box = box_around(&w0, &radius, wp)?;
            // The box must avoid (-inf, 0] and the points 0 and -1.
            let crosses_axis = part_contains(w_box.im(), 0)
                && endpoints(w_box.re()).is_some_and(|(lo, _hi)| {
                    lo.compare(&ExactNum::from(0i64)).is_some_and(|c| c <= 0)
                });
            if crosses_axis || (part_contains(w_box.re(), -1) && part_contains(w_box.im(), 0)) {
                return CBall::all_complex(prec);
            }
            match krawczyk(op, &w0, &w_box, &y_ball, &z_ball, &delta, wp)? {
                Some(k) if strictly_inside(&k, &w_box) => {
                    // Certified: shrink by intersection a few times.
                    let mut cur = match intersect(op, &k, &w_box, wp)? {
                        Some(v) => v,
                        None => k,
                    };
                    for _ in 0..6 {
                        match krawczyk(op, &w0, &cur, &y_ball, &z_ball, &delta, wp)? {
                            Some(next) => match intersect(op, &next, &cur, wp)? {
                                Some(shrunk) => cur = shrunk,
                                None => break,
                            },
                            None => break,
                        }
                    }
                    let (re, im) = (cur.re(), cur.im());
                    return CBall::new(
                        finish_part(ball_again(re)?, prec)?,
                        finish_part(ball_again(im)?, prec)?,
                    );
                }
                _ => {
                    radius = radius.mul(&ExactNum::from(4i64), wp, RoundingMode::Up);
                    if !finite(&radius) {
                        return CBall::all_complex(prec);
                    }
                }
            }
        }
        CBall::all_complex(prec)
    }
}

/// One Krawczyk step `w0 - Y F(w0, Z) + (I - Y F'(W)) (W - w0)`,
/// or `None` when a ball operation refuses (the caller widens or
/// falls back). `F(w, z) = w + Log w - z`, `F'(W) = 1 + 1 / W`.
fn krawczyk(
    op: &'static str,
    w0: &ExactComplex,
    w_box: &CBall,
    y_ball: &CBall,
    z_ball: &CBall,
    delta: &ExactNum,
    wp: Precision,
) -> BoundResult<Option<CBall>> {
    let _ = op;
    let w0_ball = box_around(w0, delta, wp)?;
    let f0 = match clog(&w0_ball, wp) {
        Ok(l) => match cball_again(&w0_ball)?.add(&l, wp) {
            Ok(s) => match s.sub(z_ball, wp) {
                Ok(v) => v,
                Err(_) => return Ok(None),
            },
            Err(_) => return Ok(None),
        },
        Err(_) => return Ok(None),
    };
    let one = CBall::new(exact_int(1, wp)?, exact_int(0, wp)?)?;
    let inv_w = match cball_again(&one)?.div(w_box, wp) {
        Ok(v) => v,
        Err(_) => return Ok(None),
    };
    let fp = match cball_again(&one)?.add(&inv_w, wp) {
        Ok(v) => v,
        Err(_) => return Ok(None),
    };
    let y_fp = match cball_again(y_ball)?.mul(&fp, wp) {
        Ok(v) => v,
        Err(_) => return Ok(None),
    };
    let i_minus = match one.sub(&y_fp, wp) {
        Ok(v) => v,
        Err(_) => return Ok(None),
    };
    // W - w0: the box recentered at zero.
    let w0_point = CBall::new(
        Ball::exact(w0.re().add_full_prec(&ExactNum::from(0i64)), wp)?,
        Ball::exact(w0.im().add_full_prec(&ExactNum::from(0i64)), wp)?,
    )?;
    let offset = match cball_again(w_box)?.sub(&w0_point, wp) {
        Ok(v) => v,
        Err(_) => return Ok(None),
    };
    let y_f0 = match cball_again(y_ball)?.mul(&f0, wp) {
        Ok(v) => v,
        Err(_) => return Ok(None),
    };
    let center = match cball_again(&w0_point)?.sub(&y_f0, wp) {
        Ok(v) => v,
        Err(_) => return Ok(None),
    };
    match center.add(&i_minus.mul(&offset, wp)?, wp) {
        Ok(v) => Ok(Some(v)),
        Err(_) => Ok(None),
    }
}
