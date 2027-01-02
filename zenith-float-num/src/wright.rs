//! Wright omega function (survey row R087, family `wright-omega`):
//! the complex-valued `omega(z)` solving `omega + Log omega = z`
//! with the principal logarithm, equivalently
//! `omega(z) = W_k(e^z)` for `k = ceil((Im z - pi) / (2 pi))` away
//! from the cuts. Branch points at `z = -1 +- i pi` (where
//! `omega = -1`); branch cuts `Im z = +-pi`, `Re z <= -1`. Across
//! `Im z = +-pi` with `Re z > -1` the function is analytic (no cut
//! there). On an exact cut the `k` convention above takes the limit
//! from below in imaginary part on both cuts; exact cut inputs are
//! unreachable with finite dyadic imaginary parts (`pi` is
//! irrational), so this only pins the documented convention.
//! `omega(1) = 1` exactly and `omega(0)` is the omega constant
//! `0.5671432904097838...`. The real restriction is
//! `omega(x) = W_0(e^x) > 0`, strictly increasing. Only Wright
//! omega is in this slice: the generalized Lambert function and
//! polylog multi-valued branch continuation named in R087 are
//! deferred.
//!
//! Contract. A NaN part is NaN in both parts (keeping its error
//! tag); an infinite part is `NaN(InvalidArgument)` in both parts.
//! Accuracy is working-precision: damped Halley iteration on
//! `w + Log w - z` at `p + 160` bits or more (the guard grows near
//! the branch points, where the derivative `w / (1 + w)` blows up),
//! each part rounded once to the word width at or above `p` under
//! `rm`; no correct-rounding claim is made. Failure to converge
//! within the guard cap is `NaN(PrecisionRetryExhausted)`, never a
//! wrong value.

use crate::defs::Error;
use crate::defs::RoundingMode;
use crate::defs::WORD_BIT_SIZE;
use crate::{Consts, ExactComplex, ExactNum};

/// Guard bits over the caller's precision for the first attempt.
const GUARD_BITS: usize = 160;
/// Largest guard the adaptive retry will use near a branch point.
const GUARD_CAP: usize = 2560;
/// Step target: this many bits below the magnitude of `w`.
const STEP_BITS: i64 = 80;

/// Both parts the same typed NaN.
fn nan_pair(err: Error) -> ExactComplex {
    ExactComplex::new(ExactNum::nan(Some(err)), ExactNum::nan(Some(err)))
}

/// One part rounded once to the word width at or above `p` under `rm`.
fn finish_part(mut y: ExactNum, p: usize, rm: RoundingMode) -> ExactNum {
    let w = WORD_BIT_SIZE.max(1);
    let _ = y.set_precision_body(p.div_ceil(w).saturating_mul(w), rm);
    y
}

/// A fresh value equal to `x`, rebuilt by exact addition of zero.
fn again(x: &ExactNum) -> ExactNum {
    x.add_full_prec(&ExactNum::from(0i64))
}

/// `a < b` for finite values.
fn lt(a: &ExactNum, b: &ExactNum) -> bool {
    a.compare(b).is_some_and(|c| c < 0)
}

/// `a <= b` for finite values.
fn le(a: &ExactNum, b: &ExactNum) -> bool {
    a.compare(b).is_some_and(|c| c <= 0)
}

/// Initial guess for the Halley iteration at working width `wp`,
/// in the region split verified against the mpmath prototype:
/// just outside a cut the guess rides the `W_{-1}` sheet, the
/// central strip starts from `e^z`, and elsewhere from `z - Log z`.
fn guess(z: &ExactComplex, wp: usize, cc: &mut Consts) -> ExactComplex {
    let rm = RoundingMode::ToEven;
    let x = z.re();
    let y = z.im();
    let pi = cc.pi_body(wp, rm);
    let two_pi = pi.add_full_prec(&pi);
    let abs_y = if y.is_negative() { y.neg_ref() } else { again(y) };
    let neg_one = ExactNum::from(-1i64);
    if lt(x, &neg_one) && lt(&pi, &abs_y) && lt(&abs_y, &two_pi) {
        // Just outside a cut: t = W_{-1}(-e^x) <= -1 is the real
        // value on the cut, shifted by the signed distance past it.
        let neg_exp_x = x.exp_body(wp, rm, cc).neg_ref();
        let t = neg_exp_x.lambert_wm1_body(wp, rm, cc);
        let past = if y.is_negative() { y.add_full_prec(&pi) } else { y.sub_full_prec(&pi) };
        return ExactComplex::new(t, past);
    }
    if le(x, &ExactNum::from(1i64)) && le(&abs_y, &pi) {
        return z.exp_body(wp, rm, cc);
    }
    let ln_z = z.ln_body(wp, rm, cc);
    ExactComplex::sub_ref_body(z, &ln_z, wp, rm)
}

/// One damped Halley solve at working width `wp` for target
/// precision `p`. Returns the iterate and the exponent of
/// `|1 + w|` (the conditioning gauge), or `None` when the
/// iteration did not converge within its cap.
fn solve_at(z: &ExactComplex, p: usize, wp: usize, cc: &mut Consts) -> Option<(ExactComplex, i64)> {
    let rm = RoundingMode::ToEven;
    let mut w = guess(z, wp, cc);
    if w.re().is_zero() && w.im().is_zero() {
        // e^z underflowed the exponent range: omega(z) is below
        // every representable magnitude on this strip.
        return Some((w, 0));
    }
    let cap = wp.saturating_mul(4).saturating_add(200);
    let mut prev_step_exp = i64::MAX;
    let mut stall = 0usize;
    let mut checkpoint_exp = i64::MAX;
    let mut checkpoint_at = 0usize;
    for iter in 0..cap {
        let ln_w = w.ln_body(wp, rm, cc);
        let f = ExactComplex::add_ref_body(&w, &ln_w, wp, rm).sub_body(z, wp, rm);
        if f.re().is_nan() || f.im().is_nan() {
            return None;
        }
        if f.re().is_zero() && f.im().is_zero() {
            break;
        }
        let inv_w = w.reciprocal_body(wp, rm);
        let fp = ExactComplex::add_ref_body(&ExactComplex::one_body(wp), &inv_w, wp, rm);
        // Halley denominator fp - f * f'' / (2 fp), f'' = -1 / w^2.
        let inv_w2 = inv_w.mul_body(&inv_w, wp, rm);
        let corr = f.mul_body(&inv_w2, wp, rm).div_body(&fp, wp, rm).mul_body(
            &ExactComplex::from_real_body(ExactNum::from_u8_body(1, wp).ldexp_body(-1, wp, rm), wp),
            wp,
            rm,
        );
        let den = fp.add_body(&corr, wp, rm);
        let mut step = f.div_body(&den, wp, rm);
        if step.re().is_nan() || step.im().is_nan() || step.re().is_inf() || step.im().is_inf() {
            return None;
        }
        // Damping: never step farther than max(1, |w|).
        let step_abs = step.abs_body(wp, rm);
        let w_abs = w.abs_body(wp, rm);
        let limit = if lt(&w_abs, &ExactNum::from(1i64)) {
            ExactNum::from(1i64)
        } else {
            again(&w_abs)
        };
        if lt(&limit, &step_abs) {
            let factor = limit.div_body(&step_abs, wp, rm);
            step = step.mul_body(&ExactComplex::from_real_body(factor, wp), wp, rm);
        }
        w = w.sub_body(&step, wp, rm);
        let done_abs = step.abs_body(wp, rm);
        let w_exp = w.abs_body(wp, rm).exponent().unwrap_or(0);
        let step_exp = done_abs.exponent().unwrap_or(i64::MIN / 2);
        // A cycling iteration (wrong sheet, log jump) stalls: the
        // step exponent stops dropping. Near a branch point it
        // still drops about a bit per step, so this never fires
        // on a converging solve.
        if step_exp >= prev_step_exp {
            stall += 1;
            if stall > 40 {
                return None;
            }
        } else {
            stall = 0;
        }
        prev_step_exp = step_exp;
        // Slow linear crawl (step exponent barely dropping over a
        // 48-step window) is also a stall: near a branch point it
        // drops about a bit per step, and Halley elsewhere is
        // cubic, so a converging solve clears this easily.
        if iter >= checkpoint_at + 48 {
            if step_exp > checkpoint_exp - 16 {
                return None;
            }
            checkpoint_exp = step_exp;
            checkpoint_at = iter;
        }
        if done_abs.is_zero() || step_exp <= w_exp - (p as i64) - STEP_BITS {
            let one_plus = ExactComplex::add_ref_body(&ExactComplex::one_body(wp), &w, wp, rm);
            let cond = one_plus.abs_body(wp, rm).exponent().unwrap_or(0);
            return Some((w, cond));
        }
    }
    None
}

/// The solve with adaptive guard: near a branch point `|1 + w|`
/// is tiny and the guard must cover the amplification bits.
fn solve(z: &ExactComplex, p: usize, cc: &mut Consts) -> Option<ExactComplex> {
    let mut guard = GUARD_BITS;
    loop {
        let wp = p.saturating_add(guard);
        match solve_at(z, p, wp, cc) {
            Some((w, cond)) => {
                let need = if cond < 0 {
                    GUARD_BITS.saturating_add(cond.unsigned_abs() as usize)
                } else {
                    GUARD_BITS
                };
                if guard >= need || guard >= GUARD_CAP {
                    return if guard >= need { Some(w) } else { None };
                }
                guard = need.min(GUARD_CAP);
            }
            None => {
                if guard >= 640 {
                    return None;
                }
                guard = guard.saturating_mul(2).min(GUARD_CAP);
            }
        }
    }
}

impl ExactComplex {
    /// Wright omega `omega(z)`, the solution of
    /// `omega + Log omega = z` with the principal logarithm,
    /// equivalently `W_k(e^z)` for `k = ceil((Im z - pi) / (2 pi))`
    /// away from the cuts `Im z = +-pi`, `Re z <= -1` (branch
    /// points `-1 +- i pi`, where `omega = -1`). Across
    /// `Im z = +-pi` with `Re z > -1` there is no cut.
    /// `omega(1) = 1` exactly. A NaN part is NaN in both parts
    /// (keeping its error tag); an infinite part is
    /// `NaN(InvalidArgument)` in both parts.
    ///
    /// # Precision
    ///
    /// - Algorithm: damped Halley iteration on `w + Log w - z`
    ///   from a region-split initial guess (the `W_{-1}` sheet just
    ///   outside a cut, `e^z` in the central strip, `z - Log z`
    ///   elsewhere), at `p + 160` bits with the guard growing near
    ///   the branch points; each part is rounded once to the word
    ///   width at or above `p` under `rm`.
    /// - Bound: working-precision composition (not a Ziv leaf).
    /// - MPFR oracle: no (mpmath `lambertw` golds through
    ///   `W_k(e^z)`; GNU MPFR has no Wright omega).
    ///
    /// Accuracy: working-precision, 32 bits
    pub fn wright_omega(&self, p: usize, rm: RoundingMode, cc: &mut Consts) -> Self {
        if !crate::defs::precision_in_range(p) {
            return crate::defs::Refuse::refused();
        }
        for part in [self.re(), self.im()] {
            if part.is_nan() {
                return nan_pair(match part.err() {
                    Some(err) => err,
                    None => Error::InvalidArgument,
                });
            }
            if part.is_inf() {
                return nan_pair(Error::InvalidArgument);
            }
        }
        if self.re().compare(&ExactNum::from(1i64)) == Some(0) && self.im().is_zero() {
            return ExactComplex::new(
                finish_part(ExactNum::from(1i64), p, rm),
                finish_part(ExactNum::from(0i64), p, rm),
            );
        }
        match solve(self, p, cc) {
            Some(w) => {
                let (re, im) = w.into_parts();
                ExactComplex::new(finish_part(re, p, rm), finish_part(im, p, rm))
            }
            None => nan_pair(Error::PrecisionRetryExhausted),
        }
    }
}

impl ExactNum {
    /// Wright omega `omega(x) = W_0(e^x)` for real `x`: the
    /// positive real solution of `omega + ln omega = x`, strictly
    /// increasing, with `omega(1) = 1` exactly and `omega(0)` the
    /// omega constant `0.5671432904097838...`. A NaN input keeps
    /// its error tag; an infinite input is
    /// `NaN(InvalidArgument)`.
    ///
    /// # Precision
    ///
    /// - Algorithm: the complex kernel on `x + 0i` (damped Halley
    ///   iteration at `p + 160` bits or more), real part rounded
    ///   once to the word width at or above `p` under `rm`.
    /// - Bound: working-precision composition (not a Ziv leaf).
    /// - MPFR oracle: no (mpmath `lambertw` golds through
    ///   `W_0(e^x)`; GNU MPFR has no Wright omega).
    ///
    /// Accuracy: working-precision, 32 bits
    pub fn wright_omega(&self, p: usize, rm: RoundingMode, cc: &mut Consts) -> Self {
        if !crate::defs::precision_in_range(p) {
            return crate::defs::Refuse::refused();
        }
        if self.is_nan() {
            return ExactNum::nan(match self.err() {
                Some(err) => Some(err),
                None => Some(Error::InvalidArgument),
            });
        }
        if self.is_inf() {
            return ExactNum::nan(Some(Error::InvalidArgument));
        }
        if self.compare(&ExactNum::from(1i64)) == Some(0) {
            return finish_part(ExactNum::from(1i64), p, rm);
        }
        let z = ExactComplex::new(again(self), ExactNum::from(0i64));
        match solve(&z, p, cc) {
            Some(w) => finish_part(w.into_parts().0, p, rm),
            None => ExactNum::nan(Some(Error::PrecisionRetryExhausted)),
        }
    }
}
