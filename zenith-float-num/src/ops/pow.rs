// Derived from astro-float (https://github.com/stencillogic/astro-float),
// Copyright (c) 2022 stencillogic, MIT License.
//! Exponentiation.

use crate::common::consts::{FOUR, THREE};
use crate::common::util::{
    bump_prec_retry, calc_add_cost, calc_mul_cost, cost_from_u128, cost_product, cost_sum, round_p,
    wide,
};
use crate::ops::consts::Consts;
use crate::ops::util::compute_small_exp;
use crate::{
    common::consts::ONE,
    defs::{Error, Word, WORD_BIT_SIZE},
    num::ExactNumNumber,
    RoundingMode, Sign,
};
use crate::{Exponent, EXPONENT_MAX, EXPONENT_MIN};

#[cfg(not(feature = "std"))]
use alloc::vec::Vec;

use super::series::{series_cost_optimize, series_run, ArgReductionEstimator, FactPolycoeffGen};

/// Bits of the `powi_internal` exponent integer: a `u64` on every target, so a 32-bit `usize` cannot
/// truncate an i64 power (`powsi`).
const POWI_EXP_BITS: usize = 64;
/// The top bit of the `powi_internal` exponent integer.
const POWI_EXP_TOP: u64 = 1 << 63;

/// Largest exponent part in `powsi`'s negative path: x0^part with x0 in [1/2, 1) stays >= 2^-(2^61), inside
/// the normal range, and so does its reciprocal.
const POWSI_PART_MAX: u64 = 1 << 61;

struct SinhArgReductionEstimator {}

impl ArgReductionEstimator for SinhArgReductionEstimator {
    /// Estimates cost of reduction n times for number with precision p.
    fn reduction_cost(n: usize, p: usize) -> u64 {
        let cost_mul = u128::from(calc_mul_cost(p));
        let cost_add = u128::from(calc_add_cost(p));
        let cost_mul2 = u128::from(calc_mul_cost(THREE.mantissa_max_bit_len()));
        let per_reduction = cost_sum(&[
            cost_product(Some(2), Some(cost_mul)),
            cost_product(Some(3), Some(cost_add)),
            Some(cost_mul2),
        ]);
        cost_from_u128(cost_product(Some(wide(n)), per_reduction))
    }

    /// Given m, the negative power of 2 of a number, returns the negative power of 2 if reduction is applied n times.
    #[inline]
    fn reduction_effect(n: usize, m: i64) -> usize {
        // n*log2(3) + m
        (n as i64 * 1000 / 631 + m) as usize
    }
}

impl ExactNumNumber {
    /// Computes `e` to the power of `self` with precision `p`. The result is rounded using the rounding mode `rm`.
    /// This function requires constants cache `cc` for computing the result.
    /// Precision is rounded upwards to the word size.
    ///
    /// ## Errors
    ///
    ///  - ExponentOverflow: the result is too large or too small number.
    ///  - MemoryAllocation: failed to allocate memory.
    ///  - InvalidArgument: the precision is incorrect.
    pub fn exp(&self, p: usize, rm: RoundingMode, cc: &mut Consts) -> Result<Self, Error> {
        let p = round_p(p);

        if self.is_zero() {
            let mut ret = Self::from_word(1, p)?;
            ret.set_inexact(self.inexact());
            return Ok(ret);
        }

        let mut p_inc = WORD_BIT_SIZE;
        let mut p_wrk = p.max(self.mantissa_max_bit_len());

        compute_small_exp!(ONE, self.exponent(), self.is_negative(), p_wrk, p, rm);

        p_wrk += p_inc;

        loop {
            let p_x = p_wrk + 2;

            let mut ret = if self.is_negative() {
                let x = match self.exp_positive_arg(p_x, cc) {
                    Ok(v) => Ok(v),
                    Err(e) => match e {
                        Error::ExponentOverflow(_) => {
                            // e^|x| is past the range, so e^x lies at or below the subnormals.
                            return self.exp_neg_scaled(p, rm, cc);
                        }
                        Error::DivisionByZero => Err(Error::DivisionByZero),
                        Error::InvalidArgument => Err(Error::InvalidArgument),
                        Error::PrecisionRetryExhausted => Err(Error::PrecisionRetryExhausted),
                        Error::MemoryAllocation => Err(Error::MemoryAllocation),
                    },
                }?;

                ONE.div(&x, p_x, RoundingMode::FromZero)
            } else {
                self.exp_positive_arg(p_x, cc)
            }?;

            if ret.try_set_precision(p, rm, p_wrk)? {
                ret.set_inexact(ret.inexact() | self.inexact());
                return Ok(ret);
            }

            bump_prec_retry(&mut p_wrk, &mut p_inc, p)?;
        }
    }

    /// `e^x` for `x < 0` whose result lies below the normal range: `e^x = e^r * 2^-(n + 1)` with
    /// `n = floor(|x| / ln 2)` and `r = x + (n + 1) ln 2` in `(0, ln 2]`, so `e^r` is in range; the scale is
    /// applied once by `place_scaled`, which rounds onto the subnormal grid (or flushes) with `rm`.
    fn exp_neg_scaled(&self, p: usize, rm: RoundingMode, cc: &mut Consts) -> Result<Self, Error> {
        let far = i128::from(EXPONENT_MIN) * 2;
        // `Word::BITS - 1` (63 for 64-bit words) as an `Exponent`, converted losslessly.
        let top = Exponent::from(Word::BITS) - 1;
        if self.exponent() > top {
            // |x| >= 2^63: e^x < 2^-(2^63), far below the smallest subnormal. A positive sticky unit.
            let unit = Self::from_word(1, p + WORD_BIT_SIZE)?;
            let mut ret = unit.place_scaled(far, true, p, rm)?;
            ret.set_inexact(true);
            return Ok(ret);
        }
        let q = p + WORD_BIT_SIZE;
        let mut p_inc = WORD_BIT_SIZE;
        let mut p_wrk = q.max(self.mantissa_max_bit_len()) + p_inc;
        loop {
            // |x| < 2^63, so n < 2^64 and n * ln 2 needs 64 bits above the working precision.
            let p_l = p_wrk + 3 * WORD_BIT_SIZE;
            let ln2 = cc.ln_2_num(p_l, RoundingMode::None)?;
            let mut t = self.div(&ln2, p_l, RoundingMode::None)?;
            t.set_sign(Sign::Pos);
            let n = t.int_as_usize()?;
            let n1 = n.checked_add(1).ok_or(Error::ExponentOverflow(Sign::Neg))?;
            let shift = Self::from_usize(n1)?.mul(&ln2, p_l, RoundingMode::None)?;
            let r = self.add(&shift, p_l, RoundingMode::None)?;
            let mut y = r.exp(p_wrk, RoundingMode::None, cc)?;
            if y.try_set_precision(q, RoundingMode::ToZero, p_wrk - WORD_BIT_SIZE)? {
                let n1 = i128::try_from(n1).map_err(|_| Error::ExponentOverflow(Sign::Neg))?;
                let at = i128::from(y.exponent()) - n1;
                let mut ret = y.place_scaled(at, true, p, rm)?;
                ret.set_inexact(true);
                return Ok(ret);
            }
            bump_prec_retry(&mut p_wrk, &mut p_inc, p)?;
        }
    }

    /// Computes `2` to the power of `self` with precision `p`. The result is rounded using `rm`.
    ///
    /// ## Errors
    ///
    ///  - ExponentOverflow: the result is too large or too small.
    ///  - MemoryAllocation: failed to allocate memory.
    ///  - InvalidArgument: the precision is incorrect.
    pub fn exp2(&self, p: usize, rm: RoundingMode, cc: &mut Consts) -> Result<Self, Error> {
        ExactNumNumber::small_const(2).pow(self, p, rm, cc)
    }

    /// Computes `10` to the power of `self` with precision `p`. The result is rounded using `rm`.
    ///
    /// ## Errors
    ///
    ///  - ExponentOverflow: the result is too large or too small.
    ///  - MemoryAllocation: failed to allocate memory.
    ///  - InvalidArgument: the precision is incorrect.
    pub fn exp10(&self, p: usize, rm: RoundingMode, cc: &mut Consts) -> Result<Self, Error> {
        ExactNumNumber::small_const(10).pow(self, p, rm, cc)
    }

    // exp for positive argument
    fn exp_positive_arg(&self, p: usize, cc: &mut Consts) -> Result<Self, Error> {
        debug_assert!(!self.is_zero());

        if self.exponent() > WORD_BIT_SIZE as i64 {
            return Err(Error::ExponentOverflow(self.sign()));
        }

        if crate::ops::exp_bb::use_exp_arf_bb(self, p) {
            // This helper always returns exp(|self|); the caller inverts when self < 0.
            let mag = self.with_sign(Sign::Pos)?;
            return crate::ops::exp_bb::exp_arf_bb(&mag, p);
        }

        let p_work = p + 4;

        // compute separately for int and fract parts, then combine the results.
        let int = self.int_as_usize().map_err(|e| {
            if matches!(e, Error::InvalidArgument) {
                Error::ExponentOverflow(Sign::Pos)
            } else {
                e
            }
        })?;
        let e_int = if int > 0 {
            let e_const = cc.e_num(p_work, RoundingMode::None)?;

            e_const.powi(int, p_work, RoundingMode::None)
        } else {
            Ok(ExactNumNumber::small_const(1))
        }?;

        // |fract(self)| = |self| - int, computed from the integer part found above.
        let int_num = Self::from_usize(int)?;
        let mut fract = if self.is_negative() {
            self.add_full_prec(&int_num)
        } else {
            self.sub_full_prec(&int_num)
        }?;
        let e_fract = if !fract.is_zero() {
            fract.set_inexact(false);
            fract.set_precision(p_work, RoundingMode::None)?;
            fract.set_sign(Sign::Pos);
            fract.expf()
        } else {
            Ok(ExactNumNumber::small_const(1))
        }?;

        e_int.mul(&e_fract, p, RoundingMode::FromZero)
    }

    /// Compute the power of `self` to the signed integer `n` with precision `p`. The result is rounded using the rounding mode `rm`.
    /// Precision is rounded upwards to the word size.
    ///
    /// ## Errors
    ///
    ///  - ExponentOverflow: the result is too large or too small number.
    ///  - MemoryAllocation: failed to allocate memory.
    ///  - InvalidArgument: the precision is incorrect.
    ///  - DivisionByZero: `self` is zero and `n` is negative.
    pub fn powsi(&self, n: i64, p: usize, rm: RoundingMode) -> Result<Self, Error> {
        if n >= 0 {
            self.powi_internal(n.unsigned_abs(), p, rm, true, false)
        } else {
            let p = round_p(p);

            if self.is_zero() {
                return Err(Error::DivisionByZero);
            }

            if n == -1 {
                return ONE.div(self, p, rm);
            }

            let k = n.unsigned_abs();
            if self.is_subnormal() {
                // |x| < 2^EMIN and k >= 2: |x|^-k > 2^(2 * (2^62 - 1)), past the largest finite value.
                let neg = self.is_negative() && k & 1 == 1;
                return Err(Error::ExponentOverflow(if neg {
                    Sign::Neg
                } else {
                    Sign::Pos
                }));
            }
            // x = x0 * 2^ex with x0 in [1/2, 1): x^-k = (1 / x0^k) * 2^(-k * ex). x0^k and its reciprocal
            // stay in range, the scale is applied once at the end, so x^k may overflow or underflow freely.
            let ex = i128::from(self.exponent());
            let k_wide = i128::from(k);
            let scale = -(k_wide * ex);
            let q = p + WORD_BIT_SIZE;

            let mut p_inc = WORD_BIT_SIZE;
            let mut p_wrk = q.max(self.mantissa_max_bit_len()) + p_inc;

            loop {
                // Up to four factors (k <= 2^63, each part <= 2^61) can add a few units of error: 8 guard bits.
                let p_x = p_wrk + 8;

                // x0^k itself leaves the range once k > 2^62 (ZF-71: 2^-(2^62 + 1000) came back +Inf). Form
                // 1 / x0^k as a product of 1 / x0^part with part <= 2^61, so each factor is normal; the factors
                // and the product are kept at exponent 0, their binary exponents summed in `carry` (i128).
                let mut carry: i128 = 0;
                let mut acc: Option<Self> = None;
                let mut left = k;
                while left > 0 {
                    let part = left.min(POWSI_PART_MAX);
                    left -= part;
                    let y = self.powi_internal(part, p_x, RoundingMode::None, false, true)?;
                    let mut f = ONE.div(&y, p_x, RoundingMode::None)?;
                    carry += i128::from(f.exponent());
                    f.set_exponent(0);
                    acc = Some(match acc {
                        None => f,
                        Some(a) => {
                            let mut m = a.mul(&f, p_x, RoundingMode::None)?;
                            carry += i128::from(m.exponent());
                            m.set_exponent(0);
                            m
                        }
                    });
                }
                let Some(mut r) = acc else {
                    return Err(Error::InvalidArgument); // k >= 2 here
                };
                let rounded = r.inexact();
                if !rounded || r.try_set_precision(q, RoundingMode::ToZero, p_wrk)? {
                    if !rounded {
                        r.set_precision(q, RoundingMode::ToZero)?;
                    }
                    let rounded = r.inexact();
                    let e = i128::from(r.exponent()) + carry + scale;
                    let mut ret = r.place_scaled(e, rounded, p, rm)?;
                    ret.set_inexact(ret.inexact() | self.inexact());
                    return Ok(ret);
                }

                bump_prec_retry(&mut p_wrk, &mut p_inc, p)?;
            }
        }
    }

    /// Compute the power of `self` to the integer `n` with precision `p`. The result is rounded using the rounding mode `rm`.
    /// Precision is rounded upwards to the word size.
    ///
    /// ## Errors
    ///
    ///  - ExponentOverflow: the result is too large or too small number.
    ///  - MemoryAllocation: failed to allocate memory.
    ///  - InvalidArgument: the precision is incorrect.
    pub fn powi(&self, n: usize, p: usize, rm: RoundingMode) -> Result<Self, Error> {
        self.powi_internal(
            u64::try_from(n).map_err(|_| Error::InvalidArgument)?,
            p,
            rm,
            true,
            false,
        )
    }

    fn powi_internal(
        &self,
        n: u64,
        p: usize,
        rm: RoundingMode,
        update_inexact: bool,
        zero_exp: bool,
    ) -> Result<Self, Error> {
        let p = round_p(p);

        let mut i = n;

        if i == 0 {
            return Self::from_word(1, p);
        }

        if self.is_zero() || i == 1 {
            let mut ret = self.clone()?;
            ret.set_precision(p, rm)?;
            if self.is_zero() && n & 1 == 0 {
                // (+-0)^n for even n > 0 is +0.
                ret.set_sign(crate::Sign::Pos);
            }
            return Ok(ret);
        }

        let mut bit_pos = POWI_EXP_BITS;
        while bit_pos > 0 {
            if i & POWI_EXP_TOP != 0 {
                bit_pos -= 1;
                i <<= 1;
                break;
            }

            bit_pos -= 1;
            i <<= 1;
        }
        let bit_pos = bit_pos; // make immutable

        let p = round_p(p);

        let mut p_inc = WORD_BIT_SIZE;
        let mut p_wrk = p.max(self.mantissa_max_bit_len()) + p_inc;

        loop {
            let p_x = p_wrk + bit_pos * 2;

            let mut ret = || -> Result<Self, Error> {
                let mut x = self.clone()?;
                x.set_inexact(false);

                let mut c;
                let arg = if self.inexact() || zero_exp {
                    c = self.clone()?;
                    c.set_inexact(false);
                    if zero_exp {
                        // Caller scales by 2^(n * exponent) itself (normal `self` only).
                        c.set_exponent(0);
                        x.set_exponent(0);
                    }
                    &c
                } else {
                    self
                };

                x.set_precision(p_x, RoundingMode::FromZero)?;
                x = Self::powi_sqr_mul(arg, x, bit_pos, i, p_x)?;
                Ok(x)
            }()
            .map_err(|e| -> Error {
                if let Error::ExponentOverflow(_) = e {
                    Error::ExponentOverflow(if self.is_negative() && (n & 1 == 1) {
                        Sign::Neg
                    } else {
                        Sign::Pos
                    })
                } else {
                    e
                }
            })?;

            if ret.exponent() == EXPONENT_MIN && ret.precision() == 1 {
                if update_inexact {
                    ret.set_inexact(ret.inexact() | self.inexact());
                }
                ret.set_precision(p, rm)?;
                return Ok(ret);
            }

            if ret.try_set_precision(p, rm, p_wrk)? {
                if update_inexact {
                    ret.set_inexact(ret.inexact() | self.inexact());
                }
                return Ok(ret);
            }

            bump_prec_retry(&mut p_wrk, &mut p_inc, p)?;
        }
    }

    /// Exact integer power by squaring, then a single rounding to `p`.
    fn pow_exact_integer(
        &self,
        mag: usize,
        negative_exponent: bool,
        p: usize,
        rm: RoundingMode,
    ) -> Result<Self, Error> {
        // A positive power below the normal range is formed from the mantissa alone and rounded once onto
        // the subnormal grid: `2^(lead - 1) <= |x| < 2^lead`, so `|x|^mag` lies in `[2^(mag (lead - 1)), 2^(mag lead))`.
        let lead = i128::from(self.exponent())
            - (self.mantissa_max_bit_len() as i128 - self.precision() as i128);
        let k = mag as i128;
        if !negative_exponent
            && k * (lead - 1) < i128::from(EXPONENT_MIN)
            && k * lead <= i128::from(EXPONENT_MAX)
        {
            return self.pow_exact_integer_underflow(mag, k * lead, p, rm);
        }
        let p = round_p(p);
        let mut square = self.with_sign(Sign::Pos)?;
        let mut exp = mag;
        let mut acc = ExactNumNumber::small_const(1);
        while exp > 1 {
            if exp & 1 == 1 {
                acc = acc.mul_full_prec(&square)?;
            }
            square = square.mul_full_prec(&square)?;
            exp >>= 1;
        }
        acc = acc.mul_full_prec(&square)?;
        let odd = mag & 1 == 1;
        let ret_sign = if odd { self.sign() } else { Sign::Pos };
        let effective_rm = if ret_sign.is_negative() {
            match rm {
                RoundingMode::Up => RoundingMode::Down,
                RoundingMode::Down => RoundingMode::Up,
                other => other,
            }
        } else {
            rm
        };
        let mut ret = if negative_exponent {
            ONE.div(&acc, p, effective_rm)?
        } else {
            acc.set_precision(p, effective_rm)?;
            acc
        };
        ret.set_sign(ret_sign);
        Ok(ret)
    }

    /// `|x|^mag` for a power whose value may lie below the normal range. The power of the
    /// normalized mantissa `y = |x| 2^-lead` (in `[1/2, 1)`) is exact; the true value is
    /// `y^mag 2^scale` with `scale = mag * lead`, rounded once onto the grid of precision `p`.
    /// A positive power below the whole subnormal range: zero or the least positive value by the mode, always
    /// inexact. (`ExponentOverflow` of `e^(-m)` means the power is far below `2^(EXPONENT_MIN - p)`.)
    fn pow_underflow(sign: Sign, p: usize, rm: RoundingMode) -> Result<Self, Error> {
        let mut ret = Self::from_word(1, p)?;
        ret.set_sign(sign);
        ret.set_exponent(EXPONENT_MIN);
        ret.subnormalize(2 * EXPONENT_MIN, rm);
        Ok(ret)
    }

    /// `1 / e^m` for `m > 0` when `e^m` is above the range: the reciprocal may still be in range
    /// (`EXPONENT_MIN = -EXPONENT_MAX`) or on the subnormal grid. `e^(m - k ln 2)` is taken with `k = p + 128`
    /// and its reciprocal scaled by `2^-k`, rounded once at the precision the grid leaves; `None` when that
    /// is not roundable at `p_wrk` bits.
    fn recip_exp_scaled(
        m: &Self,
        p: usize,
        p_wrk: usize,
        p_ext: usize,
        rm: RoundingMode,
        cc: &mut Consts,
    ) -> Result<Option<Self>, Error> {
        let k = p + 128;
        let kn = Self::from_word(
            Word::try_from(k).map_err(|_| Error::InvalidArgument)?,
            WORD_BIT_SIZE,
        )?;
        let shift = kn.mul(
            &cc.ln_2_num(p_ext, RoundingMode::None)?,
            p_ext,
            RoundingMode::None,
        )?;
        let u = match m
            .sub(&shift, p_ext, RoundingMode::None)?
            .exp(p_ext, RoundingMode::None, cc)
        {
            Ok(v) => v,
            // below `2^(EXPONENT_MIN - p - 128)`
            Err(Error::ExponentOverflow(_)) => {
                return Self::pow_underflow(Sign::Pos, p, rm).map(Some)
            }
            Err(e) => return Err(e),
        };
        let mut r = ONE.div(&u, p_ext, RoundingMode::FromZero)?;
        let ki = i128::try_from(k).map_err(|_| Error::InvalidArgument)?;
        let pi = i128::try_from(p).map_err(|_| Error::InvalidArgument)?;
        let e_min = i128::from(EXPONENT_MIN);
        let e = i128::from(r.exponent()) - ki;
        if e <= e_min - pi {
            // `r 2^-k < 2^(EXPONENT_MIN - p)`; from `2^(EXPONENT_MIN - p - 1)` (exclusive, never exact) up it
            // rounds to the least value unless the mode is toward zero.
            let up = e == e_min - pi && !matches!(rm, RoundingMode::ToZero | RoundingMode::Down);
            return Self::pow_underflow(Sign::Pos, p, if up { RoundingMode::FromZero } else { rm })
                .map(Some);
        }
        let pp = usize::try_from(pi - (e_min - e).max(0)).map_err(|_| Error::InvalidArgument)?;
        if !r.try_set_precision(pp, rm, p_wrk)? {
            return Ok(None);
        }
        r.set_precision(p, RoundingMode::None)?; // exact: widening
        let e = i128::from(r.exponent()) - ki; // a carry may have bumped it
        if e > i128::from(EXPONENT_MAX) {
            return Err(Error::ExponentOverflow(Sign::Pos));
        }
        if e >= e_min {
            r.set_exponent(Exponent::try_from(e).map_err(|_| Error::InvalidArgument)?);
        } else {
            r.set_exponent(EXPONENT_MIN);
            r.subnormalize(
                Exponent::try_from(e).map_err(|_| Error::InvalidArgument)?,
                rm,
            ); // exact: `pp` bits
        }
        r.set_inexact(true);
        Ok(Some(r))
    }

    fn pow_exact_integer_underflow(
        &self,
        mag: usize,
        scale: i128,
        p: usize,
        rm: RoundingMode,
    ) -> Result<Self, Error> {
        let p = round_p(p);
        // The mantissa alone, as an exact product by one (no copy of `self`).
        let mut square = self.mul_full_prec(&ExactNumNumber::small_const(1))?;
        square.set_sign(Sign::Pos);
        square.normalize2();
        square.set_exponent(0);
        let mut exp = mag;
        let mut acc = ExactNumNumber::small_const(1);
        while exp > 1 {
            if exp & 1 == 1 {
                acc = acc.mul_full_prec(&square)?;
            }
            square = square.mul_full_prec(&square)?;
            exp >>= 1;
        }
        acc = acc.mul_full_prec(&square)?;
        let ret_sign = if mag & 1 == 1 { self.sign() } else { Sign::Pos };
        let erm = match (ret_sign, rm) {
            (Sign::Neg, RoundingMode::Up) => RoundingMode::Down,
            (Sign::Neg, RoundingMode::Down) => RoundingMode::Up,
            (_, other) => other,
        };
        let e_min = i128::from(EXPONENT_MIN);
        // `n` fractional positions of `acc` are the quantum `2^(EXPONENT_MIN - p)` of the result.
        let n = i128::try_from(p).map_err(|_| Error::InvalidArgument)? + scale - e_min;
        let mut ret = if n < 0 {
            // `|x|^mag < 2^(EXPONENT_MIN - p - 1)`: below half the smallest subnormal number of precision `p`
            // (the quantum of `p`, not of the wider exact power).
            Self::pow_underflow(Sign::Pos, p, erm)?
        } else {
            let mut r = acc.round(usize::try_from(n).map_err(|_| Error::InvalidArgument)?, erm)?;
            let rounded = r.op_inexact();
            if !r.is_zero() {
                r.set_precision(p, erm)?; // exact: `r` is on the grid of precision `p`
                let e2 = i128::from(r.exponent()) + scale;
                if e2 > i128::from(EXPONENT_MAX) {
                    return Err(Error::ExponentOverflow(ret_sign));
                }
                if e2 >= e_min {
                    r.set_exponent(Exponent::try_from(e2).map_err(|_| Error::InvalidArgument)?);
                } else {
                    r.set_exponent(EXPONENT_MIN);
                    r.subnormalize(
                        Exponent::try_from(e2).map_err(|_| Error::InvalidArgument)?,
                        erm,
                    );
                }
            }
            r.set_inexact(rounded);
            r.set_op_inexact(rounded);
            r
        };
        ret.set_sign(ret_sign);
        Ok(ret)
    }

    fn powi_sqr_mul(
        arg: &Self,
        mut x: Self,
        mut bp: usize,
        mut j: u64,
        p_x: usize,
    ) -> Result<Self, Error> {
        const W: usize = 4;
        let rm = RoundingMode::FromZero;
        if bp < 8 {
            while bp > 0 {
                bp -= 1;
                x = x.mul(&x, p_x, rm)?;
                if j & POWI_EXP_TOP != 0 {
                    x = x.mul(arg, p_x, rm)?;
                }
                j <<= 1;
            }
            return Ok(x);
        }

        let a2 = arg.mul(arg, p_x, rm)?;
        let mut odd: Vec<Self> = Vec::with_capacity(8);
        odd.push(arg.clone()?);
        // arg^3, arg^5, ..., arg^15: each power is formed from the previous one first and then moved into the table
        // (capacity 8 was reserved above, so the pushes cannot fail).
        let mut cur = arg.mul(&a2, p_x, rm)?;
        for _ in 2..8 {
            let next = cur.mul(&a2, p_x, rm)?;
            odd.push(cur);
            cur = next;
        }
        odd.push(cur);

        while bp > 0 {
            if j & POWI_EXP_TOP == 0 {
                x = x.mul(&x, p_x, rm)?;
                bp -= 1;
                j <<= 1;
                continue;
            }
            let take = bp.min(W);
            let mut tmp = j;
            let mut w = 0usize;
            for _ in 0..take {
                w <<= 1;
                if tmp & POWI_EXP_TOP != 0 {
                    w |= 1;
                }
                tmp <<= 1;
            }
            let mut used = take;
            while used > 1 && w & 1 == 0 {
                w >>= 1;
                used -= 1;
            }
            for _ in 0..used {
                x = x.mul(&x, p_x, rm)?;
                bp -= 1;
                j <<= 1;
            }
            x = x.mul(&odd[(w - 1) / 2], p_x, rm)?;
        }
        Ok(x)
    }

    // e^self for |self| < 1.
    fn expf(self) -> Result<Self, Error> {
        debug_assert!(!self.is_zero());

        let p = self.mantissa_max_bit_len();

        let sh = self.sinh_series(p, RoundingMode::None)?; // faster convergence than direct series

        // e = sh + sqrt(sh^2 + 1)
        let sq = sh.mul(&sh, p, RoundingMode::None)?;
        let sq2 = sq.add(&ONE, p, RoundingMode::None)?;
        let sq3 = sq2.sqrt(p, RoundingMode::None)?;
        sq3.add(&sh, p, RoundingMode::FromZero)
    }

    /// sinh using series, for |x| < 1
    pub fn sinh_series(mut self, p: usize, rm: RoundingMode) -> Result<Self, Error> {
        // sinh:  x + x^3/3! + x^5/5! + x^7/7! + ...

        let mut polycoeff_gen = FactPolycoeffGen::for_sinh(p)?;
        let (reduction_times, niter, e_eff) = series_cost_optimize::<SinhArgReductionEstimator>(
            p,
            &polycoeff_gen,
            -self.exponent(),
            2,
            false,
        );

        // Argument reduction gives error 2^(-p+5) per step, and 2^(-p+3) once.
        // First terms of the series give 2^(-p+5).
        // The error of the remaining terms of the series is compensated.
        let add_prec = reduction_times as i64 * 5 + 8 - e_eff as i64;
        let p_arg = p + if add_prec > 0 { add_prec as usize } else { 0 };
        self.set_precision(p_arg, rm)?;

        let arg = if reduction_times > 0 {
            self.sinh_arg_reduce(reduction_times, rm)?
        } else {
            self
        };

        let x_step = arg.mul(&arg, p_arg, rm)?; // x^2
        let x_first = arg.mul(&x_step, p_arg, rm)?; // x^3
        let acc = arg; // x (moved: the powers above are the last borrows of it)

        let ret = series_run(acc, x_first, x_step, niter, &mut polycoeff_gen)?;

        if reduction_times > 0 {
            ret.sinh_arg_restore(reduction_times, rm)
        } else {
            Ok(ret)
        }
    }

    // reduce argument n times.
    // cost: n * O(add)
    fn sinh_arg_reduce(&self, n: usize, rm: RoundingMode) -> Result<Self, Error> {
        // sinh(3*x) = 3*sinh(x) + 4*sinh(x)^3
        let mut d = ExactNumNumber::small_const(3);
        for _ in 1..n {
            d = d.mul_full_prec(&THREE)?;
        }
        self.div(&d, self.mantissa_max_bit_len(), rm)
    }

    // restore value for the argument reduced n times.
    // cost: n * (4*O(mul) + O(add))
    fn sinh_arg_restore(&self, n: usize, rm: RoundingMode) -> Result<Self, Error> {
        // sinh(3*x) = 3*sinh(x) + 4*sinh(x)^3
        let mut sinh = self.clone()?;
        let p = sinh.mantissa_max_bit_len();

        for _ in 0..n {
            let mut sinh_cub = sinh.mul(&sinh, p, rm)?;
            sinh_cub = sinh_cub.mul(&sinh, p, rm)?;
            let p1 = sinh.mul(&THREE, p, rm)?;
            let p2 = sinh_cub.mul(&FOUR, p, rm)?;
            sinh = p1.add(&p2, p, rm)?;
        }

        Ok(sinh)
    }

    /// Compute the power of `self` to the `n` with precision `p`. The result is rounded using the rounding mode `rm`.
    /// This function requires constants cache `cc` for computing the result.
    /// Precision is rounded upwards to the word size.
    ///
    /// ## Errors
    ///
    ///  - ExponentOverflow: the result is too large or too small number.
    ///  - MemoryAllocation: failed to allocate memory.
    ///  - InvalidArgument: `self` is negative, and `n` is not an integer number; the precision is incorrect.
    pub fn pow(
        &self,
        n: &Self,
        p: usize,
        rm: RoundingMode,
        cc: &mut Consts,
    ) -> Result<Self, Error> {
        let nint = n.is_int();
        if n.is_zero() {
            let mut ret = Self::from_word(1, p)?;
            if n.inexact() {
                if self.exponent() == 1 && self.abs_cmp(&ONE) == 0 {
                    ret.set_inexact(self.inexact());
                } else {
                    ret.set_inexact(true);
                }
            }
            return Ok(ret);
        } else if self.is_zero() {
            return if n.is_negative() {
                if n.is_odd_int() {
                    Err(Error::ExponentOverflow(self.sign()))
                } else {
                    Err(Error::ExponentOverflow(Sign::Pos))
                }
            } else {
                let s = if n.is_odd_int() { self.sign() } else { Sign::Pos };
                Self::new2(p, s, self.inexact())
            };
        } else if self.exponent() == 1 && self.abs_cmp(&ONE) == 0 {
            // 1^n or (-1)^n
            if n.is_odd_int() {
                // from_i8 rejects p < 8; from_word is valid at any p >= MIN_PRECISION.
                let mut ret = Self::from_word(1, p)?;
                ret.set_sign(self.sign());
                ret.set_inexact(self.inexact() || n.inexact());
                return Ok(ret);
            } else {
                if self.is_positive() || n.is_int() {
                    let mut ret = Self::from_word(1, p)?;
                    ret.set_inexact(self.inexact() || n.inexact());
                    return Ok(ret);
                } else {
                    return Err(Error::InvalidArgument);
                }
            };
        } else if self.is_negative() && !nint {
            return Err(Error::InvalidArgument);
        } else if n.exponent() == 1 && n.abs_cmp(&ONE) == 0 {
            if n.is_positive() {
                let mut ret = self.clone()?;
                ret.set_precision(p, rm)?;
                ret.set_inexact(ret.inexact() || n.inexact());
                return Ok(ret);
            } else {
                let mut ret = ONE.div(self, p, rm)?;
                ret.set_inexact(ret.inexact() || n.inexact());
                return Ok(ret);
            }
        }

        // An exact integer power is a product, then one rounding. The logarithm
        // path cannot certify an exact dyadic under a directed mode.
        if n.is_int() && !n.inexact() && !self.inexact() {
            if let Ok(mag) = n.int_as_usize() {
                let width = self.mantissa_max_bit_len().max(1);
                // The squaring stays exact only while every partial product is a normal number:
                // `2^(e - lz - 1) <= |x| < 2^(e - lz)`, so `|x|^k` lies in `[2^(k (e - lz - 1)), 2^(k (e - lz)))`.
                // A positive power that can underflow is formed from the mantissa alone and rounded once onto the
                // subnormal grid; any other power out of range takes the general path.
                let lead = i128::from(self.exponent())
                    - (self.mantissa_max_bit_len() as i128 - self.precision() as i128);
                let k = mag as i128;
                let in_range = k * (lead - 1) >= i128::from(EXPONENT_MIN)
                    && k * lead <= i128::from(EXPONENT_MAX);
                let underflow = !n.is_negative() && k * lead <= i128::from(EXPONENT_MAX);
                if (in_range || underflow) && mag >= 2 && width.saturating_mul(mag) <= 1_048_576 {
                    return self.pow_exact_integer(mag, n.is_negative(), p, rm);
                }
            }
        }

        // A power `N / 2^j` (j <= POW_ROOT_STEPS) of a value whose 2^j-th root is exact is exact or one
        // rounding of an exact product: 9^0.5 = 3, 4^(-1.5) = 1/8, 16^0.75 = 8, 81^(-0.25) = 1/3.
        const POW_ROOT_STEPS: Exponent = 6;
        // Also under None: skipping this path sent exact dyadics through ln/exp,
        // which came back 1 ulp low at storage precision (e.g. (9/4)^(3/2) = 27/8).
        // Under None the result is kept at storage precision (`round_p(p)`), matching
        // the contract that exact results are exact and that None keeps extra bits.
        if !n.inexact() && !self.inexact() && self.is_positive() && !n.is_int() && n.exponent() < 64
        {
            let mut twice = n.clone()?;
            let mut j: Exponent = 0;
            while j < POW_ROOT_STEPS && !twice.is_int() {
                j += 1;
                twice.set_exponent(n.exponent() + j);
            }
            if twice.is_int() {
                let w = self.mantissa_max_bit_len() + WORD_BIT_SIZE;
                let mut root = self.sqrt(w, RoundingMode::ToZero)?;
                let mut step = 1;
                while step < j && !root.inexact() {
                    let w = root.mantissa_max_bit_len() + WORD_BIT_SIZE;
                    root = root.sqrt(w, RoundingMode::ToZero)?;
                    step += 1;
                }
                if !root.inexact() {
                    let p_out = if rm == RoundingMode::None { round_p(p) } else { p };
                    if let Ok(mag) = twice.int_as_usize() {
                        if mag == 1 {
                            return if n.is_negative() {
                                ONE.div(&root, p_out, rm)
                            } else {
                                let mut ret = root;
                                ret.set_precision(p_out, rm)?;
                                Ok(ret)
                            };
                        }
                        let width = root.mantissa_max_bit_len().max(1);
                        if width.saturating_mul(mag) <= 1_048_576 {
                            return root.pow_exact_integer(mag, n.is_negative(), p_out, rm);
                        }
                    }
                }
            }
        }

        // A power of two to an integer power is exactly a power of two: `(±2^k)^n = ±2^(k n)`. The logarithm
        // path below cannot decide such a result (it is exactly representable, so the approximation never
        // clears the roundability check), and it has to be recognised before the loop.
        if nint && self.is_power_of_two() && n.exponent() < 64 {
            if let Ok(mag) = n.int_as_usize() {
                let k = self.exponent() as i128 - 1;
                let q = if n.is_negative() { -(mag as i128) * k } else { mag as i128 * k };
                let ret_sign = if n.is_odd_int() { self.sign() } else { Sign::Pos };
                if q + 1 > EXPONENT_MAX as i128 {
                    return Err(Error::ExponentOverflow(ret_sign));
                }
                let effective_rm = if ret_sign.is_negative() {
                    match rm {
                        RoundingMode::Up => RoundingMode::Down,
                        RoundingMode::Down => RoundingMode::Up,
                        v => v,
                    }
                } else {
                    rm
                };
                // `ldexp` takes an `i32`: below the range, scale in two steps (the second one rounds onto the
                // subnormal grid by mode, or to zero / the least value).
                let first = q.max(EXPONENT_MIN as i128);
                let second = (q - first).max(EXPONENT_MIN as i128);
                let mut ret = Self::from_word(1, p)?
                    .ldexp(first as Exponent, p, effective_rm)?
                    .ldexp(second as Exponent, p, effective_rm)?;
                ret.set_sign(ret_sign);
                // The values are exact; the flag only reports an operand that was itself rounded.
                ret.set_inexact(ret.inexact() || self.inexact() || n.inexact());
                return Ok(ret);
            }
        }

        // actual pow : self^n = e^(n * ln(self))

        let p = round_p(p);

        let mut x = self.clone()?;
        let mut y = n.clone()?;

        x.set_sign(Sign::Pos);
        let ret_sign = if nint && n.is_odd_int() { self.sign() } else { Sign::Pos };
        let effective_rm = if ret_sign.is_negative() {
            match rm {
                RoundingMode::Up => RoundingMode::Down,
                RoundingMode::Down => RoundingMode::Up,
                v => v,
            }
        } else {
            rm
        };

        x.set_inexact(false);
        y.set_inexact(false);

        let mut p_inc = WORD_BIT_SIZE;
        let mut p_wrk = p.max(self.mantissa_max_bit_len().max(y.mantissa_max_bit_len())) + p_inc;

        match || -> Result<Self, Error> {
            loop {
                let p_ext = p_wrk + 2;
                x.set_precision(p_ext, RoundingMode::None)?;

                let ln = x.ln(p_ext, RoundingMode::None, cc)?;

                let mut m = match y.mul(&ln, p_ext, RoundingMode::None) {
                    Ok(v) => Ok(v),
                    Err(e) => match e {
                        Error::ExponentOverflow(Sign::Neg) => {
                            return Self::pow_underflow(Sign::Pos, p, effective_rm);
                        }
                        Error::ExponentOverflow(Sign::Pos) => {
                            Err(Error::ExponentOverflow(Sign::Pos))
                        }
                        Error::DivisionByZero => Err(Error::DivisionByZero),
                        Error::InvalidArgument => Err(Error::InvalidArgument),
                        Error::PrecisionRetryExhausted => Err(Error::PrecisionRetryExhausted),
                        Error::MemoryAllocation => Err(Error::MemoryAllocation),
                    },
                }?;

                compute_small_exp!(ONE, m.exponent(), m.is_negative(), p_ext, p, effective_rm);

                let mut ret = if m.is_negative() {
                    m.set_sign(Sign::Pos);

                    let u = match m.exp(p_ext, RoundingMode::None, cc) {
                        Ok(v) => Ok(v),
                        Err(e) => match e {
                            Error::ExponentOverflow(_) => {
                                match Self::recip_exp_scaled(&m, p, p_wrk, p_ext, effective_rm, cc)?
                                {
                                    Some(mut v) => {
                                        v.set_inexact(true);
                                        return Ok(v);
                                    }
                                    None => {
                                        bump_prec_retry(&mut p_wrk, &mut p_inc, p)?;
                                        continue;
                                    }
                                }
                            }
                            Error::DivisionByZero => Err(Error::DivisionByZero),
                            Error::InvalidArgument => Err(Error::InvalidArgument),
                            Error::PrecisionRetryExhausted => Err(Error::PrecisionRetryExhausted),
                            Error::MemoryAllocation => Err(Error::MemoryAllocation),
                        },
                    }?;

                    ONE.div(&u, p_ext, RoundingMode::FromZero)
                } else {
                    m.exp(p_ext, RoundingMode::None, cc)
                }?;

                if ret.try_set_precision(p, effective_rm, p_wrk)? {
                    ret.set_inexact(ret.inexact() | self.inexact() | n.inexact());
                    return Ok(ret);
                }

                bump_prec_retry(&mut p_wrk, &mut p_inc, p)?;
            }
        }() {
            Ok(mut v) => {
                v.set_sign(ret_sign);
                Ok(v)
            }
            Err(e) => match e {
                Error::ExponentOverflow(_) => Err(Error::ExponentOverflow(ret_sign)),
                Error::DivisionByZero => Err(Error::DivisionByZero),
                Error::InvalidArgument => Err(Error::InvalidArgument),
                Error::PrecisionRetryExhausted => Err(Error::PrecisionRetryExhausted),
                Error::MemoryAllocation => Err(Error::MemoryAllocation),
            },
        }
    }
}

#[cfg(test)]
mod test {
    use crate::test_must::Must;

    use crate::common::{consts::TWO, util::random_subnormal};

    use super::*;

    #[test]
    fn test_power() -> Result<(), crate::Error> {
        let mut cc = Consts::new()?;

        // near 1
        let p = 320;
        let d1 = ExactNumNumber::parse(
            "F.FFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFF2DC85F7E77EC4872DC85F7E77EC487_e-1",
            crate::Radix::Hex,
            p,
            RoundingMode::None,
            &mut cc,
        )?;
        let d2 = d1.exp(p, RoundingMode::ToEven, &mut cc)?;
        let d3 = ExactNumNumber::parse(
            "2.B7E151628AED2A6ABF7158809CF4F3C762E7160F38B4DA56A5496AF9D95160A40F47A2ECF1C6AEA0",
            crate::Radix::Hex,
            p,
            RoundingMode::None,
            &mut cc,
        )?;

        // println!("{:?}", d1.format(crate::Radix::Bin, RoundingMode::None).unwrap());
        // println!("{:?}", d2.format(crate::Radix::Hex, RoundingMode::None).unwrap());

        assert!(d2.cmp(&d3) == 0);

        let d1 = ExactNumNumber::parse(
            "1.00000000000000000000000000000000000000000000000000000000000000002DC85F7E77EC487C",
            crate::Radix::Hex,
            p,
            RoundingMode::None,
            &mut cc,
        )?;
        let d2 = d1.exp(p, RoundingMode::ToEven, &mut cc)?;
        let d3 = ExactNumNumber::parse(
            "2.B7E151628AED2A6ABF7158809CF4F3C762E7160F38B4DA56A784D9045190CFEFAEC1BE22DDEADB48",
            crate::Radix::Hex,
            p,
            RoundingMode::None,
            &mut cc,
        )?;

        // println!("{:?}", d1.format(crate::Radix::Bin, RoundingMode::None).unwrap());
        // println!("{:?}", d2.format(crate::Radix::Hex, RoundingMode::None).unwrap());

        assert!(d2.cmp(&d3) == 0);

        // random subnormal
        let d1 = random_subnormal(p)?;
        assert!(d1.exp(p, RoundingMode::ToEven, &mut cc)?.cmp(&ONE) == 0);

        // pow(small, small)
        let p = 256;
        let mut d1 = ExactNumNumber::parse("1.10010100010011110010001011101010010101111000010101010100010010111001000100011101010111011010110011011111110000010010101000110001001000000101000010101111001100110111100011101000110001001000000101000010101111001100110111100011101010011101101", crate::Radix::Bin, p, RoundingMode::None, &mut cc)?;
        d1.set_exponent(-123456);
        let mut d2 = ExactNumNumber::parse("1.00110001001000010100001010111100110011011110001110101001110110100000101000010010101111000010110010100010011110010001011101010101010001001011100110111111100100010001110101011101101011000001001010100101111001100110111100011101000110001001000", crate::Radix::Bin, p, RoundingMode::None, &mut cc)?;
        d2.set_exponent(-123);
        let d3 = d1.pow(&d2, p, RoundingMode::ToEven, &mut cc)?;
        let d4 = ExactNumNumber::parse("1.111111111111111111111111111111111111111111111111111111111111111111111111111111111111111111111111111111111100111000110010011110111100111111100111010011001110010010110010100100110010110111110110100011010000110110011010111101110000011100011010100110100000001e-1", crate::Radix::Bin, p, RoundingMode::None, &mut cc)?;

        assert!(d4.cmp(&d3) == 0);

        // pow(large, small)
        let mut d1 = ExactNumNumber::parse("1.10010100010011110010001011101010010101111000010101010100010010111001000100011101010111011010110011011111110000010010101000110001001000000101000010101111001100110111100011101000110001001000000101000010101111001100110111100011101010011101101", crate::Radix::Bin, p, RoundingMode::None, &mut cc)?;
        d1.set_exponent(123456);
        let mut d2 = ExactNumNumber::parse("1.00110001001000010100001010111100110011011110001110101001110110100000101000010010101111000010110010100010011110010001011101010101010001001011100110111111100100010001110101011101101011000001001010100101111001100110111100011101000110001001000", crate::Radix::Bin, p, RoundingMode::None, &mut cc)?;
        d2.set_exponent(-123);
        let d3 = d1.pow(&d2, p, RoundingMode::ToEven, &mut cc)?;
        let d4 = ExactNumNumber::parse("1.00000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000110001110011010111001000101100100101011011111001101101011011010100101111001001000010000010100110110011000001011011111000000000010111010000010110111", crate::Radix::Bin, p, RoundingMode::None, &mut cc)?;

        assert!(d4.cmp(&d3) == 0);

        // pow(>~1, large)
        let d1 = ExactNumNumber::parse("1.00000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000110001110011010111001000101100100101011011111001101101011011010100101111001001000010000010100110110011000001011011111000000000010111010000010110111", crate::Radix::Bin, p, RoundingMode::None, &mut cc)?;
        let mut d2 = ExactNumNumber::parse("1.00110001001000010100001010111100110011011110001110101001110110100000101000010010101111000010110010100010011110010001011101010101010001001011100110111111100100010001110101011101101011000001001010100101111001100110111100011101000110001001000", crate::Radix::Bin, p, RoundingMode::None, &mut cc)?;
        d2.set_exponent(123);
        let d3 = d1.pow(&d2, p, RoundingMode::ToEven, &mut cc)?;
        let d4 = ExactNumNumber::parse("1.000011101011111010010100111000101101011001100110110100101011001110100110011011100100100101011100010100011101011111010011100011010000110001100111001011000001111110001110000110000000101101011001010001000011011001000010001110000100110000110011111100000001e+1010101101000111", crate::Radix::Bin, p, RoundingMode::None, &mut cc)?;

        assert!(d4.cmp(&d3) == 0);

        // pow(<~1, large)
        let d1 = ExactNumNumber::parse("0.1111111111111111111111111111111111111111111111111111111111111111111111111111111111111111111111111111111110001110011010111001000101100100101011011111001101101011011010100101111001001000010000010100110110011000001011011111000000000010111010000010110111", crate::Radix::Bin, p, RoundingMode::None, &mut cc)?;
        let mut d2 = ExactNumNumber::parse("1.00110001001000010100001010111100110011011110001110101001110110100000101000010010101111000010110010100010011110010001011101010101010001001011100110111111100100010001110101011101101011000001001010100101111001100110111100011101000110001001000", crate::Radix::Bin, p, RoundingMode::None, &mut cc)?;
        d2.set_exponent(123);
        let d3 = d1.pow(&d2, p, RoundingMode::ToEven, &mut cc)?;
        let d4 = ExactNumNumber::parse("1.010011011001100100100000101011101001110011001100011001011011010010101111101100111101011010101101101111100111001001001101000111110001010010111101110010011100001011011111001111001001001100100111010100100010010111011011110010110101110000100111001100100000011e-110000110100111100", crate::Radix::Bin, p, RoundingMode::None, &mut cc)?;

        // println!("{:?}", d1.format(crate::Radix::Bin, RoundingMode::None).unwrap());
        // println!("{:?}", d2.format(crate::Radix::Bin, RoundingMode::None).unwrap());
        // println!("{:?}", d3.format(crate::Radix::Bin, RoundingMode::None).unwrap());

        assert!(d4.cmp(&d3) == 0);

        // max, min, subnormal
        let d1 = ExactNumNumber::max_value(p)?;
        let d2 = ExactNumNumber::min_value(p)?;
        let d3 = ExactNumNumber::min_positive(p)?;

        assert!(matches!(
            d1.exp(p, RoundingMode::ToEven, &mut cc),
            Err(Error::ExponentOverflow(Sign::Pos))
        ));
        assert!(matches!(
            d1.pow(&d1, p, RoundingMode::ToEven, &mut cc),
            Err(Error::ExponentOverflow(Sign::Pos))
        ));
        assert!(d1.pow(&d2, p, RoundingMode::ToEven, &mut cc)?.is_zero());
        assert!(d1.pow(&d3, p, RoundingMode::ToEven, &mut cc)?.cmp(&ONE) == 0);

        assert!(d2.exp(p, RoundingMode::ToEven, &mut cc)?.is_zero());

        assert!(d3.exp(p, RoundingMode::ToEven, &mut cc)?.cmp(&ONE) == 0);

        assert!(d3.pow(&d1, p, RoundingMode::ToEven, &mut cc)?.is_zero());
        assert!(matches!(
            d3.pow(&d2, p, RoundingMode::ToEven, &mut cc),
            Err(Error::ExponentOverflow(Sign::Pos))
        ));
        assert!(d3.pow(&d3, p, RoundingMode::ToEven, &mut cc)?.cmp(&ONE) == 0);

        assert!(d1.pow(&ONE, p, RoundingMode::ToEven, &mut cc)?.cmp(&d1) == 0);
        assert!(d3.pow(&ONE, p, RoundingMode::ToEven, &mut cc)?.cmp(&d3) == 0);
        assert!(ONE.pow(&d1, p, RoundingMode::ToEven, &mut cc)?.cmp(&ONE) == 0);
        assert!(ONE.pow(&d2, p, RoundingMode::ToEven, &mut cc)?.cmp(&ONE) == 0);
        assert!(ONE.pow(&d3, p, RoundingMode::ToEven, &mut cc)?.cmp(&ONE) == 0);

        let rm = RoundingMode::ToOdd;
        let d1 = TWO.pow(&ONE.neg()?, p, rm, &mut cc)?;
        let d2 = ONE.div(&TWO, p, rm)?;

        assert!(d1.cmp(&d2) == 0);
        Ok(())
    }

    #[test]
    fn test_exp2_exp10() -> Result<(), crate::Error> {
        let mut cc = Consts::new()?;
        let p = 320;
        let rm = RoundingMode::ToEven;

        let x = ExactNumNumber::from_word(3, p)?;
        let d2 = x.exp2(p, rm, &mut cc)?;
        let d2_ref = TWO.pow(&x, p, rm, &mut cc)?;
        assert_eq!(d2.cmp(&d2_ref), 0);

        let d10 = x.exp10(p, rm, &mut cc)?;
        let d10_ref = ExactNumNumber::small_const(10).pow(&x, p, rm, &mut cc)?;
        assert_eq!(d10.cmp(&d10_ref), 0);
        Ok(())
    }

    /// `x^y` with `x` near the least normal number and `y` near 1: `e^|y ln x|` is above the range, but its
    /// reciprocal is not (`EXPONENT_MIN = -EXPONENT_MAX`); the power must not underflow to the least value.
    #[test]
    fn pow_near_min_normal_does_not_underflow() -> Result<(), crate::Error> {
        let mut cc = Consts::new()?;
        let p = 128;
        let mut x = ExactNumNumber::from_word(3, p)?;
        x.set_exponent(EXPONENT_MIN); // 0.75 * 2^EXPONENT_MIN
        let tiny = ExactNumNumber::from_word(1, p)?.ldexp(-10, p, RoundingMode::None)?;
        // y = 1 - 2^-10: x^y = x x^(-2^-10) ~ 2^(EXPONENT_MIN + 2^52), normal
        let y = ONE.sub(&tiny, p, RoundingMode::None)?;
        for rm in [
            RoundingMode::ToEven,
            RoundingMode::ToOdd,
            RoundingMode::Up,
            RoundingMode::Down,
            RoundingMode::ToZero,
            RoundingMode::FromZero,
            RoundingMode::None,
        ] {
            let r = x.pow(&y, p, rm, &mut cc)?;
            let e = i128::from(r.exponent()) - i128::from(EXPONENT_MIN);
            assert!(
                r.mantissa_max_bit_len() == p && (e - (1_i128 << 52)).abs() < 4,
                "{rm:?}: {r:?}"
            );
        }
        // y = 1 + 2^-57: x^y = x x^(2^-57) ~ 0.75 2^(EXPONENT_MIN - 32): subnormal
        let y = ONE.add(
            &ExactNumNumber::from_word(1, p)?.ldexp(-57, p, RoundingMode::None)?,
            p,
            RoundingMode::None,
        )?;
        let lo =
            ExactNumNumber::from_word(1, p)?.ldexp(EXPONENT_MIN - 34, p, RoundingMode::None)?;
        let hi =
            ExactNumNumber::from_word(1, p)?.ldexp(EXPONENT_MIN - 32, p, RoundingMode::None)?;
        for rm in [
            RoundingMode::ToEven,
            RoundingMode::ToOdd,
            RoundingMode::Up,
            RoundingMode::Down,
            RoundingMode::ToZero,
            RoundingMode::FromZero,
            RoundingMode::None,
        ] {
            let r = x.pow(&y, p, rm, &mut cc)?;
            assert!(r.cmp(&lo) > 0 && r.cmp(&hi) < 0, "{rm:?}: {r:?}");
        }
        Ok(())
    }

    fn parse_exp_arg(arg: &str, p: usize, cc: &mut Consts) -> crate::ExactNum {
        if let Some((num, den)) = arg.split_once('/') {
            let n = crate::ExactNum::parse(num, crate::Radix::Dec, p, RoundingMode::ToEven, cc);
            let d = crate::ExactNum::parse(den, crate::Radix::Dec, p, RoundingMode::ToEven, cc);
            crate::ExactNum::div_ref(&n, &d, p, RoundingMode::ToEven)
        } else {
            crate::ExactNum::parse(arg, crate::Radix::Dec, p, RoundingMode::ToEven, cc)
        }
    }

    fn agree_bits(got: &crate::ExactNum, want: &crate::ExactNum) -> i32 {
        let d =
            crate::ExactNum::sub_ref(got, want, got.precision().unwrap_or(64), RoundingMode::None)
                .abs();
        if d.is_zero() {
            10_000
        } else {
            (want.exponent().unwrap_or(0) - d.exponent().unwrap_or(0)) as i32
        }
    }

    #[test]
    fn zf_exp_matches_flint_golds() -> Result<(), String> {
        // FLINT 3.6 arb.exp midpoints at dest p = 64, 4096, 65536, and 2^20.
        let mut cc = crate::Consts::new()?;
        let raw = include_str!("../testdata/exp_flint_golds.txt");
        for line in raw.lines() {
            let line = line.trim();
            if line.is_empty() || line.starts_with('#') {
                continue;
            }
            let mut parts = line.splitn(3, ' ');
            let p: usize = parts.next().must("field")?.parse().must("parse")?;
            let arg = parts.next().must("field")?;
            let dec = parts.next().must("field")?;
            let t0 = std::time::Instant::now();
            let x = parse_exp_arg(arg, p, &mut cc);
            let got = x.exp(p, RoundingMode::ToEven, &mut cc);
            let ms = t0.elapsed().as_millis();
            // The gold is a FLINT midpoint with far more digits than dest p;
            // p+256 is enough to compare to dest-p accuracy without a 4p parse
            // at dest 2^20 (4*2^20 bits of decimal conversion is minutes).
            let want = crate::ExactNum::parse(
                dec,
                crate::Radix::Dec,
                p.saturating_add(256),
                RoundingMode::ToEven,
                &mut cc,
            );
            let bits = agree_bits(&got, &want);
            eprintln!("exp({arg}) p={p}: {ms} ms, {bits} bits");
            assert!(
                bits >= (p as i32) - 16 || got == want,
                "exp({arg}) p={p} only {bits} bits after {ms} ms"
            );
        }
        Ok(())
    }

    #[test]
    fn zf_exp_edge_cases() -> Result<(), String> {
        let mut cc = crate::Consts::new()?;
        let p = 256usize;

        let zero = crate::ExactNum::from_u8(0, p);
        let e0 = zero.exp(p, RoundingMode::ToEven, &mut cc);
        let one = crate::ExactNum::from_u8(1, p);
        assert!(e0 == one, "exp(0) must be 1");

        // Tiny argument: exp(2^{-1000}) = 1 + 2^{-1000} + O(2^{-2000}), rounds to 1 at 256 bits.
        let tiny = crate::ExactNum::from_u8(1, p).ldexp(-1000, p, RoundingMode::None);
        let et = tiny.exp(p, RoundingMode::ToEven, &mut cc);
        assert!(
            et == one,
            "exp of a 2^{{-1000}} argument must round to 1 at 256 bits"
        );

        // Huge but finite: exp(10) matches the FLINT gold at this width (already in the gold file
        // at 64 and up); check a modest-p value is finite and greater than 2^{14}.
        let ten = crate::ExactNum::from_u8(10, p);
        let e10 = ten.exp(p, RoundingMode::ToEven, &mut cc);
        assert!(!e10.is_nan() && !e10.is_inf(), "exp(10) is finite");
        let thresh = crate::ExactNum::from_u8(1, p).ldexp(14, p, RoundingMode::None);
        assert!(e10 > thresh, "exp(10) > 2^{{14}}");

        // Overflow refusal: exp(2^{100}) is far past the exponent range.
        let mut huge = ExactNumNumber::from_word(1, p)?;
        huge.set_exponent(100);
        match huge.exp(p, RoundingMode::ToEven, &mut cc) {
            Err(crate::Error::ExponentOverflow(Sign::Pos)) => {}
            other => {
                return Err(format!(
                    "exp(2^{{100}}) must refuse with ExponentOverflow(Pos), got {other:?}"
                ))
            }
        }

        // Underflow of exp(-2^{100}): either a refusal or a result at/below the subnormal range.
        let mut huge_neg = ExactNumNumber::from_word(1, p)?;
        huge_neg.set_sign(Sign::Neg);
        huge_neg.set_exponent(100);
        match huge_neg.exp(p, RoundingMode::ToEven, &mut cc) {
            Err(crate::Error::ExponentOverflow(_)) => {}
            Ok(v) => {
                assert!(
                    v.is_zero() || v.exponent() <= crate::EXPONENT_MIN + p as i64,
                    "exp(-2^{{100}}) must underflow, got exponent {}",
                    v.exponent()
                );
            }
            other => return Err(format!("exp(-2^{{100}}) unexpected {other:?}")),
        }
        Ok(())
    }
}

#[cfg(test)]
mod cost_overflow_tests {
    use crate::ops::series::ArgReductionEstimator;

    use super::SinhArgReductionEstimator;

    fn widen_usize(n: usize) -> u128 {
        crate::common::util::wide(n)
    }

    fn clamp_to_u64(v: u128) -> u128 {
        let cap = u128::from(u64::MAX);
        if v > cap {
            cap
        } else {
            v
        }
    }

    fn mul_cost(p: usize) -> u128 {
        let p_u = widen_usize(p);
        let raw = if p_u < 70 {
            p_u.checked_mul(p_u)
        } else if p_u < 1625 {
            p_u.checked_mul(p_u)
                .and_then(|s| s.checked_mul(p_u))
                .map(|v| v.isqrt())
        } else {
            let q = p_u.isqrt();
            q.checked_mul(q).and_then(|s| s.checked_mul(q))
        };
        match raw {
            Some(v) => clamp_to_u64(v),
            None => u128::from(u64::MAX),
        }
    }

    fn add_cost(p: usize) -> u128 {
        clamp_to_u64(widen_usize(p))
    }

    fn scale_cost(n: usize, per: Option<u128>) -> u64 {
        let prod = per.and_then(|v| widen_usize(n).checked_mul(v));
        crate::common::util::cost_from_u128(prod)
    }

    /// Same formula as sine: `n * (2 * mul(p) + 3 * add(p) + mul(DEFAULT_P))`.
    /// `expf` calls `sinh_series`, which uses this estimator.
    fn sinh_per(p: usize) -> Option<u128> {
        let mul2 = mul_cost(crate::defs::DEFAULT_P);
        mul_cost(p)
            .checked_mul(2)
            .and_then(|v| add_cost(p).checked_mul(3).and_then(|a| v.checked_add(a)))
            .and_then(|v| v.checked_add(mul2))
    }

    fn assert_cap(p: usize, per: Option<u128>, cost: impl Fn(usize) -> u64) {
        let cap = u128::from(u64::MAX);
        let Some(per) = per else {
            assert_eq!(cost(0), u64::MAX, "none per p={p}");
            assert_eq!(cost(1), u64::MAX, "none per p={p}");
            return;
        };
        if per == 0 {
            assert_eq!(cost(0), 0, "p={p}");
            assert_eq!(cost(1), 0, "p={p}");
            return;
        }
        if per > cap {
            assert_eq!(cost(0), 0, "p={p}");
            assert_eq!(cost(1), u64::MAX, "per above u64 p={p}");
            return;
        }
        let n_below = cap / per;
        // `n_below = cap / per`, so `n_below * per <= cap`: the product fits
        // in `u128` and needs no checked form.
        let exact = n_below * per;
        assert!(exact <= cap, "p={p}");
        let crossed = match n_below.checked_add(1).and_then(|n| n.checked_mul(per)) {
            Some(v) => v > cap,
            None => true,
        };
        assert!(crossed, "successor crosses u64 p={p}");
        match usize::try_from(n_below) {
            Ok(n) => {
                assert_eq!(u128::from(cost(n)), exact, "below cap p={p} n={n}");
                match n.checked_add(1) {
                    Some(n_hi) => assert_eq!(cost(n_hi), u64::MAX, "at cap p={p} n={n_hi}"),
                    None => assert!(crossed, "successor is not a usize p={p}"),
                }
            }
            Err(_) => match widen_usize(usize::MAX).checked_mul(per) {
                Some(v) => {
                    assert!(v <= cap, "unreachable cap still below u64 p={p}");
                    assert_eq!(u128::from(cost(usize::MAX)), v, "p={p}");
                }
                None => assert_eq!(cost(usize::MAX), u64::MAX, "p={p}"),
            },
        }
    }

    #[test]
    fn reduction_cost_grid_matches_integer_oracle() {
        assert_eq!(
            crate::common::consts::THREE.mantissa_max_bit_len(),
            crate::defs::DEFAULT_P
        );
        let ns = [0usize, 1, 2, 1usize << 20];
        let ps = [
            1usize,
            2,
            69,
            70,
            1624,
            1625,
            2_643_876,
            1usize << 28,
            crate::defs::MAX_PRECISION,
        ];
        for p in ps {
            let per = sinh_per(p);
            for n in ns {
                assert_eq!(
                    SinhArgReductionEstimator::reduction_cost(n, p),
                    scale_cost(n, per),
                    "n={n} p={p}"
                );
            }
            assert_cap(p, per, |n| SinhArgReductionEstimator::reduction_cost(n, p));
        }
    }
}
