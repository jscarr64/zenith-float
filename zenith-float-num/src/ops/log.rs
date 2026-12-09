// Derived from astro-float (https://github.com/stencillogic/astro-float),
// Copyright (c) 2022 stencillogic, MIT License.
//! Logarithm.

use crate::common::consts::ONE;
use crate::common::consts::TEN;
use crate::common::consts::TWO;
use crate::common::util::bump_prec_retry;
use crate::common::util::calc_add_cost;
use crate::common::util::calc_mul_cost;
use crate::common::util::calc_sqrt_cost;
use crate::common::util::cost_from_u128;
use crate::common::util::cost_product;
use crate::common::util::cost_sum;
use crate::common::util::count_leading_ones;
use crate::common::util::count_leading_zeroes_skip_first;
use crate::common::util::round_p;
use crate::common::util::wide;
use crate::defs::Error;
use crate::defs::RoundingMode;
use crate::defs::Sign;
use crate::defs::Word;
use crate::num::ExactNumNumber;
use crate::ops::consts::Consts;
use crate::ops::series::series_cost_optimize;
use crate::ops::series::series_run;
use crate::ops::series::ArgReductionEstimator;
use crate::ops::series::PolycoeffGen;
use crate::Exponent;
use crate::WORD_BIT_SIZE;

// Polynomial coefficient generator.
struct AtanhPolycoeffGen {
    acc: ExactNumNumber,
    one_full_p: ExactNumNumber,
    val: ExactNumNumber,
    iter_cost: u64,
}

impl AtanhPolycoeffGen {
    fn new(p: usize) -> Result<Self, Error> {
        let acc = ExactNumNumber::from_word(1, 1)?;
        let one_full_p = ExactNumNumber::from_word(1, p)?;
        let val = ExactNumNumber::from_word(1, p)?;

        let iter_cost = cost_from_u128(cost_sum(&[
            Some(u128::from(calc_add_cost(p))),
            Some(u128::from(calc_add_cost(acc.mantissa_max_bit_len()))),
        ]));

        Ok(AtanhPolycoeffGen {
            acc,
            one_full_p,
            val,
            iter_cost,
        })
    }
}

impl PolycoeffGen for AtanhPolycoeffGen {
    fn next(&mut self, rm: RoundingMode) -> Result<&ExactNumNumber, Error> {
        self.acc = self.acc.add(&TWO, self.acc.mantissa_max_bit_len(), rm)?;
        self.val = self
            .one_full_p
            .div(&self.acc, self.one_full_p.mantissa_max_bit_len(), rm)?;

        Ok(&self.val)
    }

    #[inline]
    fn iter_cost(&self) -> u64 {
        self.iter_cost
    }
}

struct LnArgReductionEstimator {}

impl ArgReductionEstimator for LnArgReductionEstimator {
    /// Estimates cost of reduction n times for number with precision p.
    fn reduction_cost(n: usize, p: usize) -> u64 {
        // cost(shift) + n*cost(sqrt)
        let cost_mul = calc_mul_cost(p);
        let cost_add = calc_add_cost(p);
        let sqrt_cost = u128::from(calc_sqrt_cost(p, cost_mul, cost_add));

        cost_from_u128(cost_product(Some(wide(n)), Some(sqrt_cost)))
    }

    /// Given m, the negative power of 2 of a number, returns the negative power of 2 if reduction is applied n times.
    #[inline]
    fn reduction_effect(n: usize, m: i64) -> usize {
        (m + n as i64) as usize
    }
}

impl ExactNumNumber {
    /// The leading zero bits of `self`'s mantissa: the left shift that normalizes it (non-zero only for a subnormal).
    fn normalizing_shift(&self) -> usize {
        let mut sh = 0;
        for w in self.mantissa().digits().iter().rev() {
            if *w != 0 {
                return sh + w.leading_zeros() as usize;
            }
            sh += WORD_BIT_SIZE;
        }
        sh
    }

    /// |e| as an exact integer, through u64 so that an i64 exponent beyond usize (a 32-bit target) is not
    /// saturated; zero keeps the from_usize form.
    fn exp_magnitude(e: i64) -> Result<Self, Error> {
        if e == 0 {
            Self::from_usize(0)
        } else {
            Self::from_u64_internal(e.unsigned_abs(), 64)
        }
    }

    /// Computes the natural logarithm of a number with precision `p`. The result is rounded using the rounding mode `rm`.
    /// This function requires constants cache `cc` for computing the result.
    /// Precision is rounded upwards to the word size.
    ///
    /// ## Errors
    ///
    ///  - InvalidArgument: the argument is zero or negative, or the precision is incorrect.
    ///  - MemoryAllocation: failed to allocate memory.
    pub fn ln(&self, p: usize, rm: RoundingMode, cc: &mut Consts) -> Result<Self, Error> {
        let p = round_p(p);

        // factoring: ln(self) = ln(x * 2^n) = ln(x) + n*ln(2), 0.5 <= x < 1
        // reduction: ln(x) = 2*ln(sqrt(x))
        // replacement: ln(x) = 2*atanh((x-1)/(x+1))
        // atanh(x) = x + x^3/3 + x^5/5 + ...

        if self.is_zero() || self.is_negative() {
            return Err(Error::InvalidArgument);
        }

        // Only a subnormal has a non-zero shift; then `e` is far below 0, so the `e == 0` / `e == 1` reads of the digits
        // below and the power-of-two test see `self`'s digits at a shift of 0 or do not depend on the shift.
        let shift = self.normalizing_shift();
        let m = self;
        let e = self.exponent() - shift as i64;

        // cancellation when x is near 1
        let additional_prec = if e == 0 {
            count_leading_ones(m.mantissa().digits())
        } else if e == 1 {
            count_leading_zeroes_skip_first(m.mantissa().digits())
        } else {
            0
        } + 5; // we need the error of adding n*ln(2) not to be considered by try_set_precision

        // test for one.
        if e == 1 && additional_prec == m.mantissa_max_bit_len() + 5 {
            return Self::new2(p, Sign::Pos, self.inexact());
        }

        // Powers of two: ln(2^{e-1}) = (e-1) ln 2. FLINT returns the
        // cached `arb_const_log2` for log(2) and a multiple for other
        // dyadic powers, instead of a full Newton/series pass on the
        // mantissa (which for 2 is 0.5 after the exponent is cleared).
        let set_bits: u32 = m.mantissa().digits().iter().map(|w| w.count_ones()).sum();
        if set_bits == 1 {
            if e == 1 {
                return Self::new2(p, Sign::Pos, self.inexact());
            }
            // e == 2 is exactly the cached constant, already ziv-rounded.
            if e == 2 {
                let mut ret = cc.ln_2_num(p, rm)?;
                ret.set_inexact(ret.inexact() | self.inexact());
                return Ok(ret);
            }
            let mut p_inc = WORD_BIT_SIZE;
            let mut p_wrk = p + p_inc;
            loop {
                let ln2 = cc.ln_2_num(p_wrk, RoundingMode::None)?;
                let mut n = Self::exp_magnitude(e - 1)?;
                if e < 1 {
                    n.set_sign(Sign::Neg);
                }
                let mut ret = ln2.mul(&n, p_wrk, RoundingMode::None)?;
                if ret.try_set_precision(p, rm, p_wrk)? {
                    ret.set_inexact(ret.inexact() | self.inexact());
                    return Ok(ret);
                }
                bump_prec_retry(&mut p_wrk, &mut p_inc, p)?;
            }
        }

        // FLINT arb_log_newton near-1 short series: |x-1| < 2^{-p/16}.
        if self.ln_is_near_one(p)? {
            let mut p_inc = WORD_BIT_SIZE;
            let mut p_wrk = p.max(self.mantissa_max_bit_len()) + p_inc;
            loop {
                let p_x = p_wrk + additional_prec;
                let mut ret = self.ln_near_one(p_x)?;
                if ret.try_set_precision(p, rm, p_wrk)? {
                    ret.set_inexact(ret.inexact() | self.inexact());
                    return Ok(ret);
                }
                bump_prec_retry(&mut p_wrk, &mut p_inc, p)?;
            }
        }

        let mut p_inc = WORD_BIT_SIZE;
        let mut p_wrk = p.max(self.mantissa_max_bit_len()) + p_inc;

        loop {
            let p_x = p_wrk + additional_prec;
            let mut x = self.ziv_pass_operand(p_x)?;
            // normalized in this pass's one copy (exact: the widening adds only low zero words)
            if shift != 0 {
                x.normalize2();
            }
            x.set_exponent(0);

            let p1 = if p_x > crate::ops::log_newton::ARB_LOG_NEWTON_PREC / 2 {
                x.ln_newton(p_x, cc)?
            } else {
                Self::ln_series(x, RoundingMode::None)?
            };

            let mut ret = if e == 0 {
                p1
            } else {
                let p2 = cc.ln_2_num(p1.mantissa_max_bit_len(), RoundingMode::None)?;

                let mut n = Self::exp_magnitude(e)?;
                if e < 0 {
                    n.set_sign(Sign::Neg);
                }

                let p2n = p2.mul(&n, p1.mantissa_max_bit_len(), RoundingMode::None)?;
                p1.add(&p2n, p1.mantissa_max_bit_len(), RoundingMode::None)?
            };

            if ret.try_set_precision(p, rm, p_wrk)? {
                ret.set_inexact(ret.inexact() | self.inexact());
                return Ok(ret);
            }

            bump_prec_retry(&mut p_wrk, &mut p_inc, p)?;
        }
    }

    pub(super) fn ln_series(mut x: Self, rm: RoundingMode) -> Result<Self, Error> {
        let p = x.mantissa_max_bit_len();
        let mut polycoeff_gen = AtanhPolycoeffGen::new(p)?;
        let (mut reduction_times, niter, e_eff) =
            series_cost_optimize::<LnArgReductionEstimator>(p, &polycoeff_gen, 0, 2, false);

        // to avoid diverging error e_eff must be large enough
        if e_eff < 3 {
            reduction_times += 3 - e_eff;
        }

        // sqrt gives error not more than 2^(-p+1),
        // argument substitution for atanh gives 2^(-p+5),
        // e_eff compensates error of the series and gives 2^(-p+1).
        let add_prec = 7 - e_eff as i64;
        let p_arg = p + if add_prec > 0 { add_prec as usize } else { 5 };
        x.set_precision(p_arg, rm)?;

        let arg = if reduction_times > 0 {
            Self::ln_arg_reduce(x, reduction_times, rm)?
        } else {
            x
        };

        // x-1 / x+1
        let x1 = arg.sub(&ONE, p, rm)?;
        let x2 = arg.add(&ONE, p, rm)?;
        let z = x1.div(&x2, p, rm)?;

        let x_step = z.mul(&z, p, rm)?; // x^2
        let x_first = z.mul(&x_step, p, rm)?; // x^3

        let ret = series_run(z, x_first, x_step, niter, &mut polycoeff_gen)?;

        Self::ln_arg_restore(ret, reduction_times + 1)
    }

    // reduce argument n times.
    fn ln_arg_reduce(mut x: Self, n: usize, _rm: RoundingMode) -> Result<Self, Error> {
        for _ in 0..n {
            x = x.sqrt(x.mantissa_max_bit_len(), RoundingMode::Up)?;
        }

        Ok(x)
    }

    // restore value for the argument reduced n times.
    fn ln_arg_restore(mut x: Self, n: usize) -> Result<Self, Error> {
        x.set_exponent(x.exponent() + n as Exponent);

        Ok(x)
    }

    /// Computes the logarithm base 2 of a number with precision `p`. The result is rounded using the rounding mode `rm`.
    /// This function requires constants cache `cc` for computing the result.
    /// Precision is rounded upwards to the word size.
    ///
    /// ## Errors
    ///
    ///  - InvalidArgument: the argument is zero or negative, or the precision is incorrect.
    ///  - MemoryAllocation: failed to allocate memory.
    pub fn log2(&self, p: usize, rm: RoundingMode, cc: &mut Consts) -> Result<Self, Error> {
        let p = round_p(p);

        // log2(self) = ln(x * 2^n) / ln(2) = ln(x) / ln(2) + n, 0.5 <= x < 1

        if self.is_zero() || self.is_negative() {
            return Err(Error::InvalidArgument);
        }

        // Only a subnormal has a non-zero shift; then `e` is far below 0, so the `e == 0` / `e == 1` reads of the digits
        // below and the power-of-two test see `self`'s digits at a shift of 0 or do not depend on the shift.
        let shift = self.normalizing_shift();
        let m = self;
        let e = self.exponent() - shift as i64;

        let zeroes_cnt = count_leading_zeroes_skip_first(m.mantissa().digits());
        // one set bit: `self` is a power of two (read on the unnormalized digits, so a subnormal is covered too)
        let set_bits: u32 = m.mantissa().digits().iter().map(|w| w.count_ones()).sum();
        if set_bits == 1 {
            // special case: x = 0.5
            if e == 1 {
                // log2(1) = 0 in the canonical zero form (exponent 0), as ln and log10 return it
                let mut z = Self::new(p)?;
                z.set_inexact(m.inexact());
                return Ok(z);
            }
            let mut ret = Self::exp_magnitude(e - 1)?;

            if e < 1 {
                ret.set_sign(Sign::Neg);
            }

            ret.set_precision(p, rm)?;
            ret.set_inexact(m.inexact());

            return Ok(ret);
        }

        let additional_prec = if e == 0 {
            count_leading_ones(m.mantissa().digits())
        } else if e == 1 {
            zeroes_cnt
        } else {
            0
        } + 5; // avoid error being accounted by try_set_precision

        let mut p_inc = WORD_BIT_SIZE;
        let mut p_wrk = p.max(self.mantissa_max_bit_len()) + p_inc;

        loop {
            let p_x = p_wrk + additional_prec;
            let mut x = self.ziv_pass_operand(p_x)?;
            // normalized in this pass's one copy (exact: the widening adds only low zero words)
            if shift != 0 {
                x.normalize2();
            }
            x.set_exponent(0);
            x.set_inexact(false);

            let p1 = Self::ln_series(x, RoundingMode::None)?;

            let p2 = cc.ln_2_num(p_x, RoundingMode::None)?;

            let p3 = p1.div(&p2, p_x, RoundingMode::None)?;

            let mut n = Self::exp_magnitude(e)?;
            if e < 0 {
                n.set_sign(Sign::Neg);
            }

            let mut ret = p3.add(&n, p_x, RoundingMode::None)?;

            if ret.try_set_precision(p, rm, p_wrk)? {
                ret.set_inexact(ret.inexact() | self.inexact());
                return Ok(ret);
            }

            bump_prec_retry(&mut p_wrk, &mut p_inc, p)?;
        }
    }

    /// Computes the logarithm base 10 of a number with precision `p`. The result is rounded using the rounding mode `rm`.
    /// This function requires constants cache `cc` for computing the result.
    /// Precision is rounded upwards to the word size.
    ///
    /// ## Errors
    ///
    ///  - InvalidArgument: the argument is zero or negative, or the precision is incorrect.
    ///  - MemoryAllocation: failed to allocate memory.
    pub fn log10(&self, p: usize, rm: RoundingMode, cc: &mut Consts) -> Result<Self, Error> {
        let p = round_p(p);

        // ln(self) / ln(10)

        let mut p_inc = WORD_BIT_SIZE;
        let mut p_wrk = p.max(self.mantissa_max_bit_len()) + p_inc;

        loop {
            let p_x = p_wrk + 5; // avoid error being accounted by try_set_precision

            // `ln` reads `self` as it is: its working precision is max(p_x, own precision) + 64 whichever width the input has.
            let p1 = self.ln(p_x, RoundingMode::None, cc)?;

            let p2 = cc.ln_10_num(p_x, RoundingMode::None)?;

            let mut ret = p1.div(&p2, p_x, RoundingMode::None)?;

            // check if x is exactly 10^n: the approximate quotient lies within an ulp of n, so n is
            // its integer part or the next integer (the quotient need not be an integer itself).
            // 10^n has more than p_x bits once n > p_x / 2, so larger n cannot equal x.
            if !ret.is_negative() {
                if let Ok(n0) = ret.int_as_usize() {
                    for n in [Some(n0), n0.checked_add(1)].into_iter().flatten() {
                        if n > p_x / 2 {
                            break;
                        }
                        let tp = TEN.powi(n, p_x, RoundingMode::None)?;
                        if !tp.inexact() && tp.cmp(self) == 0 {
                            // log10(10^n) = n exactly.
                            let mut exact = Self::from_word(n as Word, p)?;
                            exact.set_precision(p, rm)?;
                            exact.set_inexact(exact.inexact() || self.inexact());
                            return Ok(exact);
                        }
                    }
                }
            }

            if ret.try_set_precision(p, rm, p_wrk)? {
                ret.set_inexact(ret.inexact() | self.inexact());
                return Ok(ret);
            }

            bump_prec_retry(&mut p_wrk, &mut p_inc, p)?;
        }
    }

    /// Computes the logarithm base `n` of a number with precision `p`. The result is rounded using the rounding mode `rm`.
    /// This function requires constants cache `cc` for computing the result.
    /// Precision is rounded upwards to the word size.
    ///
    /// ## Errors
    ///
    ///  - InvalidArgument: the argument is zero or negative, or the precision is incorrect.
    ///  - MemoryAllocation: failed to allocate memory.
    ///  - DivisionByZero: `n` = 1
    pub fn log(
        &self,
        n: &Self,
        p: usize,
        rm: RoundingMode,
        cc: &mut Consts,
    ) -> Result<Self, Error> {
        let p = round_p(p);

        if self.is_zero() || self.is_negative() || n.is_zero() || n.is_negative() {
            return Err(Error::InvalidArgument);
        }

        // ln(self) / ln(n)

        let mut p_inc = WORD_BIT_SIZE;
        let mut p_wrk = p.max(self.mantissa_max_bit_len().max(n.mantissa_max_bit_len())) + p_inc;

        let mut x = self.clone()?;
        let mut y = n.clone()?;
        x.set_inexact(false);
        y.set_inexact(false);

        // The odd parts of the operands, once for every pass below: the exactness test reads the operands
        // `self` and `n`, not the per-pass copies. If they cannot be built (allocation), no result is taken as
        // exact and the ordinary rounding below decides.
        let odd = odd_part(self).and_then(|ox| Ok((ox, odd_part(n)?))).ok();

        loop {
            let p_x = p_wrk + 5;
            x.set_precision(p_x, RoundingMode::None)?;
            y.set_precision(p_x, RoundingMode::None)?;

            let p1 = x.ln(p_x, RoundingMode::None, cc)?;

            let p2 = y.ln(p_x, RoundingMode::None, cc)?;

            let mut ret = p1.div(&p2, p_x, RoundingMode::None)?;

            // An exact result is detected before any rounding, in every mode: rounding the approximate quotient
            // cannot be trusted at an exact value (`None` keeps the approximation, a directed mode sits on the
            // boundary, and a nearest mode reports the approximation's rounding). The candidate is the nearest
            // p-bit value (e.g. exactly 2 for log(100, 10)); the raw working value is only close to it, so its
            // power never compares equal. An exact result fits `p` (at least a word): it is `a / 2^j` with `a`
            // fitting a word and `j <= 62` (see `log_is_exact_dyadic`).
            let mut cand = ret.rounded_to(p, RoundingMode::ToEven)?;
            if odd
                .as_ref()
                .is_some_and(|(ox, ob)| log_is_exact_dyadic(ox, ob, &cand))
            {
                // `cand` is the exact result, already at `p` (the test is `base^cand == x`): nothing rounds, so the
                // per-operation flag is clear whatever the mode, and the approximate quotient it came from does not
                // make it inexact. The operands' history goes to the accumulated flag.
                cand.set_inexact(self.inexact() | n.inexact());
                cand.set_op_inexact(false);
                return Ok(cand);
            }

            if ret.try_set_precision(p, rm, p_wrk)? {
                // The per-operation flag is the quotient's own; the operands' history goes to the accumulated
                // flag only.
                let rounded = ret.inexact();
                ret.set_inexact(rounded | self.inexact() | n.inexact());
                ret.set_op_inexact(rounded);
                return Ok(ret);
            }

            bump_prec_retry(&mut p_wrk, &mut p_inc, p)?;
        }
    }
}

/// `v = odd * 2^shift` for a positive `v`.
struct OddPart {
    /// The odd integer part, exact at `v`'s precision.
    odd: ExactNumNumber,
    /// The bit length of `odd`.
    bits: usize,
    shift: i128,
}

/// The odd part of a positive `v` (see [`OddPart`]).
fn odd_part(v: &ExactNumNumber) -> Result<OddPart, Error> {
    let len = v.mantissa_max_bit_len();
    let mut tz = 0;
    for w in v.mantissa().digits() {
        if *w != 0 {
            tz += w.trailing_zeros() as usize;
            break;
        }
        tz += WORD_BIT_SIZE;
    }
    // v = M * 2^(e - len) for the mantissa integer M (leading zeros included for a subnormal), M = odd * 2^tz
    let bits = len - v.normalizing_shift() - tz;
    let shift = i128::from(v.exponent()) - len as i128 + tz as i128;
    // odd = v * 2^-shift, exact at v's mantissa length (odd has `bits <= len` bits).
    let n = Exponent::try_from(-shift).map_err(|_| Error::InvalidArgument)?;
    let odd = v.ldexp_ref(n, len, RoundingMode::None)?;
    Ok(OddPart { odd, bits, shift })
}

/// Returns true when `base^r == x` exactly, for a candidate `r = ±a / 2^j` (in lowest terms) that is the
/// nearest p-bit value to `log_base(x)`; `x` and `base` are given by their odd parts.
///
/// With `x = ox * 2^sx` and `base = ob * 2^sb` (`ox`, `ob` odd), `base^(a / 2^j) == x` iff
/// `2^j * sx == ±a * sb` and `ox^(2^j) == ob^a` (`r > 0`) or `ox^(2^j) * ob^a == 1` (`r < 0`, so both odd parts
/// are 1).
///
/// For `ob = 1` (a power-of-two base) the result is exact iff `ox = 1` and the exponent equation holds. Then
/// `a` is odd for `j > 0`, so `2^j` divides `sb`, and `|sb| < 2^63` (it is at most `EXPONENT_MAX - 1 < 2^62`
/// above and at least `EXPONENT_MIN - 1 - MAX_PRECISION` below): `j <= 61` for `sb > 0` (`sb = 2^61`) and
/// `j <= 62` for `sb < 0` (`sb = -2^62`, the least normal power of two `2^(EXPONENT_MIN - 1)`).
///
/// For `ob > 1`, `a` coprime to `2^j` makes `ob = c^(2^j)` for an odd integer `c >= 3` with `ox = c^a`, so
/// `2^j <= log_3(ob)`, below `ob`'s bit length, and `j <= floor(log2(ob_bits))`. The test takes `j` exact integer
/// square roots of `ob` (a non-square ends it) and compares `c^a` with `ox`: each root is computed at its
/// operand's width and checked by squaring, and `c^a`, which has at most `a * bits(c)` bits, is computed
/// exactly at that width. As `r` is the nearest logarithm and the exponents agree, `a * log2(c)` is within a bit
/// of `log2(ox)`, so `a * bits(c)` is below `2 * ox_bits` (`bits(c) < 2 log2(c)` for `c >= 3`): the cost is linear
/// in the operands' size. A failure of that arithmetic (allocation) reports the result as not exact, which the
/// caller then rounds as usual.
fn log_is_exact_dyadic(x: &OddPart, base: &OddPart, r: &ExactNumNumber) -> bool {
    let j_max = if base.bits == 1 { 62 } else { base.bits.ilog2() };
    let Ok(mut t) = r.abs() else {
        return false;
    };
    let mut j = 0;
    while !t.is_int() {
        if j == j_max {
            return false;
        }
        j += 1;
        t.set_exponent(t.exponent() + 1);
    }
    let Ok(a) = t.int_as_usize() else {
        return false;
    };
    let a_signed = if r.is_negative() { -(a as i128) } else { a as i128 };
    if (1i128 << j) * x.shift != a_signed * base.shift {
        return false;
    }
    if base.bits == 1 {
        return x.bits == 1;
    }
    if r.is_negative() {
        return false;
    }
    odd_root_power_is(&base.odd, base.bits, j, a, &x.odd).unwrap_or(false)
}

/// For odd integers `ob > 1` (of `ob_bits` bits) and `ox`: whether `ob = c^(2^j)` for an integer `c` with
/// `c^a == ox`. Each of the `j` square roots is taken toward zero at the bit length of its operand (a perfect
/// square's root has half of them, so it is exact) and kept only if its square is the operand; the square and
/// `c^a` are computed at widths that hold them exactly (a `b`-bit `c` has `c^a < 2^(a b)`).
fn odd_root_power_is(
    ob: &ExactNumNumber,
    ob_bits: usize,
    j: u32,
    a: usize,
    ox: &ExactNumNumber,
) -> Result<bool, Error> {
    // the root so far; `ob` itself before the first square root
    let mut root: Option<ExactNumNumber> = None;
    let mut bits = ob_bits;
    for _ in 0..j {
        let c = root.as_ref().unwrap_or(ob);
        let s = c.sqrt(bits, RoundingMode::ToZero)?;
        let sq = s.mul(&s, 2 * s.mantissa_max_bit_len(), RoundingMode::None)?;
        if sq.cmp(c) != 0 {
            return Ok(false);
        }
        root = Some(s);
        bits = bits.div_ceil(2);
    }
    let c = root.as_ref().unwrap_or(ob);
    let pow = c.powi(a, a.max(1).saturating_mul(bits), RoundingMode::None)?;
    Ok(pow.cmp(ox) == 0)
}

#[cfg(test)]
mod tests {
    use crate::test_must::Must;

    use crate::{
        common::{
            consts::TEN,
            util::{log2_ceil, random_subnormal},
        },
        WORD_BIT_SIZE,
    };

    use super::*;

    #[cfg(not(feature = "std"))]
    use alloc::vec::Vec;

    #[test]
    fn test_log_exact_dyadic_beyond_old_4096_cap() -> Result<(), crate::Error> {
        // 2^4097 is an exact power; the old 4096-bit exact-log bound (LOG_EXACT_MAX, removed) refused this
        // numerator and skipped the exact-result flag.
        let p = 64;
        let two = ExactNumNumber::from_word(2, p)?;
        let x = two.ldexp_ref(4096, p, RoundingMode::None)?; // 2 * 2^4096 = 2^4097
        let r = ExactNumNumber::from_word(4097, p)?;
        assert!(log_is_exact_dyadic(&odd_part(&x)?, &odd_part(&two)?, &r));
        Ok(())
    }

    /// `odd_root_power_is` against integer arithmetic, exhaustively for every odd `ob` in 3..2^13, j in 0..=3 and
    /// a in 0..=4: true exactly for `ob = c^(2^j)` and `ox = c^a`; for every `ob`, `ox` is also the power of its
    /// integer `2^j`-th root (rounded down) and that power +- 2.
    #[test]
    fn test_odd_root_power_is_exhaustive_small() -> Result<(), crate::Error> {
        let num = |v: u64| -> Result<(ExactNumNumber, usize), crate::Error> {
            Ok((
                ExactNumNumber::from_u64_internal(v, 64)?,
                (64 - v.leading_zeros()) as usize,
            ))
        };
        let (mut trues, mut falses) = (0usize, 0usize);
        for ob in (3u64..8192).step_by(2) {
            let (zob, ob_bits) = num(ob)?;
            for j in 0..=3u32 {
                // integer 2^j-th root, rounded down
                let mut c = 1u64;
                while (c + 1).pow(1 << j) <= ob {
                    c += 1;
                }
                let is_power = c.pow(1 << j) == ob;
                for a in 0..=4u32 {
                    let ca = c.pow(a);
                    for (ox, want) in [(ca, is_power), (ca + 2, false), (ca.wrapping_sub(2), false)]
                    {
                        if ox == 0 || ox > ca + 2 {
                            continue;
                        }
                        let (zox, _) = num(ox)?;
                        let got = odd_root_power_is(&zob, ob_bits, j, a as usize, &zox)?;
                        assert_eq!(got, want, "ob={ob} j={j} a={a} ox={ox}");
                        if got {
                            trues += 1;
                        } else {
                            falses += 1;
                        }
                    }
                }
            }
        }
        assert_eq!((trues, falses), (20_720, 204_874));
        Ok(())
    }

    #[test]
    fn test_logarithm() -> Result<(), crate::Error> {
        let mut cc = Consts::new()?;

        let rm = RoundingMode::ToEven;

        // near 1
        let p = 320;
        let d1 = ExactNumNumber::parse(
            "F.FFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFF2DC85F7E77EC4872DC85F7E77EC487_e-1",
            crate::Radix::Hex,
            p,
            RoundingMode::None,
            &mut cc,
        )?;
        let d2 = d1.ln(p, RoundingMode::ToEven, &mut cc)?;
        let d3 = ExactNumNumber::parse("-D.237A0818813B78D237A0818813B7900000000000000000000564FA7B56FC57E9FBF3EE86C58F3F4_e-33", crate::Radix::Hex, p, RoundingMode::None, &mut cc)?;

        // println!("{:?}", d2.format(crate::Radix::Hex, RoundingMode::None).unwrap());

        assert!(d2.cmp(&d3) == 0);

        let d1 = ExactNumNumber::parse(
            "1.00000000000000000000000000000000000000000000000000000000000000002DC85F7E77EC487C",
            crate::Radix::Hex,
            p,
            RoundingMode::None,
            &mut cc,
        )?;
        let d2 = d1.ln(p, RoundingMode::ToEven, &mut cc)?;
        let d3 = ExactNumNumber::parse("2.DC85F7E77EC487BFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFBE7F8CC184E38EBC_e-41", crate::Radix::Hex, p, RoundingMode::None, &mut cc)?;

        // println!("{:?}", d2.format(crate::Radix::Hex, RoundingMode::None).unwrap());

        assert!(d2.cmp(&d3) == 0);

        // MAX
        let prec = 3200;
        let mut eps = ExactNumNumber::small_const(1);

        let d1 = ExactNumNumber::max_value(prec)?;
        let d2 = d1.ln(prec, RoundingMode::Down, &mut cc)?;
        let d3 = d2.exp(prec, RoundingMode::Down, &mut cc)?;
        eps.set_exponent(
            d1.exponent() - prec as Exponent
                + 1
                + log2_ceil(d1.exponent().unsigned_abs() as usize) as Exponent,
        );

        assert!(d1.sub(&d3, prec, RoundingMode::ToEven)?.abs()?.cmp(&eps) < 0);

        let d2 = d1.log2(prec, RoundingMode::ToEven, &mut cc)?;
        match TWO.pow(&d2, prec, RoundingMode::ToEven, &mut cc) {
            Ok(d3) => {
                eps.set_exponent(
                    d1.exponent() - prec as Exponent
                        + log2_ceil(d1.exponent().unsigned_abs() as usize) as Exponent,
                );

                assert!(d1.sub(&d3, prec, RoundingMode::ToEven)?.abs()?.cmp(&eps) < 0);
            }
            Err(e) => {
                assert_eq!(e, Error::ExponentOverflow(Sign::Pos), "unexpected error");
            }
        }

        let d2 = d1.log10(prec, RoundingMode::ToEven, &mut cc)?;
        match TEN.pow(&d2, prec, RoundingMode::ToEven, &mut cc) {
            Ok(d3) => {
                eps.set_exponent(
                    d1.exponent() - prec as Exponent
                        + log2_ceil(d1.exponent().unsigned_abs() as usize) as Exponent,
                );

                assert!(d1.sub(&d3, prec, RoundingMode::ToEven)?.abs()?.cmp(&eps) < 0);
            }
            Err(e) => {
                assert_eq!(e, Error::ExponentOverflow(Sign::Pos), "unexpected error");
            }
        }

        // MIN
        let d1 = ExactNumNumber::min_positive(prec)?;
        let d2 = d1.ln(prec, RoundingMode::ToEven, &mut cc)?;
        let d3 = d2.exp(prec, RoundingMode::ToEven, &mut cc)?;
        let eps = ExactNumNumber::min_positive_normal(prec)?;

        assert!(d1.sub(&d3, prec, RoundingMode::ToEven)?.abs()?.cmp(&eps) <= 0);

        // random subnormal arg
        let mut eps = ExactNumNumber::small_const(1);
        for _ in 0..1000 {
            let prec = (crate::common::test_rng::random::<usize>() % 3 + 3) * WORD_BIT_SIZE;

            let mut d1 = random_subnormal(prec)?;
            d1.set_sign(Sign::Pos);
            let mut d2 = d1.ln(prec, RoundingMode::ToEven, &mut cc)?;
            let d2e = d2.exponent();
            d2.set_exponent(d2e / 2 + (d2e & 1));
            let d3 = d2.exp(prec + 1, RoundingMode::None, &mut cc)?;
            let d4 = d3.powi(1 << (d2e / 2), prec, RoundingMode::ToEven)?;

            eps.set_exponent(d2e - prec as Exponent);
            let err = eps.exp(prec, RoundingMode::Up, &mut cc)?;

            // println!("{:?}", d1.format(crate::Radix::Bin, RoundingMode::None).unwrap());
            // println!("{:?}", d4.mul(&err, prec, RoundingMode::Up).unwrap().format(crate::Radix::Bin, RoundingMode::None).unwrap());
            // println!("{:?}", d4.div(&err, prec, RoundingMode::Down).unwrap().format(crate::Radix::Bin, RoundingMode::None).unwrap());

            // d2 - ulp(d2)/2 <= ln(d1) <= d2 + ulp(d2)/2  ->  d3 / e^(ulp(d2)/2) <= d1 <= d3 * e^(ulp(d2)/2)
            assert!(d1.cmp(&d4.mul(&err, prec, RoundingMode::Up)?) <= 0);
            assert!(d1.cmp(&d4.div(&err, prec, RoundingMode::Down)?) >= 0);
        }

        let d1 = ExactNumNumber::min_positive(prec)?;
        let d2 = d1.log2(prec, RoundingMode::ToEven, &mut cc)?;
        let d3 = TWO.pow(&d2, prec, RoundingMode::ToEven, &mut cc)?;
        let eps = ExactNumNumber::min_positive_normal(prec)?;

        assert!(d1.sub(&d3, prec, RoundingMode::ToEven)?.abs()?.cmp(&eps) <= 0);

        let d1 = ExactNumNumber::min_positive(prec)?;
        let d2 = d1.log10(prec, RoundingMode::ToEven, &mut cc)?;
        let d3 = TEN.pow(&d2, prec, RoundingMode::ToEven, &mut cc)?;
        let eps = ExactNumNumber::min_positive_normal(prec)?;

        assert!(d1.sub(&d3, prec, RoundingMode::ToEven)?.abs()?.cmp(&eps) <= 0);

        // arbitrary base
        assert!(matches!(
            TWO.log(&ONE, p, rm, &mut cc),
            Err(Error::DivisionByZero)
        ));

        let d1 = ExactNumNumber::min_positive(prec)?;
        let d2 = ExactNumNumber::max_value(prec)?;

        assert!(d1.log(&d1, prec, rm, &mut cc)?.cmp(&ONE) == 0);
        assert!(d2.log(&d2, prec, rm, &mut cc)?.cmp(&ONE) == 0);
        assert!(d1.log(&d2, prec, rm, &mut cc).is_ok());
        assert!(d2.log(&d1, prec, rm, &mut cc).is_ok());

        // base close to 0, 1, or a large value
        let mut nums = Vec::new();
        for s in [
            "1.23456789ABCDEF0123456789ABCDEF0123456789ABCDEF0123456789ABCDEF12_e-100000",
            "0.FFFFFFFFFFFFFFFFFFFFFFFFFFFFFFF123456789ABCDEF0123456789ABCDEF12_e+0",
            "1.0000000000000000000000000000000123456789ABCDEF0123456789ABCDEF12_e+0",
            "1.23456789ABCDEF0123456789ABCDEF0123456789ABCDEF0123456789ABCDEF12_e+100000",
            "1.23456789ABCDEF0123456789ABCDEF0123456789ABCDEF0123456789ABCDEF12_e+1000",
            "1.23456789ABCDEF0123456789ABCDEF0123456789ABCDEF0123456789ABCDEF12_e-1000",
        ] {
            nums.push(ExactNumNumber::parse(
                s,
                crate::Radix::Hex,
                256,
                RoundingMode::None,
                &mut cc,
            )?);
        }

        let mediumsmall = nums.pop().ok_or(crate::Error::InvalidArgument)?;
        let mediumlarge = nums.pop().ok_or(crate::Error::InvalidArgument)?;
        let large = nums.pop().ok_or(crate::Error::InvalidArgument)?;
        let above1 = nums.pop().ok_or(crate::Error::InvalidArgument)?;
        let below1 = nums.pop().ok_or(crate::Error::InvalidArgument)?;
        let small = nums.pop().ok_or(crate::Error::InvalidArgument)?;

        // base close to 0
        let s = "1.010101110001000100000101000110000000101010001001001111001011001001110000010000010010001101010111001111111000100110100110101001101111010011000110111101011100010000100111001110000111100110011011111100001111100011001110011110001001111111110000100101001110001e-10010010";
        let refn = ExactNumNumber::parse(s, crate::Radix::Bin, 256, RoundingMode::None, &mut cc)?;
        let d1 = below1.log(&small, 256, RoundingMode::ToEven, &mut cc)?;
        assert!(d1.cmp(&refn) == 0);

        let s = "-1.10100100001101110010010011011100100001110110010010111001011000010000000000010101000100100011101000011010111010110000011111001101111011110100010100101111100110110111101100111100010011000100101011101111100001110011100001111101101110011000001001100010101101e-10010110";
        let refn = ExactNumNumber::parse(s, crate::Radix::Bin, 256, RoundingMode::None, &mut cc)?;
        let d1 = above1.log(&small, 256, RoundingMode::ToEven, &mut cc)?;
        assert!(d1.cmp(&refn) == 0);

        let s = "-1.000000000000000000000001011111010110000001001010100010010000111110010100111100100000000111110011101100111000000010001001011010001110100011001001111010101111000111010010000011000110011011011101101001001010011011010111011011010001110100000010100100001001001e+0";
        let refn = ExactNumNumber::parse(s, crate::Radix::Bin, 256, RoundingMode::None, &mut cc)?;
        let d1 = large.log(&small, 256, RoundingMode::ToEven, &mut cc)?;
        assert!(d1.cmp(&refn) == 0);

        let s = "1.111111111111111010000100000111010001010111000001011110010111101010100010111100000000111001000000001100101111011100100000100000000001111011011110111110010001111111000101101001011000100100111000111111011100111101101010010100000001101001110001111111110100101e-1001";
        let refn = ExactNumNumber::parse(s, crate::Radix::Bin, 256, RoundingMode::None, &mut cc)?;
        let d1 = mediumsmall.log(&small, 256, RoundingMode::ToEven, &mut cc)?;
        assert!(d1.cmp(&refn) == 0);

        let s = "-1.00000000000000001011111101101110110101010110100111001100010100100100001101111001111110101101001110011010000001001111100100101000110110010101101001101110011000011110111100111001101000100100000100100101101111110010001001000101000011111100100110010000111011e-1000";
        let refn = ExactNumNumber::parse(s, crate::Radix::Bin, 256, RoundingMode::None, &mut cc)?;
        let d1 = mediumlarge.log(&small, 256, RoundingMode::ToEven, &mut cc)?;
        assert!(d1.cmp(&refn) == 0);

        // base close to 1
        let s = "1.01111110000011110101111111010000100100110001110110101100011100010101010010001100000100011011011100010111000011100111111010100000010001001111111000010111001000011000011110001110011001001011010101111111100110001000000011011111101111001110100010010101001101e+10010001";
        let refn = ExactNumNumber::parse(s, crate::Radix::Bin, 256, RoundingMode::None, &mut cc)?;
        let d1 = small.log(&below1, 256, RoundingMode::ToEven, &mut cc)?;
        assert!(d1.cmp(&refn) == 0);

        let s = "-1.001110011001000111000010110000011000011111110110001100100011010101110000000001101101100001100011010000011001111101001101000010001001100010000001111001011000000000111110110101101111010100100000001001100110111110111010000000001000000011100100110110001001011e-100";
        let refn = ExactNumNumber::parse(s, crate::Radix::Bin, 256, RoundingMode::None, &mut cc)?;
        let d1 = above1.log(&below1, 256, RoundingMode::ToEven, &mut cc)?;
        assert!(d1.cmp(&refn) == 0);

        let s = "-1.01111110000011110110001000001001101111111011010001000110110010011010110010100010101010100110101010110000000101100010011000110001000111001100010011010011010111101011101010110100001110101100100000111001110011010011001101001001000001100100110010000001111101e+10010001";
        let refn = ExactNumNumber::parse(s, crate::Radix::Bin, 256, RoundingMode::None, &mut cc)?;
        let d1 = large.log(&below1, 256, RoundingMode::ToEven, &mut cc)?;
        assert!(d1.cmp(&refn) == 0);

        let s = "1.011111100000111001000100010101101101111000011011110011010111000101110101010010110000010001000100010111111011111010001001111111001100110110000011010101101010011010001110001101100100011001100001110000100101100110100101011011111010111110100100001011000001e+10001001";
        let refn = ExactNumNumber::parse(s, crate::Radix::Bin, 256, RoundingMode::None, &mut cc)?;
        let d1 = mediumsmall.log(&below1, 256, RoundingMode::ToEven, &mut cc)?;
        assert!(d1.cmp(&refn) == 0);

        let s = "-1.0111111000010000011111011000001101110100101101100010010111001001100010111110001110110111110111010110011101100110000110101101010010010100001111111001001111011001101101000000110001011001000110111111011100001100000011101011100100010011100100001110101100011e+10001001";
        let refn = ExactNumNumber::parse(s, crate::Radix::Bin, 256, RoundingMode::None, &mut cc)?;
        let d1 = mediumlarge.log(&below1, 256, RoundingMode::ToEven, &mut cc)?;
        assert!(d1.cmp(&refn) == 0);

        // base close to 1
        let s = "-1.00110111111010101000110100111001010010000001101100111011000000110101010011010001010111010110001010110010000101110100010001010101011011100101100101010101001111110010011110001010100010110111110010010011001111000000001100110011010101100000010101101010001e+10010101";
        let refn = ExactNumNumber::parse(s, crate::Radix::Bin, 256, RoundingMode::None, &mut cc)?;
        let d1 = small.log(&above1, 256, RoundingMode::ToEven, &mut cc)?;
        assert!(d1.cmp(&refn) == 0);

        let s = "-1.10100010000000000000000000000000000000000000000000000001101001011110000000000000000000000000000000000000000000011000110100011010111000101101110000000000000000000000000101110101101111010011101001011100100000000000000000000001010111111011111010110100000101e+11";
        let refn = ExactNumNumber::parse(s, crate::Radix::Bin, 256, RoundingMode::None, &mut cc)?;
        let d1 = below1.log(&above1, 256, RoundingMode::ToEven, &mut cc)?;
        assert!(d1.cmp(&refn) == 0);

        let s = "1.0011011111101010100011110000100111110101100000100010111100000101011101001011110110100101000010010111111101011110010100010100110111000101010110100111101001011111010000011001111000001010110011011001011101101111111100010111101010100011001010100000001001001e+10010101";
        let refn = ExactNumNumber::parse(s, crate::Radix::Bin, 256, RoundingMode::None, &mut cc)?;
        let d1 = large.log(&above1, 256, RoundingMode::ToEven, &mut cc)?;
        assert!(d1.cmp(&refn) == 0);

        let s = "-1.001101111110100110100101110010101110101101010100101100111111010001101110101000111010110111001111011101010011010001001110101001100001100101000111010101111100001000101010110101001010001010100010111110110101111011010110101100000110101001001011101000100100111e+10001101";
        let refn = ExactNumNumber::parse(s, crate::Radix::Bin, 256, RoundingMode::None, &mut cc)?;
        let d1 = mediumsmall.log(&above1, 256, RoundingMode::ToEven, &mut cc)?;
        assert!(d1.cmp(&refn) == 0);

        let s = "1.00110111111010110111011001111000010100100100100010110110000101000101101011101011010101001001110010111100010000010100011011111101000110100110110001110111110111000011111001010011111100111010011100101111010011010001110111111101100011101110001111001010000111e+10001101";
        let refn = ExactNumNumber::parse(s, crate::Radix::Bin, 256, RoundingMode::None, &mut cc)?;
        let d1 = mediumlarge.log(&above1, 256, RoundingMode::ToEven, &mut cc)?;
        assert!(d1.cmp(&refn) == 0);

        // large base
        let s = "-1.111111111111111111111101000001010011111101101111010111100011000001010011101001110001010000100011001101110111010000110100011100111000001001101110000001111000000100110110110001001101001110101000000101010111111000100101110100000111101010010101000110001001001e-1";
        let refn = ExactNumNumber::parse(s, crate::Radix::Bin, 256, RoundingMode::None, &mut cc)?;
        let d1 = small.log(&large, 256, RoundingMode::ToEven, &mut cc)?;
        assert!(d1.cmp(&refn) == 0);

        let s = "-1.010101110001000100000011000110001111010100101101010111001100110001001110010101000111010100110100100101010000101011110011001001010101000101110000001101010100011001100111100000000111111110100000001111010111001101000101100101111010110011111001011000101110001e-10010010";
        let refn = ExactNumNumber::parse(s, crate::Radix::Bin, 256, RoundingMode::None, &mut cc)?;
        let d1 = below1.log(&large, 256, RoundingMode::ToEven, &mut cc)?;
        assert!(d1.cmp(&refn) == 0);

        let s = "1.1010010000110111001000100110101010000011010001110111101100001000101001011000101100010001110101111001111110100010100101100110011110011111001101110001000111011101100101101011001001000100111111011101100010100010111110100000101100010010000100000000111100001e-10010110";
        let refn = ExactNumNumber::parse(s, crate::Radix::Bin, 256, RoundingMode::None, &mut cc)?;
        let d1 = above1.log(&large, 256, RoundingMode::ToEven, &mut cc)?;
        assert!(d1.cmp(&refn) == 0);

        let s = "-1.111111111111111010000001001000100101011101100110110001110100000111111101010111011001101110101101010101011101010001010011111110101111100000111010110001000101101111111101110011000011110111011110110010011101000111111011001001011000011111010110110101010101011e-1001";
        let refn = ExactNumNumber::parse(s, crate::Radix::Bin, 256, RoundingMode::None, &mut cc)?;
        let d1 = mediumsmall.log(&large, 256, RoundingMode::ToEven, &mut cc)?;
        assert!(d1.cmp(&refn) == 0);

        let s = "1.000000000000000010111101111100010111010000000100010010110111011100101011001001001011110000111010111100001100111111110000001111000100010100011001101000011001001010011100011111000100101011100100101001011101011000010101010101010111100101011111001000011001111e-1000";
        let refn = ExactNumNumber::parse(s, crate::Radix::Bin, 256, RoundingMode::None, &mut cc)?;
        let d1 = mediumlarge.log(&large, 256, RoundingMode::ToEven, &mut cc)?;
        assert!(d1.cmp(&refn) == 0);
        Ok(())
    }

    #[test]
    fn zf_ln_matches_flint_golds() -> Result<(), String> {
        // FLINT 3.6 arb.log midpoints at dest p = 64, 4096, 65536, and 2^20.
        let mut cc = crate::Consts::new()?;
        let raw = include_str!("../testdata/ln_flint_golds.txt");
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
            let x =
                crate::ExactNum::parse(arg, crate::Radix::Dec, p, RoundingMode::ToEven, &mut cc);
            let got = x.ln(p, RoundingMode::ToEven, &mut cc);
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
            let d = crate::ExactNum::sub_ref(&got, &want, p, RoundingMode::None).abs();
            let bits = if d.is_zero() {
                10_000
            } else {
                (want.exponent().unwrap_or(0) - d.exponent().unwrap_or(0)) as i32
            };
            eprintln!("ln({arg}) p={p}: {ms} ms, {bits} bits");
            assert!(
                bits >= (p as i32) - 16 || d.is_zero(),
                "ln({arg}) p={p} only {bits} bits after {ms} ms"
            );
        }
        Ok(())
    }

    #[test]
    fn zf_ln_edge_cases() -> Result<(), crate::Error> {
        let mut cc = crate::Consts::new()?;
        let p = 256usize;
        let one = crate::ExactNum::from_u8(1, p);
        let z = one.ln(p, RoundingMode::ToEven, &mut cc);
        assert!(z.is_zero(), "ln(1) must be 0");

        // x near 1: ln(1 + 2^{-40}) ≈ 2^{-40}.
        let eps = crate::ExactNum::from_u8(1, p).ldexp(-40, p, RoundingMode::None);
        let near = crate::ExactNum::add_ref(&one, &eps, p, RoundingMode::None);
        let ln_near = near.ln(p, RoundingMode::ToEven, &mut cc);
        let d = crate::ExactNum::sub_ref(&ln_near, &eps, p, RoundingMode::None).abs();
        // next term is ~eps^2/2 = 2^{-81}, so at 256 bits this is many bits of agreement
        // on a 2^{-40} value (~40 bits of cancellation vs unit scale).
        let agree = if d.is_zero() {
            10_000
        } else {
            (eps.exponent().unwrap_or(0) - d.exponent().unwrap_or(0)) as i32
        };
        assert!(
            agree >= 16,
            "ln(1+2^{{-40}}) vs 2^{{-40}}: only {agree} bits"
        );

        let ln2 = cc.ln_2(p, RoundingMode::ToEven);
        for exp in [1000i64, -1000, 1_000_000, -1_000_000] {
            let x = crate::ExactNum::from_u8(1, p).ldexp(exp, p, RoundingMode::None);
            let got = x.ln(p, RoundingMode::ToEven, &mut cc);
            let k = crate::ExactNum::from_i64(exp, p);
            let want = crate::ExactNum::mul_ref(&ln2, &k, p, RoundingMode::ToEven);
            let d = crate::ExactNum::sub_ref(&got, &want, p, RoundingMode::None).abs();
            let bits = if d.is_zero() {
                10_000
            } else {
                (want.exponent().unwrap_or(0) - d.exponent().unwrap_or(0)) as i32
            };
            assert!(
                bits >= (p as i32) - 16 || d.is_zero(),
                "ln(2^{exp}) vs {exp}*ln2 only {bits} bits"
            );
        }

        // Subnormal-range input: a 2-bit mantissa with exponent well below 1-p.
        let sub = crate::ExactNum::from_u8(3, p).ldexp(-(p as i64 + 500), p, RoundingMode::None);
        let got = sub.ln(p, RoundingMode::ToEven, &mut cc);
        assert!(!got.is_nan(), "ln(subnormal-range) is finite");
        assert!(
            got.is_negative(),
            "ln of a subnormal-range value in (0,1) is negative"
        );
        let k = crate::ExactNum::from_i64(-(p as i64 + 500), p);
        let ln3 = crate::ExactNum::from_u8(3, p).ln(p, RoundingMode::ToEven, &mut cc);
        let want = crate::ExactNum::add_ref(
            &ln3,
            &crate::ExactNum::mul_ref(&ln2, &k, p, RoundingMode::None),
            p,
            RoundingMode::ToEven,
        );
        let d = crate::ExactNum::sub_ref(&got, &want, p, RoundingMode::None).abs();
        let bits = if d.is_zero() {
            10_000
        } else {
            (want.exponent().unwrap_or(0) - d.exponent().unwrap_or(0)) as i32
        };
        assert!(
            bits >= (p as i32) - 16 || d.is_zero(),
            "ln(3*2^{{-(p+500)}}) only {bits} bits"
        );

        // Near 1 at a Newton-log precision (p = 4096 > ARB_LOG_NEWTON_PREC/2).
        let p4 = 4096usize;
        let one4 = crate::ExactNum::from_u8(1, p4);
        let eps4 = crate::ExactNum::from_u8(1, p4).ldexp(-80, p4, RoundingMode::None);
        let near4 = crate::ExactNum::add_ref(&one4, &eps4, p4, RoundingMode::None);
        let ln_near4 = near4.ln(p4, RoundingMode::ToEven, &mut cc);
        let d4 = crate::ExactNum::sub_ref(&ln_near4, &eps4, p4, RoundingMode::None).abs();
        let agree4 = if d4.is_zero() {
            10_000
        } else {
            (eps4.exponent().unwrap_or(0) - d4.exponent().unwrap_or(0)) as i32
        };
        assert!(
            agree4 >= 16,
            "ln(1+2^{{-80}}) at p=4096 vs 2^{{-80}}: only {agree4} bits"
        );
        Ok(())
    }

    #[test]
    fn zf_ln_exp_roundtrip() -> Result<(), crate::Error> {
        let mut cc = crate::Consts::new()?;
        // 64 and 4096 cover the series and Newton paths; 65536 covers bit-burst exp + Newton log.
        for p in [64usize, 4096, 65536] {
            for arg in ["2", "10", "0.5"] {
                let t0 = std::time::Instant::now();
                let x = crate::ExactNum::parse(
                    arg,
                    crate::Radix::Dec,
                    p,
                    RoundingMode::ToEven,
                    &mut cc,
                );
                let ln_x = x.ln(p, RoundingMode::ToEven, &mut cc);
                let back = ln_x.exp(p, RoundingMode::ToEven, &mut cc);
                let d = crate::ExactNum::sub_ref(&back, &x, p, RoundingMode::None).abs();
                let bits = if d.is_zero() {
                    10_000
                } else {
                    (x.exponent().unwrap_or(0) - d.exponent().unwrap_or(0)) as i32
                };
                let ms = t0.elapsed().as_millis();
                eprintln!("exp(ln({arg})) p={p}: {ms} ms, {bits} bits");
                assert!(
                    bits >= (p as i32) - 16 || d.is_zero(),
                    "exp(ln({arg})) p={p} only {bits} bits after {ms} ms"
                );
            }
            // ln(exp(x)) for a non-integer x (covers the exp-first order).
            let x =
                crate::ExactNum::parse("0.5", crate::Radix::Dec, p, RoundingMode::ToEven, &mut cc);
            let e = x.exp(p, RoundingMode::ToEven, &mut cc);
            let back = e.ln(p, RoundingMode::ToEven, &mut cc);
            let d = crate::ExactNum::sub_ref(&back, &x, p, RoundingMode::None).abs();
            let bits = if d.is_zero() {
                10_000
            } else {
                (x.exponent().unwrap_or(0) - d.exponent().unwrap_or(0)) as i32
            };
            assert!(
                bits >= (p as i32) - 16 || d.is_zero(),
                "ln(exp(0.5)) p={p} only {bits} bits"
            );
        }
        Ok(())
    }

    /// Phase costs of Newton `ln` at dest p=`2^20` vs the `ln(2)` constant.
    /// Run with `--ignored --release`. Progress to stderr from the first phase.
    #[test]
    #[ignore = "profiles ln at 2^20; run with --ignored --release"]
    fn zf_ln_profile_phases_p2e20() -> Result<(), crate::Error> {
        let p = 1usize << 20;
        let rm = RoundingMode::ToEven;
        eprintln!(
            "LNPROF START p={p} rustc phase=setup {}",
            std::time::SystemTime::now()
                .duration_since(std::time::UNIX_EPOCH)
                .map(|d| d.as_secs())
                .unwrap_or(0)
        );
        let wall = std::time::Instant::now();
        let mut cc = crate::Consts::new()?;
        eprintln!("LNPROF phase=consts_new ms={}", wall.elapsed().as_millis());

        let wall = std::time::Instant::now();
        let _ln2_cold = cc.ln_2(p, rm);
        let ln2_cold_ms = wall.elapsed().as_millis();
        eprintln!("LNPROF phase=ln2_cold ms={ln2_cold_ms}");

        let wall = std::time::Instant::now();
        let _ln2_warm = cc.ln_2(p, rm);
        eprintln!("LNPROF phase=ln2_warm ms={}", wall.elapsed().as_millis());

        let two = crate::ExactNum::from_u8(2, p);
        let wall = std::time::Instant::now();
        let _ln2v = two.ln(p, rm, &mut cc);
        eprintln!(
            "LNPROF phase=ln2_public_after_warm_const ms={}",
            wall.elapsed().as_millis()
        );

        let arg = crate::ExactNum::from_u32(10007, p);
        let wall = std::time::Instant::now();
        let _lnx = arg.ln(p, rm, &mut cc);
        eprintln!(
            "LNPROF phase=ln_10007_after_warm_ln2 ms={}",
            wall.elapsed().as_millis()
        );

        // Fresh Consts: public ln(2) includes a cold ln2 constant fill.
        let mut cc2 = crate::Consts::new()?;
        let wall = std::time::Instant::now();
        let _ = crate::ExactNum::from_u8(2, p).ln(p, rm, &mut cc2);
        eprintln!(
            "LNPROF phase=ln2_public_cold ms={}",
            wall.elapsed().as_millis()
        );
        Ok(())
    }
}

#[cfg(test)]
mod cost_overflow_tests {
    use crate::ops::series::ArgReductionEstimator;

    use super::LnArgReductionEstimator;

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

    fn log2_ref(mut n: usize) -> usize {
        let mut ret = 0usize;
        while n > 1 {
            ret += 1;
            n >>= 1;
        }
        ret
    }

    /// `(floor(log2(p)) * 41349) >> 16` times `(5 * mul + 2 * add) / 2`, then the `u64` clamp.
    fn sqrt_cost(p: usize) -> u128 {
        let mul = mul_cost(p);
        let add = add_cost(p);
        let log3 = match widen_usize(log2_ref(p)).checked_mul(41_349) {
            Some(v) => v >> 16,
            None => return u128::from(u64::MAX),
        };
        let weighted = mul
            .checked_mul(5)
            .and_then(|m| add.checked_mul(2).and_then(|a| m.checked_add(a)));
        match weighted.and_then(|w| log3.checked_mul(w)) {
            Some(prod) => clamp_to_u64(prod / 2),
            None => u128::from(u64::MAX),
        }
    }

    fn scale_cost(n: usize, per: Option<u128>) -> u64 {
        let prod = per.and_then(|v| widen_usize(n).checked_mul(v));
        crate::common::util::cost_from_u128(prod)
    }

    /// Natural-log reduction: `n * sqrt(p)`. The square-root estimate is already clamped.
    fn ln_per(p: usize) -> Option<u128> {
        Some(sqrt_cost(p))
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
            let per = ln_per(p);
            for n in ns {
                assert_eq!(
                    LnArgReductionEstimator::reduction_cost(n, p),
                    scale_cost(n, per),
                    "n={n} p={p}"
                );
            }
            assert_cap(p, per, |n| LnArgReductionEstimator::reduction_cost(n, p));
        }
    }

    /// `AtanhPolycoeffGen` iter cost: `add(p) + add(width of acc)`. `acc` is built by
    /// `from_word(1, 1)`, one word, so its width is `WORD_BIT_SIZE`; the test reads the real
    /// allocated width and checks it is one word.
    fn atanh_iter_oracle(p: usize, acc_width: usize) -> u128 {
        (add_cost(p) + add_cost(acc_width)).min(u128::from(u64::MAX))
    }

    #[test]
    fn atanh_iter_cost_matches_integer_oracle() -> Result<(), crate::defs::Error> {
        use crate::ops::series::PolycoeffGen;
        // 1: smallest precision. 64, 65: one word and the first two-word precision.
        // 4095, 4096: around a word boundary of a precision that is not a power of two.
        // 1 << 28: 32 MiB mantissas, the largest listed precision that must allocate.
        for p in [1_usize, 2, 63, 64, 65, 4095, 4096, 1_usize << 28] {
            let gen = super::AtanhPolycoeffGen::new(p)?;
            let acc_width = gen.acc.mantissa_max_bit_len();
            assert_eq!(acc_width, crate::WORD_BIT_SIZE, "p={p}");
            assert_eq!(
                u128::from(gen.iter_cost()),
                atanh_iter_oracle(p, acc_width),
                "p={p}"
            );
        }
        // MAX_PRECISION: the `p`-bit mantissas cannot be allocated, so construction is refused
        // with `MemoryAllocation` before an iter cost exists.
        let p = crate::defs::MAX_PRECISION;
        assert!(matches!(
            super::AtanhPolycoeffGen::new(p),
            Err(crate::defs::Error::MemoryAllocation)
        ));
        Ok(())
    }
}
