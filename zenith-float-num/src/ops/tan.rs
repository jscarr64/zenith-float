// Derived from astro-float (https://github.com/stencillogic/astro-float),
// Copyright (c) 2022 stencillogic, MIT License.
//! Tangent.

use crate::common::consts::ONE;
use crate::common::consts::TRIG_EXP_THRES;
use crate::common::consts::TWO;
use crate::common::util::bump_prec_retry;
use crate::common::util::calc_add_cost;
use crate::common::util::calc_mul_cost;
use crate::common::util::cost_from_u128;
use crate::common::util::cost_product;
use crate::common::util::cost_sum;
use crate::common::util::round_p;
use crate::common::util::wide;
use crate::defs::Error;
use crate::defs::RoundingMode;
use crate::num::ExactNumNumber;
use crate::ops::consts::Consts;
use crate::ops::series::series_cost_optimize;
use crate::ops::series::ArgReductionEstimator;
use crate::ops::series::PolycoeffGen;
use crate::ops::util::compute_small_exp;
use crate::Exponent;
use crate::EXPONENT_MIN;
use crate::WORD_BIT_SIZE;

// Polynomial coefficient generator (for tan it only used for cost estmation).
struct TanPolycoeffGen {
    iter_cost: u64,
}

impl TanPolycoeffGen {
    fn new(p: usize) -> Result<Self, Error> {
        let iter_cost = cost_from_u128(cost_sum(&[
            cost_product(Some(9), Some(u128::from(calc_mul_cost(p)))),
            cost_product(
                Some(2),
                cost_sum(&[
                    Some(u128::from(calc_add_cost(p))),
                    Some(u128::from(calc_add_cost(WORD_BIT_SIZE))),
                ]),
            ),
        ]));

        Ok(TanPolycoeffGen { iter_cost })
    }
}

impl PolycoeffGen for TanPolycoeffGen {
    fn next(&mut self, _rm: RoundingMode) -> Result<&ExactNumNumber, Error> {
        Ok(&ONE)
    }

    #[inline]
    fn iter_cost(&self) -> u64 {
        self.iter_cost
    }
}

struct TanArgReductionEstimator {}

impl ArgReductionEstimator for TanArgReductionEstimator {
    /// Estimates cost of reduction n times for number with precision p.
    fn reduction_cost(n: usize, p: usize) -> u64 {
        let cost_mul = u128::from(calc_mul_cost(p));
        let cost_add = u128::from(calc_add_cost(p));
        let per_reduction = cost_sum(&[cost_product(Some(2), Some(cost_mul)), Some(cost_add)]);
        cost_from_u128(cost_product(Some(wide(n)), per_reduction))
    }

    /// Given m, the negative power of 2 of a number, returns the negative power of 2 if reduction is applied n times.
    #[inline]
    fn reduction_effect(n: usize, m: i64) -> usize {
        (n as i64 + m) as usize
    }
}

impl ExactNumNumber {
    /// Computes the tangent of a number with precision `p`. The result is rounded using the rounding mode `rm`.
    /// This function requires constants cache `cc` for computing the result.
    /// Precision is rounded upwards to the word size.
    ///
    /// ## Errors
    ///
    ///  - ExponentOverflow: the result is too large or too small number.
    ///  - MemoryAllocation: failed to allocate memory.
    ///  - InvalidArgument: the precision is incorrect.
    pub fn tan(&self, p: usize, rm: RoundingMode, cc: &mut Consts) -> Result<Self, Error> {
        let p = round_p(p);

        if self.is_zero() {
            return Self::new2(p, self.sign(), self.inexact());
        }

        let mut p_inc = WORD_BIT_SIZE;
        // The retry budget counts from the working start: an argument wider than `p` must not exhaust it at once.
        let p_base = p.max(self.mantissa_max_bit_len());
        let mut p_wrk = p_base;

        compute_small_exp!(self, self.exponent() * 2 - 1, false, p_wrk, p, rm);

        p_wrk += p_inc;

        let mut add_p = (3 - TRIG_EXP_THRES) as usize;
        loop {
            let mut x = self.clone()?;

            let p_x = p_wrk + add_p;
            x.set_precision(p_x, RoundingMode::None)?;

            x = x.reduce_trig_arg(cc, RoundingMode::None)?;

            let (t, _) = x.trig_arg_pi_proximity(cc, RoundingMode::None)?;
            if add_p < t {
                add_p = t;
            } else {
                let mut ret = x.tan_series(RoundingMode::None)?;

                if ret.try_set_precision(p, rm, p_wrk)? {
                    ret.set_inexact(ret.inexact() | self.inexact());
                    break Ok(ret);
                }

                bump_prec_retry(&mut p_wrk, &mut p_inc, p_base)?;
            }
        }
    }

    fn tan_series(mut self, rm: RoundingMode) -> Result<Self, Error> {
        let p = self.mantissa_max_bit_len();

        let polycoeff_gen = TanPolycoeffGen::new(p)?;
        let (reduction_times, _niter, e_eff) = series_cost_optimize::<TanArgReductionEstimator>(
            p,
            &polycoeff_gen,
            -self.exponent(),
            1,
            true,
        );

        let add_prec = reduction_times as i64 * 4 + 9 - e_eff as i64;
        let p_arg = p + if add_prec > 0 { add_prec as usize } else { 0 };
        self.set_precision(p_arg, rm)?;

        let arg = if reduction_times > 0 { self.tan_arg_reduce(reduction_times)? } else { self };

        let ret = Self::tan_series_run(&arg, rm)?;

        if reduction_times > 0 {
            ret.tan_arg_restore(reduction_times, rm)
        } else {
            Ok(ret)
        }
    }

    /// Tangent series
    fn tan_series_run(&self, rm: RoundingMode) -> Result<Self, Error> {
        //  sin + cos series combined
        // tan(x) = x * (((3! - x^2 * 1!) * 5! + x^4 * 3!) * 7! - ...) / (((2! - x^2 * 1!) * 4! + x^4 * 2!) * 6! - ...) / (3*5*7*...)

        let p = self.mantissa_max_bit_len();
        let mut xx = self.mul(self, p, rm)?;
        xx.inv_sign();
        let mut xxacc = ExactNumNumber::from_word(1, 1)?;
        let mut fct = ExactNumNumber::from_word(2, 1)?;
        let mut inc = ExactNumNumber::from_word(2, 1)?;
        let mut q1 = ExactNumNumber::from_word(1, 1)?;
        let mut p1 = ExactNumNumber::from_word(1, 1)?;
        let mut q2 = ExactNumNumber::from_word(1, 1)?;
        let mut p2 = ExactNumNumber::from_word(1, 1)?;

        while fct.exponent() - xxacc.exponent() <= p as i64 {
            // -x^2, +x^4, -x^6, ...
            xxacc = xxacc.mul(&xx, p, rm)?;

            // cos
            p1 = p1.mul(&fct, p, rm)?;
            let n1 = xxacc.mul(&q1, p, rm)?;
            p1 = p1.add(&n1, p, rm)?;

            q1 = q1.mul(&fct, p, rm)?;

            inc = inc.add(&ONE, inc.mantissa_max_bit_len(), rm)?;
            if fct.mantissa_max_bit_len() < p {
                fct = fct.mul_full_prec(&inc)?;
            } else {
                fct = fct.mul(&inc, p, rm)?;
            }

            // sin
            p2 = p2.mul(&fct, p, rm)?;
            let n1 = xxacc.mul(&q2, p, rm)?;
            p2 = p2.add(&n1, p, rm)?;

            q2 = q2.mul(&fct, p, rm)?;

            inc = inc.add(&ONE, inc.mantissa_max_bit_len(), rm)?;
            if fct.mantissa_max_bit_len() < p {
                fct = fct.mul_full_prec(&inc)?;
            } else {
                fct = fct.mul(&inc, p, rm)?;
            }
        }

        let n0 = p2.mul(&q1, p, rm)?;
        let n1 = n0.mul(self, p, rm)?;
        let n2 = p1.mul(&q2, p, rm)?;

        let mut ret = n1.div(&n2, p, rm)?;
        ret.set_inexact(true);

        Ok(ret)
    }

    // reduce argument n times.
    fn tan_arg_reduce(self, n: usize) -> Result<Self, Error> {
        // tan(3*x) = 3*tan(x) - tan(x)^3 / (1 - 3*tan(x)^2)
        let mut ret = self;
        let p = ret.mantissa_max_bit_len();
        if ret.exponent() < EXPONENT_MIN + n as Exponent {
            ret.set_exponent(EXPONENT_MIN);
            for _ in 0..n - (ret.exponent() - EXPONENT_MIN) as usize {
                ret = ret.div(&TWO, p, RoundingMode::FromZero)?;
            }
        } else {
            ret.set_exponent(ret.exponent() - n as Exponent);
        }
        Ok(ret)
    }

    // restore value for the argument reduced n times.
    fn tan_arg_restore(self, n: usize, rm: RoundingMode) -> Result<Self, Error> {
        // tan(2*x) = 2*tan(x) / (1 - tan(x)^2)

        let mut val = self;
        let p = val.mantissa_max_bit_len();

        for _ in 0..n {
            let val_sq = val.mul(&val, p, rm)?;
            let q = ONE.sub(&val_sq, p, rm)?;
            val.set_exponent(val.exponent() + 1);
            val = val.div(&q, p, rm)?;
        }

        Ok(val)
    }
}

#[cfg(test)]
mod tests {

    use crate::common::util::random_subnormal;

    use super::*;

    #[test]
    fn test_tangent() -> Result<(), crate::Error> {
        let p = 320;
        let mut cc = Consts::new()?;
        let rm = RoundingMode::ToEven;
        let mut n1 = ExactNumNumber::from_word(2, p)?;
        n1.set_exponent(0);
        let _n2 = n1.tan(p, rm, &mut cc)?;
        //println!("{:?}", n2.format(crate::Radix::Dec, rm).unwrap());

        // asymptotic & extrema testing
        let mut half_pi = cc.pi_num(128, RoundingMode::None)?;
        half_pi.set_exponent(1);
        half_pi.set_precision(p, RoundingMode::None)?;

        let n2 = half_pi.tan(p, rm, &mut cc)?;
        let n3 = ExactNumNumber::parse(
            "3.1F0B46DCBD63D29899ECF829DA54DE0EE0852B2569B572B793E50817CEF4C77D959712B45E2B7E4C_e+20",
            crate::Radix::Hex,
            p,
            RoundingMode::None, &mut cc,
        )
        ?;

        assert!(n2.cmp(&n3) == 0);

        // large exponent
        half_pi.set_exponent(256);
        let n2 = half_pi.tan(p, rm, &mut cc)?;
        let n3 = ExactNumNumber::parse("4.ECDEC5EF3A1EA5339A46BC0C490F52A86A033C56BCDD413E36C657EB7757F073500B013B9A7B43C0_e+0", crate::Radix::Hex, p, RoundingMode::None, &mut cc)?;

        assert!(n2.cmp(&n3) == 0);

        let d3 = ExactNumNumber::min_positive(p)?;
        let zero = ExactNumNumber::new(1)?;
        let n1 = random_subnormal(p)?;

        assert!(d3.tan(p, rm, &mut cc)?.cmp(&d3) == 0);
        assert!(zero.tan(p, rm, &mut cc)?.is_zero());
        assert!(n1.tan(p, rm, &mut cc)?.cmp(&n1) == 0);
        Ok(())
    }
}

#[cfg(test)]
mod cost_overflow_tests {
    use crate::ops::series::ArgReductionEstimator;
    use crate::ops::series::PolycoeffGen;

    use super::TanArgReductionEstimator;
    use super::TanPolycoeffGen;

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

    fn clamp_cost(v: Option<u128>) -> u64 {
        crate::common::util::cost_from_u128(v)
    }

    /// `n * (2 * mul(p) + add(p))`.
    fn tan_per(p: usize) -> Option<u128> {
        mul_cost(p)
            .checked_mul(2)
            .and_then(|v| v.checked_add(add_cost(p)))
    }

    /// `9 * mul(p) + 2 * (add(p) + add(word bits))`.
    fn tan_iter_oracle(p: usize) -> u64 {
        let word = add_cost(crate::defs::WORD_BIT_SIZE);
        let adds = add_cost(p).checked_add(word).and_then(|v| v.checked_mul(2));
        let muls = mul_cost(p).checked_mul(9);
        let sum = match (muls, adds) {
            (Some(a), Some(b)) => a.checked_add(b),
            (None, _) | (_, None) => None,
        };
        clamp_cost(sum)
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

    fn assert_iter(p: usize) {
        let expect = tan_iter_oracle(p);
        match TanPolycoeffGen::new(p) {
            Ok(gen) => assert_eq!(gen.iter_cost(), expect, "p={p}"),
            Err(_) => {
                assert!(
                    p > crate::defs::MAX_INTERNAL_WORKING_WIDTH,
                    "tan iter cost does not allocate p={p}"
                );
            }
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
            crate::defs::MAX_INTERNAL_WORKING_WIDTH,
        ];
        for p in ps {
            let per = tan_per(p);
            for n in ns {
                assert_eq!(
                    TanArgReductionEstimator::reduction_cost(n, p),
                    scale_cost(n, per),
                    "n={n} p={p}"
                );
            }
            assert_cap(p, per, |n| TanArgReductionEstimator::reduction_cost(n, p));
        }
    }

    #[test]
    fn iter_cost_matches_integer_oracle() {
        let ps = [
            1usize,
            2,
            69,
            70,
            1624,
            1625,
            2_643_876,
            1usize << 28,
            crate::defs::MAX_INTERNAL_WORKING_WIDTH,
        ];
        for p in ps {
            assert_iter(p);
        }
        // Smallest precision whose clamped iter cost is `u64::MAX`. The cap is reached below
        // MAX_INTERNAL_WORKING_WIDTH: `9 * isqrt(2^60 - 1)^3 = 9 * (2^30 - 1)^3 > u64::MAX`, and p = 1 is far below it.
        let max_p = crate::defs::MAX_INTERNAL_WORKING_WIDTH;
        assert_eq!(
            tan_iter_oracle(max_p),
            u64::MAX,
            "cap reached at MAX_INTERNAL_WORKING_WIDTH"
        );
        assert!(tan_iter_oracle(1) != u64::MAX, "p = 1 below the cap");
        let mut lo = 1usize;
        let mut hi = max_p;
        while lo + 1 < hi {
            let mid = lo + (hi - lo) / 2;
            if tan_iter_oracle(mid) == u64::MAX {
                hi = mid;
            } else {
                lo = mid;
            }
        }
        assert!(tan_iter_oracle(lo) != u64::MAX, "lo={lo}");
        assert_eq!(tan_iter_oracle(hi), u64::MAX, "hi={hi}");
        assert_eq!(lo + 1, hi, "lo={lo} hi={hi}");
        assert_iter(lo);
        assert_iter(hi);
    }

    /// `tan_series` calls the optimizer with `ext = true`: the series part of a candidate's cost
    /// is `iter_cost * niter`, not `series_cost(niter, p, gen)`. At p = 49_152, m = 0 the two
    /// cost models select different reduction counts, so this pins the `ext` arm of
    /// `series_candidate_cost`. Swapping the arms (`if !ext`) returns (455, 105, 455).
    #[test]
    fn optimizer_ext_arm_pins_tan_choice_at_p_49152() -> Result<(), crate::defs::Error> {
        let p = 49_152_usize;
        let gen = TanPolycoeffGen::new(p)?;
        // ext = true, pwr_step = 1, m = 0: the arguments `tan_series` passes for an exponent of 0.
        assert_eq!(
            crate::ops::series::series_cost_optimize::<TanArgReductionEstimator>(
                p, &gen, 0, 1, true
            ),
            (441, 108, 441),
            "ext arm"
        );
        // The same input through the series-cost arm selects a different candidate, so the
        // assertion above fails if the arms are swapped.
        assert_eq!(
            crate::ops::series::series_cost_optimize::<TanArgReductionEstimator>(
                p, &gen, 0, 1, false
            ),
            (455, 105, 455),
            "series-cost arm"
        );
        Ok(())
    }
}
