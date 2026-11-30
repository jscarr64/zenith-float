// Derived from astro-float (https://github.com/stencillogic/astro-float),
// Copyright (c) 2022 stencillogic, MIT License.
//! Auxiliary items.

use crate::common::consts::TRIG_EXP_THRES;
use crate::common::util::{prec_retry_budget, reduction_width, round_p};
use crate::{num::ExactNumNumber, Consts, Error, RoundingMode};

impl ExactNumNumber {
    /// Reduce `self` modulo `2π` to the interval `(-2π, 2π)` (the sign of `self`), correctly rounded to `p`
    /// bits with `rm`. π carries `exponent(self)` extra bits, and the width grows until the remainder's own
    /// leading bits (it may lie close to a multiple of 2π) are certain. When `|self| < 2π` the remainder is
    /// `self` itself, rounded to `p` in every mode; otherwise it is irrational and the loop ends. The working
    /// precision is bounded by the retry budget ([`prec_retry_budget`]): past it the result is
    /// `PrecisionRetryExhausted`, never unbounded growth.
    pub fn rem_pi(&self, p: usize, rm: RoundingMode, cc: &mut Consts) -> Result<Self, Error> {
        if p < crate::defs::MIN_PRECISION {
            return Err(Error::InvalidArgument);
        }
        let p = round_p(p);
        let p_base = p.max(self.mantissa_max_bit_len());
        let p_max = p_base.saturating_add(prec_retry_budget(p_base));
        self.rem_pi_within(p, rm, cc, p_max).map(|(r, _, _)| r)
    }

    /// [`Self::rem_pi`] at the word precision `p` with every working precision at most `p_max`. Returns the
    /// result, the number of reduction passes (0 when `|self| < 2π`) and the working precision of the last pass.
    pub(crate) fn rem_pi_within(
        &self,
        p: usize,
        rm: RoundingMode,
        cc: &mut Consts,
        p_max: usize,
    ) -> Result<(Self, usize, usize), Error> {
        if self.is_zero() || self.abs_below_two_pi(cc, p_max)? {
            let mut x = self.clone()?;
            x.set_precision(p, rm)?;
            return Ok((x, 0, 0));
        }
        let add_p = (3 - TRIG_EXP_THRES) as usize;
        let mut p_x = round_p(p.max(self.mantissa_max_bit_len()).saturating_add(add_p));
        let mut passes = 0;
        loop {
            if p_x > p_max {
                return Err(Error::PrecisionRetryExhausted);
            }
            passes += 1;
            let mut x = self.clone()?;
            x.set_precision(p_x, RoundingMode::None)?;
            let mut r = x.reduce_trig_arg(cc, RoundingMode::None)?;
            if r.is_zero() {
                p_x = round_p(p_x.saturating_mul(2));
                continue;
            }
            // |error| <= 2^(4 - p_x) absolute (|self| / 2π multiples of a p_x + e(self) bit 2π).
            let lost = (4 - r.exponent()).max(0) as usize;
            if let Some(s) = p_x.checked_sub(lost + 4) {
                let s = s / crate::defs::WORD_BIT_SIZE * crate::defs::WORD_BIT_SIZE;
                if s > p && r.try_set_precision(p, rm, s)? {
                    return Ok((r, passes, p_x));
                }
            }
            p_x = round_p(
                p_x.saturating_add(lost)
                    .saturating_add(p_x / 4)
                    .saturating_add(64),
            );
        }
    }

    /// `|self| < 2π`, decided against the correctly rounded bounds `2·π↓ < 2π < 2·π↑` at a width that starts at
    /// the precision of `self` and doubles while `|self|` lies between them (`self` is exact and 2π is not, so
    /// it ends); a width past `p_max` is `PrecisionRetryExhausted`.
    fn abs_below_two_pi(&self, cc: &mut Consts, p_max: usize) -> Result<bool, Error> {
        let mut w = round_p(self.mantissa_max_bit_len());
        loop {
            let mut lo = cc.pi_num(w, RoundingMode::Down)?;
            lo.set_exponent(lo.exponent() + 1);
            if self.abs_cmp(&lo).is_negative() {
                return Ok(true);
            }
            let mut hi = cc.pi_num(w, RoundingMode::Up)?;
            hi.set_exponent(hi.exponent() + 1);
            if self.abs_cmp(&hi).is_positive() {
                return Ok(false);
            }
            w = round_p(w.saturating_mul(2));
            if w > p_max {
                return Err(Error::PrecisionRetryExhausted);
            }
        }
    }

    /// Reduce `self` to interval (-2*pi; 2*pi), at the precision of `self`.
    pub(crate) fn reduce_trig_arg(self, cc: &mut Consts, rm: RoundingMode) -> Result<Self, Error> {
        if self.exponent() > 2 {
            // π carries exponent(self) extra bits, so the remainder keeps every bit of `self`;
            // the width is checked (`MemoryAllocation` past what the machine holds), never capped.
            let p_self = self.mantissa_max_bit_len();
            let width = reduction_width(p_self, self.exponent())?;
            let mut pi = cc.pi_num(width, rm)?;

            pi.set_exponent(pi.exponent() + 1);

            // The remainder is good to about 2^(3 - p_self) absolute, so its bits past p_self carry nothing;
            // keeping π's width would run the series after it at p_self + exponent(self) bits.
            let mut r = self.rem(&pi)?;
            r.set_precision(p_self, RoundingMode::None)?;
            Ok(r)
        } else {
            Ok(self)
        }
    }

    /// Determine how close `self` to pi or pi/2
    pub(crate) fn trig_arg_pi_proximity(
        &self,
        cc: &mut Consts,
        rm: RoundingMode,
    ) -> Result<(usize, usize), Error> {
        let mut q = 0;

        if self.exponent() > 0 {
            let mut pi = cc.pi_num(self.mantissa_max_bit_len() + self.exponent() as usize, rm)?;
            pi.set_sign(self.sign());

            if self.exponent() < 2 {
                pi.set_exponent(1);
            }

            let mut ret = self.sub(&pi, self.mantissa_max_bit_len(), rm)?;
            q += pi.exponent() as usize;

            if ret.exponent() > 0 && self.sign() == ret.sign() {
                if ret.exponent() < 2 {
                    pi.set_exponent(1);
                }

                ret = ret.sub(&pi, self.mantissa_max_bit_len(), rm)?;
                q += pi.exponent() as usize;
            }

            Ok((ret.exponent().unsigned_abs() as usize, q))
        } else {
            Ok((self.exponent().unsigned_abs() as usize, q))
        }
    }
}

/// Compute result for argument with small exponent.
macro_rules! compute_small_exp {
    ($arg:ident, $exp:expr, $sign_inverse:expr, $p_wrk:ident, $p:ident, $rm:ident) => {
        if i128::from($p_wrk as i64) + 1 < -i128::from($exp) {
            let mut x = $arg.clone()?;
            if $p > x.mantissa_max_bit_len() {
                x.set_precision($p, RoundingMode::None)?;
            }
            let mut ret = x.add_correction($sign_inverse)?;
            ret.set_precision($p, $rm)?;
            return Ok(ret);
        }
    };
}

pub(super) use compute_small_exp;

#[cfg(test)]
mod tests {
    use crate::common::util::reduction_width;
    use crate::num::ExactNumNumber;
    use crate::{Consts, Error, RoundingMode};

    const MODES: [RoundingMode; 7] = [
        RoundingMode::ToEven,
        RoundingMode::ToOdd,
        RoundingMode::Up,
        RoundingMode::Down,
        RoundingMode::ToZero,
        RoundingMode::FromZero,
        RoundingMode::None,
    ];

    /// `w / 2^64 * 2^e` at 64 bits.
    fn word(w: u64, e: i64) -> Result<ExactNumNumber, Error> {
        let mut x = ExactNumNumber::from_word(w, 64)?;
        x.set_exponent(e);
        Ok(x)
    }

    /// `2·π` rounded at 64 bits with `rm`.
    fn two_pi(cc: &mut Consts, rm: RoundingMode) -> Result<ExactNumNumber, Error> {
        let mut x = cc.pi_num(64, rm)?;
        x.set_exponent(x.exponent() + 1);
        Ok(x)
    }

    /// Point `i` of 4, 5, 6 and 2π↓ at 64 bits, negated when `neg`.
    fn below_two_pi(i: usize, neg: bool, cc: &mut Consts) -> Result<ExactNumNumber, Error> {
        let x = match i {
            0 => word(0x8000_0000_0000_0000, 3)?,
            1 => word(0xA000_0000_0000_0000, 3)?,
            2 => word(0xC000_0000_0000_0000, 3)?,
            _ => two_pi(cc, RoundingMode::Down)?,
        };
        if neg {
            x.neg()
        } else {
            Ok(x)
        }
    }

    /// `|x| < 2π`: the remainder is `x` itself in every mode, with no reduction pass (4, 5, 6 and 2π↓ at 64
    /// bits, both signs).
    #[test]
    fn rem_pi_below_two_pi_is_the_argument_with_no_pass() -> Result<(), Error> {
        let mut cc = Consts::new()?;
        for i in 0..4 {
            for neg in [false, true] {
                let x = below_two_pi(i, neg, &mut cc)?;
                for rm in MODES {
                    let (r, passes, _) = x.rem_pi_within(64, rm, &mut cc, 1 << 20)?;
                    assert_eq!(passes, 0, "{x:?} {rm:?}");
                    assert_eq!(r.cmp(&x), 0, "{x:?} {rm:?}: {r:?}");
                }
            }
        }
        Ok(())
    }

    /// 6.5 (remainder about 0.217) is certified on the first pass, in every mode.
    #[test]
    fn rem_pi_first_pass() -> Result<(), Error> {
        let mut cc = Consts::new()?;
        let x = word(0xD000_0000_0000_0000, 3)?;
        for rm in MODES {
            let (r, passes, p_x) = x.rem_pi_within(64, rm, &mut cc, 1 << 20)?;
            assert_eq!((passes, p_x), (1, 192), "{rm:?}");
            assert_eq!(r.exponent(), -2, "{rm:?}: {r:?}");
        }
        Ok(())
    }

    /// 2π↑ at 64 bits (remainder about 2^-61) needs a second pass. With the bound at the working precision of
    /// that last pass the result is the same; one bit lower, or below the first pass, it is
    /// `PrecisionRetryExhausted`.
    #[test]
    fn rem_pi_last_pass() -> Result<(), Error> {
        let mut cc = Consts::new()?;
        let x = two_pi(&mut cc, RoundingMode::Up)?;
        for rm in MODES {
            let (r, passes, last) = x.rem_pi_within(64, rm, &mut cc, 1 << 20)?;
            assert_eq!((passes, last), (2, 384), "{rm:?}");
            let (r2, passes2, last2) = x.rem_pi_within(64, rm, &mut cc, last)?;
            assert_eq!((passes2, last2), (2, 384), "{rm:?}");
            assert_eq!(r2.cmp(&r), 0, "{rm:?}");
            assert_eq!(
                x.rem_pi_within(64, rm, &mut cc, last - 1).err(),
                Some(Error::PrecisionRetryExhausted),
                "{rm:?}"
            );
            assert_eq!(
                x.rem_pi_within(64, rm, &mut cc, 191).err(),
                Some(Error::PrecisionRetryExhausted),
                "{rm:?}"
            );
        }
        Ok(())
    }

    /// 2π↓ and 2π↑ at 64 bits are the 64-bit bounds themselves, so `|x| < 2π` is decided at the doubled width
    /// 128: a bound of 128 decides it, 127 is `PrecisionRetryExhausted`.
    #[test]
    fn rem_pi_two_pi_bracket_bound() -> Result<(), Error> {
        let mut cc = Consts::new()?;
        let down = two_pi(&mut cc, RoundingMode::Down)?;
        let up = two_pi(&mut cc, RoundingMode::Up)?;
        assert_eq!(down.abs_below_two_pi(&mut cc, 128), Ok(true));
        assert_eq!(up.abs_below_two_pi(&mut cc, 128), Ok(false));
        assert_eq!(down.neg()?.abs_below_two_pi(&mut cc, 128), Ok(true));
        assert_eq!(
            down.abs_below_two_pi(&mut cc, 127),
            Err(Error::PrecisionRetryExhausted)
        );
        assert_eq!(
            up.abs_below_two_pi(&mut cc, 127),
            Err(Error::PrecisionRetryExhausted)
        );
        Ok(())
    }

    /// The reduced argument of `2^E` (E = 66000 and 10^6, past main's old 2^16 cap) keeps the argument's own 64
    /// bits, not the `64 + E` bits of the π it was reduced with: the series after it runs at the working
    /// precision. Its value is the 64-bit truncation of the full-width remainder.
    #[test]
    fn reduced_argument_keeps_the_working_precision() -> Result<(), Error> {
        let mut cc = Consts::new()?;
        for e in [66_000i64, 1_000_000] {
            let x = word(0x8000_0000_0000_0000, e + 1)?;
            let r = x.reduce_trig_arg(&mut cc, RoundingMode::None)?;
            assert_eq!(r.mantissa_max_bit_len(), 64, "2^{e}");
            let x = word(0x8000_0000_0000_0000, e + 1)?;
            let width = reduction_width(64, e + 1)?;
            let mut pi = cc.pi_num(width, RoundingMode::None)?;
            pi.set_exponent(pi.exponent() + 1);
            let mut full = x.rem(&pi)?;
            full.set_precision(64, RoundingMode::None)?;
            assert_eq!(r.cmp(&full), 0, "2^{e}: {r:?} vs {full:?}");
        }
        Ok(())
    }

    /// The π width follows the argument exponent with no limit: 2^16 (main's old silent cap),
    /// 2^22 (Tier 1's old refusal) and one past each are all carried in full. Only a width the
    /// exponent arithmetic cannot hold is refused, and as `MemoryAllocation`, not a precision limit.
    #[test]
    fn trig_reduction_width_has_no_cap() {
        for e in [
            3i64,
            (1 << 16) - 1,
            1 << 16,
            (1 << 16) + 1,
            (1 << 22) - 1,
            1 << 22,
            (1 << 22) + 1,
            (1i64 << 32) + 5,
        ] {
            assert_eq!(reduction_width(128, e), Ok(128 + e as usize), "e = {e}");
        }
        assert_eq!(
            reduction_width(128, crate::EXPONENT_MAX),
            Err(Error::MemoryAllocation)
        );
        assert_eq!(reduction_width(usize::MAX, 1), Err(Error::MemoryAllocation));
    }
}
