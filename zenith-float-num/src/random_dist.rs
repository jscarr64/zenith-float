//! Distribution samplers on the crate RNG (`random` feature / tests).

use crate::common::test_rng::random;
use crate::defs::Exponent;
use crate::defs::WORD_BIT_SIZE;
use crate::Consts;
use crate::Error;
use crate::ExactNum;
use crate::RoundingMode;
use crate::Word;
use crate::NAN;
use core::ops::Neg;

fn dist_nan() -> ExactNum {
    ExactNum::nan(Some(Error::InvalidArgument))
}

fn finite_pos(x: &ExactNum) -> bool {
    !x.is_zero() && x.is_positive() && !x.is_inf()
}

/// Unit interval sample in `[0, 1)` at precision `p` from the crate RNG.
fn random_unit(p: usize, rm: RoundingMode) -> ExactNum {
    let pw = p.max(WORD_BIT_SIZE);
    let nwords = pw.div_ceil(WORD_BIT_SIZE);
    let mut acc = ExactNum::from_u8_body(0, pw);
    for _ in 0..nwords {
        let w: Word = random();
        acc = acc.ldexp_body(WORD_BIT_SIZE as Exponent, pw, RoundingMode::None);
        acc = acc.add_body(&ExactNum::from_word_body(w, pw), pw, RoundingMode::None);
    }
    acc.ldexp_body(-((nwords * WORD_BIT_SIZE) as Exponent), p, rm)
}

/// Most draws [`random_unit_open`] makes. A draw is zero with probability at most 2^-64, so correct
/// arithmetic never comes near the cap.
const RANDOM_UNIT_REDRAW_MAX: usize = 64;

/// `(0, 1]` — redraws a zero so `ln` is defined.
fn random_unit_open(p: usize, rm: RoundingMode) -> ExactNum {
    redraw_nonzero(RANDOM_UNIT_REDRAW_MAX, || random_unit(p, rm))
}

/// The first non-zero result of `draw` in at most `max` calls; NaN (`PrecisionRetryExhausted`) when
/// every call gave zero, so a draw that is always zero cannot loop forever.
fn redraw_nonzero(max: usize, mut draw: impl FnMut() -> ExactNum) -> ExactNum {
    for _ in 0..max {
        let u = draw();
        if !u.is_zero() {
            return u;
        }
    }
    ExactNum::nan(Some(Error::PrecisionRetryExhausted))
}

/// Which law [`ExactNumArray::random_fill`] samples.
#[derive(Debug)]
pub enum RandomDist {
    /// Uniform on `[a, b]`.
    Uniform(ExactNum, ExactNum),
    /// Gaussian \(N(\mu,\sigma^2)\) via Box–Muller. Distinct from
    /// [`ExactNum::random_normal`], which draws a random normalized mantissa.
    Normal(ExactNum, ExactNum),
    /// Exponential with rate `lambda` (mean `1/lambda`).
    Exponential(ExactNum),
}

impl ExactNum {
    /// Uniform sample on `[a, b]` at `(p, rm)`. `a > b` or a non-finite end is `NaN`.
    ///
    /// Uses the crate RNG ([`crate::reseed_random`] when the `random` feature is on).
    pub fn random_uniform(a: &Self, b: &Self, p: usize, rm: RoundingMode) -> Self {
        if a.is_nan() || b.is_nan() || a.is_inf() || b.is_inf() {
            return NAN;
        }
        match a.compare(b) {
            Some(c) if c > 0 => return dist_nan(),
            Some(0) => {
                let v = a.rounded_to(p, rm);
                return v;
            }
            None => return NAN,
            _ => {}
        }
        let u = random_unit(p, RoundingMode::None);
        let span = ExactNum::sub_ref_body(b, a, p, RoundingMode::None);
        span.mul_body(&u, p, RoundingMode::None).add_body(a, p, rm)
    }

    /// Gaussian \(N(\mu,\sigma^2)\) via Box–Muller at `(p, rm)`.
    ///
    /// `sigma ≤ 0` is `NaN`. This is not [`Self::random_normal`] (mantissa draw).
    pub fn random_gaussian(
        mu: &Self,
        sigma: &Self,
        p: usize,
        rm: RoundingMode,
        cc: &mut Consts,
    ) -> Self {
        if mu.is_nan() || sigma.is_nan() || !finite_pos(sigma) {
            return dist_nan();
        }
        let pw = p.saturating_add(WORD_BIT_SIZE);
        let none = RoundingMode::None;
        let u1 = random_unit_open(pw, none);
        let u2 = random_unit(pw, none);
        let two = ExactNum::from_u8_body(2, pw);
        let r = ExactNum::from_i8_body(-2, pw)
            .mul_body(&u1.ln_body(pw, none, cc), pw, none)
            .sqrt_body(pw, none);
        let theta = two
            .mul_body(&cc.pi_body(pw, none), pw, none)
            .mul_body(&u2, pw, none);
        let (s, _) = theta.sin_cos_body(pw, none, cc);
        let z = r.mul_body(&s, pw, none);
        z.mul_body(sigma, pw, none).add_body(mu, p, rm)
    }

    /// Exponential sample with rate `lambda` (inverse CDF \(-\ln U/\lambda\)).
    ///
    /// `lambda ≤ 0` is `NaN`.
    pub fn random_exponential(lambda: &Self, p: usize, rm: RoundingMode, cc: &mut Consts) -> Self {
        if lambda.is_nan() || !finite_pos(lambda) {
            return dist_nan();
        }
        let pw = p.saturating_add(WORD_BIT_SIZE);
        let none = RoundingMode::None;
        let u = random_unit_open(pw, none);
        u.ln_body(pw, none, cc).neg().div_body(lambda, p, rm)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::common::test_rng::reseed_random;
    use crate::ExactNumArray;

    /// Named sample count for the exponential-mean gold.
    const RANDOM_EXP_MEAN_SAMPLES: usize = 10_000;

    /// Calls `redraw_nonzero(max, …)` on a draw that gives zero for its first `zeros` calls and 1
    /// after that; returns the result and the number of calls.
    fn count_redraws(max: usize, zeros: usize) -> (ExactNum, usize) {
        let mut calls = 0usize;
        let u = redraw_nonzero(max, || {
            calls += 1;
            ExactNum::from_u8(u8::from(calls > zeros), 64)
        });
        (u, calls)
    }

    /// `redraw_nonzero` returns the first non-zero draw, and NaN (`PrecisionRetryExhausted`) after
    /// exactly `max` zero draws instead of drawing on forever (every draw is zero when the
    /// arithmetic under `random_unit` is broken).
    #[test]
    fn redraw_nonzero_is_bounded() {
        let one = ExactNum::from_u8(1, 64);
        let (u, calls) = count_redraws(3, 0);
        assert_eq!((u.compare(&one), calls), (Some(0), 1));
        let (u, calls) = count_redraws(3, 2);
        assert_eq!((u.compare(&one), calls), (Some(0), 3));
        let (u, calls) = count_redraws(3, 3);
        assert_eq!(
            (u.is_nan(), u.err(), calls),
            (true, Some(Error::PrecisionRetryExhausted), 3)
        );
        let (u, calls) = count_redraws(RANDOM_UNIT_REDRAW_MAX, 1000);
        assert_eq!((u.is_nan(), calls), (true, RANDOM_UNIT_REDRAW_MAX));
        let (u, calls) = count_redraws(0, 0);
        assert_eq!((u.is_nan(), calls), (true, 0));
    }

    #[test]
    fn random_dist_plan_golds() -> Result<(), crate::Error> {
        let p = 256;
        let rm = RoundingMode::ToEven;
        let mut cc = Consts::new()?;
        let zero = ExactNum::from_u8(0, p);
        let one = ExactNum::from_u8(1, p);

        reseed_random(1);
        let u = ExactNum::random_uniform(&zero, &one, p, rm);
        assert!(!u.is_negative());
        assert!(matches!(u.compare(&one), Some(c) if c <= 0));
        assert!(!u.is_nan());

        reseed_random(7);
        let g1 = ExactNum::random_gaussian(&zero, &one, p, rm, &mut cc);
        let g2 = ExactNum::random_gaussian(&zero, &one, p, rm, &mut cc);
        reseed_random(7);
        let h1 = ExactNum::random_gaussian(&zero, &one, p, rm, &mut cc);
        let h2 = ExactNum::random_gaussian(&zero, &one, p, rm, &mut cc);
        assert_eq!(g1.compare(&h1), Some(0));
        assert_eq!(g2.compare(&h2), Some(0));

        let p64 = 64;
        let z64 = ExactNum::from_u8(0, p64);
        let o64 = ExactNum::from_u8(1, p64);
        reseed_random(3);
        let n = ExactNum::from_word(RANDOM_EXP_MEAN_SAMPLES as Word, p64);
        let mut sum = ExactNum::from_u8(0, p64);
        for _ in 0..RANDOM_EXP_MEAN_SAMPLES {
            sum = sum.add(
                &ExactNum::random_exponential(&o64, p64, rm, &mut cc),
                p64,
                rm,
            );
        }
        let mean = sum.div(&n, p64, rm);
        let err = mean.sub(&o64, p64, rm).abs();
        let tol = ExactNum::from_u8(1, p64).div(&ExactNum::from_u8(20, p64), p64, rm);
        assert!(matches!(err.compare(&tol), Some(c) if c <= 0));

        reseed_random(11);
        let fill = ExactNumArray::random_fill(
            (100, 100),
            &RandomDist::Normal(ExactNum::from_u8(0, p64), o64),
            p64,
            rm,
            &mut cc,
        )
        .ok_or(crate::Error::InvalidArgument)?;
        assert_eq!(fill.shape(), (100, 100));

        assert!(ExactNum::random_uniform(&one, &zero, p, rm).is_nan());
        assert!(ExactNum::random_gaussian(&zero, &zero, p, rm, &mut cc).is_nan());
        assert!(ExactNum::random_exponential(&z64, p64, rm, &mut cc).is_nan());
        Ok(())
    }
}
