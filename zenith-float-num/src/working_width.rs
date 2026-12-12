//! Working-width forms of the precision-taking [`ExactNum`] operations that `zenith-float-bound` calls above the
//! ceiling. Not application API (`#[doc(hidden)]`, like `macro_util`).
//!
//! Outside the stability promise: this module is for `zenith-float-bound` only. Its items may change or be removed in
//! any release, including a patch release, without a deprecation period; applications must not use it.
//!
//! A ball operation checks its caller's precision once, at its public entry, against `MIN_PRECISION..=MAX_PRECISION`,
//! and then works some guard bits wider (`prec + 64 + ...`). Near the ceiling that width lies above `MAX_PRECISION`,
//! which the public operations refuse. Each form here is the public operation's unchanged body, so it computes what the
//! public operation computes, at any width up to `MAX_WORKING_WIDTH`.

use crate::{Error, ExactNum, Exponent, RoundingMode};

/// The widest working width (`2^60 - 1`, the bound on every internal working width; the bodies refuse a wider one).
pub const MAX_WORKING_WIDTH: usize = crate::defs::MAX_INTERNAL_WORKING_WIDTH;

/// The bodies of [`ExactNum`] operations, for a working width `p` in `1..=MAX_WORKING_WIDTH`.
pub trait WorkingWidth: Sized {
    /// The body of [`ExactNum::new`].
    fn new_w(p: usize) -> Self;
    /// The body of [`ExactNum::add`].
    fn add_w(self, d2: &Self, p: usize, rm: RoundingMode) -> Self;
    /// The body of [`ExactNum::sub`].
    fn sub_w(self, d2: &Self, p: usize, rm: RoundingMode) -> Self;
    /// The body of [`ExactNum::mul`].
    fn mul_w(self, d2: &Self, p: usize, rm: RoundingMode) -> Self;
    /// The body of [`ExactNum::div`].
    fn div_w(self, d2: &Self, p: usize, rm: RoundingMode) -> Self;
    /// The body of [`ExactNum::div_exact`].
    ///
    /// # Errors
    /// As [`ExactNum::div_exact`], with `InvalidArgument` for a width outside `1..=MAX_WORKING_WIDTH`.
    fn div_exact_w(&self, d2: &Self, p: usize) -> Result<Option<Self>, Error>;
    /// The body of [`ExactNum::ldexp`].
    fn ldexp_w(self, n: Exponent, p: usize, rm: RoundingMode) -> Self;
    /// The body of [`ExactNum::sqrt`].
    fn sqrt_w(&self, p: usize, rm: RoundingMode) -> Self;
}

impl WorkingWidth for ExactNum {
    fn new_w(p: usize) -> Self {
        Self::new_body(p)
    }

    fn add_w(self, d2: &Self, p: usize, rm: RoundingMode) -> Self {
        self.add_body(d2, p, rm)
    }

    fn sub_w(self, d2: &Self, p: usize, rm: RoundingMode) -> Self {
        self.sub_body(d2, p, rm)
    }

    fn mul_w(self, d2: &Self, p: usize, rm: RoundingMode) -> Self {
        self.mul_body(d2, p, rm)
    }

    fn div_w(self, d2: &Self, p: usize, rm: RoundingMode) -> Self {
        self.div_body(d2, p, rm)
    }

    fn div_exact_w(&self, d2: &Self, p: usize) -> Result<Option<Self>, Error> {
        self.div_exact_body(d2, p)
    }

    fn ldexp_w(self, n: Exponent, p: usize, rm: RoundingMode) -> Self {
        self.ldexp_body(n, p, rm)
    }

    fn sqrt_w(&self, p: usize, rm: RoundingMode) -> Self {
        self.sqrt_body(p, rm)
    }
}

#[cfg(test)]
mod tests {
    use super::{WorkingWidth, MAX_WORKING_WIDTH};
    use crate::{Error, ExactNum, Exponent, RoundingMode, MAX_PRECISION};

    /// A working width the public operations refuse.
    const W: usize = MAX_PRECISION + 64;

    /// `-(p + k)` as an exponent.
    fn neg_exp(p: usize, k: Exponent) -> Exponent {
        Exponent::try_from(p).map_or(Exponent::MIN, |e| -e - k)
    }

    fn one() -> ExactNum {
        ExactNum::from(1i64)
    }

    /// `T = 2^-(MAX_PRECISION + 10)`: `1 + T` needs `MAX_PRECISION + 11` bits, more than the ceiling, fewer than `W`.
    fn tiny() -> ExactNum {
        one().ldexp(neg_exp(MAX_PRECISION, 10), 64, RoundingMode::None)
    }

    /// `1 + T`, exact.
    fn one_plus() -> ExactNum {
        one().add_full_prec(&tiny())
    }

    fn equal(got: &ExactNum, want: &ExactNum, what: &str) -> Result<(), String> {
        if got.is_nan() || got.inexact() || !got.sub_full_prec(want).is_zero() {
            return Err(format!("{what}: got {got:?}"));
        }
        Ok(())
    }

    fn refused(got: &ExactNum, what: &str) -> Result<(), String> {
        if got.err() != Some(Error::InvalidArgument) {
            return Err(format!(
                "{what}: the public form should refuse {W}, got {got:?}"
            ));
        }
        Ok(())
    }

    #[test]
    fn forms_compute_where_the_public_operations_refuse() -> Result<(), String> {
        let rm = RoundingMode::ToEven;
        refused(&ExactNum::new(W), "new")?;
        let z = ExactNum::new_w(W);
        let bits = z
            .mantissa_digits()
            .map_or(0, |d| d.len().saturating_mul(64));
        if z.is_nan() || !z.is_zero() || bits < W {
            return Err(format!("new_w: {z:?}"));
        }
        refused(&one().add(&tiny(), W, rm), "add")?;
        equal(&one().add_w(&tiny(), W, rm), &one_plus(), "add_w")?;
        refused(&one_plus().sub(&tiny(), W, rm), "sub")?;
        equal(&one_plus().sub_w(&tiny(), W, rm), &one(), "sub_w")?;
        refused(&one_plus().mul(&one(), W, rm), "mul")?;
        equal(&one_plus().mul_w(&one(), W, rm), &one_plus(), "mul_w")?;
        refused(&one_plus().div(&one(), W, rm), "div")?;
        equal(&one_plus().div_w(&one(), W, rm), &one_plus(), "div_w")?;
        refused(&one_plus().ldexp(1, W, rm), "ldexp")?;
        equal(
            &one_plus().ldexp_w(1, W, rm),
            &one_plus().add_full_prec(&one_plus()),
            "ldexp_w",
        )?;
        let sq = one_plus().mul_full_prec(&one_plus());
        refused(&sq.sqrt(W, rm), "sqrt")?;
        equal(&sq.sqrt_w(W, rm), &one_plus(), "sqrt_w")?;
        match one_plus().div_exact(&one(), W) {
            Err(Error::InvalidArgument) => {}
            other => return Err(format!("div_exact should refuse {W}, got {other:?}")),
        }
        match one_plus().div_exact_w(&one(), W) {
            Ok(Some(q)) => equal(&q, &one_plus(), "div_exact_w"),
            other => Err(format!("div_exact_w: {other:?}")),
        }
    }

    #[test]
    fn forms_round_at_the_working_width() -> Result<(), String> {
        // 1 + T rounded at the ceiling is 1 (ToZero); at W it is kept.
        let at_max = one().add(&tiny(), MAX_PRECISION, RoundingMode::ToZero);
        let same = one().add_w(&tiny(), MAX_PRECISION, RoundingMode::ToZero);
        if !same.sub_full_prec(&at_max).is_zero() || !same.sub_full_prec(&one()).is_zero() {
            return Err(format!("add_w at the ceiling: {same:?}"));
        }
        let third = one().div_w(&ExactNum::from(3i64), W, RoundingMode::ToZero);
        // 1/3 ToZero at W bits: 0 < 1 - 3q < 2^-(W - 2).
        let err = one().sub_full_prec(&third.mul_full_prec(&ExactNum::from(3i64)));
        let bound = one().ldexp(neg_exp(W, -2), 64, RoundingMode::None);
        if !third.inexact()
            || err.is_zero()
            || err.is_negative()
            || err.abs_cmp(&bound).is_none_or(|c| c >= 0)
        {
            return Err(format!("div_w 1/3 at {W}: error {err:?}"));
        }
        Ok(())
    }

    #[test]
    fn div_exact_form_refuses_outside_the_working_range() -> Result<(), String> {
        for p in [0, MAX_WORKING_WIDTH + 1] {
            match one().div_exact_w(&one(), p) {
                Err(Error::InvalidArgument) => {}
                other => return Err(format!("div_exact_w at {p}: {other:?}")),
            }
        }
        Ok(())
    }
}
