//! q-analogues (survey rows R122/R123, family `q-analogues`): the
//! q-Pochhammer symbol, the q-factorial and the Gaussian binomial
//! coefficient, as real kernels on [`ExactNum`].
//!
//! Definitions (the standard finite forms; every value here is a
//! polynomial in `q`, so there is no convergence region and no branch):
//!
//! - `(a; q)_n = prod_{i=0}^{n-1} (1 - a q^i)`, `self = a`;
//! - `[n]_q! = prod_{k=1}^{n} [k]_q` with the q-number
//!   `[k]_q = 1 + q + ... + q^{k-1}` (so `[k]_1 = k` and `[n]_1! = n!`),
//!   `self = q`;
//! - the Gaussian binomial `C(n, k)_q`, `self = q`, by the Pascal
//!   recurrence `C(n, k)_q = C(n-1, k-1)_q + q^k C(n-1, k)_q`, never by
//!   the q-Pochhammer ratio: the recurrence is the polynomial itself,
//!   so roots of unity (where the ratio is `0/0`, e.g. `q = -1`) answer
//!   their polynomial value.
//!
//! Counts `n`/`k` are exact `u64` discrete inputs, never reals. The
//! exact answers are decided before the resource caps, so they answer
//! at any magnitude: an empty product is `1`, `(0; q)_n = 1`,
//! `[0]_q! = [1]_q! = 1`, `C(n, 0)_q = C(n, n)_q = 1` and
//! `C(n, k)_q = 0` for `k > n`. A NaN argument keeps its error tag. An
//! infinite argument in a non-constant case is
//! `NaN(InvalidArgument)`: the polynomial has no single limit there.
//! Past the caps ([`MAX_Q_N`] factors, [`MAX_GAUSSIAN_N`] for the
//! quadratic Pascal table) the result is `NaN(MemoryAllocation)`, a
//! resource refusal, never a wrong value.
//!
//! Accuracy is working-precision: the products and the Pascal table
//! are evaluated at `p + 128` bits and rounded once to the word width
//! at or above `p` under `rm`; 32 lost bits against the largest
//! intermediate magnitude, no correct-rounding claim. The q-number
//! enters as its defining sum, so `q` near `1` does not cancel.
//!
//! Deferred from R122: q-Zeilberger is a symbolic summation algorithm
//! (creative telescoping over q-hypergeometric terms), not a numeric
//! kernel; it is not in this slice and no part of it is approximated
//! here.

use alloc::vec::Vec;

use crate::defs::Error;
use crate::defs::RoundingMode;
use crate::defs::WORD_BIT_SIZE;
use crate::ExactNum;

/// Guard bits over the caller's precision for the products and table.
const GUARD_BITS: usize = 128;

/// Largest factor count the q-Pochhammer / q-factorial products build.
const MAX_Q_N: u64 = 4096;

/// Largest `n` the Gaussian binomial Pascal table builds (the table is
/// quadratic in `n` before the `k <= n/2` symmetry cut).
const MAX_GAUSSIAN_N: u64 = 1024;

fn nan(err: Error) -> ExactNum {
    ExactNum::nan(Some(err))
}

fn zero_at(p: usize) -> ExactNum {
    ExactNum::from_u8_body(0, p)
}

fn one_at(p: usize) -> ExactNum {
    ExactNum::from_u8_body(1, p)
}

/// One value rounded once to the word width at or above `p` under `rm`.
fn finish(mut y: ExactNum, p: usize, rm: RoundingMode) -> ExactNum {
    let w = WORD_BIT_SIZE.max(1);
    let _ = y.set_precision_body(p.div_ceil(w).saturating_mul(w), rm);
    y
}

/// The NaN tag to propagate, if either argument is NaN.
fn nan_tag(a: &ExactNum, q: &ExactNum) -> Option<Error> {
    if a.is_nan() {
        Some(a.err().unwrap_or(Error::InvalidArgument))
    } else if q.is_nan() {
        Some(q.err().unwrap_or(Error::InvalidArgument))
    } else {
        None
    }
}

impl ExactNum {
    /// q-Pochhammer symbol `(a; q)_n = prod_{i=0}^{n-1} (1 - a q^i)`,
    /// `self = a`, exact count `n`. The empty product (`n = 0`) and
    /// `a = 0` are the exact `1` at any magnitude; a NaN argument keeps
    /// its tag; an infinite `a` or `q` in a non-constant case is
    /// `NaN(InvalidArgument)`; `n` above 4096 is
    /// `NaN(MemoryAllocation)`.
    ///
    /// # Precision
    ///
    /// - Algorithm: the defining product at `p + 128` bits, `q^i`
    ///   carried iteratively.
    /// - Bound: working precision, 32 lost bits against the largest
    ///   intermediate magnitude; no correct-rounding claim.
    /// - MPFR oracle: no (mpmath product golds; GNU MPFR has no
    ///   q-Pochhammer symbol).
    ///
    /// Accuracy: working-precision, 32 bits
    pub fn q_pochhammer(&self, q: &Self, n: u64, p: usize, rm: RoundingMode) -> Self {
        if !crate::defs::precision_in_range(p) {
            return crate::defs::Refuse::refused();
        }
        if let Some(err) = nan_tag(self, q) {
            return nan(err);
        }
        if n == 0 || self.is_zero() {
            return finish(one_at(p), p, rm);
        }
        if self.is_inf() || q.is_inf() {
            return nan(Error::InvalidArgument);
        }
        if n > MAX_Q_N {
            return nan(Error::MemoryAllocation);
        }
        let wp = p.saturating_add(GUARD_BITS);
        let none = RoundingMode::None;
        let mut acc = one_at(wp);
        let mut qpow = one_at(wp);
        for _ in 0..n {
            let term = ExactNum::sub_ref_body(
                &one_at(wp),
                &ExactNum::mul_ref_body(self, &qpow, wp, none),
                wp,
                none,
            );
            acc = acc.mul_body(&term, wp, none);
            qpow = qpow.mul_body(q, wp, none);
        }
        finish(acc, p, rm)
    }

    /// q-factorial `[n]_q! = prod_{k=1}^{n} [k]_q`, `self = q`, exact
    /// count `n`, with the q-number `[k]_q = 1 + q + ... + q^{k-1}`
    /// (so `q = 1` is the ordinary factorial and `q = 0` is `1`).
    /// `[0]_q!` and `[1]_q!` are the exact `1` at any magnitude; a NaN
    /// `q` keeps its tag; an infinite `q` for `n >= 2` is
    /// `NaN(InvalidArgument)`; `n` above 4096 is
    /// `NaN(MemoryAllocation)`.
    ///
    /// # Precision
    ///
    /// - Algorithm: q-numbers by their defining sum and the defining
    ///   product, at `p + 128` bits; no `1 - q` denominator, so `q`
    ///   near `1` does not cancel.
    /// - Bound: working precision, 32 lost bits against the largest
    ///   intermediate magnitude; no correct-rounding claim.
    /// - MPFR oracle: no (mpmath product golds; GNU MPFR has no
    ///   q-factorial).
    ///
    /// Accuracy: working-precision, 32 bits
    pub fn q_factorial(&self, n: u64, p: usize, rm: RoundingMode) -> Self {
        if !crate::defs::precision_in_range(p) {
            return crate::defs::Refuse::refused();
        }
        if self.is_nan() {
            return nan(self.err().unwrap_or(Error::InvalidArgument));
        }
        if n <= 1 {
            return finish(one_at(p), p, rm);
        }
        if self.is_inf() {
            return nan(Error::InvalidArgument);
        }
        if n > MAX_Q_N {
            return nan(Error::MemoryAllocation);
        }
        let wp = p.saturating_add(GUARD_BITS);
        let none = RoundingMode::None;
        let mut acc = one_at(wp);
        let mut qnum = zero_at(wp);
        let mut qpow = one_at(wp);
        for _ in 1..=n {
            qnum = qnum.add_body(&qpow, wp, none);
            acc = acc.mul_body(&qnum, wp, none);
            qpow = qpow.mul_body(self, wp, none);
        }
        finish(acc, p, rm)
    }

    /// Gaussian binomial coefficient `C(n, k)_q`, `self = q`, exact
    /// counts `n` and `k`: the q-analogue of the binomial coefficient,
    /// a polynomial in `q` with `C(n, k)_1` the ordinary binomial
    /// coefficient. `k > n` is the exact `0` and `k = 0` or `k = n`
    /// the exact `1`, at any magnitude; a NaN `q` keeps its tag; an
    /// infinite `q` in a non-constant case is
    /// `NaN(InvalidArgument)`; `n` above 1024 is
    /// `NaN(MemoryAllocation)`.
    ///
    /// # Precision
    ///
    /// - Algorithm: the Pascal recurrence
    ///   `C(n, k)_q = C(n-1, k-1)_q + q^k C(n-1, k)_q` at `p + 128`
    ///   bits with the `k <= n/2` symmetry cut; never the
    ///   q-Pochhammer ratio, so roots of unity answer the polynomial
    ///   value where the ratio is `0/0`.
    /// - Bound: working precision, 32 lost bits against the largest
    ///   intermediate magnitude; no correct-rounding claim.
    /// - MPFR oracle: no (mpmath golds; GNU MPFR has no Gaussian
    ///   binomial coefficient).
    ///
    /// Accuracy: working-precision, 32 bits
    pub fn gaussian_binomial(&self, n: u64, k: u64, p: usize, rm: RoundingMode) -> Self {
        if !crate::defs::precision_in_range(p) {
            return crate::defs::Refuse::refused();
        }
        if self.is_nan() {
            return nan(self.err().unwrap_or(Error::InvalidArgument));
        }
        if k > n {
            return finish(zero_at(p), p, rm);
        }
        if k == 0 || k == n {
            return finish(one_at(p), p, rm);
        }
        if self.is_inf() {
            return nan(Error::InvalidArgument);
        }
        if n > MAX_GAUSSIAN_N {
            return nan(Error::MemoryAllocation);
        }
        let wp = p.saturating_add(GUARD_BITS);
        let none = RoundingMode::None;
        let kk = usize::try_from(k.min(n - k)).unwrap_or(0);
        let nn = usize::try_from(n).unwrap_or(0);
        // q^j for j = 0..=kk, carried once for the whole table.
        let mut qpow: Vec<ExactNum> = Vec::with_capacity(kk + 1);
        qpow.push(one_at(wp));
        for j in 1..=kk {
            let next = ExactNum::mul_ref_body(&qpow[j - 1], self, wp, none);
            qpow.push(next);
        }
        // Pascal rows C(m, j)_q for j = 0..=kk, one row at a time.
        let mut row: Vec<ExactNum> = Vec::with_capacity(kk + 1);
        for _ in 0..=kk {
            row.push(zero_at(wp));
        }
        row[0] = one_at(wp);
        for m in 1..=nn {
            let top = m.min(kk);
            let mut prev = one_at(wp);
            for j in 1..=top {
                let old = core::mem::replace(&mut row[j], zero_at(wp));
                let next = ExactNum::add_ref_body(
                    &prev,
                    &ExactNum::mul_ref_body(&qpow[j], &old, wp, none),
                    wp,
                    none,
                );
                prev = old;
                row[j] = next;
            }
        }
        finish(core::mem::replace(&mut row[kk], zero_at(wp)), p, rm)
    }
}
