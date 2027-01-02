//! Ball q-analogues (survey rows R122/R123, family `q-analogues`):
//! the q-Pochhammer symbol, the q-factorial and the Gaussian binomial
//! coefficient of `zenith-float-num` `qanalogue.rs`, enclosed over ball
//! `a`/`q` by composition.
//!
//! Semantics. Counts `n`/`k` are exact `u64` discrete inputs, never
//! balls: a count is not a real parameter to enclose over, as with the
//! distribution counts. Every value is a polynomial in `q` (and in
//! `a`), so there is no domain restriction and no branch: `Strict`
//! and `Clip` agree, and an all-reals input encloses to all reals
//! through the arithmetic, except in the constant cases the exact
//! kernel decides first (empty product, exact-zero `a`, `[0]_q!`,
//! `[1]_q!`, `C(n, 0)_q`, `C(n, n)_q`, `C(n, k)_q = 0` for `k > n`),
//! which answer their exact ball at any magnitude. Past the caps
//! (4096 factors, 1024 for the Gaussian Pascal table) the answer is
//! `Resource`.
//!
//! Enclosure. The defining product, the q-number sum and the Pascal
//! recurrence are composed from ball operations at a working width of
//! `prec + 64` (capped at `MAX_PRECISION`, so the ceiling itself
//! answers), then finished at `prec`. The Gaussian binomial never
//! divides, so roots of unity enclose the polynomial value where the
//! q-Pochhammer ratio is `0/0`. Radius is honest by construction; it
//! grows with the factor count and the input widths, and no tightness
//! factor is claimed (the same `q` ball feeds every factor, so
//! correlation is lost, as in the distribution slices).
//!
//! Deferred from R122: q-Zeilberger is symbolic creative telescoping,
//! not a numeric enclosure; it is not in this slice.

use zenith_float_num::ExactNum;

use crate::ball::Ball;
use crate::error::{BoundError, BoundResult};
use crate::mag::Mag;
use crate::policy::DomainPolicy;
use crate::precision::{Precision, MAX_PRECISION, MIN_PRECISION};

/// Guard bits over `prec` for the ball composition (capped at the ceiling).
const GUARD_BITS: Precision = 64;
/// Largest factor count the products build, as the exact kernel.
const MAX_Q_N: u64 = 4096;
/// Largest `n` the Gaussian Pascal table builds, as the exact kernel.
const MAX_GAUSSIAN_N: u64 = 1024;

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

fn resource(op: &'static str, detail: &'static str) -> BoundError {
    BoundError::Resource { op, detail }
}

fn work_prec(prec: Precision) -> Precision {
    prec.saturating_add(GUARD_BITS).min(MAX_PRECISION)
}

/// The exact integer ball `v` at width `wp`.
fn exact_int(v: i64, wp: Precision) -> BoundResult<Ball> {
    Ball::exact(ExactNum::from(v), wp)
}

/// A fresh `Mag` equal to `r`, rebuilt from its canonical parts.
fn mag_again(r: &Mag) -> BoundResult<Mag> {
    match (r.mant(), r.exp()) {
        (Some(m), Some(e)) => Mag::finite(m, e),
        (None, _) | (_, None) => Ok(Mag::infinity()),
    }
}

/// A ball equal to `b`, rebuilt from its public parts so it can feed
/// two ball operations (the first operand of the arithmetic ops is
/// owned).
fn ball_again(b: &Ball) -> BoundResult<Ball> {
    let mid = b.mid().add_full_prec(&ExactNum::from(0i64));
    Ball::from_mid_rad(mid, mag_again(b.rad())?, b.prec())
}

fn is_exact_zero(b: &Ball) -> bool {
    b.mid().is_zero() && b.rad().is_zero()
}

fn finish(part: Ball, prec: Precision) -> BoundResult<Ball> {
    part.add(&exact_int(0, prec)?, prec)
}

impl Ball {
    /// q-Pochhammer symbol `(a; q)_n = prod_{i=0}^{n-1} (1 - a q^i)`
    /// enclosed at `prec`, `self = a`, exact count `n`. The empty
    /// product and an exact-zero `a` answer the exact `1` at any
    /// magnitude.
    ///
    /// # Errors
    /// `InvalidArgument` for a bad `prec` (checked first); `Resource`
    /// for `n` above 4096. No domain restriction: both policies agree.
    pub fn q_pochhammer(
        &self,
        q: &Ball,
        n: u64,
        prec: Precision,
        policy: &DomainPolicy,
    ) -> BoundResult<Ball> {
        let op = "Ball::q_pochhammer";
        check_prec(op, prec)?;
        let _ = policy;
        if n == 0 || is_exact_zero(self) {
            return exact_int(1, prec);
        }
        if n > MAX_Q_N {
            return Err(resource(op, "factor count above 4096"));
        }
        let wp = work_prec(prec);
        let mut acc = exact_int(1, wp)?;
        let mut qpow = exact_int(1, wp)?;
        for _ in 0..n {
            let term = exact_int(1, wp)?.sub(&ball_again(self)?.mul(&qpow, wp)?, wp)?;
            acc = acc.mul(&term, wp)?;
            qpow = qpow.mul(q, wp)?;
        }
        finish(acc, prec)
    }

    /// q-factorial `[n]_q! = prod_{k=1}^{n} [k]_q` enclosed at `prec`,
    /// `self = q`, exact count `n`, q-numbers by their defining sum
    /// `[k]_q = 1 + q + ... + q^{k-1}`. `[0]_q!` and `[1]_q!` answer
    /// the exact `1` at any magnitude.
    ///
    /// # Errors
    /// `InvalidArgument` for a bad `prec` (checked first); `Resource`
    /// for `n` above 4096. No domain restriction: both policies agree.
    pub fn q_factorial(&self, n: u64, prec: Precision, policy: &DomainPolicy) -> BoundResult<Ball> {
        let op = "Ball::q_factorial";
        check_prec(op, prec)?;
        let _ = policy;
        if n <= 1 {
            return exact_int(1, prec);
        }
        if n > MAX_Q_N {
            return Err(resource(op, "factor count above 4096"));
        }
        let wp = work_prec(prec);
        let mut acc = exact_int(1, wp)?;
        let mut qnum = exact_int(0, wp)?;
        let mut qpow = exact_int(1, wp)?;
        for _ in 1..=n {
            qnum = qnum.add(&qpow, wp)?;
            acc = acc.mul(&qnum, wp)?;
            qpow = qpow.mul(self, wp)?;
        }
        finish(acc, prec)
    }

    /// Gaussian binomial coefficient `C(n, k)_q` enclosed at `prec`,
    /// `self = q`, exact counts `n` and `k`, by the Pascal recurrence
    /// `C(n, k)_q = C(n-1, k-1)_q + q^k C(n-1, k)_q` with the
    /// `k <= n/2` symmetry cut. `k > n` answers the exact `0` and
    /// `k = 0` or `k = n` the exact `1`, at any magnitude.
    ///
    /// # Errors
    /// `InvalidArgument` for a bad `prec` (checked first); `Resource`
    /// for `n` above 1024. No domain restriction: both policies agree.
    pub fn gaussian_binomial(
        &self,
        n: u64,
        k: u64,
        prec: Precision,
        policy: &DomainPolicy,
    ) -> BoundResult<Ball> {
        let op = "Ball::gaussian_binomial";
        check_prec(op, prec)?;
        let _ = policy;
        if k > n {
            return exact_int(0, prec);
        }
        if k == 0 || k == n {
            return exact_int(1, prec);
        }
        if n > MAX_GAUSSIAN_N {
            return Err(resource(op, "n above 1024"));
        }
        let wp = work_prec(prec);
        let kk = usize::try_from(k.min(n.saturating_sub(k))).unwrap_or(0);
        let nn = usize::try_from(n).unwrap_or(0);
        let mut qpow: Vec<Ball> = Vec::with_capacity(kk.saturating_add(1));
        qpow.push(exact_int(1, wp)?);
        while qpow.len() <= kk {
            let next = match qpow.last() {
                Some(last) => ball_again(last)?.mul(self, wp)?,
                None => exact_int(1, wp)?,
            };
            qpow.push(next);
        }
        let mut row: Vec<Ball> = Vec::with_capacity(kk.saturating_add(1));
        for _ in 0..=kk {
            row.push(exact_int(0, wp)?);
        }
        if let Some(first) = row.first_mut() {
            *first = exact_int(1, wp)?;
        }
        for m in 1..=nn {
            let top = m.min(kk);
            let mut prev = exact_int(1, wp)?;
            for (j, slot) in row
                .iter_mut()
                .enumerate()
                .take(top.saturating_add(1))
                .skip(1)
            {
                let old = core::mem::replace(slot, exact_int(0, wp)?);
                let qp = match qpow.get(j) {
                    Some(v) => ball_again(v)?,
                    None => exact_int(1, wp)?,
                };
                let next = prev.add(&qp.mul(&old, wp)?, wp)?;
                prev = old;
                *slot = next;
            }
        }
        match row.into_iter().last() {
            Some(v) => finish(v, prec),
            None => exact_int(0, prec),
        }
    }
}
