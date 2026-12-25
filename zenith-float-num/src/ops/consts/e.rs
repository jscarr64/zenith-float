// Derived from astro-float (https://github.com/stencillogic/astro-float),
// Copyright (c) 2022 stencillogic, MIT License.
//! Euler's number

use crate::common::consts::ONE;
use crate::common::util::{bump_prec_retry, log2_floor, round_p};
use crate::defs::Error;
use crate::num::ExactNumNumber;
use crate::{RoundingMode, WORD_BIT_SIZE};

fn pq(a: usize, b: usize) -> Result<(ExactNumNumber, ExactNumNumber), Error> {
    if a == b - 1 {
        let q = ExactNumNumber::from_usize(b)?;
        let p = ExactNumNumber::from_word(1, 1)?;

        Ok((p, q))
    } else {
        let m = (a + b) / 2;

        let (pa, qa) = pq(a, m)?;
        let (pb, qb) = pq(m, b)?;

        let q = qa.mul_full_prec(&qb)?;
        let n0 = pa.mul_full_prec(&qb)?;
        let p = n0.add_full_prec(&pb)?;

        Ok((p, q))
    }
}

/// Merge the cached interval `[0, m)` with `[m, b)`; `b` is the exact term count wanted.
fn pqr_inc(
    pa: &ExactNumNumber,
    qa: &ExactNumNumber,
    m: usize,
    b: usize,
) -> Result<(ExactNumNumber, ExactNumNumber, usize), Error> {
    let (pb, qb) = pq(m, b)?;

    let q = qa.mul_full_prec(&qb)?;
    let n0 = pa.mul_full_prec(&qb)?;
    let p = n0.add_full_prec(&pb)?;

    Ok((p, q, b))
}

/// Holds value of currently computed e.
#[derive(Debug)]
pub struct ECache {
    b: usize,
    pk: ExactNumNumber,
    qk: ExactNumNumber,
    val: ExactNumNumber,
}

impl ECache {
    fn calc_e(p: &ExactNumNumber, q: &ExactNumNumber) -> Result<ExactNumNumber, Error> {
        // 1 + pk / qk
        let prec = p.mantissa_max_bit_len().max(q.mantissa_max_bit_len());
        let f0 = p.div(q, prec, RoundingMode::None)?;
        f0.add(&ONE, prec, RoundingMode::None)
    }

    pub fn new() -> Result<Self, Error> {
        // initial precision is large enough, as b_factor() requires it.
        let (p01, q01) = pq(0, 64)?;

        let val = Self::calc_e(&p01, &q01)?;

        Ok(ECache {
            b: 64,
            pk: p01,
            qk: q01,
            val,
        })
    }

    /// Bits currently stored in the series cache.
    pub(crate) fn cached_bit_len(&self) -> usize {
        self.val.mantissa_max_bit_len()
    }

    fn b_factor(x: usize) -> usize {
        // If we compute n elements of the series 1 + 1/1! + 1/2! + ...
        // then 1/(n!) is greater than the remaining terms: sum(1/(k!)), k = n+1 .. +inf
        // (we can see it if we divide sum(1/(k!)) by 1/(n!)).
        // So, for n terms the error is less than 1/(n!).
        // Let p be the precision we need.
        // From Stirling's approximation: 1/(n!) < (e/n)^n.
        // From (e/n)^n < 1/(2^p) follows simplified, but more strict, inequality n*(log2(n) - 2) > p.
        // Assume n = p / log2(p) - log2(log2(p)), and substitute in the inequality above,
        // then for large enough p the inequality is true.
        let ln = log2_floor(x);
        let lln = log2_floor(ln);

        // to give higher estimate log2_floor is used,
        // and 3 is an empirical adjustment.
        x / (ln - lln - 3)
    }

    /// Return value of e with precision k.
    pub(crate) fn for_prec(&mut self, k: usize, rm: RoundingMode) -> Result<ExactNumNumber, Error> {
        let mut p_inc = WORD_BIT_SIZE;
        let mut p_wrk = round_p(k) + p_inc;

        loop {
            let kext = Self::b_factor(p_wrk);

            if self.b > kext {
                let mut ret = self.val.clone()?;

                if ret.try_set_precision(k, rm, p_wrk)? {
                    return Ok(ret);
                }

                bump_prec_retry(&mut p_wrk, &mut p_inc, k)?;
            }

            // Grow the cache to max(kext + 1, 2 * b) terms in one merge, as in pi.rs: doubling
            // alone overshoots a large jump by up to 2x the terms needed, while the 2 * b floor
            // keeps the amortized doubling for gradual growth. The invariant b > kext is unchanged.
            let bb = (kext + 1).max(self.b * 2);
            let (pk, qk, bb) = pqr_inc(&self.pk, &self.qk, self.b, bb)?;

            self.val = Self::calc_e(&pk, &qk)?;

            self.pk = pk;
            self.qk = qk;
            self.b = bb;
        }
    }
}

#[cfg(test)]
mod tests {

    use super::*;
    use crate::{RoundingMode, Sign};

    #[test]
    #[cfg(target_pointer_width = "32")]
    fn test_e_const() -> Result<(), crate::Error> {
        let mut e = ECache::new()?;
        let c = e.for_prec(320, RoundingMode::ToEven)?;
        //println!("{:?}", c);
        let r = ExactNumNumber::from_raw_parts(
            &[
                614153977, 3432226254, 342111227, 2850108993, 3459069589, 3636053379, 658324721,
                2950452768, 2730183322, 2918732888,
            ],
            320,
            Sign::Pos,
            2,
            false,
        )?;
        assert!(c.cmp(&r) == 0);
        Ok(())
    }

    #[test]
    #[cfg(not(target_pointer_width = "32"))]
    fn test_e_const() -> Result<(), crate::Error> {
        let mut e = ECache::new()?;
        let c = e.for_prec(320, RoundingMode::ToEven)?;
        //println!("{:?}", c);
        let r = ExactNumNumber::from_raw_parts(
            &[
                14741299514016743161,
                12241124915312604155,
                15616730352774362773,
                12672098147611000049,
                12535862302449814170,
            ],
            320,
            Sign::Pos,
            2,
            false,
        )?;
        assert!(c.cmp(&r) == 0);
        Ok(())
    }
}
