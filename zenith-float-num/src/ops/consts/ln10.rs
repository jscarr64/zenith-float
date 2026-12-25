// Derived from astro-float (https://github.com/stencillogic/astro-float),
// Copyright (c) 2022 stencillogic, MIT License.
//! ln(10)

use crate::common::consts::ONE;
use crate::common::util::bump_prec_retry;
use crate::common::util::reserve_probe;
use crate::common::util::round_p;
use crate::defs::Error;
use crate::num::ExactNumNumber;
use crate::{RoundingMode, WORD_BIT_SIZE};

fn pqr(a: usize, b: usize) -> Result<(ExactNumNumber, ExactNumNumber, ExactNumNumber), Error> {
    if a == b - 1 {
        let p = ExactNumNumber::from_word(81, 1)?;
        let q = ExactNumNumber::from_usize((2 * b + 1) * 121)?;
        let r = ExactNumNumber::from_usize((2 * b + 1) * 81)?;

        Ok((p, q, r))
    } else {
        let m = (a + b) / 2;

        let (pa, qa, ra) = pqr(a, m)?;
        let (pb, qb, rb) = pqr(m, b)?;

        let pq = pa.mul_full_prec(&qb)?;
        let pr = pb.mul_full_prec(&ra)?;

        let p = pq.add_full_prec(&pr)?;
        let q = qa.mul_full_prec(&qb)?;
        let r = ra.mul_full_prec(&rb)?;

        Ok((p, q, r))
    }
}

/// Merge the cached interval `[0, m)` with `[m, b)`; `b` is the exact term count wanted.
fn pqr_inc(
    pa: &ExactNumNumber,
    qa: &ExactNumNumber,
    ra: &ExactNumNumber,
    m: usize,
    b: usize,
) -> Result<(ExactNumNumber, ExactNumNumber, ExactNumNumber, usize), Error> {
    let (pb, qb, rb) = pqr(m, b)?;

    let pq = pa.mul_full_prec(&qb)?;
    let pr = pb.mul_full_prec(ra)?;

    let p_ret = pq.add_full_prec(&pr)?;
    let q_ret = qa.mul_full_prec(&qb)?;
    let r_ret = ra.mul_full_prec(&rb)?;

    Ok((p_ret, q_ret, r_ret, b))
}

/// Holds value of currently computed ln(10).
#[derive(Debug)]
pub struct Ln10Cache {
    b: usize,
    pk: ExactNumNumber,
    qk: ExactNumNumber,
    rk: ExactNumNumber,
    val: ExactNumNumber,
}

impl Ln10Cache {
    pub fn new() -> Result<Self, Error> {
        let (p01, q01, r01) = pqr(0, 1)?;

        let val = Self::calc_ln10(&p01, &q01)?;

        Ok(Ln10Cache {
            b: 1,
            pk: p01,
            qk: q01,
            rk: r01,
            val,
        })
    }

    /// Bits currently stored in the series cache.
    pub(crate) fn cached_bit_len(&self) -> usize {
        self.val.mantissa_max_bit_len()
    }

    fn calc_ln10(p: &ExactNumNumber, q: &ExactNumNumber) -> Result<ExactNumNumber, Error> {
        // 18 * (1 + p / q) / 11
        let prec = p.mantissa_max_bit_len().max(q.mantissa_max_bit_len());
        let mut val = p.div(q, prec, crate::RoundingMode::None)?;
        val = val.add(&ONE, prec, crate::RoundingMode::None)?;
        let f0 = ExactNumNumber::from_word(18, 1)?;
        let f1 = ExactNumNumber::from_word(11, 1)?;
        val = val.mul(&f0, prec, crate::RoundingMode::None)?;
        val.div(&f1, prec, crate::RoundingMode::None)
    }

    /// Return value of ln(10) with precision k (calculate if needed).
    pub(crate) fn for_prec(&mut self, k: usize, rm: RoundingMode) -> Result<ExactNumNumber, Error> {
        let mut p_inc = WORD_BIT_SIZE;
        let mut p_wrk = round_p(k) + p_inc;
        // Series terms for k bits: k·1.728 + 4, in u128 so no valid k overflows (a valid precision is never
        // InvalidArgument); a width this machine cannot hold is MemoryAllocation before the series starts.
        let kext = usize::try_from(
            u128::try_from(k).map_err(|_| Error::MemoryAllocation)? * 1728 / 1000 + 4,
        )
        .map_err(|_| Error::MemoryAllocation)?;
        reserve_probe(p_wrk)?;

        loop {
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
            let (pk, qk, rk, bb) = pqr_inc(&self.pk, &self.qk, &self.rk, self.b, bb)?;

            self.val = Self::calc_ln10(&pk, &qk)?;

            self.pk = pk;
            self.qk = qk;
            self.rk = rk;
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
    fn test_ln10_const() -> Result<(), crate::Error> {
        let mut ln10 = Ln10Cache::new()?;
        let c = ln10.for_prec(320, RoundingMode::ToEven)?;
        //println!("{:?}", c.fp3(crate::Radix::Dec, RoundingMode::None));
        let r = ExactNumNumber::from_raw_parts(
            &[
                2980581469, 2519663319, 32517490, 2210799234, 3663591694, 3801083129, 2194868776,
                3931559467, 2863180822, 2472381917,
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
    fn test_ln10_const() -> Result<(), crate::Error> {
        let mut ln10 = Ln10Cache::new()?;
        let c = ln10.for_prec(320, RoundingMode::ToEven)?;
        //println!("{:?}", c);
        let r = ExactNumNumber::from_raw_parts(
            &[
                10821871555016396893,
                9495310408084368754,
                16325527732095940878,
                16885919335239060008,
                10618799479599967254,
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
