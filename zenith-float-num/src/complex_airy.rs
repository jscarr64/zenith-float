//! Complex Airy \(\mathrm{Ai}\) / \(\mathrm{Bi}\).
//!
//! Software-limb [`ExactComplex`] arithmetic. The real line uses the real
//! kernels. Off the real axis the Taylor pair is used for small \(\lvert z\rvert\);
//! large \(\lvert z\rvert\) uses the decaying/growing asymptotic in
//! \(\lvert\mathrm{arg}\,z\rvert\le 2\pi/3\) (Ai) or \(\pi/3\) (Bi), otherwise
//! the \(\omega\)-connection. The real series is not evaluated at \(\lvert z\rvert\).

use crate::common::util::round_p;
use crate::complex_special::half_c;
use crate::complex_special::nan_pair;
use crate::complex_special::neg_c;
use crate::complex_special::pi_c;
use crate::complex_special::term_negligible;
use crate::complex_special::two_c;
use crate::complex_special::typed_nan_pair;
use crate::complex_special::ziv_complex;
use crate::Consts;
use crate::Error;
use crate::ExactComplex;
use crate::ExactNum;
use crate::RoundingMode;
use core::ops::Neg;

/// \(\lvert z\rvert\) below this uses the Taylor pair \((f,g)\).
const AIRY_SERIES_THRESHOLD: u32 = 8;

/// `|ξ| = (2/3)|z|^{3/2}` to 64 bits.
fn xi_abs(z: &ExactComplex) -> ExactNum {
    let a = z.abs_body(64, RoundingMode::None);
    let two_thirds = ExactNum::from_u8_body(2, 64).div_body(
        &ExactNum::from_u8_body(3, 64),
        64,
        RoundingMode::None,
    );
    a.sqrt_body(64, RoundingMode::None)
        .mul_body(&a, 64, RoundingMode::None)
        .mul_body(&two_thirds, 64, RoundingMode::None)
}

/// The asymptotic expansions' smallest term is about \(e^{-2\lvert\xi\rvert}\) (2.885|ξ| bits),
/// so they are used only when \(\lvert\xi\rvert \ge 0.35(p+112)\) (covering the Ziv guard bits).
/// Below that (and always for `|z| < AIRY_SERIES_THRESHOLD`) the Taylor pair is used with
/// [`airy_series_guard`] extra bits. (The fixed switch at |z| = 8 gave about 64 correct bits at
/// z = 0.001 + 10i.)
fn use_airy_series(z: &ExactComplex, dest_p: usize) -> bool {
    if abs_below(z, AIRY_SERIES_THRESHOLD, dest_p) {
        return true;
    }
    let t = dest_p.saturating_add(112).saturating_mul(35) / 100;
    let t = ExactNum::from_u32_body(t.min(u32::MAX as usize) as u32, 64);
    matches!(xi_abs(z).compare(&t), Some(c) if c < 0)
}

/// Taylor terms reach \(\approx e^{\lvert\xi\rvert}\) while Ai can be \(\approx e^{-\lvert\xi\rvert}\):
/// `3·2^e + 16` guard bits with `|ξ| < 2^e`.
fn airy_series_guard(z: &ExactComplex) -> usize {
    match xi_abs(z).exponent() {
        Some(e) if e > 0 => (3usize << (e as u32).min(40)) + 16,
        _ => 16,
    }
}

fn abs_below(z: &ExactComplex, bound: u32, p: usize) -> bool {
    let a = z.abs_body(p, RoundingMode::None);
    let b = ExactNum::from_u32_body(bound, p);
    matches!(a.compare(&b), Some(c) if c < 0)
}

fn arg_abs_le(z: &ExactComplex, bound: &ExactNum, p: usize, cc: &mut Consts) -> bool {
    let a = z.arg_body(p, RoundingMode::None, cc).abs();
    matches!(a.compare(bound), Some(c) if c <= 0)
}

fn omega_pair(p: usize) -> (ExactComplex, ExactComplex) {
    let half =
        ExactNum::from_u8_body(1, p).div_body(&ExactNum::from_u8_body(2, p), p, RoundingMode::None);
    let s3h = ExactNum::from_u8_body(3, p)
        .sqrt_body(p, RoundingMode::None)
        .mul_body(&half, p, RoundingMode::None);
    let re = half.neg();
    (
        ExactComplex::new(re.clone(), s3h.clone()),
        ExactComplex::new(re, s3h.neg()),
    )
}

fn exp_i_pi_6(p: usize, cc: &mut Consts) -> (ExactComplex, ExactComplex) {
    let a = cc.pi_body(p, RoundingMode::None).div_body(
        &ExactNum::from_u8_body(6, p),
        p,
        RoundingMode::None,
    );
    let (s, c) = a.sin_cos_body(p, RoundingMode::None, cc);
    (
        ExactComplex::new(c.clone(), s.clone()),
        ExactComplex::new(c, s.neg()),
    )
}

fn two_pi_over_three(p: usize, cc: &mut Consts) -> ExactNum {
    two_c(p)
        .into_parts()
        .0
        .mul_body(&cc.pi_body(p, RoundingMode::None), p, RoundingMode::None)
        .div_body(&ExactNum::from_u8_body(3, p), p, RoundingMode::None)
}

fn pi_over_three(p: usize, cc: &mut Consts) -> ExactNum {
    cc.pi_body(p, RoundingMode::None)
        .div_body(&ExactNum::from_u8_body(3, p), p, RoundingMode::None)
}

fn airy_cs_real(p: usize, cc: &mut Consts) -> (ExactNum, ExactNum, ExactNum) {
    let one = ExactNum::from_u8_body(1, p);
    let two = ExactNum::from_u8_body(2, p);
    let three = ExactNum::from_u8_body(3, p);
    let third = one.div_body(&three, p, RoundingMode::None);
    let two_third = two.div_body(&three, p, RoundingMode::None);
    let g23 = two_third.gamma_body(p, RoundingMode::None, cc);
    let g13 = third.gamma_body(p, RoundingMode::None, cc);
    let c1 = three
        .pow_body(&two_third.neg(), p, RoundingMode::None, cc)
        .div_body(&g23, p, RoundingMode::None);
    let c2 = three
        .pow_body(&third.neg(), p, RoundingMode::None, cc)
        .div_body(&g13, p, RoundingMode::None);
    let sqrt3 = three.sqrt_body(p, RoundingMode::None);
    (c1, c2, sqrt3)
}

impl ExactComplex {
    /// Airy \(\mathrm{Ai}(z)\). Entire. NaN in → NaN out.
    ///
    /// # Precision
    ///
    /// - Algorithm: Taylor pair (extra precision for cancellation) unless `|ξ| = (2/3)|z|^{3/2} ≥ 0.35(p+112)`;
    ///   asymptotic expansion (with the connection formula outside `|arg z| ≤ 2π/3`) otherwise.
    /// - Bound: Ziv on each part (`MAX_PREC_RETRY`).
    /// - MPFR oracle: no.
    ///
    /// Accuracy: correctly-rounded
    pub fn ai(&self, p: usize, rm: RoundingMode, cc: &mut Consts) -> Self {
        if !crate::defs::precision_in_range(p) {
            return crate::defs::Refuse::refused();
        }
        self.ai_body(p, rm, cc)
    }

    /// Body of [`Self::ai`]: the same computation without the ceiling check, for the kernels at
    /// working widths up to `MAX_INTERNAL_WORKING_WIDTH`.
    pub(crate) fn ai_body(&self, p: usize, rm: RoundingMode, cc: &mut Consts) -> Self {
        let this = self.exact_copy();
        let inputs = self.inexact_accumulated();
        Self::per_op(inputs, this.ai_word(p, rm, cc))
    }

    /// Implementation of [`Self::ai`] on operands without inexact history.
    fn ai_word(&self, p: usize, rm: RoundingMode, cc: &mut Consts) -> Self {
        if self.is_nan() {
            return typed_nan_pair(self);
        }
        let dest = round_p(p);
        ziv_complex(dest, rm, |pw| self.ai_at(pw, dest, cc, true))
    }

    /// Airy \(\mathrm{Bi}(z)\). Entire. NaN in → NaN out.
    ///
    /// # Precision
    ///
    /// - Algorithm: same series / asymptotic switch as [`Self::ai`].
    /// - Bound: Ziv on each part (`MAX_PREC_RETRY`).
    /// - MPFR oracle: no.
    ///
    /// Accuracy: correctly-rounded
    pub fn bi(&self, p: usize, rm: RoundingMode, cc: &mut Consts) -> Self {
        if !crate::defs::precision_in_range(p) {
            return crate::defs::Refuse::refused();
        }
        self.bi_body(p, rm, cc)
    }

    /// Body of [`Self::bi`]: the same computation without the ceiling check, for the kernels at
    /// working widths up to `MAX_INTERNAL_WORKING_WIDTH`.
    pub(crate) fn bi_body(&self, p: usize, rm: RoundingMode, cc: &mut Consts) -> Self {
        let this = self.exact_copy();
        let inputs = self.inexact_accumulated();
        Self::per_op(inputs, this.bi_word(p, rm, cc))
    }

    /// Implementation of [`Self::bi`] on operands without inexact history.
    fn bi_word(&self, p: usize, rm: RoundingMode, cc: &mut Consts) -> Self {
        if self.is_nan() {
            return typed_nan_pair(self);
        }
        let dest = round_p(p);
        ziv_complex(dest, rm, |pw| self.bi_at(pw, dest, cc))
    }

    fn ai_at(&self, work_p: usize, dest_p: usize, cc: &mut Consts, connect: bool) -> Self {
        if self.im().is_zero() {
            return ExactComplex::from_real_body(
                self.re().ai_body(work_p, RoundingMode::None, cc),
                work_p,
            );
        }
        if use_airy_series(self, dest_p) {
            return self.airy_series_ai(work_p + airy_series_guard(self), cc);
        }
        let sector = two_pi_over_three(work_p, cc);
        if arg_abs_le(self, &sector, work_p, cc) {
            return self.airy_asymp_ai(work_p, cc);
        }
        if connect {
            let (w, w2) = omega_pair(work_p);
            let zw = self.mul_body(&w, work_p, RoundingMode::None);
            let zw2 = self.mul_body(&w2, work_p, RoundingMode::None);
            let t1 = w.mul_body(
                &zw.ai_at(work_p, dest_p, cc, false),
                work_p,
                RoundingMode::None,
            );
            let t2 = w2.mul_body(
                &zw2.ai_at(work_p, dest_p, cc, false),
                work_p,
                RoundingMode::None,
            );
            return neg_c(t1.add_body(&t2, work_p, RoundingMode::None));
        }
        self.airy_asymp_ai(work_p, cc)
    }

    fn bi_at(&self, work_p: usize, dest_p: usize, cc: &mut Consts) -> Self {
        if self.im().is_zero() {
            return ExactComplex::from_real_body(
                self.re().bi_body(work_p, RoundingMode::None, cc),
                work_p,
            );
        }
        if use_airy_series(self, dest_p) {
            return self.airy_series_bi(work_p + airy_series_guard(self), cc);
        }
        // The e^{ξ} expansion omits the recessive e^{−ξ} part, which is 2^-(2.885 Re ξ) relative;
        // near the Stokes lines ph z = ±π/3 that is far above 2^-p (111 bits at z = 20 + 20i).
        // Use it only when Re ξ is large enough; otherwise use the connection formula.
        let sector = pi_over_three(work_p, cc);
        if arg_abs_le(self, &sector, work_p, cc) {
            let (xi, _) = self.airy_xi_z(64, cc);
            let t = dest_p.saturating_add(112).saturating_mul(35) / 100;
            let t = ExactNum::from_u32_body(t.min(u32::MAX as usize) as u32, 64);
            if matches!(xi.re().compare(&t), Some(c) if c >= 0) {
                return self.airy_asymp_bi(work_p, cc);
            }
        }
        let (w, w2) = omega_pair(work_p);
        let (ep, em) = exp_i_pi_6(work_p, cc);
        let a1 = self
            .mul_body(&w2, work_p, RoundingMode::None)
            .ai_at(work_p, dest_p, cc, true);
        let a2 = self
            .mul_body(&w, work_p, RoundingMode::None)
            .ai_at(work_p, dest_p, cc, true);
        // DLMF 9.2.10: Bi(z) = e^{−πi/6} Ai(z e^{−2πi/3}) + e^{πi/6} Ai(z e^{2πi/3}).
        // (The phases were swapped before, giving wrong values for π/3 < |ph z| with |z| ≥ 8.)
        em.mul_body(&a1, work_p, RoundingMode::None).add_body(
            &ep.mul_body(&a2, work_p, RoundingMode::None),
            work_p,
            RoundingMode::None,
        )
    }

    fn airy_series_pair(&self, p: usize) -> (ExactComplex, ExactComplex) {
        let x3 = self
            .mul_body(self, p, RoundingMode::None)
            .mul_body(self, p, RoundingMode::None);
        let one = ExactComplex::one_body(p);
        let mut tf = ExactComplex::one_body(p);
        let mut f = one;
        let mut tg = self.clone();
        let mut g = self.clone();
        // Terms peak near k ≈ |ξ|/2 and need ≈ e|ξ| more to fall below 2^-p.
        let mut k: u32 = 1;
        loop {
            let Some(k3n) = k.checked_mul(3) else {
                return (
                    nan_pair(Error::PrecisionRetryExhausted),
                    nan_pair(Error::PrecisionRetryExhausted),
                );
            };
            let Some(k3m1n) = k3n.checked_sub(1) else {
                return (
                    nan_pair(Error::PrecisionRetryExhausted),
                    nan_pair(Error::PrecisionRetryExhausted),
                );
            };
            let Some(k3p1n) = k3n.checked_add(1) else {
                return (
                    nan_pair(Error::PrecisionRetryExhausted),
                    nan_pair(Error::PrecisionRetryExhausted),
                );
            };
            let k3 = ExactComplex::from_real_body(ExactNum::from_u32_body(k3n, p), p);
            let k3m1 = ExactComplex::from_real_body(ExactNum::from_u32_body(k3m1n, p), p);
            let k3p1 = ExactComplex::from_real_body(ExactNum::from_u32_body(k3p1n, p), p);
            tf = tf.mul_body(&x3, p, RoundingMode::None).div_body(
                &k3.mul_body(&k3m1, p, RoundingMode::None),
                p,
                RoundingMode::None,
            );
            f = f.add_body(&tf, p, RoundingMode::None);
            tg = tg.mul_body(&x3, p, RoundingMode::None).div_body(
                &k3p1.mul_body(&k3, p, RoundingMode::None),
                p,
                RoundingMode::None,
            );
            g = g.add_body(&tg, p, RoundingMode::None);
            if term_negligible(&tf, p) && term_negligible(&tg, p) {
                break;
            }
            let Some(next) = k.checked_add(1) else {
                return (
                    nan_pair(Error::PrecisionRetryExhausted),
                    nan_pair(Error::PrecisionRetryExhausted),
                );
            };
            k = next;
        }
        (f, g)
    }

    fn airy_series_ai(&self, p: usize, cc: &mut Consts) -> Self {
        let (c1, c2, _) = airy_cs_real(p, cc);
        let (f, g) = self.airy_series_pair(p);
        let c1c = ExactComplex::from_real_body(c1, p);
        let c2c = ExactComplex::from_real_body(c2, p);
        c1c.mul_body(&f, p, RoundingMode::None).sub_body(
            &c2c.mul_body(&g, p, RoundingMode::None),
            p,
            RoundingMode::None,
        )
    }

    fn airy_series_bi(&self, p: usize, cc: &mut Consts) -> Self {
        let (c1, c2, sqrt3) = airy_cs_real(p, cc);
        let (f, g) = self.airy_series_pair(p);
        let c1c = ExactComplex::from_real_body(c1, p);
        let c2c = ExactComplex::from_real_body(c2, p);
        let s3 = ExactComplex::from_real_body(sqrt3, p);
        s3.mul_body(
            &c1c.mul_body(&f, p, RoundingMode::None).add_body(
                &c2c.mul_body(&g, p, RoundingMode::None),
                p,
                RoundingMode::None,
            ),
            p,
            RoundingMode::None,
        )
    }

    fn airy_xi_z(&self, p: usize, cc: &mut Consts) -> (ExactComplex, ExactComplex) {
        let two_thirds = two_c(p).div_body(
            &ExactComplex::from_real_body(ExactNum::from_u8_body(3, p), p),
            p,
            RoundingMode::None,
        );
        let sz = self.sqrt_body(p, RoundingMode::None, cc);
        let xi = two_thirds.mul_body(
            &self.mul_body(&sz, p, RoundingMode::None),
            p,
            RoundingMode::None,
        );
        let z14 = sz.sqrt_body(p, RoundingMode::None, cc);
        (xi, z14)
    }

    fn airy_u_sum(&self, xi: &ExactComplex, p: usize, alt: bool) -> ExactComplex {
        let one = ExactComplex::one_body(p);
        let mut u = ExactComplex::one_body(p);
        let mut sum = one;
        let mut prev_abs = ExactNum::from_u8_body(1, p);
        let mut xi_pow = xi.clone();
        let mut k: u32 = 1;
        loop {
            let Some(n1) = k.checked_mul(6).and_then(|v| v.checked_sub(5)) else {
                return nan_pair(Error::PrecisionRetryExhausted);
            };
            let Some(n2) = k.checked_mul(6).and_then(|v| v.checked_sub(1)) else {
                return nan_pair(Error::PrecisionRetryExhausted);
            };
            let num = ExactNum::from_u32_body(n1, p).mul_body(
                &ExactNum::from_u32_body(n2, p),
                p,
                RoundingMode::None,
            );
            let den = ExactNum::from_u32_body(72, p).mul_body(
                &ExactNum::from_u32_body(k, p),
                p,
                RoundingMode::None,
            );
            let ratio = ExactComplex::from_real_body(num.div_body(&den, p, RoundingMode::None), p);
            u = u.mul_body(&ratio, p, RoundingMode::None);
            let mut t = u.div_body(&xi_pow, p, RoundingMode::None);
            if alt && k % 2 == 1 {
                t = neg_c(t);
            }
            let ta = t.abs_body(p, RoundingMode::None);
            if matches!(ta.compare(&prev_abs), Some(c) if c > 0) {
                break;
            }
            sum = sum.add_body(&t, p, RoundingMode::None);
            if term_negligible(&t, p) {
                break;
            }
            prev_abs = ta;
            xi_pow = xi_pow.mul_body(xi, p, RoundingMode::None);
            let Some(next) = k.checked_add(1) else {
                return nan_pair(Error::PrecisionRetryExhausted);
            };
            k = next;
        }
        sum
    }

    fn airy_asymp_ai(&self, p: usize, cc: &mut Consts) -> Self {
        let (xi, z14) = self.airy_xi_z(p, cc);
        let half = half_c(p);
        let pi = pi_c(p, cc);
        let pi_m12 = ExactComplex::one_body(p).div_body(
            &pi.sqrt_body(p, RoundingMode::None, cc),
            p,
            RoundingMode::None,
        );
        let z_m14 = ExactComplex::one_body(p).div_body(&z14, p, RoundingMode::None);
        let exp_m = xi.neg_via_mul().exp_body(p, RoundingMode::None, cc);
        let su = self.airy_u_sum(&xi, p, true);
        half.mul_body(&pi_m12, p, RoundingMode::None)
            .mul_body(&z_m14, p, RoundingMode::None)
            .mul_body(&exp_m, p, RoundingMode::None)
            .mul_body(&su, p, RoundingMode::None)
    }

    fn airy_asymp_bi(&self, p: usize, cc: &mut Consts) -> Self {
        let (xi, z14) = self.airy_xi_z(p, cc);
        let pi = pi_c(p, cc);
        let pi_m12 = ExactComplex::one_body(p).div_body(
            &pi.sqrt_body(p, RoundingMode::None, cc),
            p,
            RoundingMode::None,
        );
        let z_m14 = ExactComplex::one_body(p).div_body(&z14, p, RoundingMode::None);
        let exp_p = xi.exp_body(p, RoundingMode::None, cc);
        let su = self.airy_u_sum(&xi, p, false);
        pi_m12
            .mul_body(&z_m14, p, RoundingMode::None)
            .mul_body(&exp_p, p, RoundingMode::None)
            .mul_body(&su, p, RoundingMode::None)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn near_bits(a: &ExactNum, b: &ExactNum, p: usize, slack: crate::Exponent) -> bool {
        let d = ExactNum::sub_ref(a, b, p, RoundingMode::None).abs();
        d.is_zero()
            || d.exponent()
                .is_some_and(|e| e < -((p as crate::Exponent) / slack))
    }

    fn tiny(x: &ExactNum, p: usize) -> bool {
        x.is_zero()
            || x.exponent()
                .is_some_and(|e| e < -((p as crate::Exponent) / 4))
    }

    #[test]
    fn test_complex_airy_golds() -> Result<(), crate::Error> {
        let p = 256;
        let rm = RoundingMode::ToEven;
        let mut cc = Consts::new()?;

        let z0 = ExactComplex::zero(p);
        let a0 = z0.ai(p, rm, &mut cc);
        let r0 = ExactNum::new(p).ai(p, rm, &mut cc);
        assert!(near_bits(a0.re(), &r0, p, 4));
        assert!(tiny(a0.im(), p));
        let b0 = z0.bi(p, rm, &mut cc);
        let rb0 = ExactNum::new(p).bi(p, rm, &mut cc);
        assert!(near_bits(b0.re(), &rb0, p, 4));
        assert!(tiny(b0.im(), p));

        let one = ExactComplex::one(p);
        let a1 = one.ai(p, rm, &mut cc);
        let r1 = ExactNum::from_u8(1, p).ai(p, rm, &mut cc);
        assert!(near_bits(a1.re(), &r1, p, 4));
        assert!(tiny(a1.im(), p));

        let i = ExactComplex::i(p);
        let zi = i.ai(p, rm, &mut cc);
        assert!(!zi.is_nan());
        let (w, w2) = omega_pair(p);
        // Ai(z) + ω Ai(ωz) + ω² Ai(ω²z) = 0 at z = i (series region).
        let t0 = zi;
        let t1 = w.mul(&i.mul(&w, p, rm).ai(p, rm, &mut cc), p, rm);
        let t2 = w2.mul(&i.mul(&w2, p, rm).ai(p, rm, &mut cc), p, rm);
        let sum = t0.add(&t1, p, rm).add(&t2, p, rm);
        assert!(
            tiny(sum.re(), p) && tiny(sum.im(), p),
            "connection identity"
        );

        let z = ExactComplex::new(ExactNum::from_u8(1, p), ExactNum::from_u8(1, p));
        let az = z.ai(p, rm, &mut cc);
        let bz = z.bi(p, rm, &mut cc);
        assert!(!az.is_nan() && !bz.is_nan());

        let nan = ExactComplex::new(crate::NAN, ExactNum::new(p));
        assert!(nan.ai(p, rm, &mut cc).is_nan());
        assert!(nan.bi(p, rm, &mut cc).is_nan());
        Ok(())
    }
}
