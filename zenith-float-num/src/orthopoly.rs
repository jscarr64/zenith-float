//! Classical orthogonal polynomials on [`ExactNum`] via three-term recurrences.

use crate::defs::WORD_BIT_SIZE;
use crate::Error;
use crate::ExactNum;
use crate::RoundingMode;

/// Maximum degree for every family in this module. Larger `n` is `NaN`.
pub const ORTHOPOLY_N_MAX: usize = 256;

fn work_p(p: usize) -> usize {
    p.saturating_add(WORD_BIT_SIZE)
}

fn op_nan() -> ExactNum {
    ExactNum::nan(Some(Error::InvalidArgument))
}

fn finite(x: &ExactNum) -> bool {
    !x.is_nan() && !x.is_inf()
}

fn finish(mut y: ExactNum, p: usize, rm: RoundingMode) -> ExactNum {
    let w = WORD_BIT_SIZE.max(1);
    let _ = y.set_precision_body(p.div_ceil(w).saturating_mul(w), rm);
    y
}

/// [`finish`] of a borrowed value: the rounded result is written straight from `y`.
fn finish_ref(y: &ExactNum, p: usize, rm: RoundingMode) -> ExactNum {
    let w = WORD_BIT_SIZE.max(1);
    y.rounded_to(p.div_ceil(w).saturating_mul(w), rm)
}

impl ExactNum {
    /// Probabilist's Hermite polynomial `He_n(self)`.
    ///
    /// `He_0 = 1`, `He_1 = x`, `He_{n+1} = x He_n − n He_{n−1}`.
    /// Non-finite `self` is `NaN`.
    ///
    /// Accuracy: working-precision, 32 bits
    pub fn hermite_he(&self, n: usize, p: usize, rm: RoundingMode) -> Self {
        if !crate::defs::precision_in_range(p) {
            return crate::defs::Refuse::refused();
        }
        self.hermite_he_body(n, p, rm)
    }

    /// Body of [`Self::hermite_he`]: the same computation without the ceiling check, for the kernels at
    /// working widths up to `MAX_INTERNAL_WORKING_WIDTH`.
    pub(crate) fn hermite_he_body(&self, n: usize, p: usize, rm: RoundingMode) -> Self {
        let this = self.exact_copy_ext();
        Self::round_exact(self.inexact_accumulated(), p, rm, |q, r| {
            this.hermite_he_word(n, q, r)
        })
    }

    /// Word-precision implementation of [`Self::hermite_he`].
    fn hermite_he_word(&self, n: usize, p: usize, rm: RoundingMode) -> Self {
        if !finite(self) {
            return op_nan();
        }
        let wrk = work_p(p);
        if n == 0 {
            return finish(ExactNum::from_u8_body(1, wrk), p, rm);
        }
        if n == 1 {
            return finish_ref(self, p, rm);
        }
        let mut prev = ExactNum::from_u8_body(1, wrk);
        let mut cur = self.rounded_to(wrk, RoundingMode::None);
        for k in 1..n {
            let kf = ExactNum::from_u32_body(k as u32, wrk);
            let next = ExactNum::mul_ref_body(self, &cur, wrk, RoundingMode::None).sub_body(
                &kf.mul_body(&prev, wrk, RoundingMode::None),
                wrk,
                RoundingMode::None,
            );
            prev = cur;
            cur = next;
        }
        finish(cur, p, rm)
    }

    /// Physicist's Hermite polynomial `H_n(self)`.
    ///
    /// `H_0 = 1`, `H_1 = 2x`, `H_{n+1} = 2x H_n − 2n H_{n−1}`.
    /// Non-finite `self` is `NaN`.
    ///
    /// Accuracy: working-precision, 32 bits
    pub fn hermite_h(&self, n: usize, p: usize, rm: RoundingMode) -> Self {
        if !crate::defs::precision_in_range(p) {
            return crate::defs::Refuse::refused();
        }
        self.hermite_h_body(n, p, rm)
    }

    /// Body of [`Self::hermite_h`]: the same computation without the ceiling check, for the kernels at
    /// working widths up to `MAX_INTERNAL_WORKING_WIDTH`.
    pub(crate) fn hermite_h_body(&self, n: usize, p: usize, rm: RoundingMode) -> Self {
        let this = self.exact_copy_ext();
        Self::round_exact(self.inexact_accumulated(), p, rm, |q, r| {
            this.hermite_h_word(n, q, r)
        })
    }

    /// Word-precision implementation of [`Self::hermite_h`].
    fn hermite_h_word(&self, n: usize, p: usize, rm: RoundingMode) -> Self {
        if !finite(self) {
            return op_nan();
        }
        let wrk = work_p(p);
        let two = ExactNum::from_u8_body(2, wrk);
        if n == 0 {
            return finish(ExactNum::from_u8_body(1, wrk), p, rm);
        }
        if n == 1 {
            return finish(two.mul_body(self, wrk, RoundingMode::None), p, rm);
        }
        let mut prev = ExactNum::from_u8_body(1, wrk);
        let mut cur = ExactNum::from_u8_body(2, wrk).mul_body(self, wrk, RoundingMode::None);
        for k in 1..n {
            let two_k = ExactNum::from_u32_body((2 * k) as u32, wrk);
            let next = ExactNum::from_u8_body(2, wrk)
                .mul_body(self, wrk, RoundingMode::None)
                .mul_body(&cur, wrk, RoundingMode::None)
                .sub_body(
                    &two_k.mul_body(&prev, wrk, RoundingMode::None),
                    wrk,
                    RoundingMode::None,
                );
            prev = cur;
            cur = next;
        }
        finish(cur, p, rm)
    }

    /// Laguerre polynomial `L_n(self)`.
    ///
    /// `L_0 = 1`, `L_1 = 1 − x`,
    /// `L_{n+1} = ((2n+1−x) L_n − n L_{n−1}) / (n+1)`.
    /// Non-finite `self` is `NaN`.
    ///
    /// Accuracy: working-precision, 32 bits
    pub fn laguerre(&self, n: usize, p: usize, rm: RoundingMode) -> Self {
        if !crate::defs::precision_in_range(p) {
            return crate::defs::Refuse::refused();
        }
        self.laguerre_body(n, p, rm)
    }

    /// Body of [`Self::laguerre`]: the same computation without the ceiling check, for the kernels at
    /// working widths up to `MAX_INTERNAL_WORKING_WIDTH`.
    pub(crate) fn laguerre_body(&self, n: usize, p: usize, rm: RoundingMode) -> Self {
        let this = self.exact_copy_ext();
        Self::round_exact(self.inexact_accumulated(), p, rm, |q, r| {
            this.laguerre_word(n, q, r)
        })
    }

    /// Word-precision implementation of [`Self::laguerre`].
    fn laguerre_word(&self, n: usize, p: usize, rm: RoundingMode) -> Self {
        self.gen_laguerre_body(n, &ExactNum::new_body(p), p, rm)
    }

    /// Generalized Laguerre `L_n^{(α)}(self)`.
    ///
    /// `L_0^{(α)} = 1`, `L_1^{(α)} = 1+α−x`,
    /// `L_{n+1}^{(α)} = (((2n+1+α−x) L_n − (n+α) L_{n−1}) / (n+1)`.
    /// A non-finite argument is `NaN`.
    ///
    /// Accuracy: working-precision, 32 bits
    pub fn gen_laguerre(&self, n: usize, alpha: &Self, p: usize, rm: RoundingMode) -> Self {
        if !crate::defs::precision_in_range(p) {
            return crate::defs::Refuse::refused();
        }
        self.gen_laguerre_body(n, alpha, p, rm)
    }

    /// Body of [`Self::gen_laguerre`]: the same computation without the ceiling check, for the kernels at
    /// working widths up to `MAX_INTERNAL_WORKING_WIDTH`.
    pub(crate) fn gen_laguerre_body(
        &self,
        n: usize,
        alpha: &Self,
        p: usize,
        rm: RoundingMode,
    ) -> Self {
        let this = self.exact_copy_ext();
        let alpha_c = alpha.exact_copy_ext();
        Self::round_exact(
            self.inexact_accumulated() || alpha.inexact_accumulated(),
            p,
            rm,
            |q, r| this.gen_laguerre_word(n, &alpha_c, q, r),
        )
    }

    /// Word-precision implementation of [`Self::gen_laguerre`].
    fn gen_laguerre_word(&self, n: usize, alpha: &Self, p: usize, rm: RoundingMode) -> Self {
        if !finite(self) || !finite(alpha) {
            return op_nan();
        }
        let wrk = work_p(p);
        let one = ExactNum::from_u8_body(1, wrk);
        if n == 0 {
            return finish(one, p, rm);
        }
        if n == 1 {
            return finish(
                one.add_body(alpha, wrk, RoundingMode::None).sub_body(
                    self,
                    wrk,
                    RoundingMode::None,
                ),
                p,
                rm,
            );
        }
        let mut prev = ExactNum::from_u8_body(1, wrk);
        let mut cur =
            one.add_body(alpha, wrk, RoundingMode::None)
                .sub_body(self, wrk, RoundingMode::None);
        for k in 1..n {
            let kf = ExactNum::from_u32_body(k as u32, wrk);
            let two_k_1 = ExactNum::from_u32_body((2 * k + 1) as u32, wrk);
            let coeff = two_k_1.add_body(alpha, wrk, RoundingMode::None).sub_body(
                self,
                wrk,
                RoundingMode::None,
            );
            let k_a = kf.add_body(alpha, wrk, RoundingMode::None);
            let num = coeff.mul_body(&cur, wrk, RoundingMode::None).sub_body(
                &k_a.mul_body(&prev, wrk, RoundingMode::None),
                wrk,
                RoundingMode::None,
            );
            let den = ExactNum::from_u32_body((k + 1) as u32, wrk);
            let next = num.div_body(&den, wrk, RoundingMode::None);
            prev = cur;
            cur = next;
        }
        finish(cur, p, rm)
    }

    /// Chebyshev polynomial of the first kind `T_n(self)`.
    ///
    /// `T_0 = 1`, `T_1 = x`, `T_{n+1} = 2x T_n − T_{n−1}`.
    /// Non-finite `self` is `NaN`.
    ///
    /// Accuracy: working-precision, 32 bits
    pub fn chebyshev_t(&self, n: usize, p: usize, rm: RoundingMode) -> Self {
        if !crate::defs::precision_in_range(p) {
            return crate::defs::Refuse::refused();
        }
        self.chebyshev_t_body(n, p, rm)
    }

    /// Body of [`Self::chebyshev_t`]: the same computation without the ceiling check, for the kernels at
    /// working widths up to `MAX_INTERNAL_WORKING_WIDTH`.
    pub(crate) fn chebyshev_t_body(&self, n: usize, p: usize, rm: RoundingMode) -> Self {
        let this = self.exact_copy_ext();
        Self::round_exact(self.inexact_accumulated(), p, rm, |q, r| {
            this.chebyshev_t_word(n, q, r)
        })
    }

    /// Word-precision implementation of [`Self::chebyshev_t`].
    fn chebyshev_t_word(&self, n: usize, p: usize, rm: RoundingMode) -> Self {
        if !finite(self) {
            return op_nan();
        }
        let wrk = work_p(p);
        if n == 0 {
            return finish(ExactNum::from_u8_body(1, wrk), p, rm);
        }
        if n == 1 {
            return finish_ref(self, p, rm);
        }
        let mut prev = ExactNum::from_u8_body(1, wrk);
        let mut cur = self.rounded_to(wrk, RoundingMode::None);
        for _ in 1..n {
            let next = ExactNum::from_u8_body(2, wrk)
                .mul_body(self, wrk, RoundingMode::None)
                .mul_body(&cur, wrk, RoundingMode::None)
                .sub_body(&prev, wrk, RoundingMode::None);
            prev = cur;
            cur = next;
        }
        finish(cur, p, rm)
    }

    /// Chebyshev polynomial of the second kind `U_n(self)`.
    ///
    /// `U_0 = 1`, `U_1 = 2x`, `U_{n+1} = 2x U_n − U_{n−1}`.
    /// Non-finite `self` is `NaN`.
    ///
    /// Accuracy: working-precision, 32 bits
    pub fn chebyshev_u(&self, n: usize, p: usize, rm: RoundingMode) -> Self {
        if !crate::defs::precision_in_range(p) {
            return crate::defs::Refuse::refused();
        }
        self.chebyshev_u_body(n, p, rm)
    }

    /// Body of [`Self::chebyshev_u`]: the same computation without the ceiling check, for the kernels at
    /// working widths up to `MAX_INTERNAL_WORKING_WIDTH`.
    pub(crate) fn chebyshev_u_body(&self, n: usize, p: usize, rm: RoundingMode) -> Self {
        let this = self.exact_copy_ext();
        Self::round_exact(self.inexact_accumulated(), p, rm, |q, r| {
            this.chebyshev_u_word(n, q, r)
        })
    }

    /// Word-precision implementation of [`Self::chebyshev_u`].
    fn chebyshev_u_word(&self, n: usize, p: usize, rm: RoundingMode) -> Self {
        if !finite(self) {
            return op_nan();
        }
        let wrk = work_p(p);
        let two = ExactNum::from_u8_body(2, wrk);
        if n == 0 {
            return finish(ExactNum::from_u8_body(1, wrk), p, rm);
        }
        if n == 1 {
            return finish(two.mul_body(self, wrk, RoundingMode::None), p, rm);
        }
        let mut prev = ExactNum::from_u8_body(1, wrk);
        let mut cur = ExactNum::from_u8_body(2, wrk).mul_body(self, wrk, RoundingMode::None);
        for _ in 1..n {
            let next = ExactNum::from_u8_body(2, wrk)
                .mul_body(self, wrk, RoundingMode::None)
                .mul_body(&cur, wrk, RoundingMode::None)
                .sub_body(&prev, wrk, RoundingMode::None);
            prev = cur;
            cur = next;
        }
        finish(cur, p, rm)
    }

    /// Gegenbauer (ultraspherical) polynomial `C_n^{(λ)}(self)`.
    ///
    /// `C_0 = 1`, `C_1 = 2λ x`,
    /// `C_{n+1} = (2(n+λ) x C_n − (n+2λ−1) C_{n−1}) / (n+1)`.
    /// Standard `C_n^{(λ)}`: `C_2^{(1)} = 4x² − 1 = U_2`, and
    /// `C_n^{(1/2)} = P_n` (Legendre). A
    /// non-finite argument is `NaN`.
    ///
    /// Accuracy: working-precision, 32 bits
    pub fn gegenbauer(&self, n: usize, lambda: &Self, p: usize, rm: RoundingMode) -> Self {
        if !crate::defs::precision_in_range(p) {
            return crate::defs::Refuse::refused();
        }
        self.gegenbauer_body(n, lambda, p, rm)
    }

    /// Body of [`Self::gegenbauer`]: the same computation without the ceiling check, for the kernels at
    /// working widths up to `MAX_INTERNAL_WORKING_WIDTH`.
    pub(crate) fn gegenbauer_body(
        &self,
        n: usize,
        lambda: &Self,
        p: usize,
        rm: RoundingMode,
    ) -> Self {
        let this = self.exact_copy_ext();
        let lambda_c = lambda.exact_copy_ext();
        Self::round_exact(
            self.inexact_accumulated() || lambda.inexact_accumulated(),
            p,
            rm,
            |q, r| this.gegenbauer_word(n, &lambda_c, q, r),
        )
    }

    /// Word-precision implementation of [`Self::gegenbauer`].
    fn gegenbauer_word(&self, n: usize, lambda: &Self, p: usize, rm: RoundingMode) -> Self {
        if !finite(self) || !finite(lambda) {
            return op_nan();
        }
        let wrk = work_p(p);
        let one = ExactNum::from_u8_body(1, wrk);
        if n == 0 {
            return finish(one, p, rm);
        }
        let two = ExactNum::from_u8_body(2, wrk);
        if n == 1 {
            return finish(
                two.mul_body(lambda, wrk, RoundingMode::None).mul_body(
                    self,
                    wrk,
                    RoundingMode::None,
                ),
                p,
                rm,
            );
        }
        let mut prev = ExactNum::from_u8_body(1, wrk);
        let mut cur = ExactNum::from_u8_body(2, wrk)
            .mul_body(lambda, wrk, RoundingMode::None)
            .mul_body(self, wrk, RoundingMode::None);
        for k in 1..n {
            let two_n_l = ExactNum::from_u8_body(2, wrk).mul_body(
                &ExactNum::from_u32_body(k as u32, wrk).add_body(lambda, wrk, RoundingMode::None),
                wrk,
                RoundingMode::None,
            );
            let n_2l_1 = ExactNum::from_u32_body(k as u32, wrk)
                .add_body(
                    &ExactNum::from_u8_body(2, wrk).mul_body(lambda, wrk, RoundingMode::None),
                    wrk,
                    RoundingMode::None,
                )
                .sub_body(&one, wrk, RoundingMode::None);
            let num = two_n_l
                .mul_body(self, wrk, RoundingMode::None)
                .mul_body(&cur, wrk, RoundingMode::None)
                .sub_body(
                    &n_2l_1.mul_body(&prev, wrk, RoundingMode::None),
                    wrk,
                    RoundingMode::None,
                );
            let den = ExactNum::from_u32_body((k + 1) as u32, wrk);
            let next = num.div_body(&den, wrk, RoundingMode::None);
            prev = cur;
            cur = next;
        }
        finish(cur, p, rm)
    }

    /// Jacobi polynomial `P_n^{(α,β)}(self)`.
    ///
    /// `P_0 = 1`, `P_1 = ((α−β)+(α+β+2)x)/2`, and for `n ≥ 1`
    /// `2(n+1)(n+α+β+1)(2n+α+β) P_{n+1}`
    /// `= [(2n+α+β+1)(α²−β²)+(2n+α+β)(2n+α+β+1)(2n+α+β+2)x] P_n`
    /// `− 2(n+α)(n+β)(2n+α+β+2) P_{n−1}`.
    /// `α=β=0` is Legendre `P_n`. A non-finite
    /// argument is `NaN`.
    ///
    /// Accuracy: working-precision, 32 bits
    pub fn jacobi_p(
        &self,
        n: usize,
        alpha: &Self,
        beta: &Self,
        p: usize,
        rm: RoundingMode,
    ) -> Self {
        if !crate::defs::precision_in_range(p) {
            return crate::defs::Refuse::refused();
        }
        self.jacobi_p_body(n, alpha, beta, p, rm)
    }

    /// Body of [`Self::jacobi_p`]: the same computation without the ceiling check, for the kernels at
    /// working widths up to `MAX_INTERNAL_WORKING_WIDTH`.
    pub(crate) fn jacobi_p_body(
        &self,
        n: usize,
        alpha: &Self,
        beta: &Self,
        p: usize,
        rm: RoundingMode,
    ) -> Self {
        let this = self.exact_copy_ext();
        let alpha_c = alpha.exact_copy_ext();
        let beta_c = beta.exact_copy_ext();
        Self::round_exact(
            self.inexact_accumulated() || alpha.inexact_accumulated() || beta.inexact_accumulated(),
            p,
            rm,
            |q, r| this.jacobi_p_word(n, &alpha_c, &beta_c, q, r),
        )
    }

    /// Word-precision implementation of [`Self::jacobi_p`].
    fn jacobi_p_word(
        &self,
        n: usize,
        alpha: &Self,
        beta: &Self,
        p: usize,
        rm: RoundingMode,
    ) -> Self {
        if !finite(self) || !finite(alpha) || !finite(beta) {
            return op_nan();
        }
        let wrk = work_p(p);
        let one = ExactNum::from_u8_body(1, wrk);
        let two = ExactNum::from_u8_body(2, wrk);
        if n == 0 {
            return finish(one, p, rm);
        }
        // α+β of two borrowed (retry-invariant) inputs that are read again below.
        let apb = ExactNum::add_ref_body(alpha, beta, wrk, RoundingMode::None);
        let amb = ExactNum::sub_ref_body(alpha, beta, wrk, RoundingMode::None);
        let p1 = amb
            .add_body(
                &ExactNum::from_u8_body(2, wrk)
                    .add_body(&apb, wrk, RoundingMode::None)
                    .mul_body(self, wrk, RoundingMode::None),
                wrk,
                RoundingMode::None,
            )
            .div_body(&two, wrk, RoundingMode::None);
        if n == 1 {
            return finish(p1, p, rm);
        }
        let mut prev = ExactNum::from_u8_body(1, wrk);
        let mut cur = p1;
        for k in 1..n {
            let k1 = ExactNum::from_u32_body((k + 1) as u32, wrk);
            let two_k_apb = ExactNum::from_u32_body((2 * k) as u32, wrk).add_body(
                &apb,
                wrk,
                RoundingMode::None,
            );
            let two_k_apb_1 = ExactNum::from_u32_body((2 * k) as u32, wrk)
                .add_body(&apb, wrk, RoundingMode::None)
                .add_body(&one, wrk, RoundingMode::None);
            let two_k_apb_2 = ExactNum::from_u32_body((2 * k) as u32, wrk)
                .add_body(&apb, wrk, RoundingMode::None)
                .add_body(&two, wrk, RoundingMode::None);
            let a_den = ExactNum::from_u8_body(2, wrk)
                .mul_body(&k1, wrk, RoundingMode::None)
                .mul_body(
                    &ExactNum::from_u32_body(k as u32, wrk)
                        .add_body(&apb, wrk, RoundingMode::None)
                        .add_body(&one, wrk, RoundingMode::None),
                    wrk,
                    RoundingMode::None,
                )
                .mul_body(&two_k_apb, wrk, RoundingMode::None);
            let a2mb2 = alpha.sqr_body(wrk, RoundingMode::None).sub_body(
                &beta.sqr_body(wrk, RoundingMode::None),
                wrk,
                RoundingMode::None,
            );
            let b_num = a2mb2.mul_body(&two_k_apb_1, wrk, RoundingMode::None);
            let c_num = two_k_apb
                .mul_body(&two_k_apb_1, wrk, RoundingMode::None)
                .mul_body(&two_k_apb_2, wrk, RoundingMode::None);
            let d_num = ExactNum::from_u8_body(2, wrk)
                .mul_body(
                    &ExactNum::from_u32_body(k as u32, wrk).add_body(
                        alpha,
                        wrk,
                        RoundingMode::None,
                    ),
                    wrk,
                    RoundingMode::None,
                )
                .mul_body(
                    &ExactNum::from_u32_body(k as u32, wrk).add_body(beta, wrk, RoundingMode::None),
                    wrk,
                    RoundingMode::None,
                )
                .mul_body(&two_k_apb_2, wrk, RoundingMode::None);
            let lin = b_num.add_body(
                &c_num.mul_body(self, wrk, RoundingMode::None),
                wrk,
                RoundingMode::None,
            );
            let num = lin.mul_body(&cur, wrk, RoundingMode::None).sub_body(
                &d_num.mul_body(&prev, wrk, RoundingMode::None),
                wrk,
                RoundingMode::None,
            );
            let next = num.div_body(&a_den, wrk, RoundingMode::None);
            prev = cur;
            cur = next;
        }
        finish(cur, p, rm)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::Consts;
    use core::ops::Neg;

    fn gold_p() -> (usize, RoundingMode) {
        (256, RoundingMode::ToEven)
    }

    #[test]
    fn orthopoly_he4_laguerre_t5_gegenbauer_recurrence() -> Result<(), crate::Error> {
        let (p, rm) = gold_p();
        let mut cc = Consts::new()?;
        let zero = ExactNum::new(p);
        let one = ExactNum::from_u8(1, p);
        let two = ExactNum::from_u8(2, p);
        let three = ExactNum::from_u8(3, p);
        let half = ExactNum::from_u8(1, p).div(&two, p, rm);

        assert_eq!(zero.hermite_he(4, p, rm).compare(&three), Some(0));
        assert_eq!(zero.laguerre(3, p, rm).compare(&one), Some(0));
        assert_eq!(zero.gen_laguerre(3, &zero, p, rm).compare(&one), Some(0));

        let pi = cc.pi(p, rm);
        let five = ExactNum::from_u8(5, p);
        let c = pi.div(&five, p, rm).cos(p, rm, &mut cc);
        let t5 = c.chebyshev_t(5, p, rm);
        let neg_one = ExactNum::from_i8(-1, p);
        assert_eq!(t5.compare(&neg_one), Some(0));

        // Standard C_2^{(1)} = 4x² − 1 = U_2. The plan's "3x²−1 at λ=1"
        // is twice Legendre P_2 = 2 C_2^{(1/2)}.
        let g1 = half.gegenbauer(2, &one, p, rm);
        let u2 = half.chebyshev_u(2, p, rm);
        let four_x2_m1 = ExactNum::from_u8(4, p)
            .mul(&half, p, rm)
            .mul(&half, p, rm)
            .sub(&one, p, rm);
        assert_eq!(g1.compare(&four_x2_m1), Some(0));
        assert_eq!(g1.compare(&u2), Some(0));
        let lam_half = ExactNum::from_u8(1, p).div(&ExactNum::from_u8(2, p), p, rm);
        let g_leg = half.gegenbauer(2, &lam_half, p, rm);
        let three_x2_m1 = three.mul(&half, p, rm).mul(&half, p, rm).sub(&one, p, rm);
        let two_p2 = g_leg.mul(&two, p, rm);
        assert_eq!(two_p2.compare(&three_x2_m1), Some(0));

        let t6 = half.chebyshev_t(6, p, rm);
        let t5h = half.chebyshev_t(5, p, rm);
        let t4h = half.chebyshev_t(4, p, rm);
        let rec = two.mul(&half, p, rm).mul(&t5h, p, rm).sub(&t4h, p, rm);
        assert_eq!(t6.compare(&rec), Some(0));

        // He_{odd}(0) = 0; the old ORTHOPOLY_N_MAX = 256 cap returned NaN here.
        assert_eq!(
            zero.hermite_he(ORTHOPOLY_N_MAX + 1, p, rm).compare(&zero),
            Some(0)
        );
        assert_eq!(
            zero.hermite_h(4, p, rm).compare(&ExactNum::from_u8(12, p)),
            Some(0)
        );
        Ok(())
    }

    fn near(a: &ExactNum, b: &ExactNum, p: usize) -> bool {
        let d = ExactNum::sub_ref(a, b, p, RoundingMode::None).abs();
        if d.is_zero() {
            return true;
        }
        let ae = a.exponent().unwrap_or(0);
        d.exponent()
            .is_some_and(|e| e - ae < -((p as crate::Exponent) / 4))
    }

    #[test]
    fn jacobi_p_legendre_and_identities() {
        let (p, rm) = gold_p();
        let zero = ExactNum::new(p);
        let one = ExactNum::from_u8(1, p);
        let two = ExactNum::from_u8(2, p);
        let three = ExactNum::from_u8(3, p);
        let half = ExactNum::from_u8(1, p).div(&two, p, rm);
        let three_tenths = ExactNum::from_u8(3, p).div(&ExactNum::from_u8(10, p), p, rm);

        // P_2^{(1,1)}(1/2) = (3/4)(5/4 − 1) = 3/16.
        let p2 = half.jacobi_p(2, &one, &one, p, rm);
        let want = ExactNum::from_u8(3, p).div(&ExactNum::from_u8(16, p), p, rm);
        assert_eq!(p2.compare(&want), Some(0));

        // α = β = 0 is Legendre P_n.
        let j5 = three_tenths.jacobi_p(5, &zero, &zero, p, rm);
        let l5 = three_tenths.legendre_p(5, p, rm);
        assert!(near(&j5, &l5, p), "P_5^{{(0,0)}}(3/10) vs Legendre");

        // P_n^{(α,β)}(−x) = (−1)^n P_n^{(β,α)}(x).
        let alpha = ExactNum::from_u8(1, p).div(&ExactNum::from_u8(2, p), p, rm);
        let beta = ExactNum::from_u8(1, p).div(&three, p, rm);
        let x = three_tenths;
        let nx = x.neg_via_mul();
        let lhs = nx.jacobi_p(6, &alpha, &beta, p, rm);
        let rhs = x.jacobi_p(6, &beta, &alpha, p, rm);
        assert!(near(&lhs, &rhs, p), "even-n reflection");
        let lhs7 = nx.jacobi_p(7, &alpha, &beta, p, rm);
        let rhs7 = x.jacobi_p(7, &beta, &alpha, p, rm).neg();
        assert!(near(&lhs7, &rhs7, p), "odd-n reflection");

        // P_{odd}^{(0,0)}(0) = 0; the old cap returned NaN here.
        assert_eq!(
            zero.jacobi_p(ORTHOPOLY_N_MAX + 1, &zero, &zero, p, rm)
                .compare(&zero),
            Some(0)
        );
        assert_eq!(zero.jacobi_p(0, &one, &two, p, rm).compare(&one), Some(0));
    }
}
