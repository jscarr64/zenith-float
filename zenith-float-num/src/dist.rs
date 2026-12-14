//! Real distribution PDF / CDF / PMF kernels on [`ExactNum`].

use crate::defs::WORD_BIT_SIZE;
use crate::Consts;
use crate::Error;
use crate::ExactNum;
use crate::RoundingMode;
use crate::NAN;
use core::ops::Neg;

fn dist_nan() -> ExactNum {
    ExactNum::nan(Some(Error::InvalidArgument))
}

fn work_p(p: usize) -> usize {
    p.saturating_add(WORD_BIT_SIZE)
}

/// Strictly positive and finite: `+0` is not a valid scale or shape parameter.
fn finite_pos(x: &ExactNum) -> bool {
    x.is_positive() && !x.is_zero() && !x.is_inf()
}

fn nn_int(x: &ExactNum) -> bool {
    x.is_int() && !x.is_negative()
}

impl ExactNum {
    /// Standard-form normal density
    /// \(\varphi(x;\mu,\sigma)=\exp(-(x-\mu)^2/(2\sigma^2))/(\sigma\sqrt{2\pi})\).
    ///
    /// `sigma ≤ 0` or a non-finite parameter is `NaN`.
    ///
    /// # Precision
    ///
    /// - Algorithm: `exp` / `sqrt` / `π` at `p + WORD_BIT_SIZE`, then one rounding to `p`.
    /// - Bound: working precision `p + WORD_BIT_SIZE`.
    /// - MPFR oracle: no (composite of existing leaves).
    pub fn normal_pdf(
        &self,
        mu: &Self,
        sigma: &Self,
        p: usize,
        rm: RoundingMode,
        cc: &mut Consts,
    ) -> Self {
        if !crate::defs::precision_in_range(p) {
            return crate::defs::Refuse::refused();
        }
        self.normal_pdf_body(mu, sigma, p, rm, cc)
    }

    /// Body of [`Self::normal_pdf`]: the same computation without the ceiling check, for the kernels at
    /// working widths up to `MAX_INTERNAL_WORKING_WIDTH`.
    pub(crate) fn normal_pdf_body(
        &self,
        mu: &Self,
        sigma: &Self,
        p: usize,
        rm: RoundingMode,
        cc: &mut Consts,
    ) -> Self {
        let this = self.exact_copy_ext();
        let mu_c = mu.exact_copy_ext();
        let sigma_c = sigma.exact_copy_ext();
        Self::round_exact(
            self.inexact_accumulated() || mu.inexact_accumulated() || sigma.inexact_accumulated(),
            p,
            rm,
            |q, r| this.normal_pdf_word(&mu_c, &sigma_c, q, r, cc),
        )
    }

    /// Word-precision implementation of [`Self::normal_pdf`].
    fn normal_pdf_word(
        &self,
        mu: &Self,
        sigma: &Self,
        p: usize,
        rm: RoundingMode,
        cc: &mut Consts,
    ) -> Self {
        if self.is_nan() || mu.is_nan() || sigma.is_nan() {
            return NAN;
        }
        if !finite_pos(sigma) {
            return dist_nan();
        }
        if self.is_inf() {
            return ExactNum::from_u8_body(0, p);
        }
        let pw = work_p(p);
        let none = RoundingMode::None;
        let z = ExactNum::sub_ref_body(self, mu, pw, none);
        let two = ExactNum::from_u8_body(2, pw);
        let sig2 = sigma.sqr_body(pw, none);
        let expo = z
            .sqr_body(pw, none)
            .div_body(
                &ExactNum::from_u8_body(2, pw).mul_body(&sig2, pw, none),
                pw,
                none,
            )
            .neg();
        let num = expo.exp_body(pw, none, cc);
        let two_pi = two.mul_body(&cc.pi_body(pw, none), pw, none);
        let den = two_pi.sqrt_body(pw, none).mul_body(sigma, pw, none);
        num.div_body(&den, p, rm)
    }

    /// Normal CDF \(\Phi(x;\mu,\sigma)=(1+\mathrm{erf}((x-\mu)/(\sigma\sqrt{2})))/2\).
    ///
    /// `sigma ≤ 0` is `NaN`.
    ///
    /// # Precision
    ///
    /// - Algorithm: `erfc(−z)/2` (existing `erfc`) at `p + WORD_BIT_SIZE`.
    /// - Bound: working precision `p + WORD_BIT_SIZE`.
    /// - MPFR oracle: no (composite of `erfc`).
    pub fn normal_cdf(
        &self,
        mu: &Self,
        sigma: &Self,
        p: usize,
        rm: RoundingMode,
        cc: &mut Consts,
    ) -> Self {
        if !crate::defs::precision_in_range(p) {
            return crate::defs::Refuse::refused();
        }
        self.normal_cdf_body(mu, sigma, p, rm, cc)
    }

    /// Body of [`Self::normal_cdf`]: the same computation without the ceiling check, for the kernels at
    /// working widths up to `MAX_INTERNAL_WORKING_WIDTH`.
    pub(crate) fn normal_cdf_body(
        &self,
        mu: &Self,
        sigma: &Self,
        p: usize,
        rm: RoundingMode,
        cc: &mut Consts,
    ) -> Self {
        let this = self.exact_copy_ext();
        let mu_c = mu.exact_copy_ext();
        let sigma_c = sigma.exact_copy_ext();
        Self::round_exact(
            self.inexact_accumulated() || mu.inexact_accumulated() || sigma.inexact_accumulated(),
            p,
            rm,
            |q, r| this.normal_cdf_word(&mu_c, &sigma_c, q, r, cc),
        )
    }

    /// Word-precision implementation of [`Self::normal_cdf`].
    fn normal_cdf_word(
        &self,
        mu: &Self,
        sigma: &Self,
        p: usize,
        rm: RoundingMode,
        cc: &mut Consts,
    ) -> Self {
        if self.is_nan() || mu.is_nan() || sigma.is_nan() {
            return NAN;
        }
        if !finite_pos(sigma) {
            return dist_nan();
        }
        let pw = work_p(p);
        let none = RoundingMode::None;
        let two = ExactNum::from_u8_body(2, pw);
        let z = ExactNum::sub_ref_body(self, mu, pw, none).div_body(
            &two.sqrt_body(pw, none).mul_body(sigma, pw, none),
            pw,
            none,
        );
        // Φ = erfc(−z)/2 keeps full relative accuracy in the lower tail, where 1 + erf(z)
        // would cancel.
        z.neg().erfc_body(pw, none, cc).div_body(&two, p, rm)
    }

    /// Gamma density on the scale parameterization
    /// \(x^{\alpha-1}e^{-x/\beta}/(\beta^\alpha\Gamma(\alpha))\).
    ///
    /// Requires `x ≥ 0`, `alpha > 0`, `beta > 0`.
    ///
    /// # Precision
    ///
    /// - Algorithm: `pow` / `exp` / `gamma` at `p + WORD_BIT_SIZE`.
    /// - Bound: working precision `p + WORD_BIT_SIZE`.
    /// - MPFR oracle: no.
    pub fn gamma_pdf(
        &self,
        alpha: &Self,
        beta: &Self,
        p: usize,
        rm: RoundingMode,
        cc: &mut Consts,
    ) -> Self {
        if !crate::defs::precision_in_range(p) {
            return crate::defs::Refuse::refused();
        }
        self.gamma_pdf_body(alpha, beta, p, rm, cc)
    }

    /// Body of [`Self::gamma_pdf`]: the same computation without the ceiling check, for the kernels at
    /// working widths up to `MAX_INTERNAL_WORKING_WIDTH`.
    pub(crate) fn gamma_pdf_body(
        &self,
        alpha: &Self,
        beta: &Self,
        p: usize,
        rm: RoundingMode,
        cc: &mut Consts,
    ) -> Self {
        if self.is_nan() || alpha.is_nan() || beta.is_nan() {
            return NAN;
        }
        if self.is_negative() || !finite_pos(alpha) || !finite_pos(beta) {
            return dist_nan();
        }
        let pw = work_p(p);
        let none = RoundingMode::None;
        let am1 = ExactNum::from_u8_body(1, pw)
            .neg()
            .add_body(alpha, pw, none);
        let xb = ExactNum::div_ref_body(self, beta, pw, none);
        let num =
            self.pow_body(&am1, pw, none, cc)
                .mul_body(&xb.neg().exp_body(pw, none, cc), pw, none);
        let den =
            beta.pow_body(alpha, pw, none, cc)
                .mul_body(&alpha.gamma_body(pw, none, cc), pw, none);
        num.div_body(&den, p, rm)
    }

    /// Beta density \(x^{\alpha-1}(1-x)^{\beta-1}/B(\alpha,\beta)\) with
    /// \(B(\alpha,\beta)=\Gamma(\alpha)\Gamma(\beta)/\Gamma(\alpha+\beta)\).
    ///
    /// Requires `x ∈ [0, 1]`, `alpha > 0`, `beta > 0`.
    ///
    /// # Precision
    ///
    /// - Algorithm: `pow` / `gamma` at `p + WORD_BIT_SIZE`.
    /// - Bound: working precision `p + WORD_BIT_SIZE`.
    /// - MPFR oracle: no.
    pub fn beta_pdf(
        &self,
        alpha: &Self,
        beta: &Self,
        p: usize,
        rm: RoundingMode,
        cc: &mut Consts,
    ) -> Self {
        if !crate::defs::precision_in_range(p) {
            return crate::defs::Refuse::refused();
        }
        self.beta_pdf_body(alpha, beta, p, rm, cc)
    }

    /// Body of [`Self::beta_pdf`]: the same computation without the ceiling check, for the kernels at
    /// working widths up to `MAX_INTERNAL_WORKING_WIDTH`.
    pub(crate) fn beta_pdf_body(
        &self,
        alpha: &Self,
        beta: &Self,
        p: usize,
        rm: RoundingMode,
        cc: &mut Consts,
    ) -> Self {
        if self.is_nan() || alpha.is_nan() || beta.is_nan() {
            return NAN;
        }
        if self.is_negative()
            || matches!(self.compare(&ExactNum::from_u8_body(1, p)), Some(c) if c > 0)
            || !finite_pos(alpha)
            || !finite_pos(beta)
        {
            return dist_nan();
        }
        let pw = work_p(p);
        let none = RoundingMode::None;
        let one = ExactNum::from_u8_body(1, pw);
        let am1 = ExactNum::from_u8_body(1, pw)
            .neg()
            .add_body(alpha, pw, none);
        let bm1 = ExactNum::from_u8_body(1, pw).neg().add_body(beta, pw, none);
        let num = self.pow_body(&am1, pw, none, cc).mul_body(
            &one.sub_body(self, pw, none).pow_body(&bm1, pw, none, cc),
            pw,
            none,
        );
        let bfn = alpha
            .gamma_body(pw, none, cc)
            .mul_body(&beta.gamma_body(pw, none, cc), pw, none)
            .div_body(
                &ExactNum::add_ref_body(alpha, beta, pw, none).gamma_body(pw, none, cc),
                pw,
                none,
            );
        num.div_body(&bfn, p, rm)
    }

    /// Poisson PMF \(\lambda^k e^{-\lambda}/k!\) for a non-negative integer `self` \(= k\).
    ///
    /// # Precision
    ///
    /// - Algorithm: `pow` / `exp` / \(\Gamma(k+1)\) at `p + WORD_BIT_SIZE`.
    /// - Bound: working precision `p + WORD_BIT_SIZE`.
    /// - MPFR oracle: no.
    pub fn poisson_pmf(&self, lambda: &Self, p: usize, rm: RoundingMode, cc: &mut Consts) -> Self {
        if !crate::defs::precision_in_range(p) {
            return crate::defs::Refuse::refused();
        }
        self.poisson_pmf_body(lambda, p, rm, cc)
    }

    /// Body of [`Self::poisson_pmf`]: the same computation without the ceiling check, for the kernels at
    /// working widths up to `MAX_INTERNAL_WORKING_WIDTH`.
    pub(crate) fn poisson_pmf_body(
        &self,
        lambda: &Self,
        p: usize,
        rm: RoundingMode,
        cc: &mut Consts,
    ) -> Self {
        if self.is_nan() || lambda.is_nan() {
            return NAN;
        }
        if !nn_int(self) || lambda.is_negative() {
            return dist_nan();
        }
        let pw = work_p(p);
        let none = RoundingMode::None;
        let kf = ExactNum::from_u8_body(1, pw)
            .add_body(self, pw, none)
            .gamma_body(pw, none, cc);
        lambda
            .pow_body(self, pw, none, cc)
            .mul_body(&lambda.neg_via_mul().exp_body(pw, none, cc), pw, none)
            .div_body(&kf, p, rm)
    }

    /// Binomial PMF \(\binom{n}{k} \mathrm{prob}^k (1-\mathrm{prob})^{n-k}\).
    ///
    /// `self` is \(k\). Requires non-negative integers `k ≤ n` and `prob ∈ [0, 1]`.
    ///
    /// # Precision
    ///
    /// - Algorithm: multiplicative binomial coefficient, then `pow`.
    /// - Bound: working precision `p + WORD_BIT_SIZE`.
    /// - MPFR oracle: no.
    pub fn binomial_pmf(
        &self,
        n: &Self,
        prob: &Self,
        p: usize,
        rm: RoundingMode,
        cc: &mut Consts,
    ) -> Self {
        if !crate::defs::precision_in_range(p) {
            return crate::defs::Refuse::refused();
        }
        self.binomial_pmf_body(n, prob, p, rm, cc)
    }

    /// Body of [`Self::binomial_pmf`]: the same computation without the ceiling check, for the kernels at
    /// working widths up to `MAX_INTERNAL_WORKING_WIDTH`.
    pub(crate) fn binomial_pmf_body(
        &self,
        n: &Self,
        prob: &Self,
        p: usize,
        rm: RoundingMode,
        cc: &mut Consts,
    ) -> Self {
        if self.is_nan() || n.is_nan() || prob.is_nan() {
            return NAN;
        }
        if !nn_int(self)
            || !nn_int(n)
            || matches!(self.compare(n), Some(c) if c > 0)
            || prob.is_negative()
            || matches!(prob.compare(&ExactNum::from_u8_body(1, p)), Some(c) if c > 0)
        {
            return dist_nan();
        }
        let pw = work_p(p);
        let none = RoundingMode::None;
        let c = binom_mul(n, self, pw);
        let q = ExactNum::from_u8_body(1, pw).sub_body(prob, pw, none);
        let nmk = ExactNum::sub_ref_body(n, self, pw, none);
        c.mul_body(&prob.pow_body(self, pw, none, cc), pw, none)
            .mul_body(&q.pow_body(&nmk, pw, none, cc), pw, none)
            .set_prec_val(p, rm)
    }

    /// Chi-squared CDF \(P(k/2, x/2)=\gamma(k/2, x/2)/\Gamma(k/2)\).
    ///
    /// `self` is \(x\). Requires `x ≥ 0` and `k > 0`.
    ///
    /// # Precision
    ///
    /// - Algorithm: lower `gammainc` over `gamma` at `p + WORD_BIT_SIZE`.
    /// - Bound: working precision `p + WORD_BIT_SIZE`.
    /// - MPFR oracle: no.
    pub fn chi_squared_cdf(&self, k: &Self, p: usize, rm: RoundingMode, cc: &mut Consts) -> Self {
        if !crate::defs::precision_in_range(p) {
            return crate::defs::Refuse::refused();
        }
        self.chi_squared_cdf_body(k, p, rm, cc)
    }

    /// Body of [`Self::chi_squared_cdf`]: the same computation without the ceiling check, for the kernels at
    /// working widths up to `MAX_INTERNAL_WORKING_WIDTH`.
    pub(crate) fn chi_squared_cdf_body(
        &self,
        k: &Self,
        p: usize,
        rm: RoundingMode,
        cc: &mut Consts,
    ) -> Self {
        if self.is_nan() || k.is_nan() {
            return NAN;
        }
        if self.is_negative() || !finite_pos(k) {
            return dist_nan();
        }
        let pw = work_p(p);
        let none = RoundingMode::None;
        let two = ExactNum::from_u8_body(2, pw);
        let s = ExactNum::div_ref_body(k, &two, pw, none);
        let xh = ExactNum::div_ref_body(self, &two, pw, none);
        s.gammainc_body(&xh, pw, none, cc)
            .div_body(&s.gamma_body(pw, none, cc), p, rm)
    }

    /// Student-\(t\) density via \(\Gamma\):
    /// \(\Gamma((\nu+1)/2)/(\sqrt{\nu\pi}\,\Gamma(\nu/2))\,(1+x^2/\nu)^{-(\nu+1)/2}\).
    ///
    /// `self` is \(x\). Requires `nu > 0`.
    ///
    /// # Precision
    ///
    /// - Algorithm: `gamma` / `pow` / `sqrt` at `p + WORD_BIT_SIZE`.
    /// - Bound: working precision `p + WORD_BIT_SIZE`.
    /// - MPFR oracle: no.
    pub fn student_t_pdf(&self, nu: &Self, p: usize, rm: RoundingMode, cc: &mut Consts) -> Self {
        if !crate::defs::precision_in_range(p) {
            return crate::defs::Refuse::refused();
        }
        self.student_t_pdf_body(nu, p, rm, cc)
    }

    /// Body of [`Self::student_t_pdf`]: the same computation without the ceiling check, for the kernels at
    /// working widths up to `MAX_INTERNAL_WORKING_WIDTH`.
    pub(crate) fn student_t_pdf_body(
        &self,
        nu: &Self,
        p: usize,
        rm: RoundingMode,
        cc: &mut Consts,
    ) -> Self {
        if self.is_nan() || nu.is_nan() {
            return NAN;
        }
        if !finite_pos(nu) {
            return dist_nan();
        }
        let pw = work_p(p);
        let none = RoundingMode::None;
        let one = ExactNum::from_u8_body(1, pw);
        let two = ExactNum::from_u8_body(2, pw);
        let np1 = ExactNum::from_u8_body(1, pw).add_body(nu, pw, none);
        let half_np1 = np1.div_body(&two, pw, none);
        let half_n = ExactNum::div_ref_body(nu, &two, pw, none);
        let pref = half_np1.gamma_body(pw, none, cc).div_body(
            &cc.pi_body(pw, none)
                .mul_body(nu, pw, none)
                .sqrt_body(pw, none)
                .mul_body(&half_n.gamma_body(pw, none, cc), pw, none),
            pw,
            none,
        );
        let body = one
            .add_body(&self.sqr_body(pw, none).div_body(nu, pw, none), pw, none)
            .pow_body(&half_np1.neg(), pw, none, cc);
        pref.mul_body(&body, p, rm)
    }
}

fn binom_mul(n: &ExactNum, k: &ExactNum, pw: usize) -> ExactNum {
    let none = RoundingMode::None;
    let one = ExactNum::from_u8_body(1, pw);
    if k.is_zero() {
        return one;
    }
    let mut i = ExactNum::from_u8_body(1, pw);
    let mut c = ExactNum::from_u8_body(1, pw);
    // `term` = n - k + i, stepped with `i` (integers, exact)
    let mut term = ExactNum::sub_ref_body(n, k, pw, none).add_body(&one, pw, none);
    loop {
        c = c.mul_body(&term, pw, none).div_body(&i, pw, none);
        if i.compare(k) == Some(0) {
            return c;
        }
        i = i.add_body(&one, pw, none);
        term = term.add_body(&one, pw, none);
        if i.compare(k) == Some(1) {
            return c;
        }
    }
}

impl ExactNum {
    fn set_prec_val(mut self, p: usize, rm: RoundingMode) -> Self {
        let _ = self.set_precision_body(p, rm);
        self
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn dist_plan_golds() -> Result<(), crate::Error> {
        let p = 256;
        let rm = RoundingMode::ToEven;
        let mut cc = Consts::new()?;
        let zero = ExactNum::from_u8(0, p);
        let one = ExactNum::from_u8(1, p);
        let two = ExactNum::from_u8(2, p);

        let np = zero.normal_pdf(&zero, &one, p, rm, &mut cc);
        let two_pi = ExactNum::from_u8(2, p).mul(&cc.pi(p, rm), p, rm);
        let want_np = two_pi.sqrt(p, rm).reciprocal(p, rm);
        assert_eq!(np.compare(&want_np), Some(0));

        let nc = zero.normal_cdf(&zero, &one, p, rm, &mut cc);
        let half = ExactNum::from_u8(1, p).div(&two, p, rm);
        assert_eq!(nc.compare(&half), Some(0));

        let gp = one.gamma_pdf(&one, &one, p, rm, &mut cc);
        let em1 = ExactNum::from_i8(-1, p).exp(p, rm, &mut cc);
        assert_eq!(gp.compare(&em1), Some(0));

        let po = zero.poisson_pmf(&one, p, rm, &mut cc);
        assert_eq!(po.compare(&em1), Some(0));

        // χ²(2) CDF at the 95% table quantile −2 ln(0.05) = 2 ln 20 is exactly 19/20.
        let twenty = ExactNum::from_u8(20, p);
        let x95 = ExactNum::from_u8(2, p).mul(&twenty.ln(p, rm, &mut cc), p, rm);
        let chi = x95.chi_squared_cdf(&two, p, rm, &mut cc);
        let table = ExactNum::from_u8(19, p).div(&ExactNum::from_u8(20, p), p, rm);
        assert_eq!(chi.compare(&table), Some(0));

        assert!(one.normal_pdf(&zero, &zero, p, rm, &mut cc).is_nan());
        assert!(ExactNum::from_i8(-1, p)
            .poisson_pmf(&one, p, rm, &mut cc)
            .is_nan());
        Ok(())
    }
}
