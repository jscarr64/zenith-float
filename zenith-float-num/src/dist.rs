//! Real distribution PDF / CDF / PMF kernels on [`ExactNum`].
//!
//! Domain contract (Jeff 2026-12-27): outside its support a density or PMF is the true `0`
//! and a CDF is the true `0` below the support and `1` above it, never a refusal. Invalid
//! parameters (a non-positive shape or scale, a probability outside `[0, 1]`, ...) and NaN
//! inputs remain NaN; parameter validation wins over the support check, so a call with both
//! an invalid parameter and an out-of-support `x` is NaN.
//!
//! Quantile kernels take the probability `q` as `self` (Jeff 2026-12-30): `q` outside
//! `[0, 1]` is NaN, `q = 0` and `q = 1` are the support bounds (finite where the support
//! is bounded, `±∞` where it is not), and parameter validation wins over the `q` check.
//! Discrete quantiles (E3) are the generalized inverse with no interpolation: for
//! `0 < q ≤ 1` the smallest support integer `k` with `CDF(k) ≥ q` (`+∞` when no finite
//! `k` reaches `q`, e.g. `prob = 0` geometric), and `q = 0` is the lower support bound.
//! A degenerate mass therefore answers its mass point at `q = 1` (Poisson `lambda = 0`,
//! geometric / negative-binomial `prob = 1`, binomial `prob = 0`), not the nominal top.
//!
//! Multivariate kernels (Jeff 2026-01-01) are associated functions on slices:
//! `multivariate_normal_pdf` / `multivariate_normal_log_pdf` (row-major covariance,
//! private Cholesky substrate), `dirichlet_pdf` / `dirichlet_log_pdf` (exact
//! simplex support), and `wishart_pdf` / `wishart_log_pdf` (row-major matrix and
//! scale matrix, real degrees of freedom). An asymmetric or singular covariance
//! or scale matrix and any invalid parameter are NaN with parameter validation
//! first; outside the support the density is the true `0` and the log density
//! `-∞`, with a singular Wishart matrix answered by the formula limit. They are
//! not wired into `expr!`, which is scalar-only.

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
    x.is_int() && !below_zero(x)
}

/// Strictly below zero: `-0` is zero, inside every support that contains `0`.
fn below_zero(x: &ExactNum) -> bool {
    x.is_negative() && !x.is_zero()
}

fn zero_at(p: usize) -> ExactNum {
    ExactNum::from_u8_body(0, p)
}

fn one_at(p: usize) -> ExactNum {
    ExactNum::from_u8_body(1, p)
}

fn gt_one(x: &ExactNum, p: usize) -> bool {
    matches!(x.compare(&one_at(p)), Some(c) if c > 0)
}

/// Quantile probability outside `[0, 1]`: `-0` is `0`, inside; `±∞` is outside.
fn q_out_of_range(q: &ExactNum, p: usize) -> bool {
    below_zero(q) || gt_one(q, p)
}

impl ExactNum {
    /// Standard-form normal density
    /// \(\varphi(x;\mu,\sigma)=\exp(-(x-\mu)^2/(2\sigma^2))/(\sigma\sqrt{2\pi})\).
    ///
    /// Support all reals: `x = ±∞` is `0`. `sigma ≤ 0` or a non-finite `sigma` is `NaN`.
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
    /// Support all reals: `x = -∞` is `0`, `x = +∞` is `1`. `sigma ≤ 0` is `NaN`.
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
    /// Support `x ≥ 0`: `x < 0` (or `+∞`) is `0`. `alpha ≤ 0` or `beta ≤ 0` is `NaN`.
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
        if !finite_pos(alpha) || !finite_pos(beta) {
            return dist_nan();
        }
        if below_zero(self) || self.is_inf() {
            return zero_at(p);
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

    /// Gamma CDF on the scale parameterization: the regularized lower incomplete gamma
    /// \(P(\alpha, x/\beta)=\gamma(\alpha, x/\beta)/\Gamma(\alpha)\).
    ///
    /// Support `x ≥ 0`: `x < 0` is `0`, `x = +∞` is `1`. `alpha ≤ 0` or `beta ≤ 0` is `NaN`.
    ///
    /// # Precision
    ///
    /// - Algorithm: lower `gammainc` below `x/β < α + 1`, else `1` minus the upper tail
    ///   `gammainc_upper` over `gamma`, at `p + WORD_BIT_SIZE`.
    /// - Bound: working precision `p + WORD_BIT_SIZE`.
    /// - MPFR oracle: no (composite of `gammainc` / `gammainc_upper`).
    pub fn gamma_cdf(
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
        self.gamma_cdf_body(alpha, beta, p, rm, cc)
    }

    /// Body of [`Self::gamma_cdf`]: the same computation without the ceiling check, for the kernels at
    /// working widths up to `MAX_INTERNAL_WORKING_WIDTH`.
    pub(crate) fn gamma_cdf_body(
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
        if !finite_pos(alpha) || !finite_pos(beta) {
            return dist_nan();
        }
        if below_zero(self) {
            return zero_at(p);
        }
        if self.is_inf() {
            return one_at(p);
        }
        let pw = work_p(p);
        let none = RoundingMode::None;
        let t = ExactNum::div_ref_body(self, beta, pw, none);
        let g = alpha.gamma_body(pw, none, cc);
        let ap1 = one_at(pw).add_body(alpha, pw, none);
        if t.compare(&ap1) == Some(-1) {
            alpha.gammainc_body(&t, pw, none, cc).div_body(&g, p, rm)
        } else {
            let upper = alpha
                .gammainc_upper_body(&t, pw, none, cc)
                .div_body(&g, pw, none);
            one_at(pw).sub_body(&upper, p, rm)
        }
    }

    /// Beta density \(x^{\alpha-1}(1-x)^{\beta-1}/B(\alpha,\beta)\) with
    /// \(B(\alpha,\beta)=\Gamma(\alpha)\Gamma(\beta)/\Gamma(\alpha+\beta)\).
    ///
    /// Support `x ∈ [0, 1]`: outside it the density is `0`. `alpha ≤ 0` or `beta ≤ 0` is `NaN`.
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
        if !finite_pos(alpha) || !finite_pos(beta) {
            return dist_nan();
        }
        if below_zero(self) || gt_one(self, p) {
            return zero_at(p);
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

    /// Beta CDF: the regularized incomplete beta \(I_x(\alpha,\beta)\).
    ///
    /// Support `x ∈ [0, 1]`: `x < 0` is `0`, `x > 1` is `1`. `alpha ≤ 0` or `beta ≤ 0` is `NaN`.
    ///
    /// # Precision
    ///
    /// - Algorithm: existing regularized `betainc` at `p + WORD_BIT_SIZE`, one final rounding.
    /// - Bound: working precision `p + WORD_BIT_SIZE`.
    /// - MPFR oracle: no (composite of `betainc`).
    pub fn beta_cdf(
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
        self.beta_cdf_body(alpha, beta, p, rm, cc)
    }

    /// Body of [`Self::beta_cdf`]: the same computation without the ceiling check, for the kernels at
    /// working widths up to `MAX_INTERNAL_WORKING_WIDTH`.
    pub(crate) fn beta_cdf_body(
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
        if !finite_pos(alpha) || !finite_pos(beta) {
            return dist_nan();
        }
        if below_zero(self) {
            return zero_at(p);
        }
        if gt_one(self, p) {
            return one_at(p);
        }
        let pw = work_p(p);
        alpha
            .betainc_body(beta, self, pw, RoundingMode::None, cc)
            .set_prec_val(p, rm)
    }

    /// Poisson PMF \(\lambda^k e^{-\lambda}/k!\) for a non-negative integer `self` \(= k\).
    ///
    /// Support is the non-negative integers: any other `k` is `0`. `lambda < 0` or
    /// `lambda = +∞` is `NaN`; `lambda = 0` is the degenerate mass at `k = 0`.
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
        if below_zero(lambda) || lambda.is_inf() {
            return dist_nan();
        }
        if !nn_int(self) {
            return zero_at(p);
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

    /// Poisson CDF \(P(X \le x)\) for real `self` \(= x\): the mass at integers up to
    /// \(\lfloor x\rfloor\), i.e. the regularized upper incomplete gamma
    /// \(\Gamma(\lfloor x\rfloor+1,\lambda)/\Gamma(\lfloor x\rfloor+1)\).
    ///
    /// `x < 0` is `0`, `x = +∞` is `1`. `lambda < 0` or `lambda = +∞` is `NaN`;
    /// `lambda = 0` is the degenerate mass at `0`, so the CDF is `1` for `x ≥ 0`.
    ///
    /// # Precision
    ///
    /// - Algorithm: `gammainc_upper` over `gamma` at `p + WORD_BIT_SIZE`.
    /// - Bound: working precision `p + WORD_BIT_SIZE`.
    /// - MPFR oracle: no (composite of `gammainc_upper`).
    pub fn poisson_cdf(&self, lambda: &Self, p: usize, rm: RoundingMode, cc: &mut Consts) -> Self {
        if !crate::defs::precision_in_range(p) {
            return crate::defs::Refuse::refused();
        }
        self.poisson_cdf_body(lambda, p, rm, cc)
    }

    /// Body of [`Self::poisson_cdf`]: the same computation without the ceiling check, for the kernels at
    /// working widths up to `MAX_INTERNAL_WORKING_WIDTH`.
    pub(crate) fn poisson_cdf_body(
        &self,
        lambda: &Self,
        p: usize,
        rm: RoundingMode,
        cc: &mut Consts,
    ) -> Self {
        if self.is_nan() || lambda.is_nan() {
            return NAN;
        }
        if below_zero(lambda) || lambda.is_inf() {
            return dist_nan();
        }
        if below_zero(self) {
            return zero_at(p);
        }
        if self.is_inf() || lambda.is_zero() {
            return one_at(p);
        }
        let pw = work_p(p);
        let none = RoundingMode::None;
        let kp1 = one_at(pw).add_body(&self.floor_ref(), pw, none);
        kp1.gammainc_upper_body(lambda, pw, none, cc)
            .div_body(&kp1.gamma_body(pw, none, cc), p, rm)
    }

    /// Binomial PMF \(\binom{n}{k} \mathrm{prob}^k (1-\mathrm{prob})^{n-k}\).
    ///
    /// `self` is \(k\). Support is the integers `0 ≤ k ≤ n`: any other `k` is `0`.
    /// A non-integer or negative `n`, or `prob` outside `[0, 1]`, is `NaN`.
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
        if !nn_int(n) || below_zero(prob) || gt_one(prob, p) {
            return dist_nan();
        }
        if !nn_int(self) || matches!(self.compare(n), Some(c) if c > 0) {
            return zero_at(p);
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

    /// Binomial CDF \(P(X \le x)\) for real `self` \(= x\): the mass at integers up to
    /// \(\lfloor x\rfloor\), i.e. \(I_{1-\mathrm{prob}}(n-\lfloor x\rfloor, \lfloor x\rfloor+1)\).
    ///
    /// `x < 0` is `0`, `x ≥ n` is `1`. A non-integer or negative `n`, or `prob` outside
    /// `[0, 1]`, is `NaN`.
    ///
    /// # Precision
    ///
    /// - Algorithm: existing regularized `betainc` at `p + WORD_BIT_SIZE`, one final rounding.
    /// - Bound: working precision `p + WORD_BIT_SIZE`.
    /// - MPFR oracle: no (composite of `betainc`).
    pub fn binomial_cdf(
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
        self.binomial_cdf_body(n, prob, p, rm, cc)
    }

    /// Body of [`Self::binomial_cdf`]: the same computation without the ceiling check, for the kernels at
    /// working widths up to `MAX_INTERNAL_WORKING_WIDTH`.
    pub(crate) fn binomial_cdf_body(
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
        if !nn_int(n) || below_zero(prob) || gt_one(prob, p) {
            return dist_nan();
        }
        if below_zero(self) {
            return zero_at(p);
        }
        let k = self.floor_ref();
        if matches!(k.compare(n), Some(c) if c >= 0) {
            return one_at(p);
        }
        if prob.is_zero() {
            return one_at(p);
        }
        if prob.compare(&one_at(p)) == Some(0) {
            return zero_at(p);
        }
        let pw = work_p(p);
        let none = RoundingMode::None;
        let a = ExactNum::sub_ref_body(n, &k, pw, none);
        let b = one_at(pw).add_body(&k, pw, none);
        let x = one_at(pw).sub_body(prob, pw, none);
        a.betainc_body(&b, &x, pw, none, cc).set_prec_val(p, rm)
    }

    /// Chi-squared density \(x^{k/2-1}e^{-x/2}/(2^{k/2}\Gamma(k/2))\).
    ///
    /// `self` is \(x\). Support `x ≥ 0`: `x < 0` (or `+∞`) is `0`. `k ≤ 0` is `NaN`.
    ///
    /// # Precision
    ///
    /// - Algorithm: `pow` / `exp` / `gamma` at `p + WORD_BIT_SIZE`.
    /// - Bound: working precision `p + WORD_BIT_SIZE`.
    /// - MPFR oracle: no.
    pub fn chi_squared_pdf(&self, k: &Self, p: usize, rm: RoundingMode, cc: &mut Consts) -> Self {
        if !crate::defs::precision_in_range(p) {
            return crate::defs::Refuse::refused();
        }
        self.chi_squared_pdf_body(k, p, rm, cc)
    }

    /// Body of [`Self::chi_squared_pdf`]: the same computation without the ceiling check, for the kernels at
    /// working widths up to `MAX_INTERNAL_WORKING_WIDTH`.
    pub(crate) fn chi_squared_pdf_body(
        &self,
        k: &Self,
        p: usize,
        rm: RoundingMode,
        cc: &mut Consts,
    ) -> Self {
        if self.is_nan() || k.is_nan() {
            return NAN;
        }
        if !finite_pos(k) {
            return dist_nan();
        }
        if below_zero(self) || self.is_inf() {
            return zero_at(p);
        }
        let pw = work_p(p);
        let none = RoundingMode::None;
        let two = ExactNum::from_u8_body(2, pw);
        let half_k = ExactNum::div_ref_body(k, &two, pw, none);
        let expo = one_at(pw).neg().add_body(&half_k, pw, none);
        let xh = ExactNum::div_ref_body(self, &two, pw, none);
        let num =
            self.pow_body(&expo, pw, none, cc)
                .mul_body(&xh.neg().exp_body(pw, none, cc), pw, none);
        let den = two.pow_body(&half_k, pw, none, cc).mul_body(
            &half_k.gamma_body(pw, none, cc),
            pw,
            none,
        );
        num.div_body(&den, p, rm)
    }

    /// Chi-squared CDF \(P(k/2, x/2)=\gamma(k/2, x/2)/\Gamma(k/2)\).
    ///
    /// `self` is \(x\). Support `x ≥ 0`: `x < 0` is `0`, `x = +∞` is `1`. `k ≤ 0` is `NaN`.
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
        if !finite_pos(k) {
            return dist_nan();
        }
        if below_zero(self) {
            return zero_at(p);
        }
        if self.is_inf() {
            return one_at(p);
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
    /// `self` is \(x\), support all reals: `x = ±∞` is `0`. `nu ≤ 0` is `NaN`.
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
        if self.is_inf() {
            return zero_at(p);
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

    /// Student-\(t\) CDF via the regularized incomplete beta: with
    /// \(x_b=\nu/(\nu+x^2)\), \(F(x)=I_{x_b}(\nu/2,1/2)/2\) for `x < 0` and
    /// \(1-I_{x_b}(\nu/2,1/2)/2\) for `x > 0`.
    ///
    /// `self` is \(x\), support all reals: `x = -∞` is `0`, `x = +∞` is `1`, `x = 0` is `1/2`.
    /// `nu ≤ 0` is `NaN`.
    ///
    /// # Precision
    ///
    /// - Algorithm: existing regularized `betainc` at `p + WORD_BIT_SIZE`; the tail form keeps
    ///   the small tail as the computed quantity on both sides.
    /// - Bound: working precision `p + WORD_BIT_SIZE`.
    /// - MPFR oracle: no (composite of `betainc`).
    pub fn student_t_cdf(&self, nu: &Self, p: usize, rm: RoundingMode, cc: &mut Consts) -> Self {
        if !crate::defs::precision_in_range(p) {
            return crate::defs::Refuse::refused();
        }
        self.student_t_cdf_body(nu, p, rm, cc)
    }

    /// Body of [`Self::student_t_cdf`]: the same computation without the ceiling check, for the kernels at
    /// working widths up to `MAX_INTERNAL_WORKING_WIDTH`.
    pub(crate) fn student_t_cdf_body(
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
        if self.is_inf() {
            return if self.is_negative() { zero_at(p) } else { one_at(p) };
        }
        if self.is_zero() {
            return one_at(p).div_body(&ExactNum::from_u8_body(2, p), p, rm);
        }
        let pw = work_p(p);
        let none = RoundingMode::None;
        let two = ExactNum::from_u8_body(2, pw);
        let xb = ExactNum::div_ref_body(
            nu,
            &ExactNum::add_ref_body(nu, &self.sqr_body(pw, none), pw, none),
            pw,
            none,
        );
        let half_nu = ExactNum::div_ref_body(nu, &two, pw, none);
        let half = one_at(pw).div_body(&two, pw, none);
        let half_ib = half_nu
            .betainc_body(&half, &xb, pw, none, cc)
            .div_body(&two, pw, none);
        if below_zero(self) {
            half_ib.set_prec_val(p, rm)
        } else {
            one_at(pw).sub_body(&half_ib, p, rm)
        }
    }

    /// Exponential density with rate `lambda`: \(\lambda e^{-\lambda x}\).
    ///
    /// Support `x ≥ 0`: `x < 0` (or `+∞`) is `0`. `lambda ≤ 0` or non-finite is `NaN`.
    ///
    /// # Precision
    ///
    /// - Algorithm: `exp` at `p + WORD_BIT_SIZE`, one final rounding.
    /// - Bound: working precision `p + WORD_BIT_SIZE`.
    /// - MPFR oracle: no.
    pub fn exponential_pdf(
        &self,
        lambda: &Self,
        p: usize,
        rm: RoundingMode,
        cc: &mut Consts,
    ) -> Self {
        if !crate::defs::precision_in_range(p) {
            return crate::defs::Refuse::refused();
        }
        self.exponential_pdf_body(lambda, p, rm, cc)
    }

    /// Body of [`Self::exponential_pdf`]: the same computation without the ceiling check, for the kernels at
    /// working widths up to `MAX_INTERNAL_WORKING_WIDTH`.
    pub(crate) fn exponential_pdf_body(
        &self,
        lambda: &Self,
        p: usize,
        rm: RoundingMode,
        cc: &mut Consts,
    ) -> Self {
        if self.is_nan() || lambda.is_nan() {
            return NAN;
        }
        if !finite_pos(lambda) {
            return dist_nan();
        }
        if below_zero(self) || self.is_inf() {
            return zero_at(p);
        }
        let pw = work_p(p);
        let none = RoundingMode::None;
        let lx = ExactNum::mul_ref_body(lambda, self, pw, none);
        ExactNum::mul_ref_body(lambda, &lx.neg().exp_body(pw, none, cc), p, rm)
    }

    /// Exponential CDF with rate `lambda`: \(1-e^{-\lambda x}\).
    ///
    /// Support `x ≥ 0`: `x < 0` is `0`, `x = +∞` is `1`. `lambda ≤ 0` or non-finite is `NaN`.
    ///
    /// # Precision
    ///
    /// - Algorithm: `-expm1(-λx)` at `p + WORD_BIT_SIZE`, so small `λx` keeps full relative
    ///   accuracy; one final rounding.
    /// - Bound: working precision `p + WORD_BIT_SIZE`.
    /// - MPFR oracle: no.
    pub fn exponential_cdf(
        &self,
        lambda: &Self,
        p: usize,
        rm: RoundingMode,
        cc: &mut Consts,
    ) -> Self {
        if !crate::defs::precision_in_range(p) {
            return crate::defs::Refuse::refused();
        }
        self.exponential_cdf_body(lambda, p, rm, cc)
    }

    /// Body of [`Self::exponential_cdf`]: the same computation without the ceiling check, for the kernels at
    /// working widths up to `MAX_INTERNAL_WORKING_WIDTH`.
    pub(crate) fn exponential_cdf_body(
        &self,
        lambda: &Self,
        p: usize,
        rm: RoundingMode,
        cc: &mut Consts,
    ) -> Self {
        if self.is_nan() || lambda.is_nan() {
            return NAN;
        }
        if !finite_pos(lambda) {
            return dist_nan();
        }
        if below_zero(self) {
            return zero_at(p);
        }
        if self.is_inf() {
            return one_at(p);
        }
        let pw = work_p(p);
        let none = RoundingMode::None;
        let lx = ExactNum::mul_ref_body(lambda, self, pw, none);
        lx.neg().expm1_body(pw, none, cc).neg().set_prec_val(p, rm)
    }

    /// Uniform density on `[a, b]`: `1/(b-a)` inside, endpoints included.
    ///
    /// Outside `[a, b]` the density is `0`. Non-finite endpoints or `a ≥ b` is `NaN`.
    ///
    /// # Precision
    ///
    /// - Algorithm: one subtraction and one division at `p + WORD_BIT_SIZE`.
    /// - Bound: working precision `p + WORD_BIT_SIZE`.
    /// - MPFR oracle: no.
    pub fn uniform_pdf(
        &self,
        a: &Self,
        b: &Self,
        p: usize,
        rm: RoundingMode,
        cc: &mut Consts,
    ) -> Self {
        if !crate::defs::precision_in_range(p) {
            return crate::defs::Refuse::refused();
        }
        self.uniform_pdf_body(a, b, p, rm, cc)
    }

    /// Body of [`Self::uniform_pdf`]: the same computation without the ceiling check, for the kernels at
    /// working widths up to `MAX_INTERNAL_WORKING_WIDTH`.
    pub(crate) fn uniform_pdf_body(
        &self,
        a: &Self,
        b: &Self,
        p: usize,
        rm: RoundingMode,
        cc: &mut Consts,
    ) -> Self {
        let _ = cc;
        if self.is_nan() || a.is_nan() || b.is_nan() {
            return NAN;
        }
        if a.is_inf() || b.is_inf() || a.compare(b) != Some(-1) {
            return dist_nan();
        }
        if matches!(self.compare(a), Some(c) if c < 0)
            || matches!(self.compare(b), Some(c) if c > 0)
        {
            return zero_at(p);
        }
        let pw = work_p(p);
        let width = ExactNum::sub_ref_body(b, a, pw, RoundingMode::None);
        one_at(pw).div_body(&width, p, rm)
    }

    /// Uniform CDF on `[a, b]`: `0` below `a`, `(x-a)/(b-a)` on `[a, b]`, `1` at and above `b`.
    ///
    /// Non-finite endpoints or `a ≥ b` is `NaN`.
    ///
    /// # Precision
    ///
    /// - Algorithm: two subtractions and one division at `p + WORD_BIT_SIZE`.
    /// - Bound: working precision `p + WORD_BIT_SIZE`.
    /// - MPFR oracle: no.
    pub fn uniform_cdf(
        &self,
        a: &Self,
        b: &Self,
        p: usize,
        rm: RoundingMode,
        cc: &mut Consts,
    ) -> Self {
        if !crate::defs::precision_in_range(p) {
            return crate::defs::Refuse::refused();
        }
        self.uniform_cdf_body(a, b, p, rm, cc)
    }

    /// Body of [`Self::uniform_cdf`]: the same computation without the ceiling check, for the kernels at
    /// working widths up to `MAX_INTERNAL_WORKING_WIDTH`.
    pub(crate) fn uniform_cdf_body(
        &self,
        a: &Self,
        b: &Self,
        p: usize,
        rm: RoundingMode,
        cc: &mut Consts,
    ) -> Self {
        let _ = cc;
        if self.is_nan() || a.is_nan() || b.is_nan() {
            return NAN;
        }
        if a.is_inf() || b.is_inf() || a.compare(b) != Some(-1) {
            return dist_nan();
        }
        if matches!(self.compare(a), Some(c) if c < 0) {
            return zero_at(p);
        }
        if matches!(self.compare(b), Some(c) if c >= 0) {
            return one_at(p);
        }
        let pw = work_p(p);
        let none = RoundingMode::None;
        let num = ExactNum::sub_ref_body(self, a, pw, none);
        let width = ExactNum::sub_ref_body(b, a, pw, none);
        num.div_body(&width, p, rm)
    }

    /// F-distribution density with `d1` and `d2` degrees of freedom:
    /// \(\frac{1}{B(d_1/2,d_2/2)}\left(\frac{d_1}{d_2}\right)^{d_1/2}
    /// x^{d_1/2-1}\left(1+\frac{d_1}{d_2}x\right)^{-(d_1+d_2)/2}\).
    ///
    /// `self` is \(x\). Support `x ≥ 0`: `x < 0` (or `+∞`) is `0`. At `x = 0` the
    /// density is `+∞` for `d1 < 2`, `1` for `d1 = 2`, and `0` for `d1 > 2`.
    /// `d1 ≤ 0`, `d2 ≤ 0`, or a non-finite degree of freedom is `NaN`.
    ///
    /// # Precision
    ///
    /// - Algorithm: `pow` / `gamma` at `p + WORD_BIT_SIZE`, one final rounding.
    /// - Bound: working precision `p + WORD_BIT_SIZE`.
    /// - MPFR oracle: no.
    pub fn f_pdf(&self, d1: &Self, d2: &Self, p: usize, rm: RoundingMode, cc: &mut Consts) -> Self {
        if !crate::defs::precision_in_range(p) {
            return crate::defs::Refuse::refused();
        }
        self.f_pdf_body(d1, d2, p, rm, cc)
    }

    /// Body of [`Self::f_pdf`]: the same computation without the ceiling check, for the kernels at
    /// working widths up to `MAX_INTERNAL_WORKING_WIDTH`.
    pub(crate) fn f_pdf_body(
        &self,
        d1: &Self,
        d2: &Self,
        p: usize,
        rm: RoundingMode,
        cc: &mut Consts,
    ) -> Self {
        if self.is_nan() || d1.is_nan() || d2.is_nan() {
            return NAN;
        }
        if !finite_pos(d1) || !finite_pos(d2) {
            return dist_nan();
        }
        if below_zero(self) || self.is_inf() {
            return zero_at(p);
        }
        if self.is_zero() {
            return match d1.compare(&ExactNum::from_u8_body(2, p)) {
                Some(-1) => crate::INF_POS,
                Some(0) => one_at(p),
                _ => zero_at(p),
            };
        }
        let pw = work_p(p);
        let none = RoundingMode::None;
        let two = ExactNum::from_u8_body(2, pw);
        let half_d1 = ExactNum::div_ref_body(d1, &two, pw, none);
        let half_d2 = ExactNum::div_ref_body(d2, &two, pw, none);
        let half_sum = ExactNum::add_ref_body(&half_d1, &half_d2, pw, none);
        let ratio = ExactNum::div_ref_body(d1, d2, pw, none);
        let expo = one_at(pw).neg().add_body(&half_d1, pw, none);
        let base = one_at(pw).add_body(&ExactNum::mul_ref_body(&ratio, self, pw, none), pw, none);
        let num = ratio.pow_body(&half_d1, pw, none, cc).mul_body(
            &self.pow_body(&expo, pw, none, cc),
            pw,
            none,
        );
        let bfn = half_d1
            .gamma_body(pw, none, cc)
            .mul_body(&half_d2.gamma_body(pw, none, cc), pw, none)
            .div_body(&half_sum.gamma_body(pw, none, cc), pw, none);
        let den = bfn.mul_body(&base.pow_body(&half_sum, pw, none, cc), pw, none);
        num.div_body(&den, p, rm)
    }

    /// F-distribution CDF with `d1` and `d2` degrees of freedom: the regularized
    /// incomplete beta \(I_z(d_1/2,d_2/2)\) at \(z=d_1x/(d_1x+d_2)\).
    ///
    /// `self` is \(x\). Support `x ≥ 0`: `x < 0` is `0`, `x = +∞` is `1`, `x = 0` is `0`.
    /// `d1 ≤ 0`, `d2 ≤ 0`, or a non-finite degree of freedom is `NaN`.
    ///
    /// # Precision
    ///
    /// - Algorithm: existing regularized `betainc` at `p + WORD_BIT_SIZE`; past
    ///   `d1*x > d2` the complement argument `d2/(d1*x+d2)` is formed directly and
    ///   subtracted from `1`, so the small upper tail is the computed quantity.
    /// - Bound: working precision `p + WORD_BIT_SIZE`.
    /// - MPFR oracle: no (composite of `betainc`).
    pub fn f_cdf(&self, d1: &Self, d2: &Self, p: usize, rm: RoundingMode, cc: &mut Consts) -> Self {
        if !crate::defs::precision_in_range(p) {
            return crate::defs::Refuse::refused();
        }
        self.f_cdf_body(d1, d2, p, rm, cc)
    }

    /// Body of [`Self::f_cdf`]: the same computation without the ceiling check, for the kernels at
    /// working widths up to `MAX_INTERNAL_WORKING_WIDTH`.
    pub(crate) fn f_cdf_body(
        &self,
        d1: &Self,
        d2: &Self,
        p: usize,
        rm: RoundingMode,
        cc: &mut Consts,
    ) -> Self {
        if self.is_nan() || d1.is_nan() || d2.is_nan() {
            return NAN;
        }
        if !finite_pos(d1) || !finite_pos(d2) {
            return dist_nan();
        }
        if below_zero(self) {
            return zero_at(p);
        }
        if self.is_inf() {
            return one_at(p);
        }
        if self.is_zero() {
            return zero_at(p);
        }
        let pw = work_p(p);
        let none = RoundingMode::None;
        let two = ExactNum::from_u8_body(2, pw);
        let half_d1 = ExactNum::div_ref_body(d1, &two, pw, none);
        let half_d2 = ExactNum::div_ref_body(d2, &two, pw, none);
        let d1x = ExactNum::mul_ref_body(d1, self, pw, none);
        let denom = ExactNum::add_ref_body(&d1x, d2, pw, none);
        if d1x.compare(d2) == Some(1) {
            let w = ExactNum::div_ref_body(d2, &denom, pw, none);
            let tail = half_d2.betainc_body(&half_d1, &w, pw, none, cc);
            one_at(pw).sub_body(&tail, p, rm)
        } else {
            let z = ExactNum::div_ref_body(&d1x, &denom, pw, none);
            half_d1
                .betainc_body(&half_d2, &z, pw, none, cc)
                .set_prec_val(p, rm)
        }
    }
    /// Weibull density with shape `k` and scale `lambda`:
    /// \((k/\lambda)(x/\lambda)^{k-1}e^{-(x/\lambda)^k}\).
    ///
    /// `self` is \(x\). Support `x ≥ 0`: `x < 0` (or `+∞`) is `0`. At `x = 0` the
    /// density is `+∞` for `k < 1`, `1/lambda` for `k = 1`, and `0` for `k > 1`.
    /// `k ≤ 0`, `lambda ≤ 0`, or a non-finite parameter is `NaN`.
    ///
    /// # Precision
    ///
    /// - Algorithm: `pow` / `exp` at `p + WORD_BIT_SIZE`, one final rounding.
    /// - Bound: working precision `p + WORD_BIT_SIZE`.
    /// - MPFR oracle: no.
    pub fn weibull_pdf(
        &self,
        k: &Self,
        lambda: &Self,
        p: usize,
        rm: RoundingMode,
        cc: &mut Consts,
    ) -> Self {
        if !crate::defs::precision_in_range(p) {
            return crate::defs::Refuse::refused();
        }
        self.weibull_pdf_body(k, lambda, p, rm, cc)
    }

    /// Body of [`Self::weibull_pdf`]: the same computation without the ceiling check, for the kernels at
    /// working widths up to `MAX_INTERNAL_WORKING_WIDTH`.
    pub(crate) fn weibull_pdf_body(
        &self,
        k: &Self,
        lambda: &Self,
        p: usize,
        rm: RoundingMode,
        cc: &mut Consts,
    ) -> Self {
        if self.is_nan() || k.is_nan() || lambda.is_nan() {
            return NAN;
        }
        if !finite_pos(k) || !finite_pos(lambda) {
            return dist_nan();
        }
        if below_zero(self) || self.is_inf() {
            return zero_at(p);
        }
        if self.is_zero() {
            return match k.compare(&one_at(p)) {
                Some(-1) => crate::INF_POS,
                Some(0) => one_at(p).div_body(lambda, p, rm),
                _ => zero_at(p),
            };
        }
        let pw = work_p(p);
        let none = RoundingMode::None;
        let t = ExactNum::div_ref_body(self, lambda, pw, none);
        let km1 = ExactNum::sub_ref_body(k, &one_at(pw), pw, none);
        let head = ExactNum::div_ref_body(k, lambda, pw, none).mul_body(
            &t.pow_body(&km1, pw, none, cc),
            pw,
            none,
        );
        let tail = t.pow_body(k, pw, none, cc).neg().exp_body(pw, none, cc);
        head.mul_body(&tail, p, rm)
    }

    /// Weibull CDF with shape `k` and scale `lambda`: \(1-e^{-(x/\lambda)^k}\).
    ///
    /// `self` is \(x\). Support `x ≥ 0`: `x < 0` is `0`, `x = +∞` is `1`, `x = 0` is `0`.
    /// `k ≤ 0`, `lambda ≤ 0`, or a non-finite parameter is `NaN`.
    ///
    /// # Precision
    ///
    /// - Algorithm: `-expm1(-(x/lambda)^k)` at `p + WORD_BIT_SIZE`, so small CDF values
    ///   keep full relative accuracy; one final rounding.
    /// - Bound: working precision `p + WORD_BIT_SIZE`.
    /// - MPFR oracle: no.
    pub fn weibull_cdf(
        &self,
        k: &Self,
        lambda: &Self,
        p: usize,
        rm: RoundingMode,
        cc: &mut Consts,
    ) -> Self {
        if !crate::defs::precision_in_range(p) {
            return crate::defs::Refuse::refused();
        }
        self.weibull_cdf_body(k, lambda, p, rm, cc)
    }

    /// Body of [`Self::weibull_cdf`]: the same computation without the ceiling check, for the kernels at
    /// working widths up to `MAX_INTERNAL_WORKING_WIDTH`.
    pub(crate) fn weibull_cdf_body(
        &self,
        k: &Self,
        lambda: &Self,
        p: usize,
        rm: RoundingMode,
        cc: &mut Consts,
    ) -> Self {
        if self.is_nan() || k.is_nan() || lambda.is_nan() {
            return NAN;
        }
        if !finite_pos(k) || !finite_pos(lambda) {
            return dist_nan();
        }
        if below_zero(self) {
            return zero_at(p);
        }
        if self.is_inf() {
            return one_at(p);
        }
        if self.is_zero() {
            return zero_at(p);
        }
        let pw = work_p(p);
        let none = RoundingMode::None;
        let t = ExactNum::div_ref_body(self, lambda, pw, none);
        t.pow_body(k, pw, none, cc)
            .neg()
            .expm1_body(pw, none, cc)
            .neg()
            .set_prec_val(p, rm)
    }

    /// Log-normal density: \(\exp(-(\ln x-\mu)^2/(2\sigma^2))/(x\sigma\sqrt{2\pi})\).
    ///
    /// `self` is \(x\). Support `x > 0`: `x ≤ 0` (or `+∞`) is `0`. A non-finite `mu`,
    /// `sigma ≤ 0`, or a non-finite `sigma` is `NaN`.
    ///
    /// # Precision
    ///
    /// - Algorithm: `ln` / `exp` / `sqrt` / `π` at `p + WORD_BIT_SIZE`, one final rounding.
    /// - Bound: working precision `p + WORD_BIT_SIZE`.
    /// - MPFR oracle: no.
    pub fn lognormal_pdf(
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
        self.lognormal_pdf_body(mu, sigma, p, rm, cc)
    }

    /// Body of [`Self::lognormal_pdf`]: the same computation without the ceiling check, for the kernels at
    /// working widths up to `MAX_INTERNAL_WORKING_WIDTH`.
    pub(crate) fn lognormal_pdf_body(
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
        if mu.is_inf() || !finite_pos(sigma) {
            return dist_nan();
        }
        if below_zero(self) || self.is_zero() || self.is_inf() {
            return zero_at(p);
        }
        let pw = work_p(p);
        let none = RoundingMode::None;
        let two = ExactNum::from_u8_body(2, pw);
        let z = self.ln_body(pw, none, cc).sub_body(mu, pw, none);
        let expo = z
            .sqr_body(pw, none)
            .div_body(&two.mul_body(&sigma.sqr_body(pw, none), pw, none), pw, none)
            .neg();
        let num = expo.exp_body(pw, none, cc);
        let root_two_pi = ExactNum::from_u8_body(2, pw)
            .mul_body(&cc.pi_body(pw, none), pw, none)
            .sqrt_body(pw, none);
        let den = ExactNum::mul_ref_body(
            self,
            &ExactNum::mul_ref_body(sigma, &root_two_pi, pw, none),
            pw,
            none,
        );
        num.div_body(&den, p, rm)
    }

    /// Log-normal CDF: \(\Phi((\ln x-\mu)/\sigma)\).
    ///
    /// `self` is \(x\). Support `x > 0`: `x ≤ 0` is `0`, `x = +∞` is `1`. A non-finite
    /// `mu`, `sigma ≤ 0`, or a non-finite `sigma` is `NaN`.
    ///
    /// # Precision
    ///
    /// - Algorithm: `ln` at `p + WORD_BIT_SIZE`, then the existing `normal_cdf` body
    ///   (erfc form, full relative accuracy in the lower tail).
    /// - Bound: working precision `p + WORD_BIT_SIZE`.
    /// - MPFR oracle: no (composite of `ln` and `erfc`).
    pub fn lognormal_cdf(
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
        self.lognormal_cdf_body(mu, sigma, p, rm, cc)
    }

    /// Body of [`Self::lognormal_cdf`]: the same computation without the ceiling check, for the kernels at
    /// working widths up to `MAX_INTERNAL_WORKING_WIDTH`.
    pub(crate) fn lognormal_cdf_body(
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
        if mu.is_inf() || !finite_pos(sigma) {
            return dist_nan();
        }
        if below_zero(self) || self.is_zero() {
            return zero_at(p);
        }
        if self.is_inf() {
            return one_at(p);
        }
        let pw = work_p(p);
        let lx = self.ln_body(pw, RoundingMode::None, cc);
        lx.normal_cdf_body(mu, sigma, p, rm, cc)
    }

    /// Cauchy density with location `x0` and scale `gamma`:
    /// \(1/(\pi\gamma(1+((x-x_0)/\gamma)^2))\).
    ///
    /// `self` is \(x\). Support all reals: `x = ±∞` is `0`. A non-finite `x0`,
    /// `gamma ≤ 0`, or a non-finite `gamma` is `NaN`.
    ///
    /// # Precision
    ///
    /// - Algorithm: `π` at `p + WORD_BIT_SIZE`, one final rounding.
    /// - Bound: working precision `p + WORD_BIT_SIZE`.
    /// - MPFR oracle: no.
    pub fn cauchy_pdf(
        &self,
        x0: &Self,
        gamma: &Self,
        p: usize,
        rm: RoundingMode,
        cc: &mut Consts,
    ) -> Self {
        if !crate::defs::precision_in_range(p) {
            return crate::defs::Refuse::refused();
        }
        self.cauchy_pdf_body(x0, gamma, p, rm, cc)
    }

    /// Body of [`Self::cauchy_pdf`]: the same computation without the ceiling check, for the kernels at
    /// working widths up to `MAX_INTERNAL_WORKING_WIDTH`.
    pub(crate) fn cauchy_pdf_body(
        &self,
        x0: &Self,
        gamma: &Self,
        p: usize,
        rm: RoundingMode,
        cc: &mut Consts,
    ) -> Self {
        if self.is_nan() || x0.is_nan() || gamma.is_nan() {
            return NAN;
        }
        if x0.is_inf() || !finite_pos(gamma) {
            return dist_nan();
        }
        if self.is_inf() {
            return zero_at(p);
        }
        let pw = work_p(p);
        let none = RoundingMode::None;
        let z = ExactNum::sub_ref_body(self, x0, pw, none).div_body(gamma, pw, none);
        let den = cc.pi_body(pw, none).mul_body(gamma, pw, none).mul_body(
            &one_at(pw).add_body(&z.sqr_body(pw, none), pw, none),
            pw,
            none,
        );
        one_at(pw).div_body(&den, p, rm)
    }

    /// Cauchy CDF with location `x0` and scale `gamma`:
    /// \(1/2+\arctan((x-x_0)/\gamma)/\pi\).
    ///
    /// `self` is \(x\). Support all reals: `x = -∞` is `0`, `x = +∞` is `1`. A
    /// non-finite `x0`, `gamma ≤ 0`, or a non-finite `gamma` is `NaN`.
    ///
    /// # Precision
    ///
    /// - Algorithm: `atan` at `p + WORD_BIT_SIZE`; past `|z| > 1` the reciprocal
    ///   argument is used, so the small tail is the computed quantity and neither
    ///   tail cancels against `1/2`.
    /// - Bound: working precision `p + WORD_BIT_SIZE`.
    /// - MPFR oracle: no (composite of `atan`).
    pub fn cauchy_cdf(
        &self,
        x0: &Self,
        gamma: &Self,
        p: usize,
        rm: RoundingMode,
        cc: &mut Consts,
    ) -> Self {
        if !crate::defs::precision_in_range(p) {
            return crate::defs::Refuse::refused();
        }
        self.cauchy_cdf_body(x0, gamma, p, rm, cc)
    }

    /// Body of [`Self::cauchy_cdf`]: the same computation without the ceiling check, for the kernels at
    /// working widths up to `MAX_INTERNAL_WORKING_WIDTH`.
    pub(crate) fn cauchy_cdf_body(
        &self,
        x0: &Self,
        gamma: &Self,
        p: usize,
        rm: RoundingMode,
        cc: &mut Consts,
    ) -> Self {
        if self.is_nan() || x0.is_nan() || gamma.is_nan() {
            return NAN;
        }
        if x0.is_inf() || !finite_pos(gamma) {
            return dist_nan();
        }
        if self.is_inf() {
            return if below_zero(self) { zero_at(p) } else { one_at(p) };
        }
        let pw = work_p(p);
        let none = RoundingMode::None;
        let z = ExactNum::sub_ref_body(self, x0, pw, none).div_body(gamma, pw, none);
        let pi = cc.pi_body(pw, none);
        if z.compare(&one_at(pw)) == Some(1) {
            let tail = one_at(pw)
                .div_body(&z, pw, none)
                .atan_body(pw, none, cc)
                .div_body(&pi, pw, none);
            one_at(pw).sub_body(&tail, p, rm)
        } else if z.compare(&one_at(pw).neg()) == Some(-1) {
            one_at(pw)
                .neg()
                .div_body(&z, pw, none)
                .atan_body(pw, none, cc)
                .div_body(&pi, p, rm)
        } else {
            let half = one_at(pw).div_body(&ExactNum::from_u8_body(2, pw), pw, none);
            half.add_body(&z.atan_body(pw, none, cc).div_body(&pi, pw, none), p, rm)
        }
    }

    /// Laplace density with location `mu` and scale `b`:
    /// \(e^{-|x-\mu|/b}/(2b)\).
    ///
    /// `self` is \(x\). Support all reals: `x = ±∞` is `0`. A non-finite `mu`,
    /// `b ≤ 0`, or a non-finite `b` is `NaN`.
    ///
    /// # Precision
    ///
    /// - Algorithm: `exp` at `p + WORD_BIT_SIZE`, one final rounding.
    /// - Bound: working precision `p + WORD_BIT_SIZE`.
    /// - MPFR oracle: no.
    pub fn laplace_pdf(
        &self,
        mu: &Self,
        b: &Self,
        p: usize,
        rm: RoundingMode,
        cc: &mut Consts,
    ) -> Self {
        if !crate::defs::precision_in_range(p) {
            return crate::defs::Refuse::refused();
        }
        self.laplace_pdf_body(mu, b, p, rm, cc)
    }

    /// Body of [`Self::laplace_pdf`]: the same computation without the ceiling check, for the kernels at
    /// working widths up to `MAX_INTERNAL_WORKING_WIDTH`.
    pub(crate) fn laplace_pdf_body(
        &self,
        mu: &Self,
        b: &Self,
        p: usize,
        rm: RoundingMode,
        cc: &mut Consts,
    ) -> Self {
        if self.is_nan() || mu.is_nan() || b.is_nan() {
            return NAN;
        }
        if mu.is_inf() || !finite_pos(b) {
            return dist_nan();
        }
        if self.is_inf() {
            return zero_at(p);
        }
        let pw = work_p(p);
        let none = RoundingMode::None;
        let d = ExactNum::sub_ref_body(self, mu, pw, none)
            .abs_ref()
            .div_body(b, pw, none);
        let num = d.neg().exp_body(pw, none, cc);
        num.div_body(&ExactNum::from_u8_body(2, pw).mul_body(b, pw, none), p, rm)
    }

    /// Laplace CDF with location `mu` and scale `b`: \(e^{(x-\mu)/b}/2\) below
    /// `mu`, \(1-e^{-(x-\mu)/b}/2\) at and above it.
    ///
    /// `self` is \(x\). Support all reals: `x = -∞` is `0`, `x = +∞` is `1`. A
    /// non-finite `mu`, `b ≤ 0`, or a non-finite `b` is `NaN`.
    ///
    /// # Precision
    ///
    /// - Algorithm: `exp` at `p + WORD_BIT_SIZE`; the lower tail is the computed
    ///   quantity, never a difference against `1/2`.
    /// - Bound: working precision `p + WORD_BIT_SIZE`.
    /// - MPFR oracle: no.
    pub fn laplace_cdf(
        &self,
        mu: &Self,
        b: &Self,
        p: usize,
        rm: RoundingMode,
        cc: &mut Consts,
    ) -> Self {
        if !crate::defs::precision_in_range(p) {
            return crate::defs::Refuse::refused();
        }
        self.laplace_cdf_body(mu, b, p, rm, cc)
    }

    /// Body of [`Self::laplace_cdf`]: the same computation without the ceiling check, for the kernels at
    /// working widths up to `MAX_INTERNAL_WORKING_WIDTH`.
    pub(crate) fn laplace_cdf_body(
        &self,
        mu: &Self,
        b: &Self,
        p: usize,
        rm: RoundingMode,
        cc: &mut Consts,
    ) -> Self {
        if self.is_nan() || mu.is_nan() || b.is_nan() {
            return NAN;
        }
        if mu.is_inf() || !finite_pos(b) {
            return dist_nan();
        }
        if self.is_inf() {
            return if below_zero(self) { zero_at(p) } else { one_at(p) };
        }
        let pw = work_p(p);
        let none = RoundingMode::None;
        let two = ExactNum::from_u8_body(2, pw);
        let z = ExactNum::sub_ref_body(self, mu, pw, none).div_body(b, pw, none);
        if below_zero(&z) {
            z.exp_body(pw, none, cc).div_body(&two, p, rm)
        } else {
            let tail = z.neg().exp_body(pw, none, cc).div_body(&two, pw, none);
            one_at(pw).sub_body(&tail, p, rm)
        }
    }

    /// Logistic density with location `mu` and scale `s`:
    /// \(e^{-z}/(s(1+e^{-z})^2)\), \(z=(x-\mu)/s\).
    ///
    /// `self` is \(x\). Support all reals: `x = ±∞` is `0`. A non-finite `mu`,
    /// `s ≤ 0`, or a non-finite `s` is `NaN`.
    ///
    /// # Precision
    ///
    /// - Algorithm: `exp` at `p + WORD_BIT_SIZE`; the exponent sign is chosen by the
    ///   sign of `z`, so the exponential argument is never positive.
    /// - Bound: working precision `p + WORD_BIT_SIZE`.
    /// - MPFR oracle: no.
    pub fn logistic_pdf(
        &self,
        mu: &Self,
        s: &Self,
        p: usize,
        rm: RoundingMode,
        cc: &mut Consts,
    ) -> Self {
        if !crate::defs::precision_in_range(p) {
            return crate::defs::Refuse::refused();
        }
        self.logistic_pdf_body(mu, s, p, rm, cc)
    }

    /// Body of [`Self::logistic_pdf`]: the same computation without the ceiling check, for the kernels at
    /// working widths up to `MAX_INTERNAL_WORKING_WIDTH`.
    pub(crate) fn logistic_pdf_body(
        &self,
        mu: &Self,
        s: &Self,
        p: usize,
        rm: RoundingMode,
        cc: &mut Consts,
    ) -> Self {
        if self.is_nan() || mu.is_nan() || s.is_nan() {
            return NAN;
        }
        if mu.is_inf() || !finite_pos(s) {
            return dist_nan();
        }
        if self.is_inf() {
            return zero_at(p);
        }
        let pw = work_p(p);
        let none = RoundingMode::None;
        let z = ExactNum::sub_ref_body(self, mu, pw, none).div_body(s, pw, none);
        let e = if below_zero(&z) {
            z.exp_body(pw, none, cc)
        } else {
            z.neg().exp_body(pw, none, cc)
        };
        let den = ExactNum::mul_ref_body(
            s,
            &one_at(pw).add_body(&e, pw, none).sqr_body(pw, none),
            pw,
            none,
        );
        e.div_body(&den, p, rm)
    }

    /// Logistic CDF with location `mu` and scale `s`: \(1/(1+e^{-z})\),
    /// \(z=(x-\mu)/s\).
    ///
    /// `self` is \(x\). Support all reals: `x = -∞` is `0`, `x = +∞` is `1`. A
    /// non-finite `mu`, `s ≤ 0`, or a non-finite `s` is `NaN`.
    ///
    /// # Precision
    ///
    /// - Algorithm: `exp` at `p + WORD_BIT_SIZE`; below `mu` the form
    ///   \(e^z/(1+e^z)\) computes the small tail directly.
    /// - Bound: working precision `p + WORD_BIT_SIZE`.
    /// - MPFR oracle: no.
    pub fn logistic_cdf(
        &self,
        mu: &Self,
        s: &Self,
        p: usize,
        rm: RoundingMode,
        cc: &mut Consts,
    ) -> Self {
        if !crate::defs::precision_in_range(p) {
            return crate::defs::Refuse::refused();
        }
        self.logistic_cdf_body(mu, s, p, rm, cc)
    }

    /// Body of [`Self::logistic_cdf`]: the same computation without the ceiling check, for the kernels at
    /// working widths up to `MAX_INTERNAL_WORKING_WIDTH`.
    pub(crate) fn logistic_cdf_body(
        &self,
        mu: &Self,
        s: &Self,
        p: usize,
        rm: RoundingMode,
        cc: &mut Consts,
    ) -> Self {
        if self.is_nan() || mu.is_nan() || s.is_nan() {
            return NAN;
        }
        if mu.is_inf() || !finite_pos(s) {
            return dist_nan();
        }
        if self.is_inf() {
            return if below_zero(self) { zero_at(p) } else { one_at(p) };
        }
        let pw = work_p(p);
        let none = RoundingMode::None;
        let z = ExactNum::sub_ref_body(self, mu, pw, none).div_body(s, pw, none);
        if below_zero(&z) {
            let e = z.exp_body(pw, none, cc);
            let den = one_at(pw).add_body(&e, pw, none);
            e.div_body(&den, p, rm)
        } else {
            let e = z.neg().exp_body(pw, none, cc);
            one_at(pw).div_body(&one_at(pw).add_body(&e, pw, none), p, rm)
        }
    }

    /// Pareto (type I) density with scale `xm` and shape `alpha`:
    /// \(\alpha x_m^\alpha/x^{\alpha+1}\).
    ///
    /// `self` is \(x\). Support `x ≥ xm`: `x < xm` (or `+∞`) is `0`. `xm ≤ 0`,
    /// `alpha ≤ 0`, or a non-finite parameter is `NaN`.
    ///
    /// # Precision
    ///
    /// - Algorithm: `pow` at `p + WORD_BIT_SIZE`, one final rounding.
    /// - Bound: working precision `p + WORD_BIT_SIZE`.
    /// - MPFR oracle: no.
    pub fn pareto_pdf(
        &self,
        xm: &Self,
        alpha: &Self,
        p: usize,
        rm: RoundingMode,
        cc: &mut Consts,
    ) -> Self {
        if !crate::defs::precision_in_range(p) {
            return crate::defs::Refuse::refused();
        }
        self.pareto_pdf_body(xm, alpha, p, rm, cc)
    }

    /// Body of [`Self::pareto_pdf`]: the same computation without the ceiling check, for the kernels at
    /// working widths up to `MAX_INTERNAL_WORKING_WIDTH`.
    pub(crate) fn pareto_pdf_body(
        &self,
        xm: &Self,
        alpha: &Self,
        p: usize,
        rm: RoundingMode,
        cc: &mut Consts,
    ) -> Self {
        if self.is_nan() || xm.is_nan() || alpha.is_nan() {
            return NAN;
        }
        if !finite_pos(xm) || !finite_pos(alpha) {
            return dist_nan();
        }
        if self.is_inf() || self.compare(xm) == Some(-1) {
            return zero_at(p);
        }
        let pw = work_p(p);
        let none = RoundingMode::None;
        let ap1 = ExactNum::add_ref_body(alpha, &one_at(pw), pw, none);
        let num = ExactNum::mul_ref_body(alpha, &xm.pow_body(alpha, pw, none, cc), pw, none);
        num.div_body(&self.pow_body(&ap1, pw, none, cc), p, rm)
    }

    /// Pareto (type I) CDF with scale `xm` and shape `alpha`:
    /// \(1-(x_m/x)^\alpha\).
    ///
    /// `self` is \(x\). Support `x ≥ xm`: `x < xm` is `0`, `x = +∞` is `1`.
    /// `xm ≤ 0`, `alpha ≤ 0`, or a non-finite parameter is `NaN`.
    ///
    /// # Precision
    ///
    /// - Algorithm: `-expm1(-alpha * log1p((x - xm)/xm))` at `p + WORD_BIT_SIZE`, so
    ///   CDF values just above `xm` keep full relative accuracy.
    /// - Bound: working precision `p + WORD_BIT_SIZE`.
    /// - MPFR oracle: no.
    pub fn pareto_cdf(
        &self,
        xm: &Self,
        alpha: &Self,
        p: usize,
        rm: RoundingMode,
        cc: &mut Consts,
    ) -> Self {
        if !crate::defs::precision_in_range(p) {
            return crate::defs::Refuse::refused();
        }
        self.pareto_cdf_body(xm, alpha, p, rm, cc)
    }

    /// Body of [`Self::pareto_cdf`]: the same computation without the ceiling check, for the kernels at
    /// working widths up to `MAX_INTERNAL_WORKING_WIDTH`.
    pub(crate) fn pareto_cdf_body(
        &self,
        xm: &Self,
        alpha: &Self,
        p: usize,
        rm: RoundingMode,
        cc: &mut Consts,
    ) -> Self {
        if self.is_nan() || xm.is_nan() || alpha.is_nan() {
            return NAN;
        }
        if !finite_pos(xm) || !finite_pos(alpha) {
            return dist_nan();
        }
        if self.is_inf() {
            return one_at(p);
        }
        if self.compare(xm) == Some(-1) {
            return zero_at(p);
        }
        if self.compare(xm) == Some(0) {
            return zero_at(p);
        }
        let pw = work_p(p);
        let none = RoundingMode::None;
        let u = ExactNum::sub_ref_body(self, xm, pw, none).div_body(xm, pw, none);
        let t = ExactNum::mul_ref_body(alpha, &u.log1p_body(pw, none, cc), pw, none);
        t.neg().expm1_body(pw, none, cc).neg().set_prec_val(p, rm)
    }

    /// Rayleigh density with scale `sigma`:
    /// \((x/\sigma^2)e^{-x^2/(2\sigma^2)}\).
    ///
    /// `self` is \(x\). Support `x ≥ 0`: `x < 0` (or `+∞`) is `0`, `x = 0` is `0`.
    /// `sigma ≤ 0` or a non-finite `sigma` is `NaN`.
    ///
    /// # Precision
    ///
    /// - Algorithm: `exp` at `p + WORD_BIT_SIZE`, one final rounding.
    /// - Bound: working precision `p + WORD_BIT_SIZE`.
    /// - MPFR oracle: no.
    pub fn rayleigh_pdf(&self, sigma: &Self, p: usize, rm: RoundingMode, cc: &mut Consts) -> Self {
        if !crate::defs::precision_in_range(p) {
            return crate::defs::Refuse::refused();
        }
        self.rayleigh_pdf_body(sigma, p, rm, cc)
    }

    /// Body of [`Self::rayleigh_pdf`]: the same computation without the ceiling check, for the kernels at
    /// working widths up to `MAX_INTERNAL_WORKING_WIDTH`.
    pub(crate) fn rayleigh_pdf_body(
        &self,
        sigma: &Self,
        p: usize,
        rm: RoundingMode,
        cc: &mut Consts,
    ) -> Self {
        if self.is_nan() || sigma.is_nan() {
            return NAN;
        }
        if !finite_pos(sigma) {
            return dist_nan();
        }
        if below_zero(self) || self.is_inf() || self.is_zero() {
            return zero_at(p);
        }
        let pw = work_p(p);
        let none = RoundingMode::None;
        let sig2 = sigma.sqr_body(pw, none);
        let expo = self
            .sqr_body(pw, none)
            .div_body(
                &ExactNum::from_u8_body(2, pw).mul_body(&sig2, pw, none),
                pw,
                none,
            )
            .neg();
        let head = ExactNum::div_ref_body(self, &sig2, pw, none);
        head.mul_body(&expo.exp_body(pw, none, cc), p, rm)
    }

    /// Rayleigh CDF with scale `sigma`: \(1-e^{-x^2/(2\sigma^2)}\).
    ///
    /// `self` is \(x\). Support `x ≥ 0`: `x < 0` is `0`, `x = +∞` is `1`, `x = 0` is `0`.
    /// `sigma ≤ 0` or a non-finite `sigma` is `NaN`.
    ///
    /// # Precision
    ///
    /// - Algorithm: `-expm1(-x^2/(2 sigma^2))` at `p + WORD_BIT_SIZE`, so small CDF
    ///   values keep full relative accuracy; one final rounding.
    /// - Bound: working precision `p + WORD_BIT_SIZE`.
    /// - MPFR oracle: no.
    pub fn rayleigh_cdf(&self, sigma: &Self, p: usize, rm: RoundingMode, cc: &mut Consts) -> Self {
        if !crate::defs::precision_in_range(p) {
            return crate::defs::Refuse::refused();
        }
        self.rayleigh_cdf_body(sigma, p, rm, cc)
    }

    /// Body of [`Self::rayleigh_cdf`]: the same computation without the ceiling check, for the kernels at
    /// working widths up to `MAX_INTERNAL_WORKING_WIDTH`.
    pub(crate) fn rayleigh_cdf_body(
        &self,
        sigma: &Self,
        p: usize,
        rm: RoundingMode,
        cc: &mut Consts,
    ) -> Self {
        if self.is_nan() || sigma.is_nan() {
            return NAN;
        }
        if !finite_pos(sigma) {
            return dist_nan();
        }
        if below_zero(self) {
            return zero_at(p);
        }
        if self.is_inf() {
            return one_at(p);
        }
        if self.is_zero() {
            return zero_at(p);
        }
        let pw = work_p(p);
        let none = RoundingMode::None;
        let sig2 = sigma.sqr_body(pw, none);
        let t = self.sqr_body(pw, none).div_body(
            &ExactNum::from_u8_body(2, pw).mul_body(&sig2, pw, none),
            pw,
            none,
        );
        t.neg().expm1_body(pw, none, cc).neg().set_prec_val(p, rm)
    }
    /// Uniform quantile on `[a, b]`: \(a+q(b-a)\).
    ///
    /// `self` is the probability \(q\). `q = 0` is `a`, `q = 1` is `b`; `q` outside
    /// `[0, 1]`, non-finite endpoints, or `a ≥ b` is `NaN`.
    ///
    /// # Precision
    ///
    /// - Algorithm: one subtraction, one multiplication, one addition at
    ///   `p + WORD_BIT_SIZE`, one final rounding.
    /// - Bound: working precision `p + WORD_BIT_SIZE`.
    /// - MPFR oracle: no.
    pub fn uniform_quantile(
        &self,
        a: &Self,
        b: &Self,
        p: usize,
        rm: RoundingMode,
        cc: &mut Consts,
    ) -> Self {
        if !crate::defs::precision_in_range(p) {
            return crate::defs::Refuse::refused();
        }
        self.uniform_quantile_body(a, b, p, rm, cc)
    }

    /// Body of [`Self::uniform_quantile`]: the same computation without the ceiling check, for the kernels at
    /// working widths up to `MAX_INTERNAL_WORKING_WIDTH`.
    pub(crate) fn uniform_quantile_body(
        &self,
        a: &Self,
        b: &Self,
        p: usize,
        rm: RoundingMode,
        cc: &mut Consts,
    ) -> Self {
        let _ = cc;
        if self.is_nan() || a.is_nan() || b.is_nan() {
            return NAN;
        }
        if a.is_inf() || b.is_inf() || a.compare(b) != Some(-1) {
            return dist_nan();
        }
        if q_out_of_range(self, p) {
            return dist_nan();
        }
        if self.is_zero() {
            return ExactNum::add_ref_body(a, &zero_at(work_p(p)), p, rm);
        }
        if self.compare(&one_at(p)) == Some(0) {
            return ExactNum::add_ref_body(b, &zero_at(work_p(p)), p, rm);
        }
        let pw = work_p(p);
        let none = RoundingMode::None;
        let width = ExactNum::sub_ref_body(b, a, pw, none);
        let offset = ExactNum::mul_ref_body(self, &width, pw, none);
        ExactNum::add_ref_body(a, &offset, p, rm)
    }

    /// Exponential quantile with rate `lambda`: \(-\ln(1-q)/\lambda\).
    ///
    /// `self` is the probability \(q\). `q = 0` is `0`, `q = 1` is `+∞`; `q` outside
    /// `[0, 1]`, `lambda ≤ 0`, or a non-finite `lambda` is `NaN`.
    ///
    /// # Precision
    ///
    /// - Algorithm: `-log1p(-q)/lambda` at `p + WORD_BIT_SIZE`, so small `q` keeps full
    ///   relative accuracy; one final rounding.
    /// - Bound: working precision `p + WORD_BIT_SIZE`.
    /// - MPFR oracle: no.
    pub fn exponential_quantile(
        &self,
        lambda: &Self,
        p: usize,
        rm: RoundingMode,
        cc: &mut Consts,
    ) -> Self {
        if !crate::defs::precision_in_range(p) {
            return crate::defs::Refuse::refused();
        }
        self.exponential_quantile_body(lambda, p, rm, cc)
    }

    /// Body of [`Self::exponential_quantile`]: the same computation without the ceiling check, for the kernels at
    /// working widths up to `MAX_INTERNAL_WORKING_WIDTH`.
    pub(crate) fn exponential_quantile_body(
        &self,
        lambda: &Self,
        p: usize,
        rm: RoundingMode,
        cc: &mut Consts,
    ) -> Self {
        if self.is_nan() || lambda.is_nan() {
            return NAN;
        }
        if !finite_pos(lambda) {
            return dist_nan();
        }
        if q_out_of_range(self, p) {
            return dist_nan();
        }
        if self.is_zero() {
            return zero_at(p);
        }
        if self.compare(&one_at(p)) == Some(0) {
            return crate::INF_POS;
        }
        let pw = work_p(p);
        let none = RoundingMode::None;
        let t = self.neg_ref().log1p_body(pw, none, cc).neg();
        t.div_body(lambda, p, rm)
    }

    /// Weibull quantile with shape `k` and scale `lambda`:
    /// \(\lambda(-\ln(1-q))^{1/k}\).
    ///
    /// `self` is the probability \(q\). `q = 0` is `0`, `q = 1` is `+∞`; `q` outside
    /// `[0, 1]`, `k ≤ 0`, `lambda ≤ 0`, or a non-finite parameter is `NaN`.
    ///
    /// # Precision
    ///
    /// - Algorithm: `pow` of `-log1p(-q)` at `p + WORD_BIT_SIZE`, so both tails keep
    ///   full relative accuracy; one final rounding.
    /// - Bound: working precision `p + WORD_BIT_SIZE`.
    /// - MPFR oracle: no.
    pub fn weibull_quantile(
        &self,
        k: &Self,
        lambda: &Self,
        p: usize,
        rm: RoundingMode,
        cc: &mut Consts,
    ) -> Self {
        if !crate::defs::precision_in_range(p) {
            return crate::defs::Refuse::refused();
        }
        self.weibull_quantile_body(k, lambda, p, rm, cc)
    }

    /// Body of [`Self::weibull_quantile`]: the same computation without the ceiling check, for the kernels at
    /// working widths up to `MAX_INTERNAL_WORKING_WIDTH`.
    pub(crate) fn weibull_quantile_body(
        &self,
        k: &Self,
        lambda: &Self,
        p: usize,
        rm: RoundingMode,
        cc: &mut Consts,
    ) -> Self {
        if self.is_nan() || k.is_nan() || lambda.is_nan() {
            return NAN;
        }
        if !finite_pos(k) || !finite_pos(lambda) {
            return dist_nan();
        }
        if q_out_of_range(self, p) {
            return dist_nan();
        }
        if self.is_zero() {
            return zero_at(p);
        }
        if self.compare(&one_at(p)) == Some(0) {
            return crate::INF_POS;
        }
        let pw = work_p(p);
        let none = RoundingMode::None;
        let t = self.neg_ref().log1p_body(pw, none, cc).neg();
        let inv_k = one_at(pw).div_body(k, pw, none);
        ExactNum::mul_ref_body(lambda, &t.pow_body(&inv_k, pw, none, cc), p, rm)
    }

    /// Rayleigh quantile with scale `sigma`: \(\sigma\sqrt{-2\ln(1-q)}\).
    ///
    /// `self` is the probability \(q\). `q = 0` is `0`, `q = 1` is `+∞`; `q` outside
    /// `[0, 1]`, `sigma ≤ 0`, or a non-finite `sigma` is `NaN`.
    ///
    /// # Precision
    ///
    /// - Algorithm: `sqrt` of `-2*log1p(-q)` at `p + WORD_BIT_SIZE`, so small `q` keeps
    ///   full relative accuracy; one final rounding.
    /// - Bound: working precision `p + WORD_BIT_SIZE`.
    /// - MPFR oracle: no.
    pub fn rayleigh_quantile(
        &self,
        sigma: &Self,
        p: usize,
        rm: RoundingMode,
        cc: &mut Consts,
    ) -> Self {
        if !crate::defs::precision_in_range(p) {
            return crate::defs::Refuse::refused();
        }
        self.rayleigh_quantile_body(sigma, p, rm, cc)
    }

    /// Body of [`Self::rayleigh_quantile`]: the same computation without the ceiling check, for the kernels at
    /// working widths up to `MAX_INTERNAL_WORKING_WIDTH`.
    pub(crate) fn rayleigh_quantile_body(
        &self,
        sigma: &Self,
        p: usize,
        rm: RoundingMode,
        cc: &mut Consts,
    ) -> Self {
        if self.is_nan() || sigma.is_nan() {
            return NAN;
        }
        if !finite_pos(sigma) {
            return dist_nan();
        }
        if q_out_of_range(self, p) {
            return dist_nan();
        }
        if self.is_zero() {
            return zero_at(p);
        }
        if self.compare(&one_at(p)) == Some(0) {
            return crate::INF_POS;
        }
        let pw = work_p(p);
        let none = RoundingMode::None;
        let t = self.neg_ref().log1p_body(pw, none, cc).neg();
        let root = ExactNum::from_u8_body(2, pw)
            .mul_body(&t, pw, none)
            .sqrt_body(pw, none);
        ExactNum::mul_ref_body(sigma, &root, p, rm)
    }

    /// Pareto (type I) quantile with minimum `xm` and shape `alpha`:
    /// \(x_m(1-q)^{-1/\alpha}\).
    ///
    /// `self` is the probability \(q\). `q = 0` is `xm`, `q = 1` is `+∞`; `q` outside
    /// `[0, 1]`, `xm ≤ 0`, `alpha ≤ 0`, or a non-finite parameter is `NaN`.
    ///
    /// # Precision
    ///
    /// - Algorithm: `xm * exp(-log1p(-q)/alpha)` at `p + WORD_BIT_SIZE`, so both tails
    ///   keep full relative accuracy; one final rounding.
    /// - Bound: working precision `p + WORD_BIT_SIZE`.
    /// - MPFR oracle: no.
    pub fn pareto_quantile(
        &self,
        xm: &Self,
        alpha: &Self,
        p: usize,
        rm: RoundingMode,
        cc: &mut Consts,
    ) -> Self {
        if !crate::defs::precision_in_range(p) {
            return crate::defs::Refuse::refused();
        }
        self.pareto_quantile_body(xm, alpha, p, rm, cc)
    }

    /// Body of [`Self::pareto_quantile`]: the same computation without the ceiling check, for the kernels at
    /// working widths up to `MAX_INTERNAL_WORKING_WIDTH`.
    pub(crate) fn pareto_quantile_body(
        &self,
        xm: &Self,
        alpha: &Self,
        p: usize,
        rm: RoundingMode,
        cc: &mut Consts,
    ) -> Self {
        if self.is_nan() || xm.is_nan() || alpha.is_nan() {
            return NAN;
        }
        if !finite_pos(xm) || !finite_pos(alpha) {
            return dist_nan();
        }
        if q_out_of_range(self, p) {
            return dist_nan();
        }
        if self.is_zero() {
            return ExactNum::add_ref_body(xm, &zero_at(work_p(p)), p, rm);
        }
        if self.compare(&one_at(p)) == Some(0) {
            return crate::INF_POS;
        }
        let pw = work_p(p);
        let none = RoundingMode::None;
        let t = self
            .neg_ref()
            .log1p_body(pw, none, cc)
            .neg()
            .div_body(alpha, pw, none);
        ExactNum::mul_ref_body(xm, &t.exp_body(pw, none, cc), p, rm)
    }

    /// Logistic quantile with location `mu` and scale `s`:
    /// \(\mu+s\ln(q/(1-q))\).
    ///
    /// `self` is the probability \(q\). `q = 0` is `-∞`, `q = 1` is `+∞`, the median
    /// `q = 1/2` is `mu`; `q` outside `[0, 1]`, a non-finite `mu`, `s ≤ 0`, or a
    /// non-finite `s` is `NaN`.
    ///
    /// # Precision
    ///
    /// - Algorithm: the logit as `ln(q) - log1p(-q)` below the median and
    ///   `log1p(-r) - ln(r)` with `r = 1 - q` above it, at `p + WORD_BIT_SIZE`, so
    ///   both tails keep full relative accuracy; one final rounding.
    /// - Bound: working precision `p + WORD_BIT_SIZE`.
    /// - MPFR oracle: no.
    pub fn logistic_quantile(
        &self,
        mu: &Self,
        s: &Self,
        p: usize,
        rm: RoundingMode,
        cc: &mut Consts,
    ) -> Self {
        if !crate::defs::precision_in_range(p) {
            return crate::defs::Refuse::refused();
        }
        self.logistic_quantile_body(mu, s, p, rm, cc)
    }

    /// Body of [`Self::logistic_quantile`]: the same computation without the ceiling check, for the kernels at
    /// working widths up to `MAX_INTERNAL_WORKING_WIDTH`.
    pub(crate) fn logistic_quantile_body(
        &self,
        mu: &Self,
        s: &Self,
        p: usize,
        rm: RoundingMode,
        cc: &mut Consts,
    ) -> Self {
        if self.is_nan() || mu.is_nan() || s.is_nan() {
            return NAN;
        }
        if mu.is_inf() || !finite_pos(s) {
            return dist_nan();
        }
        if q_out_of_range(self, p) {
            return dist_nan();
        }
        if self.is_zero() {
            return crate::INF_NEG;
        }
        if self.compare(&one_at(p)) == Some(0) {
            return crate::INF_POS;
        }
        let pw = work_p(p);
        let none = RoundingMode::None;
        let two_q = ExactNum::from_u8_body(2, pw).mul_body(self, pw, none);
        let logit = if two_q.compare(&one_at(pw)) == Some(-1) {
            self.ln_body(pw, none, cc)
                .sub_body(&self.neg_ref().log1p_body(pw, none, cc), pw, none)
        } else {
            let r = ExactNum::sub_ref_body(&one_at(pw), self, pw, none);
            let ln_r = r.ln_body(pw, none, cc);
            r.neg().log1p_body(pw, none, cc).sub_body(&ln_r, pw, none)
        };
        let offset = ExactNum::mul_ref_body(s, &logit, pw, none);
        ExactNum::add_ref_body(mu, &offset, p, rm)
    }

    /// Laplace quantile with location `mu` and scale `b`:
    /// \(\mu+b\ln(2q)\) for \(q<1/2\), \(\mu-b\ln(2(1-q))\) for \(q\ge1/2\).
    ///
    /// `self` is the probability \(q\). `q = 0` is `-∞`, `q = 1` is `+∞`, the median
    /// `q = 1/2` is `mu`; `q` outside `[0, 1]`, a non-finite `mu`, `b ≤ 0`, or a
    /// non-finite `b` is `NaN`.
    ///
    /// # Precision
    ///
    /// - Algorithm: `ln` of the doubled smaller tail, as `log1p` of the doubled-tail
    ///   offset near the median, at `p + WORD_BIT_SIZE`; one final rounding.
    /// - Bound: working precision `p + WORD_BIT_SIZE`.
    /// - MPFR oracle: no.
    pub fn laplace_quantile(
        &self,
        mu: &Self,
        b: &Self,
        p: usize,
        rm: RoundingMode,
        cc: &mut Consts,
    ) -> Self {
        if !crate::defs::precision_in_range(p) {
            return crate::defs::Refuse::refused();
        }
        self.laplace_quantile_body(mu, b, p, rm, cc)
    }

    /// Body of [`Self::laplace_quantile`]: the same computation without the ceiling check, for the kernels at
    /// working widths up to `MAX_INTERNAL_WORKING_WIDTH`.
    pub(crate) fn laplace_quantile_body(
        &self,
        mu: &Self,
        b: &Self,
        p: usize,
        rm: RoundingMode,
        cc: &mut Consts,
    ) -> Self {
        if self.is_nan() || mu.is_nan() || b.is_nan() {
            return NAN;
        }
        if mu.is_inf() || !finite_pos(b) {
            return dist_nan();
        }
        if q_out_of_range(self, p) {
            return dist_nan();
        }
        if self.is_zero() {
            return crate::INF_NEG;
        }
        if self.compare(&one_at(p)) == Some(0) {
            return crate::INF_POS;
        }
        let pw = work_p(p);
        let none = RoundingMode::None;
        let one = one_at(pw);
        let two = ExactNum::from_u8_body(2, pw);
        let four_q = ExactNum::from_u8_body(4, pw).mul_body(self, pw, none);
        let two_q = two.mul_body(self, pw, none);
        let offset = if four_q.compare(&one) == Some(-1) {
            two_q.ln_body(pw, none, cc)
        } else if two_q.compare(&one) == Some(-1) {
            ExactNum::sub_ref_body(&two_q, &one, pw, none).log1p_body(pw, none, cc)
        } else {
            let r = ExactNum::sub_ref_body(&one, self, pw, none);
            let two_r = ExactNum::from_u8_body(2, pw).mul_body(&r, pw, none);
            let four_r = ExactNum::from_u8_body(4, pw).mul_body(&r, pw, none);
            if four_r.compare(&one) == Some(-1) {
                two_r.ln_body(pw, none, cc).neg()
            } else {
                ExactNum::sub_ref_body(&two_r, &one, pw, none)
                    .log1p_body(pw, none, cc)
                    .neg()
            }
        };
        let scaled = ExactNum::mul_ref_body(b, &offset, pw, none);
        ExactNum::add_ref_body(mu, &scaled, p, rm)
    }

    /// Cauchy quantile with location `x0` and scale `gamma`:
    /// \(x_0+\gamma\tan(\pi(q-1/2))\).
    ///
    /// `self` is the probability \(q\). `q = 0` is `-∞`, `q = 1` is `+∞`, the median
    /// `q = 1/2` is `x0`; `q` outside `[0, 1]`, a non-finite `x0`, `gamma ≤ 0`, or a
    /// non-finite `gamma` is `NaN`.
    ///
    /// # Precision
    ///
    /// - Algorithm: reciprocal-argument tails `-1/tan(pi*q)` and `1/tan(pi*(1-q))`
    ///   outside the middle half, `tan(pi*(q-1/2))` inside it, at
    ///   `p + WORD_BIT_SIZE`; one final rounding.
    /// - Bound: working precision `p + WORD_BIT_SIZE`.
    /// - MPFR oracle: no.
    pub fn cauchy_quantile(
        &self,
        x0: &Self,
        gamma: &Self,
        p: usize,
        rm: RoundingMode,
        cc: &mut Consts,
    ) -> Self {
        if !crate::defs::precision_in_range(p) {
            return crate::defs::Refuse::refused();
        }
        self.cauchy_quantile_body(x0, gamma, p, rm, cc)
    }

    /// Body of [`Self::cauchy_quantile`]: the same computation without the ceiling check, for the kernels at
    /// working widths up to `MAX_INTERNAL_WORKING_WIDTH`.
    pub(crate) fn cauchy_quantile_body(
        &self,
        x0: &Self,
        gamma: &Self,
        p: usize,
        rm: RoundingMode,
        cc: &mut Consts,
    ) -> Self {
        if self.is_nan() || x0.is_nan() || gamma.is_nan() {
            return NAN;
        }
        if x0.is_inf() || !finite_pos(gamma) {
            return dist_nan();
        }
        if q_out_of_range(self, p) {
            return dist_nan();
        }
        if self.is_zero() {
            return crate::INF_NEG;
        }
        if self.compare(&one_at(p)) == Some(0) {
            return crate::INF_POS;
        }
        let pw = work_p(p);
        let none = RoundingMode::None;
        let one = one_at(pw);
        let pi = cc.pi_body(pw, none);
        let four_q = ExactNum::from_u8_body(4, pw).mul_body(self, pw, none);
        let z = if four_q.compare(&one) == Some(-1) {
            let t = pi.mul_body(self, pw, none).tan_body(pw, none, cc);
            one.div_body(&t, pw, none).neg()
        } else if four_q.compare(&ExactNum::from_u8_body(3, pw)) == Some(1) {
            let r = ExactNum::sub_ref_body(&one, self, pw, none);
            let t = pi.mul_body(&r, pw, none).tan_body(pw, none, cc);
            one.div_body(&t, pw, none)
        } else {
            let half = one.div_body(&ExactNum::from_u8_body(2, pw), pw, none);
            let shifted = ExactNum::sub_ref_body(self, &half, pw, none);
            pi.mul_body(&shifted, pw, none).tan_body(pw, none, cc)
        };
        let scaled = ExactNum::mul_ref_body(gamma, &z, pw, none);
        ExactNum::add_ref_body(x0, &scaled, p, rm)
    }

    /// Normal quantile: \(\mu+\sigma\Phi^{-1}(q)\).
    ///
    /// `self` is the probability \(q\). `q = 0` is `-∞`, `q = 1` is `+∞`, the median
    /// `q = 1/2` is `mu`; `q` outside `[0, 1]`, a non-finite `mu` (Jeff 2026-12-31:
    /// `mu = ±∞` is NaN here even though the density/CDF tolerate it), `sigma ≤ 0`,
    /// or a non-finite `sigma` is `NaN`.
    ///
    /// # Precision
    ///
    /// - Algorithm: the smaller tail is inverted through the crate-private
    ///   `erfc_inv_tail` Newton solver at `p + 128`, then `mu ± sigma*sqrt(2)*w`.
    /// - Bound: working precision `p + 128` (faithful in practice, not a
    ///   correct-rounding claim).
    /// - MPFR oracle: no (composite of `erfc`).
    pub fn normal_quantile(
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
        self.normal_quantile_body(mu, sigma, p, rm, cc)
    }

    /// Body of [`Self::normal_quantile`]: the same computation without the ceiling check, for the kernels at
    /// working widths up to `MAX_INTERNAL_WORKING_WIDTH`.
    pub(crate) fn normal_quantile_body(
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
        if mu.is_inf() || !finite_pos(sigma) {
            return dist_nan();
        }
        if q_out_of_range(self, p) {
            return dist_nan();
        }
        if self.is_zero() {
            return crate::INF_NEG;
        }
        if self.compare(&one_at(p)) == Some(0) {
            return crate::INF_POS;
        }
        let pw = quantile_work_p(p);
        let none = RoundingMode::None;
        let (r, upper) = tail_split(self, pw);
        let w = erfc_inv_tail(&r, pw, cc);
        let z = ExactNum::from_u8_body(2, pw)
            .sqrt_body(pw, none)
            .mul_body(&w, pw, none);
        let offset = ExactNum::mul_ref_body(sigma, &z, pw, none);
        if upper {
            ExactNum::add_ref_body(mu, &offset, p, rm)
        } else {
            ExactNum::sub_ref_body(mu, &offset, p, rm)
        }
    }

    /// Log-normal quantile: \(\exp(\mu+\sigma\Phi^{-1}(q))\).
    ///
    /// `self` is the probability \(q\). `q = 0` is `0`, `q = 1` is `+∞`, the median
    /// `q = 1/2` is `exp(mu)`; `q` outside `[0, 1]`, a non-finite `mu`, `sigma ≤ 0`,
    /// or a non-finite `sigma` is `NaN`.
    ///
    /// # Precision
    ///
    /// - Algorithm: the smaller tail through `erfc_inv_tail` at `p + 128`, then one
    ///   `exp` of `mu ± sigma*sqrt(2)*w` rounded to `p`.
    /// - Bound: working precision `p + 128`.
    /// - MPFR oracle: no (composite of `erfc` and `exp`).
    pub fn lognormal_quantile(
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
        self.lognormal_quantile_body(mu, sigma, p, rm, cc)
    }

    /// Body of [`Self::lognormal_quantile`]: the same computation without the ceiling check, for the kernels at
    /// working widths up to `MAX_INTERNAL_WORKING_WIDTH`.
    pub(crate) fn lognormal_quantile_body(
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
        if mu.is_inf() || !finite_pos(sigma) {
            return dist_nan();
        }
        if q_out_of_range(self, p) {
            return dist_nan();
        }
        if self.is_zero() {
            return zero_at(p);
        }
        if self.compare(&one_at(p)) == Some(0) {
            return crate::INF_POS;
        }
        let pw = quantile_work_p(p);
        let none = RoundingMode::None;
        let (r, upper) = tail_split(self, pw);
        let w = erfc_inv_tail(&r, pw, cc);
        let z = ExactNum::from_u8_body(2, pw)
            .sqrt_body(pw, none)
            .mul_body(&w, pw, none);
        let offset = ExactNum::mul_ref_body(sigma, &z, pw, none);
        let t = if upper {
            ExactNum::add_ref_body(mu, &offset, pw, none)
        } else {
            ExactNum::sub_ref_body(mu, &offset, pw, none)
        };
        t.exp_body(p, rm, cc)
    }

    /// Gamma quantile on the scale parameterization: the inverse of
    /// \(P(\alpha, x/\beta)=q\).
    ///
    /// `self` is the probability \(q\). `q = 0` is `0`, `q = 1` is `+∞`; `q` outside
    /// `[0, 1]`, `alpha ≤ 0`, `beta ≤ 0`, or a non-finite parameter is `NaN`.
    ///
    /// # Precision
    ///
    /// - Algorithm: the smaller tail through the crate-private `gamma_inv_log`
    ///   Newton solver in `ln x` at `p + 128`, then `beta * exp(y)`.
    /// - Bound: working precision `p + 128`.
    /// - MPFR oracle: no (composite of `gammainc` / `gammainc_upper`).
    pub fn gamma_quantile(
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
        self.gamma_quantile_body(alpha, beta, p, rm, cc)
    }

    /// Body of [`Self::gamma_quantile`]: the same computation without the ceiling check, for the kernels at
    /// working widths up to `MAX_INTERNAL_WORKING_WIDTH`.
    pub(crate) fn gamma_quantile_body(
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
        if !finite_pos(alpha) || !finite_pos(beta) {
            return dist_nan();
        }
        if q_out_of_range(self, p) {
            return dist_nan();
        }
        if self.is_zero() {
            return zero_at(p);
        }
        if self.compare(&one_at(p)) == Some(0) {
            return crate::INF_POS;
        }
        let pw = quantile_work_p(p);
        let none = RoundingMode::None;
        let (r, upper) = tail_split(self, pw);
        let y = gamma_inv_log(alpha, &r, upper, pw, cc);
        ExactNum::mul_ref_body(beta, &y.exp_body(pw, none, cc), p, rm)
    }

    /// Chi-squared quantile with `k` degrees of freedom: the inverse of
    /// \(P(k/2, x/2)=q\).
    ///
    /// `self` is the probability \(q\). `q = 0` is `0`, `q = 1` is `+∞`; `q` outside
    /// `[0, 1]`, `k ≤ 0`, or a non-finite `k` is `NaN`.
    ///
    /// # Precision
    ///
    /// - Algorithm: `gamma_inv_log(k/2)` on the smaller tail at `p + 128`, then
    ///   `2 * exp(y)`.
    /// - Bound: working precision `p + 128`.
    /// - MPFR oracle: no (composite of `gammainc` / `gammainc_upper`).
    pub fn chi_squared_quantile(
        &self,
        k: &Self,
        p: usize,
        rm: RoundingMode,
        cc: &mut Consts,
    ) -> Self {
        if !crate::defs::precision_in_range(p) {
            return crate::defs::Refuse::refused();
        }
        self.chi_squared_quantile_body(k, p, rm, cc)
    }

    /// Body of [`Self::chi_squared_quantile`]: the same computation without the ceiling check, for the kernels at
    /// working widths up to `MAX_INTERNAL_WORKING_WIDTH`.
    pub(crate) fn chi_squared_quantile_body(
        &self,
        k: &Self,
        p: usize,
        rm: RoundingMode,
        cc: &mut Consts,
    ) -> Self {
        if self.is_nan() || k.is_nan() {
            return NAN;
        }
        if !finite_pos(k) {
            return dist_nan();
        }
        if q_out_of_range(self, p) {
            return dist_nan();
        }
        if self.is_zero() {
            return zero_at(p);
        }
        if self.compare(&one_at(p)) == Some(0) {
            return crate::INF_POS;
        }
        let pw = quantile_work_p(p);
        let none = RoundingMode::None;
        let two = ExactNum::from_u8_body(2, pw);
        let a = ExactNum::div_ref_body(k, &two, pw, none);
        let (r, upper) = tail_split(self, pw);
        let y = gamma_inv_log(&a, &r, upper, pw, cc);
        ExactNum::mul_ref_body(&two, &y.exp_body(pw, none, cc), p, rm)
    }

    /// Beta quantile: the inverse of the regularized incomplete beta
    /// \(I_x(\alpha,\beta)=q\).
    ///
    /// `self` is the probability \(q\). `q = 0` is `0`, `q = 1` is `1`; `q` outside
    /// `[0, 1]`, `alpha ≤ 0`, `beta ≤ 0`, or a non-finite parameter is `NaN`.
    ///
    /// # Precision
    ///
    /// - Algorithm: the smaller tail through the crate-private `beta_inv_logit`
    ///   Newton solver in the logit at `p + 128`, then the stable sigmoid.
    /// - Bound: working precision `p + 128`.
    /// - MPFR oracle: no (composite of `betainc`).
    pub fn beta_quantile(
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
        self.beta_quantile_body(alpha, beta, p, rm, cc)
    }

    /// Body of [`Self::beta_quantile`]: the same computation without the ceiling check, for the kernels at
    /// working widths up to `MAX_INTERNAL_WORKING_WIDTH`.
    pub(crate) fn beta_quantile_body(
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
        if !finite_pos(alpha) || !finite_pos(beta) {
            return dist_nan();
        }
        if q_out_of_range(self, p) {
            return dist_nan();
        }
        if self.is_zero() {
            return zero_at(p);
        }
        if self.compare(&one_at(p)) == Some(0) {
            return one_at(p);
        }
        let pw = quantile_work_p(p);
        let none = RoundingMode::None;
        let (r, upper) = tail_split(self, pw);
        let y = beta_inv_logit(alpha, beta, &r, upper, pw, cc);
        let x = if below_zero(&y) {
            let e = y.exp_body(pw, none, cc);
            let den = one_at(pw).add_body(&e, pw, none);
            ExactNum::div_ref_body(&e, &den, pw, none)
        } else {
            let e = y.neg_ref().exp_body(pw, none, cc);
            let den = one_at(pw).add_body(&e, pw, none);
            one_at(pw).div_body(&den, pw, none)
        };
        x.set_prec_val(p, rm)
    }

    /// Student-\(t\) quantile with `nu` degrees of freedom.
    ///
    /// `self` is the probability \(q\). `q = 0` is `-∞`, `q = 1` is `+∞`, the median
    /// `q = 1/2` is `0`; `q` outside `[0, 1]`, `nu ≤ 0`, or a non-finite `nu` is `NaN`.
    ///
    /// # Precision
    ///
    /// - Algorithm: with `r` the smaller tail, `I_{x_b}(nu/2, 1/2) = 2r` is inverted
    ///   through `beta_inv_logit` at `p + 128` (the beta tail is `2r` below the
    ///   quartile and `1 - 2r` above it), then `|t| = sqrt(nu * exp(-y))` with the
    ///   sign of `q - 1/2`.
    /// - Bound: working precision `p + 128`.
    /// - MPFR oracle: no (composite of `betainc`).
    pub fn student_t_quantile(
        &self,
        nu: &Self,
        p: usize,
        rm: RoundingMode,
        cc: &mut Consts,
    ) -> Self {
        if !crate::defs::precision_in_range(p) {
            return crate::defs::Refuse::refused();
        }
        self.student_t_quantile_body(nu, p, rm, cc)
    }

    /// Body of [`Self::student_t_quantile`]: the same computation without the ceiling check, for the kernels at
    /// working widths up to `MAX_INTERNAL_WORKING_WIDTH`.
    pub(crate) fn student_t_quantile_body(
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
        if q_out_of_range(self, p) {
            return dist_nan();
        }
        if self.is_zero() {
            return crate::INF_NEG;
        }
        if self.compare(&one_at(p)) == Some(0) {
            return crate::INF_POS;
        }
        let pw = quantile_work_p(p);
        let none = RoundingMode::None;
        let (r, upper) = tail_split(self, pw);
        if r.compare(&one_at(pw).div_body(&ExactNum::from_u8_body(2, pw), pw, none)) == Some(0) {
            return zero_at(p);
        }
        let two = ExactNum::from_u8_body(2, pw);
        let two_r = ExactNum::mul_ref_body(&two, &r, pw, none);
        let half = one_at(pw).div_body(&two, pw, none);
        let (beta_r, beta_upper) = if two_r.compare(&half) == Some(1) {
            (ExactNum::sub_ref_body(&one_at(pw), &two_r, pw, none), true)
        } else {
            (two_r, false)
        };
        let a = ExactNum::div_ref_body(nu, &two, pw, none);
        let y = beta_inv_logit(&a, &half, &beta_r, beta_upper, pw, cc);
        let mag = ExactNum::mul_ref_body(nu, &y.neg_ref().exp_body(pw, none, cc), pw, none)
            .sqrt_body(p, rm);
        if upper {
            mag
        } else {
            mag.neg()
        }
    }

    /// F-distribution quantile with `d1` and `d2` degrees of freedom: the inverse
    /// of \(I_{d_1x/(d_1x+d_2)}(d_1/2,d_2/2)=q\).
    ///
    /// `self` is the probability \(q\). `q = 0` is `0`, `q = 1` is `+∞`; `q` outside
    /// `[0, 1]`, `d1 ≤ 0`, `d2 ≤ 0`, or a non-finite degree of freedom is `NaN`.
    ///
    /// # Precision
    ///
    /// - Algorithm: the smaller tail through `beta_inv_logit(d1/2, d2/2)` at
    ///   `p + 128`, then `(d2/d1) * exp(y)` where `y` is the beta logit, so neither
    ///   end of the beta support cancels.
    /// - Bound: working precision `p + 128`.
    /// - MPFR oracle: no (composite of `betainc`).
    pub fn f_quantile(
        &self,
        d1: &Self,
        d2: &Self,
        p: usize,
        rm: RoundingMode,
        cc: &mut Consts,
    ) -> Self {
        if !crate::defs::precision_in_range(p) {
            return crate::defs::Refuse::refused();
        }
        self.f_quantile_body(d1, d2, p, rm, cc)
    }

    /// Body of [`Self::f_quantile`]: the same computation without the ceiling check, for the kernels at
    /// working widths up to `MAX_INTERNAL_WORKING_WIDTH`.
    pub(crate) fn f_quantile_body(
        &self,
        d1: &Self,
        d2: &Self,
        p: usize,
        rm: RoundingMode,
        cc: &mut Consts,
    ) -> Self {
        if self.is_nan() || d1.is_nan() || d2.is_nan() {
            return NAN;
        }
        if !finite_pos(d1) || !finite_pos(d2) {
            return dist_nan();
        }
        if q_out_of_range(self, p) {
            return dist_nan();
        }
        if self.is_zero() {
            return zero_at(p);
        }
        if self.compare(&one_at(p)) == Some(0) {
            return crate::INF_POS;
        }
        let pw = quantile_work_p(p);
        let none = RoundingMode::None;
        let two = ExactNum::from_u8_body(2, pw);
        let a = ExactNum::div_ref_body(d1, &two, pw, none);
        let b = ExactNum::div_ref_body(d2, &two, pw, none);
        let (r, upper) = tail_split(self, pw);
        let y = beta_inv_logit(&a, &b, &r, upper, pw, cc);
        let ratio = ExactNum::div_ref_body(d2, d1, pw, none);
        ExactNum::mul_ref_body(&ratio, &y.exp_body(pw, none, cc), p, rm)
    }

    /// Geometric PMF \(\mathrm{prob}(1-\mathrm{prob})^k\): the number of failures
    /// before the first success (the `negative_binomial_pmf` case \(r = 1\)).
    ///
    /// `self` is \(k\). Support is the integers `k ≥ 0`: any other `k` is `0`.
    /// `prob` outside `[0, 1]` is `NaN`; `prob = 0` gives `0` at every finite `k`,
    /// `prob = 1` is the degenerate mass at `0`.
    ///
    /// # Precision
    ///
    /// - Algorithm: `prob * exp(k * log1p(-prob))` at `p + WORD_BIT_SIZE`, so small
    ///   `prob` keeps full relative accuracy; one final rounding.
    /// - Bound: working precision `p + WORD_BIT_SIZE`.
    /// - MPFR oracle: no.
    pub fn geometric_pmf(&self, prob: &Self, p: usize, rm: RoundingMode, cc: &mut Consts) -> Self {
        if !crate::defs::precision_in_range(p) {
            return crate::defs::Refuse::refused();
        }
        self.geometric_pmf_body(prob, p, rm, cc)
    }

    /// Body of [`Self::geometric_pmf`]: the same computation without the ceiling check, for the kernels at
    /// working widths up to `MAX_INTERNAL_WORKING_WIDTH`.
    pub(crate) fn geometric_pmf_body(
        &self,
        prob: &Self,
        p: usize,
        rm: RoundingMode,
        cc: &mut Consts,
    ) -> Self {
        if self.is_nan() || prob.is_nan() {
            return NAN;
        }
        if below_zero(prob) || gt_one(prob, p) {
            return dist_nan();
        }
        if !nn_int(self) {
            return zero_at(p);
        }
        if prob.is_zero() {
            return zero_at(p);
        }
        if prob.compare(&one_at(p)) == Some(0) {
            return if self.is_zero() { one_at(p) } else { zero_at(p) };
        }
        let pw = work_p(p);
        let none = RoundingMode::None;
        let lq = prob.neg_ref().log1p_body(pw, none, cc);
        let tail = ExactNum::mul_ref_body(self, &lq, pw, none).exp_body(pw, none, cc);
        ExactNum::mul_ref_body(prob, &tail, p, rm)
    }

    /// Geometric CDF \(P(X \le x) = 1-(1-\mathrm{prob})^{\lfloor x\rfloor+1}\) for
    /// failures before the first success.
    ///
    /// `x < 0` is `0`, `x = +∞` is `1`. `prob` outside `[0, 1]` is `NaN`;
    /// `prob = 0` gives `0` at every finite `x`, `prob = 1` gives `1` for `x ≥ 0`.
    ///
    /// # Precision
    ///
    /// - Algorithm: `-expm1((floor(x)+1) * log1p(-prob))` at `p + WORD_BIT_SIZE`, so
    ///   small CDF values keep full relative accuracy; one final rounding.
    /// - Bound: working precision `p + WORD_BIT_SIZE`.
    /// - MPFR oracle: no.
    pub fn geometric_cdf(&self, prob: &Self, p: usize, rm: RoundingMode, cc: &mut Consts) -> Self {
        if !crate::defs::precision_in_range(p) {
            return crate::defs::Refuse::refused();
        }
        self.geometric_cdf_body(prob, p, rm, cc)
    }

    /// Body of [`Self::geometric_cdf`]: the same computation without the ceiling check, for the kernels at
    /// working widths up to `MAX_INTERNAL_WORKING_WIDTH`.
    pub(crate) fn geometric_cdf_body(
        &self,
        prob: &Self,
        p: usize,
        rm: RoundingMode,
        cc: &mut Consts,
    ) -> Self {
        if self.is_nan() || prob.is_nan() {
            return NAN;
        }
        if below_zero(prob) || gt_one(prob, p) {
            return dist_nan();
        }
        if below_zero(self) {
            return zero_at(p);
        }
        if self.is_inf() {
            return one_at(p);
        }
        if prob.is_zero() {
            return zero_at(p);
        }
        if prob.compare(&one_at(p)) == Some(0) {
            return one_at(p);
        }
        let pw = work_p(p);
        let none = RoundingMode::None;
        let kp1 = one_at(pw).add_body(&self.floor_ref(), pw, none);
        let lq = prob.neg_ref().log1p_body(pw, none, cc);
        kp1.mul_body(&lq, pw, none)
            .expm1_body(pw, none, cc)
            .neg()
            .set_prec_val(p, rm)
    }

    /// Negative-binomial PMF \(\binom{k+r-1}{k} \mathrm{prob}^r
    /// (1-\mathrm{prob})^k\): the number of failures before the \(r\)-th success.
    /// \(r\) may be any positive real (the generalized form).
    ///
    /// `self` is \(k\). Support is the integers `k ≥ 0`: any other `k` is `0`.
    /// `r ≤ 0`, a non-finite `r`, or `prob` outside `[0, 1]` is `NaN`;
    /// `prob = 0` gives `0` at every finite `k`, `prob = 1` is the mass at `0`.
    ///
    /// # Precision
    ///
    /// - Algorithm: `exp(ln_gamma(k+r) - ln_gamma(r) - ln_gamma(k+1) + r*ln(prob)
    ///   + k*log1p(-prob))` at `p + WORD_BIT_SIZE`; one final rounding.
    /// - Bound: working precision `p + WORD_BIT_SIZE`.
    /// - MPFR oracle: no.
    pub fn negative_binomial_pmf(
        &self,
        r: &Self,
        prob: &Self,
        p: usize,
        rm: RoundingMode,
        cc: &mut Consts,
    ) -> Self {
        if !crate::defs::precision_in_range(p) {
            return crate::defs::Refuse::refused();
        }
        self.negative_binomial_pmf_body(r, prob, p, rm, cc)
    }

    /// Body of [`Self::negative_binomial_pmf`]: the same computation without the ceiling check, for the kernels at
    /// working widths up to `MAX_INTERNAL_WORKING_WIDTH`.
    pub(crate) fn negative_binomial_pmf_body(
        &self,
        r: &Self,
        prob: &Self,
        p: usize,
        rm: RoundingMode,
        cc: &mut Consts,
    ) -> Self {
        if self.is_nan() || r.is_nan() || prob.is_nan() {
            return NAN;
        }
        if !finite_pos(r) || below_zero(prob) || gt_one(prob, p) {
            return dist_nan();
        }
        if !nn_int(self) {
            return zero_at(p);
        }
        if prob.is_zero() {
            return zero_at(p);
        }
        if prob.compare(&one_at(p)) == Some(0) {
            return if self.is_zero() { one_at(p) } else { zero_at(p) };
        }
        let pw = work_p(p);
        let none = RoundingMode::None;
        let kpr = ExactNum::add_ref_body(self, r, pw, none);
        let kp1 = one_at(pw).add_body(self, pw, none);
        let lg = kpr
            .ln_gamma_body(pw, none, cc)
            .sub_body(&r.ln_gamma_body(pw, none, cc), pw, none)
            .sub_body(&kp1.ln_gamma_body(pw, none, cc), pw, none);
        let lp = ExactNum::mul_ref_body(r, &prob.ln_body(pw, none, cc), pw, none);
        let lq = ExactNum::mul_ref_body(self, &prob.neg_ref().log1p_body(pw, none, cc), pw, none);
        lg.add_body(&lp, pw, none)
            .add_body(&lq, pw, none)
            .exp_body(pw, none, cc)
            .set_prec_val(p, rm)
    }

    /// Negative-binomial CDF \(P(X \le x) = I_{\mathrm{prob}}(r, \lfloor x\rfloor+1)\):
    /// failures before the \(r\)-th success, \(r > 0\) real.
    ///
    /// `x < 0` is `0`, `x = +∞` is `1`. `r ≤ 0`, a non-finite `r`, or `prob`
    /// outside `[0, 1]` is `NaN`; `prob = 0` gives `0` at every finite `x`,
    /// `prob = 1` gives `1` for `x ≥ 0`.
    ///
    /// # Precision
    ///
    /// - Algorithm: existing regularized `betainc` at `p + WORD_BIT_SIZE`, one
    ///   final rounding.
    /// - Bound: working precision `p + WORD_BIT_SIZE`.
    /// - MPFR oracle: no (composite of `betainc`).
    pub fn negative_binomial_cdf(
        &self,
        r: &Self,
        prob: &Self,
        p: usize,
        rm: RoundingMode,
        cc: &mut Consts,
    ) -> Self {
        if !crate::defs::precision_in_range(p) {
            return crate::defs::Refuse::refused();
        }
        self.negative_binomial_cdf_body(r, prob, p, rm, cc)
    }

    /// Body of [`Self::negative_binomial_cdf`]: the same computation without the ceiling check, for the kernels at
    /// working widths up to `MAX_INTERNAL_WORKING_WIDTH`.
    pub(crate) fn negative_binomial_cdf_body(
        &self,
        r: &Self,
        prob: &Self,
        p: usize,
        rm: RoundingMode,
        cc: &mut Consts,
    ) -> Self {
        if self.is_nan() || r.is_nan() || prob.is_nan() {
            return NAN;
        }
        if !finite_pos(r) || below_zero(prob) || gt_one(prob, p) {
            return dist_nan();
        }
        if below_zero(self) {
            return zero_at(p);
        }
        if self.is_inf() {
            return one_at(p);
        }
        if prob.is_zero() {
            return zero_at(p);
        }
        if prob.compare(&one_at(p)) == Some(0) {
            return one_at(p);
        }
        let pw = work_p(p);
        let none = RoundingMode::None;
        let kp1 = one_at(pw).add_body(&self.floor_ref(), pw, none);
        r.betainc_body(&kp1, prob, pw, none, cc).set_prec_val(p, rm)
    }

    /// Hypergeometric PMF \(\binom{K}{k}\binom{N-K}{n-k}/\binom{N}{n}\): successes
    /// in `draws` draws without replacement from a `population` holding `successes`
    /// success items.
    ///
    /// `self` is \(k\). Support is the integers
    /// `max(0, draws-(population-successes)) ≤ k ≤ min(draws, successes)`: any other
    /// `k` is `0`. A non-integer or negative parameter, `successes > population`, or
    /// `draws > population` is `NaN`.
    ///
    /// # Precision
    ///
    /// - Algorithm: multiplicative binomial coefficients at `p + WORD_BIT_SIZE`.
    /// - Bound: working precision `p + WORD_BIT_SIZE`.
    /// - MPFR oracle: no.
    pub fn hypergeometric_pmf(
        &self,
        draws: &Self,
        successes: &Self,
        population: &Self,
        p: usize,
        rm: RoundingMode,
        cc: &mut Consts,
    ) -> Self {
        if !crate::defs::precision_in_range(p) {
            return crate::defs::Refuse::refused();
        }
        self.hypergeometric_pmf_body(draws, successes, population, p, rm, cc)
    }

    /// Body of [`Self::hypergeometric_pmf`]: the same computation without the ceiling check, for the kernels at
    /// working widths up to `MAX_INTERNAL_WORKING_WIDTH`.
    pub(crate) fn hypergeometric_pmf_body(
        &self,
        draws: &Self,
        successes: &Self,
        population: &Self,
        p: usize,
        rm: RoundingMode,
        _cc: &mut Consts,
    ) -> Self {
        if self.is_nan() || draws.is_nan() || successes.is_nan() || population.is_nan() {
            return NAN;
        }
        if !nn_int(draws)
            || !nn_int(successes)
            || !nn_int(population)
            || matches!(successes.compare(population), Some(c) if c > 0)
            || matches!(draws.compare(population), Some(c) if c > 0)
        {
            return dist_nan();
        }
        let pw = work_p(p);
        let none = RoundingMode::None;
        let failures = ExactNum::sub_ref_body(population, successes, pw, none);
        let lo_raw = ExactNum::sub_ref_body(draws, &failures, pw, none);
        let lo = if below_zero(&lo_raw) { zero_at(pw) } else { lo_raw };
        let hi = if matches!(draws.compare(successes), Some(c) if c < 0) {
            draws
        } else {
            successes
        };
        if !nn_int(self)
            || matches!(self.compare(&lo), Some(c) if c < 0)
            || matches!(self.compare(hi), Some(c) if c > 0)
        {
            return zero_at(p);
        }
        let nmk = ExactNum::sub_ref_body(draws, self, pw, none);
        binom_mul(successes, self, pw)
            .mul_body(&binom_mul(&failures, &nmk, pw), pw, none)
            .div_body(&binom_mul(population, draws, pw), p, rm)
    }

    /// Hypergeometric CDF \(P(X \le x)\): successes in `draws` draws without
    /// replacement from a `population` holding `successes` success items; the mass
    /// at integers up to \(\lfloor x\rfloor\).
    ///
    /// Below the support is `0`, at or above the support top is `1`. A non-integer
    /// or negative parameter, `successes > population`, or `draws > population`
    /// is `NaN`.
    ///
    /// # Precision
    ///
    /// - Algorithm: PMF recurrence \(P(k+1)/P(k) = (K-k)(n-k)/((k+1)(N-K-n+k+1))\)
    ///   summed from the support bottom at `p + WORD_BIT_SIZE`; one final rounding.
    /// - Bound: working precision `p + WORD_BIT_SIZE`.
    /// - MPFR oracle: no.
    pub fn hypergeometric_cdf(
        &self,
        draws: &Self,
        successes: &Self,
        population: &Self,
        p: usize,
        rm: RoundingMode,
        cc: &mut Consts,
    ) -> Self {
        if !crate::defs::precision_in_range(p) {
            return crate::defs::Refuse::refused();
        }
        self.hypergeometric_cdf_body(draws, successes, population, p, rm, cc)
    }

    /// Body of [`Self::hypergeometric_cdf`]: the same computation without the ceiling check, for the kernels at
    /// working widths up to `MAX_INTERNAL_WORKING_WIDTH`.
    pub(crate) fn hypergeometric_cdf_body(
        &self,
        draws: &Self,
        successes: &Self,
        population: &Self,
        p: usize,
        rm: RoundingMode,
        cc: &mut Consts,
    ) -> Self {
        if self.is_nan() || draws.is_nan() || successes.is_nan() || population.is_nan() {
            return NAN;
        }
        if !nn_int(draws)
            || !nn_int(successes)
            || !nn_int(population)
            || matches!(successes.compare(population), Some(c) if c > 0)
            || matches!(draws.compare(population), Some(c) if c > 0)
        {
            return dist_nan();
        }
        let pw = work_p(p);
        let none = RoundingMode::None;
        let failures = ExactNum::sub_ref_body(population, successes, pw, none);
        let lo_raw = ExactNum::sub_ref_body(draws, &failures, pw, none);
        let lo = if below_zero(&lo_raw) { zero_at(pw) } else { lo_raw };
        let hi = if matches!(draws.compare(successes), Some(c) if c < 0) {
            draws
        } else {
            successes
        };
        if below_zero(self) {
            return zero_at(p);
        }
        let k_top = self.floor_ref();
        if matches!(k_top.compare(&lo), Some(c) if c < 0) {
            return zero_at(p);
        }
        if matches!(k_top.compare(hi), Some(c) if c >= 0) {
            return one_at(p);
        }
        let one = one_at(pw);
        let mut term = lo.hypergeometric_pmf_body(draws, successes, population, pw, none, cc);
        let mut sum = zero_at(pw).add_body(&term, pw, none);
        let mut k = lo;
        while matches!(k.compare(&k_top), Some(c) if c < 0) {
            let num = ExactNum::sub_ref_body(successes, &k, pw, none).mul_body(
                &ExactNum::sub_ref_body(draws, &k, pw, none),
                pw,
                none,
            );
            let den_tail = ExactNum::sub_ref_body(&failures, draws, pw, none)
                .add_body(&k, pw, none)
                .add_body(&one, pw, none);
            let den = ExactNum::add_ref_body(&k, &one, pw, none).mul_body(&den_tail, pw, none);
            term = term.mul_body(&num, pw, none).div_body(&den, pw, none);
            sum = sum.add_body(&term, pw, none);
            k = k.add_body(&one, pw, none);
        }
        sum.set_prec_val(p, rm)
    }

    /// Poisson quantile: the smallest integer `k >= 0` with `poisson_cdf(k, lambda) >= q`.
    ///
    /// `self` is the probability `q`. `q = 0` is `0`; `q = 1` is `+inf`, except the
    /// degenerate `lambda = 0` mass at `0`, which answers `0` for every `q > 0`.
    /// `q` outside `[0, 1]`, `lambda < 0`, or `lambda = +inf` is `NaN`.
    ///
    /// # Precision
    ///
    /// - Algorithm: bracket expansion from the mean seed `floor(lambda)`, then integer
    ///   bisection on the existing `poisson_cdf` at `p + 128`; no interpolation.
    /// - Bound: working precision `p + 384` (CDF at `p + 128`, a close decision re-evaluated at `p + 384`, not a
    ///   correct-rounding claim); the integer result is then rounded to `p`.
    /// - MPFR oracle: no.
    pub fn poisson_quantile(
        &self,
        lambda: &Self,
        p: usize,
        rm: RoundingMode,
        cc: &mut Consts,
    ) -> Self {
        if !crate::defs::precision_in_range(p) {
            return crate::defs::Refuse::refused();
        }
        self.poisson_quantile_body(lambda, p, rm, cc)
    }

    /// Body of [`Self::poisson_quantile`]: the same computation without the ceiling check, for the kernels at
    /// working widths up to `MAX_INTERNAL_WORKING_WIDTH`.
    pub(crate) fn poisson_quantile_body(
        &self,
        lambda: &Self,
        p: usize,
        rm: RoundingMode,
        cc: &mut Consts,
    ) -> Self {
        if self.is_nan() || lambda.is_nan() {
            return NAN;
        }
        if below_zero(lambda) || lambda.is_inf() {
            return dist_nan();
        }
        if q_out_of_range(self, p) {
            return dist_nan();
        }
        if self.is_zero() || lambda.is_zero() {
            return zero_at(p);
        }
        if self.compare(&one_at(p)) == Some(0) {
            return crate::INF_POS;
        }
        let pw = quantile_work_p(p);
        let none = RoundingMode::None;
        discrete_quantile_search(
            self,
            zero_at(pw),
            None,
            lambda.floor_ref(),
            pw,
            cc,
            |k, w, cc| k.poisson_cdf_body(lambda, w, none, cc),
        )
        .set_prec_val(p, rm)
    }

    /// Binomial quantile: the smallest integer `0 <= k <= n` with
    /// `binomial_cdf(k, n, prob) >= q`.
    ///
    /// `self` is the probability `q`. `q = 0` is `0`; `q = 1` is `n`, except the
    /// degenerate `prob = 0` mass at `0`, which answers `0` for every `q > 0`
    /// (`prob = 1` answers `n` for every `q > 0`). `q` outside `[0, 1]`, a
    /// non-integer or negative `n`, or `prob` outside `[0, 1]` is `NaN`.
    ///
    /// # Precision
    ///
    /// - Algorithm: bracket expansion from the mean seed `floor(n * prob)`, then
    ///   integer bisection on the existing `binomial_cdf` at `p + 128`.
    /// - Bound: working precision `p + 384` (CDF at `p + 128`, a close decision re-evaluated at `p + 384`, not a
    ///   correct-rounding claim); the integer result is then rounded to `p`.
    /// - MPFR oracle: no.
    pub fn binomial_quantile(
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
        self.binomial_quantile_body(n, prob, p, rm, cc)
    }

    /// Body of [`Self::binomial_quantile`]: the same computation without the ceiling check, for the kernels at
    /// working widths up to `MAX_INTERNAL_WORKING_WIDTH`.
    pub(crate) fn binomial_quantile_body(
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
        if !nn_int(n) || below_zero(prob) || gt_one(prob, p) {
            return dist_nan();
        }
        if q_out_of_range(self, p) {
            return dist_nan();
        }
        if self.is_zero() || prob.is_zero() {
            return zero_at(p);
        }
        if self.compare(&one_at(p)) == Some(0) || prob.compare(&one_at(p)) == Some(0) {
            return ExactNum::add_ref_body(n, &zero_at(work_p(p)), p, rm);
        }
        let pw = quantile_work_p(p);
        let none = RoundingMode::None;
        let seed = ExactNum::mul_ref_body(n, prob, pw, none).floor_ref();
        let top = ExactNum::add_ref_body(n, &zero_at(pw), pw, none);
        discrete_quantile_search(self, zero_at(pw), Some(top), seed, pw, cc, |k, w, cc| {
            k.binomial_cdf_body(n, prob, w, none, cc)
        })
        .set_prec_val(p, rm)
    }

    /// Geometric quantile: the smallest integer `k >= 0` with
    /// `geometric_cdf(k, prob) >= q`, failures before the first success (the
    /// `negative_binomial_quantile` case `r = 1`).
    ///
    /// `self` is the probability `q`. `q = 0` is `0`; `q = 1` is `+inf`, except the
    /// degenerate `prob = 1` mass at `0`, which answers `0` for every `q > 0`.
    /// `prob = 0` answers `+inf` for every `q > 0` (no finite `k` reaches `q`).
    /// `q` outside `[0, 1]` or `prob` outside `[0, 1]` is `NaN`.
    ///
    /// # Precision
    ///
    /// - Algorithm: bracket expansion from the mean seed `floor((1 - prob) / prob)`,
    ///   then integer bisection on the existing `geometric_cdf` at `p + 128`.
    /// - Bound: working precision `p + 384` (CDF at `p + 128`, a close decision re-evaluated at `p + 384`, not a
    ///   correct-rounding claim); the integer result is then rounded to `p`.
    /// - MPFR oracle: no.
    pub fn geometric_quantile(
        &self,
        prob: &Self,
        p: usize,
        rm: RoundingMode,
        cc: &mut Consts,
    ) -> Self {
        if !crate::defs::precision_in_range(p) {
            return crate::defs::Refuse::refused();
        }
        self.geometric_quantile_body(prob, p, rm, cc)
    }

    /// Body of [`Self::geometric_quantile`]: the same computation without the ceiling check, for the kernels at
    /// working widths up to `MAX_INTERNAL_WORKING_WIDTH`.
    pub(crate) fn geometric_quantile_body(
        &self,
        prob: &Self,
        p: usize,
        rm: RoundingMode,
        cc: &mut Consts,
    ) -> Self {
        if self.is_nan() || prob.is_nan() {
            return NAN;
        }
        if below_zero(prob) || gt_one(prob, p) {
            return dist_nan();
        }
        if q_out_of_range(self, p) {
            return dist_nan();
        }
        if self.is_zero() || prob.compare(&one_at(p)) == Some(0) {
            return zero_at(p);
        }
        if prob.is_zero() || self.compare(&one_at(p)) == Some(0) {
            return crate::INF_POS;
        }
        let pw = quantile_work_p(p);
        let none = RoundingMode::None;
        let seed = ExactNum::sub_ref_body(&one_at(pw), prob, pw, none)
            .div_body(prob, pw, none)
            .floor_ref();
        discrete_quantile_search(self, zero_at(pw), None, seed, pw, cc, |k, w, cc| {
            k.geometric_cdf_body(prob, w, none, cc)
        })
        .set_prec_val(p, rm)
    }

    /// Negative-binomial quantile: the smallest integer `k >= 0` with
    /// `negative_binomial_cdf(k, r, prob) >= q`, failures before the `r`-th success.
    /// `r` may be any positive real (the generalized form).
    ///
    /// `self` is the probability `q`. `q = 0` is `0`; `q = 1` is `+inf`, except the
    /// degenerate `prob = 1` mass at `0`, which answers `0` for every `q > 0`.
    /// `prob = 0` answers `+inf` for every `q > 0`. `q` outside `[0, 1]`, `r <= 0`,
    /// a non-finite `r`, or `prob` outside `[0, 1]` is `NaN`.
    ///
    /// # Precision
    ///
    /// - Algorithm: bracket expansion from the mean seed `floor(r (1 - prob) / prob)`,
    ///   then integer bisection on the existing `negative_binomial_cdf` at `p + 128`.
    /// - Bound: working precision `p + 384` (CDF at `p + 128`, a close decision re-evaluated at `p + 384`, not a
    ///   correct-rounding claim); the integer result is then rounded to `p`.
    /// - MPFR oracle: no.
    pub fn negative_binomial_quantile(
        &self,
        r: &Self,
        prob: &Self,
        p: usize,
        rm: RoundingMode,
        cc: &mut Consts,
    ) -> Self {
        if !crate::defs::precision_in_range(p) {
            return crate::defs::Refuse::refused();
        }
        self.negative_binomial_quantile_body(r, prob, p, rm, cc)
    }

    /// Body of [`Self::negative_binomial_quantile`]: the same computation without the ceiling check, for the kernels at
    /// working widths up to `MAX_INTERNAL_WORKING_WIDTH`.
    pub(crate) fn negative_binomial_quantile_body(
        &self,
        r: &Self,
        prob: &Self,
        p: usize,
        rm: RoundingMode,
        cc: &mut Consts,
    ) -> Self {
        if self.is_nan() || r.is_nan() || prob.is_nan() {
            return NAN;
        }
        if !finite_pos(r) || below_zero(prob) || gt_one(prob, p) {
            return dist_nan();
        }
        if q_out_of_range(self, p) {
            return dist_nan();
        }
        if self.is_zero() || prob.compare(&one_at(p)) == Some(0) {
            return zero_at(p);
        }
        if prob.is_zero() || self.compare(&one_at(p)) == Some(0) {
            return crate::INF_POS;
        }
        let pw = quantile_work_p(p);
        let none = RoundingMode::None;
        let seed = ExactNum::mul_ref_body(
            r,
            &ExactNum::sub_ref_body(&one_at(pw), prob, pw, none),
            pw,
            none,
        )
        .div_body(prob, pw, none)
        .floor_ref();
        discrete_quantile_search(self, zero_at(pw), None, seed, pw, cc, |k, w, cc| {
            k.negative_binomial_cdf_body(r, prob, w, none, cc)
        })
        .set_prec_val(p, rm)
    }

    /// Hypergeometric quantile: the smallest support integer `k` with
    /// `hypergeometric_cdf(k, draws, successes, population) >= q`: successes in
    /// `draws` draws without replacement from a `population` holding `successes`
    /// success items. The support is
    /// `max(0, draws - (population - successes)) <= k <= min(draws, successes)`.
    ///
    /// `self` is the probability `q`. `q = 0` is the support bottom, `q = 1` the
    /// support top. `q` outside `[0, 1]`, a non-integer or negative parameter,
    /// `successes > population`, or `draws > population` is `NaN`.
    ///
    /// # Precision
    ///
    /// - Algorithm: bracket expansion from the mean seed
    ///   `floor(draws * successes / population)`, then integer bisection on the
    ///   existing `hypergeometric_cdf` at `p + 128`.
    /// - Bound: working precision `p + 384` (CDF at `p + 128`, a close decision re-evaluated at `p + 384`, not a
    ///   correct-rounding claim); the integer result is then rounded to `p`.
    /// - MPFR oracle: no.
    pub fn hypergeometric_quantile(
        &self,
        draws: &Self,
        successes: &Self,
        population: &Self,
        p: usize,
        rm: RoundingMode,
        cc: &mut Consts,
    ) -> Self {
        if !crate::defs::precision_in_range(p) {
            return crate::defs::Refuse::refused();
        }
        self.hypergeometric_quantile_body(draws, successes, population, p, rm, cc)
    }

    /// Body of [`Self::hypergeometric_quantile`]: the same computation without the ceiling check, for the kernels at
    /// working widths up to `MAX_INTERNAL_WORKING_WIDTH`.
    pub(crate) fn hypergeometric_quantile_body(
        &self,
        draws: &Self,
        successes: &Self,
        population: &Self,
        p: usize,
        rm: RoundingMode,
        cc: &mut Consts,
    ) -> Self {
        if self.is_nan() || draws.is_nan() || successes.is_nan() || population.is_nan() {
            return NAN;
        }
        if !nn_int(draws)
            || !nn_int(successes)
            || !nn_int(population)
            || matches!(successes.compare(population), Some(c) if c > 0)
            || matches!(draws.compare(population), Some(c) if c > 0)
        {
            return dist_nan();
        }
        if q_out_of_range(self, p) {
            return dist_nan();
        }
        let pw = quantile_work_p(p);
        let none = RoundingMode::None;
        let failures = ExactNum::sub_ref_body(population, successes, pw, none);
        let lo_raw = ExactNum::sub_ref_body(draws, &failures, pw, none);
        let lo = if below_zero(&lo_raw) { zero_at(pw) } else { lo_raw };
        let hi = if matches!(draws.compare(successes), Some(c) if c < 0) {
            draws
        } else {
            successes
        };
        if self.is_zero() {
            return lo.set_prec_val(p, rm);
        }
        if self.compare(&one_at(p)) == Some(0) {
            return ExactNum::add_ref_body(hi, &zero_at(pw), p, rm);
        }
        if lo.compare(hi) == Some(0) {
            return lo.set_prec_val(p, rm);
        }
        let seed = ExactNum::mul_ref_body(draws, successes, pw, none)
            .div_body(population, pw, none)
            .floor_ref();
        let top = ExactNum::add_ref_body(hi, &zero_at(pw), pw, none);
        discrete_quantile_search(self, lo, Some(top), seed, pw, cc, |k, w, cc| {
            k.hypergeometric_cdf_body(draws, successes, population, w, none, cc)
        })
        .set_prec_val(p, rm)
    }
    /// Multivariate normal density
    /// \((2\pi)^{-n/2}|\Sigma|^{-1/2}\exp(-(x-\mu)^T\Sigma^{-1}(x-\mu)/2)\),
    /// `x` and `mean` of length `n ≥ 2`, `cov` the `n × n` covariance in row-major order.
    ///
    /// Contract (Jeff 2026-01-01): a shape mismatch, `n < 2`, a non-finite `mean` or
    /// `cov` entry, an asymmetric `cov` (exact comparison), or a singular / not
    /// positive-definite `cov` is `NaN`; parameter validation wins over the support
    /// check, so an infinite `x` component with a singular `cov` is `NaN`, while with a
    /// valid `cov` it is the true `0`. A Cholesky pivot at or below
    /// `cov[i][i] · 2^-(pw - 32)` at the working width `pw` is treated as singular:
    /// an exactly singular dyadic `cov` can leave a pivot of that size from rounding,
    /// and a true pivot ratio under it is below the working precision. Not wired into
    /// `expr!` (scalar-only).
    ///
    /// # Precision
    ///
    /// - Algorithm: private Cholesky factor `Σ = L L^T` at the working width, forward
    ///   solve `L y = x - μ`, then `exp` of the log density; one final rounding to `p`.
    /// - Bound: working precision `p + 128 + 16·⌈log2(n + 1)⌉` (not a
    ///   correct-rounding claim).
    /// - MPFR oracle: no (composite of `exp` / `ln` / `sqrt` / `π`).
    pub fn multivariate_normal_pdf(
        x: &[Self],
        mean: &[Self],
        cov: &[Self],
        p: usize,
        rm: RoundingMode,
        cc: &mut Consts,
    ) -> Self {
        if !crate::defs::precision_in_range(p) {
            return crate::defs::Refuse::refused();
        }
        Self::multivariate_normal_pdf_body(x, mean, cov, p, rm, cc)
    }

    /// Body of [`Self::multivariate_normal_pdf`]: the same computation without the ceiling check, for the kernels at
    /// working widths up to `MAX_INTERNAL_WORKING_WIDTH`.
    pub(crate) fn multivariate_normal_pdf_body(
        x: &[Self],
        mean: &[Self],
        cov: &[Self],
        p: usize,
        rm: RoundingMode,
        cc: &mut Consts,
    ) -> Self {
        match multivariate_normal_log_pdf_value(x, mean, cov, p, cc) {
            MvValue::Finite(log_pdf, _pw) => log_pdf.exp_body(p, rm, cc),
            MvValue::Zero => zero_at(p),
            MvValue::PosInf => crate::INF_POS,
            MvValue::Nan => dist_nan(),
            MvValue::InputNan => NAN,
        }
    }

    /// Log of the multivariate normal density; see [`Self::multivariate_normal_pdf`]
    /// for the contract. An infinite `x` component with a valid `cov` is `-∞`.
    ///
    /// # Precision
    ///
    /// - Algorithm: private Cholesky factor and forward solve at the working width,
    ///   `-(n·ln(2π) + 2·Σ ln L[i][i] + ‖y‖²)/2`; one final rounding to `p`.
    /// - Bound: working precision `p + 128 + 16·⌈log2(n + 1)⌉` (not a
    ///   correct-rounding claim).
    /// - MPFR oracle: no (composite of `ln` / `sqrt` / `π`).
    pub fn multivariate_normal_log_pdf(
        x: &[Self],
        mean: &[Self],
        cov: &[Self],
        p: usize,
        rm: RoundingMode,
        cc: &mut Consts,
    ) -> Self {
        if !crate::defs::precision_in_range(p) {
            return crate::defs::Refuse::refused();
        }
        Self::multivariate_normal_log_pdf_body(x, mean, cov, p, rm, cc)
    }

    /// Body of [`Self::multivariate_normal_log_pdf`]: the same computation without the ceiling check, for the kernels at
    /// working widths up to `MAX_INTERNAL_WORKING_WIDTH`.
    pub(crate) fn multivariate_normal_log_pdf_body(
        x: &[Self],
        mean: &[Self],
        cov: &[Self],
        p: usize,
        rm: RoundingMode,
        cc: &mut Consts,
    ) -> Self {
        match multivariate_normal_log_pdf_value(x, mean, cov, p, cc) {
            MvValue::Finite(log_pdf, _pw) => log_pdf.set_prec_val(p, rm),
            MvValue::Zero => crate::INF_NEG,
            MvValue::PosInf => crate::INF_POS,
            MvValue::Nan => dist_nan(),
            MvValue::InputNan => NAN,
        }
    }

    /// Dirichlet density \(\Gamma(\alpha_0)\prod_i x_i^{\alpha_i-1}/\Gamma(\alpha_i)\),
    /// `α0 = Σ αi`, `x` and `alpha` of length `k ≥ 2`.
    ///
    /// Contract (Jeff 2026-01-01): a shape mismatch, `k < 2`, or an `alpha` entry that
    /// is not finite and strictly positive is `NaN`, with parameter validation first.
    /// Support is the exact simplex: every `x_i ∈ [0, 1]` and `Σ x_i = 1` exactly, as
    /// dyadic values; outside it the density is the true `0`. Thirds are not dyadic,
    /// so a caller wanting `(1/3, 1/3, 1/3)` must pass components that sum to exactly
    /// `1` at their stored precision or the answer is `0`. On the boundary a zero
    /// component with `alpha_i < 1` is `+∞` (a singular factor wins over a vanishing
    /// one), with `alpha_i > 1` and no singular factor it is `0`, and `alpha_i = 1`
    /// contributes a factor of `1`. Not wired into `expr!` (scalar-only).
    ///
    /// # Precision
    ///
    /// - Algorithm: `exp` of the log density (`ln_gamma` / `ln` sums) at the working
    ///   width; one final rounding to `p`.
    /// - Bound: working precision `p + 128 + 16·⌈log2(k + 1)⌉` (not a
    ///   correct-rounding claim).
    /// - MPFR oracle: no (composite of `exp` / `ln` / `ln_gamma`).
    pub fn dirichlet_pdf(
        x: &[Self],
        alpha: &[Self],
        p: usize,
        rm: RoundingMode,
        cc: &mut Consts,
    ) -> Self {
        if !crate::defs::precision_in_range(p) {
            return crate::defs::Refuse::refused();
        }
        Self::dirichlet_pdf_body(x, alpha, p, rm, cc)
    }

    /// Body of [`Self::dirichlet_pdf`]: the same computation without the ceiling check, for the kernels at
    /// working widths up to `MAX_INTERNAL_WORKING_WIDTH`.
    pub(crate) fn dirichlet_pdf_body(
        x: &[Self],
        alpha: &[Self],
        p: usize,
        rm: RoundingMode,
        cc: &mut Consts,
    ) -> Self {
        match dirichlet_log_pdf_value(x, alpha, p, cc) {
            MvValue::Finite(log_pdf, _pw) => log_pdf.exp_body(p, rm, cc),
            MvValue::Zero => zero_at(p),
            MvValue::PosInf => crate::INF_POS,
            MvValue::Nan => dist_nan(),
            MvValue::InputNan => NAN,
        }
    }

    /// Log of the Dirichlet density; see [`Self::dirichlet_pdf`] for the contract.
    /// Outside the exact simplex it is `-∞`; a singular boundary point is `+∞`.
    ///
    /// # Precision
    ///
    /// - Algorithm: `ln_gamma(α0) - Σ ln_gamma(αi) + Σ (αi - 1)·ln x_i` at the
    ///   working width; one final rounding to `p`.
    /// - Bound: working precision `p + 128 + 16·⌈log2(k + 1)⌉` (not a
    ///   correct-rounding claim).
    /// - MPFR oracle: no (composite of `ln` / `ln_gamma`).
    pub fn dirichlet_log_pdf(
        x: &[Self],
        alpha: &[Self],
        p: usize,
        rm: RoundingMode,
        cc: &mut Consts,
    ) -> Self {
        if !crate::defs::precision_in_range(p) {
            return crate::defs::Refuse::refused();
        }
        Self::dirichlet_log_pdf_body(x, alpha, p, rm, cc)
    }

    /// Body of [`Self::dirichlet_log_pdf`]: the same computation without the ceiling check, for the kernels at
    /// working widths up to `MAX_INTERNAL_WORKING_WIDTH`.
    pub(crate) fn dirichlet_log_pdf_body(
        x: &[Self],
        alpha: &[Self],
        p: usize,
        rm: RoundingMode,
        cc: &mut Consts,
    ) -> Self {
        match dirichlet_log_pdf_value(x, alpha, p, cc) {
            MvValue::Finite(log_pdf, _pw) => log_pdf.set_prec_val(p, rm),
            MvValue::Zero => crate::INF_NEG,
            MvValue::PosInf => crate::INF_POS,
            MvValue::Nan => dist_nan(),
            MvValue::InputNan => NAN,
        }
    }

    /// Wishart density
    /// \(|X|^{(\nu-n-1)/2}\exp(-\mathrm{tr}(V^{-1}X)/2)
    /// /(2^{\nu n/2}|V|^{\nu/2}\Gamma_n(\nu/2))\), `x` and the scale matrix
    /// `scale` (\(V\)) the row-major `n × n` matrices, `nu` (\(\nu\)) real.
    /// The scale-\(V\) parameterization: the mean is \(\nu V\).
    ///
    /// Contract (Jeff 2026-01-01): a shape mismatch (either slice not `n × n`),
    /// `n < 2`, `nu` not finite or `nu ≤ n - 1`, a non-finite `scale` entry, an
    /// asymmetric `scale` (exact comparison), or a singular / not
    /// positive-definite `scale` is `NaN`; parameter validation wins over the
    /// support check. Support is the symmetric positive-semidefinite cone: an
    /// asymmetric or indefinite `x`, or an infinite `x` entry, is the true `0`
    /// with valid parameters. A singular positive-semidefinite `x` is answered
    /// by the formula limit in the determinant factor: `0` when `nu > n + 1`,
    /// the finite value with that factor `1` when `nu = n + 1`, and `+∞` when
    /// `n - 1 < nu < n + 1`. A Cholesky pivot of `scale`, or a Wishart pivot of
    /// `x`, at or below the working-width tolerance `2^-(pw - 32)` relative to
    /// the matrix scale counts as singular, as for the multivariate normal.
    /// Not wired into `expr!` (scalar-only).
    ///
    /// # Precision
    ///
    /// - Algorithm: private Cholesky factor of `scale` plus triangular solves
    ///   for `tr(V^-1 X)`, a diagonally pivoted `LDL^T` sweep for `ln |X|` and
    ///   the semidefinite classification, and `ln_gamma` sums for
    ///   `Γ_n(ν/2)`, all at the working width; `exp` of the log density, one
    ///   final rounding to `p`.
    /// - Bound: working precision `p + 128 + 16·⌈log2(n + 1)⌉` (not a
    ///   correct-rounding claim).
    /// - MPFR oracle: no (composite of `exp` / `ln` / `ln_gamma` / `π`).
    pub fn wishart_pdf(
        x: &[Self],
        nu: &Self,
        scale: &[Self],
        p: usize,
        rm: RoundingMode,
        cc: &mut Consts,
    ) -> Self {
        if !crate::defs::precision_in_range(p) {
            return crate::defs::Refuse::refused();
        }
        Self::wishart_pdf_body(x, nu, scale, p, rm, cc)
    }

    /// Body of [`Self::wishart_pdf`]: the same computation without the ceiling check, for the kernels at
    /// working widths up to `MAX_INTERNAL_WORKING_WIDTH`.
    pub(crate) fn wishart_pdf_body(
        x: &[Self],
        nu: &Self,
        scale: &[Self],
        p: usize,
        rm: RoundingMode,
        cc: &mut Consts,
    ) -> Self {
        match wishart_log_pdf_value(x, nu, scale, p, cc) {
            MvValue::Finite(log_pdf, _pw) => log_pdf.exp_body(p, rm, cc),
            MvValue::Zero => zero_at(p),
            MvValue::PosInf => crate::INF_POS,
            MvValue::Nan => dist_nan(),
            MvValue::InputNan => NAN,
        }
    }

    /// Log of the Wishart density; see [`Self::wishart_pdf`] for the contract.
    /// Outside the positive-semidefinite support it is `-∞`; a singular `x`
    /// with `n - 1 < nu < n + 1` is `+∞`.
    ///
    /// # Precision
    ///
    /// - Algorithm: `((ν-n-1)/2)·ln|X| - tr(V^-1 X)/2 - (νn/2)·ln 2
    ///   - (ν/2)·ln|V| - ln Γ_n(ν/2)` at the working width; one final
    ///   rounding to `p`.
    /// - Bound: working precision `p + 128 + 16·⌈log2(n + 1)⌉` (not a
    ///   correct-rounding claim).
    /// - MPFR oracle: no (composite of `ln` / `ln_gamma` / `π`).
    pub fn wishart_log_pdf(
        x: &[Self],
        nu: &Self,
        scale: &[Self],
        p: usize,
        rm: RoundingMode,
        cc: &mut Consts,
    ) -> Self {
        if !crate::defs::precision_in_range(p) {
            return crate::defs::Refuse::refused();
        }
        Self::wishart_log_pdf_body(x, nu, scale, p, rm, cc)
    }

    /// Body of [`Self::wishart_log_pdf`]: the same computation without the ceiling check, for the kernels at
    /// working widths up to `MAX_INTERNAL_WORKING_WIDTH`.
    pub(crate) fn wishart_log_pdf_body(
        x: &[Self],
        nu: &Self,
        scale: &[Self],
        p: usize,
        rm: RoundingMode,
        cc: &mut Consts,
    ) -> Self {
        match wishart_log_pdf_value(x, nu, scale, p, cc) {
            MvValue::Finite(log_pdf, _pw) => log_pdf.set_prec_val(p, rm),
            MvValue::Zero => crate::INF_NEG,
            MvValue::PosInf => crate::INF_POS,
            MvValue::Nan => dist_nan(),
            MvValue::InputNan => NAN,
        }
    }
}

/// Outcome of a multivariate log-density evaluation at the working width: a finite
/// value with its width, the true zero density (`0` / `-∞` for the log form), a
/// singular Dirichlet boundary (`+∞` in both forms), an invalid parameter, or a NaN
/// input.
enum MvValue {
    Finite(ExactNum, usize),
    Zero,
    PosInf,
    Nan,
    InputNan,
}

/// Working width of the multivariate kernels: guard bits grow with the dimension so
/// the `n`-term sums and the Cholesky recurrence stay under the output grid.
fn mv_work_p(p: usize, n: usize) -> usize {
    let mut guard = 128usize;
    let mut m = n.saturating_add(1);
    while m > 1 {
        guard = guard.saturating_add(16);
        m /= 2;
    }
    p.saturating_add(guard)
}

/// Private Cholesky factor `L` (row-major, lower triangular) of the symmetric
/// positive-definite `cov` at width `pw`, or `None` when a pivot is not positive
/// past the working-width tolerance (singular or not positive-definite). The
/// caller has already checked exact symmetry and finiteness.
fn cholesky_lower(cov: &[ExactNum], n: usize, pw: usize) -> Option<alloc::vec::Vec<ExactNum>> {
    let none = RoundingMode::None;
    let mut l: alloc::vec::Vec<ExactNum> = alloc::vec::Vec::with_capacity(n * n);
    for _ in 0..n * n {
        l.push(zero_at(pw));
    }
    for i in 0..n {
        for j in 0..=i {
            let mut acc = ExactNum::add_ref_body(&cov[i * n + j], &zero_at(pw), pw, none);
            for k in 0..j {
                let term = ExactNum::mul_ref_body(&l[i * n + k], &l[j * n + k], pw, none);
                acc = acc.sub_body(&term, pw, none);
            }
            if i == j {
                let tol = ExactNum::add_ref_body(&cov[i * n + i], &zero_at(pw), pw, none)
                    .ldexp_body(-(pw as i64 - 32), pw, none);
                if acc.is_nan() || matches!(acc.compare(&tol), Some(c) if c <= 0) {
                    return None;
                }
                l[i * n + i] = acc.sqrt_body(pw, none);
            } else {
                l[i * n + j] = acc.div_body(&l[j * n + j], pw, none);
            }
        }
    }
    Some(l)
}

/// Multivariate normal log density at the working width, with the contract of
/// [`ExactNum::multivariate_normal_pdf`]: parameters (shape, finiteness, exact
/// symmetry, positive-definiteness) are validated before the `x` support check.
fn multivariate_normal_log_pdf_value(
    x: &[ExactNum],
    mean: &[ExactNum],
    cov: &[ExactNum],
    p: usize,
    cc: &mut Consts,
) -> MvValue {
    let n = x.len();
    if n < 2 || mean.len() != n || cov.len() != n * n {
        return MvValue::Nan;
    }
    if x.iter().chain(mean).chain(cov).any(|v| v.is_nan()) {
        return MvValue::InputNan;
    }
    if mean.iter().chain(cov).any(|v| v.is_inf()) {
        return MvValue::Nan;
    }
    for i in 0..n {
        for j in 0..i {
            if cov[i * n + j].compare(&cov[j * n + i]) != Some(0) {
                return MvValue::Nan;
            }
        }
    }
    let pw = mv_work_p(p, n);
    let none = RoundingMode::None;
    let Some(l) = cholesky_lower(cov, n, pw) else {
        return MvValue::Nan;
    };
    if x.iter().any(|v| v.is_inf()) {
        return MvValue::Zero;
    }
    // Forward solve L y = x - mean; the quadratic form is ||y||^2.
    let mut y: alloc::vec::Vec<ExactNum> = alloc::vec::Vec::with_capacity(n);
    for i in 0..n {
        let mut acc = ExactNum::sub_ref_body(&x[i], &mean[i], pw, none);
        for k in 0..i {
            let term = ExactNum::mul_ref_body(&l[i * n + k], &y[k], pw, none);
            acc = acc.sub_body(&term, pw, none);
        }
        y.push(acc.div_body(&l[i * n + i], pw, none));
    }
    let mut quad = zero_at(pw);
    for yi in &y {
        quad = quad.add_body(&yi.sqr_body(pw, none), pw, none);
    }
    let mut log_det_half = zero_at(pw);
    for i in 0..n {
        log_det_half = log_det_half.add_body(&l[i * n + i].ln_body(pw, none, cc), pw, none);
    }
    let two = ExactNum::from_u8_body(2, pw);
    let ln_two_pi =
        ExactNum::mul_ref_body(&two, &cc.pi_body(pw, none), pw, none).ln_body(pw, none, cc);
    let n_val = ExactNum::from_word_body(n as crate::defs::Word, pw);
    let head = ExactNum::mul_ref_body(&n_val, &ln_two_pi, pw, none)
        .add_body(
            &ExactNum::mul_ref_body(&two, &log_det_half, pw, none),
            pw,
            none,
        )
        .add_body(&quad, pw, none);
    let log_pdf = head.div_body(&two, pw, none).neg();
    MvValue::Finite(log_pdf, pw)
}

/// Whether `x` lies on the exact simplex: every component in `[0, 1]` and the
/// components summing to exactly `1` as dyadic values. The sum is formed at a
/// width covering the components' exponent spread and stored precisions (capped
/// at `MAX_PRECISION`), so the comparison is exact, not a tolerance.
fn on_exact_simplex(x: &[ExactNum], p: usize) -> bool {
    if x.iter().any(|v| below_zero(v) || gt_one(v, p)) {
        return false;
    }
    let mut lo: i64 = 0;
    let mut hi: i64 = 0;
    for v in x {
        if v.is_zero() {
            continue;
        }
        let Some(e) = v.exponent() else {
            return false;
        };
        let prec = v.precision().unwrap_or(p) as i64;
        lo = lo.min(e - prec);
        hi = hi.max(e);
    }
    let spread = usize::try_from(hi - lo).unwrap_or(usize::MAX);
    let w = spread
        .saturating_add(64)
        .max(mv_work_p(p, x.len()))
        .min(crate::defs::MAX_PRECISION);
    let none = RoundingMode::None;
    let mut sum = zero_at(w);
    for v in x {
        sum = sum.add_body(v, w, none);
    }
    sum.compare(&one_at(w)) == Some(0)
}

/// Dirichlet log density at the working width, with the contract of
/// [`ExactNum::dirichlet_pdf`]: `alpha` is validated before the simplex support
/// check.
fn dirichlet_log_pdf_value(
    x: &[ExactNum],
    alpha: &[ExactNum],
    p: usize,
    cc: &mut Consts,
) -> MvValue {
    let k = x.len();
    if k < 2 || alpha.len() != k {
        return MvValue::Nan;
    }
    if x.iter().chain(alpha).any(|v| v.is_nan()) {
        return MvValue::InputNan;
    }
    if alpha.iter().any(|a| !finite_pos(a)) {
        return MvValue::Nan;
    }
    if !on_exact_simplex(x, p) {
        return MvValue::Zero;
    }
    let pw = mv_work_p(p, k);
    let none = RoundingMode::None;
    let one = one_at(pw);
    let mut singular = false;
    let mut vanishing = false;
    for (xi, ai) in x.iter().zip(alpha) {
        if xi.is_zero() {
            match ai.compare(&one) {
                Some(c) if c < 0 => singular = true,
                Some(c) if c > 0 => vanishing = true,
                _ => {}
            }
        }
    }
    if singular {
        return MvValue::PosInf;
    }
    if vanishing {
        return MvValue::Zero;
    }
    let mut alpha0 = zero_at(pw);
    for ai in alpha {
        alpha0 = alpha0.add_body(ai, pw, none);
    }
    let mut acc = alpha0.ln_gamma_body(pw, none, cc);
    for (xi, ai) in x.iter().zip(alpha) {
        acc = acc.sub_body(&ai.ln_gamma_body(pw, none, cc), pw, none);
        if !xi.is_zero() {
            let am1 = ExactNum::sub_ref_body(ai, &one, pw, none);
            let term = ExactNum::mul_ref_body(&am1, &xi.ln_body(pw, none, cc), pw, none);
            acc = acc.add_body(&term, pw, none);
        }
    }
    MvValue::Finite(acc, pw)
}

/// Classification of a symmetric matrix `x` for the Wishart support: positive
/// definite with its log determinant at the working width, singular positive
/// semidefinite, or indefinite (outside the support).
enum PsdClass {
    PositiveDefinite(ExactNum),
    Singular,
    Indefinite,
}

/// Diagonally pivoted `LDL^T` sweep of the symmetric `x` at width `pw`: each
/// step takes the largest remaining diagonal as pivot, accumulates
/// `ln pivot` into the log determinant, and forms the Schur complement of
/// the rest. A pivot below `-tol`, or a remaining block that is not zero
/// within `tol` once no pivot exceeds `tol`, is indefinite; a zero remaining
/// block is singular positive semidefinite. `tol` is the largest entry
/// magnitude times `2^-(pw - 32)`, the multivariate-normal pivot tolerance:
/// an exactly singular dyadic `x` leaves a Schur residual of that size from
/// rounding, and a true pivot ratio under it is below the working precision.
/// The caller has already checked exact symmetry and finiteness.
fn psd_log_det(x: &[ExactNum], n: usize, pw: usize, cc: &mut Consts) -> PsdClass {
    let none = RoundingMode::None;
    let mut a: alloc::vec::Vec<ExactNum> = alloc::vec::Vec::with_capacity(n * n);
    let mut scale_abs = zero_at(pw);
    for v in x {
        a.push(ExactNum::add_ref_body(v, &zero_at(pw), pw, none));
        if v.abs_cmp(&scale_abs) == Some(1) {
            scale_abs = ExactNum::add_ref_body(&v.abs_ref(), &zero_at(pw), pw, none);
        }
    }
    let tol = scale_abs.ldexp_body(-(pw as i64 - 32), pw, none);
    let mut remaining: alloc::vec::Vec<usize> = alloc::vec::Vec::with_capacity(n);
    for i in 0..n {
        remaining.push(i);
    }
    let mut log_det = zero_at(pw);
    while !remaining.is_empty() {
        let mut pick = 0usize;
        for (pos, &i) in remaining.iter().enumerate() {
            let best = remaining[pick];
            if a[i * n + i].compare(&a[best * n + best]) == Some(1) {
                pick = pos;
            }
        }
        let pivot_idx = remaining[pick];
        let pivot = ExactNum::add_ref_body(&a[pivot_idx * n + pivot_idx], &zero_at(pw), pw, none);
        if below_zero(&pivot) && pivot.abs_cmp(&tol) == Some(1) {
            return PsdClass::Indefinite;
        }
        if matches!(pivot.compare(&tol), Some(c) if c <= 0) {
            for &i in &remaining {
                for &j in &remaining {
                    if a[i * n + j].abs_cmp(&tol) == Some(1) {
                        return PsdClass::Indefinite;
                    }
                }
            }
            return PsdClass::Singular;
        }
        log_det = log_det.add_body(&pivot.ln_body(pw, none, cc), pw, none);
        for &i in &remaining {
            if i != pivot_idx {
                for &j in &remaining {
                    if j != pivot_idx {
                        let term = ExactNum::mul_ref_body(
                            &a[i * n + pivot_idx],
                            &a[j * n + pivot_idx],
                            pw,
                            none,
                        )
                        .div_body(&pivot, pw, none);
                        let updated = ExactNum::sub_ref_body(&a[i * n + j], &term, pw, none);
                        a[i * n + j] = updated;
                    }
                }
            }
        }
        remaining.remove(pick);
    }
    PsdClass::PositiveDefinite(log_det)
}

/// Wishart log density at the working width, with the contract of
/// [`ExactNum::wishart_pdf`]: parameters (shape, `nu > n - 1` finite, exact
/// symmetry and positive-definiteness of `scale`) are validated before the
/// `x` support check, and a singular positive-semidefinite `x` is answered
/// by the determinant-factor limit.
fn wishart_log_pdf_value(
    x: &[ExactNum],
    nu: &ExactNum,
    scale: &[ExactNum],
    p: usize,
    cc: &mut Consts,
) -> MvValue {
    let mut n = 0usize;
    while n * n < x.len() {
        n += 1;
    }
    if n < 2 || n * n != x.len() || scale.len() != x.len() {
        return MvValue::Nan;
    }
    if nu.is_nan() || x.iter().chain(scale).any(|v| v.is_nan()) {
        return MvValue::InputNan;
    }
    let pw = mv_work_p(p, n);
    let none = RoundingMode::None;
    let one = one_at(pw);
    let two = ExactNum::from_u8_body(2, pw);
    let n_val = ExactNum::from_word_body(n as crate::defs::Word, pw);
    let nm1 = ExactNum::from_word_body((n - 1) as crate::defs::Word, pw);
    if nu.is_inf() || nu.compare(&nm1) != Some(1) {
        return MvValue::Nan;
    }
    if scale.iter().any(|v| v.is_inf()) {
        return MvValue::Nan;
    }
    for i in 0..n {
        for j in 0..i {
            if scale[i * n + j].compare(&scale[j * n + i]) != Some(0) {
                return MvValue::Nan;
            }
        }
    }
    let Some(l) = cholesky_lower(scale, n, pw) else {
        return MvValue::Nan;
    };
    if x.iter().any(|v| v.is_inf()) {
        return MvValue::Zero;
    }
    for i in 0..n {
        for j in 0..i {
            if x[i * n + j].compare(&x[j * n + i]) != Some(0) {
                return MvValue::Zero;
            }
        }
    }
    let np1 = ExactNum::from_word_body((n + 1) as crate::defs::Word, pw);
    let log_det_x = match psd_log_det(x, n, pw, cc) {
        PsdClass::PositiveDefinite(log_det) => Some(log_det),
        PsdClass::Indefinite => return MvValue::Zero,
        PsdClass::Singular => match nu.compare(&np1) {
            Some(c) if c < 0 => return MvValue::PosInf,
            Some(0) => None,
            _ => return MvValue::Zero,
        },
    };
    // Trace term: solve scale * y = x through the Cholesky factor
    // (forward L z = x, back L^T y = z, column by column); tr(V^-1 X) is
    // the diagonal sum of y.
    let mut z: alloc::vec::Vec<ExactNum> = alloc::vec::Vec::with_capacity(n * n);
    for _ in 0..n * n {
        z.push(zero_at(pw));
    }
    for i in 0..n {
        for j in 0..n {
            let mut acc = ExactNum::add_ref_body(&x[i * n + j], &zero_at(pw), pw, none);
            for k in 0..i {
                let term = ExactNum::mul_ref_body(&l[i * n + k], &z[k * n + j], pw, none);
                acc = acc.sub_body(&term, pw, none);
            }
            z[i * n + j] = acc.div_body(&l[i * n + i], pw, none);
        }
    }
    let mut y: alloc::vec::Vec<ExactNum> = alloc::vec::Vec::with_capacity(n * n);
    for _ in 0..n * n {
        y.push(zero_at(pw));
    }
    for i in (0..n).rev() {
        for j in 0..n {
            let mut acc = ExactNum::add_ref_body(&z[i * n + j], &zero_at(pw), pw, none);
            for k in i + 1..n {
                let term = ExactNum::mul_ref_body(&l[k * n + i], &y[k * n + j], pw, none);
                acc = acc.sub_body(&term, pw, none);
            }
            y[i * n + j] = acc.div_body(&l[i * n + i], pw, none);
        }
    }
    let mut trace = zero_at(pw);
    for i in 0..n {
        trace = trace.add_body(&y[i * n + i], pw, none);
    }
    let nu_half = ExactNum::div_ref_body(nu, &two, pw, none);
    let mut acc = zero_at(pw);
    if let Some(log_det) = log_det_x {
        let expo = ExactNum::sub_ref_body(nu, &n_val, pw, none)
            .sub_body(&one, pw, none)
            .div_body(&two, pw, none);
        acc = acc.add_body(&ExactNum::mul_ref_body(&expo, &log_det, pw, none), pw, none);
    }
    acc = acc.sub_body(&trace.div_body(&two, pw, none), pw, none);
    let nu_n_half = ExactNum::mul_ref_body(nu, &n_val, pw, none).div_body(&two, pw, none);
    let ln_two = two.ln_body(pw, none, cc);
    acc = acc.sub_body(
        &ExactNum::mul_ref_body(&nu_n_half, &ln_two, pw, none),
        pw,
        none,
    );
    let mut log_det_scale_half = zero_at(pw);
    for i in 0..n {
        log_det_scale_half =
            log_det_scale_half.add_body(&l[i * n + i].ln_body(pw, none, cc), pw, none);
    }
    let log_det_scale = ExactNum::mul_ref_body(&two, &log_det_scale_half, pw, none);
    acc = acc.sub_body(
        &ExactNum::mul_ref_body(&nu_half, &log_det_scale, pw, none),
        pw,
        none,
    );
    let four = ExactNum::from_u8_body(4, pw);
    let pi_coeff = ExactNum::mul_ref_body(&n_val, &nm1, pw, none).div_body(&four, pw, none);
    let ln_pi = cc.pi_body(pw, none).ln_body(pw, none, cc);
    acc = acc.sub_body(
        &ExactNum::mul_ref_body(&pi_coeff, &ln_pi, pw, none),
        pw,
        none,
    );
    for j in 0..n {
        let shift = ExactNum::from_word_body(j as crate::defs::Word, pw).div_body(&two, pw, none);
        let arg = ExactNum::sub_ref_body(&nu_half, &shift, pw, none);
        acc = acc.sub_body(&arg.ln_gamma_body(pw, none, cc), pw, none);
    }
    MvValue::Finite(acc, pw)
}

/// Working width of the inverse-special quantile kernels (E2): the forward leaves are
/// correctly rounded, and the Newton iteration below is run until its step is far under
/// the output grid, so `p + 128` is the stated bound (not a correct-rounding claim).
fn quantile_work_p(p: usize) -> usize {
    p.saturating_add(128)
}

/// Whether `CDF(k)` reaches `q`, decided at width `pw`. A decision closer than
/// `2^-(pw - 32)` is re-evaluated at `pw + 256` and accepted within
/// `2^-(pw + 224)` there, so an exact boundary `q = CDF(k)` (geometric `q = 1/2`,
/// binomial `q = 3/4`, ...) answers `k` even when the `pw`-width CDF rounds a hair
/// below `q`; a true gap under that second tolerance is below the decision width.
fn discrete_cdf_reaches<F>(
    q: &ExactNum,
    k: &ExactNum,
    pw: usize,
    cc: &mut Consts,
    cdf: &mut F,
) -> bool
where
    F: FnMut(&ExactNum, usize, &mut Consts) -> ExactNum,
{
    let none = RoundingMode::None;
    let value = cdf(k, pw, cc);
    if matches!(value.compare(q), Some(c) if c >= 0) {
        return true;
    }
    let gap = ExactNum::sub_ref_body(q, &value, pw, none);
    let tol = one_at(pw).ldexp_body(-(pw as i64 - 32), pw, none);
    if matches!(gap.compare(&tol), Some(c) if c > 0) {
        return false;
    }
    let pw2 = pw.saturating_add(256);
    let value2 = cdf(k, pw2, cc);
    let gap2 = ExactNum::sub_ref_body(q, &value2, pw2, none);
    let tol2 = one_at(pw2).ldexp_body(-(pw2 as i64 - 32), pw2, none);
    matches!(gap2.compare(&tol2), Some(c) if c <= 0)
}

/// Smallest support integer `k >= lo` (and `k <= hi` when bounded) whose CDF at
/// width `pw` reaches `q` in `(0, 1)`: bracket expansion by doubling steps from the
/// mean `seed` (first step an eighth of the seed, so a large mean is bracketed in a
/// few CDF evaluations), then integer bisection. The expansion and bisection caps
/// are self-kill bounds: the bracket reaches the support ends, and bisection halves
/// the bracket, long before either cap; a midpoint that stops moving at width `pw`
/// (bracket under the `pw` grid) also stops the bisection at the bracket top.
fn discrete_quantile_search<F>(
    q: &ExactNum,
    lo: ExactNum,
    hi: Option<ExactNum>,
    seed: ExactNum,
    pw: usize,
    cc: &mut Consts,
    mut cdf: F,
) -> ExactNum
where
    F: FnMut(&ExactNum, usize, &mut Consts) -> ExactNum,
{
    let none = RoundingMode::None;
    let zero = zero_at(pw);
    let one = one_at(pw);
    let mut seed = seed;
    if matches!(seed.compare(&lo), Some(c) if c < 0) {
        seed = ExactNum::add_ref_body(&lo, &zero, pw, none);
    }
    if let Some(top) = &hi {
        if matches!(seed.compare(top), Some(c) if c > 0) {
            seed = ExactNum::add_ref_body(top, &zero, pw, none);
        }
    }
    if discrete_cdf_reaches(q, &lo, pw, cc, &mut cdf) {
        return lo;
    }
    let eight = ExactNum::from_u8_body(8, pw);
    let mut step = ExactNum::div_ref_body(&seed, &eight, pw, none)
        .floor_ref()
        .add_body(&one, pw, none);
    let (mut a, mut b);
    if discrete_cdf_reaches(q, &seed, pw, cc, &mut cdf) {
        b = seed;
        let mut expansions = 0usize;
        loop {
            expansions += 1;
            let cand = ExactNum::sub_ref_body(&b, &step, pw, none);
            if expansions > 8192 || matches!(cand.compare(&lo), Some(c) if c <= 0) {
                a = lo;
                break;
            }
            if !discrete_cdf_reaches(q, &cand, pw, cc, &mut cdf) {
                a = cand;
                break;
            }
            b = cand;
            step = ExactNum::add_ref_body(&step, &step, pw, none);
        }
    } else {
        a = seed;
        let mut expansions = 0usize;
        loop {
            expansions += 1;
            let cand = ExactNum::add_ref_body(&a, &step, pw, none);
            if let Some(top) = &hi {
                if matches!(cand.compare(top), Some(c) if c >= 0) {
                    b = ExactNum::add_ref_body(top, &zero, pw, none);
                    break;
                }
            }
            if expansions > 8192 || discrete_cdf_reaches(q, &cand, pw, cc, &mut cdf) {
                b = cand;
                break;
            }
            a = cand;
            step = ExactNum::add_ref_body(&step, &step, pw, none);
        }
    }
    let two = ExactNum::from_u8_body(2, pw);
    let mut halvings = 0usize;
    loop {
        halvings += 1;
        let width = ExactNum::sub_ref_body(&b, &a, pw, none);
        if halvings > 100000 || width.compare(&one) != Some(1) {
            break;
        }
        let mid = ExactNum::add_ref_body(&a, &b, pw, none)
            .div_body(&two, pw, none)
            .floor_ref();
        if matches!(mid.compare(&a), Some(c) if c <= 0)
            || matches!(mid.compare(&b), Some(c) if c >= 0)
        {
            break;
        }
        if discrete_cdf_reaches(q, &mid, pw, cc, &mut cdf) {
            b = mid;
        } else {
            a = mid;
        }
    }
    b
}

/// The smaller tail of a quantile probability `q` in `(0, 1)` at width `pw`, with the
/// side it came from: `(q, false)` at or below the median, `(1 - q, true)` above it.
/// Every E2 kernel solves for its small tail directly, so neither tail cancels.
fn tail_split(q: &ExactNum, pw: usize) -> (ExactNum, bool) {
    let none = RoundingMode::None;
    let two_q = ExactNum::from_u8_body(2, pw).mul_body(q, pw, none);
    if two_q.compare(&one_at(pw)) == Some(1) {
        (ExactNum::sub_ref_body(&one_at(pw), q, pw, none), true)
    } else {
        (ExactNum::add_ref_body(q, &zero_at(pw), pw, none), false)
    }
}

/// A Newton step (or bracket width) beneath the working grid: at most
/// `2^-(pw - 64)` absolutely, and that much relative to `x` when `|x| < 1`.
fn step_small(step: &ExactNum, x: &ExactNum, pw: usize) -> bool {
    if step.is_zero() {
        return true;
    }
    let (Some(es), Some(ex)) = (step.exponent(), x.exponent()) else {
        return false;
    };
    let cap = i128::try_from(pw).unwrap_or(i128::MAX);
    i128::from(es) <= i128::from(ex.min(0)) - cap + 64
}

/// Safeguarded Newton on a monotone log-tail residual: `fdf(x)` returns
/// `(ln tail(x) - ln r, derivative)`. The bracket is expanded from `x0` by doubling
/// `expand_step` on whichever side is missing, a Newton candidate outside the bracket
/// (or a non-finite derivative) falls back to bisection, and the iteration stops when
/// the Newton step or the bracket width is beneath the working grid. The cap is a
/// self-kill bound: Newton converges quadratically long before it, and bisection alone
/// reaches the grid within `pw` halvings of any bracket the expansion can produce.
fn solve_tail<F>(
    x0: ExactNum,
    bracket: (Option<ExactNum>, Option<ExactNum>),
    expand_step: ExactNum,
    increasing: bool,
    pw: usize,
    cc: &mut Consts,
    mut fdf: F,
) -> ExactNum
where
    F: FnMut(&ExactNum, &mut Consts) -> (ExactNum, ExactNum),
{
    let none = RoundingMode::None;
    let zero = zero_at(pw);
    let two = ExactNum::from_u8_body(2, pw);
    let (mut lo, mut hi) = bracket;
    let mut x = x0;
    let (mut f, mut df) = fdf(&x, cc);
    if f.is_zero() || f.is_nan() {
        return x;
    }
    let mut root_above = f.is_negative() == increasing;
    if root_above {
        if lo.is_none() {
            lo = Some(ExactNum::add_ref_body(&x, &zero, pw, none));
        }
    } else if hi.is_none() {
        hi = Some(ExactNum::add_ref_body(&x, &zero, pw, none));
    }
    let mut delta = expand_step;
    let mut expansions = 0usize;
    while lo.is_none() || hi.is_none() {
        expansions += 1;
        if expansions > 256 {
            return x;
        }
        let cand = if root_above {
            ExactNum::add_ref_body(&x, &delta, pw, none)
        } else {
            ExactNum::sub_ref_body(&x, &delta, pw, none)
        };
        let (fc, dfc) = fdf(&cand, cc);
        if fc.is_zero() || fc.is_nan() {
            return cand;
        }
        root_above = fc.is_negative() == increasing;
        if root_above {
            lo = Some(ExactNum::add_ref_body(&cand, &zero, pw, none));
        } else {
            hi = Some(ExactNum::add_ref_body(&cand, &zero, pw, none));
        }
        x = cand;
        f = fc;
        df = dfc;
        delta = ExactNum::add_ref_body(&delta, &delta, pw, none);
    }
    let (mut lo, mut hi) = match (lo, hi) {
        (Some(l), Some(h)) => (l, h),
        _ => return x,
    };
    let max_iter = pw.saturating_add(128).min(8192);
    for _ in 0..max_iter {
        if f.is_zero() {
            return x;
        }
        let mut cand = None;
        if !df.is_zero() && !df.is_nan() && !df.is_inf() {
            let step = ExactNum::div_ref_body(&f, &df, pw, none);
            if step_small(&step, &x, pw) {
                return x;
            }
            cand = Some(ExactNum::sub_ref_body(&x, &step, pw, none));
        }
        let cand = match cand {
            Some(c) if c.compare(&lo) == Some(1) && c.compare(&hi) == Some(-1) => c,
            _ => ExactNum::div_ref_body(&lo, &two, pw, none).add_body(
                &ExactNum::div_ref_body(&hi, &two, pw, none),
                pw,
                none,
            ),
        };
        if cand.compare(&x) == Some(0)
            || cand.compare(&lo) == Some(0)
            || cand.compare(&hi) == Some(0)
        {
            return cand;
        }
        let (fc, dfc) = fdf(&cand, cc);
        if fc.is_zero() || fc.is_nan() {
            return cand;
        }
        root_above = fc.is_negative() == increasing;
        if root_above {
            lo = ExactNum::add_ref_body(&cand, &zero, pw, none);
        } else {
            hi = ExactNum::add_ref_body(&cand, &zero, pw, none);
        }
        x = cand;
        f = fc;
        df = dfc;
        let width = ExactNum::sub_ref_body(&hi, &lo, pw, none);
        if step_small(&width, &x, pw) {
            return ExactNum::div_ref_body(&lo, &two, pw, none).add_body(
                &ExactNum::div_ref_body(&hi, &two, pw, none),
                pw,
                none,
            );
        }
    }
    x
}

/// Inverse erfc tail (E2 substrate, crate-private): the `w >= 0` with
/// `erfc(w) = 2r` for a small tail `r` in `(0, 1/2]`, at working width `pw`.
/// Newton on `ln erfc(w) - ln(2r)`; the derivative factor
/// `(2/sqrt(pi)) exp(-w^2 - ln erfc(w))` is formed in the log domain so the far
/// tail does not underflow. The bracket is `[0, sqrt(-ln(2r)) + 1]`: past the top
/// end `erfc(w) < exp(-w^2)/(w sqrt(pi)) < 2r`.
pub(crate) fn erfc_inv_tail(r: &ExactNum, pw: usize, cc: &mut Consts) -> ExactNum {
    let none = RoundingMode::None;
    let two = ExactNum::from_u8_body(2, pw);
    let ln_two_r = ExactNum::mul_ref_body(&two, r, pw, none).ln_body(pw, none, cc);
    let big_l = ln_two_r.neg_ref();
    if big_l.is_zero() || below_zero(&big_l) {
        return zero_at(pw);
    }
    let pi = cc.pi_body(pw, none);
    let sqrt_pi = pi.sqrt_body(pw, none);
    let x0 = if big_l.compare(&two) == Some(-1) {
        let one_minus = ExactNum::sub_ref_body(
            &one_at(pw),
            &ExactNum::mul_ref_body(&two, r, pw, none),
            pw,
            none,
        );
        ExactNum::mul_ref_body(&one_minus, &sqrt_pi, pw, none).div_body(&two, pw, none)
    } else {
        let half_ln_pi = pi.ln_body(pw, none, cc).div_body(&two, pw, none);
        let mut w = big_l.sqrt_body(pw, none);
        for _ in 0..3 {
            let inside = ExactNum::sub_ref_body(&big_l, &half_ln_pi, pw, none).sub_body(
                &w.ln_body(pw, none, cc),
                pw,
                none,
            );
            if inside.is_zero() || below_zero(&inside) {
                break;
            }
            w = inside.sqrt_body(pw, none);
        }
        w
    };
    let hi = big_l.sqrt_body(pw, none).add_body(&one_at(pw), pw, none);
    let two_over_sqrt_pi = ExactNum::div_ref_body(&two, &sqrt_pi, pw, none);
    solve_tail(
        x0,
        (Some(zero_at(pw)), Some(hi)),
        one_at(pw),
        false,
        pw,
        cc,
        |w, cc| {
            let ln_erfc = w.erfc_body(pw, none, cc).ln_body(pw, none, cc);
            let f = ExactNum::sub_ref_body(&ln_erfc, &ln_two_r, pw, none);
            let s = w.sqr_body(pw, none).neg().sub_body(&ln_erfc, pw, none);
            let h = ExactNum::mul_ref_body(&two_over_sqrt_pi, &s.exp_body(pw, none, cc), pw, none);
            (f, h.neg())
        },
    )
}

/// Inverse regularized gamma tail (E2 substrate, crate-private): `ln x` for the
/// `x > 0` with `P(a, x) = r` (`upper` false) or `Q(a, x) = r` (`upper` true),
/// `a > 0`, small tail `r` in `(0, 1/2]`, at working width `pw`. Newton in
/// `y = ln x` on the log tail; the tail itself is the lower `gammainc` below
/// `a + 1` and the upper `gammainc_upper` above it, complemented through
/// `log1p` on the side where the wanted tail is the large one. The derivative
/// magnitude `exp(a*y - x - ln_gamma(a) - ln tail)` is the log-domain form of
/// `x * pdf / tail`. Initial guess: Wilson-Hilferty for `a >= 1`, the small-`x`
/// form `(ln r + ln a + ln_gamma(a))/a` below it on the lower side.
pub(crate) fn gamma_inv_log(
    a: &ExactNum,
    r: &ExactNum,
    upper: bool,
    pw: usize,
    cc: &mut Consts,
) -> ExactNum {
    let none = RoundingMode::None;
    let one = one_at(pw);
    let two = ExactNum::from_u8_body(2, pw);
    let ln_gamma_a = a.ln_gamma_body(pw, none, cc);
    let ln_r = r.ln_body(pw, none, cc);
    let ln_a = a.ln_body(pw, none, cc);
    let small_y = ExactNum::add_ref_body(&ln_r, &ln_a, pw, none)
        .add_body(&ln_gamma_a, pw, none)
        .div_body(a, pw, none);
    let w = erfc_inv_tail(r, pw, cc);
    let z = two.sqrt_body(pw, none).mul_body(&w, pw, none);
    let sqrt_a = a.sqrt_body(pw, none);
    let y0 = if a.compare(&one) != Some(-1) {
        let nine_a = ExactNum::from_u8_body(9, pw).mul_body(a, pw, none);
        let term = ExactNum::div_ref_body(&one, &nine_a, pw, none);
        let zterm = z.div_body(
            &ExactNum::from_u8_body(3, pw).mul_body(&sqrt_a, pw, none),
            pw,
            none,
        );
        let base = if upper {
            ExactNum::sub_ref_body(&one, &term, pw, none).add_body(&zterm, pw, none)
        } else {
            ExactNum::sub_ref_body(&one, &term, pw, none).sub_body(&zterm, pw, none)
        };
        if finite_pos(&base) {
            ExactNum::add_ref_body(
                &ln_a,
                &ExactNum::from_u8_body(3, pw).mul_body(&base.ln_body(pw, none, cc), pw, none),
                pw,
                none,
            )
        } else if upper {
            ExactNum::add_ref_body(&ln_a, &zero_at(pw), pw, none)
        } else {
            small_y
        }
    } else if upper {
        let cand =
            ExactNum::add_ref_body(a, &ExactNum::mul_ref_body(&sqrt_a, &z, pw, none), pw, none);
        let half_a = ExactNum::div_ref_body(a, &two, pw, none);
        if cand.compare(&half_a) == Some(1) {
            cand.ln_body(pw, none, cc)
        } else {
            half_a.ln_body(pw, none, cc)
        }
    } else {
        small_y
    };
    let y0 = if y0.is_nan() || y0.is_inf() {
        ExactNum::add_ref_body(&ln_a, &zero_at(pw), pw, none)
    } else {
        y0
    };
    let sixtyfourth = ExactNum::div_ref_body(&one, &ExactNum::from_u8_body(64, pw), pw, none);
    let raw_step = ExactNum::div_ref_body(&two, &sqrt_a, pw, none);
    let step = if raw_step.compare(&one) == Some(1) {
        one_at(pw)
    } else if raw_step.compare(&sixtyfourth) == Some(-1) {
        sixtyfourth
    } else {
        raw_step
    };
    let a_plus_one = one.add_body(a, pw, none);
    solve_tail(y0, (None, None), step, !upper, pw, cc, |y, cc| {
        let x = y.exp_body(pw, none, cc);
        let below = x.compare(&a_plus_one) == Some(-1);
        let ln_tail = if upper == below {
            let ln_comp = if upper {
                a.gammainc_body(&x, pw, none, cc)
                    .ln_body(pw, none, cc)
                    .sub_body(&ln_gamma_a, pw, none)
            } else {
                a.gammainc_upper_body(&x, pw, none, cc)
                    .ln_body(pw, none, cc)
                    .sub_body(&ln_gamma_a, pw, none)
            };
            ln_comp
                .exp_body(pw, none, cc)
                .neg()
                .log1p_body(pw, none, cc)
        } else if upper {
            a.gammainc_upper_body(&x, pw, none, cc)
                .ln_body(pw, none, cc)
                .sub_body(&ln_gamma_a, pw, none)
        } else {
            a.gammainc_body(&x, pw, none, cc)
                .ln_body(pw, none, cc)
                .sub_body(&ln_gamma_a, pw, none)
        };
        let f = ExactNum::sub_ref_body(&ln_tail, &ln_r, pw, none);
        let ln_deriv = ExactNum::mul_ref_body(a, y, pw, none)
            .sub_body(&x, pw, none)
            .sub_body(&ln_gamma_a, pw, none)
            .sub_body(&ln_tail, pw, none);
        let d = ln_deriv.exp_body(pw, none, cc);
        (f, if upper { d.neg() } else { d })
    })
}

/// Inverse regularized beta tail (E2 substrate, crate-private): the logit
/// `y = ln(x/(1-x))` of the `x` in `(0, 1)` with `I_x(a, b) = r` (`upper`
/// false) or `I_{1-x}(b, a) = r` (`upper` true), `a, b > 0`, small tail `r`
/// in `(0, 1/2]`, at working width `pw`. Newton in `y` on the log tail, with
/// `x`, `1 - x`, `ln x` and `ln(1 - x)` all formed from the smaller exponential
/// so neither end cancels; the derivative magnitude
/// `exp(a*ln x + b*ln(1-x) - ln B(a,b) - ln tail)` is the log-domain form of
/// `x(1-x) * pdf / tail`. Initial guess: the logit mean `ln(a/b)` shifted by
/// the normal tail deviate times `sqrt(1/a + 1/b)`.
pub(crate) fn beta_inv_logit(
    a: &ExactNum,
    b: &ExactNum,
    r: &ExactNum,
    upper: bool,
    pw: usize,
    cc: &mut Consts,
) -> ExactNum {
    let none = RoundingMode::None;
    let one = one_at(pw);
    let two = ExactNum::from_u8_body(2, pw);
    let ln_gamma_ab = ExactNum::add_ref_body(a, b, pw, none).ln_gamma_body(pw, none, cc);
    let ln_beta = ExactNum::add_ref_body(
        &a.ln_gamma_body(pw, none, cc),
        &b.ln_gamma_body(pw, none, cc),
        pw,
        none,
    )
    .sub_body(&ln_gamma_ab, pw, none);
    let ln_r = r.ln_body(pw, none, cc);
    let sd = ExactNum::div_ref_body(&one, a, pw, none)
        .add_body(&ExactNum::div_ref_body(&one, b, pw, none), pw, none)
        .sqrt_body(pw, none);
    let w = erfc_inv_tail(r, pw, cc);
    let z = two.sqrt_body(pw, none).mul_body(&w, pw, none);
    let center =
        ExactNum::sub_ref_body(&a.ln_body(pw, none, cc), &b.ln_body(pw, none, cc), pw, none);
    let offset = ExactNum::mul_ref_body(&z, &sd, pw, none);
    let y0 = if upper {
        ExactNum::add_ref_body(&center, &offset, pw, none)
    } else {
        ExactNum::sub_ref_body(&center, &offset, pw, none)
    };
    let y0 = if y0.is_nan() || y0.is_inf() {
        ExactNum::add_ref_body(&center, &zero_at(pw), pw, none)
    } else {
        y0
    };
    let sixtyfourth = ExactNum::div_ref_body(&one, &ExactNum::from_u8_body(64, pw), pw, none);
    let step = if sd.compare(&two) == Some(1) {
        ExactNum::from_u8_body(2, pw)
    } else if sd.compare(&sixtyfourth) == Some(-1) {
        sixtyfourth
    } else {
        sd
    };
    solve_tail(y0, (None, None), step, !upper, pw, cc, |y, cc| {
        let (x, omx, ln_x, ln_omx) = if below_zero(y) {
            let e = y.exp_body(pw, none, cc);
            let den = one_at(pw).add_body(&e, pw, none);
            let log_den = e.log1p_body(pw, none, cc);
            (
                ExactNum::div_ref_body(&e, &den, pw, none),
                one_at(pw).div_body(&den, pw, none),
                ExactNum::sub_ref_body(y, &log_den, pw, none),
                log_den.neg(),
            )
        } else {
            let e = y.neg_ref().exp_body(pw, none, cc);
            let den = one_at(pw).add_body(&e, pw, none);
            let log_den = e.log1p_body(pw, none, cc);
            (
                one_at(pw).div_body(&den, pw, none),
                ExactNum::div_ref_body(&e, &den, pw, none),
                log_den.neg_ref(),
                ExactNum::sub_ref_body(&y.neg_ref(), &log_den, pw, none),
            )
        };
        let ln_tail = if upper {
            b.betainc_body(a, &omx, pw, none, cc).ln_body(pw, none, cc)
        } else {
            a.betainc_body(b, &x, pw, none, cc).ln_body(pw, none, cc)
        };
        let f = ExactNum::sub_ref_body(&ln_tail, &ln_r, pw, none);
        let ln_deriv = ExactNum::mul_ref_body(a, &ln_x, pw, none)
            .add_body(&ExactNum::mul_ref_body(b, &ln_omx, pw, none), pw, none)
            .sub_body(&ln_beta, pw, none)
            .sub_body(&ln_tail, pw, none);
        let d = ln_deriv.exp_body(pw, none, cc);
        (f, if upper { d.neg() } else { d })
    })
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
            .is_zero());
        Ok(())
    }
    /// Jeff 2026-12-27: true 0/1 outside support for the eight present kernels; invalid
    /// parameters and NaN inputs stay NaN, and parameter validation wins over support.
    #[test]
    fn dist_domain_contract_present_kernels() -> Result<(), crate::Error> {
        let p = 128;
        let rm = RoundingMode::ToEven;
        let mut cc = Consts::new()?;
        let zero = ExactNum::from_u8(0, p);
        let one = ExactNum::from_u8(1, p);
        let two = ExactNum::from_u8(2, p);
        let three = ExactNum::from_u8(3, p);
        let m1 = ExactNum::from_i8(-1, p);
        let half = ExactNum::div_ref(&one, &two, p, rm);
        let is_one = |v: &ExactNum| v.compare(&one) == Some(0);

        // Full-support kernels: the ends of the line are the true 0 / 1.
        assert!(crate::INF_NEG
            .normal_pdf(&zero, &one, p, rm, &mut cc)
            .is_zero());
        assert!(crate::INF_POS
            .normal_pdf(&zero, &one, p, rm, &mut cc)
            .is_zero());
        assert!(crate::INF_NEG
            .normal_cdf(&zero, &one, p, rm, &mut cc)
            .is_zero());
        assert!(is_one(
            &crate::INF_POS.normal_cdf(&zero, &one, p, rm, &mut cc)
        ));
        assert!(crate::INF_NEG
            .student_t_pdf(&three, p, rm, &mut cc)
            .is_zero());
        assert!(crate::INF_POS
            .student_t_pdf(&three, p, rm, &mut cc)
            .is_zero());

        // Bounded-support densities and the chi-squared CDF.
        assert!(m1.gamma_pdf(&one, &one, p, rm, &mut cc).is_zero());
        assert!(crate::INF_POS
            .gamma_pdf(&one, &one, p, rm, &mut cc)
            .is_zero());
        assert!(m1.beta_pdf(&two, &two, p, rm, &mut cc).is_zero());
        assert!(two.beta_pdf(&two, &two, p, rm, &mut cc).is_zero());
        assert!(m1.chi_squared_cdf(&two, p, rm, &mut cc).is_zero());
        assert!(is_one(
            &crate::INF_POS.chi_squared_cdf(&two, p, rm, &mut cc)
        ));

        // Discrete PMFs: off-support k is 0, including non-integers and +inf.
        assert!(m1.poisson_pmf(&one, p, rm, &mut cc).is_zero());
        assert!(half.poisson_pmf(&one, p, rm, &mut cc).is_zero());
        assert!(crate::INF_POS.poisson_pmf(&one, p, rm, &mut cc).is_zero());
        assert!(m1.binomial_pmf(&two, &half, p, rm, &mut cc).is_zero());
        assert!(three.binomial_pmf(&two, &half, p, rm, &mut cc).is_zero());
        assert!(half.binomial_pmf(&two, &half, p, rm, &mut cc).is_zero());

        // Invalid parameters stay NaN, even with x outside the support.
        assert!(m1.gamma_pdf(&m1, &one, p, rm, &mut cc).is_nan());
        assert!(one.gamma_pdf(&zero, &one, p, rm, &mut cc).is_nan());
        assert!(m1.beta_pdf(&zero, &one, p, rm, &mut cc).is_nan());
        assert!(m1.chi_squared_cdf(&zero, p, rm, &mut cc).is_nan());
        assert!(one.student_t_pdf(&zero, p, rm, &mut cc).is_nan());
        assert!(one.normal_pdf(&zero, &zero, p, rm, &mut cc).is_nan());
        assert!(one.normal_cdf(&zero, &m1, p, rm, &mut cc).is_nan());
        assert!(m1.poisson_pmf(&m1, p, rm, &mut cc).is_nan());
        assert!(one.poisson_pmf(&crate::INF_POS, p, rm, &mut cc).is_nan());
        assert!(three.binomial_pmf(&half, &half, p, rm, &mut cc).is_nan());
        assert!(one.binomial_pmf(&two, &two, p, rm, &mut cc).is_nan());

        // NaN input stays NaN.
        assert!(NAN.gamma_pdf(&one, &one, p, rm, &mut cc).is_nan());
        assert!(NAN.chi_squared_cdf(&two, p, rm, &mut cc).is_nan());
        assert!(NAN.poisson_pmf(&one, p, rm, &mut cc).is_nan());
        Ok(())
    }
    /// Jeff 2026-01-01: multivariate contract -- asymmetric / singular covariance
    /// and invalid parameters are NaN (parameter validation first), outside the
    /// support the density is the true 0 and the log density -inf, Dirichlet
    /// support is the exact simplex.
    #[test]
    fn dist_multivariate_contract() -> Result<(), crate::Error> {
        let p = 128;
        let rm = RoundingMode::ToEven;
        let mut cc = Consts::new()?;
        let z = || ExactNum::from_u8(0, p);
        let o = || ExactNum::from_u8(1, p);
        let t = || ExactNum::from_u8(2, p);
        let h = || ExactNum::div_ref(&o(), &t(), p, rm);
        let q = || ExactNum::div_ref(&o(), &ExactNum::from_u8(4, p), p, rm);
        let mvn = |x: &[ExactNum], mean: &[ExactNum], cov: &[ExactNum], cc: &mut Consts| {
            ExactNum::multivariate_normal_pdf(x, mean, cov, p, rm, cc)
        };
        let mvn_log = |x: &[ExactNum], mean: &[ExactNum], cov: &[ExactNum], cc: &mut Consts| {
            ExactNum::multivariate_normal_log_pdf(x, mean, cov, p, rm, cc)
        };
        let dir = |x: &[ExactNum], alpha: &[ExactNum], cc: &mut Consts| {
            ExactNum::dirichlet_pdf(x, alpha, p, rm, cc)
        };
        let dir_log = |x: &[ExactNum], alpha: &[ExactNum], cc: &mut Consts| {
            ExactNum::dirichlet_log_pdf(x, alpha, p, rm, cc)
        };
        let origin = || [z(), z()];
        let ident = || [o(), z(), z(), o()];
        // Identity covariance at the mean is 1/(2*pi); log form is -ln(2*pi).
        let two_pi = t().mul(&cc.pi(p, rm), p, rm);
        let want = two_pi.reciprocal(p, rm);
        assert!(near(
            &mvn(&origin(), &origin(), &ident(), &mut cc),
            &want,
            p,
            100
        ));
        let want_log = two_pi.ln(p, rm, &mut cc).neg();
        assert!(near(
            &mvn_log(&origin(), &origin(), &ident(), &mut cc),
            &want_log,
            p,
            100
        ));
        // Diagonal covariance factors as a product of univariate densities.
        let diag = [ExactNum::from_u8(4, p), z(), z(), q()];
        let prod = o().normal_pdf(&z(), &t(), p, rm, &mut cc).mul(
            &h().normal_pdf(&z(), &h(), p, rm, &mut cc),
            p,
            rm,
        );
        assert!(near(
            &mvn(&[o(), h()], &origin(), &diag, &mut cc),
            &prod,
            p,
            100
        ));
        // Invalid parameters are NaN: asymmetric, singular, indefinite, shape,
        // n = 1, non-finite mean/cov, NaN input.
        assert!(mvn(&origin(), &origin(), &[o(), h(), q(), o()], &mut cc).is_nan());
        let singular = || [o(), o(), o(), o()];
        assert!(mvn(&origin(), &origin(), &singular(), &mut cc).is_nan());
        assert!(mvn_log(&origin(), &origin(), &[t(), o(), o(), h()], &mut cc).is_nan());
        assert!(mvn(&origin(), &origin(), &[o(), t(), t(), o()], &mut cc).is_nan());
        assert!(mvn(&origin(), &origin(), &ident()[..3], &mut cc).is_nan());
        assert!(mvn(&[z()], &[z()], &[o()], &mut cc).is_nan());
        assert!(mvn(&origin(), &[crate::INF_POS, z()], &ident(), &mut cc).is_nan());
        assert!(mvn(
            &origin(),
            &origin(),
            &[crate::INF_POS, z(), z(), o()],
            &mut cc
        )
        .is_nan());
        assert!(mvn(&[NAN, z()], &origin(), &ident(), &mut cc).is_nan());
        // Parameter validation wins over the support check; valid cov + inf x is 0 / -inf.
        assert!(mvn(&[crate::INF_POS, z()], &origin(), &singular(), &mut cc).is_nan());
        assert!(mvn(&[crate::INF_POS, z()], &origin(), &ident(), &mut cc).is_zero());
        let log_inf = mvn_log(&[crate::INF_NEG, z()], &origin(), &ident(), &mut cc);
        assert!(log_inf.is_inf() && log_inf.is_negative());
        // Dirichlet(1,1,1) is the constant 2 on the simplex; (2,2) at (1/2,1/2)
        // is the beta(2,2) density 3/2.
        let ones3 = || [o(), o(), o()];
        assert!(near(
            &dir(&[h(), q(), q()], &ones3(), &mut cc),
            &t(),
            p,
            100
        ));
        let want_log2 = t().ln(p, rm, &mut cc);
        assert!(near(
            &dir_log(&[h(), q(), q()], &ones3(), &mut cc),
            &want_log2,
            p,
            100
        ));
        let halves = || [h(), h()];
        let twos = || [t(), t()];
        let three_half = ExactNum::div_ref(&ExactNum::from_u8(3, p), &t(), p, rm);
        assert!(near(&dir(&halves(), &twos(), &mut cc), &three_half, p, 100));
        // Off the exact simplex: 0 / -inf, including a sum off 1 and a negative
        // component; invalid alpha wins over support.
        let off = || [h(), h(), q()];
        assert!(dir(&off(), &ones3(), &mut cc).is_zero());
        let off_log = dir_log(&off(), &ones3(), &mut cc);
        assert!(off_log.is_inf() && off_log.is_negative());
        assert!(dir(&[ExactNum::from_i8(-1, p), t()], &twos(), &mut cc).is_zero());
        assert!(dir(&off(), &[z(), o(), o()], &mut cc).is_nan());
        assert!(dir(&halves(), &[o(), crate::INF_POS], &mut cc).is_nan());
        assert!(dir(&[NAN, h()], &twos(), &mut cc).is_nan());
        assert!(dir(&[o()], &[o()], &mut cc).is_nan());
        assert!(dir(&halves(), &ones3(), &mut cc).is_nan());
        // Boundary: singular factor +inf, vanishing factor 0, alpha = 1 neutral.
        assert!(dir(&[z(), o()], &[h(), o()], &mut cc).is_inf());
        assert!(dir_log(&[z(), o()], &[h(), t()], &mut cc).is_inf());
        assert!(dir(&[z(), o()], &[t(), o()], &mut cc).is_zero());
        assert!(near(&dir(&[z(), o()], &[o(), o()], &mut cc), &o(), p, 100));
        Ok(())
    }
    /// Jeff 2026-01-01: Wishart contract -- scale-V parameterization, real
    /// nu > n - 1, asymmetric / singular scale is NaN (parameter validation
    /// first), outside the positive-semidefinite support the density is the
    /// true 0 and the log density -inf, and a singular x is answered by the
    /// determinant-factor limit (0 above nu = n + 1, finite at it, +inf
    /// below it).
    #[test]
    fn dist_wishart_contract() -> Result<(), crate::Error> {
        let p = 128;
        let rm = RoundingMode::ToEven;
        let mut cc = Consts::new()?;
        let z = || ExactNum::from_u8(0, p);
        let o = || ExactNum::from_u8(1, p);
        let t = || ExactNum::from_u8(2, p);
        let h = || ExactNum::div_ref(&o(), &t(), p, rm);
        let wish = |x: &[ExactNum], nu: &ExactNum, scale: &[ExactNum], cc: &mut Consts| {
            ExactNum::wishart_pdf(x, nu, scale, p, rm, cc)
        };
        let wish_log = |x: &[ExactNum], nu: &ExactNum, scale: &[ExactNum], cc: &mut Consts| {
            ExactNum::wishart_log_pdf(x, nu, scale, p, rm, cc)
        };
        let ident = || [o(), z(), z(), o()];
        let three = || ExactNum::from_u8(3, p);
        // Identity scale, nu = 3 = n + 1, x = I: Gamma_2(3/2) = pi/2, so the
        // density is exp(-1) / (2^3 * pi/2) = exp(-1) / (4 pi).
        let four_pi = ExactNum::from_u8(4, p).mul(&cc.pi(p, rm), p, rm);
        let want = ExactNum::from_i8(-1, p)
            .exp(p, rm, &mut cc)
            .div(&four_pi, p, rm);
        assert!(near(
            &wish(&ident(), &three(), &ident(), &mut cc),
            &want,
            p,
            100
        ));
        let want_log = ExactNum::sub_ref(
            &ExactNum::from_i8(-1, p),
            &four_pi.ln(p, rm, &mut cc),
            p,
            rm,
        );
        assert!(near(
            &wish_log(&ident(), &three(), &ident(), &mut cc),
            &want_log,
            p,
            100
        ));
        // Real nu strictly between n - 1 and n + 1 is a finite density on a
        // positive-definite x.
        let five_half = ExactNum::div_ref(&ExactNum::from_u8(5, p), &t(), p, rm);
        let real_nu = wish(&ident(), &five_half, &ident(), &mut cc);
        assert!(!real_nu.is_nan() && !real_nu.is_inf() && !real_nu.is_zero());
        // Singular x = [[1, 1], [1, 1]] (trace 2 against I): nu = 4 is 0 /
        // -inf, nu = 3 is the finite limit exp(-1) / (4 pi) again, nu = 5/2
        // is +inf in both forms. The zero matrix at nu = 3 is 1 / (4 pi).
        let singular = || [o(), o(), o(), o()];
        let four = || ExactNum::from_u8(4, p);
        assert!(wish(&singular(), &four(), &ident(), &mut cc).is_zero());
        let sing_log = wish_log(&singular(), &four(), &ident(), &mut cc);
        assert!(sing_log.is_inf() && sing_log.is_negative());
        assert!(near(
            &wish(&singular(), &three(), &ident(), &mut cc),
            &want,
            p,
            100
        ));
        assert!(wish(&singular(), &five_half, &ident(), &mut cc).is_inf());
        assert!(wish_log(&singular(), &five_half, &ident(), &mut cc).is_inf());
        let zero_mat = || [z(), z(), z(), z()];
        assert!(near(
            &wish(&zero_mat(), &three(), &ident(), &mut cc),
            &four_pi.reciprocal(p, rm),
            p,
            100
        ));
        // Outside the support: indefinite (including the zero-diagonal
        // [[0, 1], [1, 0]] at nu = 5/2, where a singular matrix would be
        // +inf), asymmetric, and infinite x are 0 / -inf.
        assert!(wish(&[o(), t(), t(), o()], &five_half, &ident(), &mut cc).is_zero());
        assert!(wish(&[z(), o(), o(), z()], &five_half, &ident(), &mut cc).is_zero());
        assert!(wish(&[t(), o(), z(), t()], &three(), &ident(), &mut cc).is_zero());
        assert!(wish(
            &[crate::INF_POS, z(), z(), o()],
            &three(),
            &ident(),
            &mut cc
        )
        .is_zero());
        let indef_log = wish_log(&[z(), o(), o(), z()], &five_half, &ident(), &mut cc);
        assert!(indef_log.is_inf() && indef_log.is_negative());
        // Invalid parameters are NaN: nu at or below n - 1, infinite nu,
        // asymmetric / singular / indefinite / non-finite scale, shape
        // mismatch, n = 1, NaN input.
        assert!(wish(&ident(), &o(), &ident(), &mut cc).is_nan());
        assert!(wish(&ident(), &h(), &ident(), &mut cc).is_nan());
        assert!(wish(&ident(), &crate::INF_POS, &ident(), &mut cc).is_nan());
        assert!(wish(&ident(), &three(), &[o(), h(), z(), o()], &mut cc).is_nan());
        assert!(wish(&ident(), &three(), &singular(), &mut cc).is_nan());
        assert!(wish(&ident(), &three(), &[o(), t(), t(), o()], &mut cc).is_nan());
        assert!(wish(
            &ident(),
            &three(),
            &[crate::INF_POS, z(), z(), o()],
            &mut cc
        )
        .is_nan());
        assert!(wish(&ident()[..3], &three(), &ident(), &mut cc).is_nan());
        assert!(wish(&ident(), &three(), &ident()[..3], &mut cc).is_nan());
        assert!(wish(&[o()], &three(), &[o()], &mut cc).is_nan());
        assert!(wish(&[NAN, z(), z(), o()], &three(), &ident(), &mut cc).is_nan());
        assert!(wish(&ident(), &NAN, &ident(), &mut cc).is_nan());
        // Parameter validation wins over the support check.
        assert!(wish(&[z(), o(), o(), z()], &five_half, &singular(), &mut cc).is_nan());
        assert!(wish(
            &[crate::INF_POS, z(), z(), o()],
            &three(),
            &singular(),
            &mut cc
        )
        .is_nan());
        Ok(())
    }
    fn near(a: &ExactNum, b: &ExactNum, p: usize, shift: i64) -> bool {
        let tol = ExactNum::from_u8(1, p).ldexp(-shift, p, RoundingMode::ToEven);
        ExactNum::sub_ref(a, b, p, RoundingMode::ToEven).abs_ref() < tol
    }

    #[test]
    fn gamma_cdf_and_chi_squared_pdf() -> Result<(), crate::Error> {
        let p = 256;
        let rm = RoundingMode::ToEven;
        let mut cc = Consts::new()?;
        let zero = ExactNum::from_u8(0, p);
        let one = ExactNum::from_u8(1, p);
        let two = ExactNum::from_u8(2, p);
        let m1 = ExactNum::from_i8(-1, p);
        // Gamma(1, 1) is Exp(1): CDF(2) = 1 - e^-2.
        let got = two.gamma_cdf(&one, &one, p, rm, &mut cc);
        let want = ExactNum::sub_ref(&one, &ExactNum::from_i8(-2, p).exp(p, rm, &mut cc), p, rm);
        assert!(near(&got, &want, p, 200), "gamma_cdf(2,1,1) = {got:?}");
        assert!(zero.gamma_cdf(&two, &one, p, rm, &mut cc).is_zero());
        assert!(m1.gamma_cdf(&one, &one, p, rm, &mut cc).is_zero());
        assert_eq!(
            crate::INF_POS
                .gamma_cdf(&one, &one, p, rm, &mut cc)
                .compare(&one),
            Some(0)
        );
        assert!(one.gamma_cdf(&zero, &one, p, rm, &mut cc).is_nan());
        // Chi-squared with k = 2 is Exp(rate 1/2): pdf(2) = e^-1 / 2, pdf(0) = 1/2.
        let got = two.chi_squared_pdf(&two, p, rm, &mut cc);
        let want = ExactNum::div_ref(&ExactNum::from_i8(-1, p).exp(p, rm, &mut cc), &two, p, rm);
        assert!(near(&got, &want, p, 200), "chi_squared_pdf(2,2) = {got:?}");
        let half = ExactNum::div_ref(&one, &two, p, rm);
        assert_eq!(
            zero.chi_squared_pdf(&two, p, rm, &mut cc).compare(&half),
            Some(0)
        );
        assert!(zero.chi_squared_pdf(&one, p, rm, &mut cc).is_inf());
        assert!(m1.chi_squared_pdf(&two, p, rm, &mut cc).is_zero());
        assert!(crate::INF_POS
            .chi_squared_pdf(&two, p, rm, &mut cc)
            .is_zero());
        assert!(one.chi_squared_pdf(&zero, p, rm, &mut cc).is_nan());
        Ok(())
    }
    #[test]
    fn beta_cdf_and_student_t_cdf() -> Result<(), crate::Error> {
        let p = 256;
        let rm = RoundingMode::ToEven;
        let mut cc = Consts::new()?;
        let zero = ExactNum::from_u8(0, p);
        let one = ExactNum::from_u8(1, p);
        let two = ExactNum::from_u8(2, p);
        let five = ExactNum::from_u8(5, p);
        let m1 = ExactNum::from_i8(-1, p);
        let m2 = ExactNum::from_i8(-2, p);
        let half = ExactNum::div_ref(&one, &two, p, rm);
        let three_q = ExactNum::div_ref(&ExactNum::from_u8(3, p), &ExactNum::from_u8(4, p), p, rm);
        // Beta(1, 1) is uniform on [0, 1]; Beta(2, 2) is symmetric about 1/2.
        assert!(near(
            &half.beta_cdf(&one, &one, p, rm, &mut cc),
            &half,
            p,
            200
        ));
        assert!(near(
            &half.beta_cdf(&two, &two, p, rm, &mut cc),
            &half,
            p,
            200
        ));
        assert!(zero.beta_cdf(&two, &two, p, rm, &mut cc).is_zero());
        assert_eq!(
            one.beta_cdf(&two, &two, p, rm, &mut cc).compare(&one),
            Some(0)
        );
        assert!(m1.beta_cdf(&two, &two, p, rm, &mut cc).is_zero());
        assert_eq!(
            two.beta_cdf(&two, &two, p, rm, &mut cc).compare(&one),
            Some(0)
        );
        assert!(half.beta_cdf(&zero, &one, p, rm, &mut cc).is_nan());
        // Student-t: F(0) = 1/2; nu = 1 is Cauchy, F(1) = 3/4; symmetry F(-x) + F(x) = 1.
        assert_eq!(
            zero.student_t_cdf(&five, p, rm, &mut cc).compare(&half),
            Some(0)
        );
        assert!(near(
            &one.student_t_cdf(&one, p, rm, &mut cc),
            &three_q,
            p,
            200
        ));
        let lo = m2.student_t_cdf(&five, p, rm, &mut cc);
        let hi = two.student_t_cdf(&five, p, rm, &mut cc);
        assert!(near(&lo.add(&hi, p, rm), &one, p, 200));
        assert!(crate::INF_NEG
            .student_t_cdf(&five, p, rm, &mut cc)
            .is_zero());
        assert_eq!(
            crate::INF_POS
                .student_t_cdf(&five, p, rm, &mut cc)
                .compare(&one),
            Some(0)
        );
        assert!(one.student_t_cdf(&zero, p, rm, &mut cc).is_nan());
        Ok(())
    }
    #[test]
    fn poisson_cdf_and_binomial_cdf() -> Result<(), crate::Error> {
        let p = 256;
        let rm = RoundingMode::ToEven;
        let mut cc = Consts::new()?;
        let zero = ExactNum::from_u8(0, p);
        let one = ExactNum::from_u8(1, p);
        let two = ExactNum::from_u8(2, p);
        let three = ExactNum::from_u8(3, p);
        let four = ExactNum::from_u8(4, p);
        let m1 = ExactNum::from_i8(-1, p);
        let half = ExactNum::div_ref(&one, &two, p, rm);
        let five_half = ExactNum::div_ref(&ExactNum::from_u8(5, p), &two, p, rm);
        let three_q = ExactNum::div_ref(&three, &four, p, rm);
        // Poisson(1): F(0) = e^-1; F is a step function, F(5/2) = F(2) exactly.
        let em1 = ExactNum::from_i8(-1, p).exp(p, rm, &mut cc);
        assert!(near(&zero.poisson_cdf(&one, p, rm, &mut cc), &em1, p, 200));
        assert_eq!(
            five_half
                .poisson_cdf(&one, p, rm, &mut cc)
                .compare(&two.poisson_cdf(&one, p, rm, &mut cc)),
            Some(0)
        );
        assert!(m1.poisson_cdf(&one, p, rm, &mut cc).is_zero());
        assert_eq!(
            crate::INF_POS
                .poisson_cdf(&one, p, rm, &mut cc)
                .compare(&one),
            Some(0)
        );
        assert_eq!(
            zero.poisson_cdf(&zero, p, rm, &mut cc).compare(&one),
            Some(0)
        );
        assert!(m1.poisson_cdf(&zero, p, rm, &mut cc).is_zero());
        assert!(one.poisson_cdf(&m1, p, rm, &mut cc).is_nan());
        // Binomial(2, 1/2): F(1) = 3/4; step function; degenerate prob ends.
        assert!(near(
            &one.binomial_cdf(&two, &half, p, rm, &mut cc),
            &three_q,
            p,
            200
        ));
        assert_eq!(
            five_half
                .binomial_cdf(&four, &half, p, rm, &mut cc)
                .compare(&two.binomial_cdf(&four, &half, p, rm, &mut cc)),
            Some(0)
        );
        assert!(m1.binomial_cdf(&four, &half, p, rm, &mut cc).is_zero());
        assert_eq!(
            four.binomial_cdf(&four, &half, p, rm, &mut cc)
                .compare(&one),
            Some(0)
        );
        assert!(three.binomial_cdf(&four, &one, p, rm, &mut cc).is_zero());
        assert_eq!(
            zero.binomial_cdf(&four, &zero, p, rm, &mut cc)
                .compare(&one),
            Some(0)
        );
        assert!(one.binomial_cdf(&two, &two, p, rm, &mut cc).is_nan());
        assert!(one.binomial_cdf(&half, &half, p, rm, &mut cc).is_nan());
        Ok(())
    }
    #[test]
    fn exponential_and_uniform() -> Result<(), crate::Error> {
        let p = 256;
        let rm = RoundingMode::ToEven;
        let mut cc = Consts::new()?;
        let zero = ExactNum::from_u8(0, p);
        let one = ExactNum::from_u8(1, p);
        let two = ExactNum::from_u8(2, p);
        let three = ExactNum::from_u8(3, p);
        let four = ExactNum::from_u8(4, p);
        let m1 = ExactNum::from_i8(-1, p);
        let half = ExactNum::div_ref(&one, &two, p, rm);
        let quarter = ExactNum::div_ref(&one, &four, p, rm);
        // Exp(rate 2): pdf(0) = 2, pdf(1) = 2 e^-2, CDF(1) = 1 - e^-2.
        assert_eq!(
            zero.exponential_pdf(&two, p, rm, &mut cc).compare(&two),
            Some(0)
        );
        let em2 = ExactNum::from_i8(-2, p).exp(p, rm, &mut cc);
        assert!(near(
            &one.exponential_pdf(&two, p, rm, &mut cc),
            &ExactNum::mul_ref(&two, &em2, p, rm),
            p,
            200
        ));
        let want_cdf = ExactNum::sub_ref(&one, &em2, p, rm);
        assert!(near(
            &one.exponential_cdf(&two, p, rm, &mut cc),
            &want_cdf,
            p,
            200
        ));
        assert!(zero.exponential_cdf(&two, p, rm, &mut cc).is_zero());
        assert!(m1.exponential_pdf(&two, p, rm, &mut cc).is_zero());
        assert!(m1.exponential_cdf(&two, p, rm, &mut cc).is_zero());
        assert!(crate::INF_POS
            .exponential_pdf(&two, p, rm, &mut cc)
            .is_zero());
        assert_eq!(
            crate::INF_POS
                .exponential_cdf(&two, p, rm, &mut cc)
                .compare(&one),
            Some(0)
        );
        assert!(one.exponential_pdf(&zero, p, rm, &mut cc).is_nan());
        assert!(one.exponential_cdf(&m1, p, rm, &mut cc).is_nan());
        // Uniform[1, 3]: pdf 1/2 on the closed interval, CDF(2) = 1/2, CDF(3/2) = 1/4.
        assert_eq!(
            one.uniform_pdf(&one, &three, p, rm, &mut cc).compare(&half),
            Some(0)
        );
        assert_eq!(
            three
                .uniform_pdf(&one, &three, p, rm, &mut cc)
                .compare(&half),
            Some(0)
        );
        assert!(zero.uniform_pdf(&one, &three, p, rm, &mut cc).is_zero());
        assert!(four.uniform_pdf(&one, &three, p, rm, &mut cc).is_zero());
        assert_eq!(
            two.uniform_cdf(&one, &three, p, rm, &mut cc).compare(&half),
            Some(0)
        );
        let three_half = ExactNum::div_ref(&three, &two, p, rm);
        assert_eq!(
            three_half
                .uniform_cdf(&one, &three, p, rm, &mut cc)
                .compare(&quarter),
            Some(0)
        );
        assert!(zero.uniform_cdf(&one, &three, p, rm, &mut cc).is_zero());
        assert_eq!(
            three
                .uniform_cdf(&one, &three, p, rm, &mut cc)
                .compare(&one),
            Some(0)
        );
        assert_eq!(
            crate::INF_POS
                .uniform_cdf(&one, &three, p, rm, &mut cc)
                .compare(&one),
            Some(0)
        );
        assert!(crate::INF_NEG
            .uniform_cdf(&one, &three, p, rm, &mut cc)
            .is_zero());
        assert!(two.uniform_pdf(&three, &one, p, rm, &mut cc).is_nan());
        assert!(two.uniform_cdf(&one, &one, p, rm, &mut cc).is_nan());
        assert!(two
            .uniform_cdf(&one, &crate::INF_POS, p, rm, &mut cc)
            .is_nan());
        Ok(())
    }

    #[test]
    fn f_distribution() -> Result<(), crate::Error> {
        let p = 256;
        let rm = RoundingMode::ToEven;
        let mut cc = Consts::new()?;
        let zero = ExactNum::from_u8(0, p);
        let one = ExactNum::from_u8(1, p);
        let two = ExactNum::from_u8(2, p);
        let three = ExactNum::from_u8(3, p);
        let four = ExactNum::from_u8(4, p);
        let five = ExactNum::from_u8(5, p);
        let m1 = ExactNum::from_i8(-1, p);
        let half = ExactNum::div_ref(&one, &two, p, rm);
        let quarter = ExactNum::div_ref(&one, &four, p, rm);
        // F(2, 2): pdf(1) = 1/4, CDF(1) = 1/2. F(1, 1): pdf(1) = 1/(2*pi), CDF(1) = 1/2.
        assert!(near(
            &one.f_pdf(&two, &two, p, rm, &mut cc),
            &quarter,
            p,
            200
        ));
        assert!(near(&one.f_cdf(&two, &two, p, rm, &mut cc), &half, p, 200));
        let want = ExactNum::div_ref(&one, &ExactNum::mul_ref(&two, &cc.pi(p, rm), p, rm), p, rm);
        assert!(near(&one.f_pdf(&one, &one, p, rm, &mut cc), &want, p, 200));
        assert!(near(&one.f_cdf(&one, &one, p, rm, &mut cc), &half, p, 200));
        // Beta relation: CDF(x; d1, d2) = I_z(d1/2, d2/2), z = d1*x/(d1*x+d2) = 6/11 here.
        let z = ExactNum::div_ref(&ExactNum::from_u8(6, p), &ExactNum::from_u8(11, p), p, rm);
        let a = ExactNum::div_ref(&three, &two, p, rm);
        let b = ExactNum::div_ref(&five, &two, p, rm);
        assert!(near(
            &two.f_cdf(&three, &five, p, rm, &mut cc),
            &z.beta_cdf(&a, &b, p, rm, &mut cc),
            p,
            200
        ));
        // Reciprocal symmetry: F_cdf(x; d1, d2) + F_cdf(1/x; d2, d1) = 1.
        let lo = two.f_cdf(&three, &five, p, rm, &mut cc);
        let hi = half.f_cdf(&five, &three, p, rm, &mut cc);
        assert!(near(&lo.add(&hi, p, rm), &one, p, 200));
        // Student-t relation: F_cdf(x; 1, nu) = 2 * t_cdf(sqrt(x); nu) - 1.
        let t = two.sqrt(p, rm).student_t_cdf(&five, p, rm, &mut cc);
        let want = ExactNum::sub_ref(&ExactNum::mul_ref(&two, &t, p, rm), &one, p, rm);
        assert!(near(&two.f_cdf(&one, &five, p, rm, &mut cc), &want, p, 200));
        // Endpoints and the x = 0 density by d1 against 2.
        assert!(zero.f_pdf(&one, &five, p, rm, &mut cc).is_inf());
        assert_eq!(
            zero.f_pdf(&two, &five, p, rm, &mut cc).compare(&one),
            Some(0)
        );
        assert!(zero.f_pdf(&four, &five, p, rm, &mut cc).is_zero());
        assert!(zero.f_cdf(&three, &five, p, rm, &mut cc).is_zero());
        assert!(m1.f_pdf(&three, &five, p, rm, &mut cc).is_zero());
        assert!(m1.f_cdf(&three, &five, p, rm, &mut cc).is_zero());
        assert!(crate::INF_POS
            .f_pdf(&three, &five, p, rm, &mut cc)
            .is_zero());
        assert_eq!(
            crate::INF_POS
                .f_cdf(&three, &five, p, rm, &mut cc)
                .compare(&one),
            Some(0)
        );
        // Invalid parameters stay NaN, even with x outside the support; NaN stays NaN.
        assert!(m1.f_pdf(&zero, &five, p, rm, &mut cc).is_nan());
        assert!(m1.f_cdf(&three, &m1, p, rm, &mut cc).is_nan());
        assert!(one.f_pdf(&crate::INF_POS, &five, p, rm, &mut cc).is_nan());
        assert!(one.f_cdf(&three, &crate::INF_POS, p, rm, &mut cc).is_nan());
        assert!(NAN.f_pdf(&three, &five, p, rm, &mut cc).is_nan());
        assert!(NAN.f_cdf(&three, &five, p, rm, &mut cc).is_nan());
        Ok(())
    }

    #[test]
    fn elementary_distributions() -> Result<(), crate::Error> {
        let p = 256;
        let rm = RoundingMode::ToEven;
        let mut cc = Consts::new()?;
        let zero = ExactNum::from_u8(0, p);
        let one = ExactNum::from_u8(1, p);
        let two = ExactNum::from_u8(2, p);
        let three = ExactNum::from_u8(3, p);
        let four = ExactNum::from_u8(4, p);
        let five = ExactNum::from_u8(5, p);
        let m1 = ExactNum::from_i8(-1, p);
        let half = ExactNum::div_ref(&one, &two, p, rm);
        let quarter = ExactNum::div_ref(&one, &four, p, rm);
        let em1 = m1.exp(p, rm, &mut cc);
        // Weibull(k=1, lambda=2) is Exp(rate 1/2): pdf(0) = 1/2, CDF(2) = 1 - e^-1.
        assert!(near(
            &zero.weibull_pdf(&one, &two, p, rm, &mut cc),
            &half,
            p,
            200
        ));
        assert!(near(
            &two.weibull_cdf(&one, &two, p, rm, &mut cc),
            &ExactNum::sub_ref(&one, &em1, p, rm),
            p,
            200
        ));
        // Weibull(k=2, lambda=1): pdf(1) = 2/e, CDF(1) = 1 - e^-1; x=0 density by k vs 1.
        assert!(near(
            &one.weibull_pdf(&two, &one, p, rm, &mut cc),
            &ExactNum::mul_ref(&two, &em1, p, rm),
            p,
            200
        ));
        assert!(zero.weibull_pdf(&half, &one, p, rm, &mut cc).is_inf());
        assert!(zero.weibull_pdf(&two, &one, p, rm, &mut cc).is_zero());
        assert!(m1.weibull_pdf(&two, &one, p, rm, &mut cc).is_zero());
        assert!(m1.weibull_cdf(&two, &one, p, rm, &mut cc).is_zero());
        assert!(crate::INF_POS
            .weibull_pdf(&two, &one, p, rm, &mut cc)
            .is_zero());
        assert_eq!(
            crate::INF_POS
                .weibull_cdf(&two, &one, p, rm, &mut cc)
                .compare(&one),
            Some(0)
        );
        assert!(m1.weibull_pdf(&zero, &one, p, rm, &mut cc).is_nan());
        assert!(one
            .weibull_cdf(&two, &crate::INF_POS, p, rm, &mut cc)
            .is_nan());
        // Log-normal(mu=0, sigma=1): pdf(1) = 1/sqrt(2 pi), CDF(1) = 1/2, CDF(e) = Phi(1).
        let want = ExactNum::div_ref(
            &one,
            &ExactNum::mul_ref(&two, &cc.pi(p, rm), p, rm).sqrt(p, rm),
            p,
            rm,
        );
        assert!(near(
            &one.lognormal_pdf(&zero, &one, p, rm, &mut cc),
            &want,
            p,
            200
        ));
        assert!(near(
            &one.lognormal_cdf(&zero, &one, p, rm, &mut cc),
            &half,
            p,
            200
        ));
        let e = one.exp(p, rm, &mut cc);
        assert!(near(
            &e.lognormal_cdf(&zero, &one, p, rm, &mut cc),
            &one.normal_cdf(&zero, &one, p, rm, &mut cc),
            p,
            200
        ));
        assert!(zero.lognormal_pdf(&zero, &one, p, rm, &mut cc).is_zero());
        assert!(zero.lognormal_cdf(&zero, &one, p, rm, &mut cc).is_zero());
        assert!(m1.lognormal_cdf(&zero, &one, p, rm, &mut cc).is_zero());
        assert_eq!(
            crate::INF_POS
                .lognormal_cdf(&zero, &one, p, rm, &mut cc)
                .compare(&one),
            Some(0)
        );
        assert!(m1
            .lognormal_pdf(&crate::INF_POS, &one, p, rm, &mut cc)
            .is_nan());
        assert!(one.lognormal_cdf(&zero, &zero, p, rm, &mut cc).is_nan());
        // Cauchy(x0=0, gamma=1): pdf(0) = 1/pi, CDF(0) = 1/2, CDF(1) = 3/4, CDF(-1) = 1/4.
        let inv_pi = ExactNum::div_ref(&one, &cc.pi(p, rm), p, rm);
        assert!(near(
            &zero.cauchy_pdf(&zero, &one, p, rm, &mut cc),
            &inv_pi,
            p,
            200
        ));
        assert!(near(
            &zero.cauchy_cdf(&zero, &one, p, rm, &mut cc),
            &half,
            p,
            200
        ));
        let three_quarter = ExactNum::div_ref(&three, &four, p, rm);
        assert!(near(
            &one.cauchy_cdf(&zero, &one, p, rm, &mut cc),
            &three_quarter,
            p,
            200
        ));
        assert!(near(
            &m1.cauchy_cdf(&zero, &one, p, rm, &mut cc),
            &quarter,
            p,
            200
        ));
        // Symmetry: CDF(x) + CDF(-x) = 1 in the reciprocal-argument region.
        let lo = ExactNum::from_i8(-10, p).cauchy_cdf(&zero, &one, p, rm, &mut cc);
        let hi = ExactNum::from_u8(10, p).cauchy_cdf(&zero, &one, p, rm, &mut cc);
        assert!(near(&lo.add(&hi, p, rm), &one, p, 200));
        assert!(crate::INF_POS
            .cauchy_pdf(&zero, &one, p, rm, &mut cc)
            .is_zero());
        assert!(crate::INF_NEG
            .cauchy_cdf(&zero, &one, p, rm, &mut cc)
            .is_zero());
        assert_eq!(
            crate::INF_POS
                .cauchy_cdf(&zero, &one, p, rm, &mut cc)
                .compare(&one),
            Some(0)
        );
        assert!(one.cauchy_pdf(&zero, &zero, p, rm, &mut cc).is_nan());
        assert!(one
            .cauchy_cdf(&crate::INF_NEG, &one, p, rm, &mut cc)
            .is_nan());
        // Laplace(mu=0, b=1): pdf(0) = 1/2, CDF(0) = 1/2, CDF(-1) = e^-1/2, CDF(1) = 1 - e^-1/2.
        assert!(near(
            &zero.laplace_pdf(&zero, &one, p, rm, &mut cc),
            &half,
            p,
            200
        ));
        assert!(near(
            &zero.laplace_cdf(&zero, &one, p, rm, &mut cc),
            &half,
            p,
            200
        ));
        let half_em1 = ExactNum::mul_ref(&half, &em1, p, rm);
        assert!(near(
            &m1.laplace_cdf(&zero, &one, p, rm, &mut cc),
            &half_em1,
            p,
            200
        ));
        assert!(near(
            &one.laplace_cdf(&zero, &one, p, rm, &mut cc),
            &ExactNum::sub_ref(&one, &half_em1, p, rm),
            p,
            200
        ));
        assert!(crate::INF_NEG
            .laplace_cdf(&zero, &one, p, rm, &mut cc)
            .is_zero());
        assert!(one.laplace_pdf(&zero, &m1, p, rm, &mut cc).is_nan());
        // Logistic(mu=0, s=1): pdf(0) = 1/4, CDF(0) = 1/2, CDF(1) = 1/(1+e^-1).
        assert!(near(
            &zero.logistic_pdf(&zero, &one, p, rm, &mut cc),
            &quarter,
            p,
            200
        ));
        assert!(near(
            &zero.logistic_cdf(&zero, &one, p, rm, &mut cc),
            &half,
            p,
            200
        ));
        let want = ExactNum::div_ref(&one, &ExactNum::add_ref(&one, &em1, p, rm), p, rm);
        assert!(near(
            &one.logistic_cdf(&zero, &one, p, rm, &mut cc),
            &want,
            p,
            200
        ));
        let lo = ExactNum::from_i8(-30, p).logistic_cdf(&zero, &one, p, rm, &mut cc);
        let hi = ExactNum::from_u8(30, p).logistic_cdf(&zero, &one, p, rm, &mut cc);
        assert!(near(&lo.add(&hi, p, rm), &one, p, 200));
        assert!(crate::INF_POS
            .logistic_pdf(&zero, &one, p, rm, &mut cc)
            .is_zero());
        assert!(crate::INF_NEG
            .logistic_cdf(&zero, &one, p, rm, &mut cc)
            .is_zero());
        assert!(one.logistic_cdf(&zero, &zero, p, rm, &mut cc).is_nan());
        // Pareto(xm=1, alpha=2): pdf(1) = 2, pdf(2) = 1/4, CDF(1) = 0, CDF(2) = 3/4.
        assert!(near(
            &one.pareto_pdf(&one, &two, p, rm, &mut cc),
            &two,
            p,
            200
        ));
        assert!(near(
            &two.pareto_pdf(&one, &two, p, rm, &mut cc),
            &quarter,
            p,
            200
        ));
        assert!(one.pareto_cdf(&one, &two, p, rm, &mut cc).is_zero());
        assert!(near(
            &two.pareto_cdf(&one, &two, p, rm, &mut cc),
            &three_quarter,
            p,
            200
        ));
        assert!(half.pareto_pdf(&one, &two, p, rm, &mut cc).is_zero());
        assert!(half.pareto_cdf(&one, &two, p, rm, &mut cc).is_zero());
        assert!(m1.pareto_cdf(&one, &two, p, rm, &mut cc).is_zero());
        assert_eq!(
            crate::INF_POS
                .pareto_cdf(&one, &two, p, rm, &mut cc)
                .compare(&one),
            Some(0)
        );
        assert!(half.pareto_pdf(&zero, &two, p, rm, &mut cc).is_nan());
        assert!(two
            .pareto_cdf(&one, &crate::INF_POS, p, rm, &mut cc)
            .is_nan());
        // Rayleigh(sigma=1): pdf(1) = e^-1/2, CDF(1) = 1 - e^-1/2; Weibull(k=2,
        // lambda=sqrt(2)) is Rayleigh(sigma=1).
        let emhalf = half.neg().exp(p, rm, &mut cc);
        assert!(near(
            &one.rayleigh_pdf(&one, p, rm, &mut cc),
            &emhalf,
            p,
            200
        ));
        assert!(near(
            &one.rayleigh_cdf(&one, p, rm, &mut cc),
            &ExactNum::sub_ref(&one, &emhalf, p, rm),
            p,
            200
        ));
        let sqrt2 = two.sqrt(p, rm);
        assert!(near(
            &three.rayleigh_cdf(&one, p, rm, &mut cc),
            &three.weibull_cdf(&two, &sqrt2, p, rm, &mut cc),
            p,
            200
        ));
        assert!(zero.rayleigh_pdf(&one, p, rm, &mut cc).is_zero());
        assert!(zero.rayleigh_cdf(&one, p, rm, &mut cc).is_zero());
        assert!(m1.rayleigh_pdf(&one, p, rm, &mut cc).is_zero());
        assert!(m1.rayleigh_cdf(&five, p, rm, &mut cc).is_zero());
        assert_eq!(
            crate::INF_POS
                .rayleigh_cdf(&one, p, rm, &mut cc)
                .compare(&one),
            Some(0)
        );
        assert!(m1.rayleigh_pdf(&zero, p, rm, &mut cc).is_nan());
        assert!(NAN.rayleigh_cdf(&one, p, rm, &mut cc).is_nan());
        Ok(())
    }

    #[test]
    fn elementary_quantiles() -> Result<(), crate::Error> {
        let p = 256;
        let rm = RoundingMode::ToEven;
        let mut cc = Consts::new()?;
        let zero = ExactNum::from_u8(0, p);
        let one = ExactNum::from_u8(1, p);
        let two = ExactNum::from_u8(2, p);
        let three = ExactNum::from_u8(3, p);
        let four = ExactNum::from_u8(4, p);
        let m1 = ExactNum::from_i8(-1, p);
        let half = ExactNum::div_ref(&one, &two, p, rm);
        let quarter = ExactNum::div_ref(&one, &four, p, rm);
        let three_quarter = ExactNum::div_ref(&three, &four, p, rm);
        let em1 = m1.exp(p, rm, &mut cc);
        let q_e = ExactNum::sub_ref(&one, &em1, p, rm);
        // Uniform[1, 3]: median 2, endpoints exact.
        assert!(near(
            &half.uniform_quantile(&one, &three, p, rm, &mut cc),
            &two,
            p,
            200
        ));
        assert_eq!(
            zero.uniform_quantile(&one, &three, p, rm, &mut cc)
                .compare(&one),
            Some(0)
        );
        assert_eq!(
            one.uniform_quantile(&one, &three, p, rm, &mut cc)
                .compare(&three),
            Some(0)
        );
        // Exponential(rate 2) at q = 1 - e^-1 is 1/2; Weibull(k=1, lambda=2) is
        // Exp(rate 1/2), so the same q gives 2; Weibull(k=2, lambda=1) gives 1.
        assert!(near(
            &q_e.exponential_quantile(&two, p, rm, &mut cc),
            &half,
            p,
            200
        ));
        assert!(near(
            &q_e.weibull_quantile(&one, &two, p, rm, &mut cc),
            &two,
            p,
            200
        ));
        assert!(near(
            &q_e.weibull_quantile(&two, &one, p, rm, &mut cc),
            &one,
            p,
            200
        ));
        // Rayleigh(sigma=1) at q = 1 - e^-2 is 2.
        let em2 = ExactNum::from_i8(-2, p).exp(p, rm, &mut cc);
        let q_e2 = ExactNum::sub_ref(&one, &em2, p, rm);
        assert!(near(
            &q_e2.rayleigh_quantile(&one, p, rm, &mut cc),
            &two,
            p,
            200
        ));
        // Pareto(xm=2, alpha=1): median 4, q = 0 is xm.
        assert!(near(
            &half.pareto_quantile(&two, &one, p, rm, &mut cc),
            &four,
            p,
            200
        ));
        assert_eq!(
            zero.pareto_quantile(&two, &one, p, rm, &mut cc)
                .compare(&two),
            Some(0)
        );
        // Logistic(mu=1, s=2): median 1, q = 3/4 is 1 + 2 ln 3, symmetric tails.
        assert!(near(
            &half.logistic_quantile(&one, &two, p, rm, &mut cc),
            &one,
            p,
            200
        ));
        let ln3 = three.ln(p, rm, &mut cc);
        let want = ExactNum::add_ref(&one, &ExactNum::mul_ref(&two, &ln3, p, rm), p, rm);
        assert!(near(
            &three_quarter.logistic_quantile(&one, &two, p, rm, &mut cc),
            &want,
            p,
            200
        ));
        let lo = quarter.logistic_quantile(&one, &two, p, rm, &mut cc);
        let hi = three_quarter.logistic_quantile(&one, &two, p, rm, &mut cc);
        assert!(near(&lo.add(&hi, p, rm), &two, p, 200));
        // Laplace(mu=1, b=2): median 1, q = 3/4 is 1 + 2 ln 2, q = 1/4 is 1 - 2 ln 2.
        assert!(near(
            &half.laplace_quantile(&one, &two, p, rm, &mut cc),
            &one,
            p,
            200
        ));
        let ln2 = two.ln(p, rm, &mut cc);
        let two_ln2 = ExactNum::mul_ref(&two, &ln2, p, rm);
        assert!(near(
            &three_quarter.laplace_quantile(&one, &two, p, rm, &mut cc),
            &ExactNum::add_ref(&one, &two_ln2, p, rm),
            p,
            200
        ));
        assert!(near(
            &quarter.laplace_quantile(&one, &two, p, rm, &mut cc),
            &ExactNum::sub_ref(&one, &two_ln2, p, rm),
            p,
            200
        ));
        // Cauchy(x0=1, gamma=2): quartiles -1 and 3, median 1, CDF round-trip at 0.9.
        assert!(near(
            &quarter.cauchy_quantile(&one, &two, p, rm, &mut cc),
            &m1,
            p,
            200
        ));
        assert!(near(
            &three_quarter.cauchy_quantile(&one, &two, p, rm, &mut cc),
            &three,
            p,
            200
        ));
        assert!(near(
            &half.cauchy_quantile(&one, &two, p, rm, &mut cc),
            &one,
            p,
            200
        ));
        let nine_tenths =
            ExactNum::div_ref(&ExactNum::from_u8(9, p), &ExactNum::from_u8(10, p), p, rm);
        let x90 = nine_tenths.cauchy_quantile(&one, &two, p, rm, &mut cc);
        assert!(near(
            &x90.cauchy_cdf(&one, &two, p, rm, &mut cc),
            &nine_tenths,
            p,
            200
        ));
        // Endpoints: bounded below at 0 / xm, unbounded above; location families ±∞.
        assert!(zero.exponential_quantile(&two, p, rm, &mut cc).is_zero());
        assert!(one.exponential_quantile(&two, p, rm, &mut cc).is_inf());
        assert!(zero.weibull_quantile(&two, &one, p, rm, &mut cc).is_zero());
        assert!(one.weibull_quantile(&two, &one, p, rm, &mut cc).is_inf());
        assert!(zero.rayleigh_quantile(&one, p, rm, &mut cc).is_zero());
        assert!(one.rayleigh_quantile(&one, p, rm, &mut cc).is_inf());
        assert!(one.pareto_quantile(&two, &one, p, rm, &mut cc).is_inf());
        assert!(zero.logistic_quantile(&one, &two, p, rm, &mut cc).is_inf());
        assert!(one.logistic_quantile(&one, &two, p, rm, &mut cc).is_inf());
        assert!(zero.laplace_quantile(&one, &two, p, rm, &mut cc).is_inf());
        assert!(one.laplace_quantile(&one, &two, p, rm, &mut cc).is_inf());
        assert!(zero.cauchy_quantile(&one, &two, p, rm, &mut cc).is_inf());
        assert!(one.cauchy_quantile(&one, &two, p, rm, &mut cc).is_inf());
        // q outside [0, 1] is NaN; parameter validation wins over the endpoint bound.
        assert!(m1.exponential_quantile(&two, p, rm, &mut cc).is_nan());
        assert!(two.uniform_quantile(&one, &three, p, rm, &mut cc).is_nan());
        assert!(crate::INF_POS
            .cauchy_quantile(&one, &two, p, rm, &mut cc)
            .is_nan());
        assert!(zero.exponential_quantile(&zero, p, rm, &mut cc).is_nan());
        assert!(zero.uniform_quantile(&two, &one, p, rm, &mut cc).is_nan());
        assert!(one.cauchy_quantile(&zero, &zero, p, rm, &mut cc).is_nan());
        assert!(half.weibull_quantile(&zero, &one, p, rm, &mut cc).is_nan());
        assert!(half
            .pareto_quantile(&two, &crate::INF_POS, p, rm, &mut cc)
            .is_nan());
        assert!(half
            .logistic_quantile(&crate::INF_POS, &two, p, rm, &mut cc)
            .is_nan());
        assert!(half.laplace_quantile(&one, &zero, p, rm, &mut cc).is_nan());
        assert!(half.rayleigh_quantile(&m1, p, rm, &mut cc).is_nan());
        Ok(())
    }

    #[test]
    fn inverse_special_quantiles() -> Result<(), crate::Error> {
        let p = 256;
        let rm = RoundingMode::ToEven;
        let mut cc = Consts::new()?;
        let zero = ExactNum::from_u8(0, p);
        let one = ExactNum::from_u8(1, p);
        let two = ExactNum::from_u8(2, p);
        let three = ExactNum::from_u8(3, p);
        let four = ExactNum::from_u8(4, p);
        let five = ExactNum::from_u8(5, p);
        let ten = ExactNum::from_u8(10, p);
        let twenty = ExactNum::from_u8(20, p);
        let m1 = ExactNum::from_i8(-1, p);
        let half = ExactNum::div_ref(&one, &two, p, rm);
        let quarter = ExactNum::div_ref(&one, &four, p, rm);
        let three_quarter = ExactNum::div_ref(&three, &four, p, rm);
        let nine_tenths = ExactNum::div_ref(&ExactNum::from_u8(9, p), &ten, p, rm);
        let tenth = ExactNum::div_ref(&one, &ten, p, rm);
        // Normal(mu=1, sigma=2): median 1, symmetric quartiles, CDF round-trip.
        assert!(near(
            &half.normal_quantile(&one, &two, p, rm, &mut cc),
            &one,
            p,
            200
        ));
        let nlo = quarter.normal_quantile(&one, &two, p, rm, &mut cc);
        let nhi = three_quarter.normal_quantile(&one, &two, p, rm, &mut cc);
        assert!(near(&ExactNum::add_ref(&nlo, &nhi, p, rm), &two, p, 200));
        assert!(nlo.compare(&one) == Some(-1) && nhi.compare(&one) == Some(1));
        let x90 = nine_tenths.normal_quantile(&zero, &one, p, rm, &mut cc);
        assert!(near(
            &x90.normal_cdf(&zero, &one, p, rm, &mut cc),
            &nine_tenths,
            p,
            200
        ));
        // Log-normal(mu=0, sigma=1): median 1, quartiles reciprocal.
        assert!(near(
            &half.lognormal_quantile(&zero, &one, p, rm, &mut cc),
            &one,
            p,
            200
        ));
        let llo = quarter.lognormal_quantile(&zero, &one, p, rm, &mut cc);
        let lhi = three_quarter.lognormal_quantile(&zero, &one, p, rm, &mut cc);
        assert!(near(&ExactNum::mul_ref(&llo, &lhi, p, rm), &one, p, 200));
        // Gamma(alpha=1, beta=2) is Exp(rate 1/2): q = 1 - e^-1 gives 2.
        let em1 = m1.exp(p, rm, &mut cc);
        let q_e = ExactNum::sub_ref(&one, &em1, p, rm);
        assert!(near(
            &q_e.gamma_quantile(&one, &two, p, rm, &mut cc),
            &two,
            p,
            200
        ));
        let g90 = nine_tenths.gamma_quantile(&three, &two, p, rm, &mut cc);
        assert!(near(
            &g90.gamma_cdf(&three, &two, p, rm, &mut cc),
            &nine_tenths,
            p,
            200
        ));
        let g10 = tenth.gamma_quantile(&half, &one, p, rm, &mut cc);
        assert!(near(
            &g10.gamma_cdf(&half, &one, p, rm, &mut cc),
            &tenth,
            p,
            200
        ));
        // Chi-squared(k=2) at q = 19/20 is the table value 2 ln 20.
        let nineteen_twentieths = ExactNum::div_ref(&ExactNum::from_u8(19, p), &twenty, p, rm);
        let want_chi = ExactNum::mul_ref(&two, &twenty.ln(p, rm, &mut cc), p, rm);
        assert!(near(
            &nineteen_twentieths.chi_squared_quantile(&two, p, rm, &mut cc),
            &want_chi,
            p,
            200
        ));
        let c90 = nine_tenths.chi_squared_quantile(&five, p, rm, &mut cc);
        assert!(near(
            &c90.chi_squared_cdf(&five, p, rm, &mut cc),
            &nine_tenths,
            p,
            200
        ));
        // Beta(1, 1) is uniform: the quantile is q itself. Beta(2, 2) median 1/2,
        // and Beta(2, 5) / Beta(5, 2) quantiles reflect through 1/2.
        assert!(near(
            &three_quarter.beta_quantile(&one, &one, p, rm, &mut cc),
            &three_quarter,
            p,
            200
        ));
        assert!(near(
            &half.beta_quantile(&two, &two, p, rm, &mut cc),
            &half,
            p,
            200
        ));
        let blo = quarter.beta_quantile(&two, &five, p, rm, &mut cc);
        let bhi = three_quarter.beta_quantile(&five, &two, p, rm, &mut cc);
        assert!(near(&ExactNum::add_ref(&blo, &bhi, p, rm), &one, p, 200));
        let b90 = nine_tenths.beta_quantile(&two, &five, p, rm, &mut cc);
        assert!(near(
            &b90.beta_cdf(&two, &five, p, rm, &mut cc),
            &nine_tenths,
            p,
            200
        ));
        // Student-t(nu=1) is Cauchy: quartiles -1 and 1, median 0.
        assert!(near(
            &quarter.student_t_quantile(&one, p, rm, &mut cc),
            &m1,
            p,
            200
        ));
        assert!(near(
            &three_quarter.student_t_quantile(&one, p, rm, &mut cc),
            &one,
            p,
            200
        ));
        assert!(half.student_t_quantile(&five, p, rm, &mut cc).is_zero());
        let t90 = nine_tenths.student_t_quantile(&five, p, rm, &mut cc);
        assert!(near(
            &t90.student_t_cdf(&five, p, rm, &mut cc),
            &nine_tenths,
            p,
            200
        ));
        let t10 = tenth.student_t_quantile(&three, p, rm, &mut cc);
        assert!(near(
            &t10.student_t_cdf(&three, p, rm, &mut cc),
            &tenth,
            p,
            200
        ));
        // F(1, 1): median 1, q = 3/4 is (1 + sqrt(2))^2 = 3 + 2 sqrt(2).
        assert!(near(
            &half.f_quantile(&one, &one, p, rm, &mut cc),
            &one,
            p,
            200
        ));
        let want_f = ExactNum::add_ref(
            &three,
            &ExactNum::mul_ref(&two, &two.sqrt(p, rm), p, rm),
            p,
            rm,
        );
        assert!(near(
            &three_quarter.f_quantile(&one, &one, p, rm, &mut cc),
            &want_f,
            p,
            200
        ));
        let f90 = nine_tenths.f_quantile(&five, &ten, p, rm, &mut cc);
        assert!(near(
            &f90.f_cdf(&five, &ten, p, rm, &mut cc),
            &nine_tenths,
            p,
            200
        ));
        // Endpoints: location families +-inf, positive supports 0 / +inf, beta 0 / 1.
        assert!(zero.normal_quantile(&one, &two, p, rm, &mut cc).is_inf());
        assert!(one.normal_quantile(&one, &two, p, rm, &mut cc).is_inf());
        assert!(zero
            .lognormal_quantile(&zero, &one, p, rm, &mut cc)
            .is_zero());
        assert!(one.lognormal_quantile(&zero, &one, p, rm, &mut cc).is_inf());
        assert!(zero.gamma_quantile(&three, &two, p, rm, &mut cc).is_zero());
        assert!(one.gamma_quantile(&three, &two, p, rm, &mut cc).is_inf());
        assert!(zero.chi_squared_quantile(&five, p, rm, &mut cc).is_zero());
        assert!(one.chi_squared_quantile(&five, p, rm, &mut cc).is_inf());
        assert!(zero.beta_quantile(&two, &five, p, rm, &mut cc).is_zero());
        assert_eq!(
            one.beta_quantile(&two, &five, p, rm, &mut cc).compare(&one),
            Some(0)
        );
        assert!(zero.student_t_quantile(&five, p, rm, &mut cc).is_inf());
        assert!(one.student_t_quantile(&five, p, rm, &mut cc).is_inf());
        assert!(zero.f_quantile(&five, &ten, p, rm, &mut cc).is_zero());
        assert!(one.f_quantile(&five, &ten, p, rm, &mut cc).is_inf());
        // q outside [0, 1] is NaN; parameter validation wins over the endpoint bound,
        // including mu = +-inf for the normal quantile (Jeff 2026-12-31).
        assert!(m1.normal_quantile(&zero, &one, p, rm, &mut cc).is_nan());
        assert!(two.beta_quantile(&two, &five, p, rm, &mut cc).is_nan());
        assert!(crate::INF_POS
            .f_quantile(&five, &ten, p, rm, &mut cc)
            .is_nan());
        assert!(half
            .normal_quantile(&crate::INF_POS, &one, p, rm, &mut cc)
            .is_nan());
        assert!(zero
            .normal_quantile(&crate::INF_NEG, &one, p, rm, &mut cc)
            .is_nan());
        assert!(half.normal_quantile(&zero, &zero, p, rm, &mut cc).is_nan());
        assert!(half
            .lognormal_quantile(&crate::INF_POS, &one, p, rm, &mut cc)
            .is_nan());
        assert!(zero.gamma_quantile(&zero, &one, p, rm, &mut cc).is_nan());
        assert!(one
            .gamma_quantile(&three, &crate::INF_POS, p, rm, &mut cc)
            .is_nan());
        assert!(half.chi_squared_quantile(&zero, p, rm, &mut cc).is_nan());
        assert!(one
            .beta_quantile(&crate::INF_POS, &five, p, rm, &mut cc)
            .is_nan());
        assert!(half.student_t_quantile(&m1, p, rm, &mut cc).is_nan());
        assert!(half.f_quantile(&five, &zero, p, rm, &mut cc).is_nan());
        assert!(NAN.normal_quantile(&zero, &one, p, rm, &mut cc).is_nan());
        Ok(())
    }

    #[test]
    fn discrete_distributions() -> Result<(), crate::Error> {
        let p = 256;
        let rm = RoundingMode::ToEven;
        let mut cc = Consts::new()?;
        let zero = ExactNum::from_u8(0, p);
        let one = ExactNum::from_u8(1, p);
        let two = ExactNum::from_u8(2, p);
        let three = ExactNum::from_u8(3, p);
        let four = ExactNum::from_u8(4, p);
        let five = ExactNum::from_u8(5, p);
        let ten = ExactNum::from_u8(10, p);
        let m1 = ExactNum::from_i8(-1, p);
        let half = ExactNum::div_ref(&one, &two, p, rm);
        let quarter = ExactNum::div_ref(&one, &four, p, rm);
        let eighth = ExactNum::div_ref(&one, &ExactNum::from_u8(8, p), p, rm);
        // Geometric(prob=1/2), failures before first success: pmf(k) = 2^-(k+1),
        // CDF(0) = 1/2, CDF(2) = 7/8; CDF floors its argument.
        assert!(near(
            &zero.geometric_pmf(&half, p, rm, &mut cc),
            &half,
            p,
            200
        ));
        assert!(near(
            &two.geometric_pmf(&half, p, rm, &mut cc),
            &eighth,
            p,
            200
        ));
        assert!(near(
            &zero.geometric_cdf(&half, p, rm, &mut cc),
            &half,
            p,
            200
        ));
        let seven_eighths =
            ExactNum::div_ref(&ExactNum::from_u8(7, p), &ExactNum::from_u8(8, p), p, rm);
        assert!(near(
            &two.geometric_cdf(&half, p, rm, &mut cc),
            &seven_eighths,
            p,
            200
        ));
        assert!(near(
            &ExactNum::div_ref(&five, &two, p, rm).geometric_cdf(&half, p, rm, &mut cc),
            &seven_eighths,
            p,
            200
        ));
        assert!(m1.geometric_pmf(&half, p, rm, &mut cc).is_zero());
        assert!(m1.geometric_cdf(&half, p, rm, &mut cc).is_zero());
        assert!(half.geometric_pmf(&half, p, rm, &mut cc).is_zero());
        assert!(zero.geometric_pmf(&zero, p, rm, &mut cc).is_zero());
        assert!(zero.geometric_cdf(&zero, p, rm, &mut cc).is_zero());
        assert_eq!(
            zero.geometric_pmf(&one, p, rm, &mut cc).compare(&one),
            Some(0)
        );
        assert!(one.geometric_pmf(&one, p, rm, &mut cc).is_zero());
        assert_eq!(
            zero.geometric_cdf(&one, p, rm, &mut cc).compare(&one),
            Some(0)
        );
        assert_eq!(
            crate::INF_POS
                .geometric_cdf(&zero, p, rm, &mut cc)
                .compare(&one),
            Some(0)
        );
        assert!(m1.geometric_pmf(&two, p, rm, &mut cc).is_nan());
        assert!(one.geometric_cdf(&m1, p, rm, &mut cc).is_nan());
        assert!(NAN.geometric_pmf(&half, p, rm, &mut cc).is_nan());
        // Negative binomial(r=2, prob=1/2): pmf(k) = (k+1) 2^-(k+2); pmf(0) = 1/4,
        // pmf(2) = 3/16, CDF(0) = 1/4, CDF(2) = 11/16. r = 1 is geometric.
        assert!(near(
            &zero.negative_binomial_pmf(&two, &half, p, rm, &mut cc),
            &quarter,
            p,
            200
        ));
        let three_sixteenths = ExactNum::div_ref(&three, &ExactNum::from_u8(16, p), p, rm);
        assert!(near(
            &two.negative_binomial_pmf(&two, &half, p, rm, &mut cc),
            &three_sixteenths,
            p,
            200
        ));
        assert!(near(
            &zero.negative_binomial_cdf(&two, &half, p, rm, &mut cc),
            &quarter,
            p,
            200
        ));
        let eleven_sixteenths =
            ExactNum::div_ref(&ExactNum::from_u8(11, p), &ExactNum::from_u8(16, p), p, rm);
        assert!(near(
            &two.negative_binomial_cdf(&two, &half, p, rm, &mut cc),
            &eleven_sixteenths,
            p,
            200
        ));
        assert!(near(
            &three.negative_binomial_pmf(&one, &quarter, p, rm, &mut cc),
            &three.geometric_pmf(&quarter, p, rm, &mut cc),
            p,
            200
        ));
        assert!(near(
            &three.negative_binomial_cdf(&one, &quarter, p, rm, &mut cc),
            &three.geometric_cdf(&quarter, p, rm, &mut cc),
            p,
            200
        ));
        assert!(m1
            .negative_binomial_pmf(&two, &half, p, rm, &mut cc)
            .is_zero());
        assert!(m1
            .negative_binomial_cdf(&two, &half, p, rm, &mut cc)
            .is_zero());
        assert!(zero
            .negative_binomial_pmf(&two, &zero, p, rm, &mut cc)
            .is_zero());
        assert_eq!(
            zero.negative_binomial_pmf(&two, &one, p, rm, &mut cc)
                .compare(&one),
            Some(0)
        );
        assert_eq!(
            crate::INF_POS
                .negative_binomial_cdf(&two, &zero, p, rm, &mut cc)
                .compare(&one),
            Some(0)
        );
        assert!(m1
            .negative_binomial_pmf(&zero, &half, p, rm, &mut cc)
            .is_nan());
        assert!(one
            .negative_binomial_cdf(&crate::INF_POS, &half, p, rm, &mut cc)
            .is_nan());
        assert!(one
            .negative_binomial_pmf(&two, &two, p, rm, &mut cc)
            .is_nan());
        // Hypergeometric(draws=2, successes=3, population=5):
        // pmf(0) = 1/10, pmf(1) = 3/5, pmf(2) = 3/10; CDF(1) = 7/10.
        let tenth = ExactNum::div_ref(&one, &ten, p, rm);
        assert!(near(
            &zero.hypergeometric_pmf(&two, &three, &five, p, rm, &mut cc),
            &tenth,
            p,
            200
        ));
        let three_fifths = ExactNum::div_ref(&three, &five, p, rm);
        assert!(near(
            &one.hypergeometric_pmf(&two, &three, &five, p, rm, &mut cc),
            &three_fifths,
            p,
            200
        ));
        let three_tenths = ExactNum::div_ref(&three, &ten, p, rm);
        assert!(near(
            &two.hypergeometric_pmf(&two, &three, &five, p, rm, &mut cc),
            &three_tenths,
            p,
            200
        ));
        let seven_tenths = ExactNum::div_ref(&ExactNum::from_u8(7, p), &ten, p, rm);
        assert!(near(
            &one.hypergeometric_cdf(&two, &three, &five, p, rm, &mut cc),
            &seven_tenths,
            p,
            200
        ));
        assert!(three
            .hypergeometric_pmf(&two, &three, &five, p, rm, &mut cc)
            .is_zero());
        assert!(m1
            .hypergeometric_pmf(&two, &three, &five, p, rm, &mut cc)
            .is_zero());
        assert!(m1
            .hypergeometric_cdf(&two, &three, &five, p, rm, &mut cc)
            .is_zero());
        assert_eq!(
            two.hypergeometric_cdf(&two, &three, &five, p, rm, &mut cc)
                .compare(&one),
            Some(0)
        );
        assert_eq!(
            crate::INF_POS
                .hypergeometric_cdf(&two, &three, &five, p, rm, &mut cc)
                .compare(&one),
            Some(0)
        );
        // Forced support bottom: draws=4, successes=3, population=5 forces k >= 2;
        // pmf(2) = 3/5, pmf(3) = 2/5, CDF(1) = 0.
        assert!(near(
            &two.hypergeometric_pmf(&four, &three, &five, p, rm, &mut cc),
            &three_fifths,
            p,
            200
        ));
        assert!(one
            .hypergeometric_pmf(&four, &three, &five, p, rm, &mut cc)
            .is_zero());
        assert!(one
            .hypergeometric_cdf(&four, &three, &five, p, rm, &mut cc)
            .is_zero());
        assert!(near(
            &two.hypergeometric_cdf(&four, &three, &five, p, rm, &mut cc),
            &three_fifths,
            p,
            200
        ));
        // Invalid parameters win over out-of-support k.
        assert!(m1
            .hypergeometric_pmf(&two, &ten, &five, p, rm, &mut cc)
            .is_nan());
        assert!(one
            .hypergeometric_cdf(&ten, &three, &five, p, rm, &mut cc)
            .is_nan());
        assert!(one
            .hypergeometric_pmf(&half, &three, &five, p, rm, &mut cc)
            .is_nan());
        assert!(NAN
            .hypergeometric_cdf(&two, &three, &five, p, rm, &mut cc)
            .is_nan());
        Ok(())
    }
    #[test]
    fn discrete_quantiles() -> Result<(), crate::Error> {
        let p = 256;
        let rm = RoundingMode::ToEven;
        let mut cc = Consts::new()?;
        let zero = ExactNum::from_u8(0, p);
        let one = ExactNum::from_u8(1, p);
        let two = ExactNum::from_u8(2, p);
        let three = ExactNum::from_u8(3, p);
        let four = ExactNum::from_u8(4, p);
        let five = ExactNum::from_u8(5, p);
        let ten = ExactNum::from_u8(10, p);
        let fifty = ExactNum::from_u8(50, p);
        let hundred = ExactNum::from_u8(100, p);
        let m1 = ExactNum::from_i8(-1, p);
        let half = ExactNum::div_ref(&one, &two, p, rm);
        let quarter = ExactNum::div_ref(&one, &four, p, rm);
        let three_quarter = ExactNum::div_ref(&three, &four, p, rm);
        let eq = |v: &ExactNum, k: &ExactNum| v.compare(k) == Some(0);
        // Poisson(1): CDF(0) = e^-1 < 1/2 <= CDF(1); Poisson(100) median is 100.
        assert!(eq(&half.poisson_quantile(&one, p, rm, &mut cc), &one));
        assert!(eq(
            &half.poisson_quantile(&hundred, p, rm, &mut cc),
            &hundred
        ));
        assert!(zero.poisson_quantile(&one, p, rm, &mut cc).is_zero());
        assert!(one.poisson_quantile(&one, p, rm, &mut cc).is_inf());
        assert!(one.poisson_quantile(&zero, p, rm, &mut cc).is_zero());
        assert!(half.poisson_quantile(&zero, p, rm, &mut cc).is_zero());
        assert!(zero.poisson_quantile(&m1, p, rm, &mut cc).is_nan());
        assert!(half
            .poisson_quantile(&crate::INF_POS, p, rm, &mut cc)
            .is_nan());
        assert!(two.poisson_quantile(&one, p, rm, &mut cc).is_nan());
        assert!(NAN.poisson_quantile(&one, p, rm, &mut cc).is_nan());
        // Binomial(2, 1/2): CDF(1) = 3/4 exactly, so q = 3/4 answers 1, not 2.
        // Binomial(100, 1/2) median is 50; degenerate prob ends answer the mass.
        assert!(eq(
            &three_quarter.binomial_quantile(&two, &half, p, rm, &mut cc),
            &one
        ));
        assert!(eq(
            &half.binomial_quantile(&hundred, &half, p, rm, &mut cc),
            &fifty
        ));
        assert!(zero
            .binomial_quantile(&ten, &half, p, rm, &mut cc)
            .is_zero());
        assert!(eq(
            &one.binomial_quantile(&ten, &three_quarter, p, rm, &mut cc),
            &ten
        ));
        assert!(one.binomial_quantile(&ten, &zero, p, rm, &mut cc).is_zero());
        assert!(eq(
            &half.binomial_quantile(&ten, &one, p, rm, &mut cc),
            &ten
        ));
        assert!(zero.binomial_quantile(&ten, &one, p, rm, &mut cc).is_zero());
        assert!(half
            .binomial_quantile(&half, &half, p, rm, &mut cc)
            .is_nan());
        assert!(half.binomial_quantile(&ten, &two, p, rm, &mut cc).is_nan());
        // Geometric(1/2): CDF(0) = 1/2 and CDF(2) = 7/8 exactly at the boundary q.
        let seven_eighths =
            ExactNum::div_ref(&ExactNum::from_u8(7, p), &ExactNum::from_u8(8, p), p, rm);
        assert!(half.geometric_quantile(&half, p, rm, &mut cc).is_zero());
        assert!(eq(
            &seven_eighths.geometric_quantile(&half, p, rm, &mut cc),
            &two
        ));
        assert!(zero.geometric_quantile(&half, p, rm, &mut cc).is_zero());
        assert!(one.geometric_quantile(&half, p, rm, &mut cc).is_inf());
        assert!(half.geometric_quantile(&zero, p, rm, &mut cc).is_inf());
        assert!(one.geometric_quantile(&one, p, rm, &mut cc).is_zero());
        assert!(half.geometric_quantile(&two, p, rm, &mut cc).is_nan());
        assert!(m1.geometric_quantile(&half, p, rm, &mut cc).is_nan());
        // Negative binomial(r=2, prob=1/2): CDF(0) = 1/4, CDF(2) = 11/16 exactly;
        // r = 1 is geometric. Degenerate prob ends as geometric.
        let eleven_sixteenths =
            ExactNum::div_ref(&ExactNum::from_u8(11, p), &ExactNum::from_u8(16, p), p, rm);
        assert!(quarter
            .negative_binomial_quantile(&two, &half, p, rm, &mut cc)
            .is_zero());
        assert!(eq(
            &eleven_sixteenths.negative_binomial_quantile(&two, &half, p, rm, &mut cc),
            &two
        ));
        assert!(eq(
            &seven_eighths.negative_binomial_quantile(&one, &half, p, rm, &mut cc),
            &two
        ));
        assert!(zero
            .negative_binomial_quantile(&two, &half, p, rm, &mut cc)
            .is_zero());
        assert!(one
            .negative_binomial_quantile(&two, &half, p, rm, &mut cc)
            .is_inf());
        assert!(half
            .negative_binomial_quantile(&two, &zero, p, rm, &mut cc)
            .is_inf());
        assert!(half
            .negative_binomial_quantile(&two, &one, p, rm, &mut cc)
            .is_zero());
        assert!(half
            .negative_binomial_quantile(&zero, &half, p, rm, &mut cc)
            .is_nan());
        assert!(half
            .negative_binomial_quantile(&crate::INF_POS, &half, p, rm, &mut cc)
            .is_nan());
        // Hypergeometric(draws=4, successes=3, population=5): support 2..=3,
        // CDF(2) = 3/5; q = 0 is the forced bottom 2, q = 1 the top 3. (q = 3/5
        // itself is not dyadic, so its p-bit rounding can sit above CDF(2).)
        assert!(eq(
            &zero.hypergeometric_quantile(&four, &three, &five, p, rm, &mut cc),
            &two
        ));
        assert!(eq(
            &half.hypergeometric_quantile(&four, &three, &five, p, rm, &mut cc),
            &two
        ));
        assert!(eq(
            &three_quarter.hypergeometric_quantile(&four, &three, &five, p, rm, &mut cc),
            &three
        ));
        assert!(eq(
            &one.hypergeometric_quantile(&four, &three, &five, p, rm, &mut cc),
            &three
        ));
        assert!(half
            .hypergeometric_quantile(&zero, &zero, &zero, p, rm, &mut cc)
            .is_zero());
        assert!(zero
            .hypergeometric_quantile(&two, &ten, &five, p, rm, &mut cc)
            .is_nan());
        assert!(two
            .hypergeometric_quantile(&two, &three, &five, p, rm, &mut cc)
            .is_nan());
        Ok(())
    }
}
