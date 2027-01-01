//! Mutation kill rows for the dist domain contract and Slice A-D + quantiles E1-E3 + multivariate slice 1 + Wishart kernels.
//!
//! Manifest (bound-layer column style: fn_path, mutant_id, mutation, suite).
//! `scripts/check_dist_mutants.py` applies each mutation to dist.rs, runs the
//! dist suites, and requires every mutant KILLED; the rows below are the
//! targeted assertions, on top of the dist unit tests and dist_mpmath goldens.
//!
//! zenith-float-num/src/dist.rs:gamma_pdf_body        D01 support 0 -> 1        dist_mutant_kills
//! zenith-float-num/src/dist.rs:beta_pdf_body         D02 drop x > 1 support    dist_mutant_kills
//! zenith-float-num/src/dist.rs:poisson_pmf_body      D03 support 0 -> NaN      dist_mutant_kills
//! zenith-float-num/src/dist.rs:binomial_pmf_body     D04 drop k > n support    dist_mutant_kills
//! zenith-float-num/src/dist.rs:chi_squared_cdf_body  D05 below-support 0 -> 1  dist_mutant_kills
//! zenith-float-num/src/dist.rs:gamma_cdf_body        D06 upper tail -> lower   dist_mutant_kills
//! zenith-float-num/src/dist.rs:gamma_cdf_body        D07 x/beta -> x*beta      dist_mutant_kills
//! zenith-float-num/src/dist.rs:beta_cdf_body         D08 swap alpha/beta       dist_mutant_kills
//! zenith-float-num/src/dist.rs:student_t_cdf_body    D09 swap sign branches    dist_mutant_kills
//! zenith-float-num/src/dist.rs:student_t_cdf_body    D10 betainc a = nu        dist_mutant_kills
//! zenith-float-num/src/dist.rs:poisson_cdf_body      D11 floor(x)+1 -> floor(x) dist_mutant_kills
//! zenith-float-num/src/dist.rs:poisson_cdf_body      D12 upper -> lower        dist_mutant_kills
//! zenith-float-num/src/dist.rs:binomial_cdf_body     D13 swap betainc a/b      dist_mutant_kills
//! zenith-float-num/src/dist.rs:binomial_cdf_body     D14 1-prob -> prob        dist_mutant_kills
//! zenith-float-num/src/dist.rs:exponential_cdf_body  D15 drop expm1 sign       dist_mutant_kills
//! zenith-float-num/src/dist.rs:exponential_pdf_body  D16 drop lambda factor    dist_mutant_kills
//! zenith-float-num/src/dist.rs:uniform_pdf_body      D17 width b-a -> b+a      dist_mutant_kills
//! zenith-float-num/src/dist.rs:uniform_cdf_body      D18 numerator x-a -> x    dist_mutant_kills
//! zenith-float-num/src/dist.rs:chi_squared_pdf_body  D19 exponent k/2-1 -> k/2 dist_mutant_kills
//! zenith-float-num/src/dist.rs:below_zero            D20 -0 counts as below 0  dist_mutant_kills
//! zenith-float-num/src/dist.rs:student_t_pdf_body    D21 inf density 0 -> 1    dist_mutant_kills
//! zenith-float-num/src/dist.rs:binomial_cdf_body     D22 k >= n -> k > n       dist_mutant_kills
//! zenith-float-num/src/dist.rs:poisson_cdf_body      D23 drop floor            dist_mutant_kills
//! zenith-float-num/src/dist.rs:beta_cdf_body         D24 above-support 1 -> 0  dist_mutant_kills
//! zenith-float-num/src/dist.rs:uniform_cdf_body      D25 at/above b 1 -> 0     dist_mutant_kills
//! zenith-float-num/src/dist.rs:gamma_cdf_body        D26 drop parameter check  dist_mutant_kills
//! zenith-float-num/src/dist.rs:f_pdf_body            D27 support 0 -> 1        dist_mutant_kills
//! zenith-float-num/src/dist.rs:f_cdf_body            D28 below-support 0 -> 1  dist_mutant_kills
//! zenith-float-num/src/dist.rs:f_cdf_body            D29 above-support 1 -> 0  dist_mutant_kills
//! zenith-float-num/src/dist.rs:f_pdf_body            D30 ratio d1/d2 -> d2/d1  dist_mutant_kills
//! zenith-float-num/src/dist.rs:f_cdf_body            D31 swap betainc a/b      dist_mutant_kills
//! zenith-float-num/src/dist.rs:f_cdf_body            D32 upper tail not complemented dist_mutant_kills
//! zenith-float-num/src/dist.rs:f_pdf_body            D33 exponent d1/2-1 -> d1/2 dist_mutant_kills
//! zenith-float-num/src/dist.rs:f_cdf_body            D34 z numerator d1x -> x  dist_mutant_kills
//! zenith-float-num/src/dist.rs:f_pdf_body            D35 -0 counts as below 0  dist_mutant_kills
//! zenith-float-num/src/dist.rs:f_cdf_body            D36 drop parameter check  dist_mutant_kills
//! zenith-float-num/src/dist.rs:f_pdf_body            D37 drop parameter check  dist_mutant_kills
//! zenith-float-num/src/dist.rs:f_pdf_body            D38 base 1+ratio*x -> ratio*x dist_mutant_kills
//! zenith-float-num/src/dist.rs:weibull_pdf_body      D39 support 0 -> 1        dist_mutant_kills
//! zenith-float-num/src/dist.rs:weibull_pdf_body      D40 exponent k-1 -> k+1   dist_mutant_kills
//! zenith-float-num/src/dist.rs:weibull_cdf_body      D41 below-support 0 -> 1  dist_mutant_kills
//! zenith-float-num/src/dist.rs:weibull_cdf_body      D42 drop expm1 sign       dist_mutant_kills
//! zenith-float-num/src/dist.rs:lognormal_pdf_body    D43 drop x = 0 support    dist_mutant_kills
//! zenith-float-num/src/dist.rs:lognormal_pdf_body    D44 drop x factor         dist_mutant_kills
//! zenith-float-num/src/dist.rs:lognormal_cdf_body    D45 below-support 0 -> 1  dist_mutant_kills
//! zenith-float-num/src/dist.rs:lognormal_cdf_body    D46 swap mu/sigma         dist_mutant_kills
//! zenith-float-num/src/dist.rs:cauchy_pdf_body       D47 inf density 0 -> 1    dist_mutant_kills
//! zenith-float-num/src/dist.rs:cauchy_pdf_body       D48 den 1+z^2 -> z^2      dist_mutant_kills
//! zenith-float-num/src/dist.rs:cauchy_cdf_body       D49 upper tail not complemented dist_mutant_kills
//! zenith-float-num/src/dist.rs:cauchy_cdf_body       D50 lower tail sign       dist_mutant_kills
//! zenith-float-num/src/dist.rs:laplace_pdf_body      D51 drop abs              dist_mutant_kills
//! zenith-float-num/src/dist.rs:laplace_pdf_body      D52 den 2b -> b           dist_mutant_kills
//! zenith-float-num/src/dist.rs:laplace_cdf_body      D53 lower tail sign       dist_mutant_kills
//! zenith-float-num/src/dist.rs:laplace_cdf_body      D54 upper tail not complemented dist_mutant_kills
//! zenith-float-num/src/dist.rs:logistic_pdf_body     D55 swap exponent signs   dist_mutant_kills
//! zenith-float-num/src/dist.rs:logistic_pdf_body     D56 drop den square       dist_mutant_kills
//! zenith-float-num/src/dist.rs:logistic_cdf_body     D57 lower form -> upper   dist_mutant_kills
//! zenith-float-num/src/dist.rs:logistic_cdf_body     D58 upper form -> lower   dist_mutant_kills
//! zenith-float-num/src/dist.rs:pareto_pdf_body       D59 support 0 -> 1        dist_mutant_kills
//! zenith-float-num/src/dist.rs:pareto_pdf_body       D60 exponent a+1 -> a     dist_mutant_kills
//! zenith-float-num/src/dist.rs:pareto_cdf_body       D61 below-support 0 -> 1  dist_mutant_kills
//! zenith-float-num/src/dist.rs:pareto_cdf_body       D62 log1p -> ln           dist_mutant_kills
//! zenith-float-num/src/dist.rs:rayleigh_pdf_body     D63 support 0 -> 1        dist_mutant_kills
//! zenith-float-num/src/dist.rs:rayleigh_pdf_body     D64 head x/sigma^2 -> x/sigma dist_mutant_kills
//! zenith-float-num/src/dist.rs:rayleigh_cdf_body     D65 below-support 0 -> 1  dist_mutant_kills
//! zenith-float-num/src/dist.rs:rayleigh_cdf_body     D66 exponent den 2s^2 -> s^2 dist_mutant_kills
//! zenith-float-num/src/dist.rs:geometric_pmf_body    D67 tail exponent k -> 1  dist_mutant_kills
//! zenith-float-num/src/dist.rs:geometric_pmf_body    D68 drop prob factor      dist_mutant_kills
//! zenith-float-num/src/dist.rs:geometric_cdf_body    D69 floor(x)+1 -> floor(x) dist_mutant_kills
//! zenith-float-num/src/dist.rs:geometric_cdf_body    D70 drop expm1 sign       dist_mutant_kills
//! zenith-float-num/src/dist.rs:negative_binomial_pmf_body D71 ln_gamma(r) sign dist_mutant_kills
//! zenith-float-num/src/dist.rs:negative_binomial_pmf_body D72 r*ln(prob) -> k*ln(prob) dist_mutant_kills
//! zenith-float-num/src/dist.rs:negative_binomial_cdf_body D73 swap betainc a/b dist_mutant_kills
//! zenith-float-num/src/dist.rs:negative_binomial_cdf_body D74 floor(x)+1 -> floor(x) dist_mutant_kills
//! zenith-float-num/src/dist.rs:hypergeometric_pmf_body D75 binom(K,k) -> binom(n,k) dist_mutant_kills
//! zenith-float-num/src/dist.rs:hypergeometric_pmf_body D76 binom(N,n) -> binom(N,K) dist_mutant_kills
//! zenith-float-num/src/dist.rs:hypergeometric_cdf_body D77 recurrence K-k -> n-k dist_mutant_kills
//! zenith-float-num/src/dist.rs:hypergeometric_cdf_body D78 recurrence den shift dist_mutant_kills
//! zenith-float-num/src/dist.rs:geometric_pmf_body    D79 prob=1 mass swapped   dist_mutant_kills
//! zenith-float-num/src/dist.rs:hypergeometric_pmf_body D80 drop k > hi support dist_mutant_kills
//! zenith-float-num/src/dist.rs:hypergeometric_cdf_body D81 above-support 1 -> 0 dist_mutant_kills
//! zenith-float-num/src/dist.rs:negative_binomial_pmf_body D82 drop r check    dist_mutant_kills
//! zenith-float-num/src/dist.rs:uniform_quantile_body  D83 width b-a -> b+a     dist_mutant_kills
//! zenith-float-num/src/dist.rs:uniform_quantile_body  D84 q=1 bound b -> a     dist_mutant_kills
//! zenith-float-num/src/dist.rs:exponential_quantile_body D85 drop log1p sign   dist_mutant_kills
//! zenith-float-num/src/dist.rs:exponential_quantile_body D86 q=1 inf -> 0      dist_mutant_kills
//! zenith-float-num/src/dist.rs:weibull_quantile_body  D87 exponent 1/k -> k    dist_mutant_kills
//! zenith-float-num/src/dist.rs:weibull_quantile_body  D88 lambda factor -> div dist_mutant_kills
//! zenith-float-num/src/dist.rs:rayleigh_quantile_body D89 factor 2 -> 1        dist_mutant_kills
//! zenith-float-num/src/dist.rs:rayleigh_quantile_body D90 drop sigma factor    dist_mutant_kills
//! zenith-float-num/src/dist.rs:pareto_quantile_body   D91 exponent sign        dist_mutant_kills
//! zenith-float-num/src/dist.rs:pareto_quantile_body   D92 q=0 bound xm -> 0    dist_mutant_kills
//! zenith-float-num/src/dist.rs:logistic_quantile_body D93 lower logit sign     dist_mutant_kills
//! zenith-float-num/src/dist.rs:logistic_quantile_body D94 upper r=1-q -> q     dist_mutant_kills
//! zenith-float-num/src/dist.rs:laplace_quantile_body  D95 lower ln(2q) -> ln(q) dist_mutant_kills
//! zenith-float-num/src/dist.rs:laplace_quantile_body  D96 upper tail sign      dist_mutant_kills
//! zenith-float-num/src/dist.rs:cauchy_quantile_body   D97 lower tail sign      dist_mutant_kills
//! zenith-float-num/src/dist.rs:cauchy_quantile_body   D98 drop gamma factor    dist_mutant_kills
//! zenith-float-num/src/dist.rs:normal_quantile_body   D99 upper sign swap       dist_mutant_kills
//! zenith-float-num/src/dist.rs:normal_quantile_body   D100 drop mu inf check    dist_mutant_kills
//! zenith-float-num/src/dist.rs:lognormal_quantile_body D101 exp sign            dist_mutant_kills
//! zenith-float-num/src/dist.rs:gamma_quantile_body    D102 scale mul -> div     dist_mutant_kills
//! zenith-float-num/src/dist.rs:gamma_quantile_body    D103 upper flag flip      dist_mutant_kills
//! zenith-float-num/src/dist.rs:chi_squared_quantile_body D104 factor 2 -> 1     dist_mutant_kills
//! zenith-float-num/src/dist.rs:chi_squared_quantile_body D105 a = k/2 -> k      dist_mutant_kills
//! zenith-float-num/src/dist.rs:beta_quantile_body     D106 q=1 bound 1 -> 0     dist_mutant_kills
//! zenith-float-num/src/dist.rs:beta_quantile_body     D107 upper flag flip      dist_mutant_kills
//! zenith-float-num/src/dist.rs:student_t_quantile_body D108 sign swap           dist_mutant_kills
//! zenith-float-num/src/dist.rs:student_t_quantile_body D109 beta tail 2r -> r   dist_mutant_kills
//! zenith-float-num/src/dist.rs:f_quantile_body        D110 ratio d2/d1 -> d1/d2 dist_mutant_kills
//! zenith-float-num/src/dist.rs:f_quantile_body        D111 exp(y) -> exp(-y)    dist_mutant_kills
//! zenith-float-num/src/dist.rs:erfc_inv_tail          D112 ln(2r) -> ln(r)      dist_mutant_kills
//! zenith-float-num/src/dist.rs:gamma_inv_log          D113 residual ln r + 1        dist_mutant_kills
//! zenith-float-num/src/dist.rs:beta_inv_logit         D114 swap betainc a/b     dist_mutant_kills
//! zenith-float-num/src/dist.rs:gamma_inv_log          D115 lower tail -> upper  dist_mutant_kills
//! zenith-float-num/src/dist.rs:tail_split             D116 upper threshold flip dist_mutant_kills
//! zenith-float-num/src/dist.rs:tail_split             D117 upper r=1-q -> q     dist_mutant_kills
//! zenith-float-num/src/dist.rs:normal_quantile_body   D118 drop sigma factor    dist_mutant_kills
//! zenith-float-num/src/dist.rs:lognormal_quantile_body D119 drop sigma factor   dist_mutant_kills
//! zenith-float-num/src/dist.rs:beta_quantile_body     D120 sigmoid sign         dist_mutant_kills
//! zenith-float-num/src/dist.rs:student_t_quantile_body D121 drop nu factor      dist_mutant_kills
//! zenith-float-num/src/dist.rs:f_quantile_body        D122 swap halves d1/d2    dist_mutant_kills
//! zenith-float-num/src/dist.rs:poisson_quantile_body  D123 q=1 +inf -> 0        dist_mutant_kills
//! zenith-float-num/src/dist.rs:poisson_quantile_body  D124 CDF lambda -> 1      dist_mutant_kills
//! zenith-float-num/src/dist.rs:binomial_quantile_body D125 q=1 n -> 0           dist_mutant_kills
//! zenith-float-num/src/dist.rs:binomial_quantile_body D126 CDF prob -> 1-prob   dist_mutant_kills
//! zenith-float-num/src/dist.rs:geometric_quantile_body D127 prob=0 +inf -> 0    dist_mutant_kills
//! zenith-float-num/src/dist.rs:geometric_quantile_body D128 CDF prob -> 1-prob  dist_mutant_kills
//! zenith-float-num/src/dist.rs:negative_binomial_quantile_body D129 CDF r -> 1 dist_mutant_kills
//! zenith-float-num/src/dist.rs:negative_binomial_quantile_body D130 prob=1 0 -> +inf dist_mutant_kills
//! zenith-float-num/src/dist.rs:hypergeometric_quantile_body D131 support lo shift dist_mutant_kills
//! zenith-float-num/src/dist.rs:hypergeometric_quantile_body D132 support hi min -> max dist_mutant_kills
//! zenith-float-num/src/dist.rs:discrete_cdf_reaches   D133 close decision -> false dist_mutant_kills
//! zenith-float-num/src/dist.rs:discrete_quantile_search D134 return a not b     dist_mutant_kills
//! zenith-float-num/src/dist.rs:discrete_quantile_search D135 midpoint + 1       dist_mutant_kills
//! zenith-float-num/src/dist.rs:poisson_quantile_body  D136 invalid lambda NaN -> 0 dist_mutant_kills
//! zenith-float-num/src/dist.rs:binomial_quantile_body D137 invalid n/prob NaN -> 0 dist_mutant_kills
//! zenith-float-num/src/dist.rs:geometric_quantile_body D138 invalid prob NaN -> 0 dist_mutant_kills
//! zenith-float-num/src/dist.rs:negative_binomial_quantile_body D139 invalid r/prob NaN -> 0 dist_mutant_kills
//! zenith-float-num/src/dist.rs:hypergeometric_quantile_body D140 invalid params NaN -> 0 dist_mutant_kills
//! zenith-float-num/src/dist.rs:multivariate_normal_log_pdf_value D141 drop asymmetry check dist_mutant_kills
//! zenith-float-num/src/dist.rs:cholesky_lower        D142 singular pivot accepted dist_mutant_kills
//! zenith-float-num/src/dist.rs:cholesky_lower        D143 recurrence sign flip dist_mutant_kills
//! zenith-float-num/src/dist.rs:multivariate_normal_log_pdf_value D144 forward-solve sign flip dist_mutant_kills
//! zenith-float-num/src/dist.rs:multivariate_normal_log_pdf_value D145 quadratic form sign dist_mutant_kills
//! zenith-float-num/src/dist.rs:multivariate_normal_log_pdf_value D146 log-det factor 2 -> 1 dist_mutant_kills
//! zenith-float-num/src/dist.rs:multivariate_normal_log_pdf_value D147 dimension factor n -> 1 dist_mutant_kills
//! zenith-float-num/src/dist.rs:multivariate_normal_log_pdf_value D148 x-mean -> x+mean dist_mutant_kills
//! zenith-float-num/src/dist.rs:multivariate_normal_log_pdf_value D149 inf x 0 -> NaN dist_mutant_kills
//! zenith-float-num/src/dist.rs:multivariate_normal_log_pdf_value D150 n = 1 accepted dist_mutant_kills
//! zenith-float-num/src/dist.rs:dirichlet_log_pdf_value D151 drop alpha check dist_mutant_kills
//! zenith-float-num/src/dist.rs:on_exact_simplex      D152 simplex sum inverted dist_mutant_kills
//! zenith-float-num/src/dist.rs:on_exact_simplex      D153 drop negative check dist_mutant_kills
//! zenith-float-num/src/dist.rs:dirichlet_log_pdf_value D154 exponent a-1 -> a dist_mutant_kills
//! zenith-float-num/src/dist.rs:dirichlet_log_pdf_value D155 ln_gamma(a0) sign dist_mutant_kills
//! zenith-float-num/src/dist.rs:dirichlet_log_pdf_value D156 singular -> vanishing dist_mutant_kills
//! zenith-float-num/src/dist.rs:dirichlet_log_pdf_value D157 vanishing -> singular dist_mutant_kills
//! zenith-float-num/src/dist.rs:dirichlet_log_pdf_value D158 k = 1 accepted dist_mutant_kills
//! zenith-float-num/src/dist.rs:multivariate_normal_pdf_body D159 pdf exp dropped dist_mutant_kills
//! zenith-float-num/src/dist.rs:dirichlet_log_pdf_body D160 log-pdf exp added dist_mutant_kills
//! zenith-float-num/src/dist.rs:wishart_log_pdf_value D161 drop scale asymmetry check dist_mutant_kills
//! zenith-float-num/src/dist.rs:wishart_log_pdf_value D162 nu = n-1 accepted dist_mutant_kills
//! zenith-float-num/src/dist.rs:wishart_log_pdf_value D163 singular nu<n+1 +inf -> 0 dist_mutant_kills
//! zenith-float-num/src/dist.rs:wishart_log_pdf_value D164 singular nu>n+1 0 -> +inf dist_mutant_kills
//! zenith-float-num/src/dist.rs:wishart_log_pdf_value D165 indefinite 0 -> +inf dist_mutant_kills
//! zenith-float-num/src/dist.rs:wishart_log_pdf_value D166 drop x asymmetry check dist_mutant_kills
//! zenith-float-num/src/dist.rs:wishart_log_pdf_value D167 trace sign dist_mutant_kills
//! zenith-float-num/src/dist.rs:wishart_log_pdf_value D168 determinant exponent shift dist_mutant_kills
//! zenith-float-num/src/dist.rs:wishart_log_pdf_value D169 scale log-det halved dist_mutant_kills
//! zenith-float-num/src/dist.rs:wishart_log_pdf_value D170 ln2 dimension factor dropped dist_mutant_kills
//! zenith-float-num/src/dist.rs:wishart_log_pdf_value D171 multivariate-gamma pi factor doubled dist_mutant_kills
//! zenith-float-num/src/dist.rs:wishart_log_pdf_value D172 ln_gamma shift sign dist_mutant_kills
//! zenith-float-num/src/dist.rs:wishart_log_pdf_value D173 ln_gamma sum sign dist_mutant_kills
//! zenith-float-num/src/dist.rs:wishart_log_pdf_value D174 forward-solve sign flip dist_mutant_kills
//! zenith-float-num/src/dist.rs:wishart_log_pdf_value D175 back-solve sign flip dist_mutant_kills
//! zenith-float-num/src/dist.rs:wishart_log_pdf_value D176 n = 1 accepted dist_mutant_kills
//! zenith-float-num/src/dist.rs:wishart_pdf_body D177 pdf exp dropped dist_mutant_kills
//! zenith-float-num/src/dist.rs:wishart_log_pdf_body D178 log-pdf exp added dist_mutant_kills
//! zenith-float-num/src/dist.rs:psd_log_det D179 indefinite residual accepted dist_mutant_kills
//! zenith-float-num/src/dist.rs:wishart_log_pdf_value D180 scale log-det factor 2 -> 1 dist_mutant_kills

use zenith_float_num::{Consts, ExactNum, Radix, RoundingMode, INF_POS};

const P: usize = 256;
const RM: RoundingMode = RoundingMode::ToEven;

fn n(v: i8) -> ExactNum {
    ExactNum::from_i8(v, P)
}

fn frac(a: i16, b: u16) -> ExactNum {
    ExactNum::div_ref(&ExactNum::from_i16(a, P), &ExactNum::from_u16(b, P), P, RM)
}

fn near(a: &ExactNum, b: &ExactNum, shift: i64) -> bool {
    let tol = ExactNum::from_u8(1, P).ldexp(-shift, P, RM);
    ExactNum::sub_ref(a, b, P, RM).abs_ref() < tol
}

#[test]
fn dist_mutant_kill_rows() -> Result<(), Box<dyn std::error::Error>> {
    let mut cc = Consts::new()?;
    let (zero, one, two, three, four, five) = (n(0), n(1), n(2), n(3), n(4), n(5));
    let m1 = n(-1);
    let half = frac(1, 2);
    let is_one = |v: &ExactNum| v.compare(&one) == Some(0);

    // D01-D05, D21, D24, D25: support ends are the true 0 / 1.
    assert!(m1.gamma_pdf(&one, &one, P, RM, &mut cc).is_zero(), "D01");
    assert!(two.beta_pdf(&two, &two, P, RM, &mut cc).is_zero(), "D02");
    assert!(m1.poisson_pmf(&one, P, RM, &mut cc).is_zero(), "D03");
    assert!(
        three.binomial_pmf(&two, &half, P, RM, &mut cc).is_zero(),
        "D04"
    );
    // D04 with prob = 1: without the k > n check the 0 coefficient meets 0^-1 = inf.
    assert!(
        three.binomial_pmf(&two, &one, P, RM, &mut cc).is_zero(),
        "D04"
    );
    assert!(m1.chi_squared_cdf(&two, P, RM, &mut cc).is_zero(), "D05");
    assert!(
        INF_POS.student_t_pdf(&three, P, RM, &mut cc).is_zero(),
        "D21"
    );
    assert!(is_one(&two.beta_cdf(&two, &five, P, RM, &mut cc)), "D24");
    assert!(
        is_one(&three.uniform_cdf(&one, &three, P, RM, &mut cc)),
        "D25"
    );
    assert!(
        is_one(&four.uniform_cdf(&one, &three, P, RM, &mut cc)),
        "D25"
    );

    // D20: -0 is zero, inside the support: gamma_pdf(-0, 1, 1) = 1, poisson_cdf(-0, 1) = e^-1.
    let neg_zero = ExactNum::parse("-0", Radix::Dec, P, RM, &mut cc);
    assert!(
        is_one(&neg_zero.gamma_pdf(&one, &one, P, RM, &mut cc)),
        "D20"
    );
    let em1 = m1.exp(P, RM, &mut cc);
    assert!(
        near(&neg_zero.poisson_cdf(&one, P, RM, &mut cc), &em1, 200),
        "D20"
    );

    // D26: invalid parameters stay NaN even outside the support.
    assert!(m1.gamma_cdf(&m1, &one, P, RM, &mut cc).is_nan(), "D26");
    assert!(one.gamma_cdf(&zero, &one, P, RM, &mut cc).is_nan(), "D26");

    // D06/D07: gamma_cdf upper region and scale. Gamma(5, 1) CDF(20) is near 1 but not 1;
    // Gamma(1, 2) CDF(2) = 1 - e^-1.
    let g = n(20).gamma_cdf(&five, &one, P, RM, &mut cc);
    assert!(
        g.compare(&frac(999, 1000)) == Some(1) && g.compare(&one) == Some(-1),
        "D06 {g:?}"
    );
    assert!(
        near(
            &two.gamma_cdf(&one, &two, P, RM, &mut cc),
            &ExactNum::sub_ref(&one, &em1, P, RM),
            200
        ),
        "D07"
    );

    // D08: Beta(2, 5) CDF(0.3) differs from Beta(5, 2) CDF(0.3); pin the mpmath value band.
    let bc = frac(3, 10).beta_cdf(&two, &five, P, RM, &mut cc);
    assert!(
        bc.compare(&frac(57, 100)) == Some(1) && bc.compare(&frac(59, 100)) == Some(-1),
        "D08 {bc:?}"
    );

    // D09/D10: t CDF sign and shape. F(2.5; 5) in (0.97, 0.98), F(-2.5; 5) in (0.02, 0.03).
    let thi = frac(5, 2).student_t_cdf(&five, P, RM, &mut cc);
    assert!(
        thi.compare(&frac(97, 100)) == Some(1) && thi.compare(&frac(98, 100)) == Some(-1),
        "D09/D10 {thi:?}"
    );
    let tlo = frac(-5, 2).student_t_cdf(&five, P, RM, &mut cc);
    assert!(
        tlo.compare(&frac(2, 100)) == Some(1) && tlo.compare(&frac(3, 100)) == Some(-1),
        "D09 {tlo:?}"
    );

    // D11/D12/D23: Poisson(1) CDF(2) = 2.5 e^-1; CDF is a step function at 5/2.
    let want = ExactNum::mul_ref(&frac(5, 2), &em1, P, RM);
    assert!(
        near(&two.poisson_cdf(&one, P, RM, &mut cc), &want, 200),
        "D11/D12"
    );
    assert_eq!(
        frac(5, 2)
            .poisson_cdf(&one, P, RM, &mut cc)
            .compare(&two.poisson_cdf(&one, P, RM, &mut cc)),
        Some(0),
        "D23"
    );

    // D13/D14/D22: Binomial(10, 0.3) CDF(5) in (0.95, 0.96); CDF(n) = 1 exactly.
    let binc = five.binomial_cdf(&n(10), &frac(3, 10), P, RM, &mut cc);
    assert!(
        binc.compare(&frac(95, 100)) == Some(1) && binc.compare(&frac(96, 100)) == Some(-1),
        "D13/D14 {binc:?}"
    );
    assert!(
        is_one(&four.binomial_cdf(&four, &half, P, RM, &mut cc)),
        "D22"
    );

    // D15/D16: Exp(2) CDF(1) = 1 - e^-2 in (0.86, 0.87); pdf(0) = 2.
    let ec = one.exponential_cdf(&two, P, RM, &mut cc);
    assert!(
        ec.compare(&frac(86, 100)) == Some(1) && ec.compare(&frac(87, 100)) == Some(-1),
        "D15 {ec:?}"
    );
    assert_eq!(
        zero.exponential_pdf(&two, P, RM, &mut cc).compare(&two),
        Some(0),
        "D16"
    );

    // D17/D18: Uniform[1, 3] pdf = 1/2, CDF(2) = 1/2 (not 2/2 = 1).
    assert_eq!(
        two.uniform_pdf(&one, &three, P, RM, &mut cc).compare(&half),
        Some(0),
        "D17"
    );
    assert_eq!(
        two.uniform_cdf(&one, &three, P, RM, &mut cc).compare(&half),
        Some(0),
        "D18"
    );

    // D19: chi-squared pdf(2; k=2) = e^-1 / 2, pdf(0; k=2) = 1/2.
    assert!(
        near(
            &two.chi_squared_pdf(&two, P, RM, &mut cc),
            &ExactNum::div_ref(&em1, &two, P, RM),
            200
        ),
        "D19"
    );
    assert_eq!(
        zero.chi_squared_pdf(&two, P, RM, &mut cc).compare(&half),
        Some(0),
        "D19"
    );

    // D27-D29: F support ends are the true 0 / 1.
    assert!(m1.f_pdf(&three, &five, P, RM, &mut cc).is_zero(), "D27");
    assert!(
        INF_POS.f_pdf(&three, &five, P, RM, &mut cc).is_zero(),
        "D27"
    );
    assert!(m1.f_cdf(&three, &five, P, RM, &mut cc).is_zero(), "D28");
    assert!(is_one(&INF_POS.f_cdf(&three, &five, P, RM, &mut cc)), "D29");

    // D35: -0 is zero, inside the support: f_pdf(-0; 2, 5) = 1, f_cdf(-0; 2, 5) = 0.
    assert!(is_one(&neg_zero.f_pdf(&two, &five, P, RM, &mut cc)), "D35");
    assert!(neg_zero.f_cdf(&two, &five, P, RM, &mut cc).is_zero(), "D35");

    // D36/D37: invalid parameters stay NaN even outside the support.
    assert!(m1.f_cdf(&three, &m1, P, RM, &mut cc).is_nan(), "D36");
    assert!(one.f_cdf(&zero, &five, P, RM, &mut cc).is_nan(), "D36");
    assert!(m1.f_pdf(&zero, &five, P, RM, &mut cc).is_nan(), "D37");
    assert!(one.f_pdf(&three, &zero, P, RM, &mut cc).is_nan(), "D37");

    // D30/D33/D38: F(5, 10) pdf(5/2) = 0.09359... in (0.09, 0.10);
    // F(1, 5) pdf(1/4) = 0.65583... in (0.65, 0.66) pins the x exponent.
    let ten = n(10);
    let fp = frac(5, 2).f_pdf(&five, &ten, P, RM, &mut cc);
    assert!(
        fp.compare(&frac(9, 100)) == Some(1) && fp.compare(&frac(10, 100)) == Some(-1),
        "D30/D38 {fp:?}"
    );
    let fp2 = frac(1, 4).f_pdf(&one, &five, P, RM, &mut cc);
    assert!(
        fp2.compare(&frac(65, 100)) == Some(1) && fp2.compare(&frac(66, 100)) == Some(-1),
        "D33 {fp2:?}"
    );

    // D31/D34: F(1, 5) CDF(1/4) = 0.36170... in (0.36, 0.37);
    // F(5, 10) CDF(5/2) = 0.89799... in (0.89, 0.91).
    let fc = frac(1, 4).f_cdf(&one, &five, P, RM, &mut cc);
    assert!(
        fc.compare(&frac(36, 100)) == Some(1) && fc.compare(&frac(37, 100)) == Some(-1),
        "D31 {fc:?}"
    );
    let fc2 = frac(5, 2).f_cdf(&five, &ten, P, RM, &mut cc);
    assert!(
        fc2.compare(&frac(89, 100)) == Some(1) && fc2.compare(&frac(91, 100)) == Some(-1),
        "D34 {fc2:?}"
    );

    // D32: upper tail is complemented: F(5, 10) CDF(128) = 0.99999999008...,
    // above 0.9999 but below 1.
    let fc3 = frac(128, 1).f_cdf(&five, &ten, P, RM, &mut cc);
    assert!(
        fc3.compare(&frac(9999, 10000)) == Some(1) && fc3.compare(&one) == Some(-1),
        "D32 {fc3:?}"
    );

    // D39-D66: elementary kernels. Support ends are the true 0 / 1.
    assert!(m1.weibull_pdf(&two, &one, P, RM, &mut cc).is_zero(), "D39");
    assert!(m1.weibull_cdf(&two, &one, P, RM, &mut cc).is_zero(), "D41");
    assert!(
        zero.lognormal_pdf(&zero, &one, P, RM, &mut cc).is_zero(),
        "D43"
    );
    assert!(
        zero.lognormal_cdf(&zero, &one, P, RM, &mut cc).is_zero(),
        "D45"
    );
    assert!(
        INF_POS.cauchy_pdf(&zero, &one, P, RM, &mut cc).is_zero(),
        "D47"
    );
    assert!(half.pareto_pdf(&one, &two, P, RM, &mut cc).is_zero(), "D59");
    assert!(half.pareto_cdf(&one, &two, P, RM, &mut cc).is_zero(), "D61");
    assert!(m1.rayleigh_pdf(&one, P, RM, &mut cc).is_zero(), "D63");
    assert!(m1.rayleigh_cdf(&one, P, RM, &mut cc).is_zero(), "D65");

    // D40/D42: Weibull(2, 1) pdf(1) = 2/e, CDF(1) = 1 - e^-1.
    assert!(
        near(
            &one.weibull_pdf(&two, &one, P, RM, &mut cc),
            &ExactNum::mul_ref(&two, &em1, P, RM),
            200
        ),
        "D40"
    );
    assert!(
        near(
            &one.weibull_cdf(&two, &one, P, RM, &mut cc),
            &ExactNum::sub_ref(&one, &em1, P, RM),
            200
        ),
        "D42"
    );

    // D44/D46: log-normal(0, 1) pdf(e) = e^-3/2/sqrt(2 pi) in (0.08, 0.09);
    // CDF(1) = 1/2 (mu/sigma swap gives Phi(0) at sigma=1, mu=0 only if swapped
    // values coincide, so use mu=1, sigma=2: CDF(e) = Phi(0) = 1/2).
    let e = one.exp(P, RM, &mut cc);
    let lp = e.lognormal_pdf(&zero, &one, P, RM, &mut cc);
    assert!(
        lp.compare(&frac(8, 100)) == Some(1) && lp.compare(&frac(9, 100)) == Some(-1),
        "D44 {lp:?}"
    );
    assert!(
        near(&e.lognormal_cdf(&one, &two, P, RM, &mut cc), &half, 200),
        "D46"
    );

    // D48-D50: Cauchy(0, 1) pdf(0) = 1/pi in (0.31, 0.32), CDF(10) in (0.96, 0.97),
    // CDF(-10) in (0.03, 0.04).
    let cp = zero.cauchy_pdf(&zero, &one, P, RM, &mut cc);
    assert!(
        cp.compare(&frac(31, 100)) == Some(1) && cp.compare(&frac(32, 100)) == Some(-1),
        "D48 {cp:?}"
    );
    let ccdf = n(10).cauchy_cdf(&zero, &one, P, RM, &mut cc);
    assert!(
        ccdf.compare(&frac(96, 100)) == Some(1) && ccdf.compare(&frac(97, 100)) == Some(-1),
        "D49 {ccdf:?}"
    );
    let ccdf_lo = n(-10).cauchy_cdf(&zero, &one, P, RM, &mut cc);
    assert!(
        ccdf_lo.compare(&frac(3, 100)) == Some(1) && ccdf_lo.compare(&frac(4, 100)) == Some(-1),
        "D50 {ccdf_lo:?}"
    );

    // D51-D54: Laplace(0, 1) pdf(-1) = e^-1/2, pdf(0) = 1/2, CDF(-1) = e^-1/2,
    // CDF(1) = 1 - e^-1/2.
    let half_em1 = ExactNum::mul_ref(&half, &em1, P, RM);
    assert!(
        near(&m1.laplace_pdf(&zero, &one, P, RM, &mut cc), &half_em1, 200),
        "D51"
    );
    assert_eq!(
        zero.laplace_pdf(&zero, &one, P, RM, &mut cc).compare(&half),
        Some(0),
        "D52"
    );
    assert!(
        near(&m1.laplace_cdf(&zero, &one, P, RM, &mut cc), &half_em1, 200),
        "D53"
    );
    assert!(
        near(
            &one.laplace_cdf(&zero, &one, P, RM, &mut cc),
            &ExactNum::sub_ref(&one, &half_em1, P, RM),
            200
        ),
        "D54"
    );

    // D55-D58: logistic(0, 1) pdf(-1) = pdf(1) in (0.19, 0.20), pdf(0) = 1/4,
    // CDF(-1) in (0.26, 0.27), CDF(1) in (0.73, 0.74).
    let gp = m1.logistic_pdf(&zero, &one, P, RM, &mut cc);
    assert!(
        gp.compare(&frac(19, 100)) == Some(1) && gp.compare(&frac(20, 100)) == Some(-1),
        "D55 {gp:?}"
    );
    // D55 extreme: pdf(-10^19) underflows to 0 (near 0, not NaN); the sign-swapped form computes
    // exp(+10^19) = +inf and inf/inf = NaN. (At moderate z the two forms are
    // algebraically identical, so only the overflow end separates them.)
    let far = ExactNum::parse("-10000000000000000000", Radix::Dec, P, RM, &mut cc);
    assert!(
        near(&far.logistic_pdf(&zero, &one, P, RM, &mut cc), &zero, 1300),
        "D55 extreme"
    );
    assert!(
        near(
            &zero.logistic_pdf(&zero, &one, P, RM, &mut cc),
            &frac(1, 4),
            200
        ),
        "D56"
    );
    let gc_lo = m1.logistic_cdf(&zero, &one, P, RM, &mut cc);
    assert!(
        gc_lo.compare(&frac(26, 100)) == Some(1) && gc_lo.compare(&frac(27, 100)) == Some(-1),
        "D57 {gc_lo:?}"
    );
    let gc_hi = one.logistic_cdf(&zero, &one, P, RM, &mut cc);
    assert!(
        gc_hi.compare(&frac(73, 100)) == Some(1) && gc_hi.compare(&frac(74, 100)) == Some(-1),
        "D58 {gc_hi:?}"
    );

    // D60/D62: Pareto(1, 2) pdf(2) = 1/4, CDF(2) = 3/4.
    assert!(
        near(
            &two.pareto_pdf(&one, &two, P, RM, &mut cc),
            &frac(1, 4),
            200
        ),
        "D60"
    );
    assert!(
        near(
            &two.pareto_cdf(&one, &two, P, RM, &mut cc),
            &frac(3, 4),
            200
        ),
        "D62"
    );

    // D64/D66: Rayleigh(2) pdf(2) = e^-1/2, CDF(2) = 1 - e^-1/2.
    let emhalf = frac(-1, 2).exp(P, RM, &mut cc);
    assert!(
        near(
            &two.rayleigh_pdf(&two, P, RM, &mut cc),
            &ExactNum::mul_ref(&half, &emhalf, P, RM),
            200
        ),
        "D64"
    );
    assert!(
        near(
            &two.rayleigh_cdf(&two, P, RM, &mut cc),
            &ExactNum::sub_ref(&one, &emhalf, P, RM),
            200
        ),
        "D66"
    );

    // D67-D70, D79: geometric(prob=1/2) pmf(2) = 1/8, pmf(0) = 1/2, CDF(0) = 1/2,
    // CDF(2) = 7/8; prob = 1 is the mass at 0.
    assert!(
        near(&two.geometric_pmf(&half, P, RM, &mut cc), &frac(1, 8), 200),
        "D67"
    );
    assert_eq!(
        zero.geometric_pmf(&half, P, RM, &mut cc).compare(&half),
        Some(0),
        "D68"
    );
    assert!(
        near(&zero.geometric_cdf(&half, P, RM, &mut cc), &half, 200),
        "D69"
    );
    assert!(
        near(&two.geometric_cdf(&half, P, RM, &mut cc), &frac(7, 8), 200),
        "D70"
    );
    assert!(is_one(&zero.geometric_pmf(&one, P, RM, &mut cc)), "D79");
    assert!(one.geometric_pmf(&one, P, RM, &mut cc).is_zero(), "D79");

    // D71-D74, D82: negative binomial(r=2, prob=1/2) pmf(2) = 3/16, pmf(0) = 1/4,
    // CDF(2) = 11/16, CDF(0) = 1/4; r = 0 is NaN even off support.
    assert!(
        near(
            &two.negative_binomial_pmf(&two, &half, P, RM, &mut cc),
            &frac(3, 16),
            200
        ),
        "D71"
    );
    assert!(
        near(
            &zero.negative_binomial_pmf(&two, &half, P, RM, &mut cc),
            &frac(1, 4),
            200
        ),
        "D72"
    );
    assert!(
        near(
            &two.negative_binomial_cdf(&two, &half, P, RM, &mut cc),
            &frac(11, 16),
            200
        ),
        "D73"
    );
    assert!(
        near(
            &zero.negative_binomial_cdf(&two, &half, P, RM, &mut cc),
            &frac(1, 4),
            200
        ),
        "D74"
    );
    assert!(
        m1.negative_binomial_pmf(&zero, &half, P, RM, &mut cc)
            .is_nan(),
        "D82"
    );

    // D75-D78, D80-D81: hypergeometric(draws=2, successes=3, population=5)
    // pmf(1) = 3/5, CDF(1) = 7/10, pmf(3) = 0, CDF(2) = 1.
    assert!(
        near(
            &one.hypergeometric_pmf(&two, &three, &five, P, RM, &mut cc),
            &frac(3, 5),
            200
        ),
        "D75/D76"
    );
    assert!(
        near(
            &one.hypergeometric_cdf(&two, &three, &five, P, RM, &mut cc),
            &frac(7, 10),
            200
        ),
        "D77/D78"
    );
    assert!(
        three
            .hypergeometric_pmf(&two, &three, &five, P, RM, &mut cc)
            .is_zero(),
        "D80"
    );
    assert!(
        is_one(&two.hypergeometric_cdf(&two, &three, &five, P, RM, &mut cc)),
        "D81"
    );
    // D83-D98: elementary quantiles (E1). Uniform[1,3] median 2, q=1 is 3;
    // Exp(2) at q = 1 - e^-1 is 1/2, q = 1 is +inf; Weibull median forms;
    // Rayleigh(sigma) at q = 1 - e^-2 is 2*sigma; Pareto(2,1) median 4, q=0 is 2;
    // logistic quartiles -+ln 3; Laplace q=1/4 is -ln 2, q=7/8 is ln 4;
    // Cauchy q=1/8 is -(1+sqrt2), gamma scales the quartile.
    assert!(
        near(
            &half.uniform_quantile(&one, &three, P, RM, &mut cc),
            &two,
            200
        ),
        "D83"
    );
    assert!(
        near(
            &one.uniform_quantile(&one, &three, P, RM, &mut cc),
            &three,
            200
        ),
        "D84"
    );
    let q_e = ExactNum::sub_ref(&one, &em1, P, RM);
    assert!(
        near(&q_e.exponential_quantile(&two, P, RM, &mut cc), &half, 200),
        "D85"
    );
    assert!(
        one.exponential_quantile(&two, P, RM, &mut cc).is_inf(),
        "D86"
    );
    let ln2 = two.ln(P, RM, &mut cc);
    assert!(
        near(
            &half.weibull_quantile(&two, &one, P, RM, &mut cc),
            &ln2.sqrt(P, RM),
            200
        ),
        "D87"
    );
    assert!(
        near(
            &half.weibull_quantile(&one, &two, P, RM, &mut cc),
            &ExactNum::mul_ref(&two, &ln2, P, RM),
            200
        ),
        "D88"
    );
    let em2 = n(-2).exp(P, RM, &mut cc);
    let q_e2 = ExactNum::sub_ref(&one, &em2, P, RM);
    assert!(
        near(&q_e2.rayleigh_quantile(&one, P, RM, &mut cc), &two, 200),
        "D89"
    );
    assert!(
        near(&q_e2.rayleigh_quantile(&two, P, RM, &mut cc), &four, 200),
        "D90"
    );
    assert!(
        near(
            &half.pareto_quantile(&two, &one, P, RM, &mut cc),
            &four,
            200
        ),
        "D91"
    );
    assert!(
        near(&zero.pareto_quantile(&two, &one, P, RM, &mut cc), &two, 200),
        "D92"
    );
    let ln3 = three.ln(P, RM, &mut cc);
    assert!(
        near(
            &frac(1, 4).logistic_quantile(&zero, &one, P, RM, &mut cc),
            &ln3.neg_ref(),
            200
        ),
        "D93"
    );
    assert!(
        near(
            &frac(3, 4).logistic_quantile(&zero, &one, P, RM, &mut cc),
            &ln3,
            200
        ),
        "D94"
    );
    assert!(
        near(
            &frac(1, 4).laplace_quantile(&zero, &one, P, RM, &mut cc),
            &ln2.neg_ref(),
            200
        ),
        "D95"
    );
    assert!(
        near(
            &frac(7, 8).laplace_quantile(&zero, &one, P, RM, &mut cc),
            &four.ln(P, RM, &mut cc),
            200
        ),
        "D96"
    );
    let want97 = ExactNum::add_ref(&one, &two.sqrt(P, RM), P, RM).neg_ref();
    assert!(
        near(
            &frac(1, 8).cauchy_quantile(&zero, &one, P, RM, &mut cc),
            &want97,
            200
        ),
        "D97"
    );
    assert!(
        near(
            &frac(3, 4).cauchy_quantile(&zero, &two, P, RM, &mut cc),
            &two,
            200
        ),
        "D98"
    );
    // D99-D122: inverse-special quantiles (E2). Normal quartile in (0.67, 0.68),
    // sigma scales it; log-normal quartile above 1, sigma in the exponent;
    // Gamma(1, 2) at q = 1 - e^-1 is 2, Gamma(1, 1) q = 3/4 is ln 4;
    // chi-squared(2) table value 2 ln 20 at q = 19/20 and 2 ln 2 at the median;
    // Beta(2, 5) q = 3/4 in (0.35, 0.42), q = 1/4 in (0.1, 0.2), q = 1 is 1;
    // t(1) q = 3/4 is 1, t(4) q = 3/4 in (0.7, 0.8); F(5, 10) q = 3/4 in
    // (1.5, 1.7), F(1, 1) q = 3/4 in (5, 6); mu = +inf is NaN.
    let nq75 = frac(3, 4).normal_quantile(&zero, &one, P, RM, &mut cc);
    assert!(
        nq75.compare(&frac(67, 100)) == Some(1) && nq75.compare(&frac(68, 100)) == Some(-1),
        "D99/D112/D116/D117 {nq75:?}"
    );
    assert!(
        half.normal_quantile(&INF_POS, &one, P, RM, &mut cc)
            .is_nan(),
        "D100"
    );
    let lq75 = frac(3, 4).lognormal_quantile(&zero, &one, P, RM, &mut cc);
    assert!(lq75.compare(&one) == Some(1), "D101 {lq75:?}");
    assert!(
        near(&q_e.gamma_quantile(&one, &two, P, RM, &mut cc), &two, 200),
        "D102/D115"
    );
    assert!(
        near(
            &frac(3, 4).gamma_quantile(&one, &one, P, RM, &mut cc),
            &four.ln(P, RM, &mut cc),
            200
        ),
        "D103/D113"
    );
    let twenty = n(20);
    let want_chi = ExactNum::mul_ref(&two, &twenty.ln(P, RM, &mut cc), P, RM);
    assert!(
        near(
            &frac(19, 20).chi_squared_quantile(&two, P, RM, &mut cc),
            &want_chi,
            200
        ),
        "D104"
    );
    assert!(
        near(
            &half.chi_squared_quantile(&two, P, RM, &mut cc),
            &ExactNum::mul_ref(&two, &ln2, P, RM),
            200
        ),
        "D105"
    );
    assert!(
        is_one(&one.beta_quantile(&two, &five, P, RM, &mut cc)),
        "D106"
    );
    let bq75 = frac(3, 4).beta_quantile(&two, &five, P, RM, &mut cc);
    assert!(
        bq75.compare(&frac(35, 100)) == Some(1) && bq75.compare(&frac(42, 100)) == Some(-1),
        "D107/D120 {bq75:?}"
    );
    assert!(
        near(
            &frac(3, 4).student_t_quantile(&one, P, RM, &mut cc),
            &one,
            200
        ),
        "D108/D109"
    );
    let fq75 = frac(3, 4).f_quantile(&five, &n(10), P, RM, &mut cc);
    assert!(
        fq75.compare(&frac(15, 10)) == Some(1) && fq75.compare(&frac(17, 10)) == Some(-1),
        "D110/D122 {fq75:?}"
    );
    let f11 = frac(3, 4).f_quantile(&one, &one, P, RM, &mut cc);
    assert!(
        f11.compare(&five) == Some(1) && f11.compare(&n(6)) == Some(-1),
        "D111 {f11:?}"
    );
    let bq25 = frac(1, 4).beta_quantile(&two, &five, P, RM, &mut cc);
    assert!(
        bq25.compare(&frac(1, 10)) == Some(1) && bq25.compare(&frac(2, 10)) == Some(-1),
        "D114 {bq25:?}"
    );
    let nq75s2 = frac(3, 4).normal_quantile(&zero, &two, P, RM, &mut cc);
    assert!(
        nq75s2.compare(&frac(134, 100)) == Some(1) && nq75s2.compare(&frac(136, 100)) == Some(-1),
        "D118 {nq75s2:?}"
    );
    let lq75s2 = frac(3, 4).lognormal_quantile(&zero, &two, P, RM, &mut cc);
    assert!(
        lq75s2.compare(&three) == Some(1) && lq75s2.compare(&four) == Some(-1),
        "D119 {lq75s2:?}"
    );
    let tq75 = frac(3, 4).student_t_quantile(&four, P, RM, &mut cc);
    assert!(
        tq75.compare(&frac(7, 10)) == Some(1) && tq75.compare(&frac(8, 10)) == Some(-1),
        "D121 {tq75:?}"
    );
    // D123-D140: discrete quantiles (E3), smallest k with CDF(k) >= q.
    // Poisson(100) median 100, Binomial(10, 3/10) median 3, geometric(1/4)
    // q = 7/8 is 7, NB(2, 1/2) q = 11/16 is 2, hypergeometric support 2..=3,
    // geometric(1/2) q = 1/2 is the exact boundary 0, Binomial(100, 1/2)
    // q = 1/128 is 38; invalid parameters stay NaN.
    assert!(one.poisson_quantile(&one, P, RM, &mut cc).is_inf(), "D123");
    assert_eq!(
        half.poisson_quantile(&n(100), P, RM, &mut cc)
            .compare(&n(100)),
        Some(0),
        "D124"
    );
    assert_eq!(
        one.binomial_quantile(&n(10), &frac(3, 4), P, RM, &mut cc)
            .compare(&n(10)),
        Some(0),
        "D125"
    );
    assert_eq!(
        half.binomial_quantile(&n(10), &frac(3, 10), P, RM, &mut cc)
            .compare(&three),
        Some(0),
        "D126"
    );
    assert!(
        half.geometric_quantile(&zero, P, RM, &mut cc).is_inf(),
        "D127"
    );
    assert_eq!(
        frac(7, 8)
            .geometric_quantile(&frac(1, 4), P, RM, &mut cc)
            .compare(&n(7)),
        Some(0),
        "D128"
    );
    assert_eq!(
        frac(11, 16)
            .negative_binomial_quantile(&two, &half, P, RM, &mut cc)
            .compare(&two),
        Some(0),
        "D129"
    );
    assert!(
        half.negative_binomial_quantile(&two, &one, P, RM, &mut cc)
            .is_zero(),
        "D130"
    );
    assert_eq!(
        zero.hypergeometric_quantile(&four, &three, &five, P, RM, &mut cc)
            .compare(&two),
        Some(0),
        "D131"
    );
    assert_eq!(
        one.hypergeometric_quantile(&four, &three, &five, P, RM, &mut cc)
            .compare(&three),
        Some(0),
        "D132"
    );
    assert!(
        half.geometric_quantile(&half, P, RM, &mut cc).is_zero(),
        "D133"
    );
    assert_eq!(
        half.poisson_quantile(&one, P, RM, &mut cc).compare(&one),
        Some(0),
        "D134"
    );
    assert_eq!(
        frac(1, 128)
            .binomial_quantile(&n(100), &half, P, RM, &mut cc)
            .compare(&n(38)),
        Some(0),
        "D135"
    );
    assert!(half.poisson_quantile(&m1, P, RM, &mut cc).is_nan(), "D136");
    assert!(
        half.binomial_quantile(&half, &half, P, RM, &mut cc)
            .is_nan(),
        "D137"
    );
    assert!(
        half.geometric_quantile(&two, P, RM, &mut cc).is_nan(),
        "D138"
    );
    assert!(
        half.negative_binomial_quantile(&zero, &half, P, RM, &mut cc)
            .is_nan(),
        "D139"
    );
    assert!(
        half.hypergeometric_quantile(&two, &n(10), &five, P, RM, &mut cc)
            .is_nan(),
        "D140"
    );
    // D141-D160: multivariate slice 1 (MVN + Dirichlet pdf/log-pdf).
    // MVN identity at the mean is 1/(2*pi), log form -ln(2*pi); correlated and
    // diagonal rows pin the Cholesky recurrence, forward solve, quadratic form,
    // log-det and dimension factors against the mpmath goldens' bands.
    let mvn = |x: &[ExactNum], mean: &[ExactNum], cov: &[ExactNum], cc: &mut Consts| {
        ExactNum::multivariate_normal_pdf(x, mean, cov, P, RM, cc)
    };
    let mvn_log = |x: &[ExactNum], mean: &[ExactNum], cov: &[ExactNum], cc: &mut Consts| {
        ExactNum::multivariate_normal_log_pdf(x, mean, cov, P, RM, cc)
    };
    let dir = |x: &[ExactNum], alpha: &[ExactNum], cc: &mut Consts| {
        ExactNum::dirichlet_pdf(x, alpha, P, RM, cc)
    };
    let dir_log = |x: &[ExactNum], alpha: &[ExactNum], cc: &mut Consts| {
        ExactNum::dirichlet_log_pdf(x, alpha, P, RM, cc)
    };
    let origin = || [n(0), n(0)];
    let ident = || [n(1), n(0), n(0), n(1)];
    let mvn0 = mvn(&origin(), &origin(), &ident(), &mut cc);
    assert!(
        mvn0.compare(&frac(15, 100)) == Some(1) && mvn0.compare(&frac(17, 100)) == Some(-1),
        "D147/D159 {mvn0:?}"
    );
    let corr = || [n(2), frac(1, 2), frac(1, 2), n(1)];
    let mvn_corr = mvn_log(&[n(1), frac(1, 2)], &origin(), &corr(), &mut cc);
    assert!(
        mvn_corr.compare(&frac(-25, 10)) == Some(1) && mvn_corr.compare(&frac(-23, 10)) == Some(-1),
        "D143/D144/D145/D146 {mvn_corr:?}"
    );
    let mvn_mean = mvn(
        &[n(1), n(-1)],
        &[frac(1, 2), frac(1, 4)],
        &[n(4), n(1), n(1), n(2)],
        &mut cc,
    );
    assert!(
        mvn_mean.compare(&frac(3, 100)) == Some(1) && mvn_mean.compare(&frac(4, 100)) == Some(-1),
        "D148 {mvn_mean:?}"
    );
    assert!(
        mvn(
            &origin(),
            &origin(),
            &[n(1), frac(1, 2), frac(1, 4), n(1)],
            &mut cc
        )
        .is_nan(),
        "D141"
    );
    assert!(
        mvn(&origin(), &origin(), &[n(1), n(1), n(1), n(1)], &mut cc).is_nan(),
        "D142"
    );
    assert!(
        mvn(&[INF_POS, n(0)], &origin(), &ident(), &mut cc).is_zero(),
        "D149"
    );
    assert!(mvn(&[n(0)], &[n(0)], &[n(1)], &mut cc).is_nan(), "D150");
    // Dirichlet: (1,1,1) is the constant 2, (2,2) at halves is 3/2, log form
    // of (2,3,4) at (1/2,1/4,1/4) is in (0.49, 0.50) per the mpmath golden.
    let ones3 = || [n(1), n(1), n(1)];
    let dir_const = dir(&[frac(1, 2), frac(1, 4), frac(1, 4)], &ones3(), &mut cc);
    assert!(near(&dir_const, &two, 200), "D152/D154/D155 {dir_const:?}");
    let dir_log_val = dir_log(
        &[frac(1, 2), frac(1, 4), frac(1, 4)],
        &[n(2), n(3), n(4)],
        &mut cc,
    );
    assert!(
        dir_log_val.compare(&frac(49, 100)) == Some(1)
            && dir_log_val.compare(&frac(50, 100)) == Some(-1),
        "D160 {dir_log_val:?}"
    );
    assert!(
        dir(
            &[frac(1, 2), frac(1, 2), frac(1, 4)],
            &[n(0), n(1), n(1)],
            &mut cc
        )
        .is_nan(),
        "D151"
    );
    assert!(
        dir(&[frac(-1, 2), frac(3, 4), frac(3, 4)], &ones3(), &mut cc).is_zero(),
        "D153"
    );
    assert!(
        dir(&[n(0), n(1)], &[frac(1, 2), n(1)], &mut cc).is_inf(),
        "D156"
    );
    assert!(dir(&[n(0), n(1)], &[n(2), n(1)], &mut cc).is_zero(), "D157");
    assert!(dir(&[n(1)], &[n(1)], &mut cc).is_nan(), "D158");
    // D161-D180: Wishart pdf/log-pdf. Identity scale at nu = 3, x = I is
    // exp(-1)/(4 pi) in (0.029, 0.030), log form in (-3.54, -3.53); the
    // correlated rows pin the determinant exponent, trace solves, scale
    // log-det, ln2 / pi / ln_gamma factors against the mpmath goldens' bands.
    let wish = |x: &[ExactNum], nu: &ExactNum, scale: &[ExactNum], cc: &mut Consts| {
        ExactNum::wishart_pdf(x, nu, scale, P, RM, cc)
    };
    let wish_log = |x: &[ExactNum], nu: &ExactNum, scale: &[ExactNum], cc: &mut Consts| {
        ExactNum::wishart_log_pdf(x, nu, scale, P, RM, cc)
    };
    let wish_id = wish(&ident(), &n(3), &ident(), &mut cc);
    assert!(
        wish_id.compare(&frac(29, 1000)) == Some(1) && wish_id.compare(&frac(30, 1000)) == Some(-1),
        "D170/D171/D172/D173/D177 {wish_id:?}"
    );
    let wish_id_log = wish_log(&ident(), &n(3), &ident(), &mut cc);
    assert!(
        wish_id_log.compare(&frac(-354, 100)) == Some(1)
            && wish_id_log.compare(&frac(-353, 100)) == Some(-1),
        "D178 {wish_id_log:?}"
    );
    let wish_corr = wish_log(&corr(), &n(5), &ident(), &mut cc);
    assert!(
        wish_corr.compare(&frac(-527, 100)) == Some(1)
            && wish_corr.compare(&frac(-526, 100)) == Some(-1),
        "D167/D168 {wish_corr:?}"
    );
    let wish_scale = wish(&corr(), &frac(9, 2), &corr(), &mut cc);
    assert!(
        wish_scale.compare(&frac(38, 10000)) == Some(1)
            && wish_scale.compare(&frac(39, 10000)) == Some(-1),
        "D169/D174/D175/D180 {wish_scale:?}"
    );
    assert!(
        wish(&ident(), &n(3), &[n(1), half, n(0), n(1)], &mut cc).is_nan(),
        "D161"
    );
    assert!(wish(&ident(), &one, &ident(), &mut cc).is_nan(), "D162");
    let singular = || [n(1), n(1), n(1), n(1)];
    assert!(
        wish(&singular(), &frac(5, 2), &ident(), &mut cc).is_inf(),
        "D163"
    );
    assert!(
        wish(&singular(), &n(4), &ident(), &mut cc).is_zero(),
        "D164"
    );
    assert!(
        wish(&[n(0), n(1), n(1), n(0)], &frac(5, 2), &ident(), &mut cc).is_zero(),
        "D165/D179"
    );
    assert!(
        wish(&[n(2), n(1), n(0), n(2)], &n(3), &ident(), &mut cc).is_zero(),
        "D166"
    );
    assert!(wish(&[n(1)], &n(3), &[n(1)], &mut cc).is_nan(), "D176");
    Ok(())
}
