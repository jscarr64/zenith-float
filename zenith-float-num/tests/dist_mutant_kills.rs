//! Mutation kill rows for the dist domain contract and Slice A kernels.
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
    Ok(())
}
