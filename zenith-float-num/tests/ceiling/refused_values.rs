//! A value refused at construction (precision outside `MIN_PRECISION..=MAX_PRECISION`) is a 1×1 array holding
//! `NaN(InvalidArgument)` with stored precision 0, or a polynomial whose one coefficient is that NaN. Every operation on
//! such a value, at a valid precision, refuses at once instead of computing: the `NaN(InvalidArgument)` propagates, or an
//! operation that returns `Option` returns `None`.

use crate::precision_ceiling::show;
use zenith_float_num::{
    Consts, Error, ExactNum, ExactNumArray, ExactNumPoly, RoundingMode, MAX_PRECISION,
};

#[test]
fn every_op_on_a_refused_array_or_polynomial_refuses_at_once() -> Result<(), Error> {
    let mut cc = Consts::new()?;
    let x = ExactNum::from_u8(3, 128);
    let arr = ExactNumArray::from_values(MAX_PRECISION + 1, core::slice::from_ref(&x));
    let poly = ExactNumPoly::from_coeffs(
        MAX_PRECISION + 1,
        RoundingMode::ToEven,
        core::slice::from_ref(&x),
    );
    assert_eq!((arr.precision(), arr.len()), (0, 1));
    assert_eq!(
        arr.get(0).map(ExactNum::err),
        Some(Some(Error::InvalidArgument))
    );
    assert_eq!(poly.precision(), 0);
    assert_eq!(
        poly.coeffs().iter().map(ExactNum::err).collect::<Vec<_>>(),
        [Some(Error::InvalidArgument)]
    );
    let t0 = std::time::Instant::now();
    let results: Vec<(&str, String)> = vec![
        (
            "ExactNumArray::acos",
            show(&arr.acos(128, RoundingMode::ToEven, &mut cc)),
        ),
        (
            "ExactNumArray::acosh",
            show(&arr.acosh(128, RoundingMode::ToEven, &mut cc)),
        ),
        (
            "ExactNumArray::ai",
            show(&arr.ai(128, RoundingMode::ToEven, &mut cc)),
        ),
        (
            "ExactNumArray::asin",
            show(&arr.asin(128, RoundingMode::ToEven, &mut cc)),
        ),
        (
            "ExactNumArray::asinh",
            show(&arr.asinh(128, RoundingMode::ToEven, &mut cc)),
        ),
        (
            "ExactNumArray::assoc_legendre_p",
            show(&arr.assoc_legendre_p(2, 1, 128, RoundingMode::ToEven)),
        ),
        (
            "ExactNumArray::atan",
            show(&arr.atan(128, RoundingMode::ToEven, &mut cc)),
        ),
        (
            "ExactNumArray::atan2",
            show(&arr.atan2(&x, 128, RoundingMode::ToEven, &mut cc)),
        ),
        (
            "ExactNumArray::atanh",
            show(&arr.atanh(128, RoundingMode::ToEven, &mut cc)),
        ),
        (
            "ExactNumArray::bessel_i",
            show(&arr.bessel_i(&x, 128, RoundingMode::ToEven, &mut cc)),
        ),
        (
            "ExactNumArray::bessel_j",
            show(&arr.bessel_j(2, 128, RoundingMode::ToEven, &mut cc)),
        ),
        (
            "ExactNumArray::bessel_j_nu",
            show(&arr.bessel_j_nu(&x, 128, RoundingMode::ToEven, &mut cc)),
        ),
        (
            "ExactNumArray::bessel_k",
            show(&arr.bessel_k(&x, 128, RoundingMode::ToEven, &mut cc)),
        ),
        (
            "ExactNumArray::bessel_y",
            show(&arr.bessel_y(&x, 128, RoundingMode::ToEven, &mut cc)),
        ),
        (
            "ExactNumArray::betainc",
            show(&arr.betainc(&x, &x, 128, RoundingMode::ToEven, &mut cc)),
        ),
        (
            "ExactNumArray::bi",
            show(&arr.bi(128, RoundingMode::ToEven, &mut cc)),
        ),
        (
            "ExactNumArray::cbrt",
            show(&arr.cbrt(128, RoundingMode::ToEven)),
        ),
        (
            "ExactNumArray::ci",
            show(&arr.ci(128, RoundingMode::ToEven, &mut cc)),
        ),
        (
            "ExactNumArray::cos",
            show(&arr.cos(128, RoundingMode::ToEven, &mut cc)),
        ),
        (
            "ExactNumArray::cosh",
            show(&arr.cosh(128, RoundingMode::ToEven, &mut cc)),
        ),
        (
            "ExactNumArray::digamma",
            show(&arr.digamma(128, RoundingMode::ToEven, &mut cc)),
        ),
        (
            "ExactNumArray::ei",
            show(&arr.ei(128, RoundingMode::ToEven, &mut cc)),
        ),
        (
            "ExactNumArray::eigen_decomp",
            show(&arr.eigen_decomp(128, RoundingMode::ToEven)),
        ),
        (
            "ExactNumArray::elliptic_e",
            show(&arr.elliptic_e(&x, 128, RoundingMode::ToEven, &mut cc)),
        ),
        (
            "ExactNumArray::elliptic_e_complete",
            show(&arr.elliptic_e_complete(128, RoundingMode::ToEven, &mut cc)),
        ),
        (
            "ExactNumArray::elliptic_f",
            show(&arr.elliptic_f(&x, 128, RoundingMode::ToEven, &mut cc)),
        ),
        (
            "ExactNumArray::elliptic_k",
            show(&arr.elliptic_k(128, RoundingMode::ToEven, &mut cc)),
        ),
        (
            "ExactNumArray::elliptic_pi",
            show(&arr.elliptic_pi(&x, &x, 128, RoundingMode::ToEven, &mut cc)),
        ),
        (
            "ExactNumArray::elliptic_pi_complete",
            show(&arr.elliptic_pi_complete(&x, 128, RoundingMode::ToEven, &mut cc)),
        ),
        (
            "ExactNumArray::erf",
            show(&arr.erf(128, RoundingMode::ToEven, &mut cc)),
        ),
        (
            "ExactNumArray::erfc",
            show(&arr.erfc(128, RoundingMode::ToEven, &mut cc)),
        ),
        (
            "ExactNumArray::exp",
            show(&arr.exp(128, RoundingMode::ToEven, &mut cc)),
        ),
        (
            "ExactNumArray::exp10",
            show(&arr.exp10(128, RoundingMode::ToEven, &mut cc)),
        ),
        (
            "ExactNumArray::exp2",
            show(&arr.exp2(128, RoundingMode::ToEven, &mut cc)),
        ),
        (
            "ExactNumArray::expm1",
            show(&arr.expm1(128, RoundingMode::ToEven, &mut cc)),
        ),
        (
            "ExactNumArray::fft",
            show(&arr.fft(128, RoundingMode::ToEven, &mut cc)),
        ),
        (
            "ExactNumArray::fft_with_max_points",
            show(&arr.fft_with_max_points(16, 128, RoundingMode::ToEven, &mut cc)),
        ),
        (
            "ExactNumArray::fresnel_c",
            show(&arr.fresnel_c(128, RoundingMode::ToEven, &mut cc)),
        ),
        (
            "ExactNumArray::fresnel_s",
            show(&arr.fresnel_s(128, RoundingMode::ToEven, &mut cc)),
        ),
        (
            "ExactNumArray::gamma",
            show(&arr.gamma(128, RoundingMode::ToEven, &mut cc)),
        ),
        (
            "ExactNumArray::gammainc",
            show(&arr.gammainc(&x, 128, RoundingMode::ToEven, &mut cc)),
        ),
        (
            "ExactNumArray::gammainc_upper",
            show(&arr.gammainc_upper(&x, 128, RoundingMode::ToEven, &mut cc)),
        ),
        (
            "ExactNumArray::hypergeom_2f1",
            show(&arr.hypergeom_2f1(&x, &x, &x, 128, RoundingMode::ToEven, &mut cc)),
        ),
        (
            "ExactNumArray::hypot",
            show(&arr.hypot(&x, 128, RoundingMode::ToEven)),
        ),
        (
            "ExactNumArray::ifft",
            show(&arr.ifft(128, RoundingMode::ToEven, &mut cc)),
        ),
        (
            "ExactNumArray::ifft_with_max_points",
            show(&arr.ifft_with_max_points(16, 128, RoundingMode::ToEven, &mut cc)),
        ),
        (
            "ExactNumArray::jacobi_am",
            show(&arr.jacobi_am(&x, 128, RoundingMode::ToEven, &mut cc)),
        ),
        (
            "ExactNumArray::jacobi_cd",
            show(&arr.jacobi_cd(&x, 128, RoundingMode::ToEven, &mut cc)),
        ),
        (
            "ExactNumArray::jacobi_cn",
            show(&arr.jacobi_cn(&x, 128, RoundingMode::ToEven, &mut cc)),
        ),
        (
            "ExactNumArray::jacobi_cs",
            show(&arr.jacobi_cs(&x, 128, RoundingMode::ToEven, &mut cc)),
        ),
        (
            "ExactNumArray::jacobi_dc",
            show(&arr.jacobi_dc(&x, 128, RoundingMode::ToEven, &mut cc)),
        ),
        (
            "ExactNumArray::jacobi_dn",
            show(&arr.jacobi_dn(&x, 128, RoundingMode::ToEven, &mut cc)),
        ),
        (
            "ExactNumArray::jacobi_ds",
            show(&arr.jacobi_ds(&x, 128, RoundingMode::ToEven, &mut cc)),
        ),
        (
            "ExactNumArray::jacobi_nc",
            show(&arr.jacobi_nc(&x, 128, RoundingMode::ToEven, &mut cc)),
        ),
        (
            "ExactNumArray::jacobi_nd",
            show(&arr.jacobi_nd(&x, 128, RoundingMode::ToEven, &mut cc)),
        ),
        (
            "ExactNumArray::jacobi_ns",
            show(&arr.jacobi_ns(&x, 128, RoundingMode::ToEven, &mut cc)),
        ),
        (
            "ExactNumArray::jacobi_sc",
            show(&arr.jacobi_sc(&x, 128, RoundingMode::ToEven, &mut cc)),
        ),
        (
            "ExactNumArray::jacobi_sd",
            show(&arr.jacobi_sd(&x, 128, RoundingMode::ToEven, &mut cc)),
        ),
        (
            "ExactNumArray::jacobi_sn",
            show(&arr.jacobi_sn(&x, 128, RoundingMode::ToEven, &mut cc)),
        ),
        (
            "ExactNumArray::legendre_p",
            show(&arr.legendre_p(2, 128, RoundingMode::ToEven)),
        ),
        (
            "ExactNumArray::li",
            show(&arr.li(128, RoundingMode::ToEven, &mut cc)),
        ),
        (
            "ExactNumArray::ln",
            show(&arr.ln(128, RoundingMode::ToEven, &mut cc)),
        ),
        (
            "ExactNumArray::ln_gamma",
            show(&arr.ln_gamma(128, RoundingMode::ToEven, &mut cc)),
        ),
        (
            "ExactNumArray::log",
            show(&arr.log(&x, 128, RoundingMode::ToEven, &mut cc)),
        ),
        (
            "ExactNumArray::log10",
            show(&arr.log10(128, RoundingMode::ToEven, &mut cc)),
        ),
        (
            "ExactNumArray::log1p",
            show(&arr.log1p(128, RoundingMode::ToEven, &mut cc)),
        ),
        (
            "ExactNumArray::log2",
            show(&arr.log2(128, RoundingMode::ToEven, &mut cc)),
        ),
        (
            "ExactNumArray::lu_decomp",
            show(&arr.lu_decomp(128, RoundingMode::ToEven)),
        ),
        (
            "ExactNumArray::nth_root",
            show(&arr.nth_root(2, 128, RoundingMode::ToEven)),
        ),
        (
            "ExactNumArray::pow",
            show(&arr.pow(&x, 128, RoundingMode::ToEven, &mut cc)),
        ),
        (
            "ExactNumArray::powi",
            show(&arr.powi(2, 128, RoundingMode::ToEven)),
        ),
        (
            "ExactNumArray::powsi",
            show(&arr.powsi(2, 128, RoundingMode::ToEven)),
        ),
        (
            "ExactNumArray::qr_decomp",
            show(&arr.qr_decomp(128, RoundingMode::ToEven)),
        ),
        (
            "ExactNumArray::reciprocal",
            show(&arr.reciprocal(128, RoundingMode::ToEven)),
        ),
        (
            "ExactNumArray::rem_pi",
            show(&arr.rem_pi(128, RoundingMode::ToEven, &mut cc)),
        ),
        (
            "ExactNumArray::si",
            show(&arr.si(128, RoundingMode::ToEven, &mut cc)),
        ),
        (
            "ExactNumArray::sin",
            show(&arr.sin(128, RoundingMode::ToEven, &mut cc)),
        ),
        (
            "ExactNumArray::sin_cos",
            show(&arr.sin_cos(128, RoundingMode::ToEven, &mut cc)),
        ),
        (
            "ExactNumArray::sinh",
            show(&arr.sinh(128, RoundingMode::ToEven, &mut cc)),
        ),
        (
            "ExactNumArray::sinh_cosh",
            show(&arr.sinh_cosh(128, RoundingMode::ToEven, &mut cc)),
        ),
        (
            "ExactNumArray::sqrt",
            show(&arr.sqrt(128, RoundingMode::ToEven)),
        ),
        (
            "ExactNumArray::svd_decomp",
            show(&arr.svd_decomp(128, RoundingMode::ToEven)),
        ),
        (
            "ExactNumArray::tan",
            show(&arr.tan(128, RoundingMode::ToEven, &mut cc)),
        ),
        (
            "ExactNumArray::tanh",
            show(&arr.tanh(128, RoundingMode::ToEven, &mut cc)),
        ),
        (
            "ExactNumPoly::add",
            show(&poly.add(&poly, 128, RoundingMode::ToEven)),
        ),
        (
            "ExactNumPoly::companion_matrix",
            show(&poly.companion_matrix(128, RoundingMode::ToEven)),
        ),
        (
            "ExactNumPoly::compose",
            show(&poly.compose(&poly, 128, RoundingMode::ToEven, &mut cc)),
        ),
        (
            "ExactNumPoly::derivative",
            show(&poly.derivative(128, RoundingMode::ToEven)),
        ),
        (
            "ExactNumPoly::div_rem",
            show(&poly.div_rem(&poly, 128, RoundingMode::ToEven)),
        ),
        (
            "ExactNumPoly::eval",
            show(&poly.eval(&x, 128, RoundingMode::ToEven, &mut cc)),
        ),
        (
            "ExactNumPoly::gcd",
            show(&poly.gcd(&poly, 128, RoundingMode::ToEven)),
        ),
        (
            "ExactNumPoly::integral",
            show(&poly.integral(128, RoundingMode::ToEven)),
        ),
        (
            "ExactNumPoly::mul",
            show(&poly.mul(&poly, 128, RoundingMode::ToEven)),
        ),
        (
            "ExactNumPoly::roots_real",
            show(&poly.roots_real(128, RoundingMode::ToEven, &mut cc)),
        ),
        (
            "ExactNumPoly::sub",
            show(&poly.sub(&poly, 128, RoundingMode::ToEven)),
        ),
    ];
    assert!(
        zenith_float_testkit::test_time::within(t0.elapsed(), std::time::Duration::from_secs(1)),
        "the {} operations on refused values took {:?}",
        results.len(),
        t0.elapsed()
    );
    let computed: Vec<String> = results
        .iter()
        .filter(|(_, s)| !(s.contains("InvalidArgument") || s == "None"))
        .map(|(n, s)| format!("{n}: {}", s.chars().take(120).collect::<String>()))
        .collect();
    assert!(
        computed.is_empty(),
        "{} operations did not refuse:\n{}",
        computed.len(),
        computed.join("\n")
    );
    Ok(())
}
