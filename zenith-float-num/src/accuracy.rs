//! Accuracy class of each public numeric function.
//!
//! The class is a documentation contract. It does not change rounding.
//! `tests/accuracy_table.rs` fails when a public numeric function is missing
//! or its rustdoc line disagrees with this table.

use alloc::format;
use alloc::string::String;

/// How far a public numeric function promises to agree with the true value.
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub enum Accuracy {
    /// Limb-identical to the correctly rounded result, in every rounding mode.
    CorrectlyRounded,
    /// At most one ulp from the correctly rounded result.
    Faithful,
    /// At most `lost_bits` away from the true value. The rustdoc states the number.
    WorkingPrecision {
        /// Bits the result may lose relative to a full-word rounding.
        lost_bits: u32,
    },
    /// The returned radius or error field contains the true value.
    ///
    /// `Ball` radii and `GkResult::abs_err_est` are enclosures. The
    /// Gauss–Kronrod field is a conservative error estimate, validated against oracles.
    Enclosure,
    /// Correctly rounded outside the disk of singularities; unspecified inside the disk.
    CorrectlyRoundedOutsideDisk,
    /// Returns in time, stays in the documented domain, and has the right sign
    /// and at least two correct decimal digits. Not a rounding promise.
    Unspecified,
}

impl Accuracy {
    /// The rustdoc sentence this class requires.
    pub fn doc_line(self) -> String {
        match self {
            Accuracy::CorrectlyRounded => String::from("Accuracy: correctly-rounded"),
            Accuracy::Faithful => String::from("Accuracy: faithful"),
            Accuracy::WorkingPrecision { lost_bits } => {
                format!("Accuracy: working-precision, {lost_bits} bits")
            }
            Accuracy::Enclosure => String::from("Accuracy: enclosure"),
            Accuracy::CorrectlyRoundedOutsideDisk => String::from(
                "Accuracy: correctly-rounded outside the disk; unspecified inside the disk",
            ),
            Accuracy::Unspecified => String::from("Accuracy: unspecified"),
        }
    }
}

/// Path (`Type::method` or `Type::field`) to its accuracy class.
pub const ACCURACY: &[(&str, Accuracy)] = &[
    (
        "<free>::cubic_spline_derivative",
        Accuracy::WorkingPrecision { lost_bits: 32 },
    ),
    (
        "<free>::cubic_spline_eval",
        Accuracy::WorkingPrecision { lost_bits: 32 },
    ),
    (
        "<free>::lagrange_eval",
        Accuracy::WorkingPrecision { lost_bits: 32 },
    ),
    (
        "<free>::linear_interp",
        Accuracy::WorkingPrecision { lost_bits: 32 },
    ),
    (
        "<free>::nearest_interp",
        Accuracy::WorkingPrecision { lost_bits: 32 },
    ),
    ("Ball::rad", Accuracy::Enclosure),
    ("ComplexBall::rad", Accuracy::Enclosure),
    ("ExactComplex::abs", Accuracy::CorrectlyRounded),
    ("ExactComplex::acos", Accuracy::CorrectlyRounded),
    ("ExactComplex::acosh", Accuracy::CorrectlyRounded),
    ("ExactComplex::add", Accuracy::CorrectlyRounded),
    ("ExactComplex::add_ref", Accuracy::CorrectlyRounded),
    ("ExactComplex::ai", Accuracy::CorrectlyRounded),
    ("ExactComplex::arg", Accuracy::CorrectlyRounded),
    ("ExactComplex::asin", Accuracy::CorrectlyRounded),
    ("ExactComplex::asinh", Accuracy::CorrectlyRounded),
    ("ExactComplex::atan", Accuracy::CorrectlyRounded),
    ("ExactComplex::atanh", Accuracy::CorrectlyRounded),
    ("ExactComplex::bessel_i", Accuracy::CorrectlyRounded),
    ("ExactComplex::bessel_j_nu", Accuracy::CorrectlyRounded),
    ("ExactComplex::bessel_k", Accuracy::CorrectlyRounded),
    ("ExactComplex::bessel_y", Accuracy::CorrectlyRounded),
    ("ExactComplex::bi", Accuracy::CorrectlyRounded),
    ("ExactComplex::cbrt", Accuracy::CorrectlyRounded),
    ("ExactComplex::ci", Accuracy::CorrectlyRounded),
    ("ExactComplex::cos", Accuracy::CorrectlyRounded),
    ("ExactComplex::cosh", Accuracy::CorrectlyRounded),
    ("ExactComplex::digamma", Accuracy::CorrectlyRounded),
    ("ExactComplex::div", Accuracy::CorrectlyRounded),
    ("ExactComplex::ei", Accuracy::CorrectlyRounded),
    ("ExactComplex::elliptic_e", Accuracy::CorrectlyRounded),
    (
        "ExactComplex::elliptic_e_complete",
        Accuracy::CorrectlyRounded,
    ),
    ("ExactComplex::elliptic_f", Accuracy::CorrectlyRounded),
    ("ExactComplex::elliptic_k", Accuracy::CorrectlyRounded),
    ("ExactComplex::elliptic_pi", Accuracy::CorrectlyRounded),
    (
        "ExactComplex::elliptic_pi_complete",
        Accuracy::CorrectlyRounded,
    ),
    ("ExactComplex::erf", Accuracy::CorrectlyRounded),
    ("ExactComplex::erfc", Accuracy::CorrectlyRounded),
    ("ExactComplex::exp", Accuracy::CorrectlyRounded),
    ("ExactComplex::exp10", Accuracy::CorrectlyRounded),
    ("ExactComplex::exp2", Accuracy::CorrectlyRounded),
    ("ExactComplex::expm1", Accuracy::CorrectlyRounded),
    ("ExactComplex::fma", Accuracy::CorrectlyRounded),
    ("ExactComplex::fresnel_c", Accuracy::CorrectlyRounded),
    ("ExactComplex::fresnel_s", Accuracy::CorrectlyRounded),
    ("ExactComplex::gamma", Accuracy::CorrectlyRounded),
    ("ExactComplex::hypergeom_2f1", Accuracy::CorrectlyRounded),
    ("ExactComplex::hypot", Accuracy::CorrectlyRounded),
    ("ExactComplex::ldexp", Accuracy::CorrectlyRounded),
    ("ExactComplex::li", Accuracy::CorrectlyRounded),
    ("ExactComplex::ln", Accuracy::CorrectlyRounded),
    ("ExactComplex::ln_gamma", Accuracy::CorrectlyRounded),
    ("ExactComplex::log", Accuracy::CorrectlyRounded),
    ("ExactComplex::log10", Accuracy::CorrectlyRounded),
    ("ExactComplex::log1p", Accuracy::CorrectlyRounded),
    ("ExactComplex::log2", Accuracy::CorrectlyRounded),
    ("ExactComplex::logb", Accuracy::CorrectlyRounded),
    ("ExactComplex::mul", Accuracy::CorrectlyRounded),
    ("ExactComplex::mul_add", Accuracy::CorrectlyRounded),
    ("ExactComplex::nth_root", Accuracy::CorrectlyRounded),
    ("ExactComplex::pow", Accuracy::CorrectlyRounded),
    ("ExactComplex::reciprocal", Accuracy::CorrectlyRounded),
    ("ExactComplex::scalb", Accuracy::CorrectlyRounded),
    ("ExactComplex::set_precision", Accuracy::CorrectlyRounded),
    ("ExactComplex::si", Accuracy::CorrectlyRounded),
    ("ExactComplex::sin", Accuracy::CorrectlyRounded),
    ("ExactComplex::sinh", Accuracy::CorrectlyRounded),
    (
        "ExactComplex::spherical_harmonic_y",
        Accuracy::WorkingPrecision { lost_bits: 32 },
    ),
    ("ExactComplex::sqrt", Accuracy::CorrectlyRounded),
    ("ExactComplex::sub", Accuracy::CorrectlyRounded),
    ("ExactComplex::sub_ref", Accuracy::CorrectlyRounded),
    ("ExactComplex::tan", Accuracy::CorrectlyRounded),
    ("ExactComplex::tanh", Accuracy::CorrectlyRounded),
    (
        "ExactComplex::wright_omega",
        Accuracy::WorkingPrecision { lost_bits: 32 },
    ),
    ("ExactNum::abs", Accuracy::CorrectlyRounded),
    ("ExactNum::acos", Accuracy::CorrectlyRounded),
    ("ExactNum::acosh", Accuracy::CorrectlyRounded),
    ("ExactNum::add", Accuracy::CorrectlyRounded),
    ("ExactNum::add_full_prec", Accuracy::CorrectlyRounded),
    ("ExactNum::ai", Accuracy::CorrectlyRounded),
    ("ExactNum::ai_prime", Accuracy::CorrectlyRounded),
    ("ExactNum::anger_j", Accuracy::Unspecified),
    ("ExactNum::asin", Accuracy::CorrectlyRounded),
    ("ExactNum::asinh", Accuracy::CorrectlyRounded),
    (
        "ExactNum::assoc_legendre_p",
        Accuracy::WorkingPrecision { lost_bits: 32 },
    ),
    ("ExactNum::atan", Accuracy::CorrectlyRounded),
    ("ExactNum::atan2", Accuracy::CorrectlyRounded),
    ("ExactNum::atanh", Accuracy::CorrectlyRounded),
    ("ExactNum::barnes_g", Accuracy::Unspecified),
    ("ExactNum::bessel_i", Accuracy::CorrectlyRounded),
    ("ExactNum::bessel_j", Accuracy::CorrectlyRounded),
    ("ExactNum::bessel_j_nu", Accuracy::CorrectlyRounded),
    ("ExactNum::bessel_k", Accuracy::CorrectlyRounded),
    ("ExactNum::bessel_y", Accuracy::CorrectlyRounded),
    ("ExactNum::betainc", Accuracy::CorrectlyRounded),
    ("ExactNum::bi", Accuracy::CorrectlyRounded),
    ("ExactNum::bi_prime", Accuracy::CorrectlyRounded),
    ("ExactNum::carlson_rc", Accuracy::CorrectlyRounded),
    ("ExactNum::carlson_rd", Accuracy::CorrectlyRounded),
    ("ExactNum::carlson_rf", Accuracy::CorrectlyRounded),
    ("ExactNum::carlson_rj", Accuracy::CorrectlyRounded),
    ("ExactNum::cbrt", Accuracy::CorrectlyRounded),
    ("ExactNum::ceil", Accuracy::CorrectlyRounded),
    (
        "ExactNum::chebyshev_t",
        Accuracy::WorkingPrecision { lost_bits: 32 },
    ),
    (
        "ExactNum::chebyshev_u",
        Accuracy::WorkingPrecision { lost_bits: 32 },
    ),
    ("ExactNum::ci", Accuracy::CorrectlyRounded),
    ("ExactNum::clausen_cl2", Accuracy::Unspecified),
    ("ExactNum::clausen_cl3", Accuracy::Unspecified),
    ("ExactNum::clebsch_gordan", Accuracy::CorrectlyRounded),
    ("ExactNum::copysign", Accuracy::CorrectlyRounded),
    ("ExactNum::cos", Accuracy::CorrectlyRounded),
    ("ExactNum::cosh", Accuracy::CorrectlyRounded),
    ("ExactNum::digamma", Accuracy::CorrectlyRounded),
    ("ExactNum::div", Accuracy::CorrectlyRounded),
    ("ExactNum::ei", Accuracy::CorrectlyRounded),
    ("ExactNum::elliptic_e", Accuracy::CorrectlyRounded),
    ("ExactNum::elliptic_e_complete", Accuracy::CorrectlyRounded),
    ("ExactNum::elliptic_e_phi", Accuracy::CorrectlyRounded),
    ("ExactNum::elliptic_f", Accuracy::CorrectlyRounded),
    ("ExactNum::elliptic_f_phi", Accuracy::CorrectlyRounded),
    ("ExactNum::elliptic_k", Accuracy::CorrectlyRounded),
    ("ExactNum::elliptic_pi", Accuracy::CorrectlyRounded),
    ("ExactNum::elliptic_pi_complete", Accuracy::CorrectlyRounded),
    ("ExactNum::elliptic_pi_phi", Accuracy::CorrectlyRounded),
    ("ExactNum::erf", Accuracy::CorrectlyRounded),
    ("ExactNum::erfc", Accuracy::CorrectlyRounded),
    ("ExactNum::exp", Accuracy::CorrectlyRounded),
    ("ExactNum::exp10", Accuracy::CorrectlyRounded),
    ("ExactNum::exp2", Accuracy::CorrectlyRounded),
    ("ExactNum::expm1", Accuracy::CorrectlyRounded),
    ("ExactNum::floor", Accuracy::CorrectlyRounded),
    ("ExactNum::fma", Accuracy::CorrectlyRounded),
    ("ExactNum::fox_h", Accuracy::Unspecified),
    ("ExactNum::fract", Accuracy::CorrectlyRounded),
    ("ExactNum::fresnel_c", Accuracy::CorrectlyRounded),
    ("ExactNum::fresnel_s", Accuracy::CorrectlyRounded),
    ("ExactNum::fused_dot", Accuracy::CorrectlyRounded),
    ("ExactNum::fused_sum", Accuracy::CorrectlyRounded),
    ("ExactNum::gamma", Accuracy::CorrectlyRounded),
    ("ExactNum::gammainc", Accuracy::CorrectlyRounded),
    ("ExactNum::gammainc_upper", Accuracy::CorrectlyRounded),
    (
        "ExactNum::gaussian_binomial",
        Accuracy::WorkingPrecision { lost_bits: 32 },
    ),
    (
        "ExactNum::gegenbauer",
        Accuracy::WorkingPrecision { lost_bits: 32 },
    ),
    (
        "ExactNum::gen_laguerre",
        Accuracy::WorkingPrecision { lost_bits: 32 },
    ),
    (
        "ExactNum::hermite_h",
        Accuracy::WorkingPrecision { lost_bits: 32 },
    ),
    (
        "ExactNum::hermite_he",
        Accuracy::WorkingPrecision { lost_bits: 32 },
    ),
    ("ExactNum::heun_c", Accuracy::CorrectlyRoundedOutsideDisk),
    ("ExactNum::heun_g", Accuracy::CorrectlyRoundedOutsideDisk),
    ("ExactNum::hurwitz_zeta", Accuracy::Unspecified),
    ("ExactNum::hypergeom_0f1", Accuracy::Unspecified),
    ("ExactNum::hypergeom_1f1", Accuracy::Unspecified),
    ("ExactNum::hypergeom_2f1", Accuracy::CorrectlyRounded),
    ("ExactNum::hypergeom_pfq", Accuracy::Unspecified),
    ("ExactNum::hypot", Accuracy::CorrectlyRounded),
    ("ExactNum::int", Accuracy::CorrectlyRounded),
    ("ExactNum::jacobi_am", Accuracy::CorrectlyRounded),
    ("ExactNum::jacobi_arccn", Accuracy::CorrectlyRounded),
    ("ExactNum::jacobi_arcdn", Accuracy::CorrectlyRounded),
    ("ExactNum::jacobi_arcsn", Accuracy::CorrectlyRounded),
    ("ExactNum::jacobi_cd", Accuracy::CorrectlyRounded),
    ("ExactNum::jacobi_cn", Accuracy::CorrectlyRounded),
    ("ExactNum::jacobi_cs", Accuracy::CorrectlyRounded),
    ("ExactNum::jacobi_dc", Accuracy::CorrectlyRounded),
    ("ExactNum::jacobi_dn", Accuracy::CorrectlyRounded),
    ("ExactNum::jacobi_ds", Accuracy::CorrectlyRounded),
    ("ExactNum::jacobi_nc", Accuracy::CorrectlyRounded),
    ("ExactNum::jacobi_nd", Accuracy::CorrectlyRounded),
    ("ExactNum::jacobi_ns", Accuracy::CorrectlyRounded),
    (
        "ExactNum::jacobi_p",
        Accuracy::WorkingPrecision { lost_bits: 32 },
    ),
    ("ExactNum::jacobi_sc", Accuracy::CorrectlyRounded),
    ("ExactNum::jacobi_sd", Accuracy::CorrectlyRounded),
    ("ExactNum::jacobi_sn", Accuracy::CorrectlyRounded),
    ("ExactNum::kelvin_bei", Accuracy::CorrectlyRounded),
    ("ExactNum::kelvin_bei_nu", Accuracy::CorrectlyRounded),
    ("ExactNum::kelvin_ber", Accuracy::CorrectlyRounded),
    ("ExactNum::kelvin_ber_nu", Accuracy::CorrectlyRounded),
    ("ExactNum::kelvin_kei", Accuracy::CorrectlyRounded),
    ("ExactNum::kelvin_kei_nu", Accuracy::CorrectlyRounded),
    ("ExactNum::kelvin_ker", Accuracy::CorrectlyRounded),
    ("ExactNum::kelvin_ker_nu", Accuracy::CorrectlyRounded),
    (
        "ExactNum::laguerre",
        Accuracy::WorkingPrecision { lost_bits: 32 },
    ),
    ("ExactNum::lambert_w0", Accuracy::CorrectlyRounded),
    ("ExactNum::lambert_wm1", Accuracy::CorrectlyRounded),
    ("ExactNum::ldexp", Accuracy::CorrectlyRounded),
    (
        "ExactNum::legendre_p",
        Accuracy::WorkingPrecision { lost_bits: 32 },
    ),
    ("ExactNum::li", Accuracy::CorrectlyRounded),
    ("ExactNum::ln", Accuracy::CorrectlyRounded),
    ("ExactNum::ln_gamma", Accuracy::CorrectlyRounded),
    ("ExactNum::log", Accuracy::CorrectlyRounded),
    ("ExactNum::log10", Accuracy::CorrectlyRounded),
    ("ExactNum::log1p", Accuracy::CorrectlyRounded),
    ("ExactNum::log2", Accuracy::CorrectlyRounded),
    ("ExactNum::logb", Accuracy::CorrectlyRounded),
    ("ExactNum::meijer_g", Accuracy::Unspecified),
    ("ExactNum::mul", Accuracy::CorrectlyRounded),
    ("ExactNum::mul_add", Accuracy::CorrectlyRounded),
    ("ExactNum::mul_full_prec", Accuracy::CorrectlyRounded),
    ("ExactNum::next_after", Accuracy::CorrectlyRounded),
    ("ExactNum::nth_root", Accuracy::CorrectlyRounded),
    ("ExactNum::polygamma", Accuracy::Unspecified),
    ("ExactNum::polylog", Accuracy::Unspecified),
    ("ExactNum::polyval", Accuracy::CorrectlyRounded),
    ("ExactNum::pow", Accuracy::CorrectlyRounded),
    ("ExactNum::powi", Accuracy::CorrectlyRounded),
    ("ExactNum::powsi", Accuracy::CorrectlyRounded),
    (
        "ExactNum::q_factorial",
        Accuracy::WorkingPrecision { lost_bits: 32 },
    ),
    (
        "ExactNum::q_pochhammer",
        Accuracy::WorkingPrecision { lost_bits: 32 },
    ),
    ("ExactNum::reciprocal", Accuracy::CorrectlyRounded),
    ("ExactNum::rem", Accuracy::CorrectlyRounded),
    ("ExactNum::riemann_zeta", Accuracy::Unspecified),
    ("ExactNum::round", Accuracy::CorrectlyRounded),
    ("ExactNum::scalb", Accuracy::CorrectlyRounded),
    ("ExactNum::scorer_gi", Accuracy::CorrectlyRounded),
    ("ExactNum::scorer_hi", Accuracy::CorrectlyRounded),
    ("ExactNum::set_precision", Accuracy::CorrectlyRounded),
    ("ExactNum::si", Accuracy::CorrectlyRounded),
    ("ExactNum::sin", Accuracy::CorrectlyRounded),
    ("ExactNum::sin_cos", Accuracy::CorrectlyRounded),
    ("ExactNum::sinh", Accuracy::CorrectlyRounded),
    ("ExactNum::sinh_cosh", Accuracy::CorrectlyRounded),
    ("ExactNum::sqrt", Accuracy::CorrectlyRounded),
    ("ExactNum::struve_h", Accuracy::Unspecified),
    ("ExactNum::sub", Accuracy::CorrectlyRounded),
    ("ExactNum::sub_full_prec", Accuracy::CorrectlyRounded),
    ("ExactNum::tan", Accuracy::CorrectlyRounded),
    ("ExactNum::tanh", Accuracy::CorrectlyRounded),
    ("ExactNum::two_product", Accuracy::CorrectlyRounded),
    ("ExactNum::two_sum", Accuracy::CorrectlyRounded),
    ("ExactNum::weber_e", Accuracy::Unspecified),
    ("ExactNum::wigner_3j", Accuracy::CorrectlyRounded),
    ("ExactNum::wigner_6j", Accuracy::CorrectlyRounded),
    (
        "ExactNum::wright_omega",
        Accuracy::WorkingPrecision { lost_bits: 32 },
    ),
    ("GkResult::abs_err_est", Accuracy::Enclosure),
];

/// Class recorded for `path`, if this table names it.
pub fn accuracy_of(path: &str) -> Option<Accuracy> {
    ACCURACY
        .iter()
        .find(|(name, _)| *name == path)
        .map(|(_, class)| *class)
}
