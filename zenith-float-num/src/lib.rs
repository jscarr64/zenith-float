// Derived from astro-float (https://github.com/stencillogic/astro-float),
// Copyright (c) 2022 stencillogic, MIT License.
//! zenith-float implements arbitrary-precision software floating-point numbers.

#![cfg_attr(not(feature = "std"), no_std)]
#![forbid(unsafe_code)]
#![deny(missing_docs)]
#![deny(unused)]
#![deny(clippy::suspicious)]
#![deny(clippy::float_arithmetic)]
#![cfg_attr(
    not(test),
    deny(
        clippy::unwrap_used,
        clippy::expect_used,
        clippy::unreachable,
        clippy::panic
    )
)]

// P6/P8 (Jeff 2026-11-10 "Yes 64 bit only please"): 64-bit targets only.
#[cfg(not(target_pointer_width = "64"))]
compile_error!("zenith-float-num requires a 64-bit target (target_pointer_width = 64); 32-bit targets are not supported.");

extern crate alloc;

mod accuracy;
mod aprcl;
mod ball;
mod binfmt;
mod catalog;
mod chebyshev;
mod common;
mod complex;
mod complex_airy;
mod complex_ball;
mod complex_bessel;
mod complex_ei;
mod complex_elliptic;
mod complex_hypergeom;
mod complex_special;
mod conv;
mod conv_mpn_exp;
mod csvfmt;
pub mod ctx;
mod cubature;
mod defs;
mod dist;
mod dsp;
mod exp;
mod ext;
mod gauss_kronrod;
mod hash;
mod heun_fox;
mod hurwitz_jet;
mod ieee_soft;
mod integer;
mod interp;
mod mantissa;
mod modular;
mod num;
mod ode;
mod ops;
mod orthopoly;
mod parser;
mod poly;
mod primality;
mod qanalogue;
mod quadrature;
mod radix_float;
#[cfg(any(test, feature = "random"))]
mod random_dist;
mod rational;
mod roots;
mod spherical;
mod strop;
#[cfg(test)]
mod test_must;
mod wigner;
mod wright;
/// `?` on a library `Result` inside a unit test returning `Result<(), String>` (see `test_must`).
#[cfg(test)]
impl From<Error> for alloc::string::String {
    fn from(e: Error) -> alloc::string::String {
        alloc::format!("{e:?}")
    }
}
#[cfg(test)]
use zenith_float_testkit::test_time;

#[cfg(feature = "std")]
mod for_3rd;

#[doc(hidden)]
pub mod macro_util;
#[doc(hidden)]
pub mod working_width;

pub use crate::accuracy::accuracy_of;
pub use crate::accuracy::Accuracy;
pub use crate::accuracy::ACCURACY;
pub use crate::ball::ziv_round;
pub use crate::ball::ziv_round_vec;
pub use crate::ball::Ball;
pub use crate::ball::ComplexBall;
pub use crate::binfmt::InlineBinaryBuffer;
pub use crate::binfmt::BINARY_FLAG_ARRAY;
pub use crate::binfmt::BINARY_FLAG_HEAP_NEG;
pub use crate::binfmt::BINARY_FLAG_HEAP_POS;
pub use crate::binfmt::BINARY_FLAG_HEAP_WIDE_NEG;
pub use crate::binfmt::BINARY_FLAG_HEAP_WIDE_POS;
pub use crate::binfmt::BINARY_FLAG_INF_NEG;
pub use crate::binfmt::BINARY_FLAG_INF_POS;
pub use crate::binfmt::BINARY_FLAG_INLINE_WIDE_NEG;
pub use crate::binfmt::BINARY_FLAG_INLINE_WIDE_POS;
pub use crate::binfmt::BINARY_FLAG_NAN_BARE;
pub use crate::binfmt::BINARY_FLAG_NAN_DIV0;
pub use crate::binfmt::BINARY_FORMAT_VERSION;
pub use crate::binfmt::BINARY_HEADER_LEN;
pub use crate::binfmt::BINARY_INLINE_LEN;
pub use crate::binfmt::BINARY_INLINE_MANT_BITS;
pub use crate::binfmt::BINARY_INLINE_U32_WORDS;
pub use crate::binfmt::BINARY_MAX_ELEMS;
pub use crate::binfmt::BINARY_MAX_U32;
pub use crate::chebyshev::chebyshev_coeffs;
pub use crate::chebyshev::chebyshev_error_bound;
pub use crate::chebyshev::chebyshev_eval;
pub use crate::chebyshev::clenshaw;
pub use crate::common::buf::INLINE_WORDS;
pub use crate::complex::ExactComplex;
pub use crate::cubature::adaptive_simpson_2d;
pub use crate::cubature::simplex_tetrahedron;
pub use crate::cubature::simplex_triangle;
pub use crate::cubature::smolyak_gauss_legendre;
pub use crate::cubature::tensor_gauss_legendre;
pub use crate::cubature::CubatureResult;
pub use crate::cubature::SimpsonOptions;
pub use crate::defs::Error;
pub use crate::defs::Exponent;
pub use crate::defs::OtherRadix;
pub use crate::defs::Precision;
pub use crate::defs::Radix;
pub use crate::defs::RoundingMode;
pub use crate::defs::Sign;
pub use crate::defs::Word;
pub use crate::dsp::blackman_window;
pub use crate::dsp::dct;
pub use crate::dsp::dct_with_max_points;
pub use crate::dsp::dst;
pub use crate::dsp::dst_with_max_points;
pub use crate::dsp::fft_real;
pub use crate::dsp::fft_real_with_max_points;
pub use crate::dsp::hamming_window;
pub use crate::dsp::hann_window;
pub use crate::dsp::idct;
pub use crate::dsp::idct_with_max_points;
pub use crate::dsp::idst;
pub use crate::dsp::idst_with_max_points;
pub use crate::dsp::ifft_real;
pub use crate::dsp::ifft_real_with_max_points;
pub use crate::dsp::kaiser_window;
pub use crate::dsp::rectangular_window;
pub use crate::dsp::DSP_MAX_POINTS;
pub use crate::ext::ExactNum;
pub use crate::ext::FromExt;
pub use crate::ext::RawKind;
pub use crate::ext::RawParts;
pub use crate::ext::INF_NEG;
pub use crate::ext::INF_POS;
pub use crate::ext::NAN;
pub use crate::hash::constant_time_eq;
pub use crate::hash::hmac_sha256;
pub use crate::hash::sha256;
pub use crate::hash::sha512;
pub use crate::heun_fox::{FoxHParams, HeunCParams, HeunGParams, MeijerParams};
pub use crate::ieee_soft::{
    check_alloc_bytes, Bfloat16, ExactNumArray, Ieee16, Ieee32, Ieee32Array, Ieee64, Ieee64Array,
    FFT_MAX_POINTS, IEEE_SIMD_LANE_WIDTH,
};
pub use crate::integer::ExactInt;
pub use crate::interp::cubic_spline_derivative;
pub use crate::interp::cubic_spline_eval;
pub use crate::interp::lagrange_eval;
pub use crate::interp::linear_interp;
pub use crate::interp::nearest_interp;
pub use crate::interp::SplineBoundary;
pub use crate::modular::is_prime;
pub use crate::modular::miller_rabin;
pub use crate::modular::mod_inv;
pub use crate::modular::mod_pow;
pub use crate::modular::pollard_rho;
pub use crate::modular::POLLARD_RHO_ITER_MAX;
pub use crate::ode::euler;
pub use crate::ode::ode_min_step;
pub use crate::ode::rk4;
pub use crate::ode::rk45_adaptive;
pub use crate::ode::OdeError;
pub use crate::ode::OdeSpan;
pub use crate::ode::OdeTol;
pub use crate::ops::consts::CachedFBig;
pub use crate::ops::consts::ConstCache;
pub use crate::ops::consts::ConstCacheInfo;
pub use crate::ops::consts::ConstantId;
pub use crate::ops::consts::Consts;
#[cfg(feature = "std")]
pub use crate::ops::consts::SharedConsts;
pub use crate::ops::special::beta;
pub use crate::orthopoly::ORTHOPOLY_N_MAX;
pub use crate::poly::ExactNumPoly;
pub use crate::poly::POLY_COMPANION_CLOSED_DEG;
pub use crate::quadrature::gauss_hermite;
pub use crate::quadrature::gauss_kronrod_interval;
pub use crate::quadrature::gauss_laguerre;
pub use crate::quadrature::gauss_legendre;
pub use crate::quadrature::integrate_adaptive_gk;
pub use crate::quadrature::integrate_adaptive_gk_estimate;
pub use crate::quadrature::integrate_adaptive_gk_infinite;
pub use crate::quadrature::integrate_adaptive_gk_infinite_estimate;
pub use crate::quadrature::kronrod_pair;
pub use crate::quadrature::tanh_sinh;
pub use crate::quadrature::wynn_epsilon;
pub use crate::quadrature::GkOptions;
pub use crate::quadrature::GkResult;
pub use crate::quadrature::QuadratureError;
pub use crate::quadrature::GK_GAUSS_ORDER;
pub use crate::quadrature::GK_KRONROD_ORDER;
pub use crate::quadrature::GK_SUBINTERVAL_MAX;
pub use crate::radix_float::RadixFloat;
#[cfg(any(test, feature = "random"))]
pub use crate::random_dist::RandomDist;
pub use crate::rational::ExactRational;
pub use crate::roots::bisect;
pub use crate::roots::brent;
pub use crate::roots::illinois;
pub use crate::roots::newton;
pub use crate::roots::root_default_tol;
pub use crate::roots::NewtonOptions;
pub use crate::roots::ROOT_DEFAULT_TOL;
pub use crate::roots::ROOT_MAX_ITER;

pub use crate::common::util::MAX_DEC_SCALE;
pub use crate::defs::DEFAULT_P;
pub use crate::defs::EXPONENT_BIT_SIZE;
pub use crate::defs::EXPONENT_MAX;
pub use crate::defs::EXPONENT_MIN;
pub use crate::defs::MAX_PRECISION;
pub use crate::defs::MIN_NORMAL_EXPONENT;
pub use crate::defs::MIN_PRECISION;
pub use crate::defs::PROPTEST_CASES;
pub use crate::defs::WORD_BASE;
pub use crate::defs::WORD_BIT_SIZE;
pub use crate::defs::WORD_MAX;
pub use crate::defs::WORD_SIGNIFICANT_BIT;

pub use crate::common::util::MAX_PREC_RETRY;
pub use crate::csvfmt::CSV_MAX_COLS;
pub use crate::csvfmt::CSV_MAX_ROWS;

#[cfg(feature = "random")]
pub use crate::common::test_rng::{
    random_seed, reseed_random, reseed_random_this_thread, seeded_random, DEFAULT_RANDOM_SEED,
};

#[cfg(test)]
mod tests {

    #[test]
    fn test_bigfloat() -> Result<(), crate::Error> {
        use crate::Consts;
        use crate::ExactNum;
        use crate::RoundingMode;

        // Precision with some space for error.
        let p = 1024 + 8;

        // Rounding of all operations
        let rm = RoundingMode::ToEven;

        // Initialize mathematical constants cache
        let mut cc = Consts::new()?;

        // Compute pi: pi = 6*arctan(1/sqrt(3))
        let six = ExactNum::from_word(6, 1);
        let three = ExactNum::from_word(3, p);

        let n = three.sqrt(p, rm);
        let n = n.reciprocal(p, rm);
        let n = n.atan(p, rm, &mut cc);
        let mut pi = six.mul(&n, p, rm);

        // Reduce precision to 1024
        pi.set_precision(1024, rm)?;

        // Use library's constant for verifying the result
        let pi_lib = cc.pi_num(1024, rm)?.into();

        // Compare computed constant with library's constant
        assert_eq!(pi.compare(&pi_lib), Some(0));

        // Print using decimal radix.
        //println!("{}", pi);
        Ok(())
    }
}
