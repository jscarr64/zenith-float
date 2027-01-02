//! zenith-float-bound: guaranteed-bounds (ball arithmetic) on zenith-float.
//!
//! Pre-release. Nothing in this crate is guaranteed yet.
#![forbid(unsafe_code)]
#![deny(
    missing_docs,
    clippy::allow_attributes,
    clippy::arithmetic_side_effects
)]

// P6 (Jeff, 2026-10-30): 64-bit targets only.
#[cfg(not(target_pointer_width = "64"))]
compile_error!("zenith-float-bound requires a 64-bit target (target_pointer_width = 64); 32-bit targets are not supported.");

pub mod array;
pub mod ball;
pub mod enclosure;
pub mod error;
pub mod mag;
pub mod policy;
pub mod precision;
pub mod tri;

// One module per parallel slice (S0, 2026-10-24). Each file belongs to its slice alone, so no
// two slices edit the same file. `dist` is the ball-distributions family (Jeff 2027-01-01).
pub mod arith; // S1
pub mod bridge; // S2
pub mod carlson; // S4b
pub mod cball; // CB
pub mod cholesky; // LA1
pub mod cubature; // cubature / Smolyak ball forms
pub mod dist; // ball distributions slices (a)/(b)/(c)/(d)
pub mod eigen; // LA5
pub mod elementary; // S3
pub mod hypergeom; // S4a
pub mod interp; // spline / general interpolation
pub mod lu; // LA2
pub mod matrix; // S6
pub mod qanalogue; // q-analogues
pub mod qr; // LA3
pub mod quadrature; // S5
pub mod spherical; // spherical harmonics Y_l^m
pub mod wigner; // Clebsch-Gordan / Wigner 3j/6j
pub mod wright; // Wright omega
pub mod zf_special; // S4c

// Held slices (HOLD.md at the repo root): not compiled; the mod line stays here, commented.
// HOLD H07: pub mod gls; // LA4

pub use precision::{Precision, MAX_PRECISION, MIN_PRECISION};
