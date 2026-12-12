//! The precision type and its limits (API-freeze unit 5; Paul and Rusty, 2026-10-23).
//!
//! These are zenith-float's own items, re-exported, so there is one definition (zenith-float-num `defs.rs`):
//! `Precision` is `usize`, `MIN_PRECISION` is 1 and `MAX_PRECISION` is `2^24`, the library-wide precision ceiling (Jeff's
//! ruling 2026-12-07 23:56 CT), so an exponent plus or minus a precision stays far inside `±2^62`.
//!
//! A public ball operation checks its `prec` against this range once, at entry. It then works some guard bits wider,
//! which near the ceiling lies above `MAX_PRECISION`; those internal widths are never refused or capped at the ceiling.
//! They go through the crate's `*_w` bodies and zenith-float's doc-hidden `working_width` forms, so every result at or
//! below the ceiling is bit-identical to the one before the ceiling was lowered.

pub use zenith_float_num::{Precision, MAX_PRECISION, MIN_PRECISION};
