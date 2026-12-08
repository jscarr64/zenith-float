//! The precision type and its limits (API-freeze unit 5; Paul and Rusty, 2026-10-23).
//!
//! These are zenith-float's own items, re-exported, so there is one definition (zenith-float-num `defs.rs`):
//! `Precision` is `usize`, `MIN_PRECISION` is 1 and `MAX_PRECISION` is `2^24`, the library-wide precision ceiling (Jeff's
//! ruling 2026-12-07 23:56 CT), so an exponent plus or minus a precision stays far inside `±2^62`.
//!
//! The ball operations work a few guard bits above their operands' precision, capped at `MAX_PRECISION` (the widest
//! precision a public zenith-float operation accepts). Near the ceiling, enclosures may be wider than on main; never wrong:
//! both endpoints still round outward, so a ball computed with fewer bits only gets wider, and a verdict that needs the
//! extra bits is `Unknown` rather than wrong. That is the enclosure guarantee, not an accuracy one.

pub use zenith_float_num::{Precision, MAX_PRECISION, MIN_PRECISION};
