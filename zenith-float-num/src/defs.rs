// Derived from astro-float (https://github.com/stencillogic/astro-float),
// Copyright (c) 2022 stencillogic, MIT License.
//! Definitions.

use core::alloc::LayoutError;
use core::fmt::Display;

#[cfg(feature = "std")]
use std::collections::TryReserveError;

#[cfg(not(feature = "std"))]
use alloc::collections::TryReserveError;

/// A word.
#[cfg(not(target_pointer_width = "32"))]
pub type Word = u64;

/// Doubled word.
#[cfg(not(target_pointer_width = "32"))]
pub type DoubleWord = u128;

/// Word with sign.
#[cfg(not(target_pointer_width = "32"))]
pub type SignedWord = i128;

/// A word.
#[cfg(target_pointer_width = "32")]
pub type Word = u32;

/// Doubled word.
#[cfg(target_pointer_width = "32")]
pub type DoubleWord = u64;

/// Word with sign.
#[cfg(target_pointer_width = "32")]
pub type SignedWord = i64;

// Word-sized values are used as indices throughout the implementation.
const _: [(); 1] = [(); (core::mem::size_of::<Word>() <= core::mem::size_of::<usize>()) as usize];

/// An exponent.
///
/// 64 bits since 2.0 (was `i32`). The range is `±(2^62 - 1)`, MPFR's widest range on LP64 targets, which
/// leaves two bits of headroom so that the sum or difference of two exponents (plus a precision) never
/// overflows `i64`.
pub type Exponent = i64;

/// Maximum exponent value: `2^62 - 1`. The same on every target.
pub const EXPONENT_MAX: Exponent = (1 << 62) - 1;

/// Minimum exponent value: `-(2^62 - 1)`. The same on every target.
pub const EXPONENT_MIN: Exponent = -EXPONENT_MAX;

/// Exponent of the smallest positive normal number (leading mantissa bit set).
///
/// Subnormal numbers share this exponent and have the leading bit clear, so
/// `ExactNum::min_positive_normal(p).exponent()` and `ExactNum::min_positive(p).exponent()`
/// are both `Some(MIN_NORMAL_EXPONENT)`. Equal to [`EXPONENT_MIN`].
pub const MIN_NORMAL_EXPONENT: Exponent = EXPONENT_MIN;

/// A precision in bits: the type of [`MIN_PRECISION`], [`MAX_PRECISION`], [`DEFAULT_P`] and of the
/// precisions the API reports. Accepted values are `MIN_PRECISION..=MAX_PRECISION`. An alias of `usize`,
/// so code written against `usize` keeps compiling. zenith-float 2.0 targets 64-bit hosts only (P6).
pub type Precision = usize;

/// Smallest accepted precision in bits. Precision `0` is rejected with
/// `Error::InvalidArgument` (a NaN from the `ExactNum` API). Precision is rounded up to whole words.
pub const MIN_PRECISION: Precision = 1;

/// Largest accepted precision in bits: `2^24` (16,777,216 bits, about 2 MiB per number). A larger precision is rejected
/// with `Error::InvalidArgument` at the entry point, before anything is allocated.
///
/// This is a guardrail, not a law of nature. A request for a huge precision (`2^32 - 1` bits, say) otherwise runs on
/// until the machine is out of memory, with no answer and no error; the ceiling is set far above any precision the
/// library is used or tested at, so it never limits real work, and it can be raised on purpose (change this one
/// constant and the tests that pin it) if a real use needs more. It is not derived from the width of `usize`. This is
/// the one definition: `zenith_float::bound` re-exports it.
///
/// It bounds the precision a caller asks for. Inside the library a kernel still works a few words wider than that, and
/// a width may lie above this ceiling; the crate-private `MAX_INTERNAL_WORKING_WIDTH` bounds those.
pub const MAX_PRECISION: Precision = 1 << 24;

/// Crate-private, not a precision a caller can ask for (that is [`MAX_PRECISION`]): the widest mantissa width the
/// internal kernels reason about, `2^60 - 1`, so that an exponent plus or minus twice a width stays inside `i64`.
/// Working widths (a precision rounded up to whole words plus guard words, a subnormal widening, a cancellation guard)
/// are checked against this, never against the ceiling, so a request at or near [`MAX_PRECISION`] computes exactly as
/// it did when the ceiling was `2^60 - 1`.
pub(crate) const MAX_INTERNAL_WORKING_WIDTH: Precision = (1 << 60) - 1;

// Two exponents add without overflow, and so do an exponent and twice a working width.
const _: () = assert!(EXPONENT_MAX as i128 * 2 <= i64::MAX as i128);
const _: () =
    assert!(EXPONENT_MAX as i128 + MAX_INTERNAL_WORKING_WIDTH as i128 * 2 <= i64::MAX as i128);
// The ceiling is a public precision: it sits below the internal width limit.
const _: () = assert!(MAX_PRECISION <= MAX_INTERNAL_WORKING_WIDTH);

/// The value a public door returns for a precision outside `MIN_PRECISION..=MAX_PRECISION`: the refusal of its return
/// type, `InvalidArgument` wherever the type can carry it.
pub(crate) trait Refuse {
    /// The refusal.
    fn refused() -> Self;
}

impl Refuse for crate::ExactNum {
    fn refused() -> Self {
        crate::ExactNum::nan(Some(Error::InvalidArgument))
    }
}

impl Refuse for crate::ExactComplex {
    fn refused() -> Self {
        crate::ExactComplex::new(crate::ExactNum::refused(), crate::ExactNum::refused())
    }
}

impl<T> Refuse for Result<T, Error> {
    fn refused() -> Self {
        Err(Error::InvalidArgument)
    }
}

impl<T> Refuse for Option<T> {
    fn refused() -> Self {
        None
    }
}

impl<A: Refuse, B: Refuse> Refuse for (A, B) {
    fn refused() -> Self {
        (A::refused(), B::refused())
    }
}

impl<T> Refuse for Result<T, crate::QuadratureError> {
    fn refused() -> Self {
        Err(crate::QuadratureError::InvalidArgument)
    }
}

impl<T> Refuse for Result<T, crate::OdeError> {
    fn refused() -> Self {
        Err(crate::OdeError::InvalidArgument)
    }
}

impl Refuse for crate::Ball {
    fn refused() -> Self {
        crate::Ball::new(crate::ExactNum::refused(), crate::ExactNum::refused())
    }
}

impl Refuse for crate::ComplexBall {
    fn refused() -> Self {
        crate::ComplexBall::new(crate::ExactComplex::refused(), crate::ExactNum::refused())
    }
}
/// Whether `p` is a precision a caller may ask for: `MIN_PRECISION..=MAX_PRECISION`. The one predicate every public entry
/// point that accepts a precision checks, before any allocation.
#[must_use]
pub(crate) const fn precision_in_range(p: Precision) -> bool {
    p >= MIN_PRECISION && p <= MAX_PRECISION
}

/// Maximum value of a word.
pub const WORD_MAX: Word = Word::MAX;

/// Base of words.
pub const WORD_BASE: DoubleWord = WORD_MAX as DoubleWord + 1;

/// Size of a word in bits.
pub const WORD_BIT_SIZE: usize = core::mem::size_of::<Word>() * 8;

/// Cases per `proptest` property under `cargo test` (no `mpfr-tests` required). Test support, not API.
#[doc(hidden)]
pub const PROPTEST_CASES: u32 = 1000;

/// Word with the most significant bit set.
pub const WORD_SIGNIFICANT_BIT: Word = WORD_MAX << (WORD_BIT_SIZE - 1);

/// Default precision in bits (two 64-bit words); the precision of the built-in [`crate::Consts`] cache.
pub const DEFAULT_P: Precision = 128;

/// The size of exponent type in bits.
pub const EXPONENT_BIT_SIZE: usize = core::mem::size_of::<Exponent>() * 8;

/// Sign.
#[derive(PartialEq, Eq, Copy, Clone, Debug, Hash)]
pub enum Sign {
    /// Negative.
    Neg = -1,

    /// Positive.
    Pos = 1,
}

impl Sign {
    /// Changes the sign to the opposite.
    pub fn invert(&self) -> Self {
        match *self {
            Sign::Pos => Sign::Neg,
            Sign::Neg => Sign::Pos,
        }
    }

    /// Returns true if `self` is positive.
    pub fn is_positive(&self) -> bool {
        *self == Sign::Pos
    }

    /// Returns true if `self` is negative.
    pub fn is_negative(&self) -> bool {
        *self == Sign::Neg
    }

    /// Returns 1 for the positive sign and -1 for the negative sign.
    pub fn to_int(&self) -> i8 {
        *self as i8
    }
}

/// Possible errors.
#[derive(Debug, Clone, Copy)]
pub enum Error {
    /// The exponent value becomes greater than the upper limit of the range of exponent values.
    ExponentOverflow(Sign),

    /// Divizor is zero.
    DivisionByZero,

    /// Invalid argument.
    InvalidArgument,

    /// Correct-rounding retries exhausted (`MAX_PREC_RETRY`). Not a domain error.
    PrecisionRetryExhausted,

    /// Memory allocation error.
    MemoryAllocation,
}

#[cfg(feature = "std")]
impl std::error::Error for Error {
    fn source(&self) -> Option<&(dyn std::error::Error + 'static)> {
        None
    }
}

impl Display for Error {
    fn fmt(&self, f: &mut core::fmt::Formatter<'_>) -> core::fmt::Result {
        let repr = match self {
            Error::ExponentOverflow(s) => {
                if s.is_positive() {
                    "positive overflow"
                } else {
                    "negative overflow"
                }
            }
            Error::DivisionByZero => "division by zero",
            Error::InvalidArgument => "invalid argument",
            Error::PrecisionRetryExhausted => "precision retry exhausted",
            Error::MemoryAllocation => "memory allocation failure",
        };
        f.write_str(repr)
    }
}

impl PartialEq for Error {
    fn eq(&self, other: &Self) -> bool {
        match (self, other) {
            (Self::ExponentOverflow(l0), Self::ExponentOverflow(r0)) => l0 == r0,
            _ => core::mem::discriminant(self) == core::mem::discriminant(other),
        }
    }
}

impl From<TryReserveError> for Error {
    fn from(_: TryReserveError) -> Self {
        Error::MemoryAllocation
    }
}

impl From<LayoutError> for Error {
    fn from(_: LayoutError) -> Self {
        Error::MemoryAllocation
    }
}

/// Radix for parse/format (bases 2 through 36).
///
/// The four common bases are named variants; every other base is [`Radix::Other`], built with
/// [`Radix::try_new`]. `try_new(2)`, `try_new(8)`, `try_new(10)` and `try_new(16)` return the
/// named variants, so equal bases always compare equal.
#[derive(PartialEq, Eq, Copy, Clone, Debug, Hash)]
pub enum Radix {
    /// Binary (base 2).
    Bin,
    /// Octal (base 8).
    Oct,
    /// Decimal (base 10).
    Dec,
    /// Hexadecimal (base 16).
    Hex,
    /// Any other base in 2..=36; only [`Radix::try_new`] can build one.
    Other(OtherRadix),
}

/// A base in 2..=36 other than 2, 8, 10 and 16. Its field is private, so it is always valid.
#[derive(PartialEq, Eq, Copy, Clone, Debug, Hash)]
pub struct OtherRadix(u8);

impl Radix {
    /// Creates a radix in the inclusive range 2..=36.
    ///
    /// ## Errors
    ///
    ///  - InvalidArgument: `base` is outside 2..=36.
    pub fn try_new(base: u8) -> Result<Self, Error> {
        match base {
            2 => Ok(Radix::Bin),
            8 => Ok(Radix::Oct),
            10 => Ok(Radix::Dec),
            16 => Ok(Radix::Hex),
            3..=36 => Ok(Radix::Other(OtherRadix(base))),
            _ => Err(Error::InvalidArgument),
        }
    }

    /// Returns the numeric base.
    pub const fn value(self) -> u8 {
        match self {
            Radix::Bin => 2,
            Radix::Oct => 8,
            Radix::Dec => 10,
            Radix::Hex => 16,
            Radix::Other(OtherRadix(b)) => b,
        }
    }

    /// Returns `log2(base)` when the base is a power of two.
    pub const fn commensurable_shift(self) -> Option<usize> {
        let b = self.value();
        if b.is_power_of_two() {
            Some(b.trailing_zeros() as usize)
        } else {
            None
        }
    }

    /// Whether the scientific exponent must use `_e` (digit `e` appears in mantissa digits).
    pub const fn uses_underscore_exponent(self) -> bool {
        self.value() > 10
    }

    /// Approximate bits per digit (for buffer sizing).
    pub fn bits_per_digit(self) -> usize {
        match self.value() {
            2 => 1,
            8 => 3,
            10 => 3,
            16 => 4,
            b if b.is_power_of_two() => b.trailing_zeros() as usize,
            _ => 4,
        }
    }
}

impl From<Radix> for u8 {
    fn from(r: Radix) -> u8 {
        r.value()
    }
}

/// Rounding modes.
#[derive(Eq, PartialEq, Debug, Copy, Clone)]
pub enum RoundingMode {
    /// Skip rounding operation.
    None = 1,

    /// Round toward positive infinity (directed rounding).
    ///
    /// Every inexact result moves to the next representable value at or above the exact one.
    /// There is no tie case.
    Up = 2,

    /// Round toward negative infinity (directed rounding).
    ///
    /// Every inexact result moves to the next representable value at or below the exact one.
    /// There is no tie case.
    Down = 4,

    /// Round toward zero (truncation; directed rounding).
    ToZero = 8,

    /// Round away from zero (directed rounding).
    FromZero = 16,

    /// Round half to even.
    ToEven = 32,

    /// Round to nearest, ties to odd: the mirror of [`RoundingMode::ToEven`].
    ///
    /// This is **not** the sticky "round-to-odd" (jamming) mode that algorithms use to avoid double rounding
    /// (where any inexact result gets its last bit set to 1): only an exact tie goes to the odd neighbour.
    /// At `p = 4`, 17/16 is an exact tie and rounds to 1.000 under `ToEven` and to 1.001 under `ToOdd`;
    /// 33/32 is below the tie and rounds to 1.000 under both (sticky round-to-odd would give 1.001).
    ToOdd = 64,
}
