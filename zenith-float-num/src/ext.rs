// Derived from astro-float (https://github.com/stencillogic/astro-float),
// Copyright (c) 2022 stencillogic, MIT License.
//! ExactNum including finite numbers, NaN, and `Inf`.

use crate::common::util::log2_ceil;
use crate::common::util::round_p;
use crate::defs::Precision;
use crate::defs::SignedWord;
use crate::defs::DEFAULT_P;
use crate::mantissa::Mantissa;
use crate::num::ExactNumNumber;
use crate::Consts;
use crate::Error;
use crate::Exponent;
use crate::Radix;
use crate::RoundingMode;
use crate::Sign;
use crate::Word;
use crate::WORD_BIT_SIZE;
use core::num::FpCategory;

#[cfg(feature = "std")]
use core::fmt::Write;

#[cfg(not(feature = "std"))]
use alloc::{string::String, vec::Vec};

/// Not a number.
pub const NAN: ExactNum = ExactNum {
    inner: Flavor::NaN(None),
};

/// The NaN that `clamp`, `min` and `max` hand out by reference.
static NAN_VALUE: ExactNum = NAN;

/// Positive infinity.
pub const INF_POS: ExactNum = ExactNum {
    inner: Flavor::Inf(Sign::Pos),
};

/// Negative infinity.
pub const INF_NEG: ExactNum = ExactNum {
    inner: Flavor::Inf(Sign::Neg),
};

fn invalid_op() -> ExactNum {
    ExactNum::nan(Some(Error::InvalidArgument))
}

/// A floating point number of arbitrary precision.
#[derive(Debug)]
pub struct ExactNum {
    inner: Flavor,
}

#[derive(Debug)]
enum Flavor {
    Value(ExactNumNumber),
    NaN(Option<Error>),
    Inf(Sign), // signed Inf
}

impl ExactNum {
    /// Returns a new number with value of 0 and precision of `p` bits. Precision is rounded upwards to the word size.
    /// The function returns NaN if the precision `p` is incorrect.
    pub fn new(p: usize) -> Self {
        if !crate::defs::precision_in_range(p) {
            return crate::defs::Refuse::refused();
        }
        Self::new_body(p)
    }

    /// Body of [`Self::new`]: the same computation without the ceiling check, for the kernels at
    /// working widths up to `MAX_INTERNAL_WORKING_WIDTH`.
    pub(crate) fn new_body(p: usize) -> Self {
        Self::result_to_ext(with_prec(p, || ExactNumNumber::new(p)), false, true)
    }

    /// Positive or negative infinity, built fresh (no copy of an existing value).
    fn inf_with_sign(positive: bool) -> Self {
        if positive {
            INF_POS
        } else {
            INF_NEG
        }
    }

    /// Constructs not-a-number with an associated error `err`.
    pub fn nan(err: Option<Error>) -> Self {
        ExactNum {
            inner: Flavor::NaN(err),
        }
    }

    /// Returns true if `self` is positive infinity.
    pub fn is_inf_pos(&self) -> bool {
        matches!(self.inner, Flavor::Inf(Sign::Pos))
    }

    /// Returns true if `self` is negative infinity.
    pub fn is_inf_neg(&self) -> bool {
        matches!(self.inner, Flavor::Inf(Sign::Neg))
    }

    /// Returns true if `self` is infinite.
    pub fn is_inf(&self) -> bool {
        matches!(self.inner, Flavor::Inf(_))
    }

    /// Return true if `self` is not a number.
    pub fn is_nan(&self) -> bool {
        matches!(self.inner, Flavor::NaN(_))
    }

    /// Return true if `self` is an integer number.
    pub fn is_int(&self) -> bool {
        match &self.inner {
            Flavor::Value(v) => v.is_int(),
            Flavor::NaN(_) => false,
            Flavor::Inf(_) => false,
        }
    }

    /// Returns the associated with NaN error, if any.
    pub fn err(&self) -> Option<Error> {
        match &self.inner {
            Flavor::NaN(Some(e)) => Some(*e),
            _ => None,
        }
    }

    /// Adds `d2` to `self` and returns the result of the operation with precision `p` rounded according to `rm`.
    /// The result is rounded at exactly `p` bits (storage is still a whole number of words);
    /// with `RoundingMode::None` the result keeps the storage precision.
    /// The function returns NaN if the precision `p` is incorrect.
    ///
    /// Accuracy: correctly-rounded
    pub fn add(self, d2: &Self, p: usize, rm: RoundingMode) -> Self {
        if !crate::defs::precision_in_range(p) {
            return crate::defs::Refuse::refused();
        }
        self.add_body(d2, p, rm)
    }

    /// Body of [`Self::add`]: the same computation without the ceiling check, for the kernels at
    /// working widths up to `MAX_INTERNAL_WORKING_WIDTH`.
    pub(crate) fn add_body(self, d2: &Self, p: usize, rm: RoundingMode) -> Self {
        self.add_op(d2, p, rm, false)
    }

    /// `a + b` rounded once to `p` bits under `rm`, with both operands borrowed: the sanctioned
    /// borrowing form of [`Self::add`], for any site where an operand is still needed afterwards
    /// (`ExactNum::add_ref(&x, &x, ..)` included). Both operands are read in place, never copied;
    /// the only buffers allocated are the result and the kernels' own working space (as for
    /// `add`). The result is bit-identical to `add`: value, sign of zero in every rounding mode,
    /// both inexact flags, Inf/NaN, subnormal results, and directional overflow (`±Inf` when `rm`
    /// rounds away from zero for the result's sign: `ToEven`, `FromZero`, `Up` for a positive and
    /// `Down` for a negative result; otherwise the largest finite value of `p` bits, signed).
    /// Errors are NaN values, as for every `ExactNum` operation. `tools/rules_scan.sh` (BORROW
    /// rule) fails on any copy in the call graph of `add_ref`/`sub_ref`/`mul_ref`/`div_ref`.
    ///
    /// Accuracy: correctly-rounded
    pub fn add_ref(a: &Self, b: &Self, p: usize, rm: RoundingMode) -> Self {
        if !crate::defs::precision_in_range(p) {
            return crate::defs::Refuse::refused();
        }
        Self::add_ref_body(a, b, p, rm)
    }

    /// Body of [`Self::add_ref`]: the same computation without the ceiling check, for the kernels at
    /// working widths up to `MAX_INTERNAL_WORKING_WIDTH`.
    pub(crate) fn add_ref_body(a: &Self, b: &Self, p: usize, rm: RoundingMode) -> Self {
        a.add_op(b, p, rm, false)
    }

    /// `a - b` with both operands borrowed. Same contract as [`Self::add_ref`], for subtraction.
    ///
    /// Accuracy: correctly-rounded
    pub fn sub_ref(a: &Self, b: &Self, p: usize, rm: RoundingMode) -> Self {
        if !crate::defs::precision_in_range(p) {
            return crate::defs::Refuse::refused();
        }
        Self::sub_ref_body(a, b, p, rm)
    }

    /// Body of [`Self::sub_ref`]: the same computation without the ceiling check, for the kernels at
    /// working widths up to `MAX_INTERNAL_WORKING_WIDTH`.
    pub(crate) fn sub_ref_body(a: &Self, b: &Self, p: usize, rm: RoundingMode) -> Self {
        a.sub_op(b, p, rm, false)
    }

    /// Adds `d2` to `self` and returns the result of the operation.
    /// The resulting precision is equal to the full precision of the result.
    /// This operation can be used to emulate integer addition.
    ///
    /// Errors (NaN carrying the error, as for every `ExactNum` operation):
    /// `MemoryAllocation` when the exact result is too wide to store, for example `1 + MAX`,
    /// whose exact value needs about 2^62 bits. No rounded value is substituted (ZF-11).
    ///
    /// Accuracy: correctly-rounded
    pub fn add_full_prec(&self, d2: &Self) -> Self {
        self.add_op(d2, 0, RoundingMode::None, true)
    }

    fn add_op(&self, d2: &Self, p: usize, rm: RoundingMode, full_prec: bool) -> Self {
        match &self.inner {
            Flavor::Value(v1) => match &d2.inner {
                Flavor::Value(v2) => Self::result_to_ext_rm(
                    if full_prec {
                        v1.add_full_prec(v2)
                    } else {
                        ExactNumNumber::exact_bits(p, rm, |q, r| v1.add_per_op(v2, q, r))
                    },
                    v1.is_zero(),
                    v1.sign() == v2.sign(),
                    p,
                    rm,
                ),
                Flavor::Inf(s2) => ExactNum {
                    inner: Flavor::Inf(*s2),
                },
                Flavor::NaN(err) => Self::nan(*err),
            },
            Flavor::Inf(s1) => match &d2.inner {
                Flavor::Value(_) => ExactNum {
                    inner: Flavor::Inf(*s1),
                },
                Flavor::Inf(s2) => {
                    if *s1 != *s2 {
                        invalid_op()
                    } else {
                        ExactNum {
                            inner: Flavor::Inf(*s2),
                        }
                    }
                }
                Flavor::NaN(err) => Self::nan(*err),
            },
            Flavor::NaN(err) => Self::nan(*err),
        }
    }

    /// Subtracts `d2` from `self` and returns the result of the operation with precision `p` rounded according to `rm`.
    /// The result is rounded at exactly `p` bits (storage is still a whole number of words);
    /// with `RoundingMode::None` the result keeps the storage precision.
    /// The function returns NaN if the precision `p` is incorrect.
    ///
    /// Accuracy: correctly-rounded
    pub fn sub(self, d2: &Self, p: usize, rm: RoundingMode) -> Self {
        if !crate::defs::precision_in_range(p) {
            return crate::defs::Refuse::refused();
        }
        self.sub_body(d2, p, rm)
    }

    /// Body of [`Self::sub`]: the same computation without the ceiling check, for the kernels at
    /// working widths up to `MAX_INTERNAL_WORKING_WIDTH`.
    pub(crate) fn sub_body(self, d2: &Self, p: usize, rm: RoundingMode) -> Self {
        self.sub_op(d2, p, rm, false)
    }

    /// Subtracts `d2` from `self` and returns the result of the operation.
    /// The resulting precision is equal to the full precision of the result.
    /// This operation can be used to emulate integer subtraction.
    ///
    /// Errors: as [`Self::add_full_prec`] (`MemoryAllocation` when the exact result is too
    /// wide to store; ZF-11).
    ///
    /// Accuracy: correctly-rounded
    pub fn sub_full_prec(&self, d2: &Self) -> Self {
        self.sub_op(d2, 0, RoundingMode::None, true)
    }

    /// MPFR `mpfr_dim`: `x - y` rounded to `p` bits with `rm` if `x > y`, else `+0`.
    ///
    /// The difference is the correctly-rounded `sub` at `(p, rm)`; the zero result is
    /// always `+0`, including `dim(-0, +0)`. A genuine infinity from a finite difference
    /// is impossible, so an infinite `sub` result from finite operands is refused as
    /// `ExponentOverflow`. That happens when the rounded result exceeds the largest
    /// finite value: `Up` and `FromZero` past it, `ToEven` from the midpoint
    /// `max + ulp/2` on, `ToOdd` strictly past that midpoint (the tie goes to the odd
    /// `max`); `Down` and `ToZero` give the largest finite value; an infinite result
    /// from an infinite operand is the correct MPFR answer (`dim(+Inf, 1) = +Inf`,
    /// `dim(1, -Inf) = +Inf`) and is returned as `Ok(Inf)`. With
    /// `RoundingMode::None` no rounding to `p` bits is applied, matching `sub`.
    /// Both results are `p`-bit values: the `sub` kernel's and the `+0`'s allocation
    /// failures surface as a NaN carrying `MemoryAllocation`, mapped here to `Err`
    /// (a valid `p` such as `MAX_PRECISION` that cannot be allocated is refused on
    /// every branch except an infinite result, which needs no storage).
    ///
    /// Accuracy: correctly-rounded (the `sub` result, single rounding)
    ///
    /// ## Errors
    ///
    ///  - `InvalidArgument`: a NaN input with no carried error, or `p` outside
    ///    `MIN_PRECISION..=MAX_PRECISION`.
    ///  - The NaN input's own carried error, when it has one.
    ///  - `ExponentOverflow(Pos)`: the rounded difference exceeds the largest finite
    ///    value (`ToEven` and `ToOdd` past the midpoint, `Up`, `FromZero`; `None`
    ///    follows `sub`); `ExponentOverflow(Neg)` cannot occur for `x > y` but is
    ///    mapped from the `sub` result's sign if it ever did.
    ///  - `MemoryAllocation`: the `p`-bit difference or the `p`-bit `+0` could not be
    ///    allocated.
    pub fn dim(&self, y: &Self, p: usize, rm: RoundingMode) -> Result<Self, Error> {
        if !crate::defs::precision_in_range(p) {
            return crate::defs::Refuse::refused();
        }
        self.dim_body(y, p, rm)
    }

    /// Body of [`Self::dim`]: the same computation without the ceiling check, for the kernels at
    /// working widths up to `MAX_INTERNAL_WORKING_WIDTH`.
    pub(crate) fn dim_body(&self, y: &Self, p: usize, rm: RoundingMode) -> Result<Self, Error> {
        if !(crate::defs::MIN_PRECISION..=crate::defs::MAX_INTERNAL_WORKING_WIDTH).contains(&p) {
            return Err(Error::InvalidArgument);
        }
        if self.is_nan() {
            return Err(match self.err() {
                Some(e) => e,
                None => Error::InvalidArgument,
            });
        }
        if y.is_nan() {
            return Err(match y.err() {
                Some(e) => e,
                None => Error::InvalidArgument,
            });
        }
        match self.compare(y) {
            Some(c) if c > 0 => {
                let r = Self::sub_ref_body(self, y, p, rm);
                if r.is_nan() {
                    return Err(match r.err() {
                        Some(e) => e,
                        None => Error::InvalidArgument,
                    });
                }
                if r.is_inf() {
                    if self.is_inf() || y.is_inf() {
                        return Ok(r);
                    }
                    return Err(if r.is_inf_neg() {
                        Error::ExponentOverflow(Sign::Neg)
                    } else {
                        Error::ExponentOverflow(Sign::Pos)
                    });
                }
                Ok(r)
            }
            Some(_) => {
                // The +0 is a p-bit value too: at a precision that cannot be allocated it is a NaN carrying
                // MemoryAllocation, refused here like the difference (P2: never Ok(NaN)).
                let z = Self::new_body(p);
                if z.is_nan() {
                    return Err(match z.err() {
                        Some(e) => e,
                        None => Error::MemoryAllocation,
                    });
                }
                Ok(z)
            }
            None => Err(Error::InvalidArgument),
        }
    }

    fn sub_op(&self, d2: &Self, p: usize, rm: RoundingMode, full_prec: bool) -> Self {
        match &self.inner {
            Flavor::Value(v1) => match &d2.inner {
                Flavor::Value(v2) => Self::result_to_ext_rm(
                    if full_prec {
                        v1.sub_full_prec(v2)
                    } else {
                        ExactNumNumber::exact_bits(p, rm, |q, r| v1.sub_per_op(v2, q, r))
                    },
                    v1.is_zero(),
                    v1.sign() == v2.sign(),
                    p,
                    rm,
                ),
                Flavor::Inf(s2) => {
                    if s2.is_positive() {
                        INF_NEG
                    } else {
                        INF_POS
                    }
                }
                Flavor::NaN(err) => Self::nan(*err),
            },
            Flavor::Inf(s1) => match &d2.inner {
                Flavor::Value(_) => ExactNum {
                    inner: Flavor::Inf(*s1),
                },
                Flavor::Inf(s2) => {
                    if *s1 == *s2 {
                        invalid_op()
                    } else {
                        ExactNum {
                            inner: Flavor::Inf(*s1),
                        }
                    }
                }
                Flavor::NaN(err) => Self::nan(*err),
            },
            Flavor::NaN(err) => Self::nan(*err),
        }
    }

    /// Multiplies `d2` by `self` and returns the result of the operation with precision `p` rounded according to `rm`.
    /// The result is rounded at exactly `p` bits (storage is still a whole number of words);
    /// with `RoundingMode::None` the result keeps the storage precision.
    /// The function returns NaN if the precision `p` is incorrect.
    ///
    /// Accuracy: correctly-rounded
    pub fn mul(self, d2: &Self, p: usize, rm: RoundingMode) -> Self {
        if !crate::defs::precision_in_range(p) {
            return crate::defs::Refuse::refused();
        }
        self.mul_body(d2, p, rm)
    }

    /// Body of [`Self::mul`]: the same computation without the ceiling check, for the kernels at
    /// working widths up to `MAX_INTERNAL_WORKING_WIDTH`.
    pub(crate) fn mul_body(self, d2: &Self, p: usize, rm: RoundingMode) -> Self {
        self.mul_op(d2, p, rm, false)
    }

    /// `a * b` rounded once with both operands borrowed. Same contract as [`Self::add_ref`], for
    /// multiplication; bit-identical to [`Self::mul`]. (For a square prefer [`Self::sqr`].)
    ///
    /// Accuracy: correctly-rounded
    pub fn mul_ref(a: &Self, b: &Self, p: usize, rm: RoundingMode) -> Self {
        if !crate::defs::precision_in_range(p) {
            return crate::defs::Refuse::refused();
        }
        Self::mul_ref_body(a, b, p, rm)
    }

    /// Body of [`Self::mul_ref`]: the same computation without the ceiling check, for the kernels at
    /// working widths up to `MAX_INTERNAL_WORKING_WIDTH`.
    pub(crate) fn mul_ref_body(a: &Self, b: &Self, p: usize, rm: RoundingMode) -> Self {
        a.mul_op(b, p, rm, false)
    }

    /// `self * self`, rounded to `p` bits: the square of a value that is still needed afterwards.
    ///
    /// A plain function, not a copy primitive: it reads `self` twice, builds a fresh result in its own buffer
    /// and does not consume `self`; `self` is not copied, a subnormal one included (the product kernel reads it as stored). Value, sign of zero in every rounding mode, both inexact
    /// flags, `op_inexact`, Inf, subnormal results and the error kind of a NaN operand are those of
    /// `ExactNum::mul_ref(&x, &x, p, rm)` (and of the old `x * x`), pinned by `sqr_grid_digest`. It replaces
    /// every `mul_ref(&x, &x, ..)` in the library.
    ///
    /// The function returns NaN if the precision `p` is incorrect.
    ///
    /// Accuracy: correctly-rounded
    pub fn sqr(&self, p: usize, rm: RoundingMode) -> Self {
        if !crate::defs::precision_in_range(p) {
            return crate::defs::Refuse::refused();
        }
        self.sqr_body(p, rm)
    }

    /// Body of [`Self::sqr`]: the same computation without the ceiling check, for the kernels at
    /// working widths up to `MAX_INTERNAL_WORKING_WIDTH`.
    pub(crate) fn sqr_body(&self, p: usize, rm: RoundingMode) -> Self {
        self.mul_op(self, p, rm, false)
    }

    /// `a / b` rounded once with both operands borrowed. Same contract as [`Self::add_ref`], for
    /// division; bit-identical to [`Self::div`] (`x / ±0` is a signed Inf, `0 / 0` a NaN).
    ///
    /// Accuracy: correctly-rounded
    pub fn div_ref(a: &Self, b: &Self, p: usize, rm: RoundingMode) -> Self {
        if !crate::defs::precision_in_range(p) {
            return crate::defs::Refuse::refused();
        }
        Self::div_ref_body(a, b, p, rm)
    }

    /// Body of [`Self::div_ref`]: the same computation without the ceiling check, for the kernels at
    /// working widths up to `MAX_INTERNAL_WORKING_WIDTH`.
    pub(crate) fn div_ref_body(a: &Self, b: &Self, p: usize, rm: RoundingMode) -> Self {
        a.div_op(b, p, rm)
    }

    /// Multiplies `d2` by `self` and returns the result of the operation.
    /// The resulting precision is equal to the full precision of the result.
    /// This operation can be used to emulate integer multiplication.
    ///
    /// Accuracy: correctly-rounded
    pub fn mul_full_prec(&self, d2: &Self) -> Self {
        self.mul_op(d2, 0, RoundingMode::None, true)
    }

    /// Computes `self * b + c` with precision `p`, rounded once with `rm`.
    ///
    /// Unlike `mul` followed by `add`, the product is not rounded to `p` before the addition.
    ///
    /// Accuracy: correctly-rounded
    pub fn fma(&self, b: &Self, c: &Self, p: usize, rm: RoundingMode) -> Self {
        if !crate::defs::precision_in_range(p) {
            return crate::defs::Refuse::refused();
        }
        self.fma_body(b, c, p, rm)
    }

    /// Body of [`Self::fma`]: the same computation without the ceiling check, for the kernels at
    /// working widths up to `MAX_INTERNAL_WORKING_WIDTH`.
    pub(crate) fn fma_body(&self, b: &Self, c: &Self, p: usize, rm: RoundingMode) -> Self {
        let x = self.exact_copy_ext();
        let b_c = b.exact_copy_ext();
        let c_c = c.exact_copy_ext();
        Self::round_exact(
            self.inexact_accumulated() || b.inexact_accumulated() || c.inexact_accumulated(),
            p,
            rm,
            |q, r| x.fma_word(&b_c, &c_c, q, r),
        )
    }

    /// Word-precision implementation of [`Self::fma`].
    fn fma_word(&self, b: &Self, c: &Self, p: usize, rm: RoundingMode) -> Self {
        if self.is_nan() {
            return Self::nan(self.err());
        }
        if b.is_nan() {
            return Self::nan(b.err());
        }
        if c.is_nan() {
            return Self::nan(c.err());
        }
        match (&self.inner, &b.inner, &c.inner) {
            (Flavor::Value(a), Flavor::Value(bv), Flavor::Value(cv)) => {
                Self::result_to_ext_rm(a.fma(bv, cv, p, rm), false, true, p, rm)
            }
            _ => {
                let prod = ExactNum::mul_ref_body(self, b, p, RoundingMode::None);
                prod.add_body(c, p, rm)
            }
        }
    }

    /// Knuth–Dekker two-sum: `(hi, lo)` with `hi` rounded to `p` bits using `rm` and
    /// `hi + lo` equal to the exact sum of finite operands (via [`add_full_prec`](Self::add_full_prec)).
    /// Unlike a hardware-float Dekker two-sum, this takes `(p, rm)` because the high part is an
    /// `ExactNum` at a chosen precision, not an implicit machine word.
    ///
    /// Inf / NaN: `hi` is `self.add(b, p, rm)`; `lo` is zero (or NaN if `hi` is NaN).
    /// Reconstruct with `hi.add(&lo, p, rm)` (not `add_full_prec`, which uses internal precision 0).
    ///
    /// Accuracy: correctly-rounded
    pub fn two_sum(self, b: &Self, p: usize, rm: RoundingMode) -> (Self, Self) {
        if !crate::defs::precision_in_range(p) {
            return crate::defs::Refuse::refused();
        }
        self.two_sum_body(b, p, rm)
    }

    /// Body of [`Self::two_sum`]: the same computation without the ceiling check, for the kernels at
    /// working widths up to `MAX_INTERNAL_WORKING_WIDTH`.
    pub(crate) fn two_sum_body(self, b: &Self, p: usize, rm: RoundingMode) -> (Self, Self) {
        if self.is_nan() {
            return (Self::nan(self.err()), Self::nan(self.err()));
        }
        if b.is_nan() {
            return (Self::nan(b.err()), Self::nan(b.err()));
        }
        if self.is_inf() || b.is_inf() {
            return (self.add_body(b, p, rm), Self::new_body(p));
        }
        let exact = self.add_full_prec(b);
        if exact.is_inf() {
            // finite operands whose exact result is past the range: `hi` follows the mode
            // (MAX toward zero, Inf otherwise), as a rounded add/mul does; `lo` is zero.
            let s = if exact.is_negative() { Sign::Neg } else { Sign::Pos };
            return (
                Self::result_to_ext_rm(Err(Error::ExponentOverflow(s)), false, true, p, rm),
                Self::new_body(p),
            );
        }
        if exact.err() == Some(Error::MemoryAllocation) {
            // ZF-11: the exact sum is too wide to store (1 + MAX needs ~2^62 bits). Neither
            // part needs it: `hi` is the correctly rounded sum, and `lo` is `a + b − hi`
            // correctly rounded to `p` bits in `rm`, inexact-flagged when that rounding
            // loses bits (Jeff's 11:54 ruling). `hi + lo` is then the exact sum whenever `lo` fits in `p` bits.
            return self.two_sum_rounded(b, p, rm);
        }
        let mut hi = exact.clone();
        if let Err(err) = hi.set_precision_body(p, rm) {
            return (Self::nan(Some(err)), Self::nan(Some(err)));
        }
        let lo = exact.sub_full_prec(&hi);
        (hi, Self::normalize_eft_lo(lo, p))
    }

    /// [`Self::two_sum`] without the full-width exact sum (ZF-11).
    fn two_sum_rounded(&self, b: &Self, p: usize, rm: RoundingMode) -> (Self, Self) {
        let hi = ExactNum::add_ref_body(self, b, p, rm);
        if hi.is_nan() {
            return (hi.clone(), hi);
        }
        if hi.is_inf() {
            return (hi, Self::new_body(p));
        }
        // The exact sum is wide only when the exponents are far apart, so `hi` is within an ulp
        // of the larger operand and `big − hi` is narrow and exact. Then `lo = (big − hi) + small`
        // exactly, and one rounded add gives it correctly rounded.
        let (big, small) = if self.abs_cmp(b) == Some(-1) { (b, self) } else { (self, b) };
        let d = big.sub_full_prec(&hi);
        if d.is_nan() {
            return (Self::nan(d.err()), Self::nan(d.err()));
        }
        let lo = ExactNum::add_ref_body(&d, small, p, rm);
        (hi, Self::normalize_eft_lo(lo, p))
    }

    fn normalize_eft_lo(lo: Self, p: usize) -> Self {
        if lo.is_nan() {
            return lo;
        }
        if lo.is_zero() {
            let mut z = Self::new_body(p);
            z.set_inexact(lo.inexact_accumulated());
            return z;
        }
        lo
    }

    /// Two-product: `(hi, lo)` with `hi` rounded to `p` bits using `rm` and `hi + lo` equal to the
    /// exact product of finite operands (via [`mul_full_prec`](Self::mul_full_prec)).
    ///
    /// Accuracy: correctly-rounded
    pub fn two_product(&self, b: &Self, p: usize, rm: RoundingMode) -> (Self, Self) {
        if !crate::defs::precision_in_range(p) {
            return crate::defs::Refuse::refused();
        }
        self.two_product_body(b, p, rm)
    }

    /// Body of [`Self::two_product`]: the same computation without the ceiling check, for the kernels at
    /// working widths up to `MAX_INTERNAL_WORKING_WIDTH`.
    pub(crate) fn two_product_body(&self, b: &Self, p: usize, rm: RoundingMode) -> (Self, Self) {
        if self.is_nan() {
            return (Self::nan(self.err()), Self::nan(self.err()));
        }
        if b.is_nan() {
            return (Self::nan(b.err()), Self::nan(b.err()));
        }
        if self.is_inf() || b.is_inf() {
            return (ExactNum::mul_ref_body(self, b, p, rm), Self::new_body(p));
        }
        let exact = self.mul_full_prec(b);
        if exact.is_inf() {
            // finite operands whose exact result is past the range: `hi` follows the mode
            // (MAX toward zero, Inf otherwise), as a rounded add/mul does; `lo` is zero.
            let s = if exact.is_negative() { Sign::Neg } else { Sign::Pos };
            return (
                Self::result_to_ext_rm(Err(Error::ExponentOverflow(s)), false, true, p, rm),
                Self::new_body(p),
            );
        }
        let mut hi = exact.clone();
        if let Err(err) = hi.set_precision_body(p, rm) {
            return (Self::nan(Some(err)), Self::nan(Some(err)));
        }
        let lo = exact.sub_full_prec(&hi);
        (hi, Self::normalize_eft_lo(lo, p))
    }

    /// Sum `xs` at extra working precision and round once to `p` bits.
    ///
    /// Accuracy: correctly-rounded
    pub fn fused_sum(xs: &[Self], p: usize, rm: RoundingMode) -> Self {
        if !crate::defs::precision_in_range(p) {
            return crate::defs::Refuse::refused();
        }
        Self::fused_sum_body(xs, p, rm)
    }

    /// Body of [`Self::fused_sum`]: the same computation without the ceiling check, for the kernels at
    /// working widths up to `MAX_INTERNAL_WORKING_WIDTH`.
    pub(crate) fn fused_sum_body(xs: &[Self], p: usize, rm: RoundingMode) -> Self {
        let xs_c: Vec<Self> = xs.iter().map(|v| v.exact_copy_ext()).collect();
        Self::round_exact(xs.iter().any(|v| v.inexact_accumulated()), p, rm, |q, r| {
            Self::fused_sum_word(&xs_c, q, r)
        })
    }

    /// Word-precision implementation of [`Self::fused_sum`].
    fn fused_sum_word(xs: &[Self], p: usize, rm: RoundingMode) -> Self {
        if xs.is_empty() {
            return Self::new_body(p);
        }
        let extra = log2_ceil(xs.len().max(1)).saturating_add(2);
        let p_wrk = match p
            .checked_add(WORD_BIT_SIZE)
            .and_then(|v| v.checked_add(extra))
        {
            Some(v) => v,
            None => return Self::nan(Some(Error::InvalidArgument)),
        };
        let mut acc = Self::new_body(p_wrk);
        for x in xs {
            acc = acc.add_body(x, p_wrk, RoundingMode::None);
        }
        if let Err(err) = acc.set_precision_body(p, rm) {
            return Self::nan(Some(err));
        }
        acc
    }

    /// Dot product of equal-length slices: extra-precision `∑ xs[i]*ys[i]`, then one round to `p`.
    /// Length mismatch yields NaN (`InvalidArgument`).
    ///
    /// Accuracy: correctly-rounded
    pub fn fused_dot(xs: &[Self], ys: &[Self], p: usize, rm: RoundingMode) -> Self {
        if !crate::defs::precision_in_range(p) {
            return crate::defs::Refuse::refused();
        }
        Self::fused_dot_body(xs, ys, p, rm)
    }

    /// Body of [`Self::fused_dot`]: the same computation without the ceiling check, for the kernels at
    /// working widths up to `MAX_INTERNAL_WORKING_WIDTH`.
    pub(crate) fn fused_dot_body(xs: &[Self], ys: &[Self], p: usize, rm: RoundingMode) -> Self {
        let xs_c: Vec<Self> = xs.iter().map(|v| v.exact_copy_ext()).collect();
        let ys_c: Vec<Self> = ys.iter().map(|v| v.exact_copy_ext()).collect();
        Self::round_exact(
            xs.iter().any(|v| v.inexact_accumulated())
                || ys.iter().any(|v| v.inexact_accumulated()),
            p,
            rm,
            |q, r| Self::fused_dot_word(&xs_c, &ys_c, q, r),
        )
    }

    /// Word-precision implementation of [`Self::fused_dot`].
    fn fused_dot_word(xs: &[Self], ys: &[Self], p: usize, rm: RoundingMode) -> Self {
        if xs.len() != ys.len() {
            return Self::nan(Some(Error::InvalidArgument));
        }
        if xs.is_empty() {
            return Self::new_body(p);
        }
        let extra = log2_ceil(xs.len().max(1)).saturating_add(2);
        let p_wrk = match p
            .checked_add(WORD_BIT_SIZE)
            .and_then(|v| v.checked_add(extra))
        {
            Some(v) => v,
            None => return Self::nan(Some(Error::InvalidArgument)),
        };
        let mut acc = Self::new_body(p_wrk);
        for (x, y) in xs.iter().zip(ys.iter()) {
            let prod = ExactNum::mul_ref_body(x, y, p_wrk, RoundingMode::None);
            acc = acc.add_body(&prod, p_wrk, RoundingMode::None);
        }
        if let Err(err) = acc.set_precision_body(p, rm) {
            return Self::nan(Some(err));
        }
        acc
    }

    /// Horner evaluation `a₀ + x(a₁ + x(a₂ + …))` with fused multiply-add at extra working precision,
    /// then one round to `p`. `coeffs[0]` is the constant term (lowest degree first).
    /// Empty `coeffs` yields zero.
    ///
    /// Accuracy: correctly-rounded
    pub fn polyval(coeffs: &[Self], x: &Self, p: usize, rm: RoundingMode) -> Self {
        if !crate::defs::precision_in_range(p) {
            return crate::defs::Refuse::refused();
        }
        Self::polyval_body(coeffs, x, p, rm)
    }

    /// Body of [`Self::polyval`]: the same computation without the ceiling check, for the kernels at
    /// working widths up to `MAX_INTERNAL_WORKING_WIDTH`.
    pub(crate) fn polyval_body(coeffs: &[Self], x: &Self, p: usize, rm: RoundingMode) -> Self {
        let x_c = x.exact_copy_ext();
        let coeffs_c: Vec<Self> = coeffs.iter().map(|v| v.exact_copy_ext()).collect();
        Self::round_exact(
            x.inexact_accumulated() || coeffs.iter().any(|v| v.inexact_accumulated()),
            p,
            rm,
            |q, r| Self::polyval_word(&coeffs_c, &x_c, q, r),
        )
    }

    /// Word-precision implementation of [`Self::polyval`].
    fn polyval_word(coeffs: &[Self], x: &Self, p: usize, rm: RoundingMode) -> Self {
        if coeffs.is_empty() {
            return Self::new_body(p);
        }
        let extra = log2_ceil(coeffs.len().max(1)).saturating_add(2);
        let p_wrk = match p
            .checked_add(WORD_BIT_SIZE)
            .and_then(|v| v.checked_add(extra))
        {
            Some(v) => v,
            None => return Self::nan(Some(Error::InvalidArgument)),
        };
        let mut acc = coeffs[coeffs.len() - 1].clone();
        if let Err(err) = acc.set_precision_body(p_wrk, RoundingMode::None) {
            return Self::nan(Some(err));
        }
        for a in coeffs.iter().rev().skip(1) {
            acc = acc.fma_body(x, a, p_wrk, RoundingMode::None);
        }
        if let Err(err) = acc.set_precision_body(p, rm) {
            return Self::nan(Some(err));
        }
        acc
    }

    /// Alias of [`Self::fma`].
    ///
    /// Accuracy: correctly-rounded
    pub fn mul_add(&self, b: &Self, c: &Self, p: usize, rm: RoundingMode) -> Self {
        if !crate::defs::precision_in_range(p) {
            return crate::defs::Refuse::refused();
        }
        self.mul_add_body(b, c, p, rm)
    }

    /// Body of [`Self::mul_add`]: the same computation without the ceiling check, for the kernels at
    /// working widths up to `MAX_INTERNAL_WORKING_WIDTH`.
    pub(crate) fn mul_add_body(&self, b: &Self, c: &Self, p: usize, rm: RoundingMode) -> Self {
        let x = self.exact_copy_ext();
        let b_c = b.exact_copy_ext();
        let c_c = c.exact_copy_ext();
        Self::round_exact(
            self.inexact_accumulated() || b.inexact_accumulated() || c.inexact_accumulated(),
            p,
            rm,
            |q, r| x.mul_add_word(&b_c, &c_c, q, r),
        )
    }

    /// Word-precision implementation of [`Self::mul_add`].
    fn mul_add_word(&self, b: &Self, c: &Self, p: usize, rm: RoundingMode) -> Self {
        if self.is_nan() {
            return Self::nan(self.err());
        }
        if b.is_nan() {
            return Self::nan(b.err());
        }
        if c.is_nan() {
            return Self::nan(c.err());
        }
        match (&self.inner, &b.inner, &c.inner) {
            (Flavor::Value(a), Flavor::Value(bv), Flavor::Value(cv)) => {
                Self::result_to_ext_rm(a.mul_add(bv, cv, p, rm), false, true, p, rm)
            }
            _ => self.fma_body(b, c, p, rm),
        }
    }

    fn mul_op(&self, d2: &Self, p: usize, rm: RoundingMode, full_prec: bool) -> Self {
        match &self.inner {
            Flavor::Value(v1) => {
                match &d2.inner {
                    Flavor::Value(v2) => Self::result_to_ext_rm(
                        if full_prec {
                            v1.mul_full_prec(v2)
                        } else {
                            ExactNumNumber::exact_bits(p, rm, |q, r| v1.mul_per_op(v2, q, r))
                        },
                        v1.is_zero(),
                        v1.sign() == v2.sign(),
                        p,
                        rm,
                    ),
                    Flavor::Inf(s2) => {
                        if v1.is_zero() {
                            // 0*inf
                            invalid_op()
                        } else {
                            let s = if v1.sign() == *s2 { Sign::Pos } else { Sign::Neg };
                            ExactNum {
                                inner: Flavor::Inf(s),
                            }
                        }
                    }
                    Flavor::NaN(err) => Self::nan(*err),
                }
            }
            Flavor::Inf(s1) => {
                match &d2.inner {
                    Flavor::Value(v2) => {
                        if v2.is_zero() {
                            // inf*0
                            invalid_op()
                        } else {
                            let s = if v2.sign() == *s1 { Sign::Pos } else { Sign::Neg };
                            ExactNum {
                                inner: Flavor::Inf(s),
                            }
                        }
                    }
                    Flavor::Inf(s2) => {
                        let s = if s1 == s2 { Sign::Pos } else { Sign::Neg };
                        ExactNum {
                            inner: Flavor::Inf(s),
                        }
                    }
                    Flavor::NaN(err) => Self::nan(*err),
                }
            }
            Flavor::NaN(err) => Self::nan(*err),
        }
    }

    /// Divides `self` by `d2` and returns the result of the operation with precision `p` rounded according to `rm`.
    /// The result is rounded at exactly `p` bits (storage is still a whole number of words);
    /// with `RoundingMode::None` the result keeps the storage precision.
    /// The function returns NaN if the precision `p` is incorrect.
    ///
    /// Accuracy: correctly-rounded
    pub fn div(self, d2: &Self, p: usize, rm: RoundingMode) -> Self {
        if !crate::defs::precision_in_range(p) {
            return crate::defs::Refuse::refused();
        }
        self.div_body(d2, p, rm)
    }

    /// Body of [`Self::div`]: the same computation without the ceiling check, for the kernels at
    /// working widths up to `MAX_INTERNAL_WORKING_WIDTH`.
    pub(crate) fn div_body(self, d2: &Self, p: usize, rm: RoundingMode) -> Self {
        self.div_op(d2, p, rm)
    }

    /// Divides `self` by `d2` exactly: `Ok(Some(q))` when the quotient is representable with
    /// `p` bits (word-rounded) inside the exponent range, including the subnormal grid, and
    /// `Ok(None)` when it is not (it would round, overflow, or underflow). `q` is the value
    /// [`Self::div`] returns in every rounding mode, and `q.inexact()` is false.
    ///
    /// `±Inf / finite` is `Some(±Inf)` and `finite / ±Inf` is `Some(±0)`.
    ///
    /// ## Errors
    ///
    ///  - InvalidArgument: an incorrect precision (`p == 0` or too large). The precision is
    ///    checked first, so `x / 0` with `p == 0` is InvalidArgument, not DivisionByZero.
    ///  - Then, in this order: a NaN operand gives its own error kind (InvalidArgument when it
    ///    has none); `0 / 0` is InvalidArgument; `x / 0` with `x` non-zero (Inf included) is
    ///    DivisionByZero; `±Inf / ±Inf` (any signs) is InvalidArgument.
    ///
    /// Accuracy: exact
    pub fn div_exact(&self, d2: &Self, p: usize) -> Result<Option<Self>, Error> {
        if !crate::defs::precision_in_range(p) {
            return crate::defs::Refuse::refused();
        }
        self.div_exact_body(d2, p)
    }

    /// Body of [`Self::div_exact`]: the same computation without the ceiling check, for the kernels at
    /// working widths up to `MAX_INTERNAL_WORKING_WIDTH`.
    pub(crate) fn div_exact_body(&self, d2: &Self, p: usize) -> Result<Option<Self>, Error> {
        ExactNumNumber::prec_assertion(p)?;
        if let Flavor::NaN(err) = &self.inner {
            return Err(err.unwrap_or(Error::InvalidArgument));
        }
        if let Flavor::NaN(err) = &d2.inner {
            return Err(err.unwrap_or(Error::InvalidArgument));
        }
        if d2.is_zero() {
            return Err(if self.is_zero() {
                Error::InvalidArgument
            } else {
                Error::DivisionByZero
            });
        }
        // Toward zero: an overflow saturates to the largest finite value (marked inexact) and an
        // underflow rounds to zero or the subnormal grid (marked inexact), never to Inf.
        let q = self.div_op(d2, p, RoundingMode::ToZero);
        if let Flavor::NaN(err) = &q.inner {
            return Err(err.unwrap_or(Error::InvalidArgument));
        }
        let finite = matches!(self.inner, Flavor::Value(_)) && matches!(d2.inner, Flavor::Value(_));
        if finite && q.inexact() {
            Ok(None)
        } else {
            Ok(Some(q))
        }
    }

    fn div_op(&self, d2: &Self, p: usize, rm: RoundingMode) -> Self {
        match &self.inner {
            Flavor::Value(v1) => match &d2.inner {
                Flavor::Value(v2) => Self::result_to_ext_rm(
                    ExactNumNumber::exact_bits(p, rm, |q, r| v1.div_per_op(v2, q, r)),
                    v1.is_zero(),
                    v1.sign() == v2.sign(),
                    p,
                    rm,
                ),
                Flavor::Inf(s2) => {
                    // IEEE 754: the zero quotient takes the sign of the quotient.
                    let z = Self::new_body(v1.mantissa_max_bit_len());
                    if v1.sign() == *s2 {
                        z
                    } else {
                        -z
                    }
                }
                Flavor::NaN(err) => Self::nan(*err),
            },
            Flavor::Inf(s1) => match &d2.inner {
                Flavor::Value(v) => {
                    if *s1 == v.sign() {
                        INF_POS
                    } else {
                        INF_NEG
                    }
                }
                Flavor::Inf(_) => invalid_op(),
                Flavor::NaN(err) => Self::nan(*err),
            },
            Flavor::NaN(err) => Self::nan(*err),
        }
    }

    /// Returns the remainder of division of `|self|` by `|d2|`. The sign of the result is set to the sign of `self`.
    ///
    /// The remainder is always exact: its last bit is no finer than the finer of the two
    /// operands' last bits and it is smaller than both, so it fits without rounding. It takes
    /// no precision or rounding mode, and `inexact()` is false.
    ///
    /// Accuracy: correctly-rounded (the remainder is exact)
    pub fn rem(&self, d2: &Self) -> Self {
        match &self.inner {
            Flavor::Value(v1) => match &d2.inner {
                Flavor::Value(v2) => {
                    // The remainder is exact; its flag reports this operation, which never
                    // rounds, and the accumulated flag keeps both operands' history.
                    let inputs = v1.inexact() || v2.inexact();
                    // `rem` never rounds: the flag it leaves on its result is the operands' history.
                    let r = v1.rem(v2).map(|mut r| {
                        r.set_inexact(false);
                        r.finish_flags(inputs, true);
                        r
                    });
                    Self::result_to_ext(r, v1.is_zero(), v1.sign() == v2.sign())
                }
                Flavor::Inf(_) => self.clone(),
                Flavor::NaN(err) => Self::nan(*err),
            },
            Flavor::Inf(_) => invalid_op(),
            Flavor::NaN(err) => Self::nan(*err),
        }
    }

    /// Compares `self` to `d2`.
    /// Returns positive if `self` > `d2`, negative if `self` < `d2`, zero if `self` == `d2`, None if `self` or `d2` is NaN.
    /// The non-zero results are exactly `1` and `-1`.
    pub fn compare(&self, d2: &ExactNum) -> Option<SignedWord> {
        self.cmp_raw(d2).map(SignedWord::signum)
    }

    /// [`compare`](Self::compare) before normalization: equal exponents return the mantissa word difference.
    fn cmp_raw(&self, d2: &ExactNum) -> Option<SignedWord> {
        match &self.inner {
            Flavor::Value(v1) => match &d2.inner {
                Flavor::Value(v2) => Some(v1.cmp(v2)),
                Flavor::Inf(s2) => {
                    if *s2 == Sign::Pos {
                        Some(-1)
                    } else {
                        Some(1)
                    }
                }
                Flavor::NaN(_) => None,
            },
            Flavor::Inf(s1) => match &d2.inner {
                Flavor::Value(_) => Some(*s1 as SignedWord),
                Flavor::Inf(s2) => Some(*s1 as SignedWord - *s2 as SignedWord),
                Flavor::NaN(_) => None,
            },
            Flavor::NaN(_) => None,
        }
    }

    /// Compares the absolute value of `self` to the absolute value of `d2`.
    /// Returns positive if `|self|` is greater than `|d2|`, negative if `|self|` is smaller than `|d2|`, 0 if `|self|` equals to `|d2|`, None if `self` or `d2` is NaN.
    /// The non-zero results are exactly `1` and `-1`.
    pub fn abs_cmp(&self, d2: &Self) -> Option<SignedWord> {
        self.abs_cmp_raw(d2).map(SignedWord::signum)
    }

    fn abs_cmp_raw(&self, d2: &Self) -> Option<SignedWord> {
        match &self.inner {
            Flavor::Value(v1) => match &d2.inner {
                Flavor::Value(v2) => Some(v1.abs_cmp(v2)),
                Flavor::Inf(_) => Some(-1),
                Flavor::NaN(_) => None,
            },
            Flavor::Inf(_) => match &d2.inner {
                Flavor::Value(_) => Some(1),
                Flavor::Inf(_) => Some(0),
                Flavor::NaN(_) => None,
            },
            Flavor::NaN(_) => None,
        }
    }

    /// Reverses the sign of `self`.
    pub fn inv_sign(&mut self) {
        match &mut self.inner {
            Flavor::Value(v1) => v1.inv_sign(),
            Flavor::Inf(s) => self.inner = Flavor::Inf(s.invert()),
            Flavor::NaN(_) => {}
        }
    }

    /// Compute the power of `self` to the `n` with precision `p`. The result is rounded using the rounding mode `rm`.
    /// This function requires constants cache `cc` for computing the result.
    /// Precision is rounded upwards to the word size.
    /// The function returns NaN if the precision `p` is incorrect.
    ///
    /// Accuracy: correctly-rounded
    pub fn pow(&self, n: &Self, p: usize, rm: RoundingMode, cc: &mut Consts) -> Self {
        if !crate::defs::precision_in_range(p) {
            return crate::defs::Refuse::refused();
        }
        self.pow_body(n, p, rm, cc)
    }

    /// Body of [`Self::pow`]: the same computation without the ceiling check, for the kernels at
    /// working widths up to `MAX_INTERNAL_WORKING_WIDTH`.
    pub(crate) fn pow_body(&self, n: &Self, p: usize, rm: RoundingMode, cc: &mut Consts) -> Self {
        let x = self.exact_copy_ext();
        let n_c = n.exact_copy_ext();
        Self::round_exact(
            self.inexact_accumulated() || n.inexact_accumulated(),
            p,
            rm,
            |q, r| x.pow_word(&n_c, q, r, cc),
        )
    }

    /// Word-precision implementation of [`Self::pow`].
    fn pow_word(&self, n: &Self, p: usize, rm: RoundingMode, cc: &mut Consts) -> Self {
        // pow(x, +-0) = 1 and pow(+1, y) = 1 for every x and y, NaN included (C99 F.9.4.4, MPFR).
        let base_is_one = matches!(&self.inner, Flavor::Value(v)
            if v.is_positive() && v.abs_cmp(&crate::common::consts::ONE) == 0);
        if n.is_zero() || base_is_one {
            // from_u8 rejects p < 8; from_word is valid at any p >= MIN_PRECISION.
            return Self::from_word_body(1, p);
        }
        match &self.inner {
            Flavor::Value(v1) => {
                match &n.inner {
                    // 0^(-n) is a pole (Inf in every mode); any other overflow follows `rm`.
                    Flavor::Value(v2) if v1.is_zero() => {
                        Self::result_to_ext(v1.pow(v2, p, rm, cc), true, v1.sign() == v2.sign())
                    }
                    Flavor::Value(v2) => Self::result_to_ext_rm(
                        v1.pow(v2, p, rm, cc),
                        false,
                        v1.sign() == v2.sign(),
                        p,
                        rm,
                    ),
                    Flavor::Inf(s2) => {
                        // v1^(+-inf) as in IEEE 754 / MPFR: decided by |v1| against 1, whatever the sign of v1.
                        let val = v1.abs_cmp(&crate::common::consts::ONE);
                        if val == 0 {
                            // from_u8 rejects p < 8; from_word is valid at any p >= MIN_PRECISION.
                            Self::from_word_body(1, p)
                        } else if (val > 0) == s2.is_positive() {
                            INF_POS
                        } else {
                            Self::new_body(p)
                        }
                    }
                    Flavor::NaN(err) => Self::nan(*err),
                }
            }
            Flavor::Inf(s1) => {
                match &n.inner {
                    Flavor::Value(v2) => {
                        // inf ^ v2
                        if v2.is_zero() {
                            // from_u8 rejects p < 8; from_word is valid at any p >= MIN_PRECISION.
                            Self::from_word_body(1, p)
                        } else if v2.is_positive() {
                            if s1.is_negative() && v2.is_odd_int() {
                                // v2 is odd and has no fractional part.
                                INF_NEG
                            } else {
                                INF_POS
                            }
                        } else {
                            // (+-inf)^(negative): a zero, negative only for -inf to an odd integer.
                            let mut z = Self::new_body(p);
                            if s1.is_negative() && v2.is_odd_int() {
                                z.set_sign(Sign::Neg);
                            }
                            z
                        }
                    }
                    Flavor::Inf(s2) => {
                        // inf^inf
                        if s2.is_positive() {
                            INF_POS
                        } else {
                            Self::new_body(p)
                        }
                    }
                    Flavor::NaN(err) => Self::nan(*err),
                }
            }
            Flavor::NaN(err) => Self::nan(*err),
        }
    }

    /// Compute the power of `self` to the integer `n` with precision `p`. The result is rounded using the rounding mode `rm`.
    /// Precision is rounded upwards to the word size.
    /// The function returns NaN if the precision `p` is incorrect. `x^0` is exactly 1 for every `x`, NaN included.
    ///
    /// Accuracy: correctly-rounded
    pub fn powi(&self, n: usize, p: usize, rm: RoundingMode) -> Self {
        if !crate::defs::precision_in_range(p) {
            return crate::defs::Refuse::refused();
        }
        self.powi_body(n, p, rm)
    }

    /// Body of [`Self::powi`]: the same computation without the ceiling check, for the kernels at
    /// working widths up to `MAX_INTERNAL_WORKING_WIDTH`.
    pub(crate) fn powi_body(&self, n: usize, p: usize, rm: RoundingMode) -> Self {
        let x = self.exact_copy_ext();
        Self::round_exact(self.inexact_accumulated(), p, rm, |q, r| {
            x.powi_word(n, q, r)
        })
    }

    /// Word-precision implementation of [`Self::powi`].
    fn powi_word(&self, n: usize, p: usize, rm: RoundingMode) -> Self {
        match &self.inner {
            Flavor::Value(v1) => Self::result_to_ext_rm(v1.powi(n, p, rm), false, true, p, rm),
            Flavor::Inf(s1) => {
                // inf ^ v2
                if n == 0 {
                    // from_u8 rejects p < 8; from_word is valid at any p >= MIN_PRECISION.
                    Self::from_word_body(1, p)
                } else if s1.is_negative() && (n & 1 == 1) {
                    INF_NEG
                } else {
                    INF_POS
                }
            }
            // pown(x, 0) = 1 for every x, NaN included (IEEE 754-2019 9.2.1, C99 F.9.4.4), as in `pow`.
            Flavor::NaN(_) if n == 0 => Self::from_word_body(1, p),
            Flavor::NaN(err) => Self::nan(*err),
        }
    }

    /// Compute the power of `self` to the signed integer `n` with precision `p`. The result is rounded using the rounding mode `rm`.
    /// Precision is rounded upwards to the word size.
    /// Negative `n` is a reciprocal of the corresponding positive power.
    /// The function returns NaN if the precision `p` is incorrect, or Inf if `self` is zero and `n` is negative.
    /// `x^0` is exactly 1 for every `x`, NaN included. At `x = +-0` and `x = +-Inf` an odd `n` keeps the sign of `x`
    /// and an even `n` gives `+` (IEEE 754-2019 9.2.1 `pown`): `(-Inf)^(-1) = -0`, `(-0)^(-1) = -Inf`.
    ///
    /// Accuracy: correctly-rounded
    pub fn powsi(&self, n: i64, p: usize, rm: RoundingMode) -> Self {
        if !crate::defs::precision_in_range(p) {
            return crate::defs::Refuse::refused();
        }
        self.powsi_body(n, p, rm)
    }

    /// Body of [`Self::powsi`]: the same computation without the ceiling check, for the kernels at
    /// working widths up to `MAX_INTERNAL_WORKING_WIDTH`.
    pub(crate) fn powsi_body(&self, n: i64, p: usize, rm: RoundingMode) -> Self {
        let x = self.exact_copy_ext();
        Self::round_exact(self.inexact_accumulated(), p, rm, |q, r| {
            x.powsi_word(n, q, r)
        })
    }

    /// Word-precision implementation of [`Self::powsi`].
    fn powsi_word(&self, n: i64, p: usize, rm: RoundingMode) -> Self {
        match &self.inner {
            // (-0)^(negative odd n) is -Inf: the pole takes the sign of the base only for odd n.
            Flavor::Value(v1) => Self::result_to_ext_rm(
                v1.powsi(n, p, rm),
                false,
                !(v1.is_negative() && n & 1 == 1),
                p,
                rm,
            ),
            Flavor::Inf(s1) => {
                // An odd n keeps the sign of the base (IEEE 754-2019 9.2.1 pown).
                let neg = s1.is_negative() && (n & 1 == 1);
                match n.cmp(&0) {
                    // from_u8 rejects p < 8; from_word is valid at any p >= MIN_PRECISION.
                    core::cmp::Ordering::Equal => Self::from_word_body(1, p),
                    // (+-inf)^(negative n) is a zero, negative only for -inf to an odd n.
                    core::cmp::Ordering::Less => {
                        let mut z = Self::new_body(p);
                        if neg {
                            z.set_sign(Sign::Neg);
                        }
                        z
                    }
                    core::cmp::Ordering::Greater if neg => INF_NEG,
                    core::cmp::Ordering::Greater => INF_POS,
                }
            }
            // pown(x, 0) = 1 for every x, NaN included (IEEE 754-2019 9.2.1, C99 F.9.4.4), as in `pow`.
            Flavor::NaN(_) if n == 0 => Self::from_word_body(1, p),
            Flavor::NaN(err) => Self::nan(*err),
        }
    }

    /// Computes the logarithm base `n` of a number with precision `p`. The result is rounded using the rounding mode `rm`.
    /// This function requires constants cache `cc` for computing the result.
    /// Precision is rounded upwards to the word size.
    /// The function returns NaN if the precision `p` is incorrect.
    /// Base 0 follows `ln x / ln n` with IEEE division by `ln 0 = -Inf`: `-0` for `x >= 1`,
    /// `+0` for `0 < x < 1`, and NaN for `x <= 0` and `x = +Inf`.
    ///
    /// Accuracy: correctly-rounded
    pub fn log(&self, n: &Self, p: usize, rm: RoundingMode, cc: &mut Consts) -> Self {
        if !crate::defs::precision_in_range(p) {
            return crate::defs::Refuse::refused();
        }
        self.log_body(n, p, rm, cc)
    }

    /// Body of [`Self::log`]: the same computation without the ceiling check, for the kernels at
    /// working widths up to `MAX_INTERNAL_WORKING_WIDTH`.
    pub(crate) fn log_body(&self, n: &Self, p: usize, rm: RoundingMode, cc: &mut Consts) -> Self {
        if p < crate::defs::MIN_PRECISION {
            return Self::nan(Some(Error::InvalidArgument));
        }
        let mut r = self.log_word(n, p, rm, cc);
        // Two finite operands round once at `p` through `exact_bits` (per-operation flag); the other
        // results are fixed values that only carry the operands' history.
        let both_finite = matches!(
            (&self.inner, &n.inner),
            (Flavor::Value(_), Flavor::Value(_))
        );
        if let (false, Flavor::Value(v)) = (both_finite, &mut r.inner) {
            v.finish_flags(self.inexact_accumulated() || n.inexact_accumulated(), true);
        }
        r
    }

    /// Word-precision implementation of [`Self::log`].
    fn log_word(&self, n: &Self, p: usize, rm: RoundingMode, cc: &mut Consts) -> Self {
        match &self.inner {
            Flavor::Value(v1) => {
                match &n.inner {
                    Flavor::Value(v2) => {
                        if v2.is_zero() {
                            // log_0(x) = ln x / ln 0 = ln x / (-Inf) with IEEE division: -0 for
                            // x >= 1 (ln 1 = +0 gives -0 too), +0 for 0 < x < 1, NaN for x <= 0.
                            if v1.is_zero() || v1.is_negative() {
                                return NAN;
                            }
                            let ge_one = match ExactNumNumber::from_word(1, WORD_BIT_SIZE) {
                                Ok(one) => v1.cmp(&one) >= 0,
                                Err(e) => return Self::nan(Some(e)),
                            };
                            let z = Self::new_body(p);
                            return if ge_one { z.neg() } else { z };
                        }
                        Self::result_to_ext(
                            ExactNumNumber::exact_bits(p, rm, |q, r| v1.log(v2, q, r, cc)).map(
                                |mut r| {
                                    // Pin the per-operation flag (a word-multiple `p` leaves it implicit).
                                    let rounded = r.op_inexact();
                                    r.set_op_inexact(rounded);
                                    r
                                },
                            ),
                            false,
                            true,
                        )
                    }
                    Flavor::Inf(s2) => {
                        // v1.log(inf)
                        if s2.is_positive() {
                            Self::new_body(p)
                        } else {
                            NAN
                        }
                    }
                    Flavor::NaN(err) => Self::nan(*err),
                }
            }
            Flavor::Inf(s1) => {
                if *s1 == Sign::Neg {
                    // -inf.log(any)
                    NAN
                } else {
                    match &n.inner {
                        Flavor::Value(v2) => {
                            // +inf.log(v2); base 0: ln(+Inf) / ln 0 = Inf / -Inf is NaN
                            if v2.is_zero() {
                                NAN
                            } else if v2.exponent() <= 0 {
                                INF_NEG
                            } else {
                                INF_POS
                            }
                        }
                        Flavor::Inf(_) => NAN, // +inf.log(inf)
                        Flavor::NaN(err) => Self::nan(*err),
                    }
                }
            }
            Flavor::NaN(err) => Self::nan(*err),
        }
    }

    /// Returns true if `self` is positive.
    /// The function returns false if `self` is NaN.
    pub fn is_positive(&self) -> bool {
        match &self.inner {
            Flavor::Value(v) => v.is_positive(),
            Flavor::Inf(s) => *s == Sign::Pos,
            Flavor::NaN(_) => false,
        }
    }

    /// Returns true if `self` is negative.
    /// The function returns false if `self` is NaN.
    pub fn is_negative(&self) -> bool {
        match &self.inner {
            Flavor::Value(v) => v.is_negative(),
            Flavor::Inf(s) => *s == Sign::Neg,
            Flavor::NaN(_) => false,
        }
    }

    /// Returns true if `self` is subnormal. A number is subnormal if the most significant bit of the mantissa is not equal to 1.
    pub fn is_subnormal(&self) -> bool {
        if let Flavor::Value(v) = &self.inner {
            return v.is_subnormal();
        }
        false
    }

    /// Returns true if `self` is zero.
    pub fn is_zero(&self) -> bool {
        match &self.inner {
            Flavor::Value(v) => v.is_zero(),
            Flavor::Inf(_) => false,
            Flavor::NaN(_) => false,
        }
    }

    /// Restricts the value of `self` to an interval determined by the values of `min` and `max`.
    /// The function returns `max` if `self` is greater than `max`, `min` if `self` is less than `min`, and `self` otherwise.
    /// If either argument is NaN or `min` is greater than `max`, the function returns NaN.
    pub fn clamp<'a>(&'a self, min: &'a Self, max: &'a Self) -> &'a Self {
        if self.is_nan()
            || min.is_nan()
            || max.is_nan()
            || matches!(max.compare(min), Some(c) if c < 0)
        {
            &NAN_VALUE
        } else if matches!(self.compare(min), Some(c) if c < 0) {
            min
        } else if matches!(self.compare(max), Some(c) if c > 0) {
            max
        } else {
            self
        }
    }

    /// Returns `d1` if `d1` is greater than `self`, or `self` otherwise (a borrow of one of the two
    /// operands, no copy). If either argument is NaN, the function returns NaN.
    pub fn max<'a>(&'a self, d1: &'a Self) -> &'a Self {
        if self.is_nan() || d1.is_nan() {
            &NAN_VALUE
        } else if matches!(self.compare(d1), Some(c) if c < 0) {
            d1
        } else {
            self
        }
    }

    /// Returns `d1` if `d1` is less than `self`, or `self` otherwise (a borrow of one of the two
    /// operands, no copy). If either argument is NaN, the function returns NaN.
    pub fn min<'a>(&'a self, d1: &'a Self) -> &'a Self {
        if self.is_nan() || d1.is_nan() {
            &NAN_VALUE
        } else if matches!(self.compare(d1), Some(c) if c > 0) {
            d1
        } else {
            self
        }
    }

    /// Returns a ExactNum with the value -1 if `self` is negative, 1 if `self` is positive, zero otherwise.
    /// The function returns NaN If `self` is NaN.
    pub fn signum(&self) -> Self {
        if self.is_nan() {
            NAN
        } else if self.is_negative() {
            let mut ret = Self::from_u8_body(1, DEFAULT_P);
            ret.inv_sign();
            ret
        } else {
            Self::from_u8_body(1, DEFAULT_P)
        }
    }

    /// Parses a number from the string `s`.
    /// The function expects `s` to be a number in scientific format in radix `rdx`, or +-Inf, or NaN.
    /// The whole string is consumed. Trailing characters, a bare exponent such as `1e` or `1e+`,
    /// and any other malformed text produce `NaN(InvalidArgument)`.
    /// if `p` equals to usize::MAX then the precision of the resulting number is determined automatically from the input.
    ///
    /// ## Examples
    ///
    /// ```
    /// # use zenith_float_num::ExactNum;
    /// # use zenith_float_num::Radix;
    /// # use zenith_float_num::RoundingMode;
    /// # use zenith_float_num::Consts;
    /// let mut cc = Consts::new().expect("Constants cache initialized.");
    ///
    /// let n = ExactNum::parse("0.0", Radix::Bin, 64, RoundingMode::ToEven, &mut cc);
    /// assert!(n.is_zero());
    ///
    /// let n = ExactNum::parse("-Inf", Radix::Hex, 1, RoundingMode::None, &mut cc);
    /// assert!(n.is_inf_neg());
    ///
    /// let n = ExactNum::parse("NaN", Radix::Oct, 2, RoundingMode::None, &mut cc);
    /// assert!(n.is_nan());
    /// ```
    pub fn parse(s: &str, rdx: Radix, p: usize, rm: RoundingMode, cc: &mut Consts) -> Self {
        if p != usize::MAX && !crate::defs::precision_in_range(p) {
            return crate::defs::Refuse::refused();
        }
        Self::parse_body(s, rdx, p, rm, cc)
    }

    /// Body of [`Self::parse`]: the same computation without the ceiling check, for the kernels at
    /// working widths up to `MAX_INTERNAL_WORKING_WIDTH`.
    pub(crate) fn parse_body(
        s: &str,
        rdx: Radix,
        p: usize,
        rm: RoundingMode,
        cc: &mut Consts,
    ) -> Self {
        if p == usize::MAX {
            // The precision of the numeral itself: nothing to round to, so no precision to check.
            let mut r = Self::parse_word(s, rdx, p, rm, cc);
            if let Flavor::Value(v) = &mut r.inner {
                v.finish_flags(false, true);
            }
            return r;
        }
        Self::round_exact(false, p, rm, |q, r| Self::parse_word(s, rdx, q, r, cc))
    }

    /// A finite numeral whose radix exponent left the range: `MAX`/`Inf` by `rm` when above, the minimum
    /// subnormal or a signed zero by `rm` when below (any radix digit exponent below `EXPONENT_MIN` is
    /// below 2^(2 * EXPONENT_MIN), far under the smallest subnormal).
    fn parse_out_of_range(s: Sign, above: bool, p: usize, rm: RoundingMode) -> Self {
        if above {
            return Self::result_to_ext_rm(Err(Error::ExponentOverflow(s)), false, true, p, rm);
        }
        let tiny = ExactNumNumber::from_word(1, round_p(p) + WORD_BIT_SIZE).and_then(|mut t| {
            t.set_sign(s);
            let far = i128::from(crate::EXPONENT_MIN) * 2;
            t.place_scaled(far, true, p, rm)
        });
        Self::result_to_ext(tiny, false, true)
    }

    /// Word-precision implementation of [`Self::parse`].
    fn parse_word(s: &str, rdx: Radix, p: usize, rm: RoundingMode, cc: &mut Consts) -> Self {
        match crate::parser::parse(s, rdx) {
            Ok(ps) => {
                if ps.out_of_range() < 0 && rdx == Radix::Bin {
                    // 0.digits * 2^e with e below the range: exact digits, placed and rounded once.
                    let (m, s, e) = ps.raw_parts();
                    let placed =
                        ExactNumNumber::convert_from_radix(s, m, 0, rdx, usize::MAX, rm, cc)
                            .and_then(|mut v| {
                                let w = v.mantissa_max_bit_len().max(round_p(p) + WORD_BIT_SIZE);
                                v.set_precision(w, RoundingMode::None)?;
                                let at = i128::from(e) + i128::from(v.exponent());
                                v.place_scaled(at, false, p, rm)
                            });
                    Self::result_to_ext(placed, false, true)
                } else if ps.out_of_range() != 0 {
                    // A radix exponent past the range: overflow, or a magnitude far below the subnormals.
                    Self::parse_out_of_range(ps.sign(), ps.out_of_range() > 0, p, rm)
                } else if ps.is_inf() {
                    if ps.sign() == Sign::Pos {
                        INF_POS
                    } else {
                        INF_NEG
                    }
                } else if ps.is_nan() {
                    NAN
                } else {
                    let (m, s, e) = ps.raw_parts();
                    Self::result_to_ext_rm(
                        ExactNumNumber::convert_from_radix(s, m, e, rdx, p, rm, cc),
                        false,
                        true,
                        p,
                        rm,
                    )
                }
            }
            Err(e) => Self::nan(Some(e)),
        }
    }

    #[cfg(feature = "std")]
    pub(crate) fn write_str<T: Write>(
        &self,
        w: &mut T,
        rdx: Radix,
        rm: RoundingMode,
        cc: &mut Consts,
    ) -> Result<(), core::fmt::Error> {
        match &self.inner {
            Flavor::Value(v) => match v.format(rdx, rm, cc) {
                Ok(s) => w.write_str(&s),
                Err(e) => match e {
                    Error::ExponentOverflow(s) => {
                        if s.is_positive() {
                            w.write_str("Inf")
                        } else {
                            w.write_str("-Inf")
                        }
                    }
                    _ => w.write_str("Err"),
                },
            },
            Flavor::Inf(sign) => {
                let s = if sign.is_negative() { "-Inf" } else { "Inf" };
                w.write_str(s)
            }
            crate::ext::Flavor::NaN(_) => w.write_str("NaN"),
        }
    }

    /// Formats the number using radix `rdx` and rounding mode `rm`.
    /// Note, since hexadecimal digits include the character "e", the exponent part is separated
    /// from the mantissa by "_".
    /// For example, a number with mantissa `123abcdef` and exponent `123` would be formatted as `123abcdef_e+123`.
    ///
    /// ## Errors
    ///
    ///  - MemoryAllocation: failed to allocate memory for mantissa.
    ///  - ExponentOverflow: the resulting exponent becomes greater than the maximum allowed value for the exponent.
    pub fn format(&self, rdx: Radix, rm: RoundingMode, cc: &mut Consts) -> Result<String, Error> {
        let s = match &self.inner {
            Flavor::Value(v) => match v.format(rdx, rm, cc) {
                Ok(s) => return Ok(s),
                Err(e) => match e {
                    Error::ExponentOverflow(s) => {
                        if s.is_positive() {
                            "Inf"
                        } else {
                            "-Inf"
                        }
                    }
                    _ => "Err",
                },
            },
            Flavor::Inf(sign) => {
                if sign.is_negative() {
                    "-Inf"
                } else {
                    "Inf"
                }
            }
            crate::ext::Flavor::NaN(_) => "NaN",
        };

        let mut ret = String::new();
        ret.try_reserve_exact(s.len())?;
        ret.push_str(s);

        Ok(ret)
    }

    /// Wraps `self` in a [`crate::RadixFloat`] tagged with `radix` for parse/format.
    pub fn with_radix(self, radix: Radix) -> crate::radix_float::RadixFloat {
        crate::radix_float::RadixFloat::with_radix(self, radix)
    }

    /// Returns a random normalized (not subnormal) ExactNum number with exponent in the range
    /// from `exp_from` to `exp_to` inclusive. The sign can be positive and negative. Zero is excluded.
    /// Precision is rounded upwards to the word size.
    /// Function does not follow any specific distribution law.
    /// The intended use of this function is for testing.
    /// The function returns NaN if the precision `p` is incorrect or when `exp_from` is less than EXPONENT_MIN or `exp_to` is greater than EXPONENT_MAX.
    #[cfg(any(test, feature = "random"))]
    pub fn random_normal(p: usize, exp_from: Exponent, exp_to: Exponent) -> Self {
        Self::result_to_ext(
            with_prec(p, || ExactNumNumber::random_normal(p, exp_from, exp_to)),
            false,
            true,
        )
    }

    /// Returns category of `self`.
    pub fn classify(&self) -> FpCategory {
        match &self.inner {
            Flavor::Value(v) => {
                if v.is_subnormal() {
                    FpCategory::Subnormal
                } else if v.is_zero() {
                    FpCategory::Zero
                } else {
                    FpCategory::Normal
                }
            }
            Flavor::Inf(_) => FpCategory::Infinite,
            Flavor::NaN(_) => FpCategory::Nan,
        }
    }

    /// Computes the arctangent of a number with precision `p`. The result is rounded using the rounding mode `rm`.
    /// This function requires constants cache `cc` for computing the result.
    /// Precision is rounded upwards to the word size.
    /// The function returns NaN if the precision `p` is incorrect.
    ///
    /// Accuracy: correctly-rounded
    pub fn atan(&self, p: usize, rm: RoundingMode, cc: &mut Consts) -> Self {
        if !crate::defs::precision_in_range(p) {
            return crate::defs::Refuse::refused();
        }
        self.atan_body(p, rm, cc)
    }

    /// Body of [`Self::atan`]: the same computation without the ceiling check, for the kernels at
    /// working widths up to `MAX_INTERNAL_WORKING_WIDTH`.
    pub(crate) fn atan_body(&self, p: usize, rm: RoundingMode, cc: &mut Consts) -> Self {
        match &self.inner {
            Flavor::Value(v) => match Self::exact_operand(v) {
                Ok((x, acc)) => Self::round_exact(acc, p, rm, |q, r| {
                    Self::result_to_ext(x.atan(q, r, cc), x.is_zero(), true)
                }),
                Err(e) => Self::result_to_ext(Err(e), false, true),
            },
            Flavor::Inf(s) => Self::result_to_ext(Self::half_pi(*s, p, rm, cc), false, true),
            Flavor::NaN(err) => Self::nan(*err),
        }
    }

    /// Computes `atan2(self, x)` with precision `p` (quadrant-aware arctangent of `self / x`).
    /// The result is rounded using the rounding mode `rm`.
    /// This function requires constants cache `cc`.
    /// Precision is rounded upwards to the word size.
    ///
    /// Accuracy: correctly-rounded
    pub fn atan2(&self, x: &Self, p: usize, rm: RoundingMode, cc: &mut Consts) -> Self {
        if !crate::defs::precision_in_range(p) {
            return crate::defs::Refuse::refused();
        }
        self.atan2_body(x, p, rm, cc)
    }

    /// Body of [`Self::atan2`]: the same computation without the ceiling check, for the kernels at
    /// working widths up to `MAX_INTERNAL_WORKING_WIDTH`.
    pub(crate) fn atan2_body(&self, x: &Self, p: usize, rm: RoundingMode, cc: &mut Consts) -> Self {
        let y_c = self.exact_copy_ext();
        let x_c = x.exact_copy_ext();
        Self::round_exact(
            self.inexact_accumulated() || x.inexact_accumulated(),
            p,
            rm,
            |q, r| y_c.atan2_word(&x_c, q, r, cc),
        )
    }

    /// Word-precision implementation of [`Self::atan2`].
    fn atan2_word(&self, x: &Self, p: usize, rm: RoundingMode, cc: &mut Consts) -> Self {
        if self.is_nan() {
            return Self::nan(self.err());
        }
        if x.is_nan() {
            return Self::nan(x.err());
        }

        match (&self.inner, &x.inner) {
            (Flavor::Inf(sy), Flavor::Inf(sx)) => {
                let mag_rm =
                    if sy.is_negative() { crate::common::util::invert_rm_for_sign(rm) } else { rm };
                let mut q = cc.pi_body(p, mag_rm);
                q = q.div_body(&ExactNum::from_word_body(4, p), p, mag_rm);
                if sx.is_negative() {
                    let three = ExactNum::from_word_body(3, p);
                    q = three.mul_body(&q, p, mag_rm);
                }
                if sy.is_negative() {
                    q.neg()
                } else {
                    q
                }
            }
            (Flavor::Inf(sy), Flavor::Value(_)) => {
                Self::result_to_ext(Self::half_pi(*sy, p, rm, cc), false, true)
            }
            (Flavor::Value(y), Flavor::Inf(sx)) => {
                if sx.is_positive() {
                    Self::result_to_ext(ExactNumNumber::new2(p, y.sign(), y.inexact()), false, true)
                } else {
                    let mag_rm = if y.is_negative() {
                        crate::common::util::invert_rm_for_sign(rm)
                    } else {
                        rm
                    };
                    let mut pi = cc.pi_body(p, mag_rm);
                    pi.set_sign(y.sign());
                    pi
                }
            }
            (Flavor::Value(y), Flavor::Value(xv)) => {
                Self::result_to_ext(y.atan2(xv, p, rm, cc), false, false)
            }
            _ => NAN,
        }
    }

    /// Computes `sqrt(self² + other²)` with precision `p`.
    /// The result is rounded using the rounding mode `rm`.
    /// Precision is rounded upwards to the word size.
    /// `hypot(±Inf, y)` and `hypot(x, ±Inf)` are `+Inf`, including when the other argument is NaN.
    ///
    /// Accuracy: correctly-rounded
    pub fn hypot(&self, other: &Self, p: usize, rm: RoundingMode) -> Self {
        if !crate::defs::precision_in_range(p) {
            return crate::defs::Refuse::refused();
        }
        self.hypot_body(other, p, rm)
    }

    /// Body of [`Self::hypot`]: the same computation without the ceiling check, for the kernels at
    /// working widths up to `MAX_INTERNAL_WORKING_WIDTH`.
    pub(crate) fn hypot_body(&self, other: &Self, p: usize, rm: RoundingMode) -> Self {
        let x = self.exact_copy_ext();
        let other_c = other.exact_copy_ext();
        Self::round_exact(
            self.inexact_accumulated() || other.inexact_accumulated(),
            p,
            rm,
            |q, r| x.hypot_word(&other_c, q, r),
        )
    }

    /// Word-precision implementation of [`Self::hypot`].
    fn hypot_word(&self, other: &Self, p: usize, rm: RoundingMode) -> Self {
        if self.is_inf() || other.is_inf() {
            return INF_POS;
        }
        if self.is_nan() {
            return Self::nan(self.err());
        }
        if other.is_nan() {
            return Self::nan(other.err());
        }
        match (&self.inner, &other.inner) {
            (Flavor::Value(a), Flavor::Value(b)) => {
                Self::result_to_ext_rm(a.hypot(b, p, rm), false, true, p, rm)
            }
            _ => NAN,
        }
    }

    /// Computes `ln(1 + self)` with precision `p`.
    /// The result is rounded using the rounding mode `rm`.
    /// This function requires constants cache `cc`.
    /// Returns `-Inf` for `self == -1`, and NaN if `self < -1`.
    ///
    /// Accuracy: correctly-rounded
    pub fn log1p(&self, p: usize, rm: RoundingMode, cc: &mut Consts) -> Self {
        if !crate::defs::precision_in_range(p) {
            return crate::defs::Refuse::refused();
        }
        self.log1p_body(p, rm, cc)
    }

    /// Body of [`Self::log1p`]: the same computation without the ceiling check, for the kernels at
    /// working widths up to `MAX_INTERNAL_WORKING_WIDTH`.
    pub(crate) fn log1p_body(&self, p: usize, rm: RoundingMode, cc: &mut Consts) -> Self {
        match &self.inner {
            Flavor::Value(v) => match Self::exact_operand(v) {
                Ok((x, acc)) => Self::round_exact(acc, p, rm, |q, r| {
                    Self::result_to_ext(x.log1p(q, r, cc), false, false)
                }),
                Err(e) => Self::result_to_ext(Err(e), false, true),
            },
            Flavor::Inf(s) => {
                if s.is_positive() {
                    INF_POS
                } else {
                    NAN
                }
            }
            Flavor::NaN(err) => Self::nan(*err),
        }
    }

    /// Computes `exp(self) - 1` with precision `p`.
    /// The result is rounded using the rounding mode `rm`.
    /// This function requires constants cache `cc`.
    ///
    /// Accuracy: correctly-rounded
    pub fn expm1(&self, p: usize, rm: RoundingMode, cc: &mut Consts) -> Self {
        if !crate::defs::precision_in_range(p) {
            return crate::defs::Refuse::refused();
        }
        self.expm1_body(p, rm, cc)
    }

    /// Body of [`Self::expm1`]: the same computation without the ceiling check, for the kernels at
    /// working widths up to `MAX_INTERNAL_WORKING_WIDTH`.
    pub(crate) fn expm1_body(&self, p: usize, rm: RoundingMode, cc: &mut Consts) -> Self {
        match &self.inner {
            Flavor::Value(v) => match Self::exact_operand(v) {
                Ok((x, acc)) => Self::round_exact(acc, p, rm, |q, r| {
                    Self::result_to_ext_rm(x.expm1(q, r, cc), false, true, q, r)
                }),
                Err(e) => Self::result_to_ext(Err(e), false, true),
            },
            Flavor::Inf(s) => {
                if s.is_positive() {
                    INF_POS
                } else {
                    ExactNum::from_i8_body(-1, p)
                }
            }
            Flavor::NaN(err) => Self::nan(*err),
        }
    }

    /// Computes the hyperbolic tangent of a number with precision `p`. The result is rounded using the rounding mode `rm`.
    /// This function requires constants cache `cc` for computing the result.
    /// Precision is rounded upwards to the word size.
    /// The function returns NaN if the precision `p` is incorrect.
    ///
    /// Accuracy: correctly-rounded
    pub fn tanh(&self, p: usize, rm: RoundingMode, cc: &mut Consts) -> Self {
        if !crate::defs::precision_in_range(p) {
            return crate::defs::Refuse::refused();
        }
        self.tanh_body(p, rm, cc)
    }

    /// Body of [`Self::tanh`]: the same computation without the ceiling check, for the kernels at
    /// working widths up to `MAX_INTERNAL_WORKING_WIDTH`.
    pub(crate) fn tanh_body(&self, p: usize, rm: RoundingMode, cc: &mut Consts) -> Self {
        match &self.inner {
            Flavor::Value(v) => match Self::exact_operand(v) {
                Ok((x, acc)) => Self::round_exact(acc, p, rm, |q, r| {
                    Self::result_to_ext(x.tanh(q, r, cc), x.is_zero(), true)
                }),
                Err(e) => Self::result_to_ext(Err(e), false, true),
            },
            Flavor::Inf(s) => Self::from_i8_body(s.to_int(), p),
            Flavor::NaN(err) => Self::nan(*err),
        }
    }

    fn half_pi(
        s: Sign,
        p: usize,
        rm: RoundingMode,
        cc: &mut Consts,
    ) -> Result<ExactNumNumber, Error> {
        let mut half_pi = cc.pi_num(
            p,
            if s.is_negative() { crate::common::util::invert_rm_for_sign(rm) } else { rm },
        )?;

        half_pi.set_exponent(1);
        half_pi.set_sign(s);

        Ok(half_pi)
    }

    /// Evaluates `f(precision, rounding)`, a function computed on operands whose inexact flags
    /// were cleared, so that the result is rounded at exactly `p` bits and carries a
    /// per-operation `inexact` flag; `inputs_inexact` is folded into the accumulated flag.
    ///
    /// Word-aligned precisions with a normal result call `f(p, rm)` directly. Otherwise `f`
    /// runs toward zero with a guard word, and the result is rounded to odd and then to `p`
    /// bits with `rm`, which is a single correct rounding. A rounded subnormal result at an
    /// aligned precision takes the same path, so it is not rounded twice.
    pub(crate) fn round_exact<F>(inputs_inexact: bool, p: usize, rm: RoundingMode, mut f: F) -> Self
    where
        F: FnMut(usize, RoundingMode) -> Self,
    {
        // The caller's precision is checked here, before any rounding: `MIN_PRECISION..=MAX_PRECISION`. The
        // kernels below work at that precision rounded up to whole words (or a word wider), which may lie
        // above `MAX_PRECISION` and is accepted there.
        if let Err(e) = ExactNumNumber::prec_assertion(p) {
            return Self::nan(Some(e));
        }
        if let Err(e) = crate::common::util::reserve_probe(round_p(p)) {
            return Self::nan(Some(e));
        }
        let direct = rm == RoundingMode::None;
        let mut r = if direct {
            f(p, rm)
        } else if p.is_multiple_of(WORD_BIT_SIZE) {
            let r = f(p, rm);
            let subnormal_rounded = matches!(
                &r.inner,
                Flavor::Value(v) if v.exponent() == crate::EXPONENT_MIN && v.inexact()
            );
            if subnormal_rounded {
                Self::round_odd_path(p, rm, &mut f)
            } else {
                r
            }
        } else {
            Self::round_odd_path(p, rm, &mut f)
        };
        if let Flavor::Value(v) = &mut r.inner {
            v.finish_flags(inputs_inexact, true);
        }
        r
    }

    fn round_odd_path<F>(p: usize, rm: RoundingMode, f: &mut F) -> Self
    where
        F: FnMut(usize, RoundingMode) -> Self,
    {
        let Some(wide_p) = round_p(p).checked_add(WORD_BIT_SIZE) else {
            return Self::nan(Some(Error::MemoryAllocation));
        };
        let wide = f(wide_p, RoundingMode::ToZero);
        match wide.inner {
            Flavor::Value(v) => {
                if v.is_zero() && !v.inexact() {
                    // Exact zero: its sign depends on the rounding mode.
                    return f(p, rm);
                }
                let is_zero = v.is_zero();
                Self::result_to_ext_rm(v.round_odd_to(p, rm), is_zero, true, p, rm)
            }
            // Inf does not depend on the precision; recompute for the mode's own overflow value.
            Flavor::Inf(_) => f(p, rm),
            // The wide pass failed. At a word-aligned p, f(p, rm) is already rounded at p
            // (the contract the direct branch above relies on). Otherwise it may carry more
            // than p bits (128 at p=113), so its value is used only when it is exact and fits
            // p bits exactly (setting the precision drops no bit); else the error propagates.
            Flavor::NaN(err) => match f(p, rm).inner {
                Flavor::Value(v) if p.is_multiple_of(WORD_BIT_SIZE) => Self {
                    inner: Flavor::Value(v),
                },
                Flavor::Value(mut v) if !v.op_inexact() => {
                    let fits = v.set_precision(p, rm).is_ok() && !v.inexact();
                    if fits {
                        Self {
                            inner: Flavor::Value(v),
                        }
                    } else {
                        Self::nan(err)
                    }
                }
                Flavor::Value(_) | Flavor::Inf(_) | Flavor::NaN(_) => Self::nan(err),
            },
        }
    }

    /// An exact copy at the width of its significant words: trailing zero words of the mantissa are dropped (the
    /// value does not change), so kernels that size their working width from the storage width
    /// (mantissa_max_bit_len) do not pay for them. z = 1000 stored at 4096 bits made bessel_y(1000) run its
    /// series at over 4096 bits (5.3 s) instead of the Hankel expansion at the 64-bit width.
    pub(crate) fn exact_narrow(&self) -> Self {
        let mut c = self.exact_copy_ext();
        let keep = self.mantissa_digits().and_then(|d| {
            let i = d.iter().position(|w| *w != 0)?;
            d.len().checked_sub(i)?.checked_mul(WORD_BIT_SIZE)
        });
        if let (Some(k), Some(m)) = (keep, self.mantissa_max_bit_len()) {
            if k < m {
                // Only zero words go, so the rounding mode never acts and the call cannot round.
                let _ = c.set_precision(k, RoundingMode::ToEven);
            }
        }
        c
    }

    /// A copy of `self` with both inexact flags cleared, for [`Self::round_exact`].
    pub(crate) fn exact_copy_ext(&self) -> Self {
        let mut c = self.clone();
        c.set_inexact(false);
        c
    }

    /// The operand of a function evaluated through [`Self::round_exact`]: a copy with both
    /// flags cleared, and its accumulated flag.
    /// `ζ(self)` for real `self` at `p` bits with `rm`; see [`ExactNumNumber::zeta_real`].
    pub(crate) fn zeta_real_word(&self, p: usize, rm: RoundingMode, cc: &mut Consts) -> ExactNum {
        match &self.inner {
            Flavor::Value(v) => Self::result_to_ext_rm(v.zeta_real(p, rm, cc), false, true, p, rm),
            Flavor::Inf(s) => {
                if s.is_positive() {
                    match ExactNumNumber::from_word(1, p) {
                        Ok(v) => ExactNum {
                            inner: Flavor::Value(v),
                        },
                        Err(e) => Self::nan(Some(e)),
                    }
                } else {
                    NAN
                }
            }
            Flavor::NaN(err) => Self::nan(*err),
        }
    }

    /// `B(self, b)` at `p` bits with `rm`; see [`ExactNumNumber::beta`].
    pub(crate) fn beta_word(
        &self,
        b: &Self,
        p: usize,
        rm: RoundingMode,
        cc: &mut Consts,
    ) -> ExactNum {
        match (&self.inner, &b.inner) {
            (Flavor::Value(x), Flavor::Value(y)) => {
                Self::result_to_ext_rm(x.beta(y, p, rm, cc), false, true, p, rm)
            }
            (Flavor::NaN(err), _) | (_, Flavor::NaN(err)) => Self::nan(*err),
            (Flavor::Inf(_), _) | (_, Flavor::Inf(_)) => NAN,
        }
    }

    fn exact_operand(v: &ExactNumNumber) -> Result<(ExactNumNumber, bool), Error> {
        Ok((v.exact_copy()?, v.inexact()))
    }

    fn result_to_ext(
        res: Result<ExactNumNumber, Error>,
        is_dividend_zero: bool,
        is_same_sign: bool,
    ) -> ExactNum {
        match res {
            Err(e) => match e {
                Error::ExponentOverflow(s) => {
                    if s.is_positive() {
                        INF_POS
                    } else {
                        INF_NEG
                    }
                }
                Error::DivisionByZero => {
                    if is_dividend_zero {
                        NAN
                    } else if is_same_sign {
                        INF_POS
                    } else {
                        INF_NEG
                    }
                }
                Error::MemoryAllocation => Self::nan(Some(Error::MemoryAllocation)),
                Error::InvalidArgument => Self::nan(Some(Error::InvalidArgument)),
                Error::PrecisionRetryExhausted => Self::nan(Some(Error::PrecisionRetryExhausted)),
            },
            Ok(v) => ExactNum {
                inner: Flavor::Value(v),
            },
        }
    }

    /// Like `result_to_ext`, but an exponent overflow follows `rm` as in IEEE 754 and MPFR:
    /// the largest finite value of precision `p` with the overflow sign when `rm` rounds toward
    /// zero for that sign (`ToZero`, `Down` for a positive result, `Up` for a negative one),
    /// otherwise Inf. The largest finite value is marked inexact.
    fn result_to_ext_rm(
        res: Result<ExactNumNumber, Error>,
        is_dividend_zero: bool,
        is_same_sign: bool,
        p: usize,
        rm: RoundingMode,
    ) -> ExactNum {
        match res {
            Err(Error::ExponentOverflow(s)) => {
                let toward_zero = matches!(
                    (s.is_positive(), rm),
                    (_, RoundingMode::ToZero)
                        | (true, RoundingMode::Down)
                        | (false, RoundingMode::Up)
                );
                if toward_zero {
                    match ExactNumNumber::max_value(p) {
                        Ok(mut m) => {
                            // The largest value representable with exactly `p` bits.
                            if let Err(e) = m.set_precision(p, RoundingMode::ToZero) {
                                return Self::result_to_ext(Err(e), is_dividend_zero, is_same_sign);
                            }
                            m.set_sign(s);
                            m.set_inexact(true);
                            ExactNum {
                                inner: Flavor::Value(m),
                            }
                        }
                        Err(e) => Self::result_to_ext(Err(e), is_dividend_zero, is_same_sign),
                    }
                } else {
                    Self::result_to_ext(res, is_dividend_zero, is_same_sign)
                }
            }
            _ => Self::result_to_ext(res, is_dividend_zero, is_same_sign),
        }
    }

    /// Returns the exponent of `self`, or None if `self` is Inf or NaN.
    pub fn exponent(&self) -> Option<Exponent> {
        match &self.inner {
            Flavor::Value(v) => Some(v.exponent()),
            _ => None,
        }
    }

    /// Number of leading zero bits of the mantissa words (least significant word first), or `None` when they are all
    /// zero.
    fn mantissa_leading_zero_bits(words: &[Word]) -> Option<usize> {
        words
            .iter()
            .rev()
            .enumerate()
            .find(|(_, w)| **w != 0)
            .map(|(i, w)| i * WORD_BIT_SIZE + w.leading_zeros() as usize)
    }

    /// The exponent of the leading (most significant) set bit: `floor(log2(|self|))` for a finite nonzero number,
    /// that is `exponent() - 1` for a normal number. A subnormal number has leading zero bits in its mantissa, so its
    /// leading bit is below `EXPONENT_MIN - 1` (hence `i64`: `min_positive(p)` gives `EXPONENT_MIN - p`, rounded up
    /// to a word). `None` for zero, Inf and NaN.
    ///
    /// The sign is ignored. This is the convention of `exponent()` made explicit: a nonzero finite number is
    /// `0.m * 2^e = m * 2^(e - k)` with `m` of `k` bits and its top bit set, and its value lies in
    /// `[2^(e - 1), 2^e)`; the leading-bit exponent is `e - 1`.
    ///
    /// ```
    /// # use zenith_float_num::ExactNum;
    /// assert_eq!(ExactNum::from_word(3, 64).leading_bit_exponent(), Some(1));
    /// assert_eq!(ExactNum::from_word(1, 64).leading_bit_exponent(), Some(0));
    /// assert_eq!(ExactNum::new(64).leading_bit_exponent(), None);
    /// ```
    pub fn leading_bit_exponent(&self) -> Option<i64> {
        let (words, _, _, e, _) = self.value_parts()?;
        let lz = Self::mantissa_leading_zero_bits(words)?;
        e.checked_sub(1)?.checked_sub(i64::try_from(lz).ok()?)
    }

    /// The top 64 bits of the magnitude, the sticky bit below them, and the exponent, for a finite nonzero number:
    /// `(mant, sticky, exp)` with `mant` in `[2^63, 2^64)` (a subnormal number is shifted left until its top bit is
    /// set), `sticky` true when any bit below those 64 is set, and `exp` the exponent of the normalized value in the
    /// `0.m * 2^e` convention of `exponent()`, so `|self| = 0.mant * 2^exp` plus the bits below (`exp` equals
    /// `leading_bit_exponent() + 1`, and `exponent()` for a normal number). Independent of the word size. The sign is
    /// ignored; `None` for zero, Inf and NaN.
    ///
    /// ```
    /// # use zenith_float_num::ExactNum;
    /// assert_eq!(ExactNum::from_word(3, 64).top_u64_mantissa_and_sticky(), Some((3 << 62, false, 2)));
    /// ```
    pub fn top_u64_mantissa_and_sticky(&self) -> Option<(u64, bool, i64)> {
        let (words, _, _, e, _) = self.value_parts()?;
        let lz = Self::mantissa_leading_zero_bits(words)?;
        let skip = lz / WORD_BIT_SIZE;
        // enough words to hold 64 bits after the shift that removes the leading zeros of the top nonzero word
        let k = (64 + WORD_BIT_SIZE).div_ceil(WORD_BIT_SIZE);
        let window = words.iter().rev().skip(skip).take(k);
        let taken = window.len();
        let acc = window.fold(0u128, |a, w| (a << WORD_BIT_SIZE) | u128::from(*w));
        let acc = acc << ((k - taken) * WORD_BIT_SIZE);
        let norm = acc << acc.leading_zeros();
        let below = words.iter().rev().skip(skip + k).any(|w| *w != 0);
        let sticky = (norm as u64) != 0 || below;
        let exp = e.checked_sub(i64::try_from(lz).ok()?)?;
        Some(((norm >> 64) as u64, sticky, exp))
    }

    /// The exact number `0.mant * 2^exp = mant * 2^(exp - 64)` (positive), the `Mag` convention of zenith-float-bound:
    /// `mant` in `[2^63, 2^64)` gives a value in `[2^(exp - 1), 2^exp)`, as `exponent()` reads it. Any nonzero
    /// `mant` is accepted; `mant == 0` gives positive zero whatever `exp` is. The result has the precision `p`
    /// (rounded up to the word size, at least 64 bits) and is never rounded.
    ///
    /// ## Errors
    ///
    ///  - `ExponentOverflow(Sign::Pos)`: `exp` is above `EXPONENT_MAX` (the value would not be finite).
    ///  - `InvalidArgument`: the value is not representable exactly: it has bits below the smallest subnormal of
    ///    precision `p` (`2^(EXPONENT_MIN - p)`), or `p` is not a valid precision.
    ///
    /// ```
    /// # use zenith_float_num::ExactNum;
    /// let x = ExactNum::from_mag_parts(3 << 62, 2, 64).expect("in range");
    /// assert_eq!(x.leading_bit_exponent(), Some(1)); // 3
    /// ```
    pub fn from_mag_parts(mant: u64, exp: i64, p: usize) -> Result<Self, Error> {
        if !crate::defs::precision_in_range(p) {
            return crate::defs::Refuse::refused();
        }
        Self::from_mag_parts_body(mant, exp, p)
    }

    /// Body of [`Self::from_mag_parts`]: the same computation without the ceiling check, for the kernels at
    /// working widths up to `MAX_INTERNAL_WORKING_WIDTH`.
    pub(crate) fn from_mag_parts_body(mant: u64, exp: i64, p: usize) -> Result<Self, Error> {
        let pp = round_p(p.max(64));
        if mant == 0 {
            return Ok(Self::new_body(pp));
        }
        // `Exponent` is `i64`, so `exp` is checked against the 62-bit range directly; `grid` and
        // `total` stay inside `i64` because `pp <= MAX_PRECISION < 2^60`.
        if exp > crate::EXPONENT_MAX {
            return Err(Error::ExponentOverflow(Sign::Pos));
        }
        let grid = crate::EXPONENT_MIN - i64::try_from(pp).map_err(|_| Error::InvalidArgument)?;
        if exp < grid {
            // the highest bit of the value is below the smallest subnormal
            return Err(Error::InvalidArgument);
        }
        let total = exp - 64;
        // the first shift stays in the exponent range (the value is then normal), the second goes below it
        let n1: Exponent = total.max(crate::EXPONENT_MIN);
        let n2: Exponent = total - n1;
        let base = Self::from_u64_exact(mant, pp);
        let r =
            base.ldexp_body(n1, pp, RoundingMode::ToZero)
                .ldexp_body(n2, pp, RoundingMode::ToZero);
        if r.is_nan() || r.is_inf() || r.inexact() || r.is_zero() {
            return Err(Error::InvalidArgument);
        }
        Ok(r)
    }

    /// The exact number `2^exp` (positive) with precision `p` (see [`Self::from_mag_parts`]).
    ///
    /// ## Errors
    ///
    ///  - `ExponentOverflow(Sign::Pos)`: `exp` is above `EXPONENT_MAX - 1`.
    ///  - `InvalidArgument`: `exp` is below the smallest subnormal `2^(EXPONENT_MIN - p)`, or `p` is invalid.
    ///
    /// ```
    /// # use zenith_float_num::ExactNum;
    /// let x = ExactNum::pow2(-3, 64).expect("in range");
    /// assert_eq!(x.leading_bit_exponent(), Some(-3));
    /// ```
    pub fn pow2(exp: i64, p: usize) -> Result<Self, Error> {
        if !crate::defs::precision_in_range(p) {
            return crate::defs::Refuse::refused();
        }
        Self::pow2_body(exp, p)
    }

    /// Body of [`Self::pow2`]: the same computation without the ceiling check, for the kernels at
    /// working widths up to `MAX_INTERNAL_WORKING_WIDTH`.
    pub(crate) fn pow2_body(exp: i64, p: usize) -> Result<Self, Error> {
        let e = exp
            .checked_add(1)
            .ok_or(Error::ExponentOverflow(Sign::Pos))?;
        Self::from_mag_parts_body(1 << 63, e, p)
    }

    /// `mant` as an exact number of precision `pp` (a multiple of the word size, at least 64).
    fn from_u64_exact(mant: u64, pp: usize) -> Self {
        if WORD_BIT_SIZE >= 64 {
            Self::from_word_body(mant as Word, pp)
        } else {
            let hi = Self::from_word_body((mant >> 32) as Word, pp).ldexp_body(
                32,
                pp,
                RoundingMode::ToZero,
            );
            let lo = Self::from_word_body(mant as Word, pp);
            hi.add_body(&lo, pp, RoundingMode::ToZero)
        }
    }

    /// Returns the number of significant bits used in the mantissa, or None if `self` is Inf or NaN.
    /// Normal numbers use all bits of the mantissa.
    /// Subnormal numbers use fewer bits than the mantissa can hold.
    pub fn precision(&self) -> Option<Precision> {
        match &self.inner {
            Flavor::Value(v) => Some(v.precision()),
            _ => None,
        }
    }

    /// Returns the maximum value for the specified precision `p`: all bits of the mantissa are set to 1,
    /// the exponent has the maximum possible value, and the sign is positive.
    /// Precision is rounded upwards to the word size.
    /// The function returns NaN if the precision `p` is incorrect.
    pub fn max_value(p: usize) -> Self {
        if !crate::defs::precision_in_range(p) {
            return crate::defs::Refuse::refused();
        }
        Self::max_value_body(p)
    }

    /// Body of [`Self::max_value`]: the same computation without the ceiling check, for the kernels at
    /// working widths up to `MAX_INTERNAL_WORKING_WIDTH`.
    pub(crate) fn max_value_body(p: usize) -> Self {
        Self::result_to_ext(with_prec(p, || ExactNumNumber::max_value(p)), false, true)
    }

    /// Returns the minimum value for the specified precision `p`: all bits of the mantissa are set to 1, the exponent has the maximum possible value, and the sign is negative. Precision is rounded upwards to the word size.
    /// The function returns NaN if the precision `p` is incorrect.
    pub fn min_value(p: usize) -> Self {
        if !crate::defs::precision_in_range(p) {
            return crate::defs::Refuse::refused();
        }
        Self::min_value_body(p)
    }

    /// Body of [`Self::min_value`]: the same computation without the ceiling check, for the kernels at
    /// working widths up to `MAX_INTERNAL_WORKING_WIDTH`.
    pub(crate) fn min_value_body(p: usize) -> Self {
        Self::result_to_ext(with_prec(p, || ExactNumNumber::min_value(p)), false, true)
    }

    /// Returns the minimum positive subnormal value for the specified precision `p`:
    /// only the least significant bit of the mantissa is set to 1, the exponent has
    /// the minimum possible value, and the sign is positive.
    /// Precision is rounded upwards to the word size.
    /// The function returns NaN if the precision `p` is incorrect.
    pub fn min_positive(p: usize) -> Self {
        if !crate::defs::precision_in_range(p) {
            return crate::defs::Refuse::refused();
        }
        Self::min_positive_body(p)
    }

    /// Body of [`Self::min_positive`]: the same computation without the ceiling check, for the kernels at
    /// working widths up to `MAX_INTERNAL_WORKING_WIDTH`.
    pub(crate) fn min_positive_body(p: usize) -> Self {
        Self::result_to_ext(
            with_prec(p, || ExactNumNumber::min_positive(p)),
            false,
            true,
        )
    }

    /// Returns the minimum positive normal value for the specified precision `p`:
    /// only the most significant bit of the mantissa is set to 1, the exponent has
    /// the minimum possible value, and the sign is positive.
    /// Precision is rounded upwards to the word size.
    /// The function returns NaN if the precision `p` is incorrect.
    pub fn min_positive_normal(p: usize) -> Self {
        if !crate::defs::precision_in_range(p) {
            return crate::defs::Refuse::refused();
        }
        Self::min_positive_normal_body(p)
    }

    /// Body of [`Self::min_positive_normal`]: the same computation without the ceiling check, for the kernels at
    /// working widths up to `MAX_INTERNAL_WORKING_WIDTH`.
    pub(crate) fn min_positive_normal_body(p: usize) -> Self {
        Self::result_to_ext(
            with_prec(p, || ExactNumNumber::min_positive_normal(p)),
            false,
            true,
        )
    }

    /// Returns a new number with value `d` and the precision `p`. Precision is rounded upwards to the word size.
    /// The function returns NaN if the precision `p` is incorrect.
    pub fn from_word(d: Word, p: usize) -> Self {
        if !crate::defs::precision_in_range(p) {
            return crate::defs::Refuse::refused();
        }
        Self::from_word_body(d, p)
    }

    /// Body of [`Self::from_word`]: the same computation without the ceiling check, for the kernels at
    /// working widths up to `MAX_INTERNAL_WORKING_WIDTH`.
    pub(crate) fn from_word_body(d: Word, p: usize) -> Self {
        Self::result_to_ext(
            with_prec(p, || ExactNumNumber::from_word(d, p)),
            false,
            true,
        )
    }

    /// `-self` for an operand that has to stay borrowed: fresh `-1` times `self` through the
    /// general multiplication kernel at the operand's own precision. The product is exact, keeps
    /// the sign of zero, Inf and NaN (with its error) and the accumulated inexact flag, and sets
    /// the per-operation flag to false (nothing was rounded); nothing is cloned.
    pub(crate) fn neg_via_mul(&self) -> Self {
        let p = self.mantissa_max_bit_len().unwrap_or(crate::WORD_BIT_SIZE);
        Self::from_i8_body(-1, p).mul_body(self, p, RoundingMode::None)
    }

    /// Mantissa words, significant bits, sign, exponent and inexact flag of a finite value.
    pub(crate) fn value_parts(&self) -> Option<(&[Word], usize, Sign, Exponent, bool)> {
        match &self.inner {
            Flavor::Value(v) => Some(v.as_raw_parts()),
            Flavor::Inf(_) | Flavor::NaN(_) => None,
        }
    }

    /// Finite inner value; Inf and NaN become errors.
    pub(crate) fn try_to_number(&self) -> Result<crate::num::ExactNumNumber, Error> {
        match &self.inner {
            Flavor::Value(v) => v.clone(),
            Flavor::Inf(s) => Err(Error::ExponentOverflow(*s)),
            Flavor::NaN(Some(e)) => Err(*e),
            Flavor::NaN(None) => Err(Error::InvalidArgument),
        }
    }

    /// Borrows the raw representation of `self` without copying; see [`RawParts`] for the
    /// contract. `ExactNum::from_raw_parts(&x.as_raw_parts())` rebuilds `x` bit for bit (a NaN
    /// comes back as a NaN without its error kind).
    pub fn as_raw_parts(&self) -> RawParts<'_> {
        match &self.inner {
            Flavor::Value(v) => {
                let (words, n, s, exponent, inexact) = v.as_raw_parts();
                RawParts {
                    kind: if n == 0 { RawKind::Zero } else { RawKind::Finite },
                    words,
                    precision: words.len() * WORD_BIT_SIZE,
                    negative: s.is_negative(),
                    exponent,
                    inexact,
                    op_inexact: v.op_inexact(),
                }
            }
            Flavor::Inf(s) => RawParts::special(RawKind::Inf, s.is_negative()),
            Flavor::NaN(_) => RawParts::special(RawKind::NaN, false),
        }
    }

    /// Builds a number from validated raw parts; see [`RawParts`] for the contract.
    ///
    /// ## Errors
    ///
    ///  - InvalidArgument: `precision` is 0, above `MAX_PRECISION`, or differs from `words.len() * WORD_BIT_SIZE`;
    ///    `op_inexact` is set without `inexact`; `exponent` is outside `[EXPONENT_MIN, EXPONENT_MAX]` = `±(2^62 − 1)`; a `Finite`
    ///    mantissa is all zero, or is not normalized (top bit of the last word clear) while
    ///    `exponent != EXPONENT_MIN`; a `Zero` has a non-zero word, no words or a non-zero
    ///    exponent; an `Inf` / `NaN` has words, a precision, an exponent, `inexact` or `op_inexact` set, or a
    ///    `NaN` has `negative` set. A `Zero` may carry `inexact` and `op_inexact`.
    ///  - MemoryAllocation: the mantissa could not be allocated.
    pub fn from_raw_parts(parts: &RawParts<'_>) -> Result<Self, Error> {
        let sign = if parts.negative { Sign::Neg } else { Sign::Pos };
        if matches!(parts.kind, RawKind::Inf | RawKind::NaN) {
            if !parts.words.is_empty()
                || parts.precision != 0
                || parts.exponent != 0
                || parts.inexact
                || parts.op_inexact
            {
                return Err(Error::InvalidArgument);
            }
            return match parts.kind {
                RawKind::NaN if parts.negative => Err(Error::InvalidArgument),
                RawKind::NaN => Ok(Self::nan(None)),
                RawKind::Inf => Ok(Self {
                    inner: Flavor::Inf(sign),
                }),
                RawKind::Finite | RawKind::Zero => Err(Error::InvalidArgument),
            };
        }
        let width = parts
            .words
            .len()
            .checked_mul(WORD_BIT_SIZE)
            .ok_or(Error::InvalidArgument)?;
        if !crate::defs::precision_in_range(parts.precision) || parts.precision != width {
            return Err(Error::InvalidArgument);
        }
        if parts.op_inexact && !parts.inexact {
            return Err(Error::InvalidArgument);
        }
        if parts.exponent < crate::EXPONENT_MIN || parts.exponent > crate::EXPONENT_MAX {
            return Err(Error::InvalidArgument);
        }
        let n = parts.significant_bits()?;
        let ok = match parts.kind {
            RawKind::Zero => n == 0 && parts.exponent == 0,
            RawKind::Finite => n > 0 && (n == width || parts.exponent == crate::EXPONENT_MIN),
            RawKind::Inf | RawKind::NaN => false,
        };
        if !ok {
            return Err(Error::InvalidArgument);
        }
        let mut v =
            ExactNumNumber::from_raw_parts(parts.words, n, sign, parts.exponent, parts.inexact)?;
        if parts.op_inexact != parts.inexact {
            v.set_op_inexact(parts.op_inexact);
        }
        Ok(Self::result_to_ext(Ok(v), false, true))
    }

    /// Constructs a number from the slice of words:
    ///
    ///  - `m` is the mantissa.
    ///  - `s` is the sign.
    ///  - `e` is the exponent.
    ///
    /// The function returns NaN (`InvalidArgument`) if `e` is less than EXPONENT_MIN or greater than EXPONENT_MAX,
    /// or if `m` is wider than `MAX_PRECISION` bits.
    pub fn from_words(m: &[Word], s: Sign, e: Exponent) -> Self {
        if !crate::defs::precision_in_range(m.len().saturating_mul(WORD_BIT_SIZE)) {
            return Self::nan(Some(Error::InvalidArgument));
        }
        Self::from_words_body(m, s, e)
    }

    /// Body of [`Self::from_words`]: the same construction without the ceiling check, for the kernels at working widths
    /// up to `MAX_INTERNAL_WORKING_WIDTH`.
    pub(crate) fn from_words_body(m: &[Word], s: Sign, e: Exponent) -> Self {
        let width = m.len().saturating_mul(WORD_BIT_SIZE);
        Self::result_to_ext(
            with_prec(width, || ExactNumNumber::from_words(m, s, e)),
            false,
            true,
        )
    }

    /// Returns the sign of `self`, or None if `self` is NaN.
    pub fn sign(&self) -> Option<Sign> {
        match &self.inner {
            Flavor::Value(v) => Some(v.sign()),
            Flavor::Inf(s) => Some(*s),
            Flavor::NaN(_) => None,
        }
    }

    /// Sets the exponent of `self`.
    /// Note that if `self` is subnormal, the exponent may not change, but the mantissa will shift instead.
    /// `e` will be clamped to the range from EXPONENT_MIN to EXPONENT_MAX if it's outside of the range.
    /// See example below.
    ///
    /// ## Examples
    ///
    /// ```
    /// # use zenith_float_num::ExactNum;
    /// # use zenith_float_num::EXPONENT_MIN;
    /// // construct a subnormal value.
    /// let mut n = ExactNum::min_positive(128);
    ///
    /// assert_eq!(n.exponent(), Some(EXPONENT_MIN));
    /// assert_eq!(n.precision(), Some(1));
    ///
    /// // increase exponent.
    /// let n_exp = n.exponent().expect("n is not NaN");
    /// n.set_exponent(n_exp + 1);
    ///
    /// // the outcome for subnormal number.
    /// assert_eq!(n.exponent(), Some(EXPONENT_MIN));
    /// assert_eq!(n.precision(), Some(2));
    /// ```
    pub fn set_exponent(&mut self, e: Exponent) {
        if let Flavor::Value(v) = &mut self.inner {
            v.set_exponent(e)
        }
    }

    /// Returns the maximum mantissa length of `self` in bits regardless of whether `self` is normal or subnormal.
    pub fn mantissa_max_bit_len(&self) -> Option<Precision> {
        if let Flavor::Value(v) = &self.inner {
            Some(v.mantissa_max_bit_len())
        } else {
            None
        }
    }

    /// True when a finite value stores its mantissa on the stack (at most [`crate::INLINE_WORDS`] limbs).
    /// Inf and NaN return `false`.
    pub fn is_inline(&self) -> bool {
        match &self.inner {
            Flavor::Value(v) => v.is_inline(),
            Flavor::Inf(_) | Flavor::NaN(_) => false,
        }
    }

    /// Sets the precision of `self` to `p`.
    /// If the new precision is smaller than the existing one, the number is rounded using specified rounding mode `rm`.
    ///
    /// ## Errors
    ///
    ///  - MemoryAllocation: failed to allocate memory for mantissa.
    ///  - InvalidArgument: the precision is incorrect.
    ///
    /// Accuracy: correctly-rounded
    pub fn set_precision(&mut self, p: usize, rm: RoundingMode) -> Result<(), Error> {
        if !crate::defs::precision_in_range(p) {
            return crate::defs::Refuse::refused();
        }
        self.set_precision_body(p, rm)
    }

    /// Body of [`Self::set_precision`]: the same computation without the ceiling check, for the kernels at
    /// working widths up to `MAX_INTERNAL_WORKING_WIDTH`.
    pub(crate) fn set_precision_body(&mut self, p: usize, rm: RoundingMode) -> Result<(), Error> {
        if let Flavor::Value(v) = &mut self.inner {
            with_prec(p, || v.set_precision(p, rm))
        } else {
            Ok(())
        }
    }

    /// What `let mut x = self.clone(); let _ = x.set_precision(p, rm);` leaves in `x`, written straight
    /// from `self`: only the kept words are written (see `ExactNumNumber::rounded_to`).
    ///
    /// Accuracy: correctly-rounded
    pub(crate) fn rounded_to(&self, p: usize, rm: RoundingMode) -> Self {
        match &self.inner {
            Flavor::Value(v) => Self::result_to_ext(v.rounded_to(p, rm), false, true),
            Flavor::Inf(s) => Self::inf_with_sign(s.is_positive()),
            Flavor::NaN(err) => Self::nan(*err),
        }
    }

    /// Computes the reciprocal of a number with precision `p`.
    /// The result is rounded using the rounding mode `rm`.
    /// Precision is rounded upwards to the word size.
    /// The function returns NaN if the precision `p` is incorrect.
    ///
    /// Accuracy: correctly-rounded
    pub fn reciprocal(&self, p: usize, rm: RoundingMode) -> Self {
        if !crate::defs::precision_in_range(p) {
            return crate::defs::Refuse::refused();
        }
        self.reciprocal_body(p, rm)
    }

    /// Body of [`Self::reciprocal`]: the same computation without the ceiling check, for the kernels at
    /// working widths up to `MAX_INTERNAL_WORKING_WIDTH`.
    pub(crate) fn reciprocal_body(&self, p: usize, rm: RoundingMode) -> Self {
        let x = self.exact_copy_ext();
        Self::round_exact(self.inexact_accumulated(), p, rm, |q, r| {
            x.reciprocal_word(q, r)
        })
    }

    /// Word-precision implementation of [`Self::reciprocal`].
    fn reciprocal_word(&self, p: usize, rm: RoundingMode) -> Self {
        match &self.inner {
            Flavor::Value(v) => {
                Self::result_to_ext_rm(v.reciprocal(p, rm), false, v.is_positive(), p, rm)
            }
            Flavor::Inf(s) => {
                let mut ret = Self::new_body(p);
                ret.set_sign(*s);
                ret
            }
            Flavor::NaN(err) => Self::nan(*err),
        }
    }

    /// Sets the sign of `self`.
    pub fn set_sign(&mut self, s: Sign) {
        match &mut self.inner {
            Flavor::Value(v) => v.set_sign(s),
            Flavor::Inf(_) => self.inner = Flavor::Inf(s),
            Flavor::NaN(_) => {}
        };
    }

    /// Returns the raw mantissa words of a number.
    pub fn mantissa_digits(&self) -> Option<&[Word]> {
        if let Flavor::Value(v) = &self.inner {
            Some(v.mantissa().digits())
        } else {
            None
        }
    }

    /// Converts an array of digits in radix `rdx` to ExactNum with precision `p`.
    /// `digits` represents mantissa and is interpreted as a number smaller than 1 and greater or equal to 1/`rdx`.
    /// The first element in `digits` is the most significant digit.
    /// `e` is the exponent part of the number, such that the number can be represented as `digits` * `rdx` ^ `e`.
    /// Precision is rounded upwards to the word size.
    /// if `p` equals usize::MAX then the precision of the resulting number is determined automatically from the input.
    ///
    /// ## Examples
    ///
    /// Code below converts `-0.1234567₈ × 10₈^3₈` given in radix 8 to ExactNum.
    ///
    /// ``` rust
    /// # use zenith_float_num::{ExactNum, Sign, RoundingMode, Radix, Consts};
    /// let mut cc = Consts::new().expect("Constants cache initialized.");
    ///
    /// let n = ExactNum::convert_from_radix(
    ///     Sign::Neg,
    ///     &[1, 2, 3, 4, 5, 6, 7, 0],
    ///     3,
    ///     Radix::Oct,
    ///     64,
    ///     RoundingMode::None,
    ///     &mut cc);
    /// assert!(!n.is_nan());
    /// assert!(n.is_negative());
    /// ```
    ///
    /// ## Errors
    ///
    /// On error, the function returns NaN with the following associated error:
    ///
    ///  - MemoryAllocation: failed to allocate memory for mantissa.
    ///  - ExponentOverflow: the resulting exponent becomes greater than the maximum allowed value for the exponent.
    ///  - InvalidArgument: the precision is incorrect, or `digits` contains unacceptable digits for given radix,
    ///    or when `e` is less than EXPONENT_MIN or greater than EXPONENT_MAX.
    pub fn convert_from_radix(
        sign: Sign,
        digits: &[u8],
        e: Exponent,
        rdx: Radix,
        p: usize,
        rm: RoundingMode,
        cc: &mut Consts,
    ) -> Self {
        if p != usize::MAX && !crate::defs::precision_in_range(p) {
            return crate::defs::Refuse::refused();
        }
        Self::convert_from_radix_body(sign, digits, e, rdx, p, rm, cc)
    }

    /// Body of [`Self::convert_from_radix`]: the same computation without the ceiling check, for the kernels at
    /// working widths up to `MAX_INTERNAL_WORKING_WIDTH`.
    pub(crate) fn convert_from_radix_body(
        sign: Sign,
        digits: &[u8],
        e: Exponent,
        rdx: Radix,
        p: usize,
        rm: RoundingMode,
        cc: &mut Consts,
    ) -> Self {
        // `usize::MAX` takes the precision from the digits; any other `p` is a public precision.
        let checked = if p == usize::MAX { Ok(()) } else { ExactNumNumber::prec_assertion(p) };
        Self::result_to_ext(
            checked
                .and_then(|()| ExactNumNumber::convert_from_radix(sign, digits, e, rdx, p, rm, cc)),
            false,
            true,
        )
    }

    /// Converts `self` to radix `rdx` using rounding mode `rm`.
    /// The function returns sign, mantissa digits in radix `rdx`, and exponent such that the converted number
    /// can be represented as `mantissa digits` * `rdx` ^ `exponent`.
    /// The first element in the mantissa is the most significant digit.
    ///
    /// ## Examples
    ///
    /// ``` rust
    /// # use zenith_float_num::{ExactNum, Sign, RoundingMode, Radix, Consts};
    ///
    /// let mut cc = Consts::new().expect("Constants cache initialized.");
    /// let n = ExactNum::parse("123.45678", Radix::Dec, 64, RoundingMode::None, &mut cc);
    /// let (s, m, _e) = n.convert_to_radix(Radix::Dec, RoundingMode::None, &mut cc).expect("Conversion failed");
    /// assert_eq!(s, Sign::Pos);
    /// assert!(!m.is_empty());
    /// ```
    ///
    /// ## Errors
    ///
    ///  - MemoryAllocation: failed to allocate memory for mantissa.
    ///  - ExponentOverflow: the resulting exponent becomes greater than the maximum allowed value for the exponent.
    ///  - InvalidArgument: `self` is Inf or NaN.
    pub fn convert_to_radix(
        &self,
        rdx: Radix,
        rm: RoundingMode,
        cc: &mut Consts,
    ) -> Result<(Sign, Vec<u8>, Exponent), Error> {
        match &self.inner {
            Flavor::Value(v) => v.convert_to_radix(rdx, rm, cc),
            Flavor::NaN(_) => Err(Error::InvalidArgument),
            Flavor::Inf(_) => Err(Error::InvalidArgument),
        }
    }

    /// Returns true if `self` is inexact. The function returns false if `self` is Inf or NaN.
    ///
    /// For `add`, `sub`, `mul`, and `div` the flag is per operation: it is true only if that
    /// operation rounded, whatever the operands' flags were. Other functions report
    /// [`ExactNum::inexact_accumulated`].
    pub fn inexact(&self) -> bool {
        if let Flavor::Value(v) = &self.inner {
            v.op_inexact()
        } else {
            false
        }
    }

    /// Returns true if `self`, or any value it was computed from, was rounded. The function
    /// returns false if `self` is Inf or NaN. This accumulated flag is what the `expr!` macro
    /// and the correct-rounding loops use to know whether a chain of operations is exact.
    pub fn inexact_accumulated(&self) -> bool {
        if let Flavor::Value(v) = &self.inner {
            v.inexact()
        } else {
            false
        }
    }

    /// Sets the per-operation flag to `op` and adds `inputs` to the accumulated flag, which
    /// otherwise stays this part's own. A zero part that this operation did not round keeps
    /// no history, as with a real product by an exact zero (Ziv loops rely on it).
    pub(crate) fn finish_part(&mut self, op: bool, inputs: bool) {
        if let Flavor::Value(v) = &mut self.inner {
            let inherit = inputs && !(v.is_zero() && !v.inexact());
            v.finish_flags(inherit, true);
            v.set_op_inexact(op);
        }
    }

    /// Marks `self` as inexact if `inexact` is true, or exact otherwise.
    /// The function has no effect if `self` is Inf or NaN.
    pub fn set_inexact(&mut self, inexact: bool) {
        if let Flavor::Value(v) = &mut self.inner {
            v.set_inexact(inexact);
        }
    }

    /// Try to round and then set the precision to `p`, given `self` has `s` correct digits in mantissa.
    /// The function returns true if rounding succeeded, or if `self` is Inf or NaN.
    /// If the fuction returns `false`, `self` is still modified, and should be discarded.
    /// In case of an error, `self` will be set to NaN with an associated error.
    /// If the precision `p` is incorrect `self` will be set to NaN.
    pub fn try_set_precision(&mut self, p: usize, rm: RoundingMode, s: usize) -> bool {
        if !crate::defs::precision_in_range(p) {
            self.inner = Flavor::NaN(Some(Error::InvalidArgument));
            return true;
        }
        self.try_set_precision_body(p, rm, s)
    }

    /// Body of [`Self::try_set_precision`]: the same computation without the ceiling check, for the kernels at
    /// working widths up to `MAX_INTERNAL_WORKING_WIDTH`.
    pub(crate) fn try_set_precision_body(&mut self, p: usize, rm: RoundingMode, s: usize) -> bool {
        if let Flavor::Value(v) = &mut self.inner {
            with_prec(p, || v.try_set_precision(p, rm, s)).unwrap_or_else(|e| {
                self.inner = Flavor::NaN(Some(e));
                true
            })
        } else {
            true
        }
    }

    /// Split `self = m · 2^e` with `m` in `[0.5, 1)` (zeros return `(0, 0)`; Inf/NaN return `(self, 0)`).
    pub fn frexp(self) -> (Self, Exponent) {
        match self.inner {
            Flavor::Value(v) => match v.frexp() {
                Ok((m, e)) => (m.into(), e),
                Err(err) => (Self::nan(Some(err)), 0),
            },
            Flavor::Inf(s) => (Self::inf_with_sign(s.is_positive()), 0),
            Flavor::NaN(err) => (Self::nan(err), 0),
        }
    }

    /// `self · 2^n`. Alias of [`Self::scalb`]. Takes ownership; the exponent is changed in the operand's own
    /// storage.
    ///
    /// Accuracy: correctly-rounded
    pub fn ldexp(self, n: Exponent, p: usize, rm: RoundingMode) -> Self {
        if !crate::defs::precision_in_range(p) {
            return crate::defs::Refuse::refused();
        }
        self.ldexp_body(n, p, rm)
    }

    /// Body of [`Self::ldexp`]: the same computation without the ceiling check, for the kernels at
    /// working widths up to `MAX_INTERNAL_WORKING_WIDTH`.
    pub(crate) fn ldexp_body(self, n: Exponent, p: usize, rm: RoundingMode) -> Self {
        let inputs = self.inexact_accumulated();
        match self.inner {
            Flavor::Inf(s) => Self::inf_with_sign(s.is_positive()),
            Flavor::NaN(err) => Self::nan(err),
            Flavor::Value(mut v) => {
                if let Err(e) = ExactNumNumber::prec_assertion(p) {
                    return Self::nan(Some(e));
                }
                v.set_inexact(false);
                Self::ldexp_value(v.is_zero(), inputs, p, rm, move |q, r| v.ldexp(n, q, r))
            }
        }
    }

    /// [`Self::ldexp`] of a borrowed `self`: the result is rounded straight from `self` into new
    /// storage, bit-identical to the by-value form (which clears the operand's flags first).
    ///
    /// Accuracy: correctly-rounded
    pub fn ldexp_ref(&self, n: Exponent, p: usize, rm: RoundingMode) -> Self {
        if !crate::defs::precision_in_range(p) {
            return crate::defs::Refuse::refused();
        }
        self.ldexp_ref_body(n, p, rm)
    }

    /// Body of [`Self::ldexp_ref`]: the same computation without the ceiling check, for the kernels at
    /// working widths up to `MAX_INTERNAL_WORKING_WIDTH`.
    pub(crate) fn ldexp_ref_body(&self, n: Exponent, p: usize, rm: RoundingMode) -> Self {
        let inputs = self.inexact_accumulated();
        match &self.inner {
            Flavor::Inf(s) => Self::inf_with_sign(s.is_positive()),
            Flavor::NaN(err) => Self::nan(*err),
            Flavor::Value(v) => {
                if let Err(e) = ExactNumNumber::prec_assertion(p) {
                    return Self::nan(Some(e));
                }
                Self::ldexp_value(v.is_zero(), inputs, p, rm, |q, r| {
                    v.ldexp_flags((false, None), n, q, r)
                })
            }
        }
    }

    /// `ldexp` of a finite operand whose flags are cleared; `inputs` is its accumulated flag.
    /// Zero is handled first (its sign depends on the mode); every other operand takes one call at `p`
    /// bits, or one call at a wider width rounded toward zero followed by a round-to-odd step (see
    /// [`Self::round_exact`]).
    fn ldexp_value<F>(zero: bool, inputs: bool, p: usize, rm: RoundingMode, ldexp: F) -> Self
    where
        F: FnOnce(usize, RoundingMode) -> Result<ExactNumNumber, Error>,
    {
        // `p` is a public precision here (`ldexp` checked it), so `wp` cannot overflow.
        let direct = rm == RoundingMode::None;
        let wide_p = round_p(p).checked_add(WORD_BIT_SIZE);
        let mut r = if direct || zero {
            Self::result_to_ext_rm(ldexp(p, rm), zero, true, p, rm)
        } else if let Some(wp) = wide_p {
            let wide = Self::result_to_ext_rm(
                ldexp(wp, RoundingMode::ToZero),
                false,
                true,
                wp,
                RoundingMode::ToZero,
            );
            match wide.inner {
                Flavor::Value(w) => {
                    let is_zero = w.is_zero();
                    Self::result_to_ext_rm(w.round_odd_to(p, rm), is_zero, true, p, rm)
                }
                other => ExactNum { inner: other },
            }
        } else {
            Self::nan(Some(Error::MemoryAllocation))
        };
        if let Flavor::Value(v) = &mut r.inner {
            v.finish_flags(inputs, true);
        }
        r
    }

    /// `self · 2^n` (IEEE `scalbn`). Takes ownership, like [`Self::ldexp`].
    ///
    /// Accuracy: correctly-rounded
    pub fn scalb(self, n: Exponent, p: usize, rm: RoundingMode) -> Self {
        if !crate::defs::precision_in_range(p) {
            return crate::defs::Refuse::refused();
        }
        self.scalb_body(n, p, rm)
    }

    /// Body of [`Self::scalb`]: the same computation without the ceiling check, for the kernels at
    /// working widths up to `MAX_INTERNAL_WORKING_WIDTH`.
    pub(crate) fn scalb_body(self, n: Exponent, p: usize, rm: RoundingMode) -> Self {
        self.ldexp_body(n, p, rm)
    }

    /// `floor(log2(|self|))` as a float. Zero becomes `-Inf`; Inf/NaN unchanged in kind.
    ///
    /// Accuracy: correctly-rounded
    pub fn logb(&self, p: usize, rm: RoundingMode) -> Self {
        if !crate::defs::precision_in_range(p) {
            return crate::defs::Refuse::refused();
        }
        self.logb_body(p, rm)
    }

    /// Body of [`Self::logb`]: the same computation without the ceiling check, for the kernels at
    /// working widths up to `MAX_INTERNAL_WORKING_WIDTH`.
    pub(crate) fn logb_body(&self, p: usize, rm: RoundingMode) -> Self {
        let this = self.exact_copy_ext();
        Self::round_exact(self.inexact_accumulated(), p, rm, |q, r| {
            this.logb_word(q, r)
        })
    }

    /// Word-precision implementation of [`Self::logb`].
    fn logb_word(&self, p: usize, rm: RoundingMode) -> Self {
        match &self.inner {
            Flavor::Value(v) => Self::result_to_ext(v.logb(p, rm), v.is_zero(), true),
            Flavor::Inf(_) => INF_POS,
            Flavor::NaN(err) => Self::nan(*err),
        }
    }

    /// Integer `floor(log2(|self|))`. `None` for zero, Inf, or NaN.
    pub fn ilogb(&self) -> Option<Exponent> {
        match &self.inner {
            Flavor::Value(v) => v.ilogb().ok(),
            _ => None,
        }
    }
}

impl Clone for ExactNum {
    fn clone(&self) -> Self {
        match &self.inner {
            Flavor::Value(v) => Self::result_to_ext(v.clone(), false, true),
            Flavor::Inf(s) => {
                if s.is_positive() {
                    INF_POS
                } else {
                    INF_NEG
                }
            }
            Flavor::NaN(err) => Self::nan(*err),
        }
    }
}

macro_rules! gen_wrapper_own {
    // function takes self by value and hands its storage to the result
    ($comment:literal, $fname:ident, $ret:ty, $pos_inf:block, $neg_inf:block $(,)?) => {
        #[doc=$comment]
        pub fn $fname(self) -> $ret {
            match self.inner {
                Flavor::Value(v) => {
                    let is_zero = v.is_zero();
                    Self::result_to_ext(v.$fname(), is_zero, true)
                }
                Flavor::Inf(s) => if s.is_positive() $pos_inf else $neg_inf,
                Flavor::NaN(err) => Self::nan(err),
            }
        }
    };
}

macro_rules! gen_wrapper_exact_rm {
    // rounded at exactly `p` bits through `round_exact`, with a per-operation flag
    ($comment:literal, $fname:ident, $body:ident, $ret:ty, $pos_inf:block, $neg_inf:block, $p:ident, usize) => {
        #[doc=$comment]
        pub fn $fname(&self, $p: usize, rm: RoundingMode) -> $ret {
            if !crate::defs::precision_in_range($p) {
                return crate::defs::Refuse::refused();
            }
            self.$body($p, rm)
        }
        /// The body of the public operation of the same name: the same computation without the
        /// public precision check, for internal callers at their working width.
        pub(crate) fn $body(&self, $p: usize, rm: RoundingMode) -> $ret {
            match &self.inner {
                Flavor::Value(v) => match Self::exact_operand(v) {
                    Ok((x, acc)) => Self::round_exact(acc, $p, rm, |q, r| {
                        Self::result_to_ext(x.$fname(q, r), x.is_zero(), true)
                    }),
                    Err(e) => Self::result_to_ext(Err(e), false, true),
                },
                Flavor::Inf(s) => if s.is_positive() $pos_inf else $neg_inf,
                Flavor::NaN(err) => Self::nan(*err),
            }
        }
    };
}

macro_rules! gen_wrapper_arg_rm_cc {
    // rounded at exactly `p` bits through `round_exact`, with a per-operation flag
    ($comment:literal, $fname:ident, $body:ident, $ret:ty, $pos_inf:block, $neg_inf:block, $p:ident, usize) => {
        #[doc=$comment]
        pub fn $fname(&self, $p: usize, rm: RoundingMode, cc: &mut Consts) -> $ret {
            if !crate::defs::precision_in_range($p) {
                return crate::defs::Refuse::refused();
            }
            self.$body($p, rm, cc)
        }
        /// The body of the public operation of the same name: the same computation without the
        /// public precision check, for internal callers at their working width.
        pub(crate) fn $body(&self, $p: usize, rm: RoundingMode, cc: &mut Consts) -> $ret {
            match &self.inner {
                Flavor::Value(v) => match Self::exact_operand(v) {
                    Ok((x, acc)) => Self::round_exact(acc, $p, rm, |q, r| {
                        Self::result_to_ext(x.$fname(q, r, cc), x.is_zero(), true)
                    }),
                    Err(e) => Self::result_to_ext(Err(e), false, true),
                },
                Flavor::Inf(s) => if s.is_positive() $pos_inf else $neg_inf,
                Flavor::NaN(err) => Self::nan(*err),
            }
        }
    };
}

macro_rules! gen_wrapper_word_rm_cc {
    // a reduction that is not a rounded function value: word precision, accumulated flag
    ($comment:literal, $fname:ident, $body:ident, $ret:ty, $pos_inf:block, $neg_inf:block, $p:ident, $p_type:ty) => {
        #[doc=$comment]
        pub fn $fname(&self, $p: $p_type, rm: RoundingMode, cc: &mut Consts) -> $ret {
            if !crate::defs::precision_in_range($p) {
                return crate::defs::Refuse::refused();
            }
            self.$body($p, rm, cc)
        }
        /// The body of the public operation of the same name: the same computation without the
        /// public precision check, for internal callers at their working width.
        pub(crate) fn $body(&self, $p: $p_type, rm: RoundingMode, cc: &mut Consts) -> $ret {
            match &self.inner {
                Flavor::Value(v) => {
                    Self::result_to_ext(v.$fname($p, rm, cc), v.is_zero(), true)
                },
                Flavor::Inf(s) => if s.is_positive() $pos_inf else $neg_inf,
                Flavor::NaN(err) => Self::nan(*err),
            }
        }
    };
}

macro_rules! gen_wrapper_ovf_rm_cc {
    // like gen_wrapper_arg_rm_cc, for functions whose only ExponentOverflow away from zero is a
    // finite result past the range: that overflow follows the rounding mode
    ($comment:literal, $fname:ident, $body:ident, $ret:ty, $pos_inf:block, $neg_inf:block, $p:ident, usize) => {
        #[doc=$comment]
        pub fn $fname(&self, $p: usize, rm: RoundingMode, cc: &mut Consts) -> $ret {
            if !crate::defs::precision_in_range($p) {
                return crate::defs::Refuse::refused();
            }
            self.$body($p, rm, cc)
        }
        /// The body of the public operation of the same name: the same computation without the
        /// public precision check, for internal callers at their working width.
        pub(crate) fn $body(&self, $p: usize, rm: RoundingMode, cc: &mut Consts) -> $ret {
            match &self.inner {
                Flavor::Value(v) => match Self::exact_operand(v) {
                    Ok((x, acc)) => Self::round_exact(acc, $p, rm, |q, r| {
                        if x.is_zero() {
                            // a pole at zero (Γ, Ei) is an exact infinity in every mode
                            Self::result_to_ext(x.$fname(q, r, cc), true, true)
                        } else {
                            Self::result_to_ext_rm(x.$fname(q, r, cc), false, true, q, r)
                        }
                    }),
                    Err(e) => Self::result_to_ext(Err(e), false, true),
                },
                Flavor::Inf(s) => if s.is_positive() $pos_inf else $neg_inf,
                Flavor::NaN(err) => Self::nan(*err),
            }
        }
    };
}

macro_rules! gen_wrapper_log {
    ($comment:literal, $fname:ident, $body:ident, $ret:ty, $pos_inf:block, $neg_inf:block, $p:ident, usize) => {
        #[doc=$comment]
        pub fn $fname(&self, $p: usize, rm: RoundingMode, cc: &mut Consts) -> $ret {
            if !crate::defs::precision_in_range($p) {
                return crate::defs::Refuse::refused();
            }
            self.$body($p, rm, cc)
        }
        /// The body of the public operation of the same name: the same computation without the
        /// public precision check, for internal callers at their working width.
        pub(crate) fn $body(&self, $p: usize, rm: RoundingMode, cc: &mut Consts) -> $ret {
            match &self.inner {
                Flavor::Value(v) => {
                    if v.is_zero() {
                        return INF_NEG;
                    }
                    match Self::exact_operand(v) {
                        Ok((x, acc)) => Self::round_exact(acc, $p, rm, |q, r| {
                            Self::result_to_ext(x.$fname(q, r, cc), false, true)
                        }),
                        Err(e) => Self::result_to_ext(Err(e), false, true),
                    }
                },
                Flavor::Inf(s) => if s.is_positive() $pos_inf else $neg_inf,
                Flavor::NaN(err) => Self::nan(*err),
            }
        }
    };
}

impl ExactNum {
    /// Returns the absolute value of `self`. Takes ownership; nothing is copied.
    ///
    /// Accuracy: correctly-rounded
    pub fn abs(mut self) -> Self {
        if self.is_negative() {
            self.inv_sign();
        }
        self
    }

    /// [`Self::abs`] of a borrowed `self`: the result's limbs are written straight from `self`.
    ///
    /// Accuracy: correctly-rounded
    pub fn abs_ref(&self) -> Self {
        match &self.inner {
            Flavor::Value(v) => Self::result_to_ext(v.abs(), false, true),
            Flavor::Inf(_) => INF_POS,
            Flavor::NaN(err) => Self::nan(*err),
        }
    }

    /// `-self` of a borrowed `self` (the by-value form is [`core::ops::Neg`]): the result's limbs are
    /// written straight from `self`.
    ///
    /// Accuracy: correctly-rounded
    pub fn neg_ref(&self) -> Self {
        match &self.inner {
            Flavor::Value(v) => Self::result_to_ext(v.neg(), false, true),
            Flavor::Inf(s) => Self::inf_with_sign(!s.is_positive()),
            Flavor::NaN(err) => Self::nan(*err),
        }
    }

    /// [`Self::floor`] of a borrowed `self`: the integer part is written straight into the result.
    ///
    /// Accuracy: correctly-rounded
    pub fn floor_ref(&self) -> Self {
        match &self.inner {
            Flavor::Value(v) => Self::result_to_ext(v.floor_ref(), v.is_zero(), true),
            Flavor::Inf(s) => {
                if s.is_positive() {
                    INF_POS
                } else {
                    INF_NEG
                }
            }
            Flavor::NaN(err) => Self::nan(*err),
        }
    }

    /// Returns a value with the magnitude of `self` and the sign of `sign`.
    ///
    /// Accuracy: correctly-rounded
    pub fn copysign(&self, sign: &Self, p: usize, rm: RoundingMode) -> Self {
        if !crate::defs::precision_in_range(p) {
            return crate::defs::Refuse::refused();
        }
        self.copysign_body(sign, p, rm)
    }

    /// Body of [`Self::copysign`]: the same computation without the ceiling check, for the kernels at
    /// working widths up to `MAX_INTERNAL_WORKING_WIDTH`.
    pub(crate) fn copysign_body(&self, sign: &Self, p: usize, rm: RoundingMode) -> Self {
        if self.is_nan() {
            return Self::nan(self.err());
        }
        let sign_num = match &sign.inner {
            Flavor::Value(v) => v.clone(),
            Flavor::Inf(s) => with_prec(p, || ExactNumNumber::from_i8(s.to_int(), p)),
            Flavor::NaN(_) => with_prec(p, || ExactNumNumber::new(p)),
        };
        let sign_num = match sign_num {
            Ok(v) => v,
            Err(e) => return Self::nan(Some(e)),
        };
        match &self.inner {
            Flavor::Value(v) => {
                Self::result_to_ext(with_prec(p, || v.copysign(&sign_num, p, rm)), false, true)
            }
            Flavor::Inf(_) => {
                if sign.is_negative() || (sign.is_zero() && sign_num.is_negative()) {
                    INF_NEG
                } else {
                    INF_POS
                }
            }
            Flavor::NaN(err) => Self::nan(*err),
        }
    }
    /// Returns the next representable value from `self` toward `toward` at precision `p`.
    ///
    /// Accuracy: correctly-rounded
    pub fn next_after(&self, toward: &Self, p: usize, rm: RoundingMode) -> Self {
        if !crate::defs::precision_in_range(p) {
            return crate::defs::Refuse::refused();
        }
        self.next_after_body(toward, p, rm)
    }

    /// Body of [`Self::next_after`]: the same computation without the ceiling check, for the kernels at
    /// working widths up to `MAX_INTERNAL_WORKING_WIDTH`.
    pub(crate) fn next_after_body(&self, toward: &Self, p: usize, rm: RoundingMode) -> Self {
        if self.is_nan() {
            return Self::nan(self.err());
        }
        if toward.is_nan() {
            return Self::nan(toward.err());
        }
        match (&self.inner, &toward.inner) {
            (Flavor::Value(v), Flavor::Value(t)) => {
                Self::result_to_ext(with_prec(p, || v.next_after(t, p, rm)), false, true)
            }
            // A finite value steps toward ±Inf (from ±MAX onto ±Inf).
            (Flavor::Value(v), Flavor::Inf(s)) => Self::result_to_ext(
                with_prec(p, || v.next_toward(s.is_positive(), p)),
                false,
                true,
            ),
            // ±Inf toward anything else steps onto ±MAX at precision p.
            (Flavor::Inf(a), Flavor::Inf(b)) if a == b => Self::inf_with_sign(a.is_positive()),
            (Flavor::Inf(a), _) => {
                let r = with_prec(p, || {
                    let mut m = ExactNumNumber::max_value(p)?;
                    m.set_sign(*a);
                    m.set_inexact(true);
                    Ok(m)
                });
                Self::result_to_ext(r, false, true)
            }
            (Flavor::NaN(err), _) | (_, Flavor::NaN(err)) => Self::nan(*err),
        }
    }
    gen_wrapper_own!(
        "Returns the integer part of `self`.
Accuracy: correctly-rounded",
        int,
        Self,
        { NAN },
        { NAN },
    );
    gen_wrapper_own!(
        "Returns the fractional part of `self`.
Accuracy: correctly-rounded",
        fract,
        Self,
        { NAN },
        { NAN },
    );

    /// Integer and fractional parts of a finite `self`, rebuilt from its
    /// borrowed mantissa words: the integer part keeps the top `e` bits, the
    /// fractional part the rest. Both are fresh constructions through
    /// [`Self::from_words`], never a copy of `self`, so this adds no
    /// helper-copy site. The parts are exact, with `inexact` clear; the
    /// caller rounds them. A part that comes back NaN (only an allocation
    /// failure can do that) is left for the caller to map to `Err`.
    fn int_frac_parts(&self) -> Result<(Self, Self), Error> {
        let (words, n, sign, e, _) = match self.value_parts() {
            Some(parts) => parts,
            None => return Err(Error::InvalidArgument),
        };
        let width = words
            .len()
            .checked_mul(WORD_BIT_SIZE)
            .ok_or(Error::InvalidArgument)?;
        if e <= 0 {
            // |self| < 1: the integer part is a signed zero, the fractional
            // part is self rebuilt from its words.
            let mut int_m = Mantissa::from_words(width, words)?;
            int_m.set_zero();
            let int_part = Self::from_words_body(int_m.digits(), sign, e);
            let frac_part = Self::from_words_body(words, sign, e);
            return Ok((int_part, frac_part));
        }
        let e_usize = usize::try_from(e).map_err(|_| Error::InvalidArgument)?;
        if e_usize >= n {
            // No fractional bits: the integer part is self rebuilt from its
            // words, the fractional part is a signed zero.
            let int_part = Self::from_words_body(words, sign, e);
            let mut frac_m = Mantissa::from_words(width, words)?;
            frac_m.set_zero();
            let frac_part = Self::from_words_body(frac_m.digits(), sign, e);
            return Ok((int_part, frac_part));
        }
        // 0 < e < n (so `self` is normal and `n` is the full width): split
        // the mantissa at the binary point.
        let mut int_m = Mantissa::from_words(width, words)?;
        int_m.mask_bits(n - e_usize, false);
        let int_part = Self::from_words_body(int_m.digits(), sign, e);
        let mut frac_m = Mantissa::from_words(width, words)?;
        frac_m.mask_bits(e_usize, true);
        let frac_part = Self::from_words_body(frac_m.digits(), sign, e);
        Ok((int_part, frac_part))
    }

    /// MPFR `mpfr_modf`: integer part (trunc toward 0) and fractional part with the
    /// sign of `self`, each rounded to `p` bits with `rm`.
    ///
    /// Both parts are rebuilt from the borrowed mantissa words (no copy of
    /// `self`), then rounded with `set_precision(p, rm)`. With
    /// `RoundingMode::None`, `set_precision` still truncates storage to
    /// `ceil(p/64)` words and sets `inexact` when that drops bits (it does
    /// not keep the prior storage width). Infinities are handled before the
    /// split (the split is defined for finite values only): `+Inf` gives
    /// `(+Inf, +0)` and `-Inf` gives `(-Inf, -0)`. The split allocates the
    /// two fresh mantissas; a failure surfaces as a NaN carrying
    /// `MemoryAllocation`, mapped here to `Err`, and `set_precision` surfaces
    /// allocation failure as `Err(MemoryAllocation)`.
    ///
    /// Accuracy: correctly-rounded (each part, single rounding from its exact part)
    ///
    /// ## Errors
    ///
    ///  - `InvalidArgument`: a NaN input with no carried error, or `p` outside
    ///    `MIN_PRECISION..=MAX_PRECISION`.
    ///  - The NaN input's own carried error, when it has one.
    ///  - `MemoryAllocation`: an exact part or a rounding step could not allocate.
    pub fn modf(&self, p: usize, rm: RoundingMode) -> Result<(Self, Self), Error> {
        if !crate::defs::precision_in_range(p) {
            return crate::defs::Refuse::refused();
        }
        self.modf_body(p, rm)
    }

    /// Body of [`Self::modf`]: the same computation without the ceiling check, for the kernels at
    /// working widths up to `MAX_INTERNAL_WORKING_WIDTH`.
    pub(crate) fn modf_body(&self, p: usize, rm: RoundingMode) -> Result<(Self, Self), Error> {
        if !(crate::defs::MIN_PRECISION..=crate::defs::MAX_INTERNAL_WORKING_WIDTH).contains(&p) {
            return Err(Error::InvalidArgument);
        }
        if self.is_nan() {
            return Err(match self.err() {
                Some(e) => e,
                None => Error::InvalidArgument,
            });
        }
        if self.is_inf() {
            let mut frac = Self::new_body(p);
            if self.is_inf_neg() {
                frac.set_sign(Sign::Neg);
            }
            let int_part = if self.is_inf_neg() { INF_NEG } else { INF_POS };
            return Ok((int_part, frac));
        }
        let (mut int_part, mut frac_part) = self.int_frac_parts()?;
        if int_part.is_nan() {
            return Err(match int_part.err() {
                Some(e) => e,
                None => Error::InvalidArgument,
            });
        }
        if frac_part.is_nan() {
            return Err(match frac_part.err() {
                Some(e) => e,
                None => Error::InvalidArgument,
            });
        }
        int_part.set_precision_body(p, rm)?;
        frac_part.set_precision_body(p, rm)?;
        Ok((int_part, frac_part))
    }

    /// True when the truncated integer part of `self` is odd: the units bit
    /// of the mantissa words, at position `n - e` for a finite `self` with
    /// `0 < e < n`. A zero truncated part, and any part outside that range,
    /// is even.
    fn trunc_is_odd(&self) -> Result<bool, Error> {
        let (words, n, _, e, _) = match self.value_parts() {
            Some(parts) => parts,
            None => return Err(Error::InvalidArgument),
        };
        if e <= 0 {
            return Ok(false);
        }
        let e_usize = usize::try_from(e).map_err(|_| Error::InvalidArgument)?;
        if e_usize >= n {
            return Ok(false);
        }
        let pos = n - e_usize;
        let wi = pos / WORD_BIT_SIZE;
        let bi = pos % WORD_BIT_SIZE;
        let bit = u32::try_from(bi).map_err(|_| Error::InvalidArgument)?;
        Ok(((words[wi] >> bit) & 1) != 0)
    }

    /// The integer `self` rounds to with `rm`, or an error. `RoundingMode::None`
    /// does not round to an integer: a non-integer input is refused, an integer
    /// input passes through. NaN and Inf are refused (a NaN's carried error
    /// propagates, a bare NaN is `InvalidArgument`).
    ///
    /// The rounding is decided from the exact parts: the truncated integer and
    /// the fractional part, rebuilt from the mantissa words without copying
    /// `self`. A fractional part of exactly one half rounds to the even
    /// neighbour under `ToEven` and to the odd neighbour under `ToOdd`; a
    /// round-up adds one unit away from zero at one word more precision than
    /// the truncated part, so the sum is exact.
    fn rounded_int(&self, rm: RoundingMode) -> Result<Self, Error> {
        if self.is_nan() {
            return Err(match self.err() {
                Some(e) => e,
                None => Error::InvalidArgument,
            });
        }
        if self.is_inf() {
            return Err(Error::InvalidArgument);
        }
        let (trunc, frac) = self.int_frac_parts()?;
        if trunc.is_nan() || frac.is_nan() {
            let bad = if trunc.is_nan() { &trunc } else { &frac };
            return Err(match bad.err() {
                Some(e) => e,
                None => Error::InvalidArgument,
            });
        }
        if frac.is_zero() {
            return Ok(trunc);
        }
        let negative = self.is_negative();
        let half = Self::pow2_body(-1, 128)?;
        let cmp = match frac.abs().compare(&half) {
            Some(c) => c,
            None => return Err(Error::InvalidArgument),
        };
        let trunc_odd = self.trunc_is_odd()?;
        let round_up = match rm {
            RoundingMode::None => return Err(Error::InvalidArgument),
            RoundingMode::ToZero => false,
            RoundingMode::FromZero => true,
            RoundingMode::Up => !negative,
            RoundingMode::Down => negative,
            RoundingMode::ToEven => cmp > 0 || (cmp == 0 && trunc_odd),
            RoundingMode::ToOdd => cmp > 0 || (cmp == 0 && !trunc_odd),
        };
        if !round_up {
            return Ok(trunc);
        }
        let (twords, _, _, _, _) = match trunc.value_parts() {
            Some(parts) => parts,
            None => return Err(Error::InvalidArgument),
        };
        let p_big = twords
            .len()
            .checked_mul(WORD_BIT_SIZE)
            .and_then(|w| w.checked_add(WORD_BIT_SIZE))
            .ok_or(Error::InvalidArgument)?;
        let one = if negative {
            Self::from_i8_body(-1, p_big)
        } else {
            Self::from_i8_body(1, p_big)
        };
        let rounded = trunc.add_body(&one, p_big, RoundingMode::ToZero);
        if rounded.is_nan() {
            return Err(match rounded.err() {
                Some(e) => e,
                None => Error::InvalidArgument,
            });
        }
        if !rounded.is_int() {
            return Err(Error::InvalidArgument);
        }
        Ok(rounded)
    }

    /// The value of an integer `self` as an `i128`, by repeated halving with the
    /// existing exact `rem`/`div`/`int` operations (no new constant cache, no
    /// mantissa-word arithmetic). The caller range-checks first, so the loop runs
    /// at most 64 times for a value that fits a 64-bit type; a value that does
    /// not reach zero in 128 halvings is refused rather than truncated. The
    /// working value is rebuilt from the mantissa words for a non-negative
    /// input (no copy of `self`); `rem` borrows the working value.
    fn int_i128(&self) -> Result<i128, Error> {
        if self.is_zero() {
            return Ok(0);
        }
        let negative = self.is_negative();
        let mut work = if negative {
            ExactNum::mul_ref_body(
                self,
                &Self::from_i8_body(-1, 128),
                128,
                RoundingMode::ToEven,
            )
        } else {
            match self.value_parts() {
                Some((words, _, sign, e, _)) => Self::from_words_body(words, sign, e),
                None => return Err(Error::InvalidArgument),
            }
        };
        if work.is_nan() {
            return Err(match work.err() {
                Some(e) => e,
                None => Error::InvalidArgument,
            });
        }
        let two = Self::from_i8_body(2, 128);
        let mut acc: u128 = 0;
        for i in 0..128usize {
            if work.is_zero() {
                break;
            }
            let rem = work.rem(&two);
            if rem.is_nan() {
                return Err(match rem.err() {
                    Some(e) => e,
                    None => Error::InvalidArgument,
                });
            }
            if !rem.is_zero() {
                let bit = u32::try_from(i).map_err(|_| Error::InvalidArgument)?;
                acc = acc
                    .checked_add(1u128.checked_shl(bit).ok_or(Error::InvalidArgument)?)
                    .ok_or(Error::InvalidArgument)?;
            }
            let quot = work.div_body(&two, 128, RoundingMode::ToEven).int();
            if quot.is_nan() {
                return Err(match quot.err() {
                    Some(e) => e,
                    None => Error::InvalidArgument,
                });
            }
            work = quot;
        }
        if !work.is_zero() {
            return Err(Error::InvalidArgument);
        }
        let mag = i128::try_from(acc).map_err(|_| Error::InvalidArgument)?;
        if negative {
            mag.checked_neg().ok_or(Error::InvalidArgument)
        } else {
            Ok(mag)
        }
    }

    /// True when the integer `self` rounds to with `rm` lies in
    /// `[min, max]` (both exact values at p=128). Any error in rounding is false,
    /// including NaN and Inf inputs.
    fn fits_range(&self, rm: RoundingMode, min: &Self, max: &Self) -> bool {
        match self.rounded_int(rm) {
            Ok(r) => {
                matches!(r.compare(min), Some(c) if c >= 0)
                    && matches!(r.compare(max), Some(c) if c <= 0)
            }
            Err(_) => false,
        }
    }

    /// MPFR `get_sj`: `self` rounded to an integer with `rm`, as an `i64`.
    ///
    /// Unlike MPFR, which saturates, an out-of-range result is refused with
    /// `InvalidArgument` — never a saturated value. `RoundingMode::None` does
    /// not round: a non-integer input is refused. `-0` converts to `0`.
    ///
    /// ## Errors
    ///
    ///  - `InvalidArgument`: NaN/Inf input, a non-integer input with `None`, or a
    ///    rounded value outside `i64::MIN..=i64::MAX`.
    ///  - The NaN input's own carried error, when it has one.
    ///  - `MemoryAllocation`: a rounding or halving step could not allocate.
    pub fn to_i64(&self, rm: RoundingMode) -> Result<i64, Error> {
        let r = self.rounded_int(rm)?;
        if r.compare(&Self::from_i64_body(i64::MIN, 128)) == Some(-1)
            || r.compare(&Self::from_i64_body(i64::MAX, 128)) == Some(1)
        {
            return Err(Error::InvalidArgument);
        }
        i64::try_from(r.int_i128()?).map_err(|_| Error::InvalidArgument)
    }

    /// MPFR `get_uj`: `self` rounded to an integer with `rm`, as a `u64`.
    /// Same refusal rules as [`Self::to_i64`]; a negative rounded value (other
    /// than `-0`, which is `0`) is refused, never saturated.
    pub fn to_u64(&self, rm: RoundingMode) -> Result<u64, Error> {
        let r = self.rounded_int(rm)?;
        if r.compare(&Self::from_u64_body(0, 128)) == Some(-1)
            || r.compare(&Self::from_u64_body(u64::MAX, 128)) == Some(1)
        {
            return Err(Error::InvalidArgument);
        }
        u64::try_from(r.int_i128()?).map_err(|_| Error::InvalidArgument)
    }

    /// MPFR `get_si`: `self` rounded to an integer with `rm`, as an `i32`.
    /// Same refusal rules as [`Self::to_i64`].
    pub fn to_i32(&self, rm: RoundingMode) -> Result<i32, Error> {
        let r = self.rounded_int(rm)?;
        if r.compare(&Self::from_i32_body(i32::MIN, 128)) == Some(-1)
            || r.compare(&Self::from_i32_body(i32::MAX, 128)) == Some(1)
        {
            return Err(Error::InvalidArgument);
        }
        i32::try_from(r.int_i128()?).map_err(|_| Error::InvalidArgument)
    }

    /// MPFR `get_ui`: `self` rounded to an integer with `rm`, as a `u32`.
    /// Same refusal rules as [`Self::to_i64`].
    pub fn to_u32(&self, rm: RoundingMode) -> Result<u32, Error> {
        let r = self.rounded_int(rm)?;
        if r.compare(&Self::from_u32_body(0, 128)) == Some(-1)
            || r.compare(&Self::from_u32_body(u32::MAX, 128)) == Some(1)
        {
            return Err(Error::InvalidArgument);
        }
        u32::try_from(r.int_i128()?).map_err(|_| Error::InvalidArgument)
    }

    /// True when `self` rounded to an integer with `rm` fits in an `i64`.
    /// NaN, Inf and rounding errors are false, never an error.
    pub fn fits_i64(&self, rm: RoundingMode) -> bool {
        self.fits_range(
            rm,
            &Self::from_i64_body(i64::MIN, 128),
            &Self::from_i64_body(i64::MAX, 128),
        )
    }

    /// True when `self` rounded to an integer with `rm` fits in a `u64`.
    pub fn fits_u64(&self, rm: RoundingMode) -> bool {
        self.fits_range(
            rm,
            &Self::from_u64_body(0, 128),
            &Self::from_u64_body(u64::MAX, 128),
        )
    }

    /// True when `self` rounded to an integer with `rm` fits in an `i32`.
    pub fn fits_i32(&self, rm: RoundingMode) -> bool {
        self.fits_range(
            rm,
            &Self::from_i32_body(i32::MIN, 128),
            &Self::from_i32_body(i32::MAX, 128),
        )
    }

    /// True when `self` rounded to an integer with `rm` fits in a `u32`.
    pub fn fits_u32(&self, rm: RoundingMode) -> bool {
        self.fits_range(
            rm,
            &Self::from_u32_body(0, 128),
            &Self::from_u32_body(u32::MAX, 128),
        )
    }

    gen_wrapper_own!(
        "Returns the smallest integer greater than or equal to `self`.
Accuracy: correctly-rounded",
        ceil,
        Self,
        { INF_POS },
        { INF_NEG },
    );
    gen_wrapper_own!(
        "Returns the largest integer less than or equal to `self`.
Accuracy: correctly-rounded",
        floor,
        Self,
        { INF_POS },
        { INF_NEG },
    );
    /// Returns the rounded number with `n` binary positions in the fractional part of the number using rounding mode `rm`.
    /// Takes ownership; the result is written in the operand's storage.
    ///
    /// Accuracy: correctly-rounded
    pub fn round(self, n: usize, rm: RoundingMode) -> Self {
        match self.inner {
            Flavor::Value(v) => {
                let is_zero = v.is_zero();
                Self::result_to_ext(v.round(n, rm), is_zero, true)
            }
            Flavor::Inf(s) => {
                if s.is_positive() {
                    INF_POS
                } else {
                    INF_NEG
                }
            }
            Flavor::NaN(err) => Self::nan(err),
        }
    }
    /// Computes the square root of a number with precision `p`. The result is rounded using
    /// the rounding mode `rm` at exactly `p` bits; `inexact()` reports this operation only.
    /// The function returns NaN if the precision `p` is incorrect.
    ///
    /// Accuracy: correctly-rounded
    pub fn sqrt(&self, p: usize, rm: RoundingMode) -> Self {
        if !crate::defs::precision_in_range(p) {
            return crate::defs::Refuse::refused();
        }
        self.sqrt_body(p, rm)
    }

    /// Body of [`Self::sqrt`]: the same computation without the ceiling check, for the kernels at
    /// working widths up to `MAX_INTERNAL_WORKING_WIDTH`.
    pub(crate) fn sqrt_body(&self, p: usize, rm: RoundingMode) -> Self {
        match &self.inner {
            Flavor::Value(v) => match Self::exact_operand(v) {
                Ok((x, acc)) => Self::round_exact(acc, p, rm, |q, r| {
                    Self::result_to_ext(x.sqrt(q, r), x.is_zero(), true)
                }),
                Err(e) => Self::result_to_ext(Err(e), false, true),
            },
            Flavor::Inf(s) => {
                if s.is_positive() {
                    INF_POS
                } else {
                    Self::nan(Some(Error::InvalidArgument))
                }
            }
            Flavor::NaN(err) => Self::nan(*err),
        }
    }
    gen_wrapper_exact_rm!(
        "Computes the cube root of a number with precision `p`. The result is rounded using the rounding mode `rm`.
        Precision is rounded upwards to the word size. The function returns NaN if the precision `p` is incorrect.
Accuracy: correctly-rounded",
        cbrt,
        cbrt_body,
        Self,
        { INF_POS },
        { INF_NEG },
        p,
        usize
    );
    /// Computes the `n`-th root of `self` with precision `p`. `n = 2` and `n = 3` delegate to [`sqrt`](Self::sqrt) and [`cbrt`](Self::cbrt).
    ///
    /// Accuracy: correctly-rounded
    pub fn nth_root(&self, n: usize, p: usize, rm: RoundingMode) -> Self {
        if !crate::defs::precision_in_range(p) {
            return crate::defs::Refuse::refused();
        }
        self.nth_root_body(n, p, rm)
    }

    /// Body of [`Self::nth_root`]: the same computation without the ceiling check, for the kernels at
    /// working widths up to `MAX_INTERNAL_WORKING_WIDTH`.
    pub(crate) fn nth_root_body(&self, n: usize, p: usize, rm: RoundingMode) -> Self {
        let x = self.exact_copy_ext();
        Self::round_exact(self.inexact_accumulated(), p, rm, |q, r| {
            x.nth_root_word(n, q, r)
        })
    }

    /// Word-precision implementation of [`Self::nth_root`].
    fn nth_root_word(&self, n: usize, p: usize, rm: RoundingMode) -> Self {
        if n == 0 {
            return Self::nan(Some(Error::InvalidArgument));
        }
        match &self.inner {
            Flavor::Value(v) => Self::result_to_ext(v.nth_root(n, p, rm), v.is_zero(), true),
            Flavor::Inf(s) => {
                if n.is_multiple_of(2) {
                    if s.is_negative() {
                        NAN
                    } else {
                        INF_POS
                    }
                } else if s.is_negative() {
                    INF_NEG
                } else {
                    INF_POS
                }
            }
            Flavor::NaN(err) => Self::nan(*err),
        }
    }
    gen_wrapper_log!(
        "Computes the natural logarithm of a number with precision `p`. The result is rounded using the rounding mode `rm`.
        This function requires constants cache `cc` for computing the result.
        Precision is rounded upwards to the word size. The function returns NaN if the precision `p` is incorrect.
Accuracy: correctly-rounded",
        ln,
        ln_body,
        Self,
        { INF_POS },
        { NAN },
        p,
        usize
    );
    gen_wrapper_log!(
        "Computes the logarithm base 2 of a number with precision `p`. The result is rounded using the rounding mode `rm`.
        This function requires constants cache `cc` for computing the result.
        Precision is rounded upwards to the word size. The function returns NaN if the precision `p` is incorrect.
Accuracy: correctly-rounded",
        log2,
        log2_body,
        Self,
        { INF_POS },
        { NAN },
        p,
        usize
    );
    gen_wrapper_log!(
        "Computes the logarithm base 10 of a number with precision `p`. The result is rounded using the rounding mode `rm`.
        This function requires constants cache `cc` for computing the result.
        Precision is rounded upwards to the word size. The function returns NaN if the precision `p` is incorrect.
Accuracy: correctly-rounded",
        log10,
        log10_body,
        Self,
        { INF_POS },
        { NAN },
        p,
        usize
    );
    gen_wrapper_ovf_rm_cc!(
        "Computes `e` to the power of `self` with precision `p`. The result is rounded using the rounding mode `rm`.
        This function requires constants cache `cc` for computing the result.
        Precision is rounded upwards to the word size. The function returns NaN if the precision `p` is incorrect.
Accuracy: correctly-rounded",
        exp,
        exp_body,
        Self,
        { INF_POS },
        { Self::new_body(p) },
        p,
        usize
    );
    gen_wrapper_ovf_rm_cc!(
        "Computes `2` to the power of `self` with precision `p`. The result is rounded using the rounding mode `rm`.
        This function requires constants cache `cc` for computing the result.
        Precision is rounded upwards to the word size. The function returns NaN if the precision `p` is incorrect.
Accuracy: correctly-rounded",
        exp2,
        exp2_body,
        Self,
        { INF_POS },
        { Self::new_body(p) },
        p,
        usize
    );
    gen_wrapper_ovf_rm_cc!(
        "Computes `10` to the power of `self` with precision `p`. The result is rounded using the rounding mode `rm`.
        This function requires constants cache `cc` for computing the result.
        Precision is rounded upwards to the word size. The function returns NaN if the precision `p` is incorrect.
Accuracy: correctly-rounded",
        exp10,
        exp10_body,
        Self,
        { INF_POS },
        { Self::new_body(p) },
        p,
        usize
    );
    gen_wrapper_word_rm_cc!(
        "Reduces `self` modulo `2π` into the interval `(-2π, 2π)` (`self − 2πk`, `k` rounded toward zero), rounded
        to precision `p` with rounding mode `rm`, however close `self` lies to a multiple of 2π.
        This function requires constants cache `cc` for computing the result.
Accuracy: correctly-rounded",
        rem_pi,
        rem_pi_body,
        Self,
        { NAN },
        { NAN },
        p,
        usize
    );

    gen_wrapper_arg_rm_cc!(
        "Computes the sine of a number with precision `p`. The result is rounded using the rounding mode `rm`.
        This function requires constants cache `cc` for computing the result.
        Precision is rounded upwards to the word size. The function returns NaN if the precision `p` is incorrect.
Accuracy: correctly-rounded",
        sin,
        sin_body,
        Self,
        { NAN },
        { NAN },
        p,
        usize
    );
    gen_wrapper_arg_rm_cc!(
        "Computes the cosine of a number with precision `p`. The result is rounded using the rounding mode `rm`.
        This function requires constants cache `cc` for computing the result.
        Precision is rounded upwards to the word size. The function returns NaN if the precision `p` is incorrect.
Accuracy: correctly-rounded",
        cos,
        cos_body,
        Self,
        { NAN },
        { NAN },
        p,
        usize
    );
    /// Computes `(sin(self), cos(self))` with precision `p` using a shared argument reduction.
    ///
    /// Accuracy: correctly-rounded
    pub fn sin_cos(&self, p: usize, rm: RoundingMode, cc: &mut Consts) -> (Self, Self) {
        if !crate::defs::precision_in_range(p) {
            return crate::defs::Refuse::refused();
        }
        self.sin_cos_body(p, rm, cc)
    }

    /// Body of [`Self::sin_cos`]: the same computation without the ceiling check, for the kernels at
    /// working widths up to `MAX_INTERNAL_WORKING_WIDTH`.
    pub(crate) fn sin_cos_body(&self, p: usize, rm: RoundingMode, cc: &mut Consts) -> (Self, Self) {
        // Each result goes through its own exact-p-bit rounding and per-operation flag.
        (self.sin_body(p, rm, cc), self.cos_body(p, rm, cc))
    }
    gen_wrapper_arg_rm_cc!(
        "Computes the tangent of a number with precision `p`. The result is rounded using the rounding mode `rm`.
        This function requires constants cache `cc` for computing the result.
        Precision is rounded upwards to the word size. The function returns NaN if the precision `p` is incorrect.
Accuracy: correctly-rounded",
        tan,
        tan_body,
        Self,
        { NAN },
        { NAN },
        p,
        usize
    );
    gen_wrapper_arg_rm_cc!(
        "Computes the arcsine of a number with precision `p`. The result is rounded using the rounding mode `rm`.
        This function requires constants cache `cc` for computing the result.
        Precision is rounded upwards to the word size. The function returns NaN if the precision `p` is incorrect.
Accuracy: correctly-rounded", 
        asin,
        asin_body,
        Self,
        {NAN},
        {NAN},
        p,
        usize
    );
    gen_wrapper_arg_rm_cc!(
        "Computes the arccosine of a number with precision `p`. The result is rounded using the rounding mode `rm`.
        This function requires constants cache `cc` for computing the result.
        Precision is rounded upwards to the word size. The function returns NaN if the precision `p` is incorrect.
Accuracy: correctly-rounded",
        acos,
        acos_body,
        Self,
        { NAN },
        { NAN },
        p,
        usize
    );

    gen_wrapper_ovf_rm_cc!(
        "Computes the hyperbolic sine of a number with precision `p`. The result is rounded using the rounding mode `rm`.
        This function requires constants cache cc for computing the result. 
        Precision is rounded upwards to the word size. The function returns NaN if the precision `p` is incorrect.
Accuracy: correctly-rounded",
        sinh,
        sinh_body,
        Self,
        { INF_POS },
        { INF_NEG },
        p,
        usize
    );
    gen_wrapper_ovf_rm_cc!(
        "Computes the hyperbolic cosine of a number with precision `p`. The result is rounded using the rounding mode `rm`.
        This function requires constants cache cc for computing the result. 
        Precision is rounded upwards to the word size. The function returns NaN if the precision `p` is incorrect.
Accuracy: correctly-rounded",
        cosh,
        cosh_body,
        Self,
        { INF_POS },
        { INF_POS },
        p,
        usize
    );
    /// Computes `(sinh(self), cosh(self))` with precision `p` using a single `exp(|x|)` evaluation.
    ///
    /// Accuracy: correctly-rounded
    pub fn sinh_cosh(&self, p: usize, rm: RoundingMode, cc: &mut Consts) -> (Self, Self) {
        if !crate::defs::precision_in_range(p) {
            return crate::defs::Refuse::refused();
        }
        self.sinh_cosh_body(p, rm, cc)
    }

    /// Body of [`Self::sinh_cosh`]: the same computation without the ceiling check, for the kernels at
    /// working widths up to `MAX_INTERNAL_WORKING_WIDTH`.
    pub(crate) fn sinh_cosh_body(
        &self,
        p: usize,
        rm: RoundingMode,
        cc: &mut Consts,
    ) -> (Self, Self) {
        // Each result goes through its own exact-p-bit rounding, per-operation flag and
        // mode-aware overflow.
        (self.sinh_body(p, rm, cc), self.cosh_body(p, rm, cc))
    }
    gen_wrapper_arg_rm_cc!(
        "Error function `erf(self)` with precision `p`.

# Precision

- Algorithm: Taylor series when `|x|.exponent() ≤ 2`; complementary asymptotic otherwise. Saturates to `±1` when `2|e| > p+4`.
- Bound: Ziv correct-rounding (`MAX_PREC_RETRY`). 1 ULP vs MPFR on `|x| ≲ 4`.
- Thresholds: exponent cut `≤ 2` (not a named constant).
- MPFR oracle: yes, `|x| ≲ 4` under `mpfr-tests`. Complex `erf` on the real axis uses the same oracle; GNU MPC has no `mpc_erf`.
Accuracy: correctly-rounded",
        erf,
        erf_body,
        Self,
        { ExactNum::from_u8_body(1, p) },
        { ExactNum::from_i8_body(-1, p) },
        p,
        usize
    );
    gen_wrapper_arg_rm_cc!(
        "Complementary error function `erfc(self) = 1 - erf(self)` with precision `p`.

# Precision

- Algorithm: `1 - erf` at extra working precision (same series / asymptotic as `erf`).
- Bound: Ziv correct-rounding (`MAX_PREC_RETRY`). 1 ULP vs MPFR on `|x| ≲ 4`.
- MPFR oracle: yes, `|x| ≲ 4` under `mpfr-tests`.
Accuracy: correctly-rounded",
        erfc,
        erfc_body,
        Self,
        { Self::new_body(p) },
        { ExactNum::from_u8_body(2, p) },
        p,
        usize
    );
    gen_wrapper_ovf_rm_cc!(
        "Gamma function `Γ(self)` with precision `p`. Poles at non-positive integers yield NaN (or +Inf at 0).

# Precision

- Algorithm: Stirling series for `ln Γ` then `exp`; reflection across the negative axis. Integer factorials for small positive integers.
- Bound: Ziv correct-rounding (`MAX_PREC_RETRY`). 1 ULP vs MPFR on the oracle domain.
- MPFR oracle: yes, under `mpfr-tests`.
Accuracy: correctly-rounded",
        gamma,
        gamma_body,
        Self,
        { INF_POS },
        { NAN },
        p,
        usize
    );
    gen_wrapper_ovf_rm_cc!(
        "`ln |Γ(self)|` with precision `p`. Poles at zero and the negative integers yield +Inf.

# Precision

- Algorithm: Stirling series (Bernoulli) at working precision `p + WORD_BIT_SIZE`.
- Bound: Ziv correct-rounding (`MAX_PREC_RETRY`). 1 ULP vs MPFR on the oracle domain.
- MPFR oracle: yes, under `mpfr-tests`.
Accuracy: correctly-rounded",
        ln_gamma,
        ln_gamma_body,
        Self,
        { INF_POS },
        { NAN },
        p,
        usize
    );
    gen_wrapper_ovf_rm_cc!(
        "Digamma `ψ(self)`. Poles at non-positive integers. Reflection for z < 0.

# Precision

- Algorithm: recurrence to a large argument, then Bernoulli series; reflection for `z < 0`.
- Bound: Ziv correct-rounding (`MAX_PREC_RETRY`). 1 ULP vs MPFR `digamma` on `z > 0`.
- MPFR oracle: yes, `z > 0` under `mpfr-tests`.
Accuracy: correctly-rounded",
        digamma,
        digamma_body,
        Self,
        { INF_POS },
        { NAN },
        p,
        usize
    );
    /// Lower incomplete gamma `γ(self, x)` for `self > 0`, `x ≥ 0`.
    ///
    /// # Precision
    ///
    /// - Algorithm: power series in `x` at working precision; `+∞` in `x` returns `Γ(self)`.
    /// - Bound: Ziv correct-rounding (`MAX_PREC_RETRY`).
    /// - MPFR oracle: identity `γ(s,x)=Γ(s)−Γ(s,x)`; upper uses `mpfr_gamma_inc`.
    ///
    /// Accuracy: correctly-rounded
    pub fn gammainc(&self, x: &Self, p: usize, rm: RoundingMode, cc: &mut Consts) -> Self {
        if !crate::defs::precision_in_range(p) {
            return crate::defs::Refuse::refused();
        }
        self.gammainc_body(x, p, rm, cc)
    }

    /// Body of [`Self::gammainc`]: the same computation without the ceiling check, for the kernels at
    /// working widths up to `MAX_INTERNAL_WORKING_WIDTH`.
    pub(crate) fn gammainc_body(
        &self,
        x: &Self,
        p: usize,
        rm: RoundingMode,
        cc: &mut Consts,
    ) -> Self {
        let this = self.exact_copy_ext();
        let x_c = x.exact_copy_ext();
        Self::round_exact(
            self.inexact_accumulated() || x.inexact_accumulated(),
            p,
            rm,
            |q, r| this.gammainc_word(&x_c, q, r, cc),
        )
    }

    /// Word-precision implementation of [`Self::gammainc`].
    fn gammainc_word(&self, x: &Self, p: usize, rm: RoundingMode, cc: &mut Consts) -> Self {
        match (&self.inner, &x.inner) {
            (Flavor::Value(s), Flavor::Value(xv)) => {
                Self::result_to_ext(s.gammainc(xv, p, rm, cc), xv.is_zero(), true)
            }
            (Flavor::Value(s), Flavor::Inf(sx)) => {
                if sx.is_positive() {
                    Self::result_to_ext(s.gamma(p, rm, cc), false, true)
                } else {
                    NAN
                }
            }
            (Flavor::NaN(err), _) | (_, Flavor::NaN(err)) => Self::nan(*err),
            (Flavor::Inf(_), _) => NAN,
        }
    }
    /// Upper incomplete gamma `Γ(self, x)` for `self > 0`, `x ≥ 0`.
    ///
    /// # Precision
    ///
    /// - Algorithm: for `x > self`, the asymptotic series (DLMF 8.11.2) with the first-omitted-term
    ///   remainder bound (8.11(ii)); otherwise `Γ(self) − γ(self, x)` with the measured
    ///   cancellation added to the working precision. `+∞` in `x` returns 0.
    /// - Bound: Ziv correct-rounding (`MAX_PREC_RETRY`).
    /// - MPFR oracle: yes, `mpfr_gamma_inc` under `mpfr-tests`.
    ///
    /// Accuracy: correctly-rounded
    pub fn gammainc_upper(&self, x: &Self, p: usize, rm: RoundingMode, cc: &mut Consts) -> Self {
        if !crate::defs::precision_in_range(p) {
            return crate::defs::Refuse::refused();
        }
        self.gammainc_upper_body(x, p, rm, cc)
    }

    /// Body of [`Self::gammainc_upper`]: the same computation without the ceiling check, for the kernels at
    /// working widths up to `MAX_INTERNAL_WORKING_WIDTH`.
    pub(crate) fn gammainc_upper_body(
        &self,
        x: &Self,
        p: usize,
        rm: RoundingMode,
        cc: &mut Consts,
    ) -> Self {
        let this = self.exact_copy_ext();
        let x_c = x.exact_copy_ext();
        Self::round_exact(
            self.inexact_accumulated() || x.inexact_accumulated(),
            p,
            rm,
            |q, r| this.gammainc_upper_word(&x_c, q, r, cc),
        )
    }

    /// Correctly rounded Lambert W dispatch for [`Self::lambert_w0`] / [`Self::lambert_wm1`].
    pub(crate) fn lambert_w_word(
        &self,
        minus1: bool,
        p: usize,
        rm: RoundingMode,
        cc: &mut Consts,
    ) -> Self {
        match &self.inner {
            Flavor::Value(v) => {
                Self::result_to_ext_rm(v.lambert_w(minus1, p, rm, cc), v.is_zero(), true, p, rm)
            }
            Flavor::Inf(sign) if !minus1 && sign.is_positive() => INF_POS,
            Flavor::NaN(err) => Self::nan(*err),
            Flavor::Inf(_) => NAN,
        }
    }

    /// Word-precision implementation of [`Self::gammainc_upper`].
    fn gammainc_upper_word(&self, x: &Self, p: usize, rm: RoundingMode, cc: &mut Consts) -> Self {
        match (&self.inner, &x.inner) {
            (Flavor::Value(s), Flavor::Value(xv)) => {
                Self::result_to_ext(s.gammainc_upper(xv, p, rm, cc), xv.is_zero(), true)
            }
            (Flavor::Value(_), Flavor::Inf(sx)) => {
                if sx.is_positive() {
                    Self::new_body(p)
                } else {
                    NAN
                }
            }
            (Flavor::NaN(err), _) | (_, Flavor::NaN(err)) => Self::nan(*err),
            (Flavor::Inf(_), _) => NAN,
        }
    }
    gen_wrapper_ovf_rm_cc!(
        "Exponential integral `Ei(self)` (principal value for `self < 0`). `0` is a pole.

# Precision

- Algorithm: power series for moderate `|x|`; factorial asymptotic when `|x|` is large (`exponent() > 6` and `|x| ≳ 0.7 p`).
- Bound: Ziv correct-rounding (`MAX_PREC_RETRY`).
- MPFR oracle: yes, `mpfr_eint` under `mpfr-tests`.
Accuracy: correctly-rounded",
        ei,
        ei_body,
        Self,
        { INF_POS },
        { Self::new_body(p) },
        p,
        usize
    );
    /// Sine integral `Si(self)`. `+∞ → π/2`, `−∞ → −π/2`.
    ///
    /// # Precision
    ///
    /// - Algorithm: series, or auxiliary `f,g` asymptotic on the same cut as `Ei`.
    /// - Bound: Ziv correct-rounding (`MAX_PREC_RETRY`).
    /// - MPFR oracle: no (`Si` odd, `Si(0)=0`, `Si(+∞)=π/2`).
    ///
    /// Accuracy: correctly-rounded
    pub fn si(&self, p: usize, rm: RoundingMode, cc: &mut Consts) -> Self {
        if !crate::defs::precision_in_range(p) {
            return crate::defs::Refuse::refused();
        }
        self.si_body(p, rm, cc)
    }

    /// Body of [`Self::si`]: the same computation without the ceiling check, for the kernels at
    /// working widths up to `MAX_INTERNAL_WORKING_WIDTH`.
    pub(crate) fn si_body(&self, p: usize, rm: RoundingMode, cc: &mut Consts) -> Self {
        let this = self.exact_copy_ext();
        Self::round_exact(self.inexact_accumulated(), p, rm, |q, r| {
            this.si_word(q, r, cc)
        })
    }

    /// Word-precision implementation of [`Self::si`].
    fn si_word(&self, p: usize, rm: RoundingMode, cc: &mut Consts) -> Self {
        match &self.inner {
            Flavor::Value(v) => Self::result_to_ext(v.si(p, rm, cc), v.is_zero(), true),
            Flavor::Inf(s) => Self::result_to_ext(Self::half_pi(*s, p, rm, cc), false, true),
            Flavor::NaN(err) => Self::nan(*err),
        }
    }
    gen_wrapper_arg_rm_cc!(
        "Cosine integral `Ci(self)` for `self > 0`.

# Precision

- Algorithm: series, or auxiliary `f,g` asymptotic (same `|x|` cut as `Ei`). Near-zero is a pole.
- Bound: Ziv correct-rounding (`MAX_PREC_RETRY`).
- MPFR oracle: no (identity / series golds; GNU MPFR has no `Si`/`Ci`).
Accuracy: correctly-rounded",
        ci,
        ci_body,
        Self,
        { Self::new_body(p) },
        { NAN },
        p,
        usize
    );
    gen_wrapper_arg_rm_cc!(
        "Logarithmic integral `li(self) = Ei(ln self)` for `self > 0`, `self ≠ 1`.

# Precision

- Algorithm: `Ei(ln self)` at extra working precision (inherits `Ei` series / asymptotic).
- Bound: Ziv correct-rounding (`MAX_PREC_RETRY`).
- MPFR oracle: no (`li(e)=Ei(1)` identity).
Accuracy: correctly-rounded",
        li,
        li_body,
        Self,
        { INF_POS },
        { NAN },
        p,
        usize
    );
    /// Fresnel sine integral `S(self)`. `±∞ → ±1/2`.
    ///
    /// # Precision
    ///
    /// - Algorithm: series, or auxiliary `f,g` when `|x|.exponent() ≥ 8` (or `3 x² > p`).
    /// - Bound: Ziv correct-rounding (`MAX_PREC_RETRY`).
    /// - MPFR oracle: no (`S` odd, `S(0)=0`, `S(+∞)=1/2`).
    ///
    /// Accuracy: correctly-rounded
    pub fn fresnel_s(&self, p: usize, rm: RoundingMode, cc: &mut Consts) -> Self {
        if !crate::defs::precision_in_range(p) {
            return crate::defs::Refuse::refused();
        }
        self.fresnel_s_body(p, rm, cc)
    }

    /// Body of [`Self::fresnel_s`]: the same computation without the ceiling check, for the kernels at
    /// working widths up to `MAX_INTERNAL_WORKING_WIDTH`.
    pub(crate) fn fresnel_s_body(&self, p: usize, rm: RoundingMode, cc: &mut Consts) -> Self {
        let this = self.exact_copy_ext();
        Self::round_exact(self.inexact_accumulated(), p, rm, |q, r| {
            this.fresnel_s_word(q, r, cc)
        })
    }

    /// Word-precision implementation of [`Self::fresnel_s`].
    fn fresnel_s_word(&self, p: usize, rm: RoundingMode, cc: &mut Consts) -> Self {
        self.fresnel_sc_ext(true, p, rm, cc)
    }

    /// Fresnel cosine integral `C(self)`. `±∞ → ±1/2`.
    ///
    /// # Precision
    ///
    /// - Algorithm: same series / auxiliary `f,g` split as [`Self::fresnel_s`].
    /// - Bound: Ziv correct-rounding (`MAX_PREC_RETRY`).
    /// - MPFR oracle: no (same identities as [`Self::fresnel_s`]).
    ///
    /// Accuracy: correctly-rounded
    pub fn fresnel_c(&self, p: usize, rm: RoundingMode, cc: &mut Consts) -> Self {
        if !crate::defs::precision_in_range(p) {
            return crate::defs::Refuse::refused();
        }
        self.fresnel_c_body(p, rm, cc)
    }

    /// Body of [`Self::fresnel_c`]: the same computation without the ceiling check, for the kernels at
    /// working widths up to `MAX_INTERNAL_WORKING_WIDTH`.
    pub(crate) fn fresnel_c_body(&self, p: usize, rm: RoundingMode, cc: &mut Consts) -> Self {
        let this = self.exact_copy_ext();
        Self::round_exact(self.inexact_accumulated(), p, rm, |q, r| {
            this.fresnel_c_word(q, r, cc)
        })
    }

    /// Word-precision implementation of [`Self::fresnel_c`].
    fn fresnel_c_word(&self, p: usize, rm: RoundingMode, cc: &mut Consts) -> Self {
        self.fresnel_sc_ext(false, p, rm, cc)
    }

    fn fresnel_sc_ext(&self, sine: bool, p: usize, rm: RoundingMode, cc: &mut Consts) -> Self {
        match &self.inner {
            Flavor::Value(v) => {
                let inner = if sine { v.fresnel_s(p, rm, cc) } else { v.fresnel_c(p, rm, cc) };
                Self::result_to_ext(inner, v.is_zero(), true)
            }
            Flavor::Inf(s) => {
                let mut half = ExactNum::from_u8_body(1, p);
                half.set_exponent(0);
                half.set_sign(*s);
                half
            }
            Flavor::NaN(err) => Self::nan(*err),
        }
    }

    /// Airy \(\mathrm{Ai}(\mathrm{self})\). \(+\infty\to 0\); \(-\infty\) has no limit → NaN.
    ///
    /// # Precision
    ///
    /// - Algorithm: power series for `|x| < AIRY_SERIES_THRESHOLD` (`8`); asymptotic otherwise.
    /// - Bound: Ziv correct-rounding (`MAX_PREC_RETRY`).
    /// - MPFR oracle: yes, `mpfr_ai` under `mpfr-tests`.
    ///
    /// Accuracy: correctly-rounded
    pub fn ai(&self, p: usize, rm: RoundingMode, cc: &mut Consts) -> Self {
        if !crate::defs::precision_in_range(p) {
            return crate::defs::Refuse::refused();
        }
        self.ai_body(p, rm, cc)
    }

    /// Body of [`Self::ai`]: the same computation without the ceiling check, for the kernels at
    /// working widths up to `MAX_INTERNAL_WORKING_WIDTH`.
    pub(crate) fn ai_body(&self, p: usize, rm: RoundingMode, cc: &mut Consts) -> Self {
        let this = self.exact_copy_ext();
        Self::round_exact(self.inexact_accumulated(), p, rm, |q, r| {
            this.ai_word(q, r, cc)
        })
    }

    /// Word-precision implementation of [`Self::ai`].
    fn ai_word(&self, p: usize, rm: RoundingMode, cc: &mut Consts) -> Self {
        match &self.inner {
            Flavor::Value(v) => Self::result_to_ext(v.ai(p, rm, cc), v.is_zero(), true),
            Flavor::Inf(s) => {
                if s.is_positive() {
                    Self::new_body(p)
                } else {
                    NAN
                }
            }
            Flavor::NaN(err) => Self::nan(*err),
        }
    }

    /// Airy \(\mathrm{Bi}(\mathrm{self})\). \(+\infty\to+\infty\); \(-\infty\) has no limit → NaN.
    ///
    /// # Precision
    ///
    /// - Algorithm: same `AIRY_SERIES_THRESHOLD = 8` split as [`Self::ai`].
    /// - Bound: Ziv correct-rounding (`MAX_PREC_RETRY`).
    /// - MPFR oracle: no (`Ai Bi' − Ai' Bi = 1/π`; GNU MPFR has no `Bi`).
    ///
    /// Accuracy: correctly-rounded
    pub fn bi(&self, p: usize, rm: RoundingMode, cc: &mut Consts) -> Self {
        if !crate::defs::precision_in_range(p) {
            return crate::defs::Refuse::refused();
        }
        self.bi_body(p, rm, cc)
    }

    /// Body of [`Self::bi`]: the same computation without the ceiling check, for the kernels at
    /// working widths up to `MAX_INTERNAL_WORKING_WIDTH`.
    pub(crate) fn bi_body(&self, p: usize, rm: RoundingMode, cc: &mut Consts) -> Self {
        let this = self.exact_copy_ext();
        Self::round_exact(self.inexact_accumulated(), p, rm, |q, r| {
            this.bi_word(q, r, cc)
        })
    }

    /// Word-precision implementation of [`Self::bi`].
    fn bi_word(&self, p: usize, rm: RoundingMode, cc: &mut Consts) -> Self {
        match &self.inner {
            Flavor::Value(v) => Self::result_to_ext_rm(v.bi(p, rm, cc), v.is_zero(), true, p, rm),
            Flavor::Inf(s) => {
                if s.is_positive() {
                    INF_POS
                } else {
                    NAN
                }
            }
            Flavor::NaN(err) => Self::nan(*err),
        }
    }

    /// \(\mathrm{Ai}'(\mathrm{self})\). \(+\infty\to 0\); \(-\infty\) → NaN.
    ///
    /// # Precision
    ///
    /// - Algorithm: differentiated series / asymptotic; `AIRY_SERIES_THRESHOLD = 8`.
    /// - Bound: Ziv correct-rounding (`MAX_PREC_RETRY`).
    /// - MPFR oracle: no.
    ///
    /// Accuracy: correctly-rounded
    pub fn ai_prime(&self, p: usize, rm: RoundingMode, cc: &mut Consts) -> Self {
        if !crate::defs::precision_in_range(p) {
            return crate::defs::Refuse::refused();
        }
        self.ai_prime_body(p, rm, cc)
    }

    /// Body of [`Self::ai_prime`]: the same computation without the ceiling check, for the kernels at
    /// working widths up to `MAX_INTERNAL_WORKING_WIDTH`.
    pub(crate) fn ai_prime_body(&self, p: usize, rm: RoundingMode, cc: &mut Consts) -> Self {
        let this = self.exact_copy_ext();
        Self::round_exact(self.inexact_accumulated(), p, rm, |q, r| {
            this.ai_prime_word(q, r, cc)
        })
    }

    /// Word-precision implementation of [`Self::ai_prime`].
    fn ai_prime_word(&self, p: usize, rm: RoundingMode, cc: &mut Consts) -> Self {
        match &self.inner {
            Flavor::Value(v) => Self::result_to_ext(v.ai_prime(p, rm, cc), v.is_zero(), true),
            Flavor::Inf(s) => {
                if s.is_positive() {
                    Self::new_body(p)
                } else {
                    NAN
                }
            }
            Flavor::NaN(err) => Self::nan(*err),
        }
    }

    /// \(\mathrm{Bi}'(\mathrm{self})\). \(+\infty\to+\infty\); \(-\infty\) → NaN.
    ///
    /// # Precision
    ///
    /// - Algorithm: differentiated series / asymptotic; `AIRY_SERIES_THRESHOLD = 8`.
    /// - Bound: Ziv correct-rounding (`MAX_PREC_RETRY`).
    /// - MPFR oracle: no.
    ///
    /// Accuracy: correctly-rounded
    pub fn bi_prime(&self, p: usize, rm: RoundingMode, cc: &mut Consts) -> Self {
        if !crate::defs::precision_in_range(p) {
            return crate::defs::Refuse::refused();
        }
        self.bi_prime_body(p, rm, cc)
    }

    /// Body of [`Self::bi_prime`]: the same computation without the ceiling check, for the kernels at
    /// working widths up to `MAX_INTERNAL_WORKING_WIDTH`.
    pub(crate) fn bi_prime_body(&self, p: usize, rm: RoundingMode, cc: &mut Consts) -> Self {
        let this = self.exact_copy_ext();
        Self::round_exact(self.inexact_accumulated(), p, rm, |q, r| {
            this.bi_prime_word(q, r, cc)
        })
    }

    /// Word-precision implementation of [`Self::bi_prime`].
    fn bi_prime_word(&self, p: usize, rm: RoundingMode, cc: &mut Consts) -> Self {
        match &self.inner {
            Flavor::Value(v) => {
                Self::result_to_ext_rm(v.bi_prime(p, rm, cc), v.is_zero(), true, p, rm)
            }
            Flavor::Inf(s) => {
                if s.is_positive() {
                    INF_POS
                } else {
                    NAN
                }
            }
            Flavor::NaN(err) => Self::nan(*err),
        }
    }

    /// Bessel function of the first kind `J_n(self)` for integer order `n`.
    ///
    /// # Precision
    ///
    /// - Algorithm: power series (every `n`; guard bits cover its `e^{|x|}` cancellation);
    ///   Hankel expansion (DLMF 10.17, stopped at its smallest term) when
    ///   `|x| ≥ max(16, 0.35(p+112))` and `|n|² < 2|x|`.
    ///   `J_n(-x)=(-1)^n J_n(x)`.
    /// - Bound: Ziv correct-rounding (`MAX_PREC_RETRY`). 1 ULP vs MPFR `jn` for `n = 0,1,2`.
    /// - MPFR oracle: yes, `n = 0,1,2` under `mpfr-tests`.
    ///
    /// Accuracy: correctly-rounded
    pub fn bessel_j(&self, n: usize, p: usize, rm: RoundingMode, cc: &mut Consts) -> Self {
        if !crate::defs::precision_in_range(p) {
            return crate::defs::Refuse::refused();
        }
        self.bessel_j_body(n, p, rm, cc)
    }

    /// Body of [`Self::bessel_j`]: the same computation without the ceiling check, for the kernels at
    /// working widths up to `MAX_INTERNAL_WORKING_WIDTH`.
    pub(crate) fn bessel_j_body(
        &self,
        n: usize,
        p: usize,
        rm: RoundingMode,
        cc: &mut Consts,
    ) -> Self {
        let this = self.exact_copy_ext();
        Self::round_exact(self.inexact_accumulated(), p, rm, |q, r| {
            this.bessel_j_word(n, q, r, cc)
        })
    }

    /// Word-precision implementation of [`Self::bessel_j`].
    fn bessel_j_word(&self, n: usize, p: usize, rm: RoundingMode, cc: &mut Consts) -> Self {
        match &self.inner {
            Flavor::Value(v) => Self::result_to_ext(v.bessel_j(n, p, rm, cc), v.is_zero(), true),
            Flavor::Inf(_) => NAN,
            Flavor::NaN(err) => Self::nan(*err),
        }
    }

    fn bessel_nu_ext(
        &self,
        nu: &Self,
        p: usize,
        rm: RoundingMode,
        cc: &mut Consts,
        f: fn(
            &ExactNumNumber,
            &ExactNumNumber,
            usize,
            RoundingMode,
            &mut Consts,
        ) -> Result<ExactNumNumber, Error>,
    ) -> Self {
        match (&self.inner, &nu.inner) {
            (Flavor::Value(x), Flavor::Value(n)) => {
                Self::result_to_ext(f(x, n, p, rm, cc), x.is_zero(), true)
            }
            (Flavor::NaN(err), _) | (_, Flavor::NaN(err)) => Self::nan(*err),
            _ => NAN,
        }
    }

    /// \(J_ν(\mathrm{self})\) for real order `nu`. Negative `self` only for integer `ν`.
    ///
    /// # Precision
    ///
    /// - Algorithm: series in `x`; integer `ν` delegates to [`Self::bessel_j`];
    ///   Hankel expansion (same switch as [`Self::bessel_j`]) for large `|x|`.
    /// - Zero: `x = ±0` is decided before any series: 1 at `ν = 0`, a signed zero for
    ///   integer `ν` and non-integer `ν > 0`, and a signed infinity (sign of \(Γ(ν+1)\))
    ///   for non-integer `ν < 0` (C99 7.12.1 pole).
    /// - Bound: Ziv correct-rounding (`MAX_PREC_RETRY`).
    /// - MPFR oracle: no (identity golds).
    ///
    /// Accuracy: correctly-rounded
    pub fn bessel_j_nu(&self, nu: &Self, p: usize, rm: RoundingMode, cc: &mut Consts) -> Self {
        if !crate::defs::precision_in_range(p) {
            return crate::defs::Refuse::refused();
        }
        self.bessel_j_nu_body(nu, p, rm, cc)
    }

    /// Body of [`Self::bessel_j_nu`]: the same computation without the ceiling check, for the kernels at
    /// working widths up to `MAX_INTERNAL_WORKING_WIDTH`.
    pub(crate) fn bessel_j_nu_body(
        &self,
        nu: &Self,
        p: usize,
        rm: RoundingMode,
        cc: &mut Consts,
    ) -> Self {
        let this = self.exact_narrow();
        let nu_c = nu.exact_narrow();
        Self::round_exact(
            self.inexact_accumulated() || nu.inexact_accumulated(),
            p,
            rm,
            |q, r| this.bessel_j_nu_word(&nu_c, q, r, cc),
        )
    }

    /// Word-precision implementation of [`Self::bessel_j_nu`].
    fn bessel_j_nu_word(&self, nu: &Self, p: usize, rm: RoundingMode, cc: &mut Consts) -> Self {
        self.bessel_nu_ext(nu, p, rm, cc, ExactNumNumber::bessel_j_nu)
    }

    /// \(Y_ν(\mathrm{self})\) for `self > 0`.
    ///
    /// # Precision
    ///
    /// - Algorithm: Wronskian / series from \(J_ν\); Hankel expansion (DLMF 10.17)
    ///   for large `x` (same switch as [`Self::bessel_j`]). Cut on \((-\infty, 0]\).
    /// - Bound: Ziv correct-rounding (`MAX_PREC_RETRY`).
    /// - MPFR oracle: yes, `mpfr_yn` for `n = 0,1` under `mpfr-tests`.
    ///
    /// Accuracy: correctly-rounded
    pub fn bessel_y(&self, nu: &Self, p: usize, rm: RoundingMode, cc: &mut Consts) -> Self {
        if !crate::defs::precision_in_range(p) {
            return crate::defs::Refuse::refused();
        }
        self.bessel_y_body(nu, p, rm, cc)
    }

    /// Body of [`Self::bessel_y`]: the same computation without the ceiling check, for the kernels at
    /// working widths up to `MAX_INTERNAL_WORKING_WIDTH`.
    pub(crate) fn bessel_y_body(
        &self,
        nu: &Self,
        p: usize,
        rm: RoundingMode,
        cc: &mut Consts,
    ) -> Self {
        let this = self.exact_narrow();
        let nu_c = nu.exact_narrow();
        Self::round_exact(
            self.inexact_accumulated() || nu.inexact_accumulated(),
            p,
            rm,
            |q, r| this.bessel_y_word(&nu_c, q, r, cc),
        )
    }

    /// Word-precision implementation of [`Self::bessel_y`].
    fn bessel_y_word(&self, nu: &Self, p: usize, rm: RoundingMode, cc: &mut Consts) -> Self {
        self.bessel_nu_ext(nu, p, rm, cc, ExactNumNumber::bessel_y)
    }

    /// \(I_ν(\mathrm{self})\).
    ///
    /// # Precision
    ///
    /// - Algorithm: series; \(I_ν(z) = i^{-ν} J_ν(iz)\) for the complex path.
    /// - Zero: `x = ±0` is decided before any series: 1 at `ν = 0`, a signed zero for
    ///   integer `ν` (\(I_{-n} = I_n\)) and non-integer `ν > 0`, and a signed infinity (sign of \(Γ(ν+1)\))
    ///   for non-integer `ν < 0` (C99 7.12.1 pole).
    /// - Bound: Ziv correct-rounding (`MAX_PREC_RETRY`).
    /// - MPFR oracle: no.
    ///
    /// Accuracy: correctly-rounded
    pub fn bessel_i(&self, nu: &Self, p: usize, rm: RoundingMode, cc: &mut Consts) -> Self {
        if !crate::defs::precision_in_range(p) {
            return crate::defs::Refuse::refused();
        }
        self.bessel_i_body(nu, p, rm, cc)
    }

    /// Body of [`Self::bessel_i`]: the same computation without the ceiling check, for the kernels at
    /// working widths up to `MAX_INTERNAL_WORKING_WIDTH`.
    pub(crate) fn bessel_i_body(
        &self,
        nu: &Self,
        p: usize,
        rm: RoundingMode,
        cc: &mut Consts,
    ) -> Self {
        let this = self.exact_copy_ext();
        let nu_c = nu.exact_copy_ext();
        Self::round_exact(
            self.inexact_accumulated() || nu.inexact_accumulated(),
            p,
            rm,
            |q, r| this.bessel_i_word(&nu_c, q, r, cc),
        )
    }

    /// Word-precision implementation of [`Self::bessel_i`].
    fn bessel_i_word(&self, nu: &Self, p: usize, rm: RoundingMode, cc: &mut Consts) -> Self {
        self.bessel_nu_ext(nu, p, rm, cc, ExactNumNumber::bessel_i)
    }

    /// \(K_ν(\mathrm{self})\) for `self > 0`. \(K_{-ν}=K_ν\).
    ///
    /// # Precision
    ///
    /// - Algorithm: series / Temme; large-`|x|` asymptotic `k_asymptotic`.
    /// - Zero: `K_ν(±0) = +∞` (C99 7.12.1 pole, as `Y_ν(0)`).
    /// - Bound: Ziv correct-rounding (`MAX_PREC_RETRY`).
    /// - MPFR oracle: no.
    ///
    /// Accuracy: correctly-rounded
    pub fn bessel_k(&self, nu: &Self, p: usize, rm: RoundingMode, cc: &mut Consts) -> Self {
        if !crate::defs::precision_in_range(p) {
            return crate::defs::Refuse::refused();
        }
        self.bessel_k_body(nu, p, rm, cc)
    }

    /// Body of [`Self::bessel_k`]: the same computation without the ceiling check, for the kernels at
    /// working widths up to `MAX_INTERNAL_WORKING_WIDTH`.
    pub(crate) fn bessel_k_body(
        &self,
        nu: &Self,
        p: usize,
        rm: RoundingMode,
        cc: &mut Consts,
    ) -> Self {
        let this = self.exact_copy_ext();
        let nu_c = nu.exact_copy_ext();
        Self::round_exact(
            self.inexact_accumulated() || nu.inexact_accumulated(),
            p,
            rm,
            |q, r| this.bessel_k_word(&nu_c, q, r, cc),
        )
    }

    /// Word-precision implementation of [`Self::bessel_k`].
    fn bessel_k_word(&self, nu: &Self, p: usize, rm: RoundingMode, cc: &mut Consts) -> Self {
        self.bessel_nu_ext(nu, p, rm, cc, ExactNumNumber::bessel_k)
    }
    gen_wrapper_arg_rm_cc!(
        "Complete elliptic `K(self)`. Parameter `m = k²`. `m = 1` is `+∞`; `m > 1` is `NaN(InvalidArgument)` (the real function is not defined there; use the complex `elliptic_k`).

# Precision

- Algorithm: Carlson `R_F` duplication; duplication until the series remainder bound.
- Bound: Ziv correct-rounding (`MAX_PREC_RETRY`).
- MPFR oracle: no (identity golds; GNU MPFR has no Carlson `K`).
Accuracy: correctly-rounded",
        elliptic_k,
        elliptic_k_body,
        Self,
        { NAN },
        { NAN },
        p,
        usize
    );
    gen_wrapper_arg_rm_cc!(
        "Complete elliptic `E(self)` for `self ≤ 1`. `E(1) = 1`.

# Precision

- Algorithm: Carlson `R_F` / `R_D`; duplication until the series remainder bound.
- Bound: Ziv correct-rounding (`MAX_PREC_RETRY`).
- MPFR oracle: no.
Accuracy: correctly-rounded",
        elliptic_e_complete,
        elliptic_e_complete_body,
        Self,
        { NAN },
        { NAN },
        p,
        usize
    );
    /// Incomplete elliptic integral of the first kind, `F(φ|m)`, with
    /// `self = sin φ` and `m = k²`.
    ///
    /// `self` is the sine of the amplitude, not the amplitude `φ`. An angle is
    /// not accepted in this argument: `|self| > 1` is `NaN(InvalidArgument)`,
    /// so a value past `π/2` (for example `2`) cannot be passed here.
    /// `elliptic_f(sin φ, m)` is `F(φ|m)` for `φ` in `[-π/2, π/2]`, and the
    /// function is odd in `self`. `elliptic_f(sin θ, m)` for `θ` outside that
    /// range is `F(arcsin(sin θ)|m)`, which is not `F(θ|m)`.
    /// `m` is the parameter `k²`, not the elliptic modulus `k`.
    /// `F(±1 | 1) = ±∞` (the logarithmic singularity; consistent with `elliptic_k(1) = +∞`).
    /// The amplitude `φ` itself belongs to [`Self::elliptic_f_phi`], not here.
    ///
    /// # Precision
    ///
    /// - Algorithm: Carlson `R_F`; duplication until the series remainder bound.
    /// - Bound: Ziv correct-rounding (`MAX_PREC_RETRY`).
    /// - MPFR oracle: no.
    ///
    /// Accuracy: correctly-rounded
    pub fn elliptic_f(&self, m: &Self, p: usize, rm: RoundingMode, cc: &mut Consts) -> Self {
        if !crate::defs::precision_in_range(p) {
            return crate::defs::Refuse::refused();
        }
        self.elliptic_f_body(m, p, rm, cc)
    }

    /// Body of [`Self::elliptic_f`]: the same computation without the ceiling check, for the kernels at
    /// working widths up to `MAX_INTERNAL_WORKING_WIDTH`.
    pub(crate) fn elliptic_f_body(
        &self,
        m: &Self,
        p: usize,
        rm: RoundingMode,
        cc: &mut Consts,
    ) -> Self {
        let this = self.exact_copy_ext();
        let m_c = m.exact_copy_ext();
        Self::round_exact(
            self.inexact_accumulated() || m.inexact_accumulated(),
            p,
            rm,
            |q, r| this.elliptic_f_word(&m_c, q, r, cc),
        )
    }

    /// Word-precision implementation of [`Self::elliptic_f`].
    fn elliptic_f_word(&self, m: &Self, p: usize, rm: RoundingMode, cc: &mut Consts) -> Self {
        match (&self.inner, &m.inner) {
            (Flavor::Value(x), Flavor::Value(mv)) => {
                if let Ok(one) = ExactNumNumber::from_word(1, WORD_BIT_SIZE) {
                    if mv.cmp(&one) == 0 && x.abs_cmp(&one) == 0 {
                        return if x.is_negative() { INF_NEG } else { INF_POS };
                    }
                }
                Self::result_to_ext(x.elliptic_f(mv, p, rm, cc), x.is_zero(), true)
            }
            (Flavor::NaN(err), _) | (_, Flavor::NaN(err)) => Self::nan(*err),
            _ => NAN,
        }
    }
    /// Incomplete elliptic integral of the second kind, `E(φ|m)`, with
    /// `self = sin φ` and `m = k²`.
    ///
    /// Same argument convention as [`Self::elliptic_f`]: `self` is `sin φ`,
    /// not the amplitude `φ`, and `|self| > 1` is `NaN(InvalidArgument)`.
    /// `m` is the parameter `k²`, not the modulus `k`. The function is odd in
    /// `self`. The amplitude `φ` itself belongs to [`Self::elliptic_e_phi`],
    /// not here.
    ///
    /// # Precision
    ///
    /// - Algorithm: Carlson `R_F` / `R_D`; duplication until the series remainder bound.
    /// - Bound: Ziv correct-rounding (`MAX_PREC_RETRY`).
    /// - MPFR oracle: no.
    ///
    /// Accuracy: correctly-rounded
    pub fn elliptic_e(&self, m: &Self, p: usize, rm: RoundingMode, cc: &mut Consts) -> Self {
        if !crate::defs::precision_in_range(p) {
            return crate::defs::Refuse::refused();
        }
        self.elliptic_e_body(m, p, rm, cc)
    }

    /// Body of [`Self::elliptic_e`]: the same computation without the ceiling check, for the kernels at
    /// working widths up to `MAX_INTERNAL_WORKING_WIDTH`.
    pub(crate) fn elliptic_e_body(
        &self,
        m: &Self,
        p: usize,
        rm: RoundingMode,
        cc: &mut Consts,
    ) -> Self {
        let this = self.exact_copy_ext();
        let m_c = m.exact_copy_ext();
        Self::round_exact(
            self.inexact_accumulated() || m.inexact_accumulated(),
            p,
            rm,
            |q, r| this.elliptic_e_word(&m_c, q, r, cc),
        )
    }

    /// Word-precision implementation of [`Self::elliptic_e`].
    fn elliptic_e_word(&self, m: &Self, p: usize, rm: RoundingMode, cc: &mut Consts) -> Self {
        match (&self.inner, &m.inner) {
            (Flavor::Value(x), Flavor::Value(mv)) => {
                Self::result_to_ext(x.elliptic_e(mv, p, rm, cc), x.is_zero(), true)
            }
            (Flavor::NaN(err), _) | (_, Flavor::NaN(err)) => Self::nan(*err),
            _ => NAN,
        }
    }
    /// Complete `Π(self, m)` for `self < 1`, `m < 1`.
    ///
    /// # Precision
    ///
    /// - Algorithm: Carlson `R_J`; duplication until the series remainder bound.
    /// - Bound: Ziv correct-rounding (`MAX_PREC_RETRY`).
    /// - MPFR oracle: no.
    ///
    /// Accuracy: correctly-rounded
    pub fn elliptic_pi_complete(
        &self,
        m: &Self,
        p: usize,
        rm: RoundingMode,
        cc: &mut Consts,
    ) -> Self {
        if !crate::defs::precision_in_range(p) {
            return crate::defs::Refuse::refused();
        }
        self.elliptic_pi_complete_body(m, p, rm, cc)
    }

    /// Body of [`Self::elliptic_pi_complete`]: the same computation without the ceiling check, for the kernels at
    /// working widths up to `MAX_INTERNAL_WORKING_WIDTH`.
    pub(crate) fn elliptic_pi_complete_body(
        &self,
        m: &Self,
        p: usize,
        rm: RoundingMode,
        cc: &mut Consts,
    ) -> Self {
        let this = self.exact_copy_ext();
        let m_c = m.exact_copy_ext();
        Self::round_exact(
            self.inexact_accumulated() || m.inexact_accumulated(),
            p,
            rm,
            |q, r| this.elliptic_pi_complete_word(&m_c, q, r, cc),
        )
    }

    /// Word-precision implementation of [`Self::elliptic_pi_complete`].
    fn elliptic_pi_complete_word(
        &self,
        m: &Self,
        p: usize,
        rm: RoundingMode,
        cc: &mut Consts,
    ) -> Self {
        match (&self.inner, &m.inner) {
            (Flavor::Value(n), Flavor::Value(mv)) => {
                Self::result_to_ext(n.elliptic_pi_complete(mv, p, rm, cc), false, true)
            }
            (Flavor::NaN(err), _) | (_, Flavor::NaN(err)) => Self::nan(*err),
            _ => NAN,
        }
    }
    /// Incomplete elliptic integral of the third kind, `Π(n; φ|m)`, with
    /// `self = n`, `x = sin φ`, and `m = k²`.
    ///
    /// `x` is the sine of the amplitude, not the amplitude `φ`, same as
    /// [`Self::elliptic_f`]. `|x| > 1` is `NaN(InvalidArgument)`. `m` is the
    /// parameter `k²`, not the modulus `k`. `self` is the characteristic `n`,
    /// not an angle. The amplitude `φ` itself belongs to
    /// [`Self::elliptic_pi_phi`], not here.
    ///
    /// # Precision
    ///
    /// - Algorithm: Carlson `R_J`; duplication until the series remainder bound.
    /// - Bound: Ziv correct-rounding (`MAX_PREC_RETRY`).
    /// - MPFR oracle: no.
    ///
    /// Accuracy: correctly-rounded
    pub fn elliptic_pi(
        &self,
        x: &Self,
        m: &Self,
        p: usize,
        rm: RoundingMode,
        cc: &mut Consts,
    ) -> Self {
        if !crate::defs::precision_in_range(p) {
            return crate::defs::Refuse::refused();
        }
        self.elliptic_pi_body(x, m, p, rm, cc)
    }

    /// Body of [`Self::elliptic_pi`]: the same computation without the ceiling check, for the kernels at
    /// working widths up to `MAX_INTERNAL_WORKING_WIDTH`.
    pub(crate) fn elliptic_pi_body(
        &self,
        x: &Self,
        m: &Self,
        p: usize,
        rm: RoundingMode,
        cc: &mut Consts,
    ) -> Self {
        let this = self.exact_copy_ext();
        let x_c = x.exact_copy_ext();
        let m_c = m.exact_copy_ext();
        Self::round_exact(
            self.inexact_accumulated() || x.inexact_accumulated() || m.inexact_accumulated(),
            p,
            rm,
            |q, r| this.elliptic_pi_word(&x_c, &m_c, q, r, cc),
        )
    }

    /// Word-precision implementation of [`Self::elliptic_pi`].
    fn elliptic_pi_word(
        &self,
        x: &Self,
        m: &Self,
        p: usize,
        rm: RoundingMode,
        cc: &mut Consts,
    ) -> Self {
        match (&self.inner, &x.inner, &m.inner) {
            (Flavor::Value(n), Flavor::Value(xv), Flavor::Value(mv)) => {
                Self::result_to_ext(n.elliptic_pi(xv, mv, p, rm, cc), xv.is_zero(), true)
            }
            (Flavor::NaN(err), _, _) | (_, Flavor::NaN(err), _) | (_, _, Flavor::NaN(err)) => {
                Self::nan(*err)
            }
            _ => NAN,
        }
    }
    /// Carlson symmetric integral `R_F(self, y, z)`:
    /// \(\frac12\int_0^\infty [(t+x)(t+y)(t+z)]^{-1/2}\,dt\) with `self = x`.
    ///
    /// Domain `x, y, z >= 0` with at most one of them zero (`-0` is zero);
    /// any other argument, or an infinity, is `NaN(InvalidArgument)`. A `NaN`
    /// argument keeps its error tag. `R_F(a, a, a) = 1/sqrt(a)`;
    /// `R_F(0, 1, 1) = pi/2`. This is the same domain as `Ball::carlson_rf`
    /// in the bound layer.
    ///
    /// # Precision
    ///
    /// - Algorithm: Carlson duplication until the series remainder bound,
    ///   after exact homogeneity scaling by a power of four.
    /// - Bound: Ziv correct-rounding (`MAX_PREC_RETRY`).
    /// - MPFR oracle: no (mpmath golds; GNU MPFR has no Carlson `R_F`).
    ///
    /// Accuracy: correctly-rounded
    pub fn carlson_rf(
        &self,
        y: &Self,
        z: &Self,
        p: usize,
        rm: RoundingMode,
        cc: &mut Consts,
    ) -> Self {
        if !crate::defs::precision_in_range(p) {
            return crate::defs::Refuse::refused();
        }
        self.carlson_rf_body(y, z, p, rm, cc)
    }

    /// Body of [`Self::carlson_rf`]: the same computation without the ceiling check, for the kernels at
    /// working widths up to `MAX_INTERNAL_WORKING_WIDTH`.
    pub(crate) fn carlson_rf_body(
        &self,
        y: &Self,
        z: &Self,
        p: usize,
        rm: RoundingMode,
        cc: &mut Consts,
    ) -> Self {
        Self::round_exact(
            self.inexact_accumulated() || y.inexact_accumulated() || z.inexact_accumulated(),
            p,
            rm,
            |q, r| self.carlson_rf_word(y, z, q, r, cc),
        )
    }

    /// Word-precision implementation of [`Self::carlson_rf`].
    fn carlson_rf_word(
        &self,
        y: &Self,
        z: &Self,
        p: usize,
        rm: RoundingMode,
        cc: &mut Consts,
    ) -> Self {
        match (&self.inner, &y.inner, &z.inner) {
            (Flavor::Value(x), Flavor::Value(yv), Flavor::Value(zv)) => {
                Self::result_to_ext_rm(x.carlson_rf(yv, zv, p, rm, cc), false, true, p, rm)
            }
            (Flavor::NaN(err), _, _) | (_, Flavor::NaN(err), _) | (_, _, Flavor::NaN(err)) => {
                Self::nan(*err)
            }
            _ => invalid_op(),
        }
    }

    /// Carlson integral `R_D(self, y, z)` with `self = x` and `z` distinguished:
    /// \(\frac32\int_0^\infty [(t+x)(t+y)]^{-1/2}(t+z)^{-3/2}\,dt\).
    ///
    /// Domain `x, y >= 0`, not both zero, `z > 0` (`-0` is zero); any other
    /// argument, or an infinity, is `NaN(InvalidArgument)`. A `NaN` argument
    /// keeps its error tag. `R_D(a, a, a) = a^(-3/2)`. Same domain as
    /// `Ball::carlson_rd` in the bound layer.
    ///
    /// # Precision
    ///
    /// - Algorithm: Carlson duplication until the series remainder bound,
    ///   after exact homogeneity scaling by a power of four.
    /// - Bound: Ziv correct-rounding (`MAX_PREC_RETRY`).
    /// - MPFR oracle: no (mpmath golds; GNU MPFR has no Carlson `R_D`).
    ///
    /// Accuracy: correctly-rounded
    pub fn carlson_rd(
        &self,
        y: &Self,
        z: &Self,
        p: usize,
        rm: RoundingMode,
        cc: &mut Consts,
    ) -> Self {
        if !crate::defs::precision_in_range(p) {
            return crate::defs::Refuse::refused();
        }
        self.carlson_rd_body(y, z, p, rm, cc)
    }

    /// Body of [`Self::carlson_rd`]: the same computation without the ceiling check, for the kernels at
    /// working widths up to `MAX_INTERNAL_WORKING_WIDTH`.
    pub(crate) fn carlson_rd_body(
        &self,
        y: &Self,
        z: &Self,
        p: usize,
        rm: RoundingMode,
        cc: &mut Consts,
    ) -> Self {
        Self::round_exact(
            self.inexact_accumulated() || y.inexact_accumulated() || z.inexact_accumulated(),
            p,
            rm,
            |q, r| self.carlson_rd_word(y, z, q, r, cc),
        )
    }

    /// Word-precision implementation of [`Self::carlson_rd`].
    fn carlson_rd_word(
        &self,
        y: &Self,
        z: &Self,
        p: usize,
        rm: RoundingMode,
        cc: &mut Consts,
    ) -> Self {
        match (&self.inner, &y.inner, &z.inner) {
            (Flavor::Value(x), Flavor::Value(yv), Flavor::Value(zv)) => {
                Self::result_to_ext_rm(x.carlson_rd(yv, zv, p, rm, cc), false, true, p, rm)
            }
            (Flavor::NaN(err), _, _) | (_, Flavor::NaN(err), _) | (_, _, Flavor::NaN(err)) => {
                Self::nan(*err)
            }
            _ => invalid_op(),
        }
    }

    /// Carlson integral `R_J(self, y, z, pv)` with `self = x`:
    /// \(\frac32\int_0^\infty [(t+x)(t+y)(t+z)]^{-1/2}(t+pv)^{-1}\,dt\).
    ///
    /// Domain `x, y, z >= 0` with at most one of them zero, `pv > 0`
    /// (`-0` is zero); any other argument, or an infinity, is
    /// `NaN(InvalidArgument)`. A `NaN` argument keeps its error tag.
    /// `R_J(a, a, a, a) = a^(-3/2)` and `R_J(x, y, z, z) = R_D(x, y, z)`.
    /// Same domain as `Ball::carlson_rj` in the bound layer.
    ///
    /// # Precision
    ///
    /// - Algorithm: Carlson duplication until the series remainder bound,
    ///   after exact homogeneity scaling by a power of four.
    /// - Bound: Ziv correct-rounding (`MAX_PREC_RETRY`).
    /// - MPFR oracle: no (mpmath golds; GNU MPFR has no Carlson `R_J`).
    ///
    /// Accuracy: correctly-rounded
    pub fn carlson_rj(
        &self,
        y: &Self,
        z: &Self,
        pv: &Self,
        p: usize,
        rm: RoundingMode,
        cc: &mut Consts,
    ) -> Self {
        if !crate::defs::precision_in_range(p) {
            return crate::defs::Refuse::refused();
        }
        self.carlson_rj_body(y, z, pv, p, rm, cc)
    }

    /// Body of [`Self::carlson_rj`]: the same computation without the ceiling check, for the kernels at
    /// working widths up to `MAX_INTERNAL_WORKING_WIDTH`.
    pub(crate) fn carlson_rj_body(
        &self,
        y: &Self,
        z: &Self,
        pv: &Self,
        p: usize,
        rm: RoundingMode,
        cc: &mut Consts,
    ) -> Self {
        Self::round_exact(
            self.inexact_accumulated()
                || y.inexact_accumulated()
                || z.inexact_accumulated()
                || pv.inexact_accumulated(),
            p,
            rm,
            |q, r| self.carlson_rj_word(y, z, pv, q, r, cc),
        )
    }

    /// Word-precision implementation of [`Self::carlson_rj`].
    fn carlson_rj_word(
        &self,
        y: &Self,
        z: &Self,
        pv: &Self,
        p: usize,
        rm: RoundingMode,
        cc: &mut Consts,
    ) -> Self {
        match (&self.inner, &y.inner, &z.inner, &pv.inner) {
            (Flavor::Value(x), Flavor::Value(yv), Flavor::Value(zv), Flavor::Value(pvv)) => {
                Self::result_to_ext_rm(x.carlson_rj(yv, zv, pvv, p, rm, cc), false, true, p, rm)
            }
            (Flavor::NaN(err), _, _, _)
            | (_, Flavor::NaN(err), _, _)
            | (_, _, Flavor::NaN(err), _)
            | (_, _, _, Flavor::NaN(err)) => Self::nan(*err),
            _ => invalid_op(),
        }
    }

    /// Carlson integral `R_C(self, y) = R_F(self, y, y)` with `self = x`.
    ///
    /// Domain `x >= 0`, `y != 0` (`-0` is zero, and is refused as `y`);
    /// `y < 0` is the real principal-value branch
    /// \(R_C(x,y)=\sqrt{x/(x-y)}\,R_C(x-y,-y)\). Any other argument, or an
    /// infinity, is `NaN(InvalidArgument)`. A `NaN` argument keeps its error
    /// tag. `R_C(a, a) = 1/sqrt(a)`, `R_C(0, y) = pi/(2 sqrt(y))` for `y > 0`,
    /// and `R_C(0, y) = 0` for `y < 0`. Same domain as `Ball::carlson_rc`
    /// in the bound layer.
    ///
    /// # Precision
    ///
    /// - Algorithm: elementary `atan` / `atanh` form (DLMF 19.2.18-19) at
    ///   the working width, after exact homogeneity scaling by a power of
    ///   four; the `y < 0` branch by the principal-value identity above.
    /// - Bound: Ziv correct-rounding (`MAX_PREC_RETRY`).
    /// - MPFR oracle: no (mpmath golds; GNU MPFR has no Carlson `R_C`).
    ///
    /// Accuracy: correctly-rounded
    pub fn carlson_rc(&self, y: &Self, p: usize, rm: RoundingMode, cc: &mut Consts) -> Self {
        if !crate::defs::precision_in_range(p) {
            return crate::defs::Refuse::refused();
        }
        self.carlson_rc_body(y, p, rm, cc)
    }

    /// Body of [`Self::carlson_rc`]: the same computation without the ceiling check, for the kernels at
    /// working widths up to `MAX_INTERNAL_WORKING_WIDTH`.
    pub(crate) fn carlson_rc_body(
        &self,
        y: &Self,
        p: usize,
        rm: RoundingMode,
        cc: &mut Consts,
    ) -> Self {
        Self::round_exact(
            self.inexact_accumulated() || y.inexact_accumulated(),
            p,
            rm,
            |q, r| self.carlson_rc_word(y, q, r, cc),
        )
    }

    /// Word-precision implementation of [`Self::carlson_rc`].
    fn carlson_rc_word(&self, y: &Self, p: usize, rm: RoundingMode, cc: &mut Consts) -> Self {
        match (&self.inner, &y.inner) {
            (Flavor::Value(x), Flavor::Value(yv)) => {
                Self::result_to_ext_rm(x.carlson_rc(yv, p, rm, cc), false, true, p, rm)
            }
            (Flavor::NaN(err), _) | (_, Flavor::NaN(err)) => Self::nan(*err),
            _ => invalid_op(),
        }
    }

    /// Incomplete elliptic integral of the first kind, `F(φ|m)`, with
    /// `self = φ` the amplitude and `m = k²`.
    ///
    /// This takes the angle `φ`. [`Self::elliptic_f`] takes `sin φ`, not the
    /// angle. An angle passed to `elliptic_f` is not `F(φ|m)`.
    ///
    /// Any real `φ` is reduced as `φ = r + kπ` with `|r| ≤ π/2`, at a working
    /// precision that grows with the exponent of `φ`, and
    /// `F(φ|m) = F(r|m) + 2k K(m)`. The function is odd in `φ`.
    /// `φ = ±π/2`, when that equality holds at the requested precision, is
    /// `±K(m)`.
    ///
    /// `m > 1` is `NaN(InvalidArgument)` when the integrand is not real on the
    /// path from `0` to `φ` (it reaches `|sin t| > 1/√m`, including every
    /// `|φ| ≥ π/2`). `m = 1` and `|φ| ≥ π/2` is signed infinity, the same
    /// singularity as `F(±1|1)` and `K(1)`. A `NaN` argument keeps its error
    /// tag. An infinity is `NaN(InvalidArgument)`.
    ///
    /// # Precision
    ///
    /// - Algorithm: argument reduction, then Carlson `R_F` and `K(m)`.
    /// - Bound: Ziv correct-rounding (`MAX_PREC_RETRY`).
    /// - MPFR oracle: no.
    ///
    /// Accuracy: correctly-rounded
    pub fn elliptic_f_phi(&self, m: &Self, p: usize, rm: RoundingMode, cc: &mut Consts) -> Self {
        if !crate::defs::precision_in_range(p) {
            return crate::defs::Refuse::refused();
        }
        self.elliptic_f_phi_body(m, p, rm, cc)
    }

    /// Body of [`Self::elliptic_f_phi`]: the same computation without the ceiling check, for the kernels at
    /// working widths up to `MAX_INTERNAL_WORKING_WIDTH`.
    pub(crate) fn elliptic_f_phi_body(
        &self,
        m: &Self,
        p: usize,
        rm: RoundingMode,
        cc: &mut Consts,
    ) -> Self {
        let this = self.exact_copy_ext();
        let m_c = m.exact_copy_ext();
        Self::round_exact(
            self.inexact_accumulated() || m.inexact_accumulated(),
            p,
            rm,
            |q, r| this.elliptic_f_phi_word(&m_c, q, r, cc),
        )
    }

    /// Word-precision [`Self::jacobi_arccn`] (`arcdn` when `dn`) on finite values.
    pub(crate) fn jacobi_arc_cd_word(
        &self,
        m: &Self,
        dn: bool,
        p: usize,
        rm: RoundingMode,
        cc: &mut Consts,
    ) -> Self {
        match (&self.inner, &m.inner) {
            (Flavor::Value(x), Flavor::Value(mv)) => {
                let r = if dn {
                    x.jacobi_arcdn_num(mv, p, rm, cc)
                } else {
                    x.jacobi_arccn_num(mv, p, rm, cc)
                };
                Self::result_to_ext(r, false, true)
            }
            (Flavor::NaN(err), _) | (_, Flavor::NaN(err)) => Self::nan(*err),
            _ => Self::nan(Some(Error::InvalidArgument)),
        }
    }

    /// Word-precision implementation of [`Self::elliptic_f_phi`].
    fn elliptic_f_phi_word(&self, m: &Self, p: usize, rm: RoundingMode, cc: &mut Consts) -> Self {
        match (&self.inner, &m.inner) {
            (Flavor::Value(phi), Flavor::Value(mv)) => {
                Self::result_to_ext(phi.elliptic_f_phi(mv, p, rm, cc), phi.is_zero(), true)
            }
            (Flavor::NaN(err), _) | (_, Flavor::NaN(err)) => Self::nan(*err),
            _ => Self::nan(Some(Error::InvalidArgument)),
        }
    }
    /// Incomplete elliptic integral of the second kind, `E(φ|m)`, with
    /// `self = φ` the amplitude and `m = k²`.
    ///
    /// This takes the angle `φ`. [`Self::elliptic_e`] takes `sin φ`, not the
    /// angle. Reduction and the oddness in `φ` match [`Self::elliptic_f_phi`]:
    /// `E(φ|m) = E(r|m) + 2k E(m)`. `φ = ±π/2` is `±E(m)`.
    ///
    /// `m > 1` is `NaN(InvalidArgument)` when the integrand is not real on the
    /// path. `m = 1` stays real for every real `φ` (`E(φ|1) = ∫|cos|`). A
    /// `NaN` argument keeps its error tag. An infinity is
    /// `NaN(InvalidArgument)`.
    ///
    /// # Precision
    ///
    /// - Algorithm: argument reduction, then Carlson `R_F` / `R_D` and `E(m)`.
    /// - Bound: Ziv correct-rounding (`MAX_PREC_RETRY`).
    /// - MPFR oracle: no.
    ///
    /// Accuracy: correctly-rounded
    pub fn elliptic_e_phi(&self, m: &Self, p: usize, rm: RoundingMode, cc: &mut Consts) -> Self {
        if !crate::defs::precision_in_range(p) {
            return crate::defs::Refuse::refused();
        }
        self.elliptic_e_phi_body(m, p, rm, cc)
    }

    /// Body of [`Self::elliptic_e_phi`]: the same computation without the ceiling check, for the kernels at
    /// working widths up to `MAX_INTERNAL_WORKING_WIDTH`.
    pub(crate) fn elliptic_e_phi_body(
        &self,
        m: &Self,
        p: usize,
        rm: RoundingMode,
        cc: &mut Consts,
    ) -> Self {
        let this = self.exact_copy_ext();
        let m_c = m.exact_copy_ext();
        Self::round_exact(
            self.inexact_accumulated() || m.inexact_accumulated(),
            p,
            rm,
            |q, r| this.elliptic_e_phi_word(&m_c, q, r, cc),
        )
    }

    /// Word-precision implementation of [`Self::elliptic_e_phi`].
    fn elliptic_e_phi_word(&self, m: &Self, p: usize, rm: RoundingMode, cc: &mut Consts) -> Self {
        match (&self.inner, &m.inner) {
            (Flavor::Value(phi), Flavor::Value(mv)) => {
                Self::result_to_ext(phi.elliptic_e_phi(mv, p, rm, cc), phi.is_zero(), true)
            }
            (Flavor::NaN(err), _) | (_, Flavor::NaN(err)) => Self::nan(*err),
            _ => Self::nan(Some(Error::InvalidArgument)),
        }
    }
    /// Incomplete elliptic integral of the third kind, `Π(n; φ|m)`, with
    /// `self = n`, `phi` the amplitude, and `m = k²`.
    ///
    /// `phi` is the angle. [`Self::elliptic_pi`] takes `sin φ` in that slot,
    /// not the angle. `self` is the characteristic `n`, not an angle.
    /// Reduction matches [`Self::elliptic_f_phi`]:
    /// `Π(n; φ|m) = Π(n; r|m) + 2k Π(n|m)`, and the result is odd in `φ`.
    /// `φ = ±π/2` is `±Π(n|m)` when that complete integral is real.
    ///
    /// `n = 1` is `NaN(InvalidArgument)` at the poles where `sin² t = 1`
    /// (`φ = π/2 + kπ`). `n > 1` is the same error once the path reaches
    /// `sin² t = 1/n`. `n < 1` on either side of those poles is the real
    /// value, including negative `n`. `m > 1` is `NaN(InvalidArgument)` when
    /// the integrand is not real. A `NaN` argument keeps its error tag. An
    /// infinity is `NaN(InvalidArgument)`.
    ///
    /// # Precision
    ///
    /// - Algorithm: argument reduction, then Carlson `R_J` and `Π(n|m)`.
    /// - Bound: Ziv correct-rounding (`MAX_PREC_RETRY`).
    /// - MPFR oracle: no.
    ///
    /// Accuracy: correctly-rounded
    pub fn elliptic_pi_phi(
        &self,
        phi: &Self,
        m: &Self,
        p: usize,
        rm: RoundingMode,
        cc: &mut Consts,
    ) -> Self {
        if !crate::defs::precision_in_range(p) {
            return crate::defs::Refuse::refused();
        }
        self.elliptic_pi_phi_body(phi, m, p, rm, cc)
    }

    /// Body of [`Self::elliptic_pi_phi`]: the same computation without the ceiling check, for the kernels at
    /// working widths up to `MAX_INTERNAL_WORKING_WIDTH`.
    pub(crate) fn elliptic_pi_phi_body(
        &self,
        phi: &Self,
        m: &Self,
        p: usize,
        rm: RoundingMode,
        cc: &mut Consts,
    ) -> Self {
        let this = self.exact_copy_ext();
        let phi_c = phi.exact_copy_ext();
        let m_c = m.exact_copy_ext();
        Self::round_exact(
            self.inexact_accumulated() || phi.inexact_accumulated() || m.inexact_accumulated(),
            p,
            rm,
            |q, r| this.elliptic_pi_phi_word(&phi_c, &m_c, q, r, cc),
        )
    }

    /// Word-precision implementation of [`Self::elliptic_pi_phi`].
    fn elliptic_pi_phi_word(
        &self,
        phi: &Self,
        m: &Self,
        p: usize,
        rm: RoundingMode,
        cc: &mut Consts,
    ) -> Self {
        match (&self.inner, &phi.inner, &m.inner) {
            (Flavor::Value(n), Flavor::Value(ph), Flavor::Value(mv)) => {
                Self::result_to_ext(n.elliptic_pi_phi(ph, mv, p, rm, cc), ph.is_zero(), true)
            }
            (Flavor::NaN(err), _, _) | (_, Flavor::NaN(err), _) | (_, _, Flavor::NaN(err)) => {
                Self::nan(*err)
            }
            _ => Self::nan(Some(Error::InvalidArgument)),
        }
    }
    /// Jacobi amplitude `am(self | m)`. Parameter `m = k² ∈ [0, 1]`.
    ///
    /// # Precision
    ///
    /// - Algorithm: AGM / descending Landen until `|c|` is below the working-precision bound. \(m=0\) is trig; \(m=1\) is hyperbolic.
    /// - Bound: Ziv correct-rounding (`MAX_PREC_RETRY`).
    /// - MPFR oracle: no (identity golds; GNU MPFR has no Jacobi `sn`).
    ///
    /// Accuracy: correctly-rounded
    pub fn jacobi_am(&self, m: &Self, p: usize, rm: RoundingMode, cc: &mut Consts) -> Self {
        if !crate::defs::precision_in_range(p) {
            return crate::defs::Refuse::refused();
        }
        self.jacobi_am_body(m, p, rm, cc)
    }

    /// Body of [`Self::jacobi_am`]: the same computation without the ceiling check, for the kernels at
    /// working widths up to `MAX_INTERNAL_WORKING_WIDTH`.
    pub(crate) fn jacobi_am_body(
        &self,
        m: &Self,
        p: usize,
        rm: RoundingMode,
        cc: &mut Consts,
    ) -> Self {
        let this = self.exact_copy_ext();
        let m_c = m.exact_copy_ext();
        Self::round_exact(
            self.inexact_accumulated() || m.inexact_accumulated(),
            p,
            rm,
            |q, r| this.jacobi_am_word(&m_c, q, r, cc),
        )
    }

    /// Word-precision implementation of [`Self::jacobi_am`].
    fn jacobi_am_word(&self, m: &Self, p: usize, rm: RoundingMode, cc: &mut Consts) -> Self {
        match (&self.inner, &m.inner) {
            (Flavor::Value(u), Flavor::Value(mv)) => {
                Self::result_to_ext_rm(u.jacobi_am(mv, p, rm, cc), u.is_zero(), true, p, rm)
            }
            (Flavor::NaN(err), _) | (_, Flavor::NaN(err)) => Self::nan(*err),
            _ => NAN,
        }
    }
    /// `sn(self | m)`. Parameter `m = k² ∈ [0, 1]`.
    /// The inverse on `(-K, K)` is [`Self::elliptic_f`]: `F(sn(u|m)|m) = u`.
    ///
    /// # Precision
    ///
    /// - Algorithm: AGM amplitude until `|c|` is below the working-precision bound.
    /// - Bound: Ziv correct-rounding (`MAX_PREC_RETRY`).
    /// - MPFR oracle: no.
    ///
    /// Accuracy: correctly-rounded
    pub fn jacobi_sn(&self, m: &Self, p: usize, rm: RoundingMode, cc: &mut Consts) -> Self {
        if !crate::defs::precision_in_range(p) {
            return crate::defs::Refuse::refused();
        }
        self.jacobi_sn_body(m, p, rm, cc)
    }

    /// Body of [`Self::jacobi_sn`]: the same computation without the ceiling check, for the kernels at
    /// working widths up to `MAX_INTERNAL_WORKING_WIDTH`.
    pub(crate) fn jacobi_sn_body(
        &self,
        m: &Self,
        p: usize,
        rm: RoundingMode,
        cc: &mut Consts,
    ) -> Self {
        let this = self.exact_copy_ext();
        let m_c = m.exact_copy_ext();
        Self::round_exact(
            self.inexact_accumulated() || m.inexact_accumulated(),
            p,
            rm,
            |q, r| this.jacobi_sn_word(&m_c, q, r, cc),
        )
    }

    /// Word-precision implementation of [`Self::jacobi_sn`].
    fn jacobi_sn_word(&self, m: &Self, p: usize, rm: RoundingMode, cc: &mut Consts) -> Self {
        match (&self.inner, &m.inner) {
            (Flavor::Value(u), Flavor::Value(mv)) => {
                Self::result_to_ext_rm(u.jacobi_sn(mv, p, rm, cc), u.is_zero(), true, p, rm)
            }
            (Flavor::NaN(err), _) | (_, Flavor::NaN(err)) => Self::nan(*err),
            _ => NAN,
        }
    }
    /// `cn(self | m)`. Parameter `m = k² ∈ [0, 1]`.
    ///
    /// # Precision
    ///
    /// - Algorithm: AGM amplitude until `|c|` is below the working-precision bound.
    /// - Bound: Ziv correct-rounding (`MAX_PREC_RETRY`).
    /// - MPFR oracle: no.
    ///
    /// Accuracy: correctly-rounded
    pub fn jacobi_cn(&self, m: &Self, p: usize, rm: RoundingMode, cc: &mut Consts) -> Self {
        if !crate::defs::precision_in_range(p) {
            return crate::defs::Refuse::refused();
        }
        self.jacobi_cn_body(m, p, rm, cc)
    }

    /// Body of [`Self::jacobi_cn`]: the same computation without the ceiling check, for the kernels at
    /// working widths up to `MAX_INTERNAL_WORKING_WIDTH`.
    pub(crate) fn jacobi_cn_body(
        &self,
        m: &Self,
        p: usize,
        rm: RoundingMode,
        cc: &mut Consts,
    ) -> Self {
        let this = self.exact_copy_ext();
        let m_c = m.exact_copy_ext();
        Self::round_exact(
            self.inexact_accumulated() || m.inexact_accumulated(),
            p,
            rm,
            |q, r| this.jacobi_cn_word(&m_c, q, r, cc),
        )
    }

    /// Word-precision implementation of [`Self::jacobi_cn`].
    fn jacobi_cn_word(&self, m: &Self, p: usize, rm: RoundingMode, cc: &mut Consts) -> Self {
        match (&self.inner, &m.inner) {
            (Flavor::Value(u), Flavor::Value(mv)) => {
                Self::result_to_ext_rm(u.jacobi_cn(mv, p, rm, cc), u.is_zero(), true, p, rm)
            }
            (Flavor::NaN(err), _) | (_, Flavor::NaN(err)) => Self::nan(*err),
            _ => NAN,
        }
    }
    /// `dn(self | m)`. Parameter `m = k² ∈ [0, 1]`.
    ///
    /// # Precision
    ///
    /// - Algorithm: AGM amplitude until `|c|` is below the working-precision bound.
    /// - Bound: Ziv correct-rounding (`MAX_PREC_RETRY`).
    /// - MPFR oracle: no.
    ///
    /// Accuracy: correctly-rounded
    pub fn jacobi_dn(&self, m: &Self, p: usize, rm: RoundingMode, cc: &mut Consts) -> Self {
        if !crate::defs::precision_in_range(p) {
            return crate::defs::Refuse::refused();
        }
        self.jacobi_dn_body(m, p, rm, cc)
    }

    /// Body of [`Self::jacobi_dn`]: the same computation without the ceiling check, for the kernels at
    /// working widths up to `MAX_INTERNAL_WORKING_WIDTH`.
    pub(crate) fn jacobi_dn_body(
        &self,
        m: &Self,
        p: usize,
        rm: RoundingMode,
        cc: &mut Consts,
    ) -> Self {
        let this = self.exact_copy_ext();
        let m_c = m.exact_copy_ext();
        Self::round_exact(
            self.inexact_accumulated() || m.inexact_accumulated(),
            p,
            rm,
            |q, r| this.jacobi_dn_word(&m_c, q, r, cc),
        )
    }

    /// Word-precision implementation of [`Self::jacobi_dn`].
    fn jacobi_dn_word(&self, m: &Self, p: usize, rm: RoundingMode, cc: &mut Consts) -> Self {
        match (&self.inner, &m.inner) {
            (Flavor::Value(u), Flavor::Value(mv)) => {
                Self::result_to_ext_rm(u.jacobi_dn(mv, p, rm, cc), false, true, p, rm)
            }
            (Flavor::NaN(err), _) | (_, Flavor::NaN(err)) => Self::nan(*err),
            _ => NAN,
        }
    }
    /// `cd(self | m) = cn / dn`. Parameter `m = k² ∈ [0, 1]`.
    ///
    /// # Precision
    ///
    /// - Algorithm: AGM amplitude until `|c|` is below the working-precision bound.
    /// - Bound: Ziv correct-rounding (`MAX_PREC_RETRY`).
    /// - MPFR oracle: no.
    ///
    /// Accuracy: correctly-rounded
    pub fn jacobi_cd(&self, m: &Self, p: usize, rm: RoundingMode, cc: &mut Consts) -> Self {
        if !crate::defs::precision_in_range(p) {
            return crate::defs::Refuse::refused();
        }
        self.jacobi_cd_body(m, p, rm, cc)
    }

    /// Body of [`Self::jacobi_cd`]: the same computation without the ceiling check, for the kernels at
    /// working widths up to `MAX_INTERNAL_WORKING_WIDTH`.
    pub(crate) fn jacobi_cd_body(
        &self,
        m: &Self,
        p: usize,
        rm: RoundingMode,
        cc: &mut Consts,
    ) -> Self {
        let this = self.exact_copy_ext();
        let m_c = m.exact_copy_ext();
        Self::round_exact(
            self.inexact_accumulated() || m.inexact_accumulated(),
            p,
            rm,
            |q, r| this.jacobi_cd_word(&m_c, q, r, cc),
        )
    }

    /// Word-precision implementation of [`Self::jacobi_cd`].
    fn jacobi_cd_word(&self, m: &Self, p: usize, rm: RoundingMode, cc: &mut Consts) -> Self {
        match (&self.inner, &m.inner) {
            (Flavor::Value(u), Flavor::Value(mv)) => {
                Self::result_to_ext_rm(u.jacobi_cd(mv, p, rm, cc), false, true, p, rm)
            }
            (Flavor::NaN(err), _) | (_, Flavor::NaN(err)) => Self::nan(*err),
            _ => NAN,
        }
    }
    /// `ns(self | m) = 1/sn`.
    ///
    /// # Precision
    ///
    /// - Algorithm: AGM amplitude until `|c|` is below the working-precision bound.
    /// - Bound: Ziv correct-rounding (`MAX_PREC_RETRY`).
    /// - MPFR oracle: no.
    ///
    /// Accuracy: correctly-rounded
    pub fn jacobi_ns(&self, m: &Self, p: usize, rm: RoundingMode, cc: &mut Consts) -> Self {
        if !crate::defs::precision_in_range(p) {
            return crate::defs::Refuse::refused();
        }
        self.jacobi_ns_body(m, p, rm, cc)
    }

    /// Body of [`Self::jacobi_ns`]: the same computation without the ceiling check, for the kernels at
    /// working widths up to `MAX_INTERNAL_WORKING_WIDTH`.
    pub(crate) fn jacobi_ns_body(
        &self,
        m: &Self,
        p: usize,
        rm: RoundingMode,
        cc: &mut Consts,
    ) -> Self {
        let this = self.exact_copy_ext();
        let m_c = m.exact_copy_ext();
        Self::round_exact(
            self.inexact_accumulated() || m.inexact_accumulated(),
            p,
            rm,
            |q, r| this.jacobi_ns_word(&m_c, q, r, cc),
        )
    }

    /// Word-precision implementation of [`Self::jacobi_ns`].
    fn jacobi_ns_word(&self, m: &Self, p: usize, rm: RoundingMode, cc: &mut Consts) -> Self {
        match (&self.inner, &m.inner) {
            (Flavor::Value(u), Flavor::Value(mv)) => {
                Self::result_to_ext_rm(u.jacobi_ns(mv, p, rm, cc), false, !u.is_negative(), p, rm)
            }
            (Flavor::NaN(err), _) | (_, Flavor::NaN(err)) => Self::nan(*err),
            _ => NAN,
        }
    }
    /// `nc(self | m) = 1/cn`.
    ///
    /// # Precision
    ///
    /// - Algorithm: AGM amplitude until `|c|` is below the working-precision bound.
    /// - Bound: Ziv correct-rounding (`MAX_PREC_RETRY`).
    /// - MPFR oracle: no.
    ///
    /// Accuracy: correctly-rounded
    pub fn jacobi_nc(&self, m: &Self, p: usize, rm: RoundingMode, cc: &mut Consts) -> Self {
        if !crate::defs::precision_in_range(p) {
            return crate::defs::Refuse::refused();
        }
        self.jacobi_nc_body(m, p, rm, cc)
    }

    /// Body of [`Self::jacobi_nc`]: the same computation without the ceiling check, for the kernels at
    /// working widths up to `MAX_INTERNAL_WORKING_WIDTH`.
    pub(crate) fn jacobi_nc_body(
        &self,
        m: &Self,
        p: usize,
        rm: RoundingMode,
        cc: &mut Consts,
    ) -> Self {
        let this = self.exact_copy_ext();
        let m_c = m.exact_copy_ext();
        Self::round_exact(
            self.inexact_accumulated() || m.inexact_accumulated(),
            p,
            rm,
            |q, r| this.jacobi_nc_word(&m_c, q, r, cc),
        )
    }

    /// Word-precision implementation of [`Self::jacobi_nc`].
    fn jacobi_nc_word(&self, m: &Self, p: usize, rm: RoundingMode, cc: &mut Consts) -> Self {
        match (&self.inner, &m.inner) {
            (Flavor::Value(u), Flavor::Value(mv)) => {
                Self::result_to_ext_rm(u.jacobi_nc(mv, p, rm, cc), false, true, p, rm)
            }
            (Flavor::NaN(err), _) | (_, Flavor::NaN(err)) => Self::nan(*err),
            _ => NAN,
        }
    }
    /// `nd(self | m) = 1/dn`.
    ///
    /// # Precision
    ///
    /// - Algorithm: AGM amplitude until `|c|` is below the working-precision bound.
    /// - Bound: Ziv correct-rounding (`MAX_PREC_RETRY`).
    /// - MPFR oracle: no.
    ///
    /// Accuracy: correctly-rounded
    pub fn jacobi_nd(&self, m: &Self, p: usize, rm: RoundingMode, cc: &mut Consts) -> Self {
        if !crate::defs::precision_in_range(p) {
            return crate::defs::Refuse::refused();
        }
        self.jacobi_nd_body(m, p, rm, cc)
    }

    /// Body of [`Self::jacobi_nd`]: the same computation without the ceiling check, for the kernels at
    /// working widths up to `MAX_INTERNAL_WORKING_WIDTH`.
    pub(crate) fn jacobi_nd_body(
        &self,
        m: &Self,
        p: usize,
        rm: RoundingMode,
        cc: &mut Consts,
    ) -> Self {
        let this = self.exact_copy_ext();
        let m_c = m.exact_copy_ext();
        Self::round_exact(
            self.inexact_accumulated() || m.inexact_accumulated(),
            p,
            rm,
            |q, r| this.jacobi_nd_word(&m_c, q, r, cc),
        )
    }

    /// Word-precision implementation of [`Self::jacobi_nd`].
    fn jacobi_nd_word(&self, m: &Self, p: usize, rm: RoundingMode, cc: &mut Consts) -> Self {
        match (&self.inner, &m.inner) {
            (Flavor::Value(u), Flavor::Value(mv)) => {
                Self::result_to_ext_rm(u.jacobi_nd(mv, p, rm, cc), false, true, p, rm)
            }
            (Flavor::NaN(err), _) | (_, Flavor::NaN(err)) => Self::nan(*err),
            _ => NAN,
        }
    }
    /// `sc(self | m) = sn/cn`.
    ///
    /// # Precision
    ///
    /// - Algorithm: AGM amplitude until `|c|` is below the working-precision bound.
    /// - Bound: Ziv correct-rounding (`MAX_PREC_RETRY`).
    /// - MPFR oracle: no.
    ///
    /// Accuracy: correctly-rounded
    pub fn jacobi_sc(&self, m: &Self, p: usize, rm: RoundingMode, cc: &mut Consts) -> Self {
        if !crate::defs::precision_in_range(p) {
            return crate::defs::Refuse::refused();
        }
        self.jacobi_sc_body(m, p, rm, cc)
    }

    /// Body of [`Self::jacobi_sc`]: the same computation without the ceiling check, for the kernels at
    /// working widths up to `MAX_INTERNAL_WORKING_WIDTH`.
    pub(crate) fn jacobi_sc_body(
        &self,
        m: &Self,
        p: usize,
        rm: RoundingMode,
        cc: &mut Consts,
    ) -> Self {
        let this = self.exact_copy_ext();
        let m_c = m.exact_copy_ext();
        Self::round_exact(
            self.inexact_accumulated() || m.inexact_accumulated(),
            p,
            rm,
            |q, r| this.jacobi_sc_word(&m_c, q, r, cc),
        )
    }

    /// Word-precision implementation of [`Self::jacobi_sc`].
    fn jacobi_sc_word(&self, m: &Self, p: usize, rm: RoundingMode, cc: &mut Consts) -> Self {
        match (&self.inner, &m.inner) {
            (Flavor::Value(u), Flavor::Value(mv)) => {
                Self::result_to_ext_rm(u.jacobi_sc(mv, p, rm, cc), false, true, p, rm)
            }
            (Flavor::NaN(err), _) | (_, Flavor::NaN(err)) => Self::nan(*err),
            _ => NAN,
        }
    }
    /// `sd(self | m) = sn/dn`.
    ///
    /// # Precision
    ///
    /// - Algorithm: AGM amplitude until `|c|` is below the working-precision bound.
    /// - Bound: Ziv correct-rounding (`MAX_PREC_RETRY`).
    /// - MPFR oracle: no.
    ///
    /// Accuracy: correctly-rounded
    pub fn jacobi_sd(&self, m: &Self, p: usize, rm: RoundingMode, cc: &mut Consts) -> Self {
        if !crate::defs::precision_in_range(p) {
            return crate::defs::Refuse::refused();
        }
        self.jacobi_sd_body(m, p, rm, cc)
    }

    /// Body of [`Self::jacobi_sd`]: the same computation without the ceiling check, for the kernels at
    /// working widths up to `MAX_INTERNAL_WORKING_WIDTH`.
    pub(crate) fn jacobi_sd_body(
        &self,
        m: &Self,
        p: usize,
        rm: RoundingMode,
        cc: &mut Consts,
    ) -> Self {
        let this = self.exact_copy_ext();
        let m_c = m.exact_copy_ext();
        Self::round_exact(
            self.inexact_accumulated() || m.inexact_accumulated(),
            p,
            rm,
            |q, r| this.jacobi_sd_word(&m_c, q, r, cc),
        )
    }

    /// Word-precision implementation of [`Self::jacobi_sd`].
    fn jacobi_sd_word(&self, m: &Self, p: usize, rm: RoundingMode, cc: &mut Consts) -> Self {
        match (&self.inner, &m.inner) {
            (Flavor::Value(u), Flavor::Value(mv)) => {
                Self::result_to_ext_rm(u.jacobi_sd(mv, p, rm, cc), false, true, p, rm)
            }
            (Flavor::NaN(err), _) | (_, Flavor::NaN(err)) => Self::nan(*err),
            _ => NAN,
        }
    }
    /// `cs(self | m) = cn/sn`.
    ///
    /// # Precision
    ///
    /// - Algorithm: AGM amplitude until `|c|` is below the working-precision bound.
    /// - Bound: Ziv correct-rounding (`MAX_PREC_RETRY`).
    /// - MPFR oracle: no.
    ///
    /// Accuracy: correctly-rounded
    pub fn jacobi_cs(&self, m: &Self, p: usize, rm: RoundingMode, cc: &mut Consts) -> Self {
        if !crate::defs::precision_in_range(p) {
            return crate::defs::Refuse::refused();
        }
        self.jacobi_cs_body(m, p, rm, cc)
    }

    /// Body of [`Self::jacobi_cs`]: the same computation without the ceiling check, for the kernels at
    /// working widths up to `MAX_INTERNAL_WORKING_WIDTH`.
    pub(crate) fn jacobi_cs_body(
        &self,
        m: &Self,
        p: usize,
        rm: RoundingMode,
        cc: &mut Consts,
    ) -> Self {
        let this = self.exact_copy_ext();
        let m_c = m.exact_copy_ext();
        Self::round_exact(
            self.inexact_accumulated() || m.inexact_accumulated(),
            p,
            rm,
            |q, r| this.jacobi_cs_word(&m_c, q, r, cc),
        )
    }

    /// Word-precision implementation of [`Self::jacobi_cs`].
    fn jacobi_cs_word(&self, m: &Self, p: usize, rm: RoundingMode, cc: &mut Consts) -> Self {
        match (&self.inner, &m.inner) {
            (Flavor::Value(u), Flavor::Value(mv)) => {
                Self::result_to_ext_rm(u.jacobi_cs(mv, p, rm, cc), false, !u.is_negative(), p, rm)
            }
            (Flavor::NaN(err), _) | (_, Flavor::NaN(err)) => Self::nan(*err),
            _ => NAN,
        }
    }
    /// `ds(self | m) = dn/sn`.
    ///
    /// # Precision
    ///
    /// - Algorithm: AGM amplitude until `|c|` is below the working-precision bound.
    /// - Bound: Ziv correct-rounding (`MAX_PREC_RETRY`).
    /// - MPFR oracle: no.
    ///
    /// Accuracy: correctly-rounded
    pub fn jacobi_ds(&self, m: &Self, p: usize, rm: RoundingMode, cc: &mut Consts) -> Self {
        if !crate::defs::precision_in_range(p) {
            return crate::defs::Refuse::refused();
        }
        self.jacobi_ds_body(m, p, rm, cc)
    }

    /// Body of [`Self::jacobi_ds`]: the same computation without the ceiling check, for the kernels at
    /// working widths up to `MAX_INTERNAL_WORKING_WIDTH`.
    pub(crate) fn jacobi_ds_body(
        &self,
        m: &Self,
        p: usize,
        rm: RoundingMode,
        cc: &mut Consts,
    ) -> Self {
        let this = self.exact_copy_ext();
        let m_c = m.exact_copy_ext();
        Self::round_exact(
            self.inexact_accumulated() || m.inexact_accumulated(),
            p,
            rm,
            |q, r| this.jacobi_ds_word(&m_c, q, r, cc),
        )
    }

    /// Word-precision implementation of [`Self::jacobi_ds`].
    fn jacobi_ds_word(&self, m: &Self, p: usize, rm: RoundingMode, cc: &mut Consts) -> Self {
        match (&self.inner, &m.inner) {
            (Flavor::Value(u), Flavor::Value(mv)) => {
                Self::result_to_ext_rm(u.jacobi_ds(mv, p, rm, cc), false, !u.is_negative(), p, rm)
            }
            (Flavor::NaN(err), _) | (_, Flavor::NaN(err)) => Self::nan(*err),
            _ => NAN,
        }
    }
    /// `dc(self | m) = dn/cn`.
    ///
    /// # Precision
    ///
    /// - Algorithm: AGM amplitude until `|c|` is below the working-precision bound.
    /// - Bound: Ziv correct-rounding (`MAX_PREC_RETRY`).
    /// - MPFR oracle: no.
    ///
    /// Accuracy: correctly-rounded
    pub fn jacobi_dc(&self, m: &Self, p: usize, rm: RoundingMode, cc: &mut Consts) -> Self {
        if !crate::defs::precision_in_range(p) {
            return crate::defs::Refuse::refused();
        }
        self.jacobi_dc_body(m, p, rm, cc)
    }

    /// Body of [`Self::jacobi_dc`]: the same computation without the ceiling check, for the kernels at
    /// working widths up to `MAX_INTERNAL_WORKING_WIDTH`.
    pub(crate) fn jacobi_dc_body(
        &self,
        m: &Self,
        p: usize,
        rm: RoundingMode,
        cc: &mut Consts,
    ) -> Self {
        let this = self.exact_copy_ext();
        let m_c = m.exact_copy_ext();
        Self::round_exact(
            self.inexact_accumulated() || m.inexact_accumulated(),
            p,
            rm,
            |q, r| this.jacobi_dc_word(&m_c, q, r, cc),
        )
    }

    /// Word-precision implementation of [`Self::jacobi_dc`].
    fn jacobi_dc_word(&self, m: &Self, p: usize, rm: RoundingMode, cc: &mut Consts) -> Self {
        match (&self.inner, &m.inner) {
            (Flavor::Value(u), Flavor::Value(mv)) => {
                Self::result_to_ext_rm(u.jacobi_dc(mv, p, rm, cc), false, true, p, rm)
            }
            (Flavor::NaN(err), _) | (_, Flavor::NaN(err)) => Self::nan(*err),
            _ => NAN,
        }
    }
    /// Legendre \(P_n(\mathrm{self})\) for integer `n`.
    ///
    /// # Precision
    ///
    /// - Algorithm: three-term recurrence at `p + O(n)` bits. Three-term recurrence; degree is not capped.
    /// - Bound: working-precision recurrence (not a Ziv leaf).
    /// - MPFR oracle: no.
    ///
    /// Accuracy: working-precision, 32 bits
    pub fn legendre_p(&self, n: u32, p: usize, rm: RoundingMode) -> Self {
        if !crate::defs::precision_in_range(p) {
            return crate::defs::Refuse::refused();
        }
        self.legendre_p_body(n, p, rm)
    }

    /// Body of [`Self::legendre_p`]: the same computation without the ceiling check, for the kernels at
    /// working widths up to `MAX_INTERNAL_WORKING_WIDTH`.
    pub(crate) fn legendre_p_body(&self, n: u32, p: usize, rm: RoundingMode) -> Self {
        let this = self.exact_copy_ext();
        Self::round_exact(self.inexact_accumulated(), p, rm, |q, r| {
            this.legendre_p_word(n, q, r)
        })
    }

    /// Word-precision implementation of [`Self::legendre_p`].
    fn legendre_p_word(&self, n: u32, p: usize, rm: RoundingMode) -> Self {
        match &self.inner {
            Flavor::Value(v) => Self::result_to_ext(v.legendre_p(n, p, rm), false, true),
            Flavor::Inf(_) => NAN,
            Flavor::NaN(err) => Self::nan(*err),
        }
    }
    /// Associated \(P_n^m(\mathrm{self})\) (Condon–Shortley).
    ///
    /// # Precision
    ///
    /// - Algorithm: recurrence from \(P_n\); Condon–Shortley phase.
    /// - Bound: working-precision recurrence (not a Ziv leaf).
    /// - MPFR oracle: no.
    ///
    /// Accuracy: working-precision, 32 bits
    pub fn assoc_legendre_p(&self, n: u32, m: i32, p: usize, rm: RoundingMode) -> Self {
        if !crate::defs::precision_in_range(p) {
            return crate::defs::Refuse::refused();
        }
        self.assoc_legendre_p_body(n, m, p, rm)
    }

    /// Body of [`Self::assoc_legendre_p`]: the same computation without the ceiling check, for the kernels at
    /// working widths up to `MAX_INTERNAL_WORKING_WIDTH`.
    pub(crate) fn assoc_legendre_p_body(&self, n: u32, m: i32, p: usize, rm: RoundingMode) -> Self {
        let this = self.exact_copy_ext();
        Self::round_exact(self.inexact_accumulated(), p, rm, |q, r| {
            this.assoc_legendre_p_word(n, m, q, r)
        })
    }

    /// Word-precision implementation of [`Self::assoc_legendre_p`].
    fn assoc_legendre_p_word(&self, n: u32, m: i32, p: usize, rm: RoundingMode) -> Self {
        match &self.inner {
            Flavor::Value(v) => Self::result_to_ext(v.assoc_legendre_p(n, m, p, rm), false, true),
            Flavor::Inf(_) => NAN,
            Flavor::NaN(err) => Self::nan(*err),
        }
    }
    /// Gaussian \({}_2F_1(\mathrm{self}, b; c; z)\).
    ///
    /// # Precision
    ///
    /// - Domain: real `z ≤ 1` (`z = 1` needs `c − a − b > 0`); `z > 1` (branch cut) and non-positive
    ///   integer `c` without an earlier terminating numerator parameter → NaN.
    /// - Algorithm: terminating series (any `z`); series for `|z| ≤ 1/2`; Pfaff `z/(z−1)` for `z < −1/2`;
    ///   `1 − z` connection (DLMF 15.8.4, logarithmic form A&S 15.3.10–11 when `c − a − b` is an
    ///   integer) for `1/2 < z < 1`; Gauss at `z = 1`. Cancellation is measured and the evaluation
    ///   repeated with more guard bits. The series runs until the term bound.
    /// - Bound: Ziv correct-rounding (`MAX_PREC_RETRY`).
    /// - MPFR oracle: no.
    ///
    /// Accuracy: correctly-rounded
    pub fn hypergeom_2f1(
        &self,
        b: &Self,
        c: &Self,
        z: &Self,
        p: usize,
        rm: RoundingMode,
        cc: &mut Consts,
    ) -> Self {
        if !crate::defs::precision_in_range(p) {
            return crate::defs::Refuse::refused();
        }
        self.hypergeom_2f1_body(b, c, z, p, rm, cc)
    }

    /// Body of [`Self::hypergeom_2f1`]: the same computation without the ceiling check, for the kernels at
    /// working widths up to `MAX_INTERNAL_WORKING_WIDTH`.
    pub(crate) fn hypergeom_2f1_body(
        &self,
        b: &Self,
        c: &Self,
        z: &Self,
        p: usize,
        rm: RoundingMode,
        cc: &mut Consts,
    ) -> Self {
        let this = self.exact_copy_ext();
        let b_c = b.exact_copy_ext();
        let c_c = c.exact_copy_ext();
        let z_c = z.exact_copy_ext();
        Self::round_exact(
            self.inexact_accumulated()
                || b.inexact_accumulated()
                || c.inexact_accumulated()
                || z.inexact_accumulated(),
            p,
            rm,
            |q, r| this.hypergeom_2f1_word(&b_c, &c_c, &z_c, q, r, cc),
        )
    }

    /// Word-precision implementation of [`Self::hypergeom_2f1`].
    fn hypergeom_2f1_word(
        &self,
        b: &Self,
        c: &Self,
        z: &Self,
        p: usize,
        rm: RoundingMode,
        cc: &mut Consts,
    ) -> Self {
        match (&self.inner, &b.inner, &c.inner, &z.inner) {
            (Flavor::Value(a), Flavor::Value(bv), Flavor::Value(cv), Flavor::Value(zv)) => {
                Self::result_to_ext(a.hypergeom_2f1(bv, cv, zv, p, rm, cc), zv.is_zero(), true)
            }
            (Flavor::NaN(err), _, _, _)
            | (_, Flavor::NaN(err), _, _)
            | (_, _, Flavor::NaN(err), _)
            | (_, _, _, Flavor::NaN(err)) => Self::nan(*err),
            _ => NAN,
        }
    }
    /// Regularized incomplete beta \(I_x(a=\mathrm{self}, b)\).
    ///
    /// # Precision
    ///
    /// - Algorithm: series / continued fraction in `x ∈ [0, 1]` for `a > 0`, `b > 0`.
    /// - Bound: Ziv correct-rounding (`MAX_PREC_RETRY`).
    /// - MPFR oracle: no.
    ///
    /// Accuracy: correctly-rounded
    pub fn betainc(&self, b: &Self, x: &Self, p: usize, rm: RoundingMode, cc: &mut Consts) -> Self {
        if !crate::defs::precision_in_range(p) {
            return crate::defs::Refuse::refused();
        }
        self.betainc_body(b, x, p, rm, cc)
    }

    /// Body of [`Self::betainc`]: the same computation without the ceiling check, for the kernels at
    /// working widths up to `MAX_INTERNAL_WORKING_WIDTH`.
    pub(crate) fn betainc_body(
        &self,
        b: &Self,
        x: &Self,
        p: usize,
        rm: RoundingMode,
        cc: &mut Consts,
    ) -> Self {
        let this = self.exact_copy_ext();
        let b_c = b.exact_copy_ext();
        let x_c = x.exact_copy_ext();
        Self::round_exact(
            self.inexact_accumulated() || b.inexact_accumulated() || x.inexact_accumulated(),
            p,
            rm,
            |q, r| this.betainc_word(&b_c, &x_c, q, r, cc),
        )
    }

    /// Word-precision implementation of [`Self::betainc`].
    fn betainc_word(
        &self,
        b: &Self,
        x: &Self,
        p: usize,
        rm: RoundingMode,
        cc: &mut Consts,
    ) -> Self {
        match (&self.inner, &b.inner, &x.inner) {
            (Flavor::Value(a), Flavor::Value(bv), Flavor::Value(xv)) => {
                Self::result_to_ext(a.betainc(bv, xv, p, rm, cc), xv.is_zero(), true)
            }
            (Flavor::NaN(err), _, _) | (_, Flavor::NaN(err), _) | (_, _, Flavor::NaN(err)) => {
                Self::nan(*err)
            }
            _ => NAN,
        }
    }
    gen_wrapper_arg_rm_cc!(
        "Computes the hyperbolic arcsine of a number with precision `p`. The result is rounded using the rounding mode `rm`.
        This function requires constants cache `cc` for computing the result.
        Precision is rounded upwards to the word size. The function returns NaN if the precision `p` is incorrect.
Accuracy: correctly-rounded",
        asinh,
        asinh_body,
        Self,
        { INF_POS },
        { INF_NEG },
        p,
        usize
    );
    gen_wrapper_arg_rm_cc!(
        "Computes the hyperbolic arccosine of a number with precision `p`. The result is rounded using the rounding mode `rm`.
        This function requires constants cache `cc` for computing the result.
        Precision is rounded upwards to the word size. The function returns NaN if the precision `p` is incorrect.
Accuracy: correctly-rounded",
        acosh,
        acosh_body,
        Self,
        { INF_POS },
        { NAN },
        p,
        usize
    );
    gen_wrapper_arg_rm_cc!(
        "Computes the hyperbolic arctangent of a number with precision `p`. The result is rounded using the rounding mode `rm`.
        This function requires constants cache `cc` for computing the result.
        Precision is rounded upwards to the word size. The function returns NaN if the precision `p` is incorrect.
Accuracy: correctly-rounded",
        atanh,
        atanh_body,
        Self,
        { NAN },
        { NAN },
        p,
        usize
    );
}

macro_rules! impl_int_conv {
    ($s:ty, $from_s:ident, $body:ident, $from_rm:ident) => {
        impl ExactNum {
            /// Constructs ExactNum with precision `p` from an integer value `i`. When `p` is below the
            /// integer's bit width the value is rounded once to `p` bits, to nearest, ties to even, and the
            /// result is flagged inexact when rounding changed it, like MPFR `set_ui`/`set_si`.
            /// The function returns NaN if the precision `p` is incorrect.
            pub fn $from_s(i: $s, p: usize) -> Self {
                if !crate::defs::precision_in_range(p) {
                    return crate::defs::Refuse::refused();
                }
                Self::result_to_ext(with_prec(p, || ExactNumNumber::$from_s(i, p)), false, true)
            }

            /// Body of the public conversion of the same name: the same computation without the
            /// ceiling check, for the kernels at working widths up to `MAX_INTERNAL_WORKING_WIDTH`.
            /// Kernels need the integer exactly, so below the integer's bit width it is built at that width
            /// instead of being rounded to `p`.
            pub(crate) fn $body(i: $s, p: usize) -> Self {
                let w = p.max(core::mem::size_of::<$s>() * 8);
                Self::result_to_ext(with_prec(w, || ExactNumNumber::$from_s(i, w)), false, true)
            }

            /// Constructs ExactNum with precision `p` from an integer value `i`, rounded once to `p` bits in
            /// `rm` when `p` is below the integer's bit width (exact otherwise), and flagged inexact when
            /// rounding changed it, like MPFR `set_ui`/`set_si` with a rounding mode.
            /// The function returns NaN if the precision `p` is incorrect.
            pub fn $from_rm(i: $s, p: usize, rm: RoundingMode) -> Self {
                if !crate::defs::precision_in_range(p) {
                    return crate::defs::Refuse::refused();
                }
                Self::result_to_ext(
                    with_prec(p, || ExactNumNumber::$from_rm(i, p, rm)),
                    false,
                    true,
                )
            }
        }
    };
}

impl_int_conv!(i8, from_i8, from_i8_body, from_i8_rm);
impl_int_conv!(i16, from_i16, from_i16_body, from_i16_rm);
impl_int_conv!(i32, from_i32, from_i32_body, from_i32_rm);
impl_int_conv!(i64, from_i64, from_i64_body, from_i64_rm);
impl_int_conv!(i128, from_i128, from_i128_body, from_i128_rm);

impl_int_conv!(u8, from_u8, from_u8_body, from_u8_rm);
impl_int_conv!(u16, from_u16, from_u16_body, from_u16_rm);
impl_int_conv!(u32, from_u32, from_u32_body, from_u32_rm);
impl_int_conv!(u64, from_u64, from_u64_body, from_u64_rm);
impl_int_conv!(u128, from_u128, from_u128_body, from_u128_rm);

#[cfg(test)]
mod int_ctor_body_exact {
    use super::ExactNum;

    // The kernel constructors build the integer exactly below its bit width (they do not round to `p`),
    // while the public ones round to `p` bits: 1000 has 10 bits, -127 has 7, u64::MAX has 64.
    #[test]
    fn body_constructors_are_exact_below_the_width() {
        let exact = ExactNum::from_u64(1000, 64);
        assert_eq!(ExactNum::from_u64_body(1000, 1).compare(&exact), Some(0));
        assert_ne!(ExactNum::from_u64(1000, 1).compare(&exact), Some(0));
        let m127 = ExactNum::from_i8(-127, 8);
        assert_eq!(ExactNum::from_i8_body(-127, 1).compare(&m127), Some(0));
        let max = ExactNum::from_u64(u64::MAX, 64);
        assert_eq!(ExactNum::from_u64_body(u64::MAX, 63).compare(&max), Some(0));
        let big = ExactNum::from_u128(u128::MAX, 128);
        assert_eq!(
            ExactNum::from_u128_body(u128::MAX, 64).compare(&big),
            Some(0)
        );
    }
}

impl From<ExactNumNumber> for ExactNum {
    fn from(x: ExactNumNumber) -> Self {
        ExactNum {
            inner: Flavor::Value(x),
        }
    }
}

#[cfg(feature = "std")]
use core::{
    fmt::{Binary, Display, Formatter, Octal, UpperHex},
    str::FromStr,
};

use core::{cmp::Eq, cmp::Ordering, cmp::PartialEq, cmp::PartialOrd, ops::Neg};

impl Neg for ExactNum {
    type Output = ExactNum;
    fn neg(mut self) -> Self::Output {
        self.inv_sign();
        self
    }
}

//
// ordering traits
//

impl PartialEq for ExactNum {
    fn eq(&self, other: &Self) -> bool {
        let cmp_result = ExactNum::compare(self, other);
        matches!(cmp_result, Some(0))
    }
}

impl<'a> PartialEq<&'a ExactNum> for ExactNum {
    fn eq(&self, other: &&'a ExactNum) -> bool {
        let cmp_result = ExactNum::compare(self, other);
        matches!(cmp_result, Some(0))
    }
}

impl Eq for ExactNum {}

impl PartialOrd for ExactNum {
    fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
        let cmp_result = ExactNum::compare(self, other);
        match cmp_result {
            Some(v) => {
                if v > 0 {
                    Some(Ordering::Greater)
                } else if v < 0 {
                    Some(Ordering::Less)
                } else {
                    Some(Ordering::Equal)
                }
            }
            None => None,
        }
    }
}

impl<'a> PartialOrd<&'a ExactNum> for ExactNum {
    fn partial_cmp(&self, other: &&'a ExactNum) -> Option<Ordering> {
        let cmp_result = ExactNum::compare(self, other);
        match cmp_result {
            Some(v) => {
                if v > 0 {
                    Some(Ordering::Greater)
                } else if v < 0 {
                    Some(Ordering::Less)
                } else {
                    Some(Ordering::Equal)
                }
            }
            None => None,
        }
    }
}

impl Default for ExactNum {
    fn default() -> ExactNum {
        ExactNum::new_body(DEFAULT_P)
    }
}

#[cfg(feature = "std")]
impl FromStr for ExactNum {
    type Err = Error;

    /// Returns the parsed number.
    /// Malformed text is `Ok(NaN(InvalidArgument))`.
    /// Other failures, such as exponent overflow, are `Err`.
    /// The implementation is not available in no_std environment.
    fn from_str(src: &str) -> Result<ExactNum, Self::Err> {
        let bf = crate::common::consts::with_tenpowers(|cc| {
            Ok(ExactNum::parse_body(
                src,
                Radix::Dec,
                usize::MAX,
                RoundingMode::ToEven,
                cc,
            ))
        })?;

        if bf.is_nan() {
            match bf.err() {
                Some(Error::InvalidArgument) | None => {}
                Some(err) => return Err(err),
            }
        }

        Ok(bf)
    }
}

macro_rules! impl_from {
    ($tt:ty, $fn:ident) => {
        impl From<$tt> for ExactNum {
            fn from(v: $tt) -> Self {
                ExactNum::$fn(v, DEFAULT_P)
            }
        }
    };
}

impl_from!(i8, from_i8_body);
impl_from!(i16, from_i16_body);
impl_from!(i32, from_i32_body);
impl_from!(i64, from_i64_body);
impl_from!(i128, from_i128_body);
impl_from!(u8, from_u8_body);
impl_from!(u16, from_u16_body);
impl_from!(u32, from_u32_body);
impl_from!(u64, from_u64_body);
impl_from!(u128, from_u128_body);

#[cfg(feature = "std")]
macro_rules! impl_format_rdx {
    ($trait:ty, $rdx:path) => {
        impl $trait for ExactNum {
            /// Formats the number.
            /// The implementation is not available in no_std environment.
            fn fmt(&self, f: &mut Formatter<'_>) -> Result<(), core::fmt::Error> {
                crate::common::consts::with_tenpowers_fmt(|cc| {
                    self.write_str(f, $rdx, RoundingMode::ToEven, cc)
                })
            }
        }
    };
}

#[cfg(feature = "std")]
impl_format_rdx!(Binary, Radix::Bin);
#[cfg(feature = "std")]
impl_format_rdx!(Octal, Radix::Oct);
#[cfg(feature = "std")]
impl_format_rdx!(Display, Radix::Dec);
#[cfg(feature = "std")]
impl_format_rdx!(core::fmt::LowerExp, Radix::Dec);
#[cfg(feature = "std")]
impl_format_rdx!(UpperHex, Radix::Hex);
#[cfg(feature = "std")]
impl core::fmt::UpperExp for ExactNum {
    fn fmt(&self, f: &mut core::fmt::Formatter<'_>) -> Result<(), core::fmt::Error> {
        crate::common::consts::with_tenpowers_fmt(|cc| {
            let mut s = String::new();
            self.write_str(&mut s, Radix::Dec, RoundingMode::ToEven, cc)?;
            f.write_str(&s.replace('e', "E"))
        })
    }
}
#[cfg(feature = "std")]
impl core::fmt::LowerHex for ExactNum {
    fn fmt(&self, f: &mut core::fmt::Formatter<'_>) -> Result<(), core::fmt::Error> {
        crate::common::consts::with_tenpowers_fmt(|cc| {
            let mut s = String::new();
            self.write_str(&mut s, Radix::Hex, RoundingMode::ToEven, cc)?;
            if matches!(s.as_str(), "Inf" | "-Inf" | "NaN" | "Err") {
                f.write_str(&s)
            } else {
                f.write_str(&s.to_ascii_lowercase())
            }
        })
    }
}

// `add` and `sub` take their first operand by value, so there is no `&ExactNum + &ExactNum`: nothing could
// own the result's storage without copying an operand. `&a + b` is `b + a`; `&a - b` is `-b + a`.
impl core::ops::Add<&ExactNum> for ExactNum {
    type Output = ExactNum;

    fn add(self, rhs: &ExactNum) -> ExactNum {
        ExactNum::add_body(self, rhs, DEFAULT_P, RoundingMode::ToEven)
    }
}

impl core::ops::Add<ExactNum> for ExactNum {
    type Output = ExactNum;

    fn add(self, rhs: ExactNum) -> ExactNum {
        ExactNum::add_body(self, &rhs, DEFAULT_P, RoundingMode::ToEven)
    }
}

impl core::ops::Add<ExactNum> for &ExactNum {
    type Output = ExactNum;

    fn add(self, rhs: ExactNum) -> ExactNum {
        // `rhs + self` is `self + rhs` for every pair except two NaNs, where the first operand's error wins.
        if self.is_nan() && rhs.is_nan() {
            return ExactNum::nan(self.err());
        }
        ExactNum::add_body(rhs, self, DEFAULT_P, RoundingMode::ToEven)
    }
}

impl core::ops::Sub<&ExactNum> for ExactNum {
    type Output = ExactNum;

    fn sub(self, rhs: &ExactNum) -> ExactNum {
        ExactNum::sub_body(self, rhs, DEFAULT_P, RoundingMode::ToEven)
    }
}

impl core::ops::Sub<ExactNum> for ExactNum {
    type Output = ExactNum;

    fn sub(self, rhs: ExactNum) -> ExactNum {
        ExactNum::sub_body(self, &rhs, DEFAULT_P, RoundingMode::ToEven)
    }
}

impl core::ops::Sub<ExactNum> for &ExactNum {
    type Output = ExactNum;

    fn sub(self, rhs: ExactNum) -> ExactNum {
        // `-rhs + self` is `self - rhs` for every pair except two NaNs, where the first operand's error wins.
        if self.is_nan() && rhs.is_nan() {
            return ExactNum::nan(self.err());
        }
        ExactNum::add_body(-rhs, self, DEFAULT_P, RoundingMode::ToEven)
    }
}

// `mul` and `div` follow the same rule: `a * &b`, `a * b`, `a / &b`, `a / b` and `&a * b` exist; `&a * &b` and
// `&a / &b` do not. `&a * b` is `b * a` (the first operand's NaN error wins, as before). `&a / b` cannot be
// reordered, so it is the one place where the operator uses `div_ref`.
impl core::ops::Mul<&ExactNum> for ExactNum {
    type Output = ExactNum;

    fn mul(self, rhs: &ExactNum) -> ExactNum {
        ExactNum::mul_body(self, rhs, DEFAULT_P, RoundingMode::ToEven)
    }
}

impl core::ops::Mul<ExactNum> for ExactNum {
    type Output = ExactNum;

    fn mul(self, rhs: ExactNum) -> ExactNum {
        ExactNum::mul_body(self, &rhs, DEFAULT_P, RoundingMode::ToEven)
    }
}

impl core::ops::Mul<ExactNum> for &ExactNum {
    type Output = ExactNum;

    fn mul(self, rhs: ExactNum) -> ExactNum {
        // `rhs * self` is `self * rhs` for every pair except two NaNs, where the first operand's error wins.
        if self.is_nan() && rhs.is_nan() {
            return ExactNum::nan(self.err());
        }
        ExactNum::mul_body(rhs, self, DEFAULT_P, RoundingMode::ToEven)
    }
}

impl core::ops::Div<&ExactNum> for ExactNum {
    type Output = ExactNum;

    fn div(self, rhs: &ExactNum) -> ExactNum {
        ExactNum::div_body(self, rhs, DEFAULT_P, RoundingMode::ToEven)
    }
}

impl core::ops::Div<ExactNum> for ExactNum {
    type Output = ExactNum;

    fn div(self, rhs: ExactNum) -> ExactNum {
        ExactNum::div_body(self, &rhs, DEFAULT_P, RoundingMode::ToEven)
    }
}

impl core::ops::Div<ExactNum> for &ExactNum {
    type Output = ExactNum;

    fn div(self, rhs: ExactNum) -> ExactNum {
        ExactNum::div_ref_body(self, &rhs, DEFAULT_P, RoundingMode::ToEven)
    }
}

/// A trait for conversion with additional arguments.
pub trait FromExt<T> {
    /// Converts `v` to ExactNum with precision `p` using rounding mode `rm`.
    fn from_ext(v: T, p: usize, rm: RoundingMode, cc: &mut Consts) -> Self;
}

impl<T> FromExt<T> for ExactNum
where
    ExactNum: From<T>,
{
    fn from_ext(v: T, p: usize, rm: RoundingMode, _cc: &mut Consts) -> Self {
        let mut ret = ExactNum::from(v);
        if let Err(err) = ret.set_precision_body(p, rm) {
            ExactNum::nan(Some(err))
        } else {
            ret
        }
    }
}

impl FromExt<&str> for ExactNum {
    fn from_ext(v: &str, p: usize, rm: RoundingMode, cc: &mut Consts) -> Self {
        ExactNum::parse_body(v, crate::Radix::Dec, p, rm, cc)
    }
}

#[cfg(test)]
mod tests {

    /// round_exact at p=113: when the wide (192-bit) pass fails, the fallback must not
    /// return f(113)'s 128-bit value (1 + 2^-120 here) unrounded; it propagates the Err.
    #[test]
    fn test_round_exact_wide_err_never_unrounded() -> Result<(), crate::Error> {
        let w = 128;
        let one = crate::num::ExactNumNumber::from_word(1, w)?;
        let mut tiny = crate::num::ExactNumNumber::from_word(1, w)?;
        tiny.set_exponent(-119);
        let v = one.add(&tiny, w, crate::RoundingMode::None)?;
        let mut once = Some(v);
        let f = move |q: usize, _rm: crate::RoundingMode| {
            if q > w {
                return ExactNum::nan(Some(Error::PrecisionRetryExhausted));
            }
            match once.take() {
                Some(x) => ExactNum {
                    inner: super::Flavor::Value(x),
                },
                None => ExactNum::nan(None),
            }
        };
        let r = ExactNum::round_exact(false, 113, crate::RoundingMode::ToEven, f);
        assert_eq!(r.err(), Some(Error::PrecisionRetryExhausted));
        Ok(())
    }

    use crate::common::util::rand_p;

    /// The integer queries work at a kernel's working width above the ceiling: `polygamma` near the ceiling asks
    /// `to_u64` of an order built at its working width, and `ExactNum::from_words` (a public, checked constructor)
    /// inside them refused that width, so the kernel returned `NaN(InvalidArgument)` where main computes.
    #[test]
    fn integer_queries_work_at_a_working_width_above_the_ceiling() {
        let w = crate::defs::MAX_PRECISION + 2 * WORD_BIT_SIZE;
        let four = ExactNum::from_u64_body(4, w);
        assert_eq!(four.to_u64(RoundingMode::None), Ok(4));
        let seven_halves = ExactNum::from_u64_body(7, w).div_body(
            &ExactNum::from_u64_body(2, w),
            w,
            RoundingMode::None,
        );
        assert_eq!(seven_halves.to_i64(RoundingMode::ToZero), Ok(3));
        assert_eq!(seven_halves.to_i64(RoundingMode::FromZero), Ok(4));
    }
    use crate::defs::DEFAULT_P;
    use crate::Consts;
    use crate::Error;

    const ONE: ExactNum = ExactNum {
        inner: super::Flavor::Value(crate::num::ExactNumNumber::small_const(1)),
    };
    static TWO: ExactNum = ExactNum {
        inner: super::Flavor::Value(crate::num::ExactNumNumber::small_const(2)),
    };
    use crate::ExactNum;
    use crate::Radix;
    use crate::Sign;
    use crate::Word;
    use crate::INF_NEG;
    use crate::INF_POS;
    use crate::NAN;
    use crate::{defs::RoundingMode, WORD_BIT_SIZE};

    use core::num::FpCategory;
    #[cfg(feature = "std")]
    use std::str::FromStr;

    #[cfg(not(feature = "std"))]
    use alloc::format;

    #[cfg(target_pointer_width = "32")]
    #[test]
    fn test_decimal_formatting_round_trip() -> Result<(), crate::Error> {
        // Regression test: on 32-bit targets, decimal formatting must produce a string
        // that parses back to the original value without losing precision.
        let mut cc = Consts::new()?;
        let p = 53;
        let rm = RoundingMode::ToEven;
        let value = ExactNum::parse("1.0", Radix::Dec, p, rm, &mut cc);

        let formatted = value.format(Radix::Dec, rm, &mut cc)?;
        assert_eq!(formatted, "1.e+0");

        let reparsed = ExactNum::parse(&formatted, Radix::Dec, p, rm, &mut cc);
        assert_eq!(reparsed, value);
        Ok(())
    }

    #[test]
    fn finite_divided_by_infinity_is_a_zero_with_the_sign_of_the_quotient() {
        // IEEE 754 / MPFR: x / ±Inf = ±0 with sign(x) xor sign(divisor).
        let xs = [
            ExactNum::new(64),
            -ExactNum::new(64),
            ExactNum::from_u8(2, 64),
            -ExactNum::from_u8(7, 64),
        ];
        for x in &xs {
            for d in [INF_POS, INF_NEG] {
                let want_neg = x.is_negative() != d.is_negative();
                for q in [
                    ExactNum::div_ref(x, &d, 64, RoundingMode::ToEven),
                    ExactNum::div_ref(x, &d, 64, RoundingMode::Down),
                    x / if d.is_negative() { INF_NEG } else { INF_POS },
                ] {
                    assert!(q.is_zero(), "{x:?} / {d:?} = {q:?}");
                    assert_eq!(q.is_negative(), want_neg, "{x:?} / {d:?} = {q:?}");
                }
            }
        }
    }

    #[test]
    fn test_ext() -> Result<(), crate::Error> {
        let rm = RoundingMode::ToOdd;
        let mut cc = Consts::new()?;

        // Inf & NaN
        let d1 = ExactNum::from_u8(1, rand_p());
        assert!(!d1.is_inf());
        assert!(!d1.is_nan());
        assert!(!d1.is_inf_pos());
        assert!(!d1.is_inf_neg());
        assert!(d1.is_positive());

        let mut d1 = d1.div(&ExactNum::new(rand_p()), rand_p(), rm);
        assert!(d1.is_inf());
        assert!(!d1.is_nan());
        assert!(d1.is_inf_pos());
        assert!(!d1.is_inf_neg());
        assert!(d1.is_positive());

        d1.inv_sign();
        assert!(d1.is_inf());
        assert!(!d1.is_nan());
        assert!(!d1.is_inf_pos());
        assert!(d1.is_inf_neg());
        assert!(d1.is_negative());

        let d1 = ExactNum::new(rand_p()).div(&ExactNum::new(rand_p()), rand_p(), rm);
        assert!(!d1.is_inf());
        assert!(d1.is_nan());
        assert!(!d1.is_inf_pos());
        assert!(!d1.is_inf_neg());
        assert!(d1.sign().is_none());

        for _ in 0..1000 {
            let i = crate::common::test_rng::random::<i64>();
            let d1 = ExactNum::from_i64(i, rand_p());
            let n1 = ExactNum::parse(&format!("{}", i), Radix::Dec, rand_p(), rm, &mut cc);
            assert!(d1.compare(&n1) == Some(0));

            let i = crate::common::test_rng::random::<u64>();
            let d1 = ExactNum::from_u64(i, rand_p());
            let n1 = ExactNum::parse(&format!("{}", i), Radix::Dec, rand_p(), rm, &mut cc);
            assert!(d1.compare(&n1) == Some(0));

            let i = crate::common::test_rng::random::<i128>();
            let d1 = ExactNum::from_i128(i, rand_p());
            let n1 = ExactNum::parse(&format!("{}", i), Radix::Dec, rand_p(), rm, &mut cc);
            assert!(d1.compare(&n1) == Some(0));

            let i = crate::common::test_rng::random::<u128>();
            let d1 = ExactNum::from_u128(i, rand_p());
            let n1 = ExactNum::parse(&format!("{}", i), Radix::Dec, rand_p(), rm, &mut cc);
            assert!(d1.compare(&n1) == Some(0));
        }

        assert!(ONE.exponent().is_some());
        assert!(INF_POS.exponent().is_none());
        assert!(INF_NEG.exponent().is_none());
        assert!(NAN.exponent().is_none());

        assert!(ONE.as_raw_parts().kind == crate::RawKind::Finite);
        assert!(INF_POS.as_raw_parts().kind == crate::RawKind::Inf);
        assert!(INF_NEG.as_raw_parts().kind == crate::RawKind::Inf);
        assert!(NAN.as_raw_parts().kind == crate::RawKind::NaN);

        assert!(ExactNum::add_ref(&ONE, &ONE, rand_p(), rm).compare(&TWO) == Some(0));
        assert!(ExactNum::add_ref(&ONE, &INF_POS, rand_p(), rm).is_inf_pos());
        assert!(ExactNum::add_ref(&INF_POS, &ONE, rand_p(), rm).is_inf_pos());
        assert!(ExactNum::add_ref(&ONE, &INF_NEG, rand_p(), rm).is_inf_neg());
        assert!(ExactNum::add_ref(&INF_NEG, &ONE, rand_p(), rm).is_inf_neg());
        assert!(ExactNum::add_ref(&INF_POS, &INF_POS, rand_p(), rm).is_inf_pos());
        assert!(ExactNum::add_ref(&INF_POS, &INF_NEG, rand_p(), rm).is_nan());
        assert!(ExactNum::add_ref(&INF_NEG, &INF_NEG, rand_p(), rm).is_inf_neg());
        assert!(ExactNum::add_ref(&INF_NEG, &INF_POS, rand_p(), rm).is_nan());

        assert!(ONE.add_full_prec(&ONE).compare(&TWO) == Some(0));
        assert!(ONE.add_full_prec(&INF_POS).is_inf_pos());
        assert!(INF_POS.add_full_prec(&ONE).is_inf_pos());
        assert!(ONE.add_full_prec(&INF_NEG).is_inf_neg());
        assert!(INF_NEG.add_full_prec(&ONE).is_inf_neg());
        assert!(INF_POS.add_full_prec(&INF_POS).is_inf_pos());
        assert!(INF_POS.add_full_prec(&INF_NEG).is_nan());
        assert!(INF_NEG.add_full_prec(&INF_NEG).is_inf_neg());
        assert!(INF_NEG.add_full_prec(&INF_POS).is_nan());

        assert!(ONE.sub_full_prec(&ONE).is_zero());
        assert!(ONE.sub_full_prec(&INF_POS).is_inf_neg());
        assert!(INF_POS.sub_full_prec(&ONE).is_inf_pos());
        assert!(ONE.sub_full_prec(&INF_NEG).is_inf_pos());
        assert!(INF_NEG.sub_full_prec(&ONE).is_inf_neg());
        assert!(INF_POS.sub_full_prec(&INF_POS).is_nan());
        assert!(INF_POS.sub_full_prec(&INF_NEG).is_inf_pos());
        assert!(INF_NEG.sub_full_prec(&INF_NEG).is_nan());
        assert!(INF_NEG.sub_full_prec(&INF_POS).is_inf_neg());

        assert!(ONE.mul_full_prec(&ONE).compare(&ONE) == Some(0));
        assert!(ONE.mul_full_prec(&INF_POS).is_inf_pos());
        assert!(INF_POS.mul_full_prec(&ONE).is_inf_pos());
        assert!(ONE.mul_full_prec(&INF_NEG).is_inf_neg());
        assert!(INF_NEG.mul_full_prec(&ONE).is_inf_neg());
        assert!(INF_POS.mul_full_prec(&INF_POS).is_inf_pos());
        assert!(INF_POS.mul_full_prec(&INF_NEG).is_inf_neg());
        assert!(INF_NEG.mul_full_prec(&INF_NEG).is_inf_pos());
        assert!(INF_NEG.mul_full_prec(&INF_POS).is_inf_neg());

        assert!(ExactNum::sub_ref(&TWO, &ONE, rand_p(), rm).compare(&ONE) == Some(0));
        assert!(ExactNum::sub_ref(&ONE, &INF_POS, rand_p(), rm).is_inf_neg());
        assert!(ExactNum::sub_ref(&INF_POS, &ONE, rand_p(), rm).is_inf_pos());
        assert!(ExactNum::sub_ref(&ONE, &INF_NEG, rand_p(), rm).is_inf_pos());
        assert!(ExactNum::sub_ref(&INF_NEG, &ONE, rand_p(), rm).is_inf_neg());
        assert!(ExactNum::sub_ref(&INF_POS, &INF_POS, rand_p(), rm).is_nan());
        assert!(ExactNum::sub_ref(&INF_POS, &INF_NEG, rand_p(), rm).is_inf_pos());
        assert!(ExactNum::sub_ref(&INF_NEG, &INF_NEG, rand_p(), rm).is_nan());
        assert!(ExactNum::sub_ref(&INF_NEG, &INF_POS, rand_p(), rm).is_inf_neg());

        assert!(ExactNum::mul_ref(&TWO, &ONE, rand_p(), rm).compare(&TWO) == Some(0));
        assert!(ExactNum::mul_ref(&ONE, &INF_POS, rand_p(), rm).is_inf_pos());
        assert!(ExactNum::mul_ref(&INF_POS, &ONE, rand_p(), rm).is_inf_pos());
        assert!(ExactNum::mul_ref(&ONE, &INF_NEG, rand_p(), rm).is_inf_neg());
        assert!(ExactNum::mul_ref(&INF_NEG, &ONE, rand_p(), rm).is_inf_neg());
        assert!(ExactNum::from_i8(-1, DEFAULT_P)
            .mul(&INF_POS, rand_p(), rm)
            .is_inf_neg());
        assert!(ExactNum::from_i8(-1, DEFAULT_P)
            .mul(&INF_NEG, rand_p(), rm)
            .is_inf_pos());
        assert!(INF_POS
            .mul(&ExactNum::from_i8(-1, DEFAULT_P), rand_p(), rm)
            .is_inf_neg());
        assert!(INF_NEG
            .mul(&ExactNum::from_i8(-1, DEFAULT_P), rand_p(), rm)
            .is_inf_pos());
        assert!(ExactNum::mul_ref(&INF_POS, &INF_POS, rand_p(), rm).is_inf_pos());
        assert!(ExactNum::mul_ref(&INF_POS, &INF_NEG, rand_p(), rm).is_inf_neg());
        assert!(ExactNum::mul_ref(&INF_NEG, &INF_NEG, rand_p(), rm).is_inf_pos());
        assert!(INF_POS.sqr(rand_p(), rm).is_inf_pos());
        assert!(INF_NEG.sqr(rand_p(), rm).is_inf_pos());
        assert!(ExactNum::mul_ref(&INF_NEG, &INF_POS, rand_p(), rm).is_inf_neg());
        assert!(INF_POS.mul(&ExactNum::new(rand_p()), rand_p(), rm).is_nan());
        assert!(INF_NEG.mul(&ExactNum::new(rand_p()), rand_p(), rm).is_nan());
        assert!(ExactNum::new(rand_p()).mul(&INF_POS, rand_p(), rm).is_nan());
        assert!(ExactNum::new(rand_p()).mul(&INF_NEG, rand_p(), rm).is_nan());

        assert!(ExactNum::div_ref(&TWO, &TWO, rand_p(), rm).compare(&ONE) == Some(0));
        assert!(ExactNum::div_ref(&TWO, &INF_POS, rand_p(), rm).is_zero());
        assert!(ExactNum::div_ref(&INF_POS, &TWO, rand_p(), rm).is_inf_pos());
        assert!(ExactNum::div_ref(&TWO, &INF_NEG, rand_p(), rm).is_zero());
        assert!(ExactNum::div_ref(&INF_NEG, &TWO, rand_p(), rm).is_inf_neg());
        assert!(ExactNum::from_i8(-2, DEFAULT_P)
            .div(&INF_POS, rand_p(), rm)
            .is_zero());
        assert!(ExactNum::from_i8(-2, DEFAULT_P)
            .div(&INF_NEG, rand_p(), rm)
            .is_zero());
        assert!(INF_POS
            .div(&ExactNum::from_i8(-2, DEFAULT_P), rand_p(), rm)
            .is_inf_neg());
        assert!(INF_NEG
            .div(&ExactNum::from_i8(-2, DEFAULT_P), rand_p(), rm)
            .is_inf_pos());
        assert!(ExactNum::div_ref(&INF_POS, &INF_POS, rand_p(), rm).is_nan());
        assert!(ExactNum::div_ref(&INF_POS, &INF_NEG, rand_p(), rm).is_nan());
        assert!(ExactNum::div_ref(&INF_NEG, &INF_NEG, rand_p(), rm).is_nan());
        assert!(ExactNum::div_ref(&INF_NEG, &INF_POS, rand_p(), rm).is_nan());
        assert!(INF_POS
            .div(&ExactNum::new(rand_p()), rand_p(), rm)
            .is_inf_pos());
        assert!(INF_NEG
            .div(&ExactNum::new(rand_p()), rand_p(), rm)
            .is_inf_neg());
        assert!(ExactNum::new(rand_p())
            .div(&INF_POS, rand_p(), rm)
            .is_zero());
        assert!(ExactNum::new(rand_p())
            .div(&INF_NEG, rand_p(), rm)
            .is_zero());

        assert!(TWO.rem(&TWO).is_zero());
        assert!(TWO.rem(&INF_POS).compare(&TWO) == Some(0));
        assert!(INF_POS.rem(&TWO).is_nan());
        assert!(TWO.rem(&INF_NEG).compare(&TWO) == Some(0));
        assert!(INF_NEG.rem(&TWO).is_nan());
        assert!(
            ExactNum::from_i8(-2, DEFAULT_P)
                .rem(&INF_POS)
                .compare(&ExactNum::from_i8(-2, DEFAULT_P))
                == Some(0)
        );
        assert!(
            ExactNum::from_i8(-2, DEFAULT_P)
                .rem(&INF_NEG)
                .compare(&ExactNum::from_i8(-2, DEFAULT_P))
                == Some(0)
        );
        assert!(INF_POS.rem(&ExactNum::from_i8(-2, DEFAULT_P)).is_nan());
        assert!(INF_NEG.rem(&ExactNum::from_i8(-2, DEFAULT_P)).is_nan());
        assert!(INF_POS.rem(&INF_POS).is_nan());
        assert!(INF_POS.rem(&INF_NEG).is_nan());
        assert!(INF_NEG.rem(&INF_NEG).is_nan());
        assert!(INF_NEG.rem(&INF_POS).is_nan());
        assert!(INF_POS.rem(&ExactNum::new(rand_p())).is_nan());
        assert!(INF_NEG.rem(&ExactNum::new(rand_p())).is_nan());
        assert!(ExactNum::new(rand_p()).rem(&INF_POS).is_zero());
        assert!(ExactNum::new(rand_p()).rem(&INF_NEG).is_zero());

        for op in [ExactNum::add_ref, ExactNum::sub_ref, ExactNum::mul_ref, ExactNum::div_ref] {
            assert!(op(&NAN, &ONE, rand_p(), rm).is_nan());
            assert!(op(&ONE, &NAN, rand_p(), rm).is_nan());
            assert!(op(&NAN, &INF_POS, rand_p(), rm).is_nan());
            assert!(op(&INF_POS, &NAN, rand_p(), rm).is_nan());
            assert!(op(&NAN, &INF_NEG, rand_p(), rm).is_nan());
            assert!(op(&INF_NEG, &NAN, rand_p(), rm).is_nan());
            assert!(op(&NAN, &NAN, rand_p(), rm).is_nan());
        }

        assert!(ExactNum::rem(&NAN, &ONE).is_nan());
        assert!(ExactNum::rem(&ONE, &NAN).is_nan());
        assert!(ExactNum::rem(&NAN, &INF_POS).is_nan());
        assert!(ExactNum::rem(&INF_POS, &NAN).is_nan());
        assert!(ExactNum::rem(&NAN, &INF_NEG).is_nan());
        assert!(ExactNum::rem(&INF_NEG, &NAN).is_nan());
        assert!(ExactNum::rem(&NAN, &NAN).is_nan());

        for op in [ExactNum::add_full_prec, ExactNum::sub_full_prec, ExactNum::mul_full_prec] {
            assert!(op(&NAN, &ONE).is_nan());
            assert!(op(&ONE, &NAN).is_nan());
            assert!(op(&NAN, &INF_POS).is_nan());
            assert!(op(&INF_POS, &NAN).is_nan());
            assert!(op(&NAN, &INF_NEG).is_nan());
            assert!(op(&INF_NEG, &NAN).is_nan());
            assert!(op(&NAN, &NAN).is_nan());
        }

        assert!(ONE.compare(&ONE).ok_or(crate::Error::InvalidArgument)? == 0);
        assert!(ONE.compare(&INF_POS).ok_or(crate::Error::InvalidArgument)? < 0);
        assert!(INF_POS.compare(&ONE).ok_or(crate::Error::InvalidArgument)? > 0);
        assert!(
            INF_POS
                .compare(&INF_POS)
                .ok_or(crate::Error::InvalidArgument)?
                == 0
        );
        assert!(ONE.compare(&INF_NEG).ok_or(crate::Error::InvalidArgument)? > 0);
        assert!(INF_NEG.compare(&ONE).ok_or(crate::Error::InvalidArgument)? < 0);
        assert!(
            INF_NEG
                .compare(&INF_NEG)
                .ok_or(crate::Error::InvalidArgument)?
                == 0
        );
        assert!(
            INF_POS
                .compare(&INF_NEG)
                .ok_or(crate::Error::InvalidArgument)?
                > 0
        );
        assert!(
            INF_NEG
                .compare(&INF_POS)
                .ok_or(crate::Error::InvalidArgument)?
                < 0
        );
        assert!(
            INF_POS
                .compare(&INF_POS)
                .ok_or(crate::Error::InvalidArgument)?
                == 0
        );
        assert!(ONE.compare(&NAN).is_none());
        assert!(NAN.compare(&ONE).is_none());
        assert!(INF_POS.compare(&NAN).is_none());
        assert!(NAN.compare(&INF_POS).is_none());
        assert!(INF_NEG.compare(&NAN).is_none());
        assert!(NAN.compare(&INF_NEG).is_none());
        assert!(NAN.compare(&NAN).is_none());

        assert!(ONE.abs_cmp(&ONE).ok_or(crate::Error::InvalidArgument)? == 0);
        assert!(ONE.abs_cmp(&INF_POS).ok_or(crate::Error::InvalidArgument)? < 0);
        assert!(INF_POS.abs_cmp(&ONE).ok_or(crate::Error::InvalidArgument)? > 0);
        assert!(
            INF_POS
                .abs_cmp(&INF_POS)
                .ok_or(crate::Error::InvalidArgument)?
                == 0
        );
        assert!(ONE.abs_cmp(&INF_NEG).ok_or(crate::Error::InvalidArgument)? < 0);
        assert!(INF_NEG.abs_cmp(&ONE).ok_or(crate::Error::InvalidArgument)? > 0);
        assert!(
            INF_NEG
                .abs_cmp(&INF_NEG)
                .ok_or(crate::Error::InvalidArgument)?
                == 0
        );
        assert!(
            INF_POS
                .abs_cmp(&INF_NEG)
                .ok_or(crate::Error::InvalidArgument)?
                == 0
        );
        assert!(
            INF_NEG
                .abs_cmp(&INF_POS)
                .ok_or(crate::Error::InvalidArgument)?
                == 0
        );
        assert!(
            INF_POS
                .abs_cmp(&INF_POS)
                .ok_or(crate::Error::InvalidArgument)?
                == 0
        );
        assert!(ONE.abs_cmp(&NAN).is_none());
        assert!(NAN.abs_cmp(&ONE).is_none());
        assert!(INF_POS.abs_cmp(&NAN).is_none());
        assert!(NAN.abs_cmp(&INF_POS).is_none());
        assert!(INF_NEG.abs_cmp(&NAN).is_none());
        assert!(NAN.abs_cmp(&INF_NEG).is_none());
        assert!(NAN.abs_cmp(&NAN).is_none());
        // Finite values compare by magnitude, whatever their signs (1.0.4 compared signed values).
        let two = ExactNum::from_u8(2, 64);
        let neg_two = ExactNum::from_i8(-2, 64);
        assert!(neg_two.abs_cmp(&ONE).ok_or(crate::Error::InvalidArgument)? > 0);
        assert!(ONE.abs_cmp(&neg_two).ok_or(crate::Error::InvalidArgument)? < 0);
        assert!(neg_two.abs_cmp(&two).ok_or(crate::Error::InvalidArgument)? == 0);
        assert!(
            ExactNum::from_i8(-1, DEFAULT_P)
                .abs_cmp(&INF_POS)
                .ok_or(crate::Error::InvalidArgument)?
                < 0
        );
        // Results are exactly -1/0/1 (1.0.4 returned the mantissa word difference, e.g.
        // 3.cmp(2) = 2^62, so callers testing `== Some(1)` / `== Some(-1)` misfired).
        let three = ExactNum::from_u8(3, 64);
        assert_eq!(three.compare(&two), Some(1));
        assert_eq!(two.compare(&three), Some(-1));
        assert_eq!(three.abs_cmp(&neg_two), Some(1));
        assert_eq!(neg_two.abs_cmp(&three), Some(-1));
        assert_eq!(INF_POS.compare(&INF_NEG), Some(1));
        assert_eq!(INF_NEG.compare(&INF_POS), Some(-1));

        assert!(ONE.is_positive());
        assert!(!ONE.is_negative());

        assert!(ExactNum::from_i8(-1, DEFAULT_P).is_negative());
        assert!(!ExactNum::from_i8(-1, DEFAULT_P).is_positive());
        assert!(!INF_POS.is_negative());
        assert!(INF_POS.is_positive());
        assert!(INF_NEG.is_negative());
        assert!(!INF_NEG.is_positive());
        assert!(!NAN.is_positive());
        assert!(!NAN.is_negative());

        assert!(ONE.pow(&ONE, rand_p(), rm, &mut cc).compare(&ONE) == Some(0));
        assert!(ExactNum::new(DEFAULT_P)
            .pow(&INF_POS, rand_p(), rm, &mut cc)
            .is_zero());
        // IEEE 754 / MPFR: pow(+0, -Inf) = +Inf (|x| < 1); checked against mpfr_pow in
        // tests/mpfr/pow_specials.rs (`pow(+0, -Inf)`).
        assert!(ExactNum::new(DEFAULT_P)
            .pow(&INF_NEG, rand_p(), rm, &mut cc)
            .is_inf_pos());
        assert!(ONE.pow(&INF_POS, rand_p(), rm, &mut cc).compare(&ONE) == Some(0));
        assert!(ONE.pow(&INF_NEG, rand_p(), rm, &mut cc).compare(&ONE) == Some(0));
        assert!(TWO.pow(&INF_POS, rand_p(), rm, &mut cc).is_inf_pos());
        // IEEE 754 / MPFR: pow(2, -Inf) = +0 (|x| > 1).
        let r = TWO.pow(&INF_NEG, rand_p(), rm, &mut cc);
        assert!(r.is_zero() && r.is_positive());
        assert!(INF_POS.pow(&ONE, rand_p(), rm, &mut cc).is_inf_pos());
        assert!(INF_NEG.pow(&ONE, rand_p(), rm, &mut cc).is_inf_neg());
        assert!(INF_NEG.pow(&TWO, rand_p(), rm, &mut cc).is_inf_pos());
        assert!(INF_POS
            .pow(&ExactNum::from_i8(-1, DEFAULT_P), rand_p(), rm, &mut cc)
            .is_zero());
        assert!(INF_NEG
            .pow(&ExactNum::from_i8(-1, DEFAULT_P), rand_p(), rm, &mut cc)
            .is_zero());
        assert!(
            INF_POS
                .pow(&ExactNum::new(DEFAULT_P), rand_p(), rm, &mut cc)
                .compare(&ONE)
                == Some(0)
        );
        assert!(
            INF_NEG
                .pow(&ExactNum::new(DEFAULT_P), rand_p(), rm, &mut cc)
                .compare(&ONE)
                == Some(0)
        );
        assert!(INF_POS.pow(&INF_POS, rand_p(), rm, &mut cc).is_inf_pos());
        assert!(INF_NEG.pow(&INF_POS, rand_p(), rm, &mut cc).is_inf_pos());
        assert!(INF_POS.pow(&INF_NEG, rand_p(), rm, &mut cc).is_zero());
        assert!(INF_NEG.pow(&INF_NEG, rand_p(), rm, &mut cc).is_zero());

        let half = ExactNum::div_ref(&ONE, &TWO, rand_p(), rm);
        assert!(TWO.log(&TWO, rand_p(), rm, &mut cc).compare(&ONE) == Some(0));
        assert!(TWO.log(&INF_POS, rand_p(), rm, &mut cc).is_zero());
        assert!(TWO.log(&INF_NEG, rand_p(), rm, &mut cc).is_nan());
        assert!(INF_POS.log(&TWO, rand_p(), rm, &mut cc).is_inf_pos());
        assert!(INF_NEG.log(&TWO, rand_p(), rm, &mut cc).is_nan());
        assert!(half.log(&half, rand_p(), rm, &mut cc).compare(&ONE) == Some(0));
        assert!(half.log(&INF_POS, rand_p(), rm, &mut cc).is_zero());
        assert!(half.log(&INF_NEG, rand_p(), rm, &mut cc).is_nan());
        assert!(INF_POS.log(&half, rand_p(), rm, &mut cc).is_inf_neg());
        assert!(INF_NEG.log(&half, rand_p(), rm, &mut cc).is_nan());
        assert!(INF_POS.log(&INF_POS, rand_p(), rm, &mut cc).is_nan());
        assert!(INF_POS.log(&INF_NEG, rand_p(), rm, &mut cc).is_nan());
        assert!(INF_NEG.log(&INF_POS, rand_p(), rm, &mut cc).is_nan());
        assert!(INF_NEG.log(&INF_NEG, rand_p(), rm, &mut cc).is_nan());
        assert!(TWO.log(&ONE, rand_p(), rm, &mut cc).is_inf_pos());
        // F-26 (ZF-M27, held): log base 1 of 1/2 is ruled -Inf; the library gives +Inf today, so it is not asserted.
        assert!(ONE.log(&ONE, rand_p(), rm, &mut cc).is_nan());

        // G5 (C99 F.9.4.4, MPFR): pow(+1, NaN) and pow(NaN, +-0) are 1; NaN^1 is still NaN.
        assert!(ONE.pow(&NAN, rand_p(), rm, &mut cc).compare(&ONE) == Some(0));
        assert!(
            NAN.pow(&ExactNum::new(DEFAULT_P), rand_p(), rm, &mut cc)
                .compare(&ONE)
                == Some(0)
        );
        assert!(NAN.pow(&ONE, rand_p(), rm, &mut cc).is_nan());
        assert!(INF_POS.pow(&NAN, rand_p(), rm, &mut cc).is_nan());
        assert!(NAN.pow(&INF_POS, rand_p(), rm, &mut cc).is_nan());
        assert!(INF_NEG.pow(&NAN, rand_p(), rm, &mut cc).is_nan());
        assert!(NAN.pow(&INF_NEG, rand_p(), rm, &mut cc).is_nan());
        assert!(NAN.pow(&NAN, rand_p(), rm, &mut cc).is_nan());

        assert!(NAN.powi(2, rand_p(), rm).is_nan());
        // F-12 widened (PR #58 review finding 3): powi(NaN, 0) and powsi(NaN, 0) are 1, exact.
        assert!(NAN.powi(0, rand_p(), rm).compare(&ONE) == Some(0));
        assert!(NAN.powsi(0, rand_p(), rm).compare(&ONE) == Some(0));
        assert!(INF_POS.powi(2, rand_p(), rm).is_inf_pos());
        assert!(INF_POS.powi(3, rand_p(), rm).is_inf_pos());
        assert!(INF_NEG.powi(4, rand_p(), rm).is_inf_pos());
        assert!(INF_NEG.powi(5, rand_p(), rm).is_inf_neg());
        assert!(INF_POS.powi(0, rand_p(), rm).compare(&ONE) == Some(0));
        assert!(INF_NEG.powi(0, rand_p(), rm).compare(&ONE) == Some(0));

        assert!(TWO.log(&NAN, rand_p(), rm, &mut cc).is_nan());
        assert!(NAN.log(&TWO, rand_p(), rm, &mut cc).is_nan());
        assert!(INF_POS.log(&NAN, rand_p(), rm, &mut cc).is_nan());
        assert!(NAN.log(&INF_POS, rand_p(), rm, &mut cc).is_nan());
        assert!(INF_NEG.log(&NAN, rand_p(), rm, &mut cc).is_nan());
        assert!(NAN.log(&INF_NEG, rand_p(), rm, &mut cc).is_nan());
        assert!(NAN.log(&NAN, rand_p(), rm, &mut cc).is_nan());

        assert!(INF_NEG.abs().is_inf_pos());
        assert!(INF_POS.abs().is_inf_pos());
        assert!(NAN.abs().is_nan());

        assert!(INF_NEG.int().is_nan());
        assert!(INF_POS.int().is_nan());
        assert!(NAN.int().is_nan());

        assert!(INF_NEG.fract().is_nan());
        assert!(INF_POS.fract().is_nan());
        assert!(NAN.fract().is_nan());

        assert!(INF_NEG.ceil().is_inf_neg());
        assert!(INF_POS.ceil().is_inf_pos());
        assert!(NAN.ceil().is_nan());

        assert!(INF_NEG.floor().is_inf_neg());
        assert!(INF_POS.floor().is_inf_pos());
        assert!(NAN.floor().is_nan());

        for rm in [
            RoundingMode::Up,
            RoundingMode::Down,
            RoundingMode::ToZero,
            RoundingMode::FromZero,
            RoundingMode::ToEven,
            RoundingMode::ToOdd,
            RoundingMode::None,
        ] {
            assert!(INF_NEG.round(0, rm).is_inf_neg());
            assert!(INF_POS.round(0, rm).is_inf_pos());
            assert!(NAN.round(0, rm).is_nan());
        }

        assert!(INF_NEG.sqrt(rand_p(), rm).is_nan());
        assert!(INF_POS.sqrt(rand_p(), rm).is_inf_pos());
        assert!(NAN.sqrt(rand_p(), rm).is_nan());

        assert!(INF_NEG.cbrt(rand_p(), rm).is_inf_neg());
        assert!(INF_POS.cbrt(rand_p(), rm).is_inf_pos());
        assert!(NAN.cbrt(rand_p(), rm).is_nan());

        for op in [ExactNum::ln, ExactNum::log2, ExactNum::log10] {
            assert!(op(&INF_NEG, rand_p(), rm, &mut cc).is_nan());
            assert!(op(&INF_POS, rand_p(), rm, &mut cc).is_inf_pos());
            assert!(op(&NAN, rand_p(), rm, &mut cc).is_nan());
        }

        assert!(INF_NEG.exp(rand_p(), rm, &mut cc).is_zero());
        assert!(INF_POS.exp(rand_p(), rm, &mut cc).is_inf_pos());
        assert!(NAN.exp(rand_p(), rm, &mut cc).is_nan());

        assert!(INF_NEG.sin(rand_p(), rm, &mut cc).is_nan());
        assert!(INF_POS.sin(rand_p(), rm, &mut cc).is_nan());
        assert!(NAN.sin(rand_p(), rm, &mut cc).is_nan());

        assert!(INF_NEG.cos(rand_p(), rm, &mut cc).is_nan());
        assert!(INF_POS.cos(rand_p(), rm, &mut cc).is_nan());
        assert!(NAN.cos(rand_p(), rm, &mut cc).is_nan());

        assert!(INF_NEG.tan(rand_p(), rm, &mut cc).is_nan());
        assert!(INF_POS.tan(rand_p(), rm, &mut cc).is_nan());
        assert!(NAN.tan(rand_p(), rm, &mut cc).is_nan());

        assert!(INF_NEG.asin(rand_p(), rm, &mut cc).is_nan());
        assert!(INF_POS.asin(rand_p(), rm, &mut cc).is_nan());
        assert!(NAN.asin(rand_p(), rm, &mut cc).is_nan());

        assert!(INF_NEG.acos(rand_p(), rm, &mut cc).is_nan());
        assert!(INF_POS.acos(rand_p(), rm, &mut cc).is_nan());
        assert!(NAN.acos(rand_p(), rm, &mut cc).is_nan());

        let p = rand_p();
        let mut half_pi: ExactNum = cc.pi_num(p, rm)?.into();
        half_pi.set_exponent(1);
        assert!(INF_NEG.atan(p, rm, &mut cc).compare(&half_pi.neg_via_mul()) == Some(0));
        assert!(INF_POS.atan(p, rm, &mut cc).compare(&half_pi) == Some(0));
        assert!(NAN.atan(rand_p(), rm, &mut cc).is_nan());

        assert!(INF_NEG.sinh(rand_p(), rm, &mut cc).is_inf_neg());
        assert!(INF_POS.sinh(rand_p(), rm, &mut cc).is_inf_pos());
        assert!(NAN.sinh(rand_p(), rm, &mut cc).is_nan());

        assert!(INF_NEG.cosh(rand_p(), rm, &mut cc).is_inf_pos());
        assert!(INF_POS.cosh(rand_p(), rm, &mut cc).is_inf_pos());
        assert!(NAN.cosh(rand_p(), rm, &mut cc).is_nan());

        assert!(
            INF_NEG
                .tanh(rand_p(), rm, &mut cc)
                .compare(&ExactNum::from_i8(-1, DEFAULT_P))
                == Some(0)
        );
        assert!(INF_POS.tanh(rand_p(), rm, &mut cc).compare(&ONE) == Some(0));
        assert!(NAN.tanh(rand_p(), rm, &mut cc).is_nan());

        assert!(INF_NEG.asinh(rand_p(), rm, &mut cc).is_inf_neg());
        assert!(INF_POS.asinh(rand_p(), rm, &mut cc).is_inf_pos());
        assert!(NAN.asinh(rand_p(), rm, &mut cc).is_nan());

        assert!(INF_NEG.acosh(rand_p(), rm, &mut cc).is_nan());
        assert!(INF_POS.acosh(rand_p(), rm, &mut cc).is_inf_pos());
        assert!(NAN.acosh(rand_p(), rm, &mut cc).is_nan());

        assert!(INF_NEG.atanh(rand_p(), rm, &mut cc).is_nan());
        assert!(INF_POS.atanh(rand_p(), rm, &mut cc).is_nan());
        assert!(NAN.atanh(rand_p(), rm, &mut cc).is_nan());

        assert!(INF_NEG.reciprocal(rand_p(), rm).is_zero());
        assert!(INF_POS.reciprocal(rand_p(), rm).is_zero());
        assert!(NAN.reciprocal(rand_p(), rm).is_nan());

        assert!(TWO.signum().compare(&ONE) == Some(0));
        assert!(
            ExactNum::from_i8(-2, DEFAULT_P)
                .signum()
                .compare(&ExactNum::from_i8(-1, DEFAULT_P))
                == Some(0)
        );
        assert!(INF_POS.signum().compare(&ONE) == Some(0));
        assert!(INF_NEG.signum().compare(&ExactNum::from_i8(-1, DEFAULT_P)) == Some(0));
        assert!(NAN.signum().is_nan());

        let d1 = ONE;
        assert!(d1.exponent() == Some(1));
        let words: &[Word] = {
            #[cfg(not(target_pointer_width = "32"))]
            {
                &[0, 0x8000000000000000]
            }
            #[cfg(target_pointer_width = "32")]
            {
                &[0, 0, 0, 0x80000000]
            }
        };

        assert!(d1.mantissa_digits() == Some(words));
        // DEFAULT_P = 128 bits is INLINE_WORDS limbs on every target (2 on 64-bit, 4 on 32-bit).
        assert!(d1.is_inline());
        assert!(d1.mantissa_max_bit_len() == Some(DEFAULT_P));
        assert!(d1.precision() == Some(DEFAULT_P));
        assert!(d1.sign() == Some(Sign::Pos));

        assert!(INF_POS.exponent().is_none());
        assert!(INF_POS.mantissa_digits().is_none());
        assert!(INF_POS.mantissa_max_bit_len().is_none());
        assert!(INF_POS.precision().is_none());
        assert!(INF_POS.sign() == Some(Sign::Pos));

        assert!(INF_NEG.exponent().is_none());
        assert!(INF_NEG.mantissa_digits().is_none());
        assert!(INF_NEG.mantissa_max_bit_len().is_none());
        assert!(INF_NEG.precision().is_none());
        assert!(INF_NEG.sign() == Some(Sign::Neg));

        assert!(NAN.exponent().is_none());
        assert!(NAN.mantissa_digits().is_none());
        assert!(NAN.mantissa_max_bit_len().is_none());
        assert!(NAN.precision().is_none());
        assert!(NAN.sign().is_none());

        for mut special in [INF_POS, INF_NEG, NAN] {
            special.set_exponent(1);
            special.set_precision(1, rm)?;
            special.set_sign(Sign::Pos);
        }

        assert!(INF_POS.min(&ONE).compare(&ONE) == Some(0));
        assert!(INF_NEG.min(&ONE).is_inf_neg());
        assert!(NAN.min(&ONE).is_nan());
        assert!(ONE.min(&INF_POS).compare(&ONE) == Some(0));
        assert!(ONE.min(&INF_NEG).is_inf_neg());
        assert!(ONE.min(&NAN).is_nan());
        assert!(NAN.min(&INF_POS).is_nan());
        assert!(NAN.min(&INF_NEG).is_nan());
        assert!(NAN.min(&NAN).is_nan());
        assert!(INF_NEG.min(&INF_POS).is_inf_neg());
        assert!(INF_POS.min(&INF_NEG).is_inf_neg());
        assert!(INF_POS.min(&INF_POS).is_inf_pos());
        assert!(INF_NEG.min(&INF_NEG).is_inf_neg());

        assert!(INF_POS.max(&ONE).is_inf_pos());
        assert!(INF_NEG.max(&ONE).compare(&ONE) == Some(0));
        assert!(NAN.max(&ONE).is_nan());
        assert!(ONE.max(&INF_POS).is_inf_pos());
        assert!(ONE.max(&INF_NEG).compare(&ONE) == Some(0));
        assert!(ONE.max(&NAN).is_nan());
        assert!(NAN.max(&INF_POS).is_nan());
        assert!(NAN.max(&INF_NEG).is_nan());
        assert!(NAN.max(&NAN).is_nan());
        assert!(INF_NEG.max(&INF_POS).is_inf_pos());
        assert!(INF_POS.max(&INF_NEG).is_inf_pos());
        assert!(INF_POS.max(&INF_POS).is_inf_pos());
        assert!(INF_NEG.max(&INF_NEG).is_inf_neg());

        assert!(
            ONE.clamp(&ExactNum::from_i8(-1, DEFAULT_P), &TWO)
                .compare(&ONE)
                == Some(0)
        );
        assert!(ONE.clamp(&TWO, &ONE).is_nan());
        assert!(ONE.clamp(&INF_POS, &ONE).is_nan());
        assert!(ONE.clamp(&TWO, &INF_NEG).is_nan());
        assert!(
            ExactNum::from_i8(-1, DEFAULT_P)
                .clamp(&ONE, &TWO)
                .compare(&ONE)
                == Some(0)
        );
        assert!(
            TWO.clamp(&ExactNum::from_i8(-1, DEFAULT_P), &ONE)
                .compare(&ONE)
                == Some(0)
        );
        assert!(INF_POS.clamp(&ONE, &TWO).compare(&TWO) == Some(0));
        assert!(INF_POS.clamp(&ONE, &INF_POS).is_inf_pos());
        assert!(INF_POS.clamp(&INF_NEG, &ONE).compare(&ONE) == Some(0));
        assert!(INF_POS.clamp(&NAN, &INF_POS).is_nan());
        assert!(INF_POS.clamp(&ONE, &NAN).is_nan());
        assert!(INF_POS.clamp(&NAN, &NAN).is_nan());
        assert!(INF_NEG.clamp(&ONE, &TWO).compare(&ONE) == Some(0));
        assert!(INF_NEG.clamp(&ONE, &INF_POS).compare(&ONE) == Some(0));
        assert!(INF_NEG.clamp(&INF_NEG, &ONE).is_inf_neg());
        assert!(INF_NEG.clamp(&NAN, &INF_POS).is_nan());
        assert!(INF_NEG.clamp(&ONE, &NAN).is_nan());
        assert!(INF_NEG.clamp(&NAN, &NAN).is_nan());
        assert!(NAN.clamp(&ONE, &TWO).is_nan());
        assert!(NAN.clamp(&NAN, &TWO).is_nan());
        assert!(NAN.clamp(&ONE, &NAN).is_nan());
        assert!(NAN.clamp(&NAN, &NAN).is_nan());
        assert!(NAN.clamp(&INF_NEG, &INF_POS).is_nan());

        assert!(ExactNum::min_positive(DEFAULT_P).classify() == FpCategory::Subnormal);
        assert!(INF_POS.classify() == FpCategory::Infinite);
        assert!(INF_NEG.classify() == FpCategory::Infinite);
        assert!(NAN.classify() == FpCategory::Nan);
        assert!(ONE.classify() == FpCategory::Normal);

        assert!(!INF_POS.is_subnormal());
        assert!(!INF_NEG.is_subnormal());
        assert!(!NAN.is_subnormal());
        assert!(ExactNum::min_positive(DEFAULT_P).is_subnormal());
        assert!(!ExactNum::min_positive_normal(DEFAULT_P).is_subnormal());
        assert!(!ExactNum::max_value(DEFAULT_P).is_subnormal());
        assert!(!ExactNum::min_value(DEFAULT_P).is_subnormal());

        let n1 = ExactNum::convert_from_radix(
            Sign::Pos,
            &[],
            0,
            Radix::Dec,
            usize::MAX - 1,
            RoundingMode::None,
            &mut cc,
        );
        assert!(n1.is_nan());
        assert!(n1.err() == Some(Error::InvalidArgument));

        assert!(
            n1.convert_to_radix(Radix::Dec, RoundingMode::None, &mut cc)
                == Err(Error::InvalidArgument)
        );
        assert!(
            INF_POS.convert_to_radix(Radix::Dec, RoundingMode::None, &mut cc)
                == Err(Error::InvalidArgument)
        );
        assert!(
            INF_NEG.convert_to_radix(Radix::Dec, RoundingMode::None, &mut cc)
                == Err(Error::InvalidArgument)
        );
        Ok(())
    }

    #[cfg(feature = "std")]
    #[test]
    fn test_ops_std() -> Result<(), crate::Error> {
        let mut cc = Consts::new()?;

        let d1 = ExactNum::parse(
            "0.0123456789012345678901234567890123456789",
            Radix::Dec,
            DEFAULT_P,
            RoundingMode::None,
            &mut cc,
        );

        // Since a09e84b / e8502fe the spelling is MPFR mpfr_get_str with n = 0: m = 1 + ceil(128·log10 2) = 40 digits.
        // Reference: MPFR 4.2.2 via gmpy2 2.3.2 (land39/final/pr40-fixes/ci/mpfr_display_ref.{py,out}); the old 39-digit
        // spelling also parses back, it is just not MPFR's.
        let d1str = format!("{}", d1);
        assert_eq!(&d1str, "1.234567890123456789012345678901234567889e-2");
        assert_eq!(format!("{:e}", d1), d1str);
        assert_eq!(
            format!("{:E}", d1),
            "1.234567890123456789012345678901234567889E-2"
        );
        let mut d2 = ExactNum::from_str(&d1str)?;
        d2.set_precision(DEFAULT_P, RoundingMode::ToEven)?;
        assert_eq!(d2, d1);

        let d1 = ExactNum::parse(
            "-123.456789012345678901234567890123456789",
            Radix::Dec,
            DEFAULT_P,
            RoundingMode::None,
            &mut cc,
        );
        let d1str = format!("{}", d1);
        // MPFR's 40 digits are ...7890; zf drops trailing zeros of the digit string.
        assert_eq!(&d1str, "-1.23456789012345678901234567890123456789e+2");
        let mut d2 = ExactNum::from_str(&d1str)?;
        d2.set_precision(DEFAULT_P, RoundingMode::ToEven)?;
        assert_eq!(d2, d1);

        let d1str = format!("{}", INF_POS);
        assert_eq!(d1str, "Inf");

        let d1str = format!("{}", INF_NEG);
        assert_eq!(d1str, "-Inf");

        let d1str = format!("{}", NAN);
        assert_eq!(d1str, "NaN");

        let bad = ExactNum::from_str("abc")?;
        assert!(bad.is_nan());
        assert_eq!(bad.err(), Some(Error::InvalidArgument));
        Ok(())
    }

    #[test]
    pub fn test_ops() -> Result<(), crate::Error> {
        use core::ops::Not;
        let mut cc = Consts::new()?;

        let d1 = -ExactNum::from_u8(2, DEFAULT_P);
        assert!(d1.is_negative());

        let p = DEFAULT_P;
        let rm = RoundingMode::ToEven;
        let two = ExactNum::from_u8(2, p);
        let eighth = two.powsi(-3, p, rm);
        let expected = ExactNum::from_u8(1, p).div(&ExactNum::from_u8(8, p), p, rm);
        assert_eq!(eighth.compare(&expected), Some(0));
        assert_eq!(
            two.powsi(3, p, rm).compare(&ExactNum::from_u8(8, p)),
            Some(0)
        );
        assert!(
            ExactNum::from_i8(-123, p) == ExactNum::parse("-1.23e+2", Radix::Dec, p, rm, &mut cc)
        );
        assert!(
            ExactNum::from_u8(123, p) == ExactNum::parse("1.23e+2", Radix::Dec, p, rm, &mut cc)
        );
        assert!(
            ExactNum::from_i16(-12312, p)
                == ExactNum::parse("-1.2312e+4", Radix::Dec, p, rm, &mut cc)
        );
        assert!(
            ExactNum::from_u16(12312, p)
                == ExactNum::parse("1.2312e+4", Radix::Dec, p, rm, &mut cc)
        );
        assert!(
            ExactNum::from_i32(-123456789, p)
                == ExactNum::parse("-1.23456789e+8", Radix::Dec, p, rm, &mut cc)
        );
        assert!(
            ExactNum::from_u32(123456789, p)
                == ExactNum::parse("1.23456789e+8", Radix::Dec, p, rm, &mut cc)
        );
        assert!(
            ExactNum::from_i64(-1234567890123456789, p)
                == ExactNum::parse("-1.234567890123456789e+18", Radix::Dec, p, rm, &mut cc)
        );
        assert!(
            ExactNum::from_u64(1234567890123456789, p)
                == ExactNum::parse("1.234567890123456789e+18", Radix::Dec, p, rm, &mut cc)
        );
        assert!(
            ExactNum::from_i128(-123456789012345678901234567890123456789, p)
                == ExactNum::parse(
                    "-1.23456789012345678901234567890123456789e+38",
                    Radix::Dec,
                    p,
                    rm,
                    &mut cc
                )
        );
        assert!(
            ExactNum::from_u128(123456789012345678901234567890123456789, p)
                == ExactNum::parse(
                    "1.23456789012345678901234567890123456789e+38",
                    Radix::Dec,
                    p,
                    rm,
                    &mut cc
                )
        );

        let neg = ExactNum::from_i8(-3, WORD_BIT_SIZE);
        let pos = ExactNum::from_i8(5, WORD_BIT_SIZE);

        assert!(pos > neg);
        assert!(neg < pos);
        assert!((pos < neg).not());
        assert!((neg > pos).not());
        assert!(INF_NEG < neg);
        assert!(INF_NEG < pos);
        assert!(INF_NEG < INF_POS);
        assert!((INF_NEG > neg).not());
        assert!((INF_NEG > pos).not());
        assert!((INF_NEG > INF_POS).not());
        assert!(INF_POS > neg);
        assert!(INF_POS > pos);
        assert!(INF_POS > INF_NEG);
        assert!((INF_POS < neg).not());
        assert!((INF_POS < pos).not());
        assert!((INF_POS < INF_NEG).not());
        assert!((INF_POS > INF_POS).not());
        assert!((INF_POS < INF_POS).not());
        assert!((INF_NEG > INF_NEG).not());
        assert!((INF_NEG < INF_NEG).not());
        assert!((INF_POS > NAN).not());
        assert!((INF_POS < NAN).not());
        assert!((INF_NEG > NAN).not());
        assert!((INF_NEG < NAN).not());
        assert!((NAN > INF_POS).not());
        assert!((NAN < INF_POS).not());
        assert!((NAN > INF_NEG).not());
        assert!((NAN < INF_NEG).not());
        assert!((NAN > NAN).not());
        assert!((NAN < NAN).not());
        assert!((neg > NAN).not());
        assert!((neg < NAN).not());
        assert!((pos > NAN).not());
        assert!((pos < NAN).not());
        assert!((NAN > neg).not());
        assert!((NAN < neg).not());
        assert!((NAN > pos).not());
        assert!((NAN < pos).not());

        assert!((NAN == NAN).not());
        assert!((NAN == INF_POS).not());
        assert!((NAN == INF_NEG).not());
        assert!((INF_POS == NAN).not());
        assert!((INF_NEG == NAN).not());
        assert!((INF_NEG == INF_POS).not());
        assert!((INF_POS == INF_NEG).not());
        assert!((INF_POS == neg).not());
        assert!((INF_POS == pos).not());
        assert!((INF_NEG == neg).not());
        assert!((INF_NEG == pos).not());
        assert!((neg == INF_POS).not());
        assert!((pos == INF_POS).not());
        assert!((neg == INF_NEG).not());
        assert!((pos == INF_NEG).not());
        assert!((pos == neg).not());
        assert!((neg == pos).not());
        assert!(neg == neg);
        assert!(pos == pos);
        assert!(INF_NEG == INF_NEG);
        assert!(INF_POS == INF_POS);
        Ok(())
    }

    #[test]
    fn test_oom_and_large_precision() {
        let oom = ExactNum::nan(Some(Error::MemoryAllocation));
        assert!(oom.is_nan());
        assert_eq!(oom.err(), Some(Error::MemoryAllocation));

        let n = ExactNum::new(usize::MAX);
        assert!(n.is_nan());
        assert_eq!(n.err(), Some(Error::InvalidArgument));

        let p = 128 * WORD_BIT_SIZE;
        let a = ExactNum::from_word(3, p);
        let b = ExactNum::from_word(5, p);
        let s = ExactNum::from_word(3, p).add(&b, p, RoundingMode::ToEven);
        let m = a.mul(&b, p, RoundingMode::ToEven);
        assert!(!s.is_nan(), "large-prec add hung or failed");
        assert!(!m.is_nan(), "large-prec mul hung or failed");
        assert_eq!(s.compare(&ExactNum::from_word(8, p)), Some(0));
    }

    #[test]
    fn test_two_sum_fused_polyval() {
        let p = 128;
        let rm = RoundingMode::ToEven;
        let one = ExactNum::from_u8(1, p);
        let two = ExactNum::from_u8(2, p);
        let three = ExactNum::from_u8(3, p);

        let (hi, lo) = ExactNum::from_u8(1, p).two_sum(&two, p, rm);
        let rec = hi.add(&lo, p, rm);
        assert_eq!(rec.compare(&ExactNum::from_u8(3, p)), Some(0));

        let (ph, pl) = two.two_product(&three, p, rm);
        let pr = ph.add(&pl, p, rm);
        assert_eq!(pr.compare(&ExactNum::from_u8(6, p)), Some(0));

        let sum = ExactNum::fused_sum(
            &[ExactNum::from_u8(1, p), ExactNum::from_u8(2, p), ExactNum::from_u8(3, p)],
            p,
            rm,
        );
        assert_eq!(sum.compare(&ExactNum::from_u8(6, p)), Some(0));

        let dot = ExactNum::fused_dot(
            &[ExactNum::from_u8(1, p), ExactNum::from_u8(2, p)],
            &[ExactNum::from_u8(3, p), ExactNum::from_u8(1, p)],
            p,
            rm,
        );
        assert_eq!(dot.compare(&ExactNum::from_u8(5, p)), Some(0));

        // 1 + 2x + 3x² at x = 2 → 17
        let pv = ExactNum::polyval(&[one, two, three], &ExactNum::from_u8(2, p), p, rm);
        assert_eq!(pv.compare(&ExactNum::from_u8(17, p)), Some(0));
    }

    #[test]
    fn test_jacobi_sn_public() -> Result<(), crate::Error> {
        let p = 256;
        let rm = RoundingMode::ToEven;
        let mut cc = Consts::new()?;
        let one = ExactNum::from_u8(1, p);
        let zero = ExactNum::from_u8(0, p);
        let half = ExactNum::from_u8(1, p).div(&ExactNum::from_u8(2, p), p, rm);
        let sn0 = zero.jacobi_sn(&half, p, rm, &mut cc);
        assert!(sn0.is_zero(), "sn(0)");
        let cn0 = zero.jacobi_cn(&half, p, rm, &mut cc);
        assert_eq!(cn0.compare(&one), Some(0), "cn(0)");
        let sn_m0 = one.jacobi_sn(&zero, p, rm, &mut cc);
        let sin1 = one.sin(p, rm, &mut cc);
        let d = sn_m0.sub(&sin1, p, rm).abs();
        assert!(
            d.is_zero() || d.exponent().ok_or(crate::Error::InvalidArgument)? < -80,
            "sn(1|0)=sin 1"
        );
        assert!(one
            .jacobi_sn(&ExactNum::from_i8(2, p), p, rm, &mut cc)
            .is_nan());
        Ok(())
    }

    /// `ExactNum::try_set_precision` at its roundability boundaries, at 64-bit precision from
    /// 128- and 192-bit operands. Golds are mpmath 1.3.0 rounded to 64 bits (words below, low word
    /// first). Certifiable inputs return `true` with the correctly rounded value; a known tail of
    /// `1000…0` or `0111…1` on an inexact operand cannot be rounded from `s` bits and returns
    /// `false`; Inf and NaN return `true`; a bad precision gives NaN and `true`. This is the
    /// certification step of the Ziv loops (`ball::ziv_round`, complex `ziv_complex`); if it never
    /// certifies they run to their budget, so it is checked here directly, in microseconds.
    #[test]
    fn try_set_precision_certifies_at_its_roundability_boundaries() {
        const ONE_HI: Word = 0x8000_0000_0000_0000;
        let pos = Sign::Pos;
        let try_set = |m: &[Word], inexact: bool, rm: RoundingMode, s: usize| {
            let mut x = ExactNum::from_words(m, pos, 1);
            x.set_inexact(inexact);
            let ok = x.try_set_precision(64, rm, s);
            (ok, x)
        };
        let gold = |w: Word| ExactNum::from_words(&[w], pos, 1);

        // sqrt(2) truncated to 192 bits, marked inexact, 128 bits claimed correct: the tail after
        // bit 64 is mixed, so every mode certifies. mpmath: RN/RZ 0xb504f333f9de6484, RU ...85.
        let sqrt2 = [0x1d6f_60ba_893b_a84c, 0x597d_89b3_754a_be9f, 0xb504_f333_f9de_6484];
        for (rm, w) in [
            (RoundingMode::ToEven, 0xb504_f333_f9de_6484),
            (RoundingMode::ToZero, 0xb504_f333_f9de_6484),
            (RoundingMode::Down, 0xb504_f333_f9de_6484),
            (RoundingMode::Up, 0xb504_f333_f9de_6485),
            (RoundingMode::FromZero, 0xb504_f333_f9de_6485),
        ] {
            let (ok, x) = try_set(&sqrt2, true, rm, 128);
            assert!(ok, "sqrt2 {rm:?}: not certified: {x:?}");
            assert_eq!(x.compare(&gold(w)), Some(0), "sqrt2 {rm:?}: {x:?}");
            assert_eq!(x.precision(), Some(64), "sqrt2 {rm:?}");
        }

        // 1 + 2^-64 (the tie at 64 bits). Exact: certified, ties to even -> 1 (mpmath RN64 1).
        let tie = [ONE_HI, ONE_HI];
        let (ok, x) = try_set(&tie, false, RoundingMode::ToEven, 128);
        assert!(ok, "exact tie: {x:?}");
        assert_eq!(x.compare(&gold(ONE_HI)), Some(0), "exact tie: {x:?}");
        // Inexact with 128 bits known: the unknown bits decide the tie -> not certified.
        assert!(
            !try_set(&tie, true, RoundingMode::ToEven, 128).0,
            "inexact tie"
        );

        // 1 + 2^-64 + 2^-127: a known one below the round bit -> certified, up to 1 + 2^-63
        // (mpmath RN64 0x8000000000000001), exact or not.
        let above = [ONE_HI | 1, ONE_HI];
        for inexact in [false, true] {
            let (ok, x) = try_set(&above, inexact, RoundingMode::ToEven, 128);
            assert!(ok, "above tie inexact={inexact}: {x:?}");
            assert_eq!(x.compare(&gold(ONE_HI | 1)), Some(0), "above tie: {x:?}");
        }

        // 1 + 2^-64 - 2^-127 (round bit 0, then ones to bit 128). Exact: certified, down to 1
        // (mpmath RN64 1). Inexact: the unknown bits may carry it to the tie -> not certified.
        let below = [ONE_HI - 1, ONE_HI];
        let (ok, x) = try_set(&below, false, RoundingMode::ToEven, 128);
        assert!(ok, "exact below tie: {x:?}");
        assert_eq!(x.compare(&gold(ONE_HI)), Some(0), "exact below tie: {x:?}");
        assert!(
            !try_set(&below, true, RoundingMode::ToEven, 128).0,
            "inexact below tie"
        );

        // Inf and NaN certify as they are; a bad precision is NaN (input error) and certifies.
        for mut special in [INF_POS, INF_NEG, ExactNum::nan(None)] {
            assert!(special.try_set_precision(64, RoundingMode::ToEven, 128));
        }
        let mut bad = ExactNum::from_words(&sqrt2, pos, 1);
        assert!(bad.try_set_precision(0, RoundingMode::ToEven, 128));
        assert!(bad.is_nan(), "p=0: {bad:?}");
    }
}

#[cfg(test)]
mod rand_tests {

    use super::*;
    use crate::common::util::TEST_EXP_BOUND;

    /// `ExactNum::random_normal` from a fixed seed: the same value the core
    /// `ExactNumNumber::random_normal` draws from that seed, a non-zero normal number whose
    /// precision is `p` rounded up to whole words and whose exponent is in range, with both signs
    /// over the seeds. A bad precision is NaN. Runs on its own thread so the pinned stream does not
    /// leak into other tests.
    #[cfg(feature = "std")]
    #[test]
    fn random_normal_seeded_is_the_core_draw_nonzero_normal_at_word_precision(
    ) -> Result<(), crate::Error> {
        std::thread::spawn(|| -> Result<(), crate::Error> {
            let (exp_from, exp_to) = (-8, 8);
            let mut seen_sign = [false; 2];
            for (i, p) in [64usize, 65, 127, 128, 129, 192, 256, 320]
                .into_iter()
                .enumerate()
            {
                let seed = 0x5EED_0000_u64 + i as u64;
                crate::common::test_rng::reseed_random_this_thread(seed);
                let n = ExactNum::random_normal(p, exp_from, exp_to);
                crate::common::test_rng::reseed_random_this_thread(seed);
                let gold = ExactNum::from(ExactNumNumber::random_normal(p, exp_from, exp_to)?);
                assert_eq!(n.classify(), FpCategory::Normal, "p={p}: {n:?}");
                assert!(!n.is_zero() && !n.is_nan(), "p={p}: {n:?}");
                assert_eq!(n.precision(), Some(round_p(p)), "p={p}");
                let e = n.exponent().ok_or(crate::Error::InvalidArgument)?;
                assert!((exp_from..=exp_to).contains(&e), "p={p} e={e}");
                assert_eq!(n.compare(&gold), Some(0), "p={p}: {n:?} vs {gold:?}");
                assert_eq!(n.is_negative(), gold.is_negative(), "p={p}");
                seen_sign[usize::from(n.is_negative())] = true;
            }
            assert_eq!(seen_sign, [true, true], "both signs over the fixed seeds");
            assert!(ExactNum::random_normal(0, exp_from, exp_to).is_nan());
            Ok(())
        })
        .join()
        .map_err(|_| crate::Error::InvalidArgument)?
    }

    #[test]
    fn test_rand() -> Result<(), crate::Error> {
        for _ in 0..100 {
            let p = crate::common::test_rng::random::<usize>() % 192 + DEFAULT_P;
            let exp_from = crate::common::test_rng::random::<Exponent>().abs() % TEST_EXP_BOUND;
            let span = (TEST_EXP_BOUND - exp_from).max(1);
            let exp_shift = crate::common::test_rng::random::<Exponent>().abs() % span;
            let exp_to = exp_from + exp_shift;

            let n = ExactNum::random_normal(p, exp_from, exp_to);

            assert!(!n.is_subnormal());
            assert!(
                n.exponent().ok_or(crate::Error::InvalidArgument)? >= exp_from
                    && n.exponent().ok_or(crate::Error::InvalidArgument)? <= exp_to
            );
            assert!(n.precision().ok_or(crate::Error::InvalidArgument)? >= p);
        }
        Ok(())
    }
}

/// Characterization of the NaN / Inf argument paths: the result of an operation with a NaN operand is a NaN
/// carrying that operand's error (first NaN operand in argument order wins), Inf operands keep their sign.
#[cfg(test)]
mod special_arg_tests {
    use crate::defs::{RoundingMode, DEFAULT_P};
    use crate::{Consts, Error, ExactNum, INF_NEG, INF_POS};
    use core::ops::Neg;

    const P: usize = DEFAULT_P;
    const RM: RoundingMode = RoundingMode::ToEven;

    fn nans() -> [ExactNum; 2] {
        [ExactNum::nan(Some(Error::InvalidArgument)), ExactNum::nan(None)]
    }

    fn same_nan(r: &ExactNum, want: &ExactNum) {
        assert!(r.is_nan(), "expected NaN, got {r:?}");
        assert_eq!(r.err(), want.err());
    }

    /// `sqrt` of a negative number is NaN with the `InvalidArgument` kind whether the negative operand is
    /// finite or -Inf (it used to be a kind-less NaN for -Inf).
    #[test]
    fn sqrt_of_negative_inf_has_the_same_nan_kind_as_a_negative_finite() {
        let finite = ExactNum::from_u8(3, 64)
            .neg()
            .sqrt(64, RoundingMode::ToEven);
        assert!(finite.is_nan());
        assert_eq!(finite.err(), Some(Error::InvalidArgument));
        for rm in [
            RoundingMode::ToEven,
            RoundingMode::ToOdd,
            RoundingMode::Up,
            RoundingMode::Down,
            RoundingMode::ToZero,
            RoundingMode::FromZero,
            RoundingMode::None,
        ] {
            let inf = INF_NEG.sqrt(64, rm);
            assert!(inf.is_nan());
            assert_eq!(inf.err(), finite.err(), "sqrt(-Inf) NaN kind");
        }
        assert!(INF_POS.sqrt(64, RoundingMode::ToEven).is_inf_pos());
    }

    fn one() -> ExactNum {
        ExactNum::from_u8(1, P)
    }

    #[test]
    fn nan_operand_wins_in_ternary_and_binary_ops() -> Result<(), Box<dyn std::error::Error>> {
        let mut cc = Consts::new()?;
        for n in nans() {
            let v = one();
            for (a, b, c) in [(&n, &v, &v), (&v, &n, &v), (&v, &v, &n)] {
                same_nan(&a.fma(b, c, P, RM), &n);
                same_nan(&a.mul_add(b, c, P, RM), &n);
            }
            for (a, b) in [(&n, &v), (&v, &n)] {
                same_nan(&a.atan2(b, P, RM, &mut cc), &n);
                same_nan(&a.next_after(b, P, RM), &n);
            }
            same_nan(&n.copysign(&v, P, RM), &n);
            same_nan(&n.hypot(&v, P, RM), &n);
            same_nan(&v.hypot(&n, P, RM), &n);
            let (hi, lo) = ExactNum::nan(n.err()).two_sum(&v, P, RM);
            same_nan(&hi, &n);
            same_nan(&lo, &n);
            let (hi, lo) = one().two_sum(&n, P, RM);
            same_nan(&hi, &n);
            same_nan(&lo, &n);
            let (hi, lo) = n.two_product(&v, P, RM);
            same_nan(&hi, &n);
            same_nan(&lo, &n);
            let (hi, lo) = v.two_product(&n, P, RM);
            same_nan(&hi, &n);
            same_nan(&lo, &n);
        }
        Ok(())
    }

    #[test]
    fn min_max_clamp_borrow_an_operand() {
        let (lo, hi, mid) = (one(), ExactNum::from_u8(3, P), ExactNum::from_u8(2, P));
        assert!(core::ptr::eq(lo.max(&hi), &hi));
        assert!(core::ptr::eq(hi.max(&lo), &hi));
        assert!(core::ptr::eq(lo.min(&hi), &lo));
        assert!(core::ptr::eq(hi.min(&lo), &lo));
        assert!(core::ptr::eq(mid.clamp(&lo, &hi), &mid));
        assert!(core::ptr::eq(lo.clamp(&mid, &hi), &mid));
        assert!(core::ptr::eq(hi.clamp(&lo, &mid), &mid));
        for n in nans() {
            assert!(lo.max(&n).is_nan() && n.min(&lo).is_nan() && lo.clamp(&n, &hi).is_nan());
        }
        assert!(hi.clamp(&hi, &lo).is_nan());
    }

    #[test]
    fn neg_flips_the_sign_and_keeps_everything_else() {
        let mk = || ExactNum::from_u32(0xDEAD_BEEF, 40);
        let n = mk().neg();
        assert!(n.is_negative());
        assert_eq!(n.mantissa_max_bit_len(), mk().mantissa_max_bit_len());
        assert_eq!(n.abs_cmp(&mk()), Some(0));
        assert!(matches!(n.neg().compare(&mk()), Some(0)));
        let z = ExactNum::new(64).neg();
        assert!(z.is_zero() && z.is_negative());
        assert!(INF_POS.neg().is_inf() && INF_POS.neg().is_negative());
        assert!(INF_NEG.neg().is_inf() && INF_NEG.neg().is_positive());
        for n in nans() {
            same_nan(&n.neg_via_mul(), &n);
        }
        let third = || ExactNum::from_u8(1, P).div(&ExactNum::from_u8(3, P), 64, RM);
        assert!(third().inexact());
        let t = third().neg();
        assert!(t.inexact() && t.is_negative());
        assert!(matches!(
            (-ExactNum::from_u8(2, P)).compare(&ExactNum::from_u8(2, P).neg()),
            Some(0)
        ));
    }

    #[test]
    fn frexp_and_ldexp_keep_specials() {
        for n in nans() {
            let (m, e) = ExactNum::nan(n.err()).frexp();
            same_nan(&m, &n);
            assert_eq!(e, 0);
            let want = ExactNum::nan(n.err());
            same_nan(&n.ldexp(3, P, RM), &want);
        }
        let (m, e) = INF_POS.frexp();
        assert!(m.is_inf() && m.is_positive() && e == 0);
        let (m, e) = INF_NEG.frexp();
        assert!(m.is_inf() && m.is_negative() && e == 0);
        assert!(INF_POS.ldexp(3, P, RM).is_positive() && INF_POS.ldexp(3, P, RM).is_inf());
        assert!(INF_NEG.ldexp(3, P, RM).is_negative() && INF_NEG.ldexp(3, P, RM).is_inf());
    }
    #[test]
    fn neg_via_mul_equals_neg_for_every_kind_of_operand() {
        let same = |mk: &dyn Fn() -> ExactNum| {
            let x = mk();
            let want = mk().neg();
            let got = x.neg_via_mul();
            if want.is_nan() {
                same_nan(&got, &want);
                return;
            }
            assert_eq!(got.is_inf(), want.is_inf(), "{x:?}");
            assert_eq!(got.is_negative(), want.is_negative(), "{x:?}");
            assert_eq!(got.is_zero(), want.is_zero(), "{x:?}");
            // The accumulated flag is kept; the per-operation flag is false because the
            // product is exact (neg keeps the operand's stale per-operation flag).
            assert_eq!(
                got.inexact_accumulated(),
                want.inexact_accumulated(),
                "{x:?}"
            );
            assert!(!got.inexact(), "{x:?}");
            assert_eq!(got.compare(&want), want.compare(&got), "{x:?}");
            if !want.is_inf() {
                assert!(matches!(got.compare(&want), Some(0)), "{x:?}");
                assert_eq!(
                    got.mantissa_max_bit_len(),
                    want.mantissa_max_bit_len(),
                    "{x:?}"
                );
                assert_eq!(got.exponent(), want.exponent(), "{x:?}");
            }
        };
        for p in [1usize, 40, 64, 65, 128, 300] {
            same(&|| ExactNum::new(p));
            same(&|| ExactNum::new(p).neg());
            same(&|| ExactNum::from_u32(0xDEAD_BEEF, p));
            same(&|| ExactNum::from_u32(0xDEAD_BEEF, p).neg());
            same(&|| ExactNum::from_u8(1, p).div(&ExactNum::from_u8(3, p), p, RM));
            same(&|| {
                ExactNum::from_u8(1, p)
                    .div(&ExactNum::from_u8(3, p), p, RM)
                    .neg()
            });
            same(&|| ExactNum::from_u8(1, p).ldexp(-10_000, p, RM));
        }
        same(&|| INF_POS);
        same(&|| INF_NEG);
        for n in nans() {
            same_nan(&n.neg_via_mul(), &n);
        }
    }
    // ---- unary derivations that will take `self`: every call below is on a temporary, so the
    // same test compiles before and after the signature change.

    /// `k / 4`: an exact binary fraction.
    fn q(k: i64) -> ExactNum {
        ExactNum::from_i64(k, P).div(&ExactNum::from_u8(4, P), P, RM)
    }

    fn eq(a: &ExactNum, b: &ExactNum) -> bool {
        matches!(a.compare(b), Some(0))
    }

    #[test]
    fn abs_characterization() {
        let third = || ExactNum::from_u8(1, P).div(&ExactNum::from_u8(3, P), 64, RM);
        assert!(eq(&q(-15).abs(), &q(15)));
        assert!(eq(&q(15).abs(), &q(15)));
        assert!(!q(-15).abs().is_negative());
        let z = ExactNum::new(64).neg().abs();
        assert!(z.is_zero() && !z.is_negative());
        assert!(INF_NEG.abs().is_inf() && INF_NEG.abs().is_positive());
        assert!(INF_POS.abs().is_inf() && INF_POS.abs().is_positive());
        for n in nans() {
            let want = ExactNum::nan(n.err());
            same_nan(&n.abs(), &want);
        }
        let t = third().neg().abs();
        assert!(t.is_positive() && t.inexact_accumulated() && t.inexact() == third().inexact());
        assert_eq!(t.mantissa_max_bit_len(), third().mantissa_max_bit_len());
        assert_eq!(t.compare(&third()), Some(0));
    }

    #[test]
    fn int_and_fract_characterization() {
        assert!(eq(&q(15).int(), &q(12)));
        assert!(eq(&q(-15).int(), &q(-12)));
        assert!(eq(&q(15).fract(), &q(3)));
        assert!(eq(&q(-15).fract(), &q(-3)));
        assert!(q(3).int().is_zero());
        assert!(eq(&q(3).fract(), &q(3)));
        assert!(eq(&q(-1).fract(), &q(-1)));
        assert!(q(16).fract().is_zero());
        assert!(eq(&q(16).int(), &q(16)));
        let big = || ExactNum::from_u8(1, P).ldexp(300, P, RM);
        assert!(big().fract().is_zero());
        assert!(eq(&big().int(), &big()));
        assert!(ExactNum::new(P).int().is_zero() && ExactNum::new(P).fract().is_zero());
        assert!(INF_POS.int().is_nan() && INF_NEG.fract().is_nan());
        for (n, m) in nans().into_iter().zip(nans()) {
            same_nan(&n.int(), &m);
        }
        for (n, m) in nans().into_iter().zip(nans()) {
            same_nan(&n.fract(), &m);
        }
        assert_eq!(
            q(23).fract().mantissa_max_bit_len(),
            q(23).mantissa_max_bit_len()
        );
    }

    #[test]
    fn round_characterization() {
        assert!(eq(&q(7).round(1, RM), &q(8)));
        assert!(eq(&q(7).round(2, RM), &q(7)));
        assert!(eq(&q(5).round(1, RM), &q(4)));
        assert!(eq(&q(-7).round(1, RM), &q(-8)));
        assert!(eq(&q(7).round(0, RoundingMode::ToZero), &q(4)));
        assert!(INF_POS.round(3, RM).is_inf() && INF_POS.round(3, RM).is_positive());
        assert!(INF_NEG.round(3, RM).is_inf() && INF_NEG.round(3, RM).is_negative());
        for (n, m) in nans().into_iter().zip(nans()) {
            same_nan(&n.round(3, RM), &m);
        }
    }

    #[test]
    fn frexp_ldexp_characterization() {
        let (m, e) = q(48).frexp();
        assert!(eq(&m, &q(3)) && e == 4);
        let (m, e) = q(-48).frexp();
        assert!(eq(&m, &q(-3)) && e == 4);
        let (m, e) = q(1).frexp();
        assert!(eq(&m, &q(2)) && e == -1);
        let (m, e) = ExactNum::new(P).frexp();
        assert!(m.is_zero() && e == 0);
        assert!(eq(&q(12).ldexp(5, P, RM), &q(384)));
        assert!(eq(&q(12).ldexp(-2, P, RM), &q(3)));
        assert!(eq(&q(-12).ldexp(1, P, RM), &q(-24)));
        assert!(ExactNum::new(P).ldexp(7, P, RM).is_zero());
        assert!(q(4).ldexp(crate::Exponent::MAX, P, RM).is_inf());
        assert!(q(-4).ldexp(crate::Exponent::MAX, P, RM).is_negative());
        let third = || ExactNum::from_u8(1, P).div(&ExactNum::from_u8(3, P), 64, RM);
        let t = third().ldexp(3, 64, RM);
        assert!(t.inexact_accumulated());
        assert!(eq(&t, &third().mul(&q(32), 64, RM)));
        // rounding to a smaller precision rounds once
        let r = ExactNum::from_u32(0xFFFF_FFFF, P).ldexp(1, 8, RoundingMode::ToZero);
        assert!(r
            .compare(&ExactNum::from_u32(0xFFFF_FFFF, P).ldexp(1, P, RM))
            .is_some_and(|c| c < 0));
    }
}

/// Characterization of `add` / `sub` when an operand is zero (the "return the other operand" shortcut that rule R
/// deletes): value, sign of zero, rounding to `p`, flags, Inf / NaN. Every call is on a temporary or a borrowed
/// second operand, so the same test compiles before and after the signature change.
#[cfg(test)]
mod add_sub_zero_tests {
    use crate::defs::RoundingMode;
    use crate::{Error, ExactNum, INF_NEG, INF_POS};
    use core::ops::Neg;

    /// All 7 modes (`None` keeps the storage precision, FIXLIST ZF-M27).
    const RMS: [RoundingMode; 7] = [
        RoundingMode::ToEven,
        RoundingMode::ToZero,
        RoundingMode::Up,
        RoundingMode::Down,
        RoundingMode::FromZero,
        RoundingMode::ToOdd,
        RoundingMode::None,
    ];

    fn zero(neg: bool) -> ExactNum {
        let z = ExactNum::new(64);
        if neg {
            z.neg()
        } else {
            z
        }
    }

    fn third(p: usize) -> ExactNum {
        ExactNum::from_u8(1, p).div(&ExactNum::from_u8(3, p), p, RoundingMode::ToEven)
    }

    /// Full-precision sum with a zero operand is the other operand, exactly. (Before the zero-aware
    /// kernel branch this returned a value with an empty mantissa, flagged inexact.)
    #[test]
    fn full_prec_with_zero_operand_is_the_other_operand() {
        for x in [
            ExactNum::from_u8(1, 64),
            ExactNum::from_u8(7, 64).neg(),
            third(64),
            third(192).neg(),
        ] {
            for neg in [false, true] {
                let sum = zero(neg).add_full_prec(&x);
                let diff = zero(neg).sub_full_prec(&x);
                let sum2 = x.add_full_prec(&zero(neg));
                assert!(sum == x, "0 + x");
                assert_eq!(sum.inexact(), x.inexact(), "0 + x flag");
                assert!(diff == x.neg_via_mul(), "0 - x");
                assert!(sum2 == x, "x + 0");
                assert_eq!(sum2.exponent(), x.exponent());
            }
        }
    }

    #[test]
    fn zero_plus_zero_sign_rule() {
        for rm in RMS {
            for (an, bn) in [(false, false), (false, true), (true, false), (true, true)] {
                let want_add = if an == bn { an } else { rm == RoundingMode::Down };
                let r = zero(an).add(&zero(bn), 64, rm);
                assert!(r.is_zero());
                assert_eq!(r.is_negative(), want_add, "{an} + {bn} {rm:?}");
                let want_sub = if an != bn { an } else { rm == RoundingMode::Down };
                let r = zero(an).sub(&zero(bn), 64, rm);
                assert!(r.is_zero());
                assert_eq!(r.is_negative(), want_sub, "{an} - {bn} {rm:?}");
            }
        }
    }

    #[test]
    fn one_zero_operand_returns_the_other_rounded_to_p() -> Result<(), crate::Error> {
        for rm in RMS {
            for p in [64, 128, 192] {
                for neg in [false, true] {
                    let x = if neg { third(192).neg() } else { third(192) };
                    // reference: the same value rounded to p by set_precision
                    let mut want = ExactNum::new(64).add(&x, 192, RoundingMode::None);
                    want.set_precision(p, rm)?;
                    for zn in [false, true] {
                        let z = zero(zn);
                        let a = ExactNum::add_ref(&x, &z, p, rm);
                        let b = ExactNum::add_ref(&z, &x, p, rm);
                        let c = ExactNum::sub_ref(&x, &z, p, rm);
                        let d = z.sub(&x, p, rm);
                        for r in [&a, &b, &c] {
                            assert_eq!(r.compare(&want), Some(0), "p={p} {rm:?} neg={neg}");
                            assert_eq!(r.mantissa_max_bit_len(), want.mantissa_max_bit_len());
                        }
                        let mut want_neg = ExactNum::new(64).sub(&x, 192, RoundingMode::None);
                        want_neg.set_precision(p, rm)?;
                        assert_eq!(d.compare(&want_neg), Some(0), "p={p} {rm:?}");
                        assert_eq!(a.is_negative(), neg);
                        assert_eq!(d.is_negative(), !neg);
                        // 192 bits of 1/3 do not fit 64 or 128 bits
                        if p < 192 {
                            assert!(a.inexact_accumulated() && b.inexact_accumulated());
                        }
                    }
                }
            }
        }
        Ok(())
    }

    #[test]
    fn zero_with_exact_operand_is_exact() {
        let x = ExactNum::from_u8(12, 64);
        for rm in RMS {
            let r = ExactNum::from_u8(12, 64).add(&zero(false), 64, rm);
            assert!(!r.inexact_accumulated());
            assert_eq!(r.compare(&x), Some(0));
            let r = zero(true).sub(&x, 64, rm);
            assert_eq!(r.compare(&x.neg_via_mul()), Some(0));
        }
    }

    #[test]
    fn zero_with_inf_and_nan() {
        let nan = ExactNum::nan(Some(Error::InvalidArgument));
        for rm in RMS {
            assert!(zero(false).add(&INF_POS, 64, rm).is_positive());
            assert!(zero(true).add(&INF_NEG, 64, rm).is_inf() && INF_NEG.is_negative());
            assert!(INF_NEG.sub(&zero(false), 64, rm).is_negative());
            assert!(zero(false).sub(&INF_POS, 64, rm).is_negative());
            assert!(zero(false).sub(&INF_POS, 64, rm).is_inf());
            let r = zero(false).add(&nan, 64, rm);
            assert!(r.is_nan() && r.err() == nan.err());
            let r = ExactNum::nan(nan.err()).sub(&zero(true), 64, rm);
            assert!(r.is_nan() && r.err() == nan.err());
        }
    }
}

/// Characterization over grids of operands: `ldexp` / `scalb` (one operand) and `add` / `sub` / `add_full_prec` /
/// `sub_full_prec` (pairs, including every zero, Inf and NaN combination). Original text: `ldexp` / `scalb` over a grid of operands (zero, normal, near both ends of the exponent
/// range), shifts, precisions and rounding modes: the digest of every result (value, sign, exponent, flags)
/// is pinned (storage representation, inline or heap, is not part of the value), so the signature change to `self`
/// must reproduce every bit. Both the `&self` and the `self` implementation give this digest.
#[cfg(test)]
mod grid_digest_tests {
    use crate::defs::{RoundingMode, EXPONENT_MAX, EXPONENT_MIN};
    use crate::{Error, ExactNum, INF_NEG, INF_POS};
    use core::hash::{Hash, Hasher};
    use core::ops::Neg;
    use std::collections::hash_map::DefaultHasher;

    /// All 7 modes. The digests pinned before ToOdd joined (Q2) hash the six others into `h`, in their old order, and
    /// ToOdd into its own new digest `h_odd`: ToOdd is nearest with ties to odd, so like ToEven it overflows to +-Inf,
    /// and its overflow cells are correct to pin. Each ToOdd cell was checked by `scripts/verify_grid_digests.py`.
    const RMS: [RoundingMode; 7] = [
        RoundingMode::None,
        RoundingMode::ToEven,
        RoundingMode::ToOdd,
        RoundingMode::ToZero,
        RoundingMode::Up,
        RoundingMode::Down,
        RoundingMode::FromZero,
    ];

    const OPERANDS: usize = 21;
    /// Operands 21 and 22 are subnormal.
    const PAIR_OPERANDS: usize = 23;

    /// Operand `i` of the grid, built fresh on every call (`ldexp` consumes it).
    fn operand(i: usize) -> ExactNum {
        let third =
            |p| ExactNum::from_u8(1, p).div(&ExactNum::from_u8(3, p), p, RoundingMode::ToEven);
        let ks = [
            EXPONENT_MIN + 3,
            EXPONENT_MIN + 70,
            EXPONENT_MIN + 200,
            EXPONENT_MAX - 3,
            EXPONENT_MAX - 70,
        ];
        match i {
            0 => ExactNum::new(64),
            1 => ExactNum::new(64).neg(),
            2 => ExactNum::from_u8(1, 64),
            3 => ExactNum::from_u8(7, 64).neg(),
            4 => third(64),
            5 => third(192).neg(),
            6 => third(320),
            7 => INF_POS,
            8 => INF_NEG,
            9 => ExactNum::nan(Some(Error::InvalidArgument)),
            10 => ExactNum::nan(None),
            21 => ExactNum::from_u8(3, 64)
                .ldexp(EXPONENT_MIN + 1, 64, RoundingMode::None)
                .ldexp(-20, 64, RoundingMode::None),
            22 => third(192)
                .ldexp(EXPONENT_MIN + 1, 192, RoundingMode::None)
                .ldexp(-100, 192, RoundingMode::None)
                .neg(),
            _ => {
                let k = ks[(i - 11) / 2];
                if (i - 11).is_multiple_of(2) {
                    ExactNum::from_u8(3, 64).ldexp(k, 64, RoundingMode::None)
                } else {
                    third(192).ldexp(k, 192, RoundingMode::None).neg()
                }
            }
        }
    }

    /// `{r:?}` without the storage representation: inline capacity and heap buffers print differently for the
    /// same words, and which one a result lives in is not part of its value.
    fn value_repr(r: &ExactNum) -> Result<String, crate::Error> {
        let d = format!("{r:?}");
        let mut out = String::new();
        let mut rest = d.as_str();
        while let Some(i) = rest.find("inner: ") {
            let (head, tail) = rest.split_at(i + "inner: ".len());
            out.push_str(head);
            if let Some(t) = tail.strip_prefix("Inline { data: [") {
                let close = t.find("], len: ").ok_or(crate::Error::InvalidArgument)?;
                let words: Vec<&str> = t[..close].split(", ").collect();
                let after = &t[close + "], len: ".len()..];
                let digits = after
                    .find(|c: char| !c.is_ascii_digit())
                    .ok_or(crate::Error::InvalidArgument)?;
                let len: usize = after[..digits]
                    .parse()
                    .map_err(|_| crate::Error::InvalidArgument)?;
                out.push_str(&format!("{:?}", &words[..len]));
                rest = &after[digits + " }".len()..];
            } else if let Some(t) = tail.strip_prefix("Heap([") {
                let close = t.find("])").ok_or(crate::Error::InvalidArgument)?;
                let words: Vec<&str> = t[..close].split(", ").collect();
                out.push_str(&format!("{words:?}"));
                rest = &t[close + "])".len()..];
            } else {
                rest = tail;
            }
        }
        out.push_str(rest);
        Ok(out)
    }

    fn digest(r: &ExactNum, h: &mut DefaultHasher) -> Result<(), Box<dyn std::error::Error>> {
        value_repr(r)?.hash(h);
        r.inexact().hash(h);
        r.inexact_accumulated().hash(h);
        Ok(())
    }

    /// `digest` that also appends the entry to `$ZF_DIGEST_DUMP/<test name>` when that variable is set: the
    /// operation, precision, mode, integer arguments, each operand (repr and inexact flag) and the result with
    /// both flags, one line per entry, for the mpmath verifier `scripts/verify_grid_digests.py`.
    fn dd(
        h: &mut DefaultHasher,
        op: &str,
        args: &[&ExactNum],
        ints: &[i128],
        p: usize,
        rm: RoundingMode,
        r: &ExactNum,
    ) -> Result<(), Box<dyn std::error::Error>> {
        if let Some(dir) = std::env::var_os("ZF_DIGEST_DUMP") {
            use std::io::Write;
            let t = std::thread::current();
            let name = t.name().map_or("main", |s| s).replace("::", ".");
            let mut line = format!("{op}\t{p}\t{rm:?}\t{ints:?}");
            for a in args {
                line.push_str(&format!("\t{}|{}", value_repr(a)?, a.inexact()));
            }
            line.push_str(&format!(
                "\t=\t{}\t{}\t{}\n",
                value_repr(r)?,
                r.inexact(),
                r.inexact_accumulated()
            ));
            std::fs::OpenOptions::new()
                .create(true)
                .append(true)
                .open(std::path::Path::new(&dir).join(name))?
                .write_all(line.as_bytes())?;
        }
        digest(r, h)
    }

    /// One digest cell for [`dd`]: the op name, its operands and integer arguments, `p`, `rm` and the result.
    #[derive(Clone, Copy)]
    struct DigestCell<'a> {
        op: &'a str,
        args: &'a [&'a ExactNum],
        ints: &'a [i128],
        p: usize,
        rm: RoundingMode,
        r: &'a ExactNum,
    }

    /// NONE-GAP F-B: a `None` result of finite operands that is +-Inf is an overflow cell, and Jeff ruled
    /// (2026-11-11 12:03 and 12:15 PM CT) that a `None` overflow saturates to +-MAX (toward zero at rp(p, 64)). Today it
    /// gives +-Inf, a known-wrong bit, so the cell is counted and left out of the digest. It is fixed red-first in the
    /// ZF-M27 PR, which re-pins this digest with the cells back in. A division by zero (or the reciprocal of zero) is a
    /// pole, not an overflow, and stays hashed. The cells are listed by dump line in
    /// `fold-pr1-162-grid-wrong-cells.tsv` (PR #39 body).
    fn dd_none_gap(
        h: &mut DefaultHasher,
        gap: &mut usize,
        cell: DigestCell<'_>,
    ) -> Result<(), Box<dyn std::error::Error>> {
        let DigestCell {
            op,
            args,
            ints,
            p,
            rm,
            r,
        } = cell;
        let finite = args.iter().all(|a| !a.is_inf() && !a.is_nan());
        let pole = (op == "div" && args.get(1).is_some_and(|d| d.is_zero()))
            || (op == "reciprocal" && args.first().is_some_and(|d| d.is_zero()));
        if rm == RoundingMode::None && r.is_inf() && finite && !pole {
            *gap += 1;
            return Ok(());
        }
        dd(h, op, args, ints, p, rm, r)
    }

    /// An overflow in a toward-zero direction: +-Inf where the 12:15 PM CT ruling (Jeff, 2026-11-11) gives +-MAX. That is
    /// None and ToZero either way, Down for +overflow and Up for -overflow (M27-TZ/UD). The caller rules out poles.
    fn tz_overflow(rm: RoundingMode, r: &ExactNum) -> bool {
        r.is_inf()
            && match rm {
                RoundingMode::None | RoundingMode::ToZero => true,
                RoundingMode::Down => r.is_positive(),
                RoundingMode::Up => r.is_negative(),
                _ => false,
            }
    }

    /// A known-wrong cell of a held finding (queued as a ZF-M27 exception, or reported for an id): counted in `held`
    /// and left out of the pinned digest, so the pin does not hold wrong bits. The fix puts the cell back, red first.
    /// The cell ids (dump lines) are listed in the PR #39 body.
    fn dd_held(
        h: &mut DefaultHasher,
        held: &mut usize,
        wrong: bool,
        cell: DigestCell<'_>,
    ) -> Result<(), Box<dyn std::error::Error>> {
        let DigestCell {
            op,
            args,
            ints,
            p,
            rm,
            r,
        } = cell;
        if wrong {
            *held += 1;
            return Ok(());
        }
        dd(h, op, args, ints, p, rm, r)
    }

    #[test]
    fn ldexp_and_scalb_grid_digest() -> Result<(), Box<dyn std::error::Error>> {
        let shifts = [
            0,
            1,
            -1,
            5,
            -64,
            64,
            -200,
            200,
            1 << 20,
            -(1 << 20),
            EXPONENT_MAX / 2,
            EXPONENT_MIN / 2,
            EXPONENT_MAX,
            EXPONENT_MIN,
            EXPONENT_MAX - 1,
            EXPONENT_MIN + 1,
        ];
        let mut h = DefaultHasher::new();
        let mut h_odd = DefaultHasher::new();
        let mut count = 0usize;
        let mut gap = 0usize;
        for i in 0..OPERANDS {
            for n in shifts {
                for p in [1usize, 53, 64, 65, 128, 192, 200] {
                    for rm in RMS {
                        let hh = if rm == RoundingMode::ToOdd { &mut h_odd } else { &mut h };
                        dd_none_gap(
                            &mut *hh,
                            &mut gap,
                            DigestCell {
                                op: "ldexp",
                                args: &[&operand(i)],
                                ints: &[i128::from(n)],
                                p,
                                rm,
                                r: &operand(i).ldexp(n, p, rm),
                            },
                        )?;
                        dd_none_gap(
                            &mut *hh,
                            &mut gap,
                            DigestCell {
                                op: "ldexp",
                                args: &[&operand(i)],
                                ints: &[i128::from(n)],
                                p,
                                rm,
                                r: &operand(i).scalb(n, p, rm),
                            },
                        )?;
                        count += 2;
                    }
                }
            }
        }
        assert_eq!(count, OPERANDS * 16 * 7 * RMS.len() * 2);
        println!("ldexp grid digest = {}", h.finish());
        // NONE-GAP F-B: the None overflow cells (+-Inf where the ruling is +-MAX) are not hashed (ZF-M27)
        assert_eq!(gap, 378);
        // Re-pinned (F9a-4): was 1_196_293_272_222_150_608, with the None overflow cells in (NONE-GAP F-B).
        println!(
            "ldexp_and_scalb_grid_digest ToOdd digest = {}",
            h_odd.finish()
        );
        // New ToOdd digest (F9a-5), every cell checked against the oracle (fold-pr1-168)
        assert_eq!(h_odd.finish(), 3_256_206_381_344_692_312);
        assert_eq!(h.finish(), 14_437_472_841_843_974_673);
        Ok(())
    }

    #[test]
    fn round_grid_digest() -> Result<(), Box<dyn std::error::Error>> {
        // 2^40 on a 64-bit target (the pinned digest); the same distance from the top of a narrower `usize`.
        let huge = 1usize << (usize::BITS - 24);
        let positions = [0usize, 1, 5, 63, 64, 65, 100, 200, 1 << 20, huge, usize::MAX / 2];
        let mut h = DefaultHasher::new();
        let mut h_odd = DefaultHasher::new();
        let mut count = 0usize;
        for i in 0..OPERANDS {
            for n in positions {
                for rm in RMS {
                    let hh = if rm == RoundingMode::ToOdd { &mut h_odd } else { &mut h };
                    dd(
                        &mut *hh,
                        "round",
                        &[&operand(i)],
                        &[i128::try_from(n)?],
                        0,
                        rm,
                        &operand(i).round(n, rm),
                    )?;
                    count += 1;
                }
            }
        }
        assert_eq!(count, OPERANDS * 11 * RMS.len());
        println!("round grid digest = {}", h.finish());
        // pinned on a 64-bit target; a narrower `usize` has a different position grid
        if cfg!(target_pointer_width = "64") {
            println!("round_grid_digest ToOdd digest = {}", h_odd.finish());
            // New ToOdd digest (F9a-5), every cell checked against the oracle (fold-pr1-168)
            assert_eq!(h_odd.finish(), 6_694_869_305_830_813_196);
            assert_eq!(h.finish(), 10_921_324_020_573_550_304);
        }
        Ok(())
    }

    /// The `+` and `-` operators on every combination of owned and borrowed operands that exists.
    #[test]
    fn operator_grid_digest() -> Result<(), Box<dyn std::error::Error>> {
        let mut h = DefaultHasher::new();
        let mut count = 0usize;
        for i in 0..PAIR_OPERANDS {
            for j in 0..PAIR_OPERANDS {
                dd(
                    &mut h,
                    "op+",
                    &[&operand(i), &operand(j)],
                    &[],
                    0,
                    RoundingMode::ToEven,
                    &(&operand(i) + operand(j)),
                )?;
                dd(
                    &mut h,
                    "op+",
                    &[&operand(i), &operand(j)],
                    &[],
                    0,
                    RoundingMode::ToEven,
                    &(operand(i) + &operand(j)),
                )?;
                dd(
                    &mut h,
                    "op+",
                    &[&operand(i), &operand(j)],
                    &[],
                    0,
                    RoundingMode::ToEven,
                    &(operand(i) + operand(j)),
                )?;
                dd(
                    &mut h,
                    "op-",
                    &[&operand(i), &operand(j)],
                    &[],
                    0,
                    RoundingMode::ToEven,
                    &(&operand(i) - operand(j)),
                )?;
                dd(
                    &mut h,
                    "op-",
                    &[&operand(i), &operand(j)],
                    &[],
                    0,
                    RoundingMode::ToEven,
                    &(operand(i) - &operand(j)),
                )?;
                dd(
                    &mut h,
                    "op-",
                    &[&operand(i), &operand(j)],
                    &[],
                    0,
                    RoundingMode::ToEven,
                    &(operand(i) - operand(j)),
                )?;
                count += 6;
            }
        }
        assert_eq!(count, PAIR_OPERANDS * PAIR_OPERANDS * 6);
        println!("operator grid digest = {}", h.finish());
        assert_eq!(h.finish(), 17_513_242_264_762_901_032);
        Ok(())
    }

    /// `ExactComplex::add` and `sub` over parts that include zeros, Inf, NaN, inexact and subnormal values.
    #[test]
    fn complex_add_sub_grid_digest() -> Result<(), Box<dyn std::error::Error>> {
        use crate::ExactComplex;
        const COP: &str = "cplx_as";
        let parts = [0usize, 1, 3, 4, 5, 7, 9, 21];
        let mut h = DefaultHasher::new();
        let mut h_odd = DefaultHasher::new();
        let mut count = 0usize;
        for a in parts {
            for b in parts {
                for c in parts {
                    for d in parts {
                        for p in [1usize, 64, 128] {
                            for rm in RMS {
                                let hh =
                                    if rm == RoundingMode::ToOdd { &mut h_odd } else { &mut h };
                                let z1 = || ExactComplex::new(operand(a), operand(b));
                                let z2 = || ExactComplex::new(operand(c), operand(d));
                                for (k, r) in [z1().add(&z2(), p, rm), z1().sub(&z2(), p, rm)]
                                    .into_iter()
                                    .enumerate()
                                {
                                    dd(
                                        &mut *hh,
                                        COP,
                                        &[&operand(a), &operand(b), &operand(c), &operand(d)],
                                        &[i128::try_from(k)?, 0],
                                        p,
                                        rm,
                                        r.re(),
                                    )?;
                                    dd(
                                        &mut *hh,
                                        COP,
                                        &[&operand(a), &operand(b), &operand(c), &operand(d)],
                                        &[i128::try_from(k)?, 1],
                                        p,
                                        rm,
                                        r.im(),
                                    )?;
                                    count += 1;
                                }
                            }
                        }
                    }
                }
            }
        }
        assert_eq!(count, 8 * 8 * 8 * 8 * 3 * RMS.len() * 2);
        println!("complex add/sub grid digest = {}", h.finish());
        println!(
            "complex_add_sub_grid_digest ToOdd digest = {}",
            h_odd.finish()
        );
        // New ToOdd digest (F9a-5), every cell checked against the oracle (fold-pr1-168)
        assert_eq!(h_odd.finish(), 6_151_091_260_857_281_420);
        assert_eq!(h.finish(), 18_040_698_040_155_693_760);
        Ok(())
    }

    /// `ExactNum::add_ref` / `sub_ref` (both operands borrowed) hash to the same digest as the
    /// `add`/`sub` grid pinned on the pre-rule-R code (`add_sub_grid_digest`): same grid, same order.
    #[test]
    fn add_ref_sub_ref_grid_digest() -> Result<(), Box<dyn std::error::Error>> {
        let mut h = DefaultHasher::new();
        let mut h_odd = DefaultHasher::new();
        let mut count = 0usize;
        for i in 0..PAIR_OPERANDS {
            for j in 0..PAIR_OPERANDS {
                for p in [1usize, 53, 64, 65, 128, 192, 200] {
                    for rm in RMS {
                        let hh = if rm == RoundingMode::ToOdd { &mut h_odd } else { &mut h };
                        dd(
                            &mut *hh,
                            "add",
                            &[&operand(i), &operand(j)],
                            &[],
                            p,
                            rm,
                            &ExactNum::add_ref(&operand(i), &operand(j), p, rm),
                        )?;
                        dd(
                            &mut *hh,
                            "sub",
                            &[&operand(i), &operand(j)],
                            &[],
                            p,
                            rm,
                            &ExactNum::sub_ref(&operand(i), &operand(j), p, rm),
                        )?;
                        count += 2;
                    }
                }
                let (ei, ej) = (operand(i).exponent(), operand(j).exponent());
                let near = match (ei, ej) {
                    (Some(a), Some(b)) => a.abs_diff(b) < 4096,
                    _ => true,
                };
                if near {
                    dd(
                        &mut h,
                        "add_full",
                        &[&operand(i), &operand(j)],
                        &[],
                        0,
                        RoundingMode::None,
                        &operand(i).add_full_prec(&operand(j)),
                    )?;
                    dd(
                        &mut h,
                        "sub_full",
                        &[&operand(i), &operand(j)],
                        &[],
                        0,
                        RoundingMode::None,
                        &operand(i).sub_full_prec(&operand(j)),
                    )?;
                    count += 2;
                }
            }
        }
        assert_eq!(count, 52_436);
        println!(
            "add_ref_sub_ref_grid_digest ToOdd digest = {}",
            h_odd.finish()
        );
        // New ToOdd digest (F9a-5), every cell checked against the oracle (fold-pr1-168)
        assert_eq!(h_odd.finish(), 5_924_280_179_230_656_575);
        assert_eq!(h.finish(), 8_129_670_429_050_627_241);
        Ok(())
    }

    /// `ExactComplex::add_ref` / `sub_ref` against the complex add/sub grid pinned on the old code.
    #[test]
    fn complex_add_ref_sub_ref_grid_digest() -> Result<(), Box<dyn std::error::Error>> {
        use crate::ExactComplex;
        const COP: &str = "cplx_as";
        let parts = [0usize, 1, 3, 4, 5, 7, 9, 21];
        let mut h = DefaultHasher::new();
        let mut h_odd = DefaultHasher::new();
        let mut count = 0usize;
        for a in parts {
            for b in parts {
                for c in parts {
                    for d in parts {
                        for p in [1usize, 64, 128] {
                            for rm in RMS {
                                let hh =
                                    if rm == RoundingMode::ToOdd { &mut h_odd } else { &mut h };
                                let z1 = ExactComplex::new(operand(a), operand(b));
                                let z2 = ExactComplex::new(operand(c), operand(d));
                                for (k, r) in [
                                    ExactComplex::add_ref(&z1, &z2, p, rm),
                                    ExactComplex::sub_ref(&z1, &z2, p, rm),
                                ]
                                .into_iter()
                                .enumerate()
                                {
                                    dd(
                                        &mut *hh,
                                        COP,
                                        &[&operand(a), &operand(b), &operand(c), &operand(d)],
                                        &[i128::try_from(k)?, 0],
                                        p,
                                        rm,
                                        r.re(),
                                    )?;
                                    dd(
                                        &mut *hh,
                                        COP,
                                        &[&operand(a), &operand(b), &operand(c), &operand(d)],
                                        &[i128::try_from(k)?, 1],
                                        p,
                                        rm,
                                        r.im(),
                                    )?;
                                    count += 1;
                                }
                            }
                        }
                    }
                }
            }
        }
        assert_eq!(count, 8 * 8 * 8 * 8 * 3 * RMS.len() * 2);
        println!(
            "complex_add_ref_sub_ref_grid_digest ToOdd digest = {}",
            h_odd.finish()
        );
        // New ToOdd digest (F9a-5), every cell checked against the oracle (fold-pr1-168)
        assert_eq!(h_odd.finish(), 6_151_091_260_857_281_420);
        assert_eq!(h.finish(), 18_040_698_040_155_693_760);
        Ok(())
    }

    #[test]
    fn add_sub_grid_digest() -> Result<(), Box<dyn std::error::Error>> {
        let mut h = DefaultHasher::new();
        let mut h_odd = DefaultHasher::new();
        let mut count = 0usize;
        for i in 0..PAIR_OPERANDS {
            for j in 0..PAIR_OPERANDS {
                for p in [1usize, 53, 64, 65, 128, 192, 200] {
                    for rm in RMS {
                        let hh = if rm == RoundingMode::ToOdd { &mut h_odd } else { &mut h };
                        dd(
                            &mut *hh,
                            "add",
                            &[&operand(i), &operand(j)],
                            &[],
                            p,
                            rm,
                            &operand(i).add(&operand(j), p, rm),
                        )?;
                        dd(
                            &mut *hh,
                            "sub",
                            &[&operand(i), &operand(j)],
                            &[],
                            p,
                            rm,
                            &operand(i).sub(&operand(j), p, rm),
                        )?;
                        count += 2;
                    }
                }
                // full precision of operands 2^32 apart would need a 2^32-bit mantissa
                let (ei, ej) = (operand(i).exponent(), operand(j).exponent());
                let near = match (ei, ej) {
                    (Some(a), Some(b)) => a.abs_diff(b) < 4096,
                    _ => true,
                };
                if near {
                    dd(
                        &mut h,
                        "add_full",
                        &[&operand(i), &operand(j)],
                        &[],
                        0,
                        RoundingMode::None,
                        &operand(i).add_full_prec(&operand(j)),
                    )?;
                    dd(
                        &mut h,
                        "sub_full",
                        &[&operand(i), &operand(j)],
                        &[],
                        0,
                        RoundingMode::None,
                        &operand(i).sub_full_prec(&operand(j)),
                    )?;
                    count += 2;
                }
            }
        }
        assert_eq!(count, 52_436);
        println!("add/sub grid digest = {}", h.finish());
        // Differs from the digest pinned on the pre-kernel-branch code in exactly 40 results: full-precision
        // sums with a zero operand (see `full_prec_with_zero_operand_is_the_other_operand`).
        println!("add_sub_grid_digest ToOdd digest = {}", h_odd.finish());
        // New ToOdd digest (F9a-5), every cell checked against the oracle (fold-pr1-168)
        assert_eq!(h_odd.finish(), 5_924_280_179_230_656_575);
        assert_eq!(h.finish(), 8_129_670_429_050_627_241);
        Ok(())
    }

    /// `mul` and `div` over every pair of grid operands, all precisions and rounding modes. Pinned on the
    /// code before `mul`/`div` took `self` and before `mul_ref`/`div_ref` existed.
    #[test]
    fn mul_div_grid_digest() -> Result<(), Box<dyn std::error::Error>> {
        let mut h = DefaultHasher::new();
        let mut h_odd = DefaultHasher::new();
        let mut count = 0usize;
        let mut gap = 0usize;
        let mut held_fb_full = 0usize;
        for i in 0..PAIR_OPERANDS {
            for j in 0..PAIR_OPERANDS {
                for p in [1usize, 53, 64, 65, 128, 192, 200] {
                    for rm in RMS {
                        let hh = if rm == RoundingMode::ToOdd { &mut h_odd } else { &mut h };
                        dd_none_gap(
                            &mut *hh,
                            &mut gap,
                            DigestCell {
                                op: "mul",
                                args: &[&operand(i), &operand(j)],
                                ints: &[],
                                p,
                                rm,
                                r: &operand(i).mul(&operand(j), p, rm),
                            },
                        )?;
                        dd_none_gap(
                            &mut *hh,
                            &mut gap,
                            DigestCell {
                                op: "div",
                                args: &[&operand(i), &operand(j)],
                                ints: &[],
                                p,
                                rm,
                                r: &operand(i).div(&operand(j), p, rm),
                            },
                        )?;
                        count += 2;
                    }
                }
                // NONE-GAP F-B (F9d-17): `mul_full_prec` always runs in None, so a true overflow gives +-Inf
                // where the 12:03 / 12:15 PM CT rulings give +-MAX (ZF-M27). Counted in `held_fb_full`, not hashed.
                dd_none_gap(
                    &mut h,
                    &mut held_fb_full,
                    DigestCell {
                        op: "mul_full",
                        args: &[&operand(i), &operand(j)],
                        ints: &[],
                        p: 0,
                        rm: RoundingMode::None,
                        r: &operand(i).mul_full_prec(&operand(j)),
                    },
                )?;
                count += 1;
            }
        }
        assert_eq!(
            count,
            PAIR_OPERANDS * PAIR_OPERANDS * (7 * RMS.len() * 2 + 1)
        );
        println!("mul/div grid digest = {}", h.finish());
        // NONE-GAP F-B: the None overflow cells (+-Inf where the ruling is +-MAX) are not hashed (ZF-M27)
        assert_eq!(gap, 448);
        // NONE-GAP F-B (F9d-17): the 18 `mul_full_prec` true-overflow cells (+-Inf, ruling +-MAX) are not hashed
        assert_eq!(held_fb_full, 18);
        // Re-pinned (F9a-4): was 8_827_555_224_262_690_728, with the None overflow cells in (NONE-GAP F-B).
        println!("mul_div_grid_digest ToOdd digest = {}", h_odd.finish());
        // New ToOdd digest (F9a-5), every cell checked against the oracle (fold-pr1-168)
        assert_eq!(h_odd.finish(), 14_444_849_080_303_762_465);
        // Re-pinned (F9d-17): was 6_854_509_046_823_660_977, with the 18 `mul_full_prec` None-overflow cells in.
        assert_eq!(h.finish(), 12_397_414_023_097_760_287);
        Ok(())
    }

    /// `ExactComplex::mul` and `div` over parts that include zeros, Inf, NaN, inexact and subnormal values.
    #[test]
    fn complex_mul_div_grid_digest() -> Result<(), Box<dyn std::error::Error>> {
        use crate::ExactComplex;
        const COP: &str = "cplx_md";
        let parts = [0usize, 1, 3, 4, 5, 7, 9, 21];
        let mut h = DefaultHasher::new();
        let mut count = 0usize;
        let mut held = 0usize;
        let mut held_f18 = 0usize;
        let mut held_spur = 0usize;
        let mut held_tzud = 0usize;
        // F-25: complex cancellation. Cells (1-based position in this loop) whose part is not the correctly rounded
        // value against an exact rational oracle (`scripts/gen_grid_held_cells.py`), per mode in `RMS` order.
        const F25_NORMAL: &[u32] = &include!("grid_held/f25_normal.in");
        // F-25, subnormal range: true value below 2^(EXPONENT_MIN - 1), library part not the correctly rounded value on
        // the gradual grid 2^(EXPONENT_MIN - p), and wrong under the ruled target contract (P20 / UFL-01, no subnormals).
        const F25_SUBNORMAL: &[u32] = &include!("grid_held/f25_subnormal.in");
        let mut cell = 0u32;
        let mut held_f25n = [0usize; 7];
        let mut held_f25s = [0usize; 7];
        for a in parts {
            for b in parts {
                for c in parts {
                    for d in parts {
                        for p in [1usize, 64, 128] {
                            for rm in RMS {
                                // HELD F-18 (N-3): (0 + s i) / (0 + s i), s subnormal, gives NaN, not 1, in every
                                // mode, and the ToOdd cells are not checked (no single-rounding oracle for complex
                                // mul/div). ToOdd gets its own digest after the ZF-M27 fix.
                                if rm == RoundingMode::ToOdd {
                                    continue;
                                }
                                let hh = &mut h;
                                let z1 = || ExactComplex::new(operand(a), operand(b));
                                let z2 = || ExactComplex::new(operand(c), operand(d));
                                for (k, r) in [z1().mul(&z2(), p, rm), z1().div(&z2(), p, rm)]
                                    .into_iter()
                                    .enumerate()
                                {
                                    let x = [operand(a), operand(b), operand(c), operand(d)];
                                    let finite = x.iter().all(|v| !v.is_inf() && !v.is_nan());
                                    let div_nonzero = k == 1 && !(x[2].is_zero() && x[3].is_zero());
                                    for (part, v) in [r.re(), r.im()].into_iter().enumerate() {
                                        cell += 1;
                                        // F-18 (N-3): a quotient of finite parts by a nonzero divisor with a subnormal
                                        // part (operand 21) is NaN(InvalidArgument), not the quotient.
                                        let f18 = div_nonzero && finite && v.is_nan();
                                        // Spurious overflow (finding id pending): re of (1/3 - i/3) / (s + s i) and of
                                        // (-1/3 + i/3) / (s + s i) is about 2^(EXPONENT_MAX - 50), finite, but +-Inf.
                                        let spur = div_nonzero
                                            && finite
                                            && v.is_inf()
                                            && part == 0
                                            && matches!((a, b), (4, 5) | (5, 4))
                                            && c == 21
                                            && d == 21;
                                        held_f18 += usize::from(f18);
                                        // NONE-GAP F-B / M27-TZ/UD: an overflow of finite parts (not a division by zero)
                                        // in a toward-zero direction is +-Inf where the 12:15 PM CT ruling is +-MAX.
                                        let tzud = finite
                                            && (k == 0 || div_nonzero)
                                            && !spur
                                            && tz_overflow(rm, v);
                                        held_spur += usize::from(spur);
                                        held_tzud += usize::from(tzud);
                                        // F-25 (complex cancellation): a finite part that is not the correctly rounded
                                        // value, e.g. im of (-7 - 7i)(1/3 - i/3) at p = 1 is -6.3e-20, but Up gives 2.
                                        let f25n = F25_NORMAL.binary_search(&cell).is_ok();
                                        let f25s = F25_SUBNORMAL.binary_search(&cell).is_ok();
                                        assert!(!(f25n && f25s));
                                        let f25 = f25n || f25s;
                                        assert!(
                                            !f25 || (finite
                                                && !v.is_nan()
                                                && !v.is_inf()
                                                && !(f18 || tzud))
                                        );
                                        if f25 {
                                            let m =
                                                RMS.iter().position(|&q| q == rm).ok_or("mode")?;
                                            if f25n {
                                                held_f25n[m] += 1;
                                            } else {
                                                held_f25s[m] += 1;
                                            }
                                        }
                                        dd_held(
                                            &mut *hh,
                                            &mut held,
                                            f18 || spur || tzud || f25,
                                            DigestCell {
                                                op: COP,
                                                args: &[&x[0], &x[1], &x[2], &x[3]],
                                                ints: &[i128::try_from(k)?, i128::try_from(part)?],
                                                p,
                                                rm,
                                                r: v,
                                            },
                                        )?;
                                    }
                                    count += 1;
                                }
                            }
                        }
                    }
                }
            }
        }
        assert_eq!(count, 8 * 8 * 8 * 8 * 3 * (RMS.len() - 1) * 2);
        // F-18 (N-3, ZF-M27): the NaN quotients of finite parts by a nonzero divisor are not hashed (495 per mode)
        assert_eq!(held_f18, 495 * (RMS.len() - 1));
        // Spurious overflow (finding id pending): the finite re parts given as +-Inf are not hashed (6 per mode)
        assert_eq!(held_spur, 6 * (RMS.len() - 1));
        // NONE-GAP F-B / M27-TZ/UD (ZF-M27): None 579, ToZero 579, Up 342 (-overflow), Down 237 (+overflow)
        assert_eq!(held_tzud, 579 + 579 + 342 + 237);
        // F-25 (ZF-M27): normal-range cancellation cells, None, ToEven, ToOdd, ToZero, Up, Down, FromZero
        assert_eq!(held_f25n, [488, 128, 0, 406, 937, 894, 468]);
        // F-25 (ZF-M27): subnormal-range cells, None, ToEven, ToOdd, ToZero, Up, Down, FromZero. 1158 are outside the
        // interval any grid allows; 60 more (Up 18, Down 8, FromZero 34; p = 64 and 128) overshoot the gradual-grid value
        // by one grid unit (each product is rounded before the sum) and are also wrong under P20 / UFL-01.
        assert_eq!(held_f25s, [64, 0, 0, 44, 447, 408, 255]);
        assert_eq!(cell, 294_912);
        assert_eq!(
            held,
            held_f18
                + held_spur
                + held_tzud
                + held_f25n.iter().sum::<usize>()
                + held_f25s.iter().sum::<usize>()
        );
        println!("complex mul/div grid digest = {}", h.finish());
        // Re-pinned (F9d-8): was 11_266_967_239_943_518_429, with the 2970 F-18 NaN cells in.
        // Re-pinned (F9d-9): was 5_139_542_158_601_803_449, with the 36 spurious-overflow cells in.
        // Re-pinned (F9d-10): was 4_063_330_108_896_008_404, with the 1737 toward-zero overflow cells in.
        // Re-pinned (F9d-12): was 3_646_187_200_225_722_925, with the 3321 F-25 normal-range cancellation cells in.
        // Re-pinned (F9d-13): was 15_402_253_497_317_085_552, with the 1158 F-25 subnormal-range cells in.
        // Re-pinned (F9d-15): was 16_907_990_978_326_668_517, with the 60 F-25 subnormal-range cells one gradual grid
        // unit off in.
        // Re-pinned (Tier 1 ZF-18 c.mul): was 9_830_385_385_956_693_375. Directed modes form the four products exactly
        // and round each part once (3400 cells change, every one checked against the exact single-rounding model, none
        // worse than before); a product of nonzero operands that underflows keeps the per-product rounding.
        assert_eq!(h.finish(), 518_216_661_662_630_842);
        Ok(())
    }

    /// `ExactNum::mul_ref` / `div_ref` (both operands borrowed) against the digest pinned on the old code.
    #[test]
    fn mul_ref_div_ref_grid_digest() -> Result<(), Box<dyn std::error::Error>> {
        let mut h = DefaultHasher::new();
        let mut h_odd = DefaultHasher::new();
        let mut count = 0usize;
        let mut gap = 0usize;
        let mut held_fb_full = 0usize;
        for i in 0..PAIR_OPERANDS {
            for j in 0..PAIR_OPERANDS {
                for p in [1usize, 53, 64, 65, 128, 192, 200] {
                    for rm in RMS {
                        let hh = if rm == RoundingMode::ToOdd { &mut h_odd } else { &mut h };
                        dd_none_gap(
                            &mut *hh,
                            &mut gap,
                            DigestCell {
                                op: "mul",
                                args: &[&operand(i), &operand(j)],
                                ints: &[],
                                p,
                                rm,
                                r: &ExactNum::mul_ref(&operand(i), &operand(j), p, rm),
                            },
                        )?;
                        dd_none_gap(
                            &mut *hh,
                            &mut gap,
                            DigestCell {
                                op: "div",
                                args: &[&operand(i), &operand(j)],
                                ints: &[],
                                p,
                                rm,
                                r: &ExactNum::div_ref(&operand(i), &operand(j), p, rm),
                            },
                        )?;
                        count += 2;
                    }
                }
                // NONE-GAP F-B (F9d-17): `mul_full_prec` always runs in None, so a true overflow gives +-Inf
                // where the 12:03 / 12:15 PM CT rulings give +-MAX (ZF-M27). Counted in `held_fb_full`, not hashed.
                dd_none_gap(
                    &mut h,
                    &mut held_fb_full,
                    DigestCell {
                        op: "mul_full",
                        args: &[&operand(i), &operand(j)],
                        ints: &[],
                        p: 0,
                        rm: RoundingMode::None,
                        r: &operand(i).mul_full_prec(&operand(j)),
                    },
                )?;
                count += 1;
            }
        }
        assert_eq!(
            count,
            PAIR_OPERANDS * PAIR_OPERANDS * (7 * RMS.len() * 2 + 1)
        );
        // NONE-GAP F-B: the None overflow cells (+-Inf where the ruling is +-MAX) are not hashed (ZF-M27)
        assert_eq!(gap, 448);
        // NONE-GAP F-B (F9d-17): the 18 `mul_full_prec` true-overflow cells (+-Inf, ruling +-MAX) are not hashed
        assert_eq!(held_fb_full, 18);
        // Re-pinned (F9a-4): was 8_827_555_224_262_690_728, with the None overflow cells in (NONE-GAP F-B).
        println!(
            "mul_ref_div_ref_grid_digest ToOdd digest = {}",
            h_odd.finish()
        );
        // New ToOdd digest (F9a-5), every cell checked against the oracle (fold-pr1-168)
        assert_eq!(h_odd.finish(), 14_444_849_080_303_762_465);
        // Re-pinned (F9d-17): was 6_854_509_046_823_660_977, with the 18 `mul_full_prec` None-overflow cells in.
        assert_eq!(h.finish(), 12_397_414_023_097_760_287);
        Ok(())
    }

    /// Squares through `mul_ref(&x, &x)`: the 23 grid operands (NaN of both kinds, +-Inf, +-0, the subnormal
    /// band, the exponent extremes) at 9 precisions in every mode: the six pinned before ToOdd in `h`, ToOdd in its own
    /// digest. Pinned on the code before `sqr` existed; `sqr_grid_digest` below must hash to the same values.
    #[test]
    fn square_via_mul_ref_grid_digest() -> Result<(), Box<dyn std::error::Error>> {
        let mut h = DefaultHasher::new();
        let mut h_odd = DefaultHasher::new();
        let mut count = 0usize;
        let mut gap = 0usize;
        for i in 0..PAIR_OPERANDS {
            for p in [1usize, 24, 53, 64, 65, 128, 192, 200, 320] {
                for rm in RMS {
                    let hh = if rm == RoundingMode::ToOdd { &mut h_odd } else { &mut h };
                    let x = operand(i);
                    dd_none_gap(
                        &mut *hh,
                        &mut gap,
                        DigestCell {
                            op: "sqr",
                            args: &[&x],
                            ints: &[],
                            p,
                            rm,
                            r: &ExactNum::mul_ref(&x, &x, p, rm),
                        },
                    )?;
                    count += 1;
                }
            }
        }
        assert_eq!(count, PAIR_OPERANDS * 9 * RMS.len());
        println!("square grid digest = {}", h.finish());
        // NONE-GAP F-B: the None overflow cells (+-Inf where the ruling is +-MAX) are not hashed (ZF-M27)
        assert_eq!(gap, 36);
        // Re-pinned (F9a-4): was 17_269_539_713_433_390_012, with the None overflow cells in (NONE-GAP F-B).
        println!(
            "square_via_mul_ref_grid_digest ToOdd digest = {}",
            h_odd.finish()
        );
        // New ToOdd digest (F9a-5), every cell checked against the oracle (fold-pr1-168)
        assert_eq!(h_odd.finish(), 6_177_630_421_833_126_124);
        assert_eq!(h.finish(), 6_265_526_590_754_367_528);
        Ok(())
    }

    /// `ExactNum::sqr(&x, p, rm)` against the digest pinned on `mul_ref(&x, &x, p, rm)`: value, sign of zero,
    /// both inexact flags, `op_inexact`, NaN error kind, Inf, subnormal results.
    #[test]
    fn sqr_grid_digest() -> Result<(), Box<dyn std::error::Error>> {
        let mut h = DefaultHasher::new();
        let mut h_odd = DefaultHasher::new();
        let mut count = 0usize;
        let mut gap = 0usize;
        for i in 0..PAIR_OPERANDS {
            for p in [1usize, 24, 53, 64, 65, 128, 192, 200, 320] {
                for rm in RMS {
                    let hh = if rm == RoundingMode::ToOdd { &mut h_odd } else { &mut h };
                    dd_none_gap(
                        &mut *hh,
                        &mut gap,
                        DigestCell {
                            op: "sqr",
                            args: &[&operand(i)],
                            ints: &[],
                            p,
                            rm,
                            r: &operand(i).sqr(p, rm),
                        },
                    )?;
                    count += 1;
                }
            }
        }
        assert_eq!(count, PAIR_OPERANDS * 9 * RMS.len());
        // NONE-GAP F-B: the None overflow cells (+-Inf where the ruling is +-MAX) are not hashed (ZF-M27)
        assert_eq!(gap, 36);
        // Re-pinned (F9a-4): was 17_269_539_713_433_390_012, with the None overflow cells in (NONE-GAP F-B).
        println!("sqr_grid_digest ToOdd digest = {}", h_odd.finish());
        // New ToOdd digest (F9a-5), every cell checked against the oracle (fold-pr1-168)
        assert_eq!(h_odd.finish(), 6_177_630_421_833_126_124);
        assert_eq!(h.finish(), 6_265_526_590_754_367_528);
        Ok(())
    }

    /// Layer 0a pin: the trigonometric and hyperbolic kernels (argument reduction / restoration included),
    /// hashed over the operand grid (NaN kinds, infinities, zeros, subnormals and a few large arguments),
    /// recorded on the code that still copied the working value. A refactor that consumes `self` must keep it.
    #[test]
    fn trig_hyperbolic_grid_digest() -> Result<(), Box<dyn std::error::Error>> {
        let mut cc = crate::Consts::new()?;
        let extra = |k: usize| match k {
            0 => ExactNum::from_u32(100_000, 64),
            1 => ExactNum::from_u8(5, 64).ldexp(-9, 64, RoundingMode::None),
            2 => ExactNum::from_u8(3, 192)
                .ldexp(6, 192, RoundingMode::None)
                .neg(),
            _ => ExactNum::from_u8(1, 64)
                .div(&ExactNum::from_u8(7, 64), 64, RoundingMode::ToEven)
                .ldexp(-4, 64, RoundingMode::None),
        };
        let mut h = DefaultHasher::new();
        let mut h_odd = DefaultHasher::new();
        let mut count = 0usize;
        let mut held_f16 = 0usize;
        for i in (0..11).chain(21..23).chain(100..104) {
            for p in [53usize, 128, 200] {
                for rm in RMS {
                    let hh = if rm == RoundingMode::ToOdd { &mut h_odd } else { &mut h };
                    let x = || if i < 100 { operand(i) } else { extra(i - 100) };
                    dd(
                        &mut *hh,
                        "sin",
                        &[&x()],
                        &[],
                        p,
                        rm,
                        &x().sin(p, rm, &mut cc),
                    )?;
                    dd(
                        &mut *hh,
                        "cos",
                        &[&x()],
                        &[],
                        p,
                        rm,
                        &x().cos(p, rm, &mut cc),
                    )?;
                    dd(
                        &mut *hh,
                        "tan",
                        &[&x()],
                        &[],
                        p,
                        rm,
                        &x().tan(p, rm, &mut cc),
                    )?;
                    dd(
                        &mut *hh,
                        "atan",
                        &[&x()],
                        &[],
                        p,
                        rm,
                        &x().atan(p, rm, &mut cc),
                    )?;
                    dd(
                        &mut *hh,
                        "sinh",
                        &[&x()],
                        &[],
                        p,
                        rm,
                        &x().sinh(p, rm, &mut cc),
                    )?;
                    dd(
                        &mut *hh,
                        "cosh",
                        &[&x()],
                        &[],
                        p,
                        rm,
                        &x().cosh(p, rm, &mut cc),
                    )?;
                    let t = x().tanh(p, rm, &mut cc);
                    // F-16 (N-1): under None, tanh of a large argument (1e5, -192) is exactly +-1 flagged inexact;
                    // |tanh| < 1, so toward zero at rp(p, 64) is below 1 in magnitude.
                    let one = ExactNum::from_u8(1, 64);
                    let unit = ExactNum::sub_ref(&t, &one, 64, RoundingMode::ToEven).is_zero()
                        || ExactNum::add_ref(&t, &one, 64, RoundingMode::ToEven).is_zero();
                    let f16 = rm == RoundingMode::None && t.inexact() && unit;
                    dd_held(
                        &mut *hh,
                        &mut held_f16,
                        f16,
                        DigestCell {
                            op: "tanh",
                            args: &[&x()],
                            ints: &[],
                            p,
                            rm,
                            r: &t,
                        },
                    )?;
                    count += 7;
                }
            }
        }
        assert_eq!(count, 17 * 3 * RMS.len() * 7);
        // F-16 (N-1, ZF-M27): the None tanh cells that are exactly +-1 (flagged inexact) are not hashed
        assert_eq!(held_f16, 6);
        println!("trig hyperbolic grid digest = {}", h.finish());
        println!(
            "trig_hyperbolic_grid_digest ToOdd digest = {}",
            h_odd.finish()
        );
        // New ToOdd digest (F9a-5), every cell checked against the oracle (fold-pr1-168)
        assert_eq!(h_odd.finish(), 2_643_728_162_804_407_485);
        // Re-pinned (F9d-2): was 2_882_922_101_969_868_672, with the 6 None F-16 tanh cells in.
        // Re-pinned (Tier 1 ZF-17/36): was 4_473_217_349_629_320_125. atan(-Inf) in Up/Down at p = 53, 128 now rounds
        // -pi/2 in the requested direction (6 cells).
        assert_eq!(h.finish(), 4_503_911_867_076_179_483);
        Ok(())
    }

    /// Layer 0a pin: `exp`, `exp2`, `exp10`, `pow` (integer and fractional exponent) and `powi`, hashed over the
    /// operand grid on the code that still copied the constants `ONE`/`TWO`/`TEN`.
    #[test]
    fn exp_pow_grid_digest() -> Result<(), Box<dyn std::error::Error>> {
        let mut cc = crate::Consts::new()?;
        let mut h = DefaultHasher::new();
        let mut h_odd = DefaultHasher::new();
        let mut count = 0usize;
        // F-12 (POW-01, ZF-M27): held cells, counted per hasher (h: every mode but ToOdd, h_odd: ToOdd)
        let mut held_f12 = 0usize;
        let mut held_f12_odd = 0usize;
        let exps = || {
            [
                ExactNum::from_u8(3, 64),
                ExactNum::from_u8(5, 64).ldexp(-1, 64, RoundingMode::None),
                ExactNum::from_u8(7, 64)
                    .ldexp(-5, 64, RoundingMode::None)
                    .neg(),
                ExactNum::new(64),
            ]
        };
        for i in (0..11).chain(21..23) {
            for p in [53usize, 128, 200] {
                for rm in RMS {
                    let (hh, held) = if rm == RoundingMode::ToOdd {
                        (&mut h_odd, &mut held_f12_odd)
                    } else {
                        (&mut h, &mut held_f12)
                    };
                    dd(
                        &mut *hh,
                        "exp",
                        &[&operand(i)],
                        &[],
                        p,
                        rm,
                        &operand(i).exp(p, rm, &mut cc),
                    )?;
                    dd(
                        &mut *hh,
                        "exp2",
                        &[&operand(i)],
                        &[],
                        p,
                        rm,
                        &operand(i).exp2(p, rm, &mut cc),
                    )?;
                    dd(
                        &mut *hh,
                        "exp10",
                        &[&operand(i)],
                        &[],
                        p,
                        rm,
                        &operand(i).exp10(p, rm, &mut cc),
                    )?;
                    for e in exps() {
                        let r = operand(i).pow(&e, p, rm, &mut cc);
                        // F-12 (ZF-M27): pow(x, +-0) = 1 for any x, including NaN (P20, POW-01,
                        // answers-group1.md:390). G5 makes this hold, so f12 is now false for pow.
                        let f12 = operand(i).is_nan() && e.is_zero() && r.is_nan();
                        dd_held(
                            &mut *hh,
                            &mut *held,
                            f12,
                            DigestCell {
                                op: "pow",
                                args: &[&operand(i), &e],
                                ints: &[],
                                p,
                                rm,
                                r: &r,
                            },
                        )?;
                        count += 1;
                    }
                    for n in [0usize, 1, 2, 3, 7, 12] {
                        let r = operand(i).powi(n, p, rm);
                        // F-12 widened (ZF-M27): powi(x, 0) = x^0 = 1 for any x, including NaN (POW-01). PR #58
                        // review finding 3 makes this hold, so f12 is now false for powi too.
                        let f12 = operand(i).is_nan() && n == 0 && r.is_nan();
                        dd_held(
                            &mut *hh,
                            &mut *held,
                            f12,
                            DigestCell {
                                op: "powi",
                                args: &[&operand(i)],
                                ints: &[i128::try_from(n)?],
                                p,
                                rm,
                                r: &r,
                            },
                        )?;
                        count += 1;
                    }
                    count += 3;
                }
            }
        }
        assert_eq!(count, 13 * 3 * RMS.len() * 13);
        // F-12 (POW-01, ZF-M27): pow(NaN, +0) and powi(NaN, 0) for both NaN operands, p in {53, 128, 200}, all
        // seven modes, were NaN where the ruled value is 1, and were not hashed.
        // G5: pow(NaN, +-0) is now 1, and (PR #58 review finding 3) powi(NaN, 0) is 1 too, so no cell is held.
        assert_eq!(held_f12, 0);
        assert_eq!(held_f12_odd, 0);
        println!("exp pow grid digest = {}", h.finish());
        println!("exp_pow_grid_digest ToOdd digest = {}", h_odd.finish());
        // Re-pinned after G5: was 5_999_117_382_857_039_356, with the 6 ToOdd pow(NaN, +-0)=1 cells still held;
        // then 7_296_177_400_984_833_165 with the 6 ToOdd powi(NaN, 0)=1 cells held (PR #58 review finding 3).
        assert_eq!(h_odd.finish(), 4_484_934_862_017_359_161);
        // Re-pinned after G5: was 6_643_330_963_557_222_099, with the 36 pow(NaN, +-0)=1 cells still held;
        // then 14_818_554_710_316_693_782 with the 36 powi(NaN, 0)=1 cells held (PR #58 review finding 3).
        assert_eq!(h.finish(), 8_327_612_704_695_740_037);
        Ok(())
    }

    /// Layer 0a pin: high-precision series (the rectangular scheme caches powers of the step) for `sin`, `exp`,
    /// `atan` and `sinh` at 1024 and 4096 bits.
    #[test]
    fn series_high_precision_digest() -> Result<(), Box<dyn std::error::Error>> {
        let mut cc = crate::Consts::new()?;
        let mut h = DefaultHasher::new();
        let mut count = 0usize;
        for i in [2usize, 3, 4, 5, 21] {
            for p in [1024usize, 4096] {
                // MODE-SUBSET mode-specific: the pinned digest below holds only for these modes (Q2: a new mode gets its own new
                // digest; the old pin does not move)
                for rm in [RoundingMode::ToEven, RoundingMode::Up] {
                    dd(
                        &mut h,
                        "sin",
                        &[&operand(i)],
                        &[],
                        p,
                        rm,
                        &operand(i).sin(p, rm, &mut cc),
                    )?;
                    dd(
                        &mut h,
                        "exp",
                        &[&operand(i)],
                        &[],
                        p,
                        rm,
                        &operand(i).exp(p, rm, &mut cc),
                    )?;
                    dd(
                        &mut h,
                        "atan",
                        &[&operand(i)],
                        &[],
                        p,
                        rm,
                        &operand(i).atan(p, rm, &mut cc),
                    )?;
                    dd(
                        &mut h,
                        "sinh",
                        &[&operand(i)],
                        &[],
                        p,
                        rm,
                        &operand(i).sinh(p, rm, &mut cc),
                    )?;
                    count += 4;
                }
            }
        }
        assert_eq!(count, 5 * 2 * 2 * 4);
        println!("series high precision digest = {}", h.finish());
        assert_eq!(h.finish(), 2_612_837_872_790_074_070);
        Ok(())
    }

    /// Layer 0a pin for `fma`: the addend is shifted far above and far below the product so that both
    /// stand-in ("tiny") branches and the plain branch are all taken, over every addend operand
    /// (zeros, infinities and NaNs included).
    #[test]
    fn fma_stand_in_branches_digest() -> Result<(), Box<dyn std::error::Error>> {
        let mut h = DefaultHasher::new();
        let mut count = 0usize;
        for a in [2usize, 21] {
            for b in [3usize, 9] {
                for c in 0..OPERANDS {
                    for shift in [-3000i32, 0, 3000] {
                        for p in [64usize, 200] {
                            // MODE-SUBSET mode-specific: the pinned digest below holds only for these modes (Q2: a new mode gets its own new
                            // digest; the old pin does not move)
                            for rm in [RoundingMode::ToEven, RoundingMode::Down] {
                                let cs = operand(c).ldexp(
                                    shift as crate::Exponent,
                                    4096,
                                    RoundingMode::ToEven,
                                );
                                dd(
                                    &mut h,
                                    "fma",
                                    &[&operand(a), &operand(b), &cs],
                                    &[],
                                    p,
                                    rm,
                                    &operand(a).fma(&operand(b), &cs, p, rm),
                                )?;
                                count += 1;
                            }
                        }
                    }
                }
            }
        }
        assert_eq!(count, 2 * 2 * OPERANDS * 3 * 2 * 2);
        println!("fma stand-in digest = {}", h.finish());
        assert_eq!(h.finish(), 6_276_170_101_586_996_179);
        Ok(())
    }

    /// Layer 0a pin for `hypot`: the second argument is shifted far below, a little below, level with and far
    /// above the first, so the stand-in (`dy`) path and both orderings are taken, over every first operand
    /// (zeros, infinities and NaNs included).
    /// A product below the subnormal grid and an addend near `EXPONENT_MAX` are almost `2^63` places apart: the
    /// gap must not wrap in `i64`, and the product is only a sticky bit below the addend.
    #[test]
    fn fma_of_a_subnormal_product_and_a_huge_addend_is_the_addend(
    ) -> Result<(), Box<dyn std::error::Error>> {
        let c = operand(17);
        for p in [64usize, 200] {
            let got = operand(21).fma(&operand(3), &c, p, RoundingMode::ToEven);
            assert_eq!(got.compare(&c), Some(0), "p={p}: {got:?}");
            assert!(got.inexact(), "p={p}");
            let down = operand(21).fma(&operand(3), &c, p, RoundingMode::Down);
            assert_eq!(down.compare(&c), Some(-1), "p={p}: {down:?}");
        }
        Ok(())
    }

    #[test]
    fn hypot_scaling_digest() -> Result<(), Box<dyn std::error::Error>> {
        let mut h = DefaultHasher::new();
        let mut count = 0usize;
        for a in 0..OPERANDS {
            for b in [2usize, 3, 9, 21] {
                for shift in [-3000i32, -200, 0, 3000] {
                    for p in [64usize, 200] {
                        // MODE-SUBSET mode-specific: the pinned digest below holds only for these modes (Q2: a new mode gets its own new
                        // digest; the old pin does not move)
                        for rm in [RoundingMode::ToEven, RoundingMode::Up] {
                            let bs = operand(b).ldexp(
                                shift as crate::Exponent,
                                256,
                                RoundingMode::ToEven,
                            );
                            dd(
                                &mut h,
                                "hypot",
                                &[&operand(a), &bs],
                                &[],
                                p,
                                rm,
                                &operand(a).hypot(&bs, p, rm),
                            )?;
                            dd(
                                &mut h,
                                "hypot",
                                &[&bs, &operand(a)],
                                &[],
                                p,
                                rm,
                                &bs.hypot(&operand(a), p, rm),
                            )?;
                            count += 2;
                        }
                    }
                }
            }
        }
        assert_eq!(count, OPERANDS * 4 * 4 * 2 * 2 * 2);
        println!("hypot scaling digest = {}", h.finish());
        assert_eq!(h.finish(), 17_199_362_010_888_151_510);
        Ok(())
    }

    /// Layer 0a pin for decimal parsing (`conv_from_dec`): short and long digit strings, positive and negative
    /// exponents (including ones that need several powers-of-ten steps), and near-tie inputs that make the
    /// first working precision fail to round and force a retry.
    #[test]
    fn decimal_parse_grid_digest() -> Result<(), Box<dyn std::error::Error>> {
        let mut cc = crate::Consts::new()?;
        let mut h = DefaultHasher::new();
        let mut count = 0usize;
        let inputs = [
            "0.1",
            "-2.5e3",
            "123456789012345678901234567890e-250",
            "7.000000000000000000000000000001e500",
            "1e-400",
            "-9007199254740993.00000000000000000000001",
            "9007199254740993.00000000000000000000001",
            "9007199254740993.000000000000000000000000000000000000001",
            "4503599627370497.5000000000000000000000000000000000000000001",
            "0.30000000000000000000000000000000000000000000000000000000000000000000000000000000000001",
            "8.5e-1000",
            "3.14159265358979323846264338327950288419716939937510582097494459230781640628620899e7",
        ];
        for s in inputs {
            for p in [53usize, 64, 128, 500] {
                // MODE-SUBSET mode-specific: the pinned digest below holds only for these modes (Q2: a new mode gets its own new
                // digest; the old pin does not move)
                for rm in
                    [RoundingMode::ToEven, RoundingMode::Up, RoundingMode::Down, RoundingMode::None]
                {
                    let r = ExactNum::parse(s, crate::Radix::Dec, p, rm, &mut cc);
                    dd(&mut h, &format!("parse:{s}"), &[], &[], p, rm, &r)?;
                    count += 1;
                }
            }
        }
        assert_eq!(count, 12 * 4 * 4);
        println!("decimal parse digest = {}", h.finish());
        assert_eq!(h.finish(), 13_825_435_214_421_359_920);
        Ok(())
    }

    /// Layer 0a pin for `atanh` on zeros (positive, negative, inexact from an underflow, of several widths) and
    /// on the whole operand grid: value, sign, inexact flags and NaN kind all enter the digest.
    #[test]
    fn atanh_zero_and_grid_digest() -> Result<(), Box<dyn std::error::Error>> {
        let mut cc = crate::Consts::new()?;
        let mut h = DefaultHasher::new();
        let mut count = 0usize;
        let zeros = || {
            [
                ExactNum::new(64),
                ExactNum::new(64).neg(),
                ExactNum::new(256),
                ExactNum::new(256).neg(),
                ExactNum::from_u8(1, 64).ldexp(crate::EXPONENT_MIN, 64, RoundingMode::ToZero),
                ExactNum::from_u8(1, 64)
                    .ldexp(crate::EXPONENT_MIN, 64, RoundingMode::ToZero)
                    .neg(),
                ExactNum::from_u8(1, 192).ldexp(crate::EXPONENT_MIN, 192, RoundingMode::ToZero),
            ]
        };
        for i in 0..zeros().len() {
            for p in [53usize, 64, 128, 300] {
                // MODE-SUBSET mode-specific: the pinned digest below holds only for these modes (Q2: a new mode gets its own new
                // digest; the old pin does not move)
                for rm in [RoundingMode::ToEven, RoundingMode::Down] {
                    let z = zeros();
                    dd(
                        &mut h,
                        "atanh",
                        &[&zeros()[i]],
                        &[],
                        p,
                        rm,
                        &z[i].atanh(p, rm, &mut cc),
                    )?;
                    count += 1;
                }
            }
        }
        for i in 0..OPERANDS {
            for p in [64usize, 200] {
                // MODE-SUBSET mode-specific: the pinned digest below holds only for these modes (Q2: a new mode gets its own new
                // digest; the old pin does not move)
                for rm in [RoundingMode::ToEven, RoundingMode::Down] {
                    dd(
                        &mut h,
                        "atanh",
                        &[&operand(i)],
                        &[],
                        p,
                        rm,
                        &operand(i).atanh(p, rm, &mut cc),
                    )?;
                    dd(
                        &mut h,
                        "atanh",
                        &[&operand(i).ldexp(-3, 256, rm)],
                        &[],
                        p,
                        rm,
                        &operand(i).ldexp(-3, 256, rm).atanh(p, rm, &mut cc),
                    )?;
                    count += 2;
                }
            }
        }
        assert_eq!(count, 7 * 4 * 2 + OPERANDS * 2 * 2 * 2);
        println!("atanh zero digest = {}", h.finish());
        assert_eq!(h.finish(), 8_560_969_362_905_363_186);
        Ok(())
    }

    /// Layer 0a pin for the Jacobi functions: all thirteen, at `u` = 0 and several nonzero (and special) operands,
    /// for the three parameter shapes the kernel special-cases (`m` = 0, `m` = 1, and the general AGM path), and
    /// for an out-of-range `m` (the NaN / error kind enters the digest through the repr).
    #[test]
    fn jacobi_all_functions_digest() -> Result<(), Box<dyn std::error::Error>> {
        type J = fn(&ExactNum, &ExactNum, usize, RoundingMode, &mut crate::Consts) -> ExactNum;
        const JNAMES: [&str; 13] =
            ["am", "sn", "cn", "dn", "cd", "ns", "nc", "nd", "sc", "sd", "cs", "ds", "dc"];
        let fns: [J; 13] = [
            ExactNum::jacobi_am,
            ExactNum::jacobi_sn,
            ExactNum::jacobi_cn,
            ExactNum::jacobi_dn,
            ExactNum::jacobi_cd,
            ExactNum::jacobi_ns,
            ExactNum::jacobi_nc,
            ExactNum::jacobi_nd,
            ExactNum::jacobi_sc,
            ExactNum::jacobi_sd,
            ExactNum::jacobi_cs,
            ExactNum::jacobi_ds,
            ExactNum::jacobi_dc,
        ];
        let mut cc = crate::Consts::new()?;
        let mut h = DefaultHasher::new();
        let mut count = 0usize;
        let mut held = 0usize;
        let mut held_f21 = 0usize;
        let mut held_tzud = 0usize;
        let mut held_f22 = 0usize;
        let mut ruled_poles = 0usize;
        let mut ruled_zeros = 0usize;
        let mut held_f30 = 0usize;
        let ms = || {
            [
                ExactNum::new(64),
                ExactNum::from_u8(1, 64),
                ExactNum::from_u8(1, 64).ldexp(-1, 64, RoundingMode::None),
                ExactNum::from_u8(3, 64).ldexp(-3, 64, RoundingMode::None),
                ExactNum::from_u8(3, 64),
            ]
        };
        for (fi, f) in fns.into_iter().enumerate() {
            for i in [0usize, 1, 2, 3, 5, 7, 21] {
                for mi in 0..5 {
                    for p in [64usize, 128] {
                        // MODE-SUBSET mode-specific: the pinned digest below holds only for these modes (Q2: a new mode gets its own new
                        // digest; the old pin does not move)
                        for rm in [RoundingMode::ToEven, RoundingMode::Down] {
                            let m = ms();
                            let r = f(&operand(i), &m[mi], p, rm, &mut cc);
                            // F-21 (N-6): at the tiny operand 21, Down gives NaN(PrecisionRetryExhausted), not a value.
                            let f21 = rm == RoundingMode::Down
                                && r.err() == Some(Error::PrecisionRetryExhausted);
                            // M27-TZ/UD (finding id pending): ns, cs and ds of the tiny nonzero u overflow upward; Down
                            // gives +Inf where the ruling is +MAX. u = 0 is a pole whose ruled value is +-Inf by the
                            // sign of u; today's NaN there is held (F-28 below).
                            let u = operand(i);
                            let tzud = !f21
                                && !u.is_zero()
                                && !u.is_inf()
                                && !u.is_nan()
                                && tz_overflow(rm, &r);
                            // F-22 rider (N-7, dn/nd exact flag): at u21 and m = 1/2, 3/8, dn and nd are 1 flagged exact in
                            // ToEven (the value is not exactly 1), and Down dn is 1 where the value is below 1.
                            let f22 = (JNAMES[fi] == "dn" || JNAMES[fi] == "nd")
                                && i == 21
                                && (mi == 2 || mi == 3);
                            // Audit c-ruling R1 (was held as F-28 / F-29): u = +-0 is a simple pole of ns, cs and ds
                            // (+-Inf by the sign of u: C99 csc/cot/csch limits, MPFR in tests/audit_cruling) and a
                            // simple zero of am, sn, sc and sd, which are odd (-0 at u = -0); these cells are hashed and
                            // asserted against the ruled value here. m = 3 (mi = 4) is out of range and stays hashed.
                            if u.is_zero() && mi <= 3 {
                                let pole = matches!(JNAMES[fi], "ns" | "cs" | "ds");
                                let odd = matches!(JNAMES[fi], "am" | "sn" | "sc" | "sd");
                                if pole {
                                    assert!(
                                        r.is_inf() && r.is_negative() == u.is_negative(),
                                        "{} {u:?} {mi}",
                                        JNAMES[fi]
                                    );
                                    ruled_poles += 1;
                                }
                                if odd {
                                    assert!(
                                        r.is_zero() && r.is_negative() == u.is_negative(),
                                        "{} {u:?} {mi}",
                                        JNAMES[fi]
                                    );
                                    ruled_zeros += 1;
                                }
                            }
                            // F-30 (ZF-M27): am(u+4K|m) = am(u|m) + 2π; ops/jacobi.rs:252/256-276 reduces u mod 4K
                            // for |u| > 2K and drops the 2π·n, so am(-7|1/2) and am(-7|3/8) are off by +2π; held.
                            // Operand 3 is u = -7; mi = 2, 3 are m = 1/2, 3/8, the only m in (0, 1) on this grid,
                            // and |u| = 7 > 2K(m) there. m = 0, 1 take their own closed forms; m = 3 stays hashed.
                            let f30 = JNAMES[fi] == "am" && i == 3 && (mi == 2 || mi == 3);
                            held_f21 += usize::from(f21 && !f22);
                            held_tzud += usize::from(tzud);
                            held_f22 += usize::from(f22);
                            held_f30 += usize::from(f30);
                            dd_held(
                                &mut h,
                                &mut held,
                                f21 || tzud || f22 || f30,
                                DigestCell {
                                    op: JNAMES[fi],
                                    args: &[&operand(i), &m[mi]],
                                    ints: &[],
                                    p,
                                    rm,
                                    r: &r,
                                },
                            )?;
                            count += 1;
                        }
                    }
                }
            }
        }
        assert_eq!(count, 13 * 7 * 5 * 2 * 2);
        // F-21 (N-6, ZF-M27): the Down NaN(PrecisionRetryExhausted) cells at operand 21 are not hashed.
        // Counted apart from the F-22 cells: since ZF-60 the 8 Down dn/nd cells at m = 1/2, 3/8 refuse
        // (they returned 1, a wrong value: dn = 1 - m u^2/2 + ... < 1), and stay held under F-22.
        assert_eq!(held_f21, 62);
        // M27-TZ/UD: the 24 Down +overflow cells now give +MAX (Tier 1 ZF-59 wrappers map overflow by mode) and are
        // hashed again; none is held.
        assert_eq!(held_tzud, 0);
        // F-22 rider (N-7, ZF-M27): dn and nd at u21, m = 1/2 and 3/8, both modes, are not hashed
        assert_eq!(held_f22, 16);
        // R1: ns, cs and ds at u = +-0 (3 functions x 2 signs x 4 m x 2 p x 2 modes) are signed poles and
        // am, sn, sc, sd at u = +-0 (4 x 2 x 4 x 2 x 2) are signed zeros; hashed, not held (were F-28 / F-29).
        assert_eq!(ruled_poles, 96);
        assert_eq!(ruled_zeros, 128);
        // F-30 (ZF-M27): am at u = -7, m in {1/2, 3/8}, p in {64, 128}, both modes, is am(u|m) + 2π (the 4K period
        // reduction drops the 2π·n); they are not hashed
        assert_eq!(held_f30, 8);
        assert_eq!(held, held_f21 + held_tzud + held_f22 + held_f30);
        // oracle: am(u|0) = u. A 192-bit inexact `u` made the working-precision check overflow before the fix.
        let u = operand(5);
        let zero_m = ExactNum::new(64);
        let am = u.jacobi_am(&zero_m, 300, RoundingMode::ToEven, &mut cc);
        assert!(ExactNum::sub_ref(&am, &u, 300, RoundingMode::ToEven).is_zero());
        println!("jacobi digest = {}", h.finish());
        // Re-pinned (was 13_695_875_014_094_095_401): 23 entries x 2 precisions (all at the tiny operand 21, `ToEven`)
        // were `NaN(PrecisionRetryExhausted)`, a wrong answer. `am`, `sn`, `sc`, `sd` of `u = 3 * 2^(-2^31 - 19)`
        // are `u` and the other nine functions are 1, because `f(u|m) = t (1 - O(u^2))` is far closer to the
        // representable `t` than half an ulp, and a value just below a representable number rounds to it
        // to nearest; the roundability check had treated that as undecidable. Oracle: mpmath, see the CHANGELOG.
        // Re-pinned (F9d-1): was 8_344_934_497_909_943_058, with the 62 Down F-21 cells in.
        // Re-pinned (F9d-5): was 13_316_780_591_086_104_024, with the 24 Down +overflow cells in.
        // Re-pinned (F9d-6): was 14_091_997_015_206_208_250, with the 16 dn/nd F-22 rider cells in.
        // Re-pinned (F9d-18): was 3_754_090_377_808_634_531, with the 96 F-28 ns/cs/ds(+-0|m) pole NaN cells in.
        // Re-pinned (F9d-20): was 8_207_647_167_930_223_000, with the 64 F-29 am/sn/sc/sd(-0|m) +0 cells in.
        // Re-pinned (F9d-21): was 6_388_409_464_529_934_111, with the 8 F-30 am(-7|m) period-shift cells in.
        // Re-pinned (Tier 1): was 295_760_852_189_530_323, without the 24 Down cs/ds/ns +MAX cells (+Inf before).
        // Re-pinned (audit c-ruling R1): was 2_202_397_902_195_068_300, with the 96 F-28 ns/cs/ds(+-0|m) NaN cells and the 64
        // F-29 am/sn/sc/sd(-0|m) +0 cells held; they are hashed now at the ruled values (asserted above). With those 160 cells
        // held by position, this binary reproduces the old pin (log 1400-zfcr-digest-positional.log): no other cell moved.
        assert_eq!(h.finish(), 16_757_744_097_035_462_767);
        Ok(())
    }

    /// `f(u|m)` for `u = 3 * 2^(-2^31 - 19)` (a subnormal operand) is `t (1 - O(u^2))` with `t = u` for `am`, `sn`,
    /// `sc`, `sd` and `t = 1` for `cn`, `dn`, `cd`, `nc`, `nd`, `dc` (series in `u`; mpmath at a surrogate `u`
    /// confirms the constants). The deviation is below `2^-(2^32)`, so to nearest the result is `t` itself,
    /// not an error. `ToEven` used to return `NaN(PrecisionRetryExhausted)` for most of these: a value just
    /// below a representable number is not a hard case to round to nearest.
    #[test]
    fn jacobi_of_a_tiny_argument_rounds_to_the_leading_term(
    ) -> Result<(), Box<dyn std::error::Error>> {
        type J = fn(&ExactNum, &ExactNum, usize, RoundingMode, &mut crate::Consts) -> ExactNum;
        let leading_u: [J; 4] = [
            ExactNum::jacobi_am,
            ExactNum::jacobi_sn,
            ExactNum::jacobi_sc,
            ExactNum::jacobi_sd,
        ];
        let leading_one: [J; 6] = [
            ExactNum::jacobi_cn,
            ExactNum::jacobi_dn,
            ExactNum::jacobi_cd,
            ExactNum::jacobi_nc,
            ExactNum::jacobi_nd,
            ExactNum::jacobi_dc,
        ];
        let mut cc = crate::Consts::new()?;
        // m = 0, 1, 1/2, 3/16 (am(u|0) = u exactly; the others by the series)
        let ms = [
            ExactNum::new(64),
            ExactNum::from_u8(1, 64),
            ExactNum::from_u8(1, 64).ldexp(-1, 64, RoundingMode::None),
            ExactNum::from_u8(3, 64).ldexp(-4, 64, RoundingMode::None),
        ];
        for p in [64usize, 128] {
            for m in &ms {
                for f in leading_u {
                    let got = f(&operand(21), m, p, RoundingMode::ToEven, &mut cc);
                    assert_eq!(
                        got.compare(&operand(21)),
                        Some(0),
                        "u p={p} m={m:?}: {got:?}"
                    );
                }
                for f in leading_one {
                    let got = f(&operand(21), m, p, RoundingMode::ToEven, &mut cc);
                    assert_eq!(
                        got.compare(&ExactNum::from_u8(1, 64)),
                        Some(0),
                        "1 p={p} m={m:?}: {got:?}"
                    );
                }
            }
        }
        Ok(())
    }

    /// Layer 0a pin for the four Airy functions: zero (closed form), small arguments (Taylor pair), large
    /// positive and negative arguments (asymptotic expansions), and every special operand.
    #[test]
    fn airy_grid_digest() -> Result<(), Box<dyn std::error::Error>> {
        let mut cc = crate::Consts::new()?;
        let mut h = DefaultHasher::new();
        let mut count = 0usize;
        let extra = |k: usize| match k {
            0 => ExactNum::from_u8(3, 64).ldexp(-2, 64, RoundingMode::None),
            1 => ExactNum::from_u8(5, 64).neg(),
            2 => ExactNum::from_u8(30, 64),
            3 => ExactNum::from_u8(30, 64).neg(),
            _ => ExactNum::from_u8(9, 64).ldexp(-1, 64, RoundingMode::None),
        };
        for p in [64usize, 128] {
            // MODE-SUBSET mode-specific: the pinned digest below holds only for these modes (Q2: a new mode gets its own new
            // digest; the old pin does not move)
            for rm in [RoundingMode::ToEven, RoundingMode::Down] {
                for i in (0..11).chain(21..23) {
                    let x = operand(i);
                    digest(&x.ai(p, rm, &mut cc), &mut h)?;
                    digest(&x.bi(p, rm, &mut cc), &mut h)?;
                    digest(&x.ai_prime(p, rm, &mut cc), &mut h)?;
                    digest(&x.bi_prime(p, rm, &mut cc), &mut h)?;
                    count += 4;
                }
                for k in 0..5 {
                    let x = extra(k);
                    digest(&x.ai(p, rm, &mut cc), &mut h)?;
                    digest(&x.bi(p, rm, &mut cc), &mut h)?;
                    digest(&x.ai_prime(p, rm, &mut cc), &mut h)?;
                    digest(&x.bi_prime(p, rm, &mut cc), &mut h)?;
                    count += 4;
                }
            }
        }
        assert_eq!(count, 2 * 2 * (13 + 5) * 4);
        println!("airy digest = {}", h.finish());
        assert_eq!(h.finish(), 1_394_724_982_563_781_065);
        Ok(())
    }

    /// Layer 0a pin for `powi` with exponents long enough to use the windowed square-and-multiply table of odd
    /// powers (and the plain loop for short ones), over positive and negative bases and all three modes.
    #[test]
    fn powi_windowed_digest() -> Result<(), Box<dyn std::error::Error>> {
        let mut h = DefaultHasher::new();
        let mut count = 0usize;
        for i in [2usize, 3, 4, 5, 6] {
            for n in [7usize, 255, 1000, 65537, 1_000_003] {
                for p in [64usize, 200] {
                    // MODE-SUBSET mode-specific: the pinned digest below holds only for these modes (Q2: a new mode gets its own new
                    // digest; the old pin does not move)
                    for rm in [RoundingMode::ToEven, RoundingMode::Up, RoundingMode::Down] {
                        dd(
                            &mut h,
                            "powi",
                            &[&operand(i)],
                            &[i128::try_from(n)?],
                            p,
                            rm,
                            &operand(i).powi(n, p, rm),
                        )?;
                        count += 1;
                    }
                }
            }
        }
        assert_eq!(count, 5 * 5 * 2 * 3);
        println!("powi windowed digest = {}", h.finish());
        assert_eq!(h.finish(), 12_976_918_398_664_607_263);
        Ok(())
    }

    /// Layer 1a pin: the entry points whose Ziv / precision-retry loops keep a working copy of the operand
    /// across iterations (`ln`, `log` with a base, `log1p`, `sin_cos`, `sinh_cosh`, `nth_root`), over the whole
    /// operand grid (specials included, so error kinds and NaN kinds enter the digest) and several
    /// precisions and modes. Recorded on the code that still copies, before the owned-operand wrapper.
    #[test]
    fn ziv_entry_points_digest() -> Result<(), Box<dyn std::error::Error>> {
        let mut cc = crate::Consts::new()?;
        let mut h = DefaultHasher::new();
        let mut count = 0usize;
        let mut held_f26 = 0usize;
        let mut held_f27 = 0usize;
        let mut held_logb = 0usize;
        for i in (0..11).chain(21..23) {
            for p in [64usize, 200] {
                // MODE-SUBSET mode-specific: the pinned digest below holds only for these modes (Q2: a new mode gets its own new
                // digest; the old pin does not move)
                for rm in [RoundingMode::ToEven, RoundingMode::Down] {
                    dd(
                        &mut h,
                        "ln",
                        &[&operand(i)],
                        &[],
                        p,
                        rm,
                        &operand(i).ln(p, rm, &mut cc),
                    )?;
                    dd(
                        &mut h,
                        "log1p",
                        &[&operand(i)],
                        &[],
                        p,
                        rm,
                        &operand(i).log1p(p, rm, &mut cc),
                    )?;
                    let (s, c) = operand(i).sin_cos(p, rm, &mut cc);
                    dd(&mut h, "sin", &[&operand(i)], &[], p, rm, &s)?;
                    dd(&mut h, "cos", &[&operand(i)], &[], p, rm, &c)?;
                    let (s, c) = operand(i).sinh_cosh(p, rm, &mut cc);
                    dd(&mut h, "sinh", &[&operand(i)], &[], p, rm, &s)?;
                    dd(&mut h, "cosh", &[&operand(i)], &[], p, rm, &c)?;
                    dd(
                        &mut h,
                        "nth_root",
                        &[&operand(i)],
                        &[3],
                        p,
                        rm,
                        &operand(i).nth_root(3, p, rm),
                    )?;
                    dd(
                        &mut h,
                        "nth_root",
                        &[&operand(i)],
                        &[5],
                        p,
                        rm,
                        &operand(i).nth_root(5, p, rm),
                    )?;
                    count += 8;
                    for b in [2usize, 4, 6] {
                        let r = operand(i).log(&operand(b), p, rm, &mut cc);
                        // F-20 (N-5) is fixed: log(x, x) = 1 is exact and unflagged in every mode, and hashed.
                        assert!(
                            i != b || r.is_nan() || !r.inexact(),
                            "logb(x, x) flagged inexact: {r:?}"
                        );
                        // F-26: logb(x, 1) for 0 < x < 1 is +Inf; the signed pole gives -Inf (P20, POLE-01, MPFR).
                        // Operand 2 is 1. logb(1, 1) -> NaN is right and stays hashed.
                        let x = operand(i);
                        let f26 = b == 2
                            && r.is_inf()
                            && r.is_positive()
                            && !x.is_inf()
                            && x.is_positive()
                            && x < operand(2);
                        // F-27: logb(+-0, b) is NaN; the pole rule (P20 POLE-04, ln(+-0) = -Inf, read as
                        // ln(x) / ln(b) as for F-26) gives +Inf for 0 < b < 1 and -Inf for b = 1 (MPFR, mpmath).
                        let f27 = x.is_zero() && r.is_nan();
                        held_f26 += usize::from(f26);
                        held_f27 += usize::from(f27);
                        dd_held(
                            &mut h,
                            &mut held_logb,
                            f26 || f27,
                            DigestCell {
                                op: "logb",
                                args: &[&operand(i), &operand(b)],
                                ints: &[],
                                p,
                                rm,
                                r: &r,
                            },
                        )?;
                        count += 1;
                    }
                }
            }
        }
        assert_eq!(count, 13 * 2 * 2 * 11);
        // F-26 (ZF-M27): logb(x, 1) = +Inf for x in {third(64), third(320), operand 21}, p = 64 and 200, ToEven and
        // Down (the modes this loop runs), not hashed
        assert_eq!(held_f26, 12);
        // F-27 (ZF-M27): logb(x, b) = NaN for x = +0 and -0, b in {1, third(64), third(320)}, p = 64 and 200, ToEven
        // and Down, not hashed. logb(1, 1) -> NaN stays hashed.
        assert_eq!(held_f27, 24);
        assert_eq!(held_logb, held_f26 + held_f27);
        println!("ziv entry points digest = {}", h.finish());
        // Re-recorded: the old value (2_735_357_469_467_868_262) pinned a wrong `log1p` result for the positive
        // subnormal operand 21 with `Down` (the argument itself instead of the argument minus one grid unit);
        // only those two entries (p = 64 and p = 200) differ. See the CHANGELOG.
        // Re-recorded again for `nth_root` of a negative number with `Up`/`Down` (they were swapped for odd n >= 5):
        // the old value was 6_378_838_253_543_692_452; only `nth_root(5)` entries of negative operands differ,
        // each confirmed by an exact integer root. See the CHANGELOG.
        // Re-pinned (F9d-7): was 15_733_382_221_161_312_340, with the 2 F-20 logb(x, x) cells in.
        // Re-pinned (F9d-14): was 7_247_571_894_832_860_161, with the 12 F-26 logb(x, 1) = +Inf cells in.
        // Re-pinned (F9d-16): was 16_270_962_408_906_483_201, with the 24 F-27 logb(+-0, b) = NaN cells in.
        // Re-pinned (log-exact): was 14_118_851_892_563_545_474 with the 2 F-20 logb(x, x) cells held out; the same
        // code with exactly those cells held out still gives it, so only they changed (now exact and unflagged, hashed).
        assert_eq!(h.finish(), 3_643_439_438_048_793_796);
        Ok(())
    }

    /// Layer 1a pin for the exact-result branch of `log(x, base)` (the raw working value is only close to an
    /// exact result, so the nearest candidate is checked with integer powers): known exact results are
    /// asserted, and every case enters the digest.
    #[test]
    fn log_exact_results_digest() -> Result<(), Box<dyn std::error::Error>> {
        let mut cc = crate::Consts::new()?;
        let mut h = DefaultHasher::new();
        let mut count = 0usize;
        // (x, base, expected exact result or None when the result is not exact)
        let cases: [(ExactNum, ExactNum, Option<ExactNum>); 8] = [
            (
                ExactNum::from_u8(8, 64),
                ExactNum::from_u8(2, 64),
                Some(ExactNum::from_u8(3, 64)),
            ),
            (
                ExactNum::from_u8(100, 64),
                ExactNum::from_u8(10, 64),
                Some(ExactNum::from_u8(2, 64)),
            ),
            (
                ExactNum::from_u8(81, 64),
                ExactNum::from_u8(3, 64),
                Some(ExactNum::from_u8(4, 64)),
            ),
            (
                ExactNum::from_u8(125, 64),
                ExactNum::from_u8(5, 64),
                Some(ExactNum::from_u8(3, 64)),
            ),
            (
                ExactNum::from_u8(1, 64).ldexp(-10, 64, RoundingMode::None),
                ExactNum::from_u8(2, 64),
                Some(ExactNum::from_u8(10, 64).neg()),
            ),
            (ExactNum::from_u8(10, 64), ExactNum::from_u8(2, 64), None),
            (ExactNum::from_u8(7, 64), ExactNum::from_u8(3, 64), None),
            (ExactNum::from_u8(2, 64), ExactNum::from_u8(8, 64), None),
        ];
        for (x, b, want) in cases {
            for p in [53usize, 64, 128, 200] {
                // MODE-SUBSET mode-specific: the pinned digest below holds only for these modes (Q2: a new mode gets its own new
                // digest; the old pin does not move)
                for rm in [RoundingMode::ToEven, RoundingMode::Down, RoundingMode::Up] {
                    let got = x.log(&b, p, rm, &mut cc);
                    if let Some(w) = &want {
                        assert!(ExactNum::sub_ref(&got, w, 64, RoundingMode::ToEven).is_zero());
                    }
                    // F-20 (N-5) is fixed: an exact result is unflagged in every mode, and every cell is hashed.
                    assert!(
                        want.is_none() || !got.inexact(),
                        "exact log flagged inexact: {got:?}"
                    );
                    dd(&mut h, "logb", &[&x, &b], &[], p, rm, &got)?;
                    count += 1;
                }
            }
        }
        assert_eq!(count, 8 * 4 * 3);
        println!("log exact digest = {}", h.finish());
        // Re-pinned (F9d-7): was 11_246_996_610_564_981_343, with the 10 F-20 cells in.
        // Re-pinned (log-exact): was 4_476_836_513_075_177_053 with the 10 F-20 cells held out; the same code with
        // exactly those cells held out still gives it, so only they changed (now exact and unflagged, hashed).
        assert_eq!(h.finish(), 5_188_671_040_694_229_412);
        Ok(())
    }

    /// Loop-conversion pin for `ln`, `log2`, `log10` (the per-pass working copy becomes `ziv_pass_operand`): the 23
    /// grid operands (NaN kinds, +-Inf, +-0, the subnormal band, the exponent extremes), exact powers 2^k and 10^n over
    /// a wide exponent range, 1 +- 2^-j near the cancellation point, and inexact-flagged inputs (including an
    /// inexact-flagged exact power of ten for the log10 exact branch), at 7 precisions in every mode: the six pinned
    /// before ToOdd in `h`, ToOdd in its own digest.
    /// Recorded on the code that still clones the input.
    #[test]
    fn ln_log2_log10_conversion_digest() -> Result<(), Box<dyn std::error::Error>> {
        let mut cc = crate::Consts::new()?;
        let mut h = DefaultHasher::new();
        let mut h_odd = DefaultHasher::new();
        let mut count = 0usize;
        let mut xs: Vec<ExactNum> = (0..PAIR_OPERANDS).map(operand).collect();
        for k in [1i64, 7, 64, 1000, 100_000, 1_000_000_000, -1, -64, -100_000, -1_000_000_000] {
            xs.push(ExactNum::from_u8(1, 64).ldexp(k, 64, RoundingMode::None));
            xs.push(ExactNum::from_u8(3, 64).ldexp(k, 64, RoundingMode::None));
        }
        for n in [1usize, 2, 3, 19, 20, 40, 80] {
            xs.push(ExactNum::from_u8(10, 320).powi(n, 320, RoundingMode::None));
        }
        for j in [1i64, 10, 63, 64, 65, 200] {
            let d = ExactNum::from_u8(1, 64).ldexp(-j, 64, RoundingMode::None);
            xs.push(ExactNum::add_ref(
                &ExactNum::from_u8(1, 320),
                &d,
                320,
                RoundingMode::None,
            ));
            xs.push(ExactNum::sub_ref(
                &ExactNum::from_u8(1, 320),
                &d,
                320,
                RoundingMode::None,
            ));
        }
        let mut hundred = ExactNum::from_u8(100, 64);
        hundred.set_inexact(true);
        xs.push(hundred);
        let mut tenth_ish =
            ExactNum::from_u8(1, 64).div(&ExactNum::from_u8(10, 64), 64, RoundingMode::ToEven);
        tenth_ish.set_inexact(true);
        xs.push(tenth_ish);
        let nx = xs.len();
        for x in &xs {
            for p in [1usize, 24, 53, 64, 100, 200, 1024] {
                for rm in RMS {
                    let hh = if rm == RoundingMode::ToOdd { &mut h_odd } else { &mut h };
                    dd(&mut *hh, "ln", &[x], &[], p, rm, &x.ln(p, rm, &mut cc))?;
                    dd(&mut *hh, "log2", &[x], &[], p, rm, &x.log2(p, rm, &mut cc))?;
                    dd(
                        &mut *hh,
                        "log10",
                        &[x],
                        &[],
                        p,
                        rm,
                        &x.log10(p, rm, &mut cc),
                    )?;
                    count += 3;
                }
            }
        }
        assert_eq!(count, nx * 7 * RMS.len() * 3);
        println!(
            "ln/log2/log10 conversion digest = {} over {} entries",
            h.finish(),
            count
        );
        println!(
            "ln_log2_log10_conversion_digest ToOdd digest = {}",
            h_odd.finish()
        );
        // New ToOdd digest (F9a-5), every cell checked against the oracle (fold-pr1-168)
        assert_eq!(h_odd.finish(), 17_271_334_150_709_268_122);
        assert_eq!(h.finish(), 2_640_369_975_324_367_864);
        Ok(())
    }

    /// Layer 0a pin for the reciprocal (Newton step) and `nth_root` (exact-candidate check) kernels.
    #[test]
    fn reciprocal_nth_root_grid_digest() -> Result<(), Box<dyn std::error::Error>> {
        let mut h = DefaultHasher::new();
        let mut h_odd = DefaultHasher::new();
        let mut count = 0usize;
        let mut held_f17 = 0usize;
        let mut gap = 0usize;
        for i in 0..PAIR_OPERANDS {
            for p in [1usize, 53, 64, 128, 200, 320] {
                for rm in RMS {
                    let hh = if rm == RoundingMode::ToOdd { &mut h_odd } else { &mut h };
                    // F-17 (N-2): reciprocal(third(320)) at p = 200 under None is exactly 3; toward zero at
                    // rp(200, 64) is below 3.
                    let f17 = rm == RoundingMode::None && i == 6 && p == 200;
                    let r = operand(i).reciprocal(p, rm);
                    if f17 {
                        held_f17 += 1;
                    } else {
                        // NONE-GAP F-B: a None overflow (+-Inf, the ruling is +-MAX) is counted, not hashed
                        dd_none_gap(
                            &mut *hh,
                            &mut gap,
                            DigestCell {
                                op: "reciprocal",
                                args: &[&operand(i)],
                                ints: &[],
                                p,
                                rm,
                                r: &r,
                            },
                        )?;
                    }
                    count += 1;
                    for n in [2usize, 3, 4, 5, 7] {
                        dd(
                            &mut *hh,
                            "nth_root",
                            &[&operand(i)],
                            &[i128::try_from(n)?],
                            p,
                            rm,
                            &operand(i).nth_root(n, p, rm),
                        )?;
                        count += 1;
                    }
                }
            }
        }
        assert_eq!(count, PAIR_OPERANDS * 6 * 6 * RMS.len());
        // F-17 (N-2, ZF-M27): the None reciprocal(third(320)) cell at p = 200 (exactly 3) is not hashed
        assert_eq!(held_f17, 1);
        // NONE-GAP F-B: the None overflow cells (reciprocal of the two subnormals, +-Inf where the ruling is +-MAX)
        // are not hashed (ZF-M27)
        assert_eq!(gap, 12);
        println!("reciprocal nth_root grid digest = {}", h.finish());
        // Re-recorded for `nth_root` of a negative number with `Up`/`Down` (swapped for odd n >= 5; old value
        // 1_369_146_293_907_659_395): only the n = 5 and 7 entries of negative operands in those modes differ,
        // each confirmed by an exact integer root. See the CHANGELOG.
        println!(
            "reciprocal_nth_root_grid_digest ToOdd digest = {}",
            h_odd.finish()
        );
        // New ToOdd digest (F9a-5), every cell checked against the oracle (fold-pr1-168)
        assert_eq!(h_odd.finish(), 18_016_007_569_384_113_393);
        // Re-pinned (F9d-3): was 2_411_520_695_892_384_189, with the None F-17 cell in.
        // Re-pinned (F9d-4): was 2_925_947_817_663_390_226, with the 12 None F-B overflow cells in.
        assert_eq!(h.finish(), 1_241_375_420_610_093_665);
        Ok(())
    }

    /// Field-for-field agreement of `sqr` with `mul_ref(&x, &x)` (not just a hash), including the NaN kind of
    /// a NaN operand, the sign of a zero result in every mode, and that `x` is left untouched.
    #[test]
    fn sqr_equals_mul_ref_of_the_same_operand() -> Result<(), Box<dyn std::error::Error>> {
        for i in 0..PAIR_OPERANDS {
            for p in [1usize, 24, 53, 64, 65, 128, 192, 200, 320] {
                for rm in RMS {
                    let x = operand(i);
                    let before = value_repr(&x)?;
                    let want = ExactNum::mul_ref(&x, &x, p, rm);
                    let got = x.sqr(p, rm);
                    assert_eq!(value_repr(&got)?, value_repr(&want)?, "i={i} p={p} {rm:?}");
                    assert_eq!(got.inexact(), want.inexact(), "i={i} p={p} {rm:?}");
                    assert_eq!(
                        got.inexact_accumulated(),
                        want.inexact_accumulated(),
                        "i={i} p={p} {rm:?}"
                    );
                    assert_eq!(got.err(), want.err(), "NaN kind, i={i} p={p} {rm:?}");
                    assert_eq!(
                        value_repr(&x)?,
                        before,
                        "operand changed, i={i} p={p} {rm:?}"
                    );
                }
            }
        }
        Ok(())
    }

    /// The `*` and `/` operators on every combination of owned and borrowed operands that remains after
    /// Rule R (`&a * &b` and `&a / &b` do not exist). Pinned on the code that still had them, hashing the
    /// same three forms.
    #[test]
    fn operator_mul_div_grid_digest() -> Result<(), Box<dyn std::error::Error>> {
        let mut h = DefaultHasher::new();
        let mut count = 0usize;
        for i in 0..PAIR_OPERANDS {
            for j in 0..PAIR_OPERANDS {
                dd(
                    &mut h,
                    "op*",
                    &[&operand(i), &operand(j)],
                    &[],
                    0,
                    RoundingMode::ToEven,
                    &(&operand(i) * operand(j)),
                )?;
                dd(
                    &mut h,
                    "op*",
                    &[&operand(i), &operand(j)],
                    &[],
                    0,
                    RoundingMode::ToEven,
                    &(operand(i) * &operand(j)),
                )?;
                dd(
                    &mut h,
                    "op*",
                    &[&operand(i), &operand(j)],
                    &[],
                    0,
                    RoundingMode::ToEven,
                    &(operand(i) * operand(j)),
                )?;
                dd(
                    &mut h,
                    "op/",
                    &[&operand(i), &operand(j)],
                    &[],
                    0,
                    RoundingMode::ToEven,
                    &(&operand(i) / operand(j)),
                )?;
                dd(
                    &mut h,
                    "op/",
                    &[&operand(i), &operand(j)],
                    &[],
                    0,
                    RoundingMode::ToEven,
                    &(operand(i) / &operand(j)),
                )?;
                dd(
                    &mut h,
                    "op/",
                    &[&operand(i), &operand(j)],
                    &[],
                    0,
                    RoundingMode::ToEven,
                    &(operand(i) / operand(j)),
                )?;
                count += 6;
            }
        }
        assert_eq!(count, PAIR_OPERANDS * PAIR_OPERANDS * 6);
        println!("operator mul/div grid digest = {}", h.finish());
        assert_eq!(h.finish(), 11_238_293_337_447_225_181);
        Ok(())
    }

    /// All seven rounding modes, `ToOdd` included (the pinned grids above hash ToOdd into a digest of its own).
    const ALL_RMS: [RoundingMode; 7] = [
        RoundingMode::None,
        RoundingMode::ToEven,
        RoundingMode::ToZero,
        RoundingMode::Up,
        RoundingMode::Down,
        RoundingMode::FromZero,
        RoundingMode::ToOdd,
    ];

    /// Two results are the same bit for bit: the value as stored (sign, exponent, words, NaN kind), and both inexact flags.
    fn same(a: &ExactNum, b: &ExactNum) -> Result<bool, Box<dyn std::error::Error>> {
        Ok(value_repr(a)? == value_repr(b)?
            && a.inexact() == b.inexact()
            && a.inexact_accumulated() == b.inexact_accumulated())
    }

    /// `add_ref`, `sub_ref`, `mul_ref` and `div_ref` give the same result as `add`, `sub`, `mul` and `div` on a fresh
    /// owned operand, bit for bit, on the pinned pair grid (the 23 operands: NaN of both kinds, +-Inf, +-0, inexact thirds,
    /// the subnormal band, the exponent extremes) at the 7 precisions of the digest grids, in all 7 rounding modes.
    #[test]
    fn ref_forms_equal_owned_forms_bit_for_bit() -> Result<(), Box<dyn std::error::Error>> {
        let mut count = 0usize;
        for i in 0..PAIR_OPERANDS {
            for j in 0..PAIR_OPERANDS {
                for p in [1usize, 53, 64, 65, 128, 192, 200] {
                    for rm in ALL_RMS {
                        let (a, b) = (operand(i), operand(j));
                        let pairs = [
                            (
                                "add",
                                ExactNum::add_ref(&a, &b, p, rm),
                                operand(i).add(&b, p, rm),
                            ),
                            (
                                "sub",
                                ExactNum::sub_ref(&a, &b, p, rm),
                                operand(i).sub(&b, p, rm),
                            ),
                            (
                                "mul",
                                ExactNum::mul_ref(&a, &b, p, rm),
                                operand(i).mul(&b, p, rm),
                            ),
                            (
                                "div",
                                ExactNum::div_ref(&a, &b, p, rm),
                                operand(i).div(&b, p, rm),
                            ),
                        ];
                        for (name, by_ref, owned) in &pairs {
                            assert!(
                                same(by_ref, owned)?,
                                "{name}_ref differs from {name}: operands {i}, {j}, p = {p}, {rm:?}: {by_ref:?} vs {owned:?}"
                            );
                            count += 1;
                        }
                        // the operands are untouched by the ref forms
                        assert!(same(&a, &operand(i))? && same(&b, &operand(j))?);
                    }
                }
            }
        }
        assert_eq!(count, PAIR_OPERANDS * PAIR_OPERANDS * 7 * 7 * 4);
        Ok(())
    }

    /// The same operand passed twice by reference (`add_ref(&x, &x)`), as the squares and `x / x` sites do.
    #[test]
    fn ref_forms_with_one_operand_twice_equal_the_owned_forms(
    ) -> Result<(), Box<dyn std::error::Error>> {
        let mut count = 0usize;
        for i in 0..PAIR_OPERANDS {
            for p in [1usize, 53, 64, 65, 128, 192, 200] {
                for rm in ALL_RMS {
                    let x = operand(i);
                    let pairs = [
                        (
                            "add",
                            ExactNum::add_ref(&x, &x, p, rm),
                            operand(i).add(&operand(i), p, rm),
                        ),
                        (
                            "sub",
                            ExactNum::sub_ref(&x, &x, p, rm),
                            operand(i).sub(&operand(i), p, rm),
                        ),
                        (
                            "mul",
                            ExactNum::mul_ref(&x, &x, p, rm),
                            operand(i).mul(&operand(i), p, rm),
                        ),
                        (
                            "div",
                            ExactNum::div_ref(&x, &x, p, rm),
                            operand(i).div(&operand(i), p, rm),
                        ),
                    ];
                    for (name, by_ref, owned) in &pairs {
                        assert!(
                            same(by_ref, owned)?,
                            "{name}_ref(&x, &x) differs from {name}: operand {i}, p = {p}, {rm:?}: {by_ref:?} vs {owned:?}"
                        );
                        count += 1;
                    }
                }
            }
        }
        assert_eq!(count, PAIR_OPERANDS * 7 * 7 * 4);
        Ok(())
    }

    /// `ExactComplex::add_ref` / `sub_ref` against `add` / `sub`, on the complex grid (8 parts per component, 3 precisions),
    /// all 7 rounding modes, both parts and both inexact flags of each part.
    #[test]
    fn complex_ref_forms_equal_owned_forms_bit_for_bit() -> Result<(), Box<dyn std::error::Error>> {
        use crate::ExactComplex;
        let parts = [0usize, 1, 3, 4, 5, 7, 9, 21];
        let mut count = 0usize;
        for a in parts {
            for b in parts {
                for c in parts {
                    for d in parts {
                        for p in [1usize, 64, 128] {
                            for rm in ALL_RMS {
                                let z1 = ExactComplex::new(operand(a), operand(b));
                                let z2 = ExactComplex::new(operand(c), operand(d));
                                let own1 = || ExactComplex::new(operand(a), operand(b));
                                let pairs = [
                                    (
                                        "add",
                                        ExactComplex::add_ref(&z1, &z2, p, rm),
                                        own1().add(&z2, p, rm),
                                    ),
                                    (
                                        "sub",
                                        ExactComplex::sub_ref(&z1, &z2, p, rm),
                                        own1().sub(&z2, p, rm),
                                    ),
                                ];
                                for (name, by_ref, owned) in &pairs {
                                    assert!(
                                        same(by_ref.re(), owned.re())? && same(by_ref.im(), owned.im())?,
                                        "complex {name}_ref differs from {name}: parts {a}, {b}, {c}, {d}, p = {p}, {rm:?}"
                                    );
                                    count += 1;
                                }
                            }
                        }
                    }
                }
            }
        }
        assert_eq!(count, 8 * 8 * 8 * 8 * 3 * 7 * 2);
        Ok(())
    }
}

#[cfg(test)]
mod to_odd_tests {
    use crate::{ExactNum, RoundingMode};

    /// `ToOdd` is nearest with ties to odd, not sticky round-to-odd. Hand-derived values at `p = 4`:
    /// 17/16 = 1.0001b is an exact tie (1.000b = 1 for `ToEven`, 1.001b = 9/8 for `ToOdd`); 33/32 = 1.00001b is below
    /// the tie (1.000b under both nearest modes; a sticky round-to-odd would give 1.001b).
    #[test]
    fn to_odd_is_nearest_with_ties_to_odd() {
        let p = 4;
        let q = |a: u8, b: u8, rm| ExactNum::from_u8(a, 64).div(&ExactNum::from_u8(b, 64), p, rm);
        let one = ExactNum::from_u8(1, 64);
        let nine_eighths =
            ExactNum::from_u8(9, 64).div(&ExactNum::from_u8(8, 64), 64, RoundingMode::ToEven);

        assert_eq!(q(17, 16, RoundingMode::ToEven).compare(&one), Some(0));
        assert_eq!(
            q(17, 16, RoundingMode::ToOdd).compare(&nine_eighths),
            Some(0)
        );
        assert_eq!(q(33, 32, RoundingMode::ToEven).compare(&one), Some(0));
        assert_eq!(q(33, 32, RoundingMode::ToOdd).compare(&one), Some(0));
        // 33/32 is just above 1.000b, so `Up` gives 1.001b: the value a sticky round-to-odd would also give.
        assert_eq!(q(33, 32, RoundingMode::Up).compare(&nine_eighths), Some(0));
    }
}

#[cfg(test)]
mod subnormal_copy_tests {
    use crate::mantissa::CLONE_CALLS;
    use crate::{ExactNum, Exponent, RoundingMode};

    fn clones() -> usize {
        CLONE_CALLS.with(|c| c.get())
    }

    /// `3 * 2^(EXPONENT_MIN + 1) * 2^-20`: a subnormal (its mantissa has leading zero bits).
    fn subnormal(p: usize) -> ExactNum {
        ExactNum::from_u8(3, p)
            .ldexp(Exponent::MIN + 1, p, RoundingMode::ToEven)
            .ldexp(-20, p, RoundingMode::ToEven)
    }

    /// No operation copies an operand, subnormal or not: the number of `Mantissa::clone` calls made while
    /// an operation runs is zero, for the four borrowed-borrowed forms, `sqr`, and the owned forms, with the
    /// subnormal operand on either side. (A subnormal operand used to be cloned once by `normalize`; a subnormal divisor is shifted into a kernel working buffer, which is not a `Mantissa::clone`.)
    #[test]
    fn subnormal_operands_are_not_copied() {
        let p = 192;
        let rm = RoundingMode::ToEven;
        let two = ExactNum::from_u8(2, p);
        let sub = subnormal(p);

        let before = clones();
        let _ = ExactNum::add_ref(&sub, &two, p, rm);
        let _ = ExactNum::add_ref(&two, &sub, p, rm);
        let _ = ExactNum::sub_ref(&sub, &two, p, rm);
        let _ = ExactNum::sub_ref(&two, &sub, p, rm);
        let _ = ExactNum::mul_ref(&sub, &two, p, rm);
        let _ = ExactNum::mul_ref(&two, &sub, p, rm);
        let _ = ExactNum::div_ref(&sub, &two, p, rm);
        let _ = ExactNum::div_ref(&two, &sub, p, rm);
        let _ = sub.sqr(p, rm);
        assert_eq!(clones() - before, 0, "borrowed forms and sqr");

        let before = clones();
        let _ = subnormal(p).add(&two, p, rm);
        let _ = ExactNum::from_u8(2, p).add(&sub, p, rm);
        let _ = subnormal(p).sub(&two, p, rm);
        let _ = ExactNum::from_u8(2, p).sub(&sub, p, rm);
        let _ = subnormal(p).mul(&two, p, rm);
        let _ = ExactNum::from_u8(2, p).mul(&sub, p, rm);
        let _ = subnormal(p).div(&two, p, rm);
        let _ = ExactNum::from_u8(2, p).div(&sub, p, rm);
        assert_eq!(clones() - before, 0, "owned forms");
    }

    /// The borrowed unary kernels write the result's limbs straight from the operand: no
    /// `Mantissa::clone` for a normal, a subnormal or a zero operand, in any rounding mode, for an
    /// exact or a rounding `ldexp`, a normal result or an underflow.
    #[test]
    fn borrowed_unary_kernels_make_no_copy() -> Result<(), String> {
        let p = 192;
        let rm = RoundingMode::ToEven;
        let frac = -ExactNum::from_u8(11, p).div(&ExactNum::from_u8(7, p), p, rm);
        let sub = subnormal(p);
        let zero = -ExactNum::from_u8(0, p);
        let modes = [
            RoundingMode::ToEven,
            RoundingMode::ToOdd,
            RoundingMode::Up,
            RoundingMode::Down,
            RoundingMode::ToZero,
            RoundingMode::FromZero,
            RoundingMode::None,
        ];
        for (name, x) in [("fraction", &frac), ("subnormal", &sub), ("zero", &zero)] {
            let before = clones();
            let _ = x.abs_ref();
            let _ = x.neg_ref();
            let _ = x.floor_ref();
            for rm in modes {
                for (n, q) in [(-3, 53), (5, 256), (Exponent::MIN, 64), (-1, 192)] {
                    let _ = x.ldexp_ref(n, q, rm);
                }
            }
            if clones() != before {
                return Err(format!(
                    "{name}: {} Mantissa::clone calls",
                    clones() - before
                ));
            }
        }
        Ok(())
    }
}

#[cfg(test)]
mod round_op_flag_tests {
    use crate::{ExactNum, RoundingMode};

    // `round` used to keep the operand's per-operation flag, so `inexact()` reported the
    // operation that made the operand instead of this rounding.
    #[test]
    fn round_reports_its_own_rounding() -> Result<(), crate::Error> {
        let x = ExactNum::from_mag_parts(0xC000_0000_0000_0000, -1, 64)?; // 0.375, exact
        assert!(!x.inexact());
        for rm in [
            RoundingMode::ToEven,
            RoundingMode::ToOdd,
            RoundingMode::Up,
            RoundingMode::Down,
            RoundingMode::ToZero,
            RoundingMode::FromZero,
            RoundingMode::None,
        ] {
            let y = ExactNum::from_mag_parts(0xC000_0000_0000_0000, -1, 64)?.round(0, rm);
            assert!(y.inexact(), "{rm:?}");
            assert!(y.inexact_accumulated(), "{rm:?}");
            let z = y.round(64, rm); // nothing left to round
            assert!(!z.inexact(), "{rm:?}");
            assert!(z.inexact_accumulated(), "{rm:?}");
        }
        // MODE-SUBSET mode-specific: these round a positive subnormal to an inexact 0 (ToOdd is nearest with ties to
        // odd, like ToEven); Up and FromZero round it up to an inexact 1, asserted below
        for rm in [
            RoundingMode::ToEven,
            RoundingMode::ToOdd,
            RoundingMode::ToZero,
            RoundingMode::Down,
            RoundingMode::None,
        ] {
            // a subnormal operand rounded to an integer is an inexact zero
            let t = ExactNum::from_mag_parts(0xC000_0000_0000_0000, crate::EXPONENT_MIN + 5, 64)?
                .round(0, rm);
            assert!(t.is_zero() && t.inexact(), "{rm:?}");
        }
        // MODE-SUBSET mode-specific: the two modes that round a positive subnormal up, to an inexact 1
        for rm in [RoundingMode::Up, RoundingMode::FromZero] {
            let t = ExactNum::from_mag_parts(0xC000_0000_0000_0000, crate::EXPONENT_MIN + 5, 64)?
                .round(0, rm);
            assert_eq!(t.compare(&ExactNum::from_u8(1, 64)), Some(0), "{rm:?}");
            assert!(t.inexact() && t.inexact_accumulated(), "{rm:?}");
        }
        let w =
            ExactNum::from_mag_parts(0xC000_0000_0000_0000, 2, 64)?.round(1, RoundingMode::ToEven); // 3.0 exact
        assert!(!w.inexact());
        assert!(!w.inexact_accumulated());
        Ok(())
    }
}

#[cfg(test)]
mod underflow_zero_flag_tests {
    use crate::{Consts, ExactNum, RoundingMode, EXPONENT_MIN};

    // `log(x, base)` rounded at the word size (`round_p(p)`), not at `p`, unlike every other
    // correctly rounded function: at `p = 200` it returned a 256-bit value.
    #[test]
    fn log_with_a_base_rounds_at_the_requested_precision() -> Result<(), crate::Error> {
        let mut cc = Consts::new()?;
        let r = ExactNum::from_u8(3, 64).log(
            &ExactNum::from_u8(2, 64),
            200,
            RoundingMode::ToZero,
            &mut cc,
        );
        let on_grid = ExactNum::add_ref(&r, &ExactNum::new(64), 200, RoundingMode::ToZero);
        assert!(r == on_grid && r.inexact());
        Ok(())
    }

    // The exact squaring behind an integer power used to flush a tiny partial product to a fresh
    // exact zero, so an integer power of a tiny subnormal number was an exact zero in
    // every mode, even `Up`, where the result is the smallest subnormal number.
    #[test]
    fn power_of_a_tiny_subnormal_is_not_an_exact_zero() -> Result<(), crate::Error> {
        let mut cc = Consts::new()?;
        let x = ExactNum::from_mag_parts(0xC000_0000_0000_0000, EXPONENT_MIN - 17, 64)?;
        let three = ExactNum::from_u8(3, 64);
        let up = x.pow(&three, 53, RoundingMode::Up, &mut cc);
        assert!(up.is_positive() && !up.is_zero());
        assert!(up.inexact());
        let tz = x.pow(&three, 53, RoundingMode::ToZero, &mut cc);
        assert!(tz.is_zero());
        assert!(tz.inexact());
        // the least positive value is the quantum of the result precision, and far below half of it
        // a nearest mode gives zero
        let up128 = x.pow(&three, 128, RoundingMode::Up, &mut cc);
        assert!(up128 == ExactNum::pow2(EXPONENT_MIN - 128, 128)? && up128.inexact());
        let ne = x.pow(&three, 200, RoundingMode::ToEven, &mut cc);
        assert!(ne.is_zero() && ne.inexact());
        // a power `N / 2` takes the exact square root, then the same integer power
        let r = ExactNum::from_mag_parts(0x9000_0000_0000_0000, EXPONENT_MIN - 17, 64)?; // its root is exact
        let half5 = ExactNum::from_mag_parts(0xA000_0000_0000_0000, 2, 64)?; // 2.5
        let up = r.pow(&half5, 53, RoundingMode::Up, &mut cc);
        assert!(up.is_positive() && !up.is_zero() && up.inexact());
        let tz = r.pow(&half5, 53, RoundingMode::ToZero, &mut cc);
        assert!(tz.is_zero() && tz.inexact());
        // a root that is not exact takes the logarithm path, which also has to round the underflow
        let s = ExactNum::from_mag_parts(0xC000_0000_0000_0000, EXPONENT_MIN - 17, 64)?; // 1.5 * 2^(EMIN - 18)
        let up = s.pow(&half5, 53, RoundingMode::Up, &mut cc);
        assert!(up.is_positive() && !up.is_zero() && up.inexact());
        let tz = s.pow(&half5, 53, RoundingMode::ToZero, &mut cc);
        assert!(tz.is_zero() && tz.inexact());
        let sq = ExactNum::mul_ref(&x, &x, 53, RoundingMode::ToZero); // flushed to zero
        assert!(sq.is_zero() && sq.inexact());
        Ok(())
    }
}

// The raw limbs below are 64-bit words.
#[cfg(all(test, not(target_pointer_width = "32")))]
mod full_prec_subnormal_tests {
    use super::{RawKind, RawParts};
    use crate::{Error, ExactNum, Exponent, Word, EXPONENT_MIN};

    fn raw(words: &[Word], negative: bool, exponent: Exponent) -> Result<ExactNum, Error> {
        ExactNum::from_raw_parts(&RawParts {
            kind: RawKind::Finite,
            words,
            precision: words.len() * crate::WORD_BIT_SIZE,
            negative,
            exponent,
            inexact: false,
            op_inexact: false,
        })
    }

    // A full-precision sum or product below the normal range was cut to the words of its
    // normalized mantissa before the subnormal shift, which dropped the low word.
    #[test]
    fn full_prec_keeps_every_bit_of_a_subnormal_result() -> Result<(), Error> {
        // a 192-bit subnormal number whose top word is zero: 0xAAAAAAA_AAAAAAAAAAAAAAAA * 2^(EMIN - 192)
        let x = raw(&[0xAAAA_AAAA_AAAA_AAAA, 0x0AAA_AAAA, 0], true, EXPONENT_MIN)?;
        let one = raw(&[0x8000_0000_0000_0000], false, 1)?;
        let twice = raw(&[0x5555_5555_5555_5554, 0x1555_5555, 0], true, EXPONENT_MIN)?;
        assert!(x.is_negative() && !x.is_zero());
        assert!(twice.is_negative() && !twice.is_zero());
        assert!(ExactNum::mul_full_prec(&x, &one) == x);
        assert!(ExactNum::add_full_prec(&x, &x) == twice);
        Ok(())
    }
}

/// What a [`RawParts`] describes.
#[derive(Debug, PartialEq, Eq)]
pub enum RawKind {
    /// A non-zero finite value (normal, or subnormal at `EXPONENT_MIN`).
    Finite,
    /// Zero; the sign is in `negative`.
    Zero,
    /// Infinity; the sign is in `negative`.
    Inf,
    /// Not a number.
    NaN,
}

/// Borrowed raw representation of an [`ExactNum`], produced by [`ExactNum::as_raw_parts`] and
/// consumed by [`ExactNum::from_raw_parts`].
///
/// ## Contract
///
///  - `words` is the mantissa, least-significant word first (little-endian word order, native
///    bit order inside a word). `Word` is `u64` (`u32` on 32-bit targets), `WORD_BIT_SIZE` bits.
///  - `precision` is the stored mantissa width in bits and always equals
///    `words.len() * WORD_BIT_SIZE` (a number created at precision `p` stores
///    `ceil(p / WORD_BIT_SIZE)` words, so `p = 1` reports `WORD_BIT_SIZE`). No requested
///    precision is kept apart from the word count: a value rounded at `p = 100` is stored in
///    128 bits whose low 28 are zero, so the round trip loses nothing and later operations,
///    which take their precision as an argument, behave identically.
///  - Finite value `= (-1)^negative · M · 2^(exponent − precision)`, where `M` is the unsigned
///    integer formed by `words`; equivalently `0.1m… · 2^exponent` for a normal value.
///  - Normal: the top bit of the last word is set and
///    `EXPONENT_MIN <= exponent <= EXPONENT_MAX`, i.e. `|exponent| <= 2^62 − 1`.
///  - Subnormal: top bit clear (leading zero bits or words allowed), mantissa non-zero,
///    `exponent == EXPONENT_MIN`.
///  - Zero: `kind == Zero`, every word 0, `exponent == 0`, sign of zero in `negative`;
///    a zero may carry `inexact` and `op_inexact` (an underflow to zero is inexact).
///  - Inf / NaN: `words` empty, `precision == 0`, `exponent == 0`, `inexact == false`;
///    `op_inexact == false`; `negative` is the sign of the infinity and is `false` for NaN. A
///    NaN's error kind is not carried.
///  - `inexact` is the accumulated inexact flag (see `ExactNum::inexact_accumulated`) and
///    `op_inexact` the per-operation flag (see `ExactNum::inexact`); `op_inexact` implies
///    `inexact`.
#[derive(Debug)]
pub struct RawParts<'a> {
    /// Finite, Zero, Inf or NaN.
    pub kind: RawKind,
    /// Mantissa words, least-significant first.
    pub words: &'a [Word],
    /// Stored width in bits, `words.len() * WORD_BIT_SIZE`.
    pub precision: usize,
    /// Sign.
    pub negative: bool,
    /// Binary exponent of `0.1m…` form.
    pub exponent: Exponent,
    /// Accumulated inexact flag.
    pub inexact: bool,
    /// Per-operation inexact flag; implies `inexact`.
    pub op_inexact: bool,
}

impl RawParts<'_> {
    fn special(kind: RawKind, negative: bool) -> Self {
        RawParts {
            kind,
            words: &[],
            precision: 0,
            negative,
            exponent: 0,
            inexact: false,
            op_inexact: false,
        }
    }

    /// Number of bits from the lowest bit up to and including the highest set bit of `words`;
    /// equals `precision` for a normal value and 0 for zero.
    ///
    /// ## Errors
    ///
    ///  - InvalidArgument: the bit count does not fit in `usize`.
    pub fn significant_bits(&self) -> Result<usize, Error> {
        match self.words.iter().rposition(|w| *w != 0) {
            Some(i) => match self.words.get(i) {
                Some(w) => {
                    let lz =
                        usize::try_from(w.leading_zeros()).map_err(|_| Error::InvalidArgument)?;
                    i.checked_add(1)
                        .and_then(|k| k.checked_mul(WORD_BIT_SIZE))
                        .and_then(|bits| bits.checked_sub(lz))
                        .ok_or(Error::InvalidArgument)
                }
                None => Ok(0),
            },
            None => Ok(0),
        }
    }
}

/// `f()` behind the public precision check: `Err(InvalidArgument)` when `p` is outside
/// `MIN_PRECISION..=MAX_PRECISION`. The internal kernels accept working widths above the ceiling
/// (see `ExactNumNumber::p_assertion`), so a public entry that hands the caller's `p` straight to
/// one checks it here first.
fn with_prec<T>(p: usize, f: impl FnOnce() -> Result<T, Error>) -> Result<T, Error> {
    ExactNumNumber::prec_assertion(p)?;
    f()
}

/// The number-layer borrowed kernels against their by-value forms, called directly: `ExactNum::ldexp`
/// rounds through a toward-zero step and `round_odd_to`, so only these calls reach every rounding mode
/// of `Mantissa::rounded_from` (ties, directed modes, a carry out of the top word).
#[cfg(test)]
mod unary_kernel_tests {
    use super::{ExactNum, ExactNumNumber, Flavor, RawKind, RawParts};
    use crate::{Error, Exponent, RoundingMode, Word, WORD_BIT_SIZE};
    use serde_json::Value;

    const GOLDS: &str = include_str!("../tests/oracle/goldens/unary_ref.jsonl");
    const MODES: [RoundingMode; 7] = [
        RoundingMode::ToEven,
        RoundingMode::ToOdd,
        RoundingMode::Up,
        RoundingMode::Down,
        RoundingMode::ToZero,
        RoundingMode::FromZero,
        RoundingMode::None,
    ];

    /// The finite operands of the golds (each once), with flags `(inexact, op_inexact)`.
    fn operands(flags: (bool, bool)) -> Result<Vec<ExactNumNumber>, String> {
        let mut seen: Vec<String> = Vec::new();
        let mut out = Vec::new();
        for line in GOLDS.lines().filter(|l| !l.trim().is_empty()) {
            let row: Value = serde_json::from_str(line).map_err(|e| e.to_string())?;
            let a = &row["args"][0];
            if a["k"] != "f" || seen.contains(&a.to_string()) {
                continue;
            }
            seen.push(a.to_string());
            let limbs: Vec<Word> = a["m"]
                .as_array()
                .ok_or("m")?
                .iter()
                .map(|w| Word::from_str_radix(w.as_str().unwrap_or("?"), 16))
                .collect::<Result<_, _>>()
                .map_err(|e| e.to_string())?;
            let zero = limbs.iter().all(|w| *w == 0);
            let parts = RawParts {
                kind: if zero { RawKind::Zero } else { RawKind::Finite },
                words: &limbs,
                precision: limbs.len() * WORD_BIT_SIZE,
                negative: a["s"] == "-",
                exponent: if zero { 0 } else { a["e"].as_i64().ok_or("e")? },
                inexact: flags.0,
                op_inexact: flags.1,
            };
            out.push(value_of(ExactNum::from_raw_parts(&parts))?);
        }
        Ok(out)
    }

    fn value_of(x: Result<ExactNum, Error>) -> Result<ExactNumNumber, String> {
        match x.map_err(|e| format!("{e:?}"))?.inner {
            Flavor::Value(v) => Ok(v),
            other => Err(format!("not finite: {:?}", ExactNum { inner: other }.err())),
        }
    }

    /// A fresh number equal to `v` bit for bit, to be moved into the by-value form.
    fn fresh(v: &ExactNumNumber) -> Result<ExactNumNumber, String> {
        let (words, n, s, e, inexact) = v.as_raw_parts();
        let mut r = ExactNumNumber::from_raw_parts(words, n, s, e, inexact)
            .map_err(|err| format!("fresh: {err:?}"))?;
        if let Some(op) = v.op_inexact_raw() {
            r.set_op_inexact(op);
        }
        Ok(r)
    }

    fn full(r: &Result<ExactNumNumber, Error>) -> String {
        match r {
            Ok(v) => format!(
                "{:?} op={:?} prec={}",
                v.as_raw_parts(),
                v.op_inexact_raw(),
                v.precision()
            ),
            Err(e) => format!("err {e:?}"),
        }
    }

    #[test]
    fn number_layer_ldexp_ref_is_bit_identical_in_every_mode() -> Result<(), String> {
        let (mut runs, mut fails) = (0usize, Vec::new());
        for flags in [(false, false), (true, false), (true, true)] {
            for v in operands(flags)? {
                let e = v.exponent();
                let ns: [Exponent; 9] = [
                    0,
                    1,
                    -1,
                    37,
                    -1000,
                    Exponent::MAX,
                    Exponent::MIN,
                    crate::EXPONENT_MAX.saturating_sub(e),
                    crate::EXPONENT_MIN.saturating_sub(e).saturating_sub(5),
                ];
                for n in ns {
                    for p in [64, 128, 192, 320] {
                        for rm in MODES {
                            let got = v.ldexp_ref(n, p, rm);
                            let want = fresh(&v)?.ldexp(n, p, rm);
                            runs += 1;
                            if full(&got) != full(&want) {
                                fails.push(format!(
                                    "{:?} n={n} p={p} {rm:?}: borrowed {} by-value {}",
                                    v.as_raw_parts(),
                                    full(&got),
                                    full(&want)
                                ));
                            }
                        }
                    }
                }
            }
        }
        if fails.is_empty() && runs > 10_000 {
            return Ok(());
        }
        Err(format!(
            "runs={runs} fails={}: {:?}",
            fails.len(),
            fails.iter().take(4).collect::<Vec<_>>()
        ))
    }

    /// Operands the golds do not reach: carries through all-ones words (at the top exponent too, where
    /// `set_precision` stops with an exponent overflow), exact ties, and subnormals.
    fn rounding_edges() -> Result<Vec<ExactNumNumber>, String> {
        let ones = Word::MAX;
        let top = 1 << (WORD_BIT_SIZE - 1);
        let rows: [(&[Word], usize, Exponent); 7] = [
            (&[ones, ones, ones], 3 * WORD_BIT_SIZE, crate::EXPONENT_MAX),
            (&[ones, ones, ones], 3 * WORD_BIT_SIZE, 7),
            (&[top, 0, top | 1], 3 * WORD_BIT_SIZE, -3),
            (&[0, top, top], 3 * WORD_BIT_SIZE, 1),
            (&[1, 0, 0, top], 4 * WORD_BIT_SIZE, 0),
            (
                &[ones, 0, 0x00ff],
                2 * WORD_BIT_SIZE + 8,
                crate::EXPONENT_MIN,
            ),
            (&[5, 0, 0], 3, crate::EXPONENT_MIN),
        ];
        let mut out = Vec::new();
        for (m, n, e) in rows {
            for s in [crate::Sign::Pos, crate::Sign::Neg] {
                let v = ExactNumNumber::from_raw_parts(m, n, s, e, false)
                    .map_err(|err| format!("edge {m:?} {n} {e}: {err:?}"))?;
                out.push(v);
            }
        }
        Ok(out)
    }

    #[test]
    fn number_layer_rounded_to_is_bit_identical_in_every_mode() -> Result<(), String> {
        let (mut runs, mut fails) = (0usize, Vec::new());
        for flags in [(false, false), (true, false), (true, true)] {
            let mut vs = operands(flags)?;
            vs.extend(rounding_edges()?);
            for v in vs {
                let ps = [
                    0, 1, 3, 31, 63, 64, 65, 100, 127, 128, 129, 191, 192, 200, 256, 320, 1000,
                    4096,
                ];
                for p in ps {
                    for rm in MODES {
                        let got = v.rounded_to(p, rm);
                        let mut w = fresh(&v)?;
                        let _ = w.set_precision(p, rm);
                        runs += 1;
                        if full(&got) != full(&Ok(w)) {
                            fails.push(format!(
                                "{:?} p={p} {rm:?}: borrowed {}",
                                v.as_raw_parts(),
                                full(&got)
                            ));
                        }
                    }
                }
            }
        }
        if fails.is_empty() && runs > 10_000 {
            return Ok(());
        }
        Err(format!(
            "runs={runs} fails={}: {:?}",
            fails.len(),
            fails.iter().take(4).collect::<Vec<_>>()
        ))
    }

    #[test]
    fn rounded_to_keeps_inf_and_nan() {
        for x in [super::INF_POS, super::INF_NEG, super::NAN] {
            let got = x.rounded_to(64, RoundingMode::Up);
            assert_eq!(
                format!("{:?}", got.inner),
                format!("{:?}", x.inner),
                "rounded_to of a non-finite"
            );
        }
    }

    #[test]
    fn number_layer_abs_neg_floor_are_bit_identical() -> Result<(), String> {
        let mut fails = Vec::new();
        for flags in [(false, false), (true, false), (true, true)] {
            for v in operands(flags)? {
                let pairs = [
                    ("abs", v.abs(), fresh(&v)?.abs()),
                    ("neg", v.neg(), {
                        let mut w = fresh(&v)?;
                        w.inv_sign();
                        Ok(w)
                    }),
                    ("floor", v.floor_ref(), fresh(&v)?.floor()),
                ];
                for (name, got, want) in pairs {
                    if full(&got) != full(&want) {
                        fails.push(format!(
                            "{name} {}: {} vs {}",
                            full(&Ok(fresh(&v)?)),
                            full(&got),
                            full(&want)
                        ));
                    }
                }
            }
        }
        if fails.is_empty() {
            Ok(())
        } else {
            Err(format!(
                "{} fails: {:?}",
                fails.len(),
                fails.iter().take(4).collect::<Vec<_>>()
            ))
        }
    }
}
