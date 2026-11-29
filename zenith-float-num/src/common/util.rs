// Derived from astro-float (https://github.com/stencillogic/astro-float),
// Copyright (c) 2022 stencillogic, MIT License.
//! Auxiliary functions.

use crate::{
    defs::{DoubleWord, Error, Word, WORD_BIT_SIZE, WORD_MAX, WORD_SIGNIFICANT_BIT},
    RoundingMode,
};

#[cfg(test)]
use crate::{num::ExactNumNumber, Sign, EXPONENT_MIN};

#[cfg(test)]
#[cfg(not(feature = "std"))]
use alloc::vec::Vec;

/// The width (in bits) of a constant that reduces an argument of exponent `e` (`e > 0`) with no
/// loss: `base` bits plus `e` extra bits, so the remainder keeps every bit of `base`. There is no
/// limit on `e`: the width is checked, never capped. A width the exponent arithmetic cannot hold
/// (see `p_assertion`), or that this machine cannot reserve, is `MemoryAllocation`; the reservation
/// is a probe only (nothing is written), so a refusal costs no memory.
pub(crate) fn reduction_width(base: usize, e: crate::defs::Exponent) -> Result<usize, Error> {
    let extra = usize::try_from(e.max(0)).map_err(|_| Error::MemoryAllocation)?;
    let width = base.checked_add(extra).ok_or(Error::MemoryAllocation)?;
    reserve_probe(width)?;
    Ok(width)
}

/// `Ok` when a `width`-bit mantissa is representable (`p_assertion`) and this machine can reserve it; otherwise
/// `MemoryAllocation`, before any series work starts at that width. Nothing is written, so the probe costs no memory.
///
/// The reserved buffer is otherwise unused. Without an observation, LLVM may legally elide
/// `try_reserve_exact` and treat the probe as success; dest-width entry points then fall
/// through to Ziv and report `PrecisionRetryExhausted`. `black_box` keeps the reservation
/// observable, so the outcome cannot depend on inlining.
pub(crate) fn reserve_probe(width: usize) -> Result<(), Error> {
    crate::num::ExactNumNumber::p_assertion(width)?;
    let mut probe: alloc::vec::Vec<Word> = alloc::vec::Vec::new();
    probe.try_reserve_exact(width.div_ceil(WORD_BIT_SIZE))?;
    core::hint::black_box(&probe);
    Ok(())
}

/// integer logarithm base 2 of a number.
pub fn log2_ceil(mut n: usize) -> usize {
    let mut ret = 0;
    let mut sticky = 0;
    while n > 1 {
        if n & 1 != 0 {
            sticky = 1;
        }
        ret += 1;
        n >>= 1;
    }
    ret + sticky
}

/// integer logarithm base 2 of a number.
pub fn log2_floor(mut n: usize) -> usize {
    let mut ret = 0;
    while n > 1 {
        ret += 1;
        n >>= 1;
    }
    ret
}

/// square root integer approximation.
pub fn sqrt_int(a: u32) -> u32 {
    let a = a as u64;
    let mut x = a;
    for _ in 0..20 {
        if x == 0 {
            break;
        }
        x = (a / x + x) >> 1;
    }
    x as u32
}

/// Clamp a cost computed in `u128` to `u64`.
///
/// This is the single place where an exact cost that does not fit `u64` (or `u128`,
/// passed as `None`) becomes `u64::MAX`, which every comparison treats as larger than
/// any representable cost. Every cost formula is monotone non-decreasing in its cost
/// inputs and, at the precisions where an input is already `u64::MAX`, multiplies that
/// input by a factor of at least 1, so an input clamped at `u64::MAX` stays clamped.
#[inline]
pub(crate) fn cost_from_u128(x: Option<u128>) -> u64 {
    x.and_then(|v| u64::try_from(v).ok()).unwrap_or(u64::MAX)
}

/// Widen a `usize` cost input to `u128`.
///
/// `usize` is at most 64 bits, so every value fits in `u128` and the conversion keeps it
/// unchanged. `unwrap_or(u128::MAX)` is the conversion fallback.
#[inline]
pub(crate) fn wide(x: usize) -> u128 {
    u128::try_from(x).unwrap_or(u128::MAX)
}

/// Sum cost parts with `checked_add`.
///
/// `None` if any part is `None` or the sum overflows `u128`.
#[inline]
pub(crate) fn cost_sum(parts: &[Option<u128>]) -> Option<u128> {
    parts.iter().try_fold(0u128, |acc, part| -> Option<u128> {
        acc.checked_add((*part)?)
    })
}

/// Multiply two cost factors with `checked_mul`.
///
/// `None` means the exact value does not fit `u128`.
#[inline]
pub(crate) fn cost_product(a: Option<u128>, b: Option<u128>) -> Option<u128> {
    a?.checked_mul(b?)
}

/// Cost of multiplying two numbers of precision `p`.
///
/// Schoolbook `p * p` for `p < 70`. Toom-3 beyond that: `isqrt(p^3)` for `p < 1625`
/// (`p^3 < 2^32`), and `isqrt(p)^3` otherwise (`<= 2^90` for an accepted precision,
/// `p <= 2^60`). The exact integer is then clamped with `cost_from_u128`.
pub fn calc_mul_cost(p: usize) -> u64 {
    let p = wide(p);
    let cost = if p < 70 {
        cost_product(Some(p), Some(p))
    } else if p < 1625 {
        // toom-3
        cost_product(cost_product(Some(p), Some(p)), Some(p)).map(|v| v.isqrt())
    } else {
        // toom-3
        let q = p.isqrt();
        cost_product(cost_product(Some(q), Some(q)), Some(q))
    };
    cost_from_u128(cost)
}

/// Cost of adding or subtracting two numbers of precision `p`: the value `p` itself.
///
/// `usize` is at most 64 bits, so `p` fits in `u64`.
#[inline]
pub fn calc_add_cost(p: usize) -> u64 {
    cost_from_u128(Some(wide(p)))
}

/// Fixed part of the extra-precision budget of a correct-rounding retry loop, in words.
///
/// A Ziv loop for a result of `p` bits may work at up to `max(p + 16384, 3p)` bits on 64-bit
/// words (`p + max(WORD_BIT_SIZE * MAX_PREC_RETRY, 2p)`) before returning
/// `NaN(PrecisionRetryExhausted)`; see [`prec_retry_budget`].
pub const MAX_PREC_RETRY: usize = 256;

/// Largest decimal exponent magnitude the decimal conversion tests exercise; numbers whose binary
/// exponent magnitude exceeds it skip the decimal round trip. Decimal conversion itself has no such limit.
pub const MAX_DEC_SCALE: usize = 1_000_000;

/// Number of working bits a correct-rounding retry loop may add to `p` before it gives up.
///
/// This is `max(WORD_BIT_SIZE * MAX_PREC_RETRY, 2 * p)`, so the loop may work at up to `3p` bits
/// (never fewer than `p + 16384`).
///
/// Why `2p`: when the exact result lies within `2^-(2p+c)` (relative) of a rounding boundary, the
/// working value has to carry about `2p + c` correct bits to fall on one side of it. Two arguments
/// of `p` bits can produce such a result without any special structure: `cos(x)` for `x` the `p`-bit
/// value nearest `4 pi` is `1 - (x - 4 pi)^2 / 2 ~ 1 - 2^-(2p-5)`; `exp(2^-p)` is the midpoint
/// `1 + 2^-p` plus `2^-(2p+1)`; `log1p(2^(1-p))` is a grid point of `p` bits plus a term of relative size `2^-2p`. A budget
/// of a fixed number of extra bits (the old `64 * 256`) is smaller than `p` for `p` above 16384 and
/// ended these in `NaN(PrecisionRetryExhausted)`. A budget of `2p` extra bits reaches `3p`, which is
/// the `2p + c` that such a result needs plus the up-to-20 % overshoot of the last growth step.
///
/// Termination: [`bump_prec_retry`] raises the working precision by at least one word per call
/// (`p_inc` starts at one word and is `round_p(p_wrk / 5)`, never below one word, afterwards), and
/// the limit is a finite number computed from `p` alone, so a loop that never certifies its result
/// (for example an exactly representable result that no finite precision can separate from its
/// boundary) fails with `PrecisionRetryExhausted` after at most `limit / 64` iterations.
#[inline]
pub fn prec_retry_budget(p: usize) -> usize {
    WORD_BIT_SIZE
        .saturating_mul(MAX_PREC_RETRY)
        .max(p.saturating_mul(2))
}

/// True when working precision has grown too far past the requested precision (see [`prec_retry_budget`]).
#[inline]
pub fn prec_retry_exhausted(p_wrk: usize, p: usize) -> bool {
    p_wrk > p.saturating_add(prec_retry_budget(p))
}

/// Bump working precision for a correct-rounding retry, or error instead of spinning.
#[inline]
pub fn bump_prec_retry(p_wrk: &mut usize, p_inc: &mut usize, p: usize) -> Result<(), Error> {
    if prec_retry_exhausted(*p_wrk, p) {
        return Err(Error::PrecisionRetryExhausted);
    }
    *p_wrk += *p_inc;
    *p_inc = round_p(*p_wrk / 5);
    Ok(())
}

/// Exponent bound for random test operands. Test support, not API.
#[cfg(test)]
#[doc(hidden)]
pub const TEST_EXP_BOUND: crate::Exponent = 1024;

#[cfg(test)]
pub fn test_loop_count(full: usize) -> usize {
    full.min(200)
}

/// Estimate of a square root at precision `p`.
///
/// The estimate is `log3 * (5 * cost_mul + 2 * cost_add) / 2`, where `log3` is
/// `(floor(log2(p)) * 41349) >> 16`. `cost_mul` and `cost_add` may already be clamped
/// at `u64::MAX`; see `cost_from_u128`. The product is computed in `u128` with checked
/// arithmetic and clamped once.
#[inline]
pub fn calc_sqrt_cost(p: usize, cost_mul: u64, cost_add: u64) -> u64 {
    let log3 = cost_product(Some(wide(log2_floor(p))), Some(41349)).map(|v| v >> 16);
    let weighted = cost_sum(&[
        cost_product(Some(5), Some(u128::from(cost_mul))),
        cost_product(Some(2), Some(u128::from(cost_add))),
    ]);
    cost_from_u128(cost_product(log3, weighted).map(|v| v / 2))
}

/// `a + b + c`. The low limb is written to `r`. The returned carry is the high limb.
///
/// Callers pass a carry of 0 or 1. For that input the result matches the old
/// `_addcarry_u64` / `_addcarry_u32` result on every limb.
#[inline(always)]
pub fn add_carry(a: Word, b: Word, c: Word, r: &mut Word) -> Word {
    let sum = a as DoubleWord + b as DoubleWord + c as DoubleWord;
    *r = sum as Word;
    (sum >> WORD_BIT_SIZE) as Word
}

/// `a - b - c`. The low limb is written to `r`. The returned borrow is 0 or 1.
///
/// Callers pass a borrow of 0 or 1. For that input the result matches the old
/// `_subborrow_u64` / `_subborrow_u32` result on every limb.
#[inline(always)]
pub fn sub_borrow(a: Word, b: Word, c: Word, r: &mut Word) -> Word {
    let v1 = a as DoubleWord;
    let v2 = b as DoubleWord + c as DoubleWord;
    *r = v1.wrapping_sub(v2) as Word;
    Word::from(v1 < v2)
}

// Shift m left by n digits.
pub fn shift_slice_left(m: &mut [Word], n: usize) {
    let idx = n / WORD_BIT_SIZE;
    let shift = n % WORD_BIT_SIZE;
    if idx >= m.len() {
        m.fill(0);
    } else if shift > 0 {
        let mut i = m.len() - 1;
        while i > idx {
            let src = i - idx;
            m[i] = (m[src] << shift) | (m[src - 1] >> (WORD_BIT_SIZE - shift));
            i -= 1;
        }
        m[idx] = m[0] << shift;
        m[..idx].fill(0);
    } else if idx > 0 {
        let r = m.len() - idx;
        m.copy_within(0..r, idx);
        m[..idx].fill(0);
    }
}

// Shift m left by n digits and put result in m2.
pub fn shift_slice_left_copy(m: &[Word], m2: &mut [Word], n: usize) {
    let idx = n / WORD_BIT_SIZE;
    let shift = n % WORD_BIT_SIZE;
    if idx >= m2.len() {
        m2.fill(0);
    } else if shift > 0 {
        m2[..idx].fill(0);
        let mut dst = m2[idx..].iter_mut();
        let src = m.iter();
        let mut prev = 0;
        for (a, b) in src.zip(dst.by_ref()) {
            *b = (prev >> (WORD_BIT_SIZE - shift)) | (*a << shift);
            prev = *a;
        }
        if let Some(b) = dst.next() {
            *b = prev >> (WORD_BIT_SIZE - shift);
        }
        for b in dst {
            *b = 0;
        }
    } else {
        m2[..idx].fill(0);
        let mut dst = m2[idx..].iter_mut();
        for (a, b) in m.iter().zip(dst.by_ref()) {
            *b = *a;
        }
        for b in dst {
            *b = 0;
        }
    }
}

// Shift m right by n digits.
pub fn shift_slice_right(m: &mut [Word], n: usize) {
    let idx = n / WORD_BIT_SIZE;
    let shift = n % WORD_BIT_SIZE;
    if idx >= m.len() {
        m.fill(0);
    } else if shift > 0 {
        let len = m.len();
        let last = len - 1;
        let mut i = 0;
        while idx + i < last {
            let src = idx + i;
            m[i] = (m[src] >> shift) | (m[src + 1] << (WORD_BIT_SIZE - shift));
            i += 1;
        }
        m[i] = m[last] >> shift;
        m[len - idx..].fill(0);
    } else if idx > 0 {
        let r = m.len() - idx;
        m.copy_within(idx.., 0);
        m[r..].fill(0);
    }
}

pub fn count_leading_zeroes_skip_first(m: &[Word]) -> usize {
    let mut iter = m.iter().rev();
    let mut w;
    let mut ret = 0;

    if let Some(v) = iter.next() {
        w = *v & (WORD_MAX >> 1);

        while w == 0 {
            ret += WORD_BIT_SIZE;

            w = match iter.next() {
                Some(v) => *v,
                None => break,
            }
        }

        if w != 0 {
            while w & WORD_SIGNIFICANT_BIT == 0 {
                w <<= 1;
                ret += 1;
            }
        }
    }

    ret
}

pub fn count_leading_ones(m: &[Word]) -> usize {
    let mut ret = 0;

    for &v in m.iter().rev() {
        if v == WORD_MAX {
            ret += WORD_BIT_SIZE;
        } else {
            let mut v = v;

            while v & WORD_SIGNIFICANT_BIT != 0 {
                v <<= 1;
                ret += 1;
            }

            break;
        }
    }

    ret
}

/// Round precision to word bounday.
pub fn round_p(p: usize) -> usize {
    ((p.saturating_add(WORD_BIT_SIZE - 1)) / WORD_BIT_SIZE) * WORD_BIT_SIZE
}

// Convert rounding mode for an opposite sign.
pub fn invert_rm_for_sign(rm: RoundingMode) -> RoundingMode {
    if rm == RoundingMode::Up {
        RoundingMode::Down
    } else if rm == RoundingMode::Down {
        RoundingMode::Up
    } else {
        rm
    }
}

pub fn find_one_from(slice: &[Word], start_pos: usize) -> Option<usize> {
    let start_idx = start_pos / WORD_BIT_SIZE;
    if start_idx >= slice.len() {
        None
    } else {
        let mut iter = slice.iter().rev().skip(start_idx);
        if let Some(v) = iter.next() {
            let mut d = *v;

            let start_bit = start_pos % WORD_BIT_SIZE;
            let mut shift = start_pos;

            d <<= start_bit;

            if d != 0 {
                while d & WORD_SIGNIFICANT_BIT == 0 {
                    d <<= 1;
                    shift += 1;
                }

                return Some(shift);
            }

            shift += WORD_BIT_SIZE - start_bit;

            for v in iter {
                d = *v;

                if d != 0 {
                    while d & WORD_SIGNIFICANT_BIT == 0 {
                        d <<= 1;
                        shift += 1;
                    }

                    return Some(shift);
                }

                shift += WORD_BIT_SIZE;
            }
        }

        None
    }
}

/// Returns random subnormal number.
#[cfg(test)]
pub(crate) fn random_subnormal(p: usize) -> Result<ExactNumNumber, crate::Error> {
    let p = round_p(if p < 3 * WORD_BIT_SIZE { 3 * WORD_BIT_SIZE } else { p });
    let n = p - crate::common::test_rng::random::<usize>() % (2 * WORD_BIT_SIZE) - 1;
    let mut m = Vec::with_capacity(p / WORD_BIT_SIZE);

    for _ in 0..n / WORD_BIT_SIZE {
        m.push(crate::common::test_rng::random::<Word>());
    }

    if !n.is_multiple_of(WORD_BIT_SIZE) {
        let w = (crate::common::test_rng::random::<Word>() | WORD_SIGNIFICANT_BIT)
            >> (WORD_BIT_SIZE - n % WORD_BIT_SIZE);
        m.push(w);
    } else {
        *m.last_mut().ok_or(crate::Error::InvalidArgument)? |= WORD_SIGNIFICANT_BIT;
    }

    m.resize(p / WORD_BIT_SIZE, 0);

    let s = if crate::common::test_rng::random::<u8>() & 1 == 0 {
        Sign::Pos
    } else {
        Sign::Neg
    };

    ExactNumNumber::from_raw_parts(&m, n, s, EXPONENT_MIN, false)
}

#[cfg(test)]
#[inline]
pub fn rand_p() -> usize {
    crate::common::test_rng::random::<usize>() % 1000 + crate::defs::DEFAULT_P
}

#[cfg(test)]
mod carry_tests {
    use super::{add_carry, shift_slice_left, shift_slice_right, sub_borrow};
    use crate::defs::{DoubleWord, Word, WORD_BIT_SIZE, WORD_MAX};

    fn xorshift(state: &mut u64) -> u64 {
        let mut x = *state;
        x ^= x << 13;
        x ^= x >> 7;
        x ^= x << 17;
        if x == 0 {
            x = 0x9E37_79B9_7F4A_7C15;
        }
        *state = x;
        x
    }

    fn word_from(state: &mut u64) -> Word {
        xorshift(state) as Word
    }

    /// Widening reference: `u128` for 64-bit words, `u64` for 32-bit words.
    /// The sum is the low word of `a + b + c` and the carry is the high part,
    /// so a carry of 2 survives when `c` is a full word.
    fn ref_add(a: Word, b: Word, c: Word) -> (Word, Word) {
        let wide = DoubleWord::from(a) + DoubleWord::from(b) + DoubleWord::from(c);
        ((wide >> WORD_BIT_SIZE) as Word, wide as Word)
    }

    /// Widening reference for subtraction. The difference is the low word of
    /// `a - b - c` taken modulo the double word; any high bit set is a borrow.
    fn ref_sub(a: Word, b: Word, c: Word) -> (Word, Word) {
        let wide = DoubleWord::from(a)
            .wrapping_sub(DoubleWord::from(b))
            .wrapping_sub(DoubleWord::from(c));
        (Word::from(wide >> WORD_BIT_SIZE != 0), wide as Word)
    }

    fn check_add(a: Word, b: Word, c: Word) {
        let mut got = WORD_MAX;
        let carry = add_carry(a, b, c, &mut got);
        let (want_c, want_r) = ref_add(a, b, c);
        assert_eq!(got, want_r, "sum {a}+{b}+{c}");
        assert_eq!(carry, want_c, "carry {a}+{b}+{c}");
        let wide = a as DoubleWord + b as DoubleWord + c as DoubleWord;
        let back = got as DoubleWord + ((carry as DoubleWord) << WORD_BIT_SIZE);
        assert_eq!(back, wide, "wide sum {a}+{b}+{c}");
    }

    fn check_sub(a: Word, b: Word, c: Word) {
        let mut got = 0;
        let borrow = sub_borrow(a, b, c, &mut got);
        let (want_b, want_r) = ref_sub(a, b, c);
        assert_eq!(got, want_r, "diff {a}-{b}-{c}");
        assert_eq!(borrow, want_b, "borrow {a}-{b}-{c}");
    }

    #[test]
    fn carry_and_borrow_edges() {
        let edges = [0, 1, WORD_MAX - 1, WORD_MAX];
        for &a in &edges {
            for &b in &edges {
                for c in [0, 1] {
                    check_add(a, b, c);
                    check_sub(a, b, c);
                }
            }
        }
    }

    #[test]
    fn carry_and_borrow_random_limbs() {
        let mut state = 0xC0FF_EE00_D15E_A5E5_u64;
        for _ in 0..4096 {
            let a = word_from(&mut state);
            let b = word_from(&mut state);
            let full = word_from(&mut state);
            check_add(a, b, full);
            check_sub(a, b, full);
            check_add(a, b, full & 1);
            check_sub(a, b, full & 1);
        }
    }

    fn chain_add(a: &[Word], b: &[Word]) -> (Vec<Word>, Word) {
        chain_add_in(a, b, 0)
    }

    fn chain_add_in(a: &[Word], b: &[Word], carry_in: Word) -> (Vec<Word>, Word) {
        let mut out = vec![0; a.len()];
        let mut carry = carry_in;
        for i in 0..a.len() {
            carry = add_carry(a[i], b[i], carry, &mut out[i]);
        }
        (out, carry)
    }

    fn chain_add_ref(a: &[Word], b: &[Word]) -> (Vec<Word>, Word) {
        chain_add_ref_in(a, b, 0)
    }

    fn chain_add_ref_in(a: &[Word], b: &[Word], carry_in: Word) -> (Vec<Word>, Word) {
        let mut out = vec![0; a.len()];
        let mut carry = carry_in;
        for i in 0..a.len() {
            let (next, limb) = ref_add(a[i], b[i], carry);
            out[i] = limb;
            carry = next;
        }
        (out, carry)
    }

    fn chain_sub(a: &[Word], b: &[Word]) -> (Vec<Word>, Word) {
        chain_sub_in(a, b, 0)
    }

    fn chain_sub_in(a: &[Word], b: &[Word], borrow_in: Word) -> (Vec<Word>, Word) {
        let mut out = vec![0; a.len()];
        let mut borrow = borrow_in;
        for i in 0..a.len() {
            borrow = sub_borrow(a[i], b[i], borrow, &mut out[i]);
        }
        (out, borrow)
    }

    fn chain_sub_ref(a: &[Word], b: &[Word]) -> (Vec<Word>, Word) {
        chain_sub_ref_in(a, b, 0)
    }

    fn chain_sub_ref_in(a: &[Word], b: &[Word], borrow_in: Word) -> (Vec<Word>, Word) {
        let mut out = vec![0; a.len()];
        let mut borrow = borrow_in;
        for i in 0..a.len() {
            let (next, limb) = ref_sub(a[i], b[i], borrow);
            out[i] = limb;
            borrow = next;
        }
        (out, borrow)
    }

    #[test]
    fn carry_chains_on_max_zero_and_random() {
        for len in 1..9 {
            let max = vec![WORD_MAX; len];
            let zero = vec![0; len];
            assert_eq!(chain_add(&max, &max), chain_add_ref(&max, &max));
            assert_eq!(chain_add(&max, &zero), chain_add_ref(&max, &zero));
            assert_eq!(chain_sub(&zero, &max), chain_sub_ref(&zero, &max));
            assert_eq!(chain_sub(&max, &max), chain_sub_ref(&max, &max));
            let (sum, carry) = chain_add(&max, &max);
            assert_eq!(sum[0], WORD_MAX - 1);
            assert!(sum[1..].iter().all(|&w| w == WORD_MAX));
            assert_eq!(carry, 1);
            let (diff, borrow) = chain_sub(&zero, &max);
            assert_eq!(diff[0], 1);
            assert!(diff[1..].iter().all(|&w| w == 0));
            assert_eq!(borrow, 1);
        }

        let mut state = 0x1234_5678_9ABC_DEF0_u64;
        for len in [1usize, 2, 3, 8] {
            for _ in 0..64 {
                let mut a = Vec::new();
                let mut b = Vec::new();
                for _ in 0..len {
                    a.push(word_from(&mut state));
                    b.push(word_from(&mut state));
                }
                assert_eq!(chain_add(&a, &b), chain_add_ref(&a, &b));
                assert_eq!(chain_sub(&a, &b), chain_sub_ref(&a, &b));
            }
        }
    }

    #[test]
    fn carry_chains_eight_limbs_all_max() {
        let max = [WORD_MAX; 8];
        let zero = [0; 8];
        for cin in [0, 1] {
            let sum = chain_add_in(&max, &max, cin);
            assert_eq!(sum, chain_add_ref_in(&max, &max, cin));
            assert_eq!(sum.0[0], WORD_MAX - 1 + cin);
            assert!(sum.0[1..].iter().all(|&w| w == WORD_MAX));
            assert_eq!(sum.1, 1);

            let ripple = chain_add_in(&max, &zero, cin);
            assert_eq!(ripple, chain_add_ref_in(&max, &zero, cin));
            assert_eq!(ripple, (vec![if cin == 1 { 0 } else { WORD_MAX }; 8], cin));

            let diff = chain_sub_in(&zero, &max, cin);
            assert_eq!(diff, chain_sub_ref_in(&zero, &max, cin));
            assert_eq!(diff.0[0], 1 - cin);
            assert!(diff.0[1..].iter().all(|&w| w == 0));
            assert_eq!(diff.1, 1);

            let same = chain_sub_in(&max, &max, cin);
            assert_eq!(same, chain_sub_ref_in(&max, &max, cin));
            assert_eq!(same, (vec![if cin == 1 { WORD_MAX } else { 0 }; 8], cin));
        }
    }

    fn shl1(m: &mut [Word]) {
        let mut carry = 0;
        for w in m.iter_mut() {
            let next = *w >> (WORD_BIT_SIZE - 1);
            *w = (*w << 1) | carry;
            carry = next;
        }
    }

    fn shr1(m: &mut [Word]) {
        let mut carry = 0;
        for w in m.iter_mut().rev() {
            let next = *w & 1;
            *w = (*w >> 1) | (carry << (WORD_BIT_SIZE - 1));
            carry = next;
        }
    }

    fn check_shift(src: &[Word], n: usize) {
        let dup = || {
            let mut v = Vec::with_capacity(src.len());
            v.extend(src.iter().copied());
            v
        };
        let mut got_l = dup();
        let mut want_l = dup();
        shift_slice_left(&mut got_l, n);
        for _ in 0..n {
            shl1(&mut want_l);
        }
        assert_eq!(got_l, want_l, "left {n} {src:?}");

        let mut got_r = dup();
        let mut want_r = dup();
        shift_slice_right(&mut got_r, n);
        for _ in 0..n {
            shr1(&mut want_r);
        }
        assert_eq!(got_r, want_r, "right {n} {src:?}");
    }

    #[test]
    fn shifts_match_one_bit_reference() {
        let patterns: &[&[Word]] =
            &[&[], &[0], &[1], &[WORD_MAX], &[1, 0], &[WORD_MAX, WORD_MAX], &[0, 1, WORD_MAX]];
        let widths = [0, 1, WORD_BIT_SIZE - 1, WORD_BIT_SIZE, WORD_BIT_SIZE + 1, 3 * WORD_BIT_SIZE];
        for src in patterns {
            for n in widths {
                check_shift(src, n);
            }
        }
        let mut state = 0x0F1E_2D3C_4B5A_6978_u64;
        for _ in 0..128 {
            let len = (word_from(&mut state) as usize) % 6;
            let mut src = Vec::new();
            for _ in 0..len {
                src.push(word_from(&mut state));
            }
            let n = (word_from(&mut state) as usize) % (8 * WORD_BIT_SIZE);
            check_shift(&src, n);
        }
    }
}

#[cfg(test)]
mod retry_budget_tests {
    use super::{bump_prec_retry, prec_retry_budget, prec_retry_exhausted, round_p};
    use crate::defs::{Error, WORD_BIT_SIZE};

    #[test]
    fn budget_is_the_larger_of_the_fixed_part_and_twice_p() {
        // 64 * 256 = 16384 extra bits up to p = 8192, then 2p
        assert_eq!(prec_retry_budget(64), 16384);
        assert_eq!(prec_retry_budget(8192), 16384);
        assert_eq!(prec_retry_budget(8256), 16512);
        assert_eq!(prec_retry_budget(100_032), 200_064);
        assert_eq!(prec_retry_budget(usize::MAX), usize::MAX);
    }

    #[test]
    fn exhausted_exactly_above_three_p_for_large_p() {
        let p = 100_032;
        assert!(!prec_retry_exhausted(3 * p, p));
        assert!(prec_retry_exhausted(3 * p + 1, p));
        // the old fixed budget gave up at p + 16384
        assert!(!prec_retry_exhausted(p + 16385, p));
    }

    #[test]
    fn small_p_keeps_the_fixed_budget() {
        let p = 128;
        assert!(!prec_retry_exhausted(p + 16384, p));
        assert!(prec_retry_exhausted(p + 16385, p));
    }

    #[test]
    fn a_loop_that_never_certifies_ends_in_an_error_after_a_bounded_number_of_steps() {
        for p in [64, 128, 1000, 20_032, 100_032] {
            let p = round_p(p);
            let mut p_inc = WORD_BIT_SIZE;
            let mut p_wrk = p + p_inc;
            let mut steps = 0_usize;
            let limit = p + prec_retry_budget(p);
            loop {
                match bump_prec_retry(&mut p_wrk, &mut p_inc, p) {
                    Ok(()) => steps += 1,
                    Err(e) => {
                        assert_eq!(e, Error::PrecisionRetryExhausted);
                        break;
                    }
                }
                // every step adds at least one word, so the loop cannot outlast limit / 64 steps
                assert!(steps <= limit / WORD_BIT_SIZE + 1, "p = {p}: {steps} steps");
            }
            assert!(p_wrk > limit);
            assert!(
                p_wrk <= limit * 6 / 5 + WORD_BIT_SIZE,
                "p = {p}: stopped at {p_wrk}"
            );
        }
    }
}

#[cfg(test)]
mod cost_overflow_tests {
    #[cfg(not(feature = "std"))]
    use alloc::vec;
    #[cfg(not(feature = "std"))]
    use alloc::vec::Vec;

    /// Exact `f(p)` in `u128`, then `min(f(p), u64::MAX)`.
    /// `p < 1625` uses `p^3` (`p^3 < 2^32`); `p >= 1625` uses `isqrt(p)^3` (`<= 2^90` for `p <= 2^60`).
    fn mul_cost_oracle(p: u128) -> u128 {
        let f = if p < 70 {
            p * p
        } else if p < 1625 {
            (p * p * p).isqrt()
        } else {
            let q = p.isqrt();
            q * q * q
        };
        f.min(u128::from(u64::MAX))
    }

    fn precisions() -> Vec<usize> {
        let mut ps = vec![
            // 1: smallest accepted precision; schoolbook branch, f(1) = 1*1 = 1.
            1,
            // 69: last p of the schoolbook branch (p < 70); 69*69 = 4_761.
            69,
            // 70: first p of the isqrt(p^3) branch; 70^3 = 343_000.
            70,
            // 1624^3 = 4_283_098_624 < 2^32: last p of the isqrt(p^3) branch.
            1624,
            // 1625: first p of the isqrt(p)^3 branch; 40^2 = 1_600 <= 1625 < 1_681 = 41^2.
            1625,
            // 2_643_875 = 1626^2 - 1, so isqrt = 1625; 1625^3 = 4_291_015_625 <= u32::MAX: last p before the u32 cube overflow.
            2_643_875,
            // 1626^3 = 4_298_942_376 > u32::MAX: first 32-bit overflow.
            2_643_876,
            // 2^30 - 2 = usize::MAX / 4 - 1: equals MAX_PRECISION on 32-bit targets. isqrt = 32_767; 32_767^3 = 35_181_150_961_663 > u32::MAX and fits u64.
            (1_usize << 30) - 2,
        ];
        #[cfg(target_pointer_width = "64")]
        {
            // 2^32 + 1: low 32 bits are 1, so a u32 truncation of p is 1; first listed p above 2^32.
            ps.push((1_usize << 32) + 1);
            // 2^42: isqrt = 2^21 = 2_097_152, cube = 2^63 < u64::MAX: last listed power of two below the clamp.
            ps.push(1_usize << 42);
            // 2^43: isqrt = 2_965_820, cube ~2^64.4: first clamped value region.
            ps.push(1_usize << 43);
            // 2^60 - 1: MAX_PRECISION on 64-bit; isqrt = 2^30 - 1, and (2^30 - 1)^3 > u64::MAX, so f(p) clamps.
            ps.push(crate::defs::MAX_PRECISION);
        }
        let max_p = crate::defs::MAX_PRECISION;
        ps.retain(|&p| p <= max_p);
        // (1 << 30) - 2 equals MAX_PRECISION on 32-bit and is already listed; on 64-bit MAX_PRECISION was pushed above. isqrt(2^30 - 2) = 32_767; 32_767^3 = 35_181_150_961_663 > u32::MAX.
        if !ps.contains(&max_p) {
            ps.push(max_p);
        }
        ps
    }

    #[test]
    fn calc_mul_cost_matches_integer_oracle() {
        for p in precisions() {
            assert_eq!(
                u128::from(super::calc_mul_cost(p)),
                mul_cost_oracle(crate::common::util::wide(p)),
                "p = {p}"
            );
        }
    }

    #[test]
    fn calc_sqrt_cost_matches_integer_oracle() {
        for p in precisions() {
            let m = super::calc_mul_cost(p);
            let a = super::calc_add_cost(p);
            let p_u = crate::common::util::wide(p);
            let log3 = crate::common::util::wide((super::log2_floor(p) * 41349) >> 16);
            let oracle =
                (log3 * (5 * mul_cost_oracle(p_u) + 2 * p_u) / 2).min(u128::from(u64::MAX));
            assert_eq!(
                u128::from(super::calc_sqrt_cost(p, m, a)),
                oracle,
                "p = {p}"
            );
        }
    }

    #[test]
    fn cost_overflow_sentinel_at_the_u64_and_u128_bounds() {
        // u128::from(u64::MAX) fits in u64: the largest exact value is kept.
        assert_eq!(super::cost_from_u128(Some(u128::from(u64::MAX))), u64::MAX);
        // u128::from(u64::MAX) - 1 is exact and below the cap.
        assert_eq!(
            super::cost_from_u128(Some(u128::from(u64::MAX) - 1)),
            u64::MAX - 1
        );
        // u128::from(u64::MAX) + 1 is the first value past u64, so it is capped.
        assert_eq!(
            super::cost_from_u128(Some(u128::from(u64::MAX) + 1)),
            u64::MAX
        );
        // None does not fit in u128, so it is capped.
        assert_eq!(super::cost_from_u128(None), u64::MAX);
        // 2^64 * (2^64 - 1) = 2^128 - 2^64 = u128::MAX - 2^64 + 1, and 2^128 - 2^64 fits.
        assert_eq!(
            super::cost_product(Some(1u128 << 64), Some((1u128 << 64) - 1)),
            Some(u128::MAX - (1u128 << 64) + 1)
        );
        // 2^64 * 2^64 = 2^128, which does not fit in u128.
        assert_eq!(
            super::cost_product(Some(1u128 << 64), Some(1u128 << 64)),
            None
        );
        // None propagates even through a zero factor.
        assert_eq!(super::cost_product(None, Some(0)), None);
        // u128::MAX + 0 = u128::MAX, which fits.
        assert_eq!(
            super::cost_sum(&[Some(u128::MAX), Some(0)]),
            Some(u128::MAX)
        );
        // u128::MAX + 1 does not fit in u128.
        assert_eq!(super::cost_sum(&[Some(u128::MAX), Some(1)]), None);
        // A None summand does not fit, so the sum is None.
        assert_eq!(super::cost_sum(&[Some(1), None]), None);
    }

    /// Floor log2, copied so the sqrt oracle does not call `log2_floor`.
    fn log2_floor_ref(mut n: usize) -> usize {
        let mut ret = 0usize;
        while n > 1 {
            ret += 1;
            n >>= 1;
        }
        ret
    }

    /// `calc_add_cost` is `p` widened to `u128` and clamped to `u64`.
    /// Every `usize` fits in `u64`, so the clamp does not change `p`.
    fn add_cost_oracle(p: usize) -> u64 {
        u64::try_from(p).unwrap_or(u64::MAX)
    }

    /// `log3 * (5 * cost_mul + 2 * cost_add) / 2`, then the `u64` clamp.
    /// `log3` is `(floor(log2(p)) * 41349) >> 16`. The product fits in `u128`:
    /// `floor(log2)` is at most 63 and the weighted sum is at most `7 * (2^64 - 1)`.
    fn sqrt_cost_oracle(p: usize, cost_mul: u64, cost_add: u64) -> u64 {
        // `log2_floor_ref` returns `usize`. `From<usize>` is not implemented for `u128`.
        let log2 = match u128::try_from(log2_floor_ref(p)) {
            Ok(v) => v,
            Err(_) => return u64::MAX,
        };
        let log3 = match log2.checked_mul(41_349) {
            Some(v) => v >> 16,
            None => return u64::MAX,
        };
        let weighted = 5u128 * u128::from(cost_mul) + 2u128 * u128::from(cost_add);
        u64::try_from(log3 * weighted / 2).unwrap_or(u64::MAX)
    }

    fn assert_mul_add_sqrt(p: usize) {
        let p_u = u128::try_from(p).unwrap_or(u128::MAX);
        let mul = mul_cost_oracle(p_u);
        let add = add_cost_oracle(p);
        let mul_u = u64::try_from(mul).unwrap_or(u64::MAX);
        assert_eq!(u128::from(super::calc_mul_cost(p)), mul, "mul p={p}");
        assert_eq!(super::calc_add_cost(p), add, "add p={p}");
        assert_eq!(
            super::calc_sqrt_cost(p, mul_u, add),
            sqrt_cost_oracle(p, mul_u, add),
            "sqrt p={p}"
        );
    }

    fn each_listed_precision(mut f: impl FnMut(usize)) {
        // 0: empty mantissa width; schoolbook product is 0 and log2 is 0.
        // 1, 2: smallest positive precisions.
        // 63, 64, 65: neighbors of a 64-bit word. Add cost is still the identity.
        // 69: last schoolbook `p * p`. 70: first `isqrt(p^3)`.
        // 1624: last `isqrt(p^3)` (`1624^3 < 2^32`). 1625: first `isqrt(p)^3` (`40^3 = 64_000`).
        // 2_643_875 = 1626^2 - 1: `isqrt = 1625`, `1625^3 = 4_291_015_625 <= u32::MAX`.
        // 2_643_876 = 1626^2: `1626^3 = 4_298_942_376 > u32::MAX`.
        for p in [0usize, 1, 2, 63, 64, 65, 69, 70, 1624, 1625, 2_643_875, 2_643_876] {
            f(p);
        }
        let max_p = crate::defs::MAX_PRECISION;
        f(max_p);
        if let Some(prev) = max_p.checked_sub(1) {
            f(prev);
        }
        // `u32::MAX` fits in `usize` on every supported target. The next value is `1 << 32`,
        // which exists only when `usize` is wider than 32 bits.
        if let Ok(u32_max) = usize::try_from(u32::MAX) {
            if let Some(prev) = u32_max.checked_sub(1) {
                f(prev);
            }
            f(u32_max);
            if let Some(next) = u32_max.checked_add(1) {
                f(next);
            }
        }
    }

    #[test]
    fn calc_add_cost_matches_integer_oracle_at_the_listed_precisions() {
        each_listed_precision(assert_mul_add_sqrt);
    }

    #[test]
    fn calc_mul_add_sqrt_match_integer_oracle_for_every_p_through_4096() {
        for p in 0..=4096usize {
            assert_mul_add_sqrt(p);
        }
    }

    #[test]
    fn cost_sum_empty_single_and_u128_edges() {
        // `try_fold` on an empty slice returns the accumulator, which starts at 0.
        let empty: [Option<u128>; 0] = [];
        assert_eq!(super::cost_sum(&empty), Some(0));
        assert_eq!(super::cost_sum(&[Some(0u128)]), Some(0));
        assert_eq!(super::cost_sum(&[None]), None);
        // A `None` anywhere in the slice, including between exact parts, makes the sum `None`.
        assert_eq!(super::cost_sum(&[Some(4u128), None, Some(9u128)]), None);
        assert_eq!(super::cost_sum(&[None, Some(4u128), Some(9u128)]), None);
        assert_eq!(super::cost_sum(&[Some(4u128), Some(9u128), None]), None);
        // `u128::MAX + 0` fits. `u128::MAX + 1` does not.
        assert_eq!(
            super::cost_sum(&[Some(u128::MAX), Some(0)]),
            Some(u128::MAX)
        );
        assert_eq!(super::cost_sum(&[Some(u128::MAX), Some(1)]), None);
    }

    #[test]
    fn cost_product_zero_identity_and_u128_edges() {
        // `cost_product` is `a?.checked_mul(b?)`.
        // `Some(0) * Some(x)` and `Some(x) * Some(0)` are `Some(0)`.
        // `Some(1) * Some(x)` is `Some(x)`.
        // `None` on either side is `None`, including when the other side is `Some(0)`:
        // zero does not absorb `None`, and the `?` runs before the multiply.
        let x = 41u128;
        assert_eq!(super::cost_product(Some(0), Some(x)), Some(0));
        assert_eq!(super::cost_product(Some(x), Some(0)), Some(0));
        assert_eq!(super::cost_product(Some(1), Some(x)), Some(x));
        assert_eq!(super::cost_product(Some(x), Some(1)), Some(x));
        assert_eq!(super::cost_product(Some(0), None), None);
        assert_eq!(super::cost_product(None, Some(0)), None);
        assert_eq!(super::cost_product(None, Some(x)), None);
        assert_eq!(super::cost_product(Some(x), None), None);
        assert_eq!(super::cost_product(None, None), None);
        // `u128::MAX * 1` fits. `u128::MAX * 2 = 2^128 - 2` does not.
        assert_eq!(
            super::cost_product(Some(u128::MAX), Some(1)),
            Some(u128::MAX)
        );
        assert_eq!(super::cost_product(Some(u128::MAX), Some(2)), None);
    }

    #[test]
    fn wide_zero_and_usize_max_keep_their_values() {
        // `usize` is at most 64 bits, so both values fit in `u128` and `wide` does not
        // take the `u128::MAX` fallback.
        assert_eq!(super::wide(0), 0u128);
        let got = super::wide(usize::MAX);
        assert!(matches!(u128::try_from(usize::MAX), Ok(v) if v == got));
    }
}

#[cfg(test)]
mod reserve_probe_tests {
    use super::reserve_probe;
    use crate::defs::Error;

    #[test]
    fn reserve_probe_at_dest_2_59_is_memory_allocation() {
        // Release + LTO may legally elide an unobserved try_reserve and return Ok(());
        // dest 2^59 must stay MemoryAllocation.
        assert_eq!(reserve_probe(1usize << 59), Err(Error::MemoryAllocation));
    }
}
