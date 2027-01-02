//! Clebsch-Gordan coefficients and Wigner 3j/6j symbols (survey rows
//! R090/R370/C292/C300, family `clebsch-gordan`).
//!
//! Quantum numbers are exact discrete inputs, never reals to enclose over:
//! every argument is the doubled value `2j` (resp. `2m`) as an `i64`, so
//! half-integer angular momenta are represented exactly. The value of each
//! symbol is `sign * sqrt(num / den)` with exact integers `num` and `den`
//! (the Racah formulas: a factorial-ratio prefactor times a finite
//! alternating sum of factorial ratios). The prefactor and the sum are
//! evaluated in prime-exponent form, so no gcd or big division is needed,
//! and the final square root is rounded by exact comparison of the
//! candidate's square against `num / den`: correctly rounded in every
//! rounding mode, with ties decided exactly.
//!
//! Contract. A negative `2j`, a `|2m| > 2j`, or a parity mismatch
//! (`2j - 2m` odd) is not a quantum number: `NaN(InvalidArgument)`. Valid
//! quantum numbers that violate a selection rule (the `m` sum, a triangle
//! condition, or a triad parity) are the exact `0`. The exact substrate is
//! bounded: when a Racah factorial argument or the sum width would exceed
//! [`MAX_FACTORIAL_ARG`], the result is `NaN(MemoryAllocation)`, a resource
//! refusal, never a wrong value. Selection-rule zeros are decided before
//! that bound, so they answer at any magnitude.

use alloc::vec::Vec;
use core::cmp::Ordering;

use crate::defs::Error;
use crate::defs::RoundingMode;
use crate::integer::ExactInt;
use crate::{ExactNum, INF_NEG, INF_POS};

/// Largest Racah factorial argument (and sum width) the exact substrate
/// builds. Doubled quantum-number sums past roughly twice this are a
/// resource refusal; see the module contract.
const MAX_FACTORIAL_ARG: i64 = 4096;

/// One exact symbol value: `(-1)^neg * sqrt(num / den)`, `num > 0`, `den > 0`.
struct ExactValue {
    neg: bool,
    num: ExactInt,
    den: ExactInt,
}

/// The outcome of one symbol kernel before rounding.
enum Kernel {
    /// A selection-rule zero.
    Zero,
    /// Not valid quantum numbers.
    Invalid,
    /// Past the exact-substrate bound.
    Resource,
    /// A nonzero exact value.
    Value(ExactValue),
}

/// Primes up to `n` by sieve; `n` is at most [`MAX_FACTORIAL_ARG`].
fn primes_up_to(n: i64) -> Vec<i64> {
    let n = usize::try_from(n).unwrap_or(0);
    let mut sieve = alloc::vec![true; n + 1];
    let mut primes = Vec::new();
    for i in 2..=n {
        if sieve[i] {
            primes.push(i64::try_from(i).unwrap_or(0));
            let mut j = i * i;
            while j <= n {
                sieve[j] = false;
                j += i;
            }
        }
    }
    primes
}

/// The exponent of prime `p` in `arg!` (Legendre), `arg >= 0`.
fn factorial_prime_exp(p: i64, mut arg: i64) -> i64 {
    let mut e = 0i64;
    while arg >= p {
        arg /= p;
        e += arg;
    }
    e
}

/// Prime exponents of a product of factorials: `terms` is `(arg, coeff)`
/// for `prod (arg!)^coeff`; the result is aligned with `primes`.
fn factorial_exponents(primes: &[i64], terms: &[(i64, i64)]) -> Vec<i64> {
    let mut out = alloc::vec![0i64; primes.len()];
    for &(arg, coeff) in terms {
        if coeff == 0 || arg < 2 {
            continue;
        }
        for (slot, &p) in out.iter_mut().zip(primes.iter()) {
            if p > arg {
                break;
            }
            *slot += coeff * factorial_prime_exp(p, arg);
        }
    }
    out
}

/// `prod p^e` over the positive exponents, aligned with `primes`.
fn prime_product(primes: &[i64], exps: &[i64]) -> ExactInt {
    let mut acc = ExactInt::one();
    for (&p, &e) in primes.iter().zip(exps.iter()) {
        if e > 0 {
            let base = ExactInt::from_u64(u64::try_from(p).unwrap_or(1));
            acc = acc.mul(&base.pow(u64::try_from(e).unwrap_or(0)));
        }
    }
    acc
}

/// One factorial argument of a Racah sum term: `base + slope * t`, with
/// `slope` in `{+1, -1}`.
struct FactArg {
    base: i64,
    slope: i64,
}

impl FactArg {
    fn at(&self, t: i64) -> i64 {
        self.base + self.slope * t
    }
}

/// A Racah sum `S = sum_t (-1)^t * prod(num_args!) / prod(den_args!)` over
/// the integers `t` keeping every factorial argument nonnegative, combined
/// with a prefactor whose prime exponents are `prefactor` (the squared
/// symbol is `prefactor * S^2` in prime-exponent form). `phase_odd` is the
/// overall sign parity. Returns the exact value, or `Zero` when `S` is 0.
fn racah_value(
    phase_odd: bool,
    prefactor_terms: &[(i64, i64)],
    extra_factor: i64,
    num_args: &[FactArg],
    den_args: &[FactArg],
) -> Kernel {
    // The t range keeping every argument nonnegative.
    let mut t_lo = i64::MIN / 4;
    let mut t_hi = i64::MAX / 4;
    let mut max_arg = 0i64;
    for arg in num_args.iter().chain(den_args.iter()) {
        if arg.slope > 0 {
            t_lo = t_lo.max(-arg.base);
        } else {
            t_hi = t_hi.min(arg.base);
        }
    }
    if t_lo > t_hi {
        return Kernel::Zero;
    }
    for arg in num_args.iter().chain(den_args.iter()) {
        max_arg = max_arg.max(arg.at(t_lo)).max(arg.at(t_hi));
    }
    for &(arg, _) in prefactor_terms {
        max_arg = max_arg.max(arg);
    }
    max_arg = max_arg.max(extra_factor);
    if max_arg > MAX_FACTORIAL_ARG || t_hi - t_lo > MAX_FACTORIAL_ARG {
        return Kernel::Resource;
    }
    let primes = primes_up_to(max_arg);
    // B, the common denominator of S, in prime exponents: the max over t of
    // each prime's exponent in the term denominator.
    let mut den_max = alloc::vec![0i64; primes.len()];
    let mut t = t_lo;
    while t <= t_hi {
        let terms: Vec<(i64, i64)> = den_args.iter().map(|a| (a.at(t), 1)).collect();
        let exps = factorial_exponents(&primes, &terms);
        for (slot, e) in den_max.iter_mut().zip(exps.iter()) {
            *slot = (*slot).max(*e);
        }
        t += 1;
    }
    // A = S * B, an exact signed integer sum.
    let mut sum = ExactInt::zero();
    let mut t = t_lo;
    while t <= t_hi {
        let num_terms: Vec<(i64, i64)> = num_args.iter().map(|a| (a.at(t), 1)).collect();
        let den_terms: Vec<(i64, i64)> = den_args.iter().map(|a| (a.at(t), 1)).collect();
        let num_exps = factorial_exponents(&primes, &num_terms);
        let den_exps = factorial_exponents(&primes, &den_terms);
        let term_exps: Vec<i64> = num_exps
            .iter()
            .zip(den_exps.iter())
            .zip(den_max.iter())
            .map(|((n, d), m)| n + m - d)
            .collect();
        let term = prime_product(&primes, &term_exps);
        if t % 2 == 0 {
            sum = sum.add(&term);
        } else {
            sum = sum.sub(&term);
        }
        t += 1;
    }
    if sum.is_zero() {
        return Kernel::Zero;
    }
    // value^2 prime exponents: prefactor - 2 * den_max, plus the extra
    // integer factor (the Clebsch-Gordan 2J + 1) factored by trial division
    // over the same primes (extra_factor <= max_arg, so the primes cover it;
    // a leftover above max_arg cannot occur).
    let mut exps = factorial_exponents(&primes, prefactor_terms);
    let mut rest = extra_factor;
    for (slot, &p) in exps.iter_mut().zip(primes.iter()) {
        while rest > 1 && rest % p == 0 {
            *slot += 1;
            rest /= p;
        }
    }
    for (slot, m) in exps.iter_mut().zip(den_max.iter()) {
        *slot -= 2 * m;
    }
    let num_exps: Vec<i64> = exps.iter().map(|e| (*e).max(0)).collect();
    let den_exps: Vec<i64> = exps.iter().map(|e| (-*e).max(0)).collect();
    let num = sum.mul(&sum).mul(&prime_product(&primes, &num_exps));
    let den = prime_product(&primes, &den_exps);
    Kernel::Value(ExactValue {
        neg: phase_odd != sum.is_negative(),
        num,
        den,
    })
}

/// The triangle factor `Delta(a,b,c)^2` factorial terms for doubled
/// `a, b, c` forming a valid triad:
/// `(a+b-c)!/2 (a-b+c)!/2 (-a+b+c)!/2 / ((a+b+c)/2 + 1)!` in halved form.
fn delta_terms(a: i64, b: i64, c: i64) -> [(i64, i64); 4] {
    [
        ((a + b - c) / 2, 1),
        ((a - b + c) / 2, 1),
        ((-a + b + c) / 2, 1),
        ((a + b + c) / 2 + 1, -1),
    ]
}

/// Whether doubled `a, b, c` form a triad: triangle inequalities and an
/// even sum. Decided in `i128` so any `i64` inputs are safe.
fn is_triad(a: i64, b: i64, c: i64) -> bool {
    let (a, b, c) = (i128::from(a), i128::from(b), i128::from(c));
    a + b >= c && a + c >= b && b + c >= a && (a + b + c) % 2 == 0
}

/// Whether `(two_j, two_m)` is a valid angular-momentum pair.
fn valid_pair(two_j: i64, two_m: i64) -> bool {
    two_j >= 0
        && two_m.unsigned_abs() <= two_j.unsigned_abs()
        && (i128::from(two_j) - i128::from(two_m)) % 2 == 0
}

/// The 3j kernel on doubled arguments, before rounding. Also serves
/// Clebsch-Gordan through `extra_factor` and the caller's phase.
fn three_j_kernel(
    two_j: [i64; 3],
    two_m: [i64; 3],
    extra_factor: i64,
    extra_phase_odd: bool,
) -> Kernel {
    let [two_j1, two_j2, two_j3] = two_j;
    let [two_m1, two_m2, two_m3] = two_m;
    if !valid_pair(two_j1, two_m1) || !valid_pair(two_j2, two_m2) || !valid_pair(two_j3, two_m3) {
        return Kernel::Invalid;
    }
    if i128::from(two_m1) + i128::from(two_m2) + i128::from(two_m3) != 0
        || !is_triad(two_j1, two_j2, two_j3)
    {
        return Kernel::Zero;
    }
    // Every halved combination below is an integer: the triad parity and
    // the pair parities make each numerator even. Magnitudes are bounded
    // by the resource check inside racah_value, but the halved values
    // themselves must not overflow i64 first.
    let big = [two_j1, two_j2, two_j3]
        .iter()
        .any(|j| *j > 4 * MAX_FACTORIAL_ARG);
    if big {
        return Kernel::Resource;
    }
    let mut prefactor: Vec<(i64, i64)> = delta_terms(two_j1, two_j2, two_j3).into_iter().collect();
    for (j, m) in [(two_j1, two_m1), (two_j2, two_m2), (two_j3, two_m3)] {
        prefactor.push(((j + m) / 2, 1));
        prefactor.push(((j - m) / 2, 1));
    }
    let den_args = [
        FactArg { base: 0, slope: 1 },
        FactArg {
            base: (two_j3 - two_j1 - two_m2) / 2,
            slope: 1,
        },
        FactArg {
            base: (two_j3 - two_j2 + two_m1) / 2,
            slope: 1,
        },
        FactArg {
            base: (two_j1 + two_j2 - two_j3) / 2,
            slope: -1,
        },
        FactArg {
            base: (two_j1 - two_m1) / 2,
            slope: -1,
        },
        FactArg {
            base: (two_j2 + two_m2) / 2,
            slope: -1,
        },
    ];
    // Phase (-1)^(j1 - j2 - m3); the exponent is an integer by parity.
    let phase = (two_j1 - two_j2 - two_m3) / 2;
    racah_value(
        (phase % 2 != 0) != extra_phase_odd,
        &prefactor,
        extra_factor,
        &[],
        &den_args,
    )
}

/// The 6j kernel on doubled arguments, before rounding.
fn six_j_kernel(two: [i64; 6]) -> Kernel {
    let [a, b, c, d, e, f] = two;
    if [a, b, c, d, e, f].iter().any(|j| *j < 0) {
        return Kernel::Invalid;
    }
    if !is_triad(a, b, c) || !is_triad(a, e, f) || !is_triad(d, b, f) || !is_triad(d, e, c) {
        return Kernel::Zero;
    }
    if [a, b, c, d, e, f]
        .iter()
        .any(|j| *j > 4 * MAX_FACTORIAL_ARG)
    {
        return Kernel::Resource;
    }
    let mut prefactor: Vec<(i64, i64)> = Vec::new();
    for (x, y, z) in [(a, b, c), (a, e, f), (d, b, f), (d, e, c)] {
        prefactor.extend(delta_terms(x, y, z));
    }
    let num_args = [FactArg { base: 1, slope: 1 }];
    let den_args = [
        FactArg {
            base: -(a + b + c) / 2,
            slope: 1,
        },
        FactArg {
            base: -(a + e + f) / 2,
            slope: 1,
        },
        FactArg {
            base: -(d + b + f) / 2,
            slope: 1,
        },
        FactArg {
            base: -(d + e + c) / 2,
            slope: 1,
        },
        FactArg {
            base: (a + b + d + e) / 2,
            slope: -1,
        },
        FactArg {
            base: (a + c + d + f) / 2,
            slope: -1,
        },
        FactArg {
            base: (b + c + e + f) / 2,
            slope: -1,
        },
    ];
    racah_value(false, &prefactor, 1, &num_args, &den_args)
}

/// The sign of `c^2 * den - num` for a positive candidate `c`, decided
/// exactly: every factor is exact at the working width.
fn cmp_square(c: &ExactNum, num: &ExactInt, den: &ExactInt, p: usize) -> Ordering {
    let wide = 2 * p + den.bit_length() + 128;
    let lhs = ExactNum::mul_ref_body(c, c, wide, RoundingMode::None).mul_body(
        &den.to_exact_num_body(wide, RoundingMode::None),
        wide,
        RoundingMode::None,
    );
    let rhs = num.to_exact_num_body(wide, RoundingMode::None);
    match lhs.compare(&rhs) {
        Some(v) => v.cmp(&0),
        None => Ordering::Equal,
    }
}

/// The sign of `(c + next)^2 * den - 4 * num`: whether the midpoint of
/// `c` and its neighbour `next` lies below, on, or above `sqrt(num/den)`.
fn cmp_midpoint(
    c: &ExactNum,
    next: &ExactNum,
    num: &ExactInt,
    den: &ExactInt,
    p: usize,
) -> Ordering {
    let wide = 2 * p + den.bit_length() + 128;
    let sum = ExactNum::add_ref_body(c, next, wide, RoundingMode::None);
    let lhs = ExactNum::mul_ref_body(&sum, &sum, wide, RoundingMode::None).mul_body(
        &den.to_exact_num_body(wide, RoundingMode::None),
        wide,
        RoundingMode::None,
    );
    let rhs = num.mul_u64(4).to_exact_num_body(wide, RoundingMode::None);
    match lhs.compare(&rhs) {
        Some(v) => v.cmp(&0),
        None => Ordering::Equal,
    }
}

/// Whether the least significant mantissa bit of `c` is set (the tie
/// parity at precision `p`).
fn mantissa_odd(c: &ExactNum) -> bool {
    match c.mantissa_digits() {
        Some(digits) => digits.first().is_some_and(|w| w & 1 == 1),
        None => false,
    }
}

/// `sqrt(num / den)` correctly rounded at `p` under the magnitude mode
/// `rm` (one of the directed or nearest modes; `None` reads as `ToEven`,
/// as the other specials' goldens pin it). The approximation only seeds
/// the candidate; exact square comparisons decide the last bit.
fn round_sqrt(num: &ExactInt, den: &ExactInt, p: usize, rm: RoundingMode) -> ExactNum {
    let q = p + 128;
    let approx = num
        .to_exact_num_body(q, RoundingMode::None)
        .div_body(
            &den.to_exact_num_body(q, RoundingMode::None),
            q,
            RoundingMode::None,
        )
        .sqrt_body(q, RoundingMode::None);
    let rm = if rm == RoundingMode::None { RoundingMode::ToEven } else { rm };
    let mut cand = approx;
    let _ = cand.set_precision_body(p, rm);
    let up = |c: &ExactNum| c.next_after_body(&INF_POS, p, RoundingMode::None);
    let down = |c: &ExactNum| c.next_after_body(&INF_NEG, p, RoundingMode::None);
    match rm {
        RoundingMode::Up | RoundingMode::FromZero => {
            while cmp_square(&cand, num, den, p) == Ordering::Less {
                cand = up(&cand);
            }
            loop {
                let prev = down(&cand);
                if prev.is_zero() || cmp_square(&prev, num, den, p) == Ordering::Less {
                    break;
                }
                cand = prev;
            }
        }
        RoundingMode::Down | RoundingMode::ToZero => {
            while cmp_square(&cand, num, den, p) == Ordering::Greater {
                cand = down(&cand);
            }
            loop {
                let next = up(&cand);
                if cmp_square(&next, num, den, p) == Ordering::Greater {
                    break;
                }
                cand = next;
            }
        }
        _ => {
            // Nearest (ToEven, ToOdd, None): walk to the bracketing pair,
            // then decide by the exact midpoint comparison.
            while cmp_square(&cand, num, den, p) == Ordering::Greater {
                cand = down(&cand);
            }
            loop {
                let next = up(&cand);
                if cmp_square(&next, num, den, p) == Ordering::Greater {
                    break;
                }
                cand = next;
            }
            if cmp_square(&cand, num, den, p) != Ordering::Equal {
                let next = up(&cand);
                match cmp_midpoint(&cand, &next, num, den, p) {
                    Ordering::Less => cand = next,
                    Ordering::Greater => {}
                    Ordering::Equal => {
                        let want_odd = rm == RoundingMode::ToOdd;
                        if mantissa_odd(&cand) != want_odd {
                            cand = next;
                        }
                    }
                }
            }
        }
    }
    cand
}

/// Round one kernel outcome at `p` under `rm` (word precision; the public
/// doors wrap this in `round_exact` for exactly-`p`-bit rounding).
fn finish(kernel: &Kernel, p: usize, rm: RoundingMode) -> ExactNum {
    match kernel {
        Kernel::Zero => ExactNum::from_u8_body(0, p),
        Kernel::Invalid => ExactNum::nan(Some(Error::InvalidArgument)),
        Kernel::Resource => ExactNum::nan(Some(Error::MemoryAllocation)),
        Kernel::Value(v) => {
            // Round the magnitude; directed modes swap under negation.
            let mag_rm = if v.neg {
                match rm {
                    RoundingMode::Up => RoundingMode::Down,
                    RoundingMode::Down => RoundingMode::Up,
                    other => other,
                }
            } else {
                rm
            };
            let mag = round_sqrt(&v.num, &v.den, p, mag_rm);
            if v.neg {
                -mag
            } else {
                mag
            }
        }
    }
}

impl ExactNum {
    /// Wigner 3j symbol `(j1 j2 j3; m1 m2 m3)` on doubled arguments
    /// `two_j = [2j1, 2j2, 2j3]` and `two_m = [2m1, 2m2, 2m3]`, so
    /// half-integer angular momenta are exact. A negative `2j`, a
    /// `|2m| > 2j`, or a parity mismatch (`2j - 2m` odd) is
    /// `NaN(InvalidArgument)`; valid quantum numbers violating a
    /// selection rule (`m1 + m2 + m3 != 0`, the triangle condition, or
    /// the triad parity) are the exact `0`. Past the exact substrate
    /// bound (a Racah factorial argument over 4096) the result is
    /// `NaN(MemoryAllocation)`.
    ///
    /// # Precision
    ///
    /// - Algorithm: Racah formula in prime-exponent exact form; the value
    ///   is `sign * sqrt(num / den)` with exact integers, and the square
    ///   root is rounded by exact square comparison.
    /// - Bound: exact; no working-precision retry.
    /// - MPFR oracle: no (sympy exact golds; GNU MPFR has no 3j symbol).
    ///
    /// Accuracy: correctly-rounded
    pub fn wigner_3j(two_j: [i64; 3], two_m: [i64; 3], p: usize, rm: RoundingMode) -> Self {
        if !crate::defs::precision_in_range(p) {
            return crate::defs::Refuse::refused();
        }
        let kernel = three_j_kernel(two_j, two_m, 1, false);
        Self::round_exact(false, p, rm, |q, r| finish(&kernel, q, r))
    }

    /// Clebsch-Gordan coefficient `<j1 m1 j2 m2 | j m>` on doubled
    /// arguments `two_j = [2j1, 2j2, 2j]` and `two_m = [2m1, 2m2, 2m]`,
    /// so half-integer angular momenta are exact. A negative `2j`, a
    /// `|2m| > 2j`, or a parity mismatch (`2j - 2m` odd) in any pair is
    /// `NaN(InvalidArgument)`; valid quantum numbers violating a
    /// selection rule (`m1 + m2 != m`, the triangle condition on
    /// `j1, j2, j`, or the triad parity) are the exact `0`. Past the
    /// exact substrate bound (a Racah factorial argument over 4096) the
    /// result is `NaN(MemoryAllocation)`. The Condon-Shortley phase
    /// convention: `<j1 m1 j2 m2 | j m> = (-1)^(j1-j2+m) sqrt(2j+1)
    /// (j1 j2 j; m1 m2 -m)`.
    ///
    /// # Precision
    ///
    /// - Algorithm: the 3j Racah formula in prime-exponent exact form
    ///   with the `2j + 1` factor folded into the exact radicand; the
    ///   square root is rounded by exact square comparison.
    /// - Bound: exact; no working-precision retry.
    /// - MPFR oracle: no (sympy exact golds; GNU MPFR has no
    ///   Clebsch-Gordan coefficient).
    ///
    /// Accuracy: correctly-rounded
    pub fn clebsch_gordan(two_j: [i64; 3], two_m: [i64; 3], p: usize, rm: RoundingMode) -> Self {
        if !crate::defs::precision_in_range(p) {
            return crate::defs::Refuse::refused();
        }
        let [two_j1, two_j2, two_j] = two_j;
        let [two_m1, two_m2, two_m] = two_m;
        if !valid_pair(two_j1, two_m1) || !valid_pair(two_j2, two_m2) || !valid_pair(two_j, two_m) {
            let kernel = Kernel::Invalid;
            return Self::round_exact(false, p, rm, |q, r| finish(&kernel, q, r));
        }
        if i128::from(two_m1) + i128::from(two_m2) != i128::from(two_m) {
            let kernel = Kernel::Zero;
            return Self::round_exact(false, p, rm, |q, r| finish(&kernel, q, r));
        }
        // Phase (-1)^(j1 - j2 + m) and the sqrt(2j + 1) factor, folded
        // into the 3j kernel: two_j + 1 is 2j + 1 on doubled arguments.
        // i128 phase and a checked extra factor keep huge valid inputs
        // on the kernel's selection/resource path, never overflowing.
        let phase_odd =
            ((i128::from(two_j1) - i128::from(two_j2) + i128::from(two_m)) / 2) % 2 != 0;
        let kernel = three_j_kernel(
            [two_j1, two_j2, two_j],
            [two_m1, two_m2, -two_m],
            two_j.saturating_add(1),
            phase_odd,
        );
        Self::round_exact(false, p, rm, |q, r| finish(&kernel, q, r))
    }

    /// Wigner 6j symbol `{a b c; d e f}` on doubled arguments
    /// `two = [2a, 2b, 2c, 2d, 2e, 2f]`, so half-integer angular
    /// momenta are exact. A negative argument is
    /// `NaN(InvalidArgument)`; valid arguments whose triads `(a,b,c)`,
    /// `(a,e,f)`, `(d,b,f)`, `(d,e,c)` violate a triangle condition or
    /// triad parity are the exact `0`. Past the exact substrate bound
    /// (a Racah factorial argument over 4096) the result is
    /// `NaN(MemoryAllocation)`.
    ///
    /// # Precision
    ///
    /// - Algorithm: Racah formula in prime-exponent exact form; the value
    ///   is `sign * sqrt(num / den)` with exact integers, and the square
    ///   root is rounded by exact square comparison.
    /// - Bound: exact; no working-precision retry.
    /// - MPFR oracle: no (sympy exact golds; GNU MPFR has no 6j symbol).
    ///
    /// Accuracy: correctly-rounded
    pub fn wigner_6j(two: [i64; 6], p: usize, rm: RoundingMode) -> Self {
        if !crate::defs::precision_in_range(p) {
            return crate::defs::Refuse::refused();
        }
        let kernel = six_j_kernel(two);
        Self::round_exact(false, p, rm, |q, r| finish(&kernel, q, r))
    }
}
