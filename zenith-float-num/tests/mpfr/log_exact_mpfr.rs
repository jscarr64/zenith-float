//! `log(x, base)` exhaustively at p <= 6: every positive p-bit `x` and `base` with exponents in a window (base 1
//! excluded), all 7 modes, value bit for bit and the per-operation flag against MPFR.
//!
//! MPFR has no `log_base`. The oracle is exact where the logarithm is: `r = a / 2^j` with `x^(2^j) == base^a`,
//! found with exact `rug::Rational` powers (any `j <= 10`, far above what 6-bit operands allow), and rounded by
//! MPFR from the exact rational. Elsewhere MPFR rounds `ln x / ln base` computed at 2048 and at 4096 bits; the two
//! roundings must agree (value and ternary), so the 2048-bit error cannot have crossed a rounding boundary. `None`
//! is MPFR toward zero at the storage precision (64 bits), as for every other function (FIXLIST ZF-M27).
//! `log(1, base)` is `ln 1 / ln base` with IEEE division, so `-0` for `base < 1` (the `ExactNum::log` base-0 rule).

use crate::mpfr::common::mpfr_reference_with;
use crate::mpfr::exact_bit_functions::check;
use crate::mpfr::retry_budget::{round_of, ternary};
use rug::ops::{AssignRound, NegAssign, Pow};
use rug::{Float, Integer, Rational};
use zenith_float_num::{Consts, ExactNum, Exponent, RoundingMode};

type Res = Result<(), Box<dyn std::error::Error>>;

const MODES: [RoundingMode; 7] = [
    RoundingMode::None,
    RoundingMode::ToEven,
    RoundingMode::ToOdd,
    RoundingMode::Up,
    RoundingMode::Down,
    RoundingMode::ToZero,
    RoundingMode::FromZero,
];

const P_MAX: usize = 6;
/// Operand exponent window: value = m * 2^(e - p) with m a p-bit mantissa, e in E_LO..=E_HI.
const E_LO: i32 = -3;
const E_HI: i32 = 3;
const J_MAX: u32 = 10;

/// Every positive p-bit value in the window, as (zenith, exact rational).
fn operands(p: usize) -> Vec<(ExactNum, Rational)> {
    let mut v = Vec::new();
    let pi = i32::try_from(p).unwrap_or(i32::MAX);
    for e in E_LO..=E_HI {
        for m in (1i64 << (p - 1))..(1i64 << p) {
            let sh = e - pi;
            let mut z =
                ExactNum::from_i64(m, 64).ldexp(Exponent::from(sh), 64, RoundingMode::ToEven);
            // a result cannot pass by inheriting the operand's flag
            z.set_inexact(true);
            v.push((z, Rational::from(m) << sh));
        }
    }
    v
}

/// The exact logarithm `a / 2^j` when there is one (`j <= J_MAX`).
fn exact_log(x: &Rational, b: &Rational, approx: &Float) -> Option<Rational> {
    for j in 0..=J_MAX {
        let den = 1u32 << j;
        let scaled = Float::with_val(approx.prec(), approx * den);
        let a = Float::with_val(approx.prec(), scaled.round_ref()).to_integer()?;
        // an exact r makes `scaled` an integer to within the 2048-bit error; skip the exact powers otherwise
        let off = Float::with_val(approx.prec(), &scaled - &a).abs();
        if off > Float::with_val(64, Float::i_exp(1, -1500)) {
            continue;
        }
        let a32 = a.to_i32()?;
        let lhs = Rational::from(x.pow(den));
        let rhs = Rational::from(b.pow(a32));
        if lhs == rhs {
            return Some(Rational::from((a, Integer::from(den))));
        }
    }
    None
}

fn ln_ratio(x: &Rational, b: &Rational, prec: u32) -> Float {
    let lx = Float::with_val(prec, x).ln();
    let lb = Float::with_val(prec, b).ln();
    Float::with_val(prec, &lx / &lb)
}

#[test]
fn log_exhaustive_small_p_matches_mpfr() -> Res {
    let mut cc = Consts::new()?;
    let one = Rational::from(1);
    let (mut points, mut exact_points) = (0usize, 0usize);
    for p in 1..=P_MAX {
        let ops = operands(p);
        let p32 = u32::try_from(p)?;
        for (zb, rb) in &ops {
            if *rb == one {
                continue;
            }
            for (zx, rx) in &ops {
                let a2048 = ln_ratio(rx, rb, 2048);
                let exact = exact_log(rx, rb, &a2048);
                if exact.is_some() {
                    exact_points += 1;
                }
                let a4096 = ln_ratio(rx, rb, 4096);
                for rm in MODES {
                    points += 1;
                    let info = format!("log({rx}, {rb}) p={p} {rm:?}");
                    let got = zx.log(zb, p, rm, &mut cc);
                    match &exact {
                        Some(r) => check(&got, p, rm, &info, &mut cc, |f, rnd| {
                            let t = ternary(f.assign_round(r, round_of(rnd)));
                            // log(1, base) = ln 1 / ln base with IEEE division (as for base 0): -0 below 1
                            if r.cmp0().is_eq() && *rb < one {
                                f.neg_assign();
                            }
                            t
                        })?,
                        None => {
                            let lo = mpfr_reference_with(p32, rm, |f, rnd| {
                                ternary(f.assign_round(&a2048, round_of(rnd)))
                            })?;
                            let hi = mpfr_reference_with(p32, rm, |f, rnd| {
                                ternary(f.assign_round(&a4096, round_of(rnd)))
                            })?;
                            assert!(lo == hi, "{info}: oracle undecided at 2048 bits");
                            check(&got, p, rm, &info, &mut cc, |f, rnd| {
                                ternary(f.assign_round(&a4096, round_of(rnd)))
                            })?;
                        }
                    }
                }
            }
        }
    }
    println!("log exhaustive p<=6: {points} points, {exact_points} exact (x, base, p) triples");
    // Pinned (PR #61 review N4): 7 modes x the (x, base) pairs over p = 1..=6, base 1 excluded.
    assert_eq!(
        (points, exact_points),
        (EXHAUSTIVE_POINTS, EXHAUSTIVE_EXACT)
    );
    Ok(())
}

/// The counts `log_exhaustive_small_p_matches_mpfr` prints: every (x, base, mode) point, and the (x, base, p)
/// triples with an exact logarithm.
const EXHAUSTIVE_POINTS: usize = 465_108;
const EXHAUSTIVE_EXACT: usize = 1_068;

/// Odd parts used by `log_odd_bases_match_mpfr`: 3, 5, 17, 257 (2^m + 1, whose powers have the fewest bits for
/// their size) and 7, 15, 255 (2^m - 1, the most).
const ODD_C: [u32; 7] = [3, 5, 7, 15, 17, 255, 257];

/// The exactness test on odd bases against MPFR: `x = c^a * 2^(a s)`, `base = c^(2^j) * 2^(2^j s)` (r = a / 2^j
/// exact) for each odd `c` in [`ODD_C`], j = 0..=4 (every square-root count up to the 4th), odd `a` in
/// {1, 3, 2^j + 1, 2^(j+1) - 1} (j = 0 also takes a = 2), and s in {0, -3}; and the neighbours `c^a + 2` (as x)
/// and `c^(2^j) + 2` (as the base). For the large ones the candidate is the same dyadic and only the power or a
/// square root rejects it. p in {1, 53, 64, 128}, all 7 modes, value bit for bit and the per-operation flag.
#[test]
fn log_odd_bases_match_mpfr() -> Res {
    let mut cc = Consts::new()?;
    let (mut points, mut exact_points) = (0usize, 0usize);
    for c in ODD_C {
        for j in 0..=4u32 {
            let den = 1u32 << j;
            let mut avals = vec![1u32, 3, den + 1, 2 * den - 1];
            avals.sort_unstable();
            avals.dedup();
            for a in avals {
                for s in [0i32, -3] {
                    let sx = i32::try_from(a)? * s;
                    let sb = i32::try_from(den)? * s;
                    // c^a and c^(2^j), built fresh for each triple
                    let ca = || Integer::from(c).pow(a);
                    let cb = || Integer::from(c).pow(den);
                    let triples = [
                        (ca(), cb(), true),
                        (ca() + 2u32, cb(), false),
                        (ca(), cb() + 2u32, false),
                    ];
                    for (ix, ib, exact) in triples {
                        let zx = zen(&ix, sx)?;
                        let zb = zen(&ib, sb)?;
                        let rx = Rational::from(ix) << sx;
                        let rb = Rational::from(ib) << sb;
                        let a2048 = ln_ratio(&rx, &rb, 2048);
                        let a4096 = ln_ratio(&rx, &rb, 4096);
                        let r = exact.then(|| Rational::from((a, den)));
                        if exact {
                            exact_points += 1;
                        }
                        for p in [1usize, 53, 64, 128] {
                            let p32 = u32::try_from(p)?;
                            for rm in MODES {
                                points += 1;
                                let info = format!("log({rx}, {rb}) p={p} {rm:?}");
                                let got = zx.log(&zb, p, rm, &mut cc);
                                match &r {
                                    Some(r) => check(&got, p, rm, &info, &mut cc, |f, rnd| {
                                        ternary(f.assign_round(r, round_of(rnd)))
                                    })?,
                                    None => {
                                        let lo = mpfr_reference_with(p32, rm, |f, rnd| {
                                            ternary(f.assign_round(&a2048, round_of(rnd)))
                                        })?;
                                        let hi = mpfr_reference_with(p32, rm, |f, rnd| {
                                            ternary(f.assign_round(&a4096, round_of(rnd)))
                                        })?;
                                        assert!(lo == hi, "{info}: oracle undecided at 2048 bits");
                                        assert!(lo.1, "{info}: near-exact case is exact");
                                        check(&got, p, rm, &info, &mut cc, |f, rnd| {
                                            ternary(f.assign_round(&a4096, round_of(rnd)))
                                        })?;
                                    }
                                }
                            }
                        }
                    }
                }
            }
        }
    }
    println!("log odd bases: {points} points, {exact_points} exact (x, base) pairs");
    assert_eq!((points, exact_points), (ODD_POINTS, ODD_EXACT));
    Ok(())
}

/// The counts `log_odd_bases_match_mpfr` prints.
const ODD_POINTS: usize = 19_992;
const ODD_EXACT: usize = 238;

/// `m * 2^sh` as an exact zenith value (`m` odd, at most a few hundred bits), flagged inexact so a result cannot
/// pass by inheriting a clear operand flag.
fn zen(m: &Integer, sh: i32) -> Result<ExactNum, Box<dyn std::error::Error>> {
    let w = usize::try_from(m.significant_bits())?.max(64);
    let mut z = ExactNum::from_i64(0, w);
    for (i, d) in m
        .to_digits::<u64>(rug::integer::Order::Msf)
        .iter()
        .enumerate()
    {
        if i > 0 {
            z = z.ldexp(64, w, RoundingMode::None);
        }
        let digit = ExactNum::from_word(*d, 64);
        z = ExactNum::add_ref(&z, &digit, w, RoundingMode::None);
    }
    let mut z = z.ldexp(Exponent::from(sh), w, RoundingMode::None);
    z.set_inexact(true);
    Ok(z)
}
