//! MPFR oracle for `ExactNum::dim` (MP12, PR #21): `mpfr_dim(r, x, y, rnd)` is `x - y` rounded once
//! when `x > y`, `+0` when `x <= y`, NaN when an operand is NaN. Compared bit for bit, sign of zero and
//! per-operation `inexact` flag included (`check`), in every mode:
//! - exhaustive: every pair of values with 1 to 4 significant bits and exponents -3..=3, both signs,
//!   `+-0` and `+-Inf`, rounded to every output precision 1..=6, all seven modes (`MODES`, `None` as MPFR
//!   toward zero at the storage precision);
//! - random pairs at every precision tier (`PRECISIONS`, `P14_PRECISIONS`, 1, 2, 63, 1000, 4096):
//!   same band, wide exponent gaps, and near-equal operands (`x` and `x` nudged by one ulp);
//! - overflow (`dim(max, -max)` and neighbours): MPFR overflows to `+Inf` exactly where zenith refuses
//!   with `Err(ExponentOverflow(Pos))`; finite operands never give `Ok(Inf)`. Every mode but
//!   `None` (`NONE_GAP_MODES`, NONE-GAP F-B): a `None` overflow is the queued NONE-GAP row (ZF-M27; Jeff ruled +-MAX, the
//!   `sub` kernel `dim` uses gives +Inf, so `dim` refuses it), not pinned either way until that PR;
//! - subnormal and tiny normal operands, either sign, on the shifted frame of `shifted.rs` (MPFR alone
//!   cannot hold them), all seven modes.
//!
//! NaN operands are `Err` (P2), checked in `tests/mp12_dim.rs`, so no NaN reaches MPFR here.

use crate::mpfr::common::{
    conv_to_mpfr, draw_seed, mpfr_reference_with, rebuild_from_seed, reset_test_rng, show_mp,
    with_full_range,
};
use crate::mpfr::exact_bit_functions::{
    check, exact_input, input, MODES, NONE_GAP_MODES, P14_PRECISIONS, PRECISIONS,
};
use gmp_mpfr_sys::mpfr::rnd_t;
use rug::float::{Round, Special};
use rug::ops::AssignRound;
use rug::Float;
use std::cmp::Ordering;
use zenith_float_num::{Consts, Error, ExactNum, RoundingMode, Sign, WORD_BIT_SIZE};

type Res = Result<(), Box<dyn std::error::Error>>;

fn storage(p: usize) -> usize {
    p.div_ceil(WORD_BIT_SIZE) * WORD_BIT_SIZE
}

/// `x` with the opposite sign (owned: no copy).
fn negated(mut x: ExactNum) -> ExactNum {
    let s = if x.is_negative() { Sign::Pos } else { Sign::Neg };
    x.set_sign(s);
    x
}

fn round_of(rnd: rnd_t) -> Round {
    match rnd {
        rnd_t::RNDN => Round::Nearest,
        rnd_t::RNDZ => Round::Zero,
        rnd_t::RNDU => Round::Up,
        rnd_t::RNDD => Round::Down,
        _ => Round::AwayZero,
    }
}

/// MPFR's ternary value from rug's ordering of the rounded result against the exact one.
fn ternary(o: Ordering) -> i32 {
    match o {
        Ordering::Less => -1,
        Ordering::Equal => 0,
        Ordering::Greater => 1,
    }
}

/// Is `x - y` exactly the overflow midpoint `max_value(p) + ulp/2` (Cassie B3)? There the IEEE ToOdd answer
/// (ties to the odd neighbour, `max`) differs from ToEven (ties to the even `2^e`, an overflow). Decided
/// on MPFR values: `x - y` is exact at `p + 1` bits, and truncated to `p` bits it is `max` but not equal.
fn at_overflow_midpoint(fx: &Float, fy: &Float, p: usize, cc: &mut Consts) -> Result<bool, String> {
    let p0 = u32::try_from(p).map_err(|e| e.to_string())?;
    let fmax = with_full_range(|| conv_to_mpfr(storage(p), &ExactNum::max_value(p), cc))
        .map_err(|e| e.to_string())?;
    Ok(with_full_range(|| {
        let (d1, o1) = Float::with_val_round(p0 + 1, fx - fy, Round::Zero);
        let (dp, op) = Float::with_val_round(p0, &d1, Round::Zero);
        o1 == Ordering::Equal && op != Ordering::Equal && dp == fmax
    }))
}

/// One `dim` call against `mpfr_dim`. `finite` says both operands are finite.
fn check_dim(
    (x, fx): (&ExactNum, &Float),
    (y, fy): (&ExactNum, &Float),
    p: usize,
    rm: RoundingMode,
    finite: bool,
    cc: &mut Consts,
) -> Res {
    let info = format!("dim p={p} {rm:?} x={x:?} y={y:?}");
    // rug's positive_diff is mpfr_dim (no new unsafe: tools/no_suppress_scan.sh)
    let f = |r: &mut Float, rnd: rnd_t| {
        ternary(r.assign_round(fx.positive_diff_ref(fy), round_of(rnd)))
    };
    match x.dim(y, p, rm) {
        Ok(v) => {
            assert!(
                !(finite && v.is_inf()),
                "{info}: finite operands gave Ok({v:?})"
            );
            if rm == RoundingMode::ToOdd && !at_overflow_midpoint(fx, fy, p, cc)? {
                // The ToOdd reference is emulated at p + 1 bits and cannot overflow; an overflowing
                // ToEven reference is the ToOdd answer too, except exactly at the overflow midpoint,
                // where ToOdd ties to max and the emulation already gives max (Cassie B3; the copy in
                // overflow_modes.rs is the N3 follow-up).
                let (rn, _) = mpfr_reference_with(p as u32, RoundingMode::ToEven, f)?;
                if rn.is_infinite() {
                    return check(&v, p, RoundingMode::ToEven, &info, cc, f);
                }
            }
            check(&v, p, rm, &info, cc, f)
        }
        Err(Error::ExponentOverflow(Sign::Pos)) => {
            assert!(finite, "{info}: ExponentOverflow from an infinite operand");
            // ToOdd borrows the ToEven reference only strictly past the midpoint (B3): at the midpoint the
            // emulated ToOdd reference is max, so a ToOdd overflow there fails here.
            let r = if rm == RoundingMode::ToOdd && !at_overflow_midpoint(fx, fy, p, cc)? {
                RoundingMode::ToEven
            } else {
                rm
            };
            let (want, _) = mpfr_reference_with(p as u32, r, f)?;
            assert!(
                want.is_infinite() && want.is_sign_positive(),
                "{info}: refused, MPFR {}",
                show_mp(&want)
            );
            Ok(())
        }
        Err(e) => Err(format!("{info}: unexpected Err({e:?})").into()),
    }
}

/// `+-m * 2^(e - bits)` for every `m` with exactly `bits` significant bits, `e` in -3..=3, plus
/// `+-0` and `+-Inf`, each with its MPFR twin built independently (from integers, not by conversion).
fn small_values(bits: u32) -> Vec<(ExactNum, Float, bool)> {
    let p = 64;
    let mut v = Vec::new();
    for m in (1i64 << (bits - 1))..(1i64 << bits) {
        for e in -3i32..=3 {
            let k = bits as i32 - e;
            for s in [1i64, -1] {
                let n = exact_input(s * m, k, p);
                let f = Float::with_val(64, s * m) >> k;
                v.push((n, f, true));
            }
        }
    }
    let pz = ExactNum::new(p);
    let nz = negated(ExactNum::new(p));
    let pinf = ExactNum::from_i8(1, p).div(&ExactNum::new(p), p, RoundingMode::ToEven);
    let ninf = ExactNum::from_i8(-1, p).div(&ExactNum::new(p), p, RoundingMode::ToEven);
    v.push((pz, Float::with_val(64, Special::Zero), true));
    v.push((nz, Float::with_val(64, Special::NegZero), true));
    v.push((pinf, Float::with_val(64, Special::Infinity), false));
    v.push((ninf, Float::with_val(64, Special::NegInfinity), false));
    v
}

#[test]
fn mpfr_dim_exhaustive_small_precisions() -> Res {
    let mut cc = Consts::new()?;
    let mut n = 0usize;
    for bits in 1..=4 {
        let vals = small_values(bits);
        for (x, fx, fin_x) in &vals {
            for (y, fy, fin_y) in &vals {
                for p in 1..=6 {
                    for rm in MODES {
                        check_dim((x, fx), (y, fy), p, rm, *fin_x && *fin_y, &mut cc)?;
                        n += 1;
                    }
                }
            }
        }
    }
    assert!(n > 500_000, "exhaustive sweep ran {n} cases");
    Ok(())
}

#[test]
fn mpfr_dim_random_every_precision_tier() -> Res {
    reset_test_rng();
    let mut cc = Consts::new()?;
    let mut n = 0usize;
    for p in PRECISIONS
        .into_iter()
        .chain(P14_PRECISIONS)
        .chain([1, 2, 63, 1000, 4096])
    {
        let mut pairs = Vec::new();
        for _ in 0..8 {
            pairs.push((input(p, -20, 20, true)?, input(p, -20, 20, true)?));
            pairs.push((input(p, -300, -200, true)?, input(p, 200, 300, true)?));
            pairs.push((input(p, 200, 300, true)?, input(p, -300, -200, true)?));
            // near-equal: y is x moved by one ulp at p bits, either way
            // the operand twice from one seed (rebuilt, not copied)
            let seed = draw_seed();
            let x = rebuild_from_seed(seed, || input(p, -20, 20, true))?;
            let x2 = rebuild_from_seed(seed, || input(p, -20, 20, true))?;
            let ulp = ExactNum::from_i8(1, 64).ldexp(
                x.exponent().unwrap_or(0) - p as i64,
                64,
                RoundingMode::ToEven,
            );
            let up = ExactNum::add_ref(&x, &ulp, storage(p), RoundingMode::ToEven);
            let dn = ExactNum::sub_ref(&x, &ulp, storage(p), RoundingMode::ToEven);
            pairs.push((x, up));
            pairs.push((x2, dn));
        }
        for (x, y) in &pairs {
            let w = storage(p)
                .max(x.mantissa_max_bit_len().unwrap_or(64))
                .max(y.mantissa_max_bit_len().unwrap_or(64));
            let (fx, fy) = (conv_to_mpfr(w, x, &mut cc)?, conv_to_mpfr(w, y, &mut cc)?);
            for q in [p, p.saturating_sub(1).max(1), p + 1, storage(p)] {
                for rm in MODES {
                    check_dim((x, &fx), (y, &fy), q, rm, true, &mut cc)?;
                    check_dim((y, &fy), (x, &fx), q, rm, true, &mut cc)?;
                    n += 2;
                }
            }
        }
    }
    // 18 precisions x 40 pairs x 4 output precisions x 7 modes x 2 orders
    assert_eq!(n, 18 * 40 * 4 * 7 * 2, "random sweep count");
    Ok(())
}

#[test]
fn mpfr_dim_overflow() -> Res {
    let mut cc = Consts::new()?;
    for p in [24usize, 53, 64, 128, 256] {
        let w = storage(p);
        let half = || ExactNum::max_value(p).ldexp(-1, w, RoundingMode::ToEven);
        // +-ulp(max)/2 = +-2^(e-p-1): dim(max, -ulp/2) is the overflow midpoint (Cassie B3).
        let e = ExactNum::max_value(p).exponent().ok_or("max exponent")?;
        let half_ulp =
            |s: i8| ExactNum::from_i8(s, w).ldexp(e - p as i64 - 1, w, RoundingMode::ToEven);
        let vals = [
            ExactNum::new(w),
            ExactNum::from_i8(1, w),
            ExactNum::from_i8(-1, w),
            ExactNum::max_value(p),
            negated(ExactNum::max_value(p)),
            half(),
            negated(half()),
            half_ulp(1),
            half_ulp(-1),
        ];
        let conv: Vec<Float> = vals
            .iter()
            .map(|v| with_full_range(|| conv_to_mpfr(w, v, &mut cc).map_err(|e| e.to_string())))
            .collect::<Result<_, _>>()?;
        for (i, x) in vals.iter().enumerate() {
            for (j, y) in vals.iter().enumerate() {
                // NONE-GAP F-B: None overflow gives +Inf and Jeff ruled +-MAX (ZF-M27), so None is left out
                for rm in NONE_GAP_MODES {
                    check_dim((x, &conv[i]), (y, &conv[j]), p, rm, true, &mut cc)?;
                }
            }
        }
        assert!(
            ExactNum::max_value(p)
                .dim(&negated(ExactNum::max_value(p)), p, RoundingMode::ToEven)
                .is_err(),
            "dim(max,-max) ToEven p={p} must be the refused overflow row"
        );
    }
    Ok(())
}

/// Subnormal and tiny normal operands live below MPFR's `emin_min`, so the reference runs on the shifted
/// frame of `shifted.rs` (as `subnormal_ops.rs` does): `mpfr_dim`'s definition, `x - y` rounded by MPFR when
/// `x > y` (decided on the exact integers), `+0` otherwise.
#[test]
fn mpfr_dim_subnormal_grid_shifted_frame() -> Res {
    use crate::mpfr::retry_budget::use_full_exponent_range;
    use crate::mpfr::shifted::{self as sh, Term, Want};
    use zenith_float_num::{Exponent, EXPONENT_MIN};
    use_full_exponent_range();
    const OP_P: usize = 192;
    let build = |m: u64, k: i64, negative: bool| -> ExactNum {
        let hi = k.max(EXPONENT_MIN);
        let x = ExactNum::from_word(m, OP_P)
            .ldexp(hi as Exponent, OP_P, RoundingMode::ToEven)
            .ldexp((k - hi) as Exponent, OP_P, RoundingMode::ToEven);
        if negative {
            negated(x)
        } else {
            x
        }
    };
    let min = EXPONENT_MIN;
    let mut ops: Vec<(u64, i64, bool)> = vec![(0, 0, false), (0, 0, true)];
    for m in [1u64, 3, 0xdead_beef_1234_5677, u64::MAX] {
        for k in [min - 120, min - 70, min - 21, min - 3, min, min + 5, min + 100] {
            ops.push((m, k, false));
            ops.push((m, k, true));
        }
    }
    // `a > b` on the exact values. A shift past u32 falls back to 0, which is right only because such
    // exponent gaps occur here only against the zero operands, whose m is 0 (Cassie N4).
    let gt = |a: &Term, b: &Term| -> bool {
        let kmin = a.k.min(b.k);
        let am = rug::Integer::from(&a.m << u32::try_from(a.k - kmin).unwrap_or(0));
        let bm = rug::Integer::from(&b.m << u32::try_from(b.k - kmin).unwrap_or(0));
        am > bm
    };
    let modes = MODES;
    let mut checked = 0usize;
    for &(m1, k1, n1) in &ops {
        for &(m2, k2, n2) in &ops {
            let (t1, t2) = (Term::new(m1, k1, n1), Term::new(m2, k2, n2));
            let (x, y) = (build(m1, k1, n1), build(m2, k2, n2));
            assert_eq!(x.is_zero(), m1 == 0, "setup: operand ({m1:#x}, {k1})");
            for p in [1usize, 24, 64, 128, 192] {
                for &rm in &modes {
                    let want = if gt(&t1, &t2) {
                        sh::ref_binop(&t1, &t2, crate::mpfr::common::BinOp::Sub, p as u32, rm)?
                    } else {
                        Want {
                            v: Float::with_val(2, 0),
                            inexact: false,
                            shift: 0,
                        }
                    };
                    let info =
                        format!("dim ({m1:#x},{k1},neg {n1}) ({m2:#x},{k2},neg {n2}) p={p} {rm:?}");
                    let got = x
                        .dim(&y, p, rm)
                        .map_err(|e| format!("{info}: Err({e:?})"))?;
                    sh::check(&got, &want, true, &info)?;
                    checked += 1;
                }
            }
        }
    }
    assert_eq!(
        checked,
        ops.len() * ops.len() * 5 * modes.len(),
        "modes {}",
        modes.len()
    );
    Ok(())
}
