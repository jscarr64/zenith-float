//! Overflow rounds by mode in every operation: `±max` under `ToZero`, under `Down` for a
//! positive result and under `Up` for a negative result; `±inf` otherwise
//! (2.0.0 audit, round 2: item b). `ToOdd` is checked against the common reference like every other mode: its
//! `p + 1`-bit emulation already overflows past the midpoint `max + ulp(max)/2` and gives `max` at it (Cassie #21
//! N3; the old override that substituted the `ToEven` reference was wrong exactly at the midpoint).

use crate::mpfr::common::conv_to_mpfr;
use crate::mpfr::common::draw_seed;
use crate::mpfr::common::rebuild_from_seed;
use crate::mpfr::common::reset_test_rng;
use crate::mpfr::exact_bit_functions::{check, input, MODES, NONE_GAP_MODES, PRECISIONS};
use crate::mpfr::retry_budget::{round_of, ternary};
use gmp_mpfr_sys::mpfr::{self, rnd_t};
use rug::ops::AssignRound;
use rug::Float;
use zenith_float_num::Exponent;
use zenith_float_num::{Consts, ExactNum, RoundingMode, EXPONENT_MAX, WORD_BIT_SIZE};

/// `-x` for an operand that stays borrowed: fresh `-1` times `x` at `x`'s own precision.
fn neg_of(x: &ExactNum) -> ExactNum {
    let p = x.mantissa_max_bit_len().unwrap_or(WORD_BIT_SIZE);
    ExactNum::from_i8(-1, p).mul(x, p, RoundingMode::None)
}

/// `conv_to_mpfr` for values near the exponent limit: converts `x / 2^e`, then scales.
/// Takes `x` by value (the scaling consumes it); callers rebuild the operand from its seed.
fn conv_big(w: usize, x: ExactNum, cc: &mut Consts) -> Result<Float, Box<dyn std::error::Error>> {
    let e = x.exponent().unwrap_or(0);
    let s = x.ldexp(-e, w, RoundingMode::None);
    let f = conv_to_mpfr(w, &s, cc)?;
    // MPFR's default exponent range is narrower than zenith's.
    let old = unsafe { mpfr::get_emax() };
    unsafe { mpfr::set_emax(mpfr::get_emax_max()) };
    let f = f << (e as isize);
    unsafe { mpfr::set_emax(old) };
    Ok(f)
}

/// Where the exact result sits against the overflow midpoint `max + ulp(max)/2` (in magnitude).
#[derive(Clone, Copy, Debug, PartialEq)]
enum Mid {
    Below,
    At,
    Above,
}

/// Does a result whose magnitude is just below, at or just above `max + ulp(max)/2` overflow under `rm`? Overflow
/// is IEEE style: round with an unbounded exponent, then overflow only if the rounded magnitude exceeds `max`.
/// At the midpoint `ToEven` ties to the even `2^e` (overflow) and `ToOdd` to the odd `max` (Cassie #21 B3).
fn midpoint_overflows(at: Mid, rm: RoundingMode, neg: bool) -> bool {
    match rm {
        RoundingMode::ToZero | RoundingMode::None => false,
        RoundingMode::FromZero => true,
        RoundingMode::Up => !neg,
        RoundingMode::Down => neg,
        RoundingMode::ToEven => at != Mid::Below,
        RoundingMode::ToOdd => at == Mid::Above,
    }
}

/// The overflow table for one result: `±Inf` when [`midpoint_overflows`], else `±max`, inexact.
fn midpoint_row(
    got: &ExactNum,
    max: &ExactNum,
    at: Mid,
    rm: RoundingMode,
    neg: bool,
    what: &str,
) -> Result<(), Box<dyn std::error::Error>> {
    if midpoint_overflows(at, rm, neg) {
        if !(got.is_inf() && got.is_negative() == neg) {
            return Err(format!(
                "{what}: want {}Inf, got {got:?}",
                if neg { "-" } else { "+" }
            )
            .into());
        }
    } else if got.compare(max) != Some(0) || !got.inexact() {
        return Err(format!("{what}: want {max:?} (inexact), got {got:?}").into());
    }
    Ok(())
}

/// Cassie #21 N3 (the B3 follow-up): the overflow boundary for add, sub and fma, in both signs. `±max_value(p)`
/// plus `±ulp(max)/2` is the exact midpoint between `max` (odd significand) and the overflow `2^e`; the addend
/// moved by 2^-64 of itself puts the exact result just below or just above it (the addend needs 66 bits, so it is
/// stored one word wider than `p`). Each result is checked against the overflow table above and bit for bit
/// against the MPFR reference, at p = 64, 128 and 192.
#[test]
fn overflow_midpoint_by_mode() -> Result<(), Box<dyn std::error::Error>> {
    let mut cc = Consts::new()?;
    let mut n = 0usize;
    for p in [64usize, 128, 192] {
        let w = p.div_ceil(WORD_BIT_SIZE) * WORD_BIT_SIZE;
        let wy = w + WORD_BIT_SIZE;
        let e = ExactNum::max_value(p)
            .exponent()
            .ok_or("max_value has no exponent")?;
        let pe = Exponent::try_from(p)?;
        for neg in [false, true] {
            let s: i8 = if neg { -1 } else { 1 };
            let mk_max = || {
                let m = ExactNum::max_value(p);
                if neg {
                    neg_of(&m)
                } else {
                    m
                }
            };
            // y = ±ulp(max)/2 = ±2^(e-p-1), moved by ±2^(e-p-65) toward or away from zero.
            let mk_y = |at: Mid| {
                let h = ExactNum::from_i8(s, wy).ldexp(e - pe - 1, wy, RoundingMode::ToEven);
                let t = ExactNum::from_i8(s, wy).ldexp(e - pe - 65, wy, RoundingMode::ToEven);
                match at {
                    Mid::Below => ExactNum::sub_ref(&h, &t, wy, RoundingMode::ToEven),
                    Mid::At => h,
                    Mid::Above => ExactNum::add_ref(&h, &t, wy, RoundingMode::ToEven),
                }
            };
            for at in [Mid::Below, Mid::At, Mid::Above] {
                let (x, y, one) = (mk_max(), mk_y(at), ExactNum::from_i8(1, w));
                let ny = neg_of(&y);
                assert!(
                    !y.inexact() && !ny.inexact(),
                    "p={p} {at:?}: the addend is exact"
                );
                let fx = conv_big(w, mk_max(), &mut cc)?;
                let fy = conv_big(wy, mk_y(at), &mut cc)?;
                let fny = conv_big(wy, neg_of(&mk_y(at)), &mut cc)?;
                let fone = Float::with_val(64, 1);
                // NONE-GAP F-B: past the midpoint these overflow (ZF-M27), so None is left out
                for rm in NONE_GAP_MODES {
                    let what = |op: &str| format!("{op}(max, {at:?} ulp/2) p={p} neg={neg} {rm:?}");
                    let got_add = ExactNum::add_ref(&x, &y, p, rm);
                    let got_sub = ExactNum::sub_ref(&x, &ny, p, rm);
                    let got_fma = x.fma(&one, &y, p, rm);
                    for (op, got) in [("add", &got_add), ("sub", &got_sub), ("fma", &got_fma)] {
                        midpoint_row(got, &x, at, rm, neg, &what(op))?;
                    }
                    // rug's safe operators (no new unsafe: tools/unsafe_pending.tsv pins this file)
                    check(&got_add, p, rm, &what("add"), &mut cc, |r, rnd| {
                        ternary(r.assign_round(&fx + &fy, round_of(rnd)))
                    })?;
                    check(&got_sub, p, rm, &what("sub"), &mut cc, |r, rnd| {
                        ternary(r.assign_round(&fx - &fny, round_of(rnd)))
                    })?;
                    check(&got_fma, p, rm, &what("fma"), &mut cc, |r, rnd| {
                        ternary(r.assign_round(fx.mul_add_ref(&fone, &fy), round_of(rnd)))
                    })?;
                    n += 3;
                }
            }
        }
    }
    // 3 precisions x 2 signs x 3 points x NONE_GAP_MODES x 3 operations
    assert_eq!(
        n,
        3 * 2 * 3 * NONE_GAP_MODES.len() * 3,
        "midpoint row count"
    );
    Ok(())
}

type Binop = fn(&ExactNum, &ExactNum, usize, RoundingMode, &mut Consts) -> ExactNum;
type Mpbin = fn(&mut Float, &Float, &Float, rnd_t) -> i32;

#[test]
fn overflow_by_mode_binary() -> Result<(), Box<dyn std::error::Error>> {
    let ops: [(&str, Binop, Mpbin); 5] = [
        (
            "add",
            |a, b, p, rm, _| ExactNum::add_ref(a, b, p, rm),
            |r, a, b, rnd| unsafe { mpfr::add(r.as_raw_mut(), a.as_raw(), b.as_raw(), rnd) },
        ),
        (
            "mul",
            |a, b, p, rm, _| ExactNum::mul_ref(a, b, p, rm),
            |r, a, b, rnd| unsafe { mpfr::mul(r.as_raw_mut(), a.as_raw(), b.as_raw(), rnd) },
        ),
        (
            "div",
            |a, b, p, rm, _| ExactNum::div_ref(a, b, p, rm),
            |r, a, b, rnd| unsafe { mpfr::div(r.as_raw_mut(), a.as_raw(), b.as_raw(), rnd) },
        ),
        (
            "hypot",
            |a, b, p, rm, _| a.hypot(b, p, rm),
            |r, a, b, rnd| unsafe { mpfr::hypot(r.as_raw_mut(), a.as_raw(), b.as_raw(), rnd) },
        ),
        (
            "pow",
            |a, b, p, rm, cc| {
                if a.is_negative() {
                    neg_of(a).pow(b, p, rm, cc)
                } else {
                    a.pow(b, p, rm, cc)
                }
            },
            |r, a, b, rnd| unsafe {
                let aa = Float::with_val(a.prec(), a.abs_ref());
                mpfr::pow(r.as_raw_mut(), aa.as_raw(), b.as_raw(), rnd)
            },
        ),
    ];
    reset_test_rng();
    let mut cc = Consts::new()?;
    for p in PRECISIONS {
        let w = p.div_ceil(WORD_BIT_SIZE) * WORD_BIT_SIZE;
        for _ in 0..3 {
            // Every operand is drawn from its own seed and rebuilt from it for each consuming use.
            let (sx, sy, ss, st) = (draw_seed(), draw_seed(), draw_seed(), draw_seed());
            let mk_x = || rebuild_from_seed(sx, || input(p, EXPONENT_MAX - 1, EXPONENT_MAX, true));
            let mk_y = || rebuild_from_seed(sy, || input(p, EXPONENT_MAX - 1, EXPONENT_MAX, true));
            let mk_small = || rebuild_from_seed(ss, || input(p, -3, -1, true));
            let mk_two = || rebuild_from_seed(st, || input(p, 3, 4, false));
            let x = mk_x()?;
            let y = mk_y()?;
            let small = mk_small()?;
            let two = mk_two()?;
            for (name, zf, mp) in ops.iter() {
                let (b, b_owned) = match *name {
                    "div" => (&small, mk_small()?),
                    "pow" => (&two, mk_two()?),
                    _ => (&y, mk_y()?),
                };
                let fx = conv_big(w, mk_x()?, &mut cc)?;
                let fb = conv_big(w, b_owned, &mut cc)?;
                // NONE-GAP F-B: every op here overflows (ZF-M27)
                for rm in NONE_GAP_MODES {
                    let got = zf(&x, b, p, rm, &mut cc);
                    let info = format!("{name} p={p} {rm:?} {x:?} {b:?}");
                    check(&got, p, rm, &info, &mut cc, |r, rnd| mp(r, &fx, &fb, rnd))?;
                }
            }
            // fma(x, y, x), ldexp(x, 4), powi(x, 3)
            let fx = conv_big(w, mk_x()?, &mut cc)?;
            let fy = conv_big(w, mk_y()?, &mut cc)?;
            // NONE-GAP F-B: fma, ldexp and powi overflow here (ZF-M27)
            for rm in NONE_GAP_MODES {
                let got = x.fma(&y, &x, p, rm);
                check(
                    &got,
                    p,
                    rm,
                    &format!("fma p={p} {rm:?} {x:?}"),
                    &mut cc,
                    |r, rnd| unsafe {
                        mpfr::fma(r.as_raw_mut(), fx.as_raw(), fy.as_raw(), fx.as_raw(), rnd)
                    },
                )?;
                let got = mk_x()?.ldexp(4, p, rm);
                check(
                    &got,
                    p,
                    rm,
                    &format!("ldexp p={p} {rm:?} {x:?}"),
                    &mut cc,
                    |r, rnd| unsafe { mpfr::mul_2si(r.as_raw_mut(), fx.as_raw(), 4, rnd) },
                )?;
                let got = x.powi(3, p, rm);
                check(
                    &got,
                    p,
                    rm,
                    &format!("powi p={p} {rm:?} {x:?}"),
                    &mut cc,
                    |r, rnd| unsafe { mpfr::pow_ui(r.as_raw_mut(), fx.as_raw(), 3, rnd) },
                )?;
            }
        }
    }
    Ok(())
}

type Unop = fn(&ExactNum, usize, RoundingMode, &mut Consts) -> ExactNum;
type Mpun = fn(&mut Float, &Float, rnd_t) -> i32;

#[test]
fn overflow_by_mode_unary() -> Result<(), Box<dyn std::error::Error>> {
    let ops: [(&str, Exponent, Exponent, bool, Unop, Mpun); 7] = [
        (
            "exp",
            32,
            33,
            false,
            |x, p, rm, cc| x.exp(p, rm, cc),
            |r, a, rnd| unsafe { mpfr::exp(r.as_raw_mut(), a.as_raw(), rnd) },
        ),
        (
            "exp2",
            32,
            33,
            false,
            |x, p, rm, cc| x.exp2(p, rm, cc),
            |r, a, rnd| unsafe { mpfr::exp2(r.as_raw_mut(), a.as_raw(), rnd) },
        ),
        (
            "exp10",
            32,
            33,
            false,
            |x, p, rm, cc| x.exp10(p, rm, cc),
            |r, a, rnd| unsafe { mpfr::exp10(r.as_raw_mut(), a.as_raw(), rnd) },
        ),
        (
            "sinh",
            32,
            33,
            true,
            |x, p, rm, cc| x.sinh(p, rm, cc),
            |r, a, rnd| unsafe { mpfr::sinh(r.as_raw_mut(), a.as_raw(), rnd) },
        ),
        (
            "cosh",
            32,
            33,
            true,
            |x, p, rm, cc| x.cosh(p, rm, cc),
            |r, a, rnd| unsafe { mpfr::cosh(r.as_raw_mut(), a.as_raw(), rnd) },
        ),
        (
            "ei",
            32,
            33,
            false,
            |x, p, rm, cc| x.ei(p, rm, cc),
            |r, a, rnd| unsafe { mpfr::eint(r.as_raw_mut(), a.as_raw(), rnd) },
        ),
        (
            "gamma",
            29,
            30,
            false,
            |x, p, rm, cc| x.gamma(p, rm, cc),
            |r, a, rnd| unsafe { mpfr::gamma(r.as_raw_mut(), a.as_raw(), rnd) },
        ),
    ];
    reset_test_rng();
    let mut cc = Consts::new()?;
    for p in PRECISIONS {
        let w = p.div_ceil(WORD_BIT_SIZE) * WORD_BIT_SIZE;
        for (name, elo, ehi, signed, zf, mp) in ops.iter() {
            for _ in 0..2 {
                let sx = draw_seed();
                let mk_x = || rebuild_from_seed(sx, || input(p, *elo, *ehi, *signed));
                let x = mk_x()?;
                let fx = conv_big(w, mk_x()?, &mut cc)?;
                for rm in MODES {
                    let got = zf(&x, p, rm, &mut cc);
                    let info = format!("{name} p={p} {rm:?} {x:?}");
                    check(&got, p, rm, &info, &mut cc, |r, rnd| mp(r, &fx, rnd))?;
                }
            }
        }
    }
    Ok(())
}
