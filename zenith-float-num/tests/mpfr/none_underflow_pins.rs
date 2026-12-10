//! Pins for "None underflow at multiword p" (not a bug: `RoundingMode::None` keeps the storage precision, so it is
//! checked toward zero at `rp(p, 64)`). `min_positive(64) * 2^-10` and `min_positive(64) / 2^10` are the exact value
//! `2^(EXPONENT_MIN - 74)`, which is below the p-bit minimum positive for p < 74 but on the 128-bit storage grid.
//! Neighbours, for m in {1, 2, 3, 4, 8}: the mul rows give `m * min_positive(storage of p)` (operands
//! `m * min_positive(storage) * 2^-2` and `2^2`); the div rows give `m/4` of it, i.e. a quarter, a half and three
//! quarters of the storage-width minimum positive, the minimum itself and twice it (operands
//! `m * min_positive(storage) * 2^-4` and `2^-2`, since the divisor must be representable). Both signs, all 7 modes,
//! checked against MPFR on the shifted frame (`shifted::ref_binop`).

use crate::mpfr::common::BinOp;
use crate::mpfr::retry_budget::use_full_exponent_range;
use crate::mpfr::shifted::{self as sh, Term};
use zenith_float_num::{ExactNum, Exponent, RoundingMode, Sign, EXPONENT_MIN};

const MODES: [RoundingMode; 7] = [
    RoundingMode::None,
    RoundingMode::ToEven,
    RoundingMode::ToOdd,
    RoundingMode::Up,
    RoundingMode::Down,
    RoundingMode::ToZero,
    RoundingMode::FromZero,
];

fn split_exponent(k: i64) -> (Exponent, Exponent) {
    let hi = k.max(EXPONENT_MIN);
    (hi as Exponent, (k - hi) as Exponent)
}

/// `m * 2^k`, exact, with `k` possibly below `EXPONENT_MIN` (two shifts).
fn build(m: u64, k: i64, negative: bool) -> ExactNum {
    let p = 256;
    let (hi, lo) = split_exponent(k);
    let mut x = ExactNum::from_word(m, p)
        .ldexp(hi, p, RoundingMode::ToEven)
        .ldexp(lo, p, RoundingMode::ToEven);
    if negative {
        x.set_sign(Sign::Neg);
    }
    x
}

#[test]
fn none_underflow_at_multiword_p_pins_against_mpfr() -> Result<(), Box<dyn std::error::Error>> {
    use_full_exponent_range();
    let mut checked = 0usize;
    for p in [1usize, 32, 63, 64, 65, 66, 127, 128, 129, 192] {
        let w = p.div_ceil(64) * 64;
        // min_positive(w) = 2^(EXPONENT_MIN - w); mul gives m * min_positive(w), div gives m/4 of it.
        let minpos_exp = EXPONENT_MIN - w as i64;
        for m in [1u64, 2, 3, 4, 8] {
            for neg in [false, true] {
                // mul: a = m * 2^(minpos_exp - 2)  *  b = 2^2   -> m/4 min_positive(w)
                // div: a = m * 2^(minpos_exp - 4)  /  b = 2^-2  -> m/4 min_positive(w)
                for (op, ka, kb) in
                    [(BinOp::Mul, minpos_exp - 2, 2i64), (BinOp::Div, minpos_exp - 4, -2i64)]
                {
                    let ta = Term::new(m, ka, neg);
                    let tb = Term::new(1, kb, false);
                    let a = build(m, ka, neg);
                    let b = build(1, kb, false);
                    for &rm in &MODES {
                        let want = sh::ref_binop(&ta, &tb, op, p as u32, rm)?;
                        let got = match op {
                            BinOp::Mul => ExactNum::mul_ref(&a, &b, p, rm),
                            _ => ExactNum::div_ref(&a, &b, p, rm),
                        };
                        let name = if matches!(op, BinOp::Mul) { "mul" } else { "div" };
                        sh::check(
                            &got,
                            &want,
                            false,
                            &format!("{name} m={m} neg={neg} p={p} (storage {w}) {rm:?}"),
                        )?;
                        checked += 1;
                    }
                }
            }
        }
        // The reported case: +-min_positive(64) * 2^-10 and / 2^10 (exact 2^(EXPONENT_MIN - 74)).
        for neg in [false, true] {
            let mut a = ExactNum::min_positive(64);
            if neg {
                a.set_sign(Sign::Neg);
            }
            let ta = Term::new(1, EXPONENT_MIN - 64, neg);
            for (op, kb) in [(BinOp::Mul, -10i64), (BinOp::Div, 10i64)] {
                let b = build(1, kb, false);
                let tb = Term::new(1, kb, false);
                for &rm in &MODES {
                    let want = sh::ref_binop(&ta, &tb, op, p as u32, rm)?;
                    let got = match op {
                        BinOp::Mul => ExactNum::mul_ref(&a, &b, p, rm),
                        _ => ExactNum::div_ref(&a, &b, p, rm),
                    };
                    let name = if matches!(op, BinOp::Mul) { "mul" } else { "div" };
                    sh::check(
                        &got,
                        &want,
                        false,
                        &format!("reported {name} neg={neg} p={p} {rm:?}"),
                    )?;
                    checked += 1;
                }
            }
        }
    }
    assert_eq!(checked, 10 * (5 * 2 * 2 * 7 + 2 * 2 * 7));
    Ok(())
}
