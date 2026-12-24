// The rounding-mode integer constructors from_*_rm(x, p, rm) at 1 <= p < type width round once to p bits in
// rm and flag inexact, as MPFR set_ui/set_si with a mode do. Gold: Python exact rounding (see common).
#[path = "b2_int_ctor_common/mod.rs"]
mod common;

use common::{check, exhaustive, grid, mode, signed, Row};
use zenith_float_num::{ExactNum, RoundingMode, MAX_PRECISION};

fn ctor(r: &Row) -> ExactNum {
    let s = signed(r.neg, r.mag);
    let (p, m, rm) = (r.p, r.mag, mode(r.m));
    match r.t {
        "u8" => ExactNum::from_u8_rm(m as u8, p, rm),
        "i8" => ExactNum::from_i8_rm(s as i8, p, rm),
        "u16" => ExactNum::from_u16_rm(m as u16, p, rm),
        "i16" => ExactNum::from_i16_rm(s as i16, p, rm),
        "u32" => ExactNum::from_u32_rm(m as u32, p, rm),
        "i32" => ExactNum::from_i32_rm(s as i32, p, rm),
        "u64" => ExactNum::from_u64_rm(m as u64, p, rm),
        "i64" => ExactNum::from_i64_rm(s as i64, p, rm),
        "u128" => ExactNum::from_u128_rm(m, p, rm),
        _ => ExactNum::from_i128_rm(s, p, rm),
    }
}

fn run(rows: &[Row]) {
    let bad: Vec<String> = rows
        .iter()
        .filter_map(|r| check(r, &ctor(r), "from_rm"))
        .collect();
    assert!(
        bad.is_empty(),
        "{} mismatches, first: {:?}",
        bad.len(),
        &bad[..bad.len().min(5)]
    );
}

#[test]
fn rm_ctor_rounds_in_all_six_modes_on_the_wide_grid() {
    run(&grid());
}

#[test]
fn rm_ctor_rounds_in_all_six_modes_exhaustive_u8_i8_p1_to_8() {
    run(&exhaustive());
}

#[test]
fn rm_ctor_refuses_p0_and_above_max() {
    for p in [0, MAX_PRECISION + 1] {
        for rm in [
            RoundingMode::None,
            RoundingMode::Up,
            RoundingMode::Down,
            RoundingMode::ToZero,
            RoundingMode::FromZero,
            RoundingMode::ToEven,
            RoundingMode::ToOdd,
        ] {
            assert!(ExactNum::from_u64_rm(1000, p, rm).is_nan());
            assert!(ExactNum::from_i64_rm(-7, p, rm).is_nan());
            assert!(ExactNum::from_u8_rm(3, p, rm).is_nan());
            assert!(ExactNum::from_i128_rm(-5, p, rm).is_nan());
            assert!(ExactNum::from_u128_rm(5, p, rm).is_nan());
        }
    }
}
