// Integer constructors at 1 <= p < type width round once to p bits (ToEven for from_*(x, p)), as MPFR
// set_ui/set_si do; p = 0 and p > MAX_PRECISION stay refused. Gold: Python exact rounding (see common).
#[path = "b2_int_ctor_common/mod.rs"]
mod common;

use common::{check, exhaustive, grid, mode, signed, Row};
use zenith_float_num::{ExactNum, RoundingMode, MAX_PRECISION};

fn ctor(r: &Row) -> ExactNum {
    let s = signed(r.neg, r.mag);
    let (p, m) = (r.p, r.mag);
    match r.t {
        "u8" => ExactNum::from_u8(m as u8, p),
        "i8" => ExactNum::from_i8(s as i8, p),
        "u16" => ExactNum::from_u16(m as u16, p),
        "i16" => ExactNum::from_i16(s as i16, p),
        "u32" => ExactNum::from_u32(m as u32, p),
        "i32" => ExactNum::from_i32(s as i32, p),
        "u64" => ExactNum::from_u64(m as u64, p),
        "i64" => ExactNum::from_i64(s as i64, p),
        "u128" => ExactNum::from_u128(m, p),
        _ => ExactNum::from_i128(s, p),
    }
}

fn run(rows: &[Row]) {
    let bad: Vec<String> = rows
        .iter()
        .filter(|r| mode(r.m) == RoundingMode::ToEven)
        .filter_map(|r| check(r, &ctor(r), "from"))
        .collect();
    assert!(
        bad.is_empty(),
        "{} mismatches, first: {:?}",
        bad.len(),
        &bad[..bad.len().min(5)]
    );
}

#[test]
fn default_ctor_rounds_to_even_on_the_wide_grid() {
    run(&grid());
}

#[test]
fn default_ctor_rounds_to_even_exhaustive_u8_i8_p1_to_8() {
    run(&exhaustive());
}

#[test]
fn default_ctor_still_refuses_p0_and_above_max() {
    for p in [0, MAX_PRECISION + 1] {
        assert!(ExactNum::from_u64(1000, p).is_nan());
        assert!(ExactNum::from_i64(-7, p).is_nan());
        assert!(ExactNum::from_u8(3, p).is_nan());
        assert!(ExactNum::from_u128(5, p).is_nan());
    }
}
