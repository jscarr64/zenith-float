//! B2 survivor kills on public ExactNum APIs (cargo-mutants on 748ad85f, ww/b2-157.txt).

use zenith_float_num::{ExactNum, RoundingMode};

/// num.rs:1699:21 (n > EXPONENT_MAX + 2 W -> >=) and 1699:47 (2 * W -> 2 + W): with
/// B = EXPONENT_MAX + 2 * MAX_INTERNAL_WORKING_WIDTH = 6917529027641081853, round(B) of 1 is still 1 and
/// round(B + 1) is refused (NaN). n = 5764607523034234881 (above EXPONENT_MAX + 2 + W) also leaves 1 unchanged.
/// Found by Rusty's second-agent check of ww/b2-equiv.md.
#[test]
fn round_cap_is_exponent_max_plus_two_working_widths() {
    let b: usize = 6_917_529_027_641_081_853;
    let one = ExactNum::from_u8(1, 64);
    for n in [b, 5_764_607_523_034_234_881] {
        let r = ExactNum::from_u8(1, 64).round(n, RoundingMode::ToEven);
        assert_eq!(r.compare(&one), Some(0), "round({n}) of 1 = {r:?}");
    }
    assert!(
        one.round(b + 1, RoundingMode::ToEven).is_nan(),
        "round(B + 1) must be refused"
    );
}
