//! Public Clebsch-Gordan / Wigner 3j/6j on `ExactNum`: domain, selection
//! rules, resource bound, directed rounding, and exact identities.
//! Values are pinned limb-exactly against sympy exact golds in
//! `specials_oracle` (wigner rows); these hand rows cover what a golden
//! row cannot state.

use zenith_float_num::{Consts, Error, ExactNum, Radix, RoundingMode};

fn parse(text: &str, p: usize, cc: &mut Consts) -> ExactNum {
    ExactNum::parse(text, Radix::Dec, p, RoundingMode::ToEven, cc)
}

fn same_bits(a: &ExactNum, b: &ExactNum) -> bool {
    a.sign() == b.sign()
        && a.exponent() == b.exponent()
        && a.mantissa_digits() == b.mantissa_digits()
}

fn is_invalid(n: &ExactNum) -> bool {
    n.is_nan() && n.err() == Some(Error::InvalidArgument)
}

fn is_resource(n: &ExactNum) -> bool {
    n.is_nan() && n.err() == Some(Error::MemoryAllocation)
}

#[test]
fn wigner_domain_and_selection() {
    let p = 64;
    let rm = RoundingMode::ToEven;
    // Invalid quantum numbers: negative 2j, |2m| > 2j, parity mismatch.
    assert!(is_invalid(&ExactNum::wigner_3j(
        [-2, 2, 0],
        [0, 0, 0],
        p,
        rm
    )));
    assert!(is_invalid(&ExactNum::wigner_3j(
        [2, 2, 0],
        [4, -4, 0],
        p,
        rm
    )));
    assert!(is_invalid(&ExactNum::wigner_3j(
        [3, 2, 1],
        [0, 0, 0],
        p,
        rm
    )));
    assert!(is_invalid(&ExactNum::clebsch_gordan(
        [2, 2, 4],
        [1, 1, 2],
        p,
        rm
    )));
    assert!(is_invalid(&ExactNum::clebsch_gordan(
        [2, 2, -4],
        [0, 0, 0],
        p,
        rm
    )));
    assert!(is_invalid(&ExactNum::wigner_6j([2, 2, 2, 2, 2, -2], p, rm)));
    // Selection-rule zeros are exact zeros, not NaN.
    assert!(ExactNum::wigner_3j([2, 2, 2], [0, 0, 2], p, rm).is_zero());
    assert!(ExactNum::wigner_3j([2, 2, 6], [0, 0, 0], p, rm).is_zero());
    assert!(ExactNum::wigner_3j([1, 1, 4], [1, -1, 0], p, rm).is_zero());
    assert!(ExactNum::clebsch_gordan([2, 2, 4], [2, 0, 0], p, rm).is_zero());
    assert!(ExactNum::clebsch_gordan([2, 2, 8], [0, 0, 0], p, rm).is_zero());
    assert!(ExactNum::wigner_6j([2, 2, 8, 2, 2, 2], p, rm).is_zero());
    assert!(ExactNum::wigner_6j([1, 1, 1, 1, 1, 1], p, rm).is_zero());
    // Selection zeros answer at any magnitude, before the resource bound.
    assert!(ExactNum::wigner_3j([i64::MAX, 3, 2], [1, -1, 0], p, rm).is_zero());
    assert!(ExactNum::wigner_6j([i64::MAX, 2, 0, 2, 2, 2], p, rm).is_zero());
    // Past the exact substrate bound: a resource refusal, never a value.
    assert!(is_resource(&ExactNum::wigner_3j(
        [20000, 20000, 0],
        [0, 0, 0],
        p,
        rm
    )));
    assert!(is_resource(&ExactNum::clebsch_gordan(
        [20000, 20000, 0],
        [0, 0, 0],
        p,
        rm
    )));
    assert!(is_resource(&ExactNum::wigner_6j(
        [20000, 20000, 0, 20000, 20000, 0],
        p,
        rm
    )));
}

#[test]
fn wigner_values_and_rounding() -> Result<(), Box<dyn std::error::Error>> {
    let mut cc = Consts::new()?;
    let p = 128;
    let rm = RoundingMode::ToEven;
    // 6j {0 0 0; 0 0 0} = 1 and {1 1 1; 1 1 1} = 1/6 (doubled args).
    assert!(same_bits(
        &ExactNum::wigner_6j([0, 0, 0, 0, 0, 0], p, rm),
        &parse("1", p, &mut cc)
    ));
    let sixth = ExactNum::wigner_6j([2, 2, 2, 2, 2, 2], p, rm);
    let want = parse("1", p, &mut cc).div(&parse("6", p, &mut cc), p, rm);
    assert!(same_bits(&sixth, &want));
    // Directed rounding brackets the exact value one ulp apart.
    let down = ExactNum::wigner_6j([2, 2, 2, 2, 2, 2], 53, RoundingMode::Down);
    let up = ExactNum::wigner_6j([2, 2, 2, 2, 2, 2], 53, RoundingMode::Up);
    assert_eq!(down.compare(&up), Some(-1));
    assert!(same_bits(
        &ExactNum::wigner_6j([2, 2, 2, 2, 2, 2], 53, RoundingMode::ToZero),
        &down
    ));
    assert!(same_bits(
        &ExactNum::wigner_6j([2, 2, 2, 2, 2, 2], 53, RoundingMode::FromZero),
        &up
    ));
    // 3j (1 1 0; 0 0 0) = -1/sqrt(3); CG <1 1 1 0 | 2 1> = 1/sqrt(2).
    let t = ExactNum::wigner_3j([2, 2, 0], [0, 0, 0], p, rm);
    let mut want_t = parse("1", p + 64, &mut cc)
        .div(&parse("3", p + 64, &mut cc).sqrt(p + 64, rm), p + 64, rm)
        .neg_ref();
    let _ = want_t.set_precision(p, rm);
    assert!(same_bits(&t, &want_t));
    let cg = ExactNum::clebsch_gordan([2, 2, 4], [2, 0, 2], p, rm);
    let mut want_cg =
        parse("1", p + 64, &mut cc).div(&parse("2", p + 64, &mut cc).sqrt(p + 64, rm), p + 64, rm);
    let _ = want_cg.set_precision(p, rm);
    assert!(same_bits(&cg, &want_cg));
    // Negative values swap the directed modes.
    let neg_down = ExactNum::wigner_3j([2, 2, 0], [0, 0, 0], 53, RoundingMode::Down);
    let neg_up = ExactNum::wigner_3j([2, 2, 0], [0, 0, 0], 53, RoundingMode::Up);
    assert_eq!(neg_down.compare(&neg_up), Some(-1));
    assert!(same_bits(
        &ExactNum::wigner_3j([2, 2, 0], [0, 0, 0], 53, RoundingMode::FromZero),
        &neg_down
    ));
    assert!(same_bits(
        &ExactNum::wigner_3j([2, 2, 0], [0, 0, 0], 53, RoundingMode::ToZero),
        &neg_up
    ));
    // Half-integer: 3j (1/2 1/2 1; 1/2 -1/2 0) = 1/sqrt(6).
    let half = ExactNum::wigner_3j([1, 1, 2], [1, -1, 0], p, rm);
    let mut want_half =
        parse("1", p + 64, &mut cc).div(&parse("6", p + 64, &mut cc).sqrt(p + 64, rm), p + 64, rm);
    let _ = want_half.set_precision(p, rm);
    assert!(same_bits(&half, &want_half));
    Ok(())
}
