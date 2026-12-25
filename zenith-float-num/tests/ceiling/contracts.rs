//! What the precision ceiling (`MAX_PRECISION` = 2^24, Jeff's ruling 2026-12-07 23:56 CT) means for the entry
//! points that do not take a plain precision argument: the operator traits, the auto-precision sentinel
//! `usize::MAX` of the parsers, the constructors that take their width from caller data, and the binary decoder.

use std::str::FromStr;
use zenith_float_num::{
    Consts, Error, ExactNum, Radix, RawKind, RawParts, RoundingMode, Word, BINARY_MAX_U32,
    DEFAULT_P, MAX_PRECISION, WORD_BIT_SIZE, WORD_SIGNIFICANT_BIT,
};

fn words(n: usize) -> Vec<Word> {
    let mut w = vec![0; n];
    if let Some(top) = w.last_mut() {
        *top = WORD_SIGNIFICANT_BIT;
    }
    w
}

/// The operator traits take the precision from `DEFAULT_P`, not from an operand, so no operator result can be wider
/// than the ceiling: an operand at the ceiling still gives a `DEFAULT_P` result.
#[test]
fn operators_use_default_p_whatever_the_operands_precision() {
    for pa in [DEFAULT_P, 4096, MAX_PRECISION] {
        let a = || ExactNum::from_u8(3, pa);
        let b = ExactNum::from_u8(5, MAX_PRECISION);
        let got = [("+", a() + &b), ("-", a() - &b), ("*", a() * &b), ("/", a() / &b)];
        for (op, r) in got {
            assert_eq!(
                r.precision(),
                Some(DEFAULT_P),
                "{op} with operand precision {pa}"
            );
        }
    }
}

/// `usize::MAX` is not a precision but the sentinel "the precision of the numeral itself", for `parse`, `FromStr`
/// and the macros; it is not an oversize request. The sentinel `usize::MAX - 1` is not special: it is above the
/// ceiling.
#[test]
fn usize_max_is_the_auto_precision_sentinel_of_the_parsers() -> Result<(), Error> {
    let mut cc = Consts::new()?;
    let auto = ExactNum::parse("1.5", Radix::Dec, usize::MAX, RoundingMode::ToEven, &mut cc);
    assert_eq!(auto.err(), None);
    assert_eq!(
        auto.compare(&ExactNum::parse(
            "1.5",
            Radix::Dec,
            DEFAULT_P,
            RoundingMode::ToEven,
            &mut cc
        )),
        Some(0)
    );
    assert_eq!(ExactNum::from_str("1.5")?.err(), None);
    for p in [MAX_PRECISION + 1, usize::MAX - 1] {
        let r = ExactNum::parse("1.5", Radix::Dec, p, RoundingMode::ToEven, &mut cc);
        assert_eq!(r.err(), Some(Error::InvalidArgument), "parse at {p}");
    }
    Ok(())
}

/// `from_words` and `from_raw_parts` take their width from the data. A width of the ceiling is
/// accepted, one word more is
/// `InvalidArgument`.
#[test]
fn data_driven_constructors_refuse_a_width_above_the_ceiling() {
    let at = words(MAX_PRECISION / WORD_BIT_SIZE);
    let over = words(MAX_PRECISION / WORD_BIT_SIZE + 1);
    assert_eq!(
        ExactNum::from_words(&at, zenith_float_num::Sign::Pos, 1).err(),
        None
    );
    assert_eq!(
        ExactNum::from_words(&over, zenith_float_num::Sign::Pos, 1).err(),
        Some(Error::InvalidArgument)
    );
    for (w, ok) in [(&at, true), (&over, false)] {
        let parts = RawParts {
            kind: RawKind::Finite,
            words: w,
            precision: w.len() * WORD_BIT_SIZE,
            negative: false,
            exponent: 1,
            inexact: false,
            op_inexact: false,
        };
        match ExactNum::from_raw_parts(&parts) {
            Ok(x) => assert!(
                ok && x.err().is_none(),
                "width {} accepted",
                parts.precision
            ),
            Err(e) => assert!(
                !ok && e == Error::InvalidArgument,
                "width {}: {e:?}",
                parts.precision
            ),
        }
    }
}

/// The binary decoder's own width bound, `BINARY_MAX_U32` words of 32 bits, is below the ceiling and is refused with
/// `InvalidArgument`: a record that claims one word more than that is invalid data.
#[test]
fn the_binary_decoder_bound_is_below_the_ceiling_and_refuses_with_invalid_argument(
) -> Result<(), Error> {
    const { assert!(BINARY_MAX_U32 * 32 < MAX_PRECISION) };
    let x = ExactNum::from_words(&words(BINARY_MAX_U32 / 2), zenith_float_num::Sign::Pos, 1);
    let mut bytes = x.to_bytes()?;
    assert_eq!(ExactNum::from_bytes(&bytes)?.compare(&x), Some(0));
    let claimed = u32::try_from(BINARY_MAX_U32 + 1).map_err(|_| Error::InvalidArgument)?;
    bytes[12..16].copy_from_slice(&claimed.to_be_bytes());
    assert_eq!(
        ExactNum::from_bytes(&bytes).err(),
        Some(Error::InvalidArgument)
    );
    Ok(())
}
