//! `ExactNum::from_raw_parts` enforces its documented checks (2.0.0 audit, defect 5; migrated
//! to the `RawParts` API in R14).

use std::ops::Neg;
use zenith_float_num::{
    Error, ExactNum, RawKind, RawParts, Word, EXPONENT_MAX, EXPONENT_MIN, WORD_BIT_SIZE,
};

fn parts(words: &[Word], negative: bool, exponent: i64) -> RawParts<'_> {
    RawParts {
        kind: RawKind::Finite,
        words,
        precision: words.len() * WORD_BIT_SIZE,
        negative,
        exponent,
        inexact: false,
        op_inexact: false,
    }
}

fn assert_invalid(p: &RawParts<'_>, what: &str) {
    assert!(
        matches!(ExactNum::from_raw_parts(p), Err(Error::InvalidArgument)),
        "Expected InvalidArgument for {what}"
    );
}

fn round_trip(x: &ExactNum) -> Result<ExactNum, Error> {
    ExactNum::from_raw_parts(&x.as_raw_parts())
}

#[test]
fn from_raw_parts_round_trips_valid_parts() -> Result<(), Error> {
    let ps = [64, 128, 256, 1024];
    let vs = [1u64, 3, 0xFFFF_FFFF_FFFF_FFFF, 0x8000_0000_0000_0001];
    let es = [EXPONENT_MIN, EXPONENT_MIN + 1, -1, 0, 1, EXPONENT_MAX - 1, EXPONENT_MAX];
    for &p in &ps {
        for &v in &vs {
            for &e in &es {
                for negative in [false, true] {
                    let mut x = ExactNum::from_u64(v, p);
                    x.set_exponent(e);
                    if negative {
                        x = x.neg();
                    }
                    let y = round_trip(&x)?;
                    assert_eq!(x, y, "p={p}, v={v}, e={e}, negative={negative}");
                }
            }
        }
        assert_eq!(
            round_trip(&ExactNum::min_positive(p))?,
            ExactNum::min_positive(p)
        );
        assert_eq!(
            round_trip(&ExactNum::min_positive(p).neg())?,
            ExactNum::min_positive(p).neg()
        );
    }
    Ok(())
}

#[test]
fn from_raw_parts_rejects_inconsistent_parts() -> Result<(), Error> {
    for p in [64usize, 128, 256, 1024] {
        let x = ExactNum::from_u64(3, p);
        let good = x.as_raw_parts();
        // (a) precision one more / one less than the stored width.
        for precision in [p + 1, p - 1] {
            let bad = RawParts {
                precision,
                ..parts(good.words, false, good.exponent)
            };
            assert_invalid(&bad, &format!("precision {precision} for p={p}"));
        }
        // (b)-(c) a subnormal mantissa (lowest bit only) needs e == EXPONENT_MIN.
        let mut m: Vec<Word> = vec![0; p / WORD_BIT_SIZE];
        if let Some(w) = m.first_mut() {
            *w = 1;
        }
        for e in [EXPONENT_MIN + 1, -1, 0, 1, EXPONENT_MAX] {
            for negative in [false, true] {
                assert_invalid(&parts(&m, negative, e), &format!("subnormal e={e} p={p}"));
            }
        }
        for negative in [false, true] {
            let y = ExactNum::from_raw_parts(&parts(&m, negative, EXPONENT_MIN))?;
            let want = if negative {
                ExactNum::min_positive(p).neg()
            } else {
                ExactNum::min_positive(p)
            };
            assert_eq!(y, want, "subnormal p={p} negative={negative}");
        }
        // (d) all-zero words are not a finite non-zero value.
        let z: Vec<Word> = vec![0; p / WORD_BIT_SIZE];
        for negative in [false, true] {
            assert_invalid(
                &parts(&z, negative, EXPONENT_MIN),
                &format!("all-zero p={p}"),
            );
        }
    }
    Ok(())
}

#[test]
fn from_raw_parts_zero_may_carry_op_inexact_but_inf_nan_may_not() -> Result<(), Error> {
    let w = [0 as Word];
    for negative in [false, true] {
        let z = RawParts {
            kind: RawKind::Zero,
            inexact: true,
            op_inexact: true,
            ..parts(&w, negative, 0)
        };
        let x = ExactNum::from_raw_parts(&z)?;
        assert!(x.is_zero() && x.is_negative() == negative);
        assert!(x.inexact() && x.inexact_accumulated());
        let r = x.as_raw_parts();
        assert!(r.kind == RawKind::Zero && r.negative == negative && r.inexact && r.op_inexact);
    }
    for kind in [RawKind::Inf, RawKind::NaN] {
        let s = RawParts {
            kind,
            words: &[],
            precision: 0,
            negative: false,
            exponent: 0,
            inexact: true,
            op_inexact: true,
        };
        assert_invalid(&s, "Inf/NaN with inexact and op_inexact");
    }
    Ok(())
}

fn special(inf: bool) -> RawParts<'static> {
    RawParts {
        kind: if inf { RawKind::Inf } else { RawKind::NaN },
        words: &[],
        precision: 0,
        negative: false,
        exponent: 0,
        inexact: false,
        op_inexact: false,
    }
}

/// Each field of an Inf / NaN that must be empty is checked on its own: a stray word with no precision, a precision with
/// no word, an exponent, `inexact` alone and `op_inexact` alone each make the parts invalid.
#[test]
fn from_raw_parts_inf_nan_reject_each_stray_field() -> Result<(), String> {
    for inf in [true, false] {
        let name = if inf { "Inf" } else { "NaN" };
        let clean = ExactNum::from_raw_parts(&special(inf));
        if clean.is_err() {
            return Err(format!("clean {name} parts: {clean:?}"));
        }
        let one: [Word; 1] = [0];
        let cases = [
            (
                "a word with precision 0",
                RawParts {
                    words: &one,
                    ..special(inf)
                },
            ),
            (
                "precision 64 with no word",
                RawParts {
                    precision: WORD_BIT_SIZE,
                    ..special(inf)
                },
            ),
            (
                "exponent 1",
                RawParts {
                    exponent: 1,
                    ..special(inf)
                },
            ),
            (
                "inexact alone",
                RawParts {
                    inexact: true,
                    ..special(inf)
                },
            ),
            (
                "op_inexact alone",
                RawParts {
                    op_inexact: true,
                    ..special(inf)
                },
            ),
        ];
        for (what, p) in &cases {
            if !matches!(ExactNum::from_raw_parts(p), Err(Error::InvalidArgument)) {
                return Err(format!("{name} with {what} was not InvalidArgument"));
            }
        }
    }
    Ok(())
}

/// Only a NaN refuses `negative`; an Inf keeps its sign.
#[test]
fn from_raw_parts_nan_rejects_negative_but_inf_keeps_it() -> Result<(), String> {
    let nan_neg = RawParts {
        negative: true,
        ..special(false)
    };
    if !matches!(
        ExactNum::from_raw_parts(&nan_neg),
        Err(Error::InvalidArgument)
    ) {
        return Err("a negative NaN was not InvalidArgument".to_string());
    }
    let nan = ExactNum::from_raw_parts(&special(false)).map_err(|e| format!("NaN: {e:?}"))?;
    if !nan.is_nan() {
        return Err(format!("positive NaN parts gave {nan:?}"));
    }
    let neg_inf = RawParts {
        negative: true,
        ..special(true)
    };
    let inf = ExactNum::from_raw_parts(&neg_inf).map_err(|e| format!("-Inf: {e:?}"))?;
    if !(inf.is_inf() && inf.is_negative()) {
        return Err(format!("negative Inf parts gave {inf:?}"));
    }
    Ok(())
}
