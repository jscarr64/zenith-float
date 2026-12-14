//! expr! leaves that p_wrk bits cannot hold (bug C). traverse_path rounded a path leaf to p_wrk and then marked it
//! exact, so in tan(x * 3) with a 321-bit x landing within 2^-130 of pi/2 the product looked exact, the tan error
//! estimate added nothing, and expr! returned tan of the rounded leaf (p = 64: 14394297945040695245 * 2^66 instead of
//! 14394297943733105830 * 2^66). The docs say an input is interpreted as exact.
//!
//! Reference: ExactNum::tan / sin / cos of the exact product 3x at q + 264 bits (an independent path; the fixed rows
//! were checked against mpmath 1.3.0 at 400 and 900 bits: ww/tangold.py, log 2026-12-14/*-tanrows.log).
//! Rows: x = (pi_q * k / 2) / 3 rounded Up or Down at q + 256 bits (both sides), k = 1, -1, 2, 3, q = p+1 .. p+399,
//! p = 1, 64, 128, 4096, ToEven / Up / Down; an exhaustive sweep at p = 1..=12; a decimal &str leaf; exact leaves;
//! leaves on k pi_q / 2 at every p = 1..=128 (these rows and the &str rows: mpmath at two widths, ww/onrows.py, log
//! 2026-12-14/*-ondump.log).
//! The 2^24 tier is out of reach: tan at about 2^24 bits takes far over the 30 s row limit.
use zenith_float_macro::expr;
use zenith_float_num::{Consts, ExactNum, RoundingMode as R};

#[derive(Clone, Copy, Debug)]
enum F {
    Tan,
    Sin,
    Cos,
}

/// (x, exact 3x) with 3x within about 2^-q of k pi / 2.
fn leaf(cc: &mut Consts, k: i64, q: usize, up: bool) -> (ExactNum, ExactNum) {
    let big = q + 256;
    let t = cc
        .pi(q, R::None)
        .mul(&ExactNum::from_i64(k, 64), q + 8, R::None)
        .ldexp(-1, q + 8, R::None);
    let x = t.div(
        &ExactNum::from_u64(3, 64),
        big,
        if up { R::Up } else { R::Down },
    );
    let prod = ExactNum::from_u64(3, 64).mul(&x, big + 8, R::None);
    (x, prod)
}

fn check(
    cc: &mut Consts,
    f: F,
    k: i64,
    q: usize,
    up: bool,
    (p, rm): (usize, R),
    bad: &mut Vec<String>,
) {
    let (x, prod) = leaf(cc, k, q, up);
    let want = match f {
        F::Tan => prod.tan(p, rm, cc),
        F::Sin => prod.sin(p, rm, cc),
        F::Cos => prod.cos(p, rm, cc),
    };
    let got: ExactNum = match f {
        F::Tan => expr!(tan(x * 3), (p, rm, &mut *cc)),
        F::Sin => expr!(sin(x * 3), (p, rm, &mut *cc)),
        F::Cos => expr!(cos(x * 3), (p, rm, &mut *cc)),
    };
    if got.compare(&want) != Some(0) && !(got.is_nan() && want.is_nan()) {
        bad.push(format!("{f:?} k={k} q={q} up={up} p={p} {rm:?}"));
    }
}

#[test]
fn expr_trig_leaf_near_multiple_of_half_pi() -> Result<(), zenith_float_num::Error> {
    let mut cc = Consts::new()?;
    let mut bad = Vec::new();
    let mut n = 0;
    for p in [1usize, 64, 128] {
        for q in [p + 1, p + 2, p + 63, p + 64, p + 65, p + 200, p + 399] {
            for (f, ks) in [(F::Tan, [1i64, -1, 3]), (F::Sin, [2, -2, 4]), (F::Cos, [1, -1, 3])] {
                for k in ks {
                    for up in [true, false] {
                        for rm in [R::ToEven, R::Up, R::Down] {
                            check(&mut cc, f, k, q, up, (p, rm), &mut bad);
                            n += 1;
                        }
                    }
                }
            }
        }
    }
    assert!(
        bad.is_empty(),
        "{} of {n} wrong: {:?}",
        bad.len(),
        &bad[..bad.len().min(12)]
    );
    Ok(())
}

#[test]
fn expr_tan_leaf_p4096() -> Result<(), zenith_float_num::Error> {
    let mut cc = Consts::new()?;
    let mut bad = Vec::new();
    for q in [4097usize, 4160, 4300] {
        for rm in [R::ToEven, R::Up, R::Down] {
            check(&mut cc, F::Tan, 1, q, true, (4096, rm), &mut bad);
        }
    }
    assert!(bad.is_empty(), "{bad:?}");
    Ok(())
}

#[test]
fn expr_tan_leaf_exhaustive_small_p() -> Result<(), zenith_float_num::Error> {
    let mut cc = Consts::new()?;
    let mut bad = Vec::new();
    let mut n = 0;
    for p in 1usize..=12 {
        for q in (p + 1)..=(p + 140) {
            for up in [true, false] {
                for rm in [R::ToEven, R::Up, R::Down] {
                    check(&mut cc, F::Tan, 1, q, up, (p, rm), &mut bad);
                    n += 1;
                }
            }
        }
    }
    assert!(
        bad.is_empty(),
        "{} of {n} wrong: {:?}",
        bad.len(),
        &bad[..bad.len().min(12)]
    );
    Ok(())
}

/// A decimal string leaf that p_wrk bits cannot hold: pi/2 to 200 digits, about 10^-200 from pi/2, so tan is about
/// 10^200. Reference: tan of the string parsed at 2048 bits, which holds it to far below 10^-200 * 2^-128.
#[test]
fn expr_tan_str_leaf() -> Result<(), zenith_float_num::Error> {
    let mut cc = Consts::new()?;
    let s = "1.57079632679489661923132169163975144209858469968755291048747229615390820314310449931401741267105853399107404325664115332354692230477529111586267970406424055872514205135096926055277982231147447746519098221440548783296672306423782411689339158263560";
    for p in [1usize, 64, 128] {
        for rm in [R::ToEven, R::Up, R::Down] {
            let want = ExactNum::parse(s, zenith_float_num::Radix::Dec, 2048, R::ToEven, &mut cc)
                .tan(p, rm, &mut cc);
            let got: ExactNum = expr!(tan(s), (p, rm, &mut cc));
            assert_eq!(
                got.compare(&want),
                Some(0),
                "p={p} {rm:?}: got {got:?} want {want:?}"
            );
        }
    }
    Ok(())
}

/// A leaf that is itself k pi_q / 2 (q > p_wrk): rounded to p_wrk it can equal pi_{p_wrk} * k / 2 exactly, so the
/// Tan estimate's remainder is exactly 0 (the zero branch) at that p_wrk. Every p = 1..=128, both signs.
#[test]
fn expr_trig_leaf_on_multiple_of_half_pi() -> Result<(), zenith_float_num::Error> {
    let mut cc = Consts::new()?;
    let mut bad = Vec::new();
    let mut n = 0;
    for p in 1usize..=128 {
        for q in [p + 65, p + 200, p + 399] {
            for k in [1i64, -1, 3, 2, -2] {
                let x = cc
                    .pi(q, R::None)
                    .mul(&ExactNum::from_i64(k, 64), q + 8, R::None)
                    .ldexp(-1, q + 8, R::None);
                for rm in [R::ToEven, R::Up, R::Down] {
                    let (got, want): (ExactNum, ExactNum) = if k % 2 == 0 {
                        (expr!(sin(x), (p, rm, &mut cc)), x.sin(p, rm, &mut cc))
                    } else {
                        (expr!(tan(x), (p, rm, &mut cc)), x.tan(p, rm, &mut cc))
                    };
                    n += 1;
                    if got.compare(&want) != Some(0) {
                        bad.push(format!("k={k} q={q} p={p} {rm:?}"));
                    }
                }
            }
        }
    }
    assert!(
        bad.is_empty(),
        "{} of {n} wrong: {:?}",
        bad.len(),
        &bad[..bad.len().min(12)]
    );
    Ok(())
}

/// Leaves that p_wrk bits hold exactly stay exact: 3 * 7 and a 2-bit leaf with a 4096-bit precision field.
#[test]
fn expr_exact_leaves_unchanged() -> Result<(), zenith_float_num::Error> {
    let mut cc = Consts::new()?;
    let a = ExactNum::from_u64(3, 4096);
    let b = 7u64;
    for rm in [R::ToEven, R::Up, R::Down] {
        let got: ExactNum = expr!(a * b, (64, rm, &mut cc));
        assert_eq!(got.compare(&ExactNum::from_u64(21, 64)), Some(0));
        assert!(!got.inexact_accumulated(), "{got:?}");
    }
    Ok(())
}
