//! struve_h with nu wider than the working precision near a Gamma pole (Rusty round 4 bug 1): nu = -5/2 + 2^-300,
//! -5/2 + 2^-1000, -5/2 + 2^-300 + 2^-1000, -5/2 + 2^-150 + 2^-1000, -7/2 + 2^-400 and -3/2 - 2^-500, with z
//! tiny and moderate. Expected values: the 11.2.1 series at 3000 bits in mpmath 1.3.0, rounded to 64 bits
//! (ww/wide-nu-gold.py).

use zenith_float_num::{Consts, ExactNum, RoundingMode as R};

const W: usize = 4096;

fn p2(e: i64) -> ExactNum {
    ExactNum::from_u8(1, 64).ldexp(e, 64, R::ToEven)
}
fn half(n: u8) -> ExactNum {
    -ExactNum::from_u8(n, 64).div(&ExactNum::from_u8(2, 64), 64, R::ToEven)
}
fn mk(neg: bool, man: u128, ex: i64) -> ExactNum {
    let hi = ExactNum::from_u64((man >> 64) as u64, 128).ldexp(64, 128, R::ToEven);
    let v = hi
        .add(&ExactNum::from_u64(man as u64, 128), 128, R::ToEven)
        .ldexp(ex, 128, R::ToEven);
    if neg {
        -v
    } else {
        v
    }
}

fn input(lab: &str) -> (ExactNum, ExactNum) {
    match lab {
        "r1" => (p2(-120), half(5).add(&p2(-300), W, R::ToEven)),
        "r2" => (p2(-120), half(5).add(&p2(-1000), W, R::ToEven)),
        "r3" => (
            p2(-200),
            half(5)
                .add(&p2(-300), W, R::ToEven)
                .add(&p2(-1000), W, R::ToEven),
        ),
        "r4" => (
            p2(-120),
            half(5)
                .add(&p2(-150), W, R::ToEven)
                .add(&p2(-1000), W, R::ToEven),
        ),
        "r5" => (p2(-120), half(7).add(&p2(-400), W, R::ToEven)),
        "r6" => (p2(-3), half(5).add(&p2(-300), W, R::ToEven)),
        "r7" => (
            ExactNum::from_u8(3, 64),
            half(5).add(&p2(-300), W, R::ToEven),
        ),
        _ => (p2(-3), half(3).add(&-p2(-500), W, R::ToEven)),
    }
}

static ROWS: [(&str, R, bool, u128, i64); 24] = [
    ("r1", R::ToEven, true, 14718372293494604904u128, -182),
    ("r1", R::Up, true, 14718372293494604904u128, -182),
    ("r1", R::Down, true, 14718372293494604905u128, -182),
    ("r2", R::ToEven, false, 15699597113060911898u128, -368),
    ("r2", R::Up, false, 15699597113060911899u128, -368),
    ("r2", R::Down, false, 15699597113060911898u128, -368),
    ("r3", R::ToEven, true, 14718372293494604904u128, -62),
    ("r3", R::Up, true, 14718372293494604904u128, -62),
    ("r3", R::Down, true, 14718372293494604905u128, -62),
    ("r4", R::ToEven, true, 14718372293494604904u128, -32),
    ("r4", R::Up, true, 14718372293494604904u128, -32),
    ("r4", R::Down, true, 14718372293494604905u128, -32),
    ("r5", R::ToEven, false, 14718372293494604904u128, -160),
    ("r5", R::Up, false, 14718372293494604905u128, -160),
    ("r5", R::Down, false, 14718372293494604904u128, -160),
    ("r6", R::ToEven, false, 11088907122448204447u128, -75),
    ("r6", R::Up, false, 11088907122448204448u128, -75),
    ("r6", R::Down, false, 11088907122448204447u128, -75),
    ("r7", R::ToEven, false, 15226312681650113331u128, -65),
    ("r7", R::Up, false, 15226312681650113331u128, -65),
    ("r7", R::Down, false, 15226312681650113330u128, -65),
    ("r8", R::ToEven, true, 13854944361506632594u128, -70),
    ("r8", R::Up, true, 13854944361506632593u128, -70),
    ("r8", R::Down, true, 13854944361506632594u128, -70),
];

#[test]
fn struve_h_wide_nu_near_poles_matches_mpmath() -> Result<(), zenith_float_num::Error> {
    let mut cc = Consts::new()?;
    let mut bad = Vec::new();
    for (lab, rm, wn, wm, we) in ROWS {
        let (z, nu) = input(lab);
        let got = z.struve_h(&nu, 64, rm, &mut cc);
        if got.is_nan() || got.compare(&mk(wn, wm, we)) != Some(0) {
            bad.push(format!("{lab} {rm:?}: got {got:?} want {wn} {wm} 2^{we}"));
        }
    }
    assert!(bad.is_empty(), "{} wrong:\n{}", bad.len(), bad.join("\n"));
    Ok(())
}
