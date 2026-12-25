//! struve_h(1; z) with z = ExactNum::from_u64(1000, p) and nu = from_u64(1, p) at p below 64, in all six
//! modes. Before the integer-constructor fix both inputs were NaN(InvalidArgument) at p < 64. Below 10 bits
//! the constructor rounds 1000 to p bits (ties to even), so the gold is H_1 at that rounded z: mpmath 1.3.0
//! struveh at 800 bits (ww/h1000-lowp-gold.py), rounded to p bits in the mode.
use zenith_float_num::{Consts, ExactNum, RoundingMode as R};

static ROWS: [(usize, R, u128, i64); 72] = [
    (1, R::Up, 1u128, 0),
    (1, R::Down, 1u128, -1),
    (1, R::ToZero, 1u128, -1),
    (1, R::FromZero, 1u128, 0),
    (1, R::ToEven, 1u128, -1),
    (1, R::ToOdd, 1u128, -1),
    (2, R::Up, 3u128, -2),
    (2, R::Down, 2u128, -2),
    (2, R::ToZero, 2u128, -2),
    (2, R::FromZero, 3u128, -2),
    (2, R::ToEven, 2u128, -2),
    (2, R::ToOdd, 2u128, -2),
    (3, R::Up, 5u128, -3),
    (3, R::Down, 4u128, -3),
    (3, R::ToZero, 4u128, -3),
    (3, R::FromZero, 5u128, -3),
    (3, R::ToEven, 5u128, -3),
    (3, R::ToOdd, 5u128, -3),
    (5, R::Up, 21u128, -5),
    (5, R::Down, 20u128, -5),
    (5, R::ToZero, 20u128, -5),
    (5, R::FromZero, 21u128, -5),
    (5, R::ToEven, 20u128, -5),
    (5, R::ToOdd, 20u128, -5),
    (8, R::Up, 157u128, -8),
    (8, R::Down, 156u128, -8),
    (8, R::ToZero, 156u128, -8),
    (8, R::FromZero, 157u128, -8),
    (8, R::ToEven, 157u128, -8),
    (8, R::ToOdd, 157u128, -8),
    (9, R::Up, 314u128, -9),
    (9, R::Down, 313u128, -9),
    (9, R::ToZero, 313u128, -9),
    (9, R::FromZero, 314u128, -9),
    (9, R::ToEven, 313u128, -9),
    (9, R::ToOdd, 313u128, -9),
    (10, R::Up, 627u128, -10),
    (10, R::Down, 626u128, -10),
    (10, R::ToZero, 626u128, -10),
    (10, R::FromZero, 627u128, -10),
    (10, R::ToEven, 627u128, -10),
    (10, R::ToOdd, 627u128, -10),
    (11, R::Up, 1254u128, -11),
    (11, R::Down, 1253u128, -11),
    (11, R::ToZero, 1253u128, -11),
    (11, R::FromZero, 1254u128, -11),
    (11, R::ToEven, 1253u128, -11),
    (11, R::ToOdd, 1253u128, -11),
    (16, R::Up, 40098u128, -16),
    (16, R::Down, 40097u128, -16),
    (16, R::ToZero, 40097u128, -16),
    (16, R::FromZero, 40098u128, -16),
    (16, R::ToEven, 40097u128, -16),
    (16, R::ToOdd, 40097u128, -16),
    (32, R::Up, 2627815945u128, -32),
    (32, R::Down, 2627815944u128, -32),
    (32, R::ToZero, 2627815944u128, -32),
    (32, R::FromZero, 2627815945u128, -32),
    (32, R::ToEven, 2627815944u128, -32),
    (32, R::ToOdd, 2627815944u128, -32),
    (53, R::Up, 5510929463020871u128, -53),
    (53, R::Down, 5510929463020870u128, -53),
    (53, R::ToZero, 5510929463020870u128, -53),
    (53, R::FromZero, 5510929463020871u128, -53),
    (53, R::ToEven, 5510929463020871u128, -53),
    (53, R::ToOdd, 5510929463020871u128, -53),
    (63, R::Up, 5643191770133371754u128, -63),
    (63, R::Down, 5643191770133371753u128, -63),
    (63, R::ToZero, 5643191770133371753u128, -63),
    (63, R::FromZero, 5643191770133371754u128, -63),
    (63, R::ToEven, 5643191770133371753u128, -63),
    (63, R::ToOdd, 5643191770133371753u128, -63),
];

fn mk(man: u128, ex: i64) -> ExactNum {
    ExactNum::from_u128(man, 128).ldexp(ex, 128, R::ToEven)
}

#[test]
fn struve_h_1_at_1000_below_64_bits_matches_mpmath() -> Result<(), zenith_float_num::Error> {
    let mut cc = Consts::new()?;
    let mut bad = Vec::new();
    for &(p, rm, wm, we) in ROWS.iter() {
        let z = ExactNum::from_u64(1000, p);
        let got = z.struve_h(&ExactNum::from_u64(1, p), p, rm, &mut cc);
        if got.is_nan() || got.compare(&mk(wm, we)) != Some(0) {
            bad.push(format!("p={p} {rm:?}: got {got:?} want {wm} 2^{we}"));
        }
    }
    assert!(bad.is_empty(), "{} wrong:\n{}", bad.len(), bad.join("\n"));
    Ok(())
}
