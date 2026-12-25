//! weber_e at tiny z and integer nu (0, 1, 2, 3, 4, 6, -2, -3), with z = min_positive(64) = 2^(-2^62-63),
//! 3 min_positive and 2^(-2^41), plus the gate edges (z = 1/8 and 2^(-2^40-1), n = 2^32 and 2^32 + 2), in ToEven, Up and Down. Each call must finish within 20 s. Before the fix,
//! weber_e(min_positive, n) ran past 20 s in the 11.10 Maclaurin Ziv loop. Expected values: the 11.10 S1/S2
//! series at 700 bits in mpmath 1.3.0 (cross-checked against webere at z = 2^-40), rounded to 64 bits or, below
//! 2^-2^62, to the multiples of min_positive(64) (ww/weber-int-gold.py).

use std::sync::mpsc;
use std::time::Duration;
use zenith_float_num::{Consts, ExactNum, RoundingMode as R};
use zenith_float_testkit::test_time;

static ROWS: [(&str, i64, R, bool, u128, i64); 90] = [
    ("minpos", 0, R::ToEven, true, 1u128, -4611686018427387967),
    ("minpos", 0, R::Up, true, 0u128, -4611686018427387967),
    ("minpos", 0, R::Down, true, 1u128, -4611686018427387967),
    ("minpos", 1, R::ToEven, false, 11743562013128004906u128, -64),
    ("minpos", 1, R::Up, false, 11743562013128004906u128, -64),
    ("minpos", 1, R::Down, false, 11743562013128004905u128, -64),
    ("minpos", 2, R::ToEven, false, 0u128, -4611686018427387967),
    ("minpos", 2, R::Up, false, 1u128, -4611686018427387967),
    ("minpos", 2, R::Down, false, 0u128, -4611686018427387967),
    ("minpos", 3, R::ToEven, false, 15658082684170673208u128, -66),
    ("minpos", 3, R::Up, false, 15658082684170673208u128, -66),
    ("minpos", 3, R::Down, false, 15658082684170673207u128, -66),
    ("minpos", 4, R::ToEven, false, 0u128, -4611686018427387967),
    ("minpos", 4, R::Up, false, 1u128, -4611686018427387967),
    ("minpos", 4, R::Down, false, 0u128, -4611686018427387967),
    ("minpos", 6, R::ToEven, false, 0u128, -4611686018427387967),
    ("minpos", 6, R::Up, false, 1u128, -4611686018427387967),
    ("minpos", 6, R::Down, false, 0u128, -4611686018427387967),
    ("minpos", -2, R::ToEven, false, 0u128, -4611686018427387967),
    ("minpos", -2, R::Up, false, 1u128, -4611686018427387967),
    ("minpos", -2, R::Down, false, 0u128, -4611686018427387967),
    ("minpos", -3, R::ToEven, true, 15658082684170673208u128, -66),
    ("minpos", -3, R::Up, true, 15658082684170673207u128, -66),
    ("minpos", -3, R::Down, true, 15658082684170673208u128, -66),
    (
        "2^-2^41",
        0,
        R::ToEven,
        true,
        11743562013128004906u128,
        -2199023255616,
    ),
    (
        "2^-2^41",
        0,
        R::Up,
        true,
        11743562013128004905u128,
        -2199023255616,
    ),
    (
        "2^-2^41",
        0,
        R::Down,
        true,
        11743562013128004906u128,
        -2199023255616,
    ),
    (
        "2^-2^41",
        1,
        R::ToEven,
        false,
        11743562013128004906u128,
        -64,
    ),
    ("2^-2^41", 1, R::Up, false, 11743562013128004906u128, -64),
    ("2^-2^41", 1, R::Down, false, 11743562013128004905u128, -64),
    (
        "2^-2^41",
        2,
        R::ToEven,
        false,
        15658082684170673208u128,
        -2199023255618,
    ),
    (
        "2^-2^41",
        2,
        R::Up,
        false,
        15658082684170673208u128,
        -2199023255618,
    ),
    (
        "2^-2^41",
        2,
        R::Down,
        false,
        15658082684170673207u128,
        -2199023255618,
    ),
    (
        "2^-2^41",
        3,
        R::ToEven,
        false,
        15658082684170673208u128,
        -66,
    ),
    ("2^-2^41", 3, R::Up, false, 15658082684170673208u128, -66),
    ("2^-2^41", 3, R::Down, false, 15658082684170673207u128, -66),
    (
        "2^-2^41",
        4,
        R::ToEven,
        false,
        12526466147336538566u128,
        -2199023255620,
    ),
    (
        "2^-2^41",
        4,
        R::Up,
        false,
        12526466147336538567u128,
        -2199023255620,
    ),
    (
        "2^-2^41",
        4,
        R::Down,
        false,
        12526466147336538566u128,
        -2199023255620,
    ),
    (
        "2^-2^41",
        6,
        R::ToEven,
        false,
        10736970983431318771u128,
        -2199023255621,
    ),
    (
        "2^-2^41",
        6,
        R::Up,
        false,
        10736970983431318772u128,
        -2199023255621,
    ),
    (
        "2^-2^41",
        6,
        R::Down,
        false,
        10736970983431318771u128,
        -2199023255621,
    ),
    (
        "2^-2^41",
        -2,
        R::ToEven,
        false,
        15658082684170673208u128,
        -2199023255618,
    ),
    (
        "2^-2^41",
        -2,
        R::Up,
        false,
        15658082684170673208u128,
        -2199023255618,
    ),
    (
        "2^-2^41",
        -2,
        R::Down,
        false,
        15658082684170673207u128,
        -2199023255618,
    ),
    (
        "2^-2^41",
        -3,
        R::ToEven,
        true,
        15658082684170673208u128,
        -66,
    ),
    ("2^-2^41", -3, R::Up, true, 15658082684170673207u128, -66),
    ("2^-2^41", -3, R::Down, true, 15658082684170673208u128, -66),
    ("3minpos", 0, R::ToEven, true, 2u128, -4611686018427387967),
    ("3minpos", 0, R::Up, true, 1u128, -4611686018427387967),
    ("3minpos", 0, R::Down, true, 2u128, -4611686018427387967),
    (
        "3minpos",
        1,
        R::ToEven,
        false,
        11743562013128004906u128,
        -64,
    ),
    ("3minpos", 1, R::Up, false, 11743562013128004906u128, -64),
    ("3minpos", 1, R::Down, false, 11743562013128004905u128, -64),
    ("3minpos", 2, R::ToEven, false, 1u128, -4611686018427387967),
    ("3minpos", 2, R::Up, false, 1u128, -4611686018427387967),
    ("3minpos", 2, R::Down, false, 0u128, -4611686018427387967),
    (
        "3minpos",
        3,
        R::ToEven,
        false,
        15658082684170673208u128,
        -66,
    ),
    ("3minpos", 3, R::Up, false, 15658082684170673208u128, -66),
    ("3minpos", 3, R::Down, false, 15658082684170673207u128, -66),
    ("3minpos", 4, R::ToEven, false, 0u128, -4611686018427387967),
    ("3minpos", 4, R::Up, false, 1u128, -4611686018427387967),
    ("3minpos", 4, R::Down, false, 0u128, -4611686018427387967),
    ("3minpos", 6, R::ToEven, false, 0u128, -4611686018427387967),
    ("3minpos", 6, R::Up, false, 1u128, -4611686018427387967),
    ("3minpos", 6, R::Down, false, 0u128, -4611686018427387967),
    ("3minpos", -2, R::ToEven, false, 1u128, -4611686018427387967),
    ("3minpos", -2, R::Up, false, 1u128, -4611686018427387967),
    ("3minpos", -2, R::Down, false, 0u128, -4611686018427387967),
    (
        "3minpos",
        -3,
        R::ToEven,
        true,
        15658082684170673208u128,
        -66,
    ),
    ("3minpos", -3, R::Up, true, 15658082684170673207u128, -66),
    ("3minpos", -3, R::Down, true, 15658082684170673208u128, -66),
    ("eighth", 2, R::ToEven, false, 15609187570516068546u128, -69),
    ("eighth", 2, R::Up, false, 15609187570516068546u128, -69),
    ("eighth", 2, R::Down, false, 15609187570516068545u128, -69),
    ("eighth", 3, R::ToEven, false, 15706905033631059065u128, -66),
    ("eighth", 3, R::Up, false, 15706905033631059065u128, -66),
    ("eighth", 3, R::Down, false, 15706905033631059064u128, -66),
    (
        "2^-2^40-1",
        2,
        R::ToEven,
        false,
        15658082684170673208u128,
        -1099511627843,
    ),
    (
        "2^-2^40-1",
        2,
        R::Up,
        false,
        15658082684170673208u128,
        -1099511627843,
    ),
    (
        "2^-2^40-1",
        2,
        R::Down,
        false,
        15658082684170673207u128,
        -1099511627843,
    ),
    (
        "2^-2^40-1",
        3,
        R::ToEven,
        false,
        15658082684170673208u128,
        -66,
    ),
    ("2^-2^40-1", 3, R::Up, false, 15658082684170673208u128, -66),
    (
        "2^-2^40-1",
        3,
        R::Down,
        false,
        15658082684170673207u128,
        -66,
    ),
    (
        "minpos",
        4294967296,
        R::ToEven,
        false,
        0u128,
        -4611686018427387967,
    ),
    (
        "minpos",
        4294967296,
        R::Up,
        false,
        1u128,
        -4611686018427387967,
    ),
    (
        "minpos",
        4294967296,
        R::Down,
        false,
        0u128,
        -4611686018427387967,
    ),
    (
        "minpos",
        4294967298,
        R::ToEven,
        false,
        0u128,
        -4611686018427387967,
    ),
    (
        "minpos",
        4294967298,
        R::Up,
        false,
        1u128,
        -4611686018427387967,
    ),
    (
        "minpos",
        4294967298,
        R::Down,
        false,
        0u128,
        -4611686018427387967,
    ),
];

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

fn timed(zl: &'static str, nu: i64, rm: R) -> Option<ExactNum> {
    let (tx, rx) = mpsc::channel();
    std::thread::spawn(move || {
        let Ok(mut cc) = Consts::new() else {
            return;
        };
        let n = ExactNum::from_u64(nu.unsigned_abs(), 64);
        let n = if nu < 0 { -n } else { n };
        let mp = ExactNum::min_positive(64);
        let z = match zl {
            "minpos" => mp,
            "3minpos" => mp.mul(&ExactNum::from_u8(3, 64), 64, R::ToEven),
            "eighth" => ExactNum::from_u8(1, 64).ldexp(-3, 64, R::ToEven),
            "2^-2^40-1" => ExactNum::from_u8(1, 64).ldexp(-(1i64 << 40) - 1, 64, R::ToEven),
            _ => ExactNum::from_u8(1, 64).ldexp(-(1i64 << 41), 64, R::ToEven),
        };
        let _ = tx.send(z.weber_e(&n, 64, rm, &mut cc));
    });
    test_time::wait_row(&rx, Duration::from_secs(20)).ok()
}

#[test]
fn weber_e_integer_order_at_tiny_z_finishes_and_matches_mpmath() {
    let mut bad = Vec::new();
    for (zl, nu, rm, wn, wm, we) in ROWS {
        let Some(got) = timed(zl, nu, rm) else {
            bad.push(format!("z={zl} nu={nu} {rm:?}: no result within 20 s"));
            continue;
        };
        let ok = if wm == 0 {
            got.is_zero() && !got.is_nan() && got.is_negative() == wn
        } else {
            !got.is_nan() && got.compare(&mk(wn, wm, we)) == Some(0)
        };
        if !ok {
            bad.push(format!(
                "z={zl} nu={nu} {rm:?}: got {got:?} want {wn} {wm} 2^{we}"
            ));
        }
    }
    assert!(bad.is_empty(), "{} wrong:\n{}", bad.len(), bad.join("\n"));
}
