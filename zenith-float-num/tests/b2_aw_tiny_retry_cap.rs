//! Tiny-z Anger/Weber certifiers ran out of Ziv retries on wide inputs and the fallback returned NaN (Rusty
//! round 8, MB2 rows). Their cap came from p alone (p + 16384 at p = 64). A near-tie of c z needs about as many
//! bits as z carries, and pi nu needs exp(nu) more. Row A: weber_e(N 2^-4611686018427404838, 4), with N the
//! 17001-bit integer in b2_aw_tiny_retry_cap_n.hex, built exactly at 17408 bits. Gold: 2 z/(15 pi), the leading
//! term (z^3 is far below), from mpmath 1.3.0 at 40000 and 60000 bits, both agreeing (ww/r8-gold2.py). Row B:
//! weber_e(minpos, 2^9000 + 1/2) stored at 9216 bits; gold 2 sin^2(pi nu/2)/(pi nu) at 12000 and 20000 bits.
use std::time::Instant;
use zenith_float_num::{Consts, ExactNum, RoundingMode as R};

const N_HEX: &str = include_str!("b2_aw_tiny_retry_cap_n.hex");
const E: i64 = -4_611_686_018_427_404_838;

fn mk(man: u64, ex: i64) -> ExactNum {
    ExactNum::from_u64(man, 64).ldexp(ex, 64, R::ToEven)
}

fn row_a_z() -> ExactNum {
    let mut acc = ExactNum::from_u8(0, 17408);
    let sixteen = ExactNum::from_u8(16, 64);
    for c in N_HEX.trim().chars() {
        let d = ExactNum::from_u32(c.to_digit(16).unwrap_or(99), 64);
        acc = acc
            .mul(&sixteen, 17408, R::ToEven)
            .add(&d, 17408, R::ToEven);
    }
    acc.ldexp(E, 17408, R::ToEven)
}

#[test]
fn weber_e_4_at_a_17001_bit_tiny_z_is_correctly_rounded() {
    let mut cc = Consts::new().unwrap_or_else(|_| std::process::abort());
    assert_eq!(N_HEX.trim().len(), 4251);
    let z = row_a_z();
    let nu = ExactNum::from_u8(4, 64);
    let e = -4_611_686_018_427_387_841i64 - 64;
    let t0 = Instant::now();
    let mut bad = Vec::new();
    for (rm, m) in [(R::Down, 1u64 << 63), (R::Up, (1u64 << 63) + 1), (R::ToEven, 1u64 << 63)] {
        let got = z.weber_e(&nu, 64, rm, &mut cc);
        let want = mk(m, e);
        if got.is_nan() || got.compare(&want) != Some(0) {
            bad.push(format!("{rm:?}: got {got:?} want m={m}"));
        }
    }
    let dt = t0.elapsed().as_secs_f64();
    assert!(bad.is_empty(), "{bad:?}");
    assert!(dt < 60.0, "took {dt:.2} s");
}

#[test]
fn weber_e_at_minpos_with_a_9002_bit_order_is_correctly_rounded() {
    let mut cc = Consts::new().unwrap_or_else(|_| std::process::abort());
    let half = ExactNum::from_u8(1, 64).ldexp(-1, 64, R::ToEven);
    let nu = ExactNum::from_u8(1, 9216)
        .ldexp(9000, 9216, R::ToEven)
        .add(&half, 9216, R::ToEven);
    let z = ExactNum::min_positive(64);
    let t0 = Instant::now();
    let mut bad = Vec::new();
    for (rm, m) in [
        (R::ToEven, 11_743_562_013_128_004_906u64),
        (R::Up, 11_743_562_013_128_004_906),
        (R::Down, 11_743_562_013_128_004_905),
    ] {
        let got = z.weber_e(&nu, 64, rm, &mut cc);
        let want = mk(m, -9001 - 64);
        if got.is_nan() || got.compare(&want) != Some(0) {
            bad.push(format!("{rm:?}: got {got:?} want m={m}"));
        }
    }
    let dt = t0.elapsed().as_secs_f64();
    assert!(bad.is_empty(), "{bad:?}");
    assert!(dt < 60.0, "took {dt:.2} s");
}
