//! weber_e(z_tie, 4) at p = 64 (Rusty round 5): z_tie = N 2^E, N the 4504-bit integer in z_tie_n.hex,
//! E = -2^62 - 4500, chosen so c z (c = 2/(15 pi), the leading 11.10 term of E_4) lies within 2^-4445 minpos of
//! 2^62 minpos, above it (mpmath 1.3.0 at 14000 bits, ww/ztie-side.py). Up and Down ran past 60 s: weber_tiny_int
//! gave up after 6 doublings (wp 4096) and the Maclaurin fallback looped with z^2 = 0. Want: ToEven and Down give
//! 2^62 minpos, Up gives (2^62 + 1) minpos, each within 20 s.
use std::sync::mpsc;
use std::time::Duration;
use zenith_float_num::{Consts, ExactNum, RoundingMode as R};
use zenith_float_testkit::test_time;

const N_HEX: &str = include_str!("z_tie_n.hex");
const E: i64 = -(1i64 << 62) - 4500;

fn z_tie() -> ExactNum {
    let mut acc = ExactNum::from_u8(0, 8192);
    let sixteen = ExactNum::from_u8(16, 64);
    for c in N_HEX.trim().chars() {
        let d = ExactNum::from_u32(c.to_digit(16).unwrap_or(0), 64);
        acc = acc.mul(&sixteen, 8192, R::ToEven).add(&d, 8192, R::ToEven);
    }
    acc.ldexp(E, 8192, R::ToEven)
}

fn run(rm: R) -> Option<ExactNum> {
    let (tx, rx) = mpsc::channel();
    std::thread::spawn(move || {
        let Ok(mut cc) = Consts::new() else { return };
        let _ = tx.send(z_tie().weber_e(&ExactNum::from_u8(4, 64), 64, rm, &mut cc));
    });
    test_time::wait_row(&rx, Duration::from_secs(20)).ok()
}

#[test]
fn weber_e_4_at_the_near_tie_rounds_in_every_mode_without_hanging() {
    let minpos = ExactNum::min_positive(64);
    let lo = ExactNum::from_u64(1 << 62, 64).mul(&minpos, 64, R::ToEven);
    let hi = ExactNum::from_u64((1 << 62) + 1, 64).mul(&minpos, 64, R::ToEven);
    assert_eq!(N_HEX.trim().len(), 1126);
    let mut bad = Vec::new();
    for (rm, want) in [
        (R::ToEven, &lo),
        (R::Down, &lo),
        (R::Up, &hi),
        (R::ToZero, &lo),
        (R::FromZero, &hi),
    ] {
        match run(rm) {
            Some(v) if v.compare(want) == Some(0) => {}
            other => bad.push(format!("{rm:?}: {other:?}")),
        }
    }
    assert!(bad.is_empty(), "{bad:?}");
}
