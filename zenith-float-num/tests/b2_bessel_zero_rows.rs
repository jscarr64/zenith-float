//! Bessel Y and J at the p-bit roundings of their zeros (Rusty round 9 item A). Near a zero the pieces of each
//! formula cancel: Y_0 = (2/pi)((gamma + ln(x/2)) J_0 + sum), Y_1 = a - b - c, the non-integer (J_nu cos - J_-nu)/sin,
//! the forward recurrence, and the Hankel P cos -/+ Q sin. The Ziv loops claimed the pieces' relative accuracy
//! for the result, so at p = 256 and 4096 Y_0 and Y_1 rounded wrongly (errors 2^-165, 2^-163.2, 2^-176.7). Rows:
//! x = the p-bit rounding of mpmath besselyzero / besseljzero (first zero; and the first zero above the Hankel
//! switch 0.35 (p + 112)), p = 64, 256, 4096; orders 0, 1, 2, 1/4, 7/2, 20; every rounding mode. Expected values:
//! mpmath 1.3.0 at 3p + 256 and 3p + 768 bits, both rounding the same (ww/zero-gold.py); ToOdd (nearest, ties
//! to odd) equals ToEven at these values, which are never ties.
use zenith_float_num::{Consts, ExactNum, RoundingMode as R};

const GOLD: &str = include_str!("b2_bessel_zero_rows.txt");

fn mode(s: &str) -> Option<R> {
    match s {
        "ToEven" => Some(R::ToEven),
        "Up" => Some(R::Up),
        "Down" => Some(R::Down),
        "ToZero" => Some(R::ToZero),
        "FromZero" => Some(R::FromZero),
        "ToOdd" => Some(R::ToOdd),
        _ => None,
    }
}

fn from_hex(h: &str, e: i64) -> ExactNum {
    let w = 4 * h.len() + 64;
    let mut acc = ExactNum::from_u8(0, w);
    let sixteen = ExactNum::from_u8(16, 64);
    for c in h.chars() {
        let d = ExactNum::from_u32(c.to_digit(16).unwrap_or(99), 64);
        acc = acc.mul(&sixteen, w, R::ToEven).add(&d, w, R::ToEven);
    }
    acc.ldexp(e, w, R::ToEven)
}

/// One quarter of the gold rows (row index mod 4; the p = 4096 rows spread 9 per part).
/// Sequential in one test this was 136 s of the debug gate (logs4, ee9c19d0) on one test thread;
/// split, the gate's RUST_TEST_THREADS=4 run the parts in parallel. Every row still runs.
fn bessel_y_and_j_at_their_zeros_round_correctly_in_every_mode(part: usize) {
    let mut cc = Consts::new().unwrap_or_else(|_| std::process::abort());
    let mut bad = Vec::new();
    let mut n_rows = 0usize;
    for line in GOLD
        .lines()
        .enumerate()
        .filter(|(i, _)| i % 4 == part)
        .map(|(_, line)| line)
    {
        let f: Vec<&str> = line.split_whitespace().collect();
        assert_eq!(f.len(), 10, "bad gold line {line}");
        let p: usize = f[1].parse().unwrap_or(0);
        let nn: u64 = f[2].parse().unwrap_or(0);
        let nd: u64 = f[3].parse().unwrap_or(0);
        let xe: i64 = f[5].parse().unwrap_or(0);
        let e: i64 = f[9].parse().unwrap_or(0);
        let rm = mode(f[6]);
        assert!(p > 0 && nd > 0 && rm.is_some(), "bad gold line {line}");
        let Some(rm) = rm else { continue };
        let x = from_hex(f[4], xe);
        let nu = ExactNum::from_u64(nn, 64).div(&ExactNum::from_u64(nd, 64), 64, R::ToEven);
        let mag = from_hex(f[8], e);
        let want = if f[7] == "1" { -mag } else { mag };
        let got = if f[0] == "Y" {
            x.bessel_y(&nu, p, rm, &mut cc)
        } else {
            x.bessel_j_nu(&nu, p, rm, &mut cc)
        };
        if got.is_nan() || got.compare(&want) != Some(0) {
            bad.push(format!("{} p={p} nu={nn}/{nd} {rm:?}", f[0]));
        }
        n_rows += 1;
    }
    assert_eq!(
        n_rows,
        [29, 29, 28, 28][part],
        "part {part} ran {n_rows} gold rows of 114"
    );
    assert!(
        bad.is_empty(),
        "{} wrong: {:?}",
        bad.len(),
        &bad[..bad.len().min(12)]
    );
}

#[test]
fn bessel_y_and_j_at_their_zeros_round_correctly_in_every_mode_0() {
    bessel_y_and_j_at_their_zeros_round_correctly_in_every_mode(0);
}

#[test]
fn bessel_y_and_j_at_their_zeros_round_correctly_in_every_mode_1() {
    bessel_y_and_j_at_their_zeros_round_correctly_in_every_mode(1);
}

#[test]
fn bessel_y_and_j_at_their_zeros_round_correctly_in_every_mode_2() {
    bessel_y_and_j_at_their_zeros_round_correctly_in_every_mode(2);
}

#[test]
fn bessel_y_and_j_at_their_zeros_round_correctly_in_every_mode_3() {
    bessel_y_and_j_at_their_zeros_round_correctly_in_every_mode(3);
}
