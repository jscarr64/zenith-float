//! Kill rows for the 7c78a105 bessel_y Ziv loops (cargo-mutants on the 6905a9cb..7c78a105 diff).
//!
//! - Working width: x = a zero of Y_n rounded to 40 bits, so Y_n(x) is about 2^-40 of its terms and the first
//!   pass already claims bits = p_wrk - loss > p + 1. Shrinking the series width p_x (bessel_y) or the Hankel
//!   width (bessel_y_int_via_hankel01) by two words while the claim stays p_wrk leaves fewer good bits than p.
//!   First zero (series path) and the first zero above the Hankel switch 0.35 (p + 112); p = 64, 256.
//! - Sign of Y_n for odd n < 0 (Y_-n = (-1)^n Y_n) on both paths: n = -1, -3 at those zeros and at x = 3/4, 200.5.
//! - Recurrence from Hankel Y_0, Y_1 (integer n with n^2 >= 2x past the Hankel switch): n = 12, -12, 13, -13 at
//!   x = 70 (p = 64) and 16, -16, 17, -17 at x = 130 (p = 256). Series sign for even n < 0: n = -2, -4 at 3/4, 5/2.
//! - Time: Y_0(3/4) at p = 32768 (174 ms on Pop) and Y_-55(1500) at p = 4096 (35 ms, the Hankel-recurrence path);
//!   a multiplied working width runs far past the 2 s limit.
//!
//! Every rounding mode but ToOdd (nearest, ties to odd: the same as ToEven off ties; these are never ties).
//! Expected values: mpmath 1.3.0 bessely at 3p + 256 and 3p + 768 bits, both rounding the same
//! (ww/yz-kill-gold.py, ww/yz-kill-gold2.py).
use std::time::{Duration, Instant};
use zenith_float_num::{Consts, ExactNum, RoundingMode as R};
use zenith_float_testkit::test_time;

const GOLD: &str = include_str!("b2_bessel_y_kill_rows.txt");

fn mode(s: &str) -> Option<R> {
    match s {
        "ToEven" => Some(R::ToEven),
        "Up" => Some(R::Up),
        "Down" => Some(R::Down),
        "ToZero" => Some(R::ToZero),
        "FromZero" => Some(R::FromZero),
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

fn order(n: i64) -> ExactNum {
    let m = ExactNum::from_u64(n.unsigned_abs(), 64);
    if n < 0 {
        -m
    } else {
        m
    }
}

#[test]
fn bessel_y_near_zeros_and_negative_odd_orders_round_correctly() {
    let mut cc = Consts::new().unwrap_or_else(|_| std::process::abort());
    let mut bad = Vec::new();
    let mut n_rows = 0usize;
    for line in GOLD.lines() {
        let f: Vec<&str> = line.split_whitespace().collect();
        assert_eq!(f.len(), 9, "bad gold line {line}");
        let p: usize = f[1].parse().unwrap_or(0);
        let nn: i64 = f[2].parse().unwrap_or(i64::MIN);
        let xe: i64 = f[4].parse().unwrap_or(0);
        let e: i64 = f[8].parse().unwrap_or(0);
        let rm = mode(f[5]);
        assert!(
            p > 0 && nn != i64::MIN && rm.is_some(),
            "bad gold line {line}"
        );
        let Some(rm) = rm else { continue };
        let x = from_hex(f[3], xe);
        let mag = from_hex(f[7], e);
        let want = if f[6] == "1" { -mag } else { mag };
        let got = x.bessel_y(&order(nn), p, rm, &mut cc);
        if got.is_nan() || got.compare(&want) != Some(0) {
            bad.push(format!("p={p} n={nn} x={}e{xe} {rm:?}", f[3]));
        }
        n_rows += 1;
    }
    assert!(n_rows >= 220, "only {n_rows} gold rows");
    assert!(
        bad.is_empty(),
        "{} wrong: {:?}",
        bad.len(),
        &bad[..bad.len().min(12)]
    );
}

#[test]
fn bessel_y_series_and_hankel_recurrence_stay_fast() {
    let mut cc = Consts::new().unwrap_or_else(|_| std::process::abort());
    let three_q = ExactNum::from_u64(3, 64).ldexp(-2, 64, R::ToEven);
    let x_h = ExactNum::from_u64(1500, 64);
    let t0 = Instant::now();
    let a = three_q.bessel_y(&order(0), 32768, R::ToEven, &mut cc);
    let da = t0.elapsed();
    let t1 = Instant::now();
    let b = x_h.bessel_y(&order(-55), 4096, R::ToEven, &mut cc);
    let db = t1.elapsed();
    eprintln!("Y0(3/4) {da:?}, Y-55(1500) {db:?}");
    assert!(!a.is_nan() && !b.is_nan(), "NaN result");
    assert!(
        test_time::within(da, Duration::from_secs(2)),
        "series took {da:?}"
    );
    assert!(
        test_time::within(db, Duration::from_secs(2)),
        "Hankel took {db:?}"
    );
}
