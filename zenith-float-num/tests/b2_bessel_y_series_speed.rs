//! Integer-order bessel_y just below the Hankel switch |x| >= 0.35 (p + 112) runs the convergent Y_0 / Y_1
//! series. Each term rebuilt the harmonic number H_k from scratch (k divisions), so a series of K terms cost
//! O(K^2) divisions at the working width: 5.022 s at p = 4096 (x = 1471, 3670 terms at 6446 bits) and
//! 258.458 s at p = 16384 (x = 5772, 14385 terms at 25186 bits). The running sum H_k = H_{k-1} + 1/k makes
//! the same roundings in the same order, so every value is unchanged: 0.301 s and 7.957 s (release, Pop).
//! What was left was per-term full-width factorial products and quotients, and J_0 / J_1 from a separate
//! correctly rounded bessel_j at a second cancellation guard. Now one recurrence with word divisions gives
//! the Y sum and the J sum: 0.040 s, 0.342 s, and 3.836 s at p = 65536, x = 22975 (783bbd01: 259.974 s).
//! Gold: mpmath 1.3.0 bessely at p + 256 and p + 512 bits, both rounding the same (ww/bysp-gold.py),
//! p = 64 at x in {60, 61, 62} and p = 4096 at x in {1471, 1472}: one x on each
//! side of the switch; orders 0, 1, 2; ToEven, Up, Down. p = 16384 at x = 5772 (just below the switch), orders
//! 0 and 1, ToEven, Up, Down (mpmath took 273.5 s and 2716.2 s for them, ww/bysp-gold-16384.txt).
use std::time::{Duration, Instant};
use zenith_float_num::{Consts, ExactNum, RoundingMode as R};
use zenith_float_testkit::test_time;

const GOLD: &str = include_str!("b2_bessel_y_series_speed.txt");

fn mode(s: &str) -> Option<R> {
    match s {
        "ToEven" => Some(R::ToEven),
        "Up" => Some(R::Up),
        "Down" => Some(R::Down),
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

#[test]
fn integer_bessel_y_on_both_sides_of_the_hankel_switch_matches_mpmath() {
    let mut cc = Consts::new().unwrap_or_else(|_| std::process::abort());
    let mut bad = Vec::new();
    let mut n_rows = 0usize;
    for line in GOLD.lines() {
        let f: Vec<&str> = line.split_whitespace().collect();
        assert_eq!(f.len(), 7, "bad gold line {line}");
        let p: usize = f[0].parse().unwrap_or(0);
        let z: u64 = f[1].parse().unwrap_or(0);
        let n: u64 = f[2].parse().unwrap_or(99);
        let rm = mode(f[3]);
        let e: i64 = f[6].parse().unwrap_or(0);
        assert!(
            p > 0 && z > 0 && n < 3 && rm.is_some(),
            "bad gold line {line}"
        );
        let Some(rm) = rm else { continue };
        let mag = from_hex(f[5], e);
        let want = if f[4] == "1" { -mag } else { mag };
        let got = ExactNum::from_u64(z, 64).bessel_y(&ExactNum::from_u64(n, 64), p, rm, &mut cc);
        if got.is_nan() || got.compare(&want) != Some(0) || got.is_negative() != want.is_negative()
        {
            bad.push(format!("p={p} z={z} n={n} {rm:?}"));
        }
        n_rows += 1;
    }
    assert!(n_rows >= 51, "only {n_rows} gold rows");
    assert!(
        bad.is_empty(),
        "{} wrong: {:?}",
        bad.len(),
        &bad[..bad.len().min(8)]
    );
}

#[test]
fn integer_bessel_y_just_below_the_switch_is_fast() {
    let mut cc = Consts::new().unwrap_or_else(|_| std::process::abort());
    let mut slow = Vec::new();
    for (p, z, n, limit_ms) in [
        (4096usize, 1471u64, 0u64, 250u64),
        (4096, 1471, 1, 250),
        (4096, 1471, 2, 250),
        (16384, 5772, 1, 3_000),
        (65536, 22975, 1, 30_000),
    ] {
        let t0 = Instant::now();
        let y =
            ExactNum::from_u64(z, 64).bessel_y(&ExactNum::from_u64(n, 64), p, R::ToEven, &mut cc);
        let dt = t0.elapsed();
        assert!(!y.is_nan(), "p={p} z={z} n={n}: {y:?}");
        if !test_time::within(dt, Duration::from_millis(limit_ms)) {
            slow.push(format!(
                "p={p} z={z} n={n}: {:.3} s > {limit_ms} ms",
                dt.as_secs_f64()
            ));
        }
    }
    assert!(slow.is_empty(), "{slow:?}");
}
