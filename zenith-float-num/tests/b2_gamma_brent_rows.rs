//! Gamma and ln Gamma at short dyadic x = A/2^s across the switch to the incomplete-gamma (Brent) series at
//! p >= 8192 (p = 64, 4096, 8191, 8192, 16384, 65536). The x set covers both shape guards: s = 32 (Brent) and
//! s = 33 (Stirling); floor(x) = p/8 - 1 for x = 1023.5 (Brent at p = 8192) and floor(x) = p/8 for x = 1024 and
//! 1025 (Stirling at 8192, Brent at 16384); x = 1 and 3 (exact integers, s = 0). Every rounding mode but ToOdd
//! (nearest with ties to odd: the same as ToEven off ties, and these values are never ties); 65536 rows in ToEven
//! and Up only. Expected values: mpmath 1.3.0 gamma / loggamma at 3p + 256 and 3p + 768 bits, both rounding the
//! same (ww/gamma-brent-gold.py); the 65536 rows at p + 256 and p + 768 bits (mpmath 1.3.0, gmpy backend,
//! ww/gamma-brent-gold3.py).
use zenith_float_num::{Consts, ExactNum, RoundingMode as R};

const GOLD: &str = include_str!("b2_gamma_brent_rows.txt");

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

/// One quarter of the gold rows (row index mod 4; the p = 65536 and 16384 rows spread evenly,
/// 3 and 28-29 per part). Sequential in one test this was 325 s of the debug gate (logs4,
/// ee9c19d0) on one test thread; split, the gate's RUST_TEST_THREADS=4 run the parts in parallel.
/// Every row still runs in debug and release.
fn gamma_and_ln_gamma_round_correctly_across_the_brent_switch(part: usize) {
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
        assert_eq!(f.len(), 8, "bad gold line {line}");
        let p: usize = f[1].parse().unwrap_or(0);
        let a: u64 = f[2].parse().unwrap_or(0);
        let s: i64 = f[3].parse().unwrap_or(-1);
        let e: i64 = f[7].parse().unwrap_or(0);
        let rm = mode(f[4]);
        assert!(
            p > 0 && a > 0 && s >= 0 && rm.is_some(),
            "bad gold line {line}"
        );
        let Some(rm) = rm else { continue };
        let x = ExactNum::from_u64(a, 64).ldexp(-s, 64, R::ToEven);
        let mag = from_hex(f[6], e);
        let want = if f[5] == "1" { -mag } else { mag };
        let got = if f[0] == "G" { x.gamma(p, rm, &mut cc) } else { x.ln_gamma(p, rm, &mut cc) };
        if got.is_nan() || got.compare(&want) != Some(0) {
            bad.push(format!("{} p={p} x={a}/2^{s} {rm:?}", f[0]));
        }
        n_rows += 1;
    }
    assert_eq!(
        n_rows,
        [147, 147, 147, 146][part],
        "part {part} ran {n_rows} gold rows of 587"
    );
    assert!(
        bad.is_empty(),
        "{} wrong: {:?}",
        bad.len(),
        &bad[..bad.len().min(12)]
    );
}

#[test]
fn gamma_and_ln_gamma_round_correctly_across_the_brent_switch_0() {
    gamma_and_ln_gamma_round_correctly_across_the_brent_switch(0);
}

#[test]
fn gamma_and_ln_gamma_round_correctly_across_the_brent_switch_1() {
    gamma_and_ln_gamma_round_correctly_across_the_brent_switch(1);
}

#[test]
fn gamma_and_ln_gamma_round_correctly_across_the_brent_switch_2() {
    gamma_and_ln_gamma_round_correctly_across_the_brent_switch(2);
}

#[test]
fn gamma_and_ln_gamma_round_correctly_across_the_brent_switch_3() {
    gamma_and_ln_gamma_round_correctly_across_the_brent_switch(3);
}
