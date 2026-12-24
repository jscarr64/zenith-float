//! weber_e(min_positive(64), nu = 2^E + 1/2) (Rusty round 9 items B and C): nu is the integer 2^(E+1) + 1 built at
//! W bits, then halved. E_nu(0+) = (1 - cos(nu pi))/(nu pi) = 1/(nu pi), and the z terms are far below 2^-p. The
//! tiny-z certifier must round pi nu, which needs about 2 exp(nu) + p bits; the Ziv cap was base + budget(base) =
//! 3 base with base = max(p, sigbits), so at p = sigbits(nu) = 8192 it ran out and returned NaN (about 82 ms).
//! The cap is now at least 2 exp(nu) + p + 128. The other rows kill the three cap-limit mutants (no last pass,
//! budget from p, base without p). Expected values: 1/(nu pi) in mpmath 1.3.0 at E + p + 256 and + 512 bits, both
//! rounding the same; the closed form checked against mpmath webere at E = 3, 10, 40 (ww/weber-r9-gold.py).
use std::sync::mpsc;
use std::time::Duration;
use zenith_float_num::{Consts, ExactNum, RoundingMode as R};
use zenith_float_testkit::test_time;

const GOLD: &str = include_str!("b2_weber_r9_cap.txt");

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
fn weber_e_at_min_positive_with_huge_half_integer_nu_is_one_over_nu_pi() {
    let mut bad = Vec::new();
    for line in GOLD.lines() {
        let f: Vec<String> = line.split_whitespace().map(str::to_string).collect();
        assert_eq!(f.len(), 7, "bad gold line {line}");
        let ee: i64 = f[0].parse().unwrap_or(0);
        let wd: usize = f[1].parse().unwrap_or(0);
        let p: usize = f[2].parse().unwrap_or(0);
        let e: i64 = f[6].parse().unwrap_or(0);
        let rm = match f[3].as_str() {
            "ToEven" => R::ToEven,
            "Up" => R::Up,
            _ => R::Down,
        };
        let want = from_hex(&f[5], e);
        let (tx, rx) = mpsc::channel();
        std::thread::spawn(move || {
            let Ok(mut cc) = Consts::new() else { return };
            let nu = ExactNum::from_u8(1, wd)
                .ldexp(ee + 1, wd, R::ToEven)
                .add(&ExactNum::from_u8(1, wd), wd, R::ToEven)
                .ldexp(-1, wd, R::ToEven);
            let z = ExactNum::min_positive(64);
            let _ = tx.send(z.weber_e(&nu, p, rm, &mut cc));
        });
        match test_time::wait_row(&rx, Duration::from_secs(30)) {
            Ok(got) => {
                if got.is_nan() || got.compare(&want) != Some(0) {
                    bad.push(format!("E={ee} W={wd} p={p} {rm:?}: got {got:?}"));
                }
            }
            Err(_) => bad.push(format!("E={ee} W={wd} p={p} {rm:?}: over 30 s")),
        }
    }
    assert!(bad.is_empty(), "{} wrong: {bad:?}", bad.len());
}
