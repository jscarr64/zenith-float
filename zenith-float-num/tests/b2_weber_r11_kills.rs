//! Weber E at tiny z: kill rows for two tiny_wp_cap mutants (Rusty round 11, probe11, pinned at 8d80948e).
//! Inputs and expected values are in b2_weber_r11_kills.txt (hex mantissas):
//! - line 1: F, nu = F 2^-1000 = 2^20000 + f with f a 1000-bit fraction; nu and z = 2^-1099511627786 stored at
//!   21120 bits; weber_e at p = 64. Expected (mpmath 1.3.0, (1 - cos(pi f))/(pi nu) at 1400 and 2000 bits, the
//!   z term is below 2^-(2^40)): ToEven and Down 0xa2f9836e4e441529 2^-20065, Up 0xa2f9836e4e44152a 2^-20065.
//!   The original takes 476 ms (Rusty, release); with the cap budget taken from p instead of base (BFP) the
//!   ToEven row runs past 120 s. Limit 40 s in release builds.
//! - line 2: q, z = q 2^-1099511628076 stored at 256 bits, nu = 2 (256 bits), weber_e at p = 20000. Lines 3-5:
//!   the expected 20000-bit mantissas for ToEven, Up, Down, scale 2^-1099511647909 (mpmath 1.3.0, 2z/(3 pi) at
//!   20256 and 20768 bits; the z^2 term is below 2^-(2^41)). The original certifies at wp = 40320 in about 4 ms;
//!   with base taken without p (MC6) the cap is 16553 < 20160 and it takes 300-370 ms (Rusty). Limit: the best
//!   of 3 runs under 100 ms, in release builds only (debug builds check the values alone).
use std::sync::mpsc;
use std::time::{Duration, Instant};
use zenith_float_num::{Consts, ExactNum, RoundingMode as R};

const DATA: &str = include_str!("b2_weber_r11_kills.txt");

fn line(i: usize) -> &'static str {
    DATA.lines().nth(i).unwrap_or("")
}

/// The integer with hex digits h, times 2^e, at w bits (exact when w covers the digits).
fn from_hex(h: &str, e: i64, w: usize) -> ExactNum {
    let mut acc = ExactNum::from_u8(0, w);
    for c in h.as_bytes().chunks(15) {
        let d = u64::from_str_radix(std::str::from_utf8(c).unwrap_or("x"), 16).unwrap_or(u64::MAX);
        let sh = i64::try_from(4 * c.len()).unwrap_or(0);
        acc = acc
            .ldexp(sh, w, R::ToEven)
            .add(&ExactNum::from_u64(d, 64), w, R::ToEven);
    }
    acc.ldexp(e, w, R::ToEven)
}

#[test]
fn weber_tiny_z_long_fraction_nu_at_p64_bfp_kill() {
    let secs = if cfg!(debug_assertions) { 900 } else { 40 };
    let mut bad = Vec::new();
    for (rm, m) in [
        (R::ToEven, 0xa2f9_836e_4e44_1529u64),
        (R::Up, 0xa2f9_836e_4e44_152a),
        (R::Down, 0xa2f9_836e_4e44_1529),
    ] {
        let (tx, rx) = mpsc::channel();
        std::thread::spawn(move || {
            let Ok(mut cc) = Consts::new() else { return };
            let nu = from_hex(line(0), -1000, 21120);
            let z = ExactNum::from_u8(1, 21120).ldexp(-1_099_511_627_786, 21120, R::ToEven);
            let t = Instant::now();
            let v = z.weber_e(&nu, 64, rm, &mut cc);
            let _ = tx.send((v, t.elapsed()));
        });
        let want = ExactNum::from_u64(m, 64).ldexp(-20065, 64, R::ToEven);
        match rx.recv_timeout(Duration::from_secs(secs)) {
            Ok((v, _)) if v.compare(&want) == Some(0) => {}
            Ok((v, dt)) => bad.push(format!(
                "{rm:?}: got {} in {dt:?}",
                format!("{v:?}").chars().take(80).collect::<String>()
            )),
            Err(_) => bad.push(format!("{rm:?}: over {secs} s")),
        }
    }
    assert!(bad.is_empty(), "{} wrong: {bad:?}", bad.len());
}

#[test]
fn weber_tiny_z_even_order_at_p20000_mc6_kill() {
    let Ok(mut cc) = Consts::new() else { return };
    let z = from_hex(line(1), -1_099_511_628_076, 256);
    let nu = ExactNum::from_u8(2, 256);
    let mut bad = Vec::new();
    for (i, rm) in [R::ToEven, R::Up, R::Down].into_iter().enumerate() {
        let want = from_hex(line(2 + i), -1_099_511_647_909, 20032);
        let mut best = Duration::MAX;
        for _ in 0..3 {
            let t = Instant::now();
            let v = z.weber_e(&nu, 20000, rm, &mut cc);
            best = best.min(t.elapsed());
            if v.compare(&want) != Some(0) {
                bad.push(format!("{rm:?}: wrong value"));
            }
        }
        if !cfg!(debug_assertions) && best >= Duration::from_millis(100) {
            bad.push(format!("{rm:?}: best of 3 took {best:?}"));
        }
    }
    assert!(bad.is_empty(), "{} wrong: {bad:?}", bad.len());
}
