//! The convergent J/Y series cap is max(2^15, p) guard bits (guard = floor(3 x / 2) + 16). At 181e3d26 the cap was a flat
//! 2^15 and refused integer Y_1(22975) at p = 65536 (guard 34478; tests/b2_bessel_y_series_speed.rs, CI arm-tests run
//! 49307949822), which main computes. Edge at p = 65536: x = 43680 has guard 65536 exactly and x = 43681 has 65537. With
//! nu = 151333/2 both are past the Hankel gate (ceil(nu^2/(2x)) = 65539 and 65537 > 65536), so the series decides: a
//! value at 43680 (J, about 13 s in release on Pop; Y takes about 58 s there and is left to the refusal side), a
//! refusal (MemoryAllocation) at 43681 for J and Y, both signs of nu. The p = 64 side of the cap (x = 21835 / 21836)
//! is in tests/b2_bessel_jy_hankel_gate_widen.rs.
//! Gold: the power series at 150000 and 180000 bits, both rounding the same to 65536 bits (ww/cap-gold.py; mpmath
//! besselj at 300 bits agrees in the top 64 bits).
use std::sync::mpsc;
use std::time::Duration;
use zenith_float_num::{Consts, Error, ExactNum, RoundingMode as R};
use zenith_float_testkit::test_time;

const GOLD: &str = include_str!("b2_bessel_series_cap_p.txt");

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

/// J (j) or Y of order +-two_nu / 2 at x, in a thread; None past the row's limit.
fn f(j: bool, x: u64, two_nu: u64, neg: bool, p: usize, rm: R, secs: u64) -> Option<ExactNum> {
    let (tx, rx) = mpsc::channel();
    std::thread::spawn(move || {
        let Ok(mut cc) = Consts::new() else { return };
        let nu = ExactNum::from_u64(two_nu, 64).ldexp(-1, 64, R::ToEven);
        let nu = if neg { -nu } else { nu };
        let x = ExactNum::from_u64(x, 64);
        let _ = tx.send(if j {
            x.bessel_j_nu(&nu, p, rm, &mut cc)
        } else {
            x.bessel_y(&nu, p, rm, &mut cc)
        });
    });
    test_time::wait_row(&rx, Duration::from_secs(secs)).ok()
}

#[test]
fn series_cap_edge_at_p_65536() {
    let mut bad = Vec::new();
    let mut rows = 0;
    for line in GOLD.lines() {
        let t: Vec<&str> = line.split_whitespace().collect();
        assert_eq!(t.len(), 9, "bad gold line {line}");
        let (p, x, two_nu, den) = (
            t[0].parse().unwrap_or(0),
            t[1].parse().unwrap_or(0),
            t[3].parse().unwrap_or(0),
            t[4],
        );
        let rm = match t[5] {
            "ToEven" => R::ToEven,
            "Up" => R::Up,
            _ => R::Down,
        };
        assert!(
            p == 65536 && x == 43680 && two_nu == 151_333 && den == "2" && t[2] == "j",
            "bad gold line {line}"
        );
        // Hang bound, not a speed claim: about 13 s per row in release on Pop.
        if rm != R::ToEven {
            continue;
        }
        let mag = from_hex(t[7], t[8].parse().unwrap_or(0));
        let want = if t[6] == "1" { -mag } else { mag };
        rows += 1;
        match f(true, x, two_nu, false, p, rm, 600) {
            Some(v) if v.compare(&want) == Some(0) => {}
            Some(v) => bad.push(format!(
                "{rm:?}: got {}",
                format!("{v:?}").chars().take(100).collect::<String>()
            )),
            None => bad.push(format!("{rm:?}: over 600 s")),
        }
    }
    assert_eq!(rows, 1, "gold rows");
    let mut refused = 0;
    for j in [true, false] {
        for neg in [false, true] {
            match f(j, 43_681, 151_333, neg, 65536, R::ToEven, 60) {
                Some(v) if v.is_nan() && v.err() == Some(Error::MemoryAllocation) => refused += 1,
                Some(v) => bad.push(format!(
                    "x=43681 j={j} neg={neg}: got {}",
                    format!("{v:?}").chars().take(100).collect::<String>()
                )),
                None => bad.push(format!("x=43681 j={j} neg={neg}: over 60 s")),
            }
        }
    }
    assert_eq!(refused, 4, "{bad:?}");
    assert!(bad.is_empty(), "{} wrong: {bad:?}", bad.len());
}

/// Rusty r12 bug 3: at f4018061 Y of order 153349/2 at x = 44739232 (series guard 67108864 = 2^26, the old cap) ran past
/// 30 s at p = 64 and J had no cap at all. Now ceil(nu^2/(2x)) = 66 is inside the widened Hankel gate (8192 at p = 64),
/// so both give values at once (gold: mpmath besselj/bessely at 400 and 600 bits, same rounding; ww/b3-gold.py), and
/// orders past the gate there (nu = 10^6 and 10^6 + 1/2, r_up 11176) refuse at once at the series cap, J and Y, both
/// signs. Release on Pop: about 1 ms per value row, 0 ms per refusal (ww/cl-b3.out).
#[test]
fn rusty_r12_bug3_rows() {
    let m = |neg: bool, mant: u64| {
        let v = ExactNum::from_u64(mant, 64).ldexp(-77, 64, R::ToEven);
        if neg {
            -v
        } else {
            v
        }
    };
    let (ja, jb) = (0xab6b_8287_7dea_ac2a_u64, 0xab6b_8287_7dea_ac2b_u64);
    let (ya, yb) = (0xb633_b738_b0eb_3b97_u64, 0xb633_b738_b0eb_3b98_u64);
    // (J?, nu negative, [ToEven, Up, Down])
    let rows = [
        (true, false, [m(true, ja), m(true, ja), m(true, jb)]),
        (false, false, [m(true, ya), m(true, ya), m(true, yb)]),
        (true, true, [m(false, ya), m(false, yb), m(false, ya)]),
        (false, true, [m(true, ja), m(true, ja), m(true, jb)]),
    ];
    let mut bad = Vec::new();
    for (j, neg, golds) in rows {
        for (rm, want) in [R::ToEven, R::Up, R::Down].into_iter().zip(golds) {
            match f(j, 44_739_232, 153_349, neg, 64, rm, 60) {
                Some(v) if v.compare(&want) == Some(0) => {}
                Some(v) => bad.push(format!(
                    "j={j} neg={neg} {rm:?}: got {}",
                    format!("{v:?}").chars().take(100).collect::<String>()
                )),
                None => bad.push(format!("j={j} neg={neg} {rm:?}: over 60 s")),
            }
        }
    }
    for two_nu in [2_000_000u64, 2_000_001] {
        for j in [true, false] {
            for neg in [false, true] {
                match f(j, 44_739_232, two_nu, neg, 64, R::ToEven, 60) {
                    Some(v) if v.is_nan() && v.err() == Some(Error::MemoryAllocation) => {}
                    Some(v) => bad.push(format!(
                        "2nu={two_nu} j={j} neg={neg}: got {}",
                        format!("{v:?}").chars().take(100).collect::<String>()
                    )),
                    None => bad.push(format!("2nu={two_nu} j={j} neg={neg}: over 60 s")),
                }
            }
        }
    }
    assert!(bad.is_empty(), "{} wrong: {bad:?}", bad.len());
}
