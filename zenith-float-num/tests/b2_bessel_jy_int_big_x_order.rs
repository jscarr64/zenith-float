//! Integer orders at large x near the Hankel growth gate (ceil(n^2/(2x)) <= p), J and Y (follow-up to Rusty
//! round 11). At b4636df8, J_11863283(2^40) at p = 64 (n^2/(2x) just under 64) took the Hankel path with round_p(n)
//! extra bits added twice, about 2^24.5 working bits, and ran past 60 s; Y_11863284(2^40) at p = 64 (just over the
//! gate) ran the forward recurrence from Y_0, Y_1 for 11863284 steps per Ziv pass and ran past 60 s.
//! Expected values: J from the Hankel series (DLMF 10.17.3) at 600 and 900 bits, stopped once k + 1 >= 2r and the
//! term is under 2^-(prec+40) (ratios at most r/(k+1) <= 1/2 there, so the tail is under that term); the same
//! routine matches mpmath 1.3.0 besselj/bessely to about 2^-288 at (n, x) = (40, 2000), (3, 400), (100, 5000)
//! (ww/bj-int-gold.py, log 0629-zfceil-bjintgold4.log). Y_n(64) from mpmath bessely at 300 and 500 bits
//! (ww/by-int-cap-gold.py). J_{-n} = (-1)^n J_n, Y_{-n} = (-1)^n Y_n.
//! Gate edges at x = 2^40: n = 11863283 (n^2 < 64 2x) and n = 16777216 (n^2 = 128 2x exactly). p = 1 and 2 work
//! at 128 bits inside (one word more, round to odd), so their gate is 128. Recurrence cap for Y at p = 64:
//! 2 (64 + 16384) = 32896 (recurrence) and 32897 (series), x = 64: value or refusal within 20 s.
use std::sync::mpsc;
use std::time::Duration;
use zenith_float_num::{Consts, ExactNum, RoundingMode as R};

/// sign * (hi 2^64 + lo) * 2^e.
fn val(neg: bool, hi: u64, lo: u64, e: i64) -> ExactNum {
    let v = ExactNum::from_u64(hi, 128)
        .ldexp(64, 128, R::ToEven)
        .add(&ExactNum::from_u64(lo, 64), 128, R::ToEven)
        .ldexp(e, 128, R::ToEven);
    if neg {
        -v
    } else {
        v
    }
}

/// J_nu(x) (j) or Y_nu(x) with integer nu = +-n, in a thread; None after secs.
fn f(j: bool, x: u64, n: u64, neg: bool, p: usize, rm: R, secs: u64) -> Option<ExactNum> {
    let (tx, rx) = mpsc::channel();
    std::thread::spawn(move || {
        let Ok(mut cc) = Consts::new() else { return };
        let nu = ExactNum::from_u64(n, 64);
        let nu = if neg { -nu } else { nu };
        let x = ExactNum::from_u64(x, 64);
        let _ = tx.send(if j {
            x.bessel_j_nu(&nu, p, rm, &mut cc)
        } else {
            x.bessel_y(&nu, p, rm, &mut cc)
        });
    });
    rx.recv_timeout(Duration::from_secs(secs)).ok()
}

fn show(v: &ExactNum) -> String {
    format!("{v:?}").chars().take(100).collect()
}

const X40: u64 = 1 << 40;
const MODES: [R; 3] = [R::ToEven, R::Up, R::Down];

type Gold = (bool, u64, u64, i64);

#[test]
fn j_integer_order_at_the_hankel_gate() {
    let rows: [(u64, bool, usize, [Gold; 3]); 14] = [
        (
            11_863_283,
            false,
            1,
            [
                (false, 0, 0x0000_0000_0000_0001, -21),
                (false, 0, 0x0000_0000_0000_0001, -20),
                (false, 0, 0x0000_0000_0000_0001, -21),
            ],
        ),
        (
            11_863_283,
            false,
            2,
            [
                (false, 0, 0x0000_0000_0000_0002, -22),
                (false, 0, 0x0000_0000_0000_0003, -22),
                (false, 0, 0x0000_0000_0000_0002, -22),
            ],
        ),
        (
            11_863_283,
            false,
            64,
            [
                (false, 0, 0x9298_c114_7172_c75b, -84),
                (false, 0, 0x9298_c114_7172_c75b, -84),
                (false, 0, 0x9298_c114_7172_c75a, -84),
            ],
        ),
        (
            11_863_283,
            false,
            128,
            [
                (false, 0x9298_c114_7172_c75a, 0xb558_2401_cb11_4506, -148),
                (false, 0x9298_c114_7172_c75a, 0xb558_2401_cb11_4506, -148),
                (false, 0x9298_c114_7172_c75a, 0xb558_2401_cb11_4505, -148),
            ],
        ),
        (
            11_863_283,
            true,
            1,
            [
                (true, 0, 0x0000_0000_0000_0001, -21),
                (true, 0, 0x0000_0000_0000_0001, -21),
                (true, 0, 0x0000_0000_0000_0001, -20),
            ],
        ),
        (
            11_863_283,
            true,
            2,
            [
                (true, 0, 0x0000_0000_0000_0002, -22),
                (true, 0, 0x0000_0000_0000_0002, -22),
                (true, 0, 0x0000_0000_0000_0003, -22),
            ],
        ),
        (
            11_863_283,
            true,
            64,
            [
                (true, 0, 0x9298_c114_7172_c75b, -84),
                (true, 0, 0x9298_c114_7172_c75a, -84),
                (true, 0, 0x9298_c114_7172_c75b, -84),
            ],
        ),
        (
            11_863_283,
            true,
            128,
            [
                (true, 0x9298_c114_7172_c75a, 0xb558_2401_cb11_4506, -148),
                (true, 0x9298_c114_7172_c75a, 0xb558_2401_cb11_4505, -148),
                (true, 0x9298_c114_7172_c75a, 0xb558_2401_cb11_4506, -148),
            ],
        ),
        (
            16_777_216,
            false,
            1,
            [
                (false, 0, 0x0000_0000_0000_0001, -22),
                (false, 0, 0x0000_0000_0000_0001, -21),
                (false, 0, 0x0000_0000_0000_0001, -22),
            ],
        ),
        (
            16_777_216,
            false,
            2,
            [
                (false, 0, 0x0000_0000_0000_0002, -23),
                (false, 0, 0x0000_0000_0000_0003, -23),
                (false, 0, 0x0000_0000_0000_0002, -23),
            ],
        ),
        (
            16_777_216,
            false,
            128,
            [
                (false, 0x9e46_3f69_2206_1a89, 0xcd66_6f6c_4a99_2f7f, -149),
                (false, 0x9e46_3f69_2206_1a89, 0xcd66_6f6c_4a99_2f80, -149),
                (false, 0x9e46_3f69_2206_1a89, 0xcd66_6f6c_4a99_2f7f, -149),
            ],
        ),
        (
            16_777_216,
            true,
            1,
            [
                (false, 0, 0x0000_0000_0000_0001, -22),
                (false, 0, 0x0000_0000_0000_0001, -21),
                (false, 0, 0x0000_0000_0000_0001, -22),
            ],
        ),
        (
            16_777_216,
            true,
            2,
            [
                (false, 0, 0x0000_0000_0000_0002, -23),
                (false, 0, 0x0000_0000_0000_0003, -23),
                (false, 0, 0x0000_0000_0000_0002, -23),
            ],
        ),
        (
            16_777_216,
            true,
            128,
            [
                (false, 0x9e46_3f69_2206_1a89, 0xcd66_6f6c_4a99_2f7f, -149),
                (false, 0x9e46_3f69_2206_1a89, 0xcd66_6f6c_4a99_2f80, -149),
                (false, 0x9e46_3f69_2206_1a89, 0xcd66_6f6c_4a99_2f7f, -149),
            ],
        ),
    ];
    let mut bad = Vec::new();
    for (n, neg, p, golds) in rows {
        for (rm, (s, hi, lo, e)) in MODES.into_iter().zip(golds) {
            let tag = format!("J n={n} neg={neg} p={p} {rm:?}");
            match f(true, X40, n, neg, p, rm, 30) {
                Some(v) if v.compare(&val(s, hi, lo, e)) == Some(0) => {}
                Some(v) => bad.push(format!("{tag}: got {}", show(&v))),
                None => bad.push(format!("{tag}: over 30 s")),
            }
        }
    }
    assert!(bad.is_empty(), "{} wrong: {bad:?}", bad.len());
}

#[test]
fn integer_orders_past_the_gate_refuse_at_once() {
    // (J?, n, p): just past ceil(r) <= p at x = 2^40, where only the series (guard 1.5 2^40 bits) is left.
    let rows: [(bool, u64, usize); 6] = [
        (true, 11_863_284, 64),
        (true, 16_777_216, 64),
        (true, 16_777_217, 128),
        (true, 16_777_217, 1),
        (false, 11_863_284, 64),
        (false, 16_777_217, 128),
    ];
    let mut bad = Vec::new();
    for (j, n, p) in rows {
        for neg in [false, true] {
            let tag = format!("j={j} n={n} neg={neg} p={p}");
            match f(j, X40, n, neg, p, R::ToEven, 5) {
                Some(v) if v.is_nan() => {}
                Some(v) => bad.push(format!("{tag}: got {}", show(&v))),
                None => bad.push(format!("{tag}: over 5 s")),
            }
        }
    }
    assert!(bad.is_empty(), "{} wrong: {bad:?}", bad.len());
}

#[test]
fn y_integer_recurrence_cap_edge() {
    let rows: [(u64, bool, [Gold; 3]); 4] = [
        (
            32_896,
            false,
            [
                (true, 0, 0xa2a1_8ada_cb88_273e, 281615),
                (true, 0, 0xa2a1_8ada_cb88_273e, 281615),
                (true, 0, 0xa2a1_8ada_cb88_273f, 281615),
            ],
        ),
        (
            32_896,
            true,
            [
                (true, 0, 0xa2a1_8ada_cb88_273e, 281615),
                (true, 0, 0xa2a1_8ada_cb88_273e, 281615),
                (true, 0, 0xa2a1_8ada_cb88_273f, 281615),
            ],
        ),
        (
            32_897,
            false,
            [
                (true, 0, 0xa344_2245_98d2_074c, 281625),
                (true, 0, 0xa344_2245_98d2_074c, 281625),
                (true, 0, 0xa344_2245_98d2_074d, 281625),
            ],
        ),
        (
            32_897,
            true,
            [
                (false, 0, 0xa344_2245_98d2_074c, 281625),
                (false, 0, 0xa344_2245_98d2_074d, 281625),
                (false, 0, 0xa344_2245_98d2_074c, 281625),
            ],
        ),
    ];
    let mut bad = Vec::new();
    for (n, neg, golds) in rows {
        for (rm, (s, hi, lo, e)) in MODES.into_iter().zip(golds) {
            // Debug builds run the bignum kernels unoptimized: one row per n, with a wide limit.
            if cfg!(debug_assertions) && (neg || rm != R::ToEven) {
                continue;
            }
            let secs = if cfg!(debug_assertions) { 900 } else { 20 };
            let tag = format!("Y n={n} neg={neg} {rm:?}");
            match f(false, 64, n, neg, 64, rm, secs) {
                Some(v) if v.compare(&val(s, hi, lo, e)) == Some(0) => {}
                // Neither the recurrence nor the series certifies Y_n(64) near 2^281679 at these n (measured: about
                // 2.4 to 3.0 s to PrecisionRetryExhausted on both sides of the cap); a refusal is allowed, a hang or a
                // wrong value is not.
                Some(v) if v.is_nan() => {}
                Some(v) => bad.push(format!("{tag}: got {}", show(&v))),
                None => bad.push(format!("{tag}: over {secs} s")),
            }
        }
    }
    assert!(bad.is_empty(), "{} wrong: {bad:?}", bad.len());
}
