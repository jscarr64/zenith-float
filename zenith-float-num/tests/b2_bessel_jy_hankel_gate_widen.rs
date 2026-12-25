//! The Hankel gate widened from ceil(nu^2/(2x)) <= p to <= max(p, retry budget / 2), and the convergent J/Y series
//! capped at a 2^15-bit cancellation guard (Rusty round 12). At f4018061, for r_up = p + 1 at x = 2^20 J and Y fell to
//! the series (about 1.5 x guard bits, about x terms) and ran past 30 s at p = 64, 65, 256 and 4096 for integer,
//! half-integer and quarter orders; at x = 44739232 (guard 2^26, the old cap) Y ran past 30 s, and J had no cap.
//! Now the Hankel path takes r_up up to 8192 at p <= 8192 (its peak term, about 1.443 r bits, stays inside the retry
//! budget), and the series refuses (MemoryAllocation) once its guard passes 2^15 bits (x > 21835).
//! Expected values: the Hankel series (DLMF 10.17.3) at 600 and 900 bits (plus 12000 bits for r = 8192), stopped
//! once k + 1 >= 2r and the term is under 2^-(prec+40) of the sum (ww/cl-gold.py, log 2026-12-14/*clgold.log; the
//! same routine matches mpmath besselj/bessely to about 2^-288 at three checks, ww/bj-int-gold.py). Signs:
//! J_{-n} = (-1)^n J_n, Y_{-n} = (-1)^n Y_n; for nu = n + 1/2, Y_{-nu} = (-1)^n J_nu, J_{-nu} = -(-1)^n Y_nu.
//! Rows at x = 2^40: the old refusals just past p (n = 11863284 at p = 64, 16777216 at 64, 16777217 at 128 and 1,
//! 11863283.5 at 64, 16777216.5 at 128 and 1) now give values; the new edge r = 8192 exactly (n = 2^27) and just
//! under (2^27 - 1/2) give values at p = 64 and 128; 2^27 + 1 and 2^27 + 1/2 (r_up = 8193) refuse at once. Series cap
//! edge at p = 64, nu with r_up > 8192: x = 21835 (guard 2^15) gives a value, x = 21836 (guard 2^15 + 2) refuses.
use std::sync::mpsc;
use std::time::Duration;
use zenith_float_num::{Consts, ExactNum, RoundingMode as R};
use zenith_float_testkit::test_time;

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

/// J (j) or Y of order +-two_nu / 2 at x, in a thread; None after secs.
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

fn show(v: &ExactNum) -> String {
    format!("{v:?}").chars().take(100).collect()
}

const X40: u64 = 1 << 40;
const MODES: [R; 3] = [R::ToEven, R::Up, R::Down];

type Gold = (bool, u64, u64, i64);

/// Hang watchdog per row (release; test_time::wait_row waits 10x in debug). The slowest rows (r = 8192 and the
/// series-cap edge) took about 0.8 s in release and 11 s in debug on Pop (2026-12-24, hankel_p_wrk_seed);
/// native CI runners are slower, so this is a hang bound, not a speed claim.
const LIMIT: u64 = 120;

/// One quarter of the widened-gate rows (row index mod 4), every rounding mode. The 20 heavy rows (r = 8192
/// and the series-cap edge, about 11 s each in debug on Pop) sit at the end of the table, so interleaving
/// balances them across the four tests and the gate's RUST_TEST_THREADS run them in parallel; sequential,
/// this one test was about 11 min of the debug gate even after hankel_p_wrk_seed (about 50 min before it,
/// when debug ran every mode). Every row and mode still runs in debug and release.
fn widened_gate_gives_values(part: usize) {
    // (J?, x, 2 nu, nu negative, p, [ToEven, Up, Down])
    let rows: [(bool, u64, u64, bool, usize, [Gold; 3]); 40] = [
        (
            true,
            X40,
            23_726_568,
            false,
            64,
            [
                (true, 0, 0x8e3b_de86_2fe3_b2f3, -84),
                (true, 0, 0x8e3b_de86_2fe3_b2f3, -84),
                (true, 0, 0x8e3b_de86_2fe3_b2f4, -84),
            ],
        ),
        (
            true,
            X40,
            23_726_568,
            true,
            64,
            [
                (true, 0, 0x8e3b_de86_2fe3_b2f3, -84),
                (true, 0, 0x8e3b_de86_2fe3_b2f3, -84),
                (true, 0, 0x8e3b_de86_2fe3_b2f4, -84),
            ],
        ),
        (
            false,
            X40,
            23_726_568,
            false,
            64,
            [
                (true, 0, 0x9299_25a7_aaa7_5d35, -84),
                (true, 0, 0x9299_25a7_aaa7_5d34, -84),
                (true, 0, 0x9299_25a7_aaa7_5d35, -84),
            ],
        ),
        (
            false,
            X40,
            23_726_568,
            true,
            64,
            [
                (true, 0, 0x9299_25a7_aaa7_5d35, -84),
                (true, 0, 0x9299_25a7_aaa7_5d34, -84),
                (true, 0, 0x9299_25a7_aaa7_5d35, -84),
            ],
        ),
        (
            true,
            X40,
            33_554_432,
            false,
            64,
            [
                (false, 0, 0x9e46_3f69_2206_1a8a, -85),
                (false, 0, 0x9e46_3f69_2206_1a8a, -85),
                (false, 0, 0x9e46_3f69_2206_1a89, -85),
            ],
        ),
        (
            true,
            X40,
            33_554_432,
            true,
            64,
            [
                (false, 0, 0x9e46_3f69_2206_1a8a, -85),
                (false, 0, 0x9e46_3f69_2206_1a8a, -85),
                (false, 0, 0x9e46_3f69_2206_1a89, -85),
            ],
        ),
        (
            true,
            X40,
            33_554_434,
            false,
            128,
            [
                (true, 0xbc4d_cceb_bfaa_87fc, 0x2b7a_9db6_320a_976a, -148),
                (true, 0xbc4d_cceb_bfaa_87fc, 0x2b7a_9db6_320a_9769, -148),
                (true, 0xbc4d_cceb_bfaa_87fc, 0x2b7a_9db6_320a_976a, -148),
            ],
        ),
        (
            true,
            X40,
            33_554_434,
            false,
            1,
            [
                (true, 0, 0x0000_0000_0000_0001, -21),
                (true, 0, 0x0000_0000_0000_0001, -21),
                (true, 0, 0x0000_0000_0000_0001, -20),
            ],
        ),
        (
            true,
            X40,
            33_554_434,
            true,
            128,
            [
                (false, 0xbc4d_cceb_bfaa_87fc, 0x2b7a_9db6_320a_976a, -148),
                (false, 0xbc4d_cceb_bfaa_87fc, 0x2b7a_9db6_320a_976a, -148),
                (false, 0xbc4d_cceb_bfaa_87fc, 0x2b7a_9db6_320a_9769, -148),
            ],
        ),
        (
            true,
            X40,
            33_554_434,
            true,
            1,
            [
                (false, 0, 0x0000_0000_0000_0001, -21),
                (false, 0, 0x0000_0000_0000_0001, -20),
                (false, 0, 0x0000_0000_0000_0001, -21),
            ],
        ),
        (
            false,
            X40,
            33_554_434,
            false,
            128,
            [
                (true, 0x9e47_b805_0bbd_c44c, 0xa9c2_3cf7_e3f8_f7e9, -149),
                (true, 0x9e47_b805_0bbd_c44c, 0xa9c2_3cf7_e3f8_f7e8, -149),
                (true, 0x9e47_b805_0bbd_c44c, 0xa9c2_3cf7_e3f8_f7e9, -149),
            ],
        ),
        (
            false,
            X40,
            33_554_434,
            false,
            1,
            [
                (true, 0, 0x0000_0000_0000_0001, -22),
                (true, 0, 0x0000_0000_0000_0001, -22),
                (true, 0, 0x0000_0000_0000_0001, -21),
            ],
        ),
        (
            false,
            X40,
            33_554_434,
            true,
            128,
            [
                (false, 0x9e47_b805_0bbd_c44c, 0xa9c2_3cf7_e3f8_f7e9, -149),
                (false, 0x9e47_b805_0bbd_c44c, 0xa9c2_3cf7_e3f8_f7e9, -149),
                (false, 0x9e47_b805_0bbd_c44c, 0xa9c2_3cf7_e3f8_f7e8, -149),
            ],
        ),
        (
            false,
            X40,
            33_554_434,
            true,
            1,
            [
                (false, 0, 0x0000_0000_0000_0001, -22),
                (false, 0, 0x0000_0000_0000_0001, -21),
                (false, 0, 0x0000_0000_0000_0001, -22),
            ],
        ),
        (
            false,
            X40,
            23_726_567,
            false,
            64,
            [
                (true, 0, 0xcc3c_32c4_9892_a6df, -84),
                (true, 0, 0xcc3c_32c4_9892_a6df, -84),
                (true, 0, 0xcc3c_32c4_9892_a6e0, -84),
            ],
        ),
        (
            false,
            X40,
            23_726_567,
            true,
            64,
            [
                (true, 0, 0xc570_2bfd_0e80_f3be, -90),
                (true, 0, 0xc570_2bfd_0e80_f3be, -90),
                (true, 0, 0xc570_2bfd_0e80_f3bf, -90),
            ],
        ),
        (
            false,
            X40,
            33_554_433,
            false,
            128,
            [
                (true, 0xbd1c_61b1_d152_9a88, 0x5384_90f4_956a_1a22, -148),
                (true, 0xbd1c_61b1_d152_9a88, 0x5384_90f4_956a_1a21, -148),
                (true, 0xbd1c_61b1_d152_9a88, 0x5384_90f4_956a_1a22, -148),
            ],
        ),
        (
            false,
            X40,
            33_554_433,
            false,
            1,
            [
                (true, 0, 0x0000_0000_0000_0001, -21),
                (true, 0, 0x0000_0000_0000_0001, -21),
                (true, 0, 0x0000_0000_0000_0001, -20),
            ],
        ),
        (
            false,
            X40,
            33_554_433,
            true,
            128,
            [
                (true, 0x9a62_447f_bbb9_cf66, 0x22ad_d434_0db7_c78a, -149),
                (true, 0x9a62_447f_bbb9_cf66, 0x22ad_d434_0db7_c789, -149),
                (true, 0x9a62_447f_bbb9_cf66, 0x22ad_d434_0db7_c78a, -149),
            ],
        ),
        (
            false,
            X40,
            33_554_433,
            true,
            1,
            [
                (true, 0, 0x0000_0000_0000_0001, -22),
                (true, 0, 0x0000_0000_0000_0001, -22),
                (true, 0, 0x0000_0000_0000_0001, -21),
            ],
        ),
        (
            true,
            X40,
            268_435_456,
            false,
            64,
            [
                (false, 0, 0xe627_9625_1718_3627, -88),
                (false, 0, 0xe627_9625_1718_3628, -88),
                (false, 0, 0xe627_9625_1718_3627, -88),
            ],
        ),
        (
            true,
            X40,
            268_435_456,
            false,
            128,
            [
                (false, 0xe627_9625_1718_3627, 0x019a_38d2_4862_cfe2, -152),
                (false, 0xe627_9625_1718_3627, 0x019a_38d2_4862_cfe3, -152),
                (false, 0xe627_9625_1718_3627, 0x019a_38d2_4862_cfe2, -152),
            ],
        ),
        (
            true,
            X40,
            268_435_456,
            true,
            64,
            [
                (false, 0, 0xe627_9625_1718_3627, -88),
                (false, 0, 0xe627_9625_1718_3628, -88),
                (false, 0, 0xe627_9625_1718_3627, -88),
            ],
        ),
        (
            true,
            X40,
            268_435_456,
            true,
            128,
            [
                (false, 0xe627_9625_1718_3627, 0x019a_38d2_4862_cfe2, -152),
                (false, 0xe627_9625_1718_3627, 0x019a_38d2_4862_cfe3, -152),
                (false, 0xe627_9625_1718_3627, 0x019a_38d2_4862_cfe2, -152),
            ],
        ),
        (
            false,
            X40,
            268_435_456,
            false,
            64,
            [
                (false, 0, 0xcbc0_55a9_1656_0850, -84),
                (false, 0, 0xcbc0_55a9_1656_0850, -84),
                (false, 0, 0xcbc0_55a9_1656_084f, -84),
            ],
        ),
        (
            false,
            X40,
            268_435_456,
            false,
            128,
            [
                (false, 0xcbc0_55a9_1656_084f, 0xb362_6eb5_9150_8383, -148),
                (false, 0xcbc0_55a9_1656_084f, 0xb362_6eb5_9150_8384, -148),
                (false, 0xcbc0_55a9_1656_084f, 0xb362_6eb5_9150_8383, -148),
            ],
        ),
        (
            false,
            X40,
            268_435_456,
            true,
            64,
            [
                (false, 0, 0xcbc0_55a9_1656_0850, -84),
                (false, 0, 0xcbc0_55a9_1656_0850, -84),
                (false, 0, 0xcbc0_55a9_1656_084f, -84),
            ],
        ),
        (
            false,
            X40,
            268_435_456,
            true,
            128,
            [
                (false, 0xcbc0_55a9_1656_084f, 0xb362_6eb5_9150_8383, -148),
                (false, 0xcbc0_55a9_1656_084f, 0xb362_6eb5_9150_8384, -148),
                (false, 0xcbc0_55a9_1656_084f, 0xb362_6eb5_9150_8383, -148),
            ],
        ),
        (
            true,
            X40,
            268_435_455,
            false,
            64,
            [
                (true, 0, 0x85e4_9d1c_8510_cbd7, -84),
                (true, 0, 0x85e4_9d1c_8510_cbd7, -84),
                (true, 0, 0x85e4_9d1c_8510_cbd8, -84),
            ],
        ),
        (
            true,
            X40,
            268_435_455,
            false,
            128,
            [
                (true, 0x85e4_9d1c_8510_cbd7, 0x2a0e_a100_8864_3752, -148),
                (true, 0x85e4_9d1c_8510_cbd7, 0x2a0e_a100_8864_3751, -148),
                (true, 0x85e4_9d1c_8510_cbd7, 0x2a0e_a100_8864_3752, -148),
            ],
        ),
        (
            true,
            X40,
            268_435_455,
            true,
            64,
            [
                (false, 0, 0x9a40_ebc0_e767_940c, -84),
                (false, 0, 0x9a40_ebc0_e767_940d, -84),
                (false, 0, 0x9a40_ebc0_e767_940c, -84),
            ],
        ),
        (
            true,
            X40,
            268_435_455,
            true,
            128,
            [
                (false, 0x9a40_ebc0_e767_940c, 0x7074_afc5_9c28_d739, -148),
                (false, 0x9a40_ebc0_e767_940c, 0x7074_afc5_9c28_d73a, -148),
                (false, 0x9a40_ebc0_e767_940c, 0x7074_afc5_9c28_d739, -148),
            ],
        ),
        (
            false,
            X40,
            268_435_455,
            false,
            64,
            [
                (false, 0, 0x9a40_ebc0_e767_940c, -84),
                (false, 0, 0x9a40_ebc0_e767_940d, -84),
                (false, 0, 0x9a40_ebc0_e767_940c, -84),
            ],
        ),
        (
            false,
            X40,
            268_435_455,
            false,
            128,
            [
                (false, 0x9a40_ebc0_e767_940c, 0x7074_afc5_9c28_d739, -148),
                (false, 0x9a40_ebc0_e767_940c, 0x7074_afc5_9c28_d73a, -148),
                (false, 0x9a40_ebc0_e767_940c, 0x7074_afc5_9c28_d739, -148),
            ],
        ),
        (
            false,
            X40,
            268_435_455,
            true,
            64,
            [
                (false, 0, 0x85e4_9d1c_8510_cbd7, -84),
                (false, 0, 0x85e4_9d1c_8510_cbd8, -84),
                (false, 0, 0x85e4_9d1c_8510_cbd7, -84),
            ],
        ),
        (
            false,
            X40,
            268_435_455,
            true,
            128,
            [
                (false, 0x85e4_9d1c_8510_cbd7, 0x2a0e_a100_8864_3752, -148),
                (false, 0x85e4_9d1c_8510_cbd7, 0x2a0e_a100_8864_3752, -148),
                (false, 0x85e4_9d1c_8510_cbd7, 0x2a0e_a100_8864_3751, -148),
            ],
        ),
        // series cap edge: guard floor(3 x / 2) + 16 = 32768 = 2^15 at x = 21835; ww/cl-gold-e.py (power series at
        // 40000 and 48000 bits; mpmath besselj agrees), J_{-nu} = -Y_nu and Y_{-nu} = J_nu for n = 18914.
        (
            true,
            21_835,
            37_829,
            false,
            64,
            [
                (false, 0, 0xe470_7080_7ad6_7126, -75),
                (false, 0, 0xe470_7080_7ad6_7127, -75),
                (false, 0, 0xe470_7080_7ad6_7126, -75),
            ],
        ),
        (
            true,
            21_835,
            37_829,
            true,
            64,
            [
                (true, 0, 0xf9e9_88c2_e802_5805, -71),
                (true, 0, 0xf9e9_88c2_e802_5804, -71),
                (true, 0, 0xf9e9_88c2_e802_5805, -71),
            ],
        ),
        (
            false,
            21_835,
            37_829,
            false,
            64,
            [
                (false, 0, 0xf9e9_88c2_e802_5805, -71),
                (false, 0, 0xf9e9_88c2_e802_5805, -71),
                (false, 0, 0xf9e9_88c2_e802_5804, -71),
            ],
        ),
        (
            false,
            21_835,
            37_829,
            true,
            64,
            [
                (false, 0, 0xe470_7080_7ad6_7126, -75),
                (false, 0, 0xe470_7080_7ad6_7127, -75),
                (false, 0, 0xe470_7080_7ad6_7126, -75),
            ],
        ),
    ];
    let mut bad = Vec::new();
    let mut n = 0;
    for (j, x, two_nu, neg, p, golds) in rows
        .into_iter()
        .enumerate()
        .filter(|(i, _)| i % 4 == part)
        .map(|(_, row)| row)
    {
        for (rm, (s, hi, lo, e)) in MODES.into_iter().zip(golds) {
            n += 1;
            let tag = format!("j={j} x={x} 2nu={two_nu} neg={neg} p={p} {rm:?}");
            match f(j, x, two_nu, neg, p, rm, LIMIT) {
                Some(v) if v.compare(&val(s, hi, lo, e)) == Some(0) => {}
                Some(v) => bad.push(format!("{tag}: got {}", show(&v))),
                None => bad.push(format!("{tag}: over {} s", LIMIT)),
            }
        }
    }
    assert_eq!(n, 30, "part {part} ran {n} of 30 calls");
    assert!(bad.is_empty(), "{} wrong: {bad:?}", bad.len());
}

#[test]
fn widened_gate_gives_values_0() {
    widened_gate_gives_values(0);
}

#[test]
fn widened_gate_gives_values_1() {
    widened_gate_gives_values(1);
}

#[test]
fn widened_gate_gives_values_2() {
    widened_gate_gives_values(2);
}

#[test]
fn widened_gate_gives_values_3() {
    widened_gate_gives_values(3);
}

#[test]
fn past_the_widened_gate_and_the_series_cap_refuses_at_once() {
    // (J?, x, 2 nu, p): r_up = 8193 at x = 2^40 (series guard 1.5 2^40 bits), and x = 21836 with r_up > 8192
    // (guard 32770 > 2^15).
    let rows: [(bool, u64, u64, usize); 10] = [
        (true, X40, 2 * 134_217_729, 64),
        (false, X40, 2 * 134_217_729, 64),
        (true, X40, 2 * 134_217_729, 128),
        (false, X40, 2 * 134_217_729, 128),
        (true, X40, 268_435_457, 64),
        (false, X40, 268_435_457, 64),
        (true, X40, 268_435_457, 1),
        (false, X40, 268_435_457, 1),
        (true, 21_836, 37_833, 64),
        (false, 21_836, 37_833, 64),
    ];
    let mut bad = Vec::new();
    for (j, x, two_nu, p) in rows {
        for neg in [false, true] {
            let tag = format!("j={j} x={x} 2nu={two_nu} neg={neg} p={p}");
            match f(j, x, two_nu, neg, p, R::ToEven, 60) {
                Some(v) if v.is_nan() => {}
                Some(v) => bad.push(format!("{tag}: got {}", show(&v))),
                None => bad.push(format!("{tag}: over 60 s")),
            }
        }
    }
    assert!(bad.is_empty(), "{} wrong: {bad:?}", bad.len());
}
