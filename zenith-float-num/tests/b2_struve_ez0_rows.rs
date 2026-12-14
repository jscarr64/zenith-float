//! struve_h at z in [1/2, 1) (exponent 0) with nu >= 1/2: struve_far_underflow_certain takes 2 * ez - ex - 1 with
//! ez = 0. The survivor 1696:10 (now line 1699, '*' to '/') divides by ez there and panics (ww/mm-s2.out: every such
//! row; no other struve test has z in [1/2, 1) with x_lo = nu + 3/2 >= 2). Rows: nu in {1/2, 3/2, 2, 5, 7/2} at
//! z = 1/2 or 3/4, p = 1, 64, 128, ToEven/Up/Down, and H_2(-1/2) = -H_2(1/2) (DLMF 11.4.16). Gold: mpmath 1.3.0
//! struveh at 400 and 700 bits, same rounding (ww/ez0-gold.py, log 2026-12-14/*ez0gold.log).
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

type Gold = (bool, u64, u64, i64);

/// (nu numerator, log2 nu denominator, z mantissa, z exponent, z negative, p, [ToEven, Up, Down])
type Row = (u64, i64, u64, i64, bool, usize, [Gold; 3]);

#[test]
fn struve_h_at_z_exponent_zero() {
    let rows: [Row; 18] = [
        (
            3,
            1,
            1,
            -1,
            false,
            1,
            [
                (false, 0, 0x0000_0000_0000_0001, -6),
                (false, 0, 0x0000_0000_0000_0001, -5),
                (false, 0, 0x0000_0000_0000_0001, -6),
            ],
        ),
        (
            3,
            1,
            1,
            -1,
            false,
            64,
            [
                (false, 0, 0x8e70_638a_1f7b_543c, -69),
                (false, 0, 0x8e70_638a_1f7b_543d, -69),
                (false, 0, 0x8e70_638a_1f7b_543c, -69),
            ],
        ),
        (
            3,
            1,
            1,
            -1,
            false,
            128,
            [
                (false, 0x8e70_638a_1f7b_543c, 0x2d38_e098_1059_fe25, -133),
                (false, 0x8e70_638a_1f7b_543c, 0x2d38_e098_1059_fe26, -133),
                (false, 0x8e70_638a_1f7b_543c, 0x2d38_e098_1059_fe25, -133),
            ],
        ),
        (
            1,
            1,
            1,
            -1,
            false,
            1,
            [
                (false, 0, 0x0000_0000_0000_0001, -3),
                (false, 0, 0x0000_0000_0000_0001, -2),
                (false, 0, 0x0000_0000_0000_0001, -3),
            ],
        ),
        (
            1,
            1,
            1,
            -1,
            false,
            64,
            [
                (false, 0, 0x8d72_cff6_133d_82da, -66),
                (false, 0, 0x8d72_cff6_133d_82da, -66),
                (false, 0, 0x8d72_cff6_133d_82d9, -66),
            ],
        ),
        (
            1,
            1,
            1,
            -1,
            false,
            128,
            [
                (false, 0x8d72_cff6_133d_82d9, 0xa92b_6160_9080_2662, -130),
                (false, 0x8d72_cff6_133d_82d9, 0xa92b_6160_9080_2662, -130),
                (false, 0x8d72_cff6_133d_82d9, 0xa92b_6160_9080_2661, -130),
            ],
        ),
        (
            2,
            0,
            1,
            -1,
            false,
            1,
            [
                (false, 0, 0x0000_0000_0000_0001, -8),
                (false, 0, 0x0000_0000_0000_0001, -7),
                (false, 0, 0x0000_0000_0000_0001, -8),
            ],
        ),
        (
            2,
            0,
            1,
            -1,
            true,
            1,
            [
                (true, 0, 0x0000_0000_0000_0001, -8),
                (true, 0, 0x0000_0000_0000_0001, -8),
                (true, 0, 0x0000_0000_0000_0001, -7),
            ],
        ),
        (
            2,
            0,
            1,
            -1,
            false,
            64,
            [
                (false, 0, 0xabc8_159c_2644_d95d, -71),
                (false, 0, 0xabc8_159c_2644_d95d, -71),
                (false, 0, 0xabc8_159c_2644_d95c, -71),
            ],
        ),
        (
            2,
            0,
            1,
            -1,
            true,
            64,
            [
                (true, 0, 0xabc8_159c_2644_d95d, -71),
                (true, 0, 0xabc8_159c_2644_d95c, -71),
                (true, 0, 0xabc8_159c_2644_d95d, -71),
            ],
        ),
        (
            2,
            0,
            1,
            -1,
            false,
            128,
            [
                (false, 0xabc8_159c_2644_d95c, 0xd27b_837d_703f_035e, -135),
                (false, 0xabc8_159c_2644_d95c, 0xd27b_837d_703f_035e, -135),
                (false, 0xabc8_159c_2644_d95c, 0xd27b_837d_703f_035d, -135),
            ],
        ),
        (
            2,
            0,
            1,
            -1,
            true,
            128,
            [
                (true, 0xabc8_159c_2644_d95c, 0xd27b_837d_703f_035e, -135),
                (true, 0xabc8_159c_2644_d95c, 0xd27b_837d_703f_035d, -135),
                (true, 0xabc8_159c_2644_d95c, 0xd27b_837d_703f_035e, -135),
            ],
        ),
        (
            5,
            0,
            3,
            -2,
            false,
            1,
            [
                (false, 0, 0x0000_0000_0000_0001, -17),
                (false, 0, 0x0000_0000_0000_0001, -16),
                (false, 0, 0x0000_0000_0000_0001, -17),
            ],
        ),
        (
            5,
            0,
            3,
            -2,
            false,
            64,
            [
                (false, 0, 0xb440_9db2_3dec_67c5, -80),
                (false, 0, 0xb440_9db2_3dec_67c5, -80),
                (false, 0, 0xb440_9db2_3dec_67c4, -80),
            ],
        ),
        (
            5,
            0,
            3,
            -2,
            false,
            128,
            [
                (false, 0xb440_9db2_3dec_67c4, 0xbfc5_65ed_9c3c_c3d6, -144),
                (false, 0xb440_9db2_3dec_67c4, 0xbfc5_65ed_9c3c_c3d7, -144),
                (false, 0xb440_9db2_3dec_67c4, 0xbfc5_65ed_9c3c_c3d6, -144),
            ],
        ),
        (
            7,
            1,
            3,
            -2,
            false,
            1,
            [
                (false, 0, 0x0000_0000_0000_0001, -11),
                (false, 0, 0x0000_0000_0000_0001, -10),
                (false, 0, 0x0000_0000_0000_0001, -11),
            ],
        ),
        (
            7,
            1,
            3,
            -2,
            false,
            64,
            [
                (false, 0, 0x927b_267b_1592_42e1, -74),
                (false, 0, 0x927b_267b_1592_42e1, -74),
                (false, 0, 0x927b_267b_1592_42e0, -74),
            ],
        ),
        (
            7,
            1,
            3,
            -2,
            false,
            128,
            [
                (false, 0x927b_267b_1592_42e0, 0xf96c_9cb5_495c_ba90, -138),
                (false, 0x927b_267b_1592_42e0, 0xf96c_9cb5_495c_ba90, -138),
                (false, 0x927b_267b_1592_42e0, 0xf96c_9cb5_495c_ba8f, -138),
            ],
        ),
    ];
    let mut bad = Vec::new();
    for (n, d, zm, ze, zneg, p, golds) in rows {
        for (rm, (s, hi, lo, e)) in [R::ToEven, R::Up, R::Down].into_iter().zip(golds) {
            let (tx, rx) = mpsc::channel();
            std::thread::spawn(move || {
                let Ok(mut cc) = Consts::new() else { return };
                let nu = ExactNum::from_u64(n, 64).ldexp(-d, 64, R::ToEven);
                let z = ExactNum::from_u64(zm, 64).ldexp(ze, 64, R::ToEven);
                let z = if zneg { -z } else { z };
                let _ = tx.send(z.struve_h(&nu, p, rm, &mut cc));
            });
            let tag = format!(
                "nu={n}/2^{d} z={}{zm}*2^{ze} p={p} {rm:?}",
                if zneg { "-" } else { "" }
            );
            // Hang bound; each row takes well under 0.1 s in release on Pop.
            match test_time::wait_row(&rx, Duration::from_secs(60)) {
                Ok(v) if v.compare(&val(s, hi, lo, e)) == Some(0) => {}
                Ok(v) => bad.push(format!(
                    "{tag}: got {}",
                    format!("{v:?}").chars().take(100).collect::<String>()
                )),
                Err(w) => bad.push(format!("{tag}: no result ({w:?})")),
            }
        }
    }
    assert!(bad.is_empty(), "{} wrong: {bad:?}", bad.len());
}
