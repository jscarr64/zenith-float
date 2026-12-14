//! Y_nu(x) at large x with nu^2 >= 2x, where the Hankel expansion used to be skipped (Rusty round 11). At
//! c2501d65, x = 192153584101141152, nu = 2^30 + 1/2, p = 64 fell through to the convergent series and built pi
//! at 2^58-bit widths for minutes. Now the Hankel path takes r = nu^2/(2x) up to p (ceil(r) <= p), with the tail
//! bounded once k + 2 >= 2r, and the series path refuses at once when its guard (about 1.5 x bits) passes 2^26.
//! Expected values: the half-integer Hankel series terminates, so Y and J of order n + 1/2 are exact from it;
//! mpmath 1.3.0 at two precisions (ww/by-gold.py at 400/600 bits, ww/by-edge-gold.py at 600/900 bits; the
//! formula matches mpmath bessely to about 2^-290 at n = 3, 40, 60). Y_{-(n+1/2)} = (-1)^n J_{n+1/2}.
//! Rows, x = 2^40: ceil(r) = p exactly (Hankel, value) and the next n, ceil(r) = p + 1 (refused), at p = 64 and
//! 128, both signs of nu. Series guard edge, nu = 100000.5 (r > 64): x = 44739232 (guard 2^26, accepted: not
//! refused within 3 s) and x = 44739233 (guard 2^26 + 1, refused).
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

/// Y_nu(x) with nu = +-(n + 1/2), in a thread; None after secs.
fn y(x: u64, n: u64, neg: bool, p: usize, rm: R, secs: u64) -> Option<ExactNum> {
    let (tx, rx) = mpsc::channel();
    std::thread::spawn(move || {
        let Ok(mut cc) = Consts::new() else { return };
        let nu = ExactNum::from_u64(2 * n + 1, 64).ldexp(-1, 64, R::ToEven);
        let nu = if neg { -nu } else { nu };
        let _ = tx.send(ExactNum::from_u64(x, 64).bessel_y(&nu, p, rm, &mut cc));
    });
    rx.recv_timeout(Duration::from_secs(secs)).ok()
}

fn show(v: &ExactNum) -> String {
    format!("{v:?}").chars().take(100).collect()
}

const X40: u64 = 1 << 40;

#[test]
fn hankel_takes_nu_squared_up_to_p_times_2x() {
    let rows: [(u64, u64, bool, usize, R, ExactNum); 15] = [
        (
            192_153_584_101_141_152,
            1 << 30,
            false,
            64,
            R::ToEven,
            val(true, 0, 0xbfe6_0ca4_dcae_9b53, -93),
        ),
        (
            192_153_584_101_141_152,
            1 << 30,
            false,
            64,
            R::Up,
            val(true, 0, 0xbfe6_0ca4_dcae_9b53, -93),
        ),
        (
            192_153_584_101_141_152,
            1 << 30,
            false,
            64,
            R::Down,
            val(true, 0, 0xbfe6_0ca4_dcae_9b54, -93),
        ),
        (
            X40,
            11_863_282,
            false,
            64,
            R::ToEven,
            val(false, 0, 0xc54c_115c_3069_1fea, -90),
        ),
        (
            X40,
            11_863_282,
            false,
            64,
            R::Up,
            val(false, 0, 0xc54c_115c_3069_1fea, -90),
        ),
        (
            X40,
            11_863_282,
            false,
            64,
            R::Down,
            val(false, 0, 0xc54c_115c_3069_1fe9, -90),
        ),
        (
            X40,
            11_863_282,
            true,
            64,
            R::ToEven,
            val(false, 0, 0xcc3c_34f2_d604_aa57, -84),
        ),
        (
            X40,
            11_863_282,
            true,
            64,
            R::Up,
            val(false, 0, 0xcc3c_34f2_d604_aa58, -84),
        ),
        (
            X40,
            11_863_282,
            true,
            64,
            R::Down,
            val(false, 0, 0xcc3c_34f2_d604_aa57, -84),
        ),
        (
            X40,
            16_777_215,
            false,
            128,
            R::ToEven,
            val(true, 0x9a63_beb8_31ec_4f7e, 0x34b5_ee93_3809_66c0, -149),
        ),
        (
            X40,
            16_777_215,
            false,
            128,
            R::Up,
            val(true, 0x9a63_beb8_31ec_4f7e, 0x34b5_ee93_3809_66bf, -149),
        ),
        (
            X40,
            16_777_215,
            false,
            128,
            R::Down,
            val(true, 0x9a63_beb8_31ec_4f7e, 0x34b5_ee93_3809_66c0, -149),
        ),
        (
            X40,
            16_777_215,
            true,
            128,
            R::ToEven,
            val(true, 0xbd1c_1480_5084_8b73, 0xdd7a_659c_91da_8ef5, -148),
        ),
        (
            X40,
            16_777_215,
            true,
            128,
            R::Up,
            val(true, 0xbd1c_1480_5084_8b73, 0xdd7a_659c_91da_8ef4, -148),
        ),
        (
            X40,
            16_777_215,
            true,
            128,
            R::Down,
            val(true, 0xbd1c_1480_5084_8b73, 0xdd7a_659c_91da_8ef5, -148),
        ),
    ];
    let mut bad = Vec::new();
    for (x, n, neg, p, rm, want) in rows {
        let tag = format!("x={x} n={n} neg={neg} p={p} {rm:?}");
        match y(x, n, neg, p, rm, 30) {
            Some(v) if v.compare(&want) == Some(0) => {}
            Some(v) => bad.push(format!("{tag}: got {}", show(&v))),
            None => bad.push(format!("{tag}: over 30 s")),
        }
    }
    assert!(bad.is_empty(), "{} wrong: {bad:?}", bad.len());
}

#[test]
fn refuses_at_once_where_no_method_reaches() {
    // ceil(r) = p + 1 at x = 2^40 (series guard 1.5 2^40 bits), and the series guard edge 2^26 + 1.
    let rows: [(u64, u64, bool, usize); 5] = [
        (X40, 11_863_283, false, 64),
        (X40, 11_863_283, true, 64),
        (X40, 16_777_216, false, 128),
        (X40, 16_777_216, true, 128),
        (44_739_233, 100_000, false, 64),
    ];
    let mut bad = Vec::new();
    for (x, n, neg, p) in rows {
        let tag = format!("x={x} n={n} neg={neg} p={p}");
        match y(x, n, neg, p, R::ToEven, 5) {
            Some(v) if v.is_nan() => {}
            Some(v) => bad.push(format!("{tag}: got {}", show(&v))),
            None => bad.push(format!("{tag}: over 5 s")),
        }
    }
    assert!(bad.is_empty(), "{} wrong: {bad:?}", bad.len());
}

#[test]
fn series_guard_at_2_pow_26_is_not_refused() {
    // x = 44739232: guard = floor(3x/2) + 16 = 2^26 exactly. The series at that width takes long; only check
    // that nothing within 3 s is a refusal.
    if let Some(v) = y(44_739_232, 100_000, false, 64, R::ToEven, 3) {
        assert!(!v.is_nan(), "refused: {}", show(&v));
    }
}
