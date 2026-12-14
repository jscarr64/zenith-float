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
use zenith_float_num::{Consts, Error, ExactNum, RoundingMode as R};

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

const XR: u64 = 192_153_584_101_141_152;

/// (value negative, p-bit mantissa, exponent): value = +-m 2^e.
type SmallGold = (bool, u64, i64);

/// p = 1 and 2 are valid precisions. They run one word wider inside (128 bits) and round to odd, then to p, so their
/// Hankel gate is ceil(r) <= 128: x = 2^40 with n = 1482909 (ceil(r) = 1), 1482910 (2), 11863283 (65, refused at
/// p = 64 but a value here) and 16777215 (128) all give values; n = 0 and 1 are the first loop iterations (P = 1,
/// one Q term). Expected: MPFR-style rounding of the mpmath value to p bits (ww/by-p1-gold*.py, 600 and 900 bits agree;
/// logs 2026-12-14/0554-zfceil-byp1gold.log, 0557-zfceil-byp1gold2.log, 0558-zfceil-byp1gold3.log).
#[test]
fn small_precisions_round_like_mpfr() {
    let rows: [(u64, u64, bool, usize, [SmallGold; 3]); 28] = [
        (
            X40,
            1_482_909,
            false,
            1,
            [(false, 0x1, -20), (false, 0x1, -20), (false, 0x1, -21)],
        ),
        (
            X40,
            1_482_909,
            false,
            2,
            [(false, 0x3, -22), (false, 0x2, -21), (false, 0x3, -22)],
        ),
        (
            X40,
            1_482_909,
            true,
            1,
            [(true, 0x1, -23), (true, 0x1, -24), (true, 0x1, -23)],
        ),
        (
            X40,
            1_482_909,
            true,
            2,
            [(true, 0x2, -24), (true, 0x3, -25), (true, 0x2, -24)],
        ),
        (
            X40,
            0,
            false,
            1,
            [(false, 0x1, -21), (false, 0x1, -20), (false, 0x1, -21)],
        ),
        (
            X40,
            0,
            false,
            2,
            [(false, 0x3, -22), (false, 0x3, -22), (false, 0x2, -22)],
        ),
        (
            X40,
            0,
            true,
            1,
            [(true, 0x1, -22), (true, 0x1, -22), (true, 0x1, -21)],
        ),
        (
            X40,
            0,
            true,
            2,
            [(true, 0x3, -23), (true, 0x2, -23), (true, 0x3, -23)],
        ),
        (
            X40,
            1,
            false,
            1,
            [(false, 0x1, -22), (false, 0x1, -21), (false, 0x1, -22)],
        ),
        (
            X40,
            1,
            false,
            2,
            [(false, 0x3, -23), (false, 0x3, -23), (false, 0x2, -23)],
        ),
        (
            X40,
            1,
            true,
            1,
            [(true, 0x1, -21), (true, 0x1, -21), (true, 0x1, -20)],
        ),
        (
            X40,
            1,
            true,
            2,
            [(true, 0x3, -22), (true, 0x2, -22), (true, 0x3, -22)],
        ),
        (
            XR,
            1 << 30,
            false,
            1,
            [(true, 0x1, -30), (true, 0x1, -30), (true, 0x1, -29)],
        ),
        (
            XR,
            1 << 30,
            false,
            2,
            [(true, 0x3, -31), (true, 0x2, -31), (true, 0x3, -31)],
        ),
        (
            XR,
            1 << 30,
            true,
            1,
            [(true, 0x1, -30), (true, 0x1, -30), (true, 0x1, -29)],
        ),
        (
            XR,
            1 << 30,
            true,
            2,
            [(true, 0x3, -31), (true, 0x2, -31), (true, 0x3, -31)],
        ),
        (
            X40,
            1_482_910,
            false,
            1,
            [(true, 0x1, -23), (true, 0x1, -24), (true, 0x1, -23)],
        ),
        (
            X40,
            1_482_910,
            false,
            2,
            [(true, 0x2, -24), (true, 0x3, -25), (true, 0x2, -24)],
        ),
        (
            X40,
            1_482_910,
            true,
            1,
            [(false, 0x1, -20), (false, 0x1, -20), (false, 0x1, -21)],
        ),
        (
            X40,
            1_482_910,
            true,
            2,
            [(false, 0x3, -22), (false, 0x2, -21), (false, 0x3, -22)],
        ),
        (
            X40,
            11_863_283,
            false,
            1,
            [(true, 0x1, -20), (true, 0x1, -21), (true, 0x1, -20)],
        ),
        (
            X40,
            11_863_283,
            false,
            2,
            [(true, 0x3, -22), (true, 0x3, -22), (true, 0x2, -21)],
        ),
        (
            X40,
            11_863_283,
            true,
            1,
            [(true, 0x1, -26), (true, 0x1, -27), (true, 0x1, -26)],
        ),
        (
            X40,
            11_863_283,
            true,
            2,
            [(true, 0x3, -28), (true, 0x3, -28), (true, 0x2, -27)],
        ),
        (
            X40,
            16_777_215,
            false,
            1,
            [(true, 0x1, -22), (true, 0x1, -22), (true, 0x1, -21)],
        ),
        (
            X40,
            16_777_215,
            false,
            2,
            [(true, 0x2, -23), (true, 0x2, -23), (true, 0x3, -23)],
        ),
        (
            X40,
            16_777_215,
            true,
            1,
            [(true, 0x1, -21), (true, 0x1, -21), (true, 0x1, -20)],
        ),
        (
            X40,
            16_777_215,
            true,
            2,
            [(true, 0x3, -22), (true, 0x2, -22), (true, 0x3, -22)],
        ),
    ];
    let mut bad = Vec::new();
    for (x, n, neg, p, golds) in rows {
        for (rm, (s, m, e)) in [R::ToEven, R::Up, R::Down].into_iter().zip(golds) {
            let tag = format!("x={x} n={n} neg={neg} p={p} {rm:?}");
            match y(x, n, neg, p, rm, 30) {
                Some(v) if v.compare(&val(s, 0, m, e)) == Some(0) => {}
                Some(v) => bad.push(format!("{tag}: got {}", show(&v))),
                None => bad.push(format!("{tag}: over 30 s")),
            }
        }
    }
    assert!(bad.is_empty(), "{} wrong: {bad:?}", bad.len());
}

/// p = 1: ceil(r) = 129 at x = 2^40 (n = 16777216) is past the 128-bit inner gate, and the series guard is 1.5 2^40 bits:
/// refused at once, both signs.
#[test]
fn small_precision_past_the_inner_gate_refuses() {
    let mut bad = Vec::new();
    for neg in [false, true] {
        match y(X40, 16_777_216, neg, 1, R::ToEven, 5) {
            Some(v) if v.is_nan() => {}
            Some(v) => bad.push(format!("neg={neg}: got {}", show(&v))),
            None => bad.push(format!("neg={neg}: over 5 s")),
        }
    }
    assert!(bad.is_empty(), "{} wrong: {bad:?}", bad.len());
}

/// The 32-bit precision tier: p = 2^24 is accepted, 2^24 + 1, 2^32 - 1 and 2^32 are refused with InvalidArgument at
/// once, both signs of nu. Y_{1/2}(2^40) at p = 2^24 is on the Hankel path but did not finish in 1800 s (cos at 2^24
/// bits; maxrss 668 MB, log 2026-12-14/0554-zfceil-byp-big.log), so only check that it is not refused within 3 s.
#[test]
fn precision_tier_2_pow_24() {
    let mut bad = Vec::new();
    for p in [(1usize << 24) + 1, (1 << 32) - 1, 1 << 32] {
        for neg in [false, true] {
            match y(X40, 0, neg, p, R::ToEven, 5) {
                Some(v) if v.is_nan() && v.err() == Some(Error::InvalidArgument) => {}
                Some(v) => bad.push(format!("p={p} neg={neg}: got {}", show(&v))),
                None => bad.push(format!("p={p} neg={neg}: over 5 s")),
            }
        }
    }
    for neg in [false, true] {
        if let Some(v) = y(X40, 0, neg, 1 << 24, R::ToEven, 3) {
            if v.is_nan() {
                bad.push(format!("p=2^24 neg={neg}: refused {}", show(&v)));
            }
        }
    }
    assert!(bad.is_empty(), "{} wrong: {bad:?}", bad.len());
}
