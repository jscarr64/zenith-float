//! struve_h tiny-z edge rows (ww/struve-underflow-edges.md). The expected values come from mpmath 1.3.0 struveh at
//! 400 bits with z = min_positive(64) = 2^(-2^62-63), rounded by mpf_pos per mode (ww/struve-tiny-gold.py). Underflow and overflow follow
//! catalog.rs kelvin_underflow and kelvin_overflow: past the range, signed min_positive when the mode rounds
//! away from zero, else a signed zero; +-inf, or +-max_value toward zero.

use std::ops::Neg;
use zenith_float_num::{Consts, ExactNum, RoundingMode as R};

const E0: i64 = -1537228672809129300;
const RMS: [R; 3] = [R::ToEven, R::Up, R::Down];

fn q(n: i64, d: u8) -> ExactNum {
    let a = ExactNum::from_u64(n.unsigned_abs(), 64).div(&ExactNum::from_u8(d, 64), 64, R::ToEven);
    if n < 0 {
        a.neg()
    } else {
        a
    }
}
fn p2(e: i64) -> ExactNum {
    ExactNum::from_u8(1, 64).ldexp(e, 64, R::ToEven)
}
fn mp() -> ExactNum {
    ExactNum::min_positive(64)
}
fn num(man: u128, ex: i64, p: usize) -> ExactNum {
    let hi = ExactNum::from_u64((man >> 64) as u64, p.max(128)).ldexp(64, p.max(128), R::ToEven);
    hi.add(
        &ExactNum::from_u64(man as u64, p.max(128)),
        p.max(128),
        R::ToEven,
    )
    .ldexp(ex, p.max(128), R::ToEven)
}

#[derive(Clone, Copy, Debug)]
enum W {
    Zero(bool),
    MinPos(bool),
    Inf(bool),
    Max(bool),
}

fn check(lab: &str, got: &ExactNum, w: W, p: usize, bad: &mut Vec<String>) {
    let ok = match w {
        W::Zero(neg) => got.is_zero() && got.is_negative() == neg && !got.is_nan(),
        W::MinPos(neg) => {
            let m = if neg { ExactNum::min_positive(p).neg() } else { ExactNum::min_positive(p) };
            !got.is_nan() && got.compare(&m) == Some(0)
        }
        W::Inf(neg) => got.is_inf() && got.is_negative() == neg,
        W::Max(neg) => {
            let m = if neg { ExactNum::max_value(p).neg() } else { ExactNum::max_value(p) };
            !got.is_nan() && got.compare(&m) == Some(0)
        }
    };
    if !ok {
        bad.push(format!("{lab}: want {w:?}, got {got:?}"));
    }
}

/// Rows 1-8 and 11-19 at p = 64. Each entry: label, z, nu, and the expected result for ToEven, Up and Down.
#[test]
fn struve_h_tiny_z_extremes_follow_the_underflow_convention() -> Result<(), zenith_float_num::Error>
{
    let mut cc = Consts::new()?;
    use W::*;
    let uf = [Zero(false), MinPos(false), Zero(false)];
    let rows: Vec<(&str, ExactNum, ExactNum, [W; 3])> = vec![
        (
            "1 z=+0 nu=2",
            ExactNum::from_u8(0, 64),
            q(2, 1),
            [Zero(false); 3],
        ),
        (
            "2 z=-0 nu=2",
            ExactNum::from_u8(0, 64).neg(),
            q(2, 1),
            [Zero(true); 3],
        ),
        ("3 z=minpos nu=2", mp(), q(2, 1), uf),
        (
            "4 z=-minpos nu=2",
            mp().neg(),
            q(2, 1),
            [Zero(true), Zero(true), MinPos(true)],
        ),
        (
            "5 z=minpos nu=0 (0.6366 minpos)",
            mp(),
            q(0, 1),
            [MinPos(false), MinPos(false), Zero(false)],
        ),
        (
            "6 z=-minpos nu=0 (-0.6366 minpos)",
            mp().neg(),
            q(0, 1),
            [MinPos(true), Zero(true), MinPos(true)],
        ),
        ("7 z=minpos nu=1", mp(), q(1, 1), uf),
        ("8 z=-minpos nu=1 (H_1 even)", mp().neg(), q(1, 1), uf),
        ("11 z=minpos nu=1/2", mp(), q(1, 2), uf),
        (
            "12 z=minpos nu=-3/2 (t1 < 0; mpmath H(-3/2; 1e-10) = -2.66e-16)",
            mp(),
            q(-3, 2),
            [Zero(true), Zero(true), MinPos(true)],
        ),
        ("13 z=minpos nu=-5/2", mp(), q(-5, 2), uf),
        (
            "14 z=minpos nu=-2 (overflow)",
            mp(),
            q(-2, 1),
            [Inf(true), Max(true), Inf(true)],
        ),
        ("15 z=minpos nu=2^58", mp(), p2(58), uf),
        ("16 z=1 nu=2^58", ExactNum::from_u8(1, 64), p2(58), uf),
        (
            "17 z=1 nu=2^(2^62-70)",
            ExactNum::from_u8(1, 64),
            p2((1i64 << 62) - 70),
            uf,
        ),
        (
            "18 z=2^(E0-22) nu=2 (0.0849 minpos)",
            p2(E0 - 22),
            q(2, 1),
            uf,
        ),
        (
            "19 z=2^(E0-21) nu=2 (0.679 minpos)",
            p2(E0 - 21),
            q(2, 1),
            [MinPos(false), MinPos(false), Zero(false)],
        ),
    ];
    let mut bad = Vec::new();
    for (lab, z, nu, want) in &rows {
        if lab.starts_with("2 ") {
            assert!(
                z.is_zero() && z.is_negative(),
                "row 2 input must be a real -0"
            );
        }
        for (rm, w) in RMS.iter().zip(want) {
            let got = z.struve_h(nu, 64, *rm, &mut cc);
            check(&format!("{lab} {rm:?}"), &got, *w, 64, &mut bad);
        }
    }
    assert!(bad.is_empty(), "{} wrong:\n{}", bad.len(), bad.join("\n"));
    Ok(())
}

/// Rows 9, 10, 20 and the z = -minpos twin of row 9: normal results, at p = 64 and 128, against mpmath.
#[test]
fn struve_h_tiny_z_normal_results_match_mpmath() -> Result<(), zenith_float_num::Error> {
    let mut cc = Consts::new()?;
    let gold: [(&str, usize, R, bool, u128, i64); 24] = [
        ("m1", 64, R::ToEven, false, 5871781006564002453u128, -63),
        ("m1", 64, R::Up, false, 5871781006564002453u128, -63),
        ("m1", 64, R::Down, false, 11743562013128004905u128, -64),
        (
            "mhalf",
            64,
            R::ToEven,
            false,
            10407460856758233229u128,
            -2305843009213694047,
        ),
        (
            "mhalf",
            64,
            R::Up,
            false,
            5203730428379116615u128,
            -2305843009213694046,
        ),
        (
            "mhalf",
            64,
            R::Down,
            false,
            10407460856758233229u128,
            -2305843009213694047,
        ),
        (
            "e0p1",
            64,
            R::ToEven,
            false,
            6263233073668269283u128,
            -4611686018427387964,
        ),
        (
            "e0p1",
            64,
            R::Up,
            false,
            12526466147336538567u128,
            -4611686018427387965,
        ),
        (
            "e0p1",
            64,
            R::Down,
            false,
            6263233073668269283u128,
            -4611686018427387964,
        ),
        ("nm1", 64, R::ToEven, false, 5871781006564002453u128, -63),
        ("nm1", 64, R::Up, false, 5871781006564002453u128, -63),
        ("nm1", 64, R::Down, false, 11743562013128004905u128, -64),
        (
            "m1",
            128,
            R::ToEven,
            false,
            216630482969909636093804454941121895873u128,
            -128,
        ),
        (
            "m1",
            128,
            R::Up,
            false,
            216630482969909636093804454941121895873u128,
            -128,
        ),
        (
            "m1",
            128,
            R::Down,
            false,
            3384851296404838063965694608455029623u128,
            -122,
        ),
        (
            "mhalf",
            128,
            R::ToEven,
            false,
            47995941720442267872144820931791925457u128,
            -2305843009213694109,
        ),
        (
            "mhalf",
            128,
            R::Up,
            false,
            191983766881769071488579283727167701829u128,
            -2305843009213694111,
        ),
        (
            "mhalf",
            128,
            R::Down,
            false,
            47995941720442267872144820931791925457u128,
            -2305843009213694109,
        ),
        (
            "e0p1",
            128,
            R::ToEven,
            false,
            115536257583951805916695709301931677799u128,
            -4611686018427388028,
        ),
        (
            "e0p1",
            128,
            R::Up,
            false,
            115536257583951805916695709301931677799u128,
            -4611686018427388028,
        ),
        (
            "e0p1",
            128,
            R::Down,
            false,
            231072515167903611833391418603863355597u128,
            -4611686018427388029,
        ),
        (
            "nm1",
            128,
            R::ToEven,
            false,
            216630482969909636093804454941121895873u128,
            -128,
        ),
        (
            "nm1",
            128,
            R::Up,
            false,
            216630482969909636093804454941121895873u128,
            -128,
        ),
        (
            "nm1",
            128,
            R::Down,
            false,
            3384851296404838063965694608455029623u128,
            -122,
        ),
    ];
    let mut bad = Vec::new();
    for (lab, p, rm, neg, man, ex) in gold {
        let (z, nu) = match lab {
            "m1" => (mp(), q(-1, 1)),
            "mhalf" => (mp(), q(-1, 2)),
            "e0p1" => (p2(E0 + 1), q(2, 1)),
            _ => (mp().neg(), q(-1, 1)),
        };
        let got = z.struve_h(&nu, p, rm, &mut cc);
        let w = num(man, ex, p);
        let w = if neg { w.neg() } else { w };
        if got.is_nan() || got.compare(&w) != Some(0) {
            bad.push(format!("{lab} p={p} {rm:?}: got {got:?} want {w:?}"));
        }
    }
    assert!(bad.is_empty(), "{} wrong:\n{}", bad.len(), bad.join("\n"));
    Ok(())
}

/// Precision tiers: p = 128 for rows 3 and 5; p = 2^24 + 1, 2^32 - 1 and 2^32 are refused with InvalidArgument.
#[test]
fn struve_h_tiny_z_precision_tiers() -> Result<(), zenith_float_num::Error> {
    let mut cc = Consts::new()?;
    let mut bad = Vec::new();
    let g = mp().struve_h(&q(2, 1), 128, R::Up, &mut cc);
    check("3 p=128 Up", &g, W::MinPos(false), 128, &mut bad);
    // At p = 128 the bottom binade is wider, so H_0(min_positive(64)) = (2/pi)(1 - delta) min_positive(64) is a
    // gradual-underflow value with 64 usable bits: mpmath (2/pi) rounded to 64 bits, times 2^(-2^62-63).
    let g = mp().struve_h(&q(0, 1), 128, R::ToEven, &mut cc);
    let w = num(11743562013128004906, -4611686018427388031, 128);
    if g.is_nan() || g.compare(&w) != Some(0) {
        bad.push(format!("5 p=128 ToEven: got {g:?} want {w:?}"));
    }
    for p in [(1usize << 24) + 1, (1usize << 32) - 1, 1usize << 32] {
        let g = mp().struve_h(&q(-1, 1), p, R::ToEven, &mut cc);
        if !(g.is_nan() && format!("{g:?}").contains("InvalidArgument")) {
            bad.push(format!("p={p}: want NaN(InvalidArgument), got {g:?}"));
        }
    }
    assert!(bad.is_empty(), "{} wrong:\n{}", bad.len(), bad.join("\n"));
    Ok(())
}

/// p = 1 (the smallest p): rows 9, 10, 20 against mpmath rounded to 1 bit.
#[test]
fn struve_h_tiny_z_p1() -> Result<(), zenith_float_num::Error> {
    let mut cc = Consts::new()?;
    let gold: [(&str, usize, R, bool, u128, i64); 12] = [
        ("m1", 1, R::ToEven, false, 1u128, -1),
        ("m1", 1, R::Up, false, 1u128, 0),
        ("m1", 1, R::Down, false, 1u128, -1),
        ("mhalf", 1, R::ToEven, false, 1u128, -2305843009213693984),
        ("mhalf", 1, R::Up, false, 1u128, -2305843009213693983),
        ("mhalf", 1, R::Down, false, 1u128, -2305843009213693984),
        ("e0p1", 1, R::ToEven, false, 1u128, -4611686018427387902),
        ("e0p1", 1, R::Up, false, 1u128, -4611686018427387901),
        ("e0p1", 1, R::Down, false, 1u128, -4611686018427387902),
        ("nm1", 1, R::ToEven, false, 1u128, -1),
        ("nm1", 1, R::Up, false, 1u128, 0),
        ("nm1", 1, R::Down, false, 1u128, -1),
    ];
    let mut bad = Vec::new();
    for (lab, p, rm, neg, man, ex) in gold {
        let (z, nu) = match lab {
            "m1" => (mp(), q(-1, 1)),
            "mhalf" => (mp(), q(-1, 2)),
            "e0p1" => (p2(E0 + 1), q(2, 1)),
            _ => (mp().neg(), q(-1, 1)),
        };
        let got = z.struve_h(&nu, p, rm, &mut cc);
        let w = num(man, ex, 64);
        let w = if neg { w.neg() } else { w };
        if got.is_nan() || got.compare(&w) != Some(0) {
            bad.push(format!("{lab} p={p} {rm:?}: got {got:?} want {w:?}"));
        }
    }
    assert!(bad.is_empty(), "{} wrong:\n{}", bad.len(), bad.join("\n"));
    Ok(())
}

/// p = 2^24 (MAX_PRECISION), a non-shortcut tiny-z input (row 9, H_{-1}(minpos) = 2/pi (1 - delta)). Run explicitly
/// (ignored by default) under popslot for wall time and peak RSS; checks the leading 64 bits against mpmath.
/// Set ZF_STRUVE_TINY_HEAVY=1 to run it; unset or empty, it skips with a visible SKIP line and runs nothing,
/// so the gate's --ignored stage does not run it ungated.
#[test]
#[ignore = "heavy: struve_h H_-1(minpos) at p = 2^24; set ZF_STRUVE_TINY_HEAVY=1, run under popslot"]
fn struve_h_tiny_z_p2_24() -> Result<(), String> {
    match std::env::var("ZF_STRUVE_TINY_HEAVY") {
        Ok(v) if !v.is_empty() => {}
        Ok(_) | Err(std::env::VarError::NotPresent) => {
            println!("SKIP struve_h_tiny_z_p2_24: ZF_STRUVE_TINY_HEAVY unset, nothing run");
            return Ok(());
        }
        Err(std::env::VarError::NotUnicode(v)) => {
            return Err(format!("ZF_STRUVE_TINY_HEAVY is not unicode: {v:?}"))
        }
    }
    let mut cc = Consts::new().map_err(|e| format!("{e:?}"))?;
    let t = std::time::Instant::now();
    let g = mp().struve_h(&q(-1, 1), 1 << 24, R::ToEven, &mut cc);
    eprintln!("p=2^24 H_-1(minpos): {:.1} s", t.elapsed().as_secs_f64());
    let nan = g.is_nan();
    let g64 = g.add(&ExactNum::from_u8(0, 64), 64, R::ToEven);
    let w = num(5871781006564002453, -63, 64);
    assert!(!nan && g64.compare(&w) == Some(0), "got {g64:?}");
    Ok(())
}

/// Rusty round 3 rows: the leading term alone is wrong here (nu near the poles, z not tiny), so these must not take
/// the tiny-z path; plus struve_h(1; 1000) = 4.13571019583e-2871 and struve_h(1; 2^61), a true underflow
/// (log2 about -1.396e20). mpmath 1.3.0 at 600 bits (ww/struve-rusty-gold.py).
#[test]
fn struve_h_rusty_round3_rows() -> Result<(), zenith_float_num::Error> {
    let mut cc = Consts::new()?;
    let gold: [(&str, R, bool, u128, i64); 15] = [
        ("rk1", R::ToEven, false, 11088907122448204445u128, -75),
        ("rk1", R::Up, false, 5544453561224102223u128, -74),
        ("rk1", R::Down, false, 11088907122448204445u128, -75),
        ("rk2", R::ToEven, true, 6927472180753316297u128, -69),
        ("rk2", R::Up, true, 13854944361506632593u128, -70),
        ("rk2", R::Down, true, 6927472180753316297u128, -69),
        ("rk3", R::ToEven, true, 3876248248286510021u128, -64),
        ("rk3", R::Up, true, 15504992993146040083u128, -66),
        ("rk3", R::Down, true, 3876248248286510021u128, -64),
        ("rk4", R::ToEven, false, 6605644272266670831u128, -64),
        ("rk4", R::Up, false, 6605644272266670831u128, -64),
        ("rk4", R::Down, false, 13211288544533341661u128, -65),
        ("b1000", R::ToEven, false, 15976383509269557707u128, -9599),
        ("b1000", R::Up, false, 15976383509269557707u128, -9599),
        ("b1000", R::Down, false, 7988191754634778853u128, -9598),
    ];
    let mut bad = Vec::new();
    for (lab, rm, neg, man, ex) in gold {
        let (z, nu) = match lab {
            "rk1" => (q(1, 8), q(-5, 2).add(&p2(-80), 128, R::ToEven)),
            "rk2" => (q(1, 8), q(-3, 2).add(&p2(-80).neg(), 128, R::ToEven)),
            "rk3" => (q(3, 1), q(-7, 2).add(&p2(-40), 128, R::ToEven)),
            "rk4" => (q(5, 1), q(-9, 4)),
            _ => (q(1, 1), q(1000, 1)),
        };
        let got = z.struve_h(&nu, 64, rm, &mut cc);
        let w = num(man, ex, 64);
        let w = if neg { w.neg() } else { w };
        if got.is_nan() || got.compare(&w) != Some(0) {
            bad.push(format!("{lab} {rm:?}: got {got:?} want {w:?}"));
        }
    }
    for (rm, w) in RMS
        .iter()
        .zip([W::Zero(false), W::MinPos(false), W::Zero(false)])
    {
        let got = q(1, 1).struve_h(&p2(61), 64, *rm, &mut cc);
        check(&format!("z=1 nu=2^61 {rm:?}"), &got, w, 64, &mut bad);
    }
    assert!(bad.is_empty(), "{} wrong:\n{}", bad.len(), bad.join("\n"));
    Ok(())
}
