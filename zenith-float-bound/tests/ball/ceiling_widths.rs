//! Working widths above the ceiling (lead 2026-12-08 11:00 CT): `MAX_PRECISION` is a legal precision, and an operation
//! called at or just below it works a few guard bits wider, as on main 41578f75 (where the ceiling was `2^60 - 1`).
//! Those widths are internal: they are never refused and never capped, so every result here is bit-identical to main's.
//! Each pin is the FNV-1a hash of the result's raw parts as main 41578f75 computes them (`ww/pins-main-41578f75.txt`).
//! COVERS: CBall::div, bridge::constant_ball, Ball::powi, Ball::hypot, BallMat::lu, BallLu::det, BallLu::solve,
//! BallMat::matvec, BallVec::dot, BallMat::qr, Ball::contains

use zenith_float_bound::array::{BallMat, BallVec};
use zenith_float_bound::ball::Ball;
use zenith_float_bound::bridge::{constant_ball, Constant};
use zenith_float_bound::cball::CBall;
use zenith_float_bound::enclosure::Enclosure;
use zenith_float_bound::error::BoundError;
use zenith_float_bound::mag::Mag;
use zenith_float_num::{Consts, ExactNum, RawKind, RoundingMode};

/// `2^24`, written out so the same file runs on main, whose `MAX_PRECISION` is `2^60 - 1`.
const CEIL: usize = 1 << 24;
const PRECS: [usize; 3] = [CEIL, CEIL - 1, CEIL - 16];

fn fnv(s: &str) -> u64 {
    s.bytes().fold(0xcbf2_9ce4_8422_2325, |h, b| {
        (h ^ u64::from(b)).wrapping_mul(0x0100_0000_01b3)
    })
}

fn enc(x: &ExactNum) -> String {
    let r = x.as_raw_parts();
    match r.kind {
        RawKind::Finite => {
            let w: Vec<String> = r.words.iter().map(|w| format!("{w:x}")).collect();
            format!(
                "F:{}:{}:{}:{}",
                u8::from(r.negative),
                r.exponent,
                r.precision,
                w.join(",")
            )
        }
        RawKind::Zero => "Z".to_string(),
        RawKind::Inf | RawKind::NaN => format!("X:{:?}", r.kind),
    }
}

fn enc_ball(b: &Ball) -> String {
    let rad = b
        .rad()
        .to_exact_num()
        .map_or_else(|_| "INF".to_string(), |r| enc(&r));
    format!("{}|{rad}|{}", enc(b.mid()), b.prec())
}

fn digest_of(b: &Ball) -> String {
    format!("{:016x}", fnv(&enc_ball(b)))
}

fn digest(b: &Result<Ball, BoundError>) -> String {
    match b {
        Ok(b) => digest_of(b),
        Err(e) => format!("ERR {e:?}"),
    }
}

/// The digest of entry `i` of a result vector (or a note that it is missing).
fn entry(v: Option<&Ball>, what: &str) -> String {
    v.map_or_else(|| format!("MISSING {what}"), digest_of)
}

/// `n / d` at `p` bits, nearest.
fn q(n: u8, d: u8, p: usize) -> ExactNum {
    ExactNum::from_u8(n, p).div(&ExactNum::from_u8(d, p), p, RoundingMode::ToEven)
}

fn exact(n: u8, d: u8, p: usize) -> Result<Ball, String> {
    Ball::exact(q(n, d, p), p).map_err(|e| format!("exact {n}/{d} at {p}: {e:?}"))
}

/// `1/3 + 2/7` rounded at `p`: a ball with a one-ulp radius, so guard bits show in the result.
fn fat(p: usize) -> Result<Ball, String> {
    exact(1, 3, p)?
        .add(&exact(2, 7, p)?, p)
        .map_err(|e| format!("fat at {p}: {e:?}"))
}

/// Compares `got` (label, digest) rows with main's pins; lists every mismatch.
fn check(got: &[(String, String)], pins: &[(&str, &str)]) -> Result<(), String> {
    let bad: Vec<String> = got
        .iter()
        .filter(|(l, d)| pins.iter().find(|(pl, _)| pl == l).map(|(_, pd)| pd) != Some(&d.as_str()))
        .map(|(l, d)| format!("(\"{l}\", \"{d}\")"))
        .collect();
    if bad.is_empty() && got.len() == pins.len() {
        Ok(())
    } else {
        Err(format!(
            "{} of {} differ from main; got: {}",
            bad.len(),
            got.len(),
            bad.join(", ")
        ))
    }
}

#[test]
fn complex_div_at_the_ceiling_matches_main() -> Result<(), String> {
    let mut got = Vec::new();
    for p in PRECS {
        let z = CBall::new(exact(1, 3, p)?, exact(2, 7, p)?).map_err(|e| format!("{e:?}"))?;
        let w = CBall::new(exact(2, 7, p)?, exact(1, 3, p)?).map_err(|e| format!("{e:?}"))?;
        match z.div(&w, p) {
            Ok(c) => {
                got.push((format!("cdiv.re@{p}"), digest_of(c.re())));
                got.push((format!("cdiv.im@{p}"), digest_of(c.im())));
            }
            Err(e) => got.push((format!("cdiv@{p}"), format!("ERR {e:?}"))),
        }
    }
    check(&got, &PINS_CDIV)
}

#[test]
fn constant_balls_at_the_ceiling_match_main() -> Result<(), String> {
    let mut cc = Consts::new().map_err(|e| format!("{e:?}"))?;
    let mut got = Vec::new();
    for p in PRECS {
        for (name, c) in [("pi", Constant::Pi), ("e", Constant::E)] {
            got.push((
                format!("{name}@{p}"),
                digest(&constant_ball(&mut cc, &c, p)),
            ));
        }
    }
    check(&got, &PINS_CONST)
}

/// One precision of the real-ball rows. The three precisions sequential in one test were a
/// straggler of the debug gate (logs4, ee9c19d0: ball 932 s, this and the matrix test still
/// running after the other 22 tests finished); split by precision, RUST_TEST_THREADS=4 runs
/// them in parallel. Every row and pin still runs.
fn real_ball_guard_widths_at_the_ceiling_match_main(part: usize) -> Result<(), String> {
    let mut got = Vec::new();
    for p in PRECS
        .into_iter()
        .enumerate()
        .filter(|(i, _)| *i == part)
        .map(|(_, p)| p)
    {
        got.push((format!("powi7@{p}"), digest(&fat(p)?.powi(7, p))));
        got.push((
            format!("hypot@{p}"),
            digest(&fat(p)?.hypot(&exact(2, 7, p)?, p)),
        ));
        let x = q(1, 3, p);
        got.push((
            format!("contains@{p}"),
            format!("{:?}", fat(p)?.contains(&x)),
        ));
    }
    check(&got, PINS_REAL.get(part * 3..part * 3 + 3).unwrap_or(&[]))
}

/// One precision of the matrix rows; split by precision for the same straggler reason as
/// `real_ball_guard_widths_at_the_ceiling_match_main` above. Every row and pin still runs.
fn matrix_guard_widths_at_the_ceiling_match_main(part: usize) -> Result<(), String> {
    let mut got = Vec::new();
    for p in PRECS
        .into_iter()
        .enumerate()
        .filter(|(i, _)| *i == part)
        .map(|(_, p)| p)
    {
        let m = || -> Result<BallMat, String> {
            BallMat::from_balls(
                2,
                2,
                vec![fat(p)?, exact(2, 7, p)?, exact(2, 7, p)?, exact(1, 3, p)?],
            )
            .map_err(|e| format!("{e:?}"))
        };
        let v = || -> Result<BallVec, String> {
            Ok(BallVec::from_balls(vec![fat(p)?, exact(2, 7, p)?]))
        };
        got.push((format!("dot@{p}"), digest(&v()?.dot(&v()?, p))));
        let mv = m()?
            .matvec(&v()?, p)
            .map_err(|e| format!("matvec {p}: {e:?}"))?;
        for i in 0..2 {
            got.push((format!("matvec{i}@{p}"), entry(mv.get(i), "matvec")));
        }
        let lu = m()?.lu(p).map_err(|e| format!("lu {p}: {e:?}"))?;
        got.push((format!("det@{p}"), digest(&lu.det(p))));
        let s = lu
            .solve(&v()?, p)
            .map_err(|e| format!("solve {p}: {e:?}"))?;
        for i in 0..2 {
            got.push((format!("solve{i}@{p}"), entry(s.get(i), "solve")));
        }
        let qr = m()?.qr(p).map_err(|e| format!("qr {p}: {e:?}"))?;
        got.push((format!("qr.r00@{p}"), entry(qr.r().get(0, 0), "r00")));
        got.push((format!("qr.r11@{p}"), entry(qr.r().get(1, 1), "r11")));
    }
    check(&got, PINS_MATRIX.get(part * 8..part * 8 + 8).unwrap_or(&[]))
}

#[test]
fn real_ball_guard_widths_at_the_ceiling_match_main_0() -> Result<(), String> {
    real_ball_guard_widths_at_the_ceiling_match_main(0)
}

#[test]
fn real_ball_guard_widths_at_the_ceiling_match_main_1() -> Result<(), String> {
    real_ball_guard_widths_at_the_ceiling_match_main(1)
}

#[test]
fn real_ball_guard_widths_at_the_ceiling_match_main_2() -> Result<(), String> {
    real_ball_guard_widths_at_the_ceiling_match_main(2)
}

#[test]
fn matrix_guard_widths_at_the_ceiling_match_main_0() -> Result<(), String> {
    matrix_guard_widths_at_the_ceiling_match_main(0)
}

#[test]
fn matrix_guard_widths_at_the_ceiling_match_main_1() -> Result<(), String> {
    matrix_guard_widths_at_the_ceiling_match_main(1)
}

#[test]
fn matrix_guard_widths_at_the_ceiling_match_main_2() -> Result<(), String> {
    matrix_guard_widths_at_the_ceiling_match_main(2)
}

/// `2^e`, exact.
fn pow2(e: i64) -> ExactNum {
    ExactNum::from(1i64).ldexp(e, 64, RoundingMode::None)
}

fn exp_of(p: usize) -> Result<i64, String> {
    i64::try_from(p).map_err(|e| format!("{e}"))
}

/// `hypot(1 + 2^-p, b)` with `b^2 = 4·2^-p` (even `p`) or `2·2^-p` (odd `p`): the lower and
/// upper endpoints of `|1 + 2^-p|`
/// are `1` and `1 + 2^-(p-1)` at `p` bits but exact at `p + 64`, and `b` puts the exact hypot more than one ulp past
/// `hypot(1, b)`, so a guard width capped at `p` moves both endpoints by a grid point (red on 61389002).
#[test]
fn hypot_guard_width_at_the_ceiling_matches_main() -> Result<(), String> {
    let mut got = Vec::new();
    for p in PRECS {
        let e = exp_of(p)?;
        let k = if p % 2 == 0 { (e - 2) / 2 } else { (e - 1) / 2 };
        let x = Ball::exact(ExactNum::from(1i64).add_full_prec(&pow2(-e)), p)
            .map_err(|e| format!("{e:?}"))?;
        let y = Ball::exact(pow2(-k), p).map_err(|e| format!("{e:?}"))?;
        got.push((format!("hypot_wide@{p}"), digest(&x.hypot(&y, p))));
    }
    check(&got, &PINS_HYPOT)
}

/// `m ± 2^-(p+19)` with `m = 1/3` at `p` bits contains `x = m + 2^-(p+21)`, which has more than `MAX_PRECISION` bits:
/// `contains` forms `m - x` at the wider operand's precision plus 128 guard bits, where it is exact. Capped at
/// `MAX_PRECISION`, the lower endpoint of `m - x` rounds out to `-2^-(MAX+1)`, past the radius, and the exact radius
/// turns that into a wrong `False` (red on 61389002).
#[test]
fn contains_guard_width_at_the_ceiling_matches_main() -> Result<(), String> {
    let mut got = Vec::new();
    for p in PRECS {
        let e = exp_of(p)?;
        let rad = Mag::from_exact_num(&pow2(-e - 19));
        let b = Ball::from_mid_rad(q(1, 3, p), rad, p).map_err(|e| format!("{e:?}"))?;
        let x = q(1, 3, p).add_full_prec(&pow2(-e - 21));
        got.push((
            format!("contains_wide@{p}"),
            format!("{:?}", b.contains(&x)),
        ));
    }
    check(&got, &PINS_CONTAINS)
}

/// `z / w` with `Re w = 2/7 + 2^-(p+40) ± 2^-(p+10)`: the midpoint carries more than `MAX_PRECISION` bits, and
/// `acb_inv` scales it by `2^-k` at the midpoint's own width, which the public `Ball::mul_2exp` refuses above
/// `MAX_PRECISION` (red on 61389002).
#[test]
fn complex_div_by_a_wide_midpoint_at_the_ceiling_matches_main() -> Result<(), String> {
    let mut got = Vec::new();
    for p in PRECS {
        let e = exp_of(p)?;
        let re = Ball::from_mid_rad(
            q(2, 7, p).add_full_prec(&pow2(-e - 40)),
            Mag::from_exact_num(&pow2(-e - 10)),
            p,
        )
        .map_err(|e| format!("{e:?}"))?;
        let z = CBall::new(exact(1, 3, p)?, exact(2, 7, p)?).map_err(|e| format!("{e:?}"))?;
        let w = CBall::new(re, exact(1, 3, p)?).map_err(|e| format!("{e:?}"))?;
        match z.div(&w, p) {
            Ok(c) => {
                got.push((format!("cdiv_wide.re@{p}"), digest_of(c.re())));
                got.push((format!("cdiv_wide.im@{p}"), digest_of(c.im())));
            }
            Err(e) => got.push((format!("cdiv_wide@{p}"), format!("ERR {e:?}"))),
        }
    }
    check(&got, &PINS_CDIV_WIDE)
}

/// `z / w` with `Re w = 3/4` (exact, flag clear) and `Im w = 1/3` rounded at `p` (its inexact
/// flag is set): `mul_full_prec`
/// carries a factor's flag into its square, so `acb_inv_scaled` sees `aa.inexact() = false`, `bb.inexact() = true`, and
/// `lost` must be `||` of the two (an instrumented run prints both flags). It also covers an underflowing square: the
/// flag, not the exponent, is what carries the loss, because `mul_full_prec` does not flag an out-of-range product.
#[test]
fn complex_div_with_one_inexact_part_matches_main() -> Result<(), String> {
    let mut got = Vec::new();
    for p in [64usize, 256] {
        let re = ExactNum::from_u8(3, p).ldexp(-2, p, RoundingMode::None);
        let z = CBall::new(exact(1, 3, p)?, exact(2, 7, p)?).map_err(|e| format!("{e:?}"))?;
        let w = CBall::new(
            Ball::exact(re, p).map_err(|e| format!("{e:?}"))?,
            Ball::exact(q(1, 3, p), p).map_err(|e| format!("{e:?}"))?,
        )
        .map_err(|e| format!("{e:?}"))?;
        match z.div(&w, p) {
            Ok(c) => {
                got.push((format!("cdiv_flag.re@{p}"), digest_of(c.re())));
                got.push((format!("cdiv_flag.im@{p}"), digest_of(c.im())));
            }
            Err(e) => got.push((format!("cdiv_flag@{p}"), format!("ERR {e:?}"))),
        }
    }
    check(&got, &PINS_CDIV_FLAG)
}

/// Red on 61389002: the four pins at MAX and MAX - 1 (`hprec = prec + 3 > MAX_PRECISION` was refused). Regression
/// pins (not red): `cdiv.re` / `cdiv.im` at MAX - 16, where `hprec = MAX - 13` and the midpoints' width is `2^24`,
/// so 61389002 already computed at the same widths (proof: EDGE B2).
const PINS_CDIV: [(&str, &str); 6] = [
    ("cdiv.re@16777216", "f7454fda94556e35"),
    ("cdiv.im@16777216", "6dcf0f0e3d500665"),
    ("cdiv.re@16777215", "9d2ba7427c0c5d6a"),
    ("cdiv.im@16777215", "b8cbee0d843a1ff1"),
    ("cdiv.re@16777200", "9e7473d25298def9"),
    ("cdiv.im@16777200", "9f809398315b9ef3"),
];
/// Red on 61389002: `pi` and `e` at MAX (`wide = prec + 1 > MAX_PRECISION` was refused). Regression pins (not red): the
/// four at MAX - 1 and MAX - 16, where `wide <= MAX_PRECISION` (proof: EDGE B2).
const PINS_CONST: [(&str, &str); 6] = [
    ("pi@16777216", "fa573a23ed30beba"),
    ("e@16777216", "44356c6112dc05a8"),
    ("pi@16777215", "664090847c543cd8"),
    ("e@16777215", "8a8dbfc5f7a078de"),
    ("pi@16777200", "8619dcf488655aa1"),
    ("e@16777200", "5c7abb6c7ea6f753"),
];
/// Red on 61389002: the three `powi7` pins (the guard width was capped at `prec`). Regression pins (not red): the
/// `hypot` and `contains` pins on `fat(p)`, which these inputs do not show; the capped branches are red in
/// `hypot_guard_width_at_the_ceiling_matches_main` and `contains_guard_width_at_the_ceiling_matches_main`.
const PINS_REAL: [(&str, &str); 9] = [
    ("powi7@16777216", "8b42ef660373a186"),
    ("hypot@16777216", "2efc24c35b56c071"),
    ("contains@16777216", "False"),
    ("powi7@16777215", "dfbc5de2d509e84b"),
    ("hypot@16777215", "5bfe296aab917d63"),
    ("contains@16777215", "False"),
    ("powi7@16777200", "cc997c83c28c36cf"),
    ("hypot@16777200", "d2b7aac07a905a15"),
    ("contains@16777200", "False"),
];
/// Red on 61389002: all 16 pins at MAX and MAX - 1, and `det`, `solve0`, `solve1`, `qr.r00`, `qr.r11` at MAX - 16.
/// Regression pins (not red): `dot`, `matvec0`, `matvec1` at MAX - 16, where `w = prec + 2 + 2 = MAX - 12` is under the
/// old cap (proof: EDGE B2).
const PINS_MATRIX: [(&str, &str); 24] = [
    ("dot@16777216", "5b9817677b1bc119"),
    ("matvec0@16777216", "5b9817677b1bc119"),
    ("matvec1@16777216", "1c72b760d842c180"),
    ("det@16777216", "c60e9d28a1ac99b2"),
    ("solve0@16777216", "83e3e9ea538a3bf8"),
    ("solve1@16777216", "371f657934956c2f"),
    ("qr.r00@16777216", "f377e783aff253c8"),
    ("qr.r11@16777216", "31674a762ba1a096"),
    ("dot@16777215", "1afff008e0bc8283"),
    ("matvec0@16777215", "1afff008e0bc8283"),
    ("matvec1@16777215", "9bbeba7b6d718d21"),
    ("det@16777215", "6332cf7153830d90"),
    ("solve0@16777215", "1de54149ff293470"),
    ("solve1@16777215", "1a95a8d6891e53dd"),
    ("qr.r00@16777215", "c58ef5c86421c60f"),
    ("qr.r11@16777215", "864b84ba8fdba52e"),
    ("dot@16777200", "5b30ed98e2a9e2ba"),
    ("matvec0@16777200", "5b30ed98e2a9e2ba"),
    ("matvec1@16777200", "221f65b48ecb8990"),
    ("det@16777200", "724a8ab6fc8edaa3"),
    ("solve0@16777200", "97be82646914f874"),
    ("solve1@16777200", "c0bbd53b3f00e84b"),
    ("qr.r00@16777200", "5102140005f0245d"),
    ("qr.r11@16777200", "de7fc25d8b76c553"),
];
/// All three red on 61389002.
const PINS_HYPOT: [(&str, &str); 3] = [
    ("hypot_wide@16777216", "ef970106d1b1ee9e"),
    ("hypot_wide@16777215", "d951ec4f71970ba6"),
    ("hypot_wide@16777200", "49254304dfeae5ca"),
];
/// All three red on 61389002 (a wrong `False`).
const PINS_CONTAINS: [(&str, &str); 3] = [
    ("contains_wide@16777216", "True"),
    ("contains_wide@16777215", "True"),
    ("contains_wide@16777200", "True"),
];
/// All six red on 61389002 (`InvalidArgument` from `scaled`).
const PINS_CDIV_WIDE: [(&str, &str); 6] = [
    ("cdiv_wide.re@16777216", "4301fc96a4fd4306"),
    ("cdiv_wide.im@16777216", "1a1c2dee1dc7b090"),
    ("cdiv_wide.re@16777215", "cab0069a06157eb9"),
    ("cdiv_wide.im@16777215", "187634df96f0c874"),
    ("cdiv_wide.re@16777200", "ecda53993fb9c49a"),
    ("cdiv_wide.im@16777200", "a1ca3338fe082792"),
];
/// The two ways `acb_inv_scaled`'s `inexact` is set: `lost = aa.inexact() || bb.inexact()` (a factor's flag, which
/// `mul_full_prec` reports accumulated) and `raw.inexact()` (the sum `aa + bb` rounded at `prec + 3`, per operation).
/// Case A: both squares exact and small, but `Im w` is `1/3` rounded at 8 bits, so only `lost`
/// is set (kills `||` -> `&&`
/// on `lost`). Case B: two exact flag-clear 60-bit parts whose squares do not fit `prec + 3 = 67`, so only `raw` is set
/// (kills `||` -> `&&` on `lost || raw.inexact()`). Regression pins; each mutant is checked by mutants run 5.
#[test]
fn complex_div_flag_sources_match_main() -> Result<(), String> {
    let mut got = Vec::new();
    let z = |p: usize| -> Result<CBall, String> {
        CBall::new(exact(1, 3, p)?, exact(2, 7, p)?).map_err(|e| format!("{e:?}"))
    };
    for p in [64usize, 256] {
        let w = CBall::new(
            Ball::exact(ExactNum::from_u8(3, p).ldexp(-2, p, RoundingMode::None), p)
                .map_err(|e| format!("{e:?}"))?,
            Ball::exact(q(1, 3, 8), p).map_err(|e| format!("{e:?}"))?,
        )
        .map_err(|e| format!("{e:?}"))?;
        match z(p)?.div(&w, p) {
            Ok(c) => {
                got.push((format!("cdiv_lost.re@{p}"), digest_of(c.re())));
                got.push((format!("cdiv_lost.im@{p}"), digest_of(c.im())));
            }
            Err(e) => got.push((format!("cdiv_lost@{p}"), format!("ERR {e:?}"))),
        }
    }
    let p = 64usize;
    let big = |n: i64| ExactNum::from_i64(n, p);
    let w = CBall::new(
        Ball::exact(big(0x0FFF_FFFF_FFFF_FFF1), p).map_err(|e| format!("{e:?}"))?,
        Ball::exact(big(0x0EDC_BA98_7654_3211), p).map_err(|e| format!("{e:?}"))?,
    )
    .map_err(|e| format!("{e:?}"))?;
    match z(p)?.div(&w, p) {
        Ok(c) => {
            got.push((format!("cdiv_raw.re@{p}"), digest_of(c.re())));
            got.push((format!("cdiv_raw.im@{p}"), digest_of(c.im())));
        }
        Err(e) => got.push((format!("cdiv_raw@{p}"), format!("ERR {e:?}"))),
    }
    check(&got, &PINS_CDIV_SRC)
}

/// Pinned from main: a regression pin (61389002 computes the same values), and the input that
/// kills the `||` -> `&&` mutant of `lost`.
const PINS_CDIV_FLAG: [(&str, &str); 4] = [
    ("cdiv_flag.re@64", "c0f3a9a41bebc855"),
    ("cdiv_flag.im@64", "592834001bfa49f9"),
    ("cdiv_flag.re@256", "772672cb62ec0e12"),
    ("cdiv_flag.im@256", "4252db8cf85ab713"),
];
const PINS_CDIV_SRC: [(&str, &str); 6] = [
    ("cdiv_lost.re@64", "b1674f466327b8dc"),
    ("cdiv_lost.im@64", "b64f96435597e441"),
    ("cdiv_lost.re@256", "34783241c99071c6"),
    ("cdiv_lost.im@256", "dc3b563fb99323d0"),
    ("cdiv_raw.re@64", "9c453b3f0febea9a"),
    ("cdiv_raw.im@64", "3bc1d5a12494959b"),
];
