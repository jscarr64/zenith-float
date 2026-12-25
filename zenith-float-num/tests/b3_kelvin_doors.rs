//! B3 (PR #63, Cassie): Kelvin doors (kelvin_ber/bei/ker/kei and the _nu forms, catalog.rs; kernels in catalog.rs and
//! kelvin_debye.rs) at the precision boundaries the door-to-body renames need.
//!
//! A door and its body differ only for a precision above MAX_PRECISION, so only a public call at MAX_PRECISION whose
//! kernel works wider than MAX_PRECISION can go red when a renamed site is reverted to the door.
//!
//! - p = 1 (cheap): ker, kei, ker_nu, kei_nu at x = 3/2 (nu = 1, 1/2) and kei(0) = -pi/4, against mpmath 1.3.0
//!   (ww/b3tests/gen_p1.py, team env oracle-2026-10-30), all 7 modes. Fills the p = 1 gap for ker/kei/ker_nu/kei_nu.
//!   p = 1 cannot see a reverted rename.
//! - p = MAX (cheap): exact edge values at x = 0 and x = +inf in all 7 modes. These paths run at the caller's width
//!   (round_exact calls the kernel at p itself when p is word-aligned), so they pin the door at MAX but are NOT rename
//!   kills.
//! - p = MAX (heavy, ignored, ZF_B3_KELVIN_HEAVY): kei(0) and kei_nu(0; nu = 0) = -pi/4 run kelvin_k_at_zero at
//!   work_p(MAX) = MAX + 128 bits. Reverting catalog.rs:1229 (cc.pi_body(work_p(p), ..)) or catalog.rs:1230
//!   (.ldexp_body(-2, work_p(p), ..)) to the door refuses that width and gives NaN. Cost at 2^24 bits not measured.
//! - Not covered: the x > 0 kernels (kelvin_positive, kelvin_eval branches, kelvin_debye.rs) at MAX. Their cost at
//!   2^24 bits is not measured; none is cheap.

use zenith_float_num::{Consts, Error, ExactNum, RoundingMode, INF_NEG, INF_POS, MAX_PRECISION};

const MODES: [RoundingMode; 7] = [
    RoundingMode::None,
    RoundingMode::Up,
    RoundingMode::Down,
    RoundingMode::ToZero,
    RoundingMode::FromZero,
    RoundingMode::ToEven,
    RoundingMode::ToOdd,
];

type Door = fn(&mut Consts, usize, RoundingMode) -> ExactNum;

fn q(n: u8, d: u8) -> ExactNum {
    ExactNum::from_u8(n, 64).div(&ExactNum::from_u8(d, 64), 64, RoundingMode::ToEven)
}

fn pow2(k: i64, neg: bool) -> ExactNum {
    let m = ExactNum::from_u8(1, 64).ldexp(k, 64, RoundingMode::None);
    if neg {
        -m
    } else {
        m
    }
}

fn same(a: &ExactNum, b: &ExactNum) -> bool {
    if a.is_nan() || b.is_nan() {
        return a.is_nan() && b.is_nan();
    }
    if a.is_inf() || b.is_inf() {
        return a.is_inf() && b.is_inf() && a.is_negative() == b.is_negative();
    }
    a.compare(b) == Some(0) && a.is_negative() == b.is_negative()
}

fn describe(x: &ExactNum) -> String {
    if x.is_nan() {
        format!("NaN({:?})", x.err())
    } else {
        format!("{x:?}")
    }
}

fn check_p1(
    label: &str,
    got: &ExactNum,
    neg: bool,
    k: i64,
    high: bool,
    rm: RoundingMode,
) -> Result<(), String> {
    let lo = pow2(k, neg);
    let hi = pow2(k + 1, neg);
    if rm == RoundingMode::None {
        // RoundingMode::None skips rounding. A requested precision is stored rounded up to
        // whole words, so p = 1 keeps the 64-bit working significand. The result must lie
        // strictly between the 1-bit neighbors and be flagged inexact. Equality with the
        // same door at p = 64 is checked by the caller, and is not required: some kernels
        // use a different working width at p = 1.
        if got.is_nan() || got.is_inf() {
            return Err(format!(
                "{label} p=1 None: got {}, want a finite 64-bit value",
                describe(got)
            ));
        }
        let inside = got.is_negative() == neg
            && got.abs_ref().compare(&lo.abs_ref()) == Some(1)
            && got.abs_ref().compare(&hi.abs_ref()) == Some(-1);
        if !inside {
            return Err(format!(
                "{label} p=1 None: got {}, want a value strictly between {lo:?} and {hi:?}",
                describe(got)
            ));
        }
        if !got.inexact() {
            return Err(format!(
                "{label} p=1 None: the 64-bit transcendental is not flagged inexact"
            ));
        }
        return Ok(());
    }
    let want = match rm {
        RoundingMode::ToZero => Some(&lo),
        RoundingMode::FromZero => Some(&hi),
        RoundingMode::ToEven => Some(if high { &hi } else { &lo }),
        RoundingMode::Up => Some(if neg { &lo } else { &hi }),
        RoundingMode::Down => Some(if neg { &hi } else { &lo }),
        _ => None,
    };
    match want {
        Some(w) => {
            if !same(got, w) {
                return Err(format!(
                    "{label} p=1 {rm:?}: got {}, want {w:?}",
                    describe(got)
                ));
            }
            if !got.inexact() {
                return Err(format!(
                    "{label} p=1 {rm:?}: a rounded transcendental is not flagged inexact"
                ));
            }
            Ok(())
        }
        None => {
            // ToOdd at 1 bit: either neighboring power of two.
            if same(got, &lo) || same(got, &hi) {
                if !got.inexact() {
                    return Err(format!(
                        "{label} p=1 {rm:?}: a rounded transcendental is not flagged inexact"
                    ));
                }
                Ok(())
            } else {
                Err(format!(
                    "{label} p=1 {rm:?}: got {}, want {lo:?} or {hi:?}",
                    describe(got)
                ))
            }
        }
    }
}

fn run_p1(rows: &[(&str, Door, bool, i64, bool)], cc: &mut Consts) -> Vec<String> {
    let mut bad = Vec::new();
    for &(label, f, neg, k, high) in rows {
        for rm in MODES {
            let got = f(cc, 1, rm);
            if let Err(e) = check_p1(label, &got, neg, k, high, rm) {
                bad.push(e);
            }
        }
    }
    bad
}

fn run_refusals(rows: &[(&str, Door)], cc: &mut Consts) -> Vec<String> {
    let mut bad = Vec::new();
    for &(label, f) in rows {
        for p in [0, MAX_PRECISION + 1] {
            for rm in MODES {
                let got = f(cc, p, rm);
                if got.err() != Some(Error::InvalidArgument) {
                    bad.push(format!(
                        "{label} p={p} {rm:?}: got {}, want NaN(InvalidArgument)",
                        describe(&got)
                    ));
                }
            }
        }
    }
    bad
}

fn run_max_exact(rows: &[(&str, Door, ExactNum)], cc: &mut Consts) -> Vec<String> {
    let mut bad = Vec::new();
    for (label, f, want) in rows {
        for rm in MODES {
            let got = f(cc, MAX_PRECISION, rm);
            if !same(&got, want) {
                bad.push(format!(
                    "{label} p=MAX {rm:?}: got {}, want {want:?}",
                    describe(&got)
                ));
            } else if !got.is_inf() && got.inexact() {
                bad.push(format!(
                    "{label} p=MAX {rm:?}: the exact result is flagged inexact"
                ));
            }
        }
    }
    bad
}

fn heavy_on(var: &str, what: &str) -> Result<bool, String> {
    match std::env::var(var) {
        Ok(v) if !v.is_empty() => Ok(true),
        Ok(_) | Err(std::env::VarError::NotPresent) => {
            println!("SKIP {what}: {var} unset, nothing run");
            Ok(false)
        }
        Err(std::env::VarError::NotUnicode(v)) => Err(format!("{var} is not unicode: {v:?}")),
    }
}

fn verdict(bad: Vec<String>) -> Result<(), String> {
    if bad.is_empty() {
        Ok(())
    } else {
        Err(bad.join("\n"))
    }
}

#[test]
fn ker_kei_doors_at_p1_against_mpmath() -> Result<(), String> {
    let mut cc = Consts::new().map_err(|e| format!("{e:?}"))?;
    let rows: [(&str, Door, bool, i64, bool); 7] = [
        // mpmath 1.3.0, 60 digits: 0.052934915487710440526 (1-bit oracle margin 0.1939)
        (
            "kelvin_ker(3/2)",
            |cc, p, rm| q(3, 2).kelvin_ker(p, rm, cc),
            false,
            -5,
            true,
        ),
        // mpmath 1.3.0, 60 digits: -0.33139556233855849527 (1-bit oracle margin 0.1744)
        (
            "kelvin_kei(3/2)",
            |cc, p, rm| q(3, 2).kelvin_kei(p, rm, cc),
            true,
            -2,
            false,
        ),
        // mpmath 1.3.0, 60 digits: -0.41704428516625741003 (1-bit oracle margin 0.1682)
        (
            "kelvin_ker_nu(3/2; nu=1)",
            |cc, p, rm| q(3, 2).kelvin_ker_nu(&q(1, 1), p, rm, cc),
            true,
            -2,
            true,
        ),
        // mpmath 1.3.0, 60 digits: 0.0010086809850098551284 (1-bit oracle margin 0.0329)
        (
            "kelvin_kei_nu(3/2; nu=1)",
            |cc, p, rm| q(3, 2).kelvin_kei_nu(&q(1, 1), p, rm, cc),
            false,
            -10,
            false,
        ),
        // mpmath 1.3.0, 60 digits: -0.2194508278704431362 (1-bit oracle margin 0.2444)
        (
            "kelvin_ker_nu(3/2; nu=1/2)",
            |cc, p, rm| q(3, 2).kelvin_ker_nu(&q(1, 2), p, rm, cc),
            true,
            -3,
            true,
        ),
        // mpmath 1.3.0, 60 digits: -0.27815878219034186332 (1-bit oracle margin 0.1126)
        (
            "kelvin_kei_nu(3/2; nu=1/2)",
            |cc, p, rm| q(3, 2).kelvin_kei_nu(&q(1, 2), p, rm, cc),
            true,
            -2,
            false,
        ),
        // mpmath 1.3.0, 60 digits: -0.78539816339744830962 (1-bit oracle margin 0.0708)
        (
            "kelvin_kei(0)",
            |cc, p, rm| q(0, 1).kelvin_kei(p, rm, cc),
            true,
            -1,
            true,
        ),
    ];
    verdict(run_p1(&rows, &mut cc))
}

/// p = 1 edges that are exact at any width: ker(0) = +inf, ker_1(0) = kei_1(0) = -inf (DLMF 10.61 small-z limit, as
/// documented on the doors), ker(+inf) = kei(+inf) = +0.
#[test]
fn ker_kei_doors_at_p1_exact_edges() -> Result<(), String> {
    let mut cc = Consts::new().map_err(|e| format!("{e:?}"))?;
    let mut bad = Vec::new();
    let rows: [(&str, Door, ExactNum); 6] = [
        (
            "kelvin_ker(0)",
            |cc, p, rm| q(0, 1).kelvin_ker(p, rm, cc),
            INF_POS,
        ),
        (
            "kelvin_ker_nu(0; 1)",
            |cc, p, rm| q(0, 1).kelvin_ker_nu(&q(1, 1), p, rm, cc),
            INF_NEG,
        ),
        (
            "kelvin_kei_nu(0; 1)",
            |cc, p, rm| q(0, 1).kelvin_kei_nu(&q(1, 1), p, rm, cc),
            INF_NEG,
        ),
        (
            "kelvin_ker(+inf)",
            |cc, p, rm| INF_POS.kelvin_ker(p, rm, cc),
            q(0, 1),
        ),
        (
            "kelvin_kei(+inf)",
            |cc, p, rm| INF_POS.kelvin_kei(p, rm, cc),
            q(0, 1),
        ),
        (
            "kelvin_kei_nu(+inf; 1/2)",
            |cc, p, rm| INF_POS.kelvin_kei_nu(&q(1, 2), p, rm, cc),
            q(0, 1),
        ),
    ];
    for (label, f, want) in &rows {
        for rm in MODES {
            let got = f(&mut cc, 1, rm);
            if !same(&got, want) {
                bad.push(format!(
                    "{label} p=1 {rm:?}: got {}, want {want:?}",
                    describe(&got)
                ));
            }
        }
    }
    verdict(bad)
}

/// The 8 Kelvin doors refuse p = 0 and MAX + 1 at a non-trivial argument (x = 3/2).
#[test]
fn kelvin_doors_refuse_outside_the_range() -> Result<(), String> {
    let mut cc = Consts::new().map_err(|e| format!("{e:?}"))?;
    let rows: [(&str, Door); 8] = [
        ("kelvin_ber", |cc, p, rm| q(3, 2).kelvin_ber(p, rm, cc)),
        ("kelvin_bei", |cc, p, rm| q(3, 2).kelvin_bei(p, rm, cc)),
        ("kelvin_ker", |cc, p, rm| q(3, 2).kelvin_ker(p, rm, cc)),
        ("kelvin_kei", |cc, p, rm| q(3, 2).kelvin_kei(p, rm, cc)),
        ("kelvin_ber_nu", |cc, p, rm| {
            q(3, 2).kelvin_ber_nu(&q(1, 2), p, rm, cc)
        }),
        ("kelvin_bei_nu", |cc, p, rm| {
            q(3, 2).kelvin_bei_nu(&q(1, 2), p, rm, cc)
        }),
        ("kelvin_ker_nu", |cc, p, rm| {
            q(3, 2).kelvin_ker_nu(&q(1, 2), p, rm, cc)
        }),
        ("kelvin_kei_nu", |cc, p, rm| {
            q(3, 2).kelvin_kei_nu(&q(1, 2), p, rm, cc)
        }),
    ];
    verdict(run_refusals(&rows, &mut cc))
}

/// All 8 doors at p = MAX_PRECISION on their exact edges, all 7 modes. Value pins at the ceiling; not rename kills
/// (these edges run at the caller's width).
#[test]
fn kelvin_doors_at_max_exact_edges() -> Result<(), String> {
    let mut cc = Consts::new().map_err(|e| format!("{e:?}"))?;
    let rows: [(&str, Door, ExactNum); 11] = [
        (
            "kelvin_ber(0)",
            |cc, p, rm| q(0, 1).kelvin_ber(p, rm, cc),
            q(1, 1),
        ),
        (
            "kelvin_bei(0)",
            |cc, p, rm| q(0, 1).kelvin_bei(p, rm, cc),
            q(0, 1),
        ),
        (
            "kelvin_ker(0)",
            |cc, p, rm| q(0, 1).kelvin_ker(p, rm, cc),
            INF_POS,
        ),
        (
            "kelvin_ber_nu(0; 1)",
            |cc, p, rm| q(0, 1).kelvin_ber_nu(&q(1, 1), p, rm, cc),
            q(0, 1),
        ),
        (
            "kelvin_bei_nu(0; 1)",
            |cc, p, rm| q(0, 1).kelvin_bei_nu(&q(1, 1), p, rm, cc),
            q(0, 1),
        ),
        (
            "kelvin_ker_nu(0; 1)",
            |cc, p, rm| q(0, 1).kelvin_ker_nu(&q(1, 1), p, rm, cc),
            INF_NEG,
        ),
        (
            "kelvin_kei_nu(0; 1)",
            |cc, p, rm| q(0, 1).kelvin_kei_nu(&q(1, 1), p, rm, cc),
            INF_NEG,
        ),
        (
            "kelvin_ker(+inf)",
            |cc, p, rm| INF_POS.kelvin_ker(p, rm, cc),
            q(0, 1),
        ),
        (
            "kelvin_kei(+inf)",
            |cc, p, rm| INF_POS.kelvin_kei(p, rm, cc),
            q(0, 1),
        ),
        (
            "kelvin_ker_nu(+inf; 1)",
            |cc, p, rm| INF_POS.kelvin_ker_nu(&q(1, 1), p, rm, cc),
            q(0, 1),
        ),
        (
            "kelvin_kei_nu(+inf; 1/2)",
            |cc, p, rm| INF_POS.kelvin_kei_nu(&q(1, 2), p, rm, cc),
            q(0, 1),
        ),
    ];
    verdict(run_max_exact(&rows, &mut cc))
}

/// kei(0) = kei_0(0) = -pi/4 at p = MAX_PRECISION, all 7 modes, through both doors. kelvin_k_at_zero computes pi and
/// the quarter at work_p(MAX) = MAX + 128 bits, so a revert of catalog.rs:1229 or :1230 to the door gives NaN here.
/// The result is the correctly rounded -pi/4: in mode rm it is -(pi rounded in the mirrored mode)/4 (the scaling by
/// 1/4 is exact). None (faithful) accepts either neighbour. Cost at 2^24 bits not measured; ignored by default.
#[test]
#[ignore = "heavy: pi at 2^24 + 128 bits; set ZF_B3_KELVIN_HEAVY=1, run under popslot"]
fn kei_at_zero_at_max_is_minus_quarter_pi() -> Result<(), String> {
    if !heavy_on(
        "ZF_B3_KELVIN_HEAVY",
        "kei_at_zero_at_max_is_minus_quarter_pi",
    )? {
        return Ok(());
    }
    let mut cc = Consts::new().map_err(|e| format!("{e:?}"))?;
    let p = MAX_PRECISION;
    let quarter = |x: ExactNum| -(x.ldexp(-2, p, RoundingMode::None));
    let pi_up = quarter(cc.pi(p, RoundingMode::Up));
    let pi_down = quarter(cc.pi(p, RoundingMode::Down));
    let mut bad = Vec::new();
    let doors: [(&str, Door); 2] = [
        ("kelvin_kei(0)", |cc, p, rm| q(0, 1).kelvin_kei(p, rm, cc)),
        ("kelvin_kei_nu(0; 0)", |cc, p, rm| {
            q(0, 1).kelvin_kei_nu(&q(0, 1), p, rm, cc)
        }),
    ];
    for (label, f) in doors {
        for rm in MODES {
            let t = std::time::Instant::now();
            let got = f(&mut cc, p, rm);
            println!(
                "B3KEI {label} p=MAX {rm:?} secs={:.1}",
                t.elapsed().as_secs_f64()
            );
            let ok = match rm {
                RoundingMode::Up => same(&got, &pi_down),
                RoundingMode::Down => same(&got, &pi_up),
                RoundingMode::ToZero
                | RoundingMode::FromZero
                | RoundingMode::ToEven
                | RoundingMode::ToOdd => {
                    let mirrored = match rm {
                        RoundingMode::ToZero => RoundingMode::ToZero,
                        RoundingMode::FromZero => RoundingMode::FromZero,
                        RoundingMode::ToOdd => RoundingMode::ToOdd,
                        _ => RoundingMode::ToEven,
                    };
                    same(&got, &quarter(cc.pi(p, mirrored)))
                }
                _ => same(&got, &pi_up) || same(&got, &pi_down),
            };
            if !ok {
                bad.push(format!(
                    "{label} p=MAX {rm:?}: got {}, not the rounded -pi/4",
                    describe(&got)
                ));
            }
        }
    }
    verdict(bad)
}
