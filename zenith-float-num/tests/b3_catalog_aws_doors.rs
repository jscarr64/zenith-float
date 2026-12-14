//! B3 (PR #63, Cassie): the catalog_aws.rs doors (struve_h, anger_j, weber_e) at the precision boundaries the
//! door-to-body renames need.
//!
//! - p = 1 (cheap): H_0(1), J_{1/2}(1), E_{1/2}(1) against mpmath 1.3.0 (ww/b3tests/gen_p1.py), all 7 modes. Fills the
//!   p = 1 gap; p = 1 cannot see a reverted rename.
//! - p = MAX (cheap, rename kills): every door first runs work_or_refuse(p), which builds one(work_p(p) + 64) =
//!   one(MAX + 192) at catalog_aws.rs:64 (ExactNum::from_u8_body). Reverting that site to the door refuses the width,
//!   and every call below returns NaN instead of its value. struve_h(+inf; 0) also runs catalog_aws.rs:1397
//!   (sub_ref_body(nu, one(work_p(p)), work_p(p), ..)) at MAX + 128: a revert gives a NaN difference, which is neither
//!   zero nor negative, and the door returns +inf instead of +0. The ±inf limits allocate and subtract only, no
//!   multiplication at 2^24 bits.
//!   struve_h(+inf; 2) = +inf is kept as a value pin: a revert of :1397 also returns +inf there, so it is not a kill.
//! - p = MAX (heavy, ignored, ZF_B3_AWS_HEAVY): H_1(+inf) = H_{-1}(0) = 2/pi and H_0(0) = 0, which reach the pi and
//!   division sites of struve_h_word and struve_at_zero at MAX + 128 / MAX + 192 bits. Cost at 2^24 bits not measured.
//! - Not covered at MAX: the series and asymptotic kernels for finite nonzero arguments (NOTES records struve_h,
//!   anger_j, weber_e at MAX as timeouts).

use zenith_float_num::{Consts, ExactNum, RoundingMode, INF_NEG, INF_POS, MAX_PRECISION};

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
fn aws_doors_at_p1_against_mpmath() -> Result<(), String> {
    let mut cc = Consts::new().map_err(|e| format!("{e:?}"))?;
    let rows: [(&str, Door, bool, i64, bool); 3] = [
        // mpmath 1.3.0, 60 digits: 0.56865662704828795099 (1-bit oracle margin 0.1373)
        (
            "struve_h(1; nu=0)",
            |cc, p, rm| q(1, 1).struve_h(&q(0, 1), p, rm, cc),
            false,
            -1,
            false,
        ),
        // mpmath 1.3.0, 60 digits: 0.8551653096792622202 (1-bit oracle margin 0.2103)
        (
            "anger_j(1; nu=1/2)",
            |cc, p, rm| q(1, 1).anger_j(&q(1, 2), p, rm, cc),
            false,
            -1,
            true,
        ),
        // mpmath 1.3.0, 60 digits: 0.099507542640043165373 (1-bit oracle margin 0.0921)
        (
            "weber_e(1; nu=1/2)",
            |cc, p, rm| q(1, 1).weber_e(&q(1, 2), p, rm, cc),
            false,
            -4,
            true,
        ),
    ];
    verdict(run_p1(&rows, &mut cc))
}

/// The three doors at their infinite-argument limits at p = MAX_PRECISION, all 7 modes (DLMF 11.6.1 / 10.7.8 and
/// 11.11: H_0(+inf) = 0, J_nu(±inf) = E_nu(±inf) = 0, H_2(+inf) = +inf).
#[test]
fn aws_doors_at_max_infinite_limits() -> Result<(), String> {
    let mut cc = Consts::new().map_err(|e| format!("{e:?}"))?;
    let rows: [(&str, Door, ExactNum); 6] = [
        (
            "struve_h(+inf; 0)",
            |cc, p, rm| INF_POS.struve_h(&q(0, 1), p, rm, cc),
            q(0, 1),
        ),
        (
            "struve_h(+inf; 2)",
            |cc, p, rm| INF_POS.struve_h(&q(2, 1), p, rm, cc),
            INF_POS,
        ),
        (
            "anger_j(+inf; 0)",
            |cc, p, rm| INF_POS.anger_j(&q(0, 1), p, rm, cc),
            q(0, 1),
        ),
        (
            "anger_j(-inf; 1/2)",
            |cc, p, rm| INF_NEG.anger_j(&q(1, 2), p, rm, cc),
            q(0, 1),
        ),
        (
            "weber_e(+inf; 0)",
            |cc, p, rm| INF_POS.weber_e(&q(0, 1), p, rm, cc),
            q(0, 1),
        ),
        (
            "weber_e(-inf; 1/2)",
            |cc, p, rm| INF_NEG.weber_e(&q(1, 2), p, rm, cc),
            q(0, 1),
        ),
    ];
    verdict(run_max_exact(&rows, &mut cc))
}

/// |got - 2/pi| <= 2^(e - (MAX - 8)) with e the exponent of got: the doors' accuracy is unspecified, so this checks
/// a finite value within 8 bits of the ceiling, not correct rounding.
fn near_two_over_pi(got: &ExactNum, cc: &mut Consts) -> bool {
    let p = MAX_PRECISION;
    if got.is_nan() || got.is_inf() {
        return false;
    }
    let want =
        ExactNum::from_u8(2, 64).div(&cc.pi(p, RoundingMode::ToEven), p, RoundingMode::ToEven);
    let d = ExactNum::sub_ref(got, &want, p, RoundingMode::None);
    if d.is_zero() {
        return true;
    }
    match (got.exponent(), d.exponent(), i64::try_from(p)) {
        (Some(eg), Some(ed), Ok(pi)) => ed <= eg - (pi - 8),
        _ => false,
    }
}

#[test]
#[ignore = "heavy: pi and a division at 2^24 + 128 bits; set ZF_B3_AWS_HEAVY=1, run under popslot"]
fn struve_h_two_over_pi_and_zero_at_max() -> Result<(), String> {
    if !heavy_on("ZF_B3_AWS_HEAVY", "struve_h_two_over_pi_and_zero_at_max")? {
        return Ok(());
    }
    let mut cc = Consts::new().map_err(|e| format!("{e:?}"))?;
    let mut bad = Vec::new();
    let doors: [(&str, Door); 2] = [
        ("struve_h(+inf; 1)", |cc, p, rm| {
            INF_POS.struve_h(&q(1, 1), p, rm, cc)
        }),
        ("struve_h(0; -1)", |cc, p, rm| {
            q(0, 1).struve_h(&(-q(1, 1)), p, rm, cc)
        }),
    ];
    for (label, f) in doors {
        for rm in MODES {
            let t = std::time::Instant::now();
            let got = f(&mut cc, MAX_PRECISION, rm);
            println!(
                "B3AWS {label} p=MAX {rm:?} secs={:.1}",
                t.elapsed().as_secs_f64()
            );
            if !near_two_over_pi(&got, &mut cc) {
                bad.push(format!(
                    "{label} p=MAX {rm:?}: got {}, want 2/pi",
                    describe(&got)
                ));
            }
        }
    }
    let zero: [(&str, Door, ExactNum); 1] = [(
        "struve_h(0; 0)",
        |cc, p, rm| q(0, 1).struve_h(&q(0, 1), p, rm, cc),
        q(0, 1),
    )];
    bad.extend(run_max_exact(&zero, &mut cc));
    verdict(bad)
}
