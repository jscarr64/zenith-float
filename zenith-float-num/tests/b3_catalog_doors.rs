//! B3 (PR #63, Cassie): catalog.rs doors other than Kelvin and riemann_zeta at the precision boundaries the
//! door-to-body renames need.
//!
//! - p = 0 and MAX + 1 (cheap): hypergeom_1f1 and hypergeom_pfq (2F1 shape and 1F0 shape) refuse with
//!   InvalidArgument in all 7 modes. Fills the p = 0 gap of precision_zero_public_api.rs.
//! - p = 1 (cheap): scorer_gi, scorer_hi, clausen_cl2, clausen_cl3, hurwitz_zeta, polygamma, barnes_g, jacobi_arcsn,
//!   jacobi_arccn, jacobi_arcdn, hypergeom_0f1, hypergeom_1f1, hypergeom_pfq, lambert_w0, lambert_wm1, polylog against
//!   mpmath 1.3.0 (ww/b3tests/gen_p1.py; arguments and conventions follow catalog_mpmath.rs), all 7 modes.
//!   p = 1 cannot see a reverted rename.
//! - p = MAX (heavy, ignored, ZF_B3_PFQ_HEAVY): 0F1(0; 1), 1F1(0; 1, 2), 2F1(0; 1, 1; 2) and 1F0(0; 2;) = 1 exactly,
//!   all 7 modes. pfq_series (catalog.rs:255) and pfq_1f0 (catalog.rs:115) work at work_p(MAX) = MAX + 128 bits (1F0:
//!   MAX + 192), so a revert of any of their renamed sites on this path to the door gives NaN. Cost at 2^24 bits not
//!   measured.
//! - Not covered at MAX: scorer, clausen, hurwitz, polygamma, barnes_g, jacobi_arc*, lambert, polylog. No cheap exact
//!   case at MAX that reaches a widened kernel was found; their cost at 2^24 bits is not measured (NOTES records
//!   timeouts for clausen and scorer at MAX).

use zenith_float_num::{Consts, Error, ExactNum, RoundingMode, MAX_PRECISION};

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
fn hypergeom_doors_refuse_outside_the_range() -> Result<(), String> {
    let mut cc = Consts::new().map_err(|e| format!("{e:?}"))?;
    let rows: [(&str, Door); 4] = [
        ("hypergeom_1f1(1/2; 1, 2)", |cc, p, rm| {
            q(1, 2).hypergeom_1f1(&q(1, 1), &q(2, 1), p, rm, cc)
        }),
        ("hypergeom_1f1(0; 1, 2)", |cc, p, rm| {
            q(0, 1).hypergeom_1f1(&q(1, 1), &q(2, 1), p, rm, cc)
        }),
        ("hypergeom_pfq(1/2; [1, 1]; [2])", |cc, p, rm| {
            q(1, 2).hypergeom_pfq(&[q(1, 1), q(1, 1)], &[q(2, 1)], p, rm, cc)
        }),
        ("hypergeom_pfq(1/2; [2]; [])", |cc, p, rm| {
            q(1, 2).hypergeom_pfq(&[q(2, 1)], &[], p, rm, cc)
        }),
    ];
    verdict(run_refusals(&rows, &mut cc))
}

#[test]
fn catalog_doors_at_p1_against_mpmath() -> Result<(), String> {
    let mut cc = Consts::new().map_err(|e| format!("{e:?}"))?;
    let rows: [(&str, Door, bool, i64, bool); 16] = [
        // mpmath 1.3.0, 60 digits: 0.24472104327655819769 (1-bit oracle margin 0.0422)
        (
            "scorer_gi(1/2)",
            |cc, p, rm| q(1, 2).scorer_gi(p, rm, cc),
            false,
            -3,
            true,
        ),
        // mpmath 1.3.0, 60 digits: 0.60955599982659729561 (1-bit oracle margin 0.2191)
        (
            "scorer_hi(1/2)",
            |cc, p, rm| q(1, 2).scorer_hi(p, rm, cc),
            false,
            -1,
            false,
        ),
        // mpmath 1.3.0, 60 digits: 1.0139591323607685043 (1-bit oracle margin 0.0140)
        (
            "clausen_cl2(1)",
            |cc, p, rm| q(1, 1).clausen_cl2(p, rm, cc),
            false,
            0,
            false,
        ),
        // mpmath 1.3.0, 60 digits: 0.44857300728001739775 (1-bit oracle margin 0.2057)
        (
            "clausen_cl3(1)",
            |cc, p, rm| q(1, 1).clausen_cl3(p, rm, cc),
            false,
            -2,
            true,
        ),
        // mpmath 1.3.0, 60 digits: 64.663869968768460167 (1-bit oracle margin 0.0104)
        (
            "hurwitz_zeta(3, a=1/4)",
            |cc, p, rm| q(3, 1).hurwitz_zeta(&q(1, 4), p, rm, cc),
            false,
            6,
            false,
        ),
        // mpmath 1.3.0, 60 digits: 0.93480220054467930942 (1-bit oracle margin 0.1304)
        (
            "polygamma(1, 3/2)",
            |cc, p, rm| q(3, 2).polygamma(1, p, rm, cc),
            false,
            -1,
            true,
        ),
        // mpmath 1.3.0, 60 digits: 1.2596482574951921441 (1-bit oracle margin 0.2404)
        (
            "barnes_g(7/2)",
            |cc, p, rm| q(7, 2).barnes_g(p, rm, cc),
            false,
            0,
            false,
        ),
        // mpmath 1.3.0, 60 digits: 0.5356227328054033197 (1-bit oracle margin 0.0712)
        (
            "jacobi_arcsn(1/2 | 1/2)",
            |cc, p, rm| q(1, 2).jacobi_arcsn(&q(1, 2), p, rm, cc),
            false,
            -1,
            false,
        ),
        // mpmath 1.3.0, 60 digits: 1.1424290580457772555 (1-bit oracle margin 0.1424)
        (
            "jacobi_arccn(1/2 | 1/2)",
            |cc, p, rm| q(1, 2).jacobi_arccn(&q(1, 2), p, rm, cc),
            false,
            0,
            false,
        ),
        // mpmath 1.3.0, 60 digits: 1.353288294703743673 (1-bit oracle margin 0.1467)
        (
            "jacobi_arcdn(3/4 | 1/2)",
            |cc, p, rm| q(3, 4).jacobi_arcdn(&q(1, 2), p, rm, cc),
            false,
            0,
            false,
        ),
        // mpmath 1.3.0, 60 digits: 1.5660829297563505373 (1-bit oracle margin 0.0661)
        (
            "hypergeom_0f1(1/2; b=1)",
            |cc, p, rm| q(1, 2).hypergeom_0f1(&q(1, 1), p, rm, cc),
            false,
            0,
            true,
        ),
        // mpmath 1.3.0, 60 digits: 1.2974425414002562937 (1-bit oracle margin 0.2026)
        (
            "hypergeom_1f1(1/2; a=1, b=2)",
            |cc, p, rm| q(1, 2).hypergeom_1f1(&q(1, 1), &q(2, 1), p, rm, cc),
            false,
            0,
            false,
        ),
        // mpmath 1.3.0, 60 digits: 1.3862943611198906188 (1-bit oracle margin 0.1137)
        (
            "hypergeom_pfq(1/2; [1, 1]; [2])",
            |cc, p, rm| q(1, 2).hypergeom_pfq(&[q(1, 1), q(1, 1)], &[q(2, 1)], p, rm, cc),
            false,
            0,
            false,
        ),
        // mpmath 1.3.0, 60 digits: 0.72586135776622625705 (1-bit oracle margin 0.0483)
        (
            "lambert_w0(3/2)",
            |cc, p, rm| q(3, 2).lambert_w0(p, rm, cc),
            false,
            -1,
            false,
        ),
        // mpmath 1.3.0, 60 digits: -2.1532923641103496492 (1-bit oracle margin 0.0766)
        (
            "lambert_wm1(-1/4)",
            |cc, p, rm| (-q(1, 4)).lambert_wm1(p, rm, cc),
            true,
            1,
            false,
        ),
        // mpmath 1.3.0, 60 digits: 0.26765263908273260692 (1-bit oracle margin 0.0706)
        (
            "polylog(2, 1/4)",
            |cc, p, rm| q(1, 4).polylog(2, p, rm, cc),
            false,
            -2,
            false,
        ),
    ];
    verdict(run_p1(&rows, &mut cc))
}

/// The hypergeometric doors at z = 0 and p = MAX_PRECISION: exactly 1, not flagged inexact, all 7 modes. The series
/// and 1F0 kernels run at MAX + 128 / MAX + 192 bits, so these go red when a renamed site on that path is reverted.
#[test]
#[ignore = "heavy: series at 2^24 + 128 bits; set ZF_B3_PFQ_HEAVY=1, run under popslot"]
fn hypergeom_doors_at_zero_at_max_are_one() -> Result<(), String> {
    if !heavy_on("ZF_B3_PFQ_HEAVY", "hypergeom_doors_at_zero_at_max_are_one")? {
        return Ok(());
    }
    let mut cc = Consts::new().map_err(|e| format!("{e:?}"))?;
    let rows: [(&str, Door, ExactNum); 4] = [
        (
            "hypergeom_0f1(0; 1)",
            |cc, p, rm| q(0, 1).hypergeom_0f1(&q(1, 1), p, rm, cc),
            q(1, 1),
        ),
        (
            "hypergeom_1f1(0; 1, 2)",
            |cc, p, rm| q(0, 1).hypergeom_1f1(&q(1, 1), &q(2, 1), p, rm, cc),
            q(1, 1),
        ),
        (
            "hypergeom_pfq(0; [1, 1]; [2])",
            |cc, p, rm| q(0, 1).hypergeom_pfq(&[q(1, 1), q(1, 1)], &[q(2, 1)], p, rm, cc),
            q(1, 1),
        ),
        (
            "hypergeom_pfq(0; [2]; [])",
            |cc, p, rm| q(0, 1).hypergeom_pfq(&[q(2, 1)], &[], p, rm, cc),
            q(1, 1),
        ),
    ];
    verdict(run_max_exact(&rows, &mut cc))
}
