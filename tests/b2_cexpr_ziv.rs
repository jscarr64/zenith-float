//! cexpr! Ziv check (bug D). cexpr! gave every function a fixed error budget and no conditioning check, so near a
//! pole, a zero or a log singularity it returned wrong values (tan(xc * 3) near pi/2 even with the wrong sign: p = 1,
//! -2^101 instead of +2^131). Edge list: ww/bugD-edges.md (E1-E13).
//!
//! Reference: the real library op on the exact 3x (rows checked against mpmath 1.3.0 at two widths: ww/zivgold.py,
//! log 2026-12-14/*-zivgold.log); library ExactComplex ops for the specials. The 2^24 tier for the transcendental
//! trouble rows is out of reach (tan / ln at about 2^24 bits take far over 30 s); the exact, boundary-refusal and
//! special rows run at p = MAX_PRECISION - 256 under hang bounds.
use std::time::{Duration, Instant};
use zenith_float::cexpr;
use zenith_float_num::{Consts, Error, ExactComplex, ExactNum, RoundingMode as R, MAX_PRECISION};
use zenith_float_testkit::test_time;

#[derive(Clone, Copy, Debug, PartialEq)]
enum F {
    Tan,
    Sin,
    Cos,
    Ln,
    Atanh,
    ExpI,
}

const RMS: [R; 3] = [R::ToEven, R::Up, R::Down];
/// Below the cap by more than any budget used here plus one Ziv widening.
const HIGH: usize = MAX_PRECISION - 256;

fn num(v: i64) -> ExactNum {
    ExactNum::from_i64(v, 64)
}

/// (x, exact 3x): x = t / 3 rounded Up or Down at q + 256 bits, t the trouble point for f and k.
fn leaf(cc: &mut Consts, f: F, k: i64, q: usize, up: bool) -> (ExactNum, ExactNum) {
    let t = match f {
        F::Tan | F::Cos | F::ExpI => {
            cc.pi(q, R::None)
                .mul(&num(k), q + 8, R::None)
                .ldexp(-1, q + 8, R::None)
        }
        F::Sin => cc.pi(q, R::None).mul(&num(k), q + 8, R::None),
        F::Ln | F::Atanh => num(k),
    };
    let x = t.div(&num(3), q + 256, if up { R::Up } else { R::Down });
    let prod = num(3).mul(&x, q + 264, R::None);
    (x, prod)
}

fn same(a: &ExactNum, b: &ExactNum) -> bool {
    (a.is_nan() && b.is_nan()) || (a.compare(b) == Some(0) && a.is_positive() == b.is_positive())
}

/// One row; pushes a description when cexpr! differs from the reference in either part.
fn row(cc: &mut Consts, f: F, k: i64, q: usize, up: bool, pr: (usize, R), bad: &mut Vec<String>) {
    let (p, rm) = pr;
    let (x, prod) = leaf(cc, f, k, q, up);
    // (re, im) wanted; im None means "exactly zero".
    let (want_re, want_im) = match f {
        F::Tan => (prod.tan(p, rm, cc), None),
        F::Sin => (prod.sin(p, rm, cc), None),
        F::Cos => (prod.cos(p, rm, cc), None),
        F::Ln if k < 0 => (
            num(-3).mul(&x, q + 264, R::None).ln(p, rm, cc),
            Some(cc.pi(p, rm)),
        ),
        F::Ln => (prod.ln(p, rm, cc), None),
        F::Atanh => (prod.atanh(p, rm, cc), None),
        F::ExpI => (prod.cos(p, rm, cc), Some(prod.sin(p, rm, cc))),
    };
    let xc = if f == F::ExpI {
        ExactComplex::new(num(0), x)
    } else {
        ExactComplex::new(x, num(0))
    };
    let got: ExactComplex = match f {
        F::Tan => cexpr!(tan(xc * 3), (p, rm, &mut *cc)),
        F::Sin => cexpr!(sin(xc * 3), (p, rm, &mut *cc)),
        F::Cos => cexpr!(cos(xc * 3), (p, rm, &mut *cc)),
        F::Ln => cexpr!(ln(xc * 3), (p, rm, &mut *cc)),
        F::Atanh => cexpr!(atanh(xc * 3), (p, rm, &mut *cc)),
        F::ExpI => cexpr!(exp(xc * 3), (p, rm, &mut *cc)),
    };
    let im_ok = match &want_im {
        Some(w) => same(got.im(), w),
        None => got.im().is_zero(),
    };
    if !same(got.re(), &want_re) || !im_ok {
        bad.push(format!("{f:?} k={k} q={q} up={up} p={p} {rm:?}"));
    }
}

fn report(bad: &[String], n: usize) -> Result<(), String> {
    if bad.is_empty() {
        Ok(())
    } else {
        Err(format!(
            "{} of {n} wrong: {:?}",
            bad.len(),
            &bad[..bad.len().min(12)]
        ))
    }
}

/// (f, k, sides): Up/Down leaf rounding, both where 3x stays in the real domain.
const SET: [(F, i64, &[bool]); 16] = [
    (F::Tan, 1, &[true, false]),
    (F::Tan, -1, &[true, false]),
    (F::Tan, 3, &[true, false]),
    (F::Sin, 1, &[true, false]),
    (F::Sin, -1, &[true, false]),
    (F::Sin, 2, &[true, false]),
    (F::Cos, 1, &[true, false]),
    (F::Cos, -1, &[true, false]),
    (F::Cos, 3, &[true, false]),
    (F::Ln, 1, &[true, false]),
    (F::Ln, -1, &[true, false]),
    (F::Atanh, 1, &[false]),
    (F::Atanh, -1, &[true]),
    (F::ExpI, 1, &[true, false]),
    (F::ExpI, -1, &[true, false]),
    (F::ExpI, 2, &[true, false]),
];

/// E1-E6: every trouble point at p = 1, 64, 128 (and E6's k = -2 below).
#[test]
fn cexpr_trouble_points() -> Result<(), String> {
    let mut cc = Consts::new().map_err(|e| format!("{e:?}"))?;
    let (mut bad, mut n) = (Vec::new(), 0);
    let exp_i: [(F, i64, &[bool]); 1] = [(F::ExpI, -2, &[true, false])];
    for p in [1usize, 64, 128] {
        for q in [p + 65, p + 200, p + 399] {
            for &(f, k, sides) in SET.iter().chain(&exp_i) {
                for &up in sides {
                    for rm in RMS {
                        row(&mut cc, f, k, q, up, (p, rm), &mut bad);
                        n += 1;
                    }
                }
            }
        }
    }
    report(&bad, n)
}

/// E7: p = 4096.
#[test]
fn cexpr_tan_p4096() -> Result<(), String> {
    let mut cc = Consts::new().map_err(|e| format!("{e:?}"))?;
    let (mut bad, mut n) = (Vec::new(), 0);
    for q in [4097usize, 4160, 4300] {
        for rm in RMS {
            row(&mut cc, F::Tan, 1, q, true, (4096, rm), &mut bad);
            n += 1;
        }
    }
    report(&bad, n)
}

/// E8: exhaustive p = 1..=12 for tan near pi/2 and ln near 1.
#[test]
fn cexpr_exhaustive_small_p() -> Result<(), String> {
    let mut cc = Consts::new().map_err(|e| format!("{e:?}"))?;
    let (mut bad, mut n) = (Vec::new(), 0);
    for f in [F::Tan, F::Ln] {
        for p in 1usize..=12 {
            for q in (p + 1)..=(p + 140) {
                for up in [true, false] {
                    for rm in RMS {
                        row(&mut cc, f, 1, q, up, (p, rm), &mut bad);
                        n += 1;
                    }
                }
            }
        }
    }
    report(&bad, n)
}

/// E9: well-conditioned rows equal the library.
#[test]
fn cexpr_plain_rows_unchanged() -> Result<(), String> {
    let mut cc = Consts::new().map_err(|e| format!("{e:?}"))?;
    let mut bad = Vec::new();
    let x = || num(1).div(&num(3), 200, R::ToEven);
    let y = || num(2).div(&num(7), 200, R::ToEven);
    for p in [1usize, 64, 128] {
        for rm in RMS {
            let xc = ExactComplex::new(x(), num(0));
            let yc = ExactComplex::new(y(), num(0));
            let rows: [(&str, ExactComplex, ExactNum); 4] = [
                (
                    "exp",
                    cexpr!(exp(xc), (p, rm, &mut cc)),
                    x().exp(p, rm, &mut cc),
                ),
                ("sqrt", cexpr!(sqrt(yc), (p, rm, &mut cc)), y().sqrt(p, rm)),
                (
                    "mul",
                    cexpr!(xc * yc, (p, rm, &mut cc)),
                    x().mul(&y(), p, rm),
                ),
                (
                    "add",
                    cexpr!(2 + 3, (p, rm, &mut cc)),
                    num(2).add(&num(3), p, rm),
                ),
            ];
            for (name, got, want) in rows {
                if !same(got.re(), &want) || !got.im().is_zero() {
                    bad.push(format!(
                        "{name} p={p} {rm:?} got {:?} want {want:?}",
                        got.re()
                    ));
                }
            }
        }
    }
    report(&bad, 4 * 9)
}

/// E10: exact results are accepted at once, even where one widening would pass MAX_PRECISION.
#[test]
fn cexpr_exact_results_at_the_top() -> Result<(), String> {
    let mut cc = Consts::new().map_err(|e| format!("{e:?}"))?;
    let t0 = Instant::now();
    let (z, o) = (
        ExactComplex::new(num(0), num(0)),
        ExactComplex::new(num(1), num(0)),
    );
    let rows: [(&str, ExactComplex, i64); 8] = [
        ("sin0", cexpr!(sin(z), (HIGH, R::ToEven, &mut cc)), 0),
        ("cos0", cexpr!(cos(z), (HIGH, R::ToEven, &mut cc)), 1),
        ("tan0", cexpr!(tan(z), (HIGH, R::ToEven, &mut cc)), 0),
        ("ln1", cexpr!(ln(o), (HIGH, R::ToEven, &mut cc)), 0),
        ("exp0", cexpr!(exp(z), (HIGH, R::ToEven, &mut cc)), 1),
        ("atanh0", cexpr!(atanh(z), (HIGH, R::ToEven, &mut cc)), 0),
        ("2+3", cexpr!(2 + 3, (HIGH, R::ToEven, &mut cc)), 5),
        ("3*7", cexpr!(3 * 7, (HIGH, R::ToEven, &mut cc)), 21),
    ];
    let bad: Vec<String> = rows
        .iter()
        .filter(|(_, got, v)| got.re().compare(&num(*v)) != Some(0) || !got.im().is_zero())
        .map(|(name, got, _)| format!("{name}: {got:?}"))
        .collect();
    let el = t0.elapsed();
    if !test_time::within(el, Duration::from_secs(30)) {
        return Err(format!("hang bound: {el:?}"));
    }
    report(&bad, 8)
}

/// E11: a sum just above a midpoint (ToEven) or just above a p-bit value (Up) resolves to the upper neighbour.
#[test]
fn cexpr_boundary_sums_resolve() -> Result<(), String> {
    let mut cc = Consts::new().map_err(|e| format!("{e:?}"))?;
    let mut bad = Vec::new();
    for p in [1usize, 64, 128] {
        let one = num(1);
        let h = num(1).ldexp(-(p as i64), 64, R::None);
        let t = num(1).ldexp(-(p as i64) - 200, 64, R::None);
        let exact = num(1).add(&h, p + 8, R::None);
        let want_n = exact.add(&t, p, R::ToEven);
        let got_n: ExactComplex = cexpr!(one + h + t, (p, R::ToEven, &mut cc));
        let want_u = num(1).add(&t, p, R::Up);
        let got_u: ExactComplex = cexpr!(one + t, (p, R::Up, &mut cc));
        if !same(got_n.re(), &want_n) {
            bad.push(format!("ToEven p={p} got {:?} want {want_n:?}", got_n.re()));
        }
        if !same(got_u.re(), &want_u) {
            bad.push(format!("Up p={p} got {:?} want {want_u:?}", got_u.re()));
        }
    }
    report(&bad, 6)
}

/// E12: the same sums with the deciding term below 2^-(p + 2^25) never settle. Below the top they are refused at
/// the Ziv cap (2^15 extra bits) with InvalidArgument; at HIGH the MAX_PRECISION ceiling refuses first
/// (PrecisionRetryExhausted). Both parts, under the refusal hang bound.
#[test]
fn cexpr_unsettled_sum_is_refused_at_the_cap() -> Result<(), String> {
    let mut cc = Consts::new().map_err(|e| format!("{e:?}"))?;
    let mut bad = Vec::new();
    let t0 = Instant::now();
    for p in [1usize, 64, 128, 1024, 4096, HIGH] {
        let one = num(1);
        let h = num(1).ldexp(-(p as i64), 64, R::None);
        let t = num(1).ldexp(-(p as i64) - (1 << 25), 64, R::None);
        let got_n: ExactComplex = cexpr!(one + h + t, (p, R::ToEven, &mut cc));
        let got_u: ExactComplex = cexpr!(one + t, (p, R::Up, &mut cc));
        let want = if p == HIGH {
            Some(Error::PrecisionRetryExhausted)
        } else {
            Some(Error::InvalidArgument)
        };
        for (name, got) in [("ToEven", got_n), ("Up", got_u)] {
            if got.re().err() != want || got.im().err() != want {
                bad.push(format!("{name} p={p}: {got:?}"));
            }
        }
    }
    let el = t0.elapsed();
    if !test_time::within(el, Duration::from_secs(60)) {
        return Err(format!("hang bound: {el:?}"));
    }
    report(&bad, 12)
}

/// E14: exact results computed inexactly. Under a directed mode the exact value is a rounding boundary at every
/// width, so the check never settles: refused at the Ziv cap with InvalidArgument, fast (ln(exp(2)) at p = 320 Up
/// climbed toward MAX_PRECISION and ran past 240 s before the cap). At ToEven the value is no midpoint: exact.
#[test]
fn cexpr_exact_value_computed_inexactly() -> Result<(), String> {
    let mut cc = Consts::new().map_err(|e| format!("{e:?}"))?;
    let mut bad = Vec::new();
    let t0 = Instant::now();
    let two = ExactComplex::new(num(2), num(0));
    let half = ExactComplex::new(num(1).ldexp(-1, 64, R::None), num(0));
    let four = num(4);
    let refused = Some(Error::InvalidArgument);
    for p in [1usize, 64, 128, 320, 1024, 4096] {
        for rm in [R::Up, R::Down, R::ToZero] {
            let rows: [(&str, ExactComplex); 2] = [
                ("ln(exp(2))", cexpr!(ln(exp(two)), (p, rm, &mut cc))),
                ("sin(asin(1/2))", cexpr!(sin(asin(half)), (p, rm, &mut cc))),
            ];
            for (name, got) in rows {
                if got.re().err() != refused || got.im().err() != refused {
                    bad.push(format!("{name} p={p} {rm:?}: {got:?}"));
                }
            }
        }
        let rows: [(&str, ExactComplex, &ExactComplex); 2] = [
            (
                "ln(exp(2))",
                cexpr!(ln(exp(two)), (p, R::ToEven, &mut cc)),
                &two,
            ),
            (
                "sin(asin(1/2))",
                cexpr!(sin(asin(half)), (p, R::ToEven, &mut cc)),
                &half,
            ),
        ];
        for (name, got, want) in rows {
            if !same(got.re(), want.re()) || !same(got.im(), want.im()) {
                bad.push(format!("{name} p={p} ToEven: {got:?}"));
            }
        }
        for rm in [R::Up, R::Down, R::ToZero, R::ToEven] {
            let got: ExactComplex = cexpr!(sqrt(four), (p, rm, &mut cc));
            if !same(got.re(), two.re()) || !same(got.im(), two.im()) {
                bad.push(format!("sqrt(4) p={p} {rm:?}: {got:?}"));
            }
        }
    }
    let el = t0.elapsed();
    if !test_time::within(el, Duration::from_secs(60)) {
        return Err(format!("hang bound: {el:?}"));
    }
    report(&bad, 6 * 3 * 2 + 6 * 2 + 6 * 4)
}

/// E13: ln(0) and recip(0) equal the library op and do not climb.
#[test]
fn cexpr_specials_match_the_library() -> Result<(), String> {
    let mut cc = Consts::new().map_err(|e| format!("{e:?}"))?;
    let mut bad = Vec::new();
    let t0 = Instant::now();
    let z = ExactComplex::new(num(0), num(0));
    for p in [64usize, HIGH] {
        let ln_want = z.ln(p, R::ToEven, &mut cc);
        let ln_got: ExactComplex = cexpr!(ln(z), (p, R::ToEven, &mut cc));
        let rc_want = z.reciprocal(p, R::ToEven);
        let rc_got: ExactComplex = cexpr!(recip(z), (p, R::ToEven, &mut cc));
        for (name, got, want) in [("ln0", ln_got, ln_want), ("recip0", rc_got, rc_want)] {
            if !same(got.re(), want.re()) || !same(got.im(), want.im()) {
                bad.push(format!("{name} p={p}: got {got:?} want {want:?}"));
            }
        }
    }
    let el = t0.elapsed();
    if !test_time::within(el, Duration::from_secs(30)) {
        return Err(format!("hang bound: {el:?}"));
    }
    report(&bad, 4)
}

/// RoundingMode::None skips rounding: the Ziv check is skipped (one evaluation). ln(exp(2)) is exactly 2 but computed
/// inexactly, so at None it never settles and climbed toward the cap (tests/mod.rs macro_run_cexpr_tests hung there
/// before this rule): it must return a finite value near 2 at once.
#[test]
fn cexpr_rounding_none_is_not_checked() -> Result<(), String> {
    let mut cc = Consts::new().map_err(|e| format!("{e:?}"))?;
    let t0 = Instant::now();
    let x = ExactComplex::new(num(2), num(0));
    let got: ExactComplex = cexpr!(ln(exp(x)), (320, R::None, &mut cc));
    let el = t0.elapsed();
    if !test_time::within(el, Duration::from_secs(30)) {
        return Err(format!("hang bound: {el:?}"));
    }
    let err = ExactNum::sub_ref(got.re(), &num(2), 64, R::Up);
    if got.re().is_nan() || err.exponent().is_some_and(|e| e > -300) {
        return Err(format!("got {got:?}"));
    }
    Ok(())
}
