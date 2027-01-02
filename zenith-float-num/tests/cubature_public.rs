//! Cubature / Smolyak public rows: the 240 independent mpmath
//! goldens (`oracle/goldens/cubature.jsonl`,
//! `scripts/gen_cubature_goldens.py`) plus hand rows for exactness,
//! orientation, caps and refusals. Fixed-rule goldens pin the
//! rule's own value; adaptive goldens pin the true integral.

use std::cell::Cell;
use zenith_float_num::{
    adaptive_simpson_2d, simplex_tetrahedron, simplex_triangle, smolyak_gauss_legendre,
    tensor_gauss_legendre, Consts, ExactNum, QuadratureError, Radix, RoundingMode, SimpsonOptions,
    INF_POS,
};

const GOLDENS: &str = include_str!("oracle/goldens/cubature.jsonl");
const RM: RoundingMode = RoundingMode::ToEven;

type TestResult = Result<(), Box<dyn std::error::Error>>;

fn parse(text: &str, p: usize, cc: &mut Consts) -> ExactNum {
    ExactNum::parse(text, Radix::Dec, p, RM, cc)
}

fn num(v: i64, p: usize) -> ExactNum {
    ExactNum::from(v).add(&ExactNum::from_u8(0, p), p, RM)
}

fn copy(x: &ExactNum) -> ExactNum {
    x.add_full_prec(&ExactNum::from(0i64))
}

/// `|got - want| <= 2^-bits * max(1, |want|)`, by exponents.
fn close(got: &ExactNum, want: &ExactNum, bits: i64) -> bool {
    let diff = ExactNum::sub_ref(got, want, 1024, RoundingMode::None);
    if diff.is_zero() {
        return true;
    }
    let scale = want.exponent().unwrap_or(0).max(0);
    diff.exponent().unwrap_or(i64::MAX) <= scale - bits
}

fn integrand(
    name: &str,
    point: &[ExactNum],
    p: usize,
    rm: RoundingMode,
    cc: &mut Consts,
) -> ExactNum {
    let zero = ExactNum::from_u8(0, p);
    let one = ExactNum::from_u8(1, p);
    let sum = point.iter().fold(copy(&zero), |acc, x| acc.add(x, p, rm));
    match name {
        "one" => one,
        "sum_x" => sum,
        "prod_x" => point.iter().fold(copy(&one), |acc, x| acc.mul(x, p, rm)),
        "sum_x2" => point
            .iter()
            .fold(copy(&zero), |acc, x| acc.add(&copy(x).mul(x, p, rm), p, rm)),
        "exp_sum" => sum.exp(p, rm, cc),
        "sin_sum" => sum.sin_cos(p, rm, cc).0,
        "recip" => {
            let denom = point
                .iter()
                .fold(copy(&one), |acc, x| acc.add(&copy(x).mul(x, p, rm), p, rm));
            one.div(&denom, p, rm)
        }
        "sqrt_x" => copy(&point[0]).sqrt(p, rm),
        "peaked" => {
            let half = ExactNum::from_u8(1, p).div(&ExactNum::from_u8(2, p), p, rm);
            let dx = copy(&point[0]).sub(&half, p, rm);
            let dy = copy(&point[1]).sub(&half, p, rm);
            let r2 = copy(&dx)
                .mul(&dx, p, rm)
                .add(&copy(&dy).mul(&dy, p, rm), p, rm);
            r2.mul(&num(-10, p), p, rm).exp(p, rm, cc)
        }
        _ => ExactNum::nan(None),
    }
}

fn rm_of(text: &str) -> RoundingMode {
    match text {
        "Up" => RoundingMode::Up,
        "Down" => RoundingMode::Down,
        "ToZero" => RoundingMode::ToZero,
        _ => RoundingMode::ToEven,
    }
}

fn bounds_of(row: &serde_json::Value, cc: &mut Consts) -> Vec<(ExactNum, ExactNum)> {
    row["bounds"]
        .as_array()
        .map(|bs| {
            bs.iter()
                .map(|b| {
                    (
                        parse(b[0].as_str().unwrap_or("0"), 256, cc),
                        parse(b[1].as_str().unwrap_or("0"), 256, cc),
                    )
                })
                .collect()
        })
        .unwrap_or_default()
}

#[test]
fn cubature_goldens() -> TestResult {
    let mut cc = Consts::new()?;
    let mut count = 0usize;
    for line in GOLDENS.lines() {
        let row: serde_json::Value = serde_json::from_str(line)?;
        count += 1;
        let op = row["op"].as_str().ok_or("op")?;
        let name = row["integrand"].as_str().ok_or("integrand")?.to_string();
        let p = row["p"].as_u64().ok_or("p")? as usize;
        let rm = rm_of(row["rm"].as_str().unwrap_or("ToEven"));
        let expect = parse(row["expect"].as_str().ok_or("expect")?, 512, &mut cc);
        let bits = (p as i64) - 32;
        match op {
            "tensor" => {
                let bounds = bounds_of(&row, &mut cc);
                let orders: Vec<usize> = row["orders"]
                    .as_array()
                    .ok_or("orders")?
                    .iter()
                    .map(|v| v.as_u64().unwrap_or(0) as usize)
                    .collect();
                let got = tensor_gauss_legendre(
                    |pt, wp, r, c| integrand(&name, pt, wp, r, c),
                    &bounds,
                    &orders,
                    p,
                    rm,
                    &mut cc,
                )
                .ok_or("tensor none")?;
                assert!(
                    close(&got, &expect, bits),
                    "{} {got:?} vs {expect:?}",
                    row["id"]
                );
            }
            "triangle" => {
                let vs = row["vertices"].as_array().ok_or("vertices")?;
                let mut vertices = [
                    [num(0, 256), num(0, 256)],
                    [num(0, 256), num(0, 256)],
                    [num(0, 256), num(0, 256)],
                ];
                for (i, v) in vs.iter().enumerate() {
                    vertices[i] = [
                        parse(v[0].as_str().unwrap_or("0"), 256, &mut cc),
                        parse(v[1].as_str().unwrap_or("0"), 256, &mut cc),
                    ];
                }
                let degree = row["degree"].as_u64().ok_or("degree")? as usize;
                let got = simplex_triangle(
                    |pt, wp, r, c| integrand(&name, pt, wp, r, c),
                    &vertices,
                    degree,
                    p,
                    rm,
                    &mut cc,
                )
                .ok_or("triangle none")?;
                assert!(
                    close(&got, &expect, bits),
                    "{} {got:?} vs {expect:?}",
                    row["id"]
                );
            }
            "tetrahedron" => {
                let vs = row["vertices"].as_array().ok_or("vertices")?;
                let mut vertices = [
                    [num(0, 256), num(0, 256), num(0, 256)],
                    [num(0, 256), num(0, 256), num(0, 256)],
                    [num(0, 256), num(0, 256), num(0, 256)],
                    [num(0, 256), num(0, 256), num(0, 256)],
                ];
                for (i, v) in vs.iter().enumerate() {
                    vertices[i] = [
                        parse(v[0].as_str().unwrap_or("0"), 256, &mut cc),
                        parse(v[1].as_str().unwrap_or("0"), 256, &mut cc),
                        parse(v[2].as_str().unwrap_or("0"), 256, &mut cc),
                    ];
                }
                let degree = row["degree"].as_u64().ok_or("degree")? as usize;
                let got = simplex_tetrahedron(
                    |pt, wp, r, c| integrand(&name, pt, wp, r, c),
                    &vertices,
                    degree,
                    p,
                    rm,
                    &mut cc,
                )
                .ok_or("tetrahedron none")?;
                assert!(
                    close(&got, &expect, bits),
                    "{} {got:?} vs {expect:?}",
                    row["id"]
                );
            }
            "smolyak" => {
                let bounds = bounds_of(&row, &mut cc);
                let level = row["level"].as_u64().ok_or("level")? as usize;
                let got = smolyak_gauss_legendre(
                    |pt, wp, r, c| integrand(&name, pt, wp, r, c),
                    &bounds,
                    level,
                    p,
                    rm,
                    &mut cc,
                )
                .ok_or("smolyak none")?;
                assert!(
                    close(&got.value, &expect, bits),
                    "{} {:?} vs {expect:?}",
                    row["id"],
                    got.value
                );
                assert_eq!(
                    got.evaluations,
                    row["evaluations"].as_u64().ok_or("evaluations")?,
                    "{}",
                    row["id"]
                );
                if level == 1 {
                    assert!(
                        got.error_estimate.is_inf(),
                        "level 1 estimate must be infinite"
                    );
                } else {
                    assert!(!got.error_estimate.is_negative(), "estimate sign");
                }
            }
            "adaptive_simpson" => {
                let bounds_vec = bounds_of(&row, &mut cc);
                let bounds = [
                    (copy(&bounds_vec[0].0), copy(&bounds_vec[0].1)),
                    (copy(&bounds_vec[1].0), copy(&bounds_vec[1].1)),
                ];
                let tol = parse(row["tol"].as_str().ok_or("tol")?, 256, &mut cc);
                let (got, converged) = adaptive_simpson_2d(
                    |pt, wp, r, c| integrand(&name, pt, wp, r, c),
                    &bounds,
                    SimpsonOptions {
                        tol_rel: &tol,
                        max_panels: 4096,
                    },
                    p,
                    rm,
                    &mut cc,
                )
                .map_err(|e| format!("adaptive {e:?}"))?;
                assert!(converged, "{} did not converge", row["id"]);
                assert_eq!(got.evaluations % 25, 0, "evaluations are 25 per panel");
                // The estimate is not a bound in general, but on these
                // smooth rows the true error sits inside it (with the
                // tolerance as slack for the singular sqrt row).
                let diff = ExactNum::sub_ref(&got.value, &expect, 512, RoundingMode::None).abs();
                let slack = copy(&got.error_estimate).add(&tol, 512, RM);
                assert!(
                    diff.compare(&slack) != Some(1),
                    "{} diff {diff:?} estimate {:?}",
                    row["id"],
                    got.error_estimate
                );
            }
            other => return Err(format!("unknown op {other}").into()),
        }
    }
    assert_eq!(count, 240);
    Ok(())
}

fn unit2() -> [(ExactNum, ExactNum); 2] {
    [(num(0, 256), num(1, 256)), (num(0, 256), num(1, 256))]
}

fn rat(n: i64, d: i64, p: usize) -> ExactNum {
    num(n, p).div(&num(d, p), p, RM)
}

#[test]
fn tensor_hand_rows() -> TestResult {
    let mut cc = Consts::new()?;
    let p = 256;
    // Exactness: x^3 y^3 at order 2 per dimension is 1/16 on the unit square.
    let got = tensor_gauss_legendre(
        |pt, wp, r, _c| {
            let x3 = copy(&pt[0]).mul(&pt[0], wp, r).mul(&pt[0], wp, r);
            let y3 = copy(&pt[1]).mul(&pt[1], wp, r).mul(&pt[1], wp, r);
            x3.mul(&y3, wp, r)
        },
        &unit2(),
        &[2, 2],
        p,
        RM,
        &mut cc,
    )
    .ok_or("tensor exactness")?;
    assert!(close(&got, &rat(1, 16, p), 200), "{got:?}");
    // Reversed bound flips the sign; zero width answers zero, f uncalled.
    let calls = Cell::new(0u64);
    let reversed = [(num(1, 256), num(0, 256)), (num(0, 256), num(1, 256))];
    let got = tensor_gauss_legendre(
        |pt, wp, r, c| {
            calls.set(calls.get() + 1);
            integrand("prod_x", pt, wp, r, c)
        },
        &reversed,
        &[3, 3],
        p,
        RM,
        &mut cc,
    )
    .ok_or("reversed")?;
    assert!(close(&got, &rat(-1, 4, p), 200), "{got:?}");
    let before = calls.get();
    let degenerate = [(num(1, 256), num(1, 256)), (num(0, 256), num(1, 256))];
    let got = tensor_gauss_legendre(
        |pt, wp, r, c| {
            calls.set(calls.get() + 1);
            integrand("exp_sum", pt, wp, r, c)
        },
        &degenerate,
        &[3, 3],
        p,
        RM,
        &mut cc,
    )
    .ok_or("degenerate")?;
    assert!(
        got.is_zero() && calls.get() == before,
        "zero width must not call f"
    );
    // Refusals.
    let one = |pt: &[ExactNum], wp: usize, r: RoundingMode, c: &mut Consts| {
        integrand("one", pt, wp, r, c)
    };
    assert!(
        tensor_gauss_legendre(one, &[], &[], p, RM, &mut cc).is_none(),
        "dim 0"
    );
    assert!(
        tensor_gauss_legendre(one, &unit2(), &[2], p, RM, &mut cc).is_none(),
        "orders mismatch"
    );
    assert!(
        tensor_gauss_legendre(one, &unit2(), &[0, 2], p, RM, &mut cc).is_none(),
        "order 0"
    );
    assert!(
        tensor_gauss_legendre(one, &unit2(), &[257, 1], p, RM, &mut cc).is_none(),
        "order cap"
    );
    let cube = [
        (num(0, 256), num(1, 256)),
        (num(0, 256), num(1, 256)),
        (num(0, 256), num(1, 256)),
    ];
    assert!(
        tensor_gauss_legendre(one, &cube, &[256, 256, 256], p, RM, &mut cc).is_none(),
        "points cap"
    );
    let infinite = [(num(0, 256), INF_POS), (num(0, 256), num(1, 256))];
    assert!(
        tensor_gauss_legendre(one, &infinite, &[2, 2], p, RM, &mut cc).is_none(),
        "infinite endpoint"
    );
    assert!(
        tensor_gauss_legendre(
            |_pt, _wp, _r, _c| INF_POS,
            &unit2(),
            &[2, 2],
            p,
            RM,
            &mut cc
        )
        .is_none(),
        "non-finite sample"
    );
    assert!(
        tensor_gauss_legendre(one, &unit2(), &[2, 2], 0, RM, &mut cc).is_none(),
        "p = 0"
    );
    Ok(())
}

#[test]
fn simplex_hand_rows() -> TestResult {
    let mut cc = Consts::new()?;
    let p = 256;
    let tri = [
        [num(0, 256), num(0, 256)],
        [num(1, 256), num(0, 256)],
        [num(0, 256), num(1, 256)],
    ];
    // Exactness at each offered degree, monomials of that total degree.
    let cases: [(usize, i64, i64, i64); 4] = [
        (1, 1, 0, 6),   // int x = 1/6
        (2, 1, 1, 24),  // int xy = 1/24
        (3, 2, 1, 60),  // int x^2 y = 1/60
        (5, 4, 1, 210), // int x^4 y = 1/210
    ];
    for (degree, a, b, den) in cases {
        let got = simplex_triangle(
            |pt, wp, r, _c| {
                let mut out = num(1, wp);
                for _ in 0..a {
                    out = out.mul(&pt[0], wp, r);
                }
                for _ in 0..b {
                    out = out.mul(&pt[1], wp, r);
                }
                out
            },
            &tri,
            degree,
            p,
            RM,
            &mut cc,
        )
        .ok_or("triangle exactness")?;
        assert!(
            close(&got, &rat(1, den, p), 200),
            "degree {degree}: {got:?}"
        );
    }
    // Vertex order does not matter.
    let permuted = [
        [num(0, 256), num(1, 256)],
        [num(0, 256), num(0, 256)],
        [num(1, 256), num(0, 256)],
    ];
    let a = simplex_triangle(
        |pt, wp, r, c| integrand("exp_sum", pt, wp, r, c),
        &tri,
        5,
        p,
        RM,
        &mut cc,
    )
    .ok_or("a")?;
    let b = simplex_triangle(
        |pt, wp, r, c| integrand("exp_sum", pt, wp, r, c),
        &permuted,
        5,
        p,
        RM,
        &mut cc,
    )
    .ok_or("b")?;
    assert!(close(&a, &b, 200), "vertex order");
    // Degenerate and bad degree.
    let calls = Cell::new(0u64);
    let collinear = [
        [num(0, 256), num(0, 256)],
        [num(1, 256), num(1, 256)],
        [num(2, 256), num(2, 256)],
    ];
    let got = simplex_triangle(
        |pt, wp, r, c| {
            calls.set(calls.get() + 1);
            integrand("one", pt, wp, r, c)
        },
        &collinear,
        3,
        p,
        RM,
        &mut cc,
    )
    .ok_or("degenerate triangle")?;
    assert!(got.is_zero() && calls.get() == 0, "degenerate triangle");
    assert!(
        simplex_triangle(
            |pt, wp, r, c| integrand("one", pt, wp, r, c),
            &tri,
            4,
            p,
            RM,
            &mut cc
        )
        .is_none(),
        "degree 4 not offered"
    );
    let tet = [
        [num(0, 256), num(0, 256), num(0, 256)],
        [num(1, 256), num(0, 256), num(0, 256)],
        [num(0, 256), num(1, 256), num(0, 256)],
        [num(0, 256), num(0, 256), num(1, 256)],
    ];
    let tet_cases: [(usize, i64, i64, i64); 3] = [
        (1, 1, 0, 24),  // int x = 1/24
        (2, 1, 1, 120), // int xy = 1/120
        (3, 2, 1, 360), // int x^2 y = 1/360
    ];
    for (degree, a, b, den) in tet_cases {
        let got = simplex_tetrahedron(
            |pt, wp, r, _c| {
                let mut out = num(1, wp);
                for _ in 0..a {
                    out = out.mul(&pt[0], wp, r);
                }
                for _ in 0..b {
                    out = out.mul(&pt[1], wp, r);
                }
                out
            },
            &tet,
            degree,
            p,
            RM,
            &mut cc,
        )
        .ok_or("tetrahedron exactness")?;
        assert!(
            close(&got, &rat(1, den, p), 200),
            "tet degree {degree}: {got:?}"
        );
    }
    assert!(
        simplex_tetrahedron(
            |pt, wp, r, c| integrand("one", pt, wp, r, c),
            &tet,
            4,
            p,
            RM,
            &mut cc
        )
        .is_none(),
        "tet degree 4"
    );
    Ok(())
}

#[test]
fn adaptive_simpson_hand_rows() -> TestResult {
    let mut cc = Consts::new()?;
    let p = 128;
    let tol = parse("1e-10", 256, &mut cc);
    let (got, converged) = adaptive_simpson_2d(
        |pt, wp, r, c| integrand("exp_sum", pt, wp, r, c),
        &unit2(),
        SimpsonOptions {
            tol_rel: &tol,
            max_panels: 4096,
        },
        p,
        RM,
        &mut cc,
    )
    .map_err(|e| format!("{e:?}"))?;
    assert!(
        converged,
        "exp_sum must converge: value {:?} estimate {:?} evals {}",
        got.value, got.error_estimate, got.evaluations
    );
    let e = parse(
        "2.7182818284590452353602874713526624977572470936999595749669676277240766303535",
        512,
        &mut cc,
    );
    let want = e.sub(&num(1, 512), 512, RM);
    let want = copy(&want).mul(&want, 512, RM);
    assert!(close(&got.value, &want, 35), "{:?} vs {want:?}", got.value);
    assert!(
        got.error_estimate.compare(&tol) != Some(1) || close(&got.error_estimate, &tol, 2),
        "estimate {:?}",
        got.error_estimate
    );
    // A one-panel budget with a tight tolerance answers honestly, unconverged.
    let tight = parse("1e-30", 256, &mut cc);
    let (_got, converged) = adaptive_simpson_2d(
        |pt, wp, r, c| integrand("exp_sum", pt, wp, r, c),
        &unit2(),
        SimpsonOptions {
            tol_rel: &tight,
            max_panels: 1,
        },
        p,
        RM,
        &mut cc,
    )
    .map_err(|e| format!("{e:?}"))?;
    assert!(!converged, "one panel cannot meet 1e-30");
    // Refusals.
    let negative = num(-1, 256);
    assert_eq!(
        adaptive_simpson_2d(
            |pt, wp, r, c| integrand("one", pt, wp, r, c),
            &unit2(),
            SimpsonOptions {
                tol_rel: &negative,
                max_panels: 16
            },
            p,
            RM,
            &mut cc
        )
        .map(|_| ()),
        Err(QuadratureError::InvalidArgument)
    );
    assert_eq!(
        adaptive_simpson_2d(
            |pt, wp, r, c| integrand("one", pt, wp, r, c),
            &unit2(),
            SimpsonOptions {
                tol_rel: &tol,
                max_panels: 0
            },
            p,
            RM,
            &mut cc
        )
        .map(|_| ()),
        Err(QuadratureError::InvalidArgument)
    );
    assert_eq!(
        adaptive_simpson_2d(
            |_pt, _wp, _r, _c| INF_POS,
            &unit2(),
            SimpsonOptions {
                tol_rel: &tol,
                max_panels: 16
            },
            p,
            RM,
            &mut cc
        )
        .map(|_| ()),
        Err(QuadratureError::NotConverged)
    );
    Ok(())
}

#[test]
fn smolyak_hand_rows() -> TestResult {
    let mut cc = Consts::new()?;
    let p = 256;
    // Level 1 is the tensor midpoint rule: exp_sum at (1/2, 1/2) is e.
    let got = smolyak_gauss_legendre(
        |pt, wp, r, c| integrand("exp_sum", pt, wp, r, c),
        &unit2(),
        1,
        p,
        RM,
        &mut cc,
    )
    .ok_or("level 1")?;
    let e = parse(
        "2.7182818284590452353602874713526624977572470936999595749669676277240766303535",
        512,
        &mut cc,
    );
    assert!(close(&got.value, &e, 200), "{:?}", got.value);
    assert!(
        got.error_estimate.is_inf() && got.evaluations == 1,
        "level 1 estimate/evals"
    );
    // Exactness: level 3 (total degree 5) on x^2+y^2+z^2 over [-1,1]^3 is 8.
    let cube = [
        (num(-1, 256), num(1, 256)),
        (num(-1, 256), num(1, 256)),
        (num(-1, 256), num(1, 256)),
    ];
    let got = smolyak_gauss_legendre(
        |pt, wp, r, c| integrand("sum_x2", pt, wp, r, c),
        &cube,
        3,
        p,
        RM,
        &mut cc,
    )
    .ok_or("level 3 exactness")?;
    assert!(close(&got.value, &num(8, p), 200), "{:?}", got.value);
    // Evaluation count: d=2 level 3 is 16 points plus 5 for level 2.
    let got = smolyak_gauss_legendre(
        |pt, wp, r, c| integrand("exp_sum", pt, wp, r, c),
        &unit2(),
        3,
        p,
        RM,
        &mut cc,
    )
    .ok_or("level 3 evals")?;
    assert_eq!(got.evaluations, 21);
    // Convergence toward (e-1)^2 as the level rises.
    let want = e.sub(&num(1, 512), 512, RM);
    let want = copy(&want).mul(&want, 512, RM);
    let mut prev_bits = -1i64;
    for level in 2..=5 {
        let got = smolyak_gauss_legendre(
            |pt, wp, r, c| integrand("exp_sum", pt, wp, r, c),
            &unit2(),
            level,
            p,
            RM,
            &mut cc,
        )
        .ok_or("convergence")?;
        let diff = ExactNum::sub_ref(&got.value, &want, 512, RoundingMode::None);
        let bits = -diff.exponent().unwrap_or(-1000);
        assert!(
            bits > prev_bits,
            "level {level} bits {bits} after {prev_bits}"
        );
        prev_bits = bits;
    }
    // Refusals: level 0, and an over-cap level that must not call f.
    assert!(
        smolyak_gauss_legendre(
            |pt, wp, r, c| integrand("one", pt, wp, r, c),
            &unit2(),
            0,
            p,
            RM,
            &mut cc
        )
        .is_none(),
        "level 0"
    );
    let calls = Cell::new(0u64);
    let five = [
        (num(0, 256), num(1, 256)),
        (num(0, 256), num(1, 256)),
        (num(0, 256), num(1, 256)),
        (num(0, 256), num(1, 256)),
        (num(0, 256), num(1, 256)),
    ];
    assert!(
        smolyak_gauss_legendre(
            |pt, wp, r, c| {
                calls.set(calls.get() + 1);
                integrand("one", pt, wp, r, c)
            },
            &five,
            12,
            p,
            RM,
            &mut cc,
        )
        .is_none()
            && calls.get() == 0,
        "over-cap level refuses before evaluating"
    );
    Ok(())
}
