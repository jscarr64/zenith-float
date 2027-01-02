//! Mutation kill rows for the cubature / Smolyak kernels.
//!
//! Manifest (bound-layer column style: fn_path, mutant_id, mutation, suite).
//! `scripts/check_cubature_mutants.py` applies each mutation, runs this
//! suite for the num mutants and the bound `cubature` test for the bound
//! mutants, and requires every mutant KILLED. D493+ continues the shared
//! D numbering (splines D456-D492).
//!
//! zenith-float-num/src/cubature.rs:tensor_body D493 half-width sign cubature_mutant_kills
//! zenith-float-num/src/cubature.rs:tensor_body D494 midpoint sign cubature_mutant_kills
//! zenith-float-num/src/cubature.rs:tensor_body D495 weight product cubature_mutant_kills
//! zenith-float-num/src/cubature.rs:tensor_body D496 sum sign cubature_mutant_kills
//! zenith-float-num/src/cubature.rs:MAX_CUBATURE_ORDER D497 order cap shrunk cubature_mutant_kills
//! zenith-float-num/src/cubature.rs:MAX_CUBATURE_POINTS D498 points cap shrunk cubature_mutant_kills
//! zenith-float-num/src/cubature.rs:box_state D499 degenerate test cubature_mutant_kills
//! zenith-float-num/src/cubature.rs:triangle_rule D500 degree2 orbit cubature_mutant_kills
//! zenith-float-num/src/cubature.rs:triangle_rule D501 degree3 centroid sign cubature_mutant_kills
//! zenith-float-num/src/cubature.rs:triangle_rule D502 degree3 orbit weight cubature_mutant_kills
//! zenith-float-num/src/cubature.rs:triangle_rule D503 degree5 weight denom cubature_mutant_kills
//! zenith-float-num/src/cubature.rs:triangle_rule D504 degree5 orbit sign cubature_mutant_kills
//! zenith-float-num/src/cubature.rs:tetrahedron_rule D505 degree2 orbit sign cubature_mutant_kills
//! zenith-float-num/src/cubature.rs:tetrahedron_rule D506 degree3 centroid sign cubature_mutant_kills
//! zenith-float-num/src/cubature.rs:simplex_body D507 determinant sign cubature_mutant_kills
//! zenith-float-num/src/cubature.rs:simplex_body D508 barycentric coord cubature_mutant_kills
//! zenith-float-num/src/cubature.rs:simpson_panel D509 coarse divisor cubature_mutant_kills
//! zenith-float-num/src/cubature.rs:simpson_panel D510 fine divisor cubature_mutant_kills
//! zenith-float-num/src/cubature.rs:simpson_panel D511 Richardson divisor cubature_mutant_kills
//! zenith-float-num/src/cubature.rs:simpson_panel D512 split direction cubature_mutant_kills
//! zenith-float-num/src/cubature.rs:adaptive_simpson_2d D513 tolerance scale cubature_mutant_kills
//! zenith-float-num/src/cubature.rs:adaptive_simpson_2d D514 tolerance floor cubature_mutant_kills
//! zenith-float-num/src/cubature.rs:smolyak_body D515 combination sign cubature_mutant_kills
//! zenith-float-num/src/cubature.rs:smolyak_body D516 binomial index cubature_mutant_kills
//! zenith-float-num/src/cubature.rs:smolyak_body D517 level order cubature_mutant_kills
//! zenith-float-num/src/cubature.rs:smolyak_body D518 combination range cubature_mutant_kills
//! zenith-float-num/src/cubature.rs:smolyak_gauss_legendre D519 estimate difference cubature_mutant_kills
//! zenith-float-num/src/cubature.rs:finish D520 rounding mode lost cubature_mutant_kills
//! zenith-float-bound/src/cubature.rs:boole_panel D521 Boole coefficient cubature (bound)
//! zenith-float-bound/src/cubature.rs:finish_boole_panel D522 Boole denominator cubature (bound)
//! zenith-float-bound/src/cubature.rs:BOOLE_DENOM D523 remainder denominator cubature (bound)
//! zenith-float-bound/src/cubature.rs:finish_boole_panel D524 remainder power cubature (bound)
//! zenith-float-bound/src/cubature.rs:box_volume D525 volume product cubature (bound)
//! zenith-float-bound/src/cubature.rs:panel_ball D526 panel radius cubature (bound)
//! zenith-float-bound/src/cubature.rs:TARGET_EXTRA_BITS D527 radius target cubature (bound)
//! zenith-float-bound/src/cubature.rs:run D528 split dimension cycle cubature (bound)
//! zenith-float-bound/src/cubature.rs:run D529 orientation sign cubature (bound)
//! zenith-float-bound/src/cubature.rs:MAX_BOOLE_DIM D530 Boole dim cap cubature (bound)
//! zenith-float-bound/src/cubature.rs:MAX_BOX_DIM D531 box dim cap cubature (bound)
//! zenith-float-bound/src/cubature.rs:check_prec D532 prec check inverted cubature (bound)

use std::cell::Cell;
use zenith_float_num::{
    adaptive_simpson_2d, simplex_tetrahedron, simplex_triangle, smolyak_gauss_legendre,
    tensor_gauss_legendre, Consts, ExactNum, Radix, RoundingMode, SimpsonOptions,
};

const RM: RoundingMode = RoundingMode::ToEven;
const P: usize = 128;

fn num(v: i64) -> ExactNum {
    ExactNum::from(v).add(&ExactNum::from_u8(0, P), P, RM)
}

fn rat(n: i64, d: i64) -> ExactNum {
    num(n).div(&num(d), P, RM)
}

fn copy(x: &ExactNum) -> ExactNum {
    x.add_full_prec(&ExactNum::from(0i64))
}

fn near(got: &ExactNum, want: &ExactNum, bits: i64) -> bool {
    let diff = ExactNum::sub_ref(got, want, 512, RoundingMode::None);
    diff.is_zero()
        || diff.exponent().unwrap_or(i64::MAX) <= want.exponent().unwrap_or(0).max(0) - bits
}

fn unit2() -> [(ExactNum, ExactNum); 2] {
    [(num(0), num(1)), (num(0), num(1))]
}

fn exp_sum(pt: &[ExactNum], wp: usize, r: RoundingMode, cc: &mut Consts) -> ExactNum {
    let sum = pt.iter().fold(num(0), |acc, x| acc.add(x, wp, r));
    sum.exp(wp, r, cc)
}

fn prod_xy(pt: &[ExactNum], wp: usize, r: RoundingMode, _cc: &mut Consts) -> ExactNum {
    copy(&pt[0]).mul(&pt[1], wp, r)
}

#[test]
fn cubature_mutant_kill_rows() -> Result<(), Box<dyn std::error::Error>> {
    let mut cc = Consts::new()?;
    // Tensor: xy over [0,2]x[0,1] at order 3 is 1; order 5 x 4 points.
    let box21 = [(num(0), num(2)), (num(0), num(1))];
    let v = tensor_gauss_legendre(prod_xy, &box21, &[3, 3], P, RM, &mut cc).ok_or("tensor")?;
    assert!(near(&v, &num(1), 100), "tensor xy {v:?}");
    let v =
        tensor_gauss_legendre(exp_sum, &unit2(), &[5, 4], P, RM, &mut cc).ok_or("tensor points")?;
    assert!(v.is_positive(), "tensor 20 points");
    // Degenerate box: zero without calling f; reversed box is not degenerate.
    let calls = Cell::new(0u64);
    let degenerate = [(num(1), num(1)), (num(0), num(1))];
    let v = tensor_gauss_legendre(
        |pt, wp, r, c| {
            calls.set(calls.get() + 1);
            exp_sum(pt, wp, r, c)
        },
        &degenerate,
        &[3, 3],
        P,
        RM,
        &mut cc,
    )
    .ok_or("degenerate")?;
    assert!(v.is_zero() && calls.get() == 0, "degenerate");
    let reversed = [(num(1), num(0)), (num(0), num(1))];
    let v = tensor_gauss_legendre(prod_xy, &reversed, &[3, 3], P, RM, &mut cc).ok_or("reversed")?;
    assert!(near(&v, &rat(-1, 4), 100), "reversed {v:?}");
    // Simplex exactness rows (unit triangle / tetrahedron).
    let tri = [[num(0), num(0)], [num(1), num(0)], [num(0), num(1)]];
    for (degree, den) in [(2usize, 24i64), (3, 60), (5, 210)] {
        let (a, b) = match degree {
            2 => (1, 1),
            3 => (2, 1),
            _ => (4, 1),
        };
        let v = simplex_triangle(
            |pt, wp, r, _c| {
                let mut out = num(1);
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
            P,
            RM,
            &mut cc,
        )
        .ok_or("triangle")?;
        assert!(
            near(&v, &rat(1, den), 100),
            "triangle degree {degree} {v:?}"
        );
    }
    // Permuted vertices: determinant sign must not flip the answer.
    let permuted = [[num(0), num(0)], [num(0), num(1)], [num(1), num(0)]];
    let v = simplex_triangle(exp_sum, &permuted, 5, P, RM, &mut cc).ok_or("permuted")?;
    let w = simplex_triangle(exp_sum, &tri, 5, P, RM, &mut cc).ok_or("plain")?;
    assert!(near(&v, &w, 100), "permuted {v:?} vs {w:?}");
    let tet = [
        [num(0), num(0), num(0)],
        [num(1), num(0), num(0)],
        [num(0), num(1), num(0)],
        [num(0), num(0), num(1)],
    ];
    for (degree, den) in [(2usize, 120i64), (3, 360)] {
        let (a, b) = if degree == 2 { (1, 1) } else { (2, 1) };
        let v = simplex_tetrahedron(
            |pt, wp, r, _c| {
                let mut out = num(1);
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
            P,
            RM,
            &mut cc,
        )
        .ok_or("tetrahedron")?;
        assert!(
            near(&v, &rat(1, den), 100),
            "tetrahedron degree {degree} {v:?}"
        );
    }
    // Adaptive Simpson: value, estimate scale, directional splitting.
    let tol = ExactNum::parse("1e-10", Radix::Dec, P, RM, &mut cc);
    let (got, converged) = adaptive_simpson_2d(
        exp_sum,
        &unit2(),
        SimpsonOptions {
            tol_rel: &tol,
            max_panels: 4096,
        },
        P,
        RM,
        &mut cc,
    )
    .map_err(|e| format!("{e:?}"))?;
    assert!(converged, "adaptive exp converged");
    let e = ExactNum::parse(
        "2.7182818284590452353602874713526624977572470936999595749669676277240766303535",
        Radix::Dec,
        512,
        RM,
        &mut cc,
    );
    let em1 = copy(&e).sub(&num(1), 512, RM);
    let want = copy(&em1).mul(&em1, 512, RM);
    assert!(
        near(&got.value, &want, 30),
        "adaptive value {:?}",
        got.value
    );
    assert!(
        got.evaluations <= 50000,
        "estimate {:?} evals {}",
        got.error_estimate,
        got.evaluations
    );
    // sqrt(x) varies only in x: directional splitting converges in a
    // small panel budget; splitting the wrong way does not.
    let tol8 = ExactNum::parse("1e-8", Radix::Dec, P, RM, &mut cc);
    let (got, converged) = adaptive_simpson_2d(
        |pt, wp, r, _c| copy(&pt[0]).sqrt(wp, r),
        &unit2(),
        SimpsonOptions {
            tol_rel: &tol8,
            max_panels: 256,
        },
        P,
        RM,
        &mut cc,
    )
    .map_err(|e| format!("{e:?}"))?;
    assert!(
        converged,
        "sqrt directional converged, evals {}",
        got.evaluations
    );
    assert!(
        near(&got.value, &rat(2, 3), 20),
        "sqrt value {:?}",
        got.value
    );
    // Zero tolerance: the working-precision floor must not stop early.
    let zero_tol = num(0);
    let (got, _converged) = adaptive_simpson_2d(
        exp_sum,
        &unit2(),
        SimpsonOptions {
            tol_rel: &zero_tol,
            max_panels: 64,
        },
        64,
        RM,
        &mut cc,
    )
    .map_err(|e| format!("{e:?}"))?;
    assert!(
        near(&got.value, &want, 25),
        "zero tol value {:?}",
        got.value
    );
    // Smolyak: exactness, evaluation count, estimate.
    let cube = [(num(-1), num(1)), (num(-1), num(1)), (num(-1), num(1))];
    let got = smolyak_gauss_legendre(
        |pt, wp, r, _c| {
            pt.iter()
                .fold(num(0), |acc, x| acc.add(&copy(x).mul(x, wp, r), wp, r))
        },
        &cube,
        3,
        P,
        RM,
        &mut cc,
    )
    .ok_or("smolyak exactness")?;
    assert!(
        near(&got.value, &num(8), 100),
        "smolyak sum_x2 {:?}",
        got.value
    );
    // Exact level-2 rule value (mpmath golden smolyak-190): a doubled
    // order or an extended combination range moves it far outside 80 bits.
    let got2 =
        smolyak_gauss_legendre(exp_sum, &unit2(), 2, P, RM, &mut cc).ok_or("smolyak level 2")?;
    let want2 = ExactNum::parse(
        "2.94638277010031429832174931981320134504395292300517341317437",
        Radix::Dec,
        512,
        RM,
        &mut cc,
    );
    assert!(
        near(&got2.value, &want2, 80),
        "smolyak level 2 {:?}",
        got2.value
    );
    let got =
        smolyak_gauss_legendre(exp_sum, &unit2(), 4, P, RM, &mut cc).ok_or("smolyak level 4")?;
    assert_eq!(got.evaluations, 44 + 16, "smolyak evaluations");
    assert!(near(&got.value, &want, 18), "smolyak value {:?}", got.value);
    assert!(
        !got.error_estimate.is_negative() && got.error_estimate.exponent().unwrap_or(0) < -10,
        "smolyak estimate {:?}",
        got.error_estimate
    );
    // Rounding mode: Up answers at or above ToEven, and differs here.
    let up = tensor_gauss_legendre(exp_sum, &unit2(), &[3, 3], 53, RoundingMode::Up, &mut cc)
        .ok_or("up")?;
    let even = tensor_gauss_legendre(exp_sum, &unit2(), &[3, 3], 53, RM, &mut cc).ok_or("even")?;
    assert!(
        up.compare(&even) == Some(1),
        "Up {up:?} above ToEven {even:?}"
    );
    Ok(())
}
