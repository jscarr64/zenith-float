//! Slice LA1: Cholesky factorisation of a symmetric positive definite `BallMat` (`BallCholesky`), the
//! `LDLᵀ` factorisation (`BallLdl`), `is_spd`, and the SPD log-determinant; a certified non-SPD pivot is
//! `BoundError::NotPositiveDefinite` (CONTRACT 16.LA1.1 to 16.LA1.8, with 16.LA.2 to 16.LA.6).
//!
//! Owner: slice LA1. Only that slice edits this file. Contract text: `docs/CONTRACT.md` section "Slice LA1";
//! harness rows: `tests/harness/slice_cholesky.rs`; goldens: `tests/goldens/slices/cholesky/`;
//! mutants: `tools/mutants/manifest.d/cholesky.txt` (1000 to 1014).
//!
//! The input is read as the ball of symmetric matrices whose lower triangle lies in the lower-triangle
//! balls; the upper triangle is read only by the `NotSymmetric` check (16.LA1.2). Every factorisation
//! works at `w = prec + 64 + 2·⌈log2(n + 1)⌉` (16.LA.6, capped at `MAX_WORKING_WIDTH`, so it may lie
//! above `MAX_PRECISION`) with each sum as one 16.S6.7 product entry (`sub_pairs`), and rounds outward
//! to `prec` once at the end, with no retry. A pivot whose lower bound is `> 0` continues, a pivot whose
//! upper bound is `≤ 0` is the certified `NotPositiveDefinite "a"`, and a pivot straddling 0 is
//! `Resource "undecided_pivot"` (16.LA.2). `logdet_spd` is `2·Σ ln g_kk` through S3 `Ball::ln`;
//! near the ceiling, where `ln` has no working-width form, it is an honest `Resource` (16.S3.2),
//! except for exact unit diagonal entries and the empty factor, whose log-determinant is exactly 0.

use core::cmp::Ordering;

use zenith_float_num::ExactNum;

use crate::array::{BallMat, BallVec};
use crate::ball::Ball;
use crate::error::{BoundError, BoundResult};
use crate::matrix::{
    check_prec, dot_pairs, is_exact_zero, la_work_prec, mismatch, reserve, resource, round_out,
    sub_pairs,
};
use crate::policy::DomainPolicy;
use crate::precision::{Precision, MAX_PRECISION};
use crate::tri::Tri;

/// Guard bits `Ball::ln` needs above its `prec` (16.S3.2); a `logdet_spd` call whose `prec` leaves no
/// room for them is `Resource`, never a capped or wrong value.
const LN_GUARD_BITS: Precision = 64;

/// Cholesky factor `G` (lower, `A = G·Gᵀ`) of an SPD ball matrix (CONTRACT 16.LA1.1). The diagonal
/// balls of `G` were certified `> 0` at the working precision before the outward rounding to the
/// factorisation `prec`; a later `solve`/`quad_form`/`logdet_spd` at a coarser `prec` re-classifies
/// them (16.LA.2 computed triangles).
#[derive(Debug)]
pub struct BallCholesky {
    g: BallMat,
}

/// `A = L·diag(d)·Lᵀ` with unit lower `L` and certified positive `d` (CONTRACT 16.LA1.1).
#[derive(Debug)]
pub struct BallLdl {
    l: BallMat,
    d: BallVec,
}

/// The exact ball `v ± 0` at `prec` (a working width above `MAX_PRECISION` is allowed).
fn exact(v: i64, prec: Precision) -> BoundResult<Ball> {
    Ball::exact_w(ExactNum::from(v), prec)
}

/// `x` widened to `prec` (`0 + x` by S1 `add`; exact when the midpoint fits in `prec` bits, an
/// outward rounding term otherwise, so the result always encloses `x`).
fn widen(x: &Ball, prec: Precision) -> BoundResult<Ball> {
    exact(0, prec)?.add_w(x, prec)
}

/// Row-major index `i·n + j`, checked.
fn at(op: &'static str, i: usize, n: usize, j: usize) -> BoundResult<usize> {
    i.checked_mul(n)
        .and_then(|r| r.checked_add(j))
        .ok_or_else(|| resource(op, "index overflow"))
}

fn entry<'v>(op: &'static str, v: &'v [Ball], k: usize) -> BoundResult<&'v Ball> {
    v.get(k).ok_or_else(|| resource(op, "index out of range"))
}

fn slot<'v>(op: &'static str, v: &'v mut [Ball], k: usize) -> BoundResult<&'v mut Ball> {
    v.get_mut(k)
        .ok_or_else(|| resource(op, "index out of range"))
}

fn size(op: &'static str, n: usize) -> BoundResult<usize> {
    n.checked_mul(n)
        .ok_or_else(|| resource(op, "result storage cannot be reserved"))
}

/// Whether the ball certainly excludes 0, decided exactly: `r < |m|` (an `Infinity` radius never does).
fn excludes_zero(b: &Ball) -> bool {
    matches!(b.rad().cmp_exact_num(b.mid()), Some(Ordering::Less))
}

/// The certified classification of one pivot ball (16.LA1.2, 16.LA.2), decided exactly from the
/// midpoint sign and `r` against `|m|`; an `Infinity` radius is undecided (16.LA.3).
#[derive(Debug, PartialEq, Eq)]
enum Pivot {
    /// Lower bound `> 0`: every matrix in the ball has this pivot positive.
    Positive,
    /// Upper bound `≤ 0`: with every earlier pivot certified positive, every symmetric matrix in
    /// the ball fails to be positive definite.
    NonPositive,
    /// The ball straddles 0 without a certificate either way.
    Undecided,
}

fn classify_pivot(p: &Ball) -> Pivot {
    let m = p.mid();
    match p.rad().cmp_exact_num(m) {
        Some(Ordering::Less) if !m.is_negative() && !m.is_zero() => Pivot::Positive,
        Some(Ordering::Less | Ordering::Equal) if m.is_negative() && !m.is_zero() => {
            Pivot::NonPositive
        }
        Some(Ordering::Equal) if m.is_zero() => Pivot::NonPositive,
        _ => Pivot::Undecided,
    }
}

/// The `NotPositiveDefinite` refusal of a certified non-positive pivot (16.LA1.2).
fn not_spd(op: &'static str) -> BoundError {
    BoundError::NotPositiveDefinite { op, detail: "a" }
}

/// 16.LA.3 error order, first part: `prec`, then square shape. Returns `(n, w)` with `w` the
/// 16.LA.6 working precision. Storage reservation and the symmetry check follow in the caller, in
/// that order, before any arithmetic.
fn prepare(op: &'static str, a: &BallMat, prec: Precision) -> BoundResult<(usize, Precision)> {
    check_prec(op, prec)?;
    let n = a.nrows();
    if a.ncols() != n {
        return Err(mismatch(op, "rectangular"));
    }
    Ok((n, la_work_prec(prec, n)))
}

/// `NotSymmetric "a"` when some pair `a_ij`, `a_ji` are disjoint balls, so the ball holds no
/// symmetric matrix (16.LA.2). Overlapping or undecided pairs pass: the lower triangle is read.
fn check_symmetric(op: &'static str, a: &BallMat, n: usize) -> BoundResult<()> {
    for i in 0..n {
        for j in 0..i {
            let lower = a
                .get(i, j)
                .ok_or_else(|| resource(op, "index out of range"))?;
            let upper = a
                .get(j, i)
                .ok_or_else(|| resource(op, "index out of range"))?;
            if lower.overlaps(upper) == Tri::False {
                return Err(BoundError::NotSymmetric { op, detail: "a" });
            }
        }
    }
    Ok(())
}

/// The lower-triangle entry `a_ij` (`i ≥ j`) of the input, by borrow.
fn a_entry<'a>(op: &'static str, a: &'a BallMat, i: usize, j: usize) -> BoundResult<&'a Ball> {
    a.get(i, j)
        .ok_or_else(|| resource(op, "index out of range"))
}

/// Rounds every working-precision entry outward to `prec` once (16.LA.6).
fn round_all(op: &'static str, v: Vec<Ball>, prec: Precision) -> BoundResult<Vec<Ball>> {
    let mut out = reserve(op, v.len())?;
    for x in v {
        out.push(round_out(op, x, prec)?);
    }
    Ok(out)
}

/// `ln x` for a diagonal ball `x` already certified `> 0`, at the widest precision `Ball::ln`
/// accepts for this call: `min(w, MAX_PRECISION - 64)`, so the guard bits of 16.S3.2 fit under the
/// ceiling. An exact `1 ± 0` contributes exactly 0 at every `prec`, including `MAX_PRECISION`;
/// any other entry at `prec > MAX_PRECISION - 64` is `Resource`, as `Ball::ln` itself refuses
/// there (16.S3.2), never a value computed at a silently capped precision.
fn ln_positive(op: &'static str, x: &Ball, prec: Precision, w: Precision) -> BoundResult<Ball> {
    if x.is_exact() && x.mid() == &ExactNum::from(1i64) {
        return exact(0, w);
    }
    let cap = MAX_PRECISION
        .checked_sub(LN_GUARD_BITS)
        .ok_or_else(|| resource(op, "ln working precision exceeds MAX_PRECISION"))?;
    if prec > cap {
        return Err(resource(
            op,
            "working precision prec + 64 exceeds MAX_PRECISION",
        ));
    }
    x.ln(w.min(cap), &DomainPolicy::Strict)
}

/// 16.LA.2 computed triangles: classify every diagonal ball of the stored factor `g` before a
/// triangular solve or `ln` sees it. Exactly `0 ± 0` is the certified `Singular "singular"` for
/// the factor ball; a diagonal containing 0 otherwise (or a negative midpoint, which a factor
/// from `cholesky` cannot carry) is `Resource "undecided_pivot"`, never a claim about `A`.
fn check_g_diag(op: &'static str, g: &BallMat) -> BoundResult<()> {
    for k in 0..g.nrows() {
        let d = a_entry(op, g, k, k)?;
        if is_exact_zero(d) {
            return Err(BoundError::Singular {
                op,
                detail: "singular",
            });
        }
        if !excludes_zero(d) || d.mid().is_negative() {
            return Err(resource(op, "undecided_pivot"));
        }
    }
    Ok(())
}

impl BallMat {
    /// Cholesky factorisation (CONTRACT 16.LA1.1, 16.LA1.2): lower `G` with `A = G·Gᵀ`, enclosing
    /// the exact factor of every symmetric matrix in the ball (16.LA1.3). Computed at the 16.LA.6
    /// working precision and rounded outward to `prec` once; the strict upper triangle of `G` is
    /// exactly `0 ± 0`. An empty (`0×0`) input gives an empty factor.
    ///
    /// # Errors
    /// In 16.LA.3 order: `InvalidArgument` for `prec` outside `MIN_PRECISION..=MAX_PRECISION`
    /// (checked first, so `prec > MAX_PRECISION` is refused before shape or values);
    /// `DimensionMismatch "rectangular"` for a non-square input; `Resource` for storage;
    /// `NotSymmetric "a"` for a disjoint pair; then the first pivot failure in index order:
    /// `NotPositiveDefinite "a"` for a pivot with upper bound `≤ 0`, `Resource
    /// "undecided_pivot"` for a pivot straddling 0 or a computed `g_kk` reaching 0.
    pub fn cholesky(&self, prec: Precision) -> BoundResult<BallCholesky> {
        const OP: &str = "BallMat::cholesky";
        let (n, w) = prepare(OP, self, prec)?;
        let mut g: Vec<Ball> = reserve(OP, size(OP, n)?)?;
        for _ in 0..size(OP, n)? {
            g.push(exact(0, w)?);
        }
        check_symmetric(OP, self, n)?;
        for k in 0..n {
            // p_k = a_kk - Σ_{j<k} g_kj² as one 16.S6.7 product entry (16.LA1.2).
            let row_k: Vec<&Ball> = (0..k)
                .map(|j| entry(OP, &g, at(OP, k, n, j)?))
                .collect::<BoundResult<Vec<&Ball>>>()?;
            let pivot = sub_pairs(
                OP,
                a_entry(OP, self, k, k)?,
                row_k.iter().map(|x| (*x, *x)),
                k,
                w,
            )?;
            match classify_pivot(&pivot) {
                Pivot::Positive => {}
                Pivot::NonPositive => return Err(not_spd(OP)),
                Pivot::Undecided => return Err(resource(OP, "undecided_pivot")),
            }
            let gkk = pivot.sqrt_w(w, &DomainPolicy::Strict)?;
            if !excludes_zero(&gkk) {
                return Err(resource(OP, "undecided_pivot"));
            }
            *slot(OP, &mut g, at(OP, k, n, k)?)? = widen(&gkk, w)?;
            for i in (k..n).skip(1) {
                // g_ik = (a_ik - Σ_{j<k} g_ij·g_kj) / g_kk (16.LA1.2).
                let num = {
                    let row_i: Vec<&Ball> = (0..k)
                        .map(|j| entry(OP, &g, at(OP, i, n, j)?))
                        .collect::<BoundResult<Vec<&Ball>>>()?;
                    let row_k: Vec<&Ball> = (0..k)
                        .map(|j| entry(OP, &g, at(OP, k, n, j)?))
                        .collect::<BoundResult<Vec<&Ball>>>()?;
                    sub_pairs(
                        OP,
                        a_entry(OP, self, i, k)?,
                        row_i.iter().zip(row_k.iter()).map(|(x, y)| (*x, *y)),
                        k,
                        w,
                    )?
                };
                let gik = num.div_w(&gkk, w)?;
                *slot(OP, &mut g, at(OP, i, n, k)?)? = gik;
            }
        }
        Ok(BallCholesky {
            g: BallMat::from_balls(n, n, round_all(OP, g, prec)?)?,
        })
    }

    /// `LDLᵀ` factorisation (CONTRACT 16.LA1.1, 16.LA1.2): unit lower `L` and diagonal `d` with
    /// `A = L·diag(d)·Lᵀ`, enclosing the exact factors of every symmetric matrix in the ball
    /// (16.LA1.3). Like `cholesky`, this is the SPD form: a certified non-positive pivot `d_k`
    /// is refused, not returned. Computed at the 16.LA.6 working precision and rounded outward
    /// to `prec` once; the diagonal of `L` is exactly `1 ± 0` and its strict upper triangle
    /// exactly `0 ± 0`. An empty input gives empty factors.
    ///
    /// # Errors
    /// As [`BallMat::cholesky`].
    pub fn ldl(&self, prec: Precision) -> BoundResult<BallLdl> {
        const OP: &str = "BallMat::ldl";
        let (n, w) = prepare(OP, self, prec)?;
        let mut l: Vec<Ball> = reserve(OP, size(OP, n)?)?;
        for i in 0..n {
            for j in 0..n {
                l.push(exact(i64::from(i == j), w)?);
            }
        }
        let mut d: Vec<Ball> = reserve(OP, n)?;
        check_symmetric(OP, self, n)?;
        for k in 0..n {
            // t_j = l_kj·d_j, so d_k = a_kk - Σ l_kj·t_j and the numerators below are
            // a_ik - Σ l_ij·t_j, each one 16.S6.7 product entry (16.LA1.2).
            let mut t: Vec<Ball> = reserve(OP, k)?;
            for j in 0..k {
                let lkj = widen(entry(OP, &l, at(OP, k, n, j)?)?, w)?;
                t.push(lkj.mul_w(entry(OP, &d, j)?, w)?);
            }
            let dk = {
                let row_k: Vec<&Ball> = (0..k)
                    .map(|j| entry(OP, &l, at(OP, k, n, j)?))
                    .collect::<BoundResult<Vec<&Ball>>>()?;
                sub_pairs(
                    OP,
                    a_entry(OP, self, k, k)?,
                    row_k.iter().zip(t.iter()).map(|(x, y)| (*x, y)),
                    k,
                    w,
                )?
            };
            match classify_pivot(&dk) {
                Pivot::Positive => {}
                Pivot::NonPositive => return Err(not_spd(OP)),
                Pivot::Undecided => return Err(resource(OP, "undecided_pivot")),
            }
            for i in (k..n).skip(1) {
                let num = {
                    let row_i: Vec<&Ball> = (0..k)
                        .map(|j| entry(OP, &l, at(OP, i, n, j)?))
                        .collect::<BoundResult<Vec<&Ball>>>()?;
                    sub_pairs(
                        OP,
                        a_entry(OP, self, i, k)?,
                        row_i.iter().zip(t.iter()).map(|(x, y)| (*x, y)),
                        k,
                        w,
                    )?
                };
                let lik = num.div_w(&dk, w)?;
                *slot(OP, &mut l, at(OP, i, n, k)?)? = lik;
            }
            d.push(dk);
        }
        Ok(BallLdl {
            l: BallMat::from_balls(n, n, round_all(OP, l, prec)?)?,
            d: BallVec::from_balls(round_all(OP, d, prec)?),
        })
    }

    /// Whether every symmetric matrix in the ball is SPD (CONTRACT 16.LA1.1, 16.LA1.2): `True`
    /// when every Cholesky pivot is certified `> 0`, `False` on a certified refusal (including
    /// `NotSymmetric`), `Unknown` when a pivot is undecided. It never returns the value errors.
    /// The empty matrix is `True` (vacuously SPD).
    ///
    /// # Errors
    /// `InvalidArgument` for `prec`, `DimensionMismatch "rectangular"` for a non-square input,
    /// and `Resource` for storage, as [`BallMat::cholesky`].
    pub fn is_spd(&self, prec: Precision) -> BoundResult<Tri> {
        match self.cholesky(prec) {
            Ok(_) => Ok(Tri::True),
            Err(BoundError::NotPositiveDefinite { .. } | BoundError::NotSymmetric { .. }) => {
                Ok(Tri::False)
            }
            Err(BoundError::Resource {
                detail: "undecided_pivot",
                ..
            }) => Ok(Tri::Unknown),
            Err(e) => Err(e),
        }
    }
}

impl BallCholesky {
    /// The lower factor `G` (CONTRACT 16.LA1.1).
    pub fn g(&self) -> &BallMat {
        &self.g
    }

    /// The lower factor `G`, by value (CONTRACT 16.LA1.1).
    pub fn into_g(self) -> BallMat {
        self.g
    }

    /// `A⁻¹b` through `G` (CONTRACT 16.LA1.1): `solve_lower(G, b)` then `solve_upper(Gᵀ, ·)`
    /// (16.S6.12), at the 16.LA.6 working precision, rounded outward to `prec` once. Encloses
    /// `A⁻¹b` for every symmetric `A` in the factored ball and every `b` in its ball (16.LA1.3).
    ///
    /// # Errors
    /// `InvalidArgument` for `prec` (first); `DimensionMismatch "b_len"` when `b.len() != n`;
    /// `Resource` for storage; `Singular "singular"` for an exactly zero stored diagonal,
    /// `Resource "undecided_pivot"` for a stored diagonal containing 0 (16.LA.2 computed
    /// triangles); then the errors of 16.S6.12.
    pub fn solve(&self, b: &BallVec, prec: Precision) -> BoundResult<BallVec> {
        const OP: &str = "BallCholesky::solve";
        check_prec(OP, prec)?;
        let n = self.g.nrows();
        if b.len() != n {
            return Err(mismatch(OP, "b_len"));
        }
        let w = la_work_prec(prec, n);
        let mut gt: Vec<Ball> = reserve(OP, size(OP, n)?)?;
        check_g_diag(OP, &self.g)?;
        for i in 0..n {
            for j in 0..n {
                gt.push(widen(a_entry(OP, &self.g, j, i)?, w)?);
            }
        }
        let y = self.g.solve_lower_w(b, false, w)?;
        let x = BallMat::from_balls(n, n, gt)?.solve_upper_w(&y, false, w)?;
        let (_shape, xs) = x.into_array().into_parts();
        Ok(BallVec::from_balls(round_all(OP, xs.into_vec(), prec)?))
    }

    /// `rᵀA⁻¹r = ‖G⁻¹r‖²` (CONTRACT 16.LA1.1), by `solve_lower` then a 16.S6.7 dot product of
    /// the result with itself, at the 16.LA.6 working precision, rounded outward to `prec` once.
    /// The empty form is exactly `0 ± 0`.
    ///
    /// # Errors
    /// As [`BallCholesky::solve`], with `r.len() != n` as `DimensionMismatch "b_len"`.
    pub fn quad_form(&self, r: &BallVec, prec: Precision) -> BoundResult<Ball> {
        const OP: &str = "BallCholesky::quad_form";
        check_prec(OP, prec)?;
        let n = self.g.nrows();
        if r.len() != n {
            return Err(mismatch(OP, "b_len"));
        }
        check_g_diag(OP, &self.g)?;
        let w = la_work_prec(prec, n);
        let y = self.g.solve_lower_w(r, false, w)?;
        let ys = y.as_array().as_slice();
        let q = dot_pairs(OP, ys.iter().map(|x| (x, x)), n, w)?;
        round_out(OP, q, prec)
    }

    /// `ln det A = 2·Σ ln g_kk` (CONTRACT 16.LA1.1, 16.LA1.4), each `ln` through S3 `Ball::ln`
    /// at the widest precision its guard bits allow, the sum at the 16.LA.6 working precision,
    /// rounded outward to `prec` once. A sum of logs, so a determinant outside the exponent
    /// range still has a finite `logdet_spd`. The empty factor gives exactly `0 ± 0`, as does a
    /// factor whose diagonal is exactly `1 ± 0` throughout, at every valid `prec`.
    ///
    /// # Errors
    /// `InvalidArgument` for `prec` (first, so `prec > MAX_PRECISION` is refused before values);
    /// `Singular "singular"` for an exactly zero stored diagonal, `Resource
    /// "undecided_pivot"` for a stored diagonal containing 0 (16.LA.2 computed triangles);
    /// `Resource` when `prec + 64` exceeds `MAX_PRECISION` and some diagonal entry is not
    /// exactly 1, where `Ball::ln` itself refuses (16.S3.2) — in particular at
    /// `prec = MAX_PRECISION` a non-unit diagonal is an honest `Resource`, never a wrong value.
    pub fn logdet_spd(&self, prec: Precision) -> BoundResult<Ball> {
        const OP: &str = "BallCholesky::logdet_spd";
        check_prec(OP, prec)?;
        let n = self.g.nrows();
        check_g_diag(OP, &self.g)?;
        let w = la_work_prec(prec, n);
        let mut acc = exact(0, w)?;
        for k in 0..n {
            let term = ln_positive(OP, a_entry(OP, &self.g, k, k)?, prec, w)?;
            acc = acc.add_w(&term, w)?;
        }
        round_out(OP, acc.mul_2exp_w(1, w)?, prec)
    }
}

impl BallLdl {
    /// The unit lower factor `L` (CONTRACT 16.LA1.1).
    pub fn l(&self) -> &BallMat {
        &self.l
    }

    /// The diagonal `d` (CONTRACT 16.LA1.1).
    pub fn d(&self) -> &BallVec {
        &self.d
    }
}

#[cfg(test)]
mod slice_cholesky_unit {
    use super::{classify_pivot, Pivot};
    use crate::ball::Ball;
    use crate::mag::Mag;
    use zenith_float_num::ExactNum;

    fn ball(mid: i64, rad_mant: u64, rad_exp: i64) -> Result<Ball, String> {
        let rad = if rad_mant == 0 {
            Mag::zero()
        } else {
            Mag::finite(rad_mant, rad_exp).map_err(|e| format!("{e:?}"))?
        };
        Ball::from_mid_rad(ExactNum::from(mid), rad, 64).map_err(|e| format!("{e:?}"))
    }

    /// 16.LA1.2 pivot classification on hand rows: `Mag(TOP, e)` is `2^(e-1)`.
    #[test]
    fn slice_cholesky_pivot_classification_is_exact() -> Result<(), String> {
        // no-source: hand-derived: lower/upper bounds m - r and m + r of each row worked out from
        // 16.LA1.2 (positive iff m - r > 0, non-positive iff m + r <= 0, else undecided).
        const TOP: u64 = 0x8000_0000_0000_0000;
        let cases = [
            (ball(2, TOP, 0)?, Pivot::Positive),     // 2 ± 1/2
            (ball(1, TOP, 1)?, Pivot::Undecided),    // 1 ± 1 touches 0
            (ball(1, TOP, 2)?, Pivot::Undecided),    // 1 ± 2 straddles 0
            (ball(0, 0, 0)?, Pivot::NonPositive),    // 0 ± 0
            (ball(0, TOP, 0)?, Pivot::Undecided),    // 0 ± 1/2
            (ball(-1, TOP, 1)?, Pivot::NonPositive), // -1 ± 1 touches 0 from below
            (ball(-2, TOP, 0)?, Pivot::NonPositive), // -2 ± 1/2
            (ball(-1, TOP, 2)?, Pivot::Undecided),   // -1 ± 2 straddles 0
        ];
        for (b, want) in cases {
            let got = classify_pivot(&b);
            if got != want {
                return Err(format!("{b:?}: pivot {got:?}, want {want:?}"));
            }
        }
        let all = Ball::all_reals(64).map_err(|e| format!("{e:?}"))?;
        if classify_pivot(&all) != Pivot::Undecided {
            return Err("all-reals pivot must be undecided (16.LA.3)".to_string());
        }
        Ok(())
    }
}
