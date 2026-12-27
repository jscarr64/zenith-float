//! Slice LA5: eigenvalue enclosures of a `BallMat`: symmetric (`eig_sym`, LA5a) and general
//! (`eig`, LA5b Gershgorin baseline).
//!
//! Owner: slice LA5. Only that slice edits this file. Contract text: `docs/CONTRACT.md`
//! sections "Slice LA5a" and "Slice LA5b"; harness rows: `tests/harness/slice_eigen.rs`;
//! goldens: `tests/goldens/slices/eigen/`; mutants: `tools/mutants/manifest.d/eigen.txt`
//! (1400 to 1412, 1450 to 1458). The API returns eigenvalues only; no eigenvector API is
//! specified in CONTRACT 16.LA5a.1 / 16.LA5b.1, and none is claimed here.
//!
//! `eig_sym` reads the lower triangle as the ball of symmetric matrices (16.LA1.2 reading),
//! runs cyclic Jacobi on the exact midpoint matrix `M` at the 16.LA.6 working precision
//! `w = prec + 64 + 2*ceil(log2(n + 1))` (capped at `MAX_WORKING_WIDTH`, so it may lie above
//! `MAX_PRECISION`), and certifies the result independently of how the Jacobi factor `V` was
//! computed (16.LA5a.3): with `delta >= ||V^T V - I||_2` and `f >= ||V^T M V - D||_2` from
//! Frobenius upper bounds of ball products, Weyl puts `lambda_i(V^T M V)` in
//! `[d_(i) - f, d_(i) + f]` for the sorted diagonal `d_(i)` of `D`, Ostrowski divides that
//! interval by `[1 - delta, 1 + delta]` (refusing `Resource "undecided_orthogonality"` when
//! `delta >= 1`), and Weyl again widens by `rho = ||R||_F` for the radius matrix `R`, so ball
//! `i` encloses the `i`-th smallest eigenvalue of every symmetric matrix in the input ball.
//! Running out of Jacobi sweeps is `NotConverged`, never a loose answer (16.LA5a.2).
//!
//! `eig` is the 16.LA5b.2 Gershgorin baseline only: disc `i` has centre `mid(a_ii)` and
//! radius `r_ii + sum_{j != i} (|m_ij| + r_ij)`, discs that meet (or cannot be decided
//! disjoint) are merged into components, and each of the `k` eigenvalues of a component gets
//! the same complex ball, the rectangle hull of the component's discs. A component of `k`
//! discs contains exactly `k` eigenvalues of every matrix in the ball, counted with
//! multiplicity. The QR refinement of 16.LA5b.3 needs a certified inverse of an approximate
//! eigenvector matrix, which this crate does not have; it is deferred, and the baseline is
//! returned `Ok` instead, as 16.LA5b.3 allows. No heuristic eigenvalue is ever returned.

use core::cmp::Ordering;

use zenith_float_num::ExactNum;

use crate::array::{BallMat, BallVec};
use crate::ball::Ball;
use crate::cball::CBall;
use crate::error::{BoundError, BoundResult};
use crate::mag::Mag;
use crate::matrix::{check_prec, dot_pairs, la_work_prec, mismatch, reserve, resource, round_out};
use crate::policy::{DomainPolicy, EigOpts};
use crate::precision::Precision;
use crate::tri::Tri;

/// The exact ball `v +- 0` at `prec` (a working width above `MAX_PRECISION` is allowed).
fn exact(v: i64, prec: Precision) -> BoundResult<Ball> {
    Ball::exact_w(ExactNum::from(v), prec)
}

/// A copy of an `ExactNum` without `Clone` (zero-clone rule, as in `cball`): `x + 0` at full
/// precision is exact and keeps the value.
fn copy_num(x: &ExactNum) -> ExactNum {
    x.add_full_prec(&ExactNum::from(0i64))
}

/// A copy of a `Mag` (`Mag` is not `Clone`): rebuilt from its canonical parts, which is exact.
fn mag_copy(m: &Mag) -> BoundResult<Mag> {
    if m.is_infinity() {
        return Ok(Mag::infinity());
    }
    match (m.mant(), m.exp()) {
        (Some(0), _) | (None, _) => Ok(Mag::zero()),
        (Some(mant), Some(exp)) => Mag::finite(mant, exp),
        (Some(_), None) => Ok(Mag::infinity()),
    }
}

/// A copy of a ball at working width `w` (midpoint and radius kept exactly).
fn ball_copy(b: &Ball, w: Precision) -> BoundResult<Ball> {
    Ball::from_mid_rad_w(copy_num(b.mid()), mag_copy(b.rad())?, w)
}

/// The exact point ball of a ball's midpoint at working width `w`.
fn point_of(b: &Ball, w: Precision) -> BoundResult<Ball> {
    Ball::exact_w(copy_num(b.mid()), w)
}

/// Row-major index `i*n + j`, checked.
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

/// 16.LA.3 error order, first part: `prec`, then square shape. Returns `(n, w)` with `w` the
/// 16.LA.6 working precision. Storage reservation and (for `eig_sym`) the symmetry check
/// follow in the caller, in that order, before any arithmetic.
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

/// `|m| + r` rounded up, the entry magnitude bound of 16.S6.6.
fn entry_up(b: &Ball) -> Mag {
    Mag::from_exact_num(b.mid()).add_up(b.rad())
}

/// Frobenius upper bound of a row-major ball matrix: `sqrt(sum (|m| + r)^2)` rounded up
/// (16.S6.6), an upper bound on the spectral norm of every matrix in the ball.
fn frob_up(v: &[Ball]) -> Mag {
    let s = v.iter().fold(Mag::zero(), |acc, b| {
        let e = entry_up(b);
        acc.add_up(&e.mul_up(&e))
    });
    s.sqrt_up()
}

/// `m * 2^k` for a `Mag`, rounded up: exact while the exponent fits, `Infinity` on overflow
/// and the smallest positive `Mag` on underflow (never below the exact product).
fn mag_mul_2exp_up(m: &Mag, k: i64) -> Mag {
    if m.is_zero() {
        return Mag::zero();
    }
    let (Some(mant), Some(e)) = (m.mant(), m.exp()) else {
        return Mag::infinity();
    };
    // Mag::finite on a canonical mantissa (top bit set) only fails below i64::MIN, which the
    // checked exponent already excludes; Infinity is the outward-safe answer regardless.
    match e.checked_add(k) {
        Some(ne) => match Mag::finite(mant, ne) {
            Ok(m) => m,
            Err(_) => Mag::infinity(),
        },
        None if k < 0 => match Mag::finite(0x8000_0000_0000_0000, i64::MIN) {
            Ok(m) => m,
            Err(_) => Mag::infinity(),
        },
        None => Mag::infinity(),
    }
}

/// The all-reals vector of length `n` at `prec` (an `Infinity` radius or a midpoint overflow,
/// 16.LA.3 / 16.LA5a.4: still `Ok`, still an enclosure).
fn all_reals_vec(op: &'static str, n: usize, prec: Precision) -> BoundResult<BallVec> {
    let mut out = reserve(op, n)?;
    for _ in 0..n {
        out.push(Ball::all_reals_w(prec)?);
    }
    Ok(BallVec::from_balls(out))
}

/// Off-diagonal Frobenius upper bound of the point matrix `a` (midpoints only): the Jacobi
/// stopping quantity of 16.LA5a.2.
fn off_frob_up(op: &'static str, a: &[Ball], n: usize) -> BoundResult<Mag> {
    let mut s = Mag::zero();
    for i in 0..n {
        for j in 0..n {
            if i != j {
                let e = Mag::from_exact_num(entry(op, a, at(op, i, n, j)?)?.mid());
                s = s.add_up(&e.mul_up(&e));
            }
        }
    }
    Ok(s.sqrt_up())
}

/// One Jacobi rotation for the pair `(p, q)`: `(c, s, t)` as exact point balls at `w`, with
/// `t` the smaller root of `t^2 + 2*theta*t - 1 = 0`, `theta = (a_qq - a_pp) / (2*a_pq)`,
/// `c = 1 / sqrt(1 + t^2)`, `s = t*c`. `None` when a midpoint overflowed (the caller returns
/// all reals). Soundness never depends on these values (16.LA5a.3); they only guide `V`.
fn jacobi_rotation(
    app: &Ball,
    aqq: &Ball,
    apq: &Ball,
    w: Precision,
) -> BoundResult<Option<(Ball, Ball, Ball)>> {
    // d = a_qq - a_pp as a point; theta = d / (2 a_pq).
    let d = point_of(&ball_copy(aqq, w)?.sub_w(app, w)?, w)?;
    let two_apq = point_of(&ball_copy(apq, w)?.mul_2exp_w(1, w)?, w)?;
    let theta = ball_copy(&d, w)?.div_w(&two_apq, w)?;
    if !theta.is_informative() {
        return Ok(None);
    }
    // For |theta| huge, t = a_pq / d to working accuracy (t = 1/(2 theta) + O(theta^-3));
    // this also keeps theta^2 from overflowing. The threshold is on the exponent of theta.
    let theta_exp = theta.mid().exponent().unwrap_or(i64::MIN);
    let t = if theta_exp > 64 {
        if d.mid().is_zero() {
            return Ok(None);
        }
        ball_copy(apq, w)?.div_w(&d, w)?
    } else {
        // t = sign(theta) / (|theta| + sqrt(theta^2 + 1)); theta = 0 gives t = 1.
        let neg = theta.mid().is_negative() && !theta.mid().is_zero();
        let abs_theta = if neg {
            point_of(&theta, w)?.negated()
        } else {
            point_of(&theta, w)?
        };
        let sq = abs_theta.sqr_w(w)?;
        let denom = sq.add_w(&exact(1, w)?, w)?;
        let root = denom.sqrt_w(w, &DomainPolicy::Clip)?;
        if !root.is_informative() {
            return Ok(None);
        }
        let sum = point_of(&abs_theta, w)?.add_w(&root, w)?;
        let mag_t = exact(1, w)?.div_w(&sum, w)?;
        if neg {
            mag_t.negated()
        } else {
            mag_t
        }
    };
    if !t.is_informative() {
        return Ok(None);
    }
    let t = point_of(&t, w)?;
    let denom = t.sqr_w(w)?.add_w(&exact(1, w)?, w)?;
    let root = denom.sqrt_w(w, &DomainPolicy::Clip)?;
    if !root.is_informative() {
        return Ok(None);
    }
    let c = exact(1, w)?.div_w(&root, w)?;
    if !c.is_informative() {
        return Ok(None);
    }
    let c = point_of(&c, w)?;
    let s = ball_copy(&t, w)?.mul_w(&c, w)?;
    if !s.is_informative() {
        return Ok(None);
    }
    let s = point_of(&s, w)?;
    Ok(Some((c, s, t)))
}

/// `x` replaced by the exact point ball of its midpoint, or `None` on overflow (all reals).
fn point_or_none(b: Ball, w: Precision) -> BoundResult<Option<Ball>> {
    if b.is_informative() {
        Ok(Some(point_of(&b, w)?))
    } else {
        Ok(None)
    }
}

/// One 16.S6.7 product entry `sum_k a[a_idx[k]] * b[b_idx[k]]` at `w`, indices checked.
fn dot_at(
    op: &'static str,
    a: &[Ball],
    a_idx: &[usize],
    b: &[Ball],
    b_idx: &[usize],
    w: Precision,
) -> BoundResult<Ball> {
    let mut pairs: Vec<(&Ball, &Ball)> = reserve(op, a_idx.len())?;
    for (x, y) in a_idx.iter().zip(b_idx.iter()) {
        pairs.push((entry(op, a, *x)?, entry(op, b, *y)?));
    }
    dot_pairs(op, pairs.into_iter(), a_idx.len(), w)
}

/// The row-major indices of column `j` of an `n x n` matrix: `k*n + j` for `k` in `0..n`.
fn col_idx(op: &'static str, n: usize, j: usize) -> BoundResult<Vec<usize>> {
    let mut idx = reserve(op, n)?;
    for k in 0..n {
        idx.push(at(op, k, n, j)?);
    }
    Ok(idx)
}

/// The row-major indices of row `i` of an `n x n` matrix: `i*n + k` for `k` in `0..n`.
fn row_idx(op: &'static str, n: usize, i: usize) -> BoundResult<Vec<usize>> {
    let mut idx = reserve(op, n)?;
    for k in 0..n {
        idx.push(at(op, i, n, k)?);
    }
    Ok(idx)
}

impl BallMat {
    /// Ascending eigenvalue enclosures of a symmetric ball matrix (CONTRACT 16.LA5a.1): ball
    /// `i` encloses the `i`-th smallest eigenvalue of every symmetric matrix in the ball (the
    /// lower triangle is read, 16.LA1.2). Balls may overlap. Eigenvalues only; no eigenvector
    /// API is specified. `opts.cluster` is accepted and has no effect in this version
    /// (16.LA5a.2). An empty (`0x0`) input gives an empty vector; an all-reals entry or a
    /// midpoint overflow gives all-reals balls, `Ok` (16.LA5a.4).
    ///
    /// # Errors
    /// In 16.LA.3 order: `InvalidArgument` for `prec` outside
    /// `MIN_PRECISION..=MAX_PRECISION` (checked first, so `prec > MAX_PRECISION` is refused
    /// before shape or values; `prec = MAX_PRECISION` works at the working width above the
    /// ceiling); `DimensionMismatch "rectangular"` for a non-square input; `Resource` for
    /// storage; `NotSymmetric "a"` for a disjoint pair; `NotConverged` when cyclic Jacobi on
    /// the midpoint has not met its stopping rule after `opts.max_sweeps` sweeps;
    /// `Resource "undecided_orthogonality"` when the Jacobi factor cannot be certified
    /// nonsingular (`delta >= 1`, 16.LA5a.3).
    pub fn eig_sym(&self, opts: &EigOpts, prec: Precision) -> BoundResult<BallVec> {
        const OP: &str = "BallMat::eig_sym";
        let (n, w) = prepare(OP, self, prec)?;
        let nn = size(OP, n)?;
        // Storage first (16.LA.3): the working matrices are reserved before the symmetry check.
        let mut m_mat: Vec<Ball> = reserve(OP, nn)?;
        let mut r_mat: Vec<Ball> = reserve(OP, nn)?;
        check_symmetric(OP, self, n)?;
        if n == 0 {
            return Ok(BallVec::from_balls(m_mat));
        }
        // M: exact midpoints, lower triangle mirrored. R: 0 +- r, lower triangle mirrored.
        for i in 0..n {
            for j in 0..n {
                let (lo_i, lo_j) = if i >= j { (i, j) } else { (j, i) };
                let a = self
                    .get(lo_i, lo_j)
                    .ok_or_else(|| resource(OP, "index out of range"))?;
                if a.rad().is_infinity() {
                    return all_reals_vec(OP, n, prec);
                }
                m_mat.push(Ball::exact_w(copy_num(a.mid()), w)?);
                r_mat.push(Ball::from_mid_rad_w(
                    ExactNum::from(0i64),
                    mag_copy(a.rad())?,
                    w,
                )?);
            }
        }
        let rho = frob_up(&r_mat);
        if rho.is_infinity() {
            return all_reals_vec(OP, n, prec);
        }
        // Cyclic Jacobi on the midpoint matrix, row-major pair order (16.LA5a.4). Acur and V
        // are kept as exact point matrices; every update is rounded to its midpoint at w.
        let mut acur: Vec<Ball> = reserve(OP, nn)?;
        for b in &m_mat {
            acur.push(ball_copy(b, w)?);
        }
        let mut v_mat: Vec<Ball> = reserve(OP, nn)?;
        for i in 0..n {
            for j in 0..n {
                v_mat.push(exact(if i == j { 1 } else { 0 }, w)?);
            }
        }
        let norm_m = frob_up(&m_mat);
        // prec <= MAX_PRECISION (2^24), so both conversions are exact; the fallbacks only keep
        // the code total.
        let neg_prec = match i64::try_from(prec) {
            Ok(v) => v.checked_neg().unwrap_or(i64::MIN),
            Err(_) => i64::MIN,
        };
        let threshold = mag_mul_2exp_up(&norm_m, neg_prec);
        let mut sweeps = 0_usize;
        loop {
            if off_frob_up(OP, &acur, n)? <= threshold {
                break;
            }
            if sweeps >= opts.max_sweeps {
                return Err(BoundError::NotConverged {
                    op: OP,
                    detail: "jacobi sweeps exhausted",
                });
            }
            sweeps = sweeps
                .checked_add(1)
                .ok_or_else(|| resource(OP, "sweep count overflow"))?;
            for p in 0..n {
                for q in 0..n {
                    if q <= p {
                        continue;
                    }
                    let apq = ball_copy(entry(OP, &acur, at(OP, p, n, q)?)?, w)?;
                    if apq.mid().is_zero() {
                        continue;
                    }
                    let app = ball_copy(entry(OP, &acur, at(OP, p, n, p)?)?, w)?;
                    let aqq = ball_copy(entry(OP, &acur, at(OP, q, n, q)?)?, w)?;
                    let Some((c, s, t)) = jacobi_rotation(&app, &aqq, &apq, w)? else {
                        return all_reals_vec(OP, n, prec);
                    };
                    // a_pp' = a_pp - t a_pq, a_qq' = a_qq + t a_pq, a_pq' = 0.
                    let t_apq = ball_copy(&t, w)?.mul_w(&apq, w)?;
                    let Some(new_app) = point_or_none(app.sub_w(&t_apq, w)?, w)? else {
                        return all_reals_vec(OP, n, prec);
                    };
                    let Some(new_aqq) = point_or_none(aqq.add_w(&t_apq, w)?, w)? else {
                        return all_reals_vec(OP, n, prec);
                    };
                    *slot(OP, &mut acur, at(OP, p, n, p)?)? = new_app;
                    *slot(OP, &mut acur, at(OP, q, n, q)?)? = new_aqq;
                    *slot(OP, &mut acur, at(OP, p, n, q)?)? = exact(0, w)?;
                    *slot(OP, &mut acur, at(OP, q, n, p)?)? = exact(0, w)?;
                    // Rows/columns p and q of Acur, and columns p and q of V:
                    // x_p' = c x_p - s x_q, x_q' = s x_p + c x_q.
                    for k in 0..n {
                        if k != p && k != q {
                            let akp = ball_copy(entry(OP, &acur, at(OP, k, n, p)?)?, w)?;
                            let akq = ball_copy(entry(OP, &acur, at(OP, k, n, q)?)?, w)?;
                            let Some(new_kp) = point_or_none(
                                ball_copy(&c, w)?
                                    .mul_w(&akp, w)?
                                    .sub_w(&ball_copy(&s, w)?.mul_w(&akq, w)?, w)?,
                                w,
                            )?
                            else {
                                return all_reals_vec(OP, n, prec);
                            };
                            let Some(new_kq) = point_or_none(
                                ball_copy(&s, w)?
                                    .mul_w(&akp, w)?
                                    .add_w(&ball_copy(&c, w)?.mul_w(&akq, w)?, w)?,
                                w,
                            )?
                            else {
                                return all_reals_vec(OP, n, prec);
                            };
                            *slot(OP, &mut acur, at(OP, k, n, p)?)? = ball_copy(&new_kp, w)?;
                            *slot(OP, &mut acur, at(OP, p, n, k)?)? = new_kp;
                            *slot(OP, &mut acur, at(OP, k, n, q)?)? = ball_copy(&new_kq, w)?;
                            *slot(OP, &mut acur, at(OP, q, n, k)?)? = new_kq;
                        }
                        let vkp = ball_copy(entry(OP, &v_mat, at(OP, k, n, p)?)?, w)?;
                        let vkq = ball_copy(entry(OP, &v_mat, at(OP, k, n, q)?)?, w)?;
                        let Some(new_vp) = point_or_none(
                            ball_copy(&c, w)?
                                .mul_w(&vkp, w)?
                                .sub_w(&ball_copy(&s, w)?.mul_w(&vkq, w)?, w)?,
                            w,
                        )?
                        else {
                            return all_reals_vec(OP, n, prec);
                        };
                        let Some(new_vq) = point_or_none(
                            ball_copy(&s, w)?
                                .mul_w(&vkp, w)?
                                .add_w(&ball_copy(&c, w)?.mul_w(&vkq, w)?, w)?,
                            w,
                        )?
                        else {
                            return all_reals_vec(OP, n, prec);
                        };
                        *slot(OP, &mut v_mat, at(OP, k, n, p)?)? = new_vp;
                        *slot(OP, &mut v_mat, at(OP, k, n, q)?)? = new_vq;
                    }
                }
            }
        }
        // delta >= ||V^T V - I||_2 by the Frobenius bound of the ball product (16.LA5a.3a).
        let mut gram: Vec<Ball> = reserve(OP, nn)?;
        for i in 0..n {
            let col_i = col_idx(OP, n, i)?;
            for j in 0..n {
                let col_j = col_idx(OP, n, j)?;
                let g = dot_at(OP, &v_mat, &col_i, &v_mat, &col_j, w)?;
                if i == j {
                    gram.push(g.sub_w(&exact(1, w)?, w)?);
                } else {
                    gram.push(g);
                }
            }
        }
        let delta = frob_up(&gram);
        let one_mag = Mag::finite(0x8000_0000_0000_0000, 1)?;
        if delta >= one_mag {
            return Err(resource(OP, "undecided_orthogonality"));
        }
        // B encloses V^T M V: C = M V, then B = V^T C, each entry one 16.S6.7 product entry.
        let mut c_mat: Vec<Ball> = reserve(OP, nn)?;
        for i in 0..n {
            let row_i = row_idx(OP, n, i)?;
            for j in 0..n {
                let col_j = col_idx(OP, n, j)?;
                c_mat.push(dot_at(OP, &m_mat, &row_i, &v_mat, &col_j, w)?);
            }
        }
        let mut b_mat: Vec<Ball> = reserve(OP, nn)?;
        for i in 0..n {
            let col_i = col_idx(OP, n, i)?;
            for j in 0..n {
                let col_j = col_idx(OP, n, j)?;
                b_mat.push(dot_at(OP, &v_mat, &col_i, &c_mat, &col_j, w)?);
            }
        }
        if b_mat.iter().any(|b| !b.is_informative()) {
            return all_reals_vec(OP, n, prec);
        }
        // D = diag(mid B_ii); f >= ||B_exact - D||_2 by the Frobenius bound (16.LA5a.3b).
        let mut diag: Vec<ExactNum> = reserve(OP, n)?;
        let mut b_minus_d: Vec<Ball> = reserve(OP, nn)?;
        for i in 0..n {
            diag.push(copy_num(entry(OP, &b_mat, at(OP, i, n, i)?)?.mid()));
        }
        for i in 0..n {
            for j in 0..n {
                let b = entry(OP, &b_mat, at(OP, i, n, j)?)?;
                if i == j {
                    let d = diag
                        .get(i)
                        .ok_or_else(|| resource(OP, "index out of range"))?;
                    b_minus_d.push(ball_copy(b, w)?.sub_w(&Ball::exact_w(copy_num(d), w)?, w)?);
                } else {
                    b_minus_d.push(ball_copy(b, w)?);
                }
            }
        }
        let f = frob_up(&b_minus_d);
        if f.is_infinity() {
            return all_reals_vec(OP, n, prec);
        }
        diag.sort_by(|a, b| match a.partial_cmp(b) {
            Some(o) => o,
            None => Ordering::Equal,
        });
        // Weyl + Ostrowski + Weyl (16.LA5a.3c-e): [d_(i) +- f] / [1 +- delta], widened by rho,
        // rounded outward to prec once (16.LA.6).
        let t_ball = Ball::from_mid_rad_w(ExactNum::from(1i64), mag_copy(&delta)?, w)?;
        let mut out: Vec<Ball> = reserve(OP, n)?;
        for d in diag {
            let y = Ball::from_mid_rad_w(d, mag_copy(&f)?, w)?;
            let q = y.div_w(&t_ball, w)?;
            if !q.is_informative() {
                out.push(Ball::all_reals_w(prec)?);
                continue;
            }
            let widened = Ball::from_mid_rad_w(copy_num(q.mid()), q.rad().add_up(&rho), w)?;
            out.push(round_out(OP, widened, prec)?);
        }
        Ok(BallVec::from_balls(out))
    }

    /// Eigenvalue enclosures of a general ball matrix, with multiplicity (CONTRACT
    /// 16.LA5b.1): `n` complex balls whose multiset encloses the eigenvalues of every matrix
    /// in the ball, counted with multiplicity; a Gershgorin component of `k` discs appears as
    /// `k` identical balls. Order is deterministic: by real midpoint, then imaginary
    /// midpoint, then smallest disc index in the component. This is the 16.LA5b.2 Gershgorin
    /// baseline only: the QR refinement of 16.LA5b.3 needs a certified inverse of an
    /// approximate eigenvector matrix, which this crate does not have, so it is deferred and
    /// the baseline is returned instead. `opts` (sweep budget and cluster flag) therefore has
    /// no effect; running out of budget is never `NotConverged` here (16.LA5b.3). An empty
    /// (`0x0`) input gives an empty slice; overflow or an `Infinity` radius gives all-complex
    /// balls for the affected component, `Ok` (16.LA5b.4). Eigenvalues only; no eigenvector
    /// API is specified.
    ///
    /// # Errors
    /// In 16.LA.3 order: `InvalidArgument` for `prec` outside
    /// `MIN_PRECISION..=MAX_PRECISION` (checked first; `prec = MAX_PRECISION` works at the
    /// working width above the ceiling); `DimensionMismatch "rectangular"` for a non-square
    /// input; `Resource` for storage. No value refusal: every matrix has eigenvalues.
    pub fn eig(&self, _opts: &EigOpts, prec: Precision) -> BoundResult<Box<[CBall]>> {
        const OP: &str = "BallMat::eig";
        let (n, w) = prepare(OP, self, prec)?;
        // Storage first (16.LA.3), before any arithmetic.
        let mut centres: Vec<ExactNum> = reserve(OP, n)?;
        let mut radii: Vec<Mag> = reserve(OP, n)?;
        let mut out: Vec<CBall> = reserve(OP, n)?;
        if n == 0 {
            return Ok(out.into_boxed_slice());
        }
        // Gershgorin discs (16.LA5b.2): centre mid(a_ii), radius
        // r_ii + sum_{j != i} (|m_ij| + r_ij), rounded up, so disc i of every matrix in the
        // ball is contained in disc i here.
        for i in 0..n {
            let diag = self
                .get(i, i)
                .ok_or_else(|| resource(OP, "index out of range"))?;
            centres.push(copy_num(diag.mid()));
            let mut radius = mag_copy(diag.rad())?;
            for j in 0..n {
                if j != i {
                    let a = self
                        .get(i, j)
                        .ok_or_else(|| resource(OP, "index out of range"))?;
                    radius = radius.add_up(&entry_up(a));
                }
            }
            radii.push(radius);
        }
        // Disc real intervals, for the component (intersection) test. Discs that meet, or
        // cannot be decided disjoint, are merged: a merged group separated from every other
        // disc is a union of true Gershgorin components and still contains exactly as many
        // eigenvalues as it has discs.
        let mut disc_re: Vec<Ball> = reserve(OP, n)?;
        for i in 0..n {
            let c = centres
                .get(i)
                .ok_or_else(|| resource(OP, "index out of range"))?;
            let r = radii
                .get(i)
                .ok_or_else(|| resource(OP, "index out of range"))?;
            disc_re.push(Ball::from_mid_rad_w(copy_num(c), mag_copy(r)?, w)?);
        }
        let mut visited: Vec<bool> = reserve(OP, n)?;
        visited.extend(core::iter::repeat_n(false, n));
        // One enclosing rectangle per component, with its multiplicity and smallest index.
        struct Component {
            re: Ball,
            im: Ball,
            count: usize,
            first: usize,
        }
        let mut components: Vec<Component> = reserve(OP, n)?;
        for start in 0..n {
            if match visited.get(start) {
                Some(v) => *v,
                None => true,
            } {
                continue;
            }
            // Depth-first component search in index order (deterministic).
            let mut members: Vec<usize> = reserve(OP, n)?;
            let mut stack: Vec<usize> = reserve(OP, n)?;
            stack.push(start);
            if let Some(v) = visited.get_mut(start) {
                *v = true;
            }
            while let Some(i) = stack.pop() {
                members.push(i);
                for j in 0..n {
                    if match visited.get(j) {
                        Some(v) => *v,
                        None => true,
                    } {
                        continue;
                    }
                    let di = entry(OP, &disc_re, i)?;
                    let dj = entry(OP, &disc_re, j)?;
                    if di.overlaps(dj) != Tri::False {
                        if let Some(v) = visited.get_mut(j) {
                            *v = true;
                        }
                        stack.push(j);
                    }
                }
            }
            members.sort_unstable();
            let first = match members.first() {
                Some(v) => *v,
                None => start,
            };
            // Rectangle hull of the component discs: real centre at the midpoint of the
            // extreme disc centres, real radius covering every disc interval, imaginary
            // radius the largest disc radius. It contains every disc of the component.
            let mut c_min: Option<ExactNum> = None;
            let mut c_max: Option<ExactNum> = None;
            let mut max_r = Mag::zero();
            for &i in &members {
                let c = centres
                    .get(i)
                    .ok_or_else(|| resource(OP, "index out of range"))?;
                if match &c_min {
                    None => true,
                    Some(m) => c < m,
                } {
                    c_min = Some(copy_num(c));
                }
                if match &c_max {
                    None => true,
                    Some(m) => c > m,
                } {
                    c_max = Some(copy_num(c));
                }
                let r = radii
                    .get(i)
                    .ok_or_else(|| resource(OP, "index out of range"))?;
                if *r > max_r {
                    max_r = mag_copy(r)?;
                }
            }
            let (Some(c_min), Some(c_max)) = (c_min, c_max) else {
                return Err(resource(OP, "empty component"));
            };
            let centre = {
                let sum =
                    Ball::exact_w(copy_num(&c_min), w)?.add_w(&Ball::exact_w(c_max, w)?, w)?;
                if sum.is_informative() {
                    point_of(&sum.mul_2exp_w(-1, w)?, w)?
                } else {
                    Ball::exact_w(c_min, w)?
                }
            };
            let mut radius_re = Mag::zero();
            for &i in &members {
                let c = centres
                    .get(i)
                    .ok_or_else(|| resource(OP, "index out of range"))?;
                let r = radii
                    .get(i)
                    .ok_or_else(|| resource(OP, "index out of range"))?;
                let diff = Ball::exact_w(copy_num(c), w)?.sub_w(&centre, w)?;
                let reach = entry_up(&diff).add_up(r);
                if reach > radius_re {
                    radius_re = reach;
                }
            }
            if radius_re.is_infinity() || max_r.is_infinity() {
                components.push(Component {
                    re: Ball::all_reals_w(prec)?,
                    im: Ball::all_reals_w(prec)?,
                    count: members.len(),
                    first,
                });
                continue;
            }
            let re = round_out(
                OP,
                Ball::from_mid_rad_w(copy_num(centre.mid()), radius_re, w)?,
                prec,
            )?;
            let im = round_out(
                OP,
                Ball::from_mid_rad_w(ExactNum::from(0i64), max_r, w)?,
                prec,
            )?;
            components.push(Component {
                re,
                im,
                count: members.len(),
                first,
            });
        }
        components.sort_by(|a, b| {
            let by_re = match a.re.mid().partial_cmp(b.re.mid()) {
                Some(o) => o,
                None => Ordering::Equal,
            };
            let by_im = match a.im.mid().partial_cmp(b.im.mid()) {
                Some(o) => o,
                None => Ordering::Equal,
            };
            by_re.then(by_im).then(a.first.cmp(&b.first))
        });
        for comp in &components {
            for _ in 0..comp.count {
                out.push(CBall::new(
                    ball_copy(&comp.re, prec)?,
                    ball_copy(&comp.im, prec)?,
                )?);
            }
        }
        Ok(out.into_boxed_slice())
    }
}

#[cfg(test)]
mod slice_eigen_unit {
    use super::{frob_up, mag_mul_2exp_up};
    use crate::ball::Ball;
    use crate::mag::Mag;
    use zenith_float_num::ExactNum;

    /// `mag_mul_2exp_up` is exact while the exponent fits and outward at the extremes;
    /// `frob_up` bounds the Frobenius norm from above. Mag(TOP, e) is 2^(e-1).
    #[test]
    fn slice_eigen_mag_scaling_and_frob_bound() -> Result<(), String> {
        // no-source: hand-derived from the Mag definition mant * 2^(exp - 64) with
        // TOP = 2^63, so Mag(TOP, e) = 2^(e-1) and scaling by 2^k shifts e by k.
        const TOP: u64 = 0x8000_0000_0000_0000;
        let one = Mag::finite(TOP, 1).map_err(|e| format!("{e:?}"))?;
        if mag_mul_2exp_up(&one, 3) != Mag::finite(TOP, 4).map_err(|e| format!("{e:?}"))? {
            return Err("scale 1 by 2^3".to_string());
        }
        if mag_mul_2exp_up(&one, -3) != Mag::finite(TOP, -2).map_err(|e| format!("{e:?}"))? {
            return Err("scale 1 by 2^-3".to_string());
        }
        if !mag_mul_2exp_up(&Mag::zero(), 5).is_zero() {
            return Err("scale zero".to_string());
        }
        if !mag_mul_2exp_up(&Mag::infinity(), -5).is_infinity() {
            return Err("scale infinity".to_string());
        }
        // Frobenius bound of diag(3, 4) point balls is at least 5 and below 6.
        let balls = vec![
            Ball::exact(ExactNum::from(3i64), 64).map_err(|e| format!("{e:?}"))?,
            Ball::exact(ExactNum::from(0i64), 64).map_err(|e| format!("{e:?}"))?,
            Ball::exact(ExactNum::from(0i64), 64).map_err(|e| format!("{e:?}"))?,
            Ball::exact(ExactNum::from(4i64), 64).map_err(|e| format!("{e:?}"))?,
        ];
        let f = frob_up(&balls);
        let five = Mag::finite(TOP, 3).map_err(|e| format!("{e:?}"))?;
        let six = Mag::finite(0xc000_0000_0000_0000, 3).map_err(|e| format!("{e:?}"))?;
        if f < five || f >= six {
            return Err(format!("frob_up diag(3,4) = {f:?}, want in [5, 6)"));
        }
        Ok(())
    }
}
