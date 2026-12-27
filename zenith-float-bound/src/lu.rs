//! Slice LA2: LU factorisation with partial pivoting (`BallLu`), the determinant, the general log-determinant and the
//! linear solve; a certified singular matrix is `BoundError::Singular` (CONTRACT 16.LA2, 16.LA1.4).
//!
//! Owner: slice LA2 (Cassie). Only that slice edits this file. Contract text: `docs/CONTRACT.md` section "Slice LA2" and
//! 16.LA1.4/16.LA1.6 (general `logdet`); harness rows: `tests/harness/slice_lu.rs`; goldens: `tests/goldens/slices/lu/`;
//! mutants: `tools/mutants/manifest.d/lu.txt`.
//!
//! Every op works at `w = prec + 64 + 2·⌈log2(n + 1)⌉` (capped at `MAX_WORKING_WIDTH`, so it may lie above
//! `MAX_PRECISION`) and rounds outward to `prec` once at the end, with no retry (16.LA.6).

use crate::array::{BallMat, BallVec};
use crate::ball::Ball;
use crate::enclosure::Enclosure;
use crate::error::{BoundError, BoundResult};
use crate::mag::Mag;
use crate::matrix::{check_prec, mismatch, reserve, resource, sub_pairs};
use crate::policy::DomainPolicy;
use crate::precision::{Precision, MAX_PRECISION};
use crate::tri::Tri;
use zenith_float_num::working_width::{WorkingWidth, MAX_WORKING_WIDTH};
use zenith_float_num::ExactNum;

/// Fixed guard bits of 16.LA.6 (`64`), before `2·⌈log2(n + 1)⌉`.
const GUARD_FIXED: Precision = 64;

/// Sign, determinant and `ln|det|` of a square ball matrix (CONTRACT 16.LA1.1, 16.LA1.4).
#[derive(Debug)]
pub struct LogDet {
    sign: i8,
    det: Ball,
    ln_abs_det: Ball,
}

/// `P·A = L·U` with unit lower `L` (CONTRACT 16.LA2.3).
#[derive(Debug)]
pub struct BallLu {
    perm: Box<[usize]>,
    l: BallMat,
    u: BallMat,
}

/// `w = prec + 64 + 2·⌈log2(n + 1)⌉`, capped at `MAX_WORKING_WIDTH` (16.LA.6; above `MAX_PRECISION` near the
/// ceiling). `⌈log2(n + 1)⌉` is the bit length of `n`.
fn work_prec(prec: Precision, n: usize) -> Precision {
    let bits = usize::BITS.checked_sub(n.leading_zeros());
    let guard = bits
        .and_then(|b| Precision::try_from(b).ok())
        .and_then(|b| b.checked_mul(2))
        .and_then(|b| b.checked_add(GUARD_FIXED));
    match guard.and_then(|g| prec.checked_add(g)) {
        Some(w) => w.min(MAX_WORKING_WIDTH),
        None => MAX_WORKING_WIDTH,
    }
}

/// The exact ball `0 ± 0` at `prec`.
fn zero(prec: Precision) -> BoundResult<Ball> {
    Ball::exact_w(ExactNum::from(0i64), prec)
}

/// `x` widened to `prec` (`0 + x` by S1 `add`; exact when the midpoint fits in `prec` bits).
fn widen(x: &Ball, prec: Precision) -> BoundResult<Ball> {
    zero(prec)?.add_w(x, prec)
}

/// The one outward rounding of a result to `prec` (16.LA.6).
fn round(x: Ball, prec: Precision) -> BoundResult<Ball> {
    x.add_w(&zero(prec)?, prec)
}

fn is_exact_zero(x: &Ball) -> bool {
    x.mid().is_zero() && x.rad().is_zero()
}

/// Whether the ball contains 0 (an undecided `Tri` counts as containing it).
fn has_zero(x: &Ball) -> bool {
    match x.contains(&ExactNum::from(0i64)) {
        Tri::True | Tri::Unknown => true,
        Tri::False => false,
    }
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

fn diag<'m>(op: &'static str, m: &'m BallMat, k: usize) -> BoundResult<&'m Ball> {
    m.get(k, k)
        .ok_or_else(|| resource(op, "index out of range"))
}

/// Whether candidate `c` beats the current pivot `best`: a strictly larger `|mid|` (so ties keep the lowest index,
/// 16.LA2.1); among equal zero midpoints a ball that is not exactly `0 ± 0` beats an exact zero, so an exact-zero pivot is
/// chosen only when the whole column is exactly zero (the skip of 16.LA2.3).
fn beats(c: &Ball, best: &Ball) -> bool {
    match (c.mid().is_zero(), best.mid().is_zero()) {
        (true, true) => is_exact_zero(best) && !is_exact_zero(c),
        (true, false) => false,
        (false, true) => true,
        (false, false) => matches!(c.mid().abs_cmp(best.mid()), Some(s) if s > 0),
    }
}

/// Classifies every `u_kk` in index order: exactly `0 ± 0` → `Singular "singular"`, containing 0 → `Resource undecided`.
fn classify_pivots(op: &'static str, u: &BallMat, undecided: &'static str) -> BoundResult<()> {
    for k in 0..u.nrows() {
        let ukk = diag(op, u, k)?;
        if is_exact_zero(ukk) {
            return Err(BoundError::Singular {
                op,
                detail: "singular",
            });
        }
        if has_zero(ukk) {
            return Err(resource(op, undecided));
        }
    }
    Ok(())
}

/// Guard bits `Ball::ln` needs above its `prec` (16.S3.2); a `logdet` call whose `prec` leaves no
/// room for them is `Resource`, never a capped or wrong value (16.LA1.6).
const LN_GUARD_BITS: Precision = 64;

/// `Σ_k ln|u_kk|` (16.LA1.4), a sum of logs so a determinant outside the exponent range still has
/// a finite `ln_abs_det`. The caller classified every `u_kk` as excluding 0 (16.LA1.4), so each
/// `|u_kk|` is certified positive and S3 `Ball::ln` runs `Strict` at `min(w, MAX_PRECISION - 64)`,
/// the widest precision its guard bits allow under the ceiling. An exact `|u_kk| = 1 ± 0`
/// contributes exactly 0 at every `prec`, including `MAX_PRECISION` (so the empty matrix and a
/// unit-diagonal `U` give exactly `0 ± 0` there); any other entry at `prec > MAX_PRECISION - 64`
/// is `Resource`, as `Ball::ln` itself refuses there (16.S3.2). The sum runs at the 16.LA.6
/// working precision and rounds outward to `prec` once.
fn sum_ln_abs(op: &'static str, u: &BallMat, prec: Precision) -> BoundResult<Ball> {
    let n = u.nrows();
    let w = work_prec(prec, n);
    let cap = MAX_PRECISION
        .checked_sub(LN_GUARD_BITS)
        .ok_or_else(|| resource(op, "ln working precision exceeds MAX_PRECISION"))?;
    let mut acc = zero(w)?;
    for k in 0..n {
        let ukk = diag(op, u, k)?;
        let abs = if ukk.mid().is_negative() {
            widen(ukk, w)?.negated()
        } else {
            widen(ukk, w)?
        };
        // Widening adds an outward rounding term; if that reaches 0 the sign of `u_kk` is no
        // longer certified at this precision, which is undecided, never a `Domain` from `ln`.
        if has_zero(&abs) {
            return Err(resource(op, "undecided_det"));
        }
        let term = if abs.is_exact() && abs.mid() == &ExactNum::from(1i64) {
            zero(w)?
        } else if prec > cap {
            return Err(resource(
                op,
                "working precision prec + 64 exceeds MAX_PRECISION",
            ));
        } else {
            abs.ln(w.min(cap), &DomainPolicy::Strict)?
        };
        acc = acc.add_w(&term, w)?;
    }
    round(acc, prec)
}

/// `|m| + r` rounded up, the entrywise magnitude bound of a ball.
fn entry_up(b: &Ball) -> Mag {
    Mag::from_exact_num(b.mid()).add_up(b.rad())
}

/// Intersection of two enclosures of the same value, rounded outward to `prec`; `None` when an
/// endpoint is outside zenith-float's range or the intervals are disjoint (which cannot happen
/// for two sound enclosures, so the caller falls back to the first).
fn intersect(a: &Ball, b: &Ball, prec: Precision) -> Option<Ball> {
    let ends = |x: &Ball| -> Option<(ExactNum, ExactNum)> {
        if x.rad().is_infinity() {
            return None;
        }
        let r = x.rad().to_exact_num().ok()?;
        Some((x.mid().sub_full_prec(&r), x.mid().add_full_prec(&r)))
    };
    let (alo, ahi) = ends(a)?;
    let (blo, bhi) = ends(b)?;
    let lo = if alo >= blo { alo } else { blo };
    let hi = if ahi <= bhi { ahi } else { bhi };
    if lo > hi {
        return None;
    }
    let w = work_prec(prec, 1);
    let mid = lo
        .add_full_prec(&hi)
        .ldexp_w(-1, w, zenith_float_num::RoundingMode::ToEven);
    if mid.is_nan() || mid.is_inf() {
        return None;
    }
    let rad = Mag::from_exact_num(&hi.sub_full_prec(&mid))
        .max(Mag::from_exact_num(&mid.sub_full_prec(&lo)));
    let ball = Ball::from_mid_rad_w(mid, rad, prec).ok()?;
    round(ball, prec).ok()
}

/// The exact midpoint matrix `M` of the ball `a` (midpoints kept exactly, radius 0), or `None`
/// on an `Infinity` radius or storage failure.
fn midpoint_matrix(op: &'static str, a: &BallMat, prec: Precision) -> Option<BallMat> {
    let n = a.nrows();
    if n == 0
        || a.as_array()
            .as_slice()
            .iter()
            .any(|x| x.rad().is_infinity())
    {
        return None;
    }
    let w = work_prec(prec, n);
    let mut entries: Vec<Ball> = reserve(op, n.checked_mul(n)?).ok()?;
    for x in a.as_array().as_slice() {
        entries.push(Ball::exact_w(x.mid().add_full_prec(&ExactNum::from(0i64)), w).ok()?);
    }
    BallMat::from_balls(n, n, entries).ok()
}

/// Midpoint-perturbation data for the ball `a = M + E`, `|E| ≤ R` entrywise: the midpoint
/// matrix `M`, an enclosure of `M⁻¹` (by solving `M X = I`), and the row sums
/// `r_i = Σ_j Σ_k |M⁻¹_ik|·R_kj` rounded up, so `|M⁻¹E| ≤ S` entrywise with row sums `r_i`.
/// `None` when some `r_i ≥ 1` (the perturbation bounds below need `r_i < 1`), `M` is singular
/// or undecided, or storage fails; callers then keep their naive enclosure.
fn perturbation(
    op: &'static str,
    a: &BallMat,
    prec: Precision,
) -> Option<(BallMat, BallMat, Vec<Mag>)> {
    let n = a.nrows();
    // A point matrix needs no perturbation bound (the naive enclosure is already tight), and
    // returning None here is what stops solve_mat -> refine_solve -> perturbation recursing
    // on the midpoint matrix below.
    if a.as_array().as_slice().iter().all(|x| x.rad().is_zero()) {
        return None;
    }
    let m_mat = midpoint_matrix(op, a, prec)?;
    let mut ident: Vec<Ball> = reserve(op, n.checked_mul(n)?).ok()?;
    for i in 0..n {
        for j in 0..n {
            ident.push(Ball::exact_w(ExactNum::from(i64::from(i == j)), prec).ok()?);
        }
    }
    let ident = BallMat::from_balls(n, n, ident).ok()?;
    let minv = m_mat.solve_mat(&ident, prec).ok()?;
    let mut rows: Vec<Mag> = reserve(op, n).ok()?;
    for i in 0..n {
        let mut r_i = Mag::zero();
        for j in 0..n {
            let mut s_ij = Mag::zero();
            for k in 0..n {
                let up = entry_up(minv.get(i, k)?);
                s_ij = s_ij.add_up(&up.mul_up(a.get(k, j)?.rad()));
            }
            r_i = r_i.add_up(&s_ij);
        }
        if r_i.cmp_exact_num(&ExactNum::from(1i64)) != Some(core::cmp::Ordering::Less) {
            return None;
        }
        rows.push(r_i);
    }
    Some((m_mat, minv, rows))
}

/// A second certified enclosure of `A⁻¹b` over the balls `a`, `b`, by midpoint perturbation,
/// intersected entrywise with the naive LU-solve enclosure `naive` (which is returned unchanged
/// when the perturbation hypotheses do not hold). Naive ball elimination wrapping can widen
/// past the 16.LA.5 `k_row` bound (the Hilbert rows); this bound does not.
///
/// With `A = M + E`, `x = A⁻¹b`, `y = M⁻¹b` and `X = M⁻¹E`: `x - y = -(I + X)⁻¹Xy`, so with
/// `r = max_i r_i < 1` from [`perturbation`], `‖x - y‖_∞ ≤ (r/(1-r))·‖y‖_∞`. The enclosure of
/// `y` is the ball product of the `M⁻¹` enclosure with `b`; each entry is widened by that bound.
fn refine_solve(
    op: &'static str,
    a: &BallMat,
    b: &BallVec,
    prec: Precision,
    naive: BallVec,
) -> BallVec {
    let refined = (|| -> Option<Vec<Ball>> {
        let (_m, minv, rows) = perturbation(op, a, prec)?;
        let y = minv.matvec(b, prec).ok()?;
        let r = rows.into_iter().max()?;
        let y_norm = y.as_array().as_slice().iter().map(entry_up).max()?;
        let one_minus = ExactNum::from(1i64).sub_full_prec(&r.to_exact_num().ok()?);
        let bound = r
            .div_up(&Mag::from_exact_num_lower(&one_minus))
            .mul_up(&y_norm);
        if bound.is_infinity() {
            return None;
        }
        let (_shape, ys) = y.into_array().into_parts();
        let mut out: Vec<Ball> = reserve(op, ys.len()).ok()?;
        for yi in ys {
            let (mid, rad, _) = yi.into_parts();
            let ball = Ball::from_mid_rad_w(mid, rad.add_up(&bound), prec).ok()?;
            out.push(round(ball, prec).ok()?);
        }
        Some(out)
    })();
    let Some(refined) = refined else {
        return naive;
    };
    let (_shape, naive_xs) = naive.into_array().into_parts();
    if naive_xs.len() != refined.len() {
        return BallVec::from_balls(naive_xs.into_vec());
    }
    let mut out: Vec<Ball> = Vec::new();
    for (nv, rv) in naive_xs.into_vec().into_iter().zip(refined.iter()) {
        match intersect(&nv, rv, prec) {
            Some(both) => out.push(both),
            None => out.push(nv),
        }
    }
    BallVec::from_balls(out)
}

/// A second certified enclosure of `ln|det A|` over the ball `a`, by midpoint perturbation, or
/// `None` when its hypotheses do not hold (the caller then keeps the naive `Σ ln|u_kk|` ball).
/// Naive ball elimination loses the correlations between steps and can widen past the 16.LA.5
/// `k_row` bound (the KMS toeplitz row by ~17%); this bound does not.
///
/// Write `A = M + E` with `M` the exact midpoint matrix and `|E| ≤ R` entrywise. Then
/// `ln|det A| = ln|det M| + ln|det(I + M⁻¹E)|`. With `S = |M⁻¹|·R` entrywise (from a ball
/// enclosure of `M⁻¹`) and row sums `r_i = Σ_j S_ij < 1`, every eigenvalue of `I + M⁻¹E` lies in
/// a Gershgorin disc of radius at most `r_i` about a centre within `r_i` of 1, so its modulus
/// lies in `[1 - r_i, 1 + r_i]` and `|ln|det(I + M⁻¹E)|| ≤ -Σ_i ln(1 - r_i)`. The centre
/// `ln|det M|` is `Σ ln|u_kk|` of the point matrix `M` at the working precision.
fn refine_ln_abs_det(op: &'static str, a: &BallMat, prec: Precision) -> Option<Ball> {
    let n = a.nrows();
    let w = work_prec(prec, n);
    let (m_mat, _minv, rows) = perturbation(op, a, prec)?;
    let (_perm, _l, u) = factor(op, &m_mat, prec).ok()?;
    let u = BallMat::from_balls(n, n, u).ok()?;
    classify_pivots(op, &u, "undecided_det").ok()?;
    let center = sum_ln_abs(op, &u, prec).ok()?;
    let cap = MAX_PRECISION.checked_sub(LN_GUARD_BITS)?;
    let mut bound = ExactNum::from(0i64);
    for r_i in &rows {
        if r_i.is_zero() {
            continue;
        }
        // -ln(1 - r_i) <= -(mid - rad) of the ln ball of the exact point 1 - r_i.
        let r_exact = r_i.to_exact_num().ok()?;
        let one_minus = ExactNum::from(1i64).sub_full_prec(&r_exact);
        let t = Ball::exact_w(one_minus, w).ok()?;
        let ln_t = t.ln(w.min(cap), &DomainPolicy::Strict).ok()?;
        if ln_t.rad().is_infinity() {
            return None;
        }
        let rad_exact = ln_t.rad().to_exact_num().ok()?;
        bound = bound.add_full_prec(&rad_exact.sub_full_prec(ln_t.mid()));
    }
    let (mid, rad, _) = center.into_parts();
    let total = rad.add_up(&Mag::from_exact_num(&bound));
    let ball = Ball::from_mid_rad_w(mid, total, prec).ok()?;
    round(ball, prec).ok()
}

/// Parity of a permutation: `1` even, `-1` odd, by inversion count (16.LA2.3).
fn perm_sign_of(perm: &[usize]) -> i8 {
    let mut odd = false;
    for (i, a) in perm.iter().enumerate() {
        for b in perm.iter().skip(i) {
            if a > b {
                odd = !odd;
            }
        }
    }
    if odd {
        -1
    } else {
        1
    }
}

/// The unrounded LU factorisation at the 16.LA.6 working precision: `(perm, l, u)` row-major,
/// `l` with a zero diagonal (the unit diagonal is written by the rounding in `BallMat::lu`).
/// `logdet` reads `u` here, before any rounding to `prec`, so its `det`/`ln_abs_det` are
/// rounded outward to `prec` once (16.LA.6), not twice through a rounded `U`.
fn factor(
    op: &'static str,
    a_in: &BallMat,
    prec: Precision,
) -> BoundResult<(Vec<usize>, Vec<Ball>, Vec<Ball>)> {
    let n = a_in.nrows();
    let w = work_prec(prec, n);
    let nn = n
        .checked_mul(n)
        .ok_or_else(|| resource(op, "index overflow"))?;
    let mut a: Vec<Ball> = reserve(op, nn)?;
    for x in a_in.as_array().as_slice() {
        a.push(widen(x, w)?);
    }
    let mut l: Vec<Ball> = reserve(op, nn)?;
    for _ in 0..nn {
        l.push(zero(w)?);
    }
    let mut perm: Vec<usize> = reserve(op, n)?;
    perm.extend(0..n);
    for k in 0..n {
        let mut p = k;
        for i in (k..n).skip(1) {
            if beats(
                entry(op, &a, at(op, i, n, k)?)?,
                entry(op, &a, at(op, p, n, k)?)?,
            ) {
                p = i;
            }
        }
        let kk = at(op, k, n, k)?;
        if is_exact_zero(entry(op, &a, at(op, p, n, k)?)?) {
            continue; // the whole column is exactly zero: no swap, no elimination (16.LA2.3)
        }
        if p != k {
            for j in 0..n {
                a.swap(at(op, k, n, j)?, at(op, p, n, j)?);
            }
            for j in 0..k {
                l.swap(at(op, k, n, j)?, at(op, p, n, j)?);
            }
            perm.swap(k, p);
        }
        let pivot = widen(entry(op, &a, kk)?, w)?;
        for i in (k..n).skip(1) {
            let ik = at(op, i, n, k)?;
            let aik = core::mem::replace(slot(op, &mut a, ik)?, zero(w)?);
            let lik = aik.div_w(&pivot, w)?;
            for j in (k..n).skip(1) {
                // One 16.S6.7 product entry a_ij - l_ik*u_kj, not a rounded product then a
                // subtraction: same enclosure, less radius slack (16.LA.5 tightness).
                let upd = sub_pairs(
                    op,
                    entry(op, &a, at(op, i, n, j)?)?,
                    core::iter::once((&lik, entry(op, &a, at(op, k, n, j)?)?)),
                    1,
                    w,
                )?;
                *slot(op, &mut a, at(op, i, n, j)?)? = upd;
            }
            *slot(op, &mut l, ik)? = lik;
        }
    }
    Ok((perm, l, a))
}

impl BallMat {
    /// LU factorisation with partial pivoting on midpoints (CONTRACT 16.LA2.3): `P·A = L·U`, `L` unit lower.
    /// Never refuses a singular matrix: an exactly zero column is skipped (`u_kk = 0 ± 0`), a pivot containing 0 gives
    /// all-reals multipliers.
    ///
    /// # Errors
    /// `InvalidArgument` for `prec`, `DimensionMismatch "rectangular"`, `Resource` for storage (16.LA.3).
    pub fn lu(&self, prec: Precision) -> BoundResult<BallLu> {
        const OP: &str = "BallMat::lu";
        check_prec(OP, prec)?;
        let n = self.nrows();
        if self.ncols() != n {
            return Err(mismatch(OP, "rectangular"));
        }
        let (perm, l, a) = factor(OP, self, prec)?;
        let nn = n
            .checked_mul(n)
            .ok_or_else(|| resource(OP, "index overflow"))?;
        let mut lo: Vec<Ball> = reserve(OP, nn)?;
        for (idx, x) in l.into_iter().enumerate() {
            if idx.checked_rem(
                n.checked_add(1)
                    .ok_or_else(|| resource(OP, "index overflow"))?,
            ) == Some(0)
            {
                lo.push(Ball::exact_w(ExactNum::from(1i64), prec)?);
            } else {
                lo.push(round(x, prec)?);
            }
        }
        let mut up: Vec<Ball> = reserve(OP, nn)?;
        for x in a {
            up.push(round(x, prec)?);
        }
        Ok(BallLu {
            perm: perm.into_boxed_slice(),
            l: BallMat::from_balls(n, n, lo)?,
            u: BallMat::from_balls(n, n, up)?,
        })
    }

    /// General log-determinant backed by the LU factorisation at the 16.LA.6 working precision
    /// (CONTRACT 16.LA1.1, 16.LA1.4): exact `sign`, `det` and `ln|det|`, rounded outward to `prec` once.
    ///
    /// # Errors
    /// `InvalidArgument` for `prec` (first, so `prec > MAX_PRECISION` is refused before values),
    /// `DimensionMismatch "rectangular"`, `Resource` for storage; `Singular "singular"` for a
    /// skipped zero column, `Resource "undecided_det"` for a `u_kk` containing 0; `Resource` when
    /// `prec + 64` exceeds `MAX_PRECISION` and some `|u_kk|` is not exactly 1, where `Ball::ln`
    /// itself refuses (16.LA1.6, 16.S3.2). An empty matrix gives `sign = 1`, `det = 1 ± 0`,
    /// `ln_abs_det = 0 ± 0` (16.LA1.5).
    pub fn logdet(&self, prec: Precision) -> BoundResult<LogDet> {
        const OP: &str = "BallMat::logdet";
        check_prec(OP, prec)?;
        if self.ncols() != self.nrows() {
            return Err(mismatch(OP, "rectangular"));
        }
        // Factor at the working precision and read the unrounded U (16.LA.6): composing
        // `lu(prec)` would round U to prec first and widen ln_abs_det past the 16.LA.5 bound.
        let n = self.nrows();
        let (perm, _l, u) = factor(OP, self, prec)?;
        let u = BallMat::from_balls(n, n, u)?;
        classify_pivots(OP, &u, "undecided_det")?;
        let mut sign = perm_sign_of(&perm);
        for k in 0..n {
            if diag(OP, &u, k)?.mid().is_negative() {
                sign = sign.checked_neg().ok_or_else(|| resource(OP, "sign"))?;
            }
        }
        let w = work_prec(prec, n);
        let mut acc = Ball::exact_w(ExactNum::from(1i64), w)?;
        for k in 0..n {
            acc = acc.mul_w(diag(OP, &u, k)?, w)?;
        }
        if perm_sign_of(&perm) < 0 {
            acc = zero(w)?.sub_w(&acc, w)?;
        }
        let det = round(acc, prec)?;
        let naive = sum_ln_abs(OP, &u, prec)?;
        // Intersect with the midpoint-perturbation enclosure when it applies: both enclose
        // ln|det A| for every A in the ball, so the intersection does too, and it is the
        // tighter of the two where naive elimination wrapping dominates (16.LA.5).
        let ln_abs_det = match refine_ln_abs_det(OP, self, prec) {
            Some(refined) => match intersect(&naive, &refined, prec) {
                Some(both) => both,
                None => naive,
            },
            None => naive,
        };
        Ok(LogDet {
            sign,
            det,
            ln_abs_det,
        })
    }

    /// `A⁻¹b` by `lu` then `BallLu::solve`, intersected entrywise with the midpoint-perturbation
    /// enclosure when it applies (CONTRACT 16.LA2.3, 16.LA2.5).
    ///
    /// # Errors
    /// As `lu`, then `DimensionMismatch "b_len"`, then as `BallLu::solve`.
    pub fn solve(&self, b: &BallVec, prec: Precision) -> BoundResult<BallVec> {
        const OP: &str = "BallMat::solve";
        check_prec(OP, prec)?;
        if self.ncols() != self.nrows() {
            return Err(mismatch(OP, "rectangular"));
        }
        if b.len() != self.nrows() {
            return Err(mismatch(OP, "b_len"));
        }
        let naive = self
            .lu(prec)
            .and_then(|lu| lu.solve(b, prec))
            .map_err(|e| e.with_op(OP))?;
        Ok(refine_solve(OP, self, b, prec, naive))
    }

    /// Many-RHS form of `solve`, column by column (CONTRACT 16.LA2.3).
    ///
    /// # Errors
    /// As `solve`; `DimensionMismatch "b_len"` when `b` has the wrong row count.
    pub fn solve_mat(&self, b: &BallMat, prec: Precision) -> BoundResult<BallMat> {
        const OP: &str = "BallMat::solve_mat";
        check_prec(OP, prec)?;
        let n = self.nrows();
        if self.ncols() != n {
            return Err(mismatch(OP, "rectangular"));
        }
        if b.nrows() != n {
            return Err(mismatch(OP, "b_len"));
        }
        let m = b.ncols();
        let total = n
            .checked_mul(m)
            .ok_or_else(|| resource(OP, "index overflow"))?;
        let mut cols: Vec<Ball> = reserve(OP, total)?;
        let lu = self.lu(prec).map_err(|e| e.with_op(OP))?;
        for j in 0..m {
            let mut col: Vec<Ball> = reserve(OP, n)?;
            for i in 0..n {
                let x = b
                    .get(i, j)
                    .ok_or_else(|| resource(OP, "index out of range"))?;
                col.push(widen(x, work_prec(prec, n))?);
            }
            let col = BallVec::from_balls(col);
            let naive = lu.solve(&col, prec).map_err(|e| e.with_op(OP))?;
            let (_shape, xs) = refine_solve(OP, self, &col, prec, naive)
                .into_array()
                .into_parts();
            cols.extend(xs);
        }
        let mut out: Vec<Ball> = reserve(OP, total)?;
        for i in 0..n {
            for j in 0..m {
                let s = slot(OP, &mut cols, at(OP, j, n, i)?)?;
                out.push(core::mem::replace(s, zero(prec)?));
            }
        }
        BallMat::from_balls(n, m, out)
    }
}

impl BallLu {
    /// The row permutation `P`: row `i` of `P·A` is row `perm[i]` of `A` (CONTRACT 16.LA2.3).
    pub fn perm(&self) -> &[usize] {
        &self.perm
    }

    /// The unit lower factor `L` (CONTRACT 16.LA2.3).
    pub fn l(&self) -> &BallMat {
        &self.l
    }

    /// The upper factor `U` (CONTRACT 16.LA2.3).
    pub fn u(&self) -> &BallMat {
        &self.u
    }

    /// Parity of `perm`: `1` even, `-1` odd, by inversion count (CONTRACT 16.LA2.3).
    pub fn perm_sign(&self) -> i8 {
        perm_sign_of(&self.perm)
    }

    /// `perm_sign·Π u_kk` in index order (CONTRACT 16.LA2.3, 16.LA1.4): exactly `0 ± 0` if a column was skipped; an
    /// overflowing product is an all-reals `Ok`.
    ///
    /// # Errors
    /// `InvalidArgument` for `prec`.
    pub fn det(&self, prec: Precision) -> BoundResult<Ball> {
        const OP: &str = "BallLu::det";
        check_prec(OP, prec)?;
        let n = self.u.nrows();
        for k in 0..n {
            if is_exact_zero(diag(OP, &self.u, k)?) {
                return zero(prec);
            }
        }
        let w = work_prec(prec, n);
        let mut acc = Ball::exact_w(ExactNum::from(1i64), w)?;
        for k in 0..n {
            acc = acc.mul_w(diag(OP, &self.u, k)?, w)?;
        }
        if self.perm_sign() < 0 {
            acc = zero(w)?.sub_w(&acc, w)?;
        }
        round(acc, prec)
    }

    /// `A⁻¹b`: classify every `u_kk` (16.LA2.4), apply `P`, then `solve_lower` (unit), then `solve_upper` (16.S6.12).
    ///
    /// # Errors
    /// `InvalidArgument` for `prec`, `DimensionMismatch "b_len"`, `Resource` for storage; `Singular "singular"` for an
    /// exactly zero `u_kk`, `Resource "undecided_pivot"` for a `u_kk` containing 0; then the errors of 16.S6.12.
    pub fn solve(&self, b: &BallVec, prec: Precision) -> BoundResult<BallVec> {
        const OP: &str = "BallLu::solve";
        check_prec(OP, prec)?;
        let n = self.u.nrows();
        if b.len() != n {
            return Err(mismatch(OP, "b_len"));
        }
        classify_pivots(OP, &self.u, "undecided_pivot")?;
        let w = work_prec(prec, n);
        let mut pb: Vec<Ball> = reserve(OP, n)?;
        for src in self.perm.iter() {
            let x = b
                .get(*src)
                .ok_or_else(|| resource(OP, "index out of range"))?;
            pb.push(widen(x, w)?);
        }
        let y = self.l.solve_lower_w(&BallVec::from_balls(pb), true, w)?;
        let x = self.u.solve_upper_w(&y, false, w)?;
        let (_shape, xs) = x.into_array().into_parts();
        let mut out: Vec<Ball> = reserve(OP, n)?;
        for v in xs {
            out.push(round(v, prec)?);
        }
        Ok(BallVec::from_balls(out))
    }
}

impl LogDet {
    /// The exact sign of the determinant, `1` or `-1` (CONTRACT 16.LA1.1).
    pub fn sign(&self) -> i8 {
        self.sign
    }

    /// A ball enclosing the determinant (CONTRACT 16.LA1.1).
    pub fn det(&self) -> &Ball {
        &self.det
    }

    /// A ball enclosing `ln|det|` (CONTRACT 16.LA1.1).
    pub fn ln_abs_det(&self) -> &Ball {
        &self.ln_abs_det
    }
}

#[cfg(test)]
mod slice_lu_work_prec {
    use super::work_prec;
    use crate::precision::MAX_PRECISION;
    use zenith_float_num::working_width::MAX_WORKING_WIDTH;
    use zenith_float_num::ExactNum;

    /// 16.LA.6: `w = prec + 64 + 2·⌈log2(n + 1)⌉`, capped at `MAX_WORKING_WIDTH`.
    #[test]
    fn slice_lu_work_prec_formula_and_cap() -> Result<(), String> {
        // no-source: hand-derived: prec + 64 + 2·ceil(log2(n + 1)) per 16.LA.6, e.g. n = 3: 53 + 64 + 2·2 = 121.
        for (prec, n, want) in [
            (53, 0, 117),
            (53, 1, 119),
            (53, 3, 121),
            (53, 4, 123),
            (113, 7, 183),
            (192, 8, 264),
        ] {
            let got = work_prec(prec, n);
            if got != want {
                return Err(format!("work_prec({prec}, {n}) = {got}, want {want}"));
            }
        }
        // Above the ceiling too (lead 2026-12-08): a working width is never capped at MAX_PRECISION, only at the widest
        // working width zenith-float holds.
        if work_prec(MAX_PRECISION, 5) != MAX_PRECISION + 70 {
            return Err(format!(
                "work_prec(MAX_PRECISION, 5) = {}",
                work_prec(MAX_PRECISION, 5)
            ));
        }
        if work_prec(MAX_WORKING_WIDTH, 5) != MAX_WORKING_WIDTH {
            return Err("work_prec must cap at MAX_WORKING_WIDTH".to_string());
        }
        Ok(())
    }

    /// 16.LA.1: a refusal from `BallMat::solve`/`solve_mat` names the outer op in `op`, not the
    /// inner `BallLu::solve` it delegates to (found by the H09 refusal-table row).
    #[test]
    fn slice_lu_solve_refusal_names_outer_op() -> Result<(), String> {
        use crate::array::{BallMat, BallVec};
        use crate::ball::Ball;
        use crate::error::BoundError;
        // no-source: hand-derived: the zero matrix is certified singular (16.LA.2), so both
        // solves refuse Singular "singular"; only the op name is under test.
        let pt = |v: i64| Ball::exact(ExactNum::from(v), 64).map_err(|e| format!("{e:?}"));
        let a = BallMat::from_balls(2, 2, vec![pt(0)?, pt(0)?, pt(0)?, pt(0)?])
            .map_err(|e| format!("{e:?}"))?;
        let b = BallVec::from_balls(vec![pt(1)?, pt(1)?]);
        match a.solve(&b, 64) {
            Err(e @ BoundError::Singular { .. }) if e.op() == "BallMat::solve" => {}
            other => {
                return Err(format!(
                    "solve: want Singular in BallMat::solve, got {other:?}"
                ))
            }
        }
        let bm = BallMat::from_balls(2, 1, vec![pt(1)?, pt(1)?]).map_err(|e| format!("{e:?}"))?;
        match a.solve_mat(&bm, 64) {
            Err(e @ BoundError::Singular { .. }) if e.op() == "BallMat::solve_mat" => Ok(()),
            other => Err(format!(
                "solve_mat: want Singular in BallMat::solve_mat, got {other:?}"
            )),
        }
    }
}
