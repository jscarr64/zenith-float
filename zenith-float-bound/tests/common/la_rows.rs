//! Shared exact-row helpers for the Harper LA factorization rows (`tests/harness/slice_lu/harper_la_fact.rs`, H09).
//!
//! Re-homed 2026-12-25: the held H09 file imported `crate::common::la_rows::{...}`, a module that no longer existed
//! in the live harness, so the rows could not compile at all. This module restores that helper surface with the
//! semantics the rows' comments pin down: exact grids are row-major `Vec<ExactNum>`, `fuzzy(x, e)` is the ball
//! `x ± 2^(e-1)`, `P` is the rows' working precision (16384 bits), and every `want_*` check is the CONTRACT
//! 16.LA.5 containment rule (the returned ball must contain the exact value; tightness is enforced by the gold
//! replays, not here). Nothing here calls the library operation under test to produce an expected value: grids
//! are built with exact `add_full_prec`/`mul_full_prec` arithmetic only, and `want_k_ln2` decides against the
//! rigorous `constant_ball` enclosure of ln 2 at 64 bits above the ball's own precision.

use zenith_float_bound::array::{BallMat, BallVec};
use zenith_float_bound::ball::Ball;
use zenith_float_bound::bridge::{constant_ball, Constant};
use zenith_float_bound::enclosure::Enclosure;
use zenith_float_bound::error::BoundError;
use zenith_float_bound::mag::Mag;
use zenith_float_bound::tri::Tri;
use zenith_float_num::{Consts, ExactNum};

use crate::common::generators::TOP;

/// The Harper rows' precision: 16384 bits, wide enough that the 2^±203 (and near-`EXPONENT_MAX`) rows decide
/// on enclosure, not on rounding.
pub const P: usize = 16384;

/// `usize` as `i64`, checked.
pub fn i64_of(n: usize) -> Result<i64, String> {
    i64::try_from(n).map_err(|_| format!("{n} does not fit i64"))
}

/// The exact integer `v`.
pub fn int(v: i64) -> ExactNum {
    ExactNum::from(v)
}

/// A copy of an exact value (`ExactNum` is not `Clone` in the harness idiom; adding exact zero is exact).
fn copy(x: &ExactNum) -> ExactNum {
    x.add_full_prec(&int(0))
}

/// `2^k` exactly.
pub fn pow2(k: i64) -> Result<ExactNum, String> {
    let e = k.checked_add(1).ok_or("pow2 exponent")?;
    ExactNum::from_mag_parts(TOP, e, 64).map_err(|err| format!("pow2({k}): {err:?}"))
}

/// `m · 2^e` exactly.
pub fn dy(m: i64, e: i64) -> Result<ExactNum, String> {
    Ok(int(m).mul_full_prec(&pow2(e)?))
}

/// `[2^k for k in ks]`.
pub fn pows(ks: &[i64]) -> Result<Vec<ExactNum>, String> {
    let mut v = Vec::new();
    for k in ks {
        v.push(pow2(*k)?);
    }
    Ok(v)
}

/// The checked sum of `ks`.
pub fn sum_i64(ks: &[i64]) -> Result<i64, String> {
    let mut s = 0_i64;
    for k in ks {
        s = s.checked_add(*k).ok_or("sum_i64 overflow")?;
    }
    Ok(s)
}

/// Unwrap a library result, naming the call on failure.
pub fn ok<T>(what: &str, r: Result<T, BoundError>) -> Result<T, String> {
    r.map_err(|e| format!("{what}: unexpected {e:?}"))
}

/// The exact ball matrix of a row-major grid, every entry exact at precision `P`.
pub fn mat(nrows: usize, ncols: usize, grid: Vec<ExactNum>) -> Result<BallMat, String> {
    mat_with(nrows, ncols, grid, Vec::new())
}

/// [`mat`] with some entries replaced by given balls (fuzzy or all-reals entries).
pub fn mat_with(
    nrows: usize,
    ncols: usize,
    grid: Vec<ExactNum>,
    repl: Vec<(usize, usize, Ball)>,
) -> Result<BallMat, String> {
    let mut balls = Vec::new();
    for x in &grid {
        balls.push(ok("Ball::exact", Ball::exact(copy(x), P))?);
    }
    for (i, j, b) in repl {
        let idx = i
            .checked_mul(ncols)
            .and_then(|x| x.checked_add(j))
            .ok_or("mat_with index")?;
        let slot = balls
            .get_mut(idx)
            .ok_or_else(|| format!("mat_with replacement ({i}, {j}) outside {nrows}x{ncols}"))?;
        *slot = b;
    }
    ok(
        "BallMat::from_balls",
        BallMat::from_balls(nrows, ncols, balls),
    )
}

/// The exact ball vector of the given entries, each exact at precision `P`.
pub fn vecb(xs: Vec<ExactNum>) -> Result<BallVec, String> {
    let mut balls = Vec::new();
    for x in &xs {
        balls.push(ok("Ball::exact", Ball::exact(copy(x), P))?);
    }
    Ok(BallVec::from_balls(balls))
}

/// The ball `mid ± 2^(e-1)` at precision `P` (so `fuzzy(1, 1)` is `1 ± 1` and `fuzzy(x, -60)` has radius
/// `2^-61`, as the rows' comments state).
pub fn fuzzy(mid: ExactNum, e: i64) -> Result<Ball, String> {
    let rad = Mag::finite(TOP, e).map_err(|err| format!("Mag::finite(TOP, {e}): {err:?}"))?;
    ok("Ball::from_mid_rad", Ball::from_mid_rad(mid, rad, P))
}

/// The entry `(i, j)` of a ball matrix.
pub fn at(m: &BallMat, i: usize, j: usize) -> Result<&Ball, String> {
    m.get(i, j)
        .ok_or_else(|| format!("entry ({i}, {j}) outside {}x{}", m.nrows(), m.ncols()))
}

/// The entry `i` of a ball vector.
pub fn vat(v: &BallVec, i: usize) -> Result<&Ball, String> {
    v.get(i)
        .ok_or_else(|| format!("entry {i} outside length {}", v.len()))
}

/// The entry `(i, j)` of a row-major exact grid with `ncols` columns.
pub fn cell(a: &[ExactNum], ncols: usize, i: usize, j: usize) -> Result<&ExactNum, String> {
    let idx = i
        .checked_mul(ncols)
        .and_then(|x| x.checked_add(j))
        .ok_or("cell index")?;
    a.get(idx)
        .ok_or_else(|| format!("cell ({i}, {j}) outside grid of {}", a.len()))
}

/// The midpoints of a ball matrix as a row-major exact grid.
pub fn mids(m: &BallMat) -> Result<Vec<ExactNum>, String> {
    let mut v = Vec::new();
    for i in 0..m.nrows() {
        for j in 0..m.ncols() {
            v.push(copy(at(m, i, j)?.mid()));
        }
    }
    Ok(v)
}

/// The diagonal exact grid `diag(d)`.
pub fn diag(d: &[ExactNum]) -> Vec<ExactNum> {
    let n = d.len();
    let mut g = Vec::new();
    for i in 0..n {
        for j in 0..n {
            g.push(match d.get(i) {
                Some(x) if i == j => copy(x),
                _ => int(0),
            });
        }
    }
    g
}

/// The transpose of a row-major `nrows × ncols` exact grid.
pub fn transpose(nrows: usize, ncols: usize, a: &[ExactNum]) -> Result<Vec<ExactNum>, String> {
    let mut g = Vec::new();
    for j in 0..ncols {
        for i in 0..nrows {
            g.push(copy(cell(a, ncols, i, j)?));
        }
    }
    Ok(g)
}

/// The exact product of a row-major `nrows × inner` grid with an `inner × ncols` grid.
pub fn mul_exact(
    nrows: usize,
    inner: usize,
    ncols: usize,
    a: &[ExactNum],
    b: &[ExactNum],
) -> Result<Vec<ExactNum>, String> {
    let mut g = Vec::new();
    for i in 0..nrows {
        for j in 0..ncols {
            let mut s = int(0);
            for k in 0..inner {
                let term = cell(a, inner, i, k)?.mul_full_prec(cell(b, ncols, k, j)?);
                s = s.add_full_prec(&term);
            }
            g.push(s);
        }
    }
    Ok(g)
}

/// The exact grid `L · diag(d) · Lᵀ` for a row-major `n × n` grid `l`.
pub fn ldlt(n: usize, l: &[ExactNum], d: &[ExactNum]) -> Result<Vec<ExactNum>, String> {
    let ld = mul_exact(n, n, n, l, &diag(d))?;
    mul_exact(n, n, n, &ld, &transpose(n, n, l)?)
}

/// A unit lower-triangular exact grid: `l_ii = 1`, `l_ij = (((i + seed·(j+1)) mod 5) − 2)/4` for `i > j`,
/// zero above the diagonal. Deterministic in `seed`; entries are small dyadics so every product built from
/// it stays exact.
pub fn unit_lower(n: usize, seed: i64) -> Result<Vec<ExactNum>, String> {
    let mut g = Vec::new();
    for i in 0..n {
        for j in 0..n {
            g.push(if i < j {
                int(0)
            } else if i == j {
                int(1)
            } else {
                let t = i64_of(i)?
                    .checked_add(
                        seed.checked_mul(i64_of(j)?.checked_add(1).ok_or("unit_lower")?)
                            .ok_or("unit_lower")?,
                    )
                    .and_then(|x| x.checked_rem(5))
                    .and_then(|x| x.checked_sub(2))
                    .ok_or("unit_lower")?;
                dy(t, -2)?
            });
        }
    }
    Ok(g)
}

/// The given columns of the Sylvester Hadamard matrix of order `m`, scaled to orthonormal columns:
/// entry `(i, c)` is `(-1)^popcount(i & c) / sqrt(m)`. Exact only when `m` is a power of four (the rows
/// use 16 and 4); anything else is an error, never an approximation.
pub fn hadamard(m: usize, cols: &[usize]) -> Result<Vec<ExactNum>, String> {
    let mut s = 0_i64;
    let mut order = 1_usize;
    while order < m {
        order = order.checked_mul(4).ok_or("hadamard order")?;
        s = s.checked_add(1).ok_or("hadamard scale")?;
    }
    if order != m {
        return Err(format!("hadamard order {m} is not a power of four"));
    }
    let mut g = Vec::new();
    for i in 0..m {
        for c in cols {
            let odd = (i & c).count_ones().checked_rem(2) == Some(1);
            g.push(dy(if odd { -1 } else { 1 }, -s)?);
        }
    }
    Ok(g)
}

/// Containment (16.LA.5): `ball` must contain the exact value `x`.
pub fn want_contains(what: &str, ball: &Ball, x: &ExactNum) -> Result<(), String> {
    if ball.contains(x) == Tri::True {
        Ok(())
    } else {
        Err(format!("{what}: {ball:?} does not contain {x:?}"))
    }
}

/// Containment (16.LA.5): `ball` must enclose the exact value `x`.
pub fn want_encloses(what: &str, ball: &Ball, x: &ExactNum) -> Result<(), String> {
    want_contains(what, ball, x)
}

/// Every entry of `m` contains the matching exact grid entry, and the shape is `nrows × ncols`.
pub fn want_mat(
    what: &str,
    m: &BallMat,
    nrows: usize,
    ncols: usize,
    grid: &[ExactNum],
) -> Result<(), String> {
    if m.nrows() != nrows || m.ncols() != ncols {
        return Err(format!(
            "{what}: shape {}x{}, want {nrows}x{ncols}",
            m.nrows(),
            m.ncols()
        ));
    }
    for i in 0..nrows {
        for j in 0..ncols {
            want_contains(
                &format!("{what}[{i},{j}]"),
                at(m, i, j)?,
                cell(grid, ncols, i, j)?,
            )?;
        }
    }
    Ok(())
}

/// Every entry of `v` contains the matching exact value, and the lengths agree.
pub fn want_vec(what: &str, v: &BallVec, xs: &[ExactNum]) -> Result<(), String> {
    if v.len() != xs.len() {
        return Err(format!("{what}: length {}, want {}", v.len(), xs.len()));
    }
    for (i, x) in xs.iter().enumerate() {
        want_contains(&format!("{what}[{i}]"), vat(v, i)?, x)?;
    }
    Ok(())
}

/// The ball is the all-reals ball (infinite radius, not informative).
pub fn want_all_reals(what: &str, ball: &Ball) -> Result<(), String> {
    if ball.is_informative() {
        Err(format!("{what}: {ball:?} is informative, want all-reals"))
    } else {
        Ok(())
    }
}

/// `ball` contains `k · ln 2`, decided against the rigorous `constant_ball` enclosure of ln 2 at 64 bits
/// above `ball`'s precision: containing both endpoints of `k · [ln2_lo, ln2_hi]` is sufficient, and the
/// 64 guard bits make it necessary up to a relative `2^-64` of the ball's own ulp scale.
pub fn want_k_ln2(what: &str, ball: &Ball, k: i64) -> Result<(), String> {
    let prec = ball.prec().checked_add(64).ok_or("want_k_ln2 precision")?;
    let mut cc = Consts::new().map_err(|e| format!("Consts::new: {e:?}"))?;
    let c = ok(
        "constant_ball ln2",
        constant_ball(&mut cc, &Constant::Ln2, prec),
    )?;
    let rad = ok("Mag::to_exact_num", c.rad().to_exact_num())?;
    let lo = c.mid().sub_full_prec(&rad);
    let hi = c.mid().add_full_prec(&rad);
    want_contains(
        &format!("{what} (k·ln2 lower end)"),
        ball,
        &int(k).mul_full_prec(&lo),
    )?;
    want_contains(
        &format!("{what} (k·ln2 upper end)"),
        ball,
        &int(k).mul_full_prec(&hi),
    )
}

/// The call refuses with an error satisfying `pred` (`want` names it for the failure message); a value, or
/// a different refusal, fails.
pub fn want_err<T: core::fmt::Debug>(
    what: &str,
    got: Result<T, BoundError>,
    pred: fn(&BoundError) -> bool,
    want: &str,
) -> Result<(), String> {
    match got {
        Err(e) if pred(&e) => Ok(()),
        Err(e) => Err(format!("{what}: want {want}, got {e:?}")),
        Ok(v) => Err(format!("{what}: want {want}, got Ok({v:?})")),
    }
}
