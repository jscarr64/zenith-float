//! Cubature and sparse-grid quadrature (survey family `quadrature`,
//! rows R227/R228/R421): tensor-product Gauss-Legendre over a box,
//! simplex rules on a triangle and a tetrahedron, adaptive Simpson
//! in two dimensions, and Smolyak sparse-grid combination of
//! one-dimensional Gauss-Legendre rules, as free functions taking an
//! integrand closure in the shape of `quadrature.rs`
//! (`gauss_legendre(f, a, b, n, p, rm, cc)`). The integrand is
//! called as `f(point, wp, RoundingMode::None, cc)` with `point` a
//! slice of length the dimension and `wp` the working width.
//!
//! What is certified and what is estimated, stated plainly because
//! the two are easy to confuse: nothing on this layer is an
//! enclosure. A fixed rule (tensor, simplex, Smolyak) answers the
//! rule's own value at working precision; its truncation error
//! against the true integral is the caller's analysis, exactly as
//! for `gauss_legendre`. The two adaptive/levelled forms also
//! answer an `error_estimate`: adaptive Simpson's is the summed
//! Richardson estimate `|S_fine - S_coarse| / 15` over the accepted
//! panels, and Smolyak's is `|A_level - A_{level-1}|`. Both are
//! estimates, not bounds: either can understate the true error for
//! an integrand whose variation the samples miss. The certified
//! forms live on the ball layer (`zenith_float_bound::cubature`:
//! adaptive box enclosure, and tensor Boole with caller-supplied
//! sixth-derivative bounds). A ball Gauss/Smolyak enclosure with
//! only a rounding radius would be false tightness and is not
//! offered.
//!
//! Box orientation, documented because libraries differ: a bound
//! with `a > b` integrates in the decreasing direction and flips
//! the sign, per dimension, and a zero-width dimension answers
//! exactly zero without calling the integrand (the ball-quadrature
//! precedent, not the `a < b` refusal of `gauss_legendre`). A
//! degenerate simplex (zero determinant) likewise answers zero.
//!
//! Accuracy is working-precision: nodes, weights and sums are
//! formed at the word width at or above `p`, plus 128 guard bits,
//! and rounded once under `rm`; no correct-rounding claim, and the
//! truncation error of the chosen rule is separate (above).
//! Ill-conditioned rules (the negative Smolyak combination
//! coefficients, the negative centroid weight of the degree-3
//! simplex rules) lose bits against the result in proportion to
//! the cancellation actually formed.
//!
//! Deferred from the family rows, named so the gap is not silent:
//! Monte Carlo cubature (a sampler; excluded with the sampler
//! items), nested Clenshaw-Curtis / Gauss-Patterson Smolyak grids
//! (the combination here is Gauss-Legendre, so points are not
//! reused between levels), triangle degree 4 and higher
//! Dunavant/Keast simplex rules past the degrees offered, general
//! adaptive cubature past two dimensions, and infinite or
//! semi-infinite boxes. There are no `expr!` leaves: the integrand
//! is a closure (the quadrature precedent).

use alloc::vec::Vec;
use core::cmp::Ordering;
use core::ops::Neg;

use crate::defs::RoundingMode;
use crate::defs::WORD_BIT_SIZE;
use crate::gauss_kronrod::QuadratureError;
use crate::quadrature::gauss_legendre_nodes;
use crate::Consts;
use crate::ExactNum;

/// Guard bits over the word width at or above `p`.
const GUARD_BITS: usize = 128;
/// Largest box dimension the tensor / Smolyak forms build.
const MAX_CUBATURE_DIM: usize = 16;
/// Largest one-dimensional Gauss-Legendre order per dimension.
const MAX_CUBATURE_ORDER: usize = 256;
/// Largest integrand evaluation count of one fixed-rule call
/// (tensor points, or Smolyak points summed over the combination
/// and the previous level). Past it the call is `None`, a resource
/// refusal, never a silently truncated rule.
const MAX_CUBATURE_POINTS: u64 = 1 << 20;
/// Largest adaptive Simpson panel budget.
const MAX_SIMPSON_PANELS: usize = 1 << 16;

/// The value of an adaptive or levelled cubature form, with its
/// error estimate. The estimate is not a bound (module docs).
#[derive(Debug)]
pub struct CubatureResult {
    /// The rule's value, rounded once to the word width at or above
    /// `p` under the caller's rounding mode.
    pub value: ExactNum,
    /// The error estimate (Richardson for adaptive Simpson, level
    /// difference for Smolyak), rounded away from zero. Infinite
    /// for Smolyak level 1, which has no previous level to differ
    /// against: an honest absence, not a zero.
    pub error_estimate: ExactNum,
    /// Integrand evaluations actually performed, duplicates across
    /// Smolyak combination terms included.
    pub evaluations: u64,
}

/// Tolerance and panel budget of [`adaptive_simpson_2d`].
#[derive(Clone, Copy, Debug)]
pub struct SimpsonOptions<'a> {
    /// Relative tolerance (finite, non-negative): the run converges
    /// when the summed Richardson estimate is at most
    /// `tol_rel * max(1, |value|)`, with a working-precision floor
    /// as in the Gauss-Kronrod form.
    pub tol_rel: &'a ExactNum,
    /// Most panels kept at once (1 to 65536).
    pub max_panels: usize,
}

fn finite(x: &ExactNum) -> bool {
    !x.is_nan() && !x.is_inf()
}

fn work_p(p: usize) -> usize {
    let w = WORD_BIT_SIZE.max(1);
    p.div_ceil(w).saturating_mul(w).saturating_add(GUARD_BITS)
}

fn finish(mut y: ExactNum, p: usize, rm: RoundingMode) -> ExactNum {
    let w = WORD_BIT_SIZE.max(1);
    let _ = y.set_precision_body(p.div_ceil(w).saturating_mul(w), rm);
    y
}

fn zero_at(wp: usize) -> ExactNum {
    ExactNum::from_u8_body(0, wp)
}

fn one_at(wp: usize) -> ExactNum {
    ExactNum::from_u8_body(1, wp)
}

fn int_at(v: i64, wp: usize) -> ExactNum {
    if v >= 0 {
        ExactNum::from_u64_body(v as u64, wp)
    } else {
        ExactNum::from_u64_body(v.unsigned_abs(), wp).neg()
    }
}

fn add(a: &ExactNum, b: &ExactNum, wp: usize) -> ExactNum {
    ExactNum::add_ref_body(a, b, wp, RoundingMode::None)
}

fn sub(a: &ExactNum, b: &ExactNum, wp: usize) -> ExactNum {
    ExactNum::sub_ref_body(a, b, wp, RoundingMode::None)
}

fn mul(a: &ExactNum, b: &ExactNum, wp: usize) -> ExactNum {
    ExactNum::mul_ref_body(a, b, wp, RoundingMode::None)
}

fn div(a: &ExactNum, b: &ExactNum, wp: usize) -> ExactNum {
    ExactNum::div_ref_body(a, b, wp, RoundingMode::None)
}

fn copy_at(x: &ExactNum, wp: usize) -> ExactNum {
    add(x, &zero_at(wp), wp)
}

/// The shared box contract: dimension 1 to 16, every endpoint
/// finite. `Some(true)` when a dimension has zero width (the
/// integral is then exactly zero), `Some(false)` for a genuine
/// box, `None` for bad input.
fn box_state(bounds: &[(ExactNum, ExactNum)]) -> Option<bool> {
    if bounds.is_empty() || bounds.len() > MAX_CUBATURE_DIM {
        return None;
    }
    let mut degenerate = false;
    for (a, b) in bounds {
        if !finite(a) || !finite(b) {
            return None;
        }
        if a.compare(b) == Some(0) {
            degenerate = true;
        }
    }
    Some(degenerate)
}

/// Tensor-product Gauss-Legendre cubature of `f` over the box
/// `bounds` (survey rows R227/R228: the two- and three-dimensional
/// cases are `bounds.len()` 2 and 3), with `orders[i]` nodes in
/// dimension `i`, reusing the one-dimensional Gauss-Legendre nodes
/// of `quadrature.rs`. Exact for polynomials of degree at most
/// `2 * orders[i] - 1` in each variable separately. The point
/// count is the product of the orders.
///
/// `None` if the dimension is 0 or past 16, `orders` does not match
/// the dimension, an order is 0 or past 256, the point count is
/// past 2^20, an endpoint or an integrand sample is non-finite, or
/// a node fails to converge. A reversed bound flips that
/// dimension's sign; a zero-width dimension answers exactly zero
/// without calling `f` (module docs). No error estimate is
/// answered: the truncation error is the caller's analysis.
pub fn tensor_gauss_legendre<F>(
    f: F,
    bounds: &[(ExactNum, ExactNum)],
    orders: &[usize],
    p: usize,
    rm: RoundingMode,
    cc: &mut Consts,
) -> Option<ExactNum>
where
    F: FnMut(&[ExactNum], usize, RoundingMode, &mut Consts) -> ExactNum,
{
    if !crate::defs::precision_in_range(p) {
        return crate::defs::Refuse::refused();
    }
    let wp = work_p(p);
    let value = tensor_body(f, bounds, orders, wp, cc)?;
    Some(finish(value, p, rm))
}

/// The tensor rule at working width `wp`, unrounded. The box and
/// orders are validated here, so the Smolyak combination can call
/// it per term.
fn tensor_body<F>(
    mut f: F,
    bounds: &[(ExactNum, ExactNum)],
    orders: &[usize],
    wp: usize,
    cc: &mut Consts,
) -> Option<ExactNum>
where
    F: FnMut(&[ExactNum], usize, RoundingMode, &mut Consts) -> ExactNum,
{
    let degenerate = box_state(bounds)?;
    if orders.len() != bounds.len() {
        return None;
    }
    let mut points: u64 = 1;
    for &n in orders {
        if n == 0 || n > MAX_CUBATURE_ORDER {
            return None;
        }
        points = points.checked_mul(n as u64)?;
        if points > MAX_CUBATURE_POINTS {
            return None;
        }
    }
    if degenerate {
        return Some(zero_at(wp));
    }
    // Per dimension: mapped nodes with weights already scaled by
    // the signed half-width, so the tensor weight is their product.
    let two = int_at(2, wp);
    let mut grids: Vec<Vec<(ExactNum, ExactNum)>> = Vec::with_capacity(bounds.len());
    for (dim, (a, b)) in bounds.iter().enumerate() {
        let nodes = gauss_legendre_nodes(orders[dim], wp, RoundingMode::None, cc)?;
        let mid = div(&add(a, b, wp), &two, wp);
        let half = div(&sub(b, a, wp), &two, wp);
        let mut grid: Vec<(ExactNum, ExactNum)> = Vec::with_capacity(nodes.len());
        for (xi, wi) in &nodes {
            let x = add(&mid, &mul(&half, xi, wp), wp);
            let w = mul(&half, wi, wp);
            if !finite(&x) || !finite(&w) {
                return None;
            }
            grid.push((x, w));
        }
        grids.push(grid);
    }
    let d = bounds.len();
    let mut acc = zero_at(wp);
    let mut index: Vec<usize> = alloc::vec![0; d];
    loop {
        let mut point: Vec<ExactNum> = Vec::with_capacity(d);
        let mut weight = one_at(wp);
        for dim in 0..d {
            let (x, w) = &grids[dim][index[dim]];
            point.push(copy_at(x, wp));
            weight = mul(&weight, w, wp);
        }
        let y = f(&point, wp, RoundingMode::None, cc);
        if !finite(&y) {
            return None;
        }
        acc = add(&acc, &mul(&weight, &y, wp), wp);
        if !finite(&acc) {
            return None;
        }
        // Odometer increment, last dimension fastest.
        let mut dim = d;
        loop {
            if dim == 0 {
                return Some(acc);
            }
            dim -= 1;
            index[dim] += 1;
            if index[dim] < orders[dim] {
                break;
            }
            index[dim] = 0;
        }
    }
}

/// One simplex rule point: barycentric coordinates and the weight
/// on the reference simplex (weights sum to its volume: 1/2 for
/// the triangle, 1/6 for the tetrahedron).
struct SimplexPoint {
    bary: Vec<ExactNum>,
    weight: ExactNum,
}

fn rational(num: i64, den: i64, wp: usize) -> ExactNum {
    div(&int_at(num, wp), &int_at(den, wp), wp)
}

/// `sqrt(k)` at working width, for the irrational simplex nodes.
fn sqrt_int(k: i64, wp: usize) -> ExactNum {
    int_at(k, wp).sqrt_body(wp, RoundingMode::None)
}

/// The barycentric orbit of `(big, small, small, ...)` in `d + 1`
/// coordinates: one point per choice of the distinguished vertex,
/// all with weight `weight`.
fn orbit(
    big: &ExactNum,
    small: &ExactNum,
    weight: &ExactNum,
    n: usize,
    wp: usize,
) -> Vec<SimplexPoint> {
    let mut out: Vec<SimplexPoint> = Vec::with_capacity(n);
    for k in 0..n {
        let mut bary: Vec<ExactNum> = Vec::with_capacity(n);
        for i in 0..n {
            bary.push(copy_at(if i == k { big } else { small }, wp));
        }
        out.push(SimplexPoint {
            bary,
            weight: copy_at(weight, wp),
        });
    }
    out
}

/// The triangle rules by exactness degree: 1 (centroid), 2 (the
/// edge-midpoint orbit), 3 (centroid plus the 3/5 orbit, negative
/// centroid weight), 5 (Dunavant's seven points: centroid plus two
/// orbits with `sqrt(15)` coordinates). Degree 4 is not offered.
fn triangle_rule(degree: usize, wp: usize) -> Option<Vec<SimplexPoint>> {
    let third = rational(1, 3, wp);
    match degree {
        1 => Some(alloc::vec![SimplexPoint {
            bary: alloc::vec![copy_at(&third, wp), copy_at(&third, wp), third],
            weight: rational(1, 2, wp),
        }]),
        2 => Some(orbit(
            &rational(2, 3, wp),
            &rational(1, 6, wp),
            &rational(1, 6, wp),
            3,
            wp,
        )),
        3 => {
            let mut pts = alloc::vec![SimplexPoint {
                bary: alloc::vec![copy_at(&third, wp), copy_at(&third, wp), third],
                weight: rational(-9, 32, wp),
            }];
            pts.extend(orbit(
                &rational(3, 5, wp),
                &rational(1, 5, wp),
                &rational(25, 96, wp),
                3,
                wp,
            ));
            Some(pts)
        }
        5 => {
            let s15 = sqrt_int(15, wp);
            let nine = int_at(9, wp);
            let six = int_at(6, wp);
            let two = int_at(2, wp);
            let den21 = int_at(21, wp);
            // Orbit A: ((9 + 2 sqrt15)/21, (6 - sqrt15)/21, ...),
            // weight (155 - sqrt15)/2400 on the reference triangle.
            let big_a = div(&add(&nine, &mul(&two, &s15, wp), wp), &den21, wp);
            let small_a = div(&sub(&six, &s15, wp), &den21, wp);
            let weight_a = div(&sub(&int_at(155, wp), &s15, wp), &int_at(2400, wp), wp);
            // Orbit B: ((9 - 2 sqrt15)/21, (6 + sqrt15)/21, ...),
            // weight (155 + sqrt15)/2400.
            let big_b = div(&sub(&nine, &mul(&two, &s15, wp), wp), &den21, wp);
            let small_b = div(&add(&six, &s15, wp), &den21, wp);
            let weight_b = div(&add(&int_at(155, wp), &s15, wp), &int_at(2400, wp), wp);
            let mut pts = alloc::vec![SimplexPoint {
                bary: alloc::vec![copy_at(&third, wp), copy_at(&third, wp), third],
                weight: rational(9, 80, wp),
            }];
            pts.extend(orbit(&big_a, &small_a, &weight_a, 3, wp));
            pts.extend(orbit(&big_b, &small_b, &weight_b, 3, wp));
            Some(pts)
        }
        _ => None,
    }
}

/// The tetrahedron rules by exactness degree: 1 (centroid), 2 (the
/// `sqrt(5)` orbit), 3 (centroid plus the 1/2 orbit, negative
/// centroid weight). Higher Keast rules are not offered.
fn tetrahedron_rule(degree: usize, wp: usize) -> Option<Vec<SimplexPoint>> {
    let quarter = rational(1, 4, wp);
    match degree {
        1 => Some(alloc::vec![SimplexPoint {
            bary: alloc::vec![
                copy_at(&quarter, wp),
                copy_at(&quarter, wp),
                copy_at(&quarter, wp),
                quarter
            ],
            weight: rational(1, 6, wp),
        }]),
        2 => {
            let s5 = sqrt_int(5, wp);
            let five = int_at(5, wp);
            let three = int_at(3, wp);
            let den20 = int_at(20, wp);
            let big = div(&add(&five, &mul(&three, &s5, wp), wp), &den20, wp);
            let small = div(&sub(&five, &s5, wp), &den20, wp);
            Some(orbit(&big, &small, &rational(1, 24, wp), 4, wp))
        }
        3 => {
            let mut pts = alloc::vec![SimplexPoint {
                bary: alloc::vec![
                    copy_at(&quarter, wp),
                    copy_at(&quarter, wp),
                    copy_at(&quarter, wp),
                    quarter
                ],
                weight: rational(-2, 15, wp),
            }];
            pts.extend(orbit(
                &rational(1, 2, wp),
                &rational(1, 6, wp),
                &rational(3, 40, wp),
                4,
                wp,
            ));
            Some(pts)
        }
        _ => None,
    }
}

/// Evaluate a simplex rule: the integral is the absolute
/// determinant of the edge matrix times the reference rule sum
/// (the reference weights already sum to the reference volume).
/// `vertices` is `d + 1` points of dimension `d`; `det` is the
/// signed determinant, zero for a degenerate simplex.
fn simplex_body<F>(
    mut f: F,
    vertices: &[Vec<ExactNum>],
    det: &ExactNum,
    rule: &[SimplexPoint],
    wp: usize,
    cc: &mut Consts,
) -> Option<ExactNum>
where
    F: FnMut(&[ExactNum], usize, RoundingMode, &mut Consts) -> ExactNum,
{
    if det.is_zero() {
        return Some(zero_at(wp));
    }
    let d = vertices[0].len();
    let mut acc = zero_at(wp);
    for pt in rule {
        let mut point: Vec<ExactNum> = Vec::with_capacity(d);
        for dim in 0..d {
            let mut coord = zero_at(wp);
            for (v, bary) in vertices.iter().zip(pt.bary.iter()) {
                coord = add(&coord, &mul(bary, &v[dim], wp), wp);
            }
            if !finite(&coord) {
                return None;
            }
            point.push(coord);
        }
        let y = f(&point, wp, RoundingMode::None, cc);
        if !finite(&y) {
            return None;
        }
        acc = add(&acc, &mul(&pt.weight, &y, wp), wp);
        if !finite(&acc) {
            return None;
        }
    }
    let scale = det.abs_ref();
    let out = mul(&scale, &acc, wp);
    if finite(&out) {
        Some(out)
    } else {
        None
    }
}

fn vertices_finite<const D: usize>(vertices: &[[ExactNum; D]]) -> bool {
    vertices.iter().all(|v| v.iter().all(finite))
}

/// Simplex cubature of `f` over the triangle `vertices` (survey
/// row R227, simplex rules), by the rule of exactness `degree`:
/// 1, 2, 3 or 5 (degree 4 is not offered). Exact for polynomials
/// of total degree at most `degree`. Vertex order does not matter
/// (the absolute determinant scales the reference rule).
///
/// `None` for another degree, a non-finite vertex, or a
/// non-finite integrand sample. A degenerate (collinear) triangle
/// answers exactly zero without calling `f`.
pub fn simplex_triangle<F>(
    f: F,
    vertices: &[[ExactNum; 2]; 3],
    degree: usize,
    p: usize,
    rm: RoundingMode,
    cc: &mut Consts,
) -> Option<ExactNum>
where
    F: FnMut(&[ExactNum], usize, RoundingMode, &mut Consts) -> ExactNum,
{
    if !crate::defs::precision_in_range(p) {
        return crate::defs::Refuse::refused();
    }
    if !vertices_finite(vertices) {
        return None;
    }
    let wp = work_p(p);
    let rule = triangle_rule(degree, wp)?;
    let ux = sub(&vertices[1][0], &vertices[0][0], wp);
    let uy = sub(&vertices[1][1], &vertices[0][1], wp);
    let vx = sub(&vertices[2][0], &vertices[0][0], wp);
    let vy = sub(&vertices[2][1], &vertices[0][1], wp);
    let det = sub(&mul(&ux, &vy, wp), &mul(&uy, &vx, wp), wp);
    let owned: Vec<Vec<ExactNum>> = vertices
        .iter()
        .map(|v| alloc::vec![copy_at(&v[0], wp), copy_at(&v[1], wp)])
        .collect();
    let value = simplex_body(f, &owned, &det, &rule, wp, cc)?;
    Some(finish(value, p, rm))
}

/// Simplex cubature of `f` over the tetrahedron `vertices`, by
/// the rule of exactness `degree`: 1, 2 or 3. Exact for
/// polynomials of total degree at most `degree`. Vertex order
/// does not matter (the absolute determinant scales the reference
/// rule).
///
/// `None` for another degree, a non-finite vertex, or a
/// non-finite integrand sample. A degenerate (coplanar)
/// tetrahedron answers exactly zero without calling `f`.
pub fn simplex_tetrahedron<F>(
    f: F,
    vertices: &[[ExactNum; 3]; 4],
    degree: usize,
    p: usize,
    rm: RoundingMode,
    cc: &mut Consts,
) -> Option<ExactNum>
where
    F: FnMut(&[ExactNum], usize, RoundingMode, &mut Consts) -> ExactNum,
{
    if !crate::defs::precision_in_range(p) {
        return crate::defs::Refuse::refused();
    }
    if !vertices_finite(vertices) {
        return None;
    }
    let wp = work_p(p);
    let rule = tetrahedron_rule(degree, wp)?;
    // Edge vectors from vertex 0; det = u . (v x w).
    let mut edge: Vec<Vec<ExactNum>> = Vec::with_capacity(3);
    for v in &vertices[1..] {
        edge.push(alloc::vec![
            sub(&v[0], &vertices[0][0], wp),
            sub(&v[1], &vertices[0][1], wp),
            sub(&v[2], &vertices[0][2], wp),
        ]);
    }
    let (u, v, w) = (&edge[0], &edge[1], &edge[2]);
    let cross = alloc::vec![
        sub(&mul(&v[1], &w[2], wp), &mul(&v[2], &w[1], wp), wp),
        sub(&mul(&v[2], &w[0], wp), &mul(&v[0], &w[2], wp), wp),
        sub(&mul(&v[0], &w[1], wp), &mul(&v[1], &w[0], wp), wp),
    ];
    let det = add(
        &add(&mul(&u[0], &cross[0], wp), &mul(&u[1], &cross[1], wp), wp),
        &mul(&u[2], &cross[2], wp),
        wp,
    );
    let owned: Vec<Vec<ExactNum>> = vertices
        .iter()
        .map(|v| alloc::vec![copy_at(&v[0], wp), copy_at(&v[1], wp), copy_at(&v[2], wp)])
        .collect();
    let value = simplex_body(f, &owned, &det, &rule, wp, cc)?;
    Some(finish(value, p, rm))
}

/// One adaptive Simpson panel: its extrapolated value and
/// Richardson error estimate, ordered by estimate (largest first
/// out of the heap), ties by insertion sequence, so the subdivision
/// order is deterministic for a deterministic integrand.
struct SimpsonPanel {
    lo: [ExactNum; 2],
    hi: [ExactNum; 2],
    value: ExactNum,
    err: ExactNum,
    split_dim: usize,
    seq: u64,
}

impl PartialEq for SimpsonPanel {
    fn eq(&self, other: &Self) -> bool {
        self.seq == other.seq && self.err.compare(&other.err) == Some(0)
    }
}

impl Eq for SimpsonPanel {}

impl PartialOrd for SimpsonPanel {
    fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
        Some(self.cmp(other))
    }
}

impl Ord for SimpsonPanel {
    fn cmp(&self, other: &Self) -> Ordering {
        match self.err.compare(&other.err) {
            Some(-1) => Ordering::Less,
            Some(1) => Ordering::Greater,
            _ => self.seq.cmp(&other.seq),
        }
    }
}

/// The Simpson panel value, Richardson estimate and split
/// dimension over `[lo, hi]`, from the 5 by 5 grid at quarter
/// points: the coarse tensor Simpson rule reads the even grid
/// points, the fine rule sums the four quadrant Simpson rules,
/// the answered value is the Richardson extrapolation
/// `S_fine + (S_fine - S_coarse) / 15` and the estimate is
/// `|S_fine - S_coarse| / 15` (the order-4 divisor `2^4 - 1`).
/// The split dimension is the one whose one-dimensional
/// refinement (composite Simpson in that dimension, coarse in the
/// other) moves the coarse value more, so a panel varying in one
/// direction only is bisected in that direction. Evaluations: 25,
/// counted by the caller.
fn simpson_panel<F>(
    f: &mut F,
    lo: &[ExactNum; 2],
    hi: &[ExactNum; 2],
    wp: usize,
    cc: &mut Consts,
) -> Option<(ExactNum, ExactNum, usize)>
where
    F: FnMut(&[ExactNum], usize, RoundingMode, &mut Consts) -> ExactNum,
{
    let mut xs: Vec<ExactNum> = Vec::with_capacity(5);
    let mut ys: Vec<ExactNum> = Vec::with_capacity(5);
    for dim in 0..2 {
        let step = div(&sub(&hi[dim], &lo[dim], wp), &int_at(4, wp), wp);
        let grid = if dim == 0 { &mut xs } else { &mut ys };
        for i in 0..5 {
            grid.push(add(&lo[dim], &mul(&int_at(i, wp), &step, wp), wp));
        }
    }
    // grid[j][i] = f(xs[i], ys[j]).
    let mut grid: Vec<Vec<ExactNum>> = Vec::with_capacity(5);
    for y in &ys {
        let mut row: Vec<ExactNum> = Vec::with_capacity(5);
        for x in &xs {
            let point = alloc::vec![copy_at(x, wp), copy_at(y, wp)];
            let value = f(&point, wp, RoundingMode::None, cc);
            if !finite(&value) {
                return None;
            }
            row.push(value);
        }
        grid.push(row);
    }
    let hx = sub(&hi[0], &lo[0], wp);
    let hy = sub(&hi[1], &lo[1], wp);
    let area = mul(&hx, &hy, wp);
    let w = [1i64, 4, 1];
    // Coarse: (Hx Hy / 36) * sum over even points, weights 1,4,1.
    let mut coarse_sum = zero_at(wp);
    for (a, wa) in w.iter().enumerate() {
        for (b, wb) in w.iter().enumerate() {
            let term = mul(&int_at(wa * wb, wp), &grid[2 * b][2 * a], wp);
            coarse_sum = add(&coarse_sum, &term, wp);
        }
    }
    let coarse = div(&mul(&area, &coarse_sum, wp), &int_at(36, wp), wp);
    // Fine: sum of the four quadrant rules, each of area / 4 with
    // the same 1,4,1 weights on its 3 by 3 subgrid.
    let mut fine_sum = zero_at(wp);
    for qy in 0..2 {
        for qx in 0..2 {
            for (a, wa) in w.iter().enumerate() {
                for (b, wb) in w.iter().enumerate() {
                    let term = mul(&int_at(wa * wb, wp), &grid[2 * qy + b][2 * qx + a], wp);
                    fine_sum = add(&fine_sum, &term, wp);
                }
            }
        }
    }
    let fine = div(&mul(&area, &fine_sum, wp), &int_at(144, wp), wp);
    // One-dimensional refinements from the same grid: composite
    // Simpson weights 1,4,2,4,1 in the refined dimension (factor
    // H/12) against coarse 1,4,1 in the other (factor H/6).
    let cw = [1i64, 4, 2, 4, 1];
    let mut x_sum = zero_at(wp);
    let mut y_sum = zero_at(wp);
    for (a, wa) in cw.iter().enumerate() {
        for (b, wb) in w.iter().enumerate() {
            let tx = mul(&int_at(wa * wb, wp), &grid[2 * b][a], wp);
            x_sum = add(&x_sum, &tx, wp);
            let ty = mul(&int_at(wa * wb, wp), &grid[a][2 * b], wp);
            y_sum = add(&y_sum, &ty, wp);
        }
    }
    let refined_x = div(&mul(&area, &x_sum, wp), &int_at(72, wp), wp);
    let refined_y = div(&mul(&area, &y_sum, wp), &int_at(72, wp), wp);
    let move_x = sub(&refined_x, &coarse, wp).abs_ref();
    let move_y = sub(&refined_y, &coarse, wp).abs_ref();
    let split_dim = if move_x.compare(&move_y) == Some(-1) { 1 } else { 0 };
    let diff = sub(&fine, &coarse, wp);
    let correction = div(&diff, &int_at(15, wp), wp);
    let value = add(&fine, &correction, wp);
    let err = correction.abs_ref();
    if finite(&value) && finite(&err) {
        Some((value, err, split_dim))
    } else {
        None
    }
}

/// Adaptive Simpson cubature of `f` over the two-dimensional box
/// `bounds` (survey row R227): panels are bisected in their
/// larger-error direction, largest Richardson estimate first,
/// until the summed estimate meets
/// `opts.tol_rel * max(1, |value|)` (with a working-precision
/// floor) or the panel budget runs out.
///
/// The answered estimate is an estimate, not a bound (module
/// docs). A reversed bound flips that dimension's sign; a
/// zero-width dimension answers exactly zero, estimate zero,
/// without calling `f`.
///
/// # Errors
/// [`QuadratureError::InvalidArgument`] for a non-finite endpoint,
/// a non-finite or negative `tol_rel`, or `max_panels` outside
/// 1 to 65536. [`QuadratureError::NotConverged`] for a non-finite
/// integrand sample or panel value. A spent budget is not an
/// error: the best value answers with `false`, as in the
/// Gauss-Kronrod estimate form.
pub fn adaptive_simpson_2d<F>(
    mut f: F,
    bounds: &[(ExactNum, ExactNum); 2],
    opts: SimpsonOptions<'_>,
    p: usize,
    rm: RoundingMode,
    cc: &mut Consts,
) -> Result<(CubatureResult, bool), QuadratureError>
where
    F: FnMut(&[ExactNum], usize, RoundingMode, &mut Consts) -> ExactNum,
{
    if !crate::defs::precision_in_range(p) {
        return crate::defs::Refuse::refused();
    }
    let invalid = QuadratureError::InvalidArgument;
    if opts.max_panels == 0 || opts.max_panels > MAX_SIMPSON_PANELS {
        return Err(invalid);
    }
    if !finite(opts.tol_rel) || opts.tol_rel.is_negative() {
        return Err(invalid);
    }
    for (a, b) in bounds {
        if !finite(a) || !finite(b) {
            return Err(invalid);
        }
    }
    let wp = work_p(p);
    if bounds.iter().any(|(a, b)| a.compare(b) == Some(0)) {
        return Ok((
            CubatureResult {
                value: finish(zero_at(wp), p, rm),
                error_estimate: finish(zero_at(wp), p, RoundingMode::FromZero),
                evaluations: 0,
            },
            true,
        ));
    }
    let lo = [copy_at(&bounds[0].0, wp), copy_at(&bounds[1].0, wp)];
    let hi = [copy_at(&bounds[0].1, wp), copy_at(&bounds[1].1, wp)];
    let mut evaluations: u64 = 0;
    let (value, err, split_dim) =
        simpson_panel(&mut f, &lo, &hi, wp, cc).ok_or(QuadratureError::NotConverged)?;
    evaluations += 25;
    let mut heap: alloc::collections::BinaryHeap<SimpsonPanel> =
        alloc::collections::BinaryHeap::new();
    heap.push(SimpsonPanel {
        lo,
        hi,
        value,
        err,
        split_dim,
        seq: 0,
    });
    let mut next_seq: u64 = 1;
    let tol_rel = copy_at(opts.tol_rel, wp);
    loop {
        let mut total_value = zero_at(wp);
        let mut total_err = zero_at(wp);
        for panel in heap.iter() {
            total_value = add(&total_value, &panel.value, wp);
            total_err = add(&total_err, &panel.err, wp);
        }
        if !finite(&total_value) || !finite(&total_err) {
            return Err(QuadratureError::NotConverged);
        }
        let scale = if total_value.abs_cmp(&one_at(wp)) == Some(1) {
            total_value.abs_ref()
        } else {
            one_at(wp)
        };
        let mut tol = mul(&tol_rel, &scale, wp);
        // Working-precision floor: 2^-(wp - 8), as the Gauss-Kronrod
        // floor keeps a zero tolerance from demanding the impossible.
        let floor = one_at(wp).ldexp_body(-(wp as i64 - 8), wp, RoundingMode::None);
        if tol.compare(&floor) == Some(-1) {
            tol = floor;
        }
        let converged = total_err.compare(&tol) != Some(1);
        if converged || heap.len() >= opts.max_panels {
            return Ok((
                CubatureResult {
                    value: finish(total_value, p, rm),
                    error_estimate: finish(total_err, p, RoundingMode::FromZero),
                    evaluations,
                },
                converged,
            ));
        }
        let panel = heap.pop().ok_or(QuadratureError::NotConverged)?;
        let dim = panel.split_dim;
        let mid = div(&add(&panel.lo[dim], &panel.hi[dim], wp), &int_at(2, wp), wp);
        for side in 0..2 {
            let mut clo = [copy_at(&panel.lo[0], wp), copy_at(&panel.lo[1], wp)];
            let mut chi = [copy_at(&panel.hi[0], wp), copy_at(&panel.hi[1], wp)];
            if side == 0 {
                chi[dim] = copy_at(&mid, wp);
            } else {
                clo[dim] = copy_at(&mid, wp);
            }
            let (value, err, split_dim) =
                simpson_panel(&mut f, &clo, &chi, wp, cc).ok_or(QuadratureError::NotConverged)?;
            evaluations += 25;
            heap.push(SimpsonPanel {
                lo: clo,
                hi: chi,
                value,
                err,
                split_dim,
                seq: next_seq,
            });
            next_seq += 1;
        }
    }
}

/// The compositions of `total` into `d` parts, each at least 1, in
/// lexicographic order: the Smolyak multi-indices of one total.
fn compositions(total: usize, d: usize) -> Vec<Vec<usize>> {
    if d == 1 {
        return if total >= 1 { alloc::vec![alloc::vec![total]] } else { Vec::new() };
    }
    let mut out: Vec<Vec<usize>> = Vec::new();
    let mut first = 1;
    while first + (d - 1) <= total {
        for rest in compositions(total - first, d - 1) {
            let mut index = alloc::vec![first];
            index.extend(rest);
            out.push(index);
        }
        first += 1;
    }
    out
}

/// The small binomial coefficient `C(n, k)` for the Smolyak
/// combination coefficients (`n` is at most the dimension, 15).
fn binomial(n: usize, k: usize) -> i64 {
    if k > n {
        return 0;
    }
    let k = k.min(n - k);
    let mut acc: i64 = 1;
    for i in 0..k {
        acc = acc * (n - i) as i64 / (i + 1) as i64;
    }
    acc
}

/// The evaluation count of the Smolyak combination at `level` in
/// dimension `d`, or `None` past the point cap: the sum over
/// combination terms of the product of their one-dimensional
/// orders `2^(i_j - 1)`. Counted before any evaluation, so an
/// over-cap level refuses without calling the integrand.
fn smolyak_points(d: usize, level: usize) -> Option<u64> {
    let q = d.checked_add(level)?.checked_sub(1)?;
    let mut total: u64 = 0;
    let mut sum = level;
    while sum <= q {
        for index in compositions(sum, d) {
            let mut points: u64 = 1;
            for &i in &index {
                let order = 1u64.checked_shl(u32::try_from(i - 1).ok()?)?;
                points = points.checked_mul(order)?;
                if points > MAX_CUBATURE_POINTS {
                    return None;
                }
            }
            total = total.checked_add(points)?;
            if total > MAX_CUBATURE_POINTS {
                return None;
            }
        }
        sum += 1;
    }
    Some(total)
}

/// The Smolyak combination value at `level`, unrounded:
/// `A(q, d) = sum_{level <= |i| <= q} (-1)^(q - |i|) C(d - 1, q - |i|)
/// (U^{i_1} tensor ... tensor U^{i_d})` with `q = d + level - 1`
/// and `U^l` the Gauss-Legendre rule of order `2^(l - 1)`. The box
/// is already validated and the point count already capped.
fn smolyak_body<F>(
    mut f: F,
    bounds: &[(ExactNum, ExactNum)],
    level: usize,
    wp: usize,
    cc: &mut Consts,
) -> Option<ExactNum>
where
    F: FnMut(&[ExactNum], usize, RoundingMode, &mut Consts) -> ExactNum,
{
    let d = bounds.len();
    let q = d + level - 1;
    let mut acc = zero_at(wp);
    let mut sum = level;
    while sum <= q {
        let back = q - sum;
        let coef = binomial(d - 1, back) * if back.is_multiple_of(2) { 1 } else { -1 };
        for index in compositions(sum, d) {
            let orders: Vec<usize> = index.iter().map(|&i| 1usize << (i - 1)).collect();
            let term = tensor_body(&mut f, bounds, &orders, wp, cc)?;
            acc = add(&acc, &mul(&int_at(coef, wp), &term, wp), wp);
            if !finite(&acc) {
                return None;
            }
        }
        sum += 1;
    }
    Some(acc)
}

/// Smolyak sparse-grid cubature of `f` over the box `bounds`
/// (survey row R421), at `level` (at least 1): the combination
/// technique over one-dimensional Gauss-Legendre rules `U^l` of
/// order `2^(l - 1)`, `A(q, d)` with `q = d + level - 1` (the
/// formula is on `smolyak_body`). Level 1 is the tensor midpoint
/// rule; each level roughly doubles the one-dimensional exactness
/// while the point count grows like `2^level * level^(d - 1)`
/// instead of the tensor product's `2^(level * d)`. Exact for
/// polynomials of total degree at most `2 * level - 1`. The rules
/// are not nested (Gauss-Legendre points do not repeat between
/// orders), so evaluations are counted with duplicates and no
/// point reuse is claimed; nested Clenshaw-Curtis grids are
/// deferred (module docs).
///
/// The error estimate is `|A_level - A_{level - 1}|`, an estimate,
/// not a bound; at level 1 it is infinite (no previous level). A
/// reversed bound flips that dimension's sign; a zero-width
/// dimension answers exactly zero, estimate zero, without calling
/// `f`.
///
/// `None` if the dimension is 0 or past 16, `level` is 0, the
/// evaluation count (this level plus the previous, for the
/// estimate) is past 2^20, an endpoint or an integrand sample is
/// non-finite, or a node fails to converge.
pub fn smolyak_gauss_legendre<F>(
    mut f: F,
    bounds: &[(ExactNum, ExactNum)],
    level: usize,
    p: usize,
    rm: RoundingMode,
    cc: &mut Consts,
) -> Option<CubatureResult>
where
    F: FnMut(&[ExactNum], usize, RoundingMode, &mut Consts) -> ExactNum,
{
    if !crate::defs::precision_in_range(p) {
        return crate::defs::Refuse::refused();
    }
    let degenerate = box_state(bounds)?;
    if level == 0 {
        return None;
    }
    let d = bounds.len();
    let points = smolyak_points(d, level)?;
    let prev_points = if level >= 2 { smolyak_points(d, level - 1)? } else { 0 };
    if points.checked_add(prev_points)? > MAX_CUBATURE_POINTS {
        return None;
    }
    let wp = work_p(p);
    if degenerate {
        return Some(CubatureResult {
            value: finish(zero_at(wp), p, rm),
            error_estimate: finish(zero_at(wp), p, RoundingMode::FromZero),
            evaluations: 0,
        });
    }
    let value = smolyak_body(&mut f, bounds, level, wp, cc)?;
    let estimate = if level >= 2 {
        let prev = smolyak_body(&mut f, bounds, level - 1, wp, cc)?;
        sub(&value, &prev, wp).abs_ref()
    } else {
        crate::INF_POS
    };
    Some(CubatureResult {
        value: finish(value, p, rm),
        error_estimate: finish(estimate, p, RoundingMode::FromZero),
        evaluations: points + prev_points,
    })
}
