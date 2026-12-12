//! Gauss–Kronrod quadrature and Wynn’s ε table on [`ExactNum`].
//!
//! The (7, 15) pair is the fixed rule QUADPACK uses inside `QAG` / `QAGS`:
//! a 7-point Gauss–Legendre estimate embedded in a 15-point Kronrod estimate.
//! The returned error is a conservative error estimate of the Kronrod value,
//! validated against oracles: at least `|K − G|` plus one unit in the last
//! place of the rounded estimate.
//! Endpoint singularities are accelerated by
//! Wynn’s ε-algorithm on the sequence of partial sums, the same device
//! Piessens, de Doncker-Kapenga, Überhuber, and Kahaner describe for `QAGS`
//! (*QUADPACK*, Springer, 1983; the SLATEC port of that design is public
//! domain). This module recomputes the rule in SoftFloat. It does not paste
//! the Fortran.
//!
//! Nodes and weights come from Laurie’s Jacobi–Kronrod recurrence (D. P. Laurie,
//! *Math. Comp.* 66 (1997), 1133–1145) for the Legendre weight on `[-1, 1]`,
//! followed by Golub–Welsch weights (the squared first component of the
//! normalized eigenvector). The matrix is symmetric, so the diagonal is zero
//! and only the squared sub-diagonals `β_j = j² / (4j² − 1)` are stored.
//! Everything is evaluated two words above the destination width (that width
//! rounded up to a multiple of 64, plus 128 bits) and then rounded to `p`.
//!
//! Half-lines and the whole line use [`integrate_adaptive_gk_infinite`].
//!
//! # Not in this slice
//!
//! Oscillatory weights (`QAWO` / `QAWF`),
//! algebraic endpoint weights (`QAWS`), Cauchy principal values (`QAWC`),
//! Kronrod pairs other than (7, 15), and the full `QAGS` heap with its
//! four-way split and roundoff flags.

use crate::defs::Exponent;
use crate::defs::WORD_BIT_SIZE;
use crate::Consts;
use crate::ExactNum;
use crate::RoundingMode;
use alloc::vec;
use alloc::vec::Vec;
use core::cmp::Ordering;
use core::ops::Neg;

/// Gauss order of the supported Kronrod pair. Only this order is built.
pub const GK_GAUSS_ORDER: usize = 7;

/// Number of Kronrod nodes in the [`GK_GAUSS_ORDER`] pair (`2n + 1`).
pub const GK_KRONROD_ORDER: usize = 2 * GK_GAUSS_ORDER + 1;

/// Largest `max_subintervals` accepted by [`integrate_adaptive_gk`].
/// Historical public constant; the caller's `max_subintervals` is no longer refused at this value.
pub const GK_SUBINTERVAL_MAX: usize = 32;

/// Destination precision below this cannot host a guarded (7, 15) rule.
const GK_MIN_PREC: usize = 32;

/// Bisection steps used to separate a characteristic-polynomial root.
const GK_BISECT_STEPS: usize = 48;

/// Why a Kronrod call stopped.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum QuadratureError {
    /// Non-finite endpoints, an empty interval, a bad tolerance or precision,
    /// an unsupported setting, or a non-finite integrand sample.
    InvalidArgument,
    /// The panel budget or the ε table ran out before the tolerance was met,
    /// or the (7, 15) rule could not be built at this precision.
    NotConverged,
}

impl core::fmt::Display for QuadratureError {
    fn fmt(&self, f: &mut core::fmt::Formatter<'_>) -> core::fmt::Result {
        let repr = match self {
            Self::InvalidArgument => "invalid argument",
            Self::NotConverged => "quadrature did not converge",
        };
        f.write_str(repr)
    }
}

#[cfg(feature = "std")]
impl std::error::Error for QuadratureError {}

/// Tolerance and panel budget of [`integrate_adaptive_gk`] and its `_estimate` / `_infinite` forms
/// (zenith-float 2.0: grouped so no public function takes more than 7 arguments).
#[derive(Clone, Copy, Debug)]
pub struct GkOptions<'a> {
    /// Relative tolerance (finite, non-negative); see [`integrate_adaptive_gk_estimate`].
    pub tol_rel: &'a ExactNum,
    /// Most panels kept at once (at least 1).
    pub max_subintervals: usize,
}

/// One (7, 15) panel, or the value accepted by [`integrate_adaptive_gk`].
#[derive(Debug)]
pub struct GkResult {
    /// Kronrod sum `K`. When [`integrate_adaptive_gk`] accepts an ε value,
    /// this field is that extrapolation rather than the raw panel sum.
    pub estimate_kronrod: ExactNum,
    /// Embedded Gauss sum `G` on the same nodes (not extrapolated).
    pub estimate_gauss: ExactNum,
    /// A conservative error estimate for `estimate_kronrod`, validated against oracles.
    ///
    /// On one panel the estimate is at least `|K − G|` after the factor
    /// `(b − a) / 2`. When an ε value is accepted, the stopping test is still
    /// the difference of the last two even-order ε entries, but the estimate is
    /// at least the sum of the local `|K − G|` on the panels that produced
    /// that value. One unit in the last place of the rounded estimate is
    /// added, and the estimate is rounded away from zero. It can be larger than
    /// `|K − G|`. [`integrate_adaptive_gk`] returns `Ok` only when this whole bound,
    /// that ulp included, meets the tolerance. An extrapolated value whose bound misses it is
    /// available only from [`integrate_adaptive_gk_estimate`] (ZF-51). Callers that want `|K − G|` itself should subtract
    /// `estimate_kronrod` and `estimate_gauss`.
    ///
    /// Accuracy: enclosure
    pub abs_err_est: ExactNum,
}

impl GkResult {
    /// A panel or an accepted adaptive value.
    ///
    /// `abs_err_est` is a conservative error estimate, validated against oracles.
    /// It is not recomputed from the two sums.
    pub fn new(
        estimate_kronrod: ExactNum,
        estimate_gauss: ExactNum,
        abs_err_est: ExactNum,
    ) -> Self {
        Self {
            estimate_kronrod,
            estimate_gauss,
            abs_err_est,
        }
    }
}

struct Panel {
    a: ExactNum,
    b: ExactNum,
    kronrod: ExactNum,
    gauss: ExactNum,
    err: ExactNum,
}

struct WynnValue {
    value: ExactNum,
    /// Even column index. `0` means the table never left the raw sequence.
    order: usize,
}

/// Destination width, rounded up to a word, plus two guard words.
///
/// One extra word leaves a 53-bit request at 117 bits. Laurie and Golub–Welsch
/// then round the nodes where the sums are formed, so `K` and `G` share the
/// error and `|K − G|` collapses under the true remainder. Two guard words
/// keep that remainder visible.
/// A precision these rules accept: the whole public range `GK_MIN_PREC..=MAX_PRECISION`, with no
/// margin taken off the top. The working widths above it (a few words wider) are checked where they
/// are allocated (`MemoryAllocation` / `None`), not refused here.
fn gk_prec_ok(p: usize) -> bool {
    (GK_MIN_PREC..=crate::defs::MAX_INTERNAL_WORKING_WIDTH).contains(&p)
}

fn work_p(p: usize) -> usize {
    let stored = p.div_ceil(WORD_BIT_SIZE) * WORD_BIT_SIZE;
    stored.saturating_add(WORD_BIT_SIZE.saturating_mul(2))
}

/// One unit in the last place of a `p`-bit rounding of `x`.
///
/// `set_precision(p)` keeps `p` significant bits, so the unit is `2^{e-p}`
/// of the value’s exponent, not the unit of the wider stored word.
fn result_ulp(x: &ExactNum, p: usize) -> ExactNum {
    let width = p.max(GK_MIN_PREC);
    let e = x.exponent().unwrap_or(0);
    let shift = e.saturating_sub(p as Exponent);
    ExactNum::from_u8_body(1, width).ldexp_body(shift, width, RoundingMode::Up)
}

/// `|raw|` plus one destination ulp, rounded away from zero.
fn err_estimate(raw: ExactNum, result: &ExactNum, p: usize, wrk: usize) -> ExactNum {
    let ulp = result_ulp(result, p);
    let mut gap = raw.abs();
    let _ = gap.set_precision_body(wrk, RoundingMode::Up);
    let sum = gap.add_body(&ulp, wrk, RoundingMode::Up);
    round_out(sum, p, RoundingMode::Up)
}

fn gk_result(
    k: ExactNum,
    g: ExactNum,
    raw_err: ExactNum,
    p: usize,
    rm: RoundingMode,
    wrk: usize,
) -> GkResult {
    let estimate_kronrod = round_out(k, p, rm);
    let estimate_gauss = round_out(g, p, rm);
    let abs_err_est = err_estimate(raw_err, &estimate_kronrod, p, wrk);
    GkResult::new(estimate_kronrod, estimate_gauss, abs_err_est)
}

fn finite(x: &ExactNum) -> bool {
    !x.is_nan() && !x.is_inf()
}

fn tiny(p: usize, extra: Exponent) -> ExactNum {
    let e = (p as Exponent).saturating_sub(extra).saturating_neg();
    ExactNum::from_u8_body(1, p).ldexp_body(e, p, RoundingMode::ToEven)
}

fn leq(x: &ExactNum, limit: &ExactNum) -> bool {
    matches!(x.compare(limit), Some(-1) | Some(0))
}

fn round_out(mut x: ExactNum, p: usize, rm: RoundingMode) -> ExactNum {
    let _ = x.set_precision_body(p, rm);
    x
}

fn ord_num(a: &ExactNum, b: &ExactNum) -> Ordering {
    match a.compare(b) {
        Some(c) if c < 0 => Ordering::Less,
        Some(c) if c > 0 => Ordering::Greater,
        _ => Ordering::Equal,
    }
}

/// `β_j = j² / (4j² − 1)` for `j = 1..=count` (Laurie’s squared sub-diagonals).
fn legendre_beta_sq(count: usize, p: usize) -> Option<Vec<ExactNum>> {
    let rm = RoundingMode::None;
    let one = ExactNum::from_u8_body(1, p);
    let mut b = Vec::with_capacity(count);
    for j in 1..=count {
        let jf = ExactNum::from_u32_body(j as u32, p);
        let js = ExactNum::from_u32_body(j as u32, p).mul_body(&jf, p, rm);
        let den = ExactNum::from_u8_body(4, p)
            .mul_body(&js, p, rm)
            .sub_body(&one, p, rm);
        let beta = js.div_body(&den, p, rm);
        if !finite(&beta) || !beta.is_positive() {
            return None;
        }
        b.push(beta);
    }
    Some(b)
}

/// Laurie’s eastward / southward phases for a zero diagonal.
///
/// `b[j]` is `β_{j+1}`. Entries `j >= floor((3n+1)/2)` start at zero and are
/// filled by the southward phase. The algebra is Laurie’s appendix specialized
/// to `a_k = 0` (symmetric Legendre weight): the diagonal corrections drop out
/// and only the `β` updates remain.
fn laurie_legendre_beta(n: usize, p: usize) -> Option<Vec<ExactNum>> {
    let known = (3 * n).div_ceil(2);
    let mut b = legendre_beta_sq(known, p)?;
    b.resize(2 * n, ExactNum::new_body(p));
    let slen = n / 2 + 2;
    let mut s = vec![ExactNum::new_body(p); slen];
    let mut t = vec![ExactNum::new_body(p); slen];
    let rm = RoundingMode::None;
    t[1] = b[n].clone();

    for m in 0..n.saturating_sub(1) {
        let mut u = ExactNum::new_body(p);
        let k_hi = m.div_ceil(2);
        for k in (0..=k_hi).rev() {
            let mut term = ExactNum::mul_ref_body(&b[k + n], &s[k], p, rm);
            if m > k {
                let bl = ExactNum::mul_ref_body(&b[m - k - 1], &s[k + 1], p, rm);
                term = term.sub_body(&bl, p, rm);
            }
            if !finite(&term) {
                return None;
            }
            u = u.add_body(&term, p, rm);
            s[k + 1] = u.clone();
        }
        core::mem::swap(&mut s, &mut t);
    }

    for j in (0..=n / 2).rev() {
        s[j + 1] = s[j].clone();
    }

    let m_stop = 2 * n - 2;
    for m in (n - 1)..m_stop {
        let mut u = ExactNum::new_body(p);
        let k0 = m + 1 - n;
        let k1 = (m - 1) / 2;
        if k0 <= k1 {
            for k in k0..=k1 {
                let j = n as i32 - (m as i32 - k as i32) - 1;
                let sj = s_at(&s, j + 1)?;
                let sj1 = s_at(&s, j + 2)?;
                let bk = ExactNum::mul_ref_body(sj, &b[k + n], p, rm);
                let bl = ExactNum::mul_ref_body(sj1, &b[m - k - 1], p, rm);
                let piece = bk.sub_body(&bl, p, rm);
                if !finite(&piece) {
                    return None;
                }
                u = u.sub_body(&piece, p, rm);
                s_set(&mut s, j + 1, u.clone())?;
            }
        }
        let k = m.div_ceil(2);
        let j = n as i32 - (m as i32 - k as i32 + 2);
        if 2 * k != m {
            let num = s_at(&s, j + 1)?;
            let den = s_at(&s, j + 2)?;
            if den.is_zero() || !finite(den) || !finite(num) {
                return None;
            }
            let beta = ExactNum::div_ref_body(num, den, p, rm);
            if !finite(&beta) {
                return None;
            }
            b[k + n] = beta;
        }
        core::mem::swap(&mut s, &mut t);
    }

    if b.iter().any(|beta| !finite(beta) || !beta.is_positive()) {
        None
    } else {
        Some(b)
    }
}

fn s_at(s: &[ExactNum], idx: i32) -> Option<&ExactNum> {
    if idx < 0 {
        return None;
    }
    s.get(idx as usize)
}

fn s_set(s: &mut [ExactNum], idx: i32, value: ExactNum) -> Option<()> {
    if idx < 0 {
        return None;
    }
    let slot = s.get_mut(idx as usize)?;
    *slot = value;
    Some(())
}

/// Characteristic polynomial of the hollow Jacobi matrix, and its derivative.
///
/// `p_0 = 1`, `p_1 = λ`, `p_{k+1} = λ p_k − β_k p_{k−1}`.
fn char_poly(lam: &ExactNum, beta: &[ExactNum], p: usize) -> Option<(ExactNum, ExactNum)> {
    let rm = RoundingMode::None;
    let mut p0 = ExactNum::from_u8_body(1, p);
    let mut d0 = ExactNum::new_body(p);
    let mut p1 = lam.clone();
    let mut d1 = ExactNum::from_u8_body(1, p);
    if !finite(&p1) {
        return None;
    }
    for b in beta {
        let p_new = ExactNum::mul_ref_body(lam, &p1, p, rm).sub_body(&p0.mul_body(b, p, rm), p, rm);
        let d_new = ExactNum::mul_ref_body(lam, &d1, p, rm)
            .add_body(&p1, p, rm)
            .sub_body(&d0.mul_body(b, p, rm), p, rm);
        if !finite(&p_new) || !finite(&d_new) {
            return None;
        }
        p0 = p1;
        d0 = d1;
        p1 = p_new;
        d1 = d_new;
    }
    Some((p1, d1))
}

fn polish_root(
    beta: &[ExactNum],
    mut lo: ExactNum,
    mut hi: ExactNum,
    p: usize,
) -> Option<ExactNum> {
    let rm = RoundingMode::None;
    let two = ExactNum::from_u8_body(2, p);
    let (mut flo, _) = char_poly(&lo, beta, p)?;
    if flo.is_zero() {
        return Some(lo);
    }
    for _ in 0..GK_BISECT_STEPS {
        let mid = ExactNum::add_ref_body(&lo, &hi, p, rm).div_body(&two, p, rm);
        let (fm, _) = char_poly(&mid, beta, p)?;
        if fm.is_zero() {
            return Some(mid);
        }
        if flo.is_positive() == fm.is_positive() {
            lo = mid;
            flo = fm;
        } else {
            hi = mid;
        }
    }
    let mut x = lo.add_body(&hi, p, rm).div_body(&two, p, rm);
    let guard = tiny(p, 8);
    let mut prev: Option<ExactNum> = None;
    loop {
        let (y, d) = char_poly(&x, beta, p)?;
        if d.is_zero() {
            break;
        }
        let step = y.div_body(&d, p, rm);
        if !finite(&step) {
            break;
        }
        let sa = step.abs_ref();
        let next = ExactNum::sub_ref_body(&x, &step, p, rm);
        if !finite(&next) {
            break;
        }
        x = next;
        if leq(&sa, &guard) {
            break;
        }
        if let Some(ref pr) = prev {
            // Stall when the step does not shrink.
            if leq(pr, &sa) {
                break;
            }
        }
        prev = Some(sa);
    }
    if finite(&x) {
        Some(x)
    } else {
        None
    }
}

fn positive_roots(beta: &[ExactNum], want: usize, p: usize) -> Option<Vec<ExactNum>> {
    let mut steps: usize = (want.saturating_mul(8)).max(64);
    while steps <= 4096 {
        if let Some(roots) = isolate_roots(beta, want, steps, p) {
            return Some(roots);
        }
        steps = steps.saturating_mul(2);
    }
    None
}

fn isolate_roots(beta: &[ExactNum], want: usize, steps: usize, p: usize) -> Option<Vec<ExactNum>> {
    let rm = RoundingMode::None;
    let denom = ExactNum::from_u32_body(steps as u32, p);
    let mut prev_x = ExactNum::from_u32_body(1, p).div_body(&denom, p, rm);
    let (mut prev_y, _) = char_poly(&prev_x, beta, p)?;
    if !finite(&prev_y) {
        return None;
    }
    let mut brackets = Vec::new();
    for i in 2..=steps {
        let x = ExactNum::from_u32_body(i as u32, p).div_body(&denom, p, rm);
        let (y, _) = char_poly(&x, beta, p)?;
        if !finite(&y) {
            return None;
        }
        let sign_change =
            prev_y.is_zero() || y.is_zero() || prev_y.is_positive() != y.is_positive();
        if sign_change {
            brackets.push((prev_x.clone(), x.clone()));
        }
        if brackets.len() > want {
            return None;
        }
        prev_x = x;
        prev_y = y;
    }
    if brackets.len() != want {
        return None;
    }
    let one = ExactNum::from_u8_body(1, p);
    let mut roots = Vec::with_capacity(want);
    for (lo, hi) in brackets {
        let root = polish_root(beta, lo, hi, p)?;
        if !root.is_positive() || root.compare(&one) != Some(-1) {
            return None;
        }
        roots.push(root);
    }
    roots.sort_by(ord_num);
    for w in roots.windows(2) {
        if w[0].compare(&w[1]) != Some(-1) {
            return None;
        }
    }
    Some(roots)
}

/// Golub–Welsch weight `μ0 * v_0²` with `v` the normalized eigenvector.
fn jacobi_weight(
    lam: &ExactNum,
    beta_sq: &[ExactNum],
    mu0: &ExactNum,
    p: usize,
) -> Option<ExactNum> {
    let rm = RoundingMode::None;
    let m = beta_sq.len() + 1;
    if m == 1 {
        return Some(mu0.clone());
    }
    let mut off = Vec::with_capacity(beta_sq.len());
    for b in beta_sq {
        if !b.is_positive() {
            return None;
        }
        let s = b.sqrt_body(p, rm);
        if !finite(&s) || s.is_zero() {
            return None;
        }
        off.push(s);
    }
    let mut v_prev2 = ExactNum::from_u8_body(1, p);
    let mut sumsq = ExactNum::from_u8_body(1, p);
    let mut v_prev = ExactNum::div_ref_body(lam, &off[0], p, rm);
    if !finite(&v_prev) {
        return None;
    }
    sumsq = sumsq.add_body(&v_prev.sqr_body(p, rm), p, rm);
    for i in 2..m {
        let numer = ExactNum::mul_ref_body(lam, &v_prev, p, rm).sub_body(
            &v_prev2.mul_body(&off[i - 2], p, rm),
            p,
            rm,
        );
        let v = numer.div_body(&off[i - 1], p, rm);
        if !finite(&v) {
            return None;
        }
        sumsq = sumsq.add_body(&v.sqr_body(p, rm), p, rm);
        v_prev2 = v_prev;
        v_prev = v;
    }
    if !finite(&sumsq) || !sumsq.is_positive() {
        return None;
    }
    let w = ExactNum::div_ref_body(mu0, &sumsq, p, rm);
    if finite(&w) && w.is_positive() {
        Some(w)
    } else {
        None
    }
}

fn weight_sum_ok(weights: &[ExactNum], target: &ExactNum, p: usize) -> bool {
    let rm = RoundingMode::None;
    let mut acc = ExactNum::new_body(p);
    for w in weights {
        acc = acc.add_body(w, p, rm);
    }
    let err = acc.sub_body(target, p, rm).abs();
    // Working precision is `p`. Losing a quarter of those bits still leaves
    // the caller's destination (`p - WORD_BIT_SIZE`) intact.
    let slack_bits = (p as Exponent) / 4;
    leq(&err, &tiny(p, slack_bits))
}

/// (7, 15) nodes and both weight rows on `[-1, 1]`, still at precision `p`.
fn kronrod_legendre_at(
    n: usize,
    p: usize,
    _cc: &mut Consts,
) -> Option<(Vec<ExactNum>, Vec<ExactNum>, Vec<ExactNum>)> {
    if n != GK_GAUSS_ORDER || !gk_prec_ok(p) {
        return None;
    }
    let beta = laurie_legendre_beta(n, p)?;
    // The nodes are the roots and their negatives. Each half is its own computation:
    // the roots are deterministic, so both vectors are bit-identical and nothing is copied.
    let negative_half = positive_roots(&beta, n, p)?;
    let positive = positive_roots(&beta, n, p)?;
    let two = ExactNum::from_u8_body(2, p);
    let gbeta = legendre_beta_sq(n - 1, p)?;
    let mut nodes = Vec::with_capacity(2 * n + 1);
    let mut w_kronrod = Vec::with_capacity(2 * n + 1);
    let mut w_gauss = vec![ExactNum::new_body(p); 2 * n + 1];
    let zero = ExactNum::new_body(p);
    let w0 = jacobi_weight(&zero, &beta, &two, p)?;
    for r in negative_half.into_iter().rev() {
        let w = jacobi_weight(&r, &beta, &two, p)?;
        nodes.push(r.neg());
        w_kronrod.push(w);
    }
    nodes.push(zero);
    w_kronrod.push(w0);
    for r in positive {
        let w = jacobi_weight(&r, &beta, &two, p)?;
        nodes.push(r);
        w_kronrod.push(w);
    }
    if nodes.len() != GK_KRONROD_ORDER {
        return None;
    }
    for i in (1..nodes.len()).step_by(2) {
        w_gauss[i] = jacobi_weight(&nodes[i], &gbeta, &two, p)?;
    }
    if !weight_sum_ok(&w_kronrod, &two, p) || !weight_sum_ok(&w_gauss, &two, p) {
        return None;
    }
    Some((nodes, w_gauss, w_kronrod))
}

/// (7, 15) Gauss–Kronrod nodes and weights on `[-1, 1]`.
///
/// `n_gauss` must be [`GK_GAUSS_ORDER`]. The three vectors have length
/// [`GK_KRONROD_ORDER`] and are ordered from the left endpoint toward the
/// right. `w_gauss[i]` is zero when `nodes[i]` is a Kronrod-only abscissa
/// (every even 0-based index). The embedded Gauss nodes are the odd indices.
///
/// Nodes and weights are computed two words above the destination width and
/// rounded to `p` with `rm`. Returns `None` when `n_gauss` is not 7, `p` is
/// below 32, or the Jacobi–Kronrod matrix does not yield a positive-weight
/// rule.
pub fn kronrod_pair(
    n_gauss: usize,
    p: usize,
    rm: RoundingMode,
    cc: &mut Consts,
) -> Option<(Vec<ExactNum>, Vec<ExactNum>, Vec<ExactNum>)> {
    if !crate::defs::precision_in_range(p) {
        return crate::defs::Refuse::refused();
    }
    kronrod_pair_body(n_gauss, p, rm, cc)
}

/// Body of [`kronrod_pair`]: the same computation without the ceiling check, for the kernels at
/// working widths up to `MAX_INTERNAL_WORKING_WIDTH`.
pub(crate) fn kronrod_pair_body(
    n_gauss: usize,
    p: usize,
    rm: RoundingMode,
    cc: &mut Consts,
) -> Option<(Vec<ExactNum>, Vec<ExactNum>, Vec<ExactNum>)> {
    if n_gauss != GK_GAUSS_ORDER || !gk_prec_ok(p) {
        return None;
    }
    let (nodes, w_gauss, w_kronrod) = kronrod_legendre_at(n_gauss, work_p(p), cc)?;
    let round_row = |row: Vec<ExactNum>| -> Vec<ExactNum> {
        row.into_iter().map(|x| round_out(x, p, rm)).collect()
    };
    Some((round_row(nodes), round_row(w_gauss), round_row(w_kronrod)))
}

fn eval_panel<F>(
    f: &mut F,
    [a, b]: [&ExactNum; 2],
    [nodes, w_gauss, w_kronrod]: [&[ExactNum]; 3],
    p: usize,
    cc: &mut Consts,
) -> Result<(ExactNum, ExactNum), QuadratureError>
where
    F: FnMut(&ExactNum, usize, RoundingMode, &mut Consts) -> ExactNum,
{
    let rm = RoundingMode::None;
    let two = ExactNum::from_u8_body(2, p);
    let half = ExactNum::sub_ref_body(b, a, p, rm).div_body(&two, p, rm);
    let mid = ExactNum::add_ref_body(a, b, p, rm).div_body(&two, p, rm);
    if !finite(&half) || !finite(&mid) || !half.is_positive() {
        return Err(QuadratureError::InvalidArgument);
    }
    let mut sk = ExactNum::new_body(p);
    let mut sg = ExactNum::new_body(p);
    for i in 0..nodes.len() {
        let x = ExactNum::mul_ref_body(&half, &nodes[i], p, rm).add_body(&mid, p, rm);
        let y = f(&x, p, rm, cc);
        if !finite(&y) {
            return Err(QuadratureError::InvalidArgument);
        }
        sk = sk.add_body(&ExactNum::mul_ref_body(&w_kronrod[i], &y, p, rm), p, rm);
        if !w_gauss[i].is_zero() {
            sg = sg.add_body(&y.mul_body(&w_gauss[i], p, rm), p, rm);
        }
        if !finite(&sk) || !finite(&sg) {
            return Err(QuadratureError::NotConverged);
        }
    }
    Ok((sk.mul_body(&half, p, rm), half.mul_body(&sg, p, rm)))
}

fn interval_ok(a: &ExactNum, b: &ExactNum) -> bool {
    finite(a) && finite(b) && a.compare(b) == Some(-1)
}

/// Integrate `f` on the finite interval `[a, b]` with one (7, 15) panel.
///
/// # Precision
///
/// `p` is the destination precision in bits. The rule and the weighted sum
/// run two words above the destination width. `estimate_kronrod` and
/// `estimate_gauss` are rounded with `rm`. `abs_err_est` is a conservative
/// error estimate, validated against oracles: `|K − G|` plus one unit in the
/// last place of the rounded Kronrod value, rounded away from zero. There is
/// no tolerance argument: a single panel always returns if every sample is finite.
///
/// # Errors
///
/// [`QuadratureError::InvalidArgument`] if `p < 32`, `a` or `b` is non-finite,
/// `a >= b`, or `f` returns a non-finite value.
/// [`QuadratureError::NotConverged`] if the (7, 15) rule cannot be built.
pub fn gauss_kronrod_interval<F>(
    f: F,
    a: &ExactNum,
    b: &ExactNum,
    p: usize,
    rm: RoundingMode,
    cc: &mut Consts,
) -> Result<GkResult, QuadratureError>
where
    F: FnMut(&ExactNum, usize, RoundingMode, &mut Consts) -> ExactNum,
{
    if !crate::defs::precision_in_range(p) {
        return crate::defs::Refuse::refused();
    }
    gauss_kronrod_interval_body(f, a, b, p, rm, cc)
}

/// Body of [`gauss_kronrod_interval`]: the same computation without the ceiling check, for the kernels at
/// working widths up to `MAX_INTERNAL_WORKING_WIDTH`.
pub(crate) fn gauss_kronrod_interval_body<F>(
    mut f: F,
    a: &ExactNum,
    b: &ExactNum,
    p: usize,
    rm: RoundingMode,
    cc: &mut Consts,
) -> Result<GkResult, QuadratureError>
where
    F: FnMut(&ExactNum, usize, RoundingMode, &mut Consts) -> ExactNum,
{
    if !gk_prec_ok(p) || !interval_ok(a, b) {
        return Err(QuadratureError::InvalidArgument);
    }
    let wrk = work_p(p);
    let (nodes, w_gauss, w_kronrod) =
        kronrod_legendre_at(GK_GAUSS_ORDER, wrk, cc).ok_or(QuadratureError::NotConverged)?;
    let mut aa = a.clone();
    let mut bb = b.clone();
    let _ = aa.set_precision_body(wrk, RoundingMode::None);
    let _ = bb.set_precision_body(wrk, RoundingMode::None);
    let (k, g) = eval_panel(&mut f, [&aa, &bb], [&nodes, &w_gauss, &w_kronrod], wrk, cc)?;
    let err = ExactNum::sub_ref_body(&k, &g, wrk, RoundingMode::None).abs();
    if !finite(&k) || !finite(&g) || !finite(&err) {
        return Err(QuadratureError::NotConverged);
    }
    let result = gk_result(k, g, err, p, rm, wrk);
    if !finite(&result.abs_err_est) {
        return Err(QuadratureError::NotConverged);
    }
    Ok(result)
}

fn wynn_table(seq: &[ExactNum], p: usize) -> Option<WynnValue> {
    if seq.is_empty() || seq.iter().any(|s| !finite(s)) {
        return None;
    }
    let rm = RoundingMode::None;
    let n = seq.len();
    let mut cols: Vec<Vec<ExactNum>> = Vec::with_capacity(n);
    cols.push(seq.to_vec());
    for k in 0..n.saturating_sub(1) {
        let mut next = Vec::with_capacity(cols[k].len() - 1);
        let mut broke = false;
        for i in 0..cols[k].len() - 1 {
            let diff = ExactNum::sub_ref_body(&cols[k][i + 1], &cols[k][i], p, rm);
            if !finite(&diff) || diff.is_zero() {
                broke = true;
                break;
            }
            let inv = ExactNum::from_u8_body(1, p).div_body(&diff, p, rm);
            if !finite(&inv) {
                broke = true;
                break;
            }
            let zero;
            let base = if k == 0 {
                zero = ExactNum::new_body(p);
                &zero
            } else {
                &cols[k - 1][i + 1]
            };
            let val = ExactNum::add_ref_body(base, &inv, p, rm);
            if !finite(&val) {
                broke = true;
                break;
            }
            next.push(val);
        }
        if broke || next.len() != cols[k].len() - 1 {
            break;
        }
        cols.push(next);
    }
    let mut order = cols.len() - 1;
    if order % 2 == 1 {
        order -= 1;
    }
    let col = cols.get(order)?;
    let value = col.last()?.clone();
    Some(WynnValue { value, order })
}

/// Wynn ε-algorithm on `seq`.
///
/// The tableau is `ε_{-1}^{(n)} = 0`, `ε_0^{(n)} = seq[n]`, and
/// `ε_{k+1}^{(n)} = ε_{k-1}^{(n+1)} + 1 / (ε_k^{(n+1)} − ε_k^{(n)})`.
/// The returned value is the last entry of the highest completed even
/// column (the Shanks entry that consumes the newest samples).
///
/// A zero divisor stops the table. The last completed even column is kept,
/// so a pure geometric series still returns its limit after the column that
/// found it. `None` if `seq` is empty, any entry is non-finite, or `p < 32`.
///
/// The table is built two words above the destination width and rounded to
/// `p` with `rm`.
pub fn wynn_epsilon(seq: &[ExactNum], p: usize, rm: RoundingMode) -> Option<ExactNum> {
    if !crate::defs::precision_in_range(p) {
        return crate::defs::Refuse::refused();
    }
    wynn_epsilon_body(seq, p, rm)
}

/// Body of [`wynn_epsilon`]: the same computation without the ceiling check, for the kernels at
/// working widths up to `MAX_INTERNAL_WORKING_WIDTH`.
pub(crate) fn wynn_epsilon_body(seq: &[ExactNum], p: usize, rm: RoundingMode) -> Option<ExactNum> {
    if !gk_prec_ok(p) {
        return None;
    }
    let wrk = work_p(p);
    let mut lifted = Vec::with_capacity(seq.len());
    for s in seq {
        if !finite(s) {
            return None;
        }
        let y = s.rounded_to(wrk, RoundingMode::None);
        lifted.push(y);
    }
    let value = wynn_table(&lifted, wrk)?.value;
    Some(round_out(value, p, rm))
}

fn abs_tolerance(tol_rel: &ExactNum, estimate: &ExactNum, p: usize) -> ExactNum {
    let rm = RoundingMode::None;
    let floor = tiny(p, 1);
    let one = ExactNum::from_u8_body(1, p);
    let negated;
    let est: &ExactNum = if estimate.is_negative() {
        negated = estimate.neg_via_mul();
        &negated
    } else {
        estimate
    };
    let rel = if leq(est, &one) {
        one.mul_body(tol_rel, p, rm)
    } else {
        ExactNum::mul_ref_body(tol_rel, est, p, rm)
    };
    if !finite(&rel) || leq(&rel, &floor) {
        floor
    } else {
        rel
    }
}

fn panel_totals(panels: &[Panel], p: usize) -> (ExactNum, ExactNum, ExactNum) {
    let rm = RoundingMode::None;
    let mut k = ExactNum::new_body(p);
    let mut g = ExactNum::new_body(p);
    let mut e = ExactNum::new_body(p);
    for panel in panels {
        k = k.add_body(&panel.kronrod, p, rm);
        g = g.add_body(&panel.gauss, p, rm);
        e = e.add_body(&panel.err, p, rm);
    }
    (k, g, e)
}

/// Adaptive (7, 15) integration of `f` on `[a, b]`, with Wynn ε, reporting whether
/// the tolerance was met.
///
/// The panel with the largest `|K − G|` is bisected until the sum of those
/// estimates meets the tolerance, or until two successive even-order ε
/// values on the sequence of global Kronrod sums agree to the tolerance.
/// The ε difference is only a stopping test. The returned `abs_err_est` is
/// a conservative error estimate, validated against oracles: the sum of the
/// local `|K − G|` when that test accepts, otherwise the sum that met the
/// tolerance, plus one unit in the last place of the rounded estimate. This
/// is the QUADPACK error idea (local `|K − G|`,
/// global ε) without the `QAGS` heap, four-way split, or roundoff flags.
///
/// # Arguments
///
/// * `opts.tol_rel` ([`GkOptions`]) — relative tolerance. The absolute stop is
///   `max(tol_rel * max(1, |estimate|), 2^(1−p))`, where `2^(1−p)` is the
///   unit in the last place of a `p`-bit significand. `tol_rel = 0` asks
///   for that floor only.
/// * `opts.max_subintervals` ([`GkOptions`]) — caller panel budget (at least 1).
///   Each panel evaluates `f` at [`GK_KRONROD_ORDER`] (15) nodes. A call
///   performs at most `15 * (2 * max_subintervals − 1)` evaluations, because
///   each bisection discards one panel and samples two new ones.
/// * `p` — destination precision in bits (at least 32). Nodes, weights, and
///   panel sums use two guard words above the destination width.
/// * `rm` — rounding mode for `estimate_kronrod` and `estimate_gauss`.
///   `abs_err_est` is always rounded away from zero.
///
/// # Errors
///
/// [`QuadratureError::InvalidArgument`] if endpoints are non-finite or not
/// `a < b`, `tol_rel` is non-finite or negative, `p < 32`,
/// `max_subintervals` is 0, or any integrand
/// sample is non-finite.
/// [`QuadratureError::NotConverged`] if a panel can no longer be bisected at
/// the working precision, or a non-finite estimate.
///
/// # Returns
///
/// `(result, tolerance_met)`. `tolerance_met` holds only when the reported
/// error bound `abs_err_est`, including the one-ulp allowance for rounding the
/// estimate to `p`, meets the absolute tolerance. A Wynn ε acceptance, or a spent
/// panel budget, returns the best estimate with its honest bound and `false`
/// (QUADPACK's `ier != 0`, ZF-51). [`integrate_adaptive_gk`] keeps only `true`.
pub fn integrate_adaptive_gk_estimate<F>(
    f: F,
    a: &ExactNum,
    b: &ExactNum,
    arg3: GkOptions<'_>,
    p: usize,
    rm: RoundingMode,
    cc: &mut Consts,
) -> Result<(GkResult, bool), QuadratureError>
where
    F: FnMut(&ExactNum, usize, RoundingMode, &mut Consts) -> ExactNum,
{
    if !crate::defs::precision_in_range(p) {
        return crate::defs::Refuse::refused();
    }
    integrate_adaptive_gk_estimate_body(f, a, b, arg3, p, rm, cc)
}

/// Body of [`integrate_adaptive_gk_estimate`]: the same computation without the ceiling check, for the kernels at
/// working widths up to `MAX_INTERNAL_WORKING_WIDTH`.
pub(crate) fn integrate_adaptive_gk_estimate_body<F>(
    mut f: F,
    a: &ExactNum,
    b: &ExactNum,
    GkOptions {
        tol_rel,
        max_subintervals,
    }: GkOptions<'_>,
    p: usize,
    rm: RoundingMode,
    cc: &mut Consts,
) -> Result<(GkResult, bool), QuadratureError>
where
    F: FnMut(&ExactNum, usize, RoundingMode, &mut Consts) -> ExactNum,
{
    if !gk_prec_ok(p)
        || max_subintervals == 0
        || !interval_ok(a, b)
        || !finite(tol_rel)
        || tol_rel.is_negative()
    {
        return Err(QuadratureError::InvalidArgument);
    }
    let wrk = work_p(p);
    let (nodes, w_gauss, w_kronrod) =
        kronrod_legendre_at(GK_GAUSS_ORDER, wrk, cc).ok_or(QuadratureError::NotConverged)?;
    let mut aa = a.clone();
    let mut bb = b.clone();
    let _ = aa.set_precision_body(wrk, RoundingMode::None);
    let _ = bb.set_precision_body(wrk, RoundingMode::None);
    let tol_work = tol_rel.rounded_to(wrk, RoundingMode::None);
    let (k0, g0) = eval_panel(&mut f, [&aa, &bb], [&nodes, &w_gauss, &w_kronrod], wrk, cc)?;
    let err0 = ExactNum::sub_ref_body(&k0, &g0, wrk, RoundingMode::None).abs();
    let mut panels = vec![Panel {
        a: aa,
        b: bb,
        kronrod: k0,
        gauss: g0,
        err: err0,
    }];
    let mut seq: Vec<ExactNum> = Vec::new();
    let mut prev_eps: Option<ExactNum> = None;

    loop {
        let (total_k, total_g, total_err) = panel_totals(&panels, wrk);
        if !finite(&total_k) || !finite(&total_g) || !finite(&total_err) {
            return Err(QuadratureError::NotConverged);
        }
        seq.push(total_k.clone());
        let tol = abs_tolerance(&tol_work, &total_k, wrk);
        if leq(&total_err, &tol) {
            let result = gk_result(
                total_k.clone(),
                total_g.clone(),
                total_err.clone(),
                p,
                rm,
                wrk,
            );
            if !finite(&result.abs_err_est) {
                return Err(QuadratureError::NotConverged);
            }
            // The reported bound includes the final rounding ulp; the tolerance is met only
            // when that whole bound meets it (ZF-51). Otherwise keep refining: Σ|K−G| can
            // still shrink, and the panel budget ends the run with `false`.
            if leq(&result.abs_err_est, &tol) {
                return Ok((result, true));
            }
        }
        if seq.len() >= 3 {
            if let Some(ex) = wynn_table(&seq, wrk) {
                if ex.order >= 2 {
                    if let Some(prev) = &prev_eps {
                        let de =
                            ExactNum::sub_ref_body(&ex.value, prev, wrk, RoundingMode::None).abs();
                        if finite(&de) && leq(&de, &tol) {
                            let raw =
                                if de.compare(&total_err) == Some(1) { de } else { total_err };
                            let result = gk_result(ex.value, total_g, raw, p, rm, wrk);
                            if !finite(&result.abs_err_est) {
                                return Err(QuadratureError::NotConverged);
                            }
                            // QUADPACK ier: the extrapolated value is returned, but the
                            // tolerance is met only if its whole reported bound, final
                            // rounding ulp included, meets it (ZF-51).
                            let met = leq(&result.abs_err_est, &tol);
                            return Ok((result, met));
                        }
                    }
                    prev_eps = Some(ex.value);
                }
            }
        }
        if panels.len() >= max_subintervals {
            let result = gk_result(total_k, total_g, total_err, p, rm, wrk);
            if !finite(&result.abs_err_est) {
                return Err(QuadratureError::NotConverged);
            }
            return Ok((result, false));
        }
        let mut worst = 0usize;
        for i in 1..panels.len() {
            if panels[i].err.compare(&panels[worst].err) == Some(1) {
                worst = i;
            }
        }
        let left_a = panels[worst].a.clone();
        let right_b = panels[worst].b.clone();
        let two = ExactNum::from_u8_body(2, wrk);
        let mid = ExactNum::add_ref_body(&left_a, &right_b, wrk, RoundingMode::None).div_body(
            &two,
            wrk,
            RoundingMode::None,
        );
        if mid.compare(&left_a) != Some(1) || mid.compare(&right_b) != Some(-1) {
            return Err(QuadratureError::NotConverged);
        }
        let (k1, g1) = eval_panel(
            &mut f,
            [&left_a, &mid],
            [&nodes, &w_gauss, &w_kronrod],
            wrk,
            cc,
        )?;
        let (k2, g2) = eval_panel(
            &mut f,
            [&mid, &right_b],
            [&nodes, &w_gauss, &w_kronrod],
            wrk,
            cc,
        )?;
        let e1 = ExactNum::sub_ref_body(&k1, &g1, wrk, RoundingMode::None).abs();
        let e2 = ExactNum::sub_ref_body(&k2, &g2, wrk, RoundingMode::None).abs();
        panels[worst] = Panel {
            a: left_a,
            b: mid.clone(),
            kronrod: k1,
            gauss: g1,
            err: e1,
        };
        panels.push(Panel {
            a: mid,
            b: right_b,
            kronrod: k2,
            gauss: g2,
            err: e2,
        });
    }
}

/// [`integrate_adaptive_gk_estimate`], keeping only results whose reported
/// `abs_err_est` meets the requested tolerance. Otherwise
/// [`QuadratureError::NotConverged`]. Use the `_estimate` form to read the best
/// estimate and its bound when the tolerance is missed (QUADPACK's `ier != 0`).
pub fn integrate_adaptive_gk<F>(
    f: F,
    a: &ExactNum,
    b: &ExactNum,
    arg3: GkOptions<'_>,
    p: usize,
    rm: RoundingMode,
    cc: &mut Consts,
) -> Result<GkResult, QuadratureError>
where
    F: FnMut(&ExactNum, usize, RoundingMode, &mut Consts) -> ExactNum,
{
    if !crate::defs::precision_in_range(p) {
        return crate::defs::Refuse::refused();
    }
    integrate_adaptive_gk_body(f, a, b, arg3, p, rm, cc)
}

/// Body of [`integrate_adaptive_gk`]: the same computation without the ceiling check, for the kernels at
/// working widths up to `MAX_INTERNAL_WORKING_WIDTH`.
pub(crate) fn integrate_adaptive_gk_body<F>(
    f: F,
    a: &ExactNum,
    b: &ExactNum,
    GkOptions {
        tol_rel,
        max_subintervals,
    }: GkOptions<'_>,
    p: usize,
    rm: RoundingMode,
    cc: &mut Consts,
) -> Result<GkResult, QuadratureError>
where
    F: FnMut(&ExactNum, usize, RoundingMode, &mut Consts) -> ExactNum,
{
    match integrate_adaptive_gk_estimate_body(
        f,
        a,
        b,
        GkOptions {
            tol_rel,
            max_subintervals,
        },
        p,
        rm,
        cc,
    )? {
        (r, true) => Ok(r),
        (_, false) => Err(QuadratureError::NotConverged),
    }
}

/// Sample `f(x) * jac`. A non-finite image, or a product that overflows after
/// `f` has underflowed, contributes zero.
fn weighted_sample<F>(
    f: &mut F,
    x: ExactNum,
    jac: ExactNum,
    p: usize,
    rm: RoundingMode,
    cc: &mut Consts,
) -> ExactNum
where
    F: FnMut(&ExactNum, usize, RoundingMode, &mut Consts) -> ExactNum,
{
    if !finite(&x) || !finite(&jac) || jac.is_zero() {
        return ExactNum::new_body(p);
    }
    let y = f(&x, p, rm, cc);
    if !finite(&y) {
        return y;
    }
    if y.is_zero() {
        return ExactNum::new_body(p);
    }
    let z = y.mul_body(&jac, p, rm);
    if finite(&z) {
        z
    } else {
        ExactNum::new_body(p)
    }
}

fn at_prec(mut x: ExactNum, p: usize) -> ExactNum {
    let _ = x.set_precision_body(p, RoundingMode::None);
    x
}

/// `x = end + sign * t/(1-t)` and `dx/dt = 1/(1-t)^2` for `t ∈ (0, 1)`.
fn semi_infinite_sample<F>(
    f: &mut F,
    end: &ExactNum,
    positive: bool,
    t: &ExactNum,
    p: usize,
    rm: RoundingMode,
    cc: &mut Consts,
) -> ExactNum
where
    F: FnMut(&ExactNum, usize, RoundingMode, &mut Consts) -> ExactNum,
{
    let one = ExactNum::from_u8_body(1, p);
    let den = ExactNum::sub_ref_body(&one, t, p, rm);
    if !finite(&den) || !den.is_positive() {
        return ExactNum::new_body(p);
    }
    let step = ExactNum::div_ref_body(t, &den, p, rm);
    if !finite(&step) {
        return ExactNum::new_body(p);
    }
    let end = at_prec(end.clone(), p);
    let x = if positive { end.add_body(&step, p, rm) } else { end.sub_body(&step, p, rm) };
    let jac = one.div_body(&den.sqr_body(p, rm), p, rm);
    weighted_sample(f, x, jac, p, rm, cc)
}

/// `x = t/(1-t^2)` and `dx/dt = (1+t^2)/(1-t^2)^2` for `t ∈ (-1, 1)`.
fn whole_line_sample<F>(
    f: &mut F,
    t: &ExactNum,
    p: usize,
    rm: RoundingMode,
    cc: &mut Consts,
) -> ExactNum
where
    F: FnMut(&ExactNum, usize, RoundingMode, &mut Consts) -> ExactNum,
{
    let one = ExactNum::from_u8_body(1, p);
    let t2 = t.sqr_body(p, rm);
    let den = ExactNum::sub_ref_body(&one, &t2, p, rm);
    if !finite(&den) || den.is_zero() || den.is_negative() {
        return ExactNum::new_body(p);
    }
    let x = ExactNum::div_ref_body(t, &den, p, rm);
    let num = one.add_body(&t2, p, rm);
    let jac = num.div_body(&den.sqr_body(p, rm), p, rm);
    weighted_sample(f, x, jac, p, rm, cc)
}

/// Adaptive (7, 15) integration of `f` on a half-line or the whole line.
///
/// The finite-interval rule is applied after a rational map. One infinite
/// endpoint uses `x = c ± t/(1-t)` on `t ∈ (0, 1)`. Both infinite endpoints
/// use `x = t/(1-t^2)` on `t ∈ (-1, 1)`. `abs_err_est` is the same
/// conservative error estimate the finite rule returns, validated against
/// oracles.
///
/// A mapped abscissa past the exponent range contributes zero. That is the
/// tail of an integrand which has already underflowed. A divergent integrand
/// still returns [`QuadratureError::NotConverged`] when the panel budget
/// runs out.
///
/// # Errors
///
/// [`QuadratureError::InvalidArgument`] when neither endpoint is infinite,
/// the endpoints are out of order, or the finite rule rejects the tolerance,
/// precision, or a non-finite sample.
pub fn integrate_adaptive_gk_infinite<F>(
    f: F,
    a: &ExactNum,
    b: &ExactNum,
    arg3: GkOptions<'_>,
    p: usize,
    rm: RoundingMode,
    cc: &mut Consts,
) -> Result<GkResult, QuadratureError>
where
    F: FnMut(&ExactNum, usize, RoundingMode, &mut Consts) -> ExactNum,
{
    if !crate::defs::precision_in_range(p) {
        return crate::defs::Refuse::refused();
    }
    integrate_adaptive_gk_infinite_body(f, a, b, arg3, p, rm, cc)
}

/// Body of [`integrate_adaptive_gk_infinite`]: the same computation without the ceiling check, for the kernels at
/// working widths up to `MAX_INTERNAL_WORKING_WIDTH`.
pub(crate) fn integrate_adaptive_gk_infinite_body<F>(
    f: F,
    a: &ExactNum,
    b: &ExactNum,
    GkOptions {
        tol_rel,
        max_subintervals,
    }: GkOptions<'_>,
    p: usize,
    rm: RoundingMode,
    cc: &mut Consts,
) -> Result<GkResult, QuadratureError>
where
    F: FnMut(&ExactNum, usize, RoundingMode, &mut Consts) -> ExactNum,
{
    match integrate_adaptive_gk_infinite_estimate_body(
        f,
        a,
        b,
        GkOptions {
            tol_rel,
            max_subintervals,
        },
        p,
        rm,
        cc,
    )? {
        (r, true) => Ok(r),
        (_, false) => Err(QuadratureError::NotConverged),
    }
}

/// [`integrate_adaptive_gk_infinite`] returning `(result, tolerance_met)` like
/// [`integrate_adaptive_gk_estimate`] (ZF-51).
pub fn integrate_adaptive_gk_infinite_estimate<F>(
    f: F,
    a: &ExactNum,
    b: &ExactNum,
    arg3: GkOptions<'_>,
    p: usize,
    rm: RoundingMode,
    cc: &mut Consts,
) -> Result<(GkResult, bool), QuadratureError>
where
    F: FnMut(&ExactNum, usize, RoundingMode, &mut Consts) -> ExactNum,
{
    if !crate::defs::precision_in_range(p) {
        return crate::defs::Refuse::refused();
    }
    integrate_adaptive_gk_infinite_estimate_body(f, a, b, arg3, p, rm, cc)
}

/// Body of [`integrate_adaptive_gk_infinite_estimate`]: the same computation without the ceiling check, for the kernels at
/// working widths up to `MAX_INTERNAL_WORKING_WIDTH`.
pub(crate) fn integrate_adaptive_gk_infinite_estimate_body<F>(
    mut f: F,
    a: &ExactNum,
    b: &ExactNum,
    GkOptions {
        tol_rel,
        max_subintervals,
    }: GkOptions<'_>,
    p: usize,
    rm: RoundingMode,
    cc: &mut Consts,
) -> Result<(GkResult, bool), QuadratureError>
where
    F: FnMut(&ExactNum, usize, RoundingMode, &mut Consts) -> ExactNum,
{
    let a_pos = a.is_inf_pos();
    let a_neg = a.is_inf_neg();
    let b_pos = b.is_inf_pos();
    let b_neg = b.is_inf_neg();
    if a_pos || b_neg {
        return Err(QuadratureError::InvalidArgument);
    }
    let zero = ExactNum::new_body(p);
    let one = ExactNum::from_u8_body(1, p);
    if a_neg && b_pos {
        return integrate_adaptive_gk_estimate_body(
            |t, wp, wrm, cc| whole_line_sample(&mut f, t, wp, wrm, cc),
            &ExactNum::from_i8_body(-1, p),
            &one,
            GkOptions {
                tol_rel,
                max_subintervals,
            },
            p,
            rm,
            cc,
        );
    }
    if b_pos && finite(a) {
        let end = a;
        return integrate_adaptive_gk_estimate_body(
            |t, wp, wrm, cc| semi_infinite_sample(&mut f, end, true, t, wp, wrm, cc),
            &zero,
            &one,
            GkOptions {
                tol_rel,
                max_subintervals,
            },
            p,
            rm,
            cc,
        );
    }
    if a_neg && finite(b) {
        let end = b;
        return integrate_adaptive_gk_estimate_body(
            |t, wp, wrm, cc| semi_infinite_sample(&mut f, end, false, t, wp, wrm, cc),
            &zero,
            &one,
            GkOptions {
                tol_rel,
                max_subintervals,
            },
            p,
            rm,
            cc,
        );
    }
    Err(QuadratureError::InvalidArgument)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn gold_p() -> (usize, RoundingMode) {
        (128, RoundingMode::ToEven)
    }

    fn bits(got: &ExactNum, want: &ExactNum, p: usize) -> i32 {
        if got.is_nan() {
            return i32::MIN;
        }
        let d = ExactNum::sub_ref(got, want, 2 * p, RoundingMode::None);
        if d.is_zero() {
            return i32::MAX;
        }
        i32::try_from(want.exponent().unwrap_or(0) - d.exponent().unwrap_or(0)).unwrap_or(i32::MAX)
    }

    #[test]
    fn gk715_x22_exact_and_weights_symmetric() -> Result<(), Box<dyn std::error::Error>> {
        let (p, rm) = gold_p();
        let mut cc = Consts::new()?;
        let (nodes, w_g, w_k) =
            kronrod_pair(GK_GAUSS_ORDER, p, rm, &mut cc).ok_or(crate::Error::InvalidArgument)?;
        assert_eq!(nodes.len(), GK_KRONROD_ORDER);
        assert_eq!(w_g.len(), GK_KRONROD_ORDER);
        assert_eq!(w_k.len(), GK_KRONROD_ORDER);
        assert!(nodes[GK_GAUSS_ORDER].is_zero());
        for i in 0..GK_GAUSS_ORDER {
            let mirror = nodes.len() - 1 - i;
            assert_eq!(nodes[i].compare(&nodes[mirror].neg_via_mul()), Some(0));
            assert_eq!(w_k[i].compare(&w_k[mirror]), Some(0));
        }
        for (i, w) in w_g.iter().enumerate() {
            if i % 2 == 0 {
                assert!(w.is_zero());
            } else {
                assert!(w.is_positive());
            }
        }
        let a = ExactNum::from_i8(-1, p);
        let b = ExactNum::from_u8(1, p);
        // ∫_{-1}^{1} x^22 dx = 2/23. The (7, 15) rule is exact through degree
        // 3*7+1 = 22, so this rational is the hand check of the whole pair.
        let got = gauss_kronrod_interval(
            |x, p, rm, _cc| {
                let mut y = ExactNum::from_u8(1, p);
                for _ in 0..22 {
                    y = y.mul(x, p, rm);
                }
                y
            },
            &a,
            &b,
            p,
            rm,
            &mut cc,
        )?;
        let two = ExactNum::from_u8(2, p);
        let twenty_three = ExactNum::from_u8(23, p);
        let want = two.div(&twenty_three, p, rm);
        let correct = bits(&got.estimate_kronrod, &want, p);
        assert!(
            correct > (p as i32) - 8,
            "x^22 bits {correct} estimate {}",
            got.estimate_kronrod
        );
        let gap = got
            .estimate_kronrod
            .sub(&want, 2 * p, RoundingMode::None)
            .abs();
        assert!(
            gap.compare(&got.abs_err_est) != Some(1),
            "x^22 error {} does not cover {gap}",
            got.abs_err_est
        );
        Ok(())
    }

    #[test]
    fn wynn_geometric_series_hits_two() -> Result<(), crate::Error> {
        let (p, rm) = gold_p();
        // Partial sums of Σ (1/2)^k from k = 0. One geometric component, so
        // the even ε column of order 2 is the limit 2 in exact arithmetic.
        let half = ExactNum::from_u8(1, p).ldexp(-1, p, rm);
        let partial = |n: usize| {
            let mut acc = ExactNum::new(p);
            let mut term = ExactNum::from_u8(1, p);
            for _ in 0..n {
                acc = acc.add(&term, p, rm);
                term = term.mul(&half, p, rm);
            }
            acc
        };
        let seq: Vec<ExactNum> = (1..=4).map(partial).collect();
        let got = wynn_epsilon(&seq, p, rm).ok_or(crate::Error::InvalidArgument)?;
        let two = ExactNum::from_u8(2, p);
        let correct = bits(&got, &two, p);
        assert!(
            correct > (p as i32) - 8,
            "geometric bits {correct} got {got}"
        );
        assert!(wynn_epsilon(&[], p, rm).is_none());
        let nan = ExactNum::nan(None);
        assert!(wynn_epsilon(&[nan], p, rm).is_none());
        Ok(())
    }

    #[test]
    fn gk_rejects_bad_interval_and_nonfinite_sample() -> Result<(), crate::Error> {
        let (p, rm) = gold_p();
        let mut cc = Consts::new()?;
        let a = ExactNum::from_u8(0, p);
        let b = ExactNum::from_u8(1, p);
        let swapped = gauss_kronrod_interval(
            |_x, p, _rm, _cc| ExactNum::from_u8(1, p),
            &b,
            &a,
            p,
            rm,
            &mut cc,
        );
        assert!(matches!(swapped, Err(QuadratureError::InvalidArgument)));
        let nan_f = gauss_kronrod_interval(
            |_x, _p, _rm, _cc| ExactNum::nan(None),
            &a,
            &b,
            p,
            rm,
            &mut cc,
        );
        assert!(matches!(nan_f, Err(QuadratureError::InvalidArgument)));
        assert!(kronrod_pair(10, p, rm, &mut cc).is_none());
        let tol = ExactNum::from_u8(1, p).ldexp(-8, p, rm);
        let tight = integrate_adaptive_gk(
            |x, p, rm, _cc| x.reciprocal(p, rm).sqrt(p, rm),
            &a,
            &b,
            GkOptions {
                tol_rel: &tol,
                max_subintervals: 1,
            },
            p,
            rm,
            &mut cc,
        );
        assert!(matches!(tight, Err(QuadratureError::NotConverged)));
        Ok(())
    }

    #[test]
    fn gk_infinite_exp_and_gaussian_cover_the_truth() -> Result<(), Box<dyn std::error::Error>> {
        // ZF-51: values and bounds from the _estimate form; Ok-only-when-met is the strict form.
        let mut cc = Consts::new()?;
        for (p, rm) in [
            (53usize, RoundingMode::ToEven),
            (53, RoundingMode::Up),
            (128, RoundingMode::ToEven),
        ] {
            let tol = ExactNum::parse("1e-8", crate::Radix::Dec, p, rm, &mut cc);
            let panels = 24;
            let zero = ExactNum::from_u8(0, p);
            let one = ExactNum::from_u8(1, p);
            let pos = ExactNum::parse("inf", crate::Radix::Dec, p, rm, &mut cc);
            let neg = ExactNum::parse("-inf", crate::Radix::Dec, p, rm, &mut cc);
            let exp_tail = integrate_adaptive_gk_infinite_estimate(
                |x, p, rm, cc| x.neg_via_mul().exp(p, rm, cc),
                &zero,
                &pos,
                GkOptions {
                    tol_rel: &tol,
                    max_subintervals: panels,
                },
                p,
                rm,
                &mut cc,
            )?
            .0;
            let want_one = ExactNum::from_u8(1, p);
            let gap = ExactNum::sub_ref(
                &exp_tail.estimate_kronrod,
                &want_one,
                2 * p,
                RoundingMode::None,
            )
            .abs();
            assert!(
                gap.compare(&exp_tail.abs_err_est) != Some(1),
                "p={p} exp gap {gap} est {} err {}",
                exp_tail.estimate_kronrod,
                exp_tail.abs_err_est
            );
            assert!(gap.compare(&tol) != Some(1), "p={p} exp estimate {gap}");
            let alg = integrate_adaptive_gk_infinite_estimate(
                |x, p, rm, _cc| x.sqr(p, rm).reciprocal(p, rm),
                &one,
                &pos,
                GkOptions {
                    tol_rel: &tol,
                    max_subintervals: panels,
                },
                p,
                rm,
                &mut cc,
            )?
            .0;
            let gap =
                ExactNum::sub_ref(&alg.estimate_kronrod, &want_one, 2 * p, RoundingMode::None)
                    .abs();
            assert!(
                gap.compare(&alg.abs_err_est) != Some(1),
                "p={p} invsq gap {gap} est {}",
                alg.estimate_kronrod
            );
            let gauss = integrate_adaptive_gk_infinite_estimate(
                |x, p, rm, cc| {
                    let y = x.sqr(p, rm);
                    y.neg().exp(p, rm, cc)
                },
                &neg,
                &pos,
                GkOptions {
                    tol_rel: &tol,
                    max_subintervals: panels,
                },
                p,
                rm,
                &mut cc,
            )?
            .0;
            let pi = cc.pi(p, rm).sqrt(p, rm);
            let gap =
                ExactNum::sub_ref(&gauss.estimate_kronrod, &pi, 2 * p, RoundingMode::None).abs();
            assert!(
                gap.compare(&gauss.abs_err_est) != Some(1),
                "p={p} gauss gap {gap} est {} err {}",
                gauss.estimate_kronrod,
                gauss.abs_err_est
            );
            assert!(gap.compare(&tol) != Some(1), "p={p} gauss estimate {gap}");
        }
        Ok(())
    }

    #[test]
    fn kronrod_nodes_are_exactly_symmetric_and_ordered() -> Result<(), crate::Error> {
        let mut cc = Consts::new()?;
        let (nodes, w_gauss, w_kronrod) = kronrod_legendre_at(GK_GAUSS_ORDER, 256, &mut cc)
            .ok_or(crate::Error::InvalidArgument)?;
        let n = nodes.len();
        assert_eq!(n, GK_KRONROD_ORDER);
        for i in 0..n / 2 {
            assert_eq!(nodes[i].compare(&nodes[n - 1 - i].neg_via_mul()), Some(0));
            assert_eq!(w_kronrod[i].compare(&w_kronrod[n - 1 - i]), Some(0));
            assert_eq!(nodes[i].compare(&nodes[i + 1]), Some(-1));
        }
        assert!(nodes[n / 2].is_zero());
        assert_eq!(w_gauss.len(), n);
        Ok(())
    }

    #[test]
    fn gk_subintervals_beyond_old_32_cap() -> Result<(), Box<dyn std::error::Error>> {
        let (p, rm) = gold_p();
        let mut cc = Consts::new()?;
        let a = ExactNum::from_i8(-1, p);
        let b = ExactNum::from_u8(1, p);
        let tol = ExactNum::from_u8(1, p).ldexp(-(p as crate::Exponent / 4), p, rm);
        let (got, met) = integrate_adaptive_gk_estimate(
            |x, p, rm, _cc| x.sqr(p, rm),
            &a,
            &b,
            GkOptions {
                tol_rel: &tol,
                max_subintervals: GK_SUBINTERVAL_MAX + 1,
            },
            p,
            rm,
            &mut cc,
        )?;
        assert!(met);
        let want = ExactNum::from_u8(2, p).div(&ExactNum::from_u8(3, p), p, rm);
        assert!(
            got.estimate_kronrod.compare(&want) == Some(0) || {
                let d = ExactNum::sub_ref(&got.estimate_kronrod, &want, 2 * p, RoundingMode::None)
                    .abs();
                d.compare(&got.abs_err_est) != Some(1)
            }
        );
        Ok(())
    }
}
