//! Gauss, Gauss–Kronrod, and tanh–sinh quadrature on [`ExactNum`].
//!
//! [`kronrod_pair`], [`gauss_kronrod_interval`], [`integrate_adaptive_gk`],
//! and [`wynn_epsilon`] are the (7, 15) rule: Laurie’s Jacobi–Kronrod
//! recurrence, a conservative error estimate of the Kronrod value, validated
//! against oracles, and Wynn’s ε table. The adaptive idea
//! follows Piessens, de Doncker-Kapenga, Überhuber, and Kahaner, *QUADPACK*
//! (Springer, 1983). The Fortran is not transcribed.

pub use crate::gauss_kronrod::gauss_kronrod_interval;
pub use crate::gauss_kronrod::integrate_adaptive_gk;
pub use crate::gauss_kronrod::integrate_adaptive_gk_estimate;
pub use crate::gauss_kronrod::integrate_adaptive_gk_infinite;
pub use crate::gauss_kronrod::integrate_adaptive_gk_infinite_estimate;
pub use crate::gauss_kronrod::kronrod_pair;
pub use crate::gauss_kronrod::wynn_epsilon;
pub use crate::gauss_kronrod::GkOptions;
pub use crate::gauss_kronrod::GkResult;
pub use crate::gauss_kronrod::QuadratureError;
pub use crate::gauss_kronrod::GK_GAUSS_ORDER;
pub use crate::gauss_kronrod::GK_KRONROD_ORDER;
pub use crate::gauss_kronrod::GK_SUBINTERVAL_MAX;

use crate::defs::Exponent;
use crate::defs::WORD_BIT_SIZE;
use crate::Consts;
use crate::ExactNum;
use crate::RoundingMode;
use alloc::vec::Vec;
use core::ops::Neg;

/// Starting grid points per expected root when isolating Laguerre / Hermite
/// zeros. If a pass finds fewer than n brackets the grid is doubled.
const QUADRATURE_BRACKET_MUL: usize = 8;

/// Destination width, rounded up to a word, plus two guard words.
///
/// The same guard as the (7, 15) rule. One extra word rounds Gauss nodes in
/// the same place the weighted sum is formed.
fn nodes_fit(n: usize) -> bool {
    n > 0 && n <= u32::MAX as usize && n.checked_mul(4).and_then(|v| v.checked_add(4)).is_some()
}

fn work_p(p: usize) -> usize {
    let stored = p.div_ceil(WORD_BIT_SIZE) * WORD_BIT_SIZE;
    stored.saturating_add(WORD_BIT_SIZE.saturating_mul(2))
}

/// Extra word so `1-x²` stays nonzero at tanh–sinh nodes until the Jacobian
/// is smaller than a unit in the last place of a `p`-bit result. Never
/// narrower than [`work_p`].
fn work_p_de(p: usize) -> usize {
    let doubled = p.saturating_mul(2).saturating_add(WORD_BIT_SIZE);
    work_p(p).max(doubled)
}

fn finite(x: &ExactNum) -> bool {
    !x.is_nan() && !x.is_inf()
}

fn tiny(p: usize, extra: Exponent) -> ExactNum {
    let e = (p as Exponent).saturating_sub(extra).saturating_neg();
    ExactNum::from_u8_body(1, p).ldexp_body(e, p, RoundingMode::ToEven)
}

fn below(x: &ExactNum, limit: &ExactNum) -> bool {
    x.is_zero() || x.compare(limit) == Some(-1)
}

/// `below(|x|, limit)` without forming `|x|`.
fn below_abs(x: &ExactNum, limit: &ExactNum) -> bool {
    x.is_zero() || matches!(x.abs_cmp(limit), Some(-1))
}

fn factorial(n: usize, p: usize, rm: RoundingMode) -> ExactNum {
    let mut acc = ExactNum::from_u8_body(1, p);
    for k in 2..=n {
        acc = acc.mul_body(&ExactNum::from_u32_body(k as u32, p), p, rm);
    }
    acc
}

/// Newton for `f(x)=0` with analytic `df`, starting at `x0`.
fn newton<F, D>(
    mut f: F,
    mut df: D,
    x0: ExactNum,
    p: usize,
    rm: RoundingMode,
    cc: &mut Consts,
) -> Option<ExactNum>
where
    F: FnMut(&ExactNum, usize, RoundingMode, &mut Consts) -> ExactNum,
    D: FnMut(&ExactNum, usize, RoundingMode, &mut Consts) -> ExactNum,
{
    let guard = tiny(p, 8);
    let mut x = x0;
    let mut prev: Option<ExactNum> = None;
    loop {
        let y = f(&x, p, rm, cc);
        let d = df(&x, p, rm, cc);
        if !finite(&y) || !finite(&d) || d.is_zero() {
            return None;
        }
        let step = y.div_body(&d, p, rm);
        x = x.sub_body(&step, p, rm);
        if !finite(&x) {
            return None;
        }
        let sa = step.abs();
        if below(&sa, &guard) {
            return Some(x);
        }
        if let Some(ref pr) = prev {
            if !below(&sa, pr) {
                return None;
            }
        }
        prev = Some(sa);
    }
}

fn bisect_zero<F>(
    mut f: F,
    mut a: ExactNum,
    mut b: ExactNum,
    p: usize,
    rm: RoundingMode,
    cc: &mut Consts,
) -> Option<ExactNum>
where
    F: FnMut(&ExactNum, usize, RoundingMode, &mut Consts) -> ExactNum,
{
    let fa0 = f(&a, p, rm, cc);
    let fb0 = f(&b, p, rm, cc);
    if !finite(&fa0) || !finite(&fb0) {
        return None;
    }
    if fa0.is_zero() {
        return Some(a);
    }
    if fb0.is_zero() {
        return Some(b);
    }
    if fa0.is_positive() == fb0.is_positive() {
        return None;
    }
    let two = ExactNum::from_u8_body(2, p);
    loop {
        let m = ExactNum::add_ref_body(&a, &b, p, rm).div_body(&two, p, rm);
        if m.compare(&a) == Some(0) || m.compare(&b) == Some(0) {
            return Some(m);
        }
        let fm = f(&m, p, rm, cc);
        if !finite(&fm) {
            return None;
        }
        if fm.is_zero() {
            return Some(m);
        }
        if fm.is_positive() == fa0.is_positive() {
            a = m;
        } else {
            b = m;
        }
    }
}

fn isolate_positive<F>(
    mut f: F,
    [lo, hi]: [&ExactNum; 2],
    want: usize,
    sqrt_grid: bool,
    p: usize,
    rm: RoundingMode,
    cc: &mut Consts,
) -> Option<Vec<(ExactNum, ExactNum)>>
where
    F: FnMut(&ExactNum, usize, RoundingMode, &mut Consts) -> ExactNum,
{
    if want == 0 {
        return Some(Vec::new());
    }
    // Start at the historical oversampling, then double the grid if any
    // of the `want` roots sit together in one cell. Stop when two successive
    // sample points compare equal at the working precision (no finer grid).
    let mut n_grid = want
        .saturating_mul(QUADRATURE_BRACKET_MUL)
        .saturating_add(4);
    loop {
        if n_grid == 0 || n_grid > u32::MAX as usize {
            return None;
        }
        let step = ExactNum::sub_ref_body(hi, lo, p, rm).div_body(
            &ExactNum::from_u32_body(n_grid as u32, p),
            p,
            rm,
        );
        let mut prev_x = lo.clone();
        let mut prev_f = f(lo, p, rm, cc);
        if !finite(&prev_f) {
            return None;
        }
        let mut out = Vec::new();
        let mut resolved = false;
        for i in 1..=n_grid {
            let x = if i == n_grid {
                hi.clone()
            } else if sqrt_grid {
                // Uniform in sqrt(x - lo): Laguerre zeros sit near j_k^2 / (4n+2)
                // (Bessel zeros j_k), i.e. evenly spaced in sqrt(x), clustered at 0.
                let t = ExactNum::from_u32_body(i as u32, p).div_body(
                    &ExactNum::from_u32_body(n_grid as u32, p),
                    p,
                    rm,
                );
                ExactNum::sub_ref_body(hi, lo, p, rm)
                    .mul_body(&t.sqr_body(p, rm), p, rm)
                    .add_body(lo, p, rm)
            } else {
                ExactNum::from_u32_body(i as u32, p)
                    .mul_body(&step, p, rm)
                    .add_body(lo, p, rm)
            };
            if x.compare(&prev_x) == Some(0) {
                resolved = true;
            }
            let y = f(&x, p, rm, cc);
            if !finite(&y) {
                return None;
            }
            // Roots strictly above `lo` only: a zero at `lo` itself (H_n(0) for odd n) is
            // the caller's to handle. A zero at a grid point is counted once, in the
            // interval it closes, never again in the interval it opens.
            if !prev_f.is_zero() && (y.is_zero() || prev_f.is_positive() != y.is_positive()) {
                out.push((prev_x, x.clone()));
            }
            if out.len() == want {
                return Some(out);
            }
            prev_x = x;
            prev_f = y;
        }
        if out.len() == want {
            return Some(out);
        }
        if resolved {
            return None;
        }
        n_grid = n_grid.checked_mul(2)?;
    }
}

fn map_ab(xi: &ExactNum, a: &ExactNum, b: &ExactNum, p: usize, rm: RoundingMode) -> ExactNum {
    let two = ExactNum::from_u8_body(2, p);
    let mid = ExactNum::add_ref_body(a, b, p, rm).div_body(&two, p, rm);
    let half = ExactNum::sub_ref_body(b, a, p, rm).div_body(&two, p, rm);
    mid.add_body(&half.mul_body(xi, p, rm), p, rm)
}

pub(crate) fn gauss_legendre_nodes(
    n: usize,
    p: usize,
    _rm: RoundingMode,
    cc: &mut Consts,
) -> Option<Vec<(ExactNum, ExactNum)>> {
    if !nodes_fit(n) {
        return None;
    }
    let wrk = work_p(p);
    let nu = n as u32;
    let pi = cc.pi_body(wrk, RoundingMode::None);
    let den = ExactNum::from_u32_body((4 * n + 2) as u32, wrk);
    let n_f = ExactNum::from_u32_body(nu, wrk);
    let one = ExactNum::from_u8_body(1, wrk);
    let mut nodes = Vec::with_capacity(n);
    for k in 1..=n {
        let num = ExactNum::from_u32_body((4 * k - 1) as u32, wrk);
        let theta =
            num.mul_body(&pi, wrk, RoundingMode::None)
                .div_body(&den, wrk, RoundingMode::None);
        let x0 = theta.cos_body(wrk, RoundingMode::None, cc);
        let x = newton(
            |x, p, rm, _cc| x.legendre_p_body(nu, p, rm),
            |x, p, rm, _cc| {
                let pn = x.legendre_p_body(nu, p, rm);
                let pnm =
                    if nu == 0 { ExactNum::new_body(p) } else { x.legendre_p_body(nu - 1, p, rm) };
                let d = x.sqr_body(p, rm).neg().add_body(&one, p, rm);
                pnm.sub_body(&pn.mul_body(x, p, rm), p, rm)
                    .mul_body(&n_f, p, rm)
                    .div_body(&d, p, rm)
            },
            x0,
            wrk,
            RoundingMode::None,
            cc,
        )?;
        let pn = x.legendre_p_body(nu, wrk, RoundingMode::None);
        let pnm = if nu == 0 {
            ExactNum::new_body(wrk)
        } else {
            x.legendre_p_body(nu - 1, wrk, RoundingMode::None)
        };
        let d = x
            .sqr_body(wrk, RoundingMode::None)
            .neg()
            .add_body(&one, wrk, RoundingMode::None);
        let dp = ExactNum::from_u32_body(nu, wrk)
            .mul_body(
                &pnm.sub_body(
                    &pn.mul_body(&x, wrk, RoundingMode::None),
                    wrk,
                    RoundingMode::None,
                ),
                wrk,
                RoundingMode::None,
            )
            .div_body(&d, wrk, RoundingMode::None);
        let w = ExactNum::from_u8_body(2, wrk).div_body(
            &d.mul_body(
                &dp.sqr_body(wrk, RoundingMode::None),
                wrk,
                RoundingMode::None,
            ),
            wrk,
            RoundingMode::None,
        );
        if !finite(&x) || !finite(&w) {
            return None;
        }
        nodes.push((x, w));
    }
    Some(nodes)
}

/// Gauss–Legendre quadrature of `f` on `[a, b]` with `n` nodes.
///
/// Nodes are roots of `P_n`; weights `w_i = 2 / ((1-x_i²) [P_n'(x_i)]²)`.
/// Exact for polynomials of degree `≤ 2n−1`. `None` if `n` is 0 or greater
/// than what fits in `u32`, the interval is not a finite `a < b`, or
/// a root fails to converge.
pub fn gauss_legendre<F>(
    f: F,
    a: &ExactNum,
    b: &ExactNum,
    n: usize,
    p: usize,
    rm: RoundingMode,
    cc: &mut Consts,
) -> Option<ExactNum>
where
    F: FnMut(&ExactNum, usize, RoundingMode, &mut Consts) -> ExactNum,
{
    if !crate::defs::precision_in_range(p) {
        return crate::defs::Refuse::refused();
    }
    gauss_legendre_body(f, a, b, n, p, rm, cc)
}

/// Body of [`gauss_legendre`]: the same computation without the ceiling check, for the kernels at
/// working widths up to `MAX_INTERNAL_WORKING_WIDTH`.
pub(crate) fn gauss_legendre_body<F>(
    mut f: F,
    a: &ExactNum,
    b: &ExactNum,
    n: usize,
    p: usize,
    rm: RoundingMode,
    cc: &mut Consts,
) -> Option<ExactNum>
where
    F: FnMut(&ExactNum, usize, RoundingMode, &mut Consts) -> ExactNum,
{
    if !finite(a) || !finite(b) || a.compare(b) != Some(-1) {
        return None;
    }
    let wrk = work_p(p);
    let nodes = gauss_legendre_nodes(n, wrk, RoundingMode::None, cc)?;
    let two = ExactNum::from_u8_body(2, wrk);
    let half = ExactNum::sub_ref_body(b, a, wrk, RoundingMode::None).div_body(
        &two,
        wrk,
        RoundingMode::None,
    );
    let mut acc = ExactNum::new_body(wrk);
    for (xi, wi) in &nodes {
        let x = map_ab(xi, a, b, wrk, RoundingMode::None);
        let y = f(&x, wrk, RoundingMode::None, cc);
        if !finite(&y) {
            return None;
        }
        acc = acc.add_body(
            &y.mul_body(wi, wrk, RoundingMode::None),
            wrk,
            RoundingMode::None,
        );
    }
    let mut out = half.mul_body(&acc, wrk, RoundingMode::None);
    let _ = out.set_precision_body(p, rm);
    Some(out)
}

fn tanh_sinh_sum<F>(
    mut f: F,
    a: &ExactNum,
    b: &ExactNum,
    h: &ExactNum,
    odd_only: bool,
    p: usize,
    cc: &mut Consts,
) -> Option<ExactNum>
where
    F: FnMut(&ExactNum, usize, RoundingMode, &mut Consts) -> ExactNum,
{
    // Unscaled weighted sum Σ w_k (f(x_k) + f(-x_k)) over k = 0, 1, 2, ... (or odd k
    // only), at working precision. No index cap: the loop ends when the weight
    // falls below the working grid or the abscissa reaches the endpoint.
    let wrk = work_p_de(p);
    let two = ExactNum::from_u8_body(2, wrk);
    let half = ExactNum::sub_ref_body(b, a, wrk, RoundingMode::None).div_body(
        &two,
        wrk,
        RoundingMode::None,
    );
    let mid = ExactNum::add_ref_body(a, b, wrk, RoundingMode::None).div_body(
        &two,
        wrk,
        RoundingMode::None,
    );
    let pi = cc.pi_body(wrk, RoundingMode::None);
    let half_pi = pi.div_body(&two, wrk, RoundingMode::None);
    let wmin = tiny(wrk, 8);
    let mut acc = ExactNum::new_body(wrk);
    let mut k: u64 = u64::from(odd_only);
    let k_step: u64 = if odd_only { 2 } else { 1 };
    loop {
        let kk = k;
        k += k_step;
        let k = kk;
        // k·h stays below ~ln(wrk) before the weight underflows the grid, so k fits.
        let k32 = u32::try_from(k).ok()?;
        let t = ExactNum::from_u32_body(k32, wrk).mul_body(h, wrk, RoundingMode::None);
        let (sh, ch) = t.sinh_cosh_body(wrk, RoundingMode::None, cc);
        let u = sh.mul_body(&half_pi, wrk, RoundingMode::None);
        let (su, cu) = u.sinh_cosh_body(wrk, RoundingMode::None, cc);
        if !finite(&cu) || cu.is_zero() {
            break;
        }
        let xi = su.div_body(&cu, wrk, RoundingMode::None);
        let w = ch.mul_body(&half_pi, wrk, RoundingMode::None).div_body(
            &cu.sqr_body(wrk, RoundingMode::None),
            wrk,
            RoundingMode::None,
        );
        if !finite(&w) {
            break;
        }
        if k > 0 && below_abs(&w, &wmin) {
            break;
        }
        let mut eval = |s: &ExactNum| {
            let x = ExactNum::mul_ref_body(&half, s, wrk, RoundingMode::None).add_body(
                &mid,
                wrk,
                RoundingMode::None,
            );
            f(&x, wrk, RoundingMode::None, cc)
        };
        let y0 = eval(&xi);
        if !finite(&y0) {
            if k == 0 {
                return None;
            }
            break;
        }
        acc = acc.add_body(
            &y0.mul_body(&w, wrk, RoundingMode::None),
            wrk,
            RoundingMode::None,
        );
        if k > 0 {
            let y1 = eval(&xi.neg());
            if finite(&y1) {
                acc = acc.add_body(
                    &w.mul_body(&y1, wrk, RoundingMode::None),
                    wrk,
                    RoundingMode::None,
                );
            }
        }
    }
    Some(acc)
}

/// Tanh–sinh (double-exponential) quadrature of `f` on `[a, b]`.
///
/// `x = tanh((π/2) sinh t)`, step `h = 2π / (p ln 2)` then up to
/// successive halvings until the error bound or a stall (each adds only the new odd
/// abscissae) until successive estimates agree to working precision. `None` if
/// the interval is not a finite `a < b`, or if the estimates have not agreed after
/// the last halving. An unconverged sum is never returned as a value.
pub fn tanh_sinh<F>(
    f: F,
    a: &ExactNum,
    b: &ExactNum,
    p: usize,
    rm: RoundingMode,
    cc: &mut Consts,
) -> Option<ExactNum>
where
    F: FnMut(&ExactNum, usize, RoundingMode, &mut Consts) -> ExactNum,
{
    if !crate::defs::precision_in_range(p) {
        return crate::defs::Refuse::refused();
    }
    tanh_sinh_body(f, a, b, p, rm, cc)
}

/// Body of [`tanh_sinh`]: the same computation without the ceiling check, for the kernels at
/// working widths up to `MAX_INTERNAL_WORKING_WIDTH`.
pub(crate) fn tanh_sinh_body<F>(
    mut f: F,
    a: &ExactNum,
    b: &ExactNum,
    p: usize,
    rm: RoundingMode,
    cc: &mut Consts,
) -> Option<ExactNum>
where
    F: FnMut(&ExactNum, usize, RoundingMode, &mut Consts) -> ExactNum,
{
    if !finite(a) || !finite(b) || a.compare(b) != Some(-1) {
        return None;
    }
    let wrk = work_p(p);
    let two = ExactNum::from_u8_body(2, wrk);
    let pi = cc.pi_body(wrk, RoundingMode::None);
    let ln2 = cc.ln_2_body(wrk, RoundingMode::None);
    let p_f = ExactNum::from_u32_body(p as u32, wrk);
    let h0 = two.mul_body(&pi, wrk, RoundingMode::None).div_body(
        &p_f.mul_body(&ln2, wrk, RoundingMode::None),
        wrk,
        RoundingMode::None,
    );
    let guard = tiny(p, 8);
    let wde = work_p_de(p);
    let half_len = ExactNum::sub_ref_body(b, a, wde, RoundingMode::None).div_body(
        &ExactNum::from_u8_body(2, wde),
        wde,
        RoundingMode::None,
    );
    let two_wrk = ExactNum::from_u8_body(2, wrk);
    let mut h = h0;
    let mut acc = tanh_sinh_sum(&mut f, a, b, &h, false, p, cc)?;
    let estimate = |acc: &ExactNum, h: &ExactNum| {
        ExactNum::mul_ref_body(&half_len, h, wde, RoundingMode::None).mul_body(
            acc,
            wde,
            RoundingMode::None,
        )
    };
    let mut prev = estimate(&acc, &h);
    let mut prev_err: Option<ExactNum> = None;
    loop {
        h = h.div_body(&two_wrk, wrk, RoundingMode::None);
        let odd = tanh_sinh_sum(&mut f, a, b, &h, true, p, cc)?;
        acc = acc.add_body(&odd, wde, RoundingMode::None);
        let s = estimate(&acc, &h);
        let err = ExactNum::sub_ref_body(&s, &prev, wde, RoundingMode::None).abs();
        // Agreement to 2^-(p-8) relative to max(|s|, 1).
        let sa = s.abs_ref();
        let lim_scaled;
        let lim: &ExactNum = if sa.compare(&ExactNum::from_u8_body(1, wde)) == Some(1) {
            lim_scaled = ExactNum::mul_ref_body(&guard, &sa, wde, RoundingMode::None);
            &lim_scaled
        } else {
            &guard
        };
        if below(&err, lim) {
            let mut out = s;
            let _ = out.set_precision_body(p, rm);
            return Some(out);
        }
        if let Some(ref pe) = prev_err {
            if !below(&err, pe) {
                return None;
            }
        }
        prev_err = Some(err);
        prev = s;
    }
}

fn gauss_laguerre_nodes(
    n: usize,
    p: usize,
    _rm: RoundingMode,
    cc: &mut Consts,
) -> Option<Vec<(ExactNum, ExactNum)>> {
    if !nodes_fit(n) {
        return None;
    }
    let wrk = work_p(p);
    let nu = n as u32;
    let zero = ExactNum::new_body(wrk);
    let hi = ExactNum::from_u32_body((4 * n + 4) as u32, wrk);
    let brackets = isolate_positive(
        |x, p, rm, _cc| x.laguerre_body(n, p, rm),
        [&zero, &hi],
        n,
        true,
        wrk,
        RoundingMode::None,
        cc,
    )?;
    let n_f = ExactNum::from_u32_body(nu, wrk);
    let np1 = ExactNum::from_u32_body((n + 1) as u32, wrk);
    let np1sq =
        ExactNum::from_u32_body((n + 1) as u32, wrk).mul_body(&np1, wrk, RoundingMode::None);
    let mut nodes = Vec::with_capacity(n);
    for (a, b) in brackets {
        let x0 = bisect_zero(
            |x, p, rm, _cc| x.laguerre_body(n, p, rm),
            a,
            b,
            wrk,
            RoundingMode::None,
            cc,
        )?;
        let x = newton(
            |x, p, rm, _cc| x.laguerre_body(n, p, rm),
            |x, p, rm, _cc| {
                if x.is_zero() {
                    return ExactNum::nan(None);
                }
                let ln = x.laguerre_body(n, p, rm);
                let lnm =
                    if n == 0 { ExactNum::new_body(p) } else { x.laguerre_body(n - 1, p, rm) };
                ln.sub_body(&lnm, p, rm)
                    .mul_body(&n_f, p, rm)
                    .div_body(x, p, rm)
            },
            x0,
            wrk,
            RoundingMode::None,
            cc,
        )?;
        let ln1 = x.laguerre_body(n + 1, wrk, RoundingMode::None);
        let w = ExactNum::div_ref_body(
            &x,
            &ln1.sqr_body(wrk, RoundingMode::None)
                .mul_body(&np1sq, wrk, RoundingMode::None),
            wrk,
            RoundingMode::None,
        );
        if !finite(&x) || !finite(&w) {
            return None;
        }
        nodes.push((x, w));
    }
    Some(nodes)
}

/// Gauss–Laguerre quadrature: `∫₀^∞ f(x) e^{-x} dx` with `n` nodes.
///
/// Nodes are roots of `L_n`; weights `w_i = x_i / ((n+1)² [L_{n+1}(x_i)]²)`.
/// Exact for `f` a polynomial of degree `≤ 2n−1`.
pub fn gauss_laguerre<F>(
    f: F,
    n: usize,
    p: usize,
    rm: RoundingMode,
    cc: &mut Consts,
) -> Option<ExactNum>
where
    F: FnMut(&ExactNum, usize, RoundingMode, &mut Consts) -> ExactNum,
{
    if !crate::defs::precision_in_range(p) {
        return crate::defs::Refuse::refused();
    }
    gauss_laguerre_body(f, n, p, rm, cc)
}

/// Body of [`gauss_laguerre`]: the same computation without the ceiling check, for the kernels at
/// working widths up to `MAX_INTERNAL_WORKING_WIDTH`.
pub(crate) fn gauss_laguerre_body<F>(
    mut f: F,
    n: usize,
    p: usize,
    rm: RoundingMode,
    cc: &mut Consts,
) -> Option<ExactNum>
where
    F: FnMut(&ExactNum, usize, RoundingMode, &mut Consts) -> ExactNum,
{
    let wrk = work_p(p);
    let nodes = gauss_laguerre_nodes(n, wrk, RoundingMode::None, cc)?;
    let mut acc = ExactNum::new_body(wrk);
    for (xi, wi) in &nodes {
        let y = f(xi, wrk, RoundingMode::None, cc);
        if !finite(&y) {
            return None;
        }
        acc = acc.add_body(
            &y.mul_body(wi, wrk, RoundingMode::None),
            wrk,
            RoundingMode::None,
        );
    }
    let _ = acc.set_precision_body(p, rm);
    Some(acc)
}

fn gauss_hermite_nodes(
    n: usize,
    p: usize,
    _rm: RoundingMode,
    cc: &mut Consts,
) -> Option<Vec<(ExactNum, ExactNum)>> {
    if !nodes_fit(n) {
        return None;
    }
    let wrk = work_p(p);
    let nu = n as u32;
    let hi = ExactNum::from_u32_body((4 * n + 2) as u32, wrk).sqrt_body(wrk, RoundingMode::None);
    let zero = ExactNum::new_body(wrk);
    let want_pos = n / 2;
    let brackets = isolate_positive(
        |x, p, rm, _cc| x.hermite_h_body(n, p, rm),
        [&zero, &hi],
        want_pos,
        false,
        wrk,
        RoundingMode::None,
        cc,
    )?;
    let n_f = ExactNum::from_u32_body(nu, wrk);
    let nsq = ExactNum::from_u32_body(nu, wrk).mul_body(&n_f, wrk, RoundingMode::None);
    let fact = factorial(n, wrk, RoundingMode::None);
    let pi = cc.pi_body(wrk, RoundingMode::None);
    let sqrt_pi = pi.sqrt_body(wrk, RoundingMode::None);
    let two_pow =
        ExactNum::from_u8_body(1, wrk).ldexp_body((n as Exponent) - 1, wrk, RoundingMode::None);
    let scale = two_pow.mul_body(&fact, wrk, RoundingMode::None).mul_body(
        &sqrt_pi,
        wrk,
        RoundingMode::None,
    );
    let weight = |x: &ExactNum| {
        let hm = if n == 0 {
            ExactNum::from_u8_body(1, wrk)
        } else {
            x.hermite_h_body(n - 1, wrk, RoundingMode::None)
        };
        ExactNum::div_ref_body(
            &scale,
            &hm.sqr_body(wrk, RoundingMode::None)
                .mul_body(&nsq, wrk, RoundingMode::None),
            wrk,
            RoundingMode::None,
        )
    };
    let mut nodes = Vec::with_capacity(n);
    if n % 2 == 1 {
        let w0 = weight(&zero);
        if !finite(&w0) {
            return None;
        }
        nodes.push((zero, w0));
    }
    for (a, b) in brackets {
        let x0 = bisect_zero(
            |x, p, rm, _cc| x.hermite_h_body(n, p, rm),
            a,
            b,
            wrk,
            RoundingMode::None,
            cc,
        )?;
        let x = newton(
            |x, p, rm, _cc| x.hermite_h_body(n, p, rm),
            |x, p, rm, _cc| {
                if n == 0 {
                    return ExactNum::new_body(p);
                }
                ExactNum::from_u8_body(2, p).mul_body(&n_f, p, rm).mul_body(
                    &x.hermite_h_body(n - 1, p, rm),
                    p,
                    rm,
                )
            },
            x0,
            wrk,
            RoundingMode::None,
            cc,
        )?;
        let w = weight(&x);
        if !finite(&x) || !finite(&w) {
            return None;
        }
        nodes.push((x.clone(), w.clone()));
        nodes.push((x.neg(), w));
    }
    if nodes.len() != n {
        return None;
    }
    Some(nodes)
}

/// Gauss–Hermite quadrature: `∫_{-∞}^{∞} f(x) e^{-x²} dx` with `n` nodes.
///
/// Nodes are roots of the physicist's `H_n`; weights
/// `w_i = 2^{n-1} n! √π / (n² [H_{n-1}(x_i)]²)`.
/// Exact for `f` a polynomial of degree `≤ 2n−1`.
pub fn gauss_hermite<F>(
    f: F,
    n: usize,
    p: usize,
    rm: RoundingMode,
    cc: &mut Consts,
) -> Option<ExactNum>
where
    F: FnMut(&ExactNum, usize, RoundingMode, &mut Consts) -> ExactNum,
{
    if !crate::defs::precision_in_range(p) {
        return crate::defs::Refuse::refused();
    }
    gauss_hermite_body(f, n, p, rm, cc)
}

/// Body of [`gauss_hermite`]: the same computation without the ceiling check, for the kernels at
/// working widths up to `MAX_INTERNAL_WORKING_WIDTH`.
pub(crate) fn gauss_hermite_body<F>(
    mut f: F,
    n: usize,
    p: usize,
    rm: RoundingMode,
    cc: &mut Consts,
) -> Option<ExactNum>
where
    F: FnMut(&ExactNum, usize, RoundingMode, &mut Consts) -> ExactNum,
{
    let wrk = work_p(p);
    let nodes = gauss_hermite_nodes(n, wrk, RoundingMode::None, cc)?;
    let mut acc = ExactNum::new_body(wrk);
    for (xi, wi) in &nodes {
        let y = f(xi, wrk, RoundingMode::None, cc);
        if !finite(&y) {
            return None;
        }
        acc = acc.add_body(
            &y.mul_body(wi, wrk, RoundingMode::None),
            wrk,
            RoundingMode::None,
        );
    }
    let _ = acc.set_precision_body(p, rm);
    Some(acc)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::Consts;

    fn gold_p() -> (usize, RoundingMode) {
        (256, RoundingMode::ToEven)
    }

    #[test]
    fn quadrature_gl_tanh_laguerre_hermite() -> Result<(), crate::Error> {
        let (p, rm) = gold_p();
        let mut cc = Consts::new()?;
        let a = ExactNum::from_i64(-1, p);
        let b = ExactNum::from_u8(1, p);
        let two = ExactNum::from_u8(2, p);
        let three = ExactNum::from_u8(3, p);

        let gl = gauss_legendre(|x, p, rm, _cc| x.sqr(p, rm), &a, &b, 10, p, rm, &mut cc)
            .ok_or(crate::Error::InvalidArgument)?;
        let two_thirds = ExactNum::from_u8(2, p).div(&three, p, rm);
        assert_eq!(gl.compare(&two_thirds), Some(0));

        const GL_EXACT_DEG: u32 = 38;
        const GL_EXACT_NODES: usize = 20;
        let gl38 = gauss_legendre(
            |x, p, rm, _cc| {
                let mut y = ExactNum::from_u8(1, p);
                for _ in 0..GL_EXACT_DEG {
                    y = y.mul(x, p, rm);
                }
                y
            },
            &a,
            &b,
            GL_EXACT_NODES,
            p,
            rm,
            &mut cc,
        )
        .ok_or(crate::Error::InvalidArgument)?;
        let thirty_nine = ExactNum::from_u32(GL_EXACT_DEG + 1, p);
        let two_over = ExactNum::from_u8(2, p).div(&thirty_nine, p, rm);
        assert_eq!(gl38.compare(&two_over), Some(0));

        let ts = tanh_sinh(
            |x, p, rm, _cc| {
                let one = ExactNum::from_u8(1, p);
                one.sub(&x.sqr(p, rm), p, rm).sqrt(p, rm).reciprocal(p, rm)
            },
            &a,
            &b,
            p,
            rm,
            &mut cc,
        )
        .ok_or(crate::Error::InvalidArgument)?;
        let pi = cc.pi(p, rm);
        assert_eq!(ts.compare(&pi), Some(0));

        let lag = gauss_laguerre(|x, p, rm, _cc| x.sqr(p, rm), 10, p, rm, &mut cc)
            .ok_or(crate::Error::InvalidArgument)?;
        assert_eq!(lag.compare(&two), Some(0));

        let gh = gauss_hermite(|_x, p, _rm, _cc| ExactNum::from_u8(1, p), 1, p, rm, &mut cc)
            .ok_or(crate::Error::InvalidArgument)?;
        let sqrt_pi = pi.sqrt(p, rm);
        assert_eq!(gh.compare(&sqrt_pi), Some(0));

        assert!(gauss_legendre(
            |_x, p, _rm, _cc| ExactNum::from_u8(1, p),
            &b,
            &a,
            4,
            p,
            rm,
            &mut cc
        )
        .is_none());
        assert!(gauss_legendre(
            |_x, p, _rm, _cc| ExactNum::from_u8(1, p),
            &a,
            &b,
            0,
            p,
            rm,
            &mut cc
        )
        .is_none());
        // Past the old 64-node refusal (the removed QUADRATURE_MAX_NODES); ∫_{-1}^{1} 1 dx = 2
        // is exact for any n ≥ 1.
        let gl65 = gauss_legendre(
            |_x, p, _rm, _cc| ExactNum::from_u8(1, p),
            &a,
            &b,
            65,
            64,
            rm,
            &mut cc,
        )
        .ok_or(crate::Error::InvalidArgument)?;
        let two64 = ExactNum::from_u8(2, 64);
        assert_eq!(gl65.compare(&two64), Some(0));
        Ok(())
    }

    /// Three roots inside one coarse-grid step: a single
    /// `want * QUADRATURE_BRACKET_MUL + 4` uniform scan on [0, 1] sees only
    /// one sign change in (0, 0.1) and would return None. Refine until all
    /// five brackets are found.
    #[test]
    fn isolate_positive_refines_when_roots_cluster() -> Result<(), crate::Error> {
        let (p, rm) = gold_p();
        let mut cc = Consts::new()?;
        let roots = [
            ExactNum::from_u8(1, p).div(&ExactNum::from_u32(1000, p), p, rm),
            ExactNum::from_u8(2, p).div(&ExactNum::from_u32(1000, p), p, rm),
            ExactNum::from_u8(3, p).div(&ExactNum::from_u32(1000, p), p, rm),
            ExactNum::from_u8(1, p).div(&ExactNum::from_u8(2, p), p, rm),
            ExactNum::from_u8(9, p).div(&ExactNum::from_u8(10, p), p, rm),
        ];
        let f = |x: &ExactNum, p: usize, rm: RoundingMode, _cc: &mut Consts| {
            let mut y = ExactNum::from_u8(1, p);
            for r in &roots {
                y = y.mul(&ExactNum::sub_ref(x, r, p, rm), p, rm);
            }
            y
        };
        let lo = ExactNum::new(p);
        let hi = ExactNum::from_u8(1, p);
        let brackets = isolate_positive(f, [&lo, &hi], 5, false, p, rm, &mut cc)
            .ok_or(crate::Error::InvalidArgument)?;
        assert_eq!(brackets.len(), 5, "clustered roots were missed");
        Ok(())
    }
}
