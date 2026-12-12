//! Chebyshev interpolation and Clenshaw evaluation on [`ExactNum`].

use crate::common::util::reserve_probe;
use crate::defs::WORD_BIT_SIZE;
use crate::Consts;
use crate::Error;
use crate::ExactNum;
use crate::RoundingMode;
use alloc::vec::Vec;

fn work_p(p: usize) -> usize {
    p.saturating_add(WORD_BIT_SIZE)
}

fn finite(x: &ExactNum) -> bool {
    !x.is_nan() && !x.is_inf()
}

/// Map `x ∈ [a, b]` to `t ∈ [-1, 1]`. `None` if `b ≤ a` or a part is non-finite.
fn map_to_unit(
    x: &ExactNum,
    a: &ExactNum,
    b: &ExactNum,
    p: usize,
    rm: RoundingMode,
) -> Option<ExactNum> {
    if !finite(x) || !finite(a) || !finite(b) {
        return None;
    }
    if a.compare(b) != Some(-1) {
        return None;
    }
    let two = ExactNum::from_u8_body(2, p);
    let num = two.mul_body(x, p, rm).sub_body(a, p, rm).sub_body(b, p, rm);
    // b - a is -a + b: `-a` is a real negation of the borrowed `a`, and the sum owns its result
    let den = ExactNum::sub_ref_body(b, a, p, rm);
    if den.is_zero() {
        return None;
    }
    Some(num.div_body(&den, p, rm))
}

/// `(mid, half)` of the interval `[a, b]`: `(a + b) / 2` and `(b - a) / 2`. `a` is taken by value because the
/// sum is written into it.
fn unit_map(a: ExactNum, b: &ExactNum, p: usize, rm: RoundingMode) -> (ExactNum, ExactNum) {
    let two = ExactNum::from_u8_body(2, p);
    let half = ExactNum::sub_ref_body(b, &a, p, rm).div_body(&two, p, rm);
    let mid = a.add_body(b, p, rm).div_body(&two, p, rm);
    (mid, half)
}

/// The point of `[a, b]` at `t`: `mid + half * t`.
fn map_from_unit(
    t: &ExactNum,
    mid: &ExactNum,
    half: &ExactNum,
    p: usize,
    rm: RoundingMode,
) -> ExactNum {
    ExactNum::mul_ref_body(half, t, p, rm).add_body(mid, p, rm)
}

/// Chebyshev–Gauss node `t_k = cos(π (2k+1) / (2n))` on `[-1, 1]`.
fn unit_node(k: usize, n: usize, p: usize, rm: RoundingMode, cc: &mut Consts) -> ExactNum {
    let pi = cc.pi_body(p, rm);
    let num = ExactNum::from_u32_body((2 * k + 1) as u32, p);
    let den = ExactNum::from_u32_body((2 * n) as u32, p);
    let theta = pi.mul_body(&num, p, rm).div_body(&den, p, rm);
    theta.cos_body(p, rm, cc)
}

/// Discrete cosine of order `j` at node `k`: `cos(π j (2k+1) / (2n))`.
fn node_cos_j(
    j: usize,
    k: usize,
    n: usize,
    p: usize,
    rm: RoundingMode,
    cc: &mut Consts,
) -> ExactNum {
    if j == 0 {
        return ExactNum::from_u8_body(1, p);
    }
    let pi = cc.pi_body(p, rm);
    let num = ExactNum::from_u32_body((j * (2 * k + 1)) as u32, p);
    let den = ExactNum::from_u32_body((2 * n) as u32, p);
    let theta = pi.mul_body(&num, p, rm).div_body(&den, p, rm);
    theta.cos_body(p, rm, cc)
}

/// Interpolation coefficients of `f` on `[a, b]` at the `n` Chebyshev–Gauss nodes.
///
/// `c_0 = (1/n) Σ f(x_k)`, `c_j = (2/n) Σ f(x_k) T_j(t_k)` for `j ≥ 1`,
/// so `f(x) ≈ Σ_{j=0}^{n-1} c_j T_j(t(x))` with `t` the affine map to `[-1, 1]`.
///
/// `Err(InvalidArgument)` if `n` is 0 or does not fit in `u32`, or if the
/// interval is not a finite `a < b`. `Err(MemoryAllocation)` (or the
/// precision-range error) if dest or the working width cannot be reserved
/// (P20: OOM and invalid precision are `Result::Err`, never typeless `None`).
pub fn chebyshev_coeffs<F>(
    f: F,
    n: usize,
    a: ExactNum,
    b: &ExactNum,
    p: usize,
    rm: RoundingMode,
    cc: &mut Consts,
) -> Result<Vec<ExactNum>, Error>
where
    F: FnMut(&ExactNum, usize, RoundingMode, &mut Consts) -> ExactNum,
{
    if !crate::defs::precision_in_range(p) {
        return crate::defs::Refuse::refused();
    }
    chebyshev_coeffs_body(f, n, a, b, p, rm, cc)
}

/// Body of [`chebyshev_coeffs`]: the same computation without the ceiling check, for the kernels at
/// working widths up to `MAX_INTERNAL_WORKING_WIDTH`.
pub(crate) fn chebyshev_coeffs_body<F>(
    mut f: F,
    n: usize,
    a: ExactNum,
    b: &ExactNum,
    p: usize,
    rm: RoundingMode,
    cc: &mut Consts,
) -> Result<Vec<ExactNum>, Error>
where
    F: FnMut(&ExactNum, usize, RoundingMode, &mut Consts) -> ExactNum,
{
    if n == 0 || n > u32::MAX as usize {
        return Err(Error::InvalidArgument);
    }
    if !finite(&a) || !finite(b) || a.compare(b) != Some(-1) {
        return Err(Error::InvalidArgument);
    }
    let wrk = work_p(p);
    reserve_probe(p)?;
    reserve_probe(wrk)?;
    let (mid, half) = unit_map(a, b, wrk, RoundingMode::None);
    let mut fx = Vec::with_capacity(n);
    for k in 0..n {
        let t = unit_node(k, n, wrk, RoundingMode::None, cc);
        let x = map_from_unit(&t, &mid, &half, wrk, RoundingMode::None);
        let y = f(&x, wrk, RoundingMode::None, cc);
        if !finite(&y) {
            return Err(Error::InvalidArgument);
        }
        fx.push(y);
    }
    let n_f = ExactNum::from_u32_body(n as u32, wrk);
    let mut coeffs = Vec::with_capacity(n);
    for j in 0..n {
        let mut s = ExactNum::new_body(wrk);
        for (k, fxk) in fx.iter().enumerate().take(n) {
            let w = node_cos_j(j, k, n, wrk, RoundingMode::None, cc);
            s = s.add_body(
                &w.mul_body(fxk, wrk, RoundingMode::None),
                wrk,
                RoundingMode::None,
            );
        }
        let scale = if j == 0 {
            ExactNum::from_u8_body(1, wrk).div_body(&n_f, wrk, RoundingMode::None)
        } else {
            ExactNum::from_u8_body(2, wrk).div_body(&n_f, wrk, RoundingMode::None)
        };
        let mut c = s.mul_body(&scale, wrk, RoundingMode::None);
        let _ = c.set_precision_body(p, rm);
        coeffs.push(c);
    }
    Ok(coeffs)
}

/// Clenshaw recurrence for `Σ_{k=0}^{n-1} c_k T_k(x)` at precision `p`.
///
/// `x` is the Chebyshev variable on `[-1, 1]` (no interval map). Empty
/// `coeffs` is zero. A non-finite coefficient or `x` yields `NaN`.
pub fn clenshaw(coeffs: &[ExactNum], x: &ExactNum, p: usize, rm: RoundingMode) -> ExactNum {
    if !crate::defs::precision_in_range(p) {
        return crate::defs::Refuse::refused();
    }
    clenshaw_body(coeffs, x, p, rm)
}

/// Body of [`clenshaw`]: the same computation without the ceiling check, for the kernels at
/// working widths up to `MAX_INTERNAL_WORKING_WIDTH`.
pub(crate) fn clenshaw_body(
    coeffs: &[ExactNum],
    x: &ExactNum,
    p: usize,
    rm: RoundingMode,
) -> ExactNum {
    if coeffs.is_empty() {
        return ExactNum::new_body(p);
    }
    if !finite(x) || coeffs.iter().any(|c| !finite(c)) {
        return ExactNum::nan(Some(Error::InvalidArgument));
    }
    let wrk = work_p(p);
    let mut b1 = ExactNum::new_body(wrk);
    let mut b2 = ExactNum::new_body(wrk);
    for c in coeffs.iter().skip(1).rev() {
        let t = ExactNum::from_u8_body(2, wrk)
            .mul_body(x, wrk, RoundingMode::None)
            .mul_body(&b1, wrk, RoundingMode::None)
            .sub_body(&b2, wrk, RoundingMode::None)
            .add_body(c, wrk, RoundingMode::None);
        b2 = b1;
        b1 = t;
    }
    let mut y = b1
        .mul_body(x, wrk, RoundingMode::None)
        .sub_body(&b2, wrk, RoundingMode::None)
        .add_body(&coeffs[0], wrk, RoundingMode::None);
    let _ = y.set_precision_body(p, rm);
    y
}

/// Evaluate the Chebyshev expansion of `coeffs` at `x ∈ [a, b]`.
///
/// Maps `x` to `[-1, 1]` and calls [`clenshaw`]. A bad interval or
/// non-finite input is `NaN`.
pub fn chebyshev_eval(
    coeffs: &[ExactNum],
    x: &ExactNum,
    a: &ExactNum,
    b: &ExactNum,
    p: usize,
    rm: RoundingMode,
) -> ExactNum {
    if !crate::defs::precision_in_range(p) {
        return crate::defs::Refuse::refused();
    }
    chebyshev_eval_body(coeffs, x, a, b, p, rm)
}

/// Body of [`chebyshev_eval`]: the same computation without the ceiling check, for the kernels at
/// working widths up to `MAX_INTERNAL_WORKING_WIDTH`.
pub(crate) fn chebyshev_eval_body(
    coeffs: &[ExactNum],
    x: &ExactNum,
    a: &ExactNum,
    b: &ExactNum,
    p: usize,
    rm: RoundingMode,
) -> ExactNum {
    match map_to_unit(x, a, b, p, rm) {
        Some(t) => clenshaw_body(coeffs, &t, p, rm),
        None => ExactNum::nan(Some(Error::InvalidArgument)),
    }
}

/// ℓ¹ tail `Σ_{k≥1} |c_k|` at precision `p`.
///
/// On `[-1, 1]`, `|T_k| ≤ 1`, so this bounds `|Σ c_k T_k(x) - c_0|`.
/// Empty or a single coefficient is zero.
pub fn chebyshev_error_bound(coeffs: &[ExactNum], p: usize) -> ExactNum {
    if !crate::defs::precision_in_range(p) {
        return crate::defs::Refuse::refused();
    }
    chebyshev_error_bound_body(coeffs, p)
}

/// Body of [`chebyshev_error_bound`]: the same computation without the ceiling check, for the kernels at
/// working widths up to `MAX_INTERNAL_WORKING_WIDTH`.
pub(crate) fn chebyshev_error_bound_body(coeffs: &[ExactNum], p: usize) -> ExactNum {
    let mut acc = ExactNum::new_body(p);
    for c in coeffs.iter().skip(1) {
        acc = if c.is_negative() {
            acc.sub_body(c, p, RoundingMode::ToEven)
        } else {
            acc.add_body(c, p, RoundingMode::ToEven)
        };
    }
    acc
}

/// Direct `Σ c_k T_k(x)` via the three-term recurrence (test / comparison).
#[cfg(test)]
fn chebyshev_sum_direct(
    coeffs: &[ExactNum],
    c0: ExactNum,
    mk_x: impl Fn() -> ExactNum,
    p: usize,
    rm: RoundingMode,
) -> ExactNum {
    if coeffs.is_empty() {
        return ExactNum::new(p);
    }
    let wrk = work_p(p);
    let one = ExactNum::from_u8(1, wrk);
    let mut t_prev = one;
    let mut acc = c0;
    let _ = acc.set_precision(wrk, RoundingMode::None);
    if coeffs.len() == 1 {
        let _ = acc.set_precision(p, rm);
        return acc;
    }
    let mut t_cur = mk_x();
    let _ = t_cur.set_precision(wrk, RoundingMode::None);
    acc = acc.add(
        &ExactNum::mul_ref(&coeffs[1], &t_cur, wrk, RoundingMode::None),
        wrk,
        RoundingMode::None,
    );
    for c in coeffs.iter().skip(2) {
        let t_next = ExactNum::from_u8(2, wrk)
            .mul(&mk_x(), wrk, RoundingMode::None)
            .mul(&t_cur, wrk, RoundingMode::None)
            .sub(&t_prev, wrk, RoundingMode::None);
        acc = acc.add(
            &ExactNum::mul_ref(c, &t_next, wrk, RoundingMode::None),
            wrk,
            RoundingMode::None,
        );
        t_prev = t_cur;
        t_cur = t_next;
    }
    let _ = acc.set_precision(p, rm);
    acc
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::Consts;

    /// Plan gold: 20-term `exp` on `[-1, 1]`.
    const CHEBYSHEV_EXP_TERMS: usize = 20;
    /// Plan gold: error smaller than `10^{-15}`.
    const CHEBYSHEV_EXP_ERR_DIGITS: i64 = 15;

    fn gold_p() -> (usize, RoundingMode) {
        (256, RoundingMode::ToEven)
    }

    #[test]
    fn chebyshev_exp_nodes_clenshaw() -> Result<(), crate::Error> {
        let (p, rm) = gold_p();
        let mut cc = Consts::new()?;
        let a = ExactNum::from_i64(-1, p);
        let b = ExactNum::from_u8(1, p);
        let coeffs = chebyshev_coeffs(
            |x, p, rm, cc| x.exp(p, rm, cc),
            CHEBYSHEV_EXP_TERMS,
            ExactNum::from_i64(-1, p),
            &b,
            p,
            rm,
            &mut cc,
        )?;
        assert_eq!(coeffs.len(), CHEBYSHEV_EXP_TERMS);

        let ten = ExactNum::from_u8(10, p);
        let tol = ExactNum::from_u8(1, p).div(&ten.powsi(CHEBYSHEV_EXP_ERR_DIGITS, p, rm), p, rm);
        for &xi in &[-1i64, 0, 1] {
            let x = ExactNum::from_i64(xi, p);
            let approx = chebyshev_eval(&coeffs, &x, &a, &b, p, rm);
            let exact = x.exp(p, rm, &mut cc);
            let err = approx.sub(&exact, p, rm).abs();
            assert!(
                err.is_zero() || err.compare(&tol) == Some(-1),
                "exp({}) error not < 10^{{-15}}",
                xi
            );
        }

        let node_slack = ExactNum::from_u8(1, p).ldexp(
            -((p as crate::Exponent) - (crate::WORD_BIT_SIZE as crate::Exponent)),
            p,
            rm,
        );
        for k in 0..CHEBYSHEV_EXP_TERMS {
            let t = unit_node(k, CHEBYSHEV_EXP_TERMS, p, rm, &mut cc);
            let (mid, half) = unit_map(ExactNum::from_i64(-1, p), &b, p, rm);
            let x = map_from_unit(&t, &mid, &half, p, rm);
            let approx = chebyshev_eval(&coeffs, &x, &a, &b, p, rm);
            let exact = x.exp(p, rm, &mut cc);
            let err = approx.sub(&exact, p, rm).abs();
            assert!(
                err.is_zero() || err.compare(&node_slack) == Some(-1),
                "node {k} interpolant farther than a working word from exp"
            );
        }

        const IDENTITY_NODES: usize = 4;
        let id_c = chebyshev_coeffs(
            |x, _p, _rm, _cc| x.clone(),
            IDENTITY_NODES,
            ExactNum::from_i64(-1, p),
            &b,
            p,
            rm,
            &mut cc,
        )?;
        let one = ExactNum::from_u8(1, p);
        assert_eq!(id_c[1].compare(&one), Some(0));
        for k in 0..IDENTITY_NODES {
            let t = unit_node(k, IDENTITY_NODES, p, rm, &mut cc);
            let (mid, half) = unit_map(ExactNum::from_i64(-1, p), &b, p, rm);
            let x = map_from_unit(&t, &mid, &half, p, rm);
            let approx = chebyshev_eval(&id_c, &x, &a, &b, p, rm);
            let err = approx.sub(&x, p, rm).abs();
            assert!(
                err.is_zero() || err.compare(&node_slack) == Some(-1),
                "identity node {k} farther than a working word from x"
            );
        }

        let c = [ExactNum::from_u8(1, p), ExactNum::from_u8(2, p), ExactNum::from_u8(3, p)];
        let half = ExactNum::from_u8(1, p).div(&ExactNum::from_u8(2, p), p, rm);
        let via_clenshaw = clenshaw(&c, &half, p, rm);
        let via_direct = chebyshev_sum_direct(
            &c,
            ExactNum::from_u8(1, p),
            || ExactNum::from_u8(1, p).div(&ExactNum::from_u8(2, p), p, rm),
            p,
            rm,
        );
        assert_eq!(via_clenshaw.compare(&half), Some(0));
        assert_eq!(via_direct.compare(&half), Some(0));
        assert_eq!(via_clenshaw.compare(&via_direct), Some(0));

        assert!(
            chebyshev_coeffs(|x, p, rm, cc| x.exp(p, rm, cc), 0, a, &b, p, rm, &mut cc)
                == Err(crate::Error::InvalidArgument)
        );
        // Past the old 256-coefficient refusal (the removed CHEBYSHEV_MAX_DEGREE).
        let big = chebyshev_coeffs(
            |_x, p, _rm, _cc| ExactNum::from_u8(1, p),
            257,
            ExactNum::from_i64(-1, p),
            &b,
            p,
            rm,
            &mut cc,
        );
        assert_eq!(big.as_ref().map(|c| c.len()), Ok(257));
        assert!(chebyshev_error_bound(&c, p).compare(&ExactNum::from_u8(5, p)) == Some(0));
        Ok(())
    }

    /// Dest widths that cannot reserve a mantissa must be Err(MemoryAllocation),
    /// not typeless None (P20). n=0 / a bad interval are InvalidArgument.
    #[test]
    fn zf_chebyshev_coeffs_dest_above_the_ceiling() -> Result<(), String> {
        let mut cc = Consts::new().map_err(|e| format!("Consts: {e:?}"))?;
        let a = ExactNum::from_i64(-1, 64);
        let b = ExactNum::from_u8(1, 64);
        let f = |x: &ExactNum, p: usize, rm: RoundingMode, c: &mut Consts| x.exp(p, rm, c);
        let limit = crate::test_time::budget(std::time::Duration::from_secs(2))?;
        for p in [crate::defs::MAX_PRECISION + 1, (1usize << 32) - 1, 1usize << 32, usize::MAX] {
            // The call runs in a worker and the test waits for it with a deadline. Without the door the call computes
            // 30 nodes at more than 2^24 bits and does not return, so a check made after the call (a timing assert on
            // its elapsed time) would hang the test binary instead of failing. A worker that misses the deadline is left
            // to die with the test process.
            let (tx, rx) = std::sync::mpsc::channel();
            std::thread::spawn(move || {
                let a = ExactNum::from_i64(-1, 64);
                let b = ExactNum::from_u8(1, 64);
                let r = Consts::new().and_then(|mut c| {
                    chebyshev_coeffs(f, 30, a, &b, p, RoundingMode::ToEven, &mut c)
                });
                tx.send(r).ok();
            });
            let r = crate::test_time::wait_row(&rx, limit).map_err(|w| {
                format!("chebyshev_coeffs dest {p}: no answer before the deadline ({w:?}); the door did not refuse")
            })?;
            assert_eq!(
                r.as_ref().err(),
                Some(&crate::Error::InvalidArgument),
                "chebyshev_coeffs dest {p} got {r:?}"
            );
        }
        assert_eq!(
            chebyshev_coeffs(f, 0, a, &b, 64, RoundingMode::ToEven, &mut cc).err(),
            Some(crate::Error::InvalidArgument)
        );
        let bad = ExactNum::from_i64(-1, 64);
        // a == b is not a strict interval
        assert_eq!(
            chebyshev_coeffs(
                f,
                4,
                ExactNum::from_i64(-1, 64),
                &bad,
                64,
                RoundingMode::ToEven,
                &mut cc
            )
            .err(),
            Some(crate::Error::InvalidArgument)
        );
        Ok(())
    }
}
