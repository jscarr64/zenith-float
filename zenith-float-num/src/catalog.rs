//! Additive catalog specials on [`ExactNum`]: Scorer, Kelvin, Struve, Anger–Weber,
//! Clausen, Barnes \(G\), polygamma / Hurwitz, inverse Jacobi, \({}_pF_q\), Lambert \(W\),
//! and the polylogarithm. SoftFloat only (integer limbs; no IEEE arithmetic).
//!
//! Meijer \(G\), Fox \(H\), and Heun live in `heun_fox`.

use crate::common::util::{bump_prec_retry, invert_rm_for_sign};
use crate::defs::WORD_BIT_SIZE;
use crate::heun_fox::MeijerParams;
use crate::Consts;
use crate::Error;
use crate::ExactComplex;
use crate::ExactNum;
use crate::RoundingMode;
use alloc::vec::Vec;
use core::ops::Neg;

#[path = "catalog_aws.rs"]
mod catalog_aws;
#[path = "kelvin_debye.rs"]
mod kelvin_debye;

pub(crate) fn work_p(p: usize) -> usize {
    p.saturating_add(WORD_BIT_SIZE.saturating_mul(2))
}

/// Destination width: the requested precision rounded up to a whole word.
pub(crate) fn word_p(p: usize) -> usize {
    let w = WORD_BIT_SIZE.max(1);
    p.div_ceil(w).saturating_mul(w)
}

pub(crate) fn cat_nan() -> ExactNum {
    ExactNum::nan(Some(Error::InvalidArgument))
}

pub(crate) fn finite(x: &ExactNum) -> bool {
    !x.is_nan() && !x.is_inf()
}

pub(crate) fn finish(mut y: ExactNum, p: usize, rm: RoundingMode) -> ExactNum {
    let _ = y.set_precision_body(word_p(p), rm);
    y
}

/// [`finish`] of a borrowed value: the rounded result is written straight from `y`.
pub(crate) fn finish_ref(y: &ExactNum, p: usize, rm: RoundingMode) -> ExactNum {
    y.rounded_to(word_p(p), rm)
}

/// Absolute residual below `2^{-(word width + 4)}`.
fn under_word(err: &ExactNum, p: usize) -> bool {
    let guard = (word_p(p) as i64).saturating_add(4);
    err.is_zero() || err.exponent().is_some_and(|e| e + guard < 0)
}

/// Residual below `2^{-(word width + 4)}` relative to `sum`.
fn under_word_rel(term: &ExactNum, sum: &ExactNum, p: usize) -> bool {
    let guard = (word_p(p) as i64).saturating_add(4);
    let rel = sum.exponent().unwrap_or(0);
    term.is_zero() || term.exponent().is_some_and(|e| e + guard < rel)
}

fn even_bernoulli_ext(n: usize, p: usize) -> Vec<ExactNum> {
    // The shared exact cache (O(K²) additions once) rather than a fresh O(K²) multiply triangle per call.
    let got = crate::ops::special::with_even_bernoulli(n, p, |v| {
        v.iter()
            .map(|b| b.clone().map(ExactNum::from))
            .collect::<Result<Vec<_>, _>>()
    });
    match got {
        Ok(v) => v,
        Err(e) => (0..n).map(|_| ExactNum::nan(Some(e))).collect(),
    }
}

fn factorial_n(n: usize, p: usize) -> ExactNum {
    let mut acc = ExactNum::from_u8_body(1, p);
    for k in 2..=n {
        acc = acc.mul_body(&ExactNum::from_u64_body(k as u64, p), p, RoundingMode::None);
    }
    acc
}

/// Positive integer value of `x` when it is an exact integer in `1..=u64::MAX`.
fn positive_int_u64(x: &ExactNum) -> Option<u64> {
    if !x.is_int() || !x.is_positive() {
        return None;
    }
    x.to_u64(RoundingMode::None).ok()
}

pub(crate) fn small_int(x: &ExactNum, p: usize, lo: i32, hi: i32) -> Option<i32> {
    if !x.is_int() {
        return None;
    }
    (lo..=hi).find(|&n| x.compare(&ExactNum::from_i32_body(n, p)) == Some(0))
}

/// `x` is 0, -1, -2, ... (any size).
fn nonpositive_int(x: &ExactNum) -> bool {
    x.is_int() && (x.is_zero() || x.is_negative())
}

/// Upper bound (64-bit, rounded up) on `|x|`.
fn abs_up(x: &ExactNum) -> ExactNum {
    let mut y = x.abs_ref();
    let _ = y.set_precision_body(64, RoundingMode::Up);
    y
}

/// DLMF 16.2.5: `{}_1F_0(a;;z) = (1-z)^{-a}` on the principal branch.
///
/// The real API refuses when `1-z < 0` and `a` is not an integer (the value is not real).
fn pfq_1f0(z: &ExactNum, a: &ExactNum, p: usize, cc: &mut Consts) -> ExactNum {
    let wrk = work_p(p).saturating_add(WORD_BIT_SIZE);
    let n = RoundingMode::None;
    let one = ExactNum::from_u8_body(1, wrk);
    let w = wrk
        .max(z.precision().unwrap_or(0))
        .max(a.precision().unwrap_or(0))
        .saturating_add(WORD_BIT_SIZE);
    let omz = ExactNum::sub_ref_body(&one, z, w, n);
    if !finite(&omz) || omz.is_zero() {
        return cat_nan();
    }
    if omz.is_negative() && !a.is_int() {
        return cat_nan();
    }
    let v = omz.pow_body(&a.neg_via_mul(), wrk, n, cc);
    if finite(&v) {
        v
    } else {
        cat_nan()
    }
}

/// DLMF 16.18.1: F(a;b;z) = ΠΓ(b)/ΠΓ(a) · G(-z | 1-a; ; 0; 1-b).
/// For p = q+1, |z| > 1, the type-2 G residue series is in 1/z, inside the disk.
/// Negative G arguments (the cut z > 1) are refused unless every power is integer.
/// Real \({}_2F_1(a_0, a_1; c; z)\) at `z = ±1`, nonterminating, `c` not a pole.
///
/// - `z = −1`: Pfaff (DLMF 15.8.1), `2^{−a_0} ₂F₁(a_0, c−a_1; c; 1/2)`, a convergent
///   series, so the analytic value is computed whether or not the series at −1 converges.
/// - `z = 1`, `s = c − a_0 − a_1 > 0`: Gauss (DLMF 15.4.20),
///   `Γ(c)Γ(s)/(Γ(c−a_0)Γ(c−a_1))`, with a pole of a denominator Γ giving exactly 0.
/// - `z = 1`, `s ≤ 0`: the series diverges to ±∞ with the sign of
///   `Γ(c)/(Γ(a_0)Γ(a_1))`, the sign of its terms for large `k` (Jeff's ruling: mpmath's
///   ±Inf). An exact infinity, as for a pole.
fn hyp2f1_unit(z: &ExactNum, a: &[ExactNum], c: &ExactNum, p: usize, cc: &mut Consts) -> ExactNum {
    let wrk = work_p(p).saturating_add(WORD_BIT_SIZE);
    let n = RoundingMode::None;
    let wide = |x: &ExactNum| x.precision().unwrap_or(0).max(wrk) + WORD_BIT_SIZE;
    if z.is_negative() {
        let cma1 = ExactNum::sub_ref_body(c, &a[1], wide(c).max(wide(&a[1])) + 64, n);
        let half = ExactNum::from_u8_body(1, wrk).ldexp_body(-1, wrk, n);
        let f = pfq_series(&half, &[a[0].clone(), cma1], core::slice::from_ref(c), wrk);
        if !finite(&f) {
            return cat_nan();
        }
        let ln2 = ExactNum::from_u8_body(2, wrk).ln_body(wrk, n, cc);
        let scale = ExactNum::mul_ref_body(&a[0], &ln2, wrk, n)
            .neg()
            .exp_body(wrk, n, cc);
        return f.mul_body(&scale, wrk, n);
    }
    let w = wide(c).max(wide(&a[0])).max(wide(&a[1])) + 64;
    let cma0 = ExactNum::sub_ref_body(c, &a[0], w, n);
    let cma1 = ExactNum::sub_ref_body(c, &a[1], w, n);
    let s = ExactNum::sub_ref_body(&cma0, &a[1], w, n);
    if s.is_zero() || s.is_negative() {
        let g = c
            .gamma_body(wrk, n, cc)
            .div_body(&a[0].gamma_body(wrk, n, cc), wrk, n)
            .div_body(&a[1].gamma_body(wrk, n, cc), wrk, n);
        if !finite(&g) || g.is_zero() {
            return cat_nan();
        }
        return if g.is_negative() { crate::ext::INF_NEG } else { crate::ext::INF_POS };
    }
    if nonpositive_int(&cma0) || nonpositive_int(&cma1) {
        return ExactNum::new_body(wrk);
    }
    let v = c
        .gamma_body(wrk, n, cc)
        .mul_body(&s.gamma_body(wrk, n, cc), wrk, n)
        .div_body(&cma0.gamma_body(wrk, n, cc), wrk, n)
        .div_body(&cma1.gamma_body(wrk, n, cc), wrk, n);
    if finite(&v) {
        v
    } else {
        cat_nan()
    }
}

fn pfq_continued(
    z: &ExactNum,
    a: &[ExactNum],
    b: &[ExactNum],
    p: usize,
    cc: &mut Consts,
) -> ExactNum {
    let wrk = work_p(p).saturating_add(WORD_BIT_SIZE);
    let n = RoundingMode::None;
    let one = ExactNum::from_u8_body(1, wrk);
    let an: Vec<ExactNum> = a
        .iter()
        .map(|x| ExactNum::sub_ref_body(&one, x, wrk, n))
        .collect();
    let bq: Vec<ExactNum> = b
        .iter()
        .map(|x| ExactNum::sub_ref_body(&one, x, wrk, n))
        .collect();
    let mz = z.neg_ref();
    let g = mz.meijer_g_body(
        MeijerParams {
            an: &an,
            ap: &[],
            bm: &[ExactNum::new_body(wrk)],
            bq: &bq,
        },
        wrk,
        n,
        cc,
    );
    if !finite(&g) {
        return cat_nan();
    }
    let mut c = one;
    for x in b {
        c = c.mul_body(&x.gamma_body(wrk, n, cc), wrk, n);
    }
    for x in a {
        c = c.div_body(&x.gamma_body(wrk, n, cc), wrk, n);
    }
    let v = c.mul_body(&g, wrk, n);
    if finite(&v) {
        v
    } else {
        cat_nan()
    }
}

/// Direct \({}_pF_q\) series with a proven truncation bound and working precision
/// raised until rounding error is below the result (Ziv on the cancellation).
///
/// No term cap (ZF-39, ZF-73): after the index `K` exceeds every `|b_j|`, the term ratio
/// `|z| Π|K+a_j| / ((K+1) Π|K+b_j|)` is bounded for all later `k` by
/// `B(K) = |z| Π pair(K)`, where each `(K+|a_j|)/(K-|b_j|)` (and `(K+|a_0|)/(K+1)`,
/// taken as at least 1) does not increase. Once `B(K) < 1` the tail is at most
/// `|t_K| B/(1-B)`. Accumulated rounding is at most `(n+1) 2^{e_max - wrk + 2}`. When
/// that plus the tail is not `2^{-(p+8)}` relative to the sum, the sum is redone wider.
/// Callers make the series convergent: `p <= q`, or `p = q+1` with `|z| < 1`, or a
/// terminating parameter.
fn pfq_series(z: &ExactNum, a: &[ExactNum], b: &[ExactNum], p: usize) -> ExactNum {
    let lo = RoundingMode::Down;
    let up = RoundingMode::Up;
    let n = RoundingMode::None;
    let az = abs_up(z);
    let aa: Vec<ExactNum> = a.iter().map(abs_up).collect();
    let ab: Vec<ExactNum> = b.iter().map(abs_up).collect();
    let zero64 = ExactNum::new_body(64);
    let bmax = ab
        .iter()
        .fold(&zero64, |m, x| if x.compare(m) == Some(1) { x } else { m });
    // For p = q+1 one a pairs with (K+1) (the largest |a|); the rest pair with b's.
    let pair_first = a.len() == b.len() + 1;
    let mut wrk = work_p(p);
    let one_lp = ExactNum::from_u8_body(1, 64);
    loop {
        let mut term = ExactNum::from_u8_body(1, wrk);
        let mut sum = ExactNum::from_u8_body(1, wrk);
        let mut emax: i128 = 1;
        let mut nterms: u64 = 1;
        let mut km1 = ExactNum::new_body(128); // k - 1, exact
        let tail: ExactNum;
        loop {
            let kf = ExactNum::add_ref_body(&km1, &ExactNum::from_u8_body(1, 128), 128, n);
            let mut num = ExactNum::from_u8_body(1, wrk);
            for aj in a {
                num = num.mul_body(&ExactNum::add_ref_body(&km1, aj, wrk, n), wrk, n);
            }
            let mut den = kf.rounded_to(wrk, n);
            for bj in b {
                den = den.mul_body(&ExactNum::add_ref_body(&km1, bj, wrk, n), wrk, n);
            }
            term = term
                .mul_body(&num, wrk, n)
                .div_body(&den, wrk, n)
                .mul_body(z, wrk, n);
            km1 = kf;
            if term.is_zero() {
                tail = ExactNum::new_body(64);
                break;
            }
            if !finite(&term) {
                return cat_nan();
            }
            sum = sum.add_body(&term, wrk, n);
            nterms = nterms.saturating_add(1);
            if let Some(e) = term.exponent() {
                emax = emax.max(i128::from(e));
            }
            // Ratio bound for every step after this index K = km1 (= k).
            let kk = &km1;
            if kk.compare(&ExactNum::add_ref_body(bmax, &one_lp, 64, up)) != Some(1) {
                continue;
            }
            let mut bound = az.clone();
            if pair_first {
                // Largest |a| pairs with K+1.
                let mut idx = 0usize;
                for (i, x) in aa.iter().enumerate() {
                    if x.compare(&aa[idx]) == Some(1) {
                        idx = i;
                    }
                }
                let f = ExactNum::add_ref_body(kk, &aa[idx], 64, up).div_body(
                    &ExactNum::add_ref_body(kk, &one_lp, 64, lo),
                    64,
                    up,
                );
                bound = bound.mul_body(
                    if f.compare(&one_lp) == Some(1) { &f } else { &one_lp },
                    64,
                    up,
                );
                let rest = aa
                    .iter()
                    .enumerate()
                    .filter(|(i, _)| *i != idx)
                    .map(|(_, x)| x);
                for (x, y) in rest.zip(ab.iter()) {
                    let f = ExactNum::add_ref_body(kk, x, 64, up).div_body(
                        &ExactNum::sub_ref_body(kk, y, 64, lo),
                        64,
                        up,
                    );
                    bound = bound.mul_body(&f, 64, up);
                }
            } else {
                // p <= q: pair a_j with b_j, then (K+1) and the remaining b's divide.
                for (j, y) in ab.iter().enumerate() {
                    let d = ExactNum::sub_ref_body(kk, y, 64, lo);
                    let f = match aa.get(j) {
                        Some(x) => ExactNum::add_ref_body(kk, x, 64, up).div_body(&d, 64, up),
                        None => ExactNum::div_ref_body(&one_lp, &d, 64, up),
                    };
                    bound = bound.mul_body(&f, 64, up);
                }
                bound = bound.div_body(&ExactNum::add_ref_body(kk, &one_lp, 64, lo), 64, up);
            }
            if bound.compare(&one_lp) == Some(-1) {
                // tail <= |t| B/(1-B)
                let gap = ExactNum::sub_ref_body(&one_lp, &bound, 64, lo);
                let t = abs_up(&term)
                    .mul_body(&bound, 64, up)
                    .div_body(&gap, 64, up);
                let lim = sum.exponent().map(|e| i128::from(e) - p as i128 - 16);
                let small = t.is_zero()
                    || match (t.exponent(), lim) {
                        (Some(te), Some(l)) => i128::from(te) < l,
                        _ => false,
                    };
                if small {
                    tail = t;
                    break;
                }
            }
        }
        if sum.is_zero() {
            return sum;
        }
        let es = i128::from(sum.exponent().unwrap_or(0));
        // log2(nterms + 1) <= 64
        let ln = 64 - i128::from((nterms.saturating_add(1)).leading_zeros());
        let round_e = emax - wrk as i128 + 2 + ln;
        let tail_e = tail.exponent().map(i128::from).unwrap_or(i128::MIN / 2);
        let need = es - p as i128 - 8;
        if round_e < need && (tail.is_zero() || tail_e < need) {
            return sum;
        }
        let deficit = (round_e - need).max(0) as usize;
        let next = wrk.saturating_add(deficit).saturating_add(WORD_BIT_SIZE);
        wrk = next.max(wrk.saturating_add(wrk / 2));
    }
}

/// \(\zeta(2k)=(-1)^{k-1}B_{2k}(2\pi)^{2k}/(2\,(2k)!)\).
fn zeta_even(k: usize, p: usize, cc: &mut Consts) -> ExactNum {
    if k == 0 {
        return cat_nan();
    }
    let bs = even_bernoulli_ext(k, p);
    let b = &bs[k - 1];
    let pi = cc.pi_body(p, RoundingMode::None);
    let two = ExactNum::from_u8_body(2, p);
    let two_pi = ExactNum::from_u8_body(2, p).mul_body(&pi, p, RoundingMode::None);
    let mut pow = ExactNum::from_u8_body(1, p);
    for _ in 0..(2 * k) {
        pow = pow.mul_body(&two_pi, p, RoundingMode::None);
    }
    let den = two.mul_body(&factorial_n(2 * k, p), p, RoundingMode::None);
    let mut z = pow
        .mul_body(b, p, RoundingMode::None)
        .div_body(&den, p, RoundingMode::None);
    if k.is_multiple_of(2) {
        z = z.neg();
    }
    z
}

/// Front length \(N\) and Bernoulli count \(M\) for [`hurwitz_em`] (any \(a\ge0\)),
/// from the remainder ratio \(r_M\) evaluated with upward rounding, \(2\pi\ge 6\)
/// and \(N+a\ge N\). \(N\) doubles when the terms of \(r_M\) start growing first.
fn hurwitz_em_lengths(s: u64, p: usize) -> Option<(usize, usize)> {
    let up = RoundingMode::Up;
    let target = i64::try_from(p).ok()?.checked_add(8)?;
    let mut n_front = (16 + p / 4).max(24);
    while n_front <= (1 << 28) {
        let den = ExactNum::from_u64_body(6 * n_front as u64, 64);
        let mut prod =
            ExactNum::from_u64_body(s - 1, 64).mul_body(&ExactNum::from_u8_body(4, 64), 64, up);
        let mut m = 0usize;
        loop {
            let i = 2 * m as u64;
            let f0 = ExactNum::from_u64_body(s.checked_add(i)?, 64);
            let f1 = ExactNum::from_u64_body(s.checked_add(i + 1)?, 64);
            if !matches!(f1.compare(&den), Some(c) if c < 0) {
                break;
            }
            prod = prod
                .mul_body(&f0, 64, up)
                .div_body(&den, 64, up)
                .mul_body(&f1, 64, up)
                .div_body(&den, 64, up);
            m += 1;
            let r = ExactNum::div_ref_body(
                &prod,
                &ExactNum::from_u64_body(s.checked_add(2 * m as u64 - 1)?, 64),
                64,
                up,
            );
            if r.is_zero() || r.exponent().is_some_and(|e| e < -target) {
                return Some((n_front, m.max(1)));
            }
        }
        n_front = n_front.saturating_mul(2);
    }
    None
}

/// Euler–Maclaurin for \(\zeta(s,a)=\sum_{k=0}^\infty(k+a)^{-s}\), integer \(s\ge 2\), \(a>0\).
fn hurwitz_em(s: u64, a: &ExactNum, p: usize, cc: &mut Consts) -> ExactNum {
    if s < 2 || !finite(a) || a.is_negative() || a.is_zero() {
        return cat_nan();
    }
    // The former `m_bern = clamp(4, 48)` stopped the Bernoulli tail near 2^-500, so
    // ψ^{(n)} and ζ(s, a) were silently wrong past about 500 bits. The tail length now
    // comes from the remainder bound (Johansson 2015, Thm 1, real s):
    // |R_M| ≤ 4 (s)_{2M} / ((2π)^{2M} (s+2M−1) (N+a)^{s+2M−1}). Against the lower bound
    // ζ(s,a) ≥ (N+a)^{1−s}/(s−1) that is
    // r_M = 4 (s−1)/(s+2M−1) · Π_{i<2M} (s+i)/(2π(N+a)), required below 2^{−p−8}.
    let Some((n_front, m_bern)) = hurwitz_em_lengths(s, p) else {
        return cat_nan();
    };
    let Some(s_i) = i64::try_from(s).ok() else {
        return cat_nan();
    };
    let mut sum = ExactNum::new_body(p);
    for k in 0..n_front {
        let t = ExactNum::from_u64_body(k as u64, p).add_body(a, p, RoundingMode::None);
        let term = ExactNum::from_u8_body(1, p).div_body(
            &t.powsi_body(s_i, p, RoundingMode::None),
            p,
            RoundingMode::None,
        );
        sum = sum.add_body(&term, p, RoundingMode::None);
    }
    let n_a = ExactNum::from_u64_body(n_front as u64, p).add_body(a, p, RoundingMode::None);
    let sm1 = ExactNum::from_u64_body(s - 1, p);
    let tail_int = ExactNum::from_u8_body(1, p).div_body(
        &n_a.powsi_body(s_i - 1, p, RoundingMode::None)
            .mul_body(&sm1, p, RoundingMode::None),
        p,
        RoundingMode::None,
    );
    let half =
        ExactNum::from_u8_body(1, p).div_body(&ExactNum::from_u8_body(2, p), p, RoundingMode::None);
    let tail_half = half.div_body(
        &n_a.powsi_body(s_i, p, RoundingMode::None),
        p,
        RoundingMode::None,
    );
    sum =
        sum.add_body(&tail_int, p, RoundingMode::None)
            .add_body(&tail_half, p, RoundingMode::None);
    let bs = even_bernoulli_ext(m_bern, p);
    // Term j: B_2j (s)_{2j-1} / ((2j)! (N+a)^{s+2j-1}), built incrementally (the former
    // per-j rising product, factorial and power were O(M^2) multiplies).
    let nr = RoundingMode::None;
    let inv_na = ExactNum::from_u8_body(1, p).div_body(&n_a, p, nr);
    let inv_na2 = ExactNum::mul_ref_body(&inv_na, &inv_na, p, nr);
    let mut coef = ExactNum::from_u64_body(s, p).div_body(&ExactNum::from_u8_body(2, p), p, nr);
    let Some(sp1) = s_i.checked_add(1) else {
        return cat_nan();
    };
    let mut inv_pow = inv_na.powsi_body(sp1, p, nr);
    for j in 1..=m_bern {
        if j > 1 {
            let j2 = 2 * j as u64;
            // (s+2j-3)(s+2j-2) as ExactNum, so large s cannot overflow u64.
            let t0 =
                ExactNum::from_u64_body(s, p).add_body(&ExactNum::from_u64_body(j2 - 3, p), p, nr);
            let t1 =
                ExactNum::from_u64_body(s, p).add_body(&ExactNum::from_u64_body(j2 - 2, p), p, nr);
            coef = coef.mul_body(&t0.mul_body(&t1, p, nr), p, nr).div_body(
                &ExactNum::from_u64_body((j2 - 1) * j2, p),
                p,
                nr,
            );
            inv_pow = inv_pow.mul_body(&inv_na2, p, nr);
        }
        let term = ExactNum::mul_ref_body(&bs[j - 1], &coef, p, nr).mul_body(&inv_pow, p, nr);
        sum = sum.add_body(&term, p, nr);
    }
    let _ = cc;
    sum
}

/// \(m\)-th derivative of \(\ln x/x^2\) at `x` (Leibniz).
#[cfg(test)]
fn zeta_prime_2(p: usize, cc: &mut Consts) -> ExactNum {
    // Euler–Maclaurin for Σ ln(n)/n² = −ζ'(2). The former 36-term / N≤256 caps left an
    // error around 2^-440, corrupting ln A and Barnes G at high precision.
    // d^m(ln x/x²) = (−1)^m (m+1)! x^(−m−2) [ln x − H_{m+1} + 1].
    let nr = RoundingMode::None;
    let n_front = (p + 64).div_ceil(2).max(48);
    let mut sum = ExactNum::new(p);
    for n in 2..=n_front {
        let nf = ExactNum::from_u64(n as u64, p);
        let term = nf.ln(p, nr, cc).div(&nf.sqr(p, nr), p, nr);
        sum = sum.add(&term, p, nr);
    }
    let n = ExactNum::from_u64((n_front + 1) as u64, p);
    let ln = n.ln(p, nr, cc);
    let one = ExactNum::from_u8(1, p);
    let invn = ExactNum::from_u8(1, p).div(&n, p, nr);
    let invn2 = invn.sqr(p, nr);
    let integral = ExactNum::add_ref(&one, &ln, p, nr).mul(&invn, p, nr);
    let mid = ExactNum::mul_ref(&ln, &invn2, p, nr).ldexp(-1, p, nr);
    sum = sum.add(&integral, p, nr).add(&mid, p, nr);
    let mut bs: Vec<ExactNum> = Vec::new();
    let mut invpower = invn;
    let mut h = ExactNum::from_u8(1, p);
    let mut j = 1usize;
    let mut last: Option<crate::Exponent> = None;
    loop {
        if j > bs.len() {
            bs = even_bernoulli_ext((2 * j).max(32), p);
        }
        // H_{2j}: previous h is H_{2j−2} (H_1 on the first step).
        if j > 1 {
            h = h.add(
                &ExactNum::from_u8(1, p).div(&ExactNum::from_u64((2 * j - 1) as u64, p), p, nr),
                p,
                nr,
            );
        }
        h = h.add(
            &ExactNum::from_u8(1, p).div(&ExactNum::from_u64((2 * j) as u64, p), p, nr),
            p,
            nr,
        );
        invpower = invpower.mul(&invn2, p, nr);
        let term = ExactNum::sub_ref(&ln, &h, p, nr)
            .add(&one, p, nr)
            .mul(&bs[j - 1], p, nr)
            .mul(&invpower, p, nr);
        if term.is_nan() {
            return term;
        }
        let et = term.exponent().unwrap_or(0);
        sum = sum.add(&term, p, nr);
        if term.is_zero() || et < -(p as crate::Exponent) - 16 {
            return sum.neg();
        }
        if matches!(last, Some(l) if et > l) {
            return cat_nan();
        }
        last = Some(et);
        j += 1;
    }
}

/// \(\ln A = (\gamma+\ln(2\pi))/12 - \zeta'(2)/(2\pi^2)\).
/// A constant at `p` bits from a shared cache holding the widest value computed so far.
fn cached_const(
    #[cfg(feature = "std")] slot: &std::sync::RwLock<Option<ExactNum>>,
    p: usize,
    cc: &mut Consts,
    f: fn(usize, &mut Consts) -> ExactNum,
) -> ExactNum {
    let round = |mut r: ExactNum| {
        let _ = r.set_precision_body(p, RoundingMode::ToEven);
        r
    };
    #[cfg(feature = "std")]
    {
        if let Ok(g) = slot.read() {
            if let Some(v) = g
                .as_ref()
                .filter(|v| v.precision().unwrap_or(0) >= p + WORD_BIT_SIZE)
            {
                return v.rounded_to(p, RoundingMode::ToEven);
            }
        }
        let v = f(p + WORD_BIT_SIZE, cc);
        if !v.is_nan() {
            if let Ok(mut g) = slot.write() {
                *g = Some(v.clone());
            }
        }
        round(v)
    }
    #[cfg(not(feature = "std"))]
    round(f(p + WORD_BIT_SIZE, cc))
}

#[cfg(feature = "std")]
#[cfg(test)]
static LN_GLAISHER: std::sync::RwLock<Option<ExactNum>> = std::sync::RwLock::new(None);
#[cfg(feature = "std")]
static ZETA3: std::sync::RwLock<Option<ExactNum>> = std::sync::RwLock::new(None);

/// ln A at `p` bits (ζ'(2) costs about p/2 logarithms; Barnes G would pay it on every call).
#[cfg(test)]
fn ln_glaisher(p: usize, cc: &mut Consts) -> ExactNum {
    cached_const(
        #[cfg(feature = "std")]
        &LN_GLAISHER,
        p,
        cc,
        ln_glaisher_uncached,
    )
}

/// ζ(3) at `p` bits (Clausen Cl3 needs it on every call).
fn zeta3(p: usize, cc: &mut Consts) -> ExactNum {
    cached_const(
        #[cfg(feature = "std")]
        &ZETA3,
        p,
        cc,
        |q, c| ExactNum::from_u8_body(3, q).riemann_zeta_body(q, RoundingMode::None, c),
    )
}

#[cfg(test)]
fn ln_glaisher_uncached(p: usize, cc: &mut Consts) -> ExactNum {
    let g = cc.euler_gamma(p, RoundingMode::None);
    let two = ExactNum::from_u8(2, p);
    let pi = cc.pi(p, RoundingMode::None);
    let twopi = ExactNum::from_u8(2, p).mul(&pi, p, RoundingMode::None);
    let twelve = ExactNum::from_u32(12, p);
    let a = g
        .add(&twopi.ln(p, RoundingMode::None, cc), p, RoundingMode::None)
        .div(&twelve, p, RoundingMode::None);
    let zp = zeta_prime_2(p, cc);
    let pi2 = pi.sqr(p, RoundingMode::None);
    let b = zp.div(&two.mul(&pi2, p, RoundingMode::None), p, RoundingMode::None);
    a.sub(&b, p, RoundingMode::None)
}

fn reduce_clausen_angle(theta: &ExactNum, p: usize, cc: &mut Consts) -> ExactNum {
    // Use the same exponent-aware π reduction as sin/cos; a p-bit 2π loses all bits of the
    // remainder when the argument's exponent is much larger than p.
    let mut t = theta.rem_pi_body(p, RoundingMode::None, cc);
    let pi = cc.pi_body(p, RoundingMode::None);
    let two_pi = ExactNum::from_u8_body(2, p).mul_body(&pi, p, RoundingMode::None);
    if matches!(t.compare(&pi), Some(c) if c > 0) {
        t = t.sub_body(&two_pi, p, RoundingMode::None);
    } else if matches!(t.compare(&pi.neg()), Some(c) if c < 0) {
        t = t.add_body(&two_pi, p, RoundingMode::None);
    }
    t
}

/// `θ ≡ x (mod 2π)` in `[−π, π]` and `u = π − |θ|`, each to `wrk + 64` bits relative to its own size: the
/// reduction is widened until neither a near-multiple of 2π (θ ≈ 0) nor of π (u ≈ 0) cancels the bits.
/// `None` only when the reduction itself fails (NaN).
fn clausen_reduce(x: &ExactNum, wrk: usize, cc: &mut Consts) -> Option<(ExactNum, ExactNum)> {
    let reduced = x.exponent().is_some_and(|e| e > 1);
    let mut pr = word_p(wrk.saturating_add(128));
    loop {
        let th_red;
        let th: &ExactNum = if reduced {
            th_red = reduce_clausen_angle(x, pr, cc);
            &th_red
        } else {
            x
        };
        if th.is_nan() {
            return None;
        }
        let pi = cc.pi_body(pr, RoundingMode::None);
        let u = pi.sub_body(&th.abs_ref(), pr, RoundingMode::None);
        let small = |v: &ExactNum| -> Option<usize> {
            if v.is_zero() {
                None
            } else {
                Some(v.exponent().unwrap_or(0).min(0).unsigned_abs() as usize)
            }
        };
        let lost = match (if reduced { small(th) } else { Some(0) }, small(&u)) {
            (Some(a), Some(b)) => Some(a.max(b)),
            _ => None,
        };
        match lost {
            Some(l) if pr >= wrk.saturating_add(128).saturating_add(l) => {
                let th = th.rounded_to(word_p(wrk.saturating_add(64)), RoundingMode::None);
                let mut u = u;
                let _ = u.set_precision_body(word_p(wrk.saturating_add(64)), RoundingMode::None);
                return Some((th, u));
            }
            Some(l) => pr = word_p(wrk.saturating_add(128).saturating_add(l)),
            None => pr = word_p(pr.saturating_mul(2)),
        }
    }
}

/// Largest integer `n ≤ cap` with `n ≤ x`. `None` when `x` is not a positive finite value.
fn floor_small(x: &ExactNum, p: usize, cap: u32) -> Option<u32> {
    if !finite(x) || !x.is_positive() {
        return None;
    }
    let mut n = 0u32;
    while n < cap {
        if matches!(x.compare(&ExactNum::from_u32_body(n + 1, p)), Some(c) if c < 0) {
            return Some(n);
        }
        n += 1;
    }
    Some(cap)
}

/// Terms of the Bernoulli series so the tail is below `2^{-bits}` on \((-\pi,\pi)\).
fn clausen_nterms(theta: &ExactNum, bits: usize, cc: &mut Consts) -> usize {
    let p = 64;
    let negated;
    let abs: &ExactNum = if theta.is_negative() {
        negated = theta.neg_via_mul();
        &negated
    } else {
        theta
    };
    if abs.is_zero() {
        return 8;
    }
    let two_pi = ExactNum::from_u8_body(2, p).mul_body(
        &cc.pi_body(p, RoundingMode::None),
        p,
        RoundingMode::None,
    );
    let ratio = two_pi.div_body(abs, p, RoundingMode::None);
    let ln2 = ExactNum::from_u8_body(2, p).ln_body(p, RoundingMode::None, cc);
    let log2_ratio = ratio
        .ln_body(p, RoundingMode::None, cc)
        .div_body(&ln2, p, RoundingMode::None);
    let per_term = ExactNum::from_u8_body(2, p).mul_body(&log2_ratio, p, RoundingMode::None);
    let per = floor_small(&per_term, p, 32).unwrap_or(2).clamp(2, 32) as usize;
    // No upper bound: |θ| ≤ 2π/3 here (callers reflect about ±π), so a term gains >= 3 bits.
    bits.div_ceil(per).saturating_add(6).max(8)
}

/// \(\mathrm{Cl}_2(\theta)=\theta-\theta\ln|\theta|-\sum_{k\ge1}(-1)^k B_{2k}\theta^{2k+1}/(2k\cdot(2k+1)!)\)
/// on \((-\pi,\pi)\setminus\{0\}\).
fn clausen_cl2_series(theta: &ExactNum, p: usize, bits: usize, cc: &mut Consts) -> ExactNum {
    let nterms = clausen_nterms(theta, bits, cc);
    let bs = even_bernoulli_ext(nterms, p);
    let th2 = theta.sqr_body(p, RoundingMode::None);
    let mut u = ExactNum::mul_ref_body(theta, &th2, p, RoundingMode::None).div_body(
        &ExactNum::from_u8_body(6, p),
        p,
        RoundingMode::None,
    );
    let ln_abs = if theta.is_negative() {
        theta.neg_via_mul().ln_body(p, RoundingMode::None, cc)
    } else {
        theta.ln_body(p, RoundingMode::None, cc)
    };
    let mut sum = ln_abs
        .mul_body(theta, p, RoundingMode::None)
        .neg()
        .add_body(theta, p, RoundingMode::None);
    for (k, b) in (1..=nterms).zip(bs) {
        if b.is_nan() {
            return cat_nan();
        }
        let raw = b.mul_body(&u, p, RoundingMode::None).div_body(
            &ExactNum::from_u32_body((2 * k) as u32, p),
            p,
            RoundingMode::None,
        );
        let signed = if k % 2 == 1 { raw.neg() } else { raw };
        sum = sum.sub_body(&signed, p, RoundingMode::None);
        if under_word_rel(&signed, &sum, bits) {
            break;
        }
        let step = ExactNum::from_u32_body((2 * k + 2) as u32, p).mul_body(
            &ExactNum::from_u32_body((2 * k + 3) as u32, p),
            p,
            RoundingMode::None,
        );
        u = u
            .mul_body(&th2, p, RoundingMode::None)
            .div_body(&step, p, RoundingMode::None);
    }
    sum
}

/// \(\mathrm{Cl}_3(|\theta|)=\zeta(3)-\int_0^{|\theta|}\mathrm{Cl}_2\), integrated term by term.
fn clausen_cl3_series(theta_abs: &ExactNum, p: usize, bits: usize, cc: &mut Consts) -> ExactNum {
    let nterms = clausen_nterms(theta_abs, bits, cc);
    let bs = even_bernoulli_ext(nterms, p);
    let th2 = theta_abs.sqr_body(p, RoundingMode::None);
    let mut u = ExactNum::mul_ref_body(theta_abs, &th2, p, RoundingMode::None).div_body(
        &ExactNum::from_u8_body(6, p),
        p,
        RoundingMode::None,
    );
    let ln_abs = theta_abs.ln_body(p, RoundingMode::None, cc);
    let mut integ = ExactNum::from_u8_body(3, p)
        .mul_body(&th2, p, RoundingMode::None)
        .div_body(&ExactNum::from_u8_body(4, p), p, RoundingMode::None)
        .sub_body(
            &ExactNum::div_ref_body(&th2, &ExactNum::from_u8_body(2, p), p, RoundingMode::None)
                .mul_body(&ln_abs, p, RoundingMode::None),
            p,
            RoundingMode::None,
        );
    for (k, b) in (1..=nterms).zip(bs) {
        if b.is_nan() {
            return cat_nan();
        }
        let raw = b.mul_body(&u, p, RoundingMode::None).div_body(
            &ExactNum::from_u32_body((2 * k) as u32, p),
            p,
            RoundingMode::None,
        );
        let signed = if k % 2 == 1 { raw.neg() } else { raw };
        let piece = signed.mul_body(theta_abs, p, RoundingMode::None).div_body(
            &ExactNum::from_u32_body((2 * k + 2) as u32, p),
            p,
            RoundingMode::None,
        );
        integ = integ.sub_body(&piece, p, RoundingMode::None);
        if under_word(&piece, bits) {
            break;
        }
        let step = ExactNum::from_u32_body((2 * k + 2) as u32, p).mul_body(
            &ExactNum::from_u32_body((2 * k + 3) as u32, p),
            p,
            RoundingMode::None,
        );
        u = u
            .mul_body(&th2, p, RoundingMode::None)
            .div_body(&step, p, RoundingMode::None);
    }
    let z3 = zeta3(p, cc);
    z3.sub_body(&integ, p, RoundingMode::None)
}

/// Ziv loop for a catalog kernel. `f(wp)` returns a value and its correct bits `s`
/// (`|error| < 2^(e(v) - s - 1)`); `f` is retried with more precision until the value
/// rounds to `p` bits with certainty. Past `8p + 16384` bits the answer is NaN, never a guess.
fn ziv_round<F>(p: usize, rm: RoundingMode, mut f: F) -> ExactNum
where
    F: FnMut(usize) -> Option<(ExactNum, i64)>,
{
    if let Err(e) = crate::common::util::reserve_probe(crate::common::util::round_p(p)) {
        return ExactNum::nan(Some(e));
    }
    let w = WORD_BIT_SIZE as i64;
    let limit = p.saturating_mul(8).saturating_add(16_384);
    let mut wp = work_p(p);
    loop {
        let Some((mut v, good)) = f(wp) else {
            return cat_nan();
        };
        if !finite(&v) {
            return cat_nan();
        }
        let s = good.div_euclid(w).saturating_mul(w);
        if !v.is_zero() && s > p as i64 && v.try_set_precision_body(p, rm, s as usize) {
            return v;
        }
        let short = (p as i64).saturating_add(2 * w).saturating_sub(good).max(w);
        let next = (wp as i64).saturating_add(short.max(wp as i64 / 2));
        wp = word_p(usize::try_from(next).unwrap_or(usize::MAX));
        if wp > limit {
            return cat_nan();
        }
    }
}

/// Bits in `n` (`0` for `0`).
fn bitlen(n: usize) -> i64 {
    (usize::BITS - n.leading_zeros()) as i64
}

/// Taylor series of Scorer \(Gi\) (`hi = false`) or \(Hi\) at `x`: \(w''=xw\mp1/\pi\) gives
/// \(a_n=a_{n-3}/(n(n-1))\) with \(a_0, a_1 = (1\text{ or }2)\,\mathrm{Bi}(0)/3,\ (1\text{ or }2)\,\mathrm{Bi}'(0)/3\)
/// and \(a_2=\mp1/(2\pi)\) (DLMF 9.12.1, 9.12.4-7). Once \(q=|x|^3/(n(n+1))\le1/2\) each residue class
/// mod 3 is dominated by a geometric series of ratio \(q\), so the tail is below
/// \(3\cdot2^{e_{\max}}\) for the last three terms. Summing stops when that is under
/// \(2^{\mathrm{peak}-wp}\); every term carries at most \(2n+6\) ulps and each addition one ulp
/// of at most \(n\) times the peak, so the error is below \(2^{\mathrm{peak}-wp+2\,\mathrm{bitlen}(n)+3}\).
fn scorer_taylor(x: &ExactNum, hi: bool, wp: usize, cc: &mut Consts) -> Option<(ExactNum, i64)> {
    let nr = RoundingMode::None;
    let three = ExactNum::from_u8_body(3, wp);
    let scale = ExactNum::from_u8_body(if hi { 2 } else { 1 }, wp);
    let a0 = ExactNum::new_body(wp)
        .bi_body(wp, nr, cc)
        .mul_body(&scale, wp, nr)
        .div_body(&three, wp, nr);
    // |x| < 2^-(wp+8): the rest is below |a1 x| + |a2| x^2 < 2^(ex-1), under a0's own error.
    // (Forming x^2 or a1 x would also drag the arithmetic through the subnormal range.)
    if x.is_zero() || x.exponent().is_some_and(|e| e < -(wp as i64) - 8) {
        return Some((a0, wp as i64 - 8));
    }
    let a1 = ExactNum::new_body(wp)
        .bi_prime_body(wp, nr, cc)
        .mul_body(&scale, wp, nr)
        .div_body(&three, wp, nr);
    let pi = cc.pi_body(wp, nr);
    let mut a2 = ExactNum::from_u8_body(1, wp).div_body(
        &ExactNum::from_u8_body(2, wp).mul_body(&pi, wp, nr),
        wp,
        nr,
    );
    if !hi {
        a2 = a2.neg();
    }
    let ex = x.exponent()?;
    let t1 = ExactNum::mul_ref_body(&a1, x, wp, nr);
    let mut xn = ExactNum::mul_ref_body(x, x, wp, nr);
    let t2 = ExactNum::mul_ref_body(&a2, &xn, wp, nr);
    let exp_of = |t: &ExactNum| t.exponent().unwrap_or(i64::MIN / 4);
    let mut last = [exp_of(&a0), exp_of(&t1), exp_of(&t2)];
    let mut peak = last[0].max(last[1]).max(last[2]);
    let mut sum = ExactNum::add_ref_body(&a0, &t1, wp, nr).add_body(&t2, wp, nr);
    let mut a = [a0, a1, a2];
    let mut n = 2usize;
    loop {
        // q = |x|^3 / (n(n+1)) < 2^(3 ex - bitlen(n(n+1)) + 1).
        let nn = n.checked_mul(n + 1)?;
        let qexp = ex
            .saturating_mul(3)
            .saturating_sub(bitlen(nn))
            .saturating_add(1);
        let emax = last[0].max(last[1]).max(last[2]);
        if qexp <= -1 && emax + 2 < peak - wp as i64 {
            break;
        }
        n += 1;
        let den = ExactNum::from_u32_body(u32::try_from(n).ok()?, wp).mul_body(
            &ExactNum::from_u32_body(u32::try_from(n - 1).ok()?, wp),
            wp,
            nr,
        );
        let an = ExactNum::div_ref_body(&a[n % 3], &den, wp, nr);
        xn = xn.mul_body(x, wp, nr);
        let t = ExactNum::mul_ref_body(&an, &xn, wp, nr);
        a[n % 3] = an;
        last[n % 3] = exp_of(&t);
        peak = peak.max(last[n % 3]);
        sum = sum.add_body(&t, wp, nr);
    }
    if sum.is_zero() {
        return Some((sum, i64::MIN / 4));
    }
    let good = exp_of(&sum) - peak + wp as i64 - 2 * bitlen(n) - 6;
    Some((sum, good))
}

/// Watson's lemma for \(y>0\): \(\pi\,\mathrm{Hi}(-y)=\int_0^\infty e^{-yt-t^3/3}dt\) (`alt`) and
/// \(\pi\,\mathrm{Gi}(y)=\operatorname{Im}\int_0^\infty e^{i(yt+t^3/3)}dt\) both equal
/// \(\sum_{k<K}(\pm1)^k c_k+R_K\), \(c_k=(3k)!/(3^kk!\,y^{3k+1})\) (DLMF 9.12.20, 9.12.27, 9.12.29).
/// For \(\mathrm{Hi}\) the alternating Taylor remainder of \(e^{-u}\), \(u\ge0\), gives \(|R_K|\le c_K\).
/// For \(\mathrm{Gi}\) the contour is turned to \(\arg t=\pi/3\), where \(e^{-is^3/3}\) has
/// \(|R|\le(s^3/3)^K/K!\) and \(e^{-\lambda s}\) has \(\operatorname{Re}\lambda=y\sqrt3/2\), so
/// \(|R_K|\le c_K(2/\sqrt3)^{3K+1}<c_K2^{0.21(3K+1)}\). Summing stops at the first \(K\) with that
/// bound under \(2^{e(\mathrm{sum})-wp-2}\); `None` when the bound stops shrinking first.
fn scorer_watson(y: &ExactNum, alt: bool, wp: usize, cc: &mut Consts) -> Option<(ExactNum, i64)> {
    let nr = RoundingMode::None;
    let ey = y.exponent()?;
    if ey < 2 {
        // y < 2: c_1/c_0 = 2/y^3 > 1/4, the bound cannot reach working precision.
        return None;
    }
    let inv_pi = ExactNum::from_u8_body(1, wp).div_body(&cc.pi_body(wp, nr), wp, nr);
    if ey > wp as i64 + 8 {
        // K = 1: |R_1| <= c_1 (2/sqrt 3)^4 < 3.6 c_0 / y^3 < 2^(2 - 3(ey - 1)) c_0, far below 2^-wp.
        // 1/pi first: pi * y would overflow for y near the largest value.
        return Some((inv_pi.div_body(y, wp, nr), wp as i64 - 4));
    }
    let y3 = ExactNum::mul_ref_body(y, y, wp, nr).mul_body(y, wp, nr);
    let mut c = ExactNum::from_u8_body(1, wp).div_body(y, wp, nr);
    let e0 = c.exponent()?;
    let mut sum = c.clone();
    let mut k = 0usize;
    loop {
        let f = ExactNum::from_word_body(((3 * k + 1) as u64) * ((3 * k + 2) as u64), wp);
        let cn = c.mul_body(&f, wp, nr).div_body(&y3, wp, nr);
        let kk = 3 * (k + 1) + 1;
        let gb = if alt { 0 } else { (kk * 21).div_ceil(100) as i64 + 1 };
        let bexp = cn.exponent().unwrap_or(i64::MIN / 4).saturating_add(gb);
        if bexp < sum.exponent().unwrap_or(0) - wp as i64 - 2 {
            k += 1;
            break;
        }
        // The bound's next ratio, (3k+4)(3k+5)/y^3 (times 1.54 for Gi), must stay below 1.
        let m = ((3 * k + 4) as u64) * ((3 * k + 5) as u64);
        let m = if alt { m } else { (m * 154).div_ceil(100) };
        if !matches!(ExactNum::from_word_body(m, 64).compare(&y3), Some(o) if o < 0) {
            return None;
        }
        sum = if alt && k.is_multiple_of(2) {
            sum.sub_body(&cn, wp, nr)
        } else {
            sum.add_body(&cn, wp, nr)
        };
        c = cn;
        k += 1;
    }
    let es = sum.exponent()?;
    let good = es - e0 + wp as i64 - 2 * bitlen(k) - 8;
    Some((sum.mul_body(&inv_pi, wp, nr), good))
}

/// `a - b` with absolute errors below `2^ea` and `2^eb`: the difference and its correct bits.
fn diff_good(a: &ExactNum, ea: i64, b: &ExactNum, eb: i64, wp: usize) -> (ExactNum, i64) {
    let v = ExactNum::sub_ref_body(a, b, wp, RoundingMode::None);
    let err = ea.max(eb) + 1;
    let e = v.exponent().unwrap_or(i64::MIN / 4);
    // The subtraction itself adds one ulp at wp.
    (v, e - err.max(e - wp as i64) - 2)
}

fn kelvin_j_arg(x: &ExactNum, p: usize, _cc: &mut Consts) -> ExactComplex {
    // x exp(3πi/4) = x (−√2/2 + i √2/2)
    let two = ExactNum::from_u8_body(2, p);
    let s = two.sqrt_body(p, RoundingMode::None);
    // `-h` and `h` are two separate numbers; each is computed (no copy of `h`).
    let re = ExactNum::div_ref_body(x, &s, p, RoundingMode::None).neg();
    let im = ExactNum::div_ref_body(x, &s, p, RoundingMode::None);
    ExactComplex::new(re, im)
}

fn kelvin_k_arg(x: &ExactNum, p: usize, _cc: &mut Consts) -> ExactComplex {
    // x exp(πi/4) = x (√2/2 + i √2/2)
    let two = ExactNum::from_u8_body(2, p);
    let s = two.sqrt_body(p, RoundingMode::None);
    let h = ExactNum::div_ref_body(x, &s, p, RoundingMode::None);
    ExactComplex::new(h.clone(), h)
}

#[derive(Clone, Copy)]
enum KelvinWhich {
    Ber,
    Bei,
    Ker,
    Kei,
}

fn signed_inf(neg: bool) -> ExactNum {
    if neg {
        crate::ext::INF_NEG
    } else {
        crate::ext::INF_POS
    }
}

fn plus_zero(p: usize) -> ExactNum {
    ExactNum::new_body(p)
}

fn is_odd_integer(n: &ExactNum) -> bool {
    if !n.is_int() {
        return false;
    }
    let two = ExactNum::from_u8_body(2, 64);
    !n.abs_ref().rem(&two).is_zero()
}

/// `|n| mod 8` for an integer `n`.
fn int_abs_mod8(n: &ExactNum) -> Option<u8> {
    if !n.is_int() {
        return None;
    }
    let eight = ExactNum::from_u8_body(8, 64);
    n.abs_ref()
        .rem(&eight)
        .to_u64(RoundingMode::ToZero)
        .ok()
        .map(|u| u as u8)
}

/// Sign of a clearly nonzero value: `None` if it is zero.
fn nz_sign_neg(x: &ExactNum) -> Option<bool> {
    if x.is_zero() {
        None
    } else {
        Some(x.is_negative())
    }
}

/// Origin, infinity, and out-of-domain edges. `None` means evaluate 10.61 at a
/// positive argument (`x > 0`, or integer-order `ber`/`bei` at `|x|`).
fn kelvin_edge(
    x: &ExactNum,
    nu: &ExactNum,
    which: KelvinWhich,
    p: usize,
    rm: RoundingMode,
    cc: &mut Consts,
) -> Option<ExactNum> {
    if !finite(nu) || x.is_nan() {
        return Some(cat_nan());
    }
    if x.is_inf() {
        if x.is_negative() {
            return Some(cat_nan());
        }
        return Some(match which {
            KelvinWhich::Ker | KelvinWhich::Kei => plus_zero(p),
            KelvinWhich::Ber | KelvinWhich::Bei => cat_nan(),
        });
    }
    if x.is_zero() {
        return Some(kelvin_at_zero(nu, which, p, rm, cc));
    }
    if x.is_negative() {
        match which {
            KelvinWhich::Ker | KelvinWhich::Kei => return Some(cat_nan()),
            KelvinWhich::Ber | KelvinWhich::Bei => {
                if !nu.is_int() {
                    return Some(cat_nan());
                }
                return None;
            }
        }
    }
    None
}

fn kelvin_at_zero(
    nu: &ExactNum,
    which: KelvinWhich,
    p: usize,
    rm: RoundingMode,
    cc: &mut Consts,
) -> ExactNum {
    match which {
        KelvinWhich::Ber | KelvinWhich::Bei => kelvin_jb_at_zero(nu, which, p, rm, cc),
        KelvinWhich::Ker | KelvinWhich::Kei => kelvin_k_at_zero(nu, which, p, rm, cc),
    }
}

fn kelvin_jb_at_zero(
    nu: &ExactNum,
    which: KelvinWhich,
    p: usize,
    rm: RoundingMode,
    cc: &mut Consts,
) -> ExactNum {
    let _ = rm;
    if nu.is_zero() {
        return if matches!(which, KelvinWhich::Ber) {
            ExactNum::from_u8_body(1, p)
        } else {
            plus_zero(p)
        };
    }
    if nu.is_int() || nu.is_positive() {
        return plus_zero(p);
    }
    // ν < 0, non-integer: (z/2)^ν / Γ(ν+1) with z = x e^{3πi/4} → ±Inf.
    let wrk = work_p(p);
    let theta =
        ExactNum::mul_ref_body(nu, &ExactNum::from_u8_body(3, wrk), wrk, RoundingMode::None)
            .mul_body(
                &cc.pi_body(wrk, RoundingMode::None),
                wrk,
                RoundingMode::None,
            )
            .ldexp_body(-2, wrk, RoundingMode::None);
    let mut c = theta.cos_body(wrk, RoundingMode::None, cc);
    let mut s = theta.sin_body(wrk, RoundingMode::None, cc);
    let g = ExactNum::add_ref_body(nu, &ExactNum::from_u8_body(1, wrk), wrk, RoundingMode::None)
        .gamma_body(wrk, RoundingMode::None, cc);
    if g.is_nan() {
        return cat_nan();
    }
    if g.is_negative() {
        c = c.neg();
        s = s.neg();
    }
    let part = if matches!(which, KelvinWhich::Ber) { c } else { s };
    match nz_sign_neg(&part) {
        None => plus_zero(p),
        Some(neg) => signed_inf(neg),
    }
}

fn kelvin_k_at_zero(
    nu: &ExactNum,
    which: KelvinWhich,
    p: usize,
    rm: RoundingMode,
    cc: &mut Consts,
) -> ExactNum {
    if nu.is_zero() {
        return if matches!(which, KelvinWhich::Ker) {
            crate::ext::INF_POS
        } else {
            finish(
                cc.pi_body(work_p(p), RoundingMode::None)
                    .ldexp_body(-2, work_p(p), RoundingMode::None)
                    .neg(),
                p,
                rm,
            )
        };
    }
    if let Some(m) = int_abs_mod8(nu) {
        return kelvin_k_at_zero_int(nu.is_negative(), m, which);
    }
    let wrk = work_p(p);
    let pi = cc.pi_body(wrk, RoundingMode::None);
    let (c, s) = if nu.is_positive() {
        // ker ~ cos(3νπ/4), kei ~ −sin(3νπ/4)
        let theta =
            ExactNum::mul_ref_body(nu, &ExactNum::from_u8_body(3, wrk), wrk, RoundingMode::None)
                .mul_body(&pi, wrk, RoundingMode::None)
                .ldexp_body(-2, wrk, RoundingMode::None);
        let c = theta.cos_body(wrk, RoundingMode::None, cc);
        let s = theta.sin_body(wrk, RoundingMode::None, cc).neg();
        (c, s)
    } else {
        // ν = −μ: ker ~ cos(μπ/4), kei ~ sin(μπ/4)
        let mu = nu.abs_ref();
        let theta =
            mu.mul_body(&pi, wrk, RoundingMode::None)
                .ldexp_body(-2, wrk, RoundingMode::None);
        let c = theta.cos_body(wrk, RoundingMode::None, cc);
        let s = theta.sin_body(wrk, RoundingMode::None, cc);
        (c, s)
    };
    let part = if matches!(which, KelvinWhich::Ker) { c } else { s };
    match nz_sign_neg(&part) {
        None => plus_zero(p),
        Some(neg) => signed_inf(neg),
    }
}

/// Leading (and, when that part vanishes, k=1) signs of ker_n(0), kei_n(0)
/// for integer n ≠ 0. `m = |n| mod 8`. A `true` sign is negative infinity.
fn kelvin_k_at_zero_int(neg_nu: bool, m: u8, which: KelvinWhich) -> ExactNum {
    let (lead_ker, lead_kei) = if !neg_nu {
        // ker ~ cos(3nπ/4), kei ~ −sin(3nπ/4)
        match m {
            0 => (Some(false), None),
            1 => (Some(true), Some(true)),
            2 => (None, Some(false)),
            3 => (Some(false), Some(true)),
            4 => (Some(true), None),
            5 => (Some(false), Some(false)),
            6 => (None, Some(true)),
            7 => (Some(true), Some(false)),
            _ => return cat_nan(),
        }
    } else {
        // ν = −μ: ker ~ cos(μπ/4), kei ~ sin(μπ/4)
        match m {
            0 => (Some(false), None),
            1 => (Some(false), Some(false)),
            2 => (None, Some(false)),
            3 => (Some(true), Some(false)),
            4 => (Some(true), None),
            5 => (Some(true), Some(true)),
            6 => (None, Some(true)),
            7 => (Some(false), Some(true)),
            _ => return cat_nan(),
        }
    };
    let lead = if matches!(which, KelvinWhich::Ker) { lead_ker } else { lead_kei };
    if let Some(neg) = lead {
        return signed_inf(neg);
    }
    // The k=1 term of K_|n| is rotated by π/2 and carries a minus from (−z²/4).
    let next_neg = if !neg_nu {
        match (which, m) {
            (KelvinWhich::Kei, 0) => true,
            (KelvinWhich::Kei, 4) => false,
            (KelvinWhich::Ker, 2) => true,
            (KelvinWhich::Ker, 6) => false,
            _ => return plus_zero(64),
        }
    } else {
        match (which, m) {
            (KelvinWhich::Kei, 0) => true,
            (KelvinWhich::Kei, 4) => false,
            (KelvinWhich::Ker, 2) => false,
            (KelvinWhich::Ker, 6) => true,
            _ => return plus_zero(64),
        }
    };
    signed_inf(next_neg)
}

/// True when e^{±x/√2} is past the exponent range (DLMF 10.67): e^{-ξ} is below
/// `min_positive` and e^{ξ} is above `EXPONENT_MAX`. That happens once
/// ξ > ((1<<62)−1) ln 2 ≈ 2^{61.47}. `x ≥ 2^{62}` (exponent field ≥ 63) is
/// already past; in the binade `[2^{61}, 2^{62})` the comparison is made
/// against the exact threshold, rounded so the short-circuit fires only when
/// underflow/overflow is certain.
fn kelvin_xi_past_exp_range(x: &ExactNum, cc: &mut Consts) -> bool {
    match x.exponent() {
        Some(e) if e >= 63 => true,
        Some(e) if e < 62 => false,
        Some(_) => {
            let wrk = 128;
            let ln2 = cc.ln_2_body(wrk, RoundingMode::None);
            let sqrt2 = ExactNum::from_u8_body(2, wrk).sqrt_body(wrk, RoundingMode::None);
            // (2^62 − 1) via 2^62 − 1, both exact at this width.
            let two62 = ExactNum::from_u8_body(1, wrk).ldexp_body(62, wrk, RoundingMode::None);
            let two62m1 = two62.sub_body(&ExactNum::from_u8_body(1, wrk), wrk, RoundingMode::None);
            let thresh = sqrt2.mul_body(&ln2, wrk, RoundingMode::Up).mul_body(
                &two62m1,
                wrk,
                RoundingMode::Up,
            );
            matches!(x.compare(&thresh), Some(ord) if ord > 0)
        }
        None => false,
    }
}

/// True when `|ber_nu(x)|` and `|bei_nu(x)|` certainly exceed `2^EXPONENT_MAX` once the DLMF 10.67 trig
/// factor is certified above `2^-16` (`kelvin_asymp_trig_neg`): `e^{ξ}/√(2πx) · 2^-16 · (1 − O(1/x))` with
/// `ξ = x/√2`, and `½ log₂(2πx) ≤ 32.83` for `x < 2^63`, so `ξ > (EXPONENT_MAX + 50) ln 2` suffices (larger `x`
/// only grow `ξ` faster than the log). `x` is compared with an upper bound of `√2 · ln 2 · (2^62 + 49)`.
fn kelvin_ber_bei_overflow_certain(x: &ExactNum, cc: &mut Consts) -> bool {
    let wrk = 128;
    let ln2 = cc.ln_2_body(wrk, RoundingMode::Up);
    let sqrt2 = ExactNum::from_u8_body(2, wrk).sqrt_body(wrk, RoundingMode::Up);
    let two62 = ExactNum::from_u8_body(1, wrk).ldexp_body(62, wrk, RoundingMode::None);
    let emax50 = two62.add_body(&ExactNum::from_u8_body(49, wrk), wrk, RoundingMode::None);
    let thresh =
        sqrt2
            .mul_body(&ln2, wrk, RoundingMode::Up)
            .mul_body(&emax50, wrk, RoundingMode::Up);
    cmp_above(x.compare(&thresh))
}

/// `true` when a comparison result says "strictly greater".
fn cmp_above(c: Option<crate::defs::SignedWord>) -> bool {
    c.is_some_and(|o| o > 0)
}

/// Far-underflow of a signed value: signed `min_positive` when `rm` rounds
/// away from zero, otherwise a signed zero; inexact.
fn kelvin_underflow(neg: bool, p: usize, rm: RoundingMode) -> ExactNum {
    let away = if neg {
        matches!(rm, RoundingMode::Down | RoundingMode::FromZero)
    } else {
        matches!(rm, RoundingMode::Up | RoundingMode::FromZero)
    };
    let mut v = if away { ExactNum::min_positive_body(p) } else { ExactNum::new_body(p) };
    v.set_inexact(true);
    if neg {
        v.neg()
    } else {
        v
    }
}

/// Certain overflow of a signed value (C99 7.12.1): `±max_value(p)`, inexact, when `rm` rounds toward zero;
/// otherwise `±∞` (an infinity carries no inexact flag: `set_inexact` is a no-op on it).
fn kelvin_overflow(neg: bool, p: usize, rm: RoundingMode) -> ExactNum {
    let mut v = catalog_aws::overflow_signed(neg, p, rm);
    v.set_inexact(true);
    v
}

/// Largest `ν²/x` for which [`kelvin_asymp_trig_neg`] sums the Hankel series for the sign: the remainder factor
/// ([`kelvin_hankel_guard`]) stays below `2^103`, and for ker/kei the whole sum stays below `16 e^{16} < 2^28`, so
/// the underflow of `e^{-ξ}√(π/(2x)) |S|` (`√(π/(2x)) < 2^-30` at `x ≥ 2^61`) is still certain.
const KELVIN_SIGN_MAX_Q: u8 = 16;

/// Largest `ν²/x` for which [`kelvin_hankel_q`] sums the Hankel series for a value: the remainder factor
/// ([`kelvin_hankel_guard`]) costs at most 206 guard bits. (No underflow certainty is needed there, unlike [`KELVIN_SIGN_MAX_Q`].)
const KELVIN_HANKEL_MAX_Q: u8 = 32;

/// Most Hankel terms [`kelvin_asymp_trig_neg`] sums; `χ(K) = √π Γ(K/2+1)/Γ(K/2+1/2) < 2^5` below it.
const KELVIN_SIGN_MAX_TERMS: u64 = 512;

/// The DLMF 10.17.5 / 10.40.2 Hankel sum of a Kelvin function past the leading factor, at `w` bits, given
/// `c = cos θ`, `s = sin θ` (θ as in [`kelvin_asymp_trig_neg`]): `ber = cA + sB`, `bei = sA − cB`,
/// `ker = cA − sB`, `kei = −(sA + cB)`, with `A = Σ u_k cos(kπ/4)`, `B = Σ u_k sin(kπ/4)`,
/// `u_k = (∓1)^k a_k(ν) x^{-k}` (alternating for ber/bei). The sum stops at the first `u_K` below `2^stop` (or at
/// zero, a half-integer `ν`); `None` if that does not happen within [`KELVIN_SIGN_MAX_TERMS`]. Also returns
/// `L = Σ_{k<K} |u_k|`, which bounds the rounding error of the sum (`4K L 2^-w`).
fn kelvin_hankel_sum(
    x: &ExactNum,
    nu: &ExactNum,
    which: KelvinWhich,
    c: &ExactNum,
    s: &ExactNum,
    stop: i64,
    w: usize,
) -> Option<(ExactNum, ExactNum)> {
    let none = RoundingMode::None;
    let bessel = matches!(which, KelvinWhich::Ber | KelvinWhich::Bei);
    // A = A1 + h·Ah, B = B1 + h·Bh with h = 1/√2.
    let mut a1 = ExactNum::new_body(w);
    let mut ah = ExactNum::new_body(w);
    let mut b1 = ExactNum::new_body(w);
    let mut bh = ExactNum::new_body(w);
    let mut l1 = ExactNum::new_body(w);
    let four_nu2 = ExactNum::mul_ref_body(nu, nu, w, none).ldexp_body(2, w, none);
    let mut u = ExactNum::from_u8_body(1, w);
    let mut ended = false;
    for k in 0..KELVIN_SIGN_MAX_TERMS {
        l1 = l1.add_body(&u.abs_ref(), w, RoundingMode::Up);
        match k % 8 {
            0 => a1 = a1.add_body(&u, w, none),
            1 => {
                ah = ah.add_body(&u, w, none);
                bh = bh.add_body(&u, w, none);
            }
            2 => b1 = b1.add_body(&u, w, none),
            3 => {
                ah = ah.sub_body(&u, w, none);
                bh = bh.add_body(&u, w, none);
            }
            4 => a1 = a1.sub_body(&u, w, none),
            5 => {
                ah = ah.sub_body(&u, w, none);
                bh = bh.sub_body(&u, w, none);
            }
            6 => b1 = b1.sub_body(&u, w, none),
            _ => {
                ah = ah.add_body(&u, w, none);
                bh = bh.sub_body(&u, w, none);
            }
        }
        let n = k + 1;
        let odd = ExactNum::from_word_body(2 * n - 1, WORD_BIT_SIZE);
        let num = ExactNum::sub_ref_body(
            &four_nu2,
            &ExactNum::mul_ref_body(&odd, &odd, w, none),
            w,
            none,
        );
        let den =
            ExactNum::mul_ref_body(&ExactNum::from_word_body(8 * n, WORD_BIT_SIZE), x, w, none);
        u = ExactNum::mul_ref_body(&u, &num, w, none).div_body(&den, w, none);
        if bessel {
            u = u.neg();
        }
        if kelvin_term_small(&u, stop, if bessel { n } else { 0 }) {
            ended = true;
            break;
        }
    }
    if !ended {
        return None;
    }
    let h = ExactNum::from_u8_body(2, w)
        .sqrt_body(w, none)
        .ldexp_body(-1, w, none);
    let a = a1.add_body(&ExactNum::mul_ref_body(&h, &ah, w, none), w, none);
    let b = b1.add_body(&ExactNum::mul_ref_body(&h, &bh, w, none), w, none);
    let ca = ExactNum::mul_ref_body(c, &a, w, none);
    let sb = ExactNum::mul_ref_body(s, &b, w, none);
    let sa = ExactNum::mul_ref_body(s, &a, w, none);
    let cb = ExactNum::mul_ref_body(c, &b, w, none);
    let t = match which {
        KelvinWhich::Ber => ca.add_body(&sb, w, none),
        KelvinWhich::Bei => sa.sub_body(&cb, w, none),
        KelvinWhich::Ker => ca.sub_body(&sb, w, none),
        KelvinWhich::Kei => sa.add_body(&cb, w, none).neg(),
    };
    Some((t, l1))
}

/// Exponent below which [`kelvin_asymp_trig_neg`] stops the Hankel sum, for `q ≥ ν²/x`: `−27 − f` with `f` from
/// [`kelvin_hankel_guard`]. `None` past [`KELVIN_SIGN_MAX_Q`].
fn kelvin_sign_stop(q: &ExactNum, bessel: bool) -> Option<i64> {
    Some(-27 - kelvin_hankel_guard(q, KELVIN_SIGN_MAX_Q, bessel)?)
}

/// The bits `f` the exponential factor of the Hankel remainder bound costs, for `q ≥ ν²/x ≤ cap` and `x ≥ 2^60`
/// (`None` past `cap`). ber/bei expand `H^(2)_ν` at `ph z = 3π/4`: DLMF 10.17.14 with the 10.17.15 bound for
/// `V_{z,−i∞}` in the conjugate sector `π/2 ≤ ph z < π`, `V(t^{-ℓ}) ≤ 2χ(ℓ)|Im z|^{-ℓ}`, `|Im z| = x/√2`, so the
/// factor is `e^{|ν² − 1/4| π√2/x}` and `f = ⌈6.42 q + 2^-40⌉` (`6.42 > π√2/ln 2`). ker/kei expand `K_ν` at
/// `ph z = π/4`: DLMF 10.40.11 with 10.40.12, `V(t^{-ℓ}) ≤ |z|^{-ℓ}`, factor `e^{|ν² − 1/4|/x}`,
/// `f = ⌈1.45 q + 2^-40⌉` (`1.45 > 1/ln 2`). The `2^-40` covers `|ν² − 1/4| ≤ ν² + 1/4` (`1/(4x) ≤ 2^-62`).
fn kelvin_hankel_guard(q: &ExactNum, cap: u8, bessel: bool) -> Option<i64> {
    let up = RoundingMode::Up;
    if !q
        .compare(&ExactNum::from_u8_body(cap, 64))
        .is_some_and(|o| o <= 0)
    {
        return None;
    }
    let c = if bessel { 642 } else { 145 };
    ExactNum::mul_ref_body(q, &ExactNum::from_word_body(c, WORD_BIT_SIZE), 64, up)
        .div_body(&ExactNum::from_u8_body(100, 64), 64, up)
        .add_body(
            &ExactNum::from_u8_body(1, 64).ldexp_body(-40, 64, RoundingMode::None),
            64,
            up,
        )
        .to_i64(up)
        .ok()
}

/// Sign of `ber_ν x`, `bei_ν x`, `ker_ν x` or `kei_ν x` past the exponent range, from the DLMF 10.17.5 Hankel sum on
/// `z = x e^{3πi/4}` (ber/bei, 10.61.1) or 10.40.2 on `z = x e^{πi/4}` (ker/kei, 10.61.2), whose other part is
/// `e^{-2ξ}` relative (`ξ = x/√2 ≥ 2^60`):
/// `ber + i bei ∝ Σ_k (−1)^k a_k x^{-k} e^{i(θ − kπ/4)}`, `θ = ξ + (ν/2 − 1/8)π`;
/// `ker − i kei ∝ Σ_k a_k x^{-k} e^{i(θ + kπ/4)}`, `θ = ξ + (ν/2 + 1/8)π`.
/// The sum stops at the first term `K` with `2^⌈K/2⌉ |u_K|` (ber/bei) or `|u_K|` (ker/kei) below `2^(−27−f)`
/// ([`kelvin_sign_stop`], [`kelvin_term_small`]); the remainder (10.17.14 with 10.17.15, or 10.40.11 with 10.40.12;
/// see [`kelvin_hankel_guard`]) is then below `2 · 2χ(K) · 2^f · 2^(−27−f) < 2^-20` (`χ(K) < 2^5`), the reduction and rounding error below
/// `2^-200`, so a computed factor above `2^-16` is the sign, and the magnitude is at least `2^-16 (1 − 2^-4)` of the
/// leading size (what `kelvin_ber_bei_overflow_certain` allows for).
///
/// The leading phase alone is not enough once `ν²/x` is not small: at `ν = 2^32`, `x = 2^62` the first correction
/// `a_1/x` is about 2, and the leading phase gave `bei = −∞` where the value is `+∞`.
///
/// `None` when `ν²/x > 16` (no sign from here); `Some(None)` where the old leading-phase test gave none (the reduction
/// is out of reach, or the factor is within `2^-16` of zero) or the sum did not end within [`KELVIN_SIGN_MAX_TERMS`].
fn kelvin_asymp_trig_neg(
    x: &ExactNum,
    nu: &ExactNum,
    which: KelvinWhich,
    cc: &mut Consts,
) -> Option<Option<bool>> {
    let xe = x.exponent().unwrap_or(0).max(0) as usize;
    // Sign of cos(x/√2 + ·) at |x| ~ 2^{EXPONENT_MAX} needs ~2^62 bits of 1/π, which is not feasible; past
    // 2^200000 we give up. (This also keeps `word_p(xe + 256)` far below MAX_PRECISION.)
    if xe > 200_000 {
        return Some(None);
    }
    // xe ≤ 200_000 above, so `wrk` is far below MAX_PRECISION.
    let wrk = word_p(xe.saturating_add(256).max(256));
    let none = RoundingMode::None;
    let up = RoundingMode::Up;
    // q ≥ ν²/x.
    let anu = nu.abs_ref();
    let q = ExactNum::mul_ref_body(&anu, &anu, 64, up).div_body(x, 64, up);
    let stop = kelvin_sign_stop(&q, matches!(which, KelvinWhich::Ber | KelvinWhich::Bei))?;
    let sqrt2 = ExactNum::from_u8_body(2, wrk).sqrt_body(wrk, none);
    let xi = ExactNum::div_ref_body(x, &sqrt2, wrk, none);
    let pi = cc.pi_body(wrk, none);
    let half_pi_nu = ExactNum::mul_ref_body(nu, &pi, wrk, none).ldexp_body(-1, wrk, none);
    let eighth = pi.ldexp_body(-3, wrk, none);
    let bessel = matches!(which, KelvinWhich::Ber | KelvinWhich::Bei);
    let theta = if bessel {
        xi.add_body(&half_pi_nu, wrk, none)
            .sub_body(&eighth, wrk, none)
    } else {
        xi.add_body(&half_pi_nu, wrk, none)
            .add_body(&eighth, wrk, none)
    };
    let c = theta.cos_body(wrk, none, cc);
    let s = theta.sin_body(wrk, none, cc);
    if c.is_nan() || s.is_nan() {
        return Some(None);
    }
    let Some((t, _)) = kelvin_hankel_sum(x, nu, which, &c, &s, stop, wrk) else {
        return Some(None);
    };
    let bound = ExactNum::from_u8_body(1, wrk).ldexp_body(-16, wrk, none);
    if !matches!(t.abs_ref().compare(&bound), Some(ord) if ord > 0) {
        return Some(None);
    }
    Some(Some(t.is_negative()))
}

fn kelvin_past_exp_range(
    x: &ExactNum,
    nu: &ExactNum,
    which: KelvinWhich,
    p: usize,
    rm: RoundingMode,
    cc: &mut Consts,
) -> Option<ExactNum> {
    let past = match which {
        KelvinWhich::Ber | KelvinWhich::Bei => kelvin_ber_bei_overflow_certain(x, cc),
        KelvinWhich::Ker | KelvinWhich::Kei => kelvin_xi_past_exp_range(x, cc),
    };
    if !past {
        return None;
    }
    let Some(sign) = kelvin_asymp_trig_neg(x, nu, which, cc) else {
        // ν²/x > 16: the Debye expansion ([`kelvin_debye::kelvin_debye`]) gives the value (and so the overflow or
        // underflow by `rm`) where its bound certifies `p`.
        if let Some(v) = kelvin_debye::kelvin_debye(x, nu, which, p, rm, cc) {
            return Some(v);
        }
        // ν²/x > 16 and the Debye bound does not certify `p`: the refusal, not a guessed sign. (A band test for
        // ber/bei at `x < 2^62` with `|ν| < 2^29` used to sit here; it was unreachable: `past` needs
        // `x > 0.98·2^62`, so `ν²/x > 16` forces `|ν| > 2^32.9`.)
        return Some(ExactNum::nan(Some(Error::PrecisionRetryExhausted)));
    };
    match sign {
        Some(neg) => Some(match which {
            KelvinWhich::Ber | KelvinWhich::Bei => kelvin_overflow(neg, p, rm),
            KelvinWhich::Ker | KelvinWhich::Kei => kelvin_underflow(neg, p, rm),
        }),
        None => match which {
            // Magnitude underflow is certain. Do not return InvalidArgument and
            // do not invent a sign for a directed min_positive.
            KelvinWhich::Ker | KelvinWhich::Kei => {
                let mut z = plus_zero(p);
                z.set_inexact(true);
                Some(z)
            }
            KelvinWhich::Ber | KelvinWhich::Bei => None,
        },
    }
}

/// Order-zero small-`x` leading terms (DLMF 10.31.2 / 10.61). The remainder is
/// `O(x² |ln x|)` for ker/kei and `O(x²)` for ber/bei, which is below a quarter
/// ulp of the leading term once `x.exponent() < −(p/2) − 32`.
fn kelvin_small_x(
    x: &ExactNum,
    nu: &ExactNum,
    which: KelvinWhich,
    p: usize,
    rm: RoundingMode,
    cc: &mut Consts,
) -> Option<ExactNum> {
    if !nu.is_zero() {
        return None;
    }
    let e = x.exponent()?;
    let thresh = -((p as i64) / 2) - 32;
    if e >= 0 || e > thresh {
        return None;
    }
    let wp = word_p(p.saturating_add(256));
    let mut v = match which {
        KelvinWhich::Ker => {
            let half = ExactNum::from_u8_body(1, wp).ldexp_body(-1, wp, RoundingMode::None);
            let arg = ExactNum::mul_ref_body(x, &half, wp, RoundingMode::None);
            let ln = arg.ln_body(wp, RoundingMode::None, cc);
            let g = cc.euler_gamma_body(wp, RoundingMode::None);
            (-ln).sub_body(&g, wp, RoundingMode::None)
        }
        KelvinWhich::Kei => {
            let q = cc
                .pi_body(wp, RoundingMode::None)
                .ldexp_body(-2, wp, RoundingMode::None);
            -q
        }
        KelvinWhich::Ber => return Some(kelvin_ber_tiny(p, rm)),
        KelvinWhich::Bei => return kelvin_bei_tiny(x, e, p, rm),
    };
    if v.is_nan() {
        return None;
    }
    let _ = v.set_precision_body(p, rm);
    Some(v)
}

/// Largest destination precision [`kelvin_ber_bei_large_x`] serves: past it the expansion needs about `p/60`
/// terms at `p` bits each, and the answer is `NaN(PrecisionRetryExhausted)` rather than a guess.
const KELVIN_LARGE_X_MAX_P: usize = 1 << 16;

/// `ber_ν(x)` / `bei_ν(x)` for `2^61 ≤ x < 2^62` short of certain overflow, where `e^{x/√2}` leaves the
/// exponent range and the 10.61 evaluation cannot be used. DLMF 10.67.1 / 10.17.1:
/// `ber_ν x + i bei_ν x = e^{ξ}/√(2πx) Σ_k (−1)^k a_k(ν) x^{-k} e^{i(θ₀ − kπ/4)} + R`, `ξ = x/√2`,
/// `θ₀ = ξ + (ν/2 − 1/8)π`, `a_k = a_{k−1} (4ν² − (2k−1)²)/(8k)`. The other Hankel part is `e^{-2ξ}` relative,
/// below `2^-(2^61)`. For `|ν| < 2^29` (`4ν² < 2^60 ≤ 2^-4 · 8x`) each term is at most `2^-4` of the one before,
/// and the remainder after `K` terms is at most `2 · 2χ(K) e^{|ν²−1/4| π√2/x}` (below `4χ(K) · 2`) times
/// `|a_K| |Im z|^{-K} = 2^{K/2} |u_K|` (DLMF 10.17.14, with the 10.17.15 bound for `V_{z,−i∞}` at `ph z = 3π/4`,
/// `|Im z| = x/√2`), below `2^11 · 2^⌈K/2⌉ |u_K|` for `K < 2^15` ([`kelvin_term_small`] with `k = K`). The value is `M · 2^n` with
/// `n = ⌊ξ/ln 2⌋` and `M = e^{ξ − n ln 2}/√(2πx) · S`; `M` is rounded by Ziv, then scaled, which overflows by `rm`
/// (C99 7.12.1) when the true value does.
///
/// Refusals, all `NaN(PrecisionRetryExhausted)` and all quick:
/// * `|ν| ≥ 2^29` (exponent field above 29), where this expansion's bound no longer holds: `[T_old, certain
///   overflow)` at any `p`. Below `T_old` the 10.61 path serves it as before this branch existed, but only on its
///   Hankel expansion ([`ExactComplex::bessel_j_nu_hankel`]): where that expansion gives up (its terms grow after
///   the second one; `ν = 2^32` at `x = 2^61`), the 10.61 path's fallback, the `I_ν` power series, needs about
///   `x/2 ≥ 2^60` terms (34e05aa3 did not finish it), and the answer is the refusal (PR #58 fix pass, review
///   finding 1).
/// * `p > 2^16`: `x ≤ T_old = √2 ln2 (2^62 − 1)` (the old shortcut point) goes back to the 10.61 path (`None`),
///   which served it before this branch existed (`|ν| < 2^29`, where its Hankel expansion converges);
///   `[T_old, certain overflow)` is refused.
fn kelvin_ber_bei_large_x(
    x: &ExactNum,
    nu: &ExactNum,
    which: KelvinWhich,
    p: usize,
    rm: RoundingMode,
    cc: &mut Consts,
) -> Option<ExactNum> {
    if !matches!(which, KelvinWhich::Ber | KelvinWhich::Bei) || x.exponent() != Some(62) {
        return None;
    }
    if nu.exponent().is_some_and(|e| e > 29) {
        if kelvin_xi_past_exp_range(x, cc) {
            return Some(ExactNum::nan(Some(Error::PrecisionRetryExhausted)));
        }
        return Some(kelvin_1061(x, nu, which, p, rm, cc, false));
    }
    if p > KELVIN_LARGE_X_MAX_P {
        // Below `T_old` the DLMF 10.61 path serves these, as before this branch existed.
        if !kelvin_xi_past_exp_range(x, cc) {
            return None;
        }
        return Some(ExactNum::nan(Some(Error::PrecisionRetryExhausted)));
    }
    let w0 = 192;
    let sqrt2 = ExactNum::from_u8_body(2, w0).sqrt_body(w0, RoundingMode::None);
    let ln2 = cc.ln_2_body(w0, RoundingMode::None);
    let n = ExactNum::div_ref_body(x, &sqrt2, w0, RoundingMode::None)
        .div_body(&ln2, w0, RoundingMode::None)
        .to_i64(RoundingMode::Down)
        .ok()?;
    let n_num = ExactNum::from_word_body(u64::try_from(n).ok()?, WORD_BIT_SIZE);
    let m = ziv_round(p, rm, |wp| {
        kelvin_large_x_eval(x, nu, which, &n_num, wp, cc)
    });
    if !finite(&m) {
        return Some(m);
    }
    let mut v = m.ldexp_body(n, p, rm);
    v.set_inexact(true);
    Some(v)
}

/// The series stops once a term is below `2^(54−w)`: with the `2^11` remainder factor the tail is below
/// `2^(65−w)`, the size of the trig error.
fn kelvin_large_x_stop(w: i64) -> i64 {
    54 - w
}

/// `u` is zero (a half-integer `ν` ends the series) or `2^⌈k/2⌉ |u|` has its exponent below `stop`. ber/bei pass the
/// term index `k`, as their remainder bound (DLMF 10.17.15 at `ph z = 3π/4`) is in powers of `|Im z| = x/√2`, so
/// `|a_k| |Im z|^{-k} = 2^{k/2} |u_k|`; ker/kei pass `k = 0` (10.40.12 is in powers of `|z| = x`).
fn kelvin_term_small(u: &ExactNum, stop: i64, k: u64) -> bool {
    let half = i64::try_from(k.div_ceil(2)).ok();
    u.is_zero()
        || u.exponent()
            .zip(half)
            .is_some_and(|(e, h)| e.saturating_add(h) < stop)
}

/// Correct bits of `M` at working width `w` when `S` has exponent `es`. The absolute error of `S` is below
/// `2^(67−w)`: `θ₀` carries at most `2^(64−w)` (`x < 2^62`), so `cos θ₀` and `sin θ₀` are off by `2^(65−w)`
/// each (with `|A| + |B| < 2`), the term products and sums add `4(K+8)² 2^-w ≤ 2^(65−w)`, and the tail is below
/// `2^(65−w)`. `e^{ξ − n ln 2}` is off by `2^(66−w)` relative and the last three operations by `2^(4−w)`; so
/// the relative error of `M` is below `2^(69−w−es)` (`es ≤ 1`), i.e. `w + es − 70` correct bits, less 2 for margin.
fn kelvin_large_x_good(w: i64, es: i64) -> i64 {
    w + es - 72
}

/// `M = e^{ξ − n ln 2}/√(2πx) · S` at `wp` bits and its correct bits (see [`kelvin_ber_bei_large_x`]).
fn kelvin_large_x_eval(
    x: &ExactNum,
    nu: &ExactNum,
    which: KelvinWhich,
    n_num: &ExactNum,
    wp: usize,
    cc: &mut Consts,
) -> Option<(ExactNum, i64)> {
    let w = word_p(wp.checked_add(WORD_BIT_SIZE)?);
    let wi = i64::try_from(w).ok()?;
    let none = RoundingMode::None;
    let sqrt2 = ExactNum::from_u8_body(2, w).sqrt_body(w, none);
    let xi = ExactNum::div_ref_body(x, &sqrt2, w, none);
    let ln2 = cc.ln_2_body(w, none);
    let r = ExactNum::sub_ref_body(&xi, &ExactNum::mul_ref_body(n_num, &ln2, w, none), w, none);
    let er = r.exp_body(w, none, cc);
    let pi = cc.pi_body(w, none);
    let theta0 = xi
        .add_body(
            &ExactNum::mul_ref_body(nu, &pi, w, none).ldexp_body(-1, w, none),
            w,
            none,
        )
        .sub_body(&pi.ldexp_ref_body(-3, w, none), w, none);
    let c = theta0.cos_body(w, none, cc);
    let s = theta0.sin_body(w, none, cc);
    // A = A1 + h·Ah, B = B1 + h·Bh with h = 1/√2: the cos(kπ/4) and sin(kπ/4) weights of u_k = (−1)^k a_k x^-k.
    let mut a1 = ExactNum::new_body(w);
    let mut ah = ExactNum::new_body(w);
    let mut b1 = ExactNum::new_body(w);
    let mut bh = ExactNum::new_body(w);
    let four_nu2 = ExactNum::mul_ref_body(nu, nu, w, none).ldexp_body(2, w, none);
    let mut u = ExactNum::from_u8_body(1, w);
    let stop = kelvin_large_x_stop(wi);
    // Each term is below 2^-4 of the one before (|nu| < 2^29, x >= 2^61), so the series ends within `wi` terms;
    // a run that does not is refused (`None`: the caller retries wider, then gives NaN) rather than looped on.
    let mut converged = false;
    for k in 0..u64::try_from(wi).ok()? {
        match k % 8 {
            0 => a1 = a1.add_body(&u, w, none),
            1 => {
                ah = ah.add_body(&u, w, none);
                bh = bh.add_body(&u, w, none);
            }
            2 => b1 = b1.add_body(&u, w, none),
            3 => {
                ah = ah.sub_body(&u, w, none);
                bh = bh.add_body(&u, w, none);
            }
            4 => a1 = a1.sub_body(&u, w, none),
            5 => {
                ah = ah.sub_body(&u, w, none);
                bh = bh.sub_body(&u, w, none);
            }
            6 => b1 = b1.sub_body(&u, w, none),
            _ => {
                ah = ah.add_body(&u, w, none);
                bh = bh.sub_body(&u, w, none);
            }
        }
        let n = k + 1;
        let odd = ExactNum::from_word_body(2 * n - 1, WORD_BIT_SIZE);
        let num = ExactNum::sub_ref_body(
            &four_nu2,
            &ExactNum::mul_ref_body(&odd, &odd, w, none),
            w,
            none,
        );
        let den =
            ExactNum::mul_ref_body(&ExactNum::from_word_body(8 * n, WORD_BIT_SIZE), x, w, none);
        u = ExactNum::mul_ref_body(&u, &num, w, none)
            .div_body(&den, w, none)
            .neg();
        if kelvin_term_small(&u, stop, n) {
            converged = true;
            break;
        }
    }
    if !converged {
        return None;
    }
    let h = sqrt2.ldexp_ref_body(-1, w, none);
    let a = a1.add_body(&ExactNum::mul_ref_body(&ah, &h, w, none), w, none);
    let b = b1.add_body(&ExactNum::mul_ref_body(&bh, &h, w, none), w, none);
    let sum = match which {
        KelvinWhich::Ber => ExactNum::mul_ref_body(&a, &c, w, none).add_body(
            &ExactNum::mul_ref_body(&b, &s, w, none),
            w,
            none,
        ),
        _ => ExactNum::mul_ref_body(&a, &s, w, none).sub_body(
            &ExactNum::mul_ref_body(&b, &c, w, none),
            w,
            none,
        ),
    };
    if sum.is_zero() {
        return Some((sum, 0));
    }
    let good = kelvin_large_x_good(wi, sum.exponent()?);
    let two_pi_x = ExactNum::mul_ref_body(&pi, x, w, none).ldexp_body(1, w, none);
    let m =
        ExactNum::mul_ref_body(&sum, &er, w, none).div_body(&two_pi_x.sqrt_body(w, none), w, none);
    Some((m, good))
}

/// `ber(x) = 1 − d` with `0 < d < x⁴/64 < 2^(-2p-128)` here (DLMF 10.65.1): `1 − tiny` rounded once.
fn kelvin_ber_tiny(p: usize, rm: RoundingMode) -> ExactNum {
    match crate::num::ExactNumNumber::from_i8(1, WORD_BIT_SIZE)
        .and_then(|b| crate::num::ExactNumNumber::round_offset(&b, crate::Sign::Neg, p, rm))
    {
        Ok(v) => ExactNum::from(v),
        Err(err) => ExactNum::nan(Some(err)),
    }
}

/// `bei(x) = x²/4 · (1 − ε)` with `0 < ε ≤ x⁴/576` (DLMF 10.65.1) for `0 < x < 2^e`.
///
/// With `xs = x·2^-e ∈ [1/2, 1)` of `w` stored bits, `us = xs²` and every rounding boundary of `us·2^(2e−2)`
/// (normal or subnormal, at `p` bits) are multiples of `2^-g`, `g = max(2w, p + 2)`, so the distance from `us`
/// to a boundary is 0 or at least `2^-g`. When `ε < 2^(4e−9) ≤ 2^-g` ([`kelvin_bei_proxy_ok`]), any offset in
/// `(0, 2^-g)` rounds the same: `us − 2^-(g+8)` is scaled back and rounded once. `ldexp` rounds into the subnormal
/// band and past it (underflow by `rm`). A wider `x` returns `None` (the Ziv path decides). `None` is answered
/// toward zero at the storage width `word_p(p)`. The result is never exact (`ε > 0`), so it is always inexact.
fn kelvin_bei_tiny(x: &ExactNum, e: i64, p: usize, rm: RoundingMode) -> Option<ExactNum> {
    let (p, rm) = if rm == RoundingMode::None {
        (word_p(p), RoundingMode::ToZero)
    } else {
        (p, rm)
    };
    let top = e.checked_mul(2)?.checked_sub(2)?;
    let w = x.mantissa_max_bit_len()?;
    let g = w.checked_mul(2)?.max(p.checked_add(2)?);
    if !kelvin_bei_proxy_ok(e, g) {
        return None;
    }
    let xs = x.ldexp_ref_body(-e, w, RoundingMode::None);
    let us = ExactNum::mul_ref_body(&xs, &xs, word_p(w.checked_mul(2)?), RoundingMode::None);
    let off = ExactNum::from_u8_body(1, WORD_BIT_SIZE).ldexp_body(
        -i64::try_from(g.checked_add(8)?).ok()?,
        WORD_BIT_SIZE,
        RoundingMode::None,
    );
    let zs = us.sub_body(&off, word_p(g.checked_add(72)?), RoundingMode::None);
    let mut v = zs.ldexp_body(top, p, rm);
    if v.is_nan() {
        return None;
    }
    v.set_inexact(true);
    Some(v)
}

/// The proxy argument of [`kelvin_bei_tiny`] holds: `2^(4e−9) ≤ 2^-g`.
fn kelvin_bei_proxy_ok(e: i64, g: usize) -> bool {
    i128::try_from(g).is_ok_and(|gi| 4 * i128::from(e) + gi <= 9)
}

fn kelvin_eval_1061(
    x: &ExactNum,
    nu: &ExactNum,
    which: KelvinWhich,
    wp: usize,
    cc: &mut Consts,
    i_series: bool,
) -> ExactNum {
    let xc = x.rounded_to(wp, RoundingMode::None);
    let nc = nu.rounded_to(wp, RoundingMode::None);
    match which {
        KelvinWhich::Ber | KelvinWhich::Bei => {
            let z = kelvin_j_arg(&xc, wp, cc);
            let n = ExactComplex::from_real_body(nc, wp);
            let j = if i_series {
                z.bessel_j_nu_body(&n, wp, RoundingMode::None, cc)
            } else {
                z.bessel_j_nu_hankel(&n, wp, RoundingMode::None, cc)
            };
            let (j_re, j_im) = j.into_parts();
            if matches!(which, KelvinWhich::Ber) {
                j_re
            } else {
                j_im
            }
        }
        KelvinWhich::Ker | KelvinWhich::Kei => {
            let z = kelvin_k_arg(&xc, wp, cc);
            let n = ExactComplex::from_real_body(nc, wp);
            let k = z.bessel_k_body(&n, wp, RoundingMode::None, cc);
            let half_pi = ExactComplex::new(
                ExactNum::new_body(wp),
                cc.pi_body(wp, RoundingMode::None)
                    .ldexp_body(-1, wp, RoundingMode::None)
                    .neg(),
            );
            let phase =
                n.mul_body(&half_pi, wp, RoundingMode::None)
                    .exp_body(wp, RoundingMode::None, cc);
            let w = phase.mul_body(&k, wp, RoundingMode::None);
            let (w_re, w_im) = w.into_parts();
            if matches!(which, KelvinWhich::Ker) {
                w_re
            } else {
                w_im
            }
        }
    }
}

/// In-domain (`x > 0`) correctly rounded 10.61 value. No precision or `|x|` cap:
/// past the exponent range the 10.67 leading term is used; otherwise a Ziv
/// loop around complex `J_ν` / `K_ν`, with the usual `2p` retry budget.
fn kelvin_positive(
    x: &ExactNum,
    nu: &ExactNum,
    which: KelvinWhich,
    p: usize,
    rm: RoundingMode,
    cc: &mut Consts,
) -> ExactNum {
    if let Some(v) = kelvin_past_exp_range(x, nu, which, p, rm, cc) {
        return v;
    }
    if let Some(v) = kelvin_hankel_q(x, nu, which, p, rm, cc) {
        return v;
    }
    if let Some(v) = kelvin_debye::kelvin_debye(x, nu, which, p, rm, cc) {
        return v;
    }
    if let Some(v) = kelvin_ber_bei_large_x(x, nu, which, p, rm, cc) {
        return v;
    }
    if let Some(v) = kelvin_small_x(x, nu, which, p, rm, cc) {
        return v;
    }
    kelvin_1061(x, nu, which, p, rm, cc, true)
}

/// Kelvin functions for `2^60 ≤ x < 2^62` and `|ν| ≥ 2^29` (exponent field above 29) with `q = ν²/x ≤ 32`, where
/// the 10.61 path's complex Hankel expansion gives up and [`kelvin_ber_bei_large_x`] (`|ν| < 2^29`) does not apply:
/// `ber + i bei = e^{ξ}/√(2πx) · (Σ (−1)^k a_k x^{-k} e^{i(θ − kπ/4)} + R)`, `ker + i kei = e^{-ξ} √(π/(2x)) ·
/// conj-phase sum` ([`kelvin_hankel_sum`], DLMF 10.17.5 / 10.40.2, the other part `e^{-2ξ}` relative). The sum stops
/// at the first term `K` with `2^⌈K/2⌉ |u_K|` (ber/bei) or `|u_K|` (ker/kei) below `2^(53 − w − f)`
/// ([`kelvin_hankel_guard`], [`kelvin_term_small`]); the remainder (10.17.14 + 10.17.15, or 10.40.11 + 10.40.12) is
/// then below `2 · 2χ(K) · 2^f · 2^(53−w−f) < 2^(60−w)` (`χ(K) < 2^5`, `K ≤ 512`). The value is `M · 2^{±n}`,
/// `n = ⌊ξ/ln 2⌋`, with `M` rounded by Ziv from [`kelvin_hankel_q_eval`] and scaled once. `p > 2^16`:
/// `NaN(PrecisionRetryExhausted)`. `None` outside the range or when the sum needs more than 512 terms (the other paths
/// decide).
fn kelvin_hankel_q(
    x: &ExactNum,
    nu: &ExactNum,
    which: KelvinWhich,
    p: usize,
    rm: RoundingMode,
    cc: &mut Consts,
) -> Option<ExactNum> {
    if !matches!(x.exponent(), Some(61 | 62)) || !nu.exponent().is_some_and(|e| e > 29) {
        return None;
    }
    let up = RoundingMode::Up;
    let anu = nu.abs_ref();
    let q = ExactNum::mul_ref_body(&anu, &anu, 64, up).div_body(x, 64, up);
    let f = kelvin_hankel_guard(
        &q,
        KELVIN_HANKEL_MAX_Q,
        matches!(which, KelvinWhich::Ber | KelvinWhich::Bei),
    )?;
    if p > KELVIN_LARGE_X_MAX_P {
        return Some(ExactNum::nan(Some(Error::PrecisionRetryExhausted)));
    }
    let w0 = 192;
    let sqrt2 = ExactNum::from_u8_body(2, w0).sqrt_body(w0, RoundingMode::None);
    let ln2 = cc.ln_2_body(w0, RoundingMode::None);
    let n = ExactNum::div_ref_body(x, &sqrt2, w0, RoundingMode::None)
        .div_body(&ln2, w0, RoundingMode::None)
        .to_i64(RoundingMode::Down)
        .ok()?;
    let n_num = ExactNum::from_word_body(u64::try_from(n).ok()?, WORD_BIT_SIZE);
    // `kelvin_hankel_q_eval` is `None` here only when `kelvin_hankel_sum` does not stop within `KELVIN_SIGN_MAX_TERMS`
    // terms (its other `?` are width conversions that cannot fail for `p ≤ 2^16` and exponents of a nonzero `t` and
    // `l1`; the bound above assumes `K ≤ 512`); that happens below `2^16` (from `p ≈ 1700` at `|ν| = 2^32`,
    // `p ≈ 5000` at `|ν| = 2^29`) and is not this method's input: the other paths decide, never `ziv_round`'s
    // `NaN(InvalidArgument)`.
    let mut no_sum = false;
    let m = ziv_round(p, rm, |wp| {
        let r = kelvin_hankel_q_eval(x, nu, which, &n_num, f, wp, cc);
        no_sum |= r.is_none();
        r
    });
    if no_sum {
        return None;
    }
    if !finite(&m) {
        return Some(m);
    }
    let scale = match which {
        KelvinWhich::Ber | KelvinWhich::Bei => n,
        KelvinWhich::Ker | KelvinWhich::Kei => -n,
    };
    let mut v = m.ldexp_body(scale, p, rm);
    v.set_inexact(true);
    Some(v)
}

/// Correct bits of `M` from [`kelvin_hankel_q_eval`] at width `w` for a sum `t` (exponent `et`) with
/// `L = Σ|u_k|` (exponent `el`): the reduction of `θ` (`|θ| < 2^63`) costs `2^(64−w)` in `cos θ`, `sin θ`, each
/// weighted by `|A| + |B| ≤ 2L`; the `4K ≤ 2^11` additions `2^(11−w) L`; the tail `2^(60−w)`; so the error of `t`
/// is below `2^(67−w)(L + 1) ≤ 2^(68−w+el)`, relative `2^(69−w+el−et)`, and the prefactor adds `2^(67−w)` relative;
/// 4 bits of margin.
fn kelvin_hankel_q_good(w: i64, et: i64, el: i64) -> i64 {
    w + et - el.max(1) - 74
}

/// `M = e^{±(ξ − n ln 2)} · (prefactor) · t` at `wp` bits and its correct bits (see [`kelvin_hankel_q`]).
fn kelvin_hankel_q_eval(
    x: &ExactNum,
    nu: &ExactNum,
    which: KelvinWhich,
    n_num: &ExactNum,
    f: i64,
    wp: usize,
    cc: &mut Consts,
) -> Option<(ExactNum, i64)> {
    let fu = usize::try_from(f).ok()?;
    let w = word_p(wp.checked_add(WORD_BIT_SIZE)?.checked_add(fu)?);
    let wi = i64::try_from(w).ok()?;
    let none = RoundingMode::None;
    let sqrt2 = ExactNum::from_u8_body(2, w).sqrt_body(w, none);
    let xi = ExactNum::div_ref_body(x, &sqrt2, w, none);
    let ln2 = cc.ln_2_body(w, none);
    let r = ExactNum::sub_ref_body(&xi, &ExactNum::mul_ref_body(n_num, &ln2, w, none), w, none);
    let pi = cc.pi_body(w, none);
    let half_pi_nu = ExactNum::mul_ref_body(nu, &pi, w, none).ldexp_body(-1, w, none);
    let eighth = pi.ldexp_ref_body(-3, w, none);
    let bessel = matches!(which, KelvinWhich::Ber | KelvinWhich::Bei);
    let theta = if bessel {
        xi.add_body(&half_pi_nu, w, none).sub_body(&eighth, w, none)
    } else {
        xi.add_body(&half_pi_nu, w, none).add_body(&eighth, w, none)
    };
    let c = theta.cos_body(w, none, cc);
    let s = theta.sin_body(w, none, cc);
    let (t, l1) = kelvin_hankel_sum(x, nu, which, &c, &s, 53 - wi - f, w)?;
    if t.is_zero() {
        return Some((t, 0));
    }
    let good = kelvin_hankel_q_good(wi, t.exponent()?, l1.exponent()?);
    let two_x = x.ldexp_ref_body(1, w, none);
    let m = if bessel {
        let er = r.exp_body(w, none, cc);
        let two_pi_x = ExactNum::mul_ref_body(&pi, &two_x, w, none);
        ExactNum::mul_ref_body(&t, &er, w, none).div_body(&two_pi_x.sqrt_body(w, none), w, none)
    } else {
        let er = r.neg().exp_body(w, none, cc);
        let ratio = pi.div_body(&two_x, w, none).sqrt_body(w, none);
        ExactNum::mul_ref_body(&t, &er, w, none).mul_body(&ratio, w, none)
    };
    Some((m, good))
}

/// The 10.61 value in a Ziv loop; `i_series = false` keeps complex `J_ν` on its Hankel expansion (see
/// [`ExactComplex::bessel_j_nu_hankel`]; `Ber` / `Bei` only).
fn kelvin_1061(
    x: &ExactNum,
    nu: &ExactNum,
    which: KelvinWhich,
    p: usize,
    rm: RoundingMode,
    cc: &mut Consts,
    i_series: bool,
) -> ExactNum {
    let mut p_inc = WORD_BIT_SIZE;
    let Some(mut p_wrk) = p.checked_add(WORD_BIT_SIZE) else {
        return cat_nan();
    };
    p_wrk = word_p(p_wrk);
    loop {
        let Some(p_x) = p_wrk.checked_add(WORD_BIT_SIZE.saturating_mul(2)) else {
            return ExactNum::nan(Some(Error::InvalidArgument));
        };
        let mut v = kelvin_eval_1061(x, nu, which, p_x, cc, i_series);
        if v.is_nan() {
            return v;
        }
        if !finite(&v) {
            return v;
        }
        if v.try_set_precision_body(p, rm, p_wrk) {
            return v;
        }
        if bump_prec_retry(&mut p_wrk, &mut p_inc, p).is_err() {
            return ExactNum::nan(Some(Error::PrecisionRetryExhausted));
        }
    }
}

impl ExactNum {
    /// Scorer \(\mathrm{Gi}(\mathrm{self})\). Entire; NaN in → NaN out.
    /// \(\mathrm{Gi}(+\infty)=+0\) (DLMF 9.12.25). \(\mathrm{Gi}(-\infty)=+0\)
    /// (9.12.11, 9.12.27, 9.7.9–11: the \(x^{-1/4}\) oscillation tends to 0).
    ///
    /// # Precision
    ///
    /// - Algorithm: Taylor series of \(w''-xw=-1/\pi\) with a geometric tail bound and guard
    ///   bits for its cancellation; Watson's lemma (DLMF 9.12.27, remainder below
    ///   \(c_K(2/\sqrt3)^{3K+1}\)) for large `+x`, stopped where that bound is smallest;
    ///   \(\mathrm{Bi}-\mathrm{Hi}\) with Watson's \(\mathrm{Hi}(-y)\) (DLMF 9.12.29) for large `-x`;
    ///   \(1/(\pi x)\) directly once \(x^3\) passes the working precision.
    /// - Bound: Ziv correct-rounding; NaN past `8p + 16384` working bits.
    ///
    /// Accuracy: correctly-rounded
    pub fn scorer_gi(&self, p: usize, rm: RoundingMode, cc: &mut Consts) -> Self {
        if !crate::defs::precision_in_range(p) {
            return crate::defs::Refuse::refused();
        }
        self.scorer_gi_body(p, rm, cc)
    }

    /// Body of [`Self::scorer_gi`]: the same computation without the ceiling check, for the kernels at
    /// working widths up to `MAX_INTERNAL_WORKING_WIDTH`.
    pub(crate) fn scorer_gi_body(&self, p: usize, rm: RoundingMode, cc: &mut Consts) -> Self {
        let this = self.exact_copy_ext();
        Self::round_exact(self.inexact_accumulated(), p, rm, |q, r| {
            this.scorer_gi_word(q, r, cc)
        })
    }

    /// Word-precision implementation of [`Self::scorer_gi`].
    fn scorer_gi_word(&self, p: usize, rm: RoundingMode, cc: &mut Consts) -> Self {
        if self.is_nan() {
            return self.clone();
        }
        // DLMF 9.12.25: Gi(+∞)=+0. DLMF 9.12.11 + 9.12.27 + 9.7.9–11:
        // Gi(−∞)=+0 (the x^{-1/4} oscillation tends to 0; no eventual sign).
        if self.is_inf() {
            return plus_zero(p);
        }
        let x = self;
        ziv_round(p, rm, |wp| {
            if !x.is_negative() {
                if !x.is_zero() {
                    if let Some(r) = scorer_watson(x, false, wp, cc) {
                        return Some(r);
                    }
                }
                return scorer_taylor(x, false, wp, cc);
            }
            let y = x.neg_ref();
            match scorer_watson(&y, true, wp, cc) {
                Some((h, gh)) => {
                    let bi = x.bi_body(wp, RoundingMode::None, cc);
                    let eb = bi.exponent()? - wp as i64 + 1;
                    let eh = h.exponent()? - gh - 1;
                    Some(diff_good(&bi, eb, &h, eh, wp))
                }
                None => scorer_taylor(x, false, wp, cc),
            }
        })
    }

    /// Scorer \(\mathrm{Hi}(\mathrm{self})=\mathrm{Bi}(\mathrm{self})-\mathrm{Gi}(\mathrm{self})\).
    /// \(\mathrm{Hi}(+\infty)=+\infty\) (DLMF 9.12.29). \(\mathrm{Hi}(-\infty)=+0\)
    /// (9.12.27, leading term \(1/(\pi x)\)).
    ///
    /// # Precision
    ///
    /// - Algorithm: Taylor series of \(w''-xw=1/\pi\) (tail bound, cancellation guard);
    ///   Watson's lemma (DLMF 9.12.29, alternating remainder) for large `-x`;
    ///   \(\mathrm{Bi}-\mathrm{Gi}\) with Watson's \(\mathrm{Gi}\) for large `+x`; overflow
    ///   follows \(\mathrm{Bi}\).
    /// - Bound: Ziv correct-rounding; NaN past `8p + 16384` working bits.
    ///
    /// Accuracy: correctly-rounded
    pub fn scorer_hi(&self, p: usize, rm: RoundingMode, cc: &mut Consts) -> Self {
        if !crate::defs::precision_in_range(p) {
            return crate::defs::Refuse::refused();
        }
        self.scorer_hi_body(p, rm, cc)
    }

    /// Body of [`Self::scorer_hi`]: the same computation without the ceiling check, for the kernels at
    /// working widths up to `MAX_INTERNAL_WORKING_WIDTH`.
    pub(crate) fn scorer_hi_body(&self, p: usize, rm: RoundingMode, cc: &mut Consts) -> Self {
        let this = self.exact_copy_ext();
        Self::round_exact(self.inexact_accumulated(), p, rm, |q, r| {
            this.scorer_hi_word(q, r, cc)
        })
    }

    /// Word-precision implementation of [`Self::scorer_hi`].
    fn scorer_hi_word(&self, p: usize, rm: RoundingMode, cc: &mut Consts) -> Self {
        if self.is_nan() {
            return self.clone();
        }
        // DLMF 9.12.29: Hi(+∞)=+∞. DLMF 9.12.27: Hi(−∞)=+0 (∼1/(πx)).
        if self.is_inf_pos() {
            return signed_inf(false);
        }
        if self.is_inf_neg() {
            return plus_zero(p);
        }
        if self.is_positive() {
            // Hi = Bi - Gi with 0 < Gi < 1/(pi x): when Bi overflows, so does Hi.
            let b = self.bi_body(p, rm, cc);
            if b.is_inf() || b.exponent() == Some(crate::defs::EXPONENT_MAX) {
                return b;
            }
        }
        let x = self;
        ziv_round(p, rm, |wp| {
            if !x.is_positive() {
                if !x.is_zero() {
                    if let Some(r) = scorer_watson(&x.neg_ref(), true, wp, cc) {
                        return Some(r);
                    }
                }
                return scorer_taylor(x, true, wp, cc);
            }
            match scorer_watson(x, false, wp, cc) {
                Some((g, gg)) => {
                    let bi = x.bi_body(wp, RoundingMode::None, cc);
                    if !finite(&bi) {
                        return None;
                    }
                    let eb = bi.exponent()? - wp as i64 + 1;
                    let eg = g.exponent()? - gg - 1;
                    Some(diff_good(&bi, eb, &g, eg, wp))
                }
                None => scorer_taylor(x, true, wp, cc),
            }
        })
    }

    /// Kelvin \(\mathrm{ber}_\nu(\mathrm{self})=\mathrm{Re}\,J_\nu(x e^{3\pi i/4})\) (DLMF 10.61.1).
    ///
    /// The real API follows DLMF 10.61 (`x ≥ 0`) and P20 / DOM-07. At `x = ±0`:
    /// `ber(0) = 1`, `ber_n(0) = 0` for integer `n ≠ 0`, `ber_ν(0) = 0` for `ν > 0`,
    /// and a signed infinity for non-integer `ν < 0` from the small-`z` limit of `J_ν`.
    /// For `x < 0`, the integer reflection `ber_n(−x) = (−1)^n ber_n(x)` (10.61.5);
    /// otherwise `NaN(InvalidArgument)`. `ber_ν(+∞)` has no limit → `NaN(InvalidArgument)`.
    /// In-domain values use complex `J_ν` at the 10.61 argument (Arb `acb_hypgeom_bessel_j`).
    ///
    /// # Precision
    ///
    /// - Algorithm: DLMF 10.61 via complex `J_ν`; DLMF 10.67 leading term when `x/√2`
    ///   is past the exponent range.
    /// - Bound: Ziv on the real part (`prec_retry_budget`; no domain or precision cap).
    ///
    /// Accuracy: correctly-rounded
    pub fn kelvin_ber_nu(&self, nu: &Self, p: usize, rm: RoundingMode, cc: &mut Consts) -> Self {
        if !crate::defs::precision_in_range(p) {
            return crate::defs::Refuse::refused();
        }
        self.kelvin_ber_nu_body(nu, p, rm, cc)
    }

    /// Body of [`Self::kelvin_ber_nu`]: the same computation without the ceiling check, for the kernels at
    /// working widths up to `MAX_INTERNAL_WORKING_WIDTH`.
    pub(crate) fn kelvin_ber_nu_body(
        &self,
        nu: &Self,
        p: usize,
        rm: RoundingMode,
        cc: &mut Consts,
    ) -> Self {
        let this = self.exact_copy_ext();
        let nu_c = nu.exact_copy_ext();
        Self::round_exact(
            self.inexact_accumulated() || nu.inexact_accumulated(),
            p,
            rm,
            |q, r| this.kelvin_ber_nu_word(&nu_c, q, r, cc),
        )
    }

    /// Word-precision implementation of [`Self::kelvin_ber_nu`].
    fn kelvin_ber_nu_word(&self, nu: &Self, p: usize, rm: RoundingMode, cc: &mut Consts) -> Self {
        if let Some(v) = kelvin_edge(self, nu, KelvinWhich::Ber, p, rm, cc) {
            return v;
        }
        let arg_abs;
        let (arg, flip): (&Self, bool) = if self.is_negative() {
            arg_abs = self.abs_ref();
            (&arg_abs, is_odd_integer(nu))
        } else {
            (self, false)
        };
        // f(-x) = -f(x) for odd nu: round f(x) in the mirrored mode (Up <-> Down), then negate.
        if flip {
            kelvin_positive(arg, nu, KelvinWhich::Ber, p, invert_rm_for_sign(rm), cc).neg()
        } else {
            kelvin_positive(arg, nu, KelvinWhich::Ber, p, rm, cc)
        }
    }

    /// Kelvin \(\mathrm{bei}_\nu(\mathrm{self})=\mathrm{Im}\,J_\nu(x e^{3\pi i/4})\) (DLMF 10.61.1).
    ///
    /// Domain as [`Self::kelvin_ber_nu`]: `bei(0) = 0`, integer `bei_n(0) = 0`, signed
    /// infinities for non-integer `ν < 0`, the reflection `bei_n(−x) = (−1)^n bei_n(x)`,
    /// and `NaN(InvalidArgument)` for a non-integer negative argument or at `+∞`.
    ///
    /// # Precision
    ///
    /// - Algorithm: DLMF 10.61 via complex `J_ν`; DLMF 10.67 leading term when `x/√2`
    ///   is past the exponent range.
    /// - Bound: Ziv on the imaginary part (`prec_retry_budget`; no domain or precision cap).
    ///
    /// Accuracy: correctly-rounded
    pub fn kelvin_bei_nu(&self, nu: &Self, p: usize, rm: RoundingMode, cc: &mut Consts) -> Self {
        if !crate::defs::precision_in_range(p) {
            return crate::defs::Refuse::refused();
        }
        self.kelvin_bei_nu_body(nu, p, rm, cc)
    }

    /// Body of [`Self::kelvin_bei_nu`]: the same computation without the ceiling check, for the kernels at
    /// working widths up to `MAX_INTERNAL_WORKING_WIDTH`.
    pub(crate) fn kelvin_bei_nu_body(
        &self,
        nu: &Self,
        p: usize,
        rm: RoundingMode,
        cc: &mut Consts,
    ) -> Self {
        let this = self.exact_copy_ext();
        let nu_c = nu.exact_copy_ext();
        Self::round_exact(
            self.inexact_accumulated() || nu.inexact_accumulated(),
            p,
            rm,
            |q, r| this.kelvin_bei_nu_word(&nu_c, q, r, cc),
        )
    }

    /// Word-precision implementation of [`Self::kelvin_bei_nu`].
    fn kelvin_bei_nu_word(&self, nu: &Self, p: usize, rm: RoundingMode, cc: &mut Consts) -> Self {
        if let Some(v) = kelvin_edge(self, nu, KelvinWhich::Bei, p, rm, cc) {
            return v;
        }
        let arg_abs;
        let (arg, flip): (&Self, bool) = if self.is_negative() {
            arg_abs = self.abs_ref();
            (&arg_abs, is_odd_integer(nu))
        } else {
            (self, false)
        };
        // f(-x) = -f(x) for odd nu: round f(x) in the mirrored mode (Up <-> Down), then negate.
        if flip {
            kelvin_positive(arg, nu, KelvinWhich::Bei, p, invert_rm_for_sign(rm), cc).neg()
        } else {
            kelvin_positive(arg, nu, KelvinWhich::Bei, p, rm, cc)
        }
    }

    /// Kelvin \(\mathrm{ker}_\nu(\mathrm{self})=\mathrm{Re}\,e^{-\nu\pi i/2}K_\nu(x e^{\pi i/4})\)
    /// (DLMF 10.61.2).
    ///
    /// The real API follows DLMF 10.61 and P20 / DOM-07. `ker(0) = +∞` (a simple pole);
    /// the sign of `ker_ν(0)` is the small-`z` limit of 10.61.2 (`ker_1(0) = −∞`).
    /// `x < 0` is outside the real domain → `NaN(InvalidArgument)`. `ker_ν(+∞) = +0`.
    /// In-domain values use complex `K_ν` at the 10.61 argument (Arb `acb_hypgeom_bessel_k`).
    ///
    /// # Precision
    ///
    /// - Algorithm: DLMF 10.61 via complex `K_ν`; DLMF 10.67 leading term when `x/√2`
    ///   is past the exponent range.
    /// - Bound: Ziv on the real part (`prec_retry_budget`; no domain or precision cap).
    ///
    /// Accuracy: correctly-rounded
    pub fn kelvin_ker_nu(&self, nu: &Self, p: usize, rm: RoundingMode, cc: &mut Consts) -> Self {
        if !crate::defs::precision_in_range(p) {
            return crate::defs::Refuse::refused();
        }
        self.kelvin_ker_nu_body(nu, p, rm, cc)
    }

    /// Body of [`Self::kelvin_ker_nu`]: the same computation without the ceiling check, for the kernels at
    /// working widths up to `MAX_INTERNAL_WORKING_WIDTH`.
    pub(crate) fn kelvin_ker_nu_body(
        &self,
        nu: &Self,
        p: usize,
        rm: RoundingMode,
        cc: &mut Consts,
    ) -> Self {
        let this = self.exact_copy_ext();
        let nu_c = nu.exact_copy_ext();
        Self::round_exact(
            self.inexact_accumulated() || nu.inexact_accumulated(),
            p,
            rm,
            |q, r| this.kelvin_ker_nu_word(&nu_c, q, r, cc),
        )
    }

    /// Word-precision implementation of [`Self::kelvin_ker_nu`].
    fn kelvin_ker_nu_word(&self, nu: &Self, p: usize, rm: RoundingMode, cc: &mut Consts) -> Self {
        if let Some(v) = kelvin_edge(self, nu, KelvinWhich::Ker, p, rm, cc) {
            return v;
        }
        kelvin_positive(self, nu, KelvinWhich::Ker, p, rm, cc)
    }

    /// Kelvin \(\mathrm{kei}_\nu(\mathrm{self})=\mathrm{Im}\,e^{-\nu\pi i/2}K_\nu(x e^{\pi i/4})\)
    /// (DLMF 10.61.2).
    ///
    /// Domain as [`Self::kelvin_ker_nu`], except `kei(0) = −π/4` (finite, not a pole) and
    /// `kei_1(0) = −∞`. `x < 0` → `NaN(InvalidArgument)`. `kei_ν(+∞) = +0`.
    ///
    /// # Precision
    ///
    /// - Algorithm: DLMF 10.61 via complex `K_ν`; DLMF 10.67 leading term when `x/√2`
    ///   is past the exponent range.
    /// - Bound: Ziv on the imaginary part (`prec_retry_budget`; no domain or precision cap).
    ///
    /// Accuracy: correctly-rounded
    pub fn kelvin_kei_nu(&self, nu: &Self, p: usize, rm: RoundingMode, cc: &mut Consts) -> Self {
        if !crate::defs::precision_in_range(p) {
            return crate::defs::Refuse::refused();
        }
        self.kelvin_kei_nu_body(nu, p, rm, cc)
    }

    /// Body of [`Self::kelvin_kei_nu`]: the same computation without the ceiling check, for the kernels at
    /// working widths up to `MAX_INTERNAL_WORKING_WIDTH`.
    pub(crate) fn kelvin_kei_nu_body(
        &self,
        nu: &Self,
        p: usize,
        rm: RoundingMode,
        cc: &mut Consts,
    ) -> Self {
        let this = self.exact_copy_ext();
        let nu_c = nu.exact_copy_ext();
        Self::round_exact(
            self.inexact_accumulated() || nu.inexact_accumulated(),
            p,
            rm,
            |q, r| this.kelvin_kei_nu_word(&nu_c, q, r, cc),
        )
    }

    /// Word-precision implementation of [`Self::kelvin_kei_nu`].
    fn kelvin_kei_nu_word(&self, nu: &Self, p: usize, rm: RoundingMode, cc: &mut Consts) -> Self {
        if let Some(v) = kelvin_edge(self, nu, KelvinWhich::Kei, p, rm, cc) {
            return v;
        }
        kelvin_positive(self, nu, KelvinWhich::Kei, p, rm, cc)
    }

    /// Order-0 Kelvin \(\mathrm{ber}(\mathrm{self})\).
    ///
    /// Accuracy: correctly-rounded
    pub fn kelvin_ber(&self, p: usize, rm: RoundingMode, cc: &mut Consts) -> Self {
        if !crate::defs::precision_in_range(p) {
            return crate::defs::Refuse::refused();
        }
        self.kelvin_ber_body(p, rm, cc)
    }

    /// Body of [`Self::kelvin_ber`]: the same computation without the ceiling check, for the kernels at
    /// working widths up to `MAX_INTERNAL_WORKING_WIDTH`.
    pub(crate) fn kelvin_ber_body(&self, p: usize, rm: RoundingMode, cc: &mut Consts) -> Self {
        let this = self.exact_copy_ext();
        Self::round_exact(self.inexact_accumulated(), p, rm, |q, r| {
            this.kelvin_ber_word(q, r, cc)
        })
    }

    /// Word-precision implementation of [`Self::kelvin_ber`].
    fn kelvin_ber_word(&self, p: usize, rm: RoundingMode, cc: &mut Consts) -> Self {
        self.kelvin_ber_nu_body(&ExactNum::new_body(p), p, rm, cc)
    }

    /// Order-0 Kelvin \(\mathrm{bei}(\mathrm{self})\).
    ///
    /// Accuracy: correctly-rounded
    pub fn kelvin_bei(&self, p: usize, rm: RoundingMode, cc: &mut Consts) -> Self {
        if !crate::defs::precision_in_range(p) {
            return crate::defs::Refuse::refused();
        }
        self.kelvin_bei_body(p, rm, cc)
    }

    /// Body of [`Self::kelvin_bei`]: the same computation without the ceiling check, for the kernels at
    /// working widths up to `MAX_INTERNAL_WORKING_WIDTH`.
    pub(crate) fn kelvin_bei_body(&self, p: usize, rm: RoundingMode, cc: &mut Consts) -> Self {
        let this = self.exact_copy_ext();
        Self::round_exact(self.inexact_accumulated(), p, rm, |q, r| {
            this.kelvin_bei_word(q, r, cc)
        })
    }

    /// Word-precision implementation of [`Self::kelvin_bei`].
    fn kelvin_bei_word(&self, p: usize, rm: RoundingMode, cc: &mut Consts) -> Self {
        self.kelvin_bei_nu_body(&ExactNum::new_body(p), p, rm, cc)
    }

    /// Order-0 Kelvin \(\mathrm{ker}(\mathrm{self})\).
    ///
    /// Accuracy: correctly-rounded
    pub fn kelvin_ker(&self, p: usize, rm: RoundingMode, cc: &mut Consts) -> Self {
        if !crate::defs::precision_in_range(p) {
            return crate::defs::Refuse::refused();
        }
        self.kelvin_ker_body(p, rm, cc)
    }

    /// Body of [`Self::kelvin_ker`]: the same computation without the ceiling check, for the kernels at
    /// working widths up to `MAX_INTERNAL_WORKING_WIDTH`.
    pub(crate) fn kelvin_ker_body(&self, p: usize, rm: RoundingMode, cc: &mut Consts) -> Self {
        let this = self.exact_copy_ext();
        Self::round_exact(self.inexact_accumulated(), p, rm, |q, r| {
            this.kelvin_ker_word(q, r, cc)
        })
    }

    /// Word-precision implementation of [`Self::kelvin_ker`].
    fn kelvin_ker_word(&self, p: usize, rm: RoundingMode, cc: &mut Consts) -> Self {
        self.kelvin_ker_nu_body(&ExactNum::new_body(p), p, rm, cc)
    }

    /// Order-0 Kelvin \(\mathrm{kei}(\mathrm{self})\).
    ///
    /// Accuracy: correctly-rounded
    pub fn kelvin_kei(&self, p: usize, rm: RoundingMode, cc: &mut Consts) -> Self {
        if !crate::defs::precision_in_range(p) {
            return crate::defs::Refuse::refused();
        }
        self.kelvin_kei_body(p, rm, cc)
    }

    /// Body of [`Self::kelvin_kei`]: the same computation without the ceiling check, for the kernels at
    /// working widths up to `MAX_INTERNAL_WORKING_WIDTH`.
    pub(crate) fn kelvin_kei_body(&self, p: usize, rm: RoundingMode, cc: &mut Consts) -> Self {
        let this = self.exact_copy_ext();
        Self::round_exact(self.inexact_accumulated(), p, rm, |q, r| {
            this.kelvin_kei_word(q, r, cc)
        })
    }

    /// Word-precision implementation of [`Self::kelvin_kei`].
    fn kelvin_kei_word(&self, p: usize, rm: RoundingMode, cc: &mut Consts) -> Self {
        self.kelvin_kei_nu_body(&ExactNum::new_body(p), p, rm, cc)
    }

    /// Struve \(\mathbf{H}_\nu(\mathrm{self})\).
    ///
    /// # Precision
    ///
    /// - Algorithm: power series (DLMF 11.2.1) with a tail bound and cancellation guard;
    ///   DLMF 11.6.1 (\(Y_\nu+K_\nu\)) only when \(z>0\) and \(m\ge\nu-1/2\), so the remainder
    ///   is of the same sign as and no larger than the first omitted term.
    ///
    /// Accuracy: unspecified
    pub fn struve_h(&self, nu: &Self, p: usize, rm: RoundingMode, cc: &mut Consts) -> Self {
        if !crate::defs::precision_in_range(p) {
            return crate::defs::Refuse::refused();
        }
        self.struve_h_body(nu, p, rm, cc)
    }

    /// Body of [`Self::struve_h`]: the same computation without the ceiling check, for the kernels at
    /// working widths up to `MAX_INTERNAL_WORKING_WIDTH`.
    pub(crate) fn struve_h_body(
        &self,
        nu: &Self,
        p: usize,
        rm: RoundingMode,
        cc: &mut Consts,
    ) -> Self {
        let this = self.exact_copy_ext();
        let nu_c = nu.exact_copy_ext();
        Self::round_exact(
            self.inexact_accumulated() || nu.inexact_accumulated(),
            p,
            rm,
            |q, r| this.struve_h_word(&nu_c, q, r, cc),
        )
    }

    /// Word-precision implementation of [`Self::struve_h`].
    fn struve_h_word(&self, nu: &Self, p: usize, rm: RoundingMode, cc: &mut Consts) -> Self {
        catalog_aws::struve_h_word(self, nu, p, rm, cc)
    }

    /// Anger \(\mathbf{J}_\nu(\mathrm{self})\). Integer \(\nu\) reduces to Bessel \(J\).
    ///
    /// # Precision
    ///
    /// - Algorithm: Maclaurin series (DLMF 11.10.8–11) with a tail bound and cancellation
    ///   guard; for large \(z>0\), DLMF 11.10.15 with \(A_\nu\) from the Laplace / Watson
    ///   expansion (DLMF 11.11.4) and a Cauchy remainder, else Taylor panels.
    ///   Negative \(z\) uses DLMF 11.10.12. \(z=0\) uses the closed form \(\sin(\nu\pi)/(\nu\pi)\).
    ///
    /// Accuracy: unspecified
    pub fn anger_j(&self, nu: &Self, p: usize, rm: RoundingMode, cc: &mut Consts) -> Self {
        if !crate::defs::precision_in_range(p) {
            return crate::defs::Refuse::refused();
        }
        self.anger_j_body(nu, p, rm, cc)
    }

    /// Body of [`Self::anger_j`]: the same computation without the ceiling check, for the kernels at
    /// working widths up to `MAX_INTERNAL_WORKING_WIDTH`.
    pub(crate) fn anger_j_body(
        &self,
        nu: &Self,
        p: usize,
        rm: RoundingMode,
        cc: &mut Consts,
    ) -> Self {
        let this = self.exact_copy_ext();
        let nu_c = nu.exact_copy_ext();
        Self::round_exact(
            self.inexact_accumulated() || nu.inexact_accumulated(),
            p,
            rm,
            |q, r| this.anger_j_word(&nu_c, q, r, cc),
        )
    }

    /// Word-precision implementation of [`Self::anger_j`].
    fn anger_j_word(&self, nu: &Self, p: usize, rm: RoundingMode, cc: &mut Consts) -> Self {
        catalog_aws::anger_j_word(self, nu, p, rm, cc)
    }

    /// Weber \(\mathbf{E}_\nu(\mathrm{self})\).
    ///
    /// # Precision
    ///
    /// - Algorithm: Maclaurin series (DLMF 11.10.8–11) with a tail bound and cancellation
    ///   guard; for large \(z>0\), DLMF 11.10.16 with \(A_\nu\) from the Laplace / Watson
    ///   expansion (DLMF 11.11.4) and a Cauchy remainder, else Taylor panels.
    ///   Negative \(z\) uses DLMF 11.10.12. \(z=0\) uses the closed form
    ///   \((1-\cos(\nu\pi))/(\nu\pi)\).
    ///
    /// Accuracy: unspecified
    pub fn weber_e(&self, nu: &Self, p: usize, rm: RoundingMode, cc: &mut Consts) -> Self {
        if !crate::defs::precision_in_range(p) {
            return crate::defs::Refuse::refused();
        }
        self.weber_e_body(nu, p, rm, cc)
    }

    /// Body of [`Self::weber_e`]: the same computation without the ceiling check, for the kernels at
    /// working widths up to `MAX_INTERNAL_WORKING_WIDTH`.
    pub(crate) fn weber_e_body(
        &self,
        nu: &Self,
        p: usize,
        rm: RoundingMode,
        cc: &mut Consts,
    ) -> Self {
        let this = self.exact_copy_ext();
        let nu_c = nu.exact_copy_ext();
        Self::round_exact(
            self.inexact_accumulated() || nu.inexact_accumulated(),
            p,
            rm,
            |q, r| this.weber_e_word(&nu_c, q, r, cc),
        )
    }

    /// Word-precision implementation of [`Self::weber_e`].
    fn weber_e_word(&self, nu: &Self, p: usize, rm: RoundingMode, cc: &mut Consts) -> Self {
        catalog_aws::weber_e_word(self, nu, p, rm, cc)
    }

    /// Clausen \(\mathrm{Cl}_2(\mathrm{self})=\sum_{k\ge1}\sin(k\theta)/k^2=-\int_0^\theta\ln\lvert 2\sin(t/2)\rvert\,dt\).
    ///
    /// Accuracy: unspecified
    pub fn clausen_cl2(&self, p: usize, rm: RoundingMode, cc: &mut Consts) -> Self {
        if !crate::defs::precision_in_range(p) {
            return crate::defs::Refuse::refused();
        }
        self.clausen_cl2_body(p, rm, cc)
    }

    /// Body of [`Self::clausen_cl2`]: the same computation without the ceiling check, for the kernels at
    /// working widths up to `MAX_INTERNAL_WORKING_WIDTH`.
    pub(crate) fn clausen_cl2_body(&self, p: usize, rm: RoundingMode, cc: &mut Consts) -> Self {
        let this = self.exact_copy_ext();
        Self::round_exact(self.inexact_accumulated(), p, rm, |q, r| {
            this.clausen_cl2_word(q, r, cc)
        })
    }

    /// Word-precision implementation of [`Self::clausen_cl2`].
    fn clausen_cl2_word(&self, p: usize, rm: RoundingMode, cc: &mut Consts) -> Self {
        if !finite(self) {
            return cat_nan();
        }
        if self.is_zero() {
            return finish_ref(self, p, rm);
        }
        let wrk = work_p(p);
        let Some((th, u)) = clausen_reduce(self, wrk, cc) else {
            return cat_nan();
        };
        let bits = word_p(p).saturating_add(32);
        let third = cc.pi_body(wrk, RoundingMode::None).div_body(
            &ExactNum::from_u8_body(3, wrk),
            wrk,
            RoundingMode::None,
        );
        if matches!(u.compare(&third), Some(c) if c >= 0) {
            // |θ| ≤ 2π/3: the Bernoulli series directly (θ carries wrk relative bits).
            return finish(clausen_cl2_series(&th, wrk, bits, cc), p, rm);
        }
        // |θ| = π − u, u < π/3: Cl2(π − u) = Cl2(u) − Cl2(2u)/2 (odd in θ). The u ln u parts cancel to
        // u ln 2, losing log2|ln u| bits; the guard covers them so the zero at ±π keeps relative accuracy.
        let eu = u.exponent().unwrap_or(0).min(0).unsigned_abs() as usize;
        let pw = word_p(
            wrk.saturating_add(64)
                .saturating_add(usize::BITS as usize - eu.leading_zeros() as usize),
        );
        let two_u = ExactNum::from_u8_body(2, pw).mul_body(&u, pw, RoundingMode::None);
        let a = clausen_cl2_series(&u, pw, bits.saturating_add(pw - wrk), cc);
        let b = clausen_cl2_series(&two_u, pw, bits.saturating_add(pw - wrk), cc);
        let v = a.sub_body(
            &b.div_body(&ExactNum::from_u8_body(2, pw), pw, RoundingMode::None),
            pw,
            RoundingMode::None,
        );
        finish(if th.is_negative() { v.neg() } else { v }, p, rm)
    }

    /// Clausen \(\mathrm{Cl}_3(\mathrm{self})=\sum_{k\ge1}\cos(k\theta)/k^3=\zeta(3)-\int_0^\theta\mathrm{Cl}_2(t)\,dt\).
    ///
    /// Accuracy: unspecified
    pub fn clausen_cl3(&self, p: usize, rm: RoundingMode, cc: &mut Consts) -> Self {
        if !crate::defs::precision_in_range(p) {
            return crate::defs::Refuse::refused();
        }
        self.clausen_cl3_body(p, rm, cc)
    }

    /// Body of [`Self::clausen_cl3`]: the same computation without the ceiling check, for the kernels at
    /// working widths up to `MAX_INTERNAL_WORKING_WIDTH`.
    pub(crate) fn clausen_cl3_body(&self, p: usize, rm: RoundingMode, cc: &mut Consts) -> Self {
        let this = self.exact_copy_ext();
        Self::round_exact(self.inexact_accumulated(), p, rm, |q, r| {
            this.clausen_cl3_word(q, r, cc)
        })
    }

    /// Word-precision implementation of [`Self::clausen_cl3`].
    fn clausen_cl3_word(&self, p: usize, rm: RoundingMode, cc: &mut Consts) -> Self {
        if !finite(self) {
            return cat_nan();
        }
        let wrk = work_p(p);
        if self.is_zero() {
            let z3 = zeta3(wrk, cc);
            return finish(z3, p, rm);
        }
        // Cl3 has zeros inside (0, π): the series' absolute error is widened until it sits
        // below the value's own last bits.
        let mut extra = 0usize;
        loop {
            let w = word_p(wrk.saturating_add(extra));
            let Some((th, u)) = clausen_reduce(self, w, cc) else {
                return cat_nan();
            };
            let bits = word_p(p).saturating_add(32).saturating_add(extra);
            let third = cc.pi_body(w, RoundingMode::None).div_body(
                &ExactNum::from_u8_body(3, w),
                w,
                RoundingMode::None,
            );
            let v = if matches!(u.compare(&third), Some(c) if c >= 0) {
                clausen_cl3_series(&th.abs(), w, bits, cc)
            } else {
                // Cl3(π − u) = Cl3(2u)/4 − Cl3(u), both arguments ≤ 2π/3.
                let two_u = ExactNum::from_u8_body(2, w).mul_body(&u, w, RoundingMode::None);
                clausen_cl3_series(&two_u, w, bits, cc)
                    .div_body(&ExactNum::from_u8_body(4, w), w, RoundingMode::None)
                    .sub_body(&clausen_cl3_series(&u, w, bits, cc), w, RoundingMode::None)
            };
            if v.is_nan() {
                return v;
            }
            let need = match v.exponent() {
                Some(e) if !v.is_zero() => (-e).max(0) as usize + 16,
                _ => extra.saturating_mul(2).max(64),
            };
            if extra >= need {
                return finish(v, p, rm);
            }
            extra = need;
        }
    }

    /// Hurwitz \(\zeta(s,a)\) for integer \(s\ge 2\) and \(a>0\). `self` is \(s\).
    ///
    /// Accuracy: unspecified
    pub fn hurwitz_zeta(&self, a: &Self, p: usize, rm: RoundingMode, cc: &mut Consts) -> Self {
        if !crate::defs::precision_in_range(p) {
            return crate::defs::Refuse::refused();
        }
        self.hurwitz_zeta_body(a, p, rm, cc)
    }

    /// Body of [`Self::hurwitz_zeta`]: the same computation without the ceiling check, for the kernels at
    /// working widths up to `MAX_INTERNAL_WORKING_WIDTH`.
    pub(crate) fn hurwitz_zeta_body(
        &self,
        a: &Self,
        p: usize,
        rm: RoundingMode,
        cc: &mut Consts,
    ) -> Self {
        let this = self.exact_copy_ext();
        let a_c = a.exact_copy_ext();
        Self::round_exact(
            self.inexact_accumulated() || a.inexact_accumulated(),
            p,
            rm,
            |q, r| this.hurwitz_zeta_word(&a_c, q, r, cc),
        )
    }

    /// Word-precision implementation of [`Self::hurwitz_zeta`].
    fn hurwitz_zeta_word(&self, a: &Self, p: usize, rm: RoundingMode, cc: &mut Consts) -> Self {
        if !finite(self) || !finite(a) {
            return cat_nan();
        }
        let wrk = work_p(p);
        let Some(s) = positive_int_u64(self).filter(|&s| s >= 2) else {
            return cat_nan();
        };
        let Some(s_i) = i64::try_from(s).ok() else {
            return cat_nan();
        };
        let mut aa = a.clone();
        let mut extra = ExactNum::new_body(wrk);
        while matches!(aa.compare(&ExactNum::from_u8_body(1, wrk)), Some(c) if c < 0) {
            if aa.is_zero() || (aa.is_int() && !aa.is_positive()) {
                return cat_nan();
            }
            extra = extra.add_body(
                &ExactNum::from_u8_body(1, wrk).div_body(
                    &aa.powsi_body(s_i, wrk, RoundingMode::None),
                    wrk,
                    RoundingMode::None,
                ),
                wrk,
                RoundingMode::None,
            );
            aa = aa.add_body(&ExactNum::from_u8_body(1, wrk), wrk, RoundingMode::None);
        }
        finish(
            hurwitz_em(s, &aa, wrk, cc).add_body(&extra, wrk, RoundingMode::None),
            p,
            rm,
        )
    }

    /// Riemann \(\zeta(s)\) for real \(s\). \(\zeta(-2k)=+0\); the pole \(s=1\) is
    /// `+Inf`, exact (POLE-08, divideByZero). `self` is \(s\).
    ///
    /// Accuracy: unspecified
    pub fn riemann_zeta(&self, p: usize, rm: RoundingMode, cc: &mut Consts) -> Self {
        if !crate::defs::precision_in_range(p) {
            return crate::defs::Refuse::refused();
        }
        self.riemann_zeta_body(p, rm, cc)
    }

    /// Body of [`Self::riemann_zeta`]: the same computation without the ceiling check, for the kernels at
    /// working widths up to `MAX_INTERNAL_WORKING_WIDTH`.
    pub(crate) fn riemann_zeta_body(&self, p: usize, rm: RoundingMode, cc: &mut Consts) -> Self {
        let this = self.exact_copy_ext();
        Self::round_exact(self.inexact_accumulated(), p, rm, |q, r| {
            this.riemann_zeta_word(q, r, cc)
        })
    }

    /// Word-precision implementation of [`Self::riemann_zeta`].
    fn riemann_zeta_word(&self, p: usize, rm: RoundingMode, cc: &mut Consts) -> Self {
        let wrk = work_p(p);
        // Odd positive integers: FLINT `arb_zeta_ui` (Borwein / Euler
        // product), not Euler–Maclaurin. Even n in 2..=64 stay on
        // `zeta_even` below; s = 0 and s = −1 keep their closed forms.
        if self.is_int() && self.is_positive() {
            if let Ok(n) = self.to_u64(RoundingMode::None) {
                if n >= 3 && n % 2 == 1 {
                    return finish(crate::ops::zeta_ui::zeta_ui(n, wrk, cc), p, rm);
                }
            }
        }
        if let Some(s) = small_int(self, wrk, -1, 64) {
            if s == 0 {
                let half = ExactNum::from_u8_body(1, wrk)
                    .div_body(&ExactNum::from_u8_body(2, wrk), wrk, RoundingMode::None)
                    .neg();
                return finish(half, p, rm);
            }
            if s == -1 {
                let v = ExactNum::from_u8_body(1, wrk)
                    .div_body(&ExactNum::from_u32_body(12, wrk), wrk, RoundingMode::None)
                    .neg();
                return finish(v, p, rm);
            }
            if s >= 2 && s % 2 == 0 {
                return finish(zeta_even((s / 2) as usize, wrk, cc), p, rm);
            }
        }
        self.zeta_real_word(p, rm, cc)
    }

    /// Polygamma \(\psi^{(n)}(\mathrm{self})\). \(n=0\) is digamma; \(n\ge1\) uses
    /// \(\psi^{(n)}(z)=(-1)^{n+1}n!\,\zeta(n+1,z)\).
    ///
    /// Accuracy: unspecified
    pub fn polygamma(&self, n: usize, p: usize, rm: RoundingMode, cc: &mut Consts) -> Self {
        if !crate::defs::precision_in_range(p) {
            return crate::defs::Refuse::refused();
        }
        self.polygamma_body(n, p, rm, cc)
    }

    /// Body of [`Self::polygamma`]: the same computation without the ceiling check, for the kernels at
    /// working widths up to `MAX_INTERNAL_WORKING_WIDTH`.
    pub(crate) fn polygamma_body(
        &self,
        n: usize,
        p: usize,
        rm: RoundingMode,
        cc: &mut Consts,
    ) -> Self {
        let this = self.exact_copy_ext();
        Self::round_exact(self.inexact_accumulated(), p, rm, |q, r| {
            this.polygamma_word(n, q, r, cc)
        })
    }

    /// Word-precision implementation of [`Self::polygamma`].
    fn polygamma_word(&self, n: usize, p: usize, rm: RoundingMode, cc: &mut Consts) -> Self {
        if !finite(self) {
            return cat_nan();
        }
        if n == 0 {
            return self.digamma_body(p, rm, cc);
        }
        let wrk = work_p(p);
        let Some(s) = u64::try_from(n).ok().and_then(|n| n.checked_add(1)) else {
            return cat_nan();
        };
        let z =
            ExactNum::from_u64_body(s, wrk).hurwitz_zeta_body(self, wrk, RoundingMode::None, cc);
        let fact = factorial_n(n, wrk);
        let mut y = fact.mul_body(&z, wrk, RoundingMode::None);
        // ψ^{(n)} = (-1)^{n+1} n! ζ(n+1, z)
        if n.is_multiple_of(2) {
            y = y.neg();
        }
        finish(y, p, rm)
    }

    /// Barnes \(G(\mathrm{self})\). Entire; zeros at non-positive integers.
    ///
    /// Accuracy: unspecified
    pub fn barnes_g(&self, p: usize, rm: RoundingMode, cc: &mut Consts) -> Self {
        if !crate::defs::precision_in_range(p) {
            return crate::defs::Refuse::refused();
        }
        self.barnes_g_body(p, rm, cc)
    }

    /// Body of [`Self::barnes_g`]: the same computation without the ceiling check, for the kernels at
    /// working widths up to `MAX_INTERNAL_WORKING_WIDTH`.
    pub(crate) fn barnes_g_body(&self, p: usize, rm: RoundingMode, cc: &mut Consts) -> Self {
        let this = self.exact_copy_ext();
        Self::round_exact(self.inexact_accumulated(), p, rm, |q, r| {
            this.barnes_g_word(q, r, cc)
        })
    }

    /// Word-precision implementation of [`Self::barnes_g`].
    fn barnes_g_word(&self, p: usize, rm: RoundingMode, cc: &mut Consts) -> Self {
        // G(+∞)=+∞ (the limit is exact, every mode). G(−∞) has no limit
        // (zeros at every non-positive integer).
        if self.is_inf_pos() {
            return crate::ext::INF_POS;
        }
        if !finite(self) {
            return cat_nan();
        }
        // Large positive z: G overflows the exponent range. C99 7.12.1 maps
        // that by rounding mode (+MAX toward zero, +Inf otherwise), not a
        // refusal and not +Inf in every mode.
        if self.is_positive() && barnes_g_pos_overflows(self) {
            return catalog_aws::overflow_signed(false, p, rm);
        }
        let wrk = work_p(p);
        // Zeros at every non-positive integer, however large.
        if self.is_int() && (self.is_zero() || self.is_negative()) {
            return finish(ExactNum::new_body(wrk), p, rm);
        }
        // Tiny |z|: G(z) = z + c z² + O(z³), c = γ + (ln 2π − 1)/2 > 0; exp(ln G) would underflow.
        // The z² term is formed rounding up so that, when it is below z's last bit, it still
        // moves the sum above z for the directed modes (G(z) > z for every real z ≠ 0 here).
        if matches!(self.exponent(), Some(e) if e < -((p / 2) as crate::defs::Exponent) - 4) {
            let up = RoundingMode::Up;
            let two_pi = ExactNum::from_u8_body(2, wrk).mul_body(
                &cc.pi_body(wrk, RoundingMode::None),
                wrk,
                RoundingMode::None,
            );
            let half_ln = two_pi
                .ln_body(wrk, RoundingMode::None, cc)
                .sub_body(&ExactNum::from_u8_body(1, wrk), wrk, RoundingMode::None)
                .ldexp_body(-1, wrk, RoundingMode::None);
            let c = cc.euler_gamma_body(wrk, RoundingMode::None).add_body(
                &half_ln,
                wrk,
                RoundingMode::None,
            );
            let z2c = self.sqr_body(wrk, up).mul_body(&c, wrk, up);
            return finish(ExactNum::add_ref_body(self, &z2c, wrk, up), p, rm);
        }
        if let Some(n) = small_int(self, wrk, -64, 64) {
            if n <= 0 {
                return finish(ExactNum::new_body(wrk), p, rm);
            }
            let mut g = ExactNum::from_u8_body(1, wrk);
            for k in 2..n {
                g = g.mul_body(&factorial_n((k - 1) as usize, wrk), wrk, RoundingMode::None);
            }
            return finish(g, p, rm);
        }
        if !self.is_positive() && self.compare(&ExactNum::from_i32_body(-64, wrk)) == Some(-1) {
            return barnes_g_reflect(self, p, rm, cc);
        }
        if !self.is_positive() {
            // Recur up to a positive argument: G(z) = G(z+1)/Γ(z) (at most 64 levels; below
            // −64 the reflection formula is used, so the depth never grows with |z|).
            let zp = ExactNum::from_u8_body(1, wrk).add_body(self, wrk, RoundingMode::None);
            let g1 = zp.barnes_g_body(wrk, RoundingMode::None, cc);
            let gz = self.gamma_body(wrk, RoundingMode::None, cc);
            return finish(g1.div_body(&gz, wrk, RoundingMode::None), p, rm);
        }
        let g = barnes_ln_g(self, wrk, cc).exp_body(wrk, RoundingMode::None, cc);
        // The lb≥30 bound is sufficient but not tight: z ∈ [2^{29}, 2^{30}) can
        // still overflow. If exp(ln G) overflows, map by C99 7.12.1.
        if g.is_inf() {
            return catalog_aws::overflow_signed(g.is_negative(), p, rm);
        }
        finish(g, p, rm)
    }

    /// Inverse Jacobi \(\mathrm{arcsn}(\mathrm{self}|m)=F(\mathrm{self}|m)\).
    ///
    /// Accuracy: correctly-rounded
    pub fn jacobi_arcsn(&self, m: &Self, p: usize, rm: RoundingMode, cc: &mut Consts) -> Self {
        if !crate::defs::precision_in_range(p) {
            return crate::defs::Refuse::refused();
        }
        self.jacobi_arcsn_body(m, p, rm, cc)
    }

    /// Body of [`Self::jacobi_arcsn`]: the same computation without the ceiling check, for the kernels at
    /// working widths up to `MAX_INTERNAL_WORKING_WIDTH`.
    pub(crate) fn jacobi_arcsn_body(
        &self,
        m: &Self,
        p: usize,
        rm: RoundingMode,
        cc: &mut Consts,
    ) -> Self {
        let this = self.exact_copy_ext();
        let m_c = m.exact_copy_ext();
        Self::round_exact(
            self.inexact_accumulated() || m.inexact_accumulated(),
            p,
            rm,
            |q, r| this.jacobi_arcsn_word(&m_c, q, r, cc),
        )
    }

    /// Word-precision implementation of [`Self::jacobi_arcsn`].
    fn jacobi_arcsn_word(&self, m: &Self, p: usize, rm: RoundingMode, cc: &mut Consts) -> Self {
        self.elliptic_f_body(m, p, rm, cc)
    }

    /// Inverse Jacobi \(\mathrm{arccn}(x|m)=F(\sqrt{1-x^2}|m)\).
    ///
    /// Accuracy: correctly-rounded
    pub fn jacobi_arccn(&self, m: &Self, p: usize, rm: RoundingMode, cc: &mut Consts) -> Self {
        if !crate::defs::precision_in_range(p) {
            return crate::defs::Refuse::refused();
        }
        self.jacobi_arccn_body(m, p, rm, cc)
    }

    /// Body of [`Self::jacobi_arccn`]: the same computation without the ceiling check, for the kernels at
    /// working widths up to `MAX_INTERNAL_WORKING_WIDTH`.
    pub(crate) fn jacobi_arccn_body(
        &self,
        m: &Self,
        p: usize,
        rm: RoundingMode,
        cc: &mut Consts,
    ) -> Self {
        let this = self.exact_copy_ext();
        let m_c = m.exact_copy_ext();
        Self::round_exact(
            self.inexact_accumulated() || m.inexact_accumulated(),
            p,
            rm,
            |q, r| this.jacobi_arccn_word(&m_c, q, r, cc),
        )
    }

    /// Word-precision implementation of [`Self::jacobi_arccn`].
    fn jacobi_arccn_word(&self, m: &Self, p: usize, rm: RoundingMode, cc: &mut Consts) -> Self {
        if !finite(self) || !finite(m) {
            return cat_nan();
        }
        self.jacobi_arc_cd_word(m, false, p, rm, cc)
    }

    /// Inverse Jacobi \(\mathrm{arcdn}(x|m)=F(\sqrt{(1-x^2)/m}|m)\) for \(m>0\).
    ///
    /// Accuracy: correctly-rounded
    pub fn jacobi_arcdn(&self, m: &Self, p: usize, rm: RoundingMode, cc: &mut Consts) -> Self {
        if !crate::defs::precision_in_range(p) {
            return crate::defs::Refuse::refused();
        }
        self.jacobi_arcdn_body(m, p, rm, cc)
    }

    /// Body of [`Self::jacobi_arcdn`]: the same computation without the ceiling check, for the kernels at
    /// working widths up to `MAX_INTERNAL_WORKING_WIDTH`.
    pub(crate) fn jacobi_arcdn_body(
        &self,
        m: &Self,
        p: usize,
        rm: RoundingMode,
        cc: &mut Consts,
    ) -> Self {
        let this = self.exact_copy_ext();
        let m_c = m.exact_copy_ext();
        Self::round_exact(
            self.inexact_accumulated() || m.inexact_accumulated(),
            p,
            rm,
            |q, r| this.jacobi_arcdn_word(&m_c, q, r, cc),
        )
    }

    /// Word-precision implementation of [`Self::jacobi_arcdn`].
    fn jacobi_arcdn_word(&self, m: &Self, p: usize, rm: RoundingMode, cc: &mut Consts) -> Self {
        if !finite(self) || !finite(m) || !m.is_positive() {
            return cat_nan();
        }
        self.jacobi_arc_cd_word(m, true, p, rm, cc)
    }

    /// \({}_0F_1(;b;z)\) with `self = z`.
    ///
    /// Accuracy: unspecified
    pub fn hypergeom_0f1(&self, b: &Self, p: usize, rm: RoundingMode, cc: &mut Consts) -> Self {
        if !crate::defs::precision_in_range(p) {
            return crate::defs::Refuse::refused();
        }
        self.hypergeom_0f1_body(b, p, rm, cc)
    }

    /// Body of [`Self::hypergeom_0f1`]: the same computation without the ceiling check, for the kernels at
    /// working widths up to `MAX_INTERNAL_WORKING_WIDTH`.
    pub(crate) fn hypergeom_0f1_body(
        &self,
        b: &Self,
        p: usize,
        rm: RoundingMode,
        cc: &mut Consts,
    ) -> Self {
        let this = self.exact_copy_ext();
        let b_c = b.exact_copy_ext();
        Self::round_exact(
            self.inexact_accumulated() || b.inexact_accumulated(),
            p,
            rm,
            |q, r| this.hypergeom_0f1_word(&b_c, q, r, cc),
        )
    }

    /// Word-precision implementation of [`Self::hypergeom_0f1`].
    fn hypergeom_0f1_word(&self, b: &Self, p: usize, rm: RoundingMode, cc: &mut Consts) -> Self {
        self.hypergeom_pfq_body(&[], core::slice::from_ref(b), p, rm, cc)
    }

    /// Kummer \({}_1F_1(a;b;z)\) with `self = z`.
    ///
    /// Accuracy: unspecified
    pub fn hypergeom_1f1(
        &self,
        a: &Self,
        b: &Self,
        p: usize,
        rm: RoundingMode,
        cc: &mut Consts,
    ) -> Self {
        if !crate::defs::precision_in_range(p) {
            return crate::defs::Refuse::refused();
        }
        self.hypergeom_1f1_body(a, b, p, rm, cc)
    }

    /// Body of [`Self::hypergeom_1f1`]: the same computation without the ceiling check, for the kernels at
    /// working widths up to `MAX_INTERNAL_WORKING_WIDTH`.
    pub(crate) fn hypergeom_1f1_body(
        &self,
        a: &Self,
        b: &Self,
        p: usize,
        rm: RoundingMode,
        cc: &mut Consts,
    ) -> Self {
        let this = self.exact_copy_ext();
        let a_c = a.exact_copy_ext();
        let b_c = b.exact_copy_ext();
        Self::round_exact(
            self.inexact_accumulated() || a.inexact_accumulated() || b.inexact_accumulated(),
            p,
            rm,
            |q, r| this.hypergeom_1f1_word(&a_c, &b_c, q, r, cc),
        )
    }

    /// Word-precision implementation of [`Self::hypergeom_1f1`].
    fn hypergeom_1f1_word(
        &self,
        a: &Self,
        b: &Self,
        p: usize,
        rm: RoundingMode,
        cc: &mut Consts,
    ) -> Self {
        self.hypergeom_pfq_body(
            core::slice::from_ref(a),
            core::slice::from_ref(b),
            p,
            rm,
            cc,
        )
    }

    /// Generalized \({}_pF_q(a_1,\ldots,a_p;b_1,\ldots,b_q;z)\) with `self = z`.
    ///
    /// Direct series with a geometric tail bound; no fixed term cap. Nonterminating
    /// `p > q+1` is `NaN(InvalidArgument)`. `p = q+1, |z| > 1` is continued through Meijer
    /// G. On the cut `z > 1` the value is not real (the limits from above and below are
    /// complex conjugates), so the real function is undefined there and returns NaN, as
    /// FLINT's real `arb_hypgeom_pfq` and C99 domain errors do. `₂F₁` at `z = ±1` is
    /// computed ([`hyp2f1_unit`]); `q ≥ 2` at `|z| = 1` is still `NaN`.
    /// Poles in any `b_j = 0, -1, ...`.
    ///
    /// Accuracy: unspecified
    pub fn hypergeom_pfq(
        &self,
        a: &[Self],
        b: &[Self],
        p: usize,
        rm: RoundingMode,
        cc: &mut Consts,
    ) -> Self {
        if !crate::defs::precision_in_range(p) {
            return crate::defs::Refuse::refused();
        }
        self.hypergeom_pfq_body(a, b, p, rm, cc)
    }

    /// Body of [`Self::hypergeom_pfq`]: the same computation without the ceiling check, for the kernels at
    /// working widths up to `MAX_INTERNAL_WORKING_WIDTH`.
    pub(crate) fn hypergeom_pfq_body(
        &self,
        a: &[Self],
        b: &[Self],
        p: usize,
        rm: RoundingMode,
        cc: &mut Consts,
    ) -> Self {
        let this = self.exact_copy_ext();
        let a_c: Vec<Self> = a.iter().map(|v| v.exact_copy_ext()).collect();
        let b_c: Vec<Self> = b.iter().map(|v| v.exact_copy_ext()).collect();
        Self::round_exact(
            self.inexact_accumulated()
                || a.iter().any(|v| v.inexact_accumulated())
                || b.iter().any(|v| v.inexact_accumulated()),
            p,
            rm,
            |q, r| this.hypergeom_pfq_word(&a_c, &b_c, q, r, cc),
        )
    }

    /// Word-precision implementation of [`Self::hypergeom_pfq`].
    fn hypergeom_pfq_word(
        &self,
        a: &[Self],
        b: &[Self],
        p: usize,
        rm: RoundingMode,
        cc: &mut Consts,
    ) -> Self {
        let _ = cc;
        if !finite(self) || a.iter().any(|x| !finite(x)) || b.iter().any(|x| !finite(x)) {
            return cat_nan();
        }
        // DLMF 16.2.5: 1F0(a;;z) = (1-z)^{-a}. On the cut z>1 this is real precisely
        // when a is an integer; otherwise the real API refuses, matching ZF-38.
        if a.len() == 1 && b.is_empty() {
            return finish(pfq_1f0(self, &a[0], p, cc), p, rm);
        }
        let terminating = a.iter().any(nonpositive_int);
        if !terminating && !self.is_zero() {
            if a.len() > b.len() + 1 {
                return cat_nan();
            }
            if a.len() == b.len() + 1 {
                match self.abs_cmp(&ExactNum::from_u8_body(1, WORD_BIT_SIZE)) {
                    Some(c) if c > 0 => return finish(pfq_continued(self, a, b, p, cc), p, rm),
                    Some(0) if a.len() == 2 => {
                        if nonpositive_int(&b[0]) {
                            return cat_nan();
                        }
                        return finish(hyp2f1_unit(self, a, &b[0], p, cc), p, rm);
                    }
                    Some(0) => return cat_nan(),
                    _ => {}
                }
            }
        }
        for bj in b {
            if nonpositive_int(bj) {
                return cat_nan();
            }
        }
        finish(pfq_series(self, a, b, p), p, rm)
    }

    /// Principal Lambert \(W_0(\mathrm{self})\). Domain \([-1/e,\infty)\).
    ///
    /// Accuracy: correctly-rounded
    pub fn lambert_w0(&self, p: usize, rm: RoundingMode, cc: &mut Consts) -> Self {
        if !crate::defs::precision_in_range(p) {
            return crate::defs::Refuse::refused();
        }
        self.lambert_w0_body(p, rm, cc)
    }

    /// Body of [`Self::lambert_w0`]: the same computation without the ceiling check, for the kernels at
    /// working widths up to `MAX_INTERNAL_WORKING_WIDTH`.
    pub(crate) fn lambert_w0_body(&self, p: usize, rm: RoundingMode, cc: &mut Consts) -> Self {
        let this = self.exact_copy_ext();
        Self::round_exact(self.inexact_accumulated(), p, rm, |q, r| {
            this.lambert_w0_word(q, r, cc)
        })
    }

    /// Word-precision implementation of [`Self::lambert_w0`].
    fn lambert_w0_word(&self, p: usize, rm: RoundingMode, cc: &mut Consts) -> Self {
        self.lambert_w_branch(false, p, rm, cc)
    }

    /// Lambert \(W_{-1}(\mathrm{self})\). Domain \([-1/e,0)\).
    /// \(\pm 0\) and \(x>0\) and \(x<-1/e\) give NaN(InvalidArgument).
    ///
    /// Accuracy: correctly-rounded
    pub fn lambert_wm1(&self, p: usize, rm: RoundingMode, cc: &mut Consts) -> Self {
        if !crate::defs::precision_in_range(p) {
            return crate::defs::Refuse::refused();
        }
        self.lambert_wm1_body(p, rm, cc)
    }

    /// Body of [`Self::lambert_wm1`]: the same computation without the ceiling check, for the kernels at
    /// working widths up to `MAX_INTERNAL_WORKING_WIDTH`.
    pub(crate) fn lambert_wm1_body(&self, p: usize, rm: RoundingMode, cc: &mut Consts) -> Self {
        let this = self.exact_copy_ext();
        Self::round_exact(self.inexact_accumulated(), p, rm, |q, r| {
            this.lambert_wm1_word(q, r, cc)
        })
    }

    /// Word-precision implementation of [`Self::lambert_wm1`].
    fn lambert_wm1_word(&self, p: usize, rm: RoundingMode, cc: &mut Consts) -> Self {
        self.lambert_w_branch(true, p, rm, cc)
    }

    fn lambert_w_branch(&self, minus1: bool, p: usize, rm: RoundingMode, cc: &mut Consts) -> Self {
        self.lambert_w_word(minus1, p, rm, cc)
    }

    /// Polylogarithm \(\mathrm{Li}_n(\mathrm{self})\) for integer \(n\ge 2\) and \(\lvert x\rvert\le 1\).
    ///
    /// Accuracy: unspecified
    pub fn polylog(&self, n: usize, p: usize, rm: RoundingMode, cc: &mut Consts) -> Self {
        if !crate::defs::precision_in_range(p) {
            return crate::defs::Refuse::refused();
        }
        self.polylog_body(n, p, rm, cc)
    }

    /// Body of [`Self::polylog`]: the same computation without the ceiling check, for the kernels at
    /// working widths up to `MAX_INTERNAL_WORKING_WIDTH`.
    pub(crate) fn polylog_body(
        &self,
        n: usize,
        p: usize,
        rm: RoundingMode,
        cc: &mut Consts,
    ) -> Self {
        let this = self.exact_copy_ext();
        Self::round_exact(self.inexact_accumulated(), p, rm, |q, r| {
            this.polylog_word(n, q, r, cc)
        })
    }

    /// Defining series Li_n(z) = ∑_{k≥1} z^k / k^n, no fixed term cap (P9).
    /// Tail after term t_K is at most |t_K| |z| / (1-|z|) when |z|<1.
    fn polylog_series(z: &ExactNum, n: usize, p: usize) -> ExactNum {
        let wrk = work_p(p);
        let nr = RoundingMode::None;
        // z^k; `None` while k = 1 (z read in place).
        let mut xk_slot: Option<ExactNum> = None;
        let mut sum = ExactNum::new_body(wrk);
        let mut last_e = None;
        let mut k: u64 = 1;
        loop {
            let den = ExactNum::from_u64_body(k, wrk).powsi_body(n as i64, wrk, nr);
            let xk = xk_slot.as_ref().unwrap_or(z);
            let term = ExactNum::div_ref_body(xk, &den, wrk, nr);
            sum = sum.add_body(&term, wrk, nr);
            if under_word(&term, p) {
                break;
            }
            let e = term.exponent();
            if last_e.is_some_and(|le| e.is_some_and(|ee| ee >= le)) && k > 4 {
                // Term magnitude stalled (should not happen for |z|<1); stop rather than loop forever.
                break;
            }
            last_e = e;
            xk_slot = Some(ExactNum::mul_ref_body(xk, z, wrk, nr));
            k = k.saturating_add(1);
        }
        sum
    }

    /// DLMF 25.12.2 at working precision. `omz` is 1-z, already |1-z| ≤ |z|.
    fn polylog_dilog_identity(z: &ExactNum, omz: &ExactNum, p: usize, cc: &mut Consts) -> ExactNum {
        let wrk = work_p(p).saturating_add(WORD_BIT_SIZE);
        let nr = RoundingMode::None;
        let li2 = Self::polylog_series(omz, 2, wrk);
        let ln_z = z.ln_body(wrk, nr, cc);
        let ln_omz = omz.ln_body(wrk, nr, cc);
        let zeta2 = ExactNum::from_u8_body(2, wrk).riemann_zeta_body(wrk, nr, cc);
        zeta2
            .sub_body(&li2, wrk, nr)
            .sub_body(&ln_z.mul_body(&ln_omz, wrk, nr), wrk, nr)
    }

    /// Word-precision implementation of [`Self::polylog`].
    fn polylog_word(&self, n: usize, p: usize, rm: RoundingMode, cc: &mut Consts) -> Self {
        if !finite(self) || !(2..=64).contains(&n) {
            return cat_nan();
        }
        let wrk = work_p(p);
        let one = ExactNum::from_u8_body(1, wrk);
        if self.compare(&one) == Some(0) {
            return ExactNum::from_u32_body(n as u32, wrk).riemann_zeta_body(p, rm, cc);
        }
        if matches!(self.abs_cmp(&one), Some(c) if c > 0) {
            return cat_nan();
        }
        if self.compare(&ExactNum::from_i8_body(-1, wrk)) == Some(0) {
            let z = ExactNum::from_u32_body(n as u32, wrk).riemann_zeta_body(
                wrk,
                RoundingMode::None,
                cc,
            );
            let two = ExactNum::from_u8_body(2, wrk);
            let f = two
                .powsi_body(1 - (n as i64), wrk, RoundingMode::None)
                .sub_body(&one, wrk, RoundingMode::None);
            return finish(f.mul_body(&z, wrk, RoundingMode::None), p, rm);
        }
        // DLMF 25.12.2: Li_2(z) + Li_2(1-z) = ζ(2) − ln(z) ln(1-z).
        // Use it when 0 < z < 1 and |1-z| ≤ |z|, so the companion series is the
        // faster one and we do not recurse. The defining series at z = 1-2^{-100}
        // needs ~2^{100} terms; the identity evaluates Li_2(2^{-100}) in a few.
        if n == 2 && self.is_positive() {
            let omz = ExactNum::sub_ref_body(&one, self, wrk, RoundingMode::None);
            if finite(&omz) && !omz.is_zero() && matches!(omz.abs_cmp(self), Some(c) if c <= 0) {
                return finish(Self::polylog_dilog_identity(self, &omz, p, cc), p, rm);
            }
        }
        finish(Self::polylog_series(self, n, p), p, rm)
    }
}

/// Proven overflow of Barnes G at a positive `z`.
///
/// DLMF 5.17.5: `ln G(w+1) = (w²/2) ln w − 3w²/4 + (w/2) ln(2π) − (ln w)/12
/// + ζ'(−1) + R(w)`. Hence `ln G(w+1) − ((w²/2) ln w − w²)` equals
/// `w²/4 + (w/2) ln(2π) − (ln w)/12 + ζ'(−1) + R(w)`. For `w ≥ 2^{29}`,
/// `|R(w)| ≤ 1/(120 w²)` and that difference is positive, so
/// `ln G(w+1) > (w²/2) ln w − w²`. If `z ∈ [2^{lb}, 2^{lb+1})` with `lb ≥ 30`,
/// then `w = z−1 ≥ 2^{30}−1 > 2^{29}` and `(w²/2) ln w − w² > EMAX ln 2`, so
/// `G(z)` overflows the exponent range.
fn barnes_g_pos_overflows(z: &ExactNum) -> bool {
    let Some(e) = z.exponent() else {
        return false;
    };
    // `exponent()` e means the value lies in [2^{e-1}, 2^e); lb = floor(log2 z) = e-1.
    e.checked_sub(1).is_some_and(|lb| lb >= 30)
}

/// Barnes G at a non-integer `w < −64` by reflection (ZF-72), with `z = 1 − w > 65`:
/// `ln|G(1−z)| = ln G(1+z) − z ln 2π + z ln|2 sin πz| + Cl₂(2πz)/(2π)`, from
/// `ln G(1−z) − ln G(1+z) = −z ln 2π + ∫₀^z πt cot πt dt` (DLMF 5.17) and
/// `∫₀^z πt cot πt dt = z ln|2 sin πz| + Cl₂(2πz)/(2π)` (both sides have derivative πz cot πz
/// and agree on every interval; checked against mpmath barnesg). sin and Cl₂ take the
/// exactly reduced `z mod 2` and `2π (z mod 1)`. Sign: with `n = ⌊z⌋`, `G(w)` has the sign
/// `(−1)^(n(n+1)/2)` (product of the Γ signs on the way up), negative iff `z mod 4 ∈ [1, 3)`.
/// The former one-step-per-unit recursion `G(z) = G(z+1)/Γ(z)` overflowed the stack and grew
/// the working precision by a word per level.
fn barnes_g_reflect(w: &ExactNum, p: usize, rm: RoundingMode, cc: &mut Consts) -> ExactNum {
    let nr = RoundingMode::None;
    let wrk = work_p(p);
    let exact_w = word_p(
        wrk.max(w.precision().unwrap_or(0))
            .saturating_add(2 * WORD_BIT_SIZE),
    );
    let z = ExactNum::from_u8_body(1, exact_w).sub_body(w, exact_w, nr);
    let ez = z.exponent().unwrap_or(0).max(0) as usize;
    // ln G(1+z) ≈ z² ln z / 2: carry its magnitude in extra bits.
    let pw = word_p(wrk.saturating_add(2 * ez).saturating_add(2 * WORD_BIT_SIZE));
    let t2 = z.rem(&ExactNum::from_u8_body(2, exact_w));
    let f1 = z.rem(&ExactNum::from_u8_body(1, exact_w));
    let t4 = z.rem(&ExactNum::from_u8_body(4, exact_w));
    let neg = matches!(t4.compare(&ExactNum::from_u8_body(1, exact_w)), Some(c) if c >= 0)
        && matches!(t4.compare(&ExactNum::from_u8_body(3, exact_w)), Some(c) if c < 0);
    let pi = cc.pi_body(pw, nr);
    let two_pi = ExactNum::from_u8_body(2, pw).mul_body(&pi, pw, nr);
    let s = pi.mul_body(&t2, pw, nr).sin_body(pw, nr, cc).abs();
    let ln2s = ExactNum::from_u8_body(2, pw)
        .mul_body(&s, pw, nr)
        .ln_body(pw, nr, cc);
    let cl = ExactNum::mul_ref_body(&two_pi, &f1, pw, nr)
        .clausen_cl2_body(pw, nr, cc)
        .div_body(&two_pi, pw, nr);
    let lng1 = barnes_ln_g(
        &ExactNum::add_ref_body(&z, &ExactNum::from_u8_body(1, pw), pw, nr),
        pw,
        cc,
    );
    let ln2pi = ExactNum::clone(&two_pi).ln_body(pw, nr, cc);
    let a = lng1
        .sub_body(&ExactNum::mul_ref_body(&z, &ln2pi, pw, nr), pw, nr)
        .add_body(&ExactNum::mul_ref_body(&z, &ln2s, pw, nr), pw, nr)
        .add_body(&cl, pw, nr);
    let mag_rm = if neg { crate::common::util::invert_rm_for_sign(rm) } else { rm };
    let mut g = a.exp_body(p, mag_rm, cc);
    if neg {
        g = g.neg();
    }
    g
}

/// ln G(z0) for z0 > 0: shift up until Stirling (DLMF 5.17.5) is past the working width, then subtract the Γ
/// product. NaN if the asymptotic series did not reach the width (never a truncated value).
fn barnes_ln_g(z0: &ExactNum, wrk: usize, cc: &mut Consts) -> ExactNum {
    // FLINT `_acb_log_barnes_g_zeta`: LogG(z)=(z−1)LogΓ(z) − ζ'(−1,z) + ζ'(−1).
    // The former shift-to-height 32+wrk/5 plus a 13,000-term log product cannot
    // finish at dest p=2^16 inside ZFS_WALL. The EM jet is bound-driven.
    crate::hurwitz_jet::log_barnes_g_zeta(z0, wrk, cc)
}

#[cfg(test)]
fn barnes_ln_g_plus1(z: &ExactNum, p: usize, cc: &mut Consts) -> ExactNum {
    // DLMF 5.17.5: ln G(z+1) ∼ (z²/2) ln z − (3/4) z² + (z/2) ln(2π) − (1/12) ln z
    //              + ζ'(−1) + Σ_{k≥1} B_{2k+2} / (4k(k+1) z^{2k}),  ζ'(−1)=1/12−ln A.
    let two = ExactNum::from_u8(2, p);
    let three = ExactNum::from_u8(3, p);
    let four = ExactNum::from_u8(4, p);
    let twelve = ExactNum::from_u32(12, p);
    let z2 = z.sqr(p, RoundingMode::None);
    let lnz = z.ln(p, RoundingMode::None, cc);
    let pi = cc.pi(p, RoundingMode::None);
    let twopi = ExactNum::from_u8(2, p).mul(&pi, p, RoundingMode::None);
    let t1 = ExactNum::div_ref(&z2, &two, p, RoundingMode::None).mul(&lnz, p, RoundingMode::None);
    let t2 = three
        .mul(&z2, p, RoundingMode::None)
        .div(&four, p, RoundingMode::None);
    let t3 = ExactNum::div_ref(z, &two, p, RoundingMode::None).mul(
        &twopi.ln(p, RoundingMode::None, cc),
        p,
        RoundingMode::None,
    );
    let t4 = lnz.div(&twelve, p, RoundingMode::None);
    let lna = ln_glaisher(p, cc);
    let zeta_pm1 = ExactNum::from_u8(1, p)
        .div(&twelve, p, RoundingMode::None)
        .sub(&lna, p, RoundingMode::None);
    let mut s = t1
        .sub(&t2, p, RoundingMode::None)
        .add(&t3, p, RoundingMode::None)
        .sub(&t4, p, RoundingMode::None)
        .add(&zeta_pm1, p, RoundingMode::None);
    // Sum until a term falls below the last working bit of s (no fixed term count: a cap of 48
    // terms stopped near 2^-400 at z ≈ 100, a silent error at p ≥ 512). The series is asymptotic:
    // if the terms turn upward first, z was too small for this width and the result is NaN.
    let mut bs: Vec<ExactNum> = Vec::new();
    let mut z2k = ExactNum::from_u8(1, p);
    let mut last: Option<crate::Exponent> = None;
    let mut k = 1usize;
    loop {
        if k + 1 > bs.len() {
            bs = even_bernoulli_ext((2 * (k + 1)).max(32), p);
        }
        let b = &bs[k];
        if b.is_nan() {
            return cat_nan();
        }
        z2k = z2k.mul(&z2, p, RoundingMode::None);
        let den = ExactNum::from_u8(4, p)
            .mul(&ExactNum::from_u32(k as u32, p), p, RoundingMode::None)
            .mul(
                &ExactNum::from_u32((k + 1) as u32, p),
                p,
                RoundingMode::None,
            )
            .mul(&z2k, p, RoundingMode::None);
        let term = ExactNum::div_ref(b, &den, p, RoundingMode::None);
        let et = term.exponent().unwrap_or(crate::Exponent::MIN / 2);
        s = s.add(&term, p, RoundingMode::None);
        if term.is_zero() || et + (p as crate::Exponent) + 16 < s.exponent().unwrap_or(0) {
            return s;
        }
        if matches!(last, Some(l) if et > l) {
            return cat_nan();
        }
        last = Some(et);
        k += 1;
    }
}

#[cfg(test)]
mod tests {
    /// The Hankel remainder guard `f` per family, and the sign stop `−27 − f`, refused past `q = 16`.
    #[test]
    fn kelvin_sign_stop_cap_and_exponent() {
        let n = |v: u8| ExactNum::from_u8(v, 64);
        // ber/bei (H2 at ph z = 3pi/4, DLMF 10.17.15 third case, conjugate sector): f = ceil(6.42 q + 2^-40) with
        // 6.42 > pi sqrt2 / ln 2; ker/kei (DLMF 10.40.12 first case): f = ceil(1.45 q + 2^-40), 1.45 > 1 / ln 2.
        // The 2^-40 covers |nu^2 - 1/4| <= nu^2 + 1/4 against q = nu^2/x (x >= 2^60). Sign stop -27 - f.
        assert_eq!(
            super::kelvin_hankel_guard(&ExactNum::new(64), 32, true),
            Some(1)
        );
        assert_eq!(
            super::kelvin_hankel_guard(&ExactNum::new(64), 32, false),
            Some(1)
        );
        assert_eq!(super::kelvin_hankel_guard(&n(1), 32, true), Some(7));
        assert_eq!(super::kelvin_hankel_guard(&n(1), 32, false), Some(2));
        assert_eq!(super::kelvin_hankel_guard(&n(16), 32, true), Some(103));
        assert_eq!(super::kelvin_hankel_guard(&n(16), 32, false), Some(24));
        assert_eq!(super::kelvin_hankel_guard(&n(32), 32, true), Some(206));
        assert_eq!(super::kelvin_hankel_guard(&n(32), 32, false), Some(47));
        assert_eq!(super::kelvin_hankel_guard(&n(33), 32, true), None);
        assert_eq!(super::kelvin_sign_stop(&ExactNum::new(64), true), Some(-28));
        assert_eq!(super::kelvin_sign_stop(&n(16), true), Some(-130));
        assert_eq!(super::kelvin_sign_stop(&n(16), false), Some(-51));
        let above = n(16).add(
            &n(1).ldexp(-59, 64, RoundingMode::None),
            64,
            RoundingMode::None,
        );
        assert_eq!(super::kelvin_sign_stop(&above, true), None);
        assert_eq!(super::kelvin_sign_stop(&n(17), false), None);
    }

    /// A ber/bei Hankel term `u_k` is measured against `|Im z| = x/sqrt2` (DLMF 10.17.15): it counts as
    /// `2^ceil(k/2) |u_k|`; ker/kei terms (k = 0 here) count as they are.
    #[test]
    fn kelvin_term_small_scaled() {
        let u = ExactNum::from_u8(1, 64).ldexp(-100, 64, RoundingMode::None);
        let e = u.exponent();
        assert_eq!(e, Some(-99));
        assert!(super::kelvin_term_small(&u, -98, 0));
        assert!(super::kelvin_term_small(&u, -97, 2));
        assert!(!super::kelvin_term_small(&u, -98, 2));
        assert!(!super::kelvin_term_small(&u, -97, 3));
        assert!(super::kelvin_term_small(&u, -96, 3));
        assert!(super::kelvin_term_small(&ExactNum::new(64), -1000, 400));
    }

    use super::*;
    use crate::test_must::Must;

    /// The 10.61 Kelvin Ziv loop at a working width above the public ceiling rounds through the body:
    /// ber_0(0) = 1 exactly (J_0(0) = 1 is returned before any series).
    #[test]
    fn kelvin_1061_rounds_at_a_working_width_above_the_ceiling() -> Result<(), crate::Error> {
        let p = crate::defs::MAX_PRECISION + WORD_BIT_SIZE;
        let mut cc = Consts::new()?;
        let zero = ExactNum::new_body(WORD_BIT_SIZE);
        let got = kelvin_1061(
            &zero,
            &zero,
            KelvinWhich::Ber,
            p,
            RoundingMode::ToEven,
            &mut cc,
            true,
        );
        let one = ExactNum::from_word_body(1, WORD_BIT_SIZE);
        assert_eq!(got.compare(&one), Some(0), "{:?}", got.err());
        Ok(())
    }

    /// The catalog Ziv loop at a working width above the public ceiling rounds through the body.
    #[test]
    fn catalog_ziv_round_above_the_ceiling() {
        let p = crate::defs::MAX_PRECISION + WORD_BIT_SIZE;
        let got = ziv_round(p, RoundingMode::ToEven, |wp| {
            Some((ExactNum::from_word_body(3, wp), i64::try_from(wp).ok()?))
        });
        let three = ExactNum::from_word_body(3, WORD_BIT_SIZE);
        assert_eq!(got.compare(&three), Some(0), "{:?}", got.err());
    }

    #[test]
    fn kelvin_g1g5_helper_boundaries() {
        // cmp_above: strictly greater only.
        assert!(cmp_above(Some(1)));
        assert!(!cmp_above(Some(0)));
        assert!(!cmp_above(Some(-1)));
        assert!(!cmp_above(None));
        // kelvin_bei_proxy_ok: 4e + g <= 9.
        assert!(kelvin_bei_proxy_ok(-10, 49));
        assert!(!kelvin_bei_proxy_ok(-10, 50));
        assert!(kelvin_bei_proxy_ok(-1000, 3000));
        assert!(!kelvin_bei_proxy_ok(-1, 64));
        // stop and correct bits of the large-x expansion (documented bounds).
        assert_eq!(kelvin_large_x_stop(256), -202);
        assert_eq!(kelvin_large_x_good(1000, 1), 929);
        assert_eq!(kelvin_large_x_good(1000, -60), 868);
        // kelvin_term_small: zero, exponent below stop, exponent at stop.
        let z = ExactNum::new(64);
        assert!(kelvin_term_small(&z, -100, 0));
        let t = ExactNum::from_u8(1, 64).ldexp(-101, 64, RoundingMode::None); // exponent -100
        assert!(!kelvin_term_small(&t, -100, 0));
        assert!(kelvin_term_small(&t, -99, 0));
    }

    fn near(a: &ExactNum, b: &ExactNum, p: usize) -> bool {
        let d = ExactNum::sub_ref(a, b, p, RoundingMode::None).abs();
        d.is_zero()
            || d.exponent()
                .is_some_and(|e| e < -((p as crate::Exponent) / 4))
    }

    #[test]
    fn test_catalog_identities() -> Result<(), crate::Error> {
        let p = 128;
        let rm = RoundingMode::ToEven;
        let mut cc = Consts::new()?;
        let zero = ExactNum::new(p);
        let one = ExactNum::from_u8(1, p);
        let half = ExactNum::from_u8(1, p).div(&ExactNum::from_u8(2, p), p, rm);

        let gi0 = zero.scorer_gi(p, rm, &mut cc);
        let bi0 = zero.bi(p, rm, &mut cc);
        assert!(near(
            &gi0,
            &ExactNum::div_ref(&bi0, &ExactNum::from_u8(3, p), p, rm),
            p
        ));
        let hi0 = zero.scorer_hi(p, rm, &mut cc);
        assert!(near(
            &hi0,
            &bi0.mul(&ExactNum::from_u8(2, p), p, rm)
                .div(&ExactNum::from_u8(3, p), p, rm),
            p
        ));
        let x2 = ExactNum::from_u8(2, p);
        let gi2 = x2.scorer_gi(p, rm, &mut cc);
        let hi2 = x2.scorer_hi(p, rm, &mut cc);
        let bi2 = x2.bi(p, rm, &mut cc);
        assert!(near(&hi2.add(&gi2, p, rm), &bi2, p), "Hi+Gi=Bi at 2");

        let ber0 = zero.kelvin_ber(p, rm, &mut cc);
        assert!(near(&ber0, &one, p));
        let bei0 = zero.kelvin_bei(p, rm, &mut cc);
        assert!(bei0.is_zero() || near(&bei0, &zero, p));

        let cl2pi = cc.pi(p, rm).clausen_cl2(p, rm, &mut cc);
        assert!(cl2pi.is_zero() || near(&cl2pi, &zero, p), "Cl2(pi)");
        let z2 = ExactNum::from_u8(2, p).riemann_zeta(p, rm, &mut cc);
        let pi2_6 = cc
            .pi(p, rm)
            .mul(&cc.pi(p, rm), p, rm)
            .div(&ExactNum::from_u32(6, p), p, rm);
        assert!(near(&z2, &pi2_6, p), "zeta(2)");

        let z3 = ExactNum::from_u8(3, p).riemann_zeta(p, rm, &mut cc);
        let cl30 = zero.clausen_cl3(p, rm, &mut cc);
        assert!(near(&cl30, &z3, p));

        assert!(near(
            &ExactNum::from_u8(1, p).barnes_g(p, rm, &mut cc),
            &one,
            p
        ));
        assert!(near(
            &ExactNum::from_u8(2, p).barnes_g(p, rm, &mut cc),
            &one,
            p
        ));
        assert!(near(
            &ExactNum::from_u8(4, p).barnes_g(p, rm, &mut cc),
            &ExactNum::from_u8(2, p),
            p
        ));
        assert!(near(
            &ExactNum::from_u8(5, p).barnes_g(p, rm, &mut cc),
            &ExactNum::from_u32(12, p),
            p
        ));

        let psi0 = one.polygamma(0, p, rm, &mut cc);
        let g = cc.euler_gamma(p, rm).neg();
        assert!(near(&psi0, &g, p));

        let j = one.bessel_j(1, p, rm, &mut cc);
        let aj = one.anger_j(&one, p, rm, &mut cc);
        assert!(near(&aj, &j, p));

        let w0 = zero.lambert_w0(p, rm, &mut cc);
        assert!(w0.is_zero() || near(&w0, &zero, p));
        // −1/e rounded toward zero stays inside the domain (a value below −1/e is NaN).
        let inv_e = ExactNum::from_u8(1, p)
            .exp(p, RoundingMode::Up, &mut cc)
            .reciprocal(p, RoundingMode::ToZero)
            .neg();
        let wm = inv_e.lambert_w0(p, rm, &mut cc);
        assert!(near(&wm, &ExactNum::from_i8(-1, p), p));

        let e = one.exp(p, rm, &mut cc);
        let m = one.hypergeom_1f1(&half, &half, p, rm, &mut cc);
        assert!(near(&m, &e, p));

        let li2h = half.polylog(2, p, rm, &mut cc);
        // Li_2(1/2) = π²/12 − (ln 2)²/2
        let pi = cc.pi(p, rm);
        let ln2 = cc.ln_2(p, rm);
        let want = pi.sqr(p, rm).div(&ExactNum::from_u32(12, p), p, rm).sub(
            &ln2.sqr(p, rm).div(&ExactNum::from_u8(2, p), p, rm),
            p,
            rm,
        );
        assert!(near(&li2h, &want, p));

        let lna = ln_glaisher(p, &mut cc);
        let lna_ref = ExactNum::parse(
            "0.2487544770337842625472529935761139760974",
            crate::Radix::Dec,
            4 * p,
            rm,
            &mut cc,
        );
        let dl = lna.sub(&lna_ref, 2 * p, RoundingMode::None).abs();
        let lb = if dl.is_zero() {
            i32::MAX
        } else {
            i32::try_from(lna_ref.exponent().unwrap_or(0) - dl.exponent().unwrap_or(0))
                .unwrap_or(i32::MAX)
        };
        assert!(lb >= 80, "ln A only {lb} bits");

        let mpar = ExactNum::from_u8(1, p).div(&ExactNum::from_u8(4, p), p, rm);
        let u = half.elliptic_f(&mpar, p, rm, &mut cc);
        let sn = u.jacobi_sn(&mpar, p, rm, &mut cc);
        let back = sn.jacobi_arcsn(&mpar, p, rm, &mut cc);
        assert!(near(&back, &u, p));
        Ok(())
    }

    /// Compact limits of the real Scorer functions at exact ±∞.
    /// Gi(+∞)=+0 (DLMF 9.12.25); Hi(+∞)=+∞ (9.12.29);
    /// Hi(−∞)=+0 (9.12.27); Gi(−∞)=+0 (9.12.11 + 9.12.27 + 9.7.9–11).
    /// The via-`finite` path used to return InvalidArgument at every infinity.
    #[test]
    fn zf_scorer_gi_hi_at_infinity() -> Result<(), crate::Error> {
        let mut cc = Consts::new()?;
        let modes = [
            RoundingMode::Up,
            RoundingMode::Down,
            RoundingMode::ToZero,
            RoundingMode::FromZero,
            RoundingMode::ToEven,
            RoundingMode::ToOdd,
            RoundingMode::None,
        ];
        for p in [64usize, 256, 2048, 4096] {
            let pos = crate::INF_POS;
            let neg = crate::INF_NEG;
            for rm in modes {
                let gi_pos = pos.scorer_gi(p, rm, &mut cc);
                assert!(
                    gi_pos.is_zero() && !gi_pos.is_negative(),
                    "Gi(+∞) p={p} {rm:?} {:?}",
                    gi_pos
                );
                let gi_neg = neg.scorer_gi(p, rm, &mut cc);
                assert!(
                    gi_neg.is_zero() && !gi_neg.is_negative(),
                    "Gi(−∞) p={p} {rm:?} {:?}",
                    gi_neg
                );
                let hi_pos = pos.scorer_hi(p, rm, &mut cc);
                assert!(hi_pos.is_inf_pos(), "Hi(+∞) p={p} {rm:?} {:?}", hi_pos);
                let hi_neg = neg.scorer_hi(p, rm, &mut cc);
                assert!(
                    hi_neg.is_zero() && !hi_neg.is_negative(),
                    "Hi(−∞) p={p} {rm:?} {:?}",
                    hi_neg
                );
            }
            // neighbors stay finite and are not the compact limit (modest p only)
            if p > 256 {
                continue;
            }
            let big = ExactNum::from_u32(100, p);
            let gi_big = big.scorer_gi(p, RoundingMode::ToEven, &mut cc);
            assert!(
                !gi_big.is_nan() && gi_big.is_positive() && !gi_big.is_zero(),
                "Gi(100) should be a tiny positive, got {:?}",
                gi_big
            );
            let hi_big = big.scorer_hi(p, RoundingMode::ToEven, &mut cc);
            assert!(
                !hi_big.is_nan() && (hi_big.is_positive() || hi_big.is_inf_pos()),
                "Hi(100) should be a huge positive or +∞, got {:?}",
                hi_big
            );
            let gi_mbig = big.neg_ref().scorer_gi(p, RoundingMode::ToEven, &mut cc);
            assert!(
                !gi_mbig.is_nan() && !gi_mbig.is_inf() && !gi_mbig.is_zero(),
                "Gi(−100) should be a finite oscillation, got {:?}",
                gi_mbig
            );
            let hi_mbig = big.neg_ref().scorer_hi(p, RoundingMode::ToEven, &mut cc);
            assert!(
                !hi_mbig.is_nan() && hi_mbig.is_positive() && !hi_mbig.is_zero(),
                "Hi(−100) should be a tiny positive, got {:?}",
                hi_mbig
            );
            let nan = ExactNum::nan(None);
            assert!(
                nan.scorer_gi(p, RoundingMode::ToEven, &mut cc).is_nan(),
                "Gi(NaN)"
            );
            assert!(
                nan.scorer_hi(p, RoundingMode::ToEven, &mut cc).is_nan(),
                "Hi(NaN)"
            );
        }
        Ok(())
    }

    /// LogG via the EM jet agrees with the Stirling formula at a height
    /// where the old path is already accurate (z=32, p=256).
    #[test]
    fn zf_barnes_logg_em_matches_stirling_at_height_32() -> Result<(), crate::Error> {
        let mut cc = Consts::new()?;
        let p = 256usize;
        let z = ExactNum::from_u32(32, p);
        let em = crate::hurwitz_jet::log_barnes_g_zeta(&z, p, &mut cc);
        let st = barnes_ln_g_plus1(
            &z.sub(&ExactNum::from_u8(1, p), p, RoundingMode::None),
            p,
            &mut cc,
        );
        assert!(near(&em, &st, p), "EM {:?} vs Stirling {:?}", em, st);
        Ok(())
    }

    /// FLINT 3.6 golds for G(±1/2) at p=64 and p=256. The p=65536 landing is
    /// the six remaining-28 TIMEOUT rows; that width is tested separately.
    #[test]
    fn zf_barnes_g_half_matches_flint_golds() -> Result<(), crate::Error> {
        let mut cc = Consts::new()?;
        let cases: &[(usize, &str, &str, &str)] = &[
            (
                64,
                "0.6032442812094462061914292245347020799",
                "-0.1701720698965615191650119108353393216",
                "-0.5054330544896953827976849898083449517",
            ),
            (
                256,
                "0.60324428120944620619142922453470207988300342038945976538776920411943278567933529074829868836987",
                "-0.17017206989656151916501191083533932159543634434543587506565817193148051677954844820299361047756",
                "-0.50543305448969538279768498980834495172139910146661993278982756034184925772233499926828249610945",
            ),
            (
                1024,
                "0.60324428120944620619142922453470207988300342038945976538776920411943278567933529074829868836987374145499098282178654258945350301298541945816732560358510209692692633243411756714351602421054351840512029944936374185787771519482152901122412567242217387753020259455670990756936630586008503618662704901631303620538430522485783118283",
                "-0.17017206989656151916501191083533932159543634434543587506565817193148051677954844820299361047756152558220446726300626182221833720769976988706338711073742052629396032776735761700020545059602742370195421981524096266998385349195698524738205413652794130600284864016812012148785749644645775865137635398164260924315154612356632101720",
                "-0.50543305448969538279768498980834495172139910146661993278982756034184925772233499926828249610945144825215140496314472505251613924092530457949088976177276258115793711047920896359726607916443054161767942128102038575551812482701832682374028795290197380809339690939009861812749702849212581763201032051583311442539622205135106285824",
            ),
        ];
        for &(p, gpos, gneg, lng) in cases {
            let half = ExactNum::from_u8(1, p).ldexp(-1, p, RoundingMode::None);
            let g = half.barnes_g(p, RoundingMode::ToEven, &mut cc);
            let want = ExactNum::parse(
                gpos,
                crate::Radix::Dec,
                4 * p,
                RoundingMode::ToEven,
                &mut cc,
            );
            let d = ExactNum::sub_ref(&g, &want, p, RoundingMode::None).abs();
            let bits = if d.is_zero() {
                10_000
            } else {
                (want.exponent().unwrap_or(0) - d.exponent().unwrap_or(0)) as i32
            };
            assert!(
                bits >= (p as i32) - 16 || d.is_zero(),
                "G(1/2) p={p} only {bits} bits"
            );
            let gm = half.neg_ref().barnes_g(p, RoundingMode::ToEven, &mut cc);
            let wantn = ExactNum::parse(
                gneg,
                crate::Radix::Dec,
                4 * p,
                RoundingMode::ToEven,
                &mut cc,
            );
            assert!(near(&gm, &wantn, p), "G(-1/2) p={p} got {:?}", gm);
            let lg = crate::hurwitz_jet::log_barnes_g_zeta(&half, p, &mut cc);
            let wantl =
                ExactNum::parse(lng, crate::Radix::Dec, 4 * p, RoundingMode::ToEven, &mut cc);
            assert!(near(&lg, &wantl, p), "LogG(1/2) p={p} got {:?}", lg);
        }
        Ok(())
    }

    /// FLINT 3.6 golds for G(±1/2) at p=4096 and 16384 (dest widths below
    /// the six official rows at p=65536, which live in
    /// `zf_barnes_g_half_matches_flint_golds_p65536`).
    #[test]
    fn zf_barnes_g_half_matches_flint_golds_high_p() -> Result<(), String> {
        let mut cc = Consts::new()?;
        let raw = include_str!("testdata/barnes_g_half_flint_golds.txt");
        for ln in raw.lines() {
            let ln = ln.trim();
            if ln.is_empty() || ln.starts_with('#') {
                continue;
            }
            let mut parts = ln.splitn(3, ' ');
            let p: usize = parts.next().must("field")?.parse().must("parse")?;
            let sign = parts.next().must("field")?;
            let dec = parts.next().must("field")?;
            if p >= 65_536 {
                continue;
            }
            let t0 = std::time::Instant::now();
            let mut z = ExactNum::from_u8(1, p).ldexp(-1, p, RoundingMode::None);
            if sign == "-" {
                z = z.neg();
            }
            let g = z.barnes_g(p, RoundingMode::ToEven, &mut cc);
            let ms = t0.elapsed().as_millis();
            let want =
                ExactNum::parse(dec, crate::Radix::Dec, 4 * p, RoundingMode::ToEven, &mut cc);
            let d = ExactNum::sub_ref(&g, &want, p, RoundingMode::None).abs();
            let bits = if d.is_zero() {
                10_000
            } else {
                (want.exponent().unwrap_or(0) - d.exponent().unwrap_or(0)) as i32
            };
            eprintln!("G({sign}1/2) p={p}: {ms} ms, {bits} bits");
            assert!(
                bits >= (p as i32) - 16 || d.is_zero(),
                "G({sign}1/2) p={p} only {bits} bits after {ms} ms"
            );
            assert!(
                crate::test_time::within_ms(ms, 90_000),
                "G({sign}1/2) p={p} must finish under 90 s; took {ms} ms"
            );
        }
        Ok(())
    }

    /// FLINT golds for G(±1/2) at dest p=2^16. Fresh-process first fills are
    /// about 46 s, under `ZFS_WALL=120`.
    #[test]
    fn zf_barnes_g_half_matches_flint_golds_p65536() -> Result<(), String> {
        let mut cc = Consts::new()?;
        let raw = include_str!("testdata/barnes_g_half_flint_golds.txt");
        for ln in raw.lines() {
            let ln = ln.trim();
            if ln.is_empty() || ln.starts_with('#') {
                continue;
            }
            let mut parts = ln.splitn(3, ' ');
            let p: usize = parts.next().must("field")?.parse().must("parse")?;
            let sign = parts.next().must("field")?;
            let dec = parts.next().must("field")?;
            if p < 65_536 {
                continue;
            }
            let t0 = std::time::Instant::now();
            let mut z = ExactNum::from_u8(1, p).ldexp(-1, p, RoundingMode::None);
            if sign == "-" {
                z = z.neg();
            }
            let g = z.barnes_g(p, RoundingMode::ToEven, &mut cc);
            let ms = t0.elapsed().as_millis();
            let want =
                ExactNum::parse(dec, crate::Radix::Dec, 4 * p, RoundingMode::ToEven, &mut cc);
            let d = ExactNum::sub_ref(&g, &want, p, RoundingMode::None).abs();
            let bits = if d.is_zero() {
                10_000
            } else {
                (want.exponent().unwrap_or(0) - d.exponent().unwrap_or(0)) as i32
            };
            eprintln!("G({sign}1/2) p={p}: {ms} ms, {bits} bits");
            assert!(
                bits >= (p as i32) - 16 || d.is_zero(),
                "G({sign}1/2) p={p} only {bits} bits after {ms} ms"
            );
        }
        Ok(())
    }

    /// G(2^{30}) overflows the exponent range (DLMF 5.17.5: log₂ G(z) ∼ (z²/2) log₂ z).
    /// C99 7.12.1: Down/ToZero must return +MAX, not +Inf; Up returns +Inf.
    /// G(+Inf) = +Inf in every mode; G(+MAX) overflows by the same rule (not InvalidArgument).
    #[test]
    fn zf_barnes_g_large_positive_overflows_by_mode() -> Result<(), crate::Error> {
        let mut cc = Consts::new()?;
        let p = 128;
        let two_30 = ExactNum::from_u32(1u32 << 30, p);
        let down = two_30.barnes_g(p, RoundingMode::Down, &mut cc);
        let tozero = two_30.barnes_g(p, RoundingMode::ToZero, &mut cc);
        let up = two_30.barnes_g(p, RoundingMode::Up, &mut cc);
        let max = ExactNum::max_value(p);
        // 3·2^{28} ∈ [2^{29}, 2^{30}): the lb≥30 bound does not fire, but
        // (z²/2) log₂ z still exceeds EMAX.
        let mid = ExactNum::from_u32(3u32 << 28, p);
        let mid_down = mid.barnes_g(p, RoundingMode::Down, &mut cc);
        let mid_up = mid.barnes_g(p, RoundingMode::Up, &mut cc);
        assert!(
            finite(&mid_down) && !mid_down.is_negative() && mid_down.compare(&max) == Some(0),
            "G(3·2^28) Down should be +MAX, got inf={} nan={}",
            mid_down.is_inf(),
            mid_down.is_nan()
        );
        assert!(
            mid_up.is_inf_pos(),
            "G(3·2^28) Up should be +Inf, got nan={}",
            mid_up.is_nan()
        );
        assert!(
            finite(&down) && !down.is_negative() && down.compare(&max) == Some(0),
            "G(2^30) Down should be +MAX, got inf={} nan={}",
            down.is_inf(),
            down.is_nan()
        );
        assert!(
            finite(&tozero) && !tozero.is_negative() && tozero.compare(&max) == Some(0),
            "G(2^30) ToZero should be +MAX, got inf={} nan={}",
            tozero.is_inf(),
            tozero.is_nan()
        );
        assert!(
            up.is_inf_pos(),
            "G(2^30) Up should be +Inf, got nan={}",
            up.is_nan()
        );

        let inf = crate::ext::INF_POS;
        for rm in [
            RoundingMode::Up,
            RoundingMode::Down,
            RoundingMode::ToZero,
            RoundingMode::FromZero,
            RoundingMode::ToEven,
            RoundingMode::ToOdd,
            RoundingMode::None,
        ] {
            let g = inf.barnes_g(p, rm, &mut cc);
            assert!(
                g.is_inf_pos(),
                "G(+Inf) should be +Inf in {rm:?}, nan={}",
                g.is_nan()
            );
        }

        let gmax_down = max.barnes_g(p, RoundingMode::Down, &mut cc);
        let gmax_up = max.barnes_g(p, RoundingMode::Up, &mut cc);
        assert!(
            finite(&gmax_down) && !gmax_down.is_negative() && gmax_down.compare(&max) == Some(0),
            "G(+MAX) Down should be +MAX, got inf={} nan={}",
            gmax_down.is_inf(),
            gmax_down.is_nan()
        );
        assert!(
            gmax_up.is_inf_pos(),
            "G(+MAX) Up should be +Inf, got nan={}",
            gmax_up.is_nan()
        );
        Ok(())
    }

    /// 1F0(1;;2) = (1-2)^{-1} = -1 exactly (DLMF 16.2.5). The Meijer continuation
    /// at f7cdde7/82bd851 missed the last ulp in Up (d0008803 and the four
    /// higher-precision Up twins).
    #[test]
    fn zf_hypergeom_1f0_at_two_is_exact_minus_one() -> Result<(), crate::Error> {
        let p = 64;
        let mut cc = Consts::new()?;
        let z = ExactNum::from_u8(2, p);
        let a = ExactNum::from_u8(1, p);
        let want = ExactNum::from_i8(-1, p);
        for rm in [
            RoundingMode::Up,
            RoundingMode::Down,
            RoundingMode::ToZero,
            RoundingMode::FromZero,
            RoundingMode::ToEven,
            RoundingMode::ToOdd,
            RoundingMode::None,
        ] {
            let g = z.hypergeom_pfq(core::slice::from_ref(&a), &[], p, rm, &mut cc);
            assert!(
                finite(&g) && g.compare(&want) == Some(0),
                "1F0(1;;2) in {rm:?} should be exactly -1, got inf={} nan={} exp={:?}",
                g.is_inf(),
                g.is_nan(),
                g.exponent()
            );
        }
        Ok(())
    }

    /// Li_2(1 − 2^{-100}) is within a few ulps of ζ(2) (DLMF 25.12.2). The defining
    /// series at 82bd851/291594b only recovered 7 bits (t-zf-156-polylog).
    #[test]
    fn zf_polylog_dilog_near_one() -> Result<(), crate::Error> {
        let p = 256;
        let mut cc = Consts::new()?;
        let rm = RoundingMode::ToEven;
        let one = ExactNum::from_u8(1, p);
        let eps = ExactNum::from_u8(1, p).ldexp(-100, p, RoundingMode::None);
        let z = one.sub(&eps, p, RoundingMode::None);
        let got = z.polylog(2, p, rm, &mut cc);
        // Gold from the same identity, with Li_2(2^{-100}) from the series (tiny z).
        let wrk = work_p(p).saturating_add(WORD_BIT_SIZE);
        let nr = RoundingMode::None;
        let li2_eps = eps.polylog(2, wrk, nr, &mut cc);
        let ln_z = z.ln(wrk, nr, &mut cc);
        let ln_eps = eps.ln(wrk, nr, &mut cc);
        let zeta2 = ExactNum::from_u8(2, wrk).riemann_zeta(wrk, nr, &mut cc);
        let want = zeta2
            .sub(&li2_eps, wrk, nr)
            .sub(&ln_z.mul(&ln_eps, wrk, nr), wrk, nr);
        let want = finish(want, p, rm);
        assert!(
            finite(&got) && got.compare(&want) == Some(0),
            "Li_2(1-2^{{-100}}) ToEven should match DLMF 25.12.2, got inf={} nan={}",
            got.is_inf(),
            got.is_nan()
        );
        Ok(())
    }

    /// The former `n > 62` refusal (and `hurwitz_zeta`'s `small_int(..., 2, 64)`
    /// range that made `n = 64` impossible) is gone. `n = 63` uses
    /// `ζ(64, z)`; `n = 64` needs `ζ(65, z)`.
    ///
    /// Golds: mpmath `polygamma` / `zeta` at 260 dps (no limit), agreeing with
    /// FLINT `acb` (`z.polygamma(63)` at z=1, `acb.zeta(65, 3/2)`).
    #[test]
    fn caps_polygamma_order_above_62() -> Result<(), crate::Error> {
        let mut cc = Consts::new()?;
        let modes = [
            RoundingMode::ToEven,
            RoundingMode::ToOdd,
            RoundingMode::Up,
            RoundingMode::Down,
            RoundingMode::ToZero,
            RoundingMode::FromZero,
            RoundingMode::None,
        ];
        fn dec(s: &str, wp: usize, cc: &mut Consts) -> ExactNum {
            ExactNum::parse(s, crate::Radix::Dec, wp, RoundingMode::ToEven, cc)
        }
        let half3 = |wp: usize, rm: RoundingMode| {
            ExactNum::from_u8(3, wp).div(&ExactNum::from_u8(2, wp), wp, rm)
        };
        // (kind, n, z-tag, gold)
        let rows: &[(&str, u64, &str, &str)] = &[
            (
                "pg",
                63,
                "1",
                "1.982608315404440064223624120499941542539576696683473298878843684608867521539038300839454224920286282265801298832647262360747899047118665117470397350554297883462598454622584527035715463837940718445621638691808802548235194e+87",
            ),
            (
                "pg",
                63,
                "3/2",
                "1.065114614704354774083764694179462660512011471463142372110324241059047586063749768088287670860477432803596786010891101003768290121765596839008910161155155849918185055881767138602262546860427719705762614570805628259383470e+76",
            ),
            (
                "pg",
                64,
                "3/2",
                "-4.544489022738568855454557905100303452821656239017902378244380322112111447056476691735435395961717998511182663752882031613632858590970875789831817123311242573234578925986576826574896117772306508619996501460057888470552830e+77",
            ),
            (
                "hz",
                65,
                "3/2",
                "3.581526438105602847926440864063557031949546716502448624191871882983324210396937084017395540706111037533681084763596594639820758387295454430614404409367941426177117392975198825398343054876253866376732416947990863959777414e-12",
            ),
        ];
        let mut bad = Vec::new();
        for &(kind, n, ztag, gold_s) in rows {
            for &p in &[64usize, 256] {
                for &rm in &modes {
                    let wp = 1024;
                    let want = finish(dec(gold_s, wp, &mut cc), p, rm);
                    let z = if ztag == "1" {
                        ExactNum::from_u8(1, wp)
                    } else {
                        half3(wp, RoundingMode::None)
                    };
                    let got = if kind == "pg" {
                        z.polygamma(n as usize, p, rm, &mut cc)
                    } else {
                        ExactNum::from_u64(n, wp).hurwitz_zeta(&z, p, rm, &mut cc)
                    };
                    if got.compare(&want) != Some(0) {
                        bad.push(format!(
                            "{kind}({n}, {ztag}) p={p} {rm:?} got {got} want {want}"
                        ));
                    }
                }
            }
        }
        assert!(bad.is_empty(), "{} wrong:\n{}", bad.len(), bad.join("\n"));
        Ok(())
    }

    /// arcdn(0|1) = K(1) = +∞, because dn(u|1) = sech(u) → 0 as u → +∞.
    /// Both signs of zero; every rounding mode returns +Inf (a pole, not a
    /// finite overflow that C99 7.12.1 would map to +MAX).
    #[test]
    fn zf_jacobi_arcdn_zero_at_m_one_is_pos_inf() -> Result<(), String> {
        let mut cc = Consts::new().must("Consts")?;
        let p = 64;
        let modes = [
            RoundingMode::ToEven,
            RoundingMode::ToOdd,
            RoundingMode::Up,
            RoundingMode::Down,
            RoundingMode::ToZero,
            RoundingMode::FromZero,
            RoundingMode::None,
        ];
        let one = ExactNum::from_u8(1, p);
        let pos0 = ExactNum::new(p);
        let mut neg0 = ExactNum::new(p);
        neg0.set_sign(crate::Sign::Neg);
        for (tag, x) in [("+0", &pos0), ("-0", &neg0)] {
            for &rm in &modes {
                let g = x.jacobi_arcdn(&one, p, rm, &mut cc);
                assert!(
                    g.is_inf_pos(),
                    "arcdn({tag}|1) p={p} {rm:?} should be +Inf, got inf={} nan={} err={:?}",
                    g.is_inf(),
                    g.is_nan(),
                    g.err()
                );
            }
        }
        let p2 = 2048;
        let one2 = ExactNum::from_u8(1, p2);
        let z2 = ExactNum::new(p2);
        let g2 = z2.jacobi_arcdn(&one2, p2, RoundingMode::ToEven, &mut cc);
        assert!(
            g2.is_inf_pos(),
            "arcdn(+0|1) p=2048 ToEven should be +Inf, got inf={} nan={} err={:?}",
            g2.is_inf(),
            g2.is_nan(),
            g2.err()
        );
        Ok(())
    }
}
