//! Kelvin functions of large order from the exponential-form uniform (Debye) expansion of `I_ν(νz)` and `K_ν(νz)`,
//! with the error bound of T. M. Dunster, "Liouville-Green expansions of exponential form, with an application to
//! modified Bessel functions", Proc. Roy. Soc. Edinburgh A 150 (2020) 1289–1311 (arXiv:1708.00548), Theorem 1.1
//! and §5 (5.19), (5.25), with (1.19)–(1.23), (1.26), (1.27).
//!
//! `ber_ν x + i bei_ν x = e^{iνπ/2} I_ν(x e^{iπ/4})` (DLMF 10.61.1 with 10.27.6) and
//! `ker_ν x + i kei_ν x = e^{−iνπ/2} K_ν(x e^{iπ/4})` (10.61.2), so with `ν > 0`, `z = (x/ν) e^{iπ/4}`:
//! `ξ = √(1+z²) + ln(z/(1 + √(1+z²)))`, `q = (1+z²)^{-1/2}`,
//! `I_ν(νz) = ν^ν/(e^ν Γ(ν+1)) (1+z²)^{-1/4} exp{νξ + Σ_{s<n} (Ẽ_s(q) − k_s)/ν^s} (1 + η₁)`,
//! `K_ν(νz) = (π/(2ν))^{1/2} (1+z²)^{-1/4} exp{−νξ + Σ_{s<n} (−1)^s Ẽ_s(q)/ν^s} (1 + η₂)`, and
//! `|η| ≤ (Ω/ν^n) exp(4Θ/ν + Ω/ν^n)`, `Ω = 2∫|F_n dξ| + Σ_{s=1}^{n−1} ν^{-s} ∫|G_{n,s} dξ|`,
//! `Θ = Σ_{s=0}^{n−2} ν^{-s} ∫|F_{s+1} dξ|`, the integrals along a progressive path from `z = 0` (I) or `z = ∞` (K).
//! The ray `z = r e^{iπ/4}` is one for both: `Re dξ/dr = Re √(1 + i r²)/r > 0`. In `q`, `dξ = −dq/(q²(1−q²))`, so each
//! integral is `∫|P(q) dq|` with the polynomial `P = F̃/(q²(1−q²))` (or `G̃/(q²(1−q²))`); on the ray, with `u = r²`,
//! `|q| = (1+u²)^{-1/4}` and `|dq| = ½ (1+u²)^{-3/4} du`, so `∫|P dq| ≤ Σ_k |c_k| J_k` ([`debye_j_bound`]).

use super::{finite, word_p, ziv_round, KelvinWhich};
use crate::defs::WORD_BIT_SIZE;
use crate::Consts;
use crate::ExactComplex;
use crate::ExactNum;
use crate::RoundingMode;
use alloc::vec::Vec;

/// Most terms: `1 ≤ n ≤ DEBYE_MAX_N` (`ν^{-24} ≤ 2^-384` at the gate).
const DEBYE_MAX_N: usize = 24;
/// Width of the exact dyadic arithmetic on `F̃_s`, `P_s` and `G̃_{n,s}`: their numerators stay below `2^140` for
/// `s ≤ 24` (products below `2^290`, sums a few bits more), so nothing is rounded at 640 bits.
const DEBYE_EXACT_P: usize = 640;
/// The path serves `|ν| ≥ 2^16` (exponent field of `|ν|` at least 17).
const DEBYE_MIN_NU_EXP: i64 = 17;
/// Bits the rounding of the value costs at width `w`, against `A` ([`DebyeEval::a`]): `|ΔL| ≤ A 2^(DEBYE_ROUND_BITS − w)`.
const DEBYE_ROUND_BITS: i64 = 20;

type Poly = Vec<ExactNum>;

fn ex_zero() -> ExactNum {
    ExactNum::new(DEBYE_EXACT_P)
}

fn ex_word(v: u64) -> ExactNum {
    ExactNum::from_word(v, WORD_BIT_SIZE)
}

/// Exact product of two polynomials.
fn pmul(a: &[ExactNum], b: &[ExactNum]) -> Poly {
    let p = DEBYE_EXACT_P;
    let none = RoundingMode::None;
    let len = (a.len() + b.len()).saturating_sub(1).max(1);
    let mut r: Poly = (0..len).map(|_| ex_zero()).collect();
    for (i, x) in a.iter().enumerate() {
        if x.is_zero() {
            continue;
        }
        for (j, y) in b.iter().enumerate() {
            if y.is_zero() {
                continue;
            }
            if let Some(slot) = r.get_mut(i + j) {
                *slot = ExactNum::add_ref(slot, &ExactNum::mul_ref(x, y, p, none), p, none);
            }
        }
    }
    r
}

/// `a + c·b` exactly (`c` dyadic), in place of `a`.
fn padd_scaled(mut a: Poly, b: &[ExactNum], c: &ExactNum) -> Poly {
    let p = DEBYE_EXACT_P;
    let none = RoundingMode::None;
    if a.len() < b.len() {
        a.resize_with(b.len(), ex_zero);
    }
    for (slot, y) in a.iter_mut().zip(b) {
        if !y.is_zero() {
            *slot = ExactNum::add_ref(slot, &ExactNum::mul_ref(y, c, p, none), p, none);
        }
    }
    a
}

/// `F̃_1 = q²(1−q²)(5q²−1)/8` and `F̃_{s+1} = ½ q²(1−q²) F̃_s' − ½ Σ_{j=1}^{s−1} F̃_j F̃_{s−j}` (Dunster (5.5), (5.7);
/// the sum is empty at `s = 1`, which is (5.6)). Dyadic, so exact at [`DEBYE_EXACT_P`].
fn debye_next_f(f: &[Poly]) -> Poly {
    let p = DEBYE_EXACT_P;
    let none = RoundingMode::None;
    let s = f.len();
    if s == 0 {
        let e = |n: i8| ExactNum::from_i8(n, 64).ldexp(-3, p, none);
        return Vec::from([ex_zero(), ex_zero(), e(-1), ex_zero(), e(6), ex_zero(), e(-5)]);
    }
    let Some(last) = f.last() else {
        return Vec::new();
    };
    // ½ (q² − q⁴) F̃_s'.
    let der: Poly = last
        .iter()
        .enumerate()
        .skip(1)
        .map(|(i, c)| ExactNum::mul_ref(c, &ex_word(i as u64), p, none))
        .collect();
    let half = ExactNum::from_u8(1, 64).ldexp(-1, p, none);
    let w = Vec::from([ex_zero(), ex_zero(), half.abs_ref(), ex_zero(), half.neg_ref()]);
    let mut r = pmul(&w, &der);
    let mhalf = half.neg_ref();
    for j in 1..s {
        if let (Some(a), Some(b)) = (f.get(j - 1), f.get(s - j - 1)) {
            r = padd_scaled(r, &pmul(a, b), &mhalf);
        }
    }
    r
}

/// `a / (q² − q⁴)` exactly, or `None` if the division leaves a remainder (it never does for `F̃_s`, `G̃_{n,s}`).
/// Bottom up: the `q^{k+2}` coefficient of `(q² − q⁴) Q` is `Q_k − Q_{k−2}`, so `Q_k = a_{k+2} + Q_{k−2}`; the
/// division is exact iff `a_0 = a_1 = 0` and the two `Q_k` past `deg − 4` vanish.
fn pdiv_w(a: &[ExactNum]) -> Option<Poly> {
    let p = DEBYE_EXACT_P;
    let none = RoundingMode::None;
    let deg = a.iter().rposition(|c| !c.is_zero()).unwrap_or(0);
    if deg < 4 {
        return a
            .iter()
            .all(ExactNum::is_zero)
            .then(|| Vec::from([ex_zero()]));
    }
    if !(a.first()?.is_zero() && a.get(1)?.is_zero()) {
        return None;
    }
    let zero = ex_zero();
    let mut quo: Poly = Vec::with_capacity(deg - 1);
    for k in 0..=deg - 2 {
        let prev = if k >= 2 { quo.get(k - 2)? } else { &zero };
        let qk = ExactNum::add_ref(a.get(k + 2)?, prev, p, none);
        quo.push(qk);
    }
    if !(quo.get(deg - 3)?.is_zero() && quo.get(deg - 2)?.is_zero()) {
        return None;
    }
    quo.truncate(deg - 3);
    Some(quo)
}

/// Polynomials of the expansion, grown on demand: `F̃_s`, `P_s = F̃_s/(q²(1−q²))` (index `s − 1`).
struct DebyePolys {
    f: Vec<Poly>,
    p: Vec<Poly>,
}

impl DebyePolys {
    fn new() -> Self {
        DebyePolys {
            f: Vec::new(),
            p: Vec::new(),
        }
    }

    /// Make `F̃_1..F̃_s` and `P_1..P_s` available.
    fn grow(&mut self, s: usize) -> Option<()> {
        while self.f.len() < s {
            let next = debye_next_f(&self.f);
            let q = pdiv_w(&next)?;
            self.f.push(next);
            self.p.push(q);
        }
        Some(())
    }

    fn p_s(&self, s: usize) -> Option<&Poly> {
        self.p.get(s.checked_sub(1)?)
    }

    /// `G̃_{n,s}/(q²(1−q²))`, `G̃_{n,s} = Σ_{k=s}^{n−1} F̃_k F̃_{s+n−k−1}` (Dunster (5.23)).
    fn q_ns(&self, n: usize, s: usize) -> Option<Poly> {
        let mut g: Poly = Vec::from([ex_zero()]);
        let one = ExactNum::from_u8(1, 64);
        for k in s..n {
            let a = self.f.get(k.checked_sub(1)?)?;
            let b = self.f.get((s + n - k - 1).checked_sub(1)?)?;
            g = padd_scaled(g, &pmul(a, b), &one);
        }
        pdiv_w(&g)
    }
}

/// Which solution: `I` (recessive at `z = 0`, path from `0`) or `K` (recessive at `z = ∞`, path from `∞`).
#[derive(Clone, Copy, PartialEq, Eq, Debug)]
enum DebyeKind {
    I,
    K,
}

/// Upper bound (64 bits, rounded up) on `½ ∫ (1+u²)^{-(k+3)/4} du` over `[0, U]` (I) or `[U, ∞)` (K), `U = r²`:
/// the whole integral is below `1 + 2/(k+1)` (`≤ 1` on `[0,1]`, `∫_1^∞ u^{-(k+3)/2} = 2/(k+1)`), the I part below `U`,
/// the K part below `∫_U^∞ u^{-(k+3)/2} = (2/(k+1)) r^{−(k+1)}`. `r_lo ≤ r`, `u_hi ≥ r²`.
fn debye_j_bound(k: usize, kind: DebyeKind, r_lo: &ExactNum, u_hi: &ExactNum) -> ExactNum {
    let up = RoundingMode::Up;
    let k1 = ex_word(k as u64 + 1);
    let two_k1 = ExactNum::from_u8(2, 64).div(&k1, 64, up);
    let tot = ExactNum::add_ref(&two_k1, &ExactNum::from_u8(1, 64), 64, up);
    let part = match kind {
        DebyeKind::I => u_hi.abs_ref(),
        DebyeKind::K => {
            let e = i64::try_from(k + 1).unwrap_or(i64::MAX);
            // r^{−(k+1)} ≤ r_lo^{−(k+1)}, by powers of r_lo rounded down, then inverted up.
            let mut pw = ExactNum::from_u8(1, 64);
            for _ in 0..e.min(4096) {
                pw = pw.mul(r_lo, 64, RoundingMode::Down);
            }
            if pw.is_zero() {
                return tot.ldexp(-1, 64, up);
            }
            two_k1.div(&pw, 64, up)
        }
    };
    let m = if part.compare(&tot).is_some_and(|o| o < 0) { part } else { tot };
    m.ldexp(-1, 64, up)
}

/// `Σ_k |c_k| J_k` for one polynomial (64 bits, up).
fn debye_majorant(
    poly: &[ExactNum],
    kind: DebyeKind,
    r_lo: &ExactNum,
    u_hi: &ExactNum,
) -> ExactNum {
    let up = RoundingMode::Up;
    let mut acc = ExactNum::new(64);
    for (k, c) in poly.iter().enumerate() {
        if c.is_zero() {
            continue;
        }
        let ca = c.abs_ref().round(64, up);
        acc = acc.add(&ca.mul(&debye_j_bound(k, kind, r_lo, u_hi), 64, up), 64, up);
    }
    acc
}

/// Dunster's bound `(Ω/ν^n) exp(4Θ/ν + Ω/ν^n)` (64 bits, up) for `n` terms, `nu_lo ≤ |ν|`.
fn debye_bound(
    polys: &mut DebyePolys,
    n: usize,
    kind: DebyeKind,
    nu_lo: &ExactNum,
    r_lo: &ExactNum,
    u_hi: &ExactNum,
    cc: &mut Consts,
) -> Option<ExactNum> {
    let up = RoundingMode::Up;
    polys.grow(n)?;
    let maj = |p: &Poly| debye_majorant(p, kind, r_lo, u_hi);
    // ν^{-s} rounded up.
    let inv_pow = |s: usize| -> ExactNum {
        let mut v = ExactNum::from_u8(1, 64);
        for _ in 0..s {
            v = v.div(nu_lo, 64, up);
        }
        v
    };
    let mut omega = maj(polys.p_s(n)?).ldexp(1, 64, up);
    for s in 1..n {
        let q = polys.q_ns(n, s)?;
        omega = omega.add(&maj(&q).mul(&inv_pow(s), 64, up), 64, up);
    }
    let mut theta = ExactNum::new(64);
    for s in 0..n.saturating_sub(1) {
        theta = theta.add(&maj(polys.p_s(s + 1)?).mul(&inv_pow(s), 64, up), 64, up);
    }
    let om = omega.mul(&inv_pow(n), 64, up);
    let arg = theta.ldexp(2, 64, up).div(nu_lo, 64, up).add(&om, 64, up);
    let e = arg.exp(64, up, cc);
    finite(&e).then(|| om.mul(&e, 64, up))
}

/// Fewest terms `n ≤ DEBYE_MAX_N` whose bound is below `2^(−target)`, with the bound; `None` if none is.
fn debye_choose_n(
    polys: &mut DebyePolys,
    target: i64,
    kind: DebyeKind,
    nu_lo: &ExactNum,
    r_lo: &ExactNum,
    u_hi: &ExactNum,
    cc: &mut Consts,
) -> Option<(usize, ExactNum)> {
    for n in 1..=DEBYE_MAX_N {
        let b = debye_bound(polys, n, kind, nu_lo, r_lo, u_hi, cc)?;
        if b.is_zero() || b.exponent().is_some_and(|e| e <= -target) {
            return Some((n, b));
        }
    }
    None
}

/// `Ẽ_s(q) = −Σ_k c_k q^{k+1}/(k+1)` for `P_s = Σ c_k q^k` (Dunster (5.8)), at width `w`.
fn debye_e_at(ps: &[ExactNum], q: &ExactComplex, w: usize) -> ExactComplex {
    let none = RoundingMode::None;
    let mut acc = ExactComplex::new(ExactNum::new(w), ExactNum::new(w));
    for (k, c) in ps.iter().enumerate().rev() {
        let ck = ExactNum::div_ref(c, &ex_word(k as u64 + 1), w, none).neg_ref();
        acc = acc
            .mul(q, w, none)
            .add(&ExactComplex::new(ck, ExactNum::new(w)), w, none);
    }
    acc.mul(q, w, none)
}

/// `k_s = Ẽ_s(1) = −Σ_k c_k/(k+1)` at width `w`.
fn debye_k_s(ps: &[ExactNum], w: usize) -> ExactNum {
    let none = RoundingMode::None;
    let mut acc = ExactNum::new(w);
    for (k, c) in ps.iter().enumerate() {
        acc = acc.sub(
            &ExactNum::div_ref(c, &ex_word(k as u64 + 1), w, none),
            w,
            none,
        );
    }
    acc
}

/// `Σ_k |c_k|/(k+1)` (64 bits, up): bounds `|Ẽ_s(q)|` and `|k_s|` on the ray (`|q| ≤ 1`).
fn debye_e_size(ps: &[ExactNum]) -> ExactNum {
    let up = RoundingMode::Up;
    let mut acc = ExactNum::new(64);
    for (k, c) in ps.iter().enumerate() {
        acc = acc.add(
            &c.abs_ref()
                .round(64, up)
                .div(&ex_word(k as u64 + 1), 64, up),
            64,
            up,
        );
    }
    acc
}

/// One evaluation of `L = ln V` (complex) at width `w` with `n` terms, and `A`, the size the rounding error of `L`
/// is measured against: `|ΔL| ≤ A 2^(DEBYE_ROUND_BITS − w)`. Every operation below is a correctly rounded or
/// faithful primitive (relative error at most `2^(2−w)`); the absolute error of each summand of `L` is at most
/// `2^(8−w)` times its size (`ν·ξ` carries the errors of `z`, `√(1+z²)` and the logarithm: `|Δξ| ≤ 2^(6−w)(|√(1+z²)| +
/// |ln(·)| + 1)`, the derivative of `ξ` in `z` being `√(1+z²)/z`), and `A` adds those sizes (plus `|ν|(|ln|ν|| + 2)` for
/// the prefactor, `2|ν|` for the phase `νπ/2`, `Σ ν^{-s} 2 Σ|c_k|/(k+1)` for the sum, `|n₂| ln 2` and 4). With at most
/// `2^10` such operations, `2^(8+10) < 2^DEBYE_ROUND_BITS`.
struct DebyeEval {
    l: ExactComplex,
    a: ExactNum,
}

fn debye_log_value(
    polys: &DebyePolys,
    x: &ExactNum,
    nu: &ExactNum,
    kind: DebyeKind,
    n: usize,
    w: usize,
    cc: &mut Consts,
) -> Option<DebyeEval> {
    let none = RoundingMode::None;
    let up = RoundingMode::Up;
    let anu = nu.abs_ref();
    let zr = ExactNum::div_ref(x, &anu, w, none);
    let sqrt2 = ExactNum::from_u8(2, w).sqrt(w, none);
    let h = ExactNum::div_ref(&zr, &sqrt2, w, none);
    let z = ExactComplex::new(h.abs_ref(), h);
    // 1 + z² = 1 + i r².
    let one_z2 = ExactComplex::new(
        ExactNum::from_u8(1, w),
        ExactNum::mul_ref(&zr, &zr, w, none),
    );
    let s1 = one_z2.sqrt(w, none, cc);
    let q = ExactComplex::new(ExactNum::from_u8(1, w), ExactNum::new(w)).div(&s1, w, none);
    let one_s1 = ExactComplex::new(ExactNum::from_u8(1, w), ExactNum::new(w)).add(&s1, w, none);
    let lnt = z.div(&one_s1, w, none).ln(w, none, cc);
    let xi = ExactComplex::add_ref(&s1, &lnt, w, none);
    let anu_c = ExactComplex::new(anu.abs_ref(), ExactNum::new(w));
    let nu_xi = anu_c.mul(&xi, w, none);
    let mut sum = ExactComplex::new(ExactNum::new(w), ExactNum::new(w));
    let mut sum_size = ExactNum::new(64);
    let mut inv = ExactNum::from_u8(1, w);
    let mut inv_up = ExactNum::from_u8(1, 64);
    let anu_lo = anu.abs_ref().round(64, RoundingMode::Down);
    for s in 1..n {
        let ps = polys.p_s(s)?;
        inv = inv.div(&anu, w, none);
        inv_up = inv_up.div(&anu_lo, 64, up);
        let mut e = debye_e_at(ps, &q, w);
        match kind {
            DebyeKind::I => {
                e = e.sub(
                    &ExactComplex::new(debye_k_s(ps, w), ExactNum::new(w)),
                    w,
                    none,
                );
            }
            DebyeKind::K => {
                if s % 2 == 1 {
                    e = ExactComplex::new(e.re().neg_ref(), e.im().neg_ref());
                }
            }
        }
        let invc = ExactComplex::new(inv.abs_ref(), ExactNum::new(w));
        sum = sum.add(&e.mul(&invc, w, none), w, none);
        sum_size = sum_size.add(
            &debye_e_size(ps).ldexp(1, 64, up).mul(&inv_up, 64, up),
            64,
            up,
        );
    }
    let quarter = one_z2.ln(w, none, cc).ldexp(-2, w, none);
    let pi = cc.pi(w, none);
    let ln_nu = anu.ln(w, none, cc);
    let (pref, phase_sign, main) = match kind {
        DebyeKind::I => {
            // ln(ν^ν e^{−ν}/Γ(ν+1)).
            let nu1 = ExactComplex::new(
                ExactNum::add_ref(&anu, &ExactNum::from_u8(1, w), w, none),
                ExactNum::new(w),
            );
            let lg = nu1.ln_gamma(w, none, cc);
            let pr = ExactNum::mul_ref(&anu, &ln_nu, w, none)
                .sub(&anu, w, none)
                .sub(lg.re(), w, none);
            (pr, false, nu_xi)
        }
        DebyeKind::K => {
            let two_nu = anu.ldexp_ref(1, w, none);
            let pr = ExactNum::div_ref(&pi, &two_nu, w, none)
                .ln(w, none, cc)
                .ldexp(-1, w, none);
            (
                pr,
                true,
                ExactComplex::new(nu_xi.re().neg_ref(), nu_xi.im().neg_ref()),
            )
        }
    };
    // Phase ±iνπ/2 with the signed ν (negative integers: J_{−m} = (−1)^m J_m, K_{−ν} = K_ν).
    let mut ph = ExactNum::mul_ref(nu, &pi, w, none).ldexp(-1, w, none);
    if phase_sign {
        ph = ph.neg_ref();
    }
    let l =
        main.add(&sum, w, none)
            .sub(&quarter, w, none)
            .add(&ExactComplex::new(pref, ph), w, none);
    let a = anu
        .round(64, up)
        .mul(
            &s1.abs(64, up)
                .add(&lnt.abs(64, up), 64, up)
                .add(&ln_nu.abs_ref().round(64, up), 64, up)
                .add(&ExactNum::from_u8(5, 64), 64, up),
            64,
            up,
        )
        .add(&quarter.abs(64, up), 64, up)
        .add(&sum_size, 64, up)
        .add(&ExactNum::from_u8(4, 64), 64, up);
    Some(DebyeEval { l, a })
}

/// Exponent `ed` of the relative error of `M` (below `2^ed`) at width `wi`: the rounding part `A_tot 2^(DEBYE_ROUND_BITS
/// + 1 − wi)` ([`DebyeEval::a`] plus `|n₂|`, one more bit for `exp`) against the truncation bound `b` of the chosen `n`
/// (`b = 0` adds nothing: `i64::MIN / 4` loses every `max`), plus one bit for their sum.
fn debye_rel_err_exp(a_tot: &ExactNum, b: &ExactNum, wi: i64) -> i64 {
    let ed_r = a_tot
        .exponent()
        .unwrap_or(1)
        .saturating_add(DEBYE_ROUND_BITS + 1 - wi);
    let ed_b = if b.is_zero() { i64::MIN / 4 } else { b.exponent().unwrap_or(0) };
    ed_r.max(ed_b).saturating_add(1)
}

/// Correct bits of a component `c` of `M` (`|M|` exponent `em`) with relative error of `M` below `2^ed`: the error of
/// `c` is below `2^(em + ed)`, so `e(c) − 1 − (em + ed) − 2` bits (2 for margin). A zero, NaN or infinite `c` has none
/// (`−1`: the Ziv loop never accepts it and widens by its full step).
fn debye_component_good(c: &ExactNum, em: i64, ed: i64) -> i64 {
    match c.exponent() {
        Some(ec) if !c.is_zero() => ec - em - ed - 3,
        _ => -1,
    }
}

/// Kelvin functions from the Debye expansion for real `|ν| ≥ 2^16` (negative `ν` only if an integer), `x > 0`.
/// `M = exp(L − n₂ ln 2)` is rounded by Ziv and scaled by `2^{n₂}`, `n₂ = ⌊Re L / ln 2⌋` (so values past the exponent
/// range overflow or underflow by `rm`). `None` when the gate fails, or when the bound cannot certify `p` (no `n ≤ 24`
/// reaches it, or the Ziv loop gives up, e.g. near a zero of the component): the other paths decide.
pub(super) fn kelvin_debye(
    x: &ExactNum,
    nu: &ExactNum,
    which: KelvinWhich,
    p: usize,
    rm: RoundingMode,
    cc: &mut Consts,
) -> Option<ExactNum> {
    if !finite(x)
        || !x.is_positive()
        || !finite(nu)
        || !nu.exponent().is_some_and(|e| e >= DEBYE_MIN_NU_EXP)
    {
        return None;
    }
    if nu.is_negative() && !nu.is_int() {
        return None;
    }
    let kind = match which {
        KelvinWhich::Ber | KelvinWhich::Bei => DebyeKind::I,
        KelvinWhich::Ker | KelvinWhich::Kei => DebyeKind::K,
    };
    let down = RoundingMode::Down;
    let up = RoundingMode::Up;
    let nu_lo = nu.abs_ref().round(64, down);
    let r_lo = ExactNum::div_ref(x, &nu.abs_ref().round(64, up), 64, down);
    let r_hi = ExactNum::div_ref(x, &nu_lo, 64, up);
    let u_hi = ExactNum::mul_ref(&r_hi, &r_hi, 64, up);
    let mut polys = DebyePolys::new();
    // Certify first: a width that no n ≤ 24 reaches is left to the other paths.
    let wp0 = super::work_p(p);
    debye_choose_n(&mut polys, wp0 as i64 + 8, kind, &nu_lo, &r_lo, &u_hi, cc)?;
    // n₂ from a 192-bit pass (plus the exponent bits of L).
    let w0 = word_p(192 + 64);
    let (n0, _) = debye_choose_n(&mut polys, 64, kind, &nu_lo, &r_lo, &u_hi, cc)?;
    let ev0 = debye_log_value(
        &polys,
        x,
        nu,
        kind,
        n0,
        w0 + x.exponent().unwrap_or(0).max(0) as usize,
        cc,
    )?;
    let ln2 = cc.ln_2(w0, RoundingMode::None);
    let n2 = ExactNum::div_ref(ev0.l.re(), &ln2, w0, RoundingMode::None)
        .to_i64(down)
        .ok()?;
    let m = ziv_round(p, rm, |wp| {
        let target = i64::try_from(wp).ok()?.saturating_add(8);
        let (n, b) = debye_choose_n(&mut polys, target, kind, &nu_lo, &r_lo, &u_hi, cc)?;
        let ea = ev0.a.exponent().unwrap_or(1).max(1);
        let w = word_p(wp.checked_add(usize::try_from(ea).ok()?)?.checked_add(64)?);
        let wi = i64::try_from(w).ok()?;
        let ev = debye_log_value(&polys, x, nu, kind, n, w, cc)?;
        let none = RoundingMode::None;
        let ln2w = cc.ln_2(w, none);
        let shift = ExactNum::mul_ref(&ln2w, &ExactNum::from_i64(n2, 64), w, none);
        // L − n₂ ln 2 (the imaginary part is unchanged: subtracting zero is exact).
        let lm = ExactComplex::sub_ref(&ev.l, &ExactComplex::new(shift, ExactNum::new(w)), w, none);
        let mv = lm.exp(w, none, cc);
        // Relative error of M: B (truncation) + δ_r (rounding, |n₂ ln 2| included in A by the bound below).
        let a_tot = ev.a.add(&ExactNum::from_i64(n2, 64).abs(), 64, up);
        let ed = debye_rel_err_exp(&a_tot, &b, wi);
        let em = mv.abs(64, up).exponent()?;
        let (re, im) = mv.into_parts();
        let c = match which {
            KelvinWhich::Ber | KelvinWhich::Ker => re,
            KelvinWhich::Bei | KelvinWhich::Kei => im,
        };
        let good = debye_component_good(&c, em, ed);
        Some((c, good))
    });
    if !finite(&m) {
        return None;
    }
    let mut v = m.ldexp(n2, p, rm);
    v.set_inexact(true);
    Some(v)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::test_must::Must;
    use crate::Consts;

    fn n(v: u64) -> ExactNum {
        ExactNum::from_word(v, 64)
    }
    fn pow2(e: i64) -> ExactNum {
        n(1).ldexp(e, 64, RoundingMode::None)
    }
    fn frac(a: i64, b: u64) -> ExactNum {
        ExactNum::from_i64(a, 128).div(&n(b), 128, RoundingMode::ToEven)
    }
    fn same(a: &ExactNum, b: &ExactNum) -> bool {
        a.compare(b) == Some(0)
    }
    /// `|a − b| < 2^-120`.
    fn close(a: &ExactNum, b: &ExactNum) -> bool {
        let d = ExactNum::sub_ref(a, b, 256, RoundingMode::None);
        d.is_zero() || d.exponent().is_some_and(|e| e < -120)
    }

    /// `a + c·b` is as long as the longer operand (cargo-mutants `kelvin_debye.rs:71:16`, `<` -> `==` and `>`): a `b` longer
    /// than `a` extends it with `c·b` (the `==` mutant drops the high terms, as `q_ns` starts from a one-term `g`); an `a`
    /// longer than `b` keeps its high terms (the `>` mutant truncates it); equal lengths add term by term. The `<=` mutant
    /// resizes to the length it already has when they are equal, so it cannot show.
    #[test]
    fn padd_scaled_keeps_the_longer_operand() -> Result<(), String> {
        let v = |xs: &[u64]| xs.iter().map(|&x| n(x)).collect::<Vec<_>>();
        let check = |got: Poly, want: &[u64]| -> Result<(), String> {
            let ok = got.len() == want.len() && got.iter().zip(want).all(|(g, &w)| same(g, &n(w)));
            if ok {
                Ok(())
            } else {
                Err(format!("got {} terms, want {want:?}", got.len()))
            }
        };
        let three = n(3);
        check(
            padd_scaled(v(&[1, 2]), &v(&[1, 1, 1, 1]), &three),
            &[4, 5, 3, 3],
        )?;
        check(
            padd_scaled(v(&[1, 2, 3, 4]), &v(&[1, 1]), &three),
            &[4, 5, 3, 4],
        )?;
        check(padd_scaled(v(&[1, 2]), &v(&[1, 1]), &three), &[4, 5])?;
        check(padd_scaled(v(&[0]), &v(&[0, 0, 7]), &three), &[0, 0, 21])
    }

    /// `pdiv_w` refuses a numerator whose `q^0` or `q^1` coefficient is nonzero, even when the quotient recurrence and the two
    /// tail checks pass (cargo-mutants `kelvin_debye.rs:127:31`, `&&` -> `||`: with exactly one of `a_0`, `a_1` nonzero the
    /// mutant divides anyway). `a = (q² − q⁴)·1` is `[0, 0, 1, 0, −1]` (`deg = 4`, quotient `[1]`); the rows set `a_0`, or `a_1`,
    /// to 1, which the recurrence `Q_k = a_{k+2} + Q_{k−2}` never reads. The library never reaches a row like this
    /// (every `F̃_s` and `G̃_{n,s}` carries the factor `q²`, `debye_next_f` and the product of two of them), so this pins the
    /// private helper.
    #[test]
    fn pdiv_w_refuses_a_low_coefficient_alone() -> Result<(), String> {
        let v = |xs: &[i8]| {
            xs.iter()
                .map(|&x| ExactNum::from_i8(x, 64))
                .collect::<Vec<_>>()
        };
        let q = pdiv_w(&v(&[0, 0, 1, 0, -1])).must("quotient")?;
        if q.len() != 1 || !same(&q[0], &n(1)) {
            return Err(format!("(q^2 - q^4)/(q^2 - q^4) gave {} terms", q.len()));
        }
        for (name, row) in [
            ("a_0 only", [1, 0, 1, 0, -1]),
            ("a_1 only", [0, 1, 1, 0, -1]),
            ("a_0 and a_1", [1, 1, 1, 0, -1]),
        ] {
            if pdiv_w(&v(&row)).is_some() {
                return Err(format!("{name}: divided, want None"));
            }
        }
        Ok(())
    }

    /// `q_ns(n, s)` is `G̃_{n,s}/(q²(1−q²))`, `G̃_{n,s} = Σ_{k=s}^{n−1} F̃_k F̃_{s+n−k−1}` (Dunster (5.23); `f[0]` is `F̃_1`)
    /// (cargo-mutants `kelvin_debye.rs:179:39` `n - k` -> `n / k` and `179:43` `k - 1` -> `k / 1`, the index of the second factor).
    /// `(n, s) = (2, 1)` is `F̃_1²/(q²(1−q²)) = q²(1−q²)(5q²−1)²/64 = (q² − 11q⁴ + 35q⁶ − 25q⁸)/64`, written out; the other
    /// pairs are checked as `(q² − q⁴)·q_ns = G̃_{n,s}`, with `G̃` summed over `i + j = n + s − 1` (`i` from `s` to `n − 1`).
    #[test]
    fn q_ns_pairs_f_k_with_f_n_plus_s_minus_k_minus_1() -> Result<(), String> {
        let mut ps = DebyePolys::new();
        ps.grow(7).must("grow")?;
        let q21 = ps.q_ns(2, 1).must("q_ns(2, 1)")?;
        let want = [0, 0, 1, 0, -11, 0, 35, 0, -25];
        if q21.len() != want.len() || !q21.iter().zip(want).all(|(c, w)| same(c, &frac(w, 64))) {
            return Err(format!(
                "q_ns(2, 1) has {} terms, want {want:?}/64",
                q21.len()
            ));
        }
        let w = [n(0), n(0), n(1), n(0), ExactNum::from_i8(-1, 64)];
        let trim = |mut v: Poly| {
            while v.last().is_some_and(ExactNum::is_zero) {
                v.pop();
            }
            v
        };
        for (nn, s) in [(3, 1), (3, 2), (4, 1), (4, 2), (5, 3), (6, 2), (7, 4)] {
            let mut g: Poly = Vec::from([ex_zero()]);
            for i in s..nn {
                let j = s + nn - 1 - i;
                let (a, b) = (&ps.f[i - 1], &ps.f[j - 1]);
                g = padd_scaled(g, &pmul(a, b), &n(1));
            }
            let got = trim(pmul(&ps.q_ns(nn, s).must("q_ns")?, &w));
            let want = trim(g);
            if got.len() != want.len() || !got.iter().zip(&want).all(|(a, b)| same(a, b)) {
                return Err(format!(
                    "q_ns({nn}, {s}): (q^2 - q^4) q_ns != G ({} against {} terms)",
                    got.len(),
                    want.len()
                ));
            }
        }
        Ok(())
    }

    /// With `r_lo = 0` every power `r_lo^{k+1}` is `0`, so the K bound is the whole integral's: `tot/2` with
    /// `tot = 1 + 2/(k+1)` (the `ldexp(-1)` that every other branch applies, `½ ∫`). cargo-mutants `kelvin_debye.rs:211:34`
    /// (`ldexp(-1)` -> `ldexp(1)`) returns `2·tot`, still an upper bound but four times too loose. `pw` is `0` for `r_lo = 0`
    /// (and when the power underflows); `kelvin_debye` gates only on `x > 0` and `|ν| ≥ 2^16`, so a tiny `x/ν` reaches it.
    #[test]
    fn debye_j_bound_k_with_a_zero_power_is_half_the_whole_integral() {
        let zero = ExactNum::new(64);
        for (k, want) in [(0, frac(3, 2)), (1, n(1)), (3, frac(3, 4)), (7, frac(5, 8))] {
            let got = debye_j_bound(k, DebyeKind::K, &zero, &pow2(2));
            assert!(same(&got, &want), "k = {k}");
        }
    }

    /// `debye_e_size` is `Σ_k |c_k|/(k+1)` (64 bits, up), the bound on `|Ẽ_s(q)|` and `|k_s|` (cargo-mutants
    /// `kelvin_debye.rs:329:40`, `k + 1` -> `k - 1`: at `k = 0` the divisor wraps to `u64::MAX` in the release profile the
    /// mutants run in (a panic with overflow checks on), at `k = 1` it is zero). `[1, 2, 3]` gives `1/1 + 2/2 + 3/3 = 3` and
    /// `[-3, 0, 6]` gives `3/1 + 0 + 6/3 = 5`, both exact.
    #[test]
    fn debye_e_size_divides_by_k_plus_one() {
        let v = |xs: &[i8]| {
            xs.iter()
                .map(|&x| ExactNum::from_i8(x, 64))
                .collect::<Vec<_>>()
        };
        assert!(same(&debye_e_size(&v(&[1, 2, 3])), &n(3)));
        assert!(same(&debye_e_size(&v(&[-3, 0, 6])), &n(5)));
    }

    /// The gate of `kelvin_debye` refuses `x` that is zero, negative, NaN or infinite, and `|ν|` that is NaN, infinite or below
    /// `2^16` (cargo-mutants `kelvin_debye.rs:481:9` and `482:9`, `||` -> `&&` after `!finite(x)` and after `!x.is_positive()`: a
    /// negative `x` then goes on and returns a finite value, e.g. `ber_{2^20}(-1)` with exponent `-20507331`). Each row must
    /// be `None` for all four functions.
    #[test]
    fn kelvin_debye_gate_refuses_bad_x_and_nu() -> Result<(), String> {
        let mut cc = Consts::new().must("consts")?;
        let nu = n(1 << 20);
        let bad_x = [
            ("0", ExactNum::new(64)),
            ("-1", -n(1)),
            ("-2^20", -n(1 << 20)),
            ("-2^30", -n(1 << 30)),
            ("NaN", ExactNum::nan(None)),
            ("+inf", crate::ext::INF_POS),
            ("-inf", crate::ext::INF_NEG),
        ];
        let which = [
            (KelvinWhich::Ber, "ber"),
            (KelvinWhich::Bei, "bei"),
            (KelvinWhich::Ker, "ker"),
            (KelvinWhich::Kei, "kei"),
        ];
        for (w, name) in which {
            for (lab, x) in &bad_x {
                if kelvin_debye(x, &nu, w, 64, RoundingMode::ToEven, &mut cc).is_some() {
                    return Err(format!("{name} x = {lab}: answered, want None"));
                }
            }
            let x = n(1 << 20);
            let bad_nu = [
                ("NaN", ExactNum::nan(None)),
                ("+inf", crate::ext::INF_POS),
                ("-inf", crate::ext::INF_NEG),
                ("2^16 - 1", n((1 << 16) - 1)),
            ];
            for (lab, bn) in &bad_nu {
                if kelvin_debye(&x, bn, w, 64, RoundingMode::ToEven, &mut cc).is_some() {
                    return Err(format!("{name} nu = {lab}: answered, want None"));
                }
            }
        }
        Ok(())
    }

    /// `kelvin_debye` at `x < 1` (exponent of `x` at most 0): the first-pass width `w0 + max(exponent, 0)` stays `w0` (cargo-mutants
    /// `kelvin_debye.rs:513:12`, `+` -> `*`, gives width `0` at those `x` and the call returns `None`). `ber_{131073}(1/2)` and
    /// `ber_{131073}(1/4)` at 64 bits, ToEven: the sign, the exponent and the word equal Arb `Re J_ν(x e^{3πi/4})` (python-flint 0.9, 800
    /// bits, both ends of the ball round alike).
    #[test]
    fn kelvin_debye_answers_for_x_below_one() -> Result<(), String> {
        let mut cc = Consts::new().must("consts")?;
        let nu = n(131_073);
        for (den, exp, word) in [
            (2u64, -2_301_300i64, 0xc1d4_34ac_e65c_b632u64),
            (4, -2_432_373, 0xc1d4_3021_f1e6_aba2),
        ] {
            let x = n(1).div(&n(den), 64, RoundingMode::ToEven);
            let v = kelvin_debye(&x, &nu, KelvinWhich::Ber, 64, RoundingMode::ToEven, &mut cc)
                .must(&format!("ber x = 1/{den}"))?;
            let rp = v.as_raw_parts();
            if !(rp.negative && rp.exponent == exp && rp.words == [word]) {
                return Err(format!(
                    "ber x = 1/{den}: neg {} exp {} words {:x?}, want neg exp {exp} word {word:x}",
                    rp.negative, rp.exponent, rp.words
                ));
            }
        }
        Ok(())
    }

    /// `P_1 = (5q² − 1)/8`; `k_1 = −1/12`, `k_2 = 0`, `k_3 = 1/360`, `k_5 = −1/1260` (Dunster (5.11)); exact division.
    #[test]
    fn debye_coefficients() -> Result<(), String> {
        let mut ps = DebyePolys::new();
        assert!(ps.grow(DEBYE_MAX_N).is_some());
        let p1 = ps.p_s(1).must("value")?;
        assert_eq!(p1.len(), 3);
        assert!(same(&p1[0], &frac(-1, 8)) && p1[1].is_zero() && same(&p1[2], &frac(5, 8)));
        assert!(close(&debye_k_s(p1, 128), &frac(-1, 12)));
        assert!(debye_k_s(ps.p_s(2).must("value")?, 128).is_zero());
        assert!(close(
            &debye_k_s(ps.p_s(3).must("value")?, 128),
            &frac(1, 360)
        ));
        assert!(close(
            &debye_k_s(ps.p_s(5).must("value")?, 128),
            &frac(-1, 1260)
        ));
        assert!(ps.p_s(0).is_none() && ps.p_s(DEBYE_MAX_N + 1).is_none());
        assert!(ps.f.iter().flatten().all(|c| !c.inexact()));
        let w = [n(0), n(0), n(1), n(0), ExactNum::from_i8(-1, 64)];
        assert_eq!(pdiv_w(&w).map(|q| q.len()), Some(1));
        assert!(pdiv_w(&[n(1)]).is_none());
        assert!(pdiv_w(&[n(0), n(0), n(0), n(0), n(0), n(1)]).is_none());
        assert!(pdiv_w(&[n(0)]).is_some());
        Ok(())
    }

    /// `J_k` bounds at both ends of each `min`.
    #[test]
    fn debye_j_bounds() {
        assert!(same(
            &debye_j_bound(0, DebyeKind::I, &pow2(-1), &pow2(-2)),
            &pow2(-3)
        ));
        assert!(same(
            &debye_j_bound(0, DebyeKind::I, &pow2(2), &pow2(4)),
            &frac(3, 2)
        ));
        assert!(same(
            &debye_j_bound(0, DebyeKind::K, &pow2(2), &pow2(4)),
            &pow2(-2)
        ));
        assert!(same(
            &debye_j_bound(0, DebyeKind::K, &pow2(-2), &pow2(-4)),
            &frac(3, 2)
        ));
        assert!(same(
            &debye_j_bound(1, DebyeKind::K, &pow2(2), &pow2(4)),
            &pow2(-5)
        ));
        assert!(same(
            &debye_j_bound(1, DebyeKind::K, &n(1), &n(1)),
            &frac(1, 2)
        ));
    }

    /// `e(c) − em − ed − 3` correct bits for a nonzero finite component, either sign, from `1` down to `2^-1000` and at
    /// exponents `±2^32`; a zero (either sign), NaN or infinite component has `−1` (cargo-mutants `kelvin_debye.rs:548:25`,
    /// match guard `!c.is_zero()` -> `true`: a zero, whose exponent field is a value, would get `97` bits at `em = 0`,
    /// `ed = −100`; `549:18`, `-1` -> `1`).
    #[test]
    fn debye_component_good_margin() {
        assert_eq!(debye_component_good(&pow2(-1), 0, -70), 67);
        assert_eq!(debye_component_good(&pow2(-11), 1, -100), 86);
        for sign in [false, true] {
            let sg = |v: ExactNum| if sign { v.neg_ref() } else { v };
            assert_eq!(
                debye_component_good(&sg(pow2(0)), 1, -70),
                67,
                "sign {sign}"
            );
            assert_eq!(
                debye_component_good(&sg(pow2(-1000)), 1, -2000),
                997,
                "sign {sign}"
            );
            assert_eq!(
                debye_component_good(&sg(pow2(1 << 32)), (1 << 32) + 1, -(1 << 32)),
                (1 << 32) - 3,
                "sign {sign}"
            );
            assert_eq!(
                debye_component_good(&sg(pow2(-(1 << 32))), 1, -(1 << 33)),
                (1 << 32) - 3,
                "sign {sign}"
            );
            assert_eq!(
                debye_component_good(&sg(ExactNum::new(64)), 0, -100),
                -1,
                "zero, sign {sign}"
            );
            assert_eq!(
                debye_component_good(&sg(ExactNum::new(640)), -200, -200),
                -1,
                "zero, sign {sign}"
            );
        }
        for c in [ExactNum::nan(None), crate::ext::INF_POS, crate::ext::INF_NEG] {
            assert_eq!(debye_component_good(&c, 0, -100), -1);
        }
    }

    /// `ed = max(e(A_tot) + DEBYE_ROUND_BITS + 1 − wi, e(b)) + 1`, with `b = 0` never winning (cargo-mutants
    /// `kelvin_debye.rs:538:46`, `DEBYE_ROUND_BITS + 1` -> `− 1` and `* 1`, `−43` and `−42` for `−41` at `A_tot = 1`,
    /// `wi = 64`; `539:46`, `i64::MIN / 4` -> `%`, a zero `b` then counts as exponent `0` and gives `1`). Both signs of
    /// `A_tot`, `wi` from `0` to `2^32`, `b` zero, below and above the rounding part.
    #[test]
    fn debye_rel_err_exp_rounding_against_truncation() {
        let zero = ExactNum::new(64);
        for sign in [false, true] {
            let sg = |v: ExactNum| if sign { v.neg_ref() } else { v };
            let one = sg(pow2(0));
            assert_eq!(debye_rel_err_exp(&one, &zero, 64), -41, "sign {sign}");
            assert_eq!(
                debye_rel_err_exp(&one, &zero.neg_ref(), 64),
                -41,
                "sign {sign}"
            );
            assert_eq!(debye_rel_err_exp(&one, &zero, 0), 23, "sign {sign}");
            assert_eq!(debye_rel_err_exp(&one, &pow2(-10), 64), -8, "sign {sign}");
            assert_eq!(debye_rel_err_exp(&one, &pow2(-100), 64), -41, "sign {sign}");
            assert_eq!(
                debye_rel_err_exp(&sg(pow2(40)), &zero, 1 << 32),
                63 - (1 << 32),
                "sign {sign}"
            );
            assert_eq!(
                debye_rel_err_exp(&one, &pow2(-(1 << 32)), 1 << 32),
                23 - (1 << 32),
                "sign {sign}"
            );
        }
        assert_eq!(debye_rel_err_exp(&ExactNum::nan(None), &zero, 64), -41);
    }

    /// Past `x = 2^63` the scale `n₂ = ⌊Re L / ln 2⌋` leaves `i64` and the path declines; at `x ≥ 2^256` the first pass runs
    /// at `w0 + e(x)` bits, above `w0 = 256` (cargo-mutants `kelvin_debye.rs:513:12`, `+` -> `-`: `256 − e(x)` underflows
    /// `usize` at `e(x) = 257`, a panic with overflow checks on). Every kind, `x = 2^255, 2^256, 2^300`, `ν = 2^16`.
    #[test]
    fn debye_declines_when_the_scale_leaves_i64() -> Result<(), String> {
        for (w, name) in [
            (KelvinWhich::Ber, "ber"),
            (KelvinWhich::Bei, "bei"),
            (KelvinWhich::Ker, "ker"),
            (KelvinWhich::Kei, "kei"),
        ] {
            for e in [255, 256, 300] {
                if kel(w, &pow2(16), &pow2(e), 64, RoundingMode::ToEven)?.is_some() {
                    return Err(format!("{name} x = 2^{e}: answered, want None"));
                }
            }
        }
        Ok(())
    }

    /// First and last terms: `n = 1` when one term meets the target; `n = 24` at its own bound, none one bit past it.
    #[test]
    fn debye_choose_n_ends() -> Result<(), String> {
        let mut cc = Consts::new().must("value")?;
        let mut ps = DebyePolys::new();
        let nu = pow2(40);
        let (r, u) = (pow2(22), pow2(44));
        let (n1, _) =
            debye_choose_n(&mut ps, 8, DebyeKind::I, &nu, &r, &u, &mut cc).must("value")?;
        assert_eq!(n1, 1);
        let nu = pow2(16);
        let (r, u) = (pow2(-1), pow2(-2));
        let b23 = debye_bound(&mut ps, 23, DebyeKind::K, &nu, &r, &u, &mut cc).must("value")?;
        let b24 = debye_bound(&mut ps, 24, DebyeKind::K, &nu, &r, &u, &mut cc).must("value")?;
        let (e23, e24) = (b23.exponent().must("value")?, b24.exponent().must("value")?);
        assert!(e24 < e23);
        assert_eq!(
            debye_choose_n(&mut ps, -e24, DebyeKind::K, &nu, &r, &u, &mut cc).map(|v| v.0),
            Some(24)
        );
        assert!(debye_choose_n(&mut ps, 1 - e24, DebyeKind::K, &nu, &r, &u, &mut cc).is_none());
        Ok(())
    }

    fn kel(
        which: KelvinWhich,
        nu: &ExactNum,
        x: &ExactNum,
        p: usize,
        rm: RoundingMode,
    ) -> Result<Option<ExactNum>, String> {
        let mut cc = Consts::new().must("Consts")?;
        Ok(kelvin_debye(x, nu, which, p, rm, &mut cc))
    }

    /// The `|ν| ≥ 2^16` gate on either side, negative integers by reflection, negative non-integers declined.
    #[test]
    fn debye_gate_and_reflection() -> Result<(), String> {
        let x = pow2(18);
        let te = RoundingMode::ToEven;
        assert!(kel(KelvinWhich::Ber, &pow2(16), &x, 64, te)?.is_some());
        assert!(kel(KelvinWhich::Ker, &pow2(16), &x, 64, te)?.is_some());
        let below = pow2(16).sub(&n(1), 64, RoundingMode::None);
        assert!(kel(KelvinWhich::Ber, &below, &x, 64, te)?.is_none());
        assert!(kel(KelvinWhich::Ker, &below, &x, 64, te)?.is_none());
        // m odd: ber/bei_{−m} = −ber/bei_m (J_{−m} = (−1)^m J_m); ker/kei_{−m} + i… = e^{imπ/2} K_m = −(e^{−imπ/2} K_m).
        let m = pow2(20).add(&n(1), 64, RoundingMode::None);
        for w in [KelvinWhich::Ber, KelvinWhich::Bei, KelvinWhich::Ker, KelvinWhich::Kei] {
            let pos = kel(w, &m, &pow2(19), 64, te)?.must("value")?;
            let neg = kel(w, &m.neg_ref(), &pow2(19), 64, te)?.must("value")?;
            assert!(same(&pos, &neg.neg_ref()));
        }
        let half = m.add(&pow2(-1), 64, RoundingMode::None).neg_ref();
        assert!(kel(KelvinWhich::Ber, &half, &pow2(19), 64, te)?.is_none());
        assert!(kel(KelvinWhich::Ker, &half, &pow2(19), 64, te)?.is_none());
        assert!(kel(KelvinWhich::Ber, &pow2(20), &ExactNum::new(64), 64, te)?.is_none());
        Ok(())
    }

    /// Past the exponent range the scaled value overflows or underflows by `rm`: `ber_{2^40}(2^62)` is a negative
    /// overflow and `ker_{2^40}(2^62)` a positive underflow (Arb + Debye, `kelvin_overflow_sign_rows.tsv`).
    #[test]
    fn debye_exponent_range_scaling() -> Result<(), String> {
        let (nu, x) = (pow2(40), pow2(62));
        let v = kel(KelvinWhich::Ber, &nu, &x, 64, RoundingMode::ToEven)?.must("value")?;
        assert!(v.is_inf_neg());
        let v = kel(KelvinWhich::Ber, &nu, &x, 64, RoundingMode::ToZero)?.must("value")?;
        assert!(finite(&v) && v.is_negative());
        let v = kel(KelvinWhich::Ker, &nu, &x, 64, RoundingMode::ToEven)?.must("value")?;
        assert!(v.is_zero());
        let v = kel(KelvinWhich::Ker, &nu, &x, 64, RoundingMode::Up)?.must("value")?;
        assert!(v.is_positive() && !v.is_zero());
        Ok(())
    }

    /// `±M·2^E` at 64 bits.
    fn val(neg: bool, m: u64, e: i64) -> ExactNum {
        let v = ExactNum::from_word(m, 64).ldexp(e, 64, RoundingMode::None);
        if neg {
            v.neg_ref()
        } else {
            v
        }
    }

    /// I and K paths against two sources (Arb, raised to 40000 bits, and the classic Debye series DLMF 10.19.3 /
    /// 10.41.4; `oracle/kelvin_debye_unit_oracle.py`), `ν = 2^16` (the gate), `x = 2^18`, `p = 64`, ToEven.
    #[test]
    fn debye_values_i_and_k() -> Result<(), String> {
        let (nu, x, te) = (pow2(16), pow2(18), RoundingMode::ToEven);
        let rows = [
            (KelvinWhich::Ber, val(true, 0x1501cbeaf9704ddb, 258953)),
            (KelvinWhich::Bei, val(true, 0x55e1b47ba7ea8fd, 258953)),
            (KelvinWhich::Ker, val(true, 0xca8ebe23b39384cd, -259097)),
            (KelvinWhich::Kei, val(false, 0x4fa0482912b3b6f3, -259095)),
        ];
        for (w, want) in rows {
            let got = kel(w, &nu, &x, 64, te)?.must("value")?;
            assert!(same(&got, &want));
            assert!(got.inexact());
        }
        Ok(())
    }

    /// `x₀`, within `2^-640` relative of a zero of `ber_{2^20}` near `2^19` (`oracle/debye_ber_zero.py`): there
    /// `|ber|/|ber + i bei| ≈ 2^-623`, beyond what `n ≤ 24` terms certify at `p = 64`, so the path declines; `bei`
    /// (no cancellation) is served.
    #[test]
    fn debye_near_zero_declines() -> Result<(), String> {
        let hex = "80002c64c14bdf0b265bf208f0c6d17064c23af1c1abe6ada09bf0b3a015f57d5a9395bca359f6785791a4088933e1d6fe37030ca4bfd1ebf8c0cf636442db4e422d77e0d1519a3a74f590ca3a326997";
        let mut x = ExactNum::new(704);
        for chunk in hex.as_bytes().chunks(16) {
            let word = u64::from_str_radix(core::str::from_utf8(chunk).must("value")?, 16)
                .must("value")?;
            let sh = 4 * chunk.len() as i64;
            x = x.ldexp(sh, 704, RoundingMode::None).add(
                &ExactNum::from_word(word, 64),
                704,
                RoundingMode::None,
            );
        }
        let x = x.ldexp(-620, 704, RoundingMode::None);
        let nu = pow2(20);
        assert!(kel(KelvinWhich::Ber, &nu, &x, 64, RoundingMode::ToEven)?.is_none());
        assert!(kel(KelvinWhich::Bei, &nu, &x, 64, RoundingMode::ToEven)?.is_some());
        Ok(())
    }

    /// No `n ≤ 24` reaches `p = 2000` at `ν = 2^16`: declined, never a guess.
    #[test]
    fn debye_declines_past_its_reach() -> Result<(), String> {
        assert!(kel(
            KelvinWhich::Ber,
            &pow2(16),
            &pow2(18),
            2000,
            RoundingMode::ToEven
        )?
        .is_none());
        Ok(())
    }
}
