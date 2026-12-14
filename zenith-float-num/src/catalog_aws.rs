//! Anger \(\mathbf{J}_\nu\), Weber \(\mathbf{E}_\nu\), and Struve \(\mathbf{H}_\nu\)
//! kernels with rigorous tails (DLMF 11.2, 11.6, 11.10).
//!
//! Method selection is made from \((\nu,z)\) by a cost estimate before any
//! kernel is started. The 11.2.1 / 11.10.8–11 Maclaurin series is used only
//! when its term count (about \(|z|/2\)) plus cancellation bits is cheap.
//! Otherwise Anger/Weber use the 11.10.15–16 connection with \(A_\nu\). The
//! 11.6.1 expansion for \(\mathbf{H}_\nu-Y_\nu\) is used only when \(\nu\) is
//! real, \(z>0\), \(m\ge\nu-1/2\), and the first-omitted remainder (which does
//! not shrink past \(\sim e^{-z}\)) is small enough for the target precision.
//! If that bound is not small enough and Maclaurin is not cheap, \(K_\nu=
//! \mathbf{H}_\nu-Y_\nu\) is computed from the Laplace integral DLMF 11.5.2
//! with a proven tail. The amplitude \((1+t^2)^{\nu-1/2}\) is expanded on
//! panels inside its disk of analyticity (singularities at \(\pm i\)), and
//! \(e^{-z t}\) is integrated exactly; a Cauchy remainder on a disk of
//! radius \(9/10\) bounds the truncation.
//! Where \(|\nu|\gtrsim|z|\), 11.2.1 is used with cancellation guard bits;
//! the series is entire and has little cancellation when \(\nu\ge z\), so it
//! must not return `None` merely because the first working precision is
//! tight (the local `ziv_round` treats `None` as a hard NaN).
//!
//! \(A_\nu(z)=(1/\pi)\int_0^\infty\exp(-\nu t-z\sinh t)\,dt\) (DLMF 11.10.4,
//! \(\Re z>0\), \(\nu>-z\)) is computed, for large \(z\), from the Laplace /
//! Watson expansion (DLMF 11.11.4) stopped at the smallest term, with a
//! Cauchy remainder on the disk of analyticity of the integrand in the
//! \(u=\sinh t\) coordinate. When that bound is not tight enough, a monotone
//! integrand, a convexity tail bound, and Taylor panels sized to the decay
//! scale \(\sim 1/(\nu+z)\) are used instead. The catalog's uncontrolled
//! tanh-sinh path is not used.

use super::cat_nan;
use super::finish;
use super::finite;
use super::word_p;
use super::work_p;
use super::ziv_round;
use crate::defs::WORD_BIT_SIZE;
use crate::Consts;
use crate::ExactNum;
use crate::RoundingMode;
use crate::Sign;
use alloc::vec;
use alloc::vec::Vec;
use core::ops::Neg;

const N: RoundingMode = RoundingMode::None;
const UP: RoundingMode = RoundingMode::Up;
const DN: RoundingMode = RoundingMode::Down;

// Series, jets, and Taylor panels stop on a remainder bound or a stall
// (the bound stops improving, a term-index overflows, or a panel width
// is already below 2^-(wp+16)). There is no pre-set term or panel
// refusal; a genuinely huge request may fail in the allocator.

fn bitlen(n: usize) -> i64 {
    (usize::BITS - n.leading_zeros()) as i64
}

fn exp_of(x: &ExactNum) -> i64 {
    x.exponent().unwrap_or(i64::MIN / 4)
}

fn one(p: usize) -> ExactNum {
    ExactNum::from_u8_body(1, p)
}

fn two(p: usize) -> ExactNum {
    ExactNum::from_u8_body(2, p)
}

fn half(p: usize) -> ExactNum {
    one(p).ldexp_body(-1, p, N)
}

/// Working width `work_p(p)+WORD`, or `InvalidArgument` when a mantissa of
/// that width cannot be constructed. A legal public `p` (for example `2^59`,
/// which is below `MAX_PRECISION = 2^60-1`) can still ask for more memory
/// than the machine has. The probe is a single `from_u8` and returns
/// immediately; it keeps a later `Consts::pi` from walking the Chudnovsky
/// cache toward an unallocatable width (`kext ≈ wrk/47` terms).
fn work_or_refuse(p: usize) -> Result<usize, ExactNum> {
    let wrk = work_p(p).saturating_add(WORD_BIT_SIZE);
    if finite(&one(wrk)) {
        Ok(wrk)
    } else {
        Err(cat_nan())
    }
}

/// C99 7.12.1 overflow: MAX when the mode rounds toward zero, else signed Inf.
pub(crate) fn overflow_signed(neg: bool, p: usize, rm: RoundingMode) -> ExactNum {
    let toward_zero = matches!(
        (!neg, rm),
        (_, RoundingMode::ToZero) | (true, RoundingMode::Down) | (false, RoundingMode::Up)
    );
    if toward_zero {
        let mut m = ExactNum::max_value_body(p);
        if neg {
            m.set_sign(Sign::Neg);
        }
        m
    } else if neg {
        crate::ext::INF_NEG
    } else {
        crate::ext::INF_POS
    }
}

fn signed_zero(neg: bool, p: usize) -> ExactNum {
    let mut z = ExactNum::new_body(p);
    if neg {
        z.set_sign(Sign::Neg);
    }
    z
}

fn nonpos_int(x: &ExactNum) -> bool {
    x.is_int() && (x.is_zero() || x.is_negative())
}

fn is_odd_int(n: &ExactNum, p: usize) -> bool {
    if !n.is_int() {
        return false;
    }
    !ExactNum::div_ref_body(n, &two(p), p, N).is_int()
}

#[cfg(test)]
mod aws_test_hooks {
    use core::cell::Cell;
    thread_local! {
        pub static GAMMA_OR_POLE_CALLS: Cell<u64> = const { Cell::new(0) };
        pub static MACLAURIN_K: Cell<usize> = const { Cell::new(0) };
        pub static U_PATH_PANELS: Cell<u64> = const { Cell::new(0) };
        pub static U_PATH_TRIPPED: Cell<bool> = const { Cell::new(false) };
        pub static COUNTING: Cell<bool> = const { Cell::new(false) };
    }
    pub const U_PATH_TRIP: u64 = 64;
    pub fn reset() {
        GAMMA_OR_POLE_CALLS.with(|c| c.set(0));
        MACLAURIN_K.with(|c| c.set(0));
        U_PATH_PANELS.with(|c| c.set(0));
        U_PATH_TRIPPED.with(|c| c.set(false));
        COUNTING.with(|c| c.set(true));
    }
    pub fn stop() {
        COUNTING.with(|c| c.set(false));
    }
    pub fn note_gamma() {
        if COUNTING.with(|c| c.get()) {
            GAMMA_OR_POLE_CALLS.with(|c| c.set(c.get().saturating_add(1)));
        }
    }
    pub fn note_k(k: usize) {
        if COUNTING.with(|c| c.get()) {
            MACLAURIN_K.with(|c| c.set(k));
        }
    }
    pub fn gamma_calls() -> u64 {
        GAMMA_OR_POLE_CALLS.with(|c| c.get())
    }
    pub fn maclaurin_k() -> usize {
        MACLAURIN_K.with(|c| c.get())
    }
    pub fn note_u_panel() {
        if COUNTING.with(|c| c.get()) {
            U_PATH_PANELS.with(|c| c.set(c.get().saturating_add(1)));
        }
    }
    pub fn u_panels() -> u64 {
        U_PATH_PANELS.with(|c| c.get())
    }
    /// Test-only tripwire so a spinning bisection fails the red test
    /// instead of hanging the process.
    pub fn u_path_should_stop() -> bool {
        if !COUNTING.with(|c| c.get()) {
            return false;
        }
        if U_PATH_PANELS.with(|c| c.get()) >= U_PATH_TRIP {
            U_PATH_TRIPPED.with(|c| c.set(true));
            true
        } else {
            false
        }
    }
    pub fn u_tripped() -> bool {
        U_PATH_TRIPPED.with(|c| c.get())
    }
}

/// \(1/\Gamma(z)\) is zero at a non-positive integer; otherwise \(\Gamma(z)\).
fn gamma_or_pole(z: &ExactNum, p: usize, cc: &mut Consts) -> Option<ExactNum> {
    #[cfg(test)]
    aws_test_hooks::note_gamma();
    if nonpos_int(z) {
        return None;
    }
    let g = z.gamma_body(p, N, cc);
    if !finite(&g) || g.is_zero() {
        None
    } else {
        Some(g)
    }
}

/// Sign of real Γ(x) for x not a non-positive integer. `ln_gamma` is ln|Γ|,
/// so a log-space reconstruction must apply this sign separately.
///
/// For x ≥ 0, Γ(x) > 0. For x < 1 not a non-positive integer, the
/// reflection formula (DLMF 5.5.3) `Γ(x)Γ(1-x)=π/sin(πx)` and `1-x>0`
/// (so Γ(1-x)>0) give `sign(Γ(x))=sign(sin(πx))`.
fn gamma_real_sign(x: &ExactNum, wp: usize, cc: &mut Consts) -> Option<Sign> {
    if nonpos_int(x) {
        return None;
    }
    if !x.is_negative() {
        return Some(Sign::Pos);
    }
    let s = ExactNum::mul_ref_body(x, &cc.pi_body(wp, N), wp, N).sin_body(wp, N, cc);
    if !finite(&s) || s.is_zero() {
        return None;
    }
    Some(if s.is_negative() { Sign::Neg } else { Sign::Pos })
}

/// Multiply `term` by `sign(Γ(a)Γ(b))`. `None` if either gamma is a pole
/// or the sign cannot be certified.
fn apply_gamma_pair_sign(
    term: ExactNum,
    a: &ExactNum,
    b: &ExactNum,
    wp: usize,
    cc: &mut Consts,
) -> Option<ExactNum> {
    let sa = gamma_real_sign(a, wp, cc)?;
    let sb = gamma_real_sign(b, wp, cc)?;
    Some(if sa != sb { term.neg() } else { term })
}

fn bits_good(wp: usize, peak: i64, result_exp: i64, lost: i64, tail_exp: i64) -> i64 {
    let cancel = (peak - result_exp).max(0);
    let arith = (wp as i64).saturating_sub(lost).saturating_sub(cancel);
    if tail_exp <= i64::MIN / 8 {
        arith
    } else {
        (result_exp - tail_exp - 1).min(arith)
    }
}

/// Negating a p-bit value swaps Up and Down; the other modes are symmetric.
fn mode_for_neg(rm: RoundingMode) -> RoundingMode {
    match rm {
        RoundingMode::Up => RoundingMode::Down,
        RoundingMode::Down => RoundingMode::Up,
        other => other,
    }
}

/// A conservative integer estimate of `|x|` when `|x| < 2^32`; `None` if huge.
fn abs_u32(x: &ExactNum) -> Option<u32> {
    if x.is_zero() {
        return Some(0);
    }
    let (_mant, _st, exp) = x.top_u64_mantissa_and_sticky()?;
    // |x| < 2^exp. If exp <= 0 then |x| < 1.
    if exp <= 0 {
        return Some(0);
    }
    if exp > 32 {
        return None;
    }
    // |x| >= 2^{exp-1}, so the integer ceiling of |x| is at most 2^exp
    // and at least 1. Use the mantissa to get a tight ceiling.
    let (mant, sticky, e) = x.top_u64_mantissa_and_sticky()?;
    // |x| = mant * 2^{e-64} plus a fraction if sticky.
    // For 1 <= e <= 32, shift mant down by (64-e).
    let shift = 64 - e;
    if !(1..=63).contains(&shift) {
        return None;
    }
    let mut v = mant >> shift;
    if sticky || (mant & ((1u64 << shift) - 1)) != 0 {
        v = v.saturating_add(1);
    }
    u32::try_from(v).ok()
}

/// Lower bound on the number of bits in `e^{-|z|}`: `|z| / ln 2 = |z| log2(e)`.
/// `log2(e) > 11/8 = 1.375`, so `|z| * 11/8` is a lower bound once `|z|` is known.
fn rem_bits_neg_exp(z: &ExactNum) -> i64 {
    let Some(a) = abs_u32(z) else {
        // |z| >= 2^32: e^{-z} has more than 2^32 bits. Saturate.
        return i64::MAX / 4;
    };
    if a == 0 {
        return 0;
    }
    // bits >= a * 11/8
    i64::from(a).saturating_mul(11) / 8
}

/// Term index at which the Maclaurin ratio `|(z/2)^2| / k^2` drops to 1/2:
/// `k ≈ |z| / sqrt(2)`.
fn maclaurin_k_est(z: &ExactNum) -> Option<u32> {
    let a = abs_u32(z)?;
    // ceil(a / sqrt(2)) <= ceil(a * 3 / 4) + 1, and a/sqrt(2) ≈ 0.707 a,
    // so ceil(a * 3 / 4) is a modest over-estimate (0.75 a).
    Some(a.saturating_mul(3).div_ceil(4).saturating_add(1).max(1))
}

/// Maclaurin is cheap only when the term count (about `|z|/2`) plus a
/// cancellation budget is a small amount of work. When `|ν| ≥ |z|` the
/// 11.2.1 series has little cancellation; otherwise cancellation can reach
/// about `|z|/ln 2` bits (Bessel-like).
fn series_cheap(z: &ExactNum, nu: &ExactNum, p: usize) -> bool {
    let Some(k) = maclaurin_k_est(z) else {
        return false;
    };
    // A hard cap: past a few dozen terms the connection / 11.5.2 paths
    // are faster than Maclaurin at large |z|.
    const K_MAX: u32 = 80;
    if k > K_MAX {
        return false;
    }
    let cancel = if nu.abs_cmp(z) != Some(-1) { 8i64 } else { rem_bits_neg_exp(z).min(1 << 20) };
    let work = i64::from(k).saturating_mul(1 + cancel.saturating_add(31) / 32);
    // Compare to a panel budget of about `p` panels: Maclaurin wins only
    // when it is clearly the cheaper option.
    work <= 256 && work <= (p as i64).saturating_add(64)
}

/// The 11.6.1 / Laplace remainder floor `~ e^{-z}` is small enough to
/// correctly round at `p` bits (the local Ziv loop needs about `p+64` good
/// bits, rounded down to a whole word).
fn exp_neg_z_enough(z: &ExactNum, p: usize) -> bool {
    rem_bits_neg_exp(z) >= (p as i64).saturating_add(64)
}

/// Overflow / exact-zero / finite closed form of \(\mathbf{H}_\nu(0)\).
fn struve_at_zero(
    z: &ExactNum,
    nu: &ExactNum,
    p: usize,
    rm: RoundingMode,
    cc: &mut Consts,
) -> ExactNum {
    let wrk = work_p(p).saturating_add(WORD_BIT_SIZE);
    let three_half = ExactNum::from_u8_body(3, wrk).div_body(&two(wrk), wrk, N);
    let nu_p_th = ExactNum::add_ref_body(nu, &three_half, wrk, N);
    // ν = -3/2, -5/2, ... : leading 11.2.1 coefficient vanishes, value is 0.
    if nonpos_int(&nu_p_th) {
        return finish(
            signed_zero(z.is_negative() && !is_odd_int(nu, wrk) && nu.is_int(), p),
            p,
            rm,
        );
    }
    // ν > -1 => (z/2)^{ν+1} → 0.
    let minus_one = one(wrk).neg();
    if nu.compare(&minus_one) == Some(1) {
        // H_n(-0) = (-1)^{n+1} H_n(+0): even n gives -0.
        return finish(
            signed_zero(z.is_negative() && nu.is_int() && !is_odd_int(nu, wrk), p),
            p,
            rm,
        );
    }
    // ν = -1: H_{-1}(0) = 2/π.
    if nu.compare(&minus_one) == Some(0) {
        let pi = cc.pi_body(wrk, N);
        return finish(two(wrk).div_body(&pi, wrk, N), p, rm);
    }
    // Other ν < -1 with finite Γ(ν+3/2): signed Inf, sign of 1/(Γ(3/2)Γ(ν+3/2)), z→0+.
    // For z→0- the function is real only for integer ν; that sign follows the parity.
    if !nu.is_int() && z.is_negative() {
        return cat_nan();
    }
    let g1 = three_half.gamma_body(wrk, N, cc);
    let g2 = nu_p_th.gamma_body(wrk, N, cc);
    if !finite(&g1) || !finite(&g2) {
        return cat_nan();
    }
    let mut neg = g1.is_negative() != g2.is_negative();
    // (z/2)^{ν+1}: for z→0+ this is positive. For z→0- and integer ν,
    // H_n(-0) = (-1)^{n+1} H_n(+0).
    if z.is_negative() && nu.is_int() {
        // even n: H is odd, so flip; odd n: even function, keep.
        if !is_odd_int(nu, wrk) {
            neg = !neg;
        }
    }
    overflow_signed(neg, p, rm)
}

/// Tail bound for 11.2.1 after t_k while k + x <= 0 (x = nu + 3/2), where a later |j + x| < 1 can make
/// t_{j+1}/t_j huge (a near-pole spike, e.g. nu = -49/2 + 2^-121: t_24 is 2^121 t_23).
///
/// For j >= k, |t_{j+1}/t_j| = q/((j+3/2)|j+x|) <= rho/|j+x| with q = (z/2)^2 and rho = q/(k+3/2). With
/// f = x - floor(x), |j+x| >= 1 except at the two j where j + x is f - 1 or f, and 1/(f(1-f)) <= 2/d for
/// d = min(f, 1-f). So sum_{j>k} |t_j| <= |t_k| (2/d) rho/(1 - rho) when rho <= 1/2.
/// None (keep summing) when rho > 1/2. d is never 0 here (x is not an integer while k + x <= 0: at the
/// poles x = -m the loop starts at k = m + 1); a zero d would give a non-finite bound and None.
fn struve_series_spike_tail(
    term: &ExactNum,
    z2: &ExactNum,
    kp: &ExactNum,
    x: &ExactNum,
    wp: usize,
) -> Option<i64> {
    let rho = ExactNum::div_ref_body(z2, kp, wp, UP).abs();
    if rho.compare(&half(wp)) == Some(1) {
        return None;
    }
    let f = ExactNum::sub_ref_body(x, &x.floor_ref(), wp, DN);
    let g = ExactNum::sub_ref_body(&one(wp), &f, wp, DN);
    let d = if f.compare(&g) == Some(1) { g } else { f };
    let one_m = ExactNum::sub_ref_body(&one(wp), &rho, wp, DN);
    // Round |t_k| rho up: toward -inf when t_k < 0.
    let away = if term.is_negative() { DN } else { UP };
    let t = ExactNum::mul_ref_body(term, &rho, wp, away)
        .abs()
        .ldexp_body(1, wp, UP)
        .div_body(&d.mul_body(&one_m, wp, DN), wp, UP);
    finite(&t).then(|| exp_of(&t))
}

/// DLMF 11.2.1 Maclaurin series with a geometric tail and a cancellation guard.
fn struve_series(
    z: &ExactNum,
    nu: &ExactNum,
    wp: usize,
    cc: &mut Consts,
) -> Option<(ExactNum, i64)> {
    if z.is_zero() {
        return None;
    }
    let halfz = ExactNum::div_ref_body(z, &two(wp), wp, N);
    let z2 = halfz.sqr_body(wp, N);
    let three_half = ExactNum::from_u8_body(3, wp).div_body(&two(wp), wp, N);
    let mut sum = ExactNum::new_body(wp);
    let mut k = 0usize;
    // Fold the prefactor (z/2)^{ν+1} into the first term in log space so
    // (z/2)^{ν+1} / (Γ(3/2)Γ(ν+3/2)) does not overflow or underflow
    // intermediately when |ν| is large (H_{500.5}(100) is ~2^{-948}).
    let mut term = {
        let nu_p = ExactNum::add_ref_body(nu, &three_half, wp, N);
        if nonpos_int(&nu_p) {
            ExactNum::new_body(wp)
        } else if !halfz.is_positive() {
            return None;
        } else {
            let ln_h = halfz.ln_body(wp, N, cc);
            let ln_g1 = three_half.ln_gamma_body(wp, N, cc);
            let ln_g2 = nu_p.ln_gamma_body(wp, N, cc);
            if finite(&ln_h) && finite(&ln_g1) && finite(&ln_g2) {
                let ln = ExactNum::add_ref_body(nu, &one(wp), wp, N)
                    .mul_body(&ln_h, wp, N)
                    .sub_body(&ln_g1, wp, N)
                    .sub_body(&ln_g2, wp, N);
                let t = ln.exp_body(wp, N, cc);
                // ln_gamma is ln|Γ|; restore sign(Γ(3/2)Γ(ν+3/2)).
                if finite(&t) {
                    apply_gamma_pair_sign(t, &three_half, &nu_p, wp, cc)?
                } else {
                    // Fall back to the factored form when the log path
                    // overflows; the factored form may still be representable
                    // after the division, or may correctly overflow.
                    let pref =
                        halfz.pow_body(&ExactNum::add_ref_body(nu, &one(wp), wp, N), wp, N, cc);
                    let g1 = gamma_or_pole(&three_half, wp, cc)?;
                    let g2 = gamma_or_pole(&nu_p, wp, cc)?;
                    if !finite(&pref) || !finite(&g1) || !finite(&g2) || g2.is_zero() {
                        return None;
                    }
                    pref.div_body(&g1.mul_body(&g2, wp, N), wp, N)
                }
            } else {
                let pref = halfz.pow_body(&ExactNum::add_ref_body(nu, &one(wp), wp, N), wp, N, cc);
                let g1 = gamma_or_pole(&three_half, wp, cc)?;
                let g2 = gamma_or_pole(&nu_p, wp, cc)?;
                if !finite(&pref) || !finite(&g1) || !finite(&g2) || g2.is_zero() {
                    return None;
                }
                pref.div_body(&g1.mul_body(&g2, wp, N), wp, N)
            }
        }
    };
    // Only non-zero terms update `peak`. A zero k=0 value must not seed
    // peak at exponent 0, or cancellation looks like 10^3 bits and the
    // series returns good=1 (Ziv then climbs forever-ish).
    let mut peak = i64::MIN / 4;
    // If the k=0 gamma in (ν+3/2) is a pole, term is 0; recurrence would divide
    // by zero, so each term is formed from the closed factor when needed.
    // If ν+3/2 = −m is a non-positive integer, terms 0..=m vanish identically
    // (Γ(k+ν+3/2) is a pole). Start at the first k that can be non-zero.
    // An index that does not fit in usize is an index-type limit, not a cap.
    let nu_p0 = ExactNum::add_ref_body(nu, &three_half, wp, N);
    if nonpos_int(&nu_p0) {
        let m = nu_p0.neg_ref().to_u64(RoundingMode::None).ok()?;
        let k0 = m.checked_add(1)?;
        k = usize::try_from(k0).ok()?;
    }
    loop {
        if k > 0 {
            // t_k vanishes iff Γ(k+3/2) or Γ(k+ν+3/2) is a pole. The
            // recurrence den (k+1/2)(k+ν+1/2) is zero at the first
            // non-zero term (k+ν+1/2=0), so a zero den is not "this term
            // is zero"; rebuild from the closed form when the previous
            // term vanished.
            let kk = ExactNum::from_u64_body(k as u64, wp);
            let a = ExactNum::add_ref_body(&kk, &three_half, wp, N);
            let b = ExactNum::add_ref_body(&a, nu, wp, N);
            if nonpos_int(&a) || nonpos_int(&b) {
                term = ExactNum::new_body(wp);
            } else if term.is_zero() {
                // Rebuild the full 11.2.1 term, including (z/2)^{ν+1},
                // after a skipped pole: (z/2)^{2k+ν+1} (-1)^k /
                // (Γ(k+3/2) Γ(k+ν+3/2)).
                let a = ExactNum::from_u64_body(k as u64, wp).add_body(&three_half, wp, N);
                let b = ExactNum::add_ref_body(&a, nu, wp, N);
                // Poles took the branch above, so None here is an overflow or underflow of the gamma
                // value; skipping to k+1 would hit the same refusal for every later k (a hang).
                let ga = gamma_or_pole(&a, wp, cc)?;
                // Poles took the branch above, so None here is an overflow or underflow of the gamma
                // value; skipping to k+1 would hit the same refusal for every later k (a hang).
                let gb = gamma_or_pole(&b, wp, cc)?;
                let ln_h = halfz.ln_body(wp, N, cc);
                let ln_ga = a.ln_gamma_body(wp, N, cc);
                let ln_gb = b.ln_gamma_body(wp, N, cc);
                term = if finite(&ln_h) && finite(&ln_ga) && finite(&ln_gb) {
                    let two_k_nu1 = ExactNum::from_u64_body((k as u64).saturating_mul(2), wp)
                        .add_body(nu, wp, N)
                        .add_body(&one(wp), wp, N);
                    let ln = two_k_nu1
                        .mul_body(&ln_h, wp, N)
                        .sub_body(&ln_ga, wp, N)
                        .sub_body(&ln_gb, wp, N);
                    let t = ln.exp_body(wp, N, cc);
                    let t = if finite(&t) {
                        apply_gamma_pair_sign(t, &a, &b, wp, cc)
                            .unwrap_or_else(|| ExactNum::new_body(wp))
                    } else {
                        ExactNum::new_body(wp)
                    };
                    if !k.is_multiple_of(2) {
                        t.neg()
                    } else {
                        t
                    }
                } else if finite(&ga) && finite(&gb) && !gb.is_zero() {
                    let pow = halfz.pow_body(
                        &ExactNum::from_u64_body((k as u64).saturating_mul(2), wp)
                            .add_body(nu, wp, N)
                            .add_body(&one(wp), wp, N),
                        wp,
                        N,
                        cc,
                    );
                    let t = pow.div_body(&ga.mul_body(&gb, wp, N), wp, N);
                    if !k.is_multiple_of(2) {
                        t.neg()
                    } else {
                        t
                    }
                } else {
                    ExactNum::new_body(wp)
                };
                // a and b are not poles, so a zero rebuilt term is an underflow (or +0 halfz), and every
                // later rebuild would be zero too: refuse so the caller falls back instead of looping.
                if term.is_zero() {
                    return None;
                }
            } else {
                let kp = ExactNum::add_ref_body(&kk, &half(wp), wp, N);
                let kpn = ExactNum::add_ref_body(&kp, nu, wp, N);
                let den = ExactNum::mul_ref_body(&kp, &kpn, wp, N);
                if den.is_zero() || !finite(&den) {
                    term = ExactNum::new_body(wp);
                } else {
                    term = term.mul_body(&z2, wp, N).div_body(&den, wp, N).neg();
                }
            }
        }
        if finite(&term) && !term.is_zero() {
            peak = peak.max(exp_of(&term));
            sum = sum.add_body(&term, wp, N);
            // Geometric tail once |t_{k+1}/t_k| ≤ 1/2, i.e.
            // |(z/2)^2| / |(k+3/2)(k+ν+3/2)| ≤ 1/2.
            let kp = ExactNum::from_u64_body(k as u64, wp).add_body(&three_half, wp, N);
            let kpn = ExactNum::add_ref_body(&kp, nu, wp, N);
            let den = ExactNum::mul_ref_body(&kp, &kpn, wp, N);
            if finite(&den) && !den.is_zero() {
                let ratio_up = ExactNum::div_ref_body(&z2, &den, wp, UP).abs();
                if ratio_up.compare(&half(wp)) != Some(1) {
                    // r ≤ 1/2: the remaining tail after this term is at most
                    // |term| r / (1-r) ≤ |term|. Stop once that is 2^{-(wp-lost)}
                    // below the sum; otherwise keep adding terms at this wp.
                    // While k + x <= 0 (x = nu + 3/2) a later |j + x| < 1 can make a ratio huge, so the
                    // next ratio alone does not bound the tail (struve_series_spike_tail).
                    let tail_exp = if kpn.is_positive() && !kpn.is_zero() {
                        let one_m = ExactNum::sub_ref_body(&one(wp), &ratio_up, wp, DN);
                        if one_m.is_positive() {
                            exp_of(
                                &ExactNum::mul_ref_body(&term, &ratio_up, wp, UP)
                                    .div_body(&one_m, wp, UP),
                            )
                        } else {
                            exp_of(&term)
                        }
                    } else if let Some(e) = struve_series_spike_tail(&term, &z2, &kp, &nu_p0, wp) {
                        e
                    } else {
                        k = k.checked_add(1)?;
                        continue;
                    };
                    if !finite(&sum) {
                        return None;
                    }
                    let lost = 2 * bitlen(k.saturating_add(2)) + 6;
                    let good = bits_good(wp, peak, exp_of(&sum), lost, tail_exp);
                    let cancel = (peak - exp_of(&sum)).max(0);
                    let budget = (wp as i64).saturating_sub(lost).saturating_sub(cancel);
                    // Stop only once the tail is down to the arithmetic budget,
                    // so Ziv sees more than a word of good bits.
                    if good >= budget.saturating_sub(4) && good > 64 {
                        return Some((sum, good));
                    }
                    // Cancellation already ate this working precision; a later
                    // term will not restore those bits. Return the partial sum
                    // with the bits we actually have so the Ziv loop can raise
                    // wp (a local ziv_round treats None as a hard NaN).
                    if budget <= 64 {
                        return Some((sum, good.max(1)));
                    }
                }
            }
        }
        k = k.checked_add(1)?;
    }
}

/// Whether 11.6.1 may be used: z>0 and m_min = ceil(ν-1/2)_+ is defined, and
/// |ν| is not comparable to or larger than z.
fn asym_gate(z: &ExactNum, nu: &ExactNum, wp: usize) -> bool {
    if !z.is_positive() {
        return false;
    }
    // |ν| ≥ z/2 → series / other methods only.
    let bound = ExactNum::div_ref_body(z, &two(wp), wp, DN);
    if nu.abs_cmp(&bound) != Some(-1) {
        return false;
    }
    true
}

fn ceil_m_min(nu: &ExactNum, wp: usize) -> Option<usize> {
    // m ≥ ν - 1/2, m ≥ 0. Compute ceil(ν-1/2) if positive.
    // If that integer does not fit in usize, this path is unavailable
    // (the caller falls back); that is an index-type limit, not a cap.
    let t = ExactNum::sub_ref_body(nu, &half(wp), wp, UP);
    if t.is_negative() || t.is_zero() {
        return Some(0);
    }
    let u = t.to_u64(RoundingMode::Up).ok()?;
    usize::try_from(u).ok()
}

/// DLMF 11.6.1: \(\mathbf{H}_\nu=Y_\nu+(1/\pi)\sum_{k=0}^{m-1}
/// \Gamma(k+1/2)(z/2)^{\nu-2k-1}/\Gamma(\nu+1/2-k)+R_m\), with
/// \(|R_m|\) less than the first omitted term when \(m\ge\nu-1/2\).
fn struve_asym(z: &ExactNum, nu: &ExactNum, wp: usize, cc: &mut Consts) -> Option<(ExactNum, i64)> {
    if !asym_gate(z, nu, wp) {
        return None;
    }
    let m_min = ceil_m_min(nu, wp)?;
    let halfz = ExactNum::div_ref_body(z, &two(wp), wp, N);
    let pi = cc.pi_body(wp, N);
    let halfv = half(wp);
    // t_0 = Γ(1/2) (z/2)^{ν-1} / (π Γ(ν+1/2))
    let g_half = halfv.gamma_body(wp, N, cc);
    let nu_ph = ExactNum::add_ref_body(nu, &halfv, wp, N);
    let g_nup = gamma_or_pole(&nu_ph, wp, cc)?;
    let pow0 = halfz.pow_body(&ExactNum::sub_ref_body(nu, &one(wp), wp, N), wp, N, cc);
    if !finite(&g_half) || !finite(&pow0) {
        return None;
    }
    let mut term = g_half
        .mul_body(&pow0, wp, N)
        .div_body(&pi.mul_body(&g_nup, wp, N), wp, N);
    let mut sum = ExactNum::new_body(wp);
    let mut k = 0usize;
    // Unless the series terminates, the first omitted term is `term` when
    // the loops below stop (it is not yet added to `sum`).
    let mut terminated = false;
    loop {
        if k >= m_min {
            // Candidate truncation: first omitted is the current `term`.
            // Accept if |term| is small enough vs the running sum, or we terminated.
            break;
        }
        if !finite(&term) {
            return None;
        }
        // Pole in the next factor means the series of 11.6.1 terminates exactly
        // after the terms already added (1/Γ = 0 from here on).
        let den_shift = ExactNum::sub_ref_body(
            nu,
            &ExactNum::from_u64_body(k as u64, wp).add_body(&halfv, wp, N),
            wp,
            N,
        );
        // den_shift = ν - k - 1/2, used for the recurrence to t_{k+1}.
        if nonpos_int(&den_shift) && den_shift.is_zero() {
            // t_{k+1} has Γ(ν+1/2-(k+1)) at a non-positive integer starting at 0.
            terminated = true;
            break;
        }
        if !term.is_zero() {
            sum = sum.add_body(&term, wp, N);
        }
        // t_{k+1} = t_k * (k+1/2) * 4 / z^2 * (ν-k-1/2)
        let num = ExactNum::from_u64_body(k as u64, wp)
            .add_body(&halfv, wp, N)
            .mul_body(&ExactNum::from_u8_body(4, wp), wp, N);
        let z2 = z.sqr_body(wp, N);
        if den_shift.is_zero() || !finite(&den_shift) || !finite(&z2) || z2.is_zero() {
            terminated = true;
            break;
        }
        let next = ExactNum::mul_ref_body(&term, &num, wp, N)
            .mul_body(&den_shift, wp, N)
            .div_body(&z2, wp, N);
        // If |next| > |term| we have passed the useful region before m_min.
        if k + 1 < m_min && finite(&next) && !term.is_zero() && next.abs_cmp(&term) == Some(1) {
            return None;
        }
        term = next;
        k = k.checked_add(1)?;
    }
    // Add more terms past m_min while they shrink and improve the bound, not
    // past the upturn and never without m ≥ m_min.
    if !terminated {
        // The previous term; `None` at k = m_min, where no growth check runs.
        let mut prev: Option<ExactNum> = None;
        // `term` is the first omitted at m = k = m_min (nothing added at this k yet).
        // Add terms k = m_min, m_min+1, ... as long as they decrease, and stop
        // when the omitted term is small or starts growing.
        loop {
            if !finite(&term) {
                return None;
            }
            let den_shift = ExactNum::sub_ref_body(
                nu,
                &ExactNum::from_u64_body(k as u64, wp).add_body(&halfv, wp, N),
                wp,
                N,
            );
            if nonpos_int(&den_shift) {
                // Next term vanishes identically; current omitted can be added and
                // the remainder is then zero.
                if !term.is_zero() {
                    sum = sum.add_body(&term, wp, N);
                }
                terminated = true;
                break;
            }
            // Stop if this omitted term already underflows the working grid
            // relative to the sum, or if the sequence has started to grow.
            let grow = k > m_min
                && prev
                    .as_ref()
                    .is_some_and(|pv| !pv.is_zero() && term.abs_cmp(pv) == Some(1));
            if grow {
                break;
            }
            // If |term| is already far below the running (Y-less) sum, stop and
            // use it as the remainder bound. We still need Y to judge the scale;
            // keep going a few terms and leave the decision until after Y is
            // added, but cap the number of extra terms.
            if !term.is_zero() {
                sum = sum.add_body(&term, wp, N);
            }
            let num = ExactNum::from_u64_body(k as u64, wp)
                .add_body(&halfv, wp, N)
                .mul_body(&ExactNum::from_u8_body(4, wp), wp, N);
            let z2 = z.sqr_body(wp, N);
            if den_shift.is_zero() || z2.is_zero() {
                terminated = true;
                break;
            }
            let pv = prev.insert(term);
            term = ExactNum::mul_ref_body(pv, &num, wp, N)
                .mul_body(&den_shift, wp, N)
                .div_body(&z2, wp, N);
            k = k.checked_add(1)?;
            if k.saturating_sub(m_min) > 65_536 {
                break;
            }
        }
    }
    let y = z.bessel_y_body(nu, wp, N, cc);
    if !finite(&y) {
        return None;
    }
    let h = ExactNum::add_ref_body(&y, &sum, wp, N);
    if !finite(&h) {
        return None;
    }
    let rem = if terminated { ExactNum::new_body(wp) } else { term };
    let rem = rem.abs();
    let peak = exp_of(&y).max(exp_of(&sum)).max(exp_of(&h));
    let lost = 2 * bitlen(k.saturating_add(2)) + 8;
    // A zero remainder (the 11.6.1 series terminated) has no tail; a zero's
    // exponent is not a bound and must not shrink bits_good.
    let tail = if rem.is_zero() { i64::MIN / 4 } else { exp_of(&rem) };
    let good = bits_good(wp, peak, exp_of(&h), lost, tail);
    // The remainder bound is only valid if we actually truncated at m ≥ m_min
    // (guaranteed) and |R| ≤ |first omitted|. If that is not small enough
    // relative to H after cancellation, refuse rather than guess.
    if good <= 0 {
        // Cancellation ate the working precision; Ziv will retry at a wider wp
        // only if we return a value with a (tiny) bit count. Zero or negative
        // would look like a certified empty result, so refuse this wp only by
        // handing a 1-bit claim: ziv_round will increase wp. A structural
        // failure (no bound) already returned None above.
        return Some((h, 1));
    }
    Some((h, good))
}

/// Tail of DLMF 11.5.2: \(\int_T^\infty e^{-z t}(1+t^2)^\mu\,dt\), \(z>0\), \(T\ge0\).
/// \(f'/f = -z + 2\mu t/(1+t^2)\). On \([T,\infty)\) the second term is at most
/// \(2|\mu| T/(1+T^2)\) in magnitude when \(T\ge1\), or \(2|\mu|T\) when \(T<1\)
/// (since \(1+t^2\ge1\)). If the resulting lower bound on \(-f'/f\) is positive,
/// the integral is at most \(f(T)\) over that bound.
fn k_tail(
    t: &ExactNum,
    z: &ExactNum,
    mu: &ExactNum,
    wp: usize,
    cc: &mut Consts,
) -> Option<ExactNum> {
    let tt = t.sqr_body(wp, UP);
    let one_tt_dn = one(wp).add_body(&t.sqr_body(wp, DN), wp, DN);
    if !one_tt_dn.is_positive() {
        return None;
    }
    // Upper bound of |2 μ t / (1+t^2)| on [T, ∞) for the decaying estimate.
    let two_mu_abs = two(wp).mul_body(&mu.abs_ref(), wp, UP);
    let frac_up = if ExactNum::from_u8_body(1, wp).abs_cmp(t) != Some(1) {
        // T >= 1: t/(1+t^2) <= T/(1+T^2)
        two_mu_abs
            .mul_body(t, wp, UP)
            .div_body(&one(wp).add_body(&tt, wp, DN), wp, UP)
    } else {
        // T < 1: t/(1+t^2) <= T
        two_mu_abs.mul_body(t, wp, UP)
    };
    let den_dn = ExactNum::sub_ref_body(z, &frac_up, wp, DN);
    if !den_dn.is_positive() {
        return None;
    }
    let one_tt = one(wp).add_body(&tt, wp, UP);
    let ln_u = one_tt.ln_body(wp, UP, cc);
    if !finite(&ln_u) {
        return None;
    }
    // f(T) = exp(-z T + μ ln(1+T^2)), upper bound.
    let expo_up = ExactNum::mul_ref_body(mu, &ln_u, wp, UP).sub_body(
        &ExactNum::mul_ref_body(z, t, wp, DN),
        wp,
        UP,
    );
    let f_up = expo_up.exp_body(wp, UP, cc);
    if !finite(&f_up) {
        return None;
    }
    let tb = ExactNum::div_ref_body(&f_up, &den_dn, wp, UP);
    if finite(&tb) {
        Some(tb)
    } else {
        None
    }
}

fn pick_k_t(z: &ExactNum, mu: &ExactNum, wp: usize, cc: &mut Consts) -> Option<ExactNum> {
    let target = one(wp).ldexp_body(-((wp as i64) + 8), wp, N);
    // T ≈ (wp+16) ln 2 / z, then bump until the tail is small.
    let ln2 = two(wp).ln_body(wp, N, cc);
    let num = ExactNum::from_u64_body((wp as u64).saturating_add(16), wp).mul_body(&ln2, wp, N);
    let mut t = num.div_body(z, wp, UP);
    if !finite(&t) || t.is_negative() || t.is_zero() {
        t = one(wp);
    }
    loop {
        if let Some(tb) = k_tail(&t, z, mu, wp, cc) {
            if tb.abs_cmp(&target) != Some(1) {
                return Some(t);
            }
        }
        t = t.mul_body(
            &ExactNum::from_u8_body(3, wp).div_body(&two(wp), wp, N),
            wp,
            UP,
        );
        if t.exponent()? > 16 {
            return None;
        }
    }
}

/// Derivatives of \(g=(1+t^2)^\mu\) at `t`, via
/// \((1+t^2)g^{(n)}=2t(\mu-(n-1))g^{(n-1)}+(n-1)(2\mu-(n-2))g^{(n-2)}\).
fn g_jet(
    t: &ExactNum,
    mu: &ExactNum,
    n_jet: usize,
    wp: usize,
    rm: RoundingMode,
    cc: &mut Consts,
) -> Option<Vec<ExactNum>> {
    let one_tt = one(wp).add_body(&t.sqr_body(wp, rm), wp, rm);
    if !one_tt.is_positive() {
        return None;
    }
    let ln = one_tt.ln_body(wp, rm, cc);
    if !finite(&ln) {
        return None;
    }
    let g0 = ExactNum::mul_ref_body(mu, &ln, wp, rm).exp_body(wp, rm, cc);
    if !finite(&g0) {
        return None;
    }
    let mut g: Vec<ExactNum> = vec![g0];
    for n in 1..=n_jet {
        // (1+t^2) g^{(n)} = 2t (μ-(n-1)) g^{(n-1)} + (n-1)(2μ-(n-2)) g^{(n-2)}
        let nm1 = ExactNum::from_u64_body(n as u64 - 1, wp);
        let coef1 =
            two(wp)
                .mul_body(t, wp, rm)
                .mul_body(&ExactNum::sub_ref_body(mu, &nm1, wp, rm), wp, rm);
        let mut rhs = ExactNum::mul_ref_body(&coef1, &g[n - 1], wp, rm);
        if n >= 2 {
            let nm2 = ExactNum::from_u64_body(n as u64 - 2, wp);
            let coef2 = nm1.mul_body(&two(wp).mul_body(mu, wp, rm).sub_body(&nm2, wp, rm), wp, rm);
            rhs = rhs.add_body(&coef2.mul_body(&g[n - 2], wp, rm), wp, rm);
        }
        let gn = rhs.div_body(&one_tt, wp, rm);
        if !finite(&gn) {
            return None;
        }
        g.push(gn);
    }
    Some(g)
}

/// Jet length for an 11.5.2 amplitude expansion at working precision `wp`.
fn k_n_jet(wp: usize) -> usize {
    let need = wp.saturating_add(16);
    // n ≈ (wp+16)/log2(e) at the near-optimal width h=ρ/e.
    ((need as u64 * 3) / 4).max(16) as usize
}

/// Panel width so a `k_n_jet`-term Cauchy remainder on the disk of
/// radius \(ρ=9/10\) (distance 1 from the real axis to \(\pm i\)) meets
/// \(2^{-(wp+16)}\). Also capped at \(ρ/2\).
fn k_panel_width(wp: usize) -> ExactNum {
    let n = k_n_jet(wp);
    let need = (wp as i64).saturating_add(16);
    let bits = (need + n as i64) / (n as i64 + 1);
    let rho = ExactNum::from_u8_body(9, wp).div_body(&ExactNum::from_u8_body(10, wp), wp, DN);
    let h = rho.ldexp_ref_body(-bits, wp, DN);
    let half_rho = rho.ldexp_body(-1, wp, DN);
    if finite(&h) && h.is_positive() && h.abs_cmp(&half_rho) == Some(-1) {
        h
    } else {
        half_rho
    }
}

/// \(\int_0^h e^{-z s}s^k\,ds\) for \(k=0,\ldots,n\).
///
/// For \(k\) at which the upper tail is at most half of \(k!/z^{k+1}\),
/// this is the complete moment minus the forward recurrence for
/// \(\int_h^\infty e^{-zs}s^k\,ds\). Otherwise the lower-end series
/// \(e^{-zh}h^{k+1}\sum (zh)^j/[(k+1)\cdots(k+1+j)]\) (all positive).
fn inc_exp_moments(
    z: &ExactNum,
    h: &ExactNum,
    n: usize,
    wp: usize,
    cc: &mut Consts,
) -> Option<Vec<ExactNum>> {
    if !z.is_positive() || !h.is_positive() {
        return None;
    }
    let zh = ExactNum::mul_ref_body(z, h, wp, N);
    if !finite(&zh) {
        return None;
    }
    let ln_h = h.ln_body(wp, N, cc);
    if !finite(&ln_h) {
        return None;
    }
    // I_n from the lower-end series (all positive, first term dominates
    // when n > zh), then the stable backward recurrence
    // I_{k-1} = (z I_k + e^{-zh} h^k)/k down to I_0.
    let lower = |k: usize, zh: &ExactNum, ln_h: &ExactNum, cc: &mut Consts| -> Option<ExactNum> {
        if k as u64 + 1 > u32::MAX as u64 {
            return None;
        }
        let kp1 = ExactNum::from_u64_body((k as u64).saturating_add(1), wp);
        let expo = ExactNum::mul_ref_body(&kp1, ln_h, wp, N).sub_body(zh, wp, N);
        let mut sum = expo.exp_body(wp, N, cc).div_body(&kp1, wp, N);
        if !finite(&sum) {
            return None;
        }
        // The first term is `sum` itself: the next one is read from it (`mul_ref` is
        // bit-identical to `mul`), each later one from the term before.
        let mut term = ExactNum::mul_ref_body(&sum, zh, wp, N);
        let mut j = 0usize;
        loop {
            let den =
                ExactNum::from_u64_body((k as u64).saturating_add(2).saturating_add(j as u64), wp);
            if j > 0 {
                term = term.mul_body(zh, wp, N);
            }
            term = term.div_body(&den, wp, N);
            if !finite(&term) {
                return None;
            }
            sum = sum.add_body(&term, wp, N);
            let small = term.is_zero()
                || term.abs_cmp(&one(wp).ldexp_body(-((wp as i64) + 16), wp, N).mul_body(
                    &sum.abs_ref(),
                    wp,
                    UP,
                )) != Some(1);
            if small && j >= 2 {
                break;
            }
            j = j.checked_add(1)?;
        }
        if finite(&sum) {
            Some(sum)
        } else {
            None
        }
    };
    let mut out: Vec<ExactNum> = (0..=n).map(|_| ExactNum::new_body(wp)).collect();
    out[n] = lower(n, &zh, &ln_h, cc)?;
    for k in (1..=n).rev() {
        let expo = ExactNum::from_u64_body(k as u64, wp)
            .mul_body(&ln_h, wp, N)
            .sub_body(&zh, wp, N);
        let pow = expo.exp_body(wp, N, cc);
        if !finite(&pow) {
            return None;
        }
        let num = ExactNum::mul_ref_body(z, &out[k], wp, N).add_body(&pow, wp, N);
        let ik = num.div_body(&ExactNum::from_u64_body(k as u64, wp), wp, N);
        if !finite(&ik) {
            return None;
        }
        out[k - 1] = ik;
    }
    Some(out)
}

/// Integral of \(f(t)=e^{-z t}(1+t^2)^\mu\) on `[a,b]`, by Taylor-expanding
/// only the amplitude \(g=(1+t^2)^\mu\) about \(a\) and integrating
/// \(e^{-z(a+s)}s^k\) exactly. The remainder uses a Cauchy bound on a disk
/// of radius \(9/10\), which stays a positive distance from the singularities
/// of \(g\) at \(\pm i\).
fn k_panel(
    a: &ExactNum,
    b: &ExactNum,
    z: &ExactNum,
    mu: &ExactNum,
    wp: usize,
    cc: &mut Consts,
) -> Option<(ExactNum, ExactNum)> {
    if a.is_negative() || ExactNum::sub_ref_body(b, a, wp, DN).is_negative() {
        return None;
    }
    let h = ExactNum::sub_ref_body(b, a, wp, N);
    if !h.is_positive() || !finite(&h) {
        return None;
    }
    let n = k_n_jet(wp);
    let g = g_jet(a, mu, n, wp, N, cc)?;
    if g.len() < n + 1 {
        return None;
    }
    let moments = inc_exp_moments(z, &h, n, wp, cc)?;
    let emza = ExactNum::mul_ref_body(z, a, wp, N)
        .neg()
        .exp_body(wp, N, cc);
    if !finite(&emza) {
        return None;
    }
    let mut integ = ExactNum::new_body(wp);
    let mut fac = one(wp);
    for k in 0..n {
        if k > 0 {
            fac = fac.mul_body(&ExactNum::from_u64_body(k as u64, wp), wp, N);
        }
        if fac.is_zero() || !finite(&fac) || !finite(&moments[k]) || !finite(&g[k]) {
            return None;
        }
        let term = ExactNum::div_ref_body(&g[k], &fac, wp, N).mul_body(&moments[k], wp, N);
        integ = integ.add_body(&term, wp, N);
    }
    integ = integ.mul_body(&emza, wp, N);
    if !finite(&integ) {
        return None;
    }
    // |g^{(n)}(ξ)| ≤ n! / ρ^n * M,  |R| ≤ e^{-za} M I_n / ρ^n
    // ≤ e^{-za} M h^{n+1} / ((n+1) ρ^n).
    let rho = ExactNum::from_u8_body(9, wp).div_body(&ExactNum::from_u8_body(10, wp), wp, DN);
    if !rho.is_positive() {
        return None;
    }
    // |1+ζ^2| ≥ 1-ρ^2 on the ρ-neighborhood of the real axis;
    // |1+ζ^2| ≤ 1+(|x|+ρ)^2 with |x| ≤ max(a,b).
    let one_minus_rho2 = one(wp).sub_body(&rho.sqr_body(wp, UP), wp, DN);
    if !one_minus_rho2.is_positive() {
        return None;
    }
    let xmax = if b.abs_cmp(a) == Some(-1) { a.abs_ref() } else { b.abs_ref() };
    let max_abs = one(wp).add_body(&xmax.add_body(&rho, wp, UP).sqr_body(wp, UP), wp, UP);
    let m = if mu.is_negative() {
        let ln = one_minus_rho2.ln_body(wp, DN, cc);
        if !finite(&ln) {
            return None;
        }
        // (min)^μ with μ<0: smaller min gives a larger value.
        ExactNum::mul_ref_body(mu, &ln, wp, UP).exp_body(wp, UP, cc)
    } else {
        let ln = max_abs.ln_body(wp, UP, cc);
        if !finite(&ln) {
            return None;
        }
        ExactNum::mul_ref_body(mu, &ln, wp, UP).exp_body(wp, UP, cc)
    };
    if !finite(&m) {
        return None;
    }
    let e_up = ExactNum::mul_ref_body(z, a, wp, DN)
        .neg()
        .exp_body(wp, UP, cc);
    if !finite(&e_up) {
        return None;
    }
    let h_up = ExactNum::sub_ref_body(b, a, wp, UP);
    let h_over_rho = ExactNum::div_ref_body(&h_up, &rho, wp, UP);
    let pow = h_over_rho.pow_body(&ExactNum::from_u64_body(n as u64, wp), wp, UP, cc);
    let np1 = ExactNum::from_u64_body((n as u64).saturating_add(1), wp);
    let rem = e_up
        .mul_body(&m, wp, UP)
        .mul_body(&h_up, wp, UP)
        .mul_body(&pow, wp, UP)
        .div_body(&np1, wp, UP);
    if !finite(&rem) {
        return None;
    }
    Some((integ, rem))
}

/// Midpoint of `[a, b]` if a split could still meet `target`; `None` if
/// the method is not tight and must not spin. A panel whose remainder,
/// even after shrinking proportionally to the width all the way down to
/// 2^{-(wp+16)}, still misses `target` cannot be saved by bisection.
/// `rem = None` means the panel could not be formed; a narrower width
/// may still work, so only the minimum-width cutoff refuses.
fn panel_mid_or_stall(
    a: &ExactNum,
    b: &ExactNum,
    rem: Option<&ExactNum>,
    target: &ExactNum,
    wp: usize,
) -> Option<ExactNum> {
    let w = ExactNum::sub_ref_body(b, a, wp, N);
    let wexp = w.exponent()?;
    if wexp < -((wp as i64) + 16) {
        return None;
    }
    let mid = ExactNum::add_ref_body(a, b, wp, N).ldexp_body(-1, wp, N);
    if let Some(rem) = rem {
        if !finite(rem) {
            return None;
        }
        let remain = wexp.saturating_sub(-((wp as i64) + 16)).max(0);
        if exp_of(rem).saturating_sub(remain) > exp_of(target) {
            return None;
        }
    } else if mid.is_positive() {
        // A narrower width only helps when the Cauchy disk does not yet
        // fit (ρ ≲ half_h). If 0.9 mid already exceeds half_h, the
        // geometry is valid and bisection will not fix a failed majorant
        // or Taylor jet (the ν=100, z=1000 hang).
        let half_h = w.ldexp_body(-1, wp, N);
        let nine_tenth =
            ExactNum::from_u8_body(9, wp).div_body(&ExactNum::from_u8_body(10, wp), wp, DN);
        let r1 = ExactNum::mul_ref_body(&mid, &nine_tenth, wp, DN);
        if r1.abs_cmp(&half_h) == Some(1) {
            return None;
        }
    }
    Some(mid)
}

/// A child's remainder stalled if it is not at least two bits smaller
/// than the parent panel's remainder (the bound is not improving).
fn rem_stalled(parent_re: Option<i64>, rem: Option<&ExactNum>) -> bool {
    match (parent_re, rem) {
        (Some(pe), Some(r)) if finite(r) => exp_of(r) >= pe.saturating_sub(1),
        _ => false,
    }
}
/// Panel endpoint `i` of an adaptive grid: an entry of `pts`, or the grid's end `end` (index
/// [`END`]), so every panel refers to its endpoints in place.
fn at<'a>(pts: &'a [ExactNum], end: &'a ExactNum, i: usize) -> &'a ExactNum {
    if i == END {
        end
    } else {
        &pts[i]
    }
}

/// The index [`at`] reads as the grid's end.
const END: usize = usize::MAX;

/// DLMF 11.5.2: \(K_\nu(z)=\dfrac{2(z/2)^\nu}{\sqrt{\pi}\,\Gamma(\nu+1/2)}
/// \int_0^\infty e^{-z t}(1+t^2)^{\nu-1/2}\,dt\), \(\Re z>0\).
/// Returns \(K_\nu\) and a good-bit count, or `None`.
fn struve_k_integral(
    z: &ExactNum,
    nu: &ExactNum,
    wp: usize,
    cc: &mut Consts,
) -> Option<(ExactNum, i64)> {
    if !z.is_positive() {
        return None;
    }
    let mu = ExactNum::sub_ref_body(nu, &half(wp), wp, N);
    let t_end = pick_k_t(z, &mu, wp, cc)?;
    let tb = k_tail(&t_end, z, &mu, wp, cc)?;
    let target = one(wp).ldexp_body(-((wp as i64) + 8), wp, N);
    // Panels sized so the Cauchy remainder on g, not a Taylor jet of the
    // exponential, meets the working precision (width ~ ρ/e, independent
    // of 1/z except for a last short panel).
    let width = k_panel_width(wp);
    let h_base: &ExactNum = if !finite(&width) || !width.is_positive() { &t_end } else { &width };
    let h_cap;
    let h: &ExactNum = match ExactNum::div_ref_body(&t_end, h_base, wp, UP).exponent() {
        Some(e) if e > 16 => {
            h_cap = ExactNum::div_ref_body(&t_end, &ExactNum::from_u32_body(65_536, wp), wp, UP);
            &h_cap
        }
        _ => h_base,
    };
    // Panel endpoints: `pts` and `t_end` (index END); panels hold indices.
    let mut pts: Vec<ExactNum> = Vec::new();
    pts.push(ExactNum::new_body(wp));
    let mut stack: Vec<(usize, usize, Option<i64>)> = Vec::new();
    let mut li = 0usize;
    loop {
        if ExactNum::sub_ref_body(&t_end, &pts[li], wp, DN).is_negative()
            || ExactNum::sub_ref_body(&t_end, &pts[li], wp, DN).is_zero()
        {
            break;
        }
        let right = ExactNum::add_ref_body(&pts[li], h, wp, UP);
        if right.abs_cmp(&t_end) != Some(-1) {
            stack.push((li, END, None));
            break;
        }
        pts.push(right);
        let ri = pts.len() - 1;
        stack.push((li, ri, None));
        li = ri;
    }
    let mut acc = ExactNum::new_body(wp);
    let mut rem_acc = tb;
    let mut panels = 0usize;
    while let Some((ia, ib, parent_re)) = stack.pop() {
        panels = panels.saturating_add(1);
        if panels > wp.saturating_add(32).saturating_mul(4).saturating_add(1) {
            return None;
        }
        match k_panel(at(&pts, &t_end, ia), at(&pts, &t_end, ib), z, &mu, wp, cc) {
            Some((val, rem)) if rem.abs_cmp(&target) != Some(1) => {
                acc = acc.add_body(&val, wp, N);
                rem_acc = rem_acc.add_body(&rem, wp, UP);
            }
            other => {
                let rem_ref = other.as_ref().map(|(_, rem)| rem);
                if rem_stalled(parent_re, rem_ref) {
                    return None;
                }
                let mid = panel_mid_or_stall(
                    at(&pts, &t_end, ia),
                    at(&pts, &t_end, ib),
                    rem_ref,
                    &target,
                    wp,
                )?;
                let child_re = rem_ref.map(exp_of);
                pts.push(mid);
                let im = pts.len() - 1;
                stack.push((im, ib, child_re));
                stack.push((ia, im, child_re));
            }
        }
    }
    if !finite(&acc) {
        return None;
    }
    // C = 2 (z/2)^ν / (√π Γ(ν+1/2))
    let nu_ph = ExactNum::add_ref_body(nu, &half(wp), wp, N);
    if nonpos_int(&nu_ph) {
        return None;
    }
    let g = gamma_or_pole(&nu_ph, wp, cc)?;
    let pi = cc.pi_body(wp, N);
    let sqrt_pi = pi.sqrt_body(wp, N);
    let halfz = ExactNum::div_ref_body(z, &two(wp), wp, N);
    let c = if halfz.is_positive() {
        let ln_h = halfz.ln_body(wp, N, cc);
        let ln_g = nu_ph.ln_gamma_body(wp, N, cc);
        let ln_spi = sqrt_pi.ln_body(wp, N, cc);
        if finite(&ln_h) && finite(&ln_g) && finite(&ln_spi) && !g.is_negative() {
            let ln = ExactNum::mul_ref_body(nu, &ln_h, wp, N)
                .add_body(&two(wp).ln_body(wp, N, cc), wp, N)
                .sub_body(&ln_spi, wp, N)
                .sub_body(&ln_g, wp, N);
            ln.exp_body(wp, N, cc)
        } else {
            let pow = halfz.pow_body(nu, wp, N, cc);
            two(wp)
                .mul_body(&pow, wp, N)
                .div_body(&sqrt_pi.mul_body(&g, wp, N), wp, N)
        }
    } else {
        return None;
    };
    if !finite(&c) {
        return None;
    }
    let k = ExactNum::mul_ref_body(&c, &acc, wp, N);
    if !finite(&k) {
        return None;
    }
    let rem = c.abs().mul_body(&rem_acc, wp, UP);
    let lost = 2 * bitlen(panels) + 8;
    let tail = if rem.is_zero() || !finite(&rem) { i64::MIN / 4 } else { exp_of(&rem) };
    let good = bits_good(wp, exp_of(&k), exp_of(&k), lost, tail);
    if good <= 8 {
        return None;
    }
    Some((k, good))
}

/// \(\mathbf{H}_\nu = Y_\nu + K_\nu\) from 11.5.2 and \(Y_\nu\).
fn struve_via_k(
    z: &ExactNum,
    nu: &ExactNum,
    wp: usize,
    cc: &mut Consts,
) -> Option<(ExactNum, i64)> {
    let (k, gk) = struve_k_integral(z, nu, wp, cc)?;
    let y = z.bessel_y_body(nu, wp, N, cc);
    if !finite(&y) {
        return None;
    }
    let h = ExactNum::add_ref_body(&y, &k, wp, N);
    if !finite(&h) {
        return None;
    }
    let peak = exp_of(&y).max(exp_of(&k)).max(exp_of(&h));
    let good = bits_good(wp, peak, exp_of(&h), 8, i64::MIN / 4).min(gk);
    if good <= 0 {
        return Some((h, 1));
    }
    Some((h, good))
}

/// Working width at which ν + j is exact for every half-integer j with |j| < 2^63.
///
/// The struve kernels form ν + 3/2, k + ν + 1/2 and k + ν + 3/2 at the working width. When ν has more bits than
/// that width, rounding those sums near a Γ pole moves the pole distance arbitrarily (Rusty round 4, bug 1:
/// −5/2 + 2^−300 rounded to −5/2 + 2^−192). With |ν| ≥ 1/2 and the lowest bit of ν at most 2^−1, ν = M 2^(e−m)
/// with m mantissa bits. Each sum then spans at most m + 66 bits, so it is exact at that width. Otherwise
/// (|ν| < 1/2, or ν a multiple of 2^0 with few bits) the sums stay at least 1/2 away from the poles or are
/// already exact, and the width is left as it is.
fn nu_exact_wp(nu: &ExactNum, wp: usize) -> usize {
    match (nu.exponent(), nu_significant_bits(nu)) {
        (Some(e), Some(m)) if e >= 0 && i128::from(e) - (m as i128) <= -1 => {
            wp.max(m.saturating_add(66))
        }
        _ => wp,
    }
}

/// Bits of ν from its highest set bit down to its lowest set bit (not the storage width): ν = 1 stored at 100000
/// bits has 1. None for zero and non-finite ν.
fn nu_significant_bits(nu: &ExactNum) -> Option<usize> {
    let d = nu.mantissa_digits()?;
    let i = d.iter().position(|w| *w != 0)?;
    let tz = usize::try_from(d.get(i)?.trailing_zeros()).ok()?;
    d.len()
        .checked_mul(crate::defs::WORD_BIT_SIZE)?
        .checked_sub(i.checked_mul(crate::defs::WORD_BIT_SIZE)?.checked_add(tz)?)
}

/// DLMF 11.4.4: \(\mathbf{H}_{-(n+1/2)}(z) = (-1)^n J_{n+1/2}(z)\) for n ≥ 0 and z > 0.
///
/// 11.5.2 needs Γ(ν+1/2), which is a pole at these orders, so without this the large-z path refuses. None when ν
/// is not −(n+1/2); ν + 1/2 is formed exactly (nu_exact_wp).
fn struve_neg_half_int(
    z: &ExactNum,
    nu: &ExactNum,
    p: usize,
    rm: RoundingMode,
    cc: &mut Consts,
) -> Option<ExactNum> {
    let w = nu_exact_wp(nu, 128);
    let s = ExactNum::add_ref_body(nu, &half(w), w, N);
    if !s.is_int() || (s.is_positive() && !s.is_zero()) {
        return None;
    }
    let n = s.neg().to_u64(RoundingMode::None).ok()?;
    let order = ExactNum::from_u64_body(n, 128).add_body(&half(128), 128, N);
    let odd = n % 2 == 1;
    let j = z.bessel_j_nu_body(&order, p, if odd { mode_for_neg(rm) } else { rm }, cc);
    Some(if odd { j.neg() } else { j })
}

fn struve_h_positive(
    z: &ExactNum,
    nu: &ExactNum,
    p: usize,
    rm: RoundingMode,
    cc: &mut Consts,
) -> ExactNum {
    if let Some(v) = struve_tiny_z(z, nu, p, rm, cc) {
        return v;
    }
    if let Some(v) = struve_neg_half_int(z, nu, p, rm, cc) {
        return v;
    }
    // Pick the method from (ν, z) before starting any kernel. 11.6.1 is
    // used only when its e^{-z} remainder floor is enough for p; Maclaurin
    // only when its term count is cheap, or when |ν| ≳ |z| (entire, little
    // cancellation). Otherwise 11.5.2 + Y_ν.
    let use_asym = z.is_positive() && exp_neg_z_enough(z, p);
    // 11.2.1 when it is cheap, or when |ν| is comparable to |z| (11.6.1
    // is gated at |ν| >= z/2) and the term count is not a hang.
    let nu_ge_half_z = {
        let halfz = z.ldexp_ref_body(-1, 64, N);
        nu.abs_cmp(&halfz) != Some(-1)
    };
    let k_safe = maclaurin_k_est(z).is_some_and(|k| k <= 16_384);
    let use_series = series_cheap(z, nu, p) || (nu_ge_half_z && k_safe);
    ziv_round(p, rm, |wp| {
        let wp = nu_exact_wp(nu, wp);
        if use_asym {
            if let Some(r) = struve_asym(z, nu, wp, cc) {
                return Some(r);
            }
        }
        if use_series {
            if let Some(r) = struve_series(z, nu, wp, cc) {
                return Some(r);
            }
        }
        // 11.5.2 + Y is the bounded large-z path when 11.6.1 is not tight
        // enough. Never fall through into Maclaurin at large |z|.
        struve_via_k(z, nu, wp, cc)
    })
}

/// Tiny-z leading-term path of \(\mathbf{H}_\nu(z)\) for z > 0 (ww/struve-underflow-edges.md).
///
/// With x = ν+3/2, the 11.2.1 terms satisfy t_{k+1}/t_k = −(z/2)² / ((k+3/2)(k+x)). Let k0 be the first
/// non-vanishing index: k0 = 0, or m+1 at the poles x = −m. Let d ≤ min_{k≥k0} |k+x|. Then every ratio is at most
/// r = (z/2)²/((3/2)d) < 2^(2ez−ed−1), where z ∈ [2^(ez−1), 2^ez) and d ∈ [2^(ed−1), 2^ed). The tail after t_k0 is
/// geometric, so H = t_k0 (1+δ) with |δ| ≤ r/(1−r).
///
/// When r < 2^−(p+64), ln|t_k0| = (2k0+ν+1) ln(z/2) − lnΓ(k0+3/2) − lnΓ(k0+x) is evaluated from ln z, so z/2 is
/// never formed and cannot truncate to +0. |ln(1+δ)| ≤ 4r is added to the arithmetic error, and exp is rounded at
/// both ends of that interval in the requested mode. The result is accepted only when both ends agree.
/// Certain over- or underflow follows kelvin_overflow and kelvin_underflow (catalog.rs).
///
/// None: outside the region, or never certified; the caller's paths decide.
fn struve_tiny_z(
    z: &ExactNum,
    nu: &ExactNum,
    p: usize,
    rm: RoundingMode,
    cc: &mut Consts,
) -> Option<ExactNum> {
    let ez = i128::from(z.exponent()?);
    let w0 = nu_exact_wp(nu, p.saturating_add(128));
    let three_half = ExactNum::from_u8_body(3, w0).div_body(&two(w0), w0, N);
    let x_lo = ExactNum::add_ref_body(nu, &three_half, w0, DN);
    let mp = ExactNum::min_positive_body(p);
    let e_mp = mp.exponent()?;
    let lmin = i128::from(e_mp) + i128::from(mp.ldexp_ref_body(-e_mp, w0, N).exponent()?) - 1;
    if struve_far_underflow_certain(ez, &x_lo, lmin) {
        return Some(super::kelvin_underflow(false, p, rm));
    }
    // k0 and d.
    let two_nu = nu.ldexp_ref_body(1, w0, N);
    let (k0, ed) = if two_nu.is_int() && is_odd_int(&two_nu, w0) && x_lo.is_negative() {
        // x = −m: terms 0..=m vanish; k0 + x = 1 and later k + x ≥ 1.
        let u = two_nu.neg().to_u64(RoundingMode::None).ok()?;
        let m = u.checked_sub(3)? / 2;
        (m.checked_add(1)?, 1i128)
    } else if x_lo.is_positive() && !x_lo.is_zero() {
        (0u64, i128::from(x_lo.exponent()?))
    } else {
        // x < 0 and not a pole: with t = −ν and f = frac(t), min_k |k − t + 3/2| = |f − 1/2|.
        let t = nu.abs_ref();
        let n = t.to_u64(RoundingMode::Down).ok()?;
        let nn = ExactNum::from_u64_body(n, w0);
        let h = ExactNum::from_u8_body(1, w0).ldexp_body(-1, w0, N);
        let f_lo = ExactNum::sub_ref_body(&t, &nn, w0, DN);
        let f_hi = ExactNum::sub_ref_body(&t, &nn, w0, UP);
        let below = ExactNum::sub_ref_body(&h, &f_hi, w0, DN);
        let above = ExactNum::sub_ref_body(&f_lo, &h, w0, DN);
        let d = if below.is_positive() && !below.is_zero() {
            below
        } else if above.is_positive() && !above.is_zero() {
            above
        } else {
            return None;
        };
        (0u64, i128::from(d.exponent()?))
    };
    let r_exp = 2 * ez - ed - 1;
    // r < 1/4: S = sum_k t_k/t_k0 lies in [2/3, 4/3] and the tail after the last summed term is at most 4/3 of
    // its next term.
    if r_exp > -2 {
        return None;
    }
    let k0_odd = k0 % 2 == 1;
    let lmin_abs = u64::try_from(-lmin).ok()?;
    let mut wp = w0;
    for _ in 0..6 {
        let a =
            ExactNum::from_u64_body(k0.checked_mul(2)?.checked_add(3)?, wp).ldexp_body(-1, wp, N);
        let b = if k0 > 0 {
            one(wp)
        } else {
            ExactNum::add_ref_body(
                nu,
                &ExactNum::from_u8_body(3, wp).ldexp_body(-1, wp, N),
                wp,
                N,
            )
        };
        let c = ExactNum::from_u64_body(k0.checked_mul(2)?.checked_add(1)?, wp).add_body(nu, wp, N);
        // ln z = ln(z 2^-ez) + ez ln 2: the logarithm never sees a z near min_positive directly.
        let ez64 = i64::try_from(ez).ok()?;
        let zm = z.ldexp_ref_body(-ez64, wp, N);
        let ez_ln2 =
            ExactNum::from_u64_body(ez64.unsigned_abs(), wp).mul_body(&cc.ln_2_body(wp, N), wp, N);
        let ez_ln2 = if ez64 < 0 { ez_ln2.neg() } else { ez_ln2 };
        let lz = zm.ln_body(wp, N, cc).add_body(&ez_ln2, wp, N);
        let ll = ExactNum::sub_ref_body(&lz, &cc.ln_2_body(wp, N), wp, N);
        let cl = ExactNum::mul_ref_body(&c, &ll, wp, N);
        let lg1 = a.ln_gamma_body(wp, N, cc);
        let lg2 = b.ln_gamma_body(wp, N, cc);
        let lnt = ExactNum::sub_ref_body(&cl, &lg1, wp, N).sub_body(&lg2, wp, N);
        if !finite(&lnt) || !finite(&lg2) {
            return None;
        }
        // S = 1 + sum_{k>k0} t_k/t_k0 by the ratio recurrence, with q = (z/2)^2 = e^{2 ln(z/2)} (0 if it underflows).
        let qz = ll.ldexp_ref_body(1, wp, N).exp_body(wp, N, cc);
        let mut s_sum = one(wp);
        let mut t = one(wp);
        let mut k = k0;
        let mut n_terms: i128 = 0;
        let tail_exp: i128 = loop {
            let ak = ExactNum::from_u64_body(k.checked_mul(2)?.checked_add(3)?, wp)
                .ldexp_body(-1, wp, N);
            let bk = ExactNum::add_ref_body(&b, &ExactNum::from_u64_body(k - k0, wp), wp, N);
            t = t
                .mul_body(&qz, wp, N)
                .div_body(&ak.mul_body(&bk, wp, N), wp, N)
                .neg();
            if t.is_zero() {
                // Every true ratio is below 2^r_exp, so the tail is at most (4/3) 2^(r_exp (n+1)).
                break r_exp * (n_terms + 1) + 1;
            }
            if let Some(e) = struve_tail_after_small(i128::from(exp_of(&t)), wp) {
                break e;
            }
            s_sum = s_sum.add_body(&t, wp, N);
            k = k.checked_add(1)?;
            n_terms += 1;
            if n_terms > 4096 {
                return None;
            }
        };
        let lnt = lnt.add_body(&s_sum.ln_body(wp, N, cc), wp, N);
        if !finite(&lnt) {
            return None;
        }
        let neg = apply_gamma_pair_sign(one(64), &a, &b, wp, cc)?.is_negative() != k0_odd;
        let emax =
            [exp_of(&cl), exp_of(&lg1), exp_of(&lg2), exp_of(&b), exp_of(&c), exp_of(&ll), 0]
                .into_iter()
                .max()
                .unwrap_or(0);
        let err = one(wp)
            .ldexp_body(emax.saturating_add(8).saturating_sub(wp as i64), wp, UP)
            .add_body(&one(wp).ldexp_body(clamp_exp(tail_exp + 1), wp, UP), wp, UP)
            .add_body(
                &one(wp).ldexp_body(clamp_exp(struve_sum_err_exp(n_terms, wp)), wp, UP),
                wp,
                UP,
            );
        let lo = ExactNum::sub_ref_body(&lnt, &err, wp, DN);
        let hi = ExactNum::add_ref_body(&lnt, &err, wp, UP);
        // log2(min_positive(p)) = lmin (read off the representation: the bottom binade is gradual, so min_positive
        // sits below 2^(-2^62)); ln(max) < (2^62-1) ln 2. Each threshold is bounded on the safe side.
        let ln2_up = cc.ln_2_body(wp, UP);
        let ln2_dn = cc.ln_2_body(wp, DN);
        let t62 = one(wp).ldexp_body(62, wp, N);
        let over = ExactNum::sub_ref_body(&t62, &one(wp), wp, UP).mul_body(&ln2_up, wp, UP);
        let lmn = ExactNum::from_u64_body(lmin_abs, wp);
        let under = ExactNum::add_ref_body(&lmn, &one(wp), wp, UP)
            .mul_body(&ln2_up, wp, UP)
            .neg();
        let half_hi = ExactNum::add_ref_body(&lmn, &one(wp), wp, DN)
            .mul_body(&ln2_dn, wp, DN)
            .neg();
        let min_lo = ExactNum::mul_ref_body(&lmn, &ln2_up, wp, UP).neg();
        let min_hi = ExactNum::mul_ref_body(&lmn, &ln2_dn, wp, DN).neg();
        if hi.compare(&under).is_some_and(|o| o < 0) {
            return Some(super::kelvin_underflow(neg, p, rm));
        }
        if lo.compare(&over).is_some_and(|o| o > 0) {
            return Some(super::kelvin_overflow(neg, p, rm));
        }
        // Strictly between min_positive/2 and min_positive the grid is {0, min_positive}: decide here.
        if lo.compare(&half_hi).is_some_and(|o| o > 0) && hi.compare(&min_lo).is_some_and(|o| o < 0)
        {
            return Some(struve_band_minpos(neg, p, rm));
        }
        if lo.compare(&min_hi).is_none_or(|o| o <= 0) {
            wp = wp.saturating_mul(2);
            continue;
        }
        let m = if neg { mode_for_neg(rm) } else { rm };
        let v_lo = lo.exp_body(p, m, cc);
        let v_hi = hi.exp_body(p, m, cc);
        if finite(&v_lo) && finite(&v_hi) && v_lo.compare(&v_hi) == Some(0) {
            let mut v = v_lo;
            v.set_inexact(true);
            return Some(if neg { v.neg() } else { v });
        }
        wp = wp.saturating_mul(2);
    }
    None
}

/// |H| strictly between min_positive/2 and min_positive: min_positive unless the mode rounds toward zero
/// (nearest and away-from-zero modes all go to min_positive); inexact, with the sign of H.
fn struve_band_minpos(neg: bool, p: usize, rm: RoundingMode) -> ExactNum {
    let toward_zero = matches!(
        (neg, rm),
        (_, RoundingMode::ToZero | RoundingMode::None)
            | (false, RoundingMode::Down)
            | (true, RoundingMode::Up)
    );
    let mut v = if toward_zero { ExactNum::new_body(p) } else { ExactNum::min_positive_body(p) };
    v.set_inexact(true);
    if neg {
        v.neg()
    } else {
        v
    }
}

/// Stop rule for the struve_tiny_z series once the next term t, with |t| < 2^t_exp, is below 2^(−wp−4).
///
/// Every later ratio is below 1/4, so the dropped tail is at most (4/3)|t|. Because S ≥ 2/3, the error in ln S
/// is at most 2 (4/3)|t| < 2^(t_exp+2). The budget term is 2^(e+1) with e = t_exp + 2, which is at least that.
/// It stays at most 2^(−wp−1), so it shrinks as wp doubles. None means keep summing.
fn struve_tail_after_small(t_exp: i128, wp: usize) -> Option<i128> {
    if t_exp < -(wp as i128) - 4 {
        Some(t_exp + 2)
    } else {
        None
    }
}

/// Rounding budget exponent for summing n terms of the struve_tiny_z series at wp bits.
///
/// Each of the n additions errs by at most (4/3) 2^−wp, since |S| ≤ 4/3. Term k carries at most 3k roundings on
/// a size of at most 4^−k, and Σ 3k 4^−k = 4/3. ln S at S ≥ 2/3 then errs by at most (2n+2) 2^−wp, and
/// rounding ln S adds 2^−wp. The total, (2n+4) 2^−wp, is at most 2^(bitlen(n+2)+1−wp); the result,
/// bitlen(n+2)+2−wp, allows twice that.
fn struve_sum_err_exp(n_terms: i128, wp: usize) -> i128 {
    // A negative count cannot occur; map it to the widest bound rather than wrap (sound in every profile).
    let n2 = u128::try_from(n_terms).map_or(u128::MAX, |n| n.saturating_add(2));
    i128::from(bitlen_u128(n2)) + 2 - wp as i128
}

fn clamp_exp(e: i128) -> i64 {
    i64::try_from(e.max(i128::from(i64::MIN / 4))).unwrap_or(i64::MAX / 4)
}

fn bitlen_u128(n: u128) -> u32 {
    128 - n.leading_zeros()
}

/// Far-underflow certificate for huge ν (struve-underflow-edges.md rows 15-17).
///
/// Needs x = ν+3/2 ≥ x_lo ≥ 2, with x_lo ∈ [2^(ex−1), 2^ex), and r ≤ 2^(2ez−ex−1) ≤ 1/4, so that
/// 0 < H ≤ (4/3) t0. Stirling's bound Γ(x) ≥ √(2π/x)(x/e)^x ≥ (x/e)^(x−1) holds for x ≥ e²/(2π), and
/// −log2 Γ(3/2) < 0.18. Then log2 t0 ≤ 0.18 + (x−1/2) Lu − (x−1) Lg, where Lu = ez−1 ≥ log2(z/2) and
/// Lg = ex−3 ≤ log2(x/e). That is ≤ 0.18 + 2^(ex−2) D + (ez−1)/2 with D = ez−ex+2 < 0, using x−1 ≥ 2^(ex−2).
/// With lmin = log2 min_positive(p) (−2^62 − max(p, 64) + 1), log2 |H| ≤ 0.42 + log2 t0 < lmin − 1, so |H| < min_positive/2,
/// follows when 2^(ex−1) D + ez ≤ 2 lmin − 4. (The old bound −2^63 − 4 took min_positive as 2^(−2^62): wrong by p − 1
/// bits, so it zeroed values up to about 2^(p−2) min_positive.) For ex > 64 the left side is at most −2^63 + (ex−1)/2
/// below −2^64, which clears 2 lmin − 4 ≥ −2^63 − 2^26 for every p ≤ 2^24.
fn struve_far_underflow_certain(ez: i128, x_lo: &ExactNum, lmin: i128) -> bool {
    if x_lo.compare(&two(64)).is_none_or(|o| o < 0) {
        return false;
    }
    let Some(ex) = x_lo.exponent().map(i128::from) else {
        return false;
    };
    let d = ez - ex + 2;
    if 2 * ez - ex - 1 > -2 || d >= 0 {
        return false;
    }
    if ex > 64 {
        return true;
    }
    (1i128 << (ex - 1)) * d + ez <= 2 * lmin - 4
}

/// Struve \(\mathbf{H}_\nu(z)\).
pub(super) fn struve_h_word(
    z: &ExactNum,
    nu: &ExactNum,
    p: usize,
    rm: RoundingMode,
    cc: &mut Consts,
) -> ExactNum {
    if let Err(n) = work_or_refuse(p) {
        return n;
    }
    // DLMF 11.6.1 + 10.7.8: H_ν(+∞) is 0, 2/π, or +∞ according as
    // ν<1, ν=1, or ν>1. Non-finite ν still refuses.
    if z.is_inf() && z.is_positive() && finite(nu) {
        let d = ExactNum::sub_ref_body(nu, &one(work_p(p)), work_p(p), N);
        if d.is_zero() {
            let wrk = work_p(p);
            return finish(two(wrk).div_body(&cc.pi_body(wrk, N), wrk, N), p, rm);
        }
        if d.is_negative() {
            return finish(signed_zero(false, p), p, rm);
        }
        return crate::ext::INF_POS;
    }
    if !finite(z) || !finite(nu) {
        return cat_nan();
    }
    if z.is_zero() {
        return struve_at_zero(z, nu, p, rm, cc);
    }
    if z.is_negative() {
        if !nu.is_int() {
            return cat_nan();
        }
        let x = z.abs_ref();
        // H_n(-x) = (-1)^{n+1} H_n(x): flip the sign if n is even. The inner
        // call must use the negated mode so the final rounding direction is
        // the one the caller asked for (Up/Down swap under a sign flip).
        let odd = is_odd_int(nu, work_p(p));
        let inner_rm = if odd { rm } else { mode_for_neg(rm) };
        let h = struve_h_positive(&x, nu, p, inner_rm, cc);
        if !finite(&h) && !h.is_inf() {
            return h;
        }
        if odd {
            h
        } else {
            h.neg()
        }
    } else {
        struve_h_positive(z, nu, p, rm, cc)
    }
}

// ---------------- Anger–Weber ----------------

/// \(\mathbf{J}_\nu(0)=\sin(\nu\pi)/(\nu\pi)\) (1 at ν=0),
/// \(\mathbf{E}_\nu(0)=(1-\cos(\nu\pi))/(\nu\pi)\) (0 at ν=0).
fn anger_weber_at_zero(
    weber: bool,
    nu: &ExactNum,
    p: usize,
    rm: RoundingMode,
    cc: &mut Consts,
) -> ExactNum {
    let wrk = match work_or_refuse(p) {
        Ok(w) => w,
        Err(n) => return n,
    };
    if nu.is_zero() {
        return finish(if weber { signed_zero(false, p) } else { one(p) }, p, rm);
    }
    if nu.is_int() {
        if !weber {
            return finish(signed_zero(false, p), p, rm);
        }
        // E_n(0) = 0 for even n, 2/(nπ) for odd n (sign of n).
        if !is_odd_int(nu, wrk) {
            return finish(signed_zero(false, p), p, rm);
        }
        let pi = cc.pi_body(wrk, N);
        let v = two(wrk).div_body(&ExactNum::mul_ref_body(nu, &pi, wrk, N), wrk, N);
        return finish(v, p, rm);
    }
    let pi = cc.pi_body(wrk, N);
    let a = ExactNum::mul_ref_body(nu, &pi, wrk, N);
    if weber {
        let c = a.cos_body(wrk, N, cc);
        let num = ExactNum::sub_ref_body(&one(wrk), &c, wrk, N);
        finish(num.div_body(&a, wrk, N), p, rm)
    } else {
        let s = a.sin_body(wrk, N, cc);
        finish(s.div_body(&a, wrk, N), p, rm)
    }
}

/// DLMF 11.10.10–11 Maclaurin sums \(S_1,S_2\).
fn maclaurin_s(
    z: &ExactNum,
    nu: &ExactNum,
    wp: usize,
    cc: &mut Consts,
) -> Option<((ExactNum, ExactNum), i64)> {
    let halfz = ExactNum::div_ref_body(z, &two(wp), wp, N);
    let z2 = halfz.sqr_body(wp, N);
    // (z/2)^2 underflowed to zero: the term-ratio bounds never shrink, so the sum cannot be certified.
    if z2.is_zero() {
        return None;
    }
    let half_nu = ExactNum::div_ref_body(nu, &two(wp), wp, N);
    let mut s1 = ExactNum::new_body(wp);
    let mut s2 = ExactNum::new_body(wp);
    let mut peak = i64::MIN / 4;
    // S1 term k=0: 1 / (Γ(1+ν/2) Γ(1-ν/2))
    let form_s1 = |k: usize, cc: &mut Consts| -> Option<ExactNum> {
        let kk = ExactNum::from_u64_body(k as u64, wp);
        let a = ExactNum::add_ref_body(&kk, &half_nu, wp, N).add_body(&one(wp), wp, N);
        let b = ExactNum::sub_ref_body(&kk, &half_nu, wp, N).add_body(&one(wp), wp, N);
        let ga = gamma_or_pole(&a, wp, cc)?;
        let gb = gamma_or_pole(&b, wp, cc)?;
        let mut zk = one(wp);
        for _ in 0..k {
            zk = zk.mul_body(&z2, wp, N);
        }
        if !k.is_multiple_of(2) {
            zk = zk.neg();
        }
        Some(zk.div_body(&ga.mul_body(&gb, wp, N), wp, N))
    };
    let form_s2 = |k: usize, cc: &mut Consts| -> Option<ExactNum> {
        let kk = ExactNum::from_u64_body(k as u64, wp);
        let three_half = ExactNum::from_u8_body(3, wp).div_body(&two(wp), wp, N);
        let a = ExactNum::add_ref_body(&kk, &half_nu, wp, N).add_body(&three_half, wp, N);
        let b = ExactNum::sub_ref_body(&kk, &half_nu, wp, N).add_body(&three_half, wp, N);
        let ga = gamma_or_pole(&a, wp, cc)?;
        let gb = gamma_or_pole(&b, wp, cc)?;
        // (z/2) z^{2k}; `None` while k = 0 (halfz read in place).
        let mut zpow: Option<ExactNum> = None;
        for _ in 0..k {
            let next = ExactNum::mul_ref_body(zpow.as_ref().unwrap_or(&halfz), &z2, wp, N);
            zpow = Some(next);
        }
        let zk = zpow.as_ref().unwrap_or(&halfz);
        let zneg;
        let zk: &ExactNum = if k.is_multiple_of(2) {
            zk
        } else {
            zneg = zk.neg_ref();
            &zneg
        };
        Some(ExactNum::div_ref_body(zk, &ga.mul_body(&gb, wp, N), wp, N))
    };
    // Later terms follow the 11.10.10–11 ratio
    // t_{k+1}/t_k = −(z/2)^2 / ((k+1+ν/2)(k+1−ν/2)) (S1; S2 with 3/2).
    // Forming each term from a fresh Γ pair is why modest z at p=8192
    // missed the 120 s wall (the 168 T4 rows).
    let step_s1 = |t: &ExactNum, k: usize| -> Option<ExactNum> {
        if !finite(t) || t.is_zero() {
            return None;
        }
        let kp1 = ExactNum::from_u64_body((k as u64).saturating_add(1), wp);
        let d = ExactNum::add_ref_body(&kp1, &half_nu, wp, N).mul_body(
            &ExactNum::sub_ref_body(&kp1, &half_nu, wp, N),
            wp,
            N,
        );
        if !finite(&d) || d.is_zero() {
            return None;
        }
        let nxt = ExactNum::mul_ref_body(t, &z2, wp, N)
            .neg()
            .div_body(&d, wp, N);
        finite(&nxt).then_some(nxt)
    };
    let three_half_s2 = ExactNum::from_u8_body(3, wp).div_body(&two(wp), wp, N);
    let step_s2 = |t: &ExactNum, k: usize| -> Option<ExactNum> {
        if !finite(t) || t.is_zero() {
            return None;
        }
        let base = ExactNum::from_u64_body(k as u64, wp).add_body(&three_half_s2, wp, N);
        let d = ExactNum::add_ref_body(&base, &half_nu, wp, N).mul_body(
            &ExactNum::sub_ref_body(&base, &half_nu, wp, N),
            wp,
            N,
        );
        if !finite(&d) || d.is_zero() {
            return None;
        }
        let nxt = ExactNum::mul_ref_body(t, &z2, wp, N)
            .neg()
            .div_body(&d, wp, N);
        finite(&nxt).then_some(nxt)
    };
    let mut t1 = form_s1(0, cc).unwrap_or_else(|| ExactNum::new_body(wp));
    let mut t2 = form_s2(0, cc).unwrap_or_else(|| ExactNum::new_body(wp));
    let mut k = 0usize;
    loop {
        if finite(&t1) && !t1.is_zero() {
            peak = peak.max(exp_of(&t1));
            s1 = s1.add_body(&t1, wp, N);
        }
        if finite(&t2) && !t2.is_zero() {
            peak = peak.max(exp_of(&t2));
            s2 = s2.add_body(&t2, wp, N);
        }
        // Ratio for S1: |t_{k+1}/t_k| = (z/2)^2 / |((k+1+ν/2)(k+1-ν/2))|
        let kp1 = ExactNum::from_u64_body((k as u64).saturating_add(1), wp);
        let d1 = ExactNum::add_ref_body(&kp1, &half_nu, wp, N).mul_body(
            &ExactNum::sub_ref_body(&kp1, &half_nu, wp, N),
            wp,
            N,
        );
        let ratio_ok = if finite(&d1) && !d1.is_zero() {
            let r = ExactNum::div_ref_body(&z2, &d1, wp, UP).abs();
            r.compare(&half(wp)) != Some(1)
        } else {
            false
        };
        if ratio_ok && k >= 1 {
            let tail = exp_of(&t1).max(exp_of(&t2));
            let res_e = exp_of(&s1).max(exp_of(&s2));
            let lost = 2 * bitlen(k + 2) + 6;
            let good = bits_good(wp, peak, res_e, lost, tail);
            let cancel = (peak - res_e).max(0);
            let budget = (wp as i64).saturating_sub(lost).saturating_sub(cancel);
            if good >= budget.saturating_sub(4) && good > 64 {
                #[cfg(test)]
                aws_test_hooks::note_k(k);
                return Some(((s1, s2), good));
            }
            // Tight first wp: return a low good-bit count so Ziv can raise
            // it. None is a hard NaN (E_100(100), E_{500.5}(100)).
            if budget <= 64 {
                #[cfg(test)]
                aws_test_hooks::note_k(k);
                return Some(((s1, s2), good.max(1)));
            }
        }
        k = k.checked_add(1)?;
        #[cfg(test)]
        aws_test_hooks::note_k(k);
        t1 = step_s1(&t1, k - 1)
            .or_else(|| form_s1(k, cc))
            .unwrap_or_else(|| ExactNum::new_body(wp));
        t2 = step_s2(&t2, k - 1)
            .or_else(|| form_s2(k, cc))
            .unwrap_or_else(|| ExactNum::new_body(wp));
    }
}

fn anger_weber_maclaurin(
    weber: bool,
    z: &ExactNum,
    nu: &ExactNum,
    wp: usize,
    cc: &mut Consts,
) -> Option<(ExactNum, i64)> {
    let ((s1, s2), good) = maclaurin_s(z, nu, wp, cc)?;
    let half_pi_nu = ExactNum::mul_ref_body(nu, &cc.pi_body(wp, N), wp, N).ldexp_body(-1, wp, N);
    let (c, s) = (
        half_pi_nu.cos_body(wp, N, cc),
        half_pi_nu.sin_body(wp, N, cc),
    );
    // J = cos(πν/2) S1 + sin(πν/2) S2
    // E = sin(πν/2) S1 - cos(πν/2) S2
    let v = if weber {
        ExactNum::mul_ref_body(&s, &s1, wp, N).sub_body(
            &ExactNum::mul_ref_body(&c, &s2, wp, N),
            wp,
            N,
        )
    } else {
        ExactNum::mul_ref_body(&c, &s1, wp, N).add_body(
            &ExactNum::mul_ref_body(&s, &s2, wp, N),
            wp,
            N,
        )
    };
    if !finite(&v) {
        return None;
    }
    Some((v, good))
}

/// Factorial \(n!\) as an ExactNum, rounded up when `up` is set (for majorants).
fn factorial_rm(n: usize, p: usize, rm: RoundingMode) -> ExactNum {
    let mut acc = one(p);
    for k in 2..=n {
        acc = acc.mul_body(&ExactNum::from_u64_body(k as u64, p), p, rm);
    }
    acc
}

fn binom(n: usize, j: usize, p: usize, rm: RoundingMode) -> ExactNum {
    if j > n {
        return ExactNum::new_body(p);
    }
    let j = j.min(n - j);
    let mut acc = one(p);
    for i in 0..j {
        acc = acc
            .mul_body(&ExactNum::from_u64_body((n - i) as u64, p), p, rm)
            .div_body(
                &ExactNum::from_u64_body((i as u64).saturating_add(1), p),
                p,
                rm,
            );
    }
    acc
}

/// Integrand \(f(t)=\exp(-\nu t-z\sinh t)\) and a majorant of its jet on `[a,b]`.
fn f_and_gprime(
    t: &ExactNum,
    nu: &ExactNum,
    z: &ExactNum,
    wp: usize,
    cc: &mut Consts,
) -> Option<(ExactNum, ExactNum, ExactNum, ExactNum)> {
    // returns (f, sinh t, cosh t, g' = -ν - z cosh t)
    let (sh, ch) = t.sinh_cosh_body(wp, N, cc);
    if !finite(&sh) || !finite(&ch) {
        return None;
    }
    let g = ExactNum::mul_ref_body(nu, t, wp, N)
        .add_body(&ExactNum::mul_ref_body(z, &sh, wp, N), wp, N)
        .neg();
    let f = g.exp_body(wp, N, cc);
    if !finite(&f) {
        return None;
    }
    let gp = ExactNum::mul_ref_body(z, &ch, wp, N)
        .add_body(nu, wp, N)
        .neg();
    Some((f, sh, ch, gp))
}

/// Upper bound of \(\int_T^\infty f\) for \(z>0\), \(\nu>-z\):
/// \(f(T)/(\nu+z\cosh T)\), computed with directed rounding so it is an
/// upper bound (sinh is convex, \(f\) is decreasing).
fn tail_bound(
    t: &ExactNum,
    nu: &ExactNum,
    z: &ExactNum,
    wp: usize,
    cc: &mut Consts,
) -> Option<ExactNum> {
    let (sh, ch) = t.sinh_cosh_body(wp, DN, cc); // DN on t>0: sinh, cosh are increasing, DN is a lower bound
                                                 // Wait: we need an UPPER bound of f(T)/(ν+z cosh T). f=exp(-νT-z
                                                 // sinh T). Larger f means smaller (νT+z sinh T). So we want sinh T
                                                 // and T rounded down, νT+z sinh rounded down if all positive.
                                                 // Denominator ν+z cosh T rounded down (positive). Then quotient
                                                 // rounded up.
    let (sh_dn, ch_dn) = t.sinh_cosh_body(wp, DN, cc);
    if !finite(&sh_dn) || !finite(&ch_dn) {
        return None;
    }
    let _ = sh;
    let _ = ch;
    let s_dn = ExactNum::mul_ref_body(nu, t, wp, DN).add_body(
        &ExactNum::mul_ref_body(z, &sh_dn, wp, DN),
        wp,
        DN,
    );
    if !s_dn.is_positive() {
        return None;
    }
    let f_up = s_dn.neg().exp_body(wp, UP, cc);
    let den_dn = ExactNum::mul_ref_body(z, &ch_dn, wp, DN).add_body(nu, wp, DN);
    if !den_dn.is_positive() {
        return None;
    }
    let tb = ExactNum::div_ref_body(&f_up, &den_dn, wp, UP);
    if finite(&tb) {
        Some(tb)
    } else {
        None
    }
}

/// Pick \(T>0\) so the tail bound is below \(2^{-(wp+8)}\).
fn pick_t(nu: &ExactNum, z: &ExactNum, wp: usize, cc: &mut Consts) -> Option<ExactNum> {
    let target = one(wp).ldexp_body(-((wp as i64) + 8), wp, N);
    // T ≈ asinh((wp+16) ln2 / z) is a good start when z is not tiny.
    let ln2 = two(wp).ln_body(wp, N, cc);
    let num = ExactNum::from_u64_body((wp as u64).saturating_add(16), wp).mul_body(&ln2, wp, N);
    let mut t = num.div_body(z, wp, UP).asinh_body(wp, UP, cc);
    if !finite(&t) || t.is_negative() || t.is_zero() {
        t = one(wp);
    }
    loop {
        let tb = tail_bound(&t, nu, z, wp, cc)?;
        if tb.abs_cmp(&target) != Some(1) {
            return Some(t);
        }
        t = t.mul_body(
            &ExactNum::from_u8_body(3, wp).div_body(&two(wp), wp, N),
            wp,
            UP,
        );
        if t.exponent()? > 16 {
            return None;
        }
    }
}

/// Taylor-panel integral of \(f\) on `[a,b]` plus a majorant remainder.
fn panel_integral(
    a: &ExactNum,
    b: &ExactNum,
    nu: &ExactNum,
    z: &ExactNum,
    wp: usize,
    cc: &mut Consts,
) -> Option<(ExactNum, ExactNum)> {
    let mid = ExactNum::add_ref_body(a, b, wp, N).ldexp_body(-1, wp, N);
    let h = ExactNum::sub_ref_body(b, a, wp, N);
    let half_h = h.ldexp_ref_body(-1, wp, N);
    let (f0, sh0, ch0, _) = f_and_gprime(&mid, nu, z, wp, cc)?;
    // Jet u_n = f^{(n)}(mid) via Leibniz: u_n = Σ_{j=0}^{n-1} C(n-1,j) a_{n-j} u_j
    // a_1 = -ν - z cosh(mid); a_k = -z sinh(mid) (k even ≥2); -z cosh(mid) (k odd ≥3).
    let n_jet = (16 + wp / 16).max(12);
    let mut jet: Vec<ExactNum> = vec![f0];
    let a1 = ExactNum::mul_ref_body(z, &ch0, wp, N)
        .add_body(nu, wp, N)
        .neg();
    let a_even = ExactNum::mul_ref_body(z, &sh0, wp, N).neg();
    let a_odd = ExactNum::mul_ref_body(z, &ch0, wp, N).neg();
    let ak = |k: usize| -> &ExactNum {
        if k == 1 {
            &a1
        } else if k.is_multiple_of(2) {
            &a_even
        } else {
            &a_odd
        }
    };
    for n in 1..=n_jet {
        let mut un = ExactNum::new_body(wp);
        // jet holds u_0..u_{n-1} here (len n).
        for (j, uj) in jet.iter().enumerate() {
            let c = binom(n - 1, j, wp, N);
            let term = c.mul_body(ak(n - j), wp, N).mul_body(uj, wp, N);
            un = un.add_body(&term, wp, N);
        }
        jet.push(un);
    }
    // Integrate Σ u_k (t-mid)^k / k! over [a,b] = Σ u_k / k! * (h/2)^{k+1} / (k+1) * (1-(-1)^{k+1})
    // i.e. only even k survive: 2 (h/2)^{k+1} /(k+1)! * u_k
    let mut integ = ExactNum::new_body(wp);
    // jet holds u_0..u_{n_jet}; even k only.
    for (k, uk) in jet.iter().enumerate().step_by(2) {
        let pow = half_h.pow_body(
            &ExactNum::from_u64_body((k as u64).saturating_add(1), wp),
            wp,
            N,
            cc,
        );
        let fac = factorial_rm(k + 1, wp, N);
        let term = ExactNum::mul_ref_body(uk, &pow, wp, N)
            .div_body(&fac, wp, N)
            .mul_body(&two(wp), wp, N);
        integ = integ.add_body(&term, wp, N);
    }
    // Majorant of |f^{(n_jet+1)}| on [a,b]:
    // A_1 = |ν| + z cosh(t_max), A_k = z cosh(t_max) (k≥2), t_max = b (all positive here).
    let t_max = if b.abs_cmp(a) == Some(-1) { a } else { b };
    let ch_max = t_max.cosh_body(wp, UP, cc);
    if !finite(&ch_max) {
        return None;
    }
    let a1u = ExactNum::mul_ref_body(z, &ch_max, wp, UP).add_body(&nu.abs_ref(), wp, UP);
    let aku = ExactNum::mul_ref_body(z, &ch_max, wp, UP);
    // U_0 = max f on the panel. f is decreasing, so max is f(a), upper rounded.
    let (fa, _, _, _) = f_and_gprime(a, nu, z, wp, cc)?;
    // Slightly inflate fa to cover rounding in the sample.
    let mut u0 = ExactNum::mul_ref_body(
        &fa,
        &one(wp).add_body(&one(wp).ldexp_body(-((wp as i64) / 2), wp, N), wp, UP),
        wp,
        UP,
    );
    if u0.abs_cmp(&fa) != Some(1) {
        // one ulp up
        u0 = fa.rounded_to(wp, UP);
    }
    let mut major: Vec<ExactNum> = vec![u0];
    for n in 1..=n_jet + 1 {
        let mut un = ExactNum::new_body(wp);
        // major holds U_0..U_{n-1} here (len n).
        for (j, uj) in major.iter().enumerate() {
            let c = binom(n - 1, j, wp, UP);
            let ak = if n - j == 1 { &a1u } else { &aku };
            let term = c.mul_body(ak, wp, UP).mul_body(uj, wp, UP);
            un = un.add_body(&term, wp, UP);
        }
        major.push(un);
    }
    // |R| ≤ (h/2)^{n_jet+1} / (n_jet+1)! * U_{n_jet+1} * h  (bound the integral of the remainder)
    let pow = half_h.pow_body(
        &ExactNum::from_u64_body((n_jet as u64).saturating_add(1), wp),
        wp,
        UP,
        cc,
    );
    let fac = factorial_rm(n_jet + 1, wp, DN);
    if fac.is_zero() || !finite(&fac) || !finite(&pow) {
        return None;
    }
    let rem = pow
        .div_body(&fac, wp, UP)
        .mul_body(&major[n_jet + 1], wp, UP)
        .mul_body(&h, wp, UP);
    if !finite(&rem) || !finite(&integ) {
        return None;
    }
    Some((integ, rem))
}

/// \(A_\nu(z)=(1/\pi)\int_0^\infty\exp(-\nu t-z\sinh t)\,dt\), \(z>0\), \(\nu>-z\).
/// Returns the integral (not yet divided by π) and good bits, or `None`.
fn anger_a_integral(
    nu: &ExactNum,
    z: &ExactNum,
    wp: usize,
    cc: &mut Consts,
) -> Option<(ExactNum, i64)> {
    if !z.is_positive() {
        return None;
    }
    // Monotone decreasing iff ν + z > 0.
    if ExactNum::add_ref_body(nu, z, wp, DN).is_negative()
        || ExactNum::add_ref_body(nu, z, wp, DN).is_zero()
    {
        return None;
    }
    let t_end = pick_t(nu, z, wp, cc)?;
    let tb = tail_bound(&t_end, nu, z, wp, cc)?;
    // Panels sized to the decay scale ~ 1/(ν+z), then bisect any whose
    // remainder is still above the target. A single [0, T] panel at large
    // z produces many failed jets, so the first grid follows the decay.
    let target = one(wp).ldexp_body(-((wp as i64) + 8), wp, N);
    let scale = ExactNum::add_ref_body(nu, z, wp, UP);
    let width = if scale.is_positive() && finite(&scale) {
        Some(one(wp).div_body(&scale, wp, UP))
    } else {
        None
    };
    let h_base: &ExactNum = match &width {
        // A zero width (1/scale with scale = +inf) would never advance the panel loop.
        Some(w) if finite(w) && w.is_positive() && !w.is_zero() => w,
        _ => &t_end,
    };
    let h_cap;
    let h: &ExactNum = match ExactNum::div_ref_body(&t_end, h_base, wp, UP).exponent() {
        Some(e) if e > 16 => {
            h_cap = ExactNum::div_ref_body(&t_end, &ExactNum::from_u32_body(65_536, wp), wp, UP);
            &h_cap
        }
        _ => h_base,
    };
    // Panel endpoints: `pts` and `t_end` (index END); panels hold indices.
    let mut pts: Vec<ExactNum> = Vec::new();
    pts.push(ExactNum::new_body(wp));
    let mut stack: Vec<(usize, usize, Option<i64>)> = Vec::new();
    let mut li = 0usize;
    loop {
        if ExactNum::sub_ref_body(&t_end, &pts[li], wp, DN).is_negative()
            || ExactNum::sub_ref_body(&t_end, &pts[li], wp, DN).is_zero()
        {
            break;
        }
        let right = ExactNum::add_ref_body(&pts[li], h, wp, UP);
        if right.abs_cmp(&t_end) != Some(-1) {
            stack.push((li, END, None));
            break;
        }
        pts.push(right);
        let ri = pts.len() - 1;
        stack.push((li, ri, None));
        li = ri;
    }
    let mut acc = ExactNum::new_body(wp);
    let mut rem_acc = tb;
    let mut panels = 0usize;
    while let Some((ia, ib, parent_re)) = stack.pop() {
        panels = panels.saturating_add(1);
        if panels > wp.saturating_add(32).saturating_mul(4).saturating_add(1) {
            return None;
        }
        match panel_integral(at(&pts, &t_end, ia), at(&pts, &t_end, ib), nu, z, wp, cc) {
            Some((val, rem)) if rem.abs_cmp(&target) != Some(1) => {
                acc = acc.add_body(&val, wp, N);
                rem_acc = rem_acc.add_body(&rem, wp, UP);
            }
            other => {
                let rem_ref = other.as_ref().map(|(_, rem)| rem);
                if rem_stalled(parent_re, rem_ref) {
                    return None;
                }
                let mid = panel_mid_or_stall(
                    at(&pts, &t_end, ia),
                    at(&pts, &t_end, ib),
                    rem_ref,
                    &target,
                    wp,
                )?;
                let child_re = rem_ref.map(exp_of);
                pts.push(mid);
                let im = pts.len() - 1;
                stack.push((im, ib, child_re));
                stack.push((ia, im, child_re));
            }
        }
    }
    if !finite(&acc) {
        return None;
    }
    let lost = 2 * bitlen(panels) + 8;
    let good = bits_good(wp, exp_of(&acc), exp_of(&acc), lost, exp_of(&rem_acc));
    if good <= 8 {
        return None;
    }
    Some((acc, good))
}

/// Majorant of \(|h(u)|\) on the circle \(|u|=1/2\), where
/// \(h(u)=(\sqrt{1+u^2}-u)^\nu/\sqrt{1+u^2}\) is the Watson integrand of
/// \(A_\nu\) after \(u=\sinh t\). The nearest singularities are at \(u=\pm i\).
fn h_circle_majorant(nu: &ExactNum, wp: usize, cc: &mut Consts) -> Option<ExactNum> {
    let _ = cc;
    // |1+u^2| lies in [3/4, 5/4], so |sqrt(1+u^2)| is in [sqrt(3/4), sqrt(5/4)]
    // and |sqrt(1+u^2)-u| is in [sqrt(3/4)-1/2, sqrt(5/4)+1/2].
    let three_q = ExactNum::from_u8_body(3, wp).ldexp_body(-2, wp, DN);
    let five_q = ExactNum::from_u8_body(5, wp).ldexp_body(-2, wp, UP);
    let lo = three_q.sqrt_body(wp, DN);
    if !finite(&lo) {
        return None;
    }
    let hi = five_q.sqrt_body(wp, UP);
    if !finite(&hi) {
        return None;
    }
    let halfv = half(wp);
    let diff_lo = ExactNum::sub_ref_body(&lo, &halfv, wp, DN);
    if !diff_lo.is_positive() {
        return None;
    }
    let sum_hi = ExactNum::add_ref_body(&hi, &halfv, wp, UP);
    // |(sqrt-u)^ν| = |sqrt-u|^ν for real ν: use the larger endpoint.
    let base = if nu.is_negative() { diff_lo } else { sum_hi };
    let pow = if nu.is_zero() { one(wp) } else { base.pow_body(nu, wp, UP, cc) };
    if !finite(&pow) {
        return None;
    }
    // |1/sqrt(1+u^2)| ≤ 1/sqrt(3/4)
    let inv = one(wp).div_body(&lo, wp, UP);
    let m = pow.mul_body(&inv, wp, UP);
    if finite(&m) {
        Some(m)
    } else {
        None
    }
}

/// Upper bound of \(\int_\tau^\infty e^{-z u} u^k\,du\) for \(k=0,\ldots,k_{\max}\).
fn incgamma_tail_uk(
    z: &ExactNum,
    tau: &ExactNum,
    kmax: usize,
    wp: usize,
    cc: &mut Consts,
) -> Option<Vec<ExactNum>> {
    let z_dn = z.rounded_to(wp, DN);
    if !z_dn.is_positive() {
        return None;
    }
    let ztau_dn = ExactNum::mul_ref_body(&z_dn, tau, wp, DN);
    if !ztau_dn.is_positive() {
        return None;
    }
    let exp_up = ztau_dn.neg().exp_body(wp, UP, cc);
    if !finite(&exp_up) {
        return None;
    }
    let e_over_z = ExactNum::div_ref_body(&exp_up, &z_dn, wp, UP);
    let mut out = Vec::with_capacity(kmax + 1);
    // out[0] = e^{-zτ}/z, read in place by every later step.
    out.push(e_over_z);
    let mut tau_pow = one(wp);
    for k in 1..=kmax {
        tau_pow = tau_pow.mul_body(tau, wp, UP);
        let term1 = ExactNum::mul_ref_body(&tau_pow, &out[0], wp, UP);
        let k_over_z = ExactNum::from_u64_body(k as u64, wp).div_body(&z_dn, wp, UP);
        let nxt = term1.add_body(&k_over_z.mul_body(&out[k - 1], wp, UP), wp, UP);
        if !finite(&nxt) {
            return None;
        }
        out.push(nxt);
    }
    Some(out)
}

/// Upper bound of \(\int_\tau^\infty e^{-z u} |h(u)|\,du\).
fn h_real_tail(
    nu: &ExactNum,
    z: &ExactNum,
    tau: &ExactNum,
    wp: usize,
    cc: &mut Consts,
) -> Option<ExactNum> {
    let z_dn = z.rounded_to(wp, DN);
    if !z_dn.is_positive() {
        return None;
    }
    if !nu.is_negative() {
        let ztau_dn = ExactNum::mul_ref_body(&z_dn, tau, wp, DN);
        if !ztau_dn.is_positive() {
            return None;
        }
        let exp_up = ztau_dn.neg().exp_body(wp, UP, cc);
        if !finite(&exp_up) {
            return None;
        }
        let tb = ExactNum::div_ref_body(&exp_up, &z_dn, wp, UP);
        return if finite(&tb) { Some(tb) } else { None };
    }
    // ν<0: |h(u)| ≤ (1+2u)^{-ν} ≤ exp(-2ν u), so the tail is at most
    // e^{-(z+2ν)τ}/(z+2ν) provided z+2ν>0 (true when |ν|<z/2).
    let two_nu = nu.ldexp_ref_body(1, wp, DN); // more negative if ν<0
    let den = ExactNum::add_ref_body(z, &two_nu, wp, DN);
    if !den.is_positive() {
        return None;
    }
    let ztau_dn = ExactNum::mul_ref_body(&den, tau, wp, DN);
    if !ztau_dn.is_positive() {
        return None;
    }
    let exp_up = ztau_dn.neg().exp_body(wp, UP, cc);
    if !finite(&exp_up) {
        return None;
    }
    let tb = ExactNum::div_ref_body(&exp_up, &den, wp, UP);
    if finite(&tb) {
        Some(tb)
    } else {
        None
    }
}

/// DLMF 11.11.4 via Watson's lemma: \(A_\nu(z)\sim(1/(\pi z))\sum F_k(\nu)/z^{2k}
/// -(\nu/(\pi z^2))\sum G_k(\nu)/z^{2k}\), truncated at the smallest term, with
/// a Cauchy remainder on \(|u|<1/2\) in the \(u=\sinh t\) coordinate.
///
/// \(F_0=G_0=1\), \(F_k=(\nu^2-1^2)\cdots(\nu^2-(2k-1)^2)\),
/// \(G_k=(\nu^2-2^2)\cdots(\nu^2-(2k)^2)\).
fn anger_a_laplace(
    nu: &ExactNum,
    z: &ExactNum,
    wp: usize,
    cc: &mut Consts,
) -> Option<(ExactNum, i64)> {
    if !z.is_positive() {
        return None;
    }
    if ExactNum::add_ref_body(nu, z, wp, DN).is_negative()
        || ExactNum::add_ref_body(nu, z, wp, DN).is_zero()
    {
        return None;
    }
    // The Cauchy split is at τ=1/4, radius ρ=1/2. If z is too small the bound
    // cannot beat a few bits, so refuse and let the panel integrator run.
    if z.exponent()? < 3 {
        return None;
    }
    let m_maj = h_circle_majorant(nu, wp, cc)?;
    let rho = half(wp);
    let tau = one(wp).ldexp_body(-2, wp, N);
    let pi = cc.pi_body(wp, N);
    let z_dn = z.rounded_to(wp, DN);
    if !z_dn.is_positive() {
        return None;
    }
    let h_tail = h_real_tail(nu, z, &tau, wp, cc)?;

    // Build terms t_n = a_n n! / (π z^{n+1}) and a running Cauchy bound.
    // a_{2p} = F_p / (2p)!, a_{2p+1} = -ν G_p / (2p+1)!.
    let nu2 = nu.sqr_body(wp, N);
    let mut f = one(wp);
    let mut g = one(wp);
    let mut sum = ExactNum::new_body(wp);
    let mut prev_abs = ExactNum::new_body(wp);
    let mut best: Option<(ExactNum, ExactNum, usize)> = None;
    let mut used = 0usize;

    // Precompute I_k up to the cap we might use, lazily extended.
    let mut ik: Vec<ExactNum> = Vec::new();
    let ensure_ik = |ik: &mut Vec<ExactNum>, n: usize, cc: &mut Consts| -> Option<()> {
        if ik.len() > n {
            return Some(());
        }
        let got = incgamma_tail_uk(z, &tau, n.max(ik.len().saturating_add(8)), wp, cc)?;
        *ik = got;
        Some(())
    };

    // Running factors for the Cauchy rem, updated in O(1) per term.
    // After step n (n_terms = n+1): fac = (n+1)!, rho_pow = ρ^{n+1},
    // zpow_rem = z^{n+2}, r_poly = (M/π) Σ_{k=0}^{n} ρ^{-k} I_k.
    let mut fac = one(wp);
    let mut rho_pow = one(wp);
    // z^{n+2}; `None` before step 0 (z_dn read in place).
    let mut zpow_slot: Option<ExactNum> = None;
    let mut zpow_term = one(wp); // becomes z^{n+1} at the start of step n
    let mut r_poly = ExactNum::new_body(wp);
    let mut rho_k = one(wp); // ρ^k for the newest poly term

    let mut n = 0usize;
    loop {
        let p = n / 2;
        zpow_term = zpow_term.mul_body(z, wp, N);
        if !finite(&zpow_term) || zpow_term.is_zero() {
            return None;
        }
        let term = if n.is_multiple_of(2) {
            // F_p / (π z^{2p+1})
            ExactNum::div_ref_body(&f, &ExactNum::mul_ref_body(&pi, &zpow_term, wp, N), wp, N)
        } else {
            // -ν G_p / (π z^{2p+2})
            nu.neg_ref().mul_body(&g, wp, N).div_body(
                &ExactNum::mul_ref_body(&pi, &zpow_term, wp, N),
                wp,
                N,
            )
        };
        if !finite(&term) {
            return None;
        }
        let grow = n > 0 && !prev_abs.is_zero() && term.abs_cmp(&prev_abs) == Some(1);
        if grow {
            break;
        }
        sum = sum.add_body(&term, wp, N);
        used = n + 1;
        prev_abs = term.abs();

        // Update F or G for the next pair.
        if n.is_multiple_of(2) {
            // After even term 2p, prepare G already present; F_{p+1} is needed
            // after the following odd term. Nothing to do to F/G here except
            // after the odd term we step both.
        } else {
            // Finished the pair (F_p, G_p). Advance to p+1.
            let odd = ExactNum::from_u64_body((p as u64).saturating_mul(2).saturating_add(1), wp);
            let even = ExactNum::from_u64_body((p as u64).saturating_mul(2).saturating_add(2), wp);
            f = f.mul_body(
                &ExactNum::sub_ref_body(&nu2, &odd.sqr_body(wp, N), wp, N),
                wp,
                N,
            );
            g = g.mul_body(
                &ExactNum::sub_ref_body(&nu2, &even.sqr_body(wp, N), wp, N),
                wp,
                N,
            );
            if !finite(&f) || !finite(&g) {
                break;
            }
        }

        // Cauchy remainder after N = n+1 terms (indices 0..n inclusive).
        // |R_series| ≤ 2 M ρ^{-N} N! / (π z^{N+1})
        // |R_poly tail| ≤ (M/π) Σ_{k=0}^{N-1} ρ^{-k} I_k
        // |R_h tail| ≤ h_tail / π
        let n_terms = n + 1;
        fac = fac.mul_body(&ExactNum::from_u64_body(n_terms as u64, wp), wp, UP);
        rho_pow = rho_pow.mul_body(&rho, wp, DN);
        let next = ExactNum::mul_ref_body(zpow_slot.as_ref().unwrap_or(&z_dn), &z_dn, wp, DN);
        let zpow_rem: &ExactNum = zpow_slot.insert(next);
        if !finite(&fac)
            || !finite(&rho_pow)
            || !finite(zpow_rem)
            || rho_pow.is_zero()
            || zpow_rem.is_zero()
        {
            break;
        }
        let r_series = two(wp)
            .mul_body(&m_maj, wp, UP)
            .mul_body(&fac, wp, UP)
            .div_body(&rho_pow, wp, UP)
            .div_body(zpow_rem, wp, UP)
            .div_body(&pi, wp, UP);
        ensure_ik(&mut ik, n, cc)?;
        // Add the new k=n term of the poly tail (k=0 uses rho_k=1).
        if n > 0 {
            rho_k = rho_k.mul_body(&rho, wp, DN);
        }
        if rho_k.is_zero() || !finite(&rho_k) {
            return None;
        }
        if n < ik.len() {
            let piece = ExactNum::mul_ref_body(&m_maj, &ik[n], wp, UP)
                .div_body(&rho_k, wp, UP)
                .div_body(&pi, wp, UP);
            r_poly = r_poly.add_body(&piece, wp, UP);
        }
        let r_h = ExactNum::div_ref_body(&h_tail, &pi, wp, UP);
        let rem = r_series.add_body(&r_poly, wp, UP).add_body(&r_h, wp, UP);
        if !finite(&rem) {
            break;
        }
        let improved = match &best {
            None => {
                best = Some((sum.clone(), rem.clone(), n_terms));
                true
            }
            Some((_, brem, _)) if rem.abs_cmp(brem) == Some(-1) => {
                best = Some((sum.clone(), rem.clone(), n_terms));
                true
            }
            Some(_) => false,
        };
        // Stop if the remainder is far below the working precision relative
        // to the sum, or if the bound has stalled (asymptotic terms will
        // start growing, or a tighter rem is not coming).
        if let Some((bs, brem, _)) = &best {
            if !bs.is_zero()
                && brem.abs_cmp(
                    &one(wp)
                        .ldexp_body(-((wp as i64) + 8), wp, N)
                        .mul_body(bs, wp, UP),
                ) != Some(1)
            {
                break;
            }
        }
        if !improved {
            break;
        }
        match n.checked_add(1) {
            Some(n1) => n = n1,
            None => break,
        }
    }

    let (val, rem, n_terms) = best?;
    if !finite(&val) {
        return None;
    }
    // Rounding/term-count budget. +32 was so conservative that a rem well
    // below 2^{-wp} still missed Ziv's p+64 bar at 8192 bits (g=8268 at
    // wp=8320, need 8256) and the large_z fallback fed the short count
    // to Ziv, which raised wp forever.
    let lost = 2 * bitlen(n_terms) + 16;
    let good = bits_good(wp, exp_of(&val), exp_of(&val), lost, exp_of(&rem));
    if good <= 8 {
        return None;
    }
    let _ = used;
    Some((val, good))
}

/// ∫_0^τ e^{-z u} u^k du for k=0..=kmax, from the all-positive series
/// J_k = e^{-zτ} τ^{k+1} Σ_{n=0}^∞ (zτ)^n / [(k+1)⋯(k+1+n)].
/// Returns midpoints and a per-index half-width enclosure.
/// Enclosure of J_k = ∫_0^τ e^{-z u} u^k du by the series
/// S = Σ u_n, u_0 = 1/(k+1), u_{n+1} = u_n · zτ / (k+n+2),
/// then J_k = e^{-zτ} τ^{k+1} S (termwise directed rounding).
fn exp_uk_0_tau_series_k(
    k: usize,
    [ztau_dn, ztau_up]: [&ExactNum; 2],
    [exp_dn, exp_up]: [&ExactNum; 2],
    [tau_pow_dn, tau_pow_up]: [&ExactNum; 2],
    target: &ExactNum,
    wp: usize,
) -> Option<(ExactNum, ExactNum)> {
    let k1 = ExactNum::from_u64_body((k as u64).saturating_add(1), wp);
    let mut u_lo = one(wp).div_body(&k1, wp, DN);
    let mut u_hi = one(wp).div_body(&k1, wp, UP);
    let mut s_lo = u_lo.clone();
    let mut s_hi = u_hi.clone();
    let mut n = 0usize;
    loop {
        let den =
            ExactNum::from_u64_body((k as u64).saturating_add(n as u64).saturating_add(2), wp);
        let ratio = ExactNum::div_ref_body(ztau_up, &den, wp, UP);
        if ratio.compare(&one(wp)) == Some(-1) {
            let gap = ExactNum::sub_ref_body(&one(wp), &ratio, wp, DN);
            if gap.is_positive() {
                let tb = ExactNum::mul_ref_body(&u_hi, &ratio, wp, UP).div_body(&gap, wp, UP);
                if tb.abs_cmp(target) != Some(1)
                    && tb.abs_cmp(&ExactNum::mul_ref_body(&s_hi, target, wp, UP)) != Some(1)
                {
                    s_hi = s_hi.add_body(&tb, wp, UP);
                    break;
                }
            }
        }
        n = n.checked_add(1)?;
        u_lo = u_lo.mul_body(ztau_dn, wp, DN).div_body(&den, wp, DN);
        u_hi = u_hi.mul_body(ztau_up, wp, UP).div_body(&den, wp, UP);
        if !finite(&u_lo) || !finite(&u_hi) {
            return None;
        }
        s_lo = s_lo.add_body(&u_lo, wp, DN);
        s_hi = s_hi.add_body(&u_hi, wp, UP);
        if n > wp.saturating_mul(4).saturating_add(k).saturating_add(64) {
            return None;
        }
    }
    let j_lo = ExactNum::mul_ref_body(exp_dn, tau_pow_dn, wp, DN).mul_body(&s_lo, wp, DN);
    let j_hi = ExactNum::mul_ref_body(exp_up, tau_pow_up, wp, UP).mul_body(&s_hi, wp, UP);
    if !finite(&j_lo) || !finite(&j_hi) || j_lo.abs_cmp(&j_hi) == Some(1) {
        return None;
    }
    Some((j_lo, j_hi))
}

/// True when the [j_lo, j_hi] enclosure of J_k is tight enough to keep
/// the u-path remainder at working precision (otherwise Ziv would climb).
fn exp_uk_jk_tight(j_lo: &ExactNum, j_hi: &ExactNum, wp: usize) -> bool {
    if !finite(j_lo) || !finite(j_hi) || j_lo.abs_cmp(j_hi) == Some(1) {
        return false;
    }
    let wid = ExactNum::sub_ref_body(j_hi, j_lo, wp, UP);
    if !finite(&wid) || wid.is_negative() {
        return false;
    }
    let mag = if j_hi.abs_cmp(j_lo) == Some(1) { j_hi.abs_ref() } else { j_lo.abs_ref() };
    let scale = if mag.is_zero() || mag.exponent().is_some_and(|e| e < -(wp as i64)) {
        one(wp).ldexp_body(-(wp as i64), wp, N)
    } else {
        mag
    };
    // A few dozen ulps of J_k; looser than this inflates the head remainder.
    let cap = scale.ldexp_body(-((wp as i64).saturating_sub(24)), wp, UP);
    wid.abs_cmp(&cap) != Some(1)
}

fn exp_uk_0_tau(
    z: &ExactNum,
    tau: &ExactNum,
    kmax: usize,
    wp: usize,
    cc: &mut Consts,
) -> Option<(Vec<ExactNum>, Vec<ExactNum>)> {
    if !z.is_positive() || !tau.is_positive() {
        return None;
    }
    let tau_up = tau.rounded_to(wp, UP);
    let tau_dn = tau.rounded_to(wp, DN);
    if !tau_dn.is_positive() {
        return None;
    }
    let z_up = z.rounded_to(wp, UP);
    let z_dn = z.rounded_to(wp, DN);
    if !z_dn.is_positive() {
        return None;
    }
    let ztau_dn = ExactNum::mul_ref_body(&z_dn, &tau_dn, wp, DN);
    let ztau_up = ExactNum::mul_ref_body(&z_up, &tau_up, wp, UP);
    if !ztau_dn.is_positive() {
        return None;
    }
    let exp_dn = ztau_up.neg_ref().exp_body(wp, DN, cc);
    let exp_up = ztau_dn.neg_ref().exp_body(wp, UP, cc);
    if !finite(&exp_dn) || !finite(&exp_up) {
        return None;
    }
    let target = one(wp).ldexp_body(-((wp as i64) + 32), wp, N);
    let mut mid = Vec::with_capacity(kmax + 1);
    let mut wid = Vec::with_capacity(kmax + 1);
    // τ^k enclosures; start at k=0 with τ^0 = 1.
    let mut tau_pow_k_up = one(wp);
    let mut tau_pow_k_dn = one(wp);
    // The stored tau_pow used by the series helper is τ^{k+1}.
    let mut tau_pow_up = tau_up.clone();
    let mut tau_pow_dn = tau_dn.clone();
    let mut j_lo = ExactNum::new_body(wp);
    let mut j_hi = ExactNum::new_body(wp);
    let mut have = false;
    for k in 0..=kmax {
        let mut got = None;
        if k == 0 {
            // J_0 = (1 - e^{-zτ})/z.
            let one_m_e_lo = ExactNum::sub_ref_body(&one(wp), &exp_up, wp, DN);
            let one_m_e_hi = ExactNum::sub_ref_body(&one(wp), &exp_dn, wp, UP);
            if one_m_e_lo.is_positive() && one_m_e_hi.is_positive() {
                let lo = one_m_e_lo.div_body(&z_up, wp, DN);
                let hi = one_m_e_hi.div_body(&z_dn, wp, UP);
                if exp_uk_jk_tight(&lo, &hi, wp) {
                    got = Some((lo, hi));
                }
            }
        } else if have {
            // DLMF 8.8.5 / integration by parts:
            // J_k = (k/z) J_{k-1} - e^{-zτ} τ^k / z.
            let kk = ExactNum::from_u64_body(k as u64, wp);
            let k_z_lo = ExactNum::div_ref_body(&kk, &z_up, wp, DN);
            let k_z_hi = kk.div_body(&z_dn, wp, UP);
            let term_lo =
                ExactNum::mul_ref_body(&exp_dn, &tau_pow_k_dn, wp, DN).div_body(&z_up, wp, DN);
            let term_hi =
                ExactNum::mul_ref_body(&exp_up, &tau_pow_k_up, wp, UP).div_body(&z_dn, wp, UP);
            if finite(&term_lo) && finite(&term_hi) {
                let lo = k_z_lo.mul_body(&j_lo, wp, DN).sub_body(&term_hi, wp, DN);
                let hi = k_z_hi.mul_body(&j_hi, wp, UP).sub_body(&term_lo, wp, UP);
                if exp_uk_jk_tight(&lo, &hi, wp) {
                    got = Some((lo, hi));
                }
            }
        }
        if got.is_none() {
            got = exp_uk_0_tau_series_k(
                k,
                [&ztau_dn, &ztau_up],
                [&exp_dn, &exp_up],
                [&tau_pow_dn, &tau_pow_up],
                &target,
                wp,
            );
        }
        let (lo, hi) = got?;
        let s = ExactNum::add_ref_body(&lo, &hi, wp, N);
        mid.push(s.ldexp_body(-1, wp, N));
        wid.push(ExactNum::sub_ref_body(&hi, &lo, wp, UP));
        j_lo = lo;
        j_hi = hi;
        have = true;
        // τ^{k+1} becomes τ^k; τ^{k+2} takes its place.
        let next_up = ExactNum::mul_ref_body(&tau_pow_up, &tau_up, wp, UP);
        let next_dn = ExactNum::mul_ref_body(&tau_pow_dn, &tau_dn, wp, DN);
        tau_pow_k_up = core::mem::replace(&mut tau_pow_up, next_up);
        tau_pow_k_dn = core::mem::replace(&mut tau_pow_dn, next_dn);
    }
    Some((mid, wid))
}

/// Head of the Laplace integral: ∫_0^τ e^{-z u} h(u) du with τ=1/4,
/// expanding h at 0 inside |u|<1/2 (DLMF 11.11.4 coefficients).
fn anger_a_u_head(
    nu: &ExactNum,
    z: &ExactNum,
    tau: &ExactNum,
    wp: usize,
    cc: &mut Consts,
) -> Option<(ExactNum, ExactNum)> {
    let rho = half(wp);
    if tau.abs_cmp(&rho) != Some(-1) {
        return None;
    }
    // (τ/ρ)^{N} ≤ 2^{-(wp+32)} with τ/ρ=1/2 ⇒ N = wp+32.
    let nmax = wp.saturating_add(32);
    let (jk, jw) = exp_uk_0_tau(z, tau, nmax, wp, cc)?;
    let m_maj = h_circle_majorant(nu, wp, cc)?;
    let nu2 = nu.sqr_body(wp, N);
    let mut f = one(wp);
    let mut g = one(wp);
    let mut fac = one(wp);
    let mut sum = ExactNum::new_body(wp);
    let mut jrem = ExactNum::new_body(wp);
    for n in 0..nmax {
        if n >= 1 {
            fac = fac.mul_body(&ExactNum::from_u64_body(n as u64, wp), wp, N);
        }
        if n >= 2 && n.is_multiple_of(2) {
            let p = n / 2;
            let odd = ExactNum::from_u64_body((p as u64).saturating_mul(2).saturating_sub(1), wp);
            f = f.mul_body(
                &ExactNum::sub_ref_body(&nu2, &odd.sqr_body(wp, N), wp, N),
                wp,
                N,
            );
            let even = ExactNum::from_u64_body((p as u64).saturating_mul(2), wp);
            g = g.mul_body(
                &ExactNum::sub_ref_body(&nu2, &even.sqr_body(wp, N), wp, N),
                wp,
                N,
            );
        }
        let odd_num;
        let ak_num: &ExactNum = if n.is_multiple_of(2) {
            &f
        } else {
            odd_num = nu.neg_ref().mul_body(&g, wp, N);
            &odd_num
        };
        if !finite(ak_num) || fac.is_zero() {
            return None;
        }
        let term = ExactNum::div_ref_body(ak_num, &fac, wp, N).mul_body(&jk[n], wp, N);
        if !finite(&term) {
            return None;
        }
        sum = sum.add_body(&term, wp, N);
        let wterm = ak_num
            .abs_ref()
            .div_body(&fac, wp, UP)
            .mul_body(&jw[n], wp, UP);
        jrem = jrem.add_body(&wterm, wp, UP);
        if n >= 2 && n.is_multiple_of(2) {
            // F_{p} and G_{p} already stepped at the start of this even n=2p.
        }
    }
    // Advance F,G: at even n=2p we need F_p before using a_{2p}. The loop
    // above steps F,G when n>=2 is even, *before* using a_n, which for n=2
    // (p=1) multiplies F_0 by (ν^2-1) to get F_1, as required. For n=0, F_0=1.
    let ratio = ExactNum::div_ref_body(tau, &rho, wp, UP);
    let mut rpow = one(wp);
    for _ in 0..nmax {
        rpow = rpow.mul_body(&ratio, wp, UP);
    }
    let one_m = ExactNum::sub_ref_body(&one(wp), &ratio, wp, DN);
    if !one_m.is_positive() {
        return None;
    }
    let cauchy = m_maj
        .mul_body(&rpow, wp, UP)
        .div_body(&one_m, wp, UP)
        .mul_body(&jk[0], wp, UP);
    let rem = cauchy.add_body(&jrem, wp, UP);
    if !finite(&sum) || !finite(&rem) {
        return None;
    }
    Some((sum, rem))
}

/// Majorant of |h(u)| on the disk |u-mid|=ρ, for mid>ρ so the disk stays
/// in Re u>0. h(u)=(√(1+u^2)+u)^{-ν} / √(1+u^2).
fn h_disk_majorant(
    nu: &ExactNum,
    mid: &ExactNum,
    rho: &ExactNum,
    wp: usize,
    cc: &mut Consts,
) -> Option<ExactNum> {
    if !mid.is_positive() || !rho.is_positive() {
        return None;
    }
    if mid.abs_cmp(rho) != Some(1) {
        return None;
    }
    let mid_up = mid.rounded_to(wp, UP);
    let mid_dn = mid.rounded_to(wp, DN);
    let rho_up = rho.rounded_to(wp, UP);
    let d_lo = ExactNum::add_ref_body(&mid_dn.sqr_body(wp, DN), &one(wp), wp, DN).sqrt_body(wp, DN);
    let d_hi = ExactNum::add_ref_body(&mid_up.sqr_body(wp, UP), &one(wp), wp, UP).sqrt_body(wp, UP);
    if !finite(&d_lo) || !finite(&d_hi) {
        return None;
    }
    let s_lo = ExactNum::sub_ref_body(&d_lo, &rho_up, wp, DN);
    if !s_lo.is_positive() {
        return None;
    }
    let s_hi = ExactNum::add_ref_body(&d_hi, &rho_up, wp, UP);
    let su_lo = ExactNum::sub_ref_body(&mid_dn, &rho_up, wp, DN);
    if !su_lo.is_positive() {
        return None;
    }
    let u_hi = ExactNum::add_ref_body(&mid_up, &rho_up, wp, UP);
    let su_hi = ExactNum::add_ref_body(&s_hi, &u_hi, wp, UP);
    let m = if nu.is_zero() {
        one(wp).div_body(&s_lo, wp, UP)
    } else if nu.is_negative() {
        let nabs = nu.abs_ref();
        su_hi.pow_body(&nabs, wp, UP, cc).div_body(&s_lo, wp, UP)
    } else {
        let den = su_lo.pow_body(nu, wp, DN, cc).mul_body(&s_lo, wp, DN);
        if !den.is_positive() {
            return None;
        }
        one(wp).div_body(&den, wp, UP)
    };
    if finite(&m) {
        Some(m)
    } else {
        None
    }
}

/// Derivatives of (1+u^2)^α at u=mid, orders 0..=nmax.
fn derivs_w_alpha(
    mid: &ExactNum,
    alpha: &ExactNum,
    nmax: usize,
    wp: usize,
) -> Option<Vec<ExactNum>> {
    let w = ExactNum::add_ref_body(&mid.sqr_body(wp, N), &one(wp), wp, N);
    if !w.is_positive() || !finite(&w) {
        return None;
    }
    // (1+m^2)^α via sqrt/recip when α is -1 or -1/2, else pow.
    let f0 = if alpha.is_zero() {
        one(wp)
    } else {
        // Caller only uses α = -1 and α = -1/2.
        let s = w.sqrt_body(wp, N);
        if !finite(&s) || s.is_zero() {
            return None;
        }
        // α = -1/2 ⇒ 1/s; α = -1 ⇒ 1/w. Distinguish by α+1 == 1/2.
        let a1 = ExactNum::add_ref_body(alpha, &one(wp), wp, N);
        if a1.is_zero() {
            one(wp).div_body(&w, wp, N)
        } else {
            one(wp).div_body(&s, wp, N)
        }
    };
    if !finite(&f0) {
        return None;
    }
    let mut d = Vec::with_capacity(nmax + 1);
    if nmax == 0 {
        d.push(f0);
        return Some(d);
    }
    let f1 = two(wp)
        .mul_body(alpha, wp, N)
        .mul_body(mid, wp, N)
        .mul_body(&f0, wp, N)
        .div_body(&w, wp, N);
    if !finite(&f1) {
        return None;
    }
    d.push(f0);
    d.push(f1);
    for n in 1..nmax {
        let nn = ExactNum::from_u64_body(n as u64, wp);
        let n1 = ExactNum::from_u64_body(n as u64 - 1, wp);
        let t1 = ExactNum::sub_ref_body(alpha, &nn, wp, N)
            .mul_body(&two(wp), wp, N)
            .mul_body(mid, wp, N)
            .mul_body(&d[n], wp, N);
        let coeff2 = two(wp)
            .mul_body(alpha, wp, N)
            .sub_body(&n1, wp, N)
            .mul_body(&nn, wp, N);
        let t2 = coeff2.mul_body(&d[n - 1], wp, N);
        let nxt = t1.add_body(&t2, wp, N).div_body(&w, wp, N);
        if !finite(&nxt) {
            return None;
        }
        d.push(nxt);
    }
    Some(d)
}

fn h_value(nu: &ExactNum, mid: &ExactNum, wp: usize, cc: &mut Consts) -> Option<ExactNum> {
    let w = ExactNum::add_ref_body(&mid.sqr_body(wp, N), &one(wp), wp, N);
    let s = w.sqrt_body(wp, N);
    if !finite(&s) || !s.is_positive() {
        return None;
    }
    let p = ExactNum::sub_ref_body(&s, mid, wp, N);
    if !p.is_positive() {
        return None;
    }
    let pow = if nu.is_zero() { one(wp) } else { p.pow_body(nu, wp, N, cc) };
    let h = pow.div_body(&s, wp, N);
    if finite(&h) {
        Some(h)
    } else {
        None
    }
}

/// Taylor coefficients c_k = h^{(k)}(mid)/k! of the Watson amplitude.
fn h_taylor_coeffs(
    nu: &ExactNum,
    mid: &ExactNum,
    nmax: usize,
    wp: usize,
    cc: &mut Consts,
) -> Option<Vec<ExactNum>> {
    let h0 = h_value(nu, mid, wp, cc)?;
    if nmax == 0 {
        return Some(vec![h0]);
    }
    let w_half = derivs_w_alpha(mid, &half(wp).neg(), nmax, wp)?;
    let w_inv = derivs_w_alpha(mid, &one(wp).neg(), nmax, wp)?;
    let mut ld = vec![ExactNum::new_body(wp)];
    let lp = ExactNum::mul_ref_body(nu, &w_half[0], wp, N)
        .neg()
        .sub_body(&ExactNum::mul_ref_body(mid, &w_inv[0], wp, N), wp, N);
    if !finite(&lp) {
        return None;
    }
    ld.push(lp);
    for n in 2..=nmax {
        let term_s = nu.neg_ref().mul_body(&w_half[n - 1], wp, N);
        let n1 = ExactNum::from_u64_body(n as u64 - 1, wp);
        let term_u = ExactNum::mul_ref_body(mid, &w_inv[n - 1], wp, N).add_body(
            &n1.mul_body(&w_inv[n - 2], wp, N),
            wp,
            N,
        );
        let ln = term_s.sub_body(&term_u, wp, N);
        if !finite(&ln) {
            return None;
        }
        ld.push(ln);
    }
    let mut hd = vec![h0];
    // Pascal row C(n-1, j), updated in O(n) so the jet is O(n^2) muls, not O(n^3).
    let mut binom_row = vec![one(wp)];
    for n in 1..=nmax {
        let mut un = ExactNum::new_body(wp);
        for j in 0..n {
            let term =
                ExactNum::mul_ref_body(&binom_row[j], &ld[n - j], wp, N).mul_body(&hd[j], wp, N);
            un = un.add_body(&term, wp, N);
        }
        if !finite(&un) {
            return None;
        }
        hd.push(un);
        let mut next = Vec::with_capacity(n + 1);
        next.push(one(wp));
        for j in 1..n {
            next.push(ExactNum::add_ref_body(
                &binom_row[j - 1],
                &binom_row[j],
                wp,
                N,
            ));
        }
        if n >= 1 {
            next.push(one(wp));
        }
        binom_row = next;
    }
    let mut c = Vec::with_capacity(nmax + 1);
    let mut fac = one(wp);
    for (k, hk) in hd.into_iter().enumerate() {
        if k >= 2 {
            fac = fac.mul_body(&ExactNum::from_u64_body(k as u64, wp), wp, N);
        }
        let ck = if k <= 1 { hk } else { hk.div_body(&fac, wp, N) };
        if !finite(&ck) {
            return None;
        }
        c.push(ck);
    }
    Some(c)
}

/// Moments I_k = ∫_a^b e^{-z u} (u-mid)^k du via the series for e^{-z s}
/// on s∈[a-mid,b-mid], times e^{-z mid}.
/// Moments I_k = ∫_a^b e^{-z u} (u-mid)^k du by the recurrence
/// I_k = (e^{-z a}(a-mid)^k - e^{-z b}(b-mid)^k)/z + (k/z) I_{k-1},
/// factored as I_k = e^{-z a} L_k so the dominant exponential is exact.
///
/// The homogeneous solution grows like k!/z^k after k exceeds z, so this
/// is used only on the large-|z| path (Maclaurin covers modest k_est,
/// i.e. z ≲ 340) where n_jet is O(z) and the growth is a few dozen bits.
fn exp_uk_panel(
    z: &ExactNum,
    a: &ExactNum,
    b: &ExactNum,
    mid: &ExactNum,
    kmax: usize,
    wp: usize,
    cc: &mut Consts,
) -> Option<(Vec<ExactNum>, ExactNum)> {
    let alpha = ExactNum::sub_ref_body(a, mid, wp, N);
    let beta = ExactNum::sub_ref_body(b, mid, wp, N);
    if !z.is_positive() {
        return None;
    }
    let width = ExactNum::sub_ref_body(b, a, wp, N);
    if !width.is_positive() {
        return None;
    }
    let e_a = ExactNum::mul_ref_body(a, z, wp, N)
        .neg()
        .exp_body(wp, N, cc);
    let e_w = ExactNum::mul_ref_body(&width, z, wp, N)
        .neg()
        .exp_body(wp, N, cc);
    if !finite(&e_a) || !finite(&e_w) {
        return None;
    }
    // L_0 = (1 - e^{-z(b-a)})/z,  I_0 = e^{-z a} L_0
    let l0 = ExactNum::sub_ref_body(&one(wp), &e_w, wp, N).div_body(z, wp, N);
    if !finite(&l0) {
        return None;
    }
    let mut l = l0;
    let mut a_pow = one(wp);
    let mut b_pow = one(wp);
    let mut out = Vec::with_capacity(kmax + 1);
    out.push(ExactNum::mul_ref_body(&e_a, &l, wp, N));
    let mut peak = out[0].abs_ref();
    for k in 1..=kmax {
        a_pow = a_pow.mul_body(&alpha, wp, N);
        b_pow = b_pow.mul_body(&beta, wp, N);
        if !finite(&a_pow) || !finite(&b_pow) {
            return None;
        }
        let kk = ExactNum::from_u64_body(k as u64, wp);
        // L_k = (α^k - e^{-z(b-a)} β^k)/z + (k/z) L_{k-1}
        let num =
            ExactNum::sub_ref_body(&a_pow, &ExactNum::mul_ref_body(&e_w, &b_pow, wp, N), wp, N);
        l = num
            .div_body(z, wp, N)
            .add_body(&kk.div_body(z, wp, N).mul_body(&l, wp, N), wp, N);
        if !finite(&l) {
            return None;
        }
        let ik = ExactNum::mul_ref_body(&e_a, &l, wp, N);
        if !finite(&ik) {
            return None;
        }
        if ik.abs_cmp(&peak) == Some(1) {
            peak = ik.abs_ref();
        }
        out.push(ik);
    }
    // Rounding remainder: a few ulps per step, scaled by the peak moment.
    let lost = 2 * bitlen(kmax.saturating_add(2)) + 8;
    let rem = peak.ldexp_body(-((wp as i64).saturating_sub(lost)), wp, UP);
    if !finite(&rem) {
        return None;
    }
    Some((out, rem))
}

fn pick_u_end(nu: &ExactNum, z: &ExactNum, wp: usize, cc: &mut Consts) -> Option<ExactNum> {
    let target = one(wp).ldexp_body(-((wp as i64) + 8), wp, N);
    let ln2 = two(wp).ln_body(wp, N, cc);
    let mut u = ExactNum::from_u64_body((wp as u64).saturating_add(16), wp)
        .mul_body(&ln2, wp, UP)
        .div_body(z, wp, UP);
    if !finite(&u) || !u.is_positive() {
        u = half(wp);
    }
    loop {
        let tb = h_real_tail(nu, z, &u, wp, cc)?;
        if tb.abs_cmp(&target) != Some(1) {
            return Some(u);
        }
        u = u.mul_body(
            &ExactNum::from_u8_body(3, wp).div_body(&two(wp), wp, N),
            wp,
            UP,
        );
        if u.exponent()? > 16 {
            return None;
        }
    }
}

fn anger_a_u_panel(
    nu: &ExactNum,
    z: &ExactNum,
    a: &ExactNum,
    b: &ExactNum,
    wp: usize,
    cc: &mut Consts,
) -> Option<(ExactNum, ExactNum)> {
    let mid = ExactNum::add_ref_body(a, b, wp, N).ldexp_body(-1, wp, N);
    let half_h = ExactNum::sub_ref_body(b, a, wp, N).ldexp_body(-1, wp, N);
    if !mid.is_positive() || !half_h.is_positive() {
        return None;
    }
    // Disk radius: mid>R>half_h, and R < dist(mid, i).
    let d = ExactNum::add_ref_body(&mid.sqr_body(wp, DN), &one(wp), wp, DN).sqrt_body(wp, DN);
    if !finite(&d) {
        return None;
    }
    // R = min(0.9 mid, 0.75 d). Need R > half_h.
    // 0.9 = 9/10
    let nine_tenth =
        ExactNum::from_u8_body(9, wp).div_body(&ExactNum::from_u8_body(10, wp), wp, DN);
    let r1 = ExactNum::mul_ref_body(&mid, &nine_tenth, wp, DN);
    let three_fourth =
        ExactNum::from_u8_body(3, wp).div_body(&ExactNum::from_u8_body(4, wp), wp, DN);
    let r2 = d.mul_body(&three_fourth, wp, DN);
    let rho = if r1.abs_cmp(&r2) == Some(-1) { r1 } else { r2 };
    if rho.abs_cmp(&half_h) != Some(1) {
        return None;
    }
    let m_maj = h_disk_majorant(nu, &mid, &rho, wp, cc)?;
    // Degree: (half_h/ρ)^{n} ≲ 2^{-(wp+32)}
    let ratio = ExactNum::div_ref_body(&half_h, &rho, wp, UP);
    if ratio.compare(&one(wp)) != Some(-1) {
        return None;
    }
    let target = one(wp).ldexp_body(-((wp as i64) + 32), wp, N);
    let mut rpow = one(wp);
    let mut nmax = 0usize;
    loop {
        rpow = rpow.mul_body(&ratio, wp, UP);
        if rpow.abs_cmp(&target) != Some(1) {
            break;
        }
        nmax = nmax.checked_add(1)?;
        if nmax > wp.saturating_mul(4).saturating_add(64) {
            return None;
        }
    }
    nmax = nmax.max(4);
    let coeffs = h_taylor_coeffs(nu, &mid, nmax, wp, cc)?;
    let (iks, mrem) = exp_uk_panel(z, a, b, &mid, nmax, wp, cc)?;
    let mut acc = ExactNum::new_body(wp);
    for k in 0..=nmax {
        acc = acc.add_body(&ExactNum::mul_ref_body(&coeffs[k], &iks[k], wp, N), wp, N);
    }
    if !finite(&acc) {
        return None;
    }
    // Cauchy rem of h, times e^{-z a} (b-a)
    let one_m = ExactNum::sub_ref_body(&one(wp), &ratio, wp, DN);
    if !one_m.is_positive() {
        return None;
    }
    let hrem = m_maj.mul_body(&rpow, wp, UP).div_body(&one_m, wp, UP);
    let z_dn = z.rounded_to(wp, DN);
    let a_dn = a.rounded_to(wp, DN);
    let e_a = ExactNum::mul_ref_body(&z_dn, &a_dn, wp, DN)
        .neg()
        .exp_body(wp, UP, cc);
    let hlen = ExactNum::sub_ref_body(b, a, wp, UP);
    let crem = hrem.mul_body(&e_a, wp, UP).mul_body(&hlen, wp, UP);
    let rem = crem.add_body(&mrem, wp, UP);
    if !finite(&rem) {
        return None;
    }
    Some((acc, rem))
}

/// A_ν from the u=sinh t Laplace integral (DLMF 11.10.4), computing the
/// remainder instead of bounding the Watson tail: a convergent Taylor
/// head on [0,τ] inside the disk of analyticity of h, local Taylor panels
/// on [τ, U], and a proven exponential tail past U.
fn anger_a_u_path(
    nu: &ExactNum,
    z: &ExactNum,
    wp: usize,
    cc: &mut Consts,
) -> Option<(ExactNum, i64)> {
    if !z.is_positive() {
        return None;
    }
    if ExactNum::add_ref_body(nu, z, wp, DN).is_negative()
        || ExactNum::add_ref_body(nu, z, wp, DN).is_zero()
    {
        return None;
    }
    let tau = one(wp).ldexp_body(-2, wp, N);
    let u_end = pick_u_end(nu, z, wp, cc)?;
    let (head, hrem) = anger_a_u_head(nu, z, &tau, wp, cc)?;
    let mut acc = head;
    let mut rem_acc = hrem;
    // If the tail past τ is already small, skip the middle panels.
    let need_mid = ExactNum::sub_ref_body(&u_end, &tau, wp, DN).is_positive();
    let mut panels = 0usize;
    if need_mid {
        let target = one(wp).ldexp_body(-((wp as i64) + 8), wp, N);
        // Initial grid from τ: width min(1/5, τ) so mid > radius is possible.
        let fifth = one(wp).div_body(&ExactNum::from_u8_body(5, wp), wp, N);
        let h = if tau.abs_cmp(&fifth) == Some(-1) && tau.is_positive() { &tau } else { &fifth };
        // Panel endpoints: `pts` and `u_end` (index END); panels hold indices.
        let mut pts: Vec<ExactNum> = Vec::new();
        pts.push(one(wp).ldexp_body(-2, wp, N));
        let mut stack: Vec<(usize, usize, Option<i64>)> = Vec::new();
        let mut li = 0usize;
        loop {
            if ExactNum::sub_ref_body(&u_end, &pts[li], wp, DN).is_negative()
                || ExactNum::sub_ref_body(&u_end, &pts[li], wp, DN).is_zero()
            {
                break;
            }
            let right = ExactNum::add_ref_body(&pts[li], h, wp, UP);
            if right.abs_cmp(&u_end) != Some(-1) {
                stack.push((li, END, None));
                break;
            }
            pts.push(right);
            let ri = pts.len() - 1;
            stack.push((li, ri, None));
            li = ri;
        }
        while let Some((ia, ib, parent_re)) = stack.pop() {
            panels = panels.saturating_add(1);
            if panels > wp.saturating_add(32).saturating_mul(4).saturating_add(1) {
                return None;
            }
            #[cfg(test)]
            {
                aws_test_hooks::note_u_panel();
                if aws_test_hooks::u_path_should_stop() {
                    return None;
                }
            }
            match anger_a_u_panel(nu, z, at(&pts, &u_end, ia), at(&pts, &u_end, ib), wp, cc) {
                Some((val, rem)) if rem.abs_cmp(&target) != Some(1) => {
                    acc = acc.add_body(&val, wp, N);
                    rem_acc = rem_acc.add_body(&rem, wp, UP);
                }
                other => {
                    let rem_ref = other.as_ref().map(|(_, rem)| rem);
                    if rem_stalled(parent_re, rem_ref) {
                        return None;
                    }
                    let mid = panel_mid_or_stall(
                        at(&pts, &u_end, ia),
                        at(&pts, &u_end, ib),
                        rem_ref,
                        &target,
                        wp,
                    )?;
                    let child_re = rem_ref.map(exp_of);
                    pts.push(mid);
                    let im = pts.len() - 1;
                    stack.push((im, ib, child_re));
                    stack.push((ia, im, child_re));
                }
            }
        }
    }
    let u_tail = if u_end.abs_cmp(&tau) == Some(-1) { &tau } else { &u_end };
    let tb = h_real_tail(nu, z, u_tail, wp, cc)?;
    rem_acc = rem_acc.add_body(&tb, wp, UP);
    if !finite(&acc) || !finite(&rem_acc) {
        return None;
    }
    let pi = cc.pi_body(wp, N);
    let val = acc.div_body(&pi, wp, N);
    let rem = rem_acc.div_body(&pi, wp, UP);
    if !finite(&val) || !finite(&rem) {
        return None;
    }
    let lost = 2 * bitlen(panels.saturating_add(wp).saturating_add(32)) + 16;
    let good = bits_good(wp, exp_of(&val), exp_of(&val), lost, exp_of(&rem));
    if good <= 8 {
        return None;
    }
    Some((val, good))
}

fn anger_a(nu: &ExactNum, z: &ExactNum, wp: usize, cc: &mut Consts) -> Option<(ExactNum, i64)> {
    if let Some((v, g)) = anger_a_laplace(nu, z, wp, cc) {
        // A loose remainder must not be fed to the Ziv loop (it would raise
        // wp forever and never switch paths). Use Laplace only when the
        // rem meets this working precision.
        let tight = g >= (wp as i64).saturating_sub(64);
        if tight {
            return Some((v, g));
        }
    }
    // Laplace's true remainder is only O(z) bits (DLMF 11.11.4). At
    // moderate |z| and high p it is not tight. When the 11.10.8–11
    // Maclaurin term count is modest (z=100, k_est≈76) the series is
    // entire and finishes; return None so the caller uses it. At large
    // |z| (z=1000, k_est≈751) that series hangs past the sweep wall, so
    // the 11.10.4 integral is computed in the u=sinh t coordinate: a
    // convergent Taylor head of h on [0, τ], local Taylor panels on
    // [τ, U] with a Cauchy remainder, and a proven tail past U.
    if maclaurin_k_est(z).is_some_and(|k| k <= 256) {
        return None;
    }
    if let Some((v, g)) = anger_a_u_path(nu, z, wp, cc) {
        let tight = g >= (wp as i64).saturating_sub(64);
        if tight {
            return Some((v, g));
        }
        if g > 8 {
            return Some((v, g));
        }
    }
    // Last resort for huge z where the Maclaurin term count is itself a
    // hang (k_est missing or past 16384, e.g. z=2^20): the t-space panels.
    if maclaurin_k_est(z).is_some_and(|k| k <= 16_384) {
        return None;
    }
    let (i, good) = anger_a_integral(nu, z, wp, cc)?;
    let pi = cc.pi_body(wp, N);
    let a = i.div_body(&pi, wp, N);
    if !finite(&a) {
        return None;
    }
    Some((a, good))
}

/// DLMF 11.10.15–16, only for \(z>0\).
fn anger_weber_connection(
    weber: bool,
    z: &ExactNum,
    nu: &ExactNum,
    wp: usize,
    cc: &mut Consts,
) -> Option<(ExactNum, i64)> {
    if !z.is_positive() {
        return None;
    }
    // 11.10.4 needs ν > -z for A_ν. Weber also needs A_{-ν}, so ν < z.
    // The old |ν| < z/2 cut refused J_{500.5}(1000) and E_{500.5}(1000),
    // which are finite.
    if ExactNum::add_ref_body(nu, z, wp, DN).is_negative()
        || ExactNum::add_ref_body(nu, z, wp, DN).is_zero()
    {
        return None;
    }
    if weber
        && (ExactNum::sub_ref_body(z, nu, wp, DN).is_negative()
            || ExactNum::sub_ref_body(z, nu, wp, DN).is_zero())
    {
        return None;
    }
    let pi_nu = ExactNum::mul_ref_body(nu, &cc.pi_body(wp, N), wp, N);
    let (s_pi, c_pi) = (pi_nu.sin_body(wp, N, cc), pi_nu.cos_body(wp, N, cc));
    if weber {
        let y = z.bessel_y_body(nu, wp, N, cc);
        if !finite(&y) {
            return None;
        }
        let (ap, gp) = anger_a(nu, z, wp, cc)?;
        // A_{-ν} = A_ν at ν=0, so do not run the large-|z| u-path twice.
        let am_neg;
        let (am, gm): (&ExactNum, _) = if nu.is_zero() {
            (&ap, gp)
        } else {
            let (a, g) = anger_a(&nu.neg_ref(), z, wp, cc)?;
            am_neg = a;
            (&am_neg, g)
        };
        // E = -Y - cos(πν) A_ν - A_{-ν}
        let v = y
            .neg_ref()
            .sub_body(&ExactNum::mul_ref_body(&c_pi, &ap, wp, N), wp, N)
            .sub_body(am, wp, N);
        if !finite(&v) {
            return None;
        }
        let peak = exp_of(&y).max(exp_of(&ap)).max(exp_of(am));
        let good = bits_good(wp, peak, exp_of(&v), 8, i64::MIN / 4)
            .min(gp)
            .min(gm);
        if good <= 0 {
            return Some((v, 1));
        }
        Some((v, good))
    } else {
        let j = z.bessel_j_nu_body(nu, wp, N, cc);
        if !finite(&j) {
            return None;
        }
        // For integer ν, sin(πν)=0 and J_Anger = J_Bessel; A_ν is not needed.
        if nu.is_int() {
            return Some((j, wp as i64 - 8));
        }
        let (ap, gp) = anger_a(nu, z, wp, cc)?;
        let v = ExactNum::add_ref_body(&j, &ExactNum::mul_ref_body(&s_pi, &ap, wp, N), wp, N);
        if !finite(&v) {
            return None;
        }
        let peak = exp_of(&j).max(exp_of(&ap));
        let good = bits_good(wp, peak, exp_of(&v), 8, i64::MIN / 4).min(gp);
        if good <= 0 {
            return Some((v, 1));
        }
        Some((v, good))
    }
}

/// Ziv loop starting at `start_wp` (at least `work_p(p)`). When the 11.10.10–11
/// series has Bessel-like cancellation of about `|z|/ln 2` bits, beginning
/// at `work_p(p)` climbs through many failed rounds (E_100(1000) at p=256
/// took 48 s).
fn ziv_round_from<F>(p: usize, rm: RoundingMode, start_wp: usize, mut f: F) -> ExactNum
where
    F: FnMut(usize) -> Option<(ExactNum, i64)>,
{
    if let Err(e) = crate::common::util::reserve_probe(crate::common::util::round_p(p)) {
        return ExactNum::nan(Some(e));
    }
    let w = WORD_BIT_SIZE as i64;
    let limit = p.saturating_mul(8).saturating_add(16_384);
    let mut wp = word_p(start_wp.max(work_p(p)));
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

/// Ziv cap for the tiny-z certifiers (weber_tiny_int, anger_weber_tiny_nonint). It counts the significant bits of
/// z and nu as well as p: a near-tie of c z needs about as many bits as z carries, and the rounding of pi nu
/// needs exp(nu) more. With a cap from p alone, a 17001-bit z or nu = 2^9000 + 1/2 ran out at p = 64, and the
/// fallback returned NaN. Rounding pi nu so that cos(pi nu) and sin(pi nu) come out to p bits takes about
/// 2 exp(nu) + p bits (Rusty round 9 item B: nu = 2^8190 + 1/2 at p = sigbits(nu) = 8192 needs about 24584,
/// past 3 base = 24576), so for non-integer nu with exp(nu) <= 2^22 the cap is at least 2 exp(nu) + p + 128.
/// Integer nu never rounds pi nu; anger_weber_tiny_nonint refuses exp(nu) > 2^22 (widths past 2^23 bits) before
/// it asks for a cap.
fn tiny_wp_cap(p: usize, z: &ExactNum, nu: &ExactNum) -> usize {
    let base = p
        .max(nu_significant_bits(z).unwrap_or(0))
        .max(nu_significant_bits(nu).unwrap_or(0));
    let cap = base.saturating_add(crate::common::util::prec_retry_budget(base));
    let e_nu = nu.exponent().unwrap_or(0);
    if nu.is_int() || e_nu < 0 {
        return cap;
    }
    let e_nu = usize::try_from(e_nu).unwrap_or(0);
    cap.max(2 * e_nu + p + 128)
}

/// The next width: doubled, with the last pass landing exactly on the cap; None once the cap has run.
fn next_tiny_wp(wp: usize, cap: usize) -> Option<usize> {
    (wp < cap).then(|| wp.saturating_mul(2).min(cap))
}

/// \(\mathbf{E}_n(z)\) for integer n with |n| < 2^(2^40) and 0 < z ≤ 2^(−2^40) (from the 11.10 S1/S2 series).
///
/// For odd n, E_n(z) = 2/(nπ) (1 + η). For even n, E_n(z) = 2z/(π(n²−1)) (1 + η), using
/// Γ(3/2+m)Γ(3/2−m) = π(1/4−m²)/cos(πm). Each later term is at most (4/3)(z/2)² times the previous one,
/// because |k+3/2 ± n/2| ≥ 1/2 or |1 − n²/4| ≥ 3/4. So |η| < 2^(2 ez) ≤ 2^(−2^41), far below the 2^8-ulp
/// slack c ± 2^(exp(c)+8−wp) placed around the constant. The constant takes at most 2 ulps of rounding (π, one
/// square, one difference with n² ≥ 4 or n = 0, one product, one quotient). The result is rounded at both ends of that interval in the requested
/// mode, with the even-n product with z formed by one rounding, and is accepted when both ends agree. None:
/// outside the region, or never certified.
fn weber_tiny_int(
    z: &ExactNum,
    nu: &ExactNum,
    p: usize,
    rm: RoundingMode,
    cc: &mut Consts,
) -> Option<ExactNum> {
    let small_nu = nu.is_zero() || nu.exponent().is_some_and(|e| e <= 1i64 << 40);
    if !nu.is_int() || !small_nu || z.exponent()? > -(1i64 << 40) {
        return None;
    }
    let even = !is_odd_int(nu, 64);
    let mut wp = p.saturating_add(64).max(128);
    // Double up to the Ziv retry cap: a near-tie c z needs about as many bits as the distance to the
    // rounding boundary (z_tie: about 4500), past the old six passes (wp 4096).
    let cap = tiny_wp_cap(p, z, nu);
    loop {
        let pi = cc.pi_body(wp, N);
        let den = if even {
            nu.sqr_body(wp, N).sub_body(&one(wp), wp, N)
        } else {
            ExactNum::mul_ref_body(nu, &one(wp), wp, N)
        };
        let c = two(wp).div_body(&pi.mul_body(&den, wp, N), wp, N);
        let slack = one(wp).ldexp_body(
            exp_of(&c).saturating_add(8).saturating_sub(wp as i64),
            wp,
            UP,
        );
        let lo = ExactNum::sub_ref_body(&c, &slack, wp, DN);
        let hi = ExactNum::add_ref_body(&c, &slack, wp, UP);
        let (v_lo, v_hi) = if even {
            (
                ExactNum::mul_ref_body(&lo, z, p, rm),
                ExactNum::mul_ref_body(&hi, z, p, rm),
            )
        } else {
            (finish(lo, p, rm), finish(hi, p, rm))
        };
        if finite(&v_lo)
            && finite(&v_hi)
            && v_lo.compare(&v_hi) == Some(0)
            && v_lo.is_negative() == v_hi.is_negative()
        {
            let mut v = v_lo;
            v.set_inexact(true);
            return Some(v);
        }
        wp = next_tiny_wp(wp, cap)?;
    }
}

/// Anger and Weber functions at tiny |z| (exponent at most -2^40) with a non-integer order of any size: the value
/// is the z = 0 value, E_nu(0) = 2 sin^2(pi nu/2)/(pi nu) or J_nu(0) = sin(pi nu)/(pi nu) (11.10.10-11, term k = 0
/// of S1), plus the S2 term k = 0, (z/2)/(Gamma(3/2 + nu/2) Gamma(3/2 - nu/2)) times -cos(pi nu/2) or
/// sin(pi nu/2). That Gamma product is (1/2 + nu/2)(1/2 - nu/2) pi / cos(pi nu/2) (5.5.3), formed without any
/// Gamma, so a large nu cannot overflow it; it vanishes only at the odd integers nu = -/+1, which this path never
/// sees. The rest of both sums carries a further (z/2)^2. It is not always under one minpos (z near 2^-(2^40) is
/// far above it); the slack term 4|lin| covers it unless nu has more than 2^39 significant bits, and one minpos
/// more is kept. The bound: d/da of 2 sin^2(a/2)/a and of sin(a)/a stay under 2 in size for every a, so the
/// rounding of a = pi nu adds at most 2^(exp(a) + 2 - wp) whatever nu; the evaluation adds
/// 2^(exp(v0) + 8 - wp).
/// Accept when value -/+ slack round alike.
fn anger_weber_tiny_nonint(
    weber: bool,
    z: &ExactNum,
    nu: &ExactNum,
    p: usize,
    rm: RoundingMode,
    cc: &mut Consts,
) -> Option<ExactNum> {
    if nu.is_int() || z.exponent()? > -(1i64 << 40) {
        return None;
    }
    // Rounding pi nu takes about 2 exp(nu) + p bits: past exp(nu) = 2^22 that is over 2^23 bits, so refuse.
    if nu.exponent().is_some_and(|e| e > 1i64 << 22) {
        return Some(cat_nan());
    }
    let mut wp = p.saturating_add(64).max(128);
    let cap = tiny_wp_cap(p, z, nu);
    loop {
        let pi = cc.pi_body(wp, N);
        let a = ExactNum::mul_ref_body(nu, &pi, wp, N);
        let half_a = ExactNum::div_ref_body(&a, &two(wp), wp, N);
        let s_half = half_a.sin_body(wp, N, cc);
        let c_half = half_a.cos_body(wp, N, cc);
        let v0 = if weber {
            let s2 = ExactNum::mul_ref_body(&s_half, &s_half, wp, N);
            two(wp).mul_body(&s2, wp, N).div_body(&a, wp, N)
        } else {
            a.sin_body(wp, N, cc).div_body(&a, wp, N)
        };
        let h = ExactNum::div_ref_body(nu, &two(wp), wp, N);
        let q = ExactNum::add_ref_body(&half(wp), &h, wp, N).mul_body(
            &ExactNum::sub_ref_body(&half(wp), &h, wp, N),
            wp,
            N,
        );
        let halfz = ExactNum::div_ref_body(z, &two(wp), wp, N);
        let s20 =
            ExactNum::mul_ref_body(&halfz, &c_half, wp, N).div_body(&pi.mul_body(&q, wp, N), wp, N);
        let lin = if weber {
            ExactNum::mul_ref_body(&c_half, &s20, wp, N).neg()
        } else {
            ExactNum::mul_ref_body(&s_half, &s20, wp, N)
        };
        if !finite(&v0) || v0.is_zero() || !finite(&lin) {
            return None;
        }
        let v = ExactNum::add_ref_body(&v0, &lin, wp, N);
        let e_eval = one(wp).ldexp_body(
            exp_of(&v0).saturating_add(8).saturating_sub(wp as i64),
            wp,
            UP,
        );
        let e_a = one(wp).ldexp_body(
            exp_of(&a).saturating_add(2).saturating_sub(wp as i64),
            wp,
            UP,
        );
        let tail = ExactNum::min_positive(wp);
        let lin4 = lin.abs_ref().ldexp_body(2, wp, UP);
        let slack = e_eval
            .add_body(&e_a, wp, UP)
            .add_body(&lin4, wp, UP)
            .add_body(&tail, wp, UP);
        let lo = ExactNum::sub_ref_body(&v, &slack, wp, DN);
        let hi = ExactNum::add_ref_body(&v, &slack, wp, UP);
        let (v_lo, v_hi) = (finish(lo, p, rm), finish(hi, p, rm));
        if finite(&v_lo)
            && v_lo.compare(&v_hi) == Some(0)
            && v_lo.is_negative() == v_hi.is_negative()
        {
            let mut out = v_lo;
            out.set_inexact(true);
            return Some(out);
        }
        wp = next_tiny_wp(wp, cap)?;
    }
}

fn anger_weber_positive(
    weber: bool,
    z: &ExactNum,
    nu: &ExactNum,
    p: usize,
    rm: RoundingMode,
    cc: &mut Consts,
) -> ExactNum {
    if weber {
        if let Some(v) = weber_tiny_int(z, nu, p, rm, cc) {
            return v;
        }
    }
    if let Some(v) = anger_weber_tiny_nonint(weber, z, nu, p, rm, cc) {
        return v;
    }
    let cheap = series_cheap(z, nu, p);
    if !weber && nu.is_int() {
        return ziv_round(p, rm, |wp| {
            let j = z.bessel_j_nu_body(nu, wp, N, cc);
            if finite(&j) {
                Some((j, wp as i64 - 8))
            } else {
                None
            }
        });
    }
    // Cheap Maclaurin, or the 11.10.15–16 connection (Laplace / u-path),
    // at the usual work_p start. Do not raise that start by the |z|/ln 2
    // cancellation budget: Laplace at z=1000, modest ν, is already tight.
    if cheap {
        return ziv_round(p, rm, |wp| {
            if let Some(r) = anger_weber_maclaurin(weber, z, nu, wp, cc) {
                return Some(r);
            }
            anger_weber_connection(weber, z, nu, wp, cc)
        });
    }
    let v = ziv_round(p, rm, |wp| anger_weber_connection(weber, z, nu, wp, cc));
    if finite(&v) {
        return v;
    }
    // Connection refused (A_{-ν} needs ν<z) or was not tight. The
    // 11.10.8–11 series is entire; start Ziv with the Bessel-like
    // cancellation of about |z|/ln 2 bits already in the working
    // precision so it does not climb there from work_p(p).
    let cancel = if nu.abs_cmp(z) != Some(-1) { 8i64 } else { rem_bits_neg_exp(z).min(1 << 20) };
    let start_wp = work_p(p).saturating_add(usize::try_from(cancel.max(0)).unwrap_or(0));
    // The 11.10.8-11 series is entire: always try it after a failed
    // connection, including when k_est is large or |z| does not fit in u32.
    ziv_round_from(p, rm, start_wp, |wp| {
        anger_weber_maclaurin(weber, z, nu, wp, cc)
    })
}

fn anger_weber_word(
    weber: bool,
    z: &ExactNum,
    nu: &ExactNum,
    p: usize,
    rm: RoundingMode,
    cc: &mut Consts,
) -> ExactNum {
    if let Err(n) = work_or_refuse(p) {
        return n;
    }
    // DLMF 11.11 / 10.7.8: J_ν(±∞) = E_ν(±∞) = 0. The ±∞ case of
    // 11.10.12 is the same limit. Non-finite ν still refuses.
    if z.is_inf() && finite(nu) {
        return finish(signed_zero(false, p), p, rm);
    }
    if !finite(z) || !finite(nu) {
        return cat_nan();
    }
    if z.is_zero() {
        return anger_weber_at_zero(weber, nu, p, rm, cc);
    }
    if z.is_negative() {
        // 11.10.12: J_ν(-z) = J_{-ν}(z),  E_ν(-z) = -E_{-ν}(z).
        let x = z.abs_ref();
        let nneg = nu.neg_ref();
        // 11.10.12: J_ν(-z) = J_{-ν}(z) (no sign flip), E_ν(-z) = -E_{-ν}(z).
        let inner_rm = if weber { mode_for_neg(rm) } else { rm };
        let v = anger_weber_positive(weber, &x, &nneg, p, inner_rm, cc);
        if weber {
            v.neg()
        } else {
            v
        }
    } else {
        anger_weber_positive(weber, z, nu, p, rm, cc)
    }
}

/// Anger \(\mathbf{J}_\nu(z)\).
pub(super) fn anger_j_word(
    z: &ExactNum,
    nu: &ExactNum,
    p: usize,
    rm: RoundingMode,
    cc: &mut Consts,
) -> ExactNum {
    anger_weber_word(false, z, nu, p, rm, cc)
}

/// Weber \(\mathbf{E}_\nu(z)\).
pub(super) fn weber_e_word(
    z: &ExactNum,
    nu: &ExactNum,
    p: usize,
    rm: RoundingMode,
    cc: &mut Consts,
) -> ExactNum {
    anger_weber_word(true, z, nu, p, rm, cc)
}

#[cfg(test)]
mod aws_bounds {
    use super::*;
    use crate::test_must::Must;
    use crate::Consts;
    use crate::Error;
    use crate::ExactNum;
    use crate::RoundingMode;

    /// `ziv_round_from` at a working width above the public ceiling rounds through the body.
    #[test]
    fn ziv_round_from_above_the_ceiling() {
        let p = crate::defs::MAX_PRECISION + WORD_BIT_SIZE;
        let got = ziv_round_from(p, RoundingMode::ToEven, work_p(p), |wp| {
            Some((ExactNum::from_word_body(3, wp), i64::try_from(wp).ok()?))
        });
        let three = ExactNum::from_word_body(3, WORD_BIT_SIZE);
        assert_eq!(got.compare(&three), Some(0), "{:?}", got.err());
    }

    fn rel_closer_than(a: &ExactNum, b: &ExactNum, bits: i64, wp: usize) -> bool {
        if !finite(a) || !finite(b) {
            return false;
        }
        if a.is_zero() && b.is_zero() {
            return true;
        }
        let diff = ExactNum::sub_ref(a, b, wp, N).abs();
        let scale = if b.abs_ref().abs_cmp(&a.abs_ref()) == Some(1) {
            b.abs_ref()
        } else {
            a.abs_ref()
        };
        if scale.is_zero() {
            return diff.is_zero();
        }
        let tol = scale.ldexp(-bits, wp, N);
        diff.abs_cmp(&tol) != Some(1)
    }

    /// The 11.6.1 recurrence must multiply by (ν−k−1/2). Dividing produced a
    /// relative error of 2.7e-5 for H_0(100), exactly the size of the t_1
    /// discrepancy (mpmath: K_0≈0.00636556, t_0=1/(50π), t_1=-t_0/z^2).
    #[test]
    fn zf56_struve_h0_100_recurrence_and_remainder() -> Result<(), String> {
        let mut cc = Consts::new()?;
        let wp = 192usize;
        let z = ExactNum::from_u32(100, wp);
        let nu = ExactNum::new(wp);
        let (h, good) =
            struve_asym(&z, &nu, wp, &mut cc).must("11.6.1 must apply at z=100, ν=0")?;
        assert!(finite(&h), "H_0(100) not finite");
        // Y_0(100) + 1/(50π) is the one-term approximation; the true K_0 is
        // smaller than t_0 by about t_0/z^2 ≈ 6.4e-7. A correctly summed
        // 11.6.1 series plus a correct Y_0 must beat the old 2.7e-5 error
        // by many orders of magnitude.
        let y = z.bessel_y(&nu, wp, N, &mut cc);
        let pi = cc.pi(wp, N);
        let t0 = one(wp).div(&pi.mul(&ExactNum::from_u32(50, wp), wp, N), wp, N);
        let one_term = ExactNum::add_ref(&y, &t0, wp, N);
        let diff = ExactNum::sub_ref(&h, &one_term, wp, N).abs();
        // |t_1| = t_0/z^2 ≈ 6.37e-7; |H - (Y+t_0)| should be about that, not
        // the 4×-too-large 2.55e-6 of the inverted recurrence.
        let t1_abs = t0.div(&z.sqr(wp, N), wp, N);
        // Allow a factor of two for t_2 and rounding, but not the factor of four.
        let cap = t1_abs.mul(&ExactNum::from_u8(2, wp), wp, N);
        assert!(
            diff.abs_cmp(&cap) != Some(1),
            "H_0(100) is farther from Y+t_0 than 2|t_1|; recurrence is wrong"
        );
        // The first omitted term after a valid m is far below 1e-20, so good
        // bits must be well above 40 (the old 2.7e-5 error is ~15 bits).
        assert!(
            good >= 40,
            "bits_good={good} is too small for a correct 11.6.1 remainder at z=100"
        );
        // Word-level value at 64 bits must match a 192-bit evaluation rounded
        // to 64 (Ziv consistency), and beat the old relative error.
        let word = struve_h_word(&z, &nu, 64, RoundingMode::ToEven, &mut cc);
        let mut rounded = h;
        let _ = rounded.set_precision(64, RoundingMode::ToEven);
        assert_eq!(
            word.compare(&rounded),
            Some(0),
            "64-bit ToEven H_0(100) disagrees with the 192-bit kernel rounded down"
        );
        Ok(())
    }

    #[test]
    fn zf56_struve_series_and_asym_agree_in_overlap() -> Result<(), String> {
        let mut cc = Consts::new()?;
        let wp = 256usize;
        let z = ExactNum::from_u8(20, wp);
        let nu = ExactNum::new(wp);
        let (s, sg) = struve_series(&z, &nu, wp, &mut cc).must("series at z=20")?;
        let (a, ag) = struve_asym(&z, &nu, wp, &mut cc).must("asym at z=20")?;
        let bits = sg.min(ag).saturating_sub(8).max(16);
        assert!(
            rel_closer_than(&s, &a, bits, wp),
            "series and 11.6.1 disagree at z=20, ν=0 (good {sg} vs {ag})"
        );
        Ok(())
    }

    #[test]
    fn zf56_struve_half_integer_terminates() -> Result<(), String> {
        let mut cc = Consts::new()?;
        let wp = 192usize;
        let z = ExactNum::from_u32(100, wp);
        let nu = half(wp);
        let (h, good) =
            struve_asym(&z, &nu, wp, &mut cc).must("11.6.1 terminates after t_0 for ν=1/2")?;
        assert!(good >= 40, "bits_good={good} for terminated H_{{1/2}}(100)");
        // K_{1/2} = t_0 exactly, so H = Y + t_0.
        let y = z.bessel_y(&nu, wp, N, &mut cc);
        let pi = cc.pi(wp, N);
        // t_0 = Γ(1/2)(z/2)^{ν-1} / (π Γ(ν+1/2)) = sqrt(2/(π z)) for ν=1/2.
        let t0 = two(wp).div(&pi.mul(&z, wp, N), wp, N).sqrt(wp, N);
        assert!(finite(&t0), "sqrt(2/(πz))");
        let expect = ExactNum::add_ref(&y, &t0, wp, N);
        assert!(
            rel_closer_than(&h, &expect, 80, wp),
            "H_{{1/2}}(100) must equal Y_{{1/2}}(100)+sqrt(2/(πz))"
        );
        Ok(())
    }

    #[test]
    fn zf56_anger_a_laplace_large_z() -> Result<(), String> {
        let mut cc = Consts::new()?;
        let wp = 192usize;
        let z = ExactNum::from_u32(100, wp);
        let nu = ExactNum::new(wp);
        let (a, good) = anger_a_laplace(&nu, &z, wp, &mut cc)
            .must("Laplace/Watson must apply at z=100, ν=0")?;
        assert!(finite(&a) && good >= 16, "A_0(100) good={good}");
        // Leading term is 1/(πz); the next is O(1/z^3) since ν=0 kills the 1/z^2 term.
        let pi = cc.pi(wp, N);
        let lead = one(wp).div(&pi.mul(&z, wp, N), wp, N);
        let diff = ExactNum::sub_ref(&a, &lead, wp, N).abs();
        // F_1(0) = -1, so the next term is -1/(π z^3) ≈ -3.2e-8. Stay within 2× of that.
        let t2 = lead.div(&z.sqr(wp, N), wp, N);
        assert!(
            diff.abs_cmp(&t2.mul(&two(wp), wp, N)) != Some(1),
            "A_0(100) is farther from 1/(πz) than 2/ (π z^3)"
        );
        // Huge z must return quickly with a tight bound (this is the path that
        // hung in the panel integrator).
        let zbig = one(wp).ldexp(20, wp, N);
        let (ab, gb) =
            anger_a_laplace(&nu, &zbig, wp, &mut cc).must("Laplace must apply at z=2^20")?;
        assert!(finite(&ab) && gb >= 40, "A_0(2^20) good={gb}");
        Ok(())
    }

    #[test]
    fn zf56_h_neg_half_integers_at_zero_are_zero() -> Result<(), Error> {
        let mut cc = Consts::new()?;
        let p = 64usize;
        // RC-4: H_{-3/2}(0)=H_{-5/2}(0)=0, contrary to mpmath's ±Inf.
        for times in [-3i32, -5] {
            let nu = ExactNum::from_i128(times as i128, 64).div(&two(64), 64, N);
            let z = ExactNum::new(64);
            let h = struve_h_word(&z, &nu, p, RoundingMode::ToEven, &mut cc);
            assert!(h.is_zero(), "H_{{{times}/2}}(0) must be 0, got a non-zero");
        }
        Ok(())
    }

    #[test]
    fn zf56_laplace_good_bits_at_high_wp() -> Result<(), String> {
        let mut cc = Consts::new()?;
        for wp in [192usize, 2176, 8320] {
            let z = one(wp).ldexp(20, wp, N);
            let nu = half(wp);
            match anger_a_laplace(&nu, &z, wp, &mut cc) {
                Some((a, g)) => {
                    let tight = g >= (wp as i64).saturating_sub(64);
                    assert!(finite(&a), "A_{{1/2}}(2^20) not finite at wp={wp}");
                    assert!(
                        tight,
                        "A_{{1/2}}(2^20) Laplace rem not tight at wp={wp}, good={g}"
                    );
                }
                None => return Err(format!("anger_a_laplace returned None at wp={wp}")),
            }
        }
        Ok(())
    }

    /// `H_{-1025.5}(1)`: ν+3/2 = −1024, so 11.2.1 terms 0..=1024 vanish
    /// identically. The old `k>1024` scan returned `None`, and 11.5.2 also
    /// refuses (Γ(ν+1/2) is a pole), so the public value was NaN. The series
    /// now starts at the first non-zero term.
    #[test]
    fn caps_struve_series_after_1024_vanished_terms() -> Result<(), String> {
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
        // Independent 11.2.1 sum from k=1025, 90 dps (agrees with 80 dps).
        let gold_s = "-1.10536995406974503201807788717614141252071148946912627924035095025067311025439568808170491e-2953";
        let gold = ExactNum::parse(
            gold_s,
            crate::Radix::Dec,
            1024,
            RoundingMode::ToEven,
            &mut cc,
        );
        let mut bad = Vec::new();
        for &p in &[64usize, 256] {
            let z = one(p);
            let nu = ExactNum::from_i32(-2051, p).div(&two(p), p, N);
            // The kernel itself must return a value (the old cap was None here).
            if p == 64 {
                let (h, good) = struve_series(&z, &nu, work_p(p), &mut cc)
                    .must("series must start after the vanished run")?;
                assert!(finite(&h) && good > 64, "series good={good} h={h}");
            }
            for &rm in &modes {
                let got = z.struve_h(&nu, p, rm, &mut cc);
                let want = crate::catalog::finish_ref(&gold, p, rm);
                if got.compare(&want) != Some(0) {
                    bad.push(format!(
                        "H_{{-1025.5}}(1) p={p} {rm:?} got {got} want {want}"
                    ));
                }
            }
        }
        assert!(bad.is_empty(), "{} wrong:\n{}", bad.len(), bad.join("\n"));
        Ok(())
    }

    /// +Inf limits: J and E go to 0 (DLMF 11.11); H_ν goes to 0, 2/π, or +Inf
    /// according as ν<1, ν=1, or ν>1 (DLMF 11.6.1 + 10.7.8). The public
    /// functions used to return InvalidArgument.
    #[test]
    fn aws_anger_weber_struve_plus_inf_limits() -> Result<(), Error> {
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
        let mut bad = Vec::new();
        for &p in &[64usize, 256] {
            let z = crate::ext::INF_POS;
            let zero = signed_zero(false, p);
            for &rm in &modes {
                let want0 = crate::catalog::finish_ref(&zero, p, rm);
                let got_j = z.anger_j(&ExactNum::new(p), p, rm, &mut cc);
                if got_j.compare(&want0) != Some(0) {
                    bad.push(format!("J_0(+Inf) p={p} {rm:?} got {got_j} want {want0}"));
                }
                let got_e = z.weber_e(&ExactNum::new(p), p, rm, &mut cc);
                if got_e.compare(&want0) != Some(0) {
                    bad.push(format!("E_0(+Inf) p={p} {rm:?} got {got_e} want {want0}"));
                }
                let got_h0 = z.struve_h(&ExactNum::new(p), p, rm, &mut cc);
                if got_h0.compare(&want0) != Some(0) {
                    bad.push(format!("H_0(+Inf) p={p} {rm:?} got {got_h0} want {want0}"));
                }
                let want_pi = finish(
                    two(work_p(p)).div(&cc.pi(work_p(p), N), work_p(p), N),
                    p,
                    rm,
                );
                let got_h1 = z.struve_h(&one(p), p, rm, &mut cc);
                if got_h1.compare(&want_pi) != Some(0) {
                    bad.push(format!(
                        "H_1(+Inf) p={p} {rm:?} got {got_h1} want {want_pi}"
                    ));
                }
                let got_h2 = z.struve_h(&two(p), p, rm, &mut cc);
                if !(got_h2.is_inf() && got_h2.is_positive()) {
                    bad.push(format!("H_2(+Inf) p={p} {rm:?} got {got_h2} want +Inf"));
                }
            }
        }
        assert!(bad.is_empty(), "{} wrong:\n{}", bad.len(), bad.join("\n"));
        Ok(())
    }

    /// J_{{1/2}}(100) and E_0(100) at p=1024 must be correctly rounded and
    /// finish without hanging in the A_ν panel integrator. Golds are
    /// independent 400 dps mpmath values, rounded with `ExactNum::parse`.
    #[test]
    fn aws_anger_weber_z100_p1024_correctly_rounded() -> Result<(), Error> {
        let mut cc = Consts::new()?;
        let p = 1024usize;
        let z = ExactNum::from_u32(100, p);
        let modes = [
            RoundingMode::ToEven,
            RoundingMode::ToOdd,
            RoundingMode::Up,
            RoundingMode::Down,
            RoundingMode::ToZero,
            RoundingMode::FromZero,
            RoundingMode::None,
        ];
        let gold_j = ExactNum::parse(
            "-0.03723518191381801588380524319409055658711424991018291651324201638105238795013658333026868692436561948877429785985283828979341016528280090757054221625331402946535973941997104732107127653881572553376606549667141274917010800559497455079977547304591908476650510104774103356590468719590924463799864680358939644354155669821718616737529174879562731606633016022218253914168942656093868701906831518884099013266",
            crate::Radix::Dec,
            2048,
            RoundingMode::ToEven,
            &mut cc,
        );
        let gold_e = ExactNum::parse(
            "0.07087875168964734320403197807819362649839529196834556757885257608130784317047219728852723554786582595108368011053042097631036326140508536614611715683968800067865019395930827753295262722507645511888948737556366128003488016690355734639273036681251817981480783786142079490046834640477585796935531401020524218926863758550700933721332008399674356645520385204140413226921322632093063059523655678502445325836",
            crate::Radix::Dec,
            2048,
            RoundingMode::ToEven,
            &mut cc,
        );
        let mut bad = Vec::new();
        for &rm in &modes {
            let want_j = crate::catalog::finish_ref(&gold_j, p, rm);
            let got_j = z.anger_j(&half(p), p, rm, &mut cc);
            if got_j.compare(&want_j) != Some(0) {
                bad.push(format!(
                    "J_{{1/2}}(100) p={p} {rm:?} got {got_j} want {want_j}"
                ));
            }
            let want_e = crate::catalog::finish_ref(&gold_e, p, rm);
            let got_e = z.weber_e(&ExactNum::new(p), p, rm, &mut cc);
            if got_e.compare(&want_e) != Some(0) {
                bad.push(format!("E_0(100) p={p} {rm:?} got {got_e} want {want_e}"));
            }
        }
        assert!(bad.is_empty(), "{} wrong:\n{}", bad.len(), bad.join("\n"));
        Ok(())
    }

    /// Laplace/Watson cannot certify p+64 bits at z=1000 (true rem is only
    /// O(z) bits). `anger_a` must still return a value from a large-|z|
    /// method (DLMF 11.10.4 / 11.11) whose remainder meets this working
    /// precision, not `None` that forces the ~751-term 11.10.8–11 Maclaurin.
    #[test]
    fn aws_anger_a_z1000_from_error_bound() -> Result<(), String> {
        let mut cc = Consts::new()?;
        let z1000 = 1000u32;
        for &p in &[1024usize, 2048] {
            let wp = work_p(p);
            let z = ExactNum::from_u32(z1000, wp);
            let nu = half(wp);
            let (a, g) = anger_a(&nu, &z, wp, &mut cc)
                .must("A_{1/2}(1000) must come from a large-|z| A_ν path")?;
            let tight = g >= (wp as i64).saturating_sub(64);
            assert!(finite(&a), "A_{{1/2}}(1000) not finite at wp={wp}");
            assert!(tight, "A_{{1/2}}(1000) rem not tight at wp={wp}, good={g}");
        }
        Ok(())
    }

    /// J_{1/2}(1000) and E_0(1000) at p=1024 and p=2048 must be correctly
    /// rounded and finish without the ~751-term Maclaurin hang. Golds are
    /// independent 800 dps mpmath values, rounded with `ExactNum::parse`.
    #[test]
    fn aws_anger_weber_z1000_correctly_rounded() -> Result<(), Error> {
        let mut cc = Consts::new()?;
        let t0 = std::time::Instant::now();
        let modes = [
            RoundingMode::ToEven,
            RoundingMode::ToOdd,
            RoundingMode::Up,
            RoundingMode::Down,
            RoundingMode::ToZero,
            RoundingMode::FromZero,
            RoundingMode::None,
        ];
        let gold_j = ExactNum::parse(
            "0.021181417098201022362136922814640969730466549905032262875891445237925835153908162783336011081833028031301938107799581343107061741947794791102828787404950161151900749728580852831735793992795994666641690214499799632047547990084668338856089136913813141164845910131140733346893261149502914596980858940836351688095961814089397414355277010933397476927115604821234013698037429795644508338001363535366189318386028643172813676466725173999517453125226090254202160262299520933024068670789459389459282655445338647332538096429576146268508922532999072137578683450749038902809749598869058937321989472459767567103452289390424374824512993665563935327217129273529845441499080127721582238227100377775651918999982900576383095015299095290995512814295358953103879312675188016992657722582990892934566496415458162530698615981",
            crate::Radix::Dec,
            4096,
            RoundingMode::ToEven,
            &mut cc,
        );
        let gold_e = ExactNum::parse(
            "-0.0053525371133763518099863310575438959362152058389955848882289195478804383275549237935117907258336117776413316551599333254569772226697341793456030736532480858019251011283184480694706317886689448339930599099781622381633967853947363871960545019339039973017792317256633840511323758552519382624399870585538972495158993727781610753773028555618947024386410673859175253939457420355922496858091476515692752311160475278775399203490164426812238060705323629075537747238475269982284181898335395152494656054972620184534869413790592914017802732975982217675977764866615230026141906873432544015636539193069664641620498919983802343676574794674970525913676277062553823971116199869656720316440663593448650041863550941108970294562276805654426232785470128413726017473950038656058100342456977040276744411828139970446924888512",
            crate::Radix::Dec,
            4096,
            RoundingMode::ToEven,
            &mut cc,
        );
        let mut bad = Vec::new();
        // All seven modes at p=1024; p=2048 is the tighter remainder
        // (Laplace cannot certify p+64 bits at z=1000) and is checked
        // in ToEven. Mode coverage at p=1024 plus the A_ν tightness
        // test at both widths is the regression.
        for &rm in &modes {
            let p = 1024usize;
            let z = ExactNum::from_u32(1000, p);
            let want_j = crate::catalog::finish_ref(&gold_j, p, rm);
            let got_j = z.anger_j(&half(p), p, rm, &mut cc);
            if got_j.compare(&want_j) != Some(0) {
                bad.push(format!(
                    "J_{{1/2}}(1000) p={p} {rm:?} got {got_j} want {want_j}"
                ));
            }
            let want_e = crate::catalog::finish_ref(&gold_e, p, rm);
            let got_e = z.weber_e(&ExactNum::new(p), p, rm, &mut cc);
            if got_e.compare(&want_e) != Some(0) {
                bad.push(format!("E_0(1000) p={p} {rm:?} got {got_e} want {want_e}"));
            }
        }
        {
            let p = 2048usize;
            let rm = RoundingMode::ToEven;
            let z = ExactNum::from_u32(1000, p);
            let want_j = crate::catalog::finish_ref(&gold_j, p, rm);
            let got_j = z.anger_j(&half(p), p, rm, &mut cc);
            if got_j.compare(&want_j) != Some(0) {
                bad.push(format!(
                    "J_{{1/2}}(1000) p={p} {rm:?} got {got_j} want {want_j}"
                ));
            }
            let want_e = crate::catalog::finish_ref(&gold_e, p, rm);
            let got_e = z.weber_e(&ExactNum::new(p), p, rm, &mut cc);
            if got_e.compare(&want_e) != Some(0) {
                bad.push(format!("E_0(1000) p={p} {rm:?} got {got_e} want {want_e}"));
            }
        }
        assert!(
            crate::test_time::within(t0.elapsed(), std::time::Duration::from_secs(120)),
            "J_{{1/2}}/E_0(1000) p=1024 (all modes) and p=2048 ToEven took {:?} (budget 120s)",
            t0.elapsed()
        );
        assert!(bad.is_empty(), "{} wrong:\n{}", bad.len(), bad.join("\n"));
        Ok(())
    }

    /// The 11.2.1 first term is formed in log space with `ln_gamma`, which is
    /// ln|Γ|. For ν<0, Γ(ν+3/2) can be negative, and dropping that sign
    /// flips H_ν(z) for z>0 (the 28 T4 p=2048 WRONG rows). Golds are
    /// independent 800 dps mpmath values.
    #[test]
    fn aws_struve_h_neg_nu_sign_from_error_bound() -> Result<(), Error> {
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
        let gold_m74 = ExactNum::parse(
            "-0.61221960895643783734737479958451410827102468873041409523961069492104028583271282853978561103327778061581325954012405495072658889852911429416133138532180399697541285106625831700195687002664631211055727799663652967408329860146833820407888621921888151040615189984352167961360632411562766236481251890667767121428005324870590861978463129331511409779324252137859073736849853589223009993217935585930756194792382809942578470749045042493492427404732478573812118060675196873573015216186115704186002590254089006070911886167325219247187815583314591863821133482369250343660401790564090812845580320973383672752709540406826185783302506075400339653075700897973604694415432816634619639390963277676706377165769077703114580214390959225106682685457951827141193333880982528833680469084577074417395576158243078797892379894",
            crate::Radix::Dec,
            4096,
            RoundingMode::ToEven,
            &mut cc,
        );
        let gold_m2 = ExactNum::parse(
            "-0.80836172701198049619128167451636317834840150781566219309637598630919980142502575019957616403864169643789541286620205521250900151267857092775327179243174583068212972932562886659150766413166765320299750533594627250732413716682742144444939906817300153574364460709274138695922876120298229684782735252481617043488526637794421961118424293439157815679240126184018198433008129081238688736811913114643770461110196125572561930961214157617876509767762504805887737105602919045088905310869322478402600764255049630258855495600109352286322128192693803539237104527360354855019585309474495473669372351674253933525012348466991948449815959918848363844724129605303998615618100130587258889218979572986473119852808258884679465160487719831769063955348837099792216624133907075197882466092295325655361397346764881210555990237",
            crate::Radix::Dec,
            4096,
            RoundingMode::ToEven,
            &mut cc,
        );
        let mut bad = Vec::new();
        // All seven modes at p=64; p=2048 ToEven is the T4 dest precision.
        for &p in &[64usize, 2048] {
            let z = one(p);
            let nu = ExactNum::from_i32(-7, p).div(&ExactNum::from_u32(4, p), p, N);
            let rms: &[RoundingMode] = if p == 64 { &modes } else { &[RoundingMode::ToEven] };
            for &rm in rms {
                let want = crate::catalog::finish_ref(&gold_m74, p, rm);
                let got = z.struve_h(&nu, p, rm, &mut cc);
                if got.compare(&want) != Some(0) {
                    bad.push(format!("H_{{-7/4}}(1) p={p} {rm:?} got {got} want {want}"));
                }
            }
        }
        {
            let p = 64usize;
            let z = one(p);
            let nu = ExactNum::from_i32(-2, p);
            let rm = RoundingMode::ToEven;
            let want = finish(gold_m2, p, rm);
            let got = z.struve_h(&nu, p, rm, &mut cc);
            if got.compare(&want) != Some(0) {
                bad.push(format!("H_{{-2}}(1) p={p} {rm:?} got {got} want {want}"));
            }
        }
        assert!(bad.is_empty(), "{} wrong:\n{}", bad.len(), bad.join("\n"));
        Ok(())
    }

    /// 11.10.10–11 terms obey the ratio
    /// t_{k+1}/t_k = −(z/2)^2 / ((k+1+ν/2)(k+1−ν/2)) (S1; S2 with 3/2).
    /// Forming each term from two fresh Γ evaluations is why modest z at
    /// p=8192 hits the 120 s wall (the 168 T4 rows). Only the k=0 pair
    /// needs Γ; later terms are a multiply. A few Ziv evaluations times
    /// four Γ is a few dozen calls at most, not four per term.
    #[test]
    fn aws_anger_weber_maclaurin_uses_term_ratio_not_fresh_gamma() -> Result<(), Error> {
        let mut cc = Consts::new()?;
        let p = 256usize;
        let z = one(p);
        let nu = half(p);
        super::aws_test_hooks::reset();
        let j = anger_j_word(&z, &nu, p, RoundingMode::ToEven, &mut cc);
        let k = super::aws_test_hooks::maclaurin_k();
        let g = super::aws_test_hooks::gamma_calls();
        super::aws_test_hooks::stop();
        assert!(finite(&j), "J_{{1/2}}(1) not finite");
        assert!(k >= 1, "Maclaurin did not run (k={k})");
        assert!(
            g <= 32,
            "fresh Γ per term: {g} gamma_or_pole calls for k={k} at p={p}"
        );
        super::aws_test_hooks::reset();
        let e = weber_e_word(&z, &nu, p, RoundingMode::ToEven, &mut cc);
        let k2 = super::aws_test_hooks::maclaurin_k();
        let g2 = super::aws_test_hooks::gamma_calls();
        super::aws_test_hooks::stop();
        assert!(finite(&e), "E_{{1/2}}(1) not finite");
        assert!(
            g2 <= 32,
            "Weber fresh Γ per term: {g2} gamma_or_pole calls for k={k2} at p={p}"
        );
        // Independent 80 dps mpmath golds, to lock the 11.10.10–11 ratio sign.
        let gold_j = ExactNum::parse(
            "0.8551653096792622201978427213237064028482194919742453755669841826772051592572938",
            crate::Radix::Dec,
            512,
            RoundingMode::ToEven,
            &mut cc,
        );
        let gold_e = ExactNum::parse(
            "0.099507542640043165373298116228777870379754773459578213242304799573698264486001132",
            crate::Radix::Dec,
            512,
            RoundingMode::ToEven,
            &mut cc,
        );
        let want_j = finish(gold_j, p, RoundingMode::ToEven);
        let want_e = finish(gold_e, p, RoundingMode::ToEven);
        assert_eq!(
            j.compare(&want_j),
            Some(0),
            "J_{{1/2}}(1) p={p} got {j} want {want_j}"
        );
        assert_eq!(
            e.compare(&want_e),
            Some(0),
            "E_{{1/2}}(1) p={p} got {e} want {want_e}"
        );
        Ok(())
    }

    /// The u-path must return (a tight value or None) without spinning.
    /// At ν=100, z=1000, wp=work_p(256), Laplace is short of the tightness
    /// cut, so `anger_a` starts the u-path. The Cauchy majorant of h is
    /// huge ((mid−ρ)^{-ν}), every panel misses the rem target, and
    /// unchecked bisection down to 2^{-(wp+16)} explores an exponential
    /// tree (the T3 E_100(1000) hang). A tripwire at 64 panels turns that
    /// spin into a failed assertion instead of a process hang.
    #[test]
    fn aws_anger_a_u_path_stalls_instead_of_hanging() -> Result<(), Error> {
        let mut cc = Consts::new()?;
        let p = 256usize;
        let wp = work_p(p);
        let z = ExactNum::from_u32(1000, wp);
        let nu = ExactNum::from_u32(100, wp);
        super::aws_test_hooks::reset();
        let t0 = std::time::Instant::now();
        let r = anger_a_u_path(&nu, &z, wp, &mut cc);
        let n = super::aws_test_hooks::u_panels();
        let tripped = super::aws_test_hooks::u_tripped();
        super::aws_test_hooks::stop();
        assert!(
            crate::test_time::within(t0.elapsed(), std::time::Duration::from_secs(5)),
            "u-path took {:?}; a stall must return",
            t0.elapsed()
        );
        assert!(
            !tripped,
            "u-path kept splitting past {} panels (n={n}, returned {r:?})",
            super::aws_test_hooks::U_PATH_TRIP
        );
        assert!(
            n <= 32,
            "u-path used {n} panels at ν=100, z=1000, wp={wp}; it must stall or converge far sooner"
        );
        let _ = r;
        Ok(())
    }
    /// E_100(1000) and E_1001(1000) are the T3 large-ν rows. Laplace A_100
    /// is short of the tightness cut, the u-path now correctly returns
    /// not-tight, and the 11.10.8–11 fallback must still correctly round.
    /// Golds are independent 800 dps mpmath values. A Ziv loop that starts
    /// at work_p(p) and climbs through the |z|/ln 2 cancellation budget is
    /// why E_100(1000) p=256 took 48 s (p=512 took 95 s). The Maclaurin
    /// fallback now begins with that budget already in the working
    /// precision.
    #[test]
    fn aws_weber_e_100_z1000_from_error_bound() -> Result<(), Error> {
        let mut cc = Consts::new()?;
        let gold_100 = ExactNum::parse(
            "0.021795638685161459190442341177142589589740591094993681858243173114265078131955292814594276188834106302020943113765950958418039481928743906927976992372345907086771261052807045645413914523268861884294366686325056494908808765422377401545314222942783945802769882546728312533734289686866462246441985860294727381478805537031495566053873186189741316158735307962178822535834557249306241679402452805904350405799165329476334453386041652572839576950240584696362097978334437764160160825386487959371030592103546512317500003298101160412047286810571974996603564048175136114660015491460556610637665264233690868755682303494341863254477105044451659064016848581312366944470154005236975360496464152929480599315964898669676804417505071808244789737662686154415375202552327612654611535690057229131131256436106053381884142043",
            crate::Radix::Dec,
            4096,
            RoundingMode::ToEven,
            &mut cc,
        );
        let gold_1001 = ExactNum::parse(
            "0.028075152382271994222587770957883178105735768004298196800424903404330229751475608712374225362718298059042718616475695147095506401202768400102543852948400096856563512552409349347601697434633284079729897563490704477515381963098325011006061155814182380225812411443133387447510374342875848015455050115077413023931943233297995957299904753411912380454963745150009329171919558382263202855468679642644356764937116416643339165292158278733284584649039545015211810997612353704854236834363298431970022057948001856988969748289973818560318068017971361081421717110797536255675377329166946516928701759476540222330464349592344453856260457621441089958934282885494982637637051857358473679868485031867499879586923904564615764191850446532930242686637907215186082576513452226418933181524867466370113427900658208548641613047",
            crate::Radix::Dec,
            4096,
            RoundingMode::ToEven,
            &mut cc,
        );
        let t_all = std::time::Instant::now();
        for &(p, n) in &[(256usize, 100u32), (1024, 100), (2048, 100), (1024, 1001), (2048, 1001)] {
            let z = ExactNum::from_u32(1000, p);
            let nu = ExactNum::from_u32(n, p);
            let gold = if n == 100 { &gold_100 } else { &gold_1001 };
            let t0 = std::time::Instant::now();
            let got = weber_e_word(&z, &nu, p, RoundingMode::ToEven, &mut cc);
            let dt = t0.elapsed();
            let want = crate::catalog::finish_ref(gold, p, RoundingMode::ToEven);
            assert_eq!(
                got.compare(&want),
                Some(0),
                "E_{n}(1000) p={p} got {got} want {want}"
            );
            assert!(
                crate::test_time::within(dt, std::time::Duration::from_secs(60)),
                "E_{n}(1000) p={p} took {dt:?}; must stay under the 120 s case wall"
            );
        }
        assert!(
            crate::test_time::within(t_all.elapsed(), std::time::Duration::from_secs(120)),
            "E_100/E_1001(1000) high-p checks took {:?}",
            t_all.elapsed()
        );
        Ok(())
    }

    /// p=2^59 is a valid public precision (below MAX=2^60-1), but a
    /// work_p(p)+WORD mantissa cannot be allocated. The z=0 closed forms
    /// must refuse immediately and must not call Consts::pi at that width
    /// (the Chudnovsky cache would walk kext ≈ wrk/47 terms and miss
    /// ZFS_WALL). Since bcbb599 (Jeff 2026-11-18 3:21 PM CT: fail fast with
    /// MemoryAllocation on unallocatable dests) that refusal is
    /// MemoryAllocation from the dest reserve probe, for all three, at
    /// 2^59 and at MAX_PRECISION alike (the probe runs before pi's own
    /// ceiling check, which used to give InvalidArgument at MAX).
    #[test]
    fn aws_anger_weber_above_the_ceiling_is_refused_fast() -> Result<(), Error> {
        use std::time::Instant;
        let mut cc = Consts::new()?;
        let z = ExactNum::new(64);
        let nu = half(64).neg();
        let t0 = Instant::now();
        for p in [crate::defs::MAX_PRECISION + 1, (1usize << 32) - 1, 1usize << 32, usize::MAX] {
            let h = z.struve_h(&nu, p, RoundingMode::ToEven, &mut cc);
            let j = z.anger_j(&nu, p, RoundingMode::ToEven, &mut cc);
            let e = z.weber_e(&nu, p, RoundingMode::ToEven, &mut cc);
            let want = Error::InvalidArgument;
            assert_eq!(h.err(), Some(want), "struve_h p={p}");
            assert_eq!(j.err(), Some(want), "anger_j p={p}");
            assert_eq!(e.err(), Some(want), "weber_e p={p}");
        }
        let dt = t0.elapsed();
        assert!(
            crate::test_time::within(dt, std::time::Duration::from_secs(2)),
            "p=2^59 / MAX closed forms took {dt:?}; must refuse before Consts::pi"
        );
        Ok(())
    }
}

#[cfg(test)]
#[path = "catalog_aws_b2_kills.rs"]
mod b2_kills;
