//! Complex Bessel \(J_\nu,Y_\nu,I_\nu,K_\nu\).

use crate::common::util::round_p;
use crate::complex_special::half_c;
use crate::complex_special::nan_pair;
use crate::complex_special::neg_c;
use crate::complex_special::pi_c;
use crate::complex_special::term_negligible;
use crate::complex_special::two_c;
use crate::complex_special::ziv_complex;
use crate::defs::Exponent;
use crate::defs::WORD_BIT_SIZE;
use crate::Consts;
use crate::Error;
use crate::ExactComplex;
use crate::ExactNum;
use crate::RoundingMode;
use core::ops::Neg;

#[path = "hypgeom_pfq.rs"]
mod hypgeom_pfq;

/// Use the power series when \(\lvert z\rvert\) is below this (and \(\lvert z\rvert^2\)
/// is large enough for the Hankel expansion only beyond destination precision).
const BESSEL_SERIES_THRESHOLD: u32 = 16;

fn abs_below(z: &ExactComplex, bound: u32, p: usize) -> bool {
    let a = z.abs_body(p, RoundingMode::None);
    let b = ExactNum::from_u32_body(bound, p);
    matches!(a.compare(&b), Some(c) if c < 0)
}

/// The Hankel expansion's smallest term is about \(e^{-2\lvert z\rvert}\) (2.885|z| bits), so it is
/// used only when \(\lvert z\rvert \ge 0.35(p+112)\) (covering the Ziv guard bits); below that the
/// power series is used with [`series_guard_bits`] extra precision.
/// Integer-order `Y` uses Arb's `J + K(iz) + phase` path once it beats the
/// `Y_0`/`Y_1` series. Official rustc 1.99.1 release, `Y_1(1+i)` on Pop:
/// dest 1024 series 4.9 ms vs JK 12.1 ms; dest 8192 JK 0.41 s vs series 2.03 s.
/// The switch is dest `≥ 4096`, between those two points. Below that the
/// series stays in use so lower-p rows do not regress.
fn use_y_int_jk(dest_p: usize) -> bool {
    dest_p >= 4096
}

fn use_bessel_series(z: &ExactComplex, dest_p: usize) -> bool {
    if abs_below(z, BESSEL_SERIES_THRESHOLD, dest_p) {
        return true;
    }
    let t = dest_p.saturating_add(112).saturating_mul(35) / 100;
    abs_below(z, t.min(u32::MAX as usize) as u32, dest_p)
}

/// Upper bound on `|z|` as an integer (`2^e` with `|z| < 2^e`), saturating.
fn abs_bound(z: &ExactComplex) -> usize {
    match z.abs_body(64, RoundingMode::None).exponent() {
        Some(e) if e > 0 => 1usize << (e as u32).min(40),
        _ => 1,
    }
}

/// Guard bits for the alternating \(J\)/\(Y\) power series, whose terms reach
/// \(\approx e^{\lvert z\rvert}\) while the result can be \(O(\lvert z\rvert^{-1/2})\):
/// `1.5·bound(|z|) + 16`.
///
/// Not used for \(I_\nu\). That series does not cancel against itself on the positive-real
/// axis; its guard is [`i_series_guard_bits`].
fn series_guard_bits(z: &ExactComplex) -> usize {
    abs_bound(z).saturating_mul(3) / 2 + 16
}

/// Fixed pad when the \(I\) series does not cancel. The 1.0.6 plan's 16–32 bit range
/// for a direct \({}_0F_1\) on \(\mathrm{Re}\,z>0\). 32 covers term-count rounding on
/// top of that range; it is not `1.5·|z|`.
const I_SERIES_PAD: usize = 32;

/// Real \(z>0\) and real \(\nu>-1\): every factor of \((z/2)^{2k}/(k!(\nu+1)_k)\) is positive,
/// so the running sum dominates each term.
fn i_terms_all_positive(z: &ExactComplex, nu: &ExactComplex) -> bool {
    if !z.im().is_zero() || !nu.im().is_zero() {
        return false;
    }
    if z.re().is_zero() || !z.re().is_positive() {
        return false;
    }
    let p = nu.re().precision().unwrap_or(64).max(64);
    let minus_one = ExactNum::from_i8_body(-1, p);
    matches!(nu.re().compare(&minus_one), Some(c) if c > 0)
}

/// Upper bound on \(\lceil(|z|-\mathrm{Re}\,z)/\ln 2\rceil\).
///
/// A term of size \(e^{\lvert z\rvert}\) exceeds a result of size \(e^{\mathrm{Re}\,z}\) by that
/// many bits. It is 0 for real positive \(z\). It is only a lower estimate near a zero of
/// \(I_\nu\) (the sum can be arbitrarily smaller than \(e^{\mathrm{Re}\,z}\)); the series
/// measures peak term versus the sum and raises the guard when this bound is short.
///
/// `diff < 2^e` and \(\log_2 e < 36744/25469\), so the value is strictly above the real quotient.
fn i_series_exp_cancel_bits(z: &ExactComplex) -> usize {
    let az = z.abs_body(64, RoundingMode::None);
    let diff = az.sub_body(z.re(), 64, RoundingMode::None);
    if diff.is_zero() || !diff.is_positive() {
        return 0;
    }
    let Some(e) = diff.exponent() else {
        return 0;
    };
    if e <= 0 {
        return 2;
    }
    let e = (e as u32).min(40);
    let bound = ((1u128 << e) * 36744) / 25469 + 1;
    usize::try_from(bound).unwrap_or(usize::MAX / 4)
}

/// Upper bound on \(\log_2\sum_k|t_k|\) for the \({}_0F_1(;\nu+1;z^2/4)\) terms (\(t_0=1\)) at real
/// \(\nu\ge0\): \((\nu+1)_k\ge(\nu+1)^k\), so \(\sum_k|t_k|\le e^{|z|^2/(4(\nu+1))}\), i.e. at most
/// \(\lceil\log_2 e\cdot|z|^2/(4(\nu+1))\rceil\) bits (\(\log_2 e<36744/25469\)). For \(\nu\gg|z|\) this is far
/// below \((|z|-\mathrm{Re}\,z)/\ln2\): 185 bits against 756,000 at \(\nu=2^{31}\), \(|z|=2^{20}\). `None` for
/// complex or negative \(\nu\), or past \(2^{40}\) bits.
fn i_series_nu_sum_bits(z: &ExactComplex, nu: &ExactComplex) -> Option<usize> {
    if !nu.im().is_zero() || nu.re().is_negative() {
        return None;
    }
    let up = RoundingMode::Up;
    let az = z.abs_body(64, up);
    let num = ExactNum::mul_ref_body(&az, &az, 64, up).mul_body(
        &ExactNum::from_word_body(36744, 64),
        64,
        up,
    );
    let den = ExactNum::add_ref_body(
        nu.re(),
        &ExactNum::from_u8_body(1, 64),
        64,
        RoundingMode::Down,
    )
    .mul_body(
        &ExactNum::from_word_body(4 * 25469, 64),
        64,
        RoundingMode::Down,
    );
    let b = num.div_body(&den, 64, up).to_i64(up).ok()?;
    if b > 1 << 40 {
        return None;
    }
    usize::try_from(b.max(0)).ok()
}

/// `ceil(log2 n)` for `n >= 1` (the term-count factor of the Group 2 rounding bound): `0` at `n = 1`.
fn ceil_log2(n: usize) -> i64 {
    i64::from(usize::BITS - n.saturating_sub(1).leading_zeros())
}

/// Upper bound \(e\) (\(\sum_{k\ge n}|t_k|<2^e\)) on the tail of the \({}_0F_1(;\nu+1;z^2/4)\) terms past
/// \(t_{n-1}\), real \(\nu\ge0\). \(|t_{n-1}|\) is bounded by the term recurrence in 64-bit directed rounding
/// (\(|z|^2/4\) up, \((\nu+1+k)(k+1)\) down); the ratio \(r_k=|z|^2/(4(\nu+1+k)(k+1))\) decreases in \(k\), so with
/// \(r=r_{n-1}<1\) the tail is at most \(|t_{n-1}|\,r/(1-r)\). `None` if \(r\ge1\) or \(\nu\) is not real
/// \(\ge0\): the tail is then not certified.
fn i_series_tail_exp(z: &ExactComplex, nu: &ExactComplex, n: usize) -> Option<Exponent> {
    if !nu.im().is_zero() || nu.re().is_negative() || n == 0 {
        return None;
    }
    let (up, down) = (RoundingMode::Up, RoundingMode::Down);
    let az = z.abs_body(64, up);
    let w = ExactNum::mul_ref_body(&az, &az, 64, up).ldexp_body(-2, 64, up);
    let den = |k: usize| {
        let a = ExactNum::add_ref_body(
            nu.re(),
            &ExactNum::from_word_body((k + 1) as crate::Word, 64),
            64,
            down,
        );
        a.mul_body(
            &ExactNum::from_word_body((k + 1) as crate::Word, 64),
            64,
            down,
        )
    };
    let mut m = ExactNum::from_word_body(1, 64);
    for k in 0..n - 1 {
        m = m.mul_body(&w, 64, up).div_body(&den(k), 64, up);
    }
    let r = ExactNum::div_ref_body(&w, &den(n - 1), 64, up);
    let one = ExactNum::from_word_body(1, 64);
    if r.abs_cmp(&one).is_none_or(|c| c >= 0) {
        return None;
    }
    let q = ExactNum::sub_ref_body(&one, &r, 64, down);
    let tail = m.mul_body(&r, 64, up).div_body(&q, 64, up);
    if tail.is_zero() {
        return Some(Exponent::MIN / 2);
    }
    tail.exponent()
}

/// The cancellation guard of the \(I_\nu\) series where its terms can cancel: the smaller of
/// [`i_series_exp_cancel_bits`] and [`i_series_nu_sum_bits`], and which one it was (`true`: the rigorous
/// [`i_series_nu_sum_bits`], checked after the sum against the size of the result).
fn i_series_cancel_bits(z: &ExactComplex, nu: &ExactComplex) -> (usize, bool) {
    let e = i_series_exp_cancel_bits(z);
    match i_series_nu_sum_bits(z, nu) {
        Some(b) if b < e => (b, true),
        _ => (e, false),
    }
}

/// Guard for the \({}_0F_1\) series of \(I_\nu\) on \(\mathrm{Re}\,z>0\).
///
/// Where terms do not cancel (real \(z>0\), real \(\nu>-1\)), this is [`I_SERIES_PAD`]
/// only. Where they can, it is that pad plus the \((|z|-\mathrm{Re}\,z)/\ln 2\) cancellation
/// bound above — not a blanket `1.5·|z|` from "terms reach \(e^{\lvert z\rvert}\) while the
/// result can be \(O(1)\)".
fn i_series_guard_bits(z: &ExactComplex, nu: &ExactComplex) -> usize {
    if i_terms_all_positive(z, nu) {
        I_SERIES_PAD
    } else {
        i_series_cancel_bits(z, nu).0.saturating_add(I_SERIES_PAD)
    }
}

/// Pad on the \(I_\nu\) series prefix \((z/2)^\nu/\Gamma(\nu+1)\) over the working precision.
const I_PREFIX_PAD: usize = 64;

/// Precision for the \(I_\nu\) series prefix: `work_p` plus [`I_PREFIX_PAD`] plus the bit length
/// of \(|\nu|\)'s exponent. The prefix is a single factor of the sum, so it takes no cancellation
/// guard; computing \(\Gamma(\nu+1)\) at the guarded width cost 757,120 bits and gigabytes at
/// \(\nu=x=2^{20}\).
fn i_series_prefix_bits(nu: &ExactComplex, work_p: usize) -> usize {
    let enu = term_mag_exp(nu).unwrap_or(0).max(0) as u64;
    work_p
        .saturating_add(I_PREFIX_PAD)
        .saturating_add((u64::BITS - enu.leading_zeros()) as usize)
}

/// Largest \(\log_2\) of the term count the \(I_\nu\) fallback of \(J_\nu\) may sum.
const I_SERIES_LOG2_TERMS_CAP: u64 = 24;

/// Largest \(\log_2(\text{terms})+\log_2(\text{cancellation guard bits})\) for that fallback.
const I_SERIES_LOG2_COST_CAP: u64 = 32;

/// \(\log_2\) bound on the terms of \({}_0F_1(;\nu+1;z^2/4)\) summed to `bits` bits. For real
/// \(\nu\ge0\) the term ratio is \(\lvert z\rvert^2/(4k(k+\nu))\), so the peak is at
/// \(k\le\min(\lvert z\rvert/2,\lvert z\rvert^2/(4\nu))\); otherwise the series also has to
/// run past \(k\approx\lvert\nu\rvert\). Past the peak a term at \(k\le N=2^t\) is smaller than the
/// one before by at most \(\log_2(N(N+\lvert\nu\rvert)/\lvert z^2/4\rvert)\le t+\max(t,e_\nu)-2e_z+5\)
/// bits, so falling `bits` bits takes at least the first \(2^t\) with \(2^t\) times that drop
/// reaching `bits` (\(\nu=2^{32}\), \(x=2^{20}\): peak \(2^8\), but \(2^{16}\) terms at 756,000 bits).
fn i_series_log2_terms(z: &ExactComplex, nu: &ExactComplex, bits: usize) -> u64 {
    // |z| rounded up: a working-precision `z` just below a power of two (the rotated Kelvin
    // argument at x = 2^18) must not lower the bound by a whole binade.
    let az = z.abs_body(64, RoundingMode::Up);
    let Some(ez) = az.exponent().filter(|_| !az.is_zero()) else {
        return 0;
    };
    let enu = term_mag_exp(nu).unwrap_or(0).max(0);
    let k = if nu.im().is_zero() && !nu.re().is_negative() {
        (ez - 1).min(2 * ez - 2 - (enu - 1).max(0))
    } else {
        (ez - 1).max(enu) + 1
    };
    let tail = (0..64i64)
        .find(|&t| ((t + t.max(enu) - 2 * ez + 5).max(1) as u128) << t >= bits as u128)
        .unwrap_or(64);
    k.max(tail).max(0) as u64
}

/// The \(I_\nu\) fallback of \(J_\nu\) (where the Hankel expansion diverges) would sum more than
/// \(2^{24}\) terms, or terms times cancellation guard past \(2^{30}\): \(\nu\ge2^{32}\) at
/// \(x<2^{61}\) walked up to `u32::MAX` terms, \(\nu=x=2^{20}\) needed a 443,000-bit guard.
/// Refused as `PrecisionRetryExhausted`, like the other unbounded large-order cases.
fn i_series_over_cost_cap(w: &ExactComplex, nu: &ExactComplex, work_p: usize) -> bool {
    let guard = i_series_guard_bits(w, nu) as u64;
    let k = i_series_log2_terms(w, nu, work_p.saturating_add(guard as usize));
    let g = u64::from(u64::BITS - guard.leading_zeros());
    k > I_SERIES_LOG2_TERMS_CAP || k + g > I_SERIES_LOG2_COST_CAP
}

/// Enough terms to pass the peak near \(k\approx\lvert z\rvert/2\) and the Gaussian tail.
/// The cap must not track the guard: a `1.5·|z|` guard made this accidentally large, and a
/// small guard must still be allowed to run \(O(|z|)\) terms.
fn term_mag_exp(t: &ExactComplex) -> Option<Exponent> {
    let at = t.abs_body(64, RoundingMode::None);
    if at.is_zero() {
        None
    } else {
        at.exponent()
    }
}

fn integer_nu(nu: &ExactComplex, _p: usize) -> Option<i32> {
    if !nu.im().is_zero() || !nu.re().is_int() {
        return None;
    }
    // Any integer that fits in i32. A fixed cap of 64 refused kei_100 (P9).
    nu.re().to_i32(RoundingMode::ToZero).ok()
}

fn harmonic(k: usize, p: usize) -> ExactNum {
    let mut h = ExactNum::new_body(p);
    for i in 1..=k {
        let t = ExactNum::from_u8_body(1, p).div_body(
            &ExactNum::from_u32_body(i as u32, p),
            p,
            RoundingMode::None,
        );
        h = h.add_body(&t, p, RoundingMode::None);
    }
    h
}

fn four_c(p: usize) -> ExactComplex {
    ExactComplex::from_real_body(ExactNum::from_u8_body(4, p), p)
}

fn cpx_tiny(z: &ExactComplex, p: usize) -> bool {
    let a = z.abs_body(64, RoundingMode::None);
    a.is_zero() || a.exponent().is_some_and(|e| e + (p as i64) < 0)
}

fn eight_c(p: usize) -> ExactComplex {
    ExactComplex::from_real_body(ExactNum::from_u8_body(8, p), p)
}

fn c_mag_exp(z: &ExactComplex) -> Option<Exponent> {
    let a = z.abs_body(64, RoundingMode::None);
    if a.is_zero() {
        None
    } else {
        a.exponent()
    }
}

/// Upper bound on \(2\mathrm{Re}(z)/\ln 2\), the bit cancellation in \(I_{-\nu}-I_\nu\).
///
/// \(\mathrm{Re}\,z<2^e\) and \(2/\ln 2<73488/25469\), so the bound is strictly above the quotient.
fn re_pair_cancel_bits(z: &ExactComplex) -> usize {
    let re = z.re();
    if !re.is_positive() {
        return 32;
    }
    let Some(e) = re.exponent() else {
        return 32;
    };
    if e <= 0 {
        return 32;
    }
    if e >= 128 {
        return usize::MAX;
    }
    let bound = ((1u128 << e) * 73488) / 25469 + 2;
    usize::try_from(bound).unwrap_or(usize::MAX)
}

/// Extra bits when \(\sin(\nu\pi)\) is small (near an integer order).
fn sin_nu_pi_loss(nu: &ExactComplex, cc: &mut Consts) -> Option<usize> {
    let p = 192;
    let mut n = nu.clone();
    n.set_precision_body(p, RoundingMode::None).ok()?;
    let s = n
        .mul_body(&pi_c(p, cc), p, RoundingMode::None)
        .sin_body(p, RoundingMode::None, cc);
    if s.is_nan() {
        return None;
    }
    let a = s.abs_body(64, RoundingMode::None);
    if a.is_zero() {
        return None;
    }
    let e = a.exponent()?;
    if e < -4096 {
        return None;
    }
    Some((8i64 - e).clamp(0, 4096) as usize)
}

fn i_diff_loss(ip: &ExactComplex, im: &ExactComplex, diff: &ExactComplex) -> usize {
    let ei = c_mag_exp(ip).into_iter().chain(c_mag_exp(im)).max();
    let Some(ei) = ei else {
        return 0;
    };
    let Some(ed) = c_mag_exp(diff) else {
        return usize::MAX;
    };
    (ei - ed + 8).max(0) as usize
}

/// `z > 0` real and `ν` real: every Bessel function is real there.
fn real_positive_axis(z: &ExactComplex, nu: &ExactComplex) -> bool {
    z.im().is_zero() && nu.im().is_zero() && !z.re().is_zero() && !z.re().is_negative()
}

/// Cut \((-\infty,0)\): \(\operatorname{Im} z=0\), \(\operatorname{Re} z<0\), real \(\nu\).
fn real_negative_axis(z: &ExactComplex, nu: &ExactComplex) -> bool {
    z.im().is_zero() && nu.im().is_zero() && z.re().is_negative()
}

/// C99: on a negative-real cut, the sign of a zero imaginary part selects the
/// side. `true` for the limit from above (Im z > 0, or Im z = +0 on the cut,
/// Arg → +π); `false` for the limit from below (Im z < 0, or Im z = −0 on
/// the cut, Arg → −π). Off the cut the two signed-zero limits agree, so a
/// zero imag with Re z ≥ 0 uses the from-above formula (the identities that
/// rotate by ±π/2 stay off the cut they would otherwise land on).
fn from_above(z: &ExactComplex) -> bool {
    if z.im().is_zero() {
        !z.im().is_negative() || !z.re().is_negative() || z.re().is_zero()
    } else {
        !z.im().is_negative()
    }
}

/// Jeff 2026-11-18 10:37 CT: complex Bessel at a negative-real `z` with a
/// signed-zero imaginary part follows Arb's principal value (the from-above
/// sheet, Arg = +π). The sign of that zero is ignored on this cut only.
/// Returns a `+0` twin when `z` is on the cut from below; `None` otherwise.
/// Off-cut signed zeros and a nonzero imag are left alone, so `from_above`
/// and the rotation identities keep their existing meaning there.
fn principal_neg_real_cut(z: &ExactComplex) -> Option<ExactComplex> {
    if z.im().is_zero() && z.im().is_negative() && z.re().is_negative() && !z.re().is_zero() {
        let mut im = z.im().clone();
        im.set_sign(crate::Sign::Pos);
        Some(ExactComplex::new(z.re().clone(), im))
    } else {
        None
    }
}

/// Exact \(J_\nu(0)\) / \(I_\nu(0)\) that need no dest-sized mantissa:
/// \(J_0(0)=I_0(0)=1\), \(J_n(0)=I_n(0)=0\) for integer \(n\ne 0\), and \(0\)
/// when \(\operatorname{Re}\nu>0\). Non-integer \(\operatorname{Re}\nu<0\) is a
/// pole (`InvalidArgument`). Other orders (pure imaginary, etc.) return `None`.
fn is_half_odd_integer(x: &ExactNum) -> bool {
    let p = x.precision().unwrap_or(crate::DEFAULT_P);
    let twice = x.ldexp_ref_body(1, p, RoundingMode::None);
    twice.is_int() && !twice.ldexp_body(-1, p, RoundingMode::None).is_int()
}

/// Exact \(J_\nu(0)\) / \(I_\nu(0)\) that need no dest-sized mantissa:
/// \(J_0(0)=I_0(0)=1\), \(J_n(0)=I_n(0)=0\) for integer \(n\ne 0\), and \(0\)
/// when \(\operatorname{Re}\nu>0\) (DLMF 10.7.3 / 10.30.1: \((z/2)^\nu/\Gamma(\nu+1)\)).
///
/// Real non-integer \(\nu<0\) (Jeff 2026-11-22 8:33 PM CT: the signed one-sided limit per
/// DLMF): the leading term \((z/2)^\nu/\Gamma(\nu+1)\) of DLMF 10.2.2 / 10.25.2 dominates as
/// \(z\to0\) along the direction of the signed zeros (C99 Annex G `carg`: \(\arg(+0\pm0i)=\pm0\),
/// \(\arg(-0\pm0i)=\pm\pi\)). With \(n=\lfloor\nu\rfloor\) and \(f=\nu-n\in(0,1)\),
/// \(\operatorname{sgn}\Gamma(\nu+1)=(-1)^{n+1}\).
/// - \(z=+0\pm0i\): \(\operatorname{sgn}\Gamma(\nu+1)\cdot\infty\) (DLMF 10.7.3 / 10.30.1), so
///   \(-\infty\) for \(\nu\in(-2,-1),(-4,-3),\ldots\); the imaginary zero is
///   \(-\operatorname{sgn}\Gamma(\nu+1)\operatorname{sgn}(\operatorname{Im} z)\cdot 0\): along
///   \(z=r(1\pm i\epsilon)\), \(\arg(z/2)^\nu=\pm\nu\epsilon\) with \(\nu<0\) (Jeff 2026-11-22 ~11:58 PM CT:
///   match FLINT 3.6 `acb_bessel_j` / `acb_bessel_i` there).
/// - \(z=-0\pm0i\): \(J_\nu(ze^{\pm\pi i})=e^{\pm\nu\pi i}J_\nu(z)\) (DLMF 10.11.1; \(I\): 10.34.1),
///   so the limit is \(\operatorname{sgn}\Gamma(\nu+1)\,e^{\pm\nu\pi i}\cdot\infty\): real part
///   \(-\operatorname{sgn}\cos(\pi f)\cdot\infty\) (\(+0\) at half-odd \(\nu\), where it is exactly 0 on
///   the ray), imaginary part \(\mp\infty\).
///
/// FLINT 3.6 returns an indeterminate ball at exact 0 and mpmath returns \(+\infty\) for every
/// \(\nu\) (it drops the sign, land39 REF-CORRECTIONS RC-14); the signs above match FLINT 3.6
/// `acb_bessel_j` / `acb_bessel_i` along each direction (land39/final/pr40-fixes/b5). Other orders
/// (pure imaginary, etc.) return `None`.
fn bessel_ji_at_zero(nu: &ExactComplex, z: &ExactComplex) -> Option<ExactComplex> {
    if nu.im().is_zero() && nu.re().is_int() {
        if nu.re().is_zero() {
            return Some(crate::complex::compact_one());
        }
        return Some(crate::complex::compact_complex_zero(false, false));
    }
    if nu.re().is_positive() && !nu.re().is_zero() {
        return Some(crate::complex::compact_complex_zero(false, false));
    }
    if nu.im().is_zero() && nu.re().is_negative() && !nu.re().is_zero() {
        let (n_odd, frac) = floor_parity_and_frac_vs_half(nu.re())?;
        // sgn Γ(ν+1) = (−1)^(n+1): positive exactly when n = ⌊ν⌋ is odd.
        if !z.re().is_negative() {
            // Imaginary zero: −sgn Γ(ν+1)·sgn(Im z) (FLINT's direction: arg (z/2)^ν = ν·arg z, ν < 0).
            let im_neg = n_odd != z.im().is_negative();
            return Some(crate::complex::compact_inf(!n_odd, im_neg));
        }
        let re = match frac {
            core::cmp::Ordering::Less => crate::INF_NEG,
            core::cmp::Ordering::Greater => crate::INF_POS,
            core::cmp::Ordering::Equal => crate::complex::compact_signed_zero(false),
        };
        let im = if z.im().is_negative() { crate::INF_POS } else { crate::INF_NEG };
        return Some(ExactComplex::new(re, im));
    }
    None
}

/// For a finite non-integer `x`: whether \(n=\lfloor x\rfloor\) is odd, and how \(f=x-n\) compares with
/// \(1/2\). Exact: \(g=\lfloor 2x\rfloor=2n+\lfloor 2f\rfloor\), so \(f=1/2\) iff \(2x\) is an integer,
/// otherwise \(f>1/2\) iff \(g\) is odd, and \(n=\lfloor g/2\rfloor\). `None` if zf cannot form a step.
fn floor_parity_and_frac_vs_half(x: &ExactNum) -> Option<(bool, core::cmp::Ordering)> {
    let two = ExactNum::from_u8_body(2, crate::DEFAULT_P);
    let half = || {
        ExactNum::from_u8_body(1, crate::DEFAULT_P).ldexp_body(
            -1,
            crate::DEFAULT_P,
            RoundingMode::None,
        )
    };
    let twice = x.mul_full_prec(&two);
    if twice.is_nan() {
        return None;
    }
    let twice_int = twice.is_int();
    let g = twice.floor();
    let g_half = g.mul_full_prec(&half());
    if g_half.is_nan() {
        return None;
    }
    let frac = if twice_int {
        core::cmp::Ordering::Equal
    } else if g_half.is_int() {
        core::cmp::Ordering::Less
    } else {
        core::cmp::Ordering::Greater
    };
    let n_half = g_half.floor().mul_full_prec(&half());
    if n_half.is_nan() {
        return None;
    }
    Some((!n_half.is_int(), frac))
}

/// Compact \(Y_\nu(0)\) / \(K_\nu(0)\) from the DLMF leading term, no dest-sized
/// mantissa. The compact imaginary zero follows \(\operatorname{Im} z\).
///
/// - Integer \(Y_n(0)=-\infty\), \(K_n(0)=+\infty\) (DLMF 10.4.1 / 10.27.3).
/// - Real \(\nu\): \(K_\nu(0)=+\infty\) (DLMF 10.30.2 / 10.30.3). For non-real
///   \(\nu\), \((z/2)^{-\nu}\) has no unique direction at exact \(z=0\), so NaN.
/// - Real \(\operatorname{Re}\nu>0\): \(Y_\nu(0)=-\infty\) (DLMF 10.7.4).
/// - Real half-odd-integer \(\nu=-(k+1/2)\): the connection
///   \(Y_\nu=(J_\nu\cos\nu\pi-J_{-\nu})/\sin\nu\pi\) has \(\cos\nu\pi=0\),
///   so \(Y_\nu=(-1)^k J_{k+1/2}\to(-1)^k\,0\) (\(J_{k+1/2}(x)>0\) for small \(x>0\)).
///
/// Audit c-ruling R3 (Jeff 2026-12-06): the signed real limit \(x\to0^+\) on both zeros of `Re z`.
/// - Negative integer \(\nu=-n\): \(Y_{-n}=(-1)^nY_n\) (DLMF 10.4.1), so \(+\infty\) for odd \(n\).
/// - Other negative real \(\nu=-(k+f)\), \(0<f<1\), \(f\ne1/2\): \(Y_\nu\sim\cot(\nu\pi)(x/2)^\nu/\Gamma(1+\nu)\)
///   (DLMF 10.4.7 with 10.7.3), sign \((f<1/2\,?-1:+1)(-1)^k\).
fn bessel_yk_at_zero(nu: &ExactComplex, y: bool, z: &ExactComplex) -> ExactComplex {
    if nu.im().is_zero() && nu.re().is_int() {
        let odd_negative = nu.re().is_negative()
            && !nu
                .re()
                .rem(&ExactNum::from_u8_body(2, WORD_BIT_SIZE))
                .is_zero();
        return crate::complex::compact_inf(y && !odd_negative, z.im().is_negative());
    }
    if !y && nu.im().is_zero() {
        return crate::complex::compact_inf(false, z.im().is_negative());
    }
    if y && nu.im().is_zero() && nu.re().is_positive() {
        return crate::complex::compact_inf(true, z.im().is_negative());
    }
    if y && nu.im().is_zero() && is_half_odd_integer(nu.re()) {
        // 2nu = -(2k+1): rem(2nu, 4) is -1 for even k and -3 for odd k.
        let r = twice_rem_four(nu.re(), false);
        return crate::complex::compact_complex_zero(matches!(r, Ok(-3)), z.im().is_negative());
    }
    if y && nu.im().is_zero() && nu.re().is_negative() && !nu.re().is_inf() {
        // q = rem(floor(2nu), 4) in {-3, ..., 0}; floor(2nu) = -(2k + [f >= 1/2]) - 1, so q is 0 or -1 exactly
        // when (f < 1/2) == (k even), the negative-limit orders.
        if let Ok(q) = twice_rem_four(nu.re(), true) {
            return crate::complex::compact_inf(q >= -1, z.im().is_negative());
        }
    }
    nan_pair(Error::InvalidArgument)
}

/// `rem(2x, 4)` (of `floor(2x)` when `floor`) as an `i32`; exact at any size of `x`.
fn twice_rem_four(x: &ExactNum, floor: bool) -> Result<i32, Error> {
    let p = x.precision().unwrap_or(crate::DEFAULT_P);
    let twice = x.ldexp_ref_body(1, p, RoundingMode::None);
    let four = ExactNum::from_u8_body(4, WORD_BIT_SIZE);
    let r = if floor { twice.floor_ref().rem(&four) } else { twice.rem(&four) };
    r.to_i32(RoundingMode::ToZero)
}

/// Compact 0 at \(z=+\infty\pm 0i\) for finite \(\nu\): \(J_\nu,Y_\nu\to 0\)
/// (DLMF 10.7.8 / 10.17.3, amplitude \(O(z^{-1/2})\) in \(|\arg z|\le\pi-\delta\));
/// \(K_\nu(z)\sim\sqrt{\pi/(2z)}e^{-z}\to 0\) (DLMF 10.25.3 / 10.40.2,
/// \(|\arg z|<3\pi/2\)). Arg of \(+\infty\pm 0i\) is 0. Imaginary zero follows
/// \(\operatorname{Im} z\). Do not allocate a dest-sized buffer.
fn bessel_jyk_at_pos_inf(nu: &ExactComplex, z: &ExactComplex) -> Option<ExactComplex> {
    if z.re().is_inf_pos() && z.im().is_zero() && !nu.re().is_inf() && !nu.im().is_inf() {
        return Some(crate::complex::compact_complex_zero(
            false,
            z.im().is_negative(),
        ));
    }
    None
}

/// Exact integer in \([-64,64]\).
fn real_small_int(x: &ExactNum, _p: usize) -> Option<i32> {
    if !x.is_int() {
        return None;
    }
    x.to_i32(RoundingMode::ToZero).ok()
}

/// \(\cos(\nu\pi),\sin(\nu\pi)\) with exact zeros for integer / half-odd-integer \(\nu\).
fn cos_sin_nu_pi(nu: &ExactNum, p: usize, cc: &mut Consts) -> (ExactNum, ExactNum) {
    if let Some(n) = real_small_int(nu, p) {
        let one = ExactNum::from_u8_body(1, p);
        return if n % 2 == 0 {
            (one, ExactNum::new_body(p))
        } else {
            (one.neg(), ExactNum::new_body(p))
        };
    }
    let two = ExactNum::from_u8_body(2, p);
    if let Some(t) = real_small_int(&two.mul_body(nu, p, RoundingMode::None), p) {
        if t % 2 != 0 {
            // ν = t/2 = n+1/2, n = (t-1)/2; sin(νπ)=(-1)^n, cos=0.
            let n = (t - 1) / 2;
            let s = ExactNum::from_u8_body(1, p);
            return (ExactNum::new_body(p), if n % 2 == 0 { s } else { s.neg() });
        }
    }
    let pi = cc.pi_body(p, RoundingMode::None);
    let a = pi.mul_body(nu, p, RoundingMode::None);
    (
        a.cos_body(p, RoundingMode::None, cc),
        a.sin_body(p, RoundingMode::None, cc),
    )
}

/// Keeps the real part and sets the imaginary part to an exact zero.
fn real_part_only(v: ExactComplex, p: usize) -> ExactComplex {
    if v.is_nan() {
        return v;
    }
    let (re, _) = v.into_parts();
    ExactComplex::new(re, ExactNum::new_body(p))
}

/// \(e^{\nu\pi i}\) when `upper`, else \(e^{-\nu\pi i}\).
fn reflect_phase(nu: &ExactComplex, upper: bool, p: usize, cc: &mut Consts) -> ExactComplex {
    // Integer nu: e^{± n π i} = (-1)^n exactly, either sign.
    if let Some(n) = integer_nu(nu, p) {
        return if n % 2 == 0 {
            ExactComplex::one_body(p)
        } else {
            neg_c(ExactComplex::one_body(p))
        };
    }
    let pi_i = ExactComplex::new(ExactNum::new_body(p), cc.pi_body(p, RoundingMode::None));
    let a = nu.mul_body(&pi_i, p, RoundingMode::None);
    let a = if upper { a } else { neg_c(a) };
    a.exp_body(p, RoundingMode::None, cc)
}

/// \(e^{\pm\nu\pi i/2}\) (upper sign when `upper`). The product \(\nu\pi/2\) is formed with
/// `exponent(ν)` extra bits so its absolute error stays near \(2^{-p}\) for large \(|\nu|\).
fn quarter_turn_phase(nu: &ExactComplex, upper: bool, p: usize, cc: &mut Consts) -> ExactComplex {
    // Integer nu: e^{± n π i/2} is an exact power of i (i^n or i^{-n}).
    // A general exp leaves a tiny phase error that, times a huge I_n, becomes
    // a large absolute imag (J_100(1000i) leaked ~1e316 against a 1e430 real).
    if let Some(n) = integer_nu(nu, p) {
        let k = if upper { n as i64 } else { -(n as i64) };
        return ExactComplex::i_pow_u32(k.rem_euclid(4) as u32, p);
    }
    let e = nu
        .abs_body(64, RoundingMode::None)
        .exponent()
        .map_or(0, |e| usize::try_from(e.max(0)).unwrap_or(usize::MAX));
    let wp = round_p(p.saturating_add(e).saturating_add(16));
    let half_pi_i = ExactComplex::new(
        ExactNum::new_body(wp),
        cc.pi_body(wp, RoundingMode::None)
            .ldexp_body(-1, wp, RoundingMode::None),
    );
    let a = nu.mul_body(&half_pi_i, wp, RoundingMode::None);
    let a = if upper { a } else { neg_c(a) };
    a.exp_body(p, RoundingMode::None, cc)
}

/// Rounding mode for negation: round(−x, rm) = −round(x, neg_rounding(rm)).
fn neg_rounding(rm: RoundingMode) -> RoundingMode {
    match rm {
        RoundingMode::Up => RoundingMode::Down,
        RoundingMode::Down => RoundingMode::Up,
        _ => rm,
    }
}

impl ExactComplex {
    /// \(J_\nu(z)\). Entire for integer \(\nu\); cut on \((-\infty,0]\) otherwise.
    /// At \(z=0\): \(J_0(0)=1\), integer \(n\ne 0\) gives 0, \(\operatorname{Re}\nu>0\)
    /// gives 0, and real \(\nu<0\) gives \(+\infty\) (DLMF 10.7.3 / 10.30.1 one-sided \(z\to 0+\); official judge / mpmath; Paul call, not a Jeff ruling). At
    /// \(z=+\infty\pm 0i\), \(J_\nu=0\) (DLMF 10.7.8 / 10.17.3). On the cut \(\operatorname{Re} z<0\),
    /// \(\operatorname{Im} z=0\), both signs of a zero imaginary part take Arb's principal value (the limit from above, Arg = +π; Jeff 2026-11-18 10:37 CT). With real ν, that value is formed from the real kernels so algebraically zero parts stay zero.
    ///
    /// Accuracy: correctly-rounded
    pub fn bessel_j_nu(&self, nu: &Self, p: usize, rm: RoundingMode, cc: &mut Consts) -> Self {
        if !crate::defs::precision_in_range(p) {
            return crate::defs::Refuse::refused();
        }
        self.bessel_j_nu_body(nu, p, rm, cc)
    }

    /// Body of [`Self::bessel_j_nu`]: the same computation without the ceiling check, for the kernels at
    /// working widths up to `MAX_INTERNAL_WORKING_WIDTH`.
    pub(crate) fn bessel_j_nu_body(
        &self,
        nu: &Self,
        p: usize,
        rm: RoundingMode,
        cc: &mut Consts,
    ) -> Self {
        self.bessel_j_nu_k(nu, p, rm, cc, true)
    }

    /// [`Self::bessel_j_nu`] that never leaves the Hankel expansion (DLMF 10.17.3) for the `I_ν` power series: where
    /// the expansion gives up ([`Self::hankel_pq`] is `None`) the answer is `NaN(PrecisionRetryExhausted)`, and
    /// everywhere else it is [`Self::bessel_j_nu`] exactly. For callers whose `|z|` puts that series' peak term near
    /// `k ≈ |z|/2` beyond any budget.
    pub(crate) fn bessel_j_nu_hankel(
        &self,
        nu: &Self,
        p: usize,
        rm: RoundingMode,
        cc: &mut Consts,
    ) -> Self {
        self.bessel_j_nu_k(nu, p, rm, cc, false)
    }

    fn bessel_j_nu_k(
        &self,
        nu: &Self,
        p: usize,
        rm: RoundingMode,
        cc: &mut Consts,
        i_series: bool,
    ) -> Self {
        let this = self.exact_copy();
        let nu_c = nu.exact_copy();
        let inputs = self.inexact_accumulated() || nu.inexact_accumulated();
        Self::per_op(inputs, this.bessel_j_nu_word(&nu_c, p, rm, cc, i_series))
    }

    /// Implementation of [`Self::bessel_j_nu`] on operands without inexact history; `i_series = false` is
    /// [`Self::bessel_j_nu_hankel`].
    fn bessel_j_nu_word(
        &self,
        nu: &Self,
        p: usize,
        rm: RoundingMode,
        cc: &mut Consts,
        i_series: bool,
    ) -> Self {
        if self.is_nan() || nu.is_nan() {
            return nan_pair(Error::InvalidArgument);
        }
        if let Some(z) = principal_neg_real_cut(self) {
            return z.bessel_j_nu_word(nu, p, rm, cc, i_series);
        }
        // Exact z=0 values before any dest-sized allocation (incl. the dest-width
        // oddness test in the negative-integer reflection).
        if self.re().is_zero() && self.im().is_zero() {
            if let Some(v) = bessel_ji_at_zero(nu, self) {
                return v;
            }
        }
        if let Some(v) = bessel_jyk_at_pos_inf(nu, self) {
            return v;
        }
        if let Some(n) = crate::complex_special::nan_if_dest_unallocatable(p) {
            return n;
        }
        let dest = round_p(p);
        // DLMF 10.4.1: J_{−n}(z) = (−1)^n J_n(z). The generic series starts with 1/Γ(1−n),
        // a removable zero times a pole; reflect the integer order before evaluating it.
        if nu.im().is_zero() && nu.re().is_int() && nu.re().is_negative() && !nu.re().is_zero() {
            let pos = nu.neg_ref();
            let w = nu.re().precision().unwrap_or(dest).max(dest) + 64;
            let odd = !nu.re().ldexp_ref_body(-1, w, RoundingMode::None).is_int();
            let r = if odd { neg_rounding(rm) } else { rm };
            let v = self.bessel_j_nu_word(&pos, dest, r, cc, i_series);
            return if odd { neg_c(v) } else { v };
        }
        if real_negative_axis(self, nu) {
            return ziv_complex(dest, rm, |pw| self.bessel_neg_real_j(nu, pw, cc));
        }
        ziv_complex(dest, rm, |pw| {
            self.bessel_j_at_k(nu, pw, dest, cc, i_series)
        })
    }

    /// \(Y_\nu(z)\). Cut on \((-\infty,0]\). At \(z=0\), integer \(Y_n(0)=-\infty\) (DLMF 10.4.1),
    /// real \(\operatorname{Re}\nu>0\) gives \(-\infty\) (DLMF 10.7.4), and real half-odd-integer
    /// \(\nu=-1/2,-3/2,\ldots\) gives 0. At \(z=+\infty\pm 0i\), \(Y_\nu=0\) (DLMF 10.7.8 / 10.17.3).
    /// On the cut, both signs of a zero imaginary part take Arb's principal
    /// value, as for \(J_\nu\).
    ///
    /// # Precision
    ///
    /// - Algorithm: from \(J_ν\) (same series / Hankel switch; \(\mathrm{Re}\,z<0\) in the Hankel
    ///   regime via DLMF 10.11.2).
    /// - Bound: Ziv on each part (`MAX_PREC_RETRY`).
    /// - MPFR oracle: no.
    ///
    /// Accuracy: correctly-rounded
    pub fn bessel_y(&self, nu: &Self, p: usize, rm: RoundingMode, cc: &mut Consts) -> Self {
        if !crate::defs::precision_in_range(p) {
            return crate::defs::Refuse::refused();
        }
        self.bessel_y_body(nu, p, rm, cc)
    }

    /// Body of [`Self::bessel_y`]: the same computation without the ceiling check, for the kernels at
    /// working widths up to `MAX_INTERNAL_WORKING_WIDTH`.
    pub(crate) fn bessel_y_body(
        &self,
        nu: &Self,
        p: usize,
        rm: RoundingMode,
        cc: &mut Consts,
    ) -> Self {
        let this = self.exact_copy();
        let nu_c = nu.exact_copy();
        let inputs = self.inexact_accumulated() || nu.inexact_accumulated();
        Self::per_op(inputs, this.bessel_y_word(&nu_c, p, rm, cc))
    }

    /// Implementation of [`Self::bessel_y`] on operands without inexact history.
    fn bessel_y_word(&self, nu: &Self, p: usize, rm: RoundingMode, cc: &mut Consts) -> Self {
        if self.is_nan() || nu.is_nan() {
            return nan_pair(Error::InvalidArgument);
        }
        if self.re().is_zero() && self.im().is_zero() {
            return bessel_yk_at_zero(nu, true, self);
        }
        if let Some(z) = principal_neg_real_cut(self) {
            return z.bessel_y_word(nu, p, rm, cc);
        }
        if let Some(v) = bessel_jyk_at_pos_inf(nu, self) {
            return v;
        }
        if let Some(n) = crate::complex_special::nan_if_dest_unallocatable(p) {
            return n;
        }
        let dest = round_p(p);
        if real_negative_axis(self, nu) {
            return ziv_complex(dest, rm, |pw| self.bessel_neg_real_y(nu, pw, cc));
        }
        ziv_complex(dest, rm, |pw| self.bessel_y_at(nu, pw, dest, cc))
    }

    /// \(I_\nu(z)=i^{-\nu}J_\nu(iz)\). Same cut rules as \(J_\nu\) (on a negative-real cut, both signs of a
    /// zero imaginary part take Arb's principal value). For finite \(\nu\), \(z=+\infty\pm 0i\)
    /// is \(+\infty\) (DLMF 10.30.4: \(|\arg z|<\pi/2\), leading term \(e^z/\sqrt{2\pi z}\)).
    ///
    /// # Precision
    ///
    /// - Algorithm: via [`Self::bessel_j_nu`] of \(\pm iz\) (sign chosen by \(\mathrm{Im}\,z\), DLMF 10.27.6).
    /// - Bound: Ziv on each part (`MAX_PREC_RETRY`).
    /// - MPFR oracle: no.
    ///
    /// Accuracy: correctly-rounded
    pub fn bessel_i(&self, nu: &Self, p: usize, rm: RoundingMode, cc: &mut Consts) -> Self {
        if !crate::defs::precision_in_range(p) {
            return crate::defs::Refuse::refused();
        }
        self.bessel_i_body(nu, p, rm, cc)
    }

    /// Body of [`Self::bessel_i`]: the same computation without the ceiling check, for the kernels at
    /// working widths up to `MAX_INTERNAL_WORKING_WIDTH`.
    pub(crate) fn bessel_i_body(
        &self,
        nu: &Self,
        p: usize,
        rm: RoundingMode,
        cc: &mut Consts,
    ) -> Self {
        let this = self.exact_copy();
        let nu_c = nu.exact_copy();
        let inputs = self.inexact_accumulated() || nu.inexact_accumulated();
        Self::per_op(inputs, this.bessel_i_word(&nu_c, p, rm, cc))
    }

    /// Implementation of [`Self::bessel_i`] on operands without inexact history.
    fn bessel_i_word(&self, nu: &Self, p: usize, rm: RoundingMode, cc: &mut Consts) -> Self {
        if self.is_nan() || nu.is_nan() {
            return nan_pair(Error::InvalidArgument);
        }
        if let Some(z) = principal_neg_real_cut(self) {
            return z.bessel_i_word(nu, p, rm, cc);
        }
        // Exact z=0 values before any dest-sized allocation.
        if self.re().is_zero() && self.im().is_zero() {
            if let Some(v) = bessel_ji_at_zero(nu, self) {
                return v;
            }
        }
        // DLMF 10.30.4: I_ν(z) ∼ e^z/√(2πz) as |z|→∞ in |arg z|<π/2. z = +∞±0i
        // has arg 0, so the value is +∞ (imaginary part → 0). The series path
        // through (z/2)^ν / Γ(ν+1) refuses an infinite base as InvalidArgument.
        // Compact +∞: do not allocate a dest-sized imaginary zero.
        if self.re().is_inf_pos() && self.im().is_zero() && !nu.re().is_inf() && !nu.im().is_inf() {
            return crate::complex::compact_inf(false, self.im().is_negative());
        }
        if let Some(n) = crate::complex_special::nan_if_dest_unallocatable(p) {
            return n;
        }
        let dest = round_p(p);
        // DLMF 10.27.1: I_{−n}(z) = I_n(z) for any integer n.
        if nu.im().is_zero() && nu.re().is_int() && nu.re().is_negative() && !nu.re().is_zero() {
            return self.bessel_i_word(&nu.neg_ref(), dest, rm, cc);
        }
        if real_positive_axis(self, nu) {
            // I_ν(x) is real for x > 0 and real ν; the rotation through J_ν(−ix) leaves a rounding
            // residue in the imaginary part that Ziv can never certify as zero.
            return ziv_complex(dest, rm, |pw| {
                real_part_only(self.bessel_i_at(nu, pw, dest, cc), pw)
            });
        }
        if real_negative_axis(self, nu) {
            return ziv_complex(dest, rm, |pw| self.bessel_neg_real_i(nu, pw, cc));
        }
        ziv_complex(dest, rm, |pw| self.bessel_i_at(nu, pw, dest, cc))
    }

    /// \(K_\nu(z)=(\pi/2)\,i^{\nu+1}H_\nu^{(1)}(iz)\). Cut on \((-\infty,0]\). For real \(\nu\),
    /// \(K_\nu(0)=+\infty\) (DLMF 10.27.3 / 10.30.2 / 10.30.3). For non-real \(\nu\) the leading
    /// term \((z/2)^{-\nu}\) has no unique direction at exact \(z=0\). At \(z=+\infty\pm 0i\),
    /// \(K_\nu=0\) (DLMF 10.25.3 / 10.40.2).
    /// On the cut, both signs of a zero imaginary part take Arb's principal value, as for
    /// \(J_\nu\) and \(I_\nu\). Real \(z>0\) with real \(\nu\) gives an exact zero
    /// imaginary part (likewise [`Self::bessel_i`]). On the cut with real ν, both signs of a zero imag use the principal (from-above) formula.
    ///
    /// # Precision
    ///
    /// - Algorithm: for non-integer \(\nu\) and \(\mathrm{Re}\,z>0\) inside the series regime,
    ///   DLMF 10.27.4, \(K_\nu=\pi(I_{-\nu}-I_\nu)/(2\sin\nu\pi)\), with the guard set by the
    ///   \(e^{2\mathrm{Re}\,z}\) cancellation. Otherwise
    ///   \(H^{(1)}_\nu(iz)\) or \(H^{(2)}_\nu(-iz)\) by the sign of \(\mathrm{Im}\,z\)
    ///   (DLMF 10.27.8). Where that expansion diverges (\(|\nu|^2\gtrsim|z|\)), forward
    ///   recurrence in \(\nu\) (DLMF 10.29.1) from \(\nu-\lfloor\mathrm{Re}\,\nu\rfloor\).
    /// - Bound: Ziv on each part (`MAX_PREC_RETRY`).
    /// - MPFR oracle: no.
    ///
    /// Accuracy: correctly-rounded
    pub fn bessel_k(&self, nu: &Self, p: usize, rm: RoundingMode, cc: &mut Consts) -> Self {
        if !crate::defs::precision_in_range(p) {
            return crate::defs::Refuse::refused();
        }
        self.bessel_k_body(nu, p, rm, cc)
    }

    /// Body of [`Self::bessel_k`]: the same computation without the ceiling check, for the kernels at
    /// working widths up to `MAX_INTERNAL_WORKING_WIDTH`.
    pub(crate) fn bessel_k_body(
        &self,
        nu: &Self,
        p: usize,
        rm: RoundingMode,
        cc: &mut Consts,
    ) -> Self {
        let this = self.exact_copy();
        let nu_c = nu.exact_copy();
        let inputs = self.inexact_accumulated() || nu.inexact_accumulated();
        Self::per_op(inputs, this.bessel_k_word(&nu_c, p, rm, cc))
    }

    /// Implementation of [`Self::bessel_k`] on operands without inexact history.
    fn bessel_k_word(&self, nu: &Self, p: usize, rm: RoundingMode, cc: &mut Consts) -> Self {
        if self.is_nan() || nu.is_nan() {
            return nan_pair(Error::InvalidArgument);
        }
        if self.re().is_zero() && self.im().is_zero() {
            return bessel_yk_at_zero(nu, false, self);
        }
        if let Some(z) = principal_neg_real_cut(self) {
            return z.bessel_k_word(nu, p, rm, cc);
        }
        if let Some(v) = bessel_jyk_at_pos_inf(nu, self) {
            return v;
        }
        if let Some(n) = crate::complex_special::nan_if_dest_unallocatable(p) {
            return n;
        }
        let dest = round_p(p);
        // DLMF 10.27.3: K_{−ν}(z) = K_ν(z), for arbitrary complex ν; canonicalize to Re ν ≥ 0.
        if nu.re().is_negative() && !nu.re().is_zero() {
            return self.bessel_k_word(&nu.neg_ref(), dest, rm, cc);
        }
        if real_positive_axis(self, nu) {
            // K_ν(x) is real for x > 0 and real ν (see `bessel_i`).
            // Past the series/Hankel switch the real kernel (asymptotic, or the I-connection
            // with a 2.885|x| guard) is used; the complex path is the fallback.
            return ziv_complex(dest, rm, |pw| {
                if !use_bessel_series(self, dest) {
                    let k = self.re().bessel_k_body(nu.re(), pw, RoundingMode::None, cc);
                    if !k.is_nan() {
                        return ExactComplex::from_real_body(k, pw);
                    }
                }
                real_part_only(self.bessel_k_at(nu, pw, dest, cc), pw)
            });
        }
        if real_negative_axis(self, nu) {
            return ziv_complex(dest, rm, |pw| self.bessel_neg_real_k(nu, pw, cc));
        }
        ziv_complex(dest, rm, |pw| self.bessel_k_at(nu, pw, dest, cc))
    }

    /// On the cut: \(J_\nu(-x+0i)=e^{i\nu\pi}J_\nu(x)\), \(J_\nu(-x-0i)=e^{-i\nu\pi}J_\nu(x)\).
    fn bessel_neg_real_j(&self, nu: &Self, p: usize, cc: &mut Consts) -> Self {
        let negated;
        let x = if self.re().is_negative() {
            negated = self.re().neg_via_mul();
            &negated
        } else {
            self.re()
        };
        let nure = nu.re();
        let jx = x.bessel_j_nu_body(nure, p, RoundingMode::None, cc);
        let (c, s) = cos_sin_nu_pi(nure, p, cc);
        let s = if from_above(self) { s } else { s.neg() };
        ExactComplex::new(
            c.mul_body(&jx, p, RoundingMode::None),
            s.mul_body(&jx, p, RoundingMode::None),
        )
    }

    /// On the cut: \(Y_\nu(-x+0i)=e^{-i\nu\pi}Y_\nu(x)+2i\cos(\nu\pi)J_\nu(x)\),
    /// \(Y_\nu(-x-0i)=e^{i\nu\pi}Y_\nu(x)-2i\cos(\nu\pi)J_\nu(x)\).
    fn bessel_neg_real_y(&self, nu: &Self, p: usize, cc: &mut Consts) -> Self {
        let negated;
        let x = if self.re().is_negative() {
            negated = self.re().neg_via_mul();
            &negated
        } else {
            self.re()
        };
        let nure = nu.re();
        let jx = x.bessel_j_nu_body(nure, p, RoundingMode::None, cc);
        let yx = x.bessel_y_body(nure, p, RoundingMode::None, cc);
        let (c, s) = cos_sin_nu_pi(nure, p, cc);
        let two = ExactNum::from_u8_body(2, p);
        let im = two
            .mul_body(&c, p, RoundingMode::None)
            .mul_body(&jx, p, RoundingMode::None)
            .sub_body(
                &s.mul_body(&yx, p, RoundingMode::None),
                p,
                RoundingMode::None,
            );
        let im = if from_above(self) { im } else { im.neg() };
        let re = c.mul_body(&yx, p, RoundingMode::None);
        ExactComplex::new(re, im)
    }

    /// On the cut: \(I_\nu(-x+0i)=e^{i\nu\pi}I_\nu(x)\), \(I_\nu(-x-0i)=e^{-i\nu\pi}I_\nu(x)\).
    fn bessel_neg_real_i(&self, nu: &Self, p: usize, cc: &mut Consts) -> Self {
        let negated;
        let x = if self.re().is_negative() {
            negated = self.re().neg_via_mul();
            &negated
        } else {
            self.re()
        };
        let nure = nu.re();
        let ix = x.bessel_i_body(nure, p, RoundingMode::None, cc);
        let (c, s) = cos_sin_nu_pi(nure, p, cc);
        let s = if from_above(self) { s } else { s.neg() };
        ExactComplex::new(
            c.mul_body(&ix, p, RoundingMode::None),
            s.mul_body(&ix, p, RoundingMode::None),
        )
    }

    /// On the cut: \(K_\nu(-x+0i)=e^{-i\nu\pi}K_\nu(x)-i\pi I_\nu(x)\),
    /// \(K_\nu(-x-0i)=e^{i\nu\pi}K_\nu(x)+i\pi I_\nu(x)\).
    fn bessel_neg_real_k(&self, nu: &Self, p: usize, cc: &mut Consts) -> Self {
        let negated;
        let x = if self.re().is_negative() {
            negated = self.re().neg_via_mul();
            &negated
        } else {
            self.re()
        };
        let nure = nu.re();
        let ix = x.bessel_i_body(nure, p, RoundingMode::None, cc);
        let kx = x.bessel_k_body(nure, p, RoundingMode::None, cc);
        let (c, s) = cos_sin_nu_pi(nure, p, cc);
        let pi = cc.pi_body(p, RoundingMode::None);
        let re = c.mul_body(&kx, p, RoundingMode::None);
        let im = pi
            .mul_body(&ix, p, RoundingMode::None)
            .add_body(
                &s.mul_body(&kx, p, RoundingMode::None),
                p,
                RoundingMode::None,
            )
            .neg();
        let im = if from_above(self) { im } else { im.neg() };
        ExactComplex::new(re, im)
    }

    fn bessel_j_at(&self, nu: &Self, work_p: usize, dest_p: usize, cc: &mut Consts) -> Self {
        self.bessel_j_at_k(nu, work_p, dest_p, cc, true)
    }

    /// [`Self::bessel_j_at`]; with `i_series = false`, `NaN(PrecisionRetryExhausted)` where the Hankel expansion gives
    /// up instead of the `I_ν` series.
    fn bessel_j_at_k(
        &self,
        nu: &Self,
        work_p: usize,
        dest_p: usize,
        cc: &mut Consts,
        i_series: bool,
    ) -> Self {
        if self.re().is_zero() && self.im().is_zero() {
            return match integer_nu(nu, work_p) {
                Some(0) => ExactComplex::one_body(work_p),
                Some(_) => ExactComplex::zero_body(work_p),
                None => nan_pair(Error::InvalidArgument),
            };
        }
        if use_bessel_series(self, dest_p) {
            return self.bessel_j_series(nu, work_p + series_guard_bits(self), cc);
        }
        // Pure imaginary z: DLMF 10.27.6, J_ν(iy)=e^{±νπi/2} I_ν(±y). The I series
        // on a real positive argument keeps algebraically zero parts at exact 0.
        // Hankel on the axis leaves a tiny phase error that becomes a huge leak
        // once |I_ν(y)| is large (J_5(1000i) real part ~1e337).
        if self.re().is_zero() && !self.im().is_zero() {
            return self.bessel_j_via_i(nu, work_p, dest_p, cc);
        }
        let hankel = if self.re().is_negative() && !self.re().is_zero() {
            // The Hankel expansion holds only for |arg z| < π; for Re z < 0 continue from −z
            // (DLMF 10.11.1): J_ν(z) = e^{±νπi} J_ν(−z), upper sign from above
            // (Im z > 0 or Im z = +0). C99: Im z = −0 takes the lower sign.
            let upper = from_above(self);
            self.neg_via_mul().bessel_hankel_j(nu, work_p, cc).map(|j| {
                reflect_phase(nu, upper, work_p, cc).mul_body(&j, work_p, RoundingMode::None)
            })
        } else {
            self.bessel_hankel_j(nu, work_p, cc)
        };
        match hankel {
            Some(j) => j,
            None if i_series => self.bessel_j_via_i(nu, work_p, dest_p, cc),
            None => nan_pair(Error::PrecisionRetryExhausted),
        }
    }

    /// DLMF 10.27.6 read backwards: \(J_\nu(z)=e^{\pm\nu\pi i/2}I_\nu(\mp iz)\), upper sign
    /// from above (Im z > 0 or Im z = +0). C99: Im z = −0 takes the lower sign. The
    /// rotated argument has \(\mathrm{Re}\ge0\), and the \(I\) series measures its own
    /// cancellation (peak term against the sum), so this holds where the Hankel
    /// expansion diverges (\(|\nu|^2\gtrsim|z|\)).
    fn bessel_j_via_i(&self, nu: &Self, work_p: usize, dest_p: usize, cc: &mut Consts) -> Self {
        let upper = from_above(self);
        let rot = if upper {
            neg_c(ExactComplex::i_body(work_p))
        } else {
            ExactComplex::i_body(work_p)
        };
        let w = rot.mul_body(self, work_p, RoundingMode::None);
        if i_series_over_cost_cap(&w, nu, work_p) {
            return nan_pair(Error::PrecisionRetryExhausted);
        }
        let iv = w.bessel_i_series(nu, work_p, dest_p, cc);
        if iv.is_nan() {
            return iv;
        }
        quarter_turn_phase(nu, upper, work_p, cc).mul_body(&iv, work_p, RoundingMode::None)
    }

    fn bessel_y_at(&self, nu: &Self, work_p: usize, dest_p: usize, cc: &mut Consts) -> Self {
        if let Some(n) = integer_nu(nu, work_p) {
            return self.bessel_y_int(n, work_p, dest_p, cc);
        }
        if use_bessel_series(self, dest_p) {
            self.bessel_y_nonint(nu, work_p, dest_p, cc)
        } else {
            self.bessel_hankel_y_any(nu, work_p, cc)
                .unwrap_or_else(|| nan_pair(Error::PrecisionRetryExhausted))
        }
    }

    /// Hankel-regime \(Y_\nu\) for any \(\arg z\). For \(\mathrm{Re}\,z<0\) (DLMF 10.11.2 with
    /// \(m=\pm1\)): \(Y_\nu(z)=e^{\mp\nu\pi i}Y_\nu(-z)\pm2i\cos(\nu\pi)J_\nu(-z)\), upper sign
    /// from above (Im z > 0 or Im z = +0). C99: Im z = −0 takes the lower sign.
    ///
    /// `None` when the Hankel expansion does not converge (see [`Self::hankel_pq`]).
    fn bessel_hankel_y_any(&self, nu: &Self, work_p: usize, cc: &mut Consts) -> Option<Self> {
        if !self.re().is_negative() || self.re().is_zero() {
            return self.bessel_hankel_y(nu, work_p, cc);
        }
        let upper = from_above(self);
        let w = self.neg_via_mul();
        let y = w.bessel_hankel_y(nu, work_p, cc)?;
        let j = w.bessel_hankel_j(nu, work_p, cc)?;
        let pi = pi_c(work_p, cc);
        let cos_nu_pi =
            nu.mul_body(&pi, work_p, RoundingMode::None)
                .cos_body(work_p, RoundingMode::None, cc);
        let two_i = ExactComplex::new(
            ExactNum::new_body(work_p),
            ExactNum::from_u8_body(2, work_p),
        );
        let corr = two_i
            .mul_body(&cos_nu_pi, work_p, RoundingMode::None)
            .mul_body(&j, work_p, RoundingMode::None);
        let corr = if upper { corr } else { neg_c(corr) };
        Some(
            reflect_phase(nu, !upper, work_p, cc)
                .mul_body(&y, work_p, RoundingMode::None)
                .add_body(&corr, work_p, RoundingMode::None),
        )
    }

    fn bessel_i_at(&self, nu: &Self, work_p: usize, dest_p: usize, cc: &mut Consts) -> Self {
        if self.re().is_zero() && self.im().is_zero() {
            return match integer_nu(nu, work_p) {
                Some(0) => ExactComplex::one_body(work_p),
                Some(n) if n > 0 => ExactComplex::zero_body(work_p),
                _ => nan_pair(Error::InvalidArgument),
            };
        }
        if !self.re().is_negative() && !self.re().is_zero() {
            return self.bessel_i_series(nu, work_p, dest_p, cc);
        }
        // DLMF 10.27.6: I_ν(z) = e^{∓νπi/2} J_ν(z e^{±πi/2}), the upper sign for
        // −π < arg z ≤ π/2 and the lower for −π/2 < arg z ≤ π. C99: Im z = −0 is
        // arg = −π, approached from the lower half-plane, so the upper sign
        // (valid as arg → −π+). Im z = +0 is arg = +π, lower sign. Picking by
        // the sign of Im z, including a signed zero, keeps the rotated argument
        // off the J cut.
        let upper = self.im().is_negative();
        let rot = if upper {
            ExactComplex::i_body(work_p)
        } else {
            neg_c(ExactComplex::i_body(work_p))
        };
        let w = rot.mul_body(self, work_p, RoundingMode::None);
        let j = w.bessel_j_at(nu, work_p, dest_p, cc);
        // DLMF upper sign on the rotation uses e^{-νπi/2} = quarter_turn_phase(_, false).
        quarter_turn_phase(nu, !upper, work_p, cc).mul_body(&j, work_p, RoundingMode::None)
    }

    /// \(I_\nu(z)=(z/2)^\nu/\Gamma(\nu+1)\,{}_0F_1(;\nu+1;z^2/4)\) for \(\mathrm{Re}\,z>0\).
    ///
    /// The guard is [`i_series_guard_bits`] (a 32-bit pad when every term is positive,
    /// otherwise pad plus cancellation). It is not [`series_guard_bits`]. If the summed
    /// peak still exceeds the result by more than that guard — \(I_\nu\) near a zero, where
    /// \((|z|-\mathrm{Re}\,z)/\ln 2\) is only a lower bound — the sum is repeated with the
    /// measured peak-versus-result gap.
    fn bessel_i_series(&self, nu: &Self, work_p: usize, dest_p: usize, cc: &mut Consts) -> Self {
        let _ = dest_p;
        let positive = i_terms_all_positive(self, nu);
        let mut guard = i_series_guard_bits(self, nu);
        let prefix_p = i_series_prefix_bits(nu, work_p);
        if positive {
            return self
                .sum_bessel_i_series(nu, work_p.saturating_add(guard), prefix_p, cc)
                .0;
        }
        let rigorous = i_series_cancel_bits(self, nu).1;
        let guard_limit = guard
            .saturating_mul(4)
            .saturating_add(work_p)
            .saturating_add(64);
        loop {
            let (sum, peak_exp, sum_exp) =
                self.sum_bessel_i_series(nu, work_p.saturating_add(guard), prefix_p, cc);
            if sum.is_nan() {
                return sum;
            }
            let measured = match (peak_exp, sum_exp) {
                (Some(pe), Some(se)) => (pe - se + 1).max(0) as usize,
                (Some(_), None) => guard.saturating_add(work_p),
                _ => 0,
            };
            let need = measured.saturating_add(I_SERIES_PAD);
            if need <= guard {
                return sum;
            }
            let next = need.min(guard_limit);
            if guard >= guard_limit || next <= guard {
                // The rigorous path does not return a sum it could not certify.
                return if rigorous { nan_pair(Error::PrecisionRetryExhausted) } else { sum };
            }
            guard = next;
        }
    }

    /// One pass of the \({}_0F_1\) series at working precision `wp`, the prefix
    /// \((z/2)^\nu/\Gamma(\nu+1)\) at `prefix_p` (see [`i_series_prefix_bits`]).
    /// Returns the sum, the binary exponent of the largest term, and the exponent of the sum.
    fn sum_bessel_i_series(
        &self,
        nu: &Self,
        wp: usize,
        prefix_p: usize,
        cc: &mut Consts,
    ) -> (Self, Option<Exponent>, Option<Exponent>) {
        // I_ν(z) = (z/2)^ν / Γ(ν+1) · ₀F₁(;ν+1;z²/4), 0F1 via Arb pfq_sum_bs.
        // Only the 0F1 terms cancel; the prefix is one factor and needs no cancellation guard.
        let half = self.mul_body(&half_c(wp), wp, RoundingMode::None);
        let pow = half.pow_body(nu, prefix_p, RoundingMode::None, cc);
        let a = ExactComplex::one_body(wp).add_body(nu, wp, RoundingMode::None);
        let g = a.gamma_body(prefix_p, RoundingMode::None, cc);
        let prefix = pow.div_body(&g, prefix_p, RoundingMode::None);
        let w = half.mul_body(&half, wp, RoundingMode::None);
        let (f, n) = hypgeom_pfq::hypgeom_0f1_n(&a, &w, wp);
        let sum = prefix.mul_body(&f, wp, RoundingMode::None);
        let sum_exp = term_mag_exp(&sum);
        // Peak-term cancellation: the (|z| − Re z)/ln 2 estimate (the caller already pads the working width with
        // it plus I_SERIES_PAD), or, where it is smaller, the rigorous bound 2^b on Σ|t_k| against the 0F1 value
        // itself, so that a sum below 2^(b − guard + pad) is repeated wider.
        let (b, rigorous) = i_series_cancel_bits(self, nu);
        if rigorous {
            // Group 2 premise (NOTES): |f_hat - f| <= 2^(b + 6 + ceil(log2 n) - wp) + tail, n <= 2^(wp - 9).
            let fe = term_mag_exp(&f);
            // `n` is `None` only where the 0F1 refused (`sum` is NaN and the caller returns it); `z = 0` never takes
            // this branch (no cancellation bits).
            let Some(n) = n else {
                return (sum, None, fe);
            };
            let lg = ceil_log2(n);
            let tail = i_series_tail_exp(self, nu, n);
            let (Some(te), true) = (tail, lg + 9 <= wp as i64) else {
                return (nan_pair(Error::PrecisionRetryExhausted), None, None);
            };
            let round_e = b as i64 + 6 + lg;
            let peak = round_e.max(te.saturating_add(wp as i64));
            return (sum, Some(peak + 1), fe);
        }
        let peak_exp = sum_exp.map(|se| se + b as i64);
        (sum, peak_exp, sum_exp)
    }

    fn bessel_k_at(&self, nu: &Self, work_p: usize, dest_p: usize, cc: &mut Consts) -> Self {
        if self.re().is_negative() && !self.re().is_zero() {
            return self.bessel_k_left_half(nu, work_p, dest_p, cc);
        }
        if use_bessel_series(self, dest_p) {
            // J±iY cancels ~3|z| bits here and builds both J_±ν. The I connection
            // is a direct 0F1; only the final subtraction needs the e^{2 Re z} guard.
            // Integer ν cannot use the I connection (sin(νπ)=0); use the K_0 series
            // plus the wronskian / recurrence, same as the real kernel.
            if let Some(n) = integer_nu(nu, work_p) {
                if let Some(k) = self.bessel_k_integer_series(n, work_p, cc) {
                    return k;
                }
            }
            if let Some(k) = self.bessel_k_from_i(nu, work_p, cc) {
                return k;
            }
        }
        // DLMF 10.27.8: K_ν(z) = (πi/2) e^{νπi/2} H⁽¹⁾_ν(iz) for −π < arg z ≤ π/2 and
        // K_ν(z) = −(πi/2) e^{−νπi/2} H⁽²⁾_ν(−iz) for −π/2 < arg z ≤ π; chosen by the sign of Im z.
        // In the series regime J and Y are ≈ e^{|z|} while K ≈ e^{−Re z}: add 3|z| guard bits.
        // In the Hankel regime H⁽¹,²⁾ are formed directly (no J ± iY cancellation).
        // C99: Im z > 0 or Im z = +0 takes the second form (valid up to arg z = π);
        // Im z < 0 or Im z = −0 takes the first form (arg → −π).
        let second = from_above(self);
        let rot = if second {
            neg_c(ExactComplex::i_body(work_p))
        } else {
            ExactComplex::i_body(work_p)
        };
        let w = rot.mul_body(self, work_p, RoundingMode::None);
        let h = if use_bessel_series(&w, dest_p) {
            let wp = work_p + abs_bound(self).saturating_mul(3) + 16;
            let j = w.bessel_j_at(nu, wp, dest_p, cc);
            let y = w.bessel_y_at(nu, wp, dest_p, cc);
            let iy = ExactComplex::i_body(wp).mul_body(&y, wp, RoundingMode::None);
            if second {
                j.sub_body(&iy, wp, RoundingMode::None)
            } else {
                j.add_body(&iy, wp, RoundingMode::None)
            }
        } else {
            match w.bessel_hankel_h(nu, !second, work_p, cc) {
                Some(h) => h,
                None => return self.bessel_k_recur(nu, work_p, dest_p, cc),
            }
        };
        let half_pi_i = ExactComplex::new(
            ExactNum::new_body(work_p),
            cc.pi_body(work_p, RoundingMode::None)
                .ldexp_body(-1, work_p, RoundingMode::None),
        );
        let pre = half_pi_i.mul_body(
            &quarter_turn_phase(nu, !second, work_p, cc),
            work_p,
            RoundingMode::None,
        );
        let pre = if second { neg_c(pre) } else { pre };
        pre.mul_body(&h, work_p, RoundingMode::None)
    }

    /// \(K_\nu\) where the Hankel expansion at order \(\nu\) diverges (\(|\nu|^2\gtrsim|z|\)):
    /// forward recurrence DLMF 10.29.1, \(K_{\mu+1}=K_{\mu-1}+(2\mu/z)K_\mu\), from
    /// \(\mu_0=\nu-n\), \(n=\lfloor\mathrm{Re}\,\nu\rfloor\ge2\). \(K\) is the dominant
    /// solution in \(\mu\) (the other is \(I_\mu\), which falls), so each step adds a
    /// rounding of relative size \(2^{-wp}\) and earlier errors do not grow against \(K\);
    /// \(\log_2 n+16\) guard bits cover the \(n\) steps. The start orders have
    /// \(\mathrm{Re}\,\mu<2\), where the expansion converges past the series switch.
    /// DLMF 10.34.2 with `m = ±1` and `w = −z` (`Re w > 0`):
    /// `K_ν(z) = e^{∓νπi} K_ν(w) ∓ πi I_ν(w)`, upper sign from above
    /// (Im z > 0 or Im z = +0). C99: Im z = −0 takes the lower sign.
    /// Used whenever `Re z < 0`, including in the series regime: integer-order
    /// `K` of a left-half argument (ker/kei of −700) used to skip the `K_0`
    /// series and form `J±iY` with a `3|z|`-bit guard, which hung at p=2048.
    fn bessel_k_left_half(&self, nu: &Self, work_p: usize, dest_p: usize, cc: &mut Consts) -> Self {
        let upper = from_above(self);
        let w = self.neg_via_mul();
        let kw = w.bessel_k_at(nu, work_p, dest_p, cc);
        let iw = w.bessel_i_series(nu, work_p, dest_p, cc);
        if kw.is_nan() {
            return kw;
        }
        if iw.is_nan() {
            return iw;
        }
        let e = nu
            .abs_body(64, RoundingMode::None)
            .exponent()
            .map_or(0, |e| usize::try_from(e.max(0)).unwrap_or(usize::MAX));
        let phase = reflect_phase(nu, !upper, round_p(work_p.saturating_add(e) + 16), cc);
        let pi_i = ExactComplex::new(
            ExactNum::new_body(work_p),
            cc.pi_body(work_p, RoundingMode::None),
        );
        let corr = pi_i.mul_body(&iw, work_p, RoundingMode::None);
        let kpart = phase.mul_body(&kw, work_p, RoundingMode::None);
        if upper {
            kpart.sub_body(&corr, work_p, RoundingMode::None)
        } else {
            kpart.add_body(&corr, work_p, RoundingMode::None)
        }
    }

    fn bessel_k_recur(&self, nu: &Self, work_p: usize, dest_p: usize, cc: &mut Consts) -> Self {
        if self.re().is_negative() && !self.re().is_zero() {
            return self.bessel_k_left_half(nu, work_p, dest_p, cc);
        }
        let Ok(n) = nu.re().to_u32(RoundingMode::Down) else {
            return nan_pair(Error::PrecisionRetryExhausted);
        };
        // The recurrence is n steps; no fixed work cap (P9). n is the order
        // itself, as a u32 (same index type as the real kernel's k_integer).
        if n < 2 {
            return nan_pair(Error::PrecisionRetryExhausted);
        }
        let wp = round_p(work_p + (u32::BITS - n.leading_zeros()) as usize + 16);
        let np = nu
            .re()
            .precision()
            .unwrap_or(wp)
            .max(nu.im().precision().unwrap_or(wp))
            .max(wp)
            .saturating_add(64);
        let nn = ExactComplex::from_real_body(ExactNum::from_u32_body(n, np), np);
        let nu0 = ExactComplex::sub_ref_body(nu, &nn, np, RoundingMode::None);
        let one = ExactComplex::one_body(np);
        let mut mu = ExactComplex::add_ref_body(&nu0, &one, np, RoundingMode::None);
        let mut km = self.bessel_k_at(&nu0, wp, dest_p, cc);
        let mut k = self.bessel_k_at(&mu, wp, dest_p, cc);
        if km.is_nan() {
            return km;
        }
        if k.is_nan() {
            return k;
        }
        let two_over_z = two_c(wp).div_body(self, wp, RoundingMode::None);
        for _ in 1..n {
            let step = two_over_z.mul_body(&mu, wp, RoundingMode::None).mul_body(
                &k,
                wp,
                RoundingMode::None,
            );
            let next = km.add_body(&step, wp, RoundingMode::None);
            km = k;
            k = next;
            mu = mu.add_body(&one, np, RoundingMode::None);
        }
        k
    }

    /// DLMF 10.27.4. `None` for integer \(\nu\) (the \(Y\) recurrence is the stable form)
    /// or when \(\sin(\nu\pi)\) is too small to guard.
    /// Integer-order \(K_n\) in the series regime: \(K_0\) from \(I_0\) and the
    /// \(\psi\)-series (DLMF 10.31.2), \(K_1\) from the wronskian, then the
    /// forward recurrence. Guard is [`re_pair_cancel_bits`] (the \(I_0\ln(z/2)\)
    /// cancellation).
    fn bessel_k_integer_series(&self, n: i32, work_p: usize, cc: &mut Consts) -> Option<Self> {
        let n = n.unsigned_abs();
        let guard = re_pair_cancel_bits(self).saturating_add(48);
        let acc = work_p.saturating_add(guard);
        if acc > crate::defs::MAX_INTERNAL_WORKING_WIDTH {
            return None;
        }
        let k0 = self.k0_series_c(acc, cc)?;
        if n == 0 {
            return Some(k0);
        }
        let k1 = self.k1_from_wronskian_c(&k0, acc, cc)?;
        if n == 1 {
            return Some(k1);
        }
        let mut km2 = k0;
        let mut km1 = k1;
        for m in 1..n {
            let two_m = ExactComplex::from_real_body(
                ExactNum::from_u32_body(m, acc).mul_body(
                    &ExactNum::from_u8_body(2, acc),
                    acc,
                    RoundingMode::None,
                ),
                acc,
            );
            let km = two_m
                .div_body(self, acc, RoundingMode::None)
                .mul_body(&km1, acc, RoundingMode::None)
                .add_body(&km2, acc, RoundingMode::None);
            if km.is_nan() {
                return None;
            }
            km2 = km1;
            km1 = km;
        }
        Some(km1)
    }

    fn k0_series_c(&self, p: usize, cc: &mut Consts) -> Option<Self> {
        let nu0 = ExactComplex::zero_body(p);
        let i0 = self.bessel_i_series(&nu0, p, p, cc);
        if i0.is_nan() {
            return None;
        }
        let half = self.mul_body(&half_c(p), p, RoundingMode::None);
        let z = half.mul_body(&half, p, RoundingMode::None);
        let mut fact = ExactComplex::one_body(p);
        let mut zk = ExactComplex::one_body(p);
        // ψ(1) = −γ. Do not go through digamma_at(1): that Stirling-shifts 1 up to
        // 2^{e_min−1}, which at p=65536 is 2^{40} steps and does not finish.
        let mut psi = ExactComplex::from_real_body(-cc.euler_gamma_body(p, RoundingMode::None), p);
        if psi.re().is_nan() {
            return None;
        }
        let mut sum = psi.clone();
        let mut k: u32 = 1;
        loop {
            let kk = ExactComplex::from_real_body(ExactNum::from_u32_body(k, p), p);
            fact = fact.mul_body(&kk, p, RoundingMode::None);
            zk = zk.mul_body(&z, p, RoundingMode::None);
            let rec = ExactComplex::one_body(p).div_body(&kk, p, RoundingMode::None);
            psi = psi.add_body(&rec, p, RoundingMode::None);
            let term = psi
                .div_body(
                    &fact.mul_body(&fact, p, RoundingMode::None),
                    p,
                    RoundingMode::None,
                )
                .mul_body(&zk, p, RoundingMode::None);
            sum = sum.add_body(&term, p, RoundingMode::None);
            if term_negligible(&term, p) {
                break;
            }
            k = k.checked_add(1)?;
        }
        if sum.is_nan() {
            return None;
        }
        let v = half
            .ln_body(p, RoundingMode::None, cc)
            .neg()
            .mul_body(&i0, p, RoundingMode::None)
            .add_body(&sum, p, RoundingMode::None);
        if v.is_nan() {
            None
        } else {
            Some(v)
        }
    }

    fn k1_from_wronskian_c(&self, k0: &Self, p: usize, cc: &mut Consts) -> Option<Self> {
        let nu0 = ExactComplex::zero_body(p);
        let nu1 = ExactComplex::one_body(p);
        let i0 = self.bessel_i_series(&nu0, p, p, cc);
        let i1 = self.bessel_i_series(&nu1, p, p, cc);
        if i0.is_nan() || i1.is_nan() || i0.re().is_zero() && i0.im().is_zero() {
            return None;
        }
        let v = ExactComplex::one_body(p)
            .div_body(self, p, RoundingMode::None)
            .sub_body(
                &i1.mul_body(k0, p, RoundingMode::None),
                p,
                RoundingMode::None,
            )
            .div_body(&i0, p, RoundingMode::None);
        if v.is_nan() {
            None
        } else {
            Some(v)
        }
    }

    fn bessel_k_from_i(&self, nu: &Self, work_p: usize, cc: &mut Consts) -> Option<Self> {
        if integer_nu(nu, work_p).is_some() {
            return None;
        }
        let sbits = sin_nu_pi_loss(nu, cc)?;
        let mut guard = re_pair_cancel_bits(self)
            .saturating_add(sbits)
            .saturating_add(48);
        loop {
            let acc = work_p.saturating_add(guard);
            if acc > crate::defs::MAX_INTERNAL_WORKING_WIDTH {
                return None;
            }
            let (k, loss) = self.k_i_diff(nu, acc, cc)?;
            if loss.saturating_add(32) <= guard {
                return Some(k);
            }
            let next = loss.saturating_add(64).max(guard.saturating_add(32));
            if next <= guard {
                return None;
            }
            guard = next;
        }
    }

    fn k_i_diff(&self, nu: &Self, acc: usize, cc: &mut Consts) -> Option<(Self, usize)> {
        let ip = self.bessel_i_series(nu, acc, acc, cc);
        let im = self.bessel_i_series(&nu.neg_via_mul(), acc, acc, cc);
        if ip.is_nan() || im.is_nan() {
            return None;
        }
        let diff = ExactComplex::sub_ref_body(&im, &ip, acc, RoundingMode::None);
        if diff.is_nan() {
            return None;
        }
        let loss = i_diff_loss(&ip, &im, &diff);
        let pi = pi_c(acc, cc);
        let s = nu
            .mul_body(&pi, acc, RoundingMode::None)
            .sin_body(acc, RoundingMode::None, cc);
        if s.is_nan() || cpx_tiny(&s, acc.min(4096)) {
            return None;
        }
        let k = pi
            .div_body(&two_c(acc), acc, RoundingMode::None)
            .mul_body(&diff, acc, RoundingMode::None)
            .div_body(&s, acc, RoundingMode::None);
        if k.is_nan() {
            None
        } else {
            Some((k, loss))
        }
    }

    fn bessel_j_series(&self, nu: &Self, p: usize, cc: &mut Consts) -> Self {
        // J_ν(z) = (z/2)^ν / Γ(ν+1) · ₀F₁(;ν+1;−z²/4). The 0F1 is Arb's
        // acb_hypgeom_pfq_direct / pfq_sum_bs (FLINT 3.6.0).
        let half = self.mul_body(&half_c(p), p, RoundingMode::None);
        let pow = half.pow_body(nu, p, RoundingMode::None, cc);
        let a = ExactComplex::one_body(p).add_body(nu, p, RoundingMode::None);
        let g = a.gamma_body(p, RoundingMode::None, cc);
        let prefix = pow.div_body(&g, p, RoundingMode::None);
        let w = neg_c(half.mul_body(&half, p, RoundingMode::None));
        let f = hypgeom_pfq::hypgeom_0f1(&a, &w, p);
        prefix.mul_body(&f, p, RoundingMode::None)
    }

    fn bessel_y_nonint(&self, nu: &Self, work_p: usize, dest_p: usize, cc: &mut Consts) -> Self {
        let nupi = nu.mul_body(&pi_c(work_p, cc), work_p, RoundingMode::None);
        let s = nupi.sin_body(work_p, RoundingMode::None, cc);
        if term_negligible(&s, work_p) {
            return nan_pair(Error::InvalidArgument);
        }
        let jp = self.bessel_j_at(nu, work_p, dest_p, cc);
        let jm = self.bessel_j_at(&nu.neg_via_mul(), work_p, dest_p, cc);
        let c = nupi.cos_body(work_p, RoundingMode::None, cc);
        jp.mul_body(&c, work_p, RoundingMode::None)
            .sub_body(&jm, work_p, RoundingMode::None)
            .div_body(&s, work_p, RoundingMode::None)
    }

    /// `i^n` for `n ≥ 0`, exact (cycle of length 4).
    fn i_pow_u32(n: u32, p: usize) -> Self {
        match n % 4 {
            0 => ExactComplex::one_body(p),
            1 => ExactComplex::i_body(p),
            2 => ExactComplex::from_real_body(ExactNum::from_i8_body(-1, p), p),
            _ => neg_c(ExactComplex::i_body(p)),
        }
    }

    /// Arb `phase(z)` for integer-order `Y`: `1` if `Re z ≥ 0` or `Im z < 0`,
    /// else `-3` (`Re z < 0` and `Im z ≥ 0`).
    fn y_int_jk_phase(z: &Self, p: usize) -> Self {
        if !z.re().is_negative() || z.im().is_negative() {
            ExactComplex::one_body(p)
        } else {
            ExactComplex::from_real_body(ExactNum::from_i8_body(-3, p), p)
        }
    }

    /// Integer-order `K_ν` that never calls `Y` (so the `Y` via `K(iz)` path
    /// cannot recurse). Left-half arguments use DLMF 10.34.2 plus the
    /// integer `K` series of `-z`.
    fn bessel_k_int_no_y(
        &self,
        n: i32,
        work_p: usize,
        dest_p: usize,
        cc: &mut Consts,
    ) -> Option<Self> {
        if self.re().is_negative() && !self.re().is_zero() {
            let upper = from_above(self);
            let w = self.neg_via_mul();
            let kw = w.bessel_k_integer_series(n, work_p, cc)?;
            let an = n.unsigned_abs();
            let nu = ExactComplex::from_real_body(ExactNum::from_u32_body(an, work_p), work_p);
            let iw = w.bessel_i_series(&nu, work_p, dest_p, cc);
            if iw.is_nan() {
                return None;
            }
            let e = nu
                .abs_body(64, RoundingMode::None)
                .exponent()
                .map_or(0, |e| usize::try_from(e.max(0)).unwrap_or(usize::MAX));
            let phase = reflect_phase(&nu, !upper, round_p(work_p.saturating_add(e) + 16), cc);
            let pi_i = ExactComplex::new(
                ExactNum::new_body(work_p),
                cc.pi_body(work_p, RoundingMode::None),
            );
            let corr = pi_i.mul_body(&iw, work_p, RoundingMode::None);
            let kpart = phase.mul_body(&kw, work_p, RoundingMode::None);
            let k = if upper {
                kpart.sub_body(&corr, work_p, RoundingMode::None)
            } else {
                kpart.add_body(&corr, work_p, RoundingMode::None)
            };
            if k.is_nan() {
                None
            } else {
                Some(k)
            }
        } else {
            self.bessel_k_integer_series(n, work_p, cc)
        }
    }

    /// Arb `acb_hypgeom_bessel_jy` integer path: `Y_n(z) = t − i·phase·J_n(z)`
    /// with `t = −2 K_n(i z) i^n / π`.
    fn bessel_y_int_via_jk(
        &self,
        n: i32,
        work_p: usize,
        dest_p: usize,
        cc: &mut Consts,
    ) -> Option<Self> {
        let an = n.unsigned_abs();
        let nu = ExactComplex::from_real_body(ExactNum::from_u32_body(an, work_p), work_p);
        let j = self.bessel_j_at(&nu, work_p, dest_p, cc);
        if j.is_nan() {
            return None;
        }
        let iz = ExactComplex::i_body(work_p).mul_body(self, work_p, RoundingMode::None);
        let k = iz.bessel_k_int_no_y(n, work_p, dest_p, cc)?;
        let two = ExactComplex::from_real_body(ExactNum::from_u8_body(2, work_p), work_p);
        let t = neg_c(
            two.mul_body(&k, work_p, RoundingMode::None)
                .mul_body(&Self::i_pow_u32(an, work_p), work_p, RoundingMode::None)
                .div_body(&pi_c(work_p, cc), work_p, RoundingMode::None),
        );
        let phase = Self::y_int_jk_phase(self, work_p);
        let y = t.sub_body(
            &ExactComplex::i_body(work_p)
                .mul_body(&phase, work_p, RoundingMode::None)
                .mul_body(&j, work_p, RoundingMode::None),
            work_p,
            RoundingMode::None,
        );
        if y.is_nan() {
            return None;
        }
        Some(if n < 0 && an % 2 == 1 { neg_c(y) } else { y })
    }

    fn bessel_y_int(&self, n: i32, work_p: usize, dest_p: usize, cc: &mut Consts) -> Self {
        let an = n.unsigned_abs();
        let y = if use_bessel_series(self, dest_p) {
            if use_y_int_jk(dest_p) {
                if let Some(y) = self.bessel_y_int_via_jk(n, work_p, dest_p, cc) {
                    return y;
                }
            }
            let wp = work_p + series_guard_bits(self);
            match an {
                0 => self.bessel_y0_series(wp, dest_p, cc),
                1 => self.bessel_y1_series(wp, dest_p, cc),
                _ => self.bessel_y_recurrence(an, wp, dest_p, cc),
            }
        } else {
            let nu = ExactComplex::from_real_body(ExactNum::from_u32_body(an, work_p), work_p);
            match self.bessel_hankel_y_any(&nu, work_p, cc) {
                Some(y) => y,
                None => return nan_pair(Error::PrecisionRetryExhausted),
            }
        };
        if n < 0 && an % 2 == 1 {
            neg_c(y)
        } else {
            y
        }
    }

    fn bessel_y_recurrence(&self, n: u32, work_p: usize, dest_p: usize, cc: &mut Consts) -> Self {
        let mut ym2 = self.bessel_y0_series(work_p, dest_p, cc);
        let mut ym1 = self.bessel_y1_series(work_p, dest_p, cc);
        for m in 1..n {
            let two_m =
                ExactComplex::from_real_body(ExactNum::from_u32_body(2 * m, work_p), work_p);
            let ym = two_m
                .div_body(self, work_p, RoundingMode::None)
                .mul_body(&ym1, work_p, RoundingMode::None)
                .sub_body(&ym2, work_p, RoundingMode::None);
            ym2 = ym1;
            ym1 = ym;
        }
        ym1
    }

    fn bessel_y0_series(&self, work_p: usize, dest_p: usize, cc: &mut Consts) -> Self {
        let two_pi = two_c(work_p).div_body(&pi_c(work_p, cc), work_p, RoundingMode::None);
        let half = self.mul_body(&half_c(work_p), work_p, RoundingMode::None);
        let j0 = self.bessel_j_at(&ExactComplex::zero_body(work_p), work_p, dest_p, cc);
        let g =
            ExactComplex::from_real_body(cc.euler_gamma_body(work_p, RoundingMode::None), work_p);
        let prefix = g.add_body(
            &half.ln_body(work_p, RoundingMode::None, cc),
            work_p,
            RoundingMode::None,
        );
        let z2 = half.mul_body(&half, work_p, RoundingMode::None);
        let mut fact = ExactNum::from_u8_body(1, work_p);
        let mut zk = ExactComplex::one_body(work_p);
        let mut sum = ExactComplex::zero_body(work_p);
        let mut m: u32 = 1;
        loop {
            fact = fact.mul_body(
                &ExactNum::from_u32_body(m, work_p),
                work_p,
                RoundingMode::None,
            );
            zk = zk.mul_body(&z2, work_p, RoundingMode::None);
            let h = harmonic(m as usize, work_p);
            let den = fact.sqr_body(work_p, RoundingMode::None);
            let mut term =
                ExactComplex::from_real_body(h.div_body(&den, work_p, RoundingMode::None), work_p)
                    .mul_body(&zk, work_p, RoundingMode::None);
            if m.is_multiple_of(2) {
                term = neg_c(term);
            }
            sum = sum.add_body(&term, work_p, RoundingMode::None);
            if term_negligible(&term, work_p) {
                break;
            }
            let Some(next) = m.checked_add(1) else {
                return nan_pair(Error::PrecisionRetryExhausted);
            };
            m = next;
        }
        two_pi.mul_body(
            &prefix.mul_body(&j0, work_p, RoundingMode::None).add_body(
                &sum,
                work_p,
                RoundingMode::None,
            ),
            work_p,
            RoundingMode::None,
        )
    }

    fn bessel_y1_series(&self, work_p: usize, dest_p: usize, cc: &mut Consts) -> Self {
        let nu1 = ExactComplex::one_body(work_p);
        let two_pi = two_c(work_p).div_body(&pi_c(work_p, cc), work_p, RoundingMode::None);
        let half = self.mul_body(&half_c(work_p), work_p, RoundingMode::None);
        let j1 = self.bessel_j_at(&nu1, work_p, dest_p, cc);
        let g =
            ExactComplex::from_real_body(cc.euler_gamma_body(work_p, RoundingMode::None), work_p);
        let prefix = g.add_body(
            &half.ln_body(work_p, RoundingMode::None, cc),
            work_p,
            RoundingMode::None,
        );
        let z2 = half.mul_body(&half, work_p, RoundingMode::None);
        let mut kfact = ExactNum::from_u8_body(1, work_p);
        let mut kp1fact = ExactNum::from_u8_body(1, work_p);
        let mut zk = ExactComplex::one_body(work_p);
        let mut sum = ExactComplex::zero_body(work_p);
        let mut k: u32 = 0;
        loop {
            let hk = harmonic(k as usize, work_p);
            let rec = ExactNum::from_u8_body(1, work_p).div_body(
                &ExactNum::from_u32_body(k.saturating_add(1), work_p),
                work_p,
                RoundingMode::None,
            );
            let hkp1 = rec.add_body(&hk, work_p, RoundingMode::None);
            let den = ExactNum::mul_ref_body(&kfact, &kp1fact, work_p, RoundingMode::None);
            let mut term = ExactComplex::from_real_body(
                hk.add_body(&hkp1, work_p, RoundingMode::None).div_body(
                    &den,
                    work_p,
                    RoundingMode::None,
                ),
                work_p,
            )
            .mul_body(&zk, work_p, RoundingMode::None);
            if k % 2 == 1 {
                term = neg_c(term);
            }
            sum = sum.add_body(&term, work_p, RoundingMode::None);
            if k > 0 && term_negligible(&term, work_p) {
                break;
            }
            let Some(kp) = k.checked_add(1) else {
                return nan_pair(Error::PrecisionRetryExhausted);
            };
            kfact = kfact.mul_body(
                &ExactNum::from_u32_body(kp, work_p),
                work_p,
                RoundingMode::None,
            );
            let Some(kp1) = kp.checked_add(1) else {
                return nan_pair(Error::PrecisionRetryExhausted);
            };
            kp1fact = kp1fact.mul_body(
                &ExactNum::from_u32_body(kp1, work_p),
                work_p,
                RoundingMode::None,
            );
            zk = zk.mul_body(&z2, work_p, RoundingMode::None);
            k = kp;
        }
        let a = two_pi.mul_body(
            &prefix.mul_body(&j1, work_p, RoundingMode::None),
            work_p,
            RoundingMode::None,
        );
        let b = two_c(work_p).div_body(
            &pi_c(work_p, cc).mul_body(self, work_p, RoundingMode::None),
            work_p,
            RoundingMode::None,
        );
        let c = self
            .div_body(
                &two_c(work_p).mul_body(&pi_c(work_p, cc), work_p, RoundingMode::None),
                work_p,
                RoundingMode::None,
            )
            .mul_body(&sum, work_p, RoundingMode::None);
        a.sub_body(&b, work_p, RoundingMode::None)
            .sub_body(&c, work_p, RoundingMode::None)
    }

    fn hankel_chi_omega(&self, nu: &Self, p: usize, cc: &mut Consts) -> (Self, Self) {
        let two_nu_1 = two_c(p).mul_body(nu, p, RoundingMode::None).add_body(
            &ExactComplex::one_body(p),
            p,
            RoundingMode::None,
        );
        let chi = two_nu_1
            .mul_body(&pi_c(p, cc), p, RoundingMode::None)
            .div_body(&four_c(p), p, RoundingMode::None)
            .neg()
            .add_body(self, p, RoundingMode::None);
        let two_over = two_c(p).div_body(
            &pi_c(p, cc).mul_body(self, p, RoundingMode::None),
            p,
            RoundingMode::None,
        );
        let omega = two_over.sqrt_body(p, RoundingMode::None, cc);
        (chi, omega)
    }

    /// \(P,Q\) of DLMF 10.17.3, or `None` when the expansion does not reach \(2^{-p}\):
    /// the terms must fall below \(2^{-p}\) before they grow and never exceed
    /// \(2^{4}\). For \(|\nu|^2\gtrsim|z|\) they grow from the first term; the loop used to
    /// stop at the first growing term and return that truncation as the value.
    fn hankel_pq(&self, nu: &Self, p: usize) -> Option<(Self, Self)> {
        let two_nu = two_c(p).mul_body(nu, p, RoundingMode::None);
        let mu = two_nu.mul_body(&two_nu, p, RoundingMode::None);
        let eight_z = eight_c(p).mul_body(self, p, RoundingMode::None);
        let mut prod = ExactComplex::one_body(p);
        let mut kf = ExactNum::from_u8_body(1, p);
        let mut pz = ExactComplex::one_body(p);
        let mut psum = ExactComplex::one_body(p);
        let mut qsum = ExactComplex::zero_body(p);
        let mut prev_e = Exponent::MAX;
        let mut k: usize = 1;
        loop {
            let odd =
                ExactComplex::from_real_body(ExactNum::from_u32_body((2 * k - 1) as u32, p), p);
            let odd2 = odd.mul_body(&odd, p, RoundingMode::None);
            prod = prod.mul_body(
                &odd2.neg().add_body(&mu, p, RoundingMode::None),
                p,
                RoundingMode::None,
            );
            kf = kf.mul_body(&ExactNum::from_u32_body(k as u32, p), p, RoundingMode::None);
            pz = pz.mul_body(&eight_z, p, RoundingMode::None);
            // `kf` moves into the complex factor and back out (exact: `from_real_body` stores it unchanged).
            let kf_c = ExactComplex::from_real_body(kf, p);
            let term = prod.div_body(
                &kf_c.mul_body(&pz, p, RoundingMode::None),
                p,
                RoundingMode::None,
            );
            (kf, _) = kf_c.into_parts();
            // `sum + (-term)` is `sum - term`: the sign is applied by choosing sub or add.
            if k.is_multiple_of(2) {
                psum = if (k / 2) % 2 == 1 {
                    psum.sub_body(&term, p, RoundingMode::None)
                } else {
                    psum.add_body(&term, p, RoundingMode::None)
                };
            } else {
                qsum = if ((k - 1) / 2) % 2 == 1 {
                    qsum.sub_body(&term, p, RoundingMode::None)
                } else {
                    qsum.add_body(&term, p, RoundingMode::None)
                };
            }
            if term.is_nan() {
                // Non-finite z: hand the NaN (and its error kind) to the caller.
                return Some((term.clone(), term));
            }
            if term_negligible(&term, p) {
                return Some((psum, qsum));
            }
            let e = term
                .abs_body(64, RoundingMode::None)
                .exponent()
                .unwrap_or(Exponent::MIN);
            // Past the first peak, a rising term means Hankel is not in its
            // asymptotic regime; the caller tries another kernel.
            if k > 2 && e > prev_e {
                return None;
            }
            prev_e = e;
            k = k.checked_add(1)?;
        }
    }

    fn bessel_hankel_j(&self, nu: &Self, p: usize, cc: &mut Consts) -> Option<Self> {
        let (chi, omega) = self.hankel_chi_omega(nu, p, cc);
        let (pp, qq) = self.hankel_pq(nu, p)?;
        let (sn, cs) = {
            let s = chi.sin_body(p, RoundingMode::None, cc);
            let c = chi.cos_body(p, RoundingMode::None, cc);
            (s, c)
        };
        Some(omega.mul_body(
            &pp.mul_body(&cs, p, RoundingMode::None).sub_body(
                &qq.mul_body(&sn, p, RoundingMode::None),
                p,
                RoundingMode::None,
            ),
            p,
            RoundingMode::None,
        ))
    }

    /// Hankel function from the large-argument expansion: `H⁽¹⁾ = ω e^{iχ}(P + iQ)` when `first`,
    /// else `H⁽²⁾ = ω e^{−iχ}(P − iQ)` (DLMF 10.17.5–6).
    fn bessel_hankel_h(&self, nu: &Self, first: bool, p: usize, cc: &mut Consts) -> Option<Self> {
        let (chi, omega) = self.hankel_chi_omega(nu, p, cc);
        let (pp, qq) = self.hankel_pq(nu, p)?;
        let i = ExactComplex::i_body(p);
        let ichi = i.mul_body(&chi, p, RoundingMode::None);
        let iq = i.mul_body(&qq, p, RoundingMode::None);
        let (e, pq) = if first {
            (
                ichi.exp_body(p, RoundingMode::None, cc),
                pp.add_body(&iq, p, RoundingMode::None),
            )
        } else {
            (
                neg_c(ichi).exp_body(p, RoundingMode::None, cc),
                pp.sub_body(&iq, p, RoundingMode::None),
            )
        };
        Some(
            omega
                .mul_body(&e, p, RoundingMode::None)
                .mul_body(&pq, p, RoundingMode::None),
        )
    }

    fn bessel_hankel_y(&self, nu: &Self, p: usize, cc: &mut Consts) -> Option<Self> {
        let (chi, omega) = self.hankel_chi_omega(nu, p, cc);
        let (pp, qq) = self.hankel_pq(nu, p)?;
        let s = chi.sin_body(p, RoundingMode::None, cc);
        let c = chi.cos_body(p, RoundingMode::None, cc);
        Some(omega.mul_body(
            &pp.mul_body(&s, p, RoundingMode::None).add_body(
                &qq.mul_body(&c, p, RoundingMode::None),
                p,
                RoundingMode::None,
            ),
            p,
            RoundingMode::None,
        ))
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::complex_special::neg_c;
    use crate::complex_special::pi_c;
    use crate::complex_special::two_c;
    use crate::test_must::Must;
    use crate::Sign;

    /// `m * 2^k`, exact.
    fn pow2(m: u64, k: i64) -> ExactNum {
        ExactNum::from_word(m, 64).ldexp(k, 64, RoundingMode::None)
    }

    fn real(v: ExactNum) -> ExactComplex {
        ExactComplex::new(v, ExactNum::new(64))
    }

    fn negated(mut v: ExactNum) -> ExactNum {
        v.set_sign(Sign::Neg);
        v
    }

    /// The prefix width is `work_p + 64 +` the bit length of `|nu|`'s binary exponent.
    #[test]
    fn i_series_prefix_bits_adds_pad_and_order_bits() {
        assert_eq!(i_series_prefix_bits(&real(ExactNum::new(64)), 100), 164);
        assert_eq!(i_series_prefix_bits(&real(pow2(3, 0)), 100), 166);
        assert_eq!(i_series_prefix_bits(&real(pow2(1, 20)), 128), 197);
    }

    /// The term-count bound: `min(|z|/2, |z|^2/(4 nu))` in binades for real `nu >= 0`, otherwise past
    /// `k ~ |nu|`; `|z|` rounded up, so a working-precision value just below `2^18` counts as `2^18`.
    #[test]
    fn i_series_log2_terms_bounds() {
        let z18 = real(pow2(1, 18));
        assert_eq!(i_series_log2_terms(&z18, &real(pow2(1, 20)), 0), 16);
        assert_eq!(i_series_log2_terms(&z18, &real(pow2(1, 0)), 0), 18);
        assert_eq!(i_series_log2_terms(&z18, &real(ExactNum::new(64)), 0), 18);
        assert_eq!(
            i_series_log2_terms(&z18, &real(negated(pow2(1, 20))), 0),
            22
        );
        assert_eq!(
            i_series_log2_terms(&z18, &real(negated(pow2(1, 10))), 0),
            19
        );
        let nu_i = ExactComplex::new(ExactNum::new(64), pow2(1, 0));
        assert_eq!(i_series_log2_terms(&z18, &nu_i, 0), 19);
        let nu_c = ExactComplex::new(pow2(1, 30), pow2(1, 0));
        assert_eq!(i_series_log2_terms(&z18, &nu_c, 0), 32);
        // 2^18 - 2^-80 at 192 bits: |z| rounds up to 2^18.
        let below = pow2(1, 18).sub(&pow2(1, -80), 192, RoundingMode::None);
        assert_eq!(i_series_log2_terms(&real(below), &real(pow2(1, 20)), 0), 16);
        assert_eq!(
            i_series_log2_terms(&real(pow2(1, -4)), &real(pow2(1, 0)), 0),
            0
        );
        // nu = 2^40, z = 2^20: no peak, but 2^16 terms to fall 756,000 bits (2^15 * 19 bits is short).
        let z20 = real(pow2(1, 20));
        assert_eq!(i_series_log2_terms(&z20, &real(pow2(1, 40)), 756_000), 16);
        assert_eq!(i_series_log2_terms(&z20, &real(pow2(1, 40)), 622_592), 15);
        assert_eq!(i_series_log2_terms(&z20, &real(pow2(1, 40)), 622_593), 16);
        // |z| = 2^-4 (e_z = -3), nu = 1: by k = 2^t terms fall t + max(t, 1) + 11 bits; 2^2 * 15 = 60 bits, 2^3 * 17 = 136.
        assert_eq!(
            i_series_log2_terms(&real(pow2(1, -4)), &real(pow2(1, 0)), 96),
            3
        );
        assert_eq!(
            i_series_log2_terms(&real(pow2(1, -4)), &real(pow2(1, 0)), 61),
            3
        );
        assert_eq!(
            i_series_log2_terms(&real(pow2(1, -4)), &real(pow2(1, 0)), 60),
            2
        );
        let zero = real(ExactNum::new(64));
        assert_eq!(i_series_log2_terms(&zero, &real(negated(pow2(3, 0))), 0), 0);
    }

    /// The certified peak of the rigorous (nu-sum) path covers the summation error of `hypgeom_0f1`: rounding
    /// `<= 2^(b + 6 + ceil(log2 n) - wp)` and the geometric tail, not only `Sigma|t_k| <= 2^b` (NOTES, Group 2 premise).
    #[test]
    fn i_series_rigorous_peak_covers_summation_error() -> Result<(), Error> {
        let mut cc = Consts::new()?;
        let zk = ExactComplex::new(pow2(741_455, 0), pow2(741_455, 0));
        let nu = real(pow2(1, 32));
        assert_eq!(i_series_cancel_bits(&zk, &nu), (93, true));
        let wp = 64 + i_series_guard_bits(&zk, &nu);
        let (_, pe, _) = zk.sum_bessel_i_series(&nu, wp, i_series_prefix_bits(&nu, 64), &mut cc);
        let pe = pe.ok_or(Error::InvalidArgument)?;
        assert!(pe >= 93 + 7, "peak {pe}");
        Ok(())
    }

    /// `ceil(log2 n)` exactly, including the powers of two and their neighbours.
    #[test]
    fn ceil_log2_terms() {
        let got: Vec<i64> = [1usize, 2, 3, 4, 5, 8, 9, 1000, 1024, 1025]
            .iter()
            .map(|&n| ceil_log2(n))
            .collect();
        assert_eq!(got, [0, 1, 2, 2, 3, 3, 4, 10, 10, 11]);
    }

    /// The exact certified peak on the rigorous path, and its soundness against a wider sum. At
    /// `z = 741455 (1 + i)`, `nu = 2^32` (`b = 93`) the peak is `max(b + 6 + ceil(log2 n), te + wp) + 1`; the
    /// error of the `wp`-bit 0F1 sum (rounding of `w`, the recurrence and the accumulation, and the truncation),
    /// measured against the same sum at `4 wp` bits, is below `2^(peak - wp)` (NOTES, Group 2 premise (v)).
    #[test]
    fn i_series_rigorous_peak_exact_and_sound() -> Result<(), Error> {
        let mut cc = Consts::new()?;
        let zk = ExactComplex::new(pow2(741_455, 0), pow2(741_455, 0));
        let nu = real(pow2(1, 32));
        let (b, rigorous) = i_series_cancel_bits(&zk, &nu);
        assert!(rigorous && b == 93, "b {b}");
        let wp = 64 + i_series_guard_bits(&zk, &nu);
        let a = ExactComplex::one(wp).add(&nu, wp, RoundingMode::None);
        let w_at = |p: usize| {
            let half = zk.mul(&half_c(p), p, RoundingMode::None);
            half.mul(&half, p, RoundingMode::None)
        };
        let (f, n) = hypgeom_pfq::hypgeom_0f1_n(&a, &w_at(wp), wp);
        let n = n.ok_or(Error::InvalidArgument)?;
        let te = i_series_tail_exp(&zk, &nu, n).ok_or(Error::InvalidArgument)?;
        let want = (93 + 6 + ceil_log2(n)).max(te + wp as i64) + 1;
        let (_, pe, _) = zk.sum_bessel_i_series(&nu, wp, i_series_prefix_bits(&nu, 64), &mut cc);
        assert_eq!(pe, Some(want), "n {n} te {te} wp {wp}");
        let wide = 4 * wp;
        let (fr, _) = hypgeom_pfq::hypgeom_0f1_n(&a, &w_at(wide), wide);
        let err = f
            .sub(&fr, wide, RoundingMode::None)
            .abs(64, RoundingMode::Up);
        let ee = err.exponent().unwrap_or(Exponent::MIN);
        eprintln!(
            "rigorous peak: n {n} lg {} te {te} wp {wp} peak {want}; error exponent {} (margin {} bits)",
            ceil_log2(n),
            ee - wp as i64,
            want - wp as i64 - ee
        );
        assert!(
            ee <= want - wp as i64,
            "error 2^{ee} above the claimed 2^{}",
            want - wp as i64
        );
        Ok(())
    }

    /// The tail bound at `|z|^2/4 = 1`, `nu = 0` (`t_k = 1/k!^2`): past `t_9`, `t_9 r/(1 - r)` with `r = 1/100` is
    /// `7.7e-14`, in `[2^-44, 2^-43)`; past `t_1`, `(1/4)/(3/4) = 1/3`, in `[2^-2, 2^-1)`; a ratio `>= 1` at the last
    /// term (`r_0 = 1`) is not certified.
    #[test]
    fn i_series_tail_bound() {
        let nu0 = real(ExactNum::new(64));
        let z2 = real(pow2(1, 1));
        assert_eq!(i_series_tail_exp(&z2, &nu0, 10), Some(-43));
        assert_eq!(i_series_tail_exp(&z2, &nu0, 2), Some(-1));
        assert_eq!(i_series_tail_exp(&z2, &nu0, 1), None);
        assert_eq!(i_series_tail_exp(&real(pow2(1, 2)), &nu0, 2), None);
        assert_eq!(
            i_series_tail_exp(&z2, &real(ExactNum::from_i8(-1, 64)), 10),
            None
        );
    }

    /// Refused past `2^24` terms, or past `2^32` for terms times the bit length of the cancellation guard.
    #[test]
    fn i_series_cost_cap_boundaries() {
        let nu0 = real(ExactNum::new(64));
        // Real z > 0, nu = 0: all terms positive, guard 32 (6 bits); only the term cap applies.
        assert!(!i_series_over_cost_cap(&real(pow2(1, 24)), &nu0, 64));
        assert!(i_series_over_cost_cap(&real(pow2(1, 25)), &nu0, 64));
        // z = 2^17 (1 + i), real nu: the guard is the nu-sum bound |z|^2 log2(e)/(4(nu + 1)) (23,638 bits at
        // nu = 2^19) plus the 32-bit pad, far below the 17-bit-exponent (|z| - Re z)/ln 2 estimate's 2^16 scale.
        // nu = 2^19: 15 binades of terms + 15-bit guard; 2^18: 16 + 16 = 32 (the cap); 2^17: 17 + 17 = 34.
        let z = ExactComplex::new(pow2(1, 17), pow2(1, 17));
        assert_eq!(i_series_nu_sum_bits(&z, &real(pow2(1, 19))), Some(23638));
        assert_eq!(i_series_guard_bits(&z, &real(pow2(1, 19))), 23670);
        assert!(!i_series_over_cost_cap(&z, &real(pow2(1, 19)), 64));
        assert!(!i_series_over_cost_cap(&z, &real(pow2(1, 18)), 64));
        assert!(i_series_over_cost_cap(&z, &real(pow2(1, 17)), 64));
        // nu = 2^32 at the rotated Kelvin argument for x = 2^20: the nu-sum bound is 93 bits, so the series runs.
        let zk = ExactComplex::new(pow2(741_455, 0), pow2(741_455, 0));
        assert_eq!(i_series_nu_sum_bits(&zk, &real(pow2(1, 32))), Some(93));
        assert!(!i_series_over_cost_cap(&zk, &real(pow2(1, 32)), 64));
        // The rotated Kelvin argument for x = 2^19 at nu = 2^21: 47,000 bits over 2^17 terms is past the cap.
        let z19 = ExactComplex::new(pow2(370_728, 0), pow2(370_728, 0));
        assert!(i_series_over_cost_cap(&z19, &real(pow2(1, 21)), 64));
        // Negative or complex nu: no nu-sum bound ((nu + 1)_k >= (nu + 1)^k needs nu >= 0).
        assert_eq!(
            i_series_nu_sum_bits(&z, &real(ExactNum::from_i8(-1, 64))),
            None
        );
        assert_eq!(
            i_series_nu_sum_bits(&z, &ExactComplex::new(pow2(1, 19), pow2(1, 0))),
            None
        );
        // Real z > 0 at nu = 2^32: the bound is 1 bit (2^20 / 2^34 * log2 e rounds up to 1).
        assert_eq!(
            i_series_nu_sum_bits(&real(pow2(1, 10)), &real(pow2(1, 32))),
            Some(1)
        );
        // A small real z with nu = 2^32 sums few terms at 96 bits: allowed.
        assert!(!i_series_over_cost_cap(
            &real(pow2(1, 10)),
            &real(pow2(1, 32)),
            64
        ));
    }

    /// `i_series_nu_sum_bits` refuses (`None`) past `2^40` bits and not at `2^40` (`if b > 1 << 40`). With the
    /// real `z = 25469 * 2^20` the bound `36744 |z|^2 / (4 * 25469 (nu + 1))` is exactly `2^40` at
    /// `nu + 1 = 9186 * 25469 = 233,958,234` (every product and quotient is exact in 64 bits), `2^40 + 4,700` (after rounding up) at
    /// the next lower integer order and `2^40 - 4,699` at the next higher.
    #[test]
    fn i_series_nu_sum_bits_refuses_only_past_2_pow_40() {
        let z = real(pow2(25469, 20));
        assert_eq!(
            i_series_nu_sum_bits(&z, &real(pow2(233_958_233, 0))),
            Some(1usize << 40)
        );
        assert_eq!(i_series_nu_sum_bits(&z, &real(pow2(233_958_232, 0))), None);
        assert_eq!(
            i_series_nu_sum_bits(&z, &real(pow2(233_958_234, 0))),
            Some((1usize << 40) - 4_699)
        );
    }

    /// `i_series_tail_exp` certifies a tail only for a real `nu >= 0` and `n >= 1` (`if !nu.im().is_zero() ||
    /// nu.re().is_negative() || n == 0`): the term bound `(nu + 1 + k)(k + 1)` is not a lower bound for a complex or
    /// negative order. Each of the three refusals alone, with `z = 1`, `n = 10` where the real `nu = 1` is certified.
    #[test]
    fn i_series_tail_exp_refuses_complex_negative_and_empty() {
        let z = real(pow2(1, 0));
        assert!(i_series_tail_exp(&z, &real(pow2(1, 0)), 10).is_some());
        // Complex order with a non-negative real part (only the first `||` refuses it).
        assert_eq!(
            i_series_tail_exp(&z, &ExactComplex::new(pow2(1, 0), pow2(1, 0)), 10),
            None
        );
        // Negative real order, nu = -1/2 so that (nu + 1 + k)(k + 1) > 0 (only the second `||` refuses it).
        assert_eq!(i_series_tail_exp(&z, &real(negated(pow2(1, -1))), 10), None);
        // n = 0 (last: with the guard weakened the loop bound `n - 1` wraps).
        assert_eq!(i_series_tail_exp(&z, &real(pow2(1, 0)), 0), None);
    }

    /// A zero argument has no tail: `i_series_tail_exp` returns the sentinel `Exponent::MIN / 2` (`tail.is_zero()`), not
    /// a modulus (`Exponent::MIN % 2` is `0`, a tail of size about `1`).
    #[test]
    fn i_series_tail_exp_zero_argument_has_no_tail() {
        let zero = real(ExactNum::new(64));
        assert_eq!(
            i_series_tail_exp(&zero, &real(pow2(1, 0)), 3),
            Some(Exponent::MIN / 2)
        );
    }

    /// `i_series_cancel_bits` takes the rigorous `nu`-sum bound only when it is strictly below the exponent estimate
    /// (`Some(b) if b < e`); at `b == e` it keeps the estimate and flags `false`. `z = i 2^20`: `e = floor(2^21 * 36744 /
    /// 25469) + 1 = 3,025,551`; with `nu = 2^17 - 1`, `b = ceil(36744 |z|^2 / (4 * 25469 (nu + 1))) = 3,025,551` as well.
    #[test]
    fn i_series_cancel_bits_ties_keep_the_exponent_estimate() {
        let z = ExactComplex::new(ExactNum::new(64), pow2(1, 20));
        let nu = real(pow2(131_071, 0));
        assert_eq!(i_series_exp_cancel_bits(&z), 3_025_551);
        assert_eq!(i_series_nu_sum_bits(&z, &nu), Some(3_025_551));
        assert_eq!(i_series_cancel_bits(&z, &nu), (3_025_551, false));
        // One order higher the nu-sum bound is strictly smaller and is taken.
        let nu = real(pow2(262_143, 0));
        assert_eq!(i_series_cancel_bits(&z, &nu), (1_512_776, true));
    }

    /// Off the rigorous path the peak term is estimated `b` bits above the sum: `peak = sum_exp + b`, `b` the
    /// `(|z| - Re z)/ln 2` cancellation estimate (cargo-mutants `complex_bessel.rs:1225:44`, `+ -> -`). At `z = 1 + 30 i`,
    /// `nu = 0` the `nu`-sum bound is not the smaller one, so `b = e` and the flag is false; the returned peak must be
    /// `b` above the exponent of the sum (the mutant puts it `b` below, and `bessel_i_series` then never widens).
    #[test]
    fn i_series_estimated_peak_is_b_bits_above_the_sum() -> Result<(), Error> {
        let mut cc = Consts::new()?;
        let z = ExactComplex::new(ExactNum::from_u8(1, 64), ExactNum::from_u8(30, 64));
        let nu = real(ExactNum::new(64));
        let (b, rigorous) = i_series_cancel_bits(&z, &nu);
        assert!(!rigorous && b > 1, "b {b} rigorous {rigorous}");
        let wp = 64 + i_series_guard_bits(&z, &nu);
        let (_, peak, sum_exp) =
            z.sum_bessel_i_series(&nu, wp, i_series_prefix_bits(&nu, 64), &mut cc);
        let se = sum_exp.ok_or(Error::InvalidArgument)?;
        assert_eq!(peak, Some(se + b as i64), "sum exponent {se}, b {b}");
        Ok(())
    }

    fn near(a: &ExactNum, b: &ExactNum, p: usize) -> bool {
        let d = ExactNum::sub_ref(a, b, p, RoundingMode::None).abs();
        d.is_zero() || d.exponent().is_some_and(|e| e < -((p as Exponent) / 4))
    }

    fn cnear(a: &ExactComplex, b: &ExactComplex, p: usize) -> bool {
        near(a.re(), b.re(), p) && near(a.im(), b.im(), p)
    }

    fn cnear_bits(a: &ExactComplex, b: &ExactComplex, p: usize, slack: Exponent) -> bool {
        let dr = ExactNum::sub_ref(a.re(), b.re(), p, RoundingMode::None).abs();
        let di = ExactNum::sub_ref(a.im(), b.im(), p, RoundingMode::None).abs();
        (dr.is_zero()
            || dr
                .exponent()
                .is_some_and(|e| e < -((p as Exponent) / slack)))
            && (di.is_zero()
                || di
                    .exponent()
                    .is_some_and(|e| e < -((p as Exponent) / slack)))
    }

    fn tiny(x: &ExactNum, p: usize) -> bool {
        x.is_zero() || x.exponent().is_some_and(|e| e < -((p as Exponent) / 4))
    }

    #[test]
    fn test_complex_bessel_golds() -> Result<(), crate::Error> {
        let p = 256;
        let rm = RoundingMode::ToEven;
        let mut cc = Consts::new()?;

        let z1 = ExactComplex::one(p);
        let nu0 = ExactComplex::zero(p);
        let nu1 = ExactComplex::one(p);
        let j0 = z1.bessel_j_nu(&nu0, p, rm, &mut cc);
        let rj0 = ExactNum::from_u8(1, p).bessel_j_nu(&ExactNum::from_u8(0, p), p, rm, &mut cc);
        assert!(near(j0.re(), &rj0, p));
        assert!(tiny(j0.im(), p));
        let j1 = z1.bessel_j_nu(&nu1, p, rm, &mut cc);
        let rj1 = ExactNum::from_u8(1, p).bessel_j_nu(&ExactNum::from_u8(1, p), p, rm, &mut cc);
        assert!(near(j1.re(), &rj1, p));
        assert!(tiny(j1.im(), p));

        let z = ExactComplex::new(ExactNum::from_u8(1, p), half_c(p).into_parts().0);
        let jn = z.bessel_j_nu(&nu0, p, rm, &mut cc);
        let yn1 = z.bessel_y(&nu1, p, rm, &mut cc);
        let jn1 = z.bessel_j_nu(&nu1, p, rm, &mut cc);
        let yn = z.bessel_y(&nu0, p, rm, &mut cc);
        let lhs = jn.mul(&yn1, p, rm).sub(&jn1.mul(&yn, p, rm), p, rm);
        let rhs = neg_c(two_c(p)).div(&pi_c(p, &mut cc).mul(&z, p, rm), p, rm);
        assert!(cnear_bits(&lhs, &rhs, p, 8));

        let i0 = z1.bessel_i(&nu0, p, rm, &mut cc);
        let ri0 = ExactNum::from_u8(1, p).bessel_i(&ExactNum::from_u8(0, p), p, rm, &mut cc);
        assert!(near(i0.re(), &ri0, p));
        assert!(tiny(i0.im(), p));

        let k0 = z1.bessel_k(&nu0, p, rm, &mut cc);
        let rk0 = ExactNum::from_u8(1, p).bessel_k(&ExactNum::from_u8(0, p), p, rm, &mut cc);
        assert!(near(k0.re(), &rk0, p));
        assert!(tiny(k0.im(), p));

        let iz = ExactComplex::i(p).mul(&z, p, rm);
        let j_iz = iz.bessel_j_nu(&nu0, p, rm, &mut cc);
        let ln_i = ExactComplex::i(p).ln(p, rm, &mut cc);
        let scale = nu0.neg_via_mul().mul(&ln_i, p, rm).exp(p, rm, &mut cc);
        let via_j = scale.mul(&j_iz, p, rm);
        let i_z = z.bessel_i(&nu0, p, rm, &mut cc);
        assert!(cnear(&i_z, &via_j, p));

        let mk_h = || ExactNum::from_u8(2, p).powsi(-((p as i64) / 8), p, rm);
        let hc = ExactComplex::from_real(mk_h(), p);
        let num = ExactComplex::from_real(mk_h(), p)
            .add(&z, p, rm)
            .bessel_j_nu(&nu0, p, rm, &mut cc)
            .sub(
                &ExactComplex::from_real(mk_h(), p)
                    .neg()
                    .add(&z, p, rm)
                    .bessel_j_nu(&nu0, p, rm, &mut cc),
                p,
                rm,
            );
        let deriv = num.div(&hc.mul(&two_c(p), p, rm), p, rm);
        let expect = neg_c(z.bessel_j_nu(&nu1, p, rm, &mut cc));
        assert!(cnear_bits(&deriv, &expect, p, 8));

        let half = half_c(p);
        let z0 = ExactComplex::zero(p);
        // J_ν(0) = 0 for Re ν > 0 (DLMF 10.2.2). At real ν < 0, ν ∉ ℤ, J_ν(+0+0i) is the signed
        // one-sided limit sgn Γ(ν+1)·∞ (Jeff 2026-11-22): +∞ at ν = −1/2, −∞ at ν = −3/2.
        let j0 = z0.bessel_j_nu(&half, p, rm, &mut cc);
        assert!(j0.re().is_zero() && j0.im().is_zero());
        let jm = z0.bessel_j_nu(&neg_c(half_c(p)), p, rm, &mut cc);
        assert!(jm.re().is_inf_pos() && jm.im().is_zero());
        let three_half = half_c(p).mul(
            &ExactComplex::new(ExactNum::from_u8(3, p), ExactNum::new(p)),
            p,
            rm,
        );
        let j3 = z0.bessel_j_nu(&neg_c(three_half), p, rm, &mut cc);
        assert!(j3.re().is_inf_neg() && j3.im().is_zero());

        let eps = ExactNum::from_u8(2, p).powsi(-((p as i64) / 8), p, rm);
        let below = ExactComplex::new(
            ExactNum::from_i8(-1, p),
            ExactNum::from_i8(-1, p).mul(&eps, p, rm),
        );
        let above = ExactComplex::new(ExactNum::from_i8(-1, p), eps);
        let ja = above.bessel_j_nu(&half, p, rm, &mut cc);
        let jb = below.bessel_j_nu(&half, p, rm, &mut cc);
        assert!(!cnear(&ja, &jb, p));
        assert!(cnear_bits(&ja, &jb.conj(), p, 8) || !tiny(ja.im(), p) || !tiny(jb.im(), p));
        Ok(())
    }

    /// Integer-order Y via J + K(iz) + phase agrees with the Y0/Y1 series at
    /// modest p, and the Wronskian holds for Y_1(1+i) and the left-half
    /// point Y_1(-1+i) (Arb phase = -3).
    #[test]
    fn zf_y_int_jk_matches_series_and_wronskian() -> Result<(), String> {
        let rm = RoundingMode::ToEven;
        let mut cc = Consts::new()?;
        for p in [64usize, 256, 1024] {
            let z = ExactComplex::new(ExactNum::from_u8(1, p), ExactNum::from_u8(1, p));
            let nu0 = ExactComplex::zero(p);
            let nu1 = ExactComplex::one(p);
            let y1 = z
                .bessel_y_int_via_jk(1, p, p, &mut cc)
                .must("Y_1(1+i) JK")?;
            assert!(!y1.is_nan(), "Y_1(1+i) p={p} NaN");
            let y1s = z.bessel_y1_series(p + series_guard_bits(&z), p, &mut cc);
            assert!(cnear_bits(&y1, &y1s, p, 8), "Y_1(1+i) p={p} JK vs series");
            let y1pub = z.bessel_y(&nu1, p, rm, &mut cc);
            assert!(
                cnear_bits(&y1pub, &y1s, p, 8),
                "Y_1(1+i) p={p} public vs series"
            );
            let y0 = z
                .bessel_y_int_via_jk(0, p, p, &mut cc)
                .must("Y_0(1+i) JK")?;
            let j0 = z.bessel_j_nu(&nu0, p, rm, &mut cc);
            let j1 = z.bessel_j_nu(&nu1, p, rm, &mut cc);
            let lhs = j0.mul(&y1, p, rm).sub(&j1.mul(&y0, p, rm), p, rm);
            let rhs = neg_c(two_c(p)).div(&pi_c(p, &mut cc).mul(&z, p, rm), p, rm);
            assert!(cnear_bits(&lhs, &rhs, p, 8), "Wronskian Y_1(1+i) p={p}");

            let zl = ExactComplex::new(ExactNum::from_i8(-1, p), ExactNum::from_u8(1, p));
            let yl1 = zl
                .bessel_y_int_via_jk(1, p, p, &mut cc)
                .must("Y_1(-1+i) JK")?;
            assert!(!yl1.is_nan(), "Y_1(-1+i) p={p} NaN");
            let yl0 = zl
                .bessel_y_int_via_jk(0, p, p, &mut cc)
                .must("Y_0(-1+i) JK")?;
            let jl0 = zl.bessel_j_nu(&nu0, p, rm, &mut cc);
            let jl1 = zl.bessel_j_nu(&nu1, p, rm, &mut cc);
            let lhs = jl0.mul(&yl1, p, rm).sub(&jl1.mul(&yl0, p, rm), p, rm);
            let rhs = neg_c(two_c(p)).div(&pi_c(p, &mut cc).mul(&zl, p, rm), p, rm);
            assert!(cnear_bits(&lhs, &rhs, p, 8), "Wronskian Y_1(-1+i) p={p}");

            let ym = z.bessel_y_int_via_jk(-1, p, p, &mut cc).must("Y_m1 JK")?;
            assert!(cnear_bits(&ym, &neg_c(y1), p, 8), "Y_m1 p={p}");
        }
        Ok(())
    }

    /// Crossover: time the J+K(iz) path (the public `bessel_y`) against the
    /// Y_1 series at modest p, and the public path at 16k/32k/64k. Ignored:
    /// official rustc release timings.
    #[test]
    #[ignore]
    fn zf_y1_1plusi_jk_crossover_and_high_p_timing() -> Result<(), String> {
        let rm = RoundingMode::ToEven;
        let mut cc = Consts::new().must("Consts")?;
        let z64 = ExactComplex::new(ExactNum::from_u8(1, 64), ExactNum::from_u8(1, 64));
        let nu1 = ExactComplex::one(64);
        let y64 = z64.bessel_y(&nu1, 64, rm, &mut cc);
        assert!(!y64.is_nan());
        for p in [64usize, 256, 1024, 8192, 16384] {
            let z = ExactComplex::new(ExactNum::from_u8(1, p), ExactNum::from_u8(1, p));
            let nu = ExactComplex::one(p);
            let t0 = std::time::Instant::now();
            let y = z.bessel_y(&nu, p, rm, &mut cc);
            let tjk = t0.elapsed();
            assert!(!y.is_nan(), "Y_1(1+i) p={p} NaN");
            assert!(cnear_bits(&y, &y64, 64, 4), "Y_1(1+i) p={p} vs p=64");
            let t1 = std::time::Instant::now();
            let ys = z.bessel_y1_series(p + series_guard_bits(&z), p, &mut cc);
            let tser = t1.elapsed();
            eprintln!(
                "Y_1(1+i) p={p} jk={tjk:?} series={tser:?} nan={}",
                y.is_nan()
            );
            if p <= 8192 {
                assert!(cnear_bits(&y, &ys, 64, 4), "Y_1(1+i) p={p} vs series");
            }
        }
        for p in [32768usize, 65536] {
            let z = ExactComplex::new(ExactNum::from_u8(1, p), ExactNum::from_u8(1, p));
            let nu = ExactComplex::one(p);
            let t0 = std::time::Instant::now();
            let y = z.bessel_y(&nu, p, rm, &mut cc);
            let tjk = t0.elapsed();
            eprintln!("Y_1(1+i) p={p} jk={tjk:?} nan={}", y.is_nan());
            assert!(!y.is_nan(), "Y_1(1+i) p={p} NaN");
            assert!(cnear_bits(&y, &y64, 64, 4), "Y_1(1+i) p={p} vs p=64");
            assert!(
                crate::test_time::within(tjk, std::time::Duration::from_secs(60)),
                "Y_1(1+i) p={p} took {tjk:?}"
            );
        }
        Ok(())
    }

    #[test]
    fn test_complex_bessel_negative_real_axis() -> Result<(), crate::Error> {
        let p = 128;
        let rm = RoundingMode::ToEven;
        let mut cc = Consts::new()?;
        let x = ExactNum::from_u8(2, p);
        let half = ExactNum::from_u8(1, p).div(&ExactNum::from_u8(2, p), p, rm);
        let zneg = ExactComplex::from_real(x.neg_via_mul(), p);
        let nu = ExactComplex::from_real(
            ExactNum::from_u8(1, p).div(&ExactNum::from_u8(2, p), p, rm),
            p,
        );
        let i = zneg.bessel_i(&nu, p, rm, &mut cc);
        assert!(!i.is_nan());
        assert!(
            tiny(i.re(), p),
            "I_{{1/2}}(-2) real part should be exact 0, got {:?}",
            i.re()
        );
        let ix = x.bessel_i(&half, p, rm, &mut cc);
        assert!(near(i.im(), &ix, p));

        let k = zneg.bessel_k(&ExactComplex::zero(p), p, rm, &mut cc);
        let kx = x.bessel_k(&ExactNum::new(p), p, rm, &mut cc);
        let ix0 = x.bessel_i(&ExactNum::new(p), p, rm, &mut cc);
        let pi = cc.pi(p, rm);
        assert!(near(k.re(), &kx, p));
        assert!(near(k.im(), &pi.mul(&ix0, p, rm).neg(), p));

        let j = zneg.bessel_j_nu(&nu, p, rm, &mut cc);
        let jx = x.bessel_j_nu(&half, p, rm, &mut cc);
        assert!(tiny(j.re(), p));
        assert!(near(j.im(), &jx, p));
        Ok(())
    }

    #[test]
    fn i_series_guard_sized_to_cancellation() {
        // Not an mpmath value. Locks the guard the series actually requests.
        // Restoring `1.5·bound(|z|)+16` on the positive-real axis is about
        // 49168 bits at |z|=20000 (`abs_bound` is 32768) and must fail here,
        // not merely make `complex_bessel_mpmath` slow.
        let p = 128;
        let z = ExactComplex::from_real(ExactNum::from_u32(20000, p), p);
        let half = ExactNum::from_u8(1, p).div(&ExactNum::from_u8(2, p), p, RoundingMode::None);
        let nu = ExactComplex::from_real(half, p);
        let g = i_series_guard_bits(&z, &nu);
        assert_eq!(g, I_SERIES_PAD);
        assert!(
            (16..=32).contains(&g),
            "positive-real I guard {g} left the 16–32 bit pad"
        );
        let blanket = series_guard_bits(&z);
        assert!(
            blanket > 10_000,
            "test no longer distinguishes the old 1.5|z| guard ({blanket})"
        );
        assert!(g < blanket);

        // ν = -11/4 is outside the all-positive shortcut. z is real, so
        // (|z|−Re z)/ln 2 contributes 0 and the guard stays the pad.
        // Same source as above: the guard formula, not mpmath.
        let neg = ExactNum::from_i8(-11, p).div(&ExactNum::from_u8(4, p), p, RoundingMode::None);
        let nu_neg = ExactComplex::from_real(neg, p);
        assert_eq!(i_series_guard_bits(&z, &nu_neg), I_SERIES_PAD);

        // Complex z: cancellation bound, not the blanket 1.5|z| rule.
        // The expected width is `i_series_exp_cancel_bits` (a proven upper
        // bound on (|z|−Re z)/ln 2), not an mpmath digit string.
        let zc = ExactComplex::new(ExactNum::from_u8(1, p), ExactNum::from_u8(20, p));
        let cancel = i_series_exp_cancel_bits(&zc);
        assert!(cancel > 0, "1+20i should cancel");
        assert_eq!(i_series_guard_bits(&zc, &nu), cancel + I_SERIES_PAD);
        assert!(cancel + I_SERIES_PAD < series_guard_bits(&z));
    }

    fn signed_zero(neg: bool, p: usize) -> ExactNum {
        let mut z = ExactNum::new(p);
        if neg {
            z.set_sign(Sign::Neg);
        }
        z
    }

    /// Jeff 2026-11-18 10:37 CT: on the cut, complex Bessel at `z = −x−0i`
    /// follows Arb's principal value (the from-above sheet, Arg = +π). The
    /// sign of a zero imaginary part is ignored. Harper T4 S1: z=−2−0i,
    /// ν=2+i, J/Y/I/K.
    #[test]
    fn zf_bessel_neg_real_cut_signed_zero_uses_principal_sheet() -> Result<(), crate::Error> {
        let rm = RoundingMode::ToEven;
        let mut cc = Consts::new()?;
        for p in [64usize, 2048] {
            let tok = 64;
            let x = ExactComplex::from_real(ExactNum::from_u8(2, tok), tok);
            let nu = ExactComplex::new(ExactNum::from_u8(2, tok), ExactNum::from_u8(1, tok));
            let z_plus = ExactComplex::new(ExactNum::from_i8(-2, tok), signed_zero(false, tok));
            let z_minus = ExactComplex::new(ExactNum::from_i8(-2, tok), signed_zero(true, tok));
            assert!(z_minus.im().is_zero() && z_minus.im().is_negative());

            let i_pi = ExactComplex::new(ExactNum::new(p), cc.pi(p, RoundingMode::None));
            let phase_plus = nu.mul(&i_pi, p, rm).exp(p, rm, &mut cc);

            let jx = x.bessel_j_nu(&nu, p, rm, &mut cc);
            let want_j = phase_plus.mul(&jx, p, rm);
            let got_j_minus = z_minus.bessel_j_nu(&nu, p, rm, &mut cc);
            let got_j_plus = z_plus.bessel_j_nu(&nu, p, rm, &mut cc);
            assert!(!got_j_minus.is_nan(), "J_ν(−2−0i) is NaN");
            assert!(
                cnear_bits(&got_j_minus, &want_j, p, 8),
                "J_ν(−2−0i) p={p} got {:?} want principal {:?}",
                got_j_minus,
                want_j
            );
            assert!(
                cnear_bits(&got_j_plus, &want_j, p, 8),
                "J_ν(−2+0i) p={p} got {:?} want principal {:?}",
                got_j_plus,
                want_j
            );
            assert!(
                cnear_bits(&got_j_minus, &got_j_plus, p, 8),
                "J_ν(−2−0i) and (−2+0i) must agree p={p}: {:?} vs {:?}",
                got_j_minus,
                got_j_plus
            );

            let ix = x.bessel_i(&nu, p, rm, &mut cc);
            let want_i = phase_plus.mul(&ix, p, rm);
            let got_i = z_minus.bessel_i(&nu, p, rm, &mut cc);
            assert!(!got_i.is_nan(), "I_ν(−2−0i) is NaN");
            assert!(
                cnear_bits(&got_i, &want_i, p, 8),
                "I_ν(−2−0i) p={p} got {:?} want principal {:?}",
                got_i,
                want_i
            );

            // Principal / from-above identities (DLMF 10.11.2 / 10.27.8–10).
            let yx = x.bessel_y(&nu, p, rm, &mut cc);
            let nupi = nu.mul(&pi_c(p, &mut cc), p, rm);
            let two_i_cos = ExactComplex::new(ExactNum::new(p), ExactNum::from_u8(2, p)).mul(
                &nupi.cos(p, rm, &mut cc),
                p,
                rm,
            );
            let phase_minus = neg_c(nu.mul(&i_pi, p, rm)).exp(p, rm, &mut cc);
            // Y(−x+0i) = e^{−iνπ} Y(x) + 2i cos(νπ) J(x)
            let want_y = phase_minus
                .mul(&yx, p, rm)
                .add(&two_i_cos.mul(&jx, p, rm), p, rm);
            let got_y = z_minus.bessel_y(&nu, p, rm, &mut cc);
            assert!(!got_y.is_nan(), "Y_ν(−2−0i) is NaN");
            assert!(
                cnear_bits(&got_y, &want_y, p, 8),
                "Y_ν(−2−0i) p={p} got {:?} want principal {:?}",
                got_y,
                want_y
            );

            let kx = x.bessel_k(&nu, p, rm, &mut cc);
            // K(−x+0i) = e^{−iνπ} K(x) − iπ I(x)
            let i_pi_i = ExactComplex::new(ExactNum::new(p), cc.pi(p, RoundingMode::None));
            let want_k = phase_minus
                .mul(&kx, p, rm)
                .sub(&i_pi_i.mul(&ix, p, rm), p, rm);
            let got_k = z_minus.bessel_k(&nu, p, rm, &mut cc);
            assert!(!got_k.is_nan(), "K_ν(−2−0i) is NaN");
            assert!(
                cnear_bits(&got_k, &want_k, p, 8),
                "K_ν(−2−0i) p={p} got {:?} want principal {:?}",
                got_k,
                want_k
            );
        }
        Ok(())
    }

    /// DLMF 10.30.4: `I_ν(z) ∼ e^z / √(2πz)` as `|z|→∞` in `|arg z|<π/2`.
    /// `z = +∞+0i` has arg 0, so `I_ν(+∞) = +∞` (imaginary part → 0), for any
    /// finite ν. Harper T4 returned `InvalidArgument` for ν ∈ {2+i, ±1/2}.
    #[test]
    fn zf_bessel_i_at_pos_inf_is_pos_inf() -> Result<(), crate::Error> {
        let p = 64;
        let rm = RoundingMode::ToEven;
        let mut cc = Consts::new()?;
        let z = ExactComplex::new(crate::INF_POS, signed_zero(false, p));
        let nus = [
            ExactComplex::new(ExactNum::from_u8(2, p), ExactNum::from_u8(1, p)),
            ExactComplex::from_real(
                ExactNum::from_u8(1, p).div(&ExactNum::from_u8(2, p), p, rm),
                p,
            ),
            ExactComplex::from_real(
                ExactNum::from_i8(-1, p).div(&ExactNum::from_u8(2, p), p, rm),
                p,
            ),
        ];
        for nu in &nus {
            let w = z.bessel_i(nu, p, rm, &mut cc);
            assert!(
                w.re().is_inf_pos() && w.im().is_zero(),
                "I_ν(+∞+0i) got {:?}, want +∞",
                w
            );
        }
        Ok(())
    }

    fn compact_signed_zero(neg: bool) -> ExactNum {
        let mut z = ExactNum::from_word(0, crate::DEFAULT_P);
        if neg {
            z.set_sign(Sign::Neg);
        }
        z
    }

    fn compact_real(x: i8) -> ExactComplex {
        ExactComplex::new(
            ExactNum::from_i8(x, crate::DEFAULT_P),
            compact_signed_zero(false),
        )
    }

    fn compact_half(neg: bool) -> ExactComplex {
        let h =
            ExactNum::from_u8(1, crate::DEFAULT_P).ldexp(-1, crate::DEFAULT_P, RoundingMode::None);
        let re = if neg { h.neg() } else { h };
        ExactComplex::new(re, compact_signed_zero(false))
    }

    fn compact_one_plus_i() -> ExactComplex {
        ExactComplex::new(
            ExactNum::from_u8(1, crate::DEFAULT_P),
            ExactNum::from_u8(1, crate::DEFAULT_P),
        )
    }

    /// Integer-order J, I, Y, K at z = 0, and I at +∞, are exact values that
    /// must not allocate a dest-sized mantissa. Dest `MAX_PRECISION` must return
    /// immediately: J_(-2)(0)=I_(-2)(0)=0, J_0(0)=I_0(0)=1, Y_n(0)=−∞,
    /// K_n(0)=+∞ (DLMF 10.4.1 / 10.27.3).
    #[test]
    fn zf_bessel_integer_order_at_zero_dest_at_the_ceiling_returns_immediately(
    ) -> Result<(), String> {
        let p = crate::defs::MAX_PRECISION;
        let rm = RoundingMode::ToEven;
        let mut cc = Consts::new().must("Consts")?;
        let z0 = ExactComplex::new(compact_signed_zero(false), compact_signed_zero(false));
        let z0m = ExactComplex::new(compact_signed_zero(false), compact_signed_zero(true));
        let nm2 = compact_real(-2);
        let n0 = compact_real(0);
        let one = ExactNum::from_u8(1, crate::DEFAULT_P);

        let t0 = std::time::Instant::now();
        let j = z0.bessel_j_nu(&nm2, p, rm, &mut cc);
        assert!(
            crate::test_time::within(t0.elapsed(), std::time::Duration::from_secs(1)),
            "J_(-2)(0) at dest MAX_PRECISION took {:?}",
            t0.elapsed()
        );
        assert!(
            j.re().is_zero() && !j.re().is_negative() && j.im().is_zero() && !j.im().is_negative(),
            "J_(-2)(0) got {j:?}"
        );

        let t0 = std::time::Instant::now();
        let i = z0.bessel_i(&nm2, p, rm, &mut cc);
        assert!(
            crate::test_time::within(t0.elapsed(), std::time::Duration::from_secs(1)),
            "I_(-2)(0) at dest MAX_PRECISION took {:?}",
            t0.elapsed()
        );
        assert!(
            i.re().is_zero() && !i.re().is_negative() && i.im().is_zero() && !i.im().is_negative(),
            "I_(-2)(0) got {i:?}"
        );

        let t0 = std::time::Instant::now();
        let j0 = z0.bessel_j_nu(&n0, p, rm, &mut cc);
        assert!(
            crate::test_time::within(t0.elapsed(), std::time::Duration::from_secs(1)),
            "J_0(0) at dest MAX_PRECISION took {:?}",
            t0.elapsed()
        );
        assert!(
            j0.re().compare(&one) == Some(0) && j0.im().is_zero() && !j0.im().is_negative(),
            "J_0(0) got {j0:?}"
        );

        let t0 = std::time::Instant::now();
        let i0 = z0.bessel_i(&n0, p, rm, &mut cc);
        assert!(
            crate::test_time::within(t0.elapsed(), std::time::Duration::from_secs(1)),
            "I_0(0) at dest MAX_PRECISION took {:?}",
            t0.elapsed()
        );
        assert!(
            i0.re().compare(&one) == Some(0) && i0.im().is_zero() && !i0.im().is_negative(),
            "I_0(0) got {i0:?}"
        );

        let t0 = std::time::Instant::now();
        let y = z0.bessel_y(&nm2, p, rm, &mut cc);
        assert!(
            crate::test_time::within(t0.elapsed(), std::time::Duration::from_secs(1)),
            "Y_(-2)(0) at dest MAX_PRECISION took {:?}",
            t0.elapsed()
        );
        assert!(
            y.re().is_inf_neg() && y.im().is_zero() && !y.im().is_negative(),
            "Y_(-2)(0+0i) got {y:?}, want -Inf+0i"
        );

        let t0 = std::time::Instant::now();
        let ym = z0m.bessel_y(&nm2, p, rm, &mut cc);
        assert!(
            crate::test_time::within(t0.elapsed(), std::time::Duration::from_secs(1)),
            "Y_(-2)(0-0i) at dest MAX_PRECISION took {:?}",
            t0.elapsed()
        );
        assert!(
            ym.re().is_inf_neg() && ym.im().is_zero() && ym.im().is_negative(),
            "Y_(-2)(0-0i) got {ym:?}, want -Inf−0i"
        );

        let t0 = std::time::Instant::now();
        let k = z0.bessel_k(&nm2, p, rm, &mut cc);
        assert!(
            crate::test_time::within(t0.elapsed(), std::time::Duration::from_secs(1)),
            "K_(-2)(0) at dest MAX_PRECISION took {:?}",
            t0.elapsed()
        );
        assert!(
            k.re().is_inf_pos() && k.im().is_zero() && !k.im().is_negative(),
            "K_(-2)(0+0i) got {k:?}, want +Inf+0i"
        );

        let t0 = std::time::Instant::now();
        let km = z0m.bessel_k(&nm2, p, rm, &mut cc);
        assert!(
            crate::test_time::within(t0.elapsed(), std::time::Duration::from_secs(1)),
            "K_(-2)(0-0i) at dest MAX_PRECISION took {:?}",
            t0.elapsed()
        );
        assert!(
            km.re().is_inf_pos() && km.im().is_zero() && km.im().is_negative(),
            "K_(-2)(0-0i) got {km:?}, want +Inf−0i"
        );

        let zinf = ExactComplex::new(crate::INF_POS, compact_signed_zero(false));
        let t0 = std::time::Instant::now();
        let ii = zinf.bessel_i(&n0, p, rm, &mut cc);
        assert!(
            crate::test_time::within(t0.elapsed(), std::time::Duration::from_secs(1)),
            "I_0(+∞) at dest MAX_PRECISION took {:?}",
            t0.elapsed()
        );
        assert!(
            ii.re().is_inf_pos() && ii.im().is_zero() && !ii.im().is_negative(),
            "I_0(+∞) got {ii:?}, want +Inf+0i"
        );
        Ok(())
    }

    fn assert_refused_fast(name: &str, z: ExactComplex, start: std::time::Instant) {
        assert!(
            crate::test_time::within(start.elapsed(), std::time::Duration::from_secs(2)),
            "{name} above the ceiling took {:?}",
            start.elapsed()
        );
        assert!(z.is_nan(), "{name} not NaN: {z:?}");
        assert_eq!(
            z.re().err(),
            Some(Error::InvalidArgument),
            "{name} re err {:?}",
            z.re().err()
        );
        assert_eq!(
            z.im().err(),
            Some(Error::InvalidArgument),
            "{name} im err {:?}",
            z.im().err()
        );
    }

    /// DLMF limits at z=0 and z=+∞ that used to return InvalidArgument, as
    /// compact values with no dest-sized allocation (dest `MAX_PRECISION` must return
    /// immediately). Paul call per the cited DLMF paragraphs; signed zeros
    /// follow Im z, as for the existing integer-order and I(+∞) compact paths, except
    /// J/I_ν(+0±0i) for real non-integer ν < 0: −sgnΓ(ν+1)·sgn(Im z)·0 (FLINT direction, Jeff 2026-11-22).
    #[test]
    fn zf_bessel_dlmf_limits_at_zero_and_pos_inf_dest_at_the_ceiling_returns_immediately(
    ) -> Result<(), String> {
        let p = crate::defs::MAX_PRECISION;
        let rm = RoundingMode::ToEven;
        let mut cc = Consts::new().must("Consts")?;
        let z0 = ExactComplex::new(compact_signed_zero(false), compact_signed_zero(false));
        let z0m = ExactComplex::new(compact_signed_zero(false), compact_signed_zero(true));
        let zinf = ExactComplex::new(crate::INF_POS, compact_signed_zero(false));
        let zinfm = ExactComplex::new(crate::INF_POS, compact_signed_zero(true));
        let nmh = compact_half(true);
        let ph = compact_half(false);
        let n0 = compact_real(0);
        let n1i = compact_one_plus_i();

        // Official judge / mpmath: J_{-1/2}(0)=I_{-1/2}(0)=+∞ (DLMF 10.7.3 /
        // 10.30.1 one-sided z→0+; arg(0±0i)=0). 10.2.2 / 10.25.2 do not define
        // a finite value; FLINT 3.6 at exact 0 is indeterminate. Compact +Inf
        // is a Paul call per those limit formulas, not a Jeff ruling.
        // (no dest-sized allocation); dest `MAX_PRECISION` must still return immediately.
        let t0 = std::time::Instant::now();
        let j = z0.bessel_j_nu(&nmh, p, rm, &mut cc);
        assert!(
            crate::test_time::within(t0.elapsed(), std::time::Duration::from_secs(1)),
            "J_-1/2(0) at dest MAX_PRECISION took {:?}",
            t0.elapsed()
        );
        assert!(
            j.re().is_inf_pos() && j.im().is_zero() && j.im().is_negative(),
            "J_-1/2(0+0i) got {j:?}, want +Inf-0i"
        );
        let t0 = std::time::Instant::now();
        let jm = z0m.bessel_j_nu(&nmh, p, rm, &mut cc);
        assert!(
            crate::test_time::within(t0.elapsed(), std::time::Duration::from_secs(1)),
            "J_-1/2(0-0i) took {:?}",
            t0.elapsed()
        );
        assert!(
            jm.re().is_inf_pos() && jm.im().is_zero() && !jm.im().is_negative(),
            "J_-1/2(0-0i) got {jm:?}, want +Inf+0i"
        );
        let t0 = std::time::Instant::now();
        let i = z0.bessel_i(&nmh, p, rm, &mut cc);
        assert!(
            crate::test_time::within(t0.elapsed(), std::time::Duration::from_secs(1)),
            "I_-1/2(0) took {:?}",
            t0.elapsed()
        );
        assert!(
            i.re().is_inf_pos() && i.im().is_zero() && i.im().is_negative(),
            "I_-1/2(0+0i) got {i:?}, want +Inf-0i"
        );

        // Y_-1/2(z)=J_{1/2}(z) ~ sqrt(2/(πz)) sin z → 0 (not −∞)
        let t0 = std::time::Instant::now();
        let y = z0.bessel_y(&nmh, p, rm, &mut cc);
        assert!(
            crate::test_time::within(t0.elapsed(), std::time::Duration::from_secs(1)),
            "Y_-1/2(0) took {:?}",
            t0.elapsed()
        );
        assert!(
            y.re().is_zero() && !y.re().is_negative() && y.im().is_zero() && !y.im().is_negative(),
            "Y_-1/2(0+0i) got {y:?}, want +0+0i"
        );
        let t0 = std::time::Instant::now();
        let ym = z0m.bessel_y(&nmh, p, rm, &mut cc);
        assert!(
            crate::test_time::within(t0.elapsed(), std::time::Duration::from_secs(1)),
            "Y_-1/2(0-0i) took {:?}",
            t0.elapsed()
        );
        assert!(
            ym.re().is_zero()
                && !ym.re().is_negative()
                && ym.im().is_zero()
                && ym.im().is_negative(),
            "Y_-1/2(0-0i) got {ym:?}, want +0-0i"
        );

        // DLMF 10.30.2: K_{±1/2}(0)=+∞ for real ν
        let t0 = std::time::Instant::now();
        let k = z0.bessel_k(&ph, p, rm, &mut cc);
        assert!(
            crate::test_time::within(t0.elapsed(), std::time::Duration::from_secs(1)),
            "K_1/2(0) took {:?}",
            t0.elapsed()
        );
        assert!(
            k.re().is_inf_pos() && k.im().is_zero() && !k.im().is_negative(),
            "K_1/2(0+0i) got {k:?}, want +Inf+0i"
        );
        let t0 = std::time::Instant::now();
        let km = z0m.bessel_k(&nmh, p, rm, &mut cc);
        assert!(
            crate::test_time::within(t0.elapsed(), std::time::Duration::from_secs(1)),
            "K_-1/2(0-0i) took {:?}",
            t0.elapsed()
        );
        assert!(
            km.re().is_inf_pos() && km.im().is_zero() && km.im().is_negative(),
            "K_-1/2(0-0i) got {km:?}, want +Inf-0i"
        );

        // DLMF 10.30.2: (z/2)^{-ν} has no unique direction at exact 0 when Im ν ≠ 0.
        let t0 = std::time::Instant::now();
        let kc = z0.bessel_k(&n1i, p, rm, &mut cc);
        assert!(
            crate::test_time::within(t0.elapsed(), std::time::Duration::from_secs(1)),
            "K_1+i(0) took {:?}",
            t0.elapsed()
        );
        assert!(
            kc.is_nan()
                && kc.re().err() == Some(Error::InvalidArgument)
                && kc.im().err() == Some(Error::InvalidArgument),
            "K_1+i(0) got {kc:?}, want NaN(InvalidArgument)"
        );

        // DLMF 10.7.8 / 10.17.3 / 10.25.3: J,Y,K(+∞ ± 0i) = +0, imag zero follows Im z.
        // Include a complex order (J_1+i(+∞)) and K_1+i(+∞).
        for (label, zinf_arg, im_neg) in [("+∞+0i", &zinf, false), ("+∞-0i", &zinfm, true)] {
            let cases: [(&str, ExactComplex); 7] = [
                ("J_0", zinf_arg.bessel_j_nu(&n0, p, rm, &mut cc)),
                ("J_-1/2", zinf_arg.bessel_j_nu(&nmh, p, rm, &mut cc)),
                ("J_1+i", zinf_arg.bessel_j_nu(&n1i, p, rm, &mut cc)),
                ("Y_0", zinf_arg.bessel_y(&n0, p, rm, &mut cc)),
                ("Y_1+i", zinf_arg.bessel_y(&n1i, p, rm, &mut cc)),
                ("K_0", zinf_arg.bessel_k(&n0, p, rm, &mut cc)),
                ("K_1+i", zinf_arg.bessel_k(&n1i, p, rm, &mut cc)),
            ];
            for (name, w) in cases {
                assert!(
                    w.re().is_zero()
                        && !w.re().is_negative()
                        && w.im().is_zero()
                        && (w.im().is_negative() == im_neg),
                    "{name}({label}) got {w:?}, want +0 with Im zero sign {im_neg}"
                );
            }
        }
        // Timing: compact +∞ must not allocate dest-sized buffers.
        let t0 = std::time::Instant::now();
        let _ = zinf.bessel_j_nu(&n1i, p, rm, &mut cc);
        let _ = zinf.bessel_y(&n1i, p, rm, &mut cc);
        let _ = zinf.bessel_k(&n1i, p, rm, &mut cc);
        let _ = z0.bessel_j_nu(&nmh, p, rm, &mut cc);
        let _ = z0.bessel_y(&nmh, p, rm, &mut cc);
        let _ = z0.bessel_k(&ph, p, rm, &mut cc);
        assert!(
            crate::test_time::within(t0.elapsed(), std::time::Duration::from_secs(1)),
            "compact J/Y/K limits at dest MAX_PRECISION took {:?}",
            t0.elapsed()
        );
        Ok(())
    }

    #[test]
    fn zf_bessel_dest_above_the_ceiling_refused_fast() -> Result<(), String> {
        for p in [crate::defs::MAX_PRECISION + 1, (1usize << 32) - 1, 1usize << 32, usize::MAX] {
            let rm = RoundingMode::ToEven;
            let mut cc = Consts::new().must("Consts")?;
            let z = ExactComplex::new(ExactNum::from_u8(2, 64).neg(), compact_signed_zero(false));
            let nu0 = compact_real(0);
            let t0 = std::time::Instant::now();
            assert_refused_fast("J_0(-2)", z.bessel_j_nu(&nu0, p, rm, &mut cc), t0);
            let t1 = std::time::Instant::now();
            assert_refused_fast("Y_0(-2)", z.bessel_y(&nu0, p, rm, &mut cc), t1);
            let t2 = std::time::Instant::now();
            assert_refused_fast("I_0(-2)", z.bessel_i(&nu0, p, rm, &mut cc), t2);
            let t3 = std::time::Instant::now();
            assert_refused_fast("K_0(-2)", z.bessel_k(&nu0, p, rm, &mut cc), t3);

            // Negative-integer J reflection (ldexp at dest+64) must also fail fast.
            let z1 = ExactComplex::from_real(ExactNum::from_u8(1, 64), 64);
            let nm2 = compact_real(-2);
            let t4 = std::time::Instant::now();
            assert_refused_fast("J_(-2)(1)", z1.bessel_j_nu(&nm2, p, rm, &mut cc), t4);
        }
        Ok(())
    }
}
