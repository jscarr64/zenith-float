//! Spherical harmonics `Y_l^m(theta, phi)` (survey rows R058/C290, family
//! `spherical-harmonics`).
//!
//! Convention (the physics convention, orthonormal on the sphere):
//!
//! `Y_l^m(theta, phi) = sqrt((2l+1)/(4pi) * (l-m)!/(l+m)!) *
//!  P_l^m(cos theta) * e^(i m phi)`,
//!
//! with the Condon-Shortley phase inside `P_l^m`, matching
//! [`ExactNum::assoc_legendre_p`]. `theta` is the polar angle and `phi`
//! the azimuth; both are ordinary finite reals (the formula is read as
//! its periodic extension outside `[0, pi] x [0, 2pi)`), never enclosed
//! here: the ball layer encloses over ball angles. Signed `m` with
//! `|m| <= l`; the negative-order value is built from the positive order
//! through `Y_l^(-m) = (-1)^m conj(Y_l^m)`, so that relation holds by
//! construction up to the final rounding of each part.
//!
//! Contract. `|m| > l` and a non-finite angle are
//! `NaN(InvalidArgument)` in both parts (a NaN angle keeps its own error
//! tag). The degree is capped at [`ORTHOPOLY_N_MAX`] (256), the
//! orthogonal-polynomial degree cap: a larger `l` is
//! `NaN(MemoryAllocation)`, a resource refusal, never a wrong value.
//! Accuracy is working-precision: the amplitude, the associated
//! Legendre recurrence and the phase are evaluated at `p + 128` bits
//! and each part is rounded once to the word width at or above `p`
//! under `rm`; no correct-rounding claim is made.

use crate::defs::Error;
use crate::defs::RoundingMode;
use crate::defs::WORD_BIT_SIZE;
use crate::orthopoly::ORTHOPOLY_N_MAX;
use crate::{Consts, ExactComplex, ExactNum};

/// Guard bits over the caller's precision for the amplitude and phase.
const GUARD_BITS: usize = 128;

/// Both parts the same typed NaN.
fn nan_pair(err: Error) -> ExactComplex {
    ExactComplex::new(ExactNum::nan(Some(err)), ExactNum::nan(Some(err)))
}

/// One part rounded once to the word width at or above `p` under `rm`
/// (the orthogonal-polynomial finish).
fn finish_part(mut y: ExactNum, p: usize, rm: RoundingMode) -> ExactNum {
    let w = WORD_BIT_SIZE.max(1);
    let _ = y.set_precision_body(p.div_ceil(w).saturating_mul(w), rm);
    y
}

/// `P_l^am(cos theta)` for `am >= 0` by the associated Legendre
/// recurrence, Condon-Shortley phase included. The `(1-cos^2 theta)`
/// factor enters as `|sin theta|^am`, evaluated from `sin theta`
/// directly: through `cos theta` it cancels catastrophically near the
/// poles, where the value itself is of order `|sin theta|^am` and the
/// working-precision class is relative to that value. The absolute
/// value keeps the `P_l^m(cos theta)` reading for theta outside
/// `[0, pi]` (the periodic extension of the formula).
fn assoc_legendre_sin(l: u32, am: u32, theta: &ExactNum, wp: usize, cc: &mut Consts) -> ExactNum {
    let rm = RoundingMode::ToEven;
    let x = theta.cos_body(wp, rm, cc);
    let sin_theta = theta.sin_body(wp, rm, cc);
    let s = if sin_theta.is_negative() { -sin_theta } else { sin_theta };
    let mut pmm = ExactNum::from_u8_body(1, wp);
    let mut odd = 1u32;
    for _ in 0..am {
        pmm = -pmm
            .mul_body(&ExactNum::from_u32_body(odd, wp), wp, rm)
            .mul_body(&s, wp, rm);
        odd += 2;
    }
    if l == am {
        return pmm;
    }
    let mut cur = ExactNum::mul_ref_body(&x, &pmm, wp, rm).mul_body(
        &ExactNum::from_u32_body(2 * am + 1, wp),
        wp,
        rm,
    );
    if l == am + 1 {
        return cur;
    }
    let mut prev = pmm;
    for k in am + 1..l {
        let term1 = ExactNum::mul_ref_body(&x, &cur, wp, rm).mul_body(
            &ExactNum::from_u32_body(2 * k + 1, wp),
            wp,
            rm,
        );
        let term2 = prev.mul_body(&ExactNum::from_u32_body(k + am, wp), wp, rm);
        let next = term1.sub_body(&term2, wp, rm).div_body(
            &ExactNum::from_u32_body(k - am + 1, wp),
            wp,
            rm,
        );
        prev = cur;
        cur = next;
    }
    cur
}

/// The signed real amplitude `sqrt((2l+1)/(4pi) * (l-am)!/(l+am)!) *
/// P_l^am(cos theta)` at working width `wp`, with the `(-1)^am` factor
/// of the negative-order relation folded in when `neg_order` holds.
/// The factorial ratio is a product of exact small-integer divisions,
/// so no factorial itself is ever formed.
fn amplitude(
    l: u32,
    am: u32,
    neg_order: bool,
    theta: &ExactNum,
    wp: usize,
    cc: &mut Consts,
) -> ExactNum {
    let rm = RoundingMode::ToEven;
    let four_pi = cc
        .pi_body(wp, rm)
        .mul_body(&ExactNum::from_u8_body(4, wp), wp, rm);
    let mut radicand = ExactNum::from_u32_body(2 * l + 1, wp).div_body(&four_pi, wp, rm);
    let mut k = l - am + 1;
    while k <= l + am {
        radicand = radicand.div_body(&ExactNum::from_u32_body(k, wp), wp, rm);
        k += 1;
    }
    let norm = radicand.sqrt_body(wp, rm);
    let leg = assoc_legendre_sin(l, am, theta, wp, cc);
    let amp = norm.mul_body(&leg, wp, rm);
    if neg_order && am % 2 == 1 {
        -amp
    } else {
        amp
    }
}

impl ExactComplex {
    /// Spherical harmonic `Y_l^m(theta, phi)` in the physics convention
    /// `sqrt((2l+1)/(4pi) * (l-m)!/(l+m)!) P_l^m(cos theta) e^(i m phi)`,
    /// Condon-Shortley phase inside `P_l^m` (as
    /// [`ExactNum::assoc_legendre_p`]), orthonormal on the sphere.
    /// `theta` is the polar angle, `phi` the azimuth; both are finite
    /// reals read through the periodic extension of the formula.
    /// Signed `m` with `|m| <= l`, and `Y_l^(-m) = (-1)^m conj(Y_l^m)`
    /// by construction. `|m| > l` or a non-finite angle is
    /// `NaN(InvalidArgument)` in both parts (a NaN angle keeps its error
    /// tag); `l` above `ORTHOPOLY_N_MAX` (256) is
    /// `NaN(MemoryAllocation)`, a resource refusal.
    ///
    /// # Precision
    ///
    /// - Algorithm: normalization as a product of exact small-integer
    ///   divisions under one square root, the associated Legendre
    ///   recurrence with the pole factor as `|sin theta|^|m|` (through
    ///   `cos theta` it cancels near the poles), and `cos`/`sin` of the
    ///   `m * phi`, all at `p + 128` bits; each part is rounded once to
    ///   the word width at or above `p` under `rm`.
    /// - Bound: working-precision composition (not a Ziv leaf).
    /// - MPFR oracle: no (mpmath `spherharm` golds; GNU MPFR has no
    ///   spherical harmonic).
    ///
    /// Accuracy: working-precision, 32 bits
    pub fn spherical_harmonic_y(
        l: u32,
        m: i32,
        theta: &ExactNum,
        phi: &ExactNum,
        p: usize,
        rm: RoundingMode,
        cc: &mut Consts,
    ) -> Self {
        if !crate::defs::precision_in_range(p) {
            return crate::defs::Refuse::refused();
        }
        let am = m.unsigned_abs();
        if am > l {
            return nan_pair(Error::InvalidArgument);
        }
        if l as usize > ORTHOPOLY_N_MAX {
            return nan_pair(Error::MemoryAllocation);
        }
        for angle in [theta, phi] {
            if angle.is_nan() {
                return nan_pair(match angle.err() {
                    Some(err) => err,
                    None => Error::InvalidArgument,
                });
            }
            if angle.is_inf() {
                return nan_pair(Error::InvalidArgument);
            }
        }
        let wp = p.saturating_add(GUARD_BITS);
        let amp = amplitude(l, am, m < 0, theta, wp, cc);
        // The exact product m * phi: a rounded phase argument would lose
        // absolute phase accuracy in proportion to |m * phi|.
        let phase = ExactNum::from_i32_body(m, wp).mul_full_prec(phi);
        let cos_phase = phase.cos_body(wp, RoundingMode::ToEven, cc);
        let sin_phase = phase.sin_body(wp, RoundingMode::ToEven, cc);
        let re = ExactNum::mul_ref_body(&amp, &cos_phase, wp, RoundingMode::ToEven);
        let im = amp.mul_body(&sin_phase, wp, RoundingMode::ToEven);
        ExactComplex::new(finish_part(re, p, rm), finish_part(im, p, rm))
    }
}
