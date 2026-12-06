//! Airy \(\mathrm{Ai}\) / \(\mathrm{Bi}\) and their first derivatives.

use crate::common::util::bump_prec_retry;
use crate::common::util::prec_retry_exhausted;
use crate::common::util::reduction_width;
use crate::common::util::round_p;
use crate::defs::Error;
use crate::defs::RoundingMode;
use crate::defs::EXPONENT_MAX;
use crate::defs::EXPONENT_MIN;
use crate::num::ExactNumNumber;
use crate::ops::consts::Consts;
use crate::Sign;
use crate::Word;
use crate::WORD_BIT_SIZE;

// The Taylor pair (f,g) runs until both terms are below 2^{-p}; it is only
// selected while xi < 0.35 p.

impl ExactNumNumber {
    /// Airy \(\mathrm{Ai}(\mathrm{self})\) at precision `p`.
    pub fn ai(&self, p: usize, rm: RoundingMode, cc: &mut Consts) -> Result<Self, Error> {
        self.airy_component(AiryWhich::Ai, p, rm, cc)
    }

    /// Airy \(\mathrm{Bi}(\mathrm{self})\) at precision `p`.
    pub fn bi(&self, p: usize, rm: RoundingMode, cc: &mut Consts) -> Result<Self, Error> {
        self.airy_component(AiryWhich::Bi, p, rm, cc)
    }

    /// \(\mathrm{Ai}'(\mathrm{self})\) at precision `p`.
    pub fn ai_prime(&self, p: usize, rm: RoundingMode, cc: &mut Consts) -> Result<Self, Error> {
        self.airy_component(AiryWhich::AiPrime, p, rm, cc)
    }

    /// \(\mathrm{Bi}'(\mathrm{self})\) at precision `p`.
    pub fn bi_prime(&self, p: usize, rm: RoundingMode, cc: &mut Consts) -> Result<Self, Error> {
        self.airy_component(AiryWhich::BiPrime, p, rm, cc)
    }

    fn airy_component(
        &self,
        which: AiryWhich,
        p: usize,
        rm: RoundingMode,
        cc: &mut Consts,
    ) -> Result<Self, Error> {
        let p = round_p(p);
        Self::p_assertion(p)?;

        // DLMF 9.7.15: 0 < Ai(x) < exp(-ζ) for x > 0, ζ = (2/3) x^{3/2}.
        // The same ζ governs Bi ~ π^{-1/2} x^{-1/4} exp(+ζ) (9.7.7) and the
        // derivatives (9.7.6, 9.7.8). When ζ is past 2^{63}, exp(-ζ) is far
        // below the subnormal grid and exp(+ζ) is far above EXPONENT_MAX.
        // Handle each component alone so Bi's overflow cannot poison Ai.
        if self.is_positive() {
            if let Some(v) = self.airy_pos_past_exp_range(which, p, rm)? {
                let mut v = v;
                v.set_inexact(true | self.inexact());
                return Ok(v);
            }
        }

        let mut p_inc = WORD_BIT_SIZE;
        let mut p_wrk = p.max(self.mantissa_max_bit_len()) + p_inc;

        let mut first_lost: Option<usize> = None;
        loop {
            let p_x = p_wrk + WORD_BIT_SIZE;
            let (mut ret, scale) = self.airy_at(which, p_x, cc)?;
            // The value is a combination of terms of size `scale` (each good to the working
            // precision): near a zero of Ai, Bi or their derivatives the cancellation costs
            // exponent(scale) - exponent(value) bits, which the roundability claim must not include.
            let lost = if ret.is_zero() {
                p_wrk
            } else {
                usize::try_from((scale.exponent() - ret.exponent()).max(0))
                    .map_err(|_| Error::InvalidArgument)?
                    .saturating_add(2)
            };
            let acc = p_wrk.saturating_sub(lost) / WORD_BIT_SIZE * WORD_BIT_SIZE;
            if acc > p && ret.try_set_precision(p, rm, acc)? {
                ret.set_inexact(ret.inexact() | self.inexact());
                return Ok(ret);
            }
            // Restore the cancelled bits in one step; the retry budget is measured past the
            // loss seen at the first evaluation (fixed), so the loop still ends.
            let allow = *first_lost.get_or_insert(lost);
            let gap = p.saturating_add(WORD_BIT_SIZE).saturating_sub(acc);
            if lost > WORD_BIT_SIZE && !ret.is_zero() {
                let next = round_p(p_wrk + gap.max(WORD_BIT_SIZE));
                if prec_retry_exhausted(next, p.saturating_add(allow)) {
                    return Err(Error::PrecisionRetryExhausted);
                }
                p_wrk = next;
            } else if prec_retry_exhausted(p_wrk, p.saturating_add(allow)) {
                return Err(Error::PrecisionRetryExhausted);
            } else {
                bump_prec_retry(&mut p_wrk, &mut p_inc, p)?;
            }
        }
    }

    /// The picked value at `p` bits and the size of the terms it was combined from.
    fn airy_at(&self, which: AiryWhich, p: usize, cc: &mut Consts) -> Result<(Self, Self), Error> {
        let mut x = self.clone()?;
        x.set_inexact(false);
        // Large-positive asymptotic: compute only the requested function
        // (DLMF 9.7.5–9.7.8). The four-way path also evaluates exp(+ζ) for Bi,
        // which overflows while Ai is an underflow or a tiny exp(-ζ) term.
        if !x.is_zero() && x.is_positive() && !x.airy_prefer_series(p, cc)? {
            return x.airy_asymp_pos_one(which, p, cc);
        }
        let AiryParts {
            vals: [ai, bi, aip, bip],
            scales: [sai, sbi, saip, sbip],
        } = x.airy_all(p, cc)?;
        Ok(match which {
            AiryWhich::Ai => (ai, sai),
            AiryWhich::Bi => (bi, sbi),
            AiryWhich::AiPrime => (aip, saip),
            AiryWhich::BiPrime => (bip, sbip),
        })
    }

    /// The Taylor pair is used while a smallest asymptotic term e^{-2ζ} is still
    /// above 2^{-p} (the same cutoff as `airy_all`).
    fn airy_prefer_series(&self, p: usize, cc: &mut Consts) -> Result<bool, Error> {
        let ax = self.with_sign(Sign::Pos)?;
        let xi = ax.airy_xi_scales(p, cc)?.0;
        if xi.exponent() >= 24 {
            return Ok(false);
        }
        let n = xi.int_as_usize()?;
        Ok(n < (p + 16) * 7 / 20)
    }

    /// Proven overflow / underflow when ζ is past the exponent range.
    fn airy_pos_past_exp_range(
        &self,
        which: AiryWhich,
        p: usize,
        rm: RoundingMode,
    ) -> Result<Option<Self>, Error> {
        match which {
            // Ai(x) > 0 and Ai'(x) < 0 for x > 0 (DLMF 9.7.5, 9.7.6).
            AiryWhich::Ai | AiryWhich::AiPrime => {
                if !self.airy_ai_underflow_certain(p)? {
                    return Ok(None);
                }
                Ok(Some(airy_underflow(
                    matches!(which, AiryWhich::AiPrime),
                    p,
                    rm,
                )?))
            }
            AiryWhich::Bi | AiryWhich::BiPrime => {
                if !self.airy_zeta_past_exp_range()? {
                    return Ok(None);
                }
                Err(Error::ExponentOverflow(Sign::Pos))
            }
        }
    }

    /// True when `|Ai(x)|` and `|Ai'(x)|` are certainly below `min_positive(p)/2 = 2^(EXPONENT_MIN − p − 1)`
    /// for `x > 0`. DLMF 9.7.5 / 9.7.6 with the remainder bound of 9.7(iv) give `|Ai(x)| ≤ e^{-ζ}` and
    /// `|Ai'(x)| ≤ x^{1/4} e^{-ζ}`, `ζ = (2/3) x^{3/2}`. With `T = (EXPONENT_MAX + p + 17) ln 2`, `ζ > T` holds
    /// exactly when `x > x_T = (3T/2)^{2/3} ≈ 2^42`, where `x^{1/4} < 2^16`; past `x_T` the bound only falls.
    /// `x_T` is rounded up at every step, so `x > x_T` is a certificate and nothing overflows for any `x`.
    fn airy_ai_underflow_certain(&self, p: usize) -> Result<bool, Error> {
        let w = 2 * WORD_BIT_SIZE;
        let up = RoundingMode::Up;
        // ln 2 = 0.b17217f7d1cf79abc9e3..., rounded up to 64 bits.
        let mut ln2_up = Self::from_word(0xb172_17f7_d1cf_79ac, w)?;
        ln2_up.set_exponent(0);
        let k = Word::try_from(p)
            .ok()
            .and_then(|q| q.checked_add(17))
            .and_then(|q| q.checked_add(EXPONENT_MAX.unsigned_abs()))
            .ok_or(Error::InvalidArgument)?;
        let y = Self::from_word(k, w)?
            .mul(&ln2_up, w, up)?
            .mul(&Self::from_word(3, w)?, w, up)?
            .div(&Self::from_word(2, w)?, w, up)?;
        let x_t = y.mul(&y, w, up)?.cbrt(w, up)?;
        Ok(signed_above(self.cmp(&x_t)))
    }

    /// True when ζ = (2/3) x^{3/2} exceeds 2^{63}, so e^{-ζ} is far below the
    /// smallest subnormal and e^{ζ} is far above EXPONENT_MAX (DLMF 9.7.15).
    fn airy_zeta_past_exp_range(&self) -> Result<bool, Error> {
        if self.exponent() >= 64 {
            return Ok(true);
        }
        if self.exponent() < 42 {
            return Ok(false);
        }
        let p = WORD_BIT_SIZE;
        let two = Self::from_word(2, p)?;
        let three = Self::from_word(3, p)?;
        let sx = self.sqrt(p, RoundingMode::None)?;
        let x32 = self.mul(&sx, p, RoundingMode::None)?;
        let xi = two
            .div(&three, p, RoundingMode::None)?
            .mul(&x32, p, RoundingMode::None)?;
        Ok(xi.exponent() > 63)
    }

    /// Ai, Bi, Ai', Bi' and, for each, the size of the terms it is combined from.
    fn airy_all(&self, p: usize, cc: &mut Consts) -> Result<AiryParts, Error> {
        let (c1, c2, sqrt3) = airy_cs(p, cc)?;
        if self.is_zero() {
            let bi0 = sqrt3.mul(&c1, p, RoundingMode::None)?;
            let aip0 = c2.neg()?;
            let bip0 = sqrt3.mul(&c2, p, RoundingMode::None)?;
            let scales = [c1.clone()?, bi0.clone()?, aip0.clone()?, bip0.clone()?];
            return Ok(AiryParts {
                vals: [c1, bi0, aip0, bip0],
                scales,
            });
        }
        // The asymptotic expansions stop at a smallest term of about e^{-2ξ}, ξ = (2/3)|x|^{3/2};
        // use them only once that is below 2^-p. Otherwise sum the Taylor pair, whose terms
        // reach about e^{ξ} while Ai can be as small as e^{-ξ}: carry 2ξ·log₂e extra bits.
        let ax = self.with_sign(Sign::Pos)?;
        let xi = ax.airy_xi_scales(p, cc)?.0;
        let xi_bits = if xi.exponent() >= 24 { None } else { Some(xi.int_as_usize()?) };
        if let Some(xi_n) = xi_bits.filter(|&n| n < (p + 16) * 7 / 20) {
            let pw = p + round_p(3 * (xi_n + 1)) + WORD_BIT_SIZE;
            let cs = airy_cs(pw, cc)?;
            let fg = self.airy_fg_series(pw)?;
            return combine_fg(&cs, &fg, pw);
        }
        if self.is_positive() {
            // Every term has the sign of the leading one: no cancellation.
            let (ai, bi, aip, bip) = self.airy_asymp_pos(p, cc)?;
            let scales = [ai.clone()?, bi.clone()?, aip.clone()?, bip.clone()?];
            Ok(AiryParts {
                vals: [ai, bi, aip, bip],
                scales,
            })
        } else {
            self.airy_asymp_neg(p, cc)
        }
    }

    fn airy_fg_series(&self, p: usize) -> Result<(Self, Self, Self, Self), Error> {
        let x3 = self
            .mul(self, p, RoundingMode::None)?
            .mul(self, p, RoundingMode::None)?;
        let one = Self::from_word(1, p)?;
        let mut tf = Self::from_word(1, p)?;
        let mut f = Self::from_word(1, p)?;
        let mut fp = Self::new2(p, Sign::Pos, false)?;
        let mut tg = self.clone()?;
        let mut g = self.clone()?;
        let mut gp = one;
        let mut k: usize = 1;
        loop {
            let k3 = Self::from_word((3 * k) as Word, p)?;
            let k3m1 = Self::from_word((3 * k - 1) as Word, p)?;
            let k3p1 = Self::from_word((3 * k + 1) as Word, p)?;
            tf = tf.mul(&x3, p, RoundingMode::None)?.div(
                &k3.mul(&k3m1, p, RoundingMode::None)?,
                p,
                RoundingMode::None,
            )?;
            f = f.add(&tf, p, RoundingMode::None)?;
            let dtf = tf
                .mul(&k3, p, RoundingMode::None)?
                .div(self, p, RoundingMode::None)?;
            fp = fp.add(&dtf, p, RoundingMode::None)?;
            tg = tg.mul(&x3, p, RoundingMode::None)?.div(
                &k3p1.mul(&k3, p, RoundingMode::None)?,
                p,
                RoundingMode::None,
            )?;
            g = g.add(&tg, p, RoundingMode::None)?;
            let dtg = tg
                .mul(&k3p1, p, RoundingMode::None)?
                .div(self, p, RoundingMode::None)?;
            gp = gp.add(&dtg, p, RoundingMode::None)?;
            let tf_done = tf.is_zero() || tf.exponent() + (p as i64) < 0;
            let tg_done = tg.is_zero() || tg.exponent() + (p as i64) < 0;
            if tf_done && tg_done {
                return Ok((f, g, fp, gp));
            }
            k = k.checked_add(1).ok_or(Error::PrecisionRetryExhausted)?;
        }
    }

    fn airy_asymp_pos(&self, p: usize, cc: &mut Consts) -> Result<(Self, Self, Self, Self), Error> {
        let (xi, x14, x_m14, pi_m12) = self.airy_xi_scales(p, cc)?;
        let nxi = xi.with_sign(Sign::Neg)?;
        let exp_m = nxi.exp(p, RoundingMode::None, cc)?;
        let exp_p = xi.exp(p, RoundingMode::None, cc)?;
        let (su, sv) = airy_uv_sums(&xi, p, true)?;
        let (tu, tv) = airy_uv_sums(&xi, p, false)?;
        let half = one_half_airy(p)?;
        let pre_ai = half
            .mul(&pi_m12, p, RoundingMode::None)?
            .mul(&x_m14, p, RoundingMode::None)?
            .mul(&exp_m, p, RoundingMode::None)?;
        let pre_bi =
            pi_m12
                .mul(&x_m14, p, RoundingMode::None)?
                .mul(&exp_p, p, RoundingMode::None)?;
        let pre_aip = half
            .mul(&pi_m12, p, RoundingMode::None)?
            .mul(&x14, p, RoundingMode::None)?
            .mul(&exp_m, p, RoundingMode::None)?
            .neg()?;
        let pre_bip =
            pi_m12
                .mul(&x14, p, RoundingMode::None)?
                .mul(&exp_p, p, RoundingMode::None)?;
        Ok((
            pre_ai.mul(&su, p, RoundingMode::None)?,
            pre_bi.mul(&tu, p, RoundingMode::None)?,
            pre_aip.mul(&sv, p, RoundingMode::None)?,
            pre_bip.mul(&tv, p, RoundingMode::None)?,
        ))
    }

    /// One of Ai, Bi, Ai', Bi' from the x → +∞ expansions (DLMF 9.7.5–9.7.8),
    /// with the remainder controlled by stopping at the first growing term
    /// (Arb-style: the truncated tail is smaller than the last included term,
    /// which itself is below 2^{-p} when this path is selected).
    fn airy_asymp_pos_one(
        &self,
        which: AiryWhich,
        p: usize,
        cc: &mut Consts,
    ) -> Result<(Self, Self), Error> {
        let (xi, x14, x_m14, pi_m12) = self.airy_xi_scales(p, cc)?;
        let half = one_half_airy(p)?;
        match which {
            AiryWhich::Ai | AiryWhich::AiPrime => {
                let nxi = xi.with_sign(Sign::Neg)?;
                let exp_m = nxi.exp(p, RoundingMode::None, cc)?;
                let (su, sv) = airy_uv_sums(&xi, p, true)?;
                let val = if matches!(which, AiryWhich::Ai) {
                    half.mul(&pi_m12, p, RoundingMode::None)?
                        .mul(&x_m14, p, RoundingMode::None)?
                        .mul(&exp_m, p, RoundingMode::None)?
                        .mul(&su, p, RoundingMode::None)?
                } else {
                    half.mul(&pi_m12, p, RoundingMode::None)?
                        .mul(&x14, p, RoundingMode::None)?
                        .mul(&exp_m, p, RoundingMode::None)?
                        .neg()?
                        .mul(&sv, p, RoundingMode::None)?
                };
                let scale = val.clone()?;
                Ok((val, scale))
            }
            AiryWhich::Bi | AiryWhich::BiPrime => {
                let exp_p = xi.exp(p, RoundingMode::None, cc)?;
                let (tu, tv) = airy_uv_sums(&xi, p, false)?;
                let val = if matches!(which, AiryWhich::Bi) {
                    pi_m12
                        .mul(&x_m14, p, RoundingMode::None)?
                        .mul(&exp_p, p, RoundingMode::None)?
                        .mul(&tu, p, RoundingMode::None)?
                } else {
                    pi_m12
                        .mul(&x14, p, RoundingMode::None)?
                        .mul(&exp_p, p, RoundingMode::None)?
                        .mul(&tv, p, RoundingMode::None)?
                };
                let scale = val.clone()?;
                Ok((val, scale))
            }
        }
    }

    fn airy_asymp_neg(&self, p: usize, cc: &mut Consts) -> Result<AiryParts, Error> {
        let z = self.with_sign(Sign::Pos)?;
        let (zeta_p, z14, z_m14, pi_m12) = z.airy_xi_scales(p, cc)?;
        // The phase χ = ζ + π/4 enters sin/cos with an absolute error, so ζ = (2/3) z^{3/2} and
        // π carry exponent(ζ) extra bits (as the trig reduction does): at p bits alone ζ ~ 2^1500
        // for z = 2^1000 is off by far more than 2π.
        let wz = round_p(reduction_width(p + WORD_BIT_SIZE, zeta_p.exponent())?);
        let zeta = if wz > p { z.airy_xi_scales(wz, cc)?.0 } else { zeta_p };
        let pi = cc.pi_num(wz, RoundingMode::None)?;
        let four = Self::from_word(4, wz)?;
        let pi4 = pi.div(&four, wz, RoundingMode::None)?;
        let chi = zeta.add(&pi4, wz, RoundingMode::None)?;
        let (s, c) = chi.sin_cos(p, RoundingMode::None, cc)?;
        let (p_even, q_odd) = airy_pq_sums(&zeta, p, false)?;
        let (r_even, s_odd) = airy_pq_sums(&zeta, p, true)?;
        let amp = pi_m12.mul(&z_m14, p, RoundingMode::None)?;
        let amp_p = pi_m12.mul(&z14, p, RoundingMode::None)?;
        // Ai(-z) ~ π^{-1/2} z^{-1/4} (sin χ P − cos χ Q)
        let ai = amp.mul(
            &s.mul(&p_even, p, RoundingMode::None)?.sub(
                &c.mul(&q_odd, p, RoundingMode::None)?,
                p,
                RoundingMode::None,
            )?,
            p,
            RoundingMode::None,
        )?;
        // Bi(-z) ~ π^{-1/2} z^{-1/4} (cos χ P + sin χ Q)
        let bi = amp.mul(
            &c.mul(&p_even, p, RoundingMode::None)?.add(
                &s.mul(&q_odd, p, RoundingMode::None)?,
                p,
                RoundingMode::None,
            )?,
            p,
            RoundingMode::None,
        )?;
        // Ai'(-z) ~ −π^{-1/2} z^{1/4} (cos χ R + sin χ S)
        let aip = amp_p
            .mul(
                &c.mul(&r_even, p, RoundingMode::None)?.add(
                    &s.mul(&s_odd, p, RoundingMode::None)?,
                    p,
                    RoundingMode::None,
                )?,
                p,
                RoundingMode::None,
            )?
            .neg()?;
        // Bi'(-z) ~ π^{-1/2} z^{1/4} (sin χ R − cos χ S)
        let bip = amp_p.mul(
            &s.mul(&r_even, p, RoundingMode::None)?.sub(
                &c.mul(&s_odd, p, RoundingMode::None)?,
                p,
                RoundingMode::None,
            )?,
            p,
            RoundingMode::None,
        )?;
        // Each value is amp·(±sin χ P ± cos χ Q) with |P|, |Q| ≤ 1-ish: the term size is the
        // prefactor; near a zero of the combination the loss is measured against it.
        let scales = [amp.clone()?, amp, amp_p.clone()?, amp_p];
        Ok(AiryParts {
            vals: [ai, bi, aip, bip],
            scales,
        })
    }

    /// \(\xi=(2/3)x^{3/2}\), \(x^{1/4}\), \(x^{-1/4}\), \(\pi^{-1/2}\) for \(x>0\).
    fn airy_xi_scales(&self, p: usize, cc: &mut Consts) -> Result<(Self, Self, Self, Self), Error> {
        let two = Self::from_word(2, p)?;
        let three = Self::from_word(3, p)?;
        let sx = self.sqrt(p, RoundingMode::None)?;
        let x32 = self.mul(&sx, p, RoundingMode::None)?;
        let xi = two
            .div(&three, p, RoundingMode::None)?
            .mul(&x32, p, RoundingMode::None)?;
        let x14 = sx.sqrt(p, RoundingMode::None)?;
        let one = Self::from_word(1, p)?;
        let x_m14 = one.div(&x14, p, RoundingMode::None)?;
        let pi = cc.pi_num(p, RoundingMode::None)?;
        let pi_m12 = one.div(&pi.sqrt(p, RoundingMode::None)?, p, RoundingMode::None)?;
        Ok((xi, x14, x_m14, pi_m12))
    }
}

#[derive(Clone, Copy)]
enum AiryWhich {
    Ai,
    Bi,
    AiPrime,
    BiPrime,
}

fn one_half_airy(p: usize) -> Result<ExactNumNumber, Error> {
    let mut h = ExactNumNumber::from_word(1, p)?;
    h.div_by_2(RoundingMode::None);
    Ok(h)
}

/// IEEE underflow of a positive value far below half of `min_positive(p)`:
/// +0 in every mode that rounds toward zero, `min_positive` in Up / FromZero.
/// `true` when a comparison result says "strictly greater".
fn signed_above(c: crate::defs::SignedWord) -> bool {
    c > 0
}

/// Certain underflow of the sign `neg`: the smallest positive value rounded on the subnormal grid in `rm`.
fn airy_underflow(neg: bool, p: usize, rm: RoundingMode) -> Result<ExactNumNumber, Error> {
    let mut ret = ExactNumNumber::from_word(1, p)?;
    ret.set_sign(if neg { Sign::Neg } else { Sign::Pos });
    ret.set_exponent(EXPONENT_MIN);
    ret.subnormalize(2 * EXPONENT_MIN, rm);
    Ok(ret)
}

fn airy_cs(
    p: usize,
    cc: &mut Consts,
) -> Result<(ExactNumNumber, ExactNumNumber, ExactNumNumber), Error> {
    let one = ExactNumNumber::from_word(1, p)?;
    let two = ExactNumNumber::from_word(2, p)?;
    let three = ExactNumNumber::from_word(3, p)?;
    let third = one.div(&three, p, RoundingMode::None)?;
    let two_third = two.div(&three, p, RoundingMode::None)?;
    let g23 = two_third.gamma(p, RoundingMode::None, cc)?;
    let g13 = third.gamma(p, RoundingMode::None, cc)?;
    // `two_third` and `third` are not used again: negate them in place.
    let mut n2t = two_third;
    n2t.set_sign(Sign::Neg);
    let mut nt = third;
    nt.set_sign(Sign::Neg);
    let c1 = three
        .pow(&n2t, p, RoundingMode::None, cc)?
        .div(&g23, p, RoundingMode::None)?;
    let c2 = three
        .pow(&nt, p, RoundingMode::None, cc)?
        .div(&g13, p, RoundingMode::None)?;
    let sqrt3 = three.sqrt(p, RoundingMode::None)?;
    Ok((c1, c2, sqrt3))
}

/// Ai, Bi, Ai', Bi' (`vals`) and, for each, the size of the terms it was combined from
/// (`scales`), in that order.
struct AiryParts {
    vals: [ExactNumNumber; 4],
    scales: [ExactNumNumber; 4],
}

/// Ai = c1 f − c2 g, Bi = √3 (c1 f + c2 g) and the primes, from `cs` = (c1, c2, √3) and
/// `fg` = (f, g, f', g').
fn combine_fg(
    cs: &(ExactNumNumber, ExactNumNumber, ExactNumNumber),
    fg: &(
        ExactNumNumber,
        ExactNumNumber,
        ExactNumNumber,
        ExactNumNumber,
    ),
    p: usize,
) -> Result<AiryParts, Error> {
    let (c1, c2, sqrt3) = cs;
    let (f, g, fp, gp) = fg;
    let c1f = c1.mul(f, p, RoundingMode::None)?;
    let c2g = c2.mul(g, p, RoundingMode::None)?;
    let c1fp = c1.mul(fp, p, RoundingMode::None)?;
    let c2gp = c2.mul(gp, p, RoundingMode::None)?;
    let ai = c1f.sub(&c2g, p, RoundingMode::None)?;
    let bi = sqrt3.mul(
        &c1f.add(&c2g, p, RoundingMode::None)?,
        p,
        RoundingMode::None,
    )?;
    let aip = c1fp.sub(&c2gp, p, RoundingMode::None)?;
    let bip = sqrt3.mul(
        &c1fp.add(&c2gp, p, RoundingMode::None)?,
        p,
        RoundingMode::None,
    )?;
    // Ai = c1 f - c2 g cancels near its zeros (and at negative x the terms grow like e^{ξ}):
    // the term size is the larger of the two products.
    let big = |a: &ExactNumNumber, b: &ExactNumNumber| -> Result<ExactNumNumber, Error> {
        if a.abs_cmp(b) >= 0 {
            a.abs()
        } else {
            b.abs()
        }
    };
    let s_f = big(&c1f, &c2g)?;
    let s_fp = big(&c1fp, &c2gp)?;
    let s_bi = sqrt3.mul(&s_f, p, RoundingMode::None)?;
    let s_bip = sqrt3.mul(&s_fp, p, RoundingMode::None)?;
    Ok(AiryParts {
        vals: [ai, bi, aip, bip],
        scales: [s_f, s_bi, s_fp, s_bip],
    })
}

/// \(\sum u_k\xi^{-k}\) and \(\sum v_k\xi^{-k}\). `alt` applies \((-1)^k\).
fn airy_uv_sums(
    xi: &ExactNumNumber,
    p: usize,
    alt: bool,
) -> Result<(ExactNumNumber, ExactNumNumber), Error> {
    let one = ExactNumNumber::from_word(1, p)?;
    let mut u = ExactNumNumber::from_word(1, p)?;
    let mut sum_u = ExactNumNumber::from_word(1, p)?;
    let mut sum_v = one;
    let mut prev_u = ExactNumNumber::from_word(1, p)?;
    let mut xi_pow = xi.clone()?;
    let cap = p.saturating_add(8);
    for k in 1..=cap {
        let num = ExactNumNumber::from_word((6 * k - 5) as Word, p)?.mul(
            &ExactNumNumber::from_word((6 * k - 1) as Word, p)?,
            p,
            RoundingMode::None,
        )?;
        let den = ExactNumNumber::from_word(72, p)?.mul(
            &ExactNumNumber::from_word(k as Word, p)?,
            p,
            RoundingMode::None,
        )?;
        u = u
            .mul(&num, p, RoundingMode::None)?
            .div(&den, p, RoundingMode::None)?;
        let mut tu = u.div(&xi_pow, p, RoundingMode::None)?;
        // v_k = −(6k+1)/(6k−1) · u_k (DLMF 9.7.2).
        let vfac = ExactNumNumber::from_word((6 * k + 1) as Word, p)?
            .div(
                &ExactNumNumber::from_word((6 * k - 1) as Word, p)?,
                p,
                RoundingMode::None,
            )?
            .neg()?;
        let mut tv = tu.mul(&vfac, p, RoundingMode::None)?;
        if alt && k % 2 == 1 {
            tu = tu.neg()?;
            tv = tv.neg()?;
        }
        if tu.abs_cmp(&prev_u) > 0 {
            break;
        }
        sum_u = sum_u.add(&tu, p, RoundingMode::None)?;
        sum_v = sum_v.add(&tv, p, RoundingMode::None)?;
        if tu.is_zero() || tu.exponent() + (p as i64) < 0 {
            break;
        }
        prev_u = tu.abs()?;
        xi_pow = xi_pow.mul(xi, p, RoundingMode::None)?;
    }
    Ok((sum_u, sum_v))
}

/// Even / odd grouped sums for the oscillatory expansion.
/// `use_v`: \(v_k\) instead of \(u_k\).
fn airy_pq_sums(
    zeta: &ExactNumNumber,
    p: usize,
    use_v: bool,
) -> Result<(ExactNumNumber, ExactNumNumber), Error> {
    let one = ExactNumNumber::from_word(1, p)?;
    let mut even = ExactNumNumber::from_word(1, p)?;
    let mut odd = ExactNumNumber::new2(p, Sign::Pos, false)?;
    let mut u = one;
    let mut prev = ExactNumNumber::from_word(1, p)?;
    let mut zpow = ExactNumNumber::from_word(1, p)?;
    let cap = p.saturating_add(8);
    for k in 1..=cap {
        let num = ExactNumNumber::from_word((6 * k - 5) as Word, p)?.mul(
            &ExactNumNumber::from_word((6 * k - 1) as Word, p)?,
            p,
            RoundingMode::None,
        )?;
        let den = ExactNumNumber::from_word(72, p)?.mul(
            &ExactNumNumber::from_word(k as Word, p)?,
            p,
            RoundingMode::None,
        )?;
        u = u
            .mul(&num, p, RoundingMode::None)?
            .div(&den, p, RoundingMode::None)?;
        zpow = zpow.mul(zeta, p, RoundingMode::None)?;
        let mut t = u.div(&zpow, p, RoundingMode::None)?;
        if use_v {
            // v_k = −(6k+1)/(6k−1) · u_k (DLMF 9.7.2).
            let vfac = ExactNumNumber::from_word((6 * k + 1) as Word, p)?
                .div(
                    &ExactNumNumber::from_word((6 * k - 1) as Word, p)?,
                    p,
                    RoundingMode::None,
                )?
                .neg()?;
            t = t.mul(&vfac, p, RoundingMode::None)?;
        }
        // (−1)^{⌊k/2⌋} on u_k ζ^{-k} for both P (even k) and Q (odd k).
        let sign_neg = (k / 2) % 2 == 1;
        if sign_neg {
            t = t.neg()?;
        }
        if t.abs_cmp(&prev) > 0 {
            break;
        }
        if k % 2 == 0 {
            even = even.add(&t, p, RoundingMode::None)?;
        } else {
            odd = odd.add(&t, p, RoundingMode::None)?;
        }
        if t.is_zero() || t.exponent() + (p as i64) < 0 {
            break;
        }
        prev = t.abs()?;
    }
    Ok((even, odd))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::defs::RoundingMode;

    #[test]
    fn signed_above_is_strict() {
        assert!(signed_above(1));
        assert!(!signed_above(0));
        assert!(!signed_above(-1));
    }

    fn bits_agree(
        a: &ExactNumNumber,
        b: &ExactNumNumber,
        p: usize,
        min_bits: crate::Exponent,
        label: &str,
    ) -> Result<(), crate::Error> {
        let d = a.sub(b, p, RoundingMode::None)?.abs()?;
        if d.is_zero() {
            return Ok(());
        }
        let rel = d.exponent() - a.exponent();
        assert!(
            rel < -min_bits,
            "{label}: relative exponent {rel} (a.exp={}, b.exp={})",
            a.exponent(),
            b.exponent()
        );
        Ok(())
    }

    #[test]
    fn test_airy_golds() -> Result<(), crate::Error> {
        let p = 256;
        let mut cc = Consts::new()?;
        let rm = RoundingMode::ToEven;
        let zero = ExactNumNumber::new(p)?;
        let one = ExactNumNumber::from_word(1, p)?;
        let (c1, _c2, sqrt3) = airy_cs(p, &mut cc)?;
        let ai0 = zero.ai(p, rm, &mut cc)?;
        bits_agree(&ai0, &c1, p, 80, "Ai(0)=c1")?;
        let bi0 = zero.bi(p, rm, &mut cc)?;
        let three = ExactNumNumber::from_word(3, p)?;
        let six = ExactNumNumber::from_word(6, p)?;
        let one_n = ExactNumNumber::from_word(1, p)?;
        let mut m16 = one_n.div(&six, p, RoundingMode::None)?;
        m16.set_sign(Sign::Neg);
        let two_third = ExactNumNumber::from_word(2, p)?.div(&three, p, RoundingMode::None)?;
        let g23 = two_third.gamma(p, RoundingMode::None, &mut cc)?;
        let bi0_want =
            three
                .pow(&m16, p, RoundingMode::None, &mut cc)?
                .div(&g23, p, RoundingMode::None)?;
        bits_agree(&bi0, &bi0_want, p, 80, "Bi(0)=3^{-1/6}/Γ(2/3)")?;
        bits_agree(
            &bi0,
            &sqrt3.mul(&c1, p, RoundingMode::None)?,
            p,
            80,
            "Bi(0)=√3 c1",
        )?;

        let x = ExactNumNumber::from_word(1, p)?;
        let ai = x.ai(p, rm, &mut cc)?;
        let bi = x.bi(p, rm, &mut cc)?;
        let aip = x.ai_prime(p, rm, &mut cc)?;
        let bip = x.bi_prime(p, rm, &mut cc)?;
        let wr = ai.mul(&bip, p, RoundingMode::None)?.sub(
            &aip.mul(&bi, p, RoundingMode::None)?,
            p,
            RoundingMode::None,
        )?;
        let pi = cc.pi_num(p, RoundingMode::None)?;
        let wr_want = ExactNumNumber::from_word(1, p)?.div(&pi, p, RoundingMode::None)?;
        bits_agree(&wr, &wr_want, p, 40, "Wronskian at x=1")?;

        let xm = one.neg()?;
        let wrn = {
            let ai = xm.ai(p, rm, &mut cc)?;
            let bi = xm.bi(p, rm, &mut cc)?;
            let aip = xm.ai_prime(p, rm, &mut cc)?;
            let bip = xm.bi_prime(p, rm, &mut cc)?;
            ai.mul(&bip, p, RoundingMode::None)?.sub(
                &aip.mul(&bi, p, RoundingMode::None)?,
                p,
                RoundingMode::None,
            )?
        };
        bits_agree(&wrn, &wr_want, p, 40, "Wronskian at x=-1")?;

        let ten = ExactNumNumber::from_word(10, p)?;
        assert!(ten.ai(p, rm, &mut cc)?.is_positive());
        assert!(ten.bi(p, rm, &mut cc)?.is_positive());

        // Ai'' ≈ x Ai via centered difference on Ai'.
        let mut h = ExactNumNumber::from_word(1, p)?;
        h.set_exponent(-((p as crate::Exponent) / 8));
        let xp = x.add(&h, p, RoundingMode::None)?;
        let xm = x.sub(&h, p, RoundingMode::None)?;
        let d2 = xp
            .ai_prime(p, rm, &mut cc)?
            .sub(&xm.ai_prime(p, rm, &mut cc)?, p, RoundingMode::None)?
            .div(
                &h.mul(&ExactNumNumber::from_word(2, p)?, p, RoundingMode::None)?,
                p,
                RoundingMode::None,
            )?;
        let xai = x.mul(&ai, p, RoundingMode::None)?;
        bits_agree(&d2, &xai, p, 8, "Ai''=x Ai at x=1")?;
        Ok(())
    }
}
