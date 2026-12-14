// Derived from astro-float (https://github.com/stencillogic/astro-float),
// Copyright (c) 2022 stencillogic, MIT License.
mod e;
mod exact;
mod ln10;
mod ln2;
mod pi;

use crate::common::buf::WordBuf;
use crate::common::util::round_p;
use crate::mantissa::Mantissa;
use crate::num::ExactNumNumber;
use crate::ops::consts::e::ECache;
pub use crate::ops::consts::exact::ConstantId;
use crate::ops::consts::ln10::Ln10Cache;
use crate::ops::consts::ln2::Ln2Cache;
use crate::ops::consts::pi::PiCache;
use crate::Error;
use crate::ExactNum;
use crate::RoundingMode;
use crate::WORD_BIT_SIZE;

#[cfg(not(feature = "std"))]
use alloc::vec::Vec;

/// Alias for [`Consts`]: a progressive cache of π, e, ln 2, ln 10, √2, φ, and γ.
pub type ConstCache = Consts;

/// Snapshot of how many mantissa bits of each constant are currently cached.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct ConstCacheInfo {
    /// Cached bits of π.
    pub pi: usize,
    /// Cached bits of e.
    pub e: usize,
    /// Cached bits of ln 2.
    pub ln2: usize,
    /// Cached bits of ln 10.
    pub ln10: usize,
    /// Cached bits of √2.
    pub sqrt2: usize,
    /// Cached bits of φ = (1+√5)/2.
    pub phi: usize,
    /// Cached bits of the Euler–Mascheroni constant γ.
    pub euler: usize,
}

/// A float stored at extra working precision so later requests at lower (or equal)
/// precision reuse the cache instead of recomputing.
#[derive(Debug)]
pub struct CachedFBig {
    inner: ExactNum,
}

impl CachedFBig {
    /// Wrap an already-computed value, retaining its current mantissa width.
    pub fn new(inner: ExactNum) -> Self {
        CachedFBig { inner }
    }

    /// Cached mantissa width in bits (`None` for Inf / NaN).
    pub fn cached_bit_len(&self) -> Option<usize> {
        self.inner.mantissa_max_bit_len()
    }

    /// The stored value.
    pub fn inner(&self) -> &ExactNum {
        &self.inner
    }

    /// Round the cached value to `p` bits.
    pub fn round(&self, p: usize, rm: RoundingMode) -> ExactNum {
        if !crate::defs::precision_in_range(p) {
            return crate::defs::Refuse::refused();
        }
        self.round_body(p, rm)
    }

    /// Body of [`Self::round`]: the same computation without the ceiling check, for the kernels at
    /// working widths up to `MAX_INTERNAL_WORKING_WIDTH`.
    pub(crate) fn round_body(&self, p: usize, rm: RoundingMode) -> ExactNum {
        self.inner.rounded_to(p, rm)
    }
}

#[derive(Debug)]
struct ExtraCache {
    bits: usize,
    val: Option<ExactNumNumber>,
}

impl ExtraCache {
    fn new() -> Self {
        ExtraCache { bits: 0, val: None }
    }

    fn cached_bit_len(&self) -> usize {
        self.bits
    }

    fn for_prec<F>(
        &mut self,
        k: usize,
        rm: RoundingMode,
        mut compute: F,
    ) -> Result<ExactNumNumber, Error>
    where
        F: FnMut(usize) -> Result<ExactNumNumber, Error>,
    {
        let p = round_p(k);
        let p_wrk = p.checked_add(WORD_BIT_SIZE).ok_or(Error::InvalidArgument)?;
        // A cached value with no bits below `p` cannot be re-rounded.
        if self.bits >= p_wrk {
            if let Some(v) = &self.val {
                let mut ret = v.clone()?;
                ret.set_precision(p, rm)?;
                return Ok(ret);
            }
        }
        let computed = compute(p_wrk)?;
        self.bits = computed.mantissa_max_bit_len();
        self.val = Some(computed.clone()?);
        let mut ret = computed;
        ret.set_precision(p, rm)?;
        Ok(ret)
    }

    fn install(&mut self, v: ExactNumNumber) {
        self.bits = v.mantissa_max_bit_len();
        self.val = Some(v);
    }
}

/// Constants cache contains arbitrary-precision mathematical constants.
#[derive(Debug)]
pub struct Consts {
    pi: PiCache,
    e: ECache,
    ln2: Ln2Cache,
    ln10: Ln10Cache,
    sqrt2: ExtraCache,
    phi: ExtraCache,
    euler: ExtraCache,
    tenpowers: Vec<(WordBuf, WordBuf, usize)>,
}

/// In an ideal situation, the `Consts` structure is initialized with `Consts::new` only once,
/// and then used where needed.
impl Consts {
    /// Initializes the constants cache.
    ///
    /// ## Errors
    ///
    ///  - MemoryAllocation: failed to allocate memory for mantissa.
    pub fn new() -> Result<Self, Error> {
        Ok(Consts {
            pi: PiCache::new()?,
            e: ECache::new()?,
            ln2: Ln2Cache::new()?,
            ln10: Ln10Cache::new()?,
            sqrt2: ExtraCache::new(),
            phi: ExtraCache::new(),
            euler: ExtraCache::new(),
            tenpowers: Vec::new(),
        })
    }

    /// Returns the value of the pi number with precision `p` using rounding mode `rm`.
    /// Precision is rounded upwards to the word size.
    ///
    /// ## Errors
    ///
    ///  - MemoryAllocation: failed to allocate memory for mantissa.
    ///  - InvalidArgument: the precision is incorrect.
    pub(crate) fn pi_num(&mut self, p: usize, rm: RoundingMode) -> Result<ExactNumNumber, Error> {
        let p = round_p(p);
        self.pi.for_prec(p, rm)
    }

    /// Returns the value of the Euler number with precision `p` using rounding mode `rm`.
    /// Precision is rounded upwards to the word size.
    ///
    /// ## Errors
    ///
    ///  - MemoryAllocation: failed to allocate memory for mantissa.
    ///  - InvalidArgument: the precision is incorrect.
    pub(crate) fn e_num(&mut self, p: usize, rm: RoundingMode) -> Result<ExactNumNumber, Error> {
        let p = round_p(p);
        self.e.for_prec(p, rm)
    }

    /// Returns the value of the natural logarithm of 2 with precision `p` using rounding mode `rm`.
    /// Precision is rounded upwards to the word size.
    ///
    /// ## Errors
    ///
    ///  - MemoryAllocation: failed to allocate memory for mantissa.
    ///  - InvalidArgument: the precision is incorrect.
    pub(crate) fn ln_2_num(&mut self, p: usize, rm: RoundingMode) -> Result<ExactNumNumber, Error> {
        let p = round_p(p);
        self.ln2.for_prec(p, rm)
    }

    /// Returns the value of the natural logarithm of 10 with precision `p` using rounding mode `rm`.
    /// Precision is rounded upwards to the word size.
    ///
    /// ## Errors
    ///
    ///  - MemoryAllocation: failed to allocate memory for mantissa.
    ///  - InvalidArgument: the precision is incorrect.
    pub(crate) fn ln_10_num(
        &mut self,
        p: usize,
        rm: RoundingMode,
    ) -> Result<ExactNumNumber, Error> {
        let p = round_p(p);
        self.ln10.for_prec(p, rm)
    }

    /// Returns the value of the pi number rounded at exactly `p` bits using rounding mode `rm`.
    /// The function returns NaN if the precision `p` is incorrect.
    pub fn pi(&mut self, p: usize, rm: RoundingMode) -> ExactNum {
        if !crate::defs::precision_in_range(p) {
            return crate::defs::Refuse::refused();
        }
        self.pi_body(p, rm)
    }

    /// Body of [`Self::pi`]: the same computation without the ceiling check, for the kernels at
    /// working widths up to `MAX_INTERNAL_WORKING_WIDTH`.
    pub(crate) fn pi_body(&mut self, p: usize, rm: RoundingMode) -> ExactNum {
        self.exact_p(p, rm, Self::pi_num)
    }

    /// Returns the value of the Euler number rounded at exactly `p` bits using rounding mode `rm`.
    /// The function returns NaN if the precision `p` is incorrect.
    pub fn e(&mut self, p: usize, rm: RoundingMode) -> ExactNum {
        if !crate::defs::precision_in_range(p) {
            return crate::defs::Refuse::refused();
        }
        self.e_body(p, rm)
    }

    /// Body of [`Self::e`]: the same computation without the ceiling check, for the kernels at
    /// working widths up to `MAX_INTERNAL_WORKING_WIDTH`.
    pub(crate) fn e_body(&mut self, p: usize, rm: RoundingMode) -> ExactNum {
        self.exact_p(p, rm, Self::e_num)
    }

    /// Returns the value of the natural logarithm of 2 rounded at exactly `p` bits using rounding mode `rm`.
    /// The function returns NaN if the precision `p` is incorrect.
    pub fn ln_2(&mut self, p: usize, rm: RoundingMode) -> ExactNum {
        if !crate::defs::precision_in_range(p) {
            return crate::defs::Refuse::refused();
        }
        self.ln_2_body(p, rm)
    }

    /// Body of [`Self::ln_2`]: the same computation without the ceiling check, for the kernels at
    /// working widths up to `MAX_INTERNAL_WORKING_WIDTH`.
    pub(crate) fn ln_2_body(&mut self, p: usize, rm: RoundingMode) -> ExactNum {
        self.exact_p(p, rm, Self::ln_2_num)
    }

    /// Returns the value of the natural logarithm of 10 rounded at exactly `p` bits using rounding mode `rm`.
    /// The function returns NaN if the precision `p` is incorrect.
    pub fn ln_10(&mut self, p: usize, rm: RoundingMode) -> ExactNum {
        if !crate::defs::precision_in_range(p) {
            return crate::defs::Refuse::refused();
        }
        self.ln_10_body(p, rm)
    }

    /// Body of [`Self::ln_10`]: the same computation without the ceiling check, for the kernels at
    /// working widths up to `MAX_INTERNAL_WORKING_WIDTH`.
    pub(crate) fn ln_10_body(&mut self, p: usize, rm: RoundingMode) -> ExactNum {
        self.exact_p(p, rm, Self::ln_10_num)
    }

    /// `f` (a word-precision constant) rounded at exactly `p` bits with `rm`.
    fn exact_p(
        &mut self,
        p: usize,
        rm: RoundingMode,
        f: fn(&mut Self, usize, RoundingMode) -> Result<ExactNumNumber, Error>,
    ) -> ExactNum {
        ExactNum::round_exact(false, p, rm, |q, r| match f(self, q, r) {
            Ok(v) => v.into(),
            Err(e) => ExactNum::nan(Some(e)),
        })
    }

    /// Return powers of 10: 100, 10000, 100000000, ...
    pub(crate) fn tenpowers(&mut self, p: usize) -> Result<&[(WordBuf, WordBuf, usize)], Error> {
        if p >= self.tenpowers.len() {
            Mantissa::compute_tenpowers(&mut self.tenpowers, p)?;
        }

        Ok(&self.tenpowers)
    }

    /// How many bits of each series / extra constant are currently retained.
    pub fn cache_info(&self) -> ConstCacheInfo {
        ConstCacheInfo {
            pi: self.pi.cached_bit_len(),
            e: self.e.cached_bit_len(),
            ln2: self.ln2.cached_bit_len(),
            ln10: self.ln10.cached_bit_len(),
            sqrt2: self.sqrt2.cached_bit_len(),
            phi: self.phi.cached_bit_len(),
            euler: self.euler.cached_bit_len(),
        }
    }

    fn sqrt2_num(&mut self, p: usize, rm: RoundingMode) -> Result<ExactNumNumber, Error> {
        self.sqrt2.for_prec(p, rm, |p_wrk| {
            let two = ExactNumNumber::from_word(2, p_wrk)?;
            two.sqrt(p_wrk, RoundingMode::None)
        })
    }

    fn phi_num(&mut self, p: usize, rm: RoundingMode) -> Result<ExactNumNumber, Error> {
        self.phi.for_prec(p, rm, |p_wrk| {
            let five = ExactNumNumber::from_word(5, p_wrk)?;
            let one = ExactNumNumber::from_word(1, p_wrk)?;
            let two = ExactNumNumber::from_word(2, p_wrk)?;
            let s = five.sqrt(p_wrk, RoundingMode::None)?;
            let n = one.add(&s, p_wrk, RoundingMode::None)?;
            n.div(&two, p_wrk, RoundingMode::None)
        })
    }

    /// √2 with precision `p` using rounding mode `rm`.
    /// Higher requests extend the cache; lower requests reuse it.
    pub fn sqrt2(&mut self, p: usize, rm: RoundingMode) -> ExactNum {
        if !crate::defs::precision_in_range(p) {
            return crate::defs::Refuse::refused();
        }
        self.sqrt2_body(p, rm)
    }

    /// Body of [`Self::sqrt2`]: the same computation without the ceiling check, for the kernels at
    /// working widths up to `MAX_INTERNAL_WORKING_WIDTH`.
    pub(crate) fn sqrt2_body(&mut self, p: usize, rm: RoundingMode) -> ExactNum {
        match self.sqrt2_num(p, rm) {
            Ok(v) => v.into(),
            Err(e) => ExactNum::nan(Some(e)),
        }
    }

    /// Golden ratio φ = (1+√5)/2 with precision `p` using rounding mode `rm`.
    /// Higher requests extend the cache; lower requests reuse it.
    pub fn phi(&mut self, p: usize, rm: RoundingMode) -> ExactNum {
        if !crate::defs::precision_in_range(p) {
            return crate::defs::Refuse::refused();
        }
        self.phi_body(p, rm)
    }

    /// Body of [`Self::phi`]: the same computation without the ceiling check, for the kernels at
    /// working widths up to `MAX_INTERNAL_WORKING_WIDTH`.
    pub(crate) fn phi_body(&mut self, p: usize, rm: RoundingMode) -> ExactNum {
        match self.phi_num(p, rm) {
            Ok(v) => v.into(),
            Err(e) => ExactNum::nan(Some(e)),
        }
    }

    pub(crate) fn euler_gamma_num(
        &mut self,
        p: usize,
        rm: RoundingMode,
    ) -> Result<ExactNumNumber, Error> {
        let p_round = round_p(p);
        // No Ziv retry: `euler_mascheroni` is trusted to `2^−(p_wrk+24)`, and the 8-word margin
        // over `p_round` is what makes the single `exact_p` rounding correct.
        let p_wrk = p_round
            .checked_add(8 * WORD_BIT_SIZE)
            .ok_or(Error::InvalidArgument)?;
        // for_prec reuses the cache only when a guard word is still present.
        let p_guard = p_round
            .checked_add(WORD_BIT_SIZE)
            .ok_or(Error::InvalidArgument)?;
        if self.euler.cached_bit_len() < p_guard {
            let ln2 = self.ln_2_num(p_wrk, RoundingMode::None)?;
            let v = crate::ops::special::euler_mascheroni(p_wrk, &ln2)?;
            self.euler.install(v);
        }
        self.euler.for_prec(p, rm, |_| Err(Error::InvalidArgument))
    }

    /// Euler–Mascheroni constant γ rounded at exactly `p` bits using rounding mode `rm`, like
    /// [`Self::pi`]; `RoundingMode::None` keeps the word-precision value. Cached: higher
    /// requests extend the cache, lower ones re-round it. Returns NaN if `p` is incorrect.
    pub fn euler_gamma(&mut self, p: usize, rm: RoundingMode) -> ExactNum {
        if !crate::defs::precision_in_range(p) {
            return crate::defs::Refuse::refused();
        }
        self.euler_gamma_body(p, rm)
    }

    /// Body of [`Self::euler_gamma`]: the same computation without the ceiling check, for the kernels at
    /// working widths up to `MAX_INTERNAL_WORKING_WIDTH`.
    pub(crate) fn euler_gamma_body(&mut self, p: usize, rm: RoundingMode) -> ExactNum {
        self.exact_p(p, rm, Self::euler_gamma_num)
    }
}

/// Thread-safe [`Consts`] for batch evaluation across threads (`std` only).
/// Callers still take `&mut Consts` inside [`SharedConsts::with`]; the mutex serializes cache fills.
#[cfg(feature = "std")]
#[derive(Debug)]
pub struct SharedConsts {
    inner: std::sync::Mutex<Consts>,
}

#[cfg(feature = "std")]
impl SharedConsts {
    /// Allocate an empty progressive constant cache protected by a mutex.
    pub fn new() -> Result<Self, Error> {
        Ok(SharedConsts {
            inner: std::sync::Mutex::new(Consts::new()?),
        })
    }

    /// Run `f` with exclusive access to the cache. Recovers from a poisoned mutex by taking the inner value.
    pub fn with<F, R>(&self, f: F) -> R
    where
        F: FnOnce(&mut Consts) -> R,
    {
        let mut g = match self.inner.lock() {
            Ok(g) => g,
            Err(p) => p.into_inner(),
        };
        f(&mut g)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn progressive_constant_cache_extends() -> Result<(), crate::Error> {
        let mut cc = Consts::new()?;
        let rm = RoundingMode::ToEven;
        let _ = cc.pi(128, rm);
        let _ = cc.e(128, rm);
        let _ = cc.ln_2(128, rm);
        let _ = cc.ln_10(128, rm);
        let _ = cc.sqrt2(128, rm);
        let _ = cc.phi(128, rm);
        let _ = cc.euler_gamma(128, rm);
        let before = cc.cache_info();
        assert!(before.sqrt2 >= 128);
        assert!(before.phi >= 128);
        assert!(before.euler >= 128);

        let _ = cc.pi(256, rm);
        let _ = cc.e(256, rm);
        let _ = cc.ln_2(256, rm);
        let _ = cc.ln_10(256, rm);
        let _ = cc.sqrt2(256, rm);
        let _ = cc.phi(256, rm);
        let _ = cc.euler_gamma(256, rm);
        let after = cc.cache_info();
        assert!(after.pi >= before.pi);
        assert!(after.e >= before.e);
        assert!(after.ln2 >= before.ln2);
        assert!(after.ln10 >= before.ln10);
        assert!(after.sqrt2 >= 256);
        assert!(after.phi >= 256);
        assert!(after.euler >= 256);

        let a = cc.sqrt2(128, rm);
        let b = cc.sqrt2(128, rm);
        assert_eq!(a.compare(&b), Some(0));
        let cached = CachedFBig::new(a);
        assert!(
            cached
                .cached_bit_len()
                .ok_or(crate::Error::InvalidArgument)?
                >= 128
        );
        let r = cached.round(64, rm);
        assert!(!r.is_nan());
        Ok(())
    }

    #[test]
    fn euler_gamma_matches_known_digits() -> Result<(), crate::Error> {
        let mut cc = Consts::new()?;
        let rm = RoundingMode::ToEven;
        let p = 128;
        let g = cc.euler_gamma(p, rm);
        let known = ExactNum::parse(
            "0.57721566490153286060651209008240243",
            crate::Radix::Dec,
            p,
            rm,
            &mut cc,
        );
        let d = g.sub(&known, p, RoundingMode::None);
        assert!(
            d.is_zero()
                || d.exponent().ok_or(crate::Error::InvalidArgument)?
                    < -((p as crate::Exponent) / 4)
        );
        Ok(())
    }

    #[cfg(feature = "std")]
    #[test]
    fn shared_consts_parallel_pi() -> Result<(), crate::Error> {
        use std::sync::Arc;
        use std::thread;

        let cc = Arc::new(SharedConsts::new()?);
        let mut hs = Vec::new();
        for _ in 0..4 {
            let cc = Arc::clone(&cc);
            hs.push(thread::spawn(move || {
                cc.with(|c| c.pi(128, RoundingMode::ToEven))
            }));
        }
        let mut vals = Vec::with_capacity(hs.len());
        for h in hs {
            vals.push(h.join().map_err(|_| crate::Error::InvalidArgument)?);
        }
        for v in &vals[1..] {
            assert_eq!(vals[0].compare(v), Some(0));
        }
        Ok(())
    }
}
