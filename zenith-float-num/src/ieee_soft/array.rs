//! Dense row-major arrays of software IEEE values and `ExactNum`.
//! A 1-D vector is stored as shape `(1, n)`.

use super::simd::{
    add_u32_lanes, add_u64_lanes, div_u32_lanes, div_u64_lanes, fma_u32_lanes, fma_u64_lanes,
    mul_u32_lanes, mul_u64_lanes, sqrt_u32_lanes, sqrt_u64_lanes, sub_u32_lanes, sub_u64_lanes,
};
use super::{Ieee32, Ieee64};
use crate::defs::Exponent;
use crate::defs::RoundingMode;
use crate::Consts;
use crate::Error;
use crate::ExactNum;
use alloc::vec::Vec;
use core::ops::Neg;

/// Default maximum length of [`ExactNumArray::fft`] / [`ExactNumArray::ifft`] (65,536; was 4,096
/// before 2.0). [`ExactNumArray::fft_with_max_points`] / [`ExactNumArray::ifft_with_max_points`]
/// take the cap per call instead.
pub const FFT_MAX_POINTS: usize = 65_536;
/// Bits of working precision reserved when a superdiagonal is compared to
/// its neighboring diagonals.
const SVD_CONV_GUARD_BITS: Exponent = 4;

trait LaneBits: Copy {
    fn add_lanes(a: &[Self], b: &[Self]) -> Vec<Self>;
    fn mul_lanes(a: &[Self], b: &[Self]) -> Vec<Self>;
    fn sub_lanes(a: &[Self], b: &[Self]) -> Vec<Self>;
    fn div_lanes(a: &[Self], b: &[Self]) -> Vec<Self>;
    fn sqrt_lanes(a: &[Self]) -> Vec<Self>;
    fn fma_lanes(a: &[Self], b: &[Self], c: &[Self]) -> Vec<Self>;
}

impl LaneBits for u32 {
    fn add_lanes(a: &[Self], b: &[Self]) -> Vec<Self> {
        add_u32_lanes(a, b)
    }
    fn mul_lanes(a: &[Self], b: &[Self]) -> Vec<Self> {
        mul_u32_lanes(a, b)
    }
    fn sub_lanes(a: &[Self], b: &[Self]) -> Vec<Self> {
        sub_u32_lanes(a, b)
    }
    fn div_lanes(a: &[Self], b: &[Self]) -> Vec<Self> {
        div_u32_lanes(a, b)
    }
    fn sqrt_lanes(a: &[Self]) -> Vec<Self> {
        sqrt_u32_lanes(a)
    }
    fn fma_lanes(a: &[Self], b: &[Self], c: &[Self]) -> Vec<Self> {
        fma_u32_lanes(a, b, c)
    }
}

impl LaneBits for u64 {
    fn add_lanes(a: &[Self], b: &[Self]) -> Vec<Self> {
        add_u64_lanes(a, b)
    }
    fn mul_lanes(a: &[Self], b: &[Self]) -> Vec<Self> {
        mul_u64_lanes(a, b)
    }
    fn sub_lanes(a: &[Self], b: &[Self]) -> Vec<Self> {
        sub_u64_lanes(a, b)
    }
    fn div_lanes(a: &[Self], b: &[Self]) -> Vec<Self> {
        div_u64_lanes(a, b)
    }
    fn sqrt_lanes(a: &[Self]) -> Vec<Self> {
        sqrt_u64_lanes(a)
    }
    fn fma_lanes(a: &[Self], b: &[Self], c: &[Self]) -> Vec<Self> {
        fma_u64_lanes(a, b, c)
    }
}

/// Contiguous binary32 lanes (`u32` bits), row-major.
#[derive(Debug)]
pub struct Ieee32Array {
    bits: Vec<u32>,
    rows: usize,
    cols: usize,
}

/// Contiguous binary64 lanes (`u64` bits), row-major.
#[derive(Debug)]
pub struct Ieee64Array {
    bits: Vec<u64>,
    rows: usize,
    cols: usize,
}

/// Batch of `ExactNum` values at a shared precision `p`, row-major.
#[derive(Debug)]
pub struct ExactNumArray {
    p: usize,
    vals: Vec<ExactNum>,
    rows: usize,
    cols: usize,
}

macro_rules! impl_ieee_array {
    ($arr:ident, $scalar:ident, $bits:ty) => {
        impl $arr {
            /// Empty 0×0 array.
            pub fn new() -> Self {
                Self {
                    bits: Vec::new(),
                    rows: 0,
                    cols: 0,
                }
            }

            /// Row vector: `n` copies of `fill` (shape `(1, n)`).
            pub fn filled(n: usize, fill: $scalar) -> Self {
                Self {
                    bits: alloc::vec![fill.to_bits(); n],
                    rows: 1,
                    cols: n,
                }
            }

            /// `rows×cols` filled with `fill`.
            pub fn filled_2d(rows: usize, cols: usize, fill: $scalar) -> Option<Self> {
                let n = rows.checked_mul(cols)?;
                Some(Self {
                    bits: alloc::vec![fill.to_bits(); n],
                    rows,
                    cols,
                })
            }

            /// From a slice of IEEE bit patterns as a row vector.
            pub fn from_bits(bits: &[$bits]) -> Self {
                Self {
                    bits: bits.to_vec(),
                    rows: 1,
                    cols: bits.len(),
                }
            }

            /// Row-major `rows×cols`. Length must be `rows*cols`.
            pub fn from_shape(rows: usize, cols: usize, vals: &[$scalar]) -> Option<Self> {
                let n = rows.checked_mul(cols)?;
                if n != vals.len() {
                    return None;
                }
                Some(Self {
                    bits: vals.iter().map(|v| v.to_bits()).collect(),
                    rows,
                    cols,
                })
            }

            /// From scalars as a row vector (shape `(1, n)`).
            pub fn from_values(vals: &[$scalar]) -> Self {
                Self {
                    bits: vals.iter().map(|v| v.to_bits()).collect(),
                    rows: 1,
                    cols: vals.len(),
                }
            }

            /// `(rows, cols)`.
            pub fn shape(&self) -> (usize, usize) {
                (self.rows, self.cols)
            }

            /// Reinterpret the same buffer as `rows×cols` when the product matches.
            pub fn reshape(&self, rows: usize, cols: usize) -> Option<Self> {
                let n = rows.checked_mul(cols)?;
                if n != self.bits.len() {
                    return None;
                }
                Some(Self {
                    bits: self.bits.clone(),
                    rows,
                    cols,
                })
            }

            /// Number of lanes.
            pub fn len(&self) -> usize {
                self.bits.len()
            }

            /// True if there are no lanes.
            pub fn is_empty(&self) -> bool {
                self.bits.is_empty()
            }

            /// IEEE bit patterns.
            pub fn as_bits(&self) -> &[$bits] {
                &self.bits
            }

            /// Lane `i` in storage order, or `None` if out of range.
            pub fn get(&self, i: usize) -> Option<$scalar> {
                self.bits.get(i).copied().map($scalar::from_bits)
            }

            /// Entry `(i, j)`, or `None` if out of range.
            pub fn get2(&self, i: usize, j: usize) -> Option<$scalar> {
                if i >= self.rows || j >= self.cols {
                    return None;
                }
                self.get(i * self.cols + j)
            }

            /// Elementwise add. Shapes must match. Uses integer SIMD when the
            /// architecture provides it (still the software IEEE kernel).
            pub fn add(&self, rhs: &Self) -> Option<Self> {
                if self.rows != rhs.rows || self.cols != rhs.cols {
                    return None;
                }
                Some(Self {
                    bits: <$bits>::add_lanes(&self.bits, &rhs.bits),
                    rows: self.rows,
                    cols: self.cols,
                })
            }

            /// Add a scalar to every lane.
            pub fn add_scalar(&self, s: $scalar) -> Self {
                self.map(|x| x.soft_add(s))
            }

            /// Elementwise sub. Shapes must match. Integer SIMD via sign-bit
            /// flip then add.
            pub fn sub(&self, rhs: &Self) -> Option<Self> {
                if self.rows != rhs.rows || self.cols != rhs.cols {
                    return None;
                }
                Some(Self {
                    bits: <$bits>::sub_lanes(&self.bits, &rhs.bits),
                    rows: self.rows,
                    cols: self.cols,
                })
            }

            /// Elementwise mul. Shapes must match. Integer SIMD significand
            /// products on the all-normal path.
            pub fn mul(&self, rhs: &Self) -> Option<Self> {
                if self.rows != rhs.rows || self.cols != rhs.cols {
                    return None;
                }
                Some(Self {
                    bits: <$bits>::mul_lanes(&self.bits, &rhs.bits),
                    rows: self.rows,
                    cols: self.cols,
                })
            }

            /// Multiply every lane by a scalar.
            pub fn mul_scalar(&self, s: $scalar) -> Self {
                self.map(|x| x.soft_mul(s))
            }

            /// Elementwise div. Shapes must match. Integer SIMD unpack on the
            /// all-normal path; significand quotient is integer `/` per lane.
            pub fn div(&self, rhs: &Self) -> Option<Self> {
                if self.rows != rhs.rows || self.cols != rhs.cols {
                    return None;
                }
                Some(Self {
                    bits: <$bits>::div_lanes(&self.bits, &rhs.bits),
                    rows: self.rows,
                    cols: self.cols,
                })
            }

            /// Elementwise sqrt. Integer SIMD unpack on non-negative normals.
            pub fn sqrt(&self) -> Self {
                Self {
                    bits: <$bits>::sqrt_lanes(&self.bits),
                    rows: self.rows,
                    cols: self.cols,
                }
            }

            /// Elementwise fused multiply-add \(a\cdot b + c\). Shapes must match.
            /// Integer SIMD significand products on the all-normal path.
            pub fn fma(&self, b: &Self, c: &Self) -> Option<Self> {
                if self.rows != b.rows
                    || self.cols != b.cols
                    || self.rows != c.rows
                    || self.cols != c.cols
                {
                    return None;
                }
                Some(Self {
                    bits: <$bits>::fma_lanes(&self.bits, &b.bits, &c.bits),
                    rows: self.rows,
                    cols: self.cols,
                })
            }

            /// Sequential IEEE sum (one rounding per add).
            pub fn sum(&self) -> $scalar {
                let mut acc = $scalar::ZERO;
                for &b in &self.bits {
                    acc = acc.soft_add($scalar::from_bits(b));
                }
                acc
            }

            /// Sequential dot product (mul then add, two rounds per term).
            pub fn dot(&self, rhs: &Self) -> Option<$scalar> {
                if self.len() != rhs.len() {
                    return None;
                }
                let mut acc = $scalar::ZERO;
                for (a, b) in self.bits.iter().zip(rhs.bits.iter()) {
                    acc = acc.soft_add($scalar::from_bits(*a).soft_mul($scalar::from_bits(*b)));
                }
                Some(acc)
            }

            /// Software matmul: `(m×k)(k×n) → (m×n)`. Sequential IEEE mul-then-add per term.
            pub fn matmul(&self, rhs: &Self) -> Option<Self> {
                if self.cols != rhs.rows {
                    return None;
                }
                let m = self.rows;
                let k = self.cols;
                let n = rhs.cols;
                let mut bits = alloc::vec![$scalar::ZERO.to_bits(); m.checked_mul(n)?];
                for i in 0..m {
                    for j in 0..n {
                        let mut acc = $scalar::ZERO;
                        for t in 0..k {
                            let a = $scalar::from_bits(self.bits[i * k + t]);
                            let b = $scalar::from_bits(rhs.bits[t * n + j]);
                            acc = acc.soft_add(a.soft_mul(b));
                        }
                        bits[i * n + j] = acc.to_bits();
                    }
                }
                Some(Self {
                    bits,
                    rows: m,
                    cols: n,
                })
            }

            fn map(&self, op: impl Fn($scalar) -> $scalar) -> Self {
                Self {
                    bits: self
                        .bits
                        .iter()
                        .map(|&b| op($scalar::from_bits(b)).to_bits())
                        .collect(),
                    rows: self.rows,
                    cols: self.cols,
                }
            }

            /// Widen each lane, apply `op`, IEEE-round back.
            pub fn map_exact<F>(&self, p: usize, mut op: F) -> Self
            where
                F: FnMut(&ExactNum) -> ExactNum,
            {
                Self {
                    bits: self
                        .bits
                        .iter()
                        .map(|&b| {
                            let x = $scalar::from_bits(b).to_exact_body(p);
                            $scalar::from_exact(&op(&x)).to_bits()
                        })
                        .collect(),
                    rows: self.rows,
                    cols: self.cols,
                }
            }
        }

        impl Default for $arr {
            fn default() -> Self {
                Self::new()
            }
        }
    };
}

impl_ieee_array!(Ieee32Array, Ieee32, u32);
impl_ieee_array!(Ieee64Array, Ieee64, u64);

macro_rules! ieee_unary_exact {
    ($p:expr, $($name:ident => $body:ident),+ $(,)?) => {
        $(
            #[doc = concat!("Elementwise `", stringify!($name), "` via `ExactNum`.")]
            pub fn $name(&self, cc: &mut Consts) -> Self {
                self.map_exact($p, |x| x.$body($p, RoundingMode::ToEven, cc))
            }
        )+
    };
}

macro_rules! ieee_array_specials {
    ($arr:ident, $scalar:ident, $p:expr) => {
        impl $arr {
            ieee_unary_exact!(
                $p,
                exp => exp_body,
                exp2 => exp2_body,
                exp10 => exp10_body,
                expm1 => expm1_body,
                ln => ln_body,
                log2 => log2_body,
                log10 => log10_body,
                log1p => log1p_body,
                sin => sin_body,
                cos => cos_body,
                tan => tan_body,
                asin => asin_body,
                acos => acos_body,
                atan => atan_body,
                sinh => sinh_body,
                cosh => cosh_body,
                tanh => tanh_body,
                asinh => asinh_body,
                acosh => acosh_body,
                atanh => atanh_body,
                erf => erf_body,
                erfc => erfc_body,
                gamma => gamma_body,
                ln_gamma => ln_gamma_body,
                digamma => digamma_body,
                ei => ei_body,
                si => si_body,
                ci => ci_body,
                li => li_body,
                fresnel_s => fresnel_s_body,
                fresnel_c => fresnel_c_body,
                ai => ai_body,
                bi => bi_body,
                elliptic_k => elliptic_k_body,
                rem_pi => rem_pi_body,
            );

            /// Elementwise complete `E(m)` via `ExactNum`.
            pub fn elliptic_e_complete(&self, cc: &mut Consts) -> Self {
                self.map_exact($p, |x| {
                    x.elliptic_e_complete_body($p, RoundingMode::ToEven, cc)
                })
            }

            /// Elementwise `cbrt` via `ExactNum`.
            pub fn cbrt(&self) -> Self {
                self.map_exact($p, |x| x.cbrt_body($p, RoundingMode::ToEven))
            }

            /// Elementwise `atan2(self, x)` via `ExactNum`.
            pub fn atan2(&self, x: $scalar, cc: &mut Consts) -> Self {
                let xe = x.to_exact_body($p);
                self.map_exact($p, |y| y.atan2_body(&xe, $p, RoundingMode::ToEven, cc))
            }

            /// Elementwise `hypot(self, other)` via `ExactNum`.
            pub fn hypot(&self, other: $scalar) -> Self {
                let oe = other.to_exact_body($p);
                self.map_exact($p, |x| x.hypot_body(&oe, $p, RoundingMode::ToEven))
            }

            /// Elementwise `pow(self, n)` via `ExactNum`.
            pub fn pow(&self, n: $scalar, cc: &mut Consts) -> Self {
                let ne = n.to_exact_body($p);
                self.map_exact($p, |x| x.pow_body(&ne, $p, RoundingMode::ToEven, cc))
            }

            /// Elementwise `log(self, base)` via `ExactNum`.
            pub fn log(&self, base: $scalar, cc: &mut Consts) -> Self {
                let be = base.to_exact_body($p);
                self.map_exact($p, |x| x.log_body(&be, $p, RoundingMode::ToEven, cc))
            }

            /// Elementwise `γ(self, x)` via `ExactNum`.
            pub fn gammainc(&self, x: $scalar, cc: &mut Consts) -> Self {
                let xe = x.to_exact_body($p);
                self.map_exact($p, |s| s.gammainc_body(&xe, $p, RoundingMode::ToEven, cc))
            }

            /// Elementwise `Γ(self, x)` via `ExactNum`.
            pub fn gammainc_upper(&self, x: $scalar, cc: &mut Consts) -> Self {
                let xe = x.to_exact_body($p);
                self.map_exact($p, |s| {
                    s.gammainc_upper_body(&xe, $p, RoundingMode::ToEven, cc)
                })
            }

            /// Elementwise integer-order `J_n(self)`.
            pub fn bessel_j(&self, n: usize, cc: &mut Consts) -> Self {
                self.map_exact($p, |x| x.bessel_j_body(n, $p, RoundingMode::ToEven, cc))
            }

            /// Elementwise `J_ν(self)` for a shared real order.
            pub fn bessel_j_nu(&self, nu: $scalar, cc: &mut Consts) -> Self {
                let n = nu.to_exact_body($p);
                self.map_exact($p, |x| x.bessel_j_nu_body(&n, $p, RoundingMode::ToEven, cc))
            }

            /// Elementwise `Y_ν(self)`.
            pub fn bessel_y(&self, nu: $scalar, cc: &mut Consts) -> Self {
                let n = nu.to_exact_body($p);
                self.map_exact($p, |x| x.bessel_y_body(&n, $p, RoundingMode::ToEven, cc))
            }

            /// Elementwise `I_ν(self)`.
            pub fn bessel_i(&self, nu: $scalar, cc: &mut Consts) -> Self {
                let n = nu.to_exact_body($p);
                self.map_exact($p, |x| x.bessel_i_body(&n, $p, RoundingMode::ToEven, cc))
            }

            /// Elementwise `K_ν(self)`.
            pub fn bessel_k(&self, nu: $scalar, cc: &mut Consts) -> Self {
                let n = nu.to_exact_body($p);
                self.map_exact($p, |x| x.bessel_k_body(&n, $p, RoundingMode::ToEven, cc))
            }

            /// Elementwise `P_n(self)`.
            pub fn legendre_p(&self, n: u32) -> Self {
                self.map_exact($p, |x| x.legendre_p_body(n, $p, RoundingMode::ToEven))
            }

            /// Elementwise `P_n^m(self)`.
            pub fn assoc_legendre_p(&self, n: u32, m: i32) -> Self {
                self.map_exact($p, |x| {
                    x.assoc_legendre_p_body(n, m, $p, RoundingMode::ToEven)
                })
            }

            /// Elementwise `F(self | m)`.
            pub fn elliptic_f(&self, m: $scalar, cc: &mut Consts) -> Self {
                let me = m.to_exact_body($p);
                self.map_exact($p, |x| x.elliptic_f_body(&me, $p, RoundingMode::ToEven, cc))
            }

            /// Elementwise incomplete `E(self | m)`.
            pub fn elliptic_e(&self, m: $scalar, cc: &mut Consts) -> Self {
                let me = m.to_exact_body($p);
                self.map_exact($p, |x| x.elliptic_e_body(&me, $p, RoundingMode::ToEven, cc))
            }

            /// Elementwise `sn(self | m)`.
            pub fn jacobi_sn(&self, m: $scalar, cc: &mut Consts) -> Self {
                let me = m.to_exact_body($p);
                self.map_exact($p, |x| x.jacobi_sn_body(&me, $p, RoundingMode::ToEven, cc))
            }

            /// Elementwise `cn(self | m)`.
            pub fn jacobi_cn(&self, m: $scalar, cc: &mut Consts) -> Self {
                let me = m.to_exact_body($p);
                self.map_exact($p, |x| x.jacobi_cn_body(&me, $p, RoundingMode::ToEven, cc))
            }

            /// Elementwise `dn(self | m)`.
            pub fn jacobi_dn(&self, m: $scalar, cc: &mut Consts) -> Self {
                let me = m.to_exact_body($p);
                self.map_exact($p, |x| x.jacobi_dn_body(&me, $p, RoundingMode::ToEven, cc))
            }

            /// Elementwise `am(self | m)`.
            pub fn jacobi_am(&self, m: $scalar, cc: &mut Consts) -> Self {
                let me = m.to_exact_body($p);
                self.map_exact($p, |x| x.jacobi_am_body(&me, $p, RoundingMode::ToEven, cc))
            }

            /// Elementwise `cd(self | m)`.
            pub fn jacobi_cd(&self, m: $scalar, cc: &mut Consts) -> Self {
                let me = m.to_exact_body($p);
                self.map_exact($p, |x| x.jacobi_cd_body(&me, $p, RoundingMode::ToEven, cc))
            }

            /// Elementwise `ns(self | m)`.
            pub fn jacobi_ns(&self, m: $scalar, cc: &mut Consts) -> Self {
                let me = m.to_exact_body($p);
                self.map_exact($p, |x| x.jacobi_ns_body(&me, $p, RoundingMode::ToEven, cc))
            }

            /// Elementwise `nc(self | m)`.
            pub fn jacobi_nc(&self, m: $scalar, cc: &mut Consts) -> Self {
                let me = m.to_exact_body($p);
                self.map_exact($p, |x| x.jacobi_nc_body(&me, $p, RoundingMode::ToEven, cc))
            }

            /// Elementwise `nd(self | m)`.
            pub fn jacobi_nd(&self, m: $scalar, cc: &mut Consts) -> Self {
                let me = m.to_exact_body($p);
                self.map_exact($p, |x| x.jacobi_nd_body(&me, $p, RoundingMode::ToEven, cc))
            }

            /// Elementwise `sc(self | m)`.
            pub fn jacobi_sc(&self, m: $scalar, cc: &mut Consts) -> Self {
                let me = m.to_exact_body($p);
                self.map_exact($p, |x| x.jacobi_sc_body(&me, $p, RoundingMode::ToEven, cc))
            }

            /// Elementwise `sd(self | m)`.
            pub fn jacobi_sd(&self, m: $scalar, cc: &mut Consts) -> Self {
                let me = m.to_exact_body($p);
                self.map_exact($p, |x| x.jacobi_sd_body(&me, $p, RoundingMode::ToEven, cc))
            }

            /// Elementwise `cs(self | m)`.
            pub fn jacobi_cs(&self, m: $scalar, cc: &mut Consts) -> Self {
                let me = m.to_exact_body($p);
                self.map_exact($p, |x| x.jacobi_cs_body(&me, $p, RoundingMode::ToEven, cc))
            }

            /// Elementwise `ds(self | m)`.
            pub fn jacobi_ds(&self, m: $scalar, cc: &mut Consts) -> Self {
                let me = m.to_exact_body($p);
                self.map_exact($p, |x| x.jacobi_ds_body(&me, $p, RoundingMode::ToEven, cc))
            }

            /// Elementwise `dc(self | m)`.
            pub fn jacobi_dc(&self, m: $scalar, cc: &mut Consts) -> Self {
                let me = m.to_exact_body($p);
                self.map_exact($p, |x| x.jacobi_dc_body(&me, $p, RoundingMode::ToEven, cc))
            }

            /// Elementwise complete `Π(n, m)` with `self = n`.
            pub fn elliptic_pi_complete(&self, m: $scalar, cc: &mut Consts) -> Self {
                let me = m.to_exact_body($p);
                self.map_exact($p, |n| {
                    n.elliptic_pi_complete_body(&me, $p, RoundingMode::ToEven, cc)
                })
            }

            /// Elementwise `Π(self; x | m)`.
            pub fn elliptic_pi(&self, x: $scalar, m: $scalar, cc: &mut Consts) -> Self {
                let xe = x.to_exact_body($p);
                let me = m.to_exact_body($p);
                self.map_exact($p, |n| {
                    n.elliptic_pi_body(&xe, &me, $p, RoundingMode::ToEven, cc)
                })
            }

            /// Elementwise `{}_2F_1(self, b; c; z)`.
            pub fn hypergeom_2f1(
                &self,
                b: $scalar,
                c: $scalar,
                z: $scalar,
                cc: &mut Consts,
            ) -> Self {
                let be = b.to_exact_body($p);
                let ce = c.to_exact_body($p);
                let ze = z.to_exact_body($p);
                self.map_exact($p, |a| {
                    a.hypergeom_2f1_body(&be, &ce, &ze, $p, RoundingMode::ToEven, cc)
                })
            }

            /// Elementwise `I_x(self, b)`.
            pub fn betainc(&self, b: $scalar, x: $scalar, cc: &mut Consts) -> Self {
                let be = b.to_exact_body($p);
                let xe = x.to_exact_body($p);
                self.map_exact($p, |a| {
                    a.betainc_body(&be, &xe, $p, RoundingMode::ToEven, cc)
                })
            }
        }
    };
}

ieee_array_specials!(Ieee32Array, Ieee32, 64);
ieee_array_specials!(Ieee64Array, Ieee64, 128);

impl Ieee64Array {
    pub(crate) fn from_parts(rows: usize, cols: usize, bits: Vec<u64>) -> Result<Self, Error> {
        let n = rows.checked_mul(cols).ok_or(Error::InvalidArgument)?;
        if n != bits.len() {
            return Err(Error::InvalidArgument);
        }
        Ok(Self { bits, rows, cols })
    }
}

macro_rules! exact_arr_p_rm_cc {
    ($($name:ident => $body:ident),+ $(,)?) => {
        $(
            #[doc = concat!("Elementwise [`ExactNum::", stringify!($name), "`]. `cc` is the constants cache, not a global.")]
            ///
            /// A precision outside `MIN_PRECISION..=MAX_PRECISION` gives the refused array at once: 1×1,
            /// its one element NaN(InvalidArgument), precision 0.
            pub fn $name(&self, p: usize, rm: RoundingMode, cc: &mut Consts) -> Self {
                if !crate::defs::precision_in_range(p) {
                    return crate::defs::Refuse::refused();
                }
                self.map_at(p, |x| x.$body(p, rm, cc))
            }
        )+
    };
}

/// Elementwise negation: takes the array and flips every sign in place.
/// Elementwise `self + rhs` at the array's precision, written into `self`'s own storage; `None` when
/// the shapes differ. (A trait impl: clippy reserves an inherent `add(self, _)` for `std::ops::Add`.)
impl core::ops::Add<&ExactNumArray> for ExactNumArray {
    type Output = Option<ExactNumArray>;

    fn add(self, rhs: &ExactNumArray) -> Option<ExactNumArray> {
        let p = self.p;
        self.zip_own(rhs, |a, b| a.add_body(b, p, RoundingMode::ToEven))
    }
}

/// Elementwise `self - rhs`; see the `Add` impl.
impl core::ops::Sub<&ExactNumArray> for ExactNumArray {
    type Output = Option<ExactNumArray>;

    fn sub(self, rhs: &ExactNumArray) -> Option<ExactNumArray> {
        let p = self.p;
        self.zip_own(rhs, |a, b| a.sub_body(b, p, RoundingMode::ToEven))
    }
}

impl core::ops::Neg for ExactNumArray {
    type Output = ExactNumArray;
    fn neg(mut self) -> ExactNumArray {
        for x in self.vals.iter_mut() {
            x.inv_sign();
        }
        self
    }
}

/// A refused array (precision outside `MIN_PRECISION..=MAX_PRECISION`): one `NaN(InvalidArgument)`, stored precision 0.
impl crate::defs::Refuse for ExactNumArray {
    fn refused() -> Self {
        Self {
            p: 0,
            vals: alloc::vec![ExactNum::nan(Some(Error::InvalidArgument))],
            rows: 1,
            cols: 1,
        }
    }
}

impl ExactNumArray {
    /// Empty 0×0 array at precision `p`.
    ///
    /// Refused: a precision `p` outside `MIN_PRECISION..=MAX_PRECISION` returns the refused array: 1×1, holding
    /// `NaN(InvalidArgument)`, with stored precision 0.
    pub fn new(p: usize) -> Self {
        if !crate::defs::precision_in_range(p) {
            return crate::defs::Refuse::refused();
        }
        Self {
            p,
            vals: Vec::new(),
            rows: 0,
            cols: 0,
        }
    }

    /// Row vector: `n` copies of `fill` (rounded to `p`).
    ///
    /// Refused: a precision `p` outside `MIN_PRECISION..=MAX_PRECISION` returns the refused array: 1×1, holding
    /// `NaN(InvalidArgument)`, with stored precision 0. Every operation on that value refuses at once (the
    /// `InvalidArgument` propagates); nothing is computed or allocated at `p`.
    pub fn filled(p: usize, n: usize, fill: &ExactNum) -> Self {
        if !crate::defs::precision_in_range(p) {
            return crate::defs::Refuse::refused();
        }
        Self::filled_body(p, n, fill)
    }

    /// Body of [`Self::filled`]: the same computation without the ceiling check, for the kernels at
    /// working widths up to `MAX_INTERNAL_WORKING_WIDTH`.
    pub(crate) fn filled_body(p: usize, n: usize, fill: &ExactNum) -> Self {
        let mut v = fill.rounded_to(p, RoundingMode::ToEven);
        if p < crate::defs::MIN_PRECISION {
            v = ExactNum::nan(Some(Error::InvalidArgument));
        }
        Self {
            p,
            vals: alloc::vec![v; n],
            rows: 1,
            cols: n,
        }
    }

    /// `rows×cols` filled with `fill` (rounded to `p`).  Refused: a precision `p` outside
    /// `MIN_PRECISION..=MAX_PRECISION` returns the refused array: 1×1, holding `NaN(InvalidArgument)`, with stored
    /// precision 0. Every operation on that value refuses at once (the `InvalidArgument` propagates); nothing is
    /// computed or allocated at `p`.
    pub fn filled_2d(p: usize, rows: usize, cols: usize, fill: &ExactNum) -> Option<Self> {
        if !crate::defs::precision_in_range(p) {
            return crate::defs::Refuse::refused();
        }
        Self::filled_2d_body(p, rows, cols, fill)
    }

    /// Body of [`Self::filled_2d`]: the same computation without the ceiling check, for the kernels at
    /// working widths up to `MAX_INTERNAL_WORKING_WIDTH`.
    pub(crate) fn filled_2d_body(
        p: usize,
        rows: usize,
        cols: usize,
        fill: &ExactNum,
    ) -> Option<Self> {
        let n = rows.checked_mul(cols)?;
        let mut v = fill.rounded_to(p, RoundingMode::ToEven);
        if p < crate::defs::MIN_PRECISION {
            v = ExactNum::nan(Some(Error::InvalidArgument));
        }
        Some(Self {
            p,
            vals: alloc::vec![v; n],
            rows,
            cols,
        })
    }

    /// From values as a row vector; each is rounded to `p`.  Refused: a precision `p` outside
    /// `MIN_PRECISION..=MAX_PRECISION` returns the refused array: 1×1, holding `NaN(InvalidArgument)`, with stored
    /// precision 0. Every operation on that value refuses at once (the `InvalidArgument` propagates); nothing is
    /// computed or allocated at `p`.
    pub fn from_values(p: usize, vals: &[ExactNum]) -> Self {
        if !crate::defs::precision_in_range(p) {
            return crate::defs::Refuse::refused();
        }
        Self::from_values_body(p, vals)
    }

    /// Body of [`Self::from_values`]: the same computation without the ceiling check, for the kernels at
    /// working widths up to `MAX_INTERNAL_WORKING_WIDTH`.
    pub(crate) fn from_values_body(p: usize, vals: &[ExactNum]) -> Self {
        Self {
            p,
            vals: vals
                .iter()
                .map(|x| {
                    let mut y = x.rounded_to(p, RoundingMode::ToEven);
                    if p < crate::defs::MIN_PRECISION {
                        y = ExactNum::nan(Some(Error::InvalidArgument));
                    }
                    y
                })
                .collect(),
            rows: 1,
            cols: vals.len(),
        }
    }

    /// Row-major `rows×cols`. Length must be `rows*cols`.  Refused: a precision `p` outside
    /// `MIN_PRECISION..=MAX_PRECISION` returns the refused array: 1×1, holding `NaN(InvalidArgument)`, with stored
    /// precision 0. Every operation on that value refuses at once (the `InvalidArgument` propagates); nothing is
    /// computed or allocated at `p`.
    pub fn from_shape(p: usize, rows: usize, cols: usize, vals: &[ExactNum]) -> Option<Self> {
        if !crate::defs::precision_in_range(p) {
            return crate::defs::Refuse::refused();
        }
        Self::from_shape_body(p, rows, cols, vals)
    }

    /// Body of [`Self::from_shape`]: the same computation without the ceiling check, for the kernels at
    /// working widths up to `MAX_INTERNAL_WORKING_WIDTH`.
    pub(crate) fn from_shape_body(
        p: usize,
        rows: usize,
        cols: usize,
        vals: &[ExactNum],
    ) -> Option<Self> {
        let n = rows.checked_mul(cols)?;
        if n != vals.len() {
            return None;
        }
        Some(Self {
            p,
            vals: vals
                .iter()
                .map(|x| {
                    let mut y = x.rounded_to(p, RoundingMode::ToEven);
                    if p < crate::defs::MIN_PRECISION {
                        y = ExactNum::nan(Some(Error::InvalidArgument));
                    }
                    y
                })
                .collect(),
            rows,
            cols,
        })
    }

    /// Fill `shape` from `dist` at `(p, rm)`. `None` if the shape product overflows.
    #[cfg(any(test, feature = "random"))]
    pub fn random_fill(
        shape: (usize, usize),
        dist: &crate::RandomDist,
        p: usize,
        rm: RoundingMode,
        cc: &mut Consts,
    ) -> Option<Self> {
        let (rows, cols) = shape;
        let n = rows.checked_mul(cols)?;
        let mut vals = Vec::with_capacity(n);
        for _ in 0..n {
            let v = match dist {
                crate::RandomDist::Uniform(a, b) => ExactNum::random_uniform(a, b, p, rm),
                crate::RandomDist::Normal(mu, sigma) => {
                    ExactNum::random_gaussian(mu, sigma, p, rm, cc)
                }
                crate::RandomDist::Exponential(lambda) => {
                    ExactNum::random_exponential(lambda, p, rm, cc)
                }
            };
            vals.push(v);
        }
        Some(Self {
            p,
            vals,
            rows,
            cols,
        })
    }

    pub(crate) fn from_parts(
        p: usize,
        rows: usize,
        cols: usize,
        vals: Vec<ExactNum>,
    ) -> Result<Self, Error> {
        let n = rows.checked_mul(cols).ok_or(Error::InvalidArgument)?;
        if n != vals.len() {
            return Err(Error::InvalidArgument);
        }
        Ok(Self {
            p,
            vals,
            rows,
            cols,
        })
    }

    /// Shared precision.
    pub fn precision(&self) -> usize {
        self.p
    }

    /// `(rows, cols)`.
    pub fn shape(&self) -> (usize, usize) {
        (self.rows, self.cols)
    }

    /// Reinterpret the same buffer as `rows×cols` when the product matches.
    pub fn reshape(&self, rows: usize, cols: usize) -> Option<Self> {
        let n = rows.checked_mul(cols)?;
        if n != self.vals.len() {
            return None;
        }
        Some(Self {
            p: self.p,
            vals: self.vals.clone(),
            rows,
            cols,
        })
    }

    /// Number of lanes.
    pub fn len(&self) -> usize {
        self.vals.len()
    }

    /// True if there are no lanes.
    pub fn is_empty(&self) -> bool {
        self.vals.is_empty()
    }

    /// Lane `i` in storage order.
    pub fn get(&self, i: usize) -> Option<&ExactNum> {
        self.vals.get(i)
    }

    /// Entry `(i, j)`, or `None` if out of range.
    pub fn get2(&self, i: usize, j: usize) -> Option<&ExactNum> {
        if i >= self.rows || j >= self.cols {
            return None;
        }
        self.get(i * self.cols + j)
    }

    /// All values in row-major order.
    pub fn as_slice(&self) -> &[ExactNum] {
        &self.vals
    }

    /// Add a scalar to every lane.
    pub fn add_scalar(self, s: &ExactNum) -> Self {
        let p = self.p;
        self.map_own(p, |x| x.add_body(s, p, RoundingMode::ToEven))
    }

    /// Elementwise mul.
    pub fn mul(&self, rhs: &Self) -> Option<Self> {
        self.zip(rhs, |a, b| {
            ExactNum::mul_ref_body(a, b, self.p, RoundingMode::ToEven)
        })
    }

    /// Multiply every lane by a scalar.
    pub fn mul_scalar(&self, s: &ExactNum) -> Self {
        Self {
            p: self.p,
            vals: self
                .vals
                .iter()
                .map(|x| ExactNum::mul_ref_body(x, s, self.p, RoundingMode::ToEven))
                .collect(),
            rows: self.rows,
            cols: self.cols,
        }
    }

    /// Elementwise div.
    pub fn div(&self, rhs: &Self) -> Option<Self> {
        self.zip(rhs, |a, b| {
            ExactNum::div_ref_body(a, b, self.p, RoundingMode::ToEven)
        })
    }

    /// Sequential sum at `p`.
    pub fn sum(&self) -> ExactNum {
        let mut acc = ExactNum::from_u8_body(0, self.p);
        for v in &self.vals {
            acc = acc.add_body(v, self.p, RoundingMode::ToEven);
        }
        acc
    }

    /// Sequential dot product at `p`.
    pub fn dot(&self, rhs: &Self) -> Option<ExactNum> {
        if self.len() != rhs.len() {
            return None;
        }
        let mut acc = ExactNum::from_u8_body(0, self.p);
        for (a, b) in self.vals.iter().zip(rhs.vals.iter()) {
            let t = ExactNum::mul_ref_body(a, b, self.p, RoundingMode::ToEven);
            acc = acc.add_body(&t, self.p, RoundingMode::ToEven);
        }
        Some(acc)
    }

    /// Software matmul: `(m×k)(k×n) → (m×n)`. Sequential mul-then-add at `p`.
    pub fn matmul(&self, rhs: &Self) -> Option<Self> {
        if self.cols != rhs.rows {
            return None;
        }
        let m = self.rows;
        let k = self.cols;
        let n = rhs.cols;
        let mut vals = Vec::with_capacity(m.checked_mul(n)?);
        for i in 0..m {
            for j in 0..n {
                let mut acc = ExactNum::from_u8_body(0, self.p);
                for t in 0..k {
                    let prod = ExactNum::mul_ref_body(
                        &self.vals[i * k + t],
                        &rhs.vals[t * n + j],
                        self.p,
                        RoundingMode::ToEven,
                    );
                    acc = acc.add_body(&prod, self.p, RoundingMode::ToEven);
                }
                vals.push(acc);
            }
        }
        Some(Self {
            p: self.p,
            vals,
            rows: m,
            cols: n,
        })
    }

    /// Elementwise integer part.
    pub fn int(self) -> Self {
        let p = self.p;
        self.map_own(p, |x| x.int())
    }
    /// Elementwise fractional part.
    pub fn fract(self) -> Self {
        let p = self.p;
        self.map_own(p, |x| x.fract())
    }
    /// Elementwise `ceil`.
    pub fn ceil(self) -> Self {
        let p = self.p;
        self.map_own(p, |x| x.ceil())
    }
    /// Elementwise `floor`.
    pub fn floor(self) -> Self {
        let p = self.p;
        self.map_own(p, |x| x.floor())
    }
    /// Elementwise `round` with `n` binary fractional bits.
    pub fn round(self, n: usize, rm: RoundingMode) -> Self {
        let p = self.p;
        self.map_own(p, |x| x.round(n, rm))
    }
    /// Elementwise absolute value. Takes ownership; every element is updated in place.
    pub fn abs(mut self) -> Self {
        for x in self.vals.iter_mut() {
            if x.is_negative() {
                x.inv_sign();
            }
        }
        self
    }
    /// Elementwise signum.
    pub fn signum(&self) -> Self {
        self.map_at(self.p, |x| x.signum())
    }
    /// Elementwise reciprocal.
    pub fn reciprocal(&self, p: usize, rm: RoundingMode) -> Self {
        if !crate::defs::precision_in_range(p) {
            return crate::defs::Refuse::refused();
        }
        self.reciprocal_body(p, rm)
    }

    /// Body of [`Self::reciprocal`]: the same computation without the ceiling check, for the kernels at
    /// working widths up to `MAX_INTERNAL_WORKING_WIDTH`.
    pub(crate) fn reciprocal_body(&self, p: usize, rm: RoundingMode) -> Self {
        self.map_at(p, |x| x.reciprocal_body(p, rm))
    }
    /// Elementwise `nth_root`.
    pub fn nth_root(&self, n: usize, p: usize, rm: RoundingMode) -> Self {
        if !crate::defs::precision_in_range(p) {
            return crate::defs::Refuse::refused();
        }
        self.nth_root_body(n, p, rm)
    }

    /// Body of [`Self::nth_root`]: the same computation without the ceiling check, for the kernels at
    /// working widths up to `MAX_INTERNAL_WORKING_WIDTH`.
    pub(crate) fn nth_root_body(&self, n: usize, p: usize, rm: RoundingMode) -> Self {
        self.map_at(p, |x| x.nth_root_body(n, p, rm))
    }
    /// Elementwise `powi`.
    pub fn powi(&self, n: usize, p: usize, rm: RoundingMode) -> Self {
        if !crate::defs::precision_in_range(p) {
            return crate::defs::Refuse::refused();
        }
        self.powi_body(n, p, rm)
    }

    /// Body of [`Self::powi`]: the same computation without the ceiling check, for the kernels at
    /// working widths up to `MAX_INTERNAL_WORKING_WIDTH`.
    pub(crate) fn powi_body(&self, n: usize, p: usize, rm: RoundingMode) -> Self {
        self.map_at(p, |x| x.powi_body(n, p, rm))
    }
    /// Elementwise `powsi`.
    pub fn powsi(&self, n: i64, p: usize, rm: RoundingMode) -> Self {
        if !crate::defs::precision_in_range(p) {
            return crate::defs::Refuse::refused();
        }
        self.powsi_body(n, p, rm)
    }

    /// Body of [`Self::powsi`]: the same computation without the ceiling check, for the kernels at
    /// working widths up to `MAX_INTERNAL_WORKING_WIDTH`.
    pub(crate) fn powsi_body(&self, n: i64, p: usize, rm: RoundingMode) -> Self {
        self.map_at(p, |x| x.powsi_body(n, p, rm))
    }

    exact_arr_p_rm_cc!(
        sin => sin_body,
        cos => cos_body,
        tan => tan_body,
        asin => asin_body,
        acos => acos_body,
        atan => atan_body,
        sinh => sinh_body,
        cosh => cosh_body,
        tanh => tanh_body,
        asinh => asinh_body,
        acosh => acosh_body,
        atanh => atanh_body,
        exp => exp_body,
        exp2 => exp2_body,
        exp10 => exp10_body,
        expm1 => expm1_body,
        ln => ln_body,
        log2 => log2_body,
        log10 => log10_body,
        log1p => log1p_body,
        erf => erf_body,
        erfc => erfc_body,
        gamma => gamma_body,
        ln_gamma => ln_gamma_body,
        digamma => digamma_body,
        ei => ei_body,
        si => si_body,
        ci => ci_body,
        li => li_body,
        fresnel_s => fresnel_s_body,
        fresnel_c => fresnel_c_body,
        ai => ai_body,
        bi => bi_body,
        elliptic_k => elliptic_k_body,
        elliptic_e_complete => elliptic_e_complete_body,
        rem_pi => rem_pi_body,
    );

    /// Elementwise `(sin, cos)` with a shared argument reduction.
    pub fn sin_cos(&self, p: usize, rm: RoundingMode, cc: &mut Consts) -> (Self, Self) {
        if !crate::defs::precision_in_range(p) {
            return crate::defs::Refuse::refused();
        }
        self.sin_cos_body(p, rm, cc)
    }

    /// Body of [`Self::sin_cos`]: the same computation without the ceiling check, for the kernels at
    /// working widths up to `MAX_INTERNAL_WORKING_WIDTH`.
    pub(crate) fn sin_cos_body(&self, p: usize, rm: RoundingMode, cc: &mut Consts) -> (Self, Self) {
        let mut s = Vec::with_capacity(self.vals.len());
        let mut c = Vec::with_capacity(self.vals.len());
        for x in &self.vals {
            let (sv, cv) = x.sin_cos_body(p, rm, cc);
            s.push(sv);
            c.push(cv);
        }
        (
            Self {
                p,
                vals: s,
                rows: self.rows,
                cols: self.cols,
            },
            Self {
                p,
                vals: c,
                rows: self.rows,
                cols: self.cols,
            },
        )
    }

    /// Elementwise `(sinh, cosh)` with a shared evaluation.
    pub fn sinh_cosh(&self, p: usize, rm: RoundingMode, cc: &mut Consts) -> (Self, Self) {
        if !crate::defs::precision_in_range(p) {
            return crate::defs::Refuse::refused();
        }
        self.sinh_cosh_body(p, rm, cc)
    }

    /// Body of [`Self::sinh_cosh`]: the same computation without the ceiling check, for the kernels at
    /// working widths up to `MAX_INTERNAL_WORKING_WIDTH`.
    pub(crate) fn sinh_cosh_body(
        &self,
        p: usize,
        rm: RoundingMode,
        cc: &mut Consts,
    ) -> (Self, Self) {
        let mut s = Vec::with_capacity(self.vals.len());
        let mut c = Vec::with_capacity(self.vals.len());
        for x in &self.vals {
            let (sv, cv) = x.sinh_cosh_body(p, rm, cc);
            s.push(sv);
            c.push(cv);
        }
        (
            Self {
                p,
                vals: s,
                rows: self.rows,
                cols: self.cols,
            },
            Self {
                p,
                vals: c,
                rows: self.rows,
                cols: self.cols,
            },
        )
    }

    /// Elementwise `sqrt`.
    pub fn sqrt(&self, p: usize, rm: RoundingMode) -> Self {
        if !crate::defs::precision_in_range(p) {
            return crate::defs::Refuse::refused();
        }
        self.sqrt_body(p, rm)
    }

    /// Body of [`Self::sqrt`]: the same computation without the ceiling check, for the kernels at
    /// working widths up to `MAX_INTERNAL_WORKING_WIDTH`.
    pub(crate) fn sqrt_body(&self, p: usize, rm: RoundingMode) -> Self {
        self.map_at(p, |x| x.sqrt_body(p, rm))
    }

    /// Elementwise `cbrt`.
    pub fn cbrt(&self, p: usize, rm: RoundingMode) -> Self {
        if !crate::defs::precision_in_range(p) {
            return crate::defs::Refuse::refused();
        }
        self.cbrt_body(p, rm)
    }

    /// Body of [`Self::cbrt`]: the same computation without the ceiling check, for the kernels at
    /// working widths up to `MAX_INTERNAL_WORKING_WIDTH`.
    pub(crate) fn cbrt_body(&self, p: usize, rm: RoundingMode) -> Self {
        self.map_at(p, |x| x.cbrt_body(p, rm))
    }

    /// Elementwise `P_n(self)`.
    pub fn legendre_p(&self, n: u32, p: usize, rm: RoundingMode) -> Self {
        if !crate::defs::precision_in_range(p) {
            return crate::defs::Refuse::refused();
        }
        self.legendre_p_body(n, p, rm)
    }

    /// Body of [`Self::legendre_p`]: the same computation without the ceiling check, for the kernels at
    /// working widths up to `MAX_INTERNAL_WORKING_WIDTH`.
    pub(crate) fn legendre_p_body(&self, n: u32, p: usize, rm: RoundingMode) -> Self {
        self.map_at(p, |x| x.legendre_p_body(n, p, rm))
    }

    /// Elementwise `P_n^m(self)`.
    pub fn assoc_legendre_p(&self, n: u32, m: i32, p: usize, rm: RoundingMode) -> Self {
        if !crate::defs::precision_in_range(p) {
            return crate::defs::Refuse::refused();
        }
        self.assoc_legendre_p_body(n, m, p, rm)
    }

    /// Body of [`Self::assoc_legendre_p`]: the same computation without the ceiling check, for the kernels at
    /// working widths up to `MAX_INTERNAL_WORKING_WIDTH`.
    pub(crate) fn assoc_legendre_p_body(&self, n: u32, m: i32, p: usize, rm: RoundingMode) -> Self {
        self.map_at(p, |x| x.assoc_legendre_p_body(n, m, p, rm))
    }

    /// Elementwise `hypot(self, other)`.
    pub fn hypot(&self, other: &ExactNum, p: usize, rm: RoundingMode) -> Self {
        if !crate::defs::precision_in_range(p) {
            return crate::defs::Refuse::refused();
        }
        self.hypot_body(other, p, rm)
    }

    /// Body of [`Self::hypot`]: the same computation without the ceiling check, for the kernels at
    /// working widths up to `MAX_INTERNAL_WORKING_WIDTH`.
    pub(crate) fn hypot_body(&self, other: &ExactNum, p: usize, rm: RoundingMode) -> Self {
        self.map_at(p, |x| x.hypot_body(other, p, rm))
    }

    /// Elementwise `atan2(self, x)`. `cc` is the constants cache, not a global.
    pub fn atan2(&self, x: &ExactNum, p: usize, rm: RoundingMode, cc: &mut Consts) -> Self {
        if !crate::defs::precision_in_range(p) {
            return crate::defs::Refuse::refused();
        }
        self.atan2_body(x, p, rm, cc)
    }

    /// Body of [`Self::atan2`]: the same computation without the ceiling check, for the kernels at
    /// working widths up to `MAX_INTERNAL_WORKING_WIDTH`.
    pub(crate) fn atan2_body(
        &self,
        x: &ExactNum,
        p: usize,
        rm: RoundingMode,
        cc: &mut Consts,
    ) -> Self {
        self.map_at(p, |y| y.atan2_body(x, p, rm, cc))
    }

    /// Elementwise `pow(self, n)`.
    pub fn pow(&self, n: &ExactNum, p: usize, rm: RoundingMode, cc: &mut Consts) -> Self {
        if !crate::defs::precision_in_range(p) {
            return crate::defs::Refuse::refused();
        }
        self.pow_body(n, p, rm, cc)
    }

    /// Body of [`Self::pow`]: the same computation without the ceiling check, for the kernels at
    /// working widths up to `MAX_INTERNAL_WORKING_WIDTH`.
    pub(crate) fn pow_body(
        &self,
        n: &ExactNum,
        p: usize,
        rm: RoundingMode,
        cc: &mut Consts,
    ) -> Self {
        self.map_at(p, |x| x.pow_body(n, p, rm, cc))
    }

    /// Elementwise `log(self, base)`.
    pub fn log(&self, base: &ExactNum, p: usize, rm: RoundingMode, cc: &mut Consts) -> Self {
        if !crate::defs::precision_in_range(p) {
            return crate::defs::Refuse::refused();
        }
        self.log_body(base, p, rm, cc)
    }

    /// Body of [`Self::log`]: the same computation without the ceiling check, for the kernels at
    /// working widths up to `MAX_INTERNAL_WORKING_WIDTH`.
    pub(crate) fn log_body(
        &self,
        base: &ExactNum,
        p: usize,
        rm: RoundingMode,
        cc: &mut Consts,
    ) -> Self {
        self.map_at(p, |x| x.log_body(base, p, rm, cc))
    }

    /// Elementwise `γ(self, x)`.
    pub fn gammainc(&self, x: &ExactNum, p: usize, rm: RoundingMode, cc: &mut Consts) -> Self {
        if !crate::defs::precision_in_range(p) {
            return crate::defs::Refuse::refused();
        }
        self.gammainc_body(x, p, rm, cc)
    }

    /// Body of [`Self::gammainc`]: the same computation without the ceiling check, for the kernels at
    /// working widths up to `MAX_INTERNAL_WORKING_WIDTH`.
    pub(crate) fn gammainc_body(
        &self,
        x: &ExactNum,
        p: usize,
        rm: RoundingMode,
        cc: &mut Consts,
    ) -> Self {
        self.map_at(p, |s| s.gammainc_body(x, p, rm, cc))
    }

    /// Elementwise `Γ(self, x)`.
    pub fn gammainc_upper(
        &self,
        x: &ExactNum,
        p: usize,
        rm: RoundingMode,
        cc: &mut Consts,
    ) -> Self {
        if !crate::defs::precision_in_range(p) {
            return crate::defs::Refuse::refused();
        }
        self.gammainc_upper_body(x, p, rm, cc)
    }

    /// Body of [`Self::gammainc_upper`]: the same computation without the ceiling check, for the kernels at
    /// working widths up to `MAX_INTERNAL_WORKING_WIDTH`.
    pub(crate) fn gammainc_upper_body(
        &self,
        x: &ExactNum,
        p: usize,
        rm: RoundingMode,
        cc: &mut Consts,
    ) -> Self {
        self.map_at(p, |s| s.gammainc_upper_body(x, p, rm, cc))
    }

    /// Elementwise integer-order `J_n(self)`.
    pub fn bessel_j(&self, n: usize, p: usize, rm: RoundingMode, cc: &mut Consts) -> Self {
        if !crate::defs::precision_in_range(p) {
            return crate::defs::Refuse::refused();
        }
        self.bessel_j_body(n, p, rm, cc)
    }

    /// Body of [`Self::bessel_j`]: the same computation without the ceiling check, for the kernels at
    /// working widths up to `MAX_INTERNAL_WORKING_WIDTH`.
    pub(crate) fn bessel_j_body(
        &self,
        n: usize,
        p: usize,
        rm: RoundingMode,
        cc: &mut Consts,
    ) -> Self {
        self.map_at(p, |x| x.bessel_j_body(n, p, rm, cc))
    }

    /// Elementwise `J_ν(self)`.
    pub fn bessel_j_nu(&self, nu: &ExactNum, p: usize, rm: RoundingMode, cc: &mut Consts) -> Self {
        if !crate::defs::precision_in_range(p) {
            return crate::defs::Refuse::refused();
        }
        self.bessel_j_nu_body(nu, p, rm, cc)
    }

    /// Body of [`Self::bessel_j_nu`]: the same computation without the ceiling check, for the kernels at
    /// working widths up to `MAX_INTERNAL_WORKING_WIDTH`.
    pub(crate) fn bessel_j_nu_body(
        &self,
        nu: &ExactNum,
        p: usize,
        rm: RoundingMode,
        cc: &mut Consts,
    ) -> Self {
        self.map_at(p, |x| x.bessel_j_nu_body(nu, p, rm, cc))
    }

    /// Elementwise `Y_ν(self)`.
    pub fn bessel_y(&self, nu: &ExactNum, p: usize, rm: RoundingMode, cc: &mut Consts) -> Self {
        if !crate::defs::precision_in_range(p) {
            return crate::defs::Refuse::refused();
        }
        self.bessel_y_body(nu, p, rm, cc)
    }

    /// Body of [`Self::bessel_y`]: the same computation without the ceiling check, for the kernels at
    /// working widths up to `MAX_INTERNAL_WORKING_WIDTH`.
    pub(crate) fn bessel_y_body(
        &self,
        nu: &ExactNum,
        p: usize,
        rm: RoundingMode,
        cc: &mut Consts,
    ) -> Self {
        self.map_at(p, |x| x.bessel_y_body(nu, p, rm, cc))
    }

    /// Elementwise `I_ν(self)`.
    pub fn bessel_i(&self, nu: &ExactNum, p: usize, rm: RoundingMode, cc: &mut Consts) -> Self {
        if !crate::defs::precision_in_range(p) {
            return crate::defs::Refuse::refused();
        }
        self.bessel_i_body(nu, p, rm, cc)
    }

    /// Body of [`Self::bessel_i`]: the same computation without the ceiling check, for the kernels at
    /// working widths up to `MAX_INTERNAL_WORKING_WIDTH`.
    pub(crate) fn bessel_i_body(
        &self,
        nu: &ExactNum,
        p: usize,
        rm: RoundingMode,
        cc: &mut Consts,
    ) -> Self {
        self.map_at(p, |x| x.bessel_i_body(nu, p, rm, cc))
    }

    /// Elementwise `K_ν(self)`.
    pub fn bessel_k(&self, nu: &ExactNum, p: usize, rm: RoundingMode, cc: &mut Consts) -> Self {
        if !crate::defs::precision_in_range(p) {
            return crate::defs::Refuse::refused();
        }
        self.bessel_k_body(nu, p, rm, cc)
    }

    /// Body of [`Self::bessel_k`]: the same computation without the ceiling check, for the kernels at
    /// working widths up to `MAX_INTERNAL_WORKING_WIDTH`.
    pub(crate) fn bessel_k_body(
        &self,
        nu: &ExactNum,
        p: usize,
        rm: RoundingMode,
        cc: &mut Consts,
    ) -> Self {
        self.map_at(p, |x| x.bessel_k_body(nu, p, rm, cc))
    }

    /// Elementwise `F(self | m)`.
    pub fn elliptic_f(&self, m: &ExactNum, p: usize, rm: RoundingMode, cc: &mut Consts) -> Self {
        if !crate::defs::precision_in_range(p) {
            return crate::defs::Refuse::refused();
        }
        self.elliptic_f_body(m, p, rm, cc)
    }

    /// Body of [`Self::elliptic_f`]: the same computation without the ceiling check, for the kernels at
    /// working widths up to `MAX_INTERNAL_WORKING_WIDTH`.
    pub(crate) fn elliptic_f_body(
        &self,
        m: &ExactNum,
        p: usize,
        rm: RoundingMode,
        cc: &mut Consts,
    ) -> Self {
        self.map_at(p, |x| x.elliptic_f_body(m, p, rm, cc))
    }

    /// Elementwise `sn(self | m)`.
    pub fn jacobi_sn(&self, m: &ExactNum, p: usize, rm: RoundingMode, cc: &mut Consts) -> Self {
        if !crate::defs::precision_in_range(p) {
            return crate::defs::Refuse::refused();
        }
        self.jacobi_sn_body(m, p, rm, cc)
    }

    /// Body of [`Self::jacobi_sn`]: the same computation without the ceiling check, for the kernels at
    /// working widths up to `MAX_INTERNAL_WORKING_WIDTH`.
    pub(crate) fn jacobi_sn_body(
        &self,
        m: &ExactNum,
        p: usize,
        rm: RoundingMode,
        cc: &mut Consts,
    ) -> Self {
        self.map_at(p, |x| x.jacobi_sn_body(m, p, rm, cc))
    }

    /// Elementwise `cn(self | m)`.
    pub fn jacobi_cn(&self, m: &ExactNum, p: usize, rm: RoundingMode, cc: &mut Consts) -> Self {
        if !crate::defs::precision_in_range(p) {
            return crate::defs::Refuse::refused();
        }
        self.jacobi_cn_body(m, p, rm, cc)
    }

    /// Body of [`Self::jacobi_cn`]: the same computation without the ceiling check, for the kernels at
    /// working widths up to `MAX_INTERNAL_WORKING_WIDTH`.
    pub(crate) fn jacobi_cn_body(
        &self,
        m: &ExactNum,
        p: usize,
        rm: RoundingMode,
        cc: &mut Consts,
    ) -> Self {
        self.map_at(p, |x| x.jacobi_cn_body(m, p, rm, cc))
    }

    /// Elementwise `dn(self | m)`.
    pub fn jacobi_dn(&self, m: &ExactNum, p: usize, rm: RoundingMode, cc: &mut Consts) -> Self {
        if !crate::defs::precision_in_range(p) {
            return crate::defs::Refuse::refused();
        }
        self.jacobi_dn_body(m, p, rm, cc)
    }

    /// Body of [`Self::jacobi_dn`]: the same computation without the ceiling check, for the kernels at
    /// working widths up to `MAX_INTERNAL_WORKING_WIDTH`.
    pub(crate) fn jacobi_dn_body(
        &self,
        m: &ExactNum,
        p: usize,
        rm: RoundingMode,
        cc: &mut Consts,
    ) -> Self {
        self.map_at(p, |x| x.jacobi_dn_body(m, p, rm, cc))
    }

    /// Elementwise `am(self | m)`.
    pub fn jacobi_am(&self, m: &ExactNum, p: usize, rm: RoundingMode, cc: &mut Consts) -> Self {
        if !crate::defs::precision_in_range(p) {
            return crate::defs::Refuse::refused();
        }
        self.jacobi_am_body(m, p, rm, cc)
    }

    /// Body of [`Self::jacobi_am`]: the same computation without the ceiling check, for the kernels at
    /// working widths up to `MAX_INTERNAL_WORKING_WIDTH`.
    pub(crate) fn jacobi_am_body(
        &self,
        m: &ExactNum,
        p: usize,
        rm: RoundingMode,
        cc: &mut Consts,
    ) -> Self {
        self.map_at(p, |x| x.jacobi_am_body(m, p, rm, cc))
    }

    /// Elementwise `cd(self | m)`.
    pub fn jacobi_cd(&self, m: &ExactNum, p: usize, rm: RoundingMode, cc: &mut Consts) -> Self {
        if !crate::defs::precision_in_range(p) {
            return crate::defs::Refuse::refused();
        }
        self.jacobi_cd_body(m, p, rm, cc)
    }

    /// Body of [`Self::jacobi_cd`]: the same computation without the ceiling check, for the kernels at
    /// working widths up to `MAX_INTERNAL_WORKING_WIDTH`.
    pub(crate) fn jacobi_cd_body(
        &self,
        m: &ExactNum,
        p: usize,
        rm: RoundingMode,
        cc: &mut Consts,
    ) -> Self {
        self.map_at(p, |x| x.jacobi_cd_body(m, p, rm, cc))
    }

    /// Elementwise `ns(self | m)`.
    pub fn jacobi_ns(&self, m: &ExactNum, p: usize, rm: RoundingMode, cc: &mut Consts) -> Self {
        if !crate::defs::precision_in_range(p) {
            return crate::defs::Refuse::refused();
        }
        self.jacobi_ns_body(m, p, rm, cc)
    }

    /// Body of [`Self::jacobi_ns`]: the same computation without the ceiling check, for the kernels at
    /// working widths up to `MAX_INTERNAL_WORKING_WIDTH`.
    pub(crate) fn jacobi_ns_body(
        &self,
        m: &ExactNum,
        p: usize,
        rm: RoundingMode,
        cc: &mut Consts,
    ) -> Self {
        self.map_at(p, |x| x.jacobi_ns_body(m, p, rm, cc))
    }

    /// Elementwise `nc(self | m)`.
    pub fn jacobi_nc(&self, m: &ExactNum, p: usize, rm: RoundingMode, cc: &mut Consts) -> Self {
        if !crate::defs::precision_in_range(p) {
            return crate::defs::Refuse::refused();
        }
        self.jacobi_nc_body(m, p, rm, cc)
    }

    /// Body of [`Self::jacobi_nc`]: the same computation without the ceiling check, for the kernels at
    /// working widths up to `MAX_INTERNAL_WORKING_WIDTH`.
    pub(crate) fn jacobi_nc_body(
        &self,
        m: &ExactNum,
        p: usize,
        rm: RoundingMode,
        cc: &mut Consts,
    ) -> Self {
        self.map_at(p, |x| x.jacobi_nc_body(m, p, rm, cc))
    }

    /// Elementwise `nd(self | m)`.
    pub fn jacobi_nd(&self, m: &ExactNum, p: usize, rm: RoundingMode, cc: &mut Consts) -> Self {
        if !crate::defs::precision_in_range(p) {
            return crate::defs::Refuse::refused();
        }
        self.jacobi_nd_body(m, p, rm, cc)
    }

    /// Body of [`Self::jacobi_nd`]: the same computation without the ceiling check, for the kernels at
    /// working widths up to `MAX_INTERNAL_WORKING_WIDTH`.
    pub(crate) fn jacobi_nd_body(
        &self,
        m: &ExactNum,
        p: usize,
        rm: RoundingMode,
        cc: &mut Consts,
    ) -> Self {
        self.map_at(p, |x| x.jacobi_nd_body(m, p, rm, cc))
    }

    /// Elementwise `sc(self | m)`.
    pub fn jacobi_sc(&self, m: &ExactNum, p: usize, rm: RoundingMode, cc: &mut Consts) -> Self {
        if !crate::defs::precision_in_range(p) {
            return crate::defs::Refuse::refused();
        }
        self.jacobi_sc_body(m, p, rm, cc)
    }

    /// Body of [`Self::jacobi_sc`]: the same computation without the ceiling check, for the kernels at
    /// working widths up to `MAX_INTERNAL_WORKING_WIDTH`.
    pub(crate) fn jacobi_sc_body(
        &self,
        m: &ExactNum,
        p: usize,
        rm: RoundingMode,
        cc: &mut Consts,
    ) -> Self {
        self.map_at(p, |x| x.jacobi_sc_body(m, p, rm, cc))
    }

    /// Elementwise `sd(self | m)`.
    pub fn jacobi_sd(&self, m: &ExactNum, p: usize, rm: RoundingMode, cc: &mut Consts) -> Self {
        if !crate::defs::precision_in_range(p) {
            return crate::defs::Refuse::refused();
        }
        self.jacobi_sd_body(m, p, rm, cc)
    }

    /// Body of [`Self::jacobi_sd`]: the same computation without the ceiling check, for the kernels at
    /// working widths up to `MAX_INTERNAL_WORKING_WIDTH`.
    pub(crate) fn jacobi_sd_body(
        &self,
        m: &ExactNum,
        p: usize,
        rm: RoundingMode,
        cc: &mut Consts,
    ) -> Self {
        self.map_at(p, |x| x.jacobi_sd_body(m, p, rm, cc))
    }

    /// Elementwise `cs(self | m)`.
    pub fn jacobi_cs(&self, m: &ExactNum, p: usize, rm: RoundingMode, cc: &mut Consts) -> Self {
        if !crate::defs::precision_in_range(p) {
            return crate::defs::Refuse::refused();
        }
        self.jacobi_cs_body(m, p, rm, cc)
    }

    /// Body of [`Self::jacobi_cs`]: the same computation without the ceiling check, for the kernels at
    /// working widths up to `MAX_INTERNAL_WORKING_WIDTH`.
    pub(crate) fn jacobi_cs_body(
        &self,
        m: &ExactNum,
        p: usize,
        rm: RoundingMode,
        cc: &mut Consts,
    ) -> Self {
        self.map_at(p, |x| x.jacobi_cs_body(m, p, rm, cc))
    }

    /// Elementwise `ds(self | m)`.
    pub fn jacobi_ds(&self, m: &ExactNum, p: usize, rm: RoundingMode, cc: &mut Consts) -> Self {
        if !crate::defs::precision_in_range(p) {
            return crate::defs::Refuse::refused();
        }
        self.jacobi_ds_body(m, p, rm, cc)
    }

    /// Body of [`Self::jacobi_ds`]: the same computation without the ceiling check, for the kernels at
    /// working widths up to `MAX_INTERNAL_WORKING_WIDTH`.
    pub(crate) fn jacobi_ds_body(
        &self,
        m: &ExactNum,
        p: usize,
        rm: RoundingMode,
        cc: &mut Consts,
    ) -> Self {
        self.map_at(p, |x| x.jacobi_ds_body(m, p, rm, cc))
    }

    /// Elementwise `dc(self | m)`.
    pub fn jacobi_dc(&self, m: &ExactNum, p: usize, rm: RoundingMode, cc: &mut Consts) -> Self {
        if !crate::defs::precision_in_range(p) {
            return crate::defs::Refuse::refused();
        }
        self.jacobi_dc_body(m, p, rm, cc)
    }

    /// Body of [`Self::jacobi_dc`]: the same computation without the ceiling check, for the kernels at
    /// working widths up to `MAX_INTERNAL_WORKING_WIDTH`.
    pub(crate) fn jacobi_dc_body(
        &self,
        m: &ExactNum,
        p: usize,
        rm: RoundingMode,
        cc: &mut Consts,
    ) -> Self {
        self.map_at(p, |x| x.jacobi_dc_body(m, p, rm, cc))
    }

    /// Elementwise incomplete `E(self | m)`.
    pub fn elliptic_e(&self, m: &ExactNum, p: usize, rm: RoundingMode, cc: &mut Consts) -> Self {
        if !crate::defs::precision_in_range(p) {
            return crate::defs::Refuse::refused();
        }
        self.elliptic_e_body(m, p, rm, cc)
    }

    /// Body of [`Self::elliptic_e`]: the same computation without the ceiling check, for the kernels at
    /// working widths up to `MAX_INTERNAL_WORKING_WIDTH`.
    pub(crate) fn elliptic_e_body(
        &self,
        m: &ExactNum,
        p: usize,
        rm: RoundingMode,
        cc: &mut Consts,
    ) -> Self {
        self.map_at(p, |x| x.elliptic_e_body(m, p, rm, cc))
    }

    /// Elementwise complete `Π(n, m)` with `self = n`.
    pub fn elliptic_pi_complete(
        &self,
        m: &ExactNum,
        p: usize,
        rm: RoundingMode,
        cc: &mut Consts,
    ) -> Self {
        if !crate::defs::precision_in_range(p) {
            return crate::defs::Refuse::refused();
        }
        self.elliptic_pi_complete_body(m, p, rm, cc)
    }

    /// Body of [`Self::elliptic_pi_complete`]: the same computation without the ceiling check, for the kernels at
    /// working widths up to `MAX_INTERNAL_WORKING_WIDTH`.
    pub(crate) fn elliptic_pi_complete_body(
        &self,
        m: &ExactNum,
        p: usize,
        rm: RoundingMode,
        cc: &mut Consts,
    ) -> Self {
        self.map_at(p, |n| n.elliptic_pi_complete_body(m, p, rm, cc))
    }

    /// Elementwise `Π(self; x | m)`.
    pub fn elliptic_pi(
        &self,
        x: &ExactNum,
        m: &ExactNum,
        p: usize,
        rm: RoundingMode,
        cc: &mut Consts,
    ) -> Self {
        if !crate::defs::precision_in_range(p) {
            return crate::defs::Refuse::refused();
        }
        self.elliptic_pi_body(x, m, p, rm, cc)
    }

    /// Body of [`Self::elliptic_pi`]: the same computation without the ceiling check, for the kernels at
    /// working widths up to `MAX_INTERNAL_WORKING_WIDTH`.
    pub(crate) fn elliptic_pi_body(
        &self,
        x: &ExactNum,
        m: &ExactNum,
        p: usize,
        rm: RoundingMode,
        cc: &mut Consts,
    ) -> Self {
        self.map_at(p, |n| n.elliptic_pi_body(x, m, p, rm, cc))
    }

    /// Elementwise `{}_2F_1(self, b; c; z)`.
    pub fn hypergeom_2f1(
        &self,
        b: &ExactNum,
        c: &ExactNum,
        z: &ExactNum,
        p: usize,
        rm: RoundingMode,
        cc: &mut Consts,
    ) -> Self {
        if !crate::defs::precision_in_range(p) {
            return crate::defs::Refuse::refused();
        }
        self.hypergeom_2f1_body(b, c, z, p, rm, cc)
    }

    /// Body of [`Self::hypergeom_2f1`]: the same computation without the ceiling check, for the kernels at
    /// working widths up to `MAX_INTERNAL_WORKING_WIDTH`.
    pub(crate) fn hypergeom_2f1_body(
        &self,
        b: &ExactNum,
        c: &ExactNum,
        z: &ExactNum,
        p: usize,
        rm: RoundingMode,
        cc: &mut Consts,
    ) -> Self {
        self.map_at(p, |a| a.hypergeom_2f1_body(b, c, z, p, rm, cc))
    }

    /// Elementwise `I_x(self, b)`.
    pub fn betainc(
        &self,
        b: &ExactNum,
        x: &ExactNum,
        p: usize,
        rm: RoundingMode,
        cc: &mut Consts,
    ) -> Self {
        if !crate::defs::precision_in_range(p) {
            return crate::defs::Refuse::refused();
        }
        self.betainc_body(b, x, p, rm, cc)
    }

    /// Body of [`Self::betainc`]: the same computation without the ceiling check, for the kernels at
    /// working widths up to `MAX_INTERNAL_WORKING_WIDTH`.
    pub(crate) fn betainc_body(
        &self,
        b: &ExactNum,
        x: &ExactNum,
        p: usize,
        rm: RoundingMode,
        cc: &mut Consts,
    ) -> Self {
        self.map_at(p, |a| a.betainc_body(b, x, p, rm, cc))
    }

    /// LU with partial pivoting: `(L, U, P)` such that row `i` of `P·A` is
    /// original row `P[i]`, and `P·A = L·U` at `(p, rm)`.
    ///
    /// `L` is unit lower (`n×n`). `U` is upper (`n×m`). A zero pivot
    /// (singular) or a failed heap reserve (`MemoryAllocation`) returns `None`.
    pub fn lu_decomp(&self, p: usize, rm: RoundingMode) -> Option<(Self, Self, Vec<usize>)> {
        if !crate::defs::precision_in_range(p) {
            return crate::defs::Refuse::refused();
        }
        self.lu_decomp_body(p, rm)
    }

    /// Body of [`Self::lu_decomp`]: the same computation without the ceiling check, for the kernels at
    /// working widths up to `MAX_INTERNAL_WORKING_WIDTH`.
    pub(crate) fn lu_decomp_body(
        &self,
        p: usize,
        rm: RoundingMode,
    ) -> Option<(Self, Self, Vec<usize>)> {
        if p < crate::defs::MIN_PRECISION {
            return None;
        }
        let n = self.rows;
        let m = self.cols;
        if n == 0 || m == 0 {
            return None;
        }
        let kmax = n.min(m);
        let mut a = try_clone_vals(&self.vals)?;
        for v in &mut a {
            let _ = v.set_precision_body(p, rm);
        }
        let mut perm = try_alloc_vec(n, 0usize)?;
        for (i, slot) in perm.iter_mut().enumerate() {
            *slot = i;
        }
        let mut lvals = try_alloc_vec(n.checked_mul(n)?, ExactNum::from_u8_body(0, p))?;
        for i in 0..n {
            lvals[i * n + i] = ExactNum::from_u8_body(1, p);
        }
        let ix = |r: usize, c: usize| r * m + c;
        for k in 0..kmax {
            let mut piv = k;
            for r in (k + 1)..n {
                if matches!(a[ix(r, k)].abs_cmp(&a[ix(piv, k)]), Some(c) if c > 0) {
                    piv = r;
                }
            }
            if a[ix(piv, k)].is_zero() {
                return None;
            }
            if piv != k {
                for c in 0..m {
                    a.swap(ix(k, c), ix(piv, c));
                }
                for c in 0..k {
                    lvals.swap(k * n + c, piv * n + c);
                }
                perm.swap(k, piv);
            }
            let akk = a[ix(k, k)].clone();
            for i in (k + 1)..n {
                let old = core::mem::replace(&mut a[ix(i, k)], ExactNum::from_u8_body(0, p));
                let lik = old.div_body(&akk, p, rm);
                lvals[i * n + k] = lik.clone();
                for j in (k + 1)..m {
                    let t = ExactNum::mul_ref_body(&lik, &a[ix(k, j)], p, rm);
                    a[ix(i, j)] = t.neg().add_body(&a[ix(i, j)], p, rm);
                }
            }
        }
        Some((
            Self {
                p,
                vals: lvals,
                rows: n,
                cols: n,
            },
            Self {
                p,
                vals: a,
                rows: n,
                cols: m,
            },
            perm,
        ))
    }

    /// Row–column transpose.
    pub fn transpose(&self) -> Self {
        let mut vals = Vec::with_capacity(self.vals.len());
        for j in 0..self.cols {
            for i in 0..self.rows {
                vals.push(self.vals[i * self.cols + j].clone());
            }
        }
        Self {
            p: self.p,
            vals,
            rows: self.cols,
            cols: self.rows,
        }
    }

    /// Modified Gram–Schmidt QR at `(p, rm)`.
    ///
    /// Returns `(Q, R)` with `Q` `m×k` having orthonormal columns, `R` `k×n`
    /// upper triangular, `k = min(m, n)`. A rank-deficient column is a zero
    /// column of `Q` and a zero diagonal entry of `R` — not a panic.
    pub fn qr_decomp(&self, p: usize, rm: RoundingMode) -> Option<(Self, Self)> {
        if !crate::defs::precision_in_range(p) {
            return crate::defs::Refuse::refused();
        }
        self.qr_decomp_body(p, rm)
    }

    /// Body of [`Self::qr_decomp`]: the same computation without the ceiling check, for the kernels at
    /// working widths up to `MAX_INTERNAL_WORKING_WIDTH`.
    pub(crate) fn qr_decomp_body(&self, p: usize, rm: RoundingMode) -> Option<(Self, Self)> {
        let m = self.rows;
        let n = self.cols;
        if m == 0 || n == 0 {
            return None;
        }
        let k = m.min(n);
        let mut q = try_alloc_vec(m.checked_mul(k)?, ExactNum::from_u8_body(0, p))?;
        let mut r = try_alloc_vec(k.checked_mul(n)?, ExactNum::from_u8_body(0, p))?;
        let a = |row: usize, col: usize| -> ExactNum { self.vals[row * n + col].rounded_to(p, rm) };
        for j in 0..n {
            let mut v: Vec<ExactNum> = (0..m).map(|i| a(i, j)).collect();
            let jlim = j.min(k);
            for i in 0..jlim {
                let mut dot = ExactNum::from_u8_body(0, p);
                for t in 0..m {
                    let qi = q[t * k + i].clone();
                    dot = dot.add_body(&qi.mul_body(&v[t], p, rm), p, rm);
                }
                r[i * n + j] = dot.clone();
                for t in 0..m {
                    let qi = q[t * k + i].clone();
                    v[t] = ExactNum::mul_ref_body(&dot, &qi, p, rm)
                        .neg()
                        .add_body(&v[t], p, rm);
                }
            }
            if j < k {
                let mut nrm = ExactNum::from_u8_body(0, p);
                for vt in v.iter().take(m) {
                    nrm = nrm.add_body(&vt.sqr_body(p, rm), p, rm);
                }
                nrm = nrm.sqrt_body(p, rm);
                r[j * n + j] = nrm.clone();
                if !nrm.is_zero() {
                    for (t, vt) in v.into_iter().enumerate().take(m) {
                        q[t * k + j] = vt.div_body(&nrm, p, rm);
                    }
                }
            }
        }
        Some((
            Self {
                p,
                vals: q,
                rows: m,
                cols: k,
            },
            Self {
                p,
                vals: r,
                rows: k,
                cols: n,
            },
        ))
    }

    /// Golub–Reinsch SVD at `(p, rm)`.
    ///
    /// Returns `(U, Σ, V^T)` with `U` `m×k` (orthonormal columns), `Σ` `k×k`
    /// diagonal (non-negative, descending), `V^T` `k×n` (orthonormal rows),
    /// `k = min(m, n)`, so that `U · Σ · V^T = A` at working precision.
    /// Empty input, a NaN/Inf entry, a failed heap reserve, or failure to
    /// stalls when the off-diagonal size stops shrinking returns `None`.
    pub fn svd_decomp(&self, p: usize, rm: RoundingMode) -> Option<(Self, Self, Self)> {
        if !crate::defs::precision_in_range(p) {
            return crate::defs::Refuse::refused();
        }
        self.svd_decomp_body(p, rm)
    }

    /// Body of [`Self::svd_decomp`]: the same computation without the ceiling check, for the kernels at
    /// working widths up to `MAX_INTERNAL_WORKING_WIDTH`.
    pub(crate) fn svd_decomp_body(&self, p: usize, rm: RoundingMode) -> Option<(Self, Self, Self)> {
        let m = self.rows;
        let n = self.cols;
        if m == 0 || n == 0 {
            return None;
        }
        for v in &self.vals {
            if v.is_nan() || v.is_inf() {
                return None;
            }
        }
        if m < n {
            let (ut, s, vtt) = self.transpose().svd_decomp_body(p, rm)?;
            return Some((vtt.transpose(), s, ut.transpose()));
        }
        svd_decomp_tall(self, p, rm)
    }

    /// Symmetric QR eigendecomposition at `(p, rm)`.
    ///
    /// Returns `(Λ, V)` where `Λ` is a `1×n` row of eigenvalues (descending)
    /// and `V` is `n×n` with orthonormal columns, so `A V = V diag(Λ)` and
    /// `V diag(Λ) V^T = A` at working precision.
    /// Non-square, non-symmetric, empty, non-finite, or failure to converge
    /// stalls when the off-diagonal size stops shrinking returns `None`.
    pub fn eigen_decomp(&self, p: usize, rm: RoundingMode) -> Option<(Self, Self)> {
        if !crate::defs::precision_in_range(p) {
            return crate::defs::Refuse::refused();
        }
        self.eigen_decomp_body(p, rm)
    }

    /// Body of [`Self::eigen_decomp`]: the same computation without the ceiling check, for the kernels at
    /// working widths up to `MAX_INTERNAL_WORKING_WIDTH`.
    pub(crate) fn eigen_decomp_body(&self, p: usize, rm: RoundingMode) -> Option<(Self, Self)> {
        let n = self.rows;
        if n == 0 || n != self.cols {
            return None;
        }
        for v in &self.vals {
            if v.is_nan() || v.is_inf() {
                return None;
            }
        }
        for i in 0..n {
            for j in 0..i {
                let aij = svd_copy_prec(&self.vals[i * n + j], p, rm);
                let aji = svd_copy_prec(&self.vals[j * n + i], p, rm);
                if aij.compare(&aji) != Some(0) {
                    return None;
                }
            }
        }
        eigen_decomp_sym(self, p, rm)
    }

    /// Radix-2 Cooley–Tukey DFT at `(p, rm, cc)`.
    ///
    /// A `(1, n)` or `(n, 1)` array is real. A `(2, n)` array is complex
    /// (row 0 real, row 1 imaginary). `n` must be a power of two and at most
    /// [`FFT_MAX_POINTS`]. Returns a `(2, n)` spectrum (unnormalized).
    /// Empty, non-finite, or a bad shape returns `None`. The butterflies run at
    /// `p + 2·log2(n) + 16` bits (inputs widened to it, never narrowed, with `RoundingMode::None`)
    /// and each output is rounded once to `p` with `rm`. With `rm = RoundingMode::None`
    /// that final step is skipped, as everywhere in `ExactNum`, and outputs may keep
    /// working-precision guard bits.
    pub fn fft(&self, p: usize, rm: RoundingMode, cc: &mut Consts) -> Option<Self> {
        if !crate::defs::precision_in_range(p) {
            return crate::defs::Refuse::refused();
        }
        self.fft_body(p, rm, cc)
    }

    /// Body of [`Self::fft`]: the same computation without the ceiling check, for the kernels at
    /// working widths up to `MAX_INTERNAL_WORKING_WIDTH`.
    pub(crate) fn fft_body(&self, p: usize, rm: RoundingMode, cc: &mut Consts) -> Option<Self> {
        fft_dit(self, false, FFT_MAX_POINTS, p, rm, cc)
    }

    /// [`Self::fft`] with the length cap `max_points` given per call instead of
    /// [`FFT_MAX_POINTS`]. `n > max_points` returns `None` before anything is copied
    /// or allocated; `max_points = 0` rejects every input. A cap above the default
    /// is honoured, subject to [`check_alloc_bytes`] on the working buffers. Rounding is
    /// as in [`Self::fft`] (one final rounding to `p` with `rm`; none with
    /// `RoundingMode::None`).
    pub fn fft_with_max_points(
        &self,
        max_points: usize,
        p: usize,
        rm: RoundingMode,
        cc: &mut Consts,
    ) -> Option<Self> {
        if !crate::defs::precision_in_range(p) {
            return crate::defs::Refuse::refused();
        }
        self.fft_with_max_points_body(max_points, p, rm, cc)
    }

    /// Body of [`Self::fft_with_max_points`]: the same computation without the ceiling check, for the kernels at
    /// working widths up to `MAX_INTERNAL_WORKING_WIDTH`.
    pub(crate) fn fft_with_max_points_body(
        &self,
        max_points: usize,
        p: usize,
        rm: RoundingMode,
        cc: &mut Consts,
    ) -> Option<Self> {
        fft_dit(self, false, max_points, p, rm, cc)
    }

    /// Inverse radix-2 DFT at `(p, rm, cc)`. Same layout as [`Self::fft`].
    /// The result is divided by `n` (unitary inverse of the unnormalized DFT).
    pub fn ifft(&self, p: usize, rm: RoundingMode, cc: &mut Consts) -> Option<Self> {
        if !crate::defs::precision_in_range(p) {
            return crate::defs::Refuse::refused();
        }
        self.ifft_body(p, rm, cc)
    }

    /// Body of [`Self::ifft`]: the same computation without the ceiling check, for the kernels at
    /// working widths up to `MAX_INTERNAL_WORKING_WIDTH`.
    pub(crate) fn ifft_body(&self, p: usize, rm: RoundingMode, cc: &mut Consts) -> Option<Self> {
        fft_dit(self, true, FFT_MAX_POINTS, p, rm, cc)
    }

    /// [`Self::ifft`] with the length cap `max_points` given per call (same rules as
    /// [`Self::fft_with_max_points`]).
    pub fn ifft_with_max_points(
        &self,
        max_points: usize,
        p: usize,
        rm: RoundingMode,
        cc: &mut Consts,
    ) -> Option<Self> {
        if !crate::defs::precision_in_range(p) {
            return crate::defs::Refuse::refused();
        }
        self.ifft_with_max_points_body(max_points, p, rm, cc)
    }

    /// Body of [`Self::ifft_with_max_points`]: the same computation without the ceiling check, for the kernels at
    /// working widths up to `MAX_INTERNAL_WORKING_WIDTH`.
    pub(crate) fn ifft_with_max_points_body(
        &self,
        max_points: usize,
        p: usize,
        rm: RoundingMode,
        cc: &mut Consts,
    ) -> Option<Self> {
        fft_dit(self, true, max_points, p, rm, cc)
    }

    fn zip(&self, rhs: &Self, op: impl Fn(&ExactNum, &ExactNum) -> ExactNum) -> Option<Self> {
        if self.rows != rhs.rows || self.cols != rhs.cols {
            return None;
        }
        Some(Self {
            p: self.p,
            vals: self
                .vals
                .iter()
                .zip(rhs.vals.iter())
                .map(|(a, b)| op(a, b))
                .collect(),
            rows: self.rows,
            cols: self.cols,
        })
    }

    fn zip_own(self, rhs: &Self, op: impl Fn(ExactNum, &ExactNum) -> ExactNum) -> Option<Self> {
        if self.rows != rhs.rows || self.cols != rhs.cols {
            return None;
        }
        Some(Self {
            p: self.p,
            vals: self
                .vals
                .into_iter()
                .zip(rhs.vals.iter())
                .map(|(a, b)| op(a, b))
                .collect(),
            rows: self.rows,
            cols: self.cols,
        })
    }

    fn map_own(self, p: usize, op: impl FnMut(ExactNum) -> ExactNum) -> Self {
        Self {
            p,
            vals: self.vals.into_iter().map(op).collect(),
            rows: self.rows,
            cols: self.cols,
        }
    }

    fn map_at(&self, p: usize, op: impl FnMut(&ExactNum) -> ExactNum) -> Self {
        Self {
            p,
            vals: self.vals.iter().map(op).collect(),
            rows: self.rows,
            cols: self.cols,
        }
    }
}

fn try_alloc_vec<T: Clone>(n: usize, fill: T) -> Option<Vec<T>> {
    let mut v = Vec::new();
    v.try_reserve_exact(n).ok()?;
    v.resize(n, fill);
    Some(v)
}

fn try_clone_vals(src: &[ExactNum]) -> Option<Vec<ExactNum>> {
    let mut v = Vec::new();
    v.try_reserve_exact(src.len()).ok()?;
    v.extend(src.iter().cloned());
    Some(v)
}

fn svd_zero(p: usize) -> ExactNum {
    ExactNum::from_u8_body(0, p)
}

fn svd_one(p: usize) -> ExactNum {
    ExactNum::from_u8_body(1, p)
}

fn svd_copy_prec(x: &ExactNum, p: usize, rm: RoundingMode) -> ExactNum {
    x.rounded_to(p, rm)
}

fn svd_identity(n: usize, p: usize) -> Option<Vec<ExactNum>> {
    let mut v = try_alloc_vec(n.checked_mul(n)?, svd_zero(p))?;
    for i in 0..n {
        v[i * n + i] = svd_one(p);
    }
    Some(v)
}

fn svd_norm(xs: &[ExactNum], p: usize, rm: RoundingMode) -> ExactNum {
    let mut n = svd_zero(p);
    for x in xs {
        n = n.hypot_body(x, p, rm);
    }
    n
}

fn svd_householder(
    x: &[ExactNum],
    p: usize,
    rm: RoundingMode,
) -> Option<(Vec<ExactNum>, ExactNum)> {
    if x.is_empty() {
        return None;
    }
    let norm = svd_norm(x, p, rm);
    if norm.is_zero() {
        return None;
    }
    let mut v = x.to_vec();
    let signed = if v[0].is_negative() { norm.neg() } else { norm };
    v[0] = signed.add_body(&v[0], p, rm);
    let mut vtv = svd_zero(p);
    for vi in &v {
        vtv = vtv.add_body(&vi.sqr_body(p, rm), p, rm);
    }
    if vtv.is_zero() {
        return None;
    }
    let beta = ExactNum::from_u8_body(2, p).div_body(&vtv, p, rm);
    Some((v, beta))
}

fn svd_apply_house_left(
    a: &mut [ExactNum],
    cols: usize,
    [row0, col0]: [usize; 2],
    v: &[ExactNum],
    beta: &ExactNum,
    p: usize,
    rm: RoundingMode,
) {
    let vlen = v.len();
    for j in col0..cols {
        let mut s = svd_zero(p);
        for i in 0..vlen {
            s = s.add_body(
                &ExactNum::mul_ref_body(&v[i], &a[(row0 + i) * cols + j], p, rm),
                p,
                rm,
            );
        }
        s = s.mul_body(beta, p, rm);
        for (i, vi) in v.iter().enumerate().take(vlen) {
            let t = ExactNum::mul_ref_body(&s, vi, p, rm);
            let idx = (row0 + i) * cols + j;
            a[idx] = t.neg().add_body(&a[idx], p, rm);
        }
    }
}

fn svd_apply_house_right(
    a: &mut [ExactNum],
    [rows, cols]: [usize; 2],
    [row0, col0]: [usize; 2],
    v: &[ExactNum],
    beta: &ExactNum,
    p: usize,
    rm: RoundingMode,
) {
    let vlen = v.len();
    for i in row0..rows {
        let mut s = svd_zero(p);
        for t in 0..vlen {
            s = s.add_body(
                &ExactNum::mul_ref_body(&a[i * cols + col0 + t], &v[t], p, rm),
                p,
                rm,
            );
        }
        s = s.mul_body(beta, p, rm);
        for (t, vt) in v.iter().enumerate().take(vlen) {
            let tt = ExactNum::mul_ref_body(&s, vt, p, rm);
            let idx = i * cols + col0 + t;
            a[idx] = tt.neg().add_body(&a[idx], p, rm);
        }
    }
}

fn svd_rotg(
    a: &ExactNum,
    b: &ExactNum,
    p: usize,
    rm: RoundingMode,
) -> (ExactNum, ExactNum, ExactNum) {
    let r = a.hypot_body(b, p, rm);
    if r.is_zero() {
        return (svd_one(p), svd_zero(p), r);
    }
    (
        ExactNum::div_ref_body(a, &r, p, rm),
        ExactNum::div_ref_body(b, &r, p, rm),
        r,
    )
}

fn svd_apply_givens_cols(
    mat: &mut [ExactNum],
    [rows, cols]: [usize; 2],
    [j0, j1]: [usize; 2],
    [cs, sn]: [&ExactNum; 2],
    p: usize,
    rm: RoundingMode,
) {
    for i in 0..rows {
        let a = mat[i * cols + j0].clone();
        let b = mat[i * cols + j1].clone();
        mat[i * cols + j0] = ExactNum::mul_ref_body(cs, &a, p, rm).add_body(
            &ExactNum::mul_ref_body(sn, &b, p, rm),
            p,
            rm,
        );
        mat[i * cols + j1] = b
            .mul_body(cs, p, rm)
            .sub_body(&a.mul_body(sn, p, rm), p, rm);
    }
}

fn svd_negligible(e: &ExactNum, d0: &ExactNum, d1: &ExactNum, p: usize, rm: RoundingMode) -> bool {
    if e.is_zero() {
        return true;
    }
    if e.is_nan() || e.is_inf() {
        return false;
    }
    // |d0| + |d1|
    let scale = match (d0.is_negative(), d1.is_negative()) {
        (false, false) => ExactNum::add_ref_body(d0, d1, p, rm),
        (false, true) => ExactNum::sub_ref_body(d0, d1, p, rm),
        (true, false) => ExactNum::sub_ref_body(d1, d0, p, rm),
        (true, true) => d0.neg_via_mul().sub_body(d1, p, rm),
    };
    if scale.is_zero() {
        return e.is_zero();
    }
    match (e.exponent(), scale.exponent()) {
        (Some(ee), Some(se)) => ee < se - (p as Exponent - SVD_CONV_GUARD_BITS),
        _ => false,
    }
}

fn svd_wilkinson_shift(
    d_prev: &ExactNum,
    d_last: &ExactNum,
    e_prev: &ExactNum,
    e_last: &ExactNum,
    p: usize,
    rm: RoundingMode,
) -> ExactNum {
    let two = ExactNum::from_u8_body(2, p);
    let b = ExactNum::add_ref_body(d_prev, d_last, p, rm)
        .mul_body(&ExactNum::sub_ref_body(d_prev, d_last, p, rm), p, rm)
        .add_body(&e_prev.sqr_body(p, rm), p, rm)
        .div_body(&two, p, rm);
    let t = ExactNum::mul_ref_body(d_last, e_last, p, rm);
    let c = t.sqr_body(p, rm);
    if b.is_zero() && c.is_zero() {
        return svd_zero(p);
    }
    let disc = b.sqr_body(p, rm).add_body(&c, p, rm).sqrt_body(p, rm);
    let signed = if b.is_negative() { disc.neg() } else { disc };
    let denom = b.add_body(&signed, p, rm);
    if denom.is_zero() {
        return svd_zero(p);
    }
    c.div_body(&denom, p, rm)
}

fn svd_qr_sweep(
    d: &mut [ExactNum],
    e: &mut [ExactNum],
    u: &mut [ExactNum],
    v: &mut [ExactNum],
    [m, n]: [usize; 2],
    [p_blk, q_blk]: [usize; 2],
    (p, rm): (usize, RoundingMode),
) {
    let last = q_blk - 1;
    let e_prev = if last >= p_blk + 2 { e[last - 2].clone() } else { svd_zero(p) };
    let shift = svd_wilkinson_shift(&d[last - 1], &d[last], &e_prev, &e[last - 1], p, rm);
    let mut f = ExactNum::add_ref_body(&d[p_blk], &d[last], p, rm)
        .mul_body(&ExactNum::sub_ref_body(&d[p_blk], &d[last], p, rm), p, rm)
        .add_body(&shift, p, rm);
    let mut g = ExactNum::mul_ref_body(&d[p_blk], &e[p_blk], p, rm);
    for j in p_blk..last {
        let (cs, sn, r) = svd_rotg(&f, &g, p, rm);
        if j > p_blk {
            e[j - 1] = r;
        }
        let dj = d[j].clone();
        let ej = e[j].clone();
        let dj1 = d[j + 1].clone();
        f = ExactNum::mul_ref_body(&cs, &dj, p, rm).add_body(
            &ExactNum::mul_ref_body(&sn, &ej, p, rm),
            p,
            rm,
        );
        e[j] = ej
            .mul_body(&cs, p, rm)
            .sub_body(&dj.mul_body(&sn, p, rm), p, rm);
        g = ExactNum::mul_ref_body(&sn, &dj1, p, rm);
        d[j + 1] = dj1.mul_body(&cs, p, rm);
        svd_apply_givens_cols(v, [n, n], [j, j + 1], [&cs, &sn], p, rm);

        let (cs, sn, r) = svd_rotg(&f, &g, p, rm);
        d[j] = r;
        let ej = e[j].clone();
        let dj1 = d[j + 1].clone();
        f = ExactNum::mul_ref_body(&cs, &ej, p, rm).add_body(
            &ExactNum::mul_ref_body(&sn, &dj1, p, rm),
            p,
            rm,
        );
        d[j + 1] = dj1
            .mul_body(&cs, p, rm)
            .sub_body(&ej.mul_body(&sn, p, rm), p, rm);
        if j + 1 < last {
            g = ExactNum::mul_ref_body(&sn, &e[j + 1], p, rm);
            let old = core::mem::replace(&mut e[j + 1], svd_zero(p));
            e[j + 1] = old.mul_body(&cs, p, rm);
        }
        svd_apply_givens_cols(u, [m, m], [j, j + 1], [&cs, &sn], p, rm);
    }
    e[last - 1] = f;
}

fn svd_zero_last_super(
    d: &mut [ExactNum],
    e: &mut [ExactNum],
    v: &mut [ExactNum],
    n: usize,
    [p_blk, q_blk]: [usize; 2],
    p: usize,
    rm: RoundingMode,
) {
    let k = q_blk - 1;
    let mut f = e[k - 1].clone();
    e[k - 1] = svd_zero(p);
    for j in (p_blk..k).rev() {
        let (cs, sn, t) = svd_rotg(&d[j], &f, p, rm);
        d[j] = t;
        svd_apply_givens_cols(v, [n, n], [j, k], [&cs, &sn], p, rm);
        if j > p_blk {
            f = sn.neg().mul_body(&e[j - 1], p, rm);
            e[j - 1] = cs.mul_body(&e[j - 1], p, rm);
        }
    }
}

fn svd_zero_first_super(
    d: &mut [ExactNum],
    e: &mut [ExactNum],
    u: &mut [ExactNum],
    m: usize,
    [p_blk, q_blk]: [usize; 2],
    p: usize,
    rm: RoundingMode,
) {
    let mut f = e[p_blk].clone();
    e[p_blk] = svd_zero(p);
    for j in (p_blk + 1)..q_blk {
        let (cs, sn, t) = svd_rotg(&d[j], &f, p, rm);
        d[j] = t;
        svd_apply_givens_cols(u, [m, m], [p_blk, j], [&cs, &sn], p, rm);
        if j + 1 < q_blk {
            f = sn.neg().mul_body(&e[j], p, rm);
            e[j] = cs.mul_body(&e[j], p, rm);
        }
    }
}

fn svd_take_cols(vals: &[ExactNum], rows: usize, cols: usize, k: usize, p: usize) -> ExactNumArray {
    let mut out = Vec::with_capacity(rows * k);
    for i in 0..rows {
        for j in 0..k {
            out.push(vals[i * cols + j].clone());
        }
    }
    ExactNumArray {
        p,
        vals: out,
        rows,
        cols: k,
    }
}

fn svd_vt_from_v(v: &[ExactNum], n: usize, k: usize, p: usize) -> ExactNumArray {
    let mut out = Vec::with_capacity(k * n);
    for j in 0..k {
        for i in 0..n {
            out.push(v[i * n + j].clone());
        }
    }
    ExactNumArray {
        p,
        vals: out,
        rows: k,
        cols: n,
    }
}

fn svd_decomp_tall(
    a0: &ExactNumArray,
    p: usize,
    rm: RoundingMode,
) -> Option<(ExactNumArray, ExactNumArray, ExactNumArray)> {
    let m = a0.rows;
    let n = a0.cols;
    let mut a: Vec<ExactNum> = a0.vals.iter().map(|x| svd_copy_prec(x, p, rm)).collect();
    let mut u = svd_identity(m, p)?;
    let mut v = svd_identity(n, p)?;

    for k in 0..n {
        let x: Vec<ExactNum> = (k..m).map(|i| a[i * n + k].clone()).collect();
        if let Some((hv, beta)) = svd_householder(&x, p, rm) {
            svd_apply_house_left(&mut a, n, [k, k], &hv, &beta, p, rm);
            svd_apply_house_right(&mut u, [m, m], [0, k], &hv, &beta, p, rm);
        }
        if k + 1 < n {
            let x: Vec<ExactNum> = ((k + 1)..n).map(|j| a[k * n + j].clone()).collect();
            if let Some((hv, beta)) = svd_householder(&x, p, rm) {
                svd_apply_house_right(&mut a, [m, n], [k, k + 1], &hv, &beta, p, rm);
                svd_apply_house_right(&mut v, [n, n], [0, k + 1], &hv, &beta, p, rm);
            }
        }
    }

    let mut d: Vec<ExactNum> = (0..n).map(|i| a[i * n + i].clone()).collect();
    let mut e: Vec<ExactNum> = if n >= 2 {
        (0..n - 1).map(|i| a[i * n + i + 1].clone()).collect()
    } else {
        Vec::new()
    };

    let mut stagnant = 0u32;
    let mut prev_exp = Exponent::MAX;
    loop {
        if n == 1 {
            break;
        }
        for i in 0..n - 1 {
            if svd_negligible(&e[i], &d[i], &d[i + 1], p, rm) {
                e[i] = svd_zero(p);
            }
        }
        if e.iter().all(|x| x.is_zero()) {
            break;
        }
        let off = e
            .iter()
            .filter_map(|x| x.abs_ref().exponent())
            .max()
            .unwrap_or(Exponent::MIN);
        if off >= prev_exp {
            stagnant = stagnant.saturating_add(1);
            if stagnant > n.max(1) as u32 + 8 {
                return None;
            }
        } else {
            stagnant = 0;
        }
        prev_exp = prev_exp.min(off);
        let mut q = n;
        while q > 1 && e[q - 2].is_zero() {
            q -= 1;
        }
        let mut p_blk = q - 1;
        while p_blk > 0 && !e[p_blk - 1].is_zero() {
            p_blk -= 1;
        }
        if q - p_blk < 2 {
            break;
        }

        let mut did_split = false;
        for i in p_blk..q {
            let el = if i > p_blk { e[i - 1].clone() } else { svd_zero(p) };
            let er = if i + 1 < q { e[i].clone() } else { svd_zero(p) };
            if svd_negligible(&d[i], &el, &er, p, rm) {
                d[i] = svd_zero(p);
                if i == q - 1 && i > p_blk {
                    svd_zero_last_super(&mut d, &mut e, &mut v, n, [p_blk, q], p, rm);
                } else if i < q - 1 {
                    svd_zero_first_super(&mut d, &mut e, &mut u, m, [i, q], p, rm);
                }
                did_split = true;
                break;
            }
        }
        if did_split {
            continue;
        }
        for di in d.iter().chain(e.iter()) {
            if di.is_nan() || di.is_inf() {
                return None;
            }
        }
        svd_qr_sweep(&mut d, &mut e, &mut u, &mut v, [m, n], [p_blk, q], (p, rm));
    }

    for (i, di) in d.iter_mut().enumerate().take(n) {
        if di.is_negative() {
            di.inv_sign();
            for r in 0..m {
                let idx = r * m + i;
                u[idx].inv_sign();
            }
        }
    }
    for i in 0..n {
        let mut best = i;
        for j in (i + 1)..n {
            if matches!(d[j].compare(&d[best]), Some(c) if c > 0) {
                best = j;
            }
        }
        if best != i {
            d.swap(i, best);
            for r in 0..m {
                u.swap(r * m + i, r * m + best);
            }
            for r in 0..n {
                v.swap(r * n + i, r * n + best);
            }
        }
    }

    let k = n;
    let mut sigma = try_alloc_vec(k.checked_mul(k)?, svd_zero(p))?;
    for i in 0..k {
        sigma[i * k + i] = d[i].clone();
    }
    Some((
        svd_take_cols(&u, m, m, k, p),
        ExactNumArray {
            p,
            vals: sigma,
            rows: k,
            cols: k,
        },
        svd_vt_from_v(&v, n, k, p),
    ))
}

fn eigen_wilkinson(
    a: &ExactNum,
    b: &ExactNum,
    c: &ExactNum,
    p: usize,
    rm: RoundingMode,
) -> ExactNum {
    let half = svd_one(p).div_body(&ExactNum::from_u8_body(2, p), p, rm);
    let delta = ExactNum::sub_ref_body(a, c, p, rm).mul_body(&half, p, rm);
    if delta.is_zero() && b.is_zero() {
        return c.clone();
    }
    let h = delta.hypot_body(b, p, rm);
    let signed = if delta.is_negative() { h.neg() } else { h };
    let denom = delta.add_body(&signed, p, rm);
    if denom.is_zero() {
        return if b.is_negative() {
            ExactNum::add_ref_body(c, b, p, rm)
        } else {
            ExactNum::sub_ref_body(c, b, p, rm)
        };
    }
    b.sqr_body(p, rm)
        .div_body(&denom, p, rm)
        .neg()
        .add_body(c, p, rm)
}

fn eigen_qr_sweep(
    d: &mut [ExactNum],
    e: &mut [ExactNum],
    q: &mut [ExactNum],
    n: usize,
    [p_blk, q_blk]: [usize; 2],
    p: usize,
    rm: RoundingMode,
) {
    let last = q_blk - 1;
    let mu = eigen_wilkinson(&d[last - 1], &e[last - 1], &d[last], p, rm);
    let mut f = mu.neg().add_body(&d[p_blk], p, rm);
    let mut g = e[p_blk].clone();
    for k in p_blk..last {
        let (cs, sn, r) = svd_rotg(&f, &g, p, rm);
        if k > p_blk {
            e[k - 1] = r;
        }
        let d0 = d[k].clone();
        let ee = e[k].clone();
        let d1 = d[k + 1].clone();
        let c2 = cs.sqr_body(p, rm);
        let s2 = sn.sqr_body(p, rm);
        let cs2 = ExactNum::mul_ref_body(&cs, &sn, p, rm);
        let two_cse =
            ExactNum::from_u8_body(2, p).mul_body(&ExactNum::mul_ref_body(&cs2, &ee, p, rm), p, rm);
        d[k] = ExactNum::mul_ref_body(&c2, &d0, p, rm)
            .add_body(&two_cse, p, rm)
            .add_body(&ExactNum::mul_ref_body(&s2, &d1, p, rm), p, rm);
        d[k + 1] = ExactNum::mul_ref_body(&s2, &d0, p, rm)
            .sub_body(&two_cse, p, rm)
            .add_body(&ExactNum::mul_ref_body(&c2, &d1, p, rm), p, rm);
        e[k] = cs2.mul_body(&d1.sub_body(&d0, p, rm), p, rm).add_body(
            &c2.sub_body(&s2, p, rm).mul_body(&ee, p, rm),
            p,
            rm,
        );
        svd_apply_givens_cols(q, [n, n], [k, k + 1], [&cs, &sn], p, rm);
        if k + 1 < last {
            let ek1 = e[k + 1].clone();
            f = e[k].clone();
            g = sn.mul_body(&ek1, p, rm);
            e[k + 1] = cs.mul_body(&ek1, p, rm);
        }
    }
}

fn eigen_decomp_sym(
    a0: &ExactNumArray,
    p: usize,
    rm: RoundingMode,
) -> Option<(ExactNumArray, ExactNumArray)> {
    let n = a0.rows;
    let mut a: Vec<ExactNum> = a0.vals.iter().map(|x| svd_copy_prec(x, p, rm)).collect();
    let mut q = svd_identity(n, p)?;
    for k in 0..n.saturating_sub(2) {
        let x: Vec<ExactNum> = ((k + 1)..n).map(|i| a[i * n + k].clone()).collect();
        if let Some((hv, beta)) = svd_householder(&x, p, rm) {
            svd_apply_house_left(&mut a, n, [k + 1, k], &hv, &beta, p, rm);
            svd_apply_house_right(&mut a, [n, n], [0, k + 1], &hv, &beta, p, rm);
            svd_apply_house_right(&mut q, [n, n], [0, k + 1], &hv, &beta, p, rm);
        }
    }
    let mut d: Vec<ExactNum> = (0..n).map(|i| a[i * n + i].clone()).collect();
    let mut e: Vec<ExactNum> = if n >= 2 {
        (0..n - 1).map(|i| a[i * n + i + 1].clone()).collect()
    } else {
        Vec::new()
    };

    let mut stagnant = 0u32;
    let mut prev_exp = Exponent::MAX;
    loop {
        if n == 1 {
            break;
        }
        for i in 0..n - 1 {
            if svd_negligible(&e[i], &d[i], &d[i + 1], p, rm) {
                e[i] = svd_zero(p);
            }
        }
        if e.iter().all(|x| x.is_zero()) {
            break;
        }
        let off = e
            .iter()
            .filter_map(|x| x.abs_ref().exponent())
            .max()
            .unwrap_or(Exponent::MIN);
        if off >= prev_exp {
            stagnant = stagnant.saturating_add(1);
            if stagnant > n.max(1) as u32 + 8 {
                return None;
            }
        } else {
            stagnant = 0;
        }
        prev_exp = prev_exp.min(off);
        let mut q_blk = n;
        while q_blk > 1 && e[q_blk - 2].is_zero() {
            q_blk -= 1;
        }
        let mut p_blk = q_blk - 1;
        while p_blk > 0 && !e[p_blk - 1].is_zero() {
            p_blk -= 1;
        }
        if q_blk - p_blk < 2 {
            break;
        }
        for di in d.iter().chain(e.iter()) {
            if di.is_nan() || di.is_inf() {
                return None;
            }
        }
        eigen_qr_sweep(&mut d, &mut e, &mut q, n, [p_blk, q_blk], p, rm);
    }

    for i in 0..n {
        let mut best = i;
        for j in (i + 1)..n {
            if matches!(d[j].compare(&d[best]), Some(c) if c > 0) {
                best = j;
            }
        }
        if best != i {
            d.swap(i, best);
            for r in 0..n {
                q.swap(r * n + i, r * n + best);
            }
        }
    }
    Some((
        ExactNumArray {
            p,
            vals: d,
            rows: 1,
            cols: n,
        },
        ExactNumArray {
            p,
            vals: q,
            rows: n,
            cols: n,
        },
    ))
}

fn fft_from_len(n: usize, p: usize) -> ExactNum {
    ExactNum::from_word_body(n as crate::defs::Word, p)
}

fn fft_bitrev(mut i: usize, logn: u32) -> usize {
    let mut r = 0usize;
    for _ in 0..logn {
        r = (r << 1) | (i & 1);
        i >>= 1;
    }
    r
}

impl ExactNumArray {
    /// The row-major values, moved out (no copy).
    pub(crate) fn into_vals(self) -> Vec<ExactNum> {
        self.vals
    }
}

/// Refuse a buffer of `count` `ExactNum` values whose byte size overflows `usize` or exceeds
/// `isize::MAX` (the most any allocation may hold). Called before the FFT / DSP working
/// buffers are reserved, so an oversized request (for example a huge per-call `max_points`)
/// returns `None` instead of panicking in the allocator; the reservation itself then uses
/// `try_reserve_exact`, so an allocator refusal is also a `None`.
pub fn check_alloc_bytes(count: usize) -> Option<()> {
    let bytes = count.checked_mul(core::mem::size_of::<ExactNum>())?;
    if bytes > isize::MAX.unsigned_abs() {
        return None;
    }
    Some(())
}

/// An empty vector with room for `n` values, after [`check_alloc_bytes`].
pub(crate) fn try_vec(n: usize) -> Option<Vec<ExactNum>> {
    check_alloc_bytes(n)?;
    let mut v = Vec::new();
    v.try_reserve_exact(n).ok()?;
    Some(v)
}

/// `n` zeros at precision `p`, after [`check_alloc_bytes`].
pub(crate) fn try_zeros(n: usize, p: usize) -> Option<Vec<ExactNum>> {
    let mut v = try_vec(n)?;
    for _ in 0..n {
        v.push(svd_zero(p));
    }
    Some(v)
}

/// Length of an FFT input after the shape and cap checks, without copying anything.
fn fft_len(a: &ExactNumArray, max_points: usize) -> Option<usize> {
    let (rows, cols) = a.shape();
    let n = if rows == 2 && cols > 0 {
        cols
    } else if (rows == 1 && cols > 0) || (cols == 1 && rows > 0) {
        a.vals.len()
    } else {
        return None;
    };
    if !n.is_power_of_two() || n > max_points {
        return None;
    }
    Some(n)
}

/// Working precision of an `n`-point FFT returned at `p` bits: `log2(n)` butterfly stages and
/// the twiddle recurrence (up to `n/2` chained products per stage) each cost at most about
/// `log2(n)` bits, so `2·log2(n) + 16` guard bits keep the result good to `p`.
fn fft_work_p(p: usize, n: usize) -> Option<usize> {
    let logn = usize::try_from(n.trailing_zeros()).ok()?;
    p.checked_add(logn.checked_mul(2)?.checked_add(16)?)
}

/// Precision an FFT input is copied at: `p`, or the input's own width if wider, so the
/// copy never rounds (only the final rounding to the caller's `p` uses `rm`).
fn widen_to(x: &ExactNum, p: usize) -> usize {
    x.mantissa_max_bit_len().map_or(p, |b| b.max(p))
}

fn fft_split(
    a: &ExactNumArray,
    n: usize,
    p: usize,
    rm: RoundingMode,
) -> Option<(Vec<ExactNum>, Vec<ExactNum>)> {
    check_alloc_bytes(n.checked_mul(2)?)?;
    let mut re = try_vec(n)?;
    if a.rows == 2 {
        let mut im = try_vec(n)?;
        for j in 0..n {
            let r = svd_copy_prec(&a.vals[j], widen_to(&a.vals[j], p), rm);
            let i = svd_copy_prec(&a.vals[n + j], widen_to(&a.vals[n + j], p), rm);
            if r.is_nan() || r.is_inf() || i.is_nan() || i.is_inf() {
                return None;
            }
            re.push(r);
            im.push(i);
        }
        Some((re, im))
    } else {
        for v in &a.vals {
            let r = svd_copy_prec(v, widen_to(v, p), rm);
            if r.is_nan() || r.is_inf() {
                return None;
            }
            re.push(r);
        }
        Some((re, try_zeros(n, p)?))
    }
}

/// In-place radix-2 DFT of `(re, im)` at working precision `p` (the caller has already
/// added guard bits). `inverse` conjugates the twiddles and divides by `n`.
fn fft_core(
    mut re: Vec<ExactNum>,
    mut im: Vec<ExactNum>,
    inverse: bool,
    p: usize,
    rm: RoundingMode,
    cc: &mut Consts,
) -> Option<(Vec<ExactNum>, Vec<ExactNum>)> {
    let n = re.len();
    if n == 0 || !n.is_power_of_two() || im.len() != n {
        return None;
    }
    let logn = n.trailing_zeros();
    for i in 0..n {
        let j = fft_bitrev(i, logn);
        if j > i {
            re.swap(i, j);
            im.swap(i, j);
        }
    }
    let two_pi = ExactNum::from_u8_body(2, p).mul_body(&cc.pi_body(p, rm), p, rm);
    let mut m = 2usize;
    while m <= n {
        let ang = ExactNum::div_ref_body(&two_pi, &fft_from_len(m, p), p, rm);
        let (sn, cs) = ang.sin_cos_body(p, rm, cc);
        let wm_re = cs;
        let wm_im = if inverse { sn } else { sn.neg() };
        let half = m / 2;
        let mut k = 0usize;
        while k < n {
            let mut w_re = svd_one(p);
            let mut w_im = svd_zero(p);
            for j in 0..half {
                let t = k + j + half;
                let u = k + j;
                let rt = core::mem::replace(&mut re[t], svd_zero(p));
                let it = core::mem::replace(&mut im[t], svd_zero(p));
                let tr = ExactNum::mul_ref_body(&w_re, &rt, p, rm).sub_body(
                    &ExactNum::mul_ref_body(&w_im, &it, p, rm),
                    p,
                    rm,
                );
                let ti = it
                    .mul_body(&w_re, p, rm)
                    .add_body(&rt.mul_body(&w_im, p, rm), p, rm);
                let ur = core::mem::replace(&mut re[u], svd_zero(p));
                let ui = core::mem::replace(&mut im[u], svd_zero(p));
                re[t] = ExactNum::sub_ref_body(&ur, &tr, p, rm);
                im[t] = ExactNum::sub_ref_body(&ui, &ti, p, rm);
                re[u] = ur.add_body(&tr, p, rm);
                im[u] = ui.add_body(&ti, p, rm);
                let nr = ExactNum::mul_ref_body(&w_re, &wm_re, p, rm).sub_body(
                    &ExactNum::mul_ref_body(&w_im, &wm_im, p, rm),
                    p,
                    rm,
                );
                let ni =
                    w_re.mul_body(&wm_im, p, rm)
                        .add_body(&w_im.mul_body(&wm_re, p, rm), p, rm);
                w_re = nr;
                w_im = ni;
            }
            k += m;
        }
        m *= 2;
    }
    if inverse {
        let inv_n = svd_one(p).div_body(&fft_from_len(n, p), p, rm);
        for i in 0..n {
            re[i] = core::mem::replace(&mut re[i], svd_zero(p)).mul_body(&inv_n, p, rm);
            im[i] = core::mem::replace(&mut im[i], svd_zero(p)).mul_body(&inv_n, p, rm);
        }
    }
    Some((re, im))
}

/// Round every value to `p` with `rm`, in place.
fn round_all(v: &mut [ExactNum], p: usize, rm: RoundingMode) {
    for x in v.iter_mut() {
        let _ = x.set_precision_body(p, rm);
    }
}

/// Complex DFT of owned `(re, im)` vectors (length a power of two, not capped here: the
/// caller enforces its own length cap first) with the same guard bits as
/// [`ExactNumArray::fft`]; the result is rounded to `p` with `rm`. Used by the DSP
/// transforms, whose `2N`-point FFT is sized by the DSP cap rather than [`FFT_MAX_POINTS`].
pub(crate) fn fft_complex(
    mut re: Vec<ExactNum>,
    mut im: Vec<ExactNum>,
    inverse: bool,
    p: usize,
    rm: RoundingMode,
    cc: &mut Consts,
) -> Option<(Vec<ExactNum>, Vec<ExactNum>)> {
    if p == 0 {
        return None;
    }
    let wp = fft_work_p(p, re.len())?;
    round_all(&mut re, wp, RoundingMode::None);
    round_all(&mut im, wp, RoundingMode::None);
    let (mut re, mut im) = fft_core(re, im, inverse, wp, rm, cc)?;
    round_all(&mut re, p, rm);
    round_all(&mut im, p, rm);
    Some((re, im))
}

fn fft_dit(
    a: &ExactNumArray,
    inverse: bool,
    max_points: usize,
    p: usize,
    rm: RoundingMode,
    cc: &mut Consts,
) -> Option<ExactNumArray> {
    if p == 0 {
        return None;
    }
    let n = fft_len(a, max_points)?;
    let wp = fft_work_p(p, n)?;
    // Inputs widen to `wp` (or keep a wider width) with `RoundingMode::None`, never
    // narrowing, so the only rounding with `rm` is the final one to `p`: no double
    // rounding at n = 1, where no butterfly runs.
    let (re, im) = fft_split(a, n, wp, RoundingMode::None)?;
    let (mut re, mut im) = fft_core(re, im, inverse, wp, rm, cc)?;
    round_all(&mut re, p, rm);
    round_all(&mut im, p, rm);
    let mut vals = try_vec(n.checked_mul(2)?)?;
    vals.extend(re);
    vals.extend(im);
    Some(ExactNumArray {
        p,
        vals,
        rows: 2,
        cols: n,
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The Ieee elementwise specials run at the format's fixed, in-range precision (64 / 128) and
    /// call the `ExactNum` bodies directly. A fixed in-range precision is never refused, so no red
    /// state exists for this site: the test pins the value against the scalar route.
    #[test]
    fn ieee_array_specials_equal_the_scalar_route() -> Result<(), crate::Error> {
        let mut cc = Consts::new()?;
        let x = Ieee64::from_i32(2);
        let arr = Ieee64Array::from_values(&[x]).sin(&mut cc);
        let want = Ieee64::from_exact(&x.to_exact(128).sin(128, RoundingMode::ToEven, &mut cc));
        assert_eq!(arr.get(0).map(|v| v.to_bits()), Some(want.to_bits()));
        Ok(())
    }

    /// The macro-generated elementwise functions are doors too: above the ceiling they give the
    /// documented refused array (1×1 NaN(InvalidArgument), p 0) at once, not one NaN per element.
    #[test]
    fn macro_elementwise_functions_refuse_above_the_ceiling() -> Result<(), crate::Error> {
        let mut cc = Consts::new()?;
        let x = ExactNumArray::from_values(64, &[ExactNum::from(1), ExactNum::from(2)]);
        let p = crate::defs::MAX_PRECISION + 1;
        let rm = RoundingMode::ToEven;
        for (name, r) in [
            ("sin", x.sin(p, rm, &mut cc)),
            ("exp", x.exp(p, rm, &mut cc)),
            ("rem_pi", x.rem_pi(p, rm, &mut cc)),
        ] {
            assert_eq!((r.shape(), r.precision()), ((1, 1), 0), "{name}");
            assert_eq!(
                r.get(0).and_then(|v| v.err()),
                Some(crate::Error::InvalidArgument),
                "{name}"
            );
        }
        Ok(())
    }

    #[test]
    fn bin64_array_add_dot() -> Result<(), crate::Error> {
        let one = Ieee64::from_i32(1);
        let two = Ieee64::from_i32(2);
        let a = Ieee64Array::from_values(&[one, two]);
        let b = Ieee64Array::from_values(&[two, one]);
        let s = Ieee64Array::from_values(&[one, two])
            .add(&b)
            .ok_or(crate::Error::InvalidArgument)?;
        assert_eq!(
            s.get(0).ok_or(crate::Error::InvalidArgument)?.to_bits(),
            Ieee64::from_i32(3).to_bits()
        );
        assert_eq!(
            s.get(1).ok_or(crate::Error::InvalidArgument)?.to_bits(),
            Ieee64::from_i32(3).to_bits()
        );
        let d = a.dot(&b).ok_or(crate::Error::InvalidArgument)?;
        assert_eq!(d.to_bits(), Ieee64::from_i32(4).to_bits());
        assert_eq!(a.sum().to_bits(), Ieee64::from_i32(3).to_bits());
        let scaled = a.mul_scalar(two);
        assert_eq!(
            scaled
                .get(0)
                .ok_or(crate::Error::InvalidArgument)?
                .to_bits(),
            two.to_bits()
        );
        Ok(())
    }

    #[test]
    fn bin32_array_sqrt() -> Result<(), crate::Error> {
        let four = Ieee32::from_i32(4);
        let a = Ieee32Array::filled(3, four);
        let r = a.sqrt();
        assert_eq!(
            r.get(0).ok_or(crate::Error::InvalidArgument)?.to_bits(),
            Ieee32::from_i32(2).to_bits()
        );
        assert_eq!(r.len(), 3);
        Ok(())
    }

    #[test]
    fn bin64_array_exp_sin() -> Result<(), crate::Error> {
        let mut cc = Consts::new()?;
        let z = Ieee64Array::from_values(&[Ieee64::ZERO]);
        let e = z.exp(&mut cc);
        assert_eq!(
            e.get(0).ok_or(crate::Error::InvalidArgument)?.to_bits(),
            Ieee64::from_i32(1).to_bits()
        );
        let s = z.sin(&mut cc);
        assert!(s.get(0).ok_or(crate::Error::InvalidArgument)?.is_zero());
        Ok(())
    }

    #[test]
    fn exact_array_add() -> Result<(), crate::Error> {
        let p = 64;
        let mk_a =
            || ExactNumArray::from_values(p, &[ExactNum::from_u8(1, p), ExactNum::from_u8(2, p)]);
        let a = mk_a();
        let b = ExactNumArray::from_values(p, &[ExactNum::from_u8(2, p), ExactNum::from_u8(1, p)]);
        let s = (mk_a() + &b).ok_or(crate::Error::InvalidArgument)?;
        assert_eq!(
            s.get(0)
                .ok_or(crate::Error::InvalidArgument)?
                .compare(&ExactNum::from_u8(3, p)),
            Some(0)
        );
        let d = a.dot(&b).ok_or(crate::Error::InvalidArgument)?;
        assert_eq!(d.compare(&ExactNum::from_u8(4, p)), Some(0));
        Ok(())
    }

    #[test]
    fn bin64_matmul_2x2() -> Result<(), crate::Error> {
        let a = Ieee64Array::from_shape(
            2,
            2,
            &[
                Ieee64::from_i32(1),
                Ieee64::from_i32(2),
                Ieee64::from_i32(3),
                Ieee64::from_i32(4),
            ],
        )
        .ok_or(crate::Error::InvalidArgument)?;
        let b = Ieee64Array::from_shape(
            2,
            2,
            &[
                Ieee64::from_i32(5),
                Ieee64::from_i32(6),
                Ieee64::from_i32(7),
                Ieee64::from_i32(8),
            ],
        )
        .ok_or(crate::Error::InvalidArgument)?;
        let c = a.matmul(&b).ok_or(crate::Error::InvalidArgument)?;
        assert_eq!(c.shape(), (2, 2));
        assert_eq!(
            c.get2(0, 0).ok_or(crate::Error::InvalidArgument)?.to_bits(),
            Ieee64::from_i32(19).to_bits()
        );
        assert_eq!(
            c.get2(0, 1).ok_or(crate::Error::InvalidArgument)?.to_bits(),
            Ieee64::from_i32(22).to_bits()
        );
        assert_eq!(
            c.get2(1, 0).ok_or(crate::Error::InvalidArgument)?.to_bits(),
            Ieee64::from_i32(43).to_bits()
        );
        assert_eq!(
            c.get2(1, 1).ok_or(crate::Error::InvalidArgument)?.to_bits(),
            Ieee64::from_i32(50).to_bits()
        );
        Ok(())
    }

    #[test]
    fn bin64_matmul_identity() -> Result<(), crate::Error> {
        let i2 = Ieee64Array::from_shape(
            2,
            2,
            &[Ieee64::from_i32(1), Ieee64::ZERO, Ieee64::ZERO, Ieee64::from_i32(1)],
        )
        .ok_or(crate::Error::InvalidArgument)?;
        let a = Ieee64Array::from_shape(
            2,
            2,
            &[
                Ieee64::from_i32(1),
                Ieee64::from_i32(2),
                Ieee64::from_i32(3),
                Ieee64::from_i32(4),
            ],
        )
        .ok_or(crate::Error::InvalidArgument)?;
        let c = i2.matmul(&a).ok_or(crate::Error::InvalidArgument)?;
        assert_eq!(
            c.get2(0, 0).ok_or(crate::Error::InvalidArgument)?.to_bits(),
            Ieee64::from_i32(1).to_bits()
        );
        assert_eq!(
            c.get2(0, 1).ok_or(crate::Error::InvalidArgument)?.to_bits(),
            Ieee64::from_i32(2).to_bits()
        );
        assert_eq!(
            c.get2(1, 0).ok_or(crate::Error::InvalidArgument)?.to_bits(),
            Ieee64::from_i32(3).to_bits()
        );
        assert_eq!(
            c.get2(1, 1).ok_or(crate::Error::InvalidArgument)?.to_bits(),
            Ieee64::from_i32(4).to_bits()
        );
        Ok(())
    }

    #[test]
    fn bin64_matmul_shape_mismatch() -> Result<(), crate::Error> {
        let a = Ieee64Array::from_shape(2, 2, &[Ieee64::from_i32(1); 4])
            .ok_or(crate::Error::InvalidArgument)?;
        let b = Ieee64Array::from_shape(3, 1, &[Ieee64::from_i32(1); 3])
            .ok_or(crate::Error::InvalidArgument)?;
        assert!(a.matmul(&b).is_none());
        assert!(Ieee64Array::from_shape(2, 2, &[Ieee64::from_i32(1)]).is_none());
        let row = Ieee64Array::from_values(&[Ieee64::from_i32(1); 4]);
        assert_eq!(row.shape(), (1, 4));
        let sq = row.reshape(2, 2).ok_or(crate::Error::InvalidArgument)?;
        assert_eq!(sq.shape(), (2, 2));
        assert!(row.add(&sq).is_none());
        Ok(())
    }

    #[test]
    fn exact_matmul_2x2() -> Result<(), crate::Error> {
        let p = 64;
        let n = |k: u8| ExactNum::from_u8(k, p);
        let a = ExactNumArray::from_shape(p, 2, 2, &[n(1), n(2), n(3), n(4)])
            .ok_or(crate::Error::InvalidArgument)?;
        let b = ExactNumArray::from_shape(p, 2, 2, &[n(5), n(6), n(7), n(8)])
            .ok_or(crate::Error::InvalidArgument)?;
        let c = a.matmul(&b).ok_or(crate::Error::InvalidArgument)?;
        assert_eq!(c.shape(), (2, 2));
        assert_eq!(
            c.get2(0, 0)
                .ok_or(crate::Error::InvalidArgument)?
                .compare(&n(19)),
            Some(0)
        );
        assert_eq!(
            c.get2(0, 1)
                .ok_or(crate::Error::InvalidArgument)?
                .compare(&n(22)),
            Some(0)
        );
        assert_eq!(
            c.get2(1, 0)
                .ok_or(crate::Error::InvalidArgument)?
                .compare(&n(43)),
            Some(0)
        );
        assert_eq!(
            c.get2(1, 1)
                .ok_or(crate::Error::InvalidArgument)?
                .compare(&n(50)),
            Some(0)
        );
        Ok(())
    }

    #[test]
    fn bin32_simd_add_mul_golds() -> Result<(), crate::Error> {
        let one = Ieee32::from_i32(1);
        let two = Ieee32::from_i32(2);
        let four = Ieee32::from_i32(4);
        let a = Ieee32Array::from_values(&[one, two, one, two, one]);
        let b = Ieee32Array::from_values(&[one, two, two, one, one]);
        let s = a.add(&b).ok_or(crate::Error::InvalidArgument)?;
        assert_eq!(
            s.get(0).ok_or(crate::Error::InvalidArgument)?.to_bits(),
            two.to_bits()
        );
        assert_eq!(
            s.get(1).ok_or(crate::Error::InvalidArgument)?.to_bits(),
            four.to_bits()
        );
        assert_eq!(
            s.get(4).ok_or(crate::Error::InvalidArgument)?.to_bits(),
            two.to_bits()
        );
        let half = Ieee32::from_bits(0x3F00_0000);
        let t = Ieee32Array::filled(4, two);
        let h = Ieee32Array::filled(4, half);
        let p = t.mul(&h).ok_or(crate::Error::InvalidArgument)?;
        assert_eq!(
            p.get(0).ok_or(crate::Error::InvalidArgument)?.to_bits(),
            one.to_bits()
        );
        assert_eq!(
            p.get(3).ok_or(crate::Error::InvalidArgument)?.to_bits(),
            one.to_bits()
        );
        Ok(())
    }

    #[test]
    fn ieee64_simd_1000_add_mul_div_sqrt() -> Result<(), crate::Error> {
        const N: usize = 1000;
        let p = 128;
        let rm = RoundingMode::ToEven;
        let vals: Vec<Ieee64> = (1..=N as i32).map(Ieee64::from_i32).collect();
        let ones: Vec<Ieee64> = (0..N).map(|_| Ieee64::from_i32(1)).collect();
        let twos: Vec<Ieee64> = (0..N).map(|_| Ieee64::from_i32(2)).collect();
        let a = Ieee64Array::from_values(&vals);
        let one = Ieee64Array::from_values(&ones);
        let two = Ieee64Array::from_values(&twos);
        let add = a.add(&one).ok_or(crate::Error::InvalidArgument)?;
        let mul = a.mul(&two).ok_or(crate::Error::InvalidArgument)?;
        let div = a.div(&a).ok_or(crate::Error::InvalidArgument)?;
        let squares = a.mul(&a).ok_or(crate::Error::InvalidArgument)?;
        let sq = squares.sqrt();
        let sub = a.sub(&one).ok_or(crate::Error::InvalidArgument)?;
        let fma = a.fma(&one, &one).ok_or(crate::Error::InvalidArgument)?;
        assert_eq!(add.len(), N);
        for i in 0..N {
            let ai = a.get(i).ok_or(crate::Error::InvalidArgument)?;
            let oi = one.get(i).ok_or(crate::Error::InvalidArgument)?;
            let ti = two.get(i).ok_or(crate::Error::InvalidArgument)?;
            assert_eq!(
                add.get(i).ok_or(crate::Error::InvalidArgument)?.to_bits(),
                ai.soft_add(oi).to_bits()
            );
            assert_eq!(
                mul.get(i).ok_or(crate::Error::InvalidArgument)?.to_bits(),
                ai.soft_mul(ti).to_bits()
            );
            assert_eq!(
                div.get(i).ok_or(crate::Error::InvalidArgument)?.to_bits(),
                ai.soft_div(ai).to_bits()
            );
            assert_eq!(
                sq.get(i).ok_or(crate::Error::InvalidArgument)?.to_bits(),
                ai.soft_mul(ai).sqrt().to_bits()
            );
            assert_eq!(
                sub.get(i).ok_or(crate::Error::InvalidArgument)?.to_bits(),
                ai.soft_sub(oi).to_bits()
            );
            assert_eq!(
                fma.get(i).ok_or(crate::Error::InvalidArgument)?.to_bits(),
                ai.mul_add(oi, oi).to_bits()
            );
            let xa = ai.to_exact(p);
            let x1 = oi.to_exact(p);
            let x2 = ti.to_exact(p);
            assert_eq!(
                add.get(i).ok_or(crate::Error::InvalidArgument)?.to_bits(),
                Ieee64::from_exact(&x1.add(&xa, p, rm)).to_bits()
            );
            assert_eq!(
                mul.get(i).ok_or(crate::Error::InvalidArgument)?.to_bits(),
                Ieee64::from_exact(&x2.mul(&xa, p, rm)).to_bits()
            );
            assert_eq!(
                div.get(i).ok_or(crate::Error::InvalidArgument)?.to_bits(),
                Ieee64::from_exact(&ExactNum::div_ref(&xa, &xa, p, rm)).to_bits()
            );
            let sqe = xa.sqr(p, rm).sqrt(p, rm);
            assert_eq!(
                sq.get(i).ok_or(crate::Error::InvalidArgument)?.to_bits(),
                Ieee64::from_exact(&sqe).to_bits()
            );
        }
        assert!(a
            .fma(&one, &Ieee64Array::from_values(&vals[..10]))
            .is_none());
        Ok(())
    }

    #[test]
    fn array_ufunc_identities() -> Result<(), crate::Error> {
        let mut cc = Consts::new()?;
        let z32 = Ieee32Array::from_values(&[Ieee32::ZERO]);
        assert!(z32
            .asin(&mut cc)
            .get(0)
            .ok_or(crate::Error::InvalidArgument)?
            .is_zero());
        assert!(z32
            .expm1(&mut cc)
            .get(0)
            .ok_or(crate::Error::InvalidArgument)?
            .is_zero());
        assert!(z32
            .log1p(&mut cc)
            .get(0)
            .ok_or(crate::Error::InvalidArgument)?
            .is_zero());
        assert_eq!(
            z32.bessel_j(0, &mut cc)
                .get(0)
                .ok_or(crate::Error::InvalidArgument)?
                .to_bits(),
            Ieee32::from_i32(1).to_bits()
        );
        let one64 = Ieee64Array::from_values(&[Ieee64::from_i32(1)]);
        assert!(one64
            .ln_gamma(&mut cc)
            .get(0)
            .ok_or(crate::Error::InvalidArgument)?
            .is_zero());
        let p = 64;
        let rm = RoundingMode::ToEven;
        let z = ExactNumArray::from_values(p, &[ExactNum::from_u8(0, p)]);
        assert!(z
            .sinh(p, rm, &mut cc)
            .get(0)
            .ok_or(crate::Error::InvalidArgument)?
            .is_zero());
        let one = ExactNumArray::from_values(p, &[ExactNum::from_u8(1, p)]);
        assert_eq!(
            one.ln_gamma(p, rm, &mut cc)
                .get(0)
                .ok_or(crate::Error::InvalidArgument)?
                .compare(&ExactNum::from_u8(0, p)),
            Some(0)
        );
        let x = ExactNumArray::from_values(p, &[ExactNum::from_u8(3, p)]);
        assert_eq!(
            x.legendre_p(0, p, rm)
                .get(0)
                .ok_or(crate::Error::InvalidArgument)?
                .compare(&ExactNum::from_u8(1, p)),
            Some(0)
        );
        assert_eq!(
            x.floor()
                .get(0)
                .ok_or(crate::Error::InvalidArgument)?
                .compare(&ExactNum::from_u8(3, p)),
            Some(0)
        );
        Ok(())
    }

    #[test]
    fn exact_array_sin_2x3_matches_scalar() -> Result<(), crate::Error> {
        let p = 128;
        let rm = RoundingMode::ToEven;
        let mut cc = Consts::new()?;
        let n = |k: u8| ExactNum::from_u8(k, p);
        let vals = [n(1), n(2), n(3), n(4), n(5), n(6)];
        let a = ExactNumArray::from_shape(p, 2, 3, &vals).ok_or(crate::Error::InvalidArgument)?;
        let s = a.sin(p, rm, &mut cc);
        assert_eq!(s.shape(), (2, 3));
        for i in 0..2 {
            for j in 0..3 {
                let want = vals[i * 3 + j].sin(p, rm, &mut cc);
                assert_eq!(
                    s.get2(i, j)
                        .ok_or(crate::Error::InvalidArgument)?
                        .compare(&want),
                    Some(0)
                );
            }
        }
        let row = ExactNumArray::from_values(p, &[n(1), n(2)]);
        assert!((a + &row).is_none());
        Ok(())
    }

    #[test]
    fn exact_array_bessel_j_nu_matches_scalar() -> Result<(), crate::Error> {
        let p = 128;
        let rm = RoundingMode::ToEven;
        let mut cc = Consts::new()?;
        let half = ExactNum::from_u8(1, p).div(&ExactNum::from_u8(2, p), p, rm);
        let xs = [ExactNum::from_u8(1, p), ExactNum::from_u8(2, p), ExactNum::from_u8(3, p)];
        let a = ExactNumArray::from_values(p, &xs);
        let out = a.bessel_j_nu(&half, p, rm, &mut cc);
        for (i, x) in xs.iter().enumerate() {
            let want = x.bessel_j_nu(&half, p, rm, &mut cc);
            assert_eq!(
                out.get(i)
                    .ok_or(crate::Error::InvalidArgument)?
                    .compare(&want),
                Some(0)
            );
        }
        let nan_in = ExactNumArray::from_values(p, &[ExactNum::nan(None)]);
        assert!(nan_in
            .sin(p, rm, &mut cc)
            .get(0)
            .ok_or(crate::Error::InvalidArgument)?
            .is_nan());
        Ok(())
    }

    #[test]
    fn exact_array_jacobi_sn_matches_scalar() -> Result<(), crate::Error> {
        let p = 128;
        let rm = RoundingMode::ToEven;
        let mut cc = Consts::new()?;
        let half = ExactNum::from_u8(1, p).div(&ExactNum::from_u8(2, p), p, rm);
        let xs = [ExactNum::from_u8(0, p), ExactNum::from_u8(1, p), ExactNum::from_u8(2, p)];
        let a = ExactNumArray::from_values(p, &xs);
        let out = a.jacobi_sn(&half, p, rm, &mut cc);
        let out_ns = a.jacobi_ns(&half, p, rm, &mut cc);
        for (i, x) in xs.iter().enumerate() {
            let want = x.jacobi_sn(&half, p, rm, &mut cc);
            assert_eq!(
                out.get(i)
                    .ok_or(crate::Error::InvalidArgument)?
                    .compare(&want),
                Some(0)
            );
            if !x.is_zero() {
                let want_ns = x.jacobi_ns(&half, p, rm, &mut cc);
                assert_eq!(
                    out_ns
                        .get(i)
                        .ok_or(crate::Error::InvalidArgument)?
                        .compare(&want_ns),
                    Some(0)
                );
            }
        }
        Ok(())
    }

    fn perm_rows(a: &ExactNumArray, perm: &[usize]) -> Option<ExactNumArray> {
        let (n, m) = a.shape();
        let mut vals = Vec::with_capacity(n * m);
        for &r in perm {
            for c in 0..m {
                vals.push(a.get2(r, c).unwrap().clone());
            }
        }
        ExactNumArray::from_shape(a.precision(), n, m, &vals)
    }

    #[test]
    fn exact_lu_2x2_and_singular() -> Result<(), crate::Error> {
        let p = 256;
        let rm = RoundingMode::ToEven;
        let n = |k: u8| ExactNum::from_u8(k, p);
        let a = ExactNumArray::from_shape(p, 2, 2, &[n(2), n(1), n(4), n(3)])
            .ok_or(crate::Error::InvalidArgument)?;
        let (l, u, perm) = a.lu_decomp(p, rm).ok_or(crate::Error::InvalidArgument)?;
        let pa = perm_rows(&a, &perm).ok_or(crate::Error::InvalidArgument)?;
        let lu = l.matmul(&u).ok_or(crate::Error::InvalidArgument)?;
        assert_eq!(lu.shape(), (2, 2));
        for i in 0..2 {
            for j in 0..2 {
                assert_eq!(
                    lu.get2(i, j)
                        .ok_or(crate::Error::InvalidArgument)?
                        .compare(pa.get2(i, j).ok_or(crate::Error::InvalidArgument)?),
                    Some(0),
                    "PA=LU at {i},{j}"
                );
            }
        }
        let sing = ExactNumArray::from_shape(p, 2, 2, &[n(1), n(2), n(2), n(4)])
            .ok_or(crate::Error::InvalidArgument)?;
        assert!(sing.lu_decomp(p, rm).is_none());
        Ok(())
    }

    fn near_num(a: &ExactNum, b: &ExactNum, p: usize) -> bool {
        let d = ExactNum::sub_ref(a, b, p, RoundingMode::None).abs();
        d.is_zero() || d.exponent().unwrap_or(0) < -((p as Exponent) - 40)
    }

    #[test]
    fn exact_qr_recon_orthog_rankdef() -> Result<(), crate::Error> {
        let p = 256;
        let rm = RoundingMode::ToEven;
        let n = |k: u8| ExactNum::from_u8(k, p);
        let a = ExactNumArray::from_shape(p, 2, 2, &[n(2), n(1), n(4), n(3)])
            .ok_or(crate::Error::InvalidArgument)?;
        let (q, r) = a.qr_decomp(p, rm).ok_or(crate::Error::InvalidArgument)?;
        let qr = q.matmul(&r).ok_or(crate::Error::InvalidArgument)?;
        for i in 0..2 {
            for j in 0..2 {
                assert!(
                    near_num(
                        qr.get2(i, j).ok_or(crate::Error::InvalidArgument)?,
                        a.get2(i, j).ok_or(crate::Error::InvalidArgument)?,
                        p
                    ),
                    "QR=A at {i},{j}"
                );
            }
        }
        let qtq = q
            .transpose()
            .matmul(&q)
            .ok_or(crate::Error::InvalidArgument)?;
        let one = n(1);
        let zero = n(0);
        assert!(near_num(
            qtq.get2(0, 0).ok_or(crate::Error::InvalidArgument)?,
            &one,
            p
        ));
        assert!(near_num(
            qtq.get2(1, 1).ok_or(crate::Error::InvalidArgument)?,
            &one,
            p
        ));
        assert!(near_num(
            qtq.get2(0, 1).ok_or(crate::Error::InvalidArgument)?,
            &zero,
            p
        ));
        assert!(near_num(
            qtq.get2(1, 0).ok_or(crate::Error::InvalidArgument)?,
            &zero,
            p
        ));

        let def = ExactNumArray::from_shape(p, 2, 2, &[n(1), n(2), n(2), n(4)])
            .ok_or(crate::Error::InvalidArgument)?;
        let (qd, rd) = def.qr_decomp(p, rm).ok_or(crate::Error::InvalidArgument)?;
        let _ = qd;
        assert!(
            rd.get2(1, 1)
                .ok_or(crate::Error::InvalidArgument)?
                .is_zero()
                || near_num(
                    rd.get2(1, 1).ok_or(crate::Error::InvalidArgument)?,
                    &zero,
                    p
                )
        );
        let recon = qd.matmul(&rd).ok_or(crate::Error::InvalidArgument)?;
        for i in 0..2 {
            for j in 0..2 {
                assert!(near_num(
                    recon.get2(i, j).ok_or(crate::Error::InvalidArgument)?,
                    def.get2(i, j).ok_or(crate::Error::InvalidArgument)?,
                    p
                ));
            }
        }
        Ok(())
    }

    #[test]
    fn exact_svd_diag_3_2() -> Result<(), crate::Error> {
        let p = 256;
        let rm = RoundingMode::ToEven;
        let n = |k: u8| ExactNum::from_u8(k, p);
        let a = ExactNumArray::from_shape(p, 2, 2, &[n(3), n(0), n(0), n(2)])
            .ok_or(crate::Error::InvalidArgument)?;
        let (u, s, vt) = a.svd_decomp(p, rm).ok_or(crate::Error::InvalidArgument)?;
        assert_eq!(
            s.get2(0, 0)
                .ok_or(crate::Error::InvalidArgument)?
                .compare(&n(3)),
            Some(0)
        );
        assert_eq!(
            s.get2(1, 1)
                .ok_or(crate::Error::InvalidArgument)?
                .compare(&n(2)),
            Some(0)
        );
        assert!(near_num(
            s.get2(0, 1).ok_or(crate::Error::InvalidArgument)?,
            &n(0),
            p
        ));
        assert!(near_num(
            s.get2(1, 0).ok_or(crate::Error::InvalidArgument)?,
            &n(0),
            p
        ));
        let us = u.matmul(&s).ok_or(crate::Error::InvalidArgument)?;
        let recon = us.matmul(&vt).ok_or(crate::Error::InvalidArgument)?;
        for i in 0..2 {
            for j in 0..2 {
                assert!(
                    near_num(
                        recon.get2(i, j).ok_or(crate::Error::InvalidArgument)?,
                        a.get2(i, j).ok_or(crate::Error::InvalidArgument)?,
                        p
                    ),
                    "UΣV^T=A at {i},{j}"
                );
            }
        }
        Ok(())
    }

    #[test]
    fn exact_svd_recon_orthog() -> Result<(), crate::Error> {
        let p = 256;
        let rm = RoundingMode::ToEven;
        let n = |k: u8| ExactNum::from_u8(k, p);
        let a = ExactNumArray::from_shape(p, 2, 2, &[n(2), n(1), n(4), n(3)])
            .ok_or(crate::Error::InvalidArgument)?;
        let (u, s, vt) = a.svd_decomp(p, rm).ok_or(crate::Error::InvalidArgument)?;
        let us = u.matmul(&s).ok_or(crate::Error::InvalidArgument)?;
        let recon = us.matmul(&vt).ok_or(crate::Error::InvalidArgument)?;
        for i in 0..2 {
            for j in 0..2 {
                assert!(
                    near_num(
                        recon.get2(i, j).ok_or(crate::Error::InvalidArgument)?,
                        a.get2(i, j).ok_or(crate::Error::InvalidArgument)?,
                        p
                    ),
                    "UΣV^T=A at {i},{j}"
                );
            }
        }
        let utu = u
            .transpose()
            .matmul(&u)
            .ok_or(crate::Error::InvalidArgument)?;
        let v = vt.transpose();
        let vtv = vt.matmul(&v).ok_or(crate::Error::InvalidArgument)?;
        let one = n(1);
        let zero = n(0);
        for (name, g) in [("U^T U", &utu), ("V^T V", &vtv)] {
            assert!(
                near_num(g.get2(0, 0).ok_or(crate::Error::InvalidArgument)?, &one, p),
                "{name}[0,0]"
            );
            assert!(
                near_num(g.get2(1, 1).ok_or(crate::Error::InvalidArgument)?, &one, p),
                "{name}[1,1]"
            );
            assert!(
                near_num(g.get2(0, 1).ok_or(crate::Error::InvalidArgument)?, &zero, p),
                "{name}[0,1]"
            );
            assert!(
                near_num(g.get2(1, 0).ok_or(crate::Error::InvalidArgument)?, &zero, p),
                "{name}[1,0]"
            );
        }
        assert!(ExactNumArray::from_shape(p, 0, 0, &[])
            .ok_or(crate::Error::InvalidArgument)?
            .svd_decomp(p, rm)
            .is_none());

        let wide = ExactNumArray::from_shape(p, 2, 3, &[n(1), n(0), n(0), n(0), n(2), n(0)])
            .ok_or(crate::Error::InvalidArgument)?;
        let (uw, sw, vtw) = wide
            .svd_decomp(p, rm)
            .ok_or(crate::Error::InvalidArgument)?;
        assert_eq!(
            sw.get2(0, 0)
                .ok_or(crate::Error::InvalidArgument)?
                .compare(&n(2)),
            Some(0)
        );
        assert_eq!(
            sw.get2(1, 1)
                .ok_or(crate::Error::InvalidArgument)?
                .compare(&n(1)),
            Some(0)
        );
        let usw = uw.matmul(&sw).ok_or(crate::Error::InvalidArgument)?;
        let recw = usw.matmul(&vtw).ok_or(crate::Error::InvalidArgument)?;
        for i in 0..2 {
            for j in 0..3 {
                assert!(near_num(
                    recw.get2(i, j).ok_or(crate::Error::InvalidArgument)?,
                    wide.get2(i, j).ok_or(crate::Error::InvalidArgument)?,
                    p
                ));
            }
        }
        Ok(())
    }

    fn eigen_diag(evals: &ExactNumArray, p: usize) -> Option<ExactNumArray> {
        let n = evals.cols;
        let mut vals = Vec::with_capacity(n * n);
        for i in 0..n {
            for j in 0..n {
                if i == j {
                    vals.push(evals.get(i).unwrap().clone());
                } else {
                    vals.push(ExactNum::from_u8(0, p));
                }
            }
        }
        ExactNumArray::from_shape(p, n, n, &vals)
    }

    #[test]
    fn exact_eigen_sym_2x2() -> Result<(), crate::Error> {
        let p = 256;
        let rm = RoundingMode::ToEven;
        let n = |k: u8| ExactNum::from_u8(k, p);
        let a = ExactNumArray::from_shape(p, 2, 2, &[n(2), n(1), n(1), n(2)])
            .ok_or(crate::Error::InvalidArgument)?;
        let (evals, v) = a.eigen_decomp(p, rm).ok_or(crate::Error::InvalidArgument)?;
        assert_eq!(evals.shape(), (1, 2));
        assert!(near_num(
            evals.get(0).ok_or(crate::Error::InvalidArgument)?,
            &n(3),
            p
        ));
        assert!(near_num(
            evals.get(1).ok_or(crate::Error::InvalidArgument)?,
            &n(1),
            p
        ));
        let vtv = v
            .transpose()
            .matmul(&v)
            .ok_or(crate::Error::InvalidArgument)?;
        let one = n(1);
        let zero = n(0);
        assert!(near_num(
            vtv.get2(0, 0).ok_or(crate::Error::InvalidArgument)?,
            &one,
            p
        ));
        assert!(near_num(
            vtv.get2(1, 1).ok_or(crate::Error::InvalidArgument)?,
            &one,
            p
        ));
        assert!(near_num(
            vtv.get2(0, 1).ok_or(crate::Error::InvalidArgument)?,
            &zero,
            p
        ));
        assert!(near_num(
            vtv.get2(1, 0).ok_or(crate::Error::InvalidArgument)?,
            &zero,
            p
        ));
        let av = a.matmul(&v).ok_or(crate::Error::InvalidArgument)?;
        let lam = eigen_diag(&evals, p).ok_or(crate::Error::InvalidArgument)?;
        let vl = v.matmul(&lam).ok_or(crate::Error::InvalidArgument)?;
        for i in 0..2 {
            for j in 0..2 {
                assert!(
                    near_num(
                        av.get2(i, j).ok_or(crate::Error::InvalidArgument)?,
                        vl.get2(i, j).ok_or(crate::Error::InvalidArgument)?,
                        p
                    ),
                    "Av=λv at {i},{j}"
                );
            }
        }
        let vlvt = vl
            .matmul(&v.transpose())
            .ok_or(crate::Error::InvalidArgument)?;
        for i in 0..2 {
            for j in 0..2 {
                assert!(near_num(
                    vlvt.get2(i, j).ok_or(crate::Error::InvalidArgument)?,
                    a.get2(i, j).ok_or(crate::Error::InvalidArgument)?,
                    p
                ));
            }
        }
        let nosym = ExactNumArray::from_shape(p, 2, 2, &[n(1), n(2), n(0), n(1)])
            .ok_or(crate::Error::InvalidArgument)?;
        assert!(nosym.eigen_decomp(p, rm).is_none());

        let a3 = ExactNumArray::from_shape(
            p,
            3,
            3,
            &[n(2), n(1), n(0), n(1), n(2), n(1), n(0), n(1), n(2)],
        )
        .ok_or(crate::Error::InvalidArgument)?;
        let (w3, v3) = a3
            .eigen_decomp(p, rm)
            .ok_or(crate::Error::InvalidArgument)?;
        let s2 = n(2).sqrt(p, rm);
        let want = [n(2).add(&s2, p, rm), n(2), n(2).sub(&s2, p, rm)];
        for (i, wi) in want.iter().enumerate() {
            assert!(
                near_num(w3.get(i).ok_or(crate::Error::InvalidArgument)?, wi, p),
                "λ[{i}]"
            );
        }
        let av3 = a3.matmul(&v3).ok_or(crate::Error::InvalidArgument)?;
        let vl3 = v3
            .matmul(&eigen_diag(&w3, p).ok_or(crate::Error::InvalidArgument)?)
            .ok_or(crate::Error::InvalidArgument)?;
        for i in 0..3 {
            for j in 0..3 {
                assert!(near_num(
                    av3.get2(i, j).ok_or(crate::Error::InvalidArgument)?,
                    vl3.get2(i, j).ok_or(crate::Error::InvalidArgument)?,
                    p
                ));
            }
        }
        Ok(())
    }

    #[test]
    fn exact_fft_impulse_cosine_parseval() -> Result<(), crate::Error> {
        let p = 256;
        let rm = RoundingMode::ToEven;
        let mut cc = Consts::new()?;
        let n = |k: u8| ExactNum::from_u8(k, p);
        let impulse = ExactNumArray::from_values(p, &[n(1), n(0), n(0), n(0)]);
        let spec = impulse
            .fft(p, rm, &mut cc)
            .ok_or(crate::Error::InvalidArgument)?;
        assert_eq!(spec.shape(), (2, 4));
        for j in 0..4 {
            assert!(
                near_num(
                    spec.get2(0, j).ok_or(crate::Error::InvalidArgument)?,
                    &n(1),
                    p
                ),
                "re[{j}]"
            );
            assert!(
                near_num(
                    spec.get2(1, j).ok_or(crate::Error::InvalidArgument)?,
                    &n(0),
                    p
                ),
                "im[{j}]"
            );
        }

        let n8 = ExactNum::from_u8(8, p);
        let two_pi = n(2).mul(&cc.pi(p, rm), p, rm);
        let mut cos_vals = Vec::with_capacity(8);
        for k in 0..8u8 {
            let kn = ExactNum::from_u8(k, p);
            let ang = kn.mul(&two_pi, p, rm).div(&n8, p, rm);
            cos_vals.push(ang.cos(p, rm, &mut cc));
        }
        let cosine = ExactNumArray::from_values(p, &cos_vals);
        let cspec = cosine
            .fft(p, rm, &mut cc)
            .ok_or(crate::Error::InvalidArgument)?;
        let four = n(4);
        let zero = n(0);
        for j in 0..8 {
            let re = cspec.get2(0, j).ok_or(crate::Error::InvalidArgument)?;
            let im = cspec.get2(1, j).ok_or(crate::Error::InvalidArgument)?;
            if j == 1 || j == 7 {
                assert!(near_num(re, &four, p), "cos bin {j} re");
            } else {
                assert!(near_num(re, &zero, p), "cos bin {j} re");
            }
            assert!(near_num(im, &zero, p), "cos bin {j} im");
        }

        let back = cspec
            .ifft(p, rm, &mut cc)
            .ok_or(crate::Error::InvalidArgument)?;
        for j in 0..8 {
            assert!(near_num(
                back.get2(0, j).ok_or(crate::Error::InvalidArgument)?,
                cosine.get(j).ok_or(crate::Error::InvalidArgument)?,
                p
            ));
            assert!(near_num(
                back.get2(1, j).ok_or(crate::Error::InvalidArgument)?,
                &zero,
                p
            ));
        }

        let mut e_t = ExactNum::from_u8(0, p);
        let mut e_f = ExactNum::from_u8(0, p);
        for j in 0..8 {
            let x = cosine.get(j).ok_or(crate::Error::InvalidArgument)?;
            e_t = e_t.add(&x.sqr(p, rm), p, rm);
            let xr = cspec.get2(0, j).ok_or(crate::Error::InvalidArgument)?;
            let xi = cspec.get2(1, j).ok_or(crate::Error::InvalidArgument)?;
            e_f = e_f.add(&xr.sqr(p, rm), p, rm).add(&xi.sqr(p, rm), p, rm);
        }
        let parseval = e_f.div(&n8, p, rm);
        assert!(near_num(&parseval, &e_t, p));
        assert!(ExactNumArray::from_values(p, &[n(1), n(2), n(3)])
            .fft(p, rm, &mut cc)
            .is_none());
        Ok(())
    }

    /// `|a − b| < 2^(mag − (p − 40))`: `p − 40` bits relative to a magnitude `2^mag`.
    fn near_mag(a: &ExactNum, b: &ExactNum, p: usize, mag: Exponent) -> bool {
        let d = ExactNum::sub_ref(a, b, p, RoundingMode::None).abs();
        d.is_zero() || d.exponent().unwrap_or(0) < mag - ((p as Exponent) - 40)
    }

    fn impulse(n: usize, p: usize) -> ExactNumArray {
        let mut v = alloc::vec::Vec::with_capacity(n);
        v.push(ExactNum::from_u8(1, p));
        for _ in 1..n {
            v.push(ExactNum::from_u8(0, p));
        }
        ExactNumArray::from_values(p, &v)
    }

    /// Slice 2 caps: the default is 65,536 (was 4,096); `*_with_max_points` takes the cap per
    /// call, tighter or looser; `n > cap` and `cap = 0` are `None`.
    #[test]
    fn fft_default_and_per_call_caps() -> Result<(), crate::Error> {
        let p = 64;
        let rm = RoundingMode::ToEven;
        let mut cc = Consts::new()?;
        assert_eq!(FFT_MAX_POINTS, 65_536);
        // Above the old 4,096 cap: the impulse spectrum is all ones (DFT of δ_0).
        let s = impulse(8192, p)
            .fft(p, rm, &mut cc)
            .ok_or(crate::Error::InvalidArgument)?;
        assert_eq!(s.shape(), (2, 8192));
        let one = ExactNum::from_u8(1, p);
        let zero = ExactNum::from_u8(0, p);
        for j in [0usize, 1, 4095, 4096, 8191] {
            assert!(near_num(
                s.get2(0, j).ok_or(crate::Error::InvalidArgument)?,
                &one,
                p
            ));
            assert!(near_num(
                s.get2(1, j).ok_or(crate::Error::InvalidArgument)?,
                &zero,
                p
            ));
        }
        // Default cap boundary: 2 * 65,536 is refused (65,537 is not a power of two either).
        assert!(impulse(131_072, p).fft(p, rm, &mut cc).is_none());
        assert!(impulse(131_072, p).ifft(p, rm, &mut cc).is_none());
        // Tighter per-call cap.
        assert!(impulse(128, p)
            .fft_with_max_points(64, p, rm, &mut cc)
            .is_none());
        assert!(impulse(128, p)
            .ifft_with_max_points(64, p, rm, &mut cc)
            .is_none());
        assert!(impulse(64, p)
            .fft_with_max_points(64, p, rm, &mut cc)
            .is_some());
        assert!(impulse(64, p)
            .ifft_with_max_points(64, p, rm, &mut cc)
            .is_some());
        assert!(impulse(1, p)
            .fft_with_max_points(0, p, rm, &mut cc)
            .is_none());
        // Looser per-call cap: 131,072 points accepted past the default.
        let big = impulse(131_072, p)
            .fft_with_max_points(131_072, p, rm, &mut cc)
            .ok_or(crate::Error::InvalidArgument)?;
        assert_eq!(big.shape(), (2, 131_072));
        assert!(near_num(
            big.get2(0, 99_999).ok_or(crate::Error::InvalidArgument)?,
            &one,
            p
        ));
        // usize::MAX cap: the cap no longer limits, the input shape still does.
        assert!(impulse(3, p)
            .fft_with_max_points(usize::MAX, p, rm, &mut cc)
            .is_none());
        assert!(impulse(4, p)
            .fft_with_max_points(usize::MAX, p, rm, &mut cc)
            .is_some());
        Ok(())
    }

    #[test]
    fn fft_check_alloc_bytes_refuses_huge() {
        assert!(check_alloc_bytes(usize::MAX).is_none());
        assert!(check_alloc_bytes(usize::MAX / 2).is_none());
        assert!(check_alloc_bytes(isize::MAX.unsigned_abs()).is_none());
        assert!(check_alloc_bytes(0).is_some());
        assert!(check_alloc_bytes(131_072 * 2).is_some());
    }

    /// Accuracy past the old cap at n = 8,192 (p = 128): a cosine at bin 5 transforms to n/2
    /// at bins 5 and n − 5 and zero elsewhere; ifft returns the input; Parseval holds.
    #[test]
    fn fft_accuracy_above_old_cap() -> Result<(), crate::Error> {
        let p = 128;
        let rm = RoundingMode::ToEven;
        let mut cc = Consts::new()?;
        let n = 8192usize;
        let nn = ExactNum::from_u32(8192, p);
        let two_pi_5 = ExactNum::from_u8(10, p).mul(&cc.pi(p, rm), p, rm);
        let mut xs = alloc::vec::Vec::with_capacity(n);
        for k in 0..8192u32 {
            let ang = ExactNum::from_u32(k, p)
                .mul(&two_pi_5, p, rm)
                .div(&nn, p, rm);
            xs.push(ang.cos(p, rm, &mut cc));
        }
        let x = ExactNumArray::from_values(p, &xs);
        let s = x.fft(p, rm, &mut cc).ok_or(crate::Error::InvalidArgument)?;
        let half_n = ExactNum::from_u32(4096, p);
        let zero = ExactNum::from_u8(0, p);
        for j in 0..n {
            let re = s.get2(0, j).ok_or(crate::Error::InvalidArgument)?;
            let im = s.get2(1, j).ok_or(crate::Error::InvalidArgument)?;
            let want = if j == 5 || j == n - 5 { &half_n } else { &zero };
            assert!(near_mag(re, want, p, 13), "re[{j}]");
            assert!(near_mag(im, &zero, p, 13), "im[{j}]");
        }
        let back = s
            .ifft(p, rm, &mut cc)
            .ok_or(crate::Error::InvalidArgument)?;
        let mut e_t = ExactNum::from_u8(0, p);
        let mut e_f = ExactNum::from_u8(0, p);
        for j in 0..n {
            let xj = x.get(j).ok_or(crate::Error::InvalidArgument)?;
            assert!(near_num(
                back.get2(0, j).ok_or(crate::Error::InvalidArgument)?,
                xj,
                p
            ));
            assert!(near_num(
                back.get2(1, j).ok_or(crate::Error::InvalidArgument)?,
                &zero,
                p
            ));
            e_t = e_t.add(&xj.sqr(p, rm), p, rm);
            let xr = s.get2(0, j).ok_or(crate::Error::InvalidArgument)?;
            let xi = s.get2(1, j).ok_or(crate::Error::InvalidArgument)?;
            e_f = e_f.add(&xr.sqr(p, rm), p, rm).add(&xi.sqr(p, rm), p, rm);
        }
        // Σ|x|² = n/2 = 4096; Σ|X|²/n must match.
        assert!(near_mag(&e_f.div(&nn, p, rm), &e_t, p, 13));
        assert!(near_mag(&e_t, &half_n, p, 13));
        Ok(())
    }

    /// The full default size, n = 65,536 at p = 64: impulse → ones, and ifft brings δ_0 back.
    #[test]
    fn fft_at_default_cap_65536() -> Result<(), crate::Error> {
        let p = 64;
        let rm = RoundingMode::ToEven;
        let mut cc = Consts::new()?;
        let s = impulse(65_536, p)
            .fft(p, rm, &mut cc)
            .ok_or(crate::Error::InvalidArgument)?;
        let one = ExactNum::from_u8(1, p);
        let zero = ExactNum::from_u8(0, p);
        for j in [0usize, 1, 32_767, 32_768, 65_535] {
            assert!(near_num(
                s.get2(0, j).ok_or(crate::Error::InvalidArgument)?,
                &one,
                p
            ));
            assert!(near_num(
                s.get2(1, j).ok_or(crate::Error::InvalidArgument)?,
                &zero,
                p
            ));
        }
        let back = s
            .ifft(p, rm, &mut cc)
            .ok_or(crate::Error::InvalidArgument)?;
        assert!(near_num(
            back.get2(0, 0).ok_or(crate::Error::InvalidArgument)?,
            &one,
            p
        ));
        for j in [1usize, 2, 32_768, 65_535] {
            assert!(near_num(
                back.get2(0, j).ok_or(crate::Error::InvalidArgument)?,
                &zero,
                p
            ));
        }
        Ok(())
    }

    /// n = 1 rounds once: 1 + 2^-64 + 2^-200 at p = 64 is above the tie between 1 and
    /// 1 + 2^-63, so ToEven gives 1 + 2^-63; a pre-round to the working width (rounded
    /// or truncated) would drop the 2^-200 sticky bit and land on the tie, giving 1.
    #[test]
    fn fft_n1_single_rounding() -> Result<(), crate::Error> {
        let rm = RoundingMode::ToEven;
        let mut cc = Consts::new()?;
        let q = 256;
        let x = ExactNum::from_u8(1, q)
            .add(
                &ExactNum::from_u8(1, q).ldexp(-64, q, RoundingMode::None),
                q,
                RoundingMode::None,
            )
            .add(
                &ExactNum::from_u8(1, q).ldexp(-200, q, RoundingMode::None),
                q,
                RoundingMode::None,
            );
        let a = ExactNumArray::from_values(q, &[x]);
        let s = a
            .fft(64, rm, &mut cc)
            .ok_or(crate::Error::InvalidArgument)?;
        let want = ExactNum::from_u8(1, 64).add(
            &ExactNum::from_u8(1, 64).ldexp(-63, 64, RoundingMode::None),
            64,
            RoundingMode::None,
        );
        let got = s.get2(0, 0).ok_or(crate::Error::InvalidArgument)?;
        assert_eq!(got.compare(&want), Some(0));
        Ok(())
    }
}
