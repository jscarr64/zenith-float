# zenith-float library inventory

This is a complete inventory of what the **`zenith-float` crate** exposes as a software math library. Arithmetic uses integer limbs only. Hardware IEEE binary interchange formats are not part of this crate; convert to those formats in the caller if needed.

Related docs: [getting started](GETTING_STARTED.md), [help](HELP.md), [error bounds](README.md), [`expr!` rounding](EXPR.md).

License: MIT OR Apache-2.0.

---

## 1. Crate layout

| Crate | Role |
| --- | --- |
| **`zenith-float`** | Public package. Re-exports the numeric kernel and the macros `expr!`, `cexpr!`, `exact!`, `fbig!`. |
| **`zenith-float-num`** | Numeric kernel. Applications should depend on `zenith-float`, not this crate. |
| **`zenith-float-macro`** | Procedural macros. Not a direct application dependency. |
| **`zenith-float-compare`** | Workspace comparison benches against other float crates. Not part of the public math API. |

`no_std` is supported when a memory allocator is available (`default-features = false` to drop `std`).

---

## 2. Cargo features (`zenith-float`)

| Feature | Default | What it enables |
| --- | --- | --- |
| `std` | yes | `Display` / radix format traits, `FromStr`, `std::error::Error` for `Error`, `SharedConsts`, serde when `serde` is on. |
| `random` | no | `random_uniform` / `random_gaussian` / `random_exponential` / `random_fill`; existing `random_normal(p, exp_from, exp_to)` mantissa draw; `seeded_random`, `reseed_random`. |
| `serde` | no | `Serialize` / `Deserialize` for `ExactNum` / `ExactComplex` / `ExactRational` / `ExactInt` / arrays / `Ball`. Decimal strings carry `@p=`. Implies `std`. |
| `mpfr-tests` | no | Optional MPFR / GMP comparison tests in the kernel crate (Linux x86_64, `rug`). Not a runtime math engine. |

---

## 3. Numeric model

A finite `ExactNum` is a **sign**, a **binary mantissa** stored as an array of words, and an **`Exponent` (`i64`, range ±(2^62 − 1))**. Precision is a bit count, always rounded **up to the word size**.

| Item | Value |
| --- | --- |
| `Word` | `u64` (2.0 is 64-bit only; 32-bit targets were dropped) |
| `WORD_BIT_SIZE` | 64 or 32 accordingly |
| `WORD_MAX` | `Word::MAX` |
| `WORD_BASE` | `WORD_MAX + 1` as a double-width integer |
| `WORD_SIGNIFICANT_BIT` | high bit of a word |
| `INLINE_WORDS` | `DEFAULT_P / WORD_BIT_SIZE`: 2; small mantissas stored inline |
| `EXPONENT_BIT_SIZE` | 32 |
| `EXPONENT_MAX` | `2^62 − 1` on every target (2.0.0) |
| `EXPONENT_MIN` | `−(2^62 − 1)` on every target (2.0.0) |
| Default operator precision | 128 bits (`ToEven`) for `+ − × ÷` on `ExactNum` (internal default; not a public constant) |
| `MAX_PREC_RETRY` | `256` — extra-precision budget for correct-rounding retries (`try_set_precision`, `ziv_round`, transcendentals) |

Special values: **`+Inf`**, **`-Inf`**, **`NaN`** (optional associated `Error`). Finite values may be **subnormal** at `EXPONENT_MIN`. Results may be marked **inexact** when bits were rounded or an argument was inexact.

Public sentinels: `NAN`, `INF_POS`, `INF_NEG`.

---

## 4. Rounding

`RoundingMode` (copy, eq, debug):

| Variant | Meaning |
| --- | --- |
| `None` | Skip the final round; extra bits may remain. |
| `Up` | Round half toward +∞ |
| `Down` | Round half toward −∞ |
| `ToZero` | Round half toward zero |
| `FromZero` | Round half away from zero |
| `ToEven` | Round half to even |
| `ToOdd` | Round half to odd |

Methods that take a mode other than `None` round to the requested precision. `expr!` raises working precision for cancellation; it does not itself guarantee correct rounding. See [EXPR.md](EXPR.md).

---

## 5. Errors

`Error`:

| Variant | Typical public mapping |
| --- | --- |
| `ExponentOverflow(Sign)` | `±Inf` |
| `DivisionByZero` | `NaN` |
| `InvalidArgument` | `NaN` |
| `PrecisionRetryExhausted` | `NaN` — Ziv/`MAX_PREC_RETRY` budget, not a domain error |
| `MemoryAllocation` | `NaN` |

`ExactNum::err()` returns the associated error on `NaN`. `Error` implements `Display`; with `std` it implements `std::error::Error`. `From<TryReserveError>` and `From<LayoutError>` → `MemoryAllocation`.

---

## 6. Sign and radix

**`Sign`:** `Pos`, `Neg`. Methods: `invert`, `is_positive`, `is_negative`, `to_int` (`i8`: +1 / −1). `Hash`, `Eq`, `Copy`.

**`Radix`:** bases **2 through 36**. Named constants `Bin` (2), `Oct` (8), `Dec` (10), `Hex` (16). Methods: `try_new(u8)`, `value`, `commensurable_shift` (power-of-two bases), `uses_underscore_exponent` (bases > 10 use `_e` so `e` can be a digit), `bits_per_digit`. `From<Radix> for u8`.

---

## 7. Public types and re-exports

From `zenith_float` / `zenith_float_num`:

- `ExactNum`, `ExactComplex`, `ExactRational`, `ExactInt`, `ExactNumPoly`
- `chebyshev_coeffs`, `chebyshev_eval`, `chebyshev_error_bound`, `clenshaw`
- `cubic_spline_eval`, `cubic_spline_derivative`, `lagrange_eval`, `linear_interp`, `nearest_interp`, `SplineBoundary`
- `gauss_legendre`, `tanh_sinh`, `gauss_laguerre`, `gauss_hermite`
- `tensor_gauss_legendre`, `simplex_triangle`, `simplex_tetrahedron`, `adaptive_simpson_2d`, `smolyak_gauss_legendre`, `CubatureResult`, `SimpsonOptions`
- `bisect`, `newton`, `brent`, `illinois`, `root_default_tol`
- `rk4`, `rk45_adaptive`, `euler`, `ode_min_step`
- `dct`, `idct`, `dst`, `idst`, `fft_real`, `ifft_real`
- `hann_window`, `hamming_window`, `blackman_window`, `kaiser_window`, `rectangular_window`
- `mod_pow`, `mod_inv`, `miller_rabin`, `pollard_rho`
- `sha256`, `sha512`, `hmac_sha256`, `constant_time_eq`
- `Ieee32`, `Ieee64`, `Ieee32Array`, `Ieee64Array`, `ExactNumArray`
- `Consts`, `ConstCache` (alias of `Consts`), `ConstCacheInfo`, `CachedFBig`, `SharedConsts` (`std` only)
- `Context` (module `zenith_float::ctx`), trait `Contextable`
- `Ball`, `ComplexBall`, `ziv_round`, `ziv_round_vec`
- `RadixFloat`
- `FromExt`
- `RoundingMode`, `Radix`, `Sign`, `Error`, `Exponent`, `Word`
- Word/exponent constants listed in §3
- `MAX_PREC_RETRY`, `INLINE_WORDS`
- `NAN`, `INF_POS`, `INF_NEG`
- `POLY_COMPANION_CLOSED_DEG`, `ORTHOPOLY_N_MAX`, `ROOT_MAX_ITER`, `ROOT_DEFAULT_TOL`, `DSP_MAX_POINTS`, `FFT_MAX_POINTS`, `IEEE_SIMD_LANE_WIDTH`, `POLLARD_RHO_ITER_MAX`, `BINARY_INLINE_LEN`, `BINARY_INLINE_MANT_BITS`, `BINARY_FORMAT_VERSION`, `BINARY_MAX_U32`, `BINARY_MAX_ELEMS`, `CSV_MAX_ROWS`, `CSV_MAX_COLS`, `PROPTEST_CASES`
- Feature `random`: `random_seed`, `reseed_random`, `seeded_random`, `DEFAULT_RANDOM_SEED`, `RandomDist`

Module `ctx` is public. `macro_util` is `#[doc(hidden)]` and exists for `expr!` / `cexpr!` expansion (`check_exponent_range`, `check_complex_exponent_range`, `complex_cancel_bits`, `compute_added_err`, `ErrAlgo`, `TrigFun`, …). Do not treat it as application API.

Not re-exported: internal `Mantissa`, `WordBuf`, series helpers, `DEFAULT_P`.

---

## 7b. Software IEEE widths and arrays

Hardware floating-point is not used. `Ieee32` / `Ieee64` store IEEE-754 binary32 / binary64 as `u32` / `u64` (`from_bits` / `to_bits`). Arithmetic is integer, to-nearest ties-to-even.

| Type | Notes |
| --- | --- |
| `Ieee32` / `Ieee64` | add/sub/mul/div/sqrt/`mul_add`, classify, `next_up`/`next_down`/`next_after`, `frexp`, `from_i32`, `to_exact` / `from_exact` |
| `Ieee32Array` / `Ieee64Array` | Row-major dense bits (1-D is shape `(1, n)`); elementwise `+ − × ÷` (matching shape), scalar broadcast, `sum`, `dot`, `sqrt`, `fma`, software `matmul`; add/sub/mul/div/sqrt/fma use integer SIMD (`u32`/`u64` lanes, SSE2/NEON) and are **bit-identical** to the scalar integer kernel; specials via widen-to-`ExactNum` (named methods; `cc` is an argument, not a global) |
| `ExactNumArray` | Row-major `ExactNum` at a stored default `p`. Named elementwise methods match the scalar (`int`/`floor`/…, roots, logs, circular/hyperbolic, §15 specials). Methods that take `p`/`rm`/`cc` on `ExactNum` take the same arguments here — including `Consts` when the `expr!` leaf needs a cache. Software `matmul`. `lu_decomp(p, rm)` → `(L, U, P)` or `None` if singular or a workspace reserve fails. `qr_decomp(p, rm)` → `(Q, R)` or `None` on failed reserve; rank-deficient → zero \(R_{kk}\). `svd_decomp(p, rm)` → `(U, Σ, V^T)` (thin, \(\sigma\) descending) or `None` if empty, non-finite, failed reserve, or not converged (off-diagonals stop shrinking). `eigen_decomp(p, rm)` → `(Λ, V)` for real symmetric \(A\) (\(\lambda\) descending) or `None` if non-square, non-symmetric, empty, non-finite, or not converged (off-diagonals stop shrinking). `fft`/`ifft(p, rm, cc)` — radix-2 Cooley–Tukey; `(1,n)` or `(n,1)` real, `(2,n)` complex; unnormalized forward; `ifft` divides by `n`; `n` a power of two ≤ `FFT_MAX_POINTS` (65,536), or ≤ `max_points` with `fft_with_max_points` / `ifft_with_max_points`. `random_fill(shape, dist, p, rm, cc)` (`random` feature / tests) samples `RandomDist::Uniform` / `Normal` / `Exponential`. |
| `ExactRational` | Exact `num/den` with integer-valued `ExactNum` parts, reduced to lowest terms (`den > 0`). `new` / `from_i64` / `from_ints`; `add`/`sub`/`mul`/`div`; `to_exact_num(p, rm)`; `is_integer`; `floor`/`ceil`/`round`; `partial_cmp` by cross-multiply; `parse_exact` / `format_exact`. Zero `den` is `NaN`. Not a float. `0.1` is `1/10`. |
| `ExactInt` | Signed limb integer (little-endian `Word`s). `from_i64`/`from_u64`/`from_i128`/`from_u128`; `add`/`sub`/`mul`; `div_rem` (truncated, zero divisor `None`); `gcd`; `pow`; `to_exact_num` / `from_exact_num`; `bit_length`. Not a truncated `ExactNum`. |
| `ExactNumPoly` | Dense univariate, coefficients lowest degree first. `from_coeffs` / `from_i64_coeffs`; `eval` (Horner/`polyval`); `add`/`sub`/`mul`; `div_rem` (zero divisor `None`); `gcd` (Euclidean, integer content, monic); `compose`; `derivative`; `integral` (constant 0); `companion_matrix`; `roots_real` through `POLY_COMPANION_CLOSED_DEG=2`. |
| Chebyshev | `chebyshev_coeffs(f, n, a, b, p, rm, cc)` interpolates at `n` Chebyshev–Gauss nodes. `chebyshev_eval` maps `[a,b]` then `clenshaw`. `chebyshev_error_bound` is the ℓ¹ tail `Σ_{k≥1}|c_k|`. |
| Interpolation | `cubic_spline_eval(xs, ys, boundary, x, p, rm)` / `cubic_spline_derivative` (natural, clamped, or not-a-knot cubic spline), `lagrange_eval(xs, ys, x, p, rm)` (barycentric), `linear_interp`, `nearest_interp` (tie to the lower index). Knots strictly increasing; outside the knot range the end pieces extrapolate (nearest clamps). Caps 4096 points (1024 Lagrange). No `expr!` leaves: the arguments are data slices. |
| Cubature | `tensor_gauss_legendre(f,bounds,orders,p,rm,cc)` (tensor-product Gauss-Legendre over a box, dimension 1-16, order at most 256 per dimension, at most 2^20 points), `simplex_triangle(f,vertices,degree,…)` (degrees 1, 2, 3, 5) and `simplex_tetrahedron` (degrees 1, 2, 3), `adaptive_simpson_2d(f,bounds,opts,…)` (Richardson estimate, not a bound), `smolyak_gauss_legendre(f,bounds,level,…)` (Gauss-Legendre combination, exact for total degree at most `2*level-1`, level-difference estimate). Reversed bounds flip signs per dimension; zero-width boxes and degenerate simplices answer zero. No `expr!` leaves: the integrand is a closure. Certified forms are `zenith_float_bound::cubature::{integrate_box,integrate_box_boole}`. |
| Orthogonal polys | `ExactNum::{hermite_he,hermite_h,laguerre,gen_laguerre,chebyshev_t,chebyshev_u,gegenbauer,jacobi_p}(n, …)` via three-term recurrences. `n ≤ ORTHOPOLY_N_MAX`. Standard Gegenbauer `C_n^{(λ)}` (`C_n^{(1/2)}=P_n`, `C_n^{(1)}=U_n`). Jacobi `P_n^{(α,β)}`; `α=β=0` is Legendre. Inverse Jacobi `jacobi_arcsn`/`arccn`/`arcdn`. |
| Catalog specials | Scorer `scorer_gi`/`scorer_hi`; Kelvin `kelvin_ber`/`bei`/`ker`/`kei` (+ `_nu`); Struve `struve_h`; Anger `anger_j`; Weber `weber_e`; Clausen `clausen_cl2`/`clausen_cl3`; Barnes `barnes_g`; `hurwitz_zeta` / `riemann_zeta` / `polygamma`; `hypergeom_0f1`/`1f1`/`pfq`; `lambert_w0`/`wm1`; `polylog`; Meijer `meijer_g`; Fox `fox_h`; local Heun `heun_g`; confluent Heun `heun_c` (DLMF 31.12.1). |
| Quadrature | `gauss_legendre(f,a,b,n,…)`; `tanh_sinh(f,a,b,…)`; `gauss_laguerre(f,n,…)`; `gauss_hermite(f,n,…)`. Tanh–sinh uses `h=2π/(p ln 2)` and up to `TANH_SINH_LEVELS_MAX` halvings. |
| Root finding | `bisect`/`newton`/`brent`/`illinois` on `ExactNum`. Opposite signs required for bracket methods (`None` otherwise). `ROOT_MAX_ITER=256`; `root_default_tol` is `2^{ROOT_DEFAULT_TOL}`. |
| ODE | `rk4`/`rk45_adaptive`/`euler` return `(t, y)` row `ExactNumArray`s. Dormand–Prince 5(4) with `atol`/`rtol`; `h_min=2^{-p}` at the working precision. Unreachable tolerances return `OdeError::ToleranceUnreachable`. |
| DSP | Type-II `dct`/`dst` via a `2N` FFT; type-III inverses (also via a `2N` FFT, `O(N log N)`) scaled so the round-trip is the identity. Each transform has a `*_with_max_points` form taking the length cap per call. `fft_real`/`ifft_real` wrap the radix-2 DFT. Symmetric Hann / Hamming / Blackman / Kaiser / rectangular windows. Real length a power of two ≤ `DSP_MAX_POINTS` (16,384) for transforms; windows allow any `n` in `1..=DSP_MAX_POINTS`. |
| Modular `ExactInt` | `mod_pow` / `mod_inv` / `miller_rabin` / Brent `pollard_rho`. Zero modulus and non-units are `None`. Cap `POLLARD_RHO_ITER_MAX`. |
| Hash | FIPS 180-4 `sha256`/`sha512`; HMAC-SHA-256; `constant_time_eq` always scans both slices. |
| Binary I/O | `ExactNum` / `ExactNumArray`: `to_bytes` / `from_bytes` / `write_bytes`. Inline 16-byte big-endian record when the mantissa is ≤ `BINARY_INLINE_MANT_BITS` (`to_inline_bytes` / `write_inline_bytes` / `InlineBinaryBuffer`). Wider values use a heap record of `u32` limbs. Invalid input is `Err`, not a panic. |
| CSV | `Ieee64Array` cells are unsigned binary64 bit patterns (empty / `nan` → `NAN`). `ExactNumArray` cells are `Display@p=` (`std`). `to_csv` / `from_csv` take a path; `to_csv_string` / `from_csv_str` are in-memory. Caps: `CSV_MAX_ROWS`, `CSV_MAX_COLS`. |

These arrays are not NumPy-fast. `matmul` is a sequential triple loop (IEEE or `ExactNum` mul-then-add per term). No BLAS. Integer SIMD is not an FPU; a SIMD bit pattern that differs from the scalar kernel is a bug. `expr!` stays scalar.

---

## 8. `ExactNum` — constructors and classification

| Method / item | Signature / notes |
| --- | --- |
| `new` | `new(p: usize)` — zero at precision `p` |
| `nan` | `nan(err: Option<Error>)` |
| `from_word` | `from_word(d: Word, p)` |
| `from_i8`, `from_i16`, `from_i32`, `from_i64`, `from_i128` | signed integers + precision |
| `from_u8`, `from_u16`, `from_u32`, `from_u64`, `from_u128` | unsigned integers + precision |
| `From` | `i8`/`u8`/`i16`/`u16`/`i32`/`u32`/`i64`/`u64`/`i128`/`u128` at default 128-bit precision |
| `Default` | `new` at default 128-bit precision |
| `from_raw_parts` | `from_raw_parts(&RawParts) -> Result<ExactNum, Error>`; validates kind, precision, word count, normalization and exponent range, `op_inexact` ⇒ `inexact`, no flags on specials (`InvalidArgument` otherwise) |
| `from_words` | mantissa slice, sign, exponent |
| `max_value` / `min_value` | largest / most-negative finite at precision `p` |
| `min_positive` / `min_positive_normal` | smallest positive (incl. subnormal) / smallest normal |
| `random_normal` | feature `random`: random finite with exponent in `[exp_from, exp_to]` (not a Gaussian) |
| `random_uniform` / `random_gaussian` / `random_exponential` | feature `random` / tests: `[a,b]`; Box–Muller \(N(\mu,\sigma^2)\); Exp(\(\lambda\)) |
| `is_inf_pos` / `is_inf_neg` / `is_inf` | infinities |
| `is_nan` | |
| `is_int` | integer-valued finite |
| `is_zero` / `is_positive` / `is_negative` / `is_subnormal` | |
| `err` | `Option<Error>` on NaN |
| `classify` | `core::num::FpCategory` (`Zero`, `Subnormal`, `Normal`, `Infinite`, `Nan`) |
| `inexact` / `set_inexact` | exactness flag |
| `Clone`, `Debug` | |
| `PartialEq`, `Eq` | equality via `cmp`; NaN is not equal |
| `PartialOrd` | `None` if either is NaN |
| `Neg` | `ExactNum` and `&ExactNum` |

No `Hash`, no total `Ord`, no `AddAssign` / `MulAssign`.

---

## 9. `ExactNum` — arithmetic (explicit precision)

Unless noted, results round with `(p, rm)`.

| Method | Meaning |
| --- | --- |
| `add` / `sub` / `mul` / `div` | four operations |
| `add_full_prec` / `sub_full_prec` / `mul_full_prec` | no precision reduction (exact product/sum of finite values when it fits) |
| `fma` / `mul_add` | fused `a*b+c` with one final round; `mul_add` is an alias of `fma` |
| `two_sum` / `two_product` | `(hi, lo)`; `p`/`rm` round **hi** only; finite `hi + lo` equals the exact limb sum/product |
| `fused_sum` / `fused_dot` | extra-precision accumulation, one final round |
| `polyval` | Horner; `coeffs[0]` is the constant term (lowest degree first) |
| `rem` | remainder (`self` rem `d2`); no `p`/`rm` |
| `reciprocal` | `1/self` |
| `Neg` (`-x`, `x.neg()` with `std::ops::Neg` in scope) | takes the value, flips the sign in place (also `inv_sign`) |
| `pow` | `self^n` (arbitrary `ExactNum` exponent); needs `Consts` |
| `powi` | `self^n` for `usize` `n` |
| `powsi` | `self^n` for `isize` `n` |

Operator traits **`Add` `Sub` `Mul` `Div`** for all combinations of `ExactNum` and `&ExactNum`, always at **128 bits, `ToEven`**. Use the named methods for other precision/rounding.

There is **no** `%` operator trait; remainder is `rem` or `expr!` `%`.

---

## 10. `ExactNum` — comparison, clamp, sign

| Method | Meaning |
| --- | --- |
| `cmp` | `Option<SignedWord>` — negative / zero / positive; `None` if unordered (NaN). `SignedWord` is `i128`; it is the return type of `cmp`/`abs_cmp` even though it is not re-exported at the crate root. |
| `abs_cmp` | compare absolute values |
| `min` / `max` | |
| `clamp` | |
| `signum` | −1, 0, or +1 as `ExactNum` |
| `abs` | absolute value |
| `copysign` | magnitude of `self`, sign of `sign`; sign applied before precision reduction |
| `next_after` | next representable toward `toward` at precision `p` |

---

## 11. `ExactNum` — exponent, mantissa, precision

| Method | Meaning |
| --- | --- |
| `exponent` | `Option<Exponent>` |
| `precision` | `Option<usize>` mantissa bit length |
| `sign` | `Option<Sign>` |
| `as_raw_parts` | `RawParts<'_>` borrowing the words: `kind`, `words` (little-endian), `precision` (= words × 64), `negative`, `exponent` (value = ±M·2^(exponent−precision)), `inexact` (accumulated), `op_inexact` (last operation; implies `inexact`). No requested precision is kept apart from the word count: p = 100 is stored in 128 bits |
| `mantissa_digits` | `Option<&[Word]>` |
| `mantissa_max_bit_len` | |
| `is_inline` | mantissa fits in `INLINE_WORDS` |
| `set_exponent` | |
| `set_sign` | |
| `set_precision` | round to `p`; `Result<(), Error>` |
| `try_set_precision` | Ziv-style: round if uniquely determined given working precision `s`; `bool` |
| `frexp` | `(significand in [0.5, 1), exponent)` as `(ExactNum, Exponent)` |
| `ldexp` / `scalb` | `self × 2^n` (`n: Exponent`) |
| `logb` | `floor(log2(|self|))` as a float |
| `ilogb` | same as integer `Option<Exponent>` |

`frexp` and `ilogb` are **methods only** (not `expr!` leaves).

---

## 12. `ExactNum` — integer / rounding of the value

| Method | Meaning |
| --- | --- |
| `int` | integer part |
| `fract` | fractional part |
| `ceil` / `floor` | |
| `round` | round with `n` binary fractional bits and mode `rm` |

---

## 13. `ExactNum` — roots, logs, exponentials

Need `Consts` where marked `cc`.

| Method | `expr!` leaf? |
| --- | --- |
| `sqrt(p, rm)` | `sqrt(x)` |
| `cbrt(p, rm)` | `cbrt(x)` |
| `nth_root(n, p, rm)` | `root(x, n)` — `n=0` → NaN; `n=2`/`3` delegate to sqrt/cbrt; even `n` of negative → NaN |
| `ln` / `log2` / `log10` | yes |
| `log(self, base, p, rm, cc)` | `log(x, b)` |
| `log1p` | `log1p(x)` |
| `exp` / `exp2` / `exp10` | yes |
| `expm1` | yes |
| `pow` | `pow(b, x)` |

---

## 14. `ExactNum` — circular and hyperbolic

All take `(p, rm, cc)` except `hypot` (no cache).

| Method | `expr!` |
| --- | --- |
| `sin` / `cos` / `tan` | yes |
| `sin_cos` → `(sin, cos)` | **no** (shared argument reduction) |
| `asin` / `acos` / `atan` | yes |
| `atan2(y=self, x, …)` | `atan2(y, x)` |
| `hypot` | `hypot(x, y)` |
| `rem_pi` | reduce modulo `2π` into `(-2π, 2π)` |
| `sinh` / `cosh` / `tanh` | yes |
| `sinh_cosh` → `(sinh, cosh)` | **no** |
| `asinh` / `acosh` / `atanh` | yes |

---

## 15. `ExactNum` — special functions

Each method’s rustdoc has a **`# Precision`** section (algorithm, region, named thresholds, ULP / Ziv, MPFR oracle).

| Method | Notes | `expr!` |
| --- | --- | --- |
| `erf` / `erfc` | `erfc = 1 − erf` | yes |
| `gamma` | poles at non-positive integers → NaN; +Inf at 0 | yes |
| `ln_gamma` | log-gamma for positive `self` | yes |
| `digamma` | \(\psi(z)\); reflection for \(z<0\); poles at non-positive integers | yes |
| `gammainc(s, x)` | lower \(\gamma(s,x)\); \(s>0\), \(x\ge 0\) | `gammainc(s, x)` |
| `gammainc_upper(s, x)` | upper \(\Gamma(s,x)\) | `gammainc_upper(s, x)` |
| `ei` | Cauchy PV for \(x<0\); \(x=0\) is a pole | yes |
| `si` | odd; all real | yes |
| `ci` | `self > 0`; otherwise NaN | yes |
| `li` | `self > 0`, `self ≠ 1`; `Ei(ln self)` | yes |
| `fresnel_s` / `fresnel_c` | odd; series or auxiliary \(f,g\) | yes |
| `ai` / `bi` / `ai_prime` / `bi_prime` | Airy; series for \(\lvert x\rvert<\texttt{AIRY\_SERIES\_THRESHOLD}\); asymptotic otherwise | `ai`, `bi` |
| `bessel_j(n, p, rm, cc)` | `J_n(self)`, integer order; Miller for large \(n\) | `bessel_j(x, n)` |
| `bessel_j_nu` / `bessel_y` / `bessel_i` / `bessel_k` | Real order; \(K\): \(x>0\) | yes |
| `elliptic_k` / `elliptic_e_complete` / `elliptic_f` / `elliptic_e` / `elliptic_pi_complete` / `elliptic_pi` | Carlson; \(m=k^2\), \(x=\sin\varphi\); \(K(1)=+\infty\); \(K(m>1)\) is `NaN(InvalidArgument)` (complex there) | `elliptic_k`, `elliptic_e`, `elliptic_f`, `elliptic_e_inc`, `elliptic_pi`, `elliptic_pi_inc` |
| `carlson_rf` / `carlson_rd` / `carlson_rj` / `carlson_rc` | Carlson symmetric integrals, `self = x`; RF/RJ: `x, y, z >= 0`, at most one zero; RD: `x, y >= 0` not both zero, `z > 0` distinguished; RJ `pv > 0`; RC: `x >= 0`, `y != 0`, `y < 0` real principal value `sqrt(x/(x-y)) * RC(x-y,-y)` (so `RC(0, y<0) = 0`); `-0` is zero; infinity is `NaN(InvalidArgument)`; homogeneity scaling by an exact power of four, extreme exponent spread refused honestly; Ziv correctly rounded, same domain as `Ball::carlson_*` | `carlson_rf(x,y,z)`, `carlson_rd(x,y,z)`, `carlson_rj(x,y,z,pv)`, `carlson_rc(x,y)` |
| `wigner_3j` / `clebsch_gordan` / `wigner_6j` | Wigner 3j, Clebsch-Gordan (Condon-Shortley) and Wigner 6j coefficients as associated functions of doubled quantum numbers `2j`/`2m` (`i64`, half-integers exact; discrete inputs, never balls); invalid pairs (negative `2j`, `|2m| > 2j`, `2j - 2m` odd) are `NaN(InvalidArgument)`, selection-rule violations (m-sum, triangle, triad parity) are exact `0` at any magnitude; exact Racah value `sign * sqrt(num/den)` over prime-exponent factorials, correctly rounded by exact square/midpoint comparison; factorial arguments or Racah sum width above 4096 are `NaN(MemoryAllocation)`; no `expr!` leaves (discrete array arguments) | `ExactNum::wigner_3j([2j1,2j2,2j3],[2m1,2m2,2m3],p,rm)`, `ExactNum::clebsch_gordan([2j1,2j2,2j],[2m1,2m2,2m],p,rm)`, `ExactNum::wigner_6j([2a,2b,2c,2d,2e,2f],p,rm)` |
| `spherical_harmonic_y` | Spherical harmonic `Y_l^m(theta, phi)` as an associated function returning `ExactComplex`, physics convention `sqrt((2l+1)/(4pi) * (l-m)!/(l+m)!) P_l^m(cos theta) e^(i m phi)`, Condon-Shortley inside `P_l^m` (as `assoc_legendre_p`), orthonormal; signed `m`, `|m| <= l`, `Y_l^(-m) = (-1)^m conj(Y_l^m)` by construction; finite real angles read through the periodic extension, pole factor as `|sin theta|^|m|` so pole accuracy is relative; `|m| > l` or a non-finite angle is `NaN(InvalidArgument)` in both parts, `l > ORTHOPOLY_N_MAX` (256) is `NaN(MemoryAllocation)`; working-precision composition at `p + 128` bits, 32 lost bits, no correct-rounding claim; no `expr!` leaf (discrete `l`/`m` plus two angles) | `ExactComplex::spherical_harmonic_y(l,m,&theta,&phi,p,rm,&mut cc)` |
| `wright_omega` | Wright omega `omega(z)`, the solution of `omega + Log omega = z` with the principal logarithm, equivalently `W_k(e^z)` for `k = ceil((Im z - pi)/(2 pi))` away from the cuts `Im z = +-pi`, `Re z <= -1` (branch points `-1 +- i pi`, where `omega = -1`; no cut across `Im z = +-pi` for `Re z > -1`); real restriction `omega(x) = W_0(e^x) > 0` strictly increasing, `omega(1) = 1` exactly, `omega(0)` the omega constant; NaN keeps its tag, an infinite part is `NaN(InvalidArgument)` in both parts; damped Halley iteration from a region-split guess (the `W_{-1}` sheet just outside a cut, `e^z` in the central strip, `z - Log z` elsewhere) at `p + 160` bits with the guard growing near the branch points, 32 lost bits, no correct-rounding claim; generalized Lambert and polylog multi-valued branch continuation (the rest of survey row R087) are deferred | `wright_omega(x)`, `ExactComplex::wright_omega(p,rm,&mut cc)` |
| `q_pochhammer` / `q_factorial` / `gaussian_binomial` | q-analogues: `(a; q)_n = prod_{i=0}^{n-1} (1 - a q^i)` (`self = a`), `[n]_q! = prod_{k=1}^{n} [k]_q` with `[k]_q = 1 + q + ... + q^{k-1}` (`self = q`, so `q = 1` is `n!`), and the Gaussian binomial `C(n, k)_q` (`self = q`) by the Pascal recurrence `C(n-1, k-1)_q + q^k C(n-1, k)_q`, never the q-Pochhammer ratio, so roots of unity answer the polynomial value where the ratio is `0/0`; counts are exact `u64`, exact constant cases (empty product, `a = 0`, `[0]_q!`, `[1]_q!`, `k = 0`, `k = n`, `k > n` giving `0`) answer at any magnitude before the caps (4096 factors, `n` 1024 for the Pascal table, past which `NaN(MemoryAllocation)`); NaN keeps its tag, an infinite argument in a non-constant case is `NaN(InvalidArgument)`; working-precision at `p + 128` bits, 32 lost bits, no correct-rounding claim; q-Zeilberger (the symbolic part of survey row R122) is deferred, not approximated | `q_pochhammer(a,q,n)`, `q_factorial(q,n)`, `gaussian_binomial(q,n,k)` |
| `cubic_spline_eval` / `cubic_spline_derivative` / `lagrange_eval` / `linear_interp` / `nearest_interp` | Spline and general interpolation through `(xs[i], ys[i])` (survey R230/C197): cubic spline with `SplineBoundary::{Natural,Clamped{left,right},NotAKnot}` (second derivatives by Thomas elimination with the boundary folded into the end rows; not-a-knot needs at least four points, two-point natural is the line, two-point clamped the Hermite cubic), barycentric Lagrange (weights rescaled by a common power of two; one point is the constant), piecewise linear, and nearest-neighbour (midpoint tie to the lower index). Knots finite and strictly increasing, values finite; a NaN keeps its first tag, other bad data is `NaN(InvalidArgument)`, past the caps (4096 points, 1024 for Lagrange) `NaN(MemoryAllocation)`. Outside the knot range the end cubic/linear pieces and the Lagrange polynomial extrapolate, nearest clamps to the end values; at a knot the value methods answer that knot's `ys`. Working-precision at `p + 128` bits, 32 lost bits, no correct-rounding claim. Deferred from the family: Pade approximants (R188/C208), minimax/least-squares fitting (C208), numerical differentiation/Richardson/AD (C198/R346/W14). No `expr!` leaves (data slices) | `cubic_spline_eval(xs,ys,boundary,x,p,rm)`, `lagrange_eval(xs,ys,x,p,rm)`, `linear_interp(xs,ys,x,p,rm)`, `nearest_interp(xs,ys,x,p,rm)` |
| `tensor_gauss_legendre` / `simplex_triangle` / `simplex_tetrahedron` / `adaptive_simpson_2d` / `smolyak_gauss_legendre` | Cubature and sparse-grid quadrature (survey R227/R228/R421): tensor-product Gauss-Legendre over a box (dimension 1-16, per-dimension order 1-256, at most 2^20 points, exact for degree at most `2*order-1` per variable), simplex rules on a triangle (exactness degrees 1, 2, 3, 5) and tetrahedron (1, 2, 3) by barycentric orbits scaled by the absolute determinant, adaptive Simpson in two dimensions (5x5 panel grid, Richardson extrapolation, bisection in the larger-error direction, estimate `|S_fine-S_coarse|/15` summed over panels), and Smolyak combination of Gauss-Legendre rules `U^l` of order `2^(l-1)` (exact for total degree at most `2*level-1`, estimate `|A_level-A_{level-1}|`, infinite at level 1). The estimates are estimates, not bounds; fixed rules answer the rule value with truncation error the caller's analysis. Reversed bounds flip signs per dimension; zero-width boxes and degenerate simplices answer exactly zero without calling the integrand. Working-precision (word width at or above `p`, plus 128 guard bits), no correct-rounding claim. Deferred: Monte Carlo (sampler, excluded), nested Clenshaw-Curtis/Gauss-Patterson Smolyak grids, triangle degree 4 and higher simplex rules, general adaptive cubature past two dimensions, infinite boxes. No `expr!` leaves (integrand closure) | `tensor_gauss_legendre(f,bounds,orders,p,rm,cc)`, `simplex_triangle(f,vertices,degree,p,rm,cc)`, `adaptive_simpson_2d(f,bounds,opts,p,rm,cc)`, `smolyak_gauss_legendre(f,bounds,level,p,rm,cc)` |
| `jacobi_am` / `sn` / `cn` / `dn` / `cd` / `ns` / `nc` / `nd` / `sc` / `sd` / `cs` / `ds` / `dc` | Real \(m=k^2\in[0,1]\); AGM / Landen until the working-precision bound; \(m=0\) trig; \(m=1\) hyperbolic; inverse `sn` is `elliptic_f` | `jacobi_am` … `jacobi_dc` |
| `legendre_p` / `assoc_legendre_p` | Integer \(n\); \(p+O(n)\) recurrence; Condon–Shortley | `legendre_p(x, n)`, `legendre_p_assoc(x, n, m)` |
| `hypergeom_2f1` | Series for \(\lvert z\rvert\le 1/2\); Pfaff for \(z<-1/2\); \(z\to 1-z\) connection (DLMF 15.8.4, log case A&S 15.3.10–11) for \(1/2<z<1\); Gauss at \(z=1\) when \(c-a-b>0\); \(z>1\) → NaN; cancellation measured and re-evaluated with guard bits | `hypergeom_2f1(a,b,c,z)` |
| `betainc` | Regularized \(I_x(a,b)\); continued fraction (DLMF 8.17.22, modified Lentz) with symmetry \(x>(a+1)/(a+b+2)\) | `betainc(a,b,x)` |
| `normal_pdf` / `normal_cdf` | \(\sigma>0\); CDF via `erf` | `normal_pdf(x,μ,σ)` |
| `gamma_pdf` / `gamma_cdf` / `beta_pdf` / `beta_cdf` | Gamma scale \(\beta\); CDFs are regularized \(\gamma(\alpha,x/\beta)/\Gamma(\alpha)\) (upper tail past \(\alpha+1\)) and \(I_x(\alpha,\beta)\) | yes |
| `poisson_pmf` / `poisson_cdf` / `binomial_pmf` / `binomial_cdf` | PMF support non-negative integer \(k\); CDFs are step functions in real \(x\) (regularized upper gamma / \(I_{1-p}\) forms) | yes |
| `chi_squared_pdf` / `chi_squared_cdf` / `student_t_pdf` / `student_t_cdf` | Regularized \(\gamma(k/2,x/2)/\Gamma(k/2)\); \(t\) density via \(\Gamma\), CDF via \(I_{\nu/(\nu+x^2)}(\nu/2,1/2)\) | yes |
| `exponential_pdf` / `exponential_cdf` / `uniform_pdf` / `uniform_cdf` | Exponential rate \(\lambda\); uniform on \(\[a,b\]\) endpoints included | yes |
| `f_pdf` / `f_cdf` | F distribution, degrees of freedom \(d_1,d_2>0\); CDF is \(I_{d_1x/(d_1x+d_2)}(d_1/2,d_2/2)\), complement argument past \(d_1x>d_2\) | yes |
| `weibull_pdf` / `weibull_cdf` / `lognormal_pdf` / `lognormal_cdf` | Weibull shape \(k\) scale \(\lambda\); log-normal \(\Phi((\ln x-\mu)/\sigma)\) CDF | yes |
| `cauchy_pdf` / `cauchy_cdf` / `laplace_pdf` / `laplace_cdf` / `logistic_pdf` / `logistic_cdf` | Location/scale families; Cauchy CDF reciprocal-argument tails, Laplace/logistic small tail computed directly | yes |
| `pareto_pdf` / `pareto_cdf` / `rayleigh_pdf` / `rayleigh_cdf` | Pareto type I \(x\ge x_m\), CDF via `-expm1(-alpha*log1p((x-xm)/xm))`; Rayleigh scale \(\sigma\) | yes |
| `uniform_quantile` / `exponential_quantile` / `weibull_quantile` / `rayleigh_quantile` / `pareto_quantile` / `logistic_quantile` / `laplace_quantile` / `cauchy_quantile` | Elementary quantiles (inverse CDFs), probability `q` first; tail-stable `log1p` / logit / reciprocal-`tan` forms; `q = 0` / `q = 1` are the support bounds | yes |
| `normal_quantile` / `lognormal_quantile` / `gamma_quantile` / `chi_squared_quantile` / `beta_quantile` / `student_t_quantile` / `f_quantile` | Inverse-special quantiles (inverse CDFs), probability `q` first; smaller tail inverted by bracket-safeguarded Newton on the log tail (`erfc` / regularized gamma in `ln x` / regularized beta in the logit) at `p + 128`, working-precision bound; `q = 0` / `q = 1` are the support bounds, normal `mu = ±∞` is NaN | yes |
| `poisson_quantile` / `binomial_quantile` / `geometric_quantile` / `negative_binomial_quantile` / `hypergeometric_quantile` | Discrete quantiles (generalized inverse CDFs), probability `q` first; smallest support integer `k` with `CDF(k) >= q`, no interpolation, `q = 0` the lower support bound, degenerate masses answer their mass point; bracket expansion from the mean seed plus integer bisection on the existing CDF at `p + 128` (close decision re-evaluated at `p + 384`) | yes |
| `geometric_pmf` / `geometric_cdf` / `negative_binomial_pmf` / `negative_binomial_cdf` | Failures before the first / r-th success (\(r>0\) real); CDFs via `-expm1((k+1)*log1p(-prob))` and \(I_{\mathrm{prob}}(r,k+1)\) | yes |
| `hypergeometric_pmf` / `hypergeometric_cdf` | Successes in `draws` without replacement from `population` with `successes` success items; CDF by PMF recurrence from the support bottom | yes |
| `multivariate_normal_pdf` / `multivariate_normal_log_pdf` | Multivariate normal density and log density, associated functions on slices (`x`, `mean` length `n ≥ 2`, `cov` row-major `n × n`); private Cholesky factor + forward solve at `p + 128 + 16·⌈log2(n+1)⌉`, working-precision bound. Asymmetric (exact) or singular / not positive-definite `cov`, shape mismatch, `n < 2`, non-finite `mean`/`cov` are NaN with parameter validation first; infinite `x` with valid `cov` is `0` / `-∞` | no (slices) |
| `dirichlet_pdf` / `dirichlet_log_pdf` | Dirichlet density and log density on slices (`x`, `alpha` length `k ≥ 2`, every `alpha_i > 0` finite); `ln_gamma` / `ln` sums at `p + 128 + 16·⌈log2(k+1)⌉`, working-precision bound. Support is the exact simplex (`x_i ∈ [0,1]`, `Σ x_i = 1` exactly as dyadic values; thirds are not dyadic, so components must sum to exactly `1` or the answer is `0` / `-∞`); invalid `alpha` is NaN, validated first; a zero component with `alpha_i < 1` is `+∞`, with `alpha_i > 1` (and no singular factor) `0` | no (slices) |
| `wishart_pdf` / `wishart_log_pdf` | Wishart density and log density on slices (`x`, `scale` row-major `n × n`, `n ≥ 2`, real `nu > n - 1`; scale-`V` parameterization, mean `nu·V`); private Cholesky factor of `scale` + triangular solves for `tr(V⁻¹X)`, diagonally pivoted `LDLᵀ` sweep for `ln\|X\|` and the semidefinite classification, `ln_gamma` sums for `Γ_n(nu/2)`, at `p + 128 + 16·⌈log2(n+1)⌉`, working-precision bound. Shape mismatch, `n < 2`, `nu ≤ n - 1` or non-finite `nu`, asymmetric (exact) or singular / not positive-definite `scale` are NaN with parameter validation first; support is the symmetric positive-semidefinite cone (asymmetric / indefinite / infinite `x` is `0` / `-∞`); singular positive-semidefinite `x` by the determinant-factor limit: `0` / `-∞` for `nu > n + 1`, finite at `nu = n + 1`, `+∞` for `n - 1 < nu < n + 1` | no (slices) |
| Ball pdf/pmf (bound layer, `src/dist.rs`) | The twenty univariate densities/masses as `Ball` methods by composition (`x.normal_pdf(&mu, &sigma, prec, &policy)`, `Ball::poisson_pmf(k, &lambda, prec, &policy)`; counts exact `u64`, hypergeometric takes no policy): full enclosure over ball `x` and ball parameters, parameter validation first (`Domain` under `Strict` on a validity straddle, enclosure over the valid part under `Clip`, all reals at an unbounded boundary or support-edge singularity), exact 0 outside the support, hulls at support straddles. No univariate log-pdf/log-pmf. Contract: `zenith-float-bound/docs/CONTRACT.md` 16.DIST | no (bound layer) |
| Ball CDFs + incomplete substrate (bound layer, `src/dist.rs`) | The twenty univariate CDFs as `Ball` methods (`x.normal_cdf(&mu, &sigma, prec, &policy)`, `Ball::poisson_cdf(k, &lambda, prec, &policy)`; counts exact `u64`, hypergeometric takes no policy) on a ball incomplete gamma/beta substrate (`Ball::gammainc`/`gammainc_upper`/`betainc` mirroring the num names; regularized `P`/`Q` both by directed corner evaluation of the correctly rounded num kernels, public unregularized forms by `P * Gamma` / `Q * Gamma` composition): full enclosure over ball `x` and ball parameters, parameter validation first (`Domain` under `Strict` on a validity straddle, enclosure over the valid part under `Clip`, unit hull at a bounded boundary straddle), exact 0/1 clear of the support, hulls at support straddles, answers finished into `[0, 1]`. Contract: `zenith-float-bound/docs/CONTRACT.md` 16.DIST.7-9 | no (bound layer) |
| Ball quantiles (bound layer, `src/dist.rs`) | The twenty univariate quantiles as `Ball` methods on the `q` ball (`q.normal_quantile(&mu, &sigma, prec, &policy)`; counts exact `u64`): elementary closed forms by composition, inverse-special forms by a bracket certified against the ball CDF enclosures (the num quantile only seeds it), discrete forms as the exact `k` range certified against the ball CDF enclosures. Parameter validation first, then `q` as a probability parameter (`Domain` under `Strict` on a straddle, clipped under `Clip`); exact `q` ends are the support bounds or degenerate mass points, a `q` ball reaching an infinite support bound is all reals, bounded supports answer their hull. Contract: `zenith-float-bound/docs/CONTRACT.md` 16.DIST.10-12 | no (bound layer) |
| Ball multivariate pdf/log-pdf (bound layer, `src/dist.rs`) | The six multivariate densities/log-densities as methods on the `x` container (`x.multivariate_normal_pdf(&mean, &cov, prec, &policy)` and Dirichlet on `BallVec`, `x.wishart_pdf(&nu, &scale, prec, &policy)` on `BallMat`, parameter order as the exact kernels, `n >= 2`): full enclosure over ball `x` and ball parameters by composition (Cholesky `logdet_spd`/`quad_form` for multivariate normal, direct pow factors over the component box for Dirichlet, scale Cholesky trace/logdet plus eigenvalue determinant factor for Wishart), parameter validation first (`Domain` under `Strict` on a validity straddle or undecided positive-definiteness pivot, all reals under `Clip`, certified miss `Domain` under both), `x` never a domain error (exact 0 off the simplex/positive-semidefinite cone, hulls at support straddles, all reals at boundary singularities and for uncertified log forms). Contract: `zenith-float-bound/docs/CONTRACT.md` 16.DIST.13-15 | no (bound layer) |
| `meijer_g` / `fox_h` | Residue \(G^{m,n}_{p,q}\) (DLMF 16.17) + \({}_pF_q\). Fox \(H\) is \(G\) when \(A=B=1\); otherwise a Gauss lift when every scale is an exact fraction whose lift fits in memory, and the Mellin–Barnes residue series at the exact scales otherwise (no slack identification). Coincident poles of \(G\) use the hypercomb limit. | no (too many args) |
| `heun_g` / `heun_c` | Local Heun DLMF 31.3; confluent Heun DLMF 31.12.1 \(y(0)=1\). Series in the disk; Taylor continuation on the real component containing 0, correctly rounded (ball enclosure, Ziv). A singular point on the segment is `NaN(InvalidArgument)`. \({}_2F_1\) / \({}_1F_1\) reductions where they apply. | no |

---

## 16. `ExactNum` — parse, format, radix conversion

| API | Notes |
| --- | --- |
| `parse(s, rdx, p, rm, cc)` | returns `ExactNum` (not `Result`); Inf / NaN / `err()` on failure; scientific `1.5e3` |
| `parse_exact(s)` | dyadic decimals only (`0.5`, `0.125`); `0.1` is `None` — use `ExactRational::parse_exact` |
| `format_exact(rdx)` | min digits for a terminating expansion; `None` if the radix cannot represent `self` exactly |
| `format(rdx, rm, cc)` | `Result<String, Error>`; Inf / −Inf / NaN / Err strings |
| `with_radix(self, radix)` | wrap as `RadixFloat` |
| `convert_from_radix(sign, digits, e, rdx, p, rm, cc)` | digit bytes, scientific exponent in that radix |
| `convert_to_radix(rdx, rm, cc)` | `(Sign, Vec<u8>, Exponent)` |
| `FromStr` (`std`) | decimal parse, `ToEven`, unbounded precision then value |
| `Display` (`std`) | decimal |
| `LowerExp` / `UpperExp` (`std`) | decimal scientific (`e` / `E`) |
| `Binary` / `Octal` (`std`) | |
| `UpperHex` / `LowerHex` (`std`) | hex; specials stay `Inf` / `NaN` |

For radices where `e` is a digit, the exponent is written with `_e`.

---

## 17. Macros

Public macros (crate root): `expr!`, `cexpr!`, `exact!`, `fbig!`. Import them like any other item, e.g. `use zenith_float::{expr, cexpr, exact};`, or call them as `zenith_float::exact!("1.25")`.

### `expr!(expression, context)`

**Context** (`Contextable`): `Context`, or tuples

- `(precision, RoundingMode, &mut Consts)` — exponent limits `EXPONENT_MIN`/`MAX`
- `(precision, RoundingMode, &mut Consts, emin, emax)` — `emin` clamped to `[EXPONENT_MIN, 0]`, `emax` to `[0, EXPONENT_MAX]`

**Syntax allowed:** paths (variables), integer / float / string literals, unary `-`, binary `+ − * / %`, calls, parentheses. Inputs are treated as exact (`set_inexact(false)`). Working precision is raised; final result uses the context rounding mode. Overflow of `emin`/`emax` → `±Inf`.

**Binary operators:** `+`, `-`, `*`, `/`, `%` (maps to `ExactNum::rem`).

**Function leaves (complete list):**

`recip`, `sqrt`, `cbrt`, `root`, `ln`, `log2`, `log10`, `log`, `log1p`, `exp`, `exp2`, `exp10`, `expm1`, `pow`, `rem_pi`, `sin`, `cos`, `tan`, `asin`, `acos`, `atan`, `atan2`, `hypot`, `fma`, `mul_add`, `sinh`, `cosh`, `tanh`, `asinh`, `acosh`, `atanh`, `erf`, `erfc`, `gamma`, `ln_gamma`, `digamma`, `gammainc`, `gammainc_upper`, `ei`, `si`, `ci`, `li`, `fresnel_s`, `fresnel_c`, `ai`, `bi`, `bessel_j`, `bessel_j_nu`, `bessel_y`, `bessel_i`, `bessel_k`, `elliptic_k`, `elliptic_e`, `elliptic_e_inc`, `elliptic_f`, `elliptic_pi`, `elliptic_pi_inc`, `carlson_rf`, `carlson_rd`, `carlson_rj`, `carlson_rc`, `jacobi_am`, `jacobi_sn`, `jacobi_cn`, `jacobi_dn`, `jacobi_cd`, `jacobi_ns`, `jacobi_nc`, `jacobi_nd`, `jacobi_sc`, `jacobi_sd`, `jacobi_cs`, `jacobi_ds`, `jacobi_dc`, `legendre_p`, `legendre_p_assoc`, `hypergeom_2f1`, `betainc`, `normal_pdf`, `normal_cdf`, `gamma_pdf`, `gamma_cdf`, `beta_pdf`, `beta_cdf`, `poisson_pmf`, `poisson_cdf`, `binomial_pmf`, `binomial_cdf`, `chi_squared_pdf`, `chi_squared_cdf`, `student_t_pdf`, `student_t_cdf`, `exponential_pdf`, `exponential_cdf`, `uniform_pdf`, `uniform_cdf`, `f_pdf`, `f_cdf`, `weibull_pdf`, `weibull_cdf`, `lognormal_pdf`, `lognormal_cdf`, `cauchy_pdf`, `cauchy_cdf`, `laplace_pdf`, `laplace_cdf`, `logistic_pdf`, `logistic_cdf`, `pareto_pdf`, `pareto_cdf`, `rayleigh_pdf`, `rayleigh_cdf`, `uniform_quantile`, `exponential_quantile`, `weibull_quantile`, `rayleigh_quantile`, `pareto_quantile`, `logistic_quantile`, `laplace_quantile`, `cauchy_quantile`, `normal_quantile`, `lognormal_quantile`, `gamma_quantile`, `chi_squared_quantile`, `beta_quantile`, `student_t_quantile`, `f_quantile`, `poisson_quantile`, `binomial_quantile`, `geometric_quantile`, `negative_binomial_quantile`, `hypergeometric_quantile`, `geometric_pmf`, `geometric_cdf`, `negative_binomial_pmf`, `negative_binomial_cdf`, `hypergeometric_pmf`, `hypergeometric_cdf`, `ldexp`, `scalb`, `logb`, `scorer_gi`, `scorer_hi`, `kelvin_ber`, `kelvin_bei`, `kelvin_ker`, `kelvin_kei`, `struve_h`, `anger_j`, `weber_e`, `clausen_cl2`, `clausen_cl3`, `barnes_g`, `riemann_zeta`, `hurwitz_zeta`, `lambert_w0`, `lambert_wm1`, `wright_omega`, `q_pochhammer`, `q_factorial`, `gaussian_binomial`, `jacobi_arcsn`, `jacobi_arccn`, `jacobi_arcdn`.

**Named constants in the expression:** `pi`, `e`, `ln_2`, `ln_10`, `sqrt2`, `phi`, `euler_gamma`.

### `cexpr!(expression, context)`

Same **context** as `expr!` (`Context` or the two tuples above). Same extra-precision loop: working precision starts at `p + WORD_BIT_SIZE`, internals use `RoundingMode::None`, the root is rounded once with `(p, rm)`, then each part is clamped with `check_complex_exponent_range`.

**`I`:** expands to `ExactComplex::i(p_wrk)` (`0 + 1i`). Lowercase `i` remains a variable. Do not name a variable `e` (`e` is Euler’s number, lifted as `e + 0i`).

**Cancellation:** add/sub use **two** `errs[]` slots, one for the real part and one for the imaginary part (`complex_cancel_bits` returns `(Option<usize>, Option<usize>)`). A subtraction can lose bits on both parts at different rates; a shared max would underestimate working precision. `p_wrk` is `p_rnd + sum(errs)`.

**Operators:** `+`, `-`, `*`, `/`. No `%`.

**Function leaves (complete list):**

`recip`, `sqrt`, `cbrt`, `root`, `ln`, `log2`, `log10`, `log`, `log1p`, `exp`, `exp2`, `exp10`, `expm1`, `pow`, `sin`, `cos`, `tan`, `asin`, `acos`, `atan`, `hypot`, `fma`, `mul_add`, `sinh`, `cosh`, `tanh`, `asinh`, `acosh`, `atanh`, `abs`, `arg`, `conj`, `ldexp`, `scalb`, `logb`, `erf`, `erfc`, `gamma`, `ln_gamma`, `digamma`, `ei`, `si`, `ci`, `li`, `fresnel_s`, `fresnel_c`, `ai`, `bi`, `bessel_j_nu`, `bessel_y`, `bessel_i`, `bessel_k`, `elliptic_k`, `elliptic_e`, `elliptic_e_inc`, `elliptic_f`, `elliptic_pi`, `elliptic_pi_inc`, `hypergeom_2f1`, `wright_omega`.

**Named constants:** `I`, `pi`, `e`, `ln_2`, `ln_10`, `sqrt2`, `phi`, `euler_gamma` (reals except `I` are `x + 0i`).

**Reals lifted as `x + 0i`:** `abs`, `arg`, `logb`, literals, and the real constants. `ldexp` / `scalb` scale **both** parts by `2^n`. `hypot(z, w)` is principal `sqrt(z² + w²)`. `fma` / `mul_add` are extra-precision `a*b+c`, then one round. `root(z, n)` is `nth_root` (integer `n`).

**Branch cuts (principal values, observable):**

| Family | Cut / range |
| --- | --- |
| `arg` | `atan2(im, re)`, values in (−π, π] |
| `ln`, `log2`, `log10`, `log`, `log1p` | cut on (−∞, 0]; `ln(−1) = iπ` |
| `sqrt`, `cbrt`, `root` | cut on (−∞, 0]; `Re(sqrt) ≥ 0`; `sqrt(−1) = +i` |
| `pow` | `exp(w · ln(z))`, so the `ln` cut on the **base** |
| `asin` / `acos` / `atan` / `asinh` / `acosh` / `atanh` | principal branches of the usual identities |
| `ei` / `si` / `ci` | `Ei` cut on (−∞, 0]; `Si`/`Ci` via `Ei(±iz)`; `Ci(0)` → NaN |
| `li` | `Ei(ln z)`; cut on (−∞, 1]; pole at 1 → NaN |
| `fresnel_s` / `fresnel_c` | via `erf`; entire |
| `bessel_j_nu` / `bessel_i` | entire for integer ν; cut on (−∞, 0] otherwise; \(z=0\) non-integer ν → NaN |
| `bessel_y` / `bessel_k` | cut on (−∞, 0]; \(z=0\) → NaN |
| `elliptic_k` | cut on \([1,+\infty)\) in \(m\); \(K(1)=+\infty\); \(K(2+\varepsilon i)\) and \(K(2-\varepsilon i)\) are conjugates |
| `hypergeom_2f1` | cut on \([1,+\infty)\) in \(z\); \({}_2F_1(1,1;2;2+\varepsilon i)\) and \({}_2F_1(1,1;2;2-\varepsilon i)\) differ |
| `wright_omega` | cuts `Im z = +-pi`, `Re z <= -1`; branch points `-1 +- i pi` (`omega = -1`); analytic across `Im z = +-pi` for `Re z > -1` |
| incomplete \(F,E,\Pi\) | Carlson cuts when \(1-x^2\), \(1-mx^2\), or \(1-nx^2\) lies on \((-\infty,0]\) |

**Trig / hyperbolic:** `sin(x+iy) = sin(x)cosh(y) + i cos(x)sinh(y)` (and the matching identities). The **complex** argument is never passed to `rem_pi`. Only a real component uses real `sin_cos` / `sinh_cosh` (those may reduce that real).

**Explicitly not in `cexpr!`:**

| Leaf | Why |
| --- | --- |
| `%` / `rem_pi` | remainder and π-reduction are real; complex trig uses the identities above |
| `atan2` | no standard two-complex analogue; use `arg` for `atan2(im, re)` |

Literals and real constants are lifted as `x + 0i`. Variables may be `ExactComplex` or anything `FromExt` can wrap as a real.

**Not in `expr!`:** `frexp`, `ilogb`, `sin_cos`, `sinh_cosh`, `int`/`fract`/`ceil`/`floor`/`round`, `min`/`max`/`clamp`, `cmp`, `copysign`, `next_after`, `powi`/`powsi`, `abs`/`signum`, parse/format, raw parts, `nth_root` under the name `nth_root` (use `root`). Complex values use `cexpr!`, not `expr!`.

### `exact!("…")` and `fbig!("…")`

Compile-time parse of a **string literal** into an exact `ExactNum` (same expansion). Decimal literal syntax as implemented by the macro parser.

---

## 18. Constants cache

**`Consts::new() -> Result<Self, Error>`** — allocate progressive caches.

| Method | Constant |
| --- | --- |
| `pi(p, rm)` | π |
| `e(p, rm)` | e |
| `ln_2(p, rm)` | ln 2 |
| `ln_10(p, rm)` | ln 10 |
| `sqrt2(p, rm)` | √2 |
| `phi(p, rm)` | φ = (1+√5)/2 |
| `euler_gamma(p, rm)` | Euler–Mascheroni γ |
| `get_exact_prec(c: ConstantId, p, rm) -> Result<ExactNum, Error>` | `ConstantId` { `Pi`, `E`, `Ln2`, `Ln10`, `Sqrt2`, `Phi`, `EulerGamma` } correctly rounded at exactly `p` bits; `Down ≤ c ≤ Up` for every `p ≥ 1`; bit-identical whatever the cache state or call order; `p = 0`, `p > MAX_PRECISION`, `RoundingMode::None` → `InvalidArgument` |
| `Consts::is_exact(c: ConstantId) -> bool` | `false` for all seven (irrational) |
| `cache_info()` | `ConstCacheInfo` { `pi`, `e`, `ln2`, `ln10`, `sqrt2`, `phi`, `euler` } bit lengths |

**`CachedFBig`:** wrap a precomputed `ExactNum`; `new`, `cached_bit_len`, `inner`, `round(p, rm)`.

**`SharedConsts` (`std`):** mutex around `Consts`. `new()`, `with(|cc: &mut Consts| …)` (recovers poisoned mutex).

---

## 19. `Context` and `Contextable`

**`zenith_float::ctx::Context`:** holds precision, rounding mode, `Consts`, `emin`, `emax`.

| Method | |
| --- | --- |
| `new(p, rm, cc, emin, emax)` | |
| `to_raw_parts` | `(p, rm, Consts, emin, emax)` |
| `with_rounding_mode` | run a closure with a temporary rounding mode, then restore |
| `set_precision` / `set_rounding_mode` / `set_consts` / `set_emin` / `set_emax` | |
| `precision` / `rounding_mode` / `consts` / `emin` / `emax` | |
| `const_pi` / `const_e` / `const_ln2` / `const_ln10` / `const_sqrt2` / `const_phi` / `const_euler_gamma` | at context `p`/`rm` |
| `clone` | `Result<Self, Error>` (deep-clone cache) |

**`Contextable`:** `precision`, `rounding_mode`, `consts`, the seven `const_*` methods, `emin`, `emax`. Implemented for `Context` and the two tuples in §17.

---

## 20. `ExactComplex`

Cartesian `re + i·im` as two `ExactNum`s.

| API | |
| --- | --- |
| `new(re, im)` | |
| `re` / `im` | references |
| `zero(p)` / `one(p)` / `i(p)` | |
| `is_nan` | either part NaN |
| `conj` | |
| `abs(p, rm)` | modulus (`hypot`) |
| `arg(p, rm, cc)` | argument (`atan2`) |
| `add` / `sub` / `mul` / `div` | with `(p, rm)` |
| `exp` / `ln` / `sin` / `cos` / `tan` | with `(p, rm, cc)` |
| `sinh` / `cosh` / `tanh` | |
| `sqrt` / `pow` | principal branch |
| `asin` / `acos` / `atan` / `asinh` / `acosh` / `atanh` | principal branches |
| `log2` / `log10` / `log` / `log1p` | principal; `log2`/`log10`/`log` via `ln` ratios |
| `exp2` / `exp10` / `expm1` | via `exp` |
| `ldexp` / `scalb` | scale both parts by `2^n` |
| `cbrt` / `nth_root` | principal; `exp(ln / n)` |
| `hypot` | principal `sqrt(z² + w²)` |
| `fma` / `mul_add` | extra-precision `a*b+c` |
| `logb` | `logb(\|z\|)` as a real |
| `Add` `Sub` `Mul` `Div` | 128-bit `ToEven` like reals |
| `erf` / `erfc` | Faddeeva \(w(z)\); entire; NaN in → NaN out |
| `gamma` / `ln_gamma` / `digamma` | Stirling + reflection; `ln_gamma` is the principal \(\ln(\Gamma(z))\), imaginary part in \((-\pi,\pi]\); poles → NaN |
| `ei` / `si` / `ci` / `li` | series or asymptotic `Ei`; `Si`/`Ci` via `Ei(±iz)`; `li=Ei(ln z)` |
| `fresnel_s` / `fresnel_c` | via `erf`; entire |
| `ai` / `bi` | series for small \(\lvert z\rvert\); asymptotic or \(\omega\)-connection for large \(\lvert z\rvert\) |
| `bessel_j_nu` / `bessel_y` / `bessel_i` / `bessel_k` | guarded series, Hankel for large \(\lvert z\rvert\); \(I_ν=e^{\mp iπν/2}J_ν(\pm iz)\) chosen by the sign of \(\operatorname{Im} z\) (DLMF 10.27.6); \(K_ν\) via \(H_ν^{(1)}(iz)\) or \(H_ν^{(2)}(-iz)\) (DLMF 10.27.8), value from above on the cut; \(J_ν\)/\(Y_ν\) with \(\operatorname{Re} z<0\) in the Hankel regime continued from \(-z\) (DLMF 10.11.1–2); \(I_ν\)/\(K_ν\) real on \(z>0\) for real \(ν\) |
| `elliptic_k` / `elliptic_e_complete` / `elliptic_f` / `elliptic_e` / `elliptic_pi_complete` / `elliptic_pi` | Carlson in \(\mathbb{C}\); \(m=k^2\), \(x=\sin\varphi\); \(K(1)=+\infty\); \(K\) cut on \([1,+\infty)\) |
| `hypergeom_2f1` | Series / Euler / Pfaff / Kummer; all-real arguments with \(z<1\) use the real algorithm; cut on \([1,+\infty)\) in \(z\); non-positive integer \(c\) → NaN; integer \(c-a-b\) with \(z\) near 1: logarithmic \(1-z\) connection (DLMF 15.8.10); near-integer \(c-a-b\): guard bits |
| Other specials | not yet; backlog (software limbs, principal branches) |

No `expr!` for complexes — use `cexpr!`. Serde: struct `{ "re", "im" }` of decimal strings.

---

## 21. `Ball` and `ziv_round`

**`Ball`:** enclosure `mid ± rad` (`rad` stored non-negative).

| Method | |
| --- | --- |
| `new(mid, rad)` | |
| `mid` / `rad` | |
| `add` / `mul` | interval arithmetic with an extra rounding ulp in the radius |
| `exp` / `sin` / `cos` / `ln` / `sqrt` / `erf` / `bessel_j0` / `bessel_j1` | Lipschitz (or \(\lvert e^m\rvert(e^r-1)\)) plus `BALL_TRANSCENDENTAL_ERROR_TERMS` ulps |
| `contains(x, p)` | `x` in `[mid−rad, mid+rad]`; NaN/Inf never contained |

**`ComplexBall`:** disk `mid` (an `ExactComplex`) with radius `rad`.

| Method | |
| --- | --- |
| `new(mid, rad)` / `mid` / `rad` | |
| `add` / `mul` | disk arithmetic plus `BALL_TRANSCENDENTAL_ERROR_TERMS` slack |
| `exp` / `ln` / `sin` / `cos` | Lipschitz on the disk; `ln` requires the disk to exclude \(0\) |
| `contains(z, p)` | \(\lvert z-\mathrm{mid}\rvert\le\mathrm{rad}\) |

**`ziv_round(p, rm, compute)`:** call `compute(working_p)` and `try_set_precision` until the rounding is unique or `MAX_PREC_RETRY` is exhausted (then NaN / `PrecisionRetryExhausted`).

**`ziv_round_vec(p, rm, inputs, compute)`:** lift each input to `p_wrk`, then the same loop. `compute(p_wrk, &[ExactNum])`. Golds: `hypot(3,4)=5`; `atan2(1,1)=π/4` at 256 bits.

---

## 22. `RadixFloat`

Binary kernel plus a **parse/format radix** tag.

| Method | |
| --- | --- |
| `new(value, radix)` | validates 2..=36 |
| `with_radix` | no extra check (for named radices) |
| `value` / `radix` / `into_inner` | |
| `parse(s, radix, p, rm, cc)` | |
| `format(rm, cc)` | using the stored radix |
| `Deref` / `DerefMut` | to `ExactNum` |
| `ExactNum::with_radix` | constructor |

---

## 23. `FromExt`

`FromExt<T>::from_ext(v, p, rm, cc)`:

- For types with `From<T> for ExactNum`: convert then `set_precision`.
- For `&str`: `parse` in decimal.

Used by `expr!` to lift variables and literals.

---

## 24. Binary interchange

Network byte order. Inline record is 16 bytes: flag, version, `n_sig`, inexact, `i32` exponent, two `u32` limbs (least-significant first, matching kernel word order). Specials use flags `0x02`–`0x0A`. Mantissas wider than 64 bits use flag `0x10`/`0x11` plus `u32` limbs. Exponents outside `i32` use the wide-exponent records: heap `0x12`/`0x13` (the heap header, then the exponent as an 8-byte `i64`, then the limbs; encodes every finite value), and inline `0x0C`/`0x0D` (flag, version, `n_u32 << 1 | inexact`, 8-byte exponent, top 40 mantissa bits). A full 64-bit mantissa next to a 63-bit exponent cannot fit 16 bytes, so `to_inline_bytes` returns `InvalidArgument` for it (a format limit, nothing is allocated), as for a mantissa wider than `BINARY_INLINE_MANT_BITS`; `to_bytes` always succeeds. Each value has one encoding: a wide record with an exponent that fits `i32` is rejected. Arrays use flag `0x20` and a shape/`p` header.

---

## 25. Serde (`serde` feature)

- **`ExactNum`:** `"<Display>@p=<bits>"`. JSON integers use `DEFAULT_P`. Rehydration parses at the stored bit count.
- **`ExactComplex`:** `re` / `im` encoded as above.
- **`ExactRational`:** `num` / `den` encoded strings.
- **`ExactInt`:** signed decimal.
- **`ExactNumArray`:** `shape`, `data`, `p`, `rm`. Shape product must equal `data.len()`.
- **`Ieee32Array` / `Ieee64Array`:** integer IEEE bit patterns (not hardware JSON floats).
- **`Ball`:** `mid` / `rad` encoded strings.

---

## 26. Random (`random` feature)

| Item | |
| --- | --- |
| `DEFAULT_RANDOM_SEED` | `0x5EED_CAFE_BADC_0D00` |
| `random_seed()` | current seed |
| `reseed_random(seed)` | identical sequences after the same seed |
| `seeded_random::<T>()` | draw from the crate RNG |
| `ExactNum::random_normal` | random normalized mantissa in an exponent range (testing) |
| `ExactNum::random_uniform` / `random_gaussian` / `random_exponential` | `[a,b]`; Box–Muller; inverse-CDF exponential |
| `RandomDist` / `ExactNumArray::random_fill` | `Uniform` / `Normal` / `Exponential` |
| `ZENITH_TEST_SEED` | env override for tests / replay |

Unit tests default to the deterministic seed. Without reseeding, non-test `random` feature uses OS entropy.

---

## 27. Implementation notes (not extra public functions)

The kernel uses integer add/mul (schoolbook, Karatsuba/Toom, FFT at large sizes), Newton division, series and argument reduction for elementary/special functions, and a progressive constant cache. None of those algorithms are separate public types.

MPFR/`rug` appear only in **tests** (`mpfr-tests`), not as the evaluation engine.

---

## 28. What is not in this crate

These are load-bearing product choices, not a backlog:

- Hardware binary interchange types or converters (including a feature-gated module). Callers or a separate crate pack bits from `frexp` / `ilogb`.
- Using `expr!` for complex values (that macro is real-valued). Complex expressions are `cexpr!`.
- Symbolic CAS, formula rewriting, or host-application IR
- Remainder as a Rust `%` operator on `ExactNum`
- `Hash` / total order including NaN
- Assigning operators (`+=` …)

Callers choose precision `p` and rounding; this crate supplies the mechanism, not per-domain “formula class” policies.
