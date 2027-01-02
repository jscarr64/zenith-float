# zenith-float Capability Reference

**Version:** 2.0.0  
**Date:** 2026-10-14  
**License:** MIT OR Apache-2.0  
**Status:** Public crate  

This document states exactly what `zenith-float` provides, what it does not provide, and what the named constants and caps mean in practice. Signatures are rustdoc. Patches: `CONTRIBUTING.md`.

A row marked ✅ is backed by a unit test or MPFR oracle gold. A row marked 🟡 has a named bound or condition; read the notes. Every `NaN` return has an associated `Error`; no operation silently discards a failure.

---

## How to read this document

| Symbol | Meaning |
| --- | --- |
| ✅ | Implemented, tested |
| 🟡 | Partial — named cap, condition, or platform constraint; read the notes |
| ⬜ | Not implemented |
| 🚫 | Explicitly out of scope; will not be added to this crate |

---

## 1. What this crate is

`zenith-float` is an arbitrary-precision software floating-point library. Every calculation uses integer limbs. Hardware floating-point arithmetic is not used. IEEE widths are software types `Ieee32` / `Ieee64` (`u32` / `u64` bits, `from_bits` / `to_bits`). Arbitrary precision is `ExactNum`.

Depend on `zenith-float`, not `zenith-float-num`. The kernel crate is an implementation detail.

---

## 2. Cargo features

| Feature | Default | What it enables |
| --- | --- | --- |
| `std` | yes | `Display`, `LowerExp`, `UpperExp`, `Binary`, `Octal`, `UpperHex`, `LowerHex`, `FromStr`, `std::error::Error` for `Error`, `SharedConsts`, serde when `serde` is also on |
| `random` | no | `ExactNum::random_normal`, `random_seed`, `reseed_random`, `seeded_random`, `DEFAULT_RANDOM_SEED` |
| `serde` | no | `Serialize` / `Deserialize` for `ExactNum` / `ExactComplex` / `ExactRational` / `ExactInt` / arrays / `Ball`; decimal strings carry `@p=`; implies `std` |
| `mpfr-tests` | no | Optional MPFR bit-oracle tests; Linux x86_64 + `rug` only; not a runtime dependency |

`no_std` is supported when a global allocator is available (`default-features = false`). Formatting traits require `std`.

`no_std` is **built and tested**. zenith-float 2.0 is **64-bit only** (P6/P8; Jeff 2026-11-10 "Yes 64 bit only please"): every crate root has `compile_error!` for a target whose pointer width is not 64. `scripts/ci_nostd.sh` builds `zenith-float` and `zenith-float-num` with `--no-default-features` for `x86_64-unknown-none` and `aarch64-unknown-none`, then runs the `nostd-tests` harness, a `#![no_std]` crate (core + alloc only) with 77 mpmath reference cases, as a `#![no_std]`/`#![no_main]` binary on x86_64 Linux that links only libc. It passes 77/77. The former 32-bit runs (bare-metal `thumbv7em-none-eabihf` under QEMU, i686, wasm32) were dropped. There is no separate `alloc` feature: `alloc` is always required.

---

## 3. Numeric model

| Item | Value |
| --- | --- |
| `Word` | `u64` (64-bit targets only) |
| `WORD_BIT_SIZE` | 64 |
| `INLINE_WORDS` | `DEFAULT_P / WORD_BIT_SIZE` (2) — mantissas of ≤ 128 bits live on the stack |
| `EXPONENT_MAX` | `2^62 − 1` on every target |
| `EXPONENT_MIN` | `−(2^62 − 1)` on every target |
| Default operator precision | 128 bits, `ToEven` — used by `+` `−` `×` `÷` operator traits only |
| `MAX_PREC_RETRY` | `256` — extra word-sized retry steps beyond `p` for correct-rounding loops |
| `FFT_MAX_POINTS` | `65536` — default max length of `fft` / `ifft` (was `4096`); longer → `None`; per call: `fft_with_max_points` / `ifft_with_max_points` |
| `POLY_COMPANION_CLOSED_DEG` | `2` — `ExactNumPoly::roots_real` closed-form companion eigenvalues; higher degree → `None` |
| `ORTHOPOLY_N_MAX` | `256` — max degree for Hermite / Laguerre / Chebyshev T,U / Gegenbauer / Jacobi \(P_n^{(\alpha,\beta)}\); larger `n` → `NaN` |
| `ROOT_MAX_ITER` | `256` — cap on bisection / Newton / Brent / Illinois steps |
| `ROOT_DEFAULT_TOL` | `−256` — default absolute tolerance exponent (`2^{ROOT_DEFAULT_TOL}`) |
| `ode_min_step(p)` | `2^{-p}` — minimum representable RK45 step at the working precision |
| `DSP_MAX_POINTS` | `16384` — default max real length for `dct`/`idct`/`dst`/`idst` and windows (was `2048`; `2N`-point FFT sized by this cap); per call: `*_with_max_points` |
| `IEEE_SIMD_LANE_WIDTH` | `4` — `u32` lanes per integer SIMD vector; binary64 uses 2 `u64` lanes |
| `BINARY_INLINE_LEN` | `16` — stack record: flags, version, `n_sig`, inexact, `i32` exponent BE, two `u32` limbs BE; `\|exponent\| ≥ 2^31` uses the wide-exponent records `0x0C`/`0x0D` (inline, top 40 mantissa bits) and `0x12`/`0x13` (heap, 8-byte exponent) |
| `BINARY_INLINE_MANT_BITS` | `64` — max mantissa bits for [`ExactNum::to_inline_bytes`]; wider (or `|exponent| ≥ 2^31` with more than `BINARY_INLINE_WIDE_MANT_BITS` = 40 significant bits) → `InvalidArgument` (format limit); `to_bytes` encodes every finite value |
| `BINARY_FORMAT_VERSION` | `1` — first version byte of every record |
| `BINARY_MAX_U32` | `65536` — max `u32` limbs in a heap record |
| `BINARY_MAX_ELEMS` | `1048576` — max array elements in `from_bytes` |
| `CSV_MAX_ROWS` | `1048576` — max data rows in `from_csv_str` |
| `CSV_MAX_COLS` | `4096` — max columns in one CSV row |
| `PROPTEST_CASES` | `1000` — cases per property in `tests/proptest_props.rs` |
| `POLLARD_RHO_ITER_MAX` | `1048576` — `f` evaluations per `c` in Brent Pollard ρ |

**Special values:** `+Inf`, `−Inf`, `NaN` (with optional `Error`), subnormals at `EXPONENT_MIN`. Public sentinels: `INF_POS`, `INF_NEG`, `NAN`.

**Precision rounding:** requested bit count is always rounded up to the next word boundary. Asking for 1 bit gives 64 bits on a 64-bit target.

---

## 4. Rounding modes

| Mode | Meaning |
| --- | --- |
| `None` | Skip the final round; extra bits may remain |
| `Up` | Toward +∞ |
| `Down` | Toward −∞ |
| `ToZero` | Toward zero |
| `FromZero` | Away from zero |
| `ToEven` | Nearest, ties to even (recommended default) |
| `ToOdd` | Nearest, ties to odd (not the sticky "round-to-odd" of algorithm papers; 17/16 at `p = 4` is 1.000 under `ToEven`, 1.001 under `ToOdd`) |

Use `RoundingMode::None` for intermediate steps; round once at the end with `set_precision`. That is the practical rule for any multi-step computation.

---

## 5. Error handling

| Variant | Typical result |
| --- | --- |
| `ExponentOverflow(Sign)` | `±Inf` |
| `DivisionByZero` | `NaN` |
| `InvalidArgument` | `NaN` |
| `PrecisionRetryExhausted` | `NaN` — Ziv budget, not a domain error |
| `MemoryAllocation` | `NaN` |

`ExactNum::err()` returns `Option<Error>` on `NaN`. `Error` implements `Display`; with `std` it implements `std::error::Error`. `From<TryReserveError>` and `From<LayoutError>` convert to `MemoryAllocation`.

No operation panics on a numeric domain error. `lu_decomp` / `qr_decomp` / `svd_decomp` return `None` when a workspace `try_reserve_exact` fails. Panics are possible only when the allocator itself panics.

---

## 6. Arithmetic

| Operation | Status | Notes |
| --- | --- | --- |
| `add` / `sub` / `mul` / `div` | ✅ | Explicit `(p, rm)` |
| `add_full_prec` / `sub_full_prec` / `mul_full_prec` | ✅ | No precision reduction; exact when finite values fit |
| `fma` / `mul_add` | ✅ | Fused `a*b+c`; one final round; full-width product when magnitudes overlap |
| `rem` | ✅ | fmod-style; no `p` / `rm` |
| `reciprocal` | ✅ | Schoolbook (< 3 words); Newton (≥ 3 words) |
| `powi` | ✅ | `usize` exponent; binary exponentiation |
| `powsi` | ✅ | `isize` exponent |
| `pow` | ✅ | Arbitrary `ExactNum` exponent; needs `Consts` |
| `two_sum` / `two_product` | ✅ | `(hi, lo)`; `p` / `rm` round `hi` only; `hi + lo` equals the exact result |
| `fused_sum` / `fused_dot` | ✅ | Extra-precision accumulation; one final round |
| `polyval` | ✅ | Horner; `coeffs[0]` is the constant term (lowest degree first) |
| `+=` / `-=` / `*=` / `/=` operator traits | 🚫 | Not provided; use named methods with explicit `p` and `rm` |
| `%` operator trait | 🚫 | Use `rem` method or `expr!` `%` |
| `Hash` / total `Ord` including `NaN` | 🚫 | `NaN` makes these semantically wrong |

**Operator traits** (`Add`, `Sub`, `Mul`, `Div`) exist for all combinations of `ExactNum` and `&ExactNum` at **128 bits, `ToEven`**. Use named methods for any other precision or rounding mode.

---

## 7. Comparison, clamp, sign

| Method | Notes |
| --- | --- |
| `cmp` | `Option<SignedWord>` — `None` if either is NaN |
| `abs_cmp` | Compare absolute values |
| `min` / `max` / `clamp` | |
| `signum` | −1, 0, or +1 as `ExactNum` |
| `abs` | |
| `copysign` | Sign of `sign`, magnitude of `self` |
| `next_after` | Next representable value toward `toward` at precision `p` |

---

## 8. Exponent and mantissa

| Method | Notes |
| --- | --- |
| `exponent` | `Option<Exponent>` |
| `precision` | `Option<usize>` mantissa bit length |
| `sign` | `Option<Sign>` |
| `frexp` | `(significand in [0.5, 1), exponent)` — method only, not an `expr!` leaf |
| `ldexp` / `scalb` | `self × 2^n` |
| `logb` | `floor(log2(\|self\|))` as `ExactNum` |
| `ilogb` | Same as `Option<Exponent>` — method only, not an `expr!` leaf |
| `set_precision` | Round to `p`; `Result<(), Error>` |
| `try_set_precision` | Ziv-style: round only if the rounding is unique given working precision `s` |

---

## 9. Integer / rounding of the value

| Method | Notes |
| --- | --- |
| `int` | Integer part |
| `fract` | Fractional part |
| `ceil` / `floor` | |
| `round` | Round with `n` binary fractional bits and mode `rm` |

---

## 10. Roots, logs, exponentials

All take `(p, rm)`. Those marked `cc` also need a `Consts` cache.

| Method | `expr!` leaf | Notes |
| --- | --- | --- |
| `sqrt` | `sqrt(x)` | |
| `cbrt` | `cbrt(x)` | |
| `nth_root(n, p, rm)` | `root(x, n)` | `n=0` → NaN; `n=2`/`3` delegate to `sqrt`/`cbrt`; even `n` of negative → NaN |
| `ln` / `log2` / `log10` | yes | `cc` |
| `log(base, p, rm, cc)` | `log(x, b)` | `cc` |
| `log1p` | `log1p(x)` | `cc` |
| `exp` / `exp2` / `exp10` | yes | `cc` |
| `expm1` | yes | `cc` |
| `pow` | `pow(b, x)` | `cc` |

---

## 11. Circular and hyperbolic

All take `(p, rm, cc)` except `hypot` (no cache needed).

| Method | `expr!` leaf | Notes |
| --- | --- | --- |
| `sin` / `cos` / `tan` | yes | `rem_pi` reduction internally |
| `sin_cos` | **no** | Paired; shared argument reduction |
| `asin` / `acos` / `atan` | yes | |
| `atan2(y=self, x, …)` | `atan2(y, x)` | |
| `hypot` | `hypot(x, y)` | No cache |
| `rem_pi` | `rem_pi(x)` | Reduces into `(−2π, 2π)` |
| `sinh` / `cosh` / `tanh` | yes | |
| `sinh_cosh` | **no** | Paired |
| `asinh` / `acosh` / `atanh` | yes | Large `\|x\|` adds `2\|e\|` extra bits |

---

## 12. Special functions

| Method | `expr!` leaf | Notes |
| --- | --- | --- |
| `erf` / `erfc` | yes | MPFR 1-ULP; mpmath sweep \(\lvert x\rvert\le30\) at 64–1024 bits (fixed in 1.0.5: 1.0.2–1.0.4 were wrong for \(\lvert x\rvert\ge4\)). Rustdoc `# Precision` on every row in this table |
| `gamma` | yes | Poles at non-positive integers → NaN |
| `ln_gamma` | yes | Positive `self` only |
| `digamma` | yes | Reflection for \(z<0\); poles at non-positive integers → NaN |
| `gammainc` | `gammainc(s, x)` | Lower \(\gamma(s,x)\); \(s>0\), \(x\ge 0\) |
| `gammainc_upper` | `gammainc_upper(s, x)` | Upper \(\Gamma(s,x)=\Gamma(s)-\gamma(s,x)\) |
| `ei` | yes | Cauchy PV for \(x<0\); \(x=0\) is a pole |
| `si` | yes | Odd; series or auxiliary \(f,g\). \(+\infty\to\pi/2\) |
| `ci` | yes | `self > 0`; series or auxiliary \(f,g\). \(+\infty\to 0\) |
| `li` | yes | `self > 0`, `self ≠ 1`; `Ei(ln self)` |
| `fresnel_s` / `fresnel_c` | yes | Odd; series or auxiliary \(f,g\). \(\pm\infty\to\pm 1/2\) |
| `ai` / `bi` / `ai_prime` / `bi_prime` | `ai`, `bi` | Series for \(\lvert x\rvert<\texttt{AIRY\_SERIES\_THRESHOLD}\); asymptotic otherwise. `ai_prime`/`bi_prime` are methods only |
| `bessel_j(n, p, rm, cc)` | `bessel_j(x, n)` | Integer order; Miller recurrence for large \(n\); \(J_n(0)=\delta_{n0}\) |
| `bessel_j_nu` / `bessel_y` / `bessel_i` / `bessel_k` | `bessel_j_nu(x, ν)` etc. | Real order. \(K\): \(x>0\). \(J\)/\(Y\): series, or Hankel (DLMF 10.17) when \(\lvert x\rvert\ge\max(16,0.35(p+112))\) and \(\lvert\nu\rvert^2<2\lvert x\rvert\) (also when the series guard would exceed `BESSEL_GUARD_MAX`). \(Y\): \(x>0\). |
| Scorer / Kelvin / Struve / Anger–Weber | `scorer_gi`, `kelvin_ber`, `struve_h(x,ν)`, … | SoftFloat catalog; Kelvin via complex \(J,K\); Anger integer order = Bessel \(J\) |
| Clausen / Barnes \(G\) / ζ / polygamma | `clausen_cl2`, `barnes_g`, `riemann_zeta`, `hurwitz_zeta`, `polygamma` | \(\mathrm{Cl}_2\) and \(\mathrm{Cl}_3\) by the Bernoulli series on \((-\pi,\pi]\); \(\zeta(0)=-1/2\), \(\zeta(-1)=-1/12\), and integer \(s\ge 2\); the pole \(s=1\) is `+Inf`, exact (POLE-08, divideByZero); the trivial zeros \(\zeta(-2k)=+0\) (\(k\ge 1\)); other real \(s\) (negative odd integers \(s\le -3\) and non-integers) are values; \(\psi^{(0)}=\) digamma |
| Inverse Jacobi / \(pFq\) / Lambert \(W\) / \(\mathrm{Li}_n\) | `jacobi_arcsn`, `hypergeom_1f1`, `lambert_w0`, `polylog` | `arcsn=F`; series \(pFq\); \(W_0\) on \([-1/e,\infty)\); \(\mathrm{Li}_n\) for \(\lvert x\rvert\le 1\) |
| Meijer \(G\) / Fox \(H\) / Heun | `meijer_g`, `fox_h`, `heun_g`, `heun_c` | Residue \(G\) (DLMF 16.17); coincident poles use the hypercomb limit (two shifts must agree). Fox \(H\) via \(G\), a Gauss lift of exact fractions that fit in memory, or the Mellin–Barnes residue series at the exact scales (no slack identification). Local Heun DLMF 31.3 and confluent DLMF 31.12.1: series in the disk, Taylor continuation elsewhere on the real component that contains 0 (correctly rounded: ball enclosure, Ziv). A singular point on that segment is `NaN(InvalidArgument)`. Not `expr!` leaves. |
| `elliptic_k` / `elliptic_e_complete` | `elliptic_k` / `elliptic_e` | Complete; \(m=k^2\); \(K(1)=+\infty\); \(K(m>1)\) is `NaN(InvalidArgument)` (complex there); \(E\) for \(m\le 1\) |
| `elliptic_f` / `elliptic_e` | `elliptic_f` / `elliptic_e_inc` | Incomplete. The first argument is \(x=\sin\varphi\), **not** the amplitude \(\varphi\). \(\lvert x\rvert\le 1\); a larger value, including an angle past \(\pi/2\), is `NaN(InvalidArgument)`. \(\varphi\in[-\pi/2,\pi/2]\) is recovered as \(\operatorname{elliptic\_f}(\sin\varphi, m)=F(\varphi\mid m)\). The function is odd in \(x\). The second argument is the parameter \(m=k^2\), **not** the modulus \(k\). For the angle, use `elliptic_f_phi` / `elliptic_e_phi`. |
| `elliptic_f_phi` / `elliptic_e_phi` / `elliptic_pi_phi` | `elliptic_f_phi(phi, m)` | Amplitude \(\varphi\), **not** \(\sin\varphi\). `elliptic_f`, `elliptic_e`, and `elliptic_pi` still take \(\sin\varphi\). Any real \(\varphi=r+k\pi\) with \(\lvert r\rvert\le\pi/2\), reduced in extended precision, then \(F(\varphi\mid m)=F(r\mid m)+2k\,K(m)\) (the same shift for \(E\) and \(\Pi\)). Odd in \(\varphi\). \(\varphi=\pm\pi/2\) is \(\pm K\), \(\pm E\), \(\pm\Pi\). \(m>1\) is `NaN(InvalidArgument)` when the integrand is not real on the path. \(n=1\) is `NaN(InvalidArgument)` at the poles \(\sin^2 t=1\). An infinity argument is `NaN(InvalidArgument)`. |
| `elliptic_pi_complete` / `elliptic_pi` | `elliptic_pi` / `elliptic_pi_inc` | Complete: characteristic \(n<1\), parameter \(m=k^2<1\). Incomplete: `self` is \(n\), the middle argument is \(x=\sin\varphi\) (not \(\varphi\)), and \(m=k^2\) (not \(k\)). \(\lvert x\rvert>1\) is `NaN(InvalidArgument)`. For the angle, use `elliptic_pi_phi`. |
| `carlson_rf` / `carlson_rd` / `carlson_rj` / `carlson_rc` | `carlson_rf(x,y,z)` etc. | Carlson symmetric integrals, `self = x`, correctly rounded (Ziv). RF/RJ: `x, y, z >= 0` with at most one zero; RD: `x, y >= 0` not both zero and distinguished `z > 0`; RJ: `pv > 0`; RC: `x >= 0`, `y != 0`, with `y < 0` the real principal-value branch `sqrt(x/(x-y)) * RC(x-y,-y)` matching `Ball::carlson_rc` (including `RC(0, y<0) = 0`, where mpmath gives the complex value). `-0` is zero; any infinity is `NaN(InvalidArgument)`; a NaN argument keeps its tag. Exact power-of-four homogeneity scaling; an exponent spread wide enough to underflow a nonzero argument under that normalization is refused (`ExponentOverflow`), never silently dropped. Golds: 875 mpmath `elliprf`/`elliprd`/`elliprj`/`elliprc` rows, limb-exact; mutants D301-D327. |
| `wigner_3j` / `clebsch_gordan` / `wigner_6j` | `ExactNum::wigner_3j([2j1,2j2,2j3],[2m1,2m2,2m3],p,rm)` etc. | Wigner 3j, Clebsch-Gordan (Condon-Shortley) and Wigner 6j coefficients from doubled quantum numbers (`i64`; half-integers exact, discrete inputs never balls). Invalid pairs (negative `2j`, `|2m| > 2j`, `2j - 2m` odd) are `NaN(InvalidArgument)`; selection-rule violations (m-sum, triangle, triad parity) are exact `0`, decided before the resource bound so they answer at any magnitude. The value is the exact Racah form `sign * sqrt(num/den)` with prime-exponent factorials (Legendre exponents, common-denominator sum, no gcd or big division), correctly rounded in every mode by exact square and midpoint comparisons; factorial arguments or Racah sum width above 4096 are `NaN(MemoryAllocation)`. `Ball::wigner_3j`/`clebsch_gordan`/`wigner_6j` enclose by directed exact evaluation at `prec` (bracket at most 1 ulp; invalid is `Domain` under both policies, the substrate bound is `Resource`). No `expr!` leaves: the arguments are discrete arrays, not scalar expressions. Golds: 1584 sympy exact rows, limb-exact; mutants D328-D357. |
| `spherical_harmonic_y` | `ExactComplex::spherical_harmonic_y(l,m,&theta,&phi,p,rm,&mut cc)` | Spherical harmonic `Y_l^m(theta, phi)`, physics convention `sqrt((2l+1)/(4pi) * (l-m)!/(l+m)!) P_l^m(cos theta) e^(i m phi)`, Condon-Shortley phase inside `P_l^m` (as `assoc_legendre_p`), orthonormal on the sphere. Signed `m` with `|m| <= l`; `Y_l^(-m) = (-1)^m conj(Y_l^m)` by construction. Finite real angles through the periodic extension of the formula; the pole factor enters as `|sin theta|^|m|` from `sin theta` directly, so accuracy near the poles is relative to the tiny value there. `|m| > l` or a non-finite angle is `NaN(InvalidArgument)` in both parts (a NaN angle keeps its tag); `l` above `ORTHOPOLY_N_MAX` (256) is `NaN(MemoryAllocation)`. Working-precision composition at `p + 128` bits (normalization as exact small-integer divisions under one square root, associated Legendre recurrence, exact `m * phi` phase), 32 lost bits, no correct-rounding claim. `CBall::spherical_harmonic_y(l,m,&theta,&phi,prec,&policy)` encloses over ball angles by ball recurrence, a directed-rounding pi bracket and the trigonometric hulls (all-reals angles answer; invalid `l`/`m` is `Domain` under both policies, the cap is `Resource`). No `expr!` leaf. Golds: 619 mpmath `spherharm` rows (fast 220, deep 399); mutants D358-D389. |
| `wright_omega` | `wright_omega(x)`, `ExactComplex::wright_omega(p,rm,&mut cc)` | Wright omega `omega(z)`, the solution of `omega + Log omega = z` with the principal logarithm, equivalently `W_k(e^z)` for `k = ceil((Im z - pi)/(2 pi))` away from the cuts `Im z = +-pi`, `Re z <= -1` (branch points `-1 +- i pi`; no cut across `Im z = +-pi` for `Re z > -1`). Real restriction `omega(x) = W_0(e^x) > 0`, strictly increasing; `omega(1) = 1` exactly. NaN keeps its tag; an infinite part is `NaN(InvalidArgument)` in both parts. Damped Halley iteration from a region-split guess (the `W_{-1}` sheet just outside a cut, `e^z` in the central strip, `z - Log z` elsewhere) at `p + 160` bits, guard growing near the branch points, 32 lost bits, no correct-rounding claim. `Ball::wright_omega(prec,&policy)` encloses by inflated endpoint evaluation (all-reals input: `Domain` under `Strict`, all reals under `Clip`); `CBall::wright_omega(prec,&policy)` delegates exact-real inputs and otherwise certifies by the Krawczyk interval-Newton operator (cut-straddling rectangle: `Domain`/`all complex` by policy; uncertifiable wide rectangles answer all complex). Generalized Lambert and polylog multi-valued branch continuation (the rest of R087) are deferred. Golds: 359 mpmath `lambertw` rows through `W_k(e^z)` (fast 128, deep 231); mutants D390-D425. |
| `q_pochhammer` / `q_factorial` / `gaussian_binomial` | `q_pochhammer(a,q,n)`, `q_factorial(q,n)`, `gaussian_binomial(q,n,k)` | q-analogues (survey R122/R123): `(a; q)_n = prod_{i=0}^{n-1} (1 - a q^i)`, `[n]_q!` from q-numbers `[k]_q = 1 + q + ... + q^{k-1}` (defining sum, so `q` near `1` does not cancel and `q = 1` is `n!`), Gaussian binomial `C(n, k)_q` by the Pascal recurrence with the `k <= n/2` symmetry cut, never the q-Pochhammer ratio (roots of unity answer the polynomial value where the ratio is `0/0`, e.g. `C(4,2)_{-1} = 2`). Counts exact `u64`; constant cases exact at any magnitude before the caps (4096 factors / `n` 1024, past which `NaN(MemoryAllocation)`); NaN keeps its tag, infinite non-constant argument `NaN(InvalidArgument)`. Working-precision at `p + 128` bits, 32 lost bits. `Ball::q_pochhammer`/`q_factorial`/`gaussian_binomial` enclose by composition at `prec + 64` capped at the ceiling (no domain restriction, both policies agree; all-reals encloses to all reals outside the constant cases). q-Zeilberger (symbolic creative telescoping, the rest of R122) deferred. Golds: 264 mpmath `qp`/`qfac` rows (fast 96, deep 168), Gaussian cross-checked against the q-Pochhammer ratio; mutants D426-D455. |
| `cubic_spline_eval` / `cubic_spline_derivative` / `lagrange_eval` / `linear_interp` / `nearest_interp` | `cubic_spline_eval(xs,ys,boundary,x,p,rm)`, `lagrange_eval(xs,ys,x,p,rm)`, `linear_interp(xs,ys,x,p,rm)`, `nearest_interp(xs,ys,x,p,rm)` | Spline and general interpolation (survey R230/C197): cubic spline under `SplineBoundary::{Natural,Clamped,NotAKnot}` (Thomas elimination, boundary folded into the end rows; not-a-knot needs four points), barycentric Lagrange, piecewise linear, nearest-neighbour (tie to the lower index). Finite strictly increasing knots; NaN keeps its tag, bad data `NaN(InvalidArgument)`, caps 4096 points / 1024 Lagrange past which `NaN(MemoryAllocation)`; end pieces extrapolate, nearest clamps. Working-precision at `p + 128` bits, 32 lost bits. `zenith_float_bound::interp::{cubic_spline_eval,cubic_spline_derivative,lagrange_eval,linear_interp,nearest_interp}` enclose over exact knots with ball values/slopes/point by composition at `prec + 64` capped at the ceiling (no domain restriction, both policies agree; a ball `x` straddling knots is clipped per segment and hulled, all-reals `x` answers all reals except nearest, which hulls the values). Deferred: Pade (R188/C208), minimax/least squares (C208), numerical differentiation/Richardson/AD (C198/R346/W14). No `expr!` leaves. Golds: 264 exact-rational rows (fast 96, deep 168), spline second derivatives from the full system in the generator, independent of the Thomas folding; mutants D456-D492. |
| `tensor_gauss_legendre` / `simplex_triangle` / `simplex_tetrahedron` / `adaptive_simpson_2d` / `smolyak_gauss_legendre` | `tensor_gauss_legendre(f,bounds,orders,p,rm,cc)`, `simplex_triangle(f,vertices,degree,p,rm,cc)`, `adaptive_simpson_2d(f,bounds,opts,p,rm,cc)`, `smolyak_gauss_legendre(f,bounds,level,p,rm,cc)` | Cubature / sparse grids (survey R227/R228/R421): tensor Gauss-Legendre over a box (dim 1-16, order 1-256/dim, 2^20 points), simplex triangle degrees 1/2/3/5 and tetrahedron 1/2/3 (barycentric orbits, absolute determinant), adaptive Simpson 2D (Richardson estimate, directional bisection), Smolyak Gauss-Legendre combination (exact total degree `2*level-1`, level-difference estimate, infinite at level 1). Estimates are not bounds. Reversed bounds flip signs; degenerate boxes/simplices answer zero. Working-precision, no correct-rounding claim. `zenith_float_bound::cubature::integrate_box` encloses by adaptive interval subdivision (first-order baseline) and `integrate_box_boole` by tensor Boole with caller per-dimension sixth-derivative bounds (remainder `sum_i M_i H_i^7 prod_{j!=i} H_j / 1935360`); a ball Gauss/Smolyak rounding-only radius would be false tightness and is not offered. Deferred: Monte Carlo, nested Clenshaw-Curtis Smolyak, triangle degree 4+, adaptive past 2D, infinite boxes. Golds: 240 independent mpmath rows (fixed rules pin the rule value, adaptive rows the true integral); mutants D493-D532. |
| `jacobi_am` / `jacobi_sn` / `jacobi_cn` / `jacobi_dn` / `jacobi_cd` / `jacobi_ns` / `jacobi_nc` / `jacobi_nd` / `jacobi_sc` / `jacobi_sd` / `jacobi_cs` / `jacobi_ds` / `jacobi_dc` | yes | Real \(m=k^2\in[0,1]\); \(m=0\) trig; \(m=1\) hyperbolic; AGM otherwise. Period reduction uses \(K\) only when \(\lvert u\rvert\ge\pi\) (avoids nested Ziv). Zero denominator → NaN. Inverse of `jacobi_sn` is `elliptic_f`. Golds: `sn(0)=0`; `sn(u\|0)=\sin u`; `sn(u\|1)=\tanh u`; `sn^2+cn^2=1`; `dn^2+m\,sn^2=1`; `sn(K/2)`; `sn(u+4K)=sn(u)`; \(\partial_u sn=cn\,dn\); `ns·sn=1`; `F(sn(u\|m)\|m)=u` |
| `legendre_p` / `assoc_legendre_p` | `legendre_p(x, n)` / `legendre_p_assoc(x, n, m)` | Integer \(n\); recurrence at \(p+O(n)\) bits; Condon–Shortley |
| `hypergeom_2f1` | `hypergeom_2f1(a,b,c,z)` | Series for \(\lvert z\rvert\le 1/2\); Pfaff for \(z<-1/2\); \(z\to 1-z\) connection (DLMF 15.8.4, log case A&S 15.3.10–11) for \(1/2<z<1\); Gauss at \(z=1\) when \(c-a-b>0\); \(z>1\) → NaN; cancellation measured and re-evaluated with guard bits |
| `betainc` | `betainc(a,b,x)` | Regularized \(I_x(a,b)\); \(a>0\), \(b>0\), \(x\in[0,1]\); continued fraction (DLMF 8.17.22) |
| `normal_pdf` / `normal_cdf` | `normal_pdf(x,μ,σ)` | \(\varphi\); \(\Phi=\operatorname{erfc}(-z/\sqrt{2})/2\) (full relative accuracy in the lower tail); \(\sigma>0\). \(\varphi(0,0,1)=1/\sqrt{2\pi}\); \(\Phi(0,0,1)=1/2\) |
| `gamma_pdf` / `gamma_cdf` / `beta_pdf` / `beta_cdf` | yes | Gamma scale \(\beta\); CDFs regularized lower gamma (upper tail past \(\alpha+1\)) and \(I_x(\alpha,\beta)\). \(\mathrm{gamma\_pdf}(1,1,1)=e^{-1}\) |
| `poisson_pmf` / `poisson_cdf` / `binomial_pmf` / `binomial_cdf` | yes | PMF support non-negative integer \(k\); CDFs step functions in real \(x\). \(\mathrm{poisson}(0,1)=e^{-1}\) |
| `chi_squared_pdf` / `chi_squared_cdf` / `student_t_pdf` / `student_t_cdf` | yes | Regularized lower gamma; \(t\) density via \(\Gamma\), CDF via incomplete beta. \(\chi^2_2(2\ln 20)=19/20\) |
| `exponential_pdf` / `exponential_cdf` / `uniform_pdf` / `uniform_cdf` | yes | Exponential rate \(\lambda\), CDF via `-expm1(-λx)`; uniform on \(\[a,b\]\) |
| `f_pdf` / `f_cdf` | yes | F distribution, \(d_1,d_2>0\); CDF via regularized incomplete beta, complement tail past \(d_1x>d_2\). \(\mathrm{f\_cdf}(1,2,2)=1/2\) |
| `weibull_pdf` / `weibull_cdf` / `lognormal_pdf` / `lognormal_cdf` | yes | Weibull \(k,\lambda>0\), CDF via `-expm1(-(x/lambda)^k)`; log-normal CDF via erfc form. \(\mathrm{weibull\_cdf}(1,1,1)=1-e^{-1}\) |
| `cauchy_pdf` / `cauchy_cdf` / `laplace_pdf` / `laplace_cdf` / `logistic_pdf` / `logistic_cdf` | yes | Location/scale; tail-stable CDF forms. \(\mathrm{cauchy\_cdf}(1,0,1)=3/4\) |
| `pareto_pdf` / `pareto_cdf` / `rayleigh_pdf` / `rayleigh_cdf` | yes | Pareto type I support \(x\ge x_m\); Rayleigh \(\sigma>0\). \(\mathrm{pareto\_cdf}(2,1,2)=3/4\) |
| `uniform_quantile` / `exponential_quantile` / `weibull_quantile` / `rayleigh_quantile` / `pareto_quantile` / `logistic_quantile` / `laplace_quantile` / `cauchy_quantile` | yes | Elementary inverse CDFs, `q` first. \(\mathrm{cauchy\_quantile}(3/4,0,1)=1\), \(\mathrm{pareto\_quantile}(1/2,2,1)=4\) |
| `normal_quantile` / `lognormal_quantile` / `gamma_quantile` / `chi_squared_quantile` / `beta_quantile` / `student_t_quantile` / `f_quantile` | yes | Inverse-special inverse CDFs, `q` first; small-tail Newton on `erfc` / regularized gamma / regularized beta at `p + 128`. \(\mathrm{student\_t\_quantile}(3/4,1)=1\), \(\mathrm{f\_quantile}(1/2,1,1)=1\) |
| `poisson_quantile` / `binomial_quantile` / `geometric_quantile` / `negative_binomial_quantile` / `hypergeometric_quantile` | yes | Discrete inverse CDFs, `q` first; smallest support integer `k` with `CDF(k) >= q`, no interpolation. \(\mathrm{binomial\_quantile}(3/4,2,1/2)=1\), \(\mathrm{geometric\_quantile}(1/2,1/2)=0\) |
| `geometric_pmf` / `geometric_cdf` / `negative_binomial_pmf` / `negative_binomial_cdf` | yes | Failures before first / r-th success, \(r>0\) real. \(\mathrm{geometric\_cdf}(2,1/2)=7/8\) |
| `hypergeometric_pmf` / `hypergeometric_cdf` | yes | Draws without replacement; CDF by PMF recurrence. \(\mathrm{hypergeometric\_cdf}(1,2,3,5)=7/10\) |
| `multivariate_normal_pdf` / `multivariate_normal_log_pdf` | no | Multivariate normal on slices, row-major covariance; private Cholesky + forward solve. Asymmetric/singular covariance is NaN. \(\mathrm{multivariate\_normal\_pdf}((0,0),(0,0),I)=1/(2\pi)\) |
| `dirichlet_pdf` / `dirichlet_log_pdf` | no | Dirichlet on slices; exact-simplex support (components sum to exactly 1 as dyadic values, else 0). \(\mathrm{dirichlet\_pdf}((1/2,1/4,1/4),(1,1,1))=2\) |
| `wishart_pdf` / `wishart_log_pdf` | no | Wishart on slices, row-major matrix and scale matrix, real `nu > n - 1` (scale-`V`, mean `nu·V`); private Cholesky + trace solves, pivoted `LDLᵀ` log-det/classification. Asymmetric/singular scale is NaN; singular `x` by formula limit. \(\mathrm{wishart\_pdf}(I,3,I)=e^{-1}/(4\pi)\) |
| Ball pdf/pmf (bound layer) | no | Twenty univariate densities/masses as `Ball` methods by composition, full enclosure over ball `x`/parameters, `Strict`/`Clip` parameter semantics, exact 0 outside support, all reals at edge singularities. |
| Ball CDFs + incomplete substrate (bound layer) | no | Twenty univariate CDFs as `Ball` methods on a ball incomplete gamma/beta substrate (`gammainc`/`gammainc_upper`/`betainc`, regularized P/Q by directed corner evaluation), full enclosure over ball `x`/parameters, `Strict`/`Clip` parameter semantics, unit hull at bounded boundary straddles, exact 0/1 clear of support. |
| Ball quantiles (bound layer) | no | Twenty univariate quantiles as `Ball` methods on the `q` ball: elementary closed forms by composition, inverse-special by CDF-certified bracket, discrete as exact `k` range; `Strict`/`Clip` parameter and `q` semantics, exact `q` ends/degenerate masses, all reals at an infinite support bound. |
| Ball multivariate pdf/log-pdf (bound layer) | no | Six multivariate densities/log-densities as methods on the `x` container (`BallVec` multivariate normal/Dirichlet, `BallMat` Wishart), full enclosure over ball inputs/parameters, `Strict`/`Clip` parameter semantics with undecided positive-definiteness as a straddle, exact 0 off support, all reals at boundary singularities |

---

## 12b. Software IEEE and arrays

| Item | Status | Notes |
| --- | --- | --- |
| `Ieee32` / `Ieee64` | ✅ | Integer IEEE-754 binary32/binary64; `from_bits` / `to_bits`; add/mul/div/sqrt/FMA |
| `Ieee32Array` / `Ieee64Array` | ✅ | Row-major; elementwise, `sum`/`dot`, software `matmul`; integer SIMD add/sub/mul/div/sqrt/fma; specials via `ExactNum` |
| `ExactNumArray` | ✅ | Shared `p`; row-major elementwise, software `matmul`, `lu_decomp`, `qr_decomp`, `svd_decomp`, `eigen_decomp`, `fft`/`ifft`; `ExactNum` specials; `(2×3)` `sin` matches scalar; shape mismatch → `None` |
| Integer SIMD (IEEE) | ✅ | `u32`/`u64` lanes; SSE2/NEON; `IEEE_SIMD_LANE_WIDTH=4`; add/sub/mul/div/sqrt/fma bit-identical to scalar kernel; 1000-element `Ieee64Array` gold; not an FPU |
| `lu_decomp` / `qr_decomp` | ✅ | Partial-pivot LU; modified Gram–Schmidt QR; singular or failed workspace reserve → `None`; rank-deficient QR → zero \(R_{kk}\) |
| `svd_decomp` | ✅ | Golub–Reinsch; \((U,\Sigma,V^T)\); \(\sigma\) descending; sweeps until the off-diagonals stop shrinking; empty/NaN/Inf → `None` |
| `eigen_decomp` | ✅ | Symmetric QR; \((\Lambda,V)\) with \(\lambda\) descending; sweeps until the off-diagonals stop shrinking; non-symmetric / empty / non-finite → `None` |
| `fft` / `ifft` | ✅ | Radix-2 Cooley–Tukey; `(1,n)`/`(n,1)` real or `(2,n)` complex; unnormalized DFT; `ifft` divides by `n`; `FFT_MAX_POINTS=65536` (per call: `fft_with_max_points`) |
| `ExactRational` | ✅ | `num/den` reduced; `den>0`; `from_i64` / `new`; add/sub/mul/div; `to_exact_num`; `1/3+1/6=1/2`; `2/4=1/2`; `(-3)/(-4)=3/4`; 256-bit `1/3` |
| `ExactInt` | ✅ | Little-endian `Word` limbs; `from_i64`/`u64`/`i128`/`u128`; add/sub/mul; `div_rem`; `gcd`; `pow`; `20!`; `2^100`; `gcd(48,18)=6` |
| `ExactNumPoly` | ✅ | Dense univariate, low-to-high coeffs; `eval`/`add`/`sub`/`mul`/`div_rem`/`gcd`/`compose`/`derivative`/`integral`; `roots_real` through degree `POLY_COMPANION_CLOSED_DEG=2`; `(x²−1)÷(x−1)=(x+1,0)`; `gcd=x−1`; compose; `∂(x³)=3x²`; `±√2` |
| Chebyshev approx | ✅ | `chebyshev_coeffs`/`chebyshev_eval`/`clenshaw`/`chebyshev_error_bound`; Gauss nodes; `exp` on `[-1,1]` 20 terms `<10^{-15}`; Clenshaw `[1,2,3](1/2)=1/2` |
| Splines / interpolation | ✅ | `cubic_spline_eval`/`cubic_spline_derivative` (natural/clamped/not-a-knot), `lagrange_eval`, `linear_interp`, `nearest_interp`; natural spline through `(0,0),(1,1),(2,0)` at `1/2` is `11/16`, derivative `9/8`; clamped/not-a-knot reproduce `x^3-2x+1`; nearest tie to the lower index |
| Cubature / Smolyak | ✅ | `tensor_gauss_legendre`/`simplex_triangle`/`simplex_tetrahedron`/`adaptive_simpson_2d`/`smolyak_gauss_legendre`; tensor `x^3y^3` order 2 is `1/16`, triangle degree 5 `x^4y` is `1/210`, Smolyak level 3 `x^2+y^2+z^2` on `[-1,1]^3` is `8` |
| Orthogonal polys | ✅ | `hermite_he`/`hermite_h`/`laguerre`/`gen_laguerre`/`chebyshev_t`/`chebyshev_u`/`gegenbauer`/`jacobi_p`; `He_4(0)=3`; `L_3(0)=1`; `T_5(\cos(\pi/5))=-1`; `C_2^{(1)}=4x^2-1`; `P_n^{(0,0)}=P_n`; `P_2^{(1,1)}(1/2)=3/16` |
| Quadrature | ✅ | `gauss_legendre`/`tanh_sinh`/`gauss_laguerre`/`gauss_hermite`; \(x^2\) on \([-1,1]\) is \(2/3\); 20-point \(x^{38}\) is \(2/39\); \(1/\sqrt{1-x^2}=\pi\); Laguerre \(x^2=2\) |
| Root finding | ✅ | `bisect`/`newton`/`brent`/`illinois`; `bisect(sin,[3,4])=π`; `newton(x²−2)=√2`; Brent fewer iters than bisection; no sign change → `None` |
| ODE solvers | ✅ | `rk4` / `rk45_adaptive` (Dormand–Prince 5(4)) / `euler`; `y'=-y` RK4 1000-step error `<10^{-12}`; RK45 `atol=10^{-12}`; Euler error shrinks when `h` halves |
| Discrete transforms | ✅ | `dct`/`idct` (type II / III); `dst`/`idst`; `fft_real`/`ifft_real`; `idct(dct(x))=x`; constant → DC only; cosine energy at `k` and `N-k`; Parseval |
| Window functions | ✅ | Symmetric Hann / Hamming / Blackman; Kaiser `I_0`; rectangular. `hann(4)=[0,3/4,3/4,0]`; Hamming ends `0.08`; Kaiser `β=0` is ones |
| Modular `ExactInt` | ✅ | `mod_pow`/`mod_inv`/`miller_rabin`/`pollard_rho`; `2^{100} ≡ 976371285 (mod 10^9+7)`; `3^{-1}≡5 (mod 7)`; `2^{31}−1` prime; `8051=83×97` |
| Hash / HMAC | ✅ | `sha256`/`sha512`/`hmac_sha256`/`constant_time_eq`; empty and `abc` FIPS vectors; RFC 4231 HMAC TC1 |
| Binary interchange | ✅ | `to_inline_bytes` / `write_bytes` / `to_bytes` / `from_bytes`; 16-byte BE inline; heap `u32` limbs; array shape; invalid → `Err` |
| CSV | ✅ | `Ieee64Array` / `ExactNumArray` `to_csv` / `from_csv`; cells are binary64 bit integers or `Display@p=`; empty → `NAN` |
| BLAS / blocked / FFT matmul | ⬜ | Not this crate |

Hardware IEEE arithmetic stays forbidden.

---

## 13. `expr!` macro (real)

`expr!(expression, context)` evaluates a tree of `ExactNum` operations at extra working precision, then rounds **once** to the context precision `p` with rounding mode `rm`.

**Context:** `Context`, or tuples `(p, rm, &mut Consts)` / `(p, rm, &mut Consts, emin, emax)`.

**Working precision:** starts at `p + WORD_BIT_SIZE`. Per-subexpression `errs[]` slots grow when cancellation is detected. `p_wrk = p_rnd + sum(errs)`.

**What `expr!` does not guarantee:**
- Bit-identity with MPFR for composite trees — leaves are 1-ULP oracle tested; composite trees use the cancellation heuristic
- Correct rounding of the entire expression in the IEEE fused sense — only the root is rounded to `p`

**Function leaves (complete list):**

`recip`, `sqrt`, `cbrt`, `root`, `ln`, `log2`, `log10`, `log`, `log1p`, `exp`, `exp2`, `exp10`, `expm1`, `pow`, `rem_pi`, `sin`, `cos`, `tan`, `asin`, `acos`, `atan`, `atan2`, `hypot`, `fma`, `mul_add`, `sinh`, `cosh`, `tanh`, `asinh`, `acosh`, `atanh`, `erf`, `erfc`, `gamma`, `ln_gamma`, `digamma`, `gammainc`, `gammainc_upper`, `ei`, `si`, `ci`, `li`, `fresnel_s`, `fresnel_c`, `ai`, `bi`, `bessel_j`, `bessel_j_nu`, `bessel_y`, `bessel_i`, `bessel_k`, `elliptic_k`, `elliptic_e`, `elliptic_e_inc`, `elliptic_f`, `elliptic_pi`, `elliptic_pi_inc`, `carlson_rf`, `carlson_rd`, `carlson_rj`, `carlson_rc`, `jacobi_am`, `jacobi_sn`, `jacobi_cn`, `jacobi_dn`, `jacobi_cd`, `jacobi_ns`, `jacobi_nc`, `jacobi_nd`, `jacobi_sc`, `jacobi_sd`, `jacobi_cs`, `jacobi_ds`, `jacobi_dc`, `legendre_p`, `legendre_p_assoc`, `hypergeom_2f1`, `betainc`, `normal_pdf`, `normal_cdf`, `gamma_pdf`, `gamma_cdf`, `beta_pdf`, `beta_cdf`, `poisson_pmf`, `poisson_cdf`, `binomial_pmf`, `binomial_cdf`, `chi_squared_pdf`, `chi_squared_cdf`, `student_t_pdf`, `student_t_cdf`, `exponential_pdf`, `exponential_cdf`, `uniform_pdf`, `uniform_cdf`, `f_pdf`, `f_cdf`, `weibull_pdf`, `weibull_cdf`, `lognormal_pdf`, `lognormal_cdf`, `cauchy_pdf`, `cauchy_cdf`, `laplace_pdf`, `laplace_cdf`, `logistic_pdf`, `logistic_cdf`, `pareto_pdf`, `pareto_cdf`, `rayleigh_pdf`, `rayleigh_cdf`, `uniform_quantile`, `exponential_quantile`, `weibull_quantile`, `rayleigh_quantile`, `pareto_quantile`, `logistic_quantile`, `laplace_quantile`, `cauchy_quantile`, `normal_quantile`, `lognormal_quantile`, `gamma_quantile`, `chi_squared_quantile`, `beta_quantile`, `student_t_quantile`, `f_quantile`, `poisson_quantile`, `binomial_quantile`, `geometric_quantile`, `negative_binomial_quantile`, `hypergeometric_quantile`, `geometric_pmf`, `geometric_cdf`, `negative_binomial_pmf`, `negative_binomial_cdf`, `hypergeometric_pmf`, `hypergeometric_cdf`, `ldexp`, `scalb`, `logb`, `scorer_gi`, `scorer_hi`, `kelvin_ber`, `kelvin_bei`, `kelvin_ker`, `kelvin_kei`, `struve_h`, `anger_j`, `weber_e`, `clausen_cl2`, `clausen_cl3`, `barnes_g`, `riemann_zeta`, `hurwitz_zeta`, `lambert_w0`, `lambert_wm1`, `wright_omega`, `q_pochhammer`, `q_factorial`, `gaussian_binomial`, `jacobi_arcsn`, `jacobi_arccn`, `jacobi_arcdn`.

**Named constants in the expression:** `pi`, `e`, `ln_2`, `ln_10`, `sqrt2`, `phi`, `euler_gamma`.

**Not in `expr!`:** `frexp`, `ilogb`, `sin_cos`, `sinh_cosh`, `int`/`fract`/`ceil`/`floor`/`round`, `min`/`max`/`clamp`, `cmp`, `copysign`, `next_after`, `powi`/`powsi`, `abs`/`signum`, parse/format, raw parts, `nth_root` by that name (use `root`). Complex values need `cexpr!`.

**Scoped rounding mode:**

```rust
let down = ctx.with_rounding_mode(RoundingMode::Down, |ctx| expr!(1 / 3, ctx));
```

The previous mode is restored when the closure returns.

---

## 14. `cexpr!` macro (complex)

`cexpr!(expression, context)` is the complex analogue of `expr!`. Same extra-precision loop; cancellation tracked independently on real and imaginary parts via two `errs[]` slots (`complex_cancel_bits` returns `(Option<usize>, Option<usize>)`).

**`I`:** expands to `ExactComplex::i(p_wrk)`. Lowercase `i` remains a variable. Do not name a variable `e` — it is Euler's number in `cexpr!` as in `expr!`.

**Operators:** `+`, `−`, `×`, `/`. No `%`.

**Function leaves (complete list):**

`recip`, `sqrt`, `cbrt`, `root`, `ln`, `log2`, `log10`, `log`, `log1p`, `exp`, `exp2`, `exp10`, `expm1`, `pow`, `sin`, `cos`, `tan`, `asin`, `acos`, `atan`, `hypot`, `fma`, `mul_add`, `sinh`, `cosh`, `tanh`, `asinh`, `acosh`, `atanh`, `abs`, `arg`, `conj`, `ldexp`, `scalb`, `logb`, `erf`, `erfc`, `gamma`, `ln_gamma`, `digamma`, `ei`, `si`, `ci`, `li`, `fresnel_s`, `fresnel_c`, `bessel_j_nu`, `bessel_y`, `bessel_i`, `bessel_k`, `elliptic_k`, `elliptic_e`, `elliptic_e_inc`, `elliptic_f`, `elliptic_pi`, `elliptic_pi_inc`, `hypergeom_2f1`.

**Named constants:** `I`, `pi`, `e`, `ln_2`, `ln_10`, `sqrt2`, `phi`, `euler_gamma` (reals lifted as `x + 0i`).

**Branch cuts (observable, pinned by tests):**

| Family | Cut / range |
| --- | --- |
| `arg` | `atan2(im, re)` in `(−π, π]` |
| `ln`, `log*`, `log1p` | Cut on `(−∞, 0]`; `ln(−1) = iπ` |
| `sqrt`, `cbrt`, `root` | Cut on `(−∞, 0]`; `Re(sqrt) ≥ 0`; `sqrt(−1) = +i` |
| `pow` | `exp(w · ln(z))`; `ln` cut on the base |
| `asin` / `acos` / `atan` / `asinh` / `acosh` / `atanh` | Principal branches |
| `ei` / `si` / `ci` | `Ei` cut on (−∞, 0]; `Si`/`Ci` via `Ei(±iz)`; `Ci(0)` → NaN |
| `li` | `Ei(ln z)`; cut on (−∞, 1]; pole at 1 → NaN |
| `fresnel_s` / `fresnel_c` | via `erf`; entire |
| `bessel_j_nu` / `bessel_i` | entire for integer ν; cut on (−∞, 0] otherwise; on the cut with real ν the principal value is built from the real kernels (exact zero parts) |
| `bessel_y` / `bessel_k` | cut on (−∞, 0] (value from above when Im z = 0); \(z=0\) → NaN |
| `elliptic_k` | cut on \([1,+\infty)\); \(K(1)=+\infty\) |
| `hypergeom_2f1` | cut on \([1,+\infty)\) in \(z\) |
| incomplete \(F,E,\Pi\) | Carlson cuts on \(1-x^2\), \(1-mx^2\), \(1-nx^2\) along \((-\infty,0]\) |

**Trig identity:** `sin(x + iy) = sin(x)cosh(y) + i·cos(x)sinh(y)`. The complex argument is never passed through `rem_pi`.

**Not in `cexpr!`:**

| Leaf | Why |
| --- | --- |
| `%` / `rem_pi` | Remainder and π-reduction are real-valued |
| `atan2` | No standard two-complex analogue; use `arg` |

---

## 15. `exact!` and `fbig!`

Compile-time parse of a string literal into an exact `ExactNum`. `fbig!` is an alias. Both take a decimal string literal.

```rust
let x = exact!("1.25");
let y = fbig!("3.14159");
```

---

## 16. Constants cache (`Consts`)

`Consts::new() -> Result<Self, Error>` — allocates progressive caches for π, e, ln 2, ln 10, √2, φ, and Euler–Mascheroni γ. Extend on demand; never recompute from scratch.

| Method | Constant |
| --- | --- |
| `pi(p, rm)` | π |
| `e(p, rm)` | e |
| `ln_2(p, rm)` | ln 2 |
| `ln_10(p, rm)` | ln 10 |
| `sqrt2(p, rm)` | √2 |
| `phi(p, rm)` | φ = (1 + √5) / 2 |
| `euler_gamma(p, rm)` | Euler–Mascheroni γ |
| `cache_info()` | Bit lengths of each cached constant |

**Reuse one `Consts` (or one `Context`) across calls.** Creating a new cache per call recomputes everything from scratch.

**`SharedConsts` (`std`):** mutex-wrapped `Consts` for multi-threaded use. `new()`, `with(|cc: &mut Consts| …)`.

**`CachedFBig`:** wrap a precomputed `ExactNum`; `round(p, rm)` for lazy precision extension.

---

## 17. `Context`

`zenith_float::ctx::Context` bundles precision, rounding mode, `Consts`, `emin`, and `emax`.

| Method | Notes |
| --- | --- |
| `new(p, rm, cc, emin, emax)` | |
| `with_rounding_mode(rm, closure)` | Scoped rounding mode; restores on return |
| `set_precision` / `set_rounding_mode` / `set_consts` / `set_emin` / `set_emax` | |
| `precision` / `rounding_mode` / `consts` / `emin` / `emax` | |
| `const_pi` / `const_e` / `const_ln2` / `const_ln10` / `const_sqrt2` / `const_phi` / `const_euler_gamma` | At context `p` / `rm` |
| `clone` | `Result<Self, Error>` — deep-clones the cache |

**Exponent window:** results outside `[emin, emax]` become `0` or `Inf`. Use the narrowest window that still holds real results — a large unused range can increase internal working precision for no benefit.

---

## 18. `ExactComplex`

Cartesian `re + i·im` as two `ExactNum` values.

| API | Notes |
| --- | --- |
| `new(re, im)` / `zero(p)` / `one(p)` / `i(p)` | |
| `re` / `im` | References |
| `is_nan` | Either part NaN |
| `conj` | |
| `abs(p, rm)` | Modulus (`hypot`) |
| `arg(p, rm, cc)` | Argument (`atan2`) |
| `add` / `sub` / `mul` / `div` | With `(p, rm)` |
| `exp` / `ln` / `sin` / `cos` / `tan` | With `(p, rm, cc)` |
| `sinh` / `cosh` / `tanh` | |
| `sqrt` / `pow` | Principal branch |
| `asin` / `acos` / `atan` / `asinh` / `acosh` / `atanh` | Principal branches |
| `log2` / `log10` / `log` / `log1p` | Via `ln` ratios |
| `exp2` / `exp10` / `expm1` | Via `exp` |
| `ldexp` / `scalb` | Scale both parts by `2^n` |
| `cbrt` / `nth_root` | Principal; `exp(ln / n)` |
| `hypot` | Principal `sqrt(z² + w²)` |
| `fma` / `mul_add` | Extra-precision `a*b+c` |
| `logb` | `logb(\|z\|)` as a real |
| `Add` `Sub` `Mul` `Div` | 128-bit `ToEven` like reals |
| `erf` / `erfc` | ✅ Faddeeva \(w(z)\); entire |
| `gamma` / `ln_gamma` / `digamma` | ✅ Stirling + reflection; \(\ln\Gamma\) cut on \((-\infty,0]\); poles → NaN |
| `ei` / `si` / `ci` / `li` | ✅ series or asymptotic `Ei`; `Si`/`Ci` via `Ei(±iz)`; `li=Ei(ln z)` |
| `fresnel_s` / `fresnel_c` | ✅ via `erf`; entire |
| `bessel_j_nu` / `bessel_y` / `bessel_i` / `bessel_k` | ✅ series or Hankel; cut assembled from real kernels; \(I\) series for \(\mathrm{Re}\,z>0\); non-integer \(K\) in the series regime from \(I_{\pm\nu}\) (DLMF 10.27.4); Temme \({}_2F_0\) for large-\(\lvert z\rvert\) \(K\) |
| `elliptic_k` / `elliptic_e_complete` / `elliptic_f` / `elliptic_e` / `elliptic_pi_*` | ✅ Carlson in \(\mathbb{C}\); \(K(0)=E(0)=\pi/2\); \(K(1)=+\infty\); Legendre and cut golds |
| `hypergeom_2f1` | ✅ Series / Euler / Pfaff / Kummer; \(2\ln 2\), \(2K/\pi\), Euler identity, \(c=0\) NaN, cut golds |

No `expr!` for complex — use `cexpr!`. Serde: struct `{ "re", "im" }` of decimal strings.

---

## 19. Parse, format, radix conversion

| API | Notes |
| --- | --- |
| `parse(s, rdx, p, rm, cc)` | Returns `ExactNum` (not `Result`); failure → NaN; `err()` recovers the `Error` |
| `parse_exact` / `format_exact` | `ExactRational::parse_exact("0.1")` is `1/10`; `ExactNum::parse_exact` is dyadic-only; `format_exact(Dec, 1/8)="0.125"` |
| `format(rdx, rm, cc)` | `Result<String, Error>` |
| `convert_from_radix` / `convert_to_radix` | Low-level digit-byte API |
| `FromStr` (`std`) | Decimal, `ToEven`, unbounded precision |
| `Display` (`std`) | Decimal |
| `LowerExp` / `UpperExp` (`std`) | Decimal scientific |
| `Binary` / `Octal` / `UpperHex` / `LowerHex` (`std`) | |

**`parse` returns `ExactNum`, not `Result`.** A failed parse is NaN. **`format` returns `Result<String, Error>`.** That asymmetry is intentional and easy to miss.

Radix 2–36. For bases > 10 the exponent uses `_e` so `e` can be a digit.

---

## 20. Correct-rounding infrastructure

| Item | Notes |
| --- | --- |
| `ziv_round(p, rm, compute)` | Call `compute(p_wrk)`, then `try_set_precision` until uniquely rounded or `MAX_PREC_RETRY` exhausted (→ NaN / `PrecisionRetryExhausted`) |
| `ziv_round_vec(p, rm, inputs, compute)` | Same loop; inputs lifted to `p_wrk`; `hypot(3,4)=5`; `atan2(1,1)=π/4` at 256 bits |
| `Ball { mid, rad }` | Certified `add` / `mul` / `exp` / `sin` / `cos` / `ln` / `sqrt` / `erf` / `bessel_j0` / `bessel_j1`; Lipschitz + `BALL_TRANSCENDENTAL_ERROR_TERMS` ulps; `contains(x, p)` |
| `ComplexBall { mid, rad }` | Disk in \(\mathbb{C}\); `add`/`mul`/`exp`/`ln`/`sin`/`cos`; unit-disk `exp` and \(\sin^2+\cos^2=1\) golds |
| `MAX_PREC_RETRY = 256` | Extra word-sized budget per operation; caps at `256 × WORD_BIT_SIZE` bits above `p` |

---

## 21. Serde (`serde` feature)

- **`ExactNum`:** decimal string `"<Display>@p=<bits>"`; JSON integers use `DEFAULT_P`. Rehydration parses at the stored bit count so limbs match across targets
- **`ExactComplex`:** struct with fields `re` and `im` (each encoded as above)
- **`ExactRational`:** `{"num": "...@p=", "den": "...@p="}`
- **`ExactInt`:** signed decimal string
- **`ExactNumArray`:** `{"shape", "data", "p", "rm"}`; shape product must equal `data.len()`
- **`Ieee32Array` / `Ieee64Array`:** `{"shape", "data"}` where `data` is integer IEEE bit patterns (not hardware `f32`/`f64` JSON numbers)
- **`Ball`:** `{"mid", "rad"}` encoded strings

---

## 22. Random (`random` feature)

| Item | Notes |
| --- | --- |
| `DEFAULT_RANDOM_SEED` | `0x5EED_CAFE_BADC_0D00` |
| `random_seed()` / `reseed_random(seed)` | |
| `seeded_random::<T>()` | Draw from the crate RNG |
| `ExactNum::random_normal` | Random finite with exponent in `[exp_from, exp_to]` |
| `ZENITH_TEST_SEED` | Environment variable to replay test failures |

Unit tests default to the deterministic seed. Without reseeding, production code uses OS entropy.

---

## 23. What is not in this crate (permanent)

These are design decisions, not a backlog:

- Hardware floating-point arithmetic, `libm`, or compiler float codegen
- Rust hardware IEEE type tokens in kernel sources; convert at the boundary with `Ieee32::from_bits` / `Ieee64::from_bits` (or pack from `frexp` / `ilogb` on `ExactNum`)
- `+=` / `-=` / `*=` / `/=` assigning operators
- `Hash` or total `Ord` that includes NaN
- `%` operator trait — use `rem` method or `expr!` `%`
- Symbolic CAS, formula rewriting, or expression IR — this crate is numeric only
- MPFR as a runtime engine — it is an oracle in `mpfr-tests` only

---

## 24. Comparison vs astro-float and dashu-float

| Capability | zenith-float | astro-float 0.9.6 | dashu-float 0.6.0 |
| --- | :---: | :---: | :---: |
| Pure Rust kernel (no MPFR in lib) | ✅ | ✅ | ✅ |
| `no_std` + allocator | ✅ | ✅ | ✅ |
| Hardware IEEE arithmetic | 🚫 forbidden | converters | API-edge literals |
| Software `Ieee32` / `Ieee64` + arrays / matmul | ✅ | ⬜ | ⬜ |
| `expr!` / `cexpr!` + `Context` | ✅ both | ✅ real only | 🟡 macros elsewhere |
| `hypot`, `atan2`, `log1p`, `expm1` | ✅ | ⬜ | ✅ |
| `exp2`, `exp10`, `rem_pi` | ✅ | ⬜ | 🟡 partial |
| Native `+ − × ÷` operators | ✅ | ⬜ | ✅ |
| `fma` / `mul_add` | ✅ | ⬜ | 🟡 |
| `two_sum` / `two_product` / `fused_sum` / `fused_dot` / `polyval` | ✅ | ⬜ | ⬜ |
| `fbig!` / compile-time float literals | ✅ | ⬜ | ✅ |
| Parse/format bases 2–36 | ✅ | ⬜ (bin/oct/dec/hex) | ✅ |
| Complex (`ExactComplex` + `cexpr!`) | ✅ elementary | ⬜ | ✅ `CBig` |
| Complex specials (`erf`, `Γ`, `ψ`, `Ei`, Bessel, elliptic, `_2F1`) | ✅ | ⬜ | ⬜ |
| General `nth_root(n)` | ✅ | ✅ | ✅ |
| `sin_cos` / `sinh_cosh` paired | ✅ | ✅ | ✅ |
| Special functions (`erf`, `Γ`, `J_n`) | ✅ | ⬜ | 🟡 / separate |
| `euler_gamma` constant | ✅ | ⬜ | ⬜ |
| `with_rounding_mode` scoped closure | ✅ | ⬜ | ⬜ |
| Ziv + `Ball` correct-rounding proof | ✅ | ⬜ | ✅ |
| Stack-inlined small values | ✅ `INLINE_WORDS = DEFAULT_P / WORD_BIT_SIZE` | ⬜ | ✅ |
| MPFR bit-oracle tests (optional) | ✅ | ✅ | fuzz + unit |

dashu-float 0.6.0: `consts.rs` is an empty stub (no γ). `FBig::with_rounding::<R>()` changes the rounding type parameter; it is not a scoped `Context` closure. astro-float rows are for 0.9.6.

---

## 25. Version history of this document

| Version | Date | Changes |
| --- | --- | --- |
| 2.0.0 | 2026-10-14 | 2.0.0 audit release: exact-`p`-bit rounding, `compare` replaces `cmp`, no lint exemptions, no panics or unwraps in library code, allocation-free constants (`INLINE_WORDS = DEFAULT_P / WORD_BIT_SIZE`), zero-clone library work in progress (see `CHANGELOG.md`). |
| 1.0.12 | 2026-10-06 | MIT notice for code derived from astro-float (`NOTICE`, file headers, `doc/PROVENANCE.md`). Heun \({}_2F_1\) / \({}_1F_1\) reduction requires an exact dyadic identity or one ulp of `p`, not about eight bits of slack. |
| 1.0.11 | 2026-10-05 | Series-regime complex \(K\) via DLMF 10.27.4; Meijer \(G\) logarithmic coincident-pole limit; Heun continued past the unit disk up to the nearest real singular point. |
| 1.0.6 | 2026-10-02 | Additive pack: `jacobi_p`; real large-\(\lvert x\rvert\) Hankel \(J/Y\); complex Bessel cut + Temme \(K\); Scorer / Kelvin / Struve / Anger–Weber / Clausen / Barnes \(G\) / polygamma / Hurwitz / inverse Jacobi / \(pFq\) / Lambert \(W\); Meijer \(G\), Fox \(H\), local / confluent Heun. No breaking signatures (not 2.0.0). |
| 1.0.5 | 2026-09-27 | Special-function accuracy fixes (`hypergeom_2f1`, `betainc`, `erf`/`erfc` for \(\lvert x\rvert\ge4\), Γ/ψ/lnΓ and exact Bernoulli numbers, Ei/Si/Ci/li, Fresnel, Airy, Bessel, Carlson, Euler γ, complex branches); `cmp` normalization; `no_std` built and tested (host libc-only and Cortex-M4F under QEMU); see CHANGELOG |
| 1.0.4 | 2026-09-20 | Clippy debt clear; SoftFloat IEEE `soft_*` renames |
| 1.0.3 | 2026-09-19 | Coordinated patch release |
| 1.0.2 | 2026-09-04 | Numeric crate only. No file-format I/O. Maintainer walk-list files removed. |
| 1.0.1 | 2026-09-03 | Jacobi `am`/`sn`/`cn`/`dn` + nine quotients; `expr!` leaves; array wrappers; `JACOBI_AGM_MAX=128`; hex `jacobi_sn_1_half`; identity / period / derivative / `F(sn)=u` golds |
| 1.0.0 | 2026-08-31 | First crates.io release. |
