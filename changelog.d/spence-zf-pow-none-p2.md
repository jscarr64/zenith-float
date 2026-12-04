- Fix `ExactNum::pow` / `powi` / `powsi` under `RoundingMode::None` at precisions below 8: the |x|=1 odd-integer path, `(±1)^(±Inf)`, and `(±Inf)^0` no longer return `NaN(InvalidArgument)`. The constructors `from_i8` / `from_u8` reject `p < 8`, and `round_exact` passes the caller's `p` through under None; those unit results are now built with `from_word` (valid at any `p >= MIN_PRECISION`), with the sign of the base on an odd integer power. The values match MPFR/IEEE (`1` or `-1`) at p=1 and p=2, and agree with `powsi`. Tests: the pow MPFR grid still pins domain rows (negative base, non-integer exponent) as NaN with `err() = InvalidArgument` and reports them separately from value coverage; a negative-base integer-exponent table against MPFR and offline FLINT `fmpq` golds (Paul's `oracle-2026-10-30`, python-flint 0.9.0); an A-to-Z edge list; and an exhaustive p=1..=6 enumeration of every finite value in a bounded exponent window, both signs, ±0, ±Inf and NaN, as base and exponent, all 7 modes vs MPFR. An inexact stored `1/3` is not a real cube root.

The exact `N/2^j` perfect-root path in `pow` ran only when `rm != None`. Under
`RoundingMode::None`, exact dyadic powers such as `(9/4)^(3/2) = 27/8` fell
through to `ln`/`exp` and came back 1 ulp low at the 64-bit storage precision,
so a later `set_precision(p, ToEven)` could double-round a midpoint the wrong
way. The exact path now runs under `None` too, at `round_p(p)`. The redundant
`is_positive()` and `exponent() < 64` root-guard clauses were removed.
