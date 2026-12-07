### Fixed
- num (audit c-ruling R1-R6):
  - R1 signed zeros: Jacobi `am`/`sn` at `u = +-0` keep the sign of zero; `ns`/`cs`/`ds` at `+-0` are `+-Inf` (poles, sign of `u`); real `elliptic_f(+-0 | m)` is `+-0` (odd in `x`).
  - R3 complex Bessel K at zero with non-real order refuses (`InvalidArgument`); Bessel Y at zero for integer, half-odd and other negative real orders gives the signed infinity of the leading term.
  - R5 real `elliptic_k(m > 1)` is `NaN(InvalidArgument)` (Carlson `R_F` refuses); `K(1) = +Inf` in every mode.
  - R6 `assoc_legendre_p` at `x = +-1`, `m != 0` is the exact signed zero; `|x| > 1` with `m != 0` refuses; `m = 0` stays the Legendre polynomial.
  - R4 complex complete and incomplete elliptic integrals at infinite arguments and at `m = 1 +- 0i`: K, E, F, Pi limits with signed zeros and infinities (rows 1-5, M1-M6, M8), `Pi(n | 1)` checks `m = 1` before `n = inf`, Pi at infinite `m` for real and non-real `n` and at infinite non-real `n`; `F`/`E` at `m = 1 +- 0i` refuse real `|x| > 1` when the cut sides of `x` and `m` conflict.
  - Tests: `tests/audit_cruling.rs`, `tests/audit_cruling_r4.rs`, MPFR `tests/mpfr/audit_cruling_mpfr.rs` and `audit_cruling_r4_mpfr.rs`, mpmath golden `tests/contract/cruling_golden.tsv` (`gen_cruling_golden.py`); the Jacobi grid digest is re-pinned.
