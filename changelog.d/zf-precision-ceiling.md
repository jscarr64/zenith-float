- num, bound, macros (precision ceiling, Jeff's ruling 2026-12-07 23:56 CT): `MAX_PRECISION` is now `2^24` bits
  (16,777,216, about 2 MiB a number), down from `2^60 - 1`. It is a deliberate guardrail that can be raised in one place
  (`zenith-float-num/src/defs.rs`), not a limit of the arithmetic. Every public entry point that accepts a precision
  checks it with one predicate before any allocation and refuses a precision outside `MIN_PRECISION..=MAX_PRECISION`
  with `InvalidArgument`, quickly: `ExactNumArray` constructors, `lu_decomp`, the FFTs, `ziv_round`, the complex Ziv
  driver, `ExactNum::from_words` and `from_raw_parts` (a width above the ceiling). Each public operation is a thin check
  in front of its unchanged body; the kernels call the bodies at their working widths, so nothing at or below the
  ceiling changes (compare-vs-main runs at small tiers and near the cap: 0 DIFFER; rows that hit the per-row time limit
  are listed in PR #63). A refused `ExactNumArray` is a 1×1 array holding `NaN(InvalidArgument)` with stored precision
  0, a refused `ExactNumPoly` has the one coefficient `NaN(InvalidArgument)` and stored precision 0, and every operation
  on either refuses at once (`InvalidArgument`, or `None` for an operation that returns `Option`).
  `ExactNumPoly::derivative` of a polynomial with stored precision 0 (a refused one, or `ExactNumPoly::zero(0, rm)`) is
  refused too; on main a constant gave the zero polynomial, which hid the refusal. Precision 0 is outside the range, so
  this is the same rule. `Ball::contains` and `ComplexBall::contains` return `false` (not proven contained) for a
  precision outside the range; `ExactNum::try_set_precision` sets `self` to `NaN(InvalidArgument)` and returns `true`,
  as its docs say for an incorrect precision. `ExactNumArray::new` and `ExactNumPoly::zero` refuse an out-of-range
  precision with the refused array / polynomial (1×1 / one coefficient `NaN(InvalidArgument)`, stored precision 0);
  `Context::new` now returns `Result<Context, Error>` and `Context::set_precision` returns `Result<(), Error>`, both
  `Err(InvalidArgument)` for an out-of-range precision (a refused `set_precision` keeps the old one), so no `Context`
  holds a precision above the ceiling; the `Context` and tuple `Contextable` constants call the checked `Consts` doors
  (Jeff 2026-12-12). Migration: `Context::new(..)?` and `ctx.set_precision(p)?`. The bound crate (`zenith-float-bound`)
  checks `prec` once at each public entry; its guard widths (`powi`/`hypot` `prec + 64`, the LU/QR/triangular `prec + 64
  + 2·⌈log2(n + 1)⌉`, the product sums, `CBall::div`'s `prec + 3`, `constant_ball`'s `prec + 1` midpoint, `contains`) go
  through crate-private `*_w` bodies of
  `Ball::exact`/`from_mid_rad`/`all_reals`/`add`/`sub`/`mul`/`sqr`/`sqrt`/`div`/`mul_2exp` and num's doc-hidden
  `working_width` forms (the `new`/`add`/`sub`/`mul`/`div`/`div_exact`/`ldexp`/`sqrt` bodies), never capped at the
  ceiling, so results at and below `MAX_PRECISION` are bit-identical to main (`tests/ball/ceiling_widths.rs`: p = MAX,
  MAX - 1, MAX - 16, pinned from main 41578f75). Before this, `CBall::div` and `constant_ball` refused p = MAX and five
  guard widths were capped at `MAX_PRECISION`. Before, `kelvin_ber_nu(1, 1, p = 2^32 - 1)` ran for 20 s on 3.5 GB
  without an answer. Internal working widths may still lie above the ceiling (a kernel at the ceiling widens by a word
  or more for one correct rounding), so results at and below the ceiling are bit-identical: they are bounded by the
  crate-private `MAX_INTERNAL_WORKING_WIDTH` (`2^60 - 1`), which is not a precision a caller can ask for. `usize::MAX`
  stays the auto-precision sentinel of `parse`, `FromStr` and `convert_from_radix`. The operator traits take
  `DEFAULT_P`, never an operand's precision, so they cannot exceed the ceiling. The binary decoder's own bound,
  `BINARY_MAX_U32` words of 32 bits, is below the ceiling. `expr!` and `cexpr!`: a context precision outside the range
  is `InvalidArgument`; a working precision (`p` plus a word plus the error budget) above the ceiling is
  `PrecisionRetryExhausted` and nothing is computed, so the effective macro limit is `p <= MAX_PRECISION - WORD_BIT_SIZE
  - budget` (the budget is the expression's error-bit total, so it depends on the expression), and `p = usize::MAX` no
  longer overflows in the macro. Closed by the ceiling: the 64 `huge64` rows of `tests/contract/untestable588.tsv` (13
  functions at `2^59 <= p < 2^60`) were `NaN(MemoryAllocation)` and are now `NaN(InvalidArgument)` before any
  allocation; `huge_functions_compute_at_max_precision` (ignored by default; `ZF_HUGE_FN=all` or one name) runs each of
  the 13 at exactly `MAX_PRECISION`: in the 2026-12-11 run 10 of 13 returned a finite value at `MAX_PRECISION` (6 of
  them through input shortcuts that compute nothing at that width) and 3 (`clausen_cl3`, `scorer_gi`, `scorer_hi`) hit
  the 4 h per-function limit without a result. Tests: `tests/ceiling/` in `zenith-float-num` (one row per public entry
  point at 2^24 + 1, 2^32 - 1, 2^32 and the top of `usize`, a refusal inside one second, the Kelvin repro) and in the
  root `tests/mod.rs` (macros); `tools/test_max_precision_single_def.sh` pins the new value.
- num (precision ceiling, internal door calls): no kernel calls a public ceiling check any more. The Ziv loops
  (`ziv_round`, `ziv_round_vec`, the catalog and AWS loops, the 10.61 Kelvin loop, `ziv_complex`, the complex-ball part
  rounding) round through `try_set_precision`'s body, so a working width above `MAX_PRECISION` is no longer refused as
  `NaN(InvalidArgument)`. The 36 macro-generated `ExactNumArray` elementwise functions (`sin` … `rem_pi`) gained their
  door: above the ceiling they return the refused 1×1 array at once instead of one NaN per element. The `ExactComplex`
  `*` / `/` operators and the `Ieee32Array` / `Ieee64Array` specials (fixed in-range precisions) call the bodies
  directly. Found by marking all 355 doors `#[deprecated]` and listing every internal use with `cargo check`; tests: 7
  red-first lib tests plus 2 value pins.
