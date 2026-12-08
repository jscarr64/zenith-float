- num (Kelvin): large-order ber/bei/ker/kei. Three bounded paths replace refusals: the Hankel
  expansion for 2^60 <= x < 2^62 with nu^2/x <= 32 (DLMF 10.17.15 / 10.40.11 remainder), the
  I-series for nu >> x with a proven cancellation guard, and the Debye (Liouville-Green,
  exponential form) expansion of I_nu(nu z), K_nu(nu z) with Dunster's 2020 computable error bound
  (Proc. Roy. Soc. Edinburgh A 150, Theorem 1.1, §5), evaluated in exact dyadic arithmetic.
  The nu = 2^40, x = 2^62 cells now return their sourced signed overflow/underflow. 33 rows that
  were pinned as refusals are now answered and are held as `refuse_pending_ruling` until the
  two-source rule is settled for Debye-family checks.
- num (Bessel I series): the rigorous (nu-sum) cancellation path now certifies the `0F1` summation itself: the peak
  it reports covers the rounding error (`2^(b + 6 + ceil(log2 n) - wp)`, forward and binary splitting) and an
  after-the-fact geometric tail bound from the last term; where it cannot certify (tail ratio `>= 1`, too many terms,
  or the guard limit) it returns `NaN(PrecisionRetryExhausted)` instead of the uncertified sum. No row changes.
- tests: 10 `nu_refusals` cells (x 2 modes) of `g3_window_refuses_past_its_precision_cap` that the Debye path now
  answers are held pending the two-source ruling with their exact answers (`NU_REFUSAL_RULING`).
- tests: the 53 large-order cells held pending the two-source ruling (33 `refuse_pending_ruling` rows of
  `kelvin_large_nu_rows.tsv`, 20 `NU_REFUSAL_RULING` cells of `audit_g1g5`) are required values now, sourced by the
  non-Debye steepest-descent quadrature (`gen_kelvin_held_oracle.py`, driver `gen_kelvin_held_rows.sh`); the 6 past
  the exponent range require the signed ToEven Inf/Zero with the quadrature's sign. The pending-ruling test path is
  removed. The oracle's `spec` now reads its argument exactly (it rounded `2^61 - 1` to 53 bits).
- num (Kelvin): removed an unreachable band test in `kelvin_past_exp_range` (ber/bei, `x < 2^62`, `|nu| < 2^29` after
  `nu^2/x > 16`, impossible once `x > 0.98 2^62`); the arm refuses as before. No row changes.
- num (Kelvin): `kelvin_asymp_trig_neg` drops the dead `xe + 256 > MAX_PRECISION` clause (only reachable with
  `xe <= 200000`). New test `kelvin_k_past_sign_reach` pins the 2^200000 reach: ker/kei give `+0` past it in every mode,
  and at `xe = 200000` the computed sign (`Up`: `+min_positive`, mpmath at 200400 bits). The I-series rigorous peak
  uses a `ceil_log2` helper, pinned exactly; its soundness is checked against a wider sum.
- num (Kelvin) tests: `kelvin_past_range_sign_at_small_orders` pins the sign of ber/bei/ker/kei past the exponent range at
  `ν = 1, 2, 3` (x = 2^62 + j, 12 rows). Order 0 and `ν = 2^k` (k >= 2) have `νπ/2 ≡ 0 (mod 2π)`, so the old rows did not
  see `ν·π/2` written as `ν·π·2` in `kelvin_asymp_trig_neg` (cargo-mutants `catalog.rs:1542:66`, `delete -`; red: all 12 rows
  flip under the mutant). The `c.is_nan() || s.is_nan()` guard in the same function (`||` -> `&&`, 1552:19) is an equivalent
  mutant: with one NaN the Hankel sum `t` is NaN (every output form uses both `c` and `s`), `compare` gives `None`, and the
  function returns `Some(None)` either way.
- num (Kelvin) tests: `kelvin_hankel_q_gate_and_precision_cap` pins the gate and the precision cap of `kelvin_hankel_q`
  (cargo-mutants `catalog.rs:1988:8` `delete !`, `1988:83` `> -> ==` and `> -> >=`, `1999:10` `> -> ==` and `> -> >=`; all five
  red, green on HEAD). Inside the gate (`x` exponent 61/62, `|nu| >= 2^29`) `p = 2^16 + 1` is refused with
  `NaN(PrecisionRetryExhausted)`, at `p = 2^16` the evaluation itself returns `NaN(InvalidArgument)` (`kelvin_hankel_q_eval`
  gives `None`, so the cap `>` is only visible through the error kind); outside it (`|nu| = 2^28`, exponent 29; `x = 2^60 - 1`,
  exponent 60) the other methods answer at `p = 2^16 + 1` with the sign and exponent of the `p = 64` result. Without the `!`
  or with `== 29` the gate rows answer (or do not return) instead of refusing; with `>= 29` the `|nu| = 2^28` row is refused;
  with `1999 ==` `p = 2^16 + 1` is `InvalidArgument`; with `1999 >=` `p = 2^16` is `PrecisionRetryExhausted`.

