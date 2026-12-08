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
- num (Kelvin) tests: `kelvin_hankel_q_near_zero_rows` pins `ber_ν(x)` at three 512-bit `x` next to a zero of the Hankel sum
  (`ν = 2^32, 2^33`, `x ≈ 2^61`, relative distance `2^-150 … 2^-270`, expected values from Arb `Re J_ν(x e^{3πi/4})`,
  relative radius `< 2^-1100`; the library agrees bit for bit). It kills cargo-mutants `catalog.rs:2031:7` (`+ -> -`, returns
  `NaN(InvalidArgument)`), `2031:12` (`- -> /`, wrong digits at the `2^-240` row) and `2063:67` (`53 - wi - f -> 53 - wi + f`,
  wrong digits at the `2^-270` row). `2031:12` (`- -> +`) and `2031:24` (`- 74 -> / 74`) are open: they over-claim the good bits by `2 el` / `el <= 48` / `24`
  (`el <= 24` under `KELVIN_HANKEL_MAX_Q = 32`), but the Ziv loop only accepts at `s >= p + 64` (seen at p = 63, 64, 127), and 108
  near-zero scan rows (`ν = 2^32, 2^33`, `d = 150 … 440`, p = 63, 64, 127) give the same value as HEAD; they differ only for a
  hard-to-round input within `2^-(p+16)` of a rounding boundary (NOTES).
- num (I-series) tests: `i_series_nu_sum_bits_refuses_only_past_2_pow_40` (`complex_bessel.rs:133:10`, `> -> ==` and `> -> >=`; `z =
  25469 2^20`, `ν + 1 = 9186 · 25469` makes the bound exactly `2^40`), `i_series_tail_exp_refuses_complex_negative_and_empty`
  (`150:27` and `150:52`, `|| -> &&`) and `i_series_tail_exp_zero_argument_has_no_tail` (`177:35`, `/ -> %`); all red under their mutant, green on HEAD.
- num (I-series) tests: `i_series_cancel_bits_ties_keep_the_exponent_estimate` (`complex_bessel.rs:188:22`, `< -> <=`): at `z = i 2^20`,
  `ν = 2^17 - 1` the exponent estimate and the `ν`-sum bound are both `3,025,551`, and the tie must keep the estimate (flag `false`); red under the mutant, green on HEAD.

