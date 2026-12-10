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
  `NaN(PrecisionRetryExhausted)`, and `p = 2^16` answers (see the term-cap fix below); outside it (`|nu| = 2^28`, exponent 29; `x = 2^60 - 1`,
  exponent 60) the other methods answer at `p = 2^16 + 1` with the sign and exponent of the `p = 64` result. Without the `!`
  or with `== 29` the gate rows answer (or do not return) instead of refusing; with `>= 29` the `|nu| = 2^28` row is refused;
  with `1999 ==` the `p = 2^16 + 1` rows do not return in time; with `1999 >=` `p = 2^16` is `PrecisionRetryExhausted`.
- num (Kelvin) fix: `kelvin_hankel_q` no longer answers `NaN(InvalidArgument)` for a valid precision. When the Hankel sum
  does not stop within `KELVIN_SIGN_MAX_TERMS = 512` terms (the remainder bound assumes `K <= 512`), `kelvin_hankel_sum`
  gives `None`, and `ziv_round` turned that into `cat_nan()` = `NaN(InvalidArgument)`. This happened well below the `2^16`
  cap: from `p = 1728` (`|nu| = 2^32`, `x = 2^60`) to `p = 5760` (`|nu| = 2^29`, `x = 2^61`, ker/kei). Now that case returns
  `None` and the later methods decide: at `|nu| = 2^29, 2^30` they answer (`kelvin_ber_bei_large_x` for ber at 2^29 and `kelvin_1061` for ker/bei/kei, not Debye; instrumented run), correctly rounded on all `p` bits
  against Arb (`p + 400` bits); at `|nu| = 2^32` they refuse with `NaN(PrecisionRetryExhausted)`. New rows in
  `kelvin_hankel_q_gate_and_precision_cap` sit at the first capped `p` and 64 bits below it for ber/bei/ker/kei and at
  `p = 2^16` (red on the old source: `p = 5504` gave `NaN(InvalidArgument)`; green with the fix). `2031:7` (`+ -> -`) is still
  killed by `kelvin_hankel_q_near_zero_rows`, now with `NaN(PrecisionRetryExhausted)` at the `2^-325` row.
- num (Kelvin) tests: `kelvin_hankel_q_near_zero_rows` pins `ber_ν(x)` at three 512-bit `x` next to a zero of the Hankel sum
  (`ν = 2^32, 2^33`, `x ≈ 2^61`, relative distance `2^-150 … 2^-270`, expected values from Arb `Re J_ν(x e^{3πi/4})`,
  relative radius `< 2^-1100`; the library agrees bit for bit). It kills cargo-mutants `catalog.rs:2031:7` (`+ -> -`; the
  sum runs past its term cap), `2031:12` (`- -> /`, wrong digits at the `2^-240` row) and `2063:67` (`53 - wi - f -> 53 - wi + f`,
  wrong digits at the `2^-270` row). `2031:12` (`- -> +`) and `2031:24` (`- 74 -> / 74`) need `ker` rows: at `ν = 2^33`, `x` next to a zero (`2^-324` for ker, `2^-325`
  for ber, tuned to within `2^-126 … 2^-128` of a 64-bit rounding boundary) they return the last bits wrong (`ker`: `0x8b0d40372a3c32a1`,
  Arb) because the real error of the first working width is far above the claimed `el`-bit margin; the `ber` scan at `d = 170 … 440` never showed it.
- num (I-series) tests: `i_series_nu_sum_bits_refuses_only_past_2_pow_40` (`complex_bessel.rs:133:10`, `> -> ==` and `> -> >=`; `z =
  25469 2^20`, `ν + 1 = 9186 · 25469` makes the bound exactly `2^40`), `i_series_tail_exp_refuses_complex_negative_and_empty`
  (`150:27` and `150:52`, `|| -> &&`) and `i_series_tail_exp_zero_argument_has_no_tail` (`177:35`, `/ -> %`); all red under their mutant, green on HEAD.
- num (I-series) tests: `i_series_cancel_bits_ties_keep_the_exponent_estimate` (`complex_bessel.rs:188:22`, `< -> <=`): at `z = i 2^20`,
  `ν = 2^17 - 1` the exponent estimate and the `ν`-sum bound are both `3,025,551`, and the tie must keep the estimate (flag `false`); red under the mutant, green on HEAD.

- num (I-series) mutants: `complex_bessel.rs:1175:37` (`ExactComplex::bessel_i_series`, `guard >= guard_limit || next <= guard`,
  `|| -> &&`) is an equivalent mutant. The line runs only after `if need <= guard { return sum; }`, so `need > guard`, and
  `next = need.min(guard_limit)`. If `guard >= guard_limit`, then `next <= guard_limit <= guard`. If `next <= guard`, then
  `next != need` (as `need > guard`), so `next = guard_limit <= guard`. The two operands are always equal, so `||` and `&&` agree.
- num (I-series) mutants: `complex_bessel.rs:1218:46` (`sum_bessel_i_series`, `lg + 9 <= wp`, `+ -> -` and `+ -> *`) are
  equivalent mutants: the check never fails, and neither mutant can fail either. (1) `lg = ceil_log2(n) <= 32`: `n` comes from
  `choose_n_0f1`, which walks `n < n_max = u32::MAX` (`hypgeom_pfq.rs`), then `n.max(1)`. (2) `wp >= 288`: every chain into
  `sum_bessel_i_series` starts in `ziv_complex` (`bessel_j/y/i/k`), whose first width is `p_x = round_p(round_p(p) + 64) + 128
  >= 256` for `p >= 1`; `p = 0` is refused earlier by `nan_if_dest_unallocatable` (`p_assertion(0)` = `InvalidArgument`). Every
  caller passes that width or more (`bessel_k_integer_series`: `+ 48`, `bessel_k_from_i` / `bessel_j_via_i` /
  `bessel_k_left_half`: `work_p`), and the rigorous branch sums at `work_p + guard`, `guard >= I_SERIES_PAD = 32` (guards only
  grow). File:line, `zenith-float-num/src`: the first width is `complex_special.rs:417-423` (`p_inc = WORD_BIT_SIZE`, `p_wrk =
  round_p(p + 64) >= 128`, `p_x = p_wrk + 2 * WORD_BIT_SIZE >= 256`); the `pw` that `ziv_complex` passes reaches
  `sum_bessel_i_series` only through `bessel_j/y/i/k` (`complex_bessel.rs:735-738, 782-784, 837-844, 900-913`) and the
  `bessel_neg_real_*` helpers (`917, 937, 960, 980`), and every derived width there is `>=` its input (`1257`: `work_p +
  3 abs_bound + 16`; `1336-1343`: `round_p(work_p + .. + 16)`; `1378-1379`: `acc = work_p + guard`, `guard >= 48`). The only
  two calls of `sum_bessel_i_series` are `complex_bessel.rs:1151` and `1161`, both at `work_p + guard`; `guard` starts at
  `i_series_guard_bits` (`199-205`, `>= I_SERIES_PAD = 32` on both branches, `74`) and only grows (`1179`, `next > guard`). So
  `wp >= 256 + 32 = 288` at `1218`. No caller outside `complex_bessel.rs` reaches these functions (`rg` over `src`). So `lg + 9 <= 41`, `lg - 9 <= 23` and `9 lg <= 288` all stay `<= wp`. (A NaN here would not be retried in any case:
  `try_set_precision` on a NaN returns `true`, so `ziv_complex` returns it as is.)
- num (I-series) test: `i_series_estimated_peak_is_b_bits_above_the_sum` (`complex_bessel.rs:1225:44`, `se + b -> se - b`, the peak
  estimate off the rigorous path): at `z = 1 + 30 i`, `nu = 0` (`b = 47`, flag false) the returned peak is the sum exponent plus
  `b`; red under the mutant (`-49` against `45`), green on HEAD. Under the mutant `bessel_i_series` computes `measured = 0` and
  never widens the guard, which no output value shows by itself, so the helper's result is pinned.
- num (I-series) test, second mutant at the same site: `complex_bessel.rs:1225:44` `+ -> *` (`se * b`) is also killed by
  `i_series_estimated_peak_is_b_bits_above_the_sum`: at `se = -2`, `b = 47` the sum is `45` and the product `-94`, so the row cannot
  coincide (red under the mutant: left `Some(-94)`, right `Some(45)`).
- num (Kelvin Debye) mutant `kelvin_debye.rs:38:5` (`ex_zero -> ExactNum` replaced with `Default::default()`) is equivalent.
  `ExactNum::default()` is `ExactNum::new(DEFAULT_P)` (`ext.rs:5225-5229`, `DEFAULT_P = 128` at `defs.rs:99`); `ex_zero` is
  `ExactNum::new(DEBYE_EXACT_P)`, `DEBYE_EXACT_P = 640` (`kelvin_debye.rs:29, 37-39`). Both are `+0` (`ext.rs:66-68`, "value of 0");
  only the precision of the stored zero differs, 128 against 640. That precision is never read: the file has no `.precision()` call,
  and every consumer of a polynomial coefficient is either a zero test (`is_zero`: `pmul` 51-57, `padd_scaled`, `pdiv_w` 117-135,
  `debye_majorant` 222-233) or an operation with an explicit result width, which for a zero operand gives the same `0`
  at that width (`add_ref`/`mul_ref`/`div_ref(.., p | w, ..)` at `pmul`, `padd_scaled`, `pdiv_w`, `debye_e_at` 295-305, `debye_k_s`
  308-319; `abs_ref().round(64, ..)` at `debye_majorant`, `debye_e_size` 322-336). `add_ref` is "bit-identical to `add`" at the width
  asked (`ext.rs:137-145`), so a narrower exact zero operand cannot change a sum.
- num (Kelvin Debye) test: `padd_scaled_keeps_the_longer_operand` (`kelvin_debye.rs:71:16`, `a.len() < b.len()`). `==` (skips the
  resize for a shorter `a`, so `zip` drops the high terms of `b`: `got 2 terms, want [4, 5, 3, 3]`) and `>` (no resize for a
  shorter `a`, truncation for a longer one) are both red; green on HEAD. A shorter `a` is reached in the library: `q_ns`
  (`kelvin_debye.rs:174-182`) starts `g` at one term and adds products of many. `<=` is an equivalent mutant: it differs from `<`
  only at `a.len() == b.len()`, where `a.resize_with(b.len(), ..)` has `new_len == len`, and `Vec::resize_with` extends only for
  `new_len > len` and truncates only for `new_len < len` (std docs), so it leaves `a` as is.
- num (Kelvin Debye) test: `pdiv_w_refuses_a_low_coefficient_alone` (`kelvin_debye.rs:127:31`, `a_0 == 0 && a_1 == 0` -> `||`). On
  `[0, 0, 1, 0, -1]` (`(q^2 - q^4)·1`) the division gives `[1]`; with only `a_0` or only `a_1` set to 1 (`deg = 4`, the quotient
  recurrence `Q_k = a_{k+2} + Q_{k-2}` never reads `a_0`, `a_1`, so the tail checks at 137 pass) it must be `None`; the `||`
  mutant divides. Red under the mutant, green on HEAD. This pins the private helper: the library never passes exactly one of
  `a_0`, `a_1` nonzero, since every `F̃_s` (`debye_next_f`, first term `[0, 0, -1/8, 0, 6/8, 0, -5/8]`) and every `G̃_{n,s}` (sums of
  products of two of them) is divisible by `q^2`.
- num (Kelvin Debye) tests: `q_ns_pairs_f_k_with_f_n_plus_s_minus_k_minus_1` (`kelvin_debye.rs:179:39` `n - k` -> `n / k` and `179:43`
  `k - 1` -> `k / 1`, the second factor's index in `G̃_{n,s} = Σ_{k=s}^{n−1} F̃_k F̃_{s+n−k−1}`, Dunster (5.23), `f[0] = F̃_1`): `q_ns(2, 1)`
  is `(q² − 11q⁴ + 35q⁶ − 25q⁸)/64` written out, and `q_ns(n, s)` for seven more pairs satisfies `(q² − q⁴) q_ns = G̃_{n,s}`. Red under both
  mutants, green on HEAD. `debye_j_bound_k_with_a_zero_power_is_half_the_whole_integral` (`211:34`, `ldexp(-1)` -> `ldexp(1)`): with
  `r_lo = 0` the powers are `0` and the K bound is `tot/2`, `tot = 1 + 2/(k+1)` (`3/2, 1, 3/4, 5/8` at `k = 0, 1, 3, 7`); the mutant gives `2·tot`,
  still an upper bound but four times looser. `kelvin_debye` gates only on `x > 0` and `|ν| ≥ 2^16`, so a tiny `x/ν` (`r_lo` of `0`, or a power
  that underflows) reaches the branch; the test calls the helper directly.
- num (Kelvin Debye) mutant `kelvin_debye.rs:216:53` (`debye_j_bound`, `part.compare(&tot) < 0` -> `<= 0`) is equivalent: it differs only
  when `compare` is `Some(0)`, i.e. `part` and `tot` are equal values, and then `m = part` and `m = tot` are the same number, so
  `m.ldexp(-1, 64, up)` (`kelvin_debye.rs:217`) is the same. (`None`, an unordered pair, fails both tests alike.)
- num (Kelvin Debye) test: `debye_e_size_divides_by_k_plus_one` (`kelvin_debye.rs:329:40`, `k as u64 + 1` -> `- 1` in `debye_e_size`): `[1, 2, 3]` gives
  `1/1 + 2/2 + 3/3 = 3` and `[-3, 0, 6]` gives `5`. Under the mutant the divisor is `u64::MAX` at `k = 0` (wraps in the release profile the mutants
  run in; it would panic with overflow checks on) and `0` at `k = 1`, so the sum is wrong; red under the mutant (assertion at the `[1, 2, 3]` row,
  no overflow panic), green on HEAD.
- num (Kelvin Debye): the `+ -> *` mutant at the same site (`kelvin_debye.rs:329:40`, divisor `k`, zero at `k = 0`) is killed by the same test (red at the `[1, 2, 3]` row).
- num (Kelvin Debye) test: `kelvin_debye_gate_refuses_bad_x_and_nu` (`kelvin_debye.rs:481:9` and `482:9`, the first and second `||` of the gate: `!finite(x) || !x.is_positive() || !finite(nu) || exponent < 17`).
  Under either `&&` a negative `x` passes the gate and answers (`ber_{2^20}(-1)`, `(-2^20)`, `(-2^30)` return finite values); the test needs `None` at `x` = 0, -1, -2^20,
  -2^30, NaN, ±inf and at `|nu|` NaN, ±inf, 2^16 - 1, for all four functions. Red under both mutants, green on HEAD.
- num (Kelvin Debye) precision-budget mutants `503:43` (`wp0 + 8` -> `- 8`), `505:25` (`192 + 64` -> `- 64`, `* 64`) and `513:12` (`w0 + x.exponent()` -> `-`) are equivalent:
  - `503:43`: the early `debye_choose_n(.., wp0 + 8)` (`kelvin_debye.rs:503`) only decides whether to go on. `ziv_round` (`catalog.rs:865-877`) starts at `wp = work_p(p)`, the same `wp0`
    (`kelvin_debye.rs:502`), and its closure runs `debye_choose_n(.., wp + 8)` first (`520-523`); where that finds no `n <= 24` the closure is `None`, `ziv_round` gives `cat_nan()`
    and `kelvin_debye` returns `None` at `553`. The same `None`, only later.
  - `505:25`, `513:12`: `w0` and the width of `ev0` serve only `n2 = floor(L/ln 2)` (`507-519`). `n2` is a scaling exponent: the value is `exp(L - n2 ln 2) * 2^n2` (`529-532`, `556`), the error
    bound counts `|n2|` (`a_tot`, `534`) and the Ziv loop recomputes `L` at its own width `w` (`526-528`), so the rounded result is the correctly rounded value for any `n2` within one of the true
    floor, which `w0 >= 128` bits (`x` exponent <= 62, else `to_i64` fails and both give `None`, `517-519`) always gives. Checked, not assumed: 720 `kelvin_debye` calls (4 functions, `nu` 2^16 - 1 ... 2^40, `x/nu` 1/8 ... 2^30, `p` 64/200/700; 348 finite)
    return bit-identical results and flags under each of these four mutants (log `1820-zfuf-debye-diff.log`).
- num (Kelvin Debye) test: `kelvin_debye_answers_for_x_below_one` (`kelvin_debye.rs:513:12`, `w0 + exponent` -> `w0 * exponent`): at `x = 1/2` and `1/4` (exponent <= 0) the mutant's first-pass
  width is `0` and the call returns `None`; `ber_{131073}(x)` at 64 bits equals Arb bit for bit (sign, exponent, word). Red under the mutant, green on HEAD. (The earlier equivalence of the `-` mutant at the same site stands:
  with `x` of exponent <= 62 the width stays above 194; the grid for it had no `x < 1`, and `w0 - max(exponent, 0)` equals `w0` there.)
- num (Kelvin Debye) mutants `538:46` (`DEBYE_ROUND_BITS + 1 - wi` -> `- 1`, `* 1`), `539:46` (`i64::MIN / 4` -> `% 4`) and `548:25` (match guard `!c.is_zero()` -> `true`) are equivalent in output:
  - `538:46`: `ed_r` is the claimed exponent of the relative error of `M`. The rounding bound is `|ΔL| <= A 2^(8+10-w)` (`kelvin_debye.rs:338-343`), so claims `A 2^(19-w)` (`- 1`) and `A 2^(20-w)` (`* 1`)
    are still above it; a sound claim only changes how soon `ziv_round` accepts, and the accepted value is the correctly rounded one either way (`catalog.rs:883`).
  - `539:46`: the branch `b.is_zero()` is never taken: `b = om * e` (`debye_bound`, `kelvin_debye.rs:~275-278`) with `om = omega * nu^-n`, `omega >= 2 * maj(P_n) > 0` (`P_n` is nonzero, every `J_k` bound is positive:
    `tot >= 1` or a quotient `> 0`), `nu^-n >= 2^-384` for `nu >= 2^16`, `n <= 24`, and every step rounds up, so `b > 0`; `i64::MIN % 4 == 0` against `i64::MIN / 4` is then never used.
  - `548:25`: `ziv_round` never accepts a zero value (`!v.is_zero()` at `catalog.rs:883`), and `good` is used only there and in the widening step; `c` zero would be rejected whatever `good` is, so only the widening schedule could differ.
  - A differential dump over 144 `kelvin_debye` calls at `x` = 1/4 ... 100 (4 functions, `nu` 2^17+1, 2^20, 2^24, `p` 64/200) is bit-identical to HEAD under the `538` (both), `539` and `548` mutants (log `1844-zfuf-debye-diff3b.log`).
- num (Kelvin Debye) mutant `549:18` (`_ => -1` -> `1`, the `good` of a zero or non-finite component) is equivalent in output for the same reason as `548:25`: `ziv_round` rejects a zero value (`catalog.rs:883`) and a non-finite one (`catalog.rs:879-881`)
  whatever `good` is, and `good` otherwise only sets the widening step (`catalog.rs:886-888`: `short = p + 2w - good` is `p + 129` against `p + 127`, then `max(.., wp/2)`), so only the schedule differs.
- num (0F1) test: `hypgeom_0f1_sum_switches_at_four_terms` (`hypgeom_pfq.rs:223:14` `||` -> `&&`, `223:10` `<` -> `==` and `>`, in `if n < 4 || p < 128`). `a = 2 + i`, `z = 5 - 4 i`, `p = 128`: `n = 2, 3` must equal the
  forward sum, `n = 4, 5` the binary-splitting sum, and the two sums are asserted to differ (last bits, RoundingMode::None). Red under all three mutants (at `n = 2`: not the forward sum), green on HEAD. This pins the
  private helper; both sums compute the same series, so callers see only the last bits of the working precision, which Ziv covers.
- num (0F1): the `<` -> `<=` mutant at the same site (`hypgeom_pfq.rs:223:10`, `n <= 4 || p < 128`) is killed by the same test (red at `n = 4`: not the binary-splitting sum).
- num (0F1): the `p < 128` -> `p == 128` mutant (`hypgeom_pfq.rs:223:19`) is killed by the same test (red at `n = 4`, `p = 128`).
- num (0F1) test: `hypgeom_0f1_sum_switches_at_128_bits` (`hypgeom_pfq.rs:223:19`, `p < 128` -> `==` and `>`): `p = 64` and `p = 192`, `n = 4, 5`: forward at 64 bits, binary splitting at 192. Red under both mutants (at `p = 64`, `n = 4`: not
  the forward sum), green on HEAD.
- num (0F1): the `p < 128` -> `p <= 128` mutant (`hypgeom_pfq.rs:223:19`) is killed by `hypgeom_0f1_sum_switches_at_four_terms` (its `p = 128`, `n = 4` row; red: not the binary-splitting sum).
