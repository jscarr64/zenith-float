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
