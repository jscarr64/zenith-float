- num (Kelvin): large-order ber/bei/ker/kei. Three bounded paths replace refusals: the Hankel
  expansion for 2^60 <= x < 2^62 with nu^2/x <= 32 (DLMF 10.17.15 / 10.40.11 remainder), the
  I-series for nu >> x with a proven cancellation guard, and the Debye (Liouville-Green,
  exponential form) expansion of I_nu(nu z), K_nu(nu z) with Dunster's 2020 computable error bound
  (Proc. Roy. Soc. Edinburgh A 150, Theorem 1.1, §5), evaluated in exact dyadic arithmetic.
  The nu = 2^40, x = 2^62 cells now return their sourced signed overflow/underflow. 33 rows that
  were pinned as refusals are now answered and are held as `refuse_pending_ruling` until the
  two-source rule is settled for Debye-family checks.
