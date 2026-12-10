### Kelvin / complex J_nu: the I_nu fallback refuses by cost instead of running unbounded

- Where the Hankel expansion diverges, `J_nu` falls back to the `I_nu` power series. That fallback now refuses with
  `NaN(PrecisionRetryExhausted)` before summing when it would need more than 2^24 terms, or when log2(terms) plus the
  bit length of the cancellation guard passes 32. Terms count up to the peak (`min(|z|/2, |z|^2/(4 nu))` for real
  `nu >= 0`) and through the tail needed to fall the working bits.
  - Before: `nu >= 2^32` at `x < 2^61` walked up to `u32::MAX` terms; `nu = x = 2^20` grew past 5.6 GB in 300 s;
    `nu = 2^20`, `x = 2^18` refused only after 29-37 s; `nu = 2^31..2^40` at `x = 2^20` did not return.
  - After: those refuse in under 10 ms. Cells inside the cap still compute (e.g. `nu = 2^10..2^16` at `x = 2^16`,
    `nu = 2^20` at `x = 2^17`, 4-6 s).
- `(z/2)^nu / Gamma(nu + 1)` is computed at the working precision plus 64 plus the bit length of `nu`'s exponent. Only
  the 0F1 sum carries the cancellation guard. `Gamma(2^20 + 1)` used to run at 757,120 bits.
- Every sourced value row and pin (Arb with Debye, mpmath or a reflection as the second source) is bit-identical. A
  p = 1..16 ToEven enumeration of ber/bei/ker/kei over 16 orders and 13 arguments against Arb showed no value changed
  from the previous commit.
- Two-source rows the library cannot reach yet (`nu >= 2^32` at `x = 2^60`, `nu = 2^19..2^21` near `x = 2^18`) are
  listed as pending values in `tests/contract/kelvin_large_nu_rows.tsv`, not as accepted refusals.
