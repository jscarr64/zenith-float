//! Red: `riemann_zeta(1)` is `+Inf`, exact, in every rounding mode (POLE-08).
//!
//! On current main the kernel returns `NaN(InvalidArgument)` at the pole
//! (`zeta_real` → `InvalidArgument`; `specials_oracle::POLE08_ZETA_HELD` still
//! expects NaN). This test fails until the public result is `+Inf` and exact.
//! Precision list includes `MIN_PRECISION`, the `from_u8` 8-bit threshold, and
//! the 32-bit word/usize boundary. Uses `from_word`, not `from_u8`, at `p < 8`.

use zenith_float_num::{Consts, ExactNum, RoundingMode};

const MODES: [RoundingMode; 7] = [
    RoundingMode::ToEven,
    RoundingMode::ToOdd,
    RoundingMode::Up,
    RoundingMode::Down,
    RoundingMode::ToZero,
    RoundingMode::FromZero,
    RoundingMode::None,
];

/// Unit-test subset of the A-to-Z precision list (full grid, 2048+, MPFR/FLINT
/// and small-p neighbors wait for the green commit / scoped gate).
const PRECS: &[usize] = &[
    1, 2, 3, 4, 7, 8, 9, 31, 32, 33, 63, 64, 65, 127, 128, 129, 256, 511, 512, 513, 1024,
];

#[test]
fn riemann_zeta_at_one_is_pos_inf_exact_in_every_mode() -> Result<(), String> {
    let mut cc = Consts::new().map_err(|e| format!("{e:?}"))?;
    let mut fails = Vec::new();
    for &p in PRECS {
        let one = ExactNum::from_word(1, p);
        for &rm in &MODES {
            let z = one.riemann_zeta(p, rm, &mut cc);
            if !z.is_inf_pos() || z.inexact() || z.inexact_accumulated() || z.is_nan() {
                fails.push(format!(
                    "p={p} {rm:?}: got {z:?} inf_pos={} inexact={} acc={} nan={} err={:?}",
                    z.is_inf_pos(),
                    z.inexact(),
                    z.inexact_accumulated(),
                    z.is_nan(),
                    z.err()
                ));
            }
        }
    }
    if !fails.is_empty() {
        return Err(format!(
            "POLE-08: zeta(1) must be +Inf and exact in every mode; {} failures:\n{}",
            fails.len(),
            fails.join("\n")
        ));
    }
    Ok(())
}
