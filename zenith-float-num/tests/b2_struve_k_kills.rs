//! B2 (skipped-file mutants, catalog_aws.rs struve_k_integral / panel_integral): struve_h at z = 20, 40, 80 for
//! nu = -3/4, -5/4, -9/4 (Gamma(nu + 1/2) < 0 for the first and last), 1/4 and 3/2, p = 64, ToEven, against mpmath
//! 1.3.0 struveh at 1200 bits rounded by mpf_pos (ww/struve-h-gold.py).

use zenith_float_num::{Consts, ExactNum, RoundingMode};

/// (4 nu, z, negative?, mantissa, exponent): want = +/- mantissa 2^exponent.
const GOLD: [(i64, u64, bool, u64, i64); 15] = [
    (-3, 20, false, 13014366472350162093, -66),
    (-3, 40, false, 15819250936771095271, -68),
    (-3, 80, true, 12663869638857425839, -67),
    (-5, 20, false, 9220429123077131901, -66),
    (-5, 40, true, 6471839129214199343, -67),
    (-5, 80, true, 782427852380490485, -64),
    (-9, 20, true, 10152049462933322267, -66),
    (-9, 40, true, 2147084983219632661, -64),
    (-9, 80, false, 5860054558051194181, -66),
    (1, 20, false, 11216411116326928269, -67),
    (1, 40, false, 11971333048406508415, -66),
    (1, 80, false, 9948596574686521673, -71),
    (6, 20, false, 15002032544451466703, -63),
    (6, 40, false, 5613318722868563633, -61),
    (6, 80, false, 16870227384084666271, -62),
];

#[test]
fn struve_h_at_large_z_matches_mpmath() -> Result<(), zenith_float_num::Error> {
    let mut cc = Consts::new()?;
    let mut bad = Vec::new();
    for (nu4, z, neg, man, ex) in GOLD {
        let nu = ExactNum::from_u64(nu4.unsigned_abs(), 64).ldexp(-2, 64, RoundingMode::None);
        let nu = if nu4 < 0 { -nu } else { nu };
        let zz = ExactNum::from_u64(z, 64);
        let got = zz.struve_h(&nu, 64, RoundingMode::ToEven, &mut cc);
        let mag = ExactNum::from_u64(man, 64).ldexp(ex, 64, RoundingMode::None);
        let want = if neg { -mag } else { mag };
        if got.compare(&want) != Some(0) || got.is_negative() != neg {
            bad.push(format!(
                "struve_h(nu={nu4}/4; z={z}): got {got:?} want {want:?}"
            ));
        }
    }
    assert!(
        bad.is_empty(),
        "{} of 15 differ:\n{}",
        bad.len(),
        bad.join("\n")
    );
    Ok(())
}
