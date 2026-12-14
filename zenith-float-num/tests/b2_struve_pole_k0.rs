//! struve_h at the exact poles nu = -5/2, -7/2, -9/2 (2 nu odd, nu + 3/2 a non-positive integer): the leading
//! nonzero series term is k0 = m + 1 with m = (-2 nu - 3) / 2. Expected values: mpmath 1.3.0 struveh at 600 bits,
//! rounded by mpf_pos to 64 bits ('n', 'c', 'f'), ww/pole-k0-gold.py.

use std::ops::Neg;
use zenith_float_num::{Consts, ExactNum, RoundingMode as R};

fn num(man: u128, ex: i64) -> ExactNum {
    let hi = ExactNum::from_u64((man >> 64) as u64, 128).ldexp(64, 128, R::ToEven);
    hi.add(&ExactNum::from_u64(man as u64, 128), 128, R::ToEven)
        .ldexp(ex, 128, R::ToEven)
}

#[test]
fn struve_h_exact_pole_leading_term_matches_mpmath() -> Result<(), zenith_float_num::Error> {
    let mut cc = Consts::new()?;
    let gold: [(u64, &str, R, bool, u128, i64); 18] = [
        (5, "tiny", R::ToEven, false, 7849798556530455949u128, -167),
        (5, "tiny", R::Up, false, 15699597113060911899u128, -168),
        (5, "tiny", R::Down, false, 7849798556530455949u128, -167),
        (5, "eighth", R::ToEven, false, 11088907122448204447u128, -75),
        (5, "eighth", R::Up, false, 346528347576506389u128, -70),
        (5, "eighth", R::Down, false, 11088907122448204447u128, -75),
        (7, "tiny", R::ToEven, true, 17942396700641042169u128, -211),
        (7, "tiny", R::Up, true, 17942396700641042169u128, -211),
        (7, "tiny", R::Down, true, 8971198350320521085u128, -210),
        (7, "eighth", R::ToEven, true, 12676181101819832993u128, -81),
        (7, "eighth", R::Up, true, 396130659431869781u128, -76),
        (7, "eighth", R::Down, true, 12676181101819832993u128, -81),
        (9, "tiny", R::ToEven, false, 1993599633404560241u128, -251),
        (9, "tiny", R::Up, false, 15948797067236481929u128, -254),
        (9, "tiny", R::Down, false, 1993599633404560241u128, -251),
        (9, "eighth", R::ToEven, false, 5634747687218015035u128, -86),
        (9, "eighth", R::Up, false, 5634747687218015035u128, -86),
        (9, "eighth", R::Down, false, 11269495374436030069u128, -87),
    ];
    let mut bad = Vec::new();
    for (nn, zl, rm, neg, man, ex) in gold {
        let nu = ExactNum::from_u64(nn, 64)
            .div(&ExactNum::from_u8(2, 64), 64, R::ToEven)
            .neg();
        let z = if zl == "tiny" {
            ExactNum::from_u8(1, 64).ldexp(-40, 64, R::ToEven)
        } else {
            ExactNum::from_u8(1, 64).div(&ExactNum::from_u8(8, 64), 64, R::ToEven)
        };
        let got = z.struve_h(&nu, 64, rm, &mut cc);
        let w = num(man, ex);
        let w = if neg { w.neg() } else { w };
        if got.is_nan() || got.compare(&w) != Some(0) {
            bad.push(format!("nu=-{nn}/2 z={zl} {rm:?}: got {got:?} want {w:?}"));
        }
    }
    assert!(bad.is_empty(), "{} wrong:\n{}", bad.len(), bad.join("\n"));
    Ok(())
}
