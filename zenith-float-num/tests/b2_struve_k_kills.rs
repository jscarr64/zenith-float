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

/// catalog_aws.rs:364 (struve_at_zero, nu == -1 -> !=): H_{-1}(0) = 2/pi, correctly rounded at p = 64 and 128 in
/// ToEven (mpmath 1.3.0, 400 bits, mpf_pos; ww/two-over-pi-gold.py). The heavy MAX case of b3_catalog_aws_doors is
/// #[ignore], so the default suite never reached this branch.
#[test]
fn struve_h_at_zero_for_nu_minus_one_is_two_over_pi() -> Result<(), zenith_float_num::Error> {
    let mut cc = Consts::new()?;
    let minus_one = -ExactNum::from_u8(1, 64);
    let gold: [(usize, u128, i64); 2] = [
        (64, 5871781006564002453, -63),
        (128, 216630482969909636093804454941121895873, -128),
    ];
    for (p, man, ex) in gold {
        let got = ExactNum::from_u8(0, p).struve_h(&minus_one, p, RoundingMode::ToEven, &mut cc);
        let hi = ExactNum::from_u64((man >> 64) as u64, 256).ldexp(64, 256, RoundingMode::None);
        let lo = ExactNum::from_u64(man as u64, 256);
        let want =
            ExactNum::add_ref(&hi, &lo, 256, RoundingMode::None).ldexp(ex, 256, RoundingMode::None);
        assert!(
            got.compare(&want) == Some(0) && !got.is_negative(),
            "p={p}: got {got:?} want {want:?}"
        );
    }
    Ok(())
}

/// catalog_aws.rs anger_a_* / anger_weber_connection: anger_j and weber_e at nu = 1/4, -3/4, 5/2, 7/4, -9/4 and
/// z = 1/2, 3, 10, 25, p = 64, ToEven, against mpmath 1.3.0 angerj / webere at 800 bits rounded by mpf_pos
/// (ww/anger-weber-gold.py). Row: (4 nu, 2 z, anger?, negative?, mantissa, exponent).
const AW_GOLD: [(i64, u64, bool, bool, u64, i64); 40] = [
    (1, 1, true, false, 17722924807898314465, -64),
    (1, 1, false, false, 5005162711893238175, -66),
    (1, 6, true, true, 10458170889411040983, -68),
    (1, 6, false, true, 11413163025940955497, -64),
    (1, 20, true, true, 6811445761167724565, -65),
    (1, 20, false, true, 14685262606897837423, -66),
    (1, 50, true, false, 14561665842214457067, -68),
    (1, 50, false, false, 4892661265880355093, -65),
    (-3, 1, true, false, 33367256736371389, -60),
    (-3, 1, false, true, 3579121583889181657, -62),
    (-3, 6, true, true, 4899947673456923101, -63),
    (-3, 6, false, false, 10640345111792483681, -66),
    (-3, 20, true, true, 3024832403409124589, -64),
    (-3, 20, false, false, 944756078588993873, -62),
    (-3, 50, true, false, 5338845702975797853, -65),
    (-3, 50, false, true, 13300326900865408547, -68),
    (10, 1, true, false, 16751934007928431093, -67),
    (10, 1, false, false, 12448392574062087599, -66),
    (10, 6, true, false, 17327279726537293509, -65),
    (10, 6, false, false, 15856490687112124769, -67),
    (10, 20, true, false, 8190285817050349217, -65),
    (10, 20, false, false, 9045776428430624383, -66),
    (10, 50, true, false, 16055186043794364087, -70),
    (10, 50, false, true, 3210931258918420671, -64),
    (7, 1, true, true, 12597914300126242379, -68),
    (7, 1, false, false, 12218205819964101849, -66),
    (7, 6, true, false, 16577669571064142685, -65),
    (7, 6, false, true, 13918555138282632025, -66),
    (7, 20, true, false, 8187665142509932809, -65),
    (7, 20, false, true, 1269303484392457651, -63),
    (7, 50, true, true, 5567004133674428903, -65),
    (7, 50, false, true, 869827462272534329, -63),
    (-9, 1, true, false, 5497287012721850707, -65),
    (-9, 1, false, false, 6918760308875945723, -69),
    (-9, 6, true, false, 6479978941027622545, -64),
    (-9, 6, false, true, 814715358357779323, -61),
    (-9, 20, true, false, 3770351567219700285, -64),
    (-9, 20, false, true, 2936069579780084415, -64),
    (-9, 50, true, true, 5727923924561978183, -65),
    (-9, 50, false, true, 6498837500362471957, -66),
];

#[test]
fn anger_j_and_weber_e_match_mpmath() -> Result<(), zenith_float_num::Error> {
    let mut cc = Consts::new()?;
    let mut bad = Vec::new();
    for (nu4, z2, anger, neg, man, ex) in AW_GOLD {
        let nu = ExactNum::from_u64(nu4.unsigned_abs(), 64).ldexp(-2, 64, RoundingMode::None);
        let nu = if nu4 < 0 { -nu } else { nu };
        let z = ExactNum::from_u64(z2, 64).ldexp(-1, 64, RoundingMode::None);
        let got = if anger {
            z.anger_j(&nu, 64, RoundingMode::ToEven, &mut cc)
        } else {
            z.weber_e(&nu, 64, RoundingMode::ToEven, &mut cc)
        };
        let mag = ExactNum::from_u64(man, 64).ldexp(ex, 64, RoundingMode::None);
        let want = if neg { -mag } else { mag };
        if got.compare(&want) != Some(0) || got.is_negative() != neg {
            let f = if anger { "anger_j" } else { "weber_e" };
            bad.push(format!(
                "{f}(nu={nu4}/4; z={z2}/2): got {got:?} want {want:?}"
            ));
        }
    }
    assert!(
        bad.is_empty(),
        "{} of 40 differ:\n{}",
        bad.len(),
        bad.join("\n")
    );
    Ok(())
}
