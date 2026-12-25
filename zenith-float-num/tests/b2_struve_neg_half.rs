//! struve_h at nu = -1/2, -3/2, -5/2 and -7/2, with z = 1/8, 10, 50, 70, 100 and 1000, in ToEven, Up and Down.
//! Before the fix it returned NaN(InvalidArgument) at z >= 50, because 11.5.2 needs Gamma(nu + 1/2), which is a
//! pole there. Expected values: mpmath 1.3.0 struveh at 600 bits, which equals (-1)^n J_{n+1/2}(z) (DLMF 11.4.4)
//! exactly at that precision (ww/neghalf-gold.py).

use zenith_float_num::{Consts, ExactNum, RoundingMode as R};

static ROWS: [(u8, &str, R, bool, u128, i64); 72] = [
    (1, "50", R::ToEven, true, 17476198526216363427u128, -69),
    (1, "50", R::Up, true, 17476198526216363426u128, -69),
    (1, "50", R::Down, true, 17476198526216363427u128, -69),
    (1, "70", R::ToEven, false, 10891316237799374906u128, -67),
    (1, "70", R::Up, false, 10891316237799374906u128, -67),
    (1, "70", R::Down, false, 10891316237799374905u128, -67),
    (1, "100", R::ToEven, true, 11924604835980010448u128, -68),
    (1, "100", R::Up, true, 11924604835980010448u128, -68),
    (1, "100", R::Down, true, 11924604835980010449u128, -68),
    (1, "1000", R::ToEven, false, 12315498867383582810u128, -69),
    (1, "1000", R::Up, false, 12315498867383582811u128, -69),
    (1, "1000", R::Down, false, 12315498867383582810u128, -69),
    (1, "10", R::ToEven, true, 10128276016298845399u128, -66),
    (1, "10", R::Up, true, 10128276016298845398u128, -66),
    (1, "10", R::Down, true, 10128276016298845399u128, -66),
    (1, "e", R::ToEven, false, 10380379260268208621u128, -65),
    (1, "e", R::Up, false, 10380379260268208621u128, -65),
    (1, "e", R::Down, false, 10380379260268208620u128, -65),
    (3, "50", R::ToEven, false, 16155934864044072077u128, -67),
    (3, "50", R::Up, false, 16155934864044072078u128, -67),
    (3, "50", R::Down, false, 16155934864044072077u128, -67),
    (3, "70", R::ToEven, false, 17514799056577394646u128, -68),
    (3, "70", R::Up, false, 17514799056577394646u128, -68),
    (3, "70", R::Down, false, 17514799056577394645u128, -68),
    (3, "100", R::ToEven, false, 10213167182609147960u128, -67),
    (3, "100", R::Up, false, 10213167182609147960u128, -67),
    (3, "100", R::Down, false, 10213167182609147959u128, -67),
    (3, "1000", R::ToEven, false, 16727455703170425599u128, -70),
    (3, "1000", R::Up, false, 16727455703170425600u128, -70),
    (3, "1000", R::Down, false, 16727455703170425599u128, -70),
    (3, "10", R::ToEven, true, 14608529499772061458u128, -66),
    (3, "10", R::Up, true, 14608529499772061457u128, -66),
    (3, "10", R::Down, true, 14608529499772061458u128, -66),
    (3, "e", R::ToEven, true, 13854944361506632594u128, -70),
    (3, "e", R::Up, true, 13854944361506632593u128, -70),
    (3, "e", R::Down, true, 13854944361506632594u128, -70),
    (5, "50", R::ToEven, false, 13598774158845786128u128, -69),
    (5, "50", R::Up, false, 13598774158845786129u128, -69),
    (5, "50", R::Down, false, 13598774158845786128u128, -69),
    (5, "70", R::ToEven, true, 11266633360440319077u128, -67),
    (5, "70", R::Up, true, 11266633360440319076u128, -67),
    (5, "70", R::Down, true, 11266633360440319077u128, -67),
    (5, "100", R::ToEven, false, 11311814805023461570u128, -68),
    (5, "100", R::Up, false, 11311814805023461571u128, -68),
    (5, "100", R::Down, false, 11311814805023461570u128, -68),
    (5, "1000", R::ToEven, true, 12340590050938338449u128, -69),
    (5, "1000", R::Up, true, 12340590050938338448u128, -69),
    (5, "1000", R::Down, true, 12340590050938338449u128, -69),
    (5, "10", R::ToEven, false, 14510834866230463836u128, -66),
    (5, "10", R::Up, false, 14510834866230463836u128, -66),
    (5, "10", R::Down, false, 14510834866230463835u128, -66),
    (5, "e", R::ToEven, false, 11088907122448204447u128, -75),
    (5, "e", R::Up, false, 11088907122448204448u128, -75),
    (5, "e", R::Down, false, 11088907122448204447u128, -75),
    (7, "50", R::ToEven, true, 16495904218015216731u128, -67),
    (7, "50", R::Up, true, 16495904218015216730u128, -67),
    (7, "50", R::Down, true, 16495904218015216731u128, -67),
    (7, "70", R::ToEven, true, 15905280005085920492u128, -68),
    (7, "70", R::Up, true, 15905280005085920491u128, -68),
    (7, "70", R::Down, true, 15905280005085920492u128, -68),
    (7, "100", R::ToEven, true, 10495962552734734499u128, -67),
    (7, "100", R::Up, true, 10495962552734734498u128, -67),
    (7, "100", R::Down, true, 10495962552734734499u128, -67),
    (7, "1000", R::ToEven, true, 16604049802661042215u128, -70),
    (7, "1000", R::Up, true, 16604049802661042214u128, -70),
    (7, "1000", R::Down, true, 16604049802661042215u128, -70),
    (7, "10", R::ToEven, false, 14706224133313659079u128, -67),
    (7, "10", R::Up, false, 14706224133313659080u128, -67),
    (7, "10", R::Down, false, 14706224133313659079u128, -67),
    (7, "e", R::ToEven, true, 12676181101819832993u128, -81),
    (7, "e", R::Up, true, 12676181101819832992u128, -81),
    (7, "e", R::Down, true, 12676181101819832993u128, -81),
];

fn mk(neg: bool, man: u128, ex: i64) -> ExactNum {
    let hi = ExactNum::from_u64((man >> 64) as u64, 128).ldexp(64, 128, R::ToEven);
    let v = hi
        .add(&ExactNum::from_u64(man as u64, 128), 128, R::ToEven)
        .ldexp(ex, 128, R::ToEven);
    if neg {
        -v
    } else {
        v
    }
}

#[test]
fn struve_h_negative_half_integer_order_matches_mpmath() -> Result<(), zenith_float_num::Error> {
    let mut cc = Consts::new()?;
    let mut bad = Vec::new();
    for (n, zl, rm, wn, wm, we) in ROWS {
        let nu = -ExactNum::from_u8(n, 64).div(&ExactNum::from_u8(2, 64), 64, R::ToEven);
        let z = match zl {
            "e" => ExactNum::from_u8(1, 64).div(&ExactNum::from_u8(8, 64), 64, R::ToEven),
            _ => ExactNum::from_u64(zl.parse().unwrap_or(0), 64),
        };
        let got = z.struve_h(&nu, 64, rm, &mut cc);
        if got.is_nan() || got.compare(&mk(wn, wm, we)) != Some(0) {
            bad.push(format!(
                "nu=-{n}/2 z={zl} {rm:?}: got {got:?} want {wn} {wm} 2^{we}"
            ));
        }
    }
    assert!(bad.is_empty(), "{} wrong:\n{}", bad.len(), bad.join("\n"));
    Ok(())
}

/// struve_h(1000; 1) with 64-bit inputs: H_1(1000) is about 0.6118 (mpmath 1.3.0 struveh at 600 bits,
/// ww/h1000-gold.py). Rusty's NaN came from building the inputs at fewer than 64 bits: ExactNum::from_u64(x, p)
/// with p < 64 returned NaN(InvalidArgument) before the integer-constructor fix, and struve_h passed that NaN
/// on; tests/b2_struve_h1000_low_p.rs covers p < 64.
#[test]
fn struve_h_1_at_1000_matches_mpmath() -> Result<(), zenith_float_num::Error> {
    let mut cc = Consts::new()?;
    for (rm, wm, we) in [
        (R::ToEven, 11286383540266743506u128, -64),
        (R::Up, 11286383540266743507u128, -64),
        (R::Down, 11286383540266743506u128, -64),
    ] {
        let got =
            ExactNum::from_u64(1000, 64).struve_h(&ExactNum::from_u64(1, 64), 64, rm, &mut cc);
        assert!(
            !got.is_nan() && got.compare(&mk(false, wm, we)) == Some(0),
            "{rm:?}: got {got:?}"
        );
    }
    Ok(())
}
