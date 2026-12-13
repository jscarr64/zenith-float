//! B2 (Cassie zf63 mut-core): complex_ball.rs CB::sqrt, && -> || (test at the end), and macro_util.rs
//! check_exponent_range, < -> <= at the lower edge.
//! An exponent equal to emin is inside the range, so the value comes back unchanged; one below
//! emin flushes to zero. Both signs, at the first and last exponents of a few ranges.

use zenith_float_num::macro_util::check_exponent_range;
use zenith_float_num::{Consts, ExactComplex, ExactNum, RoundingMode};

fn at_exp(e: i64, neg: bool) -> ExactNum {
    // 1 has exponent 1; ldexp by e - 1 gives exponent e.
    let x = ExactNum::from_u8(3, 64).ldexp(e - 2, 64, RoundingMode::None);
    if neg {
        -x
    } else {
        x
    }
}

#[test]
fn exponent_at_emin_is_kept_and_below_flushes() {
    for (emin, emax) in [(-10, 10), (-1, 0), (0, 5), (-1000, 1000)] {
        for neg in [false, true] {
            let kept = check_exponent_range(at_exp(emin, neg), emin, emax);
            assert_eq!(
                kept.exponent(),
                Some(emin),
                "emin={emin} neg={neg}: {kept:?}"
            );
            assert!(
                kept.compare(&at_exp(emin, neg)) == Some(0),
                "emin={emin} neg={neg}"
            );
            let top = check_exponent_range(at_exp(emax, neg), emin, emax);
            assert_eq!(top.exponent(), Some(emax), "emax={emax} neg={neg}: {top:?}");
            let low = check_exponent_range(at_exp(emin - 1, neg), emin, emax);
            assert!(low.is_zero(), "emin-1={} neg={neg}: {low:?}", emin - 1);
            let high = check_exponent_range(at_exp(emax + 1, neg), emin, emax);
            assert!(
                high.is_inf() && high.is_negative() == neg,
                "emax+1 neg={neg}: {high:?}"
            );
        }
    }
}

/// complex_ball.rs CB::sqrt (&& -> || on "the imaginary ball is exactly zero"): an exact non-zero imaginary part must
/// give u = |y| / (2t), not 0. asin and acosh take sqrt(1 - z^2) and sqrt(z -/+ 1) in their ball path; both parts at
/// p = 64 and 128, ToEven, against mpmath 1.3.0 at 3000 bits rounded by mpf_pos (ww/cb-sqrt-gold.py).
/// Row: (re, im, k, asin?, real part?, p, negative?, mantissa, exponent):
/// z = (re + i im) 2^k, want = +/- mantissa 2^exponent.
type GoldRow = (i64, i64, i64, bool, bool, usize, bool, u128, i64);
const CB_GOLD: [GoldRow; 48] = [
    (
        1,
        1,
        -1,
        true,
        true,
        64,
        false,
        16686129529305570705_u128,
        -65,
    ),
    (
        1,
        1,
        -1,
        true,
        true,
        128,
        false,
        153902380503933743186794065487854866107_u128,
        -128,
    ),
    (
        1,
        1,
        -1,
        true,
        false,
        64,
        false,
        9788534729386226969_u128,
        -64,
    ),
    (
        1,
        1,
        -1,
        true,
        false,
        128,
        false,
        45141648752401377976371210932846651867_u128,
        -126,
    ),
    (
        1,
        1,
        -1,
        false,
        true,
        64,
        false,
        9788534729386226969_u128,
        -64,
    ),
    (
        1,
        1,
        -1,
        false,
        true,
        128,
        false,
        45141648752401377976371210932846651867_u128,
        -126,
    ),
    (
        1,
        1,
        -1,
        false,
        false,
        64,
        false,
        10316506533827853009_u128,
        -63,
    ),
    (
        1,
        1,
        -1,
        false,
        false,
        128,
        false,
        47576488941068703842880765136635065693_u128,
        -125,
    ),
    (
        -3,
        1,
        -2,
        true,
        true,
        64,
        true,
        14488038916154245685_u128,
        -64,
    ),
    (
        -3,
        1,
        -2,
        true,
        true,
        128,
        true,
        267257146016241686964920093290467695825_u128,
        -128,
    ),
    (
        -3,
        1,
        -2,
        true,
        false,
        64,
        false,
        3196577161300663915_u128,
        -63,
    ),
    (
        -3,
        1,
        -2,
        true,
        false,
        128,
        false,
        235865763225513294137944142764154484399_u128,
        -129,
    ),
    (
        -3,
        1,
        -2,
        false,
        true,
        64,
        false,
        3196577161300663915_u128,
        -63,
    ),
    (
        -3,
        1,
        -2,
        false,
        true,
        128,
        false,
        235865763225513294137944142764154484399_u128,
        -129,
    ),
    (
        -3,
        1,
        -2,
        false,
        false,
        64,
        false,
        1358253648389460533_u128,
        -59,
    ),
    (
        -3,
        1,
        -2,
        false,
        false,
        128,
        false,
        200442859512181265223690069967850771869_u128,
        -126,
    ),
    (
        1,
        -12,
        -2,
        true,
        true,
        64,
        false,
        1455766870818705689_u128,
        -64,
    ),
    (
        1,
        -12,
        -2,
        true,
        true,
        128,
        false,
        214833271175821260496866721927089249629_u128,
        -131,
    ),
    (
        1,
        -12,
        -2,
        true,
        false,
        64,
        true,
        16799488204494287113_u128,
        -63,
    ),
    (
        1,
        -12,
        -2,
        true,
        false,
        128,
        true,
        4842122804337632918229150245827325429_u128,
        -121,
    ),
    (
        1,
        -12,
        -2,
        false,
        true,
        64,
        false,
        16799488204494287113_u128,
        -63,
    ),
    (
        1,
        -12,
        -2,
        false,
        true,
        128,
        false,
        4842122804337632918229150245827325429_u128,
        -121,
    ),
    (
        1,
        -12,
        -2,
        false,
        false,
        64,
        true,
        1720019435093111605_u128,
        -60,
    ),
    (
        1,
        -12,
        -2,
        false,
        false,
        128,
        true,
        253830066567752858183865923170024617723_u128,
        -127,
    ),
    (
        8,
        1,
        -1,
        true,
        true,
        64,
        false,
        6652247656848603081_u128,
        -62,
    ),
    (
        8,
        1,
        -1,
        true,
        true,
        128,
        false,
        61356155020410109907088106725667471487_u128,
        -125,
    ),
    (
        8,
        1,
        -1,
        true,
        false,
        64,
        false,
        1194404311762223303_u128,
        -59,
    ),
    (
        8,
        1,
        -1,
        true,
        false,
        128,
        false,
        88131482638451713636523742958429038697_u128,
        -125,
    ),
    (
        8,
        1,
        -1,
        false,
        true,
        64,
        false,
        1194404311762223303_u128,
        -59,
    ),
    (
        8,
        1,
        -1,
        false,
        true,
        128,
        false,
        88131482638451713636523742958429038697_u128,
        -125,
    ),
    (
        8,
        1,
        -1,
        false,
        false,
        64,
        false,
        9468348819656316185_u128,
        -66,
    ),
    (
        8,
        1,
        -1,
        false,
        false,
        128,
        false,
        87330103738404989346270665551191239509_u128,
        -129,
    ),
    (
        -1,
        -1,
        0,
        true,
        true,
        64,
        true,
        12289948303002920665_u128,
        -64,
    ),
    (
        -1,
        -1,
        0,
        true,
        true,
        128,
        true,
        226709531024615887556252055605225659437_u128,
        -128,
    ),
    (
        -1,
        -1,
        0,
        true,
        false,
        64,
        true,
        9788534729386226969_u128,
        -63,
    ),
    (
        -1,
        -1,
        0,
        true,
        false,
        128,
        true,
        45141648752401377976371210932846651867_u128,
        -125,
    ),
    (
        -1,
        -1,
        0,
        false,
        true,
        64,
        false,
        9788534729386226969_u128,
        -63,
    ),
    (
        -1,
        -1,
        0,
        false,
        true,
        128,
        false,
        45141648752401377976371210932846651867_u128,
        -125,
    ),
    (
        -1,
        -1,
        0,
        false,
        false,
        64,
        true,
        10316506533827853009_u128,
        -62,
    ),
    (
        -1,
        -1,
        0,
        false,
        false,
        128,
        true,
        47576488941068703842880765136635065693_u128,
        -124,
    ),
    (
        3,
        5,
        -3,
        true,
        true,
        64,
        false,
        5877352388104385131_u128,
        -64,
    ),
    (
        3,
        5,
        -3,
        true,
        true,
        128,
        false,
        216836030668734494011920276517095671625_u128,
        -129,
    ),
    (
        3,
        5,
        -3,
        true,
        false,
        64,
        false,
        11400493135472151451_u128,
        -64,
    ),
    (
        3,
        5,
        -3,
        true,
        false,
        128,
        false,
        52575494796034333541960205872846252141_u128,
        -126,
    ),
    (
        3,
        5,
        -3,
        false,
        true,
        64,
        false,
        11400493135472151451_u128,
        -64,
    ),
    (
        3,
        5,
        -3,
        false,
        true,
        128,
        false,
        52575494796034333541960205872846252141_u128,
        -126,
    ),
    (
        3,
        5,
        -3,
        false,
        false,
        64,
        false,
        11549362722102053119_u128,
        -63,
    ),
    (
        3,
        5,
        -3,
        false,
        false,
        128,
        false,
        213048138349058063461940024161193777919_u128,
        -127,
    ),
];

fn dyadic(n: i64, k: i64) -> ExactNum {
    let m = ExactNum::from_u64(n.unsigned_abs(), 128).ldexp(k, 128, RoundingMode::None);
    if n < 0 {
        -m
    } else {
        m
    }
}

fn from_u128(m: u128, e: i64) -> ExactNum {
    let hi = ExactNum::from_u64((m >> 64) as u64, 256).ldexp(64, 256, RoundingMode::None);
    let lo = ExactNum::from_u64(m as u64, 256);
    ExactNum::add_ref(&hi, &lo, 256, RoundingMode::None).ldexp(e, 256, RoundingMode::None)
}

#[test]
fn complex_asin_and_acosh_with_an_exact_imaginary_part_match_mpmath(
) -> Result<(), zenith_float_num::Error> {
    let mut cc = Consts::new()?;
    let mut bad = Vec::new();
    for (re, im, k, asin, real, p, neg, man, ex) in CB_GOLD {
        let z = ExactComplex::new(dyadic(re, k), dyadic(im, k));
        let w = if asin {
            z.asin(p, RoundingMode::ToEven, &mut cc)
        } else {
            z.acosh(p, RoundingMode::ToEven, &mut cc)
        };
        let got = if real { w.re() } else { w.im() };
        let mag = from_u128(man, ex);
        let want = if neg { -mag } else { mag };
        if got.compare(&want) != Some(0) || got.is_negative() != neg {
            bad.push(format!(
                "{} z=({re}+{im}i)2^{k} p={p} {}: got {got:?} want {want:?}",
                if asin { "asin" } else { "acosh" },
                if real { "re" } else { "im" }
            ));
        }
    }
    assert!(
        bad.is_empty(),
        "{} of 48 differ:\n{}",
        bad.len(),
        bad.join("\n")
    );
    Ok(())
}

/// defs.rs:88 (MAX_INTERNAL_WORKING_WIDTH = (1 << 60) - 1; - -> + and - -> /): the working-width ceiling that
/// zenith-float-bound reads through working_width::MAX_WORKING_WIDTH is the documented 2^60 - 1, an all-ones width
/// whose double plus EXPONENT_MAX still fits i64.
#[test]
fn max_working_width_is_two_to_the_sixty_minus_one() {
    use zenith_float_num::working_width::MAX_WORKING_WIDTH;
    use zenith_float_num::EXPONENT_MAX;
    assert_eq!(MAX_WORKING_WIDTH as u64, (1u64 << 60) - 1);
    assert!((MAX_WORKING_WIDTH as u64 + 1).is_power_of_two());
    assert!(EXPONENT_MAX as i128 + 2 * MAX_WORKING_WIDTH as i128 <= i64::MAX as i128);
}
