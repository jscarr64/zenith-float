//! Library fix for the p<8 `RoundingMode::None` unit-path refusal in
//! `pow`/`powi`/`powsi`, plus Cassie #47 nit 2 / P2+P20: pow domain-row
//! accounting, a negative-base integer-exponent value table, and the A-to-Z
//! edge list.
//!
//! FLINT `fmpq` golds were generated offline on 2026-12-03 (America/Chicago)
//! from Paul's pinned env `~/team-env/oracle-2026-10-30` (Python 3.12.14,
//! `python-flint==0.9.0`, `verify_env.sh` OK). They are stored as literals
//! below; these tests do not invoke Python at runtime.
//!
//! The grid exponent 1/3 is a rounded binary value, never an integer, so a
//! negative base to that exponent is a domain error, not a real cube root.

use crate::mpfr::common::{assert_exact_eq, conv_to_mpfr, mpfr_reference_with};
use crate::mpfr::retry_budget::{round_of, ternary};
use rug::float::Special;
use rug::ops::{AssignRound, Pow};
use zenith_float_num::{
    Consts, Error, ExactNum, RoundingMode, INF_NEG, INF_POS, MIN_PRECISION, WORD_BIT_SIZE,
};

type Res = Result<(), Box<dyn std::error::Error>>;

const MODES: [RoundingMode; 7] = [
    RoundingMode::None,
    RoundingMode::ToEven,
    RoundingMode::ToOdd,
    RoundingMode::Up,
    RoundingMode::Down,
    RoundingMode::ToZero,
    RoundingMode::FromZero,
];

/// Precision tiers: `MIN_PRECISION` (p=1), grid first (p=2), the 8-bit
/// `from_u8`/`from_i8` threshold (p=7, 8, 9), word boundaries, and the
/// practical grid maximum (p=4096). `MAX_PRECISION` is (2^60)-1 and is not a
/// compute precision.
const TIERS: [usize; 20] = [
    1, 2, 3, 4, 7, 8, 9, 63, 64, 65, 127, 128, 129, 256, 511, 512, 513, 1024, 1625, 4096,
];

fn storage(p: usize) -> usize {
    p.div_ceil(WORD_BIT_SIZE) * WORD_BIT_SIZE
}

fn exact_int(n: i64, p: usize) -> ExactNum {
    ExactNum::from_i64(n, storage(p))
}

fn exact_ratio(n: i64, d: i64, p: usize) -> ExactNum {
    let s = storage(p);
    exact_int(n, p).div(&ExactNum::from_i64(d, s), s, RoundingMode::ToEven)
}

fn to_mpfr(
    n: &ExactNum,
    p: usize,
    cc: &mut Consts,
) -> Result<rug::Float, Box<dyn std::error::Error>> {
    let s = storage(p);
    let bits = u32::try_from(s).map_err(|_| "precision does not fit u32")?;
    if n.is_nan() {
        return Ok(rug::Float::with_val(bits, Special::Nan));
    }
    if n.is_inf_pos() {
        return Ok(rug::Float::with_val(bits, Special::Infinity));
    }
    if n.is_inf_neg() {
        return Ok(rug::Float::with_val(bits, Special::NegInfinity));
    }
    conv_to_mpfr(s, n, cc)
}

fn mpfr_pow(
    base: &ExactNum,
    exp: &ExactNum,
    p: usize,
    rm: RoundingMode,
    cc: &mut Consts,
) -> Result<rug::Float, Box<dyn std::error::Error>> {
    let (want, _) = mpfr_pow_inexact(base, exp, p, rm, cc)?;
    Ok(want)
}

fn mpfr_pow_inexact(
    base: &ExactNum,
    exp: &ExactNum,
    p: usize,
    rm: RoundingMode,
    cc: &mut Consts,
) -> Result<(rug::Float, bool), Box<dyn std::error::Error>> {
    let fx = to_mpfr(base, p, cc)?;
    let fy = to_mpfr(exp, p, cc)?;
    mpfr_reference_with(p32_inner(p)?, rm, |r, rnd| {
        ternary(r.assign_round(rug::ops::Pow::pow(&fx, &fy), round_of(rnd)))
    })
}

fn p32_inner(p: usize) -> Result<u32, Box<dyn std::error::Error>> {
    u32::try_from(p).map_err(|_| "precision does not fit u32".into())
}

fn check_pow_vs_mpfr(
    base: &ExactNum,
    exp: &ExactNum,
    p: usize,
    rm: RoundingMode,
    cc: &mut Consts,
    info: &str,
) -> Res {
    let got = base.pow(exp, p, rm, cc);
    let want = mpfr_pow(base, exp, p, rm, cc)?;
    if want.is_nan() {
        assert!(got.is_nan(), "{info}: MPFR NaN, zenith {got:?}");
        // Domain-style MPFR NaN (finite negative base, non-integer exp, or similar)
        // must be a typed InvalidArgument on the zf side when the inputs were finite.
        if !base.is_nan() && !exp.is_nan() && !base.is_inf() && !exp.is_inf() {
            assert_eq!(
                got.err(),
                Some(Error::InvalidArgument),
                "{info}: typed InvalidArgument, got {:?}",
                got.err()
            );
        }
        return Ok(());
    }
    assert_exact_eq(&got, &want, p, info, cc)
}

fn bits_for_int(n: i64) -> usize {
    if n == 0 || n == -1 {
        1
    } else {
        i64::BITS as usize - n.unsigned_abs().leading_zeros() as usize + usize::from(n < 0)
    }
}

/// Offline FLINT fmpq golds: (label, base_n, base_d, exp, result_n, result_d).
/// Provenance: ~/team-env/oracle-2026-10-30, python-flint 0.9.0, `fmpq(n,d)**e`,
/// 2026-12-03 CST.
const FLINT_FMPQ_GOLDS: &[(&str, i64, i64, i64, i64, i64)] = &[
    ("(-7)^3", -7, 1, 3, -343, 1),
    ("(-7)^2", -7, 1, 2, 49, 1),
    ("(-7)^1", -7, 1, 1, -7, 1),
    ("(-7)^0", -7, 1, 0, 1, 1),
    ("7^3", 7, 1, 3, 343, 1),
    ("(-1)^3", -1, 1, 3, -1, 1),
    ("(-1)^2", -1, 1, 2, 1, 1),
    ("(-1)^1", -1, 1, 1, -1, 1),
    ("(-1)^0", -1, 1, 0, 1, 1),
    ("(-1)^(-1)", -1, 1, -1, -1, 1),
    ("(-3)^5", -3, 1, 5, -243, 1),
    ("(-3)^4", -3, 1, 4, 81, 1),
    ("(-1048577)^2", -1_048_577, 1, 2, 1_099_513_724_929, 1),
    ("(-3/4)^2", -3, 4, 2, 9, 16),
    ("(-3/4)^3", -3, 4, 3, -27, 64),
    ("(3/4)^2", 3, 4, 2, 9, 16),
    ("(-1/2)^3", -1, 2, 3, -1, 8),
    ("(-1/2)^4", -1, 2, 4, 1, 16),
    ("(5*2^-20)^2", 5, 1_048_576, 2, 25, 1_099_511_627_776),
];

fn gold_fits(p: usize, res_n: i64, res_d: i64) -> bool {
    // Enough bits for the integer (or dyadic) result plus a little headroom.
    let need = bits_for_int(res_n).max(bits_for_int(res_d)) + 2;
    p >= need
}

#[test]
fn pow_negative_base_integer_exponents_match_mpfr_and_flint_fmpq() -> Res {
    let mut cc = Consts::new()?;
    for &(label, bn, bd, e, rn, rd) in FLINT_FMPQ_GOLDS {
        for p in TIERS {
            let base = if bd == 1 { exact_int(bn, p) } else { exact_ratio(bn, bd, p) };
            let exp = exact_int(e, p);
            for rm in MODES {
                let info = format!("{label} p={p} {rm:?}");
                check_pow_vs_mpfr(&base, &exp, p, rm, &mut cc, &info)?;
                if gold_fits(p, rn, rd) && rm == RoundingMode::None {
                    let got = base.pow(&exp, p, rm, &mut cc);
                    let want = if rd == 1 { exact_int(rn, p) } else { exact_ratio(rn, rd, p) };
                    assert_eq!(
                        got.compare(&want),
                        Some(0),
                        "{info}: FLINT fmpq gold {rn}/{rd}, zenith {got:?} vs {want:?}"
                    );
                }
            }
        }
    }
    Ok(())
}

#[test]
fn pow_odd_even_integer_exponents_on_negative_bases_include_large() -> Res {
    let mut cc = Consts::new()?;
    let exponents: &[i64] = &[0, 1, -1, 2, 3, 63, 64, 65, 127, 128, 129];
    for p in TIERS {
        for &e in exponents {
            // -1 stays exact ±1 for any integer exponent.
            let base = exact_int(-1, p);
            let exp = exact_int(e, p);
            for rm in MODES {
                let info = format!("(-1)^{e} p={p} {rm:?}");
                check_pow_vs_mpfr(&base, &exp, p, rm, &mut cc, &info)?;
            }
            // -3 vs MPFR (may be inexact at small p). Skip huge magnitudes at p=1
            // only in the sense that MPFR still defines the rounded value.
            if e.unsigned_abs() <= 65 {
                let base3 = exact_int(-3, p);
                for rm in MODES {
                    check_pow_vs_mpfr(
                        &base3,
                        &exp,
                        p,
                        rm,
                        &mut cc,
                        &format!("(-3)^{e} p={p} {rm:?}"),
                    )?;
                }
            }
        }
    }
    Ok(())
}

#[test]
fn pow_pm1_integer_vs_non_integer_exponent() -> Res {
    let mut cc = Consts::new()?;
    for p in TIERS {
        let third = exact_ratio(1, 3, p);
        assert!(!third.is_int(), "1/3 at p={p} is not a real cube root");
        for rm in MODES {
            let one = exact_int(1, p);
            let mone = exact_int(-1, p);
            check_pow_vs_mpfr(
                &one,
                &exact_int(5, p),
                p,
                rm,
                &mut cc,
                &format!("1^5 p={p} {rm:?}"),
            )?;
            check_pow_vs_mpfr(
                &one,
                &third,
                p,
                rm,
                &mut cc,
                &format!("1^(1/3) p={p} {rm:?}"),
            )?;
            check_pow_vs_mpfr(
                &mone,
                &exact_int(4, p),
                p,
                rm,
                &mut cc,
                &format!("(-1)^4 p={p} {rm:?}"),
            )?;
            check_pow_vs_mpfr(
                &mone,
                &exact_int(5, p),
                p,
                rm,
                &mut cc,
                &format!("(-1)^5 p={p} {rm:?}"),
            )?;
            let got = exact_int(-1, p).pow(&third, p, rm, &mut cc);
            let info = format!("(-1)^(1/3) p={p} {rm:?}");
            assert!(got.is_nan(), "{info}: must be NaN, got {got:?}");
            assert_eq!(
                got.err(),
                Some(Error::InvalidArgument),
                "{info}: err() {:?}",
                got.err()
            );
        }
    }
    Ok(())
}

/// P20: `0^0 = 1`; `0^{>0}` is a signed zero; `0^{<0}` is signed Inf (a pole).
/// FLINT split, documented only: `fmpq(0)**-1` raises `ZeroDivisionError` and
/// `arb(0)**-1` is NaN; zenith-float follows P20 (signed Inf), not those.
#[test]
fn pow_zero_base_follows_p20() -> Res {
    let mut cc = Consts::new()?;
    for p in TIERS {
        for rm in MODES {
            let z = exact_int(0, p);
            let mut zneg = exact_int(0, p);
            zneg = -zneg;
            // 0^0 = 1
            let g = z.pow(&exact_int(0, p), p, rm, &mut cc);
            assert_eq!(
                g.compare(&exact_int(1, p)),
                Some(0),
                "0^0 p={p} {rm:?} {g:?}"
            );
            // 0^1 = +0, (-0)^1 = -0, 0^2 = +0, (-0)^2 = +0
            check_pow_vs_mpfr(
                &z,
                &exact_int(1, p),
                p,
                rm,
                &mut cc,
                &format!("0^1 p={p} {rm:?}"),
            )?;
            check_pow_vs_mpfr(
                &zneg,
                &exact_int(1, p),
                p,
                rm,
                &mut cc,
                &format!("(-0)^1 p={p} {rm:?}"),
            )?;
            check_pow_vs_mpfr(
                &z,
                &exact_int(2, p),
                p,
                rm,
                &mut cc,
                &format!("0^2 p={p} {rm:?}"),
            )?;
            check_pow_vs_mpfr(
                &zneg,
                &exact_int(2, p),
                p,
                rm,
                &mut cc,
                &format!("(-0)^2 p={p} {rm:?}"),
            )?;
            // 0^{-1}: +Inf (even if FLINT fmpq raises, arb is NaN)
            let g = z.pow(&exact_int(-1, p), p, rm, &mut cc);
            assert!(
                g.is_inf_pos(),
                "0^(-1) p={p} {rm:?} P20 signed Inf, got {g:?}"
            );
            let g = zneg.pow(&exact_int(-1, p), p, rm, &mut cc);
            assert!(
                g.is_inf_neg(),
                "(-0)^(-1) p={p} {rm:?} odd pole keeps the zero's sign, got {g:?}"
            );
            let g = z.pow(&exact_int(-2, p), p, rm, &mut cc);
            assert!(
                g.is_inf_pos(),
                "0^(-2) p={p} {rm:?} even pole is +Inf, got {g:?}"
            );
            let g = zneg.pow(&exact_int(-2, p), p, rm, &mut cc);
            assert!(
                g.is_inf_pos(),
                "(-0)^(-2) p={p} {rm:?} even pole is +Inf, got {g:?}"
            );
        }
    }
    Ok(())
}

#[test]
fn pow_inf_bases_and_exponents_all_modes() -> Res {
    let mut cc = Consts::new()?;
    // A focused Inf table at every required tier and mode, judged against MPFR.
    // Existing pow_specials.rs already covers p=64 ToEven more broadly.
    let finites: &[i64] = &[-2, -1, 0, 1, 2];
    // Include p=1 (min), the 8-bit constructor threshold, and word boundaries.
    for p in [1usize, 2, 7, 8, 9, 63, 64, 65, 127, 128, 129, 4096] {
        for rm in MODES {
            for &b in finites {
                let base = exact_int(b, p);
                for (el, exp) in [("+Inf", INF_POS), ("-Inf", INF_NEG)] {
                    let info = format!("pow({b}, {el}) p={p} {rm:?}");
                    check_pow_vs_mpfr(&base, &exp, p, rm, &mut cc, &info)?;
                }
            }
            for (bl, base) in [("+Inf", INF_POS), ("-Inf", INF_NEG)] {
                for &e in finites {
                    let info = format!("pow({bl}, {e}) p={p} {rm:?}");
                    check_pow_vs_mpfr(&base, &exact_int(e, p), p, rm, &mut cc, &info)?;
                }
            }
        }
    }
    Ok(())
}

#[test]
fn pow_nan_input_propagates_err() -> Res {
    let mut cc = Consts::new()?;
    for p in TIERS {
        for rm in MODES {
            let two = exact_int(2, p);
            let tagged = ExactNum::nan(Some(Error::DivisionByZero));
            let ia = ExactNum::nan(Some(Error::InvalidArgument));
            let g = two.pow(&tagged, p, rm, &mut cc);
            assert!(g.is_nan(), "pow(2, NaN(Div0)) p={p} {rm:?}");
            assert_eq!(
                g.err(),
                Some(Error::DivisionByZero),
                "pow(2, NaN(Div0)) must keep the operand err(), got {:?}",
                g.err()
            );
            let g = tagged.pow(&two, p, rm, &mut cc);
            assert!(g.is_nan(), "pow(NaN(Div0), 2) p={p} {rm:?}");
            assert_eq!(
                g.err(),
                Some(Error::DivisionByZero),
                "pow(NaN(Div0), 2) must keep the operand err(), got {:?}",
                g.err()
            );
            let g = ia.pow(&two, p, rm, &mut cc);
            assert_eq!(
                g.err(),
                Some(Error::InvalidArgument),
                "pow(NaN(IA), 2) p={p} {rm:?} got {:?}",
                g.err()
            );
        }
    }
    Ok(())
}

#[test]
fn pow_agrees_with_powsi_on_integer_exponents() -> Res {
    let mut cc = Consts::new()?;
    let ns: &[i64] = &[0, 1, -1, 2, 3, -2, -3, 63, 64];
    let bases: &[i64] = &[-7, -3, -1, 0, 1, 3, 7];
    for p in TIERS {
        for &b in bases {
            for &n in ns {
                for rm in MODES {
                    let base = exact_int(b, p);
                    let exp = exact_int(n, p);
                    let via_pow = base.pow(&exp, p, rm, &mut cc);
                    let via_powsi = base.powsi(n, p, rm);
                    let info = format!("pow vs powsi {b}^{n} p={p} {rm:?}");
                    if via_pow.is_nan() || via_powsi.is_nan() {
                        assert!(
                            via_pow.is_nan() && via_powsi.is_nan(),
                            "{info}: nan mismatch pow={via_pow:?} powsi={via_powsi:?}"
                        );
                        assert_eq!(via_pow.err(), via_powsi.err(), "{info}: err() mismatch");
                    } else if via_pow.is_inf() || via_powsi.is_inf() {
                        assert_eq!(via_pow.is_inf_pos(), via_powsi.is_inf_pos(), "{info}");
                        assert_eq!(via_pow.is_inf_neg(), via_powsi.is_inf_neg(), "{info}");
                    } else {
                        assert_eq!(
                            via_pow.compare(&via_powsi),
                            Some(0),
                            "{info}: pow={via_pow:?} powsi={via_powsi:?}"
                        );
                    }
                }
            }
        }
    }
    Ok(())
}

#[test]
fn pow_exact_dyadic_results() -> Res {
    let mut cc = Consts::new()?;
    // These are exact in binary at any p large enough (see gold_fits).
    let cases: &[(&str, i64, i64, i64, i64, i64)] = &[
        ("(3/4)^2", 3, 4, 2, 9, 16),
        ("(-3/4)^2", -3, 4, 2, 9, 16),
        ("(-3/4)^3", -3, 4, 3, -27, 64),
        ("(-1/2)^3", -1, 2, 3, -1, 8),
        ("(-1/2)^4", -1, 2, 4, 1, 16),
        ("2^3", 2, 1, 3, 8, 1),
        ("(-2)^3", -2, 1, 3, -8, 1),
        ("(-2)^4", -2, 1, 4, 16, 1),
    ];
    for p in TIERS {
        for rm in MODES {
            for &(lab, bn, bd, e, rn, rd) in cases {
                if !gold_fits(p, rn, rd) {
                    continue;
                }
                let base = if bd == 1 { exact_int(bn, p) } else { exact_ratio(bn, bd, p) };
                let got = base.pow(&exact_int(e, p), p, rm, &mut cc);
                let want = if rd == 1 { exact_int(rn, p) } else { exact_ratio(rn, rd, p) };
                assert_eq!(
                    got.compare(&want),
                    Some(0),
                    "{lab} p={p} {rm:?}: got {got:?} want {want:?}"
                );
            }
        }
    }
    Ok(())
}

#[test]
fn pow_exact_dyadic_none_is_exact_at_storage() -> Res {
    let mut cc = Consts::new()?;
    // Offline golds from FLINT fmpq (python-flint 0.9.0, ~/team-env/oracle-2026-10-30).
    // The eight p=4 dyadic None payloads that were 1 ulp low at storage precision
    // are the exact roots of 1/4 and 9/4 below, plus the p=7 and p=8 midpoints
    // (9/4)^(5/2) and (49/16)^(3/2).
    let cases: &[(&str, i64, i64, i64, i64, i64, i64)] = &[
        ("(9/4)^(3/2)", 9, 4, 3, 2, 27, 8),
        ("(9/4)^(5/2)", 9, 4, 5, 2, 243, 32),
        ("(49/16)^(3/2)", 49, 16, 3, 2, 343, 64),
        ("(1/4)^(-1/2)", 1, 4, -1, 2, 2, 1),
        ("(1/4)^(-5/2)", 1, 4, -5, 2, 32, 1),
        ("(1/4)^(-3/2)", 1, 4, -3, 2, 8, 1),
        ("(1/4)^(-7/2)", 1, 4, -7, 2, 128, 1),
        ("(9/4)^(1/2)", 9, 4, 1, 2, 3, 2),
        ("(9/4)^(7/2)", 9, 4, 7, 2, 2187, 128),
        ("(961/256)^(1/2)", 961, 256, 1, 2, 31, 16),
        ("(961/256)^(3/2)", 961, 256, 3, 2, 29791, 4096),
    ];
    for p in [4usize, 5, 6, 7, 8, 64] {
        for &(lab, bn, bd, en, ed, rn, rd) in cases {
            let base = exact_ratio(bn, bd, p);
            let expn = exact_ratio(en, ed, p);
            let got = base.pow(&expn, p, RoundingMode::None, &mut cc);
            let want = exact_ratio(rn, rd, p);
            assert!(
                !got.is_nan(),
                "{lab} p={p} None: NaN {got:?} err={:?}",
                got.err()
            );
            assert_eq!(
                got.compare(&want),
                Some(0),
                "{lab} p={p} None: got {got:?} want {want:?} (storage {})",
                storage(p)
            );
            assert!(
                !got.inexact(),
                "{lab} p={p} None: exact dyadic must not be inexact: {got:?}"
            );
        }
    }
    Ok(())
}

#[test]
fn pow_grid_first_and_last_iterations_pin_domain_and_value() -> Res {
    let mut cc = Consts::new()?;
    // First (p=2) and last (p=4096) iterations of the transcendental grid.
    for p in [2usize, 4096] {
        let third = exact_ratio(1, 3, p);
        assert!(!third.is_int());
        for rm in MODES {
            check_pow_vs_mpfr(
                &exact_int(7, p),
                &third,
                p,
                rm,
                &mut cc,
                &format!("grid edge pow(+7, 1/3) p={p} {rm:?}"),
            )?;
            let got = exact_int(-7, p).pow(&third, p, rm, &mut cc);
            let info = format!("grid edge pow(-7, 1/3) p={p} {rm:?}");
            assert!(got.is_nan(), "{info}");
            assert_eq!(
                got.err(),
                Some(Error::InvalidArgument),
                "{info} err={:?}",
                got.err()
            );
        }
    }
    Ok(())
}

#[test]
fn pow_min_precision_is_a_value_tier() -> Res {
    // MIN_PRECISION is 1. After the from_word unit-path fix, public pow at p=1
    // returns the MPFR/IEEE value wherever that value is representable (1^5,
    // (-1)^odd, (±1)^(±Inf), (±Inf)^0).
    let mut cc = Consts::new()?;
    let p = MIN_PRECISION;
    for rm in MODES {
        check_pow_vs_mpfr(
            &exact_int(1, p),
            &exact_int(5, p),
            p,
            rm,
            &mut cc,
            &format!("1^5 p=1 {rm:?}"),
        )?;
        check_pow_vs_mpfr(
            &exact_int(-1, p),
            &exact_int(1, p),
            p,
            rm,
            &mut cc,
            &format!("(-1)^1 p=1 {rm:?}"),
        )?;
        check_pow_vs_mpfr(
            &exact_int(1, p),
            &INF_POS,
            p,
            rm,
            &mut cc,
            &format!("1^(+Inf) p=1 {rm:?}"),
        )?;
        check_pow_vs_mpfr(
            &INF_POS,
            &exact_int(0, p),
            p,
            rm,
            &mut cc,
            &format!("(+Inf)^0 p=1 {rm:?}"),
        )?;
    }
    Ok(())
}

/// The former wrong-refusal pocket: |x|=1 odd integers, (±1)^(±Inf), and
/// (±Inf)^0 must match MPFR/IEEE at p=1, p=2, and the 8-bit threshold
/// (p=7, 8, 9), in every mode including None.
#[test]
fn pow_unit_path_small_p_none_matches_mpfr() -> Res {
    let mut cc = Consts::new()?;
    for p in [1usize, 2, 7, 8, 9] {
        for rm in MODES {
            let one = exact_int(1, p);
            let mone = exact_int(-1, p);
            check_pow_vs_mpfr(
                &one,
                &exact_int(5, p),
                p,
                rm,
                &mut cc,
                &format!("1^5 p={p} {rm:?}"),
            )?;
            check_pow_vs_mpfr(
                &mone,
                &exact_int(1, p),
                p,
                rm,
                &mut cc,
                &format!("(-1)^1 p={p} {rm:?}"),
            )?;
            check_pow_vs_mpfr(
                &mone,
                &exact_int(3, p),
                p,
                rm,
                &mut cc,
                &format!("(-1)^3 p={p} {rm:?}"),
            )?;
            check_pow_vs_mpfr(
                &mone,
                &exact_int(-1, p),
                p,
                rm,
                &mut cc,
                &format!("(-1)^(-1) p={p} {rm:?}"),
            )?;
            check_pow_vs_mpfr(
                &one,
                &INF_POS,
                p,
                rm,
                &mut cc,
                &format!("1^(+Inf) p={p} {rm:?}"),
            )?;
            check_pow_vs_mpfr(
                &one,
                &INF_NEG,
                p,
                rm,
                &mut cc,
                &format!("1^(-Inf) p={p} {rm:?}"),
            )?;
            check_pow_vs_mpfr(
                &mone,
                &INF_POS,
                p,
                rm,
                &mut cc,
                &format!("(-1)^(+Inf) p={p} {rm:?}"),
            )?;
            check_pow_vs_mpfr(
                &mone,
                &INF_NEG,
                p,
                rm,
                &mut cc,
                &format!("(-1)^(-Inf) p={p} {rm:?}"),
            )?;
            check_pow_vs_mpfr(
                &INF_POS,
                &exact_int(0, p),
                p,
                rm,
                &mut cc,
                &format!("(+Inf)^0 p={p} {rm:?}"),
            )?;
            check_pow_vs_mpfr(
                &INF_NEG,
                &exact_int(0, p),
                p,
                rm,
                &mut cc,
                &format!("(-Inf)^0 p={p} {rm:?}"),
            )?;
            check_pow_vs_mpfr(
                &one,
                &exact_int(4, p),
                p,
                rm,
                &mut cc,
                &format!("1^4 p={p} {rm:?}"),
            )?;
        }
    }
    Ok(())
}

/// Public `powi`/`powsi` share the `from_word(1, p)` construction on
/// `(±Inf)^0` and must agree with `pow` (and MPFR/IEEE) at p=1, 2, 7, 8, 9
/// in every mode, including None. These calls also close the cargo-mutants
/// gaps on `powi_word` / the `n == 0` branches.
#[test]
fn powi_and_powsi_unit_and_inf_zero_match_pow() -> Res {
    let mut cc = Consts::new()?;
    for p in [1usize, 2, 7, 8, 9] {
        for rm in MODES {
            let one = exact_int(1, p);
            let mone = exact_int(-1, p);
            for (label, base) in [("+Inf", &INF_POS), ("-Inf", &INF_NEG)] {
                let via_powi = base.powi(0, p, rm);
                let via_powsi = base.powsi(0, p, rm);
                let via_pow = base.pow(&exact_int(0, p), p, rm, &mut cc);
                let info = format!("({label})^0 p={p} {rm:?}");
                assert_eq!(via_powi.compare(&one), Some(0), "{info} powi={via_powi:?}");
                assert_eq!(
                    via_powsi.compare(&one),
                    Some(0),
                    "{info} powsi={via_powsi:?}"
                );
                assert_eq!(via_pow.compare(&one), Some(0), "{info} pow={via_pow:?}");
            }
            let p1 = one.powi(5, p, rm);
            assert_eq!(
                p1.compare(&one),
                Some(0),
                "1.powi(5) p={p} {rm:?} got {p1:?}"
            );
            let m1 = mone.powi(1, p, rm);
            assert_eq!(
                m1.compare(&mone),
                Some(0),
                "(-1).powi(1) p={p} {rm:?} got {m1:?}"
            );
            let m3 = mone.powi(3, p, rm);
            assert_eq!(
                m3.compare(&mone),
                Some(0),
                "(-1).powi(3) p={p} {rm:?} got {m3:?}"
            );
            let ms = mone.powsi(-1, p, rm);
            assert_eq!(
                ms.compare(&mone),
                Some(0),
                "(-1).powsi(-1) p={p} {rm:?} got {ms:?}"
            );
            // Non-unit finite: 2^3 = 8 is exact at every p >= MIN_PRECISION.
            let eight = exact_int(2, p).powi(3, p, rm);
            let want8 = exact_int(8, p);
            assert_eq!(
                eight.compare(&want8),
                Some(0),
                "2.powi(3) p={p} {rm:?} got {eight:?}"
            );
        }
    }
    Ok(())
}

/// Exhaustive p=1..=6, all 7 modes, enumeration (B2): every finite value at that precision
/// over a bounded exponent window, both signs, plus ±0, ±Inf and a tagged NaN,
/// as both base and exponent, all 7 modes vs MPFR (rug) at the same prec.
/// Directed-mode finite/Inf rows are bit-exact against MPFR in the same mode
/// (domain NaNs must carry InvalidArgument). Under `RoundingMode::None` the
/// kernel can leave a word-wide inexact payload, so those finite results are
/// rounded to `p` with ToEven and compared to MPFR ToEven at `p`. NaN-input
/// rows check `err()` propagation per P20, except the two constant cases
/// `pow(+1, NaN)` and `pow(NaN, +-0)`: those are exactly 1 (C99 F.9.4.4, MPFR
/// `mpfr_pow`), which the row also checks against MPFR itself.
const EXH_E_LO: i32 = -2;
const EXH_E_HI: i32 = 2;

fn finite_values_at_prec(p: usize) -> Vec<ExactNum> {
    let mut out = Vec::new();
    out.push(exact_int(0, p));
    out.push(-exact_int(0, p));
    let lo = 1u64 << (p - 1);
    let hi = 1u64 << p;
    for m in lo..hi {
        for e in EXH_E_LO..=EXH_E_HI {
            let exp = i64::from(e) - p as i64;
            out.push(ExactNum::from_u64(m, 64).ldexp(exp, 64, RoundingMode::ToZero));
            out.push(-ExactNum::from_u64(m, 64).ldexp(exp, 64, RoundingMode::ToZero));
        }
    }
    out
}

#[test]
fn pow_exhaustive_small_p_all_modes_vs_mpfr() -> Res {
    let mut cc = Consts::new()?;
    // p=1..=6, all 7 modes, including None. p=7..=8 None is a logged
    // probe (too many rows for this test); p=4 None used to mismatch after
    // ToEven reduction and is now in the committed set.
    for p in [1usize, 2, 3, 4, 5, 6] {
        let finites = finite_values_at_prec(p);
        assert!(!finites.is_empty(), "p={p}: first finite exists");
        let n_fin = finites.len();
        let mut values: Vec<(String, ExactNum)> = finites
            .into_iter()
            .enumerate()
            .map(|(i, v)| (format!("fin{i}"), v))
            .collect();
        values.push(("+Inf".into(), INF_POS));
        values.push(("-Inf".into(), INF_NEG));
        values.push((
            "NaN(Div0)".into(),
            ExactNum::nan(Some(Error::DivisionByZero)),
        ));
        let n = values.len();
        let mut value_rows = 0usize;
        let mut domain_rows = 0usize;
        let mut nan_input_rows = 0usize;
        for (bi, (bl, base)) in values.iter().enumerate() {
            for (ei, (el, exp)) in values.iter().enumerate() {
                // All 7 modes at every p in 1..=6, including None. Under None
                // a general payload is reduced with ToEven at p and compared
                // to MPFR ToEven; an exact binary result must also match MPFR
                // ToEven at storage precision (see the inexact64 check).
                for &rm in &MODES {
                    let info = format!("exh pow({bl}, {el}) p={p} {rm:?} [{bi},{ei}]");
                    if base.is_nan() || exp.is_nan() {
                        let got = base.pow(exp, p, rm, &mut cc);
                        let one = exact_int(1, p);
                        let constant_one = (exp.is_nan() && base.compare(&one) == Some(0))
                            || (base.is_nan() && exp.is_zero());
                        if constant_one {
                            // C99 F.9.4.4 / MPFR: pow(+1, NaN) = pow(NaN, +-0) = 1, exact, in every mode.
                            let fb = if base.is_nan() {
                                rug::Float::with_val(64, Special::Nan)
                            } else {
                                to_mpfr(base, p, &mut cc)?
                            };
                            let fe = if exp.is_nan() {
                                rug::Float::with_val(64, Special::Nan)
                            } else {
                                to_mpfr(exp, p, &mut cc)?
                            };
                            let want = rug::Float::with_val(64, Pow::pow(&fb, &fe));
                            assert!(want == 1, "{info}: MPFR pow constant case is 1, got {want}");
                            assert_eq!(
                                got.compare(&one),
                                Some(0),
                                "{info}: want exactly 1, got {got:?}"
                            );
                            assert!(
                                !got.inexact(),
                                "{info}: the constant 1 is exact, got {got:?}"
                            );
                            nan_input_rows += 1;
                            continue;
                        }
                        assert!(got.is_nan(), "{info}: P20 NaN input, got {got:?}");
                        let expect = if base.is_nan() { base.err() } else { exp.err() };
                        assert_eq!(got.err(), expect, "{info}: err() {:?}", got.err());
                        nan_input_rows += 1;
                        continue;
                    }
                    if rm == RoundingMode::None {
                        let mut got = base.pow(exp, p, rm, &mut cc);
                        if got.is_nan() {
                            check_pow_vs_mpfr(base, exp, p, rm, &mut cc, &info)?;
                            domain_rows += 1;
                        } else {
                            // Exact binary results must come back exact at storage precision.
                            let (want64, inexact64) = mpfr_pow_inexact(
                                base,
                                exp,
                                storage(p),
                                RoundingMode::ToEven,
                                &mut cc,
                            )?;
                            if !inexact64 && !want64.is_nan() {
                                assert_exact_eq(
                                    &got,
                                    &want64,
                                    storage(p),
                                    &format!("{info}: exact at storage"),
                                    &mut cc,
                                )?;
                                assert!(
                                    !got.inexact(),
                                    "{info}: exact dyadic at storage must not be inexact: {got:?}"
                                );
                            }
                            got.set_precision(p, RoundingMode::ToEven)
                                .map_err(|e| format!("{info}: set_precision: {e}"))?;
                            let want = mpfr_pow(base, exp, p, RoundingMode::ToEven, &mut cc)?;
                            if want.is_nan() {
                                assert!(
                                    got.is_nan(),
                                    "{info}: MPFR NaN after None->ToEven, zenith {got:?}"
                                );
                                domain_rows += 1;
                            } else {
                                assert_exact_eq(&got, &want, p, &info, &mut cc)?;
                                value_rows += 1;
                            }
                        }
                        continue;
                    }
                    check_pow_vs_mpfr(base, exp, p, rm, &mut cc, &info)?;
                    let got = base.pow(exp, p, rm, &mut cc);
                    if got.is_nan() {
                        domain_rows += 1;
                    } else {
                        value_rows += 1;
                    }
                }
            }
        }
        // Pin first and last finite operands as both base and exponent (edges).
        let first = &values[0].1;
        let last = &values[n_fin - 1].1;
        for rm in MODES {
            check_pow_vs_mpfr(
                first,
                last,
                p,
                rm,
                &mut cc,
                &format!("exh first^last p={p} {rm:?}"),
            )?;
            check_pow_vs_mpfr(
                last,
                first,
                p,
                rm,
                &mut cc,
                &format!("exh last^first p={p} {rm:?}"),
            )?;
        }
        let total = value_rows + domain_rows + nan_input_rows;
        eprintln!(
            "pow exhaustive p={p}: n_operands={n} value_rows={value_rows} domain_rows={domain_rows} nan_input_rows={nan_input_rows} total={total}"
        );
        assert_eq!(
            total,
            n * n * 7,
            "p={p}: row count must be |operands|^2 * 7 modes"
        );
    }
    Ok(())
}

/// Integer exponents must never take the `N/2^j` root path: that path raises
/// `sqrt(x)` to `N`, which is `x^(N/2)`. `9 * 2^(2^60 + 2)` is a perfect
/// square whose 4th power overflows (`4 * (2^60 + 6) > EXPONENT_MAX`), so the
/// exact-integer path declines it and the result must overflow; through the
/// root path it would be the finite `(3 * 2^(2^59 + 1))^4 = x^2`.
/// Gold: MPFR at the emulated exponent range (`mpfr_reference_with`).
#[test]
fn pow_integer_exponent_overflow_skips_the_root_path() -> Res {
    let mut cc = Consts::new()?;
    let p = 64;
    let x = exact_int(9, p).ldexp((1i64 << 60) + 2, p, RoundingMode::ToZero);
    assert!(!x.is_nan() && !x.inexact(), "base {x:?}");
    let half = x.sqrt(2 * p, RoundingMode::ToZero);
    assert!(!half.inexact(), "base must be a perfect square: {half:?}");
    let x_sq = exact_int(81, p).ldexp((1i64 << 61) + 4, p, RoundingMode::ToZero);
    assert!(
        !x_sq.is_nan() && !x_sq.is_inf() && !x_sq.inexact(),
        "x^2 is finite: {x_sq:?}"
    );
    for (lab, n) in [("4", exact_int(4, p)), ("5", exact_int(5, p))] {
        for rm in MODES {
            let got = x.pow(&n, p, rm, &mut cc);
            let info = format!("pow(9*2^(2^60+2), {lab}) p={p} {rm:?}");
            assert!(
                got.compare(&x_sq) != Some(0),
                "{info}: took the root path, got x^2 {got:?}"
            );
            match rm {
                RoundingMode::None => {
                    assert_eq!(
                        got.compare(&INF_POS),
                        Some(0),
                        "{info}: want +Inf, got {got:?}"
                    );
                }
                // README: on overflow the toward-zero directions saturate at the largest
                // finite value instead of returning Inf.
                RoundingMode::Down | RoundingMode::ToZero => {
                    assert!(
                        !got.is_inf() && !got.is_nan(),
                        "{info}: want max finite, got {got:?}"
                    );
                    assert_eq!(
                        got.compare(&x_sq),
                        Some(1),
                        "{info}: want max finite, got {got:?}"
                    );
                }
                _ => check_pow_vs_mpfr(&x, &n, p, rm, &mut cc, &info)?,
            }
        }
    }
    Ok(())
}
