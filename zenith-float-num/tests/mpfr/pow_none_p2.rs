//! Cassie #47 nit 2 / P2+P20: pow domain-row accounting, a negative-base
//! integer-exponent value table, and the A-to-Z edge list for a test-only fix.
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
use rug::ops::AssignRound;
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

/// Precision tiers: grid first/last (p=2 and p=4096), word boundaries, and the
/// practical grid maximum. `MAX_PRECISION` is (2^60)-1 and is not a compute
/// precision. `MIN_PRECISION` is 1; public `pow` at p=1 returns
/// `NaN(InvalidArgument)` even for `1^5`, so value tests start at p=2.
/// See `pow_min_precision_is_not_a_value_tier`.
///
/// KNOWN GAP / follow-up (not desired behaviour): under `RoundingMode::None`
/// at p=2, the |x|=1 odd-integer path, `(±1)^(±Inf)`, and `(±Inf)^0` return
/// `NaN(InvalidArgument)` because `from_i8` / `from_u8` reject `p < 8` and
/// `round_exact` does not bump `p` to a word. The exact answers are
/// representable at p=2; MPFR and every directed mode at p=2 return them.
/// This may be a wrong refusal. Tests pin the current refusal only as a
/// known gap and still assert value agreement everywhere else (p >= 8, or
/// any directed mode). See `in_known_gap_p2_none_unit_path`.
const TIERS: [usize; 14] = [2, 63, 64, 65, 127, 128, 129, 256, 511, 512, 513, 1024, 1625, 4096];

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
    let fx = to_mpfr(base, p, cc)?;
    let fy = to_mpfr(exp, p, cc)?;
    let (want, _) = mpfr_reference_with(p32_inner(p)?, rm, |r, rnd| {
        ternary(r.assign_round(rug::ops::Pow::pow(&fx, &fy), round_of(rnd)))
    })?;
    Ok(want)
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

/// KNOWN GAP / follow-up (not desired behaviour): true for the p=2
/// `RoundingMode::None` pocket where `from_i8` / `from_u8` reject `p < 8`.
/// Exact results are representable at p=2; this may be a wrong refusal.
fn in_known_gap_p2_none_unit_path(p: usize, rm: RoundingMode) -> bool {
    p < 8 && rm == RoundingMode::None
}

/// Pins the current typed-InvalidArgument refusal in the known-gap pocket.
/// Not desired behaviour; a follow-up should return the representable value.
fn pin_known_gap_wrong_refusal(got: &ExactNum, info: &str) {
    assert!(
        got.is_nan(),
        "{info}: KNOWN GAP (follow-up, not desired behaviour): current refusal is NaN(InvalidArgument), got {got:?}"
    );
    assert_eq!(
        got.err(),
        Some(Error::InvalidArgument),
        "{info}: KNOWN GAP err() {:?}",
        got.err()
    );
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
                // |base| == 1 and an odd integer exponent uses from_i8(p).
                let unit_odd = bd == 1 && bn.unsigned_abs() == 1 && e % 2 != 0;
                if unit_odd && in_known_gap_p2_none_unit_path(p, rm) {
                    pin_known_gap_wrong_refusal(&base.pow(&exp, p, rm, &mut cc), &info);
                    continue;
                }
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
                if e % 2 != 0 && in_known_gap_p2_none_unit_path(p, rm) {
                    pin_known_gap_wrong_refusal(&base.pow(&exp, p, rm, &mut cc), &info);
                    continue;
                }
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
            if !in_known_gap_p2_none_unit_path(p, rm) {
                check_pow_vs_mpfr(
                    &one,
                    &exact_int(5, p),
                    p,
                    rm,
                    &mut cc,
                    &format!("1^5 p={p} {rm:?}"),
                )?;
            } else {
                pin_known_gap_wrong_refusal(
                    &one.pow(&exact_int(5, p), p, rm, &mut cc),
                    &format!("1^5 p={p} {rm:?}"),
                );
            }
            // 1^(1/3) uses from_word, which accepts p=2; still MPFR-compare.
            check_pow_vs_mpfr(
                &one,
                &third,
                p,
                rm,
                &mut cc,
                &format!("1^(1/3) p={p} {rm:?}"),
            )?;
            // (-1)^4 is even, so from_word(1, p) — ok at p=2 None.
            check_pow_vs_mpfr(
                &mone,
                &exact_int(4, p),
                p,
                rm,
                &mut cc,
                &format!("(-1)^4 p={p} {rm:?}"),
            )?;
            if !in_known_gap_p2_none_unit_path(p, rm) {
                check_pow_vs_mpfr(
                    &mone,
                    &exact_int(5, p),
                    p,
                    rm,
                    &mut cc,
                    &format!("(-1)^5 p={p} {rm:?}"),
                )?;
            } else {
                pin_known_gap_wrong_refusal(
                    &mone.pow(&exact_int(5, p), p, rm, &mut cc),
                    &format!("(-1)^5 p={p} {rm:?}"),
                );
            }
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
    for p in [2usize, 64, 65, 128, 129, 4096] {
        for rm in MODES {
            for &b in finites {
                let base = exact_int(b, p);
                for (el, exp) in [("+Inf", INF_POS), ("-Inf", INF_NEG)] {
                    let info = format!("pow({b}, {el}) p={p} {rm:?}");
                    // |x|=1 and ±Inf uses from_u8(1, p).
                    if b.unsigned_abs() == 1 && in_known_gap_p2_none_unit_path(p, rm) {
                        pin_known_gap_wrong_refusal(&base.pow(&exp, p, rm, &mut cc), &info);
                    } else {
                        check_pow_vs_mpfr(&base, &exp, p, rm, &mut cc, &info)?;
                    }
                }
            }
            for (bl, base) in [("+Inf", INF_POS), ("-Inf", INF_NEG)] {
                for &e in finites {
                    let info = format!("pow({bl}, {e}) p={p} {rm:?}");
                    // (±Inf)^0 uses from_u8(1, p).
                    if e == 0 && in_known_gap_p2_none_unit_path(p, rm) {
                        pin_known_gap_wrong_refusal(
                            &base.pow(&exact_int(e, p), p, rm, &mut cc),
                            &info,
                        );
                    } else {
                        check_pow_vs_mpfr(&base, &exact_int(e, p), p, rm, &mut cc, &info)?;
                    }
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
                    // KNOWN GAP / follow-up (not desired behaviour): pow(±1,
                    // odd integer, p=2, None) currently returns typed IA;
                    // powsi still returns the representable value. Pin the
                    // disagreement; do not treat it as correct.
                    if b.unsigned_abs() == 1 && n % 2 != 0 && in_known_gap_p2_none_unit_path(p, rm)
                    {
                        pin_known_gap_wrong_refusal(&via_pow, &info);
                        assert!(
                            !via_powsi.is_nan(),
                            "{info}: powsi still returns a value, got {via_powsi:?}"
                        );
                        continue;
                    }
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
fn pow_min_precision_is_not_a_value_tier() -> Res {
    // MIN_PRECISION is 1. Public ExactNum::pow at p=1 returns NaN(InvalidArgument)
    // even for 1^5, so it is not a value-coverage tier (the grid starts at 2).
    let mut cc = Consts::new()?;
    let p = MIN_PRECISION;
    let got = exact_int(1, p).pow(&exact_int(5, p), p, RoundingMode::None, &mut cc);
    assert!(got.is_nan(), "pow(1, 5) at MIN_PRECISION={p}: {got:?}");
    assert_eq!(got.err(), Some(Error::InvalidArgument));
    Ok(())
}

/// KNOWN GAP / follow-up (not desired behaviour): pins the current
/// InvalidArgument refusal under RoundingMode::None at p=2 for the |x|=1
/// odd-integer path, (±1)^(±Inf), and (±Inf)^0. The exact answers are
/// representable at p=2 (MPFR and directed modes return them). This may be
/// a wrong refusal; it is recorded so it is not silently dropped, not
/// because it is correct.
#[test]
fn pow_known_gap_p2_none_unit_path_wrong_refusal() -> Res {
    let mut cc = Consts::new()?;
    let p = 2usize;
    let rm = RoundingMode::None;
    let one = exact_int(1, p);
    let mone = exact_int(-1, p);
    pin_known_gap_wrong_refusal(&one.pow(&exact_int(5, p), p, rm, &mut cc), "1^5 p=2 None");
    pin_known_gap_wrong_refusal(
        &mone.pow(&exact_int(1, p), p, rm, &mut cc),
        "(-1)^1 p=2 None",
    );
    pin_known_gap_wrong_refusal(&one.pow(&INF_POS, p, rm, &mut cc), "1^(+Inf) p=2 None");
    pin_known_gap_wrong_refusal(&mone.pow(&INF_NEG, p, rm, &mut cc), "(-1)^(-Inf) p=2 None");
    pin_known_gap_wrong_refusal(
        &INF_POS.pow(&exact_int(0, p), p, rm, &mut cc),
        "(+Inf)^0 p=2 None",
    );
    pin_known_gap_wrong_refusal(
        &INF_NEG.pow(&exact_int(0, p), p, rm, &mut cc),
        "(-Inf)^0 p=2 None",
    );
    // Even integer on ±1 uses from_word and must still be a value at p=2 None.
    let even = one.pow(&exact_int(4, p), p, rm, &mut cc);
    assert_eq!(
        even.compare(&exact_int(1, p)),
        Some(0),
        "1^4 p=2 None must stay a value, got {even:?}"
    );
    Ok(())
}
