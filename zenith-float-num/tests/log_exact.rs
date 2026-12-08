//! Exact logarithms: `log(x, base)` returns an exact result `r = a / 2^j` whenever `base^r == x`, in every
//! rounding mode, `None` included (README: `None` skips the final rounding and keeps the storage precision; an
//! exact result has nothing to round), and an exact result is never flagged inexact. `log2`, `log10`, and `ln`
//! are pinned the same way on their exact inputs (powers of two, powers of ten, one).
//!
//! The expected value is the exact `r` rounded once at `p` by `add(0)` (a per-operation flag); `None` keeps `r`.

use zenith_float_num::{Consts, ExactNum, Exponent, RoundingMode, EXPONENT_MAX, EXPONENT_MIN};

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

/// Every precision: 1 and 2 (an exact result wider than `p` rounds and is flagged), 53, the word, two words,
/// and the large tiers. 2^20 runs only for the power-of-two cases, whose logarithms are multiples of the cached
/// `ln 2`; the other bases run up to 2^16.
const PRECISIONS: [usize; 7] = [1, 2, 53, 64, 128, 1 << 16, 1 << 20];
const POW2_ONLY_FROM: usize = 1 << 20;

/// Wide enough for every exact input and result below.
const WIDE: usize = 1024;

/// 2^k, exact.
fn pow2(k: Exponent) -> ExactNum {
    ExactNum::from_i64(1, 64).ldexp(k, 64, RoundingMode::ToEven)
}

/// m^k, exact (`m^k` fits `WIDE` bits for every case here).
fn powu(m: i64, k: usize) -> ExactNum {
    ExactNum::from_i64(m, WIDE).powi(k, WIDE, RoundingMode::ToEven)
}

/// n / 2^j, exact.
fn dyadic(n: i64, j: Exponent) -> ExactNum {
    ExactNum::from_i64(n, 128).ldexp(-j, 128, RoundingMode::ToEven)
}

/// One case: `x`, `base`, the exact logarithm, and whether the logarithms are cheap at 2^20 bits.
struct Case {
    name: String,
    x: ExactNum,
    base: ExactNum,
    r: ExactNum,
    pow2: bool,
}

fn case(name: String, x: ExactNum, base: ExactNum, r: ExactNum, pow2: bool) -> Case {
    Case {
        name,
        x,
        base,
        r,
        pow2,
    }
}

/// Exponents of 2 on both sides of 1: +-1, small, the 32-bit boundaries, and the largest and smallest normal
/// powers of two (2^(EXPONENT_MAX - 1) and 2^(EXPONENT_MIN - 1)).
fn pow2_exponents() -> Vec<Exponent> {
    vec![
        1,
        -1,
        3,
        -3,
        64,
        -64,
        (1 << 31) - 1,
        1 << 31,
        -(1 << 31),
        1 << 32,
        EXPONENT_MAX - 1,
        EXPONENT_MIN - 1,
    ]
}

fn cases() -> Vec<Case> {
    let mut v = Vec::new();
    for k in pow2_exponents() {
        // base 2: r = k; base 1/2: r = -k; base 4: r = k / 2; base 2^64: r = k / 64.
        v.push(case(
            format!("log(2^{k}, 2)"),
            pow2(k),
            pow2(1),
            dyadic(k, 0),
            true,
        ));
        v.push(case(
            format!("log(2^{k}, 1/2)"),
            pow2(k),
            pow2(-1),
            dyadic(-k, 0),
            true,
        ));
        v.push(case(
            format!("log(2^{k}, 4)"),
            pow2(k),
            pow2(2),
            dyadic(k, 1),
            true,
        ));
        v.push(case(
            format!("log(2^{k}, 2^64)"),
            pow2(k),
            pow2(64),
            dyadic(k, 6),
            true,
        ));
    }
    // x = 1: r = 0 for any base.
    for b in [2, 3, 10] {
        v.push(case(
            format!("log(1, {b})"),
            pow2(0),
            ExactNum::from_i64(b, 64),
            dyadic(0, 0),
            b == 2,
        ));
    }
    // base 2^(2^40): r = 2^-40 and 3 * 2^-40 (a denominator far above 64).
    v.push(case(
        "log(2, 2^(2^40))".into(),
        pow2(1),
        pow2(1 << 40),
        dyadic(1, 40),
        true,
    ));
    v.push(case(
        "log(8, 2^(2^40))".into(),
        pow2(3),
        pow2(1 << 40),
        dyadic(3, 40),
        true,
    ));
    // base 3 and 10, positive k; x = base gives 1.
    for k in [1usize, 2, 5, 40] {
        v.push(case(
            format!("log(3^{k}, 3)"),
            powu(3, k),
            ExactNum::from_i64(3, 64),
            dyadic(k as i64, 0),
            false,
        ));
    }
    for k in [1usize, 2, 3, 19, 22, 100] {
        v.push(case(
            format!("log(10^{k}, 10)"),
            powu(10, k),
            ExactNum::from_i64(10, 64),
            dyadic(k as i64, 0),
            false,
        ));
    }
    // fractional exact results with odd parts: 9^(1/2) = 3, 9^(5/2) = 3^5, 100^(1/2) = 10,
    // 6.25^(1/2) = 2.5, 6.25^(3/2) = 15.625, (3^64)^(1/64) = 3, (3^128)^(1/128) = 3, (3^120)^(1/4) = 3^30.
    v.push(case(
        "log(3, 9)".into(),
        powu(3, 1),
        powu(3, 2),
        dyadic(1, 1),
        false,
    ));
    v.push(case(
        "log(3^5, 9)".into(),
        powu(3, 5),
        powu(3, 2),
        dyadic(5, 1),
        false,
    ));
    v.push(case(
        "log(10, 100)".into(),
        powu(10, 1),
        powu(10, 2),
        dyadic(1, 1),
        false,
    ));
    v.push(case(
        "log(2.5, 6.25)".into(),
        dyadic(5, 1),
        dyadic(25, 2),
        dyadic(1, 1),
        false,
    ));
    v.push(case(
        "log(15.625, 6.25)".into(),
        dyadic(125, 3),
        dyadic(25, 2),
        dyadic(3, 1),
        false,
    ));
    v.push(case(
        "log(3, 3^64)".into(),
        powu(3, 1),
        powu(3, 64),
        dyadic(1, 6),
        false,
    ));
    v.push(case(
        "log(3, 3^128)".into(),
        powu(3, 1),
        powu(3, 128),
        dyadic(1, 7),
        false,
    ));
    v.push(case(
        "log(3^30, 3^120)".into(),
        powu(3, 30),
        powu(3, 120),
        dyadic(1, 2),
        false,
    ));
    v
}

/// The exact `r` rounded once at `p` in `rm`, and whether that rounding changed it.
fn expected(r: &ExactNum, p: usize, rm: RoundingMode) -> (ExactNum, bool) {
    if rm == RoundingMode::None {
        return (r.clone(), false);
    }
    let want = r.clone().add(&ExactNum::from_i64(0, 64), p, rm);
    let rounded = want.compare(r) != Some(0);
    (want, rounded)
}

fn check(got: &ExactNum, r: &ExactNum, p: usize, rm: RoundingMode, info: &str) {
    let (want, rounded) = expected(r, p, rm);
    assert_eq!(
        got.compare(&want),
        Some(0),
        "{info}: got {got:?}, want {want:?}"
    );
    assert_eq!(
        got.inexact(),
        rounded,
        "{info}: inexact flag (exact r = {r:?})"
    );
}

#[test]
fn log_exact_results_are_exact_and_unflagged_in_every_mode() -> Res {
    let mut cc = Consts::new()?;
    for c in cases() {
        for p in PRECISIONS {
            if p >= POW2_ONLY_FROM && !c.pow2 {
                continue;
            }
            for rm in MODES {
                let got = c.x.log(&c.base, p, rm, &mut cc);
                check(&got, &c.r, p, rm, &format!("{} p={p} {rm:?}", c.name));
            }
        }
    }
    Ok(())
}

/// Not exact: 8^(1/3) = 2 but 1/3 is not dyadic; log_3 2, log_10 2, log_2 3, and 6^r = 2 have no dyadic r. Each
/// is flagged inexact in every mode and is not the nearest dyadic with a small denominator.
#[test]
fn log_inexact_results_are_flagged() -> Res {
    let mut cc = Consts::new()?;
    let inexact = [
        ("log(2, 8)", pow2(1), pow2(3)),
        ("log(2, 3)", pow2(1), ExactNum::from_i64(3, 64)),
        ("log(2, 10)", pow2(1), ExactNum::from_i64(10, 64)),
        ("log(3, 2)", ExactNum::from_i64(3, 64), pow2(1)),
        ("log(2, 6)", pow2(1), ExactNum::from_i64(6, 64)),
        ("log(3, 2^(2^40))", ExactNum::from_i64(3, 64), pow2(1 << 40)),
    ];
    for (name, x, base) in inexact {
        for p in [1usize, 2, 53, 64, 128] {
            for rm in MODES {
                let got = x.log(&base, p, rm, &mut cc);
                assert!(got.inexact(), "{name} p={p} {rm:?}: {got:?} flagged exact");
            }
        }
    }
    Ok(())
}

/// log2(2^k) = k, log10(10^k) = k, ln(1) = 0: exact and unflagged in every mode.
#[test]
fn log2_log10_ln_exact_results_are_unflagged() -> Res {
    let mut cc = Consts::new()?;
    for p in PRECISIONS {
        for rm in MODES {
            for k in pow2_exponents() {
                let got = pow2(k).log2(p, rm, &mut cc);
                check(
                    &got,
                    &dyadic(k, 0),
                    p,
                    rm,
                    &format!("log2(2^{k}) p={p} {rm:?}"),
                );
            }
            if p < POW2_ONLY_FROM {
                for k in [0usize, 1, 2, 19, 22] {
                    let got = powu(10, k).log10(p, rm, &mut cc);
                    check(
                        &got,
                        &dyadic(k as i64, 0),
                        p,
                        rm,
                        &format!("log10(10^{k}) p={p} {rm:?}"),
                    );
                }
            }
            let got = pow2(0).ln(p, rm, &mut cc);
            check(&got, &dyadic(0, 0), p, rm, &format!("ln(1) p={p} {rm:?}"));
        }
    }
    Ok(())
}

/// The accumulated flag carries the operands' history, the per-operation flag does not: an exact result from
/// flagged operands is exact for the operation and inexact accumulated.
#[test]
fn log_exact_result_flags_with_flagged_operands() -> Res {
    let mut cc = Consts::new()?;
    for p in [1usize, 53, 64, 128] {
        for rm in MODES {
            for (x_flag, b_flag) in [(false, false), (true, false), (false, true), (true, true)] {
                let mut x = pow2(3);
                let mut b = pow2(1);
                x.set_inexact(x_flag);
                b.set_inexact(b_flag);
                let got = x.log(&b, p, rm, &mut cc);
                let info = format!("log(8, 2) p={p} {rm:?} flags x={x_flag} base={b_flag}");
                let (_, rounded) = expected(&dyadic(3, 0), p, rm);
                check(&got, &dyadic(3, 0), p, rm, &info);
                assert_eq!(
                    got.inexact_accumulated(),
                    rounded || x_flag || b_flag,
                    "{info}: accumulated flag"
                );
            }
        }
    }
    Ok(())
}

/// Subnormal operands (leading zero bits in the mantissa): 2^(EXPONENT_MIN - 10) to base 2, and
/// 9 * 2^(EXPONENT_MIN - 7) = (3 * 2^((EXPONENT_MIN - 7) / 2))^2 to that normal base.
#[test]
fn log_exact_subnormal_operands() -> Res {
    let mut cc = Consts::new()?;
    let k = EXPONENT_MIN - 10;
    let x1 = pow2(k);
    let m = (EXPONENT_MIN - 7) / 2;
    let x2 = ExactNum::from_i64(9, 64).ldexp(2 * m, 64, RoundingMode::ToEven);
    let b2 = ExactNum::from_i64(3, 64).ldexp(m, 64, RoundingMode::ToEven);
    assert!(
        x1.is_subnormal() && x2.is_subnormal() && !b2.is_subnormal(),
        "{x1:?} {x2:?} {b2:?}"
    );
    for p in [1usize, 53, 64, 128] {
        for rm in MODES {
            let got = x1.log(&pow2(1), p, rm, &mut cc);
            check(
                &got,
                &dyadic(k, 0),
                p,
                rm,
                &format!("log(2^{k}, 2) p={p} {rm:?}"),
            );
            let got = x2.log(&b2, p, rm, &mut cc);
            check(
                &got,
                &dyadic(2, 0),
                p,
                rm,
                &format!("log(9 * 2^{}, 3 * 2^{m}) p={p} {rm:?}", 2 * m),
            );
        }
    }
    Ok(())
}
