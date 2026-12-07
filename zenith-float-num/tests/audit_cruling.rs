//! Audit c-ruling bin R1, R2/R2b, R3, R5, R6 at main 6ce6c1ea (`WRONG-TRIAGE-6ce6c1ea.md` §4; Jeff's rulings of
//! 2026-12-06, "all as recommended"). R4 is in `tests/audit_cruling_r4.rs`. Values against MPFR and the mpmath
//! golden are in `tests/mpfr/audit_cruling_mpfr.rs`. In short:
//!
//! * R1: the odd real Jacobi functions `sn`, `am`, `sc`, `sd` keep the sign of a zero argument (C99 F.9: sin, tanh,
//!   sinh of `-0` are `-0`; MPFR likewise). The odd poles `ns`, `cs`, `ds` at `+-0` are `+-Inf` (IEEE 754 `1/-0`;
//!   MPFR `csc`/`cot` of `-0` are `-Inf`). Even functions stay `1`.
//! * R2/R2b: pins only. A zero imaginary part on a branch cut selects the side (C99 Annex G): `c.ei`/`c.li` give
//!   `Im = +-pi`, the complex elliptic integrals give the one-sided limit. Signs here, values in the MPFR module.
//! * R3: complex Bessel at `z = 0` takes the signed real limit as `x -> 0+` (DLMF 10.4.1, 10.7.3, 10.7.4, 10.4.7,
//!   10.30.2): `Y_nu` is `-Inf` for `nu >= 0`, `(-1)^(n+1) Inf` for `nu = -n`, a signed zero for `nu = -(k + 1/2)`,
//!   and a signed infinity for other negative `nu`; `K_nu` is `+Inf` for real `nu`. A non-real order has no limit
//!   (`InvalidArgument`). The zero imaginary part follows `Im z`.
//! * R5: real `elliptic_k(m)` for `m > 1` is refused (`InvalidArgument`): the real function is not defined there.
//! * R6: `assoc_legendre_p` at `x = +-1`, `m != 0` is an exact zero with the sign of
//!   `(-1)^m (1 - x^2)^(m/2) P_n^(m)(x)` (DLMF 14.6.1): `(-1)^m` at `x = 1`, `(-1)^n` at `x = -1`, and for `m < 0`
//!   the sign of `(-1)^|m| P_n^|m|` (DLMF 14.9.3).

use zenith_float_num::{Consts, Error, ExactComplex, ExactNum, RoundingMode, Sign};

type Res = Result<(), String>;

const MODES: [RoundingMode; 7] = [
    RoundingMode::ToEven,
    RoundingMode::ToOdd,
    RoundingMode::Up,
    RoundingMode::Down,
    RoundingMode::ToZero,
    RoundingMode::FromZero,
    RoundingMode::None,
];

const TIERS: [usize; 19] = [
    1, 2, 8, 31, 32, 33, 53, 63, 64, 65, 113, 127, 128, 129, 256, 1024, 2048, 4096, 8192,
];

/// Every precision in `1..=130` (exhaustive small p) and the tiers above it.
fn precs() -> impl Iterator<Item = usize> {
    (1..=130).chain(TIERS.into_iter().filter(|p| *p > 130))
}

fn cc() -> Result<Consts, String> {
    Consts::new().map_err(|e| format!("Consts::new: {e:?}"))
}

fn zero(neg: bool) -> ExactNum {
    let mut z = ExactNum::from_word(0, 64);
    if neg {
        z.set_sign(Sign::Neg);
    }
    z
}

/// `m * 2^k` exactly.
fn num(m: u64, k: i64) -> ExactNum {
    ExactNum::from_word(m, 64).ldexp(k, 64, RoundingMode::None)
}

fn neg(v: ExactNum) -> ExactNum {
    let mut v = v;
    v.set_sign(if v.is_negative() { Sign::Pos } else { Sign::Neg });
    v
}

fn signed_zero(v: &ExactNum, negative: bool) -> bool {
    v.is_zero() && v.is_negative() == negative && !v.inexact()
}

fn signed_inf(v: &ExactNum, negative: bool) -> bool {
    v.is_inf() && v.is_negative() == negative
}

fn invalid(v: &ExactNum) -> bool {
    v.is_nan() && v.err() == Some(Error::InvalidArgument)
}

fn exact_one(v: &ExactNum) -> bool {
    v.compare(&ExactNum::from_word(1, 64)) == Some(0) && !v.inexact()
}

fn c(re: ExactNum, im: ExactNum) -> ExactComplex {
    ExactComplex::new(re, im)
}

// ---- R1 ----------------------------------------------------------------------------------------------------------

fn jacobi(
    f: &str,
    u: &ExactNum,
    m: &ExactNum,
    p: usize,
    rm: RoundingMode,
    cc: &mut Consts,
) -> Result<ExactNum, String> {
    Ok(match f {
        "sn" => u.jacobi_sn(m, p, rm, cc),
        "cn" => u.jacobi_cn(m, p, rm, cc),
        "dn" => u.jacobi_dn(m, p, rm, cc),
        "am" => u.jacobi_am(m, p, rm, cc),
        "cd" => u.jacobi_cd(m, p, rm, cc),
        "ns" => u.jacobi_ns(m, p, rm, cc),
        "nc" => u.jacobi_nc(m, p, rm, cc),
        "nd" => u.jacobi_nd(m, p, rm, cc),
        "sc" => u.jacobi_sc(m, p, rm, cc),
        "sd" => u.jacobi_sd(m, p, rm, cc),
        "cs" => u.jacobi_cs(m, p, rm, cc),
        "ds" => u.jacobi_ds(m, p, rm, cc),
        "dc" => u.jacobi_dc(m, p, rm, cc),
        "arcsn" => u.jacobi_arcsn(m, p, rm, cc),
        _ => return Err(format!("unknown Jacobi function {f}")),
    })
}

/// The parameters of the audit rows (1/2, 2^-60, about 1/3 at 64 bits, 1 - 2^-64, 1 - 2^-128) and the two exact
/// shortcuts m = 0 (trig) and m = 1 (hyperbolic).
fn r1_params() -> Vec<ExactNum> {
    vec![
        zero(false),
        num(1, 0),
        num(1, -1),
        num(1, -60),
        num(0xaaaa_aaaa_aaaa_aaab, -65),
        num(u64::MAX, -64),
        num(1, 0).sub(&num(1, -128), 128, RoundingMode::None),
    ]
}

/// R1.1, R1.2: sn, am, sc, sd at `+-0` are `+-0` (exact) for every parameter, precision and mode.
#[test]
fn r1_odd_jacobi_keep_the_sign_of_zero() -> Res {
    let mut cc = cc()?;
    for f in ["sn", "am", "sc", "sd"] {
        for m in r1_params() {
            for p in precs() {
                for rm in MODES {
                    for negative in [true, false] {
                        let v = jacobi(f, &zero(negative), &m, p, rm, &mut cc)?;
                        if !signed_zero(&v, negative) {
                            return Err(format!(
                                "{f}({}0 | {m:?}) p={p} {rm:?}: want {}0, got {v:?}",
                                if negative { "-" } else { "+" },
                                if negative { "-" } else { "+" }
                            ));
                        }
                    }
                }
            }
        }
    }
    Ok(())
}

/// R1.3: the even functions cn, dn, cd, nc, nd, dc are exactly 1 at `+-0`.
#[test]
fn r1_even_jacobi_at_zero_are_one() -> Res {
    let mut cc = cc()?;
    for f in ["cn", "dn", "cd", "nc", "nd", "dc"] {
        for m in r1_params() {
            for p in TIERS {
                for rm in MODES {
                    for negative in [true, false] {
                        let v = jacobi(f, &zero(negative), &m, p, rm, &mut cc)?;
                        if !exact_one(&v) {
                            return Err(format!(
                                "{f}(+-0 | {m:?}) p={p} {rm:?}: want exact 1, got {v:?}"
                            ));
                        }
                    }
                }
            }
        }
    }
    Ok(())
}

/// R1.4 (beyond the rows): the odd poles ns, cs, ds at `+-0` are `+-Inf`.
#[test]
fn r1_odd_jacobi_poles_at_zero_are_signed_infinities() -> Res {
    let mut cc = cc()?;
    for f in ["ns", "cs", "ds"] {
        for m in r1_params() {
            for p in TIERS {
                for rm in MODES {
                    for negative in [true, false] {
                        let v = jacobi(f, &zero(negative), &m, p, rm, &mut cc)?;
                        if !signed_inf(&v, negative) {
                            return Err(format!(
                                "{f}({}0 | {m:?}) p={p} {rm:?}: want {}Inf, got {v:?}",
                                if negative { "-" } else { "+" },
                                if negative { "-" } else { "+" }
                            ));
                        }
                    }
                }
            }
        }
    }
    Ok(())
}

/// R1.5: arcsn is odd too: `arcsn(+-0 | m) = +-0`.
#[test]
fn r1_arcsn_keeps_the_sign_of_zero() -> Res {
    let mut cc = cc()?;
    for m in r1_params() {
        for p in TIERS {
            for rm in MODES {
                for negative in [true, false] {
                    let v = jacobi("arcsn", &zero(negative), &m, p, rm, &mut cc)?;
                    if !signed_zero(&v, negative) {
                        return Err(format!(
                            "arcsn(+-0 | {m:?}) p={p} {rm:?} neg={negative}: got {v:?}"
                        ));
                    }
                }
            }
        }
    }
    Ok(())
}

/// R1.5b (approved extra): the real incomplete `F(+-0 | m) = +-0` (F is odd in x) for m = 0, 1, m in (0, 1) and m < 0,
/// at every tier including 32 bits; `arcsn` is `F`, so R1.5 needs this.
#[test]
fn r1_elliptic_f_keeps_the_sign_of_zero() -> Res {
    let mut cc = cc()?;
    let mut ms = r1_params();
    ms.extend([neg(num(1, 0)), neg(num(1, -60)), neg(num(3, 0)), neg(num(1, 60))]);
    for m in &ms {
        for p in TIERS {
            for rm in MODES {
                for negative in [true, false] {
                    let v = zero(negative).elliptic_f(m, p, rm, &mut cc);
                    if !signed_zero(&v, negative) {
                        return Err(format!(
                            "F(+-0 | {m:?}) p={p} {rm:?} neg={negative}: got {v:?}"
                        ));
                    }
                }
            }
        }
    }
    Ok(())
}

/// R1.6: a tiny nonzero argument keeps its sign (the small-u branch), R1.7: an out-of-range parameter is refused
/// even at `-0`.
#[test]
fn r1_tiny_arguments_and_bad_parameters() -> Res {
    let mut cc = cc()?;
    for f in ["sn", "am", "sc", "sd"] {
        for m in r1_params() {
            for p in [1, 2, 53, 64, 128] {
                for rm in MODES {
                    for negative in [true, false] {
                        let u = if negative { neg(num(1, -1000)) } else { num(1, -1000) };
                        let v = jacobi(f, &u, &m, p, rm, &mut cc)?;
                        if v.is_zero() || v.is_nan() || v.is_negative() != negative {
                            return Err(format!("{f}({u:?} | {m:?}) p={p} {rm:?}: got {v:?}"));
                        }
                    }
                }
            }
        }
        for bad in [neg(num(1, 0)), num(2, 0)] {
            for rm in MODES {
                let v = jacobi(f, &zero(true), &bad, 64, rm, &mut cc)?;
                if !invalid(&v) {
                    return Err(format!(
                        "{f}(-0 | {bad:?}) {rm:?}: want InvalidArgument, got {v:?}"
                    ));
                }
            }
        }
    }
    Ok(())
}

// ---- R2 / R2b (pins: the zero's sign picks the cut side) ----------------------------------------------------------

/// R2.1-R2.3, R2b.1-R2b.2: the sign of the imaginary part of the result follows the side the zero selects.
/// Values: `tests/mpfr/audit_cruling_mpfr.rs`.
#[test]
fn r2_cut_side_follows_the_sign_of_the_zero_imaginary_part() -> Res {
    let mut cc = cc()?;
    let half_i = c(num(1, -1), num(1, -1));
    for p in [53, 64, 128] {
        for rm in MODES {
            for negative in [false, true] {
                for x in [
                    neg(num(1, -1)),
                    neg(num(1, 0)),
                    neg(num(2, 0)),
                    neg(num(5, -1)),
                    neg(num(76, 0)),
                ] {
                    let v = c(x, zero(negative)).ei(p, rm, &mut cc);
                    if v.im().is_negative() != negative || v.im().is_zero() || v.re().is_nan() {
                        return Err(format!(
                            "c.ei(x {}0i) p={p} {rm:?}: got {v:?}",
                            if negative { "-" } else { "+" }
                        ));
                    }
                }
                for x in [num(1, -1), num(1, -60)] {
                    let v = c(x, zero(negative)).li(p, rm, &mut cc);
                    if v.im().is_negative() != negative || v.im().is_zero() || v.re().is_nan() {
                        return Err(format!(
                            "c.li(x {}0i) p={p} {rm:?}: got {v:?}",
                            if negative { "-" } else { "+" }
                        ));
                    }
                }
                // x = -2 -+ 0i: the -0 side (audit rows) has Im < 0 for every parameter below.
                let x = c(neg(num(2, 0)), zero(!negative));
                for m in [
                    c(zero(false), zero(false)),
                    c(num(1, 0), zero(false)),
                    c(neg(num(1, 0)), zero(false)),
                ] {
                    // m = 1 + 0i with x = -2 + 0i: the cuts lean opposite ways, refused (R4 M6c, tests/audit_cruling_r4.rs).
                    if negative && m.re().compare(&num(1, 0)) == Some(0) {
                        continue;
                    }
                    let f = x.elliptic_f(&m, p, rm, &mut cc);
                    if f.im().is_negative() != !negative || f.re().is_nan() {
                        return Err(format!(
                            "c.elliptic_f(-2 {}0i | {m:?}) p={p} {rm:?}: got {f:?}",
                            if negative { "+" } else { "-" }
                        ));
                    }
                }
                let f = x.elliptic_f(&half_i, p, rm, &mut cc);
                if f.re().is_nan() || f.im().is_nan() {
                    return Err(format!(
                        "c.elliptic_f(-2 +-0i | 1/2+i/2) p={p} {rm:?}: got {f:?}"
                    ));
                }
                let k2 = c(zero(false), zero(false)).elliptic_pi_complete(
                    &c(num(2, 0), zero(negative)),
                    p,
                    rm,
                    &mut cc,
                );
                if k2.im().is_negative() != negative || k2.im().is_zero() {
                    return Err(format!(
                        "c.elliptic_pi_complete(0 | 2 {}0i) p={p} {rm:?}: got {k2:?}",
                        if negative { "-" } else { "+" }
                    ));
                }
            }
        }
    }
    Ok(())
}

// ---- R3 ----------------------------------------------------------------------------------------------------------

#[derive(Copy, Clone, Debug)]
enum Lim {
    /// signed infinity, `true` = negative
    Inf(bool),
    /// signed zero, `true` = negative
    Zero(bool),
}

/// Real orders and the sign of `Y_nu(x)` as `x -> 0+` (DLMF; mpmath `oracle/r3_signs.out`).
fn r3_orders() -> Vec<(ExactNum, Lim)> {
    let two70 = num(1, 70);
    vec![
        (zero(false), Lim::Inf(true)),
        (zero(true), Lim::Inf(true)),
        (num(1, 0), Lim::Inf(true)),
        (num(2, 0), Lim::Inf(true)),
        (num(3, 0), Lim::Inf(true)),
        (num(10, 0), Lim::Inf(true)),
        (num(1, -1), Lim::Inf(true)),
        (num(3, -1), Lim::Inf(true)),
        (num(1, -2), Lim::Inf(true)),
        (num(1, -60), Lim::Inf(true)),
        // DLMF 10.4.1: Y_{-n} = (-1)^n Y_n
        (neg(num(1, 0)), Lim::Inf(false)),
        (neg(num(2, 0)), Lim::Inf(true)),
        (neg(num(3, 0)), Lim::Inf(false)),
        (neg(num(4, 0)), Lim::Inf(true)),
        (
            neg(two70.add(&num(1, 0), 128, RoundingMode::None)),
            Lim::Inf(false),
        ),
        (neg(num(1, 70)), Lim::Inf(true)),
        // Y_{-k-1/2} = (-1)^k J_{k+1/2} -> (-1)^k 0
        (neg(num(1, -1)), Lim::Zero(false)),
        (neg(num(3, -1)), Lim::Zero(true)),
        (neg(num(5, -1)), Lim::Zero(false)),
        (neg(num(7, -1)), Lim::Zero(true)),
        (
            neg(num(1, 40).add(&num(1, -1), 128, RoundingMode::None)),
            Lim::Zero(false),
        ),
        (
            neg(num(1, 40).add(&num(3, -1), 128, RoundingMode::None)),
            Lim::Zero(true),
        ),
        // other negative orders: sign (f < 1/2 ? -1 : +1) (-1)^k for nu = -(k + f)
        (neg(num(1, -2)), Lim::Inf(true)),
        (neg(num(3, -2)), Lim::Inf(false)),
        (neg(num(5, -2)), Lim::Inf(false)),
        (neg(num(7, -2)), Lim::Inf(true)),
        (neg(num(9, -2)), Lim::Inf(true)),
        (neg(num(11, -2)), Lim::Inf(false)),
        (neg(num(13, -2)), Lim::Inf(false)),
        (neg(num(1, -60)), Lim::Inf(true)),
        (
            neg(num(1, 0).sub(&num(1, -60), 64, RoundingMode::None)),
            Lim::Inf(false),
        ),
        (
            neg(num(1, 40).add(&num(1, -2), 128, RoundingMode::None)),
            Lim::Inf(true),
        ),
        (
            neg(num(1, 40).add(&num(5, -2), 128, RoundingMode::None)),
            Lim::Inf(false),
        ),
    ]
}

fn zeros4() -> [(bool, bool); 4] {
    [(false, false), (false, true), (true, false), (true, true)]
}

fn lim_ok(v: &ExactComplex, want: Lim, im_neg: bool) -> bool {
    let re_ok = match want {
        Lim::Inf(n) => signed_inf(v.re(), n),
        Lim::Zero(n) => v.re().is_zero() && v.re().is_negative() == n,
    };
    re_ok && v.im().is_zero() && v.im().is_negative() == im_neg
}

/// R3.1-R3.4: `Y_nu(+-0 +-0i)` for real `nu` is the signed real limit; the zero imaginary part follows `Im z`.
#[test]
fn r3_bessel_y_at_zero_is_the_signed_real_limit() -> Res {
    let mut cc = cc()?;
    for (nu, want) in r3_orders() {
        let nu_c = c(nu, zero(false));
        for (re_neg, im_neg) in zeros4() {
            let z = c(zero(re_neg), zero(im_neg));
            for p in precs() {
                for rm in MODES {
                    let v = z.bessel_y(&nu_c, p, rm, &mut cc);
                    if !lim_ok(&v, want, im_neg) {
                        return Err(format!("Y_{:?}({z:?}) p={p} {rm:?}: want {want:?} (im neg {im_neg}), got {v:?}", nu_c.re()));
                    }
                }
            }
        }
    }
    Ok(())
}

/// R3.5: `K_nu(+-0 +-0i) = +Inf` for every real `nu`; the zero imaginary part follows `Im z`.
#[test]
fn r3_bessel_k_at_zero_is_plus_infinity_for_real_orders() -> Res {
    let mut cc = cc()?;
    for (nu, _) in r3_orders() {
        let nu_c = c(nu, zero(false));
        for (re_neg, im_neg) in zeros4() {
            let z = c(zero(re_neg), zero(im_neg));
            for p in TIERS {
                for rm in MODES {
                    let v = z.bessel_k(&nu_c, p, rm, &mut cc);
                    if !lim_ok(&v, Lim::Inf(false), im_neg) {
                        return Err(format!("K_{:?}({z:?}) p={p} {rm:?}: got {v:?}", nu_c.re()));
                    }
                }
            }
        }
    }
    Ok(())
}

/// R3.6: a non-real order has no limit at `z = 0` (the phase of `(x/2)^-nu` turns without limit): refused.
#[test]
fn r3_non_real_orders_at_zero_are_refused() -> Res {
    let mut cc = cc()?;
    for nu in [
        c(num(2, 0), num(1, 0)),
        c(zero(false), num(1, 0)),
        c(neg(num(1, 0)), num(1, 0)),
        c(num(1, -1), neg(num(1, 0))),
    ] {
        for (re_neg, im_neg) in zeros4() {
            let z = c(zero(re_neg), zero(im_neg));
            for p in [1, 53, 64, 128, 8192] {
                for rm in MODES {
                    for (name, v) in [
                        ("Y", z.bessel_y(&nu, p, rm, &mut cc)),
                        ("K", z.bessel_k(&nu, p, rm, &mut cc)),
                    ] {
                        if !invalid(v.re()) {
                            return Err(format!("{name}_{nu:?}({z:?}) p={p} {rm:?}: want InvalidArgument, got {v:?}"));
                        }
                    }
                }
            }
        }
    }
    Ok(())
}

// ---- R5 ----------------------------------------------------------------------------------------------------------

/// R5.1: real `K(m)` for `m > 1` is refused; R5.3/R5.4: `m = 1` and `m < 1` unchanged.
#[test]
fn r5_real_elliptic_k_above_one_is_refused() -> Res {
    let mut cc = cc()?;
    for p in precs() {
        let q = p + 1;
        let just_above = num(1, 0).add(
            &num(1, -i64::try_from(p).map_err(|e| e.to_string())?),
            q,
            RoundingMode::None,
        );
        let just_below = num(1, 0).sub(
            &num(1, -i64::try_from(p).map_err(|e| e.to_string())?),
            q,
            RoundingMode::None,
        );
        for rm in MODES {
            for m in [&just_above, &num(2, 0), &num(4, 0), &num(1, 60), &ExactNum::max_value(64)] {
                let v = m.elliptic_k(p, rm, &mut cc);
                if !invalid(&v) {
                    return Err(format!(
                        "K({m:?}) p={p} {rm:?}: want InvalidArgument, got {v:?}"
                    ));
                }
            }
            let below = just_below.elliptic_k(p, rm, &mut cc);
            if below.is_nan() || below.is_negative() || below.is_zero() {
                return Err(format!("K(1 - 2^-{p}) p={p} {rm:?}: got {below:?}"));
            }
            // R5.3 pin: K(1) is the exact pole +Inf in every mode (unchanged).
            let one = num(1, 0).elliptic_k(p, rm, &mut cc);
            if !one.is_inf_pos() {
                return Err(format!("K(1) p={p} {rm:?}: got {one:?}"));
            }
        }
    }
    Ok(())
}

// ---- R6 ----------------------------------------------------------------------------------------------------------

/// The sign of `P_n^m(x)` at `x = +-1`, `m != 0` (an exact zero): DLMF 14.6.1 and 14.9.3.
fn r6_negative(n: u32, m: i32, x_neg: bool) -> bool {
    let am = m.unsigned_abs();
    match (m > 0, x_neg) {
        (true, false) => am % 2 == 1,
        (true, true) => n % 2 == 1,
        (false, false) => false,
        (false, true) => (n + am) % 2 == 1,
    }
}

/// R6 neighbours: `m = 0` is a Legendre polynomial for any `x` (`|x| > 1` allowed), `m != 0` needs `|x| <= 1`, and
/// inside `|x| < 1` the associated function is the closed form (`P_1^1 = -sqrt(1-x^2)`, `P_1^-1 = sqrt(1-x^2)/2`,
/// `P_2^1 = -3x sqrt(1-x^2)`; irrational at x = 1/2, so the directed modes round).
#[test]
fn r6_assoc_legendre_off_the_unit_points() -> Res {
    let close = |got: &ExactNum, want: &ExactNum| {
        let d = ExactNum::sub_ref(got, want, 192, RoundingMode::ToEven).abs();
        d.compare(&num(1, -50)) == Some(-1)
    };
    let root = || num(3, -2).sqrt(192, RoundingMode::ToEven);
    for p in [64usize, 128] {
        for rm in MODES {
            let v = num(2, 0).assoc_legendre_p(3, 0, p, rm);
            if v.compare(&num(17, 0)) != Some(0) {
                return Err(format!("P_3(2) p={p} {rm:?}: got {v:?}"));
            }
            let v = neg(num(3, 0)).assoc_legendre_p(2, 0, p, rm);
            if v.compare(&num(13, 0)) != Some(0) {
                return Err(format!("P_2(-3) p={p} {rm:?}: got {v:?}"));
            }
            for m in [1, -1, 2] {
                let v = num(2, 0).assoc_legendre_p(3, m, p, rm);
                if !invalid(&v) {
                    return Err(format!(
                        "P_3^{m}(2) p={p} {rm:?}: want InvalidArgument, got {v:?}"
                    ));
                }
            }
            let half = num(1, -1);
            let v = half.assoc_legendre_p(1, 1, p, rm);
            if !close(&v, &neg(root())) {
                return Err(format!("P_1^1(1/2) p={p} {rm:?}: got {v:?}"));
            }
            let v = half.assoc_legendre_p(1, -1, p, rm);
            if !close(&v, &root().ldexp(-1, 192, RoundingMode::ToEven)) {
                return Err(format!("P_1^-1(1/2) p={p} {rm:?}: got {v:?}"));
            }
            let v = half.assoc_legendre_p(2, 1, p, rm);
            let want = root().mul(&num(3, -1), 192, RoundingMode::ToEven);
            if !close(&v, &neg(want)) {
                return Err(format!("P_2^1(1/2) p={p} {rm:?}: got {v:?}"));
            }
        }
    }
    Ok(())
}

/// R6.1-R6.5, exhaustive for `n <= 40`: exact signed zeros at `x = +-1`; `m = 0` gives `(+-1)^n`.
#[test]
fn r6_assoc_legendre_zeros_at_plus_minus_one_follow_the_formula() -> Res {
    let precs6 = [1, 2, 3, 8, 31, 32, 33, 53, 64, 65, 113, 128, 129, 256, 1024];
    for n in 0..=40u32 {
        let ni = i32::try_from(n).map_err(|e| e.to_string())?;
        for m in -ni..=ni {
            for x_neg in [false, true] {
                let x = if x_neg { neg(num(1, 0)) } else { num(1, 0) };
                for p in precs6 {
                    for rm in MODES {
                        let v = x.assoc_legendre_p(n, m, p, rm);
                        let ok = if m == 0 {
                            let want = if x_neg && n % 2 == 1 { neg(num(1, 0)) } else { num(1, 0) };
                            v.compare(&want) == Some(0) && !v.inexact()
                        } else {
                            signed_zero(&v, r6_negative(n, m, x_neg))
                        };
                        if !ok {
                            return Err(format!(
                                "P_{n}^{m}({x:?}) p={p} {rm:?}: got {v:?} (want {} zero)",
                                if r6_negative(n, m, x_neg) { "-" } else { "+" }
                            ));
                        }
                    }
                }
            }
        }
        for rm in MODES {
            let ni1 = i32::try_from(n + 1).map_err(|e| e.to_string())?;
            let v = num(1, 0).assoc_legendre_p(n, ni1, 64, rm);
            if !invalid(&v) {
                return Err(format!(
                    "P_{n}^{ni1}(1) {rm:?}: want InvalidArgument, got {v:?}"
                ));
            }
        }
    }
    Ok(())
}
