//! Audit c-ruling R4 (complex elliptic at `(inf, 0)` and at `m = 1`): tests from `R4-cases.md` (v2, with Cassie's
//! per-row check `r4-check.md`, sha256 366e5320…, adopted 2026-12-07 12:30 CT). Row numbers are the table's; M1..M8
//! are the rows Cassie added. Values for n > 1 never come from mpmath `elliprj` near p < 0 (Cassie's caveat 2): they are
//! the closed forms / contour-quadrature values in `tests/contract/cruling_golden.tsv` (MPFR module).

use zenith_float_num::{
    Consts, Error, ExactComplex, ExactNum, Radix, RoundingMode, Sign, INF_NEG, INF_POS,
};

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

const PRECS: [usize; 9] = [1, 2, 33, 53, 64, 65, 128, 1024, 8192];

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

fn num(m: u64, k: i64, neg: bool) -> ExactNum {
    let mut v = ExactNum::from_word(m, 64).ldexp(k, 64, RoundingMode::None);
    if neg {
        v.set_sign(Sign::Neg);
    }
    v
}

fn inf(neg: bool) -> ExactNum {
    if neg {
        INF_NEG
    } else {
        INF_POS
    }
}

fn c(re: ExactNum, im: ExactNum) -> ExactComplex {
    ExactComplex::new(re, im)
}

#[derive(Copy, Clone, Debug)]
enum P {
    Zero(bool),
    Inf(bool),
    /// finite nonzero with this sign
    Finite(bool),
    /// equal to zf's real asin(+-1) at the word-rounded p and the same mode (π/2 correctly rounded)
    HalfPi(bool),
    /// half of `HalfPi` (π/4 correctly rounded: the binary scaling is exact)
    QuarterPi(bool),
    /// exactly +1
    One,
}

fn part_ok(v: &ExactNum, want: P, p: usize, rm: RoundingMode, cc: &mut Consts) -> bool {
    match want {
        P::Zero(n) => v.is_zero() && v.is_negative() == n,
        P::Inf(n) => v.is_inf() && v.is_negative() == n,
        P::One => v.compare(&num(1, 0, false)) == Some(0) && !v.is_negative(),
        P::Finite(n) => !v.is_nan() && !v.is_inf() && !v.is_zero() && v.is_negative() == n,
        P::HalfPi(n) => {
            let hp = num(1, 0, n).asin(p.div_ceil(64) * 64, rm, cc);
            v.compare(&hp) == Some(0)
        }
        P::QuarterPi(n) => {
            let w = p.div_ceil(64) * 64;
            let qp = num(1, 0, n)
                .asin(w, rm, cc)
                .ldexp(-1, w, RoundingMode::None);
            v.compare(&qp) == Some(0)
        }
    }
}

fn want_parts(
    label: &str,
    v: &ExactComplex,
    re: P,
    im: P,
    p: usize,
    rm: RoundingMode,
    cc: &mut Consts,
) -> Res {
    if part_ok(v.re(), re, p, rm, cc) && part_ok(v.im(), im, p, rm, cc) {
        Ok(())
    } else {
        Err(format!(
            "{label} p={p} {rm:?}: want ({re:?}, {im:?}), got {v:?}"
        ))
    }
}

/// Rows 1a, 1b (keep): F(x|0) = E(x|0) = asin x at x = +-inf +-0i.
#[test]
fn r4_row1_elliptic_f_e_at_infinity_m_zero() -> Res {
    let mut cc = cc()?;
    let m0 = c(zero(false), zero(false));
    for re_neg in [false, true] {
        for im_neg in [false, true] {
            let x = c(inf(re_neg), zero(im_neg));
            for p in PRECS {
                for rm in MODES {
                    let f = x.elliptic_f(&m0, p, rm, &mut cc);
                    want_parts(
                        &format!("F({x:?}|0)"),
                        &f,
                        P::HalfPi(re_neg),
                        P::Inf(im_neg),
                        p,
                        rm,
                        &mut cc,
                    )?;
                    let e = x.elliptic_e(&m0, p, rm, &mut cc);
                    want_parts(
                        &format!("E({x:?}|0)"),
                        &e,
                        P::HalfPi(re_neg),
                        P::Inf(im_neg),
                        p,
                        rm,
                        &mut cc,
                    )?;
                }
            }
        }
    }
    Ok(())
}

/// Rows 2a, 2b (keep) and 2c (change): E(+inf +-0i) = (+0, -+inf), E(-inf +-0i) = (+inf, -+0).
#[test]
fn r4_row2_elliptic_e_complete_at_infinity() -> Res {
    let mut cc = cc()?;
    for im_neg in [false, true] {
        for p in PRECS {
            for rm in MODES {
                let v = c(inf(false), zero(im_neg)).elliptic_e_complete(p, rm, &mut cc);
                want_parts(
                    "E(+inf)",
                    &v,
                    P::Zero(false),
                    P::Inf(!im_neg),
                    p,
                    rm,
                    &mut cc,
                )?;
                let w = c(inf(true), zero(im_neg)).elliptic_e_complete(p, rm, &mut cc);
                want_parts(
                    "E(-inf)",
                    &w,
                    P::Inf(false),
                    P::Zero(!im_neg),
                    p,
                    rm,
                    &mut cc,
                )?;
            }
        }
    }
    Ok(())
}

/// Rows 3a, 3b, 3c (change): K(+-inf +-0i) = (+0, +-0); K(1 +-0i) = (+inf, +-0).
#[test]
fn r4_row3_elliptic_k_at_infinity_and_one() -> Res {
    let mut cc = cc()?;
    for im_neg in [false, true] {
        for p in PRECS {
            for rm in MODES {
                for re_neg in [false, true] {
                    let v = c(inf(re_neg), zero(im_neg)).elliptic_k(p, rm, &mut cc);
                    want_parts(
                        &format!("K({}inf)", if re_neg { "-" } else { "+" }),
                        &v,
                        P::Zero(false),
                        P::Zero(im_neg),
                        p,
                        rm,
                        &mut cc,
                    )?;
                }
                let one = c(num(1, 0, false), zero(im_neg)).elliptic_k(p, rm, &mut cc);
                want_parts("K(1)", &one, P::Inf(false), P::Zero(im_neg), p, rm, &mut cc)?;
            }
        }
    }
    Ok(())
}

/// Rows 4a (keep), 4b, 4c (change): Pi(+inf +-0i | m) = (sigma 0, +-0 from Im n), sigma = -sign Re(K(m) - E(m)) (+ when
/// K = E, i.e. m = 0). Row 4d (changed by Cassie): Pi(-inf +-0i | m) = (+0, +-0 from Im n) for real m < 1, and
/// (+0, sign Im(K(m) - E(m)) 0) whatever n's zero is for non-real m and for real m > 1 +-0i.
/// One quarter of the `m` rows (index mod 4). This and `r4_m7_f_e_at_infinite_x` were the
/// stragglers of this binary in the debug gate (logs4, ee9c19d0: audit_cruling_r4 174 s, the
/// other 18 tests done in the first minute); split, RUST_TEST_THREADS=4 runs parts in parallel.
fn r4_row4_pi_complete_at_infinite_n(part: usize) -> Res {
    let mut cc = cc()?;
    // (m, sigma negative?, Im(K-E) negative for the 4d rule: None = follow n's zero)
    let ms = [
        (c(zero(false), zero(false)), false, None),
        (c(num(1, -1, false), zero(false)), true, None),
        (c(num(3, 0, true), zero(false)), false, None),
        (c(num(1023, -10, false), zero(false)), true, None),
        (c(num(1, 0, false), num(1, 0, false)), true, Some(false)),
        (c(num(1, 0, false), num(1, 0, true)), true, Some(true)),
        (c(num(2, 0, false), zero(false)), true, Some(false)),
        (c(num(2, 0, false), zero(true)), true, Some(true)),
    ];
    let mut n_ms = 0usize;
    for (i, (m, sigma_neg, d_im)) in ms.iter().enumerate() {
        if i % 4 != part {
            continue;
        }
        n_ms += 1;
        for im_neg in [false, true] {
            for p in PRECS {
                for rm in MODES {
                    let v = c(inf(false), zero(im_neg)).elliptic_pi_complete(m, p, rm, &mut cc);
                    want_parts(
                        &format!("4c Pi(+inf|{m:?})"),
                        &v,
                        P::Zero(*sigma_neg),
                        P::Zero(im_neg),
                        p,
                        rm,
                        &mut cc,
                    )?;
                    let w = c(inf(true), zero(im_neg)).elliptic_pi_complete(m, p, rm, &mut cc);
                    want_parts(
                        &format!("4d Pi(-inf|{m:?})"),
                        &w,
                        P::Zero(false),
                        P::Zero(d_im.unwrap_or(im_neg)),
                        p,
                        rm,
                        &mut cc,
                    )?;
                }
            }
        }
    }
    assert_eq!(n_ms, 2, "part {part} ran {n_ms} m rows of 8");
    Ok(())
}

#[test]
fn r4_row4_pi_complete_at_infinite_n_0() -> Res {
    r4_row4_pi_complete_at_infinite_n(0)
}

#[test]
fn r4_row4_pi_complete_at_infinite_n_1() -> Res {
    r4_row4_pi_complete_at_infinite_n(1)
}

#[test]
fn r4_row4_pi_complete_at_infinite_n_2() -> Res {
    r4_row4_pi_complete_at_infinite_n(2)
}

#[test]
fn r4_row4_pi_complete_at_infinite_n_3() -> Res {
    r4_row4_pi_complete_at_infinite_n(3)
}

/// Rows 5a (the zero follows Im m), 5b/5c shapes (values in the MPFR module), 5d, 5e (keep) and, with Cassie's change,
/// 5f: Pi(+inf +-0i | 1 +-0i) = (-inf, sign(Im n) 0), Pi(-inf +-0i | 1 +-0i) = (+inf, sign(Im m) 0) (m = 1 is tested
/// before n = inf). Every row is run with both signs of Im m and both signs of the n-side (M8 conjugates).
#[test]
fn r4_row5_pi_complete_at_m_one() -> Res {
    let mut cc = cc()?;
    for m_neg in [false, true] {
        let m1 = c(num(1, 0, false), zero(m_neg));
        for p in PRECS {
            for rm in MODES {
                for n in [
                    c(num(2, 0, true), zero(true)),
                    c(num(2, 0, true), zero(false)),
                    c(num(1, -1, false), zero(false)),
                    c(num(1, -2, true), zero(true)),
                ] {
                    let v = n.elliptic_pi_complete(&m1, p, rm, &mut cc);
                    want_parts(
                        &format!("5a Pi({n:?}|{m1:?})"),
                        &v,
                        P::Inf(false),
                        P::Zero(m_neg),
                        p,
                        rm,
                        &mut cc,
                    )?;
                }
                for n_neg in [false, true] {
                    let v =
                        c(num(2, 0, false), zero(n_neg)).elliptic_pi_complete(&m1, p, rm, &mut cc);
                    want_parts(
                        "5b Pi(2+-0i|1)",
                        &v,
                        P::Inf(true),
                        P::Finite(n_neg),
                        p,
                        rm,
                        &mut cc,
                    )?;
                    let w = c(num(1, 0, false), num(1, 0, n_neg))
                        .elliptic_pi_complete(&m1, p, rm, &mut cc);
                    want_parts(
                        "5c Pi(1+-i|1)",
                        &w,
                        P::Finite(false),
                        P::Inf(n_neg),
                        p,
                        rm,
                        &mut cc,
                    )?;
                    let f1 = c(inf(false), zero(n_neg)).elliptic_pi_complete(&m1, p, rm, &mut cc);
                    want_parts(
                        "5f Pi(+inf|1)",
                        &f1,
                        P::Inf(true),
                        P::Zero(n_neg),
                        p,
                        rm,
                        &mut cc,
                    )?;
                    let f2 = c(inf(true), zero(n_neg)).elliptic_pi_complete(&m1, p, rm, &mut cc);
                    want_parts(
                        "5f Pi(-inf|1)",
                        &f2,
                        P::Inf(false),
                        P::Zero(m_neg),
                        p,
                        rm,
                        &mut cc,
                    )?;
                }
                let d1 =
                    c(num(2, 0, false), num(1, 0, false)).elliptic_pi_complete(&m1, p, rm, &mut cc);
                want_parts(
                    "5d Pi(2+i|1)",
                    &d1,
                    P::Inf(true),
                    P::Inf(false),
                    p,
                    rm,
                    &mut cc,
                )?;
                let d2 =
                    c(num(1, -1, false), num(1, 0, true)).elliptic_pi_complete(&m1, p, rm, &mut cc);
                want_parts(
                    "5d Pi(1/2-i|1)",
                    &d2,
                    P::Inf(false),
                    P::Inf(true),
                    p,
                    rm,
                    &mut cc,
                )?;
                let e = c(num(1, 0, false), zero(false)).elliptic_pi_complete(&m1, p, rm, &mut cc);
                if !(e.re().is_nan() && e.re().err() == Some(Error::InvalidArgument)) {
                    return Err(format!(
                        "5e Pi(1|1) p={p} {rm:?}: want InvalidArgument, got {e:?}"
                    ));
                }
            }
        }
    }
    Ok(())
}

/// M1 (Cassie): E(1 +-0i) = (1, -+0), the real zero-sign change like 3c (dE/dm -> -inf, so Im E(1 - d + i delta) < 0).
#[test]
fn r4_m1_elliptic_e_complete_at_one() -> Res {
    let mut cc = cc()?;
    for im_neg in [false, true] {
        for p in PRECS {
            for rm in MODES {
                let v = c(num(1, 0, false), zero(im_neg)).elliptic_e_complete(p, rm, &mut cc);
                want_parts("E(1)", &v, P::One, P::Zero(!im_neg), p, rm, &mut cc)?;
            }
        }
    }
    Ok(())
}

fn other_infinite_ms() -> Vec<ExactComplex> {
    let mut v = Vec::new();
    for re_inf_neg in [false, true] {
        for y in [num(1, 0, false), num(1, 0, true), num(1, 60, false), num(3, -5, true)] {
            v.push(c(inf(re_inf_neg), y));
        }
        for y_neg in [false, true] {
            v.push(c(inf(re_inf_neg), inf(y_neg)));
        }
    }
    for (mant, x_neg) in [(0u64, false), (1, false), (5, true)] {
        for y_neg in [false, true] {
            let x = if mant == 0 { zero(false) } else { num(mant, 0, x_neg) };
            v.push(c(x, inf(y_neg)));
        }
    }
    v
}

/// M2 (Cassie): K(m) at every other infinite m (+-inf + iy, x + i inf, +-inf + i inf): (+0, sign(Im m) 0).
#[test]
fn r4_m2_elliptic_k_at_other_infinities() -> Res {
    let mut cc = cc()?;
    for m in other_infinite_ms() {
        for p in PRECS {
            for rm in MODES {
                let v = m.elliptic_k(p, rm, &mut cc);
                want_parts(
                    &format!("K({m:?})"),
                    &v,
                    P::Zero(false),
                    P::Zero(m.im().is_negative()),
                    p,
                    rm,
                    &mut cc,
                )?;
            }
        }
    }
    Ok(())
}

/// M3 (Cassie): E(m) at the other infinities: m = +inf + iy -> (+0, -sign(y) inf); m = -inf + iy -> (+inf, -sign(y) 0);
/// m = x + i inf and m = +-inf + i inf -> (+inf, -sign(Im m) inf).
#[test]
fn r4_m3_elliptic_e_complete_at_other_infinities() -> Res {
    let mut cc = cc()?;
    for m in other_infinite_ms() {
        let y_neg = m.im().is_negative();
        let (re, im) = if m.im().is_inf() {
            (P::Inf(false), P::Inf(!y_neg))
        } else if m.re().is_negative() {
            (P::Inf(false), P::Zero(!y_neg))
        } else {
            (P::Zero(false), P::Inf(!y_neg))
        };
        for p in PRECS {
            for rm in MODES {
                let v = m.elliptic_e_complete(p, rm, &mut cc);
                want_parts(&format!("E({m:?})"), &v, re, im, p, rm, &mut cc)?;
            }
        }
    }
    Ok(())
}

/// M4 (Cassie): Pi(n | m) at infinite m, real n < 1: (+0, sign(Im m) 0) (m = +-inf +-0i, and the other infinite
/// directions by the sign of Im m); n and m both infinite: the convention (+0, +0).
#[test]
fn r4_m4_pi_complete_at_infinite_m() -> Res {
    let mut cc = cc()?;
    let ns = [
        c(zero(false), zero(false)),
        c(num(1, -1, false), zero(false)),
        c(num(3, 0, true), zero(false)),
        c(num(3, 0, true), zero(true)),
    ];
    let ms = [
        c(inf(false), zero(false)),
        c(inf(false), zero(true)),
        c(inf(true), zero(false)),
        c(inf(true), zero(true)),
    ];
    for n in &ns {
        for m in &ms {
            for p in PRECS {
                for rm in MODES {
                    let v = n.elliptic_pi_complete(m, p, rm, &mut cc);
                    want_parts(
                        &format!("Pi({n:?}|{m:?})"),
                        &v,
                        P::Zero(false),
                        P::Zero(m.im().is_negative()),
                        p,
                        rm,
                        &mut cc,
                    )?;
                }
            }
        }
    }
    for n in [
        c(inf(false), zero(false)),
        c(inf(false), zero(true)),
        c(inf(true), zero(false)),
        c(inf(true), zero(true)),
    ] {
        for m in &ms {
            let v = n.elliptic_pi_complete(m, 64, RoundingMode::ToEven, &mut cc);
            want_parts(
                &format!("Pi({n:?}|{m:?})"),
                &v,
                P::Zero(false),
                P::Zero(false),
                64,
                RoundingMode::ToEven,
                &mut cc,
            )?;
        }
    }
    Ok(())
}

/// M6 (Cassie): F(x | 1 +-0i), E(x | 1 +-0i). a/b keep (atanh x, x); c: real |x| > 1 (incl. +-inf) with
/// sign(Im m) != sign(Re x) sign(Im x) refuses (no limit: whichever infinitesimal dominates decides).
#[test]
fn r4_m6_elliptic_f_e_at_m_one_refuse_mixed_cut_sides() -> Res {
    let mut cc = cc()?;
    for m_neg in [false, true] {
        let m1 = c(num(1, 0, false), zero(m_neg));
        for x_inf in [false, true] {
            for x_re_neg in [false, true] {
                for x_im_neg in [false, true] {
                    let x = if x_inf {
                        c(inf(x_re_neg), zero(x_im_neg))
                    } else {
                        c(num(2, 0, x_re_neg), zero(x_im_neg))
                    };
                    let same_side = m_neg == (x_re_neg != x_im_neg);
                    for p in [1, 33, 64, 128] {
                        for rm in MODES {
                            let f = x.elliptic_f(&m1, p, rm, &mut cc);
                            let e = x.elliptic_e(&m1, p, rm, &mut cc);
                            let refused = |v: &ExactComplex| {
                                v.re().err() == Some(Error::InvalidArgument)
                                    && v.im().err() == Some(Error::InvalidArgument)
                            };
                            let label = format!("M6 x={x:?} m={m1:?} p={p} {rm:?}");
                            if !same_side {
                                // M6c: F and E each refuse.
                                if !refused(&f) || !refused(&e) {
                                    return Err(format!(
                                        "{label}: want F and E refused, got F={f:?} E={e:?}"
                                    ));
                                }
                                continue;
                            }
                            // M6b: F = atanh(x) on the shared side, E = x; checked separately.
                            let e_is_x = e.re().compare(x.re()) == Some(0)
                                && e.re().is_negative() == x.re().is_negative()
                                && e.im().is_zero()
                                && e.im().is_negative() == x.im().is_negative();
                            if !e_is_x {
                                return Err(format!("{label}: want E = x, got {e:?}"));
                            }
                            if x_inf {
                                // catanh(+-inf +- i0) = (+-0, +-pi/2) (C99 Annex G).
                                want_parts(
                                    &label,
                                    &f,
                                    P::Zero(x_re_neg),
                                    P::HalfPi(x_im_neg),
                                    p,
                                    rm,
                                    &mut cc,
                                )?;
                            } else if f.re().is_nan()
                                || f.im().is_nan()
                                || f.re().is_negative() != x_re_neg
                            {
                                return Err(format!("{label}: want F = atanh(x), got {f:?}"));
                            }
                        }
                    }
                }
            }
        }
        // |x| < 1, x = +-1 and non-real x: kept (E = x exactly).
        for x in [
            c(num(1, -1, false), zero(false)),
            c(num(1, 0, false), zero(true)),
            c(num(1, 0, true), num(1, -3, false)),
        ] {
            let e = x.elliptic_e(&m1, 64, RoundingMode::ToEven, &mut cc);
            if e.re().compare(x.re()) != Some(0)
                || e.im().compare(x.im()) != Some(0)
                || e.re().is_nan()
            {
                return Err(format!("M6a E({x:?}|{m1:?}) = {e:?}"));
            }
        }
    }
    Ok(())
}

/// The 8 golden rows dropped from `cruling_golden.tsv` (`r2b-f-1p0,0-m`: F(-2 +0i | 1 +0i) at p = 53, 64, 128, 256, parts
/// re and im) are now refusals (M6c): each of those inputs returns InvalidArgument in both parts, in every mode.
#[test]
fn r4_m6c_dropped_golden_rows_are_refusals() -> Res {
    let mut cc = cc()?;
    let x = c(num(2, 0, true), zero(false));
    let m1 = c(num(1, 0, false), zero(false));
    for p in [53usize, 64, 128, 256] {
        for rm in MODES {
            let f = x.elliptic_f(&m1, p, rm, &mut cc);
            if f.re().err() != Some(Error::InvalidArgument)
                || f.im().err() != Some(Error::InvalidArgument)
            {
                return Err(format!(
                    "F(-2+0i | 1+0i) p={p} {rm:?}: want InvalidArgument, got {f:?}"
                ));
            }
        }
    }
    Ok(())
}

fn sgn(s: &str) -> (bool, bool) {
    let b = s.as_bytes();
    (b.first() == Some(&b'-'), b.get(1) == Some(&b'-'))
}

/// M4 for non-real n (and conjugates, M8): `Pi(n | m) ~ (ln(4w) + h(n)) / w`, `w = sqrt(-m)`,
/// `h(n) = sqrt(n/(1-n)) atan(sqrt(n/(1-n)))`. `m = +inf + iy`: `(sign(pi/2 - s Im h), s)`, `s = sign y`;
/// `m = -inf + iy`: `(+, sign Im h)`; `Im m` infinite: `(+, sign Im m)`. The sign table is the independent quadrature
/// check `~/spence-work/zf-cruling/oracle/r4_m4_m5_quad.py` (log 1313-r4-m4m5-oracle2.log, all PASS); n = 5 +- i has
/// `|Im h| = 1.66 > pi/2`, so the real part flips there.
#[test]
fn r4_m4_pi_complete_at_infinite_m_non_real_n() -> Res {
    let mut cc = cc()?;
    let one = || num(1, 0, false);
    let ms = [
        (c(inf(false), zero(false)), 0),
        (c(inf(true), zero(false)), 1),
        (c(inf(false), zero(true)), 2),
        (c(inf(true), zero(true)), 3),
        (c(inf(false), one()), 0),
        (c(inf(true), one()), 1),
        (c(inf(false), num(1, 0, true)), 2),
        (c(inf(true), num(1, 0, true)), 3),
    ];
    let rows = [
        (c(one(), one()), ["++", "++", "+-", "++"]),
        (c(one(), num(1, 0, true)), ["++", "+-", "+-", "+-"]),
        (
            c(num(2, 0, true), num(3, 0, false)),
            ["++", "++", "+-", "++"],
        ),
        (
            c(num(2, 0, true), num(3, 0, true)),
            ["++", "+-", "+-", "+-"],
        ),
        (c(num(5, 0, false), one()), ["-+", "++", "+-", "++"]),
        (
            c(num(5, 0, false), num(1, 0, true)),
            ["++", "+-", "--", "+-"],
        ),
    ];
    for (n, want) in &rows {
        for (m, k) in &ms {
            let (re_neg, im_neg) = sgn(want[*k]);
            for p in [1usize, 33, 53, 64, 128, 1024] {
                for rm in MODES {
                    let v = n.elliptic_pi_complete(m, p, rm, &mut cc);
                    want_parts(
                        &format!("Pi({n:?}|{m:?})"),
                        &v,
                        P::Zero(re_neg),
                        P::Zero(im_neg),
                        p,
                        rm,
                        &mut cc,
                    )?;
                }
            }
        }
        for (m, im_neg) in [
            (c(num(3, 0, false), inf(false)), false),
            (c(num(3, 0, false), inf(true)), true),
            (c(inf(true), inf(false)), false),
            (c(inf(false), inf(true)), true),
        ] {
            let v = n.elliptic_pi_complete(&m, 64, RoundingMode::ToEven, &mut cc);
            want_parts(
                &format!("Pi({n:?}|{m:?})"),
                &v,
                P::Zero(false),
                P::Zero(im_neg),
                64,
                RoundingMode::ToEven,
                &mut cc,
            )?;
        }
    }
    Ok(())
}

/// M5: infinite non-real n, finite m != 1 (and conjugates). `n = +inf + iy` is row 4c with sign(y): `(sigma, sign y)`,
/// `sigma = -sign Re(K - E)` (+ when K = E); `n = -inf + iy` is row 4d with sign(y) for n's zero: real m < 1 gives
/// `(+, sign y)`, non-real m and m > 1 +- 0i give `(+, sign Im(K - E))`; `Im n` infinite gives `(+, sign Im n)`.
/// Cassie derived these by hand; the independent check is the detour quadrature (no R_J) in
/// `~/spence-work/zf-cruling/oracle/r4_m4_m5_quad.py`, log 1312-r4-m4m5-oracle.log / 1313-r4-m4m5-oracle2.log (80 M5 rows PASS).
#[test]
fn r4_m5_pi_complete_at_other_infinite_n() -> Res {
    let mut cc = cc()?;
    // (m, Re(K - E) > 0, Some(Im(K - E) < 0) or None for real m < 1)
    let ms = [
        (c(num(1, -1, false), zero(false)), true, None),
        (c(num(3, 0, true), zero(false)), false, None),
        (c(num(999, -10, false), zero(false)), true, None),
        (c(zero(false), zero(false)), false, None),
        (c(num(1, 0, false), num(1, 0, false)), true, Some(false)),
        (c(num(1, 0, false), num(1, 0, true)), true, Some(true)),
        (c(num(2, 0, false), zero(false)), true, Some(false)),
        (c(num(2, 0, false), zero(true)), true, Some(true)),
    ];
    for (m, ke_re_pos, ke_im_neg) in &ms {
        for y_neg in [false, true] {
            let y = || num(1, 0, y_neg);
            let cases = [
                (c(inf(false), y()), *ke_re_pos, y_neg),
                (c(inf(true), y()), false, ke_im_neg.unwrap_or(y_neg)),
                (c(num(3, 0, false), inf(y_neg)), false, y_neg),
                (c(inf(false), inf(y_neg)), false, y_neg),
                (c(inf(true), inf(y_neg)), false, y_neg),
            ];
            for (n, re_neg, im_neg) in &cases {
                for p in [1usize, 33, 64, 128] {
                    for rm in MODES {
                        let v = n.elliptic_pi_complete(m, p, rm, &mut cc);
                        want_parts(
                            &format!("Pi({n:?}|{m:?})"),
                            &v,
                            P::Zero(*re_neg),
                            P::Zero(*im_neg),
                            p,
                            rm,
                            &mut cc,
                        )?;
                    }
                }
            }
        }
    }
    Ok(())
}

const M7_GOLDEN: &str = include_str!("contract/m7_golden.tsv");

fn m7_num(tok: &str, cc: &mut Consts) -> ExactNum {
    match tok {
        "+inf" => inf(false),
        "-inf" => inf(true),
        "+0" => zero(false),
        "-0" => zero(true),
        _ => ExactNum::parse(tok, Radix::Dec, 320, RoundingMode::ToEven, cc),
    }
}

fn m7_part_ok(v: &ExactNum, tok: &str, p: usize, cc: &mut Consts) -> bool {
    match tok {
        "NaN" => v.err() == Some(Error::InvalidArgument),
        "+inf" | "-inf" | "+0" | "-0" => {
            let want = m7_num(tok, cc);
            (v.is_inf() == want.is_inf())
                && v.is_zero() == want.is_zero()
                && v.is_negative() == want.is_negative()
        }
        _ => {
            let want = m7_num(tok, cc);
            if v.is_nan() || v.is_inf() || v.is_zero() || v.is_negative() != want.is_negative() {
                return false;
            }
            if p < 64 {
                return true;
            }
            // 50-digit references (~166 bits); the result is rounded at the word-rounded p.
            let bits = p.div_ceil(64) * 64;
            let tol = bits.min(160) as i64 - 4;
            let d = ExactNum::sub_ref(v, &want, 320, RoundingMode::ToEven).abs();
            let bound = want.abs().ldexp(-tol, 320, RoundingMode::ToEven);
            d.compare(&bound) == Some(-1)
        }
    }
}

/// M7 (and M8 conjugates): F(x | m), E(x | m) at infinite x, m not in {0, 1}, every direction class
/// (x = +-inf + iy with y = +-0, +-1, 2.5; x = r +- i inf with r = +-0, +-1.5; the four diagonals) and
/// m in {0.5, 2, 7.5, 1023/1024, -3, -0.25} with both zero signs, 1 +- i, -2 +- 3i, 3 - 0.5i, +-0.5i.
/// Reference: `tests/contract/m7_golden.tsv` from `gen_m7_golden.py` (closed forms and Cassie's
/// F = u R_F(A, B, +0) at 60 digits, each row checked against the definition x R_F - (m/3) x^3 R_D at
/// |x| = 1e30, dps 300: 374/374 PASS). Includes Cassie's U2/V1 samples (m = 0.5, -3, 1 + i, 2 +- 0i).
/// NaN rows: the diagonal with Re m = +-0 where no cut side or finite part follows (open items).
/// One quarter of the golden rows (row index mod 4); split for the straggler reason at
/// `r4_row4_pi_complete_at_infinite_n`. Every row, precision and mode still runs.
fn r4_m7_f_e_at_infinite_x(part: usize) -> Res {
    let mut cc = cc()?;
    let mut rows = 0usize;
    for line in M7_GOLDEN
        .lines()
        .filter(|l| !l.starts_with('#') && !l.is_empty())
        .enumerate()
        .filter(|(i, _)| i % 4 == part)
        .map(|(_, line)| line)
    {
        let t: Vec<&str> = line.split('\t').collect();
        if t.len() != 8 {
            return Err(format!("bad golden line {line:?}"));
        }
        let m = c(m7_num(t[0], &mut cc), m7_num(t[1], &mut cc));
        let x = c(m7_num(t[2], &mut cc), m7_num(t[3], &mut cc));
        for p in [1usize, 33, 64, 128, 256] {
            for rm in MODES {
                let f = x.elliptic_f(&m, p, rm, &mut cc);
                let e = x.elliptic_e(&m, p, rm, &mut cc);
                let ok = m7_part_ok(f.re(), t[4], p, &mut cc)
                    && m7_part_ok(f.im(), t[5], p, &mut cc)
                    && m7_part_ok(e.re(), t[6], p, &mut cc)
                    && m7_part_ok(e.im(), t[7], p, &mut cc);
                if !ok {
                    return Err(format!("M7 row {line:?} p={p} {rm:?}: F={f:?} E={e:?}"));
                }
            }
        }
        rows += 1;
    }
    let want_rows = [94usize, 94, 93, 93][part];
    if rows != want_rows {
        return Err(format!(
            "M7 golden part {part} has {rows} rows, want {want_rows} of 374"
        ));
    }
    Ok(())
}

#[test]
fn r4_m7_f_e_at_infinite_x_0() -> Res {
    r4_m7_f_e_at_infinite_x(0)
}

#[test]
fn r4_m7_f_e_at_infinite_x_1() -> Res {
    r4_m7_f_e_at_infinite_x(1)
}

#[test]
fn r4_m7_f_e_at_infinite_x_2() -> Res {
    r4_m7_f_e_at_infinite_x(2)
}

#[test]
fn r4_m7_f_e_at_infinite_x_3() -> Res {
    r4_m7_f_e_at_infinite_x(3)
}

/// M7 finite parts are correctly rounded: at p = 64, 128 the Down and Up results bracket the 50-digit reference and
/// are at most one ulp apart (|v_up - v_down| <= |ref| 2^(1-p)), and ToZero / FromZero pick the matching end.
#[test]
fn r4_m7_finite_parts_round_by_mode() -> Res {
    let mut cc = cc()?;
    let mut checked = 0usize;
    for line in M7_GOLDEN
        .lines()
        .filter(|l| !l.starts_with('#') && !l.is_empty())
    {
        let t: Vec<&str> = line.split('\t').collect();
        let m = c(m7_num(t[0], &mut cc), m7_num(t[1], &mut cc));
        let x = c(m7_num(t[2], &mut cc), m7_num(t[3], &mut cc));
        for (k, tok) in t.iter().enumerate().skip(4) {
            if matches!(*tok, "NaN" | "+inf" | "-inf" | "+0" | "-0") {
                continue;
            }
            let want = m7_num(tok, &mut cc);
            for p in [64usize, 128] {
                let mut at = |rm| {
                    let v = if k < 6 {
                        x.elliptic_f(&m, p, rm, &mut cc)
                    } else {
                        x.elliptic_e(&m, p, rm, &mut cc)
                    };
                    let (re, im) = v.into_parts();
                    if k % 2 == 0 {
                        re
                    } else {
                        im
                    }
                };
                let lo = at(RoundingMode::Down);
                let hi = at(RoundingMode::Up);
                let tz = at(RoundingMode::ToZero);
                let fz = at(RoundingMode::FromZero);
                let gap = ExactNum::sub_ref(&hi, &lo, 320, RoundingMode::ToEven);
                let ulp = want
                    .abs_ref()
                    .ldexp(1 - p as i64, 320, RoundingMode::ToEven);
                let (tz_want, fz_want) = if want.is_negative() { (&hi, &lo) } else { (&lo, &hi) };
                let ok = matches!(lo.compare(&want), Some(c) if c <= 0)
                    && matches!(hi.compare(&want), Some(c) if c >= 0)
                    && matches!(gap.compare(&ulp), Some(c) if c <= 0)
                    && tz.compare(tz_want) == Some(0)
                    && fz.compare(fz_want) == Some(0);
                if !ok {
                    return Err(format!("M7 rounding {line:?} col {k} p={p}: down {lo:?} up {hi:?} tz {tz:?} fz {fz:?}"));
                }
                checked += 1;
            }
        }
    }
    if checked == 0 {
        return Err("no finite M7 parts checked".into());
    }
    Ok(())
}

/// M4 at real n > 1 +- 0i (and conjugates): the h(n) rule on n's side. Independent check: quadrature at
/// n = N +- 1e-3 i, `~/spence-work/zf-cruling/oracle/r4_m4_real_n_gt1.py`, log 1411-r4-m4-real-n-gt1b.log (24/24 PASS).
#[test]
fn r4_m4_pi_complete_at_infinite_m_real_n_above_one() -> Res {
    let mut cc = cc()?;
    // m order: +inf+i0, -inf+i0, +inf-i0, -inf-i0
    let ms = [
        c(inf(false), zero(false)),
        c(inf(true), zero(false)),
        c(inf(false), zero(true)),
        c(inf(true), zero(true)),
    ];
    for nn in [num(3, -1, false), num(5, 0, false), num(100, 0, false)] {
        for (n_im_neg, want) in
            [(false, ["-+", "++", "+-", "++"]), (true, ["++", "+-", "--", "+-"])]
        {
            let n = c(nn.neg_ref().neg_ref(), zero(n_im_neg));
            for (m, w) in ms.iter().zip(want) {
                let (re_neg, im_neg) = sgn(w);
                for p in [1usize, 64, 128] {
                    for rm in MODES {
                        let v = n.elliptic_pi_complete(m, p, rm, &mut cc);
                        want_parts(
                            &format!("Pi({n:?}|{m:?})"),
                            &v,
                            P::Zero(re_neg),
                            P::Zero(im_neg),
                            p,
                            rm,
                            &mut cc,
                        )?;
                    }
                }
            }
        }
    }
    Ok(())
}

/// Pi(n | 1 +- 0i) at infinite non-real n (and conjugates): m = 1 is held and the limit is taken in n (row 5f's
/// principle) of the ruled rows: 5d `(sign(1 - Re n) inf, sign(Im n) inf)` is constant in n, so n = +-inf + iy and the
/// diagonals give `(-sign(Re n) inf, sign(Im n) inf)` and n = x + i inf gives `(sign(1 - x) inf, sign(Im n) inf)`;
/// 5c at n = 1 + i inf gives `(+0, sign(Im n) inf)`: Re c(1 + iy) ~ 1.1107 / sqrt|y| > 0
/// (`~/spence-work/zf-cruling/oracle/r4_pi_m1_inf.py`, log 1411-r4-pi-m1-inf.log).
#[test]
fn r4_row5_pi_complete_m1_at_infinite_non_real_n() -> Res {
    let mut cc = cc()?;
    for m_neg in [false, true] {
        let m = c(num(1, 0, false), zero(m_neg));
        for y_neg in [false, true] {
            let im_inf = P::Inf(y_neg);
            let cases = [
                (c(inf(false), num(1, 0, y_neg)), P::Inf(true), P::Inf(y_neg)),
                (c(inf(true), num(1, 0, y_neg)), P::Inf(false), P::Inf(y_neg)),
                (c(num(3, 0, false), inf(y_neg)), P::Inf(true), im_inf),
                (c(num(1, -1, false), inf(y_neg)), P::Inf(false), im_inf),
                (c(num(3, 0, true), inf(y_neg)), P::Inf(false), im_inf),
                (c(num(1, 0, false), inf(y_neg)), P::Zero(false), im_inf),
                (c(inf(false), inf(y_neg)), P::Inf(true), im_inf),
                (c(inf(true), inf(y_neg)), P::Inf(false), im_inf),
            ];
            for (n, re, im) in cases {
                for p in [1usize, 64, 128] {
                    for rm in MODES {
                        let v = n.elliptic_pi_complete(&m, p, rm, &mut cc);
                        want_parts(&format!("Pi({n:?}|{m:?})"), &v, re, im, p, rm, &mut cc)?;
                    }
                }
            }
        }
    }
    Ok(())
}

/// The infinite inputs of the RC1 tests: every sign quadrant, real and imaginary axes, finite other part, diagonals.
fn rc1_infinite_xs() -> Vec<ExactComplex> {
    let mut v = Vec::new();
    for re_neg in [false, true] {
        for im in [
            zero(false),
            zero(true),
            num(3, -1, false),
            num(3, -1, true),
            inf(false),
            inf(true),
        ] {
            v.push(c(inf(re_neg), im));
        }
    }
    for re in [zero(false), zero(true), num(2, 0, false), num(2, 0, true)] {
        for im_neg in [false, true] {
            v.push(c(re.neg_ref().neg_ref(), inf(im_neg)));
        }
    }
    v
}

/// C99 Annex G (G.6.2.3 catanh, G.6.2.2 casinh with casin(z) = -i casinh(iz)) at infinite z, conjugate and odd symmetry:
/// catanh(z) = (sign(Re z) 0, sign(Im z) pi/2); casin(+-inf + iy) = (+-pi/2, sign(y) inf), casin(r +- i inf) =
/// (sign(r) 0, +-inf), casin(+-inf +- i inf) = (+-pi/4, +-inf). pi/2 and pi/4 correctly rounded in every mode.
fn rc1_want_atanh(x: &ExactComplex) -> (P, P) {
    (
        P::Zero(x.re().is_negative()),
        P::HalfPi(x.im().is_negative()),
    )
}

fn rc1_want_asin(x: &ExactComplex) -> (P, P) {
    let re = match (x.re().is_inf(), x.im().is_inf()) {
        (true, false) => P::HalfPi(x.re().is_negative()),
        (false, true) => P::Zero(x.re().is_negative()),
        _ => P::QuarterPi(x.re().is_negative()),
    };
    (re, P::Inf(x.im().is_negative()))
}

const RC1_PRECS: [usize; 10] = [1, 2, 32, 33, 53, 64, 65, 128, 1024, 8192];

/// RC1 (Cassie's fix-check at 81e1ecbc): complex atanh and asin at infinite input follow Annex G instead of refusing.
#[test]
fn rc1_catanh_casin_annex_g_at_infinity() -> Res {
    let mut cc = cc()?;
    for x in rc1_infinite_xs() {
        for p in RC1_PRECS {
            for rm in MODES {
                let (re, im) = rc1_want_atanh(&x);
                want_parts(
                    &format!("atanh({x:?})"),
                    &x.atanh(p, rm, &mut cc),
                    re,
                    im,
                    p,
                    rm,
                    &mut cc,
                )?;
                let (re, im) = rc1_want_asin(&x);
                want_parts(
                    &format!("asin({x:?})"),
                    &x.asin(p, rm, &mut cc),
                    re,
                    im,
                    p,
                    rm,
                    &mut cc,
                )?;
            }
        }
    }
    Ok(())
}

/// RC1 / M6a / M6b / N1: F(x | 1 +- 0i) = catanh(x) and E(x | 1 +- 0i) = x at infinite x (M6c conflicts, real x with
/// sign(Im m) != sign(Re x) sign(Im x), keep refusing); F(x | 0) = E(x | 0) = casin(x), e.g. F(inf + i inf | 0) =
/// (pi/4, +inf), F(+inf + 0i | 1 + 0i) = (+0, +pi/2), F(+0 + i inf | 1) = (+0, pi/2).
#[test]
fn rc1_elliptic_f_e_at_infinite_x_m_zero_and_one() -> Res {
    let mut cc = cc()?;
    for x in rc1_infinite_xs() {
        for p in [1usize, 32, 64, 128] {
            for rm in MODES {
                for m_neg in [false, true] {
                    let m1 = c(num(1, 0, false), zero(m_neg));
                    let label = format!("x={x:?} m={m1:?}");
                    let f = x.elliptic_f(&m1, p, rm, &mut cc);
                    let e = x.elliptic_e(&m1, p, rm, &mut cc);
                    let conflict =
                        x.im().is_zero() && m_neg != (x.re().is_negative() != x.im().is_negative());
                    if conflict {
                        if f.re().err() != Some(Error::InvalidArgument)
                            || e.re().err() != Some(Error::InvalidArgument)
                        {
                            return Err(format!("M6c {label} p={p} {rm:?}: want F and E refused, got F={f:?} E={e:?}"));
                        }
                        continue;
                    }
                    let (re, im) = rc1_want_atanh(&x);
                    want_parts(&format!("F({label})"), &f, re, im, p, rm, &mut cc)?;
                    let same = |a: &ExactNum, b: &ExactNum| {
                        a.is_inf() == b.is_inf()
                            && a.is_negative() == b.is_negative()
                            && a.compare(b) == Some(0)
                    };
                    if !same(e.re(), x.re()) || !same(e.im(), x.im()) {
                        return Err(format!("E({label}) p={p} {rm:?}: want x, got {e:?}"));
                    }
                }
                let m0 = c(zero(false), zero(false));
                let (re, im) = rc1_want_asin(&x);
                want_parts(
                    &format!("F({x:?}|0)"),
                    &x.elliptic_f(&m0, p, rm, &mut cc),
                    re,
                    im,
                    p,
                    rm,
                    &mut cc,
                )?;
                want_parts(
                    &format!("E({x:?}|0)"),
                    &x.elliptic_e(&m0, p, rm, &mut cc),
                    re,
                    im,
                    p,
                    rm,
                    &mut cc,
                )?;
            }
        }
    }
    Ok(())
}

/// RC1 boundary: a NaN part beside an infinite one, and `p = 0`, still refuse in atanh and asin (the Annex G branch takes
/// only infinite operands without NaN, at a valid precision).
#[test]
fn rc1_nan_beside_infinity_and_zero_precision_refuse() -> Res {
    let mut cc = cc()?;
    let nan = || ExactNum::nan(Some(Error::InvalidArgument));
    for neg in [false, true] {
        for x in [c(nan(), inf(neg)), c(inf(neg), nan())] {
            for rm in MODES {
                for v in [x.atanh(64, rm, &mut cc), x.asin(64, rm, &mut cc)] {
                    if !v.re().is_nan() || !v.im().is_nan() {
                        return Err(format!(
                            "NaN operand {x:?} {rm:?}: want NaN parts, got {v:?}"
                        ));
                    }
                }
            }
        }
    }
    for x in rc1_infinite_xs() {
        for v in [
            x.atanh(0, RoundingMode::ToEven, &mut cc),
            x.asin(0, RoundingMode::ToEven, &mut cc),
        ] {
            if v.re().err() != Some(Error::InvalidArgument)
                || v.im().err() != Some(Error::InvalidArgument)
            {
                return Err(format!("p = 0 at {x:?}: want InvalidArgument, got {v:?}"));
            }
        }
    }
    Ok(())
}
