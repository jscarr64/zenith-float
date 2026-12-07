//! Audit c-ruling bin (main 6ce6c1ea; Jeff's rulings of 2026-12-06) against MPFR.
//!
//! * R1: `sn`, `sc`, `sd`, `am` at `m = 0` are `sin`, `tan`, `sin`, `u`; at `m = 1` they are `tanh`, `sinh`,
//!   `sinh` (DLMF 22.5.3, 22.5.4). Checked against MPFR for `+-0` and, exhaustively, for every `p`-bit
//!   `u = +-M 2^e` with `p = 1..=5`, `e` in `-6..=2`, in the five modes MPFR has (ToEven, Up, Down, ToZero,
//!   FromZero). `ns`, `cs`, `ds` at `+-0` against MPFR `csc`/`cot` of `+-0` (`m = 0`) and `1/sinh` (`m = 1`).
//! * R2/R2b: the one-sided limits of `tests/contract/cruling_golden.tsv` (mpmath, round-to-odd at `p + 100`
//!   bits, rounded here by MPFR in the zenith range, every mode).
//! * R3: `Re Y_n(+-0 +-0i)` against MPFR `yn(n, +0)` (`(-1)^(n+1) Inf` for `n < 0`, `-Inf` for `n >= 0`).

use crate::mpfr::audit_cruling_common::{self as cm, Res};
use crate::mpfr::shifted::{self as sh, Want};
use rug::float::Round;
use rug::Float;
use std::cmp::Ordering;
use zenith_float_num::{Consts, ExactComplex, ExactNum, RoundingMode, Sign};

const MPFR_MODES: [(RoundingMode, Round); 5] = [
    (RoundingMode::ToEven, Round::Nearest),
    (RoundingMode::Up, Round::Up),
    (RoundingMode::Down, Round::Down),
    (RoundingMode::ToZero, Round::Zero),
    (RoundingMode::FromZero, Round::AwayZero),
];

fn zero(neg: bool) -> ExactNum {
    let mut z = ExactNum::from_word(0, 64);
    if neg {
        z.set_sign(Sign::Neg);
    }
    z
}

fn zf_jacobi(
    f: &str,
    u: &ExactNum,
    m: &ExactNum,
    p: usize,
    rm: RoundingMode,
    cc: &mut Consts,
) -> Res<ExactNum> {
    Ok(match f {
        "sn" => u.jacobi_sn(m, p, rm, cc),
        "sc" => u.jacobi_sc(m, p, rm, cc),
        "sd" => u.jacobi_sd(m, p, rm, cc),
        "am" => u.jacobi_am(m, p, rm, cc),
        "ns" => u.jacobi_ns(m, p, rm, cc),
        "cs" => u.jacobi_cs(m, p, rm, cc),
        "ds" => u.jacobi_ds(m, p, rm, cc),
        _ => return Err(format!("unknown {f}").into()),
    })
}

/// The MPFR value of `f(u | m)` for `m` in {0, 1}, rounded to `p` bits with `rnd`.
fn mpfr_jacobi(f: &str, m1: bool, u: &Float, p: u32, rnd: Round) -> Res<(Float, Ordering)> {
    Ok(match (f, m1) {
        ("sn" | "sd", false) => Float::with_val_round(p, u.sin_ref(), rnd),
        ("sc", false) => Float::with_val_round(p, u.tan_ref(), rnd),
        ("am", false) => Float::with_val_round(p, u, rnd),
        ("sn", true) => Float::with_val_round(p, u.tanh_ref(), rnd),
        ("sc" | "sd", true) => Float::with_val_round(p, u.sinh_ref(), rnd),
        ("ns", false) => Float::with_val_round(p, u.csc_ref(), rnd),
        ("cs", false) => Float::with_val_round(p, u.cot_ref(), rnd),
        ("ds", false) => Float::with_val_round(p, u.csc_ref(), rnd),
        ("ns" | "ds", true) => Float::with_val_round(p, u.csch_ref(), rnd),
        ("cs", true) => Float::with_val_round(p, u.csch_ref(), rnd),
        _ => return Err(format!("no MPFR form for {f} at m={}", u8::from(m1)).into()),
    })
}

fn want_of(v: Float, ord: Ordering) -> Want {
    Want {
        v,
        inexact: ord != Ordering::Equal,
        shift: 0,
    }
}

/// R1.1, R1.4, R1.9 against MPFR at `m = 0` and `m = 1`.
#[test]
fn r1_jacobi_at_m_zero_and_one_against_mpfr() -> Res<()> {
    let mut cc = Consts::new()?;
    let ms = [(false, ExactNum::from_word(0, 64)), (true, ExactNum::from_word(1, 64))];
    // +-0: every function, tiers
    for f in ["sn", "sc", "sd", "am", "ns", "cs", "ds"] {
        for (m1, m) in &ms {
            if f == "am" && *m1 {
                continue;
            }
            for p in [1usize, 2, 53, 64, 65, 128, 1024] {
                for (rm, rnd) in MPFR_MODES {
                    for negative in [false, true] {
                        let mut u = Float::with_val(2, 0);
                        if negative {
                            u = -u;
                        }
                        let (v, ord) = mpfr_jacobi(f, *m1, &u, u32::try_from(p)?, rnd)?;
                        let got = zf_jacobi(f, &zero(negative), m, p, rm, &mut cc)?;
                        sh::check(
                            &got,
                            &want_of(v, ord),
                            false,
                            &format!(
                                "{f}({}0 | {}) p={p} {rm:?}",
                                if negative { "-" } else { "+" },
                                u8::from(*m1)
                            ),
                        )?;
                    }
                }
            }
        }
    }
    // exhaustive small p, nonzero u (sn, sc, sd, am)
    for f in ["sn", "sc", "sd", "am"] {
        for (m1, m) in &ms {
            if f == "am" && *m1 {
                continue;
            }
            for p in 1..=5u32 {
                for mant in (1u64 << (p - 1))..(1u64 << p) {
                    for e in -6i32..=2 {
                        for negative in [false, true] {
                            let k = e - i32::try_from(p)?;
                            let mut uf = Float::with_val(64, mant);
                            uf <<= k;
                            if negative {
                                uf = -uf;
                            }
                            let mut ux = ExactNum::from_word(mant, 64).ldexp(
                                i64::from(k),
                                64,
                                RoundingMode::None,
                            );
                            if negative {
                                ux.set_sign(Sign::Neg);
                            }
                            for (rm, rnd) in MPFR_MODES {
                                let (v, ord) = mpfr_jacobi(f, *m1, &uf, p, rnd)?;
                                let got = zf_jacobi(f, &ux, m, usize::try_from(p)?, rm, &mut cc)?;
                                sh::check(
                                    &got,
                                    &want_of(v, ord),
                                    true,
                                    &format!("{f}({uf} | {}) p={p} {rm:?}", u8::from(*m1)),
                                )?;
                            }
                        }
                    }
                }
            }
        }
    }
    Ok(())
}

/// R2/R2b: the golden one-sided limits, every mode.
#[test]
fn r2_cut_side_values_against_mpfr() -> Res<()> {
    let mut cc = Consts::new()?;
    let rows = cm::rows("r2")?;
    assert!(rows.len() >= 200, "golden r2 rows: {}", rows.len());
    for r in &rows {
        for rm in cm::MODES {
            let got = cm::eval(r, rm, &mut cc)?;
            cm::check_row(r, &got, rm)?;
        }
    }
    Ok(())
}

/// R3.1, R3.2, R3.8: `Re Y_n(+-0 +-0i)` against MPFR `yn(n, +0)`.
#[test]
fn r3_bessel_y_integer_orders_at_zero_against_mpfr() -> Res<()> {
    let mut cc = Consts::new()?;
    for n in -12i32..=12 {
        let mpfr = Float::with_val(64, 0).yn(n);
        let mut nu = ExactNum::from_word(u64::from(n.unsigned_abs()), 64);
        if n < 0 {
            nu.set_sign(Sign::Neg);
        }
        let nu = ExactComplex::new(nu, zero(false));
        for (re_neg, im_neg) in [(false, false), (false, true), (true, false), (true, true)] {
            let z = ExactComplex::new(zero(re_neg), zero(im_neg));
            for p in [1usize, 2, 53, 64, 65, 128, 8192] {
                for rm in cm::MODES {
                    let v = z.bessel_y(&nu, p, rm, &mut cc);
                    let want = Want {
                        v: Float::with_val(2, &mpfr),
                        inexact: false,
                        shift: 0,
                    };
                    sh::check(v.re(), &want, false, &format!("Y_{n}({z:?}) p={p} {rm:?}"))?;
                    assert!(
                        v.im().is_zero() && v.im().is_negative() == im_neg,
                        "Y_{n}({z:?}) im: {v:?}"
                    );
                }
            }
        }
    }
    Ok(())
}
