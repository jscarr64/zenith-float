//! R4 (pending Cassie's per-row check of `R4-cases.md`; red until R4 is implemented): the finite parts of
//! `Pi(n | 1 +- 0i)` along the real axis from the left (rows 5b, 5c), against the mpmath golden
//! (`tests/contract/cruling_golden.tsv`, rows `r4-*`) rounded by MPFR, every mode; the infinite part's sign too.

use crate::mpfr::audit_cruling_common::{self as cm, Res};
use zenith_float_num::Consts;

/// Rows 5b (`n = N +- 0i`, `N > 1`: `(-Inf, +-sqrt(N) pi / (2 (N - 1)))`) and 5c (`n = 1 +- i`:
/// `(Re c(n), +-Inf)`).
#[test]
fn r4_pi_complete_at_m_one_finite_parts_against_mpfr() -> Res<()> {
    let mut cc = Consts::new()?;
    let rows = cm::rows("r4")?;
    assert!(rows.len() >= 20, "golden r4 rows: {}", rows.len());
    for r in &rows {
        for rm in cm::MODES {
            let got = cm::eval(r, rm, &mut cc)?;
            cm::check_row(r, &got, rm)?;
            let other = if r.part == "re" { got.im() } else { got.re() };
            assert!(
                other.is_inf(),
                "{} p={} {rm:?}: the other part must be infinite, got {got:?}",
                r.id,
                r.p
            );
            let n = r.args.first().ok_or("no n")?;
            let want_neg = if r.part == "re" { n.im().is_negative() } else { true };
            assert_eq!(
                other.is_negative(),
                want_neg,
                "{} p={} {rm:?}: sign of the infinite part, got {got:?}",
                r.id,
                r.p
            );
        }
    }
    Ok(())
}

/// RC1: the pi/2 and pi/4 parts of catanh and casin at infinite input against MPFR (`atan2(1, 2^-(w + 2000))` for pi/2,
/// `atan2(1, 1)` for pi/4, signed), at every precision tier including 32-bit, every mode.
#[test]
fn rc1_catanh_casin_pi_parts_against_mpfr() -> Res<()> {
    use crate::mpfr::shifted::{self as sh, Term};
    use rug::Integer;
    use zenith_float_num::{ExactComplex, ExactNum, Sign, INF_NEG, INF_POS};
    let mut cc = Consts::new()?;
    let inf = |n: bool| if n { INF_NEG } else { INF_POS };
    let fin = |v: u64, n: bool| {
        let mut x = ExactNum::from_word(v, 64);
        if n {
            x.set_sign(Sign::Neg);
        }
        x
    };
    for p in [1usize, 2, 32, 33, 53, 64, 65, 128, 1024] {
        let w = u32::try_from(p.div_ceil(64) * 64)?;
        let tiny = Term {
            m: Integer::from(1),
            k: -(i128::from(w) + 2000),
        };
        for rm in cm::MODES {
            for re_neg in [false, true] {
                for im_neg in [false, true] {
                    let one = Term {
                        m: Integer::from(if im_neg { -1 } else { 1 }),
                        k: 0,
                    };
                    let one_re = Term {
                        m: Integer::from(if re_neg { -1 } else { 1 }),
                        k: 0,
                    };
                    let half_pi_im = sh::ref_atan2(&one, &tiny, w, rm)?;
                    let half_pi_re = sh::ref_atan2(&one_re, &tiny, w, rm)?;
                    let quarter_pi_re = sh::ref_atan2(
                        &one_re,
                        &Term {
                            m: Integer::from(1),
                            k: 0,
                        },
                        w,
                        rm,
                    )?;
                    // catanh: Im = sign(Im z) pi/2 for every infinite z.
                    for z in [
                        ExactComplex::new(inf(re_neg), fin(0, im_neg)),
                        ExactComplex::new(fin(3, re_neg), inf(im_neg)),
                        ExactComplex::new(inf(re_neg), inf(im_neg)),
                    ] {
                        let v = z.atanh(p, rm, &mut cc);
                        sh::check(
                            v.im(),
                            &half_pi_im,
                            false,
                            &format!("catanh({z:?}) p={p} {rm:?}"),
                        )?;
                    }
                    // casin: Re = sign(Re z) pi/2 on x = +-inf + iy, sign(Re z) pi/4 on the diagonals.
                    let v = ExactComplex::new(inf(re_neg), fin(3, im_neg)).asin(p, rm, &mut cc);
                    sh::check(
                        v.re(),
                        &half_pi_re,
                        false,
                        &format!("casin(inf+iy) p={p} {rm:?}"),
                    )?;
                    let v = ExactComplex::new(inf(re_neg), inf(im_neg)).asin(p, rm, &mut cc);
                    sh::check(
                        v.re(),
                        &quarter_pi_re,
                        false,
                        &format!("casin(inf+i inf) p={p} {rm:?}"),
                    )?;
                }
            }
        }
    }
    Ok(())
}
