//! Public Carlson `R_F`/`R_D`/`R_J`/`R_C` on `ExactNum`: domain, signed
//! zero, non-finite arguments, identities, homogeneity scaling, and the
//! inexact-flag contract. Values are pinned limb-exactly against mpmath
//! `elliprf`/`elliprd`/`elliprj`/`elliprc` in `specials_oracle` (875 rows);
//! these hand rows cover what a golden row cannot state.

use zenith_float_num::{Consts, Error, ExactNum, Radix, RoundingMode, INF_POS};

fn parse(text: &str, p: usize, cc: &mut Consts) -> ExactNum {
    ExactNum::parse(text, Radix::Dec, p, RoundingMode::ToEven, cc)
}

fn same_bits(a: &ExactNum, b: &ExactNum) -> bool {
    a.sign() == b.sign()
        && a.exponent() == b.exponent()
        && a.mantissa_digits() == b.mantissa_digits()
}

fn is_invalid(n: &ExactNum) -> bool {
    n.is_nan() && n.err() == Some(Error::InvalidArgument)
}

#[test]
fn carlson_domain_and_nonfinite() -> Result<(), Box<dyn std::error::Error>> {
    let mut cc = Consts::new()?;
    let p = 64;
    let rm = RoundingMode::ToEven;
    let zero = parse("0", p, &mut cc);
    let neg_zero = parse("-0", p, &mut cc);
    let one = parse("1", p, &mut cc);
    let two = parse("2", p, &mut cc);
    let neg_one = parse("-1", p, &mut cc);

    // -0 is zero in every nonnegative slot.
    assert!(same_bits(
        &neg_zero.carlson_rf(&one, &one, p, rm, &mut cc),
        &zero.carlson_rf(&one, &one, p, rm, &mut cc)
    ));
    assert!(!neg_zero.carlson_rd(&one, &one, p, rm, &mut cc).is_nan());
    assert!(!neg_zero
        .carlson_rj(&one, &one, &two, p, rm, &mut cc)
        .is_nan());
    assert!(!neg_zero.carlson_rc(&one, p, rm, &mut cc).is_nan());

    // Domain refusals are typed InvalidArgument, never a value.
    assert!(is_invalid(&zero.carlson_rf(&zero, &one, p, rm, &mut cc)));
    assert!(is_invalid(&neg_one.carlson_rf(&one, &one, p, rm, &mut cc)));
    assert!(is_invalid(&zero.carlson_rd(&zero, &one, p, rm, &mut cc)));
    assert!(is_invalid(&one.carlson_rd(&one, &zero, p, rm, &mut cc)));
    assert!(is_invalid(&one.carlson_rd(&one, &neg_one, p, rm, &mut cc)));
    assert!(is_invalid(
        &zero.carlson_rj(&zero, &one, &two, p, rm, &mut cc)
    ));
    assert!(is_invalid(
        &one.carlson_rj(&one, &one, &zero, p, rm, &mut cc)
    ));
    assert!(is_invalid(&one.carlson_rc(&zero, p, rm, &mut cc)));
    assert!(is_invalid(&one.carlson_rc(&neg_zero, p, rm, &mut cc)));
    assert!(is_invalid(&neg_one.carlson_rc(&one, p, rm, &mut cc)));

    // Infinities are InvalidArgument in every slot.
    assert!(is_invalid(&INF_POS.carlson_rf(&one, &one, p, rm, &mut cc)));
    assert!(is_invalid(&one.carlson_rf(&INF_POS, &one, p, rm, &mut cc)));
    assert!(is_invalid(&one.carlson_rd(&one, &INF_POS, p, rm, &mut cc)));
    assert!(is_invalid(
        &one.carlson_rj(&one, &one, &INF_POS, p, rm, &mut cc)
    ));
    assert!(is_invalid(&one.carlson_rc(&INF_POS, p, rm, &mut cc)));

    // A NaN argument keeps its error tag.
    let tagged = ExactNum::nan(Some(Error::DivisionByZero));
    let out = one.carlson_rf(&tagged, &one, p, rm, &mut cc);
    assert!(out.is_nan() && out.err() == Some(Error::DivisionByZero));
    let out = one.carlson_rc(&tagged, p, rm, &mut cc);
    assert!(out.is_nan() && out.err() == Some(Error::DivisionByZero));
    Ok(())
}

#[test]
fn carlson_identities_and_scaling() -> Result<(), Box<dyn std::error::Error>> {
    let mut cc = Consts::new()?;
    let rm = RoundingMode::ToEven;
    for p in [53_usize, 64, 128, 256] {
        let one = parse("1", p, &mut cc);
        let two = parse("2", p, &mut cc);
        let three = parse("3", p, &mut cc);
        // RC(x, y) = RF(x, y, y) and RJ(x, y, z, z) = RD(x, y, z), limb-exact:
        // both sides are the correctly rounded value of the same integral.
        assert!(same_bits(
            &one.carlson_rc(&two, p, rm, &mut cc),
            &one.carlson_rf(&two, &two, p, rm, &mut cc)
        ));
        assert!(same_bits(
            &one.carlson_rj(&two, &three, &three, p, rm, &mut cc),
            &one.carlson_rd(&two, &three, p, rm, &mut cc)
        ));
        // RF(a, a, a) = 1/sqrt(a), RD/RJ(a, a, a[, a]) = a^(-3/2).
        // sqrt(1/2) is the correctly rounded 1/sqrt(2); 1/sqrt(2) computed
        // as a quotient would double-round.
        let inv_sqrt = parse("0.5", p, &mut cc).sqrt(p, rm);
        assert!(same_bits(
            &two.carlson_rf(&two, &two, p, rm, &mut cc),
            &inv_sqrt
        ));
        assert!(same_bits(&two.carlson_rc(&two, p, rm, &mut cc), &inv_sqrt));
        let inv_pow = inv_sqrt.div(&two, p, rm);
        assert!(same_bits(
            &two.carlson_rd(&two, &two, p, rm, &mut cc),
            &inv_pow
        ));
        assert!(same_bits(
            &two.carlson_rj(&two, &two, &two, p, rm, &mut cc),
            &inv_pow
        ));
    }

    // Homogeneity: scaling every argument by 4^k scales RF/RC by 2^-k and
    // RD/RJ by 2^-3k, exactly, at extreme common scales.
    let p = 128;
    let x = parse("1", p, &mut cc);
    let y = parse("2", p, &mut cc);
    let z = parse("3", p, &mut cc);
    let pv = parse("4", p, &mut cc);
    let rf = x.carlson_rf(&y, &z, p, rm, &mut cc);
    let rd = x.carlson_rd(&y, &z, p, rm, &mut cc);
    let rj = x.carlson_rj(&y, &z, &pv, p, rm, &mut cc);
    let rc = x.carlson_rc(&y, p, rm, &mut cc);
    for k in [100_i64, -100, 100_000, -100_000] {
        let xs = x.ldexp_ref(2 * k, p, rm);
        let ys = y.ldexp_ref(2 * k, p, rm);
        let zs = z.ldexp_ref(2 * k, p, rm);
        let ps = pv.ldexp_ref(2 * k, p, rm);
        assert!(
            same_bits(
                &xs.carlson_rf(&ys, &zs, p, rm, &mut cc),
                &rf.ldexp_ref(-k, p, rm)
            ),
            "RF scaling k={k}"
        );
        assert!(
            same_bits(
                &xs.carlson_rd(&ys, &zs, p, rm, &mut cc),
                &rd.ldexp_ref(-3 * k, p, rm)
            ),
            "RD scaling k={k}"
        );
        assert!(
            same_bits(
                &xs.carlson_rj(&ys, &zs, &ps, p, rm, &mut cc),
                &rj.ldexp_ref(-3 * k, p, rm)
            ),
            "RJ scaling k={k}"
        );
        assert!(
            same_bits(
                &xs.carlson_rc(&ys, p, rm, &mut cc),
                &rc.ldexp_ref(-k, p, rm)
            ),
            "RC scaling k={k}"
        );
    }
    Ok(())
}

#[test]
fn carlson_rc_negative_y_and_flags() -> Result<(), Box<dyn std::error::Error>> {
    let mut cc = Consts::new()?;
    let p = 128;
    let rm = RoundingMode::ToEven;
    let zero = parse("0", p, &mut cc);
    let one = parse("1", p, &mut cc);
    let neg_one = parse("-1", p, &mut cc);
    let neg_two = parse("-2", p, &mut cc);
    // Principal value at x = 0, y < 0 is 0 (mpmath gives the complex value;
    // the bound layer defines the same real branch).
    assert!(zero.carlson_rc(&neg_one, p, rm, &mut cc).is_zero());
    // RC(1, -2) against the mpmath value, correctly rounded at 128 bits.
    let got = one.carlson_rc(&neg_two, p, rm, &mut cc);
    let want = parse(
        "0.38017299815047317376554712744020291210081386547359",
        p,
        &mut cc,
    );
    assert!(same_bits(&got, &want), "RC(1,-2) = {got:?}");

    // Exact operation on inexact-history inputs: accumulated flag set,
    // per-operation flag clear (RF(1,1,1) = 1 exactly).
    let mut a = parse("1", p, &mut cc);
    a.set_inexact(true);
    let out = a.carlson_rf(&a, &a, p, rm, &mut cc);
    assert!(same_bits(&out, &one));
    assert!(out.inexact_accumulated());
    assert!(!out.inexact());
    Ok(())
}
