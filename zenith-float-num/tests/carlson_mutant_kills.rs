//! Mutation kill rows for the public Carlson `R_F`/`R_D`/`R_J`/`R_C` wrappers.
//!
//! Manifest (bound-layer column style: fn_path, mutant_id, mutation, suite).
//! `scripts/check_carlson_mutants.py` applies each mutation, runs this suite
//! plus `carlson_public`, and requires every mutant KILLED. D301+ continues
//! the shared D numbering (dist num D01-D180, bound dist D181-D300).
//!
//! zenith-float-num/src/ops/special.rs:carlson_rf      D301 zeros > 1 -> > 0        carlson_mutant_kills
//! zenith-float-num/src/ops/special.rs:carlson_rf      D302 invert z >= 0 check       carlson_mutant_kills
//! zenith-float-num/src/ops/special.rs:carlson_nonneg  D303 -0 counts negative      carlson_mutant_kills
//! zenith-float-num/src/ops/special.rs:carlson_scaled_arg D304 scale 4^-t -> 2^-t  carlson_mutant_kills
//! zenith-float-num/src/ops/special.rs:carlson_rf_at   D305 rescale 2^-t -> 2^t     carlson_mutant_kills
//! zenith-float-num/src/ops/special.rs:carlson_rd_at   D306 rescale 2^-3t -> 2^-t   carlson_mutant_kills
//! zenith-float-num/src/ops/special.rs:carlson_rj_at   D307 rescale 2^-3t -> 2^-2t  carlson_mutant_kills
//! zenith-float-num/src/ops/special.rs:carlson_rc_at   D308 rescale 2^-t -> 2^t     carlson_mutant_kills
//! zenith-float-num/src/ops/special.rs:carlson_rd      D309 drop z = 0 check        carlson_mutant_kills
//! zenith-float-num/src/ops/special.rs:carlson_rd      D310 x = y = 0 -> either zero    carlson_mutant_kills
//! zenith-float-num/src/ops/special.rs:carlson_rj      D311 drop pv = 0 check       carlson_mutant_kills
//! zenith-float-num/src/ops/special.rs:carlson_rj      D312 zeros > 1 -> > 0        carlson_mutant_kills
//! zenith-float-num/src/ops/special.rs:carlson_rc      D313 drop y = 0 check        carlson_mutant_kills
//! zenith-float-num/src/ops/special.rs:carlson_rc_at   D314 drop sqrt in y<0 factor carlson_mutant_kills
//! zenith-float-num/src/ops/special.rs:carlson_rc_at   D315 a = x-y -> x+y          carlson_mutant_kills
//! zenith-float-num/src/ops/special.rs:carlson_rc_at   D316 b = -y sign not flipped carlson_mutant_kills
//! zenith-float-num/src/ops/special.rs:carlson_rc_at   D317 RC(0,y<0) 0 -> 1        carlson_mutant_kills
//! zenith-float-num/src/ext.rs:carlson_rf              D318 drop ceiling check      carlson_mutant_kills
//! zenith-float-num/src/ext.rs:carlson_rf_word         D319 NaN tag not preserved   carlson_mutant_kills
//! zenith-float-num/src/ops/special.rs:carlson_rj_at   D320 swap z and pv           carlson_mutant_kills
//! zenith-float-num/src/ops/special.rs:carlson_rd_at   D321 swap y and z            carlson_mutant_kills
//! zenith-float-num/src/ops/special.rs:carlson_rf_at   D322 RF kernel -> RD kernel  carlson_mutant_kills
//! zenith-float-num/src/ext.rs:carlson_rf_body         D323 drop inexact history    carlson_mutant_kills
//! zenith-float-num/src/ops/special.rs:carlson_rc_at   D324 swap x and y (y > 0)    carlson_mutant_kills
//! zenith-float-num/src/ops/special.rs:carlson_rj      D325 invert pv > 0 check       carlson_mutant_kills
//! zenith-float-num/src/ops/special.rs:carlson_rd      D326 invert z > 0 check        carlson_mutant_kills
//! zenith-float-num/src/ops/special.rs:carlson_rf      D327 Ziv dest p -> p + 64    carlson_mutant_kills

use zenith_float_num::{Consts, Error, ExactNum, Radix, RoundingMode, MAX_PRECISION};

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
fn carlson_mutant_kill_rows() -> Result<(), Box<dyn std::error::Error>> {
    let mut cc = Consts::new()?;
    let p = 128;
    let rm = RoundingMode::ToEven;
    let zero = parse("0", p, &mut cc);
    let neg_zero = parse("-0", p, &mut cc);
    let one = parse("1", p, &mut cc);
    let two = parse("2", p, &mut cc);
    let three = parse("3", p, &mut cc);
    let four = parse("4", p, &mut cc);
    let neg_one = parse("-1", p, &mut cc);
    let neg_two = parse("-2", p, &mut cc);

    // Values against mpmath at 55 digits, correctly rounded at 128 bits.
    assert!(same_bits(
        &one.carlson_rf(&two, &three, p, rm, &mut cc),
        &parse(
            "0.7269459354689081985395706260198918144378638787227794197",
            p,
            &mut cc
        )
    ));
    assert!(same_bits(
        &one.carlson_rd(&two, &three, p, rm, &mut cc),
        &parse(
            "0.2904602810289906442326533856585404580123648046882525822",
            p,
            &mut cc
        )
    ));
    assert!(same_bits(
        &one.carlson_rj(&two, &three, &four, p, rm, &mut cc),
        &parse(
            "0.2398480997495677621758616710416391846389364022632478053",
            p,
            &mut cc
        )
    ));
    assert!(same_bits(
        &one.carlson_rc(&two, p, rm, &mut cc),
        &parse(
            "0.7853981633974483096156608458198757210492923498437764552",
            p,
            &mut cc
        )
    ));
    assert!(same_bits(
        &one.carlson_rc(&neg_two, p, rm, &mut cc),
        &parse(
            "0.3801729981504731737655471274402029121008138654735882135",
            p,
            &mut cc
        )
    ));
    // -0 is zero: RF(-0, 1, 1) = pi/2.
    assert!(same_bits(
        &neg_zero.carlson_rf(&one, &one, p, rm, &mut cc),
        &parse(
            "1.57079632679489661923132169163975144209858469968755291",
            p,
            &mut cc
        )
    ));
    assert!(zero.carlson_rc(&neg_one, p, rm, &mut cc).is_zero());
    // One zero is valid for RF/RD/RJ (D301/D310/D312).
    assert!(!zero.carlson_rd(&one, &one, p, rm, &mut cc).is_nan());
    assert!(!zero.carlson_rj(&one, &one, &two, p, rm, &mut cc).is_nan());

    // Domain refusals.
    assert!(is_invalid(&zero.carlson_rf(&zero, &one, p, rm, &mut cc)));
    assert!(is_invalid(&one.carlson_rf(&one, &neg_one, p, rm, &mut cc)));
    assert!(is_invalid(&one.carlson_rd(&one, &zero, p, rm, &mut cc)));
    assert!(is_invalid(&zero.carlson_rd(&zero, &one, p, rm, &mut cc)));
    assert!(is_invalid(&one.carlson_rd(&one, &neg_one, p, rm, &mut cc)));
    assert!(is_invalid(
        &one.carlson_rj(&one, &one, &zero, p, rm, &mut cc)
    ));
    assert!(is_invalid(
        &one.carlson_rj(&one, &one, &neg_one, p, rm, &mut cc)
    ));
    assert!(is_invalid(
        &zero.carlson_rj(&zero, &one, &two, p, rm, &mut cc)
    ));
    assert!(is_invalid(&one.carlson_rc(&zero, p, rm, &mut cc)));

    // Homogeneity at a large common scale (rescale mutants).
    let k = 1000_i64;
    let xs = one.ldexp_ref(2 * k, p, rm);
    let ys = two.ldexp_ref(2 * k, p, rm);
    let zs = three.ldexp_ref(2 * k, p, rm);
    let ps = four.ldexp_ref(2 * k, p, rm);
    assert!(same_bits(
        &xs.carlson_rf(&ys, &zs, p, rm, &mut cc),
        &one.carlson_rf(&two, &three, p, rm, &mut cc)
            .ldexp_ref(-k, p, rm)
    ));
    assert!(same_bits(
        &xs.carlson_rd(&ys, &zs, p, rm, &mut cc),
        &one.carlson_rd(&two, &three, p, rm, &mut cc)
            .ldexp_ref(-3 * k, p, rm)
    ));
    assert!(same_bits(
        &xs.carlson_rj(&ys, &zs, &ps, p, rm, &mut cc),
        &one.carlson_rj(&two, &three, &four, p, rm, &mut cc)
            .ldexp_ref(-3 * k, p, rm)
    ));
    assert!(same_bits(
        &xs.carlson_rc(&ys, p, rm, &mut cc),
        &one.carlson_rc(&two, p, rm, &mut cc).ldexp_ref(-k, p, rm)
    ));

    // Ceiling refusal, NaN tag, inexact history, destination precision.
    assert!(one
        .carlson_rf(&one, &one, MAX_PRECISION + 1, rm, &mut cc)
        .is_nan());
    let tagged = ExactNum::nan(Some(Error::DivisionByZero));
    let out = one.carlson_rf(&tagged, &one, p, rm, &mut cc);
    assert!(out.is_nan() && out.err() == Some(Error::DivisionByZero));
    let mut a = parse("1", p, &mut cc);
    a.set_inexact(true);
    assert!(a.carlson_rf(&a, &a, p, rm, &mut cc).inexact_accumulated());
    let at64 = zero.carlson_rf(&one, &one, 64, rm, &mut cc);
    assert_eq!(at64.mantissa_digits().map_or(0, |d| d.len()), 1);
    Ok(())
}
