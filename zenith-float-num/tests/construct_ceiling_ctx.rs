//! B1/B6 (Jeff 2026-12-12): Context::new and Context::set_precision refuse a precision outside
//! MIN_PRECISION..=MAX_PRECISION with Err(InvalidArgument), so no Context ever holds one and its constants never
//! compute above the ceiling. Red-first: on e0324ef9 both returned no error (this file did not compile there).

use zenith_float_num::ctx::{Context, Contextable};
use zenith_float_num::{Consts, Error, ExactNum, RoundingMode, MAX_PRECISION};

/// Out of range: 0, usize::MAX, the 32-bit limit 2^32 and 2^32 - 1, and the first precision past the ceiling.
const OUT: [usize; 5] = [0, usize::MAX, 1 << 32, (1 << 32) - 1, MAX_PRECISION + 1];
/// In range: MIN_PRECISION, one word, the ceiling itself.
const IN: [usize; 3] = [1, 64, MAX_PRECISION];
const MODES: [RoundingMode; 7] = [
    RoundingMode::ToEven,
    RoundingMode::Up,
    RoundingMode::Down,
    RoundingMode::ToZero,
    RoundingMode::FromZero,
    RoundingMode::ToOdd,
    RoundingMode::None,
];

#[test]
fn context_new_refuses_out_of_range() -> Result<(), Error> {
    for rm in MODES {
        for p in OUT {
            let c = Context::new(p, rm, Consts::new()?, -100, 100);
            assert!(matches!(c, Err(Error::InvalidArgument)), "p={p} {rm:?}");
        }
        for p in IN {
            let c = Context::new(p, rm, Consts::new()?, -100, 100)?;
            assert_eq!(c.precision(), p, "p={p} {rm:?}");
            assert_eq!(c.rounding_mode(), rm, "p={p} {rm:?}");
            assert_eq!((c.emin(), c.emax()), (-100, 100), "p={p} {rm:?}");
        }
    }
    Ok(())
}

#[test]
fn context_set_precision_refuses_out_of_range_and_keeps_the_old_one() -> Result<(), Error> {
    let mut c = Context::new(64, RoundingMode::ToEven, Consts::new()?, -100, 100)?;
    for p in OUT {
        assert_eq!(c.set_precision(p), Err(Error::InvalidArgument), "p={p}");
        assert_eq!(
            c.precision(),
            64,
            "p={p}: a refused set_precision changed the precision"
        );
    }
    for p in [1, MAX_PRECISION, 65, 64] {
        assert_eq!(c.set_precision(p), Ok(()), "p={p}");
        assert_eq!(c.precision(), p, "p={p}");
    }
    Ok(())
}

fn all_consts<C: Contextable>(c: &mut C) -> [ExactNum; 7] {
    [
        c.const_pi(),
        c.const_e(),
        c.const_ln2(),
        c.const_ln10(),
        c.const_sqrt2(),
        c.const_phi(),
        c.const_euler_gamma(),
    ]
}

#[test]
fn context_constants_match_the_checked_doors() -> Result<(), Error> {
    let mut want_cc = Consts::new()?;
    for rm in MODES {
        for p in [1, 64, 65, 128] {
            let mut c = Context::new(p, rm, Consts::new()?, -100, 100)?;
            let inherent = [
                c.const_pi(),
                c.const_e(),
                c.const_ln2(),
                c.const_ln10(),
                c.const_sqrt2(),
                c.const_phi(),
                c.const_euler_gamma(),
            ];
            let via_trait = all_consts(&mut c);
            let want = [
                want_cc.pi(p, rm),
                want_cc.e(p, rm),
                want_cc.ln_2(p, rm),
                want_cc.ln_10(p, rm),
                want_cc.sqrt2(p, rm),
                want_cc.phi(p, rm),
                want_cc.euler_gamma(p, rm),
            ];
            for i in 0..7 {
                assert!(!want[i].is_nan(), "door const #{i} p={p} {rm:?}");
                assert_eq!(inherent[i], want[i], "Context const #{i} p={p} {rm:?}");
                assert_eq!(via_trait[i], want[i], "Contextable const #{i} p={p} {rm:?}");
            }
        }
    }
    Ok(())
}

/// ctx.rs: the trait's default const_sqrt2 / const_phi / const_euler_gamma and the four constants of both tuple
/// Contextable impls, (p, rm, &mut Consts) and (p, rm, &mut Consts, emin, emax), equal the Consts doors.
#[test]
fn tuple_contextables_constants_match_the_checked_doors() -> Result<(), Error> {
    let mut want_cc = Consts::new()?;
    for rm in MODES {
        for p in [1, 64, 65, 128] {
            let want = [
                want_cc.pi(p, rm),
                want_cc.e(p, rm),
                want_cc.ln_2(p, rm),
                want_cc.ln_10(p, rm),
                want_cc.sqrt2(p, rm),
                want_cc.phi(p, rm),
                want_cc.euler_gamma(p, rm),
            ];
            let mut cc3 = Consts::new()?;
            let three = all_consts(&mut (p, rm, &mut cc3));
            let mut cc5 = Consts::new()?;
            let five = all_consts(&mut (p, rm, &mut cc5, -100, 100));
            for i in 0..7 {
                assert!(
                    !want[i].is_nan() && !want[i].is_zero(),
                    "door const #{i} p={p} {rm:?}"
                );
                assert_eq!(three[i], want[i], "3-tuple const #{i} p={p} {rm:?}");
                assert_eq!(five[i], want[i], "5-tuple const #{i} p={p} {rm:?}");
            }
        }
    }
    Ok(())
}
