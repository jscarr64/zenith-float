//! B1/B6 (Jeff 2026-12-12): the constructors that only store a precision refuse one outside
//! MIN_PRECISION..=MAX_PRECISION, and the tuple Contextable constants go through the checked doors, so no
//! path computes a constant above the ceiling. Red-first: on e0324ef9 these stored the precision as given.

use zenith_float_num::ctx::Contextable;
use zenith_float_num::{
    Consts, Error, ExactNum, ExactNumArray, ExactNumPoly, RoundingMode, MAX_PRECISION,
};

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

fn refused(x: &ExactNum) -> bool {
    x.is_nan() && x.err() == Some(Error::InvalidArgument)
}

#[test]
fn exact_num_array_new_refuses_out_of_range() {
    for p in OUT {
        let a = ExactNumArray::new(p);
        assert_eq!(a.precision(), 0, "p={p}");
        assert_eq!(a.shape(), (1, 1), "p={p}");
        assert!(a.as_slice().iter().all(refused), "p={p}");
    }
    for p in IN {
        let a = ExactNumArray::new(p);
        assert_eq!(a.precision(), p, "p={p}");
        assert_eq!(a.shape(), (0, 0), "p={p}");
        assert!(a.is_empty(), "p={p}");
    }
}

#[test]
fn exact_num_poly_zero_refuses_out_of_range() {
    for rm in MODES {
        for p in OUT {
            let z = ExactNumPoly::zero(p, rm);
            assert_eq!(z.precision(), 0, "p={p} {rm:?}");
            assert_eq!(z.coeffs().len(), 1, "p={p} {rm:?}");
            assert!(z.coeffs().iter().all(refused), "p={p} {rm:?}");
        }
        for p in IN {
            let z = ExactNumPoly::zero(p, rm);
            assert_eq!(z.precision(), p, "p={p} {rm:?}");
            assert!(z.coeffs().is_empty(), "p={p} {rm:?}");
            assert_eq!(z.degree(), None, "p={p} {rm:?}");
        }
    }
}

/// Every constant of a Contextable, in a fixed order.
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

/// The same constants from the checked Consts doors.
fn door_consts(cc: &mut Consts, p: usize, rm: RoundingMode) -> [ExactNum; 7] {
    [
        cc.pi(p, rm),
        cc.e(p, rm),
        cc.ln_2(p, rm),
        cc.ln_10(p, rm),
        cc.sqrt2(p, rm),
        cc.phi(p, rm),
        cc.euler_gamma(p, rm),
    ]
}

#[test]
fn tuple_contextable_constants_refuse_out_of_range() -> Result<(), Error> {
    let mut cc = Consts::new()?;
    for rm in MODES {
        for p in OUT {
            let mut t3 = (p, rm, &mut cc);
            for (i, v) in all_consts(&mut t3).iter().enumerate() {
                assert!(refused(v), "3-tuple const #{i} p={p} {rm:?}");
            }
            let mut t5 = (p, rm, &mut cc, -100, 100);
            for (i, v) in all_consts(&mut t5).iter().enumerate() {
                assert!(refused(v), "5-tuple const #{i} p={p} {rm:?}");
            }
        }
    }
    Ok(())
}

#[test]
fn tuple_contextable_constants_compute_in_range() -> Result<(), Error> {
    let mut cc = Consts::new()?;
    let mut want_cc = Consts::new()?;
    for rm in MODES {
        for p in [1, 64, 65, 128] {
            let want = door_consts(&mut want_cc, p, rm);
            let got3 = all_consts(&mut (p, rm, &mut cc));
            let got5 = all_consts(&mut (p, rm, &mut cc, -100, 100));
            for i in 0..7 {
                assert!(!want[i].is_nan(), "door const #{i} p={p} {rm:?}");
                assert_eq!(got3[i], want[i], "3-tuple const #{i} p={p} {rm:?}");
                assert_eq!(got5[i], want[i], "5-tuple const #{i} p={p} {rm:?}");
            }
        }
    }
    // At the ceiling the tuple door computes (pi only: each constant at 2^24 bits is a long computation).
    let pi = (MAX_PRECISION, RoundingMode::ToEven, &mut cc).const_pi();
    assert!(!pi.is_nan());
    assert_eq!(pi.precision(), Some(MAX_PRECISION));
    Ok(())
}
