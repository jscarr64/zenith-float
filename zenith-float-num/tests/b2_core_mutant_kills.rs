//! B2 (Cassie zf63 mut-core): macro_util.rs check_exponent_range, < -> <= at the lower edge.
//! An exponent equal to emin is inside the range, so the value comes back unchanged; one below
//! emin flushes to zero. Both signs, at the first and last exponents of a few ranges.

use zenith_float_num::macro_util::check_exponent_range;
use zenith_float_num::{ExactNum, RoundingMode};

fn at_exp(e: i64, neg: bool) -> ExactNum {
    // 1 has exponent 1; ldexp by e - 1 gives exponent e.
    let x = ExactNum::from_u8(3, 64).ldexp(e - 2, 64, RoundingMode::None);
    if neg {
        -x
    } else {
        x
    }
}

#[test]
fn exponent_at_emin_is_kept_and_below_flushes() {
    for (emin, emax) in [(-10, 10), (-1, 0), (0, 5), (-1000, 1000)] {
        for neg in [false, true] {
            let kept = check_exponent_range(at_exp(emin, neg), emin, emax);
            assert_eq!(
                kept.exponent(),
                Some(emin),
                "emin={emin} neg={neg}: {kept:?}"
            );
            assert!(
                kept.compare(&at_exp(emin, neg)) == Some(0),
                "emin={emin} neg={neg}"
            );
            let top = check_exponent_range(at_exp(emax, neg), emin, emax);
            assert_eq!(top.exponent(), Some(emax), "emax={emax} neg={neg}: {top:?}");
            let low = check_exponent_range(at_exp(emin - 1, neg), emin, emax);
            assert!(low.is_zero(), "emin-1={} neg={neg}: {low:?}", emin - 1);
            let high = check_exponent_range(at_exp(emax + 1, neg), emin, emax);
            assert!(
                high.is_inf() && high.is_negative() == neg,
                "emax+1 neg={neg}: {high:?}"
            );
        }
    }
}
