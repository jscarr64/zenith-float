//! `expr!` / `cexpr!` at the library precision ceiling (Jeff's ruling 2026-12-07 23:56 CT). The context precision is the
//! caller's: outside `MIN_PRECISION..=MAX_PRECISION` it is `InvalidArgument`, and `MAX_PRECISION` itself computes. The working
//! precision the macro derives from it (`p` plus a word plus the error budget) is internal guard width, bounded by
//! `MAX_INTERNAL_WORKING_WIDTH`, not by the ceiling.

use super::*;
use zenith_float_num::{Error, MAX_PRECISION};

fn real_at(p: usize) -> Result<ExactNum, Error> {
    let mut ctx = Context::new(p, RoundingMode::ToEven, Consts::new()?, -1000, 1000);
    Ok(expr!(2 + 3, &mut ctx))
}

fn complex_at(p: usize) -> Result<ExactComplex, Error> {
    let mut ctx = Context::new(p, RoundingMode::ToEven, Consts::new()?, -1000, 1000);
    Ok(cexpr!(2 + 3, &mut ctx))
}

#[test]
fn a_context_precision_of_exactly_the_ceiling_computes() -> Result<(), Error> {
    for p in [MAX_PRECISION - WORD_BIT_SIZE, MAX_PRECISION - 1, MAX_PRECISION] {
        let r = real_at(p)?;
        assert_eq!(r.err(), None, "expr! p={p}");
        assert_eq!(r.compare(&ExactNum::from(5)), Some(0), "expr! p={p}");
        let c = complex_at(p)?;
        assert_eq!(c.re().err(), None, "cexpr! re p={p}");
        assert_eq!(c.im().err(), None, "cexpr! im p={p}");
    }
    Ok(())
}

#[test]
fn a_context_precision_outside_the_range_is_invalid_argument_and_never_overflows() -> Result<(), Error> {
    for p in [0, MAX_PRECISION + 1, (1usize << 32) - 1, 1usize << 32, usize::MAX - 1, usize::MAX] {
        assert_eq!(real_at(p)?.err(), Some(Error::InvalidArgument), "expr! p={p}");
        let c = complex_at(p)?;
        assert_eq!(c.re().err(), Some(Error::InvalidArgument), "cexpr! re p={p}");
        assert_eq!(c.im().err(), Some(Error::InvalidArgument), "cexpr! im p={p}");
    }
    Ok(())
}
