//! `expr!` / `cexpr!` at the library precision ceiling (Jeff's ruling 2026-12-07 23:56 CT). The context precision
//! is the caller's: outside `MIN_PRECISION..=MAX_PRECISION` it is `InvalidArgument`. The expansion runs in the
//! caller's crate and calls the public operations at the working width `p + 64 + budget`, so that width must be at
//! most `MAX_PRECISION`; above it the macro refuses with `PrecisionRetryExhausted` and computes nothing (fewer
//! guard bits would break correct rounding). The effective macro limit is therefore `MAX_PRECISION - 64 - budget`.

use super::*;
use zenith_float_num::{Error, MAX_PRECISION};

fn real_at(p: usize) -> Result<ExactNum, Error> {
    let mut ctx = Context::new(p, RoundingMode::ToEven, Consts::new()?, -1000, 1000)?;
    Ok(expr!(2 + 3, &mut ctx))
}

fn complex_at(p: usize) -> Result<ExactComplex, Error> {
    let mut ctx = Context::new(p, RoundingMode::ToEven, Consts::new()?, -1000, 1000)?;
    Ok(cexpr!(2 + 3, &mut ctx))
}

/// The highest context precision whose working width `p + 64 + budget` is at most `MAX_PRECISION` (the widest the
/// public operations the expansion calls accept): found by walking down from `MAX_PRECISION - 64`, as the budget of
/// `2 + 3` is small.
fn highest_fitting(at: impl Fn(usize) -> Result<Option<Error>, Error>) -> Result<usize, Error> {
    for d in 0..=WORD_BIT_SIZE * 4 {
        let p = MAX_PRECISION - WORD_BIT_SIZE - d;
        if at(p)?.is_none() {
            return Ok(p);
        }
    }
    Err(Error::PrecisionRetryExhausted)
}

#[test]
fn the_highest_fitting_precision_computes_and_one_above_it_is_retry_exhausted() -> Result<(), Error>
{
    let p = highest_fitting(|p| Ok(real_at(p)?.err()))?;
    assert_eq!(
        real_at(p)?.compare(&ExactNum::from(5)),
        Some(0),
        "expr! p={p}"
    );
    for q in [p + 1, MAX_PRECISION - 1, MAX_PRECISION] {
        assert_eq!(
            real_at(q)?.err(),
            Some(Error::PrecisionRetryExhausted),
            "expr! p={q}"
        );
    }
    let pc = highest_fitting(|p| Ok(complex_at(p)?.re().err()))?;
    let c = complex_at(pc)?;
    assert_eq!((c.re().err(), c.im().err()), (None, None), "cexpr! p={pc}");
    for q in [pc + 1, MAX_PRECISION - 1, MAX_PRECISION] {
        let c = complex_at(q)?;
        assert_eq!(
            c.re().err(),
            Some(Error::PrecisionRetryExhausted),
            "cexpr! re p={q}"
        );
        assert_eq!(
            c.im().err(),
            Some(Error::PrecisionRetryExhausted),
            "cexpr! im p={q}"
        );
    }
    Ok(())
}

#[test]
fn a_context_precision_outside_the_range_is_invalid_argument_and_never_overflows(
) -> Result<(), Error> {
    for p in [
        0,
        MAX_PRECISION + 1,
        (1usize << 32) - 1,
        1usize << 32,
        usize::MAX - 1,
        usize::MAX,
    ] {
        // A Context cannot hold the precision (Jeff 2026-12-12): Context::new refuses it.
        assert!(
            matches!(real_at(p), Err(Error::InvalidArgument)),
            "expr! Context p={p}"
        );
        assert!(
            matches!(complex_at(p), Err(Error::InvalidArgument)),
            "cexpr! Context p={p}"
        );
        // A tuple context can: the expansion refuses it.
        let mut cc = Consts::new()?;
        let mut t = (p, RoundingMode::ToEven, &mut cc);
        let r = expr!(2 + 3, &mut t);
        assert_eq!(r.err(), Some(Error::InvalidArgument), "expr! tuple p={p}");
        let mut t = (p, RoundingMode::ToEven, &mut cc);
        let c = cexpr!(2 + 3, &mut t);
        assert_eq!(
            c.re().err(),
            Some(Error::InvalidArgument),
            "cexpr! tuple re p={p}"
        );
        assert_eq!(
            c.im().err(),
            Some(Error::InvalidArgument),
            "cexpr! tuple im p={p}"
        );
    }
    Ok(())
}
