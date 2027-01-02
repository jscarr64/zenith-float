//! Ball Clebsch-Gordan coefficients and Wigner 3j/6j symbols (survey rows
//! R090/R370/C292/C300, family `clebsch-gordan`): the exact kernels of
//! `zenith-float-num` `wigner.rs` enclosed at `prec`.
//!
//! Semantics. The quantum numbers are exact discrete inputs (doubled
//! `2j`/`2m` as `i64`), never balls: a count-like argument is not a real
//! parameter to enclose over, as with the distribution count parameters.
//! The enclosure is the directed-rounding bracket of the exact kernel:
//! `lo`/`hi` are the correctly rounded exact values toward `-inf`/`+inf`
//! at `prec`, the midpoint is the `ToEven` value, and the radius covers
//! both ends. A selection-rule zero is the exact zero ball. Invalid
//! quantum numbers (a negative `2j`, a `|2m| > 2j`, a parity mismatch)
//! are `Domain` under both policies: discrete inputs do not straddle a
//! validity boundary, so `Strict` and `Clip` agree. Past the exact
//! substrate bound the answer is `Resource`. Radius is honest by
//! construction; the bracket is at most one `prec`-bit ulp wide.

use zenith_float_num::{Error, ExactNum, RoundingMode};

use crate::ball::Ball;
use crate::error::{BoundError, BoundResult};
use crate::mag::Mag;
use crate::policy::DomainPolicy;
use crate::precision::{Precision, MAX_PRECISION, MIN_PRECISION};

/// Every Ball midpoint rounds to nearest, ties to even (CONTRACT 15.1, O19).
const MID_RM: RoundingMode = RoundingMode::ToEven;

fn check_prec(op: &'static str, prec: Precision) -> BoundResult<()> {
    if (MIN_PRECISION..=MAX_PRECISION).contains(&prec) {
        Ok(())
    } else {
        Err(BoundError::InvalidArgument {
            op,
            detail: "prec outside MIN_PRECISION..=MAX_PRECISION",
        })
    }
}

fn domain(op: &'static str, detail: &'static str) -> BoundError {
    BoundError::Domain { op, detail }
}

fn resource(op: &'static str, detail: &'static str) -> BoundError {
    BoundError::Resource { op, detail }
}

/// Enclose one exact symbol value from its directed roundings at `prec`:
/// `lo` toward `-inf`, `mid` to nearest even, `hi` toward `+inf`. The
/// exact kernel's error tag decides `Domain` (invalid quantum numbers)
/// against `Resource` (past the substrate bound).
fn enclose(
    op: &'static str,
    lo: ExactNum,
    mid: ExactNum,
    hi: ExactNum,
    prec: Precision,
) -> BoundResult<Ball> {
    if mid.is_nan() {
        return Err(match mid.err() {
            Some(Error::InvalidArgument) => domain(op, "invalid quantum numbers"),
            _ => resource(op, "past the exact substrate bound"),
        });
    }
    if lo.is_nan() || hi.is_nan() {
        return Err(resource(op, "kernel returned NaN"));
    }
    let above = hi.sub_full_prec(&mid);
    let below = mid.sub_full_prec(&lo);
    let rad = Mag::from_exact_num(&above).max(Mag::from_exact_num(&below));
    Ball::from_mid_rad_w(mid, rad, prec)
}

impl Ball {
    /// Wigner 3j symbol `(j1 j2 j3; m1 m2 m3)` enclosed at `prec`, on
    /// doubled arguments `two_j = [2j1, 2j2, 2j3]` and
    /// `two_m = [2m1, 2m2, 2m3]`, so half-integer angular momenta are
    /// exact. A selection-rule zero is the exact zero ball.
    ///
    /// # Errors
    /// `InvalidArgument` for a bad `prec` (checked first); `Domain` under
    /// both policies for invalid quantum numbers (a negative `2j`, a
    /// `|2m| > 2j`, or a parity mismatch); `Resource` past the exact
    /// substrate bound (a Racah factorial argument over 4096).
    pub fn wigner_3j(
        two_j: [i64; 3],
        two_m: [i64; 3],
        prec: Precision,
        policy: &DomainPolicy,
    ) -> BoundResult<Ball> {
        let op = "Ball::wigner_3j";
        check_prec(op, prec)?;
        let _ = policy;
        enclose(
            op,
            ExactNum::wigner_3j(two_j, two_m, prec, RoundingMode::Down),
            ExactNum::wigner_3j(two_j, two_m, prec, MID_RM),
            ExactNum::wigner_3j(two_j, two_m, prec, RoundingMode::Up),
            prec,
        )
    }

    /// Clebsch-Gordan coefficient `<j1 m1 j2 m2 | j m>` enclosed at
    /// `prec`, on doubled arguments `two_j = [2j1, 2j2, 2j]` and
    /// `two_m = [2m1, 2m2, 2m]`, so half-integer angular momenta are
    /// exact. A selection-rule zero is the exact zero ball. The
    /// Condon-Shortley phase convention, as the exact kernel.
    ///
    /// # Errors
    /// `InvalidArgument` for a bad `prec` (checked first); `Domain` under
    /// both policies for invalid quantum numbers (a negative `2j`, a
    /// `|2m| > 2j`, or a parity mismatch); `Resource` past the exact
    /// substrate bound (a Racah factorial argument over 4096).
    pub fn clebsch_gordan(
        two_j: [i64; 3],
        two_m: [i64; 3],
        prec: Precision,
        policy: &DomainPolicy,
    ) -> BoundResult<Ball> {
        let op = "Ball::clebsch_gordan";
        check_prec(op, prec)?;
        let _ = policy;
        enclose(
            op,
            ExactNum::clebsch_gordan(two_j, two_m, prec, RoundingMode::Down),
            ExactNum::clebsch_gordan(two_j, two_m, prec, MID_RM),
            ExactNum::clebsch_gordan(two_j, two_m, prec, RoundingMode::Up),
            prec,
        )
    }

    /// Wigner 6j symbol `{a b c; d e f}` enclosed at `prec`, on doubled
    /// arguments `two = [2a, 2b, 2c, 2d, 2e, 2f]`, so half-integer
    /// angular momenta are exact. A selection-rule zero is the exact
    /// zero ball.
    ///
    /// # Errors
    /// `InvalidArgument` for a bad `prec` (checked first); `Domain` under
    /// both policies for a negative argument; `Resource` past the exact
    /// substrate bound (a Racah factorial argument over 4096).
    pub fn wigner_6j(two: [i64; 6], prec: Precision, policy: &DomainPolicy) -> BoundResult<Ball> {
        let op = "Ball::wigner_6j";
        check_prec(op, prec)?;
        let _ = policy;
        enclose(
            op,
            ExactNum::wigner_6j(two, prec, RoundingMode::Down),
            ExactNum::wigner_6j(two, prec, MID_RM),
            ExactNum::wigner_6j(two, prec, RoundingMode::Up),
            prec,
        )
    }
}
