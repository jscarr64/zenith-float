//! MP12 `dim`: MPFR `mpfr_dim` — `x - y` rounded if `x > y`, else `+0`.
//!
//! Edge-case list A to Z (every row below gets a test; "no answer" = Err, never a bare NaN):
//! A. Normal values: dim(5,3)=2; dim(3,5)=+0; dim(3,3)=+0; dim(3,-3)=6; dim(-3,-5)=2.
//! B. Boundaries: dim(5,5)=+0; dim(-5,-5)=+0; dim(0,0)=+0.
//! C. Signed zeros: dim(+0,-0)=+0; dim(-0,+0)=+0; dim(-0,-0)=+0 (result is always +0 when x<=y).
//! D. Infinities: dim(+Inf,+Inf)=+0; dim(+Inf,1)=+Inf; dim(1,-Inf)=+Inf; dim(-Inf,1)=+0;
//!    dim(1,+Inf)=+0; dim(-Inf,-Inf)=+0; dim(+Inf,-Inf)=+Inf; dim(-Inf,+Inf)=+0.
//! E. NaN with error: NaN input -> Err; a NaN carrying an error propagates that error, a bare
//!    NaN gives Err(InvalidArgument). Never Ok(NaN).
//! F. Negatives: dim(-3,3)=+0; dim(-5,-3)=+0; dim(3,-3)=6; dim(-3,-5)=2.
//! G. Huge values: dim(max_value(128),-max_value(128)) at ToEven -> Err(ExponentOverflow(Pos))
//!    (the exact difference 2 max is far past the midpoint max + ulp/2, see V); at ToZero the same
//!    pair -> Ok(max_value(128)) (overflow follows the rounding mode, tests/overflow_modes.rs).
//! H. Tiny values: dim(2^-1000,2^-1001)=2^-1001; dim(min_positive(128),-min_positive(128))
//!    = 2*min_positive(128); dim(pow2(1000),pow2(999))=pow2(999), all at p=128.
//! I. Out-of-domain: none beyond NaN (dim is total on finite/Inf inputs); p=0 and
//!    p>MAX_PRECISION -> Err(InvalidArgument).
//! J. Every RoundingMode: dim(5,3)=2 and dim(3,5)=+0 in all 7 modes; dim(1,2^-200) at p=64
//!    -> 1 in ToEven/ToOdd/Up/FromZero, and 1-2^-64 in Down/ToZero (the exact value 1-2^-200
//!    lies in [0.5,1), whose spacing at p=64 is 2^-64); RoundingMode::None follows `sub`
//!    with None and gives 1-2^-64 here (the storage-width grid value below 1).
//! K. Precisions: exact cases at p = 1, 53, 63, 64, 65, 113, 128, 200.
//! L. Inexact flag: dim(5,3) exact -> inexact false; dim(1,2^-200) at p=64 ToEven -> inexact true.
//! N. (Spence, PR #21 land) Precision boundaries: p = MIN_PRECISION (1) and the word edges 63/64/65,
//!    127/128/129; the former 32-bit limit 2^32-1, 2^32, 2^32+1 (results stored at the word-rounded
//!    precision); p = MAX_PRECISION and 2^40, which cannot be allocated: every branch that builds a
//!    p-bit result refuses with Err(MemoryAllocation), the +0 branch included (never Ok(NaN), P2);
//!    p = MAX_PRECISION + 1 and usize::MAX -> Err(InvalidArgument). The precision check comes before
//!    the NaN checks: dim(NaN(DivisionByZero), 1) at p = 0 -> Err(InvalidArgument).
//! O. NaN in y: a carried error propagates (DivisionByZero), a bare NaN is InvalidArgument; with
//!    NaN in both, x's error wins.
//! P. Equal operands in every mode, Down included (where x - x is -0): always +0, for finite,
//!    zero of either sign and infinite operands; x < y in every mode is +0 as well.
//! Q. Overflow in every mode: the positive overflow dim(max, -max) is Err(ExponentOverflow(Pos))
//!    under ToEven, ToOdd, Up and FromZero, and the largest finite value under ToZero and Down; None
//!    is the queued NONE-GAP F-B row (ZF-M27, Jeff ruled +-MAX): its value is not pinned, only the
//!    invariant that holds before and after ZF-M27, Err(ExponentOverflow(Pos)) or Ok(max), never
//!    Ok(Inf) or Ok(NaN) (Cassie B1);
//!    an infinite operand gives Ok(+Inf) in every mode.
//! R. Extremes: dim(max, max) = +0, dim(max, 0) = max, dim(0, -max) = max, dim(min_positive, 0) =
//!    min_positive, dim(0, min_positive) = +0, dim(-min_positive, -max) = max - min_positive rounded.
//! S. Per-operation inexact flag: operands carrying an accumulated inexact flag give an exact result
//!    (inexact() false) for dim(5,3) and for the +0 branch.
//! U. (Cassie B2) The +0 is a p-bit value: its storage is p rounded up to the word, like the difference's,
//!    at every word edge and at the former 32-bit limit.
//! V. (Cassie B3) The overflow boundary: x = max_value(p), y = -(ulp(max)/2) so x - y is the exact midpoint
//!    max + ulp/2 between max (odd significand) and the overflow, and y 2^-64 ulp/2 above and below it, at
//!    p = 64, 128, 192. Overflow happens only when the rounded result exceeds max: below the midpoint only
//!    Up/FromZero overflow; at it ToEven overflows (ties to the even 2^e) but ToOdd gives max (ties to
//!    the odd max); above it every mode overflows but Down/ToZero (max); None keeps the B1 invariant.
//! T. MPFR mpfr_dim oracle (tests/mpfr/mp12_dim_mpfr.rs, --features mpfr-tests): exhaustive at
//!    small precisions, random pairs at every precision tier, overflow, subnormals.
//! M. Golds: exact integers and powers of two (identities), overflow rows from the rounding-mode
//!    convention in tests/overflow_modes.rs; the 1-2^-200 row is checked against the value
//!    1-2^-64 built independently at p=128 and rounded to p=64 (exact at 64 bits), not against
//!    a decimal float from memory. mpmath spot check (mp.prec = 4*64+64 = 320):
//!    mpmath: 1 - mpf(2)**-200 rounded to 64 bits ToEven -> 1; Down -> 1 - 2**-64.

use zenith_float_num::{
    Consts, Error, ExactNum, Radix, RoundingMode, Sign, EXPONENT_MAX, MAX_PRECISION, MIN_PRECISION,
};

const MODES: [RoundingMode; 7] = [
    RoundingMode::ToEven,
    RoundingMode::ToOdd,
    RoundingMode::Up,
    RoundingMode::Down,
    RoundingMode::ToZero,
    RoundingMode::FromZero,
    RoundingMode::None,
];

fn parse(s: &str, p: usize, cc: &mut Consts) -> ExactNum {
    ExactNum::parse(s, Radix::Dec, p, RoundingMode::ToEven, cc)
}

fn assert_eq_num(got: &ExactNum, want: &ExactNum, what: &str) {
    assert_eq!(
        got.compare(want),
        Some(0),
        "{what}: got {got:?}, want {want:?}"
    );
}

fn assert_pos_zero(got: &ExactNum, what: &str) {
    assert!(got.is_zero(), "{what}: got {got:?}, want +0");
    assert!(!got.is_negative(), "{what}: got {got:?}, want +0 not -0");
}

fn want_err(got: Result<ExactNum, Error>, want: Error, what: &str) {
    assert!(got.is_err(), "{what}: want Err({want:?}), got Ok");
    if let Err(e) = got {
        assert_eq!(e, want, "{what}: wrong error");
    }
}

#[test]
fn dim_normal_and_negative() -> Result<(), Error> {
    let mut cc = Consts::new()?;
    let p = 128;
    assert_eq_num(
        &parse("5", p, &mut cc).dim(&parse("3", p, &mut cc), p, RoundingMode::ToEven)?,
        &parse("2", p, &mut cc),
        "dim(5,3)",
    );
    assert_pos_zero(
        &parse("3", p, &mut cc).dim(&parse("5", p, &mut cc), p, RoundingMode::ToEven)?,
        "dim(3,5)",
    );
    assert_pos_zero(
        &parse("3", p, &mut cc).dim(&parse("3", p, &mut cc), p, RoundingMode::ToEven)?,
        "dim(3,3)",
    );
    assert_eq_num(
        &parse("3", p, &mut cc).dim(&parse("-3", p, &mut cc), p, RoundingMode::ToEven)?,
        &parse("6", p, &mut cc),
        "dim(3,-3)",
    );
    assert_eq_num(
        &parse("-3", p, &mut cc).dim(&parse("-5", p, &mut cc), p, RoundingMode::ToEven)?,
        &parse("2", p, &mut cc),
        "dim(-3,-5)",
    );
    assert_pos_zero(
        &parse("-5", p, &mut cc).dim(&parse("-3", p, &mut cc), p, RoundingMode::ToEven)?,
        "dim(-5,-3)",
    );
    assert_pos_zero(
        &parse("-3", p, &mut cc).dim(&parse("3", p, &mut cc), p, RoundingMode::ToEven)?,
        "dim(-3,3)",
    );
    Ok(())
}

#[test]
fn dim_signed_zeros() -> Result<(), Error> {
    let p = 128;
    let pos_zero = ExactNum::new(p);
    let mut neg_zero = ExactNum::new(p);
    neg_zero.set_sign(Sign::Neg);
    assert_pos_zero(
        &pos_zero.dim(&neg_zero, p, RoundingMode::ToEven)?,
        "dim(+0,-0)",
    );
    assert_pos_zero(
        &neg_zero.dim(&pos_zero, p, RoundingMode::ToEven)?,
        "dim(-0,+0)",
    );
    assert_pos_zero(
        &neg_zero.dim(&neg_zero, p, RoundingMode::ToEven)?,
        "dim(-0,-0)",
    );
    assert_pos_zero(
        &pos_zero.dim(&pos_zero, p, RoundingMode::ToEven)?,
        "dim(+0,+0)",
    );
    Ok(())
}

#[test]
fn dim_infinities() -> Result<(), Error> {
    let p = 128;
    let one = ExactNum::from_i8(1, p);
    let pos_inf = ExactNum::from_i8(1, p).div(&ExactNum::new(p), p, RoundingMode::ToEven);
    assert!(pos_inf.is_inf_pos(), "setup: 1/+0 must be +Inf");
    let neg_inf = ExactNum::from_i8(-1, p).div(&ExactNum::new(p), p, RoundingMode::ToEven);
    assert!(neg_inf.is_inf_neg(), "setup: -1/+0 must be -Inf");
    assert_pos_zero(
        &pos_inf.dim(&pos_inf, p, RoundingMode::ToEven)?,
        "dim(+Inf,+Inf)",
    );
    assert!(
        pos_inf.dim(&one, p, RoundingMode::ToEven)?.is_inf_pos(),
        "dim(+Inf,1) must be +Inf"
    );
    assert!(
        one.dim(&neg_inf, p, RoundingMode::ToEven)?.is_inf_pos(),
        "dim(1,-Inf) must be +Inf"
    );
    assert_pos_zero(&neg_inf.dim(&one, p, RoundingMode::ToEven)?, "dim(-Inf,1)");
    assert_pos_zero(&one.dim(&pos_inf, p, RoundingMode::ToEven)?, "dim(1,+Inf)");
    assert_pos_zero(
        &neg_inf.dim(&neg_inf, p, RoundingMode::ToEven)?,
        "dim(-Inf,-Inf)",
    );
    assert!(
        pos_inf.dim(&neg_inf, p, RoundingMode::ToEven)?.is_inf_pos(),
        "dim(+Inf,-Inf) must be +Inf"
    );
    assert_pos_zero(
        &neg_inf.dim(&pos_inf, p, RoundingMode::ToEven)?,
        "dim(-Inf,+Inf)",
    );
    Ok(())
}

#[test]
fn dim_nan_is_error() -> Result<(), Error> {
    let mut cc = Consts::new()?;
    let p = 128;
    let one = parse("1", p, &mut cc);
    want_err(
        ExactNum::nan(Some(Error::InvalidArgument)).dim(&one, p, RoundingMode::ToEven),
        Error::InvalidArgument,
        "dim(NaN,1)",
    );
    want_err(
        one.dim(
            &ExactNum::nan(Some(Error::InvalidArgument)),
            p,
            RoundingMode::ToEven,
        ),
        Error::InvalidArgument,
        "dim(1,NaN)",
    );
    // A NaN carrying a different error propagates that error, per the pack (Err or propagate).
    want_err(
        ExactNum::nan(Some(Error::DivisionByZero)).dim(&one, p, RoundingMode::ToEven),
        Error::DivisionByZero,
        "dim(NaN(DivisionByZero),1) propagates",
    );
    // A bare NaN (no carried error) is still refused, never Ok(NaN).
    want_err(
        ExactNum::nan(None).dim(&one, p, RoundingMode::ToEven),
        Error::InvalidArgument,
        "dim(bare NaN,1)",
    );
    Ok(())
}

#[test]
fn dim_huge_overflow_follows_rounding_mode() -> Result<(), Error> {
    let p = 128;
    let max = ExactNum::max_value(p);
    let mut neg_max = ExactNum::max_value(p);
    neg_max.set_sign(Sign::Neg);
    want_err(
        max.dim(&neg_max, p, RoundingMode::ToEven),
        Error::ExponentOverflow(Sign::Pos),
        "dim(max,-max) ToEven",
    );
    assert_eq_num(
        &max.dim(&neg_max, p, RoundingMode::ToZero)?,
        &ExactNum::max_value(p),
        "dim(max,-max) ToZero",
    );
    // EXPONENT_MAX is a real bound of the type, not a value dim can produce from finite
    // operands at p=128 without overflow; record it so the row is not silently dropped.
    assert_eq!(EXPONENT_MAX, (1i64 << 62) - 1, "EXPONENT_MAX sanity");
    Ok(())
}

#[test]
fn dim_tiny_values() -> Result<(), Error> {
    let p = 128;
    let tiny = ExactNum::pow2(-1000, p)?;
    let tinier = ExactNum::pow2(-1001, p)?;
    assert_eq_num(
        &tiny.dim(&tinier, p, RoundingMode::ToEven)?,
        &tinier,
        "dim(2^-1000,2^-1001)",
    );
    let min_pos = ExactNum::min_positive(p);
    let mut neg_min_pos = ExactNum::min_positive(p);
    neg_min_pos.set_sign(Sign::Neg);
    // 2*min_positive: built at p=128 via ldexp of min_positive by 1, exact.
    let want = ExactNum::min_positive(p).ldexp(1, p, RoundingMode::ToEven);
    assert_eq_num(
        &min_pos.dim(&neg_min_pos, p, RoundingMode::ToEven)?,
        &want,
        "dim(min_positive,-min_positive)",
    );
    let big = ExactNum::pow2(1000, p)?;
    let half_big = ExactNum::pow2(999, p)?;
    assert_eq_num(
        &big.dim(&half_big, p, RoundingMode::ToEven)?,
        &half_big,
        "dim(2^1000,2^999)",
    );
    Ok(())
}

#[test]
fn dim_rounding_and_precisions() -> Result<(), Error> {
    let mut cc = Consts::new()?;
    // Operands are built at p=128 (5 and 3 are not representable at p=1, so parsing
    // them at p=1 would pre-round the inputs and test the parser, not dim); dim itself
    // is run at each p, and the exact difference 2 is representable at every p.
    for p in [1usize, 53, 63, 64, 65, 113, 128, 200] {
        assert_eq_num(
            &parse("5", 128, &mut cc).dim(&parse("3", 128, &mut cc), p, RoundingMode::ToEven)?,
            &parse("2", 128, &mut cc),
            "dim(5,3) exact at every precision",
        );
    }
    // 1 - 2^-200 at p=64.
    let p = 64;
    let one = parse("1", p, &mut cc);
    let tiny = ExactNum::pow2(-200, p)?;
    // 1-2^-64 built independently: 1 minus 2^-64 at p=128, then to p=64 (exact, 64 ones).
    let mut cc2 = Consts::new()?;
    let one_128 = parse("1", 128, &mut cc2);
    let tiny64_128 = ExactNum::pow2(-64, 128)?;
    let mut below_one = one_128.sub(&tiny64_128, 128, RoundingMode::ToEven);
    below_one.set_precision(64, RoundingMode::ToEven)?;
    assert!(!below_one.inexact(), "1-2^-64 must be exact at p=64");
    // MODE-SUBSET mode-specific: only these modes round 1-2^-200 up to 1 (Down/ToZero below)
    for rm in [
        RoundingMode::ToEven,
        RoundingMode::ToOdd,
        RoundingMode::Up,
        RoundingMode::FromZero,
    ] {
        assert_eq_num(&one.dim(&tiny, p, rm)?, &one, "dim(1,2^-200) rounds to 1");
    }
    // MODE-SUBSET mode-specific: only these modes round 1-2^-200 down to 1-2^-64
    for rm in [RoundingMode::Down, RoundingMode::ToZero] {
        assert_eq_num(
            &one.dim(&tiny, p, rm)?,
            &below_one,
            "dim(1,2^-200) rounds down to 1-2^-64",
        );
    }
    // RoundingMode::None: dim follows sub with None, giving the grid value below 1.
    let none_result = one.dim(&tiny, p, RoundingMode::None)?;
    assert_eq_num(
        &none_result,
        &below_one,
        "dim(1,2^-200) None equals 1-2^-64",
    );
    Ok(())
}

#[test]
fn dim_invalid_precision_and_inexact_flag() -> Result<(), Error> {
    let mut cc = Consts::new()?;
    let one = parse("1", 128, &mut cc);
    let two = parse("2", 128, &mut cc);
    want_err(
        two.dim(&one, 0, RoundingMode::ToEven),
        Error::InvalidArgument,
        "dim p=0",
    );
    want_err(
        two.dim(&one, MAX_PRECISION + 1, RoundingMode::ToEven),
        Error::InvalidArgument,
        "dim p>MAX_PRECISION",
    );
    let exact =
        parse("5", 128, &mut cc).dim(&parse("3", 128, &mut cc), 128, RoundingMode::ToEven)?;
    assert!(!exact.inexact(), "dim(5,3) must be exact");
    let rounded =
        parse("1", 64, &mut cc).dim(&ExactNum::pow2(-200, 64)?, 64, RoundingMode::ToEven)?;
    assert!(rounded.inexact(), "dim(1,2^-200) at p=64 must be inexact");
    // Every mode gives the exact 2 for dim(5,3) and +0 for dim(3,5).
    for rm in MODES {
        assert_eq_num(
            &parse("5", 128, &mut cc).dim(&parse("3", 128, &mut cc), 128, rm)?,
            &parse("2", 128, &mut cc),
            "dim(5,3) in every mode",
        );
        assert_pos_zero(
            &parse("3", 128, &mut cc).dim(&parse("5", 128, &mut cc), 128, rm)?,
            "dim(3,5) in every mode",
        );
    }
    Ok(())
}

/// `x` with the opposite sign (owned: no copy).
fn negated(mut x: ExactNum) -> ExactNum {
    let s = if x.is_negative() { Sign::Pos } else { Sign::Neg };
    x.set_sign(s);
    x
}

/// Finite, zero and infinite operands of both signs at `p` bits, built fresh on each call.
fn edge_vals(p: usize) -> Vec<ExactNum> {
    let (pinf, ninf) = infs(p);
    vec![
        ExactNum::from_i8(3, p),
        ExactNum::from_i8(-3, p),
        ExactNum::new(p),
        negated(ExactNum::new(p)),
        ExactNum::max_value(p),
        negated(ExactNum::max_value(p)),
        ExactNum::min_positive(p),
        negated(ExactNum::min_positive(p)),
        pinf,
        ninf,
    ]
}

fn infs(p: usize) -> (ExactNum, ExactNum) {
    let pos = ExactNum::from_i8(1, p).div(&ExactNum::new(p), p, RoundingMode::ToEven);
    let neg = ExactNum::from_i8(-1, p).div(&ExactNum::new(p), p, RoundingMode::ToEven);
    assert!(
        pos.is_inf_pos() && neg.is_inf_neg(),
        "setup: +-1/+0 must be +-Inf"
    );
    (pos, neg)
}

/// NONE-GAP F-B invariant for a `None` overflow from finite operands: `Err(ExponentOverflow(Pos))` today
/// (the sub kernel gives +Inf) or `Ok(max)` after ZF-M27 (Jeff: +-MAX); never `Ok(Inf)` or `Ok(NaN)`.
fn none_overflow_ok(r: &Result<ExactNum, Error>, max: &ExactNum) -> bool {
    match r {
        Err(Error::ExponentOverflow(Sign::Pos)) => true,
        Ok(v) => v.compare(max) == Some(0),
        Err(_) => false,
    }
}

#[test]
fn dim_precision_boundaries_and_word_edges() -> Result<(), Error> {
    let five = ExactNum::from_i8(5, 128);
    let three = ExactNum::from_i8(3, 128);
    let two = ExactNum::from_i8(2, 128);
    for p in [MIN_PRECISION, 2, 3, 63, 64, 65, 127, 128, 129, 191, 192, 193] {
        let d = five.dim(&three, p, RoundingMode::ToEven)?;
        assert_eq_num(&d, &two, &format!("dim(5,3) at p={p}"));
        assert_eq!(
            d.mantissa_max_bit_len(),
            Some(p.div_ceil(64) * 64),
            "dim(5,3) storage at p={p}"
        );
        for rm in MODES {
            let z = three.dim(&five, p, rm)?;
            assert_pos_zero(&z, &format!("dim(3,5) at p={p} {rm:?}"));
            assert_eq!(
                z.mantissa_max_bit_len(),
                Some(p.div_ceil(64) * 64),
                "dim(3,5) +0 storage at p={p} {rm:?}"
            );
        }
    }
    want_err(
        five.dim(&three, MAX_PRECISION + 1, RoundingMode::ToEven),
        Error::InvalidArgument,
        "p=MAX+1, x>y",
    );
    want_err(
        three.dim(&five, MAX_PRECISION + 1, RoundingMode::ToEven),
        Error::InvalidArgument,
        "p=MAX+1, x<y",
    );
    want_err(
        three.dim(&five, usize::MAX, RoundingMode::Down),
        Error::InvalidArgument,
        "p=usize::MAX",
    );
    want_err(
        three.dim(&five, 0, RoundingMode::Down),
        Error::InvalidArgument,
        "p=0, x<y",
    );
    // The precision is checked first: a NaN operand at a bad precision is InvalidArgument, not its own error.
    want_err(
        ExactNum::nan(Some(Error::DivisionByZero)).dim(&three, 0, RoundingMode::ToEven),
        Error::InvalidArgument,
        "dim(NaN(DivisionByZero),3) at p=0",
    );
    Ok(())
}

#[test]
fn dim_former_32bit_precision_limit() -> Result<(), Error> {
    // The former 32-bit limit 2^32 - 1, 2^32, 2^32 + 1 is above the ceiling MAX_PRECISION (2^24) and refused at
    // once; the top of the accepted range computes, stored at the word-rounded precision.
    let five = ExactNum::from_i8(5, 128);
    let three = ExactNum::from_i8(3, 128);
    let two = ExactNum::from_i8(2, 128);
    for p in [(1usize << 32) - 1, 1usize << 32, (1usize << 32) + 1] {
        let t0 = std::time::Instant::now();
        want_err(
            five.dim(&three, p, RoundingMode::ToEven),
            Error::InvalidArgument,
            &format!("dim at p={p}"),
        );
        assert!(
            zenith_float_testkit::test_time::within(
                t0.elapsed(),
                std::time::Duration::from_secs(1)
            ),
            "dim refusal at p={p} took {:?}",
            t0.elapsed()
        );
    }
    for p in [MAX_PRECISION - 1, MAX_PRECISION] {
        let d = five.dim(&three, p, RoundingMode::ToEven)?;
        assert_eq_num(&d, &two, &format!("dim(5,3) at p={p}"));
        assert_eq!(
            d.mantissa_max_bit_len(),
            Some(p.div_ceil(64) * 64),
            "storage at p={p}"
        );
        drop(d);
        let z = three.dim(&five, p, RoundingMode::Down)?;
        assert_pos_zero(&z, &format!("dim(3,5) at p={p}"));
        assert_eq!(
            z.mantissa_max_bit_len(),
            Some(p.div_ceil(64) * 64),
            "dim(3,5) +0 storage at p={p}"
        );
    }
    Ok(())
}

#[test]
fn dim_precision_above_the_ceiling_refuses_on_every_branch() -> Result<(), Error> {
    // A precision above the ceiling MAX_PRECISION (2^24, Jeff's ruling 2026-12-07) is refused with
    // Err(InvalidArgument) on every branch, the infinite operand included (P2: never Ok(NaN)).
    let five = ExactNum::from_i8(5, 128);
    let three = ExactNum::from_i8(3, 128);
    let mut nzero = ExactNum::new(128);
    nzero.set_sign(Sign::Neg);
    let (pinf, ninf) = infs(128);
    for p in [MAX_PRECISION + 1, (1usize << 32) - 1, 1usize << 32, usize::MAX] {
        for rm in MODES {
            let what = |s: &str| format!("{s} at p={p} {rm:?}");
            want_err(
                five.dim(&three, p, rm),
                Error::InvalidArgument,
                &what("dim(5,3)"),
            );
            want_err(
                three.dim(&five, p, rm),
                Error::InvalidArgument,
                &what("dim(3,5)"),
            );
            want_err(
                three.dim(&three, p, rm),
                Error::InvalidArgument,
                &what("dim(3,3)"),
            );
            want_err(
                nzero.dim(&ExactNum::new(128), p, rm),
                Error::InvalidArgument,
                &what("dim(-0,+0)"),
            );
            want_err(
                ninf.dim(&three, p, rm),
                Error::InvalidArgument,
                &what("dim(-Inf,3)"),
            );
            want_err(
                pinf.dim(&three, p, rm),
                Error::InvalidArgument,
                &what("dim(+Inf,3)"),
            );
        }
    }
    Ok(())
}

#[test]
fn dim_nan_in_y_and_in_both() -> Result<(), Error> {
    let p = 128;
    let one = ExactNum::from_i8(1, p);
    want_err(
        one.dim(
            &ExactNum::nan(Some(Error::DivisionByZero)),
            p,
            RoundingMode::ToEven,
        ),
        Error::DivisionByZero,
        "dim(1,NaN(DivisionByZero)) propagates",
    );
    want_err(
        one.dim(
            &ExactNum::nan(Some(Error::MemoryAllocation)),
            p,
            RoundingMode::Down,
        ),
        Error::MemoryAllocation,
        "dim(1,NaN(MemoryAllocation)) propagates",
    );
    want_err(
        one.dim(&ExactNum::nan(None), p, RoundingMode::ToEven),
        Error::InvalidArgument,
        "dim(1,bare NaN)",
    );
    want_err(
        ExactNum::nan(Some(Error::DivisionByZero)).dim(
            &ExactNum::nan(Some(Error::MemoryAllocation)),
            p,
            RoundingMode::ToEven,
        ),
        Error::DivisionByZero,
        "dim(NaN(DivisionByZero),NaN(MemoryAllocation)): x's error",
    );
    want_err(
        ExactNum::nan(None).dim(
            &ExactNum::nan(Some(Error::DivisionByZero)),
            p,
            RoundingMode::ToEven,
        ),
        Error::InvalidArgument,
        "dim(bare NaN,NaN(DivisionByZero)): x is refused first",
    );
    let (pinf, _) = infs(p);
    want_err(
        pinf.dim(
            &ExactNum::nan(Some(Error::DivisionByZero)),
            p,
            RoundingMode::Up,
        ),
        Error::DivisionByZero,
        "dim(+Inf,NaN)",
    );
    want_err(
        ExactNum::nan(Some(Error::DivisionByZero)).dim(&pinf, p, RoundingMode::Up),
        Error::DivisionByZero,
        "dim(NaN,+Inf)",
    );
    Ok(())
}

#[test]
fn dim_equal_and_smaller_operands_are_pos_zero_in_every_mode() -> Result<(), Error> {
    let p = 128;
    let mut nzero = ExactNum::new(p);
    nzero.set_sign(Sign::Neg);
    let vals = edge_vals(p);
    let twins = edge_vals(p);
    for rm in MODES {
        for (x, twin) in vals.iter().zip(&twins) {
            assert_pos_zero(&x.dim(x, p, rm)?, &format!("dim(x,x) {rm:?} x={x:?}"));
            assert_pos_zero(
                &x.dim(twin, 64, rm)?,
                &format!("dim(x,x) p=64 {rm:?} x={x:?}"),
            );
        }
        assert_pos_zero(
            &ExactNum::new(p).dim(&nzero, p, rm)?,
            &format!("dim(+0,-0) {rm:?}"),
        );
        assert_pos_zero(
            &nzero.dim(&ExactNum::new(p), p, rm)?,
            &format!("dim(-0,+0) {rm:?}"),
        );
        for (i, x) in vals.iter().enumerate() {
            for y in &vals[i + 1..] {
                // vals is not sorted; take the ordered pair (smaller, larger) by compare.
                let (lo, hi) = match x.compare(y) {
                    Some(c) if c < 0 => (x, y),
                    Some(c) if c > 0 => (y, x),
                    _ => continue,
                };
                assert_pos_zero(
                    &lo.dim(hi, p, rm)?,
                    &format!("dim(lo,hi) {rm:?} lo={lo:?} hi={hi:?}"),
                );
            }
        }
    }
    Ok(())
}

#[test]
fn dim_overflow_and_infinite_operands_in_every_mode() -> Result<(), Error> {
    let p = 128;
    let max = ExactNum::max_value(p);
    let nmax = negated(ExactNum::max_value(p));
    let (pinf, ninf) = infs(p);
    let one = ExactNum::from_i8(1, p);
    for rm in MODES {
        let r = max.dim(&nmax, p, rm);
        match rm {
            RoundingMode::ToZero | RoundingMode::Down => {
                assert_eq_num(&r?, &max, &format!("dim(max,-max) {rm:?} is max"))
            }
            // NONE-GAP F-B: Jeff ruled +-MAX for a None overflow (ZF-M27); the sub kernel gives +Inf, so dim
            // refuses it today. The value is not pinned, only what holds before and after ZF-M27 (Cassie B1).
            RoundingMode::None => assert!(
                none_overflow_ok(&r, &max),
                "dim(max,-max) None: {r:?} (NONE-GAP F-B: Err(ExponentOverflow(Pos)) or +MAX, never Ok(Inf)/Ok(NaN))"
            ),
            _ => want_err(
                r,
                Error::ExponentOverflow(Sign::Pos),
                &format!("dim(max,-max) {rm:?}"),
            ),
        }
        for (x, y, what) in [
            (&pinf, &one, "dim(+Inf,1)"),
            (&one, &ninf, "dim(1,-Inf)"),
            (&pinf, &ninf, "dim(+Inf,-Inf)"),
            (&pinf, &nmax, "dim(+Inf,-max)"),
            (&max, &ninf, "dim(max,-Inf)"),
        ] {
            assert!(x.dim(y, p, rm)?.is_inf_pos(), "{what} {rm:?} must be +Inf");
        }
    }
    Ok(())
}

#[derive(Debug, PartialEq)]
enum Mid {
    Below,
    At,
    Above,
}

/// Row V: does `dim(max, y)` overflow at this point of the overflow boundary? `None` mode is not asked.
fn overflows(at: &Mid, rm: RoundingMode) -> bool {
    match rm {
        RoundingMode::Down | RoundingMode::ToZero => false,
        RoundingMode::Up | RoundingMode::FromZero => true,
        RoundingMode::ToEven => *at != Mid::Below,
        RoundingMode::ToOdd => *at == Mid::Above,
        RoundingMode::None => false,
    }
}

#[test]
fn dim_overflow_midpoint_boundary() -> Result<(), Error> {
    for p in [64usize, 128, 192] {
        let max = ExactNum::max_value(p);
        let e = max.exponent().ok_or(Error::InvalidArgument)?;
        let pe = i64::try_from(p).map_err(|_| Error::InvalidArgument)?;
        // y = -(ulp(max)/2) = -2^(e-p-1), and that moved by 2^(e-p-65) (2^-64 of it) either way.
        let h = ExactNum::from_i8(-1, 128).ldexp(e - pe - 1, 128, RoundingMode::ToEven);
        let t = ExactNum::from_i8(-1, 128).ldexp(e - pe - 65, 128, RoundingMode::ToEven);
        let below = ExactNum::sub_ref(&h, &t, 128, RoundingMode::ToEven);
        let above = ExactNum::add_ref(&h, &t, 128, RoundingMode::ToEven);
        assert!(
            !below.inexact() && !above.inexact(),
            "p={p}: the ulp/2 neighbours are exact"
        );
        for (at, y) in [(Mid::Below, &below), (Mid::At, &h), (Mid::Above, &above)] {
            for rm in MODES {
                let what = format!("dim(max, {at:?} -ulp/2) p={p} {rm:?}");
                let r = max.dim(y, p, rm);
                if rm == RoundingMode::None {
                    // NONE-GAP F-B: the B1 invariant, the value is ZF-M27's.
                    assert!(none_overflow_ok(&r, &max), "{what}: {r:?}");
                } else if overflows(&at, rm) {
                    want_err(r, Error::ExponentOverflow(Sign::Pos), &what);
                } else {
                    let v = r?;
                    assert_eq_num(&v, &max, &what);
                    assert!(v.inexact(), "{what}: inexact");
                }
            }
        }
    }
    Ok(())
}

#[test]
fn dim_extremes() -> Result<(), Error> {
    let p = 128;
    let max = ExactNum::max_value(p);
    let minp = ExactNum::min_positive(p);
    let zero = ExactNum::new(p);
    for rm in MODES {
        assert_pos_zero(&max.dim(&max, p, rm)?, &format!("dim(max,max) {rm:?}"));
        assert_eq_num(&max.dim(&zero, p, rm)?, &max, &format!("dim(max,0) {rm:?}"));
        assert_eq_num(
            &zero.dim(&negated(ExactNum::max_value(p)), p, rm)?,
            &max,
            &format!("dim(0,-max) {rm:?}"),
        );
        assert_eq_num(
            &minp.dim(&zero, p, rm)?,
            &minp,
            &format!("dim(min_positive,0) {rm:?}"),
        );
        assert_pos_zero(
            &zero.dim(&minp, p, rm)?,
            &format!("dim(0,min_positive) {rm:?}"),
        );
        // max - min_positive is max minus far less than half an ulp: max under ToEven/ToOdd/Up/FromZero,
        // and the value one ulp below max under Down/ToZero/None.
        let d = negated(ExactNum::min_positive(p)).dim(&negated(ExactNum::max_value(p)), p, rm)?;
        match rm {
            RoundingMode::Down | RoundingMode::ToZero | RoundingMode::None => {
                assert_eq!(
                    d.compare(&max),
                    Some(-1),
                    "dim(-min_positive,-max) {rm:?} is below max: {d:?}"
                );
                assert!(d.inexact(), "dim(-min_positive,-max) {rm:?} inexact");
            }
            _ => {
                assert_eq_num(&d, &max, &format!("dim(-min_positive,-max) {rm:?}"));
                assert!(d.inexact(), "dim(-min_positive,-max) {rm:?} inexact");
            }
        }
    }
    Ok(())
}

#[test]
fn dim_result_flag_is_per_operation() -> Result<(), Error> {
    let p = 128;
    let mut five = ExactNum::from_i8(5, p);
    let mut three = ExactNum::from_i8(3, p);
    five.set_inexact(true);
    three.set_inexact(true);
    for rm in MODES {
        let d = five.dim(&three, p, rm)?;
        assert!(
            !d.inexact(),
            "dim(5,3) {rm:?}: exact, the operands' flag is not inherited"
        );
        let z = three.dim(&five, p, rm)?;
        assert!(!z.inexact(), "dim(3,5) {rm:?}: +0 is exact");
        let z = three.dim(&three, p, rm)?;
        assert!(!z.inexact(), "dim(3,3) {rm:?}: +0 is exact");
    }
    Ok(())
}
