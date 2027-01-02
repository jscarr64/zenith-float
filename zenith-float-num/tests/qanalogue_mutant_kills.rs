//! Mutation kill rows for the q-analogue kernels.
//!
//! Manifest (bound-layer column style: fn_path, mutant_id, mutation, suite).
//! `scripts/check_qanalogue_mutants.py` applies each mutation, runs this
//! suite plus `qanalogue_public` and the bound `qanalogue` test, and
//! requires every mutant KILLED. D426+ continues the shared D numbering
//! (Wright D390-D425).
//!
//! zenith-float-num/src/qanalogue.rs:q_pochhammer D426 factor sign        qanalogue_mutant_kills
//! zenith-float-num/src/qanalogue.rs:q_pochhammer D427 q power base       qanalogue_mutant_kills
//! zenith-float-num/src/qanalogue.rs:q_pochhammer D428 product as sum     qanalogue_mutant_kills
//! zenith-float-num/src/qanalogue.rs:q_pochhammer D429 exact case narrowed qanalogue_mutant_kills
//! zenith-float-num/src/qanalogue.rs:q_pochhammer D430 infinity check     qanalogue_mutant_kills
//! zenith-float-num/src/qanalogue.rs:q_pochhammer D431 cap boundary       qanalogue_mutant_kills
//! zenith-float-num/src/qanalogue.rs:q_factorial  D432 q-number sign      qanalogue_mutant_kills
//! zenith-float-num/src/qanalogue.rs:q_factorial  D433 product as quotient qanalogue_mutant_kills
//! zenith-float-num/src/qanalogue.rs:q_factorial  D434 q power base       qanalogue_mutant_kills
//! zenith-float-num/src/qanalogue.rs:q_factorial  D435 exact case narrowed qanalogue_mutant_kills
//! zenith-float-num/src/qanalogue.rs:gaussian     D436 symmetry cut shifted       qanalogue_mutant_kills
//! zenith-float-num/src/qanalogue.rs:gaussian     D437 Pascal seed        qanalogue_mutant_kills
//! zenith-float-num/src/qanalogue.rs:gaussian     D438 Pascal q power     qanalogue_mutant_kills
//! zenith-float-num/src/qanalogue.rs:gaussian     D439 Pascal sign        qanalogue_mutant_kills
//! zenith-float-num/src/qanalogue.rs:gaussian     D440 k>n value          qanalogue_mutant_kills
//! zenith-float-num/src/qanalogue.rs:gaussian     D441 exact case narrowed qanalogue_mutant_kills
//! zenith-float-num/src/qanalogue.rs:finish       D442 rounding mode lost qanalogue_mutant_kills
//! zenith-float-num/src/qanalogue.rs:nan_tag      D443 NaN tag swapped    qanalogue_mutant_kills
//! zenith-float-bound/src/qanalogue.rs:check_prec D444 prec check inverted qanalogue (bound)
//! zenith-float-bound/src/qanalogue.rs:q_pochhammer D445 exact-zero test  qanalogue (bound)
//! zenith-float-bound/src/qanalogue.rs:q_pochhammer D446 factor sign      qanalogue (bound)
//! zenith-float-bound/src/qanalogue.rs:q_pochhammer D447 q power base     qanalogue (bound)
//! zenith-float-bound/src/qanalogue.rs:q_factorial D448 q-number sign     qanalogue (bound)
//! zenith-float-bound/src/qanalogue.rs:q_factorial D449 product as quotient qanalogue (bound)
//! zenith-float-bound/src/qanalogue.rs:gaussian   D450 Pascal seed        qanalogue (bound)
//! zenith-float-bound/src/qanalogue.rs:gaussian   D451 Pascal q power     qanalogue (bound)
//! zenith-float-bound/src/qanalogue.rs:finish     D452 finish width       qanalogue (bound)
//! zenith-float-bound/src/qanalogue.rs:MAX_Q_N    D453 cap shrunk         qanalogue (bound)
//! zenith-float-bound/src/qanalogue.rs:gaussian   D454 k>n value          qanalogue (bound)
//! zenith-float-bound/src/qanalogue.rs:gaussian   D455 exact case narrowed qanalogue (bound)

use zenith_float_num::{Consts, Error, ExactNum, Radix, RoundingMode, INF_POS};

fn parse(text: &str, p: usize, cc: &mut Consts) -> ExactNum {
    ExactNum::parse(text, Radix::Dec, p, RoundingMode::ToEven, cc)
}

fn near(a: &ExactNum, b: &ExactNum, bits: i64) -> bool {
    let diff = ExactNum::sub_ref(a, b, 1024, RoundingMode::None);
    diff.is_zero() || diff.exponent().is_some_and(|e| e < -bits)
}

#[test]
fn qanalogue_mutant_kill_rows() -> Result<(), Box<dyn std::error::Error>> {
    let mut cc = Consts::new()?;
    let rm = RoundingMode::ToEven;
    let p = 256;
    let half = parse("0.5", p, &mut cc);
    // Tight known values (mpmath qp/qfac golds).
    assert!(near(
        &parse("0.25", p, &mut cc).q_pochhammer(&half, 3, p, rm),
        &parse("0.615234375", p, &mut cc),
        220
    ));
    assert!(near(
        &half.q_factorial(4, p, rm),
        &parse("4.921875", p, &mut cc),
        220
    ));
    assert!(near(
        &half.gaussian_binomial(4, 2, p, rm),
        &parse("2.1875", p, &mut cc),
        220
    ));
    assert!(near(
        &parse("0.7", p, &mut cc).gaussian_binomial(9, 3, p, rm),
        &parse("0.7", p, &mut cc).gaussian_binomial(9, 6, p, rm),
        220
    ));
    // Exact cases at any magnitude.
    assert!(
        parse("0", p, &mut cc)
            .q_pochhammer(&half, u64::MAX, p, rm)
            .compare(&ExactNum::from(1i64))
            == Some(0)
    );
    assert!(INF_POS.q_factorial(1, p, rm).compare(&ExactNum::from(1i64)) == Some(0));
    assert!(half.gaussian_binomial(3, 7, p, rm).is_zero());
    assert!(
        half.gaussian_binomial(2000, 0, p, rm)
            .compare(&ExactNum::from(1i64))
            == Some(0)
    );
    // Cap boundary answers; past it refuses.
    assert!(!half.q_pochhammer(&half, 4096, 64, rm).is_nan());
    assert!(!half.q_factorial(4096, 64, rm).is_nan());
    // Infinity and NaN-tag contract.
    let v = half.q_pochhammer(&INF_POS, 3, p, rm);
    assert!(v.is_nan() && v.err() == Some(Error::InvalidArgument));
    let tagged = ExactNum::nan(Some(Error::MemoryAllocation));
    let v = tagged.q_pochhammer(&half, 3, p, rm);
    assert!(v.err() == Some(Error::MemoryAllocation));
    let v = half.q_pochhammer(&tagged, 3, p, rm);
    assert!(v.err() == Some(Error::MemoryAllocation));
    // Directed rounding is honored, not flattened to nearest.
    let lo = parse("0.3", p, &mut cc).gaussian_binomial(7, 3, 53, RoundingMode::Down);
    let hi = parse("0.3", p, &mut cc).gaussian_binomial(7, 3, 53, RoundingMode::Up);
    let mid = parse("0.3", p, &mut cc).gaussian_binomial(7, 3, 53, RoundingMode::ToEven);
    assert!(lo.compare(&hi).is_some_and(|c| c < 0));
    assert!(lo.compare(&mid).is_some_and(|c| c <= 0));
    assert!(mid.compare(&hi).is_some_and(|c| c <= 0));
    Ok(())
}
