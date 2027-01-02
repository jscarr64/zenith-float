//! Public q-analogues on `ExactNum`: known polynomial values, the
//! `q = 0` / `q = 1` / root-of-unity cases, symmetry and Pascal
//! identities, and the NaN/infinity/cap contract. Values are pinned
//! against mpmath golds in `specials_oracle` (qanalogue rows); these
//! hand rows cover what a golden row cannot state.

use zenith_float_num::{Consts, Error, ExactNum, Radix, RoundingMode, INF_POS};

fn parse(text: &str, p: usize, cc: &mut Consts) -> ExactNum {
    ExactNum::parse(text, Radix::Dec, p, RoundingMode::ToEven, cc)
}

fn near(a: &ExactNum, b: &ExactNum, bits: i64) -> bool {
    let diff = ExactNum::sub_ref(a, b, 512, RoundingMode::None);
    diff.is_zero() || diff.exponent().is_some_and(|e| e < -bits)
}

fn eq(a: &ExactNum, text: &str, p: usize, cc: &mut Consts) -> bool {
    near(a, &parse(text, p, cc), 100)
}

#[test]
fn qanalogue_known_values() -> Result<(), Box<dyn std::error::Error>> {
    let mut cc = Consts::new()?;
    let p = 128;
    let rm = RoundingMode::ToEven;
    let half = parse("0.5", p, &mut cc);
    // (1/4; 1/2)_3 = (3/4)(7/8)(15/16) = 315/512.
    let v = parse("0.25", p, &mut cc).q_pochhammer(&half, 3, p, rm);
    assert!(eq(&v, "0.615234375", p, &mut cc));
    // [4]_{1/2}! = 1 * 3/2 * 7/4 * 15/8.
    let v = half.q_factorial(4, p, rm);
    assert!(eq(&v, "4.921875", p, &mut cc));
    // C(4, 2)_q = 1 + q + 2q^2 + q^3 + q^4.
    let v = half.gaussian_binomial(4, 2, p, rm);
    assert!(eq(&v, "2.1875", p, &mut cc));
    // q = 1 is the classical limit.
    let one = parse("1", p, &mut cc);
    assert!(eq(&one.q_factorial(5, p, rm), "120", p, &mut cc));
    assert!(eq(&one.gaussian_binomial(10, 3, p, rm), "120", p, &mut cc));
    assert!(eq(
        &parse("2", p, &mut cc).q_pochhammer(&one, 3, p, rm),
        "-1",
        p,
        &mut cc
    ));
    // q = 0 collapses every product after the first factor.
    let zero = parse("0", p, &mut cc);
    assert!(eq(
        &parse("0.25", p, &mut cc).q_pochhammer(&zero, 5, p, rm),
        "0.75",
        p,
        &mut cc
    ));
    assert!(eq(&zero.q_factorial(5, p, rm), "1", p, &mut cc));
    assert!(eq(&zero.gaussian_binomial(5, 2, p, rm), "1", p, &mut cc));
    // Root of unity: the ratio is 0/0 at q = -1, the polynomial is not.
    let neg_one = parse("-1", p, &mut cc);
    assert!(eq(&neg_one.gaussian_binomial(4, 2, p, rm), "2", p, &mut cc));
    assert!(eq(&neg_one.q_factorial(3, p, rm), "0", p, &mut cc));
    assert!(eq(
        &parse("1", p, &mut cc).q_pochhammer(&half, 3, p, rm),
        "0",
        p,
        &mut cc
    ));
    Ok(())
}

#[test]
fn qanalogue_identities() -> Result<(), Box<dyn std::error::Error>> {
    let mut cc = Consts::new()?;
    let p = 192;
    let rm = RoundingMode::ToEven;
    for text in ["0.3", "-0.7", "1.5", "2"] {
        let q = parse(text, p, &mut cc);
        // Symmetry C(n, k)_q = C(n, n-k)_q.
        let a = q.gaussian_binomial(9, 3, p, rm);
        let b = q.gaussian_binomial(9, 6, p, rm);
        assert!(near(&a, &b, 150), "symmetry at q={text}");
        // Pascal: C(9, 3) = C(8, 2) + q^3 C(8, 3).
        let lhs = q.gaussian_binomial(9, 3, p, rm);
        let q3 = ExactNum::mul_ref(&ExactNum::mul_ref(&q, &q, p, rm), &q, p, rm);
        let rhs = ExactNum::add_ref(
            &q.gaussian_binomial(8, 2, p, rm),
            &ExactNum::mul_ref(&q3, &q.gaussian_binomial(8, 3, p, rm), p, rm),
            p,
            rm,
        );
        assert!(near(&lhs, &rhs, 140), "pascal at q={text}");
        // [5]_q! = [4]_q! * [5]_q, [5]_q = 1 + q + q^2 + q^3 + q^4.
        let mut qnum = parse("1", p, &mut cc);
        let mut qpow = parse("1", p, &mut cc);
        for _ in 1..5 {
            qpow = ExactNum::mul_ref(&qpow, &q, p, rm);
            qnum = ExactNum::add_ref(&qnum, &qpow, p, rm);
        }
        let lhs = q.q_factorial(5, p, rm);
        let rhs = ExactNum::mul_ref(&q.q_factorial(4, p, rm), &qnum, p, rm);
        assert!(near(&lhs, &rhs, 140), "factorial step at q={text}");
        // (a; q)_{n+1} = (a; q)_n (1 - a q^n).
        let a = parse("0.4", p, &mut cc);
        let lhs = a.q_pochhammer(&q, 6, p, rm);
        let mut q5 = parse("1", p, &mut cc);
        for _ in 0..5 {
            q5 = ExactNum::mul_ref(&q5, &q, p, rm);
        }
        let factor = ExactNum::sub_ref(
            &parse("1", p, &mut cc),
            &ExactNum::mul_ref(&a, &q5, p, rm),
            p,
            rm,
        );
        let rhs = ExactNum::mul_ref(&a.q_pochhammer(&q, 5, p, rm), &factor, p, rm);
        assert!(near(&lhs, &rhs, 140), "pochhammer step at q={text}");
    }
    Ok(())
}

#[test]
fn qanalogue_contract() -> Result<(), Box<dyn std::error::Error>> {
    let mut cc = Consts::new()?;
    let p = 128;
    let rm = RoundingMode::ToEven;
    let half = parse("0.5", p, &mut cc);
    // Exact answers at any magnitude, before the caps.
    assert!(eq(&half.q_pochhammer(&half, 0, p, rm), "1", p, &mut cc));
    assert!(eq(
        &parse("0", p, &mut cc).q_pochhammer(&half, u64::MAX, p, rm),
        "1",
        p,
        &mut cc
    ));
    assert!(eq(&half.q_factorial(0, p, rm), "1", p, &mut cc));
    assert!(eq(&half.q_factorial(1, p, rm), "1", p, &mut cc));
    assert!(eq(
        &half.gaussian_binomial(u64::MAX, 0, p, rm),
        "1",
        p,
        &mut cc
    ));
    assert!(eq(&half.gaussian_binomial(3, 7, p, rm), "0", p, &mut cc));
    // Infinity in a non-constant case is InvalidArgument.
    for v in [
        half.q_pochhammer(&INF_POS, 3, p, rm),
        INF_POS.q_pochhammer(&half, 3, p, rm),
        INF_POS.q_factorial(3, p, rm),
        INF_POS.gaussian_binomial(5, 2, p, rm),
    ] {
        assert!(v.is_nan() && v.err() == Some(Error::InvalidArgument));
    }
    // Past the caps is a resource refusal.
    for v in [
        half.q_pochhammer(&half, 4097, p, rm),
        half.q_factorial(4097, p, rm),
        half.gaussian_binomial(1025, 2, p, rm),
    ] {
        assert!(v.is_nan() && v.err() == Some(Error::MemoryAllocation));
    }
    // Directed rounding brackets the value.
    let lo = parse("0.3", p, &mut cc).gaussian_binomial(7, 3, 53, RoundingMode::Down);
    let hi = parse("0.3", p, &mut cc).gaussian_binomial(7, 3, 53, RoundingMode::Up);
    assert!(lo.compare(&hi).is_some_and(|c| c <= 0));
    Ok(())
}
