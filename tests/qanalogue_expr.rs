//! `expr!` q-analogue leaves evaluate to the kernel values.

use zenith_float::expr;
use zenith_float_num::{Consts, ExactNum, Radix, RoundingMode};

#[test]
fn qanalogue_expr_leaves() -> Result<(), Box<dyn std::error::Error>> {
    let mut cc = Consts::new()?;
    let p = 128;
    let rm = RoundingMode::ToEven;
    let a = ExactNum::parse("0.25", Radix::Dec, p, rm, &mut cc);
    let q = ExactNum::parse("0.5", Radix::Dec, p, rm, &mut cc);
    let via = expr!(q_pochhammer(a, q, 3), (p, rm, &mut cc));
    let direct = a.q_pochhammer(&q, 3, p, rm);
    assert!(ExactNum::sub_ref(&via, &direct, 512, RoundingMode::None).is_zero());
    let via = expr!(q_factorial(q, 4), (p, rm, &mut cc));
    let direct = q.q_factorial(4, p, rm);
    assert!(ExactNum::sub_ref(&via, &direct, 512, RoundingMode::None).is_zero());
    let via = expr!(gaussian_binomial(q, 4, 2), (p, rm, &mut cc));
    let direct = q.gaussian_binomial(4, 2, p, rm);
    assert!(ExactNum::sub_ref(&via, &direct, 512, RoundingMode::None).is_zero());
    Ok(())
}
