//! `expr!`/`cexpr!` Wright omega leaves: both evaluate to the
//! kernel value at the requested precision.

use zenith_float::{cexpr, expr};
use zenith_float_num::{Consts, ExactComplex, ExactNum, Radix, RoundingMode};

#[test]
fn wright_expr_leaves() -> Result<(), Box<dyn std::error::Error>> {
    let mut cc = Consts::new()?;
    let p = 128;
    let rm = RoundingMode::ToEven;
    let x = ExactNum::parse("0.5", Radix::Dec, p, rm, &mut cc);
    let via_expr = expr!(wright_omega(x), (p, rm, &mut cc));
    let direct = x.wright_omega(p, rm, &mut cc);
    let diff = ExactNum::sub_ref(&via_expr, &direct, 512, RoundingMode::None);
    assert!(diff.is_zero() || diff.exponent().is_some_and(|e| e < -90));
    let z = ExactComplex::new(
        ExactNum::parse("0", Radix::Dec, p, rm, &mut cc),
        ExactNum::parse("1", Radix::Dec, p, rm, &mut cc),
    );
    let via_cexpr = cexpr!(wright_omega(z), (p, rm, &mut cc));
    let direct_c = z.wright_omega(p, rm, &mut cc);
    for (a, b) in [(via_cexpr.re(), direct_c.re()), (via_cexpr.im(), direct_c.im())] {
        let diff = ExactNum::sub_ref(a, b, 512, RoundingMode::None);
        assert!(diff.is_zero() || diff.exponent().is_some_and(|e| e < -90));
    }
    Ok(())
}
