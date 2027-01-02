//! Mutation kill rows for the Wright omega kernels.
//!
//! Manifest (bound-layer column style: fn_path, mutant_id, mutation, suite).
//! `scripts/check_wright_mutants.py` applies each mutation, runs this
//! suite plus `wright_public` and the bound `wright` test
//! (the fast `specials_oracle` wright rows run in the gate), and requires every mutant
//! KILLED. D390+ continues the shared D numbering (spherical D358-D389).
//!
//! zenith-float-num/src/wright.rs:finish_part     D390 word width shrunk     wright_mutant_kills
//! zenith-float-num/src/wright.rs:STEP_BITS       D391 step target loosened wright_mutant_kills
//! zenith-float-num/src/wright.rs:guess           D392 cut region flipped   wright_mutant_kills
//! zenith-float-num/src/wright.rs:guess           D393 cut guess sign      wright_mutant_kills
//! zenith-float-num/src/wright.rs:guess           D394 W-1 sheet lost       wright_mutant_kills
//! zenith-float-num/src/wright.rs:guess           D395 central strip shrunk wright_mutant_kills
//! zenith-float-num/src/wright.rs:guess           D396 exp guess replaced   wright_mutant_kills
//! zenith-float-num/src/wright.rs:guess           D397 z-Log z sign         wright_mutant_kills
//! zenith-float-num/src/wright.rs:solve_at        D398 residual sign        wright_mutant_kills
//! zenith-float-num/src/wright.rs:solve_at        D399 derivative sign      wright_mutant_kills
//! zenith-float-num/src/wright.rs:solve_at        D400 Halley denom sign    wright_mutant_kills
//! zenith-float-num/src/wright.rs:solve_at        D401 Halley half lost     wright_mutant_kills
//! zenith-float-num/src/wright.rs:solve_at        D402 damping inverted     wright_mutant_kills
//! zenith-float-num/src/wright.rs:solve_at        D403 step sign            wright_mutant_kills
//! zenith-float-num/src/wright.rs:solve_at        D404 convergence loosened wright_mutant_kills
//! zenith-float-num/src/wright.rs:wright_omega    D405 omega(1) exact lost  wright_mutant_kills
//! zenith-float-num/src/wright.rs:wright_omega    D406 inf check inverted   wright_mutant_kills
//! zenith-float-num/src/wright.rs:wright_omega    D407 NaN tag lost         wright_mutant_kills
//! zenith-float-num/src/wright.rs:wright_omega    D408 real imag offset     wright_mutant_kills
//! zenith-float-num/src/wright.rs:wright_omega    D409 real part swapped    wright_mutant_kills
//! zenith-float-num/src/wright.rs:guess           D410 pi approximated        wright_mutant_kills
//! zenith-float-num/src/wright.rs:guess           D411 abs im sign flipped  wright_mutant_kills
//! zenith-float-num/src/wright.rs:solve_at        D412 reciprocal replaced  wright_mutant_kills
//! zenith-float-num/src/wright.rs:solve_at        D413 log replaced         wright_mutant_kills
//! zenith-float-bound/src/wright.rs:check_prec    D414 prec check inverted  wright (bound)
//! zenith-float-bound/src/wright.rs:INFLATE_SHIFT D415 endpoint swapped     wright (bound)
//! zenith-float-bound/src/wright.rs:wright_omega  D416 endpoint swapped     wright (bound)
//! zenith-float-bound/src/wright.rs:wright_omega  D417 exact one lost       wright (bound)
//! zenith-float-bound/src/wright.rs:wright_omega  D418 policy swapped       wright (bound)
//! zenith-float-bound/src/wright.rs:wright_omega  D419 delegation inverted  wright (bound)
//! zenith-float-bound/src/wright.rs:wright_omega  D420 cut test inverted    wright (bound)
//! zenith-float-bound/src/wright.rs:strictly_inside D421 inside test inverted          wright (bound)
//! zenith-float-bound/src/wright.rs:krawczyk      D422 contraction sign     wright (bound)
//! zenith-float-bound/src/wright.rs:clog          D423 atan2 swapped        wright (bound)
//! zenith-float-bound/src/wright.rs:wright_omega  D424 finish prec          wright (bound)
//! zenith-float-bound/src/wright.rs:wright_omega  D425 derivative denom     wright (bound)

use zenith_float_num::{Consts, ExactComplex, ExactNum, Radix, RoundingMode};

fn parse(text: &str, p: usize, cc: &mut Consts) -> ExactNum {
    ExactNum::parse(text, Radix::Dec, p, RoundingMode::ToEven, cc)
}

fn near(a: &ExactNum, b: &ExactNum, bits: i64) -> bool {
    let diff = ExactNum::sub_ref(a, b, 1024, RoundingMode::None);
    diff.is_zero() || diff.exponent().is_some_and(|e| e < -bits)
}

#[test]
fn wright_mutant_kill_rows() -> Result<(), Box<dyn std::error::Error>> {
    let mut cc = Consts::new()?;
    let rm = RoundingMode::ToEven;
    let p = 256;
    // Tight known values at 256 bits (mpmath lambertw golds).
    let zero = parse("0", p, &mut cc).wright_omega(p, rm, &mut cc);
    assert!(near(
        &zero,
        &parse("0.567143290409783872999968662210355549753815787186512508135131079223045793086684566693", p, &mut cc),
        220
    ));
    let z = ExactComplex::new(parse("0", p, &mut cc), parse("1", p, &mut cc));
    let w = z.wright_omega(p, rm, &mut cc);
    assert!(near(
        w.re(),
        &parse(
            "0.49178217874593254843156318850209830827326587612565155630687398968380758030404318669378850622796497354864828641967059367",
            p,
            &mut cc
        ),
        220
    ));
    assert!(near(
        w.im(),
        &parse(
            "0.36349143849515217194732000095326204335863457421151551555232774024614491179248980910485312248191847833630704022419816806",
            p,
            &mut cc
        ),
        220
    ));
    // Both sides of the upper cut, tight.
    let below = ExactComplex::new(parse("-2", p, &mut cc), parse("3.14", p, &mut cc))
        .wright_omega(p, rm, &mut cc);
    assert!(near(
        below.re(),
        &parse(
            "-0.15859400189993764994311173863763733471265381729368338962619144518535579893836842587549369188209761081560049909764646453",
            p,
            &mut cc
        ),
        220
    ));
    let above = ExactComplex::new(parse("-2", p, &mut cc), parse("3.15", p, &mut cc))
        .wright_omega(p, rm, &mut cc);
    assert!(near(
        above.re(),
        &parse(
            "-3.1462044681336788636690894880762247981104912231472892500594857602469146511280124985149887993815788123365102926820775946",
            p,
            &mut cc
        ),
        220
    ));
    assert!(near(
        above.im(),
        &parse(
            "0.012324626191409488277187762160678566800402633749737609351565014634771844925171734320447663130388046128513216375477794039",
            p,
            &mut cc
        ),
        220
    ));
    // Odd precision: the finish word width is above p, not p
    // floored to a word multiple.
    let odd = parse("0", 100, &mut cc).wright_omega(100, rm, &mut cc);
    assert!(near(
        &odd,
        &parse("0.567143290409783872999968662210355549753815787186512508135131079223045793086684566693", 256, &mut cc),
        80
    ));
    // Near the branch point.
    let nb = ExactComplex::new(parse("-1", p, &mut cc), parse("3.14", p, &mut cc))
        .wright_omega(p, rm, &mut cc);
    assert!(near(
        nb.re(),
        &parse(
            "-0.96009550454779709305688731910198290031321456945732260335535264186634719456039616624520645798352737973180258135281190294",
            p,
            &mut cc
        ),
        220
    ));
    assert!(near(
        nb.im(),
        &parse(
            "0.038849826164062967487396738146601808143141672801579067443261570211793658259858097525779285849529226017109987975187695284",
            p,
            &mut cc
        ),
        220
    ));
    Ok(())
}
