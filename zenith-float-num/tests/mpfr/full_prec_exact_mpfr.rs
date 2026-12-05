//! `add_full_prec` / `sub_full_prec` against MPFR (ZF-11, the `mem524` audit rows' storable neighbours).
//!
//! The exact sum or difference of two finite numbers is computed in MPFR at a precision wide enough to hold
//! every bit (`span + 2`), so MPFR is exact there; zenith's result, converted at its own stored precision,
//! must be equal in value. Operands carry `p` significant bits for every precision tier
//! (`1..=8192`, including the 32-bit word boundary), both signs, both orders, and exponent gaps around each
//! word boundary and `p`. Exactly cancelling and one-ulp-apart pairs are included.
//! Exact cancellation must be `+0` (asserted in `check`). A span of `2^26` bits (allocatable, 8 MiB) is
//! compared against MPFR in `full_prec_allocatable_large_span_matches_mpfr`.
//! The refusal side (spans over `2^61` bits are `NaN(MemoryAllocation)`) is in
//! `tests/untestable588_contract.rs`; a span that large cannot be built in MPFR.

use crate::mpfr::common::conv_to_mpfr;
use rug::Float;
use zenith_float_num::{Consts, ExactNum, RawKind, RawParts};

type Res = Result<(), Box<dyn std::error::Error>>;

const PRECS: &[usize] = &[1, 2, 8, 31, 32, 33, 63, 64, 65, 127, 128, 129, 256, 1024, 2048, 8192];

/// Exponent gaps (top bit of `a` minus top bit of `b`).
fn gaps(p: usize) -> Vec<i64> {
    let p = p as i64;
    let mut g = vec![0, 1, 2, 63, 64, 65, 200, 1000, 5000, 70_000];
    g.extend([p - 1, p, p + 1, p + 63, p + 64, p + 65]);
    g.retain(|x| *x >= 0);
    g.sort_unstable();
    g.dedup();
    g
}

struct Lcg(u64);

impl Lcg {
    fn next(&mut self) -> u64 {
        self.0 = self
            .0
            .wrapping_mul(6364136223846793005)
            .wrapping_add(1442695040888963407);
        self.0
    }
}

/// A finite number with exactly `p` significant bits (top bit set) stored in `ceil(p/64)` words, with
/// `top` the position of its top set bit.
fn operand(rng: &mut Lcg, p: usize, top: i64, negative: bool) -> Result<ExactNum, String> {
    let nw = p.div_ceil(64);
    let mut words: Vec<u64> = (0..nw).map(|_| rng.next()).collect();
    // Keep only the top `p` bits of the `nw * 64`-bit mantissa, top bit set.
    let drop = nw * 64 - p;
    for i in 0..drop {
        if let Some(w) = words.get_mut(i / 64) {
            *w &= !(1u64 << (i % 64));
        }
    }
    let topbit = (p - 1) + drop;
    if let Some(w) = words.get_mut(topbit / 64) {
        *w |= 1u64 << (topbit % 64);
    }
    let parts = RawParts {
        kind: RawKind::Finite,
        words: &words,
        precision: nw * 64,
        negative,
        exponent: top + 1,
        inexact: false,
        op_inexact: false,
    };
    ExactNum::from_raw_parts(&parts).map_err(|e| format!("{e:?}"))
}

fn exact_f(cc: &mut Consts, x: &ExactNum) -> Result<Float, Box<dyn std::error::Error>> {
    let p = x.precision().ok_or("no precision")?;
    conv_to_mpfr(p, x, cc)
}

fn check(
    cc: &mut Consts,
    a: &ExactNum,
    b: &ExactNum,
    add: bool,
    tag: &str,
    fails: &mut Vec<String>,
) -> Result<(), Box<dyn std::error::Error>> {
    let (fa, fb) = (exact_f(cc, a)?, exact_f(cc, b)?);
    // Span of the pair is below `top gap + max(p) + 64`; 2^18 + 8192 + 128 bits is a safe upper bound.
    let prec = 1 << 19;
    let want = if add {
        Float::with_val(prec, &fa + &fb)
    } else {
        Float::with_val(prec, &fa - &fb)
    };
    let got = if add { a.add_full_prec(b) } else { a.sub_full_prec(b) };
    if got.is_nan() || got.is_inf() {
        fails.push(format!("{tag}: got {got:?}"));
        return Ok(());
    }
    if got.inexact() {
        fails.push(format!("{tag}: exact result flagged inexact"));
    }
    if want.is_zero() {
        // Every pair here has two non-zero operands, so a zero is an exact cancellation: +0 (MPFR's
        // round-to-nearest sign), never -0.
        if !got.is_zero() || got.is_negative() || want.is_sign_negative() {
            fails.push(format!(
                "{tag}: MPFR zero (negative={}), zenith {got:?} negative={}",
                want.is_sign_negative(),
                got.is_negative()
            ));
        }
        return Ok(());
    }
    let fg = exact_f(cc, &got)?;
    if fg != want {
        fails.push(format!("{tag}: value differs from MPFR"));
    }
    Ok(())
}

#[test]
fn add_sub_full_prec_match_exact_mpfr() -> Res {
    let mut cc = Consts::new()?;
    let mut rng = Lcg(0x05ee_d588);
    let (mut fails, mut n) = (Vec::new(), 0usize);
    for &p in PRECS {
        for gap in gaps(p) {
            for (na, nb) in [(false, false), (false, true), (true, false), (true, true)] {
                let a = operand(&mut rng, p, 100, na)?;
                let b = operand(&mut rng, p, 100 - gap, nb)?;
                for add in [true, false] {
                    n += 1;
                    let tag = format!("p={p} gap={gap} neg=({na},{nb}) add={add}");
                    check(&mut cc, &a, &b, add, &tag, &mut fails)?;
                    // Swapped order.
                    check(&mut cc, &b, &a, add, &format!("{tag} swapped"), &mut fails)?;
                }
            }
        }
    }
    assert!(n > 1000, "vacuous: {n} cases");
    assert!(
        fails.is_empty(),
        "{} failures:\n{}",
        fails.len(),
        fails.join("\n")
    );
    Ok(())
}

/// `a - a` and `a + (-a)` cancel to zero; `a` and `a` with its lowest bit toggled differ by one ulp.
#[test]
fn full_prec_cancellation_and_one_ulp_match_mpfr() -> Res {
    let mut cc = Consts::new()?;
    let mut rng = Lcg(0x0caf_e588);
    let (mut fails, mut n) = (Vec::new(), 0usize);
    for &p in PRECS {
        let seed = rng.0;
        let a = operand(&mut rng, p, -5_000, false)?;
        rng.0 = seed;
        let na = operand(&mut rng, p, -5_000, true)?;
        for (x, y, add, name) in [(&a, &a, false, "a-a"), (&a, &na, true, "a+(-a)")] {
            n += 1;
            check(&mut cc, x, y, add, &format!("p={p} {name}"), &mut fails)?;
        }
        // One ulp of `a` at p bits: a single bit at `a`'s lowest significant position.
        let tiny = operand(&mut rng, 1, -5_000 - (p as i64 - 1), false)?;
        for (x, y, add, name) in [
            (&a, &tiny, true, "a+ulp"),
            (&a, &tiny, false, "a-ulp"),
            (&tiny, &a, false, "ulp-a"),
        ] {
            n += 1;
            check(&mut cc, x, y, add, &format!("p={p} {name}"), &mut fails)?;
        }
    }
    assert!(n > 40, "vacuous: {n} cases");
    assert!(
        fails.is_empty(),
        "{} failures:\n{}",
        fails.len(),
        fails.join("\n")
    );
    Ok(())
}

/// Value of a finite zenith number built straight from its raw words (no string conversion, so a
/// `2^26`-bit mantissa stays cheap): `M * 2^(exponent - width)`.
fn from_raw(x: &ExactNum, prec: u32) -> Result<Float, Box<dyn std::error::Error>> {
    let rp = x.as_raw_parts();
    let bits = rp.words.len() * 64;
    let int = rug::Integer::from_digits(rp.words, rug::integer::Order::Lsf);
    let mut f = Float::with_val(prec, &int);
    f <<= isize::try_from(rp.exponent - i64::try_from(bits)?)?;
    if rp.negative {
        f = -f;
    }
    Ok(f)
}

/// Allocatable large span: `+-1 +- 2^-2^26` is finite, exact and equal to MPFR at `2^26 + 3` bits.
#[test]
fn full_prec_allocatable_large_span_matches_mpfr() -> Res {
    let k: i64 = 1 << 26;
    let prec = u32::try_from(k)? + 3;
    let mut rng = Lcg(0x0b16_5eed);
    let mut fails = Vec::new();
    let mut n = 0usize;
    for (na, nb) in [(false, false), (false, true), (true, false), (true, true)] {
        let a = operand(&mut rng, 1, 0, na)?;
        let b = operand(&mut rng, 1, -k, nb)?;
        let (fa, fb) = (from_raw(&a, 64)?, from_raw(&b, 64)?);
        for add in [true, false] {
            n += 1;
            let want = if add {
                Float::with_val(prec, &fa + &fb)
            } else {
                Float::with_val(prec, &fa - &fb)
            };
            let got = if add { a.add_full_prec(&b) } else { a.sub_full_prec(&b) };
            let tag = format!("span=2^26 neg=({na},{nb}) add={add}");
            if got.is_nan() || got.is_inf() || got.inexact() {
                fails.push(format!("{tag}: got {got:?}"));
                continue;
            }
            if from_raw(&got, prec)? != want {
                fails.push(format!("{tag}: value differs from MPFR"));
            }
        }
    }
    assert_eq!(n, 8, "case count");
    assert!(
        fails.is_empty(),
        "{} failures:\n{}",
        fails.len(),
        fails.join("\n")
    );
    Ok(())
}
