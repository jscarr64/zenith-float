//! G1 (audit WRONG, PR #58 review, offered by Cassie): `kelvin_ber_nu` / `kelvin_bei_nu` at `x < 0` must
//! bracket the true value in the directed modes at word-aligned precisions, where the old code swapped Up
//! and Down. The reference is computed at `|x|` (no reflection code path) at 320 bits ToEven and then
//! negated for odd `nu`: `f_nu(-x) = (-1)^nu f_nu(x)` for integer `nu` (DLMF 10.61.6).
//! Grid: every mantissa `m = 1..=255` at three binades, `nu` in {0, ±1, 2, ±3}, `p` in
//! {63, 64, 65, 127, 128, 129}. Asserted for each inexact result: `Down <= ref <= Up`, and `ToZero` /
//! `FromZero` equal the directed result on the matching side of zero.
use zenith_float_num::{Consts, ExactNum, RoundingMode as R};

fn num(m: u64, k: i64) -> ExactNum {
    ExactNum::from_word(m, 64).ldexp(k, 64, R::None)
}
fn le(a: &ExactNum, b: &ExactNum) -> bool {
    a.compare(b).is_some_and(|c| c <= 0)
}
fn same(a: &ExactNum, b: &ExactNum) -> bool {
    a.compare(b) == Some(0) && a.is_negative() == b.is_negative()
}
type F = fn(&ExactNum, &ExactNum, usize, R, &mut Consts) -> ExactNum;
fn ber_nu(x: &ExactNum, n: &ExactNum, p: usize, rm: R, cc: &mut Consts) -> ExactNum {
    x.kelvin_ber_nu(n, p, rm, cc)
}
fn bei_nu(x: &ExactNum, n: &ExactNum, p: usize, rm: R, cc: &mut Consts) -> ExactNum {
    x.kelvin_bei_nu(n, p, rm, cc)
}

/// One quarter of the mantissas (`m % 4 == part`). Sequential in one test this binary was
/// 31.8 s in the release gate (logs4, ee9c19d0) and did not finish in the 90 min debug step;
/// split, the gate's RUST_TEST_THREADS=4 run the parts in parallel. Every case still runs.
fn g1_negative_x_directed_modes_enclose_the_reflected_value(part: u64) -> Result<(), String> {
    let mut cc = Consts::new().map_err(|e| format!("Consts: {e:?}"))?;
    let mut fails: Vec<String> = Vec::new();
    let mut checked = 0usize;
    for m in (1u64..=255).filter(|m| m % 4 == part) {
        for k in [-10i64, -7, -5] {
            let ax = num(m, k);
            let x = ax.neg_ref();
            for nu_i in [0i8, 1, -1, 2, 3, -3] {
                let nu = ExactNum::from_i8(nu_i, 64);
                for (fname, f) in [("ber", ber_nu as F), ("bei", bei_nu as F)] {
                    let rpos = f(&ax, &nu, 320, R::ToEven, &mut cc);
                    let r = if nu_i % 2 != 0 { rpos.neg_ref() } else { rpos };
                    if r.is_nan() || r.is_zero() {
                        return Err(format!("{fname} nu={nu_i} |x|={m}p{k}: reference {r:?}"));
                    }
                    for p in [63usize, 64, 65, 127, 128, 129] {
                        let dn = f(&x, &nu, p, R::Down, &mut cc);
                        let up = f(&x, &nu, p, R::Up, &mut cc);
                        let tz = f(&x, &nu, p, R::ToZero, &mut cc);
                        let fz = f(&x, &nu, p, R::FromZero, &mut cc);
                        checked += 1;
                        let (want_tz, want_fz) =
                            if r.is_negative() { (&up, &dn) } else { (&dn, &up) };
                        let ok =
                            le(&dn, &r) && le(&r, &up) && same(&tz, want_tz) && same(&fz, want_fz);
                        if !ok && fails.len() < 12 {
                            fails.push(format!(
                                "{fname} nu={nu_i} x=-{m}p{k} p={p}: down={dn} ref={r} up={up} tozero={tz} fromzero={fz}"
                            ));
                        } else if !ok {
                            fails.push(String::new());
                        }
                    }
                }
            }
        }
    }
    let want = [63usize, 64, 64, 64][usize::try_from(part).unwrap_or(0)] * 3 * 6 * 2 * 6;
    if checked != want {
        return Err(format!("part {part} checked {checked} cases, want {want}"));
    }
    if fails.is_empty() {
        println!("g1 enclosure part {part}: {checked} (x, nu, f, p) cases, 0 failures");
        Ok(())
    } else {
        Err(format!(
            "{} of {checked} cases fail:\n{}",
            fails.len(),
            fails
                .iter()
                .filter(|s| !s.is_empty())
                .map(String::as_str)
                .collect::<Vec<_>>()
                .join("\n")
        ))
    }
}

#[test]
fn g1_negative_x_directed_modes_enclose_the_reflected_value_0() -> Result<(), String> {
    g1_negative_x_directed_modes_enclose_the_reflected_value(0)
}

#[test]
fn g1_negative_x_directed_modes_enclose_the_reflected_value_1() -> Result<(), String> {
    g1_negative_x_directed_modes_enclose_the_reflected_value(1)
}

#[test]
fn g1_negative_x_directed_modes_enclose_the_reflected_value_2() -> Result<(), String> {
    g1_negative_x_directed_modes_enclose_the_reflected_value(2)
}

#[test]
fn g1_negative_x_directed_modes_enclose_the_reflected_value_3() -> Result<(), String> {
    g1_negative_x_directed_modes_enclose_the_reflected_value(3)
}
