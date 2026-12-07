//! Audit WRONG groups G1-G5 (main 6ce6c1ea) and EXTRA-1..3 against MPFR in the zenith range (shifted frame,
//! [`crate::mpfr::shifted`]), every rounding mode. `RoundingMode::None` has no MPFR rounding mode; its reference is
//! MPFR toward zero at the storage width `rp(p, 64)` (the team's strict None oracle: `ref_sum` / `round_scaled` map
//! `None` there), except in the `pow` tests, where `None` is pinned in `tests/audit_g1g5.rs` (exact 1).
//!
//! Reference values: `tests/contract/g1g5_golden.tsv`, written by `tests/contract/gen_g1g5_golden.py` with the pinned
//! oracle env `~/team-env/oracle-2026-10-30` (Python 3.12.14, mpmath 1.3.0, gmpy2 2.3.2), run under poprun (see the
//! script's docstring; never a bare `python3`). MPFR is the system MPFR that `rug` links (`gmp-mpfr-sys`).
//!
//! * G1 / G2 / G3 (EXTRA-1, EXTRA-2): Kelvin functions and `Ai'` are not in MPFR. The generator (mpmath, two working
//!   precisions, guard check) writes each value as its round-to-odd image at `q = p + 100` bits (or as `far` with its
//!   sign when it is certainly past the zenith range). MPFR rounds that image to `p` bits in the zenith range here
//!   (`ref_sum` of one term, or `round_scaled`'s stand-in); a q-bit round-to-odd value rounds like the true value for
//!   every `p <= q - 2` (and every storage width `rp(p, 64) <= p + 63`) in every mode.
//! * G4 / EXTRA-3, exhaustive at `p = 1..=8`: `bei(x) = x^2/4 - c` and `ber(x) = 1 - d` with `0 < c, d`.
//!   `x = m 2^(t-p)` has `x^2/4 = m^2 2^(2t-2p-2)`, a `2p`-bit value, so the distance from it to any `(p+1)`-bit
//!   rounding boundary is 0 or at least `2^(2t-2p-2)`, while `c <= x^6/2304 < 2^(6t-11)` is far smaller for
//!   `t <= -(p/2) - 33`. Any positive `c' < 2^(2t-2p-2)` therefore rounds the same: the reference is
//!   `ref_sum(x^2/4, -2^(2t-2p-66))`. Likewise `d < x^4/64 < 2^(-2p-128)` and `1` is exact, so `ber` is
//!   `ref_sum(1, -2^(-2p-200))`. The subnormal band and the exact midpoint `x^2/4 = min_positive(p)/2` are included.
//!   For `None` the same holds at the storage width (`c'` stays below its grid step).
//! * G5, exhaustive at `p = 1..=6`: `mpfr_pow` (C99 F.9.4.4) for every pair from the specials and the p-bit values
//!   at small exponents in which one operand is NaN, a signed zero, `+-1` or `1 +- ulp`; and `powi` / `powsi` against
//!   `mpfr_pow_ui` / `mpfr_pow_si` (`x^0 = 1` for every `x`, NaN included).

use crate::mpfr::common::mpfr_reference_with;
use crate::mpfr::retry_budget::{round_of, ternary};
use crate::mpfr::shifted::{self as sh, Term};
use rug::ops::{AssignRound, Pow};
use rug::{Float, Integer};
use zenith_float_num::{
    Consts, ExactNum, RawKind, RawParts, RoundingMode, Sign, EXPONENT_MAX, EXPONENT_MIN, INF_NEG,
    INF_POS,
};

type Res<T> = Result<T, Box<dyn std::error::Error>>;

const GOLDEN: &str = include_str!("../contract/g1g5_golden.tsv");

const MODES: [RoundingMode; 7] = [
    RoundingMode::ToEven,
    RoundingMode::ToOdd,
    RoundingMode::Up,
    RoundingMode::Down,
    RoundingMode::ToZero,
    RoundingMode::FromZero,
    RoundingMode::None,
];

fn hex_to_words(h: &str) -> Result<Vec<u64>, String> {
    let h = h.trim_start_matches('0');
    let bytes = h.as_bytes();
    let mut words = Vec::new();
    let mut end = bytes.len();
    while end > 0 {
        let start = end.saturating_sub(16);
        let s = bytes
            .get(start..end)
            .and_then(|b| std::str::from_utf8(b).ok())
            .ok_or_else(|| format!("bad hex {h}"))?;
        words.push(u64::from_str_radix(s, 16).map_err(|e| format!("{h}: {e}"))?);
        end = start;
    }
    Ok(words)
}

fn shl_words(words: &mut Vec<u64>, s: usize) {
    let (ws, bs) = (s / 64, (s % 64) as u32);
    if bs > 0 {
        let mut carry = 0u64;
        for w in words.iter_mut() {
            let next = *w >> (64 - bs);
            *w = (*w << bs) | carry;
            carry = next;
        }
        if carry != 0 {
            words.push(carry);
        }
    }
    for _ in 0..ws {
        words.insert(0, 0);
    }
}

/// `0`, `-0`, `inf`, `-inf`, `nan`, `maxv:P`, `minpos:P`, `minnorm:P`, or `[-]<hex>p<exp2>`.
fn parse_real(t: &str) -> Result<ExactNum, String> {
    let (neg, body) = match t.strip_prefix('-') {
        Some(b) => (true, b),
        None => (false, t),
    };
    let mut v = if body == "0" {
        ExactNum::from_word(0, 64)
    } else if body == "inf" {
        INF_POS
    } else if body == "nan" {
        return Ok(ExactNum::nan(None));
    } else if let Some(p) = body.strip_prefix("maxv:") {
        ExactNum::max_value(p.parse::<usize>().map_err(|e| e.to_string())?)
    } else if let Some(p) = body.strip_prefix("minpos:") {
        ExactNum::min_positive(p.parse::<usize>().map_err(|e| e.to_string())?)
    } else if let Some(p) = body.strip_prefix("minnorm:") {
        ExactNum::min_positive_normal(p.parse::<usize>().map_err(|e| e.to_string())?)
    } else {
        let (hex, e) = body
            .split_once('p')
            .ok_or_else(|| format!("bad real {t}"))?;
        let e2: i64 = e.parse().map_err(|x| format!("{t}: {x}"))?;
        let mut words = hex_to_words(hex)?;
        let bits = words.len() * 64 - words.last().map_or(0, |w| w.leading_zeros() as usize);
        let width = words.len() * 64;
        // Normalize so that the top mantissa bit is set; exponent is in `0.1m` form.
        shl_words(&mut words, width - bits);
        let n = i64::try_from(bits).map_err(|e| e.to_string())?;
        let parts = RawParts {
            kind: RawKind::Finite,
            words: &words,
            precision: words.len() * 64,
            negative: false,
            exponent: e2 + n,
            inexact: false,
            op_inexact: false,
        };
        ExactNum::from_raw_parts(&parts).map_err(|e| format!("{t}: {e:?}"))?
    };
    if neg {
        v.set_sign(Sign::Neg);
    }
    Ok(v)
}

/// The frame term of a `[-]<hex>p<e>` token.
fn term(t: &str) -> Res<Term> {
    let (neg, body) = match t.strip_prefix('-') {
        Some(b) => (true, b),
        None => (false, t),
    };
    let (h, e) = body.split_once('p').ok_or("bad token")?;
    let m = Integer::from_str_radix(h, 16)?;
    Ok(Term {
        m: if neg { -m } else { m },
        k: i128::from(e.parse::<i64>()?),
    })
}

fn eval(f: &str, args: &[ExactNum], p: usize, rm: RoundingMode, cc: &mut Consts) -> Res<ExactNum> {
    let x = args.first().ok_or("no x")?;
    let nu = || args.get(1).ok_or("no nu");
    Ok(if f.ends_with("ber_nu") {
        x.kelvin_ber_nu(nu()?, p, rm, cc)
    } else if f.ends_with("bei_nu") {
        x.kelvin_bei_nu(nu()?, p, rm, cc)
    } else if f.ends_with("kelvin_ber") {
        x.kelvin_ber(p, rm, cc)
    } else if f.ends_with("kelvin_bei") {
        x.kelvin_bei(p, rm, cc)
    } else if f.ends_with("ai_prime") {
        x.ai_prime(p, rm, cc)
    } else if f.ends_with(".ai") {
        x.ai(p, rm, cc)
    } else {
        return Err(format!("unknown fn {f}").into());
    })
}

/// The MPFR-rounded reference of one golden row in `rm` (`None`: toward zero at the storage width).
fn golden_want(
    f: &str,
    p: usize,
    kind: &str,
    neg: bool,
    mant: &str,
    exp: &str,
    rm: RoundingMode,
) -> Res<sh::Want> {
    let q = u32::try_from(p)?;
    Ok(if kind == "far" {
        // certainly past the range: Kelvin rows overflow, Airy rows underflow
        let e_est = if f.contains("kelvin") || f.contains("_nu") {
            i128::from(EXPONENT_MAX) + 100
        } else {
            i128::from(EXPONENT_MIN) - i128::from(q) - 100
        };
        sh::round_scaled(q, rm, e_est, neg, 0, |_, _| 0)?
    } else {
        let t = term(&format!("{}{mant}p{exp}", if neg { "-" } else { "" }))?;
        sh::ref_sum(&[t], q, rm)?
    })
}

/// NONE-GAP F-B shape of a `None` overflow: `+-Inf` (today) or `+-max_value(rp(p, 64))` (Jeff's ruling, ZF-M27), with
/// the reference sign; never NaN, never another finite value.
fn none_overflow_shape(got: &ExactNum, neg: bool, p: usize, info: &str) -> Res<()> {
    let storage = p.div_ceil(64) * 64;
    let mut max = ExactNum::max_value(storage);
    if neg {
        max.set_sign(Sign::Neg);
    }
    let ok = got.is_negative() == neg && (got.is_inf() || got.compare(&max) == Some(0));
    if ok {
        Ok(())
    } else {
        Err(format!("{info} None: NONE-GAP F-B overflow must be +-Inf or +-MAX with the reference sign, got {got:?}").into())
    }
}

/// `true` when the reference `want` is `+-max_value(rp(p, 64))`, inexact: checked by `sh::check` itself.
fn is_storage_max(want: &sh::Want, neg: bool, p: usize) -> bool {
    let mut max = ExactNum::max_value(p.div_ceil(64) * 64);
    if neg {
        max.set_sign(Sign::Neg);
    }
    max.set_inexact(true);
    std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| {
        sh::check(&max, want, true, "storage max")
    }))
    .is_ok_and(|r| r.is_ok())
}

/// G1, G2, G3 (EXTRA-1, EXTRA-2): every golden row below 2^16 bits in every mode, `None` included.
#[test]
fn g1_g2_g3_against_mpfr_rounded_references() -> Res<()> {
    let mut cc = Consts::new()?;
    let mut n = 0usize;
    let mut groups = [0usize; 3];
    for line in GOLDEN
        .lines()
        .filter(|l| !l.starts_with('#') && !l.is_empty())
    {
        let c: Vec<&str> = line.split('\t').collect();
        let [id, f, p, args, kind, sign, mant, exp] = c.as_slice() else {
            return Err(format!("bad golden row {line}").into());
        };
        let p: usize = p.parse()?;
        if p >= 1 << 16 {
            // g1g5_high_precision_rows_against_mpfr
            continue;
        }
        let args: Vec<ExactNum> = args.split(' ').map(parse_real).collect::<Result<_, _>>()?;
        let neg = *sign == "-";
        let slot = if f.contains("_nu") {
            0
        } else if f.contains("ai") {
            1
        } else {
            2
        };
        if let Some(g) = groups.get_mut(slot) {
            *g += 1;
        }
        for rm in MODES {
            let got = eval(f, &args, p, rm, &mut cc)?;
            n += 1;
            if *kind == "far" && slot != 1 && rm == RoundingMode::None {
                // NONE-GAP F-B: a None overflow gives +-Inf library-wide (exp, cosh, pow, div, ...: see
                // tools/test_rounding_mode_matrices.sh); Jeff ruled +-MAX at the storage width, queued for ZF-M27.
                // Not pinned either way: the sign is checked, and the value is +-Inf or +-max_value(rp(p, 64)).
                none_overflow_shape(&got, neg, p, &format!("{id} {f} p={p} {line}"))?;
                continue;
            }
            let want = golden_want(f, p, kind, neg, mant, exp, rm)?;
            if rm == RoundingMode::None
                && slot != 1
                && got.is_inf()
                && is_storage_max(&want, neg, p)
            {
                // NONE-GAP F-B: the strict None reference saturates at +-max_value(rp(p, 64)) (a value in
                // [max, 2^EXPONENT_MAX) whose p-bit rounding overflows); the library's None gives +-Inf there, the
                // library-wide None overflow (Jeff ruled +-MAX, queued for ZF-M27). Sign checked, value not pinned.
                none_overflow_shape(&got, neg, p, &format!("{id} {f} p={p} {line}"))?;
                continue;
            }
            sh::check(&got, &want, true, &format!("{id} {f} p={p} {rm:?} {line}"))?;
        }
    }
    let [g1, g2, g3] = groups;
    assert!(
        g1 >= 400 && g2 >= 100 && g3 >= 400,
        "golden rows per group {groups:?}"
    );
    assert!(n > 0, "no rows");
    Ok(())
}

/// Review finding 1 and the p-cap boundary, all 7 modes: `p = 2^16 + 1` below `T_old` (2^61, 1.5 2^61, one 64-bit
/// ulp below `T_old`: `NaN(PrecisionRetryExhausted)` at 419aa69e, served by the 10.61 path again) and `p = 2^16` in
/// `[T_old, thr)` (the expansion). One thread per (row, mode): each 65537-bit value takes seconds.
#[test]
fn g1g5_high_precision_rows_against_mpfr() -> Res<()> {
    let mut rows = Vec::new();
    for line in GOLDEN
        .lines()
        .filter(|l| !l.starts_with('#') && !l.is_empty())
    {
        let c: Vec<&str> = line.split('\t').collect();
        if let [id, f, p, args, kind, sign, mant, exp] = c.as_slice() {
            let p: usize = p.parse()?;
            if p >= 1 << 16 {
                rows.push((*id, *f, p, *args, *kind, *sign == "-", *mant, *exp));
            }
        }
    }
    assert_eq!(rows.len(), 8, "high-precision golden rows");
    let jobs: Vec<_> = rows
        .iter()
        .flat_map(|r| MODES.iter().map(move |rm| (r, *rm)))
        .collect();
    let fails: Vec<String> = std::thread::scope(|sc| {
        let hs: Vec<_> = jobs
            .iter()
            .map(|((id, f, p, args, kind, neg, mant, exp), rm)| {
                sc.spawn(move || -> Result<(), String> {
                    let mut cc = Consts::new().map_err(|e| format!("{e:?}"))?;
                    let args: Vec<ExactNum> = args
                        .split(' ')
                        .map(parse_real)
                        .collect::<Result<_, _>>()
                        .map_err(|e| e.to_string())?;
                    let got = eval(f, &args, *p, *rm, &mut cc).map_err(|e| e.to_string())?;
                    let want = golden_want(f, *p, kind, *neg, mant, exp, *rm)
                        .map_err(|e| e.to_string())?;
                    let info = format!("{id} {f} p={p} {rm:?}");
                    std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| {
                        sh::check(&got, &want, true, &info)
                    }))
                    .map_err(|_| format!("{info}: mismatch (see panic above)"))?
                    .map_err(|e| format!("{info}: {e}"))
                })
            })
            .collect();
        hs.into_iter()
            .filter_map(|h| match h.join() {
                Ok(Ok(())) => None,
                Ok(Err(e)) => Some(e),
                Err(_) => Some("thread panicked".to_string()),
            })
            .collect()
    });
    assert!(
        fails.is_empty(),
        "{} of {} wrong:\n{}",
        fails.len(),
        jobs.len(),
        fails.join("\n")
    );
    Ok(())
}

/// `x = m 2^(t-p)` for every p-bit `m` and the top exponents `t` given.
fn tiny_points(p: usize) -> Vec<(u64, i64)> {
    let pi = p as i64;
    let mut tops: Vec<i64> = vec![-(pi / 2) - 33, -(pi / 2) - 34, -100, -1000];
    // the subnormal band: 2t - 2 = EXPONENT_MIN - p + j
    for j in -3..=pi + 3 {
        let twice = EXPONENT_MIN - pi + j + 2;
        if twice % 2 == 0 {
            tops.push(twice / 2);
        }
    }
    let mut out = Vec::new();
    for t in tops {
        for m in (1u64 << (p - 1))..(1u64 << p) {
            out.push((m, t));
        }
    }
    out
}

/// G4 and EXTRA-3, exhaustive at `p = 1..=8`, both signs of `x`.
#[test]
fn g4_bei_ber_tiny_exhaustive_small_p() -> Res<()> {
    let mut cc = Consts::new()?;
    let mut n = 0usize;
    for p in 1..=8usize {
        let q = u32::try_from(p)?;
        let pi = p as i64;
        for (m, t) in tiny_points(p) {
            let x = ExactNum::from_word(m, 64).ldexp(t - pi, 64, RoundingMode::None);
            let k2 = 2 * i128::from(t - pi) - 2;
            let bei_terms = [
                Term {
                    m: Integer::from(m) * Integer::from(m),
                    k: k2,
                },
                // The sticky term sits below the 64-bit storage grid (`None` rounds at rp(p, 64) = 64 here): at
                // `k2 - 64` it made `x^2/4 - 2^(k2-64)` exactly representable at 64 bits, so the oracle claimed
                // exact where bei(x) is not. The true correction `x^6/2304` is near 2^(k2-141) or smaller here, also far
                // below that grid, so any positive sticky below the grid decides the same rounding and flag.
                Term {
                    m: Integer::from(-1),
                    k: k2 - 192,
                },
            ];
            let ber_terms = [
                Term::new(1, 0, false),
                Term {
                    m: Integer::from(-1),
                    k: -2 * i128::from(q) - 200,
                },
            ];
            let xn = x.neg_ref();
            for (neg, xv) in [(false, &x), (true, &xn)] {
                for rm in MODES {
                    let info = format!(
                        "p={p} x={}{m}*2^{} {rm:?}",
                        if neg { "-" } else { "" },
                        t - pi
                    );
                    sh::check(
                        &xv.kelvin_bei(p, rm, &mut cc),
                        &sh::ref_sum(&bei_terms, q, rm)?,
                        true,
                        &format!("bei {info}"),
                    )?;
                    sh::check(
                        &xv.kelvin_ber(p, rm, &mut cc),
                        &sh::ref_sum(&ber_terms, q, rm)?,
                        true,
                        &format!("ber {info}"),
                    )?;
                    n += 2;
                }
            }
        }
    }
    // sum over p of 2^(p-1) mantissas x (4 + subnormal-band tops) x 2 signs x 7 modes x 2 functions
    let want: usize = (1..=8usize)
        .map(|p| {
            let band = (-3..=p as i64 + 3)
                .filter(|j| (EXPONENT_MIN - p as i64 + j + 2) % 2 == 0)
                .count();
            (1usize << (p - 1)) * (4 + band) * 28
        })
        .sum();
    assert_eq!(n, want, "checked {n}");
    Ok(())
}

/// G4 at the tiers: a few `x` per tier, including the domain edge and the subnormal band.
#[test]
fn g4_bei_ber_tiny_tiers() -> Res<()> {
    let mut cc = Consts::new()?;
    for p in [31usize, 32, 33, 53, 63, 64, 65, 113, 127, 128, 129, 256, 1024, 2048, 4096, 8192] {
        let q = u32::try_from(p)?;
        let pi = p as i64;
        let ms: [u64; 3] = [1, 3, 0xb504f333f9de6485];
        for top in [
            -(pi / 2) - 33,
            -(pi / 2) - 100,
            (EXPONENT_MIN - pi) / 2,
            (EXPONENT_MIN - pi) / 2 + 3,
        ] {
            for m in ms {
                let bits = 64 - i64::from(m.leading_zeros());
                let e = top - bits;
                let x = ExactNum::from_word(m, 64).ldexp(e, 64, RoundingMode::None);
                let k2 = 2 * i128::from(e) - 2;
                let bei_terms = [
                    Term {
                        m: Integer::from(m) * Integer::from(m),
                        k: k2,
                    },
                    Term {
                        m: Integer::from(-1),
                        k: k2 - 2 * i128::from(q) - 64,
                    },
                ];
                let ber_terms = [
                    Term::new(1, 0, false),
                    Term {
                        m: Integer::from(-1),
                        k: -2 * i128::from(q) - 200,
                    },
                ];
                for rm in MODES {
                    let info = format!("p={p} x={m}*2^{e} {rm:?}");
                    sh::check(
                        &x.kelvin_bei(p, rm, &mut cc),
                        &sh::ref_sum(&bei_terms, q, rm)?,
                        true,
                        &format!("bei {info}"),
                    )?;
                    sh::check(
                        &x.kelvin_ber(p, rm, &mut cc),
                        &sh::ref_sum(&ber_terms, q, rm)?,
                        true,
                        &format!("ber {info}"),
                    )?;
                }
            }
        }
    }
    Ok(())
}

/// The p-bit values at small exponents and the specials, as zenith numbers and MPFR values.
fn pow_operands(p: usize) -> Res<Vec<(String, ExactNum, Float)>> {
    let q = p as u32;
    let mut v: Vec<(String, ExactNum, Float)> = vec![
        (
            "NaN".into(),
            ExactNum::nan(None),
            Float::with_val(q, rug::float::Special::Nan),
        ),
        (
            "+inf".into(),
            INF_POS,
            Float::with_val(q, rug::float::Special::Infinity),
        ),
        (
            "-inf".into(),
            INF_NEG,
            Float::with_val(q, rug::float::Special::NegInfinity),
        ),
        (
            "+0".into(),
            ExactNum::from_word(0, 64),
            Float::with_val(q, rug::float::Special::Zero),
        ),
    ];
    let mut nz = ExactNum::from_word(0, 64);
    nz.set_sign(Sign::Neg);
    v.push((
        "-0".into(),
        nz,
        Float::with_val(q, rug::float::Special::NegZero),
    ));
    for m in (1u64 << (p - 1))..(1u64 << p) {
        for e in -2i64..=2 {
            let k = e - p as i64 + 1;
            let z = ExactNum::from_word(m, 64).ldexp(k, 64, RoundingMode::None);
            let f = Float::with_val(q, m) << i32::try_from(k)?;
            let (nz, nf) = (z.neg_ref(), Float::with_val(q, -&f));
            v.push((format!("{m}p{k}"), z, f));
            v.push((format!("-{m}p{k}"), nz, nf));
        }
    }
    Ok(v)
}

fn special_operand(z: &ExactNum, p: usize) -> bool {
    if z.is_nan() || z.is_zero() {
        return true;
    }
    if z.is_inf() {
        return false;
    }
    let one = ExactNum::from_word(1, 64);
    let ulp = ExactNum::from_word(1, 64).ldexp(-(p as i64), 64, RoundingMode::None);
    let up = ExactNum::add_ref(
        &one,
        &ulp.ldexp_ref(1, 64, RoundingMode::None),
        64,
        RoundingMode::None,
    );
    let dn = ExactNum::sub_ref(&one, &ulp, 64, RoundingMode::None);
    let a = z.abs_ref();
    a == one || a == up || a == dn
}

/// G5, exhaustive at `p = 1..=6` against `mpfr_pow`.
#[test]
fn g5_pow_exhaustive_small_p() -> Res<()> {
    let mut cc = Consts::new()?;
    let mut n = 0usize;
    for p in 1..=6usize {
        let q = p as u32;
        let ops = pow_operands(p)?;
        for (xl, x, fx) in &ops {
            for (yl, y, fy) in &ops {
                if !(special_operand(x, p) || special_operand(y, p)) {
                    continue;
                }
                for rm in MODES {
                    if rm == RoundingMode::None {
                        // MODE-SUBSET mode-specific: no MPFR rnd_t for None
                        continue;
                    }
                    let got = x.pow(y, p, rm, &mut cc);
                    let (v, inexact) = mpfr_reference_with(q, rm, |r, rnd| {
                        ternary(r.assign_round(fx.pow(fy), round_of(rnd)))
                    })?;
                    let want = sh::Want {
                        v,
                        inexact,
                        shift: 0,
                    };
                    sh::check(&got, &want, true, &format!("pow({xl}, {yl}) p={p} {rm:?}"))?;
                    n += 1;
                }
            }
        }
    }
    assert!(n > 10_000, "checked {n}");
    Ok(())
}

/// Review finding 3: `powi(x, n)` / `powsi(x, n)` against `mpfr_pow_ui` / `mpfr_pow_si` at `p = 1..=6` for every
/// operand of the `pow` grid with `n = 0` (`x^0 = 1` for every `x`, NaN included) and, for the special operands,
/// `n` in `{1, 2, 3, -1, -2}`. Every mode but `None` (pinned as exact 1 for `n = 0` in `tests/audit_g1g5.rs`).
#[test]
fn g5_powi_powsi_against_mpfr_pow_ui_si() -> Res<()> {
    let mut n_checked = 0usize;
    let mut zero_nan = 0usize;
    for p in 1..=6usize {
        let q = p as u32;
        for (xl, x, fx) in &pow_operands(p)? {
            let ns: &[i32] =
                if special_operand(x, p) || x.is_inf() { &[0, 1, 2, 3, -1, -2] } else { &[0] };
            for &n in ns {
                for rm in MODES {
                    if rm == RoundingMode::None {
                        // MODE-SUBSET mode-specific: no MPFR rnd_t for None
                        continue;
                    }
                    let (v, inexact) = mpfr_reference_with(q, rm, |r, rnd| {
                        ternary(r.assign_round(fx.pow(n), round_of(rnd)))
                    })?;
                    let want = sh::Want {
                        v,
                        inexact,
                        shift: 0,
                    };
                    let got = x.powsi(i64::from(n), p, rm);
                    sh::check(&got, &want, true, &format!("powsi({xl}, {n}) p={p} {rm:?}"))?;
                    if let Ok(u) = u32::try_from(n) {
                        let (v, inexact) = mpfr_reference_with(q, rm, |r, rnd| {
                            ternary(r.assign_round(fx.pow(u), round_of(rnd)))
                        })?;
                        let want = sh::Want {
                            v,
                            inexact,
                            shift: 0,
                        };
                        let got = x.powi(u as usize, p, rm);
                        sh::check(&got, &want, true, &format!("powi({xl}, {u}) p={p} {rm:?}"))?;
                    }
                    if n == 0 && x.is_nan() {
                        zero_nan += 1;
                    }
                    n_checked += 1;
                }
            }
        }
    }
    assert_eq!(zero_nan, 6 * 6, "NaN^0 cells");
    assert!(n_checked > 1000, "checked {n_checked}");
    Ok(())
}
