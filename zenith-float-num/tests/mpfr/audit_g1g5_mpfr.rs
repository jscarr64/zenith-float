//! Audit WRONG groups G1-G5 (main 6ce6c1ea) and EXTRA-1..3 against MPFR in the zenith range (shifted frame,
//! [`crate::mpfr::shifted`]), every rounding mode but `None`. `None` has no MPFR counterpart for these functions;
//! its fixed results (specials, overflow, underflow) are pinned in `tests/audit_g1g5.rs`.
//!
//! * G1 / G2 / G3 (EXTRA-1, EXTRA-2): Kelvin functions and `Ai'` are not in MPFR. `tests/contract/gen_g1g5_golden.py`
//!   (mpmath, two working precisions, guard check) writes each value as its round-to-odd image at `q = p + 100` bits
//!   (or as `far` with its sign when it is certainly past the zenith range). MPFR rounds that image to `p` bits in
//!   the zenith range here (`ref_sum` of one term, or `round_scaled`'s stand-in); a q-bit round-to-odd value rounds
//!   like the true value for every `p <= q - 2` in every mode.
//! * G4 / EXTRA-3, exhaustive at `p = 1..=8`: `bei(x) = x^2/4 - c` and `ber(x) = 1 - d` with `0 < c, d`.
//!   `x = m 2^(t-p)` has `x^2/4 = m^2 2^(2t-2p-2)`, a `2p`-bit value, so the distance from it to any `(p+1)`-bit
//!   rounding boundary is 0 or at least `2^(2t-2p-2)`, while `c <= x^6/2304 < 2^(6t-11)` is far smaller for
//!   `t <= -(p/2) - 33`. Any positive `c' < 2^(2t-2p-2)` therefore rounds the same: the reference is
//!   `ref_sum(x^2/4, -2^(2t-2p-66))`. Likewise `d < x^4/64 < 2^(-2p-128)` and `1` is exact, so `ber` is
//!   `ref_sum(1, -2^(-2p-200))`. The subnormal band and the exact midpoint `x^2/4 = min_positive(p)/2` are included.
//! * G5, exhaustive at `p = 1..=6`: `mpfr_pow` (C99 F.9.4.4) for every pair from the specials and the p-bit values
//!   at small exponents in which one operand is NaN, a signed zero, `+-1` or `1 +- ulp`.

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

/// G1, G2, G3 (EXTRA-1, EXTRA-2): every golden row in every mode but `None`.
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
        let q = u32::try_from(p)?;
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
            if rm == RoundingMode::None {
                // MODE-SUBSET mode-specific: no MPFR rnd_t for None
                continue;
            }
            let got = eval(f, &args, p, rm, &mut cc)?;
            let want = if *kind == "far" {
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
            };
            sh::check(&got, &want, true, &format!("{id} {f} p={p} {rm:?} {line}"))?;
            n += 1;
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
                Term {
                    m: Integer::from(-1),
                    k: k2 - 64,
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
                    if rm == RoundingMode::None {
                        // MODE-SUBSET mode-specific: no MPFR rnd_t for None
                        continue;
                    }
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
    // sum over p of 2^(p-1) mantissas x (4 + subnormal-band tops) x 2 signs x the 6 MPFR-directed modes x 2 functions
    let want: usize = (1..=8usize)
        .map(|p| {
            let band = (-3..=p as i64 + 3)
                .filter(|j| (EXPONENT_MIN - p as i64 + j + 2) % 2 == 0)
                .count();
            (1usize << (p - 1)) * (4 + band) * 24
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
                    if rm == RoundingMode::None {
                        // MODE-SUBSET mode-specific: no MPFR rnd_t for None
                        continue;
                    }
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
