//! Audit WRONG groups G1-G5 at main 6ce6c1ea (`WRONG-TRIAGE-6ce6c1ea.md` §2, bin (a)), plus three fixes found
//! beyond the audit rows (EXTRA-1..3). The full edge list is the PR description's table; in short:
//!
//! * G1 `kelvin_ber_nu` / `kelvin_bei_nu` at `x < 0`: `f_nu(-x) = (-1)^nu f_nu(x)` (DLMF 10.61.5), so for odd `nu`
//!   the result is `-f_nu(x)` rounded in the mirrored mode (Up and Down swap). Checked as an identity, bit for bit
//!   with the inexact flag, exhaustively at `p = 1..=6` and on the audit rows.
//! * G2 `ai_prime` certain underflow for large `x > 0`: `Ai'(x) < 0`, so the result is `-0` (Up, ToZero, nearest,
//!   None) or `-min_positive(p)` (Down, FromZero), inexact. `ai` keeps `+0` / `+min_positive(p)`. EXTRA-2: the NaN
//!   (`PrecisionRetryExhausted`) window for `x` in about `(2^41.5, 2^42.39)` gives the same underflow.
//! * G3 `kelvin_ber` / `kelvin_bei` certain overflow: C99 7.12.1 overflow for the mode and the sign, inexact
//!   (`+-max_value(p)` toward zero, `+-Inf` otherwise). The sign is checked against MPFR-rounded references in
//!   `tests/mpfr/audit_g1g5_mpfr.rs`; here the pattern across modes is pinned.
//! * G4 `kelvin_bei` tiny `x`: `bei(x) = x^2/4 (1 - e)` with `0 < e <= x^4/576`; deep underflow gives `+0` /
//!   `+min_positive(p)`, an exactly representable `x^2/4` gives itself (Up, FromZero, nearest, None) or the value
//!   below it (Down, ToZero). EXTRA-3: `kelvin_ber` tiny `x` is `1 - d` with `0 < d`: `1` (inexact) or the value
//!   below `1` (Down, ToZero).
//! * G5 `pow(+1, y) = 1` and `pow(x, +-0) = 1` for every `x`, `y` (NaN included; C99 F.9.4.4), exact.
//!
//! Constant results are also checked at the former 32-bit precision limit (`2^32 - 1`, `2^32`, `2^32 + 1` bits,
//! about 512 MiB per value, one value at a time). Values against MPFR (shifted frame) and the exhaustive `pow` grid
//! live in `tests/mpfr/audit_g1g5_mpfr.rs`.

use std::ops::Neg;
use zenith_float_num::{Consts, ExactNum, RawKind, RawParts, RoundingMode, Sign, INF_NEG, INF_POS};

const ROWS: &str = include_str!("contract/g1g5_rows.tsv");

const MODES: [RoundingMode; 7] = [
    RoundingMode::ToEven,
    RoundingMode::ToOdd,
    RoundingMode::Up,
    RoundingMode::Down,
    RoundingMode::ToZero,
    RoundingMode::FromZero,
    RoundingMode::None,
];

const TIERS: [usize; 19] = [
    1, 2, 8, 31, 32, 33, 53, 63, 64, 65, 113, 127, 128, 129, 256, 1024, 2048, 4096, 8192,
];

const LIMIT_TIERS: [usize; 3] = [(1 << 32) - 1, 1 << 32, (1 << 32) + 1];

fn cc() -> Result<Consts, String> {
    Consts::new().map_err(|e| format!("Consts::new: {e:?}"))
}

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

fn parse_mode(m: &str) -> Result<RoundingMode, String> {
    Ok(match m {
        "toeven" => RoundingMode::ToEven,
        "toodd" => RoundingMode::ToOdd,
        "up" => RoundingMode::Up,
        "down" => RoundingMode::Down,
        "tozero" => RoundingMode::ToZero,
        "fromzero" => RoundingMode::FromZero,
        "none" => RoundingMode::None,
        _ => return Err(format!("bad mode {m}")),
    })
}

/// `m * 2^k` exactly.
fn num(m: u64, k: i64) -> ExactNum {
    ExactNum::from_word(m, 64).ldexp(k, 64, RoundingMode::None)
}

fn mirror(rm: RoundingMode) -> RoundingMode {
    match rm {
        RoundingMode::Up => RoundingMode::Down,
        RoundingMode::Down => RoundingMode::Up,
        other => other,
    }
}

fn show(v: &ExactNum) -> String {
    let rp = v.as_raw_parts();
    format!(
        "{:?} neg={} e={} words={:x?} inexact={}",
        rp.kind,
        rp.negative,
        rp.exponent,
        rp.words.iter().rev().take(3).collect::<Vec<_>>(),
        v.inexact()
    )
}

/// The mantissa words, most significant first, with trailing zero words dropped (the stored width is not
/// part of the value).
fn top_words(rp: &RawParts<'_>) -> Vec<u64> {
    let mut v: Vec<u64> = rp.words.iter().rev().copied().collect();
    while v.last() == Some(&0) {
        v.pop();
    }
    v
}

/// Same raw value: kind, sign (zeros and infinities included), exponent, mantissa bits, and the per-operation
/// inexact flag. NaN matches NaN (its error kind is not part of the comparison).
fn same(a: &ExactNum, b: &ExactNum) -> bool {
    let (ra, rb) = (a.as_raw_parts(), b.as_raw_parts());
    let kind = |k: &RawKind| match k {
        RawKind::Finite => 0,
        RawKind::Zero => 1,
        RawKind::Inf => 2,
        RawKind::NaN => 3,
    };
    if kind(&ra.kind) != kind(&rb.kind) {
        return false;
    }
    if matches!(ra.kind, RawKind::NaN) {
        return true;
    }
    ra.negative == rb.negative
        && ra.exponent == rb.exponent
        && ra.op_inexact == rb.op_inexact
        && top_words(&ra) == top_words(&rb)
}

fn want_same(got: &ExactNum, want: &ExactNum, what: &str) -> Result<(), String> {
    if same(got, want) {
        Ok(())
    } else {
        Err(format!("{what}: got {} want {}", show(got), show(want)))
    }
}

/// `M * 2^(exponent - width)` with `M` having the top `bits` of a `width = ceil(p/64)*64` mantissa set
/// from position `width - p` (`low_only`: only that lowest bit): the p-bit grid values at the range ends.
fn grid_value(p: usize, exponent: i64, low_only: bool) -> Result<ExactNum, String> {
    let width = p.div_ceil(64) * 64;
    let mut words = vec![0u64; width / 64];
    let lo = width - p;
    for bit in lo..if low_only { lo + 1 } else { width } {
        if let Some(w) = words.get_mut(bit / 64) {
            *w |= 1u64 << (bit % 64);
        }
    }
    let parts = RawParts {
        kind: RawKind::Finite,
        words: &words,
        precision: width,
        negative: false,
        exponent,
        inexact: true,
        op_inexact: true,
    };
    ExactNum::from_raw_parts(&parts).map_err(|e| format!("grid_value p={p}: {e:?}"))
}

/// `2^(EXPONENT_MIN - p)`, the smallest p-bit subnormal (`ExactNum::min_positive` is the storage-width one).
fn min_sub(p: usize) -> ExactNum {
    grid_value(p, zenith_float_num::EXPONENT_MIN, true).unwrap_or_else(|_| ExactNum::nan(None))
}

/// `(1 - 2^-p) 2^EXPONENT_MAX`, the largest p-bit value (`ExactNum::max_value` is the storage-width one).
fn max_p(p: usize) -> ExactNum {
    grid_value(p, zenith_float_num::EXPONENT_MAX, false).unwrap_or_else(|_| ExactNum::nan(None))
}

/// The required certain-underflow result of the sign `neg`, inexact.
fn underflow(neg: bool, p: usize, rm: RoundingMode) -> ExactNum {
    let away = match rm {
        RoundingMode::Up => !neg,
        RoundingMode::Down => neg,
        RoundingMode::FromZero => true,
        _ => false,
    };
    let mut v = if away { min_sub(p) } else { ExactNum::from_word(0, 64) };
    v.set_inexact(true);
    if neg {
        v.set_sign(Sign::Neg);
    }
    v
}

/// The required certain-overflow result of the sign `neg` (C99 7.12.1), inexact.
fn overflow(neg: bool, p: usize, rm: RoundingMode) -> ExactNum {
    let toward_zero = match rm {
        RoundingMode::ToZero => true,
        RoundingMode::Down => !neg,
        RoundingMode::Up => neg,
        _ => false,
    };
    if toward_zero {
        let mut v = max_p(p);
        v.set_inexact(true);
        if neg {
            v.set_sign(Sign::Neg);
        }
        v
    } else if neg {
        INF_NEG
    } else {
        INF_POS
    }
}

/// `1` at `p` bits, exact.
fn one(p: usize) -> ExactNum {
    ExactNum::from_word(1, p)
}

/// `v * (1 - 2^-p)` for a power of two `v`: the p-bit value just below it, inexact.
fn pred_pow2(v: &ExactNum, p: usize) -> Result<ExactNum, String> {
    let e = v.exponent().ok_or("pred_pow2 of a non-finite")?;
    let ulp = ExactNum::from_word(1, 64).ldexp(e - 1 - p as i64, 64, RoundingMode::None);
    let mut r = ExactNum::sub_ref(v, &ulp, p, RoundingMode::None);
    if r.inexact() {
        return Err(format!("pred_pow2 not exact at p={p}"));
    }
    r.set_inexact(true);
    Ok(r)
}

struct Row {
    id: String,
    group: String,
    f: String,
    p: usize,
    rm: RoundingMode,
    args: Vec<String>,
}

fn rows() -> Result<Vec<Row>, String> {
    let mut out = Vec::new();
    for line in ROWS.lines().filter(|l| !l.is_empty()) {
        let c: Vec<&str> = line.split('\t').collect();
        let [id, group, f, p, m, args] = c.as_slice() else {
            return Err(format!("bad row {line}"));
        };
        out.push(Row {
            id: id.to_string(),
            group: group.to_string(),
            f: f.to_string(),
            p: p.parse().map_err(|e| format!("{id}: {e}"))?,
            rm: parse_mode(m)?,
            args: args.split(' ').map(str::to_string).collect(),
        });
    }
    Ok(out)
}

fn arg(r: &Row, i: usize) -> Result<ExactNum, String> {
    parse_real(
        r.args
            .get(i)
            .ok_or_else(|| format!("{}: missing arg {i}", r.id))?,
    )
}

#[test]
fn audit_rows_have_the_triage_counts() -> Result<(), String> {
    let rows = rows()?;
    let mut bad = Vec::new();
    for (g, want) in [("G1", 8), ("G2", 108), ("G3", 116), ("G4", 32), ("G5", 119)] {
        let got = rows.iter().filter(|r| r.group == g).count();
        if got != want {
            bad.push(format!("{g}: {got} rows, want {want}"));
        }
    }
    let mut ids: Vec<&str> = rows.iter().map(|r| r.id.as_str()).collect();
    ids.sort_unstable();
    ids.dedup();
    if ids.len() != 383 {
        bad.push(format!("distinct ids {}", ids.len()));
    }
    if bad.is_empty() {
        Ok(())
    } else {
        Err(bad.join("; "))
    }
}

/// Every audit row against its required result: G1 by the reflection identity, G2/G4/G5 by the fixed result,
/// G3 by the overflow pattern of the sign the nearest mode reports.
#[test]
fn audit_rows_required_results() -> Result<(), String> {
    let mut cc = cc()?;
    let mut bad = Vec::new();
    for r in rows()? {
        let what = format!("{} {} p={} {:?} {:?}", r.id, r.f, r.p, r.rm, r.args);
        let res = match r.group.as_str() {
            "G1" => {
                let (x, nu) = (arg(&r, 0)?, arg(&r, 1)?);
                let ax = x.neg_ref();
                let (got, at_pos) = if r.f.ends_with("ber_nu") {
                    (
                        x.kelvin_ber_nu(&nu, r.p, r.rm, &mut cc),
                        ax.kelvin_ber_nu(&nu, r.p, mirror(r.rm), &mut cc),
                    )
                } else {
                    (
                        x.kelvin_bei_nu(&nu, r.p, r.rm, &mut cc),
                        ax.kelvin_bei_nu(&nu, r.p, mirror(r.rm), &mut cc),
                    )
                };
                if !matches!(r.args.get(1).map(String::as_str), Some("1p0" | "-3p0")) {
                    Err(format!("{what}: audit G1 rows all have odd nu"))
                } else {
                    want_same(&got, &at_pos.neg(), &what)
                }
            }
            "G2" => want_same(
                &arg(&r, 0)?.ai_prime(r.p, r.rm, &mut cc),
                &underflow(true, r.p, r.rm),
                &what,
            ),
            "G3" => {
                let x = arg(&r, 0)?;
                let mut f = |rm| {
                    if r.f.ends_with("ber") {
                        x.kelvin_ber(r.p, rm, &mut cc)
                    } else {
                        x.kelvin_bei(r.p, rm, &mut cc)
                    }
                };
                let near = f(RoundingMode::ToEven);
                if !near.is_inf() {
                    Err(format!(
                        "{what}: nearest gives {}, want an overflow",
                        show(&near)
                    ))
                } else {
                    let got = f(r.rm);
                    want_same(&got, &overflow(near.is_negative(), r.p, r.rm), &what)
                }
            }
            "G4" => want_same(
                &arg(&r, 0)?.kelvin_bei(r.p, r.rm, &mut cc),
                &underflow(false, r.p, r.rm),
                &what,
            ),
            "G5" => want_same(
                &arg(&r, 0)?.pow(&arg(&r, 1)?, r.p, r.rm, &mut cc),
                &one(r.p),
                &what,
            ),
            g => Err(format!("unknown group {g}")),
        };
        if let Err(e) = res {
            bad.push(e);
        }
    }
    if bad.is_empty() {
        Ok(())
    } else {
        Err(format!("{} wrong:\n{}", bad.len(), bad.join("\n")))
    }
}

// ---- G1 ----------------------------------------------------------------------------------------------------------

/// `f_nu(-x, rm) == (-1)^nu f_nu(x, rm')` with `rm' = mirror(rm)` for odd `nu`, bit for bit with the inexact flag:
/// every p-bit mantissa at `p = 1..=6`, three scales, odd and even `nu`, every mode with a defined value.
#[test]
fn g1_reflection_exhaustive_small_p() -> Result<(), String> {
    let mut cc = cc()?;
    let mut bad = Vec::new();
    let mut n = 0usize;
    for p in 1..=6usize {
        for m in (1u64 << (p - 1))..(1u64 << p) {
            for k in [-3i64, 0, 2] {
                let x = num(m, k - p as i64 + 1);
                for nu_i in [1i8, -3, 2, 0] {
                    let nu = ExactNum::from_i8(nu_i, 64);
                    let odd = nu_i % 2 != 0;
                    for rm in MODES.into_iter().filter(|r| *r != RoundingMode::None) {
                        for ber in [true, false] {
                            let mx = x.neg_ref();
                            let rm2 = if odd { mirror(rm) } else { rm };
                            let (got, pos) = if ber {
                                (
                                    mx.kelvin_ber_nu(&nu, p, rm, &mut cc),
                                    x.kelvin_ber_nu(&nu, p, rm2, &mut cc),
                                )
                            } else {
                                (
                                    mx.kelvin_bei_nu(&nu, p, rm, &mut cc),
                                    x.kelvin_bei_nu(&nu, p, rm2, &mut cc),
                                )
                            };
                            let want = if odd { pos.neg() } else { pos };
                            n += 1;
                            if !same(&got, &want) {
                                bad.push(format!(
                                    "{} nu={nu_i} p={p} x=-{m}p{} {rm:?}: got {} want {}",
                                    if ber { "ber" } else { "bei" },
                                    k - p as i64 + 1,
                                    show(&got),
                                    show(&want)
                                ));
                            }
                        }
                    }
                }
            }
        }
    }
    if n != 63 * 3 * 4 * 6 * 2 {
        bad.push(format!("checked {n}"));
    }
    if bad.is_empty() {
        Ok(())
    } else {
        Err(format!(
            "{} wrong, first: {:?}",
            bad.len(),
            bad.iter().take(8).collect::<Vec<_>>()
        ))
    }
}

/// The same identity at the precision tiers, at moderate, tiny and overflowing `|x|`.
#[test]
fn g1_reflection_tiers() -> Result<(), String> {
    let mut cc = cc()?;
    let mut bad = Vec::new();
    for p in TIERS {
        let xs: Vec<ExactNum> = if p <= 256 {
            vec![
                num(1, 1),
                num(3, 0),
                num(3, 4),
                num(1, -3),
                ExactNum::min_positive(64),
                num(1, 100),
            ]
        } else {
            vec![num(1, 1), num(1, 100)]
        };
        for x in &xs {
            for nu_i in [1i8, -3, 2] {
                let nu = ExactNum::from_i8(nu_i, 64);
                for rm in MODES.into_iter().filter(|r| *r != RoundingMode::None) {
                    let mx = x.neg_ref();
                    let rm2 = if nu_i % 2 != 0 { mirror(rm) } else { rm };
                    for ber in [true, false] {
                        let (got, pos) = if ber {
                            (
                                mx.kelvin_ber_nu(&nu, p, rm, &mut cc),
                                x.kelvin_ber_nu(&nu, p, rm2, &mut cc),
                            )
                        } else {
                            (
                                mx.kelvin_bei_nu(&nu, p, rm, &mut cc),
                                x.kelvin_bei_nu(&nu, p, rm2, &mut cc),
                            )
                        };
                        let want = if nu_i % 2 != 0 { pos.neg() } else { pos };
                        if !same(&got, &want) {
                            bad.push(format!(
                                "ber={ber} nu={nu_i} p={p} x=-{} {rm:?}: got {} want {}",
                                show(x),
                                show(&got),
                                show(&want)
                            ));
                        }
                    }
                }
            }
        }
    }
    if bad.is_empty() {
        Ok(())
    } else {
        Err(format!(
            "{} wrong, first: {:?}",
            bad.len(),
            bad.iter().take(8).collect::<Vec<_>>()
        ))
    }
}

/// Unchanged neighbours: `-0` gives the value at 0, `-inf` / NaN / non-integer `nu` at `x < 0` give NaN.
#[test]
fn g1_specials_unchanged() -> Result<(), String> {
    let mut cc = cc()?;
    let one_nu = ExactNum::from_i8(1, 64);
    let half = num(1, -1);
    let mut nz = ExactNum::from_word(0, 64);
    nz.set_sign(Sign::Neg);
    for rm in MODES {
        let z = nz.kelvin_ber_nu(&one_nu, 64, rm, &mut cc);
        if !(z.is_zero() && !z.is_negative()) {
            return Err(format!("ber_1(-0) {rm:?}: {}", show(&z)));
        }
        if !INF_NEG.kelvin_bei_nu(&one_nu, 64, rm, &mut cc).is_nan() {
            return Err(format!("bei_1(-inf) {rm:?}"));
        }
        if !num(1, 1)
            .neg()
            .kelvin_ber_nu(&half, 64, rm, &mut cc)
            .is_nan()
        {
            return Err(format!("ber_0.5(-2) {rm:?}"));
        }
        if !ExactNum::nan(None)
            .kelvin_ber_nu(&one_nu, 64, rm, &mut cc)
            .is_nan()
        {
            return Err(format!("ber_1(NaN) {rm:?}"));
        }
    }
    Ok(())
}

// ---- G2 / EXTRA-2 -------------------------------------------------------------------------------------------------

fn sqrt2_pow(e2: u32) -> ExactNum {
    // 2^(e2/2) rounded down to 64 bits (only used as a probe point deep inside the underflow region).
    let r = num(1, i64::from(e2 / 2));
    if e2.is_multiple_of(2) {
        r
    } else {
        r.mul(&num(0xb504f333f9de6484, -63), 64, RoundingMode::Down)
    }
}

#[test]
fn g2_ai_prime_certain_underflow_is_negative() -> Result<(), String> {
    let mut cc = cc()?;
    let mut bad = Vec::new();
    // 2^41.5 and 2^42 were NaN(PrecisionRetryExhausted) (EXTRA-2); the others were +0 / +min_positive (G2).
    let xs = [
        sqrt2_pow(83),
        num(1, 42),
        num(3, 41),
        num(1, 43),
        num(1, 62),
        num(1, 100),
        num(1, 1000),
        num(1, 100000),
    ];
    for p in TIERS {
        let top = ExactNum::max_value(p);
        for x in xs.iter().chain(std::iter::once(&top)) {
            for rm in MODES {
                let got = x.ai_prime(p, rm, &mut cc);
                if !same(&got, &underflow(true, p, rm)) {
                    bad.push(format!(
                        "ai_prime p={p} x={} {rm:?}: {}",
                        show(x),
                        show(&got)
                    ));
                }
                let got = x.ai(p, rm, &mut cc);
                if !same(&got, &underflow(false, p, rm)) {
                    bad.push(format!("ai p={p} x={} {rm:?}: {}", show(x), show(&got)));
                }
            }
        }
    }
    if bad.is_empty() {
        Ok(())
    } else {
        Err(format!(
            "{} wrong, first: {:?}",
            bad.len(),
            bad.iter().take(8).collect::<Vec<_>>()
        ))
    }
}

#[test]
fn g2_specials_unchanged() -> Result<(), String> {
    let mut cc = cc()?;
    for rm in MODES {
        let z = INF_POS.ai_prime(64, rm, &mut cc);
        if !(z.is_zero() && !z.is_negative()) {
            return Err(format!("ai_prime(+inf) {rm:?}: {}", show(&z)));
        }
        if !ExactNum::nan(None).ai_prime(64, rm, &mut cc).is_nan() {
            return Err(format!("ai_prime(NaN) {rm:?}"));
        }
        let a0 = ExactNum::from_word(0, 64).ai_prime(64, rm, &mut cc);
        if !(a0.is_negative() && !a0.is_zero() && a0.exponent() == Some(-1)) {
            return Err(format!("ai_prime(0) {rm:?}: {}", show(&a0)));
        }
    }
    Ok(())
}

/// Below the certain-underflow point `x_T` (about 2^41), `Ai` and `Ai'` are not the underflow value, and `Bi` / `Bi'`
/// (which keep their own overflow test) are finite for moderate `x` and overflow only past `zeta > 2^63`.
#[test]
fn g2_below_the_underflow_point_and_bi_unchanged() -> Result<(), String> {
    let mut cc = cc()?;
    let x = num(1, 30);
    // MODE-SUBSET mode-specific: a nearest and both directed signs; enough to show the value is not the underflow of rm
    for rm in [RoundingMode::ToEven, RoundingMode::Up, RoundingMode::Down] {
        let u = underflow(true, 64, rm);
        let got = x.ai_prime(64, rm, &mut cc);
        if got.is_zero() || same(&got, &u) {
            return Err(format!(
                "ai_prime(2^30) {rm:?} came out as underflow: {}",
                show(&got)
            ));
        }
        let got = x.ai(64, rm, &mut cc);
        if got.is_zero() || same(&got, &underflow(false, 64, rm)) {
            return Err(format!(
                "ai(2^30) {rm:?} came out as underflow: {}",
                show(&got)
            ));
        }
    }
    let one = ExactNum::from_word(1, 64);
    for (name, v) in [
        ("bi", one.bi(64, RoundingMode::ToEven, &mut cc)),
        ("bi_prime", one.bi_prime(64, RoundingMode::ToEven, &mut cc)),
    ] {
        if !(!v.is_nan() && !v.is_inf() && !v.is_zero() && !v.is_negative()) {
            return Err(format!("{name}(1): {}", show(&v)));
        }
    }
    let far = num(1, 100);
    for (name, v) in [
        ("bi", far.bi(64, RoundingMode::ToEven, &mut cc)),
        ("bi_prime", far.bi_prime(64, RoundingMode::ToEven, &mut cc)),
    ] {
        if !(v.is_inf() && !v.is_negative()) {
            return Err(format!("{name}(2^100): {}", show(&v)));
        }
    }
    Ok(())
}

// ---- G3 / EXTRA-1 -------------------------------------------------------------------------------------------------

/// Past certain overflow, every mode follows the C99 pattern for the sign the nearest mode gives.
#[test]
fn g3_certain_overflow_follows_the_mode() -> Result<(), String> {
    let mut cc = cc()?;
    let mut bad = Vec::new();
    let xs = [
        num(1, 62),
        num(1, 100),
        num(1, 1000),
        num(1, 1000).neg(),
        num(0xfaf2329bd5c8356d + 1024, -2),
    ];
    for p in TIERS {
        for x in &xs {
            for ber in [true, false] {
                let f = |rm, cc: &mut Consts| {
                    if ber {
                        x.kelvin_ber(p, rm, cc)
                    } else {
                        x.kelvin_bei(p, rm, cc)
                    }
                };
                let near = f(RoundingMode::ToEven, &mut cc);
                if !near.is_inf() {
                    bad.push(format!(
                        "ber={ber} p={p} x={}: nearest {}",
                        show(x),
                        show(&near)
                    ));
                    continue;
                }
                for rm in MODES {
                    let got = f(rm, &mut cc);
                    if !same(&got, &overflow(near.is_negative(), p, rm)) {
                        bad.push(format!(
                            "ber={ber} p={p} x={} {rm:?}: {}",
                            show(x),
                            show(&got)
                        ));
                    }
                }
            }
        }
    }
    if bad.is_empty() {
        Ok(())
    } else {
        Err(format!(
            "{} wrong, first: {:?}",
            bad.len(),
            bad.iter().take(8).collect::<Vec<_>>()
        ))
    }
}

/// EXTRA-1: just above `T = sqrt2 ln2 (2^62 - 1)` the value is still finite (about `2^(EXPONENT_MAX - 32)`).
#[test]
fn g3_just_past_the_old_threshold_is_finite() -> Result<(), String> {
    let mut cc = cc()?;
    let mut bad = Vec::new();
    for j in [1u64, 4, 40] {
        let x = num(0xfaf2329bd5c8356d + j, -2);
        for p in [53usize, 64] {
            for ber in [true, false] {
                let v = if ber {
                    x.kelvin_ber(p, RoundingMode::ToEven, &mut cc)
                } else {
                    x.kelvin_bei(p, RoundingMode::ToEven, &mut cc)
                };
                if v.is_inf() || v.is_nan() || v.is_zero() {
                    bad.push(format!("ber={ber} p={p} T+{j}ulp: {}", show(&v)));
                }
            }
        }
    }
    if bad.is_empty() {
        Ok(())
    } else {
        Err(bad.join("\n"))
    }
}

/// EXTRA-1 refusal: in the window past the 10.61 range the expansion serves `p <= 2^16`; above it the answer is
/// `NaN(PrecisionRetryExhausted)`, never a guess.
#[test]
fn g3_window_refuses_past_its_precision_cap() -> Result<(), String> {
    let mut cc = cc()?;
    let x = num(0xfaf2329bd5c8356d + 4, -2);
    let refused = |v: &ExactNum| {
        v.is_nan() && v.err() == Some(zenith_float_num::Error::PrecisionRetryExhausted)
    };
    let big_nu = num(1, 28); // exponent field 29: past the served |nu| < 2^28
                             // MODE-SUBSET mode-specific: refusal is independent of rm; nearest and a directed mode suffice
    for rm in [RoundingMode::ToEven, RoundingMode::Down] {
        let v = x.kelvin_ber((1 << 16) + 1, rm, &mut cc);
        if !refused(&v) {
            return Err(format!("ber(T+4ulp) p=2^16+1 {rm:?}: {}", show(&v)));
        }
        let v = x.kelvin_bei_nu(&big_nu, 64, rm, &mut cc);
        if !refused(&v) {
            return Err(format!("bei_(2^28)(T+4ulp) {rm:?}: {}", show(&v)));
        }
    }
    // Certain overflow (just below 2^62) is answered at any precision, also past the cap.
    let top = num(0xffff_ffff_ffff_fff0, -2);
    for p in [(1usize << 16) + 1, 1 << 17] {
        let near = top.kelvin_ber(p, RoundingMode::ToEven, &mut cc);
        if !near.is_inf() {
            return Err(format!("ber(2^62-) p={p}: nearest {}", show(&near)));
        }
        for rm in MODES {
            let got = top.kelvin_ber(p, rm, &mut cc);
            if !same(&got, &overflow(near.is_negative(), p, rm)) {
                return Err(format!("ber(2^62-) p={p} {rm:?}: {}", show(&got)));
            }
        }
    }
    Ok(())
}

/// Side effect accepted with G4: the shared far-underflow helper marks ker/kei far underflow inexact.
#[test]
fn ker_kei_far_underflow_is_inexact() -> Result<(), String> {
    let mut cc = cc()?;
    let mut bad = Vec::new();
    for p in TIERS {
        for x in [num(1, 62), num(1, 100), num(1, 1000)] {
            for ker in [true, false] {
                let f = |rm, cc: &mut Consts| {
                    if ker {
                        x.kelvin_ker(p, rm, cc)
                    } else {
                        x.kelvin_kei(p, rm, cc)
                    }
                };
                let near = f(RoundingMode::ToEven, &mut cc);
                for rm in MODES {
                    let got = f(rm, &mut cc);
                    if !same(&got, &underflow(near.is_negative(), p, rm)) {
                        bad.push(format!(
                            "ker={ker} p={p} x={} {rm:?}: {}",
                            show(&x),
                            show(&got)
                        ));
                    }
                }
            }
        }
    }
    if bad.is_empty() {
        Ok(())
    } else {
        Err(format!(
            "{} wrong, first: {:?}",
            bad.len(),
            bad.iter().take(8).collect::<Vec<_>>()
        ))
    }
}

// ---- G4 / EXTRA-3 -------------------------------------------------------------------------------------------------

#[test]
fn g4_bei_tiny_deep_underflow() -> Result<(), String> {
    let mut cc = cc()?;
    let mut bad = Vec::new();
    for p in TIERS {
        for x in [
            ExactNum::min_positive(p),
            ExactNum::min_positive_normal(p),
            ExactNum::min_positive_normal(p).neg(),
            num(1, -(1i64 << 61) - p as i64 - 40),
        ] {
            for rm in MODES {
                let got = x.kelvin_bei(p, rm, &mut cc);
                if !same(&got, &underflow(false, p, rm)) {
                    bad.push(format!("bei p={p} x={} {rm:?}: {}", show(&x), show(&got)));
                }
            }
        }
    }
    if bad.is_empty() {
        Ok(())
    } else {
        Err(format!(
            "{} wrong, first: {:?}",
            bad.len(),
            bad.iter().take(8).collect::<Vec<_>>()
        ))
    }
}

/// The underflow cut of `bei` is exact: for odd `p`, `x = (1 - 2^-64) 2^e` with `2e - 2 = EXPONENT_MIN - p` gives
/// `bei(x)` in `(min_sub/2, min_sub)`, which nearest and away modes round to `min_sub`, not to the underflow zero.
#[test]
fn g4_bei_tiny_at_the_underflow_cut() -> Result<(), String> {
    let mut cc = cc()?;
    let mut bad = Vec::new();
    for p in [1usize, 31, 33, 53, 63, 65, 113, 127, 129, 4097] {
        let e = (zenith_float_num::EXPONENT_MIN - p as i64 + 2) / 2;
        let x = num(u64::MAX, e - 64);
        // MODE-SUBSET mode-specific: the cut is a p-bit value; None (storage-width toward zero) is not in this check
        for rm in [
            RoundingMode::ToEven,
            RoundingMode::Up,
            RoundingMode::FromZero,
            RoundingMode::Down,
            RoundingMode::ToZero,
        ] {
            let mut want = if matches!(rm, RoundingMode::Down | RoundingMode::ToZero) {
                ExactNum::from_word(0, 64)
            } else {
                min_sub(p)
            };
            want.set_inexact(true);
            let got = x.kelvin_bei(p, rm, &mut cc);
            if !same(&got, &want) {
                bad.push(format!(
                    "bei p={p} {rm:?}: {} want {}",
                    show(&got),
                    show(&want)
                ));
            }
        }
    }
    if bad.is_empty() {
        Ok(())
    } else {
        Err(format!("{} wrong: {:?}", bad.len(), bad))
    }
}

/// `x = +-2^k`: `bei = 2^(2k-2) (1 - e)`, `ber = 1 - d`.
#[test]
fn g4_bei_ber_tiny_power_of_two() -> Result<(), String> {
    let mut cc = cc()?;
    let mut bad = Vec::new();
    for p in TIERS {
        let kmax = -(p as i64 / 2) - 34;
        for k in [kmax, kmax - 1, -1000, -100000]
            .into_iter()
            .filter(|k| *k <= kmax)
        {
            for neg in [false, true] {
                let x = if neg { num(1, k).neg() } else { num(1, k) };
                let sq = num(1, 2 * k - 2);
                let sq_lo = pred_pow2(&sq, p)?;
                let one_lo = pred_pow2(&one(p), p)?;
                // `None` (toward zero at the storage width) has no fixed p-bit value here (edge list G4).
                for rm in MODES.into_iter().filter(|r| *r != RoundingMode::None) {
                    let down = matches!(rm, RoundingMode::Down | RoundingMode::ToZero);
                    let mut sq_hi = num(1, 2 * k - 2);
                    sq_hi.set_inexact(true);
                    let mut one_hi = one(p);
                    one_hi.set_inexact(true);
                    let got = x.kelvin_bei(p, rm, &mut cc);
                    if !same(&got, if down { &sq_lo } else { &sq_hi }) {
                        bad.push(format!(
                            "bei p={p} x=2^{k} neg={neg} {rm:?}: {}",
                            show(&got)
                        ));
                    }
                    let got = x.kelvin_ber(p, rm, &mut cc);
                    if !same(&got, if down { &one_lo } else { &one_hi }) {
                        bad.push(format!(
                            "ber p={p} x=2^{k} neg={neg} {rm:?}: {}",
                            show(&got)
                        ));
                    }
                }
            }
        }
    }
    if bad.is_empty() {
        Ok(())
    } else {
        Err(format!(
            "{} wrong, first: {:?}",
            bad.len(),
            bad.iter().take(8).collect::<Vec<_>>()
        ))
    }
}

// ---- G5 -----------------------------------------------------------------------------------------------------------

fn pow_values(p: usize) -> Vec<(String, ExactNum)> {
    let mut nz = ExactNum::from_word(0, 64);
    nz.set_sign(Sign::Neg);
    vec![
        ("NaN".into(), ExactNum::nan(None)),
        (
            "NaN(DivisionByZero)".into(),
            ExactNum::nan(Some(zenith_float_num::Error::DivisionByZero)),
        ),
        ("+inf".into(), INF_POS),
        ("-inf".into(), INF_NEG),
        ("+0".into(), ExactNum::from_word(0, 64)),
        ("-0".into(), nz),
        ("1".into(), one(64)),
        ("-1".into(), one(64).neg()),
        ("2".into(), num(2, 0)),
        ("-0.5".into(), num(1, -1).neg()),
        ("3".into(), num(3, 0)),
        ("max".into(), ExactNum::max_value(p.min(8192))),
        ("minpos".into(), ExactNum::min_positive(p.min(8192))),
        (
            "-minnorm".into(),
            ExactNum::min_positive_normal(p.min(8192)).neg(),
        ),
    ]
}

#[test]
fn g5_pow_one_and_zero_exponent() -> Result<(), String> {
    let mut cc = cc()?;
    let mut bad = Vec::new();
    for p in TIERS {
        let vals = pow_values(p);
        let mut ones = vec![one(64), one(p), one(4096)];
        ones.push(one(64).ldexp(0, 128, RoundingMode::None));
        for (ln, y) in &vals {
            for b in &ones {
                for rm in MODES {
                    let got = b.pow(y, p, rm, &mut cc);
                    if !same(&got, &one(p)) {
                        bad.push(format!("pow(1, {ln}) p={p} {rm:?}: {}", show(&got)));
                    }
                }
            }
        }
        for (ln, x) in &vals {
            for (zn, z) in vals.iter().filter(|(n, _)| n == "+0" || n == "-0") {
                for rm in MODES {
                    let got = x.pow(z, p, rm, &mut cc);
                    if !same(&got, &one(p)) {
                        bad.push(format!("pow({ln}, {zn}) p={p} {rm:?}: {}", show(&got)));
                    }
                }
            }
        }
    }
    if bad.is_empty() {
        Ok(())
    } else {
        Err(format!(
            "{} wrong, first: {:?}",
            bad.len(),
            bad.iter().take(8).collect::<Vec<_>>()
        ))
    }
}

#[test]
fn g5_neighbours_stay_nan() -> Result<(), String> {
    let mut cc = cc()?;
    let nan = ExactNum::nan(None);
    let up = one(64).add(&num(1, -63), 64, RoundingMode::None);
    let dn = one(64).sub(&num(1, -64), 64, RoundingMode::None);
    for p in [1usize, 64, 1024] {
        for rm in MODES {
            for (what, v) in [
                ("pow(-1, NaN)", one(64).neg().pow(&nan, p, rm, &mut cc)),
                ("pow(1+ulp, NaN)", up.pow(&nan, p, rm, &mut cc)),
                ("pow(1-ulp, NaN)", dn.pow(&nan, p, rm, &mut cc)),
                ("pow(2, NaN)", num(2, 0).pow(&nan, p, rm, &mut cc)),
                ("pow(NaN, 1)", nan.pow(&one(64), p, rm, &mut cc)),
                ("pow(NaN, NaN)", nan.pow(&nan, p, rm, &mut cc)),
                ("pow(NaN, -inf)", nan.pow(&INF_NEG, p, rm, &mut cc)),
            ] {
                if !v.is_nan() {
                    return Err(format!("{what} p={p} {rm:?}: {}", show(&v)));
                }
            }
            let m1 = one(64).neg().pow(&INF_POS, p, rm, &mut cc);
            if !same(&m1, &one(p)) {
                return Err(format!("pow(-1, +inf) p={p} {rm:?}: {}", show(&m1)));
            }
        }
    }
    Ok(())
}

// ---- the former 32-bit precision limit (constant results only, one value at a time) --------------------------------

#[test]
fn constant_results_at_the_former_32bit_limit() -> Result<(), String> {
    let mut cc = cc()?;
    let nan = ExactNum::nan(None);
    let mut nz = ExactNum::from_word(0, 64);
    nz.set_sign(Sign::Neg);
    let storage = |v: &ExactNum, p: usize, what: &str| -> Result<(), String> {
        if v.is_zero() || v.is_inf() || v.mantissa_max_bit_len() == Some(p.div_ceil(64) * 64) {
            Ok(())
        } else {
            Err(format!(
                "{what} p={p}: storage {:?}",
                v.mantissa_max_bit_len()
            ))
        }
    };
    for p in LIMIT_TIERS {
        // G5
        for (what, v) in [
            (
                "pow(1, NaN)",
                one(64).pow(&nan, p, RoundingMode::Down, &mut cc),
            ),
            ("pow(NaN, -0)", nan.pow(&nz, p, RoundingMode::Up, &mut cc)),
        ] {
            if !(v.exponent() == Some(1) && !v.inexact() && !v.is_negative() && v == one(64)) {
                return Err(format!("{what} p={p}: {}", show(&v)));
            }
            storage(&v, p, what)?;
        }
        // G2: -min_positive(p) in Down; -0 in Up
        let v = num(1, 100).ai_prime(p, RoundingMode::Down, &mut cc);
        want_same(
            &v,
            &underflow(true, p, RoundingMode::Down),
            &format!("ai_prime(2^100) Down p={p}"),
        )?;
        drop(v);
        let v = num(1, 100).ai_prime(p, RoundingMode::Up, &mut cc);
        want_same(
            &v,
            &underflow(true, p, RoundingMode::Up),
            &format!("ai_prime(2^100) Up p={p}"),
        )?;
        // G3: overflow in a toward-zero mode is +-max_value(p)
        let near = num(1, 100).kelvin_ber(64, RoundingMode::ToEven, &mut cc);
        // MODE-SUBSET mode-specific: ToZero (toward zero) vs FromZero (away); the other five are covered in g3_certain_overflow
        for rm in [RoundingMode::ToZero, RoundingMode::FromZero] {
            let v = num(1, 100).kelvin_ber(p, rm, &mut cc);
            want_same(
                &v,
                &overflow(near.is_negative(), p, rm),
                &format!("ber(2^100) {rm:?} p={p}"),
            )?;
            storage(&v, p, "ber overflow")?;
        }
        // G4: bei deep underflow; EXTRA-3: ber tiny in Down is 1 - 2^-p
        let v = ExactNum::min_positive_normal(64).kelvin_bei(p, RoundingMode::FromZero, &mut cc);
        want_same(
            &v,
            &underflow(false, p, RoundingMode::FromZero),
            &format!("bei(minnorm) FromZero p={p}"),
        )?;
        drop(v);
        // x = 2^-(2^32): inside the small-x domain x.exponent() < -(p/2) - 32 at every limit tier.
        let v = num(1, -(1i64 << 32)).kelvin_ber(p, RoundingMode::Down, &mut cc);
        let back = ExactNum::add_ref(&v, &num(1, -(p as i64)), p, RoundingMode::None);
        if !(v.inexact() && v < one(64) && back == one(64) && !back.inexact()) {
            return Err(format!("ber(2^-(2^32)) Down p={p}: {}", show(&v)));
        }
        storage(&v, p, "ber tiny")?;
    }
    Ok(())
}
