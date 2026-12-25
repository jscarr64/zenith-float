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
use std::sync::Once;
use std::time::Duration;
use zenith_float_num::{
    Consts, ExactComplex, ExactNum, RawKind, RawParts, RoundingMode, Sign, INF_NEG, INF_POS,
};
use zenith_float_testkit::test_time;

// ---- memory bound (PR #58 review finding 9) ------------------------------------------------------------------------

/// Resident memory cap of this test binary, in KiB. The former-32-bit-limit test holds a few 512 MiB values at a
/// time (measured peak 3.6 GB RSS); a regression that allocates without bound (cargo-mutants `catalog.rs:1508:39`
/// took this binary to about 6 GB) is stopped by [`memory_watchdog`] before it exhausts the machine: the binary
/// aborts, so the run fails. Safe Rust only: no allocator hook.
const RSS_CAP_KIB: u64 = 5 << 20;

static WATCHDOG: Once = Once::new();

/// `VmRSS` of this process in KiB (Linux `/proc`); `None` where unavailable.
fn rss_kib() -> Option<u64> {
    let status = std::fs::read_to_string("/proc/self/status").ok()?;
    status
        .lines()
        .find_map(|l| l.strip_prefix("VmRSS:"))
        .and_then(|v| v.split_whitespace().next())
        .and_then(|n| n.parse().ok())
}

/// Starts (once per process) a thread that aborts the binary when its resident memory passes [`RSS_CAP_KIB`].
fn memory_watchdog() {
    WATCHDOG.call_once(|| {
        std::thread::spawn(|| loop {
            if let Some(kib) = rss_kib() {
                if kib > RSS_CAP_KIB {
                    eprintln!("audit_g1g5: resident memory {kib} KiB past the {RSS_CAP_KIB} KiB cap (finding 9): abort");
                    std::process::abort();
                }
            }
            std::thread::sleep(Duration::from_millis(5));
        });
    });
}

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

// The top of the accepted range (the ceiling MAX_PRECISION = 2^24); above it every call is refused (tests/ceiling).
const LIMIT_TIERS: [usize; 3] = [
    zenith_float_num::MAX_PRECISION - 64,
    zenith_float_num::MAX_PRECISION - 1,
    zenith_float_num::MAX_PRECISION,
];

fn cc() -> Result<Consts, String> {
    memory_watchdog();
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
/// `None` gives `+-Inf`, the library-wide `None` overflow today (NONE-GAP F-B; Jeff ruled `+-MAX`, queued for ZF-M27).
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

/// Storage width of a p-bit result (`RoundingMode::None` keeps it).
fn storage(p: usize) -> usize {
    p.div_ceil(64) * 64
}

/// The `RoundingMode::None` oracle for `v - c` with `0 < c` far below every rounding step (`bei = x^2/4 (1 - e)`,
/// `ber = 1 - d`): toward zero at the storage width, inexact. That is `v` rounded toward zero when `v` is not on the
/// storage grid, else the grid value just below `v` (`v - min_sub(w)` rounded toward zero), computed with plain
/// `add` / `sub`, which round correctly on the subnormal grid.
fn none_just_below(v: &ExactNum, p: usize) -> ExactNum {
    let w = storage(p);
    let r = ExactNum::add_ref(v, &ExactNum::from_word(0, 64), w, RoundingMode::ToZero);
    let mut out = if r.inexact() || r.is_zero() {
        r
    } else {
        ExactNum::sub_ref(&r, &min_sub(w), w, RoundingMode::ToZero)
    };
    out.set_inexact(true);
    out
}

/// `x^2 / 4` exactly (`x` of at most 64 bits).
fn quarter_square(x: &ExactNum, p: usize) -> ExactNum {
    let w = storage(p) + 320;
    ExactNum::mul_ref(x, x, w, RoundingMode::None).ldexp(-2, w, RoundingMode::None)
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
/// every p-bit mantissa at `p = 1..=6`, three scales, odd and even `nu`, every mode (`None` mirrors to itself).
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
                    for rm in MODES {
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
    if n != 63 * 3 * 4 * 7 * 2 {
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
                for rm in MODES {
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

/// `x_T(p) = (3T/2)^(2/3)`, `T = (EXPONENT_MAX + p + 17) ln 2`, at 192 bits: the point past which `Ai'` (and `Ai`)
/// certainly underflow at `p` bits (EXTRA-2).
fn airy_x_t(p: usize, cc: &mut Consts) -> Result<ExactNum, String> {
    let w = 192;
    let rm = RoundingMode::ToEven;
    let k = u64::try_from(zenith_float_num::EXPONENT_MAX)
        .ok()
        .and_then(|e| e.checked_add(p as u64 + 17))
        .ok_or("x_T exponent")?;
    let ln2 = ExactNum::from_word(2, 64).ln(w, rm, cc);
    let t = ExactNum::from_word(k, 64).mul(&ln2, w, rm);
    let u = t.mul(&num(3, -1), w, rm);
    let two_thirds = ExactNum::from_word(2, 64).div(&ExactNum::from_word(3, 64), w, rm);
    Ok(u.ln(w, rm, cc).mul(&two_thirds, w, rm).exp(w, rm, cc))
}

/// Review finding 5: just below `x_T(p)` (`x_T (1 - 2^-k)`, every mode, the tiers up to 8192 bits), `Ai'(x)` is a
/// negative finite value, not the underflow result; `Ai(x)` is positive and finite. (At `x_T (1 - 2^-k)` the value is
/// about `2^(-1.5 2^-k zeta_T / ln 2)` above the underflow point, far above it for `k <= 48`.)
#[test]
fn g2_just_below_the_underflow_point_all_modes() -> Result<(), String> {
    let mut cc = cc()?;
    let mut bad = Vec::new();
    for p in TIERS {
        let xt = airy_x_t(p, &mut cc)?;
        for k in [1i64, 8, 32, 48] {
            let x = ExactNum::sub_ref(
                &xt,
                &xt.ldexp_ref(-k, 192, RoundingMode::None),
                64,
                RoundingMode::Down,
            );
            for rm in MODES {
                let got = x.ai_prime(p, rm, &mut cc);
                let ok = !got.is_nan()
                    && !got.is_inf()
                    && !got.is_zero()
                    && got.is_negative()
                    && !same(&got, &underflow(true, p, rm));
                if !ok {
                    bad.push(format!(
                        "ai_prime p={p} x_T(1-2^-{k}) {rm:?}: {}",
                        show(&got)
                    ));
                }
                let got = x.ai(p, rm, &mut cc);
                let ok = !got.is_nan() && !got.is_inf() && !got.is_zero() && !got.is_negative();
                if !ok {
                    bad.push(format!("ai p={p} x_T(1-2^-{k}) {rm:?}: {}", show(&got)));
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

/// Review finding 5, the literal boundary: the library's certain-underflow point at `p = 64` is the 64-bit
/// `x_T = 0xa5833b1a02ee91bf 2^-22` (`airy_ai_underflow_certain`: `(3T/2)^(2/3)` rounded up at every step). One ulp
/// below it and at it the series answers, one ulp above the certificate does; `x_T` carries 17 bits of margin, so all
/// three are the underflow result of the right sign (`Ai' < 0`, `Ai > 0`), in every mode.
///
/// NONE-GAP F-C (pre-existing, 34e05aa3 gives the same): under `None` the series path (`x_T - 1ulp`, `x_T`) returns
/// the right value, `-0` / `+0` inexact (strict `None`: toward zero at the storage width, the true value being below
/// `min_positive`), but as a zero whose raw exponent field is `EXPONENT_MIN`; the certificate (`x_T + 1ulp`) and every
/// other mode give the canonical zero (raw exponent 0). Pinned as it is, not filtered, for the follow-up "None
/// underflow gap" in the PR #58 notes (with `min_positive(64) * 2^-10` at p = 65, mul/div).
#[test]
fn g2_literal_underflow_point_pins() -> Result<(), String> {
    let mut cc = cc()?;
    let mut bad = Vec::new();
    let p = 64;
    for (name, m) in [
        ("x_T-1ulp", 0xa583_3b1a_02ee_91be_u64),
        ("x_T", 0xa583_3b1a_02ee_91bf),
        ("x_T+1ulp", 0xa583_3b1a_02ee_91c0),
    ] {
        let x = num(m, -22);
        let series = name != "x_T+1ulp";
        for rm in MODES {
            if series && rm == RoundingMode::None {
                for (f, neg, got) in [
                    ("ai_prime", true, x.ai_prime(p, rm, &mut cc)),
                    ("ai", false, x.ai(p, rm, &mut cc)),
                ] {
                    let rp = got.as_raw_parts();
                    // NONE-GAP F-C: the value is the strict None one; the raw exponent is EXPONENT_MIN, not 0.
                    let ok = got.is_zero()
                        && got.is_negative() == neg
                        && got.inexact()
                        && rp.exponent == zenith_float_num::EXPONENT_MIN;
                    if !ok {
                        bad.push(format!(
                            "{f} {name} None (NONE-GAP F-C pin): {}",
                            show(&got)
                        ));
                    }
                }
                continue;
            }
            let got = x.ai_prime(p, rm, &mut cc);
            if !same(&got, &underflow(true, p, rm)) {
                bad.push(format!("ai_prime {name} {rm:?}: {}", show(&got)));
            }
            let got = x.ai(p, rm, &mut cc);
            if !same(&got, &underflow(false, p, rm)) {
                bad.push(format!("ai {name} {rm:?}: {}", show(&got)));
            }
        }
    }
    if bad.is_empty() {
        Ok(())
    } else {
        Err(format!("{} wrong: {:?}", bad.len(), bad))
    }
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

/// The refusal of the large-x window: `NaN(PrecisionRetryExhausted)`.
fn refused(v: &ExactNum) -> bool {
    v.is_nan() && v.err() == Some(zenith_float_num::Error::PrecisionRetryExhausted)
}

/// The `|nu| >= 2^29` cells of the large-x window (`x = T_old + 4ulp`, `2^61`, `T_old - ulp`) that the Debye path
/// (Dunster 2020 bound) answers, with the required `p = 64` result as [`show`] prints it. Non-Debye source (Jeff's
/// ruling 2026-12-08 05:24 CT: one non-Debye source per cell): the steepest-descent quadrature
/// `contract/gen_kelvin_held_oracle.py quad` (driver `contract/gen_kelvin_held_rows.sh`, log
/// 0527-zfuf-held53-quad.log), its `(P, degree 6)` and `(2P, degree 8)` passes rounding alike. A refusal fails.
const NU_LARGE_ORDER_VALUES: [(&str, &str); 20] = [
    (
        "ber_nu(Finite neg=false e=41 words=[8000000000000000] inexact=false) x=T_old+4ulp ToEven",
        "Finite neg=true e=4611686018427251467 words=[f02230709206f7e1] inexact=true",
    ),
    (
        "bei_nu(Finite neg=false e=41 words=[8000000000000000] inexact=false) x=T_old+4ulp ToEven",
        "Finite neg=true e=4611686018427251467 words=[b36c8db5b211be27] inexact=true",
    ),
    (
        "ber_nu(Finite neg=false e=41 words=[8000000000000000] inexact=false) x=2^61 ToEven",
        "Finite neg=true e=2352281411358066043 words=[feec59a754bd1de4] inexact=true",
    ),
    (
        "bei_nu(Finite neg=false e=41 words=[8000000000000000] inexact=false) x=2^61 ToEven",
        "Finite neg=false e=2352281411358066041 words=[8cb6d795f69575e2] inexact=true",
    ),
    (
        "ber_nu(Finite neg=true e=34 words=[c000000000000000] inexact=false) x=T_old-ulp ToEven",
        "Finite neg=true e=4611686018427387851 words=[d24904ea31009746] inexact=true",
    ),
    (
        "bei_nu(Finite neg=true e=34 words=[c000000000000000] inexact=false) x=T_old-ulp ToEven",
        "Finite neg=true e=4611686018427387852 words=[c79df80e6181717b] inexact=true",
    ),
    (
        "ber_nu(Finite neg=false e=34 words=[c000000000000000] inexact=false) x=T_old-ulp ToEven",
        "Finite neg=true e=4611686018427387851 words=[d24904ea31009746] inexact=true",
    ),
    (
        "bei_nu(Finite neg=false e=34 words=[c000000000000000] inexact=false) x=T_old-ulp ToEven",
        "Finite neg=true e=4611686018427387852 words=[c79df80e6181717b] inexact=true",
    ),
    (
        "ber_nu(Finite neg=false e=41 words=[8000000000000000] inexact=false) x=T_old-ulp ToEven",
        "Finite neg=true e=4611686018427251466 words=[f07aa6d2e5c977e2] inexact=true",
    ),
    (
        "bei_nu(Finite neg=false e=41 words=[8000000000000000] inexact=false) x=T_old-ulp ToEven",
        "Finite neg=false e=4611686018427251464 words=[eda0b1ad4e2fd36f] inexact=true",
    ),
    (
        "ber_nu(Finite neg=false e=41 words=[8000000000000000] inexact=false) x=T_old+4ulp Down",
        "Finite neg=true e=4611686018427251467 words=[f02230709206f7e1] inexact=true",
    ),
    (
        "bei_nu(Finite neg=false e=41 words=[8000000000000000] inexact=false) x=T_old+4ulp Down",
        "Finite neg=true e=4611686018427251467 words=[b36c8db5b211be28] inexact=true",
    ),
    (
        "ber_nu(Finite neg=false e=41 words=[8000000000000000] inexact=false) x=2^61 Down",
        "Finite neg=true e=2352281411358066043 words=[feec59a754bd1de5] inexact=true",
    ),
    (
        "bei_nu(Finite neg=false e=41 words=[8000000000000000] inexact=false) x=2^61 Down",
        "Finite neg=false e=2352281411358066041 words=[8cb6d795f69575e2] inexact=true",
    ),
    (
        "ber_nu(Finite neg=true e=34 words=[c000000000000000] inexact=false) x=T_old-ulp Down",
        "Finite neg=true e=4611686018427387851 words=[d24904ea31009746] inexact=true",
    ),
    (
        "bei_nu(Finite neg=true e=34 words=[c000000000000000] inexact=false) x=T_old-ulp Down",
        "Finite neg=true e=4611686018427387852 words=[c79df80e6181717c] inexact=true",
    ),
    (
        "ber_nu(Finite neg=false e=34 words=[c000000000000000] inexact=false) x=T_old-ulp Down",
        "Finite neg=true e=4611686018427387851 words=[d24904ea31009746] inexact=true",
    ),
    (
        "bei_nu(Finite neg=false e=34 words=[c000000000000000] inexact=false) x=T_old-ulp Down",
        "Finite neg=true e=4611686018427387852 words=[c79df80e6181717c] inexact=true",
    ),
    (
        "ber_nu(Finite neg=false e=41 words=[8000000000000000] inexact=false) x=T_old-ulp Down",
        "Finite neg=true e=4611686018427251466 words=[f07aa6d2e5c977e2] inexact=true",
    ),
    (
        "bei_nu(Finite neg=false e=41 words=[8000000000000000] inexact=false) x=T_old-ulp Down",
        "Finite neg=false e=4611686018427251464 words=[eda0b1ad4e2fd36e] inexact=true",
    ),
];

fn nu_large_order_values() -> Result<(), String> {
    let mut cc = cc()?;
    let cases = [
        // nu = +-2^29 at T_old+4ulp, nu = +-3 2^31, 2^32 at 2^61 and nu = 2^33 at T_old-ulp are served by the large-order Hankel path
        // (nu^2/x <= 32) since Unit B; their two-source values are rows of contract/kelvin_overflow_sign_rows.tsv.
        (
            "T_old+4ulp",
            num(0xfaf2329bd5c8356d + 4, -2),
            vec![num(1, 40)],
        ),
        ("2^61", num(1, 61), vec![num(1, 40)]),
        (
            "T_old-ulp",
            num(0xfaf2329bd5c8356c, -2),
            vec![num(3, 32).neg(), num(3, 32), num(1, 40)],
        ),
    ];
    let mut served = 0usize;
    // MODE-SUBSET mode-specific: the 20 sourced cells are ToEven and Down
    for rm in [RoundingMode::ToEven, RoundingMode::Down] {
        for (xn, xv, nus) in &cases {
            for nu in nus {
                for ber in [true, false] {
                    let v = if ber {
                        xv.kelvin_ber_nu(nu, 64, rm, &mut cc)
                    } else {
                        xv.kelvin_bei_nu(nu, 64, rm, &mut cc)
                    };
                    let what = format!(
                        "{}_nu({}) x={xn} {rm:?}",
                        if ber { "ber" } else { "bei" },
                        show(nu)
                    );
                    let got = show(&v);
                    let want = NU_LARGE_ORDER_VALUES
                        .iter()
                        .find(|(w, _)| *w == what)
                        .map(|(_, g)| *g)
                        .ok_or_else(|| format!("{what}: no sourced value listed"))?;
                    if got != want {
                        return Err(format!("{what}: got {got}, want {want}"));
                    }
                    served += 1;
                }
            }
        }
    }
    if served != NU_LARGE_ORDER_VALUES.len() {
        return Err(format!(
            "{served} cells served, {} listed",
            NU_LARGE_ORDER_VALUES.len()
        ));
    }
    Ok(())
}

/// EXTRA-1 refusals. In the window past the 10.61 range the expansion serves `p <= 2^16` and `|nu| < 2^29`; above
/// `p = 2^16` the window answers `NaN(PrecisionRetryExhausted)`, never a guess. `|nu| >= 2^29` in `[T_old, thr)` and
/// below `T_old`, where the 10.61 path's Hankel expansion gives up and that path would fall back to an `I_nu` power
/// series of about `x/2` terms (review finding 1, fix-check at fc4b7dc7), used to be refused quickly; since Unit B the
/// large-order paths serve those cells, and [`nu_large_order_values`] requires their sourced values.
#[test]
fn g3_window_refuses_past_its_precision_cap() -> Result<(), String> {
    let mut cc = cc()?;
    let x = num(0xfaf2329bd5c8356d + 4, -2);
    // MODE-SUBSET mode-specific: refusal is independent of rm; nearest and a directed mode suffice
    for rm in [RoundingMode::ToEven, RoundingMode::Down] {
        let v = x.kelvin_ber((1 << 16) + 1, rm, &mut cc);
        if !refused(&v) {
            return Err(format!("ber(T+4ulp) p=2^16+1 {rm:?}: {}", show(&v)));
        }
    }
    // Review finding 1 (fix-check at fc4b7dc7): |nu| >= 2^29 in [T_old, thr) and below T_old, where the 10.61 path's
    // Hankel expansion gives up (the cells next to it: g3_nu_band_values_against_golden), now the sourced values.
    // 34e05aa3 did not finish these in 60 s (fixpass sweep); the watchdog reports a case that runs into the I_nu
    // series instead of failing on it.
    let (tx, rx) = std::sync::mpsc::channel();
    std::thread::spawn(move || {
        let _ = tx.send(nu_large_order_values());
    });
    match test_time::wait_row(&rx, Duration::from_secs(10)) {
        Ok(r) => r?,
        Err(w) => return Err(format!("|nu| >= 2^29 cells did not return: {w:?}")),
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

// ---- reference values from tests/contract/g1g5_golden.tsv (mpmath, oracle-2026-10-30) ---------------------------

const GOLDEN: &str = include_str!("contract/g1g5_golden.tsv");

struct Gold {
    id: String,
    f: String,
    p: usize,
    args: Vec<ExactNum>,
    neg: bool,
    /// `None` for a `far` row (certainly past the zenith range), else the q-bit round-to-odd image.
    val: Option<ExactNum>,
}

fn golden(keep: impl Fn(&str, &str, usize) -> bool) -> Result<Vec<Gold>, String> {
    let mut out = Vec::new();
    for line in GOLDEN
        .lines()
        .filter(|l| !l.starts_with('#') && !l.is_empty())
    {
        let c: Vec<&str> = line.split('\t').collect();
        let [id, f, p, args, kind, sign, mant, exp] = c.as_slice() else {
            return Err(format!(
                "bad golden row {}",
                line.chars().take(80).collect::<String>()
            ));
        };
        let p: usize = p.parse().map_err(|e| format!("{id}: {e}"))?;
        if !keep(id, f, p) {
            continue;
        }
        let neg = *sign == "-";
        let val = if *kind == "far" {
            None
        } else {
            Some(parse_real(&format!(
                "{}{mant}p{exp}",
                if neg { "-" } else { "" }
            ))?)
        };
        out.push(Gold {
            id: id.to_string(),
            f: f.to_string(),
            p,
            args: args.split(' ').map(parse_real).collect::<Result<_, _>>()?,
            neg,
            val,
        });
    }
    Ok(out)
}

fn gold_eval(g: &Gold, rm: RoundingMode, cc: &mut Consts) -> Result<ExactNum, String> {
    let x = g.args.first().ok_or("no x")?;
    let nu = || g.args.get(1).ok_or("no nu");
    Ok(if g.f.ends_with("ber_nu") {
        x.kelvin_ber_nu(nu()?, g.p, rm, cc)
    } else if g.f.ends_with("bei_nu") {
        x.kelvin_bei_nu(nu()?, g.p, rm, cc)
    } else if g.f.ends_with("kelvin_ber") {
        x.kelvin_ber(g.p, rm, cc)
    } else if g.f.ends_with("kelvin_bei") {
        x.kelvin_bei(g.p, rm, cc)
    } else {
        return Err(format!("{}: not a Kelvin row ({})", g.id, g.f));
    })
}

/// The required result for a Kelvin golden row: a `far` row overflows with the reference sign (C99 7.12.1); a `val`
/// row is the q-bit round-to-odd image (`q = p + 100`) rounded once by plain `add` (which rounds correctly, and like
/// the true value for every `p <= q - 2`), at `p` bits in `rm`, or toward zero at the storage width for `None`;
/// always inexact.
fn gold_want(g: &Gold, rm: RoundingMode) -> ExactNum {
    match &g.val {
        None => overflow(g.neg, g.p, rm),
        Some(v) => {
            let (w, r) = if rm == RoundingMode::None {
                (storage(g.p), RoundingMode::ToZero)
            } else {
                (g.p, rm)
            };
            let mut out = ExactNum::add_ref(v, &ExactNum::from_word(0, 64), w, r);
            out.set_inexact(true);
            out
        }
    }
}

fn check_gold(
    rows: &[Gold],
    modes: &[RoundingMode],
    cc: &mut Consts,
    bad: &mut Vec<String>,
) -> Result<usize, String> {
    let mut n = 0;
    for g in rows {
        for &rm in modes {
            let got = gold_eval(g, rm, cc)?;
            let want = gold_want(g, rm);
            n += 1;
            if !same(&got, &want) {
                bad.push(format!(
                    "{} {} p={} {rm:?}: got {} want {}",
                    g.id,
                    g.f,
                    g.p,
                    show(&got),
                    show(&want)
                ));
            }
        }
    }
    Ok(n)
}

/// Review finding 8: the G1 and G3 audit rows against the independent mpmath references (not the library's own
/// mirror or its own nearest-mode sign), in all 7 modes (`None`: toward zero at the storage width).
#[test]
fn g1_g3_audit_rows_against_golden() -> Result<(), String> {
    let mut cc = cc()?;
    let rows = golden(|id, f, _| id.starts_with('c') && f.contains("kelvin"))?;
    let (g1, g3) = (
        rows.iter().filter(|g| g.f.ends_with("_nu")).count(),
        rows.iter().filter(|g| !g.f.ends_with("_nu")).count(),
    );
    if g1 != 4 || g3 != 58 {
        return Err(format!(
            "golden audit rows: G1 {g1} (want 4), G3 {g3} (want 58)"
        ));
    }
    let mut bad = Vec::new();
    let n = check_gold(&rows, &MODES, &mut cc, &mut bad)?;
    if bad.is_empty() {
        Ok(())
    } else {
        Err(format!("{} of {n} wrong:\n{}", bad.len(), bad.join("\n")))
    }
}

/// Review finding 1: `|nu|` at and below the large-x expansion's 2^29 cap (2^28, 3 2^27, 2^29 - 1) in
/// `[2^61, 2^62)` (2^61, one ulp below `T_old`, inside `[T_old, thr)`), against mpmath, every mode. Inside the
/// band (`|nu| >= 2^29`, `x < T_old`) the 10.61 path is Hankel-only and refuses only where that walk gives up,
/// as verified by the 312-cell sweep (served cells and refusals: `g3_nu_band_values_against_golden`,
/// `g3_window_refuses_past_its_precision_cap`).
#[test]
fn g3_nu_cap_values_against_golden() -> Result<(), String> {
    let mut cc = cc()?;
    let rows = golden(|id, _, _| id == "g3nucap")?;
    if rows.len() != 72 {
        return Err(format!("g3nucap rows {}", rows.len()));
    }
    let mut bad = Vec::new();
    let n = check_gold(&rows, &MODES, &mut cc, &mut bad)?;
    if bad.is_empty() {
        Ok(())
    } else {
        Err(format!("{} of {n} wrong:\n{}", bad.len(), bad.join("\n")))
    }
}

/// `ExactComplex::bessel_j_nu` carries the operands' inexact history (`inputs`: either operand): `J_0(0) = 1` is exact,
/// and the accumulated flag of the result is set exactly when `z` or `nu` already carried one (found by the
/// `||` -> `&&` mutant of the PR #58 fix-check commit, which moved this line).
#[test]
fn complex_bessel_j_nu_inherits_the_operand_flags() -> Result<(), String> {
    let mut cc = cc()?;
    for (z_flag, nu_flag) in [(false, false), (true, false), (false, true), (true, true)] {
        let mut z = ExactComplex::zero(64);
        let mut nu = ExactComplex::zero(64);
        z.set_inexact(z_flag);
        nu.set_inexact(nu_flag);
        let j = z.bessel_j_nu(&nu, 64, RoundingMode::ToEven, &mut cc);
        let want = z_flag || nu_flag;
        if j.inexact_accumulated() != want || j.inexact() {
            return Err(format!(
                "J_0(0) z_flag={z_flag} nu_flag={nu_flag}: accumulated {} (want {want}), per-op {}",
                j.inexact_accumulated(),
                j.inexact()
            ));
        }
    }
    Ok(())
}

/// Review finding 1 (fix-check at fc4b7dc7, red there: `NaN(PrecisionRetryExhausted)`): `|nu| >= 2^29` below `T_old`
/// is served as at 34e05aa3 wherever the 10.61 path's Hankel expansion finishes. `nu` in {2^29, -2^29, 2^30, 2^31,
/// 3 2^30} at 2^61 and one ulp below `T_old`, 3 2^30 + 1 at 2^61, and 2^32 one ulp below `T_old` (2^31 and 2^32 are
/// the served side of the measured give-up point), `p = 64`, against mpmath, every mode.
#[test]
fn g3_nu_band_values_against_golden() -> Result<(), String> {
    let mut cc = cc()?;
    let rows = golden(|id, _, _| id == "g3nuband")?;
    if rows.len() != 24 {
        return Err(format!("g3nuband rows {}", rows.len()));
    }
    let mut bad = Vec::new();
    let n = check_gold(&rows, &MODES, &mut cc, &mut bad)?;
    if bad.is_empty() {
        Ok(())
    } else {
        Err(format!("{} of {n} wrong:\n{}", bad.len(), bad.join("\n")))
    }
}

/// Review finding 1 (red at 419aa69e: `NaN(PrecisionRetryExhausted)`) and the p-cap boundary: `p = 2^16 + 1` below
/// `T_old` (2^61, 1.5 2^61, one 64-bit ulp below `T_old`) is served by the 10.61 path again; `p = 2^16` inside
/// `[T_old, thr)` by the expansion. Against mpmath; nearest only here (each 65537-bit value takes about a minute in a
/// debug build, so the six run in parallel); all 7 modes are in `tests/mpfr/audit_g1g5_mpfr.rs`.
#[test]
fn extra1_high_precision_pins_against_golden() -> Result<(), String> {
    let rows =
        golden(|id, _, p| (id == "x1p65537" && p == 65537) || (id == "g3p65536" && p == 65536))?;
    if rows.len() != 8 {
        return Err(format!("high-precision golden rows {}", rows.len()));
    }
    let results: Vec<Result<(usize, Vec<String>), String>> = std::thread::scope(|sc| {
        let hs: Vec<_> = rows
            .iter()
            .map(|g| {
                sc.spawn(move || -> Result<(usize, Vec<String>), String> {
                    let mut cc = cc()?;
                    let mut bad = Vec::new();
                    let n = check_gold(
                        std::slice::from_ref(g),
                        &[RoundingMode::ToEven],
                        &mut cc,
                        &mut bad,
                    )?;
                    Ok((n, bad))
                })
            })
            .collect();
        hs.into_iter()
            .map(|h| h.join().unwrap_or_else(|_| Err("thread panicked".into())))
            .collect()
    });
    let mut bad = Vec::new();
    let mut n = 0;
    for r in results {
        let (k, b) = r?;
        n += k;
        bad.extend(b);
    }
    if bad.is_empty() && n == 8 {
        Ok(())
    } else {
        Err(format!("{} of {n} wrong:\n{}", bad.len(), bad.join("\n")))
    }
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

/// The underflow cut of `bei` is exact. Odd `p`: `x = (1 - 2^-64) 2^e` with `2e - 2 = EXPONENT_MIN - p` gives
/// `bei(x)` in `(min_sub/2, min_sub)`, which nearest and away modes round to `min_sub`, not to the underflow zero.
/// Even `p` (review finding 7): the exact tie `x^2/4 = min_sub/2` (`x = 2^((EXPONENT_MIN - p + 1)/2)`), where `bei`
/// is just below the tie (zero in every mode but Up / FromZero), and the next `x` up (just above the tie: `min_sub`
/// in the nearest modes). Every mode, `ToOdd` included; `None` against the storage-width toward-zero oracle.
#[test]
fn g4_bei_tiny_at_the_underflow_cut() -> Result<(), String> {
    let mut cc = cc()?;
    let mut bad = Vec::new();
    let emin = zenith_float_num::EXPONENT_MIN;
    let mut cases: Vec<(usize, &str, ExactNum, bool)> = Vec::new(); // (p, label, x, above the half-way point)
    for p in [1usize, 31, 33, 53, 63, 65, 113, 127, 129, 4097] {
        let e = (emin - p as i64 + 2) / 2;
        cases.push((p, "cut", num(u64::MAX, e - 64), true));
    }
    for p in [2usize, 32, 64, 128, 4096] {
        let k = (emin - p as i64 + 1) / 2;
        cases.push((p, "tie", num(1, k), false));
        cases.push((p, "tie+ulp", num((1 << 63) + 1, k - 63), true));
    }
    for (p, label, x, above) in &cases {
        let p = *p;
        for rm in MODES {
            let want = match rm {
                RoundingMode::None => none_just_below(&quarter_square(x, p), p),
                RoundingMode::Down | RoundingMode::ToZero => underflow(false, p, rm),
                RoundingMode::Up | RoundingMode::FromZero => {
                    let mut m = min_sub(p);
                    m.set_inexact(true);
                    m
                }
                _ if *above => {
                    let mut m = min_sub(p);
                    m.set_inexact(true);
                    m
                }
                _ => underflow(false, p, rm),
            };
            let got = x.kelvin_bei(p, rm, &mut cc);
            if !same(&got, &want) || !got.inexact() {
                bad.push(format!(
                    "bei {label} p={p} {rm:?}: {} want {}",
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
                // `None`: toward zero at the storage width (review findings 2 and 6).
                let bei_none = none_just_below(&sq, p);
                let ber_none = none_just_below(&one(p), p);
                for rm in MODES {
                    if rm == RoundingMode::None {
                        let got = x.kelvin_bei(p, rm, &mut cc);
                        if !same(&got, &bei_none) || !got.inexact() {
                            bad.push(format!(
                                "bei p={p} x=2^{k} neg={neg} None: {} want {}",
                                show(&got),
                                show(&bei_none)
                            ));
                        }
                        let got = x.kelvin_ber(p, rm, &mut cc);
                        if !same(&got, &ber_none) || !got.inexact() {
                            bad.push(format!(
                                "ber p={p} x=2^{k} neg={neg} None: {} want {}",
                                show(&got),
                                show(&ber_none)
                            ));
                        }
                        continue;
                    }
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

/// Review findings 2 and 6: `bei` / `ber` for tiny `x` under `None` are the storage-width toward-zero values, inexact,
/// at small and word-aligned tiers and at the reported point (`p = 129`, `x = 2^-1000`, which gave `inexact = false`).
#[test]
fn g4_extra3_tiny_none_is_storage_toward_zero() -> Result<(), String> {
    let mut cc = cc()?;
    let mut bad = Vec::new();
    for p in [1usize, 8, 63, 64, 65, 128, 129, 1024] {
        let kmax = -(p as i64 / 2) - 34;
        for x in [
            num(1, -1000),
            num(3, kmax - 2),
            num(0xb504f333f9de6485, kmax - 64),
            num(5, -100000),
        ] {
            let want = none_just_below(&quarter_square(&x, p), p);
            let got = x.kelvin_bei(p, RoundingMode::None, &mut cc);
            if !same(&got, &want) || !got.inexact() {
                bad.push(format!(
                    "bei p={p} x={} None: {} want {}",
                    show(&x),
                    show(&got),
                    show(&want)
                ));
            }
            let want = none_just_below(&one(p), p);
            let got = x.kelvin_ber(p, RoundingMode::None, &mut cc);
            if !same(&got, &want) || !got.inexact() {
                bad.push(format!(
                    "ber p={p} x={} None: {} want {}",
                    show(&x),
                    show(&got),
                    show(&want)
                ));
            }
        }
    }
    if bad.is_empty() {
        Ok(())
    } else {
        Err(format!("{} wrong:\n{}", bad.len(), bad.join("\n")))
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
        // pown(x, 0) = 1 for every x, NaN included (review finding 3; IEEE 754-2019 9.2.1).
        for (ln, x) in &vals {
            for rm in MODES {
                let got = x.powi(0, p, rm);
                if !same(&got, &one(p)) {
                    bad.push(format!("powi({ln}, 0) p={p} {rm:?}: {}", show(&got)));
                }
                let got = x.powsi(0, p, rm);
                if !same(&got, &one(p)) {
                    bad.push(format!("powsi({ln}, 0) p={p} {rm:?}: {}", show(&got)));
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
                ("powi(NaN, 1)", nan.powi(1, p, rm)),
                ("powi(NaN, 2)", nan.powi(2, p, rm)),
                ("powsi(NaN, 1)", nan.powsi(1, p, rm)),
                ("powsi(NaN, -1)", nan.powsi(-1, p, rm)),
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

/// The IEEE 754-2019 9.2.1 `pown` sign rule at `x = +-0` and `x = +-inf`, `n != 0`: an odd `n` keeps the sign of `x`,
/// an even `n` gives `+`; a negative `n` swaps zero and infinity. `powsi(-inf, odd n < 0)` was `+0` (PR #58 fix pass,
/// found by `g5_powi_powsi_against_mpfr_pow_ui_si`; Spence decision: fixed here). Every odd/even, sign and
/// special combination, exhaustive at `p = 1..=8` and at the tiers, all 7 modes; zeros exact.
#[test]
fn g5_powi_powsi_signed_zero_and_infinity() -> Result<(), String> {
    let mut nz = ExactNum::from_word(0, 64);
    nz.set_sign(Sign::Neg);
    let specials = [
        ("+0", ExactNum::from_word(0, 64), false, false),
        ("-0", nz, false, true),
        ("+inf", INF_POS, true, false),
        ("-inf", INF_NEG, true, true),
    ];
    let ns: [i64; 10] = [1, 2, 3, 4, -1, -2, -3, -4, i64::MAX, i64::MIN];
    let un: [usize; 6] = [1, 2, 3, 4, usize::MAX, usize::MAX - 1];
    let mut bad = Vec::new();
    let mut n_checked = 0usize;
    let ps: Vec<usize> = (1..=8)
        .chain([31, 32, 33, 53, 63, 64, 65, 113, 127, 128, 129, 256, 1024, 4096])
        .collect();
    for p in ps {
        for rm in MODES {
            for (name, x, is_inf, neg) in &specials {
                // `n` odd keeps the sign; a negative `n` swaps zero and infinity.
                let mut check = |what: String, got: ExactNum, n_neg: bool, odd: bool| {
                    let want_inf = *is_inf != n_neg;
                    let want_neg = *neg && odd;
                    let ok = !got.is_nan()
                        && if want_inf { got.is_inf() } else { got.is_zero() && !got.inexact() }
                        && got.is_negative() == want_neg;
                    if !ok {
                        bad.push(format!(
                            "{what} p={p} {rm:?}: {} (want {}{})",
                            show(&got),
                            if want_neg { "-" } else { "+" },
                            if want_inf { "inf" } else { "0" }
                        ));
                    }
                    n_checked += 1;
                };
                for n in ns {
                    check(
                        format!("powsi({name}, {n})"),
                        x.powsi(n, p, rm),
                        n < 0,
                        n & 1 == 1,
                    );
                }
                for n in un {
                    check(
                        format!("powi({name}, {n})"),
                        x.powi(n, p, rm),
                        false,
                        n & 1 == 1,
                    );
                }
            }
        }
    }
    assert_eq!(n_checked, 22 * 7 * 4 * 16);
    if bad.is_empty() {
        Ok(())
    } else {
        Err(format!("{} wrong:\n{}", bad.len(), bad.join("\n")))
    }
}

// ---- the former 32-bit precision limit (constant results only, one value at a time) --------------------------------

#[test]
fn constant_results_at_the_former_32bit_limit() -> Result<(), String> {
    memory_watchdog();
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

// ---- Kelvin functions at large |nu| below the x >= 2^61 band (EDGE-kelvin-large-nu.md) -------------------------

#[path = "kelvin/large_nu_rows.rs"]
mod kelvin_large_nu_rows;
