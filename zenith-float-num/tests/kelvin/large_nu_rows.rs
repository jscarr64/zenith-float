//! `EDGE-kelvin-large-nu.md` rows as tests: Kelvin functions at large `|nu|` below the `x >= 2^61` band, where the
//! 10.61 path used to fall back to the `I_nu` power series without a cost bound (`nu >= 2^32`: a walk of up to
//! `u32::MAX` terms in `choose_n_0f1`; `nu` and `x` both near `2^20`: `Gamma(nu + 1)` at the 757,120-bit
//! cancellation-padded precision, about 25,000 exact Bernoulli numbers and gigabytes).
//!
//! Row kinds (`contract/kelvin_large_nu_rows.tsv`, values from Arb (python-flint 3.6.0) with a second source:
//! Debye DLMF 10.19.3, mpmath 1.3.0 `besselj` / `besselk`, the reflection DLMF 10.4.1 or DLMF 10.4.7):
//! * `value`: two sources agree; the p-bit ToEven result bit for bit, inexact, within the time budget.
//! * `pin`: one source (Arb) that the library already matched; kept bit for bit.
//! * `refuse`: no validated oracle; `NaN(PrecisionRetryExhausted)` within the refusal limit.
//! * `value_pending_unit_b`: two sources agree, so the value is the required result, but the library has no
//!   bounded method there yet (`nu >= 2^32` at `x = 2^60`, `nu = 2^19..2^21` near `x = 2^18`, `nu >= 2^31` at
//!   `x = 2^20`; the large-order path is pending). Such a row must not hang
//!   (a value bit for bit, or `NaN(PrecisionRetryExhausted)` within the refusal limit), a refusal is reported as
//!   `PENDING`, and the set of pending rows is pinned to [`PENDING_ROWS`] so no row joins it silently.
//!
//! Each row runs on its own thread and waits through `test_time::wait_row`: release step, a row fails at its limit
//! ([`VALUE_LIMIT`], or [`REFUSE_LIMIT`] for a refusal); debug build, the limit is not enforced and the wait stops at
//! the hang watchdog (limit x `test_time::DEBUG_WATCHDOG_FACTOR`), so a row that does not return fails the test
//! instead of hanging it in both builds.

use super::{cc, memory_watchdog};
use std::sync::mpsc;
use std::time::{Duration, Instant};
use zenith_float_num::{Error, ExactNum, RawKind, RoundingMode, Sign};
use zenith_float_testkit::test_time;

/// The rows whose sourced value is still pending (`value_pending_unit_b`), as `id func`.
const PENDING_ROWS: [&str; 26] = [
    "nu=2^31,x=2^20 ber",
    "nu=2^31,x=2^20 bei",
    "nu=2^32,x=2^20 ber",
    "nu=2^32,x=2^20 bei",
    "nu=2^40,x=2^20 ber",
    "nu=2^40,x=2^20 bei",
    "nu=2^19,x=2^18 ber",
    "nu=2^19,x=2^18 bei",
    "nu=2^20,x=2^18 ber",
    "nu=2^20,x=2^18 bei",
    "nu=2^20,x=257*2^10 ber",
    "nu=2^20,x=257*2^10 bei",
    "nu=2^21,x=2^18 ber",
    "nu=2^21,x=2^18 bei",
    "nu=2^21,x=2^19 ber",
    "nu=2^21,x=2^19 bei",
    "nu=2^32-1,x=2^60 ber",
    "nu=2^32-1,x=2^60 bei",
    "nu=2^32,x=2^60 ber",
    "nu=2^32,x=2^60 bei",
    "nu=2^32+1,x=2^60 ber",
    "nu=2^32+1,x=2^60 bei",
    "nu=2^36,x=2^60 ber",
    "nu=2^36,x=2^60 bei",
    "nu=-2^32,x=2^60 ber",
    "nu=-2^32,x=2^60 bei",
];

const ROWS: &str = include_str!("../contract/kelvin_large_nu_rows.tsv");

/// Release-step limit for a row that computes a value (the slowest value row takes about 1.1 s).
const VALUE_LIMIT: Duration = Duration::from_secs(10);

/// Release-step limit for a refusal: it is decided before any series is summed.
const REFUSE_LIMIT: Duration = Duration::from_secs(2);

struct Row<'a> {
    id: &'a str,
    func: &'a str,
    nu: &'a str,
    x: &'a str,
    p: usize,
    kind: &'a str,
    want: Option<(bool, u128, i64)>,
}

fn rows() -> Result<Vec<Row<'static>>, String> {
    let mut out = Vec::new();
    for line in ROWS
        .lines()
        .filter(|l| !l.starts_with('#') && !l.is_empty())
    {
        let f: Vec<&str> = line.split('\t').collect();
        if f.len() != 10 {
            return Err(format!("bad row {line}"));
        }
        let p = f[4].parse::<usize>().map_err(|e| format!("{line}: {e}"))?;
        let want = if f[6] == "-" {
            None
        } else {
            let m = u128::from_str_radix(f[7], 16).map_err(|e| format!("{line}: {e}"))?;
            let e = f[8].parse::<i64>().map_err(|e| format!("{line}: {e}"))?;
            Some((f[6] == "1", m, e))
        };
        out.push(Row {
            id: f[0],
            func: f[1],
            nu: f[2],
            x: f[3],
            p,
            kind: f[5],
            want,
        });
    }
    Ok(out)
}

/// `m * 2^e` from "m,e", exact.
fn spec(s: &str) -> Result<ExactNum, String> {
    let (m, e) = s.split_once(',').ok_or_else(|| format!("bad spec {s}"))?;
    let m = m.parse::<i128>().map_err(|e| format!("{s}: {e}"))?;
    let e = e.parse::<i64>().map_err(|e| format!("{s}: {e}"))?;
    let mag = u64::try_from(m.unsigned_abs()).map_err(|e| format!("{s}: {e}"))?;
    let mut v = ExactNum::from_word(mag, 64);
    if e != 0 {
        v = v.ldexp(e, 64, RoundingMode::None);
    }
    if m < 0 {
        v.set_sign(Sign::Neg);
    }
    Ok(v)
}

/// What a row returned: NaN with its error, or a finite value `(-1)^neg M 2^E` (normalised, odd `M`) and its
/// inexact flag.
#[derive(Debug, PartialEq)]
enum Got {
    NaN(Option<Error>),
    Finite(bool, u128, i64, bool),
    Other(String),
}

fn got_of(v: &ExactNum) -> Got {
    let rp = v.as_raw_parts();
    match rp.kind {
        RawKind::NaN => Got::NaN(v.err()),
        RawKind::Finite => {
            if rp.words.len() > 2 {
                return Got::Other(format!("{} words", rp.words.len()));
            }
            let mut m: u128 = 0;
            for w in rp.words.iter().rev() {
                m = (m << 64) | u128::from(*w);
            }
            let mut e = rp.exponent - rp.precision as i64;
            while m != 0 && m & 1 == 0 {
                m >>= 1;
                e += 1;
            }
            Got::Finite(rp.negative, m, e, v.inexact())
        }
        other => Got::Other(format!("{other:?} neg={}", rp.negative)),
    }
}

fn run(r: &Row<'_>, limit: Duration) -> Result<(Got, Duration), String> {
    let (nu, x) = (spec(r.nu)?, spec(r.x)?);
    let (func, p) = (r.func.to_owned(), r.p);
    let (tx, rx) = mpsc::channel();
    let t0 = Instant::now();
    std::thread::spawn(move || {
        let res = cc().map(|mut c| {
            let v = match func.as_str() {
                "ber" => x.kelvin_ber_nu(&nu, p, RoundingMode::ToEven, &mut c),
                "bei" => x.kelvin_bei_nu(&nu, p, RoundingMode::ToEven, &mut c),
                "ker" => x.kelvin_ker_nu(&nu, p, RoundingMode::ToEven, &mut c),
                _ => x.kelvin_kei_nu(&nu, p, RoundingMode::ToEven, &mut c),
            };
            got_of(&v)
        });
        let _ = tx.send(res);
    });
    match test_time::wait_row(&rx, limit) {
        Ok(Ok(g)) => Ok((g, t0.elapsed())),
        Ok(Err(e)) => Err(e),
        Err(test_time::RowWait::Hang) => Err(format!(
            "hang watchdog (debug): no result within {:?}",
            test_time::wait_row_budget(limit)
        )),
        Err(w) => Err(format!("no result within {limit:?} ({w:?})")),
    }
}

fn check(kinds: &[&str]) -> Result<(), String> {
    memory_watchdog();
    let (slow, fast) = (
        test_time::budget(VALUE_LIMIT)?,
        test_time::budget(REFUSE_LIMIT)?,
    );
    let mut bad = Vec::new();
    let mut n = 0usize;
    for r in rows()?.iter().filter(|r| kinds.contains(&r.kind)) {
        n += 1;
        let budget = if r.kind == "refuse" { fast } else { slow };
        let label = format!("{} {} p={} [{}]", r.id, r.func, r.p, r.kind);
        let verdict = match (run(r, budget), r.want) {
            (Err(e), _) => Err(e),
            (Ok((Got::NaN(Some(Error::PrecisionRetryExhausted)), t)), _)
                if r.kind == "refuse" || r.kind == "value_pending_unit_b" =>
            {
                if test_time::within(t, REFUSE_LIMIT) {
                    Ok(())
                } else {
                    Err(format!("refused after {t:?}, past {fast:?}"))
                }
            }
            (Ok((Got::Finite(neg, m, e, inexact), _)), Some((wn, wm, we)))
                if r.kind != "refuse" && neg == wn && m == wm && e == we && inexact =>
            {
                Ok(())
            }
            (Ok((g, t)), w) => Err(format!("got {g:?} after {t:?}, want {w:?}")),
        };
        match verdict {
            Ok(()) if r.kind == "value_pending_unit_b" => {
                eprintln!(
                    "PENDING {label}: value required, library refuses (large-order path pending)"
                )
            }
            Ok(()) => eprintln!("ok   {label}"),
            Err(e) => {
                eprintln!("FAIL {label}: {e}");
                bad.push(format!("{label}: {e}"));
            }
        }
    }
    if n == 0 {
        return Err(format!("no rows of kinds {kinds:?}"));
    }
    if bad.is_empty() {
        Ok(())
    } else {
        Err(format!(
            "{} of {n} rows failed:\n{}",
            bad.len(),
            bad.join("\n")
        ))
    }
}

/// Two-source values and single-source pins: bit for bit, inexact, within the value limit.
#[test]
fn kelvin_large_nu_value_rows() -> Result<(), String> {
    check(&["value", "pin"])
}

/// No validated oracle: a fast `NaN(PrecisionRetryExhausted)`.
#[test]
fn kelvin_large_nu_no_answer_rows() -> Result<(), String> {
    check(&["refuse"])
}

/// Two sources agree beyond the bounded methods (`nu >= 2^32` at `x = 2^60`, `nu = 2^19..2^21` near `x = 2^18`,
/// `nu >= 2^31` at `x = 2^20`):
/// the sourced value is required and
/// still pending. These rows must not hang, and exactly the [`PENDING_ROWS`] carry the pending kind.
#[test]
fn kelvin_large_nu_value_pending_rows() -> Result<(), String> {
    let mut listed: Vec<String> = rows()?
        .iter()
        .filter(|r| r.kind == "value_pending_unit_b")
        .map(|r| format!("{} {}", r.id.replace('_', " "), r.func))
        .collect();
    let mut want: Vec<String> = PENDING_ROWS.iter().map(|s| (*s).to_owned()).collect();
    listed.sort();
    want.sort();
    if listed != want {
        return Err(format!("pending rows changed: {listed:?}, pinned {want:?}"));
    }
    check(&["value_pending_unit_b"])
}
