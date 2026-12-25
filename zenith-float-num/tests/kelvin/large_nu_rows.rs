//! `EDGE-kelvin-large-nu.md` rows as tests: Kelvin functions at large `|nu|` below the `x >= 2^61` band, where the
//! 10.61 path used to fall back to the `I_nu` power series without a cost bound (`nu >= 2^32`: a walk of up to
//! `u32::MAX` terms in `choose_n_0f1`; `nu` and `x` both near `2^20`: `Gamma(nu + 1)` at the 757,120-bit
//! cancellation-padded precision, about 25,000 exact Bernoulli numbers and gigabytes).
//!
//! Row kinds (`contract/kelvin_large_nu_rows.tsv`, values from Arb (python-flint 3.6.0) with a second source:
//! Debye DLMF 10.19.3, mpmath 1.3.0 `besselj` / `besselk`, the reflection DLMF 10.4.1 or DLMF 10.4.7):
//! * `value`: two sources agree, or (the large-order cells the Debye path serves; Jeff's ruling 2026-12-08 05:24 CT:
//!   at least one non-Debye source per cell) the steepest-descent quadrature `contract/gen_kelvin_held_oracle.py quad`
//!   gives the value, its two passes rounding alike (source column `quad ...`); the p-bit ToEven result bit for bit,
//!   inexact, within the time budget. Past the exponent range the row is `M_hex = Inf` or `Zero` with the sign from
//!   the quadrature (its `log2|v|` in the source column shows the cell is past the range): the signed ToEven result.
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

use super::{cc, max_p, memory_watchdog, min_sub};
use std::sync::mpsc;
use std::time::{Duration, Instant};
use zenith_float_num::{Error, ExactNum, RawKind, RoundingMode, Sign};
use zenith_float_testkit::test_time;

/// The rows whose sourced value is still pending (`value_pending_unit_b`), as `id func`.
const PENDING_ROWS: [&str; 0] = [];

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
    /// Past the exponent range: the sign and `Inf` or `Zero`.
    past: Option<(bool, &'a str)>,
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
        let past = matches!(f[7], "Inf" | "Zero").then(|| (f[6] == "1", f[7]));
        let want = if f[6] == "-" || past.is_some() {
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
            past,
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
            (Ok((Got::Other(g), _)), None)
                if r.kind == "value"
                    && r.past.is_some_and(|(neg, k)| g == format!("{k} neg={neg}")) =>
            {
                Ok(())
            }
            (Ok((g, t)), w) => Err(format!(
                "got {g:?} after {t:?}, want {:?}",
                w.map(|v| format!("{v:?}"))
                    .or(r.past.map(|v| format!("{v:?}")))
            )),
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
    if listed.is_empty() {
        return Ok(());
    }
    check(&["value_pending_unit_b"])
}

// ---- Past and near the exponent range: the sign of an overflow or underflow, every mode ------------------------

/// `contract/kelvin_overflow_sign_rows.tsv`: ber/bei/ker/kei at `nu = +-2^16 .. +-2^32`, `x = 2^60 .. 2^62`, p = 64,
/// the required result in each of the 7 modes (finite values just below the overflow, certain overflow by mode,
/// underflow by the contract). The sign of a value past the exponent range used to come from the leading phase of
/// DLMF 10.67 alone, which is wrong once `nu^2/x` is not small (`bei_{2^32}(2^62)` gave `-Inf`, the value is
/// `+Inf`). `HELD-FB`: a `None` overflow is ruled signed `MAX` (NONE-GAP F-B, queued); the library's signed `Inf`
/// is held by count, and its sign is still checked.
const OVF_ROWS: &str = include_str!("../contract/kelvin_overflow_sign_rows.tsv");

const OVF_MODES: [RoundingMode; 7] = [
    RoundingMode::ToEven,
    RoundingMode::ToOdd,
    RoundingMode::Up,
    RoundingMode::Down,
    RoundingMode::ToZero,
    RoundingMode::FromZero,
    RoundingMode::None,
];

/// `None` overflow cells held under NONE-GAP F-B (38 overflow rows: 36, plus ber/bei at `nu = 2^40`, `x = 2^62` now served).
const OVF_HELD_FB: usize = 38;

/// The rows whose sourced value is still pending, as `id func`: finite `nu = +-2^32` at `x = 2^60`, `2^61`, and
/// `nu = 2^40` at `x = 2^62` (`nu^2/x = 2^18`: no certified sign yet; the leading-phase sign it used to take was
/// wrong for ber and kei there, Arb 400000 bits and Debye agreeing). Ruling 2026-12-08 01:01 CT: pinned as value
/// required; the branch goes to no PR while any row is pending.
const OVF_PENDING_ROWS: [&str; 0] = [];

/// A result as the table writes it: `F neg m e` (odd `m`, value `m 2^e`), `Inf neg`, `Zero neg`, or the NaN; and
/// whether it is flagged inexact (an infinity carries no flag).
fn ovf_canon(v: &ExactNum) -> (String, bool) {
    let rp = v.as_raw_parts();
    let neg = u8::from(rp.negative);
    let s = match got_of(v) {
        Got::Finite(_, m, e, _) => format!("F {neg} {m:x} {e}"),
        Got::NaN(err) => format!("NaN {err:?}"),
        Got::Other(_) => match &rp.kind {
            RawKind::Inf => format!("Inf {neg}"),
            RawKind::Zero => format!("Zero {neg}"),
            other => format!("{other:?} {neg}"),
        },
    };
    (s, v.inexact() || matches!(rp.kind, RawKind::Inf))
}

fn ovf_eval(func: &str, nu: &ExactNum, x: &ExactNum, rm: RoundingMode) -> Result<ExactNum, String> {
    let mut c = cc()?;
    Ok(match func {
        "ber" => x.kelvin_ber_nu(nu, 64, rm, &mut c),
        "bei" => x.kelvin_bei_nu(nu, 64, rm, &mut c),
        "ker" => x.kelvin_ker_nu(nu, 64, rm, &mut c),
        _ => x.kelvin_kei_nu(nu, 64, rm, &mut c),
    })
}

/// One row, all modes, on its own thread; `Ok` carries the per-mode results.
fn ovf_run(func: &str, nu: &str, x: &str, limit: Duration) -> Result<Vec<(String, bool)>, String> {
    let (nu, x) = (spec(nu)?, spec(x)?);
    let func = func.to_owned();
    let (tx, rx) = mpsc::channel();
    std::thread::spawn(move || {
        let res: Result<Vec<(String, bool)>, String> = OVF_MODES
            .iter()
            .map(|&rm| ovf_eval(&func, &nu, &x, rm).map(|v| ovf_canon(&v)))
            .collect();
        let _ = tx.send(res);
    });
    match test_time::wait_row(&rx, limit) {
        Ok(r) => r,
        Err(test_time::RowWait::Hang) => Err(format!(
            "hang watchdog (debug): no result within {:?}",
            test_time::wait_row_budget(limit)
        )),
        Err(w) => Err(format!("no result within {limit:?} ({w:?})")),
    }
}

/// `contract/kelvin_large_nu_modes.tsv`: the large-order rows below the exponent range (`nu = 2^19 .. 2^40` at
/// `x = 2^18 .. 2^20`, `nu = +-2^32 .. 2^36` at `x = 2^60`), ber/bei at p = 64 in every mode, in the same layout as
/// [`OVF_ROWS`]: the power series with measured cancellation, or Arb, with Debye DLMF 10.19.3 as the second source.
const MODES_ROWS: &str = include_str!("../contract/kelvin_large_nu_modes.tsv");

/// Release-step limit for one [`MODES_ROWS`] row in all 7 modes (the slowest, `nu = 2^20` at `x = 257 2^10`, takes
/// about 2.3 s per mode).
const MODES_LIMIT: Duration = Duration::from_secs(30);

/// Every row of [`OVF_ROWS`] in every mode: the required result (inexact), a pending row's quick refusal, or a held
/// `None` overflow as the signed infinity of the right sign.
#[test]
fn kelvin_overflow_sign_rows() -> Result<(), String> {
    check_mode_table(OVF_ROWS, &OVF_PENDING_ROWS, OVF_HELD_FB, 268, VALUE_LIMIT)
}

/// Every row of [`MODES_ROWS`] in every mode, bit for bit and inexact.
#[test]
fn kelvin_large_nu_mode_rows() -> Result<(), String> {
    check_mode_table(MODES_ROWS, &[], 0, 26, MODES_LIMIT)
}

fn check_mode_table(
    table: &str,
    pinned: &[&str],
    held_fb: usize,
    n_rows: usize,
    row_limit: Duration,
) -> Result<(), String> {
    memory_watchdog();
    let limit = test_time::budget(row_limit)?;
    let (mut bad, mut held, mut n) = (Vec::new(), 0usize, 0usize);
    let mut pending = Vec::new();
    for line in table
        .lines()
        .filter(|l| !l.starts_with('#') && !l.is_empty())
    {
        let f: Vec<&str> = line.split('\t').collect();
        if f.len() != 14 {
            return Err(format!("bad row {line}"));
        }
        let (id, func, kind) = (f[0], f[1], f[5]);
        let label = format!("{id} {func} [{} {kind}]", f[4]);
        let got = match ovf_run(func, f[2], f[3], limit) {
            Ok(g) => g,
            Err(e) => {
                eprintln!("FAIL {label}: {e}");
                bad.push(format!("{label}: {e}"));
                continue;
            }
        };
        if kind == "value_pending_unit_b" {
            pending.push(format!("{id} {func}"));
        }
        for ((rm, want), (g, inexact)) in OVF_MODES.iter().zip(&f[6..13]).zip(&got) {
            n += 1;
            let ok = if kind == "value_pending_unit_b" && g == "NaN Some(PrecisionRetryExhausted)" {
                true
            } else if let Some(ruled) = want.strip_prefix("HELD-FB ") {
                // The ruled signed MAX, or today's signed Inf of the same sign (NONE-GAP F-B, held by count).
                let inf = format!("Inf {}", &ruled[2..3]);
                if *g == inf {
                    held += 1;
                }
                (g == ruled && *inexact) || *g == inf
            } else {
                want.split('|').any(|w| w == g) && *inexact
            };
            if !ok {
                eprintln!("FAIL {label} {rm:?}: got {g} (inexact {inexact}), want {want}");
                bad.push(format!("{label} {rm:?}: got {g}, want {want}"));
            }
        }
    }
    let mut want_pending: Vec<String> = pinned.iter().map(|s| (*s).to_owned()).collect();
    pending.sort();
    want_pending.sort();
    if pending != want_pending {
        bad.push(format!(
            "pending rows changed: {pending:?}, pinned {want_pending:?}"
        ));
    }
    if held != held_fb {
        bad.push(format!("held NONE-GAP F-B cells: {held}, pinned {held_fb}"));
    }
    if n != n_rows * 7 {
        bad.push(format!("{n} cells, want {}", n_rows * 7));
    }
    eprintln!(
        "kelvin mode rows: {n} cells, {held} held (F-B), {} failed",
        bad.len()
    );
    if bad.is_empty() {
        Ok(())
    } else {
        Err(format!("{} failures:\n{}", bad.len(), bad.join("\n")))
    }
}

/// Past `x = 2^200000` the sign of the trig factor would need about `x` bits of `π`, so `kelvin_asymp_trig_neg` gives
/// up (`xe > 200_000`) and ker/kei answer the certain underflow as `+0` (inexact, no invented sign for a directed
/// `min_positive`) in every mode (all 7 checked), at once. At `xe = 200_000` (`x = 2^199999`) the sign is still computed: `ker_0` and
/// `kei_0` are both positive there (`cos θ = 0.290`, `−sin θ = 0.957`, `θ = x/√2 + π/8`, mpmath 1.3.0 at 200400
/// bits), so `Up` gives `+min_positive`. A guard at `xe >= 200_000` would give `+0` there; one that only fired at
/// `xe == 200_000` would compute a signed result at `x = 2^250000`.
#[test]
fn kelvin_k_past_sign_reach() -> Result<(), String> {
    memory_watchdog();
    let limit = test_time::budget(Duration::from_secs(60))?;
    let (tx, rx) = mpsc::channel();
    std::thread::spawn(move || {
        let res = cc().map(|mut c| {
            let t0 = Instant::now();
            let far = ExactNum::from_word(1, 64).ldexp(250_000, 64, RoundingMode::None);
            let edge = ExactNum::from_word(1, 64).ldexp(199_999, 64, RoundingMode::None);
            let mut out = Vec::new();
            for rm in OVF_MODES {
                out.push(ovf_canon(&far.kelvin_ker(64, rm, &mut c)));
                out.push(ovf_canon(&far.kelvin_kei(64, rm, &mut c)));
            }
            let t1 = Instant::now();
            out.push(ovf_canon(&edge.kelvin_ker(64, RoundingMode::Up, &mut c)));
            out.push(ovf_canon(&edge.kelvin_kei(64, RoundingMode::Up, &mut c)));
            eprintln!(
                "sign reach: past {:?}, at xe = 200000 {:?}",
                t1 - t0,
                t1.elapsed()
            );
            out
        });
        let _ = tx.send(res);
    });
    let got = match test_time::wait_row(&rx, limit) {
        Ok(r) => r?,
        Err(w) => {
            return Err(format!(
                "ker/kei past the sign reach did not return within {limit:?} ({w:?})"
            ))
        }
    };
    let zero = ("Zero 0".to_owned(), true);
    let min = || ("F 0 1 -4611686018427387967".to_owned(), true);
    let mut want = vec![zero; 14];
    want.extend([min(), min()]);
    if got == want {
        Ok(())
    } else {
        Err(format!("got {got:?}, want {want:?}"))
    }
}

/// `kelvin_asymp_trig_neg` takes `θ = ξ + (ν/2 ∓ 1/8)π`, with `ν·π/2` written `ν·π·2^-1`. Order 0 and `ν = 2^k`
/// (`k ≥ 2`), the only orders the other past-range rows use, have `νπ/2 ≡ 0 (mod 2π)`, so a wrong power of two there
/// (`ν·π·2`) changes nothing. At `ν = 1, 2, 3` it shifts θ by `−π/2`, `−π` and `+π/2` (mod 2π), so the sign of
/// ber, bei, ker or kei flips wherever the shifted factor has the other sign.
///
/// Rows `(fn, ν, j, negative)` at `x = 2^62 + j`, `ToEven`: ber and bei overflow to a signed `Inf`, ker and kei
/// underflow to a signed `Zero`. Each `j` is the first one where the true and the shifted leading factor (below)
/// both have `|·| > 0.15` and opposite signs. The leading factors are `cos θ` (ber, ker), `sin θ` (bei) and
/// `−sin θ` (kei), `θ = ξ + νπ/2 − π/8` (ber, bei) or `+ π/8` (ker, kei), `ξ = x/√2`; the Hankel corrections are
/// `O(ν²/x) = 2^-60`. mpmath 1.3.0 at 700 bits (true / shifted): ber ν=1 j=2 −0.6558 / +0.7549; bei ν=1 j=0 +0.7655 /
/// −0.6434; ker ν=1 j=1 −0.7128 / +0.7013; kei ν=1 j=3 +0.5947 / −0.8039; ν=2 ber j=0 −0.7655 / +0.7655, bei j=0
/// +0.6434 / −0.6434, ker j=0 −0.9963 / +0.9963, kei j=1 +0.7128 / −0.7128; ν=3 ber j=0 −0.6434 / +0.7655, bei j=2
/// −0.7549 / +0.6558, ker j=3 +0.8039 / −0.5947, kei j=1 +0.7013 / −0.7128. The phase formulas match mpmath's own
/// `besselj`/`besselk` signs for ν = 1, 2, 3 and x = 100, 200, 400 on all 36 rows with `|factor| > 0.2` (the
/// `ker + i kei = e^{−νπi/2} K_ν(x e^{πi/4})` of DLMF 10.61.2).
#[test]
fn kelvin_past_range_sign_at_small_orders() -> Result<(), String> {
    memory_watchdog();
    const ROWS: [(&str, u64, u64, bool); 12] = [
        ("ber", 1, 2, true),
        ("bei", 1, 0, false),
        ("ker", 1, 1, true),
        ("kei", 1, 3, false),
        ("ber", 2, 0, true),
        ("bei", 2, 0, false),
        ("ker", 2, 0, true),
        ("kei", 2, 1, false),
        ("ber", 3, 0, true),
        ("bei", 3, 2, true),
        ("ker", 3, 3, false),
        ("kei", 3, 1, false),
    ];
    let limit = test_time::budget(Duration::from_secs(60))?;
    let (tx, rx) = mpsc::channel();
    std::thread::spawn(move || {
        let res = (|| -> Result<Vec<(String, bool)>, String> {
            let mut out = Vec::new();
            for (f, nu, j, _) in ROWS {
                let x = ExactNum::from_word((1u64 << 62) + j, 64);
                let v = ovf_eval(f, &ExactNum::from_word(nu, 64), &x, RoundingMode::ToEven)?;
                out.push(ovf_canon(&v));
            }
            Ok(out)
        })();
        let _ = tx.send(res);
    });
    let got = match test_time::wait_row(&rx, limit) {
        Ok(r) => r?,
        Err(w) => {
            return Err(format!(
                "past-range rows at nu = 1, 2, 3 did not return within {limit:?} ({w:?})"
            ))
        }
    };
    let want: Vec<(String, bool)> = ROWS
        .iter()
        .map(|&(f, _, _, neg)| {
            let kind = if f == "ber" || f == "bei" { "Inf" } else { "Zero" };
            (format!("{kind} {}", u8::from(neg)), true)
        })
        .collect();
    if got == want {
        Ok(())
    } else {
        Err(format!("got {got:?}, want {want:?}"))
    }
}

/// One `kelvin_*_nu` call on its own thread (`nu` signed through `neg`), so a stuck row fails at `limit`.
fn hq_eval(
    func: &str,
    x: u64,
    nu: u64,
    neg: bool,
    p: usize,
    limit: Duration,
) -> Result<ExactNum, String> {
    let (tx, rx) = mpsc::channel();
    let name = func.to_owned();
    std::thread::spawn(move || {
        let res = cc().map(|mut c| {
            let x = ExactNum::from_word(x, 64);
            let nu = ExactNum::from_word(nu, 64);
            let nu = if neg { -nu } else { nu };
            match name.as_str() {
                "ber" => x.kelvin_ber_nu(&nu, p, RoundingMode::ToEven, &mut c),
                "bei" => x.kelvin_bei_nu(&nu, p, RoundingMode::ToEven, &mut c),
                "ker" => x.kelvin_ker_nu(&nu, p, RoundingMode::ToEven, &mut c),
                _ => x.kelvin_kei_nu(&nu, p, RoundingMode::ToEven, &mut c),
            }
        });
        let _ = tx.send(res);
    });
    match test_time::wait_row(&rx, limit) {
        Ok(r) => r,
        Err(w) => Err(format!(
            "{func} x={x} nu={nu} p={p} did not return within {limit:?} ({w:?})"
        )),
    }
}

/// The gate and the precision cap of `kelvin_hankel_q` (catalog.rs, `if !matches!(x.exponent(), Some(61 | 62))
/// || !nu.exponent().is_some_and(|e| e > 29)` and `if p > KELVIN_LARGE_X_MAX_P`). Inside the gate (`x` exponent
/// 61 or 62, i.e. `2^60 ≤ x < 2^62`; `|nu|` exponent ≥ 30, i.e. `|nu| ≥ 2^29`) a destination precision above
/// `2^16` is refused at once with `NaN(PrecisionRetryExhausted)`. At or below `2^16` the Hankel sum needs more
/// terms as `p` grows (about `p / log2(x/ν²)` past `x/ν²`); past `KELVIN_SIGN_MAX_TERMS = 512` terms
/// `kelvin_hankel_sum` gives `None` and `kelvin_hankel_q` must hand the input to the other methods, not refuse it
/// with `NaN(InvalidArgument)` (`2^16` is a valid precision, the argument is not wrong). The term-cap rows sit at the
/// first `p` (a multiple of 64) where the cap is hit and 64 bits below it, for each function and for `|ν|` = 2^29,
/// 2^30, 2^32: below, the Hankel value; at, the value of the later methods (Debye first) or their
/// `NaN(PrecisionRetryExhausted)`. Every finite row is the correctly rounded `p`-bit value of Arb `Re/Im J_ν(x
/// e^{3πi/4})` or `Re/Im K_ν(x e^{πi/4})` (python-flint 0.9, `p + 400` bits, both ends of the ball round alike),
/// checked on all `p` bits; the test keeps the sign, the exponent, the top and the bottom word. Outside the gate
/// (`|nu|` exponent 29, `x` exponent 60) the function returns `None` and the other methods answer, so the refusal
/// must not appear. Pinned at the cutoffs and one either side: `x` exponent 60/61/62 (2^60-1, 2^60, 2^61-1, 2^61,
/// 4e18 < 2^62) and `|nu|` exponent 29/30/31 (2^28, 2^29, 2^30). The refusal rows are exact; the two outside-gate rows
/// must answer with the sign and binary exponent that the same call returns at `p = 64`.
/// One part of the gate/cap rows: part 0 is the p = 2^16 cap row alone, parts 1-3 are the
/// other twelve cap rows in table order (four each), part 3 also runs the inside-gate refusal
/// rows, and part 4 the outside-gate rows. Sequential in one test this was the straggler of
/// the debug gate (logs4, ee9c19d0: audit_g1g5 869 s, this test still running after the other
/// 36 finished); split, RUST_TEST_THREADS=4 runs the parts in parallel. Every row still runs.
fn kelvin_hankel_q_gate_and_precision_cap(part: usize) -> Result<(), String> {
    memory_watchdog();
    const P_CAP: usize = 1 << 16;
    let fast = test_time::budget(Duration::from_secs(10))?;
    let slow = test_time::budget(Duration::from_secs(180))?;
    let pre = Error::PrecisionRetryExhausted;
    // Inside the gate, above the cap: refused at once.
    let inside: [(&str, u64, u64, bool); 12] = [
        ("ber", 1 << 60, 1 << 29, false),
        ("ber", (1 << 61) - 1, 1 << 29, false),
        ("ber", 1 << 61, 1 << 29, false),
        ("bei", 1 << 61, 1 << 29, false),
        ("ker", 1 << 61, 1 << 29, false),
        ("kei", 1 << 61, 1 << 29, false),
        ("ber", 4_000_000_000_000_000_000, 1 << 29, false),
        ("ker", 1 << 60, 1 << 30, false),
        ("kei", 1 << 61, 1 << 30, true),
        ("bei", 1 << 61, 1 << 32, false),
        ("ker", 1 << 61, 1 << 29, true),
        ("bei", (1 << 61) + 12_345, (1 << 29) + 1, false),
    ];
    for (f, x, nu, neg) in inside.into_iter().filter(|_| part == 3) {
        let v = hq_eval(f, x, nu, neg, P_CAP + 1, fast)?;
        if got_of(&v) != Got::NaN(Some(pre)) {
            return Err(format!(
                "{f} x={x} nu={}{nu} p={}: got {:?}, want NaN(PrecisionRetryExhausted)",
                if neg { "-" } else { "" },
                P_CAP + 1,
                got_of(&v)
            ));
        }
    }
    // The Hankel term cap at and below p = 2^16: (f, x, nu, p, Some((neg, exponent, top word, bottom word))) for a
    // finite value, None for NaN(PrecisionRetryExhausted). Never NaN(InvalidArgument).
    type CapRow = (&'static str, u64, u64, usize, Option<(bool, i64, u64, u64)>);
    const CAP_ROWS: [CapRow; 13] = [
        (
            "ber",
            1 << 61,
            1 << 29,
            5440,
            Some((
                false,
                2352281411358333467,
                0x91eeeb515c351e16,
                0x2cdc0d2a87d97194,
            )),
        ),
        (
            "ber",
            1 << 61,
            1 << 29,
            5504,
            Some((
                false,
                2352281411358333467,
                0x91eeeb515c351e16,
                0x4aab025a5874ce5c,
            )),
        ),
        (
            "ker",
            1 << 61,
            1 << 29,
            5696,
            Some((
                false,
                -2352281411358333528,
                0xbd00cefdbb4b999d,
                0x386a97c6833cb0b1,
            )),
        ),
        (
            "ker",
            1 << 61,
            1 << 29,
            5760,
            Some((
                false,
                -2352281411358333528,
                0xbd00cefdbb4b999d,
                0x701e8f8f2b889642,
            )),
        ),
        (
            "bei",
            1 << 60,
            1 << 29,
            4928,
            Some((
                true,
                1176140705679166717,
                0x9890758fa6ba51dd,
                0x995187af0f7ae195,
            )),
        ),
        (
            "bei",
            1 << 60,
            1 << 29,
            4992,
            Some((
                true,
                1176140705679166717,
                0x9890758fa6ba51dd,
                0x4791b00322bd3c9a,
            )),
        ),
        (
            "kei",
            1 << 61,
            1 << 30,
            4672,
            Some((
                true,
                -2352281411358333529,
                0xb5d0672a07a1b62a,
                0x9ad80b2d0e29b083,
            )),
        ),
        (
            "kei",
            1 << 61,
            1 << 30,
            4736,
            Some((
                true,
                -2352281411358333529,
                0xb5d0672a07a1b62a,
                0xb649e4182e047ac8,
            )),
        ),
        (
            "ber",
            1 << 61,
            1 << 32,
            2304,
            Some((
                true,
                2352281411358333462,
                0xd6eacb9b4c8523c6,
                0x84d34db00614e293,
            )),
        ),
        ("ber", 1 << 61, 1 << 32, 2368, None),
        (
            "ker",
            1 << 61,
            1 << 32,
            2624,
            Some((
                true,
                -2352281411358333524,
                0xc6a47de958f46578,
                0x34d4063597c3aeaa,
            )),
        ),
        ("ker", 1 << 61, 1 << 32, 2688, None),
        (
            "ber",
            1 << 61,
            1 << 29,
            P_CAP,
            Some((
                false,
                2352281411358333467,
                0x91eeeb515c351e16,
                0x351d26f121b292d5,
            )),
        ),
    ];
    let mut n_cap = 0usize;
    for (i, (f, x, nu, p, want)) in CAP_ROWS.into_iter().enumerate() {
        let row_part = if i == 12 { 0 } else { 1 + i / 4 };
        if row_part != part {
            continue;
        }
        n_cap += 1;
        let v = hq_eval(f, x, nu, false, p, slow)?;
        let rp = v.as_raw_parts();
        let got = match (&rp.kind, rp.words.first(), rp.words.last()) {
            (RawKind::Finite, Some(&lo), Some(&hi)) if rp.precision == p => {
                Some(Some((rp.negative, rp.exponent, hi, lo)))
            }
            (RawKind::NaN, _, _) if v.err() == Some(pre) => Some(None),
            _ => None,
        };
        if got != Some(want) {
            return Err(format!(
                "{f} x={x} nu={nu} p={p}: got {:?} neg={} exp={} prec={} err={:?}, want {want:x?}",
                rp.kind,
                rp.negative,
                rp.exponent,
                rp.precision,
                v.err()
            ));
        }
    }
    assert_eq!(
        n_cap,
        [1, 4, 4, 4, 0][part],
        "part {part} ran {n_cap} cap rows of 13"
    );
    // Outside the gate: |nu| = 2^28 (exponent 29) and x = 2^60 - 1 (exponent 60) answer.
    for (f, x, nu) in [("ber", 1u64 << 61, 1u64 << 28), ("ber", (1 << 60) - 1, 1 << 29)]
        .into_iter()
        .filter(|_| part == 4)
    {
        let lo_v = hq_eval(f, x, nu, false, 64, slow)?;
        let lo = lo_v.as_raw_parts();
        let (lo_neg, lo_exp) = (lo.negative, lo.exponent);
        let v = hq_eval(f, x, nu, false, P_CAP + 1, slow)?;
        let rp = v.as_raw_parts();
        if rp.kind != RawKind::Finite || rp.negative != lo_neg || rp.exponent != lo_exp {
            return Err(format!(
                "{f} x={x} nu={nu} p={}: got {:?} neg={} exp={} err={:?}, want a finite value with neg={lo_neg} exp={lo_exp}",
                P_CAP + 1, rp.kind, rp.negative, rp.exponent, v.err()
            ));
        }
    }
    Ok(())
}

#[test]
fn kelvin_hankel_q_gate_and_precision_cap_0() -> Result<(), String> {
    kelvin_hankel_q_gate_and_precision_cap(0)
}

#[test]
fn kelvin_hankel_q_gate_and_precision_cap_1() -> Result<(), String> {
    kelvin_hankel_q_gate_and_precision_cap(1)
}

#[test]
fn kelvin_hankel_q_gate_and_precision_cap_2() -> Result<(), String> {
    kelvin_hankel_q_gate_and_precision_cap(2)
}

#[test]
fn kelvin_hankel_q_gate_and_precision_cap_3() -> Result<(), String> {
    kelvin_hankel_q_gate_and_precision_cap(3)
}

#[test]
fn kelvin_hankel_q_gate_and_precision_cap_4() -> Result<(), String> {
    kelvin_hankel_q_gate_and_precision_cap(4)
}

/// `ber_ν(x)` / `ker_ν(x)` at `x` next to a zero of the Hankel sum, `|ν| ≥ 2^29`, `x ≈ 2^61` (inside the
/// `kelvin_hankel_q` gate). There the sum `t` cancels to `2^-150 … 2^-340`, so the first working width of the Ziv loop
/// in `kelvin_hankel_q` is not enough and `kelvin_hankel_q_good(w, et, el) = w + et - el.max(1) - 74` decides whether
/// to widen (cargo-mutants `catalog.rs:2031:7` `+ -> -`, `2031:12` `- -> /` and `- -> +`, `2031:24` `- 74 -> / 74`, and
/// `2063:67` `53 - wi - f -> 53 - wi + f` in the stop exponent of the Hankel sum). `x` is a 512-bit number (a root of
/// `t` found by Newton at 900 bits, plus `2^-d`; the last two rows tuned to `2^-126 … 2^-128` of a 64-bit rounding
/// boundary); the expected values are `Arb` `Re J_ν(x e^{3πi/4})` and `Re K_ν(x e^{πi/4})` (python-flint 0.9, relative
/// radius below `2^-1100`, the 64-bit ToEven rounding is the same at the ends of the ball) and equal the library's value
/// bit for bit. `+ -> -` runs the sum past its 512-term cap, so the other methods answer and the `ber` `2^-325` row is
/// `NaN(PrecisionRetryExhausted)`; `- -> /` a wrong value at the `2^-240` row,
/// `53 - wi + f` a wrong value at the `2^-270` row, and `- -> +` / `/ 74` a wrong last bits at the `ker` `2^-324` and
/// `ber` `2^-325` rows (the `ber` and `ker` series cancel differently: `el` is the same, the actual error is not).
#[test]
fn kelvin_hankel_q_near_zero_rows() -> Result<(), String> {
    memory_watchdog();
    const ROWS: [(&str, u64, &str, i64, u8, u128, i64); 5] = [
        // nu = 2^32, x = t + 2^-150 (t the zero of the Hankel sum)
        (
            "ber",
            0x100000000,
            concat!(
                "800000000000001f843d0a8b7aabc4128bdf074747f8a336a5bf21b0e62426bc",
                "ac7405b02282fea83c2cd8b8d8b0c829353ed887edba510725e754f2cc497ab2",
            ),
            -450,
            1,
            0xeed615ac8dc24a19,
            2352281411358333256,
        ),
        // nu = 2^32, x = t + 2^-240 (t the zero of the Hankel sum)
        (
            "ber",
            0x100000000,
            concat!(
                "800000000000001f843d0a8b7aabc4128bdf074747f8a336a5bf11b0e62426bc",
                "ac7405b02286fea83c2cd8b8d8b0c829353ed887edba510725e754f2cc497ab2",
            ),
            -450,
            1,
            0xeed615ac8dc24a19,
            2352281411358333166,
        ),
        // nu = 2^33, x = t + 2^-270 (t the zero of the Hankel sum)
        (
            "ber",
            0x200000000,
            concat!(
                "8000000000000024d4c65b23a35854108bad9c3e94cfc48e7edf730cf316fb6c",
                "ee7dcb600aed1b43b348f12ac67bfa54cb1c9f5063cd853580b0632b1e8120b1",
            ),
            -450,
            0,
            0x8136a11335af4c51,
            2352281411358333126,
        ),
        // ker nu = 2^33, x = zero of t + 2^-324, tuned within 2^-128 of a 64-bit rounding boundary
        (
            "ker",
            0x200000000,
            concat!(
                "80000000000000206365946c4a9f4a34f61dcd98b6e23a26edc493a7751262d3",
                "7e57b96fe2dc09d32b6fe323b462204bfa9236e5211d8b3e7122a75b438c1206",
            ),
            -450,
            0,
            0x8b0d40372a3c32a1,
            -2352281411358333908,
        ),
        // ber nu = 2^33, x = zero of t + 2^-325, tuned within 2^-126 of a 64-bit rounding boundary
        (
            "ber",
            0x200000000,
            concat!(
                "8000000000000024d4c65b23a35854108bad9c3e94cfc48e7edf730cf316fb6c",
                "ee7dcb600aed1b43b338f12ac67bfa54eb1c9f5063cd85359cd6c76a563bef2f",
            ),
            -450,
            0,
            0x409b50899ad7a629,
            2352281411358333072,
        ),
    ];
    let limit = test_time::budget(Duration::from_secs(30))?;
    for (func, nu, hex, e, neg, m, ex) in ROWS {
        let (tx, rx) = mpsc::channel();
        std::thread::spawn(move || {
            let res = cc().and_then(|mut c| {
                let mut x = ExactNum::from_word(0, 512);
                for i in 0..8 {
                    let w = u64::from_str_radix(&hex[16 * i..16 * i + 16], 16)
                        .map_err(|e| e.to_string())?;
                    x = x.ldexp(64, 512, RoundingMode::None).add(
                        &ExactNum::from_word(w, 512),
                        512,
                        RoundingMode::None,
                    );
                }
                let x = x.ldexp(e, 512, RoundingMode::None);
                let nu = ExactNum::from_word(nu, 64);
                let v = if func == "ber" {
                    x.kelvin_ber_nu(&nu, 64, RoundingMode::ToEven, &mut c)
                } else {
                    x.kelvin_ker_nu(&nu, 64, RoundingMode::ToEven, &mut c)
                };
                Ok(got_of(&v))
            });
            let _ = tx.send(res);
        });
        let got = match test_time::wait_row(&rx, limit) {
            Ok(r) => r?,
            Err(w) => {
                return Err(format!(
                    "{func} nu = {nu}, x = {hex}p{e} did not return within {limit:?} ({w:?})"
                ))
            }
        };
        let want = Got::Finite(neg == 1, m, ex, true);
        if got != want {
            return Err(format!(
                "{func} nu = {nu}, x = {hex}p{e}: got {got:?}, want {want:?}"
            ));
        }
    }
    Ok(())
}

/// The p = 1..16 enumeration of the large-order Kelvin functions (`contract/kelvin_debye_enum.tsv`, generator
/// `contract/gen_kelvin_debye_edges.py enum`): 5 points (`ν = 2^16` and `ν = −(2^16 + 1)` at `x = 2^18`, `ν = 2^40` at
/// `x = 2^30`, `2^42` and past the range at `2^62`), the four functions, every `p` in `1..=16` and every mode, 2240
/// cells, one thread per row. Each finite row holds the 128-bit ToEven value from the steepest-descent quadrature (not
/// the Debye expansion; two degrees agree on all 128 bits), and the generator checks that no `p ≤ 16` and not the
/// 64-bit `None` truncation is within one 128-bit ulp of a rounding boundary, so the integer rounding below is the
/// rounding of the exact value: nearest (`ToEven`, `ToOdd`: no ties), toward zero (`ToZero`; `None` keeps 64 bits,
/// RNDZ), away (`FromZero`), by sign (`Up`, `Down`). Past-range rows: `±Inf` or `±max_p(p)`, `±0` or `±min_sub(p)` by
/// sign and mode (`None` overflow: the ruled `max_p` or today's `Inf`, NONE-GAP F-B).
#[test]
fn kelvin_debye_small_p_enum() -> Result<(), String> {
    memory_watchdog();
    let limit = test_time::budget(Duration::from_secs(120))?;
    let rows: Vec<String> = DEBYE_ENUM
        .lines()
        .filter(|l| !l.is_empty() && !l.starts_with('#'))
        .map(str::to_owned)
        .collect();
    if rows.len() != 20 {
        return Err(format!("{} rows, want 20", rows.len()));
    }
    let mut rxs = Vec::new();
    for line in rows {
        let (tx, rx) = mpsc::channel();
        std::thread::spawn(move || {
            let _ = tx.send(enum_row(&line));
        });
        rxs.push(rx);
    }
    let (mut cells, mut bad) = (0usize, Vec::new());
    for rx in rxs {
        match test_time::wait_row(&rx, limit) {
            Ok(r) => {
                let (n, b) = r?;
                cells += n;
                bad.extend(b);
            }
            Err(w) => return Err(format!("enum row did not return within {limit:?} ({w:?})")),
        }
    }
    if cells != 20 * 16 * 7 {
        return Err(format!("{cells} cells, want 2240"));
    }
    if bad.is_empty() {
        Ok(())
    } else {
        Err(format!("{} wrong:\n{}", bad.len(), bad.join("\n")))
    }
}

const DEBYE_ENUM: &str = include_str!("../contract/kelvin_debye_enum.tsv");

/// One row of [`kelvin_debye_small_p_enum`]: the cells checked and the wrong ones.
fn enum_row(line: &str) -> Result<(usize, Vec<String>), String> {
    let mut c = cc()?;
    let none = RoundingMode::None;
    let f: Vec<&str> = line.split('\t').collect();
    let [func, nu_s, xm, xe, neg, m, e] = f[..] else {
        return Err(format!("bad row {line:?}"));
    };
    let int = |s: &str| s.parse::<i64>().map_err(|err| format!("{line:?}: {err}"));
    let nu = ExactNum::from_i64(int(nu_s)?, 64);
    let x = ExactNum::from_word(int(xm)?.unsigned_abs(), 64).ldexp(int(xe)?, 64, none);
    let neg = neg == "1";
    let (mut cells, mut bad) = (0usize, Vec::new());
    for p in 1..=16u32 {
        for rm in OVF_MODES {
            let pz = p as usize;
            let v = match func {
                "ber" => x.kelvin_ber_nu(&nu, pz, rm, &mut c),
                "bei" => x.kelvin_bei_nu(&nu, pz, rm, &mut c),
                "ker" => x.kelvin_ker_nu(&nu, pz, rm, &mut c),
                _ => x.kelvin_kei_nu(&nu, pz, rm, &mut c),
            };
            cells += 1;
            let ok = match m {
                "Inf" => enum_past(&v, true, neg, pz, rm),
                "Zero" => enum_past(&v, false, neg, pz, rm),
                hex => {
                    let m =
                        u128::from_str_radix(hex, 16).map_err(|err| format!("{line:?}: {err}"))?;
                    let (q, e2) = enum_round(m, int(e)?, neg, p, rm);
                    let want = ExactNum::from_word(q, 64).ldexp(e2, 64, none);
                    let want = if neg { -want } else { want };
                    v.compare(&want) == Some(0) && v.inexact() && v.is_negative() == neg
                }
            };
            if !ok {
                bad.push(format!(
                    "{func} nu={nu_s} x={xm}*2^{xe} p={p} {rm:?}: got {:?}",
                    ovf_canon(&v)
                ));
            }
        }
    }
    Ok((cells, bad))
}

/// `(−1)^neg m 2^e` (`m` 128 bits, top bit set, the exact value off it by under one ulp and never across a rounding
/// boundary of `p` or of the 64-bit `None` truncation) rounded to `p ≤ 16` bits in `rm`: `(q, e2)`, value `q 2^e2`.
fn enum_round(m: u128, e: i64, neg: bool, p: u32, rm: RoundingMode) -> (u64, i64) {
    if rm == RoundingMode::None {
        return ((m >> 64) as u64, e + 64);
    }
    let k = 128 - p;
    let mut q = (m >> k) as u64;
    let r = m & ((1u128 << k) - 1);
    let up = match rm {
        RoundingMode::ToEven | RoundingMode::ToOdd => r > 1u128 << (k - 1),
        RoundingMode::Up => !neg,
        RoundingMode::Down => neg,
        RoundingMode::FromZero => true,
        _ => false,
    };
    if up {
        q += 1;
    }
    let mut e2 = e + i64::from(k);
    if q == 1u64 << p {
        q >>= 1;
        e2 += 1;
    }
    (q, e2)
}

/// A past-range result at `p` bits by sign and mode only (see [`kelvin_debye_small_p_enum`]).
fn enum_past(v: &ExactNum, over: bool, neg: bool, p: usize, rm: RoundingMode) -> bool {
    let toward = match rm {
        RoundingMode::ToZero => true,
        RoundingMode::Down => !neg,
        RoundingMode::Up => neg,
        _ => false,
    };
    let away = match rm {
        RoundingMode::FromZero => true,
        RoundingMode::Up => !neg,
        RoundingMode::Down => neg,
        _ => false,
    };
    let is = |w: ExactNum| {
        let w = if neg { -w } else { w };
        v.compare(&w) == Some(0) && v.is_negative() == neg && v.inexact()
    };
    let inf = if neg { v.is_inf_neg() } else { v.is_inf_pos() };
    match (over, toward, away) {
        (true, true, _) => is(max_p(p)),
        (true, false, _) => inf || (rm == RoundingMode::None && is(max_p(p))),
        (false, _, true) => is(min_sub(p)),
        (false, _, false) => v.is_zero() && v.is_negative() == neg && v.inexact(),
    }
}
