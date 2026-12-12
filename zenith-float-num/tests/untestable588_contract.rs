//! Contract tests for the 588 audit rows classed "untestable" at main 6ce6c1ea.
//!
//! The rows are 524 `mem524` rows (`add_full_prec` / `sub_full_prec`, T2) and 64 `huge64` rows
//! (13 functions at destination precision `>= 2^59`, T4). Their prior and current bodies are both
//! `NaN(MemoryAllocation)`, so the audit could not tell a correct refusal from a regression.
//!
//! Required contract, one pin per row (`tests/contract/untestable588.tsv`, all 588 ids):
//!
//! * `add_full_prec` / `sub_full_prec` (ZF-11): the exact sum or difference has a span from the top
//!   set bit to the lowest set bit. When that span cannot be stored, the result is `NaN` carrying
//!   `MemoryAllocation`; no rounded value is substituted. The span is computed here from the raw
//!   parts of the operands (independent of the library) and must exceed `2^61` bits for each of
//!   the 524 rows. `2^61` bits (`2^58` bytes, above every x86-64 user address space) is a
//!   TEST-SIDE bound that proves the refusal is required for these rows; the library's real limit
//!   is whether the allocation succeeds, which can be reached earlier. The just-under side is
//!   pinned by `full_prec_allocatable_large_span_is_exact` (span `2^26` bits: finite, exact).
//! * These two functions take NO rounding mode (`ext.rs` `add_full_prec` / `sub_full_prec` call
//!   `add_op` / `sub_op` with `RoundingMode::None` and `full_prec = true`). The `mode` column of the
//!   524 table rows is an audit-table artifact, not an input: `eval` ignores it for them, and the
//!   7-mode matrix below covers only the 13 huge-p functions.
//! * The 64 huge rows were written when `MAX_PRECISION` was `2^60 - 1`. Since the precision
//!   ceiling (`MAX_PRECISION = 2^24`, Jeff ruling 2026-12-07 11:56 PM CT) every one of them has
//!   `p > MAX_PRECISION` and is refused with `NaN(InvalidArgument)` before any allocation. The
//!   earlier contract for a valid destination precision that cannot be allocated still holds: `NaN`
//!   carrying `MemoryAllocation`, in every rounding mode, also at `x = +-0` where the true value
//!   would be representable (Jeff ruling 2026-11-18 3:21 PM CT, `CHANGELOG.md:128`: fail fast with
//!   `MemoryAllocation`). Not every huge-p row has `x = +-0`; `hypergeom_1f1` uses `-5p1,-3p0,5p1`
//!   and several functions use `(0, -1p-1)`.
//! * `p == 0` or `p > MAX_PRECISION`: `NaN` carrying `InvalidArgument`.
//!
//! Small-span cases are checked by an exact identity oracle (`(a + b) - b == a`, flags, order, `+0`
//! on every cancellation, explicit `0` / `-0` identities) and by MPFR in
//! `tests/mpfr/full_prec_exact_mpfr.rs`. The exhaustive enumeration (`p = 1..=8` against an `i128`
//! oracle) is the separate target `tests/full_prec_exhaustive_small_p.rs`; the fixed-operand tests
//! here are NOT exhaustive.

use zenith_float_num::{
    Consts, Error, ExactNum, RawKind, RawParts, RoundingMode, Sign, INF_NEG, INF_POS, MAX_PRECISION,
};

const ROWS: &str = include_str!("contract/untestable588.tsv");

const MODES: [RoundingMode; 7] = [
    RoundingMode::ToEven,
    RoundingMode::ToOdd,
    RoundingMode::Up,
    RoundingMode::Down,
    RoundingMode::ToZero,
    RoundingMode::FromZero,
    RoundingMode::None,
];

/// `2^61` bits: `2^58` bytes, larger than any 5-level x86-64 user address space (`2^56` bytes).
const UNSTORABLE_SPAN: i128 = 1 << 61;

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

fn eval(
    f: &str,
    raw: &[&str],
    p: usize,
    rm: RoundingMode,
    cc: &mut Consts,
) -> Result<ExactNum, String> {
    let r = |i: usize| -> Result<ExactNum, String> {
        parse_real(raw.get(i).ok_or_else(|| format!("{f}: missing arg {i}"))?)
    };
    let x = r(0)?;
    // `add_full_prec` / `sub_full_prec` take no rounding mode: `rm` is unused for them.
    Ok(match f {
        "add_full_prec" => x.add_full_prec(&r(1)?),
        "sub_full_prec" => x.sub_full_prec(&r(1)?),
        "clausen_cl2" => x.clausen_cl2(p, rm, cc),
        "clausen_cl3" => x.clausen_cl3(p, rm, cc),
        "scorer_gi" => x.scorer_gi(p, rm, cc),
        "scorer_hi" => x.scorer_hi(p, rm, cc),
        "atan2" => x.atan2(&r(1)?, p, rm, cc),
        "gammainc_upper" => x.gammainc_upper(&r(1)?, p, rm, cc),
        "bessel_y" => x.bessel_y(&r(1)?, p, rm, cc),
        "struve_h" => x.struve_h(&r(1)?, p, rm, cc),
        "anger_j" => x.anger_j(&r(1)?, p, rm, cc),
        "weber_e" => x.weber_e(&r(1)?, p, rm, cc),
        "hypergeom_0f1" => x.hypergeom_0f1(&r(1)?, p, rm, cc),
        "hypergeom_1f1" => x.hypergeom_1f1(&r(1)?, &r(2)?, p, rm, cc),
        "hypergeom_pfq" => {
            let na: usize = raw
                .get(1)
                .ok_or("pfq: missing na")?
                .parse()
                .map_err(|e| format!("pfq na: {e}"))?;
            let mut a = Vec::new();
            for i in 0..na {
                a.push(r(2 + i)?);
            }
            let mut b = Vec::new();
            for i in 2 + na..raw.len() {
                b.push(r(i)?);
            }
            x.hypergeom_pfq(&a, &b, p, rm, cc)
        }
        _ => return Err(format!("unknown fn {f}")),
    })
}

struct Row<'a> {
    id: &'a str,
    class: &'a str,
    f: &'a str,
    p: usize,
    mode: &'a str,
    args: Vec<&'a str>,
    required: &'a str,
}

fn rows() -> Result<Vec<Row<'static>>, String> {
    let mut out = Vec::new();
    for line in ROWS
        .lines()
        .filter(|l| !l.starts_with('#') && !l.is_empty())
    {
        let c: Vec<&str> = line.split('\t').collect();
        if c.len() != 7 {
            return Err(format!("bad row {line}"));
        }
        out.push(Row {
            id: c[0],
            class: c[1],
            f: c[2],
            p: c[3].parse().map_err(|e| format!("{}: {e}", c[0]))?,
            mode: c[4],
            args: c[5].split(',').collect(),
            required: c[6],
        });
    }
    Ok(out)
}

fn is_mem_alloc(v: &ExactNum) -> bool {
    v.is_nan() && v.err() == Some(Error::MemoryAllocation)
}

fn describe(v: &ExactNum) -> String {
    if v.is_nan() {
        format!("NaN({:?})", v.err())
    } else if v.is_inf() {
        "Inf".to_string()
    } else {
        format!("finite p={:?}", v.precision())
    }
}

/// Position of the top set bit and of the lowest set bit, as powers of two, for a finite non-zero
/// number: `value = M * 2^(exponent - width)` with `M` the integer of all mantissa words.
fn bit_extent(x: &ExactNum) -> Option<(i128, i128)> {
    let rp = x.as_raw_parts();
    if !matches!(rp.kind, RawKind::Finite) || rp.words.iter().all(|w| *w == 0) {
        return None;
    }
    let width = i128::try_from(rp.words.len() * 64).ok()?;
    let exp = i128::from(rp.exponent);
    let lz = rp.words.iter().rev().take_while(|w| **w == 0).count() * 64
        + rp.words.iter().rev().find(|w| **w != 0)?.leading_zeros() as usize;
    let tz = rp.words.iter().take_while(|w| **w == 0).count() * 64
        + rp.words.iter().find(|w| **w != 0)?.trailing_zeros() as usize;
    Some((
        exp - i128::try_from(lz).ok()? - 1,
        exp - width + i128::try_from(tz).ok()?,
    ))
}

/// Number of bits from the top set bit of the larger operand to the lowest set bit of either.
fn pair_span(a: &ExactNum, b: &ExactNum) -> Option<i128> {
    let (ta, la) = bit_extent(a)?;
    let (tb, lb) = bit_extent(b)?;
    Some(ta.max(tb) - la.min(lb) + 1)
}

#[test]
fn row_table_has_the_audit_counts() -> Result<(), String> {
    let rows = rows()?;
    let count = |c: &str, f: &str| rows.iter().filter(|r| r.class == c && r.f == f).count();
    let by_class = |c: &str| rows.iter().filter(|r| r.class == c).count();
    let mut bad = Vec::new();
    for (what, got, want) in [
        ("rows", rows.len(), 588),
        ("mem524", by_class("mem524"), 524),
        ("huge64", by_class("huge64"), 64),
        ("add_full_prec", count("mem524", "add_full_prec"), 262),
        ("sub_full_prec", count("mem524", "sub_full_prec"), 262),
    ] {
        if got != want {
            bad.push(format!("{what}: got {got} want {want}"));
        }
    }
    let mut ids: Vec<&str> = rows.iter().map(|r| r.id).collect();
    ids.sort_unstable();
    ids.dedup();
    if ids.len() != 588 {
        bad.push(format!("distinct ids {} want 588", ids.len()));
    }
    // 64 huge rows over 13 functions, none missing.
    let mut fns: Vec<&str> = rows
        .iter()
        .filter(|r| r.class == "huge64")
        .map(|r| r.f)
        .collect();
    fns.sort_unstable();
    fns.dedup();
    if fns.len() != 13 {
        bad.push(format!("huge64 functions {} want 13: {fns:?}", fns.len()));
    }
    if rows.iter().any(|r| r.required != "MemoryAllocation") {
        bad.push("a row does not require MemoryAllocation".to_string());
    }
    if bad.is_empty() {
        Ok(())
    } else {
        Err(bad.join("\n"))
    }
}

/// Every one of the 524 rows: the independent span proves the exact result cannot be stored, and
/// the library returns `NaN(MemoryAllocation)`.
#[test]
fn mem524_rows_span_is_unstorable_and_result_is_memory_allocation() -> Result<(), String> {
    let mut cc = Consts::new().map_err(|e| format!("{e:?}"))?;
    let (mut bad, mut n) = (Vec::new(), 0usize);
    for r in rows()?.iter().filter(|r| r.class == "mem524") {
        n += 1;
        let (a, b) = (parse_real(r.args[0])?, parse_real(r.args[1])?);
        match pair_span(&a, &b) {
            Some(s) if s > UNSTORABLE_SPAN => {}
            other => bad.push(format!("{}: span {other:?} not > 2^61", r.id)),
        }
        let got = eval(r.f, &r.args, r.p, parse_mode(r.mode)?, &mut cc)?;
        if !is_mem_alloc(&got) {
            bad.push(format!(
                "{} {} {:?}: got {}",
                r.id,
                r.f,
                r.args,
                describe(&got)
            ));
        }
    }
    if n != 524 {
        bad.push(format!("evaluated {n} rows, want 524"));
    }
    if bad.is_empty() {
        Ok(())
    } else {
        Err(format!("{} failures:\n{}", bad.len(), bad.join("\n")))
    }
}

/// The 64 huge rows: `2^59 <= p < 2^60`, above the ceiling, so refused with `InvalidArgument`.
#[test]
fn huge64_rows_above_the_ceiling_are_invalid_argument() -> Result<(), String> {
    let mut cc = Consts::new().map_err(|e| format!("{e:?}"))?;
    let (mut bad, mut n) = (Vec::new(), 0usize);
    for r in rows()?.iter().filter(|r| r.class == "huge64") {
        n += 1;
        if !(1usize << 59..1usize << 60).contains(&r.p) || r.p <= MAX_PRECISION {
            bad.push(format!("{}: p {} outside 2^59..2^60", r.id, r.p));
        }
        let got = eval(r.f, &r.args, r.p, parse_mode(r.mode)?, &mut cc)?;
        if !(got.is_nan() && got.err() == Some(Error::InvalidArgument)) {
            bad.push(format!(
                "{} {} p={}: got {}",
                r.id,
                r.f,
                r.p,
                describe(&got)
            ));
        }
    }
    if n != 64 {
        bad.push(format!("evaluated {n} rows, want 64"));
    }
    if bad.is_empty() {
        Ok(())
    } else {
        Err(format!("{} failures:\n{}", bad.len(), bad.join("\n")))
    }
}

/// One representative argument list per huge-p function, taken from the row table.
fn huge_representatives() -> Result<Vec<(String, Vec<String>)>, String> {
    let mut out: Vec<(String, Vec<String>)> = Vec::new();
    for r in rows()?.iter().filter(|r| r.class == "huge64") {
        if !out.iter().any(|(f, _)| f == r.f) {
            out.push((
                r.f.to_string(),
                r.args.iter().map(|s| (*s).to_string()).collect(),
            ));
        }
    }
    Ok(out)
}

/// Precisions above the ceiling for each of the 13 huge-p functions (not `add_full_prec`/
/// `sub_full_prec`, which take no rounding mode), in all 7 rounding modes: every one is refused with
/// `InvalidArgument`. The cases are `0`, `MAX_PRECISION + 1`, the former limit's neighbourhood
/// (`2^59`, `2^60 - 129`, `2^60 - 1`, `2^60`) and `usize::MAX / 2`, `usize::MAX`. The top of the
/// valid range (`MAX_PRECISION`) is computed by the ceiling harness (`tests/ceiling/`).
#[test]
fn huge_p_boundary_matrix_all_modes() -> Result<(), String> {
    let mut cc = Consts::new().map_err(|e| format!("{e:?}"))?;
    let mut bad = Vec::new();
    let cases: [usize; 8] = [
        0,
        MAX_PRECISION + 1,
        1 << 59,
        (1 << 60) - 129,
        (1 << 60) - 1,
        1 << 60,
        usize::MAX / 2,
        usize::MAX,
    ];
    let want = Some(Error::InvalidArgument);
    for (f, args) in huge_representatives()? {
        let raw: Vec<&str> = args.iter().map(String::as_str).collect();
        for p in cases {
            for rm in MODES {
                let got = eval(&f, &raw, p, rm, &mut cc)?;
                if !(got.is_nan() && got.err() == want) {
                    bad.push(format!(
                        "{f} p={p} {rm:?}: got {} want NaN({want:?})",
                        describe(&got)
                    ));
                }
            }
        }
    }
    if bad.is_empty() {
        Ok(())
    } else {
        Err(format!("{} failures:\n{}", bad.len(), bad.join("\n")))
    }
}

// ---------------------------------------------------------------------------------------------
// add_full_prec / sub_full_prec: exact-or-refuse, both signs, every precision tier.
// ---------------------------------------------------------------------------------------------

const FULL_PRECS: [usize; 9] = [1, 8, 32, 64, 128, 256, 1024, 2048, 8192];

fn operand_set(p: usize) -> Result<Vec<(String, ExactNum)>, String> {
    let mut v = Vec::new();
    for name in [
        "0".to_string(),
        "-0".to_string(),
        "1p0".to_string(),
        "1p-1".to_string(),
        "3p0".to_string(),
        "ffffffffffffffffp0".to_string(),
        "1p-64".to_string(),
        "1p-1000".to_string(),
        "1p1000".to_string(),
        format!("maxv:{p}"),
        format!("minpos:{p}"),
        format!("minnorm:{p}"),
    ] {
        let mut n = parse_real(&name)?;
        n.set_sign(Sign::Neg);
        v.push((format!("-({name})"), n));
        v.push((name.to_string(), parse_real(&name)?));
    }
    Ok(v)
}

/// Fixed-operand sweep (9 tiers x 24 operands squared x add/sub; NOT exhaustive, see
/// `full_prec_exhaustive_small_p.rs`). For every pair and both operations: if the independent span is unstorable the result is
/// `NaN(MemoryAllocation)`; if it is small the result is exact: `(a op b) inverse b == a`.
#[test]
fn full_prec_pairs_are_exact_or_refused_every_tier() -> Result<(), String> {
    let mut bad = Vec::new();
    let (mut refused, mut exact, mut zero_ids, mut cancel) = (0usize, 0usize, 0usize, 0usize);
    for p in FULL_PRECS {
        let set = operand_set(p)?;
        for (an, a) in &set {
            for (bn, b) in &set {
                for add in [true, false] {
                    let r = if add { a.add_full_prec(b) } else { a.sub_full_prec(b) };
                    let tag = format!("p={p} {an} {} {bn}", if add { "+" } else { "-" });
                    let span = pair_span(a, b);
                    if span.is_some_and(|s| s > UNSTORABLE_SPAN) {
                        refused += 1;
                        if !is_mem_alloc(&r) {
                            bad.push(format!("{tag}: span unstorable, got {}", describe(&r)));
                        }
                        continue;
                    }
                    if r.is_nan() {
                        bad.push(format!(
                            "{tag}: NaN({:?}) for storable span {span:?}",
                            r.err()
                        ));
                        continue;
                    }
                    if r.is_inf() {
                        continue; // exponent overflow is pinned in full_prec_exponent_overflow_points
                    }
                    if a.is_zero() && b.is_zero() {
                        // Zero sign rule: equal effective signs keep it, otherwise +0.
                        let b_neg = if add { b.is_negative() } else { !b.is_negative() };
                        let want_neg = a.is_negative() && b_neg;
                        if !r.is_zero() || r.is_negative() != want_neg {
                            bad.push(format!(
                                "{tag}: zero result sign: got {} want negative={want_neg}",
                                describe(&r)
                            ));
                        }
                        zero_ids += 1;
                        continue;
                    }
                    if a.is_zero() || b.is_zero() {
                        // 0 + b = b, 0 - b = -b, a +- 0 = a, exactly.
                        let ok = if b.is_zero() {
                            r.compare(a) == Some(0)
                        } else if add {
                            r.compare(b) == Some(0)
                        } else {
                            let z = r.add_full_prec(b);
                            z.is_zero() && !z.is_negative()
                        };
                        if !ok || r.inexact() {
                            bad.push(format!("{tag}: zero identity failed, got {}", describe(&r)));
                        }
                        zero_ids += 1;
                        continue;
                    }
                    if r.is_zero() {
                        // Exact cancellation of nonzero operands is +0, never -0.
                        if r.is_negative() {
                            bad.push(format!("{tag}: cancellation is -0, contract wants +0"));
                        }
                        cancel += 1;
                        continue;
                    }
                    exact += 1;
                    // Undo the operation: exact arithmetic must return the other operand.
                    let back = if add { r.sub_full_prec(b) } else { r.add_full_prec(b) };
                    if back.is_nan() || back.compare(a) != Some(0) {
                        bad.push(format!("{tag}: round trip != a ({})", describe(&back)));
                    }
                    if r.inexact() {
                        bad.push(format!("{tag}: exact result flagged inexact"));
                    }
                }
            }
        }
    }
    if refused == 0 || exact == 0 || zero_ids == 0 || cancel == 0 {
        bad.push(format!(
            "vacuous: refused={refused} exact={exact} zero_ids={zero_ids} cancel={cancel}"
        ));
    }
    if bad.is_empty() {
        Ok(())
    } else {
        Err(format!("{} failures:\n{}", bad.len(), bad.join("\n")))
    }
}

/// Exact overflow point: `MAX + MAX` and `-MAX - MAX` are the smallest overflows; `MAX - MAX` is 0;
/// `MAX + 0` is `MAX` unchanged.
#[test]
fn full_prec_exponent_overflow_points() -> Result<(), String> {
    let mut bad = Vec::new();
    for p in FULL_PRECS {
        let mx = parse_real(&format!("maxv:{p}"))?;
        let mut nmx = parse_real(&format!("maxv:{p}"))?;
        nmx.set_sign(Sign::Neg);
        let zero = parse_real("0")?;
        let checks = [
            ("max+max", mx.add_full_prec(&mx), INF_POS),
            ("-max-max", nmx.sub_full_prec(&mx), INF_NEG),
            ("max-(-max)", mx.sub_full_prec(&nmx), INF_POS),
            ("-max+(-max)", nmx.add_full_prec(&nmx), INF_NEG),
        ];
        for (name, got, want) in checks {
            if !(got.is_inf() && got.compare(&want) == Some(0)) {
                bad.push(format!("p={p} {name}: got {}", describe(&got)));
            }
        }
        for (name, got) in
            [("max-max", mx.sub_full_prec(&mx)), ("max+(-max)", mx.add_full_prec(&nmx))]
        {
            if !(got.is_zero() && !got.is_nan() && !got.is_negative()) {
                bad.push(format!(
                    "p={p} {name}: want +0, got {} negative={}",
                    describe(&got),
                    got.is_negative()
                ));
            }
        }
        let same = mx.add_full_prec(&zero);
        if same.compare(&mx) != Some(0) {
            bad.push(format!("p={p} max+0: got {}", describe(&same)));
        }
    }
    if bad.is_empty() {
        Ok(())
    } else {
        Err(format!("{} failures:\n{}", bad.len(), bad.join("\n")))
    }
}

/// Spans straddling word boundaries are exact and widen the result to hold every bit.
#[test]
fn full_prec_word_boundary_spans_are_exact() -> Result<(), String> {
    let mut bad = Vec::new();
    for k in [1i64, 31, 32, 33, 63, 64, 65, 127, 128, 129, 1023, 1024, 1025, 65_536, 1 << 20] {
        let (one, tiny) = (parse_real("1p0")?, parse_real(&format!("1p{}", -k))?);
        for (name, r) in [("1+t", one.add_full_prec(&tiny)), ("1-t", one.sub_full_prec(&tiny))] {
            let width = r.precision().unwrap_or(0);
            // 1 + 2^-k needs k + 1 bits; 1 - 2^-k = 0.11..1 needs exactly k bits.
            let need = usize::try_from(k).map_err(|e| e.to_string())? + usize::from(name == "1+t");
            if r.is_nan() || r.inexact() || width < need {
                bad.push(format!(
                    "k={k} {name}: {} width={width} need>={need}",
                    describe(&r)
                ));
            }
            let back = if name == "1+t" { r.sub_full_prec(&tiny) } else { r.add_full_prec(&tiny) };
            if back.compare(&one) != Some(0) {
                bad.push(format!("k={k} {name}: round trip failed"));
            }
        }
    }
    if bad.is_empty() {
        Ok(())
    } else {
        Err(format!("{} failures:\n{}", bad.len(), bad.join("\n")))
    }
}

/// Just under the refusal threshold: spans of `2^26` bits (8 MiB result) are allocatable, so the
/// exact sum must be finite, exact, and bit-for-bit what the operands imply, not `MemoryAllocation`.
/// Reference (library-independent): top and lowest set bit and the population count from the raw
/// parts, plus the round trip `(a op b) inverse b == a`. Both signs, add and sub.
#[test]
fn full_prec_allocatable_large_span_is_exact() -> Result<(), String> {
    const K: i128 = 1 << 26;
    let mut bad = Vec::new();
    let tiny_name = format!("1p-{K}");
    for (an, bn) in [("1p0", "1p0"), ("1p0", "-1p0"), ("-1p0", "1p0"), ("-1p0", "-1p0")] {
        let (a_neg, b_neg) = (an.starts_with('-'), bn.starts_with('-'));
        for add in [true, false] {
            let a = parse_real(an)?;
            let b = parse_real(&format!("{}{tiny_name}", if b_neg { "-" } else { "" }))?;
            let r = if add { a.add_full_prec(&b) } else { a.sub_full_prec(&b) };
            let tag = format!("a_neg={a_neg} b_neg={b_neg} add={add} span=2^26");
            if r.is_nan() || r.is_inf() || r.inexact() {
                bad.push(format!(
                    "{tag}: got {} inexact={}",
                    describe(&r),
                    r.inexact()
                ));
                continue;
            }
            let rp = r.as_raw_parts();
            let ones: u32 = rp.words.iter().map(|w| w.count_ones()).sum();
            let width = i128::try_from(rp.words.len() * 64).map_err(|e| e.to_string())?;
            // Effective sign of b in the sum: b for add, -b for sub.
            let b_eff_neg = if add { b_neg } else { !b_neg };
            let (want_ones, want_top, want_neg) = if a_neg == b_eff_neg {
                (2, 0i128, a_neg) // 1 + 2^-K: two set bits
            } else {
                (u32::try_from(K).map_err(|e| e.to_string())?, -1, a_neg) // 1 - 2^-K: K ones
            };
            let Some((top, low)) = bit_extent(&r) else {
                bad.push(format!("{tag}: no extent"));
                continue;
            };
            if ones != want_ones || top != want_top || low != -K || width < K {
                bad.push(format!(
                    "{tag}: ones={ones} want {want_ones}, top={top} want {want_top}, low={low} want {}, width={width}",
                    -K
                ));
            }
            if r.is_negative() != want_neg {
                bad.push(format!(
                    "{tag}: sign negative={} want {want_neg}",
                    r.is_negative()
                ));
            }
            let back = if add { r.sub_full_prec(&b) } else { r.add_full_prec(&b) };
            if back.is_nan() || back.compare(&a) != Some(0) {
                bad.push(format!("{tag}: round trip != a ({})", describe(&back)));
            }
        }
    }
    if bad.is_empty() {
        Ok(())
    } else {
        Err(format!("{} failures:\n{}", bad.len(), bad.join("\n")))
    }
}

/// Each of the 13 huge-p functions computes at exactly `MAX_PRECISION` (round to nearest even), on the argument
/// of its first huge64 row: the ceiling refuses above `MAX_PRECISION`, never at it. One function per run, picked by
/// `ZF_HUGE_FN`; `ZF_HUGE_FN=all` runs all 13. Unset or empty, it skips with a visible SKIP line, so an `--ignored`
/// run does not spend hours by default (as `ZB_QR_HEAVY_DIR` and `ZB_MATRIX_HEAVY` skip in the bound tests). It is
/// heavy (minutes to hours per function, several GiB), so it is ignored by
/// default and runs under popslot with a large `--mem`; the measured costs are in the branch NOTES.
#[test]
#[ignore = "heavy: one function at 2^24 bits, run under popslot with a large --mem"]
fn huge_functions_compute_at_max_precision() -> Result<(), String> {
    let only = match std::env::var("ZF_HUGE_FN") {
        Ok(v) if v == "all" => None,
        Ok(v) if !v.is_empty() => Some(v),
        Ok(_) | Err(std::env::VarError::NotPresent) => {
            println!(
                "SKIP huge_functions_compute_at_max_precision: ZF_HUGE_FN unset, 0 of 13 huge functions run \
                 (set ZF_HUGE_FN=all or one function name)"
            );
            return Ok(());
        }
        Err(std::env::VarError::NotUnicode(v)) => {
            return Err(format!("ZF_HUGE_FN is not unicode: {v:?}"))
        }
    };
    let mut cc = Consts::new().map_err(|e| format!("{e:?}"))?;
    let mut bad = Vec::new();
    let mut n = 0usize;
    for (f, args) in huge_representatives()? {
        if only.as_deref().is_some_and(|o| o != f) {
            continue;
        }
        n += 1;
        let raw: Vec<&str> = args.iter().map(String::as_str).collect();
        let t = std::time::Instant::now();
        let got = eval(&f, &raw, MAX_PRECISION, RoundingMode::ToEven, &mut cc)?;
        println!("ZFHUGE\t{f}\t{}\t{}", describe(&got), t.elapsed().as_secs());
        if got.is_nan() {
            bad.push(format!("{f} at MAX_PRECISION: got {}", describe(&got)));
        }
    }
    if n == 0 {
        bad.push(format!("no huge-p function matched {only:?}"));
    }
    if bad.is_empty() {
        Ok(())
    } else {
        Err(bad.join("\n"))
    }
}
