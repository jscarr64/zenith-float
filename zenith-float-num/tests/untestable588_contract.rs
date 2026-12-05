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
//!   parts of the operands (independent of the library) and must exceed `2^61` bits (`2^58` bytes,
//!   above every x86-64 user address space) for each of the 524 rows.
//! * Destination precision `p` in `MIN_PRECISION..=MAX_PRECISION` that cannot be allocated: `NaN`
//!   carrying `MemoryAllocation`, in every rounding mode, also at `x = +-0` where the true value
//!   would be representable (Jeff ruling 2026-11-18: fail fast with `MemoryAllocation`).
//! * `p == 0` or `p > MAX_PRECISION`: `NaN` carrying `InvalidArgument`.
//!
//! Small-span cases are checked by an exact identity oracle (`(a + b) - b == a`, flags, order) and
//! by MPFR in `tests/mpfr/full_prec_exact_mpfr.rs`.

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

/// The 64 huge rows: `2^59 <= p <= MAX_PRECISION` is valid but unallocatable.
#[test]
fn huge64_rows_valid_unallocatable_p_is_memory_allocation() -> Result<(), String> {
    let mut cc = Consts::new().map_err(|e| format!("{e:?}"))?;
    let (mut bad, mut n) = (Vec::new(), 0usize);
    for r in rows()?.iter().filter(|r| r.class == "huge64") {
        n += 1;
        if !(1usize << 59..=MAX_PRECISION).contains(&r.p) {
            bad.push(format!("{}: p {} outside 2^59..=MAX_PRECISION", r.id, r.p));
        }
        let got = eval(r.f, &r.args, r.p, parse_mode(r.mode)?, &mut cc)?;
        if !is_mem_alloc(&got) {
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

/// Boundary precisions for each huge-p function in all 7 rounding modes:
/// `MAX_PRECISION` and `2^59` -> `MemoryAllocation`; `0`, `MAX_PRECISION + 1`, `2^60`, `usize::MAX`
/// -> `InvalidArgument`.
#[test]
fn huge_p_boundary_matrix_all_modes() -> Result<(), String> {
    let mut cc = Consts::new().map_err(|e| format!("{e:?}"))?;
    let mut bad = Vec::new();
    let cases: [(usize, Option<Error>); 10] = [
        (MAX_PRECISION, Some(Error::MemoryAllocation)),
        (MAX_PRECISION - 1, Some(Error::MemoryAllocation)),
        (MAX_PRECISION - 63, Some(Error::MemoryAllocation)),
        (MAX_PRECISION - 64, Some(Error::MemoryAllocation)),
        (MAX_PRECISION - 128, Some(Error::MemoryAllocation)),
        (1 << 59, Some(Error::MemoryAllocation)),
        (0, Some(Error::InvalidArgument)),
        (MAX_PRECISION + 1, Some(Error::InvalidArgument)),
        (usize::MAX / 2, Some(Error::InvalidArgument)),
        (usize::MAX, Some(Error::InvalidArgument)),
    ];
    for (f, args) in huge_representatives()? {
        let raw: Vec<&str> = args.iter().map(String::as_str).collect();
        for (p, want) in cases {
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

/// For every pair and both operations: if the independent span is unstorable the result is
/// `NaN(MemoryAllocation)`; if it is small the result is exact: `(a op b) inverse b == a`.
#[test]
fn full_prec_pairs_are_exact_or_refused_every_tier() -> Result<(), String> {
    let mut bad = Vec::new();
    let (mut refused, mut exact) = (0usize, 0usize);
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
                    if r.is_inf() || r.is_zero() || a.is_zero() || b.is_zero() {
                        continue; // overflow and zero identities are pinned separately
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
    if refused == 0 || exact == 0 {
        bad.push(format!("vacuous: refused={refused} exact={exact}"));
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
            if !(got.is_zero() && !got.is_nan()) {
                bad.push(format!("p={p} {name}: got {}", describe(&got)));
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
