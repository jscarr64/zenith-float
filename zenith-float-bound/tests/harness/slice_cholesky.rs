//! Slice LA1 harness rows (`src/cholesky.rs`). Owned by slice LA1 alone (H06 taken live: Cholesky,
//! LDL, is_spd, solve, quad_form, logdet_spd), and the general-logdet replay rows are live
//! through the LU `ln` wiring (H12).
//! Exact golds: Cassie (owns the zb LA exact golds, 2026-10-24).
//! Goldens: tests/goldens/slices/cholesky/ (its own SHA256SUMS and GENERATORS). Mutants: tools/mutants/manifest.d/cholesky.txt, ids 1000..=1099.
//! Golden file headers for this slice are declared here, not in tests/common/goldens.rs.
//! CONTRACT 16.LA1.1 to 16.LA1.8, 16.LA.2 to 16.LA.6. Every replay runs at the precisions {53, 113, 192}.
//! COVERS: BallMat::cholesky, BallMat::ldl, BallMat::is_spd, BallCholesky::g, BallCholesky::into_g, BallCholesky::solve, BallCholesky::quad_form, BallCholesky::logdet_spd, BallLdl::l, BallLdl::d

use crate::common::goldens::golden_dir;
use zenith_float_bound::array::{BallMat, BallVec};
use zenith_float_bound::ball::Ball;
use zenith_float_bound::enclosure::Enclosure;
use zenith_float_bound::error::BoundError;
use zenith_float_bound::mag::Mag;
use zenith_float_bound::policy::DomainPolicy;
use zenith_float_bound::tri::Tri;
use zenith_float_bound::MAX_PRECISION;
use zenith_float_num::ExactNum;

/// The LA1 logdet gate file, read at run time from the checkout under test.
fn logdet_gate_text() -> Result<String, String> {
    let path = golden_dir()
        .join("slices")
        .join("cholesky")
        .join("la_logdet.txt");
    std::fs::read_to_string(&path).map_err(|e| format!("cannot read {}: {e}", path.display()))
}

/// The `# rows: N` header value.
fn header_rows(text: &str) -> Result<usize, String> {
    let line = text
        .lines()
        .find_map(|l| l.strip_prefix("# rows: "))
        .ok_or("no '# rows:' header")?;
    line.trim()
        .parse::<usize>()
        .map_err(|e| format!("bad '# rows:' header {line:?}: {e}"))
}

/// Checks every data row against `width(dims, refusal)` and the `# rows:` header; returns the number of rows whose id starts with `cosmo`.
fn check_rows(
    text: &str,
    cosmo_prefix: &str,
    width: &dyn Fn(&str, bool) -> Result<usize, String>,
) -> Result<usize, String> {
    let want = header_rows(text)?;
    let mut seen = 0_usize;
    let mut cosmo = 0_usize;
    for line in text.lines().filter(|l| !l.starts_with('#')) {
        let toks: Vec<&str> = line.split_whitespace().collect();
        let mut it = toks.iter();
        let id = it.next().ok_or("empty row")?;
        let dims = it.next().ok_or_else(|| format!("{id}: no dims"))?;
        let refusal = toks.contains(&"ERR");
        let w = width(dims, refusal)?;
        if toks.len() != w {
            return Err(format!(
                "{id}: {} fields, want {w} for dims {dims} (refusal {refusal})",
                toks.len()
            ));
        }
        if id.starts_with(cosmo_prefix) {
            cosmo = cosmo.checked_add(1).ok_or("count overflow")?;
        }
        seen = seen.checked_add(1).ok_or("count overflow")?;
    }
    if seen != want {
        return Err(format!("{seen} data rows, header says {want}"));
    }
    Ok(cosmo)
}

/// Gold format of a logdet file: `# format: N` (2 adds the six cond columns of scripts/la_cond_cols.py); no line means format 1.
fn gold_format(text: &str) -> Result<u32, String> {
    match text.lines().find_map(|l| l.strip_prefix("# format: ")) {
        None => Ok(1),
        Some(rest) => rest
            .split_whitespace()
            .next()
            .ok_or("empty '# format:' header")?
            .parse::<u32>()
            .map_err(|e| format!("bad '# format:' header {rest:?}: {e}")),
    }
}

/// Cond columns per non-refusal row: none in format 1, six in format 2 (cond_row k_row scale_row containment_only reason rref).
fn cond_cols_for(format: u32) -> Result<usize, String> {
    match format {
        1 => Ok(0),
        2 => Ok(6),
        other => Err(format!("unknown gold format {other}")),
    }
}

/// Token count of a logdet row of order n: case_id n A[n*n], then sign det lo256 hi256 and `cond` cond columns, or ERR Singular singular.
fn logdet_row_width(dims: &str, refusal: bool, cond: usize) -> Result<usize, String> {
    let n = dims
        .parse::<usize>()
        .map_err(|e| format!("dims {dims:?}: {e}"))?;
    let tail = if refusal {
        3_usize
    } else {
        4_usize.checked_add(cond).ok_or("row width overflows")?
    };
    n.checked_mul(n)
        .and_then(|nn| nn.checked_add(2))
        .and_then(|v| v.checked_add(tail))
        .ok_or_else(|| "row width overflows".to_string())
}

/// The replay precisions of CONTRACT 16.LA1.7 (the file has no prec column).
const REPLAY_PRECS: [u32; 3] = [53, 113, 192];

/// Largest replay precision; `containment_only` is 1 (k_row_too_large) exactly when `k_row + 8 >= MAX_REPLAY_PREC`; 2 is lstsq_x_zero (any k_row) (scripts/la_cond_cols.py).
const MAX_REPLAY_PREC: u32 = 192;

/// The format-2 cond columns the replay uses (cond_row, scale_row and rref are exact p/q, checked for shape only).
struct CondCols {
    k_row: u32,
    containment_only: bool,
}

/// The closed containment_only reason set (scripts/la_cond_cols.py REASONS): tight (flag 0), k_row_too_large (flag 1,
/// k_row + 8 >= MAX_REPLAY_PREC), lstsq_x_zero (flag 2, LA3 lstsq rows with x = 0: scale_row undefined, any k_row).
const COND_REASONS: [&str; 3] = ["tight", "k_row_too_large", "lstsq_x_zero"];

/// Parses and cross-checks the six cond columns (in order cond_row k_row scale_row containment_only reason rref).
fn parse_cond_cols(id: &str, c: &[&str]) -> Result<CondCols, String> {
    let [cond_row, k_row, scale_row, flag, reason, rref] = c else {
        return Err(format!("{id}: want 6 cond columns, got {}", c.len()));
    };
    for (name, v) in [
        ("cond_row", cond_row),
        ("scale_row", scale_row),
        ("rref", rref),
    ] {
        let (p, q) = v
            .split_once('/')
            .ok_or_else(|| format!("{id}: {name} {v:?} is not p/q"))?;
        let digits = |s: &str| !s.is_empty() && s.bytes().all(|b| b.is_ascii_digit());
        if !(digits(p.strip_prefix('-').unwrap_or(p)) && digits(q)) {
            return Err(format!("{id}: {name} {v:?} is not an exact rational p/q"));
        }
    }
    let k_row = k_row
        .parse::<u32>()
        .map_err(|e| format!("{id}: k_row {k_row:?}: {e}"))?;
    let too_large = k_row.checked_add(8).ok_or("k_row overflows")? >= MAX_REPLAY_PREC;
    if !COND_REASONS.contains(reason) {
        return Err(format!(
            "{id}: unknown containment_only reason {reason:?} (closed set {COND_REASONS:?})"
        ));
    }
    // (flag, reason) -> (containment_only, the k_row + 8 >= MAX_REPLAY_PREC value it implies; None: independent of k_row)
    let (containment_only, implied) = match (*flag, *reason) {
        ("0", "tight") => (false, Some(false)),
        ("1", "k_row_too_large") => (true, Some(true)),
        ("2", "lstsq_x_zero") => (true, None),
        (f, r) => return Err(format!("{id}: bad containment_only/reason {f} {r}")),
    };
    if implied.is_some_and(|t| t != too_large) {
        return Err(format!(
            "{id}: containment_only {flag} disagrees with k_row {k_row} (k_row + 8 >= {MAX_REPLAY_PREC} is {too_large})"
        ));
    }
    Ok(CondCols {
        k_row,
        containment_only,
    })
}

/// Replay tightness of CONTRACT 16.LA.5: `rad <= 2^(k_row - prec) * max(|v|, scale_row)` when `prec > k_row + 8`.
#[derive(Debug, PartialEq, Eq)]
enum Tightness {
    /// Enforced bound; the factor is `2^log2_factor` with `log2_factor = k_row - prec`.
    Bound { log2_factor: i64 },
    /// Containment only (prec too low for the row, a format-1 row, or a `containment_only` row).
    ContainmentOnly,
}

fn tightness(prec: u32, cond: Option<&CondCols>) -> Result<Tightness, String> {
    let Some(c) = cond else {
        return Ok(Tightness::ContainmentOnly);
    };
    let floor = c.k_row.checked_add(8).ok_or("k_row overflows")?;
    if c.containment_only || prec <= floor {
        return Ok(Tightness::ContainmentOnly);
    }
    let log2_factor = i64::from(c.k_row)
        .checked_sub(i64::from(prec))
        .ok_or("exponent overflows")?;
    Ok(Tightness::Bound { log2_factor })
}

/// One replay row: for a non-refusal format-2 row, its cond columns.
struct LogdetRow {
    cond: Option<CondCols>,
}

fn logdet_rows(text: &str) -> Result<Vec<LogdetRow>, String> {
    let ncond = cond_cols_for(gold_format(text)?)?;
    check_rows(text, "logdet.cosmo_", &|d, r| logdet_row_width(d, r, ncond))?;
    let mut rows = Vec::new();
    for line in text.lines().filter(|l| !l.starts_with('#')) {
        let toks: Vec<&str> = line.split_whitespace().collect();
        let id = toks.first().ok_or("empty row")?;
        let refusal = toks.contains(&"ERR");
        let cond = if refusal || ncond == 0 {
            None
        } else {
            let skip = toks.len().checked_sub(ncond).ok_or("short row")?;
            Some(parse_cond_cols(id, toks.get(skip..).ok_or("short row")?)?)
        };
        rows.push(LogdetRow { cond });
    }
    Ok(rows)
}

/// The LA4.2/16.LA1.7 replay body for one prec: every `prefix` row of la_logdet.txt through
/// `BallMat::logdet` — sign exact, det encloses the exact det, `ln_abs_det` informative and
/// covering the gold `[lo256, hi256]` interval (16.LA.5: covering is sufficient; at the replay
/// precisions the ln balls are far wider than the 256-bit gold intervals). A value row whose
/// `u_kk` straddles 0 is `Resource "undecided_det"` and is skipped; a refusal row is
/// `Singular "singular"` or `undecided_det` (16.LA.4).
fn replay_logdet(prec: u32, prefix: &str) -> Result<(), String> {
    let prec = usize::try_from(prec).map_err(|e| format!("{e}"))?;
    let text = logdet_gate_text()?;
    let mut seen = 0_usize;
    let mut decided = 0_usize;
    for line in text
        .lines()
        .filter(|l| !l.starts_with('#') && !l.trim().is_empty())
    {
        let toks: Vec<&str> = line.split_whitespace().collect();
        let id = toks.first().ok_or("empty row")?;
        if !id.starts_with(prefix) {
            continue;
        }
        seen = seen.checked_add(1).ok_or("count")?;
        let n: usize = toks
            .get(1)
            .ok_or("no dims")?
            .parse()
            .map_err(|e| format!("{id}: dims {e}"))?;
        let nn = n.checked_mul(n).ok_or("dims overflow")?;
        let a_r: Vec<Rat> = toks
            .get(2..2 + nn)
            .ok_or("short row")?
            .iter()
            .map(|t| rat(t))
            .collect::<Result<Vec<Rat>, String>>()?;
        let a = ball_mat(n, n, &a_r, prec)?;
        let what = format!("{id}@{prec} logdet");
        if toks.get(2 + nn) == Some(&"ERR") {
            match a.logdet(prec) {
                Err(BoundError::Singular {
                    detail: "singular", ..
                }) => {}
                Err(BoundError::Resource {
                    detail: "undecided_det",
                    ..
                }) => {}
                other => {
                    return Err(format!(
                        "{what}: want Singular/undecided_det, got {other:?}"
                    ))
                }
            }
            continue;
        }
        let sign: i8 = toks
            .get(2 + nn)
            .ok_or("no sign")?
            .parse()
            .map_err(|e| format!("{id}: sign {e}"))?;
        let det = rat(toks.get(3 + nn).ok_or("no det")?)?;
        let lo = dyadic(toks.get(4 + nn).ok_or("no lo")?)?;
        let hi = dyadic(toks.get(5 + nn).ok_or("no hi")?)?;
        let v = match a.logdet(prec) {
            Ok(v) => v,
            Err(BoundError::Resource {
                detail: "undecided_det",
                ..
            }) => continue,
            Err(e) => return Err(format!("{what}: {e:?}")),
        };
        decided = decided.checked_add(1).ok_or("count")?;
        if v.sign() != sign {
            return Err(format!("{what}: sign {}, gold {sign}", v.sign()));
        }
        want_holds(&what, v.det(), &det)?;
        if !v.ln_abs_det().is_informative() {
            return Err(format!(
                "{what}: ln_abs_det all-reals (must stay finite, 16.LA1.7)"
            ));
        }
        if !covers(v.ln_abs_det(), &lo, &hi)? {
            return Err(format!(
                "{what}: ln_abs_det {:?} misses the gold interval",
                v.ln_abs_det()
            ));
        }
    }
    if seen == 0 || decided == 0 {
        return Err(format!(
            "no decided la_logdet rows match {prefix:?} at prec {prec} (seen {seen})"
        ));
    }
    Ok(())
}

#[test]
fn la1_logdet_gate_rows_match_header_count_and_field_widths() -> Result<(), String> {
    let text = logdet_gate_text()?;
    let cond = cond_cols_for(gold_format(&text)?)?;
    let cosmo = check_rows(&text, "logdet.cosmo_", &|d, r| logdet_row_width(d, r, cond))?;
    if cosmo == 0 {
        return Err("no logdet.cosmo_* rows in the gate file".to_string());
    }
    Ok(())
}

#[test]
fn la1_logdet_row_width_rejects_a_long_row() -> Result<(), String> {
    let text = "# rows: 1\nlogdet.t 1 2 1 2 0 1 9\n";
    match check_rows(text, "logdet.cosmo_", &|d, r| logdet_row_width(d, r, 0)) {
        Err(e) if e.contains("want 7") => Ok(()),
        Err(e) => Err(format!("wrong error: {e}")),
        Ok(n) => Err(format!("long row accepted ({n} cosmo)")),
    }
}

/// A format-2 row (n = 1, cond 1, k_row = 4 + 0 + 0) parses; a format-1 row of the same file shape is rejected by width.
const V2_ROW: &str = "# format: 2 (x)\n# rows: 2\nlogdet.t 1 2/1 1 2/1 1*2^-1 3*2^-2 1/1 4 1/1 0 tight 1/1\nlogdet.z 1 0/1 ERR Singular singular\n";

#[test]
fn la1_logdet_format2_rows_parse_cond_columns() -> Result<(), String> {
    if gold_format(V2_ROW)? != 2 || gold_format("# rows: 0\n")? != 1 {
        return Err("format header not read".to_string());
    }
    let rows = logdet_rows(V2_ROW)?;
    let ks: Vec<Option<u32>> = rows
        .iter()
        .map(|r| r.cond.as_ref().map(|c| c.k_row))
        .collect();
    if ks != [Some(4), None] {
        return Err(format!("k_row per row {ks:?}, want [Some(4), None]"));
    }
    match logdet_rows(&V2_ROW.replace("# format: 2 (x)\n", "")) {
        Err(e) if e.contains("want 7") => Ok(()),
        Err(e) => Err(format!("wrong error: {e}")),
        Ok(_) => Err("format-2 row accepted as format 1".to_string()),
    }
}

#[test]
fn la1_logdet_format2_rejects_bad_cond_columns() -> Result<(), String> {
    let good = " 1/1 4 1/1 0 tight 1/1\n";
    for (bad, want) in [
        (" 1/1 190 1/1 0 tight 1/1\n", "disagrees"),
        (" 1/1 4 1/1 1 tight 1/1\n", "bad containment_only"),
        (" 1.0/1 4 1/1 0 tight 1/1\n", "not an exact rational"),
    ] {
        match logdet_rows(&V2_ROW.replace(good, bad)) {
            Err(e) if e.contains(want) => {}
            Err(e) => return Err(format!("{bad:?}: wrong error {e}")),
            Ok(_) => return Err(format!("{bad:?}: bad cond columns accepted")),
        }
    }
    Ok(())
}

/// The reason token is from the closed set: an unknown one is rejected, lstsq_x_zero (code 2) is accepted at any k_row.
#[test]
fn la1_logdet_format2_reason_set_is_closed() -> Result<(), String> {
    let good = " 1/1 4 1/1 0 tight 1/1\n";
    for (bad, want) in [
        (
            " 1/1 4 1/1 1 x_zero 1/1\n",
            "unknown containment_only reason",
        ),
        (
            " 1/1 4 1/1 0 Tight 1/1\n",
            "unknown containment_only reason",
        ),
        (" 1/1 4 1/1 0 lstsq_x_zero 1/1\n", "bad containment_only"),
        (" 1/1 4 1/1 1 lstsq_x_zero 1/1\n", "bad containment_only"),
    ] {
        match logdet_rows(&V2_ROW.replace(good, bad)) {
            Err(e) if e.contains(want) => {}
            Err(e) => return Err(format!("{bad:?}: wrong error {e}")),
            Ok(_) => return Err(format!("{bad:?}: bad reason accepted")),
        }
    }
    let rows = logdet_rows(&V2_ROW.replace(good, " 1/1 4 1/1 2 lstsq_x_zero 1/1\n"))?;
    let flags: Vec<Option<bool>> = rows
        .iter()
        .map(|r| r.cond.as_ref().map(|c| c.containment_only))
        .collect();
    if flags != [Some(true), None] {
        return Err(format!(
            "lstsq_x_zero row flags {flags:?}, want [Some(true), None]"
        ));
    }
    Ok(())
}

#[test]
fn la1_tightness_rule_is_enforced_only_above_k_row_plus_8() -> Result<(), String> {
    let at = |k_row: u32, containment_only: bool, prec: u32| {
        tightness(
            prec,
            Some(&CondCols {
                k_row,
                containment_only,
            }),
        )
    };
    let got = [
        at(44, false, 53)?,
        at(45, false, 53)?,
        at(4, false, 192)?,
        at(44, true, 192)?,
        tightness(192, None)?,
    ];
    let want = [
        Tightness::Bound { log2_factor: -9 },
        Tightness::ContainmentOnly,
        Tightness::Bound { log2_factor: -188 },
        Tightness::ContainmentOnly,
        Tightness::ContainmentOnly,
    ];
    if got != want {
        return Err(format!("tightness {got:?}, want {want:?}"));
    }
    if REPLAY_PRECS.iter().max() != Some(&MAX_REPLAY_PREC) {
        return Err("MAX_REPLAY_PREC is not the largest replay prec".to_string());
    }
    Ok(())
}

/// All la_logdet rows at prec 53 (16.LA1.7).
#[test]
fn la1_logdet_rows_replay_through_zb_prec53() -> Result<(), String> {
    replay_logdet(53, "logdet.")
}

/// As above at prec 113.
#[test]
fn la1_logdet_rows_replay_through_zb_prec113() -> Result<(), String> {
    replay_logdet(113, "logdet.")
}

/// As above at prec 192.
#[test]
fn la1_logdet_rows_replay_through_zb_prec192() -> Result<(), String> {
    replay_logdet(192, "logdet.")
}

/// The `cosmo_*` rows at every replay prec (CONTRACT LA4.2): sign/det/ln enclosure where the det
/// product itself is far outside the exponent range.
#[test]
fn la4_logdet_cosmo_rows_replay_through_zb() -> Result<(), String> {
    for prec in REPLAY_PRECS {
        replay_logdet(prec, "logdet.cosmo_")?;
    }
    Ok(())
}

/// Every cosmo family keeps at least one gate row (Spence 2026-10-24) even when its big rows live in the heavy tier.
fn families_present(text: &str, prefix: &str, families: &[&str]) -> Result<(), String> {
    for fam in families {
        let want = format!("{prefix}{fam}.");
        if !text.lines().any(|l| l.starts_with(&want)) {
            return Err(format!("no gate row for cosmo family {want}*"));
        }
    }
    Ok(())
}

#[test]
fn la1_logdet_every_cosmo_family_has_a_gate_row() -> Result<(), String> {
    let fams = [
        "spread",
        "cond",
        "toeplitz",
        "blockdiag",
        "lowrank",
        "fisher",
        "refuse",
    ];
    families_present(&logdet_gate_text()?, "logdet.cosmo_", &fams)
}

// ---- LA1 factor replay and hand rows (H06 live) ---------------------------------------------------------------------------
// Helpers mirror slice_lu.rs (each slice file owns its rows; the gold token forms are the same).
fn ok<T>(what: &str, r: Result<T, BoundError>) -> Result<T, String> {
    r.map_err(|e| format!("{what}: unexpected {e:?}"))
}

fn num(v: i64) -> ExactNum {
    ExactNum::from(v)
}

fn plus_zero(x: &ExactNum) -> Result<ExactNum, String> {
    Ok(x.add_full_prec(&num(0)))
}

/// `2^k` exactly.
fn pow2(k: i64) -> Result<ExactNum, String> {
    let e = k.checked_add(1).ok_or("pow2 exponent")?;
    ExactNum::from_mag_parts(0x8000_0000_0000_0000, e, 64).map_err(|e| format!("pow2({k}): {e:?}"))
}

/// A signed decimal integer of any size, exactly (Horner in 18-digit chunks).
fn big_int(s: &str) -> Result<ExactNum, String> {
    let (neg, digits) = match s.strip_prefix('-') {
        Some(d) => (true, d),
        None => (false, s),
    };
    if digits.is_empty() || !digits.bytes().all(|b| b.is_ascii_digit()) {
        return Err(format!("bad integer {s:?}"));
    }
    let mut acc = num(0);
    let mut rest = digits;
    while !rest.is_empty() {
        let take = rest.len().min(18);
        let (head, tail) = rest.split_at(take);
        let chunk: i64 = head.parse().map_err(|e| format!("{s:?}: {e}"))?;
        let mut scale = 1_i64;
        for _ in 0..take {
            scale = scale.checked_mul(10).ok_or("scale overflow")?;
        }
        acc = acc.mul_full_prec(&num(scale)).add_full_prec(&num(chunk));
        rest = tail;
    }
    if neg {
        acc = -acc;
    }
    Ok(acc)
}

/// An exact rational `p/q` (q > 0) from a gold token.
struct Rat {
    p: ExactNum,
    q: ExactNum,
}

fn rat(tok: &str) -> Result<Rat, String> {
    let (p, q) = tok
        .split_once('/')
        .ok_or_else(|| format!("not p/q: {tok:?}"))?;
    let q = big_int(q)?;
    if q <= num(0) {
        return Err(format!("non-positive denominator in {tok:?}"));
    }
    Ok(Rat { p: big_int(p)?, q })
}

/// A dyadic `m*2^e` gold token, exactly.
fn dyadic(tok: &str) -> Result<ExactNum, String> {
    let (m, e) = tok
        .split_once("*2^")
        .ok_or_else(|| format!("not m*2^e: {tok:?}"))?;
    let e: i64 = e.parse().map_err(|x| format!("{tok:?}: {x}"))?;
    Ok(big_int(m)?.mul_full_prec(&pow2(e)?))
}

/// The input ball of an exact rational at `prec`: exact for integers, else S1 `p / q`.
fn input_ball(r: &Rat, prec: usize) -> Result<Ball, String> {
    let p = ok("exact p", Ball::exact(plus_zero(&r.p)?, prec))?;
    if r.q == num(1) {
        return Ok(p);
    }
    let q = ok("exact q", Ball::exact(plus_zero(&r.q)?, prec))?;
    ok("p / q", p.div(&q, prec))
}

/// Whether the ball contains the exact rational: `|m·q − p| ≤ r·q` (an `Infinity` radius contains everything).
fn holds(b: &Ball, r: &Rat) -> Result<bool, String> {
    if b.rad().is_infinity() {
        return Ok(true);
    }
    let rad = b.rad().to_exact_num().map_err(|e| format!("{e:?}"))?;
    let d = b.mid().mul_full_prec(&r.q).sub_full_prec(&r.p);
    let rq = rad.mul_full_prec(&r.q);
    Ok(d.abs_cmp(&rq).is_some_and(|c| c <= 0))
}

fn want_holds(what: &str, b: &Ball, r: &Rat) -> Result<(), String> {
    if holds(b, r)? {
        Ok(())
    } else {
        Err(format!("{what}: {b:?} does not contain the exact value"))
    }
}

/// Whether the ball covers the whole gold interval `[lo, hi]` (sufficient for containment, 16.LA.5;
/// at the replay precisions the factor balls are far wider than the 256-bit gold intervals).
fn covers(b: &Ball, lo: &ExactNum, hi: &ExactNum) -> Result<bool, String> {
    if b.rad().is_infinity() {
        return Ok(true);
    }
    let r = b.rad().to_exact_num().map_err(|e| format!("{e:?}"))?;
    Ok(b.mid().sub_full_prec(lo) <= r && hi.sub_full_prec(b.mid()) <= r)
}

fn ball_mat(n: usize, m: usize, a: &[Rat], prec: usize) -> Result<BallMat, String> {
    let mut balls = Vec::new();
    for r in a {
        balls.push(input_ball(r, prec)?);
    }
    ok("BallMat::from_balls", BallMat::from_balls(n, m, balls))
}

fn entry(m: &BallMat, i: usize, j: usize) -> Result<&Ball, String> {
    m.get(i, j).ok_or_else(|| format!("no entry ({i},{j})"))
}

fn pt(v: i64) -> Result<Ball, String> {
    ok("exact", Ball::exact(num(v), 64))
}

fn int_mat(n: usize, m: usize, vals: &[i64]) -> Result<BallMat, String> {
    let mut balls = Vec::new();
    for v in vals {
        balls.push(pt(*v)?);
    }
    ok("from_balls", BallMat::from_balls(n, m, balls))
}

fn int_vec(vals: &[i64]) -> Result<BallVec, String> {
    let mut balls = Vec::new();
    for v in vals {
        balls.push(pt(*v)?);
    }
    Ok(BallVec::from_balls(balls))
}

/// The error must be `variant` with `detail` (an empty `detail` accepts any).
fn want_err<T: core::fmt::Debug>(
    what: &str,
    r: Result<T, BoundError>,
    variant: &str,
    detail: &str,
) -> Result<(), String> {
    let (got_v, got_d) = match &r {
        Err(BoundError::NotPositiveDefinite { detail, .. }) => ("NotPositiveDefinite", *detail),
        Err(BoundError::NotSymmetric { detail, .. }) => ("NotSymmetric", *detail),
        Err(BoundError::Singular { detail, .. }) => ("Singular", *detail),
        Err(BoundError::Resource { detail, .. }) => ("Resource", *detail),
        Err(BoundError::DimensionMismatch { detail, .. }) => ("DimensionMismatch", *detail),
        Err(BoundError::InvalidArgument { detail, .. }) => ("InvalidArgument", *detail),
        Err(e) => return Err(format!("{what}: want {variant} {detail:?}, got {e:?}")),
        Ok(v) => return Err(format!("{what}: want {variant} {detail:?}, got Ok({v:?})")),
    };
    if got_v == variant && (detail.is_empty() || got_d == detail) {
        Ok(())
    } else {
        Err(format!("{what}: want {variant} {detail:?}, got {r:?}"))
    }
}

/// 16.LA.4: cholesky refusal rows certified with exact arithmetic (they must return the named
/// error at every replay prec; `nearsing_neg2` is certified only at `prec ≥ 201`, above the
/// replay precisions, so there `Resource "undecided_pivot"` also passes).
const CHOL_CERTIFIED: [&str; 7] = [
    "cholesky.refuse.zero2",
    "cholesky.refuse.onebyone_neg",
    "cholesky.refuse.onebyone_zero",
    "cholesky.refuse.indefinite2",
    "cholesky.refuse.psd_singular3",
    "cholesky.refuse.nonsym2",
    "cholesky.refuse.neg_def3",
];

/// Every la_cholesky.txt row at {53, 113, 192}: value rows enclose the gold `G` intervals and the
/// exact `L`/`D`, `is_spd` is `True`, and `logdet_spd` overlaps `Σ ln d_j` through S3 `ln` on the
/// exact pivots; refusal rows give the named error (16.LA.4) and `is_spd` is never `True`.
#[test]
fn la1_cholesky_gate_rows_replay_through_zb() -> Result<(), String> {
    let path = golden_dir()
        .join("slices")
        .join("cholesky")
        .join("la_cholesky.txt");
    let text = std::fs::read_to_string(&path)
        .map_err(|e| format!("cannot read {}: {e}", path.display()))?;
    let rows: Vec<Vec<&str>> = text
        .lines()
        .filter(|l| !l.starts_with('#') && !l.trim().is_empty())
        .map(|l| l.split_whitespace().collect())
        .collect();
    if rows.len() != header_rows(&text)? {
        return Err(format!("{} data rows, header disagrees", rows.len()));
    }
    let (mut values, mut refusals) = (0_usize, 0_usize);
    let mut undecided_ids: Vec<String> = Vec::new();
    for prec in REPLAY_PRECS {
        let prec = usize::try_from(prec).map_err(|e| format!("{e}"))?;
        for toks in &rows {
            let id = toks.first().ok_or("empty row")?;
            let n: usize = toks
                .get(1)
                .ok_or("no dims")?
                .parse()
                .map_err(|e| format!("{id}: dims {e}"))?;
            let nn = n.checked_mul(n).ok_or("dims overflow")?;
            let a_r: Vec<Rat> = toks
                .get(2..2 + nn)
                .ok_or("short row")?
                .iter()
                .map(|t| rat(t))
                .collect::<Result<Vec<Rat>, String>>()?;
            let a = ball_mat(n, n, &a_r, prec)?;
            let what = format!("{id}@{prec}");
            if toks.get(2 + nn) == Some(&"ERR") {
                refusals = refusals.checked_add(1).ok_or("count")?;
                let variant = toks.get(3 + nn).ok_or("no variant")?;
                let detail = toks.get(4 + nn).ok_or("no detail")?;
                let certified = CHOL_CERTIFIED.contains(id);
                for (name, got) in [
                    ("cholesky", a.cholesky(prec).map(|_| ())),
                    ("ldl", a.ldl(prec).map(|_| ())),
                ] {
                    match want_err(&format!("{what} {name}"), got, variant, detail) {
                        Ok(()) => {}
                        Err(e) if !certified => {
                            // 16.LA.4: an uncertified refusal row may be undecided instead.
                            let retry = if name == "cholesky" {
                                a.cholesky(prec).map(|_| ())
                            } else {
                                a.ldl(prec).map(|_| ())
                            };
                            want_err(
                                &format!("{what} {name} (or undecided; first: {e})"),
                                retry,
                                "Resource",
                                "undecided_pivot",
                            )?;
                        }
                        Err(e) => return Err(e),
                    }
                }
                let spd = ok(&what, a.is_spd(prec))?;
                if spd == Tri::True || (certified && spd != Tri::False) {
                    return Err(format!("{what}: is_spd {spd:?} on a refusal row"));
                }
                continue;
            }
            values = values.checked_add(1).ok_or("count")?;
            let l_r: Vec<Rat> = toks
                .get(2 + nn..2 + 2 * nn)
                .ok_or("short L")?
                .iter()
                .map(|t| rat(t))
                .collect::<Result<Vec<Rat>, String>>()?;
            let d_r: Vec<Rat> = toks
                .get(2 + 2 * nn..2 + 2 * nn + n)
                .ok_or("short D")?
                .iter()
                .map(|t| rat(t))
                .collect::<Result<Vec<Rat>, String>>()?;
            let g_toks = toks.get(2 + 2 * nn + n..).ok_or("short G")?;
            if g_toks.len() != 2 * nn {
                return Err(format!(
                    "{what}: {} G tokens, want {}",
                    g_toks.len(),
                    2 * nn
                ));
            }
            // A value row whose input ball at this prec also holds non-SPD matrices is honestly
            // undecided (16.LA.2), e.g. nearsing at prec 53; it must decide at a higher prec.
            let chol = match a.cholesky(prec) {
                Ok(c) => c,
                Err(BoundError::Resource {
                    detail: "undecided_pivot",
                    ..
                }) => {
                    undecided_ids.push(format!("{id}@{prec}"));
                    if ok(&what, a.is_spd(prec))? != Tri::Unknown {
                        return Err(format!("{what}: undecided pivot but is_spd not Unknown"));
                    }
                    continue;
                }
                Err(e) => return Err(format!("{what}: cholesky {e:?}")),
            };
            let ldl = match a.ldl(prec) {
                Ok(v) => Some(v),
                Err(BoundError::Resource {
                    detail: "undecided_pivot",
                    ..
                }) => None,
                Err(e) => return Err(format!("{what}: ldl {e:?}")),
            };
            if ok(&what, a.is_spd(prec))? != Tri::True {
                return Err(format!("{what}: is_spd not True on an SPD row"));
            }
            for i in 0..n {
                for j in 0..n {
                    let g = entry(chol.g(), i, j)?;
                    if g.prec() != prec {
                        return Err(format!("{what}: G[{i},{j}] prec {}", g.prec()));
                    }
                    if j > i && !(g.is_exact() && g.mid().is_zero()) {
                        return Err(format!("{what}: G[{i},{j}] upper not exact 0: {g:?}"));
                    }
                    let lo = dyadic(g_toks.get(2 * (i * n + j)).ok_or("G lo")?)?;
                    let hi = dyadic(g_toks.get(2 * (i * n + j) + 1).ok_or("G hi")?)?;
                    if !covers(g, &lo, &hi)? {
                        return Err(format!("{what}: G[{i},{j}] {g:?} misses the gold interval"));
                    }
                    if let Some(ldl) = &ldl {
                        let l = entry(ldl.l(), i, j)?;
                        want_holds(
                            &format!("{what} L[{i},{j}]"),
                            l,
                            l_r.get(i * n + j).ok_or("L rat")?,
                        )?;
                        if i == j && !(l.is_exact() && l.contains(&num(1)) == Tri::True) {
                            return Err(format!("{what}: L[{i},{i}] not exact 1: {l:?}"));
                        }
                        if j > i && !(l.is_exact() && l.mid().is_zero()) {
                            return Err(format!("{what}: L[{i},{j}] upper not exact 0: {l:?}"));
                        }
                    }
                }
                let gkk = entry(chol.g(), i, i)?;
                if gkk.contains(&num(0)) != Tri::False || gkk.mid().is_negative() {
                    return Err(format!(
                        "{what}: G[{i},{i}] not certified positive: {gkk:?}"
                    ));
                }
                if let Some(ldl) = &ldl {
                    let d = ldl.d().get(i).ok_or("d entry")?;
                    want_holds(&format!("{what} d[{i}]"), d, d_r.get(i).ok_or("D rat")?)?;
                }
            }
            // logdet_spd against Σ ln d_j on the exact pivots (S3 ln, a different code path).
            let ld = ok(&what, chol.logdet_spd(prec))?;
            if !ld.is_informative() || ld.prec() != prec {
                return Err(format!("{what}: logdet_spd {ld:?}"));
            }
            let mut oracle = ok("zero", Ball::exact(num(0), prec))?;
            for d in &d_r {
                let term = ok("ln d", input_ball(d, prec)?.ln(prec, &DomainPolicy::Strict))?;
                oracle = ok("sum ln d", oracle.add(&term, prec))?;
            }
            if ld.overlaps(&oracle) == Tri::False {
                return Err(format!(
                    "{what}: logdet_spd {ld:?} disjoint from Σ ln d {oracle:?}"
                ));
            }
        }
    }
    if values == 0 || refusals == 0 {
        return Err(format!("value rows {values}, refusal rows {refusals}"));
    }
    // Only the nearsing family (pivot at the ~200-bit scale, cf. 16.LA.4 certifying
    // nearsing_neg2 only at prec >= 201) may stay undecided at the replay precisions.
    if undecided_ids.iter().any(|u| !u.contains("nearsing")) {
        return Err(format!("undecided value rows: {undecided_ids:?}"));
    }
    Ok(())
}

/// Hand rows: solve, quad_form and logdet_spd on `[[4,2],[2,3]]` (det 8), exact values by hand.
#[test]
fn la1_solve_quad_form_logdet_spd_hand_rows() -> Result<(), String> {
    // no-source: hand-derived: A = [[4,2],[2,3]], A^-1 = (1/8)[[3,-2],[-2,4]], det A = 8,
    // G = [[2,0],[1,sqrt(2)]], L = [[1,0],[1/2,1]], d = [4,2]; A*[1,1] = [6,5];
    // quad([1,0]) = 3/8 and quad([1,1]) = (3-2-2+4)/8 = 3/8; logdet_spd = ln 8 = 3 ln 2.
    let a = int_mat(2, 2, &[4, 2, 2, 3])?;
    let chol = ok("cholesky", a.cholesky(53))?;
    let x = ok("solve", chol.solve(&int_vec(&[6, 5])?, 53))?;
    for i in 0..2 {
        let xi = x.get(i).ok_or("x entry")?;
        want_holds(
            &format!("x[{i}]"),
            xi,
            &Rat {
                p: num(1),
                q: num(1),
            },
        )?;
        if xi.rad().to_exact_num().map_err(|e| format!("{e:?}"))? > pow2(-40)? {
            return Err(format!("x[{i}] radius not tight: {xi:?}"));
        }
    }
    for r in [[1, 0], [1, 1]] {
        let q = ok("quad_form", chol.quad_form(&int_vec(&r)?, 53))?;
        want_holds(
            "quad",
            &q,
            &Rat {
                p: num(3),
                q: num(8),
            },
        )?;
        if q.rad().to_exact_num().map_err(|e| format!("{e:?}"))? > pow2(-40)? {
            return Err(format!("quad radius not tight: {q:?}"));
        }
    }
    let ld = ok("logdet_spd", chol.logdet_spd(53))?;
    let ln8 = ok("ln 8", pt(8)?.ln(53, &DomainPolicy::Strict))?;
    if ld.overlaps(&ln8) == Tri::False
        || ld.rad().to_exact_num().map_err(|e| format!("{e:?}"))? > pow2(-40)?
    {
        return Err(format!("logdet_spd {ld:?}, ln 8 {ln8:?}"));
    }
    let ldl = ok("ldl", a.ldl(53))?;
    want_holds(
        "l10",
        entry(ldl.l(), 1, 0)?,
        &Rat {
            p: num(1),
            q: num(2),
        },
    )?;
    want_holds(
        "d0",
        ldl.d().get(0).ok_or("d0")?,
        &Rat {
            p: num(4),
            q: num(1),
        },
    )?;
    want_holds(
        "d1",
        ldl.d().get(1).ok_or("d1")?,
        &Rat {
            p: num(2),
            q: num(1),
        },
    )?;
    let g = chol.into_g();
    want_holds(
        "g00",
        entry(&g, 0, 0)?,
        &Rat {
            p: num(2),
            q: num(1),
        },
    )?;
    want_holds(
        "g10",
        entry(&g, 1, 0)?,
        &Rat {
            p: num(1),
            q: num(1),
        },
    )?;
    // b_len and prec order on the factor ops.
    let chol = ok("cholesky", a.cholesky(53))?;
    want_err(
        "solve b_len",
        chol.solve(&int_vec(&[1])?, 53),
        "DimensionMismatch",
        "b_len",
    )?;
    want_err(
        "quad b_len",
        chol.quad_form(&int_vec(&[1, 2, 3])?, 53),
        "DimensionMismatch",
        "b_len",
    )?;
    want_err(
        "solve prec",
        chol.solve(&int_vec(&[1])?, 0),
        "InvalidArgument",
        "",
    )?;
    want_err(
        "quad prec",
        chol.quad_form(&int_vec(&[1])?, 0),
        "InvalidArgument",
        "",
    )?;
    want_err("logdet prec", chol.logdet_spd(0), "InvalidArgument", "")
}

/// Certified refusals, undecided pivots, the lower-triangle reading, shape and empty rows.
#[test]
fn la1_refusals_undecided_and_shape_rows() -> Result<(), String> {
    // no-source: hand-derived: [[-1]] and [[0]] have pivot upper bound <= 0 (certified not SPD);
    // 1 ± 2 straddles 0 (undecided); [[4,9],[2,3]] has disjoint 9 vs 2 (not symmetric), while an
    // upper ball 2 ± 4 overlapping the lower 2 passes and the lower triangle factors as [[4,2],[2,3]].
    for v in [-1, 0] {
        let a = int_mat(1, 1, &[v])?;
        want_err("cholesky", a.cholesky(53), "NotPositiveDefinite", "a")?;
        want_err("ldl", a.ldl(53), "NotPositiveDefinite", "a")?;
        if ok("is_spd", a.is_spd(53))? != Tri::False {
            return Err(format!("is_spd [[{v}]] not False"));
        }
    }
    let straddle = ok(
        "straddle",
        Ball::from_mid_rad(
            num(1),
            ok("mag", Mag::finite(0x8000_0000_0000_0000, 2))?,
            64,
        ),
    )?;
    let a = ok("from_balls", BallMat::from_balls(1, 1, vec![straddle]))?;
    want_err(
        "cholesky straddle",
        a.cholesky(53),
        "Resource",
        "undecided_pivot",
    )?;
    want_err("ldl straddle", a.ldl(53), "Resource", "undecided_pivot")?;
    if ok("is_spd", a.is_spd(53))? != Tri::Unknown {
        return Err("is_spd straddle not Unknown".to_string());
    }
    let nonsym = int_mat(2, 2, &[4, 9, 2, 3])?;
    want_err("cholesky nonsym", nonsym.cholesky(53), "NotSymmetric", "a")?;
    want_err("ldl nonsym", nonsym.ldl(53), "NotSymmetric", "a")?;
    if ok("is_spd", nonsym.is_spd(53))? != Tri::False {
        return Err("is_spd nonsym not False".to_string());
    }
    let wide_upper = ok(
        "wide upper",
        Ball::from_mid_rad(
            num(2),
            ok("mag", Mag::finite(0x8000_0000_0000_0000, 3))?,
            64,
        ),
    )?;
    let a = ok(
        "from_balls",
        BallMat::from_balls(2, 2, vec![pt(4)?, wide_upper, pt(2)?, pt(3)?]),
    )?;
    let chol = ok("cholesky overlapping upper", a.cholesky(53))?;
    want_holds(
        "g00",
        entry(chol.g(), 0, 0)?,
        &Rat {
            p: num(2),
            q: num(1),
        },
    )?;
    // Shape, prec order (prec first, 16.LA.3), and the empty matrix.
    let rect = int_mat(2, 3, &[1, 2, 3, 4, 5, 6])?;
    want_err(
        "cholesky rect",
        rect.cholesky(53),
        "DimensionMismatch",
        "rectangular",
    )?;
    want_err("ldl rect", rect.ldl(53), "DimensionMismatch", "rectangular")?;
    want_err(
        "is_spd rect",
        rect.is_spd(53),
        "DimensionMismatch",
        "rectangular",
    )?;
    want_err(
        "cholesky prec first",
        rect.cholesky(0),
        "InvalidArgument",
        "",
    )?;
    want_err("ldl prec first", rect.ldl(0), "InvalidArgument", "")?;
    want_err("is_spd prec first", rect.is_spd(0), "InvalidArgument", "")?;
    let empty = ok("empty", BallMat::from_balls(0, 0, Vec::new()))?;
    let chol = ok("empty cholesky", empty.cholesky(53))?;
    if chol.g().nrows() != 0 || ok("empty is_spd", empty.is_spd(53))? != Tri::True {
        return Err("empty factor/is_spd wrong".to_string());
    }
    let ldl = ok("empty ldl", empty.ldl(53))?;
    if ldl.l().nrows() != 0 || !ldl.d().is_empty() {
        return Err("empty ldl wrong".to_string());
    }
    let x = ok("empty solve", chol.solve(&int_vec(&[])?, 53))?;
    let q = ok("empty quad", chol.quad_form(&int_vec(&[])?, 53))?;
    let ld = ok("empty logdet_spd", chol.logdet_spd(53))?;
    if !x.is_empty() || !q.is_exact() || !q.mid().is_zero() || !ld.is_exact() || !ld.mid().is_zero()
    {
        return Err(format!("empty solve/quad/logdet: {x:?} {q:?} {ld:?}"));
    }
    Ok(())
}

/// Ceiling rows: `prec > MAX_PRECISION` is `InvalidArgument` first everywhere; at
/// `prec = MAX_PRECISION` the factorisation/solve/quad paths work through the working-width
/// bodies on exact rows, while `logdet_spd` on a non-unit diagonal is the honest `Resource`
/// of `Ball::ln` (16.S3.2) and an exact unit diagonal is exactly 0.
#[test]
fn la1_ceiling_rows() -> Result<(), String> {
    // no-source: hand-derived: [[4]] has G = [[2]] and logdet_spd = ln 4; [[1]] has G = [[1]]
    // and logdet_spd = 0 exactly; [[2,1],[1,2]] has d = [2, 3/2], l_10 = 1/2 (all dyadic/exact,
    // so the MAX_PRECISION rows stay cheap); solve [[4]] x = [8] gives x = [2], quad([1]) = 1/4.
    let over = MAX_PRECISION.checked_add(1).ok_or("MAX + 1")?;
    let a = int_mat(1, 1, &[4])?;
    want_err("cholesky over", a.cholesky(over), "InvalidArgument", "")?;
    want_err("ldl over", a.ldl(over), "InvalidArgument", "")?;
    want_err("is_spd over", a.is_spd(over), "InvalidArgument", "")?;
    let chol = ok("cholesky MAX", a.cholesky(MAX_PRECISION))?;
    let g00 = entry(chol.g(), 0, 0)?;
    if g00.prec() != MAX_PRECISION || !g00.is_exact() || g00.contains(&num(2)) != Tri::True {
        return Err(format!("G at MAX: {g00:?}"));
    }
    if ok("is_spd MAX", a.is_spd(MAX_PRECISION))? != Tri::True {
        return Err("is_spd at MAX not True".to_string());
    }
    let x = ok("solve MAX", chol.solve(&int_vec(&[8])?, MAX_PRECISION))?;
    want_holds(
        "x MAX",
        x.get(0).ok_or("x")?,
        &Rat {
            p: num(2),
            q: num(1),
        },
    )?;
    let q = ok("quad MAX", chol.quad_form(&int_vec(&[1])?, MAX_PRECISION))?;
    want_holds(
        "quad MAX",
        &q,
        &Rat {
            p: num(1),
            q: num(4),
        },
    )?;
    want_err(
        "solve over",
        chol.solve(&int_vec(&[8])?, over),
        "InvalidArgument",
        "",
    )?;
    want_err(
        "quad over",
        chol.quad_form(&int_vec(&[1])?, over),
        "InvalidArgument",
        "",
    )?;
    want_err(
        "logdet_spd over",
        chol.logdet_spd(over),
        "InvalidArgument",
        "",
    )?;
    want_err(
        "logdet_spd MAX non-unit",
        chol.logdet_spd(MAX_PRECISION),
        "Resource",
        "working precision prec + 64 exceeds MAX_PRECISION",
    )?;
    let unit = ok(
        "unit cholesky",
        int_mat(1, 1, &[1])?.cholesky(MAX_PRECISION),
    )?;
    let ld = ok("logdet_spd MAX unit", unit.logdet_spd(MAX_PRECISION))?;
    if !ld.is_exact() || !ld.mid().is_zero() || ld.prec() != MAX_PRECISION {
        return Err(format!("unit logdet_spd at MAX: {ld:?}"));
    }
    let ldl = ok("ldl MAX", int_mat(2, 2, &[2, 1, 1, 2])?.ldl(MAX_PRECISION))?;
    want_holds(
        "l10 MAX",
        entry(ldl.l(), 1, 0)?,
        &Rat {
            p: num(1),
            q: num(2),
        },
    )?;
    want_holds(
        "d1 MAX",
        ldl.d().get(1).ok_or("d1")?,
        &Rat {
            p: num(3),
            q: num(2),
        },
    )?;
    Ok(())
}
