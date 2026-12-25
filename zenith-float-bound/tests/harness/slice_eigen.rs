//! Slice LA5 harness rows (`src/eigen.rs`). Owned by slice LA5 alone (H08 taken live:
//! `eig_sym` LA5a and `eig` LA5b Gershgorin baseline).
//! Exact golds: Cassie (owns the zb LA exact golds, 2026-10-24).
//! Goldens: tests/goldens/slices/eigen/ (its own SHA256SUMS and GENERATORS). Mutants:
//! tools/mutants/manifest.d/eigen.txt, ids 1400..=1499.
//! Golden file headers for this slice are declared here, not in tests/common/goldens.rs.
//! CONTRACT 16.LA5a.1 to 16.LA5a.6, 16.LA5b.1 to 16.LA5b.5, 16.LA.2 to 16.LA.6. The symmetric
//! replay runs at the precisions {53, 113, 192}. `la_eig_general.txt` has zero rows (the
//! general oracle rows below are hand/mpmath rows stated in the test, not goldens).
//! COVERS: BallMat::eig_sym, BallMat::eig

use crate::common::goldens::golden_dir;
use zenith_float_bound::array::{BallMat, BallVec};
use zenith_float_bound::ball::Ball;
use zenith_float_bound::enclosure::Enclosure;
use zenith_float_bound::error::BoundError;
use zenith_float_bound::mag::Mag;
use zenith_float_bound::policy::EigOpts;
use zenith_float_bound::tri::Tri;
use zenith_float_bound::MAX_PRECISION;
use zenith_float_num::ExactNum;

/// The replay precisions, as in the other LA slices (the gold file has no `prec` column).
const REPLAY_PRECS: [usize; 3] = [53, 113, 192];

fn ok<T>(what: &str, r: Result<T, BoundError>) -> Result<T, String> {
    r.map_err(|e| format!("{what}: unexpected {e:?}"))
}

fn num(v: i64) -> ExactNum {
    ExactNum::from(v)
}

/// A copy of an ExactNum without Clone (zero-clone rule): x + 0 at full precision.
fn copy_num(x: &ExactNum) -> ExactNum {
    x.add_full_prec(&num(0))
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

/// Whether the ball contains the exact rational: `|m*q - p| <= r*q`.
fn holds(b: &Ball, r: &Rat) -> Result<bool, String> {
    if b.rad().is_infinity() {
        return Ok(true);
    }
    let rad = b.rad().to_exact_num().map_err(|e| format!("{e:?}"))?;
    let d = b.mid().mul_full_prec(&r.q).sub_full_prec(&r.p);
    let rq = rad.mul_full_prec(&r.q);
    Ok(d.abs_cmp(&rq).is_some_and(|c| c <= 0))
}

/// Whether the ball covers the whole gold interval `[lo, hi]` (sufficient for containment,
/// 16.LA5a.5; rational-eigenvalue rows are instead decided exactly by `holds`).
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

/// The error must be `variant` with `detail` (an empty `detail` accepts any).
fn want_err<T: core::fmt::Debug>(
    what: &str,
    r: Result<T, BoundError>,
    variant: &str,
    detail: &str,
) -> Result<(), String> {
    let (got_v, got_d) = match &r {
        Err(BoundError::NotSymmetric { detail, .. }) => ("NotSymmetric", *detail),
        Err(BoundError::NotConverged { detail, .. }) => ("NotConverged", *detail),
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

fn eig_sym(a: &BallMat, prec: usize) -> Result<BallVec, String> {
    ok("eig_sym", a.eig_sym(&EigOpts::default(), prec))
}

/// Ball `i` of an eigenvalue vector, with its prec checked.
fn eig_at(v: &BallVec, i: usize, prec: usize) -> Result<&Ball, String> {
    let b = v.get(i).ok_or_else(|| format!("no eigenvalue {i}"))?;
    if b.prec() != prec {
        return Err(format!("eigenvalue {i} prec {}, want {prec}", b.prec()));
    }
    Ok(b)
}

/// The ball contains the exact integer `v` and is informative.
fn want_contains_int(what: &str, b: &Ball, v: i64) -> Result<(), String> {
    if !b.is_informative() || b.contains(&num(v)) != Tri::True {
        return Err(format!("{what}: {b:?} does not contain {v}"));
    }
    Ok(())
}

/// Every la_eig.txt row (25: 24 value, 1 refusal) at {53, 113, 192}: ball `i` covers the gold
/// `[lo_i, hi_i]` interval, or (rational eigenvalue token) contains the exact eigenvalue
/// (16.LA5a.5; the scale rows at high prec are narrower than the 256-bit gold interval, so
/// covering it is not required there, 16.LA.5). Midpoints ascend and radii stay within
/// `2^(10-prec) * max(1, |mid|)` (tightness: dropping rho, delta or f widens or shifts a ball
/// past this on the hilbert/scale rows).
#[test]
fn la5a_eig_sym_gate_rows_replay_through_zb() -> Result<(), String> {
    let path = golden_dir().join("slices").join("eigen").join("la_eig.txt");
    let text = std::fs::read_to_string(&path)
        .map_err(|e| format!("cannot read {}: {e}", path.display()))?;
    let want_rows: usize = text
        .lines()
        .find_map(|l| l.strip_prefix("# rows: "))
        .ok_or("no '# rows:' header")?
        .trim()
        .parse()
        .map_err(|e| format!("bad '# rows:' header: {e}"))?;
    let rows: Vec<Vec<&str>> = text
        .lines()
        .filter(|l| !l.starts_with('#') && !l.trim().is_empty())
        .map(|l| l.split_whitespace().collect())
        .collect();
    if rows.len() != want_rows || want_rows != 25 {
        return Err(format!("{} data rows, header {want_rows}", rows.len()));
    }
    let (mut values, mut refusals) = (0_usize, 0_usize);
    for prec in REPLAY_PRECS {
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
                want_err(
                    &what,
                    a.eig_sym(&EigOpts::default(), prec).map(|_| ()),
                    variant,
                    detail,
                )?;
                continue;
            }
            values = values.checked_add(1).ok_or("count")?;
            // charpoly[n+1], then {exact lo hi}[n].
            let charpoly: Vec<Rat> = toks
                .get(2 + nn..2 + nn + n + 1)
                .ok_or("short charpoly")?
                .iter()
                .map(|t| rat(t))
                .collect::<Result<Vec<Rat>, String>>()?;
            let tail = toks.get(2 + nn + n + 1..).ok_or("short tail")?;
            if tail.len() != 3 * n {
                return Err(format!(
                    "{what}: {} tail fields, want {}",
                    tail.len(),
                    3 * n
                ));
            }
            let got = eig_sym(&a, prec)?;
            if got.len() != n {
                return Err(format!("{what}: {} eigenvalues, want {n}", got.len()));
            }
            let prec_i64 = i64::try_from(prec).map_err(|e| format!("{e}"))?;
            for i in 0..n {
                let b = eig_at(&got, i, prec)?;
                if !b.is_informative() {
                    return Err(format!("{what}: eigenvalue {i} all reals: {b:?}"));
                }
                if i > 0 {
                    let prev = eig_at(&got, i - 1, prec)?;
                    if prev.mid() > b.mid() {
                        return Err(format!("{what}: midpoints not ascending at {i}"));
                    }
                }
                let exact_tok = tail.get(3 * i).ok_or("exact token")?;
                let lo = dyadic(tail.get(3 * i + 1).ok_or("lo token")?)?;
                let hi = dyadic(tail.get(3 * i + 2).ok_or("hi token")?)?;
                let contained = if covers(b, &lo, &hi)? {
                    true
                } else if *exact_tok != "alg" {
                    holds(b, &rat(exact_tok)?)?
                } else {
                    // Narrower than the gold interval: exact Sturm count (16.LA5a.5).
                    sturm_contains(b, i, &charpoly)?
                };
                if !contained {
                    return Err(format!(
                        "{what}: eigenvalue {i} {b:?} misses the gold interval"
                    ));
                }
                // Tightness bound on the radius.
                let rad = b.rad().to_exact_num().map_err(|e| format!("{e:?}"))?;
                let abs_mid = if b.mid().is_negative() {
                    -copy_num(b.mid())
                } else {
                    copy_num(b.mid())
                };
                let scale = if abs_mid > num(1) { abs_mid } else { num(1) };
                let bound = pow2(10 - prec_i64)?.mul_full_prec(&scale);
                if rad > bound {
                    return Err(format!("{what}: eigenvalue {i} radius too wide: {b:?}"));
                }
            }
        }
    }
    if values != 24 * REPLAY_PRECS.len() || refusals != REPLAY_PRECS.len() {
        return Err(format!("value rows {values}, refusal rows {refusals}"));
    }
    Ok(())
}

/// Known symmetric matrices: enclosures contain the exact eigenvalues, radii shrink with
/// prec, and the trace/determinant identities hold as ball containments (residual checks).
#[test]
fn la5a_eig_sym_known_matrices_and_radius_shrinks() -> Result<(), String> {
    // no-source: hand-derived eigenvalues: [[2,1],[1,2]] -> 1, 3; [[3,1],[1,3]] -> 2, 4;
    // [[1,2],[2,4]] -> 0, 5; diag(5,5,5) -> 5,5,5; [[0,1],[1,0]] -> -1, 1;
    // block diag([[2,1],[1,2]], [7]) -> 1, 3, 7.
    let cases: [(usize, &[i64], &[i64]); 6] = [
        (2, &[2, 1, 1, 2], &[1, 3]),
        (2, &[3, 1, 1, 3], &[2, 4]),
        (2, &[1, 2, 2, 4], &[0, 5]),
        (3, &[5, 0, 0, 0, 5, 0, 0, 0, 5], &[5, 5, 5]),
        (2, &[0, 1, 1, 0], &[-1, 1]),
        (3, &[2, 1, 0, 1, 2, 0, 0, 0, 7], &[1, 3, 7]),
    ];
    for (n, vals, eigs) in cases {
        let a = int_mat(n, n, vals)?;
        for prec in REPLAY_PRECS {
            let got = eig_sym(&a, prec)?;
            for (i, want) in eigs.iter().enumerate() {
                want_contains_int(
                    &format!("case {vals:?}@{prec}[{i}]"),
                    eig_at(&got, i, prec)?,
                    *want,
                )?;
            }
        }
    }
    // Radius shrinks as prec grows (same matrix, each eigenvalue).
    let a = int_mat(2, 2, &[2, 1, 1, 2])?;
    let mut prev: Vec<Mag> = Vec::new();
    for prec in REPLAY_PRECS {
        let got = eig_sym(&a, prec)?;
        let mut radii = Vec::new();
        for i in 0..2 {
            let b = eig_at(&got, i, prec)?;
            radii.push(
                Mag::finite(
                    b.rad().mant().ok_or("finite radius")?,
                    b.rad().exp().ok_or("finite radius")?,
                )
                .map_err(|e| format!("{e:?}"))?,
            );
        }
        if !prev.is_empty() {
            for (i, (old, new)) in prev.iter().zip(radii.iter()).enumerate() {
                if new >= old {
                    return Err(format!("radius {i} did not shrink at prec {prec}"));
                }
            }
        }
        prev = radii;
    }
    // Trace and determinant residuals: sum of eigenvalue balls contains tr A = 4, product
    // contains det A = 3, for [[2,1],[1,2]] at prec 113.
    let got = eig_sym(&a, 113)?;
    let e0 = eig_at(&got, 0, 113)?;
    let e1 = eig_at(&got, 1, 113)?;
    let e0_copy = ok(
        "copy",
        Ball::from_mid_rad(
            copy_num(e0.mid()),
            Mag::finite(e0.rad().mant().ok_or("rad")?, e0.rad().exp().ok_or("rad")?)
                .map_err(|e| format!("{e:?}"))?,
            113,
        ),
    )?;
    let sum = ok("sum", e0_copy.add(e1, 113))?;
    want_contains_int("trace", &sum, 4)?;
    let e0_copy = ok(
        "copy",
        Ball::from_mid_rad(
            copy_num(e0.mid()),
            Mag::finite(e0.rad().mant().ok_or("rad")?, e0.rad().exp().ok_or("rad")?)
                .map_err(|e| format!("{e:?}"))?,
            113,
        ),
    )?;
    let prod = ok("prod", e0_copy.mul(e1, 113))?;
    want_contains_int("det", &prod, 3)?;
    Ok(())
}

/// Ball inputs: the radius matrix widens the enclosures (rho), and the lower triangle is the
/// reading when the symmetric pair merely overlaps.
#[test]
fn la5a_eig_sym_ball_input_radius_and_lower_reading() -> Result<(), String> {
    // diag(1 +- 1/4, 4 +- 1/2): eigenvalues of every matrix in the ball cover [3/4, 5/4] and
    // [7/2, 9/2] (diagonal matrices), so the enclosures must cover those intervals.
    let quarter = Mag::finite(0x8000_0000_0000_0000, -1).map_err(|e| format!("{e:?}"))?;
    let half = Mag::finite(0x8000_0000_0000_0000, 0).map_err(|e| format!("{e:?}"))?;
    let balls = vec![
        ok("a00", Ball::from_mid_rad(num(1), quarter, 64))?,
        pt(0)?,
        pt(0)?,
        ok("a11", Ball::from_mid_rad(num(4), half, 64))?,
    ];
    let a = ok("from_balls", BallMat::from_balls(2, 2, balls))?;
    let got = eig_sym(&a, 53)?;
    let lo0 = pow2(-2)?.mul_full_prec(&num(3));
    let hi0 = pow2(-2)?.mul_full_prec(&num(5));
    if !covers(eig_at(&got, 0, 53)?, &lo0, &hi0)? {
        return Err(format!(
            "ball diag eigenvalue 0 misses [3/4, 5/4]: {:?}",
            eig_at(&got, 0, 53)?
        ));
    }
    let lo1 = pow2(-1)?.mul_full_prec(&num(7));
    let hi1 = pow2(-1)?.mul_full_prec(&num(9));
    if !covers(eig_at(&got, 1, 53)?, &lo1, &hi1)? {
        return Err(format!(
            "ball diag eigenvalue 1 misses [7/2, 9/2]: {:?}",
            eig_at(&got, 1, 53)?
        ));
    }
    // [[2, 1 +- 1], [0, 3]]: the pair [0,2] / [0,0] overlaps, so no NotSymmetric; the lower
    // triangle diag(2, 3) is read and the eigenvalues are 2, 3.
    let one = Mag::finite(0x8000_0000_0000_0000, 1).map_err(|e| format!("{e:?}"))?;
    let balls = vec![
        pt(2)?,
        ok("a01", Ball::from_mid_rad(num(1), one, 64))?,
        pt(0)?,
        pt(3)?,
    ];
    let a = ok("from_balls", BallMat::from_balls(2, 2, balls))?;
    let got = eig_sym(&a, 53)?;
    want_contains_int("lower reading 0", eig_at(&got, 0, 53)?, 2)?;
    want_contains_int("lower reading 1", eig_at(&got, 1, 53)?, 3)?;
    Ok(())
}

/// Refusals in 16.LA.3 order, sweep budget, cluster flag, empty and all-reals inputs.
#[test]
fn la5a_eig_sym_refusals_and_edges() -> Result<(), String> {
    let a = int_mat(2, 2, &[2, 1, 1, 2])?;
    let rect = int_mat(2, 3, &[1, 2, 3, 4, 5, 6])?;
    let nonsym = int_mat(2, 2, &[0, 1, -1, 0])?;
    // prec first: above the ceiling and zero, before shape and symmetry.
    want_err(
        "prec>MAX rect",
        rect.eig_sym(&EigOpts::default(), MAX_PRECISION + 1)
            .map(|_| ()),
        "InvalidArgument",
        "",
    )?;
    want_err(
        "prec>MAX nonsym",
        nonsym
            .eig_sym(&EigOpts::default(), MAX_PRECISION + 1)
            .map(|_| ()),
        "InvalidArgument",
        "",
    )?;
    want_err(
        "prec 0",
        a.eig_sym(&EigOpts::default(), 0).map(|_| ()),
        "InvalidArgument",
        "",
    )?;
    want_err(
        "rect",
        rect.eig_sym(&EigOpts::default(), 53).map(|_| ()),
        "DimensionMismatch",
        "rectangular",
    )?;
    want_err(
        "nonsym",
        nonsym.eig_sym(&EigOpts::default(), 53).map(|_| ()),
        "NotSymmetric",
        "a",
    )?;
    // Sweep budget: zero sweeps on a non-diagonal midpoint is NotConverged; on a diagonal
    // midpoint the stopping rule already holds and the result is Ok.
    let mut opts = EigOpts::default();
    opts.max_sweeps = 0;
    want_err(
        "no sweeps",
        a.eig_sym(&opts, 53).map(|_| ()),
        "NotConverged",
        "",
    )?;
    let diag = int_mat(2, 2, &[3, 0, 0, -2])?;
    let got = ok("diag no sweeps", diag.eig_sym(&opts, 53))?;
    want_contains_int("diag 0", eig_at(&got, 0, 53)?, -2)?;
    want_contains_int("diag 1", eig_at(&got, 1, 53)?, 3)?;
    // One sweep is not enough at prec 192 for a 3x3 with all off-diagonals nonzero.
    let a3 = int_mat(3, 3, &[2, 1, 1, 1, 3, 1, 1, 1, 4])?;
    opts.max_sweeps = 1;
    want_err(
        "one sweep",
        a3.eig_sym(&opts, 192).map(|_| ()),
        "NotConverged",
        "",
    )?;
    // cluster has no effect in this version: identical balls either way.
    let mut clustered = EigOpts::default();
    clustered.cluster = true;
    let mut unclustered = EigOpts::default();
    unclustered.cluster = false;
    let g1 = ok("cluster", a.eig_sym(&clustered, 53))?;
    let g2 = ok("no cluster", a.eig_sym(&unclustered, 53))?;
    for i in 0..2 {
        if !eig_at(&g1, i, 53)?.identical(eig_at(&g2, i, 53)?) {
            return Err(format!("cluster changed eigenvalue {i}"));
        }
    }
    // Empty and 1x1.
    let empty = ok("empty", BallMat::from_balls(0, 0, Vec::new()))?;
    if !eig_sym(&empty, 53)?.is_empty() {
        return Err("empty eig_sym not empty".to_string());
    }
    let one = int_mat(1, 1, &[-7])?;
    let got = eig_sym(&one, 53)?;
    want_contains_int("1x1", eig_at(&got, 0, 53)?, -7)?;
    // An all-reals entry gives all-reals balls, Ok (16.LA5a.4).
    let balls = vec![
        ok("all reals", Ball::all_reals(64))?,
        pt(0)?,
        pt(0)?,
        pt(1)?,
    ];
    let a = ok("from_balls", BallMat::from_balls(2, 2, balls))?;
    let got = eig_sym(&a, 53)?;
    for i in 0..2 {
        if eig_at(&got, i, 53)?.is_informative() {
            return Err(format!("all-reals input eigenvalue {i} informative"));
        }
    }
    Ok(())
}

/// Ceiling: `prec = MAX_PRECISION` works at the working width above it on exact rows;
/// `prec > MAX_PRECISION` is `InvalidArgument` (checked in the refusals test).
#[test]
fn la5a_eig_sym_at_max_precision() -> Result<(), String> {
    let diag = int_mat(2, 2, &[3, 0, 0, -2])?;
    let got = eig_sym(&diag, MAX_PRECISION)?;
    want_contains_int("MAX diag 0", eig_at(&got, 0, MAX_PRECISION)?, -2)?;
    want_contains_int("MAX diag 1", eig_at(&got, 1, MAX_PRECISION)?, 3)?;
    // A rotation at a large prec: [[2,1],[1,2]] -> 1, 3 with a tiny radius.
    let a = int_mat(2, 2, &[2, 1, 1, 2])?;
    let got = eig_sym(&a, 4096)?;
    for (i, want) in [1_i64, 3].iter().enumerate() {
        let b = eig_at(&got, i, 4096)?;
        want_contains_int("4096", b, *want)?;
        let rad = b.rad().to_exact_num().map_err(|e| format!("{e:?}"))?;
        if rad > pow2(-4000)? {
            return Err(format!("4096 radius too wide: {b:?}"));
        }
    }
    Ok(())
}

// ---- Exact Sturm fallback (16.LA5a.5) -----------------------------------------------------------------
// When a ball does not cover the whole gold interval (it can be narrower, e.g. scale_tiny),
// containment of the i-th eigenvalue is decided exactly: a Sturm count over the gold charpoly
// at the ball's rational endpoints. Rationals are reduced by gcd at every step.

/// An exact rational in lowest terms, denominator positive.
// No Clone derive (zero-clone rule); copy_xrat below.
struct XRat {
    p: ExactNum,
    q: ExactNum,
}

fn copy_xrat(r: &XRat) -> XRat {
    XRat {
        p: copy_num(&r.p),
        q: copy_num(&r.q),
    }
}

fn copy_poly(p: &XPoly) -> XPoly {
    p.iter().map(copy_xrat).collect()
}

fn gcd_int(a: &ExactNum, b: &ExactNum) -> ExactNum {
    let mut a = copy_num(a).abs();
    let mut b = copy_num(b).abs();
    while !b.is_zero() {
        let r = a.rem(&b);
        a = b;
        b = r;
    }
    if a.is_zero() {
        num(1)
    } else {
        a
    }
}

fn xrat(p: ExactNum, q: ExactNum) -> Result<XRat, String> {
    if q.is_zero() {
        return Err("xrat zero denominator".to_string());
    }
    let (p, q) = if q.is_negative() { (-p, -q) } else { (p, q) };
    if p.is_zero() {
        return Ok(XRat {
            p: num(0),
            q: num(1),
        });
    }
    let g = gcd_int(&p, &q);
    // Exact division: g divides both parts; div_full_prec is not a thing, so divide by the
    // reciprocal-free route p/g via ExactNum division at a precision covering both operands,
    // then check exactness by multiplying back.
    let div_exact_int = |x: &ExactNum| -> Result<ExactNum, String> {
        let prec = x.precision().unwrap_or(64).max(g.precision().unwrap_or(64)) + 64;
        let y = copy_num(x).div(&g, prec, zenith_float_num::RoundingMode::ToEven);
        if y.mul_full_prec(&g) == *x {
            Ok(y)
        } else {
            Err("gcd division not exact".to_string())
        }
    };
    Ok(XRat {
        p: div_exact_int(&p)?,
        q: div_exact_int(&q)?,
    })
}

fn xrat_of_rat(r: &Rat) -> Result<XRat, String> {
    xrat(copy_num(&r.p), copy_num(&r.q))
}

/// A dyadic ExactNum as an exact rational (multiply out the power of two).
fn xrat_of_dyadic(x: &ExactNum) -> Result<XRat, String> {
    let mut p = copy_num(x);
    let mut q = num(1);
    let mut steps = 0_usize;
    while !p.is_int() {
        p = p.mul_full_prec(&num(2));
        q = q.mul_full_prec(&num(2));
        steps = steps.checked_add(1).ok_or("dyadic steps")?;
        if steps > 200_000 {
            return Err("dyadic endpoint too deep".to_string());
        }
    }
    xrat(p, q)
}

impl XRat {
    fn zero() -> XRat {
        XRat {
            p: num(0),
            q: num(1),
        }
    }
    fn is_zero(&self) -> bool {
        self.p.is_zero()
    }
    fn sign(&self) -> i32 {
        if self.p.is_zero() {
            0
        } else if self.p.is_negative() {
            -1
        } else {
            1
        }
    }
    fn neg(&self) -> XRat {
        XRat {
            p: -copy_num(&self.p),
            q: copy_num(&self.q),
        }
    }
    fn add(&self, o: &XRat) -> Result<XRat, String> {
        xrat(
            self.p
                .mul_full_prec(&o.q)
                .add_full_prec(&o.p.mul_full_prec(&self.q)),
            self.q.mul_full_prec(&o.q),
        )
    }
    fn sub(&self, o: &XRat) -> Result<XRat, String> {
        self.add(&o.neg())
    }
    fn mul(&self, o: &XRat) -> Result<XRat, String> {
        xrat(self.p.mul_full_prec(&o.p), self.q.mul_full_prec(&o.q))
    }
    fn div(&self, o: &XRat) -> Result<XRat, String> {
        if o.is_zero() {
            return Err("xrat division by zero".to_string());
        }
        xrat(self.p.mul_full_prec(&o.q), self.q.mul_full_prec(&o.p))
    }
}

/// A polynomial with rational coefficients, highest degree first, no leading zeros
/// (the zero polynomial is empty).
type XPoly = Vec<XRat>;

fn poly_trim(mut p: XPoly) -> XPoly {
    let first = p.iter().position(|c| !c.is_zero()).unwrap_or(p.len());
    p.drain(..first);
    p
}

fn poly_deriv(p: &XPoly) -> Result<XPoly, String> {
    if p.len() <= 1 {
        return Ok(Vec::new());
    }
    let deg = p.len() - 1;
    let mut out = Vec::new();
    for (i, c) in p.iter().take(deg).enumerate() {
        let k = i64::try_from(deg - i).map_err(|e| format!("{e}"))?;
        out.push(c.mul(&xrat(num(k), num(1))?)?);
    }
    Ok(poly_trim(out))
}

/// Remainder of `a` modulo `b` (b nonzero), exact.
fn poly_rem(a: &XPoly, b: &XPoly) -> Result<XPoly, String> {
    let mut r = copy_poly(a);
    if b.is_empty() {
        return Err("poly_rem by zero".to_string());
    }
    while !r.is_empty() && r.len() >= b.len() {
        let factor = r
            .first()
            .ok_or("rem lead")?
            .div(b.first().ok_or("rem lead b")?)?;
        let shift = r.len() - b.len();
        let mut sub: XPoly = core::iter::repeat_with(XRat::zero).take(shift).collect();
        // sub = factor * x^shift * b, aligned to r's length (highest first).
        let mut aligned: XPoly = Vec::new();
        for c in b.iter() {
            aligned.push(c.mul(&factor)?);
        }
        aligned.append(&mut sub);
        let mut next = Vec::new();
        for (x, y) in r.iter().zip(aligned.iter()) {
            next.push(x.sub(y)?);
        }
        r = poly_trim(next);
    }
    Ok(r)
}

fn poly_eval_sign(p: &XPoly, x: &XRat) -> Result<i32, String> {
    let mut acc = XRat::zero();
    for c in p {
        acc = acc.mul(x)?.add(c)?;
    }
    Ok(acc.sign())
}

/// Sign variations of the Sturm sequence at `x` (zeros skipped), and at -infinity.
fn sturm_variations(seq: &[XPoly], x: Option<&XRat>) -> Result<usize, String> {
    let mut signs: Vec<i32> = Vec::new();
    for p in seq {
        let s = match x {
            Some(x) => poly_eval_sign(p, x)?,
            None => {
                // Sign at -infinity: leading coefficient sign times (-1)^degree.
                let lead = p.first().map(|c| c.sign()).unwrap_or(0);
                if (p.len() - 1) % 2 == 1 {
                    -lead
                } else {
                    lead
                }
            }
        };
        if s != 0 {
            signs.push(s);
        }
    }
    let mut variations = 0_usize;
    for (a, b) in signs.iter().zip(signs.iter().skip(1)) {
        if a != b {
            variations = variations.checked_add(1).ok_or("variations")?;
        }
    }
    Ok(variations)
}

/// Whether ball `b` contains the `i`-th smallest root (0-based, distinct-root count) of the
/// charpoly, decided by an exact Sturm count at the ball endpoints: roots in (-inf, lo] must
/// number at most `i` and roots in (-inf, hi] at least `i + 1`.
fn sturm_contains(b: &Ball, i: usize, charpoly: &[Rat]) -> Result<bool, String> {
    if b.rad().is_infinity() {
        return Ok(true);
    }
    let rad = match b.rad().to_exact_num() {
        Ok(r) => r,
        Err(_) => return Ok(false),
    };
    let lo = xrat_of_dyadic(&b.mid().sub_full_prec(&rad))?;
    let hi = xrat_of_dyadic(&b.mid().add_full_prec(&rad))?;
    let mut p0: XPoly = Vec::new();
    for c in charpoly {
        p0.push(xrat_of_rat(c)?);
    }
    let p0 = poly_trim(p0);
    if p0.len() <= 1 {
        return Ok(false);
    }
    let mut seq: Vec<XPoly> = vec![copy_poly(&p0), poly_deriv(&p0)?];
    loop {
        let last = copy_poly(seq.last().ok_or("sturm seq")?);
        if last.len() <= 1 {
            break;
        }
        let prev = copy_poly(seq.get(seq.len() - 2).ok_or("sturm prev")?);
        let rem = poly_rem(&prev, &last)?;
        if rem.is_empty() {
            break;
        }
        seq.push(rem.iter().map(|c| c.neg()).collect());
        if seq.len() > charpoly.len() + 2 {
            return Err("sturm sequence too long".to_string());
        }
    }
    // An endpoint that is itself a root is contained; the count below then uses the other
    // endpoint only through the same variation formula, which is still valid for the
    // (lo, hi] count when p(lo) != 0. Handle endpoint roots directly.
    if poly_eval_sign(&p0, &lo)? == 0 || poly_eval_sign(&p0, &hi)? == 0 {
        // Count roots strictly below hi (or at lo) via a midpoint-free check: fall back to
        // requiring the variation count in (lo, hi] plus the endpoint root to reach i + 1
        // from below. This case does not arise on the gold rows; be conservative.
        return Ok(false);
    }
    let v_inf = sturm_variations(&seq, None)?;
    let v_lo = sturm_variations(&seq, Some(&lo))?;
    let v_hi = sturm_variations(&seq, Some(&hi))?;
    let roots_le_lo = v_inf.checked_sub(v_lo).ok_or("sturm count lo")?;
    let roots_le_hi = v_inf.checked_sub(v_hi).ok_or("sturm count hi")?;
    Ok(roots_le_lo <= i && roots_le_hi > i)
}

// ---- LA5b general baseline rows -----------------------------------------------------------------------
// `la_eig_general.txt` has zero gold rows, so these rows are independent oracles stated here:
// exact eigenvalues by construction (rotation, companion, triangular, Jordan, diagonal), and
// two mpmath rows computed outside this crate (mpmath 1.2.1, mp.dps = 50, mpmath.eig;
// values rounded to 15 decimal digits below, far inside the Gershgorin rectangles).

/// An exact rational from a decimal string like "-2.036147052624316".
fn dec_rat(s: &str) -> Result<Rat, String> {
    let (neg, s) = match s.strip_prefix('-') {
        Some(rest) => (true, rest),
        None => (false, s),
    };
    let (int_part, frac_part) = match s.split_once('.') {
        Some((a, b)) => (a, b),
        None => (s, ""),
    };
    let digits = format!("{int_part}{frac_part}");
    let mut p = big_int(&digits)?;
    if neg {
        p = -p;
    }
    let mut q = num(1);
    for _ in 0..frac_part.len() {
        q = q.mul_full_prec(&num(10));
    }
    Ok(Rat { p, q })
}

/// Whether some returned complex ball contains the exact point `(re, im)`.
fn some_contains(
    balls: &[zenith_float_bound::cball::CBall],
    re: &Rat,
    im: &Rat,
) -> Result<bool, String> {
    for b in balls {
        if holds(b.re(), re)? && holds(b.im(), im)? {
            return Ok(true);
        }
    }
    Ok(false)
}

fn cball_at(
    balls: &[zenith_float_bound::cball::CBall],
    i: usize,
) -> Result<&zenith_float_bound::cball::CBall, String> {
    balls.get(i).ok_or_else(|| format!("no complex ball {i}"))
}

fn want_some_contains(
    what: &str,
    balls: &[zenith_float_bound::cball::CBall],
    re: &str,
    im: &str,
) -> Result<(), String> {
    if some_contains(balls, &dec_rat(re)?, &dec_rat(im)?)? {
        Ok(())
    } else {
        Err(format!("{what}: no ball contains {re} + {im}i: {balls:?}"))
    }
}

/// Known general matrices and the mpmath oracle rows: every exact/oracle eigenvalue lies in
/// some returned ball, with multiplicity (the count of balls is always n).
#[test]
fn la5b_eig_general_known_and_oracle_rows() -> Result<(), String> {
    // Rotation: eigenvalues +-i; scaled rotation: +-2i.
    let a = int_mat(2, 2, &[0, -1, 1, 0])?;
    let got = ok("eig rotation", a.eig(&EigOpts::default(), 53))?;
    if got.len() != 2 {
        return Err("rotation count".to_string());
    }
    want_some_contains("rotation +i", &got, "0", "1")?;
    want_some_contains("rotation -i", &got, "0", "-1")?;
    let a = int_mat(2, 2, &[0, -2, 2, 0])?;
    let got = ok("eig scaled rotation", a.eig(&EigOpts::default(), 53))?;
    want_some_contains("scaled +2i", &got, "0", "2")?;
    want_some_contains("scaled -2i", &got, "0", "-2")?;
    // Companion of (x-1)(x-2)(x-3): eigenvalues 1, 2, 3.
    let a = int_mat(3, 3, &[0, 1, 0, 0, 0, 1, 6, -11, 6])?;
    let got = ok("eig companion", a.eig(&EigOpts::default(), 53))?;
    if got.len() != 3 {
        return Err("companion count".to_string());
    }
    for v in ["1", "2", "3"] {
        want_some_contains("companion", &got, v, "0")?;
    }
    // Triangular: eigenvalues are the diagonal 2, -3, 4.
    let a = int_mat(3, 3, &[2, 5, 7, 0, -3, 1, 0, 0, 4])?;
    let got = ok("eig triangular", a.eig(&EigOpts::default(), 53))?;
    for v in ["2", "-3", "4"] {
        want_some_contains("triangular", &got, v, "0")?;
    }
    // Jordan block: eigenvalue 2 with multiplicity 2, as two identical balls.
    let a = int_mat(2, 2, &[2, 1, 0, 2])?;
    let got = ok("eig jordan", a.eig(&EigOpts::default(), 53))?;
    if got.len() != 2 || !cball_at(&got, 0)?.identical(cball_at(&got, 1)?) {
        return Err(format!("jordan multiplicity/identical: {got:?}"));
    }
    want_some_contains("jordan", &got, "2", "0")?;
    // mpmath oracle row 1: [[2,1,0],[0,3,1],[1,0,2]] eigenvalues
    // 3.465571231876768, 1.767214384061616 +- 0.792551992515448i.
    let a = int_mat(3, 3, &[2, 1, 0, 0, 3, 1, 1, 0, 2])?;
    let got = ok("eig nonsym3", a.eig(&EigOpts::default(), 53))?;
    if got.len() != 3 {
        return Err("nonsym3 count".to_string());
    }
    want_some_contains("nonsym3 real", &got, "3.465571231876768", "0")?;
    want_some_contains("nonsym3 +", &got, "1.767214384061616", "0.792551992515448")?;
    want_some_contains("nonsym3 -", &got, "1.767214384061616", "-0.792551992515448")?;
    // Trace residual: sum of real parts contains tr A = 7, sum of imaginary parts contains 0.
    let mut sum_re = ok("zero", Ball::exact(num(0), 53))?;
    let mut sum_im = ok("zero", Ball::exact(num(0), 53))?;
    for b in got.iter() {
        let re_copy = ok(
            "copy re",
            Ball::from_mid_rad(
                copy_num(b.re().mid()),
                Mag::finite(
                    b.re().rad().mant().ok_or("re rad")?,
                    b.re().rad().exp().ok_or("re rad")?,
                )
                .map_err(|e| format!("{e:?}"))?,
                53,
            ),
        )?;
        sum_re = ok("sum re", sum_re.add(&re_copy, 53))?;
        let im_copy = ok(
            "copy im",
            Ball::from_mid_rad(
                copy_num(b.im().mid()),
                Mag::finite(
                    b.im().rad().mant().ok_or("im rad")?,
                    b.im().rad().exp().ok_or("im rad")?,
                )
                .map_err(|e| format!("{e:?}"))?,
                53,
            ),
        )?;
        sum_im = ok("sum im", sum_im.add(&im_copy, 53))?;
    }
    want_contains_int("general trace", &sum_re, 7)?;
    want_contains_int("general trace im", &sum_im, 0)?;
    // mpmath oracle row 2: [[1,2,3],[0,-1,4],[5,0,2]] eigenvalues
    // 6.072294105248632, -2.036147052624316 +- 2.140624364579020i.
    let a = int_mat(3, 3, &[1, 2, 3, 0, -1, 4, 5, 0, 2])?;
    let got = ok("eig mixed3", a.eig(&EigOpts::default(), 53))?;
    want_some_contains("mixed3 real", &got, "6.072294105248632", "0")?;
    want_some_contains("mixed3 +", &got, "-2.036147052624316", "2.140624364579020")?;
    want_some_contains("mixed3 -", &got, "-2.036147052624316", "-2.140624364579020")?;
    Ok(())
}

/// Disc formula, components, ordering and ball-input radii: separated discs stay separate
/// and tight, merged discs give identical balls, output order is by real midpoint.
#[test]
fn la5b_eig_general_discs_components_and_order() -> Result<(), String> {
    // diag(10, 0): two exact discs, sorted ascending by real midpoint.
    let a = int_mat(2, 2, &[10, 0, 0, 0])?;
    let got = ok("eig diag", a.eig(&EigOpts::default(), 53))?;
    if got.len() != 2
        || cball_at(&got, 0)?.re().mid() != &num(0)
        || cball_at(&got, 1)?.re().mid() != &num(10)
        || !cball_at(&got, 0)?.re().is_exact()
        || !cball_at(&got, 1)?.re().is_exact()
        || !cball_at(&got, 0)?.im().is_exact()
    {
        return Err(format!("diag discs/order: {got:?}"));
    }
    // [[-5,1],[0,10]]: disc 0 is centre -5 (not |centre|) radius 1 (the off-diagonal term),
    // disc 1 is exact 10; the discs are separated, so the balls stay separate.
    let a = int_mat(2, 2, &[-5, 1, 0, 10])?;
    let got = ok("eig separated", a.eig(&EigOpts::default(), 53))?;
    if cball_at(&got, 0)?.re().mid() != &num(-5)
        || cball_at(&got, 0)?
            .re()
            .rad()
            .to_exact_num()
            .map_err(|e| format!("{e:?}"))?
            != num(1)
        || cball_at(&got, 0)?
            .im()
            .rad()
            .to_exact_num()
            .map_err(|e| format!("{e:?}"))?
            != num(1)
        || !cball_at(&got, 1)?.re().is_exact()
        || cball_at(&got, 1)?.re().mid() != &num(10)
    {
        return Err(format!("separated discs: {got:?}"));
    }
    want_some_contains("separated -5", &got, "-5", "0")?;
    want_some_contains("separated 10", &got, "10", "0")?;
    // Ball input: diag(1 +- 1/4, 10) with exact zeros off the diagonal: disc 0 radius is the
    // diagonal radius 1/4 and covers [3/4, 5/4]; disc 1 stays exact.
    let quarter = Mag::finite(0x8000_0000_0000_0000, -1).map_err(|e| format!("{e:?}"))?;
    let balls = vec![
        ok("a00", Ball::from_mid_rad(num(1), quarter, 64))?,
        pt(0)?,
        pt(0)?,
        pt(10)?,
    ];
    let a = ok("from_balls", BallMat::from_balls(2, 2, balls))?;
    let got = ok("eig ball diag", a.eig(&EigOpts::default(), 53))?;
    let lo = pow2(-2)?.mul_full_prec(&num(3));
    let hi = pow2(-2)?.mul_full_prec(&num(5));
    if !covers(cball_at(&got, 0)?.re(), &lo, &hi)? || !cball_at(&got, 1)?.re().is_exact() {
        return Err(format!("ball diag discs: {got:?}"));
    }
    // Off-diagonal radius counts too: [[0, 0 +- 1/2], [0, 10]] disc 0 radius 1/2.
    let half = Mag::finite(0x8000_0000_0000_0000, 0).map_err(|e| format!("{e:?}"))?;
    let balls = vec![
        pt(0)?,
        ok("a01", Ball::from_mid_rad(num(0), half, 64))?,
        pt(0)?,
        pt(10)?,
    ];
    let a = ok("from_balls", BallMat::from_balls(2, 2, balls))?;
    let got = ok("eig offdiag radius", a.eig(&EigOpts::default(), 53))?;
    if cball_at(&got, 0)?
        .re()
        .rad()
        .to_exact_num()
        .map_err(|e| format!("{e:?}"))?
        != pow2(-1)?
    {
        return Err(format!("off-diagonal radius dropped: {got:?}"));
    }
    Ok(())
}

/// General refusals and edges: prec order, rectangular, empty, all-complex, sweep budget
/// ignored, ceiling.
#[test]
fn la5b_eig_general_refusals_and_edges() -> Result<(), String> {
    let a = int_mat(2, 2, &[0, -1, 1, 0])?;
    let rect = int_mat(2, 3, &[1, 2, 3, 4, 5, 6])?;
    want_err(
        "prec>MAX rect",
        rect.eig(&EigOpts::default(), MAX_PRECISION + 1).map(|_| ()),
        "InvalidArgument",
        "",
    )?;
    want_err(
        "prec 0",
        a.eig(&EigOpts::default(), 0).map(|_| ()),
        "InvalidArgument",
        "",
    )?;
    want_err(
        "rect",
        rect.eig(&EigOpts::default(), 53).map(|_| ()),
        "DimensionMismatch",
        "rectangular",
    )?;
    // No symmetry refusal in the general op, and no sweep budget: max_sweeps = 0 still Ok.
    let mut opts = EigOpts::default();
    opts.max_sweeps = 0;
    let got = ok("eig no sweeps", a.eig(&opts, 53))?;
    want_some_contains("no sweeps +i", &got, "0", "1")?;
    // Empty and 1x1.
    let empty = ok("empty", BallMat::from_balls(0, 0, Vec::new()))?;
    if !ok("eig empty", empty.eig(&EigOpts::default(), 53))?.is_empty() {
        return Err("empty eig not empty".to_string());
    }
    let one = int_mat(1, 1, &[-7])?;
    let got = ok("eig 1x1", one.eig(&EigOpts::default(), 53))?;
    want_some_contains("1x1", &got, "-7", "0")?;
    if !cball_at(&got, 0)?.re().is_exact() || !cball_at(&got, 0)?.im().is_exact() {
        return Err(format!("1x1 not exact: {got:?}"));
    }
    // An all-reals entry gives all-complex balls, Ok (16.LA5b.4).
    let balls = vec![
        ok("all reals", Ball::all_reals(64))?,
        pt(0)?,
        pt(0)?,
        pt(1)?,
    ];
    let a = ok("from_balls", BallMat::from_balls(2, 2, balls))?;
    let got = ok("eig all reals", a.eig(&EigOpts::default(), 53))?;
    for b in got.iter() {
        if b.re().is_informative() || b.im().is_informative() {
            return Err(format!("all-reals input informative: {b:?}"));
        }
    }
    // Ceiling: prec = MAX_PRECISION works; the rotation balls still contain +-i.
    let a = int_mat(2, 2, &[0, -1, 1, 0])?;
    let got = ok("eig MAX", a.eig(&EigOpts::default(), MAX_PRECISION))?;
    if cball_at(&got, 0)?.prec() != MAX_PRECISION {
        return Err("MAX prec not carried".to_string());
    }
    want_some_contains("MAX +i", &got, "0", "1")?;
    want_some_contains("MAX -i", &got, "0", "-1")?;
    Ok(())
}
