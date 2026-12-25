//! Exact logarithms: `log(x, base)` returns an exact result `r = a / 2^j` whenever `base^r == x`, in every
//! rounding mode, `None` included (README: `None` skips the final rounding and keeps the storage precision; an
//! exact result has nothing to round), and an exact result is never flagged inexact. `log2`, `log10`, and `ln`
//! are pinned the same way on their exact inputs (powers of two, powers of ten, one).
//!
//! The expected value is the exact `r` rounded once at `p` by `add(0)` (a per-operation flag); `None` keeps `r`.
//!
//! The exactness test's cost is linear in the operands' size (PR #61 review B1): `log(3^(2^k + 1), 3^(2^k))` for
//! k = 14 and 16 runs in a child process under a wall-clock budget and a resident-memory cap
//! (`log_exact_large_odd_base_is_bounded`).

use std::sync::Once;
use std::time::{Duration, Instant};
use zenith_float_num::{Consts, ExactNum, Exponent, RoundingMode, EXPONENT_MAX, EXPONENT_MIN};
use zenith_float_testkit::test_time;

type Res = Result<(), Box<dyn std::error::Error>>;

const MODES: [RoundingMode; 7] = [
    RoundingMode::None,
    RoundingMode::ToEven,
    RoundingMode::ToOdd,
    RoundingMode::Up,
    RoundingMode::Down,
    RoundingMode::ToZero,
    RoundingMode::FromZero,
];

/// Every precision: 1 and 2 (an exact result wider than `p` rounds and is flagged), 53, the word, two words,
/// and the large tiers. 2^20 runs only for the power-of-two cases, whose logarithms are multiples of the cached
/// `ln 2`; the other bases run up to 2^16.
const PRECISIONS: [usize; 7] = [1, 2, 53, 64, 128, 1 << 16, 1 << 20];
const POW2_ONLY_FROM: usize = 1 << 20;

/// Wide enough for every exact input and result below.
const WIDE: usize = 1024;

/// 2^k, exact.
fn pow2(k: Exponent) -> ExactNum {
    ExactNum::from_i64(1, 64).ldexp(k, 64, RoundingMode::ToEven)
}

/// m^k, exact (`m^k` fits `WIDE` bits for every case here).
fn powu(m: i64, k: usize) -> ExactNum {
    powu_w(m, k, WIDE)
}

/// m^k, exact at `w` bits (`m^k` fits `w`).
fn powu_w(m: i64, k: usize, w: usize) -> ExactNum {
    ExactNum::from_i64(m, w).powi(k, w, RoundingMode::ToEven)
}

/// `v + d` for a small integer `d`, exact at `w` bits.
fn plus(v: &ExactNum, d: i64, w: usize) -> ExactNum {
    ExactNum::add_ref(v, &ExactNum::from_i64(d, 64), w, RoundingMode::ToEven)
}

/// n / 2^j, exact.
fn dyadic(n: i64, j: Exponent) -> ExactNum {
    ExactNum::from_i64(n, 128).ldexp(-j, 128, RoundingMode::ToEven)
}

/// One case: `x`, `base`, the exact logarithm, and whether the logarithms are cheap at 2^20 bits.
struct Case {
    name: String,
    x: ExactNum,
    base: ExactNum,
    /// The exact logarithm `n / 2^j` as `(n, j)`, built fresh wherever it is needed.
    r: (i64, Exponent),
    pow2: bool,
}

fn case(name: String, x: ExactNum, base: ExactNum, r: (i64, Exponent), pow2: bool) -> Case {
    Case {
        name,
        x,
        base,
        r,
        pow2,
    }
}

/// Exponents of 2 on both sides of 1: +-1, small, the 32-bit boundaries, and the largest and smallest normal
/// powers of two (2^(EXPONENT_MAX - 1) and 2^(EXPONENT_MIN - 1)).
fn pow2_exponents() -> Vec<Exponent> {
    vec![
        1,
        -1,
        3,
        -3,
        64,
        -64,
        (1 << 31) - 1,
        1 << 31,
        -(1 << 31),
        (1 << 32) - 1,
        1 << 32,
        (1 << 32) + 1,
        -(1 << 32),
        EXPONENT_MAX - 1,
        EXPONENT_MIN - 1,
    ]
}

fn cases() -> Vec<Case> {
    let mut v = Vec::new();
    for k in pow2_exponents() {
        // base 2: r = k; base 1/2: r = -k; base 4: r = k / 2; base 2^64: r = k / 64.
        v.push(case(
            format!("log(2^{k}, 2)"),
            pow2(k),
            pow2(1),
            (k, 0),
            true,
        ));
        v.push(case(
            format!("log(2^{k}, 1/2)"),
            pow2(k),
            pow2(-1),
            (-k, 0),
            true,
        ));
        v.push(case(
            format!("log(2^{k}, 4)"),
            pow2(k),
            pow2(2),
            (k, 1),
            true,
        ));
        v.push(case(
            format!("log(2^{k}, 2^64)"),
            pow2(k),
            pow2(64),
            (k, 6),
            true,
        ));
    }
    // x = 1: r = 0 for any base.
    for b in [2, 3, 10] {
        v.push(case(
            format!("log(1, {b})"),
            pow2(0),
            ExactNum::from_i64(b, 64),
            (0, 0),
            b == 2,
        ));
    }
    // base 2^(2^40): r = 2^-40 and 3 * 2^-40 (a denominator far above 64).
    v.push(case(
        "log(2, 2^(2^40))".into(),
        pow2(1),
        pow2(1 << 40),
        (1, 40),
        true,
    ));
    v.push(case(
        "log(8, 2^(2^40))".into(),
        pow2(3),
        pow2(1 << 40),
        (3, 40),
        true,
    ));
    // The largest denominators of a power-of-two base: `2^j` divides the base's exponent, which is at most 2^61
    // in magnitude with that factor on the positive side (j = 61, base 2^(2^61)) and -2^62 at the least normal
    // power of two (j = 62, base 2^(EXPONENT_MIN - 1)); both signs of `r`, and negative fractional `r` at j = 40.
    for (xk, bk, r) in [
        (1, 1 << 61, (1, 61)),
        (1, -(1 << 61), (-1, 61)),
        (3, 1 << 61, (3, 61)),
        (-3, 1 << 61, (-3, 61)),
        (-1, -(1 << 61), (1, 61)),
        (1, EXPONENT_MIN - 1, (-1, 62)),
        (3, EXPONENT_MIN - 1, (-3, 62)),
        (-1, EXPONENT_MIN - 1, (1, 62)),
        (3, -(1 << 40), (-3, 40)),
        (-3, 1 << 40, (-3, 40)),
        (-3, -(1 << 40), (3, 40)),
    ] {
        v.push(case(
            format!("log(2^{xk}, 2^{bk})"),
            pow2(xk),
            pow2(bk),
            r,
            true,
        ));
    }
    // base 3 and 10, positive k; x = base gives 1.
    for k in [1usize, 2, 5, 40] {
        v.push(case(
            format!("log(3^{k}, 3)"),
            powu(3, k),
            ExactNum::from_i64(3, 64),
            (k as i64, 0),
            false,
        ));
    }
    for k in [1usize, 2, 3, 19, 22, 100] {
        v.push(case(
            format!("log(10^{k}, 10)"),
            powu(10, k),
            ExactNum::from_i64(10, 64),
            (k as i64, 0),
            false,
        ));
    }
    // fractional exact results with odd parts: 9^(1/2) = 3, 9^(5/2) = 3^5, 100^(1/2) = 10,
    // 6.25^(1/2) = 2.5, 6.25^(3/2) = 15.625, (3^64)^(1/64) = 3, (3^128)^(1/128) = 3, (3^120)^(1/4) = 3^30.
    v.push(case(
        "log(3, 9)".into(),
        powu(3, 1),
        powu(3, 2),
        (1, 1),
        false,
    ));
    v.push(case(
        "log(3^5, 9)".into(),
        powu(3, 5),
        powu(3, 2),
        (5, 1),
        false,
    ));
    v.push(case(
        "log(10, 100)".into(),
        powu(10, 1),
        powu(10, 2),
        (1, 1),
        false,
    ));
    v.push(case(
        "log(2.5, 6.25)".into(),
        dyadic(5, 1),
        dyadic(25, 2),
        (1, 1),
        false,
    ));
    v.push(case(
        "log(15.625, 6.25)".into(),
        dyadic(125, 3),
        dyadic(25, 2),
        (3, 1),
        false,
    ));
    v.push(case(
        "log(3, 3^64)".into(),
        powu(3, 1),
        powu(3, 64),
        (1, 6),
        false,
    ));
    v.push(case(
        "log(3, 3^128)".into(),
        powu(3, 1),
        powu(3, 128),
        (1, 7),
        false,
    ));
    v.push(case(
        "log(3^30, 3^120)".into(),
        powu(3, 30),
        powu(3, 120),
        (1, 2),
        false,
    ));
    // Odd x 2^k bases: 36 = 9 * 2^2 to the power 1/2 (6 = 3 * 2), 84^2 = 21^2 * 2^4 to the power 3/2, and
    // 81/256 = 3^4 * 2^-8 to the power 1/4 (each square root of the odd part is exact).
    v.push(case(
        "log(6, 36)".into(),
        powu(6, 1),
        powu(6, 2),
        (1, 1),
        false,
    ));
    v.push(case(
        "log(84^3, 84^2)".into(),
        powu(84, 3),
        powu(84, 2),
        (3, 1),
        false,
    ));
    v.push(case(
        "log(3/4, 81/256)".into(),
        dyadic(3, 2),
        dyadic(81, 8),
        (1, 2),
        false,
    ));
    // The last loop pass for an odd base: `3^(2^k)` has `floor(2^k log2 3) + 1` bits, whose floor(log2) is `k`,
    // so `j = k` is the largest denominator exponent the test accepts. Here k = 10 with a = 2^10 + 1 (the PR #61
    // review B1 shape at a cheap size) and a = 1, and k = 7 from the smallest base with that bound.
    v.push(case(
        "log(3^1025, 3^1024)".into(),
        powu_w(3, 1025, 2048),
        powu_w(3, 1024, 2048),
        (1025, 10),
        false,
    ));
    v.push(case(
        "log(3, 3^1024)".into(),
        powu(3, 1),
        powu_w(3, 1024, 2048),
        (1, 10),
        false,
    ));
    v
}

/// The exact `r` rounded once at `p` in `rm`, and whether that rounding changed it.
fn expected((n, j): (i64, Exponent), p: usize, rm: RoundingMode) -> (ExactNum, bool) {
    let exact = dyadic(n, j);
    if rm == RoundingMode::None {
        return (exact, false);
    }
    let want = ExactNum::from_i64(n, 128).ldexp(-j, p, rm);
    let rounded = want.compare(&exact) != Some(0);
    (want, rounded)
}

fn check(got: &ExactNum, r: (i64, Exponent), p: usize, rm: RoundingMode, info: &str) {
    let (want, rounded) = expected(r, p, rm);
    assert_eq!(
        got.compare(&want),
        Some(0),
        "{info}: got {got:?}, want {want:?}"
    );
    assert_eq!(
        got.inexact(),
        rounded,
        "{info}: inexact flag (exact r = {r:?})"
    );
}

/// One quarter of the cases (index mod 4; the p = 2^20 rows spread across parts).
/// Sequential in one test this was the straggler of this binary in debug (194 s measured
/// 2026-12-24, threads=4; unfinished in the logs4 90 min debug step); split,
/// RUST_TEST_THREADS=4 runs the parts in parallel. Every case, precision and mode runs.
fn log_exact_results_are_exact_and_unflagged_in_every_mode(part: usize) -> Res {
    let mut cc = Consts::new()?;
    let all = cases();
    let want = (all.len() + 3 - part) / 4;
    let mut n_cases = 0usize;
    for c in all
        .into_iter()
        .enumerate()
        .filter(|(i, _)| i % 4 == part)
        .map(|(_, c)| c)
    {
        n_cases += 1;
        for p in PRECISIONS {
            if p >= POW2_ONLY_FROM && !c.pow2 {
                continue;
            }
            for rm in MODES {
                let got = c.x.log(&c.base, p, rm, &mut cc);
                check(&got, c.r, p, rm, &format!("{} p={p} {rm:?}", c.name));
            }
        }
    }
    assert_eq!(n_cases, want, "part {part} ran {n_cases} cases");
    Ok(())
}

#[test]
fn log_exact_results_are_exact_and_unflagged_in_every_mode_0() -> Res {
    log_exact_results_are_exact_and_unflagged_in_every_mode(0)
}

#[test]
fn log_exact_results_are_exact_and_unflagged_in_every_mode_1() -> Res {
    log_exact_results_are_exact_and_unflagged_in_every_mode(1)
}

#[test]
fn log_exact_results_are_exact_and_unflagged_in_every_mode_2() -> Res {
    log_exact_results_are_exact_and_unflagged_in_every_mode(2)
}

#[test]
fn log_exact_results_are_exact_and_unflagged_in_every_mode_3() -> Res {
    log_exact_results_are_exact_and_unflagged_in_every_mode(3)
}

/// Not exact: 8^(1/3) = 2 but 1/3 is not dyadic; log_3 2, log_10 2, log_2 3, and 6^r = 2 have no dyadic r. Each
/// is flagged inexact in every mode and is not the nearest dyadic with a small denominator.
#[test]
fn log_inexact_results_are_flagged() -> Res {
    let mut cc = Consts::new()?;
    let inexact = [
        ("log(2, 8)", pow2(1), pow2(3)),
        ("log(2, 3)", pow2(1), ExactNum::from_i64(3, 64)),
        ("log(2, 10)", pow2(1), ExactNum::from_i64(10, 64)),
        ("log(3, 2)", ExactNum::from_i64(3, 64), pow2(1)),
        ("log(2, 6)", pow2(1), ExactNum::from_i64(6, 64)),
        ("log(3, 2^(2^40))", ExactNum::from_i64(3, 64), pow2(1 << 40)),
        // Near-exact odd parts with matched binary exponents: the nearest candidate is the dyadic r of the exact
        // neighbour, and only the exactness test's arithmetic rejects it. 3^41 +- 2 to base 9 (candidate 41/2,
        // the power c^a differs); 3^40 to base 3^80 + 2 (candidate 1/2, the base is not a square); the j = j_max
        // pass at k = 10 (candidate 1025/2^10, the power differs) and its base + 2 (no square root).
        ("log(3^41 + 2, 9)", plus(&powu(3, 41), 2, WIDE), powu(3, 2)),
        ("log(3^41 - 2, 9)", plus(&powu(3, 41), -2, WIDE), powu(3, 2)),
        (
            "log(3^40, 3^80 + 2)",
            powu(3, 40),
            plus(&powu(3, 80), 2, WIDE),
        ),
        (
            "log(3^1025 + 2, 3^1024)",
            plus(&powu_w(3, 1025, 2048), 2, 2048),
            powu_w(3, 1024, 2048),
        ),
        (
            "log(3^1025, 3^1024 + 2)",
            powu_w(3, 1025, 2048),
            plus(&powu_w(3, 1024, 2048), 2, 2048),
        ),
        // The loop exit for an odd base: base 3^64 allows j <= 6, and x = sqrt(3) (512 bits) has the candidate
        // 2^-7 at every p here, one doubling past the bound.
        (
            "log(sqrt(3), 3^64)",
            ExactNum::from_i64(3, 512).sqrt(512, RoundingMode::ToEven),
            powu(3, 64),
        ),
    ];
    for (name, x, base) in inexact {
        for p in [1usize, 2, 53, 64, 128] {
            for rm in MODES {
                let got = x.log(&base, p, rm, &mut cc);
                assert!(got.inexact(), "{name} p={p} {rm:?}: {got:?} flagged exact");
            }
        }
    }
    Ok(())
}

/// log2(2^k) = k, log10(10^k) = k, ln(1) = 0: exact and unflagged in every mode.
#[test]
fn log2_log10_ln_exact_results_are_unflagged() -> Res {
    let mut cc = Consts::new()?;
    for p in PRECISIONS {
        for rm in MODES {
            for k in pow2_exponents() {
                let got = pow2(k).log2(p, rm, &mut cc);
                check(&got, (k, 0), p, rm, &format!("log2(2^{k}) p={p} {rm:?}"));
            }
            if p < POW2_ONLY_FROM {
                for k in [0usize, 1, 2, 19, 22] {
                    let got = powu(10, k).log10(p, rm, &mut cc);
                    check(
                        &got,
                        (k as i64, 0),
                        p,
                        rm,
                        &format!("log10(10^{k}) p={p} {rm:?}"),
                    );
                }
            }
            let got = pow2(0).ln(p, rm, &mut cc);
            check(&got, (0, 0), p, rm, &format!("ln(1) p={p} {rm:?}"));
        }
    }
    Ok(())
}

/// The accumulated flag carries the operands' history, the per-operation flag does not: an exact result from
/// flagged operands is exact for the operation and inexact accumulated.
#[test]
fn log_exact_result_flags_with_flagged_operands() -> Res {
    let mut cc = Consts::new()?;
    for p in [1usize, 53, 64, 128] {
        for rm in MODES {
            for (x_flag, b_flag) in [(false, false), (true, false), (false, true), (true, true)] {
                let mut x = pow2(3);
                let mut b = pow2(1);
                x.set_inexact(x_flag);
                b.set_inexact(b_flag);
                let got = x.log(&b, p, rm, &mut cc);
                let info = format!("log(8, 2) p={p} {rm:?} flags x={x_flag} base={b_flag}");
                let (_, rounded) = expected((3, 0), p, rm);
                check(&got, (3, 0), p, rm, &info);
                assert_eq!(
                    got.inexact_accumulated(),
                    rounded || x_flag || b_flag,
                    "{info}: accumulated flag"
                );
            }
        }
    }
    Ok(())
}

/// Subnormal operands (leading zero bits in the mantissa): 2^(EXPONENT_MIN - 10) to base 2, and
/// 9 * 2^(EXPONENT_MIN - 7) = (3 * 2^((EXPONENT_MIN - 7) / 2))^2 to that normal base. Subnormal bases: the
/// power of two 2^(EXPONENT_MIN - 11) (x = its square root, r = 1/2; x = the reciprocal square root, r = -1/2;
/// x = the base, r = 1) and the odd x 2^k value 9 * 2^(EXPONENT_MIN - 7) (x = 3 * 2^((EXPONENT_MIN - 7) / 2),
/// r = 1/2).
#[test]
fn log_exact_subnormal_operands() -> Res {
    let mut cc = Consts::new()?;
    // (odd, exponent) pairs: a value is `odd * 2^exponent`, built fresh at each use
    let mk =
        |(odd, e): (i64, Exponent)| ExactNum::from_i64(odd, 64).ldexp(e, 64, RoundingMode::ToEven);
    let k = EXPONENT_MIN - 10;
    let m = (EXPONENT_MIN - 7) / 2;
    let kb = EXPONENT_MIN - 11;
    let (x1, x2, b2, b3) = ((1, k), (9, 2 * m), (3, m), (1, kb));
    assert!(
        mk(x1).is_subnormal()
            && mk(x2).is_subnormal()
            && !mk(b2).is_subnormal()
            && mk(b3).is_subnormal()
            && !mk((1, kb / 2)).is_subnormal(),
        "{x1:?} {x2:?} {b2:?} {b3:?}"
    );
    let sub_cases = [
        (format!("log(2^{k}, 2)"), x1, (1, 1), (k, 0)),
        (format!("log(9 * 2^{}, 3 * 2^{m})", 2 * m), x2, b2, (2, 0)),
        (
            format!("log(2^{}, 2^{kb})", kb / 2),
            (1, kb / 2),
            b3,
            (1, 1),
        ),
        (
            format!("log(2^{}, 2^{kb})", -(kb / 2)),
            (1, -(kb / 2)),
            b3,
            (-1, 1),
        ),
        (format!("log(2^{kb}, 2^{kb})"), b3, b3, (1, 0)),
        (format!("log(3 * 2^{m}, 9 * 2^{})", 2 * m), b2, x2, (1, 1)),
        (format!("log(2^{k}, 2^{k})"), x1, x1, (1, 0)),
    ];
    for p in [1usize, 53, 64, 128] {
        for rm in MODES {
            for (name, x, b, r) in &sub_cases {
                let got = mk(*x).log(&mk(*b), p, rm, &mut cc);
                check(&got, *r, p, rm, &format!("{name} p={p} {rm:?}"));
            }
        }
    }
    Ok(())
}

// ---- PR #61 review B1: cost of the exactness test on large odd bases ----------------------------------------------

/// Wall-clock budget of the child running the B1 cases (it is killed past it), in every build and scaled by
/// `ZF_TIME_FACTOR` (a hang watchdog, `test_time::under_budget`). Measured with this fix: 1.55 s release, 19.7 s
/// debug; the quadratic test it replaces took 28 s per call at k = 14 and failed at k = 16.
const B1_BUDGET: Duration = Duration::from_secs(120);

/// Resident memory cap of the child, in KiB: the fixed test stays far below it; the quadratic check it replaces
/// took 1.4 GB at k = 14 and failed with MemoryAllocation at 7.5 GB at k = 16. The child aborts past it, so the
/// run fails before it can exhaust the machine. Safe Rust only: no allocator hook.
const B1_RSS_CAP_KIB: u64 = 512 << 10;

const B1_CHILD_ENV: &str = "ZF_LOG_EXACT_B1_CHILD";

static B1_WATCHDOG: Once = Once::new();

/// `name` (`VmRSS`, `VmHWM`) of this process in KiB (Linux `/proc`); `None` where unavailable.
fn status_kib(name: &str) -> Option<u64> {
    let status = std::fs::read_to_string("/proc/self/status").ok()?;
    status
        .lines()
        .find_map(|l| l.strip_prefix(name))
        .and_then(|v| v.trim_start_matches(':').split_whitespace().next())
        .and_then(|n| n.parse().ok())
}

/// Starts (once) a thread that aborts this process when its resident memory passes [`B1_RSS_CAP_KIB`].
fn b1_memory_watchdog() {
    B1_WATCHDOG.call_once(|| {
        std::thread::spawn(|| loop {
            if let Some(kib) = status_kib("VmRSS") {
                if kib > B1_RSS_CAP_KIB {
                    eprintln!("log_exact B1: resident memory {kib} KiB past the {B1_RSS_CAP_KIB} KiB cap: abort");
                    std::process::abort();
                }
            }
            std::thread::sleep(Duration::from_millis(5));
        });
    });
}

/// The B1 cases in the child: x = 3^(2^k + 1), base = 3^(2^k), r = (2^k + 1) / 2^k (exact; j = k, the last
/// loop pass) in every mode at p = 64 and 128, and x + 2 (near-exact, inexact) at p = 64.
fn b1_child_body() -> Res {
    b1_memory_watchdog();
    let mut cc = Consts::new()?;
    for k in [14usize, 16] {
        let w = 2 << k;
        let x = powu_w(3, (1 << k) + 1, w);
        let base = powu_w(3, 1 << k, w);
        let near = plus(&x, 2, w);
        let r = ((1i64 << k) + 1, Exponent::try_from(k)?);
        for p in [64usize, 128] {
            for rm in MODES {
                let t = Instant::now();
                let got = x.log(&base, p, rm, &mut cc);
                eprintln!("B1 k={k} p={p} {rm:?}: {:?}", t.elapsed());
                check(
                    &got,
                    r,
                    p,
                    rm,
                    &format!("log(3^(2^{k} + 1), 3^(2^{k})) p={p} {rm:?}"),
                );
            }
        }
        for rm in MODES {
            let got = near.log(&base, 64, rm, &mut cc);
            assert!(
                !got.is_nan() && got.inexact(),
                "log(3^(2^{k} + 1) + 2, 3^(2^{k})) p=64 {rm:?}: {got:?}"
            );
        }
    }
    let hwm = status_kib("VmHWM");
    eprintln!("B1 child peak resident memory: {hwm:?} KiB (cap {B1_RSS_CAP_KIB})");
    assert!(
        hwm.is_none_or(|kib| kib <= B1_RSS_CAP_KIB),
        "B1 peak resident memory {hwm:?} KiB over {B1_RSS_CAP_KIB}"
    );
    Ok(())
}

/// PR #61 review B1: the exactness test of `log(3^(2^k + 1), 3^(2^k))` (k = 14, 16) is linear in the operand size
/// (j exact square roots of the base's odd part, then one power at the result's width). The old test built both
/// odd parts' powers at `ox_bits * 2^j` bits: 29-50 s and 1.4 GB per call at k = 14, NaN(MemoryAllocation) at
/// k = 16. The cases run in a child process: killed past [`B1_BUDGET`], aborted past [`B1_RSS_CAP_KIB`].
#[test]
fn log_exact_large_odd_base_is_bounded() -> Res {
    if std::env::var_os(B1_CHILD_ENV).is_some() {
        return b1_child_body();
    }
    let exe = std::env::current_exe()?;
    let mut child = std::process::Command::new(exe)
        .arg("--exact")
        .arg("log_exact_large_odd_base_is_bounded")
        .arg("--nocapture")
        .env(B1_CHILD_ENV, "1")
        .env("RUST_TEST_THREADS", "1")
        .spawn()?;
    let start = Instant::now();
    loop {
        match child.try_wait()? {
            Some(status) => {
                eprintln!("B1 child {status} after {:?}", start.elapsed());
                assert!(status.success(), "B1 child exited {status}");
                return Ok(());
            }
            None if !test_time::under_budget(start.elapsed(), B1_BUDGET) => {
                let _ = child.kill();
                let _ = child.wait();
                return Err(format!("B1 child past its budget {B1_BUDGET:?}: killed").into());
            }
            None => std::thread::sleep(Duration::from_millis(20)),
        }
    }
}
