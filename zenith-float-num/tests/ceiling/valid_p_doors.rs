//! The precision-ceiling doors of the `dsp` and `dist` entry points must let an in-range precision through to the body and
//! return its value. `ceiling_cases.rs` only checks that a precision above the ceiling is refused; no other test calls these
//! functions, so a door that refused every precision, or a function that returned `None`, went unnoticed. Each test calls
//! the entry point at `p = 64` and compares with a known value.

use std::time::Duration;
use zenith_float_num::{
    blackman_window, dct, dct_with_max_points, dst, dst_with_max_points, fft_real,
    fft_real_with_max_points, hamming_window, hann_window, idct, idct_with_max_points, idst,
    idst_with_max_points, ifft_real, ifft_real_with_max_points, integrate_adaptive_gk_infinite,
    kaiser_window, rectangular_window, CachedFBig, Consts, ExactNum, ExactNumArray, GkOptions,
    QuadratureError, RoundingMode, INF_POS, MAX_PRECISION,
};
use zenith_float_testkit::test_time;

const P: usize = 64;
const RM: RoundingMode = RoundingMode::ToEven;

fn num(v: i8) -> ExactNum {
    let a = ExactNum::from_u8(v.unsigned_abs(), P);
    if v < 0 {
        ExactNum::from_u8(0, P) - &a
    } else {
        a
    }
}

/// `|got - num/den| < 2^-shift`.
fn near(got: &ExactNum, n: i8, d: u8, shift: u32) -> bool {
    let want = num(n) / ExactNum::from_u8(d, P);
    let mut tol = ExactNum::from_u8(1, P);
    for _ in 0..shift {
        tol = tol / ExactNum::from_u8(2, P);
    }
    ExactNum::sub_ref(got, &want, P, RM).abs_ref() < tol
}

fn row(v: &[i8]) -> Result<ExactNumArray, String> {
    let xs: Vec<ExactNum> = v.iter().map(|&x| num(x)).collect();
    ExactNumArray::from_shape(P, 1, v.len(), &xs).ok_or_else(|| "a 1 x n array".to_string())
}

fn consts() -> Result<Consts, String> {
    Consts::new().map_err(|e| format!("Consts: {e:?}"))
}

/// The first `want.len()` elements of `got` (row-major) are within `2^-shift` of the `n/d` values.
fn check_prefix(
    got: &Option<ExactNumArray>,
    want: &[(i8, u8)],
    shift: u32,
    what: &str,
) -> Result<(), String> {
    let a = got
        .as_ref()
        .ok_or_else(|| format!("{what}: None for p = {P}"))?;
    for (i, &(n, d)) in want.iter().enumerate() {
        let g = a.get(i).ok_or_else(|| format!("{what}: no element {i}"))?;
        if !near(g, n, d, shift) {
            return Err(format!("{what}[{i}] = {g:?}, want {n}/{d}"));
        }
    }
    Ok(())
}

fn some(got: Option<ExactNumArray>, what: &str) -> Result<ExactNumArray, String> {
    got.ok_or_else(|| format!("{what}: None for p = {P}"))
}

fn check(ok: bool, what: &str, got: &ExactNum) -> Result<(), String> {
    if ok {
        Ok(())
    } else {
        Err(format!("{what} = {got:?}"))
    }
}

const X: [i8; 4] = [1, 2, 3, 4];
const X_WANT: [(i8, u8); 4] = [(1, 1), (2, 1), (3, 1), (4, 1)];

#[test]
fn dct_and_idct_at_an_in_range_precision() -> Result<(), String> {
    let mut cc = consts()?;
    let d = dct(&row(&X)?, P, RM, &mut cc);
    // The zeroth coefficient is the sum of the signal, and the transform is invertible.
    check_prefix(&d, &[(10, 1)], 40, "dct")?;
    let dm = dct_with_max_points(&row(&X)?, 4, P, RM, &mut cc);
    check_prefix(&dm, &[(10, 1)], 40, "dct_with_max_points")?;
    let back = idct(&some(d, "dct")?, P, RM, &mut cc);
    check_prefix(&back, &X_WANT, 40, "idct")?;
    let dm = some(
        dct_with_max_points(&row(&X)?, 4, P, RM, &mut cc),
        "dct_with_max_points",
    )?;
    let back = idct_with_max_points(&dm, 4, P, RM, &mut cc);
    check_prefix(&back, &X_WANT, 40, "idct_with_max_points")?;
    Ok(())
}

#[test]
fn dst_and_idst_at_an_in_range_precision() -> Result<(), String> {
    let mut cc = consts()?;
    let s = dst(&row(&X)?, P, RM, &mut cc);
    // The last coefficient of this signal is -2.
    let a = s.as_ref().ok_or_else(|| format!("dst: None for p = {P}"))?;
    let last = a.get(3).ok_or_else(|| "dst: no element 3".to_string())?;
    check(near(last, -2, 1, 40), "dst[3]", last)?;
    let back = idst(&some(s, "dst")?, P, RM, &mut cc);
    check_prefix(&back, &X_WANT, 40, "idst")?;
    let sm = some(
        dst_with_max_points(&row(&X)?, 4, P, RM, &mut cc),
        "dst_with_max_points",
    )?;
    let back = idst_with_max_points(&sm, 4, P, RM, &mut cc);
    check_prefix(&back, &X_WANT, 40, "idst_with_max_points")?;
    Ok(())
}

#[test]
fn fft_real_and_ifft_real_at_an_in_range_precision() -> Result<(), String> {
    let mut cc = consts()?;
    // The DFT of 1, 2, 3, 4: real part 10, -2, -2, -2 and imaginary part 0, 2, 0, -2 (rows of a 2 x 4 array).
    let want = [(10, 1), (-2, 1), (-2, 1), (-2, 1), (0, 1), (2, 1), (0, 1), (-2, 1)];
    let f = fft_real(&row(&X)?, P, RM, &mut cc);
    check_prefix(&f, &want, 40, "fft_real")?;
    let fm = fft_real_with_max_points(&row(&X)?, 4, P, RM, &mut cc);
    check_prefix(&fm, &want, 40, "fft_real_with_max_points")?;
    let back = ifft_real(&some(f, "fft_real")?, P, RM, &mut cc);
    check_prefix(&back, &X_WANT, 40, "ifft_real")?;
    let back = ifft_real_with_max_points(&some(fm, "fft_real_with_max_points")?, 4, P, RM, &mut cc);
    check_prefix(&back, &X_WANT, 40, "ifft_real_with_max_points")?;
    Ok(())
}

#[test]
fn window_functions_at_an_in_range_precision() -> Result<(), String> {
    let mut cc = consts()?;
    // Symmetric Hann of 4 points: 0, 3/4, 3/4, 0.
    let w = hann_window(4, P, RM, &mut cc);
    check_prefix(&w, &[(0, 1), (3, 4), (3, 4), (0, 1)], 30, "hann_window")?;
    // Hamming of 3 points: 0.08, 1, 0.08.
    let w = hamming_window(3, P, RM, &mut cc);
    check_prefix(&w, &[(2, 25), (1, 1), (2, 25)], 30, "hamming_window")?;
    // Blackman of 3 points: 0, 1, 0.
    let w = blackman_window(3, P, RM, &mut cc);
    check_prefix(&w, &[(0, 1), (1, 1), (0, 1)], 30, "blackman_window")?;
    let w = rectangular_window(4, P, RM);
    check_prefix(
        &w,
        &[(1, 1), (1, 1), (1, 1), (1, 1)],
        60,
        "rectangular_window",
    )?;
    // Kaiser of 3 points with beta = 2: 0.4387, 1, 0.4387.
    let w = kaiser_window(3, &num(2), P, RM, &mut cc);
    check_prefix(&w, &[(7, 16), (1, 1), (7, 16)], 7, "kaiser_window")?;
    Ok(())
}

#[test]
fn distribution_pmfs_at_an_in_range_precision() -> Result<(), String> {
    let mut cc = consts()?;
    // Poisson(lambda = 1) at k = 2 is e^-1 / 2 = 0.18394.
    let r = num(2).poisson_pmf(&num(1), P, RM, &mut cc);
    check(near(&r, 47, 255, 8), "poisson_pmf", &r)?;
    // Binomial(n = 2, prob = 1/2) at k = 1 is 1/2.
    let half = num(1) / num(2);
    let r = num(1).binomial_pmf(&num(2), &half, P, RM, &mut cc);
    check(near(&r, 1, 2, 40), "binomial_pmf", &r)?;
    Ok(())
}

/// `CachedFBig::round` returns the cached value rounded to `p`; before this test a `round` that returned the default
/// value (zero) passed every test.
#[test]
fn cached_fbig_round_at_an_in_range_precision() -> Result<(), String> {
    let wide = 2 * P;
    let third = ExactNum::from_u8(1, wide).div(&ExactNum::from_u8(3, wide), wide, RM);
    let cached = CachedFBig::new(third);
    let got = cached.round(P, RM);
    let want = ExactNum::from_u8(1, P).div(&ExactNum::from_u8(3, P), P, RM);
    check(
        got.precision() == Some(P) && got.compare(&want) == Some(0),
        "CachedFBig::round(64) of 1/3",
        &got,
    )?;
    let past = cached.round(MAX_PRECISION + 1, RM);
    check(past.is_nan(), "CachedFBig::round(MAX_PRECISION + 1)", &past)
}

/// `integrate_adaptive_gk_infinite` lets an in-range precision through to the body and refuses one above the ceiling
/// without computing. Only the `_estimate` variant had a caller, so a door that refused every precision passed.
#[test]
fn gk_infinite_door_at_in_range_and_above_the_ceiling() -> Result<(), String> {
    let mut cc = consts()?;
    let tol = ExactNum::from_u8(1, P) / ExactNum::from_word(1_000_000, P);
    let zero = ExactNum::from_u8(0, P);
    let got = integrate_adaptive_gk_infinite(
        |x, p, rm, cc| ExactNum::from_u8(0, p).sub(x, p, rm).exp(p, rm, cc),
        &zero,
        &INF_POS,
        GkOptions {
            tol_rel: &tol,
            max_subintervals: 8,
        },
        P,
        RM,
        &mut cc,
    )
    .map_err(|e| format!("integral of exp(-x) over [0, inf) at p = {P}: {e:?}"))?;
    check(
        near(&got.estimate_kronrod, 1, 1, 16),
        "integral of exp(-x) over [0, inf)",
        &got.estimate_kronrod,
    )?;
    // Above the ceiling the call must refuse at once. Without the door it computes at more than 2^24 bits and does not
    // return, so the call runs in a worker and the test waits with a deadline.
    let (tx, rx) = std::sync::mpsc::channel();
    std::thread::spawn(move || {
        let r = Consts::new()
            .map_err(|e| format!("Consts: {e:?}"))
            .map(|mut c| {
                let tol = ExactNum::from_u8(1, P) / ExactNum::from_word(1_000_000, P);
                integrate_adaptive_gk_infinite(
                    |x, p, rm, cc| ExactNum::from_u8(0, p).sub(x, p, rm).exp(p, rm, cc),
                    &ExactNum::from_u8(0, P),
                    &INF_POS,
                    GkOptions {
                        tol_rel: &tol,
                        max_subintervals: 8,
                    },
                    MAX_PRECISION + 1,
                    RM,
                    &mut c,
                )
                .err()
            });
        tx.send(r).ok();
    });
    let limit = test_time::budget(Duration::from_secs(2))?;
    let r = test_time::wait_row(&rx, limit).map_err(|w| {
        format!("above the ceiling: no answer before the deadline ({w:?}); the door did not refuse")
    })??;
    if r != Some(QuadratureError::InvalidArgument) {
        return Err(format!(
            "above the ceiling: want Err(InvalidArgument), got {r:?}"
        ));
    }
    Ok(())
}
