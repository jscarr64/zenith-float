//! struve_h and bessel_y at z = 1000 stored wide (Rusty round 6): z = from_u64(1000, w) for w up to 4096 with
//! nu = 1 (64 or 4096 bits) or nu = 1/4 (4096 bits) gave NaN(InvalidArgument) / NaN(PrecisionRetryExhausted) at
//! bdc3a3b3. Results must equal the all-64-bit form bit for bit (Rusty at cea35f2b: H_1(1000) mantissa
//! 11286383540266743506 e 0; Y_1(1000) mantissa 14630086924417419848 e -5, negative), and the kernels must size
//! their working width from the significant bits, not the storage width (z at 4096 bits took about 4.8 s).
use std::sync::mpsc;
use std::time::{Duration, Instant};
use zenith_float_num::{Consts, ExactNum, RoundingMode as R};
use zenith_float_testkit::test_time;

fn nu_of(case: usize, width: usize) -> ExactNum {
    match case {
        0 => ExactNum::from_u64(1, 64),
        1 => ExactNum::from_u64(1, width),
        _ => ExactNum::from_u64(1, width).div(&ExactNum::from_u64(4, width), width, R::ToEven),
    }
}

/// (z width, nu case, both equal to the 64-bit form, detail, time for the pair); one worker, 120 s overall.
fn run() -> Vec<(usize, usize, bool, String, Duration)> {
    let (tx, rx) = mpsc::channel();
    std::thread::spawn(move || {
        let Ok(mut cc) = Consts::new() else { return };
        for case in 0..3 {
            for w in [64usize, 128, 1024, 2048, 4096] {
                let nu64 = if case == 2 { nu_of(2, 64) } else { nu_of(0, 64) };
                let z64 = ExactNum::from_u64(1000, 64);
                let h64 = z64.struve_h(&nu64, 64, R::ToEven, &mut cc);
                let y64 = z64.bessel_y(&nu64, 64, R::ToEven, &mut cc);
                let z = ExactNum::from_u64(1000, w);
                let nu = nu_of(case, 4096);
                let t0 = Instant::now();
                let h = z.struve_h(&nu, 64, R::ToEven, &mut cc);
                let y = z.bessel_y(&nu, 64, R::ToEven, &mut cc);
                let dt = t0.elapsed();
                let ok = !h.is_nan()
                    && !y.is_nan()
                    && h.compare(&h64) == Some(0)
                    && y.compare(&y64) == Some(0)
                    && h.is_negative() == h64.is_negative()
                    && y.is_negative() == y64.is_negative();
                let detail = format!("struve {h:?} want {h64:?}; bessel_y {y:?} want {y64:?}");
                if tx.send((w, case, ok, detail, dt)).is_err() {
                    return;
                }
            }
        }
    });
    let deadline = Instant::now() + test_time::wait_row_budget(Duration::from_secs(120));
    let mut out = Vec::new();
    while out.len() < 15 {
        match test_time::wait_until(&rx, deadline) {
            Ok(r) => out.push(r),
            Err(_) => break,
        }
    }
    out
}

#[test]
fn struve_h_and_bessel_y_with_z_stored_wide_match_the_64_bit_form_quickly() {
    let rows = run();
    let mut bad = Vec::new();
    if rows.len() < 15 {
        bad.push(format!("only {} of 15 rows within 120 s", rows.len()));
    }
    for (w, case, ok, detail, dt) in &rows {
        eprintln!("z width {w} nu case {case}: {dt:?}");
        if !ok {
            bad.push(format!("w={w} case={case}: {detail}"));
        }
        if !test_time::limit_holds(*dt <= Duration::from_secs(1)) {
            bad.push(format!(
                "w={w} case={case}: {dt:?} for the pair (bound 1 s)"
            ));
        }
    }
    assert!(bad.is_empty(), "{bad:#?}");
}
