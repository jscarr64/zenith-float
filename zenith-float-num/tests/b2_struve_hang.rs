//! Rusty round 2 (fd0d758f): struve_h hang in struve_series. When the closed-form term underflows to 0 (or halfz
//! rounds to +0), the loop rebuilt the next term from the closed form every k, got 0 again, and never stopped. Each input must
//! return within a wall-time bound (20 s each, run in parallel threads); values are printed for the mpmath check
//! (ww/struve-hang-gold.py).

use std::sync::mpsc;
use std::time::{Duration, Instant};
use zenith_float_num::{Consts, ExactNum, RoundingMode};
use zenith_float_testkit::test_time;

fn run(label: &'static str, z: ExactNum, nu: ExactNum) -> mpsc::Receiver<String> {
    let (tx, rx) = mpsc::channel();
    std::thread::spawn(move || {
        let Ok(mut cc) = Consts::new() else { return };
        let got = z.struve_h(&nu, 64, RoundingMode::ToEven, &mut cc);
        let _ = tx.send(format!("{label}: {got:?}"));
    });
    rx
}

#[test]
fn struve_h_tiny_halfz_returns() {
    let p = 64;
    let big = |e: i64| ExactNum::from_u8(1, p).ldexp(e, p, RoundingMode::ToEven);
    let jobs = [
        run(
            "H(nu=2; minpos)",
            ExactNum::min_positive(p),
            ExactNum::from_u8(2, p),
        ),
        run("H(nu=2^58; minpos)", ExactNum::min_positive(p), big(58)),
        run("H(nu=2^58; 1)", ExactNum::from_u8(1, p), big(58)),
        run(
            "H(nu=2^(2^62-70); 1)",
            ExactNum::from_u8(1, p),
            big((1i64 << 62) - 70),
        ),
    ];
    eprintln!("VALUE minpos(64) = {:?}", ExactNum::min_positive(p));
    let deadline = Instant::now() + test_time::wait_row_budget(Duration::from_secs(20));
    let mut hung = Vec::new();
    for (i, rx) in jobs.iter().enumerate() {
        match test_time::wait_until(&rx, deadline) {
            Ok(s) => eprintln!("VALUE {s}"),
            Err(_) => hung.push(i),
        }
    }
    assert!(
        hung.is_empty(),
        "struve_h did not return within 20 s for inputs {hung:?}"
    );
}
