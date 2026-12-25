//! nu_exact_wp sized the struve working width from nu's storage width (mantissa_max_bit_len), so a short value
//! stored wide paid for every stored bit: struve_h(1000; nu = 1 stored at 100000 bits) ran past 60 s and
//! nu = 3/2 stored at 30000 bits took 438 ms (Rusty round 5, item C). The width now follows nu's significant bits.
//! Want: the same value as nu stored at 64 bits, within 10 s per call. H_1(1000) gold: mpmath 1.3.0 struveh at
//! 600 bits (ww/h1000-gold.py).
use std::sync::mpsc;
use std::time::{Duration, Instant};
use zenith_float_num::{Consts, ExactNum, RoundingMode as R};
use zenith_float_testkit::test_time;

fn timed(nu_num: u64, nu_den: u64, width: usize, rm: R) -> Option<(ExactNum, ExactNum, Duration)> {
    let (tx, rx) = mpsc::channel();
    std::thread::spawn(move || {
        let Ok(mut cc) = Consts::new() else { return };
        let z = ExactNum::from_u64(1000, 64);
        let narrow =
            ExactNum::from_u64(nu_num, 64).div(&ExactNum::from_u64(nu_den, 64), 64, R::ToEven);
        let wide = ExactNum::from_u64(nu_num, width).div(
            &ExactNum::from_u64(nu_den, width),
            width,
            R::ToEven,
        );
        let want = z.struve_h(&narrow, 64, rm, &mut cc);
        let t0 = Instant::now();
        let got = z.struve_h(&wide, 64, rm, &mut cc);
        let _ = tx.send((got, want, t0.elapsed()));
    });
    test_time::wait_row(&rx, Duration::from_secs(10)).ok()
}

#[test]
fn struve_h_with_a_short_nu_stored_wide_is_fast_and_unchanged() {
    let mut bad = Vec::new();
    for (n, d, width) in [
        (1u64, 1u64, 100_000usize),
        (3, 2, 30_000),
        (1, 4, 30_000),
        (0, 1, 100_000),
        (5, 2, 4096),
    ] {
        for rm in [R::ToEven, R::Up, R::Down] {
            match timed(n, d, width, rm) {
                Some((got, want, dt)) => {
                    eprintln!("nu={n}/{d} width={width} {rm:?}: {dt:?}");
                    if got.is_nan() || got.compare(&want) != Some(0) {
                        bad.push(format!(
                            "nu={n}/{d} width={width} {rm:?}: got {got:?} want {want:?}"
                        ));
                    }
                }
                None => bad.push(format!("nu={n}/{d} width={width} {rm:?}: over 10 s")),
            }
        }
    }
    assert!(bad.is_empty(), "{bad:?}");
}

#[test]
fn struve_h_1_at_1000_with_nu_stored_at_100000_bits_matches_mpmath() {
    let want = ExactNum::from_u64(11286383540266743506, 64).ldexp(-64, 64, R::ToEven);
    let res = timed(1, 1, 100_000, R::ToEven);
    assert!(res.is_some(), "over 10 s");
    if let Some((got, _, _)) = res {
        assert_eq!(got.compare(&want), Some(0), "{got:?}");
    }
}

/// MC2 / MC3 (storage width instead of significant bits) stopped failing the 10 s cap once bessel_y got fast
/// (13103308): measured at 61f3a1e7, release, Pop: nu = 1 at 100000 bits 1.6-2.7 ms (storage width: 1.96-2.01 s),
/// nu = 3/2 at 30000 bits 0.10-0.11 ms (storage width: 251-510 ms), log ww/mc3-time.log. Limits sit about 90x above
/// the head times and 8x below the storage-width times.
#[test]
fn struve_h_with_a_short_nu_stored_wide_costs_its_significant_bits_only() {
    let mut bad = Vec::new();
    for (n, d, width, limit_ms) in [(1u64, 1u64, 100_000usize, 250u128), (3, 2, 30_000, 30)] {
        for rm in [R::ToEven, R::Up, R::Down] {
            match timed(n, d, width, rm) {
                Some((got, want, dt)) => {
                    if got.is_nan() || got.compare(&want) != Some(0) || dt.as_millis() > limit_ms {
                        bad.push(format!("nu={n}/{d} width={width} {rm:?}: {dt:?} (limit {limit_ms} ms) got {got:?}"));
                    }
                }
                None => bad.push(format!("nu={n}/{d} width={width} {rm:?}: over 10 s")),
            }
        }
    }
    assert!(bad.is_empty(), "{bad:?}");
}
