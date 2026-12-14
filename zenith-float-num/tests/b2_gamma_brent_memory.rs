//! Gamma(5/4) and ln Gamma(5/4) at p = 65536 stay O(p) in memory. The Stirling path built a Bernoulli cache of
//! O(p^2) bits: 185 MB peak and 7.9 s for Gamma, 184 MB and 7.4 s for ln Gamma at 7c78a105 (release, Pop). The
//! incomplete-gamma series measured 0.5 MB / 1.0 s and 9.3 MB / 1.4 s. Limits: 48 MB of peak-RSS growth
//! (VmHWM, Linux only; elsewhere the memory check is skipped) and 3 s per call. One test in this binary so no
//! other test moves the process peak.
use std::time::Instant;
use zenith_float_num::{Consts, ExactNum, RoundingMode as R};

fn vm_hwm_kb() -> Option<u64> {
    let s = std::fs::read_to_string("/proc/self/status").ok()?;
    let l = s.lines().find(|l| l.starts_with("VmHWM"))?;
    l.split_whitespace().nth(1)?.parse().ok()
}

#[test]
fn gamma_and_ln_gamma_at_65536_bits_stay_small_and_fast() {
    let mut cc = Consts::new().unwrap_or_else(|_| std::process::abort());
    let x = ExactNum::from_u64(5, 64).ldexp(-2, 64, R::ToEven);
    let p = 65536;
    let h0 = vm_hwm_kb();
    let t0 = Instant::now();
    let g = x.gamma(p, R::ToEven, &mut cc);
    let dg = t0.elapsed();
    let h1 = vm_hwm_kb();
    let t1 = Instant::now();
    let l = x.ln_gamma(p, R::ToEven, &mut cc);
    let dl = t1.elapsed();
    let h2 = vm_hwm_kb();
    assert!(!g.is_nan() && !l.is_nan(), "NaN result");
    assert!(dg.as_secs_f64() <= 3.0, "gamma took {dg:?}");
    assert!(dl.as_secs_f64() <= 3.0, "ln_gamma took {dl:?}");
    if let (Some(a), Some(b), Some(c)) = (h0, h1, h2) {
        assert!(b - a <= 48 * 1024, "gamma peak grew {} KB", b - a);
        assert!(c - a <= 48 * 1024, "ln_gamma peak grew {} KB", c - a);
    }
}
