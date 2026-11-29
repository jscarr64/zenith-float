//! `exp` of tiny arguments around the bit-burst threshold (Jeff 2026-11-28 8:18 PM CT). From a working width of
//! `ARB_EXP_BB_MIN_PREC` = 10000 bits `exp` sums the series with `exp_arf_bb`, whose result for `x = 2^-p` is the
//! one-term sum `1 + 2^-p`; unflagged, `try_set_precision` took it for an exact tie and ToEven rounded `exp(2^-p)`
//! (which lies just above that tie) down to 1. Each precision is checked with arguments `±2^-q` for `q` at and next
//! to the storage precision `sp` (2^-sp is the tie, 2^-(sp+1) the tie of the negative side, 2^-(sp+3) the first one
//! `exp` handles without the series), `2^-p` itself, and `2^-sp ± 2^-(sp+64)` on both sides of the tie; every mode,
//! against MPFR (through `rug`). A tie argument resolves only once the working width reaches about `2p` bits, at the
//! end of `exp`'s retry budget (`max(64 MAX_PREC_RETRY, 2p)`); the arguments below the tie resolve on the first
//! pass. Every call runs under a timeout so a runaway loop fails instead of hanging.

use crate::mpfr::common::{
    assert_exact_eq, conv_to_mpfr, fast_tier_skips_100032_bits, mpfr_reference_with,
};
use crate::mpfr::exact_bit_functions::MODES;
use crate::mpfr::retry_budget::{round_of, ternary};
use rug::ops::AssignRound;
use std::ops::Neg;
use std::sync::mpsc;
use std::time::{Duration, Instant};
use zenith_float_num::{Consts, ExactNum, Exponent, RoundingMode, WORD_BIT_SIZE};

type Res = Result<(), Box<dyn std::error::Error>>;
type Answer = (Vec<ExactNum>, Consts, ExactNum);

/// Bits of every argument (each one is exact at this width).
const X_BITS: usize = 128;

fn storage(p: usize) -> usize {
    p.div_ceil(WORD_BIT_SIZE) * WORD_BIT_SIZE
}

/// `exp(x, p, rm)` for every mode in [`MODES`] on a worker thread (which hands `x` and `cc` back); an error if the
/// thread does not answer within `limit` seconds.
fn exp_all_modes(
    x: ExactNum,
    p: usize,
    cc: Consts,
    info: &str,
    limit: u64,
) -> Result<Answer, Box<dyn std::error::Error>> {
    let (tx, rx) = mpsc::channel();
    std::thread::spawn(move || {
        let mut cc = cc;
        let out: Vec<ExactNum> = MODES.iter().map(|&rm| x.exp(p, rm, &mut cc)).collect();
        let _ = tx.send((out, cc, x));
    });
    rx.recv_timeout(Duration::from_secs(limit))
        .map_err(|_| format!("exp({info}) at p={p} did not return within {limit} s").into())
}

/// Checks every mode of `exp(x, p)` against MPFR bit for bit at the word precision `storage(p)`.
fn check_point(
    x: ExactNum,
    p: usize,
    info: &str,
    cc: Consts,
    limit: u64,
) -> Result<Consts, Box<dyn std::error::Error>> {
    let t = Instant::now();
    let (got, mut cc, x) = exp_all_modes(x, p, cc, info, limit)?;
    let ms = t.elapsed().as_millis();
    let fx = conv_to_mpfr(X_BITS, &x, &mut cc)?;
    let sp = u32::try_from(storage(p))?;
    for (rm, got) in MODES.iter().zip(&got) {
        let (want, _) = mpfr_reference_with(sp, *rm, |r, rnd| {
            ternary(r.assign_round(fx.exp_ref(), round_of(rnd)))
        })?;
        assert!(
            !got.is_nan(),
            "exp({info}) p={p} {rm:?}: zenith NaN {got:?}"
        );
        assert_exact_eq(
            got,
            &want,
            sp as usize,
            &format!("exp({info}) p={p} {rm:?}"),
            &mut cc,
        )?;
    }
    eprintln!("exp_bb_tie: exp({info}) p={p}: 7 modes in {ms} ms");
    Ok(cc)
}

fn pow2(k: Exponent) -> ExactNum {
    ExactNum::from_u8(1, X_BITS).ldexp(k, X_BITS, RoundingMode::ToEven)
}

/// The arguments for precision `p` (positive; each is also checked negated).
fn points(p: usize) -> Vec<(String, ExactNum)> {
    let ev = RoundingMode::ToEven;
    let sp = storage(p) as Exponent;
    let mut qs = vec![p as Exponent, sp - 1, sp, sp + 1, sp + 2, sp + 3];
    qs.sort_unstable();
    qs.dedup();
    let mut v: Vec<(String, ExactNum)> =
        qs.iter().map(|&q| (format!("2^-{q}"), pow2(-q))).collect();
    let near = |s: bool| {
        let (a, b) = (pow2(-sp), pow2(-sp - 64));
        if s {
            a.add(&b, X_BITS, ev)
        } else {
            a.sub(&b, X_BITS, ev)
        }
    };
    v.push((format!("2^-{sp} + 2^-{}", sp + 64), near(true)));
    v.push((format!("2^-{sp} - 2^-{}", sp + 64), near(false)));
    v
}

/// Every point of [`points`], both signs, every mode, at each precision; returns the number of points checked.
fn run(ps: &[usize], limit: u64) -> Result<usize, Box<dyn std::error::Error>> {
    let mut cc = Consts::new()?;
    let mut n = 0;
    for &p in ps {
        for neg in [false, true] {
            for (label, x) in points(p) {
                let x = if neg { x.neg() } else { x };
                let info = format!("{}{label}", if neg { "-" } else { "" });
                cc = check_point(x, p, &info, cc, limit)?;
                n += 1;
            }
        }
    }
    Ok(n)
}

/// Around the threshold: 9920 (first pass on the series path, retries on the bit-burst path), 9984 (the first
/// pass already at 10050 bits), 9999, 10000 and 10001 (storage 10048), 10048, 10112, and 2^14.
#[test]
fn exp_tiny_arguments_around_the_bit_burst_threshold() -> Res {
    let ps = [9920, 9984, 9999, 10_000, 10_001, 10_048, 10_112, 16_384];
    let n = run(&ps, 60)?;
    assert!(n >= ps.len() * 2 * 7, "only {n} points");
    Ok(())
}

/// 2^16 and 100032 bits (full tier).
#[test]
fn exp_tiny_arguments_at_high_precision() -> Res {
    if fast_tier_skips_100032_bits("exp_tiny_arguments_at_high_precision") {
        return Ok(());
    }
    let n = run(&[65_536, 100_032], 300)?;
    assert_eq!(n, 2 * 2 * 7);
    Ok(())
}
