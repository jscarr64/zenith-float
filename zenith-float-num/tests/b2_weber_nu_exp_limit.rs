//! Weber E and Anger J at z = min_positive(64) with a non-integer order nu = +-(2^E + 1/2): the tiny-z path
//! (anger_weber_tiny_nonint) rounds pi nu, which takes about 2 exp(nu) + p bits. It accepts exp(nu) <= 2^22
//! (E = 2^22 - 1) and refuses exp(nu) > 2^22 (E = 2^22) with NaN(InvalidArgument), as its doc says; before this
//! test the refusal was not there, and nu = 2^(2^22) + 1/2 at p = 64 ran for more than 900 s at widths past
//! 2^23 bits. nu is the integer 2^(E+1) + 1 built at 2^22 + 64 bits, then halved. Refused rows: both signs, both
//! functions, p = 64 and 2^24, each under 60 s. Accepted rows: E = 1 and 64 (fast), and E = 2^22 - 1
//! (exp(nu) = 2^22 exactly: about 2^23-bit widths, no result after 58 min at p = 64,
//! ignored by default and env-gated: set ZF_WEBER_NU_HEAVY=1 under popslot to run it, unset or empty it
//! skips with a visible SKIP line so the gate's --ignored stage does not run it ungated; a 10 s row
//! checks it is not refused). The value is
//! E_nu(0) = 2 sin^2(pi nu/2)/(pi nu) = 1/(pi nu) (odd in nu) and J_nu(0) = sin(pi nu)/(pi nu) = 1/(pi |nu|)
//! (even), plus a term of order z. Expected 64-bit ToEven values: mpmath 1.3.0 1/(pi (2^E + 1/2)) at two
//! precisions (E = 1: 0x826135f1d8367755 2^-66; E = 64: 0x517cc1b727220a95 2^-128; E = 2^22 - 1:
//! 0x517cc1b727220a95 2^-4194367).
use std::sync::mpsc;
use std::time::Duration;
use zenith_float_num::{Consts, ExactNum, RoundingMode as R};
use zenith_float_testkit::test_time;

fn nu_at(e: i64, neg: bool) -> ExactNum {
    let wd = (1usize << 22) + 64;
    let v = ExactNum::from_u8(1, wd)
        .ldexp(e + 1, wd, R::ToEven)
        .add(&ExactNum::from_u8(1, wd), wd, R::ToEven)
        .ldexp(-1, wd, R::ToEven);
    if neg {
        -v
    } else {
        v
    }
}

/// One row in a thread; `probe` rows pass by not answering within `secs` (not refused up front),
/// so they wait through `test_time::wait_probe` (the window itself in both builds), while rows
/// whose value is checked wait through `test_time::wait_row` (10x watchdog in debug).
fn run(e: i64, neg: bool, weber: bool, p: usize, secs: u64, probe: bool) -> Option<ExactNum> {
    let (tx, rx) = mpsc::channel();
    std::thread::spawn(move || {
        let Ok(mut cc) = Consts::new() else { return };
        let nu = nu_at(e, neg);
        let z = ExactNum::min_positive(64);
        let v = if weber {
            z.weber_e(&nu, p, R::ToEven, &mut cc)
        } else {
            z.anger_j(&nu, p, R::ToEven, &mut cc)
        };
        let _ = tx.send(v);
    });
    if probe {
        test_time::wait_probe(&rx, Duration::from_secs(secs))
    } else {
        test_time::wait_row(&rx, Duration::from_secs(secs)).ok()
    }
}

#[test]
fn tiny_z_refuses_non_integer_order_past_2_pow_22() {
    let mut bad = Vec::new();
    for p in [64usize, 1 << 24] {
        for neg in [false, true] {
            for weber in [true, false] {
                let tag = format!("p={p} neg={neg} weber={weber}");
                match run(1 << 22, neg, weber, p, 60, false) {
                    Some(v) if v.is_nan() && format!("{v:?}").contains("InvalidArgument") => {}
                    Some(v) => bad.push(format!(
                        "{tag}: got {}",
                        format!("{v:?}").chars().take(80).collect::<String>()
                    )),
                    None => bad.push(format!("{tag}: over 60 s")),
                }
            }
        }
    }
    assert!(bad.is_empty(), "{} wrong: {bad:?}", bad.len());
}

fn accepted(rows: &[(i64, u64, i64)], secs: u64) {
    let mut bad = Vec::new();
    for &(e, m, x) in rows {
        let mag = || ExactNum::from_u64(m, 64).ldexp(x, 64, R::ToEven);
        for neg in [false, true] {
            for weber in [true, false] {
                let tag = format!("E={e} neg={neg} weber={weber}");
                let want = if neg && weber { -mag() } else { mag() };
                match run(e, neg, weber, 64, secs, false) {
                    Some(v) if v.compare(&want) == Some(0) => {}
                    Some(v) => bad.push(format!(
                        "{tag}: got {}",
                        format!("{v:?}").chars().take(80).collect::<String>()
                    )),
                    None => bad.push(format!("{tag}: over {secs} s")),
                }
            }
        }
    }
    assert!(bad.is_empty(), "{} wrong: {bad:?}", bad.len());
}

#[test]
fn tiny_z_accepts_non_integer_order_below_the_limit() {
    accepted(
        &[(1, 0x8261_35f1_d836_7755, -66), (64, 0x517c_c1b7_2722_0a95, -128)],
        60,
    );
}

#[test]
#[ignore = "heavy: no result after 58 min at p = 64, pi nu at about 2^23 bits; set ZF_WEBER_NU_HEAVY=1, run under popslot"]
fn tiny_z_accepts_non_integer_order_at_2_pow_22() -> Result<(), String> {
    match std::env::var("ZF_WEBER_NU_HEAVY") {
        Ok(v) if !v.is_empty() => {}
        Ok(_) | Err(std::env::VarError::NotPresent) => {
            println!(
                "SKIP tiny_z_accepts_non_integer_order_at_2_pow_22: ZF_WEBER_NU_HEAVY unset, nothing run"
            );
            return Ok(());
        }
        Err(std::env::VarError::NotUnicode(v)) => {
            return Err(format!("ZF_WEBER_NU_HEAVY is not unicode: {v:?}"))
        }
    }
    accepted(
        &[((1 << 22) - 1, 0x517c_c1b7_2722_0a95, -4_194_367)],
        10_800,
    );
    Ok(())
}

/// exp(nu) = 2^22 exactly is accepted: the call must not come back NaN at once. The full value takes minutes
/// (the ignored test above), so this row only checks that nothing within 10 s is a NaN refusal; a refusal at
/// the boundary (the limit test written as >= instead of >) returns NaN in milliseconds.
#[test]
fn tiny_z_does_not_refuse_at_2_pow_22_up_front() {
    let mut bad = Vec::new();
    for (neg, weber) in [(false, true), (true, false)] {
        if let Some(v) = run((1 << 22) - 1, neg, weber, 64, 10, true) {
            if v.is_nan() {
                bad.push(format!("neg={neg} weber={weber}: refused"));
            }
        }
    }
    assert!(bad.is_empty(), "{} wrong: {bad:?}", bad.len());
}
