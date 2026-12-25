//! The library-wide precision ceiling (Jeff's ruling 2026-12-07 23:56 CT): `MAX_PRECISION` is `2^24` bits, a deliberate
//! guardrail. Every public entry point that takes a precision refuses one above it with `InvalidArgument` before any
//! allocation, and does it quickly. Before the ceiling a request such as `kelvin_ber_nu(1, 1, p = 2^32 - 1)` ran on for
//! 3.5 GB without an answer.
//!
//! `ceiling_cases.rs` has one row per public entry point (generated; the audit is in the PR notes). Each row runs
//! in a child copy of this test binary (`ceiling_child`) so that a row that does not refuse can be killed, not
//! waited for.

use core::fmt::Debug;
use std::process::{Command, Stdio};
use std::time::{Duration, Instant};
use zenith_float_num::{Error, ExactNum, RoundingMode, MAX_PRECISION, WORD_BIT_SIZE};
use zenith_float_testkit::test_time;

#[path = "ceiling_cases.rs"]
mod ceiling_cases;

const CEILING: usize = 1 << 24;
const CHILD_ENV: &str = "ZFCEIL_CASE";
const CHILD_P_ENV: &str = "ZFCEIL_P";
const WORKERS: usize = 8;

/// The Debug text of a result: all of it, so that a refusal in any part of a struct is seen.
pub fn show<T: Debug>(t: &T) -> String {
    format!("{t:?}").replace(['\n', '\t'], " ")
}

fn classify(s: &str) -> String {
    if s.starts_with("None") {
        "None".to_string()
    } else if s.contains("InvalidArgument") {
        "InvalidArgument".to_string()
    } else {
        format!("OTHER:{}", s.chars().take(60).collect::<String>())
    }
}

/// Child half: runs one row and prints `ZFCEIL<TAB>class<TAB>microseconds`. A no-op in a normal run.
#[test]
fn ceiling_child() -> Result<(), String> {
    let (Ok(name), Ok(p)) = (std::env::var(CHILD_ENV), std::env::var(CHILD_P_ENV)) else {
        return Ok(());
    };
    let p: usize = p.parse().map_err(|e| format!("{p}: {e}"))?;
    let t = Instant::now();
    let out = ceiling_cases::run(&name, p)?;
    let micros = t.elapsed().as_micros();
    println!("ZFCEIL\t{}\t{micros}", classify(&out));
    Ok(())
}

struct Job {
    name: &'static str,
    p: usize,
}

/// `Ok((class, micros))` from a child, or `Err` when it printed nothing before the deadline.
fn run_child(job: &Job) -> Result<(String, u128), String> {
    let exe = std::env::current_exe().map_err(|e| e.to_string())?;
    // A child that does not refuse would allocate without bound, so it runs under a 4 GiB address-space limit.
    let mut child = Command::new("sh")
        .args(["-c", "ulimit -v 4194304 && exec \"$0\" \"$@\""])
        .arg(exe)
        .args([
            "--exact",
            "precision_ceiling::ceiling_child",
            "--nocapture",
            "--test-threads",
            "1",
        ])
        .env(CHILD_ENV, job.name)
        .env(CHILD_P_ENV, job.p.to_string())
        .stdout(Stdio::piped())
        .stderr(Stdio::null())
        .spawn()
        .map_err(|e| e.to_string())?;
    let deadline = Instant::now() + test_time::wait_row_budget(Duration::from_secs(5));
    loop {
        match child.try_wait().map_err(|e| e.to_string())? {
            Some(_) => break,
            None if Instant::now() >= deadline => {
                child.kill().map_err(|e| e.to_string())?;
                child.wait().map_err(|e| e.to_string())?;
                return Err("no result: not refused before the deadline (killed)".to_string());
            }
            None => std::thread::sleep(Duration::from_millis(2)),
        }
    }
    let out = child.wait_with_output().map_err(|e| e.to_string())?;
    let text = String::from_utf8_lossy(&out.stdout);
    for line in text.lines() {
        // libtest prints `test name ... ` before the child's own text, on the same line.
        let Some(at) = line.find("ZFCEIL\t") else {
            continue;
        };
        let mut f = line[at..].split('\t');
        if let (Some("ZFCEIL"), Some(class), Some(us)) = (f.next(), f.next(), f.next()) {
            return Ok((
                class.to_string(),
                us.parse().map_err(|e| format!("{us}: {e}"))?,
            ));
        }
    }
    Err(format!(
        "child printed no result (status {:?})",
        out.status.code()
    ))
}

fn run_all(jobs: &[Job]) -> Vec<String> {
    let next = std::sync::atomic::AtomicUsize::new(0);
    let fails = std::sync::Mutex::new(Vec::new());
    std::thread::scope(|s| {
        for _ in 0..WORKERS {
            s.spawn(|| loop {
                let i = next.fetch_add(1, std::sync::atomic::Ordering::SeqCst);
                let Some(job) = jobs.get(i) else { break };
                let verdict = match run_child(job) {
                    Ok((class, micros)) => {
                        let quick = test_time::within(
                            Duration::from_micros(u64::try_from(micros).unwrap_or(u64::MAX)),
                            Duration::from_secs(1),
                        );
                        if class != "InvalidArgument" && class != "None" {
                            Some(format!("{} p={}: {class}", job.name, job.p))
                        } else if !quick {
                            Some(format!(
                                "{} p={}: refused in {micros} us, over 1 s",
                                job.name, job.p
                            ))
                        } else {
                            None
                        }
                    }
                    Err(e) => Some(format!("{} p={}: {e}", job.name, job.p)),
                };
                if let Some(v) = verdict {
                    if let Ok(mut g) = fails.lock() {
                        g.push(v);
                    }
                }
            });
        }
    });
    let mut v = fails.into_inner().unwrap_or_default();
    v.sort();
    v
}

/// Every entry point refuses a precision above the ceiling, at 2^24 + 1, 2^32 - 1, 2^32 and the
/// top of `usize`, and refuses it
/// quickly. A row that takes the auto-precision sentinel `usize::MAX` (`parse`, `convert_from_radix`) is not asked it.
#[test]
fn every_entry_point_refuses_a_precision_above_the_ceiling() -> Result<(), String> {
    let mut jobs = Vec::new();
    for (name, sentinel) in ceiling_cases::ROWS {
        for p in [CEILING + 1, (1usize << 32) - 1, 1usize << 32, usize::MAX - 1, usize::MAX] {
            if p == usize::MAX && *sentinel {
                continue;
            }
            jobs.push(Job { name, p });
        }
    }
    let fails = run_all(&jobs);
    if fails.is_empty() {
        Ok(())
    } else {
        Err(format!(
            "{} of {} calls were not refused quickly with InvalidArgument:\n{}",
            fails.len(),
            jobs.len(),
            fails.join("\n")
        ))
    }
}

/// The run that used 3.5 GB in 20 s: Kelvin with nu = 1, x = 1 at p = 2^32 - 1 (and 2^32) is refused at once.
#[test]
fn kelvin_nu_1_x_1_at_two_pow_32_is_refused_at_once() -> Result<(), String> {
    let mut jobs = Vec::new();
    for name in [
        "Kelvin::ber_nu(nu=1,x=1)",
        "Kelvin::bei_nu(nu=1,x=1)",
        "Kelvin::ker_nu(nu=1,x=1)",
        "Kelvin::kei_nu(nu=1,x=1)",
    ] {
        for p in [(1usize << 32) - 1, 1usize << 32] {
            jobs.push(Job { name, p });
        }
    }
    let fails = run_all(&jobs);
    if fails.is_empty() {
        Ok(())
    } else {
        Err(fails.join("\n"))
    }
}

/// `MAX_PRECISION` is the ceiling, not `2^60 - 1`, and every precision up to it is accepted.
#[test]
fn the_ceiling_is_two_pow_24_and_it_is_accepted() -> Result<(), String> {
    if MAX_PRECISION != CEILING {
        return Err(format!("MAX_PRECISION {MAX_PRECISION}, want {CEILING}"));
    }
    for p in [1, 64, CEILING - WORD_BIT_SIZE, CEILING - 1, CEILING] {
        let x = ExactNum::from_word(3, p);
        if x.is_nan() || x.precision() != Some(p.div_ceil(WORD_BIT_SIZE) * WORD_BIT_SIZE) {
            return Err(format!(
                "from_word at p={p}: {:?} {:?}",
                x.err(),
                x.precision()
            ));
        }
    }
    let over = ExactNum::from_word(3, CEILING + 1);
    if over.err() != Some(Error::InvalidArgument) {
        return Err(format!("p = ceiling + 1: {:?}", over.err()));
    }
    Ok(())
}

/// Working widths above the ceiling stay legal inside the library: an add at the ceiling that
/// lands on the subnormal grid
/// widens by a word, and its result is exact.
#[test]
fn a_kernel_at_the_ceiling_still_widens_past_it() -> Result<(), String> {
    let tiny = ExactNum::min_positive(CEILING);
    let two = ExactNum::add(
        tiny,
        &ExactNum::min_positive(CEILING),
        CEILING,
        RoundingMode::ToEven,
    );
    let want = ExactNum::min_positive(CEILING).ldexp(1, CEILING, RoundingMode::ToEven);
    if two.is_nan() || want.is_nan() || two.compare(&want) != Some(0) {
        return Err(format!(
            "min_positive + min_positive: {:?} vs {:?}",
            two.err(),
            want.err()
        ));
    }
    Ok(())
}
