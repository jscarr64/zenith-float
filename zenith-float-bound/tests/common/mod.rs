//! Shared test support for zenith-float-bound (checklist item S1): deterministic generator and fixed seeds. Integer-only, no dependencies.
//!
//! RULE: tests/common is included ONLY by the single harness target (tests/harness/main.rs), as
//! `#[path = "../common/mod.rs"] mod common;`. No other test target may include it. The crate denies `unused` and `#[allow]` is banned,
//! so every `pub` item added to common MUST be used by the harness target (its self-tests count), or the build fails with a
//! `never used` error. Add the item and its use in the same commit.
pub mod ballrows;
pub mod digest;
pub mod edges;
pub mod generators;
pub mod goldens;
pub mod la_rows;
pub mod modular;
pub mod points;
pub mod replay;
pub mod rng;
pub mod seeds;
pub mod shrink;
pub mod tightness;

use core::fmt::Debug;
use std::path::{Path, PathBuf};

/// `$CARGO_TARGET_TMPDIR/<stem>.<pid>.<ext>`. Every test process built into one target dir shares CARGO_TARGET_TMPDIR, so a
/// fixed name let one run's truncating write hit another run between its write and read; the pid keeps the file per process.
pub fn pid_tmp_path(stem: &str, ext: &str) -> PathBuf {
    Path::new(env!("CARGO_TARGET_TMPDIR")).join(format!("{}.{}.{}", stem, std::process::id(), ext))
}

/// Removes its file when dropped, so an early `?` return cannot leave the file behind.
pub struct RemoveOnDrop(pub PathBuf);

impl Drop for RemoveOnDrop {
    fn drop(&mut self) {
        let _ = std::fs::remove_file(&self.0);
    }
}

/// A failing check returns `Err` (never a panic): `label` names the check, `got` and `want` are printed with `{:?}`.
pub fn expect_eq<T: PartialEq + Debug>(label: &str, got: &T, want: &T) -> Result<(), String> {
    if got == want {
        Ok(())
    } else {
        Err(format!("{}: expected {:?}, got {:?}", label, want, got))
    }
}
