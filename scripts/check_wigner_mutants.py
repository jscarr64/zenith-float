#!/usr/bin/env python3
"""Mutation check for the Clebsch-Gordan / Wigner 3j/6j kernels: apply each
mutant, require the wigner suites to fail.

Manifest ids and kill rows live in zenith-float-num/tests/wigner_mutant_kills.rs
(D328+ continues the shared D numbering). Each mutant is one exact text
replacement in zenith-float-num/src/wigner.rs or zenith-float-bound/src/wigner.rs;
the file is restored after every mutant (and on failure). Refuses to run with
a dirty target file. A mutant whose replacement does not apply exactly once,
or whose suites pass, is a failure.

  CARGO_TARGET_DIR=... python3 -B scripts/check_wigner_mutants.py [--only D328]
"""

import os
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
NUM = ROOT / "zenith-float-num" / "src" / "wigner.rs"
BOUND = ROOT / "zenith-float-bound" / "src" / "wigner.rs"
NUM_SUITE = [
    "cargo", "test", "-j", "8", "-p", "zenith-float-num",
    "--test", "wigner_mutant_kills", "--test", "wigner_public",
    "--test", "specials_oracle", "wigner",
]
BOUND_SUITE = [
    "cargo", "test", "-j", "8", "-p", "zenith-float-bound",
    "--test", "wigner",
]

# (id, file, old, new)
MUTANTS = [
    ("D328", NUM,
     "(i128::from(two_j) - i128::from(two_m)) % 2 == 0",
     "(i128::from(two_j) - i128::from(two_m)) % 2 != 0"),
    ("D329", NUM,
     "two_m.unsigned_abs() <= two_j.unsigned_abs()",
     "two_m.unsigned_abs() < two_j.unsigned_abs()"),
    ("D330", NUM,
     "a + b >= c && a + c >= b && b + c >= a",
     "a + b > c && a + c > b && b + c > a"),
    ("D331", NUM,
     "(a + b + c) % 2 == 0",
     "(a + b + c) % 2 != 0"),
    ("D332", NUM,
     "i128::from(two_m1) + i128::from(two_m2) + i128::from(two_m3) != 0",
     "i128::from(two_m1) + i128::from(two_m2) + i128::from(two_m3) == 0"),
    ("D333", NUM,
     "(phase % 2 != 0) != extra_phase_odd",
     "(phase % 2 == 0) != extra_phase_odd"),
    ("D334", NUM,
     "base: (two_j3 - two_j1 - two_m2) / 2,",
     "base: (two_j3 - two_j1 + two_m2) / 2,"),
    ("D335", NUM,
     "((a + b + c) / 2 + 1, -1),",
     "((a + b + c) / 2, -1),"),
    ("D336", NUM,
     "((a + b + c) / 2 + 1, -1),",
     "((a + b + c) / 2 + 1, 1),"),
    ("D337", NUM,
     "if t % 2 == 0 {",
     "if t % 2 != 0 {"),
    ("D338", NUM,
     "*slot = (*slot).max(*e);",
     "*slot = (*slot).min(*e);"),
    ("D339", NUM,
     ".map(|((n, d), m)| n + m - d)",
     ".map(|((n, d), m)| n + m + d)"),
    ("D340", NUM,
     "*slot -= 2 * m;",
     "*slot -= m;"),
    ("D341", NUM,
     """    let num = sum.mul(&sum).mul(&prime_product(&primes, &num_exps));
    let den = prime_product(&primes, &den_exps);""",
     """    let num = sum.mul(&sum).mul(&prime_product(&primes, &den_exps));
    let den = prime_product(&primes, &num_exps);"""),
    ("D342", NUM,
     "two_j.saturating_add(1),",
     "two_j.saturating_add(0),"),
    ("D343", NUM,
     "(i128::from(two_j1) - i128::from(two_j2) + i128::from(two_m)) / 2",
     "(i128::from(two_j1) + i128::from(two_j2) + i128::from(two_m)) / 2"),
    ("D344", NUM,
     "!is_triad(a, b, c) || !is_triad(a, e, f) || !is_triad(d, b, f) || !is_triad(d, e, c)",
     "is_triad(a, b, c) || !is_triad(a, e, f) || !is_triad(d, b, f) || !is_triad(d, e, c)"),
    ("D345", NUM,
     "let num_args = [FactArg { base: 1, slope: 1 }];",
     "let num_args = [FactArg { base: 0, slope: 1 }];"),
    ("D346", NUM,
     "base: -(a + b + c) / 2,",
     "base: -(a + b + c) / 2 - 1,"),
    ("D347", NUM,
     "RoundingMode::Down | RoundingMode::ToZero => {",
     "RoundingMode::ToZero => {"),
    ("D348", NUM,
     """                match cmp_midpoint(&cand, &next, num, den, p) {
                    Ordering::Less => cand = next,
                    Ordering::Greater => {}""",
     """                match cmp_midpoint(&cand, &next, num, den, p) {
                    Ordering::Less => {}
                    Ordering::Greater => cand = next,"""),
    ("D349", NUM,
     "num.mul_u64(4)",
     "num.mul_u64(2)"),
    ("D350", NUM,
     "RoundingMode::Up => RoundingMode::Down,",
     "RoundingMode::Up => RoundingMode::Up,"),
    ("D351", NUM,
     "const MAX_FACTORIAL_ARG: i64 = 4096;",
     "const MAX_FACTORIAL_ARG: i64 = 40;"),
    ("D352", NUM,
     """        || !is_triad(two_j1, two_j2, two_j3)
    {
        return Kernel::Zero;
    }""",
     """        || !is_triad(two_j1, two_j2, two_j3)
    {
        return Kernel::Invalid;
    }"""),
    ("D353", BOUND,
     "Mag::from_exact_num(&above).max(Mag::from_exact_num(&below))",
     "Mag::from_exact_num(&above).min(Mag::from_exact_num(&below))"),
    ("D354", BOUND,
     "Some(Error::InvalidArgument) => domain(op, \"invalid quantum numbers\"),",
     "Some(Error::InvalidArgument) => resource(op, \"invalid quantum numbers\"),"),
    ("D355", BOUND,
     "if (MIN_PRECISION..=MAX_PRECISION).contains(&prec) {",
     "if !(MIN_PRECISION..=MAX_PRECISION).contains(&prec) {"),
    ("D356", BOUND,
     """        let op = "Ball::wigner_3j";
        check_prec(op, prec)?;""",
     """        let op = "Ball::wigner_3j";"""),
    ("D357", BOUND,
     "let rad = Mag::from_exact_num(&above).max(Mag::from_exact_num(&below));",
     "let rad = Mag::from_exact_num(&above);"),
]


def main():
    only = sys.argv[2] if len(sys.argv) > 2 and sys.argv[1] == "--only" else None
    originals = {NUM: NUM.read_text(), BOUND: BOUND.read_text()}
    for path in originals:
        dirty = subprocess.run(["git", "status", "--porcelain", "--", str(path)],
                               cwd=ROOT, capture_output=True, text=True).stdout.strip()
        if dirty:
            print(f"refusing: {path.name} is dirty ({dirty})")
            return 2
    env = dict(os.environ)
    env["PATH"] = str(Path.home() / ".cargo" / "bin") + os.pathsep + env["PATH"]
    fails = []
    for mid, path, old, new in MUTANTS:
        if only and mid != only:
            continue
        original = originals[path]
        if original.count(old) != 1:
            print(f"INVALID {mid}: anchor count {original.count(old)}")
            fails.append(mid)
            continue
        suite = BOUND_SUITE if path == BOUND else NUM_SUITE
        try:
            path.write_text(original.replace(old, new))
            r = subprocess.run(suite, cwd=ROOT, env=env, capture_output=True,
                               text=True, timeout=900)
        finally:
            path.write_text(original)
        if r.returncode == 0:
            print(f"SURVIVED {mid}", flush=True)
            fails.append(mid)
        else:
            print(f"KILLED {mid}", flush=True)
    print(f"{len(MUTANTS) - len(fails)}/{len(MUTANTS)} killed" if not only else "done")
    return 1 if fails else 0


if __name__ == "__main__":
    sys.exit(main())
