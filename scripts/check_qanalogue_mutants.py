#!/usr/bin/env python3
"""Mutation check for the q-analogue kernels: apply each mutant,
require the qanalogue suites to fail.

Manifest ids and kill rows live in
zenith-float-num/tests/qanalogue_mutant_kills.rs (D426+ continues the
shared D numbering). Each mutant is one exact text replacement in
zenith-float-num/src/qanalogue.rs or zenith-float-bound/src/qanalogue.rs;
the file is restored after every mutant (and on failure). Refuses to run
with a dirty target file. A mutant whose replacement does not apply
exactly once, or whose suites pass, is a failure.

  CARGO_TARGET_DIR=... python3 -B scripts/check_qanalogue_mutants.py [--only D426]
"""

import os
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
NUM = ROOT / "zenith-float-num" / "src" / "qanalogue.rs"
BOUND = ROOT / "zenith-float-bound" / "src" / "qanalogue.rs"
NUM_SUITE = [
    "cargo", "test", "-j", "8", "-p", "zenith-float-num",
    "--test", "qanalogue_mutant_kills", "--test", "qanalogue_public",
]
BOUND_SUITE = [
    "cargo", "test", "-j", "8", "-p", "zenith-float-bound",
    "--test", "qanalogue",
]

# (id, file, old, new)
MUTANTS = [
    ("D426", NUM, "let term = ExactNum::sub_ref_body(", "let term = ExactNum::add_ref_body("),
    ("D427", NUM, "qpow = qpow.mul_body(q, wp, none);", "qpow = qpow.mul_body(self, wp, none);"),
    ("D428", NUM, "acc = acc.mul_body(&term, wp, none);", "acc = acc.add_body(&term, wp, none);"),
    ("D429", NUM, "if n == 0 || self.is_zero() {", "if n == 0 && self.is_zero() {"),
    ("D430", NUM, "if self.is_inf() || q.is_inf() {", "if self.is_zero() || q.is_inf() {"),
    ("D431", NUM, "if self.is_inf() || q.is_inf() {\n            return nan(Error::InvalidArgument);\n        }\n        if n > MAX_Q_N {", "if self.is_inf() || q.is_inf() {\n            return nan(Error::InvalidArgument);\n        }\n        if n >= MAX_Q_N {"),
    ("D432", NUM, "qnum = qnum.add_body(&qpow, wp, none);", "qnum = qnum.sub_body(&qpow, wp, none);"),
    ("D433", NUM, "acc = acc.mul_body(&qnum, wp, none);", "acc = acc.div_body(&qnum, wp, none);"),
    ("D434", NUM, "qpow = qpow.mul_body(self, wp, none);\n        }\n        finish(acc, p, rm)\n    }\n\n    /// Gaussian", "qpow = qpow.mul_body(&qnum, wp, none);\n        }\n        finish(acc, p, rm)\n    }\n\n    /// Gaussian"),
    ("D435", NUM, "if n <= 1 {", "if n < 1 {"),
    ("D436", NUM, "let kk = usize::try_from(k.min(n - k)).unwrap_or(0);", "let kk = usize::try_from(k.min(n - k).saturating_add(1)).unwrap_or(0);"),
    ("D437", NUM, "let mut prev = one_at(wp);", "let mut prev = zero_at(wp);"),
    ("D438", NUM, "&ExactNum::mul_ref_body(&qpow[j], &old, wp, none),", "&ExactNum::mul_ref_body(&qpow[j - 1], &old, wp, none),"),
    ("D439", NUM, "let next = ExactNum::add_ref_body(\n                    &prev,", "let next = ExactNum::sub_ref_body(\n                    &prev,"),
    ("D440", NUM, "if k > n {\n            return finish(zero_at(p), p, rm);", "if k > n {\n            return finish(one_at(p), p, rm);"),
    ("D441", NUM, "if k == 0 || k == n {", "if k == 0 && k == n {"),
    ("D442", NUM, "let _ = y.set_precision_body(p.div_ceil(w).saturating_mul(w), rm);", "let _ = y.set_precision_body(p.div_ceil(w).saturating_mul(w), RoundingMode::ToEven);"),
    ("D443", NUM, "Some(a.err().unwrap_or(Error::InvalidArgument))", "Some(q.err().unwrap_or(Error::InvalidArgument))"),
    ("D444", BOUND, "if (MIN_PRECISION..=MAX_PRECISION).contains(&prec) {", "if !(MIN_PRECISION..=MAX_PRECISION).contains(&prec) {"),
    ("D445", BOUND, "if n == 0 || is_exact_zero(self) {", "if n == 0 || !is_exact_zero(self) {"),
    ("D446", BOUND, "let term = exact_int(1, wp)?.sub(&ball_again(self)?.mul(&qpow, wp)?, wp)?;", "let term = exact_int(1, wp)?.add(&ball_again(self)?.mul(&qpow, wp)?, wp)?;"),
    ("D447", BOUND, "qpow = qpow.mul(q, wp)?;", "qpow = qpow.mul(self, wp)?;"),
    ("D448", BOUND, "qnum = qnum.add(&qpow, wp)?;", "qnum = qnum.sub(&qpow, wp)?;"),
    ("D449", BOUND, "acc = acc.mul(&qnum, wp)?;", "acc = acc.div(&qnum, wp)?;"),
    ("D450", BOUND, "let mut prev = exact_int(1, wp)?;", "let mut prev = exact_int(0, wp)?;"),
    ("D451", BOUND, "let qp = match qpow.get(j) {", "let qp = match qpow.get(j - 1) {"),
    ("D452", BOUND, "fn finish(part: Ball, prec: Precision) -> BoundResult<Ball> {\n    part.add(&exact_int(0, prec)?, prec)", "fn finish(part: Ball, prec: Precision) -> BoundResult<Ball> {\n    part.add(&exact_int(0, prec)?, work_prec(prec))"),
    ("D453", BOUND, "const MAX_Q_N: u64 = 4096;", "const MAX_Q_N: u64 = 4095;"),
    ("D454", BOUND, "if k > n {\n            return exact_int(0, prec);", "if k > n {\n            return exact_int(1, prec);"),
    ("D455", BOUND, "if k == 0 || k == n {", "if k == 0 && k == n {"),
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
    env.pop("LD_LIBRARY_PATH", None)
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
