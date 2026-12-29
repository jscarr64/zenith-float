#!/usr/bin/env python3
"""Mutation check for the dist kernels: apply each mutant, require the dist suites to fail.

Manifest ids and kill rows live in zenith-float-num/tests/dist_mutant_kills.rs.
Each mutant is one exact text replacement in zenith-float-num/src/dist.rs; the
file is restored after every mutant (and on failure). Refuses to run with a
dirty dist.rs. A mutant whose replacement does not apply exactly once, or
whose suites pass, is a failure.

  CARGO_TARGET_DIR=... python3 scripts/check_dist_mutants.py [--only D07]
"""

import os
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
DIST = ROOT / "zenith-float-num" / "src" / "dist.rs"
SUITE = [
    "cargo", "test", "-j", "8", "-p", "zenith-float-num",
    "--lib", "--test", "dist_mpmath", "--test", "dist_mutant_kills",
    "--", "dist",
]

MUTANTS = [
    ("D01", """        if below_zero(self) || self.is_inf() {
            return zero_at(p);
        }
        let pw = work_p(p);
        let none = RoundingMode::None;
        let am1""",
     """        if below_zero(self) || self.is_inf() {
            return one_at(p);
        }
        let pw = work_p(p);
        let none = RoundingMode::None;
        let am1"""),
    ("D02", "if below_zero(self) || gt_one(self, p) {", "if below_zero(self) {"),
    ("D03", """        if !nn_int(self) {
            return zero_at(p);
        }""",
     """        if !nn_int(self) {
            return dist_nan();
        }"""),
    ("D04", "if !nn_int(self) || matches!(self.compare(n), Some(c) if c > 0) {",
     "if !nn_int(self) {"),
    ("D05", """        if below_zero(self) {
            return zero_at(p);
        }
        if self.is_inf() {
            return one_at(p);
        }
        let pw = work_p(p);
        let none = RoundingMode::None;
        let two = ExactNum::from_u8_body(2, pw);
        let s =""",
     """        if below_zero(self) {
            return one_at(p);
        }
        if self.is_inf() {
            return one_at(p);
        }
        let pw = work_p(p);
        let none = RoundingMode::None;
        let two = ExactNum::from_u8_body(2, pw);
        let s ="""),
    ("D06", ".gammainc_upper_body(&t, pw, none, cc)", ".gammainc_body(&t, pw, none, cc)"),
    ("D07", "let t = ExactNum::div_ref_body(self, beta, pw, none);",
     "let t = ExactNum::mul_ref_body(self, beta, pw, none);"),
    ("D08", "alpha\n            .betainc_body(beta, self, pw, RoundingMode::None, cc)",
     "beta\n            .betainc_body(alpha, self, pw, RoundingMode::None, cc)"),
    ("D09", """        if below_zero(self) {
            half_ib.set_prec_val(p, rm)
        } else {""",
     """        if !below_zero(self) {
            half_ib.set_prec_val(p, rm)
        } else {"""),
    ("D10", "let half_nu = ExactNum::div_ref_body(nu, &two, pw, none);",
     "let half_nu = ExactNum::div_ref_body(nu, &one_at(pw), pw, none);"),
    ("D11", "let kp1 = one_at(pw).add_body(&self.floor_ref(), pw, none);",
     "let kp1 = self.floor_ref();"),
    ("D12", "kp1.gammainc_upper_body(lambda, pw, none, cc)",
     "kp1.gammainc_body(lambda, pw, none, cc)"),
    ("D13", "a.betainc_body(&b, &x, pw, none, cc)", "b.betainc_body(&a, &x, pw, none, cc)"),
    ("D14", "let x = one_at(pw).sub_body(prob, pw, none);",
     "let x = zero_at(pw).add_body(prob, pw, none);"),
    ("D15", "lx.neg().expm1_body(pw, none, cc).neg()", "lx.expm1_body(pw, none, cc).neg()"),
    ("D16", "ExactNum::mul_ref_body(lambda, &lx.neg().exp_body(pw, none, cc), p, rm)",
     "ExactNum::mul_ref_body(&one_at(pw), &lx.neg().exp_body(pw, none, cc), p, rm)"),
    ("D17", """        let pw = work_p(p);
        let width = ExactNum::sub_ref_body(b, a, pw, RoundingMode::None);
        one_at(pw).div_body(&width, p, rm)""",
     """        let pw = work_p(p);
        let width = ExactNum::add_ref_body(b, a, pw, RoundingMode::None);
        one_at(pw).div_body(&width, p, rm)"""),
    ("D18", "let num = ExactNum::sub_ref_body(self, a, pw, none);",
     "let num = ExactNum::sub_ref_body(self, &zero_at(pw), pw, none);"),
    ("D19", "let expo = one_at(pw).neg().add_body(&half_k, pw, none);",
     "let expo = zero_at(pw).add_body(&half_k, pw, none);"),
    ("D20", "x.is_negative() && !x.is_zero()", "x.is_negative()"),
    ("D21", """        if self.is_inf() {
            return zero_at(p);
        }
        let pw = work_p(p);
        let none = RoundingMode::None;
        let one = ExactNum::from_u8_body(1, pw);""",
     """        if self.is_inf() {
            return one_at(p);
        }
        let pw = work_p(p);
        let none = RoundingMode::None;
        let one = ExactNum::from_u8_body(1, pw);"""),
    ("D22", "matches!(k.compare(n), Some(c) if c >= 0)", "matches!(k.compare(n), Some(c) if c > 0)"),
    ("D23", "let kp1 = one_at(pw).add_body(&self.floor_ref(), pw, none);",
     "let kp1 = one_at(pw).add_body(self, pw, none);"),
    ("D24", """        if gt_one(self, p) {
            return one_at(p);
        }""",
     """        if gt_one(self, p) {
            return zero_at(p);
        }"""),
    ("D25", """        if matches!(self.compare(b), Some(c) if c >= 0) {
            return one_at(p);
        }""",
     """        if matches!(self.compare(b), Some(c) if c >= 0) {
            return zero_at(p);
        }"""),
    ("D26", """        if !finite_pos(alpha) || !finite_pos(beta) {
            return dist_nan();
        }
        if below_zero(self) {
            return zero_at(p);
        }
        if self.is_inf() {
            return one_at(p);
        }
        let pw = work_p(p);
        let none = RoundingMode::None;
        let t =""",
     """        if below_zero(self) {
            return zero_at(p);
        }
        if self.is_inf() {
            return one_at(p);
        }
        let pw = work_p(p);
        let none = RoundingMode::None;
        let t ="""),
    ("D27", """        if below_zero(self) || self.is_inf() {
            return zero_at(p);
        }
        if self.is_zero() {
            return match d1.compare""",
     """        if below_zero(self) || self.is_inf() {
            return one_at(p);
        }
        if self.is_zero() {
            return match d1.compare"""),
    ("D28", """        if below_zero(self) {
            return zero_at(p);
        }
        if self.is_inf() {
            return one_at(p);
        }
        if self.is_zero() {
            return zero_at(p);
        }""",
     """        if below_zero(self) {
            return one_at(p);
        }
        if self.is_inf() {
            return one_at(p);
        }
        if self.is_zero() {
            return zero_at(p);
        }"""),
    ("D29", """        if self.is_inf() {
            return one_at(p);
        }
        if self.is_zero() {
            return zero_at(p);
        }""",
     """        if self.is_inf() {
            return zero_at(p);
        }
        if self.is_zero() {
            return zero_at(p);
        }"""),
    ("D30", "let ratio = ExactNum::div_ref_body(d1, d2, pw, none);",
     "let ratio = ExactNum::div_ref_body(d2, d1, pw, none);"),
    ("D31", "half_d1\n                .betainc_body(&half_d2, &z, pw, none, cc)",
     "half_d2\n                .betainc_body(&half_d1, &z, pw, none, cc)"),
    ("D32", "one_at(pw).sub_body(&tail, p, rm)", "tail.set_prec_val(p, rm)"),
    ("D33", "let expo = one_at(pw).neg().add_body(&half_d1, pw, none);",
     "let expo = zero_at(pw).add_body(&half_d1, pw, none);"),
    ("D34", "let z = ExactNum::div_ref_body(&d1x, &denom, pw, none);",
     "let z = ExactNum::div_ref_body(self, &denom, pw, none);"),
    ("D35", """        if below_zero(self) || self.is_inf() {
            return zero_at(p);
        }
        if self.is_zero() {
            return match d1.compare""",
     """        if self.is_negative() || self.is_inf() {
            return zero_at(p);
        }
        if self.is_zero() {
            return match d1.compare"""),
    ("D36", """        if !finite_pos(d1) || !finite_pos(d2) {
            return dist_nan();
        }
        if below_zero(self) {
            return zero_at(p);
        }""",
     """        if below_zero(self) {
            return zero_at(p);
        }"""),
    ("D37", """        if !finite_pos(d1) || !finite_pos(d2) {
            return dist_nan();
        }
        if below_zero(self) || self.is_inf() {""",
     """        if below_zero(self) || self.is_inf() {"""),
    ("D38", "let base = one_at(pw).add_body(&ExactNum::mul_ref_body(&ratio, self, pw, none), pw, none);",
     "let base = zero_at(pw).add_body(&ExactNum::mul_ref_body(&ratio, self, pw, none), pw, none);"),
]

def main():
    only = sys.argv[2] if len(sys.argv) > 2 and sys.argv[1] == "--only" else None
    original = DIST.read_text()
    dirty = subprocess.run(["git", "status", "--porcelain", "--", str(DIST)],
                           cwd=ROOT, capture_output=True, text=True).stdout.strip()
    if dirty:
        print(f"refusing: dist.rs is dirty ({dirty})")
        return 2
    env = dict(os.environ)
    env["PATH"] = str(Path.home() / ".cargo" / "bin") + os.pathsep + env["PATH"]
    fails = []
    for mid, old, new in MUTANTS:
        if only and mid != only:
            continue
        if original.count(old) != 1:
            print(f"INVALID {mid}: anchor count {original.count(old)}")
            fails.append(mid)
            continue
        try:
            DIST.write_text(original.replace(old, new))
            r = subprocess.run(SUITE, cwd=ROOT, env=env, capture_output=True,
                               text=True, timeout=600)
        finally:
            DIST.write_text(original)
        if r.returncode == 0:
            print(f"SURVIVED {mid}", flush=True)
            fails.append(mid)
        else:
            print(f"KILLED {mid}", flush=True)
    print(f"{len(MUTANTS) - len(fails)}/{len(MUTANTS)} killed" if not only else "done")
    return 1 if fails else 0

if __name__ == "__main__":
    sys.exit(main())
