#!/usr/bin/env python3
"""Mutation check for the Wright omega kernels: apply each mutant,
require the wright suites to fail.

Manifest ids and kill rows live in
zenith-float-num/tests/wright_mutant_kills.rs (D390+ continues the
shared D numbering). Each mutant is one exact text replacement in
zenith-float-num/src/wright.rs or zenith-float-bound/src/wright.rs;
the file is restored after every mutant (and on failure). Refuses to run
with a dirty target file. A mutant whose replacement does not apply
exactly once, or whose suites pass, is a failure.

  CARGO_TARGET_DIR=... python3 -B scripts/check_wright_mutants.py [--only D390]
"""

import os
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
NUM = ROOT / "zenith-float-num" / "src" / "wright.rs"
BOUND = ROOT / "zenith-float-bound" / "src" / "wright.rs"
NUM_SUITE = [
    "cargo", "test", "-j", "8", "-p", "zenith-float-num",
    "--test", "wright_mutant_kills", "--test", "wright_public",
]
BOUND_SUITE = [
    "cargo", "test", "-j", "8", "-p", "zenith-float-bound",
    "--test", "wright",
]

# (id, file, old, new)
MUTANTS = [
    ("D390", NUM, "p.div_ceil(w).saturating_mul(w)", "p.div_ceil(w).saturating_sub(1).saturating_mul(w)"),
    ("D391", NUM, "const STEP_BITS: i64 = 80;", "const STEP_BITS: i64 = -200;"),
    ("D392", NUM, "if lt(x, &neg_one) && lt(&pi, &abs_y)", "if lt(&neg_one, x) && lt(&pi, &abs_y)"),
    ("D393", NUM, "return ExactComplex::new(t, past);", "return ExactComplex::new(t.neg_ref(), past);"),
    ("D394", NUM, "lambert_wm1_body", "lambert_w0_body"),
    ("D395", NUM, "if le(x, &ExactNum::from(1i64))", "if le(x, &ExactNum::from(-1i64))"),
    ("D396", NUM, "return z.exp_body(wp, rm, cc);", "return z.ln_body(wp, rm, cc);"),
    ("D397", NUM, "ExactComplex::sub_ref_body(z, &ln_z, wp, rm)", "ExactComplex::sub_ref_body(&ln_z, z, wp, rm)"),
    ("D398", NUM, "ExactComplex::add_ref_body(&w, &ln_w, wp, rm)", "ExactComplex::sub_ref_body(&w, &ln_w, wp, rm)"),
    ("D399", NUM, "let fp = ExactComplex::add_ref_body(&ExactComplex::one_body(wp), &inv_w, wp, rm);", "let fp = ExactComplex::sub_ref_body(&ExactComplex::one_body(wp), &inv_w, wp, rm);"),
    ("D400", NUM, "let den = fp.add_body(&corr, wp, rm);", "let den = fp.sub_body(&corr, wp, rm);"),
    ("D401", NUM, "ldexp_body(-1, wp, rm)", "ldexp_body(0, wp, rm)"),
    ("D402", NUM, "if lt(&limit, &step_abs) {", "if lt(&step_abs, &limit) {"),
    ("D403", NUM, "w = w.sub_body(&step, wp, rm);", "w = w.add_body(&step, wp, rm);"),
    ("D404", NUM, "step_exp <= w_exp - (p as i64) - STEP_BITS", "step_exp <= w_exp"),
    ("D405", NUM, """                finish_part(ExactNum::from(1i64), p, rm),
                finish_part(ExactNum::from(0i64), p, rm),""", """                finish_part(ExactNum::from(2i64), p, rm),
                finish_part(ExactNum::from(0i64), p, rm),"""),
    ("D406", NUM, "if part.is_inf() {", "if !part.is_inf() {"),
    ("D407", NUM, "Some(err) => err,", "Some(_err) => Error::InvalidArgument,"),
    ("D408", NUM, "ExactComplex::new(again(self), ExactNum::from(0i64))", "ExactComplex::new(again(self), ExactNum::from(1i64))"),
    ("D409", NUM, "finish_part(w.into_parts().0, p, rm)", "finish_part(w.into_parts().1, p, rm)"),
    ("D410", NUM, "let pi = cc.pi_body(wp, rm);", "let pi = ExactNum::from(3i64);"),
    ("D411", NUM, "let abs_y = if y.is_negative() { y.neg_ref() } else { again(y) };", "let abs_y = if y.is_negative() { again(y) } else { y.neg_ref() };"),
    ("D412", NUM, "let inv_w = w.reciprocal_body(wp, rm);", "let inv_w = w.ln_body(wp, rm, cc);"),
    ("D413", NUM, "let ln_w = w.ln_body(wp, rm, cc);", "let ln_w = w.exp_body(wp, rm, cc);"),
    ("D414", BOUND, "if (MIN_PRECISION..=MAX_PRECISION).contains(&prec) {", "if !(MIN_PRECISION..=MAX_PRECISION).contains(&prec) {"),
    ("D415", BOUND, "let v_hi = hi.wright_omega(kp, RoundingMode::Up, &mut cc);", "let v_hi = lo.wright_omega(kp, RoundingMode::Up, &mut cc);"),
    ("D416", BOUND, "let v_lo = lo.wright_omega(kp, RoundingMode::Down, &mut cc);", "let v_lo = hi.wright_omega(kp, RoundingMode::Down, &mut cc);"),
    ("D417", BOUND, "self.mid().compare(&ExactNum::from(1i64)) == Some(0)", "self.mid().compare(&ExactNum::from(2i64)) == Some(0)"),
    ("D418", BOUND, """        let Some((lo, hi)) = endpoints(self) else {
            return if is_strict(policy) {""", """        let Some((lo, hi)) = endpoints(self) else {
            return if !is_strict(policy) {"""),
    ("D419", BOUND, "if self.im().rad().is_zero() && self.im().mid().is_zero() {", "if self.im().rad().is_zero() && !self.im().mid().is_zero() {"),
    ("D420", BOUND, """let reaches_cut_re = re_lo
            .compare(&ExactNum::from(-1i64))
            .is_some_and(|c| c <= 0);""", """let reaches_cut_re = re_lo
            .compare(&ExactNum::from(-1i64))
            .is_some_and(|c| c >= 0);"""),
    ("D421", BOUND, "a_lo.compare(&b_lo).is_some_and(|c| c > 0)", "a_lo.compare(&b_lo).is_some_and(|c| c < 0)"),
    ("D422", BOUND, "let i_minus = match one.sub(&y_fp, wp) {", "let i_minus = match one.add(&y_fp, wp) {"),
    ("D423", BOUND, "ball_again(w.im())?.atan2(w.re(), wp, &DomainPolicy::Strict)?", "ball_again(w.re())?.atan2(w.im(), wp, &DomainPolicy::Strict)?"),
    ("D424", BOUND, "finish_part(ball_again(re)?, prec)?", "finish_part(ball_again(re)?, wp)?"),
    ("D425", BOUND, "let denom = ExactComplex::add_ref(&one, &w0, kp, MID_RM);", "let denom = ExactComplex::sub_ref(&one, &w0, kp, MID_RM);"),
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
