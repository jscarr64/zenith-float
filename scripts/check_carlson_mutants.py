#!/usr/bin/env python3
"""Mutation check for the public Carlson wrappers: apply each mutant, require the Carlson suites to fail.

Manifest ids and kill rows live in zenith-float-num/tests/carlson_mutant_kills.rs
(D301+ continues the shared D numbering). Each mutant is one exact text
replacement in ops/special.rs or ext.rs; the file is restored after every
mutant (and on failure). Refuses to run with a dirty target file. A mutant
whose replacement does not apply exactly once, or whose suites pass, is a
failure.

  CARGO_TARGET_DIR=... python3 scripts/check_carlson_mutants.py [--only D301]
"""

import os
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SPECIAL = ROOT / "zenith-float-num" / "src" / "ops" / "special.rs"
EXT = ROOT / "zenith-float-num" / "src" / "ext.rs"
SUITE = [
    "cargo", "test", "-j", "8", "-p", "zenith-float-num",
    "--test", "carlson_mutant_kills", "--test", "carlson_public",
]

# (id, file, old, new)
MUTANTS = [
    ("D301", SPECIAL,
     """        let zeros =
            usize::from(self.is_zero()) + usize::from(y.is_zero()) + usize::from(z.is_zero());
        if zeros > 1 {
            return Err(Error::InvalidArgument);
        }
        let mut p_inc = WORD_BIT_SIZE;
        let mut p_wrk = p
            .max(self.mantissa_max_bit_len())
            .max(y.mantissa_max_bit_len())
            .max(z.mantissa_max_bit_len())
            + p_inc;
        loop {
            let p_x = p_wrk + WORD_BIT_SIZE * 2;
            let mut ret = self.carlson_rf_at(y, z, p_x, cc)?;""",
     """        let zeros =
            usize::from(self.is_zero()) + usize::from(y.is_zero()) + usize::from(z.is_zero());
        if zeros > 0 {
            return Err(Error::InvalidArgument);
        }
        let mut p_inc = WORD_BIT_SIZE;
        let mut p_wrk = p
            .max(self.mantissa_max_bit_len())
            .max(y.mantissa_max_bit_len())
            .max(z.mantissa_max_bit_len())
            + p_inc;
        loop {
            let p_x = p_wrk + WORD_BIT_SIZE * 2;
            let mut ret = self.carlson_rf_at(y, z, p_x, cc)?;"""),
    ("D302", SPECIAL,
     "if !carlson_nonneg(self) || !carlson_nonneg(y) || !carlson_nonneg(z) {",
     "if !carlson_nonneg(self) || !carlson_nonneg(y) || carlson_nonneg(z) {"),
    ("D303", SPECIAL,
     """fn carlson_nonneg(x: &ExactNumNumber) -> bool {
    !x.is_negative() || x.is_zero()
}""",
     """fn carlson_nonneg(x: &ExactNumNumber) -> bool {
    !x.is_negative()
}"""),
    ("D304", SPECIAL,
     "x.ldexp_flags((false, None), t.saturating_mul(-2), w, RoundingMode::None)?",
     "x.ldexp_flags((false, None), t.saturating_mul(-1), w, RoundingMode::None)?"),
    ("D305", SPECIAL,
     "carlson_rf(&xs, &ys, &zs, p, cc)?.ldexp_ref(t.saturating_neg(), p, RoundingMode::None)",
     "carlson_rf(&xs, &ys, &zs, p, cc)?.ldexp_ref(t, p, RoundingMode::None)"),
    ("D306", SPECIAL,
     "carlson_rd(&xs, &ys, &zs, p, cc)?.ldexp_ref(t.saturating_mul(-3), p, RoundingMode::None)",
     "carlson_rd(&xs, &ys, &zs, p, cc)?.ldexp_ref(t.saturating_mul(-1), p, RoundingMode::None)"),
    ("D307", SPECIAL,
     """        carlson_rj(&xs, &ys, &zs, &ps, p, cc)?.ldexp_ref(
            t.saturating_mul(-3),""",
     """        carlson_rj(&xs, &ys, &zs, &ps, p, cc)?.ldexp_ref(
            t.saturating_mul(-2),"""),
    ("D308", SPECIAL,
     "value.ldexp_ref(t.saturating_neg(), p, RoundingMode::None)",
     "value.ldexp_ref(t, p, RoundingMode::None)"),
    ("D309", SPECIAL,
     "if !carlson_nonneg(self) || !carlson_nonneg(y) || !z.is_positive() || z.is_zero() {",
     "if !carlson_nonneg(self) || !carlson_nonneg(y) || !z.is_positive() {"),
    ("D310", SPECIAL,
     """        if self.is_zero() && y.is_zero() {
            return Err(Error::InvalidArgument);
        }""",
     """        if self.is_zero() || y.is_zero() {
            return Err(Error::InvalidArgument);
        }"""),
    ("D311", SPECIAL,
     """            || !pv.is_positive()
            || pv.is_zero()""",
     """            || !pv.is_positive()"""),
    ("D312", SPECIAL,
     """        let zeros =
            usize::from(self.is_zero()) + usize::from(y.is_zero()) + usize::from(z.is_zero());
        if zeros > 1 {
            return Err(Error::InvalidArgument);
        }
        let mut p_inc = WORD_BIT_SIZE;
        let mut p_wrk = p
            .max(self.mantissa_max_bit_len())
            .max(y.mantissa_max_bit_len())
            .max(z.mantissa_max_bit_len())
            .max(pv.mantissa_max_bit_len())""",
     """        let zeros =
            usize::from(self.is_zero()) + usize::from(y.is_zero()) + usize::from(z.is_zero());
        if zeros > 0 {
            return Err(Error::InvalidArgument);
        }
        let mut p_inc = WORD_BIT_SIZE;
        let mut p_wrk = p
            .max(self.mantissa_max_bit_len())
            .max(y.mantissa_max_bit_len())
            .max(z.mantissa_max_bit_len())
            .max(pv.mantissa_max_bit_len())"""),
    ("D313", SPECIAL,
     "if !carlson_nonneg(self) || y.is_zero() {",
     "if !carlson_nonneg(self) {"),
    ("D314", SPECIAL,
     """            let factor = xs
                .div(&a, p, RoundingMode::None)?
                .sqrt(p, RoundingMode::None)?;""",
     """            let factor = xs.div(&a, p, RoundingMode::None)?;"""),
    ("D315", SPECIAL,
     "let a = xs.sub(&ys, p, RoundingMode::None)?;",
     "let a = xs.add(&ys, p, RoundingMode::None)?;"),
    ("D316", SPECIAL,
     "let b = ys.with_sign(crate::Sign::Pos)?;",
     "let b = ys.with_sign(crate::Sign::Neg)?;"),
    ("D317", SPECIAL,
     """        } else if xs.is_zero() {
            Self::from_word(0, p)?""",
     """        } else if xs.is_zero() {
            Self::from_word(1, p)?"""),
    ("D318", EXT,
     """        if !crate::defs::precision_in_range(p) {
            return crate::defs::Refuse::refused();
        }
        self.carlson_rf_body(y, z, p, rm, cc)""",
     """        self.carlson_rf_body(y, z, p, rm, cc)"""),
    ("D319", EXT,
     """            (Flavor::Value(x), Flavor::Value(yv), Flavor::Value(zv)) => {
                Self::result_to_ext_rm(x.carlson_rf(yv, zv, p, rm, cc), false, true, p, rm)
            }
            (Flavor::NaN(err), _, _) | (_, Flavor::NaN(err), _) | (_, _, Flavor::NaN(err)) => {
                Self::nan(*err)
            }""",
     """            (Flavor::Value(x), Flavor::Value(yv), Flavor::Value(zv)) => {
                Self::result_to_ext_rm(x.carlson_rf(yv, zv, p, rm, cc), false, true, p, rm)
            }
            (Flavor::NaN(_err), _, _) | (_, Flavor::NaN(_err), _) | (_, _, Flavor::NaN(_err)) => {
                invalid_op()
            }"""),
    ("D320", SPECIAL,
     "carlson_rj(&xs, &ys, &zs, &ps, p, cc)",
     "carlson_rj(&xs, &ys, &ps, &zs, p, cc)"),
    ("D321", SPECIAL,
     "carlson_rd(&xs, &ys, &zs, p, cc)",
     "carlson_rd(&xs, &zs, &ys, p, cc)"),
    ("D322", SPECIAL,
     "carlson_rf(&xs, &ys, &zs, p, cc)",
     "carlson_rd(&xs, &ys, &zs, p, cc)"),
    ("D323", EXT,
     """        Self::round_exact(
            self.inexact_accumulated() || y.inexact_accumulated() || z.inexact_accumulated(),
            p,
            rm,
            |q, r| self.carlson_rf_word(y, z, q, r, cc),
        )""",
     """        Self::round_exact(false, p, rm, |q, r| self.carlson_rf_word(y, z, q, r, cc))"""),
    ("D324", SPECIAL,
     "carlson_rc(&xs, &ys, p, cc)?",
     "carlson_rc(&ys, &xs, p, cc)?"),
    ("D325", SPECIAL,
     """            || !pv.is_positive()
            || pv.is_zero()""",
     """            || pv.is_positive()
            || pv.is_zero()"""),
    ("D326", SPECIAL,
     "if !carlson_nonneg(self) || !carlson_nonneg(y) || !z.is_positive() || z.is_zero() {",
     "if !carlson_nonneg(self) || !carlson_nonneg(y) || z.is_positive() || z.is_zero() {"),
    ("D327", SPECIAL,
     """            let mut ret = self.carlson_rf_at(y, z, p_x, cc)?;
            if ret.try_set_precision(p, rm, p_wrk)? {""",
     """            let mut ret = self.carlson_rf_at(y, z, p_x, cc)?;
            if ret.try_set_precision(p + WORD_BIT_SIZE, rm, p_wrk)? {"""),
]


def main():
    only = sys.argv[2] if len(sys.argv) > 2 and sys.argv[1] == "--only" else None
    originals = {SPECIAL: SPECIAL.read_text(), EXT: EXT.read_text()}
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
        try:
            path.write_text(original.replace(old, new))
            r = subprocess.run(SUITE, cwd=ROOT, env=env, capture_output=True,
                               text=True, timeout=600)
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
