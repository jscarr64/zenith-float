#!/usr/bin/env python3
"""Mutation check for the spherical-harmonic kernels: apply each mutant,
require the spherical suites to fail.

Manifest ids and kill rows live in
zenith-float-num/tests/spherical_mutant_kills.rs (D358+ continues the
shared D numbering). Each mutant is one exact text replacement in
zenith-float-num/src/spherical.rs or zenith-float-bound/src/spherical.rs;
the file is restored after every mutant (and on failure). Refuses to run
with a dirty target file. A mutant whose replacement does not apply
exactly once, or whose suites pass, is a failure.

  CARGO_TARGET_DIR=... python3 -B scripts/check_spherical_mutants.py [--only D358]
"""

import os
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
NUM = ROOT / "zenith-float-num" / "src" / "spherical.rs"
BOUND = ROOT / "zenith-float-bound" / "src" / "spherical.rs"
NUM_SUITE = [
    "cargo", "test", "-j", "8", "-p", "zenith-float-num",
    "--test", "spherical_mutant_kills", "--test", "spherical_public",
    "--test", "specials_oracle", "--", "spherical",
]
BOUND_SUITE = [
    "cargo", "test", "-j", "8", "-p", "zenith-float-bound",
    "--test", "spherical",
]

# (id, file, old, new)
MUTANTS = [
    ("D358", NUM, "p.div_ceil(w)", "p / w"),
    ("D359", NUM,
     "let s = if sin_theta.is_negative() { -sin_theta } else { sin_theta };",
     "let s = if sin_theta.is_negative() { sin_theta } else { -sin_theta };"),
    ("D360", NUM, "        pmm = -pmm", "        pmm = pmm"),
    ("D361", NUM, "let mut odd = 1u32;", "let mut odd = 3u32;"),
    ("D362", NUM, "        odd += 2;", "        odd += 1;"),
    ("D363", NUM, "    if l == am {", "    if l == am + 1 {"),
    ("D364", NUM,
     "&ExactNum::from_u32_body(2 * am + 1, wp)",
     "&ExactNum::from_u32_body(2 * am + 3, wp)"),
    ("D365", NUM, "    if l == am + 1 {", "    if l == am + 2 {"),
    ("D366", NUM,
     "&ExactNum::from_u32_body(2 * k + 1, wp)",
     "&ExactNum::from_u32_body(2 * k - 1, wp)"),
    ("D367", NUM,
     "prev.mul_body(&ExactNum::from_u32_body(k + am, wp), wp, rm)",
     "prev.mul_body(&ExactNum::from_u32_body(k - am, wp), wp, rm)"),
    ("D368", NUM,
     "&ExactNum::from_u32_body(k - am + 1, wp)",
     "&ExactNum::from_u32_body(k - am + 2, wp)"),
    ("D369", NUM, "term1.sub_body(&term2, wp, rm)", "term1.add_body(&term2, wp, rm)"),
    ("D370", NUM,
     ".mul_body(&ExactNum::from_u8_body(4, wp), wp, rm)",
     ".mul_body(&ExactNum::from_u8_body(2, wp), wp, rm)"),
    ("D371", NUM,
     "ExactNum::from_u32_body(2 * l + 1, wp)",
     "ExactNum::from_u32_body(2 * l + 3, wp)"),
    ("D372", NUM, "let mut k = l - am + 1;", "let mut k = l - am + 2;"),
    ("D373", NUM, "while k <= l + am {", "while k < l + am {"),
    ("D374", NUM,
     "let norm = radicand.sqrt_body(wp, rm);",
     "let norm = radicand;"),
    ("D375", NUM,
     "if neg_order && am % 2 == 1 {",
     "if neg_order && am % 2 == 0 {"),
    ("D376", NUM, "        if am > l {", "        if am >= l {"),
    ("D377", NUM,
     "if l as usize > ORTHOPOLY_N_MAX {",
     "if l as usize >= ORTHOPOLY_N_MAX {"),
    ("D378", NUM,
     "return nan_pair(Error::MemoryAllocation);",
     "return nan_pair(Error::InvalidArgument);"),
    ("D379", NUM, "            if angle.is_inf() {", "            if !angle.is_inf() {"),
    ("D380", NUM,
     "ExactNum::from_i32_body(m, wp)",
     "ExactNum::from_i32_body(-m, wp)"),
    ("D381", NUM,
     "let cos_phase = phase.cos_body(wp, RoundingMode::ToEven, cc);",
     "let cos_phase = phase.sin_body(wp, RoundingMode::ToEven, cc);"),
    ("D382", BOUND, "const L_MAX: i64 = 256;", "const L_MAX: i64 = 255;"),
    ("D383", BOUND,
     "if (MIN_PRECISION..=MAX_PRECISION).contains(&prec) {",
     "if !(MIN_PRECISION..=MAX_PRECISION).contains(&prec) {"),
    ("D384", BOUND, "if l < 0 || am > l {", "if l < 0 || am >= l {"),
    ("D385", BOUND, "        if l > L_MAX {", "        if l >= L_MAX {"),
    ("D386", BOUND,
     "ball_again(phi)?.mul_exact(&ExactNum::from(m), wp)?",
     "ball_again(phi)?.mul_exact(&ExactNum::from(-m), wp)?"),
    ("D387", BOUND,
     """                .mul(root, wp)?
                .negated();""",
     """                .mul(root, wp)?;"""),
    ("D388", BOUND, "        if m == 0 {", "        if m == 1 {"),
    ("D389", BOUND,
     "CBall::new(finish_part(re, prec)?, finish_part(im, prec)?)",
     "CBall::new(finish_part(re, wp)?, finish_part(im, prec)?)"),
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
