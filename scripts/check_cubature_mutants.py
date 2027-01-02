#!/usr/bin/env python3
"""Mutation check for the cubature / Smolyak kernels: apply each
mutant, require the cubature suites to fail.

Manifest ids and kill rows live in
zenith-float-num/tests/cubature_mutant_kills.rs (D493+ continues the
shared D numbering). Each mutant is one exact text replacement in
zenith-float-num/src/cubature.rs or zenith-float-bound/src/cubature.rs;
the file is restored after every mutant (and on failure). Refuses to
run with a dirty target file. A mutant whose replacement does not
apply exactly once, or whose suites pass, is a failure.

  CARGO_TARGET_DIR=... python3 -B scripts/check_cubature_mutants.py [--only D493]
"""

import os
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
NUM = ROOT / "zenith-float-num" / "src" / "cubature.rs"
BOUND = ROOT / "zenith-float-bound" / "src" / "cubature.rs"
NUM_SUITE = ["cargo", "test", "-j", "16", "-p", "zenith-float-num", "--test", "cubature_mutant_kills"]
BOUND_SUITE = ["cargo", "test", "-j", "16", "-p", "zenith-float-bound", "--test", "cubature"]

# (id, file, old, new[, test filter])
MUTANTS = [
    ("D493", NUM, "let half = div(&sub(b, a, wp), &two, wp);", "let half = div(&add(b, a, wp), &two, wp);"),
    ("D494", NUM, "let mid = div(&add(a, b, wp), &two, wp);", "let mid = div(&sub(a, b, wp), &two, wp);"),
    ("D495", NUM, "let w = mul(&half, wi, wp);", "let w = div(&half, wi, wp);"),
    ("D496", NUM, "acc = add(&acc, &mul(&weight, &y, wp), wp);", "acc = sub(&acc, &mul(&weight, &y, wp), wp);"),
    ("D497", NUM, "const MAX_CUBATURE_ORDER: usize = 256;", "const MAX_CUBATURE_ORDER: usize = 2;"),
    ("D498", NUM, "const MAX_CUBATURE_POINTS: u64 = 1 << 20;", "const MAX_CUBATURE_POINTS: u64 = 16;"),
    ("D499", NUM, "if a.compare(b) == Some(0) {", "if a.compare(b) == Some(1) {"),
    ("D500", NUM, "&rational(2, 3, wp),", "&rational(1, 3, wp),"),
    ("D501", NUM, "weight: rational(-9, 32, wp),", "weight: rational(9, 32, wp),"),
    ("D502", NUM, "&rational(25, 96, wp),", "&rational(25, 48, wp),"),
    ("D503", NUM, "let weight_a = div(&sub(&int_at(155, wp), &s15, wp), &int_at(2400, wp), wp);", "let weight_a = div(&sub(&int_at(155, wp), &s15, wp), &int_at(1200, wp), wp);"),
    ("D504", NUM, "let big_a = div(&add(&nine, &mul(&two, &s15, wp), wp), &den21, wp);", "let big_a = div(&sub(&nine, &mul(&two, &s15, wp), wp), &den21, wp);"),
    ("D505", NUM, "let big = div(&add(&five, &mul(&three, &s5, wp), wp), &den20, wp);", "let big = div(&sub(&five, &mul(&three, &s5, wp), wp), &den20, wp);"),
    ("D506", NUM, "weight: rational(-2, 15, wp),", "weight: rational(2, 15, wp),"),
    ("D507", NUM, "let scale = det.abs_ref();", "let scale = copy_at(det, wp);"),
    ("D508", NUM, "coord = add(&coord, &mul(bary, &v[dim], wp), wp);", "coord = add(&coord, &mul(bary, bary, wp), wp);"),
    ("D509", NUM, "let coarse = div(&mul(&area, &coarse_sum, wp), &int_at(36, wp), wp);", "let coarse = div(&mul(&area, &coarse_sum, wp), &int_at(18, wp), wp);"),
    ("D510", NUM, "let fine = div(&mul(&area, &fine_sum, wp), &int_at(144, wp), wp);", "let fine = div(&mul(&area, &fine_sum, wp), &int_at(72, wp), wp);"),
    ("D511", NUM, "let correction = div(&diff, &int_at(15, wp), wp);", "let correction = div(&diff, &int_at(5, wp), wp);"),
    ("D512", NUM, "let split_dim = if move_x.compare(&move_y) == Some(-1) { 1 } else { 0 };", "let split_dim = if move_x.compare(&move_y) == Some(-1) { 0 } else { 1 };"),
    ("D513", NUM, "let scale = if total_value.abs_cmp(&one_at(wp)) == Some(1) {", "let scale = if total_value.abs_cmp(&one_at(wp)) == Some(-1) {"),
    ("D514", NUM, "let floor = one_at(wp).ldexp_body(-(wp as i64 - 8), wp, RoundingMode::None);", "let floor = one_at(wp).ldexp_body(-8, wp, RoundingMode::None);"),
    ("D515", NUM, "if back.is_multiple_of(2) { 1 } else { -1 }", "if back.is_multiple_of(2) { 1 } else { 1 }"),
    ("D516", NUM, "let coef = binomial(d - 1, back)", "let coef = binomial(d, back)"),
    ("D517", NUM, "let orders: Vec<usize> = index.iter().map(|&i| 1usize << (i - 1)).collect();", "let orders: Vec<usize> = index.iter().map(|&i| 1usize << i).collect();"),
    ("D518", NUM, "let q = d + level - 1;", "let q = d + level;"),
    ("D519", NUM, "sub(&value, &prev, wp).abs_ref()", "add(&value, &prev, wp).abs_ref()"),
    ("D520", NUM, "let _ = y.set_precision_body(p.div_ceil(w).saturating_mul(w), rm);", "let _ = y.set_precision_body(p.div_ceil(w).saturating_mul(w), RoundingMode::ToEven);"),
    ("D521", BOUND, "let coeffs = [7i64, 32, 12, 32, 7];", "let coeffs = [7i64, 32, 12, 32, 8];"),
    ("D522", BOUND, ".checked_mul(90)", ".checked_mul(45)"),
    ("D523", BOUND, "const BOOLE_DENOM: i64 = 1_935_360;", "const BOOLE_DENOM: i64 = 19_353_600;"),
    ("D524", BOUND, "let power = if i == j { 7 } else { 1 };", "let power = if i == j { 8 } else { 1 };"),
    ("D525", BOUND, "let next = volume.mul_full_prec(&width);", "let next = volume.add_full_prec(&width);"),
    ("D526", BOUND, "let half_width = exact_half(op, &exact_sub(op, hi, lo)?)?;", "let half_width = exact_sub(op, hi, lo)?;"),
    ("D527", BOUND, "const TARGET_EXTRA_BITS: i64 = 3;", "const TARGET_EXTRA_BITS: i64 = 0;"),
    ("D528", BOUND, ".checked_rem(d)", ".checked_rem(1)", "box_enclosure"),
    ("D529", BOUND, "negate = !negate;", "negate = false;"),
    ("D530", BOUND, "const MAX_BOOLE_DIM: usize = 4;", "const MAX_BOOLE_DIM: usize = 3;"),
    ("D531", BOUND, "const MAX_BOX_DIM: usize = 8;", "const MAX_BOX_DIM: usize = 7;"),
    ("D532", BOUND, "if (MIN_PRECISION..=MAX_PRECISION).contains(&prec) {", "if !(MIN_PRECISION..=MAX_PRECISION).contains(&prec) {"),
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
    for mutant in MUTANTS:
        mid, path, old, new = mutant[:4]
        if only and mid != only:
            continue
        original = originals[path]
        if original.count(old) != 1:
            print(f"INVALID {mid}: anchor count {original.count(old)}", flush=True)
            fails.append(mid)
            continue
        suite = BOUND_SUITE if path == BOUND else NUM_SUITE
        if len(mutant) > 4:
            suite = suite + [mutant[4], "--", "--exact"]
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
