#!/usr/bin/env python3
"""Mutation check for the spline / general interpolation kernels:
apply each mutant, require the interp suites to fail.

Manifest ids and kill rows live in
zenith-float-num/tests/interp_mutant_kills.rs (D456+ continues the
shared D numbering). Each mutant is one exact text replacement in
zenith-float-num/src/interp.rs or zenith-float-bound/src/interp.rs;
the file is restored after every mutant (and on failure). Refuses to
run with a dirty target file. A mutant whose replacement does not
apply exactly once, or whose suites pass, is a failure.

  CARGO_TARGET_DIR=... python3 -B scripts/check_interp_mutants.py [--only D456]
"""

import os
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
NUM = ROOT / "zenith-float-num" / "src" / "interp.rs"
BOUND = ROOT / "zenith-float-bound" / "src" / "interp.rs"
NUM_SUITE = [
    "cargo", "test", "-j", "8", "-p", "zenith-float-num",
    "--test", "interp_mutant_kills", "--test", "interp_public",
]
BOUND_SUITE = [
    "cargo", "test", "-j", "8", "-p", "zenith-float-bound",
    "--test", "interp",
]

# (id, file, old, new)
MUTANTS = [
    ("D456", NUM, "SplineBoundary::Clamped { left, right } => (\n            half.neg_ref(),", "SplineBoundary::Clamped { left, right } => (\n            add(&zero_at(wp), &half, wp),"),
    ("D457", NUM, "div(&scale(&sub(&delta[0], left, wp), 3, wp), &h[0], wp)", "div(&scale(&sub(&delta[0], left, wp), 2, wp), &h[0], wp)"),
    ("D458", NUM, "let ratio_l = div(&h[0], &h[1], wp);", "let ratio_l = div(&h[1], &h[0], wp);"),
    ("D459", NUM, "                ratio_l.neg_ref(),", "                zero_at(wp),"),
    ("D460", NUM, "let mut bj = scale(&add(&h[j], &h[j + 1], wp), 2, wp);", "let mut bj = scale(&add(&h[j], &h[j + 1], wp), 3, wp);"),
    ("D461", NUM, "let mut dj = scale(&sub(&delta[j + 1], &delta[j], wp), 6, wp);", "let mut dj = scale(&sub(&delta[j + 1], &delta[j], wp), 3, wp);"),
    ("D462", NUM, "let denom = if j == 0 { bj } else { sub(&bj, &mul(&aj, &cp[j - 1], wp), wp) };", "let denom = if j == 0 { bj } else { add(&bj, &mul(&aj, &cp[j - 1], wp), wp) };"),
    ("D463", NUM, "cp.push(if j + 1 < m { div(&cj, &denom, wp) } else { zero_at(wp) });", "cp.push(if j + 1 < m { div(&denom, &cj, wp) } else { zero_at(wp) });"),
    ("D464", NUM, "let value = sub(&dp[j], &mul(&cp[j], &second[j + 2], wp), wp);", "let value = add(&dp[j], &mul(&cp[j], &second[j + 2], wp), wp);"),
    ("D465", NUM, "        &gamma_l,\n        wp,\n    );\n    let mn", "        &gamma_l.neg_ref(),\n        wp,\n    );\n    let mn"),
    ("D466", NUM, "&mul(&hi, &add(&scale(&second[i], 2, wp), &second[i + 1], wp), wp),", "&mul(&hi, &add(&scale(&second[i], 3, wp), &second[i + 1], wp), wp),"),
    ("D467", NUM, "            &int_at(6, wp),", "            &int_at(3, wp),"),
    ("D468", NUM, "div(&dm, &scale(&hi, 2, wp), wp)", "div(&dm, &scale(&hi, 6, wp), wp)"),
    ("D469", NUM, "let cubic = div(&dm, &scale(&hi, 6, wp), wp);", "let cubic = div(&dm, &scale(&hi, 2, wp), wp);"),
    ("D470", NUM, "&div(&second[i], &int_at(2, wp), wp),", "&div(&second[i], &int_at(6, wp), wp),"),
    ("D471", NUM, "let w = div(&one_at(wp), &prod, wp);", "let w = add(&prod, &zero_at(wp), wp);"),
    ("D472", NUM, "num = add(&num, &mul(&term, &ys[j], wp), wp);", "num = sub(&num, &mul(&term, &ys[j], wp), wp);"),
    ("D473", NUM, "let frac = div(&sub(x, &xs[i], wp), &sub(&xs[i + 1], &xs[i], wp), wp);", "let frac = div(&sub(&xs[i], x, wp), &sub(&xs[i + 1], &xs[i], wp), wp);"),
    ("D474", NUM, "let k = if left.compare(&right) == Some(1) { i + 1 } else { i };", "let k = if left.compare(&right) == Some(1) || left.compare(&right) == Some(0) { i + 1 } else { i };"),
    ("D475", NUM, "const MAX_INTERP_N: usize = 4096;", "const MAX_INTERP_N: usize = 4095;"),
    ("D476", NUM, "if pair[0].compare(&pair[1]) != Some(-1) {", "if pair[0].compare(&pair[1]) == Some(-1) {"),
    ("D477", NUM, "    if !derivative {", "    if derivative {"),
    ("D478", NUM, "let _ = y.set_precision_body(p.div_ceil(w).saturating_mul(w), rm);", "let _ = y.set_precision_body(p.div_ceil(w).saturating_mul(w), RoundingMode::ToEven);"),
    ("D479", BOUND, "if (MIN_PRECISION..=MAX_PRECISION).contains(&prec) {", "if !(MIN_PRECISION..=MAX_PRECISION).contains(&prec) {"),
    ("D480", BOUND, "BallSplineBoundary::Clamped { left, right } => (\n            exact_int(0, wp)?.sub(&half, wp)?,", "BallSplineBoundary::Clamped { left, right } => (\n            exact_int(0, wp)?.add(&half, wp)?,"),
    ("D481", BOUND, ".mul(&exact_int(3, wp)?, wp)?\n                .div(&exact_ball_of(at(op, &h, 0)?, wp)?, wp)?,", ".mul(&exact_int(2, wp)?, wp)?\n                .div(&exact_ball_of(at(op, &h, 0)?, wp)?, wp)?,"),
    ("D482", BOUND, "            bj.sub(\n                &ball_again(&aj)?.mul(at(op, &cp, minus(op, j, 1)?)?, wp)?,", "            bj.add(\n                &ball_again(&aj)?.mul(at(op, &cp, minus(op, j, 1)?)?, wp)?,"),
    ("D483", BOUND, "let l = if cmp(&al, &bl) == Some(Ordering::Greater) {", "let l = if cmp(&al, &bl) == Some(Ordering::Less) {"),
    ("D484", BOUND, "if cmp(&l, &h) != Some(Ordering::Greater) {", "if cmp(&l, &h) == Some(Ordering::Greater) {"),
    ("D485", BOUND, "let denom = exact_diff(op, at(op, xs, i)?, at(op, xs, minus(op, i, j)?)?)?;", "let denom = exact_diff(op, at(op, xs, minus(op, i, j)?)?, at(op, xs, i)?)?;"),
    ("D486", BOUND, "acc = acc.mul(&t, wp)?.add(at(op, &coef, i)?, wp)?;", "acc = acc.mul(&t, wp)?.sub(at(op, &coef, i)?, wp)?;"),
    ("D487", BOUND, "if reaches_lo && reaches_hi {", "if reaches_lo || reaches_hi {"),
    ("D488", BOUND, "let frac = piece_x\n            .sub(&exact_ball_of(at(op, xs, i)?, wp)?, wp)?", "let frac = piece_x\n            .add(&exact_ball_of(at(op, xs, i)?, wp)?, wp)?"),
    ("D489", BOUND, ".div(&exact_int(6, wp)?, wp)?,\n            wp,\n        )?;", ".div(&exact_int(3, wp)?, wp)?,\n            wp,\n        )?;"),
    ("D490", BOUND, "const MAX_INTERP_N: usize = 4096;", "const MAX_INTERP_N: usize = 3;"),
    ("D491", BOUND, "    let (h, delta) = spacings(op, xs, ys, wp)?;\n    let Some(pieces) = segment_pieces(op, xs, x, wp)? else {\n        return Ball::all_reals(prec);\n    };", "    let (h, delta) = spacings(op, xs, ys, wp)?;\n    let Some(pieces) = segment_pieces(op, xs, x, wp)? else {\n        return exact_int(0, prec);\n    };"),
    ("D492", BOUND, "if cmp(&dist, &best_dist) == Some(Ordering::Less) {", "if cmp(&dist, &best_dist) != Some(Ordering::Greater) {"),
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
