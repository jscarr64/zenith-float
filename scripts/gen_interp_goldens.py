#!/usr/bin/env python3
"""Exact-rational goldens for spline / general interpolation (interp.jsonl).

Oracle: Python `fractions.Fraction` throughout. The spline second
derivatives come from the full n-by-n linear system (interior
continuity rows plus the boundary rows stated directly), solved by
exact Gaussian elimination -- not the kernel's Thomas elimination
with folded boundary relations, so the two formulations cross-check.
Lagrange is the direct product form, not the barycentric quotient.
Convention checks pin the natural spline through (0,0),(1,1),(2,0)
at 1/2 to 11/16, clamped / not-a-knot reproduction of a cubic, and
Lagrange reproduction of a quadratic before writing. One spline
case is also cross-checked against an mpmath matrix solve.

Row encoding: args = [n:<count>, n:<boundary 0 natural / 1 clamped /
2 not-a-knot> (spline ops only), xs..., ys..., x, left, right
(clamped only)]. Each row evaluates at arguments rounded to exactly
p bits (the value the oracle harness parses): the decimal strings
below are parsed as exact fractions for the oracle and as p-bit
values by the harness, and every string is a short decimal whose
p-bit rounding is far inside the 32-lost-bit budget at these
condition numbers. The exact value is rounded to exactly p bits
under the row mode for the limb canon.

  python3 -B scripts/gen_interp_goldens.py
"""

from __future__ import annotations

import json
from fractions import Fraction
from pathlib import Path

from mpmath import mp, mpf, workprec

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "zenith-float-num" / "tests" / "oracle" / "goldens" / "specials" / "interp.jsonl"

FAST_P = [53, 113]
FAST_RM = ["ToEven", "Up"]
DEEP_P = [64, 128, 256]
ALL_RM = ["ToEven", "ToOdd", "Up", "Down", "ToZero", "FromZero", "None"]


def round_p(p: int) -> int:
    return ((p + 63) // 64) * 64


def canon(value: Fraction, p: int, rm: str) -> dict:
    with workprec(p + 250):
        x = mpf(value.numerator) / mpf(value.denominator)
        if x == 0:
            return {"k": "f", "s": "+", "e": 0, "m": ["0" * 16] * (round_p(p) // 64)}
        sign = 1 if x > 0 else -1
        _, e = mp.frexp(abs(x))
        scaled = abs(x) * mpf(2) ** (p - e)
        m = int(mp.floor(scaled))
        rem = scaled - m
        mag = rm
        if sign < 0:
            mag = {"Up": "Down", "Down": "Up"}.get(rm, rm)
        if mag in ("Up", "FromZero"):
            if rem > 0:
                m += 1
        elif mag in ("Down", "ToZero"):
            pass
        else:
            if rem > mpf(1) / 2 or (rem == mpf(1) / 2 and (m % 2 == 1) != (mag == "ToOdd")):
                m += 1
        if m == 1 << p:
            m >>= 1
            e += 1
        assert 1 << (p - 1) <= m < 1 << p, (value, p, rm, m, e)
        wide = m << (round_p(p) - p)
        limbs = [format((wide >> (64 * i)) & (2**64 - 1), "016x") for i in range(round_p(p) // 64)]
        return {"k": "f", "s": "+" if sign > 0 else "-", "e": e, "m": limbs}


def solve_exact(a, b):
    n = len(b)
    rows = [row[:] + [b[i]] for i, row in enumerate(a)]
    for col in range(n):
        piv = next(r for r in range(col, n) if rows[r][col] != 0)
        rows[col], rows[piv] = rows[piv], rows[col]
        for r in range(n):
            if r != col and rows[r][col] != 0:
                factor = rows[r][col] / rows[col][col]
                rows[r] = [v - factor * w for v, w in zip(rows[r], rows[col])]
    return [rows[i][n] / rows[i][i] for i in range(n)]


def spline_second(xs, ys, boundary, left, right):
    n = len(xs)
    h = [xs[i + 1] - xs[i] for i in range(n - 1)]
    delta = [(ys[i + 1] - ys[i]) / h[i] for i in range(n - 1)]
    a = [[Fraction(0)] * n for _ in range(n)]
    b = [Fraction(0)] * n
    for i in range(1, n - 1):
        a[i][i - 1] = h[i - 1]
        a[i][i] = 2 * (h[i - 1] + h[i])
        a[i][i + 1] = h[i]
        b[i] = 6 * (delta[i] - delta[i - 1])
    if boundary == 0:  # natural
        a[0][0] = Fraction(1)
        a[n - 1][n - 1] = Fraction(1)
    elif boundary == 1:  # clamped
        a[0][0] = 2 * h[0]
        a[0][1] = h[0]
        b[0] = 6 * (delta[0] - left)
        a[n - 1][n - 2] = h[n - 2]
        a[n - 1][n - 1] = 2 * h[n - 2]
        b[n - 1] = 6 * (right - delta[n - 2])
    else:  # not-a-knot: third derivative continuous at xs[1], xs[n-2]
        a[0][0] = -1 / h[0]
        a[0][1] = 1 / h[0] + 1 / h[1]
        a[0][2] = -1 / h[1]
        a[n - 1][n - 3] = -1 / h[n - 3]
        a[n - 1][n - 2] = 1 / h[n - 3] + 1 / h[n - 2]
        a[n - 1][n - 1] = -1 / h[n - 2]
    return solve_exact(a, b)


def spline_value(xs, ys, boundary, left, right, x, derivative):
    n = len(xs)
    second = spline_second(xs, ys, boundary, left, right)
    if x <= xs[0]:
        i = 0
    elif x >= xs[n - 1]:
        i = n - 2
    else:
        i = max(j for j in range(n - 1) if xs[j] <= x)
    h = xs[i + 1] - xs[i]
    delta = (ys[i + 1] - ys[i]) / h
    t = x - xs[i]
    slope = delta - h * (2 * second[i] + second[i + 1]) / 6
    if derivative:
        return slope + second[i] * t + (second[i + 1] - second[i]) * t * t / (2 * h)
    return (
        ys[i]
        + slope * t
        + second[i] * t * t / 2
        + (second[i + 1] - second[i]) * t**3 / (6 * h)
    )


def lagrange_value(xs, ys, x):
    total = Fraction(0)
    for j in range(len(xs)):
        term = ys[j]
        for k in range(len(xs)):
            if k != j:
                term *= (x - xs[k]) / (xs[j] - xs[k])
        total += term
    return total


def linear_value(xs, ys, x):
    n = len(xs)
    if x <= xs[0]:
        i = 0
    elif x >= xs[n - 1]:
        i = n - 2
    else:
        i = max(j for j in range(n - 1) if xs[j] <= x)
    return ys[i] + (x - xs[i]) / (xs[i + 1] - xs[i]) * (ys[i + 1] - ys[i])


def nearest_value(xs, ys, x):
    best = 0
    for j in range(1, len(xs)):
        if abs(x - xs[j]) < abs(x - xs[best]):
            best = j
    return ys[best]


def fr(texts):
    return [Fraction(t) for t in texts]


def verify_convention() -> None:
    xs, ys = fr(["0", "1", "2"]), fr(["0", "1", "0"])
    assert spline_value(xs, ys, 0, None, None, Fraction(1, 2), False) == Fraction(11, 16)
    # Clamped and not-a-knot reproduce a cubic exactly.
    xs = fr(["0", "1", "2", "3"])
    ys = [x**3 - 2 * x + 1 for x in xs]
    for boundary, left, right in [(1, Fraction(-2), Fraction(25)), (2, None, None)]:
        assert spline_value(xs, ys, boundary, left, right, Fraction(3, 2), False) == (
            Fraction(3, 2) ** 3 - 2 * Fraction(3, 2) + 1
        )
        assert spline_value(xs, ys, boundary, left, right, Fraction(3, 2), True) == (
            3 * Fraction(3, 2) ** 2 - 2
        )
    # Lagrange reproduces a quadratic; nearest tie goes to the lower index.
    xs, ys = fr(["-1", "0", "2"]), fr(["1", "0", "4"])
    assert lagrange_value(xs, ys, Fraction(1, 2)) == Fraction(1, 4)
    assert nearest_value(fr(["0", "2"]), fr(["5", "7"]), Fraction(1)) == 5
    # mpmath matrix-solve cross-check of one natural spline.
    xs_s, ys_s = ["0", "1", "2", "4"], ["0", "1", "0", "2"]
    exact = spline_value(fr(xs_s), fr(ys_s), 0, None, None, Fraction(3, 2), False)
    with workprec(200):
        xs_m = [mpf(t) for t in xs_s]
        ys_m = [mpf(t) for t in ys_s]
        h = [xs_m[i + 1] - xs_m[i] for i in range(3)]
        delta = [(ys_m[i + 1] - ys_m[i]) / h[i] for i in range(3)]
        mat = mp.matrix(4, 4)
        rhs = mp.matrix(4, 1)
        mat[0, 0] = 1
        mat[3, 3] = 1
        for i in (1, 2):
            mat[i, i - 1] = h[i - 1]
            mat[i, i] = 2 * (h[i - 1] + h[i])
            mat[i, i + 1] = h[i]
            rhs[i] = 6 * (delta[i] - delta[i - 1])
        second = mp.lu_solve(mat, rhs)
        t = mpf("0.5")
        slope = delta[1] - h[1] * (2 * second[1] + second[2]) / 6
        value = ys_m[1] + slope * t + second[1] * t**2 / 2 + (second[2] - second[1]) * t**3 / 6
        assert abs(value - mpf(exact.numerator) / exact.denominator) < mpf(10) ** -50


A_X, A_Y = ["0", "1", "2", "4"], ["0", "1", "0", "2"]
B_X, B_Y = ["-1", "-0.5", "0.25", "1", "2"], ["2", "-1", "0.5", "3", "-2"]
C_X = ["0", "0.5", "1", "1.5", "2"]
C_Y = ["0", "0.479425538604203", "0.841470984807897", "0.997494986604054", "0.909297426825682"]
D_X, D_Y = ["-2", "-1", "0.5", "3"], ["4", "1", "0.25", "9"]

# (op, xs, ys, boundary, x, left, right); boundary/slopes spline-only.
CASES = [
    ("cubic_spline_eval", A_X, A_Y, 0, "0.5", None, None),
    ("cubic_spline_eval", A_X, A_Y, 0, "3", None, None),
    ("cubic_spline_eval", A_X, A_Y, 1, "1.5", "0.5", "-1"),
    ("cubic_spline_eval", B_X, B_Y, 2, "0", None, None),
    ("cubic_spline_eval", B_X, B_Y, 0, "-0.75", None, None),
    ("cubic_spline_eval", C_X, C_Y, 1, "0.75", "1", "-0.416146836547142"),
    ("cubic_spline_eval", C_X, C_Y, 2, "1.25", None, None),
    ("cubic_spline_eval", A_X, A_Y, 0, "5", None, None),
    ("cubic_spline_derivative", A_X, A_Y, 0, "0.5", None, None),
    ("cubic_spline_derivative", B_X, B_Y, 1, "0.5", "-2", "3"),
    ("cubic_spline_derivative", C_X, C_Y, 2, "1", None, None),
    ("cubic_spline_derivative", A_X, A_Y, 2, "-1", None, None),
    ("lagrange_eval", A_X, A_Y, None, "1.5", None, None),
    ("lagrange_eval", B_X, B_Y, None, "0", None, None),
    ("lagrange_eval", D_X, D_Y, None, "1", None, None),
    ("lagrange_eval", C_X, C_Y, None, "0.75", None, None),
    ("lagrange_eval", A_X, A_Y, None, "6", None, None),
    ("linear_interp", A_X, A_Y, None, "3", None, None),
    ("linear_interp", B_X, B_Y, None, "-0.75", None, None),
    ("linear_interp", C_X, C_Y, None, "2.5", None, None),
    ("linear_interp", B_X, B_Y, None, "-2", None, None),
    ("nearest_interp", A_X, A_Y, None, "2.9", None, None),
    ("nearest_interp", B_X, B_Y, None, "0.6", None, None),
    ("nearest_interp", C_X, C_Y, None, "-1", None, None),
]


def evaluate(op, xs, ys, boundary, x, left, right):
    if op == "cubic_spline_eval":
        return spline_value(xs, ys, boundary, left, right, x, False)
    if op == "cubic_spline_derivative":
        return spline_value(xs, ys, boundary, left, right, x, True)
    if op == "lagrange_eval":
        return lagrange_value(xs, ys, x)
    if op == "linear_interp":
        return linear_value(xs, ys, x)
    return nearest_value(xs, ys, x)


def main() -> None:
    verify_convention()
    rows = []
    seq = 0
    for idx, (op, xs_s, ys_s, boundary, x_s, left_s, right_s) in enumerate(CASES):
        xs, ys = fr(xs_s), fr(ys_s)
        x = Fraction(x_s)
        left = Fraction(left_s) if left_s is not None else None
        right = Fraction(right_s) if right_s is not None else None
        value = evaluate(op, xs, ys, boundary, x, left, right)
        args = [f"n:{len(xs_s)}"]
        if boundary is not None:
            args.append(f"n:{boundary}")
        args += xs_s + ys_s + [x_s]
        if left_s is not None:
            args += [left_s, right_s]
        tiers = [("fast", FAST_P, FAST_RM, 2)]
        if idx % 3 == 0:
            tiers.append(("deep", DEEP_P, ALL_RM, 10))
        for tier, ps, rms, budget in tiers:
            for p in ps:
                for rm in rms:
                    seq += 1
                    rows.append({
                        "id": f"{op}-{p}-{rm}-{seq}",
                        "tier": tier, "op": op, "p": p, "rm": rm,
                        "args": args,
                        "budget_s": budget,
                        "expect": canon(value, p, rm),
                    })
    OUT.write_text("".join(json.dumps(r, separators=(",", ":")) + "\n" for r in rows))
    fast = sum(1 for r in rows if r["tier"] == "fast")
    print(f"wrote {len(rows)} rows to {OUT} (fast {fast}, deep {len(rows) - fast})")


if __name__ == "__main__":
    main()
