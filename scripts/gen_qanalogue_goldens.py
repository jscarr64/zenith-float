#!/usr/bin/env python3
"""mpmath goldens for q-analogues (qanalogue.jsonl).

Oracle: mpmath qp (q-Pochhammer) and qfac (q-factorial). The Gaussian
binomial has no mpmath entry, so rows use the Pascal recurrence in
mpmath and the generator cross-checks it against the q-Pochhammer
ratio qp(q^(n-k+1), q, k) / qp(q, q, k) wherever that ratio is not
0/0, plus the polynomial value C(4,2,-1) = 2 at the root of unity.
Convention checks pin (1/4; 1/2)_3 = 315/512, [4]_(1/2)! = 4.921875,
C(4,2)_(1/2) = 2.1875, and the q = 1 classical limits before writing.

Each row evaluates at arguments rounded to exactly p bits (the value
the oracle harness parses), at p + 250 bits, rounding to exactly p
bits under the row mode for the limb canon. Kernel class is
working-precision (32 lost bits).

  ~/.local/oracle-venv/bin/python -B scripts/gen_qanalogue_goldens.py
"""

from __future__ import annotations

import json
from pathlib import Path

from mpmath import factorial, mp, mpf, qfac, qp, workprec

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "zenith-float-num" / "tests" / "oracle" / "goldens" / "specials" / "qanalogue.jsonl"

FAST_P = [53, 113]
FAST_RM = ["ToEven", "Up"]
DEEP_P = [64, 128, 256]
ALL_RM = ["ToEven", "ToOdd", "Up", "Down", "ToZero", "FromZero", "None"]


def round_p(p: int) -> int:
    return ((p + 63) // 64) * 64


def canon(x, p: int, rm: str) -> dict:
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
    assert 1 << (p - 1) <= m < 1 << p, (x, p, rm, m, e)
    wide = m << (round_p(p) - p)
    limbs = [format((wide >> (64 * i)) & (2**64 - 1), "016x") for i in range(round_p(p) // 64)]
    return {"k": "f", "s": "+" if sign > 0 else "-", "e": e, "m": limbs}


def gaussian(q, n: int, k: int):
    if k < 0 or k > n:
        return mpf(0)
    kk = min(k, n - k)
    row = [mpf(0)] * (kk + 1)
    row[0] = mpf(1)
    for m in range(1, n + 1):
        prev = mpf(1)
        for j in range(1, min(m, kk) + 1):
            old = row[j]
            row[j] = prev + q**j * old
            prev = old
    return row[kk]


def verify_convention() -> None:
    with workprec(300):
        tol = mpf(10) ** -60
        assert abs(qp(mpf("0.25"), mpf("0.5"), 3) - mpf(315) / 512) < tol
        assert abs(qfac(4, mpf("0.5")) - mpf("4.921875")) < tol
        assert abs(gaussian(mpf("0.5"), 4, 2) - mpf("2.1875")) < tol
        assert abs(gaussian(mpf(-1), 4, 2) - 2) < tol
        # mpmath qfac is qp(q,q,n)/(1-q)^n, singular at q = 1; check the limit.
        assert abs(qfac(5, 1 - mpf(10) ** -40) - factorial(5)) < mpf(10) ** -30
        assert abs(gaussian(mpf(1), 10, 3) - 120) < tol
        for qs, n, k in [("0.7", 9, 3), ("-0.5", 8, 3), ("1.5", 7, 2), ("2", 6, 3)]:
            q = mpf(qs)
            ratio = qp(q ** (n - k + 1), q, k) / qp(q, q, k)
            assert abs(gaussian(q, n, k) - ratio) < tol, (qs, n, k)


# (op, string args, integer args)
CASES = [
    ("q_pochhammer", ["0.25", "0.5"], [3]),
    ("q_pochhammer", ["0.3", "0.7"], [5]),
    ("q_pochhammer", ["-0.4", "1.3"], [4]),
    ("q_pochhammer", ["2", "-0.5"], [6]),
    ("q_pochhammer", ["0.9", "0.99"], [8]),
    ("q_pochhammer", ["1.5", "2"], [5]),
    ("q_pochhammer", ["-2", "-1.5"], [4]),
    ("q_pochhammer", ["0.1", "0.1"], [10]),
    ("q_factorial", ["0.5"], [4]),
    ("q_factorial", ["0.7"], [6]),
    ("q_factorial", ["-0.5"], [5]),
    ("q_factorial", ["1.3"], [5]),
    ("q_factorial", ["2"], [6]),
    ("q_factorial", ["-1"], [4]),
    ("q_factorial", ["0.99"], [8]),
    ("q_factorial", ["0"], [5]),
    ("gaussian_binomial", ["0.5"], [4, 2]),
    ("gaussian_binomial", ["0.7"], [9, 3]),
    ("gaussian_binomial", ["-0.5"], [8, 3]),
    ("gaussian_binomial", ["1.5"], [7, 2]),
    ("gaussian_binomial", ["2"], [6, 3]),
    ("gaussian_binomial", ["-1"], [4, 2]),
    ("gaussian_binomial", ["0.99"], [10, 4]),
    ("gaussian_binomial", ["0.3"], [12, 5]),
]


def evaluate(op, vals, ints):
    if op == "q_pochhammer":
        return qp(vals[0], vals[1], ints[0])
    if op == "q_factorial":
        return qfac(ints[0], vals[0])
    return gaussian(vals[0], ints[0], ints[1])


def main() -> None:
    verify_convention()
    rows = []
    seq = 0
    for idx, (op, strs, ints) in enumerate(CASES):
        tiers = [("fast", FAST_P, FAST_RM, 2)]
        if idx % 3 == 0:
            tiers.append(("deep", DEEP_P, ALL_RM, 10))
        for tier, ps, rms, budget in tiers:
            for p in ps:
                with workprec(p):
                    vals = [mpf(s) for s in strs]
                with workprec(p + 250):
                    value = evaluate(op, vals, ints)
                    for rm in rms:
                        seq += 1
                        rows.append({
                            "id": f"{op}-{p}-{rm}-{seq}",
                            "tier": tier, "op": op, "p": p, "rm": rm,
                            "args": strs + [f"n:{i}" for i in ints],
                            "budget_s": budget,
                            "expect": canon(value, p, rm),
                        })
    OUT.write_text("".join(json.dumps(r, separators=(",", ":")) + "\n" for r in rows))
    fast = sum(1 for r in rows if r["tier"] == "fast")
    print(f"wrote {len(rows)} rows to {OUT} (fast {fast}, deep {len(rows) - fast})")


if __name__ == "__main__":
    main()
