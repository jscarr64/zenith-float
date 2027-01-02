#!/usr/bin/env python3
"""Sympy exact goldens for Clebsch-Gordan / Wigner 3j/6j (wigner.jsonl).

The oracle is sympy's exact `wigner_3j` / `wigner_6j` / `clebsch_gordan`
(sympy 1.14.0, oracle venv): each value is `sign * sqrt(Fraction)` exactly,
and the expected limbs are that value rounded at exactly p bits by integer
arithmetic (no floating point anywhere in the generator). Selection-rule
zeros and invalid quantum numbers are decided by the same contract the
kernel documents; sympy is only called on triad-valid inputs (it raises
outside them). Args are doubled quantum numbers as `z:<i64>` tokens.

  ~/.local/oracle-venv/bin/python scripts/gen_wigner_goldens.py
"""

from __future__ import annotations

import json
import random
from fractions import Fraction
from math import isqrt
from pathlib import Path

from sympy import Rational
from sympy.physics.wigner import clebsch_gordan, wigner_3j, wigner_6j

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "zenith-float-num" / "tests" / "oracle" / "goldens" / "specials" / "wigner.jsonl"

FAST_P = [53, 113]
FAST_RM = ["ToEven", "Up"]
DEEP_P = [64, 128, 256]
ALL_RM = ["ToEven", "ToOdd", "Up", "Down", "ToZero", "FromZero", "None"]


def round_p(p: int) -> int:
    return ((p + 63) // 64) * 64


def canon(sign: int, sq: Fraction, p: int, rm: str) -> dict:
    """`sign * sqrt(sq)` rounded at exactly p bits under rm, limb canon."""
    if sq == 0:
        return {"k": "f", "s": "+", "e": 0, "m": ["0" * 16] * (round_p(p) // 64)}
    # Exponent e with 2^(2e-2) <= sq < 2^(2e), i.e. value in [2^(e-1), 2^e).
    f = sq.numerator.bit_length() - sq.denominator.bit_length()
    e = f // 2 + 1
    while Fraction(2) ** (2 * e - 2) > sq:
        e -= 1
    while Fraction(2) ** (2 * e) <= sq:
        e += 1
    k = p - e
    scaled = sq * Fraction(2) ** (2 * k)
    m = isqrt(scaled.numerator // scaled.denominator)
    exact = Fraction(m * m) == scaled
    # Magnitude rounding mode (directed modes swap under negation).
    mag = rm
    if sign < 0:
        mag = {"Up": "Down", "Down": "Up"}.get(rm, rm)
    if mag in ("Up", "FromZero"):
        if not exact:
            m += 1
    elif mag in ("Down", "ToZero"):
        pass
    else:  # ToEven, ToOdd, None (None pins as ToEven, as the other specials)
        mid = Fraction((2 * m + 1) ** 2, 4)
        if scaled > mid or (scaled == mid and (m % 2 == 1) != (mag == "ToOdd")):
            m += 1
    if m == 1 << p:
        m >>= 1
        e += 1
    assert 1 << (p - 1) <= m < 1 << p, (sign, sq, p, rm, m, e)
    wide = m << (round_p(p) - p)
    limbs = [
        format((wide >> (64 * i)) & (2**64 - 1), "016x")
        for i in range(round_p(p) // 64)
    ]
    return {"k": "f", "s": "+" if sign > 0 else "-", "e": e, "m": limbs}


def sign_sq(value) -> tuple[int, Fraction]:
    """Exact sympy value -> (sign, value^2 as a Fraction)."""
    if value == 0:
        return 0, Fraction(0)
    sq = value**2
    assert sq.is_rational, value
    return (1 if value > 0 else -1), Fraction(int(sq.p), int(sq.q))


def triad(a: int, b: int, c: int) -> bool:
    return a + b >= c and a + c >= b and b + c >= a and (a + b + c) % 2 == 0


def valid_pair(j: int, m: int) -> bool:
    return j >= 0 and abs(m) <= j and (j - m) % 2 == 0


def oracle(op: str, args: list[int]):
    """(sign, sq) or 'nan' or 'zero' per the documented contract."""
    if op == "wigner_3j":
        j, m = args[:3], args[3:]
        if not all(valid_pair(j[i], m[i]) for i in range(3)):
            return "nan"
        if sum(m) != 0 or not triad(*j):
            return "zero"
        return sign_sq(wigner_3j(*[Rational(x, 2) for x in j + m]))
    if op == "clebsch_gordan":
        j, m = args[:3], args[3:]
        if not all(valid_pair(j[i], m[i]) for i in range(3)):
            return "nan"
        if m[0] + m[1] != m[2] or not triad(*j):
            return "zero"
        return sign_sq(
            clebsch_gordan(
                Rational(j[0], 2), Rational(j[1], 2), Rational(j[2], 2),
                Rational(m[0], 2), Rational(m[1], 2), Rational(m[2], 2),
            )
        )
    a, b, c, d, e, f = args
    if any(x < 0 for x in args):
        return "nan"
    if not (triad(a, b, c) and triad(a, e, f) and triad(d, b, f) and triad(d, e, c)):
        return "zero"
    return sign_sq(wigner_6j(*[Rational(x, 2) for x in args]))


def cases() -> list[tuple[str, list[int]]]:
    rng = random.Random(20270101)
    out: list[tuple[str, list[int]]] = []
    # Small exhaustive-ish 3j/CG: doubled j up to 6, every valid m triple,
    # deterministically thinned; plus invalid/selection rows.
    three: list[list[int]] = []
    for j1 in range(0, 7):
        for j2 in range(0, 7):
            for j3 in range(0, 7):
                if not triad(j1, j2, j3):
                    continue
                for m1 in range(-j1, j1 + 1, 2):
                    for m2 in range(-j2, j2 + 1, 2):
                        m3 = -m1 - m2
                        if valid_pair(j3, m3):
                            three.append([j1, j2, j3, m1, m2, m3])
    rng.shuffle(three)
    out += [("wigner_3j", a) for a in three[:36]]
    out += [
        ("wigner_3j", [2, 2, 6, 0, 0, 0]),      # triangle selection zero
        ("wigner_3j", [2, 2, 2, 0, 0, 2]),      # m-sum selection zero
        ("wigner_3j", [-2, 2, 0, 0, 0, 0]),     # invalid: negative 2j
        ("wigner_3j", [3, 2, 1, 0, 0, 0]),      # invalid: parity
        ("clebsch_gordan", [2, 2, 8, 0, 0, 0]),  # triangle selection zero
        ("clebsch_gordan", [2, 2, 4, 1, 1, 2]),  # invalid: parity
    ]
    cg = [[j[0], j[1], j[2], j[3], j[4], -j[5]] for j in three[36:72]]
    out += [("clebsch_gordan", a) for a in cg]
    # 6j: doubled entries up to 6, triad-valid, thinned; plus bad rows.
    six: list[list[int]] = []
    for a in range(0, 7):
        for b in range(0, 7):
            for c in range(0, 7):
                if not triad(a, b, c):
                    continue
                for d in range(0, 7):
                    for e in range(0, 7):
                        for f in range(0, 7):
                            if triad(a, e, f) and triad(d, b, f) and triad(d, e, c):
                                six.append([a, b, c, d, e, f])
    rng.shuffle(six)
    out += [("wigner_6j", a) for a in six[:36]]
    out += [
        ("wigner_6j", [1, 1, 1, 1, 1, 1]),      # triad parity zero
        ("wigner_6j", [2, 2, 8, 2, 2, 2]),      # triangle zero
        ("wigner_6j", [2, 2, 2, 2, 2, -2]),     # invalid: negative
    ]
    # Larger angular momenta (doubled up to 80), valid by construction.
    big: list[tuple[str, list[int]]] = []
    while len(big) < 18:
        j1, j2 = rng.randrange(0, 81), rng.randrange(0, 81)
        lo, hi = abs(j1 - j2), j1 + j2
        j3 = rng.randrange(lo, hi + 1)
        if not triad(j1, j2, j3):
            continue
        m1 = rng.randrange(-j1, j1 + 1)
        m2 = rng.randrange(-j2, j2 + 1)
        if (j1 - m1) % 2 or (j2 - m2) % 2:
            continue
        m3 = -m1 - m2
        if not valid_pair(j3, m3):
            continue
        big.append(("wigner_3j", [j1, j2, j3, m1, m2, m3]))
        big.append(("clebsch_gordan", [j1, j2, j3, m1, m2, -m3]))
    while len(big) < 27:
        a, b, d, e = (rng.randrange(0, 61) for _ in range(4))
        c = rng.randrange(abs(a - b), a + b + 1)
        f = rng.randrange(abs(d - b), d + b + 1)
        if triad(a, b, c) and triad(a, e, f) and triad(d, b, f) and triad(d, e, c):
            big.append(("wigner_6j", [a, b, c, d, e, f]))
    out += big
    return out


def main() -> None:
    rows = []
    seq = 0
    for idx, (op, args) in enumerate(cases()):
        want = oracle(op, args)
        tiers = [("fast", FAST_P, FAST_RM, 2)]
        if idx % 3 == 0:
            tiers.append(("deep", DEEP_P, ALL_RM, 10))
        for tier, ps, rms, budget in tiers:
            for p in ps:
                for rm in rms:
                    seq += 1
                    if want == "nan":
                        expect = {"k": "nan", "err": "InvalidArgument"}
                    elif want == "zero":
                        expect = canon(0, Fraction(0), p, rm)
                    else:
                        expect = canon(want[0], want[1], p, rm)
                    rows.append(
                        {
                            "id": f"{op}-{p}-{rm}-{seq}",
                            "tier": tier,
                            "op": op,
                            "p": p,
                            "rm": rm,
                            "args": [f"z:{a}" for a in args],
                            "budget_s": budget,
                            "expect": expect,
                        }
                    )
    OUT.write_text("".join(json.dumps(r, separators=(",", ":")) + "\n" for r in rows))
    print(f"wrote {len(rows)} rows to {OUT}")


if __name__ == "__main__":
    main()
