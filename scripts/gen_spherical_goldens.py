#!/usr/bin/env python3
"""mpmath goldens for spherical harmonics Y_l^m (spherical.jsonl).

The oracle is mpmath's `spherharm(l, m, theta, phi)` (mpmath 1.3.0,
oracle venv), whose documented convention is the physics convention
`sqrt((2l+1)/(4pi) * (l-m)!/(l+m)!) P_l^m(cos theta) e^(i m phi)` with
the Condon-Shortley phase in `P_l^m`. The generator verifies that
convention against the closed forms Y_0^0 = 1/sqrt(4pi),
Y_1^0 = sqrt(3/(4pi)) cos theta and
Y_1^1 = -sqrt(3/(8pi)) sin theta e^(i phi) before writing any row.

Each row evaluates the oracle at the angles rounded to exactly p bits
(the values the oracle harness parses), at p + 250 bits of working
precision, and rounds each part to exactly p bits under the row's
rounding mode for the limb canon. The kernel's accuracy class is
working-precision (32 lost bits), so the harness checks the lost-bit
budget, not limb identity. Args are `n:<l>`, `z:<m>`, theta, phi.

  ~/.local/oracle-venv/bin/python -B scripts/gen_spherical_goldens.py
"""

from __future__ import annotations

import json
from pathlib import Path

from mpmath import cos, exp, j, mp, mpf, pi, sin, spherharm, sqrt, workprec

ROOT = Path(__file__).resolve().parents[1]
OUT = (
    ROOT
    / "zenith-float-num"
    / "tests"
    / "oracle"
    / "goldens"
    / "specials"
    / "spherical.jsonl"
)

FAST_P = [53, 113]
FAST_RM = ["ToEven", "Up"]
DEEP_P = [64, 128, 256]
ALL_RM = ["ToEven", "ToOdd", "Up", "Down", "ToZero", "FromZero", "None"]


def round_p(p: int) -> int:
    return ((p + 63) // 64) * 64


def canon(x, p: int, rm: str) -> dict:
    """Real mpf x rounded at exactly p bits under rm, limb canon."""
    if x == 0:
        return {"k": "f", "s": "+", "e": 0, "m": ["0" * 16] * (round_p(p) // 64)}
    sign = 1 if x > 0 else -1
    # x = frac * 2^e with frac in [0.5, 1): |x| in [2^(e-1), 2^e).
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
    else:  # ToEven, ToOdd, None (None pins as ToEven, as the other specials)
        if rem > mpf(1) / 2 or (rem == mpf(1) / 2 and (m % 2 == 1) != (mag == "ToOdd")):
            m += 1
    if m == 1 << p:
        m >>= 1
        e += 1
    assert 1 << (p - 1) <= m < 1 << p, (x, p, rm, m, e)
    wide = m << (round_p(p) - p)
    limbs = [
        format((wide >> (64 * i)) & (2**64 - 1), "016x")
        for i in range(round_p(p) // 64)
    ]
    return {"k": "f", "s": "+" if sign > 0 else "-", "e": e, "m": limbs}


def verify_convention() -> None:
    with workprec(300):
        th, ph = mpf("0.7"), mpf("1.3")
        tol = mpf(10) ** -60
        assert abs(spherharm(0, 0, th, ph) - 1 / sqrt(4 * pi)) < tol
        assert abs(spherharm(1, 0, th, ph) - sqrt(3 / (4 * pi)) * cos(th)) < tol
        want11 = -sqrt(3 / (8 * pi)) * sin(th) * exp(j * ph)
        assert abs(spherharm(1, 1, th, ph) - want11) < tol
        # Negative order: Y_l^(-m) = (-1)^m conj(Y_l^m).
        from mpmath import conj

        assert abs(spherharm(3, -2, th, ph) - conj(spherharm(3, 2, th, ph))) < tol
        assert abs(spherharm(3, -1, th, ph) + conj(spherharm(3, 1, th, ph))) < tol


def cases() -> list[tuple[int, int, str, str]]:
    out: list[tuple[int, int, str, str]] = []
    angles = [
        ("0.7", "1.3"),
        ("2.9", "-0.4"),
        ("1.5707963267948966", "3.141592653589793"),
        ("0.01", "6.0"),
    ]
    for l in range(0, 9):
        for m in (-l, -1, 0, 1, l):
            if abs(m) > l:
                continue
            th, ph = angles[(l + abs(m)) % len(angles)]
            out.append((l, m, th, ph))
    # Deduplicate while keeping order (small l repeats m values).
    seen = set()
    dedup = []
    for case in out:
        if case not in seen:
            seen.add(case)
            dedup.append(case)
    out = dedup
    out += [
        (0, 0, "0", "0"),                       # north pole, constant
        (5, 0, "0", "2.0"),                    # pole, m = 0
        (5, 3, "0", "2.0"),                    # pole, m != 0: exact zero
        (5, -3, "3.14159265358979323846264338327950288", "2.0"),  # south pole
        (4, 2, "3.5", "-7.25"),                # periodic extension
        (3, -2, "0.7", "100.5"),               # large azimuth
        (10, 10, "1.0", "0.5"),
        (20, 7, "0.7", "1.3"),
        (20, -7, "2.2", "5.5"),
        (64, 32, "0.7", "1.3"),
        (64, -64, "1.4", "0.2"),
        (128, 0, "0.9", "4.0"),
        (256, 0, "0.7", "1.3"),                # degree cap
        (256, 128, "0.7", "1.3"),
        (256, 256, "1.5707963267948966", "0.3"),
        (256, -256, "1.5707963267948966", "0.3"),
    ]
    return out


def main() -> None:
    verify_convention()
    rows = []
    seq = 0
    for idx, (l, m, th_s, ph_s) in enumerate(cases()):
        tiers = [("fast", FAST_P, FAST_RM, 2)]
        if idx % 3 == 0:
            tiers.append(("deep", DEEP_P, ALL_RM, 10))
        for tier, ps, rms, budget in tiers:
            for p in ps:
                with workprec(p):
                    th = mpf(th_s)
                    ph = mpf(ph_s)
                with workprec(p + 250):
                    value = spherharm(l, m, th, ph)
                    for rm in rms:
                        seq += 1
                        rows.append(
                            {
                                "id": f"spherical_harmonic_y-{p}-{rm}-{seq}",
                                "tier": tier,
                                "op": "spherical_harmonic_y",
                                "p": p,
                                "rm": rm,
                                "args": [f"n:{l}", f"z:{m}", th_s, ph_s],
                                "budget_s": budget,
                                "expect": {
                                    "k": "c",
                                    "re": canon(value.real, p, rm),
                                    "im": canon(value.imag, p, rm),
                                },
                            }
                        )
    OUT.write_text("".join(json.dumps(r, separators=(",", ":")) + "\n" for r in rows))
    fast = sum(1 for r in rows if r["tier"] == "fast")
    print(f"wrote {len(rows)} rows to {OUT} (fast {fast}, deep {len(rows) - fast})")


if __name__ == "__main__":
    main()
