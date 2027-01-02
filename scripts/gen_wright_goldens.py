#!/usr/bin/env python3
"""mpmath goldens for Wright omega (wright.jsonl).

mpmath 1.3.0 has no Wright omega, so the oracle is the defining
identity omega(z) = W_k(e^z) with k = ceil((Im z - pi) / (2 pi)),
computed at high precision (never through float, which
misclassifies k just above a cut). The generator verifies the
residual omega + log omega - z, omega(1) = 1, omega(0) against
the omega constant, the real restriction against W_0(e^x), and
conjugate symmetry away from the cuts before writing any row.

Each row evaluates at the argument rounded to exactly p bits (the
value the oracle harness parses), at p + 250 bits, rounding each
part to exactly p bits under the row mode for the limb canon.
The kernel class is working-precision (32 lost bits). Real rows
are op `wright_omega`, complex rows `c.wright_omega` with a
`c:re,im` argument.

  ~/.local/oracle-venv/bin/python -B scripts/gen_wright_goldens.py
"""

from __future__ import annotations

import json
from pathlib import Path

from mpmath import ceil, conj, exp, j, lambertw, log, mp, mpc, mpf, pi, workprec

ROOT = Path(__file__).resolve().parents[1]
OUT = (
    ROOT
    / "zenith-float-num"
    / "tests"
    / "oracle"
    / "goldens"
    / "specials"
    / "wright.jsonl"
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



def omega(z):
    k = int(ceil((z.imag - pi) / (2 * pi)))
    return lambertw(exp(z), k)


def verify_convention() -> None:
    with workprec(300):
        tol = mpf(10) ** -60
        assert abs(omega(mpc(1, 0)) - 1) < tol
        assert abs(omega(mpc(0, 0)) - mpf("0.5671432904097838729999686622")) < mpf(10) ** -25
        for x in ["-5", "-0.5", "0", "2", "20"]:
            assert abs(omega(mpc(x, 0)) - lambertw(exp(mpf(x)))) < tol
        for re, im in [("0.5", "1.5"), ("-2", "3.15"), ("-5", "7"), ("3", "-20")]:
            z = mpc(re, im)
            w = omega(z)
            assert abs(w + log(w) - z) < tol, (re, im)
            assert abs(omega(conj(z)) - conj(w)) < tol, (re, im)
        # Jump across the upper cut at Re z = -2, continuity at -0.5.
        below = omega(mpc("-2", "3.14"))
        above = omega(mpc("-2", "3.15"))
        assert abs(below - above) > 1
        c_below = omega(mpc("-0.5", "3.14"))
        c_above = omega(mpc("-0.5", "3.15"))
        assert abs(c_below - c_above) < mpf("0.05")


def cases() -> list[tuple[str, str | None]]:
    real = ["-20", "-5", "-2", "-1", "-0.5", "0", "0.5", "1", "2", "5", "20", "100"]
    out: list[tuple[str, str | None]] = [(x, None) for x in real]
    cplx = [
        ("0", "1"), ("1", "1"), ("-1", "1"), ("2", "-3"),
        ("-2", "3.14"), ("-2", "3.15"), ("-2", "-3.14"), ("-2", "-3.15"),
        ("-0.5", "3.14"), ("-0.5", "3.15"),
        ("-1", "3.14"), ("-1", "3.15"),
        ("0", "10"), ("0", "-10"), ("-5", "7"), ("-5", "-7"),
        ("10", "20"), ("-10", "20"), ("3", "100"), ("100", "100"),
    ]
    out += cplx
    return out


def main() -> None:
    verify_convention()
    rows = []
    seq = 0
    for idx, (re_s, im_s) in enumerate(cases()):
        tiers = [("fast", FAST_P, FAST_RM, 2)]
        if idx % 3 == 0:
            tiers.append(("deep", DEEP_P, ALL_RM, 10))
        for tier, ps, rms, budget in tiers:
            for p in ps:
                with workprec(p):
                    re = mpf(re_s)
                    im = mpf(im_s) if im_s is not None else mpf(0)
                with workprec(p + 250):
                    value = omega(mpc(re, im))
                    for rm in rms:
                        seq += 1
                        if im_s is None:
                            rows.append({
                                "id": f"wright_omega-{p}-{rm}-{seq}",
                                "tier": tier, "op": "wright_omega", "p": p, "rm": rm,
                                "args": [re_s], "budget_s": budget,
                                "expect": canon(value.real, p, rm),
                            })
                        else:
                            rows.append({
                                "id": f"c.wright_omega-{p}-{rm}-{seq}",
                                "tier": tier, "op": "c.wright_omega", "p": p, "rm": rm,
                                "args": [f"c:{re_s},{im_s}"], "budget_s": budget,
                                "expect": {
                                    "k": "c",
                                    "re": canon(value.real, p, rm),
                                    "im": canon(value.imag, p, rm),
                                },
                            })
    OUT.write_text("".join(json.dumps(r, separators=(",", ":")) + "\n" for r in rows))
    fast = sum(1 for r in rows if r["tier"] == "fast")
    print(f"wrote {len(rows)} rows to {OUT} (fast {fast}, deep {len(rows) - fast})")


if __name__ == "__main__":
    main()
