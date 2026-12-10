#!/usr/bin/env python3
"""Oracles for the large-order Kelvin edge tests of PR #62 (Debye path, kelvin_debye.rs and kelvin/large_nu_rows.rs).
Run with the pinned team env: ~/team-env/oracle-2026-10-30/bin/python3 gen_kelvin_debye_edges.py <cmd>
(gen_kelvin_held_oracle.py, imported from this directory, exits 2 unless mpmath 1.3.0 and gmpy2 2.3.2 come from it).

None of these uses the Debye expansion:
  quad       the steepest-descent quadrature of gen_kelvin_held_oracle.py (saddle_integral), at (P, degree d1) and
             (2P, degree d2); a result counts only when both agree.
  hankel     the Hankel expansions DLMF 10.40.1 (I) and 10.40.2 (K) at z = x e^{i pi/4}, 400 bits, summed until the term
             is below 2^-350 (x ~ 2^63 and nu = 2^16: nu^2/x ~ 2^-31, the other exponential is e^{-2 Re z}, nil).

Commands:
  n2_boundary   kelvin_debye.rs debye_scale_at_the_edge_of_i64: floor(log2|ber + i bei|) and floor(log2|ker + i kei|) at
                nu = 2^16 around the x where they leave i64 (hankel), with the signs of the components.
  range_boundary kelvin_debye.rs debye_sign_pass_margin_rows: the exponent e (|c| in [2^(e-1), 2^e)) of ber/bei and
                ker/kei at nu = 2^40 near x = 0.98 2^62, relative to EXPONENT_MAX and EXPONENT_MIN (quad, 256/512 bits,
                degrees 6/8).
  signs         kelvin_debye.rs debye_sign_pass_past_the_range: signs at nu = 2^40, x = 2^62 + j, j = 0..6 (quad, p = 64).
  multiword     kelvin_debye.rs debye_values_at_multiword_p: nu = 2^40, x = 2^42, p = 192, 256, 512 ToEven (quad,
                degrees 8/10), printed as (neg, hex M of p bits, E), value (-1)^neg M 2^E.
  enum          kelvin_debye_enum.tsv (large_nu_rows.rs kelvin_debye_small_p_enum): for each grid point (below) and each
                function, the 128-bit ToEven value (quad, degrees 6/8, both agree on all 128 bits), checked safe: for
                every p in 1..16 the bits below p are not within one 128-bit ulp of a rounding boundary (zero, all
                ones, half), and the bits below 64 (None: toward zero at 64 bits) not within one ulp of zero or all
                ones. A past-range value prints its sign and Inf or Zero. Negative orders by DLMF 10.4.6/10.27.3
                reflection: ber/bei_{-n} = (-1)^n ber/bei_n and ker/kei_{-n} = (-1)^n ker/kei_n for integer n.
"""
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import gen_kelvin_held_oracle as g  # noqa: E402  (checks the env)
from mpmath import mp, mpf, mpc, exp, log, sqrt, pi, floor, fabs, cos, sin  # noqa: E402

EMAX = (1 << 62) - 1
EMIN = -EMAX
GRID = [  # (nu, x_m, x_e), x = x_m 2^x_e
    (1 << 16, 1, 18),
    (-((1 << 16) + 1), 1, 18),
    (1 << 40, 1, 30),
    (1 << 40, 1, 42),
    (1 << 40, 1, 62),
]


def pair(kind, n, x, prec, d1, d2):
    """((lm, c_re, c_im) at (prec, d1), same at (2 prec, d2)); value e^lm (c_re + i c_im)."""
    k = "I" if kind == "ber" else "K"
    return g.saddle_integral(k, abs(n), x, prec, d1), g.saddle_integral(k, abs(n), x, 2 * prec, d2)


def exp2(lm, c):
    """(neg, e, frac): |e^lm c| = 2^(e - 1 + frac), frac in [0, 1): e is the library exponent."""
    l2 = (lm + log(fabs(c))) / log(2)
    f = floor(l2)
    return c < 0, int(f) + 1, l2 - f


def m128(lm, c):
    """(neg, M, E): the 128-bit ToEven rounding M 2^E of e^lm c, 2^127 <= M < 2^128; None past the range."""
    neg, e, _ = exp2(lm, c)
    if e > EMAX:
        return neg, "Inf", 0
    if e < EMIN - 64:
        return neg, "Zero", 0
    E = e - 128
    m = int(mp.nint(exp(lm + log(fabs(c)) - E * log(2))))
    if m >= 1 << 128:
        m = (m + 1) >> 1
        E += 1
    return neg, m, E


def safe(m):
    for p in range(1, 17):
        k = 128 - p
        r = m & ((1 << k) - 1)
        half = 1 << (k - 1)
        if r in (0, 1, (1 << k) - 1, half - 1, half, half + 1):
            return False
    r = m & ((1 << 64) - 1)
    return r not in (0, 1, (1 << 64) - 1)


def cmd_enum():
    print("# fn\tnu\tx_m\tx_e\tneg\tM (128-bit hex, or Inf/Zero)\tE  (value (-1)^neg M 2^E)")
    for n, xm, xe in GRID:
        x = g.spec(xm, xe)
        refl = n < 0 and abs(n) % 2 == 1
        for kind, names in (("ber", ("ber", "bei")), ("ker", ("ker", "kei"))):
            P = 128 + 128 + 2 * (max(abs(n).bit_length(), xe + 1) + 1) + 64
            r1, r2 = pair(kind, n, x, P, 6, 8)
            for i, name in ((1, names[0]), (2, names[1])):
                mp.prec = 2 * P
                a, b = m128(r1[0], r1[i]), m128(r2[0], r2[i])
                if a != b:
                    sys.exit(f"UNSTABLE {name} nu={n} x={xm}*2^{xe}: {a} vs {b}")
                neg, m, E = b
                if refl:
                    neg = not neg
                if isinstance(m, int):
                    if not safe(m):
                        sys.exit(f"UNSAFE {name} nu={n} x={xm}*2^{xe}: {m:x}")
                    ms = f"{m:032x}"
                else:
                    ms = m
                print(f"{name}\t{n}\t{xm}\t{xe}\t{int(neg)}\t{ms}\t{E}")


def hankel_logv(kind, nu, x):
    z = mpf(x) * exp(mpc(0, 1) * pi / 4)
    s = mpc(1)
    t = mpc(1)
    mu = 4 * mpf(nu) ** 2
    k = 0
    while True:
        k += 1
        t = t * (mu - (2 * k - 1) ** 2) / (k * 8 * z)
        s += t * ((-1) ** k if kind == "I" else 1)
        if fabs(t) < mpf(2) ** -350:
            break
        if k > 200:
            sys.exit("hankel: no convergence")
    if kind == "I":
        return z - log(2 * pi * z) / 2 + log(s)
    return log(pi / (2 * z)) / 2 - z + log(s)


def cmd_n2_boundary():
    mp.prec = 400
    nu = 1 << 16
    for kind, x0 in (("I", 9041285549366975188), ("K", 9041285549366975125)):
        for x in range(x0, x0 + 9):
            L = hankel_logv(kind, nu, x)
            v = L.real / log(2)
            fl = int(floor(v))
            ph = L.imag + (pi * nu / 2 if kind == "I" else -pi * nu / 2)
            print(kind, x, "n2", fl, "fits_i64", -(1 << 63) <= fl < (1 << 63), "frac %.4f" % float(v - fl),
                  "re>0" if cos(ph) > 0 else "re<0", "im>0" if sin(ph) > 0 else "im<0")


def cmd_range_boundary():
    n = 1 << 40
    for kind, x0, ref, name in (("ber", 4520642774683621320, EMAX, "EMAX"),
                                ("ker", 4520642778893797925, EMIN, "EMIN")):
        for x in range(x0, x0 + 7):
            r1, r2 = pair(kind, n, g.spec(x, 0), 256, 6, 8)
            out = []
            for i in (1, 2):
                mp.prec = 512
                a, b = exp2(r1[0], r1[i]), exp2(r2[0], r2[i])
                if a[:2] != b[:2]:
                    sys.exit(f"UNSTABLE {kind} x={x}")
                out.append(f"e-{name}={b[1] - ref} {'neg' if b[0] else 'pos'} frac {float(b[2]):.3f}")
            print(kind, x, " | ".join(out))


def cmd_signs():
    for j in range(7):
        x = g.spec((1 << 62) + j, 0)
        for kind in ("ber", "ker"):
            r = g.quad_pair(kind, 1 << 40, x, [64])[64]
            print(f"x=2^62+{j}", kind, "UNSTABLE" if r is None else ("neg" if r[0][0] else "pos", "neg" if r[1][0] else "pos"))


def cmd_multiword():
    n = 1 << 40
    x = g.spec(1, 42)
    for kind in ("ber", "ker"):
        for p in (192, 256, 512):
            P = p + 128 + 2 * (max(n.bit_length(), 43) + 1) + 64
            r1, r2 = pair(kind, n, x, P, 8, 10)
            mp.prec = 2 * P
            for i in (1, 2):
                a = g.round_p(r1[0], r1[i], p)[:3]
                b = g.round_p(r2[0], r2[i], p)[:3]
                if a != b:
                    sys.exit(f"UNSTABLE {kind} p={p}")
                neg, M, E = b
                sh = p - M.bit_length()
                print(kind, i, p, int(neg), f"{M << sh:x}", E - sh)


def main(argv):
    cmds = {"enum": cmd_enum, "n2_boundary": cmd_n2_boundary, "range_boundary": cmd_range_boundary,
            "signs": cmd_signs, "multiword": cmd_multiword}
    if len(argv) != 1 or argv[0] not in cmds:
        sys.exit(__doc__)
    cmds[argv[0]]()


if __name__ == "__main__":
    main(sys.argv[1:])
