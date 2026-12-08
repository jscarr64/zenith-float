#!/usr/bin/env python3
"""Non-Debye oracles for the large-order Kelvin cells the Debye path serves (the 33 quad-sourced value rows of
kelvin_large_nu_rows.tsv and audit_g1g5 NU_LARGE_ORDER_VALUES, once held pending the two-source ruling; driver
gen_kelvin_held_rows.sh) and for the p = 1..16 enum.
Run with the pinned team env: ~/team-env/oracle-2026-10-30/bin/python3 gen_kelvin_held_oracle.py <cmd> ...
(the script exits 2 unless mpmath 1.3.0 and gmpy2 2.3.2 are imported from that env).

Methods (none uses the Debye/Liouville-Green expansion):
  quad    Steepest-descent-contour quadrature of exact integral representations (mpmath.quad, tanh-sinh):
            ber_n x + i bei_n x = e^{i n pi/2} I_n(x e^{i pi/4})   (DLMF 10.61.1, 10.27.6; I_{-n} = I_n, integer n)
            ker_n x + i kei_n x = e^{-i n pi/2} K_n(x e^{i pi/4})  (DLMF 10.61.2)
            I_n(n w) = (1/2pi) int_{-pi}^{pi} e^{n (w cos t - i t)} dt  (integer n, 2pi-periodic integrand)
            K_n(n w) = (1/2) int_R e^{n (t - w cosh t)} dt               (DLMF 10.32.9)
          The contour goes (Cauchy) through the saddle t0 (g'(t0) = 0) along the steepest-descent direction e^{ia},
          e^{2ia} g''(t0) < 0, Re e^{ia} > 0 (orientation), over u in [-48, 48] in units of (n |g''|)^{-1/2}; the
          integrand at the ends is below e^{-1100}. g(t) - g(t0) uses cos a - cos b = -2 sin((a+b)/2) sin((a-b)/2)
          (cosh analogue), so nothing cancels at n ~ 2^62. Error estimate: the value at (P, degree 6) and at
          (2P, degree 8) must round to the same p-bit result, else the cell is reported UNSTABLE. Integer order only.
  series  The ascending series sum_k i^k a_k, a_k = (x^2/4)^k / (k! (n+1)_k), in exact gmpy2 fixed point (floor,
          scale 2^F): |S_hat - S| <= N^2 (a_max + 1) 2^-F plus a tail <= 2^(1-F); F is raised until that is below
          |S| 2^-(p+26). Integer x, integer n = 0 mod 8 (phase 1); affordable while the peak term index ~ x^2/(4n)
          stays below ~1e6.
  wronskian  DLMF 10.28.2 in the cross-product form of DLMF 10.63 on the library's own outputs:
          i [B_n K_{n+1} - B_{n+1} K_n] = e^{-i pi/4} / x, B = ber + i bei, K = ker + i kei. Reads the 8 values from
          a probe's stdout (lines `func nu|nu1 neg M_hex E`, value (-1)^neg M 2^E); PASS if the residual is within
          2^(4-p) of |B_n K_{n+1}| + |B_{n+1} K_n|. A consistency check, not an independent source.

Commands:
  quad KIND(ber|ker) NU_M NU_E X_M X_E P_LIST MODE      p-bit results of the pair (ber,bei) or (ker,kei)
  series NU_M NU_E X_M X_E P                            p-bit ToEven (ber, bei)
  wronskian P X_M X_E < probe_output                    probe: tools/kelvin_wronskian_probe (cargo run --release
                                                        -- P NU_M NU_E X_M X_E), run under popslot
  enum RAW_LOG                                          quad for every enum row the Arb oracle left unresolved and
                                                        whose library result changed; prints AGREE/DIFFER per row
Values print as (neg, M, E), M odd, value (-1)^neg M 2^E; past the exponent range (|E + bitlen M| > 2^62 - 1) as
(neg, 'Inf', 0) or (neg, 0, 0) for ToEven, with log2|v|.
"""
import os
import re
import sys

PIN_ENV = "oracle-2026-10-30"
PINS = (("mpmath", "1.3.0"), ("gmpy2", "2.3.2"))


def require_env():
    import importlib
    if os.path.basename(os.path.normpath(sys.prefix)) != PIN_ENV:
        sys.exit(f"gen_kelvin_held_oracle: run with the team env {PIN_ENV} (sys.prefix {sys.prefix})")
    for name, want in PINS:
        mod = importlib.import_module(name)
        got = getattr(mod, "__version__", None) or (mod.version() if hasattr(mod, "version") else None)
        if got != want:
            sys.exit(f"gen_kelvin_held_oracle: {name} {got}, pinned {want}")


require_env()
import mpmath  # noqa: E402
import gmpy2  # noqa: E402
from mpmath import mp, mpf, mpc, exp, sin, cos, sinh, cosh, asin, asinh, pi, log, quad, fabs, arg  # noqa: E402

EMAX = (1 << 62) - 1


def spec(m, e):
    # exact: mpf(int) rounds to the working precision (53 bits by default), which turned 2^61 - 1 into 2^61
    mp.prec = max(mp.prec, abs(int(m)).bit_length() + 8)
    return mpmath.ldexp(mpf(int(m)), int(e))


def saddle_integral(kind, n, x, prec, deg):
    mp.prec = prec
    n = mpf(n)
    w = x / n * exp(mpc(0, 1) * pi / 4)
    if kind == "I":
        t0 = asin(mpc(0, -1) / w)
        g0 = w * cos(t0) - mpc(0, 1) * t0
        dg = lambda d: -2 * w * sin(t0 + d / 2) * sin(d / 2) - mpc(0, 1) * d  # noqa: E731
        g2 = -w * cos(t0)
        pref = 1 / (2 * pi)
    else:
        t0 = asinh(1 / w)
        g0 = t0 - w * cosh(t0)
        dg = lambda d: d - 2 * w * sinh(t0 + d / 2) * sinh(d / 2)  # noqa: E731
        g2 = -w * cosh(t0)
        pref = mpf(1) / 2
    a = (pi - arg(g2)) / 2
    if cos(a) < 0:
        a += pi
    h = exp(mpc(0, 1) * a) / mp.sqrt(n * fabs(g2))
    s = quad(lambda u: exp(n * dg(u * h)), [-48, -12, -4, 0, 4, 12, 48], maxdegree=deg)
    v = pref * h * s
    ph = mpf(n) * pi / 2 * (1 if kind == "I" else -1)
    lm = n * g0.real + log(fabs(v))
    th = n * g0.imag + arg(v) + ph
    return lm, cos(th), sin(th)  # value = e^lm (cos th + i sin th)


def round_p(lm, c, p, mode="ToEven"):
    """p-bit rounding of e^lm * c (c real, |c| <= 1) in ToEven or Down."""
    if c == 0:
        return (False, 0, 0, None)
    neg = c < 0
    l2 = (lm + log(fabs(c))) / log(2)
    if l2 >= EMAX:
        return (neg, "Inf", 0, float(l2))
    if l2 < -EMAX - p:
        return (neg, 0, 0, float(l2))
    e = int(mp.floor(l2)) - (p - 1)
    t = exp(lm + log(fabs(c)) - e * log(2))
    if mode == "ToEven":
        m = int(mp.nint(t))
    else:  # Down: toward -inf
        m = int(mp.ceil(t)) if neg else int(mp.floor(t))
    if m >= 1 << p:
        m >>= 1
        e += 1
    while m and m % 2 == 0:
        m //= 2
        e += 1
    return (neg, m, e, float(l2))


def quad_pair(kind, n, x, plist, mode="ToEven"):
    """{p: ((first), (second))} for (ber, bei) or (ker, kei); None for a p whose two passes disagree."""
    n = abs(int(n))
    P = max(plist) + 128 + 2 * max(n.bit_length(), int(mp.floor(mp.log(fabs(x) + 1, 2))) + 1) + 64
    k = "I" if kind == "ber" else "K"
    r1 = saddle_integral(k, n, x, P, 6)
    r2 = saddle_integral(k, n, x, 2 * P, 8)
    out = {}
    for p in plist:
        mp.prec = 2 * P
        a = [round_p(r1[0], r1[i], p, mode)[:3] for i in (1, 2)]
        b = [round_p(r2[0], r2[i], p, mode) for i in (1, 2)]
        out[p] = (b[0], b[1]) if [t[:3] for t in b] == a else None
    return out


def series_pair(nu, x, p):
    if nu % 8 or x != int(x):
        raise ValueError("series: integer x and nu = 0 mod 8 only")
    X = gmpy2.mpz(int(x)) ** 2 // 4
    F = 256
    while True:
        a = gmpy2.mpz(1) << F
        re_ = im_ = gmpy2.mpz(0)
        k = 0
        amax = a
        peak = False
        while True:
            q = k & 3
            if q == 0:
                re_ += a
            elif q == 1:
                im_ += a
            elif q == 2:
                re_ -= a
            else:
                im_ -= a
            den = (k + 1) * (nu + k + 1)
            if X * 2 <= den:
                peak = True
            if peak and a == 0:
                break
            a = a * X // den
            k += 1
            amax = max(amax, a)
        bnd = gmpy2.mpz(k) ** 2 * (amax + (gmpy2.mpz(1) << F))
        if all(v != 0 and gmpy2.bit_length(abs(v)) - gmpy2.bit_length(bnd >> F) > p + 26 for v in (re_, im_)):
            break
        F = 2 * F + max(0, gmpy2.bit_length(amax) - gmpy2.bit_length(min(abs(re_), abs(im_)) or 1))
    mp.prec = p + 192
    lp = nu * log(mpf(int(x)) / 2) - mpmath.loggamma(nu + 1) - F * log(2)
    res = []
    for v in (re_, im_):
        mp.prec = gmpy2.bit_length(abs(v)) + 64
        val = mpf(int(v))
        mp.prec = p + 192
        res.append(round_p(lp + log(fabs(val)), 1 if val > 0 else -1, p))
    return res


def wronskian(p, lines):
    vals = {}
    for line in lines:
        f = line.split()
        if len(f) == 5 and f[2] in ("true", "false"):
            v = mpmath.ldexp(mpf(int(f[3], 16)), int(f[4]))
            vals[(f[0], f[1])] = -v if f[2] == "true" else v
        elif len(f) >= 3:
            vals[(f[0], f[1])] = None
    if any(v is None for v in vals.values()) or len(vals) != 8:
        return "NOT CHECKABLE (a value is non-finite or missing)"
    return vals


def cmd_wronskian(p, x_m, x_e, lines):
    mp.prec = 256
    vals = wronskian(p, lines)
    if isinstance(vals, str):
        return vals
    B = lambda t: mpc(vals[("ber", t)], vals[("bei", t)])  # noqa: E731
    K = lambda t: mpc(vals[("ker", t)], vals[("kei", t)])  # noqa: E731
    x = spec(x_m, x_e)
    lhs = mpc(0, 1) * (B("nu") * K("nu1") - B("nu1") * K("nu"))
    S = fabs(B("nu") * K("nu1")) + fabs(B("nu1") * K("nu"))
    res = fabs(lhs - exp(mpc(0, -1) * pi / 4) / x)
    ok = res <= mpmath.ldexp(S, 4 - p)
    return f"{'PASS' if ok else 'FAIL'} log2(residual*x)={float(log(res * x, 2)) if res else float('-inf'):.1f} cancel={float(log(S * x, 2)):.1f}"


def cmd_enum(raw):
    pat = re.compile(r"(\w+) nu=(\S+) x=(\S+) p=(\d+) new=(.*) old=(.*) oracle=(.*) \[(.*)\] (\S+) (\S+)$")
    cells = {}
    for line in open(raw):
        m = pat.match(line.strip())
        if not m:
            continue
        fn, nu, x, p, new, old, orc, src, st, chg = m.groups()
        if st == "NO-ORACLE" and chg == "CHANGED":
            cells.setdefault((fn, nu, x), {})[int(p)] = new
    for (fn, nu, x), news in sorted(cells.items()):
        nm, ne = map(int, nu.split(","))
        xm, xe = map(int, x.split(","))
        n = nm * 2 ** ne
        if ne < 0 or n != int(n):
            print(f"{fn} nu={nu} x={x}: SKIP (non-integer order)")
            continue
        kind = "ber" if fn in ("ber", "bei") else "ker"
        q = quad_pair(kind, int(n), spec(xm, xe), sorted(news))
        idx = 0 if fn in ("ber", "ker") else 1
        agree = 0
        bad = []
        for p, new in sorted(news.items()):
            r = q[p]
            if r is None:
                bad.append(f"p={p} UNSTABLE")
                continue
            t = r[idx]
            want = f"({t[0]}, {repr(t[1]) if t[1] == 'Inf' else t[1]}, {t[2]})"
            if want == new:
                agree += 1
            else:
                bad.append(f"p={p} quad={want} new={new}")
        print(f"{fn} nu={nu} x={x}: {agree}/{len(news)} AGREE" + ("; " + "; ".join(bad) if bad else ""), flush=True)


def main(argv):
    if not argv:
        sys.exit(__doc__)
    c = argv[0]
    if c == "quad":
        kind, nm, ne, xm, xe, pl, mode = argv[1:8]
        plist = [int(t) for t in pl.split(",")]
        n = int(nm) * 2 ** int(ne)
        for p, r in sorted(quad_pair(kind, n, spec(xm, xe), plist, mode).items()):
            print(f"p={p} {mode} " + ("UNSTABLE" if r is None else f"{r[0]} {r[1]}"))
    elif c == "series":
        nm, ne, xm, xe, p = argv[1:6]
        print(series_pair(int(nm) * 2 ** int(ne), int(xm) * 2 ** int(xe), int(p)))
    elif c == "wronskian":
        p, xm, xe = argv[1:4]
        print(cmd_wronskian(int(p), xm, xe, sys.stdin.read().split("\n")))
    elif c == "enum":
        cmd_enum(argv[1])
    else:
        sys.exit(__doc__)


if __name__ == "__main__":
    main(sys.argv[1:])
