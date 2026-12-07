#!/usr/bin/env python3
"""Reference values for tests/mpfr/audit_g1g5_mpfr.rs (audit WRONG groups G1-G3 at main 6ce6c1ea).

Kelvin functions and Ai' are not in MPFR, so their exact values come from mpmath:
  G1  ber_nu / bei_nu at x < 0: mpmath.ber / mpmath.bei called directly at the negative argument (mpmath evaluates
      J_nu(x e^{3 pi i/4}) there, independent of the reflection rule; the imaginary part must be rounding noise).
  G2  ai_prime / ai for large x > 0: DLMF 9.7.5 / 9.7.6, summed until the next term is below the working precision.
      For real x > 0 the remainder is bounded by the first neglected term (DLMF 9.7(iv)).
  G3  ber / bei near and past overflow: the large-x expansion
      ber_nu(x) + i bei_nu(x) ~ e^{x/sqrt2}/sqrt(2 pi x) sum_k (-1)^k a_k(nu) x^-k e^{i(x/sqrt2 + (nu/2 - 1/8 - k/4) pi)},
      a_k(nu) = prod_{j=1..k} (4nu^2 - (2j-1)^2) / (k! 8^k) (DLMF 10.17.1, 10.67.1; the e^{-x/sqrt2} part is below every
      precision used), summed the same way. The series is checked against mpmath at a moderate x on every run.
Each value is computed at two working precisions (p+200 and p+400 bits). A row is written only when both give
the same round-to-odd value at q = p+100 bits AND bits q+1..q+40 of the first value are not all equal, i.e. the
value is at least 2^-(q+40) (relative) away from a q-bit point. A q-bit round-to-odd value rounds to any p <= q-2 bits
exactly like the true value, in every rounding mode, and the Rust side does that last rounding with MPFR in the
zenith range (tests/mpfr/shifted.rs, ref_sum).
A value whose magnitude is certainly beyond the zenith range (more than 8 places above 2^EXPONENT_MAX or below
2^(EXPONENT_MIN-s), s = p rounded up to the word, the width `None` rounds at) is written as `far` with its sign only; shifted.rs rounds such a value by a stand-in.

Output columns: id, func, p, args (space separated, `[-]<hex>p<e>` = hex * 2^e), kind (`val` | `far`), sign (+|-),
mantissa hex (q bits, odd), exponent e (value = sign * mantissa * 2^e). Read-only use of mpmath/gmpy2; no network.
Oracle env (pinned, read-only): ~/team-env/oracle-2026-10-30 = Python 3.12.14, mpmath 1.3.0, gmpy2 2.3.2.
Run (from this directory, under poprun so the job is logged and memory-capped; never a bare python3):
  ~/pop-logs/bin/poprun --agent NAME --job g1g5-golden -- sh -c 'PYTHONDONTWRITEBYTECODE=1 \
      ~/team-env/oracle-2026-10-30/bin/python3 gen_g1g5_golden.py g1g5_rows.tsv > g1g5_golden.tsv'
where g1g5_rows.tsv holds the audit rows (id, group, func, p, mode, args).
"""
import sys
import mpmath
from mpmath import mp, mpf

EMAX = (1 << 62) - 1
EMIN = -EMAX
MARGIN = 40


class Unstable(Exception):
    pass


def tok(m, e, neg=False):
    """`[-]<hex>p<e>` for m * 2^e (m > 0 integer)."""
    while m and m % 2 == 0:
        m //= 2
        e += 1
    return ("-" if neg else "") + format(m, "x") + "p" + str(e)


def parse(t):
    neg = t.startswith("-")
    b = t[1:] if neg else t
    if b.startswith("minpos:") or b.startswith("minnorm:") or b in ("nan", "inf", "0"):
        raise ValueError("special token " + t)
    h, e = b.split("p")
    return neg, int(h, 16), int(e)


def to_mpf(neg, m, e):
    """m * 2^e exactly (whatever the current working precision)."""
    with mp.workprec(max(m.bit_length(), 1) + 8):
        v = mpmath.ldexp(mpf(m), e)
    return -v if neg else v


def rto(v, q):
    """(sign, odd q-bit mantissa, exponent) and the guard check, from an mpf."""
    if v == 0:
        raise Unstable("zero")
    s, man, exp, bc = v._mpf_
    man = int(man)
    if bc <= q + MARGIN:
        raise Unstable("short mantissa (value too close to a q-bit point)")
    drop = bc - q
    top = man >> drop
    rest = man & ((1 << drop) - 1)
    guard = rest >> (drop - MARGIN)
    if guard == 0 or guard == (1 << MARGIN) - 1:
        raise Unstable("within 2^-(q+40) of a q-bit point")
    top |= 1
    return ("-" if s else "+", top, exp + drop)


def stable(f, p):
    q = p + 100
    out = []
    # 300 extra bits: the g3cancel rows lose about 61 (phase of x ~ 2^62) + 63 (cancellation) bits.
    for extra in (300, 600):
        with mp.workprec(p + extra):
            out.append(rto(f(), q))
    if out[0] != out[1]:
        raise Unstable("precisions disagree")
    return out[0]


# ---- G2: Airy for large x > 0 -----------------------------------------------------------------------------------
def airy_series(x, deriv):
    """Ai(x) (deriv=0) or Ai'(x) (deriv=1) from DLMF 9.7.5 / 9.7.6."""
    zeta = 2 * x * mpmath.sqrt(x) / 3
    eps = mpmath.ldexp(1, -mp.prec - 8)
    u = mpf(1)
    s = mpf(1)
    k = 0
    while True:
        k += 1
        u = u * (6 * k - 5) * (6 * k - 3) * (6 * k - 1) / ((2 * k - 1) * 216 * k)
        c = u if deriv == 0 else -u * (6 * k + 1) / (6 * k - 1)
        term = (-1) ** k * c / zeta ** k
        if abs(term) < eps:
            break
        if k > 4 * mp.prec:
            raise Unstable("airy series did not settle")
        s += term
    pre = mpmath.exp(-zeta) / (2 * mpmath.sqrt(mpmath.pi))
    if deriv == 0:
        return pre / mpmath.root(x, 4) * s
    return -pre * mpmath.root(x, 4) * s


def airy_log2_upper(x, deriv):
    """An upper bound of log2 |Ai(x)| or |Ai'(x)| for x >= 1 (|series| <= 2)."""
    with mp.workprec(64):
        zeta = 2 * x * mpmath.sqrt(x) / 3
        l = -zeta / mpmath.ln(2) + (mpmath.log(x, 2) / 4 if deriv else 0) + 1
        return l + 1


# ---- G3: Kelvin ber/bei for large x > 0 -------------------------------------------------------------------------
def kelvin_series(x, nu, which):
    """ber_nu(x) / bei_nu(x) from DLMF 10.67.1, x > 0."""
    xi = x / mpmath.sqrt(2)
    eps = mpmath.ldexp(1, -mp.prec - 8)
    a = mpf(1)
    s = mpf(0)
    k = 0
    while True:
        ang = xi + (mpf(nu) / 2 - mpf(1) / 8 - mpf(k) / 4) * mpmath.pi
        term = (-1) ** k * a / x ** k * (mpmath.cos(ang) if which == "ber" else mpmath.sin(ang))
        s += term
        k += 1
        a = a * (4 * nu * nu - (2 * k - 1) ** 2) / (k * 8)
        if abs(a / x ** k) < eps:
            break
        if k > 4 * mp.prec:
            raise Unstable("kelvin series did not settle")
    return mpmath.exp(xi) / mpmath.sqrt(2 * mpmath.pi * x) * s


def kelvin_far(x, which):
    """`far` sign when |ber/bei(x)| > 2^(EMAX+8) certainly, else None (x > 0, nu = 0)."""
    with mp.workprec(64):
        lo = x / mpmath.sqrt(2) / mpmath.ln(2) - mpmath.log(2 * mpmath.pi * x, 2) / 2 - 17
    if lo <= EMAX + 8:
        return None
    lx = int(mpmath.floor(mpmath.log(x, 2))) + 1
    with mp.workprec(lx + 200):
        ang = x / mpmath.sqrt(2) - mpmath.pi / 8
        t = mpmath.cos(ang) if which == "ber" else mpmath.sin(ang)
    if abs(t) <= mpmath.ldexp(1, -16):
        raise Unstable("phase factor below 2^-16")
    return "+" if t > 0 else "-"


def self_check():
    with mp.workprec(300):
        for x in (mpf(30), mpf(45)):
            for d in (0, 1):
                ref = mpmath.airyai(x, derivative=d)
                if abs(airy_series(x, d) / ref - 1) > mpmath.ldexp(1, -150):
                    raise SystemExit("airy series self-check failed")
        for w, f in (("ber", mpmath.ber), ("bei", mpmath.bei)):
            for nu in (0, 1):
                x = mpf(160)
                ref = f(nu, x)
                if abs(kelvin_series(x, nu, w) - ref) > abs(mpmath.exp(x / mpmath.sqrt(2))) * mpmath.ldexp(1, -120):
                    raise SystemExit("kelvin series self-check failed")
        for nu in (1, -3, 2):
            for f in (mpmath.ber, mpmath.bei):
                if abs(f(nu, -2) - (-1) ** nu * f(nu, 2)) > mpmath.ldexp(1, -250):
                    raise SystemExit("mpmath reflection self-check failed")


def emit(rows, cid, func, p, args, res):
    if res[0] == "far":
        rows.append("\t".join([cid, func, str(p), " ".join(args), "far", res[1], "-", "-"]))
    else:
        s, m, e = res
        rows.append("\t".join([cid, func, str(p), " ".join(args), "val", s, format(m, "x"), str(e)]))


def real_of(v):
    """mpmath returns an mpc at x < 0; its imaginary part must be rounding noise."""
    if isinstance(v, mpmath.mpc):
        if abs(v.imag) > abs(v.real) * mpmath.ldexp(1, -mp.prec + 32):
            raise Unstable("imaginary part not negligible")
        return v.real
    return v


def g1(func, x, nu, p):
    f = mpmath.ber if func.endswith("ber_nu") else mpmath.bei
    return stable(lambda: real_of(f(nu, to_mpf(*parse(x)))), p)


def g2(func, x, p):
    d = 1 if func.endswith("ai_prime") else 0
    neg, m, e = parse(x)
    xv = to_mpf(neg, m, e)
    # `far` against the storage width (p rounded up to the word): `None` rounds there, so a value between
    # 2^(EMIN-storage-8) and 2^(EMIN-p-8) needs its digits (PR #58 fix pass).
    storage = -(-p // 64) * 64
    if airy_log2_upper(xv, d) < EMIN - storage - 8:
        return ("far", "-" if d else "+")
    return stable(lambda: airy_series(to_mpf(neg, m, e), d), p)


def g3nu(func, x, nu_tok, p):
    """ber_nu / bei_nu in the large-x window from the expansion (any real nu)."""
    which = "ber" if "ber" in func else "bei"
    neg, m, e = parse(x)
    nn, nm, ne = parse(nu_tok)
    return stable(lambda: kelvin_series(to_mpf(False, m, e), to_mpf(nn, nm, ne), which), p)


def g3(func, x, p):
    which = "ber" if func.endswith("ber") else "bei"
    neg, m, e = parse(x)
    xv = to_mpf(False, m, e)
    far = kelvin_far(xv, which)
    if far:
        return ("far", far)
    return stable(lambda: kelvin_series(to_mpf(False, m, e), 0, which), p)


def main():
    self_check()
    out = []
    skipped = []
    seen = set()

    def add(cid, func, p, args, fn):
        key = (func, p, tuple(args))
        if key in seen:
            return
        seen.add(key)
        try:
            emit(out, cid, func, p, args, fn())
        except Unstable as ex:
            skipped.append(f"{cid} {func} p={p} {' '.join(args)}: {ex}")

    # audit rows (one reference per (func, p, args); the Rust side rounds it in every mode)
    for line in open(sys.argv[1]):
        cid, grp, func, p, mode, args = line.rstrip("\n").split("\t")
        p = int(p)
        a = args.split(" ")
        if grp == "G1":
            add(cid, func, p, a, lambda: g1(func, a[0], int(to_mpf(*parse(a[1]))), p))
        elif grp == "G2":
            add(cid, func, p, a, lambda: g2(func, a[0], p))
        elif grp == "G3":
            add(cid, func, p, a, lambda: g3(func, a[0], p))

    tiers = [1, 2, 8, 31, 32, 33, 53, 63, 64, 65, 113, 127, 128, 129, 256]
    # G1 grid: x < 0, integer nu, both functions
    xs = [tok(1, 1, True), tok(1, -3, True), tok(1, 4, True), tok(3, 0, True), tok(3, 4, True)]
    for p in tiers:
        for x in xs:
            for nu in (1, -1, 3, -3, 0, 2, -2):
                for f in ("ber_nu", "bei_nu"):
                    add("g1grid", f, p, [x, tok(abs(nu), 0, nu < 0)] if nu else [x, "0"],
                        lambda: g1(f, x, nu, p))
    for p in (1024, 2048, 4096, 8192):
        for nu in (1, -3):
            for f in ("ber_nu", "bei_nu"):
                add("g1hi", f, p, [tok(1, 1, True), tok(abs(nu), 0, nu < 0)], lambda: g1(f, tok(1, 1, True), nu, p))
    for f in ("ber_nu", "bei_nu"):
        add("g1nu101", f, 64, [tok(1, 1, True), tok(101, 0)], lambda: g1(f, tok(1, 1, True), 101, 64))

    # G2 grid: the onset of underflow, the NaN window (EXTRA-2) and the new shortcut threshold
    onset = [0xa5833b1a02ee913f, 0xa5833b1a02ee9143, 0xa5833b1a02ee91ae, 0xa5833b1a02ee91b1,
             0xa5833b1a02ee929a, 0xa5833b1a02f00000]
    pts = [tok(m, -22) for m in onset]
    with mp.workprec(80):
        for ex in ("41.5", "41.75", "42", "42.25", "42.375"):
            v = mpmath.power(2, mpf(ex))
            m, e = mpmath.frexp(v)
            pts.append(tok(int(mpmath.floor(mpmath.ldexp(m, 64))), e - 64))
    for p in (1, 2, 8, 32, 53, 64, 65, 113, 128, 256, 2048):
        with mp.workprec(128):
            zt = (EMAX + p + 17) * mpmath.ln(2)
            xt = mpmath.power(3 * zt / 2, mpf(2) / 3)
            m, e = mpmath.frexp(xt)
            mm = int(mpmath.floor(mpmath.ldexp(m, 64)))
        # p-dependent underflow onset: x where log2|Ai'| ~ EMIN - p (root of the leading term)
        with mp.workprec(256):
            def lg(x):
                return -2 * x * mpmath.sqrt(x) / 3 / mpmath.ln(2) + mpmath.log(x, 2) / 4 - mpmath.log(2 * mpmath.sqrt(mpmath.pi), 2)
            xs_p = []
            for tgt in (EMIN + 1, EMIN - p // 2, EMIN - p, EMIN - p - 1):
                r = mpmath.findroot(lambda x: lg(x) - tgt, mpmath.power(1.5 * (-tgt) * mpmath.ln(2), mpf(2) / 3))
                m2, e2 = mpmath.frexp(r)
                xs_p.append(tok(int(mpmath.floor(mpmath.ldexp(m2, 64))), e2 - 64))
        for x in pts + xs_p + [tok(mm - 1, e - 64), tok(mm + 2, e - 64), tok(mm + (1 << 40), e - 64)]:
            for f in ("ai_prime", "ai"):
                add("g2grid", "r." + f, p, [x], lambda: g2("r." + f, x, p))

    # G3 grid: the overflow window (EXTRA-1); T = 0xfaf2329bd5c8356d * 2^-2
    T = 0xfaf2329bd5c8356d
    for p in (1, 2, 8, 32, 53, 64, 65, 113, 128, 256, 2048):
        for j in list(range(-2, 31)) + [40, 60, 100]:
            for f in ("ber", "bei"):
                x = tok(T + 8 * j, -2)
                add("g3grid", "r.kelvin_" + f, p, [x], lambda: g3("r.kelvin_" + f, x, p))
        for f in ("ber", "bei"):
            for x in (tok(1, 61), tok(3, 60), tok(0xf000000000000001, -2)):
                add("g3low", "r.kelvin_" + f, p, [x], lambda: g3("r.kelvin_" + f, x, p))
        for f in ("ber", "bei"):
            x = tok(T + 64, -2, True)
            add("g3neg", "r.kelvin_" + f, p, [x], lambda: g3("r.kelvin_" + f, x, p))

    # EXTRA-1 window: nu != 0 (integer, half-integer where the series ends, and the largest served exponent),
    # cancellation points (x with 128 bits next to a zero of cos / sin of the phase) and p = 2^16.
    xw = tok(T + 64, -2)
    for p in (1, 53, 64, 113, 256, 2048):
        for nu_tok in ("1p0", "-3p0", "1p-1", "3p26"):
            for f in ("ber_nu", "bei_nu"):
                add("g3nu", f, p, [xw, nu_tok], lambda: g3nu(f, xw, nu_tok, p))
    with mp.workprec(400):
        k0 = int(mpmath.floor(mpmath.ldexp(mpf(T + 16), -2) / (mpmath.sqrt(2) * mpmath.pi)))
        cancel = []
        for shift in (mpf(1) / 2, mpf(0)):  # cos zero (ber), sin zero (bei)
            xv = mpmath.sqrt(2) * ((k0 + 1 + shift) * mpmath.pi + mpmath.pi / 8)
            mm, ee = mpmath.frexp(xv)
            cancel.append(tok(int(mpmath.floor(mpmath.ldexp(mm, 128))), ee - 128))
    for p in (1, 53, 64, 113, 256, 2048):
        for x in cancel:
            for f in ("ber", "bei"):
                add("g3cancel", "r.kelvin_" + f, p, [x], lambda: g3("r.kelvin_" + f, x, p))
    add("g3p65536", "r.kelvin_ber", 65536, [xw], lambda: g3("r.kelvin_ber", xw, 65536))
    # PR #58 fix pass (review finding 1): p = 2^16 in [T_old, thr) for bei too (the p-cap boundary), and p = 2^16 + 1
    # below T_old (2^61, 1.5 * 2^61, one 64-bit ulp below T_old), served by the 10.61 path again.
    add("g3p65536", "r.kelvin_bei", 65536, [xw], lambda: g3("r.kelvin_bei", xw, 65536))
    for x in (tok(1, 61), tok(3, 60), tok(T - 1, -2)):
        for f in ("ber", "bei"):
            add("x1p65537", "r.kelvin_" + f, 65537, [x], lambda: g3("r.kelvin_" + f, x, 65537))
    # |nu| at and below the 2^29 cap of the large-x expansion: 2^28, 3 * 2^27, 2^29 - 1 (from 2^29 on: g3nuband below).
    for p in (1, 53, 64, 129):
        for nu_tok in ("1p28", "3p27", tok((1 << 29) - 1, 0)):
            for x in (tok(1, 61), tok(T - 1, -2), xw):
                for f in ("ber_nu", "bei_nu"):
                    add("g3nucap", f, p, [x, nu_tok], lambda: g3nu(f, x, nu_tok, p))
    # |nu| >= 2^29 below T_old (review finding 1, fix-check at fc4b7dc7): served by the 10.61 path wherever its Hankel
    # expansion finishes (up to 2^31 at x = 2^61 and 2^32 one ulp below T_old in the sweep; 3 * 2^30 + 1 included).
    for nu_tok in ("1p29", "-1p29", "1p30", "1p31", "3p30"):
        for x in (tok(1, 61), tok(T - 1, -2)):
            for f in ("ber_nu", "bei_nu"):
                add("g3nuband", f, 64, [x, nu_tok], lambda: g3nu(f, x, nu_tok, 64))
    for f in ("ber_nu", "bei_nu"):
        add("g3nuband", f, 64, [tok(T - 1, -2), "1p32"], lambda: g3nu(f, tok(T - 1, -2), "1p32", 64))
    for f in ("ber_nu", "bei_nu"):
        add("g3nuband", f, 64, [tok(1, 61), tok(3 * 2**30 + 1, 0)], lambda: g3nu(f, tok(1, 61), tok(3 * 2**30 + 1, 0), 64))

    print("# generated by tests/contract/gen_g1g5_golden.py; see its docstring for the columns")
    for r in out:
        print(r)
    for s in skipped:
        print("skipped: " + s, file=sys.stderr)
    print(f"rows {len(out)} skipped {len(skipped)}", file=sys.stderr)


if __name__ == "__main__":
    main()
