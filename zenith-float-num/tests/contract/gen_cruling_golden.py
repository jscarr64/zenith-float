#!/usr/bin/env python3
"""Reference values for tests/mpfr/audit_cruling_mpfr.rs (audit c-ruling bin R2/R2b pins and R4 finite parts,
main 6ce6c1ea; rulings of 2026-12-06).

Each value is the limit on the side that the signed zero selects:
  R2   c.ei(x +- 0i), x < 0:    (Ei(x), +-pi)                    Ei of the real x (mpmath.ei), cut side from the sign.
  R2   c.li(x +- 0i), 0<x<1:    (li(x), +-pi)                    li(z) = Ei(log z), log x < 0 on the Ei cut; li(x) is
                                                                 the real principal value (mpmath.li).
  R2b  c.elliptic_f(x | m), c.elliptic_e(x | m) at x = -2 -+ 0i: Carlson's forms (the library's definition,
                                                                 DLMF 19.25.5 / 19.25.7)
           F = x R_F(1-x^2, 1-m x^2, 1),  E = F - (m/3) x^3 R_D(1-x^2, 1-m x^2, 1),
       at x = -2 -+ i*2^-(w-40) with w the working precision (the side limit; the two working precisions below
       must agree on the round-to-odd image, so the perturbation is far below the reference's last bit).
  R2b  c.elliptic_e_complete(m), c.elliptic_pi_complete(0, m) = K(m) at m = 10 + 0i / 2 + 0i: R_F, R_D at
       m + i*2^-(w-40).
  R4   (pending Cassie; R4-cases.md rows 5b, 5c) the finite part of Pi(n | 1 +- 0i) along the real axis from the
       left: c(n) = -sqrt(n) artanh(sqrt(n)) / (1 - n), with n = N +- i*2^-(w-40) for real N > 1 (row 5b, imaginary
       part = +-sqrt(N) pi / (2 (N - 1))) and n = 1 + i (row 5c, real part).
Each value is computed at two working precisions (p+300 and p+600 bits). A part is written only when both give the
same round-to-odd value at q = p+100 bits AND bits q+1..q+40 are not all equal (at least 2^-(q+40) relative away
from a q-bit point). A q-bit round-to-odd value rounds to any p <= q-2 bits like the true value in every mode; the
Rust side does that rounding with MPFR (tests/mpfr/shifted.rs, ref_sum).

Output columns: id, func, p, args (space separated complex operands `re,im`, each `[-]<hex>p<e>` = hex * 2^e, or
`0` / `-0`), part (`re` | `im`), sign (+|-), mantissa hex (q bits, odd), exponent e (value = sign * mantissa * 2^e).
Oracle env (pinned, read-only): ~/team-env/oracle-2026-10-30 = Python 3.12.14, mpmath 1.3.0, gmpy2 2.3.2.
Run (from this directory, under poprun; never a bare python3):
  ~/pop-logs/bin/poprun --agent NAME --job cruling-golden -- sh -c 'PYTHONDONTWRITEBYTECODE=1 \
      ~/team-env/oracle-2026-10-30/bin/python3 gen_cruling_golden.py > cruling_golden.tsv'
"""
import mpmath
from mpmath import mp, mpf, mpc

MARGIN = 40
PRECS = (53, 64, 128, 256)


class Unstable(Exception):
    pass


def rto(v, q):
    """(sign, odd q-bit mantissa, exponent) and the guard check, from a nonzero mpf."""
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
    return ("-" if s else "+", top | 1, exp + drop)


def tiny():
    return mpmath.ldexp(1, -(mp.prec - 40))


def side(re, im_sign):
    """re + i*(+-tiny)."""
    return mpc(re, im_sign * tiny())


def carlson_fe(x, m, which):
    a = 1 - x * x
    b = 1 - m * x * x
    f = x * mpmath.elliprf(a, b, 1)
    if which == "f":
        return f
    return f - m / 3 * x ** 3 * mpmath.elliprd(a, b, 1)


def complete(m, which):
    k = mpmath.elliprf(0, 1 - m, 1)
    if which == "k":
        return k
    return k - m / 3 * mpmath.elliprd(0, 1 - m, 1)


def c_of(n):
    r = mpmath.sqrt(n)
    return -r * mpmath.atanh(r) / (1 - n)


HALF_I = "1p-1,1p-1"
# (id, func, args, value(): mpc at the current working precision, parts to emit)
CASES = []
for s, z in ((1, "0"), (-1, "-0")):
    sfx = "p" if s > 0 else "m"
    for x, t in (("-1/2", "-1p-1"), ("-1", "-1p0"), ("-2", "-1p1"), ("-5/2", "-5p-1"), ("-76", "-13p2")):
        CASES.append((f"r2-ei-{t}-{sfx}", "c.ei", [f"{t},{z}"],
                      (lambda x=x, s=s: mpc(mpmath.ei(mpf(mpmath.fraction(*map(int, x.split("/"))) if "/" in x else x)), s * mpmath.pi)),
                      ("re", "im")))
    for x, t in (("1/2", "1p-1"), ("2^-60", "1p-60")):
        CASES.append((f"r2-li-{t}-{sfx}", "c.li", [f"{t},{z}"],
                      (lambda x=x, s=s: mpc(mpmath.li(mpf(1) / 2 if x == "1/2" else mpmath.ldexp(1, -60)), s * mpmath.pi)),
                      ("re", "im")))
    # x = -2 -+ 0i (the audit rows are the -0 side; the +0 side pins the conjugate cut side)
    xs = -s
    for m_tok, m_val in (("0,0", lambda: mpc(0)), ("1p0,0", lambda: mpc(1)), ("-1p0,0", lambda: mpc(-1)),
                         (HALF_I, lambda: mpc(mpf(1) / 2, mpf(1) / 2))):
        # M6c (Cassie, adopted 2026-12-07): at m = 1 + 0i and x = -2 +0i the two cuts lean opposite ways (no limit),
        # zf refuses; that combination is pinned as a refusal in tests/audit_cruling_r4.rs, not as a value.
        if m_tok == "1p0,0" and xs > 0:
            continue
        CASES.append((f"r2b-f-{m_tok}-{sfx}", "c.elliptic_f", [f"-1p1,{'-0' if xs < 0 else '0'}", m_tok],
                      (lambda m_val=m_val, xs=xs: carlson_fe(side(-2, xs), m_val(), "f")), ("re", "im")))
        if m_tok != "1p0,0":
            CASES.append((f"r2b-e-{m_tok}-{sfx}", "c.elliptic_e", [f"-1p1,{'-0' if xs < 0 else '0'}", m_tok],
                          (lambda m_val=m_val, xs=xs: carlson_fe(side(-2, xs), m_val(), "e")), ("re", "im")))
    CASES.append((f"r2b-ec-10-{sfx}", "c.elliptic_e_complete", [f"5p1,{z}"],
                  (lambda s=s: complete(side(10, s), "e")), ("re", "im")))
    CASES.append((f"r2b-pic-0-2-{sfx}", "c.elliptic_pi_complete", ["0,0", f"1p1,{z}"],
                  (lambda s=s: complete(side(2, s), "k")), ("re", "im")))
    # R4 row 5b (pending Cassie): Pi(N +- 0i | 1 + 0i), imaginary part of the finite limit.
    for nn, t in ((2, "1p1"), (3, "3p0"), (mpf(9) / 4, "9p-2")):
        CASES.append((f"r4-5b-{t}-{sfx}", "c.elliptic_pi_complete", [f"{t},{z}", "1p0,0"],
                      (lambda nn=nn, s=s: c_of(side(nn, s))), ("im",)))
# R4 row 5c (pending Cassie): Pi(1 + i | 1 + 0i), real part of the finite limit.
CASES.append(("r4-5c-1+i", "c.elliptic_pi_complete", ["1p0,1p0", "1p0,0"], (lambda: c_of(mpc(1, 1))), ("re",)))
CASES.append(("r4-5c-1-i", "c.elliptic_pi_complete", ["1p0,-1p0", "1p0,0"], (lambda: c_of(mpc(1, -1))), ("re",)))


def stable(f, p, part):
    q = p + 100
    out = []
    for extra in (300, 600):
        with mp.workprec(p + extra):
            v = f()
            out.append(rto(v.real if part == "re" else v.imag, q))
    if out[0] != out[1]:
        raise Unstable("precisions disagree")
    return out[0]


def self_check():
    with mp.workprec(200):
        # F(x|0) = asin x, F(x|1) = atanh x, on the -0 side (CPython cmath: asin(-2-0j) = -pi/2 - 1.3169578969j)
        x = side(-2, -1)
        if abs(carlson_fe(x, mpc(0), "f") - mpmath.asin(x)) > mpmath.ldexp(1, -150):
            raise SystemExit("self-check F(x|0) failed")
        if abs(carlson_fe(x, mpc(1), "f") - mpmath.atanh(x)) > mpmath.ldexp(1, -150):
            raise SystemExit("self-check F(x|1) failed")
        if abs(mpmath.asin(x) - mpc(-mpmath.pi / 2, -mpmath.acosh(2))) > mpmath.ldexp(1, -150):
            raise SystemExit("self-check asin side failed")
        # Ei(x + i0) - Ei(x - i0) = 2 pi i on the cut
        if abs(mpmath.ei(mpc(-2, mpmath.ldexp(1, -180))).imag - mpmath.pi) > mpmath.ldexp(1, -150):
            raise SystemExit("self-check Ei side failed")


def main():
    self_check()
    print("# id\tfunc\tp\targs\tpart\tsign\tmant\texp  (gen_cruling_golden.py; see its docstring)")
    for cid, func, args, f, parts in CASES:
        for p in PRECS:
            for part in parts:
                s, m, e = stable(f, p, part)
                print("\t".join([cid, func, str(p), " ".join(args), part, s, format(m, "x"), str(e)]))


if __name__ == "__main__":
    main()
