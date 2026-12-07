"""R4 M7: F(x|m), E(x|m) at infinite x, m not in {0, 1} (zf principal definitions
F = x R_F(1-x^2, 1-m x^2, 1), E = F - (m/3) x^3 R_D(1-x^2, 1-m x^2, 1)).

Predicted limits (Spence's derivation from Cassie's M7 formula F = u R_F(A, B, +0), x = X u, X -> inf):
  A = -u^2 and B = -m u^2 with the cut side of x's zero; for x = r + i inf, B = m takes the side of
  sign(Im x) sign(r) (r != 0) or m's own zero (r = +-0, zf's finite-x rule);
  E ~ (sqrt B / sqrt A) x + c0 with c0 from the imaginary-modulus transformation (real m only).
Check: the definition itself at X = 1e30 (dps 300, signed zeros modelled by tiny offsets: x's zero 1e-60,
m's zero 1e-100, a zero Re x 1e-200), mpmath elliprf/elliprd, against the predicted values. Writes the golden
table tests/contract/m7_golden.tsv (predicted values at dps 60).
"""
import sys
from mpmath import mp, mpf, mpc, sqrt, ellipk, ellipe, elliprf, elliprd, re, im, nstr, inf

def zs(neg):  # signed zero as text
    return '-0' if neg else '+0'

def pred(mr, mi, mneg, xr, xi):
    """mr, mi: m parts (mi None for real m with zero sign mneg). xr, xi: ('inf', sign) or ('fin', value, zero_neg).
    Returns (F_re, F_im, E_re, E_im) as text tokens: +inf/-inf/+0/-0/NaN or a decimal."""
    mp.dps = 60
    T = mpf(10) ** -80
    real_m = mi is None
    m = mpc(mr, 0) if real_m else mpc(mr, mi)
    one = mpf(1)
    if xr[0] == 'inf' and xi[0] == 'fin':
        case = 1; eps = xr[1]; y = xi[1]; yneg = xi[2] if y == 0 else y < 0
        sig = eps * (-1 if yneg else 1)
        u = mpc(eps, 0)
        A = mpc(-1, -sig * T)
        B = mpc(-mr, -sig * T) if real_m else -m
    elif xi[0] == 'inf' and xr[0] == 'fin':
        case = 2; eps = xi[1]; r = xr[1]; rneg = xr[2] if r == 0 else r < 0
        u = mpc(0, eps)
        A = mpc(1, 0)
        if real_m:
            sb = (eps * (-1 if rneg else 1)) if r != 0 else (-1 if mneg else 1)
            B = mpc(mr, sb * T)
        else:
            B = m
    else:
        case = 3; e1 = xr[1]; e2 = xi[1]
        u = mpc(e1, e2) / sqrt(2)
        A = mpc(0, -e1 * e2)
        B = A * m
        if not real_m and mr == 0:
            # B real; its side is -e1 e2 sign0(Re m)
            B = mpc(re(B), -e1 * e2 * (-1 if mneg else 1) * T)
    Fv = u * elliprf(A, B, 0)
    def fin(v):
        return nstr(v, 50, min_fixed=-10**9, max_fixed=10**9)
    # F
    if real_m and mr > 0:
        xr_neg = (xr[1] < 0) if xr[0] == 'inf' else (xr[2] if xr[1] == 0 else xr[1] < 0)
        xi_neg = (xi[1] < 0) if xi[0] == 'inf' else (xi[2] if xi[1] == 0 else xi[1] < 0)
        k = re(ellipk(1 - mr))
        F = (zs(xr_neg), fin(-k if xi_neg else k))
    elif case == 3 and not real_m and mr == 0 and e1 * e2 * mi < 0:
        # B = e1 e2 Im m < 0 sits on the cut with its side from the sign of the exact zero Re m against the exact
        # diagonal of an IEEE (inf, inf): no limit side follows from the derivation -> refuse (open item for Cassie).
        F = ('NaN', 'NaN')
    else:
        F = (fin(re(Fv)), fin(im(Fv)))
    # E
    c1 = sqrt(B) / sqrt(A)
    D = c1 * u
    def sgn_inf(v):
        return '-inf' if v < 0 else '+inf'
    if not real_m:
        if case == 3 and mr == 0:
            E = ('NaN', 'NaN')
        else:
            E = (sgn_inf(re(D)), sgn_inf(im(D)))
    elif case == 1:
        if mr > 0:
            fv = (one if not yneg else -one) * re(ellipk(1 - mr) - ellipe(1 - mr)) + sqrt(mr) * y
            E = (sgn_inf(eps), fin(fv))
        else:
            fv = eps * (re(ellipe(mr)) - sqrt(-mr) * abs(y))
            E = (fin(fv), sgn_inf(-1 if yneg else 1))
    elif case == 2:
        if mr > 0:
            E = (zs(rneg) if r == 0 else fin(sqrt(mr) * r), sgn_inf(eps))
        else:
            kap = re(ellipk(1 - mr) - ellipe(1 - mr))
            E = (sgn_inf(-sb * eps), fin(sb * sqrt(-mr) * r + eps * kap))
    else:
        E = (sgn_inf(re(D)), sgn_inf(im(D)))
    return F + E

def definition(mr, mi, mneg, xr, xi, X):
    mp.dps = 300
    mz = mpf(10) ** -100
    if mi is None and mr > 0 and xr[0] == 'fin' and xr[1] == 0:
        # x = +-0 + i inf with real m > 0: Re F and Re E are exact zeros for real m (F, E odd and conjugate-symmetric);
        # the sign follows Re x as in C99 casin(+-0 + i inf) = +-0 + i inf (the m = 0 member, R4 row 1). Model m with no
        # zero offset here so the definition shows the sign carried by Re x alone.
        mz = mpf(0)
    m = mpc(mr, (-mz if mneg else mz)) if mi is None else mpc(mr, mi)
    def part(p):
        if p[0] == 'inf':
            return p[1] * X
        v = p[1]
        return v if v != 0 else (-1 if p[2] else 1) * (mpf(10) ** (-60 if p is xi_g[0] else -200))
    xi_g[0] = xi
    if xr[0] == 'inf':
        xre = xr[1] * X
        xim = part(xi) if xi[1] != 0 else (-1 if xi[2] else 1) * mpf(10) ** -60
    else:
        xre = xr[1] if xr[1] != 0 else (-1 if xr[2] else 1) * mpf(10) ** -200
        xim = part(xi)
    if xi[0] == 'inf':
        xim = xi[1] * X
    x = mpc(xre, xim)
    a = 1 - x * x; b = 1 - m * x * x
    rf = elliprf(a, b, 1)
    F = x * rf
    E = F - m / 3 * x ** 3 * elliprd(a, b, 1)
    return F, E

xi_g = [None]

def close(tok, v, scale):
    if tok == 'NaN':
        return True
    if tok in ('+inf', '-inf'):
        return abs(v) > scale and ((v < 0) == (tok == '-inf'))
    if tok in ('+0', '-0'):
        # the definition at finite X carries the zero's sign in a tiny part (O(1/X) or the modelled offsets)
        return abs(v) < 1e-20 and (v == 0 or (v < 0) == (tok == '-0'))
    return abs(v - mpf(tok)) < mpf(10) ** -20

M = [('0.5', None, False), ('0.5', None, True), ('2', None, False), ('2', None, True), ('7.5', None, False),
     ('0.9990234375', None, False), ('-3', None, False), ('-3', None, True), ('-0.25', None, False), ('-0.25', None, True),
     ('1', '1', None), ('1', '-1', None), ('-2', '3', None), ('-2', '-3', None), ('3', '-0.5', None),
     ('0', '0.5', None), ('0', '-0.5', None)]
XS = []
for e in (1, -1):
    for y, zn in ((0, False), (0, True), (1, None), (-1, None), (2.5, None)):
        XS.append((('inf', e), ('fin', mpf(y), zn)))
    for r, zn in ((0, False), (0, True), (1.5, None), (-1.5, None)):
        XS.append((('fin', mpf(r), zn), ('inf', e)))
    for e2 in (1, -1):
        XS.append((('inf', e), ('inf', e2)))

def xtok(p):
    if p[0] == 'inf':
        return '+inf' if p[1] > 0 else '-inf'
    v = p[1]
    if v == 0:
        return zs(p[2])
    return nstr(v, 10)

out = []
fails = 0
for mr, mi, mneg in M:
    for xr, xi in XS:
        P = pred(mpf(mr), None if mi is None else mpf(mi), mneg, xr, xi)
        mtok_im = zs(mneg) if mi is None else mi
        F, E = definition(mpf(mr), None if mi is None else mpf(mi), bool(mneg), xr, xi, mpf(10) ** 30)
        ok = close(P[0], re(F), 1e20) and close(P[1], im(F), 1e20) and close(P[2], re(E), 1e20) and close(P[3], im(E), 1e20)
        # zero tokens: check the sign of the tiny part where the definition carries it
        fails += not ok
        line = '\t'.join([mr, mtok_im, xtok(xr), xtok(xi)] + list(P))
        out.append(line)
        print(('PASS ' if ok else 'FAIL ') + line + ('' if ok else f"   def F={nstr(F, 15)} E={nstr(E, 15)}"))
print('FAILS', fails, 'ROWS', len(out))
if len(sys.argv) > 1:
    with open(sys.argv[1], 'w') as f:
        f.write('# m_re\tm_im\tx_re\tx_im\tF_re\tF_im\tE_re\tE_im  (R4 M7; oracle/r4_m7.py; finite = 50 digits)\n')
        f.write('\n'.join(out) + '\n')
