#!/usr/bin/env python3
"""Independent oracle goldens for the dist kernels (Slices A-B + the eight present kernels).

mpmath at 80 digits, formulas written from the definitions, independent of the Rust
kernels: discrete CDFs are direct PMF sums, and the continuous CDFs are cross-checked
against numerical quadrature of the corresponding mpmath density before a row is emitted.

  python3 scripts/gen_dist_goldens.py > /tmp/dist_cases.rs

Rows are (op, p, x, a, b, reference) with 50 significant digits; `b` is "" for
one-parameter kernels. Paste into zenith-float-num/tests/dist_mpmath.rs CASES.
"""

from mpmath import mp, mpf, exp, sqrt, pi, gamma, gammainc, betainc, beta, factorial, binomial, quad, inf, floor

mp.dps = 80

def normal_pdf(x, mu, s):
    return exp(-(x - mu) ** 2 / (2 * s ** 2)) / (s * sqrt(2 * pi))

def normal_cdf(x, mu, s):
    return mp.ncdf(x, mu, s)

def gamma_pdf(x, a, b):
    return x ** (a - 1) * exp(-x / b) / (b ** a * gamma(a))

def gamma_cdf(x, a, b):
    return gammainc(a, 0, x / b, regularized=True)

def beta_pdf(x, a, b):
    return x ** (a - 1) * (1 - x) ** (b - 1) / beta(a, b)

def beta_cdf(x, a, b):
    return betainc(a, b, 0, x, regularized=True)

def poisson_pmf(k, lam):
    return lam ** k * exp(-lam) / factorial(k)

def poisson_cdf(x, lam):
    return mp.fsum([poisson_pmf(k, lam) for k in range(int(floor(x)) + 1)])

def binomial_pmf(k, n, pr):
    return binomial(n, k) * pr ** k * (1 - pr) ** (n - k)

def binomial_cdf(x, n, pr):
    return mp.fsum([binomial_pmf(k, n, pr) for k in range(int(floor(x)) + 1)])

def chi2_pdf(x, k):
    return x ** (k / 2 - 1) * exp(-x / 2) / (2 ** (k / 2) * gamma(k / 2))

def chi2_cdf(x, k):
    return gammainc(k / 2, 0, x / 2, regularized=True)

def t_pdf(x, nu):
    return gamma((nu + 1) / 2) / (sqrt(nu * pi) * gamma(nu / 2)) * (1 + x ** 2 / nu) ** (-(nu + 1) / 2)

def t_cdf(x, nu):
    xb = nu / (nu + x ** 2)
    ib = betainc(nu / 2, mpf(1) / 2, 0, xb, regularized=True)
    if x > 0:
        return 1 - ib / 2
    if x < 0:
        return ib / 2
    return mpf(1) / 2

def exp_pdf(x, lam):
    return lam * exp(-lam * x)

def exp_cdf(x, lam):
    return 1 - exp(-lam * x)

def uniform_pdf(x, a, b):
    return 1 / (b - a)

def uniform_cdf(x, a, b):
    return (x - a) / (b - a)

def f_pdf(x, d1, d2):
    return sqrt(((d1 * x) ** d1 * d2 ** d2) / (d1 * x + d2) ** (d1 + d2)) / (x * beta(d1 / 2, d2 / 2))

def f_cdf(x, d1, d2):
    return betainc(d1 / 2, d2 / 2, 0, d1 * x / (d1 * x + d2), regularized=True)

OPS = {
    "normal_pdf": normal_pdf, "normal_cdf": normal_cdf,
    "gamma_pdf": gamma_pdf, "gamma_cdf": gamma_cdf,
    "beta_pdf": beta_pdf, "beta_cdf": beta_cdf,
    "poisson_pmf": poisson_pmf, "poisson_cdf": poisson_cdf,
    "binomial_pmf": binomial_pmf, "binomial_cdf": binomial_cdf,
    "chi_squared_pdf": chi2_pdf, "chi_squared_cdf": chi2_cdf,
    "student_t_pdf": t_pdf, "student_t_cdf": t_cdf,
    "exponential_pdf": exp_pdf, "exponential_cdf": exp_cdf,
    "uniform_pdf": uniform_pdf, "uniform_cdf": uniform_cdf,
    "f_pdf": f_pdf, "f_cdf": f_cdf,
}

# CDF rows cross-checked by quadrature of the density over the smaller tail:
# (cdf op, pdf op, support lower, support upper)
QUAD_CHECK = {
    "normal_cdf": ("normal_pdf", -inf, inf), "gamma_cdf": ("gamma_pdf", 0, inf),
    "beta_cdf": ("beta_pdf", 0, 1), "chi_squared_cdf": ("chi_squared_pdf", 0, inf),
    "student_t_cdf": ("student_t_pdf", -inf, inf), "exponential_cdf": ("exponential_pdf", 0, inf),
    "f_cdf": ("f_pdf", 0, inf),
}

CASES = [
    ("normal_pdf", "0", "0", "1"), ("normal_pdf", "1.5", "0", "1"),
    ("normal_pdf", "-2.3", "0.5", "2"), ("normal_pdf", "8", "0", "1"),
    ("normal_pdf", "0.7", "-1", "0.3"),
    ("normal_cdf", "0", "0", "1"), ("normal_cdf", "1.96", "0", "1"),
    ("normal_cdf", "-3.5", "0", "1"), ("normal_cdf", "5", "1", "2"),
    ("normal_cdf", "-8", "0", "1"),
    ("gamma_pdf", "1", "1", "1"), ("gamma_pdf", "2.5", "3", "2"),
    ("gamma_pdf", "0.1", "0.5", "1"), ("gamma_pdf", "10", "5", "0.5"),
    ("gamma_pdf", "0.01", "2", "3"),
    ("gamma_cdf", "1", "1", "1"), ("gamma_cdf", "5", "3", "2"),
    ("gamma_cdf", "0.5", "0.5", "1"), ("gamma_cdf", "20", "5", "1"),
    ("gamma_cdf", "0.01", "2", "1"), ("gamma_cdf", "100", "50", "2"),
    ("beta_pdf", "0.5", "2", "2"), ("beta_pdf", "0.3", "2", "5"),
    ("beta_pdf", "0.9", "0.5", "0.5"), ("beta_pdf", "0.01", "1.5", "3"),
    ("beta_cdf", "0.5", "2", "2"), ("beta_cdf", "0.3", "2", "5"),
    ("beta_cdf", "0.99", "2", "5"), ("beta_cdf", "0.001", "2", "5"),
    ("beta_cdf", "0.7", "0.5", "0.5"),
    ("poisson_pmf", "0", "1", ""), ("poisson_pmf", "2", "1", ""),
    ("poisson_pmf", "5", "3.5", ""), ("poisson_pmf", "20", "10", ""),
    ("poisson_pmf", "0", "0.01", ""),
    ("poisson_cdf", "0", "1", ""), ("poisson_cdf", "2", "1", ""),
    ("poisson_cdf", "5", "3.5", ""), ("poisson_cdf", "20", "10", ""),
    ("poisson_cdf", "2", "20", ""), ("poisson_cdf", "30", "10", ""),
    ("binomial_pmf", "1", "2", "0.5"), ("binomial_pmf", "5", "10", "0.3"),
    ("binomial_pmf", "0", "10", "0.75"), ("binomial_pmf", "50", "100", "0.5"),
    ("binomial_cdf", "1", "2", "0.5"), ("binomial_cdf", "5", "10", "0.3"),
    ("binomial_cdf", "0", "10", "0.75"), ("binomial_cdf", "50", "100", "0.5"),
    ("binomial_cdf", "2", "100", "0.5"), ("binomial_cdf", "98", "100", "0.5"),
    ("chi_squared_pdf", "2", "2", ""), ("chi_squared_pdf", "5", "4", ""),
    ("chi_squared_pdf", "0.5", "1", ""), ("chi_squared_pdf", "20", "10", ""),
    ("chi_squared_cdf", "2", "2", ""), ("chi_squared_cdf", "9.49", "4", ""),
    ("chi_squared_cdf", "0.1", "1", ""), ("chi_squared_cdf", "40", "10", ""),
    ("chi_squared_cdf", "0.01", "5", ""),
    ("student_t_pdf", "0", "1", ""), ("student_t_pdf", "1", "1", ""),
    ("student_t_pdf", "2.5", "5", ""), ("student_t_pdf", "-3", "10", ""),
    ("student_t_pdf", "10", "3", ""),
    ("student_t_cdf", "1", "1", ""), ("student_t_cdf", "2.5", "5", ""),
    ("student_t_cdf", "-2.5", "5", ""), ("student_t_cdf", "-10", "3", ""),
    ("student_t_cdf", "30", "10", ""),
    ("exponential_pdf", "0", "2", ""), ("exponential_pdf", "1", "2", ""),
    ("exponential_pdf", "5", "0.5", ""), ("exponential_pdf", "0.001", "100", ""),
    ("exponential_cdf", "1", "2", ""), ("exponential_cdf", "5", "0.5", ""),
    ("exponential_cdf", "0.001", "1", ""), ("exponential_cdf", "20", "2", ""),
    ("uniform_pdf", "2", "1", "3"), ("uniform_pdf", "1", "1", "3"),
    ("uniform_pdf", "-0.5", "-1", "2"),
    ("uniform_cdf", "2", "1", "3"), ("uniform_cdf", "1.5", "1", "3"),
    ("uniform_cdf", "-0.5", "-1", "2"),
    ("f_pdf", "1", "2", "2"), ("f_pdf", "2.5", "5", "10"),
    ("f_pdf", "0.25", "1", "5"), ("f_pdf", "4", "10", "5"),
    ("f_pdf", "0.0078125", "3", "7"), ("f_pdf", "128", "5", "10"),
    ("f_pdf", "1.5", "0.5", "0.5"), ("f_pdf", "10", "30", "30"),
    ("f_cdf", "1", "2", "2"), ("f_cdf", "2.5", "5", "10"),
    ("f_cdf", "0.0078125", "3", "7"), ("f_cdf", "128", "5", "10"),
    ("f_cdf", "0.25", "1", "5"), ("f_cdf", "4", "10", "5"),
    ("f_cdf", "0.25", "3", "0.5"), ("f_cdf", "0.5", "30", "30"),
    ("f_cdf", "1000", "2", "2"), ("f_cdf", "0.001953125", "2", "2"),
]

def main():
    for i, (op, xs, a_s, b_s) in enumerate(CASES):
        args = [mpf(xs), mpf(a_s)] + ([mpf(b_s)] if b_s else [])
        val = OPS[op](*args)
        if op in QUAD_CHECK:
            pdf_op, lo, hi = QUAD_CHECK[op]
            rest = args[1:]
            if val <= mpf(1) / 2:
                q = quad(lambda t: OPS[pdf_op](t, *rest), [lo, args[0]])
            else:
                q = 1 - quad(lambda t: OPS[pdf_op](t, *rest), [args[0], hi])
            if abs(q - val) > mpf(10) ** -30 * max(1, abs(val)):
                raise SystemExit(f"quad cross-check failed: {op}{tuple(args)} {val} vs {q}")
        p = 256 if i % 2 == 0 else 128
        print(f'    ("{op}", {p}, "{xs}", "{a_s}", "{b_s}", "{mp.nstr(val, 50, strip_zeros=False)}"),')

if __name__ == "__main__":
    main()
