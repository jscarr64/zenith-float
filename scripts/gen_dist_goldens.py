#!/usr/bin/env python3
"""Independent oracle goldens for the dist kernels (Slices A-D, quantiles E1-E3, multivariate slice 1 + Wishart, + the eight present kernels).

mpmath at 80 digits, formulas written from the definitions, independent of the Rust
kernels: discrete CDFs are direct PMF sums, and the continuous CDFs are cross-checked
against numerical quadrature of the corresponding mpmath density, and quantile rows
against CDF(quantile(q)) = q (discrete rows: CDF(k) >= q and CDF(k-1) < q for the
smallest such support integer k, no interpolation), before a row is emitted.

  python3 scripts/gen_dist_goldens.py > /tmp/dist_cases.rs

Rows are (op, p, x, a, b, reference) with 50 significant digits; `b` is "" for
one-parameter kernels. Paste into zenith-float-num/tests/dist_mpmath.rs CASES.
"""

from mpmath import mp, mpf, exp, sqrt, pi, gamma, gammainc, betainc, beta, factorial, binomial, quad, inf, floor, log, atan, fabs, tan, erfinv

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

def weibull_pdf(x, k, lam):
    return (k / lam) * (x / lam) ** (k - 1) * exp(-(x / lam) ** k)

def weibull_cdf(x, k, lam):
    return 1 - exp(-(x / lam) ** k)

def lognormal_pdf(x, mu, s):
    return exp(-(log(x) - mu) ** 2 / (2 * s ** 2)) / (x * s * sqrt(2 * pi))

def lognormal_cdf(x, mu, s):
    return mp.ncdf(log(x), mu, s)

def cauchy_pdf(x, x0, g):
    return 1 / (pi * g * (1 + ((x - x0) / g) ** 2))

def cauchy_cdf(x, x0, g):
    return mpf(1) / 2 + atan((x - x0) / g) / pi

def laplace_pdf(x, mu, b):
    return exp(-fabs(x - mu) / b) / (2 * b)

def laplace_cdf(x, mu, b):
    if x < mu:
        return exp((x - mu) / b) / 2
    return 1 - exp(-(x - mu) / b) / 2

def logistic_pdf(x, mu, s):
    z = (x - mu) / s
    return exp(-z) / (s * (1 + exp(-z)) ** 2)

def logistic_cdf(x, mu, s):
    return 1 / (1 + exp(-(x - mu) / s))

def pareto_pdf(x, xm, a):
    return a * xm ** a / x ** (a + 1)

def pareto_cdf(x, xm, a):
    return 1 - (xm / x) ** a

def rayleigh_pdf(x, s):
    return (x / s ** 2) * exp(-x ** 2 / (2 * s ** 2))

def rayleigh_cdf(x, s):
    return 1 - exp(-x ** 2 / (2 * s ** 2))

def geometric_pmf(k, pr):
    return pr * (1 - pr) ** k

def geometric_cdf(x, pr):
    k = int(floor(x))
    total = mp.fsum([geometric_pmf(i, pr) for i in range(k + 1)])
    closed = 1 - (1 - pr) ** (k + 1)
    assert abs(total - closed) < mpf(10) ** -60
    return total

def negative_binomial_pmf(k, r, pr):
    return gamma(k + r) / (gamma(r) * factorial(k)) * pr ** r * (1 - pr) ** k

def negative_binomial_cdf(x, r, pr):
    k = int(floor(x))
    total = mp.fsum([negative_binomial_pmf(i, r, pr) for i in range(k + 1)])
    closed = betainc(r, k + 1, 0, pr, regularized=True)
    assert abs(total - closed) < mpf(10) ** -60
    return total

def hypergeometric_pmf(k, n, big_k, big_n):
    return binomial(big_k, k) * binomial(big_n - big_k, n - k) / binomial(big_n, n)

def hypergeometric_cdf(x, n, big_k, big_n):
    lo = max(0, int(n) - (int(big_n) - int(big_k)))
    hi = min(int(n), int(big_k))
    total_all = mp.fsum([hypergeometric_pmf(i, n, big_k, big_n) for i in range(lo, hi + 1)])
    assert abs(total_all - 1) < mpf(10) ** -60
    return mp.fsum([hypergeometric_pmf(i, n, big_k, big_n) for i in range(lo, int(floor(x)) + 1)])

def uniform_quantile(q, a, b):
    return a + q * (b - a)

def exponential_quantile(q, lam):
    return -log(1 - q) / lam

def weibull_quantile(q, k, lam):
    return lam * (-log(1 - q)) ** (1 / k)

def rayleigh_quantile(q, s):
    return s * sqrt(-2 * log(1 - q))

def pareto_quantile(q, xm, a):
    return xm * (1 - q) ** (-1 / a)

def logistic_quantile(q, mu, s):
    return mu + s * log(q / (1 - q))

def laplace_quantile(q, mu, b):
    if q < mpf(1) / 2:
        return mu + b * log(2 * q)
    return mu - b * log(2 * (1 - q))

def cauchy_quantile(q, x0, g):
    return x0 + g * tan(pi * (q - mpf(1) / 2))

def bisect_cdf(cdf, q, lo, hi):
    for _ in range(220):
        mid = (lo + hi) / 2
        if cdf(mid) < q:
            lo = mid
        else:
            hi = mid
    return (lo + hi) / 2

def invert_log_cdf(cdf, q):
    lo, hi = mpf(-1), mpf(1)
    for _ in range(200):
        if cdf(exp(lo)) <= q:
            break
        lo *= 2
    for _ in range(200):
        if cdf(exp(hi)) >= q:
            break
        hi = hi * 2 + 1
    return exp(bisect_cdf(lambda y: cdf(exp(y)), q, lo, hi))

def normal_quantile(q, mu, s):
    return mu + s * sqrt(2) * erfinv(2 * q - 1)

def lognormal_quantile(q, mu, s):
    return exp(mu + s * sqrt(2) * erfinv(2 * q - 1))

def gamma_quantile(q, a, b):
    return invert_log_cdf(lambda x: gamma_cdf(x, a, b), q)

def chi2_quantile(q, k):
    return invert_log_cdf(lambda x: chi2_cdf(x, k), q)

def beta_quantile(q, a, b):
    return bisect_cdf(lambda x: beta_cdf(x, a, b), q, mpf(0), mpf(1))

def t_quantile(q, nu):
    lo, hi = mpf(-1), mpf(1)
    for _ in range(200):
        if t_cdf(lo, nu) <= q:
            break
        lo *= 2
    for _ in range(200):
        if t_cdf(hi, nu) >= q:
            break
        hi *= 2
    return bisect_cdf(lambda x: t_cdf(x, nu), q, lo, hi)

def f_quantile(q, d1, d2):
    return invert_log_cdf(lambda x: f_cdf(x, d1, d2), q)

def search_quantile(cdf, q, lo, hi, *args):
    k = lo
    while cdf(k, *args) < q:
        k += 1
        assert hi is None or k <= hi, (q, lo, hi, args)
    return mpf(k)

def poisson_quantile(q, lam):
    if q == 0 or lam == 0:
        return mpf(0)
    if q == 1:
        return inf
    return search_quantile(poisson_cdf, q, 0, None, lam)

def binomial_quantile(q, n, pr):
    if q == 0 or pr == 0:
        return mpf(0)
    return search_quantile(binomial_cdf, q, 0, int(n), n, pr)

def geometric_quantile(q, pr):
    if q == 0 or pr == 1:
        return mpf(0)
    if pr == 0 or q == 1:
        return inf
    return search_quantile(geometric_cdf, q, 0, None, pr)

def negative_binomial_quantile(q, r, pr):
    if q == 0 or pr == 1:
        return mpf(0)
    if pr == 0 or q == 1:
        return inf
    return search_quantile(negative_binomial_cdf, q, 0, None, r, pr)

def hypergeometric_quantile(q, n, big_k, big_n):
    lo = max(0, int(n) - (int(big_n) - int(big_k)))
    hi = min(int(n), int(big_k))
    if q == 0:
        return mpf(lo)
    return search_quantile(hypergeometric_cdf, q, lo, hi, n, big_k, big_n)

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
    "weibull_pdf": weibull_pdf, "weibull_cdf": weibull_cdf,
    "lognormal_pdf": lognormal_pdf, "lognormal_cdf": lognormal_cdf,
    "cauchy_pdf": cauchy_pdf, "cauchy_cdf": cauchy_cdf,
    "laplace_pdf": laplace_pdf, "laplace_cdf": laplace_cdf,
    "logistic_pdf": logistic_pdf, "logistic_cdf": logistic_cdf,
    "pareto_pdf": pareto_pdf, "pareto_cdf": pareto_cdf,
    "rayleigh_pdf": rayleigh_pdf, "rayleigh_cdf": rayleigh_cdf,
    "geometric_pmf": geometric_pmf, "geometric_cdf": geometric_cdf,
    "negative_binomial_pmf": negative_binomial_pmf,
    "negative_binomial_cdf": negative_binomial_cdf,
    "hypergeometric_pmf": hypergeometric_pmf,
    "hypergeometric_cdf": hypergeometric_cdf,
    "uniform_quantile": uniform_quantile,
    "exponential_quantile": exponential_quantile,
    "weibull_quantile": weibull_quantile,
    "rayleigh_quantile": rayleigh_quantile,
    "pareto_quantile": pareto_quantile,
    "logistic_quantile": logistic_quantile,
    "laplace_quantile": laplace_quantile,
    "cauchy_quantile": cauchy_quantile,
    "normal_quantile": normal_quantile,
    "lognormal_quantile": lognormal_quantile,
    "gamma_quantile": gamma_quantile,
    "chi_squared_quantile": chi2_quantile,
    "beta_quantile": beta_quantile,
    "student_t_quantile": t_quantile,
    "f_quantile": f_quantile,
    "poisson_quantile": poisson_quantile,
    "binomial_quantile": binomial_quantile,
    "geometric_quantile": geometric_quantile,
    "negative_binomial_quantile": negative_binomial_quantile,
    "hypergeometric_quantile": hypergeometric_quantile,
}

# Quantile rows cross-checked by CDF(quantile(q)) = q:
# (quantile op, cdf op)
QUANTILE_CHECK = {
    "uniform_quantile": "uniform_cdf", "exponential_quantile": "exponential_cdf",
    "weibull_quantile": "weibull_cdf", "rayleigh_quantile": "rayleigh_cdf",
    "pareto_quantile": "pareto_cdf", "logistic_quantile": "logistic_cdf",
    "laplace_quantile": "laplace_cdf", "cauchy_quantile": "cauchy_cdf",
    "normal_quantile": "normal_cdf", "lognormal_quantile": "lognormal_cdf",
    "gamma_quantile": "gamma_cdf", "chi_squared_quantile": "chi_squared_cdf",
    "beta_quantile": "beta_cdf", "student_t_quantile": "student_t_cdf",
    "f_quantile": "f_cdf",
}

# Discrete quantile rows cross-checked by CDF(k) >= q and CDF(k-1) < q:
# (quantile op, cdf op)
DISCRETE_QUANTILE_CHECK = {
    "poisson_quantile": "poisson_cdf", "binomial_quantile": "binomial_cdf",
    "geometric_quantile": "geometric_cdf",
    "negative_binomial_quantile": "negative_binomial_cdf",
    "hypergeometric_quantile": "hypergeometric_cdf",
}

# CDF rows cross-checked by quadrature of the density over the smaller tail:
# (cdf op, pdf op, support lower, support upper)
QUAD_CHECK = {
    "normal_cdf": ("normal_pdf", -inf, inf), "gamma_cdf": ("gamma_pdf", 0, inf),
    "beta_cdf": ("beta_pdf", 0, 1), "chi_squared_cdf": ("chi_squared_pdf", 0, inf),
    "student_t_cdf": ("student_t_pdf", -inf, inf), "exponential_cdf": ("exponential_pdf", 0, inf),
    "f_cdf": ("f_pdf", 0, inf),
    "weibull_cdf": ("weibull_pdf", 0, inf), "lognormal_cdf": ("lognormal_pdf", 0, inf),
    "cauchy_cdf": ("cauchy_pdf", -inf, inf), "laplace_cdf": ("laplace_pdf", -inf, inf),
    "logistic_cdf": ("logistic_pdf", -inf, inf), "pareto_cdf": ("pareto_pdf", None, inf),
    "rayleigh_cdf": ("rayleigh_pdf", 0, inf),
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
    ("weibull_pdf", "1", "1", "2"), ("weibull_pdf", "2", "2", "1"),
    ("weibull_pdf", "0.5", "0.5", "3"), ("weibull_pdf", "5", "3", "2"),
    ("weibull_pdf", "0.01", "1.5", "0.25"),
    ("weibull_cdf", "1", "1", "2"), ("weibull_cdf", "2", "2", "1"),
    ("weibull_cdf", "0.001", "0.5", "1"), ("weibull_cdf", "10", "3", "2"),
    ("weibull_cdf", "0.25", "5", "1"),
    ("lognormal_pdf", "1", "0", "1"), ("lognormal_pdf", "2.5", "0.5", "0.25"),
    ("lognormal_pdf", "0.1", "-1", "2"), ("lognormal_pdf", "20", "1", "0.5"),
    ("lognormal_cdf", "1", "0", "1"), ("lognormal_cdf", "2.718281828", "0", "1"),
    ("lognormal_cdf", "0.01", "0", "0.5"), ("lognormal_cdf", "100", "1", "2"),
    ("lognormal_cdf", "0.5", "-0.5", "0.3"),
    ("cauchy_pdf", "0", "0", "1"), ("cauchy_pdf", "1", "0", "1"),
    ("cauchy_pdf", "-3.5", "1", "0.5"), ("cauchy_pdf", "100", "0", "2"),
    ("cauchy_cdf", "0", "0", "1"), ("cauchy_cdf", "1", "0", "1"),
    ("cauchy_cdf", "-10", "0", "1"), ("cauchy_cdf", "1000", "2", "3"),
    ("cauchy_cdf", "-0.25", "0.5", "0.25"),
    ("laplace_pdf", "0", "0", "1"), ("laplace_pdf", "1", "0", "1"),
    ("laplace_pdf", "-2.5", "1", "0.5"), ("laplace_pdf", "10", "0", "2"),
    ("laplace_cdf", "0", "0", "1"), ("laplace_cdf", "-1", "0", "1"),
    ("laplace_cdf", "3", "1", "2"), ("laplace_cdf", "-20", "0", "1"),
    ("laplace_cdf", "0.125", "0", "0.25"),
    ("logistic_pdf", "0", "0", "1"), ("logistic_pdf", "1", "0", "1"),
    ("logistic_pdf", "-4", "2", "0.5"), ("logistic_pdf", "15", "0", "1"),
    ("logistic_cdf", "0", "0", "1"), ("logistic_cdf", "1", "0", "1"),
    ("logistic_cdf", "-10", "0", "1"), ("logistic_cdf", "20", "5", "2"),
    ("logistic_cdf", "-0.5", "-1", "0.25"),
    ("pareto_pdf", "1", "1", "2"), ("pareto_pdf", "2", "1", "2"),
    ("pareto_pdf", "3.5", "2", "0.5"), ("pareto_pdf", "100", "1", "3"),
    ("pareto_cdf", "2", "1", "2"), ("pareto_cdf", "1.0078125", "1", "1"),
    ("pareto_cdf", "10", "2", "0.5"), ("pareto_cdf", "1000", "1", "2"),
    ("pareto_cdf", "2.5", "2.5", "5"),
    ("rayleigh_pdf", "1", "1", ""), ("rayleigh_pdf", "2", "0.5", ""),
    ("rayleigh_pdf", "0.1", "3", ""), ("rayleigh_pdf", "5", "1", ""),
    ("rayleigh_cdf", "1", "1", ""), ("rayleigh_cdf", "0.01", "1", ""),
    ("rayleigh_cdf", "3", "0.5", ""), ("rayleigh_cdf", "2.5", "2", ""),
    ("geometric_pmf", "0", "0.5", ""), ("geometric_pmf", "2", "0.5", ""),
    ("geometric_pmf", "10", "0.1", ""), ("geometric_pmf", "0", "0.01", ""),
    ("geometric_pmf", "100", "0.01", ""),
    ("geometric_cdf", "0", "0.5", ""), ("geometric_cdf", "2", "0.5", ""),
    ("geometric_cdf", "10", "0.1", ""), ("geometric_cdf", "100", "0.01", ""),
    ("geometric_cdf", "2", "0.99", ""),
    ("negative_binomial_pmf", "0", "2", "0.5"),
    ("negative_binomial_pmf", "2", "2", "0.5"),
    ("negative_binomial_pmf", "10", "5", "0.3"),
    ("negative_binomial_pmf", "0", "0.5", "0.25"),
    ("negative_binomial_pmf", "50", "10", "0.5"),
    ("negative_binomial_cdf", "0", "2", "0.5"),
    ("negative_binomial_cdf", "2", "2", "0.5"),
    ("negative_binomial_cdf", "20", "5", "0.3"),
    ("negative_binomial_cdf", "2", "10", "0.5"),
    ("negative_binomial_cdf", "100", "10", "0.5"),
    ("hypergeometric_pmf", "1", "2", "3", "5"),
    ("hypergeometric_pmf", "5", "10", "20", "50"),
    ("hypergeometric_pmf", "0", "10", "5", "100"),
    ("hypergeometric_pmf", "10", "20", "30", "100"),
    ("hypergeometric_pmf", "2", "4", "3", "5"),
    ("hypergeometric_cdf", "1", "2", "3", "5"),
    ("hypergeometric_cdf", "5", "10", "20", "50"),
    ("hypergeometric_cdf", "2", "10", "5", "100"),
    ("hypergeometric_cdf", "15", "20", "30", "100"),
    ("hypergeometric_cdf", "2", "4", "3", "5"),
    ("uniform_quantile", "0.5", "1", "3"),
    ("uniform_quantile", "0.25", "-1", "2"),
    ("uniform_quantile", "0.0078125", "0", "1"),
    ("uniform_quantile", "0.9921875", "-2", "2"),
    ("uniform_quantile", "0.375", "0.5", "2.5"),
    ("exponential_quantile", "0.5", "2", ""),
    ("exponential_quantile", "0.0078125", "1", ""),
    ("exponential_quantile", "0.9921875", "0.5", ""),
    ("exponential_quantile", "0.75", "3", ""),
    ("exponential_quantile", "0.9990234375", "1", ""),
    ("weibull_quantile", "0.5", "1", "2"),
    ("weibull_quantile", "0.5", "2", "1"),
    ("weibull_quantile", "0.0078125", "0.5", "3"),
    ("weibull_quantile", "0.9921875", "3", "2"),
    ("weibull_quantile", "0.25", "1.5", "0.25"),
    ("rayleigh_quantile", "0.5", "1", ""),
    ("rayleigh_quantile", "0.0078125", "3", ""),
    ("rayleigh_quantile", "0.9921875", "0.5", ""),
    ("rayleigh_quantile", "0.75", "2", ""),
    ("rayleigh_quantile", "0.9990234375", "1", ""),
    ("pareto_quantile", "0.5", "2", "1"),
    ("pareto_quantile", "0.0078125", "1", "2"),
    ("pareto_quantile", "0.9921875", "1", "0.5"),
    ("pareto_quantile", "0.75", "2.5", "5"),
    ("pareto_quantile", "0.9990234375", "1", "2"),
    ("logistic_quantile", "0.5", "1", "2"),
    ("logistic_quantile", "0.75", "0", "1"),
    ("logistic_quantile", "0.0078125", "-1", "0.25"),
    ("logistic_quantile", "0.9921875", "2", "0.5"),
    ("logistic_quantile", "0.25", "0", "1"),
    ("laplace_quantile", "0.5", "1", "2"),
    ("laplace_quantile", "0.75", "0", "1"),
    ("laplace_quantile", "0.0078125", "0", "1"),
    ("laplace_quantile", "0.9921875", "1", "0.5"),
    ("laplace_quantile", "0.375", "0", "0.25"),
    ("laplace_quantile", "0.625", "0", "1"),
    ("cauchy_quantile", "0.5", "1", "2"),
    ("cauchy_quantile", "0.75", "0", "1"),
    ("cauchy_quantile", "0.0078125", "0", "1"),
    ("cauchy_quantile", "0.9921875", "2", "3"),
    ("cauchy_quantile", "0.375", "0", "0.5"),
    ("cauchy_quantile", "0.25", "0", "1"),
    ("normal_quantile", "0.5", "1", "2"),
    ("normal_quantile", "0.75", "0", "1"),
    ("normal_quantile", "0.0078125", "0", "1"),
    ("normal_quantile", "0.9921875", "1", "2"),
    ("normal_quantile", "0.25", "-1", "0.5"),
    ("normal_quantile", "0.9990234375", "0", "1"),
    ("lognormal_quantile", "0.5", "0", "1"),
    ("lognormal_quantile", "0.75", "0", "1"),
    ("lognormal_quantile", "0.0078125", "1", "0.5"),
    ("lognormal_quantile", "0.9921875", "-1", "2"),
    ("lognormal_quantile", "0.25", "0.5", "0.25"),
    ("lognormal_quantile", "0.9990234375", "0", "0.5"),
    ("gamma_quantile", "0.5", "1", "1"),
    ("gamma_quantile", "0.75", "3", "2"),
    ("gamma_quantile", "0.0078125", "0.5", "1"),
    ("gamma_quantile", "0.9921875", "5", "1"),
    ("gamma_quantile", "0.25", "2", "3"),
    ("gamma_quantile", "0.9990234375", "1", "2"),
    ("chi_squared_quantile", "0.5", "2", ""),
    ("chi_squared_quantile", "0.9375", "4", ""),
    ("chi_squared_quantile", "0.0078125", "1", ""),
    ("chi_squared_quantile", "0.9921875", "10", ""),
    ("chi_squared_quantile", "0.25", "5", ""),
    ("chi_squared_quantile", "0.9990234375", "2", ""),
    ("beta_quantile", "0.5", "2", "2"),
    ("beta_quantile", "0.75", "2", "5"),
    ("beta_quantile", "0.0078125", "0.5", "0.5"),
    ("beta_quantile", "0.9921875", "5", "2"),
    ("beta_quantile", "0.25", "1.5", "3"),
    ("beta_quantile", "0.9990234375", "2", "5"),
    ("student_t_quantile", "0.75", "1", ""),
    ("student_t_quantile", "0.25", "5", ""),
    ("student_t_quantile", "0.0078125", "3", ""),
    ("student_t_quantile", "0.9921875", "10", ""),
    ("student_t_quantile", "0.625", "2", ""),
    ("student_t_quantile", "0.9990234375", "1", ""),
    ("f_quantile", "0.5", "1", "1"),
    ("f_quantile", "0.75", "5", "10"),
    ("f_quantile", "0.0078125", "1", "5"),
    ("f_quantile", "0.9921875", "10", "5"),
    ("f_quantile", "0.25", "3", "7"),
    ("f_quantile", "0.9990234375", "2", "2"),
    ("poisson_quantile", "0", "1", ""),
    ("poisson_quantile", "0.5", "1", ""),
    ("poisson_quantile", "0.0078125", "10", ""),
    ("poisson_quantile", "0.9921875", "3.5", ""),
    ("poisson_quantile", "0.9990234375", "1", ""),
    ("poisson_quantile", "0.25", "0.01", ""),
    ("binomial_quantile", "0", "10", "0.3"),
    ("binomial_quantile", "0.5", "10", "0.3"),
    ("binomial_quantile", "0.0078125", "100", "0.5"),
    ("binomial_quantile", "0.9921875", "100", "0.5"),
    ("binomial_quantile", "1", "10", "0.75"),
    ("binomial_quantile", "0.75", "2", "0.5"),
    ("geometric_quantile", "0", "0.5", ""),
    ("geometric_quantile", "0.5", "0.5", ""),
    ("geometric_quantile", "0.875", "0.5", ""),
    ("geometric_quantile", "0.0078125", "0.001", ""),
    ("geometric_quantile", "0.9921875", "0.1", ""),
    ("geometric_quantile", "0.9990234375", "0.5", ""),
    ("negative_binomial_quantile", "0", "2", "0.5"),
    ("negative_binomial_quantile", "0.25", "2", "0.5"),
    ("negative_binomial_quantile", "0.6875", "2", "0.5"),
    ("negative_binomial_quantile", "0.0078125", "5", "0.3"),
    ("negative_binomial_quantile", "0.9921875", "5", "0.3"),
    ("negative_binomial_quantile", "0.9990234375", "10", "0.5"),
    ("hypergeometric_quantile", "0", "4", "3", "5"),
    ("hypergeometric_quantile", "0.5", "4", "3", "5"),
    ("hypergeometric_quantile", "0.75", "4", "3", "5"),
    ("hypergeometric_quantile", "1", "10", "20", "50"),
    ("hypergeometric_quantile", "0.0078125", "20", "30", "100"),
    ("hypergeometric_quantile", "0.9921875", "20", "30", "100"),
]

# Multivariate rows (Jeff 2026-01-01): MVN via mpmath matrix inverse/determinant,
# cross-checked against the Cholesky forward-solve form; Dirichlet via log-gamma
# sums, cross-checked against the direct gamma-ratio product; Wishart via
# determinant/inverse and the direct multivariate-gamma product, cross-checked
# against the Cholesky log-determinant/trace-solve and log-gamma-sum form.
# Dirichlet x rows are dyadic and sum to exactly 1. Rows are (op, x,
# mean-or-alpha-or-nu, cov-or-scale-row-major) with comma-separated decimal
# strings; cov is "" for Dirichlet.
def mvn_log_pdf(xs, mean, cov):
    n = len(xs)
    d = mp.matrix([mpf(xs[i]) - mpf(mean[i]) for i in range(n)])
    sigma = mp.matrix(n, n)
    for i in range(n):
        for j in range(n):
            sigma[i, j] = mpf(cov[i * n + j])
    quad = (d.T * sigma**-1 * d)[0]
    val = -(n * log(2 * pi) + log(mp.det(sigma)) + quad) / 2
    chol = mp.cholesky(sigma)
    y = mp.lu_solve(chol, d)
    alt = -(n * log(2 * pi) + 2 * mp.fsum([log(chol[i, i]) for i in range(n)])
            + mp.fsum([y[i] ** 2 for i in range(n)])) / 2
    if abs(val - alt) > mpf(10) ** -60:
        raise SystemExit(f"mvn cross-check failed: {xs} {mean} {cov} {val} vs {alt}")
    return val

def dirichlet_log_pdf(xs, alpha):
    val = mp.loggamma(mp.fsum([mpf(a) for a in alpha]))
    for x_s, a_s in zip(xs, alpha):
        val -= mp.loggamma(mpf(a_s))
        val += (mpf(a_s) - 1) * log(mpf(x_s))
    direct = gamma(mp.fsum([mpf(a) for a in alpha]))
    for x_s, a_s in zip(xs, alpha):
        direct *= mpf(x_s) ** (mpf(a_s) - 1) / gamma(mpf(a_s))
    if abs(exp(val) - direct) > mpf(10) ** -60 * max(1, abs(direct)):
        raise SystemExit(f"dirichlet cross-check failed: {xs} {alpha} {exp(val)} vs {direct}")
    return val

def wishart_log_pdf(xs, nu_s, scale):
    n = int(len(xs) ** 0.5)
    nu = mpf(nu_s)
    x_mat = mp.matrix(n, n)
    v_mat = mp.matrix(n, n)
    for i in range(n):
        for j in range(n):
            x_mat[i, j] = mpf(xs[i * n + j])
            v_mat[i, j] = mpf(scale[i * n + j])
    gamma_n = pi ** (mpf(n * (n - 1)) / 4)
    for j in range(n):
        gamma_n *= gamma(nu / 2 - mpf(j) / 2)
    trace = mp.fsum([(v_mat**-1 * x_mat)[i, i] for i in range(n)])
    val = ((nu - n - 1) / 2 * log(mp.det(x_mat)) - trace / 2
           - nu * n / 2 * log(2) - nu / 2 * log(mp.det(v_mat)) - log(gamma_n))
    chol_x = mp.cholesky(x_mat)
    chol_v = mp.cholesky(v_mat)
    alt_trace = mp.fsum([
        mp.lu_solve(v_mat, mp.matrix([x_mat[i, j] for i in range(n)]))[j]
        for j in range(n)])
    log_gamma_n = n * (n - 1) / 4 * log(pi) + mp.fsum(
        [mp.loggamma(nu / 2 - mpf(j) / 2) for j in range(n)])
    alt = ((nu - n - 1) * mp.fsum([log(chol_x[i, i]) for i in range(n)])
           - alt_trace / 2 - nu * n / 2 * log(2)
           - nu * mp.fsum([log(chol_v[i, i]) for i in range(n)]) - log_gamma_n)
    if abs(val - alt) > mpf(10) ** -60:
        raise SystemExit(f"wishart cross-check failed: {xs} {nu_s} {scale} {val} vs {alt}")
    return val

MV_CASES = [
    ("multivariate_normal_pdf", "0,0", "0,0", "1,0,0,1"),
    ("multivariate_normal_log_pdf", "1,0.5", "0,0", "2,0.5,0.5,1"),
    ("multivariate_normal_pdf", "1,-1", "0.5,0.25", "4,1,1,2"),
    ("multivariate_normal_log_pdf", "0.5,-0.5,1", "0,0,0", "2,0.5,0,0.5,1,0.25,0,0.25,3"),
    ("multivariate_normal_pdf", "0.5,1,-2", "0,1,0", "0.25,0,0,0,1,0,0,0,4"),
    ("multivariate_normal_log_pdf", "1,1", "0,0", "1,0.9,0.9,1"),
    ("multivariate_normal_pdf", "3,3", "0,0", "1,0.5,0.5,1"),
    ("multivariate_normal_log_pdf", "0.25,0.5,-0.75,1", "0,0,0,0",
     "2,0.5,0,0,0.5,2,0.5,0,0,0.5,2,0.5,0,0,0.5,2"),
    ("multivariate_normal_pdf", "0.1,-0.1", "0,0", "0.01,0,0,0.01"),
    ("multivariate_normal_log_pdf", "1.5,1.5,2.5", "1,2,3", "3,1,0.5,1,2,0.25,0.5,0.25,1"),
    ("dirichlet_pdf", "0.5,0.5", "2,2", ""),
    ("dirichlet_log_pdf", "0.25,0.75", "0.5,1.5", ""),
    ("dirichlet_pdf", "0.5,0.25,0.25", "1,1,1", ""),
    ("dirichlet_log_pdf", "0.5,0.25,0.25", "2,3,4", ""),
    ("dirichlet_pdf", "0.125,0.375,0.5", "0.5,0.5,0.5", ""),
    ("dirichlet_log_pdf", "0.25,0.25,0.25,0.25", "1,2,3,4", ""),
    ("dirichlet_pdf", "0.5,0.25,0.125,0.125", "5,1,1,1", ""),
    ("dirichlet_log_pdf", "0.75,0.25", "10,2", ""),
    ("dirichlet_pdf", "0.625,0.25,0.125", "2.5,1.5,0.75", ""),
    ("dirichlet_log_pdf", "0.5,0.25,0.125,0.0625,0.0625", "1,1,2,2,3", ""),
    ("wishart_pdf", "1,0,0,1", "3", "1,0,0,1"),
    ("wishart_log_pdf", "2,0.5,0.5,1", "5", "1,0,0,1"),
    ("wishart_pdf", "2,0.5,0.5,1", "4.5", "2,0.5,0.5,1"),
    ("wishart_log_pdf", "2,0,0,0,1,0,0,0,3", "7", "1,0,0,0,1,0,0,0,1"),
    ("wishart_pdf", "3,1,0.5,1,2,0.25,0.5,0.25,1", "6.5",
     "2,0.5,0,0.5,1,0.25,0,0.25,3"),
    ("wishart_log_pdf", "0.5,0.25,0.25,0.5", "2.5", "0.25,0,0,0.25"),
    ("wishart_pdf", "4,1,1,2", "10", "1,0.5,0.5,1"),
    ("wishart_log_pdf", "1,0,0,0,0,2,0,0,0,0,3,0,0,0,0,4", "12",
     "1,0,0,0,0,1,0,0,0,0,2,0,0,0,0,2"),
    ("wishart_pdf", "0.1,0.02,0.02,0.1", "3.5", "0.01,0,0,0.01"),
    ("wishart_log_pdf", "5,2,2,5", "8", "2,-0.5,-0.5,2"),
]

def print_mv_cases():
    for i, (op, xs, params, cov) in enumerate(MV_CASES):
        x_list = xs.split(",")
        param_list = params.split(",")
        if op.startswith("multivariate"):
            log_val = mvn_log_pdf(x_list, param_list, cov.split(","))
        elif op.startswith("wishart"):
            log_val = wishart_log_pdf(x_list, params, cov.split(","))
        else:
            log_val = dirichlet_log_pdf(x_list, param_list)
        val = log_val if op.endswith("log_pdf") else exp(log_val)
        p = 256 if i % 2 == 0 else 128
        print(f'    ("{op}", {p}, "{xs}", "{params}", "{cov}", "{mp.nstr(val, 50, strip_zeros=False)}"),')

def main():
    for i, case in enumerate(CASES):
        op, xs, a_s, b_s = case[:4]
        c_s = case[4] if len(case) > 4 else ""
        args = [mpf(xs), mpf(a_s)] + ([mpf(b_s)] if b_s else []) + ([mpf(c_s)] if c_s else [])
        val = OPS[op](*args)
        if op in QUANTILE_CHECK:
            back = OPS[QUANTILE_CHECK[op]](val, *args[1:])
            if abs(back - args[0]) > mpf(10) ** -55:
                raise SystemExit(f"quantile cross-check failed: {op}{tuple(args)} {val} -> {back}")
        if op in DISCRETE_QUANTILE_CHECK:
            cdf_op = DISCRETE_QUANTILE_CHECK[op]
            k = int(val)
            lo = max(0, int(args[1]) - (int(args[3]) - int(args[2]))) if c_s else 0
            if args[0] > 0:
                if OPS[cdf_op](k, *args[1:]) < args[0]:
                    raise SystemExit(f"discrete quantile CDF(k) < q: {op}{tuple(args)} k={k}")
                if k > lo and not OPS[cdf_op](k - 1, *args[1:]) < args[0]:
                    raise SystemExit(f"discrete quantile CDF(k-1) >= q: {op}{tuple(args)} k={k}")
        if op in QUAD_CHECK:
            pdf_op, lo, hi = QUAD_CHECK[op]
            if lo is None:  # Pareto: support starts at xm
                lo = args[1]
            rest = args[1:]
            if val <= mpf(1) / 2:
                q = quad(lambda t: OPS[pdf_op](t, *rest), [lo, args[0]])
            else:
                q = 1 - quad(lambda t: OPS[pdf_op](t, *rest), [args[0], hi])
            if abs(q - val) > mpf(10) ** -30 * max(1, abs(val)):
                raise SystemExit(f"quad cross-check failed: {op}{tuple(args)} {val} vs {q}")
        p = 256 if i % 2 == 0 else 128
        if c_s:
            print(f'    ("{op}", {p}, "{xs}", "{a_s}", "{b_s}", "{c_s}", "{mp.nstr(val, 50, strip_zeros=False)}"),')
        else:
            print(f'    ("{op}", {p}, "{xs}", "{a_s}", "{b_s}", "{mp.nstr(val, 50, strip_zeros=False)}"),')

if __name__ == "__main__":
    import sys
    if len(sys.argv) > 1 and sys.argv[1] == "--mv":
        print_mv_cases()
    else:
        main()
