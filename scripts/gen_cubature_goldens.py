#!/usr/bin/env python3
"""Independent goldens for cubature / Smolyak (cubature.jsonl).

Oracle: mpmath at 400-bit working precision, implementing each
rule from its definition in Python -- Gauss-Legendre nodes by
Newton iteration on `mp.legendre`, tensor products, the simplex
barycentric rules, and the Smolyak combination sum -- independent
of the Rust kernels' code path. Fixed-rule rows pin the rule's own
value (nodes, weights, signs, scaling), not the true integral:
truncation error is separate and is checked by the hand rows
against analytic integrals. Adaptive Simpson rows pin the true
integral (mpmath nested quadrature / analytic), against which the
test checks convergence and the Richardson estimate.

Convention checks pin tensor exactness on xy over the unit square
(1/4), simplex degree 3 exactness on x^2 y over the unit triangle
(1/60), and Smolyak level 3 exactness on x^2+y^2+z^2 over
[-1,1]^3 (8) before writing.

  python3 -B scripts/gen_cubature_goldens.py
"""

from __future__ import annotations

import itertools
import json
import math
from pathlib import Path

from mpmath import mp, mpf, workprec

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "zenith-float-num" / "tests" / "oracle" / "goldens" / "cubature.jsonl"


def integrand(name, x):
    if name == "one":
        return mpf(1)
    if name == "sum_x":
        return sum(x)
    if name == "prod_x":
        out = mpf(1)
        for v in x:
            out *= v
        return out
    if name == "sum_x2":
        return sum(v * v for v in x)
    if name == "exp_sum":
        return mp.e ** sum(x)
    if name == "sin_sum":
        return mp.sin(sum(x))
    if name == "recip":
        return 1 / (1 + sum(v * v for v in x))
    if name == "sqrt_x":
        return mp.sqrt(x[0])
    if name == "peaked":
        return mp.e ** (-10 * ((x[0] - mpf(1) / 2) ** 2 + (x[1] - mpf(1) / 2) ** 2))
    raise ValueError(name)


def gl_nodes(n):
    nodes = []
    for k in range(1, n + 1):
        x = mp.cos(mp.pi * (4 * k - 1) / (4 * n + 2))
        for _ in range(60):
            pn = mp.legendre(n, x)
            pnm = mp.legendre(n - 1, x) if n > 1 else mpf(1)
            dp = n * (x * pn - pnm) / (x * x - 1)
            step = pn / dp
            x -= step
            if abs(step) < mpf(10) ** -110:
                break
        pn = mp.legendre(n, x)
        pnm = mp.legendre(n - 1, x) if n > 1 else mpf(1)
        dp = n * (x * pn - pnm) / (x * x - 1)
        nodes.append((x, 2 / ((1 - x * x) * dp * dp)))
    return nodes


def tensor(name, bounds, orders):
    grids = []
    for (a, b), n in zip(bounds, orders):
        mid, half = (a + b) / 2, (b - a) / 2
        grids.append([(mid + half * xi, half * wi) for xi, wi in gl_nodes(n)])
    total = mpf(0)
    for pts in itertools.product(*grids):
        w = mpf(1)
        for _, wi in pts:
            w *= wi
        total += w * integrand(name, [xi for xi, _ in pts])
    return total


def orbit(big, small, weight, n):
    return [([big if i == k else small for i in range(n)], weight) for k in range(n)]


def triangle_rule(degree):
    third = mpf(1) / 3
    if degree == 1:
        return [([third] * 3, mpf(1) / 2)]
    if degree == 2:
        return orbit(mpf(2) / 3, mpf(1) / 6, mpf(1) / 6, 3)
    if degree == 3:
        return [([third] * 3, mpf(-9) / 32)] + orbit(mpf(3) / 5, mpf(1) / 5, mpf(25) / 96, 3)
    if degree == 5:
        s = mp.sqrt(15)
        pts = [([third] * 3, mpf(9) / 80)]
        pts += orbit((9 + 2 * s) / 21, (6 - s) / 21, (155 - s) / 2400, 3)
        pts += orbit((9 - 2 * s) / 21, (6 + s) / 21, (155 + s) / 2400, 3)
        return pts
    raise ValueError(degree)


def tetrahedron_rule(degree):
    quarter = mpf(1) / 4
    if degree == 1:
        return [([quarter] * 4, mpf(1) / 6)]
    if degree == 2:
        s = mp.sqrt(5)
        return orbit((5 + 3 * s) / 20, (5 - s) / 20, mpf(1) / 24, 4)
    if degree == 3:
        return [([quarter] * 4, mpf(-2) / 15)] + orbit(mpf(1) / 2, mpf(1) / 6, mpf(3) / 40, 4)
    raise ValueError(degree)


def simplex(name, vertices, rule, det):
    total = mpf(0)
    for bary, w in rule:
        point = [sum(bary[i] * vertices[i][dim] for i in range(len(vertices)))
                 for dim in range(len(vertices[0]))]
        total += w * integrand(name, point)
    return abs(det) * total


def compositions(total, d):
    if d == 1:
        yield (total,)
        return
    for first in range(1, total - d + 2):
        for rest in compositions(total - first, d - 1):
            yield (first,) + rest


def smolyak(name, bounds, level):
    d = len(bounds)
    q = d + level - 1
    total, evals = mpf(0), 0
    for s in range(level, q + 1):
        back = q - s
        coef = math.comb(d - 1, back) * (1 if back % 2 == 0 else -1)
        for index in compositions(s, d):
            orders = [2 ** (i - 1) for i in index]
            evals += math.prod(orders)
            total += coef * tensor(name, bounds, orders)
    return total, evals


def dec(v):
    return mp.nstr(v, 60, strip_zeros=False)


def main():
    rows = []
    with workprec(400):
        got = tensor("prod_x", [(mpf(0), mpf(1))] * 2, [2, 2])
        assert abs(got - mpf(1) / 4) < mpf(10) ** -100, got
        val = sum(w * bary[1] ** 2 * bary[2] for bary, w in triangle_rule(3))
        assert abs(val - mpf(1) / 60) < mpf(10) ** -100, val
        val, _ = smolyak("sum_x2", [(mpf(-1), mpf(1))] * 3, 3)
        assert abs(val - 8) < mpf(10) ** -100, val

        def add(op, name, expect, p=128, rm="ToEven", **kw):
            row = {"id": f"{op}-{len(rows)}", "op": op, "p": p, "rm": rm,
                   "integrand": name, "expect": dec(expect)}
            row.update(kw)
            rows.append(row)

        def bj(bounds):
            return [[dec(a), dec(b)] for a, b in bounds]

        unit2 = [(mpf(0), mpf(1))] * 2
        box2 = [(mpf(-1), mpf(2)), (mpf(0), mpf(1))]
        for bounds in (unit2, box2):
            for orders in ((1, 1), (2, 3), (3, 3), (5, 4)):
                for name in ("exp_sum", "sin_sum", "prod_x", "sum_x2", "recip"):
                    for p in (53, 128):
                        add("tensor", name, tensor(name, bounds, orders), p=p,
                            bounds=bj(bounds), orders=list(orders))
        for bounds, orders in (
            ([(mpf(0), mpf(1))] * 3, (2, 2, 2)),
            ([(mpf(0), mpf(1))] * 3, (3, 2, 4)),
            ([(mpf(-1), mpf(1))] * 3, (2, 2, 2)),
            ([(mpf(-1), mpf(1))] * 3, (3, 2, 4)),
        ):
            for name in ("exp_sum", "prod_x", "recip", "sum_x2"):
                add("tensor", name, tensor(name, bounds, orders),
                    bounds=bj(bounds), orders=list(orders))
        for n in (1, 2, 5):
            for name in ("exp_sum", "sin_sum"):
                b = [(mpf(0), mpf(1))]
                add("tensor", name, tensor(name, b, (n,)), bounds=bj(b), orders=[n])
        for orders in ((2, 2, 2, 2), (3, 3, 2, 2)):
            for name in ("exp_sum", "recip"):
                b = [(mpf(0), mpf(1))] * 4
                add("tensor", name, tensor(name, b, orders), bounds=bj(b), orders=list(orders))
        for bounds in ([(mpf(1), mpf(0)), (mpf(0), mpf(1))],
                       [(mpf(1), mpf(0)), (mpf(1), mpf(0))]):
            for name in ("exp_sum", "prod_x"):
                add("tensor", name, tensor(name, bounds, (3, 3)),
                    bounds=bj(bounds), orders=[3, 3])
        for rm in ("Up", "Down", "ToZero"):
            add("tensor", "exp_sum", tensor("exp_sum", unit2, (3, 3)), rm=rm,
                bounds=bj(unit2), orders=[3, 3])

        triangles = [
            ([(mpf(0), mpf(0)), (mpf(1), mpf(0)), (mpf(0), mpf(1))], mpf(1)),
            ([(mpf(0), mpf(0)), (mpf(2), mpf(0)), (mpf(0), mpf(1))], mpf(2)),
            ([(mpf(1), mpf(1)), (mpf(3), mpf(1)), (mpf(1), mpf(4))], mpf(6)),
        ]
        for vertices, det in triangles:
            for degree in (1, 2, 3, 5):
                for name in ("exp_sum", "prod_x", "sum_x2", "sin_sum"):
                    add("triangle", name, simplex(name, vertices, triangle_rule(degree), det),
                        vertices=[[dec(c) for c in v] for v in vertices], degree=degree)
        for degree in (1, 2, 3, 5):
            for name in ("exp_sum", "prod_x"):
                vertices, det = triangles[0]
                add("triangle", name, simplex(name, vertices, triangle_rule(degree), det), p=53,
                    vertices=[[dec(c) for c in v] for v in vertices], degree=degree)
        tetras = [
            ([(mpf(0),) * 3, (mpf(1), mpf(0), mpf(0)), (mpf(0), mpf(1), mpf(0)),
              (mpf(0), mpf(0), mpf(1))], mpf(1)),
            ([(mpf(0),) * 3, (mpf(2), mpf(0), mpf(0)), (mpf(0), mpf(1), mpf(0)),
              (mpf(0), mpf(0), mpf(3))], mpf(6)),
        ]
        for vertices, det in tetras:
            for degree in (1, 2, 3):
                for name in ("exp_sum", "prod_x", "sum_x2"):
                    add("tetrahedron", name,
                        simplex(name, vertices, tetrahedron_rule(degree), det),
                        vertices=[[dec(c) for c in v] for v in vertices], degree=degree)

        for bounds in (unit2, [(mpf(-1), mpf(1))] * 2):
            for level in (1, 2, 3, 4, 5):
                for name in ("exp_sum", "recip", "sin_sum"):
                    val, evals = smolyak(name, bounds, level)
                    prev = smolyak(name, bounds, level - 1)[1] if level >= 2 else 0
                    add("smolyak", name, val, bounds=bj(bounds), level=level,
                        evaluations=evals + prev)
        for d, levels in ((3, (1, 2, 3, 4)), (4, (1, 2, 3, 4)), (5, (1, 2, 3))):
            for level in levels:
                for name in ("exp_sum", "recip") if d == 3 else ("exp_sum",):
                    b = [(mpf(0), mpf(1))] * d
                    val, evals = smolyak(name, b, level)
                    prev = smolyak(name, b, level - 1)[1] if level >= 2 else 0
                    add("smolyak", name, val, bounds=bj(b), level=level,
                        evaluations=evals + prev)

        adaptive_cases = [
            ("exp_sum", unit2, "1e-10", (mp.e - 1) ** 2),
            ("sin_sum", unit2, "1e-10", None),
            ("peaked", unit2, "1e-8", None),
            ("recip", unit2, "1e-10", None),
            ("sqrt_x", unit2, "1e-8", mpf(2) / 3),
            ("prod_x", unit2, "1e-12", mpf(1) / 4),
            ("exp_sum", [(mpf(1), mpf(0)), (mpf(0), mpf(1))], "1e-10", -(mp.e - 1) ** 2),
            ("sum_x2", box2, "1e-12", None),
        ]
        for name, bounds, tol, true in adaptive_cases:
            if true is None:
                (a1, b1), (a2, b2) = bounds
                true = mp.quad(lambda x: mp.quad(lambda y: integrand(name, [x, y]), [a2, b2]),
                               [a1, b1])
            add("adaptive_simpson", name, true, p=64, bounds=bj(bounds), tol=tol, max_panels=4096)
    OUT.parent.mkdir(parents=True, exist_ok=True)
    with OUT.open("w") as fh:
        for row in rows:
            fh.write(json.dumps(row, separators=(",", ":")) + "\n")
    print(f"{len(rows)} rows -> {OUT}")


if __name__ == "__main__":
    main()
