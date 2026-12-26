"""An exact four-screen benchmark using rational polynomial inequalities."""

import sympy as s
from math import comb
from functools import lru_cache
from collections import Counter
from pathlib import Path
import json, re

a, y, t = s.symbols("a y t")
b = s.Rational(1, 2) - a
z = 1 / (16 * y * y)
e2 = 2 * a * b * (2 - y - y * z) + a * a * (1 - y * y * z) + b * b * (1 - z)
e3 = 2 * a * a * b * (1 - y) * (1 - y * z) + 2 * a * b * b * (1 - y) * (1 - z)
e4 = a * a * b * b * (1 - y) ** 2 * (1 - z)
P = s.Poly(
    s.cancel(
        y**4 * ((1 - t * t * e2 + t**4 * e4) ** 2 + t * t * (1 - t * t * e3) ** 2 - 2)
    ),
    a,
    y,
    t,
)


def need(test):
    if not test:
        raise ArithmeticError("invalid or inconclusive")


def bezier(poly, l, r, u, v):
    # Write polynomial on the affine unit square, transform powers to Bernstein.
    H = s.Poly(poly.as_expr().subs({a: l + (r - l) * a, y: u + (v - u) * y}), a, y)
    m, n = H.degree_list()
    A = s.Matrix(m + 1, n + 1, lambda i, j: H.nth(i, j))

    def mat(m):
        return s.Matrix(m + 1, m + 1, lambda i, j: s.Rational(comb(i, j), comb(m, j)))

    return mat(m) * A * mat(n).T


def positive(M, level, counts):
    if all(x > 0 for x in M):
        counts["leaf"] += 1
        counts["depth"] = max(counts["depth"], level)
        return
    need(level < 80 and min(M[0, 0], M[-1, 0], M[0, -1], M[-1, -1]) > 0)
    for L in split(M.rows - 1):
        positive((L * M).T, level + 1, counts)


@lru_cache(None)
def split(m):
    T = s.Matrix(m + 1, m + 1, lambda i, j: s.Rational(comb(i, j), 2**i))
    return T, T[::-1, ::-1]


def bound(poly, center, widths):
    # L1 Taylor bound on the whole box
    M = s.Poly(
        poly.as_expr().subs(
            {v: c + d * v for v, c, d in zip((a, y, t), center, widths)}
        ),
        a,
        y,
        t,
    )
    C = M.nth(0, 0, 0)
    R = sum(abs(q) for q in M.coeffs()) - abs(C)
    return C - R, C + R


def parse(data):
    need(set(data) == {"mass", "position", "low", "high"})
    need(
        all(
            isinstance(v, str) and re.fullmatch(r"[01]\.[0-9]{15}", v)
            for v in data.values()
        )
    )
    return [s.Rational(data[k]) for k in ("mass", "position", "low", "high")]


def check(data):
    A, Y, L, U = parse(data)
    half = s.Rational(1, 2)
    lo = s.Rational(1, 4)
    delta = s.Rational(1, 1000)
    need(delta < A < half - delta and lo + delta < Y < 1 - delta)
    need(1 < L < U < 2 and U - L <= s.Rational(1, 10**14))
    need(P(A, Y, L) < 0 and P(A, Y, U) > 0)
    # Exclude any optimizer outside a small open box around (A,Y).
    counts = Counter()
    base = P.eval(t, L)
    for rect in [
        (0, A - delta, lo, 1),
        (A + delta, half, lo, 1),
        (A - delta, A + delta, lo, Y - delta),
        (A - delta, A + delta, Y + delta, 1),
    ]:
        positive(bezier(base, *rect), 0, counts)
    positive(bezier(P.eval(t, U), 0, half, lo, 1), 0, counts)
    center = (A, Y, (U + L) / 2)
    widths = (delta, delta, (U - L) / 2)
    Haa, Hay, Hyy = [
        bound(P.diff(x).diff(v), center, widths) for x, v in [(a, a), (a, y), (y, y)]
    ]
    need(Haa[0] > 0 and Hyy[0] > 0 and Haa[0] * Hyy[0] > max(abs(x) for x in Hay) ** 2)
    print("Bernstein leaves", counts["leaf"], "depth", counts["depth"])
    print("strict Hessian bounds", Haa[0] > 0, Hyy[0] > 0)
    print("C4(log 4)", data["low"], data["high"])


def controls(data):
    bad = []
    for k in data:
        bad.append(dict(data, **{k: "0.200000000000000"}))
    bad.extend(
        [
            dict(data, high=data["low"]),
            dict(data, position="nan"),
            dict(data, mass=False),
            dict(data, extra="0"),
            dict(data, low="1.426042447598687", high="1.426042447598688"),
        ]
    )
    for x in bad:
        try:
            check(x)
        except ArithmeticError:
            continue
        raise ArithmeticError("accepted wrong input")
    print("altered inputs rejected", len(bad))


if __name__ == "__main__":
    data = json.loads(Path("four.json").read_text())
    check(data)
    controls(data)
