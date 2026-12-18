"""Exact autocorrelation by integrating each intersecting polynomial pair."""

from collections import defaultdict
from fractions import Fraction as Q
from math import comb, factorial, lcm
from pathlib import Path
import json
import sys


def check(test, detail):
    if not test:
        raise ValueError(detail)


def load(path):
    if path.endswith(".json"):
        data = json.loads(Path(path).read_text())
        s = Q(data["s"])
        pieces = [(Q(a), Q(b), list(map(Q, c))) for a, b, c in data["pieces"]]
        lower = Q(data["T"]) - Q(data["margin"])
    else:
        rows = [list(map(int, line.split())) for line in Path(path).read_text().splitlines()]
        (xb, yb, count), *rows = rows
        check(len(rows) == count and len(rows[-1]) == 2, "profile shape")
        s = Q(1, 2**180)
        ends = [Q(a[0], 2**xb) for a in rows] + [1 + s / 2]
        pieces = [(a, b, [Q(c, 2**yb) for c in row[1:]])
                  for a, b, row in zip(ends, ends[1:], rows)]
        lower = pieces[-1][-1][0] - Q(1, 10**39)
    return [(-s / 2, s / 2, [1 / s])] + pieces, lower


def scale(pieces):
    # u = X*x. On [l,r), f(x) = sum c_j (u-l)^j / Y.
    x = lcm(*(p.denominator for a, b, _ in pieces for p in (a, b)))
    y = lcm(*((c / x**j).denominator for _, _, f in pieces for j, c in enumerate(f)))
    items = [(int(a*x), int(b*x), [int(c*y / x**j) for j, c in enumerate(f)])
             for a, b, f in pieces]
    return x, y, items


def affine(c, a, b):
    """Coefficients of P(a + b*z)."""
    result = [0] * len(c)
    for j, v in enumerate(c):
        if v:
            for i in range(j, -1, -1):
                result[i] += v * comb(j, i)
                v *= a
    for j in range(len(c)):
        result[j] *= b**j
    return result


def bernstein(c, a, b):
    d = len(c) - 1
    norm = factorial(d)
    v = [t * (norm // comb(d, k)) for k, t in enumerate(affine(c, a, b - a))]
    return [sum(comb(i, j) * v[j] for j in range(i + 1)) for i in range(d + 1)]


def events(items, x, n, factor):
    changes = defaultdict(lambda: [0] * (n + 1))
    changes[0]
    changes[x]
    fac = [factorial(i) for i in range(n + 1)]
    for idx, (a, b, f) in enumerate(items):
        for u, v, g in items[idx:]:
            if u - b >= x:
                continue
            # Primitive sum_k (-1)^k f^(k)(t) G_(k+1)(t+lag),
            # where G_j integrates g j times with zero constants at u.
            def primitive(left, offset):
                poly = [0] * (n + 1)
                for k in range(len(f)):
                    df = [c * (fac[j] // fac[j-k]) for j, c in enumerate(f) if j >= k]
                    ig = [c * fac[j] * (factor // fac[j+k+1]) for j, c in enumerate(g)]
                    sign = (-1)**k
                    if left:
                        mult = sign * sum(c * offset**j for j, c in enumerate(df))
                        for j, c in enumerate(ig):
                            poly[j+k+1] += mult * c
                    else:
                        mult = sign * sum(c * offset**(j+k+1) for j, c in enumerate(ig))
                        for j, c in enumerate(df):
                            poly[j] += mult * c
                return affine(poly, a+offset-u if left else u+offset-a, 1 if left else -1)

            for lo, hi, fixed, offset, sign in [
                (u-b, v-b, True, b-a, 1), (v-b, v-a, False, v-u, 1),
                (u-a, v-a, True, 0, -1),
            ]:
                lo, hi = max(0, lo), min(x, hi)
                if lo < hi:
                    for i, c in enumerate(primitive(fixed, offset)):
                        changes[lo][i] += sign * c
                        changes[hi][i] -= sign * c
    return changes


def floor_str(value, digits=55):
    m = (value.numerator * 10**digits) // value.denominator
    return f"{'-' if m < 0 else ''}{abs(m) // 10**digits}.{abs(m) % 10**digits:0{digits}}"


def certify(vals, floor, depth=0):
    if min(vals) >= floor or min(vals[0], vals[-1]) < floor or depth == 12:
        return min(vals), 1, depth
    # de Casteljau at 1/2. Round down at every step, preserving lower bounds.
    left, right = [vals[0]], [vals[-1]]
    while len(vals) > 1:
        vals = [(a+b) // 2 for a, b in zip(vals, vals[1:])]
        left.append(vals[0])
        right.append(vals[-1])
    a, na, da = certify(left, floor, depth+1)
    b, nb, db = certify(right[::-1], floor, depth+1)
    return min(a, b), na+nb, max(da, db)


def verify(path):
    pcs, lower = load(path)
    x, y, items = scale(pcs)
    mass = Q(0)
    end = items[0][0]
    for a, b, f in items:
        check(end <= a < b and f, ("support", a, b))
        check(min(bernstein(f, 0, b - a)) >= 0, ("negative density", a, b))
        mass += sum(Q(v * (b-a)**(i+1), (i+1)*x*y) for i, v in enumerate(f))
        end = b
    check(mass > 0, "zero mass")
    n = 2 * max(len(f) for _, _, f in items) - 1
    factor = factorial(n)
    changes = events(items, x, n, factor)
    grid = sorted(changes)
    c = [0] * (n + 1)
    denom = x * y**2 * factor**2
    minimum = None
    leaves = depth = 0
    required = -(-lower.numerator * denom // lower.denominator)
    for a, b in zip(grid, grid[1:]):
        for j, v in enumerate(changes[a]):
            c[j] += v
        vals = bernstein(c, a, b)
        m, count, d = certify(vals, required)
        if m < required:
            for k in range(17):
                point = Q(a*(16-k)+b*k, 16)
                exact = sum(Q(v, x*y*y*factor) * point**j for j, v in enumerate(c))
                if exact < lower:
                    print("counterexample", point / x, "actual_minus_requested_floor",
                          floor_str(exact - lower, 70))
                    break
        leaves += count
        depth = max(depth, d)
        if minimum is None or m < minimum:
            minimum = m
            worst = (a, b, vals.index(min(vals)))
    margin = Q(minimum, denom) - lower
    ratio = lower / mass**2
    ref = Q(json.loads(Path("sources/sag.json").read_text())["bound"])
    print(path, "pieces", len(items), "degree", n, "cells", len(grid)-1,
          "leaves", leaves, "depth", depth, "coefficients", leaves*(n+1), "X", x, "worst", worst)
    print("mass_floor", floor_str(mass), "bernstein_slack_floor", floor_str(margin, 68))
    print("ratio_floor", floor_str(ratio), "delta_floor", floor_str(ratio - ref))
    check(margin >= 0, ("lower certificate", worst))
    if path.endswith(".json"):
        check(ratio == ref, "published fraction")
    else:
        check(ratio > ref, "record")
    return ratio


if __name__ == "__main__":
    for filename in sys.argv[1:]:
        verify(filename)
