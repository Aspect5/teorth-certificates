"""Rational verification of the doubled-circle inequalities in WINDOW.md."""

import json
import sys
from fractions import Fraction as Q
from functools import lru_cache
from math import comb, factorial, isqrt, lcm
from pathlib import Path


def check(ok, name):
    if not ok:
        raise ArithmeticError(name)


def ceil(x):
    return -((-x) // 1)


def sqrt_up(x):
    return Q(isqrt((x * 10**36) // 1) + 1, 10**18)


@lru_cache(maxsize=None)
def trig(z, cosine=False):
    check(abs(z) < 73, "Taylor range")
    val = sum((-1) ** (j // 2) * z**j / factorial(j) for j in range(0 if cosine else 1, 265, 2))
    error = abs(z) ** 265 / factorial(265)
    return Q((val - error) * 10**20 // 1, 10**20), Q(ceil((val + error) * 10**20), 10**20)


def chebyshev(weights):
    result = [Q(0)] * len(weights)
    prev, cur = [], [1]
    for w in weights:
        for i, h in enumerate(cur):
            result[i] += w * h
        following = [0] + [(2 if prev else 1) * h for h in cur]
        for i, h in enumerate(prev):
            following[i] -= h
        prev, cur = cur, following
    return result


def positive(poly, lo, hi):
    # Change to the Bernstein basis once, then bisect with integer additions.
    n = len(poly) - 1
    c = [
        sum(poly[i] * comb(i, j) * lo ** (i - j) for i in range(j, n + 1)) * (hi - lo) ** j
        for j in range(n + 1)
    ]
    b = [sum(c[j] * Q(comb(i, j), comb(n, j)) for j in range(i + 1)) for i in range(n + 1)]
    den = lcm(*(v.denominator for v in b))
    stack = [([int(v * den) for v in b], 0)]
    leaves = 0
    while stack:
        row, d = stack.pop()
        if min(row) >= 0:
            leaves += 1
            continue
        check(row[0] >= 0 and row[-1] >= 0 and d < 32, "polynomial sign")
        left, right = [], []
        for i in reversed(range(n + 1)):
            left.append(row[0] << i)
            right.append(row[-1] << i)
            row = [p + q for p, q in zip(row, row[1:])]
        stack.extend(((left, d + 1), (right[::-1], d + 1)))
    return leaves


def envelope(row, caps, width):
    *weights, h = [Q(c, 10**10) for c in row]
    check(h >= 0 and len(weights) == len(caps) + 1, "dual size")
    base = [-c for c in chebyshev(weights)]
    edges = [-1, Q("-.145"), 1 - 4 * width, 1 - width, 1]
    check(edges == sorted(edges), "piece order")
    count = 0
    for j, (left, right) in enumerate(zip(edges, edges[1:])):
        p = base.copy()
        if j == 1:
            p[0] += Q(3, 4) - 3 * width
            p[1] -= Q(3, 4)
        if j == 3:
            p[0] += h * (1 / width - 1)
            p[1] -= h / width
        count += positive(p, Q(left), Q(right))
    intercept = weights[0] - sum(abs(w) * v for w, v in zip(weights[1:], caps))
    print("bernstein_leaves", count, "intercept", intercept, "slope", h)
    return intercept, h


def parameters(m, rows):
    x, r, B = Q("4.4934"), Q(".015"), Q(36)
    check(Q(".4107") < m < Q(".4107671442"), "target")

    # Machin identity and alternating remainders.
    def atan(n):
        y = sum(Q((-1) ** j, (2 * j + 1) * n ** (2 * j + 1)) for j in range(10))
        return y, y + Q(1, 21 * n**21)

    a, b = atan(5)
    c, d = atan(239)
    check(Q("1.398") < 2 * (16 * a - 4 * d) / x < 2 * (16 * b - 4 * c) / x < Q("1.399"), "period")
    check(2 * (16 * a - 4 * d) / x - Q(".383") - r > 1, "opposite lift separation")
    cap2 = [1 - 2 * m + 2 * m * trig(x * j)[1] / (x * j) for j in range(1, 17)]
    caps = list(map(sqrt_up, cap2))
    delta = cap2[0]
    v = [33, 87, 130, 130, 87, 33]
    p = [
        Q((2 if i else 1) * sum(y * z for y, z in zip(v, v[i:])), sum(v) ** 2)
        for i in range(len(v))
    ]
    check(sum(p) == 1 and min(p) > 0, "kernel")
    check(sum(w * (x * i) ** 2 for i, w in enumerate(p)) <= 2 * B, "curvature")
    u = p[0] + sum(p[j] * caps[j - 1] for j in range(2, len(p)))
    U = Q(".406")
    check(Q(".4") < u < u + p[1] * caps[0] < U, "uniform cap")
    width = (x * r) ** 2 / 2
    check(trig(x * Q(".383"), True)[1] < Q("-.145"), "dual cutoff")
    lines = [envelope(row, caps, width) for row in rows]

    def cost(z):
        return 1 - trig(x * z, True)[1]

    b = cost(r)
    e = 4 * m * r / 3
    j = 1 - 2 * m + e - delta / b
    check(0 < b < 1 and j > Q(".17"), "central weight")
    gap = j - u * u - (u * p[1]) ** 2 / (1 / b - p[1] ** 2)
    check(0 < delta and 1 / b > p[1] ** 2, "completion of square")
    check(2 * r * r < Q(".022") ** 2 and Q(".375") + Q(".022") < Q(".398"), "width")
    check(delta < e * cost(Q(".028")), "unfolded near excess")
    check(cost(Q(".353")) > Q(1, 2), "unfolded far excess")
    check(cost(Q(".27")) > Q(1, 2), "lift separation")
    check(cost(Q(".37")) > Q("7.9") * Q(".37") ** 2, "cross curvature")
    check(2 * (1 - 150 * Q(".05") ** 2) * (1 - B * (r + Q(".025")) ** 2) > 1, "small two windows")
    check(150 < 1 / (4 * r * r) and B < 1 / (4 * r * r), "two windows curvature")
    check(Q(3, 2) * (1 - B * (2 * r) ** 2) > 1, "one active")
    check(3 * U / 4 <= Q(".34") * (1 - B * (2 * r) ** 2), "overlapping windows")
    for low, radius in [(Q(".34"), Q(".05")), (Q(".366"), Q(".12"))]:
        check(
            U / (1 - B * (r + radius / 2) ** 2) - low <= low * (1 - B * radius**2),
            "separated windows",
        )
    print("m", m, "delta", delta, "b", b, "u", u, "J", j)
    return x, r, B, u, delta, b, e, lines, gap


def verify(m, file="candidates/duals.json"):
    rows = json.loads(Path(file).read_text())
    x, r, B, u, delta, b, e, lines, gap = parameters(m, rows)
    alpha = Q("7.9") / b
    inner = e + delta / (1 - trig(x * Q(".098"), True)[1])
    check(Q(".406") - Q(".17") < Q(".24"), "gap range")
    check(Q("1.399") / 2 - Q(".375") + 3 * r < Q(".37") < Q(".398"), "rectangle diameter")
    check(Q(".375") - 2 * r - r - Q(".055") > Q(".27"), "rectangle test")
    check(Q(".375") - r - Q(".022") > Q(".27"), "single lift")
    check(Q("1.052") ** 2 > Q(4, 5) ** 2 * Q(6, 5) ** 3, "peak of factor")
    worst = {}
    counts = {}
    margins = []
    for idx in range(2400):
        g, top = Q(idx, 10000), Q(idx + 1, 10000)
        a = max(Q(".17"), u - top)
        excess = top / (1 - B * r * r)
        mult = min(Q("1.052"), 1 + excess / (2 * a)) / a
        lam = 4 * B * r * r if a >= Q(".34") else B / 150
        cap = (2 * e + 2 * delta) * mult
        branch = "ordinary" if a < Q(".34") else "middle"
        extra = 0
        if a >= Q(".366"):
            branch = "double"
            guard = max(d + h * a for d, h in lines)
            check(guard > 0, "guard")
            q = a - delta / (2 * guard)
            check(0 < q < 2 * m and excess < q, "primary mass")
            scale = 1 + excess / q
            check(r * r * scale < Q(".022") ** 2, "primary window")
            cap = max(inner * mult, (e + 2 * delta) * scale * sqrt_up(scale) / q)
            var = r * r * excess / q
            k = (q / (2 * m)) ** 2 / 3
            err = (delta / m) ** 2 / (Q(".04") * k)
            k *= Q(".99")
            check(Q(".11") * q / (2 * m) < Q(".055"), "test radius")
            check(k * Q(".11") ** 2 - var - err > 1 / alpha, "large arc")
            extra = (1 + 2 * alpha * (var + err)) ** 2 / (2 * alpha * k)
        check(cap < a, "nonnegative coefficient")
        margin = gap + (1 - lam) * u * g - (1 - u) * cap - extra
        margins.append(margin)
        counts[branch] = counts.get(branch, 0) + 1
        if branch not in worst or margin < worst[branch][0]:
            worst[branch] = margin, idx
    for branch, (val, idx) in worst.items():
        print(
            branch,
            "bands",
            counts[branch],
            "worst_index",
            idx,
            "floor_margin_1e18",
            val * 10**18 // 1,
        )
    check(min(t[0] for t in worst.values()) > 0, "nonpositive gap")
    return margins


if __name__ == "__main__":
    verify(Q(sys.argv[1]))
