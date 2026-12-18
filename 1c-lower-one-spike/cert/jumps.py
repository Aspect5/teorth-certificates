"""Independent 1c check using the jumps of the derivatives of a compact spline."""

from collections import defaultdict
from fractions import Fraction
from math import comb, factorial
from pathlib import Path
import sys

Q = Fraction
X = 1 << 181
D = 28
Y = (1 << 205) * X**D
N = 2*D + 1
F = factorial(N)


def need(ok, what):
    if not ok:
        raise ArithmeticError(what)


def positive(c, width, lower):
    # Clear (1+z)^degree after substituting u = width*z/(1+z), z >= 0.
    d = len(c)-1
    a = [v * width**i * lower.denominator for i, v in enumerate(c)]
    a[0] -= lower.numerator
    for i in range(d+1):
        need(sum(a[j]*comb(d-j, i-j) for j in range(i+1)) >= 0, ("negative", width, i))


def shift(c, dist):
    power = [dist**k for k in range(len(c))]
    return [sum(c[k]*comb(k, j)*power[k-j] for k in range(j, len(c))) for j in range(len(c))]


def verify(path):
    with open(path) as f:
        need(f.readline().split() == ["120", "205", "14"], "format")
        rows = [list(map(int, line.split())) for line in f]
    need(len(rows) == 14 and len(rows[-1]) == 2, "piece count")
    starts = [-1, 1] + [row[0] << 61 for row in rows] + [X+1]
    fun = [[Y << 180], [0]] + [[v * X**(D-j) for j, v in enumerate(row[1:])] for row in rows]
    jumps = [[0]*(D+1) for t in starts]
    mass = 0
    for i, c in enumerate(fun):
        width = starts[i+1] - starts[i]
        need(width > 0 and 0 < len(c) <= D+1, "mesh")
        positive(c, width, Q(0))
        end = shift(c, width)
        for j, v in enumerate(c):
            mass += v * width**(j+1) * (F//(j+1))
            jumps[i][j] += v * factorial(j)
            jumps[i+1][j] -= end[j] * factorial(j)
    mass = Q(mass, X*Y*F)
    lower = Q(rows[-1][1], 1 << 205) - Q(1, 10**39)
    event = defaultdict(lambda: [0]*(N+1))
    event[0]
    event[X]
    for i, a in enumerate(jumps):
        for k in range(i+1, len(starts)):
            q = event[starts[k] - starts[i]]
            for j, left in enumerate(a):
                for l, right in enumerate(jumps[k]):
                    n = j+l+1
                    q[n] += (-1 if l % 2 == 0 else 1) * left * right * (F//factorial(n))
    c = [0]*(N+1)
    grid = sorted(event, reverse=True)
    count = 0
    sample = []
    norm = X*Y*Y*F
    for a, b in zip(grid, grid[1:]):
        c = [q+p for q, p in zip(c, event[a])]
        if a <= X:
            positive(c, a-b, lower * norm)
            count += 1
            for lag in [a, Q(a+b, 2)]:
                sample.append((Q(lag, X), Q(sum(v * (a-lag)**j for j, v in enumerate(c)), norm)))
        c = shift(c, a-b)
    need(count == 52 and grid[-1] == 0, "lag partition")
    sample.append((Q(0), Q(c[0], norm)))
    score = lower / mass**2
    need(Q("0.41037819572251545662095970544342518574364") <= score, "score")
    print("intervals", count, "integer_coefficients", count*(N+1))
    return mass, score, sample


if __name__ == "__main__":
    mass, score, _ = verify(sys.argv[1])
    print("exact_mass", mass, "exact_ratio", score)
