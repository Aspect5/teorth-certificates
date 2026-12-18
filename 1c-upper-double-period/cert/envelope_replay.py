"""Independent grid and curvature proof for the three cosine envelopes."""

import json
from fractions import Fraction
from math import isqrt
from pathlib import Path


def node(a, d, row, width):
    # d^k T_k(a/d) follows an integral recurrence.
    u, v = width.numerator, width.denominator
    f = max(0, 3 * (d - a) * v - 12 * d * u) * u if 200 * a > -29 * d else 0
    window = max(0, d * u - (d - a) * v) * 4 * v
    den = 4 * d * u * v
    t0, t1 = 1, a
    y = d * row[0] + a * row[1]
    for weight in row[2:-1]:
        t0, t1 = t1, 2 * a * t1 - d * d * t0
        y = d * y + weight * t1
    scale = d ** (len(row) - 2)
    return (10**10 * f - row[-1] * window) * scale - den * y, den * scale


def replay(row):
    if len(row) != 18 or row[-1] < 0 or any(type(c) is not int for c in row):
        raise ValueError("bad polynomial")
    width = Fraction(44934 * 15, 10000 * 1000) ** 2 / 2
    bound = sum(abs(c) * j * j * (j * j - 1) // 3 for j, c in enumerate(row[:-1]))
    grid = isqrt(bound // 8000) + 1
    minimum = None
    for i in range(-grid, grid + 1):
        slack, den = node(i, grid, row, width)
        if minimum is None or slack < minimum:
            minimum, worst = slack, i
    val = Fraction(minimum, den)
    for t in (Fraction(-29, 200), 1 - 4 * width, 1 - width):
        val = min(val, Fraction(*node(t.numerator, t.denominator, row, width)))
    lower = (val - Fraction(bound, 8 * grid**2)) / 10**10
    print(
        "grid",
        grid,
        "worst_grid_node",
        Fraction(worst, grid),
        "scaled_curvature",
        bound,
        "floor_lower_1e15",
        lower * 10**15 // 1,
    )
    if lower <= 0:
        raise ArithmeticError("interpolation slack")


if __name__ == "__main__":
    for coeffs in json.loads(Path("candidates/duals.json").read_text()):
        replay(coeffs)
