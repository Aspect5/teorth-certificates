"""Integer certificate for projected sum and difference sets."""

import argparse
from bisect import bisect_right
from collections import defaultdict
from fractions import Fraction
from functools import cache
import json
from math import gcd


UNIT = 1 << 224
WEIGHTS = (160814664506104, 160887272773990)
SCALE = 10**15
OLD_E = Fraction("1.2725583638973319")
OLD_A = Fraction("1.21418142509597427")


def div(num, den, up):
    return (num + den - 1) // den if up else num // den


def mult(x, y, up):
    return div(x * y, UNIT, up)


def power(x, n, up):
    res = UNIT
    while n:
        if n % 2:
            res = mult(res, x, up)
        n //= 2
        x = mult(x, x, up)
    return res


def bigpower(x, n, up):
    """Return a directed bound a * 2**e on (x/UNIT)**n."""
    def product(v, w):
        z = v[0] * w[0]
        shift = max(0, z.bit_length() - 224)
        return div(z, 1 << shift, up), v[1] + w[1] + shift

    acc = (1, 0)
    term = (x, 1 - UNIT.bit_length())
    while n:
        if n % 2:
            acc = product(acc, term)
        n //= 2
        term = product(term, term)
    return acc


def cost(uv):
    return uv[0] * WEIGHTS[0] + uv[1] * WEIGHTS[1]


@cache
def tables(u, sign):
    digits = {4 * i + 5 * j for i in range(u // 4 + 1)
              for j in range((u - 4 * i) // 5 + 1)}
    line = {}
    for a in digits:
        for b in digits:
            v = a + sign * b
            line[v] = min(a + b, line.get(v, 2 * u + 1))
    pairs = {}
    for i, x in line.items():
        for j, y in line.items():
            v = 71 * i + 72 * j
            if v not in pairs or cost((x, y)) < cost(pairs[v]):
                pairs[v] = (x, y)
    return pairs


def masses(table, numerator, denominator, up):
    # The weight base is 1 - 1/(denominator * SCALE).
    b = denominator * SCALE
    root = div((b - 1) * UNIT, b, up)
    powers = []
    for i, w in enumerate(WEIGHTS):
        step = power(root, w * numerator, up)
        col = [UNIT]
        for _ in range(max(t[i] for t in table.values())):
            col.append(mult(col[-1], step, up))
        powers.append(col)
    return {z: mult(powers[0][s], powers[1][t], up) for z, (s, t) in table.items()}


def bins(table, weights, stride):
    values = defaultdict(lambda: [0, 0])
    for z, c in table.items():
        if z + stride in table:
            inc = cost(table[z + stride]) - cost(c)
            row = values[inc]
            row[0] += weights[z]
            row[1] += weights[z + stride]
    return values


def overlap(table, weights, a, b):
    # Sum min(w[i+b] w[j], w[i] w[j+a]) in units of UNIT**2.
    h = bins(table, weights, a)
    keys = sorted(h)
    left = [0]
    right = [0]
    for k in keys:
        left.append(left[-1] + h[k][0])
        right.append(right[-1] + h[k][1])
    total = 0
    for inc, (w0, w1) in bins(table, weights, b).items():
        p = bisect_right(keys, inc)
        total += w1 * left[p] + w0 * (right[-1] - right[p])
    return total


def certify(a, b, r, n, u=220, base=None):
    if not (0 < a < b and gcd(a, b) == 1):
        raise ValueError("outer coefficients must be positive, increasing and coprime")
    if r <= 1 or n <= 0 or n % r.denominator:
        raise ValueError("invalid exponent or block length")
    max_digit = 143 * u * (a + b)
    if base is None:
        base = 2 * max_digit + 1
    if base <= 2 * max_digit:
        raise ValueError("base too small for unique difference words")

    p, q = r.numerator, r.denominator
    s, d = tables(u, 1), tables(u, -1)
    s_hi = sum(masses(s, q, q, True).values())
    d_lo = sum(masses(d, p, q, False).values())
    saved = overlap(s, masses(s, q, q, False), a, b)
    d_hi = masses(d, p, q, True)
    lost = [overlap(d, d_hi, k * a, k * b) for k in range(1, (max(d) - min(d)) // b + 1)]
    z_s = div(s_hi**2 - saved, UNIT, True)
    z_d = (d_lo**2 - sum(lost)) // UNIT
    if min(z_s, z_d) <= UNIT:
        raise ValueError("partition bound not greater than one")

    cap = 2 * u * sum(WEIGHTS)
    shells = (n * cap + 1)**2
    md, ed = bigpower(z_d, n, False)
    ms, es = bigpower(z_s, n // q * p, True)
    # Numerator >= 2**(bits-1); denominator < 2**bits.
    margin = ed - es + md.bit_length() - 1 - (ms * shells).bit_length()
    theta = 2 - 1 / r
    return {
        "a": a, "b": b, "u": u, "base": base, "N": n, "r": str(r),
        "theta": str(theta), "old_e": str(OLD_E), "old_a": str(OLD_A),
        "gain_e": str(r - OLD_E), "gain_a": str(theta - OLD_A),
        "D1_count": len(d), "S1_count": len(s), "D1_lower": d_lo, "S1_upper": s_hi,
        "S_saved_lower": saved, "D_losses_upper": lost, "unit": UNIT,
        "D_lower": z_d, "S_upper": z_s, "cost_cap": cap, "shell_cap": shells,
        "D_power_lower": [md, ed], "S_power_upper": [ms, es],
        "margin_bits_lower": margin,
        "strict": margin >= 0 and r > OLD_E and theta > OLD_A,
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("a", type=int)
    parser.add_argument("b", type=int)
    parser.add_argument("r", type=Fraction)
    parser.add_argument("--n", type=int, default=10**21)
    parser.add_argument("--u", type=int, default=220)
    parser.add_argument("--base", type=int)
    result = certify(**vars(parser.parse_args()))
    print(json.dumps(result, sort_keys=True))
    if not result["strict"]:
        raise SystemExit(1)
