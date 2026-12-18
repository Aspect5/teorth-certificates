"""Direct finite type-class comparison using integer binary logarithms."""

import json
import sys
from fractions import Fraction
from math import lcm


def binary_log(a, b, bits):
    if not a >= b > 0:
        raise ValueError("nonpositive frequency")
    k = (a // b).bit_length() - 1
    scale = 1 << (2 * bits + 16)
    lo, rem = divmod(a * scale, b << k)
    hi = lo + bool(rem)
    for _ in range(bits):
        bit = lo * lo >= 2 * scale * scale
        k = 2 * k + bit
        lo = lo * lo // (scale << bit)
        hi = (hi * hi + (scale << bit) - 1) // (scale << bit)
    if not scale <= lo <= hi <= scale * 4:
        raise ArithmeticError("log remainder")
    return k, k + 2


def audit(filename, slopes, bits):
    with open(filename) as f:
        d = json.load(f)
    if "multiplicities" in d:
        data, factors = d["points"], d["multiplicities"]
    else:
        data = [[(v["x"], v["y"], int(v["num"])) for v in d["points"]]]
        factors = [1]
    if len(data) != len(factors) or not data:
        raise ValueError("no blocks")
    sizes = [sum(v[2] for v in law) for law in data]
    common = lcm(*sizes) * (1 << bits)
    lower = [0] * (slopes + 1)
    upper = [0] * (slopes + 1)
    penalty = 0
    lengths = []
    for atoms, factor, mass in zip(data, factors, sizes):
        n = factor * common
        if n < 1 or n % mass or type(factor) is not int:
            raise ValueError("block length")
        lengths.append(n)
        penalty += len(atoms) * (n + 1).bit_length()
        for j, (a, b) in enumerate([(1, -1), (1, 0), (0, 1), (1, 1), (1, 2)][: slopes + 1]):
            freq = {}
            for x, y, t in atoms:
                if any(type(i) is not int for i in (x, y, t)) or t < 1:
                    raise ValueError("invalid atom")
                digit = a * x + b * y
                freq[digit] = freq.get(digit, 0) + t * (n // mass)
            if max(freq) - min(freq) >= 256 or sum(freq.values()) != n:
                raise ValueError("base or count")
            if j == 0 and len(freq) != len(atoms):
                raise ValueError("difference not injective")
            for count in freq.values():
                lo, hi = binary_log(n, count, bits)
                lower[j] += lo * count
                upper[j] += hi * count
    if min(lower[1:]) <= 0:
        raise ValueError("trivial law")
    print(
        filename,
        "log_bits",
        bits,
        "block_bit_lengths",
        [n.bit_length() for n in lengths],
        "penalty_bits",
        penalty,
    )
    return (
        Fraction(lower[0] - (penalty << bits), max(upper[1:])),
        Fraction(upper[0], max(lower[1:])),
        lower,
        upper,
        penalty,
    )


def check(problem, before, after, target, bits):
    slopes = {"3b": 3, "3c": 4}[problem]
    claimed = Fraction(target)
    _, old, *_ = audit(before, slopes, bits)
    new, _, lo, hi, penalty = audit(after, slopes, bits)
    gap = lo[0] - (penalty << bits) - claimed * max(hi[1:])
    print("floor_log2_count_margin", gap // (1 << bits))
    print("floor_gain_times_10^90", (new - old) * 10**90 // 1)
    if not old < claimed < new:
        raise ValueError("old entropy ratio < target < finite ratio required")


if __name__ == "__main__":
    check(*sys.argv[1:5], int(sys.argv[5]))
