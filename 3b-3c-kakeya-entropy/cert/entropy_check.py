"""Outward integer enclosures. No optimizer, floating point or log library."""

import json
import sys
from collections import Counter
from fractions import Fraction
from functools import lru_cache
from pathlib import Path


def require(ok, message):
    if not ok:
        raise ValueError(message)


def read_law(path):
    data = json.loads(Path(path).read_text())
    if "denominator" in data:
        law = [(p["x"], p["y"], int(p["num"])) for p in data["points"]]
        require(sum(p[2] for p in law) == int(data["denominator"]), "normalization")
        return [law], [1]
    return data["points"], data["multiplicities"]


def bins(law, slopes):
    counts = [Counter() for _ in range(slopes + 1)]
    for x, y, w in law:
        require(all(type(v) is int for v in (x, y, w)) and w > 0, "invalid weight or point")
        for c, z in zip(counts, (x - y, x, y, x + y, x + 2 * y)):
            require(-128 < z < 128, "base-256 overflow")
            c[z] += w
    require(len(counts[0]) == len(law) and len(law) > 1, "difference collision")
    return counts


@lru_cache(maxsize=None)
def reduced(a, b, bits):
    # 2 atanh(a/b), 0 <= a/b <= 1/3. Round each power and division outwards.
    require(0 <= 3 * a <= b and b > 0, "log domain")
    if not a:
        return 0, 0
    scale = 1 << bits
    low, high = (a * scale) // b, -((-a * scale) // b)
    step_lo, step_hi = (a * a * scale) // (b * b), -((-a * a * scale) // (b * b))
    lsum = hsum = 0
    for j in range(bits // 3 + 2):
        lsum += low // (2 * j + 1)
        hsum -= (-high) // (2 * j + 1)
        low = low * step_lo >> bits
        high = -((-high * step_hi) >> bits)
    # Remaining sum (including the factor two) <= 2 * high / (1 - 1/9).
    return 2 * lsum, 2 * hsum + (9 * high + 3) // 4


def entropy(c, bits):
    total = sum(c.values())
    lo = hi = 0
    ln2_lo, ln2_hi = reduced(1, 3, bits)
    for w in c.values():
        exponent = (total // w).bit_length() - 1
        m = w << exponent
        a, b = reduced(total - m, total + m, bits)
        lo += w * (a + exponent * ln2_lo)
        hi += w * (b + exponent * ln2_hi)
    return lo // total, -((-hi) // total)


def enclose(laws, weights, slopes, bits):
    require(len(laws) == len(weights) > 0, "law count")
    require(all(type(w) is int and w > 0 for w in weights), "digit counts")
    groups = [bins(law, slopes) for law in laws]
    bounds = []
    for col in zip(*groups):
        intervals = [entropy(c, bits) for c in col]
        bounds.append(
            tuple(sum(w * pair[j] for w, pair in zip(weights, intervals)) for j in (0, 1))
        )
    dlo, dhi = bounds[0]
    mlo, mhi = (max(x[j] for x in bounds[1:]) for j in (0, 1))
    require(mlo > 0, "zero denominator")
    return Fraction(dlo, mhi), Fraction(dhi, mlo), bounds


def decimal(r, digits, up=False):
    t = r * 10**digits
    v = -((-t) // 1) if up else t // 1
    return f"{v // 10**digits}.{v % 10**digits:0{digits}d}"


def check(problem, baseline, candidate, target, digits):
    slopes = {"3b": 3, "3c": 4}[problem]
    bits = (digits + 12) * 10 // 3
    results = []
    for path in (baseline, candidate):
        laws, mult = read_law(path)
        lo, hi, _ = enclose(laws, mult, slopes, bits)
        print(path, "support", list(map(len, laws)), "bits", bits)
        print("lo", decimal(lo, digits), "hi", decimal(hi, digits, True))
        results.append((lo, hi))
    gap = results[1][0] - results[0][1]
    print("floor_gap_scaled", gap * 10**digits // 1, "scale10", digits)
    require(results[0][1] < Fraction(target) < results[1][0], "strict comparison")
    print(problem, "target", target)


if __name__ == "__main__":
    check(*sys.argv[1:5], int(sys.argv[5]))
