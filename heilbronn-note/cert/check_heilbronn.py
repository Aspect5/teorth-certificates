"""Exact certificate checks for the 65-position determinant and the lift sieve."""

from collections import Counter, defaultdict
from fractions import Fraction as F
from itertools import combinations, permutations, product
import json
from math import comb, gcd, isqrt, prod
from pathlib import Path
from random import Random


DESIGN = json.loads(Path("k65.json").read_text())
PERMS = tuple(permutations(range(3)))
M = 64


def sign(perm):
    return (-1) ** sum(i > j for i, j in combinations(perm, 2))


def expand(patched=True):
    # Expand 3A, 3B, C over the conjugate basis. Each term has a coefficient,
    # a power of beta and a power of a primitive cube root zeta.
    layers = [defaultdict(list) for _ in range(3)]
    for i, row in enumerate("ABC"):
        for block, word, weight in DESIGN[row]:
            for k in range(3):
                rotated = word[-k:] + word[:-k]
                for j in range(3 if i < 2 else 5):
                    pos = 5 * block + (j if i < 2 else 4 - j)
                    assert 0 <= pos <= M
                    e = -j if i < 2 else j
                    layers[i][pos].append((rotated, weight, e, k * e))
    if patched:
        for pos, weight in DESIGN["patches"]:
            layers[2][pos].append(("222", weight, 0, 0))
    sums = defaultdict(lambda: [0, 0, 0])
    for i, left in layers[0].items():
        for j, right in layers[1].items():
            for factors in product(left, right, layers[2].get(M - i - j, [])):
                w, c, b, z = zip(*factors)
                for p in PERMS:
                    key = tuple(w[t] for t in p), sum(b)
                    sums[key][sum(z) % 3] += sign(p) * prod(c)
    # Use zeta^2 + zeta + 1 = 0. Powers of beta remain formal.
    terms = {k: (a - c, b - c) for k, (a, b, c) in sums.items() if a != c or b != c}
    target = {}
    for t in product(PERMS, repeat=3):
        columns = tuple("".join(map(str, v)) for v in zip(*t))
        target[columns, 0] = 81 * prod(map(sign, t)), 0
    bad = sorted(k for k in terms.keys() | target.keys() if terms.get(k) != target.get(k))
    out = {"terms": len(terms), "target_terms": len(target), "mismatches": len(bad)}
    if bad:
        key = bad[0]
        out["counterexample"] = [key, terms.get(key), target.get(key)]
    return out


def fiber_polynomial():
    # [beta^2] x (x^r)^2 with x = a+c*beta+d*beta^2, beta^3 = lambda.
    terms = defaultdict(lambda: [0, 0, 0])
    for i, j, k in product(range(3), repeat=3):
        if (i + j + k) % 3 == 2:
            key = tuple((i, j, k).count(n) for n in range(3)) + ((i+j+k) // 3,)
            terms[key][(j + k) % 3] += 1
    reduced = {k: (x - z, y - z) for k, (x, y, z) in terms.items()}
    assert reduced == {(2, 0, 1, 0): (-1, -2), (1, 2, 0, 0): (-1, 1),
                       (0, 1, 2, 1): (2, 1)}
    return {str(k): v for k, v in reduced.items()}


def exponents():
    u = F(95, 32)
    w = M * u
    b = 2 + u
    h = 1 + M * (1 + b)
    j_min = (M - 4) * b
    q = 2 * h - 3 - F(4, 3) * w
    p = q + w / 3
    t = 3 * (h + q) - (h - 1)
    gamma = t / (t + 1)
    eta = 4 * gamma / (t + 2 * gamma)
    endpoint = 4 / (t + 2)
    assert (w, h, j_min, q, p, t) == (190, 383, F(2385, 8), F(1529, 3), 573, 2296)
    assert F(4, 2605) < eta == F(4, 2299) < endpoint == F(2, 1149)
    assert p == w / 3 + q and 3 + w + 3 * q - p == t / 2 + 1
    assert 2 * h - 2 * j_min - w == -F(81, 4)
    assert t / 2 + 1 - w - 2 * q == -F(181, 3)
    assert t + 2 * gamma + h - 3 * (h + q) - 3 == 2 * gamma - 2 < 0
    equal, two = [], []
    for i, j in product(range(M + 2), range(M + 1)):
        depth = i + j * b - 2 * (u * j + max(0, i - j - 1))
        equal.append(depth - 6)
        if j <= 4:
            two.append(depth - 3 - 2 * int(i + j > 0))
    assert max(equal) == max(two) == -3
    smaller_u = u - F(1, 192)
    diagonal = 1 + M * (3 - smaller_u) - 6
    smaller_q = q - F(1, 192)
    shortfall = 3 + w + 2 * smaller_q - w / 3 - (t - F(3, 192)) / 2 - gamma
    assert diagonal > -3 and shortfall < 0
    return {k: str(v) for k, v in {
        "u": u, "W": w, "b": b, "H": h, "J": j_min, "Q": q, "P": p, "T": t,
        "gamma": gamma, "fixed_eta": eta, "endpoint": endpoint,
        "listed": F(4, 2605), "endpoint_gain": endpoint - F(4, 2605),
        "equal_depth_pairs": len(equal), "equal_max": max(equal), "two_depth_pairs": len(two),
        "two_max": max(two), "short_kernel": 2*h - 2*j_min - w,
        "pair_at_limit": t/2 + 1 - w - 2*q, "triple_at_gamma": 2*gamma - 2,
        "reduced_u_diagonal": diagonal, "reduced_q_capacity_slack": shortfall,
    }.items()}


def field_product(x, y):
    out = [0] * 3
    for i, a in enumerate(x):
        for j, b in enumerate(y):
            out[(i + j) % 3] += a * b * 2 ** ((i + j) // 3)
    return tuple(c % 7 for c in out)


def column(label):
    # In F_7[beta]/(beta^3-2), beta^7 = 4*beta.
    conj = [tuple(a * pow(4, i * j, 7) % 7 for i, a in enumerate(label)) for j in range(3)]

    def monomial(word):
        z = (1, 0, 0)
        for x, count in zip(conj, word):
            for _ in range(int(count)):
                z = field_product(z, x)
        return z

    rows = [[0] * (M + 1) for _ in range(3)]
    for i, key in enumerate("ABC"):
        for block, word, weight in DESIGN[key]:
            v = monomial(word)
            if i != 2:
                for j in range(3):
                    rows[i][5 * block + j] += v[j] * weight
            else:
                for j in range(5):
                    trace = 3 * v[-j % 3] * 2 ** ((j + 2) // 3)
                    rows[i][5 * block + 4 - j] += weight * trace
    for j, w in DESIGN["patches"]:
        rows[2][j] += w * monomial("222")[0]
    scale = pow(3 * label[0], -1, 7)
    return [[c * scale % 7 for c in row] for row in rows]


def columns7():
    labels = product(range(1, 7), range(7), range(7))
    return {v: column(v) for v in labels}


def finite_checks(cols):
    native = [list(map(int, line.split())) for line in Path("columns7.txt").read_text().splitlines()]
    assert native == [[*v, *sum(mat, [])] for v, mat in cols.items()]
    fibers = Counter((mat[1][0], mat[2][0]) for mat in cols.values())
    assert max(fibers.values()) <= 4 * 7
    for (a, c, d), (u, v, w) in cols.items():
        assert u[0] == 1 and (3 * a * v[0] - a * a + 2 * c * d) % 7 == 0
        w2 = a*a*d*(1+2*4**2) + a*c*c*(4-1) + 2*c*d*d*(4+2)
        assert (a*w[0] + 3*4*w2) % 7 == 0
    pairs = Counter()
    for (x, y), (u, v) in combinations(((c[0], c[1]) for c in cols.values()), 2):
        minor = [sum(x[i] * v[j] - y[i] * u[j] for i in range(3) for j in range(3)
                     if i + j == k) % 7 for k in range(5)]
        pairs[next(i for i, val in enumerate(minor) if val)] += 1
    assert sum(pairs.values()) == comb(len(cols), 2)
    return {"labels": len(cols), "native_entries_matched": len(cols) * 3 * (M + 1),
            "max_fiber": max(fibers.values()), "first_nonzero": dict(pairs)}


def cap_check(p):
    squares = {i*i % p for i in range(p)}
    nu = next(i for i in range(1, p) if i not in squares)
    cap = [(x, y, (x*x - nu*y*y) % p) for x in range(p) for y in range(p)]
    lines = Counter()
    for v, w in combinations(cap, 2):
        d = [(i-j) % p for i, j in zip(v, w)]
        i = next(i for i, t in enumerate(d) if t)
        slope = tuple((t * pow(d[i], -1, p)) % p for t in d)
        lines[slope, tuple((x-v[i]*s) % p for x, s in zip(v, slope))] += 1
    assert len(lines) == comb(p*p, 2) and max(lines.values()) == 1
    pair = F(p**2 * (p**2 - 1), p**3 * (p**3 - 1))
    triple = pair * F(p**2 - 2, p**3 - p)
    assert pair <= F(2, p**2) and triple <= F(2, p**3)
    return {"p": p, "nu": nu, "points": len(cap), "secants": len(lines),
            "max_pairs_on_line": max(lines.values()), "pair": str(pair), "triple": str(triple)}


def ceil_root(a, k):
    lo, hi = 0, 1 << ((a.bit_length() + k - 1) // k)
    while lo + 1 < hi:
        t = (lo + hi) // 2
        if t**k < a:
            lo = t
        else:
            hi = t
    return hi


def proth(lower):
    step = 1 << isqrt(2 * lower).bit_length()
    sieve = [s for s in range(5, 2000, 2) if all(s % a for a in range(2, isqrt(s) + 1))]
    for k in range((lower - 1) // step + 1, 2 * lower // step + 1):
        p = k * step + 1
        if p > 2 * lower:
            break
        if k % 2 == 1 and all(p % a for a in sieve) and pow(3, (p - 1) // 2, p) == p - 1:
            # The order of 3 at every prime factor is a multiple of step.
            assert lower < p <= 2 * lower and step * step > p
            return p
    raise ArithmeticError("no base-3 Proth certificate in interval")


def det(cols):
    return sum(sign(p) * prod(cols[p[i]][i] for i in range(3)) for p in PERMS)


def lifts(cols):
    rng = Random(2298)
    r = 7
    width = r * ceil_root(r**63, 32)
    b = proth(1200 * (M + 1)**2 * r**2 * width)
    radix = r * b
    h, window = r * radix**M, radix**M // 2
    q = ceil_root(r**1529, 3)
    group_size = width**M * q**3
    p = proth(16 * ceil_root(group_size, 3))
    assert gcd(p, h) == 1 and p > q and p**3 > 4096 * group_size
    assert 12 * (M + 1)**2 * r**3 * width * 50 < radix - 1
    assert width % r == 0 and r * width < b
    assert r**95 <= width**32 and (width - r)**32 < r**95
    labels = list(cols)

    def source(label):
        a, e, c = (row.copy() for row in cols[label])
        for i in range(M):
            c[i] += r * rng.randrange(width)
        xyz = []
        for row in (a, e, c):
            z = 0
            for v in reversed(row):
                z = (radix * z + v) % h
            xyz.append(z)
        assert xyz[0] % radix == 1
        return xyz

    def rotate(v):
        v = v.copy()
        for i, j, k in shears:
            v[i] = (v[i] + k * v[j]) % h
        return v

    def lift(v):
        return [z + h * (rng.randrange(q) + (q if i == 2 else 0)) for i, z in enumerate(rotate(v))]

    tested = 0
    for _ in range(128):
        x, y, z = rng.sample(labels, 3)
        shears = [(i, (i + 1) % 3, rng.randrange(h)) for i in (0, 1, 2, 1, 0, 2)]
        for labels3 in ((x, y, z), (x, x, z), (x, x, x)):
            src = list(map(source, labels3))
            dst = list(map(lift, src))
            residue = det(src) % h
            assert det(dst) % h == residue
            if labels3[0] != labels3[1]:
                assert min(residue, h - residue) > window
            if labels3[0] != labels3[2]:
                minor = src[0][0] * src[2][1] - src[2][0] * src[0][1]
                assert minor % b**5 != 0
                assert (b**M // gcd(minor, b**M)) % b**(M - 4) == 0
            tested += 1

    v = rotate(source(labels[0]))
    line = [[v[0] + i*h, v[1], v[2] + h*q] for i in range(3)]
    assert det(line) == 0 and len({v[0] % p for v in line}) == 3
    assert all(sum(row[j] * t for row, t in zip(line, (1, -2, 1))) == 0 for j in range(3))
    return {"r": r, "digit_count": width, "auxiliary_prime": b, "sieve_prime": p,
            "lift_count_per_axis": q, "modulus_bits": h.bit_length(), "triples": tested,
            "without_cap": {"same_residue_lifts": [0, 1, 2], "normal": [1, -2, 1],
                            "det": det(line), "distinct_mod_p": len({v[0] % p for v in line})}}


def main():
    if not __debug__:
        raise RuntimeError("checks require assertions")
    symbolic, unpatched = expand(), expand(False)
    assert symbolic["mismatches"] == 0 and symbolic["terms"] == 216
    assert unpatched["mismatches"] == 6
    cols = columns7()
    print(json.dumps({
        "symbolic": symbolic, "without_patch": unpatched, "fiber_polynomial": fiber_polynomial(),
        "exponents": exponents(), "field": finite_checks(cols), "cap": cap_check(29),
        "lifts": lifts(cols),
    }, sort_keys=True))


if __name__ == "__main__":
    main()
