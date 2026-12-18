"""A strict refinement for any nonzero nonnegative equal-cell step function."""

import sys
from fractions import Fraction

from sympy import Poly, symbols


def prove():
    # Indeterminates are nonnegative. Check polynomial identities over Z.
    n, i, j, k, r, s = symbols("n i j k r s")
    d = 20 * n**2
    a, b = 5 * n - 3 * i, 5 * n - 3 * j
    plus = d**2 + d * (10 * n - 3 * k) + 25 * n**2
    minus = d**2 - d * (10 * n - 3 * k) + 25 * n**2

    def nonnegative(name, expr):
        p = Poly(expr, n, i, j, k, r, s, domain="ZZ")
        if not all(x >= 0 for x in p.coeffs()):
            raise ValueError(name)
        print(name, p.as_expr())

    def identity(name, expr):
        if not Poly(expr, n, i, j, k, r, s, domain="ZZ").is_zero:
            raise ValueError(name)
        print(name, 0)

    identity("mass_residual", (d + a) + (d - a) - 2 * d)
    nonnegative("smaller_factor", (d - a).subs(n, n + 1))
    nonnegative("shift_minus_2n", (a - 2 * n).subs(i, n - 1 - r))
    excess = 2 * (d**2 - 4 * n**2) - ((d + a) * (d - b) + (d - a) * (d + b))
    nonnegative("odd_slack", excess.subs({i: n - 1 - r, j: n - 1 - s}))
    for sign, bound in [(1, plus), (-1, minus)]:
        residual = bound.subs(k, i + j) - (d + sign * a) * (d + sign * b)
        identity(f"even_slack_{sign}", residual - (3 * i * 5 * n + 3 * j * a))
    # For even child 2k, the two contributing parent rows are k and k-1.
    nonnegative("plus_k", plus.subs(k, 2 * n - 1 - r))
    nonnegative("minus_prev", minus.subs(k, k - 1).subs(n, n + 1))
    identity("even_combined", plus + minus.subs(k, k - 1) - (2 * d**2 - 10 * n**2))
    identity("factor_residual", (d**2 - 4 * n**2) * 100 * n**2 - d**2 * (100 * n**2 - 1))


def expand(src, dst, size, score):
    d = 20 * size**2
    count = mass = 0
    with open(src, encoding="ascii") as inp, open(dst, "w", encoding="ascii") as out:
        print("# Modified from Xue Kang by graph projection and three splits; see sources/NOTICE.txt",
              file=out)
        for line in inp:
            if line.startswith("#"):
                continue
            x = int(line)
            a = 5 * size - 3 * count
            if x < 0 or not 2 * size < a <= 5 * size < d:
                raise ValueError("invalid parent")
            out.write(f"{(d + a) * x}\n{(d - a) * x}\n")
            count += 1
            mass += x
    if count != size or mass == 0:
        raise ValueError("bad mass or length")
    bound = score * (1 - Fraction(1, 100 * size**2))
    print("D", d, "length", 2 * count, "mass", 2 * d * mass, "upper", bound)
    target = Fraction("1.50266461154336")
    print("target", target, "gap", target - bound)
    if bound >= target:
        raise ValueError("target missed")


if __name__ == "__main__":
    prove()
    if len(sys.argv) > 1:
        expand(sys.argv[1], sys.argv[2], int(sys.argv[3]), Fraction(sys.argv[4]))
