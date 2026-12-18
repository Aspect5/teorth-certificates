"""Offline replay using only Python's standard library, a C++20 compiler and GMP."""

import argparse
import gzip
import hashlib
import json
import os
import subprocess
import tempfile
from decimal import Decimal, localcontext
from fractions import Fraction
from pathlib import Path


ROOT = Path(__file__).resolve().parent


def require(ok, why):
    if not ok:
        raise ValueError(why)


def digest(path):
    with path.open("rb") as file:
        return hashlib.file_digest(file, "sha256").hexdigest()


def score(row):
    q = Fraction(2 * row["length"] * int(row["maximum"]), int(row["mass"])**2)
    require(q == Fraction(row["score"]), "score mismatch")
    return q


def expand(data, dst):
    base = ROOT / data["file"]
    require(digest(base) == data["base_sha256"], "compressed data hash")
    n = 2 * data["base_length"]
    d = 20 * n * n
    i = 0
    with gzip.open(base, "rt", encoding="ascii") as source, dst.open("w", encoding="ascii") as out:
        print("# Modified from Xue Kang by graph projection and three splits; see sources/NOTICE.txt",
              file=out)
        for line in source:
            if line.startswith("#"):
                continue
            x = int(line)
            for multiplier in data["split"]:
                v = x * multiplier
                a = 5 * n - 3 * i
                out.write(f"{(d + a) * v}\n{(d - a) * v}\n")
                i += 1
    require(i == n and 2 * i == data["length"], "length mismatch")
    checksum = digest(dst)
    require(checksum == data["expanded_sha256"], "expanded data hash")
    print("expanded_sha256", checksum, flush=True)


def compile_and_run(name, tmp, *args):
    binary = tmp / name
    subprocess.run(["g++", "-std=c++20", "-O3", "-march=native", "-fopenmp",
                    ROOT / (name + ".cpp"), "-o", binary, "-lgmpxx", "-lgmp"], check=True)
    output = subprocess.check_output([binary, *args], text=True)
    print(output, end="", flush=True)
    return dict(word.split("=", 1) for word in output.split() if "=" in word)


def verify(tmp, cross, transfer):
    name = "transfer.json" if transfer else "certificate.json"
    data = json.loads((ROOT / name).read_text())
    old = score(data["comparison"])
    new = score(data)
    require(new < Fraction(data["upper_decimal"]) < old, "decimal or comparison")
    heights, packed = tmp / "heights.txt", tmp / "coeff.bin"
    expand(data, heights)
    row = compile_and_run("exact", tmp, heights, str(old), packed)
    for key, name in [("length", "N"), ("mass", "S"), ("maximum", "M"),
                      ("argmax", "argmax"), ("ties", "ties"), ("score", "Q")]:
        require(str(data[key]) == row[name], name)
    require(digest(packed) == data["coefficients_sha256"], "coefficient hash")
    require(Fraction(row["gap"]) == old - new, "gap")
    if cross:
        row = compile_and_run("ntt", tmp, heights, packed, str(data["length"]))
        require(Fraction(row["Q"]) == new and int(row["argmax"]) == data["argmax"], "NTT")
    with localcontext() as ctx:
        ctx.prec = 48
        for name, q in [("new", new), ("prior", old), ("gain", old - new)]:
            print(name, q, Decimal(q.numerator) / q.denominator)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--cross", action="store_true", help="also run the modular identity test")
    parser.add_argument("--transfer", action="store_true", help="use the two-stage refined witness")
    args = parser.parse_args()
    os.environ.setdefault("OMP_NUM_THREADS", "9")
    with tempfile.TemporaryDirectory(prefix="c1a-") as work:
        verify(Path(work), args.cross, args.transfer)
