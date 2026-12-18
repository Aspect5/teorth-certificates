#!/usr/bin/env bash
set -euo pipefail
BASE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
DIR="$BASE/cert"
[ -d "$DIR" ] || DIR="$BASE"
TMP="$(mktemp -d -t c103-verify-XXXXXX)"
trap 'rm -rf "$TMP"' EXIT
cp "$DIR/k65.json" "$TMP/"
echo "=== 103a-heilbronn: Compiling & Running Exhaustive F_343 C++20 Triple Check (4,192,244 triples, -Werror) ==="
g++ -std=c++20 -O3 -Wall -Wextra -Wpedantic -Werror -ffp-contract=off "$DIR/heilbronn.cpp" -o "$TMP/heilbronn"
(cd "$TMP" && ./heilbronn full columns7.txt)
echo "=== 103a-heilbronn: Exact Rational Exponents + 216-Term Symbolic Determinant + Cap/Lift/Column Cross-Check ==="
(cd "$TMP" && python3 -I -B "$DIR/check_heilbronn.py")
echo "103A_VERIFY_PASS"
