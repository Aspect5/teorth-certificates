#!/usr/bin/env bash
set -euo pipefail
DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)/cert"
TMP="$(mktemp -d -t c3ae-verify-XXXXXX)"
trap 'rm -rf "$TMP"' EXIT
echo "=== 3a/3e: Pure-Python Fixed-Point Finite Cost-Shell Verification ==="
python3 -I -B "$DIR/verify.py" 13963 13968 1.272558363897332011
echo "=== 3a/3e: Independent C++20/GMP 100-Digit Replay (-Werror) ==="
g++ -std=c++20 -O3 -Wall -Wextra -Wpedantic -Werror -ffp-contract=off "$DIR/replay.cpp" -lgmpxx -lgmp -o "$TMP/replay"
"$TMP/replay" "$TMP/profiles.tsv"
echo "=== 3a/3e: Negative Control (R + 1e-18 must fail) ==="
if python3 -I -B "$DIR/verify.py" 13963 13968 1.272558363897332012 >/dev/null 2>&1; then
  echo "ERROR: negative control unexpectedly passed" >&2
  exit 1
fi
echo "negative_control_R_plus_1e-18: rejected=OK"
echo "3A_3E_VERIFY_PASS"
