#!/usr/bin/env bash
set -euo pipefail
DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)/cert"
cd "$DIR"
echo "=== 1c-lower: Exact Rational Bernstein Verification vs [Sag2026] ==="
python3 -I -B bernstein.py 1c.txt sources/sag.json
echo "=== 1c-lower: Independent Derivative-Jump Exact Rational Verification ==="
python3 -I -B jumps.py 1c.txt
echo "1C_LOWER_VERIFY_PASS"
