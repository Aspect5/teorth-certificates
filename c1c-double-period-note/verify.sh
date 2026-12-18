#!/usr/bin/env bash
set -euo pipefail
BASE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
DIR="$BASE/cert"
[ -d "$DIR" ] || DIR="$BASE"
cd "$DIR"
echo "=== 1c-upper: Exact Rational Bernstein + 2,400-Band Verification (C_1c <= 821517/2000000 = 0.4107585) ==="
python3 -I -B window.py 0.4107585
echo "=== 1c-upper: Independent Chebyshev Curvature Envelope Replay ==="
python3 -I -B envelope_replay.py
echo "=== 1c-upper: Negative Control (m = 0.410755 must fail) ==="
if python3 -I -B window.py 0.410755 >/dev/null 2>&1; then
  echo "ERROR: negative control unexpectedly passed" >&2
  exit 1
fi
echo "negative_control_0.410755: rejected=OK"
echo "1C_UPPER_VERIFY_PASS"
