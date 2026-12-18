#!/usr/bin/env bash
set -euo pipefail
DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)/cert"
echo "=== 1a-sidon: Exact GMP Packed-Square + 9-Prime NTT Verification (N=4,194,304) ==="
OMP_NUM_THREADS="${OMP_NUM_THREADS:-4}" python3 -I -B "$DIR/verify.py" --cross --transfer
if [[ "${1:-}" == "--all" ]]; then
  echo "=== 1a-sidon: Independent Secondary Witness Verification ==="
  OMP_NUM_THREADS="${OMP_NUM_THREADS:-4}" python3 -I -B "$DIR/verify.py" --cross
fi
if python3 -c "import sympy" 2>/dev/null; then
  echo "=== 1a-sidon: Exact SymPy Polynomial Proof of General Non-Attainment Theorem ==="
  python3 -B -c "import sys; sys.path.insert(0, '$DIR'); import sharpen; sharpen.prove(); print('sharpen.prove: OK')"
else
  echo "NOTE: sympy not installed; skipped optional symbolic check sharpen.py (analytic proof in PROOF.md)."
fi
echo "1A_VERIFY_PASS"
