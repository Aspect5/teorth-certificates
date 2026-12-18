#!/usr/bin/env bash
set -euo pipefail
DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)/cert"
TMP="$(mktemp -d -t c1b-verify-XXXXXX)"
trap 'rm -rf "$TMP"' EXIT
echo "=== 1b-erdos-overlap: Compiling Exact GMP Packed & 5-Prime NTT Verifiers (-Werror) ==="
g++ -std=c++20 -O3 -march=native -fopenmp -fno-strict-aliasing -Wall -Wextra -Werror "$DIR/packed.cpp" -lgmpxx -lgmp -o "$TMP/packed"
g++ -std=c++20 -O3 -march=native -fopenmp -fno-strict-aliasing -Wall -Wextra -Werror "$DIR/ntt.cpp" -o "$TMP/ntt"
python3 -I -B - "$DIR/1b.i64le.gz" "$TMP/b3" <<'PY'
import gzip, hashlib, sys
from pathlib import Path
raw = gzip.decompress(Path(sys.argv[1]).read_bytes())
digest = hashlib.sha256(raw).hexdigest()
assert digest == "297758590451f2df46776cc19182c75a6fdc27ea987aaed7c259bf088aef0350", digest
Path(sys.argv[2]).write_bytes(raw)
print("witness_1b_sha256", digest, "bytes", len(raw))
PY
OMP_NUM_THREADS="${OMP_NUM_THREADS:-4}" "$TMP/packed" b "$TMP/b3" "$TMP/b3.knots"
OMP_NUM_THREADS="${OMP_NUM_THREADS:-4}" "$TMP/ntt" b "$TMP/b3" "$TMP/b3.ntt"
cmp "$TMP/b3.knots" "$TMP/b3.ntt"
python3 -I -B - "$TMP/b3.knots" <<'PY'
import hashlib, sys
from fractions import Fraction as Q
from pathlib import Path
p = Path(sys.argv[1])
n = 7012352
assert p.stat().st_size == 16 * (2 * n - 1)
h = hashlib.sha256(p.read_bytes()).hexdigest()
assert h == "490d4d06a190e4f8cbeadb9e39628a1b9a99f6441957ce4d704cc01b563ef5fd", h
with p.open("rb") as f:
    f.seek((n - 1 - 2020116) * 16)
    peak = int.from_bytes(f.read(16), "little", signed=True)
assert peak == 108335997260102789441547037748232764929, peak
den = n * (1 << 105)
val = Q(peak, den)
claimed = Q("0.380854886788634458")
prev_nw = Q(108335997260102918531201794185435361301, den)
assert val < claimed < prev_nw
print("1b_exact:", val)
print("1b_claimed_upper:", claimed, "beats_NW2026-1b4_by:", float(prev_nw - val))
PY
echo "1B_VERIFY_PASS"
