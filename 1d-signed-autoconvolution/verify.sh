#!/usr/bin/env bash
set -euo pipefail
DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)/cert"
TMP="$(mktemp -d -t c1d-verify-XXXXXX)"
trap 'rm -rf "$TMP"' EXIT
echo "=== 1d-signed-autoconvolution: Compiling Exact GMP Packed & 5-Prime NTT Verifiers (-Werror) ==="
g++ -std=c++20 -O3 -march=native -fopenmp -fno-strict-aliasing -Wall -Wextra -Werror "$DIR/packed.cpp" -lgmpxx -lgmp -o "$TMP/packed"
g++ -std=c++20 -O3 -march=native -fopenmp -fno-strict-aliasing -Wall -Wextra -Werror "$DIR/ntt.cpp" -o "$TMP/ntt"
python3 -I -B - "$DIR/1d.i64le.gz" "$TMP/d2" <<'PY'
import gzip, hashlib, sys
from pathlib import Path
raw = gzip.decompress(Path(sys.argv[1]).read_bytes())
digest = hashlib.sha256(raw).hexdigest()
assert digest == "4d60da4a880ceef9b219f8b28521e35219ab28ab70a82a08f7bfd0c670c5b9dd", digest
Path(sys.argv[2]).write_bytes(raw)
print("witness_1d_sha256", digest, "bytes", len(raw))
PY
OMP_NUM_THREADS="${OMP_NUM_THREADS:-4}" "$TMP/packed" d "$TMP/d2" "$TMP/d2.knots"
OMP_NUM_THREADS="${OMP_NUM_THREADS:-4}" "$TMP/ntt" d "$TMP/d2" "$TMP/d2.ntt"
cmp "$TMP/d2.knots" "$TMP/d2.ntt"
python3 -I -B - "$TMP/d2.knots" <<'PY'
import hashlib, sys
from fractions import Fraction as Q
from pathlib import Path
p = Path(sys.argv[1])
n = 13107200
assert p.stat().st_size == 16 * (2 * n - 1)
h = hashlib.sha256(p.read_bytes()).hexdigest()
assert h == "69dcafa752eb3d26a81c1fbf3defd0251c3246dab01571330091da1500c9da7a", h
with p.open("rb") as f:
    f.seek(21083849 * 16)
    peak = int.from_bytes(f.read(16), "little", signed=True)
assert peak == 2798208794857007972824734749350338, peak
s = 224818210567588181161
val = Q(2 * n * peak, s * s)
claimed = Q("1.451299567136428287")
prev_nw = Q(2 * n * 2798208794857194486316454514183908, s * s)
assert val < claimed < prev_nw
print("1d_exact:", val)
print("1d_claimed_upper:", claimed, "beats_NW2026-1dC_by:", float(prev_nw - val))
PY
echo "1D_VERIFY_PASS"
