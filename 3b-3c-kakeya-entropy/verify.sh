#!/usr/bin/env bash
set -euo pipefail
DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)/cert"
cd "$DIR"
T3B="1.77898884142069354980519388747728947511000857746831035126181630976374130109562518"
T3C="1.674894211307116230216890805426777323506003416731903160369684874963856306"
echo "=== 3b: Finite Base-256 Type-Class Graph Proof (type_check.py) ==="
python3 -I -B type_check.py 3b baselines/witness_15pt.json candidates/3b.json "$T3B" 340
echo "=== 3b: Independent 90-Digit Outward Log-Series Check (entropy_check.py) ==="
python3 -I -B entropy_check.py 3b baselines/witness_15pt.json candidates/3b.json "$T3B" 90
echo "=== 3c: Finite Base-256 Type-Class Graph Proof (type_check.py) ==="
python3 -I -B type_check.py 3c baselines/witness_z_81x79.json candidates/3c.json "$T3C" 320
echo "=== 3c: Independent 90-Digit Outward Log-Series Check (entropy_check.py) ==="
python3 -I -B entropy_check.py 3c baselines/witness_z_81x79.json candidates/3c.json "$T3C" 90
echo "3B_3C_VERIFY_PASS"
