# Mathematical Certificates for `teorth/optimizationproblems`

Exact integer, rational, and algebraic certificates plus companion short notes supporting pull requests submitted to [`teorth/optimizationproblems`](https://github.com/teorth/optimizationproblems). Every folder contains a standalone `./verify.sh` script that checks its witness or envelope without floating-point rounding.

## Contents

| Directory | Constant | Certified Bound | Independent Checkers |
| :--- | :--- | :--- | :--- |
| `1a-sidon/` | `C_{1a}` (Sidon autocorrelation) | `<= 1.502664611473647731*` | GMP packed square (`exact.cpp`) + 9-prime NTT (`ntt.cpp`) + exact rational `sharpen.py` |
| `1b-erdos-overlap/` | `C_{1b}` (Erdos minimum overlap) | `<= 0.380854886788634458*` | GMP radix-`2^128` (`packed.cpp`) + 5-prime NTT/CRT (`ntt.cpp`) |
| `1c-lower-one-spike/` | `C_{1c}` lower bound | `>= 0.41037819572251545662095970544342518574364*` | Exact rational Bernstein (`bernstein.py`) + derivative-jump replay (`jumps.py`) |
| `1c-upper-double-period/` | `C_{1c}` upper bound | `<= 821517/2000000 = 0.4107585*` | Pure-stdlib exact rational enclosures (`window.py`) + Chebyshev curvature replay (`envelope_replay.py`) |
| `c1c-double-period-note/` | `C_{1c}` companion short note | `double_period_c1c.pdf` | Full analytic derivation (`double_period_c1c.tex`) + vector figure generator + `./verify.sh` |
| `1d-signed-autoconvolution/` | `C_{1d}` (signed third autocorrelation) | `<= 1.451299567136428287*` | Balanced GMP radix-`2^128` (`packed.cpp`) + 5-prime NTT/CRT (`ntt.cpp`) |
| `3a-3e-sum-difference/` | `C_{3e}` and `C_{3a}` | `C_{3e} > 1.272558363897332011*`, `C_{3a} > 1.21418142509597429135*` | Pure-Python fixed-point shell (`verify.py`) + C++20/GMP 100-digit replay (`replay.cpp`) |
| `3b-3c-kakeya-entropy/` | `C_{3b}` and `C_{3c}` | `C_{3b} > 1.77898884...01095*`, `C_{3c} > 1.67489421...96848*` | Finite base-256 type-class graph (`type_check.py`) + 90-digit outward log-series (`entropy_check.py`) |
| `103a-heilbronn/` | `C_{103}` (Heilbronn triangle saving) | `>= 2/1149*` (`4/2299` admissible) | Exhaustive `F_{343}` C++20 check (`heilbronn.cpp`) + exact rational/symbolic script (`check_heilbronn.py`) + `heilbronn_c103.pdf` |
| `heilbronn-note/` | `C_{103}` companion short note | `heilbronn_c103.pdf` | Standalone LaTeX short note (`heilbronn_c103.tex`) + `./verify.sh` |

## Verification

Run `./verify.sh` inside any folder. All Python scripts use pure standard library modules except `1a-sidon/cert/sharpen.py`, which runs an optional `sympy` check. C++ verifiers compile with `g++ -std=c++20 -O3 -Wall -Wextra -Werror` and link against GMP from `libgmp-dev`.

## Provenance and Licenses

Derivative grid witnesses preserve upstream attribution and licenses in `cert/NOTICE.md`, `cert/sources/`, and `cert/licenses/`. That includes inherited MIT notices in `1b-erdos-overlap/cert/licenses/` and CC BY-NC-SA 4.0 notices in `1a-sidon/cert/sources/` and `1d-signed-autoconvolution/cert/licenses/`.

**AI disclosure.** AI tools assisted with search, proof exposition, verification scripts, and repository packaging under Peter Seelman's direction, with automated multi-model verification. Independent third-party replay is welcome.
