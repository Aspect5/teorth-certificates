# A lower bound of 2/1149 for the Heilbronn triangle saving exponent

Standalone LaTeX short note `heilbronn_c103.tex`, compiled to `heilbronn_c103.pdf`. It proves `Delta(n) >>_gamma n^{-2 + eta}` with `eta = 4 gamma / (2296 + 2 gamma)` for every fixed `0 < gamma < 1`, giving admissible saving `4/2299` and supremum lower bound `C_{103a} >= 4/2298 = 2/1149`.

## Contents

- `heilbronn_c103.tex` and `heilbronn_c103.pdf`: self-contained short note including Appendix A with the full degree-64 block table from `k65.json`.
- `cert/`: 65-position coefficient table `k65.json`, exact symbolic and rational verifier `check_heilbronn.py`, and exhaustive `F_{343}` C++20 triple checker `heilbronn.cpp`.
- `verify.sh`: one-command build and exact verification script.

## Reproduce

```bash
./verify.sh
pdflatex heilbronn_c103.tex && pdflatex heilbronn_c103.tex
```

## Limits

- Finite identities and exhaustive `F_{343}` checks are verified by `cert/` scripts. The asymptotic counting argument is a written proof relying on Theorem A (`RowLatticeFixedDet.card_le`, from OpenAI `[OAI26H]`, Lean-verified by Lipkinz `[LipK68]`).
- External open PR `#1178` on `teorth/optimizationproblems` proposes a stronger provisional bound `17/1494*`. Check its status before uploading.
