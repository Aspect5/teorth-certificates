# A doubled circle bound for the Barnard-Steinerberger constant

Standalone LaTeX short note `double_period_c1c.tex`, compiled to `double_period_c1c.pdf`, proving `C_{1c} <= 821517/2000000 = 0.4107585`, lowering the previous bound `0.4107671442` by `8.6442e-6`.

## Contents

- `double_period_c1c.tex` and `double_period_c1c.pdf`: self-contained short note with 2-panel vector Figure 1 and Appendix A printing all three degree-16 Chebyshev dual rows.
- `make_figure.py` and `fig_c1c_doubled_circle.pdf`: pure-stdlib PostScript-to-PDF generator plotting the degree-16 Chebyshev lower envelopes and all 2,400 verified band margins directly from `cert/window.py`.
- `cert/`: pure-stdlib exact rational verifier `window.py`, alternative Chebyshev curvature checker `envelope_replay.py`, and degree-16 duals `candidates/duals.json`.
- `verify.sh`: one-command exact rational verification and negative-control script.

## Reproduce

```bash
./verify.sh
python3 make_figure.py
pdflatex double_period_c1c.tex && pdflatex double_period_c1c.tex
```

## Limits

- Measure-theoretic reductions are written proofs paired with pure-stdlib exact rational scripts, not a Lean 4 formalization.
- Both `window.py` and `envelope_replay.py` were produced in the same investigation and await independent third-party replay.
