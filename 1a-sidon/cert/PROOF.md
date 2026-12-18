# Exact refinements of Sidon step functions

For constant 1a, let `h = (h_0, ..., h_{n-1}) >= 0` with `S = sum h_i > 0`, `c = h * h`, and `M = max c` under ordinary zero-extended convolution. Put `f = 2 n h_i / S` on cell `i` of `[-1/4, 1/4]` and zero elsewhere. Each cell has width `1 / (2n)` and `f` has integral one. The convolution of cells `i` and `j` is a tent centered at `-1/2 + (i + j + 1) / (2n)` of height `1 / (2n)`. Between consecutive knots `f * f` is affine and vanishes at the outer endpoints.

```text
C_{1a} <= Q(h) = 2 n M / S^2.
```

## Explicit affine split for every finite equal grid

Set `D = 20 n^2`, `a_i = 5n - 3i`, and define the `2n`-cell vector:

```text
g_{2i} = (D + a_i) h_i,    g_{2i+1} = (D - a_i) h_i.
```

For all `n >= 1` and `0 <= i < n`, `2n + 3 <= a_i <= 5n < D`, so `g >= 0` with mass `2 D S`. Put `b_i = a_i h_i` and `w = b * b`. Termwise bounds give `4 n^2 c_k <= w_k <= 25 n^2 c_k` for every `k`. Odd rows satisfy `(g * g)_{2k+1} = 2 (D^2 c_k - w_k) <= 2 (D^2 - 4 n^2) M`. On the even row `2k`, using `a_i + a_j = 10n - 3k` on `i + j = k` gives:

```text
(g * g)_{2k} <= [D^2 + D(10n - 3k) + 25 n^2] c_k
              + [D^2 - D(10n - 3(k - 1)) + 25 n^2] c_{k-1}.
```

Both brackets are positive for `0 <= k <= 2n - 1` and sum to `2 D^2 - 3 D + 50 n^2 = 2 D^2 - 10 n^2 < 2 (D^2 - 4 n^2)`. Every row of `g * g` is therefore at most `2 (D^2 - 4 n^2) M`, yielding:

```text
Q(g) <= 4n * 2 (D^2 - 4 n^2) M / (2 D S)^2 = (1 - 1 / (100 n^2)) Q(h) < Q(h).
```

No nonzero nonnegative function constant on each cell of a finite equal grid covering `[-1/4, 1/4]` attains `C_{1a}`. Any equal-grid step function supported on a strictly shorter subinterval of `[-1/4, 1/4]` also improves strictly by dilating its support to fill `[-1/4, 1/4]`, which lowers the peak autoconvolution proportionally while preserving unit mass. The optional script `sharpen.py` verifies the polynomial identities over the integers using SymPy.

## Exactness of the verifiers

In `exact.cpp`, `E = sum h_i^2` bounds every convolution entry by Cauchy-Schwarz. With radix `B = 256^s > E`, the base-`B` digits of `(sum h_i B^i)^2` equal `c_k` without carries. The binary checks `sum c_k = S^2` and recomputes the maximum by direct dot product. Independently, `ntt.cpp` evaluates `H(z)^2 = C(z)` at all `2n` roots of unity modulo nine distinct primes whose product exceeds `E`, proving coefficientwise equality over the integers.
