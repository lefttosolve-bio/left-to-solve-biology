# 6,240 ordinary constant-GC DNA words at (18, 9, 9)

The certified interval for the ordinary constant-GC DNA code table is

$$
6,240 \le A_4^{\mathrm{GC}}(18, 9, 9) \le 1,048,576.
$$

- **Comparison:** The [Gaborit–King table](https://rambutan.umassmed.edu/king/dnacodes.html) (June 23, 2010, Table 1, row `18`, column `9`) lists `5,508 x`. This construction adds **+732 words (+13.29%)**.
- **Uncontested cell:** Zero entries on `upstream/main`, zero competing PRs across all 196 open `dna-codes-constant-gc-content` PRs, zero desk board claims for `(18, 9)`, and no entry in Aboluion–Smith–Perkins (2012) for ordinary `(18, 9, 9)` (ASP 2012 only updates `GCRC(18, 9)`) or `owhs/DNA_GC_codes_2026`.
- **Upper endpoint:** Elementary Singleton bound $4^{18 - 9 + 1} = 4^{10} = 1,048,576$.
- **Claim format:** `claim.json` uses the strict single-key contract `{"interval": ["6240", "1048576"]}`.

## Construction

1. Generate the optimal linear `[18, 7, 9]_4` code over $\mathbb{F}_4$ (Brouwer / codetables.de BKLC, BGV 2004, `16,384` words, $d_{\min} = 9$) in $\mathbb{F}_2$-linear message order (`4^7 = 16,384` words).
2. Apply the coordinatewise affine map $x_i \mapsto a_i x_i \oplus b_i$ (`0, 1, 2, 3 -> A, T, C, G`) with:
   - `SCALE = "223221122322121223"`
   - `OFFSET = "220200000000000000"`
3. Retain all words of exact GC-weight `9` (**6,240 distinct words**).

Because `SCALE` is a full-weight codeword of the dual code $C^\perp$ and `OFFSET` has odd GC-weight `3`, all `16,384` codewords land in odd GC-weight cosets, raising the `w = 9` slice to **6,240 words**.

## Exact Verification

`run.py` uses only the Python 3.12 standard library (zero floats, no external inputs, rejects `-O` optimized mode). An exact integer fast Walsh–Hadamard transform (FWHT) autocorrelation verifies all $\binom{6,240}{2} = 19,465,680$ unordered pairs in exact integer arithmetic:

| Hamming distance | Unordered pairs |
| ---: | ---: |
| 9 | 486,832 |
| 10 | 809,792 |
| 11 | 1,484,624 |
| 12 | 2,590,912 |
| 13 | 3,898,224 |
| 14 | 4,236,848 |
| 15 | 3,318,320 |
| 16 | 1,871,920 |
| 17 | 620,000 |
| 18 | 148,208 |
