# 1,600 ordinary constant-GC DNA words at (17, 9, 8)

The certified interval for the ordinary constant-GC DNA code table is

$$
1,600 \le A_4^{\mathrm{GC}}(17, 9, 8) \le 262,144.
$$

- **Comparison:** The [Gaborit–King table](https://rambutan.umassmed.edu/king/dnacodes.html) (June 23, 2010, Table 1, row `17`, column `9`) lists `1,530 x`. This construction adds **+70 words (+4.58%)**.
- **Uncontested cell:** Zero entries on `upstream/main`, zero competing PRs across all 196 open `dna-codes-constant-gc-content` PRs, zero desk board claims for `(17, 9)`, and no entry in Aboluion–Smith–Perkins (2012) or `owhs/DNA_GC_codes_2026`.
- **Upper endpoint:** Elementary Singleton bound $4^{17 - 9 + 1} = 4^{9} = 262,144$.
- **Claim format:** `claim.json` uses the strict single-key contract `{"interval": ["1600", "262144"]}`.

## Construction

1. Generate the `[17, 6, 9]_4` linear code obtained by shortening coordinate `12` from the optimal `[18, 7, 9]_4` code over $\mathbb{F}_4$ (codetables.de BKLC, BGV 2004, `4,096` words, $d_{\min} = 9$) in $\mathbb{F}_2$-linear message order (`4^6 = 4,096` words).
2. Apply the coordinatewise affine map $x_i \mapsto a_i x_i \oplus b_i$ (`0, 1, 2, 3 -> A, T, C, G`) with:
   - `SCALE = "13311213123113313"`
   - `OFFSET = "00222002202002020"`
3. Retain all words of exact GC-weight `8` (**1,600 distinct words**).

## Exact Verification

`run.py` uses only the Python 3.12 standard library (zero floats, no external inputs, rejects `-O` optimized mode). An exact integer fast Walsh–Hadamard transform (FWHT) autocorrelation verifies all $\binom{1,600}{2} = 1,279,200$ unordered pairs in exact integer arithmetic:

| Hamming distance | Unordered pairs |
| ---: | ---: |
| 9 | 60,376 |
| 10 | 100,752 |
| 11 | 153,840 |
| 12 | 224,440 |
| 13 | 272,104 |
| 14 | 266,408 |
| 15 | 134,776 |
| 16 | 58,704 |
| 17 | 7,800 |
