# 6,720 ordinary constant-GC DNA words at (16, 8, 8)

The certified interval for the ordinary constant-GC DNA code table is

$$
6,720 \le A_4^{\mathrm{GC}}(16, 8, 8) \le 262,144.
$$

- **Comparison:** The [Gaborit–King table](https://rambutan.umassmed.edu/king/dnacodes.html) (June 23, 2010, Table 1, row `16`, column `8`) lists `6,680 c`. This construction adds **+40 words (+0.60%)**.
- **Uncontested cell:** Zero entries on `upstream/main`, zero competing PRs across all 196 open `dna-codes-constant-gc-content` PRs, zero desk board claims for `(16, 8)`, and no entry in Aboluion–Smith–Perkins (2012) for ordinary `(16, 8, 8)` (ASP 2012 only updates `GCRC(16, 8)`) or `owhs/DNA_GC_codes_2026`.
- **Upper endpoint:** Elementary Singleton bound $4^{16 - 8 + 1} = 4^{9} = 262,144$.
- **Claim format:** `claim.json` uses the strict single-key contract `{"interval": ["6720", "262144"]}`.

## Construction

1. Generate the `[16, 7, 8]_4` linear code obtained by shortening coordinates `{0, 1}` of the optimal `[18, 9, 8]_4` linear code over $\mathbb{F}_4$ (codetables.de BKLC, `16,384` words, $d_{\min} = 8$) in $\mathbb{F}_2$-linear message order (`4^7 = 16,384` words).
2. Apply the coordinatewise affine map $x_i \mapsto a_i x_i \oplus b_i$ (`0, 1, 2, 3 -> A, T, C, G`) with:
   - `SCALE = "1232112232313223"`
   - `OFFSET = "0200000000020000"`
3. Retain all words of exact GC-weight `8` (**6,720 distinct words**).

Because `SCALE` is a full-weight codeword of the dual code $C^\perp$ (every $\mathbb{F}_2$-basis GC-bit vector has even weight), all `16,384` codewords land in even GC-weight cosets, doubling the `w = 8` slice to **6,720 words**.

## Exact Verification

`run.py` uses only the Python 3.12 standard library (zero floats, no external inputs, rejects `-O` optimized mode). An exact integer fast Walsh–Hadamard transform (FWHT) autocorrelation verifies all $\binom{6,720}{2} = 22,575,840$ unordered pairs in exact integer arithmetic:

| Hamming distance | Unordered pairs |
| ---: | ---: |
| 8 | 1,165,888 |
| 10 | 4,629,760 |
| 12 | 10,294,144 |
| 14 | 5,990,400 |
| 16 | 495,648 |
