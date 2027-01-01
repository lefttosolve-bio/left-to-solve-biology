# 130 ordinary constant-GC DNA words at (14, 9, 7)

The certified interval for the ordinary constant-GC DNA code table is

$$
130 \le A_4^{\mathrm{GC}}(14, 9, 7) \le 4,096.
$$

- **Comparison:** Strictly improves Gaborit–King (2010) `112 m` by **+18 words (+16.07%)**.
- **Uncontested cell:** Zero entries on `upstream/main`, zero competing PRs across all 196 open `dna-codes-constant-gc-content` PRs, zero desk board claims for `(14, 9)`, and no entry in Aboluion–Smith–Perkins (2012); `owhs/DNA_GC_codes_2026` covers only `GCRC(14, 9, 7)`, not ordinary `GC(14, 9, 7)`.
- **Upper endpoint:** Elementary Singleton bound $4^{14 - 9 + 1} = 4^{6} = 4,096$.
- **Claim format:** `claim.json` uses the strict single-key contract `{"interval": ["130", "4096"]}`.

## Construction

1. Construct the cyclic `[17, 4, 12]_4` BCH code over $\mathbb{F}_4$ (`256` codewords, minimum Hamming distance `12`) via $\mathrm{Tr}_{\mathbb{F}_{256}/\mathbb{F}_4}(c \beta^j)$, where $\mathbb{F}_{256} = \mathbb{F}_2[a]/(a^8 + a^4 + a^3 + a^2 + 1)$, $\omega = a^{85}$, and $\beta = a^{15}$.
2. Puncture by dropping coordinates `{0, 1, 16}` (keeping `[2..15]`) to obtain a linear `[14, 4, 9]_4` code, then apply the coordinatewise affine map $x_i \mapsto a_i x_i \oplus b_i$ (`0, 1, 2, 3 -> A, T, C, G`) with:
   - `SCALE = "33333232231333"`
   - `OFFSET = "22220222222002"`
3. Retain all words of exact GC-weight `7` (**130 distinct words**).

## Exact Verification

`run.py` uses only the Python 3.12 standard library (zero floats, no external inputs, rejects `-O` optimized mode). It generates the code from scratch and exhaustively verifies all $\binom{130}{2} = 8385$ unordered pairs:

| Hamming distance | Unordered pairs |
| ---: | ---: |
| 9 | 2077 |
| 10 | 3372 |
| 11 | 1126 |
| 12 | 157 |
| 13 | 1349 |
| 14 | 304 |
