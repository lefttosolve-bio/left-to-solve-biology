# 126 ordinary constant-GC DNA words at (15, 10, 7)

The certified interval for the ordinary constant-GC DNA code table is

$$
126 \le A_4^{\mathrm{GC}}(15, 10, 7) \le 4,096.
$$

- **Comparison:** Strictly improves Gaborit–King (2010) `124 x` by **+2 words (+1.61%)**.
- **Uncontested cell:** Zero entries on `upstream/main`, zero competing PRs across all 196 open `dna-codes-constant-gc-content` PRs, zero desk board claims for `(15, 10)`, and no entry in Aboluion–Smith–Perkins (2012) or `owhs/DNA_GC_codes_2026`.
- **Upper endpoint:** Elementary Singleton bound $4^{15 - 10 + 1} = 4^{6} = 4,096$.
- **Claim format:** `claim.json` uses the strict single-key contract `{"interval": ["126", "4096"]}`.

## Construction

1. Construct the cyclic `[17, 4, 12]_4` BCH code over $\mathbb{F}_4$ (`256` codewords, minimum Hamming distance `12`) via $\mathrm{Tr}_{\mathbb{F}_{256}/\mathbb{F}_4}(c \beta^j)$, where $\mathbb{F}_{256} = \mathbb{F}_2[a]/(a^8 + a^4 + a^3 + a^2 + 1)$, $\omega = a^{85}$, and $\beta = a^{15}$.
2. Puncture by dropping coordinates `{0, 16}` (keeping `[1..15]`) to obtain a linear `[15, 4, 10]_4` code, then apply the coordinatewise affine map $x_i \mapsto a_i x_i \oplus b_i$ (`0, 1, 2, 3 -> A, T, C, G`) with:
   - `SCALE = "221222111311222"`
   - `OFFSET = "200022022200020"`
3. Retain all words of exact GC-weight `7` (**126 distinct words**).

## Exact Verification

`run.py` uses only the Python 3.12 standard library (zero floats, no external inputs, rejects `-O` optimized mode). It generates the code from scratch and exhaustively verifies all $\binom{126}{2} = 7875$ unordered pairs:

| Hamming distance | Unordered pairs |
| ---: | ---: |
| 10 | 3110 |
| 11 | 2673 |
| 12 | 497 |
| 14 | 1412 |
| 15 | 183 |
