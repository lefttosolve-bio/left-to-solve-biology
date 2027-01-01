# 150 ordinary constant-GC DNA words at (16, 11, 8)

The certified interval for the ordinary constant-GC DNA code table is

$$
150 \le A_4^{\mathrm{GC}}(16, 11, 8) \le 4,096.
$$

- **Comparison:** Strictly improves Gaborit–King (2010) `117 c` by **+33 words (+28.21%)**.
- **Uncontested cell:** Zero entries on `upstream/main`, zero competing PRs across all 196 open `dna-codes-constant-gc-content` PRs, zero desk board claims for `(16, 11)`, and no entry in Aboluion–Smith–Perkins (2012) or `owhs/DNA_GC_codes_2026`.
- **Upper endpoint:** Elementary Singleton bound $4^{16 - 11 + 1} = 4^{6} = 4,096$.
- **Claim format:** `claim.json` uses the strict single-key contract `{"interval": ["150", "4096"]}`.

## Construction

1. Construct the cyclic `[17, 4, 12]_4` BCH code over $\mathbb{F}_4$ (`256` codewords, minimum Hamming distance `12`) via $\mathrm{Tr}_{\mathbb{F}_{256}/\mathbb{F}_4}(c \beta^j)$, where $\mathbb{F}_{256} = \mathbb{F}_2[a]/(a^8 + a^4 + a^3 + a^2 + 1)$, $\omega = a^{85}$, and $\beta = a^{15}$.
2. Puncture by dropping coordinate `0` (keeping `[1..16]`) to obtain a linear `[16, 4, 11]_4` code, then apply the coordinatewise affine map $x_i \mapsto a_i x_i \oplus b_i$ (`0, 1, 2, 3 -> A, T, C, G`) with:
   - `SCALE = "3312212112122133"`
   - `OFFSET = "0220020022220002"`
3. Retain all words of exact GC-weight `8` (**150 distinct words**).

## Exact Verification

`run.py` uses only the Python 3.12 standard library (zero floats, no external inputs, rejects `-O` optimized mode). It generates the code from scratch and exhaustively verifies all $\binom{150}{2} = 11175$ unordered pairs:

| Hamming distance | Unordered pairs |
| ---: | ---: |
| 11 | 5600 |
| 12 | 3496 |
| 15 | 1888 |
| 16 | 191 |
