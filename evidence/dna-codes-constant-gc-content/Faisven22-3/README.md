# 97,240 ordinary constant-GC DNA words at (18, 8, 9)

The certified interval for the ordinary constant-GC DNA code table is

$$
97{,}240 \le A_4^{\mathrm{GC}}(18, 8, 9) \le 4{,}194{,}304.
$$

- **Comparison:** The [Gaborit–King table](https://rambutan.umassmed.edu/king/dnacodes.html) (June 23, 2010, Table 1, row 18, column 8) lists `87,516 c`. This construction adds **+9,724 words (+11.11%)**.
- **Uncontested cell:** Zero entries on `upstream/main` for ordinary `GC(18, 8, 9)` (merged `mrcoven94-8` targets the separate reverse-complement cell `GC,RC(18, 8, 9) >= 25,740`), zero competing PRs across all 185 open `dna-codes-constant-gc-content` PRs, zero entries in `owhs/DNA_GC_codes_2026` (covers $n \le 16$), and zero desk board claims for ordinary `(18, 8, 9)`.
- **Upper endpoint:** Elementary Singleton bound $4^{n - d + 1} = 4^{11} = 4{,}194{,}304$.
- **Claim format:** `claim.json` uses the strict single-key contract `{"interval": ["97240", "4194304"]}`.

## Construction

Take the `[18, 9, 8]_4` linear code `L` over $\mathbb{F}_4$ (262,144 words) and affine shift `OFFSET = "000000000011000300"` from merged `mrcoven94-8`, and retain every word of exact GC-weight `9` (symbols in `{"C", "G"}`). This yields **97,240 distinct words** of length `18` with minimum Hamming distance `8`.

## Exact Verification

`run.py` uses only the Python 3.12 standard library (zero floats, no external inputs, rejects `-O` optimized mode):

1. Generates all $4^9 = 262{,}144$ codewords of `L` in binary-linear message order so that XOR in message space equals addition in $\mathbb{F}_4^{18}$, verifying `min_wt(L \ {0}) == 8`.
2. Shifts by `OFFSET`, filters to exact GC-weight `9` (`97,240` distinct words), and checks alphabet, length, and GC-weight on every decoded DNA word.
3. Independently computes the exact pairwise Hamming distance spectrum over all $\binom{97{,}240}{2} = 4{,}727{,}760{,}180$ unordered pairs using an exact integer fast Walsh–Hadamard transform (asserting exact divisibility by `262,144` and parity of every count):

| Hamming distance | Unordered pairs |
| ---: | ---: |
| 8 | 53,377,200 |
| 10 | 338,027,400 |
| 12 | 1,383,023,520 |
| 14 | 1,969,643,520 |
| 16 | 929,779,020 |
| 18 | 53,909,520 |
