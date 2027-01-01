# 40 ordinary constant-GC DNA words at (20, 15, 10)

The certified interval for the ordinary constant-GC DNA code table is

$$
40 \le A_4^{\mathrm{GC}}(20, 15, 10) \le 4{,}096.
$$

- **Comparison:** The [Gaborit–King table](https://rambutan.umassmed.edu/king/dnacodes.html) (June 23, 2010, Table 1, row 20, column 15) lists `33 v`. This construction adds **+7 words (+21.21%)**.
- **Uncontested cell:** Zero entries on `upstream/main`, zero competing PRs across all 194 open `dna-codes-constant-gc-content` PRs, zero entries in `owhs/DNA_GC_codes_2026` (covers $n \le 16$), and zero desk board claims for `(20, 15, 10)`.
- **Upper endpoint:** Elementary Singleton bound $4^{20 - 15 + 1} = 4^6 = 4{,}096$.
- **Claim format:** `claim.json` uses the strict single-key contract `{"interval": ["40", "4096"]}`.

## Construction

1. Enumerate the 21 projective points of $\mathrm{PG}(2, 4)$ in lexicographic normalized order and drop the last point to obtain the punctured Simplex `[20, 3, 15]_4` linear code over $\mathbb{F}_4$ (`64` words, minimum Hamming distance `15`).
2. Apply the coordinatewise affine map $x_i \mapsto a_i x_i \oplus b_i$ with `SCALE = "12223311311233321332"` and `OFFSET = "20020202220202220000"` (mapping `0, 1, 2, 3 -> A, T, C, G`), preserving all pairwise Hamming distances.
3. Retain all words of exact GC-weight `10` (**40 distinct words**, i.e., `62.5%` of the entire Simplex code!).

## Exact Verification

`run.py` uses only the Python 3.12 standard library (zero floats, no external inputs, rejects `-O` optimized mode). It generates the code from scratch and exhaustively checks all $\binom{40}{2} = 780$ unordered pairs:

| Hamming distance | Unordered pairs |
| ---: | ---: |
| 15 | 528 |
| 16 | 252 |
