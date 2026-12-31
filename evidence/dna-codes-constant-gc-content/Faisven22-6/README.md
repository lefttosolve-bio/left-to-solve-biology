# 736 ordinary constant-GC DNA words at (20, 12, 10)

The certified interval for the ordinary constant-GC DNA code table is

$$
736 \le A_4^{\mathrm{GC}}(20, 12, 10) \le 262{,}144.
$$

- **Comparison:** The [Gaborit–King table](https://rambutan.umassmed.edu/king/dnacodes.html) (June 23, 2010, Table 1, row 20, column 12) lists `520 x`. This construction adds **+216 words (+41.54%)**.
- **Uncontested cell:** Zero entries on `upstream/main`, zero competing PRs across all 185+ open `dna-codes-constant-gc-content` PRs (PR #1552 targets the separate reverse-complement cell `GC,RC(20, 12, 10) >= 328`), zero entries in `owhs/DNA_GC_codes_2026` (covers $n \le 16$), and zero desk board claims for ordinary `(20, 12, 10)`.
- **Upper endpoint:** Elementary Singleton bound $4^{n - d + 1} = 4^9 = 262{,}144$.
- **Claim format:** `claim.json` uses the strict single-key contract `{"interval": ["736", "262144"]}`.

## Construction

Take the shortened `[20, 5, 12]_4` linear code over $\mathbb{F}_4$ (`1,024` words, $d_{\min} = 12$) obtained from the Hermitian self-dual extended quadratic-residue `[30, 15, 12]_4` code (same parent code as PR #1552). Apply the coordinatewise affine map with `SCALE = "23323312111121332332"` and `OFFSET = "22022222222200220020"` (mapping `0, 1, 2, 3 -> A, T, C, G`), and retain all words of exact GC-weight `10`, yielding **736 distinct words**.

## Exact Verification

`run.py` uses only the Python 3.12 standard library (zero floats, no external inputs, rejects `-O` optimized mode). It generates the full `1,024`-word code, verifies minimum distance `12`, filters to the `736` GC-weight-`10` words, and exhaustively checks all $\binom{736}{2} = 270,480$ unordered pairs:

| Hamming distance | Unordered pairs |
| ---: | ---: |
| 12 | 60,704 |
| 14 | 47,232 |
| 16 | 130,128 |
| 18 | 28,928 |
| 20 | 3,488 |
