# 464 ordinary constant-GC DNA words at (17, 10, 8)

The certified interval for the ordinary constant-GC DNA code table is

$$
464 \le A_4^{\mathrm{GC}}(17, 10, 8) \le 65{,}536.
$$

- **Comparison:** The [Gaborit–King table](https://rambutan.umassmed.edu/king/dnacodes.html) (June 23, 2010, Table 1, row 17, column 10) lists `380 l`. This construction adds **+84 words (+22.11%)**.
- **Uncontested cell:** Zero entries on `upstream/main`, zero competing open PRs across all 185 open `dna-codes-constant-gc-content` PRs, zero entries in `owhs/DNA_GC_codes_2026` (which covers $n \le 16$), and zero desk board claims cover `(17, 10, 8)`.
- **Upper endpoint:** The elementary Singleton bound $4^{n - d + 1} = 4^8 = 65{,}536$ (projection onto the first 8 coordinates is injective because agreeing on 8 positions implies Hamming distance $\le 9 < 10$).
- **Claim format:** `claim.json` uses the strict single-key contract `{"interval": ["464", "65536"]}`.

## Construction

Starting from Gulliver's `[18, 6, 10]_4` quasi-cyclic linear code over $\mathbb{F}_4$ (generator polynomials `("200101", "012222", "331111")`, as used in merged `mrcoven94-7`):

1. Take the coset with coordinate `0` equal to `2` (`2` in $\mathbb{F}_4$, i.e. $\omega$) and delete coordinate `0`, yielding `1,024` distinct words of length `17` with pairwise Hamming distance $\ge 10$.
2. Apply the coordinatewise affine map $x_i \mapsto a_i x_i \oplus (2 b_i)$ over $\mathbb{F}_4$ with `SCALE = "12233132132311223"` and `OFFSET = "00000000001011101"`, mapping `0, 1, 2, 3 -> A, T, C, G` (which preserves all pairwise Hamming distances).
3. Filter to exact GC-weight `8` (symbols in `{"C", "G"}`), yielding **464 distinct words**.

## Exact Verification

`run.py` uses only the Python 3.12 standard library (zero floats, no external files, rejects `-O` optimized mode). It constructs the full `[18, 6, 10]_4` code from scratch, verifies its minimum distance `10`, forms the `1,024`-word coset, filters to the `464` GC-weight-`8` words, and exhaustively checks all $\binom{464}{2} = 107{,}416$ unordered pairs:

| Hamming distance | Pairs |
| ---: | ---: |
| 10 | 17,480 |
| 12 | 41,836 |
| 14 | 37,808 |
| 16 | 10,292 |
