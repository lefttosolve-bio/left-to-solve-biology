# 3,216 reverse-complement constant-GC DNA words at (20, 10, 10)

The certified interval for the reverse-complement constant-GC DNA code table is

$$
3{,}216 \le A_4^{\mathrm{GC,RC}}(20, 10, 10) \le 2{,}097{,}152.
$$

- **Comparison:** The [Gaborit–King table](https://rambutan.umassmed.edu/king/dnacodes.html) (June 23, 2010, Table 2, row 20, column 10) lists `2,868 c` (unchanged in Aboluion–Smith–Perkins 2012). This construction adds **+348 words (+12.13%)**.
- **Uncontested cell:** Zero entries on `upstream/main`, zero competing PRs across all 190 open `dna-codes-constant-gc-content` PRs, zero entries in `owhs/DNA_GC_codes_2026` (covers $n \le 16$), and zero desk board claims for `(20, 10, 10)`.
- **Upper endpoint:** Elementary Singleton bound on `code + mates` ($2|C| \le 4^{20-10+1} = 4^{11} \implies |C| \le 2{,}097{,}152$).
- **Claim format:** `claim.json` uses the strict single-key contract `{"interval": ["3216", "2097152"]}`.

## Construction

1. Start from the Hermitian self-dual extended quadratic-residue `[30, 15, 12]_4` code over $\mathbb{F}_4$ (length-29 Legendre seed extended by coordinate sum at index `29`).
2. Puncture `{0, 29}` and shorten at `{1, 28, 2, 27, 3, 26, 4, 25}`, keeping `[5..24]` to obtain a **reversible** `[20, 7, 10]_4` linear code `L` (`16,384` words, $d_{\min} = 10$, `rev(L) == L`).
3. Apply palindromic scaling `SCALE = "33322123233232122333"` and RC-equivariant shift `OFFSET = "02022220023113333131"` (`rc_bits(OFFSET) == OFFSET`, closing the coset identically under Watson–Crick reverse-complement).
4. Retain all words of exact GC-weight `10` with $d_H(x, \overline{x}^R) \ge 10$ (`6,432` words) and take the lexicographically smaller representative from each `{x, rc(x)}` pair (**3,216 words**).

## Exact Verification

`run.py` uses only the Python 3.12 standard library (zero floats, no external inputs, rejects `-O` optimized mode). It generates `L` in $\mathbb{F}_2$-linear message order, verifies minimum distance `10`, reversibility, RC-closure, self-RC distance `>= 10`, and computes the exact pairwise distance spectrum over all $\binom{6{,}432}{2} = 20,682,096$ unordered pairs in `code + mates` via exact integer FWHT:

| Hamming distance | Unordered pairs in `code + mates` |
| ---: | ---: |
| 10 | 334,400 |
| 11 | 581,184 |
| 12 | 1,612,128 |
| 13 | 1,460,032 |
| 14 | 4,262,080 |
| 15 | 3,287,360 |
| 16 | 4,968,944 |
| 17 | 2,003,136 |
| 18 | 1,735,552 |
| 19 | 309,376 |
| 20 | 127,904 |
