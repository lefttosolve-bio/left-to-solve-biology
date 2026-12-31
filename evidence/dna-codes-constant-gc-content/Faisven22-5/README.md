# 328 reverse-complement constant-GC DNA words at (20, 12, 10)

The certified interval for the reverse-complement constant-GC DNA code table is

$$
328 \le A_4^{\mathrm{GC,RC}}(20, 12, 10) \le 131{,}072.
$$

- **Comparison:** The [Gaborit–King table](https://rambutan.umassmed.edu/king/dnacodes.html) (June 23, 2010, Table 2, row 20, column 12) lists `179 c` (unchanged in Aboluion–Smith–Perkins 2012). This construction adds **+149 words (+83.24%)**.
- **Uncontested cell:** Zero entries on `upstream/main`, zero competing PRs across all 185+ open `dna-codes-constant-gc-content` PRs, zero entries in `owhs/DNA_GC_codes_2026` (covers $n \le 16$), and zero desk board claims for `(20, 12, 10)`.
- **Upper endpoint:** Elementary Singleton bound on `code + mates` ($2|C| \le 4^{20 - 12 + 1} = 4^9 = 262{,}144 \implies |C| \le 131{,}072$).
- **Claim format:** `claim.json` uses the strict single-key contract `{"interval": ["328", "131072"]}`.

## Construction

1. Start from the Hermitian self-dual extended quadratic-residue `[30, 15, 12]_4` code over $\mathbb{F}_4$ (length-29 Legendre seed extended by the coordinate sum at index `29`).
2. Shorten at coordinates `{0, 29, 1, 28, 2, 27, 3, 26, 4, 25}`, retaining `[5..24]` to obtain a **reversible** `[20, 5, 12]_4` linear code `L` (`1,024` words, $d_{\min} = 12$, `rev(L) == L`).
3. Apply the palindromic scaling `SCALE = "13321221322312212331"` and RC-equivariant shift `OFFSET = "20022222023133333113"` (satisfying `rev(OFFSET) ^ 1^20 == OFFSET`, so Watson–Crick reverse-complement maps the affine coset identically onto itself).
4. Keep all words of exact GC-weight `10` with $d_H(x, \overline{x}^R) \ge 12$, and take the lexicographically smaller representative from each `{x, rc(x)}` pair, yielding **328 words** (`656` words including all RC mates, minimum pairwise distance `12`).

## Exact Verification

`run.py` uses only the Python 3.12 standard library (zero floats, no external inputs, rejects `-O` optimized mode). It generates the full `1,024`-word code `L`, checks minimum distance `12`, reversibility, and RC-closure, verifies every word in `code + mates` (`656` words) has length `20`, alphabet in `{A,T,C,G}`, exact GC-weight `10`, and $d_H(x, \overline{x}^R) \ge 12$, and exhaustively checks all $\binom{656}{2} = 214,840$ unordered pairs:

| Hamming distance | Pairs in `code + mates` |
| ---: | ---: |
| 12 | 48,432 |
| 14 | 37,216 |
| 16 | 103,320 |
| 18 | 22,944 |
| 20 | 2,928 |
