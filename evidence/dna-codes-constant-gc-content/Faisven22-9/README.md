# 896 reverse-complement constant-GC DNA words at (20, 11, 10)

The certified interval for the reverse-complement constant-GC DNA code table is

$$
896 \le A_4^{\mathrm{GC,RC}}(20, 11, 10) \le 524{,}288.
$$

- **Comparison:** The [Gaborit–King table](https://rambutan.umassmed.edu/king/dnacodes.html) (June 23, 2010, Table 2, row 20, column 11) lists `766 c` (unchanged in Aboluion–Smith–Perkins 2012). This construction adds **+130 words (+16.97%)**.
- **Uncontested cell:** Zero entries on `upstream/main`, zero competing PRs across all 194 open `dna-codes-constant-gc-content` PRs, zero entries in `owhs/DNA_GC_codes_2026` (covers $n \le 16$), and zero desk board claims for `(20, 11, 10)`.
- **Upper endpoint:** Elementary Singleton bound on `code + mates` ($2|C| \le 4^{20-11+1} = 4^{10} \implies |C| \le 524{,}288$).
- **Claim format:** `claim.json` uses the strict single-key contract `{"interval": ["896", "524288"]}`.

## Construction

1. Start from the Hermitian self-dual extended quadratic-residue `[30, 15, 12]_4` code over $\mathbb{F}_4$ (length-29 Legendre seed extended by coordinate sum at index `29`).
2. Puncture `{0}` and shorten at `{29, 1, 28, 2, 27, 3, 26, 4, 25}`, keeping `[5..24]` to obtain a **reversible** `[20, 6, 11]_4` linear code `L` (`4,096` words, $d_{\min} = 11$, `rev(L) == L`).
3. Apply palindromic scaling `SCALE = "23323322111122332332"` and RC-equivariant shift `OFFSET = "00020220201313313111"` (`rc_bits(OFFSET) == OFFSET`, closing the coset identically under Watson–Crick reverse-complement).
4. Retain all words of exact GC-weight `10` with $d_H(x, \overline{x}^R) \ge 11$ (`1,792` words) and take the lexicographically smaller representative from each `{x, rc(x)}` pair (**896 words**).

## Exact Verification

`run.py` uses only the Python 3.12 standard library (zero floats, no external inputs, rejects `-O` optimized mode). It verifies minimum distance `11`, reversibility, RC-closure, self-RC distance `>= 11`, and computes the exact pairwise distance spectrum over all $\binom{1{,}792}{2} = 1,604,736$ unordered pairs in `code + mates` via exact integer FWHT:

| Hamming distance | Unordered pairs in `code + mates` |
| ---: | ---: |
| 11 | 84,704 |
| 12 | 104,496 |
| 13 | 229,104 |
| 14 | 68,784 |
| 15 | 480,112 |
| 16 | 233,808 |
| 17 | 310,928 |
| 18 | 42,064 |
| 19 | 43,824 |
| 20 | 6,912 |
