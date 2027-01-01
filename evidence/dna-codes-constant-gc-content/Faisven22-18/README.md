# 480 ordinary constant-GC DNA words at (13, 7, 6)

The certified interval for the ordinary constant-GC DNA code table is

$$
480 \le A_4^{\mathrm{GC}}(13, 7, 6) \le 16,384.
$$

- **Comparison:** The [Gaborit–King table](https://rambutan.umassmed.edu/king/dnacodes.html) (June 23, 2010, Table 1, row `13`, column `7`) lists `464`. This construction adds **+16 words (+3.45%)**.
- **Uncontested cell:** Zero entries on `upstream/main`, zero competing PRs across all 196+ open `dna-codes-constant-gc-content` PRs, zero entries in Aboluion–Smith–Perkins (2012), and `owhs/DNA_GC_codes_2026` covers only `GCRC(13, 7, 6)`, not ordinary `GC(13, 7, 6)`.
- **Upper endpoint:** Elementary Singleton bound $4^{13 - 7 + 1} = 4^7 = 16{,}384$.
- **Claim format:** `claim.json` uses the strict single-key contract `{"interval": ["480", "16384"]}`.

## Construction

1. Generate the `[13, 5, 7]_4` linear code over $\mathbb{F}_4$ obtained by puncturing 1 coordinate and shortening 4 coordinates from the optimal `[18, 9, 8]_4` linear code (codetables.de BKLC, `1,024` words, $d_{\min} \ge 7$).
2. Scale coordinates by the full-weight dual codeword `SCALE = "2321131131332"` (with zero offset `OFFSET = "0000000000000"`, mapping `0, 1, 2, 3 -> A, T, C, G`). Because `SCALE` lies in $C^\perp$, every $\mathbb{F}_2$-basis GC-bit vector has even weight, so all `1,024` codewords land in even GC-weight cosets, pushing the `w = 6` slice to **480 words** (`46.875%` of the entire linear code!).

## Exact Verification

`run.py` uses only the Python 3.12 standard library (zero floats, no external inputs, rejects `-O` optimized mode). An exact integer fast Walsh–Hadamard transform (FWHT) autocorrelation verifies all $\binom{480}{2} = 114{,}960$ unordered pairs:

| Hamming distance | Unordered pairs |
| ---: | ---: |
| 7 | 12,432 |
| 8 | 9,904 |
| 9 | 33,200 |
| 10 | 13,248 |
| 11 | 35,504 |
| 12 | 6,560 |
| 13 | 4,112 |
