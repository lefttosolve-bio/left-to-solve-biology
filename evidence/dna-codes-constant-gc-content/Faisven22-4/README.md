# 92,784 ordinary constant-GC DNA words at (19, 8, 9)

The certified interval for the ordinary constant-GC DNA code table is

$$
92{,}784 \le A_4^{\mathrm{GC}}(19, 8, 9) \le 16{,}777{,}216.
$$

- **Comparison:** The [Gaborit–King table](https://rambutan.umassmed.edu/king/dnacodes.html) (June 23, 2010, Table 1, row 19, column 8) lists `92,378 c`. This construction adds **+406 words (+0.44%)**.
- **Uncontested cell:** Zero entries on `upstream/main` for ordinary `GC(19, 8, 9)` (merged `mrcoven94-9` targets the separate reverse-complement cell `GC,RC(19, 8, 9) >= 36,322`), zero competing PRs across all 185 open `dna-codes-constant-gc-content` PRs, zero entries in `owhs/DNA_GC_codes_2026` (covers $n \le 16$), and zero desk board claims for ordinary `(19, 8, 9)`.
- **Upper endpoint:** Elementary Singleton bound $4^{n - d + 1} = 4^{12} = 16{,}777{,}216$.
- **Claim format:** `claim.json` uses the strict single-key contract `{"interval": ["92784", "16777216"]}`.

## Construction

Take the `[19, 9, 8]_4` quadratic-residue linear code `parent` over $\mathbb{F}_4$ (262,144 words, all of even GC-weight) and coordinate scaling `SCALE = "3333221221331332222"` from merged `mrcoven94-9`. Shift by the odd-GC-weight vector `OFFSET = "0000200000000000000"` (single coordinate `4` shifted by `2`, i.e., `A <-> C` and `T <-> G`), and retain every word of exact GC-weight `9` (`92,784` distinct words).

## Exact Verification

`run.py` uses only the Python 3.12 standard library (zero floats, no external inputs, rejects `-O` optimized mode):

1. Generates all $4^9 = 262{,}144$ codewords of `parent` in $\mathbb{F}_2$-linear message order so that XOR in message space equals addition in $\mathbb{F}_4^{19}$, verifying `min_wt(parent \ {0}) == 8` and even GC-weight parity.
2. Shifts by `OFFSET`, filters to exact GC-weight `9` (`92,784` distinct words), and checks alphabet, length, and GC-weight on every decoded DNA word.
3. Independently computes the exact pairwise Hamming distance spectrum over all $\binom{92{,}784}{2} = 4{,}304{,}388{,}928$ unordered pairs using an exact integer fast Walsh–Hadamard transform (asserting exact divisibility by `262,144` and parity of every count):

| Hamming distance | Unordered pairs |
| ---: | ---: |
| 8 | 9,402,632 |
| 9 | 44,169,088 |
| 10 | 88,106,688 |
| 11 | 163,959,272 |
| 12 | 469,954,216 |
| 13 | 706,283,248 |
| 14 | 802,680,384 |
| 15 | 884,729,720 |
| 16 | 659,062,344 |
| 17 | 337,818,848 |
| 18 | 119,793,360 |
| 19 | 18,429,136 |
