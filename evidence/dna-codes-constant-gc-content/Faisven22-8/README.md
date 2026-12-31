# 6,488 ordinary constant-GC DNA words at (20, 10, 10)

The certified interval for the ordinary constant-GC DNA code table is

$$
6{,}488 \le A_4^{\mathrm{GC}}(20, 10, 10) \le 4{,}194{,}304.
$$

- **Comparison:** The [Gaborit–King table](https://rambutan.umassmed.edu/king/dnacodes.html) (June 23, 2010, Table 1, row 20, column 10) lists `5,882 c`. This construction adds **+606 words (+10.30%)**.
- **Uncontested cell:** Zero entries on `upstream/main`, zero competing PRs across all 190 open `dna-codes-constant-gc-content` PRs (`Faisven22-7` targets the separate reverse-complement cell `GC,RC(20, 10, 10) >= 3,216`), zero entries in `owhs/DNA_GC_codes_2026` (covers $n \le 16$), and zero desk board claims for ordinary `(20, 10, 10)`.
- **Upper endpoint:** Elementary Singleton bound $4^{n - d + 1} = 4^{11} = 4{,}194{,}304$.
- **Claim format:** `claim.json` uses the strict single-key contract `{"interval": ["6488", "4194304"]}`.

## Construction

Take the same `[20, 7, 10]_4` linear code (`16,384` words, $d_{\min} = 10$) obtained from the Hermitian self-dual extended quadratic-residue `[30, 15, 12]_4` code as `Faisven22-7`, apply `SCALE = "33322123233232122333"` and `OFFSET = "02022220022002222020"` (dropping the self-RC filter), and retain all words of exact GC-weight `10` (**6,488 distinct words**).

## Exact Verification

`run.py` uses only the Python 3.12 standard library (zero floats, no external inputs, rejects `-O` optimized mode). It generates all `16,384` codewords in $\mathbb{F}_2$-linear message order, checks `min_wt == 10`, verifies every decoded DNA word, and computes the exact pairwise distance spectrum over all $\binom{6{,}488}{2} = 21,043,828$ unordered pairs via exact integer FWHT:

| Hamming distance | Unordered pairs |
| ---: | ---: |
| 10 | 339,416 |
| 11 | 591,024 |
| 12 | 1,640,132 |
| 13 | 1,484,176 |
| 14 | 4,336,864 |
| 15 | 3,350,832 |
| 16 | 5,055,704 |
| 17 | 2,036,912 |
| 18 | 1,764,496 |
| 19 | 314,336 |
| 20 | 129,936 |
