# 72 reverse-complement constant-GC DNA words at (16, 11, 8)

The certified interval for the reverse-complement constant-GC DNA code table is

$$
72 \le A_4^{\mathrm{GC,RC}}(16, 11, 8) \le 2,048.
$$

- **Comparison:** Strictly improves Aboluion–Smith–Perkins (2012) `68` (GK 2010 `52 c`) by **+4 words (+5.88%)**.
- **Uncontested cell:** Zero entries on `upstream/main`, zero competing PRs across all 196 open `dna-codes-constant-gc-content` PRs, zero desk board claims for `(16, 11)`, and beats both ASP 2012 (`68`, +4 / +5.88%) and GK 2010 (`52 c`, +20 / +38.46%); no entry in `owhs/DNA_GC_codes_2026`.
- **Upper endpoint:** Elementary Singleton bound $\lfloor 4^{16 - 11 + 1} / 2 \rfloor = 4^{6} / 2 = 2,048$.
- **Claim format:** `claim.json` uses the strict single-key contract `{"interval": ["72", "2048"]}`.

## Construction

1. Construct the cyclic `[17, 4, 12]_4` BCH code over $\mathbb{F}_4$ (`256` codewords, minimum Hamming distance `12`) via $\mathrm{Tr}_{\mathbb{F}_{256}/\mathbb{F}_4}(c \beta^j)$, where $\mathbb{F}_{256} = \mathbb{F}_2[a]/(a^8 + a^4 + a^3 + a^2 + 1)$, $\omega = a^{85}$, and $\beta = a^{15}$.
2. Puncture by dropping coordinate `0` (keeping `[1..16]`, even length `16`, `256/256` reversible) to obtain a linear `[16, 4, 11]_4` code, then apply the coordinatewise affine map $x_i \mapsto a_i x_i \oplus b_i$ (`0, 1, 2, 3 -> A, T, C, G`) with:
   - `SCALE = "2232311221132322"`
   - `OFFSET = "2110312233021003"`
   Because `SCALE` is palindromic (`sc == sc[::-1]`) and `OFFSET` satisfies `og[n-1-i] == og[i] ^ 1`, the affine coset is 100% closed under Watson–Crick reverse-complement (`A <-> T`, `C <-> G`). Filtering to words of GC-weight `8` with $d_H(x, \mathrm{rc}(x)) \ge 11$ and retaining the lexicographically smaller member of each pair yields **72 words**.

## Exact Verification

`run.py` uses only the Python 3.12 standard library (zero floats, no external inputs, rejects `-O` optimized mode). It generates the code from scratch and exhaustively verifies all $\binom{72}{2} = 2556$ unordered pairs and all 5184 cross reverse-complement pairs:

| Hamming distance | Unordered pairs |
| ---: | ---: |
| 11 | 1364 |
| 12 | 800 |
| 15 | 364 |
| 16 | 28 |

### Cross reverse-complement distances (5184 ordered pairs $(x, \mathrm{rc}(y))$)

| Hamming distance | Ordered pairs |
| ---: | ---: |
| 11 | 2456 |
| 12 | 1600 |
| 15 | 1000 |
| 16 | 128 |

