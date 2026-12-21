# 21 constant-GC DNA codewords for A_4^GC(18, 14, 9)

**Claimed certified interval:** `["21", "28"]`, i.e.

$$21 \le A_4^{\mathrm{GC}}(18, 14, 9) \le 28.$$

This strictly improves the Gaborit-King (2010) lower bound for the untouched primary-table cell $(n, d, w) = (18, 14, 9)$ from **20** (`20v`, Montemanni-Smith) to **21** (+1 codeword, +5.0%).

**Novelty and collision check (2026-12-21):**
- **Open PRs:** Checked all 11 open pull requests on `lefttosolve-bio/left-to-solve-biology` for `dna-codes-constant-gc-content` (`#1195`, `#1198`, `#1199`, `#1200`, `#1201`, `#1202`, `#1207`, `#1210`, `#1213`, `#1217`, `#1225`). None target `A_4^GC(18, 14, 9)`.
- **`owhs/DNA_GC_codes_2026`:** Checked all 39 improved entries in `owhs/DNA_GC_codes_2026` (`codes.json` and `README.md`). Neither `GC_n18_d14` nor `GCRC_n18_d14` appears, so there is no explicit or implicit (`2 * GCRC`) improvement over `20v` in that repository.

## Method

### Lower bound (`>= 21`)

`run.py` embeds an explicit list `CODEWORDS` of 21 distinct DNA words of length $n = 18$ over $\{A, C, G, T\}$, each containing exact GC-content $w = 9$ (symbols in $\{C, G\}$), with minimum pairwise Hamming distance at least $d = 14$:

- **Algebraic structure:** The first 18 codewords form a single full orbit under the order-18 GC-preserving Hamming isometry $g(x) = \overline{\mathrm{rot}_1(x)}$ (right cyclic shift by 1 coordinate composed with Watson-Crick complement $A \leftrightarrow T$, $C \leftrightarrow G$). The remaining 3 codewords (`TCGCGAGAAAGCGATCTT`, `GAGAGCACGCTAGAAAGA`, `AATCTTTCTCGCACGTGC`) extend this orbit while maintaining minimum distance 14 across all $\binom{21}{2} = 210$ unordered pairs.
- **Distance distribution:** `{14: 194, 15: 12, 16: 4}` (minimum distance 14).
- **Balance and type:** All 21 words have distinct GC-patterns. Every coordinate contains 10 or 11 symbols in $\{C, G\}$ (nine coordinates at 10, nine at 11), and every individual nucleotide occurs 4, 5, or 6 times per coordinate. The minimum reverse-complement distance is 8 (strictly below 14), so this is an ordinary constant-GC code and not derived from a reverse-complement code.

### Upper bound (`<= 28`)

`run.py` verifies King's (2003) exact integer Plotkin bound directly at $(n, d, w) = (18, 14, 9)$ using zero floating-point arithmetic:

Suppose a constant-GC code of size $M = 29$ existed. Summing Hamming distances over all $M(M - 1) = 812$ ordered distinct pairs yields

$$M(M - 1) d \le M^2 n - \sum_{i=1}^{n} (a_i^2 + t_i^2 + c_i^2 + g_i^2),$$

where $a_i, t_i, c_i, g_i$ count the four nucleotides in coordinate $i$, satisfying $c_i + g_i = s_i$, $a_i + t_i = M - s_i$, and $\sum_{i=1}^{n} s_i = M w = 29 \cdot 9 = 261$.

1. `run.py` exhaustively verifies for every $0 \le k \le 29$ that $\mathrm{hsq}(k) = \lfloor k/2 \rfloor^2 + \lceil k/2 \rceil^2$ equals $\min_{a+b=k}(a^2 + b^2)$ over nonnegative integers.
2. `run.py` verifies that $g(s) = \mathrm{hsq}(s) + \mathrm{hsq}(29 - s)$ is discretely convex on $[0, 29]$ (non-decreasing first differences).
3. By discrete convexity, the balanced allocation (nine coordinates at $s_i = 14$ and nine at $s_i = 15$) achieves the exact global minimum agreement $9 \cdot g(14) + 9 \cdot g(15) = 18 \cdot (98 + 113) = 18 \cdot 211 = 3798$.
4. Evaluating both sides gives the strict contradiction

$$29 \cdot 28 \cdot 14 = 11368 > 11340 = 29^2 \cdot 18 - 3798.$$

Therefore $A_4^{\mathrm{GC}}(18, 14, 9) \le 28$. (This also matches the unrestricted quaternary Plotkin/Delsarte bound $\lfloor 14 / (14 - 3 \cdot 18 / 4) \rfloor = 28$.)

## Verification

`run.py` imports only Python's standard library `json` module, uses zero floating-point values, zero true division (`/`), and zero `assert` statements (all checks raise explicit `ValueError`, so `python3 -O` cannot strip them). It verifies uniqueness, length 18, alphabet `{A, C, G, T}`, exact GC-weight 9, all 210 pairwise Hamming distances $\ge 14$, closure of the first 18 words under $g$, and the strict Plotkin refutation of $M = 29$, printing `{"interval": ["21", "28"]}` on its final line in under 0.1 seconds.

Before opening a pull request against `lefttosolve-bio/left-to-solve-biology`, confirm the folder number `drdedge-2` does not collide with an existing `drdedge-<n>` submission.
