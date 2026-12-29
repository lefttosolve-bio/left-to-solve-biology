# 140 reverse-complement constant-GC DNA words at (7, 3, 3)

$$
\boxed{140 \le A_4^{\mathrm{GC,RC}}(7, 3, 3) \le 400}
$$

This submission certifies an explicit set of **140** DNA words of length $n = 7$ over $\{A, C, G, T\}$, each with constant GC weight $w = 3$, satisfying $d_H(x, y) \ge 3$ for all distinct $x, y \in C$ and $d_H(x, \mathrm{rc}(y)) \ge 3$ for all $x, y \in C$ (including $x = y$, where $\mathrm{rc}$ denotes Watson-Crick reverse complement).

## Comparison and literature notes

| Source | Reported $A_4^{\mathrm{GC,RC}}(7, 3, 3)$ | Witness verified? | Gain of 140 |
| --- | ---: | --- | ---: |
| Chee-Ling (2008) | 135 | Literature table | +5 (+3.70%) |
| Gaborit-King table (updated 2010) | 135 | Literature table (cites Chee-Ling) | +5 (+3.70%) |
| Aboluion-Smith-Perkins (2011/2012) | 135 | Literature table | +5 (+3.70%) |
| owhs/DNA_GC_codes_2026 (GCRC_n7_d3.txt) | 138 | Yes (explicit word list) | +2 (+1.45%) |
| **This submission** | **140** | **Yes (run.py checks all 39,060 pairs)** | - |

**Unverified literature claim (Rasool et al. 2022):** Table 3 of Rasool et al. (2022) lists 243 for (7, 3, 3). No word list is published, the linked GitHub repository returns HTTP 404, and their published example at (10, 7) violates the GC-weight, self-reverse-complement, and minimum-distance constraints (as documented in PR #855 and #820). It is therefore not counted as a verified competing lower bound, though our upper bound of 400 does not exclude 243.

## Method and error analysis

**Lower bound (140):** Starting from the verified 138-word code GCRC_n7_d3.txt from [owhs/DNA_GC_codes_2026](https://github.com/owhs/DNA_GC_codes_2026), we built the canonical $\{x, \mathrm{rc}(x)\}$ conflict graph over the closest outsiders (1,898 pairs covering cnt <= 6) and ran multithreaded C++ iterated local search (tight 1-1 plateau swaps, low-conflict cluster forcing, and destroy-and-refill perturbations). This improved the code from 138 to 140.

**Verification (run.py):** Uses only the Python 3.12 standard library with exact integer/string arithmetic and no network access. It reconstructs all 140 mates $\mathrm{rc}(x)$, verifies alphabet, length 7, exact GC count 3, involution $\mathrm{rc}(\mathrm{rc}(x)) = x$, distinctness of all 280 strings, and checks every unordered pair among the 280 strings ($\binom{280}{2} = 39{,}060$ literal character-by-character comparisons) for distance $\ge 3$. Optimization flags (-O, -OO) are rejected so assertions always execute. There is zero floating-point error.

**Upper bound (400):** For any valid GCRC(7, 3, 3) code $C$, every mate satisfies $d_H(x, \mathrm{rc}(y)) \ge 3 > 0$, so $C$ and $\mathrm{rc}(C)$ are disjoint and $D = C \cup \mathrm{rc}(C)$ has $2|C|$ distinct length-7 words with GC weight 3 and pairwise Hamming distance $\ge 3$. Deleting the last $d - 1 = 2$ coordinates maps $D$ injectively onto length-5 strings over $\{A, C, G, T\}$ whose GC weight lies in $\{1, 2, 3\}$. The number of such length-5 strings is
$$
\left(\binom{5}{1} + \binom{5}{2} + \binom{5}{3}\right) \cdot 2^5 = (5 + 10 + 10) \cdot 32 = 800.
$$
Thus $2|C| \le 800$, giving the exact bound $|C| \le 400$.

## Overlap check and credits

We checked the 10 merged contributions and all 193 PRs (181 open, 12 closed) matching dna-codes-constant-gc-content in lefttosolve-bio/left-to-solve-biology; none claims GCRC(7, 3, 3).

We credit [owhs/DNA_GC_codes_2026](https://github.com/owhs/DNA_GC_codes_2026) for the verified 138-word warm-start code (codes/GCRC_n7_d3.txt), the prior literature (Chee-Ling 2008, Gaborit-King 2010, Aboluion-Smith-Perkins 2011/2012), and earlier contributors to this problem.

## Reproduction

```bash
python3.12 -I run.py
```

The first stdout line is a compact JSON object containing all 140 words and exact distance histograms. The last line matches claim.json:

```json
{"interval": ["140", "400"]}
```
