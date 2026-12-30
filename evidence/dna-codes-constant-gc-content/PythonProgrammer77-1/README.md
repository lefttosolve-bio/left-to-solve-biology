# A 142-word reverse-complement constant-GC DNA code at (11, 6, 5)

**Claim.** We certify the exact integer enclosure

$$142 \le A_4^{\mathrm{GC,RC}}(11, 6, 5) \le 785$$

for reverse-complement constant-GC DNA codes of length $n = 11$, minimum Hamming distance $d = 6$, and GC-content $w = 5$ (the `A4^GC,RC` table of Gaborit and King).

## Comparison with Prior Records

- **Gaborit and King (2010 table):** $A_4^{\mathrm{GC,RC}}(11, 6, 5) \ge 117$ (`rambutan.umassmed.edu/king/dnacodes.html`).
- **Oscar (`owhs/DNA_GC_codes_2026`, Oct 2026):** $A_4^{\mathrm{GC,RC}}(11, 6, 5) \ge 132$ (which also audited Aboluion 2011/2012, Montemanni–Smith–Koul 2014, and Sangroniz–Martinez 2019).
- **This submission:** $A_4^{\mathrm{GC,RC}}(11, 6, 5) \ge 142$, improving the Oct 2026 record by **+10 codewords** (and Gaborit–King 2010 by **+25 codewords**). This is an unclaimed cell of the reverse-complement constant-GC table (the primary ordinary-GC cell `(10, 6, 5)` remains at `152`).

## Method and Verification

### Lower Bound ($142$)
The 142-word code is embedded explicitly in `run.py`. It was discovered by a 16-core C++20 bit-packed local search starting from the 132-word seed of `owhs/DNA_GC_codes_2026`, maintaining exact conflict counts `conf[v]` and unique-blocker XOR tags `xor_id[v]` across all $866{,}816$ self-RC-feasible words of length 11 and GC-weight 5, with exact 1-for-2 bucket upgrades, Dynamic Local Search (DLS) vertex-penalty tabu plateau swaps, and localized ruin-and-recreate perturbations. The search program is not required for verification.

`run.py` uses only the Python standard library and exact integer arithmetic to verify:
1. All 142 words have length 11, alphabet `{A, C, G, T}`, exact GC-weight 5, and are pairwise distinct.
2. All $142$ self-reverse-complement distances satisfy $d_H(x, \overline{x}^{\,R}) \ge 6$.
3. All $\binom{142}{2} = 10{,}011$ unordered pairs satisfy both $d_H(x, y) \ge 6$ and $d_H(x, \overline{y}^{\,R}) = d_H(y, \overline{x}^{\,R}) \ge 6$.

### Upper Bound ($785$)
Let $C$ be any valid $(11, 6, 5)$ `GC,RC` code of size $M$.
1. **RC-closure (King 2003):** Since $d_H(x, \overline{y}^{\,R}) \ge 6$ for all $x, y \in C$ (including $x = y$) and reverse-complement preserves both GC-weight and Hamming distance, $C^* = C \cup \overline{C}^{\,R}$ is an ordinary $(11, 6, 5)$ constant-GC code of size $|C^*| = 2M$.
2. **Exact constant-GC shells:** In the ambient space $V = \{x \in \{A,C,G,T\}^{11} : \mathrm{wt}_{\mathrm{GC}}(x) = 5\}$ of size $|V| = \binom{11}{5} 2^{11} = 946{,}176$, every word has exact shell sizes $|S_0| = 1$, $|S_1| = 11$, $|S_2| = \binom{11}{2} + 4\cdot 5\cdot 6 = 175$ (hence $|B_2| = 187$), and $|S_3| = \binom{11}{3} + 4\cdot 5\cdot 6\cdot 9 = 1245$. `run.py` verifies all four shell sizes by direct enumeration around `CCCCCAAAAAA`.
3. **Disjoint-support radius-3 Johnson bound:** Since $d = 6$, the radius-2 balls $B_2(c)$ ($c \in C^*$) are pairwise disjoint. Furthermore, if $c_1, \dots, c_r \in C^*$ all satisfy $d_H(c_i, z) = 3$ for a common $z \in V$, then their 3-element difference supports $\mathrm{supp}(c_i - z) \subseteq \{1, \dots, 11\}$ must be pairwise disjoint; otherwise two would share a coordinate, giving $|\mathrm{supp}(c_i - z) \cup \mathrm{supp}(c_j - z)| \le 5$ and hence $d_H(c_i, c_j) \le 5 < 6$. Thus $r \le \lfloor 11 / 3 \rfloor = 3$.
4. **Double counting:** $|C^*| \cdot (3 |B_2| + |S_3|) \le 3 |V| \implies 1806 |C^*| \le 2{,}838{,}528 \implies |C^*| \le 1571 \implies M \le \lfloor 1571/2 \rfloor = 785$.

## Error Analysis and Runtime
All computations in `run.py` use exact Python integers with zero floating-point operations, so there is no rounding error. Runtime is under 0.5 seconds on one CPU core with minimal memory (< 20 MB).

## Sources and Credit
- Starting seed: `GCRC_n11_d6` (132 words) from Oscar (`owhs/DNA_GC_codes_2026`, Oct 2026).
- Tables and bounds: P. Gaborit and O. D. King (2005/2010); O. D. King, *Bounds for DNA codes with constant GC-content*, Electron. J. Combin. 10 (2003), #R33.
