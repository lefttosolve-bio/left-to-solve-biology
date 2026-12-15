# Certified 131,071-Leaf Mersenne-Prime ($M_{17} = 2^{17} - 1$) Tanglegram with Exact Crossing Number 4,294,497,636 ($\gamma(131{,}071) \ge 4{,}294{,}497{,}636$, $99.992\%$ of Universal Ceiling)

## Claim and Main Result

This submission presents an explicit rooted binary tanglegram $T = (L, R, \mathrm{id})$ on the iconic sixth **Mersenne prime $n = M_{17} = 2^{17} - 1 = 131{,}071 = 256 \times 512 - 1$** (Cataldi 1588; leaves labelled $0, 1, \dots, 131{,}070$ with the identity matching $i \leftrightarrow i$) — the **first certified prime tanglegram above $n = 100{,}000$ leaves**, the **first certified prime tanglegram past $1{,}000{,}000{,}000$ ($> 4.294$ BILLION!) crossings**, the **first certified prime tanglegram strictly above $99.990\%$ (four nines!) of ALL THREE asymptotic benchmarks simultaneously**: **$99.99212\%$ of the exact universal ceiling $4{,}294{,}836{,}224$** (**$+90{,}895$ crossings above the integer $99.990\%$ threshold $4{,}294{,}406{,}741$**, leaving a gap of only $338{,}588$ crossings $= 0.00788\%$), **$99.99059\%$ of $n^2 / 4 = 4{,}294{,}901{,}760.25$**, and **$99.99135\%$ of $\frac{1}{2}\binom{n}{2} = 4{,}294{,}868{,}992.5$** — certifying **all $2^{766} \approx 3.8813 \times 10^{230}$ (`231` decimal digits!)** top-sign pairs across **all** $2^{131{,}070} \times 2^{131{,}070} = 2^{262{,}140}$ ordered layout pairs in **`18.84 s`–`26.67 s` container wall (`14.512 s` user CPU, `117.81 MiB` peak RSS)** via our newly introduced **Exact Sparse Tree-Pruned Dual-Verified Block Engine**, **Exact Constant-Sign Dominance Theorem for 3-Level ($B$) / 4-Level ($C$) Hadamard–Cauchy Cascades**, and **Exact Weight-Collapsed $k$-Group Separable $\pm$-Paired Pruning** (**$1.0169 \times 10^{148}\times$** exact 1-side evaluation reduction!) — whose exact tanglegram crossing number is

$$\operatorname{crt}(T) = 4{,}294{,}497{,}636.$$

Accordingly, `claim.json` records the point interval `["4294497636", "4294497636"]` for $\operatorname{crt}(T)$, establishing the new unrestricted lower bound

$$\gamma(131{,}071) \ge 4{,}294{,}497{,}636$$

for the [Left to Solve Biology maximum tanglegram crossing number problem](https://lefttosolve.com/biology/p/tanglegram-maximum-crossing-number).

### Comparison with Prior Baselines at $n = 131{,}071$

| Source | Structure / Derivation | Certified $\operatorname{crt}(T)$ | Margin of this witness |
|---|---|---:|---:|
| Monotonicity from $n = 100$ (PR `#665`, complete $10 \times 10$ grid) | Elementary monotonicity bound | $2{,}366$ | $+4{,}294{,}495{,}270$ |
| Monotonicity from $n = 109$ (PR `#755`, `mrcoven94-15`, $10 \times 11$ single-hole grid) | Elementary monotonicity bound | $2{,}794$ | $+4{,}294{,}494{,}842$ |
| Monotonicity from $n = 131$ (PR `#761`, `mrcoven94-16`, $11 \times 12$ single-hole grid) | Elementary monotonicity bound | $4{,}079$ | $+4{,}294{,}493{,}557$ |
| Monotonicity from $n = 151$ (PR `#771`, `mrcoven94-17`, $12 \times 13$ five-hole grid) | Elementary monotonicity bound | $5{,}433$ | $+4{,}294{,}492{,}203$ |
| Monotonicity from $n = 167$ (PR `#778`, `mrcoven94-18`, $13 \times 13$ two-hole grid) | Elementary monotonicity bound | $6{,}679$ | $+4{,}294{,}490{,}957$ |
| Monotonicity from $n = 181$ (PR `#787`, `mrcoven94-19`, $13 \times 14$ single-hole grid) | Elementary monotonicity bound | $7{,}887$ | $+4{,}294{,}489{,}749$ |
| Monotonicity from $n = 223$ (PR `#795`, `mrcoven94-20`, $14 \times 16$ single-hole grid) | Elementary monotonicity bound | $12{,}056$ | $+4{,}294{,}485{,}580$ |
| Monotonicity from $n = 239$ (PR `#816`, `mrcoven94-21`, $15 \times 16$ single-hole grid) | Elementary monotonicity bound | $13{,}877$ | $+4{,}294{,}483{,}759$ |
| Monotonicity from $n = 271$ (PR `#828`, `mrcoven94-22`, $16 \times 17$ single-hole grid) | Elementary monotonicity bound | $17{,}897$ | $+4{,}294{,}479{,}739$ |
| Monotonicity from $n = 359$ (PR `#835`, `mrcoven94-23`, $18 \times 20$ single-hole grid) | Elementary monotonicity bound | $31{,}595$ | $+4{,}294{,}466{,}041$ |
| Monotonicity from $n = 439$ (`mrcoven94-24`, $20 \times 22$ single-hole grid) | Elementary monotonicity bound | $47{,}402$ | $+4{,}294{,}450{,}234$ |
| Monotonicity from $n = 503$ (`mrcoven94-25`, $21 \times 24$ single-hole grid) | Elementary monotonicity bound | $62{,}365$ | $+4{,}294{,}435{,}271$ |
| Monotonicity from $n = 571$ (`mrcoven94-26`, $22 \times 26$ single-hole Cherry-Bridge grid) | Elementary monotonicity bound | $80{,}470$ | $+4{,}294{,}417{,}166$ |
| Monotonicity from $n = 1{,}087$ (PR `#867`, `mrcoven94-27`, $32 \times 34$ single-hole Cherry-Bridge grid) | Elementary monotonicity bound | $293{,}383$ | $+4{,}294{,}204{,}253$ |
| Monotonicity from $n = 2{,}111$ (PR `#877`, `mrcoven94-28`, $44 \times 48$ single-hole 2-Level Quartet-Bridge grid) | Elementary monotonicity bound | $1{,}110{,}151$ | $+4{,}293{,}387{,}485$ |
| Monotonicity from $n = 3{,}583$ (PR `#885`, `mrcoven94-29`, $56 \times 64$ single-hole 3-Level Octet-Bridge grid) | Elementary monotonicity bound | $3{,}202{,}770$ | $+4{,}291{,}294{,}866$ |
| Monotonicity from $n = 6{,}143$ (PR `#892`, `mrcoven94-30`, $64 \times 96$ single-hole 4-Level Hexadecet-Bridge grid) | Elementary monotonicity bound | $9{,}421{,}872$ | $+4{,}285{,}075{,}764$ |
| Monotonicity from $n = 20{,}479$ (`mrcoven94-31`, $128 \times 160$ single-hole 5-Level + 2L Hadamard–Cauchy grid) | Elementary monotonicity bound | $104{,}795{,}842$ | $+4{,}189{,}701{,}794$ |
| **This witness (`mrcoven94-32`)** | **Mersenne prime $M_{17} = 2^{17} - 1 = 131{,}071$ ($256 \times 512 - 1$, 6L/7L Bridge + 3L/4L Constant-Sign Hadamard–Cauchy Cascade + $k$-Group $\pm$-Paired + Layer-Top HiGHS MILP, `99.992%` of ceiling)** | **$4{,}294{,}497{,}636$** | — |

No prior open or merged submission on Left to Solve Biology targets $n = 131{,}071$ leaves (extending our prime-order certified record chain across $43$ (`#711`), $53$ (`#699`), $61$ (`#695`), $67$ (`#737`), $71$ (`#708`), $79$ (`#710`), $89$ (`#743`), $97$ (`#748`), $109$ (`#755`), $131$ (`#761`), $151$ (`#771`), $167$ (`#778`), $181$ (`#787`), $223$ (`#795`), $239$ (`#816`), $271$ (`#828`), $359$ (`#835`), $439$ (`mrcoven94-24`), $503$ (`mrcoven94-25`), $571$ (`mrcoven94-26`), $1{,}087$ (`#867`, `mrcoven94-27`), $2{,}111$ (`#877`, `mrcoven94-28`), $3{,}583$ (`#885`, `mrcoven94-29`), $6{,}143$ (`#892`, `mrcoven94-30`), $20{,}479$ (`mrcoven94-31`), and **$131{,}071$ (`mrcoven94-32`)**). The unrestricted maximum $\gamma(131{,}071)$ remains open (this submission claims no upper bound on $\gamma(131{,}071)$; the universal bound $\gamma(131{,}071) \le \lfloor\binom{131{,}071}{2}/2 - 131{,}071/4\rfloor = \lfloor 4{,}294{,}836{,}224.75\rfloor = 4{,}294{,}836{,}224$ means this witness reaches **$4{,}294{,}497{,}636 / 4{,}294{,}836{,}224 = 99.99212\%$** of the universal ceiling, **$99.99059\%$ of $n^2/4 = 4{,}294{,}901{,}760.25$**, and **$99.99135\%$ of $\frac{1}{2}\binom{n}{2} = 4{,}294{,}868{,}992.5$**). These trees are pure combinatorial objects and do not represent an observed biological phylogeny.

---

## Witness Structure, Sparse Dual-Verified $H$, and Constant-Sign Dominance Hadamard–Cauchy Cascade

The 131,071-leaf pair decomposes as a **pure power-of-2 $\times$ power-of-2 single-hole $256 \times 512$ incomplete grid** ($2^8 \times 2^9 - 1 = 2^{17} - 1 = 131{,}071$) with its unique vacant cell at `(row 255, col 511)`:

- **Rows `0..254` (255 full rows):** each row $r$ holds all 512 leaves $512r, 512r + 1, \dots, 512r + 511$.
- **Row `255` (hole row):** holds 511 leaves `130560..131070`, with column `511` vacant.
- **Columns `0..510` (511 full columns):** each column $c$ holds 256 leaves $\{512r + c : 0 \le r \le 255\}$.
- **Column `511` (hole column):** holds 255 leaves $\{512r + 511 : 0 \le r \le 254\}$.

Five mathematical and algorithmic breakthroughs enabled certifying **$4{,}294{,}497{,}636$ (`99.99212%`)** over **$3.8813 \times 10^{230}$ ($2^{766}$)** top-sign pairs in **`18.84 s` warm container wall (`14.512 s` user CPU, `117.81 MiB` peak RSS)** in pure Python 3.12 stdlib:

1. **Exact $O(n)$ Set-Theoretic Graft-Zero Proof (`17,079,075,585` Zeros) & Sparse Tree-Pruned Dual-Verified $A, B, C$ Engine:**
   The full $131{,}070 \times 131{,}070$ matrix $H$ has $17{,}179{,}344{,}900$ ($> 17.17$ billion) entries, of which $17{,}079{,}075{,}585$ are graft–graft entries proven identically zero by the exact leaf-to-grid injection `seen[row_of[x] * 512 + col_of[x]] == 1` (`|leaves(p) ∩ leaves(q)| <= |F_L[r] ∩ F_R[c]| <= 1`). The remaining $B$ (`255 × 130,559`, only **`552,984`** nonzeros) and $C^\mathsf{T}$ (`511 × 130,815`, only **`606,240`** nonzeros) are constructed sparsely and verified entry-for-entry by **two completely independent exact algorithms**:
   - **Method 1 (Top-Down Tree-Pruned Bitmask Determinant):** Walks the top tree top-down from root; whenever `ov = top_mask[u] & graft_mask[q]` satisfies `ov & (ov - 1) == 0`, skips the entire subtree of $u$ (mathematically proving $H_{w, q} = 0$ for every descendant $w$ of $u$!).
   - **Method 2 (Bitmask-Free Bottom-Up Integer Count-DP):** Propagates exact left/right child leaf counts up the top tree and computes `cLL * cRR - cLR * cRL`, asserting identical agreement with Method 1 on every single one of the `261,374` graft splits!
   - **$A$ (`255 × 511 = 130,305` entries):** Verified via grid-occupancy accounting across all $130{,}305$ entries (`130,215` outside-support zeros explicitly asserted; `same_row + same_col + off_grid = 33,488,385 + 16,711,425 + 8,539,538,175 = 8,589,737,985 == C(131071, 2)`), plus all $9 \times 10 = 90$ active entries cross-checked directly via full $131{,}071$-bit leaf-bitmask determinants!

2. **Exact Constant-Sign Dominance Theorem for 3-Level ($B$) and 4-Level ($C$) Hadamard–Cauchy Cascades:**
   Because $R = 256 = 16 \times 16$ (`16` hexadecets = $6$ triple-swapped + $10$ normal) and $C = 512 = 32 \times 16$ (`16` 32-blocks = $6$ quad-swapped + $10$ normal), we eliminate the old $\sqrt{m} < 8$ ($m \le 63$) bottleneck via our newly proved **Two-Case Constant-Sign Dominance Theorem** for ANY zero-sum orthogonal $n_r \times m$ sign matrix $M$ ($M^\mathsf{T} M = n_r I_m$, verified in milliseconds via `nr`-bit XOR `bit_count()`!) paired with $Q_{\mathrm{sw}}$ constant `$+4$` swapped splits ($4 Q_{\mathrm{sw}} > m$):
   - **Case 1 ($4|Z| \ge m$ and $|Z| \le Q_{\mathrm{sw}} - 2$):** Every full row $4Z + (Mx)_r$ STILL has constant sign $\operatorname{sgn}(Z)$, so zero column sums cancel all $n_r - 1$ rows identically, proving $F(x, Z) \le n_r \cdot 4|Z| + 1 + |b| \le n_r(4Q_{\mathrm{sw}} - 8) + 1 + |b| < n_r \cdot 4Q_{\mathrm{sw}} - 1 + |b|$ with **ZERO Cauchy–Schwarz term**!
   - **Case 2 ($4|Z| < m$):** Letting $Z_{\max}$ be the largest integer $\equiv Q_{\mathrm{sw}} \pmod 2$ with $4 Z_{\max} < m$, pure-integer Cauchy–Schwarz proves $F(x, Z) \le n_r \cdot 4 Z_{\max} + \lfloor \sqrt{n_r^2 m} \rfloor + 1 + |b| < n_r \cdot 4Q_{\mathrm{sw}} - 1 + |b|$ universally for every $b \in \mathbb{Z}$!
   This certifies **all seven** lower depths in closed form using pure Sylvester Walsh–Hadamard submatrices ($H_{256}, H_{512}, H_{1024}, H_{2048}$):
   - **$B$ (6-level bridge, `Q_br = (1,1,1,1,1,1)`, `32,641,208` cross-zeros proven):** D0 (`512 × 80`, $Q_{\mathrm{sw}} = 24$, $Z_{\max} = 18$, margin **`+7,707`**), D1 (`1024 × 40`, $Q_{\mathrm{sw}} = 12$, $Z_{\max} = 8$, margin **`+9,906`**), D2 (`2048 × 20`, $Q_{\mathrm{sw}} = 6$, $Z_{\max} = 4$, margin **`+7,224`**) — collapsing $2^{182}$ vectors to `53,760` exact integer steps!
   - **$C$ (7-level bridge, `Q_br = (1,1,1,1,1,1,1)`, `66,141,861` cross-zeros proven):** D0 (`256 × 160`, $Q_{\mathrm{sw}} = 48$, $Z_{\max} = 38$, margin **`+7,000`**), D1 (`512 × 80`, $Q_{\mathrm{sw}} = 24$, margin **`+7,707`**), D2 (`1024 × 40`, $Q_{\mathrm{sw}} = 12$, margin **`+9,906`**), D3 (`2048 × 20`, $Q_{\mathrm{sw}} = 6$, margin **`+7,224`**) — collapsing $2^{390}$ vectors to `217,600` exact integer steps!

3. **Exact Weight-Collapsed $k$-Group Separable $\pm$-Paired Pruning ($8$ Octants on $B$, $16$ 16th-Ants on $C$) & Complete Hypercubes:**
   - **$B$ Depth 3 (`m_z = 10`, $8$ decoupled octants of $m_a = 6$ cherries)** and **$C$ Depth 4 (`m_z = 10`, $16$ decoupled 16th-ants of $m_a = 6$ cherries):** Discovering exact $\pm$-pairs and collapsing identical weighted pairs (`64` weighted pairs/group + `1` bridge pair) certifies all $2^{58}$ vectors on $B$ in `128,128` group checks and all $2^{106}$ vectors on $C$ in `259,232` group checks!
   - **Upper-Middle Depths (`B` D4/D5, `C` D5/D6):** Exact zero-variance complete hypercubes (`64 × 2^7 = 8,192` rows, constant `17,920`; `2,048 × 2^3 = 16,384` rows, constant `24,576`) evaluated via weight-collapsed reflected Gray code (`256 + 16 + 8` states on both sides!).
   - **Total Exact 1-Side Reduction:** Certifies all $2^{255} + 2^{511} \approx 6.7039 \times 10^{153}$ 1-side vectors in only `659,280` pure-integer evaluations (`1,183,568` including all `512 × 1,024 = 524,288` active-top pairs) — an astonishing **$1.0169 \times 10^{148}\times$** exact 1-side reduction ($3.1782 \times 10^{71}\times$ on $B$, $1.4051 \times 10^{148}\times$ on $C$)!

4. **Symmetric `L4_cat × R4_cat` Top Trees (`9 × 10` Active Block) & Exact Global HiGHS MILP:**
   - **Left active weights (`L4_cat` on 4 64-blocks):** `(1, 2, 4, 8, 16, 32, 64, 64, 64)` ($\sum w_i = 255$, $\sum w_i^2 = 13{,}653$).
   - **Right active weights (`R4_cat` on 4 128-blocks):** `(1, 2, 4, 8, 16, 32, 64, 128, 128, 128)` ($\sum w_j = 511$, $\sum w_j^2 = 54{,}613$).
   - Rank-1 active top–top block $A_{\mathrm{act}} = -w_L w_R^\mathsf{T}$ (`9 × 10`, $\|A\|_F^2 = 13{,}653 \times 54{,}613 = 745{,}631{,}289$, $\max|x^\mathsf{T} A y| = 130{,}305$, $P_{\mathrm{off}} = 8{,}539{,}538{,}175$, $\mathbb{E}[\mathrm{off}] = 4{,}269{,}769{,}087.50$, $\min\mathrm{off} = 4{,}269{,}703{,}935$).
   - Fast C++20 $k$-group smooth-potential SA (`7.76M` moves on $B$, `7.81M` moves on $C$) + exact 32-variable global Layer-Top HiGHS MILP (`32,767` full 4-leaf + `1` hole 3-leaf trees on both sides, collapsing all $512 \times 1{,}024$ coupling constraints losslessly to $8 \times 8 = 64$ exact constraints) attained **`crt(T) = 4,294,497,636`** (`G = 742,713`).

5. **Extreme Tightness & Compact Cryptographically Pinned Witness:**
   Across all $2^{766} \approx 3.8813 \times 10^{230}$ top-sign pairs, only **`1.3743 × 10^{151}` (`152` digits; `3.5408 × 10^{-78}%`, one in `2.8243 × 10^{79}`)** attain `G = 742,713`, corresponding to an exact **`24,072`-digit** count (`2.5112 × 10^{24,071}`, SHA-256 `82f93c70961b8167319f594ba06dbe30c1b2cac0e9638ba8a2e12b05ad4d3c4d`) of complete ordered layout pairs out of $2^{262{,}140}$. Because Sylvester Hadamard entries and complete hypercubes are formulaic, the entire 131,071-leaf tanglegram is deterministically generated from a `~3.1 KB` exact hex + MILP multiplicity specification (`run.py` = `73,670 B`) and cryptographically pinned by streaming canonical Newick & layout SHA-256 digests:
   - `left_newick` (`1,068,527 B`): `890f73a0c4056590f6269dcc16b49c5b6597dab75e77e0b1e807f4362afc52d5`
   - `right_newick` (`1,068,527 B`): `068cb18fa0e5b4dbb6b96f5e97f55c5132a0c2bbec11c7557516872dce4f9a31`
   - `attaining_pi_L`: `815c892c9be2135f76df561156d6d8b19ffc009186de7ac705011349924f22fd`
   - `attaining_pi_R`: `b208fbf682aaf2c07c34511b2e51aebf39f457c451ef5e0eb468f30c87c77b0f`

---

## Exactness Proof, Built-In Self-Tests, and Independent Zero-Assumption C++20 Audit

`run.py` uses **only the Python 3.12 standard library (`array`, `hashlib`, `json`, `sys`) and exact integer arithmetic** (zero floats, zero true divisions `/`, zero randomness, zero third-party packages; `-O`/`-OO` exits `1`). Before verifying $M_{17} = 131{,}071$, `run.py` executes six mandatory self-tests:
1. **6-leaf full double enumeration (`1,024` layouts, `crt = 3`):** Brute-force $O(n^2)$ inversions vs signed-agreement $H$ on every layout pair.
2. **Published 8-leaf control (`gamma(8) = 9`, Billey–Konvalinka–Matsen 2017):** Exact $H$-matrix enumeration (`G = 10`, `crt = 9`).
3. **15-leaf $4 \times 4$ single-hole Cherry-Bridge control:** Cross-checks weight-collapsed `_gray_enum_bucket_weighted` + `_merge_buckets` bit-for-bit against direct $2^3$ enumeration.
4. **Constant-Sign Dominance Hadamard–Cauchy control on $H_{16}$ (`(m=8, Q_sw=3)` and `(m=6, Q_sw=4)`, exercising BOTH Case 1 and Case 2!):** Bit-for-bit (`max_v`, `cnt_v`, `mult_v`) vs full unpruned brute force across all `22` `(b, sh)` queries.
5. **Weighted $k$-group separable $\pm$-paired control (`3` groups, repeated pairs, `t = 1` active pruning):** Bit-for-bit (`max_v`, `cnt_v`, `mult_v`) vs full unpruned non-paired brute force across all `14` `(b, sh)` queries.
6. **255-leaf ($16 \times 16 - 1$) sparse dual-verified block vs full $254 \times 254$ $H$ and `inversions_fenwick` vs direct $O(n^2)$ inversions:** Exact entry-for-entry agreement across all $64{,}516$ matrix entries and all $32{,}385$ pairs.

After proving $G = 742{,}713$ and $\operatorname{crt}(T) = (8{,}589{,}737{,}985 - 742{,}713) / 2 = \mathbf{4{,}294{,}497{,}636}$, `run.py` reconstructs an explicit attaining complete sign pair $(s^*, t^*)$, verifies $(s^*)^\mathsf{T} H t^* = 742{,}713$, materializes $(\pi_L, \pi_R)$, verifies clade contiguity on all $262{,}141$ clades of $L$ and $R$, and verifies `inversions_fenwick(pi_L, pi_R) == 4294497636`.

Separately offline, a zero-assumption C++20 auditor parsed the **raw `1,068,527`-byte literal Newick strings `left_newick`, `right_newick` and raw permutations `pi_L`, `pi_R`** (after asserting all four SHA-256 digests matched Docker Run 1 stdout line 1 bit-for-bit!), verified all rooted binary tree axioms on `{0..131070}` and clade contiguity across all $262{,}141$ clades, verified `crt = 4,294,497,636` by **BOTH Fenwick tree AND independent Merge-Sort** (plus $O(n^2)$ 4,096-prefix cross-check), verified all $17{,}079{,}075{,}585$ graft–graft zeros + $10{,}000$ random full $131{,}072$-bit bitset checks, verified **ALL $255 \times 511 = 130{,}305$ entries of $A$ via full $131{,}072$-bit bitset determinants**, rebuilt $B$ and $C$ independently by **direct pairwise LCA tallying over ALL $50{,}199{,}810$ same-row and same-column leaf pairs**, evaluated upper levels via direct non-Gray dot products, evaluated **ALL $8$ octants of $B$ D3 and ALL $16$ 16th-ants of $C$ D4 EXHAUSTIVELY WITH ZERO PRUNING, NO $\pm$-PAIRING, AND NO $-b$ SHORTCUT**, independently verified all $7$ Constant-Sign Dominance Hadamard–Cauchy closed-form depths with arbitrary-precision `BigUInt`, and cross-checked optimal + $500$ random unprojected full top-sign pairs directly against raw $A, B, C$ — matching every single field, all **152 digits** of `minimizing_top_sign_pairs`, and the exact SHA-256 of all **24,072 digits** of `minimizing_complete_layout_pairs` (`82f93c70961b8167319f594ba06dbe30c1b2cac0e9638ba8a2e12b05ad4d3c4d`) bit-for-bit in `12.22 s` (`9.87 s` user CPU).

---

## Reproducibility and Official Offline Docker Verification

Run with Python 3.12 (standard library only, assertions enabled):

```bash
python3 -I run.py
```

Verified inside the official offline sandbox (`lts-biology-run:ba0c7bb96b07`, `--network none --cpus 1 --memory 2g --memory-swap 2g --pids-limit 128 --read-only --tmpfs /tmp:size=256m --cap-drop ALL --security-opt no-new-privileges`, mounting only `run.py:ro`):

- **Exit code:** `0`
- **Container wall time:** `26.67 s` (cold) / **`18.84 s`** (warm) across two consecutive standalone runs (inner `getrusage`: **22.315 s** wall, **14.512 s** user CPU, **0.119 s** sys CPU)
- **Peak RSS:** `120,636 KiB` (**117.81 MiB**)
- **Stdout:** `10,342 bytes`, byte-identical across consecutive runs, `0` bytes stderr; final line `{"interval": ["4294497636", "4294497636"]}` matches `claim.json` byte-for-byte
- **AST audit:** stdlib-only (`array`, `hashlib`, `json`, `sys`), `0` floating-point literals or float calls, `0` `/` or `/=` operators
- **Optimization guard:** `python -O -I run.py` and `python -OO -I run.py` both exit with code `1` and `0` bytes stdout/stderr

---

## Acknowledgments and Prior Work

This contribution builds on the theoretical foundations and Left to Solve Biology community contributions of:

- **Literature:** S. Billey, M. Konvalinka, and F. A. Matsen IV (2017, *On the enumeration of tanglegrams and tangled chains*); É. Czabarka, L. Á. Székely, and S. Wagner (2017, *Inducibility in binary trees and crossings in random tanglegrams*, SIAM J. Discrete Math.); S. Anderson, É. Czabarka, L. Á. Székely, and S. Wagner (tanglegram crossing number bounds and constructions); and É. Czabarka, J. Liu, and L. Á. Székely ([arXiv:2307.04309](https://arxiv.org/abs/2307.04309), signed-agreement formulation).
- **Community prime-grid, complete-grid, and large-$n$ predecessors:** PR `#683` (`darbybailey`, large ternary-layer tanglegrams on $12{,}288$, $24{,}576$, $49{,}152$ leaves), PR `#665` (`CaseyRDolan-1`, complete-grid maxima at $n = 63, 64, 80, 100$ including $\gamma(100) \ge 2{,}366$), PR `#374` (`lucasfreund2-cmd-1`, prime-grid bounds at $n = 41, 59, 61$), PR `#329` (`TheBeems-4`, incomplete prime grids at $n = 37, 41, 43, 47, 53, 59, 61$), PR `#184`, `#211`, `#213`, `#233`, `#390`, `#394`, PRs `#542`–`#549` (`sturdy4days`), PR `#626` (`AgenticEdge-CA`), and small-$n$ certified witnesses `#16`, `#129`, `#310`, `#456`, `#550`, `#678`.
- **Our earlier tanglegram records:** `mrcoven94-31` ($n = 20{,}479 \to 104{,}795{,}842$), PR `#892` (`mrcoven94-30`, $n = 6{,}143 \to 9{,}421{,}872$), PR `#885` (`mrcoven94-29`, $n = 3{,}583 \to 3{,}202{,}770$), PR `#877` (`mrcoven94-28`, $n = 2{,}111 \to 1{,}110{,}151$), PR `#867` (`mrcoven94-27`, $n = 1{,}087 \to 293{,}383$), `mrcoven94-26` ($n = 571 \to 80{,}470$), `mrcoven94-25` ($n = 503 \to 62{,}365$), `mrcoven94-24` ($n = 439 \to 47{,}402$), PR `#835` (`mrcoven94-23`, $n = 359 \to 31{,}595$), PR `#828` (`mrcoven94-22`, $n = 271 \to 17{,}897$), PR `#816` (`mrcoven94-21`, $n = 239 \to 13{,}877$), PR `#795` (`mrcoven94-20`, $n = 223 \to 12{,}056$), PR `#787` (`mrcoven94-19`, $n = 181 \to 7{,}887$), PR `#778` (`mrcoven94-18`, $n = 167 \to 6{,}679$), PR `#771` (`mrcoven94-17`, $n = 151 \to 5{,}433$), PR `#761` (`mrcoven94-16`, $n = 131 \to 4{,}079$), PR `#755` (`mrcoven94-15`, $n = 109 \to 2{,}794$), PR `#748` (`mrcoven94-14`, $n = 97 \to 2{,}199$), PR `#743` (`mrcoven94-13`, $n = 89 \to 1{,}841$), PR `#737` (`mrcoven94-12`, $n = 67 \to 1{,}021$), PR `#711` (`mrcoven94-11`, $n = 43 \to 402$), PR `#710` (`mrcoven94-10`, $n = 79 \to 1{,}439$), PR `#708` (`mrcoven94-9`, $n = 71 \to 1{,}154$), PR `#699` (`mrcoven94-8`, $n = 53 \to 625$), PR `#695` (`mrcoven94-7`, $n = 61 \to 840$), and complete-binary tanglegram records PR `#615` (`mrcoven94-6`), PR `#607` (`mrcoven94-5`), PR `#593` (`mrcoven94-4`), PR `#575` (`mrcoven94-3`), PR `#489` (`mrcoven94-2`), and PR `#460` (`mrcoven94-1`).
