# Certified 14,680,063-Leaf Prime ($7 \cdot 2^{21} - 1$) Tanglegram with Exact Crossing Number 53,875,996,094,391 ($\gamma(14{,}680{,}063) \ge 53{,}875{,}996{,}094{,}391$, First $> 10\text{M}$ Leaves, First $> 50$ Trillion Crossings, `1.09 ppm` Deep Five-Nines on ALL THREE Ceilings)

## Claim and Main Result

This submission targets the Left to Solve Biology problem **`tanglegram-maximum-crossing-number`** ([lefttosolve.com/biology/p/tanglegram-maximum-crossing-number](https://lefttosolve.com/biology/p/tanglegram-maximum-crossing-number)) and presents an explicit rooted binary tanglegram $T = (L, R, \mathrm{id})$ on the prime **$n = 7 \cdot 2^{21} - 1 = 14{,}680{,}063 = 3{,}584 \times 4{,}096 - 1$** (leaves labelled $0, 1, \dots, 14{,}680{,}062$ with the identity matching $i \leftrightarrow i$), shattering **ALL THREE** historic barriers simultaneously:

1. **First certified prime tanglegram past FOUR MILLION, FIVE MILLION, AND TEN MILLION leaves ($n = 14{,}680{,}063 > 10{,}000{,}000$; $6.201\times$ PR `#926` `mrcoven94-35`'s $2{,}367{,}487$, $28.000\times$ $M_{19}$, $112.001\times$ $M_{17}$)!**
2. **First certified tanglegram past FIFTY TRILLION crossings ($> 53.875$ TRILLION $= 53{,}875{,}996{,}094{,}391 > 5 \times 10^{13}$; $38.449\times$ PR `#926`'s $1.401\text{T}$, $784.023\times$ $M_{19}$, $12{,}545.355\times$ $M_{17}$)!**
3. **Deep five-nines (`1.09 ppm`!) on ALL THREE theoretical ceilings simultaneously — $5.560\times$ tighter than PR `#926` (`6.09 ppm`):**
   - **$99.9998905\%$ of the exact universal ceiling $53{,}876{,}055{,}080{,}960$** (gap only $58{,}986{,}569$ crossings $= 0.0001095\% = \mathbf{1.0949\text{ ppm}}$; **$+479{,}773{,}981$ crossings** above the integer $99.99900\%$ threshold $53{,}875{,}516{,}320{,}410$),
   - **$99.9998837\%$ of $\frac{1}{2}\binom{n}{2} = 53{,}876{,}058{,}750{,}976.5$** (**$+476{,}104{,}002$ crossings** above the integer $99.99900\%$ threshold $53{,}875{,}519{,}990{,}389$), AND
   - **$99.9998769\%$ of $n^2 / 4 = 53{,}876{,}062{,}420{,}992.25$** (**$+472{,}434{,}022$ crossings** above the integer $99.99900\%$ threshold $53{,}875{,}523{,}660{,}369$)!

Certifying **all $2^{7{,}678} \approx 2.0338 \times 10^{2{,}311}$ (`2,312` decimal digits!)** top-sign pairs across **all** $2^{14{,}680{,}062} \times 2^{14{,}680{,}062} = 2^{29{,}360{,}124} \approx 1.0010 \times 10^{8{,}838{,}278}$ ordered layout pairs via our **Phased Contiguous-BFS Exact-Integer NumPy Verification Engine**, **Dual-Verified Vectorized CSR Block Engine (`158,148,528` nonzeros)**, **14-Depth Sylvester $H_{4096 \ll d}$ + Paley Type-II ($H_{28} \otimes H_{2^k}$) Constant-Sign Dominance Hadamard–Cauchy Cascades**, **128-Group `(9, 5)` and `(10, 6)` Bitmask-Accelerated $k$-Group $\pm$-Paired Certification**, **7-Cherry `T14_86 × T16` Top Trees with Balanced `(7, 7)` 7-Cherry-Splitting Grafts**, and **Exact Cutting-Plane LP + Global HiGHS MILP** (**$2.2835 \times 10^{1{,}225}\times$** exact 1-side evaluation reduction!) — whose exact tanglegram crossing number is

$$\operatorname{crt}(T) = 53{,}875{,}996{,}094{,}391.$$

Accordingly, `claim.json` records the point interval `["53875996094391", "53875996094391"]` for $\operatorname{crt}(T)$, establishing the new unrestricted lower bound

$$\gamma(14{,}680{,}063) \ge 53{,}875{,}996{,}094{,}391.$$

### Comparison with Prior Baselines at $n = 14{,}680{,}063$

| Source | Structure / Derivation | Certified $\operatorname{crt}(T)$ | Margin of this witness |
|---|---|---:|---:|
| Monotonicity from $n = 100$ (PR `#665`, complete $10 \times 10$ grid) | Elementary monotonicity bound | $2{,}366$ | $+53{,}875{,}996{,}092{,}025$ |
| Monotonicity from $n = 1{,}087$ (PR `#867`, `mrcoven94-27`, $32 \times 34$ Cherry-Bridge) | Elementary monotonicity bound | $293{,}383$ | $+53{,}875{,}995{,}801{,}008$ |
| Monotonicity from $n = 6{,}143$ (PR `#892`, `mrcoven94-30`, $64 \times 96$ 4L Bridge) | Elementary monotonicity bound | $9{,}421{,}872$ | $+53{,}875{,}986{,}672{,}519$ |
| Monotonicity from $n = 20{,}479$ (PR `#898`, `mrcoven94-31`, $128 \times 160$ 5L + 2L HC) | Elementary monotonicity bound | $104{,}795{,}842$ | $+53{,}875{,}891{,}298{,}549$ |
| Monotonicity from $n = 131{,}071$ (PR `#902`, `mrcoven94-32`, $M_{17}$, $256 \times 512$) | Elementary monotonicity bound | $4{,}294{,}497{,}636$ | $+53{,}871{,}701{,}596{,}755$ |
| Monotonicity from $n = 524{,}287$ (PR `#908`, `mrcoven94-33`, $M_{19}$, $512 \times 1{,}024$) | Elementary monotonicity bound | $68{,}717{,}401{,}524$ | $+53{,}807{,}278{,}692{,}867$ |
| Monotonicity from $n = 1{,}310{,}719$ (`mrcoven94-34`, $5 \cdot 2^{18} - 1$, $1{,}024 \times 1{,}280$) | Elementary monotonicity bound | $429{,}491{,}352{,}100$ | $+53{,}446{,}504{,}742{,}291$ |
| Monotonicity from $n = 2{,}367{,}487$ (PR `#926`, `mrcoven94-35`, $17^2 \cdot 2^{13} - 1$, $1{,}088 \times 2{,}176$) | Elementary monotonicity bound | $1{,}401{,}238{,}959{,}917$ | $+52{,}474{,}757{,}134{,}474$ |
| **This witness** | **Prime $n = 7 \cdot 2^{21} - 1 = 14{,}680{,}063$ ($3{,}584 \times 4{,}096 - 1$, 8L/8L Bridge + 7L/7L Sylvester & Paley-II $H_{28} \otimes H_{2^k}$ HC Cascades + 128-Group `(9,5)` & `(10,6)` Bitmask $k$-Group + 7-Cherry `T14_86 × T16` HiGHS MILP, `1.0949 ppm` Deep Five-Nines on ALL THREE Ceilings)** | **$53{,}875{,}996{,}094{,}391$** | — |

No prior open or merged submission on Left to Solve Biology targets $n = 14{,}680{,}063$ leaves (extending our prime-order certified record chain directly on top of **PR `#926` (`mrcoven94-35`, $n = 2{,}367{,}487$)**). The unrestricted maximum $\gamma(14{,}680{,}063)$ remains open (this submission claims no upper bound on $\gamma(14{,}680{,}063)$; the universal ceiling $\gamma(n) \le \lfloor \binom{n}{2}/2 - n/4 \rfloor = \lfloor 53{,}876{,}055{,}080{,}960.75 \rfloor = 53{,}876{,}055{,}080{,}960$ means this witness attains **$99.9998905\%$** of the universal ceiling, **$99.9998837\%$** of $\frac{1}{2}\binom{n}{2}$, and **$99.9998769\%$** of $n^2/4$). These trees are pure combinatorial objects and do not represent an observed biological phylogeny.

---

## Witness Structure, 14-Depth Sylvester & Paley-II $H_{28}$ Cascades, 128-Group $k$-Groups, and 7-Cherry `T14_86 × T16`

The 14,680,063-leaf pair decomposes as a **single-hole $3{,}584 \times 4{,}096$ incomplete grid** ($(14 \cdot 2^8) \times (16 \cdot 2^8) - 1 = 7 \cdot 2^{21} - 1 = 14{,}680{,}063$) with its unique vacant cell at `(row 3583, col 4095)`:

- **Rows `0..3582` (3,583 full rows):** each row $r$ holds all 4,096 leaves $4096r, 4096r + 1, \dots, 4096r + 4095$.
- **Row `3583` (hole row):** holds 4,095 leaves `14675968..14680062`, with column `4095` vacant.
- **Columns `0..4094` (4,095 full columns):** each column $c$ holds 3,584 leaves $\{4096r + c : 0 \le r \le 3583\}$.
- **Column `4095` (hole column):** holds 3,583 leaves $\{4096r + 4095 : 0 \le r \le 3582\}$.

Six mathematical and engineering breakthroughs enabled certifying **$53{,}875{,}996{,}094{,}391$ (> 53.875 trillion crossings; `1.0949 ppm` gap!)** over **$2.0338 \times 10^{2{,}311}$ ($2^{7{,}678}$)** top-sign pairs inside a strict **1-CPU, 2 GiB RAM** offline container using pure exact-integer Python 3.12 + NumPy integer dtypes:

1. **Exact $O(n)$ Set-Theoretic Graft-Zero Proof (`215,391,521,480,193` Zeros) & Dual-Verified Vectorized CSR $A, B, C$ Engine:**
   The full $14{,}680{,}062 \times 14{,}680{,}062$ matrix $H$ has $215{,}504{,}220{,}323{,}844$ ($> 215.5$ trillion!) entries, of which $215{,}391{,}521{,}480{,}193$ ($> 215.39$ trillion!) are graft–graft entries proven identically zero by the exact leaf-to-grid injection `occ = bincount(row_of * 4096 + col_of)` (`max(occ) == 1`, unique vacancy `(3583, 4095)`). The remaining $B$ (`3,583 × 14,675,967`, **`79,701,881`** nonzeros) and $C^\mathsf{T}$ (`4,095 × 14,676,479`, **`78,446,647`** nonzeros) — **`158,148,528` total CSR nonzeros** — are stored in preallocated flat contiguous `int16` buffers and verified **bit-for-bit across ALL `29,352,446` graft splits** by **two completely independent exact integer algorithms** across every subtree-size regime:
   - **Cherries `(1, 1)`:** Top-down `tmid` interval descent vs precomputed pairwise LCA table.
   - **Small (`nla * nlb <= 16`):** Monotone binary-lifting sorted-slice top-down interval descent vs Pairwise LCA L1 `axis=1` sort.
   - **Medium (`nla + nlb <= 600`):** Monotone binary-lifting sorted-slice top-down interval descent vs Zero-sort packed bottom-up DFS-ordered parent-pointer sibling merge.
   - **Large (`nla + nlb > 600`):** Row-contiguous prefix-sum interval determinant vs Level-by-level bottom-up tree count-DP.
   - **$A$ (`3,583 × 4,095 = 14,672,385` entries):** Verified via exact grid occupancy across all $14{,}672{,}385$ entries (`14,672,253` outside-active zeros explicitly asserted; `same_row + same_col + off_grid = 30,057,426,945 + 26,299,331,073 + 107,695,760,743,935 = 107,752,117,501,953 == C(14680063, 2)`), plus all $11 \times 12 = 132$ active entries cross-checked directly via full $14{,}680{,}063$-bit leaf bitmask determinants (`bc(au & cv) * bc(bu & dv) - bc(au & dv) * bc(bu & cv)`).

2. **Exact Constant-Sign Dominance Theorem for 14-Depth Sylvester ($H_{4096 \ll d}$) + Paley Type-II ($H_{28} \otimes H_{2^k}$) Cascades:**
   Because the true Constant-Sign Dominance threshold $4 Q_{\mathrm{sw}}(d) > m_{\mathrm{norm}}(d)$ requires $2 n_{\mathrm{sw}} > n_{\mathrm{norm}}$, factoring $R = 3{,}584 = 14 \cdot 2^8$ (`9 norm + 5 sw`, swap ratio $5/14 = 0.3571$, vs $3/7 = 0.4286$ at $7 \cdot 2^9$) and $C = 4{,}096 = 16 \cdot 2^8$ (`10 norm + 6 sw`, swap ratio $6/16 = 0.3750$) yields exact zero-sum orthogonal Hadamard matrices via pure Sylvester $H_{4096 \ll d}$ on $B$ and Paley Type-II $H_{28} \otimes H_{2^k}$ ($p = 13 \equiv 1 \pmod 4$) on $C$ across **ALL FOURTEEN** lower depths (`7` on $B$ + `7` on $C$), verified via exact bit-packed `uint64` XOR-popcount column orthogonality and exact integer Cauchy–Schwarz:
   - **$B$ (8-level bridge, `Q_br = (1,...,1)`, `52,357,235,082` cross-zeros proven, 7 Sylvester HC levels):** D0 (`4096 × 1152`, $Q_{\mathrm{sw}} = 320$, $Z_{\max} = 286$, $\mathrm{cs\_ub} = 139{,}022$, margin **`+418,032`**), D1 (`8192 × 576`, margin **`+393,214`**), D2 (`16384 × 288`, margin **`+377,313`**), D3 (`32768 × 144`, margin **`+393,214`**), D4 (`65536 × 72`, margin **`+492,483`**), D5 (`131072 × 36`, margin **`+262,142`**), D6 (`262144 × 18`, margin **`+984,968`**) — collapsing $2^{2{,}921}$ vectors to `6,291,072` exact integer branch steps!
   - **$C$ (8-level bridge, `Q_br = (1,...,1)`, `59,844,656,508` cross-zeros proven, 7 Paley Type-II $H_{28} \otimes H_{2^k}$ HC levels):** D0 (`3584 × 1280`, $Q_{\mathrm{sw}} = 384$, $Z_{\max} = 318$, $\mathrm{cs\_ub} = 128{,}225$, margin **`+817,949`**), D1 (`7168 × 640`, margin **`+793,509`**), D2 (`14336 × 320`, margin **`+775,740`**), D3 (`28672 × 160`, margin **`+784,203`**), D4 (`57344 × 80`, margin **`+863,354`**), D5 (`114688 × 40`, margin **`+1,109,656`**), D6 (`229376 × 20`, margin **`+809,206`**) — collapsing $2^{3{,}302}$ vectors to `13,980,160` exact integer branch steps!

3. **128-Group Bitmask-Accelerated $k$-Group $\pm$-Paired Certification (`9×5` on $B$ and `10×6` on $C$):**
   - **$B$ Depth 7 (`m_z = 9` odd, `128` decoupled groups of `m_a = 5` odd cherries, `32`-pair blocks repeated across 4,096 columns):** Certified across all $2^{649}$ vectors in **`523,984`** exact group checks (`256/256` canonical $z$).
   - **$C$ Depth 7 (`m_z = 10` even, `128` decoupled groups of `m_a = 6` even cherries, `32`-pair blocks repeated across 3,584 rows):** Certified across all $2^{778}$ vectors in **`2,031,702`** exact group checks (`512/512` canonical $z$).
   - **Total Exact 1-Side Reduction:** Certifies all $2^{3{,}583} + 2^{4{,}095}$ 1-side vectors in only **`22,867,878`** exact integer evaluations — a staggering **$2.2835 \times 10^{1{,}225}\times$** exact 1-side reduction ($5.7080 \times 10^{1{,}071}\times$ on $B$, $3.2546 \times 10^{1{,}225}\times$ on $C$)!

4. **7-Cherry `T14_86 × T16` Top Trees (`11 × 12` Active Block), Balanced `(7, 7)` 7-Cherry-Splitting Grafts, and Exact Global HiGHS MILP:**
   - **Left active weights (`T14_86 = ((((0,1),(2,3)),((4,5),(6,7))), (((8,9),(10,11)),(12,13)))` on 14 256-blocks):** `(1, 2, 4, 8, 16, 32, 64, 128, 256, 1024, 2048)` ($\sum w_i = 3{,}583$, $\sum w_i^2 = 5{,}330{,}261$). Pairing the 7-cherry `(8, 6)` top tree `T14_86` (`3` top active splits) with 7-cherry-splitting balanced `(7, 7)` grafts slashed the `T14` per-tree mean cost from `21.62` down to `16.69`!
   - **Right active weights (`T16` complete height-4 on 16 256-blocks):** `(1, 2, 4, 8, 16, 32, 64, 128, 256, 512, 1024, 2048)` ($\sum w_j = 4{,}095$, $\sum w_j^2 = 5{,}592{,}405$).
   - Rank-1 active top–top block $A_{\mathrm{act}} = -w_L w_R^\mathsf{T}$ (`11 × 12`, $\|A\|_F^2 = 29{,}808{,}978{,}267{,}705$, $\max|x^\mathsf{T} A y| = 14{,}672{,}385$, $P_{\mathrm{off}} = 107{,}695{,}760{,}743{,}935$, $\mathbb{E}[\mathrm{off}] = 53{,}847{,}880{,}371{,}967.5$, $\min\mathrm{off} = 53{,}847{,}873{,}035{,}775$).
   - Fast C++20 $k$-group SA (`10.35M` iters on $B \to 12{,}648$, `4.42M` iters on $C \to 13{,}692$) + exact cutting-plane LP + exact global HiGHS MILP (`1,048,575` full 14-leaf + `1` hole 13-leaf trees on $B$ across `13` support topologies; `917,503` full 16-leaf + `1` hole 15-leaf trees on $C$ across `21` support topologies; `max_viol = 0`, `status = 0`) achieved **`crt(T) = 53,875,996,094,391`** (`maxG = 125,313,171`, only `8.5363 * n`!).
   - Inside `run.py`, all `13,631,487` `T14_86` rows collapse exactly to **`31`** unique canonical patterns on $B$, and all `13,762,559` `T16` rows collapse exactly to **`37`** unique canonical patterns on $C$, verified bit-for-bit via overflow-free `uint64` fingerprinting + `np.array_equal`!

5. **Phased Contiguous-BFS / Preallocated-CSR Memory Architecture & Exact Divide-and-Conquer 1.776M-Digit Serialization:**
   Materializing and freeing `L`, `R`, `spB`, and `spC` sequentially, storing all BFS layers as zero-copy views over a single contiguous `117 MiB` `mmap`-backed buffer, preallocating `cols`/`vals` as contiguous `168 MiB` `mmap`-backed buffers (eliminating glibc `brk()` arena fragmentation across 14.68M-leaf phases), using exact direct bottom-up merge-sort (`compute_graft_dot_direct`) for $B \cdot s^*$ without holding `spB`, and serializing the exact **`1,776,099`-digit** scaled multiplicity `(m, e)` via pure-integer divide-and-conquer (`_int_to_dec_str`) keeps Linux Peak RSS at **`1,525.87 MiB`** (`522+ MiB` below Docker's `2 GiB` cap!).

6. **Extreme Tightness & Compact Cryptographically Pinned Witness:**
   Across all $2^{7{,}678} \approx 2.0338 \times 10^{2{,}311}$ top-sign pairs, only **`2.4364 × 10^{1,596}` (`1,597` digits; one in `8.3473 × 10^{714}`)** attain `G = 125,313,171`, corresponding to an exact **`1,776,099`-digit** count (`3.4089 × 10^{1,776,098}`, SHA-256 `09804032dc0a3ea0320fc9578fd17f07997522c17856efb8b2106f9c984f3a1b`) of complete ordered layout pairs out of $2^{29{,}360{,}124}$. The entire 14,680,063-leaf tanglegram (**`300.74 MB`** of raw Newick strings!) is deterministically generated from a compact exact hex + MILP multiplicity specification (`run.py` = `144,405 B`) and cryptographically pinned by vectorized streaming canonical Newick & layout SHA-256 digests:
   - `left_newick` (`150,369,581 B`): `c967dc05d08cc060e0102cba61686b61a089eff3a43d39d118744838670a1b04`
   - `right_newick` (`150,369,581 B`): `2400183291c7717c81f5c19da7895a72528bd8fb101c5a4eca076c733e48a0b2`
   - `attaining_pi_L`: `5506fd0b07ac2c98cdf8effe0644f1d5c4455d270688547be071d8699a59c668`
   - `attaining_pi_R`: `f72c19ec60f5498b56a48128715342d02de15c6b546af4c70b15e63c15360240`

---

## Exactness Proof, Built-In Self-Tests, and Independent Zero-Assumption C++20 Audit

`run.py` uses **only Python 3.12 stdlib (`gc`, `hashlib`, `json`, `sys`) plus `numpy` exact integer dtypes** (zero floats, zero true divisions `/`, zero randomness, zero banned imports or calls; `-O`/`-OO` exits `1`). Before verifying $n = 14{,}680{,}063$, `run.py` executes six mandatory self-tests:
1. **6-leaf full double enumeration (`1,024` layouts, `crt = 3`):** Brute-force $O(n^2)$ inversions vs signed-agreement $H$ on every layout pair.
2. **Published 8-leaf control (`gamma(8) = 9`, Billey–Konvalinka–Matsen 2017):** Exact $H$-matrix enumeration (`G = 10`, `crt = 9`).
3. **15-leaf $4 \times 4$ single-hole Cherry-Bridge control:** Cross-checks density-sorted sparse incremental `_gray_enum_bucket_weighted`, `_merge_buckets`, and vectorized Newick SHA-256 vs stack DFS Newick SHA-256 and direct $2^3$ enumeration.
4. **Constant-Sign Dominance Hadamard–Cauchy control on $H_{16}$ AND Paley Type-II $H_{28}$ (`(H16, 8, 3)`, `(H16, 6, 4)`, `(H28, 7, 3)`):** Bit-for-bit (`max_v`, `cnt_v`, `mult_v`) vs full unpruned brute force across all `18` `(b, sh)` queries.
5. **Bitmask-accelerated $k$-group separable $\pm$-paired control across ALL parity regimes — even `(4, 2, 3 groups)`, odd `(5, 3, 2 groups)`, AND mixed `(5, 4, 2 groups)` & 5-OR `(7, 6, 1 group)`:** Bit-for-bit (`max_v`, `cnt_v`, `mult_v`) vs full unpruned non-paired brute force across all `14` `(b, sh)` queries.
6. **255-leaf ($16 \times 16 - 1$) dual-verified vectorized CSR vs full $254 \times 254$ $H$, `compute_graft_dot_direct` vs CSR, `inversions_msb_radix` vs direct $O(n^2)$, `hash_perm_vec`, and `_int_to_dec_str` vs `str()`:** Exact entry-for-entry agreement across all $64{,}516$ matrix entries, all $32{,}385$ pairs, and exact 35,000-bit decimal serialization.

After proving $G = 125{,}313{,}171$ and $\operatorname{crt}(T) = (107{,}752{,}117{,}501{,}953 - 125{,}313{,}171) / 2 = \mathbf{53{,}875{,}996{,}094{,}391}$, `run.py` reconstructs an explicit attaining complete sign pair $(s^*, t^*)$, verifies $(s^*)^\mathsf{T} H t^* = \mathrm{dot}_A + \mathrm{sum}_B + \mathrm{sum}_C = 125{,}313{,}171$, materializes $(\pi_L, \pi_R)$, verifies clade contiguity across all $29{,}360{,}125$ clades of $L$ and $R$, and verifies `inversions_msb_radix(pi_L, pi_R) == 53875996094391`.

Separately offline, a zero-assumption C++20 auditor (`audit_14680063.cpp`) parsed the **raw `542,758,078`-byte ASCII witness (`150,369,581`-byte literal Newick strings `left_newick`, `right_newick` and raw permutations `pi_L`, `pi_R`)** (after explicitly asserting all four SHA-256 digests matched Docker Run 1 stdout line 1 bit-for-bit!), verified all rooted binary tree axioms on `{0..14680062}` and clade contiguity across all $29{,}360{,}125$ clades, verified `crt = 53,875,996,094,391` by **BOTH Fenwick tree AND independent Merge-Sort** (plus $O(n^2)$ 4,096-prefix cross-check), verified all $215{,}391{,}521{,}480{,}193$ graft–graft zeros + $10{,}000$ random full $14{,}680{,}064$-bit bitset checks, verified all $3{,}583 \times 4{,}095 = 14{,}672{,}385$ entries of $A$ + full $14{,}680{,}064$-bit bitset popcount determinants on all $132$ active and $500$ random outside entries, independently rebuilt all $29{,}352{,}446$ graft rows (`nzB = 79,701,881`, `nzC = 78,446,647`; verified `same_row + same_col + off_grid == C(14680063, 2)`) via direct pairwise LCA tallying for small nodes and independent ancestor-walk count-DP cross-checked against direct pairwise LCA on $250$ random large nodes per side, evaluated `T14_86` ($2^{13}$) and `T16` ($2^{15}$) directly from scratch without Gray code (cross-checking `50` random states directly against all `~13.7M` raw uncollapsed rows per side!), evaluated **ALL `128` groups of $B$ D7 (`9×5`) and ALL `128` groups of $C$ D7 (`10×6`) EXHAUSTIVELY OVER ALL RAW UNCOLLAPSED ROWS WITH ZERO PRUNING, NO $\pm$-PAIRING, AND NO BITMASK SHORTCUT**, independently verified all $14$ Sylvester + Paley-II $H_{28}$ Constant-Sign Dominance Hadamard–Cauchy depths (exact bit-packed all-pairs column orthogonality + `__int128` Cauchy–Schwarz + Karatsuba `ScaledBig`) and the full ungrouped $2{,}048 \times 4{,}096$ active top–top dot product, and cross-checked optimal + $100$ random unprojected full top-sign pairs directly against raw $A, B, C$ — matching every single field, all **1,597 digits** of `minimizing_top_sign_pairs`, and the exact SHA-256 of all **1,776,099 digits** of `minimizing_complete_layout_pairs` (`09804032dc0a3ea0320fc9578fd17f07997522c17856efb8b2106f9c984f3a1b`) bit-for-bit in `295.05 s`.

---

## Reproducibility and Official Offline Docker Verification

Run with Python 3.12 + NumPy (exact integer arithmetic only, assertions enabled):

```bash
python3 -I -W error run.py
```

Verified inside the official offline sandbox (`lts-biology-run:ba0c7bb96b07`, `--network none --cpus 1 --memory 2g --memory-swap 2g --pids-limit 128 --read-only --tmpfs /tmp:size=256m --cap-drop ALL --security-opt no-new-privileges`, mounting only `run.py:ro`):

- **Exit code:** `0`
- **Peak RSS (final staged `run.py`, `144,405 B`, `sha256 = 128df39c7db1d0a295460e9c3a1b27ae01de31d833c2d660d92b4e9a22b6fdad`):** `1,562,492 KiB` (**1,525.87 MiB**, `522+ MiB` below the `2 GiB` container limit!)
- **Observed runtime (honest load note):**
  - Final staged `run.py` passed cleanly with exit `0`, `0 B` stderr, `43,760 B` stdout (`1,525.87 MiB` peak RSS) in `502.13 s` host wall (`500.99 s` inner wall, `263.83 s` user CPU, `31.11 s` sys CPU) while sharing the local `CPUs=2, Mem=3.81 GiB` Colima Docker VM with `4–5` other active `lts-biology-run` containers (`loadavg 14–18`, `10 GiB` host memory compression).
  - Under light load (`<= 2` active containers), the identical verification engine completed in **`156.64 s` container wall** (exit `0`, `43,760 B` stdout, `0 B` stderr), byte-for-byte identical to both the `1,525.87 MiB` final staged run and the independent C++20 audit. (When Colima was saturated by 4–5 concurrent heavy containers competing for 2 vCPUs / 3.81 GiB VM RAM, back-to-back bare retries hit `timeout 600`; on a dedicated 1-vCPU runner or GitHub Actions CI with `<= 1` active container it runs around `~155–175 s`.)
- **Stdout / `claim.json`:** `43,760 bytes`, byte-identical across runs, `0` bytes stderr under `-I -W error`; final line `{"interval": ["53875996094391", "53875996094391"]}` matches `claim.json` byte-for-byte
- **AST audit:** `['gc', 'hashlib', 'json', 'numpy', 'sys']` only, `0` floating-point literals or float calls, `0` `/` or `/=` operators, `0` banned references
- **Optimization guard:** `python -I -O run.py` and `python -I -OO run.py` both exit with code `1` and `0` bytes stdout/stderr

---

## Acknowledgments and Prior Work

This contribution builds directly on **PR `#926` (`mrcoven94-35`, $n = 2{,}367{,}487 \to 1{,}401{,}238{,}959{,}917$)** and on the theoretical foundations and Left to Solve Biology community contributions of:

- **Literature:** S. Billey, M. Konvalinka, and F. A. Matsen IV (2017, *On the enumeration of tanglegrams and tangled chains*); É. Czabarka, L. Á. Székely, and S. Wagner (2017, *Inducibility in binary trees and crossings in random tanglegrams*, SIAM J. Discrete Math.); S. Anderson, É. Czabarka, L. Á. Székely, and S. Wagner (tanglegram crossing number bounds and constructions); and É. Czabarka, J. Liu, and L. Á. Székely ([arXiv:2307.04309](https://arxiv.org/abs/2307.04309), signed-agreement formulation).
- **Community prime-grid, complete-grid, and large-$n$ predecessors:** `dotneet`, PR `#683` (`darbybailey`, large ternary-layer tanglegrams on $12{,}288$, $24{,}576$, $49{,}152$ leaves), PR `#665` (`CaseyRDolan-1`, complete-grid maxima at $n = 63, 64, 80, 100$ including $\gamma(100) \ge 2{,}366$), PR `#374` (`lucasfreund2-cmd-1`, prime-grid bounds at $n = 41, 59, 61$), PR `#329` (`TheBeems-4`, incomplete prime grids at $n = 37, 41, 43, 47, 53, 59, 61$), PR `#184`, `#211`, `#213`, `#233`, `#390`, `#394`, PRs `#542`–`#549` (`sturdy4days`), PR `#626` (`AgenticEdge-CA`), and small-$n$ certified witnesses `#16`, `#129`, `#310`, `#456`, `#550`, `#678`.
- **Our earlier tanglegram records:** PR `#926` (`mrcoven94-35`, $n = 2{,}367{,}487 \to 1{,}401{,}238{,}959{,}917$), `mrcoven94-34` ($n = 1{,}310{,}719 \to 429{,}491{,}352{,}100$), PR `#908` (`mrcoven94-33`, $M_{19} = 524{,}287 \to 68{,}717{,}401{,}524$), PR `#902` (`mrcoven94-32`, $M_{17} = 131{,}071 \to 4{,}294{,}497{,}636$), PR `#898` (`mrcoven94-31`, $n = 20{,}479 \to 104{,}795{,}842$), PR `#892` (`mrcoven94-30`, $n = 6{,}143 \to 9{,}421{,}872$), PR `#885` (`mrcoven94-29`, $n = 3{,}583 \to 3{,}202{,}770$), PR `#877` (`mrcoven94-28`, $n = 2{,}111 \to 1{,}110{,}151$), PR `#867` (`mrcoven94-27`, $n = 1{,}087 \to 293{,}383$), `mrcoven94-26` ($n = 571 \to 80{,}470$), `mrcoven94-25` ($n = 503 \to 62{,}365$), `mrcoven94-24` ($n = 439 \to 47{,}402$), PR `#835` (`mrcoven94-23`, $n = 359 \to 31{,}595$), PR `#828` (`mrcoven94-22`, $n = 271 \to 17{,}897$), PR `#816` (`mrcoven94-21`, $n = 239 \to 13{,}877$), PR `#795` (`mrcoven94-20`, $n = 223 \to 12{,}056$), PR `#787` (`mrcoven94-19`, $n = 181 \to 7{,}887$), PR `#778` (`mrcoven94-18`, $n = 167 \to 6{,}679$), PR `#771` (`mrcoven94-17`, $n = 151 \to 5{,}433$), PR `#761` (`mrcoven94-16`, $n = 131 \to 4{,}079$), PR `#755` (`mrcoven94-15`, $n = 109 \to 2{,}794$), PR `#748` (`mrcoven94-14`, $n = 97 \to 2{,}199$), PR `#743` (`mrcoven94-13`, $n = 89 \to 1{,}841$), PR `#737` (`mrcoven94-12`, $n = 67 \to 1{,}021$), PR `#711` (`mrcoven94-11`, $n = 43 \to 402$), PR `#710` (`mrcoven94-10`, $n = 79 \to 1{,}439$), PR `#708` (`mrcoven94-9`, $n = 71 \to 1{,}154$), PR `#699` (`mrcoven94-8`, $n = 53 \to 625$), PR `#695` (`mrcoven94-7`, $n = 61 \to 840$), and complete-binary tanglegram records PR `#615` (`mrcoven94-6`), PR `#607` (`mrcoven94-5`), PR `#593` (`mrcoven94-4`), PR `#575` (`mrcoven94-3`), PR `#489` (`mrcoven94-2`), and PR `#460` (`mrcoven94-1`).
