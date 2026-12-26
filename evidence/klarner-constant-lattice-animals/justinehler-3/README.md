# Certified Lower Bound for Klarner's Constant via Multi-Point Collision-Bridges and Hierarchical Observable-Class Adaptive Decoding

## Result

Let $A(n)$ be the number of fixed polyominoes (edge-connected sets of $n$ unit squares in $\mathbb{Z}^2$, up to translation), and let $\lambda = \lim_{n \to \infty} A(n)^{1/n}$ be Klarner's constant. Using pure exact integer and rational arithmetic (`int`, `fractions.Fraction`, and exact `int64`/`uint64` NumPy integer kernels, with zero floating-point literals, names, calls, or operations anywhere in `run.py`), this standalone certificate establishes the strict lower bound

$$\lambda \ge L = 4.002532449615 = \frac{800506489923}{200000000000},$$

paired with the published upper bound $U = 4.5238$ (Vuong Bui, arXiv:2511.00461, 2026). The certified enclosure in `claim.json` is

$$\lambda \in \left[4.002532449615,\; 4.5238\right].$$

Compared against the width-27 twisted-cylinder baseline $C = 4.00253176$ (Barequet–Rote–Shalah 2015/2016; Shalah PhD thesis, Sec. 3.2.4), this increases the certified positive gap $L - C$ by **3.876×** over the tightest prior open lower-bound PR (`#1318`, `Pirat91-1`) and **11.48×** over PR `#1311` (`justinehler-1`), while incorporating the exact $m = 0$ external-contact segment correction of PR `#1323` (`n8butcher-debug-1`):

| Contribution | Certified lower bound $L$ | Positive gap $L - C$ | Gain vs `#1318` | Effective $N$ |
| --- | ---: | ---: | ---: | ---: |
| Barequet–Rote–Shalah (2016) | `4.00253176` | `0` | — | — |
| PR `#971` (`mrcoven94-17`) | `4.002531805478` | `4.5478e-8` | `0.256×` | `920,618,224` |
| PR `#1311` (`justinehler-1`) | `4.002531820075` | `6.0075e-8` | `0.338×` | `696,900,757` |
| PR `#1323` (`n8butcher-debug-1`) | `4.0025318249` | `6.4900e-8` | `0.365×` | `~645,000,000` |
| PR `#1318` (`Pirat91-1`) | `4.002531937922` | `1.77922e-7` | `1.000×` | `235,307,720` |
| **This PR (`justinehler-3`)** | **`4.002532449615`** | **`6.89615e-7`** | **`3.876×`** | **`60,521,287`** |

## Provenance and Attribution

- **Barequet, Rote, and Shalah (ESA 2015 / CACM 2016)** and **Mira Shalah's PhD thesis (Sec. 3.2.4, pp. 29–30)** for the external width-27 twisted-cylinder lower bound $\limsup_{n \to \infty} c_n^{1/n} \ge C = 4.00253176$.
- **Vuong Bui (arXiv:2511.00461, 2026)** for the published upper endpoint $U = 4.5238$.
- **PR `#1318` (`Pirat91-1`)** for the Generalized Collision-Bridge dual-filling construction ($(F_1, G_2)$ colliding at $u^*$ with strictly decreasing doubled-projection decoding and exact $D_>$ partitioning).
- **PR `#1323` (`n8butcher-debug-1`)** for the exact $m = 0$ external-contact augmentation correction to the width-14 two-sided sparse row-transfer segment bound, exact ancestry-filtered offset propagation, and the last-occurrence window coding framework.
- **PR `#1311` (`justinehler-1`)** for the two-sided sparse row-transfer segment bound, canonical half-plane $H^+$ conflict normalization, 56-pair / 95-type lens table, and exact last-27-bit window tail filtering.
- **PR `#971` (`mrcoven94-17`), PR `#503` (`Nyovelt-1`), PR `#478` (`mrcoven94-2`), and PR `#400` (`TheBeems-2`)** for the lifted-cylinder short-change framework, independent-set conflict charging, and packed 4-bit frontier strip geometry.

## Mathematical Contributions

### 1. Multi-Point Generalized Collision-Bridge Fillings

In `#1318`, each witness type $v$ uses a **single** collision point $u^*_v \in D(v) \cup \{(0, 0), v\}$ and a flat decoding weight $w_v = h_v / (T_* B_v)$ independent of the geometry of the output animal $A$. We generalize both:

For each of the 95 canonical witness types $v \in H^+$, fix a finite set $U(v) \subseteq D(v) \cup \{(0, 0), v\}$ of **strictly distinct** collision points (explicitly asserted per type in `certify_lower_bound`), and assign to each pair $(v, u^*)$ **strictly one** deterministic mode $m(v, u^*) \in \{\text{`v'}, \text{`0'}, \text{`2A'}, \text{`2B'}\}$ with endpoint allowance sets $(E_1, E_2)$:

- `v`: $u^* = v$, $E_1 = \{v\}$, $E_2 = \emptyset$;
- `0`: $u^* = (0, 0)$, $E_1 = \emptyset$, $E_2 = \{(0, 0)\}$;
- `2A`: $u^* \in D(v)$, $E_1 = \emptyset$, $E_2 = \{(0, 0)\}$ if $0 < f(u^*)$ else $\emptyset$;
- `2B`: $u^* \in D(v)$, $E_1 = \{v\}$ if $f(v) < f(u^*)$ else $\emptyset$, $E_2 = \emptyset$.

In every mode, at least one of $E_1, E_2$ is empty and every $q \in E_1 \cup E_2$ satisfies $f(q) \le f(u^*)$. Given a witness $(s, v)$ of $\tilde{S}$ (with $P_{s + f(v)} \ne P_s + v$ and $s + f(D(v)) \cap S = \emptyset$) and a pair $(F_1, G_2)$ with $F_1 \subseteq D(v) \cup \{(0, 0)\} \cup E_1$ connected containing $\{(0, 0), u^*\}$, $G_2 \subseteq D(v) \cup \{v\} \cup E_2$ connected containing $\{v, u^*\}$, and $F_1 \cap G_2 \cap D_{>} = \emptyset$ ($D_{>} := \{u \in D(v) : f(u) > f(u^*)\}$), form the added cell sets

$$C_1 := \{P_s + u : u \in F_1 \setminus \{(0, 0)\}\}, \qquad C_2 := \{P_{s + f(v)} + (u - v) : u \in G_2 \setminus \{v\}\}.$$

By injectivity of $f(x, y) = x + 27y$ on $D(v) \cup \{(0, 0), v\}$ and $P_{s + f(v)} \ne P_s + v$, the unique maximum doubled projection inside footprint $U = s + f(D(v) \cup \{(0, 0), v\})$ is strictly $t' = s + f(u^*)$. Consequently, distinct collision points $u^*_a \ne u^*_b$ in $U(v)$ produce strictly distinct maximum doubled projections $s + f(u^*_a) \ne s + f(u^*_b)$ inside $U$, hence **pairwise disjoint** output animals for the same witness $(s, v)$.

### 2. Hierarchical Observable-Class Adaptive Decoding Tree-LP

Consider the nested 4-level translation-invariant stencil around a cell $c \in \mathbb{Z}^2$:

- **Level 1 ($W_4$, 4 bits):** $\{(-1, 0), (1, 0), (0, -1), (0, 1)\}$;
- **Level 2 ($W_8$, 8 bits):** $W_4 \cup \{(-1, -1), (-1, 1), (1, -1), (1, 1)\}$;
- **Level 3 ($W_{10h}$, 10 bits):** $W_8 \cup \{(-2, 0), (2, 0)\}$;
- **Level 4 ($W_{12v}$, 12 bits):** $W_{10h} \cup \{(0, -2), (0, 2)\}$.

For any finite plane animal $A_{\text{rem}} + \tau$ with a unique pair of cells $\{c_1, c_2\}$ attaining the maximum doubled projection $t'_{\max} + f(\tau)$, let $m(c_i) \in \{0, \dots, 2^{12} - 1\}$ be the 12-bit occupancy bitmask of $\{c_i + d : d \in W_{12v}\}$ in $A_{\text{rem}} + \tau$. Because $\{c_1, c_2\}$ is unordered, the canonical pair $(\min(m(c_1), m(c_2)), \max(m(c_1), m(c_2)))$ is strictly **translation-invariant** and independent of which cell is $c_1$ vs $c_2$.

We organize these unordered mask pairs into a **gated 4-level prefix tree $\mathcal{T}$** with popcount-sum gates $g_3 = 9$, $g_4 = 7$:

- A Level-2 node $(a_2, b_2)$ refines to Level 3 iff $\operatorname{popcount}(a_2) + \operatorname{popcount}(b_2) \le 9$;
- A Level-3 node $(a_3, b_3)$ refines to Level 4 iff it passed the Level-3 gate and $\operatorname{popcount}(a_3) + \operatorname{popcount}(b_3) \le 7$.

Because each gate depends symmetrically and solely on the parent level's unordered mask pair, every plane animal $A_{\text{rem}} + \tau$ maps deterministically to a unique leaf $\ell(A_{\text{rem}})$ of $\mathcal{T}$.

**Observable Invariance Lemma.** *Let candidate $(v, u^*)$ have stencil level $L_0 \in \{1, 2, 3, 4\}$, meaning $u^* + d \in D(v) \cup \{(0, 0), v\}$ for every offset $d$ in the level-$L_0$ stencil (explicitly asserted inside `eval_hcand_exact`). Then for every independent witness set $I$ containing $(s, v)$ as its highest-projection remaining witness and every valid $(F_1, G_2)$, the observed level-$L_0$ mask pair of $\{c_1, c_2\}$ in $A_{\text{rem}} + \tau$ equals $\{\operatorname{mask}_{L_0}(F_1 - u^*), \operatorname{mask}_{L_0}(G_2 - u^*)\}$ identically, independent of $\tilde{S}$, $\tau$, and all other witnesses.*

*Proof.* Write $c_1 = P_s + u^* + \tau$ and $c_2 = P_{s + f(v)} + u^* - v + \tau$. For any offset $d$ in the level-$L_0$ stencil:
1. If $u^* + d \in D(v)$: the projection $s + f(u^* + d)$ lies outside $S$ and outside all other witness footprints $U_a$. Since $P_s + u^* + d \ne P_{s + f(v)} + u^* + d - v$ (as $P_{s + f(v)} \ne P_s + v$), $c_1 + d \in A_{\text{rem}} + \tau \iff u^* + d \in F_1$ and $c_2 + d \in A_{\text{rem}} + \tau \iff u^* + d \in G_2$.
2. If $u^* + d = (0, 0)$: $c_1 + d = P_s + \tau \in \tilde{S} + \tau \subseteq A_{\text{rem}} + \tau$ always (matching $(0, 0) \in F_1$), while $c_2 + d = P_{s + f(v)} - v + \tau \ne P_s + \tau$ lies in $A_{\text{rem}} + \tau$ iff $(0, 0) \in G_2$.
3. If $u^* + d = v$: symmetrically, $c_2 + d = P_{s + f(v)} + \tau \in A_{\text{rem}} + \tau$ always (matching $v \in G_2$), while $c_1 + d = P_s + v + \tau \ne P_{s + f(v)} + \tau$ lies in $A_{\text{rem}} + \tau$ iff $v \in F_1$. $\square$

**Adaptive Decoding Theorem.** *Assign non-negative decoding weights $w_0(t)$ to the 7 flat Level-0 witness types and $w_c(v, u^*)$ to tree nodes $c \in \mathcal{T}$ for candidates $(v, u^*)$ at their gated node $c = \operatorname{gated\_key}(L_0, m_1, m_2)$, such that for every leaf $\ell \in \mathcal{T}$,*

$$\sum_{t \text{ flat}} w_0(t) + \sum_{c \preceq \ell} \sum_{(v, u^*)} w_c(v, u^*) \le 1.$$

*Then for every output plane animal $A$ (up to $\mathbb{Z}^2$ translation), the total product decoding weight over all preimages $(\tilde{S}, I, \{(F_{1,j}, G_{2,j})\})$ producing $A$ is at most $1$.*

*Proof.* Induction on the number $k$ of filled witnesses. For $k = 0$, $A$ has no doubled projections and determines $\tilde{S}$ uniquely up to translation (weight $\le 1$). For $k \ge 1$, the maximum doubled projection $t'_{\max} + f(\tau)$ and finest leaf $\ell(A) \in \mathcal{T}$ are uniquely determined by $A + \tau$. By the Observable Invariance Lemma, any preimage whose highest witness uses $(v_1, u^*_1)$ at node $c_1$ must satisfy $c_1 \preceq \ell(A)$ (or $v_1$ flat). Once $(v_1, u^*_1)$ is chosen, its single deterministic mode $m(v_1, u^*_1)$ uniquely determines the undoubled anchor cell ($P_{s_1} + \tau$ in modes `v`/`2B`; $P_{s_1 + f(v_1)} + \tau$ in modes `0`/`2A`) and deterministically strips $(C_{1,1} \cup C_{2,1}) + \tau$ to yield a unique strictly smaller animal $A'_{(v_1, u^*_1)} + \tau$. By the inductive hypothesis, each $A'_{(v_1, u^*_1)}$ has total decoding weight $\le 1$, and once $\tilde{S}$ and $\tau$ are recovered at $k = 0$, injectivity of $f$ and $P_{s_1 + f(v_1)} \ne P_{s_1} + v_1$ uniquely partition the stripped cells back into $(F_{1,1}, G_{2,1})$. Summing over all $(v_1, u^*_1, c_1)$ with $c_1 \preceq \ell(A)$ gives total weight $\le 1$. $\square$

**Self-Certifying Exact-Integer Primal Antichain Certificate.** Instead of storing a huge decoding table, `run.py` constructs a valid decoding table directly inside the verification run:
- Reserve exact rational capacity $T_{\text{flat}} / M$ for the 7 flat Level-0 witness types (`(1,0), (0,1), (0,2), (1,1), (1,-1), (1,2), (1,-2)`).
- For the 88 tree types, run `T_AVG = 600` exact-integer tree best-response iterations guided by warm-started primal-driven deficit weights (`INIT_X` + exact integer Padé `[2/2]` weights). Each iteration outputs an explicit **antichain** of tree nodes (at every node, either select one winning candidate at that node or pass down to its children), guaranteeing that every leaf has at most 1 selected ancestor (directly verified by exact ancestor-count propagation on iterations `1` and `600`).
- Averaging all 600 antichains with exact unbounded Python integer accumulation yields exact rational gains $\beta_t = \text{sum\_gain}[t] / (T_{\text{AVG}} \cdot 2^{40})$ with leaf sum $\le 1$ across the tree. Setting $M_{\text{tree}} = \max_{t \text{ tree}} (h_t / \beta_t)$ and $M = T_{\text{flat}} + M_{\text{tree}}$, scaling the tree average by $M_{\text{tree}} / M$ gives total leaf sum $\le T_{\text{flat}} / M + M_{\text{tree}} / M = 1$ on every leaf and relative witness activity $\ge h_t / M$ for all 95 witness types!

### 3. Exact Meet-in-the-Middle `int64` Transfer DP and Matrix Contraction

Because every candidate $(v, u^*)$ requires $u^*$ in both $F_1$ and $G_2$, splitting the packed 4-bit frontier transfer DP at column $x = u^*_x$ ($\min_x(\text{req}) \le u^*_x \le \max_x(\text{req})$) guarantees zero early-end events on columns $\le u^*_x$ and zero reseed events on columns $> u^*_x$. Thus the forward DP on $x \le u^*_x$ and backward DP on $x > u^*_x$ decouple into a single overflow-checked exact `int64` matrix product $L_m^T R_m$ using power-of-2 cell weight $W_1 / 2^{24} = 4191649 / 16777216 \le 1 / L$. Across all $2^{|P_{\text{extra}}|}$ branches of the exact $D_>$ partition $D_{>} = (D_{>} \cap W) \sqcup P_{\text{extra}} \sqcup A_{\text{rest}} \sqcup B_{\text{rest}}$, pre-collapsed mask columns contract in a single exact `int64` matrix product $M_1^T M_2$, accelerating exact evaluation by an order of magnitude while keeping every rounding step strictly downward.

### 4. Exact $m = 0$ Segment Bound at $R = 98/25$ and Last-Occurrence Window Pricing

We certify the width-14 two-sided sparse row-transfer segment bound at $R = 98/25 = 3.920$ (strictly optimal against $R = 3.91975$, with compact denominators and faster convergence), incorporating the exact $m = 0$ external-contact augmentation correction of PR `#1323` Sec. 5 (`M_e <= 2,034,821`, `M_l <= 374,173`). Combining exact ancestry-filtered per-gap offset propagation, exact last-occurrence window pricing (taking $\min(\text{unfiltered}, \sum_r \text{filtered})$ over the last 27 bits for short windows and exact rational `first`/`last` suffix bounds for long windows), joint per-type window length and rate tuning (`K_LAST`, `P_WEIGHT`, `rate = 1030`, `D_bud = 1,002,467`, `L_win = 890`), and exact independent-set charging gives $N = 60{,}521{,}287$, certifying in exact rational arithmetic:

$$R^{2000} \left(\frac{501}{500}\right)^{20855} < C^{2000}, \qquad \left(\frac{L}{C}\right)^{2000} < \left(1 + \frac{1}{N}\right)^{20855},$$

which proves $\sum_{m=1}^{\infty} A(m) L^{-m} = \infty$ and hence $\lambda \ge L = 4.002532449615$.

## Independent Self-Checks and Verification

On every execution (with `python3 -O` rejected at startup and AST-verified zero floating-point literals, names, or calls), `run.py` runs **six** exhaustive exact finite self-checks before certifying the main bound:

1. **Exhaustive brute-force check of `conn_dp_mitm_arr`** (left/right MITM split, `obs_pts`, `P_pts`, both `req_mode` values) against all $2^n$ subsets on three test grids.
2. **Exhaustive brute-force check of `eval_hcand_exact`** across all four modes (`2A`, `2B`, `v`, `0`) and gated observable keys against exhaustive enumeration of all valid pairs $(F_1, G_2)$.
3. **Direct tree-antichain leaf-sum $\le 1$ verification** on a 4-level test tree (plus live exact verification on iterations `1` and `600` of the main certificate).
4. **Exhaustive brute-force check of `exact_filtered_tail_scaled` + `price_window_exact`** (both short-case union and long-case suffix factorization) across multiple skip lengths $k$.
5. **Exhaustive brute-force check of the $m = 0$-corrected width-5 ($h = 3, K = 2$) sparse row-transfer segment bound** against all connected width-5 cylinder animals through size $n = 8$.
6. **End-to-end width-27 wrapped cylinder animal Observable-Class Adaptive Decoding test** with three simultaneous well-separated witnesses (two distinct $u^*$ points `(3, 0)` and `(4, 1)` for the same type `v = (7, 0)` hitting Level 4 and Level 3 in modes `2A` and `2B`, plus Level-0 mode `v`), arbitrary $\mathbb{Z}^2$ translation `(137, -42)`, verifying bit-for-bit match of observed vs predicted gated observable keys, ancestor projection consistency, pairwise disjointness, connectivity, and unique recovery of $\tilde{S}$, $\tau$, and every $(F_{1,j}, G_{2,j})$.

### Reproducing

```bash
python3 -I tools/biology_evidence_check.py --author justinehler --problem klarner-constant-lattice-animals \
  evidence/klarner-constant-lattice-animals/justinehler-3/run.py \
  evidence/klarner-constant-lattice-animals/justinehler-3/claim.json \
  evidence/klarner-constant-lattice-animals/justinehler-3/README.md

tools/biology_run.sh evidence/klarner-constant-lattice-animals/justinehler-3 \
  problems/klarner-constant-lattice-animals.json
```

In the official isolated Docker sandbox (`lts-biology-run:ba0c7bb96b07`, 1 CPU, 2 GiB RAM, no network), `run.py` completes in ~201 seconds with peak memory ~419 MiB and prints `{"interval": ["4.002532449615", "4.5238"]}`.
