# Certified Lower Bound for Klarner's Constant via Generalized Collision-Bridge Dual Fillings and Exact Disjoint Partitioning

## Result

Let $A(n)$ be the number of fixed polyominoes (edge-connected sets of $n$ unit squares in $\mathbb{Z}^2$, up to translation), and let $\lambda = \lim_{n \to \infty} A(n)^{1/n}$ be Klarner's constant. Using pure exact integer and rational arithmetic (`int`, `fractions.Fraction`, and exact `int64`/`uint64` NumPy integer kernels, with zero floating-point literals, calls, or operations anywhere in `run.py`), this standalone certificate establishes the strict lower bound

$$\lambda \ge L = 4.002531937922 = \frac{2001265968961}{500000000000},$$

paired with the published upper bound $U = 4.5238$ (Vuong Bui, arXiv:2511.00461, 2026). The certified enclosure in `claim.json` is

$$\lambda \in \left[4.002531937922,\; 4.5238\right].$$

Compared against the width-27 twisted-cylinder baseline $C = 4.00253176$ (Barequet–Rote–Shalah 2015/2016; Shalah PhD thesis, Sec. 3.2.4), this increases the certified positive gap $L - C$ by nearly **3×** over the tightest prior open lower-bound PR (`#1311`, `justinehler-1`) on the **exact same** width-14 two-sided sparse segment bound ($R = 3.91975$) and the **exact same** 56-pair / 95-type canonical half-plane lens table:

| Contribution | Certified lower bound $L$ | Positive gap $L - C$ | Gain vs `#1311` | Effective $T_*$ | $N$ |
| --- | ---: | ---: | ---: | ---: | ---: |
| Barequet–Rote–Shalah (2016) | `4.00253176` | `0` | — | — | — |
| PR `#971` (`mrcoven94-17`) | `4.002531805478` | `4.5478e-8` | `0.757×` | `919,494,358` | `920,618,224` |
| PR `#1311` (`justinehler-1`) | `4.002531820075` | `6.0075e-8` | `1.000×` | `695,771,920` | `696,900,757` |
| **This PR (`Pirat91-1`)** | **`4.002531937922`** | **`1.77922e-7`** | **`2.962×` (`+196.17%`)** | **`234,174,049`** | **`235,307,720`** |

## Provenance and Attribution

- **Barequet, Rote, and Shalah (ESA 2015 / CACM 2016)** and **Mira Shalah's PhD thesis (Sec. 3.2.4, pp. 29–30)** for the external width-27 twisted-cylinder lower bound $\limsup_{n \to \infty} c_n^{1/n} \ge C = 4.00253176$.
- **Vuong Bui (arXiv:2511.00461, 2026)** for the published upper endpoint $U = 4.5238$.
- **PR `#1311` (`justinehler-1`)** for the two-sided sparse row-transfer segment bound (`M_e`, `M_l`), canonical half-plane $H^+$ conflict normalization, 56-pair / 95-type lens table, per-gap offset propagation, and exact all-span last-27-bit window filtering (reused verbatim for a direct apples-to-apples comparison).
- **PR `#971` (`mrcoven94-17`), PR `#503` (`Nyovelt-1`), PR `#478` (`mrcoven94-2`), and PR `#400` (`TheBeems-2`)** for the lifted-cylinder gap-filling, short-change segment transfer, independent-set conflict framework, and packed 4-bit frontier strip geometry.

## Mathematical Contribution: Generalized Collision-Bridge Dual Fillings

In the prior framework (`#478`, `#503`, `#971`, `#1311`), each independent witness conflict $(s, v)$ ($s, s + f(v) \in S$, $P_{s + f(v)} \ne P_s + v$, empty interior $s + f(D(v)) \cap S = \emptyset$, and $f(x, y) = x + 27y$ injective on $D(v) \cup \{(0, 0), v\}$) is filled by attaching a **single** connected plane subset $F_1 \subseteq D(v) \cup \{(0, 0), v\}$ containing $\{(0, 0), v\}$ to the base cell $P_s$. That single attachment adds $P_s + (F_1 \setminus \{(0, 0)\})$, doubling the single projection $s + f(v)$ while leaving the other conflict endpoint $P_{s + f(v)}$ unused.

We replace single-endpoint bridges by **dual collision-bridge pairs $(F_1, G_2)$** attached simultaneously to **both** conflict endpoints $P_s$ and $P_{s + f(v)}$, colliding at a deterministic per-type collision point $u^* \in D(v) \cup \{(0, 0), v\}$, and decoded in strictly **decreasing** order of doubled projection.

### Theorem (Generalized Collision-Bridge Filling and Unique Decreasing-Order Decoding)

Let $\tilde{S} \subset \mathbb{Z}^2$ be the canonical BFS lift of a width-27 cylinder animal $S \subset \mathbb{Z}$ ($\min S = 0$, bijection $f : \tilde{S} \to S$ with inverse $s \mapsto P_s$). Let $I = \{(s_1, v_1), \dots, (s_k, v_k)\}$ be an independent set of witnesses of $\tilde{S}$ with $|s_a - s_b| > \text{conflict\_dist} = 224$ ($a \ne b$), so the projection footprints $U_j := s_j + f(D(v_j) \cup \{(0, 0), v_j\})$ are pairwise disjoint.

For each canonical witness type $v \in \text{reached}$, fix deterministically (`CB_SPEC[v]`):
1. a **collision point** $u^* \in D(v) \cup \{(0, 0), v\}$, splitting $D(v)$ into
   $$D_{\le} := \{u \in D(v) : f(u) \le f(u^*)\}, \qquad D_{>} := \{u \in D(v) : f(u) > f(u^*)\};$$
2. a **mode** $m \in \{\text{`v'}, \text{`0'}, \text{`2A'}, \text{`2B'}\}$ with endpoint allowance sets $(E_1, E_2)$:
   - $m = \text{`v'}$: $u^* = v$, $E_1 = \{v\}$, $E_2 = \emptyset$;
   - $m = \text{`0'}$: $u^* = (0, 0)$, $E_1 = \emptyset$, $E_2 = \{(0, 0)\}$;
   - $m = \text{`2A'}$: $u^* \in D(v)$, $E_1 = \emptyset$, $E_2 = \{(0, 0)\}$ if $0 < f(u^*)$ else $\emptyset$;
   - $m = \text{`2B'}$: $u^* \in D(v)$, $E_1 = \{v\}$ if $f(v) < f(u^*)$ else $\emptyset$, $E_2 = \emptyset$;
   (note that in every mode, at least one of $E_1, E_2$ is empty, and every point $q \in E_1 \cup E_2$ satisfies $f(q) \le f(u^*)$);
3. a pairwise disjoint **partition** $D_{>} = P \sqcup A_{\text{rest}} \sqcup B_{\text{rest}}$ (explicitly asserted for every $v$ inside `eval_collision_bridge`).

Define $\mathcal{F}(v)$ as the set of pairs $(F_1, G_2)$ where:
- $F_1 \subseteq D(v) \cup \{(0, 0)\} \cup E_1$ is edge-connected in $\mathbb{Z}^2$ and contains $\{(0, 0), u^*\}$;
- $G_2 \subseteq D(v) \cup \{v\} \cup E_2$ is edge-connected in $\mathbb{Z}^2$ and contains $\{v, u^*\}$;
- $F_1 \cap G_2 \cap D_{>} = \emptyset$.

For each witness $(s_j, v_j) \in I$ and $(F_{1,j}, G_{2,j}) \in \mathcal{F}(v_j)$, define the two added cell sets
$$C_{1,j} := \{P_{s_j} + u : u \in F_{1,j} \setminus \{(0, 0)\}\}, \qquad C_{2,j} := \{P_{s_j + f(v_j)} + (u - v_j) : u \in G_{2,j} \setminus \{v_j\}\},$$
and form $A := \tilde{S} \cup \bigcup_{j=1}^k (C_{1,j} \cup C_{2,j})$. Then:

1. **Pairwise disjointness and exact cell count:** $\tilde{S}, C_{1,1}, C_{2,1}, \dots, C_{1,k}, C_{2,k}$ are pairwise disjoint in $\mathbb{Z}^2$, so
   $$|A| = |\tilde{S}| + \sum_{j=1}^k \big(|F_{1,j} \setminus \{(0, 0)\}| + |G_{2,j} \setminus \{v_j\}|\big).$$
   *Proof.* For $a \ne b$, $f(C_{1,a} \cup C_{2,a}) \subseteq U_a$ and $f(C_{1,b} \cup C_{2,b}) \subseteq U_b$ are disjoint. Within a single witness $(s, v)$: every cell of $C_1$ or $C_2$ indexed by $u \in D(v)$ projects into $s + f(D(v))$, which is disjoint from $S = f(\tilde{S})$; at $u = v$ (if $v \in F_1$), $P_s + v \ne P_{s + f(v)}$ by the conflict property; at $u = (0, 0)$ (if $(0, 0) \in G_2$), $P_{s + f(v)} - v \ne P_s$ by the same conflict property. Finally, if $P_s + u_1 = P_{s + f(v)} + (u_2 - v)$ for some $u_1 \in F_1 \setminus \{0\}$ and $u_2 \in G_2 \setminus \{v\}$, applying $f$ yields $s + f(u_1) = s + f(u_2)$, so $u_1 = u_2$ by injectivity of $f$ on $D(v) \cup \{(0, 0), v\}$, forcing $P_{s + f(v)} = P_s + v$ — contradiction. $\square$

2. **Connectivity:** $P_{s_j} + F_{1,j}$ is connected and contains $P_{s_j} \in \tilde{S}$, and $P_{s_j + f(v_j)} + (G_{2,j} - v_j)$ is connected and contains $P_{s_j + f(v_j)} \in \tilde{S}$, so $A$ is edge-connected in $\mathbb{Z}^2$. $\square$

3. **Maximum doubled projection:** Outside $\bigcup_j U_j$, every projection has multiplicity $\le 1$. Inside $U_j$, a projection $s_j + f(u)$ ($u \in D(v_j) \cup \{(0, 0), v_j\}$) has multiplicity $2$ iff $u \in F_{1,j} \cap G_{2,j}$ (and never $\ge 3$). Because $u^*_j \in F_{1,j} \cap G_{2,j}$, $F_{1,j} \cap G_{2,j} \cap D_{>} = \emptyset$, and $f(q) \le f(u^*_j)$ for all $q \in E_1 \cup E_2$, the **maximum** doubled projection in $U_j$ is strictly attained at $t'_j := s_j + f(u^*_j)$. $\square$

4. **Unique decreasing-order decoding (up to arbitrary $\mathbb{Z}^2$ translation):** Order the filled witnesses by strictly decreasing primary doubled projection $t'_1 > t'_2 > \dots > t'_k$, and record the type sequence $(v_1, \dots, v_k)$ (identical alphabet and identical decoding weights $w_v = h_v / (T_* B_v)$, $\sum_v w_v = 1$, as in `#1311`). Given any $\mathbb{Z}^2$-translate $A + \tau$ and $(v_1, \dots, v_k)$, decode inductively for $j = 1, \dots, k$:
   - The maximum doubled projection of the remaining cells is $t'_j + f(\tau)$, recovering $s_j + f(\tau) = (t'_j + f(\tau)) - f(u^*_j)$.
   - In modes `v` and `2B`, $(0, 0) \notin E_2$, so projection $s_j + f(\tau)$ has the **unique** cell $P_{s_j} + \tau$; delete $(P_{s_j} + \tau) + v_j$ (if present) together with all cells projecting into $(s_j + f(\tau)) + f(D(v_j))$.
   - In modes `0` and `2A`, $v_j \notin E_1$, so projection $s_j + f(v_j) + f(\tau)$ has the **unique** cell $P_{s_j + f(v_j)} + \tau$; delete $(P_{s_j + f(v_j)} + \tau) - v_j$ (if present) together with all cells projecting into $(s_j + f(\tau)) + f(D(v_j))$.
   - Because $U_j$ is disjoint from $U_{j+1}, \dots, U_k$ and $s_j + f(D(v_j)) \cap S = \emptyset$, this deletes precisely $(C_{1,j} \cup C_{2,j}) + \tau$.
   - After $k$ steps, the remaining cells are $\tilde{S} + \tau$. Normalizing $\min f(\tilde{S} + \tau) = 0$ recovers $S$, its canonical BFS lift $\tilde{S}$, and the exact translation $\tau$, hence every $P_{s_j} + \tau$ and $P_{s_j + f(v_j)} + \tau$.
   - Finally, for every deleted cell $c \in (C_{1,j} \cup C_{2,j}) + \tau$, injectivity of $f$ and $P_{s_j + f(v_j)} \ne P_{s_j} + v_j$ ensure that $c$ matches exactly one of $(P_{s_j} + \tau) + u$ or $(P_{s_j + f(v_j)} + \tau) + (u - v_j)$, uniquely recovering $(F_{1,j}, G_{2,j})$. $\square$

### Exact Disjoint Partition Lower Bound and Column-Tree Batched DP

For a fixed disjoint partition $D_{>} = P \sqcup A_{\text{rest}} \sqcup B_{\text{rest}}$ ($|P| = k \in \{9, 11, 13\}$), every subset $S \subseteq P$ defines a pairwise disjoint subfamily of $\mathcal{F}(v)$:
- for modes `2A`, `2B`, `v`: $F_1 \cap P = S$, $F_1 \cap D_{>} \subseteq S \cup A_{\text{rest}}$, and $G_2 \cap D_{>} \subseteq (P \setminus S) \cup B_{\text{rest}}$;
- for mode `0`: symmetrically $G_2 \cap P = S$, $G_2 \cap D_{>} \subseteq S \cup B_{\text{rest}}$, and $F_1 \cap D_{>} \subseteq (P \setminus S) \cup A_{\text{rest}}$.

Summing over all $2^{|P|}$ subsets $S \subseteq P$ yields an exact lower bound
$$B_v \ge \sum_{S \subseteq P} \left(\sum_{F_1 \in \mathcal{F}_1(S)} L^{-|F_1 \setminus \{0\}|}\right)\left(\sum_{G_2 \in \mathcal{G}_2(S)} L^{-|G_2 \setminus \{v\}|}\right),$$
evaluated in pure exact `int64` arithmetic by `conn_dp_batch` (rounding every cell weight down using `500000 / 2001266 = 1 / 4.002532 <= 1 / L`). Because all subsets $S \subseteq P$ share identical columns prior to $\min_x(P)$, `conn_dp_batch` evaluates all $2^{|P|}$ branches simultaneously via column-tree recursion, automatically reflecting $x \mapsto -x$ whenever $P$ sits closer to $\min_x$ than to $\max_x$ (which preserves lattice connectivity and weights identically). Unique forced neighbors of $v$ or $(0, 0)$ in $D_{>}$ are pinned directly to $B_{\text{rest}}$ or $A_{\text{rest}}$ before selecting $P$.

### Effect on Key Witness Types

Across the 95 canonical witness types, the Generalized Collision-Bridge Theorem boosts $B_v$ by **2.5×–3.4×** on the dominant lenses (for example, $B_{(13,0)}$ increases from $1.792 \times 10^{-4}$ to $\approx 5.65 \times 10^{-4}$, $B_{(12,1)}$ from $7.256 \times 10^{-4}$ to $\approx 2.43 \times 10^{-3}$, and $B_{(12,-1)}$ from $7.256 \times 10^{-4}$ to $\approx 2.21 \times 10^{-3}$), cutting $T_*$ from $695{,}771{,}920$ down to $234{,}174{,}049$ and $N$ from $696{,}900{,}757$ down to $235{,}307{,}720$ (with $K_{\text{indep}} = 225$, `rate` $= 1049$, `budget` $= 1{,}034{,}448$, $G_{\text{num}} = 10460$, $C_{\text{last}} \le 16$). Finally, `run.py` certifies in exact rational arithmetic
$$\left(\frac{L}{C}\right)^{1000} < \left(1 + \frac{1}{N}\right)^{10460}, \qquad L = 4.002531937922,$$
establishing $\sum_{m=1}^{\infty} A(m) L^{-m} = \infty$ and hence $\lambda \ge 4.002531937922$.

## Independent Self-Checks and Verification

On every execution (with `python3 -O` rejected at startup and AST-verified zero floating-point operations), `run.py` runs five exhaustive exact finite checks before certifying the main bound:

1. **Exhaustive brute-force check of `conn_dp_batch`** (both `req_mode=True` and `req_mode=False`, exercising both normal and $x$-reflected code paths) against all $2^n$ subsets on three small grids.
2. **Exhaustive brute-force check of `eval_collision_bridge`** across **all four modes (`v`, `0`, `2A`, `2B`)** and all three split kinds (`seam`, `A`, `B`), verifying exact agreement with exhaustive summation over all pairs $(F_1, G_2)$ satisfying $F_1 \cap G_2 \cap D_{>} = \emptyset$.
3. **Exhaustive brute-force check of `exact_filtered_tail_scaled`** against all $2^{m-1}$ bitstrings on multiple $(m, E, O)$ instances.
4. **Exhaustive brute-force check of the two-sided sparse `row_graph` segment bound** (`M_e`, `M_l`, `left_pos`) against all connected width-5 cylinder animals through size $n = 7$.
5. **Explicit width-27 wrapped cylinder animal end-to-end decoding test** with three simultaneous well-separated mixed-mode witnesses (`2A` with $(0,0) \in G_2$, `v`, and `2A` with $y < 0$), overlapping $F_1$ and $G_2$ on $D_{\le}$, disjoint on $D_{>}$, and arbitrary $\mathbb{Z}^2$ translation $(137, -42)$, verifying pairwise disjointness, connectivity, exact cell count, and 100% unique recovery of $\tilde{S}$ and every $(F_{1,j}, G_{2,j})$.

### Reproducing

```bash
python3 -I tools/biology_evidence_check.py --author Pirat91 --problem klarner-constant-lattice-animals \
  evidence/klarner-constant-lattice-animals/Pirat91-1/run.py \
  evidence/klarner-constant-lattice-animals/Pirat91-1/claim.json \
  evidence/klarner-constant-lattice-animals/Pirat91-1/README.md

tools/biology_run.sh evidence/klarner-constant-lattice-animals/Pirat91-1 \
  problems/klarner-constant-lattice-animals.json
```

Runtime: ~142 seconds on 1 CPU (well within the 600 s CI limit); peak memory: ~136 MiB (well within the 2 GiB limit). Prints `{"interval": ["4.002531937922", "4.5238"]}`.
