# hp-2d-square-benchmark-100mers: Certified Enclosure `[48, 49]` for S100a

Problem: https://lefttosolve.com/biology/p/hp-2d-square-benchmark-100mers

## Claim

For the 2D square-lattice HP 100-mer benchmark sequence **S100a**,
```
PPPPPPHPHHPPPPPHHHPHHHHHPHHPPPPHHPPHHPHHHHHPHHHHHHHHHHPHHPHHHHHHHPPPPPPPPPPPHHHHHHHPPHPHHHPPPPPPHPHH
```
the maximum achievable number of non-sequential H–H lattice contacts $C^*$ satisfies the certified exact integer enclosure
$$48 \le C^* \le 49.$$
That is, `run.py` certifies `{"interval": ["48", "49"]}` by constructively verifying a valid self-avoiding walk (SAW) with $C = 48$ contacts and exhaustively proving that no valid SAW of S100a achieves $C \ge 50$ contacts.

## Mathematical Framework & Soundness

### 1. Exact Contact–Perimeter Identity

S100a contains $N_H = 55$ hydrophobic (`H`) residues and $B_{HH} = 39$ sequential `H–H` backbone bonds (`S100A[i] == S100A[i+1] == 'H'`). For any self-avoiding embedding $\phi: \{0,\dots,99\} \to \mathbb{Z}^2$ with H-core $K = \{\phi(i) : \text{S100A}[i] = \text{'H'}\}$, every H-vertex has lattice degree $4$, so the number of exposed boundary edges $|\partial K| = 2p(K)$ (where $p(K) \in \mathbb{Z}_{\ge 1}$ is the half-perimeter of $K$) satisfies
$$2p(K) = 4 N_H - 2(C + B_{HH}) \implies C = 2 N_H - B_{HH} - p(K) = 71 - p(K).$$
Hence:
$$C \ge 50 \iff p(K) \le 21.$$

### 2. Lower Bound Witness ($C^* \ge 48$) and Self-Test

`run.py` explicitly verifies a 99-step 2D lattice walk (`WALK48`) of S100a:
- Checks length $99$ (100 vertices), unit lattice steps, and strict injectivity (100 distinct sites on $\mathbb{Z}^2$).
- Counts non-sequential H–H contacts directly and confirms $C = 48$ (and $p(K) = 23 = 71 - 48$).
- Executes the full upper-bound pruning and exact SAW solver end-to-end on `WALK48`'s H-core (with its true slack parameters) and verifies that every pruning stage preserves `WALK48` and the exact SAW solver recovers a valid embedding.

### 3. Structural Reduction: H+Q-Disconnected vs. H+Q-Connected Cores

Removing all maximal `P`-runs of length $\ge 2$ partitions the 55 H-beads and 9 isolated `P`-beads (`Q`-beads, flanked on both sides by `H`) of S100a into **7 H–Q blocks**:
$$(n_H, n_{\text{plain}}, n_{\text{bdry}}, n_Q) \in \{(3,0,3,1),\ (10,4,6,2),\ (2,0,2,0),\ (26,16,10,4),\ (7,5,2,0),\ (4,1,3,1),\ (3,1,2,1)\}.$$
Here:
- $n_{\text{plain}}$ counts *plain* H-beads (both backbone neighbors are `H`); only plain H-beads can occupy interior H-sites $I(K)$ (degree 4 in $K$), so $|I(K)| \le \sum n_{\text{plain}} = 27$ (and by checkerboard parity, $|I_{\text{even}}(K)| \le 13$ and $|I_{\text{odd}}(K)| \le 14$, since the 27 plain H-beads split as 13 even-indexed and 14 odd-indexed beads).
- $n_Q$ counts isolated `Q`-beads; each `Q`-bead must occupy an $X$-vacancy (a vacancy adjacent to $\ge 2$ sites of $K$), so $|X(K)| \ge 9$ (and by parity, $|X_{\text{even}}(K)| \ge 4$, $|X_{\text{odd}}(K)| \ge 5$).

Define the **H+Q-connectivity graph** on $K$: two H-components of $K$ are linked if they share a common $X$-vacancy.
- **Case A (H+Q-disconnected)**: $K$ decomposes into $\ge 2$ H+Q-connected components carrying a nontrivial bipartition of the 7 H–Q blocks, with half-perimeters, interior counts, and $X$-vacancy counts summing additively across components. Every finite $A \subset \mathbb{Z}^2$ satisfies the projection isoperimetric bound $p(A) \ge \lceil 2\sqrt{|A|} \rceil$, so any component $C_j$ in a core with $p(K) \le 21$ satisfies $p(C_j) \le 21 - \lceil 2\sqrt{55 - |C_j|} \rceil \le 18$. For every H+Q-connected component $C_j$, induction on a spanning tree of its H-components linked by $X$-vacancies proves $W_{\text{box}}(C_j) + H_{\text{box}}(C_j) \le p(C_j)$, so after $90^\circ$ rotation $C_j$ fits in a strip of width $W \le \lfloor 18/2 \rfloor = 9$. `run.py` runs an exact row-by-row strip DP in width $W = 9$ computing the minimum interior count $U[n](h, q)$ achievable with $n$ H-cells, half-perimeter $\le h$, and $\ge q$ $X$-vacancies, closes over disjoint unions, and verifies **0 of 63 nontrivial bipartitions** admit $p(K) \le 21$.
- **Case B (H+Q-connected)**: Since $W_{\text{box}}(K) + H_{\text{box}}(K) \le p(K) \le 21$, after $90^\circ$ rotation every H+Q-connected core satisfies $W_{\text{box}}(K) \le 10$ and height $L = H_{\text{box}}(K) \ge W_{\text{box}}(K)$.

### 4. Exact Half-Split Decomposition & 4-Stage Certified Pruner (Case B)

For any left-aligned core $K$ represented by row bitmasks $r_0, \dots, r_{L-1} \in \{0, \dots, 2^{10}-1\}$ ($r_0, r_{L-1} \ne 0$) with prefix/suffix half-perimeters $u_k, v_k$ and row costs $c(r) = \text{runs}(r) + \text{pop}(r)$, the identity
$$D_{\text{top}}(0..k) + D_{\text{bot}}(k..L-1) = (2u_k - c(r_k)) + (2v_k - c(r_k)) = 2p(K)$$
holds identically for every row $k$. By vertical reflection symmetry, every H+Q-connected core with $p(K) \le 21$ admits a canonical horizontal split between rows $k$ and $k+1$ into an upper half (area $A \ge 28$, $D_{\text{top}} \le p(K)$) and a lower half (area $B = 55 - A \le 27$, $D_{\text{bot}} < p(K)$) with tie-breaker $(D_{\text{top}} < p(K)) \lor (2A \ge 55 + \text{pop}(r_k))$.

1. **Exact Half Generation**: Row-by-row dynamic programming with precomputed maximum-area table $B[x, d]$, minimum-interior table $U[rn]$, and exact rigid-vacancy loss bounds (`I + loss <= 14` per parity, `<= 27` total) enumerates a complete superset of all valid upper halves (`3,317,879`) and lower halves (`6,386,284`) with $p \le 21$ in width $W \le 10$.
2. **Exact-Parity Bucketed Seam Join & Two-Pass Half-Sweeps**: Halves are partitioned by $(A, E_T, \text{phase})$ into all 202 compatible buckets covering every parity assignment ($28$ even-indexed H-beads, $27$ odd-indexed H-beads). For each bucket:
   - Exact seam-interface aggregation computes tight bounds on $p(K)$, $I$-slacks $(s_e, s_o)$, $Q$-slacks $(q_e, q_o)$, and boundary edge alignment, enforcing $L \ge W_{\text{box}}$.
   - **Pass 1 & Pass 2 Packed `uint64` Half-Sweeps**: Each half undergoes 1-directional and 4-directional non-backtracking reachability propagation across beads $6..99$ (allowing exterior bypass on `P`-beads and open seam entry on row $0$), extracting bitmasks of reachable H-beads, Hall subset feasibility masks for even/odd `Q`-beads and isolated `PHP` beads (`H16, H88`), and exact per-half `I`-loss and non-`X`-adjacent boundary bounds. Combining compatible pairs reduces the space to `~61.7M` exact-seam full boards.
3. **Full-Board Packed `uint64` Constraint Propagation (Stages 1A, 1B, 2)**:
   - Exact full-board geometry (`I`, `X`, rigid-H vacancy saturation, degree-2 forced neighbors, exterior-component pocket sizes for the leading `P0..P5` tail and internal `P`-gaps).
   - Stage 1A (1-directional forward/backward reachability + H/Q coverage) followed by Stage 1B + Stage 2 (1-directional + 3x 4-directional non-backtracking sweeps interleaved with 21 exact domain-union cardinality bounds, Hall's marriage condition on `Q_even`/`Q_odd`, unique-cover pinning, and singleton elimination). All deductions are strictly sound necessary conditions verified on `WALK48`.
4. **Exact Interleaved SAW Solver (Stage 3)**: Every surviving full board (`~28,623` total across all 202 buckets) is solved by an exact backtracking SAW verifier (`PLAN_TINY_FIRST`: `Q`-anchors and short boundary runs first, with `I`-budget tracking, forced-degree-2 propagation, exact `P`-gap component connectivity, `P0..P5` exterior reachability, and pinned-bridge forward checking). `run.py` asserts `hit_limit == 0` and `found_sol == 0` across all 202 buckets before certifying `hi = 49`.

## Parameters & Runtime

- **Exact Integer / Bitwise Arithmetic**: Every computation uses exact Python integers and NumPy integer/bitmask arrays; no floating-point heuristics or approximations are used (the sole `math.isqrt` call in Stage 1 computes exact integer $\lceil 2\sqrt{k} \rceil$).
- **Resource Usage**: Single CPU core, no network, read-only filesystem, peak RSS ~`650 MB` (well below the 2 GB sandbox limit).
- **Expected Runtime**: ~5.5–6.5 minutes on a single core (well within the 10-minute timeout): `< 1s` for Stage 0 (`WALK48` witness + self-test) and Stage 1 (disconnected exclusion), `~26s` for Stage 2 (half generation), and `~310s` for Stage 3 (all 202 buckets).
