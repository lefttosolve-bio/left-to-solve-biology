# Certified 6-State Minimally Incompatible Family $C_m$ (Disproving $f(6)$ and $f(7)$)

## Result & Claimed Bound
This contribution addresses the $r = 6, 7$ part of `perfect-phylogeny-local-obstructions-four-states` (*"analogously for $r = 5, 6, 7$, a minimally incompatible set larger than $\lfloor r/2 \rfloor \lceil r/2 \rceil + 1$"*, prior records $f(6) \ge 10$ and $f(7) \ge 13$ from Shutters, Vakati & Fernández-Baca 2013; $f(r)$ previously known not to exist only for $r \ge 8$ by van Iersel, Jones & Kelk 2019).

- **Certified interval (`claim.json`)**: `["20", "20"]` — certifying an explicit minimally incompatible set $C_{10}$ of $k = 20$ complete **6-state** characters on $N = 30$ taxa (hence beating both $f(6) \ge 10$ and $f(7) \ge 13$).
- **General infinite family**: $C_m$ ($m \ge 3$) has $N = 3m$ taxa, $k = 2m$ complete 6-state characters, is incompatible as a whole, and every $(2m-1)$-subset admits a perfect phylogeny. Thus $f(r)$ **does not exist for $r \ge 6$** (see full analytical proof in `notes/perfect-phylogeny-local-obstructions-four-states/flevmas-1.md`).
- **Scope**: $r = 4$ (current lower bound $f(4) \ge 5$) and $r = 5$ (current lower bound $f(5) \ge 7$) remain open.

## Construction of $C_m$ ($m \ge 3$)
Let $X = \{a_t, b_t, c_t : 0 \le t \le m - 1\}$ with linear index $a_t = 3t$, $b_t = 3t + 1$, $c_t = 3t + 2$ ($N = 3m$), and suffix $B_t = \{x \in X : x \ge 3t + 1\}$. Unlisted taxa in each character receive distinct singleton states:
- $\Omega_A = \{a_0, b_0\} \mid (X \setminus \{a_0, b_0\})$ (2 states).
- $\Omega_B = \{a_{m-1}, c_{m-1}\} \mid (X \setminus \{a_{m-1}, c_{m-1}\})$ (2 states).
- For $0 \le j \le m - 2$, $\beta_j$ ($\le 6$ states) has non-singleton blocks $L(\beta_j) = \{x \le 3j - 2\}$, $M(\beta_j) = \{a_j, c_j\}$, $R(\beta_j) = \{x \ge 3j + 4\} = B_{j+1}$, and at most 3 singletons ($c_{j-1}$ if $j \ge 1$, $b_j$, $a_{j+1}$).
- For $0 \le j \le m - 2$, $\alpha_j$ ($\le 6$ states) has non-singleton blocks $L(\alpha_j) = (\{x \le 3j + 1\} \setminus \{a_j\}) \cup \{b_{j+1}\}$, $M(\alpha_j) = \{c_j, a_{j+1}\}$, $R(\alpha_j) = \{a_{j+2}\} \cup \{x \ge c_{j+2}\}$ (empty if $j = m - 2$), and at most 3 singletons ($a_j$, $c_{j+1}$, $b_{j+2}$ if $j \le m - 3$).

For each deletion, a closed-form binary spine tree displays all remaining $2m - 1$ characters:
- $C_m \setminus \{\Omega_B\}$: $A = [a_0], [b_0], (c_0, a_1), [b_1], \dots, (c_{m-2}, a_{m-1}), [b_{m-1}], [c_{m-1}]$.
- $C_m \setminus \{\Omega_A\}$: $B = [b_0], [b_1], (a_0, c_0), [b_2], (a_1, c_1), \dots, [b_{m-1}], (a_{m-2}, c_{m-2}), [a_{m-1}], [c_{m-1}]$.
- $C_m \setminus \{\beta_j\}$: $H_{\beta_j} = A$-prefix up to $[b_j]$, then $[b_{j+1}], [c_j]$, then $B$-suffix from $[b_{j+2}]$.
- $C_m \setminus \{\alpha_j\}$: $H_{\alpha_j}$ swaps the transition pair to $[c_j], [b_{j+1}]$.

## Verification & Error Analysis
All computation in `run.py` is purely combinatorial and exact (integer bitmasks and graph traversal only; zero floating-point arithmetic, zero approximation, zero heuristics):
1. **Built-in cross-check (`self_test_checkers`)**: Verifies 50/50 deterministic random matrices ($N \in \{6..8\}$) agree across textbook $2^{N-1}$ Good-Cluster DP, branch-and-prune Good-Cluster DP, and Partition Intersection Graph proper chordal triangulation (PEO).
2. **Witness trees (`verify_tree_and_extend_labels`)**: For every $m \in \{3, \dots, 10\}$ and every deletion $\chi \in C_m$, checks from first principles that the witness graph is a tree on $V$ vertices containing $0 \dots N-1$, computes minimal state hulls and extends them to all vertices of $V(T)$, checks leaf agreement with the matrix, and checks by BFS that every state class induces a connected subgraph of $V(T)$. For $C_{10}$ ($k = 20$), prints the full $30 \times 20$ matrix and all 20 explicit witness trees with full $V(T)$ state extensions.
3. **Incompatibility (`exact_compat_good_clusters` & `exact_compat_pig_peo`)**:
   - **Checker 1 (Good-Cluster DP)**: A character set admits a perfect phylogeny iff it admits a binary leaf-labeled tree whose every edge induces a good cluster (at most one state per column crossing the cut). `exact_compat_good_clusters` exhaustively enumerates all good clusters on $X \setminus \{0\}$ using sound unit propagation (when one non-singleton state class of a column already meets both sides, every other non-singleton state class of that column must lie wholly on one side) and runs exact Kannan–Warnow bottom-up DP. On $C_m$ ($m = 3 \dots 10$), there are exactly $10m - 12$ good clusters and the full set is certified incompatible in $< 0.06\text{s}$ at $m = 10$.
   - **Checker 2 (PIG Proper Triangulation / PEO)**: For $m \in \{3, \dots, 7\}$ (covering both record-beating milestones $C_6$ with $k = 12 > 10$ and $C_7$ with $k = 14 > 13$), `exact_compat_pig_peo` independently certifies incompatibility via Steel's (1992) chordal proper-triangulation characterization (confluent simplicial elimination + exact backtracking over properly colored neighborhoods).

Total runtime of `run.py` is $\approx 1\text{s}$ in pure Python 3.12 stdlib with $< 50\text{ MB}$ RAM.
