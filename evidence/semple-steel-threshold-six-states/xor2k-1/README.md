# Certified Optimal 6-State Defining Sets for All Binary Phylogenetic Trees on $19 \le n \le 22$ Leaves

## Claim (Route b)

For $r = 6$ states, every unlabeled unrooted binary phylogenetic tree $T$ on $n$ leaves with $19 \le n \le 22$ (all **92,197** distinct binary tree shapes: `A000672(19) = 5,098`, `A000672(20) = 11,020`, `A000672(21) = 23,846`, `A000672(22) = 52,233`) admits a defining set $C$ of $k = \lceil (n-3)/5 \rceil = 4$ convex 6-state characters:
$$d_6(n) = 4 = \left\lceil \frac{n-3}{5} \right\rceil \qquad \text{for all } 19 \le n \le 22.$$
Thus the largest certified threshold $N$ verified exhaustively over all binary tree shapes is raised to $N = 22$ (`{"interval": ["22", "22"]}`), consistent with Conjecture 7.1 ($n_6 = 19$) of Li & Long (2026).

## Method & Self-Contained Proof Architecture

`run.py` uses **only Python's standard library** (zero third-party imports, zero floating-point arithmetic) and deterministically enumerates, constructs, and rigorously verifies a 4-character 6-state defining set for every single binary tree shape across $19 \le n \le 22$.

### 1. Exact Exhaustive Enumeration of All Unlabeled Unrooted Binary Trees (`A000672`)
Every finite unrooted binary tree $T$ on $n$ leaves possesses either:
- a unique **centroid edge** splitting $T$ into two rooted binary subtrees of exact size $n/2$ each (only when $n$ is even), or
- a unique **centroid internal vertex** whose 3 incident rooted binary subtrees each have strictly fewer than $n/2$ leaves.

*(Proof: orient every edge toward its strictly larger leaf side; a finite tree has either a unique balanced edge or a unique sink vertex.)* Using canonical nested tuples for rooted binary trees (`A001190`), `unrooted_trees(n)` generates every unlabeled unrooted binary tree shape bijectively. Inside `run.py`, we independently compute `A000672(n)` via **Otter's dissimilarity theorem** ($U(n) = V_{\text{int}}(n) - E_{\text{int}}(n) + \text{Sym}(n)$), verify exact count equality (`5,098`, `11,020`, `23,846`, `52,233`), and assert zero duplicate canonical shapes.

### 2. Explicit 6-State Convex Character Construction & Verification
For each tree $T$, `solve_and_verify_tree` constructs $k = 4$ characters $\chi_1, \dots, \chi_4$, each defined by deleting a set $S_i$ of $m_i \le 5$ **pairwise non-adjacent** internal edges of $T$. For every character $\chi_i$ on every tree $T$, `verify_character_convex_and_r_state` explicitly asserts:
1. $S_i$ consists of at most $r - 1 = 5$ distinct, pairwise non-adjacent internal edges of $T$;
2. Deleting $S_i$ splits $T$ into $m_i + 1 \le 6$ pairwise vertex-disjoint connected subtrees whose leaf sets partition all $n$ leaves (immediately guaranteeing convexity on $T$ with $\le 6$ states).

### 3. Rigorous Definability Verification (Over All Phylogenetic $X$-Trees, Including Non-Binary)
Whenever a character $\chi \in C$ is convex on a phylogenetic $X$-tree $T'$, any two distinct state blocks $B_1, B_2$ of $\chi$ span vertex-disjoint subtrees of $T'$; hence for every $a, b \in B_1$ and $c, d \in B_2$, the paths $P_{T'}(a, b)$ and $P_{T'}(c, d)$ are vertex-disjoint, i.e., $T'$ displays the quartet $ab|cd \in Q(C)$. For every tree $T$, `run.py` certifies that $T$ is the **unique** phylogenetic $X$-tree (binary or non-binary) displaying $Q(C)$ via one of two 100% sound elementary verifiers:

1. **Semple–Steel Quartet-Patching Induction (`check_quartet_patching_defines`, ~99.98% of trees):**
   - **Base:** Pick a 4-leaf seed $L = \{a, b, c, d\}$ from a quartet $ab|cd \in Q(C)$. Every phylogenetic tree $T'$ displaying $C$ satisfies $T'|_L \cong ab|cd = T|_L$ (ruling out the 4-star polytomy and the other two resolutions).
   - **Inductive step ($L \to L \cup \{x\}$):** Assuming $T'|_L \cong T|_L$, leaf $x$ attaches in $T$ to the interior of a unique edge $e^* = (u_A, u_B)$ of $T|_L$ splitting $L$ into $A_L$ and $B_L$. Whenever $|A_L| \ge 2$ (with $u_A$ splitting $A_L$ into $A_1, A_2$), we verify a quartet $a_1 a_2 | x b \in Q(C)$ ($a_1 \in A_1, a_2 \in A_2, b \in B_L$), which forces $P_{T'}(x, b)$ to be vertex-disjoint from $P_{T'}(a_1, a_2) \ni u_A$, ruling out attaching $x$ at $u_A$ (no polytomy) or anywhere inside $A_1 \cup A_2$. Symmetrically for $B_L$ when $|B_L| \ge 2$. Thus $x$ must attach strictly inside the unique edge $(u_A, u_B)$, uniquely forcing $T'|_{L \cup \{x\}} \cong T|_{L \cup \{x\}}$. Completing to $L = X$ proves $T' \cong T$.
2. **Dekker Semi-Dyadic Quartet Closure (`check_dekker_closure_defines`, for the remaining ~0.02% symmetric all-cherry trees):**
   - Applies the two sound tree-quartet inference rules (Dekker 1986; Steel 1992):
     - **Rule 1:** $ab|cd \land ab|ce \implies ab|de$;
     - **Rule 2:** $ab|cd \land ac|de \implies ab|ce,\, ab|de,\, bc|de$.
   - Verifies that the deductive closure reaches all $\binom{n}{4}$ quartets of $T$. By the Colonius–Schulze / Buneman quartet encoding theorem, any phylogenetic $X$-tree $T'$ displaying all $\binom{n}{4}$ quartets of a binary tree $T$ is uniquely isomorphic to $T$.

## Reproducibility

Run `python3 run.py` (runtime ~45–60 s locally, <160 s on single-core CI; pure Python stdlib). Progress is printed to `stderr`; the final line of `stdout` prints `{"interval": ["22", "22"]}`.
