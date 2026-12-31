# Smallest and-net with no local negative cycle and no fixed point: certified lower bound $d_\wedge \ge 7$

**Result.** `run.py` certifies from scratch (in pure Python 3.12 standard library, exact integer/bitmask arithmetic, zero floating-point operations, ~60 s on 1 CPU) that **every and-net of dimension $n \le 6$ without local negative cycles has at least one fixed point**. Therefore
$$d_\wedge \ge 7,$$
strictly improving the previously known lower bound $d_\wedge \ge 6$ (Tonello–Farcot–Chaouiya, arXiv:1803.02095, which settled general Boolean networks for $n \le 5$ and found non-and-net counterexamples at $n = 6$).

`run.py` prints `{"interval": ["7", "12"]}`. Only the lower endpoint $7$ is new and proved by `run.py`; the upper endpoint $12$ is the classical construction of Ruet (arXiv:1512.01573, *Discrete Appl. Math.* 221:1–17, 2017).

## Proof Architecture (Complete Induction on $n = 1, \dots, 6$)

Define an **extended and-net** of dimension $n$ to be a map $f : \mathbb{F}_2^n \to \mathbb{F}_2^n$ in which each coordinate $f_i$ is either an ordinary and-net conjunction
$$f_i(x) = \prod_{j \in P_i} x_j \prod_{j \in N_i} (1 + x_j), \qquad P_i \cap N_i = \emptyset,$$
or the constant-$0$ function $f_i \equiv 0$. We prove by induction on $n \in \{1, 2, 3, 4, 5, 6\}$ that every $n$-dimensional extended and-net without local negative cycles has a fixed point.

1. **Base case ($n = 1$).** All $4$ extended $1$-dimensional and-nets $\{0, 1, x_0, 1 + x_0\}$ are checked directly: the first three have fixed points, and $1 + x_0$ has a local negative $1$-cycle at every state.
2. **Lemma 1 (No negative self-loops).** If $i \in N_i$ (with $P_i \cap N_i = \emptyset$), let $x^*$ have $x^*_j = 1$ iff $j \in P_i$. Then all literals of $f_i$ other than $(1 + x_i)$ evaluate to $1$ at $x^*$, so $f_i(x^*) = 1$ and $f_i(x^* + e_i) = 0$; hence $i \to^- i$ is a local negative $1$-cycle in $G(f)(x^*)$.
3. **Lemma 2 (Reduction of constant-$0$ and constant-$1$ coordinates).** Let $f$ be an $n$-dimensional extended and-net ($n \ge 2$) with $f_k \equiv c \in \{0, 1\}$, no fixed point, and no local negative cycle. Define $g : \mathbb{F}_2^{n-1} \to \mathbb{F}_2^{n-1}$ on $V \setminus \{k\}$ by restricting $f$ to the hyperplane $\{x : x_k = c\}$:
   - If $c = 1$: $g_i(y) \equiv 0$ whenever $f_i \equiv 0$ or $k \in N_i$; otherwise $g_i$ drops $k$ from $P_i$.
   - If $c = 0$: $g_i(y) \equiv 0$ whenever $f_i \equiv 0$ or $k \in P_i$; otherwise $g_i$ drops $k$ from $N_i$.
   Then $g$ is an $(n-1)$-dimensional extended and-net. Any fixed point $y$ of $g$ lifts to the fixed point $(y, x_k = c)$ of $f$, so $g$ has no fixed point. For every $y$, $G(g)(y)$ is the induced subgraph of $G(f)(y, x_k = c)$ on $V \setminus \{k\}$, so $g$ has no local negative cycle. This contradicts the induction hypothesis for $n - 1$.
4. **Exhaustive exact search for pure non-constant and-nets ($n = 2, 3, 4, 5, 6$).** By Lemmas 1–2, any minimal counterexample in dimension $n$ has every coordinate chosen from the $2 \cdot 3^{n-1} - 1$ pure non-constant rows with $P_i \cap N_i = \emptyset$, $i \notin N_i$, and $P_i \cup N_i \neq \emptyset$ ($485$ rows per vertex at $n = 6$).
   - **Exact symmetry breaking ($S_n$):**
     - State $0 = (0,\dots,0)$ cannot be a fixed point, so $Z = \{i : P_i = \emptyset\}$ is nonempty. Permute coordinates so vertex $0 \in Z$ minimizes $|N_0| = k \ge 1$ over $Z$, and $N_0 = \{1, \dots, k\}$. Every $j \in \{1,\dots,n-1\}$ with $P_j = \emptyset$ then satisfies $|N_j| \ge k$.
     - State $e_0 = (1, 0, \dots, 0)$ satisfies $f_0(e_0) = 1 = (e_0)_0$, so some $v \in \{1,\dots,n-1\}$ must kill $e_0$ ($f_v(e_0) = 1$, forcing $P_v \subseteq \{0\}$ and $0 \notin N_v$).
       - *Case A:* Some $v \in \{1,\dots,k\}$ kills $e_0$. Using the stabilizer $S_{\{1..k\}} \times S_{\{k+1..n-1\}}$, permute $v$ to $1$, and permute $N_1 \cap \{2..k\}$ and $N_1 \cap \{k+1..n-1\}$ to prefixes (valid because $P_1 \subseteq \{0\}$ has no elements in $\{2..n-1\}$).
       - *Case B:* No $v \in \{1..k\}$ kills $e_0$, and some $v \in \{k+1..n-1\}$ kills $e_0$ ($k < n-1$). Restrict all $j \in \{1..k\}$ to fix $e_0$, permute $v$ to $k+1$ via $S_{\{k+1..n-1\}}$, and permute $N_{k+1} \cap \{1..k\}$ and $N_{k+1} \cap \{k+2..n-1\}$ to prefixes.
   - **Exact state-driven hitting-set branching:**
     - Maintain the bitmask `alive_fp` of states $x \in \{0,1\}^n$ not yet killed by the assigned rows. If `alive_fp == 0` at depth $d < n$ with no local negative cycle on assigned vertices, assigning the identity $f_j(x) = x_j$ to every unassigned vertex yields a valid $n$-dimensional counterexample (adding only positive self-loops, which cannot participate in any negative cycle).
     - Otherwise select $x^* \in \text{alive\_fp}$ minimizing the total count of killer rows across unassigned vertices, and partition all completions disjointly by the first unassigned vertex $v$ that kills $x^*$ (for subsequent branches, $v$ is restricted to rows that fix $x^*$).
     - Forward-check pairwise negative 2-cycles (`compat2`) and check exact bit-parallel signed reachability from $v$ over all $2^n$ states (`has_neg_cycle_through`). A signed digraph contains a local negative cycle through $v$ iff $v$ has a negative closed walk to $v$ (every negative closed walk decomposes into simple cycles, at least one of which is negative).

## Verification Summary & Cross-Checks

`run.py` runs completely deterministically with Python 3.12 stdlib only (`json`, `time`), zero `assert` statements (safe under `python -O`), and includes built-in independent verification:
- Direct brute-force verification of all $4$ extended $1$D, all $10^2 = 100$ extended $2$D, and all $19^3 = 6{,}859$ no-negative-self-loop extended $3$D and-nets via an independent literal Tarjan-SCC + 2-coloring checker.
- Agreement verification between the literal Tarjan-SCC + 2-coloring checker and the bit-parallel reachability checker across $200$ deterministic pseudo-random $6$-dimensional and-nets.
- Positive controls confirming the literal checker and the relaxed solver (with negative-cycle filtering disabled) immediately detect fixed-point-free networks with local negative cycles.

| Dimension $n$ | Rows / vertex | Depth-2 canonical jobs | DFS nodes | Result |
|---:|---:|---:|---:|:---|
| 2 | 5 | 0 | 0 | UNSAT |
| 3 | 17 | 4 | 4 | UNSAT |
| 4 | 53 | 14 | 59 | UNSAT |
| 5 | 161 | 32 | 2,291 | UNSAT |
| 6 | 485 | 60 | 290,371 | UNSAT |

Total runtime on 1 CPU core: ~60 s (well under the 600 s limit), peak memory < 30 MB, script size < 17 KB.

## References

- P. Ruet, *Negative local feedbacks in Boolean networks*, Discrete Applied Mathematics 221 (2017), 1–17 (arXiv:1512.01573).
- E. Tonello, E. Farcot, and C. Chaouiya, *On the existence of fixed points in Boolean networks without local negative cycles* (arXiv:1803.02095).
