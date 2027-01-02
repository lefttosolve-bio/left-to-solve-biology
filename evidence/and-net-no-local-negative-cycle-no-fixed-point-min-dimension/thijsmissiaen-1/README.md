# Certified bounds $7 \le d_\wedge \le 12$ for and-nets without local negative cycles or fixed points

## Summary

We improve the certified lower bound on the minimum dimension $d_\wedge$ of a Boolean and-net with no local negative cycle and no fixed point from $6$ to **$7$**, and simultaneously re-verify Ruet's 12-dimensional construction as the upper bound, establishing:
$$d_\wedge \in [7, 12].$$

The verification script `run.py` uses **pure Python 3.12 standard library** with exact integer bitmask arithmetic (zero floating-point operations, zero external solvers, zero precomputed certificates) and finishes in under 10 seconds on a single CPU core.

---

## Proof of the lower bound $d_\wedge \ge 7$

We prove by induction on $n \in \{1, 2, 3, 4, 5, 6\}$ that every $n$-dimensional and-net $f : \mathbb{F}_2^n \to \mathbb{F}_2^n$ with no local negative cycle has a fixed point.

### Base case ($n = 1$)
Every $1$-dimensional and-net is one of $f_0 \equiv 1$ (fixed point $x_0 = 1$), $f_0(x_0) = x_0$ (fixed points $0, 1$), or $f_0(x_0) = 1 + x_0$ (negative self-loop $0 \to 0$ at every state). `run.py` checks all three directly from the definition.

### Reduction lemmas (inductive step from $1, \dots, n-1$ to $n$)
Assume for all $1 \le m < n$ that every $m$-dimensional and-net without a local negative cycle has a fixed point. Let $f : \mathbb{F}_2^n \to \mathbb{F}_2^n$ be an $n$-dimensional and-net with components $f_i(x) = \prod_{j \in P_i} x_j \prod_{j \in N_i} (1 + x_j)$ ($P_i \cap N_i = \emptyset$) having no fixed point and no local negative cycle.

1. **No negative self-loop ($i \notin N_i$).**
   If $i \in N_i$, pick any $x \in \mathbb{F}_2^n$ with $x_j = 1$ for all $j \in P_i$ and $x_j = 0$ for all $j \in N_i \setminus \{i\}$ (feasible since $P_i \cap N_i = \emptyset$). Then $f_i(x) = 1 + x_i$, so $G(f)(x)$ contains the negative self-loop $i \to i$, a local negative cycle of length $1$. Contradiction.

2. **No positive self-loop ($i \notin P_i$) and no constant component ($P_i \cup N_i \neq \emptyset$).**
   - If $i \in P_i$, restrict $f$ to the subcube $x_i = 0$, where $f_i \equiv 0 = x_i$.
   - If $P_i = N_i = \emptyset$, then $f_i \equiv 1$; restrict $f$ to the subcube $x_i = 1$, where $f_i \equiv 1 = x_i$.

   In both cases, substituting the fixed coordinate turns each remaining component into $\equiv 0$, $\equiv 1$, or a non-constant conjunction of literals on the remaining coordinates. Iteratively fix every coordinate whose restricted component is $\equiv 0$ (to $0$) or $\equiv 1$ (to $1$).
   - If all $n$ coordinates become fixed, the resulting point $x^* \in \mathbb{F}_2^n$ satisfies $f(x^*) = x^*$, contradicting that $f$ has no fixed point.
   - Otherwise, $1 \le m \le n - 1$ coordinates remain and induce a genuine $m$-dimensional and-net $h$ with no fixed point. For every $y \in \mathbb{F}_2^m$, its lifted state $\hat{y} \in \mathbb{F}_2^n$ satisfies that $G(h)(y)$ is a subgraph of $G(f)(\hat{y})$, so $h$ has no local negative cycle—contradicting the induction hypothesis.

Thus each component $f_i$ has $3^{n-1} - 1$ valid choices ($M = 242$ for $n = 6$).

### Exact $S_n$ symmetry breaking
Coordinate permutations $S_n$ are automorphisms of and-nets preserving both fixed points and local negative cycles.

1. **State $\mathbf{0} = (0, \dots, 0)$.** Since $f(\mathbf{0}) \neq \mathbf{0}$, the set $Z = \{i : f_i(\mathbf{0}) = 1\} = \{i : P_i = \emptyset\}$ is non-empty. Choose $i_0 \in Z$ minimizing $|N_{i_0}| \ge 1$. By an $S_n$-permutation, without loss of generality $i_0 = 0$ and $N_0 = \{1, \dots, k\}$ for some $1 \le k \le n - 1$, and no vertex $u \in \{1, \dots, n-1\}$ has $P_u = \emptyset$ with $|N_u| < k$. The residual stabilizer is $G_0 = S_{\{1,\dots,k\}} \times S_{\{k+1,\dots,n-1\}}$.
2. **State $e_0 = (1, 0, \dots, 0)$.** Because $0 \notin P_0 \cup N_0$ and $P_0 = \emptyset$, we have $f_0(e_0) = 1 = (e_0)_0$, so vertex $0$ does not eliminate $e_0$ as a fixed point. Hence at least one $u \in \{1, \dots, n-1\}$ satisfies $f_u(e_0) = 1$ (which implies $P_u \subseteq \{0\}$). We partition exhaustively into two cases:
   - **Case A:** Some $u \in \{1, \dots, k\}$ kills $e_0$. Under $G_0$, without loss of generality $u = 1$. The stabilizer of $(f_0, 1)$ is $S_{\{2,\dots,k\}} \times S_{\{k+1,\dots,n-1\}}$. Because $P_1 \subseteq \{0\}$, $f_1$ has no positive literals in $\{2, \dots, n-1\}$, so we canonicalize $N_1 \cap \{2, \dots, k\}$ and $N_1 \cap \{k+1, \dots, n-1\}$ to initial prefixes.
   - **Case B ($k < n - 1$):** No $u \in \{1, \dots, k\}$ kills $e_0$, so some $u \in \{k+1, \dots, n-1\}$ kills $e_0$. Under $G_0$, without loss of generality $u = k+1$. The stabilizer is $S_{\{1,\dots,k\}} \times S_{\{k+2,\dots,n-1\}}$, and because $P_{k+1} \subseteq \{0\}$, we canonicalize $N_{k+1} \cap \{1, \dots, k\}$ and $N_{k+1} \cap \{k+2, \dots, n-1\}$ to initial prefixes.

### Exact bitmask search and reachability invariant
For each vertex $i$ and option $c$, `run.py` precomputes $2^n$-bit masks for $f_i(x) = x_i$ (`eq_arr`) and for active positive/negative incoming arcs $j \to i$ (`pe_arr`, `ne_arr`). During backtracking:

- We maintain the exact $2^n$-bit signed reachability matrices $(\mathrm{Pos}[u][w], \mathrm{Neg}[u][w])$ over the partial graph of already-assigned vertices. Because the partial graph has no local negative cycle, every closed walk has positive sign, so when all incoming arcs into a newly assigned vertex $k$ are added, every new walk $u \to^* w$ of a given sign can be assumed to visit $k$ at most once. Updating $(\mathrm{Pos}, \mathrm{Neg})$ is therefore exact, and filtering each unassigned vertex $u$'s option bitmask against newly set bits of $\mathrm{Pos}[u][w]$ (forbidding $w \to u$ negative) and $\mathrm{Neg}[u][w]$ (forbidding $w \to u$ positive) eliminates exactly those options that would create a local negative cycle.
- Fixed-point unit propagation prunes any branch where an uneliminated state $s$ has $0$ unassigned killers and restricts the domain whenever $s$ has a unique unassigned killer.
- Branching chooses the minimum of vertex-MRV and state-cover-MRV; when branching on a state $s$, the search partitions exhaustively by the first unassigned vertex $v$ that kills $s$, excluding `killers[v][s]` from `dom[v]` for subsequent branches.

Exhaustive search certifies $0$ counterexamples for $n = 1, 2, 3, 4, 5, 6$ (223,661 search nodes for $n = 6$), proving $d_\wedge \ge 7$.

---

## Verification of the upper bound $d_\wedge \le 12$

`run.py` constructs Ruet's 12-dimensional and-net (arXiv:1512.01573) on vertices $\{0, \dots, 11\}$ where for each $i \in \{0, 1, 2, 3\}$ with $i' = 4 + 2i$ and $i'' = 5 + 2i$:
- $P_{i'} = \{i, i''\}$, $N_{i'} = \emptyset$;
- $P_{i''} = \{i\}$, $N_{i''} = \emptyset$;
- $P_i = \emptyset$, $N_i = \{((i-1) \bmod 4)', (i-2) \bmod 4, ((i-2) \bmod 4)''\}$.

For every $x \in \mathbb{F}_2^{12}$, `run.py` directly evaluates $f(x) \neq x$, constructs $G(f)(x)$ from $f_i(x + e_j) \neq f_i(x)$, decomposes $G(f)(x)$ into strongly connected components via Tarjan's algorithm, and verifies that every SCC admits a consistent sign-respecting 2-coloring (hence no negative cycle). All $4096$ states pass, certifying $d_\wedge \le 12$.

---

## Reproducing

```bash
python3 -I run.py
```

The final line on standard output is `{"interval": ["7", "12"]}`.
