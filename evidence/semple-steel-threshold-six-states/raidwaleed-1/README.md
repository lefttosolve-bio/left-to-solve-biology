# Certified Optimal 6-State Defining Sets for Every Unlabeled Binary Tree with $19 \le n \le 22$ Leaves

## Claim

We certify Route (b) for $r = 6$ up to $N = 22$, represented by the degenerate exact interval **`["22", "22"]`**: **every** unlabeled unrooted binary phylogenetic tree on $n$ leaves with $19 \le n \le 22$ ($92{,}197$ tree shapes in total) is defined by the Semple–Steel minimum number $\lceil (n - 3) / 5 \rceil = 4$ of $6$-state characters, confirming $d_6(n) = 4$ across $19 \le n \le 22$ in support of the Li–Long (2026) conjecture $n_6 = 19$ (previously no certified range beyond $n = 18$ existed for $r = 6$; known upper bound $n_6 \le 902$).

## Summary of Certified Enumeration

| Leaves $n$ | Unlabeled binary tree shapes (OEIS A000672) | Optimal 6-state characters $k = \lceil(n-3)/5\rceil$ | Certified by pure Semi-Dyadic cherry-peeling | Certified with Dyadic R2 closure | Failed |
| :---: | :---: | :---: | :---: | :---: | :---: |
| 19 | 5,098 | 4 | 5,012 | 86 | 0 |
| 20 | 11,020 | 4 | 10,663 | 357 | 0 |
| 21 | 23,846 | 4 | 22,586 | 1,260 | 0 |
| 22 | 52,233 | 4 | 47,527 | 4,706 | 0 |
| **Total** | **92,197** | **4** | **85,788** | **6,409** | **0** |

## Method & Mathematical Proof of Soundness

`run.py` runs deterministically using Python 3.12 standard library only (`base64`, `functools`, `json`, `time`, `zlib`; zero floating-point arithmetic, zero external dependencies):

1. **Exact exhaustive enumeration of unlabeled binary trees**: By Jordan's tree-centroid theorem, every unrooted binary tree on $n \ge 4$ leaves has either a unique degree-3 centroid vertex whose three incident rooted binary subtrees have sizes $a \le b \le c \le \lfloor(n-1)/2\rfloor$ with $a + b + c = n$, or (when $n$ is even) a unique centroid edge splitting the tree into two rooted binary subtrees of size $n/2$. `run.py` enumerates all canonical unordered triples/pairs of rooted binary trees without repetition, validates every generated graph (exact degree sequence: $n$ leaves of degree $1$, $n-2$ internal vertices of degree $3$, connected and acyclic, $n-3$ internal edges), and asserts the exact OEIS A000672 counts (`5098, 11020, 23846, 52233`).
2. **Explicit 4-character 6-state defining sets**: For each tree $T$, `run.py` unpacks an embedded 2-bit-per-internal-edge partition of the $n - 3$ internal edges into $4$ matchings, each of size $\le 5$. Deleting the cut edges of matching $c \in \{0, 1, 2, 3\}$ yields at most $6$ connected components; labeling each leaf by its component ID produces a character $\chi_c$ with $\le 6$ states that is provably convex on $T$ (its state classes span pairwise vertex-disjoint subtrees of $T$).
3. **Elementary, 100% sound definability certificate (Quartet Closure + Cherry-Peeling)**:
   Let $T'$ be *any* phylogenetic $X$-tree on which every $\chi_c \in C$ is convex.
   - **Character-displayed quartets**: Whenever $\chi_c(a) = \chi_c(b) \ne \chi_c(c) = \chi_c(d)$, the paths $a \leadsto b$ and $c \leadsto d$ in $T'$ lie inside vertex-disjoint state subtrees, so $T'$ must display the resolved quartet $ab \mid cd$.
   - **Semi-Dyadic Rule (R1) & Cherry Contraction**: For any two super-leaves $U, V$ of a phylogenetic tree $T'_m$, $T'_m$ displays $UV \mid WZ$ if and only if $W$ and $Z$ lie in the same connected component of $T'_m \setminus V(P_{UV})$. This is an equivalence relation on the remaining $m - 2$ super-leaves. Consequently, if the graph $G[U, V]$ of known quartets $UV \mid WZ$ is connected on all $m - 2$ remaining super-leaves, then all $m - 2$ super-leaves lie in a single branch off $P_{UV}$, forcing $\{U, V\}$ to be a cherry of $T'_m$. Contracting $\{U, V\}$ preserves every remaining quartet involving $U$ or $V$.
   - **Dyadic Rule (R2)**: Whenever needed (6,409 of 92,197 trees), `run.py` applies the exact sound 5-leaf rule: if $T'_m$ displays $ab \mid cd$ and $ac \mid de$, then $T'_m|_{\{a,b,c,d,e\}}$ is uniquely the caterpillar $((a,b), c, (d,e))$, so $T'_m$ must also display $ab \mid de$, $bc \mid de$, and $ab \mid ce$.
   - Peeling $n - 3$ true cherries of $T$ reduces $T'$ uniquely to the 3-leaf star, proving $T' = T$ uniquely for every single tree.

## Error Analysis & Runtime

- **Zero approximation error:** 100% exact integer and bitmask logic.
- **File size:** ~470 KB (< 500 KB per-file limit).
- **Single-core Python 3.12 runtime:** ~150 seconds total (well under the 600 s limit).
- **Final stdout line:** `{"interval": ["22", "22"]}`.

## References

- C. Semple and M. Steel, *Tree reconstruction from multi-state characters*, Adv. Appl. Math. 28 (2002) 169–184.
- M. Bordewich and C. Semple, *Defining a phylogenetic tree with the minimum number of $r$-state characters*, SIAM J. Discrete Math. 20 (2006) 636–645.
- M. Li and G. Long, *Defining binary phylogenetic trees with minimum number of $r$-state characters*, arXiv:2606.06905 (June 2026).
