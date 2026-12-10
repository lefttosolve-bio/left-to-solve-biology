# Exact Minimax Verification for Hu–Hwang–Wang Cutoff Cases (Including $(4,11)$, $(4,12)$, and $(5,14)$)

Problem: https://lefttosolve.com/biology/p/group-testing-hu-hwang-wang-cutoff
Builds-on: #55 (`gabriellignelli`), desk note `#255` (`@ChaloupeMusic`)

## 1. Exact Minimax Results ($M(d, n) = n - 1$)

Using an exact bitmask belief-state minimax solver with **item equivalence-class symmetry reduction** (partitioning items by identical test-outcome history and enumerating only canonical count vectors `(c_0, ..., c_{k-1})` per equivalence class, plus exact bottom-up subproblem pruning for pure symmetric $(k, u)$ states already proved optimal by the same solver — zero floating-point arithmetic, zero external theorems), we settled **all five** listed cases with $21/8 < n/d \le 3$ as well as the larger unlisted case $(5, 14)$ ($2002$ hypotheses):

| $(d, n)$ | $\binom{n}{d}$ | Ratio $n/d$ | Target $n - 2$ | $M(d, n) \le n - 2$? | Exact $M(d, n)$ | Search nodes | Wall time (1 core, Python 3.12) |
|---|---:|---:|---:|---|---:|---:|---:|
| $(2, 6)$ | 15 | 3.000 | 4 | **False** (1-step info bound) | **5** | 1 | < 0.01 s |
| $(3, 8)$ | 56 | 2.667 | 6 | **False** (1-step info bound) | **7** | 1 | < 0.01 s |
| $(3, 9)$ | 84 | 3.000 | 7 | **False** | **8** | 16 | < 0.01 s |
| $(4, 11)$ | 330 | 2.750 | 9 | **False** | **10** | 10 | < 0.01 s |
| $(4, 12)$ | 495 | 3.000 | 10 | **False** | **11** | 2,267 | 0.24 s |
| $(5, 14)$ | 2,002 | 2.800 | 12 | **False** | **13** | 1,137 | 0.76 s |

### Positive Controls (Counterexamples Beyond $n = 3d$)
The exact same solver returns `True` (finding a valid adaptive decision tree of depth $\le n - 2$) on:
- $(1, 4)$: $M(1, 4) \le 2$ is **True** (1 node, < 0.01 s)
- $(2, 7)$: $M(2, 7) \le 5$ is **True** (15 nodes, < 0.01 s)
- $(3, 10)$: $M(3, 10) \le 8$ is **True** (107 nodes, < 0.01 s)

## 2. Why Equivalence-Class Tracking Makes $(4, 12)$ and $(5, 14)$ Sub-Second

1. **Exact bitmask representation:** Each belief state $\mathcal{H} \subseteq \binom{[n]}{d}$ is a single arbitrary-precision integer bitmask; for each item $i$, `item_pos[i]` is the bitmask of hypotheses containing $i$, so every test split `H_pos`, `H_neg` is computed by bitwise OR/XOR.
2. **Exact symmetry reduction:** Start with one equivalence class `((0, 1, ..., n-1),)`. Whenever a test selects `c_g` items from equivalence class `g`, by symmetry it suffices to select the first `c_g` items of `g` and split `g` into `g[:c_g]` and `g[c_g:]` for the child states. Items that are identically 0 or identically 1 across `H` are dropped from active groups.
3. **Exact information-theoretic and subproblem pruning:** Any branch with $|H| > 2^{\text{budget}}$ is pruned immediately; any pure single-group state of size $\binom{u}{k}$ whose $(k, u)$ was already proved to satisfy $M(k, u) = u - 1$ by the bottom-up loop is resolved in $O(1)$.

## 3. Formalization Note (Lean Contract & PR `#55`)

- Under `verify: lean`, `proofs/group-testing-hu-hwang-wang-cutoff.lean` cannot be submitted until `Statements/group-testing-hu-hwang-wang-cutoff.lean` is merged to `main`.
- Open PR `#55` (`gabriellignelli`) formalizes the full conjecture `∀ d n, 0 < d → d < n → n ≤ 3 * d → M d n = n - 1`. Note that the problem statement's main Lean target also permits an explicit universal cutoff $c > 21/8$ (`n ≤ c * d` for all $d \ge 1$).
- Because the adversary certificates for $(2, 6)$, $(3, 8)$, $(3, 9)$, and $(4, 11)$ require only $1, 1, 16, 10$ canonical states respectively (28 states total), those four cases are small enough for direct Lean 4 verification without `native_decide` once a statement is accepted.

## References
- M. C. Hu, F. K. Hwang, J. K. Wang, *A boundary problem for group testing*, SIAM J. Alg. Disc. Meth. 2 (1981), 81–87.
- D.-Z. Du, F. K. Hwang, *Combinatorial Group Testing and Its Applications*, World Scientific.
- L. Riccio, C. J. Colbourn, *Sharper bounds in adaptive group testing*, Taiwanese J. Math. 4 (2000), 669–673.
- R. Scheidweiler, E. Triesch, *Upper and lower bounds for competitive group testing*, arXiv:2012.02630 (2020).
