# A size-22 tanglegram with crossing number 95, so gamma(22) >= 95

**Certified:** the explicit tanglegram T in `run.py` (two rooted binary trees on the leaves 0..21,
left leaf i matched to right leaf i) has tangle crossing number exactly crt(T) = 95. Since
gamma(22) is the maximum of crt over size-22 tanglegrams, **gamma(22) >= 95**.
`claim.json` is the singleton interval [95, 95] for crt(T).

**Previous best for n = 22:** 93, the 22-leaf witness of open PR #135 (RiverMint78), the largest lower bound for n = 22 in any open pull request (PR #271 claims 69; open PR #307 proves the upper bound gamma(22) <= 99 and cites 93 as the best lower witness; no merged result exists for this problem). This example exceeds the previous best by 2.
No published value exists for n = 22 (published explicit baselines are only for n = 2^i, Czabarka, Liu and
Székely, Electron. J. Combin. 31 (2024) P1.57). Their general upper bound gamma(n) <= C(n,2)/2 - n/4 gives
gamma(22) <= 110, so the deficit C(22,2)/2 - crt(T) of this example is 20.5.

**Not certified / not claimed:** that T is optimal, or any upper bound on gamma(22). The search that found T
is heuristic; only the final object is checked, from scratch, by `run.py`.

## The object

```
L = (((17,(19,(15,4))),((18,(16,(9,20))),(10,(3,12)))),((5,((21,2),13)),((14,(11,(6,0))),(8,(7,1)))))
R = (((((9,21),(15,6)),(((3,5),(17,14)),(18,8))),(((19,13),(16,7)),(10,11))),(((4,1),(12,2)),(20,0)))
```

## What run.py computes (exact integer arithmetic, standard library only)

Notation: N = 22, P = C(N,2) = 231 pairs of matching edges. A layout fixes the child order at every
internal vertex; a flip of a vertex reverses the order of its two children. The program parses both Newick
strings and asserts that each is a rooted binary tree whose leaf set is exactly {0,...,N-1}, so the matching
(equal labels) is a perfect matching.

**Method A (gives crt(T) exactly).** Fix the reference layouts given by the Newick strings. For a pair of
labels {a,b} let u, v be its lowest common ancestors in L and R. Flipping u reverses the left order of a and b;
flipping any other vertex of L moves a and b together or not at all, so it does not change their relative
order (likewise on the right). Hence, with signs x_u = -1 for flipped left vertices and y_v = -1 for flipped
right vertices, the pair agrees (does not cross) iff s_ab x_u y_v = +1, where s_ab = +1 if the reference
orders agree. Summing, for every layout

    (non-crossing pairs) - (crossing pairs) = x^T W y,   W[u][v] = sum of s_ab over pairs with lcas (u, v),

so crossings = (P - x^T W y)/2 and crt(T) = (P - M)/2 with M = max over all sign vectors of x^T W y.
This is the signed-matrix formulation of Czabarka, Liu and Székely (arXiv:2307.04309). `run.py` builds W
directly from all P pairs (it asserts that every pair has exactly one lca on each side).

M is computed exactly:

1. *Degree-one elimination.* If a variable z occurs in exactly one nonzero term w z z' of x^T W y, then for any
   values of all other variables, z can be chosen so that w z z' = |w|; so M = |w| + (maximum of the remaining
   form). This is repeated until no such variable exists (for example every cherry of either tree is removed this
   way: a cherry's row or column holds a single pair).
2. *Components.* The remaining nonzero entries form a bipartite graph on rows and columns; the form is a sum
   over its connected components with disjoint variables, so its maximum is the sum of the component maxima.
3. *Enumeration.* In each component, every sign vector on the smaller side is enumerated (Gray code, one sign
   fixed because (x, y) -> (-x, -y) leaves the form unchanged), and each variable of the other side is set to
   the sign of its column sum, which is optimal for that fixed side, giving sum of |column sums|.

This yields M exactly (lower bound crt >= (P-M)/2 because every layout was covered). The program then rebuilds
an attaining layout (signs of the best enumerated vector, column signs, and the eliminated variables in reverse
order), lays out both trees, and **counts the crossings of that layout directly** by comparing positions of all
pairs; it asserts the count equals (P-M)/2 (upper bound crt <= 95 by an explicit layout). For this tanglegram:
M = 41, 512 sign vectors enumerated.

**Method B (independent recomputation).** For a fixed layout of L, a pair's order on the right changes only
with the flip of its right lca v, so the best layout of R costs sum over v of min(c_v, p_v - c_v)
(c_v crossing pairs among the p_v pairs whose right lca is v). A cherry of L holds exactly one pair, and only
the cherry's own flip changes that pair's left order, so the cherry can always be oriented to make that pair
agree, independently of everything else: those pairs are dropped. Flipping every vertex of both trees reverses
both sides and keeps every crossing, so the root of L can be left unflipped. `run.py` enumerates all
16384 flip patterns of the remaining (non-cherry, non-root) vertices of L, and asserts that the minimum equals
the Method A value.

Both methods were also cross-checked against a brute-force count over all layouts of both trees on several
hundred random tanglegrams with up to 8 leaves (not part of run.py).

Run time: about 1.1 s on one core (`python3 -I run.py`). Last line: `{"interval": ["95", "95"]}`.

## How T was found (not part of the certificate)

Simulated annealing in C over triples (L shape, R shape, matching), with moves: exchange the right partners of
two leaves, or a subtree prune-and-regraft in either tree. Every proposed tanglegram was scored by an exact crt
computation using steps 1-3 above (with early abort once the move was known to be rejected). The trees were
reoriented after each accepted move along the optimal layout found, which makes most rejections cheap. The
search used no witness from any other submission.

## References

- É. Czabarka, S. Liu, L. A. Székely, *Tanglegrams with maximum crossing number*, Electron. J. Combin. 31
  (2024) P1.57, arXiv:2307.04309 (signed-matrix formulation, upper bound C(n,2)/2 - n/4).
- K. Anderson et al., arXiv:1709.08119 (asymptotics of gamma(n)).
