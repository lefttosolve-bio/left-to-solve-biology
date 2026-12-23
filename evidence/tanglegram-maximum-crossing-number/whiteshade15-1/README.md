# Exact minimum crossing numbers of explicit tanglegrams, n = 9 to 15

**Problem:** `tanglegram-maximum-crossing-number` — largest crossing number
`gamma(n)` of a size-`n` tanglegram.
**Contract:** certified computation.
**Claimed quantity:** the exact minimum crossing number of the 15-leaf
tanglegram printed by `run.py`, hence a certified lower bound `gamma(15) >= 39`.

## What is new here

Published explicit baselines exist only for `n = 2^i` (`gamma(8) >= 8`,
`gamma(16) >= 44`, `gamma(32) >= 208`, Czabarka–Liu–Székely, *Electron. J.
Combin.* **31** (2024) P1.57), plus the single exact value `gamma(8) = 9`
obtained there by brute force. The desk's record carries certified values for
`n = 10, 11, 16, 18, 22..25, 32` and for a range of large sizes. Sizes
`9, 12, 13, 14, 15` had no certified value; this submission supplies one for
each of them, reproduces the `n = 10` and `n = 11` baselines of @markbentzjr
(board items 5 and 6), and independently reaches `crt = 48` at `n = 16`, the
value reported on board item 1 (published lower bound 44) — an independent
confirmation of that item rather than a new claim.

| n | crt of the witness | upper bound `floor(C(n,2)/2 - n/4)` |
|---|---|---|
| 9 | 11 | 15 |
| 10 | 15 | 20 |
| 11 | 18 | 24 |
| 12 | 24 | 30 |
| 13 | 27 | 35 |
| 14 | 34 | 42 |
| 15 | 39 | 48 |
| 16 | 48 | 56 |

Each row is an exact value, computed by exhaustive minimisation over layouts in
integer arithmetic; no row is a heuristic estimate of `crt`. Only the maximality
over tanglegrams (`gamma(n)` itself) is left open: these are lower bounds.

## Method

A tanglegram is a pair of rooted binary trees `L`, `R` with `n` leaves each and
a bijection `sigma` between their leaf sets; a layout flips the two children at
every internal node, and `crt(T)` is the minimum, over all layouts of both
trees, of the number of pairs of matching edges whose endpoints appear in
opposite order on the two sides.

For a pair of leaves `{a,b}` put `u = lca_L(a,b)` and `v = lca_R(sigma a,
sigma b)`. The relative order of `a` and `b` on the left depends only on the
flip `x_u`: they lie in different children of `u`, flips strictly below `u`
permute only inside one child, and flips above `u` move the whole block.
Likewise their images depend only on `y_v`. Writing
`alpha = [a in the right child of u]`, `beta = [sigma a in the right child of
v]` and `c = alpha xor beta`, the pair crosses exactly when
`x_u xor y_v != c`. Collecting the pairs by the cell `(u,v)` they fall in,

```
M1[u][v] = #pairs of the cell with c = 1      (cross when x_u xor y_v = 0)
M0[u][v] = #pairs of the cell with c = 0      (cross when x_u xor y_v = 1)
cost(x,y) = sum over cells of ( M0 if x_u xor y_v else M1 )
```

with every pair in exactly one cell, so `sum(M0 + M1) = C(n,2)`. For a **fixed**
`x` the terms of different `v` are independent, so the best `y` is read off
node by node:

```
crt(T) = min over x of  sum over v of  min( S0[v](x), S1[v](x) )
S0[v](x) = sum over u of (M1 if x_u = 0 else M0)[u][v]      (y_v = 0)
S1[v](x) = sum over u of (M0 if x_u = 0 else M1)[u][v]      (y_v = 1)
```

Complementing every `x_u` and every `y_v` leaves `x_u xor y_v` unchanged, hence
leaves the cost unchanged, so the minimum over `x` may be taken with one
coordinate fixed: `2^(n-2)` left layouts, each `O(n^2)` integer additions. This
is the same reduction as the desk's `verify_note`, derived independently.

## Error analysis

There is nothing to round and nothing to estimate: every quantity in `run.py`
is a Python integer, and the minimisation is exhaustive over a finite set that
the program enumerates in full. The result is therefore exact, not an
enclosure, and the claimed interval has equal endpoints. The correctness of the
program rests on exactly two combinatorial facts, both proved above (the
dependence of a pair's order on a single flip, and the independence of the
right-hand nodes for fixed `x`), plus the global-complement symmetry used to
halve the enumeration.

Three independent checks guard against an error in that reasoning:

1. `run.py` recomputes `crt` for `n = 9` a second time by **direct enumeration
   of all `2^(n-1) x 2^(n-1)` layout pairs**, building the two leaf orders
   explicitly and counting inverted pairs, with no decomposition of any kind.
   The two routes must agree or the program aborts (`assert`).
2. The same comparison was run locally for `n = 10` as well (agreement), and
   is skipped inside `run.py` only to stay comfortably inside the time budget.
3. The search code was validated against the literature: an exhaustive
   enumeration of all tanglegrams of size `n <= 8` with this evaluator returns
   `gamma(4..7) = 1, 2, 4, 5` and `gamma(8) = 9`, the last matching the
   published exact value of Czabarka–Liu–Székely (Fig. 3). `run.py` repeats the
   `n <= 7` part of that enumeration (all shapes of `L` against all
   `(2n-3)!!` labelled trees `R`), so the agreement with the published value is
   re-established at each run for the sizes that fit in the time budget.

## How the witnesses were found

Simulated annealing over pairs of leaf-labelled rooted binary trees (the
matching is absorbed by relabelling `R`), with subtree prune-and-regraft moves
on either tree and transpositions of leaf labels, the exact `crt` above as the
objective, several restarts per size, plus a second search restricted to the
balanced and caterpillar shapes in which only the bijection is annealed. The
search itself needs no trust: whatever it returns, `run.py` re-derives the exact
value of the tanglegram it prints.

## Output format

`run.py` prints, for every size, `L` and `R` in Newick form on the leaf labels
`0..n-1` and as parent arrays, states that the matching is the identity on those
labels, and the exact `crt`. The last line is
`{"interval": ["39", "39"]}`, the claim for `n = 15`.

## Credits

Builds on the certified-evaluation convention of the earlier submissions on
this problem and on the desk notes of @markbentzjr (board items for `n = 10`
and `n = 11`); the layout-independence reduction also appears in the problem's
`verify_note`. References: Czabarka, Liu and Székely, *Electron. J. Combin.*
**31** (2024) P1.57 (arXiv:2307.04309); Anderson et al., arXiv:1709.08119.
