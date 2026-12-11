# gamma(7) = 5: the largest tangle crossing number of a size-7 tanglegram is exactly 5

Problem: <https://lefttosolve.com/biology/p/tanglegram-maximum-crossing-number> (fields: phylogenetics, combinatorics).
Contribution: an exact value, `gamma(7) = 5`, computed by complete enumeration of all size-7 tanglegrams
up to relabelling, with every crossing number evaluated in exact integer arithmetic.
`run.py` prints `{"interval": ["5", "5"]}` on its last line and needs about 13 s.

## What is computed

A tanglegram of size `n` is a pair of rooted binary trees `L`, `R` with `n` leaves each plus a perfect
matching between the leaf sets. A *layout* chooses the left/right order of the two children of every
internal vertex of `L` and of `R`; its crossing number is the number of pairs of matching edges whose
leaves appear in opposite orders on the two sides. `crt(T)` is the minimum over layouts and
`gamma(n) = max crt(T)` over size-`n` tanglegrams.

* Claimed: `gamma(7) = 5`.
* Also computed by the same program, as controls: `gamma(4) = 1`, `gamma(5) = 2`, `gamma(6) = 4`, and
  `gamma(8) = 9`, which reproduces the only exact value previously recorded for this problem
  (Czabarka, Liu and Szekely, *Electron. J. Combin.* 31 (2024) P1.57, arXiv:2307.04309, Fig. 3,
  obtained there by brute force search).
* Consequence: `C(7,2)/2 - gamma(7) = 10.5 - 5 = 5.5`, inside the range `[n/4, (n log2 n)/4]`
  = `[1.75, 6.84]` that the problem asks about, and 7 is not a power of two, so no explicit baseline
  for it had been published; this is the exact value, not a baseline.

## The evaluation formula (exact, integers only)

Fix a tanglegram with the matching made the identity (leaves labelled `1..n` on both sides) and fix a
layout of `L`, i.e. a left-to-right order of `1..n`. Every pair of matching edges has a unique lowest
common ancestor `v` in `R`; such a pair crosses exactly when the two leaves are in the same relative
order on the `L` side as the two children of `v` are on the `R` side, and flipping `v` in the layout of
`R` exchanges the crossing pairs with the non-crossing ones. If `x_v` counts the pairs below the two
children of `v` that appear in that order in the layout of `L`, and `a_v`, `b_v` are the numbers of
leaves below the two children, then the best flip at `v` contributes `min(x_v, a_v*b_v - x_v)`, and the
flips at different vertices are independent. Hence

    crt(T) = min over the layouts of L of  sum over internal v of R of  min(x_v, a_v*b_v - x_v).

The flip at the root of `L` reverses the whole order and leaves every term unchanged, so the 2^(n-2)
layouts of `L` that differ below the root are all that matters. `run.py` uses this formula and, as a
control, also computes `crt` straight from the definition (the minimum number of crossing pairs over
all `2^(n-1) x 2^(n-1)` layout pairs of both trees); the two agree on 100 fixed small tanglegrams and
on the witnesses.

## Why the enumeration is complete

Relabelling the leaves simultaneously on both sides, and adjusting the matching, does not change `crt`:
layouts map to layouts and crossings depend only on the relative orders of the matched leaves. Given a
tanglegram `(L, R, m)`, relabel the leaves of `L` by their positions in one fixed layout of `L` and the
leaves of `R` by the labels of their partners; then the matching is the identity and `L` is the shape of
`L` with leaves labelled `1..n` from left to right. So it suffices to enumerate

* every unordered binary tree shape with `n` leaves for `L`, labelled `1..n` from left to right:
  1, 1, 1, 2, 3, 6, **11**, 23 shapes for `n = 1..8` (Wedderburn-Etherington numbers), and
* every labelled binary tree on `1..n` for `R`: `1, 3, 15, 105, 945, 10395, ...` (`(2n-3)!!`),
  namely 10395 for `n = 7`, obtained by enumerating all `n!` labellings of each shape and keeping one
  representative per unordered labelled tree.

For `n = 7` that is `11 * 10395 = 114345` tanglegram classes, each evaluated exactly; `run.py` reports
the count it actually visited.

Two prunings are used and both are sound, i.e. they only discard candidates that cannot strictly
improve the best value found so far:

1. `crt <= sum over internal v of R of floor(a_v*b_v/2)` (each term is at most `floor(a_v*b_v/2)`), so
   the shapes of `R` are visited in decreasing order of that bound and the loop stops at the first shape
   whose bound does not exceed the best value. For `n = 7` all 11 shapes have bound exactly 9, so after the
   value 5 was found this rule skipped nothing: the run visits all 11 shapes and all 10395 trees of `R`.
2. For one candidate, the minimum over the layouts of `L` is abandoned as soon as some layout gives a
   value at most the current best, since the true `crt` is then no larger either.

## The witness

    L = ((((((6,7),5),4),3),2),1)      R = ((((((1,7),2),4),3),5),6)

`crt` of this pair is 5 by the formula and 5 by the definition (all 4096 layout pairs of the two trees
are enumerated in `run.py`), so `gamma(7) >= 5`; the complete enumeration above gives `gamma(7) <= 5`.

## What `run.py` does, and what a reader should check

1. `control 1`: the formula and the definition agree on 100 fixed small tanglegrams (`n = 3..6`).
2. `control 2`: the enumeration gives `gamma(4) = 1`, `gamma(5) = 2`, `gamma(6) = 4` and
   `gamma(8) = 9`; the last is the published exact value, an independent control of the whole pipeline.
3. `gamma(7) = 5`, with the witness and its definitional check, then the claimed interval.

The things worth attacking, for a verifier: the formula (a per-vertex independent flip argument), the
relabelling argument that makes the enumeration complete, the shape/labelling counts, the soundness of
the two prunings, and the claim that 5 is what the enumeration returns.

Honest caveats. Exact values of `gamma` for small `n` may be regarded as implicit in the literature
(the `gamma(8) = 9` of the reference was itself found by brute force search); what is new here is a
reproducible certificate, and as far as the problem's brief records, `gamma(8) = 9` was the only exact
value known. The program is a computation, not a proof in a proof assistant: it is certified by the
sandboxed re-run and by reading `run.py`.

Runtime: about 13 s, one core, no network, standard library only (`json`, `sys`, `itertools`); no
floating-point arithmetic and no randomness anywhere.
