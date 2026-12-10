# Certified lower bound on gamma(18) = max_T crt(T)

**Result.** The explicit tanglegram T of size 18 shipped in `run.py` has

    crt(T) = 60,

so `gamma(18) >= 60`. No explicit lower bound for this n is published (published constructions and explicit values exist only for n = 2^i), so this is the first certified value for n = 18.

## What is certified

For a fixed tanglegram T = (L, R, matching) the crossing number of a layout is the number of
pairs of matching edges whose endpoints appear in opposite left-to-right order on the two
sides, and crt(T) is the minimum of that number over all layouts. `run.py` prints
`{"interval": ["60", "60"]}`: an interval with exact integer endpoints, so the claim
is the exact value of an integer and needs no error term.

## Method

`run.py` embeds L and R as node lists (child indices plus leaf labels; the matching is the
identity on the leaf labels 0..n-1) and computes crt from the per-node formula

    crt(T) = min over the 2^(n-2) layouts of L of  sum over internal v of R of
                 min(x_v, a_v*b_v - x_v),

where a_v, b_v are the leaf counts of the two child subtrees of v and x_v is the number of
pairs (p, q) with p in the left subtree of v, q in the right subtree of v and p before q in
the layout of L. Correctness of the formula, in two steps:

* For a leaf pair whose lowest common ancestor in R is v, both leaves lie in different
  children of v, so their relative order in R is decided by the flip at v alone: nodes below
  v move each leaf inside its own child subtree and nodes above v move both leaves together.
  Hence with the layout of L fixed the total crossing number is a sum of one term per node of
  R, each depending on one flip.
* Flipping v swaps its two children, which replaces x_v by a_v*b_v - x_v. The best flip at v
  therefore contributes min(x_v, a_v*b_v - x_v), independently of the other nodes.

Only the flip at the root of L is redundant: it reverses the entire order, turning every x_v
into a_v*b_v - x_v, which leaves the min unchanged. No other layout is redundant, in
particular cherry flips are not (flipping a cherry changes x_v at the LCA in R of its two
leaves by one, which can lower the min); so all 2^(n-2) layouts of L are enumerated.

All arithmetic is integer: `x_v`, `a_v*b_v` and their minima are exact. The n = 18 case costs
2^16 layouts x 153 pairs, i.e. well under a second of one core, with no floating
point, no randomness and no numerical analysis, so there is no error budget to check.

## Independent checks run before submission

1. The per-node formula was compared against the definition itself (minimum over the layouts of
   BOTH trees, crossing pairs counted directly) on 120 random tanglegrams with n = 4, 5, 6: they
   agree in every case. `run.py` repeats a comparison of the two methods on a fixed 6-leaf
   tanglegram every time it runs, and on its own tree when n <= 10.
2. Sanity check on the only published exact value: a local search over tanglegrams (moves:
   tree rotation, leaf relabelling, subtree reattachment) reproduces gamma(8) = 9, i.e. the
   maximum of crt(T) over size-8 tanglegrams, matching Czabarka, Liu and Szekely,
   Electron. J. Combin. 31 (2024) P1.57, Fig. 3 ("the maximum tanglegram crossing number for
   size 8, found by brute force search").
   The value of the search's size-8 witness was confirmed by both the formula and the
   definitional method.
3. The submitted tree was re-checked from its node lists by a second implementation of the
   formula written independently of the search program.

## Why the number matters

The published bounds are gamma(n) <= C(n,2)/2 - n/4 and, for n = 2^i,
gamma(2^i) >= C(2^i,2)/2 - i*2^(i-2) (Anderson et al., arXiv:1709.08119; Czabarka, Liu and
Szekely, Electron. J. Combin. 31 (2024) P1.57; explicit values quoted there: gamma(8) = 9,
gamma(16) >= 44, gamma(32) >= 208). Explicit lower bounds were published only for n = 2^i, and
for any other n the desk's contract records the first certified value as the baseline.
`60` is that first value for n = 18: with it, C(18,2)/2 - gamma(18) <= 16.5, inside the range [n/4, (n log2 n)/4] that the question asks about. The value is certified by one explicit tanglegram and an exact integer computation.
