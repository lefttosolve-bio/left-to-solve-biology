# A lower bound of 222/625 for the random RNA matching constant

For independent uniform letters A, C, G, U, the limiting expected maximum number of pairs per position satisfies **0.3552 ≤ β ≤ 1/2**. The lower bound improves the 71/200 in #638 by 1/5000. The upper endpoint follows from disjointness and is included only to state an enclosure.

## Attribution and changes

This adapts **@mrcoven94's [#638](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/638)**. The implementation, stopped-fold construction, two-ended Bellman argument, tests and original proof are theirs, building on the contributors credited in the [pinned derivation](https://github.com/lefttosolve-bio/left-to-solve-biology/blob/cec8ffbceee3800a49b76c141cc02e74295cae07/evidence/random-rna-max-base-pairs-constant/mrcoven94-7/README.md). The module header retains that provenance. The option to save four letters already appears in **@mrcoven94's [#333](https://github.com/lefttosolve-bio/left-to-solve-biology/blob/cd82068c7352babbf06f5ce3b7b6661d3d96f7d9/evidence/random-rna-max-base-pairs-constant/mrcoven94-1/README.md#L62)**.

The contribution here is the stronger numerical certificate. Relative to #638, the price per consumed position rises from 1775 to 1776 at scale 5000. The final length-16 stage uses nine passes instead of three. Both the vectorized sweep and its scalar comparison allow up to four saved letters. The search allows 38 final sweeps, though sweep 14 sufficed. All price-dependent tables are regenerated. With four saved letters and only six length-16 passes the minimum was still −1 after 38 sweeps. This comparison does not imply that four saved letters are necessary.

## Why the modified policy is legal

Pairs are AU, CG or GU in either direction, at distance at least four, without shared endpoints or crossings. A matching on the remaining list respects distances in the original word since deleting positions only shortens distances. Removing a fully folded contiguous block allows a later arc to surround it. Pairing the extremes encloses the continuation.

The local table J starts with exact short folds and may read until at least five letters are consumed. Each extension uses only earlier valid policies, a direct fold of an interior block, or an average over the next letter. All reads are consumed or retained. In particular, when a suffix is folded before the saved prefix resumes, its stopping rule leaves independent uniform unread letters.

At a decision the acting side has length a = 7 or 8. Saving c = 4 leaves three or four known letters, within J's domain. Its stopped fold consumes at least five, creating a gap. The returning layer reads up to min(4, a−2−c) fresh letters past the gap, initially one or two. The last saved letter may pair with a compatible one across that gap, discarding intervening free letters. Removing this opener increases the available tail capacity. Such pops nest, and forgetting the gap leaves at most a−2 known letters on that side. The same rules apply after reversal. The code only offers c ≤ min(4,a−3) at smaller widths.

## Certificate and limiting argument

For p pairs and d positions consumed, use reward 5000p−1776d. The reveal side is chosen before observing its letter. The maximum over subsequent actions uses only known letters. Every four-way average rounds down, including negative values. Simultaneously exchanging A with C and G with U preserves all six ordered pairs. Combined with reversal this leaves 4¹³/2 representatives of the two inward words of lengths seven and six.

The full check requires TH ≥ H at every representative. Equivalently, the policy has conditional expected reward plus next potential at least the current potential. To apply it on a finite word, bound the local read count by b₀ = 12 and bᵢ = 61 + 2bᵢ₋₁. Each pass allows two earlier calls, at most 16 new observations and nine groups of at most five reads. Use **33** passes (5 + 4 + 15 + 9). Stop below C = b₃₃ + 100 remaining positions. The reserve covers 13 known positions, one decision read, four batches of at most four returning reads, 13 refill reads and the spacing guard.

Each active turn consumes at least one position. Freeze after stopping and sum the conditional inequalities over n turns. For the optimum Mₙ this yields 5000 E[Mₙ] ≥ 1776(n−C+1) − range(H). Both losses are independent of n. Concatenation gives superadditivity of expected optimal counts, so the limiting ratio exists and is at least 1776/5000.

## Arithmetic and reproduction

Short scores and prices are at most 30000 and 21312 respectively. With potentials in [−20000,18000], subtracting seven prices leaves at least −32432. Gap calculations use signed 32-bit intermediates, with at most four returning moves or nine finishing moves of magnitude below 11000. The existing range checks precede packing and local sums. Averages and final differences widen before addition or subtraction. Assertions must remain enabled.

The repository Docker runner on Linux ARM64 with Python 3.12.16 and NumPy 2.2.6 returned [222/625, 1/2] in 222 seconds. The final minimum was zero over 33,554,432 representatives. The exact comparison and problem target check exited 0. No external data or previous certificate is needed.
