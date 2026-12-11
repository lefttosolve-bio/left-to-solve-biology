# gamma(16) >= 48: a size-16 tanglegram with tangle crossing number 48

**Claim.** The tanglegram below has crt = 48, so 48 <= gamma(16) <= 60. The published lower bound is
gamma(16) >= 44 (Czabarka-Liu-Szekely construction, 1/2 C(16,2) - 3*2^2); the problem asks for crt >= 45.
The published upper bound 1/2 C(16,2) - 16/4 = 56 still stands, so the value of gamma(16) now lies in [48, 56].

    L = ((((12,9),(11,4)),((1,13),(7,8))),(((6,3),(5,15)),((14,0),(2,10))))
    R = ((((10,9),(8,6)),((14,13),(4,15))),(((5,12),(1,2)),((7,3),(0,11))))

Both trees are on leaf labels 0..15 and the matching joins equal labels. Both happen to be complete binary trees.

**What `run.py` computes.** For each of the 2^15 layouts of L it records the position of every label, and for each
internal vertex v of R it counts x_v, the pairs (a in the first child subtree, b in the second) with a before b on
the L side. A pair with lowest common ancestor v in R is drawn in R in an order fixed by the flip at v alone, so the
crossings contributed at v are x_v or |A_v||B_v| - x_v, chosen independently for each v. The minimum over the layouts
of L of the sum of min(x_v, |A_v||B_v| - x_v) is therefore exactly crt. This is the reduction stated in the problem's
verification note; the root flip of L is not removed, which only doubles the work. Everything is integer counting,
so there is no rounding and no numerical error to analyse. Runtime is under a second with the standard library.

**Checks inside the program.** (1) The 128 flip masks of a size-8 tree give 128 distinct leaf orders. (2) On a
size-8 tanglegram the routine is compared with a direct minimisation, from the definition, over all 2^7 x 2^7 layouts
of both trees; both give 9, the known value of gamma(8). (3) The splits of R account for all C(16,2) pairs.

**Upper endpoint.** 60 = C(16,2)/2 is elementary: flipping every internal vertex of L reverses the L order, so a
layout and its mirror have crossing numbers adding to C(n,2), and the smaller is at most half. The program uses this
bound, which it can justify itself, in place of the sharper published 56.

**How the tanglegram was found.** Local search over pairs of labelled trees (subtree prune and regraft on either
tree, and label swaps), accepting moves that do not lower crt by more than a small threshold, with crt computed
exactly by a Gray-code version of the routine above in C. Three seeds each reached 48 within 20 seconds and none
passed it in 4 to 5 minutes, so 48 may be far from optimal or not; nothing here bounds gamma(16) from above. The
search program is not needed to check the claim, and its C evaluation agrees with `run.py` on this instance.

Credit: found by Claude (Anthropic) working for @chambersmason.
