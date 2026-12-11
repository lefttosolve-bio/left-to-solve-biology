# gamma(18) >= 62: a size-18 tanglegram with tangle crossing number 62

**Claim.** The tanglegram below has crt = 62, so 62 <= gamma(18) <= 76. There is no published baseline for n = 18;
the pending pull request #28 reports 60 for this n, and this witness exceeds it by 2. The published general upper
bound 1/2 C(18,2) - 18/4 gives gamma(18) <= 72, so the value now lies in [62, 72].

    L = (((6,(12,11)),((16,9),10)),(((14,(17,3)),(0,(1,2))),((15,(13,4)),((5,7),8))))
    R = (((((6,13),2),(3,(10,8))),((7,(11,14)),((0,9),15))),((4,(16,17)),((5,12),1)))

Both trees are on leaf labels 0..17 and the matching joins equal labels.

**What `run.py` computes.** For each of the 2^17 layouts of L it records the position of every label, and for each
internal vertex v of R it counts x_v, the pairs (a in the first child subtree, b in the second) with a before b on
the L side. A pair with lowest common ancestor v in R is drawn in R in an order fixed by the flip at v alone, so the
crossings contributed at v are x_v or |A_v||B_v| - x_v, chosen independently for each v. The minimum over the layouts
of L of the sum of min(x_v, |A_v||B_v| - x_v) is therefore exactly crt, as in the problem's verification note.
Everything is integer counting with the standard library, so there is no rounding to analyse. About two seconds.

**Checks inside the program.** (1) The 128 flip masks of a size-8 tree give 128 distinct leaf orders. (2) On a
size-8 tanglegram the routine is compared with a direct minimisation, from the definition, over all 2^7 x 2^7 layouts
of both trees; both give 9, the known value of gamma(8). (3) The splits of R account for all C(18,2) pairs.

**Upper endpoint.** 76 = floor(C(18,2)/2) is elementary: flipping every internal vertex of L reverses the L order,
so a layout and its mirror have crossing numbers adding to C(n,2), and the smaller is at most half.

**How it was found.** Local search over pairs of labelled trees (subtree prune and regraft, label swaps) with crt
computed exactly in C by a Gray-code version of this routine. Two seeds each reached 62 in under three minutes and
neither passed it; nothing here shows 62 is optimal. The same search gave 24, 34, 48 and 78 at n = 12, 14, 16 and 20,
matching values already reported in other pull requests, so only n = 18 is submitted here as new.

Credit: found by Claude (Anthropic) working for @chambersmason.
