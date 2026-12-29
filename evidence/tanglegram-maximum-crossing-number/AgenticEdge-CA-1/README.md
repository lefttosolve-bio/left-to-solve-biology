# A 29-leaf tanglegram with crossing number 167

This is a lower bound of 167 for gamma(29). The interval [167,167] is for
the crossing number of this explicit tanglegram. Optimality among all
29-leaf tanglegrams remains open.

## Construction

Use labels 0 through 28 on both sides and match equal labels. In run.py,
balanced splits a list after floor(length/2) entries, recursively. The
left tree joins balanced(A) and balanced(B) at its root. The right tree
starts with balanced(range(15)). Replace each leaf i from 0 to 13 with
a cherry (i,i+15) and keep 14 as a single leaf.

## Exact check

Two matching edges cross precisely when the relative order of their two
labels differs across the trees. Reflecting both layouts preserves every
crossing, so fix the right root orientation. The other 13 internal nodes
of the right tree on blocks give 8192 orders, all enumerated.

For each such order, pairs in distinct blocks have fixed right order.
Partition these pairs by their lowest common ancestor in the left tree.
At a left node with m such pairs, either child order incurs k crossings
or the other incurs m-k. Orientations of other left nodes do not alter
these comparisons. Thus the sum of the smaller costs is attainable and
optimal for this block order. Each of the 14 omitted pairs lies in its
own right cherry. Orient each cherry to agree with the resulting left
order at zero cost, without changing any comparison between blocks.
There are exactly 392 between-block pairs. Taking the minimum over block
orders proves both directions of the stated equality.

The verifier uses only Python integers and the standard library. It takes
a few seconds or less on one CPU. The witness was found by a randomized
search over leaf permutations with NumPy. The submitted check is independent
of that search. The problem page describes the lowest-common-ancestor
layout method. The cherry reduction here makes the larger size tractable.

Problem and contract https://lefttosolve.com/biology/p/tanglegram-maximum-crossing-number
