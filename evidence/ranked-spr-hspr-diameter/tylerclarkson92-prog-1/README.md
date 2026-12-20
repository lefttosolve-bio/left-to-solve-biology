# Shared-leaf extensions of a ranked pair on 15 leaves

The interval [23,23] gives the exact HSPR distance of the first pair (i,j)=(0,1) and the maximum in this family. The proposed formula gives 21. This does not raise the reported lower bound 23 or decide between 23 and 24 for the unrestricted diameter.

I used woud420 PR #296 (woud420-5) for the two 15-leaf trees, a path and two score orders. TheBeems PR #232 and mettavector notes #14725 and #14730 concern disjoint lowest cherries. Here add a new common leaf 15 beside source leaf i and target leaf j at new rank one. Use all 210 distinct-index choices on the original labels 0 through 14. The two internal parent arrays and multiset of joint leaf parents characterize ordered pairs up to simultaneous leaf relabelling. Equal keys allow a label bijection within each record type. The 95 classes split into 51 at distance 23 and 44 at 22, accounting for 108 and 102 index choices respectively.

Run python -I run.py with Python 3.12. Each row gives the index choices, representative cluster bitmasks in hex by increasing rank, and a shortest labelled path. Internal ids start at n in rank order. Move (r,a,c) promotes child a of r to h=p(r), carrying its sibling to the edge above c with c<r<k=p(c). New parents of a,r,c are h,k,r. The program replays all paths. One alignment move followed by the lifted 15-leaf path always suffices in 23.

## Excluding shorter paths

For rooted binary trees with the same labelled leaves and distinct increasing internal ranks, use Theorem 8 and Corollary 4 of Collienne, Whidden and Gavryushkin (doi 10.1007/s11538-023-01244-2). Some shortest path has nondecreasing ranks, and a matching prefix stays fixed on a shortest suffix. Work at the first differing rank until it matches. Carrying the same child twice consecutively collapses to a direct graft or a return, so the carried child must next be promoted if this rank continues. Try both initial promotions and all legal grafts. The current tree and chosen promotion determine the rank, the other child and every possible continuation. A visit with at least as much budget dominates.

In each auxiliary order score a tree by its ascending edges. A move drops the score by at most one since B(x,r,h)=[x<r]+[r<h]-[x<h] is zero or one and the drop is B(a,r,h)-B(c,r,k). Hold the order of ids at or above r fixed, placing each active lower id just after its target parent. Its gap contribution for current and target parents s,t is W[s][t]=[t<s]. Matched inactive edges cancel. For each order track slack equal to remaining moves minus this score gap.

The slack cost of a move separates into
    1-W[r][q[a]]+W[h][q[a]]-W[h][r]
    W[r][q[c]]-W[k][q[c]]+W[k][r]
where q is the target. Both are nonnegative by transitivity. Prepay the first line when the promotion is chosen. When advancing past r replace its internal score difference by its active contribution. Abandon negative slack. Each of 28 orders occupies one byte offset by 128. Gaps lie in [-30,30], budgets in [0,22] and each partial change has magnitude at most three, so no carry or borrow crosses lanes. All computations are exact.
