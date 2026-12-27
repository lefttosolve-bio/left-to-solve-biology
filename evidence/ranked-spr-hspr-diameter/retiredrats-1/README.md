# The ranked SPR diameter on fourteen leaves is 20

For **RSPR**, allowing both fixed-rank subtree moves and rank swaps, the diameter on 14 labelled leaves is **20**. This is the quantity in `claim.json`. A displayed pair attains 20 even with swaps. Its fixed-rank HSPR distance is also 20. The program gives a standalone upper bound for RSPR, so it does not depend on any earlier computational result being accepted.

The interval is also the exact HSPR distance of the two printed trees, a counterexample of the kind requested by the verification contract. The program first runs three cross-checks or extensions. These give the two small diameter sequences through seven leaves, the eccentricities of the ranked caterpillar through nineteen leaves and an additional pair at distance 31 on twenty leaves. Each is checked separately. None is needed as an assumption in the fourteen-leaf proof.

The proposed formula in [the problem](https://lefttosolve.com/biology/p/ranked-spr-hspr-diameter) gives 18 here. Smaller counterexamples were already known. The contribution is an exact finite diameter in the version allowing rank swaps. The true diameter for general n remains open.

## Reproduction

Run `python3 -I run.py` with Python 3.12 and NumPy. Assertions must be enabled. All trees, paths, tables and auxiliary orders are generated or specified in this file. There are no random choices, external data or numerical tolerances. The last line is `{"interval": ["20", "20"]}`.

## Scope and prior work

The definitions, move characterization and ordered shortest-path results are from [Collienne, Whidden and Gavryushkin, *Ranked Subtree Prune and Regraft*, Theorems 2, 8 and 10](https://doi.org/10.1007/s11538-023-01244-2).

The following comparisons concern earlier public research contributions on this problem, including drafts under review. The earlier ten-leaf RSPR upper bound of [t-choudhury, PR 131](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/131) implies the fourteen-leaf upper bound 20 by cherry contraction. The caterpillar construction of [lucasfreund2-cmd, desk 4346](https://github.com/lucasfreund2-cmd/left-to-solve-biology/tree/5136455d2dd10d1a3679279eb22069771c74a564/evidence/ranked-spr-hspr-diameter/lucasfreund2-cmd-2) gives a lower bound 19 since K(7)=19 and the paper's Corollary 6 applies. This leaves the two possibilities 19 and 20. [Woud420, PR 296](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/296) reported fixed-rank HSPR diameter 20 here. [TheBeems, PR 232](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/232) measured RSPR distance 16 for that particular witness. An upper bound for HSPR transfers to RSPR, but a fixed-rank lower bound may fail after rank swaps.

The upper calculation uses the contraction methods of PRs 131 and 296. The pair search builds on the [ascent score of woud420, PR 298](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/298), the [rank-prefix search of woud420, desk 2442](https://github.com/woud420/left-to-solve-biology/tree/dbeaa5c434a97529291971f9ee00d872343cae5b/evidence/ranked-spr-hspr-diameter/woud420-6), and the active-root symmetry in PR 232. The fourteen-leaf witness, the computation using hundreds of packed score bounds, and this implementation are new to this contribution.

[PR 1355](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1355) concerns HSPR at eight leaves. It provides an independent point of comparison at a different size. The claims here do not assume an unreviewed PR as a theorem.

## Codes, paths and the extremal pair

The root has code 1. Internal vertex v has rank n−v. Leaves have codes n through 2n−1 and rank zero. A tree is its parent array p on codes 2 through 2n−1. Each parent is an internal vertex of smaller code and each internal vertex has exactly two children. These constraints imply connectivity and acyclicity because repeatedly taking a parent must reach code 1.

At an HSPR move (v,x,y) require x,y>v and p[x]=v>p[y]. Promote x to the old parent h of v. Insert v on the edge to y, whose old parent is k. The simultaneous replacements are

    p[x], p[v], p[y] = h, k, v.

This is Theorem 2, with the sibling of x as the pruned subtree. A rank swap exchanges consecutive internal codes v−1 and v everywhere, on the child and parent sides alike, exactly when p[v] differs from v−1. Both moves are reversible.

For n=14 the parent arrays on vertices 2 through 27 are

    P = 1 2 2 3 5 6 7 8 8 5 11 12 7 13 6 13 4 4 10 1 3 10 9 9 11 12
    Q = 1 1 3 4 4 2 3 5 9 5 11 6 2 6 7 7 8 8 9 10 10 11 12 12 13 13

The program checks both arrays, then legally executes the 20 horizontal moves in `UPPER` and checks equality with Q. This proves that the pair has HSPR distance at most 20.

## A global RSPR upper bound

A bottom cherry is the pair of leaves at the youngest internal vertex. Two bottom cherries can be made identical in at most two HSPR moves at this vertex. Contract the identical cherries to the same leaf. Every move on the contracted trees lifts by expanding this leaf back to the cherry and shifting the older ranks by one. This includes rank swaps, since adjacency of the older vertices is unchanged. Thus the diameter at n is at most the diameter at n−1 plus two. It suffices to show the ten-leaf RSPR diameter is at most 12.

### Seven leaves

The program expands both types of move from one tree and gets 56,700 different labelled trees. This is the entire graph by the product of binomial(i,2) for i=2,…,7, counting chronological bottom-up merges. The HSPR degree is 30, with one additional edge per legal swap. The program verifies degrees and absence of repeated neighbours. A simultaneous leaf permutation puts each source into the form with sorted leaf parents. There are 61 such sources. One bit per source gives all-source reachability from these representatives in seven rounds of adjacency expansion including the previous layer. A 64-bit word suffices, and every vertex index fits in 32 signed bits.

For each pair, store the two internal parent lists A and B and the sorted multiset M of leaf records (source parent, target parent). This identifies exactly the orbits of pairs under simultaneous leaf permutations. The program tests agreement on every repeated key and obtains 821,904 distinct keys. The seven-leaf diameter is at most 7. By contraction an upper bound at all larger sizes is U(n)=2n−7.

### Lifting potential extremes

A pair at U(n) must have disjoint bottom cherries. Otherwise a contraction costs at most one and improves U(n). With disjoint cherries **each** two-move alignment must contract to a pair at U(n−1).

For increasing n, call the new youngest code r=n−1 and write h,z for its parents on the two sides. The records of the four special leaves are (r,a), (r,c), (b,r), (d,r). Promote the first two in that order and graft at the last two in that order. The contracted records in their place are (h,a), (b,c), (d,z). Permuting each list independently gives four ordinary contractions. The program inverts this rule on every triple of distinct leaf positions in each retained smaller key. It chooses a≤c and d≤b, which selects a mandatory order, and checks all four contractions. Equal record values are permitted at distinct positions. This gives a superset, with the following counts of ordered keys.

| Leaves | 7 | 8 | 9 | 10 |
|---|---:|---:|---:|---:|
| Potential extremes | 938 | 1,954 | 2,442 | 1,656 |

### Short routes for the residual keys

The recursive test accepts a bound only after finding a route within it. It may end at the exact seven-leaf table or the proven U(n). The following operations reduce the remaining budget by their stated cost.

* Identical cherries contract without cost, replacing their two records with (h,z).
* With one common leaf the three records are (r,r), (r,a), (b,r). The one-move alignment leaves (h,a), (b,z). Alternatively, promote the common leaf, then the unshared one, grafting at the missing target child at each step. Two moves leave (h,z), (b,a).
* For disjoint cherries use the ordinary two-move alignments. A three-move option takes an unaffected leaf (u,w), grafts at this leaf first and then at the two target children. Promote the two old children and then the spare. This leaves (h,a), (u,c), (b,w), (d,z).
* A legal rank swap at either endpoint costs one. The other endpoint is unaltered. The recursive route concatenates with the swap or its inverse.

With one optional swap before ending the recursion only eight ten-leaf keys still lack a route costing at most 12. Allowing two optional swaps covers all eight. Therefore the global RSPR upper bound on 14 leaves is 12+2·4=20.

## Excluding lengths through 19 for P and Q

By Theorem 10 some shortest RSPR path from P to Q first performs all its rank swaps. The HSPR suffix can be chosen in nondecreasing move rank by Theorem 8. These statements apply to the same rooted binary, distinctly ranked trees with labelled rank-zero leaves as here. The program uses the two theorems in that order. It considers all swap prefixes up to minimum cost for their resulting rankings, followed by horizontal phases v=13,12,…,2, including arbitrary repeated moves and empty phases.

Breadth-first search of internal rankings of P uses the list of original vertices in order from root to youngest. Consecutive vertices may swap when they are incomparable. Because the list respects ancestry, consecutive comparable vertices must be parent and child. The search reaches 1,232 rankings, of which 1,166 cost at most 19.

### An admissible bound for horizontal moves

For any linear order z of all identifiers let C(a,b) indicate that a precedes b. The score of a tree is the sum of C(child,parent) over its edges. A horizontal move can decrease this score by at most one. In fact the drop is

    B(x,v,h) − B(y,v,k)
    B(a,b,c) = C(a,b) + C(b,c) − C(a,c).

Each bracket is zero or one by transitivity. The resulting gap lower bound is used only on the horizontal suffix.

When phase v begins, every younger vertex has its final children. Later moves cannot change them, because a move at code at most v changes parents only on edges with parent code at most v. Keep the current internal parents for codes 2 through v. The v+1 exposed subtrees below this cut can be identified by their roots. For each record (u,t) of an exposed root, its current parent is u and its final parent t. For any order on the internal vertices, place each exposed root immediately after its target parent, breaking ties arbitrarily. This contributes C(t,u) to the gap. All deeper edges cancel. Therefore a valid lower bound is

    sum over x=2..v of [C(x,p[x])−C(x,Q[x])]
       + sum over exposed records (u,t) of C(t,u).

The subset dynamic program proposes orders on codes 1 through 13, placing 1 first. A directed weight a→b contributes when a precedes b. Internal vertices contribute weights +1 to their current parent and −1 to their target parent. Exposed pairs add t→u with weight 1. Each step chooses the first remaining vertex and adds its outgoing weights to the remaining set. Any returned order gives a valid bound, even without optimality. All proposed orders are checked as permutations and their scores are evaluated independently. All but 35 rankings are excluded immediately. For the remaining search the program takes up to 32 maximizing orders per surviving start, yielding 589 distinct orders in total.

### Packed integer checks

Each order has seven bits in one Python integer, with radix 128. The stored field is the gap plus v−1, adding one for each internal edge to avoid negative contributions. At most 2(v−1)+(v+1)=3v−1≤38 fits in each field. To test remaining cost c, add 63−c−(v−1) to each field. The bit with mask value 64 in a field is set exactly when its gap exceeds c. Each result lies between 0 and 101. No carry can enter another field. Removing an existing contribution cannot borrow. Every initial field for the 35 starts is also compared to its scalar score. In the auxiliary order optimization all directed contributions come from at most 38 signed unit terms, within the signed 8-bit range. The actual pruning uses Python integer arithmetic.

### Completeness of the state search

Two states with the same retained internal parents and the same sorted multiset of exposed records have equivalent futures. Match the exposed roots by equal records. They are all strictly below the remaining pivots, and their children are fixed. This bijection preserves every allowed move, free phase advance and goal test, even for unequal subtree sizes. Equal records therefore need only one representative for each choice in a move.

At a fixed phase v, every move promotes one of the two records with current parent v and grafts at any record with current parent below v in numerical code. The search also advances freely exactly when the two records (v,v) are both present. It removes them and inserts (p[v],Q[v]). Paid moves remain available after a match. States are processed by increasing total cost at each phase, so the first visit has the largest remaining budget. Each horizontal move consumes one, and the next phase receives all valid advances. At code 4 no reachable state can advance.

| Phase code | 13 | 12 | 11 | 10 | 9 | 8 | 7 | 6 | 5 | 4 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| States passing bounds | 631222 | 181265 | 26183 | 10368 | 3126 | 379 | 124 | 20 | 4 | 2 |
| Legal advances | 54294 | 14140 | 2936 | 1380 | 319 | 56 | 28 | 4 | 2 | 0 |

Any affordable completion would advance through every phase, so this proves RSPR distance at least 20. Together with the horizontal path, both pair distances equal 20. Together with the ten-leaf bound, the RSPR diameter is 20.

## Small graph checks

The function `small_census` uses separate generators for HSPR and RSPR. The table below gives the diameter from a joint breadth-first search from all source shapes. It is only in the HSPR column that the proposed formula holds throughout this range.

| Leaves | Labelled trees | HSPR diameter | RSPR diameter |
|---|---:|---:|---:|
| 2 | 1 | 0 | 0 |
| 3 | 3 | 1 | 1 |
| 4 | 18 | 3 | 2 |
| 5 | 180 | 4 | 4 |
| 6 | 2,700 | 6 | 5 |
| 7 | 56,700 | 7 | 7 |

As a separate development check I compared both generators with the C functions of [rankedSPR](https://github.com/lenacoll/rankedSPR/tree/aa3ee827fd319b350fbf4b0f27f7f7e06c3757d7), using the [pinned treeOclock revision](https://github.com/bioDS/treeOclock/tree/9610046ef9ce43c253879aa978b542547d512b4a). Every one-step neighbourhood matched on every labelled tree in the table. At seven leaves these give 1,701,000 and 1,820,070 directed edges, respectively. The twenty moves of the fourteen-leaf path were also accepted. The external C check is independent of the sandbox computation, which imports no such code.

## Extension 1. Eccentricity of a ranked caterpillar through 19 leaves

A ranked caterpillar has all internal vertices on one chain. The exact maximum distance from this fixed shape to any ranked tree on 19 leaves is **29** in each of HSPR and RSPR. The program also gives a labelled pair at distance 29, exceeding the proposed diameter formula 25. Earlier work already refuted that formula. This contribution bounds a whole class of endpoints. It leaves the unrestricted diameter open.

The function `check_caterpillars` uses Python integers.

| Leaves | 2 | 3 | 4 | 5 | 6 | 7 | 8 | 9 | 10 | 11 | 12 | 13 | 14 | 15 | 16 | 17 | 18 | 19 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| Maximum | 0 | 1 | 2 | 4 | 5 | 7 | 9 | 10 | 12 | 14 | 16 | 17 | 19 | 21 | 23 | 25 | 27 | 29 |

For example, reaching distance 18 on 13 leaves requires branching at both endpoints. A fixed caterpillar has maximum 17.

### Representation and graph

Internal code v has rank n−v. Code 1 denotes the root. Codes n through 2n−1 are leaves. Every vertex other than the root has a parent with a smaller internal code. Every internal vertex has two children. Leaf labels may be permuted simultaneously without changing the distance. This allows the fixed source parent array to have the chain 1,2,…,n−2 as parents of vertices 2 through n−1, followed by 1,2,…,n−1,n−1 as leaf parents.

An HSPR move at v promotes its child x to its own parent, then inserts v on the incoming edge of a vertex y below v whose parent is above v. In parent notation, replace p[x], p[v], p[y] by the old p[v], p[y], v. Require x,y>v and p[x]=v>p[y]. The other child of v stays attached. These are exactly the nontrivial moves of [Collienne, Whidden and Gavryushkin, Theorem 2](https://doi.org/10.1007/s11538-023-01244-2). Their Corollary 6 gives equality of HSPR and RSPR distances when a caterpillar is an endpoint. Indeed, the rank swaps may be placed first and a caterpillar allows none. All computational searches here use only HSPR.

For each size 2 through 7, breadth-first search from the fixed source visits every labelled target. The degree check is (n−1)(n−2). The expected vertex count is the product of binomial(i,2) for i from 2 through n, by choosing merges successively. At seven leaves there are 56,700 labelled targets. Two targets have the same joint key when they have the same internal parent list and the multiset of pairs of leaf parents is the same. This is exactly equality up to a leaf permutation preserving the source. The program checks that all scores assigned to one key agree.

### Excluding long paths by inverse cherry alignments

Write E(n) for this eccentricity and B(n)=2n−8. The bottom cherry has code r=n−1. Two such cherries can always be aligned in at most two moves, then contracted to a single leaf. This preserves the source chain and decreases n by one. Any path between the contracted trees lifts by expanding that leaf and raising internal ranks by one. Thus E(n)≤E(n−1)+2. Since E(7)=7, we have E(n)≤B(n)+1 for n≥7.

Retain a superset of the keys with distance at least B(n) and flag those that might reach B(n)+1. At the next size an identical bottom cherry cannot occur in a retained key, since its free contraction saves two. A shared leaf requires a flagged predecessor, since alignment costs one. Disjoint cherries require all four ordinary predecessor keys. Internal parents of the two cherries are h=n−2 in the source and z in the target. Other surviving internal codes stay fixed.

* With one shared leaf the special records are (r,a), (b,r), (r,r). Ordinary contraction produces (h,a), (b,z). Promoting the shared leaf first and then the old unshared one, each time grafting the missing target child, costs two and yields (h,z), (b,a).
* With disjoint cherries take records (r,a), (r,c), (b,r), (d,r). Promote the two original children and graft the two target children in the listed orders. This gives (h,a), (b,c), (d,z). Permuting each list independently gives four possible contractions. With an additional unaffected leaf (u,w) one can graft it first, then graft the two target children. Promote the two original children and then this spare leaf. This costs three and yields (h,a), (u,c), (b,w), (d,z).

The program inverts ordinary contractions on every possible pair or triple of distinct record positions with the required source parent h. The restrictions a≤c and d≤b select one of the four mandatory orders. Repeated values are allowed. Both the shared and disjoint constructions include every possible extension. A disjoint key can be flagged only when all four contractions were flagged.

The additional recursive test removes a key only after establishing an upper path bound. It tries the listed ordinary and spare-leaf alignments, ending at a known bound or at the exact seven-leaf table. It can skip detours on low remaining budgets. Skipping such tests can only retain extra keys. No distance lower bound is inferred from search failure.

| n | Before route tests | Retained | Flagged |
|---|---:|---:|---:|
| 7 | 31,500 | 6,128 | 77 |
| 8 | 21,899 | 14,409 | 3 |
| 9 | 17,932 | 10,646 | 0 |
| 10 | 5,551 | 3,658 | 0 |
| 11 | 1,071 | 611 | 0 |
| 12 | 76 | 39 | 0 |
| 13 | 0 | 0 | 0 |

Zero flags at 9 imply E(n)≤2n−8 from 9 onward. Zero retained keys at 13 imply E(n)≤2n−9 from 13 onward.

### Attainment and credit

For every n from 8 through 19, the program prints the target parents starting at vertex 2 and an order of all vertices. It verifies the parent constraints, slot counts, order and score. In an order let C(x,y) be 1 if x precedes y and 0 otherwise. Sum C(child,parent) over the tree. An HSPR move decreases this sum by

    B(x,v,h) − B(y,v,k)
    B(a,b,c) = C(a,b) + C(b,c) − C(a,c)

where h and k are the old parents of v and y. Transitivity gives B in {0,1}, so each move decreases the score by at most one. The printed score gaps attain the upper bounds. The vertex order used here is independent of biological rank. Its construction is only a witness generator. All lower certificates can be checked directly from the printed arrays.

The contraction methods adapt [woud420, PR 296](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/296). The ascent bound comes from [woud420, PR 298](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/298). The witnesses use the [ordered internal tree construction of lucasfreund2-cmd, desk 4346](https://github.com/lucasfreund2-cmd/left-to-solve-biology/tree/5136455d2dd10d1a3679279eb22069771c74a564/evidence/ranked-spr-hspr-diameter/lucasfreund2-cmd-2). That construction limits what a single score can show. The inverse search here establishes an upper bound on the distances themselves.

## Extension 2. A twenty-leaf pair at distance 31 in both HSPR and RSPR

This additional pair has the same exact distance in HSPR and RSPR. The conjectured formula gives 27 here. Earlier counterexamples exist. The aim is to attain 31 even with rank swaps on 20 leaves. This standalone calculation does not use any global diameter upper bound.

In `check_twenty` all auxiliary orders are embedded. They are checked as permutations and by their integer scores. No claim of order optimality is needed.

The root code is 1. Internal code v has rank 20−v. Leaf codes are 20 through 39. The parents for codes 2 through 39 are

    P = 1 2 3 4 5 6 7 8 9 10 11 12 13 14 15 16 17 5 1 2 3 4 6 7 8 9 10 11 12 13 14 15 16 17 18 18 19 19
    Q = 1 1 2 2 3 3 4 4 5 5 6 6 7 8 8 9 10 12 16 19 15 18 14 15 17 18 11 19 13 14 7 16 17 9 10 11 12 13

### Moves and upper path

An HSPR move (v,x,y) requires x,y>v and p[x]=v>p[y]. It replaces p[x],p[v],p[y] simultaneously by the old p[v],p[y],v. A rank swap exchanges consecutive codes v−1 and v everywhere, when p[v] differs from v−1. The program validates the input parents and slot counts, then constructs and prints a path of 31 horizontal moves. It enumerates orders of promoting the old unshared children and grafting the two missing children, omitting a move for each already shared child. Every transition preserves a valid ranked tree.

### Why every RSPR path needs at least 31 moves

By [Collienne, Whidden and Gavryushkin, Theorems 2, 10 and 8](https://doi.org/10.1007/s11538-023-01244-2), there is a shortest RSPR path with all rank swaps first, then a horizontal suffix with nondecreasing biological move ranks. Breadth-first search enumerates all reachable starting rankings of P by simultaneous renaming of the parent and child codes. The original internal code 19 is the only one off the main chain. It can occupy any of the fourteen positions strictly after its parent 5. Keeping the minimum swap cost per resulting tree preserves all possibilities for an affordable completion.

For each ranking at cost k test the ordered horizontal suffix with budget 30−k. Phase v, for v from 19 down through 2, may use any number of moves at v. All younger vertices already have their correct children, since a move at pivot v or less cannot change the children of any code greater than v. The search can advance freely if and only if both children are correct. It also still generates paid moves in that case.

For an auxiliary order write C(i,j) for the indicator that i precedes j. Sum C(child,parent) over the tree. A horizontal move decreases this score by

    [C(x,v)+C(v,h)−C(x,h)] − [C(y,v)+C(v,l)−C(y,l)],

where h and l are the old parents of v and y. Each bracket is zero or one by transitivity. The score gap is a lower bound on horizontal distance.

At phase v use the supplied order of the internal codes through v. Place every exposed root immediately after its target parent, breaking ties arbitrarily. This yields the bound

    sum over x=2..v of C(x,p[x])−C(x,Q[x])
        + sum over x>v of C(Q[x],p[x]).

Fully resolved edges above code v in numerical notation have equal parent codes and cancel. The program prunes only if some such gap exceeds the remaining budget, or a fully labelled parent array and phase were already seen with at least that budget. It explores every other move.

The certificate lists auxiliary orders by their positions on identifiers 1 through 19, encoded with digits 0 through j in base twenty. The header of each block gives the starting swap count, the common score gap and the number of orders. All these values are verified. The counts of visits surviving bounds and cache checks, by k from 0 through 13, are

    0 131 332 433 510 699 883 1 0 0 0 0 0 0.

No target is reached. Thus the RSPR distance is at least 31. The exhibited horizontal path proves the same exact value in both metrics.

### Construction and credit

The score comes from [woud420, PR 298](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/298), with the ordered ranking-prefix idea of [woud420, desk 2442](https://github.com/woud420/left-to-solve-biology/tree/dbeaa5c434a97529291971f9ee00d872343cae5b/evidence/ranked-spr-hspr-diameter/woud420-6). The starting point was the 19-leaf caterpillar family from [lucasfreund2-cmd, desk 4346](https://github.com/lucasfreund2-cmd/left-to-solve-biology/tree/5136455d2dd10d1a3679279eb22069771c74a564/evidence/ranked-spr-hspr-diameter/lucasfreund2-cmd-2). Insert code 19 between internal order entries 12 and 2 with parents 5 and 12. Replace leaf-parent records (5,12), (2,13), (11,12) by (19,12), (19,13), (2,19), (11,19). This increases the horizontal score gap by two and leaves only fourteen possible initial rankings. [TheBeems, PR 434](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/434) gives the corresponding unrestricted horizontal score capacity.
