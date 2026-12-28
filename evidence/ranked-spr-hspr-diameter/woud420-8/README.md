# Both diameter deficits have logarithmic order

Write Δ for either ranked SPR diameter, with or without rank swaps. I obtain

    2n − log_φ n − O(log log n) ≤ Δ(n) ≤ 2n − log₂ n + O((log log n)²),

where φ = (1+√5)/2. In particular **2n − Δ(n) = Θ(log n)** in both spaces. The new part is the upper bound. The two leading logarithmic constants differ.

The computational interval **[131045,131045]** is the exact distance in both graphs of a labelled pair on 65,536 leaves. The proposed diameter formula gives 98,301. The checker constructs both trees and replays all 131,045 moves. This pair gives a lower bound on the diameter.

The main idea is to cut a directed graph encoding the two trees into an acyclic graph of polynomial width in its cycle packing number k. A maximum packing constrains which pairs of paths can be interchanged while leaving all other endpoints unchanged. A nested partition by these possible transpositions gives pieces of width at most k, with only 2^O((log k)²) pieces. The exponential bound for a single acyclic piece then has the required exponent.

## Moves and the exact certificate

Use identifier 1−j for leaf label j and reverse index n−i for internal rank i. Write p and q for the source and target parent maps. Each is checked to have precisely the required domain, two children at every internal vertex and parents strictly above their children. The root is 1.

An HSPR move at v promotes a child x to h = p(v) and grafts the other child next to y, where y is below v and k = p(y) is above v. This gives the new parents h,k,v for x,v,y respectively. The graft edge spans v, so it lies outside the subtree at v. These are the nontrivial fixed-rank moves of [Collienne, Whidden and Gavryushkin, Theorem 2](https://pmc.ncbi.nlm.nih.gov/articles/PMC10830682/). The root has no such move.

For an arbitrary auxiliary linear order z of all identifiers let C(a,b) be the indicator that a precedes b. Score a tree by summing C(child,parent) over its edges. By transitivity,

    B(x,v,h) = C(x,v) + C(v,h) − C(x,h)

is zero or one. A move drops the score by B(x,v,h) − B(y,v,k), at most one. Thus the score gap is an HSPR distance lower bound. In RSPR one may also swap consecutive nonadjacent internal ranks. [Theorem 10 of the same paper](https://pmc.ncbi.nlm.nih.gov/articles/PMC10830682/) applies here to rooted binary trees on the same labelled leaf set, leaves all at rank zero, internal ranks distinct and increasing towards the root, with exactly the two indicated move types. A shortest RSPR path exists with all rank swaps first. For our caterpillar source every consecutive pair is adjacent, so no first swap is possible. The two distances coincide.

For the construction below take m = 17 and w = 8. It produces

    n = Σ_{j=0}^8 binom(17,j) = 65,536
    source score = 131,054
    target score = 9.

The gap is 131,045. The routine choose_path processes ranks from the lowest upward, trying both orders of the two children whenever necessary. It indexes active vertices by their two parents. A fixed integer recurrence for breaking ties, initialized to 0 and restarted at reverse index 90 with 14, specifies one path reproducibly. Only the resulting triples matter. Starting afresh from p, replay checks every triple on the fully labelled tree, including its spanning-edge conditions, the score drop of one and final equality to q. This verifies the matching upper bound without any assumption of completeness of the path finder.

## Lower estimate for all n

Here is the binomial construction from [desk candidate #2462](https://github.com/woud420/left-to-solve-biology/tree/7a984d7a7be3a738af5122b16dc611af71f4fe78/evidence/ranked-spr-hspr-diameter/woud420-7). Choose positive integers m,w with n ≤ Σ_{j=0}^w binom(m,j). As target internal vertices use binary words of length less than m with fewer than w left turns, taking the first n−1 in preorder. There are enough by summing binom(length,number of left turns), using the hockey-stick identity. The parent deletes the last letter. Preorder truncation keeps all ancestors. Assign increasing reverse indices by increasing depth, within each depth in reverse preorder. For the source take the chain with parent i−1 at reverse index i > 1.

Use preorder for z on internal vertices. The source scores one at each within-depth step of the chain, for at least n−1−m. The target scores zero internally. To assign the leaves, list all free child slots in decreasing preorder, with repeated parents, separately in source P and target Q. Both lists have n entries. For d = min(n,w+1) assign leaf j to P[j] and Q[j+d] with cyclic indices.

For any internal vertex v the suffix beginning there in preorder induces a forest of at most w roots. They consist of v and at most one pending right subtree per left turn on the way to v. With H vertices and r roots in this suffix, H−r internal edges use its child slots, so it has H+r free target slots. The source has at least H−1 free slots strictly after v. For j ≤ n−d, Q[j+d] therefore precedes P[j]. Otherwise at v = P[j] there would be at least j+d target slots at or after v but at most j−1 source slots strictly after it, a difference exceeding w+1. Put each leaf immediately before its source parent, breaking ties by label. All source leaf edges score one and at least n−d target leaf edges score zero. The gap is at least 2n−2−m−w.

To choose m,w, count binary words with letters of weights 1 and 2 and total weight b. Their number is F_{b+1}, by the Fibonacci recurrence with F₁ = F₂ = 1. For each possible number w of weight-two letters the count is binom(b−w,w). Excluding the single word with w = 0, some w ≥ 1 gives at least (F_{b+1}−1)/b words. For sufficiently large n one can take b = ⌈log_φ n + 2 log_φ log_φ n⌉, since F_{b+1} ≥ φ^{b−1} by induction. This gives at least n words. Put m = b−w to obtain the stated lower estimate. Candidate #2462 gives a sharper second-order term.

## Turning packed cycles into HSPR moves

This section and the acyclic bound below rederive the facts needed from [desk candidate #2442](https://github.com/woud420/left-to-solve-biology/tree/dbeaa5c434a97529291971f9ee00d872343cae5b/evidence/ranked-spr-hspr-diameter/woud420-6).

In this part use actual ranks i. Form an open directed graph with two inputs and two outputs. Each nonroot internal rank has two vertices Sᵢ,Tᵢ and a cross arc Tᵢ → Sᵢ. Direct source edges down the tree and target edges up. Join the two copies of each leaf and suppress it to form a single arc from source parent to target parent. Replace the two root incidences in the source by separate input ports and those in the target by separate output ports. An input can go directly to an output. Arcs are distinguished even when parallel. Every internal vertex has indegree and outdegree two.

Let ν be the maximum number of arc-disjoint directed cycles. I claim

    distance ≤ 2(n−2)−ν.

At each vertex pair the incoming arcs bijectively to outgoing arcs. This partitions all arcs into input-to-output trails and closed trails. The maximum possible number of closed trails is ν. Each closed trail contains a directed cycle, and conversely a packing prescribes compatible pairings that can be completed arbitrarily.

Align the two lowest cherries and contract the resulting common cherry. The smaller path lifts by expanding its contracted leaf and increasing all its ranks by one. Write r for the lowest rank, h,k for the two parents of that rank, and (a,b) for a leaf whose source parent is a and target parent is b. Use ports in place of root incidences as needed. Start with maximizing pairings and consider bypassing Sᵣ,Tᵣ along them.

* For disjoint cherries, label the four relevant records (r,a),(r,d),(b,r),(e,r) so the chosen pairings give (h,a),(b,d),(e,k). Indeed one incoming arc from h chooses one of the first two records, and one of the last two feeds the cross arc. Promote the two source children in the indicated order, grafting the two target children in their indicated order. Contracting gives precisely those bypasses. No closed trail is wholly removed. Two moves suffice and the smaller packing number is at least ν.
* With one shared child, the records are (r,r),(r,a),(b,r). Promote the unshared child and graft the missing child. The bypasses are (h,a),(b,k). These are the pairings that isolate the shared leaf and cross arc as a cycle, or that route through those arcs with the same bypasses. The only other possible bypasses are (h,k),(b,a) with no isolated cycle. In that case exchange their two heads to obtain the desired bypasses. If two different closed trails used them, they join into one. If at most one closed trail used them, at most one can disappear. In every case the new packing number is at least ν−1 for the cost of one move.
* With identical cherries every pairing leaves the bypass (h,k). At most one closed trail lies wholly in the removed pair because there is only one cross arc. No move is needed.

In all cases the remaining graph is the smaller open graph. Induction down to two leaves proves the claim.

## A bound for acyclic pieces

Consider an acyclic graph with c ≥ 2 input ports and c output ports, each used once. The internal vertices are complete pairs Tᵢ,Sᵢ at distinct ranks. Each has indegree and outdegree two. There is one cross arc per pair. The other allowed internal arcs are decreasing-rank S to S, increasing-rank T to T and unrestricted S to T.

The number of pairs is at most B(c) = 2^{c−1}−c. Take a topological order of internal vertices. Across every cut there are exactly c arcs, counting inputs before all vertices and outputs after them. Processing one vertex consumes and emits two arcs. If there is a pair, cut between Tₜ and Sₜ for the largest rank t. The noncross input of Sₜ must be external, as must the noncross output of Tₜ. These and the cross arcs of all straddling pairs cross the cut. Thus at most c−2 pairs straddle, already impossible if c = 2.

For the prefix, turn every cut arc into an output port and discard the unused direct wire to Sₜ. This leaves c−1 ports in each direction. Suppress each unmatched T vertex, routing the two incoming arcs bijectively to the two outgoing arcs, one of which is a port replacing its cross arc. The allowed types are preserved because a same-type chain through T still increases rank. The graph remains acyclic. This gives the induction hypothesis for the complete pairs in the prefix. Reversing all arcs and interchanging S and T handles the suffix. Now 2B(c−1)+c−2 = B(c).

We will also allow vertices whose cross arc is missing and replaced by a port. Each such S costs one input and each such T one output. Suppress them all, even if both ends of the same missing arc occur. The T argument just given and its S counterpart preserve the conditions on all remaining arcs. Thus for an acyclic piece there are at most

    2B(c) + 2c = 2^c

internal vertices, counting all matched and unmatched ones.

## From cycles to a schedule of optional transpositions

Identify all four ports of the original graph to one boundary vertex, giving a balanced directed multigraph D. Let k be the largest number of arc-disjoint directed cycles in D. At most two cycles in a packing pass through the boundary vertex, so ν ≥ k−2. Also, a maximum packing decomposes all arcs into k simple directed cycles. Otherwise the nonempty balanced remainder contains another cycle. In particular k ≥ 2, as each vertex has two outgoing arcs.

The external graph result used here is [Galby, Sharma and van der Steenhoven, Theorem 1, p. 3](https://arxiv.org/pdf/2611.06250#page=3), which gives a polynomial bound for a feedback arc set of an Eulerian digraph in terms of its arc-disjoint cycle packing number. Subdivide each arc twice with private vertices to remove loops and parallel arcs. The result is balanced and connected, by the two trees and the boundary vertex. Subdivision preserves the packing number, since every cycle using a subdivision vertex follows the whole subdivided path. Apply the theorem with parameter k+1, ruling out its packing alternative. Keep the original arcs hit by its feedback set. This gives a feedback arc set F of D of size h = O((k+1)^4). An original cycle missing F would survive subdivision without hitting that set.

Cut each arc of F into an output from its tail and an input to its head, labelled alike with that arc. The remaining graph is acyclic. The maximum decomposition prescribes incoming-to-outgoing pairings through the vertices. Cutting the cycles at F now gives h directed paths, called strands, from inputs to outputs. Every vertex is on two distinct strands, since a single strand cannot revisit a vertex in an acyclic graph. Label each strand by its input. Its output label defines a permutation π on F. Its k permutation cycles are exactly the original cycles cut at their marked arcs.

Read the vertices in a topological order. Each vertex presents an optional transposition on its two incident strands. To see the effect, send one token down each strand. At any chosen vertex exchange the two tokens as they pass, using the other bijection there. Each strand sees its vertices in the order of this schedule. If the exchanged tokens produce a permutation τ of input labels to final strands, reconnecting F gives the permutation π∘τ. Each of its cycles yields an arc-disjoint closed trail of D, since each local bijection uses both outgoing arcs exactly once.

**Restriction.** No subsequence of the schedule can realize just one transposition of two strands in the same cycle of π, fixing all other strands. Such a transposition splits that permutation cycle into two and leaves every other cycle intact. This would give k+1 arc-disjoint closed trails, contradicting maximality.

## A nested partition

For a contiguous interval I of the schedule, call a transposition available in I if some subsequence of I has exactly that permutation, with all other strands fixed. For each available transposition mark two positions in I.

* Mark the earliest possible last position of a realizing subsequence.
* Mark the latest possible first position of a realizing subsequence.

There are at most h(h−1) marks. Delete these positions to form child intervals, the consecutive unmarked runs. For every child J, every transposition available in J is available **both strictly before and strictly after J within I**. Indeed the first marked position for that transposition is no later than the end of J and lies outside J, hence before J. The second is no earlier than the start and must be after J. The two exterior realizations need only have the same permutation.

Initially set aside the single boundary vertex, leaving at most two intervals. Apply the marking partition recursively for L = ⌈log₂ k⌉ levels. In a final interval J make an undirected graph on the h strands with one edge for each interacting pair in J, ignoring multiplicities.

**Doubling claim.** For any path of positive length at most 2^j in this graph with distinct vertices, the transposition of its endpoints is available in the j-th ancestor of J, for 0 ≤ j ≤ L.

For j = 0 the edge itself realizes the transposition. At the next level, a short path already covered still works. Otherwise split the path into two nonempty paths of at most half the new length bound. With endpoints a,c and midpoint b, both (a b) and (b c) are available in the child interval by induction. Realize (a b) strictly before the child, then (b c) inside it, then (a b) strictly after it. This is exactly (a c) in the parent, proving the claim.

If a component contains more than k strands, take a connected subtree on exactly k+1 of them. Two lie in the same cycle of π. Their path has at most k edges. By the doubling claim their transposition is available, contradicting the restriction. Thus every component uses at most k strands.

## Counting the vertices

In one final interval, take the vertices whose gates belong to one component. Keep the uncut arcs between them. All other incident arcs become ports, including each cut arc even if both endpoints are in the piece. Every participating strand contributes exactly one input and one output. Indeed its visits to the interval are consecutive along the strand by the topological order, and all its visits there must belong to this component. Thus each nonempty piece has 2 ≤ c ≤ k ports in each direction. There is no boundary vertex left. Every missing cross arc contributes its respective port. The acyclic bound therefore gives at most 2^k vertices per component, or h·2^k vertices per final interval.

Write M = 2(1+h(h−1))^L. The number of final intervals is at most M and there are at most M−1 set-aside vertices, including the boundary and all marks. For the latter count, at each split one may count the empty child positions as well, so a split at b positions creates b+1 children. The number of vertices of D satisfies

    2n−3 ≤ M(1+h·2^k).

Since h is polynomial in k, this proves log₂ n ≤ k + O((log k)²). If k ≥ log₂ n we already have the needed bound, and otherwise we can replace log k in the error by log log n. Using ν ≥ k−2 gives

    distance ≤ 2(n−2)−ν ≤ 2n−2−k
             ≤ 2n−log₂ n+O((log log n)²).

The path uses HSPR alone and therefore works in both graphs. Together with the lower estimate this proves logarithmic order of the deficit.

## Reproduction

Run `python3 -I run.py`. Use `python3 -I run.py --witness` to print the two parent maps, total order and complete labelled path as one JSON line. Its SHA-256 before the line break is `cf0d62533024de4104015431c3720c92d4e6f8d5ab11a022d587e16281586eca`. The program uses exact integer operations. It also checks the two-level transposition implication by computing optional subword products on 15,063 small schedules, including repeated orders designed to survive both splits. These finite checks supplement the general proof. No external data files are used.
