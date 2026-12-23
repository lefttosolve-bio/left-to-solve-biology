# Two complementary layers at and above the capacity boundary

Let $T$ be a binary phylogenetic tree with $n$ labelled leaves, $H$ its internal tree, $m=n-3$ its number of internal edges and $q=r-1\ge1$. A list of order $t$ remains defining after any $t-1$ losses. Positions are indexed, so repetitions count. Let $K$ be the minimum length using at most $r$ states. This note concerns the indexed $t$-fold variant and does not address the posed question. The ordinary threshold ($t=1$) is treated in [#525](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/525) and its [companion proof](https://github.com/npnelson/left-to-solve-biology/blob/a23a60d394c443b8fb6f7cf2c0c6d6560ac97c54/proofs/semple-steel-threshold-six-states.lean), and in S. Mangger, *The exact threshold for defining binary phylogenetic trees with r-state characters*, preprint, 16 December 2026, [doi:10.5281/zenodo.25306080](https://doi.org/10.5281/zenodo.25306080), which proves $n_r=3r+1$ for every $r\ge4$. Repeating Mangger's characters $t$ times already gives $K\le t\lceil m/q\rceil$ for $m\ge3q+1$, which is at most $\lceil tm/q\rceil+t-1$. For $t\le6$ that matches or beats the general $+5$ bound below. It does not give the sharper bounds at $m=3q+1$ and $m=3q$.

**Result.** For $t=2h$, $h\ge1$, and $m\ge3q+1$,
$$
 \lceil tm/q\rceil\le K\le \lceil tm/q\rceil+5.
$$
There is equality with the lower bound whenever $2q$ divides $t$, for all capacities and tree shapes. At $m=3q+1$ the upper bound improves to
$$
 K\le 3t+2\lceil h/q\rceil.
$$
This differs from the lower bound by at most one, with equality to the lower bound whenever $t\bmod 2q$ is zero or exceeds $q$. At $m=3q$ the construction gives $K\le3t+\lceil h/q\rceil$. Thus at order two it always costs at most seven positions on the boundary, regardless of core size. For example, at $r=12$, $n=37$, order 12 costs exactly 38 positions since $q=11$, $m=34$.

The main range of interest is $3q<m<4q$. [Darby Bailey, #13164](https://github.com/darbybailey/left-to-solve-biology/blob/dbb9dca102a05debbe8174f6d84f97eff47e7ced/notes/semple-steel-threshold-six-states/darbybailey-1.md) proves exact results for $m\ge4q$ and for small capacities. We use that note's cyclic splitting, the local criterion in [#1208](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1208), and the complementary layers of [sturdy4days, #15391](https://github.com/sturdy4days/left-to-solve-biology/blob/b17616d4495086aa6a29d7b38b9e584c803dfced/notes/semple-steel-threshold-six-states/sturdy4days-1.md). That note already handles $m<3q$ at all orders above one. See also [#15668](https://github.com/mv2sa/left-to-solve-biology/blob/99d6933ed8903d490df588fae0b77a859baed914/notes/semple-steel-threshold-six-states/mv2sa-1.md) for the exact boundary with bounded cores. Here the extra information is simultaneous control of the *short* loads, an eight-row construction and an independent split test for the complementary pair. No claim of a first solution to the ordinary threshold is intended.

## Load construction

A layer is a proper three-edge-colouring of $H$. Each colour class is a matching. Cutting that class in $T$ yields a character because internal vertices retain degree at least two and hence each component contains leaves. The load is the number of edges cut. Call two layers complementary if, at degree-three vertices, their colour permutations relative to each other have alternating parity according to the bipartition of $H$. It suffices that parity alternates inside each connected component of degree-three vertices.

We construct a complementary pair with these two load triples up to independent permutations, writing $m=3s+d$.

| $d$ | First | Second |
|---|---|---|
| 0 | $(s,s,s)$ | $(s,s,s)$ or $(s-1,s,s+1)$ |
| 1 | $(s,s,s+1)$ | $(s,s,s+1)$ |
| 2 | $(s,s+1,s+1)$ | $(s,s+1,s+1)$ |

Root $H$ at any degree-one vertex. A branch includes the incoming stem edge and two child slots at its lower endpoint. Empty slots contribute no edges. Locally number the stem zero in both layers. At that endpoint give each child the same index in both layers, assigning indices 1 and 2 in either order. To attach a normalised child at index $j$, send its first-layer colours $i$ to $j+i$ modulo three and its second-layer colours to $j-i$. The first permutation preserves cyclic order and the second reverses it. Thus parity alternates at each step even if some child slots are empty.

Represent two load triples $(u,v,w)$ and $(x,y,z)$ by $(u-w,v-w,x-z,y-z)$. Subtracting constants independently has no effect on the next normalised sum. A row lists choices **all** achievable on a branch. Begin with the zero row for an empty branch. For each unordered pair of rows form all normalised sums after attaching both children in both orders and adding the stem in both layers. Discard choices of spread above two in either layer. If the resulting set contains an existing row, retain that row. Otherwise add the resulting set as a row. An empty result fails the check.

Run [construction.py](https://github.com/drdedge/open-math-agents/blob/d3a5e0f9997292ce5f62f73b943737f15fd36103/research/biology-results/round4/new-problems/semple/construction.py) with Python 3.10 or later. The procedure closes on eight rows after 36 unordered transitions. This proves coverage by induction on the number of edges, as every entry in the retained row has an actual child decomposition. For a normalised triple $(a,b,0)$ the residue of its total is $a+b\pmod3$ and three times its maximum minus its total is $3\max(a,b,0)-a-b$. The checker finds a simultaneous choice of spread at most one for each nonzero residue. At residue zero it requires one flat layer and the other's excess at most three with spread at most two. These conditions give the table, including the case of two flat layers. Backtracking the stored choices constructs both colourings in linear time in the number of vertices with the finite table fixed.

## Why the pair resists one loss

Here is an independent finite proof of the pair lemma of #15391. By the local test of #1208 it suffices to recover each terminal tree formed by a connected component of degree-three vertices in $H$ and its outgoing edges, ending in formal leaves. Indeed at least one layer survives whole, covering all internal edges. In the terminal tree each colour cut leaves paths connecting pairs of terminals and possibly singleton terminals. A compatible binary rival can split at most one pair of a given character across any one edge. Two separated pairs would both traverse that edge. Binary rivals suffice since convexity survives binary refinement and a multifurcation has more than one resolution.

Write $A$ for the intact layer and $B$ for the other, assuming one position lost in $B$. The pair links of $A$ form one cycle on the terminals. Every terminal has two links, and every original edge carries two paths of distinct colours. To see connectedness, reduce a cherry to one terminal. The two former cherry terminals were joined by the link of their stem colour, and the other two links continue through the stem. Expanding the reduced terminal therefore just subdivides the cycle there. The three-terminal base case is a triangle. In particular every original edge side is an interval in that cycle since it has exactly two transitions.

Mark the two sides of a candidate rival split by bits. The cycle has at most three transitions by compatibility with $A$, hence exactly two by parity. Call an original edge mixed if each side contains both bits. If the split is new there is at least one mixed edge. Indeed if there is none, the two bit hulls share no edge, hence no vertex either since internal degree is three and the terminal sets are disjoint. An edge between the hulls then gives the split. The mixed edges are connected as the common edges of the two hulls. No three are incident at a vertex because each mixed arm is a cyclic interval consuming a separate transition. Thus they form a path of positive length. All off-path arms are monochromatic in the bits, with opposite bits on the two arms at each endpoint. Replacing each arm by its bit preserves all crossing counts because the only paths leaving that arm pass through its attaching edge.

**Split test.** On a new compatible split, each of the two retained colours of $B$ has exactly one crossing pair. The routine split_test checks this for paths of arbitrary length by reachability as follows.

* Relabel $B$ so that colour 2 is lost. Permute $A$ so the incident colours agree at the first path vertex. Label the sides so the open pair paths of colours $c+1,c+2$ at the first outgoing edge of colour $c$ carry bits 0 and 1 respectively. Colour $c$ has already completed one crossing between the endpoint arms.
* A record $(c,a,b,H)$ gives the current edge colour, those two open bits in cyclic order and three completed crossing counts. Ignore the third count for $B$. At the next vertex choose a side arm bit $x$. Put $j=c+1$ and $k=c+2$ modulo three. If the outgoing edge is $j$, colour $j$ completes a pair between $a$ and $x$, leaving bits $(b,x)$. If it is $k$, colour $k$ compares $b$ with $x$, leaving $(x,a)$. These are the two join transitions. The choices in the layers differ at odd distance from the start and agree at even distance.
* Reject a retained count above one. After every transition either continue or end by giving the outgoing arm bit $1-x$. In the latter case compare each remaining open bit with that bit, counting only the two colours other than the current edge colour in each layer. An accepted ending with either retained $B$ count zero would fail the test. A continued record needs only the two layer records and next parity. The discarded count is reset to zero before deduplication.

There are 903 reachable records and no failing ending. Initialisation covers every possible first edge, and each transition visits the next path vertex, including the last. This checks all lengths without assuming a bound on the terminal tree.

At any rival internal vertex each retained colour has an even total number of pair crossings over the three incident edges. Two new incident edges would therefore force zero crossings in both retained $B$ colours on the third. This is impossible for a new edge by the test and for an old edge because it carries two of the three $B$ colours. Thus new edges are isolated. Around one such edge all four incident arms are original splits. Contract those arms to terminals in both trees. The original quartet has a central edge whose $A$ colour joins the two terminals on each side into pairs. A different quartet cuts both of those pairs, contradicting compatibility. If the original quartet were the same the proposed edge would already be original. This proves recovery.

## From loads to capacities

Each internal edge must be distinguished at least $t$ times since contracting it otherwise yields a rival with fewer than $t$ violations. One character distinguishes at most $q$ edges, giving the lower bound as in #13164.

For each load $s_i$ of the six positions, spend
$$
 b_i=\max\{h,\lceil h s_i/q\rceil\}
$$
positions. If $s_i\le q$ repeat the character $h$ times. Otherwise repeat a cyclic order of the cuts $h$ times and break it into consecutive blocks of length $q$ with a possible shorter last block. Each block contains distinct cuts. Any rival violating the original character violates at least $h$ of its blocks. Indeed two original states have intersecting hulls in that rival. Choose one cut separating them. Each of the $h$ blocks containing it preserves that separation while only enlarging the corresponding states. As the complementary pair forces two violated original positions, the total is at least $2h$.

For $m\ge3q+1$ every table entry is at least $q$, so summing six ceilings costs at most five over the ceiling of the sum and costs nothing extra if $q\mid h$. At $m=3q+1$ exactly two entries exceed $q$, both by one. At $m=3q$ at most one exceeds $q$, by one. These give the stated formulae. The method leaves open whether the boundary excess can always be removed.

## Round Five supplementary results

Under the inherited criteria from #1208, the [separator argument](https://github.com/drdedge/open-math-agents/blob/36656657475883f8b6d7ee9ecdded4add8cb5599/research/biology-results/round5/semple/check/README.md) gives minimum 3t for m=3q and positive even t when a degree-two vertex splits the branches into sizes both nonzero modulo three. The [m=15 example](https://github.com/drdedge/open-math-agents/blob/36656657475883f8b6d7ee9ecdded4add8cb5599/research/biology-results/round5/semple/audit/final.md) shows a limitation of a simpler test. The result is for indexed characters and leaves unsplit cubic cores open.
