# Five characters and perfect phylogeny for four-state data

**Research note for review · Revision 5.1 · Jerry1-cell**

The [four-state problem](https://lefttosolve.com/biology/p/perfect-phylogeny-local-obstructions-four-states) asks whether testing all small subfamilies can certify a common tree. The proposed answer is **f(4) = 5**. The main step is a reduction to at most ten taxa. It uses a classification of five-column obstructions to strengthen two bounds on what can persist after deleting a column. The appendix supplies executable checks for the finite premises. The seven-column argument in Section 9 is by hand.

This is a proposed computer-assisted proof for mathematical and computational review. The registered witness contract measures lower bounds from explicit obstructions. The upper bound proposed here needs separate scrutiny. No formal certification or independent sign-off on the entire argument is claimed.

**Claim.** A finite family of complete unordered characters with at most four observed states each on a common finite taxon set has a perfect phylogeny if every subfamily of at most five characters does. Five cannot be decreased. As a second claim, every minimal obstruction of size five is a repetition of one six-row grid, up to the natural relabellings.

**Request to the Left to Solve maintainers.** Please evaluate this standalone research note for inclusion. Does the argument establish the universal bound f(4) ≤ 5 and the classification of five-character obstructions? Since the registered checker scores explicit lower-bound witnesses, would you recommend a reviewed Lean statement for the upper bound?

## Setup and proof outline

A column partitions the taxa into its observed state classes. Its arity is their number. A minimal obstruction is an incompatible family in which deleting any one column gives a compatible family. The table is complete, so every taxon has a state in every column. All statements concern finite sets.

Call a table t-local if every subfamily of at most t columns has a display. A display is a tree with the taxa as vertices and every retained character extended so that each state is connected. Assume there exists a five-local incompatible table. Minimize the number k of columns, then the number N of taxa, then the sum of observed arities. Call it a first failure. It has k ≥ 6. Each proper column subfamily and proper taxon restriction is compatible. All bounds on a first failure below use this minimality. Put taxa at distinct pendant leaves. This costs nothing since one can attach a new leaf with the same labels at any taxon vertex. A tree displays a character precisely when the connected hulls of its distinct states are vertex-disjoint. The hull of a set of taxa is its minimal spanning subtree. Grow the hulls to fill unassigned vertices to obtain a connected labelling. A column with fewer than two nonsingleton states would impose no condition and can be removed. A first failure therefore has at most two singleton states per column. Duplicate rows and columns can be discarded.

Contracting the connected state regions of a column gives a tree on its observed states. Each edge gives a split of the taxa. Conversely, a simultaneous choice of these state trees works if all induced splits are pairwise compatible, meaning at least one of the four intersections of sides is empty. Orient splits away from one taxon. The remaining sides are nested or disjoint, so their inclusion tree with singleton leaves realizes the splits. Each pair of different states of one character is separated by a selected edge. In fact the prescribed state trees can be recovered simultaneously. For a column with r states, remove one realizing edge per selected split. The r resulting components each contain exactly one state class, since the r classes are nonempty, none is split and every pair is separated. Label the components by these classes. The contracted tree has the prescribed edge splits on the states. It is the prescribed tree since the number of splits separating two states is their distance.

**Finite input.** The calculations in Appendix A give two results. There is no minimal obstruction of size greater than five on ten or fewer taxa, and every obstruction minimal on five columns there is a repeated grid. For fewer than six taxa, repeat a row to reach six. Empty tables are trivially compatible. At ten taxa the computation covered 11 binary tree shapes, 50,351 rejected pivot orbits and 4,036 expanded five-column cases. These are counts of search cases. Thus suppose N ≥ 11 throughout the first-failure argument.

| Step | Conclusion | Check |
|---|---|---|
| Five-column classification | Every minimal obstruction on five columns is a repeated grid | Sections 1–3 and finite input |
| Omission and rank bounds | At most three omissions for a merger and four for a split | Sections 4–6 |
| Six columns | N ≤ 10 | Section 7 and 2,340 triangle projections |
| Seven columns | N ≤ 10 | Sections 8–9, by hand |
| Eight or more | Impossible for N ≥ 11 | Section 10, by hand |

## 1. Classification at five characters

**Claim.** A set of five characters is incompatible with every proper subfamily compatible if and only if it is obtained from the six-row grid by repeating rows, up to permutation of the taxa, the characters and the state names in each character.

On six taxa a₁,a₂,a₃,b₁,b₂,b₃ use four characters, one for each i,j in {1,2}. Their two nonsingleton blocks are {aᵢ,aᵢ₊₁} and {bⱼ,bⱼ₊₁}. The fifth character pairs a₁ with b₁ and a₃ with b₃. In each column the remaining leaves are separate singleton states. This is the known grid example of [Shutters, Vakati and Fernández-Baca](https://arxiv.org/abs/1205.5779). Among all 105 unrooted binary trees on these labelled taxa, none displays all five. The five deletion counts in the order of the four grid constraints followed by the fifth character are 1, 1, 1, 1 and 9. Appendix A gives the matrix and verifies these numbers.

For a direct proof, the four grid constraints together make the hull of the three a leaves disjoint from the hull of the three b leaves. These hulls are unions of their two consecutive paths. Both pairs of the fifth character must then traverse the same bridge, impossible. Omitting the fifth allows the two groups to be separated. When grid constraint (i,j) is omitted, take a central edge. At its left endpoint attach separate subtrees for a₁ through aᵢ and b₁ through bⱼ. At its right endpoint do the same for the two remaining suffixes. The two paths of the fifth character stay on opposite sides. For every retained grid constraint at least one path lies wholly inside its own attached subtree, which the other path avoids. Repeating rows preserves compatibility by attaching copies as sibling leaves. Restricting a tree to one representative proves the converse. There are only 4⁵ possible ways to attach one row to the grid because all four states already occur in each column. The extension test in Appendix A counts 608, 366 and 44 extensions whose smallest incompatible test has two, three and four characters respectively. The six remaining extensions are exactly the six original rows.

For Sections 1–3 temporarily suppose the classification fails. Take a counterexample to it minimizing first the number N of taxa and then total observed arity. Every proper row restriction is compatible. Otherwise it is still minimally incompatible on five characters and is a repeated grid by minimality. Each additional row would have to repeat a grid row, a contradiction. There are no repeated rows or redundant columns. Every column has at least two nonsingleton states, since any other column fits an arbitrary tree on pendant taxa. The calculation through ten taxa already implies N ≥ 11.

## 2. No single entry can be changed while preserving all observed pairs

We use the Helly property for a finite family of subtrees of a tree. Pairwise intersection gives a common vertex. To see this, root the tree and choose a subtree whose vertex nearest the root is as deep as possible. For each other subtree a point of intersection with the chosen one has both closest vertices on its path to the root. The deeper one belongs to both.

For any row x and column i, define an auxiliary graph on the i-states. Join distinct states a,b if some column h ≠ i has a state other than xₕ meeting both a and b in taxa. Call h a supplier for that link. If xᵢ is a singleton, its vertex is isolated. Only xₕ can meet that singleton in column h, so no column can supply a link at xᵢ.

Let c be an observed i-state different from xᵢ. Suppose for contradiction that (c,xₕ) occurs for each h ≠ i. If xᵢ is a singleton, merge it into c. Any test of at most four columns containing i remains compatible. On its original display, the hull of c and the hulls of the xₕ in the other retained columns intersect pairwise in taxa. By the Helly property for subtrees they have a common point. Attach x as a fresh leaf there, forgetting its old leaf. A full display of the merged table would allow restoring the singleton simply by relabelling that leaf. Thus the merged table is a smaller five-character obstruction. It cannot be a repeated grid because i now has at most three states.

Now suppose that xᵢ is a nonsingleton. If xᵢ and c are connected in the auxiliary graph, retain i and one supplier per link of a simple path. At most four columns are needed. In a display take a common point of the c-hull and the retained xₕ-hulls as above. On the path from x to that point, cut an edge where the extended i-label changes. The path stays at xₕ for each supplier. The other state supplying a link stays on one side of the cut and forces the two linked i-states to that side. This is impossible along the chain from xᵢ to c.

Otherwise group the rows by the graph components of their i-states. Display each group together with x as a marked anchor. Each is a proper restriction. The group of x omits c and each other group omits another row with i-value xᵢ. Use a separate copy of the anchor in each display. Identify the anchor leaves and attach x as a new pendant leaf there. Outside i, every state different from xₕ is confined to one group and avoids the anchor, while all hulls that need to connect between groups use xₕ. For i, an artificial copy of x is discarded in each other group and all actual i-state hulls stay in their own groups. This gives a display, again impossible.

Thus for every proposed change some pair is missing. In particular two rows cannot agree outside a single column. The same argument works for a first failure of five-locality with k ≥ 6, minimizing (k,N,total arity). In the singleton case the merger would preserve five-locality and remain incompatible, contradicting minimality directly. All proper taxon restrictions and proper column subfamilies of such a first failure are compatible.

## 3. The five-character reduction by row collisions

Write rᵢ for the number of observed states in column i. Let Iᵢⱼ be the bipartite graph on states of i and j, with one edge per observed pair. In any display, subdivide each edge on which several columns change so that all changes occur one at a time, in any fixed order. Every state remains connected. For the chosen pair contract edges changing neither coordinate. Joint regions are connected by intersection. In the contracted display the vertices are the distinct joint labels. There are rᵢ + rⱼ − 1 distinct joint labels because a character with r states changes on r − 1 edges. The resulting completed incidence is connected, hence a tree, containing the observed incidence. Thus Iᵢⱼ is a forest. If connected, it is the full completed incidence. Let D join exactly those pairs of columns with disconnected incidence.

**Projection count.** Work with functions over the two-element field on the rows modulo constants. Write Vᵢ for functions of column i, of dimension at most three. The intersection Vᵢ ∩ Vⱼ consists exactly of functions constant on the components of Iᵢⱼ. For a compatible nonempty projection J, the span of its column spaces has dimension m(J) − 1 where m(J) is the number of distinct projected rows. Add characters successively. The preceding tuple regions are connected by intersection and give a character after discarding unused labels and reextending real hulls. The incidence with the next character is a forest. Peeling leaves expresses every joint indicator in terms of the previous tuple indicators and the new state indicators. This proves the dimension formula by induction.

Adding columns along a spanning forest of D[J], a root contributes at most three dimensions and another vertex at most two. Thus **m(J) ≤ 1 + 2|J| + c(J)** where c(J) counts components of D[J].

### Collisions after two columns are removed

If two rows x,y agree outside columns i,j, they must differ on both. Each cross-corner (xᵢ,yⱼ) and (yᵢ,xⱼ) is absent everywhere. If one were present, changing one of the entries would meet every required pair in Section 2.

**Collision lemma.** For two rows agreeing off i,j with connected Iᵢⱼ, each row has exactly one singleton among those two entries, and its singleton column is not isolated in D.

Traverse the unique edge path in the incidence tree from the edge of x to that of y. Swap the column names if necessary so its first intermediate edge is (c,xⱼ). It must occur on the tree path from x to y in every display retaining i,j. The sequence of joint labels gives consecutive incident edges, and removal of the specified intermediate edge separates the endpoint edges. The prefix up to this visit stays at xⱼ by convexity. All other coordinates outside i,j agree at x and y.

If xᵢ and c were connected in the auxiliary graph of Section 2, a path of at most two links would allow retaining i,j and the suppliers in a four-column test. The cut argument applies on that prefix. If the shortest path has three links it uses all four states and has no chord. Some j-state other than xⱼ must meet two i-states. Otherwise the connected incidence would have only xⱼ capable of linking i-states, so xⱼ would meet every i-state, violating the absent corner (yᵢ,xⱼ). The link supplied by j must be on the three-link path by absence of chords. Thus i,j and just two other suppliers again suffice. For j itself only constancy on the prefix is needed.

Hence xᵢ and c are disconnected. If xᵢ were nonsingleton, the same anchored row gluing as in Section 2 would give a full display. Thus xᵢ is singleton. Both coordinates cannot be singletons in a connected incidence. Reverse the traversal to see that each row of the collision has exactly one singleton among i,j.

The value c appears with xⱼ. For any h outside i,j a three-column display visits (c,xⱼ) with h fixed at xₕ. If Iᵢₕ is connected then (c,xₕ) is an observed pair. If i were isolated, this would give all pairs needed by the forbidden change of Section 2. This proves the lemma.

If D is connected, retain four connected vertices by deleting a spanning-tree leaf. They distinguish the rows and have at most ten patterns, contradicting N ≥ 11. If D has at least two isolates, delete two of them. At most ten patterns remain, requiring a collision in which neither deleted coordinate can supply a singleton. If D has just one isolate, remove it and a noncut vertex of another component. At most two components remain on three vertices, giving at most nine patterns. At least two patterns are lost, impossible since all participating rows would require singleton values in the other deleted column, which has at most two.

### Two components of sizes two and three

Only components of sizes two and three remain. Call a vertex eligible if deleting it leaves its component connected. Each component has at least two eligible vertices. Deleting an eligible i,j from opposite components leaves three columns with at most nine patterns. Thus at least two patterns are lost.

Group together the rows that now coincide. Each group of d ≥ 2 costs d − 1 patterns. Within it the i-states are distinct, as are the j-states. Each row has exactly one singleton endpoint. At most two rows of each type exist. A triple with two i-singletons and one j-singleton forces j to have exactly one singleton. Indeed the two i-singletons occupy distinct nonsingleton j-states. The i-state of the third row cannot meet either by the missing corners, but must meet another nonsingleton j-state to connect to the rest of the tree. This also rules out a group of four. The symmetric assertion holds on interchanging i,j.

No eligible j can have just one singleton. If it did, each opposite eligible i would have to realize one triple using the unique j-singleton row z to lose at least two patterns with at most three rows. Choose two such vertices i and i′. The two triples occupy two nonsingleton j-values each among at most three. Pick x and x′ from the respective triples sharing a j-value. They differ exactly in i,i′, and z supplies a forbidden cross-corner. Zero singletons cannot give enough loss either.

Every eligible column therefore has exactly two singletons and two nonsingletons. Each opposite deletion produces two pairs using all four singleton rows. Fix i. A neighbour of i in its own component supplies a nonconstant binary function f of i that is also a function of that neighbour. It is constant on each colliding pair for every opposite j.

If the two i-singleton rows pair together, so do the two j-singleton rows. Then f agrees on the two singleton i-states and separately on the two nonsingletons, taking different values on these classes. For another opposite j′ the i-singletons cannot pair again since then they would agree outside i alone. A mixed pairing contradicts the values of f. Thus only mixed pairs remain.

Removing the four singleton leaves from Iᵢⱼ leaves a tree on two nonsingletons per side, so exactly one of their four possible incidences is missing. Each mixed pair must use that same missing corner. Both j-singleton rows therefore have the same nonsingleton i-value Y. Its f-value agrees with both i-singletons, and the other nonsingleton has the opposite value. This fixes Y independently of j. Fix one i-singleton row x. Its partners for j and j′ have the same i-value Y and differ precisely at j,j′. Row x supplies their forbidden corner. This excludes the last case and establishes the classification subject to the finite checks.

## 4. Sharper omission bounds in a first failure with k ≥ 6

Return to the first failure of five-locality from the introduction. An omission means deleting a single character. Count a given omission only once even when many different displaying trees are available.

**At most three omissions outside i permit any fixed singleton merger in i.** The merged table remains incompatible since the singleton can be restored on a pendant leaf. Arity minimality forces an incompatible test of at most five characters. Choose a minimal one. It contains the merged i, which has at most three states. By the classification the test therefore has size at most four. Only its other members can be omitted to permit the merger.

**At most four omissions permit any fixed nontrivial split P | Q.** Suppose five did. Each column has at most one state meeting both sides, since it appears in at least one of the displays exposing the split. On P attach one marker representing Q, labelled by the crossing state when there is one and otherwise by a fresh singleton. Noncrossing columns lose at least one state, so arity remains at most four. Do the same on Q. Every test of at most four columns on each marked side is compatible by choosing a split-exposing omission outside the test and cutting there. If some five-column test on a marked side fails, it is a repeated grid. All five columns therefore have four states on that marked side. In a crossing column all four already occur on the side without the marker. Every opposite taxon must then have the unique crossing value. In a noncrossing column exactly three occur without the marker, leaving only one possible opposite state. Taking any real opposite taxon instead of the marker exhibits the same incompatible test in the original table. This contradicts five-locality.

Both marked sides are therefore five-local. Each has fewer rows because both split parts have at least two taxa, so minimality gives full displays. Joining their marker points and removing the artificial taxa connects each crossing state and leaves all other hulls disjoint. That would display the original table. This proves the sharpened bound.

## 5. Pair components distinguish the rows when k ≥ 6

Subdivide all simultaneous changes as in Section 3, using a single subdivision for all columns of each display. Consider two different rows x,y whose incidence edges for every pair lie in the same observed component. They differ in at least two columns. The path in a display can visit extra joint labels. We use only the unavoidable intermediate edges of the observed path. Each of these separates the endpoint edges even in the completed incidence tree. For each two differing coordinates i,j, the endpoint edges are disjoint and the edge path between them is fixed in the observed forest. Its first intermediate edge, say (c,xⱼ), forces the first change of i to precede the first change of j. Indeed this intermediate label must occur and j cannot leave xⱼ and return. These orders form a tournament with no directed triangle by three-column compatibility. A tournament with no directed triangle is transitive, since two consecutive comparisons force the third. Order the differing columns accordingly and let i,j be first and second.

Let (c,xⱼ) be the first intermediate label for the first two differing coordinates i,j. Up to that visit, every other retained coordinate is still at its value in x. Indeed coordinates agreeing at the endpoints never change. For a differing h outside i,j, the order j before h holds in every display retaining j,h.

If xᵢ connects to c in the auxiliary graph of Section 2, retain i,j and at most three suppliers. This uses at most five columns and the prefix cut argument is impossible. If disconnected, xᵢ must be singleton by the same anchored gluing proof. The unique path in the observed incidence Iᵢⱼ fixes the target c before we choose an omission or a display. For each omission outside i,j, take a display of the remaining columns. Attach x as a fresh leaf at the first vertex labelled (c,xⱼ) along the path from x to y, then discard its old position. The attachment vertex may vary between displays. Each retained character except i has its original x-label at the attachment point. Thus the fixed merger into c is possible for k − 2 ≥ 4 omissions, contradicting Section 4.

**Why the prefix matters.** Knowing that the endpoint edges are in one observed component does not justify claiming every joint label along the display path is observed. Consecutive edges could pass through an extra pendant edge with one label fixed. The omission argument above does not use that inference.

## 6. Rank bound for a first failure with k ≥ 6

Let B be the span of all pair intersections and let b be its dimension. Choose a basis from the pair-component indicators. Assign each basis vector to one generating pair, giving a multigraph G on the k columns. Put dᵢ equal to its degree with multiplicity, sᵢ = dim(Vᵢ ∩ B), and δ = Σᵢ(sᵢ − dᵢ). Every summand is nonnegative, and δ = Σᵢsᵢ − 2b is independent of the basis.

Any proper vertex cover J of G distinguishes the rows since every basis vector is still readable at an endpoint. Indeed, equality on J would imply equality of every basis value and hence of every pair-component indicator, contradicting Section 5. The projection is compatible. By Section 3 its column spaces span all N − 1 dimensions. Since B lies in this span, passing to the quotient by B gives

$$N-1\le b+\sum_{i\in J}(3-s_i).$$

Give vertex i weight 3 − sᵢ. On the positive-weight vertices the multigraph has maximum degree two. In each bipartite component delete its heavier part. On each odd cycle delete an independent set of half its length rounded down. Its vertices all have degree and sᵢ equal to two and weight one. The deleted vertices are independent, so what remains covers the edges. If all weights are zero, delete any one vertex. With q odd cycles the retained weight is at most (3k − Σ sᵢ + q)/2. Hence **2(N − 1) ≤ 3k − δ + q**.

At k = 6 there are at most two odd cycles. Hence N ≤ 11. Equality requires δ = 0 and two disjoint triangles. Then each Vᵢ ∩ B is spanned by its incident basis vectors, so D is exactly those triangles.

## 7. Six columns

Suppose N = 11. In 20 ≤ 18 − δ + q equality forces two positive odd cycles and δ = 0. Hence the basis graph is two disjoint triangles. Each Vᵢ ∩ B is spanned by the two incident basis vectors. Any two nonadjacent vertices have disjoint coordinate supports. Thus the graph D of disconnected incidences is exactly these triangles. On each triangle the pairwise intersections have dimension one and their three component bits are independent modulo constants. Selecting two vertices from each triangle gives a proper cover with upper bound 6 + 4 = 10 for the dimension N − 1. Every selected vertex must contribute the full one dimension beyond the span B. Since every vertex can be selected, every character has four observed states. Each within-triangle incidence has two components and hence six distinct pairs. Each triangle alone is compatible and has at least six distinct rows. The projection bound gives at most 1 + 6 + 1 = 8, which can be sharpened here to seven. The first column contributes three dimensions, the second at most two more, the third at most one because its two incident basis vectors are independent and both already readable from the first two. Thus the triangle projection has dimension at most six modulo constants.

### How constraints pass between triangles

When two columns have connected incidence, a pair of state trees is feasible if and only if each state’s observed neighbours induce a connected subtree in the other state tree. For necessity, the completed incidence of a displaying tree is the observed incidence. Each state’s region is connected and its image in the other state tree is therefore connected.

Conversely, for a pair satisfying the demands, take one vertex per observed joint label. For each fixed state connect its joint labels along the demanded subtree of the other column. This graph is connected by incidence connectivity and is a tree. Indeed each state of incidence degree d contributes d − 1 edges, totalling one less than the number of joint labels. It realizes both chosen state trees. Each transition used is an edge of the corresponding chosen tree, and connectedness uses every such edge. Add the observed taxa at the corresponding vertices. Hence the splits of the choices are pairwise compatible, which suffices globally by the split criterion at the start of this note.

Consequently every cross-triangle pair contributes only separate requirements on individual state trees. Call each neighbour-subset requirement a demand. Singletons and the full state set are automatic, leaving just six possible edges and four triples per column. Independently in each triangle choose three state trees with pairwise compatible splits and satisfying all demands from the other triangle. If both choices exist, all six state trees are jointly feasible.

At least one triangle therefore has no such choice. Pick an inclusion-minimal set of demands witnessing failure on it. Deleting any member of this triangle leaves a feasible pair of state trees fulfilling the demands on the two remaining members, by compatibility of the corresponding five-column subfamily. If the minimal set has at most two demands, choose one supplying exterior column per demand. The three columns and these suppliers form an incompatible test of at most five, a contradiction. Thus at least three demands would be necessary.

### Finite test for a triangle

Fix the first two columns. A six-edge forest on four states per side with no isolated vertices has seven possibilities up to state relabellings and interchange of sides. To generate them, partition six labelled rows in two ways into four blocks each, requiring all six pairs to be distinct. Discard graphs whose repeated leaf removal leaves a cycle. Permute states and exchange sides to extract the orbits. Their labelled sizes in sorted order are 16, 144, 288, 288, 288, 576 and 576. With six projected rows use each edge once. With seven, repeat any one edge. Give the third column every partition into four nonempty states. Insist on distinct triples, six observed pairs and two connected components in each pair, independent component indicators modulo constants and a tree displaying the three columns. Orient each binary component indicator to vanish at the first row. Three nonzero such vectors are independent over the two-element field exactly when they are distinct and their sum is nonzero.

For a fixed projection let a 30-bit vector specify which of the ten demands on each of the three columns are required. Each feasible triple among the 16³ choices of state trees permits every subset of the demands it satisfies. Form the union of these families, called F. Form the analogous three families for surviving pairs, leaving the ten demands on each deleted column free, and intersect the three families to obtain P. The failures relevant here are precisely P ∖ F. Pairwise compatibility of imposed splits tests feasibility even on a pair with disconnected incidence. Removing duplicates from the projection does not change which of the four intersections of two split sides are empty.

The program represents these families by reduced ordered binary decision diagrams. Low and high branches mean absence and presence of a demand. First remove from P ∖ F the supersets of each singleton failure. Next remove the supersets of all remaining two-demand failures. Any surviving vector would contain a minimal failure of size at least three since P is downward closed. Conversely no such minimal failure can be removed. The final diagram is empty on every generated projection. Repetitions under symmetry are included.

| Projected rows | Generated | Feasible tree triples | Minimal failures of size 1 | Size 2 | Size ≥ 3 |
|---|---|---|---|---|---|
| 6 | 154 | 5,124 | 331 | 195 | 0 |
| 7 | 2,186 | 221,313 | 1,566 | 1,166 | 0 |

The check excludes the equality case. Combined with the rank bound it gives **N ≤ 10 when k = 6**. No eleven-taxon enumeration is needed for this step.

## 8. Connected incidences for k ≥ 7

For k ≥ 7 every column has three or four states, since a binary column would force its nontrivial split after k − 1 omissions. **Every connected pair incidence is a double star**, a tree with one nonleaf on each side. A degree-two state in the incidence tree forces the same transition between its two joint labels in every display retaining the pair. Indeed the two joint regions in the degree-two state must be adjacent. Deleting this state vertex in the incidence tree gives two components. Each component’s joint labels, including the incident boundary label, form a connected subtree because all labels sharing any one state are connected. That transition thus separates the same two sets of opposite states in all k − 2 omissions. If the split is nontrivial the split bound fails. Otherwise merging the isolated singleton into the opposite state across the transition violates the merger bound. The singleton can be absorbed by relabelling its whole region with the adjacent state across the transition. In particular k − 2 ≥ 5 exceeds both new bounds. On each side of the tree the total excess of the degrees above one is two or three. Without degree two there is exactly one nonleaf on each side, and they are adjacent.

A pair with double-star incidence cannot conflict under any choices of state trees. An edge split of either tree has a side avoiding its centre, and the two such sides are disjoint because each observed pair contains a centre. Hence D is connected. Otherwise choose state trees from a display for each proper component. The choices agree across components by the split criterion at the start of the proof, giving a full display.

**Every edge of D belongs to a triangle.** Suppose i,j have disconnected incidence and no common neighbour. First suppose their incidence components can be grouped into a split P | Q with both sides of size at least two. Every other column has a double star with i or j and is constant on the side avoiding its partner’s centre. It has at most one crossing state. Both marked restrictions for this split are compatible. To display P with a marker take the proper restriction to P and any one taxon of Q. A crossing column constant on Q already has the right marker. If constant on P its required marked character is constant. Noncrossing columns already put the marker in a singleton. Apply the same construction to Q and join the markers. This contradicts incompatibility.

The remaining incidence has just two components, one the isolated edge of a singleton x. In fact three or more components always permit a nontrivial grouping when N ≥ 11. The connected complementary incidence uses at least two states on each side. Some i-state a there meets two j-states. Any other column with nonsingleton value at x has that value meeting a. For a double star with i its value at x is central and meets every i-state. For a double star with j it contains every noncentral j-state, including at least one meeting a. Thus the a-hull and all nonsingleton hulls at x meet pairwise on every five-column test containing i. By Helly move x to a pendant copy of their common point and merge it into a in i. This contradicts arity minimality.

## 9. Seven columns and the exceptional dimension

Take k = 7. Recall that G is the multigraph of the chosen basis of pair intersections, with dᵢ its degrees, sᵢ the dimensions within B and δ the sum of sᵢ − dᵢ.

Now minimize the number of isolated odd-cycle components of G over allowed bases. An odd cycle on positive vertices is a whole component of G, with each endpoint intersection Vᵢ ∩ B spanned by the two incident basis vectors. If D has an edge leaving it, choose a nonzero component indicator on that edge. Its expansion uses at least one incident cycle coordinate. Exchange that coordinate for the indicator and assign it to the leaving edge. The coordinate is incident to the point of attachment because its column has sᵢ = dᵢ = 2. The broken cycle joins the outside component as a path with a leaf, creating no new cycle component. This contradicts the minimum. If the cycle uses every vertex then non-neighbours have disjoint incident supports, so D is that cycle, contrary to the triangle property. Thus q = 0 and **2(N − 1) ≤ 3k − δ**.

At k = 7 and N ≥ 11 we have 20 ≤ 21 − δ. If δ = 0, every Vᵢ ∩ B is spanned by the basis edges at i. Nonadjacent vertices have disjoint coordinate supports, so D is the simple support of G. But a connected graph of maximum degree three in which every edge lies in a triangle has at most four vertices. Indeed for a vertex of degree three its three neighbours must induce a path or triangle. In the path case the middle neighbour is saturated and neither end could complete a triangle reaching outside. If there is no degree-three vertex the claim follows at once.

Thus N = 11 and δ = 1. Rename the unique vertex with sᵢ > dᵢ as 0. The others have Vᵢ ∩ B spanned by incident coordinates, so D on vertices 1 through 6 is exactly the simple support of G there. Choose z in V₀ ∩ B outside the incident span, clearing all its incident coordinates. Then s₀ = d₀ + 1. If i is adjacent to 0 in D but not in G, z must be supported entirely on basis edges incident to i. Indeed a nonzero vector shared by 0 and i must use z, and the incident coordinates at 0 are absent at i. There is at least one such extra neighbour by the same subcubic argument. There are at most two extra neighbours because any edge in the nonempty support of z must be incident to every extra neighbour. In the two-neighbour case call them a,b. Then z is supported on edges between a and b and gives a common nonconstant binary function of 0,a,b. For each of the pairs 0,a and 0,b the intersection has dimension exactly one. If there is just one edge between a,b, their intersection also has dimension one. A pair with dimension one has exactly two incidence components, the two values of this common function.

### Excluding the exceptional graphs by hand

Let T consist of 0 and its extra neighbours. Every vertex outside T has the same neighbours in D and in the simple support of G. Such a vertex has degree at most three in D. A vertex outside T with three distinct neighbours is saturated in G, so it has weight zero and all three incident edges have multiplicity one.

There is no isolated vertex in the graph induced in G by the positive-weight vertices. Indeed this graph is bipartite by the basis choice above. An isolated positive vertex, together with the heavier part of each other component, would give an independent set of weight strictly greater than half the total. Its complementary cover in Section 6 would give

$$N-1 < b + \tfrac12\sum_i(3-s_i)=\tfrac{21-\delta}{2}=10,$$

contrary to N = 11.

**Every exterior vertex has a neighbour in T.** Otherwise connectivity gives a shortest path segment s,u,v in D with s in T and v at distance two from T. The edge su lies in a triangle with a third vertex w different from v. Now u has neighbours s,v,w and no others. The triangle on uv must use w since s is not adjacent to v. Consequently w is outside T and has the three neighbours s,u,v. Both u and w are saturated. The vertex v can have no further neighbour. Such an edge would need a triangle through u or w since v has degree at most three, and neither can take another neighbour. Both edges at v have multiplicity one, so dᵥ = sᵥ = 2. Its two neighbours have weight zero, giving the forbidden isolated positive vertex.

If there is one extra neighbour a, the edge 0a lies in a triangle. The vertices 0 and a have at most two and three exterior neighbours respectively, with at least one in common. This covers at most four of the five exterior vertices. Thus T = {0,a,b}, with ab a basis edge.

Each of 0,a,b has room for at most two exterior neighbours. If ab had multiplicity at least two, the capacities would be at most 2,1,1. The four exterior vertices must all be reached, so each would have exactly one neighbour in T and a would have just one exterior neighbour u. No vertex could complete the edge au to a triangle. Hence ab is single.

Finally, an exterior vertex touching all of T would be saturated. The other three exterior vertices would each need a different one of the three remaining places, one at each vertex of T. An edge to one of these vertices would have no triangle, since the first exterior vertex is saturated and the new one has just one neighbour in T. This proves that no exterior vertex touches all of T.

### The common binary function

The single edge ab and the two extra neighbours show that all three pairs in T have intersection dimension one. Their incidence components are the two classes of z. Every exterior column has double-star incidence with at least one member of T.

If both parts of the split given by z have size at least two, use the marked-side gluing argument in Section 8. Each of the three columns of T is constant in z on every state. Every other column has a double star with at least one member of T and so is constant on the part avoiding that member’s centre. This gives precisely the same contradiction.

Let x be the taxon alone on one side. Each member of T has singleton x and each of their pair incidences is connected on the remaining states.

There is a member i of T with some state A meeting at least two states in each of the other two members. Otherwise in each member, the two nonempty sets of states having degree at least two against the respective partners are disjoint. In each pair the complementary tree has at least one nonleaf endpoint on every edge. Each row outside x must therefore cover three pairs with at most one contribution per member. Equality requires each pair edge to have exactly one nonleaf endpoint. This is impossible in a connected bipartite tree with at least two vertices on both sides, since two nonleaves are adjacent somewhere. This proves the assertion. Every exterior column g has a double star with some member j of T. Its value at x occupies the centre on the g side since singleton x on the other side is a leaf. If j = i the centre meets A. Otherwise the centre contains every noncentral j-state and so meets A.

In any five-column test containing the chosen column, the hull of A meets all other nonsingleton hulls at x. These hulls also meet one another at x. Subtree Helly allows moving x into A on a new pendant leaf and restoring singleton states at the new leaf in other columns. The merger preserves five-locality, which is impossible by arity minimality. This excludes N = 11.

## 10. Eight or more columns

Suppose k ≥ 8. A column with just two nonsingleton states A,B cannot occur. Binary characters were excluded in Section 8. For a singleton x of such a column, every omission retaining that column allows a merger into A or B. Follow a path from the pendant x to the first of the two nonsingleton hulls. The other singleton, if present, is a separate pendant leaf and does not obstruct the path. Thus at most 3 + 3 = 6 omissions could retain this column, whereas k − 1 ≥ 7. Every remaining column has at least three nonsingleton states and at most one singleton.

A state crosses a taxon set when it meets both sides. A class is blocked if two states of a single other column cross it. For this section D as a graph is no longer needed.

Write [L] for the minimal connected subtree spanning a taxon set L in a fixed display. Two disjoint subtrees have a unique shortest connecting path, their bridge. Every connected set meeting both contains the bridge, including its endpoints. Conversely, two disjoint hulls spanning complementary taxon sets expose their split by cutting any edge on their bridge.

Fix a state Z of a column g. Suppose [Z] meets the hulls of several distinct states of a different column i. No other g-state can have taxa in two of these i-states. Its hull and [Z] would both contain the same bridge. If an i-state L touched in this way contains no taxon of Z, then L meets at least two other g-states, since confinement to one would put [L] inside a hull disjoint from [Z]. **At most one touched i-state can miss Z in taxa.** Two would require four other g-states, besides Z.

**A blocked column needs a singleton.** Suppose A in i is blocked by h. In a display retaining i,h, A cannot be a leaf of the tree of i-states. A leaf would expose its split, crossed by two h-states. If i has no singleton, every other state is a leaf for at most four omissions by Section 4. Count at least two leaves in a chosen state tree for each omission retaining i. We obtain 2(k − 1) ≤ 1 + 3 · 4 = 13, impossible.

### A singleton in a blocked column

**Choose the display first.** If t is a singleton of i and A a different state, at most three omissions outside i allow merging t into A. Fix any blocker h of A. Since k − 2 ≥ 6 there is an omission retaining i,h where that merger is impossible. In a display after this omission, some retained column g has a nonsingleton state Z containing t with [Z] disjoint from [A]. Otherwise [A] and all retained nonsingleton hulls containing t outside i meet pairwise. Subtree Helly allows moving t to a new pendant leaf at their common point, retaining all labels except the merger in i. Singleton labels at t in other columns move freely. This contradicts the choice of omission. The disjointness holds in the chosen display. A separate argument below handles all other displays.

Write the four states of i as A,B,C,{t}, with A blocked. Let P,Q of h cross A. They meet distinct outside i-states U,V respectively, since reaching the same one would make a four-cycle in the incidence forest. In any display of i,h the two bridges from [A] to [U] and [V] lie in [P] and [Q] respectively. Their endpoints on [A] are distinct. Thus any connected set meeting [U] and [V] meets [A]. Moreover [P] avoids [V], since otherwise it would share the bridge from [A] to [V] with [Q]. Likewise [Q] avoids [U].

Choose the display and Z as above. Since Z contains t and misses A, it meets at least one of B,C in taxa. It cannot meet both. Otherwise it would meet all three outside hulls and hence [A] in the chosen display. Call the one it meets F and the other W.

Now use any display retaining i,h,g. If [Z] touches [W], it touches all three outside hulls, hence [A]. Both A and W miss Z in taxa. The four-state bridge lemma above excludes this. Therefore [Z] ∪ [F] covers {t} ∪ F and avoids [W]. If neither U nor V is W, the union meets [A]. Otherwise add the P or Q hull connecting [A] to the other one. It avoids [W]. Adding [A] gives a connected set covering the complement of W and missing [W]. Thus the fixed nontrivial split of W is exposed on at least k − 3 ≥ 5 omissions, impossible. The argument works even without assuming that g and h differ.

### The unblocked case

**No blocked class remains.** Take an inclusion-minimal nonsingleton class A in a column i. In any column every state confined properly to A is a singleton. At most one state crosses A. Since every column has at most one singleton, each such crossing state misses at most one taxon of A. All other states meeting A must be confined properly to A.

Suppose the states crossing A meet pairwise in taxa. Fix any test of at most five columns and take a display on the original taxon set X. If the test contains crossing states, their hulls meet pairwise there and have a common vertex by Helly. Attach a new marker leaf at that vertex, or anywhere if the test contains no crossing state. Give the marker the crossing value in each column that has one. Only now remove the taxa of A, keeping the marker. In each column with no crossing state, give the marker a fresh singleton value. Such a column loses at least one state when A is removed, so its arity remains at most four. Restricting the augmented display can only shrink the original state hulls, and a singleton marker lies outside the other hulls of its column. Thus the marked complement of A is five-local. On the marked A side every column has at most one nonsingleton class by the minimal choice of A, so a star suffices. Both sides contain at least two real taxa. Minimality and the gluing argument of Section 4 give a contradiction.

We can therefore choose disjoint crossing states H in j and K in h. Put U = H ∖ A and V = K ∖ A. They are nonempty disjoint unions of whole i-states, since cutting another i-state would block H or K via A and that state.

Since H,K are disjoint and both meet A, each now misses exactly one taxon of A, and A = {x,y}. Write H = {y} ∪ U and K = {x} ∪ V. Column j isolates x and h isolates y. The singleton edges at x and y are in different components of the j,h incidence. Otherwise the shortest path between these opposite-side singleton vertices has length at least five, since H,K are disjoint. The third vertex on this path has two neighbours of degree at least two. Each corresponding state meets the third vertex’s class and some other class, so this class is blocked. If all remaining j-states were each confined to one i-state, the connected set [A] ∪ [H] would contain x and avoid every other nonsingleton j-hull, permitting the merger of x into H in all k − 2 omissions retaining i,j. This contradicts the merger bound. Thus some j-state E mixes two i-states outside A ∪ U. The same argument applies to h. Hence i has exactly four states A,U,V,W. The state E meets V and W, and an h-state F meets U and W.

**The remaining states are determined.** E and F cannot meet, since the path from K through E and F would reach H. Thus E and F have disjoint nonempty parts of W. In fact E contains all of V. Otherwise the last j-state would meet V and contain F ∩ W, connecting K to F and then H. Likewise F contains all of U. Any taxon of W outside E ∪ F would link the last j-state to the last h-state, again connecting F and E. Write R = F ∩ W and S = E ∩ W. The three columns are therefore fixed up to names.

| Column | First state | Second state | Third state | Fourth state |
| --- | --- | --- | --- | --- |
| i | {x,y} | U | V | R ∪ S |
| j | {y} ∪ U | {x} | V ∪ S | R |
| h | {x} ∪ V | {y} | U ∪ R | S |

**Four splits are forced.** In every display retaining i,j,h, the hulls [A],[K],[E],[W] form a connected union via x, V and S. They cover the complement of U and avoid [U] by disjointness in i,h,j,i respectively. This forces U and symmetrically V. Also [H],[A],[K],[E] are connected via y,x,V and cover the complement of R. They avoid [R] by disjointness in j,i,h,j respectively. This forces R and symmetrically S. Each split is available after at least k − 3 ≥ 5 omissions. Hence U,V,R,S are all singletons. This gives just six taxa, contradicting N ≥ 11.

## 11. Conclusion and status

The finite checks and the hand reductions exclude every proposed first failure. They yield the candidate universal upper bound five and the classification of minimal five-character obstructions. The grid proves sharpness. Neither argument uses an enumeration on more than ten taxa.

### Sources and contributions

The known lower bound and the grid construction precede this work. See Habib and To ([2011](https://arxiv.org/abs/1105.1109)), Shutters, Vakati and Fernández-Baca ([2013](https://arxiv.org/abs/1205.5779)), and van Iersel, Jones and Kelk ([2019](https://arxiv.org/abs/1804.07232)) for the broader problem. The finite and structural approach builds on the [Wu and Peng preprint](https://doi.org/10.5281/zenodo.24711093). Related computational work by [retiredrats](https://github.com/retiredrats/left-to-solve-biology/blob/fd18fec2e7eec4db77a4c2b685c00d1553b1c4c1/notes/perfect-phylogeny-local-obstructions-four-states/retiredrats-finite-frontiers/results.json) and verification work by thatoneguy006 informed the search. See also [biology PR 113](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/113) for related results in other state ranges.

Jerry1-cell submits this note with AI assistance from ChatGPT and Codex. Antigravity contributed a blocked-state argument and checks of the anchor construction, pair demands and grid extensions. The analysis here extends the pair calculation to three columns. The appendix contains a self-contained JavaScript implementation. Reruns and internal comparisons are additional checks and leave independent review of the overall proof open.

**Revision 5.1.** In a [review of Section 3 and Appendix A.3](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/312#issuecomment-7647413113), retiredrats reported matching all 1,168,422 minimal rejection sets on 6–10 taxa with an independent enumeration. The review used Codex assistance. Thank you for identifying the empty-signature wording and the fixed-width cache limitation. Appendix A.3 now explains why empty signatures occur but cannot belong to a minimal cover. The program uses n bits per port mask. The search range remains 6–10 taxa, and all eight output records in Appendix A.4 matched on rerun.

**Questions for reviewers.** In Section 3, check the three-link supplier case and the two-component collision argument. In Section 5, check that the first two columns in the forced order permit one fixed merger in all the stated omissions. In Sections 7 and 9, check the coverage of the demand families and the basis exchange before the degree argument. In Section 10, check which facts depend on the chosen display and which hold in every remaining display.

## Appendix A. Finite calculations

The program below checks three separate claims. It uses exact bit sets. Column labels and leaf indices in the code start at zero. The first test checks the example in Section 1 and its one-row extensions. The second checks the demand families in Section 7. The third proves the finite premise used in Sections 1 and 3 by an exhaustive search through ten taxa.

### A.1. The grid and one extra row

In the order a₁,a₂,a₃,b₁,b₂,b₃ the rows are `00220`, `00002`, `22001`, `13130`, `11113`, `31311`. For each new labelled leaf, subdivide every possible edge of each previous tree and attach the leaf there. Deleting the last leaf and suppressing the resulting degree-two vertex reverses this step uniquely. On each tree represent every state hull by the union of its pairwise vertex paths, including constant paths. Check the disjointness of the hulls. The bit sets of displaying trees can then be intersected across columns. For each extra row, test subfamilies in increasing cardinality, stopping at the first empty intersection. All 945 labelled binary trees on seven leaves enter this test.

### A.2. Demands on a triangle

For four states a tree is either a star or a path. The program produces all four stars and all twelve paths. A nonempty vertex subset of a tree is connected exactly when it induces one fewer edge than its size. The induced edge splits are the bipartitions with both sides connected. Test a pair of trees by checking that for each pair of splits at least one of the four intersections of taxon sides is empty. The three pairwise tests suffice by the split criterion in the setup.

For each triangle, the Boolean function represented by a permitted mask is true precisely on subsets of that mask. A decision node tests a demand bit, with false and true successors. Equal successors collapse and equal nodes are interned. AND splits on the least next index in either operand. Together with complement this implements all the operations on F and P in Section 7. For a failure mask m the function `exclude(m)` requires at least one of its bits to be absent. An exception reports the projection and a remaining failure mask if removal of the singleton and pair failures does not exhaust P ∖ F.

### A.3. Coverage of the search through ten taxa

Choose any pivot column p of a minimal obstruction. There is a tree displaying all the other columns. Refine this tree to a binary tree T after putting taxa on pendant leaves and suppressing unused degree-two vertices. At a refined vertex at most one state hull per column used that vertex, so refinement preserves the displays. The pivot must fail on T.

Generate unlabelled binary shapes by the same edge insertion as in A.1, identifying shapes by the least sorted rooted encoding over all internal roots. Trying every edge commutes with relabelling. Compute each shape's leaf permutations preserving all pairwise distances. They preserve every induced quartet and therefore preserve every display test. The sum of n! divided by the group orders is checked against (2n − 5)!! at each size n.

Generate every partition into at most four blocks by choosing the block containing the least remaining leaf successively. The base B consists of all partitions displayed by T. Here B denotes a list of characters, separate from the vector space in Section 6. On four distinct leaves, paths ab and cd in a binary tree are disjoint precisely when

$$d(a,b)+d(c,d)<d(a,c)+d(b,d).$$

Testing all pairs of paths between two blocks thus detects intersecting hulls. The implementation marks the offending pairs of two-element sets, then all their supersets. On rejected partitions take one representative per orbit under the distance-preserving permutations. No preference for a particular pivot or display count is needed.

**Trees displaying the pivot.** For a binary tree U let R(U) be the subset of B rejected by U. A state spans an edge precisely when it occurs on both sides. Two hulls that meet at an internal vertex share an edge, since each uses at least two of the three incident edges. Hence R(U) is the union, over its edge splits, of the characters with at least two states spanning that split.

Contract the connected regions of a labelling for p. The state tree has at most four vertices. At a state retain one port for each taxon of that state and one for each branch leading to a neighbouring state. Each port represents the set of leaves in that direction. These sets partition the taxa. Every binary display of p decomposes into such local trees, and joining arbitrary binary trees on these port sets along the prescribed branches gives a display of p. Two ports require only a connection and three ports have a unique resolution. This includes a singleton state on a leaf of the state tree.

The state-tree edges contribute fixed rejection sets. For the remaining local edges root the resolution at a chosen port. For each subset of the other ports, try every unordered division into two nonempty parts by requiring a distinguished port to stay in one part. Union the rejection sets of the two subtrees and that of the edge above the subset. The latter depends only on the union of the leaf sets in the subset. Ignore bits already forced by this vertex's port boundaries. All those bits enter through the fixed state-tree edges since a singleton port rejects nothing. Cache a local problem by its nonsingleton port sets, which uniquely determine the remaining singleton ports for fixed n. The cache is local to one base tree. Sort the nonsingleton masks and encode them as digits in base 2ⁿ, where n is the number of taxa. Each digit lies between 1 and 2ⁿ − 1, so distinct lists give distinct keys. There are at most three branch directions because the pivot has at most four states. For n ≤ 10 the key therefore uses at most 30 bits.

Keep only inclusion-minimal rejection sets throughout. Union with any further set preserves containment, so a discarded superset cannot be necessary. A resolution reaching the unavoidable rejection set for a subset ends its search. Likewise a previously obtained rejection set contained in the fixed rejections of a state tree makes that state tree redundant.

**From rejection sets to obstructions.** A subset S of B is incompatible with p exactly when it meets every retained R(U). A minimal such S, together with p, is a minimal obstruction because T displays S. Transpose the retained sets into signatures, one per base column recording the sets it hits. Empty signatures do occur. For example, every tree displays the constant column, so it hits no rejection set. A column with an empty signature cannot belong to a minimal cover because removing it leaves every set covered. A column hitting every set can belong only to a minimal cover of size one. The search for covers of size at least four thus discards both kinds of signatures. A minimal cover uses at most one column of any given signature.

Enumerate signatures in increasing index order. Each selected member must have a private hit, meaning some set hit by that member alone. Adding members cannot restore a lost private hit. Also prune if all remaining signatures together cannot finish the cover, or if the target size four can no longer be attained. Fewer than four rejection sets cannot support four private hits. Every minimal cover of size at least four therefore reaches a leaf of this search. A cover larger than four is an exception. For each cover of size four expand all choices of columns within its signatures, add p, remove duplicate rows and compare the five partitions with all relabellings of the grid. The program requires exactly six distinct rows. Each column must have four blocks with two nonsingletons, which then necessarily have size two each.

| Taxa | Shapes | Rejected pivot orbits | Orbits with a four-cover | Expanded five-column cases | Off grid | Larger minimal covers |
|---|---|---|---|---|---|---|
| 6 | 2 | 34 | 5 | 6 | 0 | 0 |
| 7 | 2 | 190 | 30 | 34 | 0 | 0 |
| 8 | 4 | 1,255 | 189 | 208 | 0 | 0 |
| 9 | 6 | 7,782 | 875 | 945 | 0 | 0 |
| 10 | 11 | 50,351 | 3,765 | 4,036 | 0 | 0 |
| **Total** | **25** | **59,612** | **4,864** | **5,229** | **0** | **0** |

A family may be counted through several base trees or pivots. These totals measure coverage of the search. Only the two zero columns and the extension and triangle conclusions are used in the proof.

### A.4. Reproduction

Run the following as a single JavaScript program in a modern engine with BigInt support, for example with Node.js. No packages, external data or network access are required. The program prints the grid controls, two triangle summaries and five search summaries. The program raises an exception for an unexpected obstruction, an uncovered demand family or a mismatch in a count it explicitly checks. It prints the triangle histograms (`hist`) without checking their values. Each histogram groups the projections in Section 7 by their number of distinct triples of component bits. To check every diagnostic, compare all eight records field by field with the expected output below. This appendix is for reviewer reproduction outside the site's interval checker.

```javascript
"use strict";

// Direct test of the six-row grid and each possible extra row.
function gridExtensions(){
 const X=["00220","00002","22001","13130","11113","31311"];
 const cols=X[0].split("").map((_,c)=>X.map(r=>Number(r[c])));
 let Eset=[[[-1,0],[-1,1],[-1,2]]],answer=[];
 for(let v=3;v<=6;v++){
  const G=Array.from({length:5},()=>[0n,0n,0n,0n]),out=[];
  for(let E of Eset)for(let i=0;i<E.length;i++){
    let H=E.slice(),[x,y]=H[i],u=1-v;
    H.splice(i,1,[u,v],[u,x],[u,y]);out.push(H);
    if(v<5)continue;
    let path=Array.from({length:v+1},()=>[]);
    function visit(a,b,z,m){
     m|=1<<(b+5);
     if(b>=0)path[a][b]=m;
     for(let [j,k] of H)if(j===b&&k!==z)visit(a,k,b,m);
                         else if(k===b&&j!==z)visit(a,j,b,m);
    }
    for(let a=0;a<=v;a++)visit(a,a,null,0);
    for(let [idx,col] of cols.entries())for(let k=0;k<4;k++){
     let c=v===6?col.concat(k):col,h=[0,0,0,0],seen=0,ok=true;
     for(let j=0;j<=v;j++)for(let b=0;b<=j;b++)if(c[j]===c[b])h[c[j]]|=path[j][b];
     for(let u of h){if(u&seen)ok=false;seen|=u}
     if(ok)G[idx][k]|=1n<<BigInt(out.length-1)
    }
  }
  Eset=out;
  if(v<5)continue;
  const weight=m=>m.toString(2).split("1").length-1;
  let counts=[0,0,0,0,0,0],accepted=[],controls={};
  const tests=Array.from({length:32},(_,b)=>b).sort((a,b)=>weight(a)-weight(b));
  for(let r=0;r<(v===5?1:1024);r++){
   let s=r.toString(4).padStart(5,"0");
   for(let q of tests){
     let m=(1n<<BigInt(Eset.length))-1n;
     for(let j=0;j<5;j++)if((q>>j)&1)m&=G[j][+s[j]];
     if(v===5&&weight(q)>=4)controls[q]=weight(m);
     if(!m){let k=weight(q);counts[k]++;if(k===5)accepted.push(s);break}
   }
  }
  if(v===5&&[31,30,29,27,23,15].map(q=>controls[q]).join()!=="0,1,1,1,1,9")throw Error("grid");
  if(v===6&&(accepted.join()!==X.slice().sort().join()||counts.join()!=="0,0,608,366,44,6"))throw Error("extensions");
  answer.push({taxa:v+1,trees:Eset.length,counts,controls});
 }
 return answer;
}

// Tree shapes by edge insertion, distance symmetries and quartet tests.

function trees(n) {
 function info(E) {
  const nb={}; for(const [x,y] of E) { (nb[x]??=[]).push(y);(nb[y]??=[]).push(x); }
  function form(x,p){return x>=0?'o':'('+nb[x].filter(i=>i!==p).map(i=>form(i,x)).sort().join('')+')'}
  const id=Object.keys(nb).map(Number).filter(i=>i<0).map(i=>form(i,null)).sort()[0];
  return {id,nb,E}
 }
 let T=[info([[-1,0],[-1,1],[-1,2]],3)];
 for(let l=3;l<n;l++){
  const dict=new Map();
  for(let {E} of T)for(let r=0;r<E.length;r++) {
    const [u,v]=E[r],w=1-l;
    const A=info(E.filter((_,i)=>i!==r).concat([[u,w],[v,w],[l,w]]),l+1);
    dict.set(A.id,A)
  }
  T=[...dict.values()]
 }
 const labels=Array.from({length:n},(_,i)=>i);
 for(const t of T) {
  const dist=t.dist=labels.map(i=>{
   let d={}; function walk(u,p,l){d[u]=l;for(let v of t.nb[u])if(v!==p)walk(v,u,l+1)}
   walk(i,null,0);return labels.map(j=>d[j])
  });
  const F=t.sym=[], P=[], ord=dist.map(r=>r.slice().sort((a,b)=>a-b).join('.'));
  function extend(S) {
   const x=P.length;
   if(x===n){F.push(P.slice());return}
   next:for(let b of labels)if(!(S>>b&1)&&ord[x]===ord[b]) {
     for(let j=0;j<x;j++)if(dist[x][j]!==dist[b][P[j]])continue next;
     P.push(b);extend(S|1<<b);P.pop();
   }
  }
  extend(0);
 }
 const fact=labels.reduce((x,i)=>x*(1+i),1);
 let count=T.reduce((a,t)=>a+fact/t.sym.length,0),wanted=1;
 for(let i=3;i<=2*n-5;i+=2)wanted*=i;
 if(count!==wanted)throw Error('labelled count '+count);
 return T
}
function parts(n,k=4) {
 const out=[];
 function mul(S,a){
  if(S===0){out.push(a);return}
  if(a.length===k-1){out.push(a.concat(S));return}
  const i=S&-S, rest=S^i;
  for(let u=rest;;u=(u-1)&rest){mul(rest^u,a.concat(u|i));if(!u)break}
 }
 mul((1<<n)-1,[]);return out
}
function problem(n,T,partitions){
 const d=T.dist,N=1<<n,pack=p=>p.reduce((a,b)=>a*N+b,0);
 const bad=new Uint8Array(N*N);
 for(let a=0;a<n;a++)for(let b=0;b<a;b++)for(let c=0;c<n;c++)if(c!==a&&c!==b)for(let e=0;e<c;e++)if(e!==a&&e!==b){
  if(d[a][b]+d[c][e]>=d[a][c]+d[b][e])bad[((1<<a|1<<b)*N)+(1<<c|1<<e)]=1
 }
 for(let k=1;k<N*N;k++)if(bad[k])for(let bit=1;bit<N*N;bit*=2)bad[k|bit]=1;
 const B=[],C=[],seen=new Set();
 const syms=T.sym.map(P=>{
  const table=new Uint16Array(N);for(let b=1;b<N;b++)table[b]=table[b&(b-1)]|1<<P[31-Math.clz32(b&-b)];return table
 });
 next:for(let p of partitions) {
   for(let j=1;j<p.length;j++)for(let i=0;i<j;i++)if(bad[p[i]*N+p[j]]){
    if(!seen.has(pack(p))){
     C.push(p);
     for(let tr of syms)seen.add(pack(p.map(u=>tr[u]).sort((a,b)=>(a&-a)-(b&-b))));
    }
    continue next
   }
   B.push(p)
 }
 if(B.length+seen.size!==partitions.length)throw Error('coverage');
 return {B,C}
}
// Transpose inclusion-minimal rejection sets into column signatures.
function transpose(W,B){
 let common=W[0]; for(let v of W)common&=v;
 let a=new Map();
 for(let i=0;i<W.length;i++){
  let s=(W[i]^common).toString(2),flag=1n<<BigInt(i);
  for(let j=s.indexOf("1");j!==-1;j=s.indexOf("1",j+1)){let k=B.length-s.length+j; a.set(k,(a.get(k)||0n)|flag)}
 }
 let q=new Map();
 for(let [k,v] of a){if(!q.has(v))q.set(v,[]);q.get(v).push(k)}
 return q
}
function checker(totals){
 const possible=new Set();
 function pair(u,v){return (1<<u)|(1<<v)}
 function put(a,b){
   if(a.length<6){for(let x=0;x<6;x++)if(!(b>>x&1))put([...a,x],b|1<<x);return}
   let [i,j,k,l,m,n]=a;
   const key=(p,q)=>Math.min(p,q)*64+Math.max(p,q);
   let spec=[key(pair(i,l),pair(k,n))];
   for(let u of [pair(i,j),pair(j,k)])for(let v of [pair(l,m),pair(m,n)])spec.push(key(u,v));
   possible.add(spec.sort((a,b)=>a-b).join('/'))
 }
 put([],0);
 function grid(cols){
   let reps=[],rows=new Set();
   for(let j=0;j<totals.n;j++){
      const key=cols.map(p=>p.findIndex(x=>x>>j&1)).join('');
      if(!rows.has(key)){reps.push(j);rows.add(key)}
   }
   if(reps.length!==6)return false;
   let shape=[];
   for(let p of cols){
     let a=p.map(x=>reps.reduce((s,i,b)=>s|(((x>>i)&1)<<b),0)).filter(y=>y&(y-1)).sort((a,b)=>a-b);
     if(a.length!==2||p.length!==4)return false;
     shape.push(a[0]*64+a[1]);
   }
   return possible.has(shape.sort((a,b)=>a-b).join('/'));
 }
 return (p,W,B)=>{
   const q=transpose(W,B),keys=[...q.keys()],all=(1n<<BigInt(W.length))-1n;
   if(keys.length<4)return;
   const seen=totals.grids;
   let tail=[...keys,0n];
   for(let i=keys.length-1;i>=0;i--)tail[i]|=tail[i+1];
   let selected=[];
   function unroll(i,cols){
    if(i===selected.length){if(!grid(cols))++totals.off;else ++totals.grids;return}
    for(let j of q.get(selected[i]))unroll(i+1,cols.concat([B[j]]));
   }
   function seek(j,hit){
     if(hit===all){
       if(selected.length>4)++totals.large;
       if(selected.length===4)unroll(0,[p]);
       return
     }
     if(selected.length+keys.length-j<4)return;
     loop:for(let i=j;i<keys.length;i++){
       if((hit|tail[i])!==all)return;
       let a=keys[i];if((a|hit)===hit)continue;
       for(let f of selected){
          let z=a;for(let g of selected)if(g!==f)z|=g;
          if((z|f)===z)continue loop
       }
       selected.push(a);seek(i+1,a|hit);selected.pop();
     }
   }
   seek(0,0n);
   if(totals.grids!==seen)++totals.positive
 }
}
// For each pivot, combine local binary refinements of its state tree.
function check(n,B,C){
 const bit=B.map((_,i)=>1n<<BigInt(B.length-1-i)), R=[];
 const F=(1<<n)-1, dp=[0];
 for(let g=1;g<=F;g++)dp[g]=dp[g&(g-1)]+1;
 for(let u=0;u<=F;u++){
   let r=0n;
   for(let i=0;i<B.length;i++){
      let cut=0;
      for(let g of B[i])if((g&u)&&(g&~u))cut++;
      if(cut>=2)r|=bit[i];
   }
   R[u]=r;
 }
 const forest=new Map(), trivial=[0n];
 let max=0,calls=0;
 function add(A,x){
    for(let v of A)if((v&x)===v)return;
    let i=0;
    for(let v of A)if((v&x)!==x)A[i++]=v;
    A.length=i; A.push(x);
 }
 function join(A,D,base=0n){
   let z=[];
   for(let u of A)for(let v of D)add(z,base|u|v);
   return z;
 }
 // Non-singleton parts determine a port partition of the whole leaf set.
 function resolve(items){
   if(items.length<=3)return trivial;
   let chunks=items.filter(x=>x&(x-1)).sort((a,b)=>a-b);
   const id=chunks.reduce((w,u)=>w * (1 << n) + u,0);
   if(forest.has(id))return forest.get(id);
   calls++;
   let required=0n;for(let v of chunks)required|=R[v];
   let arr=items.slice().sort((u,v)=>dp[u]-dp[v]),omit=arr.pop(),M=(1<<arr.length)-1;
   const union=[0],cache=[];
   for(let i=1;i<=M;i++)union[i]=union[i&(i-1)]|arr[31-Math.clz32(i&-i)];
   function div(a){
     if(cache[a])return cache[a];
     let m=a&(a-1);if(!m)return trivial;
     const must=R[union[a]]&~required;
     let H=[];
     for(let z=m;z;z=(z-1)&m){
       let L=div(z),K=div(a-z);
       for(let l of L)for(let k of K){
         let w=l|k|must;
         if(w===must)return cache[a]=[w];
         add(H,w)
       }
     }
     return cache[a]=H
   }
   const result=div(M);
   forest.set(id,result);
   return result;
 }
 const forms={};
 for(let k=2;k<=4;k++){
   let nodes=Array.from({length:k},(_,i)=>i),A=[];
   if(k===2)A.push([[0,1]]);
   else for(let i of nodes)A.push(nodes.filter(j=>j!==i).map(j=>[i,j]));
   if(k===4)for(let j of nodes)for(let i of nodes)if(i<j){
     const [x,y]=nodes.filter(r=>r!==i&&r!==j);
     A.push([[x,i],[i,j],[j,y]],[[y,i],[i,j],[j,x]])
   }
   forms[k]=A.map(edges=>{
     let half=nodes.map(()=>[]);
     for(let [i,j] of edges){
       let s=1<<i;
       for(let l=0;l<k;l++)for(let [r,t] of edges)if(r!==i||t!==j)if((1<<r|1<<t)&s)s|=1<<r|1<<t;
       half[j].push(s);half[i].push(((1<<k)-1)^s)
     }
     return half;
   });
 }
 const totals={n,pivots:C.length,positive:0,grids:0,large:0,off:0};
 const accept=checker(totals);
 let cost=0;
 for(let p of C){
   const unions=[0],V=p.map(g=>{let z=[];while(g){z.push(g&-g);g&=g-1}return z});
   for(let i=1;i<(1<<p.length);i++)unions[i]=unions[i&(i-1)]|p[31-Math.clz32(i&-i)];
   const W=[];
   cases:for(let h of forms[p.length]){
      let r=0n;
      for(let a of h)for(let v of a)r|=R[unions[v]];
      for(let w of W)if((r&w)===w)continue cases;
      let G=[r];
      for(let i=0;i<p.length;i++){
        if(V[i].length+h[i].length<=3)continue;
        const A=resolve([...V[i],...h[i].map(u=>unions[u])]);
        if(A!==trivial)G=join(G,A)
      }
      for(let a of G)add(W,a);
   }
   if(!W.length||W.includes(0n))throw Error("invalid pivot");
   max=Math.max(max,W.length);cost+=W.length;
   if(W.length>=4)accept(p,W,B);
 }
 return {...totals,max,calls,cost}
}

// Reduced ordered binary decision diagrams for the triangle demand test.

function Logic(){
 const V=[30,30],lo=[0,1],hi=[0,1],nodes=new Map(),memo=new Map(),not=[1,0];
 const make=(i,l,h)=>{
  if(l===h)return l;
  const k=(l*1000000+h)*32+i;
  if(nodes.has(k))return nodes.get(k);
  if(V.length>=1000000)throw Error("bdd size");
  const x=V.length;V.push(i);lo.push(l);hi.push(h);nodes.set(k,x);
  return x
 };
 function neg(x){return not[x]??(not[x]=make(V[x],neg(lo[x]),neg(hi[x])))}
 function and(x,y){
  if(!x||!y)return 0;
  if(x===y||y===1)return x;
  if(x===1)return y;
  if(x>y)return and(y,x);
  let id=x*1000000+y;
  let a=memo.get(id);if(a!==undefined)return a;
  let i=Math.min(V[x],V[y]);
  let l=and(V[x]===i?lo[x]:x,V[y]===i?lo[y]:y),h=and(V[x]===i?hi[x]:x,V[y]===i?hi[y]:y);
  let z=make(i,l,h);memo.set(id,z);return z
 }
 function or(x,y){return neg(and(neg(x),neg(y)))}
 function box(permitted){
   let t=1;
   for(let i=29;i>=0;i--)if(!(permitted>>i&1))t=make(i,t,0);
   return t;
 }
 function union(masks){
   let level=masks.map(box);
   while(level.length>1){
    let n=[];
    for(let i=0;i<level.length;i+=2)n.push(or(level[i],level[i+1]||0));
    level=n
   }
   return level[0]||0
 }
 function vars(id,s){while(id>1)id=(s>>V[id]&1)?hi[id]:lo[id];return id;}
 function exclude(m){let t=0;for(let i=29;i>=0;i--)if(m>>i&1)t=make(i,1,t);return t}
 function first(id){
   let m=0;
   while(id>1)if(lo[id])id=lo[id];else{m|=1<<V[id];id=hi[id]}
   return m;
 }
 return {and,neg,vars,first,union,exclude}
}
function tri(n,classes){
 const pop=x=>x.toString(2).replaceAll("0","").length;
 const F=(1<<n)-1, keep=parts(n,4).filter(x=>x.length===4);
 const sets=[];
 for(let i=0;i<16;i++)if([2,3].includes(pop(i)))sets.push(i);
 let trees=[];
 for(let center=0;center<4;center++){
  const outs=[0,1,2,3].filter(i=>i!==center);
  trees.push(outs.map(i=>[i,center]));
  for(let u of outs)if(u>center){
    let [a,b]=outs.filter(i=>i!==u);
    trees.push([[a,center],[center,u],[u,b]],[[b,center],[center,u],[u,a]])
  }
 }
 function induced(A,E){return E.filter(([x,y])=>((A>>x)&(A>>y)&1)).length===pop(A)-1}
 const demands=trees.map(E=>sets.reduce((s,g,b)=>s+(induced(g,E)<<b),0));
 const edgeSets=trees.map(E=>Array.from({length:7},(_,j)=>j+1).filter(a=>induced(a,E)&&induced(a^15,E)));
 const udata=new Map(),cache=new Map();
 function properties(P){
  let key=P.join('/');if(udata.has(key))return udata.get(key);
  let R=edgeSets.map(cols=>cols.map(v=>P.reduce((s,u,i)=>s|((v>>i&1)?u:0),0)));
  udata.set(key,R);return R
 }
 function pair(A,B){
  const key=A.join('/')+'|'+B.join('/');
  if(cache.has(key))return cache.get(key);
  const L=properties(A),R=properties(B);
  let edges=0,codes=[];
  for(let i of A)for(let j of B)if(i&j){edges++;codes.push(i&j)}
  if(edges!==6)return null;
  let components=0, left=F, bit=0;
  while(left){
    let h=left&-left,last=0;
    while(last!==h){
      last=h;for(let g of A)if(g&h)h|=g;for(let g of B)if(g&h)h|=g
    }
    ++components;
    if(!(h&1))bit=h;
    left^=h
  }
  if(components!==2)return null;
  let rows=[];
  for(let i=0;i<16;i++){
    let mask=0;
    t:for(let j=0;j<16;j++){
      for(let r of L[i])for(let s of R[j])if((r&s)&&(r&~s)&&(s&~r)&&(F&~(s|r)))continue t;
      mask|=1<<j;
    }
    rows.push(mask)
  }
  let result={bit,rows,codes};
  cache.set(key,result);return result
 }
 function masks(V,i,j){
  let u=1023<<(10*(3-i-j)),r=[];
  for(let x=0;x<16;x++)for(let y=0;y<16;y++)if(V.rows[x]>>y&1)r.push(u|demands[x]<<(i*10)|demands[y]<<(j*10));
  return r
 }
 const total={n,generated:0,triples:0,one:0,two:0,big:0,hist:{}};
 for(let edges of classes)for(let repeated=0;repeated<(n===6?1:6);repeated++){
  let ee=n===6?edges:edges.concat([edges[repeated]]);
  let col=q=>[0,1,2,3].map(i=>ee.reduce((s,g,j)=>s|((g[q]===i)<<j),0));
  const A=col(0),B=col(1),AB=pair(A,B);if(!AB)throw Error('pair');
  for(let C of keep){
    if(n===7&&C.some(g=>(g>>repeated)&(g>>6)&1))continue;
    let AC=pair(A,C),BC=pair(B,C);if(!AC||!BC)continue;
    let tag=[AB.bit,AC.bit,BC.bit];
    if(new Set(tag).size!==3||!(tag[0]^tag[1]^tag[2]))continue;
    let hits=[];
    for(let x=0;x<16;x++)for(let y=0;y<16;y++)if((AB.rows[x]>>y)&1){
      let p=AC.rows[x]&BC.rows[y];
      while(p){
        let z=31-Math.clz32(p&-p);p&=p-1;
        hits.push(demands[x]|(demands[y]<<10)|(demands[z]<<20))
      }
    }
    if(!hits.length)continue;
    total.generated++;total.triples+=hits.length;
    let h=new Set(A.flatMap(a=>B.flatMap(b=>C.map(c=>a&b&c))).filter(Boolean).map(g=>tag.map(k=>+(!!(k&g))).join(''))).size;
    total.hist[h]=(total.hist[h]||0)+1;
    let {and,neg,vars,first,union,exclude}=Logic();
    let yes=union(hits),allpair=and(union(masks(AB,0,1)),and(union(masks(AC,0,2)),union(masks(BC,1,2))));
    if(and(yes,neg(allpair)))throw Error('pair condition');
    let bad=and(allpair,neg(yes));
    for(let i=0;i<30;i++)if(vars(bad,1<<i)){total.one++;bad=and(bad,exclude(1<<i))}
    for(let i=0;i<30;i++)for(let j=0;j<i;j++){
      let s=(1<<i)|(1<<j);
      if(vars(bad,s)){total.two++;bad=and(bad,exclude(s))}
    }
    if(bad){total.big++;throw Error('uncovered family '+JSON.stringify([A,B,C,first(bad)]))}
  }
 }
 return total
}
function firstPairs(){
 const P=parts(6).filter(q=>q.length===4);
 let done=new Set(),out=[],orbit=[];
 const key=x=>x.reduce((w,[j,k])=>w|1<<(4*j+k),0);
 for(let a of P)for(let b of P){
  let e=[];
  for(let j=0;j<4;j++)for(let k=0;k<4;k++)if(a[j]&b[k])e.push([j,k]);
  if(e.length!==6||done.has(key(e)))continue;
  let d=e.slice(),l=6;
  while(l){
    d=d.filter(([u,v])=>d.some(([j,k])=>u===j&&v!==k)&&d.some(([j,k])=>v===k&&u!==j));
    if(d.length===l)break;l=d.length
  }
  if(l)continue;
  const Q=[e];done.add(key(e));
  for(let f of Q)for(let i=-1;i<3;i++){
    let z=f.map(([u,v])=>i===-1?[v,u]:[u===i?i+1:u===i+1?i:u,v]);
    let t=key(z);if(!done.has(t)){done.add(t);Q.push(z)}
  }
  out.push(e);orbit.push(Q.length);
 }
 return {out,orbit}
}

// The public outputs used in the two finite reductions.
function auditFourStates(){
 console.log(JSON.stringify(gridExtensions()));
 const {out,orbit}=firstPairs();
 if(orbit.slice().sort((a,b)=>a-b).join()!=="16,144,288,288,288,576,576")throw Error("pair orbits");
 for(const n of [6,7]){
   const t=tri(n,out);
   const actual=[t.generated,t.triples,t.one,t.two,t.big];
   if(actual.join()!==(n===6?"154,5124,331,195,0":"2186,221313,1566,1166,0"))throw Error("triangle totals");
   console.log(JSON.stringify(t));
 }
 const expected=[[2,34,5,6],[2,190,30,34],[4,1255,189,208],[6,7782,875,945],[11,50351,3765,4036]];
 for(let n=6;n<=10;n++){
   const shapes=trees(n),P=parts(n);
   let p=0,q=0,g=0;
   for(const T of shapes){
     const {B,C}=problem(n,T,P),result=check(n,B,C);
     if(result.off||result.large)throw Error("unexpected obstruction "+JSON.stringify(result));
     p+=result.pivots;q+=result.positive;g+=result.grids;
   }
   if([shapes.length,p,q,g].join()!==expected[n-6].join())throw Error("search totals "+n);
   console.log(JSON.stringify({n,shapes:shapes.length,pivots:p,positive:q,expanded:g}));
 }
}
auditFourStates();
```

**Expected output**

```jsonl
[{"taxa":6,"trees":105,"counts":[0,0,0,0,0,1],"controls":{"15":9,"23":1,"27":1,"29":1,"30":1,"31":0}},{"taxa":7,"trees":945,"counts":[0,0,608,366,44,6],"controls":{}}]
{"n":6,"generated":154,"triples":5124,"one":331,"two":195,"big":0,"hist":{"4":130,"5":20,"6":4}}
{"n":7,"generated":2186,"triples":221313,"one":1566,"two":1166,"big":0,"hist":{"4":2186}}
{"n":6,"shapes":2,"pivots":34,"positive":5,"expanded":6}
{"n":7,"shapes":2,"pivots":190,"positive":30,"expanded":34}
{"n":8,"shapes":4,"pivots":1255,"positive":189,"expanded":208}
{"n":9,"shapes":6,"pivots":7782,"positive":875,"expanded":945}
{"n":10,"shapes":11,"pivots":50351,"positive":3765,"expanded":4036}
```
