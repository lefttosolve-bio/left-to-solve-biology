# Five-character locality and the grid obstruction for four-state perfect phylogeny

**Jerry1-cell · Revision 6 · 12 December 2026 · Research note for mathematical review**

For complete, unordered data with at most four states per character, we propose **f(4) = 5**. If every group of at most five characters admits a tree, then one tree displays the entire family. Each small test may use a different tree. The known six-taxon grid shows why four-character tests alone cannot suffice.

We also propose a classification. If deleting any character from an incompatible family of five restores compatibility, its table is the six-row grid up to permutations of rows and columns, independent state renamings and positive row multiplicities.

| Reading path | What to check |
| --- | --- |
| [Part A. Locality](#part-a-locality) | Sections 1–4 establish sharpness, the singleton count and full arity. Section 5 bounds how often a merger or split can survive a deletion. Sections 6–9 exclude a larger minimal failure. |
| [Part B. Classification](#part-b-classification) | Begin after Part A, Sections 1–4. Section 1 of Part B handles additional rows and reduces to a smallest exception. Sections 2–9 treat the possible shapes. |

Part A proves its proposed upper bound independently of Part B. Each part has its own section numbers. Neither proof uses an exhaustive search as a premise. [Revision 5.1](https://github.com/Jerry1-cell/left-to-solve-biology/blob/32dc440a013583e04ff4ba315029177edd3d4695/notes/perfect-phylogeny-local-obstructions-four-states/Jerry1-cell-1.md) preserves the earlier computer-assisted route, code and outputs so readers can distinguish the two approaches.

**Scope of review.** The [Left to Solve problem](https://lefttosolve.com/biology/p/perfect-phylogeny-local-obstructions-four-states) asks whether a uniform bound exists. Its computation track checks explicit examples that raise the lower bound. The proposed upper bound would exclude such an example on six or more four-state characters. This note requests mathematical review of the two arguments. It claims no new lower-bound witness, certified interval or Lean verification.

## Part A. Locality

**Abstract.** A set of complete characters is compatible if one tree realizes every state of each character as a connected region. We give a combinatorial argument that, for at most four states per character, it suffices to test all sets of at most five characters. A known example shows that five is necessary. We first prove that each character in a minimal five-character obstruction has four observed states. This limits how often a given singleton merger or tree split can occur in displays obtained by omitting one character. For six and seven characters a path argument and a reduction to six labelled leaves bound the number of singleton occurrences. For larger families we examine the bridges between state subtrees. The argument requires no enumeration of input tables.

**Keywords.** Perfect phylogeny, character compatibility, local obstructions, phylogenetic trees.

### 1. Locality and sharpness

Suppose each group of at most five columns of a character matrix can be explained by a tree. The trees may depend on the group. Must there be a single tree explaining all the columns? For complete data with at most four states per character, we propose an affirmative answer. The distinction between choosing a tree separately for each test and finding a common tree is central to the proof.

A character on a finite nonempty taxon set $X$ is a partition of $X$ into nonempty state classes. We consider unordered states and no missing entries. A tree **displays** a character if one can label its vertices by the observed states, respecting the taxa, so that each state induces a connected subtree. A family is **compatible** if one tree displays all its characters. The labellings of that tree may differ by character. A family is **$t$-local** if every subfamily of size at most $t$ is compatible. Write $f(r)$ for the least uniform test size, if one exists, for families whose characters have at most $r$ states.

The split criterion gives $f(2)=2$ [1]. Lam, Gusfield and Sridhar established the three-state test $f(3)=3$ [2]. Habib and To obtained a lower bound of five in the four-state case [3]. The general construction of Shutters, Vakati and Fernández-Baca [4] gives a lower bound of $\lfloor r/2\rfloor\lceil r/2\rceil+1$ whenever a uniform test size exists. Van Iersel, Jones and Kelk proved that no such bound exists for $r\ge 8$ [5]. Thus a proof of a four-state upper bound must use a restriction that can fail at larger arity.

The problem catalogue [6] describes a computational result of Wu and Peng for up to ten taxa. A separate report [7] treats eleven through thirteen taxa. We use these as historical context. All reductions below are proved directly.

**Theorem 1.1 (locality).** For a finite family of complete, unordered characters on a common finite, nonempty taxon set, each with at most four observed states, compatibility is equivalent to compatibility of every subfamily of at most five. The least such bound is $f(4)=5$.

An **obstruction** is an incompatible family minimal under deletion of columns. A row records the states of one taxon. Duplicating a row preserves compatibility in both directions. We use the following established example for sharpness [3, 4]. The empty taxon set, if allowed, is handled by a one-vertex tree with freely chosen labels. It cannot affect the threshold.

| Taxon | $c_{11}$ | $c_{12}$ | $c_{21}$ | $c_{22}$ | $d$ |
|---|---|---|---|---|---|
| $a_1$ | 0 | 0 | 2 | 2 | 0 |
| $a_2$ | 0 | 0 | 0 | 0 | 2 |
| $a_3$ | 2 | 2 | 0 | 0 | 1 |
| $b_1$ | 1 | 3 | 1 | 3 | 0 |
| $b_2$ | 1 | 1 | 1 | 1 | 3 |
| $b_3$ | 3 | 1 | 3 | 1 | 1 |

*Table 1. The six-taxon grid, with state names local to a column. Each grid column separates one consecutive pair of the $a$-taxa from one consecutive pair of the $b$-taxa. The last column pairs corresponding ends.*

**Proof of sharpness.** Write $[S]$ for the minimal subtree spanning a nonempty set $S$ of taxa. In $c_{ij}$ the two nonsingleton classes are $\{a_i,a_{i+1}\}$ and $\{b_j,b_{j+1}\}$. The first four columns make $[\{a_1,a_2,a_3\}]$ disjoint from $[\{b_1,b_2,b_3\}]$, since each hull is the union of its two consecutive paths. The two pairs of $d$ would both traverse the path connecting the hulls. Their state subtrees could not be disjoint.

Omitting $d$ permits separate subtrees on the two groups. If $c_{ij}$ is omitted, attach the two prefixes ending at $a_i$ and $b_j$ as separate branches at one endpoint of a central edge. Attach the two suffixes at the other endpoint. The pairs of $d$ lie on opposite sides. For each retained $c_{uv}$ at least one pair is internal to a branch avoided by the other pair. Thus all five deletions are compatible. This is the four-state instance of the construction in [4]. $\square$

**Plan of proof.** Our first objective is to rule out an obstruction on five columns in which some column uses fewer than four states. Section 2 gives elementary tree tools and a singleton count. Section 3 handles a pair of singleton positions which occur nowhere else as singletons. Section 4 proves the four-state requirement. Section 5 uses it to obtain two bounds on displays after a column deletion. Sections 6–8 treat a first failure with six or seven columns. Section 9 excludes all larger numbers of columns. No classification of all five-column obstructions is needed.

### 2. Displays, splits and singleton states

We may take every taxon to be a distinct pendant leaf by attaching a copy at its original vertex. A tree displays a column exactly when the hulls of its state classes are pairwise vertex-disjoint. Necessity follows from connectedness. For sufficiency, grow the disjoint labelled regions into unassigned vertices until they cover the tree. Consequently a column with at most one nonsingleton class imposes no constraint. A repeated taxon can be added next to its original leaf, and removing it preserves any display.

We use the Helly property of subtrees. A finite family of pairwise intersecting subtrees of a tree has a common vertex. Root the tree and select a subtree whose nearest vertex to the root has greatest depth. For any other subtree, the path from the root to an intersection point contains both nearest vertices. The deeper one lies in both subtrees, proving the assertion.

Throughout, we replace trees by finite spanning subtrees if needed. A display restricts to any nonempty subset of taxa. Retain only the hulls of the states still observed and grow them over the restricted tree. We may prune unused leaves, suppress vertices of degree two and refine high-degree vertices to obtain a binary display, in which all internal degrees are three. At a refined vertex at most one state hull per column was present, so the refinement preserves disjointness. A pair of leaves adjacent to the same internal vertex is a **cherry**.

A split is a bipartition of $X$ into nonempty parts. It is nontrivial if both have at least two elements. A tree exposes a split if deleting one edge separates the corresponding sets of leaves. Two splits are compatible if at least one intersection of a side of the first with a side of the second is empty. Edge splits of a tree have this property. Conversely any family of pairwise compatible splits is displayed by a single tree [1]. Orient the splits away from a fixed leaf. The sets on the far side are nested or disjoint. Adjoin all singleton sets and $X$, and join each proper set to its smallest strict superset. Each edge then realizes the split associated to its lower endpoint.

Contracting the connected regions of an extended character gives a **state tree** with one vertex per state. Each edge induces a split of the taxa by grouping states on its two sides.

Call a column with exactly two nonsingleton states a **partial split**. If those states are $P,Q$, write $P\mid Q$ and call the remaining positions omitted. The column requires an edge separating $P$ and $Q$, with no conditions on omitted leaves. Indeed, two disjoint hulls are separated by any edge on their connecting path. An omitted position is a singleton state of the original character. A quartet is the case $|P|=|Q|=2$. When we delete a whole column we will say so explicitly. A singleton occurrence is **private** if its taxon is a singleton in no other column. For a set $A$ and a taxon $x$ we write $A+x=A\cup\{x\}$.

**Splits and markers.** A state crosses a side if it meets that side and its complement. A proposed split $U|V$ is blocked if some column has two states meeting both sides. Otherwise use on $U$ a marker representing $V$, labelled by the unique crossing state or by a new singleton if none exists. Use the symmetric marked table on $V$. Realizability with the proposed split is equivalent to compatibility of both marked tables. Restrict a split-exposing display towards either side, keeping the endpoint on the far side as marker. Conversely join the two marker attachment points and discard the markers. This also works for disjoint peripheral blocks and a central table with one marker per peripheral block.

To add several markers in different columns on one tree, first determine the positions on that tree at which the required hulls can be extended.

**Placing markers by intersections.** In a display, the allowed positions for a marker that must join one prescribed side of a partial split form the component avoiding the opposite hull and containing the required side. These regions are connected. If the opposite hulls of two constraints are disjoint and each required side contains the opposite hull of the other constraint, the open bridge between the two opposite hulls is available to both. Subdivide edges as necessary. An entire marker block $W$ can be represented if the two regions each meet $[W]$ and each other, by the Helly property. Any other column constant on $W$ is respected at the chosen point. A marker required to be a singleton poses no condition. For simultaneous attachments one must also check that, in each column, the paths extending different states remain disjoint.

#### Incidence of states

For columns $i,j$ of arities $r_i,r_j$, the **observed incidence graph** $I_{ij}$ is bipartite on the states of $i$ and $j$, with one edge per distinct observed pair.

**Lemma 2.1 (completion).** In a compatible pair the observed incidence is a forest. It is contained in a tree on the same state vertices obtained from an extended display. If $I_{ij}$ is connected, the two incidences coincide.

**Proof.** Subdivide each tree edge on which several labels change so that the changes occur one at a time. Do this once for all displayed columns. This preserves connectedness of every state. For a fixed pair contract edges changing neither label. A joint label occurs on a connected region, being the intersection of two subtrees. There are $(r_i-1)+(r_j-1)$ transitions and hence $r_i+r_j-1$ distinct joint labels. These labels form the edges of a connected incidence graph, since successive labels share a coordinate. This is a tree on $r_i+r_j$ vertices containing the observed edges. $\square$

#### The singleton count

**Lemma 2.2 (singleton count).** Let $C$ be an incompatible family of $k$ characters on a finite nonempty taxon set $X$. Suppose every single-character deletion and every single-taxon deletion is compatible. If $k>r_i$ for every observed arity $r_i$, each taxon is a singleton state of at least one character. In particular this holds for $k\ge5$ and arity at most four.

**Proof.** Fix $x$ and set $Y=X\setminus\{x\}$. Write $A_i$ for the state class of $x$ in column $i$. On $Y$ make a clique in colour $i$ on each state class of $i$ other than $A_i$. Keep different colours even when the endpoints coincide. Call the union $H_x$.

**Connectivity.** If $H_x$ has two or more components, display each component together with $x$. Each restriction is proper. Use only locally observed states, retaining the hulls and growing them over the remaining vertices. Identify all copies of $x$. For each column its state at $x$ is connected through the identified vertex and every other state occurs in only one piece. This gives a display of all columns. Hence $H_x$ is connected.

**The fork test.** For a compatible family in which no $A_i$ is a singleton, this graph is disconnected whenever $|Y|\ge2$. Use a binary display with pendant taxa, pruning and refining as required. The neighbour of $x$ separates two nonempty branches of other taxa. Each $A_i$ has another member, so its hull contains this neighbour. Any different state of $i$ lies entirely on one branch. No clique of $H_x$ can join the branches.

**Counting colours.** Suppose $x$ is never a singleton. The fork test after deleting any one column shows every colour is essential to connectivity of $H_x$. The case of fewer than four taxa is vacuous because every column then has at most one nonsingleton and a star displays everything.

Fix $i$. Contract the components formed by its edges alone. There is one component for each of the $r_i-1$ states avoiding $x$ and one isolated vertex for each of the $|A_i|-1$ other members of $A_i$. Every other colour remains essential in this quotient. If deleting it left the quotient connected, restoring the contracted cliques would leave the original graph connected as well. Every spanning tree of the quotient therefore uses all $k-1$ other colours. Consequently

$$r_i+|A_i|-2\ge k,\qquad |A_i|\ge k-r_i+2\ge3.$$

Choose a leaf $y$ of any spanning tree of $H_x$. Deleting $y$ leaves the graph connected. This induced graph is precisely the graph at $x$ for the restriction to $X\setminus\{y\}$, since deleting a taxon just shrinks the cliques. Every remaining state at $x$ still has size at least two. The proper restriction is compatible, contradicting the fork test. $\square$

Thus in a column- and taxon-minimal obstruction with $k\ge5$ every taxon requires a singleton occurrence. Each column needs two nonsingleton states and has at most two singleton occurrences, so $N=|X|\le2k$. This count is applied only after minimizing the taxon set.

#### Small trees and partial splits

**At most five taxa.** Every incompatible family on at most five taxa contains an obstruction of size at most three. At most three leaves impose no constraints. On four leaves each nontrivial column prescribes one quartet, so a conflict is witnessed by two columns. A cherry is a pair of leaves with a common neighbour. A binary tree on five leaves is determined by two disjoint cherries. A nontrivial binary character requires one particular cherry. A quartet requires either one of two disjoint cherries. These are the only possibilities. For the quartet assertion, the path between its two disjoint hulls displays a split with one side a pair. In the graph of two-element subsets of five labels, adjacent for disjointness, each requirement is therefore a vertex or an edge, and we need one edge meeting all requirements. This graph has no triangles or squares. Three disjoint pairs need six labels, and two distinct pairs have at most one common neighbour. Pairwise intersecting requirements share a vertex by triangle-freeness. Otherwise two disjoint requirements admit at most one edge meeting both by absence of triangles and squares. Hence any failure is witnessed by at most three requirements.

**Completing one missing entry.** Suppose a minimal obstruction has at least four columns and a partial split $A|B$ has just one singleton $x$, and $x$ is nonsingleton everywhere else. Any other state meeting $A,B$ and avoiding $x$ forces $x$ onto the side met by its own state. Otherwise both states cross the separating edge. All such forces agree by compatibility of triples. On a proper test retaining this partial split with no force, display $A+x$ and $B+x$ by restriction and identify the copies of $x$. Every other state avoiding $x$ is confined to one side, so either placement is possible. Thus completing $x$ according to the common force, or arbitrarily if none, preserves every proper test. It also preserves incompatibility. This can be repeated for private singletons of this kind. The completed partial split imposes one fixed binary split.

**Two fixed splits.** A minimal four-column obstruction of partial splits on six taxa with two fixed binary splits and two other partial splits must have the following form. The fixed splits each cut off a disjoint pair. Each pair comprises one omitted position from each flexible column. To see this, draw the tree for the compatible fixed splits, using no internal splits except those prescribed. Every display of the fixed splits contracts to this tree. Keep their edges and the pendant edges and contract all other internal edges. A partial split that is compatible with each fixed split has its two hulls either disjoint or meeting at a single vertex. A shared edge would be a conflicting fixed split. In the latter case the partial split groups incident branches at that vertex according to which hull they meet, leaving untouched branches free. Two flexible constraints can be resolved independently unless they use the same vertex. There they conflict precisely when all four branch intersections occur. Indeed, resolving the vertex amounts to displaying both prescribed separations of incident branches. A branch containing prescribed leaves for a separation can be represented at its point of attachment. Four nonempty intersections prevent a common resolution, while an empty intersection permits the two corresponding sides to be separated into disjoint groups. Each fixed edge must be incident there, since otherwise removing it preserves the same conflict. There must be at least four incident branches, including the two fixed ones of size at least two. Six leaves force two pairs and two single leaves. Neither pair can contain a leaf specifying both flexible labels. Otherwise flattening that pair into its two leaves preserves its corner and the other three, so the corresponding fixed edge is unnecessary. Each pair thus consists of one omission from each flexible column. This argument uses at most two omitted taxa per flexible column. With at most one flexible column the same tree argument gives compatibility.

### 3. The path between two private singletons

**Proposition 3.1.** Suppose five complete characters with at most four states form a minimal incompatible family and each has exactly two nonsingleton states. Suppose a column $i$ has two singleton taxa $x,y$ that are nonsingletons in every other column. Suppose also that at least one of those columns distinguishes $x$ from $y$. Then the table is the six-row grid, up to permutations and relabelling.

**Proof.** Let $M,N$ be the two nonsingleton blocks of $i$ and $Z=M\sqcup N$. Call another column separating if it distinguishes $x,y$. Its two nonsingletons have the form $\{x\}\cup L,\{y\}\cup R$ for nonempty $L,R\subseteq Z$. Draw all strict arrows $L\to R$. At most two vertices of $Z$ lie outside $L\cup R$. For a nonseparating column write its nonsingletons as $\{x,y\}\cup D$ and $B$. Join all members of $B$ by undirected equality edges. At most two vertices lie outside $D\cup B$.

Project leaves onto the path from $x$ to $y$ in a display of the other four columns. Each arrow strictly increases position. An equality edge preserves position, since the hull of $B$ avoids the whole path. A directed walk may use equalities in either direction. Call a walk strict if it uses an arrow. There is no strict closed walk.

A second condition on the nonseparating columns is needed. On $Z$ there must be a rooted tree with a cluster containing $B$ and avoiding $D$ for each such column. A cluster is the set of descendant leaves of a vertex. This condition follows by rooting the display at $x$ and restricting to $Z$. The clade can be cut off along the bridge separating $B$ from the opposite hull.

Conversely these conditions suffice. Contract the equality components and use any topological order of the resulting acyclic digraph as successive positions on a new $xy$ path. Attach a separate rooted tree for each component, obtained by restricting the rooted witness to that component. All of each $B$ is in one component, so the corresponding cluster still avoids $D$ and is separated from the path and all outside components. The strict inequalities separate both nonsingleton hulls for each separating column. Singleton leaves cause no further constraint.

#### The four ways to display $i$

A split separating $M,N$ must either put $x,y$ on opposite sides in one of two orders, or isolate one of $M,N$ off the path. In the first case the two sets must occur in the prescribed strict order along the path. This is possible if no equality component is mixed and no arrow goes against the order. In the second case, to isolate $M$, add all equalities inside $M$ and the requirement that $M$ be a rooted cluster. This works precisely when the rooted conditions remain feasible and no strict walk ran from $M$ to $M$ beforehand. The last condition is exactly the absence of a strict cycle after identifying $M$. There is a symmetric test for $N$.

A shortest strict walk from one set to itself has length at most three. Such a walk has no repeated vertex, since a strict cycle is impossible and equality detours can be erased. Pick any strict arrow on the walk. All earlier vertices and all later vertices apart from its two endpoints must be singleton taxa in the supplying column. One choice of nonsingleton side would shorten the walk using a strict arrow and the other would give a strict cycle. Only two singleton taxa are available. When a shortest strict return has length at least two, all internal vertices are of the opposite type, since a strict prefix or suffix would otherwise be shorter.

#### Mixed equality blocks

Suppose a nonseparating column $h$ has a block $B$ meeting both $M,N$. Both orders along the path are impossible. If $D$ meets both sides as well, even $i,h$ are incompatible. If $D$ meets just $N$, only the $M$ cluster is possible. Indeed two rooted clusters that intersect are nested, and a cluster containing $B$ but avoiding $D$ cannot coexist with the full $N$ cluster. Interchange sides if necessary.

First consider this last case, with $D\ne\varnothing$. The rooted conditions with $M$ are feasible by retaining $i$ and all nonseparating columns, a proper subfamily containing $h$. There must therefore be a shortest strict return from $M$ to $M$. Together with $h$ and $i$ it already witnesses failure. Minimality forces exactly three edges supplied by three distinct columns other than $h$. Write the walk as $a,b,c,d$, with $a,d\in M$ and $b,c\in N$. Neither $b$ nor $c$ can belong to $B$. Otherwise use the strict prefix or suffix at that vertex and its equality to $B\cap M$ to witness failure with $h$ and at most two other suppliers.

Choose $e\in B\cap N$. If the first edge is an equality supplied by a block $B'$, then $B'$ is mixed. Its $D'$ must be empty. If it forced $N$ it would conflict with $h$, and if it forced $M$ the three walk suppliers alone would suffice with $i$. Neither $c$ nor $d$ can belong to $B'$, by a shortcut or a strict cycle. These use both possible omissions from $B'$, so $e\in B'$.

If the last edge is strict, its supplier omits $a,b$ and hence uses $e$ on one side. If $e$ is on the left, the arrow $e\to d$ already contradicts the required $M$ cluster with $h$. If it is on the right, $c\to e$ closes a strict cycle through $e,b,c$. If both end edges are equalities, the last supplying block is likewise neutral and contains $e$, and the middle arrow closes a strict cycle. The case with just the last edge an equality follows by reversing the path and interchanging $x,y$. If both end edges are strict, the first supplier omits $c,d$ and the last omits $a,b$. Neither can omit $e$. Unless one of $a\to e$ or $e\to d$ already contradicts the $M$ cluster with $h$, there are arrows $e\to b$ and $c\to e$, again a strict cycle.

It remains to treat the case where every mixed equality block has empty $D$. When tested separately against the original rooted conditions, both cluster choices are feasible. A mixed block with empty $D$ imposes no rooted restriction, and all remaining blocks are contained in one side. Restrict a rooted witness to each side separately and join the roots to obtain both clusters. Thus strict returns are needed on both sides.

Fix one mixed block $B$ with empty $D$. It misses at most two vertices. Each of $M,N$ must have a vertex outside the equality component containing $B$, or its strict return would be a strict cycle. Thus exactly two vertices lie outside $B$, one per side. After contracting $B$ there are only three vertices. If another equality identifies the two outside vertices, any strict arrow between those and the mixed component suffices for both returns. Such an arrow exists since there is a separating column. This uses at most three suppliers including $h$. No equality can identify an outside vertex with $B$. Otherwise there are no further relevant equalities. For both outside vertices to be comparable by strict walks to $B$, two arrows suffice. Take the two direct comparisons if present, or both edges of a two-step comparison. Again at most three suppliers suffice with $i$, contradicting minimality.

#### Homogeneous equality blocks

Assume now that every equality block is contained in one side. Both rooted cluster conditions are feasible by restriction to the two sides and joining the roots. Incompatibility requires direct arrows in both cross directions and strict returns within both sides.

Suppose there is an equality supplier $h$, with $B\subseteq N$ say. Omitting it cannot remove a direct cross arrow. Nor can removing it destroy every strict $N$ return, since a shortest such return has only $M$ internally. Its omission must destroy all strict $M$ returns. A shortest strict $M$ return must therefore have the form
$$a\to b\sim c\to d,\qquad a,d\in M,\quad b,c\in N,$$
with the equality supplied by $h$. Indeed, its end steps have to be strict because the equalities are homogeneous. The two arrows already give both cross directions. Their suppliers cannot supply any internal $N$ arrow, since then three columns with $i$ would suffice. The first arrow’s supplier must omit $c,d$ and the last must omit $a,b$. Any additional vertex of $N$ would have to be on the right of the first and on the left of the last, giving a strict $M$ return without $h$. So $N=\{b,c\}$. A strict $N$ return is now impossible since $b,c$ are joined by an equality. This rules out all equality suppliers.

#### Four directed types

Every remaining column supplies only arrows. If there is no direct $M\to M$ arrow, a shortest strict $M$ return has length two or three. The latter gives all four required types by itself, since the two interior vertices belong to $N$. A two-step return together with a direct $N\to N$ arrow would also suffice. Either would use at most three suppliers. Thus if either internal type is absent, both are absent and there must be walks $a\to b\to c$ and $d\to e\to f$ of types $MNM$ and $NMN$. No three-step walk is possible, since it would alternate and supply all four types. Hence these two walks are vertex-disjoint. Their four arrows have four distinct suppliers by minimality.

In the supplier of $a\to b$, the left is contained in $M$ and the right in $N$, since neither internal type occurs. The vertex $c$ cannot be on the left by acyclicity. The vertex $e$ cannot be on the left because $d\to e\to b\to c$ is impossible, and $d$ cannot be on the right because $a\to d\to e\to f$ is impossible. This requires at least three singletons, a contradiction.

Consequently all four types occur directly. There are exactly four suppliers and each supplies just one type, or three would suffice. The supplier of $M\to M$ omits all of $N$, and conversely, so each side has size two. Opposite cross arrows cannot share an endpoint, since the resulting two-step return and the other internal arrow would suffice. Write them $a\to d$ and $c\to b$, with $M=\{a,b\}$ and $N=\{c,d\}$. Each cross supplier has one vertex on the left and one on the right, as the two directions have nonempty disjoint endpoint sets on each side of size two. The internal arrows must be $a\to b$ and $c\to d$. For example $b\to a$ would give $c\to b\to a\to d$, making the direct $N\to N$ supplier redundant.

Thus the four constraints are exactly the pairs $\{x,u\}\mid\{y,v\}$ for $u\in\{a,c\}$ and $v\in\{b,d\}$. With the fifth constraint $\{a,b\}\mid\{c,d\}$, this is the grid in the order $(a,x,c,b,y,d)$. The remaining labels are forced singletons. $\square$

### 4. Five-column obstructions use all four states

**Theorem 4.1 (full arity).** In a minimally incompatible family of five complete characters with at most four observed states in each, every column has four states.

**Proof.** Choose a counterexample with the fewest taxa, then least sum of observed arities. Every proper taxon restriction is compatible. Otherwise it is still incompatible with all proper column subfamilies compatible and cannot gain states. There are at least six taxa by the five-leaf bound. Each column has at least two nonsingleton states. Every taxon is a singleton in some column by Lemma 2.2. If a column has arity below four, it is binary, has three nonsingletons, or has two nonsingletons and one singleton. We consider these possibilities for a designated column, the pivot.

#### Three nonsingletons and no singleton

Suppose the pivot consists of three nonsingleton blocks $A,B,C$. There are at most eight taxa, since the other four columns supply all singleton occurrences. For each block $U$ call it a possible leaf if its split is unblocked and its table with one marker for the rest is compatible for the four other columns. In a display of the pivot the state tree is a three-vertex path. Both leaves must be possible. Conversely, if all three are possible join their marked displays to a central vertex. For each other column at most one state meets more than one block, because two subsets of size at least two of a three-element set intersect, and a block in their intersection would be blocked. The common state can connect through the centre. The pivot itself can be labelled at the centre arbitrarily.

A failed leaf test has a witness using at most two other columns. A blocker uses one. An unblocked block of size two needs no test and one of size three has only four leaves with its marker. The only other case has size four and the two other blocks have size two each. All four other columns are then partial splits with disjoint pairs of singleton positions. A failure on the five leaves would have a witness of at most three columns. If the required crossing states of this witness intersect pairwise outside the block, attach the marker by Helly in a display of the witness and then restrict. With no blocker, every nontrivial marked constraint sees all exterior taxa except possibly its own two omitted positions in its crossing state. Indeed a noncrossing constraint with two nonsingleton sides represented inside would have no place for four exterior taxa. Thus a disjoint pair of exterior traces requires two disjoint omissions of size two exhausting the exterior. Both corresponding marked constraints are full binary splits. A triple on five leaves containing two full binary splits cannot be minimally incompatible. Two distinct compatible prescribed cherries determine the tree and any requirement consistent with each separately is met, by absence of triangles and squares in the pair graph. Identical splits are redundant. This proves the witness bound.

At most one leaf test can fail. A size-two block can fail only by one direct blocker. Two larger blocks would require sizes $3,3,2$, hence eight rows and four pure partial splits with disjoint omission pairs. The same exterior argument now gives compatibility of an unblocked size-three marked table because its exterior has size five. Thus two failed tests would always use at most three suppliers and contradict four-locality with the pivot.

Suppose $A$ is the unique failed leaf. Form the central table on $A$ with markers for $B,C$. If it were compatible, glue in both possible leaves. The central table must therefore fail. Yet each proper subfamily of it is compatible. In a corresponding display retaining the pivot, if $A$ is central this follows by restriction. If $A$ is a leaf, the marked $A$ display and the absence of blockers at $B,C$ suffice to replace the single exterior marker by two neighbouring leaves. In a column with an $A$-crossing state, only that state or fresh singletons are needed at the two markers. No different state may meet both $B,C$ as it would then block one of those blocks. With no $A$-crossing, the two new leaves may share a fresh state or have separate singleton states. The pivot itself imposes no constraint in this central table.

Thus we have a minimal four-column obstruction on $|A|+2$ taxa. We must have $|A|=4$, $|B|=|C|=2$. Each other column has exactly two nonsingletons and their omission pairs partition the eight taxa. Every central constraint is nontrivial. Neither prescribed side can disappear or shrink to a singleton, since the central constraint would then impose no condition. For each peripheral block, if both taxa are omitted by one column, the marker is free there. Otherwise it is prescribed in all four columns, and two different columns each omit one member of the block. Call the latter case divided. If neither block is divided, any real representatives work. With exactly one divided block, the column omitting the other pair now has a single omitted marker and the two columns each omitting one member of the divided block have one omitted taxon in $A$ apiece. All three are private. Completing these gives at most one flexible column, impossible.

When both blocks are divided the four remaining omissions are distinct taxa of $A$. After completing any single omissions, at least two flexible columns are needed. Thus two columns each omit a pair in $A$, and the other two have no omissions in the central table. By the two-fixed-splits argument the latter isolate two disjoint pairs $P,Q$ in $A$. In the original table these constraints separate $P$ from $Q$ together with one member of each peripheral block, and vice versa. Take a display omitting the pivot. The two allowed regions for each marker intersect on the open bridge of $[P],[Q]$. Each meets the hull of its own peripheral block. In each fixed split both markers extend the same side. The union of the two extensions therefore still avoids the opposite hull. In each flexible column the entire peripheral block has one label, so each marker attaches in the original hull of its label. Adding the markers simultaneously gives a display of the central table, a contradiction.

#### Binary pivot

A minimal incompatible marked table must involve the four other columns. By the five-leaf bound the larger side has at least five real taxa. There are at most eight in total. If all four other columns are partial splits, Proposition 3.1 applies. Indeed at least seven distinct rows use at most eight singleton occurrences, giving at least six rows private to those four columns and hence a private pair. Two private singleton rows in one column cannot agree in all other columns. Otherwise remove one, display the restriction, and add the removed row beside its partner, assigning the different singleton value there. The path proposition would give exactly six taxa, a contradiction.

If any other column has at least three nonsingletons, there must be exactly seven taxa, since one of the eight singleton slots is lost. The pivot separates $A$ of size five from $B$ of size two. Exactly one other column $h$ has three pairs and one singleton. The three remaining columns are partial splits each with two omissions. Every singleton position is private. No column blocks the pivot. On $A$ with marker $b$ representing $B$, all four constraints are essential. If both members of $B$ are omitted by the same partial split, a real representative of $B$ works everywhere, so this cannot happen.

**Both members omitted by partial splits.** Here $h$ pairs the members of $B$, as two crossing pairs would block the pivot. Hence it becomes a partial split with free marker $b$ and one further omission. The two columns each omitting one member of $B$ now have one private omission each. Complete them. By the two-fixed-splits argument they isolate two pairs formed from the omissions of $h$ and the remaining flexible column. Thus one pair is $\{b,t\}$ and the other pair does not contain $t$. The two completed sides containing $b$ both contain $t$. They still do so in the original columns because the completed positions are disjoint from the four flexible omissions. The two required regions therefore intersect at $t$ and each meets $[B]$ in a display of the four original columns. Choose the marker in their common intersection with $[B]$. The remaining partial split is constant on $B$, and $h$ leaves the marker free. This gives the forbidden marked display.

**One member omitted by $h$.** Write $B=\{b_1,b_2\}$, with $h$ isolating $b_1$ and pairing $b_2$ with $a\in A$. The partial split $g$ omitting $b_2$ has one other omission $z$ on $A$. The last two partial splits $f,e$ are constant on $B$. In the marked table $h$ consists of three pairs. Complete the one private omission in $g$. In a minimal four-column obstruction on six leaves this fixed split must isolate a pair $P$. Otherwise the remaining three constraints are compatible on both marked sides by the four-leaf bound, since no direct blocker is possible. Moreover the three-constraint failure on the larger marked side requires that the two members of $P$ cannot be replaced by one real representative. The column $h$ must pair them since distinct pairs would block the split. Thus $f,e$ must respectively omit different members of $P$ and prescribe the other. This puts $P$ entirely in $A$ and excludes $a,z$. In particular the original $g$ already had $P$ as its prescribed side, since both of its prescribed sides have size at least two.

Write $T=A\setminus(P\cup\{a\})$, the remaining pair of $h$. If $a\ne z$, use the three connected sets $[B]$, $H=[\{a,b_2\}]$ and the allowed marker region of $g$. They meet pairwise at $b_2,a,b_1$, so Helly gives the marked display. Suppose $a=z$. In a display of the original four columns the hulls
$$[P],\qquad H=[\{a,b_2\}],\qquad G=[T\cup\{b_1\}]$$
satisfy $[P]\cap H=[P]\cap G=\varnothing$. If $H,G$ lie in the same component off $[P]$, the marker can be placed at $b_2$ for both columns. Otherwise their connecting path goes through $[P]$. Each of $f,e$ groups the two taxa of $B$ together, omits one member of $P$ and one of $T$, and specifies all remaining taxa. Its side away from $B$ contains at least two of the three remaining taxa, one from each of $P,\{a\},T$. Any path between two of these three meets $[B]$. Indeed the bridges from $H$ to $[P]$ and from $G$ to $[P]$ are both on the $b_2$ to $b_1$ path. This contradicts the display of $f$. The binary case is excluded.

#### Two nonsingletons and one singleton

Write the pivot as $A,B,\{x\}$ with $|A|,|B|\ge2$.

If $x$ is private, the completion argument of Section 2 gives a choice to absorb $x$ into $A$ or $B$ preserving all proper tests. This contradicts minimal arity, since a display after a merger would allow restoration of the singleton on a pendant leaf. So $x$ is also a singleton elsewhere.

When all five columns are partial splits there are at most nine singleton occurrences. If $N\ge7$ the number of private taxa is at least $2N-9\ge5$. No private taxon belongs to the single singleton position of the pivot. Hence some other column contains two private singletons. They must differ in another column, since otherwise one could be inserted beside the other in a display of a proper taxon restriction. Proposition 3.1 gives six taxa, a contradiction. Thus with at least seven taxa some other column has at least three nonsingletons. There are at most eight singleton occurrences. As $x$ occurs twice or more, $N\le7$. At seven taxa there is exactly one other singleton occurrence of $x$ and every other row is private. The four other columns consist of one column with three pairs and one singleton, called the matching column, and three partial splits with two omissions each.

#### The two marked tests

Test each of the two splits $A\mid(B+x)$ and $B\mid(A+x)$ on the $A$ side in the first test and the $B$ side in the second. Denote the two tests by $T_A,T_B$. The test $T_A$ fails immediately if some other column has two states crossing $A$. Otherwise display the other columns on $A$ with a marker for $B+x$. The marker takes the unique crossing state, or a fresh singleton if there is none. Use the analogous rule for $T_B$. These tests can be made on any subset of the four other columns.

Any display retaining the pivot exposes at least one of the two splits, according to the side of $x$ along a separating edge of the $A,B$ hulls. The corresponding one-sided test must pass. If both tests pass, both placements are possible. To see this, join the two marked trees by their marker attachment points and put $x$ on a pendant edge at the middle of the join. A state meeting both $A,B$ connects across the join. If it avoids $x$, the state of $x$ is then a singleton, since otherwise one of the tested sides would be blocked. A nonsingleton at $x$ meeting only one side can reach the new leaf along the join from that side’s marker attachment. These rules give disjoint hulls within each column. Either choice of side for $x$ now works for the pivot.

Consequently both tests must fail for the full set of other columns. Indeed, if $T_A$ passes it also passes on every subset. Each proper test retaining the pivot then permits $x$ on the $B$ side. If $T_B$ fails there, only that placement is possible. If both pass, use the preceding construction. The same merger works on every proper test, contrary to minimal arity.

Pick a minimal witness to each failure. Their union must include all four other columns, since otherwise the pivot and the union would already fail. A side of size two needs one supplier, a direct blocker. A side of size three needs at most two, and a side of size four at most three, by the four- and five-leaf bounds.

A nondirect failure on a proper subset of suppliers must include another column in which $x$ is a singleton. Indeed a display with the pivot exists on this subset. For a failure of $T_A$ it places $x$ on the $A$ side. No state avoiding $x$ can meet $A,B$ in a column where $x$ is nonsingleton. That would either block $A$ directly or force $x$ to the other side. In the absence of a singleton at $x$, the actual restriction to $A+x$ would therefore realize the marked table. The argument for $B$ is symmetric.

At six taxa the side sizes are two and three, giving at most three suppliers in all. At seven taxa with side sizes three and three, both witnesses must use two suppliers. Both then include the same column with singleton $x$, again too few. It remains to consider $|A|=2, |B|=4$.

#### The last seven-row case

The $A$ failure is direct, from one column $F$. The $B$ failure is a minimal three-column obstruction on five leaves, with the three other suppliers. It contains the unique other column $J$ with singleton $x$. Write $A=\{a,b\}$. Two states of $F$ cross $A$, so one of them contains $x$ and meets $A$ but misses $B$, since two states cannot meet both $A,B$. The other must meet $B$. As the first has no other available element, its state is $\{x,a\}$ after naming $a,b$. All omissions in $F$ belong to $B$. The other three suppliers cannot directly block $A$ because they must admit the $A$ split with the pivot. None blocks $B$ by minimality of the triple. In these three columns any state crossing $A,B$ and avoiding $x$ must therefore belong to $J$. Such a state in $J$ is necessary, since otherwise $x$ itself represents the marker of $T_B$.

The matching column cannot be $J$. A matching on $A\cup B$ has an even number of pairs crossing $A,B$ and here exactly one is needed. Each of the remaining partial splits on the failed marked table must have both sides represented by at least two positions. Its marker is prescribed and it omits at most one member of $B$. In $J$ the marker side contains all nonomitted members of $A$. In a partial split of the triple other than $J$, the marker side contains $x$ and all nonomitted members of $A$. Otherwise the other prescribed side would cross $A,B$ without $x$.

If $F$ is the matching column, the other three are partial splits. The two marker states outside $J$ intersect at $x$. All three required states cannot intersect pairwise, by Helly in a display of the other columns. Thus $J$ and one of these two states are disjoint, so their omissions cover $A$. As every member of $A$ is private, the last partial split omits two members of $B$. It cannot be nontrivial on $T_B$, a contradiction.

Hence $F$ is a partial split. Name the matching column $H$ and the remaining partial split $G$. Write the prescribed groups of $F$ as
$$\{x,a\}\mid\{b,p,q\},\qquad B=\{p,q,u,v\}.$$
The two omissions of $F$ are $u,v$. Exactly two more singleton occurrences in $B$ remain, one for $p$ and one for $q$.

If $H$ pairs $x$ to one member of $A$, the other member $w$ of $A$ must be its singleton since no non-$x$ pair can cross $A,B$. Then $H$ pairs the four members of $B$ internally. Both $J,G$ must omit one member of $B$ apiece, so $J$ covers all of $A$ and $G$ covers $w$. Use $w$ as real representative for their marker. The matching column gives a singleton marker, so the restriction works there too. This contradicts failure.

Thus $H$ pairs $x$ to some $r\in B$, pairs $a$ to $b$, and leaves one member of $B$ singleton, say $p$. Its last pair is $B\setminus\{p,r\}$. One of $J,G$ omits $q$ and the other omits no member of $B$. In the failed five-leaf table this gives two quartets and one full split.

##### A five-leaf constraint

In a minimal failure consisting of one full split and two quartets on five leaves, the cherry prescribed by the full split consists exactly of the two taxa omitted by the respective quartets. Indeed if a quartet omits neither cherry member, it must pair the cherry to be compatible with the split, hence would be redundant. If both omit the same member, both quartets are on the same four leaves, so either identical or conflicting. After collapsing the cherry, the two quartets must prescribe different pairings of the remaining four leaves. Otherwise the collapsed tree realizes all three.

Apply this with the cherry $\{p,q\}$. With $m$ denoting the exterior marker, the quartet from $H$ pairs $m$ with $r\in\{q,u,v\}$. The other quartet pairs $m$ with $s\in\{p,u,v\}$. The choices differ after identifying $p,q$.

##### The final contradiction

Take a display of $F,H,J,G$, which exists after omitting the pivot. Cut an edge separating $\{x,a\}$ from $\{b,p,q\}$ in $F$. The $a,b$ path of $H$ crosses this edge, so its other two pairs stay on single sides. Consequently $r\ne q$. Rename $u,v$ to take $r=u$. Then $u$ is with $x,a$ and $v$ is with $q,b,p$. The other quartet has $s=p$ or $s=v$.

If this quartet comes from $G$, its marker state contains $x$ and $s$, which are on different sides. If it comes from $J$, the omitted positions of $J$ are $x,q$, so both $a,b$ lie in its marker state and that state again crosses. In both cases the opposite state contains $u$ and the remaining member of $\{p,v\}$, so it crosses as well. This is impossible in a display. This excludes the last case and proves Theorem 4.1. $\square$

### 5. What can recur after a column deletion?

Suppose Theorem 1.1 fails. A **first failure** is a five-local incompatible family minimizing, in order, the number $k$ of columns, the number $N$ of taxa and total observed arity. Every proper column subfamily and every proper taxon restriction is compatible. We have $k\ge6$. Every column has at least two nonsingletons. Lemma 2.2 applies. Its proof also supplies the connected graph of states avoiding any chosen taxon.

An **omission** deletes one column. An omission permits a split if at least one display of the remaining columns exposes it. For a specified merger in column $i$, count only omissions outside $i$ and ask whether the modified remaining family has a display. Count each omitted column once, regardless of how many displays work.

**Lemma 5.1 (omission bounds).** A fixed merger of a singleton into another state is permitted by at most three omissions. A fixed nontrivial split is permitted by at most four omissions.

**Proof.** The merged family is incompatible, since the singleton could be restored on a pendant leaf. By arity minimality the merged family fails five-locality. A minimal incompatible test of at most five columns must include the modified column. It has at most three states, so Theorem 4.1 rules out a test of size five. Only the at most three other columns of this test can be omitted to permit the merger.

Suppose five omissions permit a fixed nontrivial split $P\mid Q$. Every column appears in some such display, hence has at most one state meeting both sides. Call such a state crossing. Form the marked restriction to $P$ by adding one marker for $Q$. In each column assign it the crossing state when present, and otherwise a fresh singleton. In the latter case at least one original state was lost, so arity remains at most four. Form the other marked side symmetrically.

Any test of at most four columns on a marked side has a display. Choose a split-exposing omission outside the test and replace the opposite side by the marker at the cut. If some five columns fail on a marked side, Theorem 4.1 forces all five columns to have four states on this side. In a crossing column all four occur without the marker, so every opposite taxon must have the crossing value. In a noncrossing column three occur without the marker, leaving only one possible opposite value. A single real taxon from the other side can consequently replace the marker in all five columns up to relabelling. This contradicts five-locality of the original table.

Both marked restrictions are five-local and have fewer taxa. Minimality gives displays on both. Join the attachment points of their marker leaves and remove the markers. Every crossing class connects through the new edge, and all other classes stay on their own sides. This would display the entire table. $\square$

#### A restriction on connected incidences

**Lemma 5.2.** For $k\ge7$ a connected incidence has no vertex of degree two.

**Proof.** By Lemma 2.1 the completed incidence equals the observed incidence. For such a vertex in one column, its two neighbours in the other would have adjacent joint regions inside the connected region of that vertex. The transition exposes a fixed split. Indeed, deleting the degree-two vertex separates the incidence tree into two parts. The joint regions for all edges on each side, including its boundary edge, form a connected set by connectedness of the state regions. Thus the split of the opposite states is determined by the observed incidence. At least five omissions retain the pair. A nontrivial split contradicts the split bound. If a side consists of one taxon, its opposite-column state is a singleton, and its region can be merged across the transition into the fixed neighbouring state in at least five omissions. This contradicts the merger bound. $\square$

### 6. A reduction to six leaves

Throughout Sections 6–8 assume that a first failure has six or seven columns.

**Lemma 6.1 (three columns).** Suppose three columns, called the core, are constant on each block of a partition into six nonempty sets. Assume the following conditions.

1. For every nonsingleton block $W$, the core states avoiding $W$ connect the complementary taxa by their cliques.

2. After replacing each block by one leaf, the core permits at most two binary tree shapes with those six labelled leaves.

Then these three columns cannot occur in a first failure.

**Proof.** In every core display the hulls of the core states avoiding $W$ form a connected union spanning its complement, disjoint from $[W]$. Indeed each such hull avoids the core state containing $W$ in its column. Thus all six block splits are exposed. Call columns outside the core exterior columns.

#### Marked blocks

Each exterior column can have at most one state crossing the split of $W$, by displaying it with the core. On $W$ with a marker for its complement, core columns impose no condition. A failure here would have to use all $k-3$ exterior columns, since omitting one exterior column permits a display retaining the core. Each exterior column must then have at least two nonsingleton states in this marked table. It needs at least three actual taxa in $W$ for those states and can supply at most $|W|-3$ global singleton occurrences there. A global singleton contributes no member to a nonsingleton state in the marked table. All taxa of a nonsingleton $W$ require singleton occurrences outside the core by the singleton lemma. A one-taxon block is automatic.

Say a column needs a choice of representative if it has a crossing state but some taxon outside the block lacks that state. There must be at least two such columns in a failed marked block. With at most one, choose one actual outside taxon in its crossing state, or any outside taxon when there is none. The actual restriction then gives the marked table.

For $k=6$, a column needing a choice has at most three states on $W$. At least two of these must represent the two nonsingleton classes of the marked table. Thus each of two such columns supplies at most one singleton inside $W$, and the third supplies at most two. It follows that $|W|\le4$. But then each of the three exterior columns contributes at most $|W|-3$ singletons, fewer than $|W|$ in total.

For $k=7$, use the degree-two exclusion in Lemma 5.2. A column needing a choice cannot have exactly three states on $W$. Otherwise its one remaining state is outside $W$, and outside taxa are partitioned between this remaining state and the crossing state. By connectivity outside the block some core state avoiding $W$ meets both. In the pair incidence, the core state containing $W$ meets the three states on $W$, and the core state just found joins the fourth to the crossing state. This last core state has degree exactly two in a connected incidence, a contradiction. Thus a column needing a choice has at most two states on $W$ and supplies no singleton there. The two remaining columns supply at most four singleton occurrences. Again $|W|\le4$, when even those two columns can supply at most $2(|W|-3)<|W|$.

#### The six leaves

Replace the blocks by leaves. For each exterior column label a leaf with the crossing state of its block, or its own fresh singleton when there is no crossing state. These labels are fixed by the data. They are used only for compatibility on the auxiliary six leaves. They need not respect an arity bound there. Pruning a display of the core and any retained exterior columns to the block boundaries gives a display on these six leaves. A single-taxon block uses its observed label up to renaming a singleton.

If neither available shape works for all exterior columns, choose one rejecting exterior column per available shape. The core and at most two exterior columns are compatible by five-locality, yet contracting their common display would give an available shape passing the chosen tests. This contradiction gives a common shape. Replace its leaves by the marked block displays, gluing along the marker edges. Crossing labels agree at the joins. All other labels can be retained on their own side after the unused marker leaves are removed. This gives a full display, proving the reduction. $\square$

### 7. A column with two singletons

**Proposition 7.1.** In a first failure with $k=6$ or $7$, neither singleton in a column with two singletons is private.

**Proof.** Suppose a column $i$ has blocks $A,B,\{x\},\{y\}$ with $|A|,|B|\ge2$ and $y$ private. There is no restriction on the other occurrences of $x$. We derive a contradiction.

In each omission retaining $i$, an edge separating $[A]$ and $[B]$ gives a placement $AA,AB,BA$ or $BB$, recording the sides of $x,y$ in that order. Each letter permits the corresponding merger, since the enlarged hull avoids the opposite class and other singleton leaves. Conversely a display with the merger exposes such a separating edge. Among the $k-1$ omissions each choice for either taxon must occur in at least $k-4\ge2$ omissions. Otherwise the other choice occurs in more than three.

No column has two states meeting both $A,B$. If one state spans $A,B$, a different state containing $x$ or $y$ cannot meet $A$ or $B$. For example, if this different state contains $x$ and meets $A$, placing $x$ on the $B$ side would force two states across the cut whenever this column is retained. Only one omission could then permit that choice.

Classify the other columns. In a column isolating $x$, no state avoiding $y$ spans $A,B$, because the state of $y$ must meet at least one of those sides. In every remaining column both $x,y$ are nonsingletons. If they differ, each of their states meets exactly one of $A,B$. If they agree, the only way a different state can span $A,B$ is that $\{x,y\}$ itself is a state.

| Type | Sides met by the two states | Placement ruled out |
|---|---|---|
| $U$ | $A,A$ | $BB$ |
| $V$ | $B,B$ | $AA$ |
| $P$ | $A,B$ | $BA$ |
| $Q$ | $B,A$ | $AB$ |
| $S$ | The pair is a state separate from a state spanning $A,B$ | $AB,BA$ |

The other columns in which $x$ is a nonsingleton keep $x,y$ together and every other state is confined to a single side. Call these neutral. At least one of $U,V,P,Q$ occurs. Otherwise $x$ is isolated in the graph of states avoiding $y$.

#### A mixed placement

Placement $AB$ is possible whenever each retained column other than $i$ isolates $x$, is neutral, or has type $U$ or $P$. On $A\cup\{x\}$ with marker $y$ for the opposite side, the actual restriction to $A\cup\{x,y\}$ works. On $B\cup\{y\}$ with marker $x$, start with the restriction to $B\cup\{y\}$. Put the marker beside $y$. A neutral column and a $U$ column require the marker to copy $y$. A $P$ column requires a singleton. A column isolating $x$ requires a copy of $y$ if the state of $y$ reaches $A$, and otherwise a singleton. These choices can all be made independently. Column $i$ imposes no condition on either marked side. The restrictions used here are proper, and joining the marked displays gives the claim. Exchanging $A,B$ gives the corresponding $BA$ statement for columns isolating $x$, neutral columns and columns of type $V$ or $Q$.

#### Pairs that exclude the two mixed placements

Choose actual columns $h,g$ of types $P,Q$ or $P,S$ or $Q,S$. Each such pair forces the two taxa to the same side when $i$ is present. The pairs $U,S$ and $V,S$ even prescribe which side.

When $h$ has type $P$, denote by $a$ the part of its $x$-state in $A$ and by $b$ the part of its $y$-state in $B$. For $g$ of type $Q$, let $c$ be its $y$-part in $A$ and $d$ its $x$-part in $B$. For $g$ of type $S$, let $c,d$ be the two traces of its spanning state. All four sets are nonempty. If $a\cap c\ne\varnothing$, placement $AA$ is impossible. For $P,Q$, the states at $x$ meet and the states at $y$ meet. The intersection in $A$ gives a third joint label. In placement $AA$, the two states extending from $x,y$ into $B$ would both traverse the cut, giving the fourth label of an incidence four-cycle, contrary to Lemma 2.1. For $P,S$, the same four labels come from $x$, $y$, the intersection and the common cut of the $P$ state at $y$ and the spanning $S$ state. Similarly $b\cap d\ne\varnothing$ excludes $BB$. Both placements cannot be excluded since three columns are compatible.

We first exclude the alternative in which both intersections are empty. The case $Q,S$ follows by exchanging $A,B$.

Suppose $a,c$ are disjoint in $A$ and $b,d$ are disjoint in $B$. There are at most two additional states of $h$, necessarily the nonempty blocks $A\setminus a$ and $B\setminus b$, since no additional state spans the two sides. For $g$ these are $A\setminus c$ and $B\setminus d$. The spanning state of $S$ uses $c,d$ when $g$ has that type. In the observed incidence of $h,g$ the six classes $x,y,a,b,c,d$ give six distinct edges on eight state vertices in two components. Any remaining taxon in $A\setminus(a\cup c)$ or $B\setminus(b\cup d)$ joins these components. The observed incidence would then be connected, so every joint label on a display would have to occur in the data. But either placement $AA$ or $BB$ forces at the cut one of the absent joint labels corresponding to $b\cap d$ or $a\cap c$, respectively. Hence there are no remaining taxa.

Use a letter for its whole block and juxtaposition for union. The core of three columns is one of the following two families.

| Column | First block | Second | Third | Fourth |
|---|---|---|---|---|
| $i$ | $ac$ | $bd$ | $x$ | $y$ |
| $h$ | $ax$ | $by$ | $c$ | $d$ |
| $g$ of type $Q$ | $dx$ | $cy$ | $a$ | $b$ |
| $g$ of type $S$ instead | $xy$ | $cd$ | $a$ | $b$ |

Here are chains connecting the complement of each nonsingleton block by core states avoiding it. Consecutive blocks in a chain are contained in such a state.

| Omitted block $W$ | Type $Q$ | Type $S$ |
|---|---|---|
| $a$ | $c,y,b,d,x$ | $c,d,b,y,x$ |
| $c$ | $a,x,d,b,y$ | $a,x,y,b,d$ |

Exchange $a,b$ and $c,d$ and $x,y$ simultaneously for the other two chains.

The core has at most two possible binary displays on the resulting six leaves, at most one for each of $AA,BB$. For $AA$, $bd$ is a cherry. Collapse it to a leaf $z$ and root at $z$. The column $h$ forces the rooted triple $ax\mid y$. Type $Q$ adds $cy\mid x$, so the two rooted branches are $ax$ and $cy$. Type $S$ adds $xy\mid c$, giving the rooted order $(((a,x),y),c)$. The other placement is symmetric. These statements bound the number of shapes. Existence of both is unnecessary.

Lemma 6.1 now excludes these configurations. Thus each actual pair listed above forces a single common side for $x,y$.

Call a pair that leaves just one placement forcing. Each forcing pair fixes the mergers of both taxa in all $k-3$ omissions retaining the three columns. This is impossible for $k=7$. For $k=6$ it exactly saturates the three-omission bound for each of these mergers. Two different forcing pairs cannot choose different sides, since together with $i$ they use at most five columns. They cannot choose the same side either, since their two different sets of three omissions have union of size at least four.

If an $S$ occurs, there is exactly one $S$ and exactly one of the distinguishing columns $U,V,P,Q$, since a distinguishing column exists and every such pair is forcing. Omit $S$. The mixed-placement construction applies, choosing the side of $x$ that its distinguishing state meets. The resulting mixed placement repeats one of the two saturated mergers in another omission. This is impossible.

If both $P,Q$ occur they are unique. No $U$ or $V$ can be present. Such a column either contradicts the forced placement when retained, or excludes the opposite placement required when either member of the pair is omitted. Omit $Q$. The mixed-placement construction gives the same contradiction.

#### A pair that fixes just one merger

Suppose a $P$ occurs. There is no $Q$ or $S$. If there is no $V$, placement $AB$ works for the entire family. Hence choose an actual $P$ and $V$. Together they exclude $BA,AA$, so $y$ must be on the $B$ side throughout the $k-3$ omissions retaining $i$ and this pair. For $k=7$ this is impossible, and for $k=6$ it saturates the three-omission merger bound. In the latter case there cannot be a second $V$, since a different pair would force the same merger in an additional omission. But omitting the unique $V$ allows $AB$ by the mixed-placement construction. This repeats the saturated merger. Hence no $P$ occurs and symmetrically no $Q$ occurs.

Now both $U,V$ must occur, since the absence of either allows a mixed placement.

#### Two states reaching each side

Choose a column of each type $U,V$ and take a binary display of them with $i$. Project the other taxa to their attachment points on the path from $x$ to $y$. The two disjoint $U$ hulls at $x,y$ reach $A$, so $A$ has at least two distinct projections. The interval between its extreme projections is precisely the part of the path in $[A]$. The same holds for $B$ using $V$. The two intervals are disjoint.

If $A$ comes first along the path, the $V$ state at $x$ reaches $B$ and covers the $A$ interval. If $B$ comes first, the $V$ state at $y$ covers it instead. The states of $V$ containing taxa of $A$ must therefore lie off the path. Indeed their hulls lie in $[A]$ since they are confined to $A$, and cannot meet its path interval. Each such state has only one projection. At least two are needed, and exactly two are available. Thus these two $V$ states partition $A$ at its two projection points, and the $V$ states at $x,y$ exhaust $B$. The symmetric assertion holds for $U$.

In particular the $U$ states at $x,y$ partition the taxa of $A$ into two nonempty sets, with every projection in the first strictly preceding every projection in the second. These sets must therefore coincide with the two $V$ states on $A$. The same reasoning applies on $B$. We obtain this third core.

| Column | First block | Second | Third | Fourth |
|---|---|---|---|---|
| $i$ | $ac$ | $bd$ | $x$ | $y$ |
| $U$ | $ax$ | $cy$ | $b$ | $d$ |
| $V$ | $bx$ | $dy$ | $a$ | $c$ |

Outside $a$ use the chain $c,y,d,b,x$. Outside $c$ use $a,x,b,d,y$. Interchange $a,b$ and $c,d$ simultaneously to cover the other two blocks. On six leaves the projection orders are $x,a,c,b,d,y$ or $x,b,d,a,c,y$. Four distinct internal attachment positions on a binary path determine the entire tree. Lemma 6.1 applies again.

This finishes the proof that no singleton in a column with two singletons can be private. $\square$

### 8. Counting the remaining taxa

**Proposition 8.1.** A first failure cannot have six or seven columns.

**Proof.** Write $d$ for the number of columns with two singletons and $u$ for the number with one. By Proposition 7.1, each of the $2d$ occurrences in columns with two singletons is at a taxon that occurs as a singleton at least twice. Only the $u$ other positions can be private. If $p$ counts private taxa, the singleton lemma gives

$$2N-p\le 2d+u,\qquad p\le u,\qquad N\le d+u\le k.$$

A column $A,B,\{x\}$ with just one singleton cannot have that occurrence private. Indeed, in that case any state avoiding $x$ and meeting both $A,B$ would force one side for $x$ whenever the supplier is retained, since the supplier's state at $x$ is nonsingleton. This contradicts the merger count. Without such a state the graph of states avoiding $x$ is disconnected.

#### Six or fewer taxa

With at most six taxa a single-singleton column has only two nonsingleton classes. Thus no private occurrence is possible, so $N\le(2d+u)/2$. If there is no double-singleton column, $2N\le k\le7$, impossible by the five-leaf bound. A double-singleton column needs at least six taxa, so $N=6$. Choose one such $i$ with singletons $x,y$. Some other column $j$ isolates $x$.

If it also isolates $y$, the two quartets on the four remaining leaves are identical or incompatible. Neither is possible. If $j$ has only the singleton $x$, its two other blocks are $C,D$, with $y\in C$. If $D$ meets both two-element blocks of $i$, the state $C$ meets at least one of them and this forces $y$ onto that side when $j$ is retained. Otherwise $D$ equals one whole two-element block, and $j$ already implies $i$. Both conclusions are impossible.

The remaining possibility is covered by the following observation, also needed at seven taxa.

#### Exactly one shared singleton

Suppose $i$ has singleton pair $x,y$ and $j$ has singleton pair $x,z$, with $y\ne z$. Write $A,B$ for the other states of $i$, with $z\in A$, and $C,D$ for those of $j$, with $y\in C$. Then $B\cap D=\varnothing$.

To see this, restrict the two-by-two incidence to the taxa outside $x,y,z$. All four states occur. If $B\cap D$ were nonempty and exactly three corners occurred, the missing corner could be filled by one merger. Use $y$ for a missing entry of the $C$ column, or $z$ for $A\cap D$. The resulting four-cycle makes this merger impossible whenever both columns are retained, contradicting the at-least-two count. With two occupied corners, $B=D$ and $A\cap C$ is nonempty. Then $[A]\cup[C]$ is connected and avoids $[B]=[D]$ in every display retaining both. This permits $y$ to merge into $A$ in $k-2\ge4$ omissions. Four occupied corners are impossible by pair compatibility. This proves the observation.

Both $B,D$ have at least two taxa, ruling out the remaining six-taxon case. At seven taxa they are disjoint pairs exhausting the four taxa outside $x,y,z$.

#### Seven taxa

Here $k=7$ and the count at the start of this section is tight. Every column contains at least one singleton. The singletons of single-singleton columns are private, so these columns consist of three pairs and one singleton. Every double-singleton column has two other states of sizes two and three. The graph with one edge per singleton pair has degree two on its incident vertices. The equality count shows that every repeated singleton occurs exactly twice. Thus its components are cycles, including a possible pair of parallel edges. For each singleton of a double-singleton column, the two possible mergers occur in exactly three omissions each and never in the same omission, because their union covers all six.

##### Cycles of length at least three

Write the consecutive vertices as $v_0,\ldots,v_{\ell-1}$ with subscripts modulo $\ell$. Let $D_j$ be the two-element state of the column omitting $v_j,v_{j+1}$. The shared-singleton observation gives

$$D_j\sqcup D_{j+1}=X\setminus\{v_j,v_{j+1},v_{j+2}\}.$$

For $\ell=3$ this alternates complementary pairs on the same four taxa an odd number of times. For $\ell\ge4$, comparing consecutive equations gives $v_{j+3}\in D_j$ and $D_{j+2}=(D_j\setminus\{v_{j+3}\})\cup\{v_j\}$. Also $v_{j-2}\in D_j$ by reversal. For $\ell=4$, $v_{j+3}=v_{j-1}$ is forbidden by the preceding equation for $D_{j-1},D_j$. For $\ell=5$, $D_j$ consists of $v_{j+3}$ and one taxon outside the cycle. The recurrence propagates this same outside taxon by steps of two, contradicting disjointness of adjacent pairs. For $\ell=6$, $D_j=\{v_{j+3},v_{j+4}\}$ contradicts the recurrence at $j+2$.

For $\ell=7$ write the indices for the taxa. Column $0$ has singleton pair $0,1$ and blocks $\{3,5\}$ and $\{2,4,6\}$. Column $3$ has blocks $\{6,1\}$ and $\{0,2,5\}$, with singletons $3,4$. Its latter block spans the two blocks of column $0$. Its former meets $\{2,4,6\}$ and contains $1$. Hence $1$ cannot merge into $\{3,5\}$ whenever column $3$ is retained. This is impossible.

##### Parallel edges

Suppose two columns omit $x,y$. On the five remaining taxa their prescribed pairs $L,R$ are disjoint, since they are compatible and distinct. Write $w$ for the remaining taxon. No other column isolates either $x$ or $y$. The connected graph of states avoiding $y$ therefore gives another column $h$ distinguishing them, with both of their states nonsingleton.

Fix $L$ and put $Z=X\setminus(L\cup\{x,y\})$. We use the following restriction. If an $h$-state other than the one at $x$ contains $L$, and the state at $x$ contains some $z\in Z$, then $x$ cannot have $L$ as its sole possible merger in a display retaining this pair of columns. The path from $x$ to $z$ lies in the $h$-state at $x$, avoiding $[L]$. Together with $[Z]$ it permits merging $x$ into $Z$. Since the two mergers never coexist in one omission, merging $x$ into $L$ would be confined to the omission of $h$. Yet it is needed in three omissions. The same rule applies to $y$ and to $R$.

Neither of the two $h$-states at $x,y$ can meet both $L,Z$. Otherwise the other state meets at least one of those sides and forces its taxon onto that side by the two-crossing argument. The same holds for $R$ and its complement among the five. Thus the additional taxa of each of the two $h$-states lie in a single cell $L,R$ or $\{w\}$. Neither can contain all of $L$ or all of $R$, by applying the preceding restriction to the other taxon. Each therefore contains exactly one additional taxon.

No other nonsingleton $h$-state can meet $L$. If it contains $L$, apply the restriction to $x$. If it meets only one member of $L$, it spans $L,Z$. At least one of $x,y$ has its partner outside $L$, forcing that taxon to the outside. The argument for $R$ is identical. But a nonsingleton state disjoint from $L,R,\{x,y\}$ cannot fit in $\{w\}$. The two states at $x,y$ use only four taxa, leaving three singleton labels, more than four states in total. This excludes parallel edges.

##### No double-singleton column

The seven columns must now be near-perfect matchings with distinct singleton positions. In a binary display of an omission, each cherry must occur as a pair in at least four of the seven columns. Disregard the omitted column and the two columns isolating its leaves. All remaining columns pair both leaves, and two different partners would make the two paths meet at the cherry's parent. Two candidate cherries sharing a leaf would occur together in a column by pigeonhole, which is impossible. Hence there are at most three candidate cherries. Each cherry split is permitted by at most four omissions, giving at most twelve cherry occurrences if one display per omission is chosen. But each of seven binary trees has at least two cherries, requiring fourteen. This finishes the proof. $\square$

### 9. Eight or more columns

**Proposition 9.1.** A first failure cannot have $k\ge8$ columns.

**Proof.** No column has just two nonsingleton states $A,B$. Such a column would have a singleton $t$, since a binary column would impose a nontrivial split in all $k-1$ omissions retaining it, contrary to Lemma 5.1. In every omission retaining the column, follow a path from $t$ until first reaching one of the two nonsingleton hulls. The path cannot be obstructed by another singleton leaf. Hence $t$ can be merged into the first state reached, by enlarging its hull along the path. Lemma 5.1 allows at most $3+3=6$ omissions, whereas $k-1\ge7$. Thus every column has at least three nonsingleton states and at most one singleton.

A state crosses a set if it meets the set and its complement. Say that a class $A$ is **blocked** if two states of one other column cross $A$. We first exclude blocked classes.

#### Bridges of state hulls

Fix a display. The bridge of two disjoint subtrees is their unique shortest connecting path. Every connected set meeting both contains the entire bridge. Disjoint hulls spanning complementary taxon sets therefore expose the corresponding split.

Let $Z$ be a state in column $g$. Say that it touches a state $L$ of $i\ne g$ if $[Z]$ meets $[L]$. Touching does not require a shared taxon. No other state of $g$ can have taxa in two distinct touched states of $i$, since its hull would share their bridge with $[Z]$. A touched state with no taxon of $Z$ must contain taxa from at least two other $g$-states. Confinement to one would put its hull inside a region disjoint from $[Z]$. Two such touched states would require four distinct states besides $Z$. We have proved the following restriction.

**Bridge observation.** Among all the states of $i$ touched by $Z$, at most one is disjoint from $Z$ in taxa.

#### A blocked class

Suppose $A$ of column $i$ is blocked by column $h$. In any display retaining both, $A$ cannot be a leaf of the state tree of $i$. Its leaf edge would expose a split crossed by two $h$-states. If $i$ has no singleton, choose one display and state tree for each omission outside $i$. The state $A$ can occur as a leaf only when $h$ is omitted. Each other state can occur as a leaf in at most four omissions by Lemma 5.1. Counting at least two leaves per tree gives

$$2(k-1)\le 1+3\cdot4=13,$$

which is impossible. Write the four states as $A,B,C,\{t\}$.

Let $P,Q$ of $h$ cross $A$, reaching outside states $U,V$ of $i$ respectively. These outside states are distinct, since a shared one would give a four-cycle in $I_{ih}$. In any display retaining $i,h$, the bridges from $[A]$ to $[U]$ and $[V]$ lie in $[P]$ and $[Q]$ respectively. Their endpoints on $[A]$ are distinct. Consequently every connected set meeting $[U]$ and $[V]$ meets $[A]$. Also $[P]$ avoids $[V]$, since otherwise it would share the second bridge with $[Q]$. Likewise $[Q]$ avoids $[U]$.

**Selecting a state in one display.** Among the $k-2$ omissions retaining $i,h$, choose one in which merging $t$ into $A$ is impossible, using Lemma 5.1. Fix a display for this omission. Some retained column $g\ne i$ has a nonsingleton state $Z$ containing $t$ with $[Z]$ disjoint from $[A]$. Otherwise Helly would allow the merger by moving $t$ to a new pendant leaf, since the nonsingleton hulls through $t$ meet one another at $t$ and each meets $[A]$. Singleton labels in the other columns may move with the leaf. The state $Z$ misses $A$ in taxa and meets at least one of $B,C$. If it met both, its hull would meet all three outside hulls and hence $[A]$. Denote the one it meets by $F$ and the other by $W$.

**Passing to every display.** Now take any display retaining $i,h,g$. We use only the taxon intersections just established, allowing $[Z]$ to meet $[A]$ in this display. If $[Z]$ touched $[W]$, it would touch all three outside hulls and therefore $[A]$. The touched states $A,W$ both miss $Z$ in taxa, contrary to the bridge observation.

The connected set $[Z]\cup[F]$ covers $\{t\}\cup F$ and avoids $[W]$. If neither $U$ nor $V$ equals $W$, it already meets $[A]$. Otherwise adjoin the hull among $[P],[Q]$ joining $[A]$ to the other outside state of the pair $U,V$. This hull avoids $[W]$. Adding $[A]$ now gives a connected set covering the complement of $W$ and disjoint from its hull. The fixed nontrivial split of $W$ is exposed for at least $k-3\ge5$ omissions, even if $g=h$. This contradicts Lemma 5.1 and excludes all blocked classes.

#### An inclusion-minimal class

Choose an inclusion-minimal nonsingleton class $A$ in column $i$. Every state properly contained in $A$ is a singleton. In each column at most one state crosses $A$, and such a state misses at most one taxon of $A$, since that column has at most one singleton.

Suppose the crossing states meet pairwise in taxa. Fix any test of at most five columns and take a display on the original taxon set $X$. If the test contains crossing states, their hulls meet pairwise there and have a common vertex by Helly. Attach a new marker leaf at that vertex, or anywhere if the test contains no crossing state. Give the marker the crossing value in each column that has one. Only now remove the taxa of $A$, keeping the marker. In every column with no crossing state, give the marker a fresh singleton value. Such a column loses at least one state when $A$ is removed, so its arity remains at most four. Restricting the augmented display can only shrink the original state hulls, and a singleton marker lies outside the other hulls of its column. Thus the marked complement of $A$ is five-local. On the marked $A$ side every column has at most one nonsingleton class by the minimal choice of $A$, so a star suffices. Both sides contain at least two real taxa. Minimality and the gluing of Lemma 5.1 yield a contradiction.

Choose disjoint crossing states $H$ in column $j$ and $K$ in column $h$. Put $U=H\setminus A$ and $V=K\setminus A$. These are disjoint nonempty unions of entire $i$-states. Indeed, if $H$ cut another $i$-state then this state and $A$ would both cross $H$, blocking it. The same reasoning holds for $K$. Since each meets $A$ and misses at most one of its taxa, we have

$$A=\{x,y\},\qquad H=\{y\}\cup U,\qquad K=\{x\}\cup V.$$

Column $j$ isolates $x$ and column $h$ isolates $y$.

If each state of $j$ other than $H$ and $\{x\}$ lies inside one $i$-state, then $[A]\cup[H]$ permits merging $x$ into $H$ in every omission retaining $i,j$. Indeed it connects $x$ to $H$ and avoids those other hulls by disjointness in $i$ and in $j$. This contradicts the bound of three omissions. Hence a state $E$ of $j$ meets two $i$-states outside $A\cup U$. The symmetric argument supplies a state $F$ of $h$ meeting two outside $A\cup V$. As $i$ has at most four states, they are exactly $A,U,V,W$, and $E$ meets both $V$ and $W$.

The state $K$ of $h$ crosses $E$ because $K$ contains $V$ and $x$. If $F$ met $E$, it too would cross $E$, since $F$ meets $U$ and $E$ avoids $U$. This would block $E$. Hence $E\cap F=\varnothing$. In particular $F$ cuts $W$ because $E$ also meets $W$. If $F$ missed any member of $U$, both $U$ and $W$ would cross $F$ in column $i$. Thus $U\subseteq F$. Symmetrically $V\subseteq E$.

In any display retaining $i,j,h$ the union

$$[A]\ \cup\ [K]\ \cup\ [E]\ \cup\ [W]$$

is connected, with successive intersections in $x,V,E\cap W$. It covers every taxon outside $U$ and avoids $[U]$. For the first and last hulls use column $i$. For $[K]$ use $U\subseteq F$ in $h$, and for $[E]$ use $U\subseteq H$ in $j$. Thus the split of $U$ is exposed. By symmetry so is that of $V$. Since $i$ has at most one singleton, at least one of $U,V$ is nonsingleton. That fixed nontrivial split occurs in at least $k-3\ge5$ omissions, violating the split bound. $\square$

**Proof of Theorem 1.1.** Proposition 8.1 excludes a first failure with six or seven columns. Proposition 9.1 excludes every larger number. Hence five-locality implies compatibility. The converse follows by keeping the same display, and Table 1 rules out every smaller test size. $\square$

### Discussion

The singleton count depends on minimizing the taxon set as well as the number of columns. In particular, it says nothing about the number of repeated rows one may add to an obstruction. The role of four states is also visible in the proof for large families. Two touched classes without a shared taxon would require four other states besides the touching state. The argument concerns complete characters. A singleton leaf imposes no constraint on its own location, but it still counts against the arity limit.

### Declarations

**Prior work and review.** The [previous version](https://github.com/Jerry1-cell/left-to-solve-biology/blob/32dc440a013583e04ff4ba315029177edd3d4695/notes/perfect-phylogeny-local-obstructions-four-states/Jerry1-cell-1.md) gave a computer-assisted proof proposal. The earlier search drew on the work described in [6, 7] and verification by thatoneguy006. In a [Codex-assisted review of the earlier argument](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/312#issuecomment-7647413113), retiredrats checked Section 3 and Appendix A.3 of commit `7c6af85`. That check concerned the older row-collision argument and finite search. The present proofs require fresh review.

The singleton argument of Lemma 2.2 for four-state data also appears in [ururk’s related computer-assisted proposal](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/336), which credits npnelson’s Left to Solve desk note 2400. We include the argument in full and acknowledge that contribution. The proof here uses neither that proposal’s nine-taxon computation nor its twelve-taxon computation.

**Origin of the example.** Table 1 gives the five partitions in [Habib and To, Section 4](https://arxiv.org/pdf/1105.1109#page=5). In the row order of Table 1, use their taxa `x, u, v, y, z, t` and read their columns in the order `d, a, c, e, b`. The same example is the case of two triples in [Shutters, Vakati and Fernández-Baca, Section 3](https://arxiv.org/pdf/1205.5779#page=5).

**Contributions and review.** ChatGPT and Codex assisted with mathematical development, cross-checking and drafting. Antigravity contributed an argument about blocked states and earlier checks of the anchor construction, pair demands and grid extensions. The six-taxon example comes from [3, 4]. This is a proof proposal for mathematical review. No independent expert sign-off or formal verification is claimed.

### References

[1] P. Buneman. The recovery of trees from measures of dissimilarity. In *Mathematics in the Archaeological and Historical Sciences*, pp. 387–395. Edinburgh University Press, 1971.

[2] F. Lam, D. Gusfield and S. Sridhar. Generalizing the splits equivalence theorem and four gamete condition: Perfect phylogeny on three-state characters. *SIAM Journal on Discrete Mathematics* 25 (2011), 1144–1175. [doi:10.1137/090776305](https://doi.org/10.1137/090776305).

[3] M. Habib and T. H. To. On a conjecture about compatibility of multi-states characters. In *Algorithms in Bioinformatics*, Lecture Notes in Computer Science 6833 (2011), 116–127. [doi:10.1007/978-3-642-23038-7_11](https://doi.org/10.1007/978-3-642-23038-7_11).

[4] B. Shutters, S. Vakati and D. Fernández-Baca. Incompatible quartets, triplets, and characters. *Algorithms for Molecular Biology* 8 (2013), article 11. [doi:10.1186/1748-7188-8-11](https://doi.org/10.1186/1748-7188-8-11).

[5] L. van Iersel, M. Jones and S. Kelk. A third strike against perfect phylogeny. *Systematic Biology* 68(5) (2019), 814–827. [doi:10.1093/sysbio/syz009](https://doi.org/10.1093/sysbio/syz009).

[6] Left to Solve. [Local obstructions to perfect phylogeny for 4-state characters](https://github.com/lefttosolve-bio/left-to-solve-biology/blob/a84d25c5621c4f1c416613194da4408ccc15bc2b/problems/perfect-phylogeny-local-obstructions-four-states.json). Problem catalogue, revision a84d25c. Secondary source for Wu and Peng, *Five-character witnesses for four-state perfect phylogeny*, preprint (2026), [doi:10.5281/zenodo.24711093](https://doi.org/10.5281/zenodo.24711093).

[7] retiredrats. [Four-state perfect phylogeny on at most thirteen taxa](https://github.com/retiredrats/left-to-solve-biology/blob/fd18fec2e7eec4db77a4c2b685c00d1553b1c4c1/notes/perfect-phylogeny-local-obstructions-four-states/retiredrats-finite-frontiers/README.md). Computational report, revision fd18fec.

## Part B. Classification

**Abstract.** We consider complete unordered characters with at most four observed states per character. We propose a classification of minimally incompatible families having exactly five characters. Up to permutations, independent names for the states of each character and repeated rows, the only example is the six-taxon grid. The argument first shows that no new type of row can extend the grid while preserving all four-character tests. For a smallest exception, a singleton count then leaves at most ten taxa. We use paths between leaves, cuts separating state hulls and compatibility tests on smaller trees to treat the possible sizes. No enumeration of input tables is a premise.

### 1. The classification and the reduction

A character is a partition of a finite nonempty taxon set into nonempty state classes. A tree displays it if the minimal subtrees spanning its classes are pairwise vertex-disjoint. The taxa may be taken to be distinct leaves. Compatibility means a common displaying tree, and an obstruction is an incompatible family minimal under deletion of characters. In a character table each column is a character and each row is a taxon.

**Theorem B (classification).** For complete unordered characters with at most four observed states, a family of five columns is an obstruction if and only if the table is obtained from the grid below by permuting rows and columns, renaming states separately within columns, and giving each row positive multiplicity.

| Taxon | $c_{11}$ | $c_{12}$ | $c_{21}$ | $c_{22}$ | $d$ |
|---|---|---|---|---|---|
| $a_1$ | 0 | 0 | 2 | 2 | 0 |
| $a_2$ | 0 | 0 | 0 | 0 | 2 |
| $a_3$ | 2 | 2 | 0 | 0 | 1 |
| $b_1$ | 1 | 3 | 1 | 3 | 0 |
| $b_2$ | 1 | 1 | 1 | 1 | 3 |
| $b_3$ | 3 | 1 | 3 | 1 | 1 |

*Table 1. The grid. The end pairs in column $d$ are the two nonsingletons.*

#### Dependence on the threshold paper

We use Sections 1–4 of [Part A](#part-a-locality), called the threshold paper below. The reverse implication in Theorem B is the known sharpness example there, together with invariance under row duplication. The argument for the threshold in that paper does not assume Theorem B.

Here are the results from that paper used in the forward direction.

* Theorem 4.1 gives four observed states in every column of any five-column obstruction. This applies before requiring minimality under taxon deletion.

* Lemma 2.2 gives at least one singleton occurrence per taxon in an obstruction minimal under both column and taxon deletion when the number of columns exceeds every arity.

* Proposition 3.1 identifies the grid when all five columns have two nonsingletons and some column has two private singleton taxa distinguished by another column. A singleton is private when its taxon is nonsingleton in all other columns.

* The elementary tools of Sections 2 and 4 include the four- and five-leaf bounds, completion of one private omission in a minimal obstruction on at least four columns, and the tests with two fixed splits or a prescribed cherry. In particular a minimal four-split failure on six leaves with two fixed full splits must have those splits cutting off disjoint pairs. Each pair uses one omission from each flexible split when there are at most two omissions per split.

We use binary refinements of displays. Write $[U]$ for the minimal subtree spanning $U$. A column with exactly two nonsingleton states $P,Q$ is the partial split $P\mid Q$. Its singleton taxa are the omitted positions of this split. A split is full when nothing is omitted. A quartet has two positions on each prescribed side. For clarity, a test omitting a column deletes that whole column.

A state crosses an edge cut if it meets both sides. In any display at most one state of each column crosses a given edge. When we replace the exterior of a block by a marker, use the unique crossing state in each column, or a free singleton when none crosses. More than one crossing state in a column rules out the cut. Displays on the two marked sides glue by joining the marker attachment points after removing their leaves. In applications with several cuts, each crossing path in an intermediate tree must use the markers of the cuts it crosses. We check those requirements before gluing.

In descriptions using letters, juxtaposition denotes union or lists the members of a set. For example $ab\mid cde$ has sides $\{a,b\}$ and $\{c,d,e\}$. When projecting onto a path, the projection of a taxon is its unique nearest point on that path. The path between two taxa with distinct projections contains the entire interval of their projections. In using this observation a path with coinciding projections need not contain their common projection.

#### Extending the grid

Add one taxon $z$ to the six-row grid of Table 1. If every four columns are compatible, then $z$ repeats a grid row.

Write $A_i$ for the pair $\{a_i,a_{i+1}\}$, $B_j$ for $\{b_j,b_{j+1}\}$, and $D_1,D_3$ for the end pairs $\{a_1,b_1\},\{a_3,b_3\}$. Column $c_{ij}$ has nonsingleton states $A_i,B_j$, and column $d$ has nonsingleton states $D_1,D_3$. Brackets indicate hulls. All four labels in every column are already observed.

##### Shape after omitting $c_{ij}$

In any display, choose an edge separating $[D_1]$ from $[D_3]$. At least one $A$-path and at least one $B$-path cross this edge. The only pair allowed to cross together is $[A_i],[B_j]$. Thus the edge separates $\{a_1,\ldots,a_i,b_1,\ldots,b_j\}$ from the remaining original taxa.

Set $u=3-i$ and $v=3-j$. The short path $[A_u]$ is disjoint from both $B$-paths by the two retained columns with first index $u$. The remaining $a$-taxon lies on the other side of the chosen edge from $[A_u]$, and its $d$-path to the corresponding $b$-taxon is wholly on that other side. Hence the hull of the other four original taxa avoids $[A_u]$. This forces the split of $A_u$. Likewise the split of $B_v$ is forced. These two splits and the central split determine the binary tree on the six original leaves. The two short pairs form separate cherries. The other two leaves attach at the appropriate ends of the central edge.

Prune to the six-leaf hull and let $w$ be the first vertex on it reached from $z$. Subdivision points are allowed. In $c_{i v}$ the crossing path $[A_i]$ contains both central vertices and the junction of the short $A$-pair. It separates the two singleton leaves of this column, each in its own pendant branch, and leaves $B_v$ in a separate branch. Thus if $z$ takes either singleton value, $w$ lies on that singleton’s pendant branch, strictly before its junction. If $z$ takes the short $B_v$ value, $w$ lies in the $B_v$ branch, strictly away from the central vertex. The symmetric conclusions hold in $c_{u j}$. These statements concern the original six-leaf hull and remain valid when the display has extra vertices.

##### Consequences for the new row

1. **Singleton agreement.** If $z$ takes a singleton label in $c_{uv}$, use either omission sharing exactly one index with $c_{uv}$. The preceding paragraph forces $z$ to attach along the pendant branch of the corresponding leaf. At every retained column in which that leaf is nonsingleton, $z$ must agree with it. Otherwise the two state hulls would meet. Taking both omissions covers all such columns, in particular $d$.

2. **Opposite entries.** The new row cannot use the $A$-pair in one entry of the $2\times2$ array $(c_{ij})$ and the $B$-pair in the diagonally opposite entry. Indeed, for entries $c_{u j}$ and $c_{i v}$ omit $c_{ij}$. The two choices require attachment in the two disjoint short-pair branches.

3. **End labels.** If $z$ takes $D_1$, it cannot take $A_2$ in $c_{2j}$, since omitting $c_{1j}$ would force it into the short $A_2$ branch on the $D_3$ side. The path to $D_1$ would then meet $[D_3]$ at its central vertex. Similarly it cannot take $B_2$ in $c_{i2}$. Reverse both orders for $D_3$.

If the $d$-label of $z$ is the singleton $a_2$, its path to $a_2$ must avoid both end paths in each of the four displays above. The junction of the short $A$-pair belongs to an end path, so $z$ attaches on the pendant branch of $a_2$. All four array entries are forced by the nonsingleton values of $a_2$. Likewise for $b_2$.

Otherwise reverse the orders if needed to take the $d$-label to be $D_1$. By (3), $c_{22}$ assigns a singleton. Exchange $a,b$ and transpose the array if necessary to take this singleton to be $a_1$. By (1) the entries $c_{11},c_{12}$ both assign $A_1$. In $c_{21}$, the value $A_2$ is excluded by (3), $B_1$ by (2) applied with $c_{12}$, and the singleton $b_3$ by (1) and the $d$-label. The sole remaining choice is $a_1$. This proves the lemma.

#### The smallest possible exception

Take a nongrid five-column obstruction with the fewest taxa, writing $N$ for that number. Every proper subfamily stays compatible on every taxon restriction. Thus an incompatible proper restriction would itself be a five-column obstruction and, by minimality, a grid with repeated rows. Choose six representatives in it. By the extension lemma each remaining taxon repeats one of them. This contradicts our choice, so every proper taxon restriction is compatible.

Consequently every taxon is singleton somewhere. Each column needs at least two nonsingleton classes, since a column with at most one imposes no restriction. By full arity it has exactly four states. Hence there are at most ten singleton occurrences and $N\le10$. The small-tree bound gives $N\ge6$. With $s$ singleton occurrences in total there are at least $2N-s$ private singleton taxa, since each nonprivate one accounts for at least two occurrences.

If all columns are partial splits and $N\ge8$, then at least $2N-10\ge6$ taxa are private. Some column has two private singletons. The same conclusion can occur on fewer taxa. These two taxa must differ in another column, or one could be restored beside the other in a display after its deletion. The private-pair proposition gives the grid. We can therefore discard such a case.

The remaining shapes follow by counting the available singleton positions. A column with three nonsingletons uses one singleton position and a column with four uses none. For the table below the unlisted columns are partial splits, each with two omitted positions.

| Taxa | Exceptional column sizes | Where treated |
|---|---|---|
| 6 | None | Section 2 |
| 7 | None and no private pair | Section 3 |
| 7 | One to three columns of sizes $2,2,2,1$ | Section 4 |
| 8 | One column of sizes $2,2,2,2$ | Section 5 |
| 9 | One column of sizes $4,2,2,1$ or $3,3,2,1$ | Section 6 |
| 8 | One column of sizes $3,2,2,1$ with its singleton private | Section 7 |
| 8 | One column of sizes $3,2,2,1$ with its singleton shared | Section 8 |
| 8 | Two columns of sizes $3,2,2,1$ | Section 9 |

In Sections 6–9 a pivot is a column with three nonsingleton blocks $A,B,C$ and a singleton $x$. We use the same letters afresh in each section. The nine-taxon case comes first to establish the block and marker arguments when the omissions are disjoint. The three eight-taxon cases then account separately for the changes in the singleton pattern.

### 2. Six taxa

A five-column obstruction on six taxa must consist of quartets. Each character needs two nonsingleton states and uses all four states, hence has sizes $2,2,1,1$. By the five-leaf bound each taxon deletion is compatible. By the singleton lemma every taxon is omitted from some quartet. Here omission of a taxon from a quartet means it is a singleton in the corresponding column.

Join the two omitted taxa for each quartet. No two edges coincide since two constraints on the same four taxa would either be identical or already incompatible.

#### Vertices of degree two

Use the following facts about five leaves. A binary tree is specified by its two cherries, an edge in the graph on two-subsets with disjoint pairs adjacent. This graph has no triangles or squares. A quartet requests that at least one endpoint of a specified edge be a cherry. Two distinct requests with a common endpoint force that cherry. Two disjoint requests have at most one possible solution, since two edges between their endpoint sets would give a triangle or square. Any two quartets with different four-leaf supports are compatible. For instance take the tree for one quartet and attach the new leaf on the pendant branch of the taxon with which it must pair among the three shared leaves.

No vertex $x$ can have degree at least three. Three requests on the five other leaves have a common solution by column minimality. Either two disjoint ones already determine it or all three share an endpoint, which any two force. One quartet would be redundant in the full family.

If $x$ has degree two, the two quartets omitting it must request a common cherry $C_x$ on the other five leaves. Otherwise their unique binary tree there would extend to all six leaves. Indeed, each of the remaining three quartets constrains the position for attaching $x$ to the branch of one prescribed leaf relative to the median of three leaves. These sets of positions are connected. Every two intersect by four-locality and uniqueness of the five-leaf tree. Subdivide edges once to represent interior positions and use Helly to obtain a common attachment. This is impossible.

#### No three quartets can request a common pair

Suppose three require the same pair $ab$, against three pairs on the remaining four leaves. The latter pairs form a graph with three distinct edges. A cycle makes a constraint redundant because the other paths in the cycle connect its endpoints while avoiding $[ab]$. Thus they make a tree and together require precisely the split $ab$ against all four other taxa.

Neither of the remaining quartets can block this split alone, by four-locality. Contract $ab$ to one marker. If a remaining quartet uses both $a,b$, they must be paired, which would make it redundant. If a quartet uses neither, it is unchanged. Otherwise replace its one occurrence by the marker. The two resulting constraints on five leaves must conflict, since any common display extends by expanding the cherry. So they prescribe different quartets on the same four leaves. Both must use the marker. Each must use a different member of $ab$ before contraction, or they already conflict. Thus they omit respectively $ar$ and $br$ for some common taxon $r$. They cannot share a requested cherry on the five leaves excluding $r$. It would have to use two of the three taxa outside $a,b,r$ and would make the contracted quartets identical. This contradicts the degree-two rule at $r$.

#### The omission graph

The five edges have two degree-one endpoints and four degree-two vertices. If the two degree-one endpoints are adjacent, Proposition 3.1 of the threshold paper gives the grid. The two endpoints must differ in some other column, since otherwise one can be added beside the other after a taxon deletion.

Otherwise the omission graph is a six-vertex path or the union of a three-vertex path and a triangle. For adjacent degree-two vertices $x,z$, the two cherries $C_x,C_z$ must be distinct, as three requests cannot use the same pair. They are therefore the disjoint two sides of the quartet omitting $x,z$. If $y$ is the other neighbour of $x$, it lies in $C_z$ because it cannot lie in $C_x$. This rules out a triangle, where the third vertex would have to belong to both sides.

Number the remaining path $1,2,3,4,5,6$. The preceding rule forces $C_3=15$, $C_4=26$, $C_2=46$ and $C_5=13$, where two digits denote an unordered pair. The five quartets are
$$46|35,\quad46|15,\quad15|26,\quad26|13,\quad13|24.$$
All are displayed by separating the odd labels from the even ones. This contradiction leaves only the grid. $\square$

### 3. Seven taxa and five partial splits

Each split has sides of sizes two and three and omits two taxa. Draw an edge between the omitted taxa of each split, keeping multiplicities. By the preceding reduction there is no isolated single-edge component and no isolated vertex. There are seven vertices and five edges. A cycle, including parallel edges, would give at least three components. Their sizes would have to be $2,2,3$, requiring at least six edges since a two-vertex component needs two. Thus we have trees on three and four vertices. They are either both stars or both paths, with the three-vertex tree viewed in either way.

#### Two stars

Let $x$ have neighbours $a,b,c$ and $y$ have neighbours $d,e$. Only two splits prescribe $x$, on $xabce$ and $xabcd$ respectively. Let $P,Q$ be the subsets of $abc$ on the side of $x$ in these two splits. They are disjoint, since a shared taxon would allow $x$ to be restored beside it after deletion. If both are nonempty they cover $abc$ by the two-split test on $xabc$.

We replace these two splits by a single split on $abcde$. Every display of the two implies this split after deleting $x$, and any display of the replacement permits reinsertion of $x$.

If both sets are empty the splits are $xe\mid abc$ and $xd\mid abc$. The paths from $x$ to $d,e$ meet and avoid $[abc]$, so use $de\mid abc$ and reinsert $x$ on the $de$ side.

If only $P$ is empty write $xe\mid abc$ and $xT\mid U$. Both $T,U$ meet $abc$. Any edge realizing the second puts $e$ with $x$. Otherwise all four intersections with the first occur. Use $eT\mid U$ and insert $x$ beside $e$. Interchanging the columns gives the other case.

Otherwise take $P=\{a\},Q=\{b,c\}$. The second split is $xbc\mid ad$. If the first is $xae\mid bc$, then $[bc]$ avoids both $[ae]$ and $[ad]$, hence $[ade]$. Use $bc\mid ade$. If the first is $xa\mid bce$, the parts away from $x$ of two realizing edge cuts cannot nest, since $a,b$ witness the two differences. Thus $[ad]$ and $[bce]$ are disjoint. Use $ad\mid bce$. In either case insert $x$ on the separating edge.

The other three columns omit $a,b,c$ respectively once $x$ is removed, and the new split omits $y$. An incompatible proper subfamily after replacement would expand to an incompatible proper subfamily before replacement. But a minimal failure of all four is impossible by completing the private omissions and applying the fixed-split test.

#### Two paths

Name the omission pairs $pu,uv,vq,rw,ws$ and put $C=\{u,p,q,v\}$. Denote the first three splits by $\mathcal A$. Each prescribes $r,s,w$ and the two endpoints of one edge of the path $u,p,q,v$. We analyze the path between $r,s$ in a display.

Project the other leaves onto that path, in order from $r$ to $s$. For each split of $\mathcal A$ separating $r,s$, add all strict arrows from the remaining prescribed leaves on the $r$ side to those on the $s$ side. For a split keeping $r,s$ together, tie the members of the opposite block by weak arrows in both directions. If the block is a pair $i,j$ record the rooted triple $ij\mid k$ with $k$ the third prescribed leaf outside $r,s$. This means a cluster contains $i,j$ and excludes $k$.

There are two feasibility conditions. The directed graph on $C\cup\{w\}$ must have no cycle containing a strict arrow, and the rooted triples must have a common rooted tree. Necessity follows by projection and restriction of the display rooted at $r$. For sufficiency contract the strongly connected components, order them topologically along the path and attach the rooted tree restricted to each component at its own position. The positive pair of every triple is tied. Thus a negative leaf outside its component poses no problem. These arguments also allow ties on a group and requirements that it be a cluster relative to $C$.

Write $D(U,V)$ for strict arrows from every member of $U$ to every member of $V$. Write $H(U)$ for ties inside $U\subseteq C$ and every triple $ij\mid k$ with distinct $i,j\in U$ and $k\in C\setminus U$. Membership of $w$ in the corresponding cluster is free. The other two splits have form $rR\mid F$ and $sS\mid G$, where $F=C\setminus R$, $G=C\setminus S$ and $R,S$ have size one or two. Depending on which side contains the absent anchor, the first allows $D(R,F)$ or $H(F)$ and the second allows $D(G,S)$ or $H(G)$.

##### Three facts about the two tests

**Ranking.** Impose a strict order on groups partitioning $C$. On top of a feasible subfamily of $\mathcal A$ this fails exactly when the original graph has a path from a higher group to a lower group, allowing weak arrows. Indeed a strict cycle involving a new arrow requires such a drop. Consecutive visits to $C$ exhibiting a drop have at most $w$ between them. Thus two suppliers suffice to forbid the ranking.

**Regrouping.** If the graph allows strict separation of $U$ from $C\setminus U$ in either order, the rooted triples can accommodate both groups as clusters relative to $C$. No tied pair crosses the division. Assign $w$ to its tied side if necessary, restrict a rooted display to the two sides, and join them below a new root. Additional satisfied triples whose positive pairs are internal to the two sides are preserved. Thus if $H(U)$ fails despite a feasible strict separation, the original graph contains a path from $U$ to $U$ with a strict arrow. Such a path cannot pass through $C\setminus U$. Consecutive visits to $U$ enclosing a strict arrow give a witness with at most two suppliers.

**One extra leaf.** When the required clusters fix a binary rooted tree on $C$, the remaining choice for the triples is the attachment of $w$. Index edges by the child vertex, using a stem above the root. For $ij\mid w$ the permitted positions exclude the strict descendants of the lowest common ancestor of $i,j$. For $iw\mid j$ they form the descendant subtree on the child branch towards $i$. They are connected. Every triple from $\mathcal A$ involves $w$. By Helly a failed attachment needs at most two suppliers.

##### Applying the tests

If two distinct sets $R,S$ of size two intersect in one element, the four intersections on $C$ already contradict pair compatibility.

**Disjoint sets with a leftover set $L$.** Only the two strict orders work together. Either cluster option ties $L$ to a group separated from $L$ by the other strict order. Both clusters would overlap without nesting. The resulting ranking $R<L<S$ can fail using at most two suppliers by the ranking fact.

**Equal sets.** Together the two constraints are equivalent to $H(F)$. If it fails, deleting either constraint supplies a feasible strict separation. Regrouping gives a witness of at most two suppliers.

**Proper containment.** By symmetry let $R=\{a\},S=\{a,b\},G=\{c,d\}$. The order $D(G,S)$ contradicts either first option, so $H(G)$ is necessary. If it fails by itself, use feasibility on deleting the first constraint and apply regrouping. Otherwise, if $D(R,F)$ works separately, it also works with $H(G)$. New ties within $G\subset F$ cannot create a path from $F$ to $a$ unless such a path already existed, by looking after the last new tie. The ranking adds no rooted requirement.

We may therefore assume that $H(F)$ works separately by deletion of the second constraint. Both sets of ties together work by nesting. The rooted tree required on $C$ has the successive branches $a,b,\{c,d\}$. A rooted failure needs only two suppliers by the extra-leaf fact. The same suppliers already prohibit $D(R,F)$, since otherwise regrouping $a$ against $F$ would preserve the rooted requirements of $H(G)$ and supply both clusters.

**Complementary pairs.** The alternatives reduce to the one order $D(R,F)$ or the two requirements $H(R),H(F)$ together. If the order fails then each cluster option works separately by column deletion. A joint rooted failure needs at most two suppliers by the extra-leaf fact, as the two pairs prescribe the rooted tree. Those suppliers preclude the order as well by regrouping.

For a graph failure, contract each pair and choose a shortest cycle containing a strict arrow on the three vertices $R,F,w$. Both pairs must occur by separate feasibility. In a two-cycle the two suppliers already prohibit both the strict order and the joint ties. In a triangle write the arrows as $x_1\to w\to y_1$ and $y_2\to x_2$, with $x_i$ in one pair $X$ and $y_i$ in the other pair $Y$. Endpoints in each pair are distinct, since otherwise the other pair has a strict return path. If $y_2\to x_2$ is strict its supplier also gives $y_2\to w$ or $w\to x_2$ strict, violating individual feasibility. Thus $y_2,x_2$ are tied.

Take $w\to y_1$ strict, reversing the graph and exchanging the pairs if necessary. Its supplier contains a second member $t$ of $C$. If $t$ is on the side of $w$, it gives $t\to y_1$ strict. For $t=x_1$ this shortens to a two-cycle. For $t=x_2$ or $y_2$ it violates individual feasibility of $Y$. If $t$ is on the other side, $w\to t$ is strict. For $t=x_1$ this gives a strict cycle already, and for $t=x_2$ or $y_2$ a strict return inside $X$ using the tie. This exhausts the triangle.

Every failure uses at most two of the first three splits and the last two. This contradicts column minimality. $\square$

### 4. Seven taxa with a matching column

**Lemma.** Suppose five characters on seven taxa have four observed states each, with at least two nonsingletons per column. Suppose every taxon occurs as a singleton somewhere and every four columns are compatible. If some column is a matching of three pairs with a singleton, the five are compatible.

**Notation.** Assume a counterexample. Denote the matching column by $q$, its singleton by $x$ and its pairs by $A=\{a,a'\}, B=\{b,b'\}, C=\{c,c'\}$. We use lower-case letters with either choice of which member to prime. Juxtaposition denotes union. For another column we write only the nonsingleton classes. The only possible sizes are $2,3$ and $2,2,2$. Taxa left out of this notation are singleton states. The hull of a set $W$ is $[W]$.

#### Seven trees and the position of one leaf

Remove $x$, leaving $Y=A\cup B\cup C$. Every unrooted binary tree displaying $q$ on $Y$ has at least two cherries, and both must be pairs of $q$. A cherry using two different pairs would put their paths through the same vertex. There are just seven possibilities.

* In $T_0$ all three pairs are cherries joined to a central vertex.

* In $T_A(aB)$ the two cherries are $B,C$. The two remaining internal vertices $u,v$ form an edge, $u$ adjacent to $a$ and the stem of $B$, and $v$ adjacent to $a'$ and the stem of $C$. There are six trees of this kind, by choosing the broken pair and the orientation.

The arm of an intact pair consists of its two pendant edges and its stem. An attachment on an edge means subdivision at an interior point and addition of the pendant leaf $x$. It suffices to consider these placements. Conversely any binary display with $x$ gives one of our trees on removing $x$ and suppressing its degree-two neighbour.

Here are two elementary observations we will use repeatedly.

**A forced tree.** A column on $Y$ failing on $T_0$ is displayed by at most one of the other six trees. Indeed two states must each meet at least two of the pairs, so they meet at the centre of $T_0$. A state contained in one cherry cannot cause such a conflict. For these two spanning states to be disjoint elsewhere one must join a member $a$ of the broken pair to part of $B$, and the other must join $a'$ to part of $C$, up to renaming. This fixes both the broken pair and the orientation.

**A fixed tree.** On one tree on $Y$, the permitted attachment positions for a column form a connected region, possibly empty. The restricted column must be displayed. If $x$ is a singleton the whole tree is available. Otherwise take the component containing the trace of the state of $x$ after removing the other state hulls. We may use the tree with edges subdivided. A position at a vertex gives a display which can be refined, and all positions in the interior of one edge give the same binary tree.

If some column other than $q$ failed on $T_0$ after restriction, it and $q$ would force a unique tree on $Y$. The four attachment regions there meet pairwise by four-column compatibility, using the forcing column wherever needed. Helly gives a common attachment. Thus all four restrictions display on $T_0$. Also, if $q$ and two other columns force just one binary display including $x$, compatibility with each of the last two columns gives a full display. We use this uniqueness contradiction below.

#### Attachment regions on the central tree

In $T_0$ a column whose region excludes the centre either allows just the pendant edge of a leaf $a$, or allows exactly the whole arm of $A$, after renaming. Indeed an opposing state must span two or three pairs. The trace of the state of $x$ is confined to one pair. If the spanning opponent uses the other member of that pair the attachment is pendant. Otherwise the whole arm is available. A further nonsingleton opponent in that arm is impossible.

Here is the full list for these two cases, allowing permutations of the pairs and their members.

| Region on $T_0$ | Nonsingleton states |
|---|---|
| Pendant at $a$ | $xa\mid a'C$, or $xa\mid a'bc$, or $xa\mid a'c\mid B$ |
| Arm of $A$ | $xA\mid bc$, or $xa\mid bC$, or $xa\mid Bc$ |

For a pendant constraint the state containing $a'$ reaches one or both other pairs. In the three-pair case the remaining pair must be intact, since a second spanning opponent is excluded. For an arm constraint the opposing state meets $B,C$ and avoids $A$. Two opposing pairs would both have to span, which is impossible. This proves the list.

If the region contains the centre, either $x$ is a singleton or every nonsingleton opponent is a whole pair of $q$. In particular such a region always includes the interiors of all three stems.

#### A pendant constraint forces a particular pair of columns

Suppose $h$ is a pendant constraint at $a$. It forces $x$ beside $a$ on every tree on $Y$ except possibly

$$T_* = T_A(aB).$$

Here and below the names are chosen so that the opponent of $xa$ reaches $C$. If it reaches both $B,C$ there is no exception. Otherwise only $T_*$ puts $a'$ beside the reached cherry $C$ and leaves the fork at $a$ free. On $T_*$ the region of $h$ consists of the pendant at $a$, the open middle edge $uv$ and the $B$ arm, with the intervening free vertices. For $xa\mid a'c\mid B$ the $B$ arm is limited to its stem. This follows by tracing the path from $a'$ to $C$.

Some column $g$ excludes the pendant at $a$ in $T_0$, since otherwise that placement solves the problem. There is at most one tree on $Y$ on which $g$ permits that pendant. To see this, identify $x$ with $a$ in $g$. If $a,x$ have different nonsingleton labels there is no such placement. If they agree, or $x$ is singleton, the pendant works already on $T_0$. Otherwise $a$ is a singleton and can take the label of $x$ on $Y$. This modified column fails on $T_0$, so the forced-tree observation applies.

By the uniqueness contradiction, the exception $T_*$ must exist and allow a display of $q,h,g$. We can find a column $j$ meeting the region of $h$ on $T_*$ but excluding the pendant at $a$ there. Use $g$ if it excludes that pendant. If it permits it, every display of $q,h,g$ is on $T_*$ by the preceding paragraph. Each remaining column meets their regions by four-column compatibility, and at least one excludes the pendant at $a$.

The region of $j$ cannot contain $u$, since then it would allow the pendant at $a$. Therefore its intersection with the region of $h$ lies in the middle edge or in the $B$ arm. The possibilities are a single edge or the whole $B$ arm. Indeed if the fork of $B$ is available then both of its pendant edges and its stem are available to $j$. If the fork is excluded a connected region uses at most one of the three edges.

If $a$ is a singleton of $j$, the exclusion of $u$ requires a state connecting $B$ to the other side of $uv$. Then the only possible intersection is one pendant of $B$, since the path through $u$ also uses the $B$ fork and the middle edge. If $a$ is not singleton, it is in a different nonsingleton state from $x$. This rules out the pendant at $a$ everywhere, so a single edge of intersection on $T_*$ would give the uniqueness contradiction.

In the whole-arm case the last two columns must have nonempty disjoint allowed sets within that arm. Each can use a position there by four-column compatibility with $q,h,j$, and a common one would solve the problem. At least one of them consequently allows just a pendant at $b$ within the arm. In the single-pendant case use $j$ itself for this role. Denote the resulting column by $f$.

For $f$ to allow the pendant at $b$ but exclude the fork of $B$, its trace at $x$ must be just $b$ and its opponent at $b'$ must extend outside $B$. Hence $f$ is a pendant constraint at $b$ also on $T_0$. On $T_*$ the column $h$ must allow a pendant at $b$, so $h$ has the first form in the list. On this tree $h,f$ together allow only that pendant. They must have a second display with $q$, which must put $x$ beside $a$. By the same description of the exception for $f$, this is possible only for the first form with $A$ in place of $B$. We have proved

$$h=xa\mid a'C,\qquad f=xb\mid b'C.$$

Their only displays with $q$ are $T_A(aB)$ with $x$ beside $b$ and $T_B(bA)$ with $x$ beside $a$.

#### Excluding the two pendant displays

Call the two displays $T_1,T_2$ in the given order. They are caterpillars with leaf orders

$$T_1:\ x,b,b',a,a',c,c',\qquad T_2:\ x,a,a',b,b',c,c'.$$

On a caterpillar two nonsingleton states have disjoint hulls exactly when one precedes the other in this order. The first and last two leaves form cherries, and neither extreme edge of the order can separate two groups of size at least two.

By four-column compatibility and failure of the full table, the remaining columns can be named $g,e$ so that $g$ fits just $T_1$ and $e$ just $T_2$ among the two displays. Choose two nonsingleton states $R,S$ of $g$ separated in that order in $T_1$ and interleaved in $T_2$. Necessarily $R$ meets $B$ and $S$ meets $A$, since this is the only change of order. We have $R\subseteq xB$. Indeed if $a$ belonged to $R$, then $S$ would use $a'$ and part of $C$, giving two spanning states on $T_0$.

Also $S$ cannot meet $B$. Otherwise $R=xb$ and $S$ contains $b'$ and a member of $A$. This is a pendant constraint at $b$ whose exceptional expansion, if any, is toward $C$. It cannot permit $x$ beside $a$. Thus $q,h,g$ would force just $T_1$. The same two restrictions apply to the witness for $e$ with $A,B$ exchanged.

**We claim that $a\in S$.** Suppose instead that $S$ uses $a'$ and part of $C$. The leaf $a$ must be omitted. A third nonsingleton containing $a$ would have to pair it with $b'$ between the two states, contradicting $T_0$. A third pair cannot use a remaining leaf of $C$ either, since it would interleave with $S$, and $R$ has already used at least two of $x,B$. The possibilities are exactly

$$x t\mid a'C\quad(t\in B),\qquad B\mid a'C,\qquad xB\mid a'c.$$

In the first two cases only $e$ can supply the two required singleton occurrences in $C$. Hence $e$ is defined on $x,A,B$ with two sides of sizes two and three. In the order of $T_2$ these are $xa\mid a'B$ or $xA\mid B$. The first is excluded by the restriction on the witness for $e$ above. In the second, $q,f,e$ require $T_B(bA)$ with $x$ in the $A$ arm. Indeed $x$ cannot go beside $b$ and its connection to $A$ must avoid the path of $B$. Neither possible $g$ works there. The path from $a'$ to $C$ meets the path of $B$ and also every path from this position of $x$ to a member of $B$. This contradicts compatibility without $h$.

In the last case $g=xB\mid a'c$ prevents $T_B(bA)$ even on $Y$. Hence a display of $q,f,g,e$ must put $x$ beside $b$. The column $e$ must omit $c$ and must omit $b$ or $x$. In fact its witnessing states have the earlier one contained in $xA$ and the later one in $BC$, and if both $x,b$ were present they could not be in different nonsingletons or together in either witnessing state. They cannot form a third pair since $xb$ interleaves with $A$ on $T_2$ when both members of $A$ remain. The only possibilities in the order of $T_2$ are now $xA\mid b'c'$ or $A\mid Bc'$, using the restrictions on the two witnessing states. Both prevent $T_A(aB)$ even on $Y$. Yet $q,h,g$ require that tree. Indeed $x$ beside $a$ would require the separation $aB\mid a'c$ on $Y$, which forces $T_A(aB)$, and every other placement for $h$ also requires it. This contradicts compatibility without $f$, and proves the claim.

Take a display without $q$. Project onto the path from $x$ to the nearest point of $[C]$, writing $p(z)$ for position measured from $x$. The columns $h,f$ give $p(a)<p(a')$ and $p(b)<p(b')$. The two witnessing states of $g$ now force $p(b)<p(a)$. Indeed $S$ contains $a$ and another member of $a'C$. If $R$ contains $x$, then $[R]$ reaches at least $p(b)$ from $x$ and $[S]$ contains $p(a)$. If $R=B$, then $S$ must reach $C$, since otherwise the two states would simply reverse order in $T_2$. Thus $[S]$ covers the interval from $p(a)$ to the end of the path, and $[R]$ contains $p(b)$. Either way $p(a)\le p(b)$ is impossible. Applying the same argument to $e$ gives the opposite inequality. This excludes all pendant constraints.

#### When two different arms are required

It remains to assume there are no pendant constraints. Since every central region contains all stem interiors, two columns $h,g$ must require different arms, say $A$ and $B$, on $T_0$. The three arm forms in the table each use both members of exactly one of $A,B,C$, and one member of each of the other two. Call the former the full pair of the column.

There are at most three ways to display $q,h,g$, one for each broken pair. Each way fixes both the orientation and the edge for $x$.

* If $A$ is broken, the opponent of $x$ in $h$ spans $B,C$. Hence $h$ must use just one member $a$ of $A$ and puts $x$ beside it. The opponent in $g$ must use just $a'$ in $A$, and the tree must be $T_A(aB)$ for the connection from $x$ to $B$ to avoid the path from $a'$ to $C$.

* Breaking $B$ is symmetric.

* On $T_C(cA)$ the two regions can meet only in the open middle edge. The opponent in $h$ must reach $c'$ alone in $C$, and that in $g$ must reach $c$ alone. Indeed each opponent uses the fork adjacent to the other column's arm. If it reaches the nearer member of $C$ as well, it cuts off its own arm from the middle edge.

Consequently neither full pair can be broken. At least two ways have to work by the uniqueness contradiction, so the two full pairs coincide. Both other pairs must admit a break. The preceding descriptions fix the columns up to renaming. They give just the two rows below, exchanging $A,B$ if necessary.

| Full pair | $h$ | $g$ | Possible broken pairs |
|---|---|---|---|
| $C$ | $xa\mid b'C$ | $xb\mid a'C$ | $A,B$ |
| $A$ | $xA\mid b'c'$ | $xb\mid Ac$ | $B,C$ |

The last two columns must each accept one way and reject the other. Neither can require an arm. A further arm constraint at $A$ or $B$ would be identical to $h$ or $g$ by applying the same two-way requirement with the other column. For a given arm and full pair the single leaves are forced by the opposite column. An arm constraint at $C$ rejects every listed display. Its opponent spans $A,B$ and meets the path from the specified position of $x$ to $C$ in each case.

A central column rejecting the display with broken pair $D$ must have $D$ itself as a state. More precisely, it has one of the following forms.

* If $x$ is nonsingleton, the state containing $x$ also contains at least one member of the two other pairs. All nonsingleton opponents are whole pairs. Any such opponents other than $D$ remain intact cherries away from the attachment, so $D$ must be an opponent.

* If $x$ is a singleton, the column must have $D$ opposed to a three-element state spanning the two other pairs. Indeed a matching compatible with $T_0$ pairs all three arms and cannot reject any listed display. For the sizes two and three the triple spans at least two pairs, so the doubleton must be a whole pair on $T_0$. It cannot reject a tree in which that pair remains a cherry.

We finish with a display of $h,g$ and the last two columns obtained by omitting $q$. In each row of the table project onto the path from $x$ to the nearest point of the hull of the full pair. As above, $p(z)$ denotes the projection measured from $x$. If two projections differ, the path between their taxa contains the whole interval of projections. If a taxon projects strictly before the spine endpoint, its path to either member of the full pair reaches the endpoint. A hull containing both members always contains the endpoint. When a taxon itself projects to the endpoint, its path to just one member need not pass through that point.

**Full pair $C$.** The columns $h,g$ imply $p(a)<p(b')$ and $p(b)<p(a')$. By symmetry let $p(a)\le p(b)$. Thus $[A]$ contains the interval from $p(a)$ to $p(a')$, including $p(b)$. The column rejecting the break at $A$ cannot have $x$ nonsingleton. Its state at $x$ would reach at least $p(a)$, meeting $[A]$. If it isolates $x$, the triple opposed to $A$ must meet both $B$ and $C$. It cannot contain $b$, since $p(b)<p(a')$ puts $p(b)$ strictly before the endpoint, and a path from $b$ to either member of $C$ meets $[A]$ there. The triple must be $b'C$, and $p(b')>p(a')$. Now only the column rejecting the break at $B$ can supply the two singleton occurrences for $C$. This forces it to be $B\mid xA$. Yet $[B]$ contains $p(a')$ since $p(b)<p(a')<p(b')$. This conflicts with $[xA]$.

**Full pair $A$.** From $g$ we have $p(b)<p(c)$, and from $h$ we have $p(b')=p(c')=t$, since their joining path avoids $[xA]$. If $t\le p(b)$, the hull $[C]$ contains the interval $[t,p(c)]$. In the column rejecting the break at $C$, a nonsingleton state of $x$ would reach $t$, and a triple spanning $A,B$ would meet the interval at the projection of a member of $B$, since $t\le p(b)<p(c)$ puts both projections of $B$ strictly before the endpoint. Both are impossible.

If $p(b)<t$, the hull $[B]$ covers $[p(b),t]$. In the column rejecting the break at $B$ a nonsingleton state at $x$ again reaches this interval. A triple spanning $A,C$ cannot contain $c'$. Indeed $b',c'$ belong to one component off $[xA]$ because their path avoids that hull. Its attachment to $[xA]$ lies both on the path from $b'$ to $b$ and on every path from $c'$ to a member of $A$, since $p(b)<t$. This holds even if $t$ is the spine endpoint. The triple is therefore $Ac$. It contains all of $[A]$ in its hull, so $p(c)>t$. Both singleton occurrences for $A$ must now be in the last column. It is $C\mid xB$. But $[C]$ and $[xB]$ both contain $t$, a contradiction.

These contradictions exhaust the possible attachment regions and prove the lemma. $\square$

### 5. Four pairs on eight taxa

**Lemma.** No obstruction minimal under deletion of columns and taxa has five columns of arity four on eight taxa with one column $q$ consisting of four pairs.

**Proof.** By the singleton count, $q$ leaves eight singleton occurrences to be supplied by the other four columns. Thus they are partial splits, each omitting two distinct taxa, with each taxon omitted exactly once. Call the four partial splits $\mathcal D$. A pair of $q$ is blocked if a split places its two taxa on different prescribed sides. A split cannot block two pairs, because their paths would have to use the same separating edge in a display with $q$.

A binary display with $q$ has at least two cherries, and each is an unblocked pair for the splits present. Indeed the paths of two different pairs cannot meet, and no cherry can have different nonsingleton states in a column. Thus three blocked pairs would give a failure on $q$ and at most three other columns.

#### Two blocked pairs

Let $A,B$ be blocked, with $C,D$ the other pairs. Retain one blocker of each of $A,B$, together with $q$. Every binary display has exactly the two cherries $C,D$ and hence is a caterpillar. The four middle leaves consist of the two members of $A$ followed by the two of $B$, or the other way around, by disjointness of their paths.

For a fixed order from $C$ to $D$ each blocker fixes the orientation of its pair. In fact a blocker separating the two members of $A$ must put at least one member of an end cherry with the member of $A$ facing that end. If any member of $B$ is present in the blocker, its side points toward $B$, so the order is fixed too. In this case the three columns fix a unique binary display. By four-column compatibility it meets both remaining constraints. The same reasoning applies with $A,B$ exchanged.

Consequently every blocker of $A$ omits the whole of $B$, and conversely. There is exactly one of each. Name the taxa so these blockers are $Ca\mid a'D$ and $Cb\mid b'D$. The two possible middle orders are $a,a',b,b'$ and $b,b',a,a'$. Both remaining splits use all four middle taxa and block no pair. Each must accept a different one of the two orders, since both are separately compatible with the three retained columns and the full family fails.

Take a display of $\mathcal D$. Project the four middle taxa onto the bridge from $[C]$ to $[D]$. The blockers give $a<a'$ and $b<b'$ in projection order. A remaining split distinguishing the two middle orders must separate all of $A$ from all of $B$, and use at least one end cherry to orient them. The projected intervals of $A,B$ have positive length, lie on their respective paths, and must be disjoint. A member of $C$ or $D$ on a prescribed side fixes their order, even when the other end is wholly omitted. Thus the two remaining splits require opposite strict orders in one display. This is impossible.

#### Collapsing an unblocked pair

Suppose at most one pair is blocked. Let $U=\{u,u'\}$ be any unblocked pair. Its members cannot be omitted in the same column. Otherwise they agree in all other columns and one can be restored beside the other after its deletion, contrary to taxon minimality. Let $f$ prescribe $u$ and omit $u'$, and let $g$ prescribe $u'$ and omit $u$.

Collapse $U$ to a marker taking the label of the prescribed member in each column of $\mathcal D$, and a separate state in $q$. Any display lifts by replacing the marker by a cherry. The collapsed five-column table therefore fails and has a column of arity three, namely $f$. By full arity it contains an obstruction on at most four columns.

We claim that some proper test retaining $q$ fails after this collapse. Otherwise the only possible obstruction in the collapsed table consists of all four splits of $\mathcal D$. Indeed any proper subset of these belongs to a proper test with $q$. We rule out this four-split obstruction next.

Every collapsed constraint in the putative four-split failure remains nontrivial. In particular neither flexible split can have had $U$ as an entire side. After collapse, $f,g$ have one private omission apiece. Complete them by the private-omission lemma, preserving the minimal four-column failure. These two fixed splits are distinct and compatible. The other two splits have four distinct omissions between them. Take the unresolved tree of the fixed splits. The two flexible splits must conflict at the same vertex, with all four intersections on its incident branches, as in the two-fixed-splits argument of Section 2 of the threshold paper. Both fixed edges must be incident there. Each cuts off a branch of at least two leaves. If such a branch contained a leaf prescribed by both flexible splits, flattening it on removal of the fixed edge would preserve its intersection and the other three. Hence its leaves must all be among the four omissions. This forces two disjoint pairs $P,Q$ using all four omissions. In particular neither contains the marker of $U$.

In the original columns $f,g$ the pairs $P,Q$ still occur in full, since the two positions completed above are distinct from their members. The prescribed side containing $u$ in $f$ contains all of $Q$ and is opposed to $P$, say. That containing $u'$ in $g$ contains all of $P$ and is opposed to $Q$. In a display of $\mathcal D$ the two allowed marker regions thus intersect on the open bridge from $[P]$ to $[Q]$. Each also meets $[U]$. Place the marker in the common intersection by Helly. The two flexible splits agree on both members of $U$ and allow every point of $[U]$. This displays all four collapsed splits, proving the claim.

#### Consequences of the failed collapse

In an original display of the proper test witnessing the claim, both $f,g$ must be present. Otherwise one member of $U$ represents the marker everywhere. In a binary display pick edges separating the sides of $f$ and $g$. A point of $[U]$ acceptable for both gives a marker for the whole test, since every other retained column agrees on $U$.

Both separating edges must therefore be on $[U]$. If either is outside it then all of $[U]$ lies on its prescribed side. The two edges must be distinct, with the edge of $f$ first from $u$ to $u'$. A coincident edge allows the marker in its interior, and the opposite order leaves an overlap. The two cuts divide the other taxa into three nonempty sets. The outer sets are nonempty because each prescribed side at $u,u'$ has another taxon. The intermediate set is nonempty by binarity, since a branch leaves the path between any two distinct edges.

Each other pair of $q$ belongs entirely to one set because its path avoids $[U]$. Thus exactly one pair belongs to each set. All three are cherries, since each branches off the path in a two-leaf subtree. Neither $f$ nor $g$ can block any pair. On the four pair names they prescribe different full two-against-two splits. Indeed $f$ groups $U$ with the first outer pair, and $g$ groups it with the last. Every pair has a representative in both columns.

If one pair were blocked, its blocker would omit two taxa belonging to unblocked pairs. Taking such a pair as $U$ contradicts the fact just proved that neither omission column of $U$ can be a blocker.

#### When no pair is blocked

Make a multigraph on the four split columns. Each pair of $q$ joins the two columns omitting its members. This is a loopless graph of degree two at each vertex. Every split induces a full two-against-two split of the pair names. Adjacent vertices induce different splits by the failed collapse. Nonadjacent vertices induce identical splits, since each pair then has a common representative, and different splits would violate pairwise compatibility on these representatives. Two doubled edges are consequently impossible, leaving the four-cycle.

For any edge $fg$ of the cycle with pair $U$, the other three pairs all have common representatives in $f,g$. Collapsing $U$ already makes these two splits incompatible. Thus in any binary display of $q,f,g$ the two cuts above must occur on $[U]$ in the stated order, and all three other pairs are cherries. In particular only $U$ can be a noncherry and it must be one. Two consecutive edges of the cycle impose this requirement on different pairs in a test of $q$ and three splits. This contradicts four-column compatibility. $\square$

### 6. Nine taxa with one three-block column

Suppose a family on nine taxa has a pivot $q=A,B,C,\{x\}$, where $A,B,C$ have sizes $4,2,2$ or $3,3,2$ in some order. Its four other columns are partial splits with exactly two singleton positions each. Their four omitted pairs partition $Y=A\cup B\cup C$. If every proper column subfamily and every proper taxon restriction is compatible, the whole family is compatible.

We argue by contradiction. Call $A,B,C$ the blocks. For a partial split $j$ write its prescribed sides as $\{x\}\cup L_j$ and $R_j$, with omitted pair $O_j$. Thus $L_j$ is nonempty and $|R_j|\ge2$. In any display rooted at $x$, choose a separating edge of each displayed partial split. Its side away from $x$ gives a cluster $D_j$ with $R_j\subseteq D_j\subseteq R_j\cup O_j$. Any two such clusters are nested or disjoint. We use this also in a display of the four partial splits alone, which exists by hypothesis.

#### Ordinary block splits

Say $j$ blocks $U$ if both prescribed sides meet $U$ and its complement. Equivalently $L_j$ meets $U$ and $R_j$ meets both $U$ and $Y\setminus U$. The partial split would then forbid the split cutting off $U$. No column has both prescribed sides meeting two distinct blocks, by pair compatibility with $q$. In particular one column can block at most one block.

After deleting $x$ from a pivot display, the three nonempty pivot states have a state tree with at least two leaves. Thus at least two different blocks $U$ have a split cutting off either $U$ or $U+x$ in the original display. The two alternatives $U+x$ and $V+x$ for distinct blocks cannot both occur, because these splits cross. At least one ordinary block split is therefore exposed. There are at most two blocked blocks in the whole table, by testing the pivot with up to three blockers.

If an unblocked $U$ occurs with a split cutting off $U+x$, no $R_j$ in the test can meet both $U$ and its exterior. Indeed this would force $L_j$ to avoid $U$ by the first condition and to be contained in $U$ by the second. So we can put an ordinary $U$ subtree beside $x$. Use the display restricted to $U+x$, rooted at $x$, as a branch next to $x$ in the display restricted to the complement of $U$. Every $R_j$ is confined to one of the two pieces. This operation preserves the ordinary split of another block.

With no block blocked, this exposes two ordinary splits. With only $A$ blocked we need ordinary splits of $B,C$. If the augmented split $A+x$ is absent, use the same placement for any augmented leaf. If $A+x$ is exposed instead, treat $A+x,B,C$ as three parts. The first has its marked display by the existing cut. The other two have marked displays by restriction to each part with $x$. In fact whenever a far set crosses such a part, the near side avoids it by absence of an ordinary blocker, so the marked constraint there is trivial. A far set inside the part uses the actual near label at $x$. Join the three marked displays at a new centre. In each column at most one state can meet several parts. Two such states would have a part in common and would both cross its unblocked cut. This gives the required simultaneous ordinary splits. We also use this three-part construction in the next sections.

#### The central table

For two unblocked blocks $V,W$, write $U$ for the remaining block. Require $V,W$ to be ordinary pendant blocks. The central table has leaves $U,x,v,w$, using $v,w$ as markers. A column with $R_j$ contained in $V$ or in $W$ imposes no condition there. In every other column each of $V,W$ has only one prescribed side among its nonomitted members, if any. Give the corresponding marker that side, leaving it free if the whole block is omitted. These are partial splits, possibly trivial.

This table is compatible exactly when a display with the two required pendant blocks exists. Necessity follows by cutting at the two stems. For sufficiency use rooted restrictions to $V+x$ and $W+x$ of a display of the partial splits and attach them at the two markers. A split with $R_j$ inside one pendant block can only require the $x$ side at its attachment. All other prescribed labels in either block are constant there. The pivot has only one nonsingleton in the central table and requires no further condition.

#### Tests without a blocked block

In such a test each partial split is of one of two forms. Either $R_j$ lies within a single block, or $R_j$ meets exactly two blocks, and $L_j$ consists of all the nonomitted members of the third block. In the latter case call that third block the choice of $j$. All three blocks have nonempty prescribed traces for a column making a choice.

If all choices agree, or there are none, make all three blocks pendant by using the three rooted restrictions of the partial-split display. In the case of a common choice put its branch and $x$ together against the other two branches. This gives a display with any block as the central one.

Suppose $j,k$ make different choices. For any central block $U$ of a display the two other blocks give markers. The joint labels of $j,k$ at $x$ and these markers give three different corners of a two-by-two incidence table. Any member of $U$ prescribed by both would give the fourth. Therefore

$$U\subseteq O_j\cup O_k.$$

Both omissions contribute, since both columns have a prescribed trace in $U$. The omitted pairs partition $Y$, so for fixed $U$ only one unordered pair of columns can meet this requirement. In a compatible test with the pivot and no blocked block, if two choices differ they are the only two columns making choices. A third would create another pair of different choices requiring the same $U$.

##### Which of the covered blocks can be central?

Fix $U\subseteq O_j\cup O_k$ for two different choices. Put $P=U\setminus O_j$, $Q=U\setminus O_k$. Both sets are nonempty and together they partition $U$. Any remaining column $t$ with $R_t\subseteq U$ prescribes every member of $U$. The central table works if and only if every such $R_t$ lies in $P$ or in $Q$.

To see necessity, if $j$ chooses $U$ and $k$ chooses $V$, the two central constraints are

$$xP\mid vw,\qquad xv\mid Qw,$$

where juxtaposition denotes union. Thus $D_k\subsetneq D_j$, with $P$ outside $D_j$ and $Q$ in $D_k$. A cluster meeting both $P,Q$ contains $D_j$, hence both markers. If neither chooses $U$, name their choices $V,W$ respectively. The constraints are

$$xv\mid wP,\qquad xw\mid vQ.$$

Here $D_j,D_k$ are disjoint, so a cluster meeting $P,Q$ again contains both markers. A column $t$ with $R_t\subseteq U$ cannot include both markers in its cluster since that would require omitting all of $V\cup W$. Conversely in the first case take clusters $Qw\subset Qwv$ and make $P,Q$ separate pendant groups. In the second use disjoint clusters $wP,vQ$. Within $P,Q$ use the appropriate rooted restrictions from the display of the partial splits. This proves sufficiency.

##### Two covered blocks

If $O_j\cup O_k$ covers two blocks $U,V$, both are pairs. The remaining block $W$ has size four. Each of $j,k$ omits one member of each pair and prescribes all of $W$. The two remaining columns omit complementary pairs of $W$.

Here is a useful consequence for a column $t$ with $R_t=U$. In any display of the four partial splits its cluster must be exactly $U$. Indeed $D_t$ contains $U$, avoids $V$ and can grow only into $W$. At least one of $j,k$ chooses $U$ or $W$. Its cluster contains a prescribed member of $V$ and thus cannot lie inside $D_t$. If it chooses $U$, it contains all of $W$ and avoids a member of $U$, so it is disjoint from $D_t$. If it chooses $W$, it contains a member of $U$ and avoids all of $W$, so it contains $D_t$. Both possibilities exclude every member of $W$ from $D_t$. The argument is symmetric in $U,V$.

#### Case 1. No blocked block

There must be two columns $j,k$ with different choices. They are the only ones making choices, since any three such columns could be tested with the pivot. At least one block is covered by $O_j\cup O_k$ by compatibility with the pivot. If it is unique, each of the two remaining columns can be tested separately with $q,j,k$. Both pass the criterion for that same central block, so the whole family works.

If two blocks $U,V$ are covered, failure for both requires one remaining column with $R_t=U$ and another with $R_s=V$, by the criterion. Their clusters in the partial-split display are exactly $U,V$ by the preceding paragraph. Neither $D_j$ nor $D_k$ can split either pair, since each contains prescribed members of two blocks and cannot be contained in a pair. The two choices therefore give four distinct joint labels at $x,U,V,W$ in this display, impossible.

#### Case 2. Just $A$ is blocked

The central table on $A,x,b,c$ must fail. A minimal failure involving at most two partial splits could be tested with the pivot and one blocker of $A$. A three-column failure containing a blocker is equally impossible. Both would have a display with $B,C$ pendant. Thus there are only two alternatives.

##### A triple missing the unique blocker

The triple has no blocked block. Since its central table at $A$ fails, two of its columns $j,k$ must make different choices. A test with $q,j,k$ and the unique blocker forces $A\subseteq O_j\cup O_k$. A test with the triple and $q$ must use a different central block, also covered. Hence $A$ and this other block are pairs. By the criterion, the remaining column $t$ of the triple must have $R_t=A$. Then $D_t=A$ in the display of all four partial splits. The blocker of $A$ cannot coexist with this split, a contradiction.

##### A minimal failure of all four central constraints

Every central constraint is nontrivial and must retain both prescribed sides. Its omissions in $A$ are private. A free marker can arise only by omitting an entire two-element block and is then also private. Complete any column with just one omission by the private completion lemma in the threshold paper. This preserves minimal failure. Each column with two remaining omissions omits two members of $A$, since omitting an entire marker block has already used both original omissions.

At least two such flexible columns are needed. To see this, draw the tree of the compatible fixed binary splits with only their prescribed internal edges. For one flexible split, two hulls sharing an edge would already conflict with a fixed split. If they meet at just one vertex, resolve it to separate their incident branches. This rules out failure with at most one flexible column.

It follows that $|A|=4$ and two flexible columns $g,h$ omit complementary pairs in $A$. The other two columns $j,k$ omit the four members of $B,C$. If they omit whole blocks, ordinary representatives of $B,C$ in a display of the four partials give the central table. Thus $j,k$ each omit one member of each block and prescribe fixed splits in the central table.

We spell out the two-fixed-splits argument here since the central table has seven leaves. In the unresolved tree of the two fixed splits, both flexible constraints must require a resolution at the same vertex, with all four intersections among their prescribed groups of incident branches present. Otherwise separate the two groups corresponding to a missing intersection, or resolve distinct vertices independently. Both fixed edges are incident to the conflicting vertex, since collapsing a more distant edge preserves the conflict. Each of their two branches must lose a corner when flattened into its individual leaves. Thus neither branch can contain a leaf prescribed by both flexible columns. Each branch has at least two leaves and all four omissions of $g,h$ lie in $A$. So the fixed edges cut off two disjoint pairs partitioning $A$.

Consequently both markers join the $x$ side in each of $j,k$ before restoring the omitted positions. In a display of the four original partials the attachment regions for the two $x$ sides contain $x$ and each meets $[B]$. By Helly put $b$ in the intersection of the two regions with $[B]$. Put $c$ similarly using $[C]$. In both columns the two new paths extend the same side. In $g,h$ the blocks $B,C$ are constant, so their markers are placed inside the respective state hulls. Restrict to the central table to obtain a contradiction.

#### Case 3. Two blocked blocks $A,B$

Any test retaining the pivot and blockers of both $A,B$ must expose $A+x$ or $B+x$. We first show that each of these two splits is directly blocked by some partial split, meaning that both prescribed sides of that partial split cross it.

##### Why a direct blocker is necessary

Suppose $A+x$ has no direct blocker. Set $I=A+x$ and $E=B\cup C$. The $E$ table with one marker for $I$ can be realized from the proper taxon restriction to $E+x$. When $R_j$ meets both $A$ and $E$, we have $L_j\subseteq A$, so the $E$ side imposes no constraint in that column. In every other column the real $x$ works as marker, up to a free label. The pivot separates $B,C$ there.

It remains to mark $E$ on $I$. Only columns with $R_j$ meeting $A$ can impose a condition. In each, all nonomitted members of $E$ have the same label. That label also occurs on $I$, and the opposite prescribed side lies entirely in $I$. In a display of the four partial splits take the component containing the required side after deleting the opposite hull. These are the connected regions where the marker can attach. If they meet pairwise, Helly realizes the marker and gluing gives a full display.

Take two disjoint regions for $j,k$. Their required labels have no common taxon, so $E\subseteq O_j\cup O_k$. Hence $|A|=4$, $|B|=|C|=2$, and $O_j,O_k$ partition $E$. On $I$ both columns are fully prescribed. Their two required sides there are disjoint and nonempty. If their traces on $I$ partitioned $I$, their opposite hulls would be disjoint, each contained in the other required hull, and the open bridge would be available to both regions. Thus the opposite sides have a common taxon. Assigning the marker its two required labels would create all four corners. In particular $j,k$ together forbid the split cutting off $A+x$ in any display.

At least one of $j,k$ requires the marker on the $R$ side, since two $x$ sides always meet. That column blocks $A$. Neither can block $B$, because each has only one prescribed side on $E$. A blocker $h$ of $B$ therefore has both omissions in $A$. Its $R_h$ avoids $A$, or it would directly block $A+x$ since $L_h$ meets $B$. Thus $L_h$ contains the two prescribed members of $A$ and $h$ directly blocks $B+x$. The test $q,j,k,h$ has to expose one of the two forbidden splits. This contradiction proves the assertion for $A+x$ and the other case is symmetric.

##### Four distinct suppliers

Select a blocker of $A$, a blocker of $B$ and a direct blocker of each augmented split. They must be four different columns, since otherwise at most three with the pivot already fail. Denote them by $j,k,l,m$ in that order. No column can serve a second role, for the same reason.

Since $j$ blocks $A$ but does not block $A+x$, we have $L_j\subseteq A$. It cannot have $R_j$ meeting $B$, since that would directly block $B+x$. Hence it omits all of $B$, and symmetrically $k$ omits all of $A$. Write $A=\{a,a'\}$, $B=\{b,b'\}$. Then $|C|=4$ and, after naming the elements,

$$L_j=\{a\},\quad R_j=\{a'\}\cup C,\qquad L_k=\{b\},\quad R_k=\{b'\}\cup C.$$

The remaining two columns omit complementary pairs of $C$. Neither blocks an ordinary block. Since $l$ blocks $A+x$ but not $B+x$, it chooses $B$, while $m$ chooses $A$. Thus $R_l$ contains $A$ and two members of $C$, and $R_m$ contains $B$ and the other two. In the display of the four partial splits $D_l,D_m$ are disjoint by their opposite assignments on $A,B$. But $D_j$ meets both and must lie inside $D_l$ because $D_l$ contains $a$ and $D_j$ does not. This final contradiction proves the claim. $\square$

### 7. Eight taxa with a private pivot singleton

**Claim.** A five-column obstruction minimal under taxon deletion cannot have one column $q$ with nonsingleton blocks of sizes $3,2,2$ and a private singleton $x$, with all four other columns partial splits of arity four.

Call the nonsingleton blocks $A,B,C$, allowing any order. Each partial split $j$ has sides $xL_j\mid R_j$ with two omissions $O_j$, where juxtaposition means union. Each member of the three blocks occurs once among the four omission pairs except one taxon $z$ occurring twice, by the singleton count. Write $D_j$ for the cluster away from $x$ of a separating edge in a display. Thus $R_j\subseteq D_j\subseteq R_j\cup O_j$. Clusters are nested or disjoint.

#### Ordinary and augmented splits

A block $U$ is blocked by $j$ if both prescribed sides meet $U$ and its exterior. Then $L_j$ meets $U$ and $R_j$ meets $U$ and another block. No column can block two blocks since the two block paths would use one edge. A block of size two unblocked in the full family cannot be wholly omitted by any split. Otherwise at least one member has no further omission, and the other can be restored beside it after deletion. All other prescribed labels agree, and the extra omission, if any, asks only for a singleton.

After removing $x$ in any display with $q$, at least two blocks are leaves of the three-state tree. Thus two distinct blocks admit a split cutting off $U$ or $U+x$. Two different augmented splits $U+x,V+x$ are incompatible. At least one ordinary block split must occur. Testing $q$ with up to three blockers shows that at most two blocks are blocked.

If an unblocked $U$ in a test has the augmented split $U+x$, every $R_j$ of that test is confined to $U$ or to its complement. Otherwise $L_j$ must avoid $U$ because $U$ is unblocked, and must lie inside $U$ because $U+x$ is displayed. Reattach the restriction on $U+x$ as a branch next to $x$ in the display without $U$. This realizes the ordinary split of $U$ and preserves an ordinary split at another block.

Hence with at most one block blocked a display can expose two ordinary splits, say $V,W$. If there is a blocked block, it is the remaining one $U$. When $U+x$ itself is exposed, use the three-part construction of Section 6 on $U+x,V,W$, with the rooted restrictions on $V,W$. The central table is on $U,x,v,w$ with markers for $V,W$. A split with $R_j$ inside $V$ or $W$ is trivial here. Every other split gives each marker the side of its prescribed members, or leaves it free if necessary. A display with the required ordinary splits restricts to this table. Conversely, replace $v,w$ in a central display by the rooted restrictions on $V+x,W+x$ of a display of all four partial splits. Each prescribed label across a stem is respected. In the centre only $U$ is nonsingleton for $q$, so this realizes the test.

#### No blocked block in a test

Each $R_j$ is internal to one block or meets exactly two blocks, with $L_j$ all the nonomitted members of the third. In the latter case call the third block the choice of $j$. All three blocks are represented in each such column. If choices agree, all three blocks can be made pendant by rooted restrictions and the branch of the common choice can join $x$ against the other two. The same construction without the last requirement works for no choices.

For different choices $j,k$, a central block $U$ must satisfy

$$U\subseteq O_j\cup O_k.$$

Indeed the two other markers and $x$ give three different corners of the two prescribed splits. A common prescribed member of $U$ would give the fourth. Both omissions contribute. We say the pair covers $U$.

The following check is useful. For a central block $U$, the choices prescribe one of the three rooted triples on $u,v,w$ at each prescribed $u\in U$. The triples group $v,w$ against $u$, or group $u$ with one marker against the other, according to which of $U,V,W$ is chosen. Tie together the members of each internal $R_t\subseteq U$. In the full no-block case, the other markers are never wholly omitted. Thus the cluster containing such an $R_t$ avoids $v,w$, and its members must have the same triple. The same holds for the equivalence relation generated by these ties.

Conversely, whenever each tied component receives at most one triple, the central table works. Use rooted restrictions of a display of the four partials for each component. Attach those assigned to $v$ as adjacent branches grouped with $v$, and similarly for $w$. Join the two resulting subtrees and attach components in the third category outside their union. Unassigned components may use any category. Each internal constraint has its entire far set in one component. Each choice obtains a cluster containing all its prescribed far labels and avoiding its near labels. This proves the test.

##### How many choices?

Three distinct choices are impossible. In a test of those three with $q$ their nonempty prescribed traces on one common central block would have to be pairwise disjoint. That block would have size three and every member would be omitted twice.

If three columns $j,k,l$ make choices, with $j$ different from $k,l$, a central block for them is covered by both $jk$ and $jl$. Every member prescribed there by $j$ is omitted twice, so the trace of $j$ is just $\{z\}$. All other members are omitted by $j$ and prescribed by both $k,l$. No fourth column can make a choice. A fourth agreeing with $k,l$ would require a third omission of $z$, since any block covered by two pairs must contain $z$. A fourth agreeing with $j$ would likewise have trace $\{z\}$ there and duplicate the omissions of the other members.

Thus at most one column $t$ remains when three choices occur. If it prevents this central block, its internal far set must contain $z$ and another member of that block. Then the test $q,j,k,t$ must use a different central block. So must $q,j,l,t$. These alternative blocks must be different, since only the first one contains the repeated omission $z$. Each would require another omission of $j$, which has already used at least one of its two positions. This is impossible.

##### Exactly two distinct choices

Suppose $j,k$ are the only columns making choices and they differ. If only one block $U$ is covered, test $q,j,k$ separately with either remaining column. Neither internal far set can tie two opposite requirements directly. A conflict created jointly by both ties would need the third member $z$ of a three-element block, omitted by both $j,k$. The two internal far pairs would be $\{u,z\},\{u',z\}$ for its remaining members. The two remaining columns then prescribe all three members and require inconsistent rooted triples, contrary to the display of the four partial splits. Hence the common central table works.

If two blocks are covered, both are pairs $U,V$. Each of $j,k$ omits one member of each. To fail at both, the remaining columns must have far sets exactly $U,V$ respectively. The remaining block $W$ has size three. Denote these last columns by $t,s$.

In the display without $q$, place a representative $\alpha$ of $W$ in $[W]$ on the $x$ side of $t$ and $s$ simultaneously. This is possible by Helly. The two allowed regions meet at $x$, and each contains a prescribed member of $W$. Both $j,k$ are constant on $W$. In the resulting tree restricted to $U,V,x,\alpha$, the hulls of $U,V$ are disjoint. In fact at most one of $t,s$ can omit a member of the opposite pair, since all three members of $W$ still need omissions. One of the two columns therefore separates the full pairs. Moreover $[U]$ avoids the hull of $x,\alpha$ and at least one member of $V$, and hence avoids $[x\alpha V]$ by the disjointness just proved. The converse holds for $V$. Thus both pairs are pendant. Collapsing them yields incompatible quartets from $j,k$, a contradiction.

#### Exactly one blocked block

Write $U$ for the blocked block. Both other markers are prescribed in every nontrivial central split, since neither unblocked pair can be wholly omitted. The central table at $U$ must fail. Each pair of constraints in it is compatible by testing with $q$ and a blocker. A failed triple cannot contain a blocker for the same reason.

Suppose a triple missing the unique blocker fails. In that triple no block is blocked. Two choices $j,k$ must differ, or the central table works. Testing them with the blocker forces $U$ to be covered. Testing the triple with $q$ gives another central block, also covered. In particular $U$ is a pair. But then the blocker gives a fixed full split of the five-leaf central table, because it must see both members of $U$ and both markers. This split cuts off a cherry. Every other constraint is compatible with it. After imposing the cherry, compatibility of those constraints is checked on the four remaining positions with a single marker for the cherry. Any failure uses at most two of them by the four-leaf bound, contradicting the tests with the blocker.

It remains to exclude a minimal four-split failure at $U$. There must be six leaves, so $|U|=3$. We give an elementary count for rooted splits with anchor $x$.

Write $xL_j^*\mid R_j^*$ for a central split. On a subset $Z$ of the five leaves other than $x$, draw a clique of colour $j$ on $R_j^*\cap Z$ whenever $L_j^*\cap Z\ne\varnothing$. Only cliques of size at least two add edges. A display requires this graph to be disconnected for each $|Z|\ge2$. At the first fork of the rooted restriction, each active far trace belongs to one branch. Conversely, if every such graph is disconnected, recursively display its components and join them beneath a fresh root. An active far trace stays in a single component, where it is treated recursively if any excluded member is still present. This gives the required clusters. A split with empty near trace other than $x$ asks only for a cluster avoiding the root leaf and imposes no condition.

Take an inclusion-minimal $Z$ with connected graph. All four colours are essential by column minimality. A spanning tree must use all four, so $|Z|=5$. Each far trace has size exactly two. Contracting a far clique leaves at least four vertices since the three other colours remain essential. Hence the graph is a tree with four edges. Removing either of two distinct leaves keeps the remaining edges connected. To avoid a smaller witness, a surviving edge must lose its only near taxon in each removal. Two distinct columns therefore each prescribe only one near taxon besides $x$ and omit two leaves apiece.

All omissions in this central table belong to $U$ and there are at most four. Thus the two other splits are fixed full splits. By the two-fixed-splits argument in Section 2 of the threshold paper, their disjoint pairs must be made up of four distinct omitted leaves of the flexible constraints. This is impossible within $U$ of size three.

#### Two blocked blocks

Let $A,B$ be blocked, leaving $C$. Any test retaining both blockers and $q$ must have the augmented split at $A$ or $B$.

First, each of those two augmented splits is directly blocked, meaning that some partial split has both sides crossing it. Suppose the contrary for $I=A+x$ with exterior $E=B\cup C$. The exterior table with one marker for $I$ is displayed by restricting to $E+x$. If $R_j$ meets both $A,E$ then $L_j\subseteq A$, so that constraint is trivial on the exterior with its marker. In the other cases the real $x$ represents the crossing label whenever needed. The pivot requires only the separation of $B,C$ on the exterior.

On $I$ with a marker for $E$ only constraints whose $R_j$ meets $A$ can matter. In each such column all prescribed members of $E$ carry one label, also present on $I$. In the display of the four partial splits take the allowed marker region for that label, avoiding the opposite hull. If these regions meet pairwise, Helly supplies the marker and gluing yields a display. Thus two regions, from $j,k$, are disjoint. Their required labels share no taxon. Consequently $E\subseteq O_j\cup O_k$, forcing $|A|=3$, $|B|=|C|=2$ and the omissions to partition $E$.

The required sides of $j,k$ on $I$ are disjoint and nonempty. If they partitioned $I$, the opposite hulls, both wholly on $I$, would be disjoint and each would be contained in the other required hull. The open bridge would permit a common marker. Hence the opposite sides meet as well. With the marker this gives four intersections, so $j,k$ together already preclude the augmented split at $A$.

At least one of $j,k$ requires its far label at the marker, since both near labels would meet at $x$. That column blocks $A$. Neither blocks $B$ as all prescribed labels on $E$ coincide in each. Take a blocker $h$ of $B$. Its far set cannot meet $A$ or it would directly block $A+x$, since $L_h$ meets $B$. It prescribes at least one member of $A$ because $|A|=3$. Thus $L_h$ meets $A$, while $R_h$ meets $C$, so $h$ directly blocks $B+x$. The test $q,j,k,h$ is impossible, proving the assertion for both augmented splits.

Choose blockers of $A,B,A+x,B+x$ in that order, named $j,k,l,m$. These four roles must be disjoint. Otherwise at most three columns would preclude every display with $q$. Since $j$ does not block $A+x$, we have $L_j\subseteq A$. Since it does not block $B+x$, its far set misses $B$. Thus it omits all of $B$. Likewise $k$ omits all of $A$. So $A,B$ are pairs and $|C|=3$, and after naming members we have

$$xa\mid a'C,\qquad xb\mid b'C.$$

The remaining columns block no ordinary block. The only way to block $A+x$ alone is to choose $B$, and symmetrically $m$ chooses $A$. Each prescribes a member of $C$. Among their omissions at most one is outside $C$. Thus they have a common prescribed member in each of $A,B$, with the two labels opposite. Their far clusters are disjoint.

One of $A,B$ is fully prescribed in both $l,m$, say $A$. The cluster of $j$ meets both their clusters through $C$. It cannot contain the cluster of $l$ since that contains $a$. Therefore it lies in that cluster and cannot meet the cluster of $m$. This contradiction proves the claim. $\square$

### 8. Eight taxa with a shared pivot singleton

**Claim.** A column- and taxon-minimal obstruction on eight taxa cannot consist of a pivot $q$ with nonsingleton blocks of sizes $3,2,2$ and singleton $x$, and four partial splits of arity four, one of which omits $x$.

Name the blocks $A,B,C$ in any order. The four omission pairs partition the eight taxa by the singleton count. The split $g$ omits $x,z$ for one other taxon $z$. The other three have form $xL_j\mid R_j$. We write $O_j$ for an omission pair, and $D_j$ for the cluster away from $x$ of a separating edge of an anchored split $j$.

Call the splits cutting off $U$ and $U+x$ ordinary and augmented, for a block $U$. A partial split directly blocks a split when both prescribed sides cross it. A blocked block means a directly blocked ordinary split. No column can block two blocks. In particular a block unblocked throughout cannot be a pair omitted in one column, as both members would agree everywhere else. As in the private case, in a display with $q$ at least two blocks have an ordinary or augmented split, at most one of them augmented. At most two blocks are blocked in the full table.

#### What changes when $g$ omits $x$

An unblocked block $U$ with an augmented split can still be made ordinary. Every anchored far set in that test is confined to one side of $U$, just as in the private case. Move $x$ to a new pendant edge at the stem separating $U+x$ from the rest. For an anchored far set inside $U$, the near side reaches the exterior since at most two leaves are omitted. For a far set outside $U$, its hull is wholly outside the stem. In both cases the new near paths avoid the far hull. The split $g$ does not constrain $x$ at all. Other ordinary splits are preserved.

When at most one block $U$ is blocked, a compatible test admits two ordinary splits, at $V,W$ say. If $U+x$ is exposed with $U$ blocked, join the existing marked display of $U+x$ and the internal marked displays of $V,W$ at one centre as in Section 6. The next paragraph verifies the latter two displays independently. Form the central table on $U,x,v,w$ as before. A marker takes the unique crossing label of its block or is free if there is none. A nontrivial central split prescribes the marker whenever a block has a prescribed member. Indeed if there is no crossing label and a nonsingleton side is confined to the block, the central constraint is trivial.

The tests internal to unblocked blocks are always compatible here. A block of size two gives at most three leaves with its exterior marker. A block of size three gives at most four. Two distinct required quartets there would already conflict in the original splits. The crossing labels have a common exterior representative, since there are five exterior taxa and at most four omissions between the two columns. Hence a compatible central table suffices, by joining the marked displays at their stems.

#### No blocked block

We use this description for a test with no blocked block. An anchored far set is internal to one block or makes a choice as in the private case. In the latter case it contains the prescribed members of two blocks, and the near set apart from $x$ consists of the prescribed members of the third. The column $g$ has a side contained in one block. Otherwise both sides meet at least two blocks, and their shared block would be blocked. Treat that side as an internal requirement. The other side of $g$ meets both remaining blocks since $g$ omits only one taxon apart from $x$.

If all choices agree, or there are none, make all three blocks pendant using their marked displays and put $x$ next to the common choice if needed. If choices $j,k$ differ then a central block $U$ must be covered, meaning $U\subseteq O_j\cup O_k$. A common prescribed taxon in $U$ would give four intersections together with $x,v,w$. Every block can be covered by at most one such pair, since omissions are private among the four partial splits. Three choices cannot therefore occur in a test with different choices.

For a covered block $U$, its two prescribed traces $P=U\setminus O_j$ and $Q=U\setminus O_k$ partition $U$ into nonempty sets. In a full no-block case, or when both remaining marker blocks are unblocked throughout, the central display works exactly when no internal requirement in $U$ joins the two traces. The two choices prescribe distinct quartets on $x,v,w,u$ according to whether $u$ belongs to $P$ or $Q$. All members of an internal side separated from both markers have the same quartet, even if $x$ is free in that column. To see this last assertion, the separating edge puts $x$ on one side or the other. If $x$ is with the internal side, $v,w$ are paired. If $x$ is outside, every member of the internal side can be represented by the same leaf. For sufficiency, realize the two required quartets with $P,Q$ as separate pendant groups. More explicitly, root at $x$ and assign the groups to the branch of $v$, the branch of $w$ or outside their union according to the required triple. Each group has size at most two, so internal requirements confined to it hold automatically.

Suppose now no block is blocked in the full table. There must be two different choices. If they cover a unique block the two remaining constraints pass its test separately by four-column compatibility, and the whole display follows. If they cover two blocks, both are pairs $U,V$ with remaining block $W$ of size three. Failure requires two internal sides exactly $U,V$, say $U$ in $g$ and $V$ in the other split $s$. The omissions of $j,k$ exhaust $U,V$. Thus the two internal constraints prescribe all of the opposite pair and at least one member of $W$.

Take a display without $q$. The permitted regions for a representative of $W$ in $g,s$ meet on the open bridge between $[U]$ and $[V]$. Each also meets $[W]$, so Helly places a common representative there. The choices $j,k$ are constant on $W$. Now $V$ is pendant in the restriction to the representative, the two pairs and $x$. Either $U$ or $U+x$ is pendant as well, since $g$ omits $x$. In either case all members of $U$ give the same quartet with $x$ and the two other representatives. The two different choices demand different quartets, impossible.

#### Exactly one blocked block

The central table at the blocked block $U$ must fail. As before, a failure on at most two columns or on three including a blocker is impossible, by retaining the pivot and the blocker in a four-column test.

For a minimal four-column failure, the central table must have six leaves, hence $|U|=3$. All omissions are private and lie in $U+x$. Complete every single omission by the private completion lemma. At least two flexible columns must remain, so these have four distinct omissions exhausting $U+x$, including the omission of $x$ by $g$. The other two columns omit the members of the pair blocks $V,W$, one from each pair per column. By the two-fixed-splits lemma their central splits cut off disjoint pairs partitioning $U+x$. Both markers extend the same side in each fixed split. In a display without $q$ the allowed regions for either marker meet on the open bridge between these pairs and both meet the hull of the marker's block. Use Helly for each. The two extensions avoid the same opposite hull in each fixed column, and the flexible columns are constant on each marker block. This gives the forbidden central table.

Suppose instead that three columns avoiding the unique blocker fail in the central table. Among them two different choices $j,k$ are necessary. With the blocker they require $U$ covered. With the third column and $q$ they require a different central block also covered. Thus $U$ and that other block $V$ are pairs. Each choice omits a member of each pair and retains all of $W$. The third column needs internal side $U$ to prevent central block $U$.

If the blocker were anchored, it would prescribe a full split on the central five leaves, since it sees both members of $U$ and both markers. Its prescribed cherry reduces every other constraint to a test on four leaves. A failure then uses at most two of them, contradicting compatibility with the pivot and blocker.

So $g$ is the blocker and the third column $s$ has $R_s=U$. Its cluster in a display without $q$ is exactly $U$. Indeed it avoids $V$ and can grow only into $W$. At least one of $j,k$ chooses $U$ or $W$. If it chooses $U$, its cluster contains a member of $V$ and all of $W$ but avoids a member of $U$. It is disjoint from $D_s$ by nesting. If it chooses $W$, its cluster meets $D_s$, includes a member of $V$ and avoids $W$, so contains $D_s$. In either case $D_s$ misses $W$. This contradicts the direct blocker of $U$.

#### Two blocked blocks

Write $A,B$ for the blocked blocks. Tests retaining both blockers and $q$ have to expose $A+x$ or $B+x$. If both augmented splits have direct blockers, the four roles of blocking $A,B,A+x,B+x$ require four distinct suppliers. Otherwise three columns and $q$ already fail. But $g$ blocks an ordinary split exactly when it blocks the corresponding augmented split, so cannot serve a single role. Hence some augmented split, say $I=A+x$ with exterior $E=B\cup C$, has no direct blocker.

##### The inside test

On $I$ we need a marker for $E$. For each nontrivial constraint all prescribed members of $E$ have a common label, also present on $I$. In a display of the four partial splits take the marker region containing that label and avoiding the opposite hull. If two regions are disjoint, the required labels have no common taxon. The two omissions must cover $E$. This forces $|A|=3$, $|B|=|C|=2$ and two anchored columns $j,k$ with omissions partitioning $E$.

The two required sides on $I$ are disjoint, nonempty and cannot partition $I$, since in that case the regions would meet on the open bridge between the opposite hulls. Thus the opposite sides meet. Adding the marker produces all four intersections, so $j,k$ already forbid $I$. One requires its far label on the marker, since both near labels meet at $x$. That column blocks $A$. Neither blocks $B$. A blocker of $B$ must block $B+x$ as well. For $g$ this is automatic. For an anchored blocker its far set misses $A$ by absence of a direct blocker of $I$, and at least one member of $A$ must be prescribed. Its near side therefore reaches $A$, and its far set must meet $C$. This gives failure with $q$ and three columns. Hence all regions meet pairwise, and Helly gives the inside test.

##### What can spoil the exterior test?

Mark $I$ by $m$ on $E$. The pivot gives $B\mid C$ omitting $m$. Call an original partial split active if it gives a nontrivial exterior constraint.

A blocker $h$ of $A$ must be anchored and have $L_h\subseteq A$, so is inactive. Every active anchored column has $R_j\subseteq E$, with the marker joining $x$'s side. Indeed a far set meeting both $A,E$ would require $L_j\subseteq A$, giving a trivial exterior test. An active $g$ has a common label on its prescribed members of $A$ and at least one member of $E$ with that label. Every blocker of $B$ is active. For an anchored blocker its far set cannot meet $A$, so it meets $B,C$ while its near side meets $B$. For $g$ both sides meet $B$ and its prescribed members of $A$ are on one side.

The proper test consisting of $q$ and all active columns therefore admits ordinary splits at $A,C$, by the earlier argument for one blocked block. The stem of $A$ realizes the exterior marker for every active column that prescribes some member of $A$. If $g$ is absent or inactive, the taxon restriction to $E+x$ works as well. Consequently failure requires $g$ active and a column $k$ omitting all of $A$. Hence $A$ is a pair and $k$ is anchored. Every failed subtable must contain both $g,k$.

In the exterior table $k$ is fixed, $g$ omits only $z$, the pivot omits only $m$, and the possible fourth active constraint omits two other leaves. All omissions are private. A minimal four-column failure is impossible by completing the single omissions, leaving at most one flexible constraint.

We show that $g,k$ either fail as a pair or fail with the pivot. First work without the pivot in a display of the four original partial splits. Write $g=AP\mid Q$, omitting $x,z$, where $P,Q\subseteq E$ and $P$ is nonempty. Any further active constraint has $x,A$ on its near side, which therefore meets both required regions for $g,k$, at $A$ and $x$ respectively. If an exterior subtable without the pivot fails, Helly implies that the marker regions for $g,k$ are disjoint.

In this event both members of $A$ lie in $D_k$. Indeed the whole hull $[A]$ lies in the region for $g$ and the near component of the chosen edge of $k$ lies in the region for $k$. The blocker $h$ of $A$ has its far cluster meeting but not containing $A$, so $D_h\subset D_k$. It contains every member of $E$ prescribed by $h$. Thus $L_k\subseteq O_h$, which excludes $z$. Disjointness now gives $L_k\subseteq Q$ and $P\subseteq R_k$. If $Q\cap R_k$ were empty, we would have $Q=L_k$. The opposite hulls $[Q],[R_k]$ are then disjoint and each meets the other's required hull. The open bridge is available to both. Thus $Q\cap R_k$ is nonempty. With $m$, the witnesses in $L_k,P,Q\cap R_k$ give all four intersections. The pair already fails.

The only other possibility is a minimal failure on the pivot, $g,k$. Cut at the full exterior split $k$. Neither of the other two constraints directly blocks it. A failure of a marked side requires that its other side have no common prescribed representative for the pivot and $g$, or the original compatible pair on the exterior leaves would display that side. The two omitted positions are $m,z$. Both sides of $k$ have size at least two, so its near side is exactly $\{m,z\}$. In particular $L_k=\{z\}$. The original $k$ blocks the block of $z$, necessarily $B$.

In the failed-pair alternative, too, $g$ or $k$ blocks $B$. Otherwise each of $Q,R_k$ lies inside one of $B,C$. If it met both, the other side has a prescribed member of $E$ and a member outside $E$, giving an ordinary blocker. But to have four intersections $Q,R_k$ must meet, so both are inside the same block. The fourth intersection represented by $m$ could then be represented by a prescribed member of the other block, contradicting compatibility of the original pair.

##### The last possible orders

We have shown that $q,g,k$ forbid $A+x$ and include a blocker of $B$. The column $g$ cannot itself block $B$, since then it blocks $B+x$ as well, and $q,h,g,k$ fail. So $k$ blocks $B$. Also every blocker $h$ of $A$ must avoid blocking $B+x$, or the same test fails. We already know $L_h\subseteq A$, so its far set must miss $B$. Hence $h$ omits $B$ entirely, both $A,B$ are pairs and $C$ has size three. The omissions of $g$ apart from $x$ and of the fourth split $l$ partition $C$.

As $k$ omits $A$ and blocks $B$, the two columns are necessarily

$$h=xa\mid a'C,\qquad k=xb\mid b'C.$$

Indeed $k$ cannot split both $B,C$. Since $z\in C$, the alternative $L_k=\{z\}$ is impossible. The failed-pair alternative requires $b\in Q$, and $g$ blocks neither $B$ nor $C$. As $P$ is nonempty this forces $Q=B$ and $P=C\setminus\{z\}$.

Now $B+x$ must be directly blocked. If it were unblocked, the exterior argument with the roles interchanged would require $g$ active there. But its side $B$ would be replaced by a single marker. Thus $l$ directly blocks $B+x$. This column prescribes $x,A,B,z$. Its far set cannot meet $A$. If it did it would also meet $B$ and the absence of a direct blocker of $A+x$ would force $L_l\subseteq A$. Then $l$ would block $A$, although every such blocker must omit $B$. Consequently its near side includes $A$ and its far set contains $z$ and a member of $B$.

Project in a display of the four partial splits onto the path from $x$ to the nearest point of $[C]$. We have $p(a)<p(a')$ and $p(b)<p(b')$. The split $g$ keeps $[B]$ disjoint from a path joining $a$ to a member of $C$, so $p(b')<p(a)$. The near side of $l$ reaches $p(a')$, but its far side contains the path from a member of $B$ to $z$. These paths intersect. This final contradiction proves the claim. $\square$

### 9. Eight taxa with two three-block columns

**Claim.** There is no obstruction minimal under deletion of columns and taxa on eight taxa with two columns $q,t$ of type $3,2,2,1$ and three partial splits of arity four.

Let $x,y$ be the singletons of $q,t$ respectively. By the singleton count all eight singleton occurrences are private. In particular $x\ne y$. We refer to the nonsingleton classes of $q$ as blocks, in any order $A,B,C$. Write the three partial splits as $xL_j\mid R_j$, with $O_j$ their two omitted taxa. Every block, state or side in our notation is a set of leaves. Juxtaposition means union, and a single letter denoting a leaf can stand for its singleton.

We prove the claim for either choice of $q$ as pivot. We first treat two blocked ordinary splits, then one, then none.

#### Block splits

A column directly blocks a split if at least two of its states cross the split. Say it blocks $U$ if it directly blocks the ordinary split cutting off the block $U$. The other split we use is the augmented split cutting off $U+x$. Each partial split blocks at most one ordinary block, by pairwise compatibility with $q$.

In any display retaining $q$, deletion of $x$ leaves a three-state tree. Its leaves give at least two distinct blocks with ordinary or augmented splits. Two distinct augmented splits are incompatible, so at least one ordinary split is present. Thus at most two ordinary blocks are blocked in the full table, by testing $q$ with up to three blocking columns.

Suppose an unblocked block $U$ in a test has an augmented split. In each retained column other than $q$ every state avoiding $x$ is confined to $U$ or its exterior. Indeed, if the state of $x$ meets $U$, it crosses the ordinary cut and no different state can do so. Otherwise the state of $x$ reaches the exterior because $x$ is private. It crosses the displayed augmented cut. Any different state spanning $U$ and its exterior would cross that cut too. In $q$ the confinement holds by definition. Restrict the display separately to $U+x$ and to all taxa outside $U$, which include $x$. Identify the two leaves labelled $x$ at a junction and add a fresh pendant leaf for $x$ there. In each column the shared state connects through the junction and every other state stays in one piece. This gives the ordinary split of $U$ and preserves any other ordinary block split in the exterior restriction.

Given two ordinary splits at $V,W$, the central table is on $U,x,v,w$, using markers $v,w$ for the two pendant blocks. Each marker carries the unique crossing state of its block, or a free singleton if none crosses. There are also the internal tables on $V$ and $W$, each with a marker for the exterior. Compatibility with both ordinary splits is equivalent to compatibility of the three marked tables. This follows by cutting and gluing the two stems as in Section 2 of the threshold paper. Column $q$ imposes no condition in any of the marked tables. A block of size two unblocked throughout cannot be omitted in full by a partial split. Its members would then agree everywhere else, contrary to taxon minimality.

#### Internal marked tables

We will use the following fact even for a block which is blocked in the full table. Take just those columns that do not block it. Their internal marked table is compatible. Only a size-three block could fail, by two distinct quartets on four leaves. Two partial splits cannot cause this, since their crossing labels have a common exterior representative among five exterior taxa and at most four omissions.

Suppose a partial split and $t$ force two different internal quartets in $A=\{a,b,c\}$. Write the partial split as $ab\mid cR$ with $R$ three exterior taxa, including $x$. The column $t$ has an internal pair $bc$ and a crossing state $aK$ with nonempty exterior $K$. These exterior traces $K,R$ are disjoint by pairwise compatibility. In a display of $q$ with these two columns, $K$ and $R$ cannot even meet the same exterior pair. On the $a$ to $c$ path, the cut for $aK\mid bc$ is nearer $a$ and the cut for $ab\mid cR$ is nearer $c$, with the branch of $b$ between them. Thus every path from $K$ to $R$ meets $[A]$.

This forces $R$ to consist of $x$ and one complete pair. The partial split omits the other pair $B$, and $\varnothing\ne K\subseteq B$. By the same two cuts every member of $B$ must be on the $a$ side of the cut for $aK\mid bc$. In fact if a second member were on the other side, its path to $K$ would traverse this edge of $[A]$. All leaves other than $a$ and $B$ lie on the far side. Since $[B]$ avoids the path from $a$ to that far side, $B$ itself is pendant. A blocker of $B$ could therefore be added to these three columns to give an incompatible proper test. So $B$ is unblocked throughout, contradicting its full omission. In particular, when just $U$ is blocked in a compatible test, both other blocks $V,W$ can be exposed simultaneously. If the two leaf splits after deletion of $x$ correspond to $V,W$, apply the gluing argument above to the augmented one if needed. Otherwise $U+x$ is exposed. Join its existing marked display and the internal marked displays just proved for $V,W$ at one centre. Two states meeting multiple parts would cross the same one of the three cuts, impossible because $U+x$ is exposed and $V,W$ are unblocked. This covers the case where the augmented split belongs to the blocked block itself.

#### Two blocked blocks

Write $A,B$ for the blocked blocks and $C$ for the remaining one. In any test containing $q$ and a blocker of each of $A,B$, the block $C$ is pendant and exactly one of $A+x,B+x$ is exposed. The order along the tree is thus $x,A,B,C$ or $x,B,A,C$. For example, in the former order there is an edge cutting off $A+x$ and a further edge cutting off $C$.

For a specified order, cut at these two edges. Each of $A,B$ has a table on its own members with two additional leaves $L,R$ for the portions before and after it, with the actual leaf $x$ used when it alone precedes the block. There is also the internal table for $C$. These local tests are necessary and sufficient provided neither cut has a direct blocker. For each exterior piece take its unique crossing state as its marker label, or a singleton if none. Glue the trees at the cuts. A state crossing both cuts must use both markers in the intervening tree. If two different states use the two cuts their disjointness there gives disjointness through the gluing. The pivot contributes no further condition in the three local trees.

A blocker of $A$ in a feasible order places two different states across its two distinct stems. In its local table one reaches $L$, the other $R$, and each meets $A$. The same holds for $B$. Thus a blocked pair has its unique four-leaf local tree.

##### When the two blockers fix the order

Choose a blocker of each of $A,B$, possibly the same column. Suppose that for some such choice only one order works with the pivot. Every other column can be tested separately with this core of at most three columns. Consequently neither required cut has a direct blocker, all local tests on blocked pairs work simultaneously by uniqueness, and the internal table on $C$ works by the internal-table result. If both blocked blocks are pairs this finishes.

Otherwise write $A$ for the blocked triple and $B$ for the blocked pair. Only the local table at $A$ can fail. On its five leaves take a minimal failure $F$ of at most three columns. It includes a blocker of $A$. Without any such blocker the internal marked display at $A$ could be used as a pendant group with $L,R$ attached together outside it.

We record two facts about orders. A partial split blocking $B$ cannot permit both orders, since it would have to omit all three members of $A$. Indeed, writing it as $xL_j\mid R_j$, to permit $B+x$ it needs $L_j\subseteq B$ and to permit $A+x$ it then needs $R_j$ disjoint from $A$. Also, if $t$ blocks $B$ but permits both orders, its state at $x$ lies in $B+x$ and meets $B$. Its other state crossing $B$ cannot reach $A$ or $A+x$ would be blocked. That state reaches $C$, and the third nonsingleton state contains all of $A$ except possibly $y$. To check the last assertion, both members of $B$ are already used by the two crossing states, and at least two members of $A$ still need a label. Thus in the two orders the local requirement at $A$ is identical. Its state in $A$ avoids the path between $L,R$, crossed by the state joining $B$ to $C$ in one order and by the state joining $x$ to $B$ in the other.

The local requirements at $A$ of partial splits feasible in both orders are likewise identical. An active split there either separates $L$ and $R$ with members of $A$ on both sides, or separates an internal side in $A$ from both markers and its other prescribed members of $A$. In either order the left label is given by $x$ and the right one by a prescribed member of $C$. No partial split wholly omits $C$. These statements also hold for a split active in just the chosen local table and feasible in both orders, since the two labels already occur on $x,A,C$.

It follows that $F$ contains no blocker of $B$. Otherwise a display with $q$ and $F$ has one of the two orders. The chosen order is impossible by failure at $A$. The other is excluded if any partial split in $F$ blocks $B$. In the remaining case $t$ blocks $B$ and permits both orders, in which all local requirements in $F$ agree.

In a display of $q$ and $F$ we can now expose $B,C$ as ordinary blocks, since only $A$ is blocked there. This gives a tree on $A,x$ and two markers $b,c$.

**Chosen order $x,B,A,C$.** Remove $b$ and use $x,c$ for the markers of $A$. This already gives the required display. For $t$, if present, a state crossing from $B+x$ to the right without containing $x$ would force the state of $x$ to be confined to $B+x$, since the cut has no direct blocker. These two states would then both cross $B$, which was excluded. Thus $x$ supplies the left label whenever needed. The right label comes from $C$ by construction.

**Chosen order $x,A,B,C$.** We must represent $B,C$ by one marker $m$. For each active partial split $c$ represents it, and $b$ works as well unless the split omits $B$ entirely. Thus failure requires $t\in F$ with its required marker state reaching $B$ but missing $C$, and a partial split $f\in F$ omitting all of $B$. Otherwise use one common representative and delete the other. No member of $B$ can be $y$, and both have the same state in $t$ since $t$ does not block $B$. That state is $B+u$ for one $u\in A+x$. The pair $C$ must itself be a state of $t$. Its members cannot join that state and cannot reach $A+x$ by the prescribed cut. Thus $y\in A$, and $t$ requires the quartet $mu\mid (A+x)\setminus\{u,y\}$.

The blocker of $B$ is a partial split outside $F$ and fixes the chosen order with any blocker of $A$. Thus $|F|=3$, since otherwise we could test these columns along with $q$. Write $j$ for its third member. The split $f$ is full on the five local leaves. In a minimal three-column failure there with a fixed split, the other two constraints are quartets and their omitted leaves are precisely the two members of the fixed cherry, by the five-leaf argument in Section 4 of the threshold paper. The two omissions are $y$ and some $r\in A$. Hence $f$ cuts off $\{y,r\}$.

Take the display without $q$. For the marker $m$ use the allowed regions for the three required labels, ignoring the pair $C$ of $t$ as it is absent in this local test. The region of $j$ meets those of $f,t$ on prescribed members of $C,B$ respectively. If $u\ne r$, the regions of $f,t$ meet at $u$. If $u=r$, their respective opposite hulls are $[\{y,r\}]$ and $[(A+x)\setminus\{u,y\}]$. They are disjoint by $f$ and each meets the required hull of the other constraint. The open bridge works. Helly now gives the common marker, contradicting failure of $F$.

##### When every choice of two blockers permits both orders

A column cannot itself block both blocks and permit both orders. To block $A$ while allowing $A+x$ its state at $x$ must meet $A$ and be confined to $A+x$. Otherwise both states crossing $A$ still cross $A+x$. The symmetric condition for $B$ is incompatible.

Every partial blocker of one block omits the entire other block, as seen above. If $t$ blocks neither, both $A,B$ are pairs. We have two blockers of the forms

$$xa\mid a'C,\qquad xb\mid b'C.$$

The remaining partial split prescribes $x,A,B,y$, omitting the other two members of $C$. It cannot block $A$ or $B$, since in the present case a blocker of either must omit the whole other pair. It therefore treats each of these two pairs as a unit. Since $t$ does not block any ordinary block, it groups $A,B,C\setminus\{y\}$ as three pairs with $x$ joining one of them. In fact each pair is constant there, and the sizes force the stated grouping.

In a display without $q$, project from $x$ to the nearest point of $[C]$. We have $p(a)<p(a')$ and $p(b)<p(b')$. Hence $x$ cannot join $C\setminus\{y\}$ in $t$, as its hull would meet both pair paths. Say $x$ joins $A$. This forces $p(a')<p(b)$. The only split on $x,A,B,y$ that could work with the two blockers and the pivot without contradicting this order in the pivot deletion is $xA\mid By$. Indeed one of the two prescribed orders has to work, and the only other feasible split is $xB\mid Ay$, giving $p(b')<p(a)$. The compatible order $x,A,B,C$ now satisfies every column. Use successive leaves in the order $x,a,a',b,b'$ followed by the pendant tree on $C$. The first two leaves $x,a$ form the end cherry. The last block may use any tree on $C$.

It remains that $t$ blocks one block, say $A$, and a partial split blocks $B$. The latter omits $A$, so $A$ is a pair. The state of $x$ in $t$ is $xa$. The other state crossing $A$ contains $a'$ and reaches $C$ but not $B$, since $B+x$ also has to be possible. The last state contains every prescribed member of $B$ and cannot reach $C$, since that too would block $B+x$. This gives

$$xa\mid a'(C\setminus\{y\})\mid (B\setminus\{y\}).$$

The local table at $B$ requires the group $B\setminus\{y\}$ off the path between the two markers in both orders. The blocker of $B$ puts some of $B$ on each end, so $y\in B$, $B$ has size three and $C$ is a pair. The blocker separates $y$ from $B\setminus\{y\}$, assigning the two groups to the ends in one fixed order. The local tree is determined, since the pair must be a cherry off the path.

The two remaining splits omit complementary pairs in $(B\setminus\{y\})\cup C$, one from each since neither may omit $C$. Neither can block $A$ or $B$, as the opposite block is not wholly omitted. Each prescribes $A$ in full, $y$, a second member of $B$ and a member of $C$. In the indicated two orders the two represented members of $B$ occupy distinct positions. Thus each split has to group $x$ with the nearer of $A,B$ against the other group and the represented member of $C$. Each must work in some order, and they must require opposite orders or the whole table works.

Write the requirements as $xB_f\mid A c$ and $xA\mid B_l c'$, where $y$ belongs to both $B_f,B_l$. In a display without $q$, project onto the path from $x$ to $y$. The former split puts $a,a',c$ at one projection, since their hull avoids this path. The latter puts $c'$ strictly farther from $x$. But then $[xa]$ and $[a'C]$ meet at the projection of $a$, contradicting $t$. This finishes the two-block case.

#### Exactly one blocked block

Let $U$ be the blocked block. In every compatible test with $q$ and a blocker of $U$, the earlier placement argument exposes both other blocks $V,W$. Each internal marked table there is compatible, since on at most four leaves a failure would use at most two columns. These could be tested with $q$ and the blocker. The central table at $U$ must therefore fail. No pair of its columns can fail, and a failed triple cannot include a blocker of $U$. We first exclude a failure minimal on all four central columns. We will return to a failed triple after developing the tests without blockers.

##### A four-column central failure

It requires six leaves by the five-leaf bound. Thus $U$ has size three and $V,W$ are pairs. In each of the three partial splits both markers must be prescribed, since neither block can be wholly omitted and the central constraint must be nontrivial. Each central partial split omits only members of $U$. These omissions are private. In particular any member of $U$ nonsingleton in $t$ stays nonsingleton in its central restriction. A partner outside $U+x$ would still be represented by a marker.

Complete any partial split with one private omission. This preserves a minimal four-column failure. At most one of the three resulting splits can still have omissions. At least two are fixed.

If $t$ gives a partial split too, its only possible omissions are $y$ if in $U$ and markers whose whole pair is an internal state of $t$. Indeed at most one member of each pair can be $y$ and every other member has a partner. If the other member is $y$, that partner lies outside and the marker is prescribed. All these omissions are private. Complete a single one if necessary. A failure requires two flexible splits, since the compatible fixed splits can always be resolved to meet a single flexible constraint compatible with each individually.

The two flexible splits must be a partial split $f$ omitting two members of $U$ and the split from $t$ with two omissions. These last omissions have to be $y$ in $U$ and one marker, say $v$. Indeed when $y$ is outside $U$, its block must have a prescribed marker. Thus the two remaining splits $j,k$ have their four original omissions in $V,W$, one in each per column. By the two-fixed-splits argument the fixed splits cut off disjoint pairs $P,Q$, each with one omitted leaf from each flexible column. Say $P=\{v,u\}$ and $Q=\{y,u'\}$. The central $j$ cuts off $P$, the central $k$ cuts off $Q$, and $x,w$ belong to neither.

In a display without $q$ put $v$ in the intersection of $[V]$ and the original prescribed hulls of $j,k$ containing $u$. All three intersect pairwise. Similarly put $w$ in the intersection of $[W]$ and the two hulls containing $x$. Both marker labels in each fixed split are now realized inside their original hulls. The split $f$ is constant on both blocks, and $t$ leaves $v$ free and is constant on $W$. Indeed $t$ isolates $y$ in $U$ and neither member of $W$ is singleton, so unblocked $W$ is constant there. This gives the central display.

##### When the central column of $t$ is a matching

The only remaining nontrivial case has three pairs on the six central leaves. We give the resolution argument explicitly. Start with the unresolved tree with just the fixed internal splits. For each matching pair draw its path. No two paths use the same edge since a fixed split would be blocked. At each unresolved vertex, the two branches of each passing path can therefore be grouped together independently of the other paths.

With one remaining flexible partial split, its two prescribed hulls already avoid each other or meet at a single vertex, since an edge in both would conflict with a fixed split. Only at a common vertex can it obstruct the path grouping. There, let the two groups of incident branches specified by the flexible split be the red and blue groups. If at most one matching path uses both a red and a blue branch, put a separating edge between the two groups. Assign uncoloured partners to the appropriate sides and keep every same-side pair in its own branch off this separation. The single path across the edge, if present, is then disjoint from every other path. Thus a conflict requires two matching paths running between red and blue.

Those two paths alone, regarded as a partial split omitting the third pair, would give a four-column failure with the flexible split and the two fixed splits. Minimality follows since imposing just those two paths weakens $t$. The two-fixed-splits lemma forces both fixed pairs to have one member of the omitted third matching pair and one member prescribed by the other two matching paths. Each fixed pair would then be crossed by two matching paths, including the third. This violates pairwise compatibility. This finishes all four-column central failures.

#### Tests without a blocked block

We now consider either the full family when no block is blocked, or the failed central triple avoiding the sole blocker above. Call the columns other than $q$ under consideration the test columns. In the second situation the triple is compatible with $q$ and must permit a different central block from $U$.

For a partial split with no block blocked, either $R_j$ is internal to one block, or $R_j$ meets exactly two blocks and $L_j$ consists of all nonomitted members of the third. In the latter case we say the column makes a choice of that third block. In terms of the three ordinary markers and $x$ it prescribes a quartet, pairing the chosen block with $x$. Its trace in each block consists of all prescribed members.

For $t$ call a nonsingleton state external if it meets more than one block or contains $x$. Without a blocker each block meets at most one such state. The state containing $x$ is always external. Either it is the only one, or there is one further external state meeting exactly two blocks, with the state of $x$ reaching the third. Only the latter case gives a choice, defined by the same quartet. The trace in each block means the set of members in external states.

If $t$ makes a choice we can name the blocks as follows.

$$A=\{a,h,h'\},\qquad B=\{b,y\},\qquad C=\{c,c'\}.$$

The third nonsingleton state of $t$ is the internal pair $H=\{h,h'\}$. Indeed each block must supply a member of an external state, so the internal state can only be a pair in the triple, which leaves $y$ in a pair block. The three traces of $t$ are $\{a\},\{b\},C$.

If there are no choices or all choices agree, display the three marked internal trees as pendant blocks with the chosen one next to $x$. An internal state remains within its block. Each external state connects through the corresponding markers according to the common quartet. This gives a display and works for every central table. Hence there must be different choices.

##### What a central block must carry

Let $Z$ be a possible central block and let $v,w$ represent the two others. Each choice prescribes, for every member of its trace on $Z$, a quartet on that member and $x,v,w$. Different choices give different quartets. Thus for any two different choices their traces on $Z$ must be disjoint. Say they cover $Z$ when this condition holds.

On a binary display the three directions for a taxon in $Z$ are the three branches of the minimal tree on $x,v,w$. Taxa assigned to two different branches have a path meeting every path between two of $x,v,w$, through the central vertex of the tripod. In particular a group whose hull avoids a path between two of those markers has only one direction. Conversely any two distinct directions for two groups can be realized by attaching each group in its prescribed branch. For two singleton groups this determines the unique binary tree on five leaves. We use these facts below.

#### Finishing a failed central triple

Let the triple avoid the unique blocker of $U$. Two different choices in it have to cover $U$, by testing them with the blocker and $q$. They must also cover another possible central block of the triple with $q$.

If both choices are partial splits, the two covered blocks must be pairs, since there are only four omissions. In particular $U$ is a pair. If any partial split blocks this pair it is a full split on the five central leaves, as both markers are prescribed. The cherry it fixes reduces every other constraint to a test on at most four leaves, and a failure needs only two other columns, already excluded. Thus $t$ is the blocker and the triple consists of partial splits only.

Name the other covered pair $V$ and the remaining block $W$. Both choices prescribe all of $W$ and one member of each pair. The third split cannot make another choice, as it prescribes all of $U$ and the central table at $U$ is pairwise compatible. It must have far side exactly $U$, since a split internal elsewhere gives no central constraint. In a display without $q$ its far cluster contains $U$ and misses $V$. At least one choice is $U$ or $W$. The former gives a cluster disjoint from the far cluster, containing all of $W$ and a member of $V$ and excluding a member of $U$. The latter gives a cluster containing the far cluster and avoiding $W$, since it meets both pairs. In either event the third split has cluster exactly $U$. This is incompatible with its being blocked by $t$.

##### When one choice comes from $t$

Use the notation $A,B,C,H$ above and let $f$ be the differing partial choice. Since $t$ prescribes all of $C$, the two covered blocks must be $A,B$, and $f$ omits $a,b$. The unique blocker $l$ is a partial split. The full-cherry argument just given excludes $U=B$, so $U=A$.

Write $k$ for the last partial split. Its omissions and those of $l$ partition $H\cup C$, with one member of each pair apiece. Neither can omit all of the unblocked pair $C$. On the central table at $A$, the two choices assign different directions to $a$ and to $H$. The column $k$ cannot make a choice, since it prescribes both $a$ and a member of $H$ and the central constraints are pairwise compatible. Its internal side must meet both groups, or the assigned groups can be attached separately with $H$ a cherry. Thus after renaming

$$k=ah\mid xBc,\qquad O_l=\{h,c\}.$$

The blocker $l$ separates $a$ from $h'$, keeps all of $B$ together and has one of $x,c'$ with the member of $A$ opposite $B$.

Here is a path proof that the four columns other than $q$ cannot have a display. Take a binary display and let $o$ be the median of $x,a,c$. Call its branches $X_0,A_0,C_0$ according to these three taxa. The split $k$ puts $h$ in $A_0$ and $[ah]$ avoids $[xBc]$. The taxa $b,y$ lie in different branches at $o$. Indeed the choices prescribe different quartets on $x,a,b,c$ and $x,h,y,c$, and the median of $x,h,c$ is again $o$. In particular $o$ lies on $[B]$. In $t$ one of the two external states has its hull through $o$, since it joins two of the three arms of $x,a,c$. The internal path $[hh']$ avoids $o$, so $h'$ also lies in $A_0$.

If neither $b$ nor $y$ belongs to $A_0$, one lies in $C_0$. Its quartet groups it with $c,c'$, against $x$ and $a$ or $h$. Thus $c'$ also lies in $C_0$. No path from $a$ or $h'$ to $x$ or $c'$ can avoid $[B]$, contrary to $l$.

Otherwise let $d$ be the member of $B$ in $A_0$ and let $p=a$ if $d=b$, or $p=h$ if $d=y$. The corresponding choice groups $p,d$ against $x,c,c'$. Put $r$ at the median of $o,p,d$. It lies on $[B]$ and on $[pd]$. The taxa $a,h$ are together in the component of $p$ off $r$, since $[ah]$ avoids the path from $o$ to $d$ by $k$. The opposite hull $[xC]$ contains $o$ and avoids $[pd]$, so $x,c'$ are outside that component. A path from $a$ to either of them meets $r$. For $d=b$ the path $[hh']$ avoids $[ab]$ by $t$, so $h'$ stays in the same component as $h$ and the conclusion holds for $h'$ too. For $d=y$, the two hulls $[Hy]$ and $[xC]$ of $f$ contain $r$ and $o$ respectively and are disjoint. Their bridge is part of the path from $r$ to $o$, contained in $[B]$. Every path from $h'$ to $x$ or $c'$ uses this bridge. In each case $l$ is impossible. This excludes the last failed triple.

#### No blocked block in the full table

All internal marked tables are compatible by the internal-table argument above. Some two choices differ.

##### When $t$ makes no choice

Two partial splits $f,g$ make different choices. There cannot be another partial choice. Indeed the three could be tested with $q$, and a central block for them would have to be covered by two different pairs. Its members are omitted only once.

Suppose only one block is covered by $f,g$. It is the required central block when adding either remaining column. If it has size two the two directions determine the unique central tree, which therefore meets both other constraints. If it has size three, the two traces partition it into a pair $P$ and a singleton. A nontrivial central requirement of the third partial split must have far side $P$. It prescribes the whole block, and its internal side must give the same direction to all its members. If it is trivial there is nothing to add. In the nontrivial case the members of $P$ agree in $t$. Neither is omitted there, only one state can cross the block, and a different internal pair would prescribe a conflicting quartet on the internal marked table. Take the central display with $t$ and the two choices and make $P$ a cherry by replacing one member with a copy of the other. This preserves both choices, since each treats the two members together or omits both. It also preserves $t$ and satisfies the last split.

If two blocks are covered, both are pairs $U,V$. The remaining triple $W$ contains $y$. Each choice covers one member of each pair by omission, and prescribes all of $W$. The central tree at either pair is uniquely fixed. To prevent both trees the third partial split $k$ must have far side one pair $U$, and $t$ must prevent the tree at $V$.

Since $t$ makes no choice, only its state at $x$ is external. The two internal states are in different blocks. Both pairs are constant in $t$. Thus $U,V,W\setminus\{y\}$, all pairs, are the three groups of $t$ apart from $x,y$, with $x$ joining one of them. If $x$ joined $V$, the central constraint at $V$ would be trivial. So $V$ is a separate pair of $t$.

Use a display without $q$. Take a representative $w$ for $W$. If $x$ joins $U$ in $t$, let $w=y$. If $x$ joins $W\setminus\{y\}$, put $w$ in the intersection of $[W]$ and the hulls of the two states at $x$ in $k,t$. These hulls meet at $x$ and each meets $[W]$, so Helly applies. The choices are constant on $W$. The split $k$ separates $U$ from $x,V,w$. Moreover $[V]$ avoids $[xU]$ in the first case or $[xw]$ in the second. Thus both members of $V$ have the same direction relative to $x,w$ and a representative of $U$. Both members of $U$ also give the same quartet. The two choices are incompatible on these representatives, a contradiction.

##### When $t$ makes a choice

Use $A=\{a,h,h'\}, B=\{b,y\}, C=\{c,c'\}$ as before. Let $f$ be a partial split making a different choice. The possible central blocks for $q,t,f$ are $A$ if $f$ omits $a$, and $B$ if $f$ omits $b$. No second partial split can also differ from $t$. In a test of those three with $q$ the two would have to omit the same taxon.

Suppose another split $k$ makes the choice of $t$. Testing $q,t,f,k$ requires $A$ as centre since both partial splits prescribe $y$. The trace of $k$ cannot meet $H$. Indeed $f$ prescribes a member of $H$ in its own direction, and the whole pair $H$ has that direction. Its hull in the central tree avoids the path between two of the three markers $x,b,c$ joined in an external state of $t$, with the letters $b,c$ here denoting representatives of their blocks. Hence $k$ omits precisely $H$. This makes the two members of $H$ identical in all remaining columns. The last partial split prescribes the whole of $A$ and cannot separate $H$ without either blocking $A$ or prescribing a different internal quartet there from $t$. Deleting and restoring one of the two rows now contradicts taxon minimality. So $t,f$ are the only choices.

On a central $B$ their two directions give the unique tree. On a central $A$ they fix one direction for $a$ and a different one for both members of $H$. All internal partial requirements passing separately there pass together by making $H$ a cherry. Indeed an internal far set in $A$ must be confined to $H$ since the other markers are prescribed. Any omitted members impose no condition. With $H$ a cherry the remaining external states of $t$ are separated by the prescribed quartet, and the branch of $H$ is disjoint from both hulls.

Thus failure requires both centres to be available for $t,f$, and one remaining column to exclude each. The split $f$ omits $a,b$. The other two omission pairs partition $H\cup C$, one from each pair. The split $k$ preventing $A$ must tie $a$ to one member of $H$. The split $l$ preventing $B$ has internal side $B$. After naming members they are

$$k=ah\mid xBc,\qquad l=B\mid x a h' c'.$$

In a display without $q$, choose a representative of $C$ in $[C]$ and in the two near hulls of $k,l$. They meet pairwise at $x,c,c'$. The states at $C$ are constant in $f,t$. The split $k$ now lets us use $a$ and $h$ interchangeably in a quartet with $x$, this representative and either member of $B$. The split $l$ lets us use $b$ and $y$ interchangeably with $a$ and the same two other leaves. But $f,t$ require different quartets. This proves the no-block case. $\square$

### 10. Conclusion

The reduction in Section 1 lists every shape for a smallest nongrid example. Section 2 identifies the grid on six taxa. Sections 3–9 exclude the remaining shapes. This contradicts the existence of such an example and completes the proposed proof of Theorem B. $\square$

Together with Theorem 1.1 of the threshold paper this gives a concrete test for four-local families. After identifying duplicate rows within each five-column restriction, incompatibility is equivalent to finding the six-row grid in some five columns. The threshold argument needs only the full-arity result, so the two claims can be reviewed separately.

### Dependencies and contributions

The six-taxon lower-bound construction is due to the prior work cited in Section 1 of the threshold paper, including [Habib and To](https://doi.org/10.1007/978-3-642-23038-7_11) and [Shutters, Vakati and Fernández-Baca](https://doi.org/10.1186/1748-7188-8-11). That paper gives the prior dissemination and exploratory computation credits for the project.

ChatGPT and Codex assisted with development, drafting and review. This companion incorporates the seven-taxon partial-split argument, the nine-taxon proof and the geometric corrections developed during the Codex-assisted review. The finite calculations are independent checks and are not used as lemmas. The classification is a proposal for mathematical review. No independent expert sign-off or proof-assistant verification is claimed.
