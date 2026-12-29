# Local compatibility for five-state characters

**Tanmay Patil with OpenAI Codex** • 28 December 2026

**Review materials** · [Record](https://github.com/TanmayPatil-1/math-research-records/blob/5568879cd1b2475b9374eafb219104161c02e759/records/perfect-phylogeny-five/NOTE.md) · [PDF](https://github.com/TanmayPatil-1/math-research-records/blob/5568879cd1b2475b9374eafb219104161c02e759/records/perfect-phylogeny-five/Five-state-compatibility.pdf) · [Source and replay files](https://github.com/TanmayPatil-1/math-research-records/raw/5568879cd1b2475b9374eafb219104161c02e759/records/perfect-phylogeny-five/OpenBio-five-state-2026-12-28.zip) · [Verification guide](https://github.com/TanmayPatil-1/math-research-records/blob/5568879cd1b2475b9374eafb219104161c02e759/records/perfect-phylogeny-five/VERIFICATION.md)

Source archive SHA-256 `0b984e2e6f4d64c141004f9f403c99c9ac62b6664e119d74c217c42107a80885`

This note proposes an upper bound for the five-state extension of the local-obstructions problem. It is submitted for manual review. The existing four-state witness record is unchanged.

## Question and main claim

Let a character be a complete partition of a finite nonempty set of taxa into at most five states. The characters are compatible if, for each one, the subtrees spanning its different states are disjoint in a single common tree. How many characters at a time must we check to guarantee a common display?

We propose **$f(5)=7$**. Every incompatible family contains an incompatible subfamily of at most seven characters. A known example shows that seven are sometimes necessary. Our argument for the upper bound gives a further restriction at equality. If seven characters are incompatible but every six are compatible, then **each of the seven uses all five states**. Chapter 24 recovers the earlier proposed four-state answer as a consequence.

**Review status.** This proof proposal awaits independent review. Lean reduces the two claims together to an arity test on at most 16 taxa and a compatibility test on at most 22 taxa. Checking them requires further arguments, searches and propositional certificates. Chapter 25 explains which steps are outside the Lean kernel.

**A separate exact theorem.** If each character has at most two nonsingleton states and at most $s$ states in total, the threshold on a fixed set of $n$ taxa is exactly $s$ whenever $s\ge4$ and $n>(s-1)(s-2)$. The proof in Chapter 24 combines a test by linear inequalities with a count of singleton states. It is formalized in Lean without computational hypotheses.

## How to read this argument

An ordinary character has two nonsingleton blocks. A multiple character has at least three. Every singleton counts as an observed state.

Omit one character from a minimal obstruction to get a display tree. A split available in several omissions can expose a smaller obstruction. Cut at that split, replace one side by a marker and count the states lost. This limits the possible configurations even when the number of taxa is unknown.

* **Chapters 1 to 3** establish the lower bound, the terminology and two tests for private singleton states.
* **Chapters 4 to 6** handle small tables and binary splits. The six-character arity bound uses the census through eleven taxa. Chapter 6 also uses the marked-table search of Chapter 5.
* **Chapters 7 to 17** prove the arity statement for seven characters. The final calculation checks 5,693 formulas, including cases also excluded by hand.
* **Chapters 18 to 24** deduce the upper bound for an arbitrary number of characters. This part uses the two inputs listed in Chapter 18 and the preliminary lemmas, including the six-character arity bound from Chapters 2 and 4.
* **Chapters 25 and 26** describe the checks, their limitations and the sources of the argument.

## Contents

1. [Why seven characters are necessary](#1-why-seven-characters-are-necessary)
2. [Definitions and preliminary bounds](#2-definitions-and-preliminary-bounds)
3. [The supplier lemma for private gaps](#3-the-supplier-lemma-for-private-gaps)
4. [Exhaustion through twelve taxa](#4-exhaustion-through-twelve-taxa)
5. [The binary case at seven characters](#5-the-binary-case-at-seven-characters)
6. [A binary split at six characters](#6-a-binary-split-at-six-characters)
7. [An ordinary ternary at seven](#7-an-ordinary-ternary-at-seven)
8. [Three or four blocks without gaps at seven](#8-three-or-four-blocks-without-gaps-at-seven)
9. [Three tools for the remaining pivots](#9-three-tools-for-the-remaining-pivots)
10. [Two terminals for a marked obstruction](#10-two-terminals-for-a-marked-obstruction)
11. [Three blocks and one gap at seven](#11-three-blocks-and-one-gap-at-seven)
12. [Five blocks without gaps at seven](#12-five-blocks-without-gaps-at-seven)
13. [A private gap at a four-state character](#13-a-private-gap-at-a-four-state-character)
14. [Three blocks and a private gap](#14-three-blocks-and-a-private-gap)
15. [Private pairs with matching states](#15-private-pairs-with-matching-states)
16. [The census for seven characters](#16-the-census-for-seven-characters)
17. [Boolean certificates for seven characters](#17-boolean-certificates-for-seven-characters)
18. [Families of eight or more characters](#18-families-of-eight-or-more-characters)
19. [One gap and three or four blocks](#19-one-gap-and-three-or-four-blocks)
20. [Universal proposals with two gaps](#20-universal-proposals-with-two-gaps)
21. [A multiple character and a merger](#21-a-multiple-character-and-a-merger)
22. [Six fixed omissions at eight characters](#22-six-fixed-omissions-at-eight-characters)
23. [Conflicts on five parts](#23-conflicts-on-five-parts)
24. [Neighbouring characters and the upper bound](#24-neighbouring-characters-and-the-upper-bound)
25. [Computational checks and scope](#25-computational-checks-and-scope)
26. [Sources and acknowledgements](#26-sources-and-acknowledgements)

## 1. Why seven characters are necessary

The lower bound is due to [Shutters, Vakati and Fernández-Baca](https://arxiv.org/abs/1205.5779). The example below is the cyclic form of the third matrix in [s-d-h's classification](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/661), taking the rows in order $0,1,6,3,2,4,5$. We include a direct proof for completeness. There is no claim of priority for this bound or example.

Number seven taxa cyclically modulo seven, and put $e_i=\{i,i+1\}$. Character $i$ has two blocks $e_i,e_{i+3}$ and the three remaining taxa as singletons. A display must give disjoint paths to the two pairs in each character.

We can take a binary unrooted tree, since resolving higher degrees preserves disjointness. Mark a tree edge by the indices $j$ for which the path joining the pair $e_j$ uses it. For any edge, walking around the cycle of taxa switches sides an even positive number of times. Thus the number of marks is positive and even. No two marks can differ by three modulo seven. The forbidden pairs on the indices themselves form a seven-cycle, so an independent set has size at most three. There must therefore be exactly two marks. Their cyclic distance is one or two, so the smaller side of the tree edge has at most two leaves.

This is impossible. Take a vertex for which each incident branch has at most three leaves, obtained by moving towards a branch of at least four leaves while there is one. The edge just traversed cannot be traversed back, so the walk terminates. The three branch sizes sum to seven, and some branch must have size three.

Now omit character $i$. Make a split with smaller side $i+1,i+2,i+3$, containing a cherry on its first two leaves. On the other side join the cherries $\{i+4,i+5\}$ and $\{i+6,i\}$ at the endpoint of the splitting edge. The only edge whose pair of marks differs by three is the specified split, with marks $i,i+3$. Two paths with distinct endpoints in a binary tree that meet at a vertex necessarily share an edge. Consequently all six remaining characters display. This proves $f(5)\ge7$.

## 2. Definitions and preliminary bounds

We use finite sets of taxa. A character is an unordered partition of the same set into at most five nonempty states. An occurrence of a singleton state is a *gap*, and every state of size at least two is a *block*. These gaps are observed, distinct states. A block of one character may meet any number of states of another. Arity is the number of states, including gaps. Write $ab$ for the type with arity $a$ and $b$ blocks, and identify a character with its label or column. Characters with two blocks are called *ordinary*, those with three or more *multiple*. A character with fewer than two blocks imposes no restriction. A character is low if its arity is below five.

A display is a tree with the taxa as leaves. Within each character the hulls of its states must be pairwise vertex-disjoint, where the hull is the minimal connected subtree spanning the state. This definition is equivalent to labelling the tree so that each state occurs on a connected set of vertices. One direction uses the given connected sets, and the other grows the disjoint hulls to a connected partition one adjacent vertex at a time per character, independently across characters. If taxa can label internal vertices, attach copies as new leaves and take the spanning subtree. Resolve vertices of high degree and suppress unlabelled degree-two vertices to obtain a binary display. These operations preserve disjointness. Two intersecting hulls of disjoint leaf sets in a binary tree share an edge, since each uses at least two incident edges at a common internal vertex.

A family is compatible if it has a display. It is $s$-local if each subfamily of at most $s$ labels is compatible. An *obstruction* is any incompatible family for which every character deletion is compatible. An *omission* deletes one character of the given family. Its label is the deleted character's index. An omission *admits* a proposed character if it has a display also displaying that proposal. Admission of a proposal implied by a display always means that the same tree can display it. A split is *exposed* in an omission if some display has an edge giving that split. A binary character with two blocks is displayed precisely when its split is exposed. A both-minimal obstruction also becomes compatible after each single taxon deletion. Minimising the taxa of an obstruction under restriction keeps every label essential, since any label deletion of the restriction has a display obtained by pruning. A display of an omission in which specified characters are retained is often called a row. In tables of character states, rows instead refer to individual taxa.

### Cuts, proposals and markings

**Marked tables.** A state crosses a split if it meets both sides. A character blocks the split if it has two crossing states. An exposed split is unblocked by every retained character. At an unblocked split form a marked table on each side, replacing the other side by a leaf carrying the crossing state in each character, or a fresh singleton when there is no crossing. The arity does not increase, since in the latter case at least one original state disappears. An edge exposing the split supplies both marked displays by cutting at the edge. Conversely join two marked displays in place of the marker leaves. Only the crossing state of each character can use this join.

For three parts with unblocked boundaries and marked displays on all three, join their displays at a new centre. At most one state per character spans parts, since two such states would cross the same part boundary. This also works with singleton parts. A state confined to one part has no need to reach the join.

More generally, take a binary tree on the parts, replacing each leaf by its marked display. The result displays the labels if all internal splits of the tree on parts are also unblocked. Inside each part this is the marking condition. Across parts each label's links, the states meeting more than one part, use disjoint sets of parts by unblockedness of the boundaries. Thus two links of that label intersecting in the joining tree would share an edge across one of the tested cuts. Conversely if a display exposes the parts simultaneously we may collapse them to terminals and impose the states of the links on those terminals. Unused terminals may be made singleton in each label.

For a single character with two blocks there is an edge separating them in any display. Pairwise compatibility implies the four-intersection rule. Two different states of one character and two of another cannot have all four intersections nonempty. More generally the bipartite graph on states of two displayed characters, with edges for nonempty intersection, is a forest. Enlarge the two sets of hulls to connected partitions of the tree. Starting at a root, visit vertices parent before child. Each change in either cell encounters a previously unseen cell on that side by connectedness. Thus each new pair of cells introduces a new endpoint, giving a forest. Restriction to the original incidences preserves the assertion.

Replacing a nonadmitting label $h$ by a proposal makes the family incompatible. Each incompatible subfamily contains this proposal and every original label whose omission admitted it, since otherwise the corresponding display would work. A merger of a gap into a block, or of two gaps together, may be undone in any display by splitting off the singleton leaves. Hence such a replacement at its own label preserves incompatibility. We write $X+p$ for $X\cup\{p\}$, and use the same shorthand for adjoining several taxa or joining sets.

### Singleton coverage, rooted conflicts and small obstructions

In a both-minimal obstruction with $a$ characters of arity at most $d$, where $a>d$, **every taxon is a gap somewhere**. This is the singleton coverage lemma of npnelson. We give a proof using the colour compression observation of mocca95, which we will use again in Chapter 15.

At a taxon $y$ form the graph $H_y$ on all the other taxa, putting a clique in the colour of each character on every state avoiding $y$. It is connected, even if $y$ is a gap in some characters. Otherwise divide the components into two nonempty collections. On each side together with $y$ take a display by taxon minimality. Glue the displays at $y$ and make its label pendant. All states avoiding $y$ stay on one side, and only the state of $y$ in each character may use the join.

**Colour compression.** Suppose instead that $y$ is a nongap in every character of any $d$-local family of arity at most $d$, for $d\ge2$. Every connected vertex set in $H_y$ can then be connected within itself using at most $d-1$ colours. Grow the set from one vertex by adding adjacent vertices. After an addition at most $d$ colours suffice, so take a display of them rooted at $y$. Some edge of the connecting graph joins different child branches at the least common ancestor of the set. In its colour the state of $y$ misses the whole set, since otherwise its hull would meet the edge's state hull at that ancestor. The other at most $d-1$ states of this colour therefore give cliques covering the set. Connect these cliques with at most $d-2$ old edges by taking a spanning tree after contraction. This restores the colour bound.

In particular $H_y$ cannot be connected if there are at least two vertices. The last addition would give a colour whose $y$-state contains no second taxon. In our obstruction every $d$ columns have a display, and at least four taxa are needed even for a nontrivial column. Connectivity thus proves singleton coverage.

In a character-minimal obstruction consisting of ordinary characters (two blocks each), a taxon $x$ that is never a gap implies at most five characters. No taxon minimality is needed for this assertion. At $x$ write $P_j$ for the block avoiding $x$ and $R_j$ for the block containing $x$. The rooted clade spanning $P_j$ must avoid $R_j$. Use the rooted criterion of ururk, [#351](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/351). A conflict is a nonempty family of the $P_j$ with connected intersection graph such that all corresponding $R_j$ meet the union. A display cannot have a conflict, since one maximal clade of a connected family contains its union. Conversely, without conflicts, in each connected component choose a block $P_j$ with $R_j$ missing the component union. Assign that union as its clade. Remove that block and recurse on the remaining components. These clades are nested or disjoint and avoid $x$, so they give a rooted tree. The whole obstruction is therefore a minimal conflict. Delete a vertex leaving the graph connected. The remainder has a block $P_h$ whose $R_h$ misses its union. Grow that connected remainder starting at $P_h$. Each new block must add a taxon, since otherwise removing that block from the full conflict preserves the union and connectivity. Indeed all its neighbours still meet the earlier connected union. Thus in a conflict of size $a$, at least $a-2$ taxa outside $P_h$ and $R_h$ are required. The three-gap limit gives $a\le5$.

The connected-growth argument works also for minimal conflicts of individual away blocks from possibly repeated labels. The presence of such a conflict always rules out a display, since the clade of each away block in a display must avoid its own root state. We only need the converse for ordinary characters. Removing a contained away block from a connected conflict with at least two members preserves its union and connectivity. Thus a minimal such conflict has no containment.

An obstruction on at most five taxa has size at most three, and one on at most six taxa has size at most five. The direct finite check in `foundation.py` uses binary trees with a distinguished last leaf and both possible child subtrees generated recursively on the other taxa. Each partition may be replaced by the quartets on two pairs in distinct states, by testing all pairs of paths for disjointness. A minimal incompatible quartet family of size at least four on five taxa would give a compatible irredundant triple of quartets, and a family of size at least six on six taxa would give a compatible irredundant five-set. For either size, taking a proper subset of a minimal incompatible family yields an irredundant compatible subset. Indeed deleting any member permits a display violating that member. The code directly tests all triples among 15 quartets on the 15 five-leaf trees and all five-sets among 45 quartets on the 105 six-leaf trees. Neither search finds a compatible irredundant set. For a character obstruction take a minimal incompatible subfamily of its implied quartets and choose one source character per quartet. These source characters already form an incompatible family, so their number is at least the size of the obstruction. Smaller taxon sets can be padded with unused leaves. On at most four taxa the bound is two, since each nontrivial four-leaf character specifies just one quartet.

There is also a Lean proof of both small bounds. The six-taxon proof considers all laminar collections of nontrivial cuts, including those that do not determine a binary tree. Its computed step and the reduction to that step are both kernel-checked. See Chapter 25.

Write $f_j$ here for a lower bound on the total observed arity of a $j$-character obstruction, all characters having at most five states. Only the bounds
$$
 f_2=4,\quad f_3=8,\quad f_4=12,\quad f_5=16,\quad f_6=24,\quad f_7=26
$$
are needed. These are lower bounds, with no claim of attainment.

For $j\ge3$, a binary character gives a bound $f_{j-1}+4$. Indeed at least one side of its split is an incompatible marked table by gluing, with all remaining characters essential because each omission still displays the split. At least two remaining characters lose arity on marking. Otherwise all but at most one are constant on the removed side. A taxon from the exceptional character's crossing state, or any removed taxon when there is no such crossing, would represent the marker simultaneously. This would give a display from the original binary deletion, impossible. If a character needs a fresh singleton marker it can always be made singleton on this restriction.

The first bound follows from essentiality, and the next two from the binary argument or three states per character. For five characters, a total below 16 in the absence of a binary character requires five ternaries. Restrict to a taxon-minimal obstruction, which still has five characters and arities at most three. Singleton coverage applies since $5>3$. Hence there are at most five taxa, contrary to the tiny bound.

The six-character bound comes from the six-character arity calculation below. The bound at seven is used only *after* proving that every seven-character obstruction has total arity 35.

### A gap cover for a reversed pivot

Here is the rooted argument used both at a private gap and near the end of the proof. It uses no enumeration. Write $r$ for the root taxon and suppress it from the notation for the rest of this section. Partition all remaining taxa into $A,B,G$, where $A$ and $B$ are nonempty and $|G|\le2$. Write $X=A\cup B$.

A request $(P_i,R_i)$ has an away set $P_i$ and a disjoint root set $R_i$ with $r$ suppressed. Assume $|P_i|\ge2$. A request is bounded if $R_i$ misses at least one of $A,B$. Call a point defined at $i$ if it belongs to $P_i\cup R_i$. We count requests individually even when two come from the same character.

**Gap-cover lemma.** Suppose the pivot $(A,B)$ together with a list $V$ of further requests forms a conflict. For each selection of at most three further requests there is no conflict among the selected requests and the pivot in either orientation $(A,B)$ or $(B,A)$. Then two bounded requests have no common defined point on $X$. In particular, if at most three points are missing at each bounded request, the total number of taxa, including the root, is at most
$$
 1+2+3+3=9.
$$

For the proof, assume instead that each two distinct bounded requests have a common defined point on $X$. We describe some local arguments that will also apply when only certain selections are tested.

Let $D$ be a tested selection with away union $U$ meeting both $A$ and $B$. If its away sets together with $Y$ have connected intersection graph, for $Y=A$ or $B$, then some $i\in D$ satisfies
$$
 R_i\cap(Y\cup U)=\varnothing.
$$
Indeed the pivot's root set meets $U$, so otherwise we have a conflict. Call $i$ silent at $Y$. It is bounded.

#### Shortest paths and their extensions

Take a shortest path from $A$ to $B$ through away sets of $V$. The original conflict supplies both connectivity to $A$ and a contact with $B$. An interior away set of the path misses $X$, so it equals $G$ since it has size at least two. Thus there are one, two or three positions on the path. Exactly one meets each side. No two distinct path positions have away sets meeting on $X$.

Both orientations connect on the path. If the path is tested, the silent positions for $A$ and $B$ must coincide. Indeed a common defined point on $A$ is in the away set of the first, so it is also in the away set of the second because the second root misses the union. Likewise for a common defined point on $B$. This contradicts the path property if they are distinct. Write $t$ for the common silent position. Its root misses both $X$ and the path union.

We record two rules for extending a tested path.

* Since the original family is a conflict, $R_t$ must meet an away set on a gap outside the path union. Call a position supplying such a point a supplier of $t$. This rules out a tested path with three positions, since the middle set already contains all gaps.
* In any tested extension containing $t$, every silent position $j\ne t$ must have $P_j\cap P_t\cap X\ne\varnothing$. Indeed $R_t$ misses $X$, and $R_j$ misses $P_t$, so a common defined point on $X$ must belong to both away sets. In particular the other original path position, if present, cannot be silent.

Adjoin a supplier $k$ of $t$. If the enlarged selection connects in at least one orientation, only $k$ can be silent. By the second rule $P_k$ then meets $P_t$ on $X$. Now both orientations connect and $k$ must be silent in both. Its root requires yet another gap outside the enlarged union. This is impossible on a two-position path. Its two away sets already meet on one gap and $k$ has used the other. In that case connection in at least one orientation was automatic, since $P_k$ meets $X$ or equals $G$.

This leaves the one-position path. When the extension just described connects, adjoin a supplier of $k$ as the third position. It connects through $X$ or the first gap. Both earlier roots now have contacts, so again the new position must meet $P_t$ on $X$ and must be silent in both orientations. No third gap is available.

Finally suppose the extension by $k$ connected in neither orientation. Then $P_k=G$. There is a position $j$ meeting both $G$ and $X$, since the full intersection graph connects $P_k$ to $A$ using away sets. The triple $t,k,j$ connects in at least one orientation. The root of $t$ is supplied and $k$ cannot be silent since $P_k$ misses $X$. Hence $j$ meets $P_t$ on $X$ and must be silent in both orientations. This too is impossible because the union contains $G$. This proves the gap-cover lemma.

#### The threshold of ten

The size bound is sharp for this rooted configuration. Take root $0$, $A=\{1,4\}$, $B=\{3,5,6,7\}$ and $G=\{2,8\}$. In the following four requests, strings denote sets of digits and the root is still suppressed.
$$
 (56,1248),\quad (12,568),\quad (357,68),\quad (237,48).
$$

The initial intersection graph is a path with away sets in order $14,12,237,357,56$. Its full union supplies every root. An interval omitting $14$ cannot contain $237$ in a conflict, since $R_{237}$ needs $4$. Without both of these sets $12$ is isolated and $56$ needs $1$, $2$ or $4$. Starting at $14$, an interval must reach $237$ to supply the pivot, then $357$ to supply $12$, then $56$ to supply $357$. Reversing the pivot removes $4$ from the union, and a conflict containing the reversed pivot would need $12$ to reach $A$ and $237$ to connect to $12$. The gap sets of the second and fourth requests are $\{3,4,7\}$ and $\{1,5,6\}$, covering $X$. This is a boundary example for the rooted lemma alone.

## 3. The supplier lemma for private gaps

**Claim.** Take a character-minimal incompatible family of at least six columns of arity at most five on at least ten taxa. Suppose $i$ is ordinary, with blocks $A,B$, and $x$ is one of its gaps and a gap nowhere else. Some multiple column $T$ has its state $T(x)$ disjoint from $A$ or from $B$.

We prove the claim using the preceding gap-cover lemma. No taxon minimality or upper bound on the number of taxa is assumed.

### Reduction to two short conflicts

Suppose, to the contrary, that every multiple column has its state of $x$ meeting both $A,B$. Assign $x$ to $B$. This keeps the family incompatible, since splitting $x$ off again is always possible. Select a minimal incompatible witness. It includes the modified $i$ and all labels whose omissions admit that assignment. The root state of a label contains $x$. Its other blocks are called away blocks. Root at $x$.

There is a conflict of away blocks in this witness. That is, their intersection graph is connected and every corresponding root state meets their union. To see this, use the graph on all taxa other than $x$ with a clique on each away block. Some connected component $U$ together with $x$ gives an incompatible restriction, by gluing the other way at $x$. All labels of the witness remain essential there. Each ordinary label must have its away block inside $U$ and its root state meeting $U$, since otherwise it has at most one block on $U+x$. In particular $A\subseteq U$. Every multiple root state meets $A$ by hypothesis. Thus all away blocks inside $U$ give a conflict. Conversely a conflict rules out a display, since the rooted clade of each away block must avoid its own root state, and in a connected family a maximal such clade contains the whole union. This argument allows several away blocks of one label.

Choose an inclusion-minimal conflict of individual blocks. It uses every witness label. Remove a nonpivot vertex without disconnecting its intersection graph, using a leaf of a spanning tree. Some root state misses the remaining union. Its label must be ordinary, since $A$ remains. Grow the connected remainder starting at the away block of this label. Every block added brings in a new taxon. A block adding nothing could be dropped from the original conflict because each neighbour would meet the earlier connected union. Each new taxon is a gap of the starting label. There are at most three such gaps, so the conflict has at most five blocks.

In particular an omission outside the witness exists. It retains the original $i$ and must place $x$ at $A$ in a display of that omission. Thus reversing the assignment displays the witness. A conflict of five blocks is impossible by the gap-cover lemma. Each selected away block gives one request, with its own label's root state. These are individual requests even if several have the same label. A request whose root misses either pivot block is ordinary by our contrary assumption, so has at most three gaps. The pivot has at most two other gaps. The original conflict is minimal on requests, and no conflict survives the reversal. The bound of nine taxa contradicts the hypothesis.

#### Arranging the two conflicts

Each assignment therefore admits at most three omissions retaining $i$. Indeed every such omitted label has to occur in the corresponding conflict. The two assignments cover all omissions retaining $i$ by using an edge between the two pivot blocks. Thus the family has six or seven labels. Interchange the sides if necessary so that three omissions admit the assignment at $B$. Write $H$ for these three omitted labels. The first conflict, with $A$ as pivot away set, must use exactly one request from each member of $H$. Denote these three requests by $V$.

The opposite conflict has pivot away set $B$ and at most three further requests $W$. Every label other than $i$ outside $H$ must occur in $W$, since its omission admits only this opposite assignment. There are at least two such labels, so at most one request in $W$ has its label in $H$.

Call a request $z$ screened if together with up to two members of $V$ and the pivot it gives no conflict in either orientation, including on any subset. Every $z$ with its label outside $H$ is screened. For the first orientation delete an unused member of $H$. For the other delete a label outside $H$ different from both $i$ and the label of $z$.

There may be one exception from a label in $H$. If this request fails the screen, we can take it to be a member of $V$ itself. To see this, the opposite orientation still passes by deleting a label outside $H$. In the first orientation a failing selection has to use all of $H$, since each of those three omissions admits this orientation. It also needs the pivot, since the original pivot omission has a display. The failing selection therefore gives a new minimal first conflict with the same three labels and the exceptional request now included. Replacing $V$ this way preserves the tests on all requests with labels outside $H$.

### An additional request stays on one side

Suppress the root $x$ again. Use $X=A\cup B$ and the set $G$ of at most two other gaps of the pivot. For a request $z$ write $P_z$ for its away set and $R_z$ for its root set after suppressing $x$. These root sets are nonempty, since $x$ is a nongap in every companion. Every two bounded requests have a common defined point on $X$, since $|X|\ge7$ and each misses at most three.

**Claim.** For every screened request $z$ in $W$, its away set is contained in $A$ or in $B$.

The tested selections now consist of up to two members of $V$, with or without $z$. The silence rules of Chapter 2 apply. First we show that $G$ has two points and both occur in the away union of $V$. Take a shortest path from $A$ to $B$ through $V$.

* A path with three positions has $G$ itself as its middle set.
* A path with two positions uses a gap at their intersection. A request $t$ silent in both orientations needs a supplier at the other gap.
* On a one-position path $t$, let $k$ be a supplier at a gap $g$. If $P_k$ misses $X$, it is $G$. Otherwise the extension by $k$ connects in at least one orientation. As in Chapter 2 it must connect in both. Now $k$ is silent in both, so its root needs another gap $h$ in the third away set.

Consequently a root set missing $X$ always has a supplier on $G$ among $V$, even when the request needing it is $z$. Any path through $z$ and at most two members of $V$ that meets $A$ at only one position and $B$ at only one position is impossible, provided it has the form used in Chapter 2. Indeed the path and every extension there still use at most three positions, including $z$, so all tests are available. If the detached case arises, the required link between $G$ and $X$ exists. Some away set in $V$ touches $G$, and the original conflict connects those sets to $A$.

In particular $P_z$ cannot meet both sides. Suppose it contains a point of $G$. We return to the three forms of the original shortest path.

**Three positions.** If $P_z=G$, replace the middle by $z$. Otherwise $P_z$ touches $X$. Replace the endpoint on the side it touches, keeping the middle set $G$. This gives an excluded path through $z$.

**Two positions.** One gap is used at the intersection and the other supplies the silent request. If $P_z$ contains the latter, adjoin $z$ itself as the supplier. It connects through $X$ or the intersection gap. Only $z$ can be silent. Thus it must meet the old silent request on $X$ and be silent in both orientations, impossible because both gaps are now used. Otherwise $P_z$ contains the intersection gap and touches $X$. Replace the endpoint on the side it touches to obtain a forbidden two-position path.

**One position.** Use $t,k,g$ as above. If $P_k=G$, take $t$, one position with away set $G$, and one meeting both $X$ and $G$. We can use $z$ in one of the last two places. When $P_z=G$ use the link to $X$ supplied by connectivity. Otherwise take $k,z$ in that order. Only the linking position can be silent, since $t$ has its contact and $G$ misses $X$. It therefore meets $P_t$ on $X$ and is silent in both orientations. Again there is no gap left.

It remains that $P_k$ touches $X$ and $R_k$ needs $h$. If $P_z$ contains $h$, adjoin $z$ to $t,k$. Otherwise it touches $X$ and contains $g$, so use $z$ in place of $k$. The new pair forces $z$ to be silent in both orientations. Its root can use only $h$. Adjoin a supplier at $h$ from $V$. In either case the last position connects through $X$ or $g$, and it alone can be silent. It meets the preceding silent position on $X$ and so must be silent in both orientations, impossible with no remaining gap.

This proves the claim.

### The opposite conflict

A path from $B$ to $A$ through the away sets of $W$ exists by the opposite conflict. All screened positions lie on a single side each. Thus an exceptional position from $V$ must itself meet both sides, since every other position lies wholly in one of two disjoint sets. The single-position test on this exceptional member of $V$ forces its root to miss $X$. Its root cannot meet its own away set or any of the screened away sets. This contradicts the opposite conflict and proves the private-gap supplier lemma.

The proof through this point uses no contact enumeration for private gaps. The earlier computational route, including tests of multiple simultaneous reversals, is retained separately as a cross-check in `structure/alternate.md`. The direct proof in Chapters 2 and 3 is formalized in `Corridor.lean` through `Opposite.lean`, with the character statement in `SingleOwner.lean`.

## 4. Exhaustion through twelve taxa

All characters have at most five states. Take a pivot of a character obstruction. Call the other labels companions. We use the display-and-cover method of [greenpendulum #1280](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1280). All searches here use separate implementations in the accompanying code.

### The small tests

For every $d=7,8,9,10,11$ the two excluded configurations are

1. A both-minimal six-character obstruction on exactly $d$ taxa with at least $12-d$ low characters.
2. A seven-character obstruction on exactly $d$ taxa with any low character, without requiring taxon minimality.

**No solution was found in either exhaustive test.** Verifying the second test at eleven also verifies it for all smaller sizes by duplicating a taxon. The first test is separate at each size since it requires taxon minimality.

| $d$ | Tree shapes | Pivot orbits | Cover searches | Six-character choices passing both union tests | Exact representative choices | Taxon-deletion tests | Seven-character preliminary choices |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 7 | 2 | 211 | 159 | 0 | 0 | 0 | 72 |
| 8 | 4 | 1,602 | 1,489 | 9 | 0 | 0 | 182 |
| 9 | 6 | 11,744 | 10,900 | 2,940 | 417 | 212 | 618 |
| 10 | 11 | 90,325 | 86,172 | 132,610 | 16,510 | 3,404 | 1,809 |
| 11 | 18 | 708,643 | 684,975 | 1,786,752 | 101,697 | 2,934 | 4,795 |

These numbers count search events without quotienting the final families by relabelling. A preliminary seven-character choice is the pivot and six selected incidence classes passing the ordinary and interchange tests prior to testing the arities. In the six-character columns of the table one pivot and **five** companion classes are used. A taxon-deletion test checks the family on its taxon deletions, stopping as soon as one is incompatible.

#### The twelve-taxon exclusions

At twelve taxa we ran the same tests. In the six-character question the low-count threshold is now zero. Add a third test for **any** obstruction with at least eight characters on twelve taxa. There is no gap or arity condition beyond the five-state setting in this last test. In particular, one can pad a smaller taxon set to twelve by duplicating any one taxon. The copies may be attached beside the old leaf in each label deletion, and pruning recovers incompatibility. Each observed arity is unchanged by this operation, though the number of nonsingleton states can increase. Thus the twelve-taxon seven-low and eight-plus exclusions suffice also on all smaller taxon sets. Padding is not used for the both-minimal six-character statement.

**All three searches gave zero hits.** The 37 shapes give 5,738,838 pivot orbits. Of these, 5,624,907 required a cover search. At six characters there were 6,541,152 preliminary choices and 193,657 exact representative choices after the gap test. In every one of the latter choices a taxon could be restored beside another leaf, as explained below. The main run thus made zero calls to its final deletion test. There were 12,181 preliminary seven-character choices. None had the required low label.

### Why the search is complete

Displays can be taken binary by refining vertices, since this preserves disjoint state hulls. A binary tree displays a character exactly when each edge split is crossed by at most one of its states. Two different nonsingleton state hulls meeting at an internal vertex would share at least one incident edge by trivalence. Characters with fewer than two blocks cannot be essential.

#### Pivot and frontier

Choose a pivot $p$ of minimum number of displaying binary trees. A display $T$ of all other characters must fail $p$. Among these displays choose one with the fewest internal splits failing $p$. The code generates every unlabelled binary tree shape using its leaf centroid. A bisecting edge gives two equal-size branches. Otherwise orient every edge toward the larger leaf side. The unique sink has three smaller branches. Each branch is an unordered full binary tree generated by distributing the leaves across the two children. Sorting the branch strings removes repetition. All permutations of equal subbranches give automorphisms. Taking just the least image of the pivot under the generated leaf permutations retains at least one representative.

The code generates each partition by first appearance of the next unused state. The display count depends only on sorted state sizes. For a representative of each size profile, anchor one leaf and recursively bipartition the remaining leaves. An allowed cluster must satisfy the split condition for the representative. Its number of rooted trees is one for a singleton, otherwise the sum over its unordered bipartitions of the products of the two child counts. The larger numerical submask of the two children is used once. Counts fit signed 64-bit integers, since there are $19!!=654{,}729{,}075$ binary trees on twelve leaves. Retain the child choices to replay this recursion on any relabelling of the representative.

The candidate companions are all characters displayed by $T$ with display count at least that of $p$. For each tree displaying $p$, consider the set of candidates it displays. Compute the inclusion-maximal such sets by the same cluster recursion. At each cluster combine two child masks by intersection with each other and the mask of candidates passing the cluster's split. It suffices to keep inclusion maxima at the children since all operations preserve inclusion. The complements of the final maximal sets are the ordinary cover rows.

The desired companions must hit each ordinary row. Moreover each companion needs a private row that no other selected companion hits. Indeed after deleting that one companion the remaining characters admit a display with $p$. Enlarging its candidate set to an inclusion maximum cannot restore that companion. Conversely every such irredundant cover, together with $p$, is an obstruction, using $T$ for the deletion of $p$.

For speed the default run also uses necessary conditions from a single nearest-neighbor interchange. At an internal edge, changing the pairing of its four branches replaces only its split. Any alternative split is incompatible with exactly that current split, and conversely any split incompatible with just that one divides none of its four incident branches. If a branch were divided, incompatibility with the central split would force incompatibility with the branch split as well. Thus the code can find both alternatives by scanning all splits. Whenever the current split fails $p$ and the alternative passes it, some selected candidate must fail the alternative. Otherwise the interchange improves the chosen $T$. These additional requirements may not serve as private rows. The optional flag `--plain` disables them.

In fact, when only one old split fails the pivot, all these extra requirements follow from the ordinary cover. The exchanged tree then displays the pivot and every companion candidate passing the proposed split. An inclusion-maximal set of displayed candidates contains all those candidates. Its complement is an ordinary row. Every representative of a class hitting that row therefore fails the proposed split. This observation requires no substitution of representatives, so extra tests at the end of the search are harmless here.

#### Cover recursion and representatives

In all tests we need at least five companions. Each must pass at least four ordinary rows and fail one. Candidates agreeing on every ordinary row cannot both be chosen, so place them in a common incidence class. The code compares the entire vector on hash ties. For an interchange requirement a class is credited if any representative can satisfy it. This is a relaxation and cannot lose a true cover.

Branch on an unmet ordinary row or interchange requirement using its remaining classes. Exclude previously tried alternatives from later siblings so every completion is covered by its first class meeting the requirement. Prune any class that would remove all remaining private rows of an earlier choice. A new choice must hit a previously unhit ordinary row and the number of unhit ordinary rows must accommodate the remaining choices. For the small runs stop at five or six companions when all rows and necessary interchange requirements are met. On twelve leaves continue whenever a common row remains after six selections. Beyond six companions require only irredundancy and hitting all rows and necessary interchange requirements. There is no fixed upper cutoff on the number of companions. An irredundant cover cannot be extended further after every ordinary row is hit.

With six companions the arity test asks whether the pivot is low or any class has a low representative. The ordinary incidences are unchanged by choosing that representative. With five companions first require a sufficient number of classes with a low representative and that the union of all possible gap locations covers the taxon set. The latter is the singleton coverage lemma for both-minimal obstructions with at least six characters.

After the union tests, expand every five-class choice into actual representatives and test the two requirements jointly. The gap and arity possibilities in the unused classes give upper bounds for early pruning. Exclude a taxon $x$ that agrees with another taxon in all columns where $x$ is a nongap. Such an $x$ can be restored next to that other taxon after deletion. Finally test each single-taxon deletion by an independent Boolean cluster recursion on the retained leaves. It accepts a singleton and accepts a larger cluster if its cut is legal for every character and at least one decomposition into two acceptable child clusters exists. Thus this last test cannot eliminate a both-minimal family.

### Independent checks

In the smaller cases use `low/low.cpp`. For the controls the six-character threshold is reduced by one and the seven-character arity restriction is removed. The numbers of pivot cases returning a six-character hit at sizes 7, 8, 9 are respectively 2, 34, 14, and the corresponding seven-character numbers are 9, 22, 109. Searching a pivot stops at the first hit of either kind, so the two success counts are disjoint. The controls exercise both searches. Adding `--plain` changes the search counts and leaves out the interchange constraints.

The script `low/audit.py` additionally checks the tree and partition census by an independent count. It generates the trees by leaf insertion and finds automorphisms by leaf distance preservation. This recovers the tree group since cherries can be identified by distance two and collapsed successively. For each leaf permutation and number of states, count invariant partitions by summing compatible surjective colourings over permutations of the colours and dividing by the number of colour labellings. On each cycle of leaves one starting colour determines the rest, and its orbit under the colour permutation must close at the end of that cycle. Averaging these partition counts over the tree group gives all partition orbits. Subtract the displayed orbits, found by deleting at most four edges of the tree. This last count includes every trivial partition. The resulting counts verify the complete multiset of pivot orbit counts in the logs, including tree automorphism counts. The audit is a census and a direct small-size test. It does not replace the full cover run.

For twelve taxa use `twelve/search.cpp`, with the same inclusion and pruning tests. Its 37 shapes have 5,738,838 pivot orbits in total. `twelve/orbit_check.py` checks the multiset of these counts independently. Leaf insertion and direct enumeration of all 945 labelled binary trees on seven leaves give a positive control in `twelve/audit12.py`. On that control the production and independent implementations both find 85 pivot hits. Only completed shape files are counted. The aggregate audit is a consistency check on the search records and is separate from recomputing all the searches.

### The six-character total

If a six-character obstruction has total arity at most 23, take a taxon-minimal incompatible restriction. Each taxon has a gap somewhere. At least twelve states are blocks, so there are at most eleven taxa. There are at least three low labels since the arity deficit from 30 is at least seven and no label can contribute more than three. The smaller calculation through eleven already excludes nine, ten and eleven taxa. At most six taxa are impossible by the preliminary quartet test.

For seven, eight and nine taxa, run `arity-six/arity.cpp`. Use exactly the five-companion recursion, keeping all possible representative choices consistent with coverage, requiring the actual arity sum at most 23 and testing each taxon deletion. All three searches give zero hits, so the third agrees with the preceding exclusion at nine. Raising the cap to 24 at eight taxa gives four pivot hits as a positive control. Consequently the lower bound on total arity at six is 24.

There is a shorter independent test in `total-six/total.py`. At seven taxa a minimum-arity pivot must have at most three states. At eight it must have two, since if every arity were at least three, a deficit of seven would require at least four low labels. That would contradict $d+q\le11$, where $q$ counts low labels. The program tries all allowed companion partitions and searches directly on the 945 and 10,395 labelled trees. It finds no obstruction within the arity budget on either size. An explicit six-label example on eight taxa in `total-six/clean.log` has arity sum 24. The program checks incompatibility and all six deletions on those trees.

The Lean theorem `Five.Weight.six_iff` in Chapter 25 also avoids the eleven-taxon case. If the taxon-minimal restriction had at least ten taxa and only ordinary labels, each taxon would be a gap at least twice by the supplier lemma. This is impossible at total arity 23. Thus there must be an extra block, leaving at most ten taxa. Equality at ten requires exactly thirteen blocks and ten private gaps.

### All cases of equality at 24

The following sharper result is separate from the lower bound needed later. A six-character obstruction of total arity 24 is obtained by taking one of the four tables below and copying each of its eight taxon rows any positive number of times. **Each string denotes a column.** The characters and taxa may be permuted and the states may be renamed independently within each character.

| Type | 1 | 2 | 3 | 4 | 5 | 6 |
|:--|:--|:--|:--|:--|:--|:--|
| A | `00012234` | `00110000` | `00111111` | `01112344` | `01223432` | `01234033` |
| B | `00012324` | `00110000` | `00111111` | `01112344` | `01223042` | `01234433` |
| C | `00012324` | `00110000` | `00111111` | `01112344` | `01223342` | `01234033` |
| D | `00012334` | `00111111` | `00122000` | `01111233` | `01223433` | `01233043` |

Minimize under deleting taxa. The total cannot fall by the preceding bound, so every original state is present in this restriction. Let $q$ count the low characters. Every taxon is a gap somewhere. Thus $n\le24-12=12$ for the restricted size. We have $q\ge2$, since six units of deficit below 30 are required. The earlier exclusions in this chapter give $n+q\le11$, and the quartet test gives $n\ge7$. This leaves seven to nine taxa.

The calculation in `arity-boundary/` refines the small-size work of [greenpendulum #1284](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1284). Use the total-arity search with cap 24, without the interchange restrictions, and record every actual solution instead of stopping at the first per pivot. This gives 0, 44 and 0 hits on seven, eight and nine taxa. Canonicalize a solution by sorting the taxa according to the multiset of pairs consisting of a character's arity and the size of the state containing the taxon. Try every ordering within tied groups. Renumber letters by first occurrence, sort the columns and take the least result. The 44 hits give exactly the four tables.

The alternative `direct24.py` chooses a pivot of least arity and builds its failure rows directly on all labelled trees displaying it. Allow every nondecreasing arity vector with entries 2 to 5, sum 24 and at least $n-5$ occurrences of 5. For each reference omission shape, take every pivot of this minimum arity failing on the shape. Try irredundant five-companion covers from its displayed partitions, using the other five prescribed arities. Only require distinct taxon rows, a necessary condition for taxon minimality. On eight taxa the resulting 72 choices reduce to the same four types. There are no such choices on seven or nine taxa.

Finally try every ninth taxon using just the old letters. There are 2,500 choices for each of A, B, C and 3,000 for D. Keep an assignment if every character deletion has a display among the 135,135 binary trees. For each type only the eight existing rows pass. Restricting any expansion to the core and one additional taxon therefore forces every new row to be a copy. Conversely one can attach copies beside the originals in all deletion trees and recover incompatibility by restriction.

For taxon $x$ let $b_i(x)$ be the size of its state in character $i$ and let $a(x,y)$ count the characters on which $x,y$ agree. The invariant $\sum_i b_i(x)^2+\sum_y a(x,y)^2$ takes the values $108,114,132,136,144,142,162,170$ in order for A, B and C, and $96,110,124,138,146,128,148,156$ for D. Thus an isomorphism between the cores has to fix the positions. Direct comparison of the column lists distinguishes all four, with no repeated columns. The first three even have the same multiset of states if the grouping into characters is forgotten.

Equal rows in an expansion identify its original taxa intrinsically. Thus on $n\ge8$ taxa there are exactly $4\binom{n-1}{7}$ types up to isomorphism, by the positive multiplicities at eight distinguished positions. On a labelled set there are $4\cdot8!\,S(n,8)$ unordered families, where $S$ denotes a Stirling number of the second kind.

The Lean result `Five.Rigidity.equality` checks the four actual obstructions and the extension argument, using failed compatible-cut searches on partial assignments of the ninth row. `Five.Rigidity.unique` proves inequivalence and triviality of the automorphism groups. The initial lower bound, exhaustion to find the four types and counting corollaries are outside the formalization.

## 5. The binary case at seven characters

### Reduction

Suppose a character-minimal incompatible family of seven partitions into at most five states contains a binary split H. All the other six labels have at most one state crossing the split by pairwise compatibility. At least one marked side is incompatible, or the two marked displays could be joined. Every other label is essential on that side, since a display after its deletion still contains H. Restrict to a minimum set of taxa on which the marked table remains incompatible. It includes the marker m, since the six labels before marking have a common display by omission of H. The resulting table W has six labels and is minimal under deletion of either a label or a taxon. Let d be its number of taxa.

A label is low when it has at most four observed states on W. Whenever the marker is in a block, that block came from the crossing state. If such a label is not low, the crossing state must contain the entire exterior. Indeed all five distinct states remain present on the retained real taxa, so no state can lie entirely on the exterior. Here the marker was placed in an existing crossing block.

Consider the common display with H omitted. Keep the hull of each block of W on the retained real taxa. A block containing m also uses the original members of its crossing state on the exterior. These are disjoint subtrees within each character. Each character's block subtrees can be enlarged to a connected vertex partition of the display by assigning uncovered adjacent vertices successively. Thus each nongap row of entries on the real taxa is represented at a vertex, with gap positions arbitrary. For m we keep the list of its block entries. If two such entries do not occur together at a vertex, both corresponding labels must be low. This follows by using an exterior taxon of the other crossing state if one is not low.

There must be at least one missing pair for m. Otherwise the subtrees for its prescribed block entries have a common vertex by the subtree Helly property. Adding a leaf for m there and keeping the retained real taxa gives a display, a contradiction. Thus W has at least two low columns. The statement also follows if required leaves coincide at a vertex, since separate pendant leaves can be attached there and all singleton states left as singletons.

#### The finite ranges

For d at most eleven use the small-arity supplement. At most six taxa cannot support the obstruction. For seven to eleven taxa, writing q for the number of low columns, it gives d+q ≤ 11. Choose an exterior taxon in each low crossing block that still contains m. The other prescribed columns contain the entire exterior in that state. One representative would give a display of W by deleting H and using that taxon in place of m, splitting singleton entries off as needed. Otherwise keeping those representatives and the retained d−1 real taxa gives a seven-character obstruction with a binary label on at most d−1+q ≤ 10 taxa. The small-arity check excludes it. The twelve-taxon calculation of Chapter 4 excludes d=12 directly.

Now assume d at least thirteen. Write b_i for the block counts, g_i for the gap counts, and s for the sum of b_i−2. Every taxon is a gap somewhere by singleton coverage, since W is minimal in both senses. The two low labels give

    d ≤ sum g_i ≤ 18−s−2.

If s=0, some taxon has a single owner, since twice d exceeds the gap budget. The private-gap supplier lemma for ordinary characters on 11–16 taxa rules this out. Here d is at most sixteen by the gap bound.

Consequently 1 ≤ s ≤ 3. The possible lists of block counts greater than two are (3), (4), (3,3), (5), (3,4) and (3,3,3). There are at most 3−s extra gap occurrences after covering all rows once. The following is the exhaustive test for these lists.

### A finite representation

If several partitions change across one tree edge, subdivide it into one change per edge in any order. Contract edges with no change. This gives a tree on 7+s vertices with the edges of each colour i numbering b_i−1, since the connected parts of the ith partition cut the tree at exactly that many edges. Its components after removing those edges are the b_i block names. They need not all be occupied at real taxa simultaneously in a row. Enumerate the unlabelled trees by adding a leaf in all positions, using the lexicographically least parenthesisation over all roots and sorting branches. Choose the edge sets for the multiple columns, identifying permutations of equal sizes, and give each remaining edge its own ordinary label. The edge-coloured tree has the same canonical test, with edge colours included. This loses no table up to renaming states and columns.

Usually make m the exceptional row x. Choose its gaps and its block names elsewhere. Skip a choice if every pair is represented together in the tree, and require the labels of each missing pair to be low. Limit the gap count of label i to 5−b_i, decreased by one for each label required to be low, counting each label at most once. For each other row choose a nonempty gap set and a vertex, keeping only the block names outside the gap set. All choices for one gap set yielding the same block names are identical.

For s=1 we can also use the following variant for speed. When all rows have exactly one gap use x=m as above and allow only single gaps on the other rows. Otherwise choose as x a row with at least two gaps. The display of W with x deleted supplies the edge-coloured tree. The assignment at x again has at least one missing pair, although there is no longer an arity restriction on the endpoints of that pair. Require only that two labels anywhere are low. There is at most one further extra gap on the remaining rows when x has two gaps and none when x has three. This choice includes all possibilities for W.

### Testing compatibility by contacts

Make a vertex for each block, with its label as colour. Each row makes a clique on its nongap entries. The union of these edges is exactly the information needed. A display gives connected subtrees with the prescribed intersections and with subtrees of one colour disjoint. Conversely if those subtrees exist, choose for each row a point in the intersection of its prescribed subtrees by Helly and attach a separate pendant taxon. No constraint is imposed by a gap.

Here is a direct test for this subtree representation on a graph G of required contacts. Try any vertex whose neighbourhood contains at most one vertex per colour, make its neighbours a clique, delete it, and recurse, trying all eligible choices until one succeeds. The empty graph succeeds. To see completeness, in a subtree representation root the tree and choose a subtree with deepest top vertex. All its neighbours contain that top vertex and so have distinct colours. To see sufficiency, the filled neighbours have a common point in the smaller representation. Attach a new leaf there, extend only the neighbours to that leaf, and use the leaf for the omitted vertex. The case of an empty neighbourhood is immediate. One can take an eligible vertex whose neighbours already form a clique without branching, since its deletion loses no requirement between remaining vertices. Unused block names pose no problem.

#### A faster rooted test

For the large run use a second exact test. Fix a root at a point representing the exceptional row. A representation may be assumed to partition the whole tree into connected parts for each colour. At every gap of this row try each choice of a root block of that colour. In this way a root tuple R, one block per colour, is prescribed. The exceptional row itself is a clique of this graph throughout, so such a root exists in any successful representation.

Given R and the remaining blocks, separate the connected components C of the contact graph after deleting R. Each can be tested on its own with R. Restriction follows by omitting other subtrees and growing the retained parts. For the converse, join the representations by identifying all their roots. This preserves connectivity of every root state, and a nonroot state belongs to just one component. Contacts across different components were never required. A one-vertex component always works by a single change from the root.

For a component C choose a colour i that occurs in C and whose root block r has no required contact with any member of C. If none exists, reject. Otherwise try in turn each block v in C of colour i, replacing r by v in R and recursing with C minus v.

To prove the test, consider a representation restricted to R and C. The union of the subtrees for C is connected since its contact graph is connected. This union misses the root. Subdivide edges with simultaneous changes and contract edges with no change. All prescribed contacts and disjointness conditions persist. On the path from the root into this union the first change leads to a nonroot block, hence a block of C. On that edge one colour changes away from its root block. This block cannot return across the edge by connectivity. The whole union for C is beyond the edge, proving the existence of an eligible colour.

For **any** eligible colour, amalgamate the part of r with an adjacent part of that colour, labelled v. At least one such part exists because C contains this colour. No prescribed contact with C is lost since r has none. The new root tuple and the smaller instance are therefore feasible for at least one of the choices tried. Conversely a solution for such a choice extends by attaching an old root adjacent to the new one, changing only that colour. This restores all required contacts of r because they are with other root blocks only. These arguments establish the recursion in both directions.

### Testing choices of rows

The core test starts with the exceptional row at x. Its contacts are required regardless of all later choices. Each other potential row supplies the pair contacts at a tree vertex after ignoring the gap entries. Ignore edges already supplied by x. For each pair of colours, the contacts of the template form a tree on the two groups of blocks. Indeed keep only the two colours of edges and contract everything else. Each traversed edge changes one name to a new name and adds a contact having a new endpoint, starting with one contact. Across all pairs this gives 5 times the sum of block counts less 15 edges, at most 60.

Maintain allowed and required sets of these optional contacts. Use all rows that add only allowed contacts. If their union misses a required contact, if some block cannot occur twice even allowing all these rows, or if the gap budget cannot reach d at least thirteen, discard the branch. Each extra gap above one per taxon permits at most one additional row with two or more gaps. Thus the sum over labels of the available numbers of single-gap rows capped by their remaining budgets, plus the excess budget, must be at least twelve.

If the resulting graph together with x is compatible, all choices are compatible. Otherwise find an incompatible set of optional contacts C. A path in a two-colour tree closed to a cycle by a missing contact supplied at x suffices, by the pair forest rule. Otherwise start with all available contacts and try to drop each in turn as long as incompatibility remains. Minimality of C is unnecessary.

An example either contains every contact of C or omits some first one, so for each possible first omission forbid that contact and require all its predecessors, then recurse. For the first alternative, every other row must have a private contact of C since otherwise its deletion preserves incompatibility. Thus at least twelve rows must form an irredundant cover of C. The search picks an uncovered edge with few choices and tries each first row supplying that edge. A later branch excludes earlier choices at the same node. No row can remove the last private edge from an already chosen row. Enforce gap budgets and the remaining possible cover size. In a completed cover require all specified contacts, at least two occurrences of every block and compatibility on deletion of each selected row. At least one assigned row is necessary for each of the remaining slots, and each of those rows needs one currently uncovered contact. The search does not classify any positive cases as obstructions.

### Completed search

The six profiles have the following counts. The shape and template counts were checked independently by centroid enumeration. A tuple specifies the exceptional row on a template, after the early tests. The next column counts completed covers passing the budget tests. The last two columns count covers passing the block multiplicity test and those also passing all selected-row deletions.

| Multiple block counts | Trees | Templates | Tuples | Covers | Multiplicity | Survivors |
|---|---:|---:|---:|---:|---:|---:|
| 3 | 23 | 233 | 124,788 | 42 | 42 | 0 |
| 4 | 47 | 1,187 | 283,320 | 28 | 28 | 0 |
| 3,3 | 47 | 3,710 | 883,553 | 24 | 22 | 0 |
| 5 | 106 | 5,639 | 63,333 | 3 | 0 | 0 |
| 3,4 | 106 | 46,147 | 2,785,582 | 469 | 419 | 0 |
| 3,3,3 | 106 | 41,517 | 2,443,830 | 1,772 | 1,752 | 0 |
| Total | 435 | 98,433 | 6,584,406 | 2,338 | 2,263 | 0 |

The tree total counts each shape once for each applicable profile. The cover counts are search events and can include isomorphic tables. The 2,263 remaining covers all fail a necessary deletion test. Together with the through-twelve calculation this excludes any seven-character obstruction with a binary label.

## 6. A binary split at six characters

All characters have arity at most five. A character obstruction is an incompatible family minimal under character deletion. It is both-minimal if each taxon deletion is also compatible. The arities on a side are counted over the five other labels, excluding the binary character itself.

**Theorem.** Every both-minimal six-character obstruction with a binary split has seven to nine taxa and the split separates two taxa from the rest. More generally if $R\mid S$ is a binary character of a six-character obstruction, some taxon restriction retaining two points of $S$ and five to seven points of $R$ is such a both-minimal obstruction, after interchanging the names of the sides if needed. The side on which the marked table is incompatible is unique. On this side the five other labels use at least eighteen states in total before marking and at least nineteen after marking.

In addition, if the two-point side consists of $a,b$, some label of arity at least four has $a$ singleton and $b$ nonsingleton, and conversely. In a both-minimal example write $d$ for the number of taxa and $q$ for the number of labels with at most four states, including the binary. Then $d+q\le11$.

#### The large case

First suppose the obstruction is both-minimal on $d\ge12$ taxa. The binary character has two nonsingleton states by essentiality. No label blocks its split by pairwise compatibility. At least one marked side, say $R$ with marker $m$ for $S$, is incompatible. Every character deletion of the resulting five-label table $W$ is compatible by retaining the split in the original. Deleting a taxon of $R$ is also allowed by applying the same marking to the taxon-deleted family. Deleting $m$ uses the omission of the binary label. Every point of $R$ is singleton in some original label other than the binary pivot by coverage for the six original labels, hence also in $W$. The marker itself need not be singleton anywhere.

Each point $y$ of $S$ is the only member of $S$ in a crossing state of some label. Otherwise deleting it preserves the same bad marking on $R$. If the remaining side has one point, retain that point in place of $m$ and make it singleton wherever necessary. Thus these witnesses are distinct and $2\le |S|\le5$.

Let $t$ be the sum of the numbers of states meeting $R$ in the five labels. The number of real taxa satisfies
$$
 |R|+\sum_i b_i\le t,\qquad b_i=\text{number of blocks of }W\text{ in label }i.
$$
Indeed every block meets $R$, and all remaining real entries are singleton states in their labels. Each $b_i\ge2$. Each of the $|S|$ witnesses loses from its real-side count all states covering $S-\{y\}$, since only one state crosses. When $|S|\ge3$ at most one witness can lose just one state. Otherwise marking the two witnesses on $S$ gives the two incompatible splits pairing the marker respectively with their own terminal. These two labels with the binary have a display. Thus if $|S|=5$ at least nine states are lost, giving $d\le5+25-9-10=11$.

For $|S|=4$, all four witnesses with the binary display together. On marked $S$ root this binary display at the neighbour of its marker, with that marker removed. In the witness for $y$ every other state on $S$ avoids the path from the root to $y$, so each sibling branch on this path costs one lost state. The depths of the four leaves sum to at least eight, from the balanced or unbalanced rooted shape. Thus $d\le4+25-8-10=11$.

When $|S|=3$, the loss is at least five. Hence $t\le20$, $|R|\ge9$ and $e=\sum_i(b_i-2)$ satisfies $e\le1$. After supplying a gap at every real taxon there are at most $1-e$ further gap occurrences on real taxa. The marker is a block entry in the three witness labels, so has at most two gaps.

When $|S|=2$, we have $|R|\ge10$. In the display of the five characters without the binary, use the construction of the marked graph lemma, retaining the exterior portions of the crossing blocks. At least one prescribed marker pair is missing in the template, and both incident labels lose at least one state on marking. Thus the sum of marked arities is at most 23. It follows that $e\le3$, and real gap occurrences beyond ten together with gap occurrences at the marker number at most $3-e$. The same missing-pair restriction applies when $|S|=3$.

#### Replaying the large check

Use the marked graph proof with five labels, taking the marker as the exceptional row throughout. A display with the binary omitted supplies the coloured tree. The edge counts are $b_i-1$, with $6+e$ vertices. Missing marker pairs force both endpoints to have marked arity at most four. The gap count limit on a label of block count $b_i$ is $5-b_i$, reduced by one on each label in any missing pair, and debited once for a gap at the marker. In particular labels incident with several missing pairs are charged just once.

For $|S|=3$ retain block profiles with $e\le1$, require nine real rows, and cap the total number of real gaps at $10-e$. In the program this is the lower size parameter 10 including the marker. It allows up to $3-e$ marker gaps, which includes every actual case. For $|S|=2$ require ten real rows, allow up to $3-e$ marker gaps and use the individual gap bounds above. The lower size parameter is 11. For row generation we may in either case allow up to $4-e$ gaps on an individual real row. No condition on the choice of terminal for prescribed contacts is needed beyond the missing-pair observation. Any positive is only a candidate. There are none.

| Lower size | Block counts above two | Templates | Exceptional assignments | Full covers after block-size test | Survivors |
|---:|:---|---:|---:|---:|---:|
| 10 | none | 6 | 786 | 0 | 0 |
| 10 | 3 | 79 | 14,378 | 2,624 | 0 |
| 11 | none | 6 | 786 | 0 | 0 |
| 11 | 3 | 79 | 10,073 | 16 | 0 |
| 11 | 4 | 349 | 20,623 | 5 | 0 |
| 11 | 3,3 | 874 | 51,470 | 222 | 0 |
| 11 | 5 | 1,439 | 3,247 | 0 | 0 |
| 11 | 3,4 | 9,370 | 100,939 | 28 | 0 |
| 11 | 3,3,3 | 6,485 | 67,913 | 23 | 0 |

Run `binary-six/five-root.cpp` with the profile as digits (0 for none) and the lower size parameter. All possible real row deletions must be compatible. The value in the last column is the cumulative survivor count at the end of each separate run.

#### A bound at a common nongap

Here is a shorter alternative to the large check. It relies on the twelve-taxon computation of Chapter 4 and uses a lemma that does not require character minimality.

**Lemma.** Let an incompatible table on $w$ taxa become compatible after deleting any one taxon. Suppose that some taxon $m$ belongs to a block in all $k$ characters. Then
$$
 w\le\sum_{i=1}^k b_i,
$$
where $b_i$ counts the blocks of character $i$. In case of equality the states of $m$ are pairs with distinct partners. Moreover any two different occurrences of blocks avoiding $m$ intersect in at most one taxon.

**Proof.** The graph of Chapter 2 off $m$ is connected by taxon minimality. It is the union of $a=\sum_i(b_i-1)$ cliques, one per block avoiding $m$. We have $w\ge4$ and $a>0$. Starting from one clique, add cliques meeting the covered set until all vertices are covered. Record one vertex of intersection at each step. Deleting a vertex outside this list leaves the graph connected. Every clique is still nonempty and every recorded intersection survives. There are at most $a-1$ recorded vertices. If two cliques meet at least twice, start from both together. Their union stays connected under a single deletion without recording a vertex, so this saves one more.

If a taxon $z\ne m$ is unrecorded, the compatible deletion of $z$ must leave $m$ singleton somewhere. Otherwise root its display at $m$. In the two branches beyond the neighbour of $m$, no edge of the graph can run from one branch to the other. Its state would meet the same colour's state containing $m$ at that neighbour. Thus $z$ must be the sole partner of $m$ in one colour. Counting $m$, the recorded vertices and the possible partners gives $w\le1+(a-1)+k$. Equality requires distinct partners from every colour and disallows the saving above. This proves the lemma.

In the large case take $d\ge13$ since Chapter 4 excludes $d=12$. For $|S|\ge3$ the witness losses give $d\le16-|S|$. This forces $|S|=3$, $|R|=10$, $t=20$ and $\sum b_i=10$. The witnesses account for all losses, so every other character uses every state on $R$ and hence has a crossing. The marker is a nongap throughout $W$, contradicting $11>10$ in the lemma.

For $|S|=2$, we have $|R|\ge11$. If the marker is always a nongap, then
$$
12\le |R|+1\le \sum b_i\le23-|R|\le12.
$$
Equality leaves at least three characters with two blocks. In each of them the block avoiding $m$ covers at least $11-1-3=7$ real taxa. Two such blocks meet in at least three places, impossible by the equality condition.

There is therefore a marker gap. The marked arities sum to at most 23 and the gaps cover at least twelve taxa, leaving only block counts $22222$ or $22223$. The alternative test in `small-six/small.py` uses 85 templates and 2,504 marker assignments. In a completed incompatible contact set, take any incompatible subset together with the marker contacts. Each real taxon must be the sole supplier of at least one contact in that subset. Otherwise deleting it would leave the same conflict. Requiring just eleven such rows with affordable gaps eliminates every case. The supplement gives the exact branching rule and a positive control.

#### Small obstructions and arbitrary enlargements

For $d\le6$ use the preliminary quartet test. At $d=11$ the low-arity check excludes any both-minimal six-character obstruction with a low label. For $d=7,8,9,10$ the companion `binary-six/extend.cpp` performs the five-class search and taxon-deletion tests of the low-arity supplement with a threshold of one low label. It flags every binary side at ten taxa, any binary split with both sides larger than two, and any two-point side for which the arity sums or the two directional conditions fail. No flagged example is both-minimal. The bound $d+q\le11$ is the low-arity supplement. The directional conditions persist for an unreduced obstruction with a binary pair, since both terminals must survive. In any column having a crossing state at just one of them, the other must be singleton or the binary split is blocked.

For an arbitrary obstruction select a minimum incompatible taxon set. All six labels are still essential. In the restriction one side $S'$ has size two, and the marking on the other side $R'$ must be bad, since a marking on $S'$ has only three taxa. Use $R,S$ for the corresponding original sides. In the original, at least eighteen states meet $R$ since they already meet $R'$. The marked arity on $S$ in each label equals $a_i+1-t_i$, where $a_i$ is its original arity and $t_i$ counts its states meeting $R$. Indeed a crossing counts on both sides, and when there is no crossing a marker is added. Hence the total on marked $S$ is at most $30-18=12$. Incompatibility there would require all five labels since every other deletion displays the split. This contradicts the five-label lower bound of sixteen in the preliminaries. Thus $R$ is the unique bad side, and $R',S'$ give the asserted restriction, even if the full family is not taxon-minimal.

It remains to check that the marked total on $R$ is at least nineteen. If not, exactly eighteen states meet $R$, so all five labels have crossings and each state meeting $R$ persists on $R'$. In the restricted marking on $R'+m$, keep every marker already linked to a real state. These connections are unchanged. For a fresh marker try every real state of its label for the attachment. At least one assignment would have all five label deletions compatible, by restricting the original marked displays to $R'+m$. This last test is necessary because dropping exterior points can remove a link and thereby increase the marked arity.

The extension search tests every both-minimal binary base with eighteen real states. It cycles through all the specified assignments, applying the ordinary Boolean cluster display test to each single-label deletion. In each case one terminal is removed and the other is used for the marker. The binary column is discarded. At seven taxa there are 48 base occurrences and 432 assignments, and at eight there are 118 and 530. There are none at nine or ten. These figures are search counts, allowing repetitions. No assignment passes, proving the result.

## 7. An ordinary ternary at seven

In this note an obstruction is a family of partitions into at most five states that is incompatible but becomes compatible on deletion of any character. A display is a tree on the taxa as leaves in which distinct state hulls of each character are vertex-disjoint. We work with binary trees. A block means a nonsingleton state, a gap means a singleton state, and a low character has at most four states. Both-minimal means minimal also under taxon deletion.

**Result.** If there is a seven-character obstruction with an ordinary ternary character, there is a seven-character obstruction with a binary character. In particular the ordinary ternary gives no further case once the binary case has been excluded.

We use the preceding small exclusions and binary six-character theorem. The supplementary result needed here is as follows.

* In any six-character obstruction with a binary split separating the pair $a,y$ from the rest, some character of arity at least four has $a$ a singleton and $y$ in a block. The same holds exchanging $a,y$.
* In a both-minimal such obstruction with a second low character, writing $d$ for its size in taxa and $q$ for its number of low characters including the binary, we have $d+q\le11$.

### Preparations

Suppose a seven-character obstruction with ordinary ternary $H=(A,B,\{y\})$ exists and there is no obstruction of size seven containing a binary character. By the small exclusions the number of taxa $n$ is at least thirteen. Choose a seven-character obstruction with this ternary property with fewest taxa. It is taxon-minimal too. Indeed, restricting to a smaller incompatible table retains all seven characters by character minimality. A character with fewer than two blocks is then impossible. The restriction of $H$ must still have two blocks, and cannot be binary.

A state crossing a cut meets both sides. A label blocks the cut if it has two crossing states. A displayed edge cannot have any blocker. On a side of an unblocked cut, mark with a leaf representing the exterior. In each character give this leaf the crossing state, or its own singleton if none. Cutting a display at the edge gives two marked displays. Conversely two marked displays join at the cut. For three parts with unblocked boundaries and marked displays on each, join at a common centre. Only one state of any given label can span parts. Further marking a smaller part of a marked side gives the direct marking, since the first marker records exactly the states reaching the exterior.

We call the omission of a label other than $H$ a row. Write $E_A,E_B$ for row labels where an edge isolating $A,B$ respectively is possible. These sets cover the six rows by an edge between the two hulls. Each set has at most five labels. Indeed, replacing $H$ by the split isolating $A$ preserves incompatibility, as this split implies $H$. A minimal witness contains this split and every member of $E_A$. By the hypothesis excluding a binary character in seven columns there are at most five other labels in the witness. Likewise at $B$. In particular both parts are exposed somewhere. An $A$-only row belongs to $E_A-E_B$, with the symmetric convention at $B$.

We will use that any five-character obstruction with all arities at most four has total arity at least seventeen. To see this, choose a counterexample first minimising the total and then the taxa. It is both-minimal. Singleton coverage applies by the usual spanning-tree argument for five columns of arity at most four, so there are at most six taxa. At most five taxa support obstructions of size at most three. A binary character on six taxa is impossible here too, since its incompatible marked side would have at most five taxa and a four-character obstruction. Thus there are exactly six taxa, four ternaries and a four-state character, all with two blocks, and every gap private. For an ordinary ternary $(U,V,z)$ with its gap private, some state avoiding $z$ of a different label links $U,V$. Otherwise join the two restrictions with $z$ at that leaf, giving a display. In its label the block of $z$ must meet just one of $U,V$ by pairwise compatibility. The link and this block force the placement of $z$ on that side of an edge separating $U,V$, since the other placement is blocked. Every such link forces the same side because any two survive with the ternary in some omission. In an omission retaining the ternary but no link, gluing the two restrictions at $z$ works again and permits either placement. Thus merging $z$ into that fixed block preserves every proper display and preserves incompatibility, contradicting minimal total arity.

### Unblocked boundaries

Suppose both boundaries are unblocked. At most one state per label spans the parts $A,B,y$. A label anchoring $A$ has a state meeting $A,y$ and missing $B$. All its $B$ states are pure, meaning wholly in $B$. Define the other anchors symmetrically.

There is a minimal incompatible marked witness $W_A$ on $A$ containing $E_A$, with at most five labels. Indeed take the witness consisting of the split isolating $A$ and at most five other labels $G$. A row outside $G$ exposes $B$. Its marking of $B$ supplies the marking of $B+y$ for $G$ by attaching $y$ beside the exterior marker. At most one state per label spans the three parts. Thus the incompatible side is $A$, and every minimal witness there contains $E_A$ since their omissions expose $A$. Likewise obtain $W_B$. Each $W_A$ has an anchor at $A$. Otherwise, in a row outside $W_A$ exposing $B$, its edge would provide the marker for $A$ after deleting $y$. All crossings out of $A$ reach $B$ in the absence of such an anchor.

In an $A$-only row retaining any anchor at $A$, project $B$ onto the path from $y$ to the $A$ edge. Each pure $B$ state of that anchor projects to one point, since its hull avoids this path. Each projection group is exposed by trivalence. There must be at least three groups. One exposes $B$ directly. With two, join their marked displays to a marker for $B$, then join marked $A,B$ and $y$ to expose $B$ as well. In particular any retained anchor at $A$ in such a row has at most two states meeting $A$, since it uses at least three pure states in $B$.

First suppose both exposure sets have size at most four. Each kind of one-sided row has at least two labels. Hence every anchor has at most two states on its own marked side. Choose names so $|E_A|\ge3$. Take a $B$-only row retaining an anchor at $B$. The projection groups on $A$ number exactly three, by the preceding argument and the two states meeting $B$ in an essential marked anchor chosen from $W_B$. Call them $P,Q,R$. The marked $A$ table of the retained labels must be incompatible, or one could expose $A$ in the row. Take a minimal witness on this table. It contains $E_A$, so has at least three labels.

The four parts $P,Q,R,*$ of this marked table have unblocked boundaries and marked displays supplied by the row. Two spanning states of a label must pair up the four parts. Thus conflicting pairings are necessary or we could join with the common pairing. All pairing labels whose $*$-state meets $B$ originally require the same pairing, by the row display with the three projection groups and $B$ exposed, deleting $y$. One pairing must therefore be given by an anchor at $A$. It is binary on marked $A$ and so prescribes the entire pair split. A contrary pairing blocks that split. This gives an incompatible pair, contradicting the witness size.

Consequently say $|E_A|=5$. The unique $B$-only row exposes $B$ and retains all five labels of $W_A=E_A$. Mark the $A+y$ side with terminal $a$ for $B$. Adding the binary split isolating $a,y$ to the five labels gives a six-character obstruction. The five display in this row. The split makes them incompatible by the bad marking on $A$. Every label deletion among the five permits the marked display on $A$, and the two-leaf opposite side is automatic. By the terminal result there is an anchor $h$ at $A$ with at least four states in the two-terminal table, since $a$ is singleton in it and $y$ is not. It has at least three states meeting $A$ and at most two pure $B$ states. No $A$-only row can retain it. Thus $|E_B|=5$ and $h$ is the unique label outside $W_B=E_B$. By symmetry the one label outside $W_A$ anchors $B$.

Each of these two exclusive labels has marked arity at most four on its own side, because the other side contains at least one pure state. Each common label has the two marked arities summing to at most six. Indeed with an $A,B$ crossing the only state counted on both sides is that crossing. Without one, a singleton $y$ gives two fresh markers at a loss of its own state, while nonsingleton $y$ uses one of the two markers in an existing state. Both marked arities are at least two by essentiality, hence each at most four. The total arity of both witnesses is therefore at most $4+4+4\cdot6=32$, impossible by the lower bound of seventeen on each.

### A blocked boundary

Suppose now that $A$ is blocked. Only a row omitting a blocker can expose $A$. Hence there is exactly one blocker $d$, its row exposes $A$ but not $B$, and all other five rows expose $B$. In particular $B$ is unblocked. In $d$ the two crossing states at $A$ link $A$ to $y$ and $A$ to $B$ respectively. The former misses $B$ by its unblocked boundary.

The marked table on $B$ of the other five labels is incompatible. Otherwise in the row omitting $d$ one could join marked $A,B$ and $y$, since both boundaries there are unblocked. Every deletion among these five permits the marking on $B$, so these five form a marked obstruction. In the row omitting $d$, mark $B+y$ with $a$ for $A$. As above, adding the split isolating $a,y$ gives a six-character obstruction.

Restrict it to a both-minimal obstruction with $d_0$ taxa, necessarily retaining $a,y$ as their binary is essential. Some label $h$ has $a$ singleton and $y$ in a block, since otherwise $a$ represents every required crossing in marking $B$ and the original five alone give a display. In the full family $h$ anchors $B$ and has no other state reaching between parts, by both boundaries being unblocked for $h$. It has at least two pure $A$ states. Indeed take a row retaining $h,d$ and exposing $B$. One pure $A$ state covering $A$ would avoid the $y$ to $B$ path in this display because the anchor uses that path. This would expose $A$, impossible with $d$ retained. Thus $h$ has at most four states on $B+y+a$ and remains low after restriction.

Write $q$ for the number of low labels in this both-minimal six-character table. So $q\ge2$ and $d_0+q\le11$. Recover a smaller original obstruction as follows.

* Keep the $d_0-2$ real $B$ taxa, $y$, and one $B$ taxon in the $A,B$ link of $d$.
* In $A$ keep one taxon in each of the two crossing states of $d$. For each low label other than the binary with $a$ nonsingleton keep one representative of its crossing state in $A$. There are at most $q-2$ such labels because $h$ uses no representative.
* Each nonlow label with $a$ nonsingleton already has all of $A$ in that crossing state. Any other state lying solely in $A$ would require a sixth state since all five states occur on the restriction, and $A$ is unblocked for that label.

The resulting table still blocks $A$ by $d$. A display retaining $H$ would thus have to expose $B$. Its marking on $B$ still contains the incompatible five-character marking of the restricted binary obstruction, by the choice of representatives. In particular if a retained state of $B$ needs the marker via $y$, that taxon is itself retained. We have found an incompatible restriction on at most $(d_0-2)+1+1+2+(q-2)=d_0+q\le11$ taxa. All seven labels remain essential, contrary to the small exclusions. This finishes the proof.

## 8. Three or four blocks without gaps at seven

Fix $a\in\{3,4\}$ and suppose there is a seven-character obstruction containing some character of arity at most $a$. Minimise the number $n$ of taxa over **all** such obstructions. We use the binary exclusion and the finite check excluding a seven-character obstruction with a character of arity at most four through twelve taxa.

**Claim.** No character of this minimum can be gapless with three or four blocks.

#### Two counts

The example is taxon-minimal too, since character minimality and the arity condition are preserved on any incompatible restriction. Thus $n\ge13$ and every taxon is a gap somewhere. No nontrivial split is exposed in all seven character omissions. Otherwise the two marked tables are 6-local, have fewer taxa, and have a character with arity at most $a$ since marking cannot increase it. If either is incompatible all seven labels are essential, contrary to minimality. If both are compatible the family displays. Nor are exactly six exposures possible. Replacing the sole nonadmitting label by the split then gives a seven-character obstruction with a binary character.

Let $H$ be a gapless character with three or four blocks, called parts. A row omits one of the other six labels. Choose a binary display per row. A part is exposed when its boundary split is exposed. Call a part good if its boundary is unblocked by the full family and its marked table is compatible. A good part has some fixed row in which no display exposes it, by the split cap just proved.

Assign a label set $W_X$ to each part $X$. For a good part take the empty set, at a blocked part one blocker, and otherwise a minimal incompatible witness in the marked table. The pivot is trivial on the marking. For a nongood part $W_X$ contains the label of every row exposing it. The same is true of any row supplying a marked display there on all retained labels if its boundary is globally unblocked.

For each nonpivot label $j$ let $t_j$ count the sets $W_X$ containing it and $b_j$ its number of blocks. Then $b_j\ge1+t_j$. Indeed each such part meets at least two blocks of $j$, by marked essentiality or blocking. The incidences of parts and blocks form a forest by pairwise compatibility, as in the preliminaries. For $t_j=0$ use $b_j\ge2$. Coverage of thirteen or more taxa by gaps of these six labels gives
$$
 \sum_j b_j\le17,\qquad \sum_X |W_X|=\sum_j t_j\le11.
$$

Grow the disjoint part hulls to a connected partition and contract to a tree on the parts. Leaves are exposed. A degree-two good part could be exposed too by joining its marked display and its two displayed arms at one vertex. Consequently in a fixed row for a good part it must branch. With three parts this is impossible. With either three or four parts the six trees have at least twelve leaf occurrences, so the second inequality forces a good part. This finishes three parts.

#### Four parts and the centre switch

Call a display with a pair split a path display, and one with no pair split a star. A pair split separates two parts from the other two intact. In a path display the growth may use the given split, and each side has at least one exposed part. Indeed on each side of the split its two part hulls are disjoint and at least one has its stem away from the cut. A star has one central part and the other three exposed. The centre is uniquely determined in such a display. In particular, if the arms are collapsed to terminals, their median belongs to the central hull. Otherwise the hull lies in one open arm and a cut on that arm gives a pair split. A row that cannot expose a good part $X$ must be a star centred at $X$, since a pair split and the corresponding pieces would permit the three-way join whenever $X$ was internal.

In such a fixed row all four marked displays are available. A pairing label has two states linking disjoint pairs of parts. Two retained labels must impose contrary pairings, since otherwise the four displays join on a tree with a compatible pair split. For this last assertion observe that at most one state of each label leaves any given part. Two different spanning states therefore give exactly a pairing. Contrary pairings forbid every pair split. Each pairing label needs a pure state, one confined to the centre, whenever retained in a star. Otherwise its centre is monochromatic and its other link passes through that hull. The two linking states of any pairing label are its only spanning states since the label occurs in a star with all three arm boundaries exposed. Indeed it can be retained with a contrary pairing in at least four rows.

Here is the centre switch in the form we will need. Suppose contrary pairings are retained in a star centred at $X$ and have exactly one pure state each at $X$. Collapse the other parts to terminals $R,S,T$, with the two links out of $X$ going respectively to $R,S$. The linked portions of $X$ project strictly onto the corresponding arms, since the other two terminals are joined by a state in each label. The first pure state contains the second linked portion and avoids the path from $S$ to $T$. Hence it projects to just one point on the $S$ arm. Likewise the second pure state projects to one point on the $R$ arm. The two pure states are thus disjoint, so $X$ consists of precisely the two linked portions $V,U$ going to $R,S$ respectively. Each is exposed by trivalence. This supplies marked $X$ in the row when its boundary is unblocked, by joining the two marked pieces to a marker.

If two such rows centre at $X$, the cuts $V+R$ and $U+S$ are globally unblocked. Now take a row retaining the pair with all four marked displays available. Within marked $X$ the two labels force $U,V$ to be exposed, since one is a pure state and the complement including the marker is the linked state, with singleton sides automatic. Thus we can make $X$ central in this row, joining the cherries $(V,R),(U,S)$ and the remaining part $T$ at a centre. The displayed pieces and the two unblocked cuts suffice, since every edge of this binary join is legal for each label. This exposes the other three parts.

#### Three or more pairing labels

In the row deleting a pairing label $j$, no part $X$ monochromatic in $j$ can be exposed. For a nongood part this follows because $j$ can neither block that boundary nor be essential on its marking. For a good part that row must itself be a fixed row, since every other row retains $j$ which forbids centring at $X$. Each pairing label has a monochromatic part by the five-state limit. Thus if its deletion forces a star it is monochromatic precisely at the centre and has one pure state at each other part.

Call a pairing label regular if its deletion retains contrary pairings. All but at most one are regular. The centres of the regular deletions are distinct, because retaining a regular pairing prevents centring at its monochromatic part.

If all pairing labels are regular, there must be a nonpairing label since six distinct centres are impossible. Its deletion needs a centre outside the regular ones. Thus there are exactly three pairing labels and every nonpairing deletion centres at the same fourth part $Y$. If one pairing label is exceptional, all others have the same pairing and are regular. There are at most three regular centres since the exceptional label needs a pure state at each. So there is again a nonpairing deletion with a further centre $Y$ at which the exceptional label also needs a pure state. This forces exactly two regular labels, with the exceptional label having exactly one pure state at each of their centres and at $Y$. Every nonpairing deletion must again centre at $Y$.

In either case consider the deletion of a regular label $j$, centred at $X$. The three nonpairing deletions expose $X$, so its boundary is unblocked. In the deletion of $j$ the retained contrary pair have one pure state each at $X$, supplying the marked display. As $j$ is monochromatic on $X$, it is trivial on this marking and $X$ is good. But this only possible fixed row can instead centre at $Y$ by the switch using the same pair, a contradiction.

#### Two pairing labels

The four rows retaining both are joint rows, necessarily stars. Call a part active if it centres a chosen joint row. Every good part is active, since any of its fixed rows must retain contrary pairings. Every inactive part is exposed in all four joint rows and its witness contains all four nonpairing labels. Hence there are at most two inactive parts by the second count. There must be at least one, as each pairing label has at most three pure states.

With three active parts each pairing has a single pure state at each. Each part is exposed at least twice, so its boundary is unblocked. The first half of the switch supplies the marked display of the centre in every joint row. Consequently **every** nongood part has all four nonpairing labels in its witness. There are at least two good parts. Some part $X$ centres two joint rows, so a good part other than $X$ has a fixed row that could be switched to $X$, impossible.

Let there be two inactive parts $D,E$ and two active parts. Every nonpairing label belongs to both $W_D,W_E$ and hence has at least three blocks. The two pairing labels have at least two blocks each. This accounts for sixteen of the at most seventeen blocks. In particular some pairing label $j$ has exactly two blocks. It cannot belong to $W_D$ or $W_E$, since its two links are disjoint in part support and every pure state is a gap. Both boundaries are unblocked by the joint rows. Neither $D$ nor $E$ can therefore be exposed in the deletion of $j$. This deletion is a path with $D,E$ internal and the active parts $X,Y$ at the ends, say in order $X,D,E,Y$. Both active parts are now exposed in this row and in at least one joint row, so all four boundaries are globally unblocked.

Some label in $W_D$ must have a state leaving $D$ solely toward $X$. Indeed in the deletion of $j$, the exposed arm $E+Y$ otherwise supplies the marker for all of $W_D$, making the marker singleton wherever necessary. More explicitly take the marked restriction to $D+X$ with a marker for $E+Y$, then discard $X$. Symmetrically a label of $W_E$ has a link solely from $E$ to $Y$.

Each demand costs an extra block beyond the sixteen already counted. In a nonpairing label it is the sole spanning state, so that label needs a pure block at the linked inactive part and two pure blocks at the other inactive part, in addition to its link. It cannot meet both demands. In a pairing label each demanded link needs its own extra pure block for marked essentiality at the corresponding inactive part. Thus two extra blocks are required, contradicting seventeen. This finishes the gapless case.

## 9. Three tools for the remaining pivots

### At most six admissions for an ordinary one-gap proposal

Here is a conditional statement that we will use twice. Suppose in an obstruction each nontrivial full split has at most five admissions. Suppose also that, for each such split used below, there is an incompatible witness consisting of the split and at most five old labels. Then a character $D=(A,B,p)$, with two blocks $A,B$ and gap $p$, cannot be admitted in seven or more omissions. This includes omissions retaining $D$ if it is already a character.

Suppose we have seven such omissions. In each, use a display admitting $D$. Some edge separates the two block hulls, exposing either $A$ or $B$. Each of these two cuts thus occurs at least twice and is globally unblocked.

For each cut take the stated witness. An omission from our seven outside its old labels cannot expose this cut, so it exposes the opposite block. This gives that core's marking for the witness. It also gives the marked display there including $p$ by attaching $p$ at the marker. Indeed with both core boundaries unblocked, no label has two different states spanning parts among $A,B,p$. Consequently the bad marked side is the isolated core itself. Write $W_A,W_B$ for minimal incompatible witnesses there, of size at most five each. Each contains each omitted label from our seven for which the corresponding cut can be exposed.

Choose $A$ with the larger witness, of size at least four since their union covers at least seven rows. An anchor at $B$ is a label in $W_B$ with a state reaching from $B$ to $p$ and missing $A$. Some such label exists. Otherwise in a row outside $W_B$ exposing $A$, the $A$ edge supplies the marker for $B$ after dropping $p$. The same holds at $A$.

For any anchor $d$ at $B$ choose a row outside $W_A$ and $d$. It exposes $B$. Project the taxa of $A$ onto the path from $p$ to an anchored leaf of $B$. Every state of $d$ meeting $A$ lies inside $A$ and has just one projection since it avoids that path. There are at most three such states, as two states meet $B$ by marked essentiality. The leaves at each projection form a single pendant group by trivalence. One group would expose $A$. With two groups join the marked displays on them to a marker, giving the impossible marking on $A$ for $W_A$. Thus there are three groups, giving exactly three pure states of $d$. This makes $d$ binary on marked $B$. Applying the same reasoning in either direction, every anchor is binary in its own marked witness.

The three groups on $A$ and its marker have unblocked boundaries in $W_A$ and their marked displays are available. Two different pairings of the four parts must be required, or the four displays could be joined. A pairing here means that two states connect disjoint pairs of parts. Pairing labels for which the marker state originally reached $B$ impose the same pairing, by the common display on the three groups and $B$ after dropping $p$. Hence some pairing comes from an anchor at $A$. This binary label forces the full split of that pairing, crossed twice by a different pairing. These two labels alone would be incompatible on marked $A$, contradicting minimality of the larger witness.

### The incidence estimate

Use this estimate in an obstruction with a gap at every taxon, a pivot with at least three nonsingleton blocks, $m$ other labels and at most five admissions per nontrivial split. Call the blocks of the pivot cores. Assume that the witnesses in the next paragraph can be chosen with at most seven members. At seven characters the pivot is trivial on a single marked core, so at most six members suffice.

Use the nonpivot labels to mark each core. A core is good when its full boundary is unblocked and the marked display exists. For such a core put $W_X=\varnothing$. If the boundary is blocked, put just one blocker in $W_X$. Otherwise take a minimal incompatible set in the marking. Write $r_X=|W_X|$. A nongood core can be exposed in a retaining row only when the omitted label belongs to $W_X$. If a good core has degree two after contracting its hull to a vertex, its two arms give marked displays and the three pieces can be joined to expose the core. In particular any retaining row that cannot expose a good core requires it to branch.

For nonpivot labels $j$ write $b_j$ for their block counts, $t_j$ for the number of uses of $j$ in the sets $W_X$, and $e_j$ for the number of these uses (apart from blockers) in which the marker is a singleton or there are at least three marked blocks. We have
$$
 b_j\ge 1+t_j+e_j.
$$
Indeed each selected core meets at least two original blocks by blocking or marked essentiality. The incidence graph of selected cores and their incident blocks of $j$ is a forest. For a proof, display the pivot with $j$, then grow the disjoint hulls on each side to connected partitions. Traverse away from a root. At an edge where a cell changes, that new cell has not occurred before, by connectedness. Thus each new contact introduces at least one new endpoint. Passing to the required subgraph preserves acyclicity.

Let $z$ selected cores have no crossing and $w$ meet at least three blocks of $j$. Then $e_j\le z+w$. There are at least $2t_j+w$ incidences. If $z<t_j$ there are at least $z+1$ forest components, giving the bound. Otherwise the $2t_j+w$ incident blocks are distinct. For $t_j=1$ at least four taxa lie in the other cores and at most three can be singletons. For $t_j=2$ at least two lie outside and at most one can be singleton. Either way another block is needed. Larger $t_j$ are impossible in this case and $t_j=0$ is immediate.

Define $d_X=1$ at $r_X\ge6$ or $r_X=|X|=5$ and zero otherwise. In each indicated witness an exceptional use counted by some $e_j$ is necessary. Otherwise all marked characters are ordinary with the marker a nongap, so the rooted bound gives at most five labels. At $|X|=5$ the marked table has six taxa so such characters have at most two gaps each, giving at most four labels. By coverage each core taxon consumes a gap of a nonpivot label. Thus
$$
 \sum_X (r_X+|X|+d_X)\le4m.
$$
For $r_X=0,1,\ldots,7$ the summand is at least $2,3,5,7,9,11,13,14$ respectively by the small table bounds. In particular each nongood core with $l_X$ exposed leaf occurrences in chosen displays costs at least $2\max(1,l_X)+1$, since $l_X\le5$.

### Contracting the core hulls

In a chosen display contract the actual core hulls to vertices and retain each gap of the pivot as a leaf. Suppress unlabelled vertices of degree two. The resulting skeleton can have unlabelled branch vertices of degree three. Removing an internal core from this skeleton gives its arms. Each arm is exposed as a whole. A core is a leaf precisely when exposed. If a degree-two core has an unblocked boundary and an available marking in this omission we can gain a leaf by a three-way join of the core with the two arms, preserving the other leaves.

On five parts, counting both cores and any pivot singleton, the possible shapes are as follows.

* One centre with four leaves.
* One two-against-three cut. Of the three parts on the larger side one is the centre joining the other two and the smaller side. On the smaller side either part can be internal or both can be leaves.
* Two disjoint pair cuts. On each pair side either member can be internal or both are leaves. The fifth part may be internal between the pair cuts or a leaf off their connecting path.

This gives 365 shapes. For a pivot singleton keep only the 235 in which it is a leaf. Indeed the nontrivial splits of a five-part tree are disjoint pair cuts, with at most two such cuts. The interiors of stars of degree four must be labelled since the underlying display is binary. The three counts are $5$, $10\cdot3\cdot3$ and $15\cdot3\cdot3\cdot2$. On four parts the same description gives either one labelled centre, or one pair cut with either or neither member on each side internal to the path.

At an internal core, a state of another character missing the core and meeting two different arms traverses its hull. That character cannot be constant on the core. Every good core must be absent as a leaf in at least $m-5$ of the $m$ pivot-retaining omissions, so with leaf-maximising displays it branches at least that many times.

## 10. Two terminals for a marked obstruction

Let $W$ be a minimal incompatible family on $S+*$, and suppose we have a display on $S+p+q$ where the marker has been replaced by two terminals. In each label either the terminals share a state, corresponding to the marker state, or they are in separate states, with each unused terminal singleton. In the latter case there are three possibilities. In type $L$ the marker state uses $p$ and meets $S$, in type $R$ it uses $q$ and meets $S$, and in type $F$ the marker is fresh and both terminals are singleton. Call the labels with terminals together aligned, including the case when the common state restricts to a fresh marker. Count arities on $S+*$.

Both $L$ and $R$ must occur since otherwise one terminal suffices. Suppose every $L$ is binary.

* When $|W|\ge3$, some $F$ is present and some $R$ has arity at least three.
* When $|W|\ge4$, some $R$ or $F$ has arity at least four. If there is just one $F$, its arity and that of some $R$ must both be at least four.

All statements also apply with $L,R$ interchanged.

#### Proof

Assume $|W|\ge3$. In a binary $L$ write $V$ for its block avoiding the marker. These sets are disjoint or nested since any two of the splits are compatible. There is at least one $L$ whose desired split fails in the given display after retaining $q$ in place of the marker. Choose such a label $h$ with $V$ maximal. This $V$ cannot have a larger superset among the $L$ blocks. Indeed if the larger block permits both terminal choices, its hull avoids the hull of all remaining taxa including both terminals, and its edge allows either terminal to be used in the smaller split as well.

Write $U=S-V$. There is an edge $e$ separating $U+p$ from $V+q$. The $U+p$ hull is disjoint from $V$, whereas the $U+q$ hull meets $V$. In each aligned label the terminal state crosses $e$.

In every $R$ its linked state either meets $U$, in which case it crosses $e$, or meets only $V$ on $S$, in which case the desired marker state crosses the split of $h$. Thus no other state of that label joins $U,V$, by the given display or by pairwise compatibility on $S+*$.

To display the $U+*$ side of the split of $h$, take the $U$ side of $e$, remove $p$, and put $*$ together with a marker for $V$ as a cherry there. This works for aligned labels since their common state reaches the cut. In type $R$ the linked state already reaches the cut if it meets $U$, and otherwise the two markers alone form the state. In type $F$ the desired marker is fresh and any state joining $U,V$ already uses the cut. Another $L$ with block contained in $V$ has only the marker for $V$ to account for outside its $U+*$ state on this restriction. For an $L$ with disjoint block, its marker state crosses $e$, so the cherry also works.

The marked $V$ side must then be incompatible, and all $|W|-1$ labels other than $h$ are essential there, since each other deletion displays the split of $h$. Use the $V$ side of $e$ with $q$ and a terminal $p'$ at the cut. It supplies the same two-terminal setting for this smaller obstruction, with $p',q$ in place of $p,q$.

* An aligned label remains aligned, since its common state crosses $e$.
* Remaining $L$ labels are binary of type $L$. A disjoint block would leave the label trivial here, so all the remaining blocks avoiding the marker are strictly inside $V$.
* An $R$ whose linked state meets $U$ becomes aligned. Otherwise it is of type $R$ and loses at least one state, since $U$ has a separate state.
* A label of type $F$ becomes $L$ if a state joins $U,V$ and remains $F$ otherwise. It loses at least one state. In the first case the fresh marker disappears and in the second a state wholly in $U$ disappears.

Some $F$ must become $L$. Otherwise all required labels on marked $V$ are just restrictions of the original desired labels other than $h$ to $V+*$, a compatible family. Some $R$ must remain $R$ since both directions are necessary. This proves the first assertion.

Now suppose $|W|\ge4$. If every $R,F$ has arity at most three, then every $L,R$ of the smaller obstruction is binary, contrary to the first assertion. If there is just one $F$, it becomes $L$ and none of type $F$ remain. By the first assertion applied in both directions, each direction in the smaller obstruction needs a nonbinary label. Thus the original $F$ and at least one original $R$ have arity at least four.

## 11. Three blocks and one gap at seven

Take a seven-character obstruction with at least one low character (at most four states), minimising taxa as in the gapless argument. This choice does not minimise just among examples with a specific type of low character. We have $n\ge13$, every taxon a gap somewhere, no binary label, and at most five exposures of each nontrivial full split. First apply the gapless argument at arity three together with the exclusion of ordinary ternaries. This excludes **any** seven-character obstruction having a ternary, since a minimum of those would have no possible ternary. We show that the present minimum cannot contain a character $H$ with three blocks $A,B,C$ and one gap $p$.

The proof uses the preliminaries, the incidence estimate, the two-terminal lemma and the binary six-character theorem. The lower bounds on total arity for two through six labels are $4,8,12,16,24$. The six-character bound was proved with the small arity checks. We give the extra consequences of the binary check below.

### The six rows

A row deletes a label other than $H$. Call $A,B,C$ the cores. A good core has unblocked boundary and compatible marked side. At each row choose a display maximising the number of core leaves in the skeleton obtained by contracting each core hull and keeping $p$ as a leaf. Among ties prefer a pair cut $pX\mid YZ$ with $X$ internal, then any other pair cut, then a star. Among schedules still tied, minimise the number of stars centred at good cores, then maximise the sum of squares of the three star-centre frequencies.

A star has one core centre, three arms and no pair cut. In a pair cut the core $X$ can be a leaf or have degree two, and at most one of $Y,Z$ can have degree two. This gives $3+3\cdot2\cdot3=21$ choices. In a star we may merge $p$ into the centre. In a pair cut it can merge into $X$. When $X$ is a leaf, it can also merge into the other degree-two core if present, or either other core otherwise. All these paths avoid the other core hulls. No merger of $p$ into a given core works in all six rows. It would yield a seven-character obstruction with a ternary, since the modified family is incompatible by splitting off the singleton again.

A degree-two core in a chosen row has an unavailable marked side there, meaning a blocker or a marked obstruction among the retained labels. Otherwise join its marked display to the displayed arms at a new centre and obtain an extra core leaf. Thus a good core, when internal, is the centre of a star. Each good core has a fixed row unable to expose it by the full split cap. Every good-centred star needs contrary pairings among the retained labels, as otherwise the four marked displays could be joined with a pair cut gaining a leaf.

For a nongood core $X$ choose a singleton set $W_X$ consisting of one blocker, or if unblocked choose a minimal incompatible marked witness. For a good core take $W_X$ empty. If there is a degree-two occurrence choose a witness among that row's retained labels when unblocked, of size at most five. Write $r_X=|W_X|$. Every leaf occurrence at a nongood core omits a label of $W_X$, and every member of $W_X$ meets $X$ in at least two of its original blocks.

The incidence estimate with $m=6$ gives
$$
 \sum_X(r_X+|X|+d_X)\le24,\qquad
 d_X=[r_X\ge6\ \text{or}\ r_X=|X|=5].
$$
Only the three cores enter the sum. Their taxa are covered by the six nonpivot columns. In the exceptional forest count with no crossing out of any selected core, one selected core leaves at least five outside taxa and two already require four blocks, leaving at most one state to cover the remaining core and $p$. Thus in either case an additional block is necessary. The lower bounds for each summand at $r_X=0,1,\ldots,6$ are respectively $2,3,5,7,9,11,13$. A nongood core with $l$ leaf occurrences contributes at least $2l+1$.

### Proposals and marker tests

An ordinary proposal with two blocks and one gap cannot be admitted in all six rows. Otherwise either replacing $H$ gives a seven-character obstruction with a ternary, or the proposal is admitted also in the omission of $H$. In the latter case it has seven admissions. Each full split has an incompatible witness with at most five old labels by substituting it at a nonadmitting label and using the exclusion of a seven-label binary case. Thus the one-gap proposal lemma applies. In particular we reject any schedule where, for some $X$, every row exposes either $X$ or $X+p$.

Whenever a row retaining an entire marked witness on side $S$ exposes a nonempty side $T$ disjoint from $S$, some witness member must have a state leaving $S$ but missing $T$. Otherwise the edge of $T$ supplies the marker by restriction, making it singleton where needed. Thus at a degree-two core require for **each** arm either a retained blocker or a retained label with two blocks meeting the core and a crossing missing that arm. A new witness in that row justifies the requirement even if the selected global witness contains its omitted label.

If five rows permit merging $p$ with $X$, every taxon of $X$ lies in a block avoiding $p$ in at least one nonpivot label. Otherwise restore it as a sibling of $p$ in each admitting display and also in the omission of $H$. This preserves the merged pivot before splitting the singleton off, and supplies six exposures of a cherry. Thus if only one label could supply such blocks it must cover all of $X$ with them.

In a star centred at $X$, or a pair row with sole internal core $X$ and $p$ paired elsewhere, marked $X+p$ cannot be both unblocked and available in that row. Otherwise join its marked display to the other two exposed cores. This gains a leaf or gives the preferred pair cut with $X$ internal.

Use this test only when at least two rows expose $X+p$, making that boundary globally unblocked. Take a minimal incompatible witness on marked $X+p$ among the labels retained in the demanding row. Every row exposing $X+p$ omits a witness label. The same holds of every row exposing $X$. Indeed, if that row retained the witness, its marked $X$ could be extended by adjoining $p$ beside the exterior marker. On the three parts consisting of $X$, the singleton $p$ and the remaining exterior, both relevant boundaries are unblocked for the witness labels, so at most one state per label spans parts. Thus the extension gives the required marked display. Consequently the label omitted in each of these rows must meet $X+p$ in at least two blocks, by marked essentiality.

### Two terminals and the three arms of a star

Whenever a witness $W$ is retained in a row with two exterior arms at its marked side, use the two-terminal lemma. A state meeting both arms means the terminals are aligned. Otherwise the linked state from the side uses one terminal, or there is a fresh marker. The two terminals carry no other information once each exposed arm is replaced by its marker. For $|W|=5$ use the following extra bounds.

* Each orientation must occur with marked arity at least three. Indeed add the binary split separating these two terminals from the side. This gives a six-character obstruction with a binary pair. The marking on the pair itself is automatic, and each other deletion displays the split by the marked displays. The binary six-character theorem gives a label of arity at least four using one terminal only for each orientation. Marking loses only the unused terminal in such a label.
* The sum of the five marked arities is at least 19. Apply the marked total of the binary six-character theorem to the same six-character obstruction. The side of the two terminals is automatically compatible.

Now let a primary five-label witness be retained in a star centred at its core $X$. Collapse its arms to three terminals. If two terminals suffice to meet every crossing out of $X$, discard the third terminal. This preserves exactly the desired marked table, so apply the 19 bound. Otherwise **each** of the three arms has some witness label with a block meeting exactly $X$ and that arm. Test these alternatives separately. Deleting an arbitrary terminal could lose a crossing and increase a marked arity, which is why the second alternative is needed.

### Changing the centre

Choose a retained contrary pair in the fixed star at each good core. Put this row first among equal stars by relabelling. For two chosen labels with contrary pairings, all four rows retaining both are joint stars. At each joint centre $X$ both need a pure state. Suppose their pure counts there are $1,v$ with $v=1$ or $2$, and let $c$ be the number of joint stars centred there.

Use the centre switch from the gapless argument. We spell out the two-piece variant as well. With the first label linking $X$ to arm $R$ and the second to $S$, let $U$ be the first label's only pure state there and $V=X-U$. The first and second linked portions project strictly onto their respective arms. Thus $U$ is pendant on the $S$ arm, since it contains the second portion and avoids the path from $S$ to the third arm. Both $U+S,V+R$ are exposed. In a joint row with $X$ exposed the marked split of the first label exposes $U$ as well. In either geometry the second label already has its link crossing $U$, so $V$ consists of one or two of its pure states. They are pendant together or separately. In a centred row project to the path from $R$ to the third arm. In a marked endpoint row project to the path from the $U$ edge to the marker. The path is used by the other state in that label, giving a single attachment per pure state.

When $c\ge v+1$, a joint star at another good core $Y$ could instead be centred at $X$. All marked displays are available, and the cuts $U+S,V+R$ are globally unblocked by two occurrences. When $V$ is a single piece the switch works directly. For two pieces use the following detail. If $V$ is unblocked for the target row, join the pieces to a marker when needed. Otherwise a retained blocker forces the two pieces to be exposed separately. One piece $V_1$ has a link to $U$ and the other $V_2$ to the exterior, since $X,U$ are unblocked there. In a centred row retaining the blocker the latter link can reach only $R$ outside $X$, as $V+R$ is exposed and the other link reaches $U$. Hence $V_1,V_2$ occur in that order from the median towards $R$. At least two such rows retain the blocker, so $V_2+R$ is globally unblocked too. These cuts allow the join in that order. This switch cannot occur in a fixed star at $Y$. In any other such joint star the switch contradicts the tie rule if $X$ is nongood, or if both cores are good and $X$ occurs as a centre at least as often as $Y$.

Conversely, if $r_X\ge2$ and either $v=1$ or $4-c\ge3$, every joint row supplies the marked display on $X$, forcing the four joint labels into $W_X$. Only the reverse change with two pieces needs comment. If the union $V$ is blocked, take a blocker. With $X$ unblocked, a joint endpoint row retaining it forces the separate pieces and the order $U,V_1,V_2$ towards the marker. At least two of the three endpoint rows retain it, so the extra cut $U+V_1$ is globally unblocked. Use this cut to join the pieces with the marker beyond $V_2$ in a centred row. Whenever $V$ is already exposed just join marked $U,V$ with the marker.

### The finite check

Run `python3 -I -B seven43.py` with standard Python 3.9 or later. The core bits are $1,2,4$ and the gap has bit $8$.

1. A profile gives the multiset of supports of blocks of a nonpivot label and the locations of its gaps. The allowed pairs (arity, blocks) are $(4,2),(5,2),(4,3),(5,3),(5,4),(4,4),(5,5)$. We can leave the redundant gapless types in the list. Require $p$ exactly once and at least two potential taxa per core. The sum over block supports of their sizes less one is at most three, and no two supports meet twice, by the incidence forest. This gives 2,149 profiles.
2. Take the first $q$ cores good. Enumerate sorted six-row schedules up to permutations preserving the good set. Require at least one star per good centre, at most five leaves per core, the merger and incidence bounds, and the ordering conditions above. Keep profiles obeying all required cuts when retained, and meeting a nongood core in at least two blocks when their own row exposes it. A link missing an internal core but meeting two arms uses the core hull, so the core meets at least two states of that label. A demand specifies eligible labels and profiles, requiring at least one such label with such a profile. Use the arm and good-star demands. Prefix pruning keeps the union of profiles that can fit no omission so far or any one omission, and checks that a candidate for each demand remains. The preliminary schedule test then respects the omitted label in each demand and checks the ordinary proposal rule.
3. Choose the primary witnesses containing the forced leaf labels, with sizes as above. Witnesses of sizes $a,b\ge2$ on disjoint sides sharing $h$ labels have total marked arity at most $5(a+b)-4h$. Each common label counts at most six states in total. A link between the sides can count twice but needs no fresh marker. Without such a link, if both markers are fresh at least one state lies wholly outside the two sides, since a third core remains.
4. Impose membership, the marker tests, tiny size bounds and marked arity bounds. Marked arity counts states meeting the side with one added in the absence of a crossing. At every retained three-arm star with a primary witness of size five, branch independently between the two-terminal bound and the three exclusive links. Bound each core size below by the requirements of every label, counting two for a pure block and one for any other state meeting the core. A label lacking a block there gives the exact size from gaps alone. Demand enough nonpivot gaps to cover each core and at least twelve taxa in the three cores together.
5. To test a lower bound, add the available maxima over labels and drop each profile too small to meet it even with the other maxima. For a demand with one eligible label left, restrict that label. Repeat until stable. Branch on the first label fulfilling an outstanding demand. In the final test apply the cherry rule and repeat the primary witness tests as the profile lists shrink.
6. With a good core, branch on retained contrary pairs for its fixed stars, specifying only their pairings and pure counts. Apply the centre switch restrictions to every contrary pair selected, including those chosen for different rows. With no good core apply the enlarged-side test above, restricting every indicated omitted label to profiles with at least two blocks meeting $X+p$.

The check accepts residual possibilities conservatively. Only the last column must vanish.

| Good cores | Schedules | Preliminary test passed | Primary witness and arm choices passing | Survivors |
|---|---:|---:|---:|---:|
| 3 | 9 | 9 | 9 | 0 |
| 2 | 65 | 60 | 300 | 0 |
| 1 | 218 | 179 | 50 | 0 |
| 0 | 4,569 | 1,071 | 26 | 0 |

Thus the pivot with three blocks and one gap is excluded.

## 12. Five blocks without gaps at seven

Take a seven-label obstruction with some label of arity at most four. Minimise taxa among all such examples. Assume the two lower-end exclusions of the seven-label argument, namely no such obstruction through twelve taxa and no seven-label obstruction with a binary label. **This minimum cannot contain five nonsingleton blocks in one label.**

We use only $n\ge13$, gap coverage of every taxon, and the cap of five on the number of omissions exposing any nontrivial full split, as in the gapless proof at seven.

Suppose $H$ has five blocks, called parts. A row deletes one nonpivot label. A good part has globally unblocked boundary and a compatible marked side. At every other part choose one blocker or, for an unblocked boundary, a minimal incompatible marked witness. The pivot is trivial on that marking. Every deletion exposing a nongood part belongs to its selected set.

For each nonpivot label $j$ let $b_j$ count its blocks and $t_j$ the number of times it is selected. Each selected part meets at least two of its blocks, by blocking or marked essentiality. The incidence forest of the two partitions on a common display gives $b_j\ge t_j+1$, also true at zero uses. All gaps lie outside the pivot. Hence
$$
  \sum_j t_j\le\sum_j b_j-6\le 30-n-6\le11.
$$
We do not need the further unit saved by the low label. The six rows have at least twelve leaf occurrences after contracting the five part hulls. There must be at least one good part.

#### Finite check

Use the five-part skeletons of the preceding contraction lemma.

In each row maximise the number of leaf parts. A degree-two part has a blocker or an incompatible marked side among the retained labels. Otherwise its marked display joins the two arms gaining a leaf. Thus any good nonleaf branches, and every good part branches in at least one row by the exposure cap. The 365 skeletons record the branching part if any, the leaves and the pair cuts. The maximal exposed sides avoiding a nonleaf are its arms.

A link is the set of parts met by one state spanning parts. For a list of links $t$ use $\sum_{u\in t}(|u|-1)\le4$ and no two links meeting twice. Start $V$ with parts in multiple links. Each uncovered part needs a pure state, leaving at most $|\bigcup t|-|t|$ pure states to split further parts. Pad $V$ with that many additional parts, or until full. This superset of the parts split into several states only weakens the tests. There are 2,601 profiles.

* Require good boundaries unblocked globally and all skeleton edges unblocked in retaining rows. If a link misses an internal part but meets two arms, that part belongs to $V$ since the link traverses the part hull. In the omitted row every nongood leaf belongs to $V$ by selection.
* For each degree-two part $X$ and each arm $D$ demand a retained blocker of $X$ or a retained label with $X\in V$ and a link meeting $X$ but missing $D$. Otherwise on a minimal bad witness the arm edge supplies the marker.
* At a good branching part with four other leaves, every pair of disjoint cherries must have a blocked cut among the two. Otherwise join the five marked displays and gain a leaf. If one arm contains an internal part, keep that arm intact and require every pair cut disjoint from that arm blocked. Any such unblocked cut would likewise gain a leaf.
* When the other four parts are leaves, restrict to their markers. Require some quartet split with at most one link crossing per retained label, ignoring the centre part. Remove profiles supporting no remaining split.

Designate one row per good centre first and sort remaining rows, requiring each designated row to be earliest at its centre. Each further designated row has at least $\max(0,4-q)$ nongood leaves for $q$ good parts, and each other row at least $\max(0,2-q)$. Cap the total at eleven, each individual leaf count at five and each pair cut at five. For a prefix of the schedule keep profiles that pass all the retention tests so far, with up to one exception for the omission of that label. Allow no exception for globally required conditions. A demand for which this union has no possible supplier kills the prefix. At the end reconstruct each label's mask from its particular omission and all retentions. Propagate the quartet and unique-supplier checks, branching on the first supplier of any unguaranteed demand. The procedure may accept inconsistent quartet choices. Zero survivors suffice.

Run `python3 -I -B seven55.py` in standard Python 3.9 or later.

| Good parts | Complete prefixes | Individual tests passed | Survivors |
|---|---:|---:|---:|
| 1 | 24 | 24 | 0 |
| 2 | 8,439 | 2,916 | 0 |
| 3 | 6,807 | 2,708 | 0 |
| 4 | 346 | 346 | 0 |
| 5 | 0 | 0 | 0 |

No schedule survives, proving the conditional lemma.

## 13. A private gap at a four-state character

All characters are partitions into at most five nonempty states. The arity counts all states. A block is a state of size at least two, and a gap is a singleton state. A gap is private when its taxon belongs to a block in every other character. A character is low if its arity is at most four. An obstruction is an incompatible family that becomes compatible on deleting any one character. We call the characters labels.

**Theorem.** Suppose no seven-label obstruction contains a binary character. Among seven-label obstructions with at least one low character, let $F$ have the fewest taxa, and assume that this number $n$ is at least thirteen. Then a character of $F$ with two blocks and two gaps cannot have a private gap.

We use just the following two numerical results on six-label obstructions.

* An obstruction with six labels has total arity at least 24.
* Suppose a six-label obstruction is also minimal under taxon deletion and contains the binary split of a pair of terminals against all remaining taxa. If $d$ counts taxa and $q$ counts low labels including the binary, then $d+q\le11$.

These are inputs from the arity and binary six-character supplements. The argument here needs no further computer checks.

### 1. Displays, markings and caps

A display is a tree with the taxa as leaves in which different state hulls of any one label are vertex-disjoint. We can refine to an unrooted binary tree, with degree three at each internal vertex. A state crosses a split if it meets both sides. A split is blocked if two states of one label cross it. A binary tree displays a family exactly when none of its edge splits is blocked. Indeed two state hulls of a label meeting at an internal vertex would share an incident edge by trivalence. A label with fewer than two blocks cannot be essential.

On a side $S$ of an unblocked split, mark the exterior with a new leaf. Give it the unique crossing state of a label when there is one, and a fresh singleton state otherwise. This never increases arity. An edge giving the split supplies the two marked displays. Conversely they can be joined at the markers. More generally, for a partition into pieces with unblocked boundaries and marked displays, join those displays according to any binary tree of the pieces whose cuts are unblocked. The required connections within each piece already reach its marker, and different spanning states of one label cannot meet on the joining tree. A single taxon may serve directly as one piece. Marking a smaller piece of an already marked side gives the direct marking, since the first marker records exactly the connections to its exterior.

Projecting leaves to a path means taking their nearest vertices there. Leaves off the path with the same projection at an internal vertex of the path lie in a single off-path branch by trivalence. Any set of those leaves has hull disjoint from the path. Conversely a state whose hull avoids the path has only one projection. We use the same observation for a segment when the relevant projections lie inside the segment.

Every proper taxon restriction of $F$ is compatible. Otherwise it would still be a seven-label obstruction and the restriction of a low label would remain low. In particular we have singleton coverage, meaning that every taxon is a gap somewhere. Here is the proof. Suppose $v$ is never a gap. On the other taxa form the graph of cliques of states avoiding $v$, coloured by label. It is connected, or we could display each component together with $v$ by taxon minimality and glue these trees at $v$, making $v$ pendant at the join. Only a state containing $v$ could need to join components. In a display after deleting any label the two other branches at the neighbour of $v$ have no edge of this graph between them in any retained colour. Such an edge's state hull would meet the state of $v$ at the neighbour. Thus each colour is essential for connectivity. For a label of arity $a$ with state of size $s$ at $v$, contract its cliques. The quotient has $a+s-2$ vertices and a spanning tree must use the other six colours. Hence $s\ge9-a\ge4$. Deleting a leaf of a spanning tree of the original graph leaves the graph connected and $v$ never a gap, contradicting a display of that taxon deletion by the same two-branch argument.

Each split with at least two taxa on either side can be exposed in at most five label omissions. If all seven omissions admit it, its two markings have all label deletions compatible. An incompatible marking would be a smaller seven-label obstruction with a low label. Thus both markings would display, impossible. With exactly six admissions, replace the nonadmitting label by the split. This family is incompatible by nonadmission. It displays after every label deletion by the six admissions and the omission of the new binary. This is excluded by hypothesis.

Now suppose $H$ is the proposed pivot, with blocks $A,B$ and gaps $x,y$, where $x$ is private. A row deletes one of the six nonpivot labels. Write $A+x$ for $A\cup\{x\}$, and similarly for other unions. A placement $AB$ means an edge separating $A+x$ from $B+y$. The other names are analogous, so $AA$ exposes $B$. Every display retaining $H$ has a placement by an edge separating its two block hulls. The position of $x$ on the $A$ side is available precisely when one can display $H$ with $x$ merged into $A$, and similarly on $B$.

**Private merger cap.** Each position of $x$ is available in at most four rows. If five rows allow a fixed merger, every five labels after that merger display. A five-set containing the pivot misses at least one of the five admitting labels. The taxon $x$ now belongs to a block in every label.

Use the compression argument of mocca95 for the graph of cliques avoiding $x$ in this merged table. The graph is disconnected. Indeed if it were connected, grow a connected vertex set one vertex at a time from an initial edge, retaining at most four colours for connectivity. Each addition needs at most five colours temporarily. Root a display of those colours at $x$. Some edge of the chosen connected subgraph joins two child branches at the common ancestor of the vertex set. This edge's colour has its $x$-state missing the whole vertex set. Otherwise the two state hulls of this colour would meet at that ancestor. The at most four remaining states of this colour partition the set into cliques, which can be connected by at most three of the edges already used. This restores the bound of four colours. At the step covering all taxa other than $x$ the required missing $x$-state is impossible.

Take a smallest component $P$. In each of the five admissions and in a display omitting $H$, join the restrictions to $P+x$ and its complementary part augmented by $x$ at $x$. No state avoiding $x$ spans the join. Make $x$ pendant there, exposing $P+x$, and restore the gap in $H$ when necessary. In the omission of $H$ the remaining labels are the same as in the merged table. The resulting split has at least two leaves on each side and six admissions, impossible.

### 2. Two opposite placements

Any subfamily containing $H$ that has two unblocked placements differing only at $x$ admits both. No other label can have a state avoiding $x$ spanning the division after deleting $x$. Otherwise its nonsingleton $x$-state gives a second crossing for one placement. Join displays of the two sides augmented by $x$ at $x$, using taxon minimality. This gives both placements. In particular the full family has at most one unblocked placement per position of $y$.

Each position of $x$ has at least one globally unblocked placement. Otherwise its two placements are each possible in at most one row. The opposite position has at most four rows, so equality holds with no overlap. At least one placement of that opposite position is globally unblocked, since it occurs more than once. In the row admitting the blocked placement with that same position of $y$, gluing at $x$ now gives overlap, a contradiction.

The unblocked placements are therefore opposite. Any row allowing a different placement admits the globally unblocked one with the same position of $y$, by gluing at $x$. Each globally unblocked placement has at least two rows, since the other position of $x$ has at most four. Whenever exactly one label blocks a placement, deleting that label makes it and the uniform or mixed alternative with the same position of $y$ unblocked. The same graft therefore allows both positions of $x$ in that row.

### 3. Excluding the mixed placements

#### Weak markings

Suppose $AB,BA$ are globally unblocked. A nonpivot label can have only the following forms, calling states inside one block pure.

* A label of type $A$ has separate states joining $x,y$ to nonempty parts of $A$, and all other states pure. Type $B$ exchanges the blocks.
* A neutral label groups $x,y$ and has all other states pure.
* A solo label has $y$ singleton, its $x$-state reaches one or both blocks, and all remaining states are pure.

Indeed a separate state reaching both blocks would cross both mixed cuts. The nonsingleton state of $x$ must cross at least one of the two, so such a separate state is impossible. If the two gap states are distinct and nonsingleton, they must each reach just one block and these blocks must coincide, to avoid crossing the same mixed cut. Call their portions inside that block the anchors. The blockers of $AA,BB$ are precisely the labels of type $B,A$ respectively. Both types occur.

On $A+x+y$ take the weak marking of $A+y$ with exterior marker $x$ for $B+x$, and the strong marking of $A+x$ with marker $y$ for $B+y$. Both retain both anchors in a label of type $A$. Both put $x,y$ together in a label of type $B$ and in a neutral label. Going from weak to strong adds $y$ to the $x$-state of a solo label exactly when that state meets $B$. Every row therefore gives the weak marking for its surviving labels. Indeed each row admits $AB$ or $BA$, and removing the extra connections in a strong marking leaves a weak display.

The complete weak marking is compatible. Otherwise its six labels are an obstruction. We lift them to a compatible table on $A+y+x+w$ so that identifying $x,w$ into an exterior marker gives the weak marking. Use the original display omitting $H$, add $w$ at the point of the $B$ hull nearest $y$, and drop $B$.

In every type $B$ label, give $w$ to $y$ and make $x$ singleton. The connection to $w$ is available since the original $y$-anchor reaches $B$. The two old anchored states become $y+w$ and singleton $x$, and this creates no extra state. The attachment may be refined to keep a binary tree. In every other label keep the restriction on $A+x+y$. If some state is wholly in $B$, there is room for a singleton $w$. Otherwise the whole of $B$ is in one state, which includes $x$. Give $w$ this same state. Its hull already contains the $B$ hull. These choices leave at most five states per label. Adding the binary split $xw$ against $A+y$ makes this table incompatible, with each other deletion displaying the split by the weak marking and the trivial two-leaf marking. This forbidden seven-character obstruction proves compatibility. The weak marking on $B$ works identically.

The strong marking on $A$ is incompatible, as otherwise it joins the weak one on $B$ to give $AB$. Similarly the strong marking on $B$ is incompatible.

#### Forcing three projections

Fix binary weak displays on each side. Project the leaves of $A$ onto the $x,y$ path. A type $A$ label forces at least two projections because its two anchored hulls are disjoint. Each type $B$ label gives at most three, since each of its pure $A$ states has a hull avoiding this path and thus projects at just one point. Conversely the leaves at a single projection lie in a single pendant branch by trivalence.

Some solo label $t_A$ requiring the change on $A$ has a pure $A$ state meeting different projections, since otherwise its $x$-state and those of all other changing labels could be extended along the path to $y$. Choose $t_B$ analogously.

Fix arbitrary labels $h,d$ of types $A,B$. The label $d$ has at least two pure $A$ states by the projection lower bound. If it has exactly two, then the three labels $h,d,t_A$ prevent $AB$ together. Indeed in a strong display the two pure states of $d$ each have one projection, $h$ forces them apart, and the changed $t_A$ forces them together. If $h$ has two pure $B$ states as well, then $h,d,t_B$ prevent $BA$. This is impossible since the two lists would omit some of the six labels and that label's row must allow one placement.

If $d$ has two pure $A$ states, then every $h$ has three pure $B$ states. Its two anchors partition $A$. They coincide with the two projection groups on $A$, so $h,t_A$ alone prevent $AB$. Replacing $h$ by any other such label gives the same conclusion. Thus $h$ is unique, since $AB$ has at least two admitting rows. Those rows delete precisely $h,t_A$. The four others all admit $BA$. But deleting $h$ opens $BB$ and gluing at $x$ gives this placement too. That gives a fifth admission with $x$ on $B$, impossible. By symmetry every $h,d$ has three pure states on its opposite side.

Every $h$ now partitions $A$ with its two anchors, and likewise every $d$ partitions $B$.

#### Two lists of four labels

Fix any $h,d$ again. We give a list of at most four labels, including these two, whose simultaneous retention prevents $AB$. If any changing solo has a pure state meeting both anchor groups of $h$, use these three labels. Otherwise the offending pure state of $t_A$ meets two distinct projections in one group $P$. The other group $U$ is separate. There are exactly three projections. Their groups $P_1,P_2,U$ are precisely the three pure $A$ states of $d$.

In an $AB$ display retaining $h,d,t_A$ the two groups $P_1,P_2$ project together. Indeed each projects singly by $d$, and the changed $t_A$ requires its offending pure state to project singly too. The group $U$ projects elsewhere by $h$. Thus $P$ has an edge in the strong marking. If a label $z_A$ blocks this edge in the strong marking, it completes the desired list. Otherwise merge the two consecutive branches $P_1,P_2$ in the weak display into one. The only new split is $P$. Now every pure state of a changing solo projects at one point since none meets both $P,U$. The new tree displays the strong marking. This contradiction proves existence of the list. With $A,B$ exchanged obtain another such list preventing $BA$ with the same $h,d$.

The two lists must cover the six nonpivot labels. Hence both have size four and share only $h,d$. This holds for every choice of $h,d$. In particular no changing solo has a pure state spanning the anchor groups of any $h$. Fixing the weak display and the offending state of $t_A$, its two touched projection groups must therefore be in the same anchor group of every $h$. Since there are three groups, all $h$ give exactly the same partition and order. Likewise every $d$ gives the same partition and order on $B$. Each $d$ also gives precisely the same three pure groups on $A$ and each $h$ the same three pure groups on $B$.

Each $z_A$ is a solo label. Indeed a neutral label has no pure state spanning projections. It has at most one crossing of $P$. Another type $A$ label has the identical two anchor groups, so cannot block. Type $B$ has its three pure groups and cannot block either. A solo blocking $P$ has its $x$-state reaching $P$ and a pure state reaching both $P,U$. To see this, two different pure states cannot cross $P,U$ since $U$ is pendant in the weak display. Such a solo cannot require a change on $A$ by the preceding paragraph. Its $x$-state therefore misses $B$ and all its $B$ states are pure. The same conclusions apply to $z_B$ upon exchange. Thus all six labels consist of $h,d$ and the four distinct solo labels $t_A,t_B,z_A,z_B$.

Each of $h,d$ contributes at most two singleton taxa in the opposite core when the latter has size at least four, and none on its own side. Each $t_A,t_B$ contributes at most two singleton taxa in the cores since it already has singleton $y$ and two blocks. Each $z_A,z_B$ contributes at most one, since besides singleton $y$ and its two blocks meeting its own core, the opposite core of size at least three needs a further block or at least three more singletons. Thus only ten taxa in the cores can have gaps if both have size at least four.

Suppose instead that $A$ has three taxa, one per projection. In the weak display the two projections of $P$ precede that of $U$ from $x$. Otherwise the $x$-state of $z_A$ reaches $P$ through the projection of $U$, where its pure state meeting both $U,P$ must also pass. The offending state of $t_A$ contains just the two taxa of $P$. Its $x$-state cannot reach the taxon in $U$, since its path there would traverse the projections of the other state. Thus the taxon in $U$ is a singleton in $t_A$, allowing at most one singleton in $B$. The singleton taxa in $B$ from $h,t_A,t_B,z_A,z_B$ consequently number at most $2+1+2+1+1=7$ in total, with none supplied by $d$. Since $|B|\ge8$, this fails singleton coverage as well.

There are at least eleven core taxa and each needs a gap by singleton coverage. These contradictions exclude the mixed placements.

### 4. Uniform placements and transfers

Now $AA,BB$ are globally unblocked. For $X,Y=A,B$ in either order, let $E_X$ be the set of rows admitting $XX$. These sets cover the rows and each has size two to four.

Each label involving two spanning states pairs up the parts $A,B,x,y$, since each block boundary is unblocked. Thus there are three possible active types, writing $P_j,Q_j$ for nonempty portions of $A,B$. Apart from the states shown, all states are pure.

* A plus has $x+P_j,y+Q_j$.
* A minus has $y+P_j,x+Q_j$.
* A link has exactly $xy$ and $P_j+Q_j$.

All other labels are neutral or solo as in the mixed case. Since $x$ is private, at least one sign occurs. Otherwise $y$ is singleton or with $x$ in every nonpivot label and can be restored beside $x$. At least two active types occur, since both mixed placements are blocked and signs of just one kind block only one of them.

In a display giving $AA$, project onto the path from $x$ to $y$. The pendant $B$ has one projection $m$. In a plus, the $A$ anchor $P_j$ projects strictly before $m$ since the other state uses the whole path from $m$ to $y$. In a minus its projections lie strictly after $m$. In a link its projection is $m$ since its path to $B$ avoids the $x,y$ path. The analogous rules hold for $B$ in $BB$ with signs exchanged.

Call labels of different active types contrary. For either choice of $X$, call a sign with its $x$-state reaching $X$ an $x$ sign on $X$, and likewise for a $y$ sign. Thus a plus is an $x$ sign on $A$ and a $y$ sign on $B$. Call neutral and solo labels passive.

Write $M_X$ for the marking on $X$, ignoring the trivial pivot. A row in $E_Y$ gives this marking directly on the retained labels. In an $XX$ display project onto the path from $x$ to $y$, with the pendant $Y$ projecting at $m$. As just proved, anchors on $X$ project strictly before $m$ for an $x$ sign, strictly after $m$ for a $y$ sign, and at $m$ for a link.

Use $x$ as marker and drop $y,Y$. All passive labels and $x$ signs already have their required connections. We record two sufficient conditions for the other labels.

1. A retained sign with at most two pure states on $X$ permits every link to transfer. Follow the path $K$ from $m$ to the first point of the hull of $Y$. The sign's $Y$ connection uses this path. Every taxon in the $X$ anchor of a link projects strictly inside $K$ when projected onto $K$. Indeed its path to $Y$ avoids the entire $xy$ path and it is outside the pendant $Y$. The link connection reaches these projections. At most two projections of $X$ lie strictly inside $K$, since such leaves belong to the sign's pure states there, whose hulls avoid $K$. A pure state of the link obstructing extension from the nearest projection back to $m$ would require two further projections strictly in between. The endpoints are already used by other states of the link. Thus extension is possible. The rest of the path to $x$ is clear by the original $xy$ state.
2. A retained $x$ sign or link with at most two pure states on $X$ permits every $y$ sign to transfer. At most two projections of $X$ lie strictly after $m$, since all such leaves are in the specified label's pure states and those states avoid the segment from $m$ to $y$. To obstruct extension of a $y$ sign from its nearest anchor projection to $m$ would again require at least two further projections strictly between those points. The segment from $m$ back to $x$ is already clear by the other anchored state.

Both arguments work on restrictions where some active labels have lost their $X$ anchor, provided all their $Y$ anchors are retained and the specified assisting labels retain both anchors. A label losing its $X$ anchor needs only a singleton marker. No assumption about the size of the pure states is needed.

### 5. Three active types

Suppose all three active types occur. Each active label needs a pure state in each block. Indeed in at least one $AA$ row retaining it, at least one of the other two types also survives. The two anchors in $A$ are disjoint by their projections. Apply $BB$ similarly. Thus each label has only one or two pure states per block, at most three altogether.

Whenever a triple of distinct types is retained in $AA$, each of the three labels must have two pure states in $A$. The other two anchors occupy distinct regions of the path. A single pure state containing both would traverse $m$, already used by another state of that label. This works also for the link, whose $xy$ state occupies the whole path. Likewise $BB$ requires two pure states in $B$ for each of the three. Every such triple is retained together somewhere. Therefore the triple must either consist entirely of labels having two pure states in $A$ and one in $B$, or entirely of labels with the reverse counts. Replacing one member of the triple at a time gives a common choice across all active labels. Exchange names to take the first case. Every row retaining all three types must use $AA$.

Each row gives both individual markings on the retained labels. For the reverse marking in an $AA$ or $BB$ row, both transfer rules apply. A sign and at least one of the $x$ sign or link types always survive. In particular the full marked table on $B$ is compatible. Otherwise it would be a six-label obstruction with three marked active labels of arity two, giving total at most $3\cdot2+3\cdot5=21$, below 24.

Fix a plus $h$, a minus $d$ and a link $s$. In any $AA$ display retaining these three, their $A$ anchors partition $A$ into three groups $R,T,L$ respectively. In order from $x$ to $y$ they have one projection each, in the order $R,L,T$ with $L$ projecting at $m$. To see this, the two pure states of the link occupy a single projection each and must include the other two anchors. Thus there are just two projections apart from $m$ and all taxa projecting at $m$ belong to $L$. The two pure states of the plus must contain the other two anchors separately. Neither can include a leaf projecting before $m$ since its path to either of those anchors would meet $m$, used by the plus's $B$ state. Hence the earlier group is exactly $R$. The same argument gives $T$.

Every other active label has the same group as the anchor of its own type, since a row retaining it together with the chosen triple exists and uses $AA$. Substituting the new label in the triple keeps the other two groups, hence also the third. In every active label the two pure $A$ states are exactly the other two groups.

For each group obtain its full marked display by deleting its corresponding member of the chosen triple. For instance, on marked $A$ in the row deleting $h$, the two surviving labels have one state joining the marker to $L$ and one joining it to $T$ respectively. Both avoid the hull of $R$ since $R$ is a pure state in each label. Their union covers the complementary hull, so $R$ is exposed. Its marking is the direct marking. The omitted label is monochromatic there and imposes no further restriction. The same holds for the other groups.

Join the marked displays with three cherries $(x,R),(B,L),(y,T)$ at a common centre. Each active label works by construction. For every individual nonactive label use an $AA$ display retaining it and the triple. No pure state of a neutral can bridge groups, since $xy$ uses the whole path. For a solo, the $x$-state at least reaches the first projection, that of $R$, as $x$ is not singleton. Thus a different state bridging groups could only join $L,T$. There can be at most one such state and its occurrence confines the $x$-state to $x+R$, since the path from $L$ to $T$ uses $m$. These connections are disjoint on the proposed tree. All other nonactive labels have at most one spanning state. This gives a display of $F$, excluding three active types.

### 6. Two active types and global markings

Exactly two active types remain. We prove that $M_X$ and $M_Y$ are both compatible.

#### Pure states on both blocks

Each active label has at least one pure state on each side. To see this, suppose $s$ lacks one on $Y$. It cannot be retained in $YY$ with any contrary label, by the disjoint projection regions. Hence $E_Y=\{s,h\}$ and $h$ is the only contrary label. All four remaining rows admit $XX$, so neither $s$ nor $h$ can allow $x$ on the $X$ side. In particular neither is the unique blocker of a mixed placement.

Among the two signs a lone representative is always a unique blocker. Among a sign type and links a sole link is also a unique blocker. Thus $s$ is a link, $h$ the only sign, and there is at least one further link. In the $YY$ row deleting $s$, the sign $h$ survives with a link. In some $XX$ row it survives with $s$. Hence $h$ has a pure state on each side, so at most two on either. In the $YY$ row deleting $s$, transfer all remaining links to $M_Y$ by rule 1 with $X,Y$ exchanged. Drop $h$ and restore $s$, which is trivial on $M_Y$. This supplies $M_Y$ without $h$. The $YY$ row deleting $h$ directly gives $M_X$ without $h$. Joining both markings with $x,y$ a cherry displays all remaining links and passive labels together with $H$ and gives $XX$. This fifth admission is impossible.

Thus every active label has one or two pure states on either side, since there are at most three altogether.

#### A marked witness using all six labels

Suppose $M_X$ is incompatible, and take a minimal incompatible set $W$ in this marking. First suppose $W$ contains all six labels.

For two sign types restrict a display deleting $H$ to $X+x+y$. The split of $X$ is unblocked and its marking is precisely $M_X$. Adding this split as a binary character produces a seven-character obstruction. The six labels were compatible before adding the split, and each of their deletions now works by joining the corresponding marked display on $X$ to the trivial two-taxon side. This is forbidden.

Consider a sign type and links. Each active label has at most three states in $M_X$, so the total bound 24 permits at most three active labels. If there are three, every active label has exactly two pure states on $X$ and one on $Y$, and every passive label has five marked states. In this case $|Y|\le3$. Indeed each active label has at most one gap in $Y$, and any passive gap in $Y$ would cost at least one state on marking $X$. For the latter assertion one can represent the marker by $x$ in every passive label, so a singleton in $Y$ disappears. Singleton coverage applies in $F$.

Every sign-link pair is retained in some $YY$ row. Otherwise $E_Y$ consists of precisely that pair, and the four remaining rows admit $XX$. A sole link would be a unique blocker of one mixed placement and its row would also admit $x$ on the $X$ side. Thus a sole link is impossible. There must be three active labels, two links and a single sign $h$. Now $M_Y$ has at most four taxa and is compatible. Indeed every pair of labels there occurs in a marked display from one of the four $XX$ rows. On at most four taxa incompatibility would require two conflicting quartet splits. In the row deleting $h$, $M_X$ without $h$ is supplied by $YY$. Join the two markings with $x,y$ a cherry to give $XX$, again impossible.

Consequently for two active labels their anchors in $Y$ are disjoint. For three, they are complementary for every contrary pair. Indeed in a joint $YY$ display each sole pure state contains the other label's anchor and projects at that anchor's position. The two pure states cannot share a leaf. Thus all links have a common $Y$ taxon $w$ outside every sign anchor.

Restrict a display deleting $H$ to $X+x+y+w$. The split of $X$ is unblocked and gives $M_X$, since every link reaches $w$. Mark the other side with $z$ for $X$. It displays on the quartet $xy\mid wz$. Every link gives this pairing, each sign has $w$ outside its $Y$ anchor, and a passive label has $x,y$ together or $y$ singleton. Thus adding the split of $X$ gives a forbidden seven-character obstruction, just as before.

#### A proper marked witness

If $W$ omits a label $h$, the row deleting $h$ cannot admit $YY$ and must admit $XX$. By the two transfer rules an exception must have one of the following forms.

* Deleting $h$ leaves $y$ signs and no $x$ sign or link. Thus $h$ was the only $x$ sign or the only link.
* Deleting $h$ leaves links and no sign. Thus $h$ was the only sign.

If two distinct omissions were exceptions, there could only have been one $y$ sign and one link. A witness missing both would then consist only of passive labels, compatible by restriction to $X+x$ of the display omitting $H$. So $W$ consists of exactly the five labels other than $h$.

We obtain a compatible two-terminal table $V$ on $X+u+v$ for these five labels. In both constructions the split of $X$ is unblocked, and its marking on $X$ is exactly $W$.

* In the first case, $h$ was the unique blocker of the mixed placement with $x$ on $Y$ and $y$ on $X$. This placement opens in its row by the private graft. Mark $X+y$ using $u$ for $Y+x$ and set $v=y$. Each $y$ sign has $u$ singleton and $v$ reaching its $X$ anchor.
* In the second case, take the $XX$ display in this row, mark $X+x+y$ using $v$ for $Y$, then delete $y$ and write $u=x$. Each link now has $u$ singleton and $v$ reaching its $X$ anchor.

In either table a passive label connecting $v$ to $X$ also uses $u$ in that state. Each surviving active label has at most four states on $V$, its at most two pure states on $X$ together with the two terminal states. Marking and restriction never increase arity.

Add the binary split separating $u,v$ from $X$. This gives a six-character obstruction by the incompatibility and minimality of $W$ and the trivial marking on the two-leaf side. Restrict to a taxon-minimal obstruction on $X_0+u+v$, of size $d$ with $q$ low labels including the binary. Both terminals must remain. The marking on $X_0$ is still incompatible and is precisely the restriction of $W$ keeping its marker. Some label has $u$ singleton and $v$ nonsingleton. Otherwise $u$ represents every crossing to $X_0$, since a state using only $v$ of the two terminals leaves $u$ singleton by the unblocked split. The compatible restriction without the binary, retaining $u$ in place of the marker, would display the bad marking. This directional label is an active label whose $X$ anchor still meets $X_0$.

Return to the original family and retain the following taxa.

1. Keep $X_0$ and both original gaps $x,y$.
2. Keep one taxon of the $X$ anchor of $h$.
3. Keep one taxon of the $Y$ anchor of every active label, including $h$.

Let $a$ count the original active labels other than $h$, even those losing an anchor on restriction. Then $q\ge1+a$. They were low on $V$ and remain low on restriction, and the binary is counted separately. We have kept at most $(d-2)+2+1+(1+a)\le d+1+q\le12$ taxa. There are at least two retained taxa in $Y$. Indeed $h$ and the surviving contrary active label occur together in some $YY$ row, since $h$ is not itself in $E_Y$ and there are at least two rows in $E_Y$. Their $Y$ anchors are disjoint.

The restricted family is incompatible. Both mixed placements remain blocked by $h$ and the surviving contrary active label together. A $YY$ display supplies the impossible marking on $X_0$, by restricting its marking on the retained portion of $X$. Each passive crossing to $X_0$ uses $x$, each sign reaches its prescribed original gap, and each link keeps a representative from $Y$. Thus the marked labels on $X_0$ really are those of the binary obstruction. An $XX$ display supplies the same marking by the two transfer rules. In fact two contrary types retain both anchors and at most two pure states on the retained $X$ side, so both rules are available whenever needed. Any display would have an edge separating the two block hulls of the pivot and hence one of these four placements.

Every character deletion still works by restriction of the original displays. We have obtained a smaller seven-character obstruction with a low label, impossible. This proves compatibility of $M_X$ and, exchanging the block names, of $M_Y$.

### 7. Reconstruction for two active types

An active label is simple on a side if it has one pure state there, and complex on that side if it has two. Every active label is simple on at least one side by its arity. Deleting the only sign among links leaves just links and passive labels. This row admits both uniform placements by joining the two global markings with $x,y$ a cherry. Thus in either of the two-type cases deleting any sole representative of a type allows both positions of $x$, either by this construction or by opening a mixed placement.

#### Two bounds on simultaneous retention

Fix contrary labels $h,d$ and put $J_X=E_X-\{h,d\}$. Suppose $h$ is simple on $X$. We prove
$$
 |J_X|\le 2,\qquad
 |J_X|\le 1\quad\text{unless }h\text{ is an }x\text{ sign on }X\text{ and }d\text{ is complex there.}
$$

Suppose $|J_X|\ge2$. In each of these rows the anchor of $h$ and its sole pure state partition $X$ into two nonempty pieces in the respective regions of $h,d$. Indeed the pure state contains the anchor of $d$. Its hull avoids the part of the path from $m$ to the gap opposite the anchor of $h$ if $h$ is a sign, and avoids the entire path for a link. It therefore has a single projection at the projection of the contrary anchor. The anchor of a link also has just one projection. The pure state is confined to a single projection because it contains a leaf projecting on the forbidden path segment. Reaching a different projection would use that first projection. If $h$ is an $x$ sign and $d$ simple, the anchor of $h$ has a single projection by applying this observation to $d$.

Each other label is retained in at least one such row. Every active anchor on $X$ therefore lies in the piece of its type. No active or neutral label can have a pure state bridging the two pieces, since its path would meet $m$ already used by another state. If the earlier piece from $x$ has a single projection, no solo can bridge either. Its $x$-state reaches at least that projection, since it must meet $X$ or $Y$.

In the absence of any pure bridge, take the marked displays of the two pieces by restriction from marked $X$ keeping its marker. These are the true markings for nonpivot labels, since any state reaching the other piece also reaches the marker. The pivot is trivial on each marked piece. Pair each sign piece with its own gap and any link piece with $Y$, using the global marking of $Y$. Join the two cherries and the remaining part at a centre. The pivot displays with $Y$ pendant, each active label has one of its two spanning states confined to a cherry, and passive labels have at most one spanning state. This contradicts incompatibility.

It follows that $h$ is an $x$ sign, $d$ complex, and some solo $t$ has a pure bridge between the earlier piece $P$ (anchor of $h$) and the later one $U$. Whenever $h,d,t$ are retained in $XX$, the bridge uses $m$, so the $x$-state of $t$ reaches only $P$ and ends strictly before the first projection of the bridge. Thus $P$ has at least two projections. Its taxa lie in the two pure states of $d$, each having a single projection there by avoidance of the path from $x$ to $m$. Neither can reach $U$. Hence $P=P_1\sqcup P_2$ is precisely those two states, ordered by the $x$-state and bridge of $t$, and $U$ is the anchor of $d$.

In the global marked display on $X$ with marker $z$, the binary label $h$ exposes $U$. In $d$ the pure states $P_1,P_2$ avoid the path from $z$ to $U$. The two disjoint connections of $t$ from $z$ to $P_1$ and from $U$ to $P_2$ require two distinct attachments in that order. If both pieces were in the same off-path branch those connections would share its stem. Thus the three pieces $P_1,P_2,U$ are exposed there and we have their true marked displays, again ignoring the trivial pivot on each. Use these and the marking of $Y$ with the following order from $x$ to $y$.
$$
 x,P_1,P_2,Y,U,y\quad\text{for a sign }d,\qquad
 x,P_1,P_2,(Y,U),y\quad\text{for a link }d.
$$
Every joining cut occurs in any $XX$ display retaining $h,d,t$, by the projection orders just proved, except possibly $U$ alone for a link. This latter cut is already unblocked from the marking of $X$. In particular if $J_X-\{t\}$ contained two rows, every further label would be retained in one such row and all cuts would be unblocked. This is impossible. Thus $|J_X|=2$ and $t\in J_X$, establishing both bounds.

#### All simple sides coincide

If $h,d$ were simple on opposite sides, take $h$ simple on $A$ and $d$ on $B$. The four rows outside $h,d$ must be covered by $J_A,J_B$, so each has size two and they are disjoint. Both active labels are signs, each an $x$ sign on its own simple side. We obtain a solo $t_A\in J_A$ and $t_B\in J_B$ as above.

Consider the $BB$ row in $J_B$ retaining $t_B$. It retains $t_A$ too. The three projection groups of $B$ occur in order
$$
 x,R_1,R_2,A,V,y.
$$
But $t_A$ uses one state from $x$ to $A$, another pure state bridging its two pieces in $A$, and singleton $y$. All states in $B$ are pure and at least three are needed. A path between any two of $R_1,R_2,V$ uses a projection on the path from $x$ to $A$. This would require at least six states.

Consequently for each contrary pair the two labels are simple on the same side and complex on the other. The complete bipartite graph of contrary pairs is connected, so call the common simple side $Y$ and the other $X$.

#### The simple side forces five rows

Every contrary pair is retained together in some $YY$ row. If not, $E_Y$ consists just of those two labels. The other four rows already admit $XX$, so neither of these two labels can allow $x$ on the $X$ side. Neither type can then have a sole representative. Choose one different representative of each type. They are jointly retained in both rows, contrary to the bound of one above for a pair simple on the same side.

In a joint $YY$ display, both members of a contrary pair are simple on $Y$. The two anchors are exact complements there. Indeed each label's unique pure state contains the other anchor and has just its projection in the other region. No leaf can be in both pure states. Thus there is one common partition $Y=R\sqcup V$ into the respective anchors of the two types.

Some passive label $t$ has a pure state bridging $R,V$, or the two-cherry construction would display the family. In the full marked table on $Y$, the two active types give the binary splits exposing $R$ and $V$. The bridge occupies the branch point joining those two parts to the marker. Hence the $x$-state of $t$ misses $Y$. In any $YY$ row retaining $t$, this state uses the whole path from $x$ to the projection $m$ of $X$. For a neutral it contains $xy$, and for a solo it has to reach $X$.

If both active types survive in such a row, their anchors are $R$ and $V$. These project into different regions of the path, before, at or after $m$. A bridge from one to the other must use $m$, in conflict with the $x$-state of $t$. Thus a $YY$ row retaining $t$ deletes the sole representative of a type. We saw that this permits both positions of $x$. Every other row retaining $t$ admits $XX$. All five rows retaining $t$ therefore allow $x$ on the $X$ side, contrary to the private merger cap.

All cases have been excluded, proving the theorem.

## 14. Three blocks and a private gap

Choose a seven-character obstruction $F$ having a low character, minimising first the number of taxa, then total arity. We still have all the conclusions for the taxon minimum and at most five admissions of any ordinary one-gap proposal. Indeed if six omissions admit such a proposal, a nonadmitter would give a seven-character obstruction with a ternary by substitution. Seven admissions are impossible by the one-gap proposal lemma.

Suppose $H$ has three nonsingleton blocks and gaps $x,y$, with $x$ private. We allow $y$ to be singleton in arbitrarily many columns. A block of another label is called spanning here when it meets at least two of the three blocks of $H$.

**Claim.** Each other label has at most one spanning block. Moreover for every division of the three blocks of $H$ into two groups, some omission retaining $H$ cannot display the ordinary proposal with those two groups as blocks and singleton $x,y$.

### Reduction to a universal proposal

Let $A$ be any block of $H$ and $B$ the union of the other two. Write $D$ for the ordinary proposal with blocks $A,B$ and singleton states $x,y$. It is enough to show that $D$ cannot be admitted in all seven rows. A row is a label omission. Admission means that some display of the retained labels also displays $D$.

Indeed, if $D$ is admitted in the six rows retaining $H$, replace $H$ by $D$. The result displays on deleting any character and has lower total arity. Thus it must display, so the row deleting $H$ also admits $D$. This implication does not assume a display of $D$ can be refined into one of $H$.

In any row retaining $H$, at least two of the three blocks can be isolated from the other two by tree edges, ignoring $x,y$. To see this, grow the three disjoint hulls to a connected partition of the tree. Its quotient is a path of three vertices and both ends give isolations. Each isolation admits the corresponding proposal $D$. If some other label has two spanning blocks, both meet a common block of $H$. That block cannot be isolated in any of the five rows retaining both labels. Both remaining isolations then occur in those five rows and one of them in the sixth row retaining $H$. This would give a universal proposal.

We now assume universality and derive a contradiction. In particular **all seven** labels of $F$ are available as row indices. The label $H$ has only pure states within $A,B$, plus the singleton states $x,y$. In the arguments below it may be retained or omitted.

### Opposite placements

A placement such as $AB$ puts $x$ on the $A$ side of a separating edge and $y$ on the $B$ side. Two adjacent placements differ in just one of these choices. Adjacent gluing works at $x$. No state of $H$ can cross a fixed division assigning $y$ to one of the two sides, and in any other label a crossing avoiding $x$ would conflict with its nonsingleton $x$-state at one of the two adjacent placements. Thus when both are unblocked, joining the proper restrictions at $x$ gives both placements. This applies also on each omission.

Each position of $x$ occurs in at most five of the seven rows by the arity-three cap, using the proposal joining $x$ to that core. Each position must have a globally unblocked placement. Otherwise its two placements are blocked and each is possible in at most one row. Both are needed as the other position admits at most five rows. That other position has at least one globally unblocked placement. In the row admitting the blocked placement having this same position of $y$, gluing at $x$ gives a sixth admission of the other position of $x$, impossible.

No globally unblocked placements can differ just at $x$, by the same gluing argument in the full family. Hence exactly two opposite placements are globally unblocked. Each row admits a globally unblocked placement with the same position of $y$ as its given placement. Each of the two therefore occurs at least twice. Deleting the unique blocker of a placement, if there is just one, permits both positions of $x$ in that row.

### Mixed placements

Suppose $AB,BA$ are the unblocked placements. As in §3 of the private four-state proof, every label other than $H$ is of one of four types.

* Type $X$ for $X=A$ or $B$ has two states joining $x,y$ separately to nonempty anchors in $X$.
* A neutral has $x,y$ in one state.
* A solo has $y$ singleton and its $x$-state reaching at least one core.

All unlisted states are pure. Both types $A,B$ occur since $BB,AA$ respectively have blockers. The exceptional label $H$ has pure states and both terminal singletons.

On $A+x+y$ take the weak marking from $BA$, using $x$ for the exterior, and the strong marking from $AB$, using $y$ for the exterior. The only changes from weak to strong are joining $y$ to the $x$-state in each solo whose $x$-state reaches $B$. In particular $H$ keeps both terminal singletons. Define the versions for $B$ by exchanging core names. Each weak marking has every label deletion compatible by the row cover and removal of the extra connections. Both are compatible by minimality on taxa, since they are smaller and marking retains a low label. Each strong marking must then be incompatible or it would join the opposite weak one to display the full family.

Fix weak binary displays on both sides and arbitrary labels $h,d$ of types $A,B$ respectively. Project $A$ onto the path from $x$ to $y$. The two anchors of $h$ force at least two distinct projections. In $d$ the terminals are together, so its pure states in $A$ have one projection each, giving at most three projections. A changing solo $t_A$ must have a pure state in $A$ bridging two projections. Otherwise all changing solos could extend their $x$-states along the path to $y$. Obtain $t_B$ likewise.

If $d$ has exactly two pure states on $A$, then $h,d,t_A$ together prevent $AB$. In a strong marking $d$ requires each of these two states to project singly, $h$ forces distinct projections, and the bridge of $t_A$ forces them together. If $h$ has two pure states on $B$ as well, the list $h,d,t_B$ prevents $BA$, leaving a row outside both lists, impossible.

Consequently if any $d$ has just two pure states on $A$, every $h$ has three pure states on $B$. Its two anchors then cover $A$. In the fixed weak display they are exactly the two projection groups. Thus each such $h$ with $t_A$ alone prevents $AB$. Since $AB$ occurs twice, $h$ is unique and precisely the rows of $h,t_A$ admit $AB$. The other five rows admit $BA$. Deleting $h$ opens $BB$, giving a sixth admission of $x$ on $B$, impossible. Exchanging the sides gives the same contradiction. Hence every $h,d$ has three pure states on the opposite core, and the two anchors of each partition its own core.

For the fixed $h,d$ produce a list of at most four labels including both which prevents $AB$. If a changing solo bridges the two anchor groups of $h$, include it and stop. Otherwise the offending pure state of $t_A$ meets two distinct projections in one anchor group $P$. There are exactly three projection groups, the three pure states of $d$, say $P_1,P_2$ in $P$ and the opposite group $U$. In a strong display retaining $h,d,t_A$, the bridge forces $P_1,P_2$ together at one projection and $h$ forces $U$ elsewhere. Thus $P$ is pendant. Some label blocks this edge in the strong marking. Indeed, if none did, group the consecutive branches $P_1,P_2$ in the weak display, introducing just the new split of $P$. Every pure state of any changing solo would then have a single projection, since no such state reaches both $P,U$. The resulting tree would display the strong marking. Include one blocker to finish the list. The argument allows the blocker to be $H$.

The corresponding list preventing $BA$ also includes $h,d$. The two lists together have at most six labels, leaving a seventh row outside them. Neither unblocked placement could occur in that row, a contradiction.

### Uniform placements and markings

Let $AA,BB$ be the unblocked placements and $E_X$ the rows admitting $XX$. Here $X,Y$ denote the two cores in either order. Aside from $H$, the active labels are the two signs and links as in §4 of the private four-state proof. Passive labels are neutrals or solos. In particular in a solo every state other than its nonsingleton $x$-state and singleton $y$ is pure. Indeed a distinct block reaching both cores would cross one core cut together with the $x$-state. At least one sign occurs, since otherwise $y$ could be restored beside $x$ after its deletion. At least two active types occur because both mixed placements are blocked.

In a binary $XX$ display project onto the path from $x$ to $y$. The pendant $Y$ projects to one point $m$. The $X$ anchor of a sign using $x$ on $X$ projects strictly before $m$, because the other state uses the entire path from $m$ to $y$. The opposite sign projects strictly after $m$. A link anchor on $X$ projects at $m$, since its route to $Y$ avoids the whole path. Thus contrary anchors retained together occupy disjoint regions. The passive label $H$ has no such anchors.

Write $M_X$ for the marking of $X$. It is obtained directly in a $YY$ row. In an $XX$ row use $x$ as marker in the reverse transfer. This works for all passive labels and for $H$, where it is singleton. Call a sign with its $x$-state reaching $X$ an $x$ sign there, and similarly for $y$. Apply §4 of the private four-state proof. The $x$ signs already transfer. A retained sign with at most two pure states on $X$ permits every link to transfer. A retained $x$ sign or link with at most two such states permits every $y$ sign to transfer.

Each active label has one or two pure states in each core. Indeed if $s$ lacks a pure state in $X$, then for every contrary $d$ we have $E_X\subseteq\{s,d\}$, since their anchors must be disjoint whenever jointly retained there. Hence $d$ is unique, $E_X=\{s,d\}$ and the five other rows admit $YY$. Neither $s$ nor $d$ can allow $x$ on $Y$, so neither can be a unique blocker. This leaves only $s$ a link with further links and $d$ the only sign. Then $d$ occurs with a link in both orientations, so has a pure state in each core and at most two in either. In the $XX$ row deleting $s$, transfer to $M_X$ for all other links and the passive labels, using $d$ as the assisting sign. Drop $d$ and restore $s$ on this marking, where it is monochromatic. The row of $d$ supplies $M_Y$ directly. Join the two markings without $d$ with $x,y$ a cherry, giving $YY$ in that row, impossible. The upper bound of two pure states on either side now follows from arity.

Suppose $M_X$ is incompatible and take a minimal incompatible set $W$ of labels there. It cannot use all seven by taxon minimality. Each row outside $W$ must give $XX$ and fail reverse transfer. Thus its surviving actives are either just $y$ signs or just links. If two different omissions had this property, the active labels would be a single $y$ sign and a single link, both outside $W$. The passive labels and $H$ alone display on $M_X$ by restriction to $X+x$. Consequently $W$ consists of the six labels other than one exception.

If the exception leaves just links, take the $XX$ display, mark $X+x+y$ with $v$ for $Y$, delete $y$ and write $u=x$. If it leaves just $y$ signs, the mixed placement with $y$ on $X$ is unblocked, hence available by adjacent gluing with $XX$. Mark $X+y$ with $u$ for $Y+x$ and write $v=y$. In both cases the six labels display on $X+u+v$ with the split of $X$ unblocked and giving exactly $W$ on marking. Every passive connection into $X$ is represented by $u$, and in $H$ neither terminal has a connection. Adding the binary split gives a forbidden seven-label obstruction, since each old deletion permits the marking on $X$ and the two-leaf opposite marking is automatic. This proves both $M_X,M_Y$ compatible.

### Three active types

Fix a triple consisting of two contrary signs and one link. It is retained together in some row. Say it gives $XX$. Each member needs two pure states in $X$, since the other two anchor regions are separated by a point used by its other state. Thus each has only one pure state in $Y$. The triple cannot be retained together in $YY$.

In every $XX$ row retaining this triple the three anchors partition $X$ into three groups $R,L,T$ projecting to three individual points, in this order, with $L$ at $m$. Indeed each of the two pure states of the link has a single projection. They cover both sign anchors, so those anchors project individually and all leaves at $m$ are in the link anchor. The two pure states of the first sign must separately contain the other two anchors. Neither can contain a leaf projecting before $m$, since it would use $m$ in conflict with the second state of that sign. Thus its anchor is exactly the first group. Apply the symmetric argument to the other sign.

At $m$ the off-path branch includes $Y$, so the group $L$ need not yet be pendant separately. To obtain its marking, and those of the other groups, use $M_X$. For any one group the two other labels of the triple each have it as a pure state. Their marked anchor states connect their respective groups to the marker and together cover the hull of the complement. Hence the group's hull is disjoint from the complementary hull, so it is exposed. Its marking is the direct marking by composition.

Join the group markings with cherries $(x,R),(Y,L),(y,T)$ at a common centre, using $M_Y$ for $Y$. Besides the group boundaries and $Y$, all joining cuts occur in every $XX$ display retaining the triple by the projection order. For each label such a display retaining it exists, since there are seven rows. No joining cut is blocked, and this gives a display of $F$.

### Two active types

Use the path from $x$ to $y$ and let $m$ be the projection of the pendant $Y$ in an $XX$ display. A simple label on $X$ has one pure state there. For contrary labels $h,d$ with $h$ simple on $X$, put $J_X=E_X-\{h,d\}$. We show
$$
|J_X|\le 2,\qquad |J_X|\le1\text{ if }d\text{ is also simple on }X.
$$

If $|J_X|\ge2$, the partition of $X$ into the anchor and the pure state of $h$ gives two pieces, one in each active type's projection region. In particular the sole pure state contains the anchor of $d$ and lies at a single projection, since the other state of $h$ occupies the path at that anchor's projection. Every other label is retained in some joint row. Its active anchor, if any, lies in the piece of its type. No active or neutral can have a pure state bridging the pieces, since such a bridge uses $m$.

Suppose there is no bridge by a solo. Write $R,T$ for the anchor and pure pieces of $h$. In a binary display of $M_X$ with marker $z$, the marked binary label $h$ exposes $T$. Look along the path from $z$ to the pendant $T$. Each leaf of $R$ belongs to one of the at most two pure states on $X$ of $d$. These states avoid the path since the marked anchor of $d$ connects $z$ to part of $T$. Hence there are at most two branches of $R$ on that path. If there are two, group them by the single change of quartet topology that exposes $R$. The only new split is $R$ against $z+T$, which is unblocked. Indeed in each non-$H$ label every state crossing it must contain $z$, by absence of pure bridges. In $H$ no state reaches $z$ and at most one crosses to $T$ by the existing $T$ edge.

We now have direct markings for $R,T$ and $Y$. Pair each piece $R,T$ with its own gap for a sign type or with $Y$ for a link type, and join those two cherries and the remaining part at a centre. For every active label one of its states meeting more than one piece lies on its prescribed cherry, while the other avoids that cherry. Each neutral or solo label has at most one state meeting more than one piece. So does $H$ by the preceding paragraph and its purity in the two cores. The resulting display contradicts incompatibility. This rules out the case without such a bridge, without restricting the pure connections of $H$.

Otherwise a solo $t$ bridges the two pieces. A bridge is impossible when the earlier piece from $x$ has a single projection, since the $x$-state of $t$ reaches at least that projection. Thus $h$ is an $x$ sign and $d$ has two pure states on $X$. Indeed a link anchor has just one projection, and if $d$ were simple then the anchor of $h$ would also have just one projection.

Use the argument of §7 of the private four-state proof. In each joint $XX$ row retaining $t$, its $x$-state ends in the earlier piece $P$ strictly before the bridge. Hence $P$ has two projections. It consists of the two pure states $P_1,P_2$ of $d$, in the order fixed by the $x$-state and the bridge. The later piece $U$ is the anchor of $d$. On $M_X$ with marker $z$, the label $h$ exposes $U$, while $d$ confines $P_1,P_2$ to individual off-path branches between $z$ and $U$. These branches are separate and in that order from $z$, by the disjoint connections in $t$ from $z$ to $P_1$ and from $U$ to $P_2$. This supplies the three true markings even for $H$. Join in order $x,P_1,P_2,Y,U,y$ if $d$ is a sign or $x,P_1,P_2,(Y,U),y$ if it is a link. All joining cuts beyond marked boundaries occur in each joint $XX$ display retaining $t$. If $|J_X|\ge3$, there are at least two such rows so every other label, including $H$, is retained in one. The resulting display is impossible. This proves both bounds.

Contrary labels cannot be simple on opposite sides. Otherwise the two joint sets of rows together cover at most four of the five rows outside those labels. Thus all actives are simple on a common side $Y$ and have two pure states on $X$. Every contrary pair is retained together in some $YY$ row. Indeed otherwise $E_Y$ consists just of that pair. All five other rows admit $XX$. Deleting the only representative of a type permits both positions of $x$, by unique blocking or the cherry construction for deleting the sole sign among links. Thus each type has a further representative. Those two representatives are retained together in both $YY$ rows, contradicting the bound of one.

Consequently the anchors on $Y$ of each contrary pair are complementary, by the two single projections in a joint $YY$ row. This gives a common partition of $Y$ into its two exposed pieces in $M_Y$. Unless some neutral or solo $t$ has a pure bridge between them the two-cherry construction works again, with a possible bare bridge of $H$ harmless as before. The bridge occupies the branch point in $M_Y$, so the $x$-state of $t$ misses $Y$. In any $YY$ row retaining $t$ this state uses $m$, now the projection of $X$. If both active types survive, their two complementary anchors project into different regions separated by $m$, possibly with one anchor projecting at $m$ itself. The pure bridge would also use $m$, a contradiction. Thus a $YY$ row retaining $t$ deletes the sole representative of one type, which permits both positions of $x$. Every other row retaining $t$ admits $XX$. All six rows retaining $t$ therefore allow $x$ on $X$, exceeding the arity-three cap.

This excludes every universal proposal under consideration and proves the assertion.

## 15. Private pairs with matching states

Consider a character-minimal obstruction on seven labels, with at most five states in each character. Assume $n\ge13$, minimality under deletion of taxa and the split cap of five. A private gap is a taxon that occurs as a gap in exactly one label.

We will use a witness for any nontrivial split. By the cap, some omission does not admit the split. Replace the label deleted in that omission by the split. The new family is incompatible. A minimal incompatible subfamily must include the split, since the old labels alone have a display. It also includes each label whose omission admitted the split, since omitting such a label gives a display even with the new split. Chapter 5 excludes a seven-label obstruction containing a binary split. Thus the split and at most five old labels suffice.

### The private merger cap

Suppose a private gap $x$ in column $i$ could merge into a block in at least five retaining omissions. In the family with this merger every five columns are compatible, since a set containing $i$ misses at least one admitting label. Now $x$ is a nongap in every column. On the taxa except $x$ join members of each state avoiding $x$ by a clique in the colour of that column. By the colour compression argument in Chapter 2 this graph is disconnected.

Take a smallest component $P$. In each admitting display and in a display omitting $i$, the restrictions to $P+x$ and its complement augmented by $x$ can be joined at $x$, preserving the display. Only the state containing $x$ in any column may span the join. Making $x$ pendant there exposes the split with side $P+x$. Splitting $x$ off as a singleton restores $i$ when needed. This split has at least two leaves on each side, and is exposed in at least six different omissions, impossible. Thus each private gap can merge into any prescribed block at most four times under the stated hypotheses. The compression argument is due to mocca95, desk note 21572.

### Two private gaps that agree elsewhere

We use two observations.

**Closed cuts.** Fix a distinguished taxon $y$ in any compatible family. If a split crosses no block avoiding $y$, it can be exposed in a display of the family. Indeed only the state of $y$ in each label may cross. On the side missing $y$ use $y$ itself for the marker, and on the side containing $y$ use a second leaf attached beside it. Whenever the marker should be a singleton, split it off. The marked displays thus obtained can be joined.

**Private crossings.** Suppose a block of a second label spans both blocks of an ordinary owner. A different state of that label containing the owner's private gap cannot meet either of the owner's blocks. Indeed, in the six retaining omissions each of the two assignments of the private gap must be possible at least twice, by the cap of four on the other. Thus each assignment is possible with the second label retained. If the second state met one block, assignment to the opposite one would force two states of a single label across the same separating edge.

Call a private gap of an ordinary label a representative. Two representatives agree if they belong to the same block at every character where both are nongaps.

Take agreeing representatives $x,y$ of distinct owners $P,Q$. Write $A,B$ for the blocks of $P$ with $y$ in $A$, and $C,D$ for those of $Q$ with $x$ in $C$. A row means a display after omitting one column. A failure is an omission allowing no display exposing the cherry $x,y$.

Both owner omissions admit the cherry, by reattaching one representative beside the other. In a row retaining both, the cherry is possible exactly when $x$ can join $A$, equivalently when $y$ can join $C$. For example after merging $x$ into $A$, every nonsingleton block containing $y$ contains $x$, so reattach $y$ beside $x$. Conversely a separator of $A,B$ in a cherry display puts $x$ on the side of $y$, since both blocks are nonsingletons. The nontrivial split cap of five forces at least two failures.

In any failed row choose the sides $S,R$ of two separating edges, with $A$ inside $S$ and $B$ outside, $C$ inside $R$ and $D$ outside. Thus $x$ lies outside $S$ and $y$ outside $R$.

Every retained label other than the owners has an $x,y$ block crossing $S$ and $R$. Each of its other blocks stays on one side of each cut. Now $D$ must cross $S$. Otherwise no retained block avoiding $x$ crosses $S$, hence none crosses $S$ enlarged by $x$. The closed-cut lemma allows this enlarged side and gives the forbidden merger into $A$. Thus $C$ stays outside $S$. Likewise $B$ crosses $R$ and $A$ stays outside $R$. The two chosen positive sides are disjoint. Indeed $x,y$ lie in opposite difference cells and a point of $D$ outside $S$ lies outside both. Intersection of the two positive sides would violate split compatibility.

### At most two failures by majority

**Two different taxa cannot move in the same direction.** Suppose $u,v$ are both in one selected side $S$ and both outside another selected side $S'$ for the same owner. They are distinct gaps of $P$ besides $x$, so these three exhaust the gap set. A point of $D$ outside $S$ is then in $B$. A point of $D$ inside $S'$ is in $A$. Any point of $C$ besides $x$ is outside $S$ and therefore in $B$. This contradicts the private crossing rule. The block $D$ spans both cores of $P$, while the different state $C$ contains $x$ and meets $B$. The same argument applies at the other owner.

Assume three distinct failed rows. Form $S_*$ from the taxa lying in at least two of the three chosen $S$ sides and define $R_*$ similarly. The sides remain disjoint because each of two majorities among three rows has a common index. Each contains its required block and misses the other block.

Consider any external label, meaning any label other than $P,Q$. It survives in at least two rows. Any one of its blocks avoiding the cherry lies wholly on one side of each of the corresponding $S$ cuts. It cannot be inside in one of those rows and outside in another. The block has two different points and both would move in the same direction. Thus the block stays wholly on one side of $S_*$, since its side in two such rows decides its majority. The same holds for $R_*$.

The external family has a display, by deleting the two owners. Root at $y$ and use the closed-cut lemma to adjoin the binary split of $R_*$. Use it again at the same root for $S_*$. The only block of the newly adjoined binary label avoiding $y$ is $R_*$, disjoint from $S_*$. Both additions therefore work together. The resulting display satisfies $P,Q$ as well, a contradiction. There are exactly two failures.

### The five positive rows

Let $H$ be the labels corresponding to the other five omissions. The cherry split has an incompatible witness with at most five old labels, by the short split witness theorem. It must use every label of $H$, since each corresponding omission admits the split. Thus adjoining the split to $H$ is impossible.

In $H$ merge $x$ into $A$ at $P$. The result is a five-label obstruction. A display would give the cherry. Each deletion of a different label displays by the corresponding positive omission, and deletion of $P$ works by original minimality. The same holds for the other owner.

There is a multiple in $H$ whose state of $x,y$ misses $B$. Otherwise all multiples in $H$ apart from the pivot have their root state at $x$ meeting both $A,B$. They all meet $A$ at $y$. The rooted mixed witness for the five-label obstruction has at least five requests by character minimality and at most five by the growth bound. Its reversal at the pivot is free by the display of the original $H$. Here the mixed witness is obtained as in Chapter 3, and the single reversal contradicts the gap-cover lemma in Chapter 2. Likewise some multiple in $H$ has its $x,y$ state missing $D$.

A tuple class consists of all taxa that are nongaps in every multiple, with a prescribed block in each. An ordinary label splits a class if its two blocks both meet that class. Neither owner can split such a class. If $P$ did, the first of these multiples would have another state spanning $A,B$. Its $x,y$ state misses $B$ but meets $A$, contradicting the private crossing rule. Exchange the owners for $Q$.

### Disjoint owner gaps

Some taxon changes sides between the two failed rows. Otherwise each of the two common cuts keeps whole every external block avoiding the pair, since each external label survives at least once. The same two closed-cut insertions give a full display.

Exchange owners and rows so $z$ lies in $S$ and outside $S'$. It is a gap of $P$. If the owners have disjoint gap sets, $z$ is a nongap of $Q$ and lies in $D$, since $C$ stays outside $S$. Choose the multiple in $H$ whose $x,y$ state misses $D$. It survives in both failed rows. A nonsingleton state of this multiple containing $z$ would be different from the $x,y$ state. It would have to move as a whole, contrary to the two-taxa observation. Thus $z$ is a gap of this multiple. This is the pair rule, with the supplier restricted to the five positive labels.

## 16. The census for seven characters

Suppose a seven-character obstruction exists with a low label. Choose one with fewest taxa, then least total arity, among **all** such obstructions. The preceding exclusions leave types $42,52,53,54$, with at least one $42$. All $42$ gaps are shared, every taxon is a gap somewhere and $n\ge13$. Each nontrivial split and each ordinary proposal of arity three has at most five admissions. For the latter, seven are impossible by the one-gap lemma, and six would give a seven-label obstruction with a ternary by substitution.

Merging any gap into any other state of its own label is impossible in at least one of the six omissions retaining that label. Otherwise the merged table is incompatible, since a display would allow us to split off the singleton, and every deletion displays. A low label remains and total arity decreases. A merger involving a private gap must fail at least twice by the private merger cap. That proof also works for a merger of two gaps, since the private gap becomes a block entry.

Refer to a private gap of an ordinary character as a representative, and to the character as its owner. We use the preceding pair argument for distinct such owners and the supplier lemma of Chapter 3.

### Census

Write $r$ for the number of multiples. The total number of gap occurrences is at most $20-r$ and covers all $n$ taxa. Both gaps of a chosen 42 are shared, so $n\le18-r$. If $r=0$, there are at least $2n-20>0$ private gaps since each taxon without one needs at least two gap occurrences. Each private gap is ordinary and needs a multiple by the supplier lemma, a contradiction.

For $r>0$, consider the tuple classes defined by the states in all the multiple labels, on the taxa that are gaps in none of them. The display of the multiples bounds the number of tuple classes by
$$Q=1+\sum_{T\ {\rm multiple}}(b_T-1),$$
where $b_T$ is the number of blocks. Restrict to the rows nongap throughout the multiples, grow each column's block hulls to a connected partition of the tree and cut the separating edges. For each tuple class use the display of the ordinary labels restricted to that class, and cut once for each label splitting that class, that is, having both of its blocks meet the class. An ordinary label cannot split two classes by the four-intersection rule. With a set $I$ of splitters there are at most $Q+|I|$ resulting parts. Within a part no two representatives are in different blocks of a label, so same-owner representatives are impossible. Three different owners are impossible as well. In each omission display retaining the first owner, reattach its representative at the median of the three leaves. In every retained label a common block of at least two of the three contains the median in its old hull, so apart from the new pendant edge each affected hull stays inside its old hull. This merges the first representative with the block containing the other two, on all six omissions.

Thus at least $p-Q-|I|$ disjoint pairs are necessary, where $p$ is the number of representatives. By Chapter 15 both owners in each such pair lie outside $I$. If their gap sets are disjoint, at least one owner must share a gap with a multiple. A label can occur at most as many times as its number of private gaps. The procedure called `splitters` in `profiles.py` tries every subset $I$, then every multiset of the required number of pairs with those incidence bounds. If the required number is nonpositive, no pair test is needed. This is a necessary condition for the true $I$, since any excess pairs can be dropped. There is no use of the supplier lemma here. In particular the profiles at $n=17$ are discarded before any SAT check.

#### A shorter test for retaining a profile

Put $k=7-r$, the number of ordinary labels. A profile admits **some** splitter set in this count precisely when
$$
p\le Q+k.
$$
Indeed this inequality allows us to take every ordinary label as a splitter in the count. It does not say that all of them can split classes in a table.

For the converse, suppose $p>Q+k$ and take any proposed splitter set $I$ passing the count. Let $m$ be the number of pairs used and $s$ the number of owners in those pairs. These owners are outside $I$ and exclude at least one low label, which has no private gap. Hence $s\le k-|I|$, $s\le k-1\le5$ and
$$
m\ge p-Q-|I|>s.
$$
Of the $s$ owners, let $t$ have three private gaps and $u$ have at most two. Two owners with three private gaps cannot pair. Their gap sets are disjoint and neither shares a gap with a multiple, contrary to Chapter 15. Thus $m\le2u$ and $2m\le3t+2u$. Since $m>t+u$, we need $t\ge2$ and $u\ge t+1$. This forces $t=2$, $u=3$, $k=6$, $r=1$ and $m=6$. But then $p\ge12$, $Q\le4$ and $|I|\le1$, which would require at least seven pairs. This proves the test. The formula in Chapter 17 still uses the finer test for the actual splitter set.

Let $\ell$ count labels of type $42$ and $f$ those of type $54$. There are $d=21-\ell-r-f-n$ excess gap occurrences. At most $d$ taxa are shared gaps, and at most $2r-f$ are private gaps of multiples. Consequently
$$
2n-21+\ell-r+2f\le p\le Q+k=8+r+f.
$$
Thus $2n\le29-\ell+2r-f$. Together with the earlier bound this gives
$$
n\le\min(18-r,14+r)\le16.
$$

The lower estimate also gives $p\ge1$, since $n\ge13$, $\ell\ge1$ and $r\le5$. This justifies rooting at a private gap of an ordinary label in the encoding.

#### The endpoint at sixteen taxa

For $n=16$ we must have $r=2$, $\ell=1$, $f=0$, $d=2$ and $p=10$. The two shared gaps are exactly those of the low label. Each occurs twice, both times at ordinary labels, since all four gap occurrences of the multiples are private. The other occurrences of the two shared gaps lie either in one or in two labels of type $52$. The four such labels therefore have private counts $1,3,3,3$ or $2,2,3,3$. Their gap sets are pairwise disjoint and none shares a gap with a multiple. Chapter 15 forbids every agreeing pair of representatives. As $10=p=Q+k$, all five ordinary labels split classes, there are exactly five classes, and each contains a representative. Indeed the cuts divide the classes into at most ten nonempty parts, each containing at most one representative.

We use a general consequence of splitting. If an ordinary label $i$ splits a tuple class, then for **each** multiple the block containing this class meets both blocks of $i$. For any private gap $x$ of $i$, Chapter 3 gives a multiple whose block at $x$ misses at least one block of $i$. In that multiple the block at $x$ differs from the one containing the split class. The private crossing rule of Chapter 15 therefore forces the entire block at $x$ into the gap set of $i$.

Here every representative consequently belongs to a block of size at most three in some multiple. Each of the four owners needs such a block, and blocks serving different owners are distinct because their gap sets are disjoint. Each multiple has three blocks covering fourteen taxa, so at most two blocks have size at most three. There are therefore exactly four such blocks across the two multiples, one per owner, and one larger block in each multiple. Every representative lies in its owner's small block and in the larger block of the other multiple. These give at most four distinct tuples containing representatives, contradicting the five required above. We retain both sixteen-taxon profiles as redundant checks in the census and the formulas.

#### One multiple at fifteen taxa

If $n=15$ and $r=1$, equality in the size bounds forces $\ell=1$, $f=0$, $p=9$, $Q=3$ and $k=6$. All four shared gaps occur twice each, only in ordinary labels. Indeed the two gaps of the unique multiple $T$ must be private, and the number of shared gaps must attain $d=4$.

Let $m$ count the parts containing two representatives in the actual division of the tuple classes. Then $m\ge p-Q-|I|=6-|I|$. Only nonsplitters can supply pairs. Each such owner in a pair must share a gap with the other owner by Chapter 15, since neither can share one with $T$. Thus each supplies at most two representatives, giving $m\le6-|I|$. Equality forces every nonsplitter to have two private gaps and to supply both to pairs. We also have equality in the bound on the number of parts, so the three blocks of $T$ are precisely the three occupied tuple classes and each contains a representative.

Every block of $T$ containing a splitter's representative has size at most three by the preceding consequence of splitting. Consider any remaining block. It contains a nonsplitter’s representative, so by equality that representative belongs to a pair. Write $x,y$ for the pair and $P,Q$ for its owners. Write $G_P,G_Q$ for their gap sets. Each owner has two private gaps and they share their one remaining gap $z$. Use the notation $A,B,C,D$ of Chapter 15, with $y\in A$ and $x\in C$. In a failed row the two positive sides are disjoint, hence $A\cap C=\varnothing$. Neither owner splits the block of $T$ containing $x,y$, so it lies in $G_P\cup G_Q$, of size five.

If this block has size five, both private gaps of $P$ lie in $C$ and both private gaps of $Q$ lie in $A$. Hence $D$ misses $G_P$ and $B$ misses $G_Q$. In a failed row $D$ crosses the chosen side containing $A$ and $B$ crosses the chosen side containing $C$, so $A\cap D$, $B\cap D$ and $B\cap C$ are all nonempty. By Chapter 15 there are exactly two failed rows for this cherry and hence three admitting rows retaining both owners. In one of these choose a cherry display. Neither edge separating an owner's two blocks can cut the cherry, since each block has at least two taxa. The positive sides must now both contain the cherry, so all four intersections of the separating splits would be occupied, impossible.

Every block of $T$ thus has size at most four, too few to cover thirteen nongap taxa. We keep these profiles in the calculation as well.

#### Enumerating the profiles

For a profile with $d$ excess gap occurrences above $n$, a repeated row at $a$ labels costs $a-1$ units of $d$. The census places repeated rows in order of nondecreasing multiplicity. A particular label still needing $k$ repeated occurrences needs at least $k$ units. The low labels together need at most two such occurrences per unit. All unspent gap slots are private once $d=0$. Sorting the labels and minimising over permutations of repeated names identifies profiles. At an intermediate step the next minimum multiplicity is also retained in the key. Permuting equal-shape labels and renaming shared rows preserves all completions.

The low label and $n\ge13$ imply $r\le5$. In the following table, “before” counts the distinct gap profiles without type $55$ before the splitter test. In the “after” columns, 3 and 4 refer to the maximum number of blocks, not arity. The additional $55$ option in the generic profile generator is ignored. Profiles are indexed by the sorted list of triples (number of blocks, number of gaps, indices of shared gaps). For example `22ab` denotes a $42$ with both gaps shared, at rows $a,b$. Bare `32` denotes a $53$ with both gaps private.

| $n$ | $r$ | Before | After, max 3 | After, max 4 |
|---:|---:|---:|---:|---:|
|13|1|3,203|2,660|416|
|13|2|1,439|1,142|296|
|13|3|324|253|71|
|13|4|40|33|7|
|13|5|4|4|0|
|14|1|712|399|54|
|14|2|265|210|47|
|14|3|44|37|7|
|14|4|5|5|0|
|15|1|140|16|0|
|15|2|39|25|4|
|15|3|5|5|0|
|16|1|24|0|0|
|16|2|5|2|0|
|17|1|4|0|0|
|Total||6,253|4,791|902|

This preliminary filter retains 5,693 profiles on thirteen through sixteen taxa. We use a single Boolean formula for each retained profile, including those already excluded analytically.

There is an additional check at fifteen taxa. The single-multiple argument above covers sixteen profiles. For the other 34, `fifteen/` enumerates supports of the multiple tuples, allocates ordinary cuts and extends to complete tables. Of 536,040 tables counted with search multiplicities, none passed the necessary connectivity test at every taxon. This calculation uses the earlier structural lemmas and is separate from the formula checks.

## 17. Boolean certificates for seven characters

The files `allcuts.py` and `systems.py` specify the clauses. We prove the implication needed for an exclusion. If the minimum described in the census exists, its corresponding formula is satisfiable. Auxiliary disjunctions and conjunctions use both directions of equivalence. The variable numbered one is fixed true and negative one denotes false.

### Encoding the table

Use one Boolean variable for each choice of block at each nongap entry, with exactly one choice required. Each block must have at least two rows. Number blocks by first appearance and order rows of the same gap pattern lexicographically by their entries. We justify these conventions together with the extra symmetry tests below. A row $t$ whose gap owners contain those of a different row $u$ must disagree with $u$ at some jointly nongap entry. Otherwise restore $t$ beside $u$ after deleting $t$. Contact of two blocks means they contain a common taxon. Two blocks in either of two labels cannot have all four contacts with each other by pairwise compatibility.

For every gap $x$ of $i$ and every target block $B$ of $i$, some other block containing $x$ must be disjoint from $B$. Otherwise in any omission display retaining $i$, all remaining such block hulls meet each other at $x$ and each meets the hull of $B$. A common point exists by Helly for subtrees. For a quick proof, root the tree and choose the deepest among the highest vertices of these subtrees. This vertex lies in each other subtree by considering a path from the root to an intersection point. Reattach $x$ there to get the forbidden universal merger. The condition includes multiple pivots.

At each gap $x$ of $i$ the graph on the other taxa joining members of states avoiding $x$ is connected. Otherwise use a display for each component plus $x$, by taxon minimality, and join the displays at $x$. Contracting the blocks of $i$ leaves one vertex per remaining state of $i$. For every nontrivial division of these vertices some block of a different label must avoid $x$ and meet both sides. The formula checks every division once.

If another label has a block crossing both blocks of an ordinary pivot, any different state in that label containing a private gap of the pivot lies wholly within the pivot gaps. Otherwise the pivot gap would have a prescribed position in all five omissions retaining the two labels. A separating edge witnessing the other position would be crossed twice by the other label. This contradicts the cap four.

The formula tests the supplier lemma directly at each private ordinary gap. It also defines the actual splitter indicators using ordered pairs of nongap entries from a single tuple class. Every splitter must be crossed by every multiple and the set of splitters must be among those retained by the census. The pair lemma is imposed for all private representatives from different owners, whether or not their pair is selected in the tuple count.

### Additional conditions on ordinary labels

For every omission choose on one display an edge separating the two blocks of each retained ordinary label. These full splits are pairwise compatible, and at most one block of each retained multiple crosses a given split. Over the six choices for a fixed ordinary pivot, a private gap is on a prescribed side at most four times and any gap at most five times. These chosen splits need not certify every admission.

Consider any placement of all gaps of an ordinary pivot on the two sides of its blocks. It is a full split. For either side call a label active if at least two of its original blocks meet the side. There must be a side $R$ with both properties below.

1. Every nonpivot label whose omission chose this placement is active on $R$.
2. For every exterior taxon $t$ there is a nonpivot label active on $R$ having a crossing block missing $t$.

If a nonpivot label has two crossing blocks, choose either side. Such a label must be deleted in any omission displaying the placement, and at least one of its two crossings misses $t$. Otherwise apply the marked-side principle. At least one of the two marked tables of the other labels is incompatible, since gluing them across the split would also display the pivot. Take an incompatible side $R$ and a character-minimal witness on it. Every omission displaying the placement deletes a witness label. Each witness label is active on $R$, since marking cannot turn an original singleton state in $R$ into a block and a label with at most one block imposes no constraint. If for some exterior $t$ every crossing of the witness met $t$, restricting to $R+t$ would give a marked display, using $t$ as the marker. Where there is no crossing, $t$ is already a singleton in the restriction. This is a proper restriction because the exterior includes the other nonsingleton block. These arguments prove both conditions, which the formula tests for all placements including those never chosen.

### Display clauses

First consider a certificate of incompatibility of the **full** family. Root at the first leaf. For each label choose a linear order of its blocks, first putting the root block if the root belongs to one. For each later block $U$ require a rooted clade containing $U$ and avoiding the union $R_U$ of earlier blocks of its label.

These requirements can be met for some product of orders exactly when the family displays. Given a display, order the block hulls by increasing depth of their highest vertices. The clade below the highest vertex of a later hull cannot contain a point of an earlier block, since the earlier hull would pass through that vertex. Conversely the specified clade for the later of any two blocks separates their hulls. Singleton states are automatic.

For a fixed product, there is no display respecting the clade requirements exactly when some nonempty selection of later blocks has connected intersection graph and each selected $R_U$ meets the union of selected blocks. Indeed among the clades of a connected selection a maximal clade contains the whole union. Conversely, in each component choose a block $U$ whose $R_U$ misses that component's union, prescribe the union as its clade, remove $U$ and recurse on the remaining components. If there is no forbidden selection this procedure cannot get stuck, and gives nested or disjoint clades avoiding the root taxon.

The clauses therefore require a forbidden selection for every product. Each label must occur in some selection. Indeed choose the orders from a display of its omission and extend them over this label. Every forbidden selection for this product must use the omitted label. Taking a single selection for each product thus suffices for all the occurrence requirements.

The contact graph has edges when two blocks intersect. The root of a connectivity certificate is constrained to be the selected vertex with least index. For every pair of vertices encode which comes first in a separate order. On each triple forbid both directed cycles. In a tournament this makes the order transitive, since failure of transitivity gives a three-cycle. Every selected vertex other than the designated root must have an earlier selected neighbour. Following these neighbours leads to the root, proving connectivity. Conversely a connected selection permits this order by sorting selected vertices by distance from the designated root, breaking ties arbitrarily and putting all other vertices last. The order is independent of the orders of states within characters. The conjunction with the earlier-state requirement does not impose any relation between them.

### One additional character

A split separates the whole taxon set into two nonempty sides. A block crosses a split when it has taxa on both sides. Two splits are compatible when at least one of their four intersections is empty. A pairwise compatible system of splits has a displaying tree. For example orient the sides away from a fixed leaf and make their nested or disjoint sets the clades of an inclusion tree, adjoining leaves as necessary. Ignore duplicate splits.

**Insertion lemma.** One more character can be displayed while keeping all the splits in such a system exactly when none of the splits is crossed by two of its blocks.

Necessity follows from disjointness of the state hulls. Conversely take the tree with just the prescribed internal splits. No two hulls of the new character share an edge. At a vertex shared by hulls, the sets of incident edges used by these hulls are disjoint. Replace the vertex by a small tree grouping each such set on its own branch, and resolve remaining high degrees arbitrarily. All old edges survive while the different hulls now occupy disjoint vertices. This construction applies at all shared vertices. A singleton state at a labelled leaf is harmless.

The assertion is about adding a character to prescribed **splits**. It does not assert that arbitrarily many characters can be inserted one by one without creating new splits to check.

### Label deletions

Fix the omission of $h$. For each retained label $i$ with $b$ nonsingleton blocks, grow the $b$ disjoint block hulls in a display to connected cells partitioning the whole tree. In particular each singleton taxon of that label is assigned to exactly one such cell. Its own singleton state is still permitted at the leaf. Contracting the cells gives a tree with $b$ labelled vertices. Each of its $b-1$ edges prescribes a full split of the taxa into unions of cells.

Conversely, keeping just these full splits forces the display of the character on every refining tree, as any two blocks are separated by at least one of the splits. Thus these certificates for all retained labels together must be pairwise split-compatible, and they suffice to witness the display. Certificates can differ freely between omissions.

The function `trees` constructs every quotient tree by deleting a leaf and putting it back in every way. There are $1,3,16$ trees for $b=2,3,4$ respectively. `quotient` records each edge by its smaller side as a bit mask on the blocks, using the lesser mask at ties. The active masks in the formula must be precisely the edges of a permitted tree. For two blocks the split is the ordinary split already chosen by the main encoding. The mask of its first block is used. The four-intersection check for two ordinary labels is done there as well.

The predicate `pos` says a taxon is in a specified union of completed cells. The predicate `hit` tests intersection of such a side with a union of original blocks of another label. This uses contacts supplemented by assignments of the first label's gaps. The predicate `joint` also adds assignments of the second label's gaps, so it tests intersection for two completed sides. Their four intersections give the compatibility clauses. In particular any crossings of two **original** blocks with an active split of another retained character are impossible.

### Missing admissions

For each omission $h$, at least one chosen split is crossed by two original blocks of $h$, or insertion would display the full family. For any different label $j$ discard $j$'s certificate and retain the other five systems. A merger in $j$ works in this row unless some retained split is crossed by two blocks after the merger. Before the merger at most one block of $j$ crosses each of those splits.

* For a gap $x$ merged into a block $U$, a failed admission thus requires a split crossed by another block of $j$ which separates $x$ from at least one member of $U$. Also, the selected assignment of $x$ at $j$ cannot already be to $U$.
* For two gaps $x,y$ merged together a failed admission requires a split crossed by some block of $j$ and separating $x,y$.

Both kinds of merger require at least one failure across the six retaining omissions. Otherwise we have a smaller total arity obstruction, since splitting off the singleton again can only weaken the requirement and a low label remains. If at least one merged gap is private, we need two failures. This follows from the private merger cap above. The same compression and gluing proof works for any pivot, including when the target is a singleton. The merged private taxon is now in a block in every label. Five admissions would make the merged family 5-local, giving a disconnected graph of cliques avoiding that taxon. Gluing at the taxon gives a common split in the five rows and in the pivot omission, exceeding the split cap.

### Splitting the blocks into two groups

For type 54 take any division of the four original blocks into two nonempty groups. For type 53 with at least one private gap do the same with the three blocks. In each case keep the gaps as singleton states and make each group a single block. Call this ordinary proposal $D$.

In the 54 case $D$ has arity three and has at most five admissions by the ordinary proposal rule. In the 53 case at least one of the six retaining rows fails to admit $D$ by the three-block result with one private gap. We also impose its consequence that in each other label at most one state can meet two or more of the three blocks.

For any row failing to admit $D$, the corresponding group cut is absent in $j$'s own selected quotient tree. Moreover, a selected split from a **different** retained character must be crossed by both groups. To see this, first discard the certificates of $j$ and suppose there is no such crossing. Insert $D$ into the remaining split system and retain from the resulting tree just the old splits and an edge separating the two groups. The new edge crosses no original block of $j$, and each old split crosses at most one. Now insert $j$ again. This second insertion gives a display of the original row together with $D$. The two insertions are necessary here, since a chosen two-against-two edge of $j$ could itself conflict with another grouping.

The formula records necessary conditions on failed admissions, without asserting that a witness of a double crossing in a particular chosen display implies failure in every display.

### Symmetry and controls

Index rows in the prescribed order of gap patterns. Among equivalent tables maximize lexicographically the bit list indexed first by row $t$, then by label $i$, then by earlier row $s<t$, recording agreement in $i$ when both rows are nongaps there. Rename blocks within each label by first appearance. Rows of the same gap pattern are now automatically in increasing lexicographic order. Indeed if the earlier row had a larger state at their first difference, exchanging the rows would improve the bit for the earliest occurrence of the smaller state, which necessarily precedes them both. No earlier bit would change. A repeated row is already excluded by the domination test.

For any equal-type labels with the same set of shared gaps one may interchange the labels and simultaneously interchange their corresponding private rows, without changing the incidence profile. The chosen bit list must compare favourably to this interchanged list. The clauses impose these pairwise comparisons. Equal prefixes allow the next comparison and the first strict advantage ends the requirement. No assumptions on the representatives of other orbits are needed.

The insertion test in `insertion_check.py` enumerates every unrooted labelled binary tree through seven leaves, takes all subsets of its internal splits and compares a direct hull computation on every refining tree to the double-crossing criterion for every partition. There are 2,462,824 pairs of partial systems and partitions for four through seven leaves. `table_check.py` separately pins all entries for 528 sampled tables on five through eight taxa and compares the two unrestricted encoders with binary-tree enumeration. It includes 200 character-minimal obstructions, 128 compatible families and 200 incompatible families having a proper incompatible subfamily. The eight-taxon sample always has a four-block character. The test uses at least three labels and excludes dominated rows to respect the common preliminary filters. Neither unrestricted test imposes the hypotheses about admissions at a seven-label minimum.

### Conclusion of the reduction

For every profile surviving the census an unsatisfiability certificate now suffices. No search for a labelled tree on thirteen or more leaves is required here. The split systems witness compatibility in the omissions. The independent rooted conflicts witness incompatibility of the whole family. The additional clauses above are all necessary for a minimum with the prescribed gap placements.

Given the negative results of the checks described in the computational appendix, there is no such minimum. Hence in every obstruction of seven labels with at most five states per label, **all seven labels have arity five**. This conclusion does not assume such an obstruction is minimal under taxon deletion.

## 18. Families of eight or more characters

The argument uses two main inputs in addition to the preliminary lemmas of Chapter 2. In particular, the counts in Chapters 19 and 22 use the lower bound of 24 on total arity in a six-character obstruction, established using Chapter 4.

1. **Seven-character arity.** In any character-minimal incompatible family of seven characters with at most five states each, every character has five states.
2. **Small taxon sets.** On at most twelve taxa there is no character-minimal incompatible family of eight or more such characters.

The first input does **not** rule out seven-character obstructions. The cyclic example has five states in each character. Our aim here is to rule out a larger obstruction. The argument does not require an upper bound on the number of taxa in a minimum.

Choose a 7-local incompatible family $F$, minimising first its number $k$ of characters, then its taxon count $n$, then its total arity. Each label deletion and each taxon deletion restores compatibility. We use $k\ge8$, $n\ge13$ and the singleton coverage, marking, rooted conflict and small table lemmas from the preliminaries. A proposal is admitted in an omission if a display of that omission can display the proposal as well. A row at a pivot $H$ is one of the $m=k-1$ omissions retaining it.

### A five-admission rule

Suppose a proposal of arity at most four is not admitted on deleting $h$. Replacing $h$ by it gives an incompatible family. Any incompatible subfamily includes the proposal and all labels whose omissions admitted it. Indeed, an admission at an omitted label would witness a display without that label. If total arity decreases, there must be an incompatible subfamily of size at most seven by minimality. Its character-minimal witness has at most six labels by the first input, so there were at most five admissions. The same conclusion holds for equal arity if the new family cannot itself be a minimum.

In particular any merger of a singleton with another state has at most five admissions. The modified family is incompatible because a singleton can be split off in any display. The pivot omission cannot admit the merger.

There is no binary label. Otherwise pairwise compatibility gives an unblocked split and some marked side is incompatible. Its other $k-1$ labels are all essential by the omissions retaining the split. It has fewer taxa, so $k-1=7$ by minimality. Each of its characters still has arity five. Thus in every original nonpivot character the exterior of that side is monochromatic. When a state crosses, all five states must still occur in the side, so the exterior can contain only that crossing state. With no crossing just one exterior state is lost. The exterior has at least two taxa, contradicting singleton coverage.

No nontrivial split can be admitted in all omissions. Both marked sides would be 7-local on fewer taxa, and could be joined. Thus every such split has at most five admissions by replacement.

The ordinary one-gap proposal lemma now applies. For either full split take a nonadmitting label and use substitution to obtain a witness with at most five old labels. A universal one-gap proposal would have $k$ admissions and an original one-gap character would have at least $k-1$, both impossible. By the equal-arity case of replacement, every ordinary one-gap proposal has at most five admissions.

We use the incidence estimate with these $m$ nonpivot labels. A minimal incompatible witness in the marking of a core $X$ has at most six members. Indeed, the exterior contains at least two taxa, so the marked family is smaller. This already rules out eight or more members. To rule out seven, choose any exterior taxon $t$. The original witness labels have a common display because the pivot is absent. If every crossing state contained $t$, restriction to $X+t$ would display the marking, using $t$ for the marker. Some crossing state therefore misses $t$. As the boundary is unblocked on the witness, the state of $t$ in that label disappears on marking. The resulting arity is at most four, contradicting the seven-character input. For three or more cores we have
$$
 \sum_X (r_X+|X|+d_X)\le4m.
$$

### No gapless pivot

For a core $X$ let $h_X$ count the retaining omissions in which it is possible to expose $X$, using a different display for each core if needed. We have $h_X\le5$. Every nongood core costs at least $r_X+h_X+1\ge2h_X+1$. Indeed $r_X\ge h_X$, and if $|X|\le4$ the tiny bound on at most five taxa gives $|X|\ge r_X+1$, also immediate for a blocker. Otherwise $|X|\ge h_X+1$ except at $|X|=h_X=5$, when $r_X\ge5$ and $d_X=1$. Each good core costs at least two.

#### Two separated links

Count a nonpivot label if some bipartition of the taxa respects all cores and all its blocks, with a block on each side contained in no single core. Write $d$ for the number counted. Such a label satisfies $b_j\ge2+t_j+e_j$. To see this, include all blocks of $j$, even isolated ones, in the incidence forest with the selected cores. Each of the $z$ uncrossed selected cores has its own component. The two indicated blocks give two further components since neither is confined to a core, and they are on opposite sides. This proves the extra unit in the incidence estimate. In particular
$$
 \sum_X (r_X+|X|+d_X)+d\le4m.
$$

#### Counting possible exposures

Suppose the pivot is gapless with $b$ cores, $g$ of them good. Put $H=\sum h_X$, and let $U$ be the number of pairs consisting of a good core and a retaining omission in which that core cannot be exposed.

In each row, grow the disjoint hulls of the cores to a connected partition of the display. Contract the parts to get a tree on the cores. Each leaf exposes the corresponding core. Every nonexposable core has degree at least two. If good, it has degree at least three by the three-piece join with its two arms. Summing degrees shows at least two exposable cores plus one more per nonexposable good core. At most one good core can therefore fail to be exposed in any row, since $b\le5$. Summing the row and cost bounds gives
$$
 2m+U\le H\le5b,\qquad (m-5)g\le U\le m,\qquad
 2H+b+d\le4m+9g.
$$
Here the nine arises from $2\cdot5+1-2$ on each good core. In particular $b+2U+d\le9g$ forces a good core.

Take a row where a good core cannot be exposed. Cut the quotient into that core and its arms. All parts have unblocked boundaries and available markings. At least two retained labels have two or more states spanning parts. Otherwise the spanning states of the one exceptional label have disjoint supports on these parts. Grouping those supports separately gives a valid join, exposing the core. Each such label contributes to $d$. Indeed take all the parts meeting one spanning state as one side. Every other spanning state avoids these parts, and each pure state stays in its own part. Thus $d\ge2$.

Since $m\ge7$, the inequality $(m-5)g\le m$ gives $g\le3$. At $m\ge9$ one gets $b+2\le g$, impossible. At $m=8$ one gets $g\le2$ and $b+2\le3g$, while $16+3g\le5b$, also impossible. At $m=7$ the bounds give $b\ge4$ and $g\ge2$. If $b=4$ and $g=3$, at least six rows fail to expose some good core, and each exposes the one nongood core, impossible. Consequently the only possibilities are
$$
 m=7,\qquad (b,g)\in\{(4,2),(5,2),(5,3)\}.
$$

#### Four cores, seven rows

We call a split separating two whole cores from the other two a pair split. If one is present, the display admits growth to a four-vertex path using that split. Otherwise we have a star with three exposed cores. A good core $X$ has at least two fixed rows in which it cannot be exposed, so every such display is a star centred there.

A pairing label has two states linking disjoint pairs of cores. In a fixed row all four markings are available, since the central core is good. All four boundaries are unblocked in the retained family. Thus two contrary pairings are required or the four pieces could join on a common quartet. Every row retaining such a pair must be a star. Each pairing label can be retained with a contrary one, so its two links are its only spanning states. Indeed an extra link would cross a boundary of one of the three exposed arms in a common star. At a star centre every retained pairing label needs at least one pure state, confined to that core. The link between the other two arms goes through the central hull and would meet a monochromatic central core. The central hull contains the median of the three arms, or an edge towards that hull gives a pair split.

Every pairing label is retained in some fixed row, since every good core has at least two such rows. All four boundaries are unblocked on the retained labels in that row. In particular its two spanning states give separated links in the sense above, so the label contributes to $d$.

If there are at least three pairing labels, at least six rows retain contrary pairings. Indeed, deleting one label can remove all disagreement only when that label alone has one pairing and all the rest agree on another. A star gives at least three exposures, so $H\ge6\cdot3+2=20$ and $d\ge3$. This contradicts $2H+4+d\le46$. Hence there are precisely two pairing labels. Each of the two good cores has at least two fixed rows retaining both labels.

We use the following star construction. If contrary labels both have just one pure state at their common centre $X$, collapse the three other cores to terminals $R,S,T$ with the pairings linking $X$ respectively to $R,S$. At the terminals' median each linked portion of $X$ projects strictly onto its own arm. The pure state of the first label contains the second portion and avoids the path from $S$ to $T$, so has one projection on the $S$ arm. The other pure state has one projection on the $R$ arm. They are disjoint. Thus $X$ partitions into exactly the two linked portions, say $V,U$, lying on these respective arms towards $R,S$. Each is exposed by trivalence.

If the boundary of $X$ is unblocked, the two exposed pieces give marked $X$ by joining their markings to a marker. Conversely two such rows centred at $X$ make the two cuts $V+R,U+S$ globally unblocked. In any other row retaining the pair with all four marked displays available, the marking at $X$ exposes $V,U$ individually by the two pairings. Thus the four marked displays can be joined with $X$ central, using cherries $(V,R),(U,S)$ and the remaining terminal $T$. This exposes every other core.

If both labels have one pure state each at some good core, use two fixed rows there to change the centre in a fixed row of a different good core, a contradiction. Thus there are exactly two good cores $X,Y$ and the two pairings have opposite counts of one and two pure states on them. No pure state remains for the other cores $D,E$, which are monochromatic in both.

Neither pairing deletion can expose $D$ or $E$. Thus these rows are paths with $D,E$ internal and $X,Y$ endpoints. Their pair splits differ because the retained pairings differ. Both $D,E$ are exposed in every joint row, so their boundaries are unblocked and their marked witnesses consist of precisely the five nonpairing labels. Indeed neither pairing can occur in these witnesses.

Consider the path with $D$ next to $Y$. Some label of $W_D$ has a state leaving $D$ only towards $Y$. Otherwise the exposed arm $E+X$ supplies the marker on $D$, after dropping $Y$. As all core boundaries are unblocked and this is a nonpairing label, that link is its only spanning state. Essentiality requires a pure block in $D$ and two pure blocks in $E$. At most one state remains in $X$. But the link from $D$ to $Y$ traverses the central hull in a joint row centred at $X$ retaining this label. This contradicts monochromaticity of $X$ and excludes four cores.

#### Five cores

Use the five-part skeletons of the contraction lemma. Choose in each row a display maximising the number of bare core leaves. Every good core therefore branches in at least $m-5$ rows, and can never have degree two. The latter would permit joining the two arms to its full marking while preserving every previous bare leaf. At most one core can branch in a five-part skeleton. Writing $q=g$ for the number of good cores gives $q(m-5)\le m$.

Record for each other label its links, the subsets of the five parts met by a state meeting two or more parts. Record also the cores meeting more than one state. For five cores we may overestimate this latter set. The links form a forest of incidences with the parts, so two links share at most one part and their total sizes less their count sum to at most four. Each uncovered part uses one pure state, so at most $|\bigcup L|-|L|$ further parts can be added to those meeting two links, where $L$ is the link family. Padding to this upper bound is harmless. The program tests only these two consequences of the forest condition and keeps 2,601 profiles.

The following tests apply to each row.

* Each retained label respects every exposed cut. A link missing an internal core but meeting two of its arms traverses that hull. Hence the label has to meet the core in at least two states. The omitted label must meet each nongood bare core in at least two states by its use in that core's witness or as its blocker.
* A degree-two core lacks its marking in the retained family. For each arm require a blocker or a retained label meeting the core in two states with a crossing missing the arm. Otherwise the edge of that arm supplies the marker for every essential label of a bad marked witness.
* At a good branch the core and all arms have markings. Every binary join must therefore have a blocked internal cut. With four arms try the fifteen choices of two disjoint cherries. With three arms and a two-part arm containing an internal core, keep that arm intact and try the three quartet splits. If the two-part arm itself has two bare leaves, both have markings and we can again try all fifteen joins. In either case a legal join would gain a bare leaf.
* When only one core is internal, discard it and retain the four arm markers. Some quartet split is possible with no retained label having two links crossing it on these four arms. This follows by restricting the display to those markers. It suffices to test this separately in a star with no pair cut. With a pair cut some exposed pair avoids the internal core, already supplying the quartet split.

Only $m=7$ with $q=2,3$ remains. The script `five.py` also checks the redundant ranges $m=7,q=1$ and $m=8,q=1,2$. For each $q$ it lists $m-5$ designated rows at each good centre, then the remaining rows. Use the earliest designated rows per centre and sort each list, allowing repetitions. Every single or pair cut has at most five exposures. The number $L$ of nongood leaves satisfies $2L\le4m-5-q$ by the incidence estimate. Keep possible profiles of each omitted label, requiring the tests above. For a demand with only one possible supplier insist on that profile restriction, and branch on remaining choices of supplier. Each quartet must still have at least one permitted split. These are necessary conditions only.

For $m=7$ and $q=1,2,3$, the prefix tests leave respectively $0,0,1368$ completed lists. None passes the individual tests. For $m=8$ neither $q=1$ nor $q=2$ leaves a completed list. Thus there is no gapless pivot.

## 19. One gap and three or four blocks

A proposal with three blocks and one gap gives at least two of the three ordinary one-gap proposals from joining two of its blocks, by the two ends of the quotient path on three vertices. Since $2k>3\cdot5$ it cannot be universal. It cannot be an original character when $k\ge9$, since then $2m>3\cdot5$ also. At $k=8$ each full cut, ordinary one-gap proposal and gap-to-core merger has cap five. We give the three-core calculation here.

### Three cores and one gap at eight

Let $H$ have cores $A,B,C$ and singleton $p$. Choose a binary display per row maximising the number of core leaves in the skeleton contracting the three core hulls, with $p$ also a leaf. The possible skeletons are

* a star centred at a core $X$,
* a pair cut $pX\mid YZ$, with $X$ optionally of degree two and at most one of $Y,Z$ optionally of degree two, the remaining parts leaves.

These give 21 choices. In a star $p$ can merge with the centre. In the second case it can merge with $X$. If $X$ is a leaf, it can also merge with the other internal core, or with either remaining core if both are leaves. Indeed the path to each indicated hull avoids every other core hull.

#### Basic row tests

By three-part gluing a core of degree two in a chosen row has an unavailable marked side among that row's retained labels. Here unavailable means blocked or incompatible on that side. Otherwise it could be exposed alongside its two arms while preserving every current core leaf. In particular a good nonleaf must centre a star. Each good core has at least two fixed rows where it cannot be exposed, by the split cap. When a good core centres any chosen star, there must be contrary pairings among the retained labels. All four marked displays are available, and if at most one pairing were required, joining them with that pairing would gain a leaf. Equivalently each of the three possible pair cuts must be blocked.

For each nongood core $X$ choose one blocker or a minimal incompatible marked witness $W_X$ among the seven nonpivot labels, as $H$ is trivial on this marking. In the witness case choose size at most six if there is a degree-two occurrence, using the incompatibility in that row. Otherwise the size is at most seven. Write $r_X=|W_X|$, taking size one for a blocker and zero for a good core. Every row exposing $X$ omits a label of $W_X$ if $X$ is nongood, and every selected label has at least two blocks meeting $X$.

Use the incidence estimate with budget 28. Each bare $X$ or pair cut $X+p$ charges the same ordinary one-gap proposal isolating $X$, hence the union of these occurrences also has cap five.

We use the usual marker test. In any row retaining all labels of a marked obstruction on $S$, and at any exposed side disjoint from $S$, some witness label has a crossing state out of $S$ missing the exposed side. Otherwise its edge supplies the marker. At any degree-two occurrence of a core we may therefore demand, separately for each arm, a retained blocker or a retained label with two blocks meeting the core and a crossing missing that arm. This holds even if our chosen witness includes the omitted label, by taking the marked obstruction among the retained labels.

Whenever a row with two arms at $X$ retains $W_X$ of size at least two, replace the arms by terminals. This gives the lifted display in the two-terminal lemma. Each arm has at most one state leaving it per colour. After collapsing them, a link between the arms means the two terminals are aligned. Of the other labels, a link from $X$ to just one arm uses that terminal, and a label without such a link has a fresh marker. Thus all arity demands of that lemma apply.

Run `three.py`, using the following tests.

* A profile is the multiset of the supports of the blocks on the four parts, and the parts in which the gaps occur. Use only types $42,52,43,53,54$. Require $p$ once, no block solely at $p$, each core touched by a block or at least two gaps, and no two supports meeting twice. By the incidence forest, the sum of support sizes less one over the blocks is at most three. There are 1,722 profiles.
* Identify good cores first, $q$ in number. Order rows by skeleton, so the stars at the good centres appear first in core order. At each such centre put two fixed rows first among identical stars by relabelling, since no other skeleton can be fixed there. Enumerate schedules up to permutations preserving the set of good cores. Apply the incidence bound to the numbers of nongood bare leaves and the two charge tests. For a partial schedule keep the masks of profiles that fit all retentions and those that may skip one, subject at the skipped row to the omitted label meeting every nongood leaf in at least two blocks. All exposed cuts must be unblocked on retained labels. As above a link missing but traversing a core forces multiple states there. Require a possible supplier for every demand so far, allowing independent choices.
* Rebuild the profile list for each label from its omission and retentions, and impose all the demands with the correct sets of retained labels. For each nongood $X$, choose $W_X$ including all omissions exposing it. Test blocking or unblocked marked essentiality, incidence, arity, size and the two-terminal tests. Use the lower bounds $4,8,12,16,24,26$ on marked arity sums and the upper bound six on the contribution of one label to two disjoint marked cores together, as justified below. Each profile needs one taxon per state meeting a core, increased to two for each pure block there. A profile without a block on a core gives its size exactly. Require enough nonpivot gaps to cover every core and at least twelve core taxa in total.
* For every demand restrict a sole possible supplier, and for every lower bound on a sum remove choices too small even with the other maxima. Iterate. Branch on the first supplier for an unresolved demand.
* Finally assign contrary pairing labels in the fixed rows. A pairing profile has two links joining disjoint pairs of parts. Store the partner of $p$ and the pure-state counts at each core. For a fixed row with fewer than two distinct pairings assigned among the retained labels, try assigning the missing number, then recurse. Check each contrary pair in all joint rows as follows.

A joint row must be a star since each pair cut is blocked. Both pairing labels need a pure state at the centre, as in the four-core argument. If each has just one pure state there, the star construction in that argument applies verbatim with $p$ as one of the three arm terminals. It supplies the marking at the centre when its boundary is unblocked. Thus a marked witness there cannot be wholly retained in **any** joint row, since at any other centre this core is exposed. Moreover with two joint stars at the same centre, any joint fixed row at a different good core could expose that good core by the same construction. Reject that combination too. The pairing assignment must still permit the earlier demands.

| Good cores | Schedules | Passing initial demands | Witness choices passing tests | Surviving assignments |
|---:|---:|---:|---:|---:|
| 0 | 587 | 84 | 0 | 0 |
| 1 | 43 | 43 | 10 | 0 |
| 2 | 13 | 13 | 36 | 0 |
| 3 | 2 | 2 | 2 | 0 |

This excludes the three-block one-gap type. The replacement rule now caps every three-block one-gap proposal at five, since all remaining characters have at least four states and an equal-arity replacement cannot be a minimum.

### Four cores and one gap

All remaining types are 42, 52, 53 and 54. Suppose the pivot has four cores and the singleton $p$. Use the five-part skeletons, keeping $p$ pendant. In each row charge the following proposals.

* Charge the ordinary one-gap proposal corresponding to each exposed division of the four cores into two nonempty groups, ignoring $p$. There are seven proposals. At least two isolates occur per row by the leaves of a quotient tree on four cells.
* Charge each merger of two parts when the path joining them avoids every other core hull. This holds when both parts lie in the same arm at each other nonleaf core. The six core-pair mergers have type 43. At least three of them occur in every row by the edges of the quotient tree on the four blocks, since growing the cells introduces no other intervening hull. The other four are gap mergers.

All seventeen charges have cap five. Counting the six core pairs gives $3m\le30$, hence $7\le m\le10$.

Run `four.py` separately with each such $m$ as argument. The 11,729 profiles record links, counts of pure states at each core and how many of those states are blocks. Require the incidence forest, at most one link through $p$, a further singleton if no link uses $p$, and one of the four remaining types. A core must meet some state and a state covering a whole core is a block.

The search uses the previous skeleton tests, now requiring two blocks at a core for a blocker or essential marked label. At a nongood branch a failure of each binary join is still required whenever the core has a marking for the retained family. Thus for each join and each arm require either a blocker of a joining cut or a supplier for the same demand as at degree two. Count the seventeen charges and reserve enough unused charges for at least three core pairs and two isolations in each remaining row. For nongood bare counts $l_X$, use $\sum\max(1,l_X)\le\lfloor(4m-4-q)/2\rfloor$ on nongood cores. Each designated good branch needs at least $3-q$ nongood leaves, and any row at least $1-q$. All core taxa, numbering at least eleven, require coverage by gaps among the nonpivot labels.

For $m=8,9,10$ these prefix conditions already leave no completed list. For $m=7$ and $q=0,1,2,3$ the completed lists up to symmetry number $37,11,465,13$. After initial demands and quartets there are $37,11,325,13$. For these apply the following witness tests, including the two-terminal tests at degree two.

1. Choose $W_X$ on every nongood core, including all labels of its bare rows. One label must block, or the cut is unblocked and all selected labels meet the core in two or more blocks. In case of a degree-two row we can choose a witness of at most six by taking one among its retained labels. Use the incidence cost, the lower bounds on core sizes, and total marked arity at least $4,8,12,16,24,26$ on witnesses of size $2,\ldots,7$. With two distinct marked witnesses, each common label contributes at most six marked states between the two, since at most one state can reach outside either core. If neither has a crossing, one must also count at least one state on the other cores, allowing the two fresh markers.
2. For a row retaining an entire incompatible marked witness and an exposed side disjoint from its core, some member of the witness must have a crossing missing that side. Otherwise the edge supplies a marker. When the core has degree two, collapse both arms to terminals and apply the two-terminal lemma. A link between the arms identifies the two terminal states. Otherwise each terminal that reaches the core represents the marker, and in the absence of any such link the marker is fresh. The arity demands of the lemma apply.
3. Tighten the profile sets by the marked size and gap sums, quartet and supplier tests, then branch on an unmet demand by its first possible supplier. No list survives.

Thus every character has at least two singleton states.

## 20. Universal proposals with two gaps

All labels now have at most three blocks. We use the five-admission rule for full splits and ordinary one-gap proposals. For this section only write $m=k\ge8$, since the proposal concerns all omissions.

Suppose $D=(X,Y,p,q)$ is a universal proposal, with cores $X,Y$ and gaps $p,q$. An edge separating the two core hulls gives a full split. Write $P,Q,R,S$ for the sets of omissions exposing $X,Y,X+p,X+q$ respectively and $f,g,r,s$ for their sizes. These sets cover all $m$ labels and can overlap, possibly through different displays.

The sets $P\cup R,P\cup S,Q\cup R,Q\cup S$ are the admissions of the proposals assigning respectively $q$ to $Y$, $p$ to $Y$, $p$ to $X$, $q$ to $X$, with the other gap free. Each has size at most five. Opposite assignments cover all labels, so each has at least $m-5\ge3$ labels outside its opposite. Call these rows forced for that assignment. In a row forcing $p$ to $Y$, its path to $X$ must meet the $Y$ hull in every display admitting $D$. Otherwise the hull of $X+p$ avoids $Y$, giving the opposite assignment.

A link of a label is a state meeting at least two parts among $X,Y,p,q$. A state wholly in a core is pure there. Write $pX$ for a link meeting $p,X$ and neither other part, allowing a proper portion of $X$. Use analogous notation for all links. An anchor into $X$ is a label having a link from $X$ to one or both gaps but missing $Y$, and also having a pure $X$ block.

### Anchors on unblocked cores

**Claim.** Every unblocked core has an anchor. If an omission lies outside $P\cup Q$ then an anchor into each unblocked core can be chosen reaching just one gap. Otherwise both cores have at least four taxa.

First, if $X$ is unblocked and $i\in R-P$, the marked table on $X$ for all labels except $i$ must be incompatible. Otherwise join the three marked parts $X,p,Y+q$, taking the last part from the $X+p$ edge of omission $i$. This would expose $X$. Some member of a minimal marked witness has a crossing missing $Y+q$, or the $Y+q$ edge would supply the marker after dropping $p$. This gives a link $pX$ and the required pure $X$ block by marked essentiality. We call this transfer. The analogous transfers include $S-P$, $R-Q$ and $S-Q$.

It remains to treat $P\cup Q$ covering all labels. Here $f,g\ge m-5\ge3$, so both core boundaries are unblocked.

#### Distinct pairings when the pure cuts cover all labels

As both core cuts are unblocked, different spanning states of any one label meet disjoint sets of parts among $X,Y,p,q$. Two spanning states must therefore pair these four parts. The three possible pairings are
$$
 pX\mid qY,\qquad qX\mid pY,\qquad XY\mid pq.
$$
Here a link $XY$ meets both cores and neither singleton, and its portions in the cores can be proper subsets.

We claim that two different pairings cannot occur when $|Y|\ge5$. Suppose labels $j,k'$ give different pairings. Regard $X,p,q$ as terminals. Each label links one terminal to a portion of $Y$ and links the other two terminals together. The two $Y$ portions are disjoint. Otherwise in a common retaining $P$ row, the $X$ edge supplies a marker and the labels require different quartets on this marker, $p,q$ and a common $Y$ taxon. Likewise the two $X$ portions are disjoint by a common retaining $Q$ row.

No mixed cut is possible in a row retaining both labels, since at least one pairing blocks each such cut. Nor can the pair $p,q$ be exposed together, because one pairing links the two gaps to different cores. In a common retaining $P$ row the path between any two terminals therefore meets the $Y$ hull. Indeed replace $X$ by its marker. A branch off the $Y$ hull containing two terminals would expose them as a pair if it contained only those two. If it contained all three, its binary branching would again expose some pair. Each such pair gives a mixed cut or the pair $p,q$, both impossible. The analogous statements hold in a common retaining $Q$ row.

In particular each label has at least one additional pure state in each core, because the link avoiding that core passes through its hull. There are at most two pure states per core, at most one of them nontrivial across both cores.

Some label, say $j$, has a nontrivial pure $Y$ state $B$. Otherwise the two $Y$ portions each have size at least $|Y|-2$, impossible when $|Y|\ge5$.

Write $L$ for the terminal linked to $Y$ by $j$. Besides $B$ there is at most one further pure $Y$ state, a singleton $u$. In all $Q$ rows retaining $j$, either $B$ or $B+u$ is exposed, with only $B$ possible if $u$ is absent. Indeed on marked $Y$ the paths from the marker to the remaining $Y$ portion avoid the hull of $B$. The branch containing $B$ can include only $u$ besides $B$. Thus in $P\setminus Q$ at most
$$
 5-g+[j\in Q]
$$
rows can give either exposure. Use the one-gap proposal isolating $B$ with $u$ free, or the full split if there is no $u$.

In a common retaining $P\setminus Q$ row without either exposure, project the $Y$ taxa onto the path between the two terminals other than $L$, using the $X$ marker. There are at least two projection points. The branch containing $B$ must contain $L$ and its $Y$ portion, since otherwise $B$ or $B+u$ would be exposed. Thus $u$ exists, projects separately and the row exposes
$$
 (Y-\{u\})\cup L.
$$
Such a row exists. Among $|P\setminus Q|=m-g$ rows we lose at most $6-g$ for $j$, including its own omission, and at most one for omitting $k'$.

The link of $k'$ avoiding $Y$ crosses this cut. Thus its $Y$ portion is confined to $u$. Since $|Y|\ge4$, it too needs a nontrivial pure $Y$ state to cover the rest with at most two pure states. Repeat the argument with the roles exchanged, using another row if necessary. The $Y$ portion of $j$ is likewise a single taxon $u'$. The two labels therefore have the same nontrivial pure state $B=Y-\{u,u'\}$.

Return to the first row and its marked $X$ edge. Inside the side $(Y-\{u\})\cup L$, the path from $L$ to $u'$ avoids $B$ by $j$, and the path from $L$ to the exterior avoids $B$ by the link of $k'$ that crosses the cut. Here $L$ is one terminal, possibly the $X$ marker. These paths join all of that side outside $B$ to the exterior. Thus $B$ is exposed, contradicting the choice of the row. This proves the claim on pairings.

Take $Y$ to be a larger core, of size at least six. The pairing exclusion applies since $n\ge13$. In any $Q$ row outside $P$ the marked table on $X$ for the retained labels is incompatible. Otherwise join the four parts $X,Y,p,q$ using the marked display on $Y$ from this row. Only a label with two links requires a pairing, and all such requirements agree. This would expose $X$. A minimal marked witness contains all $P$ labels, since each supplies an $X$ edge on its own omission, so $|X|\ge4$ by the tiny bound. One of its labels must have a crossing missing $Y$ or the $Y$ edge would supply the marker for all its crossings. This gives the desired anchor into $X$. Interchanging the cores gives the other anchor and size bound. This proves the claim.

### Blocked cores

We use one projection observation. Suppose a label has a link $pX$ and exactly two pure states $Y-y,y$ covering $Y$, with $Y-y$ nontrivial. In a retaining $S$ row either $Y$ or $Y-y$ is exposed. Indeed use the edge $X+q$ and mark it off. If the path from $p$ to the marker avoids the $Y$ hull then $Y$ is exposed. Otherwise the two states of $Y$ project separately onto the path, since each state hull avoids the path and the $Y$ hull meets it. Binarity gives a single off-path branch at each projection, exposing $Y-y$.

Suppose $X$ is blocked. Then $f\le1$, so $r,s\ge2$ by the lower bounds on the assignment counts. Thus both mixed cuts $X+p,X+q$ are unblocked. A blocker $h$ of $X$ must have links $pX,qX$ and only pure states in $Y$. Indeed a link $XY$, even with gaps added, would cross both mixed cuts and leave no possibility for a second crossing of $X$. At least two pure states in $Y$ are needed, since some retaining row forces $p$ onto $Y$.

If $|Y|\ge4$, these cannot be just two states. They would be $Y-y,y$ by the three-block limit. In every retaining row $X$ is blocked. Hence $Y$ is exposed, or one of the two mixed cuts occurs. By the projection observation using the appropriate link, $Y$ or $Y-y$ can always be exposed. This gives at least $m-1$ admissions of a one-gap proposal, impossible. Consequently $h$ has exactly the two links partitioning $X$ between them, and three pure states $U=Y-\{v,w\},v,w$, with $U$ nontrivial. In particular $h$ has arity five.

For this blocker the proposal
$$
                 (X+p+q,U,v,w)
$$
is universal. In every retaining display admitting $D$, the $X$ hull avoids $U$, and both paths from the gaps to $X$ avoid it by the two links. Only the omission of $h$ could be missing, permitting a strict arity decrease on replacement. The first core cut of this new proposal is the old $Y$ cut.

#### Both cores of size at least three

First suppose both are blocked, choosing $|Y|\ge4$ as is possible since $n\ge13$. The new proposal just constructed has at most one exposure of its first core cut. Hence both of its mixed cuts are unblocked. These are the cuts isolating $Y-v,Y-w$. A blocker at $Y$ must therefore put $v$ alone in the $Y$ portion of one link and $w$ alone in that of the other. The remaining $Y$ taxa require a block or at least two singletons. The opposite core $X$ requires two or more pure states, with a block if only two. Together with the two links these requirements exceed five states or three blocks.

Now suppose $X$ alone is blocked. There are anchors from both gaps into $Y$ by transfer. Indeed neither $R$ nor $S$ is contained in $Q$, since otherwise the opposite-assignment difference $(P\cup R)-(Q\cup S)$ or $(P\cup S)-(Q\cup R)$ would lie in $P$, of size at most one. The anchor with link $pY$ can have no other link. The core $Y$ is unblocked and a second link $qX$ would block the mixed cut $X+p$. Hence $q$ is singleton and at least two pure states of this anchor cover $X$, by a retaining row forcing $p$ to $X$. Besides the link there is also a pure block at $Y$. Thus the pure states covering $X$ are exactly $X-a,a$ for a taxon $a$. Likewise the other anchor has pure states $X-b,b$.

We have $a\ne b$. Otherwise in every row retaining both anchors either $X$ or $X-a$ can be exposed. In $R,S$ this follows from the projection observation. In a row only in $Q$, mark off $Y$. Both paths from the gaps to its marker avoid $X-a$, and a path meets the $X$ hull since both gaps are forced onto $X$. The union of the two paths is disjoint from the $X-a$ hull, and attaching $a$ to this union still avoids it. Indeed if the attachment passed through that hull then the $X$ hull would miss the union. Thus $X-a$ is exposed. This would give at least $m-2\ge6$ admissions with $a$ free.

Take a row in $(P\cup R)\setminus(Q\cup S)$, forcing $q$ onto $Y$, that retains both $h$ and the anchor with link $pY$. This is possible since at least three rows force the assignment. This row cannot expose $X$, so it has an $X+p$ edge. The projection observation now exposes $X-a$. Likewise some row retaining $h$ exposes $X-b$. Hence $h$ must put $a,b$ alone in the $X$ portions of its two links. This is impossible by the same state count as above if $|X|\ge4$. If $|X|=3$ then $|Y|\ge5$, so the links partition $X$, again impossible.

#### A core of size two

If $|X|=2$ it must be blocked since an anchor into $X$ needs at least three taxa there. As $|Y|\ge6$, the shifted universal proposal $(C,U,v,w)$ with $C=X+p+q$ has both core sizes at least four, hence both unblocked by the preceding argument. It needs an anchor into $C$. In particular some state meets both $C$ and $Y$, and there is a pure block in $C$.

If this state meets $X$, it crosses both original mixed cuts. Both are unblocked, leaving no possible pure block in $C$. Indeed a further block would have to lie within one of $X,p,q$ and at most one unused taxon of $X$ remains. Otherwise the state contains one or both of $p,q$, say $p$. Its crossing of $X+p$ forces the pure block to be $X$ itself. The path from $p$ to $Y$ then avoids the $X$ hull. This is impossible in a retaining row forcing $p$ onto $X$. Thus in every universal proposal both cores are unblocked and have at least three taxa.

### A smallest core and its anchor

Among all universal proposals choose a smallest core $Y$ and write $X$ for the opposite core. Take an anchor into $X$, naming the gaps so its link contains $p$. If $|Y|=3$ choose the link reaching just one gap as allowed by the claim.

Suppose first the anchor's link reaches both gaps, so $|Y|\ge4$. Every state on $Y$ is pure by unblockedness of $X$. There are at least two by a retaining row forcing $p$ onto $Y$, and at most one is nontrivial by the three-block limit. If they are $Y-y,y$, the proposal
$$
                         (X+p,Y-y,q,y)
$$
is universal. Indeed in every retaining display admitting $D$ the $X$ hull avoids $Y-y$ and so does the path from $p$ to $X$ by the anchor. The anchor has three blocks and at least two gaps, so a missing admission at its own omission would permit a strict arity decrease. Otherwise the pure states of $Y$ are $U=Y-\{u,v\},u,v$. The same argument with both gap paths gives the universal proposal $(X+p+q,U,u,v)$. The anchor again has arity five. Both cases contradict the minimal size of $Y$.

We may therefore take a link $pX$. If it is the only link of the anchor, $q$ is singleton and at least two pure states cover $Y$. These must be $Y-y,y$, giving the same smaller core. The only possible second link is $qY$. In this case there are three blocks including the pure $X$ block, and the anchor again has arity five. Some taxon in $Y$ must be outside the second link, since in a retaining row forcing $p$ onto $Y$ the path from $p$ to $X$ meets the $Y$ hull. If just one such taxon $y$ exists then the $Y-y$ hull lies within the second link, so the same single-gap shrink still works.

Consequently the anchor $a$ has precisely the states
$$
       A=L+p,\qquad T=X-L,\qquad M+q,\qquad u,\qquad v,
       \qquad M=Y-\{u,v\},
$$
where $L,M$ are nonempty and $T$ is a block. Put $B=Y+q$. The anchor blocks $X+q$, so $S\subseteq\{a\}$ and $f\ge m-6\ge2$.

### Three marked parts

In every retaining $P$ row the split isolating $T$ is exposed. Indeed on marked $X$ the anchor splits off $T$ from $L$ and the marker. In every retaining $Q$ row outside $P\cup R$, mark off $Y$. The path from $q$ to this marker meets the $X$ hull, since $q$ is forced onto $X$. Both $T$ and $A$ avoid that path and project separately, as $X$ meets both of them. The single off-path branch containing $T$ thus exposes it.

Let $E$ be the labels exposing $T$. Every label outside $E$ other than $a$ lies in $R-P$. There are at least $m-6\ge2$ such labels by the split cap, and at most $5-f\le3$ since $|P\cup R|\le5$. In particular $|E|\ge4$.

For each of those nonexposing labels take a row with the edge isolating $X+p=A\cup T$. The anchor has disjoint hulls on $A,T$, and the marked tree on their union has just one additional leaf. Thus $A$ or $T$ is exposed. Since $T$ is not, this supplies marked displays on $A$ and on $B$. The boundaries of $A,B,T$ are all unblocked globally by the exposure counts. On these retained labels marked $T$ must be incompatible by three-part gluing. Every label in $E$ is essential in a minimal marked witness, so has at least two blocks meeting $T$. Also $|T|\ge5$ by the tiny bound.

Each label in $R$ has at least two blocks meeting $B$. Indeed choose a $P$ row outside $Q\cup R$, possible since $|Q\cup R|\le5$ and $s\le1$. On the retained labels this row supplies marked $X+p$ by adjoining $p$ beside the marker on $X$. Since $B$ is unblocked and the row is outside $R$, marked $B$ must be incompatible. Every $R$ label is essential in a minimal witness there.

Consider any label with at least two blocks meeting $A$. It is not $a$. If in $E$, some block meets both $A$ and $T$ since there are at most three blocks. Otherwise it belongs to $R$, so some block meets both $A$ and $B$. The other two blocks are confined one to $A$ and one to $B$ by unblockedness. Since $|T|\ge5$ and there are at most three gaps, the common block also meets $T$. Thus in every label relevant to marking $A$ the unique crossing reaches $T$.

Finally choose a $Q$ row outside $P\cup R$ retaining $a$, possible since $|P\cup R|\le5$ and $S\subseteq\{a\}$. On these retained labels we have marked $B$ by adjoining $q$ at the $Y$ edge. We also have marked $T$ and, by the previous paragraph, its edge supplies marked $A$. Join the three parts $A,B,T$. The edge at $B$ gives $R$ in this row, a contradiction. This proves the proposition.

## 21. A multiple character and a merger

Return to $m=k-1$. Let $H$ have three cores $A,B,C$ and gaps $p,q$. Write $D_A$ for the character with blocks $A,B\cup C$ and the same two gaps, and $D_B,D_C$ analogously.

**Proposition.** The minimum cannot contain both $H$ and $D_A$.

Suppose otherwise. In any display of $H$ at least two of the three proposals $D_A,D_B,D_C$ are displayed. Indeed in the tree connecting the three core hulls at least two cores are endpoints. Any two proposals imply $H$ by pairwise disjointness of core hulls.

For $X=B,C$, replace $H$ by $D_X$. The replacement remains incompatible since $D_A,D_X$ imply $H$, and the total arity decreases. Take an incompatible witness consisting of $D_X$ and a set $G_X$ of at most five old labels. It contains every retaining omission label admitting $D_X$. The omission of $D_A$ must display both $D_B,D_C$, since it cannot admit $D_A$. Consequently both sets $G_X$ contain the label of $D_A$.

Among the omissions retaining $H$ there are at least $k-6$ outside each witness. These omissions retain $D_A$ and cannot admit the corresponding $D_X$. Thus the two lists are disjoint and $2(k-6)\le k-2$, giving $8\le k\le10$. Choose two omissions from each list. Together with the $D_A$ omission these give five initial rows. The remaining $k-6$ omissions retaining both characters are the reserved rows. Index the $k-2$ labels other than $H,D_A$ from zero in the order of the chosen $B$ pair, the chosen $C$ pair and the reserved rows.

Choose a binary display in every omission. Number $A,B,C,p,q$ as $0,1,2,3,4$ respectively. Contract the three core hulls, drop the two gap leaves and suppress unlabelled degree-two vertices. The initial rows must be paths, centred at $A$ in the $D_A$ omission and at the respective $X$ in each fixed pair. Otherwise the missing proposal would be displayed.

Put back $p$ and then $q$. Each attaches directly to a core or subdivides an edge, including the pendant edge of the first gap when adding the second. This gives 32 positions per path. Each of the reserved rows retains $D_A$ and can therefore have either of the paths centred at $B,C$ or a star with an unlabelled centre. For a star the first gap has three core choices and three edge choices, followed respectively by seven and eight positions for the other gap, so there are 45 positions and $32+32+45=109$ additional-row choices. Each core can receive each gap in at most five rows, where receipt means the connecting path avoids all other cores. Indeed merging the gap into that core gives a three-block one-gap proposal. Also choose a display of the omission of $H$. Since it retains $D_A$, there is a cut with one side $h=A\cup I$, where $I\subseteq\{p,q\}$. Charge this cut and each cut in the $k-2$ rows retaining both characters that separates $A$ from $B,C$ to the two possible assignments of each gap to the sides of $D_A$. Charge once per row per assignment. Each assignment defines a two-block one-gap proposal and has cap five.

### Support profiles

The labels other than $H,D_A$ are the only ones that need support profiles. A support lists the parts met by each state spanning more than one of the five parts. At most one state meets two or more cores. Two such states would share a core and both cross an endpoint cut in some retaining row, since each core has at least three initial endpoint occurrences.

Record this possible multicore state, including any subset of the gaps. Each remaining gap can stand alone or link one core. If both remain, they could instead form a single state together with at most one core. This gives 136 supports. For each core record the number of pure states and how many of these are nonsingletons. Each core absent from the support needs at least one pure state and if there is just one, it is nontrivial. Require at most five states, at least two nonsingletons and at least two singletons, counting any gap absent from the support as a singleton. This leaves 1,952 profiles.

In every retaining row require that no edge cut has two crossing states. If a support entry avoids a core but meets two branches there, at least two states of this label must meet the core. Otherwise the one state would fill its hull, which the avoiding state traverses. Also require that the cut $h$ is unblocked. These restrictions apply to all profiled labels in the $D_A$ omission and at $h$. Within the $k-2$ rows retaining both characters each label is absent at most once.

### Three-part tests

Use the following labels for a test with centre $X$.

* With $X=A$, use all profiled labels.
* With $X=B$, use $G_B$ excluding the label of $D_A$.
* With $X=C$, use $G_C$ excluding the label of $D_A$.

For a side $S$ containing just one core and any subset of the gaps, call it available if the tested labels do not block its boundary and have a compatible marked table there. The restrictions of $H$ and $D_A$ to any such marked side have at most one nontrivial state, and neither blocks this boundary.

Use an initial row centred at $X$, namely the $D_A$ omission for $X=A$ or one of the two chosen $X$ rows for $X=B,C$. All tested labels are retained in this row. Consider two disjoint edge sides of the row, each containing one of its two endpoint cores and no other core. Their complement $S$ contains the central core and possibly some gaps. Then $S$ must be unavailable. Otherwise use the flank edges and the marked display on $S$ to join three displays at one vertex. Each colour has at most one state spanning parts because all part boundaries are unblocked. For $X=A$ this would display all profiled labels and also $H,D_A$. For $X=B$ it would display $G_B$ and also $D_B$, contradicting the chosen witness. The same argument works for $X=C$. In all cases the proposals and pivot hold because each core is in a separate pendant part.

For these tests on $X$ we can use all cuts of the $D_A$ omission, the two sides of $h$, and all cuts of any initial row with centre $X$. Every tested label is retained in those displays. These cuts supply the following necessary conditions for unavailability.

1. $S$ itself cannot be an exposed side.
2. If a side $S-\{p\}$ or $S-\{q\}$, obtained by removing one gap from $S$, is exposed, then some tested label blocks $S$. Indeed, if unblocked, attach that gap beside the marker of the smaller side. On the three parts consisting of that side, the gap and the rest, at most one state per colour spans parts, so this gives the marked display on $S$.
3. For each exposed side $D$ disjoint from $S$, some tested label either blocks $S$, or has at least two original blocks meeting $S$ and a state crossing $S$ but missing $D$. To see this in the unblocked case take a minimal incompatible marked witness. Unless such a crossing exists, the marker obtained on cutting off $D$ serves for every crossing of the witness upon restricting to $S$. A colour with no crossing can always have its marker made singleton. Every witness label has two nontrivial marked states, hence two original blocks meeting $S$.

### Searching the row positions

Run `together.py`. Sort the two rows in each pair and identify permutations of $B,C$ and of $p,q$. For a test at $B$, keep only profiles fitting both chosen $B$ rows and at least one chosen $C$ row. For a test at $C$ reverse the roles. At $A$ use the union of these two profile sets. In all cases require a fit at $h$ and in the $D_A$ omission. A demand may be satisfied by any eligible profile, independently for different demands.

In addition to the middle sides test each allocation of the two gaps to cores, using the cuts for the test at the respective $X$. Some part must be unavailable or we can join the three parts. For each of the six ways of placing one gap with a core and leaving the other gap separate, try the three quartet joins. If all groups are guaranteed available, each join must have a possible blocker of its central split. A successful join would display all required labels since each core is in a separate pendant group.

There are 245 initial choices. Append reserved rows in nondecreasing order of shape, enforcing receipt and assignment counts. For the demands of allocations with only one possibly unavailable part, require that the supplying profile fail in at most one row overall and still pass both designated rows at its test core, if any. This gives the following counts. Finally make a separate profile list per label fitting all rows except its omission, including the test at $h$.

| $k$ | Extensions | Requiring projection test |
|---:|---:|---:|
| 8 | 253 | 1 |
| 9 | 673 | 1 |
| 10 | 1,512 | 0 |

### Five-part joins

Except in the indicated projection cases the cuts of the $D_A$ omission and $h$ give the separate marked displays for $A,B,C$ on all $k-2$ labels. Furthermore all five initial rows expose both their endpoint cores bare. Check these assertions in the replay. The five individual parts have unblocked cuts. A tree on five leaves has two disjoint cherries. For each of the fifteen choices some label must block one of the two corresponding splits, or gluing the five marked parts gives a full display.

The replay retains the two disjoint links of any profile blocking such a split. Their supports are disjoint since the individual part boundaries are unblocked. A pair cut is blocked exactly when both links meet both sides. In an initial row centred at $X$ the other four parts give simultaneous markers. If a retained blocker still has both links of size at least two on dropping $X$, it imposes their quartet. Two blockers cannot impose different quartets in a common retaining row. All pairs of profiled labels are retained together in the initial $A$ row. There is a common fixed $B$ row except for the pair $0,1$, and a common fixed $C$ row except for $2,3$.

The function `cover` takes the first choice of cherries still unblocked by the selected labels. Try every unused label and every pair of links capable of blocking this choice and satisfying the common quartet tests with previous labels. Recurse until no choice remains or no label works. A full cover would be necessary. None exists.

### The final extension

In each projection case the $D_A$ omission exposes $B+p,C+q$, so $A$ is an unavailable middle side on the $k-2$ profiled labels. The $H$ omission gives $h=A+p+q$. Both fixed $B$ rows have bare $B$ as a middle side.

Discard any profile with a link meeting both $B+p,C+q$ but missing $A$, and with at most two pure states in $A$. In the $D_A$ omission that link uses the path between the flank markers. All states of this label meeting $A$ are pure, because the link already uses the unique crossing of each flank. Each pure state has a single projection on the path. Hence all of $A$ occurs in at most two pendant groups. As $A$ has an unblocked boundary by the $k-6\ge2$ reserved rows, we could join their marked displays to a marker to give marked $A$, impossible.

After this deletion, even allowing profiles from all $k-4$ labels other than the fixed $B$ pair, the middle-side test at $B$ fails. This rules out the last extension and proves noncoexistence.

Consequently each $D_X$ has at most five admissions. It is nonuniversal, and an equal-arity replacement at a nonadmitting label would retain $H$ alongside its merger. Each row retaining $H$ admits at least two of the three proposals. Hence $2m\le15$ and a multiple can occur only at $k=8$.

## 22. Six fixed omissions at eight characters

Suppose $k=8$ and $H$ is multiple. All characters have two or three gaps and $H$ has two, so singleton coverage gives $13\le n\le23$. For each $D_X$ the preceding replacement gives a witness with at most five original labels, including every admitting label. Here and below we count an omission by the label it deletes.

Among the seven nonpivot labels select two outside this witness as $I_X$ and write $G_X$ for the five remaining nonpivot labels. Then $H,D_X,G_X$ together are incompatible. The three pairs $I_X$ are disjoint since at most one proposal fails on each row. Each row of $I_X$ has centre $X$ in every display. Each block of **every** multiple label must therefore be central in at least two of its seven retaining omissions and can be central in at most three.

In the remaining row, choose a star whenever one is possible, taking its three branches at the junction as flanks. In every path row choose a display minimizing the total number of gaps within its two endpoint flanks. Assign each gap to its flank core, or to the centre in a path if neither flank contains it. In such a path, the flank at an endpoint core is the smallest edge side containing it but neither other core. A gap is assigned only where it can merge, so each assignment has at most five rows.

Use $0,1,2$ for $A,B,C$. Code $3a+b$ assigns $p$ to core $a$ and $q$ to core $b$, and prefix the code by the centre or by $S$ for a star. Sort each designated pair by code, put them first in core order and then the extra row. Number the resulting rows $0$ through $6$ and write $J_i$ for the label omitted in row $i$.

**Claim.** The first six rows have codes
$$
    A0\quad A0\quad B4\quad B4\quad C8\quad C8.
$$
Equivalently both endpoint cores are bare in all six designated rows.

### Row geometry and profiles

Use the same 1,952 profiles as in the merger calculation. Each profile lists the sets of parts among $A,B,C,p,q$ met by its blocks, then the parts containing its singleton states. A link meets more than one part. At most one link meets multiple cores since two would have a core in common and would both cross its flank in a retaining row with that endpoint. Such rows exist among the four designated rows centred elsewhere. A profile of type $53$ cannot duplicate $H$. Its transpose must itself be a profile, since the two columns can interchange roles. To transpose, choose names for the three new cores and the two gaps, then record the parts they meet in each original state of $H$.

Use all positions of the two gaps on the contracted path or star. Insert each by attachment at a core or subdivision of an edge. This gives 32 positions for each path centre and 45 for the star. Nearest endpoint flanks in a path are the smallest sides containing the given endpoint and no other core. Star flanks are the largest such sides.

A retained profile cannot block any cut of this position. If a link misses a core but meets two branches at it, its hull passes through that core hull. At least two states of the label must meet the core. For another $53$ label test possible centres in this row as follows.

* A block missing one side of an edge cannot be central if the two other blocks both meet that side. The path between those two hulls stays on the indicated side, because one can take a taxon of each block there.
* A block traversing a core it misses must be central if the other two blocks are the only states meeting this core. Its hull intersects the core hull, which lies in the subtree joining the other two block hulls.
* For each set of $h$ of its blocks, at least $2h-1$ of the six rows retaining both pivots must allow a centre from this set. This allows the omission of $H$ to supply another centre.

Also count every gap-to-core merger for which the path passes no other core in the contracted tree. For each of the six possible mergers at least two rows must avoid this charge.

Use the splice test. If row $i$ has a flank $S$ and a designated row with a different centre has a flank contained in $S$ differing by at most one gap, then at least two blocks of $J_i$ meet the exterior of $S$. Indeed otherwise $J_i$ is trivial on that marked exterior. Join the exterior from row $i$ to the interior from the designated row, adding a gap by the marker if needed. Unblockedness follows from row $i$ and the assumed triviality. The join displays the designated row while preserving the flank exposing its centre from row $i$, a contradiction. This includes star rows $i$.

### Marked displays

Call a side available on a given label set when its boundary is unblocked and it has a marked display there. A side consisting of one core and any gaps imposes no marked constraint from $H$ itself.

1. In a path row a flank with a gap must become unavailable on the retained labels upon removal of that gap. Otherwise the smaller flank, removed singleton and original marked exterior join to decrease the number of endpoint gaps. The opposite flank persists and the smaller flank is exposed. A new star would also contradict the choice of display.
2. For each $X$, in every assignment of both gaps among the three cores, one of the three resulting parts must be unavailable on $G_X$. Otherwise joining all three supplies $H,D_X$ as well.
3. More generally, on $G_X$ take both sides of each cut known from the two rows of $I_X$, and any bare core whose unavailability has been excluded. Each such marked display includes $H$, which is trivial on a bare core. Try building further sides by joining disjoint available sides across an unblocked union boundary. If this produces both sides of a split isolating $X$ with some subset of the gaps, the joined tree would again supply $H,D_X$. Thus for every such construction some member of $G_X$ must block at least one of the introduced cuts.

For unavailability of a single core with some gaps on a given set, try a blocker, or an unblocked minimal marked witness $W$. In the latter case every witness label must have at least two blocks meeting the side. For each chosen row outside $W$, neither the side nor the side with one of its gaps removed can be exposed. For every exposed disjoint $D$ some member of $W$ must cross the side but miss $D$, or $D$ would supply the marker. For witness sizes $2,\ldots,7$ use respective lower bounds $3,4,5,5,6,6$ on side size and $4,8,12,16,24,26$ on total marked arity.

Use one further test in such a row outside $W$. Suppose the exterior is the disjoint union of two exposed arms $D,E$. There can be no retained label having a link between the arms missing the side and at most two states meeting the side. Indeed, replace the arms by markers. The hulls of these at most two states avoid the line joining the markers. Thus all taxa of the side project to at most two points of that line. With a single point the side is exposed, by binarity. With two points insert the new marker between them and remove both arm markers. In each witness label with a crossing, extend it to the new marker. No other state of that label can span both projection points, since any crossing already uses at least one of the two points. All other states stay off the line. Labels with no crossing use a fresh singleton. This gives a marked display of $W$, again impossible.

### Two profile comparisons

In each common retaining path row use the following quartet test. Mark off the flanks and retain one taxon in the centre. Its type in a column records the link containing it or that it is pure. Each type in either profile must match a type in the other without contrary quartets on these terminals. It suffices here to try matches independently in each row. For efficiency test against a partner when its remaining profiles have at most eight distinct descriptions of the links and which cores have pure states.

For a second comparison, the bipartite graph of intersections between the block hulls of two labels in any common display must be a forest. Indeed root the tree and choose, in a prospective cycle, a hull whose nearest point to the root is deepest. Both its neighbours must contain this point, although they are different blocks in one label. For any common row put in all forced edges as follows.

* Blocks meeting a common gap part intersect. In a core, a unique meeting block of a label contains all taxa except that label's pure singleton states there. Use this to force intersections when two exception sets together cannot cover the core, or when one block must meet the core in more taxa than the other's possible exceptions. A pure block needs two taxa there and any meeting block needs one.
* Blocks that both cross an exposed cut each contain its edge, giving another intersection.

Reject a cycle even in this partial graph. Test pairs when at least one label has at most five remaining profiles.

### Replay

Run `python3 -I -B asym.py` with standard Python 3.9 or later. No input files are needed. Bit $i$ represents part $i$ in the order $A,B,C,p,q$. Other bitsets index labels or profiles.

* Enumerate the first six codes up to the core permutations and exchange of the gaps, then the remaining row up to residual symmetries. Skip the six bare-endpoint codes in the claim. For partial schedules leave unchosen rows unrestricted. Require every label to fit some position for each selected row retaining it. Apply the splice test. For each group of three assigned parts, if the marking tests already guarantee availability of two, require unavailability of the third. Add the path-flank requirements. When a blocker is impossible, any row whose own known cuts would fail the marking tests must have its omitted label essential in the witness. These initial tests leave 996 schedules.
* Retain full positions supported by all other labels, and retain profiles supported by these positions. Apply the complete centre and receipt tests, considering each retained profile in turn. Apply the quartet comparisons. Require core sizes permitting each label's profile, with total at least ten and at most $21$ (we allow ten instead of eleven). Each core taxon needs a singleton occurrence among the seven nonpivot labels. Use the minimum possible sizes to bound these occurrences, individually and in total.
* For each unavailability requirement try the possible blockers and witnesses. Keep the union of the resulting profiles at each label and the weakest resulting core size bound at each core. For a required contribution sum, compare the sum of maximum contributions and discard individual choices too small even with the other maxima. Repeat until stable.
* For each construction in rule 3 use the union of profile masks blocking its new cuts. Require that some member of $G_X$ use a profile in this union. Branch by the first such member of an unresolved requirement and repeat the tests. Pool surviving branches as before.

Two schedules remain. The script verifies the following profile restrictions by assertions. In its output the blocks appear before the slash and a letter after the slash indicates the part of a singleton.

### First schedule

The rows are
$$
 A0\quad A0\quad B1\quad B3\quad C2\quad C8\quad A0.
$$
The profile of $J_3$ gives blocks
$$
 U=(A-a)\cup(B-b)\cup\{p\},\qquad V=(C-c)\cup\{q\}.
$$
The profile of $J_5$ gives blocks
$$
 W=(B-b')\cup(C-c'),\qquad T=L+p,\qquad S=(A-L)+q
$$
for a nonempty proper subset $L$ of $A$.

In each $A0$ row mark off $B,C$. The line between their markers meets the $A$ hull. It avoids $T,S$ by $J_5$, so $A$ projects onto exactly two points, with $p,q$ projecting at the points for $L,A-L$ respectively. By $J_3$, the $p$ point is nearer $B$ and all of $A-a$ must project there. Thus $L=A-a$.

In rows 2 and 4 the flank $A+p$ forces the hulls of $U,S$ to intersect. In both rows $V,S$ intersect as well at $q$. In row 2 bare $C$ forces $V,W$ to intersect. Thus $U,W$ cannot share a taxon, by the forest property, so $|B|=2$. In row 4 bare $B$ forces $U,W$ to intersect, giving similarly $|C|=2$. Hence $|A|\ge4$.

Label $J_2$ links $B,C$ and has a second link from $A$ to $q$, with the rest of $A$ a single state. In an $A0$ row this second link must project with $q$ and thus uses just $a$ from $A$. Its remaining state $L$ is therefore a block.

Each $A0$ row exposes $T=L+p$ by projection, since the branch at its point contains exactly these leaves. Rows 2 and 4 also expose $T$. In the marked $A+p$ flank, $J_5$ separates $T$ from $a$ and the marker. Finally row 5 exposes $L$ by marking off the exterior of $A$ and using $J_2$. These are six admissions of the one-gap proposal isolating $L$ with $p$ free, impossible.

### Second schedule

The rows are
$$
 A0\quad A0\quad B1\quad B4\quad C6\quad C8\quad A0.
$$
The replay forces
$$
 J_3=(BC,Ap,A,C,q),\qquad J_5=(BC,Aq,A,B,p)
$$
in support notation. In particular the state of $J_3$ spanning $B,C$ is $B\cup(C-c)$ for one $c\in C$, and that of $J_5$ is $(B-b)\cup C$ for one $b\in B$. Each has one pure nonsingleton in $A$. Call these $F,F'$ and put $L=A-F$, $V=A-F'$ respectively. Label 2 has links either $AB$ with $Cp$, $ABq$ with $Cp$, or $ACq$ with $Bp$. Label 4 has the corresponding alternatives $AC$ with $Bq$, $ACp$ with $Bq$, or $ABp$ with $Cq$.

In each of the three $A0$ rows mark off the bare cores $B,C$ and consider the line between their markers. The line meets the $A$ hull. It avoids the $L+p$ and $F$ hulls by label 3, and the $V+q$ and $F'$ hulls by label 5. Thus the projections of $A$ onto this line give exactly two nonempty sets. These sets are simultaneously $L,F$ and $V,F'$. The points $p,q$ project with $L,V$ respectively.

We claim $p,q$ project at opposite points. If label 2 links $AB$ and $Cp$, possibly with $q$ in $AB$, the $Cp$ path avoids the $AB$ path. Thus $p$ projects at the point nearer $C$. If label 4 links $AC$ and $Bq$, possibly with $p$ in $AC$, then $q$ projects nearer $B$. Each remaining alternative, either $ACq,Bp$ in label 2 or $ABp,Cq$ in label 4, already separates the projections of $p,q$. This proves the claim, giving $F=V$, $F'=L$.

Hence in all three $A0$ rows label 3 has $BC$ as its centre, since the $BC$ line separates its other two states. In rows 4 and 5 the $A+q$ or $A$ flank has a crossing $L+p$, with $F$ inside and the $BC$ state outside. Thus $L+p$ is central for label 3 in both rows. Each of its three blocks must be central at least twice among the seven omissions retaining it, by the two designated rows per centre. It follows that $F$ is central in the remaining two rows, in particular the omission of the original pivot $H$. Symmetrically $L$ is central for label 5 there.

Choose a common taxon $w\in B-b$ of their $BC$ states. In this display omitting $H$, the path from $L$ to $w$ must pass through the $F$ hull by label 3, and the path from $F$ to $w$ must pass through the $L$ hull by label 5. Since these two hulls are disjoint, this is impossible.

This proves the claim.

## 23. Conflicts on five parts

Assume every $53$ pivot admits the six designated rows with both endpoints bare, with $13\le n\le23$. In particular every core cut is globally unblocked, since four rows expose it. Fix a pivot $H$ and its parts $A,B,C,p,q$. The links of each label are disjoint on these parts. Project by keeping its links and making unused parts singleton states. A nontrivial projection has two links of sizes $2,2$ or $2,3$.

We show two things.

* Every minimal incompatible family of projections contains a whole designated pair $I_X$. Moreover no row retaining the family can have centre $X$ with both endpoints bare.
* At least one $G_X$ has compatible projections.

### A necessary local condition

Suppose a minimal conflicting set $L$ of projections is retained in an $X$-centre row with both endpoints bare. Replace the other cores by markers and keep $p,q$ and the taxa of $X$. Work in this tree before pruning any of the taxa of $X$. A projection touching $X$ with one link allows insertion of a new marker for $X$ in the component containing that link after removing the hull of its other link. A common point of all these components would give a projected display by inserting the marker and then dropping $X$. A common point at a leaf can be used by subdividing its incident edge. A label missing $X$ in both links contributes no condition. The subtree intersection property gives two disjoint components.

Thus two touching links have disjoint portions in $X$, and their supports have no part in common except $X$. Each of these labels needs an extra pure state in $X$. Unless one has a pure block there, their total gap count there is at least $|X|$.

Use an exact display test on the indicated restriction. For any list of co-retained profiles, take each possible size of $X$ and give each taxon there a tuple of symbols. In a coordinate a taxon is in the touching link, a pure block, or a gap. A touching link needs at least one taxon, a pure block at least two. Match the exact gap counts. Impose the necessary disjointness just found, trying each possible pair. The four exterior terminals carry their link symbols, or are free in a label with no corresponding link. These terminals are valid because both other cores have been marked off and $p,q$ are individual leaves.

Enumerate nondecreasing tuples of rows, treating gaps as free. Keep one copy of any repeated row, which is a restriction. Root at the last leaf. To realize a subset away from the root, it must have an unblocked boundary. If it is nonsingleton it must also split into two realizable nonempty children. This tests a binary display exactly. A hull intersection of distinct blocks would force a common edge by binarity. For rejection it suffices to allow independent choices of alignments in different rows. To check the size bound one may take the largest successful size at each core and require their sum to reach eight (a weaker test than eleven), stopping earlier if impossible.

### Joint retention

There are 25 nontrivial projections and 15 binary trees on the five parts, each specified by two disjoint cherries. Enumerate the 305 minimal conflicts of size two or three by testing for a common tree. This suffices by the five-taxon bound. Retain all possible profiles on each projection, with at most one further pure block and the required number of gaps for type $42,52$ or $53$. If a link joins both other cores but misses $X$, at least two states must meet $X$ by a retaining designated $X$ row. For a $53$ profile impose this and the unblocked core cuts on the transpose too. This leaves 334 profiles.

For a set of centres with common retention, try the possible pairs of touching links with no common exterior terminal, one pair for each centre. Each participation costs one extra pure state in its core. There are at most two such states for a projection of sizes $2,2$ since the unused part costs a state, and at most three for sizes $2,3$.

Apply these tests to joint retention at all three centres. Try the profile choices and possible core sizes with each core at least two, all three totalling at least eight and at most $21$. Use the disjointness bounds above. There are 696 lists of profiles to test. The local display checks exclude every one.

Any minimal conflict must therefore contain a whole $I_X$ since otherwise a retaining designated row would exist for every centre. It can contain only one such pair by its size. A retaining bare-endpoint row centred at $X$ is now impossible because it would give joint retention with the other two centres.

### Two conflicting pairs

Suppose each $G_X$ has a projected conflict. Point $X$ to $Y$ if the chosen minimal conflict in $G_X$ contains $I_Y$. This gives one arrow out of each vertex and no loops. Each chosen conflict consists of its indicated pair and at most one further label.

For two conflicts with different indicated pairs, suppose neither has an extra label in the other's indicated pair. Taking one member of each pair and **at most one** extra must give compatible projections. There is no whole designated pair in such a set. The restriction to one extra avoids any issue if the extras together form the third pair. Among 705 ways to specify a minimal conflict and distinguish its pair, 1,680 ordered combinations pass these tests. All have two conflicts of size two.

A directed two-cycle therefore gives two conflicting pairs. In a three-cycle, unless this same check applies, each conflict must take its extra label from the next pair on the cycle. Write the three pairs as $(a,a'),(b,b'),(c,c')$, where $a,b,c$ are the chosen extras. The triples $(a,a',b),(b,b',c),(c,c',a)$ must be minimal conflicts, but all eight choices of one from each pair must be compatible. Trying the 25 possible projections per label gives no such arrangement.

We may thus take two conflicting pairs, $I_A,I_B$. Apply the contact conditions to $I_A$ at $B,C$ and to $I_B$ at $A,C$. For the local test at $C$ retain all four simultaneously. At $A$ test both members of $I_B$ with either member of $I_A$ in turn. At $B$ use the reversed roles.

If all four projections leave unblocked some flank with a gap, five combinations of projections survive the preliminary checks. The size and disjointness conditions leave twelve lists of profiles, all excluded by the local display tests.

Otherwise in the extra row every endpoint must be bare. A star is impossible since some flank would have a gap. By joint retention its centre must be $C$ and there are three $C$ rows retaining both pairs. Use two additional restrictions.

1. The other two cores $A,B$ now have five exposures each. In addition to a crossing, a pure block at either would force the crossing central at least four times, exceeding the new cap of three.
2. The two pairs are retained together in three $C$ rows. If a touching portion in $C$ meets a pure block of its partner, the partner's exterior link is central in all three such rows by the disjoint insertion regions. Indeed the partner's pure block meeting the first touching portion goes outside its own insertion component. Join a taxon in that intersection to a taxon in the partner's touching portion. This path goes from outside the partner's insertion component to inside it and so meets the partner's exterior-link hull. The path stays in the hull of $C$. Replacing the two other markers by their original subtrees preserves this intersection, which forces the exterior link central in the actual display. Its crossing is central in three other designated rows exposing $C$. This leaves only one row for its pure block, impossible. Consequently both labels have at least one gap in $C$. If at most one has a pure $C$ block, their gaps cover $C$.

The checks leave 156 combinations of projections and 76 lists of profiles before the local display tests. Only two lists pass, interchanged by swapping $p,q$. Necessarily $(|A|,|B|,|C|)=(3,3,2)$, giving $n=10$, impossible. The full check `joint.py` therefore proves both statements.

## 24. Neighbouring characters and the upper bound

Fix a multiple $H$. For each of its cores $X$, let $I_X$ be the two designated nonpivot omissions forced to have centre $X$, and $G_X$ the five other nonpivot labels. Choose $A$ with compatible projection on $G_A$. The marked table on $A$ is incompatible on $G_A$. Otherwise join to the marked displays on $B,C$ from the two rows of $I_A$, using the projected tree. This displays $H,D_A,G_A$, impossible. Any minimal marked witness contains
$$
 N(H)=I_B\cup I_C
$$
since their omissions expose $A$. It follows that $|A|\ge5$ by the tiny bound, accounting for the marker.

For $J\in N(H)$ at least two of its blocks meet $A$ by marked essentiality. At least two meet the exterior. For example, suppose $J\in I_B$ and take $i\in I_C$. If at most one block of $J$ met the exterior, join the marked $A$ from omission $i$ to the marked exterior from omission $J$. The exterior would impose no further condition from $J$ and the bare $C$ flank from omission $J$ would be preserved. This would give a display of omission $i$ with $C$ an endpoint, contradicting its forced centre. Exchange $B,C$ for $J\in I_C$. Hence $J$ is multiple, with exactly one block $U$ crossing $A$, one pure block $V\subset A$, and one exterior block $W$. Here the boundary is unblocked. There is just one core with compatible projection on its $G$ set. If two existed, a label in the intersection of the two associated neighbour sets would have to meet both cores in at least two blocks each. Some block of that label would meet both cores, and those two cores of $H$ would both cross its boundary. This contradicts unblockedness at that multiple pivot. Write $X_H=A$ for the unique root.

### Reciprocal neighbours

For any multiple $H$ and each $J\in N(H)$, write $U_J,V_J,W_J$ for the crossing, inside and outside blocks of $J$ at $A=X_H$. Write $I_Z(J)$ for the two designated omissions at block $Z$ of $J$.

For every $i\in N(H)-\{J\}$ there is a display of omission $i$ exposing $A$. In this display $U_J$ is central for $J$, since the path between the hulls of $V_J,W_J$ uses the edge crossed by $U_J$. Each omission in $I_{V_J}(J)$ or $I_{W_J}(J)$ forces its own centre in **every** display, and neither pair contains $J$. The four labels in these two pairs therefore exhaust the complement of $N(H)$ in the eight-label family $F$. In particular
$$
 I_{U_J}(J)\subseteq N(H)-\{J\},\qquad
 X_J=U_J\quad\Longrightarrow\quad N(J)=F\setminus N(H).
$$

Now choose $H$ with $|A|=|X_H|$ minimum over all multiples. For every $J\in N(H)$ we have $V_J\subsetneq A$, so $X_J\ne V_J$. If some $J\in N(H)$ has $X_J=W_J$, choose one with $|W_J|$ least among these cases. Take $L\in I_{U_J}(J)$. Then $L\in N(H)\cap N(J)$. At the root $W_J$ of $J$, one block of $L$ lies strictly inside $W_J$. Since $W_J$ misses $A$, this can only be $W_L$. Thus $W_L\subsetneq W_J$, and the choice of $J$ rules out $X_L=W_L$. It follows that $X_L=U_L$. This is also the crossing block of $L$ at $W_J$, since $V_L$ misses $W_J$ and $W_L$ lies inside it. Applying the complement relation to $L$ at both $H$ and $J$ gives $N(H)=N(J)$, impossible since $J\in N(H)$ and $J\notin N(J)$.

Put $S=N(H)$. Every $J\in S$ has root $U_J$ and $N(J)=F\setminus S$. In particular $H\in N(J)$. Every member of either neighbour set is multiple, so all eight labels are multiple.

### The marking at the minimum root

For $J\in S$, the block $A$ of $H$ crosses $U_J$ since it meets $U_J$ and contains $V_J$. By $H\in N(J)$ one of $B,C$ is wholly in $U_J$ and the other misses it. Write $D$ for the missed core. Choose a designated omission in $I_D(H)$ different from $J$, possible since the pair has two labels. In this display the path between the two other core hulls of $H$ meets the hull of $D$. The block $U_J$ meets both of those other cores, so its hull meets the hull of $D$. Since $V_J\subset A$ and $U_J$ misses $D$, the absence of a gap of $J$ in $D$ would give $D\subseteq W_J$, contradicting the disjoint hulls of $J$.

Thus at most one gap of $J$ lies in $A$. With marker $*$ the marked character of $J$ has the two blocks $V_J$ and $(A\cap U_J)+*$, and at most one singleton. Its marker block is nonsingleton even when $A\cap U_J$ has just one taxon. This includes the binary case when there is no gap in $A$.

Let $K$ be the unique label in $G_A\setminus S$. Every minimal incompatible witness on marked $A$ in $G_A$ contains all four members of $S$. It cannot be $S$ alone. The rooted growth argument of Chapter 2 bounds a minimal ordinary obstruction with common nongap $*$ and at most one gap per label by three, since a witness of size $t$ needs at least $t-2$ gaps in one label. Therefore $S$ has a marked display and all five labels of $G_A$ are essential.

At least two blocks of $K$ meet $A$. If at least two blocks also met its exterior, the unblocked boundary and the three-block count would give one crossing block with the two others on opposite sides. In each of the four omissions in $S$, the display exposing $A$ would make this crossing block central for $K$. This exceeds the cap of three from Chapter 22. The exterior contains at least six taxa, so it meets exactly one block $Y$ of $K$. Denote the other two blocks by $P,Q\subset A$. On marked $A$ the states of $K$ are $P,Q$, the state $R=(Y\cap A)+*$ and its singleton gaps in $A$. If $Y$ misses $A$, then $R$ is just the fresh marker.

The five-label arity bound of Chapter 2 gives a marked total of at least 16. The four labels of $S$ contribute at most twelve, so $K$ has marked arity at least four. Thus $K$ has a gap in $A$ and at most one gap outside. Both $B$ and $C$ have at least two taxa, so $Y$ meets both. In particular $Y$ crosses every $U_J$ for $J\in S$. Since $K\in N(J)$, one of $P,Q$ is entirely inside $U_J$ and the other is disjoint from it. Denote the latter by $T_J$.

### Adding two clades

Root a marked display of $S$ at $*$. For each $J\in S$ take a clade $C_J$ containing $V_J$ and avoiding the marker block of $J$, using an edge separating its two blocks. Thus $C_J$ can add to $V_J$ only the possible single gap of $J$ in $A$. Each $C_J$ avoids the member of $\{P,Q\}$ other than $T_J$ and contains all but at most one taxon of $T_J$. In particular it meets $T_J$, since $T_J$ is a block. Clades with different $T_J$ are disjoint, as neither can contain the other.

If $C_J$ meets $R$, it must contain all of $T_J$. Indeed an omitted taxon of $T_J$ would be the only gap of $J$ in $A$, forcing $C_J=V_J$. Then both $T_J$ and $Y$ cross the boundary of $V_J$ in the original table. The first meets $V_J$ but has the omitted taxon outside, and the second meets $V_J$ through $R$ and also meets the exterior of $A$. This contradicts global unblockedness of every core of the multiple $J$. When $R=\{*\}$ no $C_J$ meets $R$.

For $T=P,Q$ form
$$
 D_T=T\cup \bigcup_{J\in S,\ T_J=T,\ C_J\cap R=\varnothing} C_J .
$$
These two sets are disjoint and avoid $R$. Fix $J$ with $T_J=T$. If $C_J$ misses $R$, it lies in $D_T$. Otherwise it contains $T$ and hence intersects each clade in the union. By nesting it contains each of them, since none contains a point of $R$. It therefore contains $D_T$. Clades of the other class are disjoint from $D_T$.

Thus the $C_J$ together with $D_P,D_Q$ are nested or disjoint. Adjoin $A$ and all its singletons to this collection, counting equal sets once. Attach each proper subset of $A$ in the collection to its least strict superset there, and attach the marker leaf $*$ to $A$. The clades $C_J$ still separate the two blocks of each $J$. The disjoint clades $D_P,D_Q$ contain $P,Q$ respectively and avoid $R$, so the hulls of $P,Q,R$ are pairwise disjoint. All remaining singleton states impose no condition. This gives the impossible marked display of $G_A$ and excludes the last multiple.

The reciprocity argument and the final insertion of clades each have a Lean proof from explicit hypotheses. Chapter 25 gives the entry points. An earlier, independent way to finish this step uses the projections and support matrices described in `structure/matrix-route.md`. Its last test considers 930 matrices before the binary and gap restrictions and rejects all remaining choices. This provides an additional check of the same conclusion from the preceding reductions.

### The ordinary case

Every remaining label has two blocks and $n\ge13$. We prove a stronger result on this fixed ground set.

**Two-block theorem.** Among five-state characters on $n\ge13$ taxa with at most two blocks per character, checking every five characters suffices, and four do not suffice. No seven-character arity calculation is needed for this statement.

Suppose there is a character-minimal obstruction with at least six labels, all ordinary. Choose one on the same taxa with the least total number of states. Write $m$ for its label count. A label is an owner of $x$ if it has a gap there. Each $x$ has an owner, since otherwise we could root there and use the conflict bound of five in Chapter 2. A sole owner would contradict Chapter 3, since there is no multiple character. Each label has at most three gaps, so $2n\le3m$.

Fix an owner $P$ of $x$ and assign $x$ in turn to each of its two blocks. Each assignment decreases total arity and preserves incompatibility. Thus a minimal incompatible witness uses the modified $P$ and a set $W$ of at most four old labels. The two sets of old labels cover all $m-1$ companions of $P$. Indeed, in a display omitting any companion, an edge separating the two blocks of $P$ places $x$ on one side. The corresponding assignment is displayed, so its witness must include the omitted companion. In particular $m\le9$.

Now $2n\le3m$ forces $m=9$, and since $n>m$ some taxon has just two owners $P,C$. Use the two witnesses at $P$ for this taxon. Each set $W$ has at most three members other than $C$. This follows at once if $C\in W$. If $C\notin W$, root at $x$ in the modified witness. With $P$ unchanged, this family displays since $C$ is absent. The display forces the opposite assignment, since the chosen assignment is incompatible. A witness of five labels would contradict the gap-cover lemma of Chapter 2. This again leaves at most three old labels.

The two sets cannot cover the seven nonowners. This rules out the ordinary case and finishes the proposed unrestricted upper bound from the stated inputs.

For sharpness use a path on six distinct taxa and make all additional taxa common members of a root block in every character. For each of the five edges take the edge as one block and also place in its root block each path endpoint outside the edge. All other taxa are singleton states in that character. Rooting at an additional taxon gives a conflict of all five edges. Every conflict requires an end edge to supply a root state, then the other end edge and by connectivity every intervening edge. Thus every proper subfamily has a display.

More generally, fix $s\ge2$ and $n\ge4$. Among characters with at most $s$ states and at most two blocks, if one taxon is in a block of every character the threshold is exactly $\min(s,n-2)$. Each essential character has at most $\min(s-2,n-4)$ gaps, so the rooted growth bound applies. The same path with $\min(s,n-2)$ edges gives equality. Both sharp statements are formalized in `Sharp.lean`.

### A sharp result for any number of states and at most two blocks

The restriction to at most two nonsingleton states has an exact answer for every fixed state limit on sufficiently many taxa. Write $d_s(n)$ for its threshold on a fixed set of $n$ taxa when there are at most $s$ states per character. Then
$$
s\ge4,\qquad n>(s-1)(s-2)\quad\Longrightarrow\quad d_s(n)=s.
$$
For example the thresholds six and seven hold from 21 and 31 taxa respectively. If some taxon is a singleton in at most one character, the sharp threshold in this narrower class is already $s$ on $n\ge3s-5$ taxa. These sufficient sizes need not be the smallest possible.

Here is the argument. The separate note `formal/Potential.md` gives the details and `ValueThreshold.lean` and `ValueException.lean` prove the statements. No enumeration is needed.

### An inequality for each request

Choose a partial split with blocks $A,B$ and gaps $\{x\}\cup G$ and assume the remaining family is compatible, with $x$ a nongap in all of it. Root at $x$. Write $P_i$ for each old away block and $R_i$ for its root block with $x$ removed. Put $X=A\cup B$ and $h=|G|$. Assume any two old requests have a common defined point on $X$, a point in a block of each. The condition $n>1+h+2(s-2)$ ensures this, even for a request paired with itself. In particular $n\ge3s-5$ suffices.

Call a request neutral when $R_i$ misses $X$. Its away block meets $X$, and any two neutral away blocks meet there. Name the sides so that every neutral away block meets $A$. Give the points of $A$ value zero and the points of $B$ value one. Give the $h$ other points besides $x$ nonnegative variables. A nonneutral request requires constant value on $P_i$. A neutral request requires
$$
z_v\ge2z_u\qquad (u\in P_i,\ v\in R_i).
$$

For any subfamily of old requests, consistency of this system means exactly that **both** choices of side for $x$ in the pivot are feasible, possibly on different trees. In one direction, a conflict for either choice gives a connected away union containing points of both values zero and one. A neutral request cannot attain the maximum on its away block, as its root must hit the union. Every other away block, including the pivot's, has constant value. Thus the maximum propagates through the union, a contradiction.

Conversely, minimize the inconsistent list of old requests. Every component of their away blocks meets $X$, since a component missing it could be set uniformly high. Each neutral root meets the away union, since a root missing it could likewise be set high when reinserting that request. Some component meets both sides, for otherwise setting just the components meeting $B$ to one, and everything else outside $B$ to zero, would work.

Suppose both placements pass. Select a shortest away chain from $A$ to $B$. For either side $Y$ the union of the selected away blocks together with $Y$ must miss some selected root. Otherwise there is a conflict with pivot away side $Y$. Call such a request silent for $Y$. Two requests silent for opposite sides must meet in their away blocks on $X$, by considering a common defined point. Thus on the shortest chain only one position can be silent and it is silent for both sides. Its root is neutral.

Extend the selection by a shortest sequence of further away blocks from $X$ or the existing away union to this silent root. Such a sequence exists by the two properties of the minimized list. The extension connects with the selection after adjoining at least one pivot side. Some request must again be silent for that side. All earlier possibilities are lost, and the new silent request must meet the old silent away block on $X$ by the common defined point condition. Only the first new block can do this. The selection itself is consequently connected, and that same first block must be silent for both sides. The extension can now be repeated, which is impossible in a finite list.

### The two certificates

An inconsistent system in $h$ variables has a nonnegative linear combination of its inequalities giving $0\ge1$. One can choose a vertex of the polyhedron of such certificates on the available rows, with independent positive columns in dimension $h+1$ after adjoining the constants. This bounds a minimal inconsistent list by $h+1$ requests. Furthermore two adjacent vertices have at most $h+2$ positive columns between them, since the dependence space on their joint support has dimension one. Any two vertices are linked by edge steps. The note gives elimination and connectivity proofs.

In a critical family of size greater than $s$ with $x$ a gap only at the pivot, each placement fails already on a proper subset of old requests by rooted growth. A failure for each placement must together use all old requests, since omitting any one allows some placement. Take a certificate vertex for each proper failure and connect them in the full certificate polyhedron. Every vertex support fails at least one placement. Either one vertex witnesses both, or there are consecutive vertices of opposite types. Hence there are at most $h+2$ old requests and at most $h+3\le s$ characters in all. This proves the assertion for a single exceptional character. If its arity is bounded by $b$ with $3\le b\le s$, the sufficient size improves to $2(s-2)+(b-2)+1$.

### Counting owners

Choose a critical family of size $k>s$ minimizing the total state count on the fixed ground set. Since $n>(s-1)(s-2)$, every point must have at least two gap owners. Thus $2n\le(s-2)k$. Assigning any gap to either side of its pivot decreases the state count. A minimal obstruction for each assignment therefore uses at most $s-1$ other characters. The two lists cover all the others, giving $k\le2s-1$. The inequalities force equality, and some point has exactly two owners since $3n>(s-2)(2s-1)$.

Use that point as $x$ and one owner as pivot. Each assignment witness contains at most $s-2$ nonowners. Indeed this is immediate if it includes the second owner. Otherwise the opposite placement passes on the same witness, since deleting the second owner allowed a display with the original pivot. Every proper old sublist passes both placements. The single-certificate bound gives at most $h+1\le s-2$ old requests. Two witnesses cannot cover all $2s-3$ nonowners. The preceding path construction proves sharpness.

In particular the four-state threshold for at most two blocks is $2,3,5,4$ on four, five, six and at least seven taxa respectively. The small cases use the quartet and six-taxon results and the lower examples. `Five.SparseFour.spectrum` proves this entire sequence. This restricted conclusion also follows from the classification proposed by [Lane Watkins](https://projectdiderot.com/papers/bdae610e-cfa9-4403-a9c0-0e535b8a2eb1) if that classification holds.

### The full sequence for at most two blocks

As a separate consequence, write $h(n)$ for the local threshold for at most five states and at most two nonsingleton states per character on a fixed set of $n$ taxa. The preceding sharp result and a small finite test give

$
h(4)=2,\quad h(5)=3,\quad h(6)=5,\quad h(7)=7,\quad h(8)=6,\quad h(n)=5\quad(n\ge9).
$

The decrease after seven taxa is possible because replicating a singleton can create a third nonsingleton state. The path construction supplies the lower bounds on four, five and at least nine taxa. On four taxa two different required quartets already conflict. The five-taxon upper bound follows from Chapter 2. Use the known four-state obstruction on six taxa, the example of Chapter 1 on seven and any of A to D from Chapter 4 on eight. Each has just two nonsingleton states per character.

For each $n=6,\ldots,12$ run the pivot and cover test of Chapter 4 with two blocks, at most three gaps and no interchange or taxon minimality requirements. Seek any obstruction whose size exceeds the proposed threshold. The respective numbers of pivot orbits are 28, 148, 803, 3,978, 19,044, 88,330 and 403,361. No test has a hit.

The supplement `spectrum/` repeats the first four calculations on all labelled trees, with a separate incremental transversal computation. At six, seven and eight taxa we also enumerate all solutions attaining the stated thresholds. Before expansion there are 6, 147 and 77,976 class selections, respectively, in each calculation. Expand all choices of representatives of equal incidence classes. Canonicalize as in Chapter 4, now using the list of own and opposite block sizes at the positions where each taxon occurs in a block. This gives 1, 6 and 9,422 types. The seven-taxon count reproduces [s-d-h #661](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/661).

On eight taxa there are 9,313 types with trivial automorphism group, 94 with group order two and 15 with group order four. This gives 377,546,400 labelled families, with state names and the order of characters ignored. Each of the 9,422 types passes the obstruction test against all 10,395 trees. For each type the count of expanded selections weighted by the orbit size of the reference tree and pivot agrees with an independent sum over least-frequency pivots and their omission trees. The finite searches remain separate from the formal lower bounds in `Spectrum.lean`.

### Consequence for the four-state question

The same argument gives $f(4)=5$. This conclusion has already been proposed by other contributors, including [npnelson in #551](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/551) and [0thomas in #1255](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1255). Here it follows from the stronger five-state statements.

Suppose a four-state obstruction has at least six labels. The upper bound just proved leaves at most seven. Seven would require five states in every label. With six labels, minimize the taxa under restriction. Every taxon is a gap in some column. Since every column has at least two blocks, each has at most two gaps. Thus there are at most twelve taxa. At most six taxa are impossible by the quartet test in Chapter 2. At each size $7\le d\le12$ all six labels are low, so the six-character exclusions of Chapter 4 apply.

For clarity, the known lower bound has a small witness. Take $a_1,a_2,a_3,b_1,b_2,b_3$. Use the four quartets
$$
 a_i a_{i+1}\mid b_j b_{j+1}\qquad(1\le i,j\le2)
$$
and the fifth quartet $a_1 b_1\mid a_3 b_3$. Each specifies a four-state character with the two unused taxa as singleton states. The first four require the path union joining the $a$ taxa to be disjoint from the corresponding union for the $b$ taxa. Both paths in the fifth quartet must then cross the same separating edge. Conversely, omitting the fifth permits a split into the $a$ and $b$ groups. Omitting the quartet indexed by $(i,j)$ permits a central edge with the two initial segments through $a_i$ and $b_j$ on one side, and the two final segments on the other. Attach each of these four nonempty segments as its own branch. The fifth quartet uses the two sides separately, and in each retained indexed quartet at least one pair is confined to its own branch. This is the four-state instance of the [known lower-bound construction](https://arxiv.org/abs/1205.5779).

### A finite test for any proposed threshold

This last result is independent of the upper-bound argument. Write $B(w,d)$ for the assertion that compatibility on all subfamilies of size at most $d$ implies compatibility for any family with at most $w$ states per character, on an arbitrary finite nonempty set of taxa. For any two given natural numbers $w,d$, the truth of $B(w,d)$ is decidable. The following bounds give one proof.

Assume $2\le w\le d$. If $B(w,d)$ fails, then it fails with some number $k$ of characters and $n$ of taxa satisfying
$$
d<k\le 1+\left\lfloor\frac{(d-1)\max(4,w-1)}2\right\rfloor.
$$
For some integer $2\le b<w$ we also have
$$
k\le 1+(d-1)b,\qquad n\le (w-b)k.
$$
The last right-hand side may be halved when $w<d$, $d+1<k$ and $1+(d-2)b<k$. The same $b$ works in the last two inequalities and the halving rule. The bounds concern the existence of one counterexample.

**Proof.** Choose a character-minimal obstruction with more than $d$ characters, minimizing the number of characters, then the number of taxa, then total arity. Every taxon deletion now has a display. An obstruction surviving such a deletion would need all $k$ characters, since any proper subfamily has a display before deletion. By singleton coverage, every taxon is a gap somewhere.

If a proposal of arity strictly below that of every character fails on some proper subfamily, choose a minimal obstruction in the proposal and that subfamily. It uses the proposal and at most $d-1$ old characters by the first and third minima. Every omission admitting the proposal must omit one of these old characters. The same count applies when assigning a gap to a block of its own character, since this cheaper assignment implies the original character. Every display retaining the character allows some assignment by taking a nearest block. Thus a character with $b$ blocks and any gap gives $k-1\le(d-1)b$.

For a character with two blocks and no gaps, one marked side is an obstruction on all $k-1$ remaining characters. Its ground set is smaller. Hence $k-1\le d$. Likewise no nontrivial full split can be admitted on every omission. Otherwise every subfamily of at most $d$ characters would admit that split. Both marked sides would be compatible by the two minima on character and taxon counts. Gluing would give a display.

Suppose $k-1>2(d-1)$. Every two-block proposal cheaper than all original characters is admitted on at most $d-1$ omissions. This follows by induction on its arity. For no gaps use the full split argument. With a gap, its two assignments cover every admission and each works on at most $d-1$ omissions by induction. The proposal therefore fails on some omission, so the earlier count applies to the proposal itself.

Choose a least-arity character having fewer than $w$ blocks. Such a choice is immediate if the minimum arity is below $w$. Otherwise choose any character with a gap. It has $a\ge3$ blocks, since both two-block cases have been excluded. In each display retaining this character, at least two blocks can be separated individually from all the others, by taking leaves of its block tree. Each separation gives a two-block proposal with the original gaps. Its arity is strictly smaller than the least arity. Counting these admissions gives $2(k-1)\le a(d-1)$, proving the character bound.

For the taxon count give each gap occurrence weight two, except as follows. If $w<d$ and $k>d+1$, a full split is cheaper than every character and has at most $d-1$ admissions. At a private gap each assignment has at most $d-2$ admissions. Indeed, if it had $d-1$, replace its owner by that assignment. Any subfamily of size at most $d-1$ containing the assignment misses at least one admitting old character, so has a display. The other subfamilies are compatible by omission of the owner. The replaced family has a common nongap and arity at most $d-1$. By the compression argument of Chapter 2 its graph off this taxon is disconnected. Take a nontrivial split obtained by grouping components. Every compatible subfamily admits that split, by separating the components at the common nongap. This supplies the split in all $d-1$ admitting omissions and also in the omission of the owner, a contradiction. If the character has $b$ blocks, privacy would imply $k-1\le(d-2)b$. Give weight one to each occurrence ruled out as private by this inequality. Every taxon receives weight at least two. Choose a character of maximum total weight. It has a gap, and its number of blocks $b$ gives the stated joint bounds by averaging.

The decision procedure enumerates the admissible sizes, all complete matrices at each size and the binary tree tests for compatibility. The two-block lower bound excludes $d<w$ for $w\ge2$. When $w\le1$ all characters are compatible. This finishes the decision proof.

### Size bounds in five states

At $(w,d)=(5,7)$ there is a further saving. At eight characters $n=24$ would require all characters to have exactly two blocks by the state count, contrary to the two-block result on thirteen or more taxa. At nine characters or more the six-admission split bound leaves three failed omissions. The private assignment bound of five leaves at least two failures among omissions retaining the owner. The latter count gives the private-gap comparison, and the former rules out two agreeing representatives. Indeed Chapter 15 shows that their cherry could fail in at most two omissions.

Here is the count giving $4n\le10k+1$. We may assume $n\ge13$, since the inequality holds for smaller $n$ and $k\ge9$. Let $t$ be the number of multiples, $b$ their total number of blocks, $g$ the number of gap occurrences, $h$ the number in multiples and $p$ the number of private ordinary gaps. The two-block theorem gives $t\ge1$. By Chapter 16 there are at most $1+b-t$ tuple classes and at most $k-t$ further cuts. No part can contain two representatives. This gives $p\le1+b-t+k-t$, also immediate when $t=k$ and $p=0$.

Every taxon contributes at least once to $g$. A taxon counted only once contributes to $h$ or $p$. Thus, using $g\le3k+2t-b$, $h\le5t-b$ and $b\ge3t$, we get
$$
2n\le g+h+p\le4k+2t+1,\qquad 2n\le2g\le6k-2t.
$$
Adding gives the claim. At twelve characters the preceding price rule gives $n\le24$.

At thirteen characters every character costs at least four states. Indeed a two-block proposal with one gap has at most seven admissions. With eight admissions each of its full split witnesses on at most six old characters leaves two extra omissions, so the same two marked witnesses and contradiction as in the one-gap argument apply. A gapless three-block character requires at least $2(k-1)$ admissions of its three full divisions, but they contribute at most eighteen in all. Likewise a three-block character with just one gap cannot occur, since each division is now cheaper than every character and misses an omission, reducing its admissions to at most six.

In fact there is no three-block character $P$ with two gaps either. Each of its two-block divisions $Q$ has four states and must miss some omission. Otherwise the two choices at a gap of $Q$ cover thirteen omissions. Each choice is a cheaper proposal of three states missing at least one omission, with at most six admissions. Extract a minimal witness to failure of $Q$ at a missed omission. If the witness has at most seven characters, then $Q$ has at most six admissions. Otherwise the minimum forces a tie on replacing the omitted character. In particular the omitted character costs four states, so the tied minimum contains $P$ as well as its division. In the tied minimum the division itself contributes at most $k-2$ admissions among omissions keeping $P$, since it fails when its own copy is omitted. Each other division fails on omission of $P$ because two distinct divisions together imply $P$. Being cheaper than $P$, each contributes at most six. The required $2(k-1)$ exceeds $k-2+12$. This excludes the tie, and three divisions at six each again do not suffice.

Consequently a character contributes at most three units to the doubled taxon count, or at most two if it has more than two blocks. For $n\ge13$ there must be at least two characters of the latter kind. Otherwise set aside the one possible exception, or any one character if none is exceptional. Choose a remaining two-block character, which has a gap since its cost is at least four. In either assignment at that gap, a minimal witness uses at most six old characters. Discounting the exception leaves at most five. If the exception was absent this follows from the two-block theorem. But the two witnesses must cover the eleven old characters other than the exception. Hence $2n\le3k-2$ at $k=13$.

The resulting taxon ceilings for $k=8,9,10,11,12,13$ are respectively $23,22,25,27,24,18$. The separate joint reduction in Chapter 25 uses smaller limits because it also tests the seven-character arity assertion.

### What the finite test enumerates

Write the joint bound as $2n\le c_b(w-b)k$, where $c_b=1$ if the halving rule applies and $c_b=2$ otherwise. Loop over $k$ in the character range and $n\le(w-2)k$. For a size to survive there must be at least one $b$ in the indicated range satisfying both $k-1\le b(d-1)$ and this bound on $2n$. For $n\le6$, also require $k\le5$ by the quartet lemma in Chapter 2.

For each surviving size use just the taxa $1,\ldots,n$. For every alphabet of size $1,\ldots,w$, enumerate all surjective words of length $n$. Take ordered lists of $k$ words from their union, permitting repetitions. Each character matrix occurs after relabelling its states, since a surjective word names exactly the observed states. Compatibility is unchanged by relabelling. Check sublists of length $d$. Any shorter sublist can be extended to one of length $d$, and compatibility passes to subfamilies. For a matrix passing the local check, test compatibility on the full list. In both tests recursively try binary splits of clusters, rooting at a fixed taxon and requiring at most one crossing state of each character at each cut.

The size filter can be evaluated separately from matrix generation. The following counts include the additional five-state restriction just proved.

| States | Proposed threshold | Largest character count | Largest taxon count | Size pairs |
|---|---|---|---|---|
| 4 | 5 | 9 | 14 | 19 |
| 5 | 7 | 13 | 27 | 103 |
| 6 | 10 | 23 | 69 | 683 |
| 7 | 13 | 37 | 136 | 2,381 |

The largest allowed taxon count of 27 arises at $k=11$. These counts concern possible dimensions. They give no lower bounds on the number of obstructions.

The procedure establishes decidability for a specified pair. An unbounded search through $d$ need not terminate for a fixed $w$. The proofs are in `NarrowCriterion.lean`, `FiveWidths.lean` and `MatrixTest.lean`. No full sweep of five-state matrices is used here.

## 25. Computational checks and scope

### What to verify

The proof has three substantial finite checks in addition to the shorter tables. For a review, distinguish a census, a decision for each item, and the proof that these items cover all mathematical possibilities. A zero in the last column of a program is meaningful only after the other two issues have been checked.

1. **Twelve taxa.** The 37 unlabelled binary shapes represent 654,729,075 labelled trees. There are 5,738,838 pivot orbits to cover. The helper `join12.py` requires the 37 paired results, with no hits of any of the three kinds. The independent orbit calculation and the separate positive controls test enumeration and the ability to find witnesses.
2. **The marked-table search.** The six profiles account for 435 tree shapes counted with profile multiplicity and 98,433 templates. The independent centroid census checks these numbers. `check_graph.py` reads every intermediate tree total, accounting for the recorded restarts. Two different algorithms also give the same normalized counters at every tree boundary for profiles 5 and 34.
3. **Seven-character formulas.** The inventory names the 5,693 profiles of Chapter 16. A case name such as `n13-r3-b4-007` specifies the number of taxa, number of multiple labels, maximum block count and zero-based index within that group. Regenerating a case computes the complete list of clauses including the DIMACS header. The ledger records a SHA-256 digest of that byte stream.

The alternate twelve-taxon computation shares the tree and pivot generation and the cover search. It disables the interchange test and checks deletions by rooted orders. On the positive controls at seven, eight and nine taxa and on shape 36 at twelve taxa, we also tested every deletion by the direct recursion on subsets described in Chapter 4. The two decisions agreed on 5,843,045 inputs, including 3,495,167 after an earlier failed deletion in the same family. The file `twelve/deletion_audit.py` repeats this check.

For the marked tables, a product of orders and a peeling test replaced the original display oracle across all six profiles. The 435 intermediate counter vectors matched. A separate split recursion checked a failed deletion for every one of the 2,263 terminal tables satisfying the multiplicity condition. These comparisons test the oracle and the terminal records. Both runs use the same generation of templates and contact covers.

The independent inventory check in `input_check.py` counts 290,180 labelled incidence configurations by multiplying generating series. It verifies the 6,253 orbits by expanding equal-type permutations. It tests 323,592 candidate splitter subsets and compares the surviving profiles with the exact IDs and sets of gap positions passed to the clause generator. It rejects two deliberately corrupted examples.

A separate orbit count in `orbits/burnside.py` reproduces all rows of Chapter 16 without importing the profile generator. A repeated gap row is a subset of at least two of the seven labels. For a permutation preserving the types, its fixed multisets have constant multiplicity on each orbit of these subsets. One copy of an orbit of size $a$ on subsets of cardinality $b$ costs $a(b-1)$ excess occurrences. Count by total excess and by the seven incidence counts, truncating at six excess occurrences and three per label. Fill unused slots with private gaps, requiring both slots on low labels to be shared. Average the fixed counts over the product of the permutation groups of each type. The identity term gives 290,180 arrangements with labels fixed within types. Averaging gives 6,253 orbits, of which 5,693 pass $p\le Q+7-r$. The script checks one distinct ledger case per surviving orbit and recomputes the 5,093,860 primary variables in the 114 checkpoint groups.

The short test in `formula-audit/` applies 84 assignments to primary variables across all 21 groups. It tests 18,720 primitive valuations and checks 1,131,940 cached predicate results against direct set operations. Each of the 1,307,906 source assertions has a distinct position within its trial. A second calculation predicts the set of failed positions. The interpreter compares that set with the actual failures and checks their raw clause indices among 17,570,440 clauses. All 126,312 failures matched. One of four negative controls deliberately moves a failure to another position in the same family, preserving the counts. All four changes are detected.

The longer test takes one additional assignment per profile. It checks the exact defining clauses of fresh disjunctions, the simplification of assertions and the positions of failures. It regenerates the DIMACS bytes for comparison with the proof ledger. Across all 5,693 profiles, the 114 checkpoints cover 36,683,955 assertion positions, 3,527,555 predicted failures on those assignments, 55,374,173 predicate checks and 890,725,600 clauses. The variable total is 235,875,501, of which 5,093,860 are primary variables. See `formula-audit/rollup.log`. A predicted failure means that a sampled assignment violates an assertion, as expected in an unsatisfiable formula. The tests sample valuations. Even with every profile covered, the implication from mathematical minima to satisfying assignments requires a proof.

Additional programs in `combinatorics/` enumerate the incidence profiles using doubly sorted binary matrices and compare every retained splitter set, 132,806 in all. They also give finite tests of the agreement and terminal arguments. The additional scripts in `upper-early/` generate trees using Prüfer words and check the gapless and one-gap cases. Those in `upper-reverse/` include a shorter merger test using just five path rows and three more cuts, and a separate search of the six designated rows. They use the same structural inputs as the corresponding chapters.

The smaller searches have separate controls. For example, the graph implementation compares colour-preserving elimination with a rooted search, the cyclic example is checked on every seven-leaf tree, and the insertion criterion can be tested by checking all completions of partial split systems on up to seven leaves. A control exercises a procedure and cannot replace its completeness argument.

### Propositional certificates

The replay uses CaDiCaL 2.1.2 with binary LRAT output. The program `trim.cpp` follows the positive dependencies of the final empty clause backwards, drops other steps, and renumbers the retained additions. It is an optimization only. The checker takes the original DIMACS input and checks the retained proof from scratch. The program requires a solver answer of UNSAT and a successful check with the expected numbers of original clauses and retained additions. A time limit, a truncated proof or an absent record does not give an exclusion.

`Check.lean` uses the standard Lean LRAT checker. `Stream.lean` processes sequences of additions with positive hints, checking them by reverse unit propagation and carrying the logical invariant for the current state across steps. The programs run as native executables. The completed ledger has 91 checks by the first program and 5,602 by the second. The 5,693 different formula digests account for 890,725,600 clauses. The retained proofs have 171,332,004 steps in 20,742,280,029 bytes. The proof of the checker invariant and a native run on a particular file are different kinds of evidence. In particular this does not place each concrete formula as a theorem in Lean's kernel.

On a four-clause example the two programs accept both an original and a reduced proof. Changing any one of its eight literal signs gives a satisfiable input, checked by trying all assignments. Both programs reject the proof on every change. They also reject a malformed header, a proof with an insufficient hint and a proof with the final addition removed. The two programs also agree on both proofs of profile `n13-r3-b4-001` with 260,462 clauses.

The replay instructions permit regenerating the formula and proof and saving a copy. The main distribution carries the source and a compact case ledger to avoid distributing many gigabytes of temporary proof files. A hash matches a file to a record. It is not a substitute for replay.

### A second search for the seven-character step

The `native/` supplement gives an alternative to the formulas at the end of the seven-character argument. It uses a separate proof about private gaps, followed by direct searches on possible tables. It shares the preceding structural reductions. It does not use the Boolean solver, its encoder or its certificates.

Before the splitter tests, Chapters 16 and 17 account for 6,253 gap profiles. The alternative starts with 6,249 of these, the four seventeen-taxon cases having been excluded analytically. It also tests 49 extra one-multiple cases with five blocks. Across its 6,298 profiles there are 442,216 connected candidate layouts after filtering. Of these, 383,752 admit a display and 58,464 fail a required deletion test. None survives. The counts can include different representations of the same table. A fresh extraction reproduced the logs byte for byte, including the positive controls. The supplement gives its own hypotheses and dependency order in `native/README.md`.

### Lean formalization

The 830 Lean modules in `formal/` compile against Lean 4.36.0 and its standard library. Run `sh check.sh` there to compile in a fresh directory, check 2,759 theorem axiom reports and replay the declarations with `leanchecker`. The reports contain only propositional extensionality, classical choice and the quotient axiom.

`Conflicts.lean` defines a rooted hierarchy as a list of pairwise nested or disjoint clades avoiding the root. Each character requires a separating clade for each pair of distinct blocks. It proves that a set of rooting requirements is feasible exactly when there is no connected conflict, and that compatibility is equivalent to some product of orders giving no conflict. The lists of blocks are stored in reverse order relative to Chapter 17.

`Insertion.lean` proves both insertion statements from Chapter 17. For a block not containing the root, the extra clade in the proof consists of the block together with all old clades cutting it. The no-double-crossing condition makes these extra clades compatible. `Cycle.lean` and `CyclicFamily.lean` prove that the seven-leaf example displays exactly when at least one character is absent, both in the mask model and using the general hierarchy definition.

`CellTree.lean` proves that every displayed nonempty column admits a quotient tree on its blocks. The proof removes a block isolated by a clade and recursively constructs the tree on the rest. When grafting the new leaf, choose as parent the old cell of any taxon of the removed block. No old edge can have its clade inside the new isolated clade, since it must contain some remaining block. Hence every taxon of the new clade had the same membership in every old edge. Reassigning them to the new leaf preserves all those cuts.

`Rank.lean` proves the conflict test with a selected set of request indices, the least selected index as root, and a tournament of earlier-neighbour comparisons. Repeated requests are allowed. `Omissions.lean` combines these two representations in `Five.obstruction_criterion`. For a list of characters with distinct inhabited disjoint blocks in each nonempty block list, it proves equivalence between minimal incompatibility and the conflict and deletion-display conditions. For each character there is a product of orders where every conflict uses the character, which justifies the extra occurrence clauses.

`SixBound.lean` proves that a character obstruction on at most six taxa has at most five characters, without a state bound. From six or more characters we could choose five distinct quartets all displayed on one deletion and each missed separately on another deletion. After fixing the first as $01\mid23$, `SixProgram.lean` rules this out by kernel reduction. It checks 45 quartet tests on 236 laminar collections, including unresolved trees. The proof of completeness works directly on the oriented clades.

`WeightWindow.lean` reduces the six-character total arity bound to a finite test on seven to ten taxa. A ten-taxon failure would have exactly one three-block character and all singleton occurrences private. A second implication uses the low-count tests of Chapter 4 to leave just seven and eight taxa with a small pivot. The remaining tests here are external. See `formal/SixProof.md`.

`Refinement.lean` constructs binary refinements preserving the nonempty clades and proves that the cut test suffices on each binary tree. `Quartets.lean` proves the expansion of each pair of blocks into quartets. `Cluster.lean` implements and proves a Boolean decision procedure by splitting one leaf set into two, with the correctness of the local cut predicate as its hypothesis. `Frontier.lean` proves that retaining inclusion maxima at every cluster gives exactly the same feasibility test for each subset of the companion pool. It proves the irredundant-cover characterization without interchange constraints. `Restriction.lean` proves the lifting rule for deleted taxa that can be represented by retained ones.

`Marked.lean`, `Binary.lean` and `Join.lean` prove the marked-side equivalence, the two-column loss argument, the reduction at a binary pivot and the general rule for joining compatible pieces. At most three pieces require no further skeleton test. `Growth.lean` proves the growth bound for critical conflicts and the ordinary common-root theorem. `Mixed.lean`, `Admissions.lean` and `Supplier.lean` reduce failure of the private-gap supplier conclusion to one of two explicit conflict patterns, in either orientation. The nine modules from `Corridor.lean` through `Opposite.lean` rule out both patterns on at least ten taxa. `Five.TwoWays.supplier` in `SingleOwner.lean` gives the character statement. The older projection argument through `Classes.lean` uses numerical inputs. It is retained as an optional cross-check.

Four modules address repeated uses of local compatibility. `Compression.lean` proves the colour compression argument in Chapter 2 and the common-split conclusion in Chapter 15. `MergeBound.lean` proves the private merger bound given the cap on split admissions. `Replacement.lean` derives the substitution rule and the split cap from bounds on smaller binary obstructions and the local-to-global implications on the marked sides. `Coverage.lean` proves singleton coverage by joining displays from two taxon deletions in the disconnected case.

`Articulation.lean` proves the bound on cut vertices used in the second argument of Chapter 6. `Nongap.lean` proves the taxon bound at a common nongap and the equality conditions. `Reattach.lean` proves the gap-to-block reattachment rule of Chapter 17, including the consequence for a failed merger, and the variant for forming a new pair. It works directly with clades by orienting them away from the moving taxon and then adjoining it to the clades containing its target block.

The incidence bound is also formal. `Incidence.lean` gives the two-column forest estimate and `MarkedRoot.lean` applies the rooted conflict bound to marked witnesses. The modules `Aggregate.lean` and `Boundary.lean` construct the witnesses, bound exposures and prove the summed inequality of Chapter 9. `Distinct.lean` gives another proof of the Chapter 6 nongap bound with distinct blocks counted only once.

Seven modules address the graph algorithms in Chapter 5. `Contacts.lean` proves the contact criterion and the necessity of private contacts. `Elimination.lean` proves the equivalence with legal vertex elimination. `RootTuple.lean` and `Promote.lean` give the root-block selection and change rules. `Components.lean` justifies testing components independently. `RootGraph.lean` proves the initial reduction with a prescribed clique of contacts. `RootSearch.lean` proves that the abstract recursive test terminates on finite support and that each verdict is correct. This covers arbitrary choices of eligible colour. It leaves the bit operations, search over row sets and the implementation of the recursion to be checked separately.

Four modules, `Bridges.lean` through `HullModel.lean`, relate this formulation to finite undirected trees with the taxa as their leaves. The tree condition is connectedness with every edge a bridge. The hull of a set is the intersection of the connected sets containing it. The formal proof constructs the tree of strict inclusions of clades, proves that its leaves are exactly the taxa, and proves the converse by separating hulls with edges. `Observed.lean` treats all observed letters, including singletons. `TreeCycle.lean` checks the whole matrix of Chapter 1 in this model.

The theorem `Five.Total.exact_question` in `Minimum.lean` identifies the proposed value seven with the exclusion of a lexicographically minimal obstruction with more than seven characters. `Partitions.lean` translates between full partitions and block lists. `Smaller.lean` and `MinimalTaxa.lean` justify the comparisons across different ground sets, taxon minimality, singleton coverage and the total arity count. `Extremal.lean` through `PrivateCap.lean` use the seven-character arity theorem as an explicit hypothesis for several further reductions, including the binary exclusion and the five-admission bounds on splits and singleton mergers.

Six modules beginning with `Interchange.lean` formalize additional pruning from Chapter 4. `Five.Pruning.Catalogue.criterion` treats pivot choice, exchange, incidence classes, branching and representative expansion for a complete library and a valid pruning rule. `StrongGates.lean` treats a stronger optional rule with separate assumptions on the terminal conditions.

The modules from `GapSides.lean` to `OneGapCap.lean` bound the admissions of an ordinary one-gap proposal. `CoreEstimate.lean` proves the six-member bound for a minimal marked witness on a core. The modules from `TinyPairs.lean` through `GaplessSeven.lean` prove that a gapless pivot in such a minimum has seven retaining rows. Given seven-character arity, `NoFourCores.lean` shows that the pivot has five blocks and either two or three good cores. The next step has a separate proof in forty modules from `FiveRows.lean` to `GapPatterns.lean`. It uses selected omissions at the good cores, with two finite calculations by kernel reduction. This proves `Five.Fifth.no_gapless` under the same seven-character hypothesis. See `GapProof.md` for the details.

`Plain.lean` and `TwoOwners.lean` use a separate descent at fixed taxon count. `Sharp.lean` proves the two exact thresholds from Chapter 24, including the path construction on every allowed ground set. Both statements concern the original tree model and have no computational premises. `Ordinary.md` gives a standalone proof. Given the small-set census alone, `Five.Total.last_case` proves that the remaining goal is exactly to exclude a minimum on at least thirteen taxa containing a column with at least three blocks.

`PeelRequests.lean` and `GraphProducts.lean` prove the order tests used by the alternative display calculations in Chapters 4 and 5. `Equality.lean` proves the four constructions in Chapter 4, including rigidity even with arbitrarily many added rows and the isomorphism test. It does not prove exhaustiveness. `Spectrum.lean` proves the two-block lower bounds from Chapter 24 and the reduction to the seven upper searches at fixed ground sizes.

`SevenConclusion.lean` treats the seven-character obstruction with a low character separately. Given the indicated range and private gap conditions, it derives the incidence and compatibility records used by the finite test. `SevenLabels.md` lists the precise prerequisites. The majority argument in `PairArgument.md` proves the needed cherry condition without a case enumeration. A further 37 modules through `PrivateThree.lean` discharge the private three-block proposal hypothesis. `ReducedSeven.lean` needs only the range conditions on a minimum and rejection of the mathematical records.

The independent test in `orbits/isolated_splits.py` fixes two disjoint pairs as pivot blocks on six and seven taxa. It compares feasibility of the inequalities with the two separate placements on all 105 and 945 binary trees. It tests every eligible single request and pair of distinct requests on both sizes, every eligible triple on six taxa and samples of longer lists. The 124,771 eligible tests include repeated samples. The general theorem below does not depend on this experiment.

`FourSpectrum.lean` formalizes the complete four-state sequence for at most two nonsingleton states. The proof is independent of any general four-state classification. For an arbitrary state limit the modules from `ConeLinear.lean` through `ConePair.lean` prove the rational linear certificate and support results. `ValueMaximum.lean` proves the equivalence with both placements. `ValueThreshold.lean` and `ValueException.lean` give the sharp thresholds of Chapter 24 in the tree model. The focused command `python3.11 -I -B target.py ValueThreshold ValueException` inside `formal/` compiles and kernel-checks 108 modules. See `formal/Potential.md` for a proof that can be read separately.

A second implication in `ShapeReduction.lean` uses 31 modules through `OrdinaryPrivate.lean`. These prove the sharing condition for ordinary low characters in a minimum. They assume at least thirteen taxa, exclusion of binary characters and the two six-character inputs `SixWeight` and `SmallBinary`. The first is the total arity lower bound of 24. The second is the restricted binary witness inequality described in `formal/OrdinaryPrivate.md`. The remaining shape conditions and rejection of the mathematical records still have to be supplied.

Further arguments narrow those shape hypotheses. For a minimum with at least thirteen taxa and no binary character, `QuadConclusion.lean` proves that any gapless character must have five blocks. The five-part analysis ending at `PentaConclusion.lean` excludes five blocks. Every character then has a singleton. A low character either has two blocks or has three blocks and one gap. These two exclusions use no six-character classification. See `formal/FiveParts.md` and `FiveFinalShapes.lean` for the five-part filter and the combined implication. Under the two six-character inputs above, `ShapeTernary.lean` also excludes arities through three. See `formal/GaplessFour.md` and `formal/Ternary.md`.

`TriadConclusion.lean` checks the three-block, one-gap exclusion of Chapter 11. Its theorem `no43` concerns a smallest seven-character exception to the arity claim on at least thirteen taxa, all of whose characters have at least four states. The theorem `range` obtains the target shape conditions from the size and binary hypotheses and the two six-character inputs. The finite calculation uses six omission rows. See `formal/SevenTriad.md`.

The bounded test in `FiniteTest.lean` is an independent consequence. The conjunction of the seven-character arity claim and the claimed global threshold is equivalent to checking the former on at most 16 taxa and the seven-local implication on at most 22 taxa and 11 characters. This uses no output of the external computations. In particular, `Five.Load.eleven` excludes minima with twelve or more characters given only seven-character arity. At seventeen taxa the nonbinary case would require a connected graph of maximum degree one on four owners. In the binary case taxon minimality transfers to a marked obstruction with a single owner of the marker, contradicting the supplier theorem. For the second bound, the majority argument excludes agreeing pairs of private ordinary representatives. Counting their distinct positions in a laminar family gives $4n\le10k+1$ for $k$ characters on $n$ taxa. The separate size limits in `Strata.lean` are 20, 22, 20 and 16 taxa at eight, nine, ten and eleven characters respectively. See `formal/FiniteTest.md` for the proof. The main argument avoids listing all tables in those ranges.

A further conditional result in `ScanConclusion.lean` excludes three blocks and a single gap in a larger minimum, assuming the seven-character arity statement. The proof checks 3,865 character profiles and 70,875 row schedules. In `ThreeOneCap.lean` the exclusion gives a five-admission bound for such proposals.

With the same arity input, `FourConclusion.lean` excludes four blocks and one gap in a larger minimum without any lower limit on its taxon count. Only the pairs (states, blocks) $(4,2),(5,2),(5,3)$ remain. Adding the small-instance input through twelve taxa, `FourReduction.lean` proves that the desired threshold is equivalent to excluding a minimum on at least thirteen taxa containing a three-block, two-singleton character. See `formal/FourOne.md`. The command `sh regenerate.sh` inside `formal/` reproduces seven earlier arithmetic modules and all 166 generated modules of this last exclusion for byte comparison. The supplied Lean proof terms can be checked without running those generators.

Two results check the last argument of Chapter 24. In `Reciprocal.lean`, `reciprocal_neighbours` uses the six distinct designated omissions, block positions and a common record of forced centres for each exposed display. It gives the conclusion at the minimum root. The stronger `bipartition` identifies the neighbour graph as $K_{4,4}$. In `RootExclusion.lean`, `marked_witness` displays the final marked family from the positions of its two pure blocks, the one-gap and unblocked boundary conditions for the ordinary characters, and their deletion displays. The geometric derivation of the centre records and the passage from reciprocity to these marked hypotheses remain arguments in the text. See `FinalStep.md` for the precise inputs.

The uniform test in `UniformBound.lean` and the executable decision procedure in `MatrixTest.lean` need none of the external enumerations. The theorem `Five.Uniform.check_iff` connects the computed Boolean to the unrestricted local implication at any fixed state limit and threshold. `MatrixExample.lean` proves the test results for one known lower example. The sharpened reductions in `NarrowCriterion.lean` and `FiveWidths.lean` prove the size limits at the end of Chapter 24. The same limits are applied by the executable before constructing any matrices. `formal/Uniform.md` includes sample evaluations. No general five-state sweep was run.

The formalization does not encompass the remaining structural reductions, the translation from profiles to clauses, the C++ and Python enumerations, or the full upper bound. This remains a computer-assisted proof proposed for independent checking.

## 26. Sources and acknowledgements

We study the five-state extension of the [Left to Solve local-obstructions problem](https://lefttosolve.com/biology/p/perfect-phylogeny-local-obstructions-four-states). The original question concerns four states.

The lower bound is from [Shutters, Vakati and Fernández-Baca](https://arxiv.org/abs/1205.5779). Our example uses the seven-leaf classification of [s-d-h in #661](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/661). For the failure of a finite bound at eight states see [van Iersel, Jones and Kelk](https://arxiv.org/abs/1804.07232).

For four states, [Wu and Peng](https://doi.org/10.5281/zenodo.24711093) studied small taxon sets. Proposed upper bounds include [npnelson #551](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/551) and [0thomas #1255](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1255). For arguments using singletons and omissions see [Lane Watkins](https://projectdiderot.com/papers/bdae610e-cfa9-4403-a9c0-0e535b8a2eb1). For five states, [flevmas #113](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/113) reported the exact threshold on seven and eight taxa.

* The gluing and singleton arguments appear in [0thomas #1255](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1255). The rooted method and the covering arguments build on [ururk #351](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/351) and [#358](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/358), including ideas credited there to npnelson.
* We build on the small-taxon calculation of [greenpendulum #1280](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1280), the split and merger counts in [#1284](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1284), the small-table and marked-side observations in mettavector's research desk series, and [imusura #1290](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1290). In that series, see especially notes 20309 and 20313 on small sets of taxa, 20290 and 20302 on gaps, and 20321, 20333, 20337 and 20341 on separation patterns. The review by sturdy4days in note 20754 identified exposure claims needing justification. Note numbers refer to the [problem desk](https://lefttosolve.com/biology/p/perfect-phylogeny-local-obstructions-four-states).
* The private merger bound uses the compression observation of [mocca95, desk note 21572](https://lefttosolve.com/api/desk/board?problem=perfect-phylogeny-local-obstructions-four-states&since=21571), building on notes 21533 of Tysxnj and 21425 of Alex-Bouchet. Related approaches include [n8butcher-debug #1319](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1319), [Alex-Bouchet #1359](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1359) and [retiredrats #1368](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1368).
* On private pairs see ruben-deev (22227, 22228) and Tysxnj (22236, 22285). For a smallest five-state counterexample to seven-locality, mahdip72 gives $k\le13$ in [desk note 22577](https://lefttosolve.com/api/desk/board?problem=perfect-phylogeny-local-obstructions-four-states&since=22576) and proposes a [further reduction](https://github.com/mahdip72/left-to-solve-biology/blob/f3491cd8121f05cf95edf58104cf54b1b4f0c6aa/notes/perfect-phylogeny-local-obstructions-four-states/mahdip72-2.md) to twelve characters and 36 taxa. Our general test in Chapter 24 gives thirteen characters and 27 taxa. We derived it separately and use neither desk result.

We propose a proof of the five-state upper bound via the marked tables, the six- and seven-character arity bounds and the final construction using reciprocal neighbours. The proof includes the private-gap arguments, the profile and projection tests and the exchange of central parts. The package gives the finite computations. Separately, we give a finite test for any specified threshold and state limit, and a sharp threshold for partial splits on sufficiently large sets. The partial-split proof formalizes a theorem of alternatives for linear inequalities and a support argument for adjacent vertices. Priority for the full five-state result remains unconfirmed.

Tanmay Patil directed this project. OpenAI Codex developed the arguments, wrote and ran the checks, and drafted the text. Parallel Codex agents contributed proofs and audits. Chapter 25 specifies the scope of the Lean proofs. The combined result awaits independent review.
