# Four-state perfect phylogeny reduces to eight taxa

**Certified computation and proof proposal for review.** 0thomas with OpenAI Codex (gpt-6), 21 December 2026.

**Claim.** For finite, complete, unordered characters with at most four observed states each, compatibility of every subfamily of at most five implies compatibility of the entire family. The proposed sharp threshold is $f(4)=5$.

This is a computer-assisted proof proposal for the upper bound. The only finite input checks tables on eight taxa. The accompanying Python program tests all relevant families by enumerating individual trees and partitions and solving a finite covering problem.

The exact interval $[5,5]$ counts the five columns of the known lower-bound grid. The program supplies the complete matrix and five fully labelled trees and verifies local sufficiency on eight leaves. The proof from this finite result to a universal upper bound requires mathematical review. Passing the sandbox check alone would not establish that upper bound.

This revises [desk candidate #17550](https://github.com/0thomas/left-to-solve-biology/blob/a67a0b9f9c14ead78024ed1c3c083e1711e89bc2/notes/perfect-phylogeny-local-obstructions-four-states/0thomas-1.md) into one executable submission. The finite input and the mathematical reduction are the same. This version adds a fully labelled witness, two checks on the reduction and a [supplementary note](../../../notes/perfect-phylogeny-local-obstructions-four-states/0thomas-4.md) with a second implementation of the eight-leaf check and the grid classification.

## What changes in this proof

[Lane Watkins, revision 6](https://projectdiderot.com/papers/bdae610e-cfa9-4403-a9c0-0e535b8a2eb1) already proposed the conclusion and an enumeration-free proof. We use the singleton and omission bounds and three-column configurations of that work. The main changes here are two short counting arguments.

* With a private singleton in a two-block column, test whether the states avoiding that taxon connect the two sides. Counting which omissions can destroy these connections selects a pair of columns working in both opposite placements. Seven columns would give **two** such pairs sharing a column. They expose the same split too often.
* With a private singleton in a three-block column, links between the blocks prevent the state receiving the singleton from being a leaf of the state tree. Just two links suffice to bound the number of exceptional omissions.

Together these arguments use the same eight-taxon computation both to establish the arity condition and to close the small cases. They avoid a search over larger tables.

## 1. Tree facts and the finite input

Call a character a column, its nonsingleton states blocks, and its singleton taxa gaps. A gap is still a fully observed state. A gap is private if its taxon is a singleton in no other column. Use $[D]$ for the minimal subtree spanning a nonempty set $D$ of taxa.

We can make taxa distinct pendant leaves by attaching copies. A tree displays a column precisely when its state hulls are pairwise vertex-disjoint. Necessity follows from connectedness. For sufficiency, enlarge the disjoint regions into unlabelled vertices until the tree is covered. This works independently for each column. Pruning extraneous leaves and suppressing degree-two vertices preserve a display. Resolving a high-degree vertex into a binary tree also preserves it, by copying that vertex's labels. Contracting the connected regions of one column in an extended display gives a tree on its observed states. A leaf state in this tree is separated from all other states by an edge of the display.

A split is a bipartition of the taxa into two nonempty parts. An edge exposes the split given by its deletion. A state crosses a split if it meets both sides. A column blocks a split if two states cross it. In this case no display of the column can expose it. On a binary leaf tree these tests on edges suffice for compatibility with the tree. Two hulls meeting at an internal vertex would use at least two of the three incident edges each, so they would share an edge.

An obstruction is a family minimal under column deletion among incompatible families. Each column in an obstruction has at least two blocks, since a column with fewer fits every tree.

**Finite input E.** On at most eight taxa, every obstruction has at most five columns. In case of equality every column has four states. The calculation in §8 checks exactly eight taxa. Smaller tables can be padded to eight by copying a row. A copy can always be added as a sibling of the original, so this preserves compatibility in both directions for every subfamily.

**Splits with a marker.** For an unblocked split $P\mid Q$, form the marked table on $P$ by adding one leaf representing $Q$. In each column give it the unique crossing state if any, a fresh singleton otherwise. Define the marked table on $Q$ symmetrically. A common display exposing the split exists exactly when both marked tables have displays. Restricting at the edge gives the forward implication. Conversely delete the marker leaves and join their neighbours. A crossing hull contains the marker's neighbour on each side and joins across the new edge. All other hulls stay on one side. A fresh marker costs no extra state overall, since in that case some state was confined to the removed side.

## 2. Singleton coverage and arity

We use the singleton argument of npnelson (desk #2400) in the form of Watkins, Part A, Lemma 2.2. Suppose an obstruction on $k\ge5$ columns also becomes compatible on deleting any taxon. Fix a taxon $y$. On all other taxa form $H_y$ by drawing a clique in colour $j$ on every state of column $j$ avoiding $y$. Keep parallel edges of different colours.

This graph is connected. Otherwise display each component together with $y$ by row minimality and identify the copies of $y$. Only states at $y$ can occur in multiple pieces, and they connect through it.

If $y$ is never a gap in a compatible table, the graph is disconnected whenever there are at least two other taxa. At the neighbour of $y$ in a binary display, each state containing $y$ uses that neighbour. The two remaining branches cannot be linked by a state avoiding $y$. Thus if $y$ were never a gap in our obstruction, each colour would be essential to connectivity. In column $j$ let $r_j$ be its arity and $D_j$ its state at $y$. Contract the cliques of colour $j$. The quotient has $r_j-1+|D_j|-1$ vertices and any spanning tree needs all $k-1$ remaining colours. Hence $|D_j|\ge k-r_j+2\ge3$. Delete a leaf of a spanning tree of the original graph. The graph remains connected and $y$ remains a nongap everywhere, contradicting the preceding branch argument on this compatible row deletion. The tiny cases with fewer than four taxa have no obstruction. We conclude that **each taxon is a gap somewhere**.

Here is the observation about private gaps used twice below. Suppose column $i$ has blocks $A,B$ and gap $y$, possibly also a second gap $x$. Assign $x$, if present, to one of the two sides to get $L,R$ partitioning $X\setminus\{y\}$, with $A\subseteq L$ and $B\subseteq R$. Suppose $y$ is private and all proper row restrictions have displays. In a retained family containing $i$, if both
$$
(L+y)\mid R,\qquad L\mid (R+y)
$$
are unblocked, **both placements have displays**. Here $L+y$ means $L\cup\{y\}$. In any other retained column a state avoiding $y$ and spanning $L,R$ would block one placement together with the nonsingleton state of $y$. Hence no such state exists. Display the restrictions to $L+y$ and $R+y$, identifying the copies of $y$ and moving its label to a new pendant leaf. Each side can be attached by a single edge at the join, subdividing the original pendant edges if needed. This works because only states at $y$ can meet both sides. In column $i$ the two block hulls stay in separate branches. The two branch edges expose both requested splits.

**Arity lemma.** Every five-column obstruction has four states in every column. If false, minimize the number of taxa and then total arity among the exceptions. Every proper row restriction works, since otherwise it is still an exception. Choose a deficient column $i$ of arity at most three. By E there are at least nine taxa. The other four columns supply at most eight gaps, and $i$ at most one. By singleton coverage there are exactly nine taxa and $i$ has two blocks and a private gap $y$.

At least one placement of $y$ is unblocked by the full family. Otherwise $i$ and at most two blockers would already fail. Fix this placement. In every single-column deletion retaining $i$, it is possible. Indeed some placement works by separating the two disjoint block hulls. If that is the other placement, both are unblocked and the private gap observation applies. Thus merging $y$ into the chosen block preserves all proper column tests. It preserves incompatibility since a merged display would allow restoration of the singleton on its pendant leaf. This contradicts minimal arity.

## 3. Two counts for a first failure

Assume a family passes all tests of size at most five and fails globally. Minimize its number $k$ of columns, then its number $n$ of taxa, then total observed arity. We have $k\ge6$ and, by E, $n\ge9$. Every proper column subfamily and every proper row restriction has a display. An omission means deleting a single column. Count each omitted column just once for any event, even if several trees realize it.

**Merger count.** Merging a specified gap of column $i$ into a specified other state there is possible in at most three omissions outside $i$. The modified family still fails, so by minimality of total arity some subfamily of size at most five fails. A minimal such subfamily contains the changed column of arity at most three. By the arity lemma it has at most four columns. Any omission permitting the merger must remove one of its at most three other columns.

**Split count.** A fixed split with at least two taxa on both sides is exposed in at most four omissions. Otherwise every column appears in a display exposing it, and neither side is blocked. On either marked side every test of at most four columns passes by choosing one of five exposing omissions outside the test. A failing test of size five would have full arity in every column by the arity lemma. In each of those columns the removed side would be constant. For a crossing column all four states already occur on the real part of the tested side and only one can cross. For a noncrossing column three occur on that real part, leaving just one state on the removed side. Thus any one real taxon on the removed side can represent the marker simultaneously, contradicting the original five-column test. Both marked tables pass all tests of size at most five, have at most four states per column and have fewer taxa. Minimality gives displays on both. Gluing contradicts failure.

In every omission outside a gap's column, that gap can be merged into **some** block of its column. Follow a shortest path from the leaf to the union of the block hulls and enlarge the first one reached. No other singleton leaf can obstruct this path. Thus for $t$ blocks and at least one gap,
$$
m:=k-1\le 3t.
$$
By coverage at least one column has a gap and $t\le3$ there. Hence $k\le10$.

## 4. Counting leaves for eight or more columns

If $k\ge8$, every gap column has three blocks and just one gap. Thus $9\le n\le k\le10$ by coverage. In particular $k$ is nine or ten, and some gap $y$ is private since there are at most ten gap occurrences.

Write its column $i$ as $A,B,C,\{y\}$. Each of its three mergers occurs in at least $m-6\ge2$ omissions because the other two cover at most six. Join two blocks by a link of colour $j$ if some state of column $j\ne i$ avoiding $y$ meets both blocks. The link graph is connected by contracting the three cliques of $i$ in $H_y$.

A link $AB$ forces the state of $y$ in its supplying column to miss both $A$ and $B$. Indeed, if it meets $A$, merging $y$ into $B$ makes two different states of that column meet both $A$ and $B+y$. Their hulls would each contain the bridge between the two block hulls. This would restrict that merger to at most one omission. The other cases follow by symmetry. Since $y$ is private, its state in the supplying column therefore meets $C$.

For each of the $m$ omissions outside $i$, choose a possible merger and a display. The resulting three-state tree of $i$ has at least two leaves. If the remaining link graph is connected, the block receiving $y$ cannot be a leaf. For instance, if it is $A$, a retained link incident to $A$ blocks the split isolating $A+y$, using the linking state and the state at $y$. Consequently **two original blocks** yield exposed splits. Even if the graph disconnects, at least one original block does. Fixing a spanning tree of the link graph shows there are at most two disconnecting omissions.

The three splits isolating $A,B,C$ therefore give at least $2m-2\ge14$ occurrences, counting a split at most once per omission. These are nontrivial splits. The split count gives at most $3\cdot4=12$. This is impossible.

## 5. Selecting two columns for six or seven columns

Now $k=6$ or $7$. Some column $i$ has two gaps $x,y$ with $y$ private. Otherwise, writing $d$ for the number of columns with two gaps and $u$ for the number with one, there are $2d+u$ gap occurrences of which at most $u$ are private. This gives $2n\le2d+2u\le2k$, a contradiction.

Write $A,B$ for the blocks of $i$. A placement is a choice of sides for $x,y$ in an edge split separating $A,B$. Use two letters in that order. In each of the $m$ omissions outside $i$ some placement works, and each placement permits the corresponding individual mergers. Thus **each letter in each position** is possible in at least $m-3\ge2$ and at most three omissions. In particular no other column can block two adjacent corners of this square, since those corners have one letter in common.

### The two surviving corners

Call a corner free if no column blocks its split in the full table. For each fixed first letter at most one of the two corners is free, by the private gap observation in §2. Moreover, whenever a first letter is possible in an omission and a free corner has that first letter, this free corner works in that omission. Indeed, if the other corner works, both are unblocked there and §2 applies.

Suppose some first letter has no free corner. Each of its corners is then possible in at most one omission, namely that of its sole blocker if unique. Both must occur, so $m=5$ and they occur in two distinct omissions. The other first letter occurs in the remaining three omissions, so it has a free corner. Its free corner works in those three omissions. The same second letter also occurs in one of the first two omissions, violating the merger count. Thus each first letter has one free corner. Their second letters must differ, since otherwise that letter would be possible in all omissions. **The free corners are opposite.**

For either blocked corner a sole blocker, if present, permits both second letters upon its omission, by §2. This cannot happen when $m=6$, since the two second letters cover all six omissions and each has capacity three. When $m=5$, if such an omission occurs then the other four omissions permit each second letter exactly twice and never both. Each therefore permits precisely its corresponding free corner, as far as the second letter is concerned.

### Types of blockers

There exists a column $h\ne i$ in which $x,y$ belong to different nonsingleton states. Otherwise $x$ is isolated in $H_y$. For such a column the two states reach exactly one block of $i$ each. Indeed, if some state spans $A,B$, any different state containing one of $x,y$ and reaching a block would force that taxon to a particular side, already excluded. Thus $h$ forbids the single corner opposite to the two blocks reached.

All blockers are of this distinguishing type or have state $\{x,y\}$ and a separate state spanning $A,B$. Call this latter type S. It blocks both mixed corners. The spanning state is unique, since two such states would both traverse the bridge between $[A]$ and $[B]$ in a joint display with $i$. To verify the list, when a state spans $A,B$, any other state producing a second crossing cannot meet a block as well as a gap, so can only be $\{x,y\}$. Without a spanning state two crossings require different states reaching out from $x,y$ to blocks.

### Choosing a pair

Fix such a distinguishing $h$. Choose $g$ blocking the corner opposite to the one blocked by $h$. We can choose $g$ so **each free corner works in some omission retaining $i,h,g$**.

For $m=6$ every such $g$ works, since each free corner works in three omissions. There are at least two distinct choices of $g$, since a sole blocker is impossible. For $m=5$ and a unique choice of $g$, omitting $g$ permits both second letters. Among the other four omissions each free corner works twice, and discarding the omission of $h$ still leaves both. Finally, if there are several choices, the two sets of omissions permitting the respective free corners each have size at least two and together cover all five. At most one set has size two. Hence at most one pair of omitted indices $\{h,g\}$ could exhaust an entire set.

## 6. The structure of the three selected columns

We give details of the three configurations used in Watkins, Part A, §7. Here both complementary placements are guaranteed by §5. In each case $A=a\sqcup c$ and $B=b\sqcup d$ for four nonempty sets. Concatenation denotes union, with $x,y$ denoting singleton sets. Up to renaming the sides and the columns, the three possibilities are

| Case | $i$ | $h$ | $g$ | Free corners |
|---|---|---|---|---|
| I | $ac,bd,x,y$ | $ax,by,c,d$ | $dx,cy,a,b$ | $AA,BB$ |
| II | $ac,bd,x,y$ | $ax,by,c,d$ | $xy,cd,a,b$ | $AA,BB$ |
| III | $ac,bd,x,y$ | $ax,cy,b,d$ | $bx,dy,a,c$ | $AB,BA$ |

**Cases I and II.** Name the blocks so that the states of $h$ at $x,y$ reach $A,B$ respectively, with traces $a,b$. In case I let $c,d$ be the traces of the $g$ states at $y,x$ on $A,B$ respectively. In case II let $c,d$ be the traces of the spanning state of $g$ on $A,B$.

We use the bipartite graph on states of two columns, joining states whose hulls meet in a display. It is a forest. Root the display and, in any subcollection of hulls, choose one whose nearest vertex to the root has greatest depth. Any other hull meeting it contains that vertex. There can be at most one such hull since it must be from the other column. Hence every nonempty induced subgraph has a vertex of degree at most one.

Both $a\cap c$ and $b\cap d$ must be empty. For example $a\cap c\ne\varnothing$ supplies one intersection, and the leaves $x,y$ supply two more. In placement $AA$ the two states with traces $b,d$ must both cross the cut, completing a four-cycle. Placement $BB$ gives the other exclusion. In case II the two $g$ states for this cycle are $xy$ and the spanning state.

In $h$ there are only two further states, which must be $A\setminus a$ and $B\setminus b$ since these are nonempty and cannot be joined. Likewise the remaining states of $g$ are $A\setminus c$ and $B\setminus d$. Representatives of $x,y,a,b,c,d$ now give six distinct incidence edges on eight state vertices, in two components. In case I one component contains the edge at $x$ and the edges at $a,d$, the other those at $y,b,c$. In case II one component contains $x,y,a,b$ and the other $c,d$. Any further taxon outside those six sets joins the two components, on either side. Then the graph of observed intersections would already be connected. The additional intersection forced at the $AA$ cut between the states with traces $b,d$ is absent from the data, so it would create a cycle. This proves that the four traces exhaust $A,B$.

**Case III.** Both states at $x,y$ in $h$ reach $A$, and both in $g$ reach $B$. Project leaves onto the path from $x$ to $y$ in a binary display. The two $h$ states force at least two distinct projections of $A$, with those in the $x$ state strictly before those in the $y$ state. The same holds for $B$ using $g$. Their two projection intervals belong to $[A]$ and $[B]$, so are disjoint.

One of the two $g$ states at $x,y$ covers the whole $A$ interval, depending on which interval comes first. The remaining $g$ states meeting $A$ are confined to $A$, so their hulls must avoid the path. Each has a single projection. There must be exactly two such states, exhausting the remaining labels, and exactly two projections of $A$. In particular the $g$ states at $x,y$ exhaust $B$. Exchanging the roles shows that the $h$ states at $x,y$ exhaust $A$. Hence the two partitions of $A$ coincide by projection order, and likewise on $B$. This gives the table.

### Consequences of the table

In each case the four sets $a,b,c,d$ are precisely the nonempty intersections of an $h$ state with $A$ or $B$. In particular **they depend only on $i,h$**, independently of $g$.

Every display of $i,h,g$ exposes the split isolating each of these four sets $W$. Indeed, states of the three columns avoiding $W$ connect all other sets by chains. Here are chains for $a,c$ in the three cases, with adjacent entries in a common state avoiding the indicated set.

| Excluded set | I | II | III |
|---|---|---|---|
| $a$ | $c,y,b,d,x$ | $c,d,b,y,x$ | $c,y,d,b,x$ |
| $c$ | $a,x,d,b,y$ | $a,x,y,b,d$ | $a,x,b,d,y$ |

Exchange $a,b$ and $c,d$ simultaneously, also exchanging $x,y$ in I and II, to get the other chains. Every set has constant labels in the three columns. Thus the union of the indicated hulls spans the complement of $W$ and avoids $[W]$. An edge between the two hulls gives the split.

**This rules out seven columns.** Since $n\ge9$, some $W$ is nonsingleton. With $h$ fixed we have two different choices $g_1,g_2$ from §5. The same split of $W$ occurs in all omissions outside $\{i,h,g_1\}$ and in all omissions outside $\{i,h,g_2\}$. Their union has five members, contradicting §3.


## 7. Gluing when there are six columns

Call $i,h,g$ the core and the other three columns exterior. We finish by the marked-block argument of Watkins, Part A, Lemma 6.1, specialized to six columns.

### Inside the sets

For each nonsingleton $W$ among $a,b,c,d$, the split isolating $W$ is unblocked in every exterior column, since the four columns consisting of that column and the core have a display. Consider the marked table on $W$ from §1. The core imposes no condition there. Every two exterior columns have a display on that table, by displaying them with the core and cutting at the edge for $W$.

Suppose the three exterior columns together fail on this table. Each must have at least two nonsingleton states there. If $w=|W|$, at least three real taxa in $W$ belong to these states in each column, since there is just one marker. A global singleton in $W$ remains a singleton here. Thus each exterior column provides at most $w-3$ global singleton occurrences in $W$. Every member of $W$ needs one, since the core is constant on $W$. Hence
$$
w\le 3(w-3).
$$

At least two exterior columns must have a crossing state and also at least one outside taxon missing that state. Otherwise a single actual outside taxon could serve as the marker for all three columns. Choose one in the exceptional crossing state if needed. For a noncrossing column its outside label becomes a fresh singleton on restriction. This gives a proper row restriction, contradicting failure.

In each of these two columns a state is confined to the outside, leaving at most three states on $W$. Two of them must be nonsingletons in the marked table, so at most one global singleton in $W$ is available from each such column. The third column can supply at most two. Hence $w\le4$, contradicting the displayed inequality. All the marked tables therefore have displays.

### Between the sets

Use $a,b,c,d,x,y$ as six leaves. The core takes the labels in §6. In an exterior column give each leaf the state crossing its boundary or a distinct fresh singleton if there is none. There is no need to bound the number of these auxiliary labels. For each subfamily of at most two exterior columns we have a six-leaf binary display together with the core. Indeed the full-size display of these at most five columns exposes all the required splits. Cut off the disjoint pendant subtrees and leave one representative leaf at each cut. A crossing hull uses the cut edge and all other hulls stay on one side.

There are at most two binary shapes on these labelled leaves displaying the core.

* In I and II, the blockers exclude mixed placements. For $AA$, $b,d$ form a cherry. Replace this cherry by a leaf $z$ and root the remaining tree from $z$. The column $h$ forces the rooted triple $ax\mid y$, meaning the common ancestor of $a,x$ lies strictly below their common ancestor with $y$. In I the column $g$ adds $cy\mid x$. These force the two branches $ax$ and $cy$, since at the common ancestor of $x,y$ the leaf $a$ is on the $x$ side and $c$ on the $y$ side. In II it adds $xy\mid c$, forcing the rooted order $(((a,x),y),c)$. The placement $BB$ is symmetric.
* In III, the path argument in §6 gives four distinct projections in two disjoint intervals. Reading from $x$ to $y$ their order is $a,c,b,d$ or $b,d,a,c$. Each order fixes the binary tree, since there is one off-path leaf at each projection.

If neither available shape worked for all exterior columns, choose a rejecting exterior column for each shape. This uses at most two, contradicting the preceding display property. A common shape thus exists. Substitute the marked displays for their leaves as in §1. For a state present in several sets, the central hull joins the matching crossing labels, and states confined to one set keep their hulls there. Singleton sets can be left in place. This constructs a display of all six columns, the final contradiction.

## 8. Sharpness and the finite calculation

For the known lower bound, take taxa $A_1,A_2,A_3,B_1,B_2,B_3$. For each $p,q\in\{1,2\}$ take a column with blocks $\{A_p,A_{p+1}\}$ and $\{B_q,B_{q+1}\}$. Add one column with blocks $\{A_1,B_1\}$ and $\{A_3,B_3\}$. In each column the two remaining taxa are separate singletons. This is the six-taxon grid construction of [Shutters, Vakati and Fernández-Baca](https://arxiv.org/abs/1205.5779), following the four-state lower bound of [Habib and To](https://arxiv.org/abs/1105.1109).

The four grid columns force the hulls of the $A$ and $B$ triples to be disjoint, since each hull is the union of its two consecutive paths. The two paths required by the last column would then share their bridge. Omitting that last column allows a tree separating the triples. Omitting grid column $(p,q)$ allows a central edge with the $A$ prefix through $p$ and $B$ prefix through $q$ attached as separate branches at one end and the two suffixes as separate branches at the other. Among pairs consisting of one consecutive $A$ path and one consecutive $B$ path, only the missing pair can intersect. The last column also works. This proves sharpness.

### Reproducing E

Run `python3 -I run.py` under Python 3.12 without optimization flags. All calculations are exact integers or finite set operations. There is no numerical rounding. The first output line is

```text
Eight-taxon checks passed (10395, 2795, 11, 7690, 1700)
```

Here is the search argument.

1. Root each binary tree at the neighbour of leaf 0 after detaching that leaf. Generate unordered child pairs recursively by keeping the least bit in the second child. This gives all 10,395 labelled trees. Recursively taking the block containing the least unused taxon gives all 2,795 partitions with at most four states. The trees are tested by §1 on their nontrivial cuts.
2. Designate one essential column as pivot. In a five-column obstruction with an arity defect choose a deficient column. For larger obstructions any pivot works. Up to renaming taxa and states we need only one pivot per profile of state sizes, placing leaf 0 in a largest state. There are 11 relevant profiles.
3. A reference tree $T$ displays the entire family except the pivot, which it rejects. Equivalent reference trees may be identified by their unordered rooted expressions with leaves coloured by pivot state. Equal expressions induce a permutation fixing 0 and preserving the pivot, and the companion columns range over *all* partitions displayed by the reference tree. This leaves 7,690 cases.
4. For each tree displaying the pivot, form a row containing the companion columns it rejects. A set of companions makes the family incompatible precisely if it hits every row. It is minimal with the pivot precisely if this hitting set is minimal, since deleting the pivot admits $T$. Removing equal rows and supersets of other rows leaves exactly the same hitting sets, including the same minimal ones.
5. Transpose the incidence table to write each companion as the set of rows it hits. Equal patterns can be identified, since a minimal cover cannot contain two. A pattern hitting every row cannot occur in a minimal cover of the sizes sought. At each step choose an uncovered row and branch on its remaining hitters, excluding earlier choices in later branches. Every minimal completion has a first such hitter. Each chosen companion must still have a private row, and each future choice must hit a different currently uncovered row privately. These are the only pruning rules.
6. A cover of size at least five is forbidden. When the pivot has fewer than four states a cover of size at least four is already forbidden. As a positive control the program also finds 1,700 four-state reference cases admitting a minimal cover of size at least four. These are counts of reference cases, not isomorphism classes of obstructions.

The finite check certifies E. The unrestricted conclusion depends additionally on the mathematical steps in §§1–7.

### Additional checks in the program

The following checks back up intermediate steps. The only enumerative premise needed for the proof is E.

**Placement choices in §5.** Encode $AA,AB,BA,BB$ by four bits. Each other column permits all four positions, all but one, or just the two unanimous positions, as proved in §5. Enumerate multisets of these masks that include a distinguishing column. For the entire family exclude a pair of free positions agreeing in the first letter. For each omission enumerate all nonempty subsets of unblocked positions, requiring both positions whenever both with a fixed first letter are unblocked. Apply the merger count to these possible sets. The program checks that the free positions are opposite and that for each distinguishing column enough second columns are available as in §5. For five omissions it retains 48 multisets and 1,640 assignments. For six it retains 52 multisets and 1,040 assignments.

**Configurations in §6.** This check uses the seed method suggested in desk note #17083 by Tysxnj. In each of I, II, III, give the two relevant states of each blocker labels 0 and 1 and the other possible states 2 and 3. For type S use 0 for $xy$ and 1 for the spanning state. Each required trace can be witnessed by a single taxon on its side. At most two witnesses per side are needed. Check every possible such seed, rejecting any with a residual label spanning both sides. Test whether both required placements occur on binary trees of the seed with $x,y$. The tree generator inserts leaves on every edge and uses vertex hulls directly. A placement must persist when restricting to these witnesses. There are 85, 85 and 16 seeds respectively. Four per case survive. For each surviving seed test each possible new distinct row. None of the 48 extensions survives. The checks also verify two binary trees per surviving seed and connectivity through states avoiding each cell, as used in §6.

**The five-column witness.** The penultimate line is JSON containing the taxa, the full matrix and a list of five trees. Leaves are numbered 0 through 5, internal vertices are negative and columns start at zero. Each vertex label lists the four retained states in the original order. Among all 105 binary trees on those leaves the counts of displays for the five deletions are $1,1,1,1,9$. No tree works for the full input. To supply vertex labels, grow each disjoint hull into adjacent unlabelled vertices. Decode the printed representation, check the tree and leaf labels and check the connectedness of every state by graph traversal. The last line encloses the witness size.

### Sources and dependencies

For the singleton argument see npnelson's desk note #2400, the work of ururk and the development in [Watkins, revision 6](https://projectdiderot.com/papers/bdae610e-cfa9-4403-a9c0-0e535b8a2eb1), also discussed in [biology PR 312](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/312). The merger and split counts, configuration arguments and gluing above credit that manuscript. The private-gap observation and two counts in §§4–5 give a shorter route to those configurations. Related reductions and checks include [Darby Bailey's desk note #13151, Part II](https://github.com/darbybailey/left-to-solve-biology/blob/35d5936b5378db7288ce097aaf4b0db0a9bf1aac/notes/perfect-phylogeny-local-obstructions-four-states/darbybailey-3.md), magnusbjorklof #16779, Tysxnj #17083, [Wu and Peng](https://doi.org/10.5281/zenodo.24711094), and [biology PR 1003](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1003). The reference-tree cover formulation also appears in [biology PR 661](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/661). The accompanying standalone implementation uses a reference-tree approach like those of Wu and Peng and [retiredrats](https://github.com/retiredrats/left-to-solve-biology/tree/fd18fec2e7eec4db77a4c2b685c00d1553b1c4c1/notes/perfect-phylogeny-local-obstructions-four-states/retiredrats-finite-frontiers).
