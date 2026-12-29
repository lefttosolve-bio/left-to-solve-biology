# An unseparated pair in every both-minimal five-state obstruction with at least six columns

**Theorem.** Let a complete table on $n$ taxa have $k\ge6$ columns with at most five states each. Suppose it is incompatible but becomes compatible on deleting any one column or any one taxon. Then two taxa agree in every column in which neither is alone in its state.

This applies to **every** such table, with no minimization among them, no restriction on $n$ and no bound of two on the number of singleton states per column. The proof for $k\ge10$ is analytic. The cases $6\le k\le9$ use two self-contained enumerations in §§5–6. For $k=6$, the last step is in §7. Both programs use only the Python standard library. Run each in its own Python 3.12 process.

This is a structural reduction for the [five-state question](https://lefttosolve.com/biology/p/perfect-phylogeny-local-obstructions-four-states). It does not eliminate configurations with unseparated pairs or determine $f(5)$. The starting points are the cherry graph of [n8butcher-debug, PR 1319](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1319) and the singleton-coverage lemma in [greenpendulum, PR 1284 §6](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1284). The former assumes at most two singleton states per column and obtains $k<n$ under pair separation. For comparison [Alex-Bouchet, PR 1359](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1359) treats an all-two-block case at $k=13,n\ge13$ without assuming separation.

This version strengthens my preliminary desk notes #21681, #21682, #21685, #21686 and #21687. It avoids both global minimality and reliance on the much larger computation of [greenpendulum, PR 1280](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1280), which I have not rerun. The main changes are the treatment of columns with three pair blocks, joint counting of low-degree incidences and requests, and testing all admissible displays with a prescribed small collection of core labels. The proof is included in full. The argument also handles six and seven columns without an external classification such as [s-d-h, PR 661](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/661).

## 1. Setup

A **block** means a nonsingleton state, a **gap** a singleton state or its taxon, and a **pair block** a block of size two. A column **separates** two taxa when they are in distinct blocks. Suppose for a contradiction that all pairs are separated somewhere. Write $g_i,p_i$ for the numbers of gaps and pair blocks in column $i$. Every column has at least two blocks, since a column with fewer imposes no constraint.

A display is a tree with the taxa on distinct leaves, with pairwise disjoint state hulls in each column. The hull of a set is the minimal subtree spanning it. This formulation is equivalent to connected extensions: disjoint hulls can be grown into a partition of the tree by connected regions. High-degree vertices may be resolved, since at most one hull per column uses a given vertex. We use unrooted binary trees. Placing taxa on pendant leaves entails no loss, since an internal label can be copied onto a new leaf at its vertex. Every deletion of one column or one taxon has a display by minimality. There are at least five taxa: on at most four only the three quartet partitions can impose nontrivial constraints.

Here is the singleton-coverage argument from PR 1284 in this setting. **Every taxon $x$ is a gap somewhere.** Otherwise put a clique of color $i$ on each state of $i$ avoiding $x$, forming a graph on the other taxa. If disconnected, display each component with $x$ by minimality and join the trees at the common $x$, retaining $x$ on a pendant edge. The full table then displays. Hence the graph is connected. Deleting any color disconnects it: in a binary display omitting that column, each remaining $x$-state hull uses the neighbor of $x$, forcing the cliques to stay within the two branches there. Contract the cliques of color $i$ in the original graph. A spanning tree after contraction must still use every other color, so at least $k$ vertices remain. If the $x$-state in $i$ has size $u$ then at most $u-1+4$ vertices remain. Hence $u\ge k-3\ge3$ for each $i$. Delete a leaf of a spanning tree of the original graph. Connectivity persists with every $x$-state still nonsingleton, contradicting the branch argument in a display after this taxon deletion.

## 2. All the cherries

For each column $i$ fix one binary display $T_i$ omitting it. Form the graph $G$ on taxa from **all** cherries of all $T_i$, coloring the cherries of $T_i$ by $i$. A cherry consists of leaves with the same neighbor. No displayed column separates them, because then their two hulls would share that neighbor. Thus each such pair is separated by its color alone. The graph is simple and each color class is a matching of size $t_i\ge2$. A common neighbor of the two endpoints of a color-$i$ edge must be a gap in $i$: neither incident edge can have color $i$, so a nongap neighbor would have to belong to both endpoint blocks.

For each taxon $x$ take two disjoint cherries in a display after deleting $x$. Each cherry $yz$ was separated by some column $i$, so a block $\{x,y\}$ or $\{x,z\}$ must have shrunk to a singleton. Choose one such column and orient the notation so that $\{x,y\}$ was the block. Call this a **request from $x$ to $y$ in column $i$**, retaining $z$ as its witness. There are two requests per taxon, to distinct partners and in distinct columns. In particular every taxon is in at least two pair blocks with distinct partners. Whenever $\{x,y\}$ is a pair block of $i$, the only possible neighbors of $x$ in $G$ are $y$, the gaps of $i$, and at most one neighbor along a color-$i$ edge. If its degree reaches $g_i+2$, all these positions are filled.

### Leaf capacities

For each $i$ and each $T_j$, $j\ne i$, grow the hulls of just the blocks of $i$ to a connected partition of the tree, assigning gap leaves as needed. The quotient tree on the blocks has at least two leaves. Each leaf gives an edge split isolating that block together with some gaps. Its side contains a cherry of $T_j$, since it has at least two leaves. Across different omissions these cherries are distinct.

We now show for $k\ge10$ that
$$
 p_i+g_i\le3. \tag{1}
$$
For $k=7,8,9$ we establish the same inequality in §§5–6 using only the observations up to this point. For six columns a separate argument in §§6–7 reduces the problem to $n=9$ with (1).

**Three gaps.** If $g_i=3$ and a pair block occurs, there are just two blocks. Each of the $k-1\ge9$ other omissions needs a cherry among the same five taxa $S$ (the pair and the gaps). Select one such cherry for each omission. There are ten possible edges. If all ten are selected, each of their colors has its other three taxa in $S$ as gaps. All colors, including $i$, then use three gaps inside $S$, impossible since each taxon outside $S$ needs a gap somewhere.

Since at most ten edges were available, we must have $k=10$, with selected graph on $S$ a complete graph missing just one edge $ab$. Call its other three vertices central. Every edge from a central vertex to an outside taxon must have color $i$. Indeed each other color has a selected edge, so that the vertex is either already used or a common neighbor of that edge, hence a gap. It follows that no four vertices of $S$ together with one outsider can have nine **selected** edges for a three-gap pair block of a different column, as we now detail.

If the four include all three centers, an outsider has at most one central neighbor by the matching rule, hence at most two neighbors there. Otherwise the four include $a,b$. In fact $ab$ is not an edge of $G$ unless possibly of color $i$: a selected edge disjoint from $a,b$ has both as common neighbors, and a selected edge incident to $a$ or $b$ precludes another incident edge of the same color. In the remaining possibility $ab$ has color $i$ and its three common neighbors are precisely the three gaps of $i$. But then $a,b$ are the two members of the original pair block of $i$, impossible. Thus among those four there are at most five edges and an outsider has at most three neighbors there. Both cases give at most eight edges.

For any central $x$, a pair block containing it in a column $j\ne i$ requires the selected edge of $j$ to be incident to $x$, say $xu$. Every member of $S$ other than $x,u$ is either its partner or a gap of $j$ by the matching rule. If the partner were outside $S$, the three gaps in $S$ together with this pair would need nine edges on four members of $S$ and one outsider, just excluded. If the partner is in $S$, it cannot neighbor $u$ since then it would be a common neighbor of $x,u$ and hence a gap. Thus $u$ and the partner must be $a,b$ in some order. The two remaining centers are gaps in $j$ and a third gap outside $S$ is impossible by the same nine-edge argument.

The three centers need six pair-block incidences, at most two supplied by $i$. Thus at least four of the six selected edges from a center to $a$ or $b$ have colors using no gap outside $S$. The three center-center edges already require all three gaps in $S$, and each of the other two colors has at least two common neighbors in $S$. At most two outside taxa could have gaps. This contradicts $n\ge8$ since the degree bound $g_i+2\le5$ applied to a pair at every vertex and $|E(G)|\ge20$ give $5n\ge40$.

Consequently no three-gap column has a pair block. By applying the degree rule at each vertex we now have **maximum degree four**.

**Two gaps.** Suppose $g_i=2$ and choose two pair blocks. At least one is always a leaf since there are at most three blocks. Call their four members the core and the gaps $s,t$. The two four-sets obtained by adding the gaps to each pair offer eleven possible cherries, of which at least nine must occur. Call these eleven the available edges. Each gap has five available incident edges, hence at least one missing.

If $st$ is missing and both mates' edges are present, some gap, say $s$, neighbors the whole core. Each request from $s$ goes to a neighbor by the degree rule. In the display deleting $s$ its witness cherry must be the receiver with its mate or with $t$ since $i$ survives. The mate is impossible: $s$ is a common neighbor of that edge so is a gap in its separating color, and deletion of $s$ cannot remove the separation. Both witness cherries would therefore use $t$, impossible.

In the remaining cases exactly nine available edges occur, each of a different color since each omission other than $i$ needs one. Both gaps have degree four: either $st$ is present and each misses one incidence, or $st$ and a mate edge are missing. Take a request from $s$ whose witness cherry avoids $t$. Its receiver $x$ is in the core, and its witness leaf $y$ must be the mate of $x$ in $i$. Write $j$ for the request column, which has pair block $sx$ and separates $x,y$. By degree four $s$ has an incident edge of color $j$, necessarily available. Thus $xy$ cannot be present, as it would be a second available edge of this color. So $st$ and $xy$ are the two missing edges. Now $s,y$ are in different blocks of $j$ and are adjacent, so $sy$ has color $j$. Vertex $x$ is then adjacent to $t$, and the other core pair are both gaps of $j$: both neighbor $s$ and neither is $x$ nor the color-$j$ neighbor $y$. Since $t$ cannot be a third gap in a column with a pair block, $xt$ has color $j$. This again gives two available edges of that color.

**At most one gap.** If $g_i=1$ and we choose three pair blocks, at least one is always a leaf. The three triples consisting of a selected pair and the gap offer at most nine cherries, and using all nine would give the gap degree six. Finally if $g_i=0$ and at least four pair blocks occur, choose four. Each can be a leaf in at most one omission by the cherry rule. At most one further block could be a leaf in each of the $k-1$ other omissions. This gives at most $4+(k-1)<2(k-1)$ leaf occurrences. This proves (1), which permits a gapless column with three pair blocks.

## 3. Counting the requests from degree-four vertices

In §§3–4 assume (1) and $k\ge7$, or (1) and $k=6,n=9$. Thus the maximum degree is four by the two partners at each vertex. Call degree-four taxa high and the others low. Put
$$
 D=n-k,\quad c=\sum_i(t_i-2),\quad
 w=\sum_{x\ {\rm low}}(3-\deg x),\quad h=\#\{\text{high taxa}\}.
$$
Since $G$ has $2k+c$ edges,
$$
 D\ge0,\qquad h=k-3D+2c+w. \tag{2}
$$
Write $\gamma_x$ for the number of times $x$ is a gap, and put
$$
 R=\sum_x(\gamma_x-1),\qquad s=\sum_i p_i-n .
$$
Both are nonnegative by §1 and the two requests per taxon. By (1),
$$
 R+s\le k-2D. \tag{3}
$$
Let $a$ count double columns ($p_i=2$), $e$ triple columns ($p_i=3$), $b$ columns having a single pair block with both members low, and $z_0$ columns with no pair block. Then
$$
 a+2e=D+s+z_0. \tag{4}
$$

A taxon is a tip in $T_i$ if it belongs to a cherry there. A pair block containing a high taxon has $g_i=2,p_i=1$, and its high member is a tip and neighbors its partner in $G$. Call such a column exceptional if both members are tips and $t_i=2$. Let $\mu$ count exceptional columns.

The next observation is valid also for low pairs. Its proof through (5) does not need (1), so we may use it also at $k=6,n=10$ in §7. Suppose a pair block $xy$ of $i$ is a graph edge, both members are tips of $T_i$ and $t_i=2$. They belong to different cherries, because their own column does not separate them. In a binary tree with just two cherries the internal vertices form a path, and the path from $x$ to $y$ uses them all. No retained column can have $x,y$ together in a block, since a second block needs an internal vertex of its own. Since $xy$ is separated by just one color, we have
$$
 \gamma_x+\gamma_y\ge k-2,\qquad R\ge k-4. \tag{5}
$$
In particular (3) forces $D\le2$ whenever such a pair occurs. The exceptional pairs are distinct edges of $G$ since no other column can have the same pair block.
For $k\ge7$ we may already exclude $D=0$. In that case the degree sum forces all vertices high and $c=0$. Thus there is at most one pair block per column. There must be exactly one per column, since the $n=k$ taxa each need at least two incidences. Each taxon has exactly two incidences and each column has two gaps. Every such pair is exceptional. Summing (5) over the $k$ pairs would give $4k=2\sum_x\gamma_x\ge k(k-2)$, impossible.

For $k\ge7,D\ge1$, two disjoint exceptional pairs would give $R\ge 2(k-4)>k-2D$. Thus they are pairwise intersecting, so form a star or triangle if nonempty and $\mu\le4$.

At $k=6,n=9$ we have $D=3$ and (5) is already impossible, so $\mu=0$.

Let $L$ be the number of requests from a high taxon to a nontip of degree at most two, with tip status taken in the omission tree for the request column. We prove
$$
 \begin{aligned}
 2h&\le k-a-e-b-z_0+\mu+c,\\
 2h&\le 2(\mu+c+b)+L, \qquad L\le 2w. \tag{6}
 \end{aligned}
$$
For the first inequality, the $k-a-e-b-z_0$ columns with a high pair-block member each have only one pair block. A second high member would make the column exceptional or require $t_i\ge3$. This bounds the number of high pair-block incidences from above, and each high taxon contributes at least two.

For the second count requests from high $x$ to $y$ with witness $z$ in column $i$, so $xy$ is the pair block and $xz$ need not be a graph edge.

* If $y$ is a tip in $T_i$, charge this request to $i$. This column is exceptional or has $t_i\ge3$.
* If $y$ is not a tip and has degree at most two, charge it to $y$, contributing to $L$. These requests total at most $2w$, since the senders are distinct neighbors of the receiver and $\deg y\le 2(3-\deg y)$ for these degrees.
* Otherwise $y$ is a nontip of degree three. Its neighbors are $x$ and both gaps of $i$. The witness $z$ belongs to a different nonsingleton block of $i$, so it is outside this neighborhood. Consider **any** pair block $yv$ of another column $j$ with $v\ne x$; at least one exists by the two partners at $y$. Column $j$ cannot separate $y,z$: the block $yv$ survives deletion of $x$, so separation could disappear only if $xz$ were also a pair block of $j$. This would give two pair blocks in a column containing a high pair-block member. Consequently $z$ is $v$ or a gap of $j$. Since $z$ is not a neighbor of $y$, the degree rule forces $g_j=2$ and $y$ to be a tip in $T_j$. Charge to such a $j$. This argument also shows that at most one request of this last type can arrive at $y$; with a different sender it would necessarily be a tip in the corresponding column, while the same sender chose distinct receivers.

Every charged column has a single pair block, and is exceptional, has at least three cherries, or is counted by $b$. Each receives at most two charges. With two high members only direct charges occur. With one high member there is at most one direct charge and at most one redirected from the low member. With neither high, at most one redirected charge per member is possible. This proves (6).

Add the first inequality of (6) to half the second. Substituting (2) and (4) gives
$$
 k\le4D+\mu-2c-\tfrac32w-\tfrac12s-z_0+\tfrac12e+\tfrac14L
 \le4D+\mu-2c-w-\tfrac12s-z_0+\tfrac12e. \tag{7}
$$

## 4. Joint use of incidences and requests

In a double column $i$ all four pair-block members are low. Let $w_i$ be the sum of $3-\deg x$ over them. If $g_i=0$ then $w_i\ge4$. If $g_i=1$ then $w_i\ge1$. Indeed, otherwise all four members have degree three and each is adjacent both to its mate and to the gap $u$. The gap is then high with all neighbors among these four. Every request from $u$ goes to one of them. In the display deleting $u$ its witness cherry would have to be that member and its mate, since $i$ still separates the member from every other taxon. But the mate edge has $u$ as a common neighbor, so its separating color survives unchanged, impossible.

For each double column put $u_i=1$ if it has a gap which also occurs as a gap elsewhere, and zero otherwise. We claim that whenever neither of the pairs in a double column meets all the hypotheses of (5),
$$
 w_i\ge4-u_i-2(t_i-2). \tag{8}
$$
It suffices to consider $g_i=1$. When $t_i=2$, a pair block whose members are adjacent in $G$ has at most one tip by the stated hypothesis. The sum of their degrees counts the mate edge twice, at most one color-$i$ incidence, and at most two adjacencies to the gap. If the gap is private there is at most one such adjacency by the common-neighbor rule. Thus the degree sum is at most five and at most four for a private gap. For a nonadjacent pair the sum is at most four. If the two pairs both attained five, both mate edges would be present and the gap adjacent to all four members. This is impossible by exactly the request argument at the start of this section, which uses only those adjacencies. This proves (8) when $t_i=2$. For $t_i=3$ the bound $w_i\ge1$ suffices except at a private gap. There each adjacent pair has degree sum at most five even allowing two tips, and each nonadjacent pair at most four. Larger $t_i$ are immediate.

**When $1\le D\le2$.** Here $k\ge7$. A triple column would have six members of degree at most two, so $w\ge6$. Since $2e\le D+s+z_0$ by (4), the second bound of (7) would give $k\le4D+4-6+D/4\le6.5$. Thus $e=0$ and $a\ge D$ gives $w\ge1$.

At $D=1$, (7) forces $k=7,\mu=4,s=0$. A pairwise intersecting family of four distinct pairs is a star. Its center would have at least four pair incidences, whereas $s=0$ implies exactly two pair incidences per taxon by the two-partner rule.

At $D=2$ we have $R+s\le k-4$. Any pair satisfying all the hypotheses of (5) therefore accounts for the entire positive excess $R$ and implies $s=0$. If there is such a pair, choose a taxon with $\gamma_x>1$. It belongs to every such pair. At most two columns can therefore contain one.

* If $\mu=0$, (7) forces $k=7,w=1,s=c=z_0=0$. Both doubles must contain a pair satisfying the hypotheses of (5), since otherwise (8) would give $w_i\ge3$. Any gap in either double column is therefore private: every taxon with gap multiplicity above one belongs to a pair in that column. If there is no gap, $w_i\ge4$. With a private gap even allowing two tips per pair, each adjacent pair has degree sum at most five and a nonadjacent pair at most four. Thus $w_i\ge2$, also impossible.
* If $\mu=1$, (7) gives $2c+w\le2$, hence $c=0,w\le2$. Each double must contain a pair as in (5) by (8). This gives at least two doubles and one exceptional single-pair column containing such a pair, contradicting the limit of two.
* If $\mu=2$, then no double can contain such a pair. By (7), $2c+w+z_0\le3$. As $c\le1$ and $a\ge2$, some double has $t_i=2$, so $w\ge3$ by (8). Thus $c=z_0=0,w=3$. Both doubles have $w_i\ge3$. These six units of deficiency in the two doubles already use all $2w=6$ units over all pair incidences, since each taxon has exactly two incidences. No receiver of positive deficiency can therefore occur in a single-pair column. This gives $L=0$. The first bound of (7) now gives $k\le8+2-3\cdot3/2<7$, impossible.

**When $D\ge3$.** No pair as in (5) exists. Thus $\mu=0$ and (8) applies to every double. Put $p(x)$ equal to the number of pair blocks containing $x$. We have $p(x)\ge2$ and $\sum_x(p(x)-2)=2s$. Sum the deficiencies $3-\deg x$ over pair-block incidences in all double and triple columns, calling the sum $V$. All their members are low. Each triple contributes at least six. Also $\sum_i u_i\le2R$, since $\gamma\le 2(\gamma-1)$ at $\gamma\ge2$. Therefore
$$
 4a+6e-2R-2c\le V,\qquad
 V+L\le\sum_{x\ {\rm low}}(3-\deg x)p(x)\le2w+6s.
$$
Indeed, each request counted by $L$ uses a pair incidence at the receiver of positive deficiency, in a column with a single pair block since its sender is high. That incidence is used by no other such request and does not contribute to $V$.

Substituting (3) and (4),
$$
 0\le L\le2w-8D+2k-4z_0+2e+2c.
$$
The right side is nonnegative. Substituting it in the first bound of (7) gives the other side of
$$
 4D+2z_0-e-c-w\le k\le4D-4z_0+2e-3c-2w-s.
$$
Thus $w+s+2c+6z_0\le3e$. But if $F$ counts the vertices of degree at most two, then
$$
 6e\le\sum_{\deg x\le2}p(x)\le2F+2s\le2w+2s.
$$
Hence $c=z_0=0$ and $F=w$, so all vertices of degree at most two have degree exactly two. In a triple column all six members have degree two. Each must be adjacent to its mate and have a color edge of this column, since there are no gaps. This requires at least three cherries there, contrary to $c=0$. Thus $e=0$ and $w=s=0$. Yet $a=D\ge3$ gives $w\ge1$. This is the required contradiction.

## 5. Additional capacities and the large cases

For §§5–7 use §1 and the graph, requests and leaf rule from §2 before (1). We have $6\le k\le9$ and maximum degree at most five initially.

**One gap and three pairs.** Here is the one-gap argument for $7\le k\le9$. We will also use it in §6. Assume three gaps with a pair have already been excluded, so the maximum degree is four. If $k=7$ and $n\le12$, assume also that two gaps with at least two pairs have been excluded. Suppose $i$ has a single gap $u$ and at least three pairs. If all blocks are pairs, every cherry in every other omission is a mate edge or touches $u$, giving at most $4+4=8$ instead of twelve. Thus there are exactly three pairs and one further block, necessarily of size at least three, so $n\ge10$.

Call the six pair members the core. The available edges are the three mate edges and the edges from $u$ to core vertices. Every other omission supplies at least one available edge by the leaf rule. There are at least $k-1\ge6$ colors on these edges. Therefore $u$ has at least three core neighbors.

If $u$ has four core neighbors, every request from $u$ goes to one of them, by the degree rule. Each request must have as witness the receiver's mate in $i$, since $i$ survives deletion of $u$. These two mate pairs are different by disjointness of the witness cherries. Each request column gives an edge at $u$ by the degree rule. If the corresponding mate edge is present, it too has that request color since the request separates its ends. Thus each of the two requests costs at least one of the seven possible distinct colors, by a missing mate edge or by repetition. The costs are distinct since the two request columns differ and the mate pairs differ. This leaves at most five colors, impossible.

Hence exactly three core neighbors occur and $k=7$. Every one of the six available edges exists and their colors are distinct. For a core neighbor $x$ let $y$ be its mate in $i$. The display in which $ux$ is a cherry contains no other available cherry. The quotient tree of $i$ has a terminal pair, which can therefore only be $xy$. Its split side must contain $u$ as well as $x,y$ since $ux$ is a cherry. Thus this side is exactly $\{u,x,y\}$.

Let $j$ be the color of the mate edge $xy$. In the display just considered, $j$ separates $x,y$ and cannot separate $x,u$. At most one block of $j$ can cross the three-label split. The block at $y$ must cross, since neither $x$ nor $u$ can be in it. The block at $x$ is therefore confined to the three labels, and must be exactly $ux$. In particular $y$ cannot be another core neighbor of $u$, since that would force $u$ to be a gap of $j$ by the common-neighbor rule.

We conclude that the three core neighbors are from distinct pairs. Each mate color contains the pair consisting of $u$ and the corresponding neighbor. In that color the other two core neighbors are gaps: their edges to $u$ have different colors. Hence every core neighbor is a gap at least twice, giving $R\ge3$. These mate colors have exactly two gaps.

This is enough for $n\ge13$ at $k=7$, since $g+p\le4$ in every column by $n>10$ and $R\le4k-2n\le2$. At $k=7$, for $10\le n\le12$ assume in addition that the two-gap two-pair case has already been excluded. Then each of the three mate colors has exactly one pair. Let $m$ be the number of one-gap three-pair columns. Every remaining column satisfies $g+p\le3$. Here four gapless pairs are impossible by $4+(k-1)<2(k-1)$ leaf occurrences. Consequently
$$
 R+s\le3k+m-2n\le1+m.
$$
If all $m$ have the same gap $u$, its own excess is at least $m-1$, in addition to the three repeated core neighbors. Thus $R\ge m+2$. If two have distinct gaps, each supplies a set of three mate colors, with overlap at most one: a shared color must pair the two gaps together, and partners in each of the sets of three are distinct. None of those colors is a one-gap three-pair column. This gives $m\le2$. Each gap then has at least three pair incidences, so $2s\ge2$. Now $R+s\ge4>1+m$. Both cases are impossible.

### At least thirteen taxa

Let $n\ge13$. Every column has a state of size at least three, so $g_i+p_i\le4$. The partner and singleton demands imply $\sum p_i\ge n$ and $\sum g_i\ge n$. In particular $k=6$ is impossible. The gap excess $R=\sum_x(\gamma_x-1)$ is at most $4k-2n$, hence at most two, six or ten for $k=7,8,9$ respectively.

**Selected edges and cuts.** In each case below a column $i$ forces at least one cherry among a specified list of possible edges in every $T_j$ for $j\ne i$. Select just one such edge per omission. This gives a graph $H$ on the specified labels with $k-1$ edges of distinct colors, one per other column. For a selected edge $e$ of color $j$ let $Z$ be the set of gaps of $j$ among those labels. It avoids the endpoints of $e$. In $H-e-Z$ (delete the edge, then the vertices) every connected component lies in a single block of $j$. Indeed both endpoints of any surviving edge are nongaps, and cannot be separated by $j$ since that edge has another color. Therefore $Z$ must disconnect the ends of $e$ in $H-e$. Also a nongap vertex in a component of size at least three cannot be a member of a pair block of $j$.

**Three gaps and a pair.** Here $i$ has just two blocks and one pair. As in §2 the selected edges lie among five labels (the pair and the gaps). For each $H$ and each edge $e$, minimize $|Z|$ under the cut condition just stated, allowing at most three gaps. Summing over edges, adding the three gaps of $i$ and subtracting five gives a lower bound on $R$, since every outside vertex has at least one gap. The smallest bounds over all $H$ are four, seven and thirteen for $k=7,8,9$ respectively, by the code below. All exceed the respective budgets. As in §2, this proves that the maximum degree of $G$ is at most four.

The one-gap three-pair exclusion at the start of this section now applies.

**Two gaps and two pairs.** Assume $i$ has pairs $01,23$ and gaps $4,5$. These are the six specified labels. Every other omission has a cherry within a pair together with the gaps, hence among the same eleven available edges as in §2. We enumerate those graphs $H$ having maximum degree at most four. Within each pair, between the pairs, and between the gaps we can relabel freely, so retain the lexicographically least edge list in each orbit. We impose two weighted inequalities after this relabeling.

Here is the projection test. Call the remaining $m=n-6\ge7$ taxa outside. In column $i$ they form the third block. For each selected edge $e$ consider the column $j$ of its color. Let $A$ be the restriction of $j$ to the six specified taxa. Enumerate all such partitions by assigning successive canonical state numbers in order of first appearance, with at most five states. Every represented state has one of four roles:

1. a gap,
2. a pair block,
3. a block of size at least three wholly among the six,
4. a block of size at least three meeting the outside.

The observed class size $q$ is one in role 1, at most two in role 2 and at least three in role 3. There is no further size test for role 4. Let $G_x,P_x$ be the gap and pair-block membership indicators in $j$ at $x$. Of the selected edges, $j$ must separate exactly $e$. We test this using the indicators and state numbers.

Write $g,p$ for the **full-column** counts in $j$. They are at least the numbers of represented states of roles 1 and 2, respectively. We allow $g=0,1,2,3$ with respective upper bounds $p\le3,2,2,0$. Indeed the earlier three-gap and one-gap arguments apply, as does the gapless four-pair exclusion by the leaf bound ($4+(k-1)<2(k-1)$). In particular three gaps and no pair block are explicitly allowed. If $l$ counts the represented states of roles 3 and 4, then $g+p+l\le5$. Outside the six there must be
$$
 g'=g-\sum_x G_x,\qquad p'=2p-\sum_x P_x
$$
gap and pair-block incidences. When all five states are accounted for and no role 4 occurs, every outside taxon is counted in these two numbers, so $g'+p'\ge7$.

There is also a joint condition on $i,j$. In any common display, the bipartite intersection graph of their hulls is a forest. Indeed, if there were a cycle, root the display anywhere and choose among its hulls the one whose point nearest the root is deepest. Its two neighbors in the cycle both contain that point by following root paths to their intersections with the chosen hull. This contradicts disjointness within their color.

For rows $x=0,1,2,3$, the graph therefore contains the edges from $\lfloor x/2\rfloor$ to $A[x]$, with left nodes 0 and 1 denoting the pair blocks in $i$. Left node 2 denotes the outside block. Join it to every state of role 4 and every state of role 2 seen only once. These are necessary intersections by common taxon labels. Ignore any unrepresented states. Now for each selected edge $f\ne e$ use the display in which $f$ is a cherry. That display includes $i,j$. Its cherry parent belongs to the block hull of either endpoint whenever that endpoint is a nongap in the column considered. Thus for each $u,v$ in $f$ with $u<4$ and $G_v=0$ add the edge from $\lfloor u/2\rfloor$ to $A[v]$. The graph with these extra edges must remain a forest. Do this **separately** for each $f$, since the displays differ.

Finally put $W=2g'+p'$. Over all $j\ne i$ we require $\sum W\ge28$ since the outside taxa are neither gaps nor in pair blocks of $i$, and each needs at least one gap and two pair-block incidences. Likewise $\sum G_3\ge1$, $\sum P_0\ge1$, $\sum P_4,\sum P_5\ge2$, using the two distinct partner requests. In particular
$$
 \sum(3G_3+2P_0+4P_4+2P_5+3W)\ \ge\ 101,\qquad
 \sum(2P_4+W)\ \ge\ 32. \tag{9}
$$
For each selected edge maximize each score independently over its surviving choices. Even the sum of these upper bounds fails one of (9), or some edge has no choice at all. A linear programming search suggested the weights. The replay below computes every bound with ordinary integers, without an optimizer. It is harmless that the projection tests may admit extra choices.

~~~python
"""Small five-state projections. Python standard library."""
from itertools import combinations as choose, product, permutations


def minimum_cut(H, e):
    for r in range(4):
        for Z in choose(set(range(5)) - set(e), r):
            A = {e[0]}
            for _ in range(5):
                for f in H:
                    if f != e and not set(f).intersection(Z) and A.intersection(f):
                        A.update(f)
            if e[1] not in A:
                return r
    raise AssertionError


def forest(edges):
    C = [{x} for x in range(8)]
    for i,j in edges:
        if i in C[j+3]:
            return False
        A = C[i] | C[j+3]
        for a in A:
            C[a] = A
    return True


def partitions(n):
    if n == 0:
        yield ()
        return
    for A in partitions(n-1):
        for i in range(min(max(A,default=-1)+2,5)):
            yield A+(i,)


V = range(6)
available = [(x,y) for x,y in choose(V,2) if x//2 == y//2 or y >= 4]
sym = [s+t+u for a,b in [(0,2),(2,0)] for s in permutations((a,a+1))
       for t in permutations((b,b+1)) for u in permutations((4,5))]


def projections():
    for A in partitions(6):
        sizes = [A.count(i) for i in range(max(A)+1)]
        for roles in product(*[[r for r in (1,2,3,4)
                                if r == 4 or (r == 3 and q >= 3) or (r <= 2 and q <= r)]
                               for q in sizes]):
            gs = tuple(int(roles[a] == 1) for a in A)
            ps = tuple(int(roles[a] == 2) for a in A)
            sep = frozenset((x,y) for x,y in available
                            if not gs[x] and not gs[y] and A[x] != A[y])
            if not sep:
                continue
            edges = {(x//2,A[x]) for x in range(4)}
            edges.update((2,i) for i,r in enumerate(roles)
                         if r == 4 or (r == 2 and sizes[i] == 1))
            if not forest(edges):
                continue
            large = roles.count(3)+roles.count(4)
            for g in range(roles.count(1),4):
                for p in range(roles.count(2),(4,3,3,1)[g]):
                    if g+p+large > 5:
                        continue
                    outside = (g-sum(gs),2*p-sum(ps))
                    if g+p+large == 5 and roles.count(4) == 0 and sum(outside) < 7:
                        continue
                    W = 2*outside[0] + outside[1]
                    scores = (3*gs[3]+2*ps[0]+4*ps[4]+2*ps[5]+3*W,2*ps[4]+W)
                    yield A,gs,sep,edges,scores


pool = list(projections())


def six(H):
    best = {e: [-1,-1] for e in H}
    for A,gs,sep,edges,scores in pool:
        hits = sep.intersection(H)
        if len(hits) != 1:
            continue
        e = next(iter(hits))
        for f in H:
            if f == e:
                continue
            extra = {(u//2,A[v]) for u in f if u<4 for v in f if not gs[v]}
            if not forest(edges | extra):
                break
        else:
            best[e] = list(map(max,best[e],scores))
    if any(a < 0 for a,b in best.values()):
        return 0
    if sum(a for a,b in best.values()) < 101:
        return 1
    if sum(b for a,b in best.values()) < 32:
        return 2
    raise AssertionError(H)


for k in (7,8,9):
    five = [sum(minimum_cut(H,e) for e in H)-2
            for H in choose(choose(range(5),2),k-1)]
    count = [0,0,0]
    seen = 0
    for H in choose(available,k-1):
        if any(sum(x in e for e in H)>4 for x in V):
            continue
        seen += 1
        if any(tuple(sorted(tuple(sorted((p[x],p[y]))) for x,y in H)) < H for p in sym):
            continue
        count[six(H)] += 1
    print(k,len(five),min(five),seen,*count)
~~~

Output columns are $k$, five-label graph count, minimum excess-gap bound, six-label graph count before taking orbits, then orbit counts rejected by a missing choice, the first sum and the second sum respectively.

~~~text
7 210 4 450 0 47 2
8 120 7 300 1 30 3
9 45 13 125 3 14 0
~~~

**Finish.** We have excluded every case $p_i+g_i=4$ since four gapless pairs have too few leaf occurrences as just noted. This proves (1) and completes the case $7\le k\le9$, $n\ge13$ by §§3–4.

## 6. Six to nine columns on at most twelve taxa

Use $6\le k\le9$ and $n\le12$. On at most five labels $G$ cannot have twelve edges. At $n=6$, $g\le2$ since two blocks require four labels. Hence $\Delta(G)\le4$ and $4k\le24$, forcing $k=6$ and all vertices of degree four. Take any pair block, which exists by the requests. Its column must have two gaps and therefore two pair blocks. All four pair members see their mate and both gaps by the degree rule. Each gap has only these four neighbors and both its requests go to them. After deleting the requesting gap, the witness of either request must be the mate or the other gap. The mate is impossible since the mate edge has the sender as a common neighbor, so its separating column survives unchanged. Both witnesses would have to use the other gap, impossible.

**Initial filters.** Assume $7\le n\le12$. There must be at least ten distinct cherries across the other omissions of any given column. Four pairs with a gap allow at most $4+5=9$. Three or more gapless pairs with at most one further block give at most four pair leaf occurrences and one additional leaf per other omission, short of $2(k-1)$ (five pairs alone give at most five). Three gapless pairs with two further blocks require $n=12$ and further block sizes $3,3$, allowing only $3+3+3=9$ cherries. Thus $p\le3$ and $p\le2$ for $g=0$.

We do three finite tests. The first two use every $k$ from six to nine. They allow other columns with one gap and three pairs throughout.

1. **Phase A** excludes a column $i$ with three gaps and a pair for $7\le n\le12$. The core is one pair $01$. Every remaining nongap is in the outside block. At $n=7$ the outside block itself is a pair.
2. **Phase B** now has $\Delta(G)\le4$ and excludes a column $i$ with two gaps and at least two pairs for $8\le n\le12$. The core consists of the pairs $01,23$. The outside labels form one block by arity. At $n=8$ this is a third pair. A further block is required because $n\ge7$, so this phase need not consider $n=7$.
3. **Phase C** concerns only $k=6$ with $n=7,8$. Exclude a column $i$ with two gaps and one pair $01$, the core. The remaining three or four nongaps cannot form two blocks of size at least three. Thus they form one outside block.

As in §5, in each other omission choose a cherry within one of the core pairs plus the gaps. In A and C the only core pair is a terminal block, since there are just two blocks. In B at least one of the two core pairs is terminal since there are just three blocks. Thus the lists of available edges are the ten edges on five labels in A, the eleven edges on six labels in B, and the six edges on four labels in C. Take all labeled graphs $H$ on this list with $k-1$ edges, disallowing degree above four in B.

### Enumerating the omission display

Every cherry of $T_i$ is separated by $i$ and therefore meets the core. Consequently all leaves outside the core are attached singly along edges of the binary tree on the core. Indeed an attached subtree with at least two leaves would give a cherry disjoint from the core. Use all possible placements, up to permuting the outside labels and the gaps, subject to no gap being in a cherry.

In phases A and C the tree is a path between the two core leaves with the other leaves attached in order $2,3,\ldots,n-1$. Only $3,\ldots,n-2$ can be gaps. Reversing the path and interchanging the two core labels acts on these positions by $x\mapsto n+1-x$.

In phase B the tree on four core labels has split $01|23$ or $02|13$, since $03|12$ is obtained from the latter by swapping $2,3$. Write $(a,b,d,e)$ for the numbers of added leaves on the four pendant edges in label order. Put all remaining extra leaves on the central edge. No ordering of these extra labels is privileged, so make them consecutive along each edge before specifying the gaps.

* At $01|23$, order the two numbers within each side and then the two sides lexicographically. If both numbers on a side are zero, its two core leaves would be a cherry in the same block of $i$, impossible. This explains the positive second entry on both sides. Interchanging sides also reverses the central edge. Since we take every placement of the gaps afterward, the reflected order is included.
* At $02|13$, take the least tuple under the four permutations preserving both the pairs in $i$ and this split. These are identity and the three double transpositions. A cherry within a side of this split is allowed. Again take all eligible placements of the gaps, including reflected placements.

The code represents a tree by two rooted branches at an edge. The two complementary shores of that edge contribute one split. A side of size two of any internal split identifies two leaves in a cherry.

### All candidate columns for a fixed tree

Every other column $j$ must display on $T_i$. If it has $q+1$ blocks, grow their hulls to connected regions as in §2. The $q$ edges between regions are internal since each region has at least two leaves. Conversely we may cut any $q$ internal edges, take the leaf sets of the components, then mark $g\le4-q$ leaves as gaps, requiring at least two remaining leaves in each component. The pieces are obtained by refining with each cut. If fewer than $q+1$ nonempty pieces occur, a component has no leaves and this choice is discarded. We keep each resulting tuple of blocks just once. Apply the initial filters above. In phases B and C exclude other columns with three gaps and a pair, already ruled out by phase A.

For every possible graph $H$, associate a list of possible columns to each edge $e$ by retaining the columns separating just $e$ of $H$. Apply the intersection-forest test of §5 using the actual blocks. For every other edge $f$ separately, its ends touch at most one nongap block in each column. When both such blocks exist add the forced intersection at the cherry parent. In the code each block is projected onto core and gaps with one further bit for meeting the outside. Its neighborhood among the blocks of $i$ is encoded by bits of values 1, 2 and 4 for core pairs $01,23$ and the outside respectively. Bit 2 is unused in phase A. The incidence graph must be a forest, which is tested by repeatedly peeling leaves.

### Combining the lists

Choose one column per list. The following are necessary conditions on the chosen columns.

* Every taxon that is not already a gap of $i$ needs a gap.
* Each core taxon needs membership in a pair block with a different partner from its mate in $i$. If the outside block of $i$ is itself a pair, each of its members needs one further pair incidence. All remaining taxa need at least two pair incidences. For noncore taxa this test allows a repeated partner, which can only weaken the filter.
* Every taxon pair not separated by $i$ needs separation.

Use a bit per requirement, with `twice` indicating remaining demand two. A list can supply a bit if some option does. When too few lists can supply it we reject, and on equality we require it from every list that can supply it. Select a column from a shortest remaining list and decrement the demands it supplies. After all choices, test for each column, including $i$, that among the pairs it alone separates there are two disjoint pairs. Indeed it must supply the cherries of its omission tree. A final test considers every single-column deletion. In the remaining columns, two blocks of the same column cannot both cross an edge. Therefore a cluster below an edge must have at most one block per column meeting both the cluster and its complement. Mark such a cluster viable if it is a singleton or is the union of two disjoint already viable nonempty clusters. By rooting on an edge, the full set must be viable whenever a display exists. In the program, a column is recovered from its gaps and all its separated pairs: among nongaps, two labels have the same state exactly when they are not separated.

~~~python
"""Complete enumeration for the small cases, Python standard library."""
from collections import Counter
from functools import lru_cache
from itertools import combinations, product


def append(tree, rows):
    for x in rows:
        tree = (tree, x)
    return tree


def shapes(c, n):
    if c == 2:
        yield (append(0, range(2, n-1)), (1, n-1))
        return
    for a, b, d, e in product(range(n-3), repeat=4):
        if a+b+d+e > n-4:
            continue
        start = 4
        branch = []
        for v, q in enumerate((a, b, d, e)):
            branch.append(append(v, range(start, start+q)))
            start += q
        x, y, z, w = branch
        if a <= b and d <= e and (a,b) <= (d,e) and b and e:
            yield (append((x,y), range(start,n)), (z,w))
        if (a,b,d,e) == min((a,b,d,e), (b,a,e,d), (d,e,a,b), (e,d,b,a)):
            yield (append((x,z), range(start,n)), (y,w))


def splits(tree, n):
    out = []
    def walk(t):
        if isinstance(t, int):
            return 1 << t
        B = walk(t[0]) | walk(t[1])
        out.append(B)
        return B
    walk(tree[0])
    walk(tree[1])
    out.pop()  # Both shores of the root edge were visited.
    assert len(out) == n-3
    return out


def placements(c, n, cuts):
    U = (1 << n) - 1
    tips = 0
    for S in cuts:
        for side in (S, U ^ S):
            if side.bit_count() == 2:
                tips |= side
    choices = [x for x in range(c,n) if not (tips >> x) & 1]
    for G in combinations(choices, 3 if c == 2 and phase == 1 else 2):
        if c == 2 and G > tuple(n+1-x for x in reversed(G)):
            continue
        yield G


def partitions(cuts, n):
    U = (1 << n) - 1
    for q in range(1,5):
        for chosen in combinations(cuts, q):
            pieces = [U]
            for cut in chosen:
                pieces = [z for B in pieces for z in (B & cut, B & ~cut) if z]
            if len(pieces) != q+1 or min(B.bit_count() for B in pieces) < 2:
                continue
            for g in range(5-q):
                for G in combinations(range(n), g):
                    Z = sum(1 << x for x in G)
                    row = tuple(sorted(B & ~Z for B in pieces))
                    if min(B.bit_count() for B in row) >= 2:
                        yield row


def encode(c, n, cuts):
    for row in set(partitions(cuts, n)):
        G = ((1 << n) - 1) ^ sum(row)
        mates = [B for B in row if B.bit_count() == 2]
        g, p = G.bit_count(), len(mates)
        if p >= 4 or (not g and p >= 3):
            continue
        if phase != 1 and g == 3 and p:
            continue
        P = sum(B for B in mates if B != 3 and (c == 2 or B != 12))
        A = {x:B for x in range(n) for B in row if (B >> x) & 1}
        sep = sum(edge[x,y] for x,y in combinations(A,2) if A[x] != A[y])
        yield row, G | (P << n) | (sep << (2*n))


def forest(right):
    edges = {(a,3+b) for b,mask in enumerate(right) for a in range(3) if (mask >> a) & 1}
    while edges:
        freq = Counter(x for e in edges for x in e)
        new = {e for e in edges if all(freq[x] >= 2 for x in e)}
        if edges == new:
            return False
        edges = new
    return True


@lru_cache(None)
def signature(c, row):
    # Bit M denotes meeting the outside.
    tmp = tuple(int(bool(B & 3)) + 2*(c == 4 and bool(B & 12)) + 4*(B >> M) for B in row)
    if not forest(tmp):
        return []
    sep, bad = set(), set()
    for j,(x,y) in enumerate(E):
        hit = [r for r,B in enumerate(row) if B & ((1 << x) | (1 << y))]
        if len(hit) == 2:
            sep.add(j)
        elif hit and x < c:
            add = list(tmp)
            add[hit[0]] |= 1 << (x//2)
            if not forest(add):
                bad.add(j)
    if not sep:
        return []
    return [(q,next(iter(H & sep))) for q,H in enumerate(graphs)
            if len(H & sep) == 1 and not H & bad]


def graphlist(c):
    for m in sizes:
        for Q in combinations(range(len(E)), m):
            degree = Counter(v for j in Q for v in E[j])
            if c == 2 or max(degree.values()) <= 4:
                yield frozenset(Q)


def trial(c, n, G, pool):
    # On the graph the tested gaps occupy c,...,M-1.
    gaps = sum(1 << x for x in G)
    core = (1 << c) - 1
    outside = ((1 << n) - 1) ^ core ^ gaps
    blocks = [3] + ([12] if c == 4 else []) + [outside]
    initial = sum(edge[x,y] for A,B in combinations(blocks,2)
                  for x in range(n) if (A >> x) & 1 for y in range(n) if (B >> y) & 1)
    required = ((1 << (2*n+len(pairs))) - 1) ^ gaps ^ (initial << (2*n))
    twice = (gaps if outside.bit_count() == 2 else (((1 << n) - 1) ^ core)) << n
    lookup = []
    for t in range(1 << n):
        a = t & core
        for j,x in enumerate(G):
            if (t >> x) & 1:
                a |= 1 << (j+c)
        if t & outside:
            a |= 1 << M
        lookup.append(a)
    domains = [{e:[] for e in H} for H in graphs]
    for row,cover in pool:
        B = tuple(sorted(lookup[x] for x in row))
        for q,e in signature(c,B):
            domains[q][e].append(cover)
    for D in domains:
        if all(D.values()):
            viable[len(D)] += 1
            solve(list(D.values()), required, twice, [(gaps, initial)])


def decodable(selected):
    columns = []
    for gaps, sep in selected:
        labels = [x for x in range(n) if not ((gaps >> x) & 1)]
        groups = {sum(1 << y for y in labels if y == x or not (edge[x,y] & sep))
                  for x in labels}
        columns.append(groups)
    for j in range(len(columns)):
        viable = set()
        for S in range(1, 1 << n):
            if any(sum(bool(B & S) and bool(B & ~S) for B in blocks) > 1
                   for i,blocks in enumerate(columns) if i != j):
                continue
            if S.bit_count() == 1 or any(not (T & ~S) and (S ^ T) in viable for T in viable):
                viable.add(S)
        if (1 << n)-1 not in viable:
            return False
    return True


def solve(D, need, twice, selected):
    if not D:
        if need:
            return
        stats[len(selected),'complete'] += 1
        for j,(_,Q) in enumerate(selected):
            private = Q
            for l,(_,T) in enumerate(selected):
                if l != j:
                    private &= ~T
            if not any(private & bit and private & disjoint[bit] for bit in disjoint):
                return
        stats[len(selected),'late'] += 1
        if decodable(selected):
            raise ValueError('surviving assignment', selected)
        return
    union = []
    for options in D:
        b = 0
        for x in options:
            b |= x
        union.append(b)
    force, remaining = 0, need
    while remaining:
        x = remaining & -remaining
        remaining -= x
        v = sum(bool(mask & x) for mask in union)
        request = 1 + bool(twice & x)
        if v < request:
            return
        if v == request:
            force |= x
    reduced = []
    for options,U in zip(D,union):
        req = U & force
        rows = [v for v in options if v & req == req]
        if not rows:
            return
        reduced.append(rows)
    reduced.sort(key=len)
    for v in reduced[0]:
        solve(reduced[1:], (need & ~v) | twice, twice & ~v, selected + [(v & ((1 << n)-1), v >> (2*n))])


def main(step):
    global M, E, graphs, n, pairs, edge, disjoint, viable, stats, phase, sizes
    phase = step
    c = 4 if phase == 2 else 2
    M = (5,6,4)[phase-1]
    sizes = (5,) if phase == 3 else (5,6,7,8)
    Ns = (range(7,13), range(8,13), range(7,9))[phase-1]
    E = [(x,y) for x,y in combinations(range(M),2) if y >= c or x//2 == y//2]
    graphs = list(graphlist(c))
    signature.cache_clear()
    for n in Ns:
        pairs = list(combinations(range(n), 2))
        edge = {e:1 << i for i,(x,y) in enumerate(pairs) for e in [(x,y),(y,x)]}
        disjoint = {edge[e]:sum(edge[f] for f in pairs if set(f).isdisjoint(e)) for e in pairs}
        viable, stats = Counter(), Counter()
        for T in shapes(c,n):
            cuts = splits(T,n)
            pool = list(encode(c,n,cuts))
            for G in placements(c,n,cuts):
                stats['trees'] += 1
                trial(c,n,G,pool)
        for m in sizes:
            print(m+1, phase, n, stats['trees'], viable[m],
                  stats[m+1,'complete'], stats[m+1,'late'], 0, flush=True)


if __name__ == '__main__':
    for step in (1,2,3):
        main(step)
~~~

The output columns are $k$, phase (1, 2, 3 for A, B, C), $n$, tree and gap placements, cases with every list nonempty, full assignments meeting the demands, those passing the disjoint exclusive-pairs test, and survivors. An exception is raised if any assignment passes the final deletion test.

~~~text
6 1 7 1 250 40819 417 0
7 1 7 1 198 89041 8 0
8 1 7 1 93 23460 0 0
9 1 7 1 18 561 0 0
6 1 8 2 462 11106 0 0
7 1 8 2 310 7899 0 0
8 1 8 2 107 721 0 0
9 1 8 2 13 0 0 0
6 1 9 6 1160 44 0 0
7 1 9 6 647 20 0 0
8 1 9 6 166 0 0 0
9 1 9 6 12 0 0 0
6 1 10 10 1622 0 0 0
7 1 10 10 810 0 0 0
8 1 10 10 182 0 0 0
9 1 10 10 12 0 0 0
6 1 11 19 2570 0 0 0
7 1 11 19 1162 0 0 0
8 1 11 19 232 0 0 0
9 1 11 19 12 0 0 0
6 1 12 28 3384 0 0 0
7 1 12 28 1450 0 0 0
8 1 12 28 269 0 0 0
9 1 12 28 12 0 0 0
6 2 8 34 5407 85522 0 0
7 2 8 34 1199 12506 0 0
8 2 8 34 63 654 0 0
9 2 8 34 0 0 0 0
6 2 9 129 27307 2202 0 0
7 2 9 129 11283 3372 0 0
8 2 9 129 2172 550 0 0
9 2 9 129 200 1 0 0
6 2 10 401 71002 76 0 0
7 2 10 401 25911 388 0 0
8 2 10 401 3641 99 0 0
9 2 10 401 212 0 0 0
6 2 11 1008 121621 0 0 0
7 2 11 1008 36251 22 0 0
8 2 11 1008 4041 0 0 0
9 2 11 1008 184 0 0 0
6 2 12 2290 185860 0 0 0
7 2 12 2290 48526 0 0 0
8 2 12 2290 4692 0 0 0
9 2 12 2290 190 0 0 0
6 3 7 2 0 0 0 0
6 3 8 4 0 0 0 0
~~~

I cross-checked all rows with a second implementation in C++ which first drops gaps, cuts the restricted tree and uses a forest criterion on three left vertices. The Python code suffices for this proof.

At $k=7,8,9$, the one-gap argument of §5 now applies. Thus (1) holds, and §§3–4 give the contradiction.

## 7. The six-column finish

**Seven to nine labels.** When $n=7$ or $8$ all columns with pairs now have at most one gap. Hence $\Delta\le3$ and $3n\ge24$, forcing $n=8$ with every vertex of degree three. Every pair block must then have a gap in its column and both its members neighbor that gap. No column has two such pairs, since that would give the gap degree at least four. Thus $\sum p\le6<n$, impossible.

For $9\le n\le12$, all columns now satisfy $g+p\le3$ except possibly columns with one gap and three pairs. Let $m$ count those columns. We have
$$
 2n + R+s \le 18+m,\qquad n\le\sum g\le18-2m.
$$
This excludes $n=11,12$, since at $n=11$ it would require $m\ge4$ and $2m\le7$, and at $n=12$ it would require $m\ge6$ and $2m\le6$. At $n=9$, a one-gap three-pair column would have a fourth pair, already excluded. Thus (1) holds at $n=9$. Now $D=3$, so $R=s=0$ and no pair as in (5) can occur. Apply (6)–(8) and the $D\ge3$ argument of §4, which uses only these inequalities and the absence of (5), to obtain the contradiction.

**Ten labels.** Here $2\le m\le4$ and $R+s\le m-2$. Fix a column $i$ with one gap $u$ and three pairs. Its remaining block has size three. Every cherry in the five other omissions is one of the three mate edges, one of the three edges within the remaining block, or incident to $u$. Since $\Delta\le4$, at most ten distinct cherries are possible. We need ten, so all these edges occur, $u$ has degree four, and each other omission gives exactly two cherries. As $m\ge2$, applying this to two such columns gives $t_j=2$ for every $j$.

The $m$ gaps in question cannot all be the same taxon since that gives $R\ge m-1$. Choose two different ones $u,v$. Both have degree four. In the column with gap $u$, $v$ cannot lie in a pair by the degree rule. Thus it lies in the size-three block. It has at most two neighbors there and at most one neighbor via that column's color. Its fourth neighbor must be $u$.

Any pair containing a degree-four taxon is in a column with two gaps and exactly one pair, since phase B excluded two gaps with more pairs. The case $m=4$ is impossible: the two remaining columns would need three gaps each to cover all ten taxa, leaving no pair incidence for $u$. Hence $m\le3$ and $R\le1$. A pair with two degree-four members would be a graph edge with both members tips in its omission by the degree rule, so (5) would imply $R\ge2$. Thus each degree-four taxon accounts for at least two different single-pair columns, and none can be shared between two such taxa. The two taxa $u,v$ already require four columns outside the $m$. Therefore $m=2$ and $R=0$.

Finally $v$ has already used its unique gap in a one-gap three-pair column. In both columns supplying the pair incidences at $u$, the taxon $v$ must be a nongap, and it cannot be the partner of $u$. Both columns therefore separate $u,v$, contrary to the unique color of their graph edge.

This proves the result also for six columns.

### Scope

The result rules out pair separation for any both-minimal incompatible five-state table with at least six columns. An unseparated pair need not be a duplicate pair, as either taxon can have a singleton label. If their sets of gap columns were comparable, one could delete the taxon with more gaps, display the rest and add a copy at its partner, assigning the extra singleton labels at the new leaf. This would give a display of the original table. Thus the two sets must be incomparable.

Mathematical note for independent review by @retiredrats with Codex (gpt-6.3-astra).
