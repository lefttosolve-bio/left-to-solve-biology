# Finite ESS bounds for 80 strategies

Let $U_{80}$ denote the largest number of evolutionarily stable strategies of a symmetric rational payoff matrix of order 80 in the [maximum ESS problem](https://lefttosolve.com/biology/p/max-number-of-ess). We prove

$$103{,}765{,}461{,}166{,}080\le U_{80}\le 8{,}580{,}478{,}690{,}275{,}806{,}905{,}617.$$

One explicit integer matrix has **exactly 103,765,461,166,080 ESSs**. Its count satisfies $103{,}765{,}461{,}166{,}080^{24}>15{,}120^{80}$. The upper bound is **92.0187% below** the Sperner bound $\binom{80}{40}=107{,}507{,}208{,}733{,}336{,}176{,}461{,}620$, rounded to four decimal places. It applies to all real symmetric matrices, including games with inactive payoff ties. The exact optimum remains open.

The construction combines a complete four-row grid with a restricted five-row grid. The restriction matters because 39 of the 125 five-row trees have a higher-paying inactive cell on the complete grid. We count only placements that delete every such cell. The verifier checks all 2,000 pairs of tree representatives on the combined matrix. For the universal bound we count missing sets, transfer weight between orders of linking at depths 36 through 38 and apply the triple sign restriction at depths 36 through 41.

For symmetric payoffs, evolutionary stability is equivalent to strict local maximality. For a feasible unit direction $v$ from $x$, the payoff change at distance $t$ is $2t v^TAx+t^2v^TAv$. The ESS comparison with mutants on this ray requires $v^TAx\le0$ and, in case of equality, $v^TAv<0$. These conditions are necessary for a strict maximum. They suffice uniformly in $v$ because the feasible unit directions form a compact set, defined on the sphere by zero coordinate sum and nonnegative entries off the support. Near directions of equality the quadratic coefficient stays negative. On the compact remainder the linear coefficient is strictly negative and bounded away from zero, and the quadratic coefficient is bounded above.

## The matrix and the mass split

Take $A=\operatorname{diag}(A_1,A_2)$ with zero cross entries. The first 28 strategies are all cells $(r,c)$ of a four by seven grid in increasing order of $4c+r$, starting at zero. With brackets for indicators, set

$$(A_1)_{(r,c),(s,j)}=[r=s][c=j]-14{,}000{,}000([r=s]+[c=j]).$$

The remaining 52 strategies belong to $A_2$. Index the rows by $0,\ldots,4$ and the columns by $0,\ldots,16$. For column $c$, retain row $r$ when bit $2^r$ is set in mask $L_c$ in this list, in order.

$$ (7,13,13,13,14,14,21,21,22,22,25,25,26,26,26,27,28). $$

Order the 52 retained cells by $5c+r$. Define

$$L=10^6,\qquad M=17L\cdot10^8,\qquad q=(2,2,3,3,3),\qquad d=(25,30,-51,-1,-3).$$

Let $h$ be symmetric, with entries above the diagonal in lexicographic pair order $(0,1),(0,2),\ldots,(3,4)$ given by

$$(11,-66,-11,-11,-64,-4,5,274,47,-25).$$

Put $P_{rr}=0$ and $P_{rs}=L+5h_{rs}$ for distinct rows. Write $u_r=M(Lq_r-4d_r)/(17L)$. With brackets denoting indicators, the matrix is

$$(A_2)_{(r,c),(s,j)}=-M+u_r+u_s-M[r=s]-(M+P_{rs})[c=j].$$

The verifier constructs this matrix and the extension to all 85 cells, checks symmetry and verifies the restriction entry by entry.

The uniform shift $-M$ in $A_2$ subtracts a constant on its simplex and leaves within-block payoff differences unchanged. Every retained entry is strictly negative, as checked in code. For a distribution $x$ in the first block with row and column sums $R,C$, the objective satisfies

$$\|x\|^2-14{,}000{,}000(\|R\|^2+\|C\|^2)\le 1-14{,}000{,}000/4<0.$$

For normalized distributions $x,y$ in the respective blocks write their values as $-a,-b$, so $a,b>0$. A point $(t x,(1-t)y)$ has value

$$-at^2-b(1-t)^2=-\frac{ab}{a+b}-(a+b)\left(t-\frac{b}{a+b}\right)^2.$$

Neither endpoint can maximize locally, even if the absent distribution is chosen arbitrarily. In the interior the normalized distributions and the split vary continuously with the point. At a strict local maximum each normalized distribution must maximize strictly in its own block by varying it alone. The split must also equal $b/(a+b)$. Conversely, near a pair of strict maxima, changing either distribution strictly decreases its block value, with positive coefficient for every interior split. With both distributions fixed, any change from the optimal split strictly decreases the value. This proves a bijection.

### Tree supports in the first block

Let $T,D$ be the uniform row and column distributions. Up to a constant the first objective is

$$\|x\|^2-14{,}000{,}000(\|R-T\|^2+\|C-D\|^2).$$

At any local maximum the derivative toward the uniform distribution $y$ on all 28 cells is nonpositive. Thus $14{,}000{,}000(\|R-T\|^2+\|C-D\|^2)\le\|x\|^2-x^Ty\le1$. Every margin differs from its target by at most $1/2000$ and is positive.

Join rows to columns at positive cells. A cycle permits an alternating two-sided displacement preserving margins, with strictly positive quadratic coefficient. Thus the graph is acyclic. In a component with $i$ rows and $j$ columns the total masses agree, so $|i/4-j/7|\le11/2000<1/28$. This forces $7i=4j$, giving just one component. The tree has ten edges, leaving at least four columns of degree one. Each row has at most one such column since $2(1/7-1/2000)>1/4+1/2000$. Hence there is exactly one per row and the other three columns have degree two. Contracting those three gives a tree on the four rows.

There are 16 trees by enumeration of connected triples of row pairs. For each tree the four singleton and three pair masks are distinct, giving $7!$ placements. The verifier checks one representative with singletons first for each tree, using the face test below. All inactive payoffs are strictly lower. Every column permutation preserves the game, giving exactly $16\cdot7!=80{,}640$ maxima.

### Tree supports in the second block

For a distribution $x$ on the retained cells let $R,C$ be its row and column margins. Set $T_r=(Lq_r+4L/5-4d_r)/(17L)$, let $D$ be uniform on the columns and put $B_{(r,c),(s,j)}=P_{rs}[c=j]$. Both targets sum to one. Because $MT_r-u_r$ is constant, on the simplex we have

$$x^TA_2x=\text{constant}-M(\|R-T\|^2+\|C-D\|^2)-x^TBx.$$

For a comparison distribution $y$, place mass $1/17$ in each column at the following row, in column order.

$$(1,2,3,0,1,1,4,0,2,2,3,3,3,4,4,4,2).$$

In columns 0, 1, 2 and 6 keep $T_r-q_r/17$ at the indicated row $r$ and transfer the remainder to row 0. The verifier checks nonnegativity, containment in the retained cells and exact margins $T,D$ in units of $1/(17L)$.

At a local maximum the one-sided derivative toward $y$ is nonpositive. Since every entry of $B$ is between zero and $2L$, this gives

$$ M(\|R-T\|^2+\|C-D\|^2)\le x^TBy-x^TBx\le 2L. $$

Thus each margin differs from its target by at most $1/20000$. Each $T_r$ differs from $(5q_r+4)/85$ by at most another $1/20000$. All 22 vertices of the bipartite support graph occur. A cycle would admit a two-sided motion with alternating signs on its edges and both margins fixed. Each column on the cycle contributes $2P_{rs}>0$ to the quadratic coefficient of that motion, where $r,s$ are its two cycle rows. This contradicts local maximality.

For a connected component with row set $I$ and $b$ columns the masses on both sides are equal. Hence

$$\left|\sum_{r\in I}(5q_r+4)/85-b/17\right|\le 2\cdot22/20000<1/85.$$

The expression in absolute value is a multiple of $1/85$, so it vanishes. Reducing the numerator modulo five forces $5$ to divide $|I|$. Thus all rows are in one component and the graph is a tree with 21 edges.

At least 13 columns must be leaves, since only four edges are available beyond one per column. Row $r$ can have at most $q_r$ leaf columns, by the checked inequality

$$(q_r+1)(1/17-1/20000)>(5q_r+4)/85+2/20000.$$

As $\sum q_r=13$, each row attains its quota. The other four columns have degree two. Contract each to a pair of rows. These four distinct pairs form a tree on five rows. The routine `trees` enumerates every four-edge subset of the ten row pairs and tests reachability from row zero, finding 125 trees.

### Representative checks and the effect of deletions

For the second block use the full 85-cell game. For each row tree take $q_r$ singleton columns at each row $r$ in increasing row order, followed by its four pair columns. Every candidate support can be obtained from one of these representatives by permuting columns. The verifier checks invariance of the full matrix under each adjacent column swap. These swaps generate every permutation, so they transport the face form, stationary distribution and payoff comparisons together. No symmetry of the retained game is needed.

Both blocks use the same face test on their respective full grids. Denote the full payoff matrix of the block being tested by $B$ here. For a representative with support $S$ choose $b\in S$, and form $E$ with columns $e_i-e_b$ for $i\in S$ other than $b$. Writing $x=e_b+Ev$, stationarity is

$$Kv=E^TBe_b,\qquad K=-E^TBE.$$

Bareiss elimination updates the upper triangle and right side by two by two determinants divided by the preceding pivot, initially one. The bordered minor identity makes the pivots the leading minors. All divisions are checked for zero remainder and all pivots are positive. Thus $K$ is positive definite by Sylvester's criterion. Back substitution gives the integer vector $z=(\det K)x$. The code checks its sum, positivity exactly on the support, equal negative active entries of $Bz$ and absence of ties at inactive cells. Strict concavity on the face gives at most one stationary solution. A surviving higher payoff prevents even a local maximum by the inward derivative. If all surviving inactive payoffs are lower, every feasible direction leaving the face has strictly negative derivative. The direction test above now gives a strict local maximum. Thus for the second block the placement must retain every active cell and delete every higher-paying cell. The verifier records the higher-paying rows in a mask for each column.

### Counting placements

No singleton column has a higher-paying row. For each set of four labeled columns kept free for the pairs, form the tuple $C$ of the other thirteen masks in column order. With remaining quotas $v$, remove the last mask $z$ to obtain $C'$ and compute

$$F(C,v)=\sum_{r:\ 2^r\text{ set in }z,\ v_r>0}F(C',v-e_r),\qquad F((),v)=[v=0].$$

The last column receives exactly one row, so the summands are disjoint and exhaustive. Equal tuples of remaining masks and quotas give the same count. Caching these counts retains the labels because the recurrence processes exactly one specified position at a time. The routine `singleton_table` stores the result for $v=q$ under the 17-bit mask of the four free columns. All $\binom{17}{4}=2380$ entries are positive.

For each pair column of a representative, list the labeled columns whose masks contain the pair and avoid its higher-paying rows. For every choice of one column from each list, add the table entry for the union, using zero for missing keys. A collision produces fewer than four bits and contributes zero. Each assignment identifies the distinct tree edges and the singleton rows uniquely. Conversely the classification and payoff checks give one such assignment for every local maximum. Equal singletons introduce no factorial multiplier.

| Higher-paying cells on the full grid | Row trees | Candidate supports | Certified supports |
| ---: | ---: | ---: | ---: |
| 0 | 86 | 1,071,364,776 | 1,071,364,776 |
| 1 | 39 | 294,865,144 | 215,409,296 |
| Total | 125 | 1,366,229,920 | 1,286,774,072 |

The candidate support column counts all placements with the higher-payoff masks ignored. The verifier checks the tree split, both candidate subtotals and both certified subtotals. This establishes the exact count for the second block.

### Combined representatives

For each five-row tree, `example` matches the 17 source columns to distinct target columns, requiring inclusion of the active mask and avoidance of the higher-payoff mask. It tries the remaining source columns in order, skipping identical singleton copies, and backtracks if the suffix cannot be filled. The code checks that the result is a permutation and that restricting to the 52 cells preserves the total mass.

Write $z_1,z_2$ for the integer vectors of two representatives with unnormalized active payoffs $-u,-v$. Then $z=(vz_1,uz_2)$ has equal active payoffs $-uv$. After normalization this is the unique split derived above. The code computes $A(z_1,0)$ and $A(0,z_2)$ once per representative and combines them by linearity. For every one of the $16\cdot125$ pairs it checks positivity on 31 coordinates, equality of the active payoffs and all 49 strict inactive inequalities.

For completeness, strict curvature on the combined face also follows directly. Using normalized distributions $x,y$ and values $-a,-b$, write any tangent vector as $(p+\alpha x,q-\alpha y)$ with $p,q$ of sum zero on their respective supports. Stationarity cancels both cross terms, leaving $p^TA_1p+q^TA_2q-(a+b)\alpha^2$, strictly negative for any nonzero tangent vector. This gives uniqueness of the stationary solution on every combined support. The two supports are recovered by intersection with the blocks, so the exact count is

$$80{,}640\cdot1{,}286{,}774{,}072=103{,}765{,}461{,}166{,}080.$$

## Geometry for the upper bound

Now $A$ is arbitrary and symmetric. Write $Q(v)=v^TAv$. On the support face of a strict local maximum the first derivative in every tangent direction is zero and $Q$ is negative definite on that tangent space. Otherwise there is a flat or upward curving line. Strict concavity on the face precludes any other local maximum there, even on its boundary. Thus supports are unique and incomparable. For distinct maxima $x,y$ we also have $Q(y-x)>0$, since a quadratic with strict local maxima at both ends of a segment must curve upward.

Use the complements of supports as members of an antichain. A link at $P$ keeps members containing $P$ and removes $P$ from each. The points are still strict maxima on the simplex with the coordinates of $P$ fixed to zero. Taking subfamilies is always allowed. Restricting the available vertices for missing sets does not require any more coordinates to be fixed to zero.

### Ordering and separation

Call a family ordered if the points can be ordered so every nonempty positive combination of forward displacements has positive $Q$. This property passes to subfamilies and links since the same displacements are used. A singleton member makes the family ordered. Indeed, if there is another point, $Q$ on the sum-zero space has a positive direction and is negative definite on the codimension-one subspace tangent to that singleton's facet. Completing the square gives coordinates $Q=s^2-\|u\|^2$. Use a common origin and order by $s$. For every forward difference $s>\|u\|$, a condition preserved by positive combinations. Families of size at most one need no comparison.

Fix an interior point $y$ in the order, with missing set $S$. Every other point $x$ has positive total mass on $S$ by incomparability. Restrict $x-y$ to $S$ and divide by that mass to get a probability vector. The convex hull of the earlier vectors is disjoint from that of the later vectors. Otherwise subtract the earlier convex combination of the full normalized displacements from the later one. The result has positive $Q$ by the order, yet vanishes on $S$ and is tangent at $y$.

Strictly separate the two compact convex hulls, for example by the perpendicular bisector of a shortest segment joining them. Since the vectors have sum one, absorb the threshold into the linear functional. It is positive on earlier vectors and negative on later ones. Partition $S$ into $B,C$ by putting positive coefficients in $B$, negative coefficients in $C$ and assigning zeros arbitrarily. Both parts are nonempty. No earlier member contains $B$ and no later member contains $C$. At the first point take $B$ empty, $C=S$, and at the last take the reverse, using incomparability.

In particular singletons must be endpoints. Every link has at most two singleton members, so linking at one vertex shows the graph of pair members has maximum degree two. An interior pair has one vertex entering, absent from all earlier members, and one leaving, absent from all later members. If there is a singleton, reverse the order if necessary to put it first. The earliest edge of a hypothetical cycle is interior because a singleton precedes it and the rest of the cycle follows it. The other cycle edge at its leaving vertex would then occur later, a contradiction. Thus the pair graph is a forest in that case.

## Counting by weight

Put $N=80$. At depth $p=|P|$ assign each residual member of size $s$ the integer weight

$$W(p,s)=\frac{N!\,s!}{(p+s)!},\qquad 1\le s<N-p.$$

Initially every member has weight $N!$. For $s\ge2$ the identity $sW(p+1,s-1)=W(p,s)$ counts its weight by summing over all its vertex links.

The tables count members of size at least two on $m$ available vertices. For a fixed pair count $e$ we bound their total weight. The ordered table returns all such bounds indexed by $e$, and the general table returns their maximum, using the reduced weights at depths 37 through 39 defined below. Only realizable cases need to be covered. For $m<2$ or $p\ge N-2$ the weight is zero. Otherwise we include $eW(p,2)$ directly. All recursive links increase $p$ and decrease $m$.

### The ordered table and first and last occurrences

In `ordered(p,m,b)` we have an order as above and $b$ singleton witnesses on separate vertices outside the $m$ available ones. The witnesses participate in the order but are uncounted. The pair graph has at most $m$ edges, or $m-1$ with a witness. At most $2-b$ pairs occupy endpoints. Select $h=\max(0,e+b-2)$ interior pairs.

Start with the $k=m-h$ vertices that do not enter at a selected pair. Process selected pairs in order, replacing the leaving vertex by the entering one. No vertex enters twice or leaves twice, and if it does both it enters first. Thus every replacement is possible. Every member of size at least three is contained in the current set of $k$ vertices at its position. It cannot contain a future entering vertex or a past leaving vertex. Its size is at most $L=\min(k,N-p-1)$.

For each $r$-subset record its first and its last occurrence as a subset of a member in the order. For $r\ge2$ the number of distinct subsets that can occur within larger members is bounded by

$$D_r=\binom{k}{r}+h\binom{k-1}{r-1}.$$

The first term counts the initial possibilities, and each exchange adds only subsets containing its entering vertex. This bounds both first and last occurrences available to larger members. For $r=1$ use $D_1=m-h=k$, since the selected pairs already use $h$ distinct first occurrences and $h$ distinct last occurrences.

Consider a member of size $s\ge3$ with partition $B,C$ from separation. All its $r$-subsets containing $B$ occur for the first time here. All containing $C$ occur for the last time here. If $a=\min(|B|,|C|)$ this accounts for

$$U(s,a,r)=\binom{s-a}{r-a}+\binom{a}{r-(s-a)}$$

occurrences, with out-of-range coefficients zero. First and last are counted separately even if they coincide.

For $1\le r\le\lfloor L/2\rfloor$ the program constructs nonnegative integer prices $t_r$. It explicitly checks, for every $3\le s\le L$ and $0\le a\le\lfloor s/2\rfloor$,

$$\sum_r t_r U(s,a,r)\ge 2W(p,s).$$

Descending in $r$, it covers any remaining deficits for sizes $2r$ and $2r+1$ by ceiling division. The check at each step compares the current price times the occurrence count to the remaining deficit. Later increases and smaller-index prices only add coverage. Since each kind of occurrence is used at most once per subset, the total beyond pairs is at most $\sum_r D_rt_r$. The two occurrence types cancel the factor two in the checked inequalities. This pays the full weight of each member even if only one of its vertices entered at an exchange.

### Charging the first and last large members

Call members of size at least three large. The first large member can use the full first-occurrence count for every subset size. The last large member can likewise use the full last-occurrence count. For $r\ge2$ we can simply record occurrences among large members only. The original first and last claims remain valid, and an entire large member occurs only once by incomparability.

For $r=1$ the budget is only $k$, so we need a separate argument. Give each of the $k$ initial vertices its own slot, and let the entering vertex inherit the slot of the leaving vertex at each selected exchange. Use first and last occurrences of slots among large members. A vertex claimed as first by separation cannot have entered at a preceding selected pair, since that pair would already contain it. Thus it is the original occupant of its slot, and this is the first large member using that slot. Reversing the exchanges proves the last claim. At the first large member all its slots are new, even if some have already changed occupants. At the last large member all its slots are used for the last time.

For the first large member of size $s$, this gives at least $U(s,0,r)$ charges for each $r$, including the last occurrence of the whole set when $r=s$. Reverse first and last at the other end. In doubled weight units the surplus at each end is therefore at least

$$E=\min_{3\le s\le L}\left(\sum_r t_r U(s,0,r)-2W(p,s)\right)\ge0.$$

With at least two large members the surplus is at least $2E$, so their total weight is at most $\sum_r D_rt_r-E$. With at most one, use $W(p,3)$ because $W(p,s)$ is nonincreasing in $s$. We refine the multiple-member case below. When $L<3$ the contribution from large members is zero.

### Extra pair occurrences lost at exchanges

There is further slack in $D_2$ when there are at least two large members. Call a first occurrence charged if it is one of the required first occurrences in the calculation above. At the first large member charge every pair as first. At interior large members charge the pairs containing $B$ as first and those containing $C$ as last. At the last large member charge every pair as last. Whole-set charges at the opposite end have size at least three and do not affect this argument.

Consider the list of possible pairs formed initially and newly created at each exchange. These pairs are distinct because each entering vertex is new to the current sets. At least $\lceil h/2\rceil$ of the $D_2$ possible pairs have no charged first occurrence. To see this, account for the $h$ exchanges as follows.

* Before the first large member, each exchange destroys $k-1$ possible pairs containing its leaving vertex. They never occur in a large member. These destroyed groups are disjoint.
* For each subsequent exchange, follow its entering vertex $v$. If $v$ occurs in no large member, take one of the $k-1$ new pairs created at that exchange. These choices are distinct and could not have been destroyed before the first large member.
* Group the remaining exchanges by the first large member using their entering vertex. For a group of $d$ vertices at a member of size $s$, all $d(s-1)-\binom d2$ pairs meeting those vertices occur here for the first time among large members. At an interior member none of these vertices can by itself be $B$, since it already occurred at its exchange. If $|B|=1$, at most $d$ of these pairs are charged, and $d\le s-1$. This leaves at least $d(s-2)-\binom d2\ge d/2$ uncharged. If $|B|\ge2$, at most one pair is charged. This also leaves at least $d/2$ since $s\ge3$ and $d\le s$. At the last large member none is charged as first.

The last groups concern pairs that occur, disjoint from the unused pairs in the first two cases. Different groups count different first occurrences. This proves the claimed saving. Reversing the order saves as many last occurrences. Together the two savings reduce the bound in ordinary weight units by $\lceil h/2\rceil t_2$ with $t_2=0$ when absent. The final bound beyond pairs for $L\ge3$ is

$$\max\left(W(p,3),\ \sum_r D_rt_r-E-\lceil h/2\rceil t_2\right).$$

The routine `occurrences` caches this bound by depth, vertex count and exchange count. The ordered table also applies a vertex bound. At a vertex of pair degree $g$, the link of larger members avoids the $g$ neighbors. The incident pairs supply $g$ singleton witnesses. The order passes down even if $g=0$, so the score is the maximum entry of `ordered(p+1,m-1-g,g)`. Sum these scores by the degree calculation below, using this vertex bound alone at $p<33$ and the smaller of the vertex and occurrence bounds at $p\ge33$. This saves work at shallow depths.

### Retaining forbidden edges across several links

The routine `general(p,f)` counts weight on all $m=N-p$ remaining vertices. Besides the graph $G$ of actual pairs, keep a simple graph $F$ of $f$ forbidden pairs. It has two properties.

1. No current member contains an edge of $F$.
2. The link at either endpoint of each edge of $F$ is ordered.

Initially $F$ is empty. We discard it outside depths 37 through 41, which only weakens the requirements. The graphs are disjoint, so $e=|G|\le\min(m,\binom m2-f)$. For $m=3$ only pairs can contribute. Otherwise, for each vertex $v$ let $g,j$ be its degrees in $G,F$, respectively. To bound the contribution from larger members take their link at $v$.

* If $g>0$, the incident pairs become singleton witnesses. If $g=0$ and $j>0$, the second property of $F$ supplies the order. In both cases the larger members in this link avoid all $g+j$ neighbors by incomparability or the first property. Use the maximum of `ordered(p+1,m-1-g-j,g)` after the adjustment below. No forbidden edges need to be passed to this ordered calculation.
* If $g=j=0$, use the general child bound, called `free` in the code. All edges of $G\cup F$ survive the link. The old prohibitions still hold and incomparability forbids every actual pair in a larger member. Each endpoint of an edge of $G$ had an ordered link because that link included a singleton. For an endpoint of an edge of $F$ we already had an ordered link. Linking there and at $v$ commutes, and an order passes to subfamilies and links. This proves the second property for the whole union.

At depths 36, 37 and 38 pass just $G$ to the free child. At other depths pass the union $F\cup G$. Forgetting edges preserves both required properties. This gives at most $1,1,1,2,3$ layers of maximum degree two at depths 37 through 41 respectively. With $d_p$ the indicated number of layers and zero elsewhere, the forbidden degree satisfies $0\le j\le J=\min(f,2d_p)$. The code uses width $J+1$.

### Transferring weight between two orders of linking

The table of rates has $(A_{36},B_{36})=(12,0)$, $(A_{37},B_{37})=(25,0)$ and $(A_{38},B_{38})=(6,25)$, with both entries zero elsewhere. These letters denote integer numerators in this section.

The target of the general table counts pairs in full. For a member of size $s\ge3$, sum the ordinary vertex contributions $W(p+1,s-1)$, discounting each contribution whose vertex has $j>0$ by the fraction

$$\frac{A_{p-1}+[s=3]B_{p-1}}{60}.$$

The target is integral. For each nonzero rate at $p$ the verifier checks divisibility by 60 of every relevant $W(p+2,t)$ with $t\ge2$. The ordered table always uses ordinary weights. If the whole family is ordered, bounding its ordinary weight suffices.

Consider a vertex $i$ with $g+j>0$ at depth $p$. Let $x$ be the ordinary weight of its ordered child excluding singleton witnesses, with $k$ pairs of weight $Z=W(p+1,2)$ each. Its contribution to the current target requires subtracting

$$[j>0](A_{p-1}x+B_{p-1}kZ)/60.$$

At free vertices, those with $g=j=0$, the general child bounds its own target. This may be less than the ordinary weight needed. We compensate by adding weight at the ordered children as follows.

Fix a member $S$ of size $s\ge4$. Taking the link first at a free $v\in S$ and then at $i\in S$ incurs a discount only when $A_p+B_p>0$ and $i$ is incident to the new forbidden graph, exactly the current $G$. Thus $g_i>0$. We charge that discount to the link taken first at $i$. If $l$ vertices of $S$ are free, the required addition there for this member is

$$\frac{A_p+[s=4]B_p}{60}\ l W(p+2,s-2)
=\frac{A_p+[s=4]B_p}{60}\ \frac{l}{s-1}W(p+1,s-1).$$

A current triple becomes a child pair and needs no compensation. This accounts once for every discount incurred by a free child, independently of the incoming subtraction at the current depth. It proves the recursion by backward induction as long as we cover these additions.

The default estimate is $l/(s-1)\le1$. We can improve it when there is an integer $L\in\{0,1,2,3\}$ such that every large member of the ordered child contains at most $L$ free vertices. For $L=3$ we will also show that at most two triples in this child consist entirely of free vertices. Write $L=4$ for the default estimate, with no restriction on the number of free vertices.

### Paying for the extra discount on triples

Only triples in the ordered child can need the $B_p$ term. In that child there are $m'=N-p-1-g-j$ available vertices, $g$ singleton witnesses and $k$ pairs. Select $\max(0,k+g-2)$ interior pairs as in the exchange argument. There are

$$K=m'-\max(0,k+g-2)$$

slots. There can be at most $\max(0,2K-4)$ triples. Indeed if $K<3$ no large member fits. Otherwise first and last slot occurrences among large members have total budget $2K$. With two or more large members, the first and last together use at least six occurrences. Every triple strictly between them uses at least one more, because one side of its nonempty separation partition has size one. Allowing both ends to be triples gives $2K-6+2$. With at most one large member the bound also holds.

Consequently the triple weight is at most

$$T=\min\big(x-kZ,\max(0,2K-4)W(p+1,3)\big).$$

Write $X=x-kZ$ and $P=\min(T,2W(p+1,3))$. For $g>0$ the code uses the following numerator $J_L$ for the addition, with denominator $720=12\cdot60$.

$$
\begin{aligned}
J_0&=0,\\
J_1&=4(A_p+B_p)T+3A_p(X-T),\\
J_2&=2J_1,\\
J_3&=A_p(9X+3P)+B_p(8T+4P),\\
J_4&=12(A_pX+B_pT).
\end{aligned}
$$

For $L=0$ no addition is needed. For $L=1,2$, the free fraction is at most $L/3$ on triples and $L/4$ on larger members. Substituting $T$ for the actual triple weight can only increase the result since $4(A_p+B_p)\ge3A_p$. For $L=3$, the free fraction is at most $3/4$ on members of size at least four, and at most $2/3$ on triples unless all their vertices are free. The weight of the all-free triples is at most $P$ by the two-triple argument below. Thus the $A_p$ part can use $3/4$ on all of $X$ and add $1/4$ on $P$. The $B_p$ part uses $2/3$ on $T$ and adds $1/3$ on $P$. The last line uses only the default estimate.

The function `adjusted` returns

$$R_{gj}(k,L)=x-\left\lfloor\frac{[j>0](A_{p-1}x+B_{p-1}kZ)}{60}\right\rfloor
+\left\lceil\frac{[g>0]J_L}{720}\right\rceil.$$

At fixed indices this score is nondecreasing in integer $x$. Increasing $x$ by one raises the subtracted floor by at most one, and the bonus cannot decrease because $T$, $P$ and $X-T$ are nondecreasing. Thus we may substitute the ordered upper entry for $x$. Write $R_{gj}(k)$ for the default with $L=4$. An ordered link with $g=j=0$ can always be charged its ordinary weight since neither adjustment is needed there.

### Allocating vertex degrees

Write $B_{gj}$ for `free` if $g=j=0$ and for $\max_k R_{gj}(k)$ otherwise in the general calculation. In the ordered calculation use the original child scores. The degree calculation applies both here and in the ordered recursion with $f=J=0$.

If $u$ vertices have actual degree two then the numbers of vertices of degrees zero, one and two are $m-2e+u$, $2e-2u$ and $u$. We have $\max(0,2e-m)\le u\le e$. A nonempty forest has at least two leaves, reducing the upper endpoint to $e-1$. The same reduction applies to any simple graph with one or two edges.

For integers $r,d$ with $d>0$ put $H_g=\max_j(dB_{gj}-rj)$ over the allowed range $0\le j\le J$. Since the forbidden degrees sum to $2f$, the weight beyond pairs is bounded by

$$\left\lfloor\frac{(m-2e)H_0+2eH_1+u(H_0-2H_1+H_2)+2fr}{d}\right\rfloor.$$

Take the larger endpoint value in $u$. For $f>0$ the function `allocation` tries the three slopes $(B_{gJ}-B_{g0})/J$ for $r/d$ and takes the smallest bound. When $f=0$, only $j=0$ is possible and no slope is needed. Each choice is valid separately. The ordered table uses $f=0$ and the same degree calculation.

## A sign restriction on triples

The additional bound in `sharp` is used at depths 36 through 41 with $m=N-p$ and $e\ge3$. We work in the current simplex after linking, so a pair or triple means a residual missing set. Call vertices incident to the pair graph $G$ nonisolates. Only the counted members are needed here.

A pair member gives a negative definite tangent space of codimension two in the sum-zero space $V$. Thus $Q$ has at most two positive eigenvalues there. With at most one positive eigenvalue the family is ordered. Indeed, if there are two or more points, diagonalize to $s^2-\|u\|^2$ with possible extra null coordinates and order by $s$ as before. The routine includes the ordered bound for this case.

Suppose there are two positive eigenvalues. The negative space already has dimension at least $\dim V-2$, so the form on $V$ is nonsingular. The quadratic objective on the affine hull has a unique stationary point $o$, which can lie outside the simplex.

### Dual coordinates

Let $D$ be the symmetric bilinear form on $V$ with $D(v,v)=Q(v)$. For each coordinate functional $v\mapsto v_i$ on $V$, let $n_i$ be its representative under $D$, so $D(n_i,v)=v_i$. Put $B_{ij}=D(n_i,n_j)$. For any missing set $S$ of a maximum, the face tangent space $K=\{v\in V:v_S=0\}$ is negative definite. Its orthogonal complement is spanned by the $n_i$ for $i\in S$. These are independent because $S$ is proper and its coordinate functionals on $V$ are independent. Thus $B_{SS}$ is nonsingular, with two positive eigenvalues and $|S|-2$ negative ones.

In particular, $B_{ii}>0$ at every nonisolate. Rescale every coordinate with $B_{ii}>0$ by dividing its functional and its affine coordinate by $\sqrt{B_{ii}}$. Rescale the representatives accordingly and henceforth use $B$ for their new Gram matrix. This makes every positive diagonal entry one. Write $q_i$ for the correspondingly scaled coordinate of $o$. This normalization is only in the proof.

At a maximum $x$ missing $S$, stationarity along the face and the nonpositive inward derivatives give

$$o-x=\sum_{i\in S}\lambda_i n_i,\qquad \lambda_i\ge0,\qquad q_S=B_{SS}\lambda.$$

Indeed the derivative on $v$ is $2D(x-o,v)$. It vanishes on $K$, and one may increase each missing coordinate separately at the expense of a positive coordinate. For a pair $ij$, $B_{SS}$ is positive definite with unit diagonal. Hence $q_i+q_j=(1+B_{ij})(\lambda_i+\lambda_j)>0$. Both multipliers cannot vanish, since then an inward direction in $K^\perp$ increasing one missing coordinate with the other fixed would have zero derivative and positive curvature.

Whenever $B_{ii}>0$, the restriction to $v_i=0$ has exactly one positive eigenvalue, by splitting off $n_i$. Fix a corresponding order of the whole vertex link at $i$. Call a triple exceptional if at some such vertex it occupies an endpoint in that order. A degree-two vertex has both endpoints occupied by singleton witnesses. A degree-one vertex can account for at most one exceptional triple. An isolate with positive diagonal can account for at most two.

### Nonexceptional triples

**Claim.** If a nonexceptional triple $S=\{i,j,k\}$ contains two nonisolates $i,j$, then $q_i+q_j<0$.

Write $C=(B_{SS})^{-1}$. This matrix represents $Q$ on $K^\perp$ in the scaled coordinates on $S$. Indeed a prescribed coordinate vector $y$ lifts to the linear combination of representatives with coefficients $Cy$. Projecting a displacement onto $K^\perp$ preserves these coordinates and can only increase $Q$ because $K$ is negative definite.

In the vertex link at $i$, the point missing $S$ is interior in the order. Take displacements from it to an earlier and a later point. They have positive $Q$ and lie in opposite components of $Q>0$ on $v_i=0$. Their projections still do, since continuously shrinking the $K$ component keeps $Q$ positive and $v_i=0$. Their $(j,k)$ coordinates are nonnegative. The two by two restriction of $C$ to these coordinates therefore has

$$C_{jj},C_{kk}>0,\qquad C_{jk}<-\sqrt{C_{jj}C_{kk}}.$$

To see this, the two projected rays in the nonnegative quadrant are distinct and lie in opposite positive cones of a form with one positive and one negative eigenvalue. In increasing angular order call their vectors $u,v$. The first coordinate axis is a positive multiple of $u$ minus a nonnegative multiple of $v$, and the second is a positive multiple of $v$ minus a nonnegative multiple of $u$. They too are in opposite cones by convexity. Their bilinear product is negative, and the negative determinant gives the strict inequality.

The link at $j$ similarly gives $C_{ii}>0$ and $C_{ik}<-\sqrt{C_{ii}C_{kk}}$. Inverting by cofactors gives

$$B_{ij}=\frac{C_{ik}C_{jk}-C_{ij}C_{kk}}{\det C}<0.$$

In fact $\det C<0$. If $B_{kk}>0$, the link at $k$ gives $C_{ij}<0$. Otherwise $B_{kk}=(C_{ii}C_{jj}-C_{ij}^2)/\det C\le0$, so $C_{ij}\le\sqrt{C_{ii}C_{jj}}$. Either way the numerator is positive. Also $1-B_{ij}^2=C_{kk}/\det C<0$, so $B_{ij}<-1$.

Finally, adding the two cofactor identities for $C_{ik},C_{jk}$ gives

$$(C_{ik}+C_{jk})\det B_{SS}=(B_{ij}-1)(B_{ik}+B_{jk}).$$

The left side is positive, so $B_{ik}+B_{jk}<0$. Thus every coefficient in the sum of rows $i,j$ of $B_{SS}$ is strictly negative. The multipliers cannot all vanish since an inward lift along the $i$ axis has positive curvature $C_{ii}$. This proves the claim, allowing individual zero multipliers.

### From signs to incidence counts

Let $a,b,c$ count vertices of degree one, two and zero in $G$. The routine `sharp` enumerates $b$ as in the degree calculation, with $a=2(e-b)$ and $c=m-a-b$.

First suppose $a>0$. Among nonisolates, let $h$ have $q_i<0$ and let $P=a+b-h$ have $q_i\ge0$. Every edge has a positive sum, so the latter vertices meet every edge. Their total degree is at most $\min(2P,P+b)$, which must therefore be at least $e$.

Rank the negatives by decreasing absolute value and the nonnegatives by decreasing value. Break ties arbitrarily. Use $d=\min(a,h)$ as an upper bound on the number of negative leaves. At least $h-d$ negatives have degree two, so at most $H=b-(h-d)$ nonnegatives have degree two. These two bounds let us use a single pair of rank lists for each $h$.

For the first $l$ negatives, the sum of degrees is at least $E_l=l+\max(0,l-d)$. Each neighbor must have value strictly above the absolute value of negative number $l$. If $l>d$, some negative in this prefix has two distinct neighbors. Each neighbor serves at most two edges, and only $H$ of the possible neighbors can serve a second edge. Consequently at least

$$n_l=\max\left(1+[l>d],\left\lceil E_l/2\right\rceil,E_l-H\right)$$

nonnegatives exceed this threshold. These lower bounds are nondecreasing, so checking $n_h\le P$ suffices when $h>0$.

By the claim, in nonexceptional triples the possible partners of negative number $l$ are limited to the other negatives, the last $P-n_l$ nonnegatives and the isolates. Nonnegative number $r$ can use only negatives with $n_l<r$ and the isolates. The code forms these respective bounds on partner counts,

$$h-1+P-n_l+c,\qquad |\{l:n_l<r\}|+c.$$

For each nonisolate, the triples through it give edges in a forest in its link because it has a singleton witness. Restricting to nonexceptional triples preserves the forest. With at most $z$ partners this gives at most $\max(0,z-1)$ edges. The routine `leaf_caps` thus gives the caps $r_v=\max(0,z-1)$ on nonexceptional triple counts in each of the two rank lists.

### Separate incidence limits when there are no leaves

Suppose $a=0$. The $e$ nonisolates all have degree two and form disjoint cycles. Put $c=m-e$. With the same ranks as above, the $h$ negatives have $2h$ edges to $P=e-h$ nonnegatives. Hence $h\le\lfloor e/2\rfloor$.

Let $D_l$ be the number of distinct neighbors of the first $l$ negatives in $G$. We have $D_l\ge l$. If $D_l=l$, their $2l$ edges exhaust both degrees of every one of these neighbors. Call this equality a saturation at $l$. The following restrictions suffice.

* There is no saturation at 1 because the two neighbors must be distinct.
* After a saturation at $l<h$, the next negative needs two fresh neighbors. Thus $D_{l+1}\ge l+2$, excluding consecutive saturations.
* There is no saturation at $P-1$. That would leave just one nonnegative outside the saturated neighbors. Any remaining negative needs two distinct neighbors, and if there are no remaining negatives the lone nonnegative has no possible neighbors.

For the actual saturation pattern set $n_l=l$ at saturated prefixes and $n_l=l+1$ elsewhere. Then $D_l\ge n_l$, and every one of those $D_l$ neighbors has value greater than the absolute value of negative number $l$. If $h=P$, the final prefix must saturate since $D_h\le P$. These conditions allow extra patterns, which can only increase the upper bound.

Apply the partner count and forest argument separately at each nonisolate. The resulting caps on nonexceptional triple counts are

$$r_l=m-2-n_l\quad\text{for negative rank }l,\qquad
r'_u=\max(0,c-1+|\{l:n_l<u\}|)\quad\text{for nonnegative rank }u.$$

Indeed the negative has at most $m-1-n_l$ partners. The nonnegative has at most $c+|\{l:n_l<u\}|$.

### Pricing the individual limits with and without leaves

For a nonisolate $i$ write $r=r_i$ for its cap, $u$ for the actual number of nonexceptional triples there, and $k$ for the total number of triples there. We have $0\le u\le\min(k,r)$. Write $D$ for the number of isolates with positive diagonal. Then

$$\sum_{i\text{ nonisolated}}(k_i-u_i)\le 3a+4D.$$

Indeed each leaf can account for one exceptional triple contributing at most three incidences. Each positive-diagonal isolate accounts for at most two, each with at most two nonisolated vertices. Degree-two vertices cannot have exceptional triples at their own endpoints.

The following use of the partner count sharpens the transfer. In the ordered link at $i$ let $Y$ consist of the allowed partners from the sign calculation, intersected with the available vertices. It contains every free vertex, since all isolates were allowed. We have $|Y|\le r+1$ even when the partner count is zero. All $u$ pairs from nonexceptional triples have both endpoints in $Y$. At most $2-g$ of these pairs occupy order endpoints because of the singleton witnesses. Select $\max(0,u+g-2)$ of the interior ones for exchanges, ignoring the other pairs for this argument.

Every selected exchange replaces one vertex of $Y$ by another. The initial set excludes each distinct entering vertex, so at every position the current set contains at most $r+1-\max(0,u+g-2)$ vertices of $Y$. Every large member in the link fits inside that current set. Use

$$L=\min(4,c,r+1-u+2-g).$$

The limit $c$ holds because every free vertex is an isolate. If $L<4$ and $L<c$, at most $L$ vertices of $Y$ are present in the current set at any time. This remains true for $u=0,g=1$, when the formula allows one extra vertex. In particular this limits the number of free vertices in each large member.

For $L=3$ with $c=3$, only one all-free triple is possible by uniqueness of supports. For $L=3$ with $c>3$, consider just the triples consisting entirely of free vertices. At most three slots of $Y$ are available, with a new occupant inheriting the departing occupant's slot at each selected exchange. The first such triple uses all three slots, and so does the last. If there were a third triple between them, one side of its separation partition would be a singleton. For a first occurrence this vertex could not have entered at a previous selected exchange, since the exchange pair itself contains it. It would therefore be the original occupant of a slot already used in the first triple, a contradiction. A last occurrence is impossible by the reverse argument. Thus at most two such triples occur. The exchanges used here and those bounding $T$ need not coincide.

Put $Z=W(p+1,2)$. Choose $t=Z$ for $a=0$ and $t=\lfloor3Z/4\rfloor$ otherwise. Use $w=0$ for $f=0$. For $f>0$ try $w=\lfloor iZ/20\rfloor$. At depths 37 through 39 try $i=4(A_{p-1}+B_{p-1})+d$ for $d$ in the order $10,6,14,2,-2,-6,-10,-14,18,22$. Elsewhere use $11,12,10$. Any one choice works independently.

For $g=1,2$ the function `ranked` computes

$$V_g(r)=\max_{j,k,u}\left(R_{gj}(k,L)+wj-t(k-u)\right)$$

over $0\le j\le J$, available child indices $k$ and $0\le u\le\min(k,r)$, with $L$ as above. For each slot limit from one through four, capped further by $c$, it first maximizes over $j$ at each $k$. A backward sweep replaces the entry at $u$ by the larger of itself and the next entry minus $t$. This gives the maximum over $k\ge u$ with penalty $t(k-u)$. Finally it maximizes over $u\le r$ using the table for the required $L$. Outside transfer depths all four tables agree.

With no leaves, `cycle_charge` maximizes $\sum_v V_2(r_v)$ by a short recurrence for each $h$. First use the formal baseline $n_l=l+1$ at every rank, even where the last rank must saturate. The negative cap is then $m-3-l$ and the nonnegative cap at rank $u$ is $\max(0,c-1+\min(h,\max(0,u-2)))$. A saturation at $l$ raises the negative cap by one. It changes the count $|\{l:n_l<u\}|$ only for $u=l+1$, if that rank exists, giving new cap $\max(0,c-1+l)$. Thus the two changes in $V_2$ give an additive gain $g_l$, with no overlap between different indices.

Let $A_l$ be the best total gain through rank $l$, starting with $A_{-1}=A_0=0$. Skipping $l$ gives $A_{l-1}$, while taking it gives $A_{l-2}+g_l$ because consecutive saturations are forbidden. Exclude the second option at $1$ and $P-1$ and the first option at $l=P$. The variables `prev,curr` store consecutive optima. Maximizing the baseline plus the final gain over $h$ covers all cycle cases.

With leaves, concatenate the two lists from `leaf_caps` for each feasible $h$. Start with the sum of $V_2$ over this list and add the $a$ largest differences $V_1(r)-V_2(r)$, even when some are negative. This maximizes the sum over all assignments of leaves to ranks and allows every actual assignment. The parameter $d$ used to bound the ranks was only an upper bound, so the choice of leaves need not realize it. Maximize over $h$. Call the resulting nonisolate bound $H$.

An isolate with $j>0$ has an ordered link by inheritance. An isolate with positive diagonal also has an ordered link, even when $j=0$. For these use the ordered score plus $4t$ to cover possible exceptions. All other isolates have $j=0$ and can use the unrestricted score. Thus a common isolate bound is

$$I=\max\left(\mathrm{free},\max_{0\le j\le J}\left(4t+wj+\max_k R_{0j}(k)\right)\right).$$

On summing, the forbidden degrees contributed $2fw$. The exception penalties at nonisolates are at most $t(3a+4D)$, and the $D$ positive-diagonal isolates already supplied $4tD$. Hence the bound beyond pairs is

$$H+3at+cI-2fw.$$

For each degree count take the minimum of the price bounds from `charge_at` and the coarse bound below. The code may stop trying prices once the value including pairs is at most the running maximum, since further minimization cannot change that maximum. Add the pair weight, maximize over degree counts and include the ordered case with at most one positive eigenvalue. The initial running maximum in `sharp` includes the best bound already obtained for earlier pair counts in `general`. Including this value cannot change the final maximum. The routine `sharp` can skip a degree count if the sum of pair weight and $a\max_j B_{1j}+b\max_j B_{2j}+c\max_j B_{0j}$ is already covered by its running maximum. This coarse bound allows every vertex its best forbidden degree independently.

Finally `general` takes the smaller of the original degree bound and this refinement for each eligible pair count, then the maximum over pair counts. It skips the refinement when the original bound is already covered by an earlier count. All calls to child links increase depth, and the same-depth ordered case uses only the separate ordered recursion.

## Root calculation

A maximum of full support is the only maximum by strict concavity. Otherwise remove the $b$ singleton members and their vertices. Incomparability ensures that all other members avoid those vertices. Use `general(0)` when $b=0$ and the maximum of `ordered(0,80-b,b)` with the retained witnesses when $b=1,2$. Divide by $80!$, round down and add $b$.

| Singletons | Bound including singletons |
| --- | ---: |
| 0 | 8,580,478,690,275,806,905,617 |
| 1 | 3,318,478,373,590,157,531,125 |
| 2 | 1,935,244,095,408,975,614,356 |

Before rounding the zero-singleton value is $30955884221810560836421151528221433/3607710634710$. These cases exhaust all possibilities. Strict curvature on the face and nonpositive inward derivatives suffice for the upper argument. No strict inequality at unused coordinates is assumed.

## Credits

This calculation adapts the supplied order-76 proof and verifier, including the mass split, the exchange argument and the upper recursion. It moves the three transfers and the sign and forbidden-edge calculations two levels deeper. The blocks use the complete grid of #53 and #957 and the perturbed five-row grid, comparison point and placement count of #987. Here we shift all entries of the second block, test the full tangent spaces and explicitly match an accepted placement for every tree before checking the combined payoffs. The order-48 restricted grid in #983 and the order-72 upper proof in #1018 are predecessors of the order-76 work. Neighboring results include [#1021](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1021), #1020, #1019, #1017 and #1016.

The upper argument builds on the order-69 proof and verifier [#1013](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1013). Related finite results include order 68 [#1012](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1012), order 67 [#1011](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1011) and order 66 [#1010](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1010). The upper calculation adapts the order-67 proof and code for the three transfers and the slot argument. Related calculations include order 65 [#1008](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1008), order 64 [#1007](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1007), order 63 [#1006](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1006) and the order-61 proof and verifier [#1002](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1002). Related finite certificates include order 62 [#1005](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1005), order 60 [#1001](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1001), order 59 [#1000](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1000), order 58 [#999](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/999), order 57 [#998](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/998) and order 56 [#995](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/995).

The proof and verifier also draw on the order-53 certificate [#990](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/990), the order-51 work [#988](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/988) and the order-50 certificate [#986](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/986). The two-link adjustment builds on order 54 [#993](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/993) and order 55 [#994](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/994). The order-52 certificate [#987](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/987) addresses order 52. The order-49 certificate [#985](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/985) uses five rows and payoff adjustments. Earlier finite certificates include order 47 [#982](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/982) and order 46 [#981](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/981).

The grid construction follows [jaykobdetar #53](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/53). The margin estimate, tree classification, face checks and ordered exchange use [#957](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/957). The separation, subset prices and joint degree method build on [#958](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/958) and [#960](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/960). The incomplete grids use [#962](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/962) and [#964](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/964). The sign restriction comes from [#963](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/963), the first and last large member calculation from [#967](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/967) and the degree split from [#968](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/968).

The proof and verifier adapt the order 38 certificate [#970](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/970), the row reward and exchange savings of [#969](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/969), and the cycle profiles of [#972](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/972). The order-40 proof and verifier [#973](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/973) are a basis of the upper bound, including inherited orders, accumulated forbidden edges and leaf assignments by rank. Order 41 is treated in [#974](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/974). The order-42 certificate is [#975](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/975). The order-44 proof and verifier appear in [#978](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/978). Neighboring orders 43 and 45 appear in [#977](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/977) and [#980](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/980).

The proof builds on the grid and joint degree work in [#954](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/954) and [#953](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/953), the singleton forest argument in [#919](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/919), and the earlier link bounds in [#914](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/914). The finite series includes #879 for geometric exclusions, #881 for forbidden pairs, #883 for surviving edges, #888 for degree allocation and refinements in #889, #891, #893, #896, #899, #903, #905, #907, #909 and #911. Other finite constructions include #183, #272, #684 and #932. Related growth work includes [#996](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/996), #350, #380, #420, #445, #462, #483, #572, #592, #605, #613, #627, #637, #693, #736 and [#952](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/952).

## Replay and cross-checks

Run `python -I run.py` with Python 3.12. Only standard library functions and exact integer arithmetic are used. The only line of stdout is

    {"interval": ["103765461166080", "8580478690275806905617"]}

A separate placement recurrence processed the 17 labeled columns in order, tracking the five remaining singleton quotas and the four unplaced tree edges. It reproduced both certified subtotals. Direct Bareiss elimination on the full 30-dimensional tangent space of each of the 2,000 combined representatives reproduced the normalized split solutions and strict payoff inequalities. A second upper calculation checked the price constraints for every partition size, maximized directly over forbidden degree and total triple count for each fixed nonexceptional count, and advanced through cycle prefixes by tracking the preceding neighbor bound. It reproduced the unrounded root value and all three integer cases.

The offline replay in `lts-biology-run:ba0c7bb96b07` with one CPU, a read-only filesystem and only `run.py` mounted took 5.61 seconds including startup. All 60 stdout bytes matched `claim.json`. A separate instrumented run under the same limits on Python 3.12.16 measured 0.72 CPU seconds and 19,904 KiB peak process RSS through the lower calculation, and 4.14 CPU seconds and 47,180 KiB peak RSS through both calculations. Both `-O` and `-OO` exited with status 1 and empty stdout.
