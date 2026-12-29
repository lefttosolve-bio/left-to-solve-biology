# Bounds for 41 strategies

For the [maximum ESS problem](https://lefttosolve.com/biology/p/max-number-of-ess), let $U_{41}$ be the maximum number of strict local maxima of $x^TAx$ on the probability simplex over rational symmetric matrices of order 41. We prove

$$14{,}357{,}600 \le U_{41} \le 42{,}263{,}410{,}143.$$

The lower endpoint counts all ESSs of one integer game and satisfies $14{,}357{,}600^{24}>15{,}120^{41}$. The upper endpoint applies to every real symmetric game, including inactive payoff ties. It reduces the Sperner bound $\binom{41}{20}=269{,}128{,}937{,}220$ by **84.30 percent** rounded to two decimal places. The exact optimum remains open. This certificate concerns the finite order only.

The game uses a four by thirteen grid with eleven three-cell columns and two full columns. A row reward fixes the singleton multiplicities. Sixteen representative face tests certify every allowed placement. For the upper bound we extend the order 39 sign argument to track individual triple counts even when the pair graph has leaves. We bound how many high-ranked neighbors the negative vertices require and maximize over the possible ranks of the leaves.

## A game with exactly 14,357,600 ESSs

Number rows from 0 to 3 and columns from 0 to 12. Bit $2^r$ in a mask retains row $r$. The comparison distribution $y$ has the following masses in units of $1/156$.

| Columns | Mask | Retained rows | Masses in row order |
| --- | ---: | --- | --- |
| 0, 1 | 7 | 0, 1, 2 | 4, 4, 4, 0 |
| 2 | 11 | 0, 1, 3 | 4, 4, 0, 4 |
| 3 through 6 | 13 | 0, 2, 3 | 4, 0, 4, 4 |
| 7 through 10 | 14 | 1, 2, 3 | 0, 4, 4, 4 |
| 11 | 15 | 0, 1, 2, 3 | 2, 2, 2, 6 |
| 12 | 15 | 0, 1, 2, 3 | 3, 3, 3, 3 |

Order the retained cells by increasing $4c+r$. Put $M=1{,}300{,}000$. Each of the $41^2$ entries is given by

$$A_{(r,c),(s,d)}=[(r,c)=(s,d)]-M([r=s]+[c=d])+\frac M{13}([r\ge2]+[s\ge2]).$$

Brackets denote indicators. For a distribution $x$ with row and column totals $R,C$, the objective is

$$\|x\|^2-M(\|R\|^2+\|C\|^2)+2(M/13)(R_2+R_3).$$

The margins of $y$ are $T=(11,11,15,15)/52$ and $D=(1,\ldots,1)/13$ with thirteen entries. These are checked in the code. Since $T$ differs from a constant vector by $(e_2+e_3)/13$, completing squares gives $\|x\|^2-M(\|R-T\|^2+\|C-D\|^2)$ up to a constant.

### Why the list is exhaustive

At a local maximum the derivative towards $y$ is nonpositive, so

$$M(\|R-T\|^2+\|C-D\|^2)\le\|x\|^2-y^Tx\le1.$$

All margins are within $1/1000$ of target. In the bipartite graph of positive cells all four rows and thirteen columns occur. In a component with row set $I$ and $b$ columns, the total mass on the two sides is equal. Thus

$$\left|\sum_{r\in I}T_r-b/13\right|\le17/1000<1/52.$$

The difference is a multiple of $1/52$, so it vanishes. Both 11 and 15 are congruent to 3 modulo 4. Hence $4$ divides $|I|$, forcing connectivity. An alternating displacement around any cycle preserves all margins and has positive curvature, with both signs feasible for small displacements. The graph must therefore be a tree, with 16 edges.

At least ten columns have degree one because there are only three edges beyond one per column. Put $d=(2,2,3,3)$, so $T_r=(4d_r+3)/52$. The checked inequalities

$$(d_r+1)(1/13-1/1000)>T_r+1/1000$$

limit row $r$ to at most $d_r$ singleton columns. Since each such column contributes at least $1/13-1/1000$ to its row, the inequalities exclude $d_r+1$ singleton columns there. The caps sum to ten, so they are attained and the remaining three columns have degree two. Delete the ten leaves and contract the three double columns to edges between their rows. This yields a tree on the four rows. The verifier tries all triples of distinct row pairs, propagating reachability from row zero for three passes, and finds 16 trees.

### Counting labeled supports without storing the list

Each tree prescribes thirteen column masks, ten singletons with multiplicities $d$ and one double mask for each tree edge. On the full 52-cell grid, any column permutation preserves the matrix, including both row rewards. The code verifies the twelve adjacent transpositions that generate these permutations. It checks that the 41-cell game is the indicated principal submatrix. Hence a face test on the full grid applies to every permutation fitting the retained cells. Restriction preserves all active entries and removes only inactive inequalities.

The list of supports is specified by a tree and a sequence of masks in column order. For each tree, `assignments` counts such sequences. The initial state $(2,2,3,3,1,1,1)$ lists the remaining multiplicities of the four singleton masks and the three tree edges. At a column, choose any mask contained in its retained mask with a positive remaining count, subtract one there and add the prefix count to the new state. Every nonempty prefix has a unique predecessor obtained by deleting its last mask. By induction each state counts exactly the prefixes leaving those multiplicities. Identical copies are indistinguishable, so the final zero state counts each sequence once. There are at most $3^2 4^2 2^3=1152$ states per tree.

A support recovers every mask and the tree. Summing the counts over the 16 trees therefore gives distinct supports. Grouping equal contributions gives

$$\begin{aligned}
&2(548832+616560+771312+870256+885072+1004112+1257808)\\
&\quad +1024768+1424928=14{,}357{,}600.
\end{aligned}$$

### Exact face verification

Temporarily write $A$ for the full 52-cell matrix. For each of the 16 representative supports $S$, choose the last active index $b$ and let $E$ have columns $e_i-e_b$ for the other active indices. A stationary point $x=e_b+Eu$ satisfies

$$Hu=E^TAe_b,\qquad H=-E^TAE.$$

Bareiss elimination on the augmented matrix gives the successive leading determinants of $H$ as pivots. This follows by the bordered minor identity, which expresses each updated entry as a two by two determinant divided by the preceding leading minor, initially one. By symmetry only the upper triangle and the extra column need updating. Every division checks the remainder. All pivots are positive, so Sylvester's criterion implies strict concavity on the face and uniqueness of the stationary point.

Back substitution recovers $z=(\det H)x$ in integers. The code checks the sum, exact positive support, equality of active entries of $Az$ and strict inequality below them at all inactive entries. For sufficiency write a nearby point with outside mass $t$ as $(1-t)p+tq$ with $p$ on the face near $x$ and $q$ supported outside. The derivative at zero is $2(q^TAp-p^TAp)$, uniformly negative for $p$ near $x$ by the strict gaps. The quadratic coefficient is uniformly bounded. Small positive $t$ lowers payoff relative to $p$, and strict concavity handles the face itself. Together with the support classification, this proves equality for the displayed game.

## Geometry for the upper bound

Now $A$ is arbitrary and symmetric. Write $Q(v)=v^TAv$. On the support face of a strict local maximum the first derivative in every tangent direction is zero and $Q$ is negative definite on that tangent space. Otherwise there is a flat or upward curving line. Strict concavity on the face precludes any other local maximum there, even on its boundary. Thus supports are unique and incomparable. For distinct maxima $x,y$ we also have $Q(y-x)>0$, since a quadratic with strict local maxima at both ends of a segment must curve upward.

Use the complements of supports as members of an antichain. A link at $P$ keeps members containing $P$ and removes $P$ from each. The points are still strict maxima on the simplex with the coordinates of $P$ fixed to zero. Taking subfamilies is always allowed. Restricting the available vertices for missing sets does not require any more coordinates to be fixed to zero.

### Ordering and separation

Call a family ordered if the points can be ordered so every nonempty positive combination of forward displacements has positive $Q$. This property passes to subfamilies and links since the same displacements are used. A singleton member makes the family ordered. Indeed, if there is another point, $Q$ on the sum-zero space has a positive direction and is negative definite on the codimension-one subspace tangent to that singleton's facet. Completing the square gives coordinates $Q=s^2-\|u\|^2$. Use a common origin and order by $s$. For every forward difference $s>\|u\|$, a condition preserved by positive combinations. Families of size at most one need no comparison.

Fix an interior point $y$ in the order, with missing set $S$. Every other point $x$ has positive total mass on $S$ by incomparability. Restrict $x-y$ to $S$ and divide by that mass to get a probability vector. The convex hull of the earlier vectors is disjoint from that of the later vectors. Otherwise subtract the earlier convex combination of the full normalized displacements from the later one. The result has positive $Q$ by the order, yet vanishes on $S$ and is tangent at $y$.

Strictly separate the two compact convex hulls, for example by the perpendicular bisector of a shortest segment joining them. Since the vectors have sum one, absorb the threshold into the linear functional. It is positive on earlier vectors and negative on later ones. Partition $S$ into $B,C$ by putting positive coefficients in $B$, negative coefficients in $C$ and assigning zeros arbitrarily. Both parts are nonempty. No earlier member contains $B$ and no later member contains $C$. At the first point take $B$ empty, $C=S$, and at the last take the reverse, using incomparability.

In particular singletons must be endpoints. Any link containing a singleton is ordered by the same argument, so every link has at most two singleton members, so linking at one vertex shows the graph of pair members has maximum degree two. An interior pair has one vertex entering, absent from all earlier members, and one leaving, absent from all later members. If there is a singleton, reverse the order if necessary to put it first. The earliest edge of a hypothetical cycle is interior because a singleton precedes it and the rest of the cycle follows it. The other cycle edge at its leaving vertex would then occur later, a contradiction. Thus the pair graph is a forest in that case.

## Counting by weight

Put $N=41$. At depth $p=|P|$ assign each residual member of size $s$ the integer weight

$$W(p,s)=\frac{N!\,s!}{(p+s)!},\qquad 1\le s<N-p.$$

Initially every member has weight $N!$. For $s\ge2$ the identity $sW(p+1,s-1)=W(p,s)$ counts its weight by summing over all its vertex links.

The tables count members of size at least two on $m$ available vertices. The ordered table returns a bound for each pair count $e$. The general table computes bounds by pair count and returns their maximum. Only realizable cases need to be covered. For $m<2$ or $p\ge N-2$ the weight is zero. Otherwise we include $eW(p,2)$ directly. All recursive links increase $p$ and decrease $m$.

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

Descending in $r$, it covers any remaining deficits for sizes $2r$ and $2r+1$ by ceiling division. Since each kind of occurrence is used at most once per subset, the total beyond pairs is at most $\sum_r D_rt_r$. The two occurrence types cancel the factor two in the checked inequalities. This pays the full weight of each member even if only one of its vertices entered at an exchange.

### Charging the first and last large members

Call members of size at least three large. The first large member can use the full first-occurrence count for every subset size. The last large member can likewise use the full last-occurrence count. For $r\ge2$ we can simply record occurrences among large members only. The original first and last claims remain valid, and an entire large member occurs only once by incomparability.

For $r=1$ the budget is only $k$, so we need a separate argument. Give each of the $k$ initial vertices its own slot, and let the entering vertex inherit the slot of the leaving vertex at each selected exchange. Use first and last occurrences of slots among large members. A vertex claimed as first by separation cannot have entered at a preceding selected pair, since that pair would already contain it. Thus it is the original occupant of its slot, and this is the first large member using that slot. Reversing the exchanges proves the last claim. At the first large member all its slots are new, even if some have already changed occupants. At the last large member all its slots are used for the last time.

For the first large member of size $s$, this gives at least $U(s,0,r)$ charges for each $r$, including the last occurrence of the whole set when $r=s$. Reverse first and last at the other end. In doubled weight units the surplus at each end is therefore at least

$$E=\min_{3\le s\le L}\left(\sum_r t_r U(s,0,r)-2W(p,s)\right)\ge0.$$

With at least two large members the surplus is at least $2E$, so their total weight is at most $\sum_r D_rt_r-E$. With at most one, use $W(p,3)$ because $W(p,s)$ is nonincreasing in $s$. For $L<3$ the contribution beyond pairs is zero.

### Extra pair occurrences lost at exchanges

There is further slack in $D_2$ when there are at least two large members. Call a first occurrence charged if it is one of the required first occurrences in the calculation above. At the first large member charge every pair as first. At interior large members charge the pairs containing $B$ as first and those containing $C$ as last. At the last large member charge every pair as last. Whole-set charges at the opposite end have size at least three and do not affect this argument.

Consider the list of possible pairs formed initially and newly created at each exchange. These pairs are distinct because each entering vertex is new to the current sets. At least $\lceil h/2\rceil$ of the $D_2$ possible pairs have no charged first occurrence. To see this, account for the $h$ exchanges as follows.

* Before the first large member, each exchange destroys $k-1$ possible pairs containing its leaving vertex. They never occur in a large member. These destroyed groups are disjoint.
* For each subsequent exchange, follow its entering vertex $v$. If $v$ occurs in no large member, take one of the $k-1$ new pairs created at that exchange. These choices are distinct and could not have been destroyed before the first large member.
* Group the remaining exchanges by the first large member using their entering vertex. For a group of $d$ vertices at a member of size $s$, all $d(s-1)-\binom d2$ pairs meeting those vertices occur here for the first time among large members. At an interior member none of these vertices can by itself be $B$, since it already occurred at its exchange. If $|B|=1$, at most $d$ of these pairs are charged, and $d\le s-1$. This leaves at least $d(s-2)-\binom d2\ge d/2$ uncharged. If $|B|\ge2$, at most one pair is charged. This also leaves at least $d/2$ since $s\ge3$ and $d\le s$. At the last large member none is charged as first.

The last groups concern pairs that occur, disjoint from the unused pairs in the first two cases. Different groups count different first occurrences. This proves the claimed saving. Reversing the order saves as many last occurrences. Together the two savings reduce the bound in ordinary weight units by $\lceil h/2\rceil t_2$ with $t_2=0$ when absent. The final bound beyond pairs for $L\ge3$ is

$$\max\left(W(p,3),\ \sum_r D_rt_r-E-\lceil h/2\rceil t_2\right).$$

The ordered table also applies a vertex bound. At a vertex of pair degree $g$, the link of larger members avoids the $g$ neighbors. The incident pairs supply $g$ singleton witnesses. The order passes down even if $g=0$, so the score is the maximum entry of `ordered(p+1,m-1-g,g)`. Sum these scores by the degree calculation below, taking the smaller of this bound and the occurrence bound.

### Forbidden edges and joint degrees

The table `general(p,m,f)` requires no order. A graph $F$ of $f$ forbidden edges has maximum degree two. No member contains such an edge. Forgetting edges only enlarges the class being bounded. The verifier discards $F$ outside depths 18, 19 and 20. The actual pairs form a graph $G$ disjoint from $F$, so $e\le\min(m,\binom m2-f)$. If $m<3$, or $m=3$ with any edge of either graph, or $p=N-3$, no larger member is possible.

For a vertex with degrees $g$ in $G$ and $j$ in $F$, take the link of the larger members. Delete its neighbors in both graphs from the available list, leaving $m-1-g-j$ vertices. For $g>0$ use the ordered table with $g$ witnesses. For $g=0$ at least $e-2j$ edges of $G$ and $f-2j$ edges of $F$ survive, since every removed edge meets one of the $j$ neighbors. Surviving actual pairs are forbidden by incomparability. Use the general table retaining $\max(0,e-2j,f-2j)$ forbidden edges from the better graph. Use the maximum over child pair counts as the score $B_{gj}$.

If $u$ vertices have actual degree two then the numbers of vertices of degrees zero, one and two are $m-2e+u$, $2e-2u$ and $u$. We have $\max(0,2e-m)\le u\le e$. A nonempty forest has at least two leaves, reducing the upper endpoint to $e-1$. The same reduction applies to any simple graph with one or two edges.

For integers $r,d$ with $d>0$ put $H_g=\max_j(dB_{gj}-rj)$ over the allowed range $0\le j\le\min(f,2,m-1-g)$. Since the forbidden degrees sum to $2f$, the weight beyond pairs is bounded by

$$\left\lfloor\frac{(m-2e)H_0+2eH_1+u(H_0-2H_1+H_2)+2fr}{d}\right\rfloor.$$

Take the larger endpoint value in $u$. The function `allocation` tries zero and every chord slope within each score row for $r/d$ and takes the smallest bound. Each choice is valid separately. The ordered table uses $f=0$ and the same degree calculation.

## A sign restriction on triples

The additional bound in `sharp` is used at depths 17 through 21 with $N-p-2\le m\le N-p$ and $e\ge3$. The $N-p-m$ unavailable indices are present in every support under consideration. They remain coordinates of the simplex, so they do not change the codimensions used below. We work in the current simplex after linking, so a pair or triple means a residual missing set. Call vertices incident to the pair graph $G$ nonisolates. Only the counted members are needed here.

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

### Bounding triple incidences by rank, including leaves

Write $a,b,c$ for the numbers of leaves, degree-two vertices and isolates of $G$. Then

$$a=0,2,\ldots,2\min(e,m-e),\quad b=e-a/2,\quad c=m-e-a/2.$$

The same calculation will handle paths, cycles and their disjoint unions. Among the $a+b$ nonisolates let $h$ have $q_i<0$ and $P=a+b-h$ have $q_i\ge0$. Every edge meets the latter group since its coordinate sum is positive. The total degree of this group is at most $\min(2P,P+b)$, so discard a choice of $h$ if this is less than $e$.

Rank the negatives by decreasing absolute value and the nonnegatives by decreasing value. Break ties arbitrarily. Let $D_l$ be the number of distinct neighbors of the first $l$ negatives. All are nonnegative with value strictly greater than the absolute value at rank $l$. The negatives are independent in $G$, and these $l$ vertices supply at least $l+\max(0,l-a)$ edges. Each neighbor can serve at most two.

For $l<\max(2,a)$ take the lower bound $n_l=\lceil l/2\rceil$ on $D_l$ if $a>0$. For $a=0$ the only such rank is 1 and its degree is two, so take $n_1=2$.

For $l\ge\max(2,a)$ we have $D_l\ge l-a/2$. Call the prefix tight when equality holds. In that case, the prefix supplies exactly $2l-a$ edges. It contains **all** the leaves, and its neighbors have both their incident edges in this cut. Two restrictions follow.

* After a tight prefix, the next negative, if present, has degree two and needs two distinct fresh neighbors. Thus consecutive prefixes cannot both be tight.
* A tight prefix cannot have $l-a/2=P-1$. Only one nonnegative would then remain outside its neighbors. Another negative could not find two fresh neighbors. With no remaining negatives the lone nonnegative would have nobody to join, although it is a nonisolate.

For these ranks choose $n_l=l-a/2$ on a proposed tight set and $n_l=l-a/2+1$ elsewhere. The actual tight set meets both restrictions, and $D_l\ge n_l$ for this choice. The program can enlarge that set to any maximal one subject to the two restrictions. This only lowers the requirements and hence can only increase the incidence caps below. The enlarged set need not itself be realizable.

In `profiles`, bit zero represents rank $\max(2,a)$ and successive bits represent consecutive ranks up to $h$. The code removes the forbidden bit, rejects adjacent bits and checks that every allowed bit is selected or adjacent to a selected bit. This enumerates the maximal sets, including the empty one when no rank is allowed. The $n_l$ are nondecreasing, so the last one suffices to test whether any requirement exceeds $P$.

By the sign claim a negative of rank $l$ can occur in a nonexceptional triple only with other negatives, the last $P-n_l$ nonnegatives, and isolates. A nonnegative of rank $u$ can use only negatives with $n_l<u$ and isolates. At each nonisolate the triples through it give a forest of pairs in its link, since an incident edge of $G$ supplies a singleton witness. Removing exceptional triples preserves this forest. With $z$ possible partners it has at most $\max(0,z-1)$ edges. Thus the individual caps on nonexceptional triple counts are

$$r_l=\max(0,m-2-n_l),\qquad
r'_u=\max(0,c-1+|\{l:n_l<u\}|).$$

A profile is the sorted list of these $a+b$ caps. If $k_i$ is the total number of triples at nonisolate $i$ and $r_i$ its assigned cap, then

$$\sum_i\max(0,k_i-r_i)\le 3a+4d,$$

where $d$ is the number of isolates with positive diagonal. Indeed, a leaf can account for at most one exceptional triple, contributing at most three nonisolate incidences. Each positive-diagonal isolate can account for at most two exceptional triples, each contributing at most two such incidences. Degree-two vertices have no available endpoints.

### Combining the incidence caps with forbidden degrees

Set $Z=W(p+1,2)$. For a nonisolate of degree $g=1,2$ and forbidden degree $j$, write $R_{gj}(k)$ for entry $k$ of `ordered(p+1,m-1-g-j,g)`. This $k$ counts exactly the triples through the vertex. For an isolate let $X_j$ be the general child score from the forbidden edge calculation and $Y_j$ the maximum of `ordered(p+1,m-1-j,0)`. At a positive-diagonal isolate the ordered score is valid.

For $t\ge0$ and integer $w$ put

$$V_g(r)=\max_{j,k}\left(R_{gj}(k)+wj-t\max(0,k-r)\right),$$

$$I=\max_j\left(wj+\max(X_j,Y_j+4t)\right).$$

Here $0\le j\le\min(f,2)$ and $k$ runs through the available entries. The term $4t$ at each positive-diagonal isolate and a further $3at$ together cover the total subtractions by the incidence inequality. The $wj$ terms over all vertices sum to $2fw$.

For a fixed profile start with $\sum_i V_2(r_i)$ and add the $a$ largest differences $V_1(r_i)-V_2(r_i)$. This maximizes over all assignments of the leaf degrees to the ranks. Allowing even assignments incompatible with the signs is safe. Thus sorting each profile loses no information needed by this calculation. Let $H$ be the largest result over the profiles for $m,e,a$. A bound beyond pairs is

$$H+3at+cI-2fw.$$

The verifier takes $t=Z$ without leaves and $t=\lfloor 3Z/5\rfloor$ with leaves. It minimizes this bound over $w=\lfloor iZ/20\rfloor$ for $10\le i\le18$ when $f>0$, or uses zero when $f=0$. Each choice is independently valid.

To evaluate $V_g$, `rank_scores` first maximizes $R_{gj}(k)+wj$ over $j$ at fixed $k$. It pads unused entries with zero, harmless since $k=0,j=0$ is always available with nonnegative score. A backward pass propagates scores down by one rank at cost $t$ per step. A forward pass propagates maxima up at no cost. Together these realize the stated maximum for every cap. The function `charges` computes $H+3at$.

After adding $eW(p,2)$, `sharp` takes the maximum over $a$ and the ordered case with at most one positive eigenvalue. It may skip a leaf count if the sum of the unrestricted child maxima for its degree counts plus the pairs is already at most the current maximum. The general recursion takes the smaller of the ordinary and sharpened bounds for each eligible $e$. When the ordinary bound cannot raise the running maximum it skips the refinement. Each child link increases depth. The same-depth ordered case uses only the separate ordered recursion.

## Root calculation

A maximum of full support is the only maximum by strict concavity. Otherwise remove $b$ singleton members and their vertices. Incomparability ensures that the remaining members avoid those vertices. Use `general` at $b=0$ and `ordered` with the retained witnesses at $b=1,2$. Maximize over pair counts, divide by $41!$, round down and add $b$.

| Singletons | Bound including singletons |
| --- | ---: |
| 0 | 42,263,410,143 |
| 1 | 2,215,417,004 |
| 2 | 1,254,299,763 |

Before rounding, the largest entry with zero singletons divided by $41!$ is exactly $11{,}451{,}820{,}402{,}605{,}967/270963$. The verifier checks this identity by cross multiplication.

These cases exhaust the possibilities. The universal proof used negative curvature on active faces and positivity along segments between distinct maxima. It never assumed strict gaps at inactive coordinates.

## Relation to earlier work

The grid construction follows [jaykobdetar #53](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/53). The margin estimate, tree classification, exact face check and ordered exchange follow [#957](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/957). The order 33 proof adapted the separation, subset prices and joint degree calculation from [#958](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/958) using the compact order 31 implementation [#960](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/960). The incomplete grid search builds on [#962](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/962) and [#964](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/964). The sign restriction, incidence calculation and verifier structure come from [#963](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/963). The [order 35 certificate #967](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/967) introduced the first and last large member calculation. The [order 37 proof and verifier #969](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/969) give the exchange savings. The nearby even orders are [#968](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/968) and [#970](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/970). We adapted the proof and code of [order 39, #972](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/972), including the two rewarded rows, counting by remaining multiplicities and the incidence caps for unions of cycles. Here we change the column masks and comparison distribution and give a unified rank calculation for all leaf counts.

The proof builds on the grid and joint degree work in [#954](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/954) and [#953](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/953), the singleton forest argument in [#919](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/919), and the earlier link bounds in [#914](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/914). The finite series includes #879 for geometric exclusions, #881 for forbidden pairs, #883 for surviving edges, #888 for degree allocation and refinements in #889, #891, #893, #896, #899, #903, #905, #907, #909 and #911. Other finite constructions include #183, #272, #684 and #932. Related growth work includes #350, #380, #420, #445, #462, #483, #572, #592, #605, #613, #627, #637, #693, #736 and [#952](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/952).

On 15 December 2026 the [open PR search](https://github.com/lefttosolve-bio/left-to-solve-biology/pulls?q=is%3Apr+is%3Aopen+max-number-of-ess) returned 49 matching PRs through #972. The PRs and the 26 local evidence directories checked contained no finite order 41 submission.

## Replay and cross-checks

Run `python -I run.py` with Python 3.12. The verifier uses standard library integer arithmetic and reads no data files. Its only stdout line matches `claim.json`.

```json
{"interval": ["14357600", "42263410143"]}
```

In the offline one-CPU image `lts-biology-run:ba0c7bb96b07` with only `run.py` mounted read-only, the run took 7.08 seconds including startup. A separate measured replay on Python 3.12.16 used 1.90 CPU seconds and 17,408 KiB peak process RSS. Both `-O` and `-OO` exited with status 1 and empty stdout.

An independent count tracked singleton multiplicities and the connected components of the row graph, accepting a double column only when it joined distinct components. It reproduced 14,357,600. A rational solve of the active payoff equations with the mass constraint on all 16 full-grid representatives found every active mass and every inactive payoff gap greater than $1/53$.

A second calculation checked the subset prices with complementary binomial coefficients and enumerated all allowed tight sets, including nonmaximal ones. It counted permissible partners directly and checked that every discarded profile was bounded coordinate by coordinate after sorting by a retained profile. It used dynamic programming to assign the leaves and to enforce the exact forbidden degree sum in the ordinary allocation. It reproduced all three rounded root bounds.
