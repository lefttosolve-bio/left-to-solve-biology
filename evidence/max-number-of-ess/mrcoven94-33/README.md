# Finite ESS bounds for 32 strategies

For the [maximum ESS problem](https://lefttosolve.com/biology/p/max-number-of-ess), let $U_{32}$ denote the largest possible number of strict local maxima of $x^T A x$ on the probability simplex, over symmetric rational payoff matrices of order 32. I obtain

$$358{,}326 \le U_{32} \le 128{,}951{,}502.$$

The lower endpoint is the exact count for one integer matrix. The upper endpoint applies to all real symmetric matrices, including those with inactive payoff ties. It reduces the support antichain bound $\binom{32}{16}=601{,}080{,}390$ by about 78.55 percent. The exact optimum and the asymptotic growth rate remain open.

## The 32 strategies

Start with four rows and eleven columns. Keep the following rows in each column, using zero-based indices. Order the retained cells by column and then by row.

| Columns | Rows | Bit mask | Masses in row order, in units of 1/528 |
| --- | --- | ---: | --- |
| 0 | 0, 1 | 3 | 24, 24, 0, 0 |
| 1, 2 | 0, 1, 2 | 7 | 15, 15, 18, 0 |
| 3, 4 | 0, 1, 3 | 11 | 15, 15, 0, 18 |
| 5, 6, 7 | 0, 2, 3 | 13 | 16, 0, 16, 16 |
| 8, 9, 10 | 1, 2, 3 | 14 | 0, 16, 16, 16 |

For cells $i,j$ with coordinates $(r_i,c_i),(r_j,c_j)$, put $M=10^6$ and

$$ A_{ij}=[i=j]-M([r_i=r_j]+[c_i=c_j]). $$

Brackets denote indicators. This specifies every entry of the matrix A in the verifier. The last column of the table supplies a feasible point $y$ for the proof below. The code checks the allowed positions, row sums $132/528=1/4$ and column sums $48/528=1/11$.

### Why every maximum has one of sixteen shapes

Write $R,C$ for the row and column totals of a local maximum $x$. Its payoff is $\|x\|^2-M(\|R\|^2+\|C\|^2)$. Taking the feasible derivative toward $y$ gives $(y-x)^TAx\le0$, so

$$M\left(\sum_r(R_r-1/4)^2+\sum_c(C_c-1/11)^2\right)
\le \|x\|^2-y^Tx\le 1.$$

Each margin is within $1/1000$ of uniform. Draw an edge from row to column for each cell of positive mass. All vertices occur. A cycle would give a feasible two-sided direction with alternating signs around it. Its margins vanish and its quadratic payoff is strictly positive, impossible at a local maximum.

A connected component with $a$ rows and $b$ columns has the same total mass on both sides. Thus $|a/4-b/11|\le 15/1000<1/44$. Coprimality forces $a=4,b=11$. The graph is a spanning tree with 14 edges. At least eight columns are leaves since there are only three edges beyond one per column. Three leaves on a common row are impossible because their combined mass is at least $3(1/11-1/1000)>1/4+1/1000$. Thus there are exactly two leaves per row and the other three columns each join two rows. Contracting these three columns gives a tree on four rows.

There are 16 choices for this last tree. Choose three distinct pairs of rows whose union covers all four rows. A cycle would be a triangle missing the fourth row. Each tree determines the multiset of column masks, with two copies each of 1, 2, 4 and 8, plus one copy of each of its three pair masks.

### Proving and counting all labelled supports

The face tests use the complete 44-cell matrix first. Each tree needs just one representative there. The code checks that every adjacent column swap preserves every matrix entry. These swaps generate all column permutations, which transport stationary points, payoff inequalities and tangent forms together. For a permuted support avoiding the deleted cells, restriction to the 32 retained strategies leaves its active face unchanged and discards only inactive inequalities. In particular the argument never requires permuting unequal columns of the reduced matrix as a symmetry of that matrix.

For each tree let $D$ be its seven distinct masks and $b_d$ their prescribed multiplicities. If column $j$ has allowed mask $L_j$, its choices are $d\in D$ with $d\subseteq L_j$. The number of distinct supports is the coefficient

$$\left[\prod_{d\in D}X_d^{b_d}\right]
\prod_{j=0}^{10}\left(\sum_{d\in D,\ d\subseteq L_j} X_d\right).$$

In `count`, after each column the dictionary counts choices by the vector of used multiplicities. Multiplying by the next factor increments one coordinate and adds the previous count. Counts above target can be discarded since exponents never decrease. The two copies of a singleton carry no labels. Each choice specifies exactly one support and the three pair columns recover its tree, so different trees cannot overlap.

| Supports per tree | Number of trees |
| ---: | ---: |
| 19,584 | 6 |
| 20,664 | 2 |
| 23,085 | 2 |
| 23,220 | 2 |
| 26,721 | 4 |

The sum is 358,326. The function `expand` also constructs the full list of labelled supports as 32-bit integers. It assigns an available mask to each successive column, decreasing its remaining multiplicity by one. The local index of a retained row is the number of lower set bits in the allowed mask. The code checks 14 active cells per support, rejects any duplicate across the entire list and compares each tree count with the coefficient calculation.

### Exact face verification

On each representative support $S$, choose the last active index $b$ and let $E$ have columns $e_i-e_b$ for the other active indices. A stationary point $x=e_b+Eu$ satisfies

$$Hu=E^TAe_b,\qquad H=-E^TAE.$$

Bareiss elimination on the augmented matrix gives the successive leading determinants of $H$ as pivots. This follows by the bordered minor identity, which expresses each updated entry as a two by two determinant divided by the preceding leading minor, initially one. By symmetry only the upper triangle and the extra column need updating. Every division checks the remainder. All pivots are positive, so Sylvester's criterion implies strict concavity on the face and uniqueness of the stationary point.

Back substitution recovers $z=(\det H)x$ in integers. The code checks the sum, exact positive support, equality of active entries of $Az$ and strict inequality below them at all inactive entries. For sufficiency write a nearby point with outside mass $t$ as $(1-t)p+tq$ with $p$ on the face near $x$ and $q$ supported outside. The derivative at zero is $2(q^TAp-p^TAp)$, uniformly negative for $p$ near $x$ by the strict gaps. The quadratic coefficient is uniformly bounded. Small positive $t$ lowers payoff relative to $p$, and strict concavity handles the face itself. Together with the support classification, this proves equality for the displayed game.

### The complete four by eight comparison

For the same formula on the full four by eight rectangle the count is exactly 2,520. The derivative bound with $y$ uniform again places every margin within $1/1000$ of uniform. For any $a$ rows, $1\le a\le4$, the number of neighboring columns in the support is at least $2a$, since

$$a(1/4-1/1000)>(2a-1)(1/8+1/1000).$$

Duplicate each row vertex. Every subset of the duplicates has at least as many neighbors as vertices, by applying this inequality to its underlying rows. Hall's marriage theorem gives an assignment using each column once and each row twice, contained in the support. The verifier checks one such assignment, and column permutations give all $8!/(2!)^4=2520$ of them. At a strict maximum the tangent test gives strict concavity of the payoff on its support face. There cannot be a second local maximum on that face. This proves exhaustion and explains why the larger rectangle with deletions is useful here.

## Geometry for the upper bound

Now $A$ is arbitrary and symmetric. Write $Q(v)=v^TAv$. On the support face of a strict local maximum the first derivative in every tangent direction is zero and $Q$ is negative definite on that tangent space. Otherwise there is a flat or upward curving line. Strict concavity on the face precludes any other local maximum there, even on its boundary. Thus supports are unique and incomparable. For distinct maxima $x,y$ we also have $Q(y-x)>0$, since a quadratic with strict local maxima at both ends of a segment must curve upward.

Use the complements of supports as members of an antichain. A link at $P$ keeps members containing $P$ and removes $P$ from each. The points are still strict maxima on the simplex with the coordinates of $P$ fixed to zero. Taking subfamilies is always allowed. Restricting the available vertices for missing sets does not require any more coordinates to be fixed to zero.

### Ordering and separation

Call a family ordered if the points can be ordered so every nonempty positive combination of forward displacements has positive $Q$. This property passes to subfamilies and links since the same displacements are used. A singleton member makes the family ordered. Indeed, if there is another point, $Q$ on the sum-zero space has a positive direction and is negative definite on the codimension-one subspace tangent to that singleton's facet. Completing the square gives coordinates $Q=s^2-\|u\|^2$. Use a common origin and order by $s$. For every forward difference $s>\|u\|$, a condition preserved by positive combinations. Families of size at most one need no comparison.

Fix an interior point $y$ in the order, with missing set $S$. Every other point $x$ has positive total mass on $S$ by incomparability. Restrict $x-y$ to $S$ and divide by that mass to get a probability vector. The convex hull of the earlier vectors is disjoint from that of the later vectors. Otherwise subtract the earlier convex combination of the full normalized displacements from the later one. The result has positive $Q$ by the order, yet vanishes on $S$ and is tangent at $y$.

Strictly separate the two compact convex hulls, for example by the perpendicular bisector of a shortest segment joining them. Since the vectors have sum one, absorb the threshold into the linear functional. It is positive on earlier vectors and negative on later ones. Partition $S$ into $B,C$ by putting positive coefficients in $B$, negative coefficients in $C$ and assigning zeros arbitrarily. Both parts are nonempty. No earlier member contains $B$ and no later member contains $C$. At the first point take $B$ empty, $C=S$, and at the last take the reverse, using incomparability.

In particular singletons must be endpoints. Every link has at most two singleton members, so linking at one vertex shows the graph of pair members has maximum degree two. An interior pair has one vertex entering, absent from all earlier members, and one leaving, absent from all later members. If there is a singleton, reverse the order if necessary to put it first. The earliest edge of a hypothetical cycle is interior, but a later adjacent edge uses its leaving vertex. Thus the pair graph is a forest in that case.

## Counting by weight

Put $N=32$. At depth $p=|P|$ assign each residual member of size $s$ the integer weight

$$W(p,s)=\frac{N!\,s!}{(p+s)!},\qquad 1\le s<N-p.$$

Initially every member has weight $N!$. The identity $sW(p+1,s-1)=W(p,s)$ counts its weight by summing over all its vertex links. Similarly $2\binom{s}{2}W(p+2,s-2)=W(p,s)$ for $s\ge3$.

The tables count members of size at least two on $m$ available vertices. Entry $e$ bounds total weight given exactly $e$ pair members. Only realizable cases need to be covered. For $m<2$ or $p\ge N-2$ the weight is zero. Otherwise we include $eW(p,2)$ directly. All recursive links increase $p$ and decrease $m$.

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

The ordered table also applies a vertex bound. At a vertex of pair degree $g$, the link of larger members avoids the $g$ neighbors. The incident pairs supply $g$ singleton witnesses. The order passes down even if $g=0$, so the score is the maximum entry of `ordered(p+1,m-1-g,g)`. Sum these scores by the degree calculation below, taking the smaller of this bound and the occurrence bound.

### Forbidden edges and joint degrees

The table `general(p,m,f)` assumes no order. A graph $F$ of $f$ forbidden edges has maximum degree two. No member contains such an edge. We may forget $F$ and do so outside $p=14,15$. The actual pairs form a graph $G$ disjoint from $F$, so $e\le\min(m,\binom m2-f)$. If $m<3$, or $m=3$ with any edge of either graph, or $p=N-3$, no larger member is possible.

For a vertex with degrees $g$ in $G$ and $j$ in $F$, take the link of the larger members. Delete its neighbors in both graphs from the available list, leaving $m-1-g-j$ vertices. For $g>0$ use the ordered table with $g$ witnesses. For $g=0$ at least $e-2j$ edges of $G$ and $f-2j$ edges of $F$ survive, since every removed edge meets one of the $j$ neighbors. Surviving actual pairs are forbidden by incomparability. Use the general table retaining $\max(0,e-2j,f-2j)$ forbidden edges from the better graph. Maximize each child table over its pair count to get the score $B_{gj}$.

If $u$ vertices have actual degree two then the numbers of vertices of degrees zero, one and two are $m-2e+u$, $2e-2u$ and $u$. We have $\max(0,2e-m)\le u\le e$. A nonempty forest has at least two leaves, reducing the upper endpoint to $e-1$. The same reduction applies to any simple graph with one or two edges.

For integers $r,d$ with $d>0$ put $H_g=\max_j(dB_{gj}-rj)$ over the allowed range $0\le j\le\min(f,2,m-1-g)$. Since the forbidden degrees sum to $2f$, the weight beyond pairs is bounded by

$$\left\lfloor\frac{(m-2e)H_0+2eH_1+u(H_0-2H_1+H_2)+2fr}{d}\right\rfloor.$$

Take the larger endpoint value in $u$. The function `allocation` tries zero and every chord slope within each score row for $r/d$ and takes the smallest bound. Each choice is valid separately. The ordered table uses $f=0$ and the same degree calculation.

### Root calculation

A full-support maximum is unique by strict concavity. Otherwise remove the $b$ singleton members and their vertices. Every remaining member avoids those vertices by incomparability. Use the general table for $b=0$ and retain the witnesses in the ordered table for $b=1,2$. Maximize over pair counts, divide by $32!$, round down and add $b$.

| Singletons | Bound including singletons |
| ---: | ---: |
| 0 | 128,951,502 |
| 1 | 16,058,447 |
| 2 | 9,397,135 |

The largest case gives the universal upper endpoint. The argument uses only active-face curvature and the behavior along segments between maxima. It allows equal payoffs at inactive coordinates.

## Comparisons and credits

The lower count exceeds $2\cdot 3^{10}=118{,}098$ and the product $4\cdot80{,}640=322{,}560$. It falls short of the stronger benchmark $15120^{32/24}$, as $358326^3<15120^4$. The construction concerns only the finite order. I screened larger support families by varying the row and column constraints. Positivity of a solution of the margin equations alone does not certify a strict local maximum. No unverified supports enter the result.

The grid approach follows jaykobdetar's [#53](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/53) and the margin interpretation in notes #1177 and #1268 by keiichisince1986-bot. The deletion and exact verification methods follow [#953](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/953) and [#954](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/954). Here the deletion pattern balances eight cells per row, and coefficient extraction counts embeddings of each tree in the incomplete grid.

The upper proof and integer implementation adapt the companion [order-29 certificate #958](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/958), including its separation into first and last occurrences, and the interior pair exchanges from [order 28, #957](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/957). The geometric forest and counting arguments build on [#919](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/919), [#914](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/914), #953, #954, and earlier max-number-of-ess work in #879, #881, #883, #888, #889, #891, #893, #896, #899, #903, #905, #907, #909 and #911.

Earlier finite constructions and searches include Bomze, Schachinger and Ullrich, woud420, mprocto8 #183, green87945 #272, darbybailey #684 and Tister #932. Related asymptotic work includes [#952](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/952), #736, #693, #637, #627, #613, #605, #592, #572, #483, #462, #445, #420, #380 and #350.

In a separate search I varied the deletion pattern. I enumerated the 38,752 nondecreasing lists of eleven nonzero four-bit masks with 32 set bits in total. Keeping the lexicographically least sorted list under all row permutations left 1,978 cases. For each triple of column positions I counted ordered assignments of the three tree edges and multiplied by the number of ways to place the eight singleton masks on the other columns, using two of each row. The largest sum was 358,326. This comparison concerns only the fourteen-cell tree supports inherited from the complete four by eleven grid. The interval does not depend on the search.

## Replay and independent checks

Run `python -I run.py` under Python 3.12. The verifier uses integer arithmetic and the standard library, reads no other files and rejects disabled assertions. Its one line of output matches `claim.json` including the newline.

With only `run.py` mounted in the offline image `lts-biology-run:ba0c7bb96b07`, one CPU and a read-only filesystem, a replay took 1.62 seconds including launch and emitted 38 bytes. A separate Python 3.12.16 replay used 1.05 CPU seconds, 44,916 KiB peak process RSS and 46,571,520 bytes peak cgroup memory. Both `-O` and `-OO` exited 1 with empty stdout.

An independent local enumeration expanded all 358,326 distinct labelled masks. Rational elimination on $(J-A_{SS})u=\mathbf 1$, with $J$ all ones and the complete grid matrix on each representative, gave positive pivots. After normalization both the smallest active mass and smallest inactive payoff gap exceeded $1/45$. A separate upper calculation enumerated the vertex degree counts and allocated the forbidden incidences by dynamic programming, checking the prices via complementary binomial coefficients. It reproduced all three root bounds. None of these supplementary checks is needed for replay.
