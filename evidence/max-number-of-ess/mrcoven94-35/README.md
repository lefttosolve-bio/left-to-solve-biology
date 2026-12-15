# Finite ESS bounds for 34 strategies

For the [maximum ESS problem](https://lefttosolve.com/biology/p/max-number-of-ess), let $U_{34}$ be the largest number of strict local maxima of $x^T A x$ on the probability simplex over rational symmetric matrices of order 34. The certified interval is

$$878{,}454 \le U_{34} \le 473{,}988{,}717.$$

The lower endpoint counts every strict local maximum of one integer game. The upper endpoint holds for all real symmetric games, including inactive payoff ties. It reduces the Sperner bound $\binom{34}{17}=2{,}333{,}606{,}220$ by about 79.69 percent. The exact optimum and the asymptotic growth rate remain open.

## The 34 strategies

Use four rows and eleven columns. Retain the following cells, numbered by column and then by row, starting at zero.

| Columns | Rows | Bit mask | Masses in row order, in units of 1/528 |
| --- | --- | ---: | --- |
| 0, 1, 2 | 0, 1, 2 | 7 | 14, 14, 20, 0 |
| 3, 4, 5 | 0, 1, 3 | 11 | 14, 14, 0, 20 |
| 6, 7 | 0, 2, 3 | 13 | 18, 0, 15, 15 |
| 8, 9 | 1, 2, 3 | 14 | 0, 18, 15, 15 |
| 10 | 0, 1, 2, 3 | 15 | 12, 12, 12, 12 |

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

The face tests use the complete 44-cell matrix first. Each tree needs just one representative there. The code checks that every adjacent column swap preserves every matrix entry. These swaps generate all column permutations, which transport stationary points, payoff inequalities and tangent forms together. For a permuted support avoiding the deleted cells, restriction to the 34 retained strategies leaves its active face unchanged and discards only inactive inequalities. In particular the argument never requires permuting unequal columns of the reduced matrix as a symmetry of that matrix.

For each tree let $D$ be its seven distinct masks and $b_d$ their prescribed multiplicities. If column $j$ has allowed mask $L_j$, its choices are $d\in D$ with $d\subseteq L_j$. The number of distinct supports is the coefficient

$$\left[\prod_{d\in D}X_d^{b_d}\right]
\prod_{j=0}^{10}\left(\sum_{d\in D,\ d\subseteq L_j} X_d\right).$$

In `count`, after each column the dictionary counts choices by the vector of used multiplicities. Multiplying by the next factor increments one coordinate and adds the previous count. Counts above target can be discarded since exponents never decrease. The two copies of a singleton carry no labels. Each choice specifies exactly one support and the three pair columns recover its tree, so different trees cannot overlap.

| Supports per tree | Number of trees |
| ---: | ---: |
| 40,248 | 2 |
| 46,305 | 2 |
| 54,675 | 4 |
| 56,826 | 4 |
| 62,325 | 2 |
| 67,347 | 2 |

The sum is 878,454. The function `expand` also constructs the full list of labelled supports as 34-bit integers. It assigns an available mask to each successive column, decreasing its remaining multiplicity by one. The local index of a retained row is the number of lower set bits in the allowed mask. The code checks 14 active cells per support, rejects any duplicate across the entire list and compares each tree count with the coefficient calculation.

### Exact face verification

On each representative support $S$, choose the last active index $b$ and let $E$ have columns $e_i-e_b$ for the other active indices. A stationary point $x=e_b+Eu$ satisfies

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

In particular singletons must be endpoints. Every link has at most two singleton members, so linking at one vertex shows the graph of pair members has maximum degree two. An interior pair has one vertex entering, absent from all earlier members, and one leaving, absent from all later members. If there is a singleton, reverse the order if necessary to put it first. The earliest edge of a hypothetical cycle is interior, but a later adjacent edge uses its leaving vertex. Thus the pair graph is a forest in that case.

## Counting by weight

Put $N=34$. At depth $p=|P|$ assign each residual member of size $s$ the integer weight

$$W(p,s)=\frac{N!\,s!}{(p+s)!},\qquad 1\le s<N-p.$$

Initially every member has weight $N!$. For $s\ge2$ the identity $sW(p+1,s-1)=W(p,s)$ counts its weight by summing over all its vertex links. Similarly $2\binom{s}{2}W(p+2,s-2)=W(p,s)$ for $s\ge3$.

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

The table `general(p,m,f)` assumes no order. A graph $F$ of $f$ forbidden edges has maximum degree two. No member contains such an edge. We may forget $F$ and do so outside $p=15,16$. The actual pairs form a graph $G$ disjoint from $F$, so $e\le\min(m,\binom m2-f)$. If $m<3$, or $m=3$ with any edge of either graph, or $p=N-3$, no larger member is possible.

For a vertex with degrees $g$ in $G$ and $j$ in $F$, take the link of the larger members. Delete its neighbors in both graphs from the available list, leaving $m-1-g-j$ vertices. For $g>0$ use the ordered table with $g$ witnesses. For $g=0$ at least $e-2j$ edges of $G$ and $f-2j$ edges of $F$ survive, since every removed edge meets one of the $j$ neighbors. Surviving actual pairs are forbidden by incomparability. Use the general table retaining $\max(0,e-2j,f-2j)$ forbidden edges from the better graph. Maximize each child table over its pair count to get the score $B_{gj}$.

If $u$ vertices have actual degree two then the numbers of vertices of degrees zero, one and two are $m-2e+u$, $2e-2u$ and $u$. We have $\max(0,2e-m)\le u\le e$. A nonempty forest has at least two leaves, reducing the upper endpoint to $e-1$. The same reduction applies to any simple graph with one or two edges.

For integers $r,d$ with $d>0$ put $H_g=\max_j(dB_{gj}-rj)$ over the allowed range $0\le j\le\min(f,2,m-1-g)$. Since the forbidden degrees sum to $2f$, the weight beyond pairs is bounded by

$$\left\lfloor\frac{(m-2e)H_0+2eH_1+u(H_0-2H_1+H_2)+2fr}{d}\right\rfloor.$$

Take the larger endpoint value in $u$. The function `allocation` tries zero and every chord slope within each score row for $r/d$ and takes the smallest bound. Each choice is valid separately. The ordered table uses $f=0$ and the same degree calculation.

### Triple incidences on twenty vertices

The next two calculations strengthen the zero-pair entries. For $p=14,m=20,e=0$ write $w_s=W(14,s)$ and $z=W(16,2)$, so $w_4=12z$. Let $T$ be the number of triples, $k_i$ the number through vertex $i$, and $c_{ij}$ the number containing a given pair. Then $k_i\le19$ by the pair graph bound in the link at $i$, and $c_{ij}\le2$ by the singleton bound in the link at $i,j$. The deficit is

$$D=380-3T=\sum_i(19-k_i)=\sum_{i<j}(2-c_{ij}).$$

It starts at 2 and increases by three. The multigraph with edge multiplicities $2-c_{ij}$ has even degrees $2(19-k_i)$. Thus each $19-k_i\le D/2$. If $v$ pairs are uncovered by triples, then $D-2v$ are covered once and $190-D+v$ twice. The singly covered pairs alone have even degrees, so their number cannot be one.

The function `twenty` bounds total weight separately for each $D$. For $D\ge14$ take $X=$ `general(15,19)` and compute

$$\ell=\min_{1\le a\le\min(19,\lfloor D/2\rfloor)}
\left\lfloor\frac{X_{19}-X_{19-a}}{a}\right\rfloor.$$

Summing the bounds $X_{k_i}\le X_{19}-(19-k_i)\ell$ over vertices gives $20X_{19}-D\ell$.

For smaller $D$ count triples directly and sum over links at pairs for the rest. In such a link the $b=c_{ij}$ triples become singleton witnesses on distinct vertices, leaving $18-b$ available vertices. Use `general(16,18)` for $b=0$ and `ordered(16,18-b,b)` otherwise. In each row $Y$, index $l$ counts residual pairs, hence original four-sets through this pair. For a nonnegative rational $q$, `scaled` takes the maximum over the specified row of

$$lz+\lceil q(Y_l-lz)\rceil.$$

This leaves four-set incidences unchanged and bounds larger incidences at $q$ times their usual weight. Multiply the sum over pairs by two, as required by the pair-link weight identity.

For $D=5,8,11$ try every possible $v$. Use $q=1/2$ for uncovered pairs and $q=(20-v)/(20-2v)$ for covered pairs. Any member of size at least five contains $t\ge10$ pairs, at most $v$ of them uncovered. Its sum of multipliers is at least

$$\frac v2+(t-v)\left(1+\frac{v}{2(10-v)}\right)\ge t.$$

Thus these weighted scores still cover all larger members. The verifier takes the largest resulting bound and adds $Tw_3$.

For $D=2$ even degrees force a single double edge in the deficit graph, hence one uncovered pair and 189 doubly covered pairs. There are 126 triples. If every member has size at most four there are at most $\lfloor(18+189\cdot15)/6\rfloor=475$ four-sets by the pair graph and forest bounds. Otherwise use only the four-set contribution at the uncovered pair, bounded by $18z$, and use $q=10/9$ at each covered pair. Every member of size at least five has at least nine tenths of its pairs covered. Moreover at least nine covered pairs lie in one such member. Each of their links contains a residual member of size at least three, forcing $16-l\ge3$ by the exchange argument with two witnesses. Use only entries 0 through 13 for nine of the links. The code checks that the total beyond triples is at most $475w_4$ in this case too.

Across all $D$ the largest bound is $B=126w_3+475w_4$, from $D=2$.

### Compatibility on twenty-one vertices

At $p=13,m=21,e=0$, the largest entry of `general(14,20)` is the zero-pair entry $B$. Write $B'$ for the maximum of the positive-pair entries. If there is a triple, at least three vertex links have pairs. Their combined contribution with the other links is at most $3B'+18B$.

Otherwise all 21 links have no pairs. If $F$ counts four-sets in the parent, each becomes a triple in four links, so the sum of the link deficits is $21\cdot380-12F$, divisible by twelve. The 21 minimum deficits total 42, forcing at least six units of excess. Either one link has deficit at least eight or at least two have deficit five. The function `twenty_one` checks both alternatives using the separate bounds from `twenty`, with $B$ for all remaining links. This prevents treating all 21 links as independently attaining the best case.

### Root calculation

A full-support maximum is unique by strict concavity. Otherwise remove the $b$ singleton members and their vertices. Every remaining member avoids those vertices by incomparability. Use the general table for $b=0$ and retain the witnesses in the ordered table for $b=1,2$. Maximize over pair counts, divide by $34!$, round down and add $b$.

| Singletons | Bound including singletons |
| ---: | ---: |
| 0 | 473,988,717 |
| 1 | 49,261,222 |
| 2 | 28,073,183 |

The largest case gives the universal upper endpoint. The argument uses only active-face curvature and the behavior along segments between maxima. It allows equal payoffs at inactive coordinates.

## Search scope and comparisons

The construction beats both the product of the order-32 example with two pure choices, $2\cdot358326=716652$, and the four-by-seven grid with two three-choice blocks, $9\cdot80640=725760$. The construction rate lies between two earlier benchmarks, as $878454^{24}>15120^{34}$ and $878454^{28}<80640^{34}$. The result concerns only this finite order.

In a separate search I enumerated all 12,152 nondecreasing lists of eleven nonzero four-bit masks with 34 set bits in total. Keeping the lexicographically least sorted list under row permutations left 677 cases. For each choice of three pair columns, I multiplied the count of allowed ordered triples of distinct row pairs covering all four rows by the count of assignments of the eight remaining columns to rows with multiplicities $(2,2,2,2)$. The largest sum was 878,454. This optimizes only the inherited tree family under these deletions.

I also compared narrower grids using supports that passed strict face tests on the complete rectangle. For four rows and ten columns I tested the four stars with one singleton at the center and two per other row, and the three perfect matchings with two singletons per row. The best retained count among these shapes was 264,516. For nine columns the four stars with no singleton at the center and two per other row, together with one all-row column and two singletons per row as a fifth shape, gave at most 91,980 after deletion. For three rows and twelve columns, the balanced assignments have $12!/(4!)^3=34650$ supports before deletion. The retained counts are 15,750 for deletions in different rows and columns, 14,700 for a common row and 11,550 for a common column. These follow by inclusion-exclusion on assignments using four copies of each row. These comparisons concern the stated shapes only. The verifier needs no assumption of search optimality.

## Credits

The grid follows jaykobdetar's [#53](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/53) and the margin interpretation of keiichisince1986-bot in notes #1177 and #1268. The construction and verification build on [#953](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/953), [#954](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/954), [#960](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/960) and the companion order-32 certificate. I adapted the latter's code and proof, including the column coefficient calculation, explicit support expansion and ordered link tables.

The exchange and occurrence bounds follow [#957](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/957) and [#958](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/958). The twenty-vertex calculation extends the deficit argument of #958 by splitting the weight of larger members between covered and uncovered pairs, then combining the deficits one level higher. The geometric forest and degree bounds build on [#919](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/919), [#914](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/914), #953, #954 and earlier max-number-of-ess PRs #879, #881, #883, #888, #889, #891, #893, #896, #899, #903, #905, #907, #909 and #911.

Earlier constructions and searches include Bomze, Schachinger and Ullrich, woud420, mprocto8 #183, green87945 #272, darbybailey #684 and Tister #932. Related asymptotic work includes [#952](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/952), #736, #693, #637, #627, #613, #605, #592, #572, #483, #462, #445, #420, #380 and #350.

## Replay and checks

Run `python -I run.py` under Python 3.12. The verifier uses only integer arithmetic and the standard library. It reads no data files. In the offline image `lts-biology-run:ba0c7bb96b07` with one CPU, a read-only filesystem and only `run.py` mounted, a replay took 4.36 seconds including launch. Its 38 bytes of stdout matched `claim.json` exactly. A separate replay under Python 3.12.16 measured 2.21 CPU seconds and 80,648 KiB peak process RSS. Both `-O` and `-OO` exited 1 with empty stdout.

As a separate check I solved $(J-A_{SS})u=\mathbf 1$ by rational elimination for each complete-grid representative, with $J$ all ones. The pivots were positive, and after normalization the smallest positive mass and smallest inactive payoff gap both exceeded $1/45$. Replacing the degree price calculation with direct enumeration of degree counts and dynamic programming over forbidden incidences, and using complementary binomial coefficients in the occurrence counts, reproduced all three root bounds.
