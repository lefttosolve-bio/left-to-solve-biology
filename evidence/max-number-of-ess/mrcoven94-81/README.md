# Finite ESS bounds for 79 strategies

For the [maximum ESS problem](https://lefttosolve.com/biology/p/max-number-of-ess), let $U_{79}$ be the maximum number of strict local maxima of $x^TAx$ on the probability simplex over rational symmetric matrices of order 79. We prove

$$57{,}319{,}625{,}110{,}272\le U_{79}\le 4{,}324{,}520{,}582{,}780{,}371{,}828{,}152.$$

The lower endpoint counts all ESSs of one integer matrix. It satisfies $57{,}319{,}625{,}110{,}272^{24}>15{,}120^{79}$. The upper endpoint is **91.9549 percent below** the Sperner bound $\binom{79}{39}=53{,}753{,}604{,}366{,}668{,}088{,}230{,}810$, rounded to four decimal places. It covers every real symmetric game, including inactive payoff ties. The exact optimum remains open.

The game keeps four cells in column 7 and three in each of the other 25 columns, using zero-based indices. Solving 125 stationary systems on the full grid suffices to test all 61,381,557,455,556 candidate supports on the retained cells. Exactly 4,061,932,345,284 fail a payoff comparison. For the universal bound we transfer weight between successive links at five depths. A further link at each isolate limits how much weight needs to be paid back.

For a symmetric payoff matrix, strict local maximality is equivalent to evolutionary stability, including at ties. In a feasible unit direction $v$ from $x$, the payoff change is $2t v^TAx+t^2v^TAv$. The ESS comparison with mutants on the ray requires $v^TAx\le0$ and, in case of equality, $v^TAv<0$. These conditions are necessary for a strict maximum. They also suffice uniformly in $v$. The feasible unit directions form a compact set, defined in the unit sphere by zero coordinate sum and nonnegative entries off the support. Near the directions of equality the quadratic coefficient stays negative. On the compact remainder the linear coefficient is bounded away from zero on the negative side, and the quadratic coefficient is bounded above.

## An integer game with exactly 57,319,625,110,272 ESSs

Index the rows by $0,\ldots,4$ and the columns by $0,\ldots,25$. For column $c$, retain row $r$ when bit $2^r$ is set in mask $L_c$ in this list, in order.

$$ (13,13,13,13,14,14,14,15,19,19,19,21,21,22,22,22,25,25,25,25,26,26,26,26,28,28). $$

Order the 79 retained cells by $5c+r$. Define

$$L=10^7,\qquad M=26L\cdot10^8,\qquad q=(4,4,4,5,5),\qquad d=(32,31,20,-13,-70).$$

Let $h$ be symmetric, with entries above the diagonal in lexicographic pair order $(0,1),(0,2),\ldots,(3,4)$ given by

$$(25,45,-29,-76,31,-37,-97,-41,-57,253).$$

Put $P_{rr}=0$ and $P_{rs}=L+5h_{rs}$ for distinct rows. Write $u_r=M(Lq_r-4d_r)/(26L)$. With brackets denoting indicators, the matrix is

$$A_{(r,c),(s,j)}=u_r+u_s-M[r=s]-(M+P_{rs})[c=j].$$

The verifier constructs this matrix and the extension to all 130 cells, checks symmetry and verifies the restriction entry by entry.

### Why every maximum has a tree support

For a distribution $x$ on the retained cells let $R,C$ be its row and column margins. Set $T_r=(Lq_r+4L/5-4d_r)/(26L)$, let $D$ be uniform on the columns and put $B_{(r,c),(s,j)}=P_{rs}[c=j]$. Both targets sum to one. Because $MT_r-u_r$ is constant, on the simplex we have

$$x^TAx=\text{constant}-M(\|R-T\|^2+\|C-D\|^2)-x^TBx.$$

For a comparison distribution $y$, place mass $1/26$ in each column at the following row, in column order.

$$ (0,0,0,0,1,1,1,1,1,4,4,2,2,2,2,2,3,3,3,3,3,3,4,4,4,4). $$

In columns 7, 9, 11 and 16 keep $T_r-q_r/26$ at the indicated row $r$ and transfer the remainder to row 0. The verifier checks nonnegativity, containment in the retained cells and exact margins $T,D$ in units of $1/(26L)$.

At a local maximum the one-sided derivative toward $y$ is nonpositive. Since every entry of $B$ is between zero and $2L$, this gives

$$ M(\|R-T\|^2+\|C-D\|^2)\le x^TBy-x^TBx\le 2L. $$

Thus each margin differs from its target by at most $1/20000$. Each $T_r$ differs from $(5q_r+4)/130$ by at most another $1/20000$. All 31 vertices of the bipartite support graph occur. A cycle would admit a two-sided motion with alternating signs on its edges and both margins fixed. Each column on the cycle contributes $2P_{rs}>0$ to the quadratic coefficient of that motion, where $r,s$ are its two cycle rows. This contradicts local maximality.

For a connected component with row set $I$ and $b$ columns the masses on both sides are equal. Hence

$$\left|\sum_{r\in I}(5q_r+4)/130-b/26\right|\le 2\cdot31/20000<1/130.$$

The expression in absolute value is a multiple of $1/130$, so it vanishes. Reducing the numerator modulo five forces $5$ to divide $|I|$. Thus all rows are in one component and the graph is a tree with 30 edges.

At least 22 columns must be leaves, since only four edges are available beyond one per column. Row $r$ can have at most $q_r$ leaf columns, by the checked inequality

$$(q_r+1)(1/26-1/20000)>(5q_r+4)/130+2/20000.$$

As $\sum q_r=22$, each row attains its quota. The other four columns have degree two. Contract each to a pair of rows. These four distinct pairs form a tree on five rows. The routine `trees` enumerates every four-edge subset of the ten row pairs and tests reachability from row zero, finding 125 trees.

### Representative checks and the effect of deletions

Use the full 130-cell game. For each row tree take $q_r$ singleton columns at each row $r$ in increasing row order, followed by its four pair columns. Every candidate support can be obtained from one of these representatives by permuting columns. The verifier checks invariance of the full matrix under each adjacent column swap. These swaps generate every permutation, so they transport the face form, stationary distribution and payoff comparisons together. No symmetry of the retained game is needed.

For a representative support $S$ take its last index $b$. This lies in the last pair column. Group the other active indices as follows. The $q_r$ singleton columns of row $r$ form one group, and each remaining index in a pair column forms its own group. This gives twelve groups.

For each of the first five groups, fix one index $a$ and let $i$ run over its other indices. The verifier checks on all active coordinates that $A_{SS}(e_i-e_a)=-M(e_i-e_a)$. These seventeen independent differences span the subspace of within-group contrasts. The quadratic form there is $-M$ times the squared Euclidean norm. Its orthogonal complement in the face tangent space consists of directions constant in each group. The two spaces also have zero cross term under $A_{SS}$ by the eigenvector identity.

Let $E$ have one column $\sum_{i\in G}(e_i-e_b)$ for each group $G$. These columns form a basis of that complement by inspection of the entries off $b$. A distribution of the form $x=e_b+Ev$ is already stationary along the contrasts, since $x$ is constant in each group. Stationarity in the remaining directions is equivalent to

$$ Hv=E^TAe_b,\qquad H=-E^TAE. $$

The routine `verify` uses Bareiss elimination on the augmented matrix. The bordered minor identity gives each updated entry as a two by two determinant divided by the previous leading minor, initially one. Thus the diagonal pivots are the successive leading minors of $H$. Only the upper triangle and augmented column need updating by symmetry. All divisions check the remainder. Positive pivots prove positive definiteness of $H$ by Sylvester's criterion. Together with the seventeen contrast directions this gives strict concavity on the full face and at most one stationary point.

Back substitution gives $z=(\det H)x$ in integers. The code checks its sum, its exact positive support and equality of the active entries of $Az$. No inactive entry ties the active value. For each column it records a mask of the inactive rows whose payoff is higher. A representative may fail on the full grid. After a column permutation and restriction it gives an ESS exactly when all active cells survive and every higher-paying cell is deleted.

Indeed a surviving higher payoff gives a positive inward derivative. When all surviving inactive payoffs are lower, write a nearby distribution of outside mass $t>0$ as $(1-t)p+tq'$ with $p$ on the face near $x$ and $q'$ supported outside. The derivative at zero is $2((q')^TAp-p^TAp)$, uniformly negative for $p$ near $x$ by the strict gaps. The quadratic coefficient is uniformly bounded. Small positive $t$ therefore lowers payoff relative to $p$, and strict concavity handles the face itself.

### Counting placements

No singleton column has a higher-paying row. For each set of four labeled columns kept free for the pairs, form the tuple $C$ of the other 22 masks in column order. With remaining quotas $v$, remove the last mask $z$ to obtain $C'$ and compute

$$F(C,v)=\sum_{r:\ 2^r\text{ set in }z,\ v_r>0}F(C',v-e_r),\qquad F((),v)=[v=0].$$

The last column receives exactly one row, so the summands are disjoint and exhaustive. Equal tuples of remaining masks and quotas give the same count. Caching these counts retains the labels because the recurrence processes exactly one specified position at a time. The code packs $v$ into five base-eight digits, one per row. Subtraction affects only the chosen nonzero digit. The routine `singleton_table` stores the result for $v=q$ under the 26-bit mask of the four free columns. All $\binom{26}{4}=14{,}950$ entries are positive.

For each pair column of a representative, list the labeled columns whose masks contain the pair and avoid its higher-paying rows. For every choice of one column from each list, add the table entry for the union, using zero for missing keys. A collision produces fewer than four bits and contributes zero. Each assignment identifies the distinct tree edges and the singleton rows uniquely. Conversely the classification and payoff checks give one such assignment for every local maximum. Equal singletons introduce no factorial multiplier.

| Higher-paying cells on the full grid | Row trees | Candidate supports | Certified supports |
| ---: | ---: | ---: | ---: |
| 0 | 86 | 46,710,197,611,212 | 46,710,197,611,212 |
| 1 | 39 | 14,671,359,844,344 | 10,609,427,499,060 |
| Total | 125 | 61,381,557,455,556 | 57,319,625,110,272 |

The candidate support column counts all placements with the higher-payoff masks ignored. The verifier checks the tree split, both candidate subtotals and both certified subtotals. This establishes the exact count for the displayed matrix.

## Geometry for the upper bound

Now $A$ is arbitrary and symmetric. Write $Q(v)=v^TAv$. On the support face of a strict local maximum the first derivative in every tangent direction is zero and $Q$ is negative definite on that tangent space. Otherwise there is a flat or upward curving line. Strict concavity on the face precludes any other local maximum there, even on its boundary. Thus supports are unique and incomparable. For distinct maxima $x,y$ we also have $Q(y-x)>0$, since a quadratic with strict local maxima at both ends of a segment must curve upward.

Use the complements of supports as members of an antichain. A link at $P$ keeps members containing $P$ and removes $P$ from each. The points are still strict maxima on the simplex with the coordinates of $P$ fixed to zero. Taking subfamilies is always allowed. Restricting the available vertices for missing sets does not require any more coordinates to be fixed to zero.

### Ordering and separation

Call a family ordered if the points can be ordered so every nonempty positive combination of forward displacements has positive $Q$. This property passes to subfamilies and links since the same displacements are used. A singleton member makes the family ordered. Indeed, if there is another point, $Q$ on the sum-zero space has a positive direction and is negative definite on the codimension-one subspace tangent to that singleton's facet. Completing the square gives coordinates $Q=s^2-\|u\|^2$. Use a common origin and order by $s$. For every forward difference $s>\|u\|$, a condition preserved by positive combinations. Families of size at most one need no comparison.

Fix an interior point $y$ in the order, with missing set $S$. Every other point $x$ has positive total mass on $S$ by incomparability. Restrict $x-y$ to $S$ and divide by that mass to get a probability vector. The convex hull of the earlier vectors is disjoint from that of the later vectors. Otherwise subtract the earlier convex combination of the full normalized displacements from the later one. The result has positive $Q$ by the order, yet vanishes on $S$ and is tangent at $y$.

Strictly separate the two compact convex hulls, for example by the perpendicular bisector of a shortest segment joining them. Since the vectors have sum one, absorb the threshold into the linear functional. It is positive on earlier vectors and negative on later ones. Partition $S$ into $B,C$ by putting positive coefficients in $B$, negative coefficients in $C$ and assigning zeros arbitrarily. Both parts are nonempty. No earlier member contains $B$ and no later member contains $C$. At the first point take $B$ empty, $C=S$, and at the last take the reverse, using incomparability.

In particular singletons must be endpoints. Every link has at most two singleton members, so linking at one vertex shows the graph of pair members has maximum degree two. An interior pair has one vertex entering, absent from all earlier members, and one leaving, absent from all later members. If there is a singleton, reverse the order if necessary to put it first. The earliest edge of a hypothetical cycle is interior because a singleton precedes it and the rest of the cycle follows it. The other cycle edge at its leaving vertex would then occur later, a contradiction. Thus the pair graph is a forest in that case.

## Counting by weight

Put $N=79$. At depth $p=|P|$ assign each residual member of size $s$ the integer weight

$$W(p,s)=\frac{N!\,s!}{(p+s)!},\qquad 1\le s<N-p.$$

Initially every member has weight $N!$. For $s\ge2$ the identity $sW(p+1,s-1)=W(p,s)$ counts its weight by summing over all its vertex links.

The tables count members of size at least two on $m$ available vertices. For a fixed pair count $e$ we bound their total weight. The ordered table returns all such bounds indexed by $e$, and the general table returns their maximum, using the reduced weights at depths 36 through 40 defined below. Only realizable cases need to be covered. For $m<2$ or $p\ge N-2$ the weight is zero. Otherwise we include $eW(p,2)$ directly. All recursive links increase $p$ and decrease $m$.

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

The routine `occurrences` caches this bound by depth, vertex count and exchange count. The ordered table also applies a vertex bound. At a vertex of pair degree $g$, the link of larger members avoids the $g$ neighbors. The incident pairs supply $g$ singleton witnesses. The order passes down even if $g=0$, so the score is the maximum entry of `ordered(p+1,m-1-g,g)`. Sum these scores by the degree calculation below, using this vertex bound alone at $p<18$ and the smaller of the vertex and occurrence bounds at $p\ge18$. This saves work at shallow depths.

### Retaining forbidden edges across several links

The routine `general(p,f)` counts weight on all $m=N-p$ remaining vertices. Besides the graph $G$ of actual pairs, keep a simple graph $F$ of $f$ forbidden pairs. It has two properties.

1. No current member contains an edge of $F$.
2. The link at either endpoint of each edge of $F$ is ordered.

Initially $F$ is empty. We discard it outside depths 36 through 41, which only weakens the requirements. The graphs are disjoint, so $e=|G|\le\min(m,\binom m2-f)$. For $m=3$ only pairs can contribute. Otherwise, for each vertex $v$ let $g,j$ be its degrees in $G,F$, respectively. To bound the contribution from larger members take their link at $v$.

* If $g>0$, the incident pairs become singleton witnesses. If $g=0$ and $j>0$, the second property of $F$ supplies the order. In both cases the larger members in this link avoid all $g+j$ neighbors by incomparability or the first property. Use the maximum of `ordered(p+1,m-1-g-j,g)` after the adjustment below. No forbidden edges need to be passed to this ordered calculation.
* If $g=j=0$, use the general child bound, called `free` in the code. All edges of $G\cup F$ survive the link. The old prohibitions still hold and incomparability forbids every actual pair in a larger member. Each endpoint of an edge of $G$ had an ordered link because that link included a singleton. For an endpoint of an edge of $F$ we already had an ordered link. Linking there and at $v$ commutes, and an order passes to subfamilies and links. This proves the second property for the whole union.

At depths 35, 36, 37, 38 and 39 pass just $G$ to the free child, using `general(p+1,e)`. At depth 40 pass $G\cup F$ using `general(p+1,e+f)`. Elsewhere the child discards the graph. At depths 36 through 41 the forbidden degrees are therefore bounded by $2,2,2,2,2,4$ respectively. Intersect this bound with $f$ to get $J$ and use `width` equal to $J+1$.

### Transferring weight between two orders of linking

Set $(\alpha_{35},\alpha_{36},\alpha_{37},\alpha_{38},\alpha_{39})=(9,22,30,18,10)/32$, with $\alpha_p=0$ elsewhere. The target bounded by `general(p,f)` counts pairs in full. For each member of size $s\ge3$, sum $W(p+1,s-1)$ over its vertices, multiplying a summand by $1-\alpha_{p-1}$ when that vertex has positive forbidden degree. This target is integral because the verifier checks divisibility by 32 for the child weights at depths 37, 38, 39, 40 and 41. The ordered table always bounds ordinary weight.

Call a vertex free if $g=j=0$. Use the child target for its link. At other vertices use the ordered child bound $x$ at pair index $k$. Put $Z=W(p+1,2)$. The ordinary adjusted score $R_{gj}(k)$ is the ceiling of

$$ (1-\alpha_{p-1}[j>0])x + \alpha_p[g>0](x-kZ). $$

The first term applies the current discount. The second compensates for the discounts taken inside free children. Fix a member $S$ of size $s\ge4$ where $\alpha_p>0$. A child discount requires first linking at a free $v\in S$ and then at $u\in S$ of positive forbidden degree in that child. Its forbidden graph is exactly $G$, so $g_u>0$ here. Each such discount equals $\alpha_p W(p+2,s-2)$. Linking first at $u$ adds

$$\alpha_p W(p+1,s-1)=(s-1)\alpha_p W(p+2,s-2),$$

enough for every choice of $v$. Triples become pairs and incur no child discount. Thus the two terms account separately for incoming and outgoing transfers, including when both degrees are positive. At fixed $k$ this score is nondecreasing in $x$, so the ordered upper bound suffices. The function `adjusted` uses one ceiling on the net adjustment. The refinement below can reduce the second term by bounding the number of free choices for $v$.

If a free vertex has a known ordered link, we may also use its ordinary ordered bound since its incoming discount vanishes. If the current family itself is ordered, its ordinary ordered bound covers its target. This proves the induction step once the vertex scores are summed.

### Allocating vertex degrees

Write $B_{gj}$ for `free` if $g=j=0$ and for $\max_k R_{gj}(k)$ otherwise in the general calculation. In the ordered calculation use the original child scores. The degree calculation applies both here and in the ordered recursion with $f=J=0$.

If $u$ vertices have actual degree two then the numbers of vertices of degrees zero, one and two are $m-2e+u$, $2e-2u$ and $u$. We have $\max(0,2e-m)\le u\le e$. A nonempty forest has at least two leaves, reducing the upper endpoint to $e-1$. The same reduction applies to any simple graph with one or two edges.

For integers $r,d$ with $d>0$ put $H_g=\max_j(dB_{gj}-rj)$ over the allowed range $0\le j\le J$. Since the forbidden degrees sum to $2f$, the weight beyond pairs is bounded by

$$\left\lfloor\frac{(m-2e)H_0+2eH_1+u(H_0-2H_1+H_2)+2fr}{d}\right\rfloor.$$

Take the larger endpoint value in $u$. For $f>0$ the function `allocation` tries the three slopes $(B_{gJ}-B_{g0})/J$ for $r/d$ and takes the smallest bound. When $f=0$, only $j=0$ is possible and no slope is needed. Each choice is valid separately. The ordered table uses $f=0$ and the same degree calculation.

## A sign restriction on triples

The additional bound in `sharp` is used at depths 35 through 41 with $m=N-p$ and $e\ge3$. We work in the current simplex after linking, so a pair or triple means a residual missing set. Call vertices incident to the pair graph $G$ nonisolates. Only the counted members are needed here.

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

Rank the negatives by decreasing absolute value and the nonnegatives by decreasing value. Break ties arbitrarily.

For the first $l$ negatives the sum of degrees is at least $E_l=l+\max(0,l-a)$, since there are only $a$ leaves. Every neighbor has value strictly above the absolute value of negative number $l$. Each neighbor can serve at most two edges. If $l>a$, some negative in this prefix has two distinct neighbors. Consequently at least

$$n_l=\max\left(1+[l>a],\left\lceil E_l/2\right\rceil\right)$$

nonnegatives exceed this threshold. These lower bounds are nondecreasing, so checking $n_h\le P$ suffices when $h>0$.

By the claim, in nonexceptional triples the possible partners of negative number $l$ are limited to the other negatives, the last $P-n_l$ nonnegatives and the isolates. Nonnegative number $r$ can use only negatives with $n_l<r$ and the isolates. The code forms these respective bounds on partner counts,

$$h-1+P-n_l+c,\qquad |\{l:n_l<r\}|+c.$$

For each nonisolate, the triples through it give edges in a forest in its link because it has a singleton witness. Restricting to nonexceptional triples preserves the forest. With at most $z$ partners this gives at most $\max(0,z-1)$ edges. This gives the caps $r_v=\max(0,z-1)$ on nonexceptional triple counts in each of the two rank lists.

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

Use $r_v$ for each nonisolate's cap on nonexceptional triples and $k_v$ for the total number of triples through it. Let $D$ be the number of isolates with positive diagonal and $d_v$ the number of exceptional triples through nonisolate $v$. Counting their incidences gives

$$\sum_{v\text{ nonisolated}}\max(0,k_v-r_v)\le \sum_{v\text{ nonisolated}} d_v\le 3a+4D.$$

Indeed each leaf can account for one exceptional triple contributing at most three incidences. Each positive-diagonal isolate accounts for at most two, each with at most two nonisolated vertices. Degree-two vertices cannot have exceptional triples at their own endpoints.

Put $Z=W(p+1,2)$. With no leaves take $t=\lfloor 6Z/5\rfloor$. With leaves take $t=\lfloor 4Z/5\rfloor$. For $f=0$ use $w=0$. Otherwise try $w=\lfloor iZ/20\rfloor$. For $v=32\alpha_{p-1}>0$ use $i=5v,10v$. When $v=0$ use $i=11$. Each price is valid separately.

### Limiting the compensation by exchanges

At a nonisolate $u$ with $g=1$ or $2$, write $r=r_u$, $k=k_u$, and let $d$ be the number of exceptional triples through it. The rank argument supplies a set of at most $r+1$ vertices containing every possible nonexceptional partner and **all isolates**. This holds even when the partner count is zero, since the cap was truncated at zero. In particular the set contains every free vertex. Intersect it with the vertices available for the larger members of the link at $u$.

The $k-d$ nonexceptional triples yield pair members of that ordered link. The $g$ singleton witnesses occupy endpoints, so at least $k-d+g-2$ of these pairs are interior. Select all such interior pairs for exchanges. Each lies entirely in the partner set. Every child member of size at least three can contain at most

$$r+1-(k-d+g-2)=r+d+3-g-k$$

vertices from that set. Indeed, within the set omit the entering vertices initially and replace each leaving vertex by its entering vertex in order. The same argument as for the ordered table works with only these selected pairs. At every position the intersection with the partner set must fit the current slots. This also covers a negative lower bound on the number of exchanges.

Write $R=r+d$. We have $k\le R$ by the forest bound. For a parent member of size $s\ge4$ the fraction of its $s-1$ other vertices that are free is at most

$$\eta_g(R,k)=\min(3,c,R+3-g-k)/3.$$

Here $c=m-e-a/2$ counts all isolates, including all free vertices. Consequently in the adjusted score we may multiply the compensation term by $\eta_g(R,k)$ before taking the ceiling. This pays for all the free choices in the two-link calculation. Two additional estimates below bound the same term. We allow $R$ to stop at $m-1$, since $k\le m-1-g$ and at $R=m-1$ the slot constraint no longer reduces the compensation. If this truncation is used, $R-r\le d$ still holds.

### Pricing sides by their numbers of isolates

Fix the ordered child at a nonisolate $u$ of the parent pair graph. Write $Y=x-kZ$ for its weight beyond pairs, first using actual weight for $x$. A child member $T$ of size $s\ge3$ with $r$ parent isolates requires compensation at most $\alpha_p(r/s)W(p+1,s)$. Indeed only free vertices can induce a discount in the opposite order, and a particular choice costs $\alpha_p W(p+2,s-1)$. Let $B_*$ be six times the weight to be compensated before multiplication by $\alpha_p$. The exchange bound gives $B_*\le 6\eta_g(R,k)Y$.

We can also count the compensation one isolate at a time. Put $m=N-p$. In the ordered link at $u$ there are at most $m-1-g-j$ available vertices. For a particular parent isolate $v$ still available, take just the members of size at least three containing $v$, then remove $v$. The resulting family is ordered by inheritance, has sizes at least two and uses at most $m-2-g-j$ vertices. Its ordinary weight is exactly the sum of $W(p+1,s)/s=W(p+2,s-1)$ over these members before removal. We may omit all singleton witnesses. An unavailable isolate contributes zero. Thus

$$B_*\le 6c\max\big(\texttt{ordered}(p+2,m-2-g-j,0)\big).$$

The two possible orders of linking need no extra multiplicity here. Each occurrence is indexed by the choice of $v$ and the child member that contains it.

For a third estimate fix $d$ between zero and four, independent of the exceptional count used above. Allow $dY$ toward $B_*$. For each member it suffices to cover the remaining positive part of

$$ (6r/s-d)W(p+1,s). $$

Use a universe of $M'=N-p-2$ vertices obtained by removing $u$ and one of its pair neighbors. All $c$ isolates remain. Every child member of size at least three lies in this universe by incomparability. Separate its two sides as in the ordered proof. If the first side has $a'$ isolates and $b'$ other vertices, its type is $(a',b')$. The set itself has its first occurrence here. The other side, of type $(u',v')$, has its last occurrence here. This also works for empty sides at endpoints. Thus the capacity in each direction for type $(a',b')$ is at most

$$ n(a',b')=\binom{c}{a'}\binom{M'-c}{b'}. $$

The routine `excess` assigns a nonnegative integer price $y_{a'b'}$ for both directions. Whenever $r=a'+u'\le c$, $b'+v'\le M'-c$, $s=r+b'+v'\ge3$ and $6r>ds$, it checks

$$ y_{a'b'}+y_{u'v'}\ge \left\lceil(6r-ds)W(p+1,s)/s\right\rceil. $$

For $d>0$, a positive deficit implies $b'+v'<(6-d)c/d$, so the code may omit types with second index above $\lfloor(6-d)c/d\rfloor$. In reverse lexicographic order of $(n(a',b'),a',b')$, choose the least nonnegative price sufficient for every already priced partner and for pairing the type with itself. Every required constraint is checked when the later price is chosen. The bounds on occurrences therefore give

$$ B_*\le dY+2\sum_{a',b'}n(a',b')y_{a'b'}. $$

For $1\le c\le18$ try $d=3,4$, adding $d=0,1,2$ when $c\le10$. Use the minimum of these bounds, the separate isolate link bound and the exchange bound. The argument for this minimum applies to every actual family. Each bound is nondecreasing in $Y$, so the ordered upper estimate for $x$ can be substituted. The adjusted score $R_{gj}(k,R)$ is the ceiling of $(1-\alpha_{p-1}[j>0])x+\alpha_p B_*/6$ with this upper estimate for $B_*$. The code uses denominator 192. Outside the ranked calculation it uses the original unrestricted compensation. The value 19 in the code skips the two additional estimates and permits the full three units in the isolate count restriction.

### Maximizing over ranks

For each $R$ let $P_g(R)$ maximize $R_{gj}(k,R)+wj$ over allowed $j,k$ with $k\le R$. The routine `ranked` first forms prefix maxima ignoring the slot bound $R+3-g-k$ but retaining the isolate count and the two-type prices. Within the range of the $j=0$ row only $k=R$ for $g=1$, or $k=R-1,R$ for $g=2$, can require a further reduction. Replace those scores using the slot bound and keep the maximum for the shorter prefix. Descending order preserves that shorter prefix until it is used. Beyond the range of the row simply omit the slot bound, a relaxation.

Finally use

$$V_g(r)=\max_{r\le R<m}\{P_g(R)-t(R-r)\}.$$

A backward sweep takes the maximum of $P_g(r)$ and $V_g(r+1)-t$ where the latter exists. For the actual vertex this bounds its required contribution plus $wj$ minus $td$. The sum of these exceptional incidence counts $d$ is at most $3a+4D$ by the same endpoint count above, including exceptions at vertices whose total triple count is already within their cap.

With no leaves, `cycle_charge` maximizes $\sum_v V_2(r_v)$ by a short recurrence for each $h$. First use the formal baseline $n_l=l+1$ at every rank, even where the last rank must saturate. The negative cap is then $m-3-l$ and the nonnegative cap at rank $u$ is $\max(0,c-1+\min(h,\max(0,u-2)))$. A saturation at $l$ raises the negative cap by one. It changes the count $|\{l:n_l<u\}|$ only for $u=l+1$, if that rank exists, giving new cap $\max(0,c-1+l)$. Thus the two changes in $V_2$ give an additive gain $g_l$, with no overlap between different indices.

Let $A_l$ be the best total gain through rank $l$, starting with $A_{-1}=A_0=0$. Skipping $l$ gives $A_{l-1}$, while taking it gives $A_{l-2}+g_l$ because consecutive saturations are forbidden. Exclude the second option at $1$ and $P-1$ and the first option at $l=P$. The variables `prev,curr` store consecutive optima. Maximizing the baseline plus the final gain over $h$ covers all cycle cases.

With leaves, `leaf_caps` uses only the largest $h$ satisfying $\min(2P,P+b)\ge e$ and either $h=0$ or $n_h\le P$, where $P=a+b-h$. Both tests become harder as $h$ increases. To see why this suffices, allow the $a$ leaves to occupy any ranks across the two lists. Increase the formal number of negatives from $k-1$ to $k$ and write $P=a+b-k$ for the new number of nonnegatives. The old negative caps stay fixed because their formula is $\max(0,m-2-n_l)$. The first $P$ nonnegative caps cannot decrease since their counts of eligible negatives can only rise. The discarded last nonnegative has cap at most $\max(0,c+k-2)$. The new negative has cap

$$\max(0,m-2-n_k)\ge\max(0,m-2-P)=\max(0,c+k-2).$$

Assign the discarded rank's degree to the new rank. The code checks that both arrays $V_1,V_2$ are nondecreasing, so this change cannot lower the sum. Repeating proves the reduction without assuming the final sign pattern is realizable. For the resulting combined list, sum $V_2$ and add the $a$ largest differences $V_1(r)-V_2(r)$, even if some are negative. This maximizes over assignments of exactly $a$ leaves. Denote the nonisolate bound in either case by $H$.

An isolate with $j>0$ has an ordered link by inheritance. An isolate with positive diagonal also has an ordered link, even when $j=0$. For these use the ordered score plus $4t$ to cover possible exceptions. All other isolates have $j=0$ and can use the unrestricted score. Thus a common isolate bound is

$$I=\max\left(\mathrm{free},\max_{0\le j\le J}\left(4t+wj+\max_k R_{0j}(k)\right)\right).$$

On summing, the forbidden degrees contributed $2fw$. The subtractions at nonisolates are at most $t(3a+4D)$, and the $D$ positive-diagonal isolates already supplied $4tD$. Hence the bound beyond pairs is

$$H+3at+cI-2fw.$$

For each degree count take the minimum of the price bounds from `charge_at` and the coarse bound below. The code may stop trying prices once the value including pairs is at most the running maximum, since further minimization cannot change that maximum. Add the pair weight, maximize over degree counts and include the ordered case with at most one positive eigenvalue. The initial running maximum in `sharp` includes the best bound already obtained for earlier pair counts in `general`. Including this value cannot change the final maximum. The routine `sharp` can skip a degree count if the sum of pair weight and $a\max_j B_{1j}+b\max_j B_{2j}+c\max_j B_{0j}$ is already covered by its running maximum. This coarse bound allows every vertex its best forbidden degree independently.

Finally `general` takes the smaller of the original degree bound and this refinement for each eligible pair count, then the maximum over pair counts. It skips the refinement when the original bound is already covered by an earlier count. All calls to child links increase depth, and the same-depth ordered case uses only the separate ordered recursion.

## Root calculation

A maximum of full support is the only maximum by strict concavity. Otherwise remove the $b$ singleton members and their vertices. Incomparability ensures that all other members avoid those vertices. Use `general(0)` when $b=0$ and the maximum of `ordered(0,79-b,b)` with the retained witnesses when $b=1,2$. Divide by $79!$, round down and add $b$.

| Singletons | Bound including singletons |
| --- | ---: |
| 0 | 4,324,520,582,780,371,828,152 |
| 1 | 2,325,870,645,711,913,134 |
| 2 | 1,440,103,564,881,593,425 |

Before rounding the zero-singleton value is $102{,}410{,}626{,}602{,}791{,}610{,}057{,}345{,}837{,}597{,}622{,}699/23{,}681{,}382{,}627{,}840$. These cases exhaust all possibilities. The upper argument uses strict negative curvature on the active face, nonpositive inward derivatives and positivity along displacements between distinct maxima. Equal inactive payoffs are allowed throughout.

## Credits

This proof and verifier adapt the supplied order-75 certificate [#1021](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1021). The new game uses 26 columns, a four-cell column, different quotas and a new comparison distribution. The upper bound shifts the transfer and incidence depths by two and uses two choices of the price index when the preceding transfer is positive. Orders 72 to 74 appear in #1018, #1019 and #1020. The order-75 work builds on order 71 [#1017](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1017). The order-71 certificate builds on order 66 [#1010](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1010). Neighboring orders 67, 68, 69 and 70 appear in #1011, #1012, #1013 and #1016. The order-66 certificate adapts the order-63 certificate [#1006](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1006). Related calculations for orders 62, 64 and 65 appear in #1005, #1007 and #1008 respectively. The order-63 work builds on order 60 [#1001](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1001). Neighboring orders 57, 58, 59 and 61 appear in #998, #999, #1000 and #1002 respectively. The asymptotic calculation #996 addresses a different question. The order-60 proof and verifier build on the order-56 work [#995](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/995). The adjacent calculations cover order 54 [#993](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/993) and order 55 [#994](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/994). The earlier order-53 certificate is [#990](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/990). The order-56 proof builds on order 52 [#987](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/987), which builds on order 50 [#986](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/986). The order-51 calculation [#988](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/988) also uses a recurrence for saturated prefixes. The transfer between consecutive links builds on the order-54 and order-56 calculations.

The order-50 work in turn adapts the order-48 certificate [#983](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/983), moving both depth ranges up by one and caching the exchange bounds. Its complete-grid representative checks are the starting point for the lower proof. The neighboring order-49 certificate [#985](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/985) also uses five rows and payoff adjustments. Earlier finite certificates include order 47 [#982](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/982) and order 46 [#981](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/981).

The grid construction follows [jaykobdetar #53](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/53). The margin estimate, tree classification, face checks and ordered exchange use [#957](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/957). The separation, subset prices and joint degree method build on [#958](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/958) and [#960](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/960). The incomplete grids use [#962](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/962) and [#964](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/964). The sign restriction comes from [#963](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/963), the first and last large member calculation from [#967](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/967) and the degree split from [#968](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/968).

The proof and verifier adapt the order 38 certificate [#970](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/970), the row reward and exchange savings of [#969](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/969), and the cycle profiles of [#972](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/972). The order-40 proof and verifier [#973](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/973) are a basis of the upper bound, including inherited orders, accumulated forbidden edges and leaf assignments by rank. Order 41 is treated in [#974](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/974). The order-42 certificate is [#975](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/975). The order-44 proof and verifier appear in [#978](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/978). Neighboring orders 43 and 45 appear in [#977](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/977) and [#980](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/980).

The proof builds on the grid and joint degree work in [#954](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/954) and [#953](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/953), the singleton forest argument in [#919](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/919), and the earlier link bounds in [#914](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/914). The finite series includes #879 for geometric exclusions, #881 for forbidden pairs, #883 for surviving edges, #888 for degree allocation and refinements in #889, #891, #893, #896, #899, #903, #905, #907, #909 and #911. Other finite constructions include #183, #272, #684 and #932. Related growth work includes #350, #380, #420, #445, #462, #483, #572, #592, #605, #613, #627, #637, #693, #736 and [#952](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/952).

This work also draws on the earlier `max-number-of-ess` PRs in the same series.

## Replay and cross-checks

Run `python -I run.py` under Python 3.12 with no auxiliary files. All arithmetic in the verifier is integral. Optimization flags disable assertions, so the program exits with status 1 under either `-O` or `-OO` before calculating a bound. Its normal output is

```json
{"interval": ["57319625110272", "4324520582780371828152"]}
```

An independent check generated the 125 trees using length-three Prüfer words. It solved $A_{SS}u=\mathbf{1}$ on all 30 active coordinates by integer row operations, normalized each solution with rational arithmetic and checked the positive masses and all 130 payoff comparisons. For counting, it grouped columns by mask, assigned the four edges to mask types with falling factorial multiplicities and multiplied the remaining singleton polynomials $\sum_{r:2^r\text{ set in }z} X_r$ in two groups. Extracting the coefficient of $\prod_r X_r^{q_r}$ reproduced both candidate and both certified subtotals.

For the upper bound we ran a second calculation with every admissible negative count in the cases with leaves. We also maximized the ranked scores directly over the allowed pair counts, forbidden degrees and enlarged caps. All 1,007 cached ranked calculations agreed with the prefix and backward sweeps, and the unrounded root value was unchanged.

In the offline one-CPU Docker image `lts-biology-run:ba0c7bb96b07`, with only `run.py` mounted, two replays took 10.85 and 8.74 seconds including startup. Both produced exactly the 59 bytes in `claim.json`. Both optimization flags gave status 1 and empty stdout. A separate instrumented run under Python 3.12.16 used 0.84 CPU seconds and 45,256 KiB peak RSS through the lower bound, and 5.78 CPU seconds and 62,340 KiB peak RSS overall.
