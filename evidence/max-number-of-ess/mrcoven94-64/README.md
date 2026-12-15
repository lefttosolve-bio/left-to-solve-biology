# Finite ESS bounds for 62 strategies

For the [maximum ESS problem](https://lefttosolve.com/biology/p/max-number-of-ess), let $U_{62}$ be the maximum number of strict local maxima of $x^TAx$ on the probability simplex over rational symmetric matrices of order 62. We prove

$$70{,}657{,}490{,}650\le U_{62}\le 48{,}395{,}284{,}310{,}034{,}494.$$

The lower endpoint counts every ESS of an explicit symmetric integer matrix. It satisfies $70{,}657{,}490{,}650^{24}>15{,}120^{62}$. The upper endpoint is **89.602% below** the Sperner bound $\binom{62}{31}=465{,}428{,}353{,}255{,}261{,}088$, rounded to three decimal places. It covers every real symmetric game, including inactive payoff ties. The exact optimum remains open.

The grid has eighteen columns with three cells and two with four cells. Exact payoff tests exclude 4,612,657,190 of the 75,270,147,840 candidate supports. For the upper bound we save one first and one last pair occurrence per exchange, transfer weight at three successive depths and apply the sign restriction at depths 27 through 31.

For a symmetric payoff matrix, strict local maximality is equivalent to evolutionary stability, including at ties. In a feasible unit direction $v$ from $x$, the payoff change is $2t v^TAx+t^2v^TAv$. The ESS comparison with mutants on the ray requires $v^TAx\le0$ and, in case of equality, $v^TAv<0$. These conditions are necessary for a strict maximum. They also suffice uniformly in $v$. The feasible unit directions form a compact set, defined in the unit sphere by zero coordinate sum and nonnegative entries off the support. Near the directions of equality the quadratic coefficient stays negative. On the compact remainder the linear coefficient is bounded away from zero on the negative side, and the quadratic coefficient is bounded above.

## The 62 by 62 integer game

Number rows $0,\ldots,4$ and columns $0,\ldots,19$. Retain cell $(i,c)$ when mask $m_c$ has bit $2^i$, in increasing order of $5c+i$. The column masks are

$$(7,11,13,14,15,15,19,19,19,21,21,21,22,25,26,26,26,28,28,28).$$

Use $L=10^{10}$, $R=10^{15}$, $M=200LR^2$, $q=(3,3,3,3,4)$ and $d=(-1228,-965,-953,-1840,4986)$. Set the row and column targets to

$$T_i=\frac{q_i L+4(L/5-d_i)}{20L},\qquad D_c=\frac1{20}.$$

Give column $c$ its own type $m_c+32j$, where $j$ counts earlier columns with the same mask. The low five bits specify the retained rows. In payoff formulas below, use $m$ for this type, and write $t_c$ for the type of column $c$. For each type $m$, the table gives $h^m_{ij}$ in lexicographic order of pairs of retained rows and shifts $u^m_i$ in increasing order of retained rows. The corresponding tuples in the verifier’s `DATA` include zeros for absent rows and pairs.

| Type | Pair adjustments | Cell shifts |
| ---: | --- | --- |
| 7 | -70196, -77892, -77872 | 130779, 135823, -135823 |
| 11 | -73165, -80779, -85592 | 12222, 0, -3546 |
| 13 | -72642, -80418, -85468 | 135823, -125529, 118889 |
| 14 | -76299, -83125, -88943 | 135823, -129965, 117927 |
| 15 | -26967, 14179, -34581, 1195, -50228, -7245 | -14400, -84370, -135823, -123280 |
| 19 | -112896, -106858, -106070 | 135618, 135823, 135823 |
| 21 | -112491, -106652, -105627 | 135823, -112270, 135823 |
| 22 | -112097, -107046, -105233 | 134846, -112664, 135823 |
| 25 | -120700, -110963, -101869 | 119399, 135823, 123709 |
| 26 | -112548, -105722, -105021 | 112413, 135823, 112065 |
| 28 | -119570, -112782, -105173 | -129025, 135823, 111913 |
| 47 | 62363, 135823, 44682, 114917, 22987, 96486 | 135602, -23698, 135823, -135823 |
| 51 | -112896, -106858, -106070 | 135618, 135823, 135823 |
| 53 | -112491, -106652, -105627 | 135823, -112270, 135823 |
| 58 | -119548, -112722, -105021 | 118717, 135823, 112065 |
| 60 | -112696, -105832, -105021 | -135823, 135823, 112065 |
| 83 | -112896, -106858, -106070 | -205, 0, 0 |
| 85 | -112491, -106652, -105627 | 112270, -135823, 112270 |
| 90 | -119548, -112722, -105021 | -17106, 0, -23758 |
| 92 | -112696, -105832, -105021 | -135823, 135823, 112065 |

Put $P^m_{ii}=0$, $P^m_{ij}=P^m_{ji}=L+5h^m_{ij}$ for $i<j$ and $a_{ic}=MT_i+u^{t_c}_i$. Extend the pair adjustments by zero for pairs involving an absent row, as in the code. With brackets denoting indicators, define

$$A_{(i,c),(j,b)}=a_{ic}+a_{jb}-M[i=j]-(M+20P^{t_c}_{ij})[c=b].$$

The verifier builds this matrix and checks its dimension, integrality and symmetry. For a distribution $x$, let $r,s$ denote its row and column margins and put $B_{(i,c),(j,b)}=20P^{t_c}_{ij}[c=b]$ and $u_{ic}=u_i^{t_c}$. On the simplex,

$$x^TAx=\text{constant}-M(\|r-T\|^2+\|s-D\|^2)+2u^Tx-x^TBx.$$

Here $|u_{ic}|\le L/100$ and $0.99L\le P^m_{ij}\le1.01L$ for different retained rows. In particular $0\le B_{kl}\le 40L$.

### Tree flows and the margin estimate

Consider any tree on the five rows. Give each of its four edges a different labeled column retaining its two endpoints. Assign the other sixteen columns as singletons, $q_i$ to row $i$, respecting the masks. This defines a candidate support. The following construction proves feasibility at margins $T,D$ for every candidate. The enumeration below finds such candidates, so it also proves existence of a comparison distribution for the entire game.

In units of $1/(20L)$ give each singleton mass $L$. The remaining demand at row $i$ is $20LT_i-q_i L$. Root the tree at row zero. Process edges from the leaves upwards. On the edge from parent $i$ to child $j$, give the child its remaining demand $b$, give the parent $a=L-b$ and subtract $a$ from the parent's demand. The routine `layout` checks both masses exceed $L/10$ and the final root demand is zero. It tests every four-edge subset of the ten row pairs, keeping exactly the 125 connected ones by reachability. Each row tree gives a bipartite tree by subdividing its edges with their assigned columns and attaching the singletons. This tree has 25 vertices and 24 edges.

Let $y$ be a comparison distribution with these target margins. At any local maximum $x$ on the whole simplex, or on a candidate face with $y$ on the same face, the derivative towards $y$ is nonpositive. Thus

$$M(\|r-T\|^2+\|s-D\|^2)\le x^TBy-x^TBx+u^T(x-y)\le 50L.$$

Since $M\ge50LR^2$, each margin differs from its target by at most $1/R$. Each $T_i$ also differs from $T_i^0=(5q_i+4)/100$ by at most $1/20000$.

### Exhaustion of possible maxima

All margins are positive. A cycle in the bipartite support graph would give a two-sided motion alternating in sign on its edges and fixing both margins. Every cycle column contributes $40P^m_{ij}>0$ to the quadratic coefficient along this motion, contradicting local maximality.

In a connected component with row set $I$ and $b$ columns, the two sides have equal mass. Hence

$$\left|\sum_{i\in I} T_i^0-b/20\right|\le 2\cdot25/20000<1/100.$$

The difference is a multiple of $1/100$, so $5\sum_{i\in I}q_i+4|I|=5b$. Reducing modulo five forces $|I|$ to be divisible by five. Every component contains a row, hence the support is one tree with 24 edges. Its twenty columns have total excess degree four above degree one. At least sixteen are singletons. Row $i$ cannot hold $q_i+1$ singletons, because

$$(q_i+1)(1/20-1/20000)>T_i^0+2/20000.$$

Since $\sum_i q_i=16$, each row has exactly $q_i$ singletons, and the other four columns each have degree two. Contracting the split columns gives precisely a tree on the five rows.

### A unique interior maximum on every candidate face

For a vector on a bipartite tree, each entry is the difference between the sums of row and column margins on one side of the cut obtained by removing that edge, up to sign. All internal entries cancel. For any tangent vector $v$ with margins $r_v,s_v$, Cauchy-Schwarz gives

$$\|v\|^2\le24\cdot25(\|r_v\|^2+\|s_v\|^2).$$

The maximum absolute row sum of $B$ on the support is below $40L$, since at most two active cells share any column and the diagonal vanishes. Thus $M>40L\cdot24\cdot25$ gives strict negative curvature on the face. Compactness and strict concavity give a unique maximum there.

Apply the cut identity to its difference from the target flow. With $Y=20Lx$, every active entry of $Y$ differs from its prescribed flow by at most

$$\epsilon=25\cdot20L/R.$$

This is smaller than $L/10$, so the face maximum is interior. Its active payoffs are all equal.

### Exact inactive payoff signs

Multiply payoff differences by $L$. Within column $c$ of type $m$ the terms depending on the tested row $i$ are

$$v_i+Lu_i^m-\sum_jP^m_{ij}Y_{jc},\qquad v_i=LM(T_i-r_i).$$

All row potentials may be shifted by a common constant. Set $v_0=0$ by this convention. At a split column from parent $i$ to child $j$, active equality gives

$$v_j=v_i+L(u_i^m-u_j^m)+P^m_{ij}(Y_{ic}-Y_{jc}).$$

The routine `gaps` uses precomputed potential increments and column contributions for each edge and eligible label. It computes integer potentials $\widehat v$ with prescribed flows $a,b$ substituted for the two masses. Every root path has length at most four, so the error in each potential is at most $8(1.01L)\epsilon$. At each other retained row $k$ the computed gap relative to $i$ is

$$\widehat v_k-\widehat v_i+L(u_k^m-u_i^m)+P^m_{ij}b-P^m_{ki}a-P^m_{kj}b.$$

The error in this scaled difference is at most $(16+3)(1.01L)\epsilon<20L\epsilon<L$. Every computed split gap has absolute value greater than $400L$. At a singleton the computed inactive gap is at most the range of $\widehat v$ plus $2L^2/100$ minus $0.99L^2$. The range is checked below $0.9L^2$, and the same error bound applies. All singleton gaps are strictly negative. These estimates apply to every completion of a fixed tree and four split types, even though the shifts can change the stationary masses in the singleton columns.

A positive inactive gap permits a profitable inward direction. With all gaps negative, the only feasible directions of zero derivative lie in the face, where the curvature is strictly negative. This proves that a candidate gives exactly one ESS if all split gaps are negative and none otherwise.

### Choosing the payoff adjustments

One source of ties explains why both shifts and pair adjustments are useful. Start with $d,h,u$ all zero. Suppose a leaf $i$ joins a degree-two vertex $j$ in a column of type $m$, and $j$ joins $k$ in a column of type $n$. Suppose also that $m$ retains $k$. The target masses on the first edge in order $i,j$ are $4L/5,L/5$, and on the second in order $j,k$ they are $3L/5,2L/5$. The computed gap at $k$ in the first column is zero.

With the adjustments restored, the mass at $i$ becomes $4L/5-4d_i$, and the mass at $j$ on the second edge becomes $3L/5-4(d_i+d_j)$. Substituting in the gap formula, the coefficient of $L$ is

$$-4(3d_i+2d_j)+4(h^m_{ij}-h^m_{ik})-h^m_{jk}+h^n_{jk}+u_k^m-u_j^m+u_j^n-u_k^n.$$

In the search, we grouped supports by these conditions and used weighted linear optimization to favor negative coefficients on frequently occurring groups. This is only a way to select parameters. The verifier uses the full integer gap, including products of adjustments, and checks every unused retained row of every split column.

### Counting labeled supports

The routine `singleton_table` groups the twenty columns by mask. The payoff shifts do not affect the number of singleton assignments, so different types with equal masks share this calculation. Initially there is one way to leave them all free. For row $i$, choose $q_i$ free eligible columns and subtract their mask counts from the state. Equal masks occupy distinct positions in the list given to combinations. This counts unordered choices of labeled columns with the correct multiplicities. Every partial assignment in a state has the same number of transitions to any next state.

For final mask counts $k_i$ with four columns free and initial counts $n_i$, permutations within each mask act transitively on the $\prod_i\binom{n_i}{k_i}$ free sets. Divide the state's weight by this number to obtain the number of completions per labeled free set. The verifier checks exact division and positivity for all $\binom{20}{4}=4845$ sets.

For each row tree, take one eligible labeled column per edge. The union of the four column bits indexes the table. Collisions give fewer than four bits and are skipped. Test the payoff signs for each ordered tuple of four distinct eligible column labels for this tree. All completions of this tuple share these signs. There are 181,978 distinct cases across the trees. Each candidate identifies its tree edges, their labels and the unordered singleton assignments uniquely.

| Positive inactive gaps | Labeled split placements | Completed supports |
| ---: | ---: | ---: |
| 0 | 170,045 | 70,657,490,650 |
| 1 | 11,644 | 4,505,078,794 |
| 2 | 289 | 107,578,396 |
| Total | 181,978 | 75,270,147,840 |

### Direct integer checks on the matrix

For each tree the verifier finds an actual singleton assignment for one passing placement and solves its stationarity equations directly. Group the singleton cells of each row together and leave the eight split cells separate. This gives thirteen groups. For group totals $y$, put $F_{ig}=12/|g|$ on group $g$ and zero elsewhere. The distribution with equal masses in each group is $Fy/12$. Within a singleton group the terms depending on redistributing its fixed total are $2\sum u_i x_i-M\sum x_i^2$. Completing the square shifts the equal allocation by $(u_i-\bar u_g)/M$ at each cell. The gain on the affine space is independent of the group totals, so solving for those totals uses $A'=F^TA_{SS}F$.

With $b$ the last group, let $E$ have columns $e_i-e_b$ for all other groups. Write $y=e_b+Ev$. The system is

$$Hv=E^TA'e_b,\qquad H=-E^TA'E.$$

Bareiss elimination updates the upper triangle and augmented column by two by two determinants divided by the preceding leading minor, initially one. By the bordered minor identity the pivots are the leading minors. Positive pivots verify positive definiteness and every division checks its remainder. Back substitution recovers $(\det H)y$. Restoring the within-group shifts gives $z=12M(\det H)x$. The code checks the sum and exact support, equality of active entries of $Az$ and strict inequality at every inactive cell.

## Geometry for the upper bound

Now $A$ is arbitrary and symmetric. Write $Q(v)=v^TAv$. On the support face of a strict local maximum the first derivative in every tangent direction is zero and $Q$ is negative definite on that tangent space. Otherwise there is a flat or upward curving line. Strict concavity on the face precludes any other local maximum there, even on its boundary. Thus supports are unique and incomparable. For distinct maxima $x,y$ we also have $Q(y-x)>0$, since a quadratic with strict local maxima at both ends of a segment must curve upward.

Use the complements of supports as members of an antichain. A link at $P$ keeps members containing $P$ and removes $P$ from each. The points are still strict maxima on the simplex with the coordinates of $P$ fixed to zero. Taking subfamilies is always allowed. Restricting the available vertices for missing sets does not require any more coordinates to be fixed to zero.

### Ordering and separation

Call a family ordered if the points can be ordered so every nonempty positive combination of forward displacements has positive $Q$. This property passes to subfamilies and links since the same displacements are used. A singleton member makes the family ordered. Indeed, if there is another point, $Q$ on the sum-zero space has a positive direction and is negative definite on the codimension-one subspace tangent to that singleton's facet. Completing the square gives coordinates $Q=s^2-\|u\|^2$. Use a common origin and order by $s$. For every forward difference $s>\|u\|$, a condition preserved by positive combinations. Families of size at most one need no comparison.

Fix an interior point $y$ in the order, with missing set $S$. Every other point $x$ has positive total mass on $S$ by incomparability. Restrict $x-y$ to $S$ and divide by that mass to get a probability vector. The convex hull of the earlier vectors is disjoint from that of the later vectors. Otherwise subtract the earlier convex combination of the full normalized displacements from the later one. The result has positive $Q$ by the order, yet vanishes on $S$ and is tangent at $y$.

Strictly separate the two compact convex hulls, for example by the perpendicular bisector of a shortest segment joining them. Since the vectors have sum one, absorb the threshold into the linear functional. It is positive on earlier vectors and negative on later ones. Partition $S$ into $B,C$ by putting positive coefficients in $B$, negative coefficients in $C$ and assigning zeros arbitrarily. Both parts are nonempty. No earlier member contains $B$ and no later member contains $C$. At the first point take $B$ empty, $C=S$, and at the last take the reverse, using incomparability.

In particular singletons must be endpoints. Every link has at most two singleton members, so linking at one vertex shows the graph of pair members has maximum degree two. An interior pair has one vertex entering, absent from all earlier members, and one leaving, absent from all later members. If there is a singleton, reverse the order if necessary to put it first. The earliest edge of a hypothetical cycle is interior because a singleton precedes it and the rest of the cycle follows it. The other cycle edge at its leaving vertex would then occur later, a contradiction. Thus the pair graph is a forest in that case.

## Counting by weight

Put $N=62$. At depth $p=|P|$ assign each residual member of size $s$ the integer weight

$$W(p,s)=\frac{N!\,s!}{(p+s)!},\qquad 1\le s<N-p.$$

Initially every member has weight $N!$. For $s\ge2$ the identity $sW(p+1,s-1)=W(p,s)$ counts its weight by summing over all its vertex links.

The tables count members of size at least two on $m$ available vertices. For a fixed pair count $e$ we bound their total weight. The ordered table returns all such bounds indexed by $e$, and the general table returns their maximum, using the reduced weights at depths 28 through 30 defined below. Only realizable cases need to be covered. For $m<2$ or $p\ge N-2$ the weight is zero. Otherwise we include $eW(p,2)$ directly. All recursive links increase $p$ and decrease $m$.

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

We can save at least $h$ first charges, one per exchange. All possible pairs formed initially and newly created at exchanges are distinct, since an entering vertex has never appeared in the current sets. An exchange destroys $k-1$ pairs incident to the leaving vertex, which never returns. Here $k\ge3$.

1. At each exchange before the first large member reserve one destroyed pair. Such pairs never occur in large members. They are distinct by destruction time.
2. After the first large member, defer exchanges whose entering vertex occurs in no large member. Group the other exchanges by the first large member using their entering vertex.
3. At a member of size $s$ receiving a group of $d$ entrants, the $d(s-1)-\binom d2$ pairs meeting those entrants occur for the first time among large members. At the last large member none is charged as first. At an interior member with $|B|\ge2$ at most one is charged. Subtracting one still leaves at least $d$ unless $s=d=3$. Indeed for $d=1,2$ use $s\ge3$, and for $d\ge3$ use $s\ge d$. In the exceptional case take the first entrant of the three and pair it with the vertex leaving at the second exchange of this group. The first entrant is still present at that exchange, but has no prior occurrence in a large member. This destroyed pair never occurs in a large member. It supplies the missing unit.
4. If $B=\{w\}$ at an interior member, $w$ has never occurred earlier, including at a selected exchange. It is an original occupant outside the group. At most $d$ pairs are charged, leaving at least $d(s-2)-\binom d2$. This is at least $d$ for $s\ge4$ since $d\le s-1$, and also for $s=3,d=1$. For $s=3,d=2$ it gives one. Reserve also the pair of $w$ with the vertex leaving at the earlier group exchange. The slot of $w$ has never changed occupant, so this pair is destroyed there and never occurs in a large member.
5. All extra reservations in steps 3 and 4 have distinct destruction times after the first large member. Now for each deferred exchange choose one of its $k-1\ge2$ new pairs. None occurs in large members. At most one can have been reserved already. Its deferred entrant cannot be the first entrant of step 3 or the original occupant of step 4, so would have to be the leaving vertex, which leaves at most once. Thus an unreserved choice exists. The choices are distinct by creation time.

The first-use pairs in the groups are distinct across groups and separate from all reservations, which never occur in large members. Reversing the order gives the same saving for last charges. This subtracts $ht_2$ in ordinary weight units, with $t_2=0$ when absent. The resulting bound beyond pairs for $L\ge3$ is

$$\max\left(W(p,3),\ \sum_r D_rt_r-E-ht_2\right).$$

The routine `occurrences` caches this bound by depth, vertex count and exchange count. The ordered table also applies a vertex bound. At a vertex of pair degree $g$, the link of larger members avoids the $g$ neighbors. The incident pairs supply $g$ singleton witnesses. The order passes down even if $g=0$, so the score is the maximum entry of `ordered(p+1,m-1-g,g)`. Sum these scores by the degree calculation below, using this vertex bound alone at $p<18$ and the smaller of the vertex and occurrence bounds at $p\ge18$. This saves work at shallow depths.

### Retaining forbidden edges across several links

The routine `general(p,f)` counts weight on all $m=N-p$ remaining vertices. Besides the graph $G$ of actual pairs, keep a simple graph $F$ of $f$ forbidden pairs. It has two properties.

1. No current member contains an edge of $F$.
2. The link at either endpoint of each edge of $F$ is ordered.

Initially $F$ is empty. We discard it outside depths 28 through 32, which only weakens the requirements. The graphs are disjoint, so $e=|G|\le\min(m,\binom m2-f)$. For $m=3$ only pairs can contribute. Otherwise, for each vertex $v$ let $g,j$ be its degrees in $G,F$, respectively. To bound the contribution from larger members take their link at $v$.

* If $g>0$, the incident pairs become singleton witnesses. If $g=0$ and $j>0$, the second property of $F$ supplies the order. In both cases the larger members in this link avoid all $g+j$ neighbors by incomparability or the first property. Use the maximum of `ordered(p+1,m-1-g-j,g)` after the adjustment below. No forbidden edges need to be passed to this ordered calculation.
* If $g=j=0$, use the general child bound, called `free` in the code. All edges of $G\cup F$ survive the link. The old prohibitions still hold and incomparability forbids every actual pair in a larger member. Each endpoint of an edge of $G$ had an ordered link because that link included a singleton. For an endpoint of an edge of $F$ we already had an ordered link. Linking there and at $v$ commutes, and an order passes to subfamilies and links. This proves the second property for the whole union.

Normally we pass the union to the child, using `general(p+1,e+f)`. At depths 27, 28 and 29 we pass just $G$, using `general(p+1,e)`. This lets us identify the source of every forbidden edge for the next transfer. Consequently $F$ at depths 28, 29, 30, 31, 32 is a union of at most $1,1,1,2,3$ graphs of maximum degree two, respectively. Denote the corresponding number of graphs by $d_p$, taking it to be zero elsewhere. We allow $0\le j\le J=\min(f,2d_p)$ and put `width` equal to $J+1$.

### Transferring weight between two orders of linking

Let $\alpha_{27}=10/60$, $\alpha_{28}=18/60$, $\alpha_{29}=10/60$ and $\alpha_p=0$ at other depths. Define the target of `general(p,f)` for a family with forbidden graph $F$ as follows. Count pairs in full. For each member of size $s\ge3$, sum the usual $W(p+1,s-1)$ over its vertices, multiplying a summand by $1-\alpha_{p-1}$ if that vertex has positive forbidden degree $j$. This target is the ordinary weight except at depths 28 through 30. It is integral since the verifier checks divisibility by 60 at depths 29 through 31 for all child sizes at least two. The separate table `ordered` always bounds ordinary weight.

In bounding the target by child sums, vertices with $g=j=0$ can use the child target, subject to the compensation below. For $g+j>0$ use an ordered child. If the ordinary weight in that child is $x$ with $k$ child pairs, we count

$$x-\alpha_{p-1}[j>0]x+\alpha_p[g>0](x-kW(p+1,2)).$$

The subtraction implements precisely the current target. The addition compensates for taking reduced targets at the other children. In particular, at depths 28 and 29 a vertex with both degrees positive receives both adjustments. The addition uses the ordinary weight beyond pairs before any subtraction.

To check the compensation, fix $p$ in $\{27,28,29\}$ and one member $S$ of size $s\ge4$. A child discount arises by first linking at $v\in S$ with $g_v=j_v=0$ and then at $u\in S$ of positive forbidden degree in that child. At each of these depths the child forbidden graph is exactly the current $G$. Thus $g_u>0$ here. The discount is $\alpha_p W(p+2,s-2)$. For fixed $u$ there are at most $s-1$ choices of $v$. Linking first at $u$ adds

$$\alpha_p W(p+1,s-1)=(s-1)\alpha_p W(p+2,s-2),$$

which covers every such discount. Triples become child pairs and incur no child discount. This proves the recursion by backward induction. At depths 28 and 29 the subtraction for the incoming graph remains in force while the new addition covers the next depth. No summand is used twice for compensation.

The function `adjusted` forms the upper score $R_{gj}(k)$ from entry $x$ at index $k$ of `ordered(p+1,m-1-g-j,g)` by rounding the subtraction down in magnitude and the addition up. This is nondecreasing in integer $x$ at fixed $k$. For a vertex with $g=j=0$ whose link is known to be ordered, using ordinary weight also suffices since its contribution has no incoming subtraction. If the entire current family is ordered, the ordinary ordered bound covers its target directly.

### Allocating vertex degrees

Write $B_{gj}$ for `free` if $g=j=0$ and for $\max_k R_{gj}(k)$ otherwise in the general calculation. In the ordered calculation use the original child scores. The degree calculation applies both here and in the ordered recursion with $f=J=0$.

If $u$ vertices have actual degree two then the numbers of vertices of degrees zero, one and two are $m-2e+u$, $2e-2u$ and $u$. We have $\max(0,2e-m)\le u\le e$. A nonempty forest has at least two leaves, reducing the upper endpoint to $e-1$. The same reduction applies to any simple graph with one or two edges.

For integers $r,d$ with $d>0$ put $H_g=\max_j(dB_{gj}-rj)$ over the allowed range $0\le j\le J$. Since the forbidden degrees sum to $2f$, the weight beyond pairs is bounded by

$$\left\lfloor\frac{(m-2e)H_0+2eH_1+u(H_0-2H_1+H_2)+2fr}{d}\right\rfloor.$$

Take the larger endpoint value in $u$. For $f>0$ the function `allocation` tries the three slopes $(B_{gJ}-B_{g0})/J$ for $r/d$ and takes the smallest bound. When $f=0$, only $j=0$ is possible and no slope is needed. Each choice is valid separately. The ordered table uses $f=0$ and the same degree calculation.

## A sign restriction on triples

The additional bound in `sharp` is used at depths 27 through 31 with $m=N-p$ and $e\ge3$. We work in the current simplex after linking, so a pair or triple means a residual missing set. Call vertices incident to the pair graph $G$ nonisolates. Only the counted members are needed here.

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

Rank the negatives by decreasing absolute value and the nonnegatives by decreasing value. Break ties arbitrarily. Let $d$ of the $h$ negatives be leaves. Then $\max(0,h-b)\le d\le\min(a,h)$, and $H=b-(h-d)$ nonnegatives have degree two.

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

Use $r_v$ for each nonisolate's cap on nonexceptional triples and $k_v$ for the total number of triples through it. Let $D$ be the number of isolates with positive diagonal. The exceptional triples imply

$$\sum_{v\text{ nonisolated}}\max(0,k_v-r_v)\le 3a+4D.$$

Indeed each leaf can account for one exceptional triple contributing at most three incidences. Each positive-diagonal isolate accounts for at most two, each with at most two nonisolated vertices. Degree-two vertices cannot have exceptional triples at their own endpoints.

Put $Z=W(p+1,2)$. Choose $t=Z$ when $a=0$ and $t=\lfloor 3Z/4\rfloor$ otherwise. For $f=0$ use $w=0$. Otherwise try $w=\lfloor iZ/20\rfloor$ for $i=4\cdot60\alpha_{p-1}+j$ with $j=-4,0,4,\ldots,32$ at depths 28 through 30, and $i=11,12,10$ elsewhere. Any one choice works independently.

For $g=1,2$ and $0\le j\le J$, use the adjusted scores $R_{gj}(k)$ defined above. The index $k$ counts child pairs, exactly the triples at that vertex. The routine `ranked` computes

$$V_g(r)=\max_{j,k}\big(R_{gj}(k)+wj-t\max(0,k-r)\big)$$

over available indices. It first takes the maximum of $R_{gj}(k)+wj$ over $j$ at fixed $k$, then takes prefix maxima through $r$ to handle $k\le r$. A backward sweep takes the larger of the current prefix bound and $V_g(r+1)-t$. This covers every $k>r$ with its exact penalty, while the prefix already covers smaller indices.

With no leaves, `cycle_charge` maximizes $\sum_v V_2(r_v)$ by a short recurrence for each $h$. First use the formal baseline $n_l=l+1$ at every rank, even where the last rank must saturate. The negative cap is then $m-3-l$ and the nonnegative cap at rank $u$ is $\max(0,c-1+\min(h,\max(0,u-2)))$. A saturation at $l$ raises the negative cap by one. It changes the count $|\{l:n_l<u\}|$ only for $u=l+1$, if that rank exists, giving new cap $\max(0,c-1+l)$. Thus the two changes in $V_2$ give an additive gain $g_l$, with no overlap between different indices.

Let $A_l$ be the best total gain through rank $l$, starting with $A_{-1}=A_0=0$. Skipping $l$ gives $A_{l-1}$, while taking it gives $A_{l-2}+g_l$ because consecutive saturations are forbidden. Exclude the second option at $1$ and $P-1$ and the first option at $l=P$. The variables `prev,curr` store consecutive optima. Maximizing the baseline plus the final gain over $h$ covers all cycle cases.

With leaves, use the two lists from `leaf_caps` for each feasible $h,d$. For a list with $l$ leaves, start with the sum of $V_2$ and add the $l$ largest differences $V_1(r)-V_2(r)$ in the list, even when some are negative. Indeed these are the best possible changes when assigning $l$ ranks to leaves. Use $l=d$ on the negatives and $l=a-d$ on the nonnegatives. This permits every actual assignment. Maximize the combined sum over $h,d$. Call the resulting nonisolate bound $H$.

An isolate with $j>0$ has an ordered link by inheritance. An isolate with positive diagonal also has an ordered link, even when $j=0$. For these use the ordered score plus $4t$ to cover possible exceptions. All other isolates have $j=0$ and can use the unrestricted score. Thus a common isolate bound is

$$I=\max\left(\mathrm{free},\max_{0\le j\le J}\left(4t+wj+\max_k R_{0j}(k)\right)\right).$$

On summing, the forbidden degrees contributed $2fw$. The subtractions at nonisolates are at most $t(3a+4D)$, and the $D$ positive-diagonal isolates already supplied $4tD$. Hence the bound beyond pairs is

$$H+3at+cI-2fw.$$

For each degree count take the minimum of the price bounds from `charge_at` and the coarse bound below. The code may stop trying prices once the value including pairs is at most the running maximum, since further minimization cannot change that maximum. Add the pair weight, maximize over degree counts and include the ordered case with at most one positive eigenvalue. The initial running maximum in `sharp` includes the best bound already obtained for earlier pair counts in `general`. Including this value cannot change the final maximum. The routine `sharp` can skip a degree count if the sum of pair weight and $a\max_j B_{1j}+b\max_j B_{2j}+c\max_j B_{0j}$ is already covered by its running maximum. This coarse bound allows every vertex its best forbidden degree independently.

Finally `general` takes the smaller of the original degree bound and this refinement for each eligible pair count, then the maximum over pair counts. It skips the refinement when the original bound is already covered by an earlier count. All calls to child links increase depth, and the same-depth ordered case uses only the separate ordered recursion.

## Root calculation

A maximum of full support is the only maximum by strict concavity. Otherwise remove the $b$ singleton members and their vertices. Incomparability ensures that all other members avoid those vertices. Use `general(0)` when $b=0$ and the maximum of `ordered(0,62-b,b)` with the retained witnesses when $b=1,2$. Divide by $62!$, round down and add $b$.

| Singletons | Bound including singletons |
| --- | ---: |
| 0 | 48,395,284,310,034,494 |
| 1 | 610,013,189,594,217 |
| 2 | 401,285,617,610,321 |

Before rounding the zero-singleton value is $2{,}454{,}815{,}642{,}291{,}976{,}926{,}330{,}904{,}331/50{,}724{,}273{,}600$. These cases exhaust all possibilities. The upper argument uses strict negative curvature on the active face, nonpositive inward derivatives and positivity along displacements between distinct maxima. Equal inactive payoffs are allowed throughout.

## Credits

This certificate adapts the supplied order-60 proof and verifier [#1001](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1001). The order-61 calculation [#1002](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1002) supplied the column-dependent lower-bound method and grouped checks, building on order 57 [#998](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/998) and related to order 58 [#999](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/999). The proof of the exchange saving extends the order-59 reservation argument [#1000](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1000) to groups of three entrants. The order-60 upper calculation builds on the order-56 proof and verifier [#995](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/995). The adjacent calculations cover order 54 [#993](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/993) and order 55 [#994](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/994). The earlier order-53 certificate is [#990](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/990). The order-56 proof builds on order 52 [#987](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/987), which builds on order 50 [#986](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/986). The order-51 calculation [#988](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/988) also uses a recurrence for saturated prefixes. The transfer between consecutive links builds on the order-54 and order-56 calculations. Here we apply it three times and restart the forbidden graph at each transfer. The lower construction changes the grid, quotas and payoff parameters and checks every representative afresh.

The order-50 work in turn adapts the order-48 certificate [#983](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/983), moving both depth ranges up by one and caching the exchange bounds. Its complete-grid representative checks are the starting point for the lower proof. The neighboring order-49 certificate [#985](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/985) also uses five rows and payoff adjustments. Earlier finite certificates include order 47 [#982](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/982) and order 46 [#981](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/981).

The grid construction follows [jaykobdetar #53](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/53). The margin estimate, tree classification, face checks and ordered exchange use [#957](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/957). The separation, subset prices and joint degree method build on [#958](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/958) and [#960](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/960). The incomplete grids use [#962](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/962) and [#964](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/964). The sign restriction comes from [#963](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/963), the first and last large member calculation from [#967](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/967) and the degree split from [#968](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/968).

The proof and verifier adapt the order 38 certificate [#970](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/970), the row reward and exchange savings of [#969](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/969), and the cycle profiles of [#972](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/972). The order-40 proof and verifier [#973](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/973) are a basis of the upper bound, including inherited orders, accumulated forbidden edges and leaf assignments by rank. Order 41 is treated in [#974](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/974). The order-42 certificate is [#975](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/975). The order-44 proof and verifier appear in [#978](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/978). Neighboring orders 43 and 45 appear in [#977](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/977) and [#980](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/980).

The proof builds on the grid and joint degree work in [#954](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/954) and [#953](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/953), the singleton forest argument in [#919](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/919), and the earlier link bounds in [#914](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/914). The finite series includes #879 for geometric exclusions, #881 for forbidden pairs, #883 for surviving edges, #888 for degree allocation and refinements in #889, #891, #893, #896, #899, #903, #905, #907, #909 and #911. Other finite constructions include #183, #272, #684 and #932. Related growth work includes #350, #380, #420, #445, #462, #483, #572, #592, #605, #613, #627, #637, #693, #736 and [#952](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/952).

This work also draws on the earlier `max-number-of-ess` PRs in the same series.

## Replay

Run `python -I run.py` using Python 3.12. The verifier requires only the standard library and no other files. It rejects optimized execution because assertions are part of the proof. Its only output is

```json
{"interval": ["70657490650", "48395284310034494"]}
```

A separate upper calculation enumerated saturation patterns by bit masks and evaluated each rank score by direct maximization over both indices. It reproduced the root bound.

For the lower bound, an independent count using labeled column subsets reproduced all 4,845 singleton table entries. Solving the uncompressed face systems on all 24 active coordinates confirmed the 125 representative checks. A second enumeration decoded all length-three Prüfer words and recovered the prescribed split masses from tree cuts. Summing the comparisons across all 181,978 labeled split placements reproduced all three nonzero rows of the count table.

The offline one-CPU replay in `lts-biology-run:ba0c7bb96b07` mounted only `run.py` read-only. The command took 6.40 seconds including startup. Its 51 bytes of stdout matched `claim.json` exactly. A separate instrumented run under Python 3.12.16 used 1.35 CPU seconds and 15,184 KiB peak process RSS through the lower calculation, and 4.16 CPU seconds and 43,572 KiB through both calculations. With either `-O` or `-OO` the verifier exited with status 1 and empty stdout.
