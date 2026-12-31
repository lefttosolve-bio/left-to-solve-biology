# Finite ESS bounds for 111 strategies

For the [maximum ESS problem](https://lefttosolve.com/biology/p/max-number-of-ess), let $U_{111}$ be the largest number of evolutionarily stable strategies of a rational symmetric payoff matrix of order 111. We prove

$$30{,}194{,}495{,}262{,}193{,}144{,}320\le U_{111}\le 11{,}032{,}257{,}166{,}768{,}594{,}007{,}512{,}350{,}455{,}025.$$

The integer matrix below has **exactly 30,194,495,262,193,144,320 ESSs**. Its count raised to the 24th power exceeds $15120^{111}$. The universal upper bound is **94.350979% below** $\binom{111}{55}=195{,}295{,}022{,}443{,}578{,}894{,}680{,}165{,}266{,}232{,}892$, rounded to six decimal places. It applies to all real symmetric payoff matrices, including games with inactive payoff ties. The exact value of $U_{111}$ remains open.

We combine the 54-cell grid from the order-104 and order-105 work with the 57-cell grid of #998. For the upper bound we use the order-107 recursion with a stronger count of unused pairs. Grouping entrants by their first large member reveals additional pairs destroyed while those entrants wait. We also enlarge the set of possible partners to include the endpoints of every exceptional exchange, so even with exceptions we can count exchanges inside that set. A transfer above one is used for a limited range of pair counts.

For symmetric payoffs, evolutionary stability is equivalent to strict local maximality. For a feasible unit direction $v$ from $x$, the payoff change at distance $t$ is $2t v^TAx+t^2v^TAv$. The ESS comparison with mutants on this ray requires $v^TAx\le0$ and, in case of equality, $v^TAv<0$. These conditions are necessary for a strict maximum. They suffice uniformly in $v$ because the feasible unit directions form a compact set, defined on the sphere by zero coordinate sum and nonnegative entries off the support. Near directions of equality the quadratic coefficient stays negative. On the compact remainder the linear coefficient is strictly negative and bounded away from zero, and the quadratic coefficient is bounded above.

## The matrix and the mass split

Take $A=\operatorname{diag}(A_1,A_2)$ with zero cross entries, where the blocks have sizes 54 and 57. The verifier checks that all entries within each block are strictly negative. Thus each block has strictly negative objective throughout its simplex.

For normalized distributions $x,y$ in the respective blocks write their values as $-a,-b$, so $a,b>0$. A point $(t x,(1-t)y)$ has value

$$-at^2-b(1-t)^2=-\frac{ab}{a+b}-(a+b)\left(t-\frac{b}{a+b}\right)^2.$$

Neither endpoint can maximize locally, even if the absent distribution is chosen arbitrarily. In the interior the normalized distributions and the split vary continuously with the point. At a strict local maximum each normalized distribution must maximize strictly in its own block by varying it alone. The split must also equal $b/(a+b)$. Conversely, near a pair of strict maxima, changing either distribution strictly decreases its block value, with positive coefficient for every interior split. With both distributions fixed, any change from the optimal split strictly decreases the value. This proves a bijection.

### Two grids with five rows

In each block use five rows $0,\ldots,4$ and $w$ columns $0,\ldots,w-1$. Retain cell $(i,c)$ when mask $m_c$ has bit $2^i$ set, numbering retained cells in increasing order of $5c+i$. Use the parameters $L=10^{12}$, $R=10^{18}$, $M=10wLR^2$. The target margins are

$$T_i=\frac{(5q_i+4)L/5-4d_i}{wL},\qquad D_c=\frac{1}{w}.$$

Here $q_i$ counts the columns occupied by row $i$ alone in a candidate support. Each table lists $h^m_{ij}$ in lexicographic order of pairs of retained rows $i<j$ and $u^m_i$ in increasing order of retained rows.

#### Block of order 54

$w=18$, $q=(2, 3, 3, 3, 3)$, $d=(-6775, -1650, 2975, 5725, -275)$. The masks in column order are

$$(7, 7, 13, 13, 14, 14, 14, 21, 21, 22, 22, 25, 25, 26, 26, 26, 26, 28).$$

| Mask | Pair adjustments | Cell shifts |
| ---: | --- | --- |
| 7 | -166500, -74750, -69625 | -200000, -188500, 200000 |
| 13 | -163250, -148375, -151500 | -200000, -200000, -151500 |
| 14 | -200000, -200000, -200000 | -200000, -200000, -200000 |
| 21 | -123821, -145196, -116500 | -198893, -135321, -200000 |
| 22 | -187625, -193625, -189000 | -200000, -200000, -192179 |
| 25 | -122714, -144089, -125839 | -200000, -144661, -200000 |
| 26 | -194000, -200000, -189875 | -200000, -200000, -191304 |
| 28 | -200000, -200000, -200000 | -200000, -200000, -181179 |

#### Block of order 57

$w=19$, $q=(3, 3, 3, 3, 3)$, $d=(1566, -699, -4209, 2706, 636)$. The masks in column order are

$$(7, 13, 13, 13, 13, 14, 14, 19, 19, 19, 21, 21, 22, 25, 26, 26, 26, 26, 28).$$

| Mask | Pair adjustments | Cell shifts |
| ---: | --- | --- |
| 7 | 33150, 29235, 15105 | 22020, -38265, -42000 |
| 13 | -18165, -8160, -8565 | -42000, -42000, -33540 |
| 14 | 2865, 27765, 27270 | -42000, -33495, 42000 |
| 19 | -33255, -34590, -34185 | -42000, -35880, -42000 |
| 21 | 3315, 7530, -8145 | 120, -21360, -42000 |
| 22 | 15285, 36765, 30240 | -38445, -42000, 18945 |
| 25 | -42000, -38770, -36030 | -16620, -42000, -20800 |
| 26 | -15135, -16065, -8850 | -42000, -42000, -37440 |
| 28 | -9765, -4725, -4290 | -24540, -42000, -42000 |

### Payoffs in either block

Put $P^m_{ii}=0$, $P^m_{ij}=P^m_{ji}=L+5h^m_{ij}$ for $i<j$ and $a_{ic}=MT_i+u^{m_c}_i$. Extend the pair adjustments by zero for pairs involving an absent row, as in the code. With brackets denoting indicators, for block $t=1,2$ define

$$ (A_t)_{(i,c),(j,b)}=-M+a_{ic}+a_{jb}-M[i=j]-(M+wP^{m_c}_{ij})[c=b].$$

Since $wL$ divides $M$, all row rewards are integers. The verifier builds this matrix and checks its dimension, integrality and symmetry. For a distribution $x$, let $r,s$ denote its row and column margins and put $B_{(i,c),(j,b)}=wP^{m_c}_{ij}[c=b]$ and $u_{ic}=u_i^{m_c}$. On the simplex,

$$x^TA_t x=\text{constant}-M(\|r-T\|^2+\|s-D\|^2)+2u^Tx-x^TBx.$$

Here $|u_{ic}|\le L/100$ and $0.99L\le P^m_{ij}\le1.01L$ for different retained rows. In particular $0\le B_{kl}\le 38L$.

### Tree flows and the margin estimate

Consider any tree on the five rows. Give each of its four edges a different labeled column retaining its two endpoints. Assign the other $w-4$ columns as singletons, $q_i$ to row $i$, respecting the masks. This defines a candidate support. The following construction proves feasibility at margins $T,D$ for every candidate. The enumeration below finds such candidates, so it also proves existence of a comparison distribution for this block.

In units of $1/(wL)$ give each singleton mass $L$. The remaining demand at row $i$ is $wLT_i-q_i L$. Root the tree at row zero. Process edges from the leaves upwards. On the edge from parent $i$ to child $j$, give the child its remaining demand $b$, give the parent $a=L-b$ and subtract $a$ from the parent's demand. The routine `layout` checks both masses exceed $L/10$ and the final root demand is zero. It tests every four-edge subset of the ten row pairs, keeping exactly the 125 connected ones by reachability. Each row tree gives a bipartite tree by subdividing its edges with their assigned columns and attaching the singletons. This tree has $w+5$ vertices and $w+4$ edges.

Let $y$ be a comparison distribution with these target margins. At any local maximum $x$ on the block simplex, or on a candidate face with $y$ on the same face, the derivative towards $y$ is nonpositive. Thus

$$M(\|r-T\|^2+\|s-D\|^2)\le x^TBy-x^TBx+u^T(x-y)\le 39L.$$

Since $M\ge39LR^2$, each margin differs from its target by at most $1/R$. Each $T_i$ also differs from $(5q_i+4)/(5w)$ by at most $1/20000$.

### Exhaustion of possible maxima

All margins are positive. A cycle in the bipartite support graph would give a two-sided motion alternating in sign on its edges and fixing both margins. Every cycle column contributes $2wP^m_{ij}>0$ to the quadratic coefficient along this motion, contradicting local maximality.

In a connected component with row set $I$ and $b$ columns, the two sides have equal mass. Hence

$$\left|\sum_{i\in I}\frac{5q_i+4}{5w}-\frac bw\right|\le 2\cdot24/20000<1/(5w).$$

The difference is a multiple of $1/(5w)$ and must vanish. Reducing the numerator modulo five gives $4|I|\equiv0\pmod5$. Since every component contains rows, all five rows belong to one component. Hence the support is a tree with $w+4$ edges. At least $w-4$ columns have degree one. Row $i$ cannot contain $q_i+1$ singleton columns, since the verifier checks

$$(q_i+1)(1/w-1/20000)>(5q_i+4)/(5w)+2/20000.$$

As $\sum_i q_i=w-4$, every quota is attained. Each of the four other columns has degree two. Contracting those columns gives a simple tree on the five rows.

### A unique interior maximum on every candidate face

For a vector on a bipartite tree, each entry is the difference between the sums of row and column margins on one side of the cut obtained by removing that edge, up to sign. All internal entries cancel. For any tangent vector $v$ with margins $r_v,s_v$, Cauchy-Schwarz and the upper bounds of 23 edges and 24 vertices give

$$\|v\|^2\le23\cdot24(\|r_v\|^2+\|s_v\|^2).$$

The maximum absolute row sum of the principal submatrix of $B$ on the support is below $38L$, since at most two active cells share any column and the diagonal vanishes. Thus $M>38L\cdot23\cdot24$ gives strict negative curvature on the face. Compactness and strict concavity give a unique maximum there.

Apply the cut identity to its difference from the target flow. With $Y=wLx$, every active entry of $Y$ differs from its prescribed flow by at most

$$\epsilon=24\cdot wL/R.$$

This is smaller than $L/10$, so the face maximum is interior. Its active payoffs are all equal.

### Exact inactive payoff signs

Multiply payoff differences by $L$. Within column $c$ of mask $m$ the terms depending on the tested row $i$ are

$$v_i+Lu_i^m-\sum_jP^m_{ij}Y_{jc},\qquad v_i=LM(T_i-r_i).$$

All row potentials may be shifted by a common constant. Set $v_0=0$ by this convention. At a split column from parent $i$ to child $j$, active equality gives

$$v_j=v_i+L(u_i^m-u_j^m)+P^m_{ij}(Y_{ic}-Y_{jc}).$$

The routine `gaps` computes integer potentials $\widehat v$ with prescribed flows $a,b$ substituted for the two masses. Every root path has length at most four, so the error in each potential is at most $8(1.01L)\epsilon$. At each other retained row $k$ the computed gap relative to $i$ is

$$\widehat v_k-\widehat v_i+L(u_k^m-u_i^m)+P^m_{ij}b-P^m_{ki}a-P^m_{kj}b.$$

The error in this scaled difference is at most $(16+3)(1.01L)\epsilon<20L\epsilon<L$. Every computed split gap has absolute value greater than $L$. At a singleton the computed inactive gap is at most the range of $\widehat v$ plus $2L^2/100$ minus $0.99L^2$. The range is checked below $0.9L^2$, and the same error bound applies. All singleton gaps are strictly negative. These estimates apply to every completion of a fixed tree and four split masks, even though the shifts can change the stationary masses in the singleton columns.

A positive inactive gap permits a profitable inward direction. With all gaps negative, the only feasible directions of zero derivative lie in the face, where the curvature is strictly negative. This proves that a candidate gives exactly one ESS if all split gaps are negative and none otherwise.

### Counting labeled supports

The routine `singleton_table` enumerates the $\binom{w}{4}$ unordered sets of four labeled split columns. It records their multiplicities by sorted tuple of masks. There are 253 distinct tuples among 3,060 sets for the first block and 302 among 3,876 for the second. Permuting labels within each mask type carries any one set to any other of the same type, so the number of singleton completions is constant within each class.

Fix such a set $F$ and write $I_c$ for the rows retained in column $c$. The number of completions is

$$[\prod_{i=0}^4 z_i^{q_i}]\prod_{c\notin F}\left(\sum_{i\in I_c}z_i\right).$$

Each factor chooses the row of a particular labeled column. Split the $w-4$ factors after the sixth. For each group, `poly` starts with coefficient one at the zero vector and multiplies by one factor at a time. It encodes an exponent vector $a$ by $\sum_i4^i a_i$. Discarding terms with $a_i>q_i$ is exact because exponents can only increase. All retained digits fit in base four. Subtracting a retained code from $\sum_i4^i q_i$ gives the complementary exponents without borrowing. The dot product of complementary coefficients counts the assignments. Every class has a positive count.

For each tree, enumerate an ordered mask tuple with the mask on each edge retaining both endpoints. Discard tuples whose sorted key is absent from the table. For a key occurring $b$ times in the enumeration of labeled sets, let $k_m$ count its copies of mask $m$. The number of placements on the tree is $b\prod_m k_m!$ because the labels within each mask can be bijected to their assigned edges in any order. Multiply by the completion count for that key. The split columns of a support recover its labeled tree and all other cells recover its singleton assignment, so there is no duplication.

A split column has one inactive cell. The verifier counts positive gaps across all four split columns for each combination of tree and ordered split masks. It checks 3,672 combinations for the first block and 5,265 for the second. Only supports with zero positive gaps contribute. Neither block has a placement with more than two positive gaps.

| Block | Positive gaps | Labeled split placements | Completed supports |
| ---: | ---: | ---: | ---: |
| 54 | 0 | 74,296 | 3,002,782,560 |
| 54 | 1 | 3,244 | 129,618,688 |
| 54 | 2 | 32 | 1,205,136 |
| 57 | 0 | 96,503 | 10,055,505,072 |
| 57 | 1 | 5,593 | 570,172,704 |
| 57 | 2 | 34 | 3,288,912 |

### Direct integer checks on the matrix

For each of the 125 row trees in each block, the verifier selects a passing placement and completes it by assigning the singleton columns recursively.

Group the singleton cells of each row together and leave the eight split cells separate. This gives thirteen groups. For group totals $y$, put $F_{ig}=6/|g|$ on group $g$ and zero elsewhere. The distribution with equal masses in each group is $Fy/6$. Within a singleton group the terms depending on redistributing its fixed total are $2\sum u_i x_i-M\sum x_i^2$. Completing the square shifts the equal allocation by $(u_i-\bar u_g)/M$ at each cell. The gain on the affine space is independent of the group totals, so solving for those totals uses $A'=F^T(A_t)_{SS}F$.

With $b$ the last group, let $E$ have columns $e_i-e_b$ for all other groups. Write $y=e_b+Ev$. The system is

$$Hv=E^TA'e_b,\qquad H=-E^TA'E.$$

Bareiss elimination updates the upper triangle and augmented column by two by two determinants divided by the preceding leading minor, initially one. By the bordered minor identity the pivots are the leading minors. Positive pivots verify positive definiteness and every division checks its remainder. Back substitution recovers $(\det H)y$. Restoring the within-group shifts gives $z=6M(\det H)x$. The code checks the sum and exact support, equality of active entries of the block matrix times $z$ and strict inequality at every inactive cell.

### Combined representatives

Before combining blocks the verifier divides each vector and its active payoff by their common greatest divisor. Write $z_1,z_2$ for the integer vectors of two representatives with unnormalized active payoffs $-u,-v$. Then $z=(vz_1,uz_2)$ has equal active payoffs $-uv$. After normalization this is the unique split derived above. The verifier pairs the representatives in tree order, using each once. For each of the 125 resulting vectors it checks positivity on 45 coordinates, equal active payoffs and all 66 strict inactive inequalities directly on $A$. The product proof covers arbitrary pairs of supports, regardless of tree order.

For completeness, strict curvature on the combined face also follows directly. Using normalized distributions $x,y$ and values $-a,-b$, write any tangent vector as $(p+\alpha x,q-\alpha y)$ with $p,q$ of sum zero on their respective supports. Stationarity cancels both cross terms, leaving $p^TA_1p+q^TA_2q-(a+b)\alpha^2$, strictly negative for any nonzero tangent vector. This gives uniqueness of the stationary solution on every combined support. The two supports are recovered by intersection with the blocks, so the exact count is

$$3{,}002{,}782{,}560\cdot10{,}055{,}505{,}072=30{,}194{,}495{,}262{,}193{,}144{,}320.$$

## Geometry for the upper bound

Now $A$ is arbitrary and symmetric. Write $Q(v)=v^TAv$. On the support face of a strict local maximum the first derivative in every tangent direction is zero and $Q$ is negative definite on that tangent space. Otherwise there is a flat or upward curving line. Strict concavity on the face precludes any other local maximum there, even on its boundary. Thus supports are unique and incomparable. For distinct maxima $x,y$ we also have $Q(y-x)>0$, since a quadratic with strict local maxima at both ends of a segment must curve upward.

Use the complements of supports as members of an antichain. A link at $P$ keeps members containing $P$ and removes $P$ from each. The points are still strict maxima on the simplex with the coordinates of $P$ fixed to zero. Taking subfamilies is always allowed. Restricting the available vertices for missing sets does not require any more coordinates to be fixed to zero.

### Ordering and separation

Call a family ordered if the points can be ordered so every nonempty positive combination of forward displacements has positive $Q$. This property passes to subfamilies and links since the same displacements are used. A singleton member makes the family ordered. Indeed, if there is another point, $Q$ on the sum-zero space has a positive direction and is negative definite on the codimension-one subspace tangent to that singleton's facet. Completing the square gives coordinates $Q=s^2-\|u\|^2$. Use a common origin and order by $s$. For every forward difference $s>\|u\|$, a condition preserved by positive combinations. Families of size at most one need no comparison.

Fix an interior point $y$ in the order, with missing set $S$. Every other point $x$ has positive total mass on $S$ by incomparability. Restrict $x-y$ to $S$ and divide by that mass to get a probability vector. The convex hull of the earlier vectors is disjoint from that of the later vectors. Otherwise subtract the earlier convex combination of the full normalized displacements from the later one. The result has positive $Q$ by the order, yet vanishes on $S$ and is tangent at $y$.

Strictly separate the two compact convex hulls, for example by the perpendicular bisector of a shortest segment joining them. Since the vectors have sum one, absorb the threshold into the linear functional. It is positive on earlier vectors and negative on later ones. Partition $S$ into $B,C$ by putting positive coefficients in $B$, negative coefficients in $C$ and assigning zeros arbitrarily. Both parts are nonempty. No earlier member contains $B$ and no later member contains $C$. At the first point take $B$ empty, $C=S$, and at the last take the reverse, using incomparability.

In particular singletons must be endpoints. Every link has at most two singleton members, so linking at one vertex shows the graph of pair members has maximum degree two. An interior pair has one vertex entering, absent from all earlier members, and one leaving, absent from all later members. If there is a singleton, reverse the order if necessary to put it first. The earliest edge of a hypothetical cycle is interior because a singleton precedes it and the rest of the cycle follows it. The other cycle edge at its leaving vertex would then occur later, a contradiction. Thus the pair graph is a forest in that case.

## Counting by weight

Put $N=111$. At depth $p=|P|$ assign each residual member of size $s$ the integer weight

$$W(p,s)=\frac{N!\,s!}{(p+s)!},\qquad 1\le s<N-p.$$

Initially every member has weight $N!$. For $s\ge2$ the identity $sW(p+1,s-1)=W(p,s)$ counts its weight by summing over all its vertex links.

The tables count members of size at least two on $m$ available vertices. For a fixed pair count $e$ we bound their total weight. The ordered table returns all such bounds indexed by $e$, and the general table returns their maximum, using the reduced weights at depths 52 through 56 defined below. Only realizable cases need to be covered. For $m<2$ or $p\ge N-2$ the weight is zero. Otherwise we include $eW(p,2)$ directly. All recursive links increase $p$ and decrease $m$.

### The ordered table and first and last occurrences

In `ordered(p,m,b)` we have an order as above and $b$ singleton witnesses on separate vertices outside the $m$ available ones. The witnesses participate in the order but are uncounted. The pair graph has at most $m$ edges, or $m-1$ with a witness. At most $2-b$ pairs occupy endpoints. Select $h=\max(0,e+b-2)$ interior pairs.

Start with the $k=m-h$ vertices that do not enter at a selected pair. Process selected pairs in order, replacing the leaving vertex by the entering one. No vertex enters twice or leaves twice, and if it does both it enters first. Thus every replacement is possible. Every member of size at least three is contained in the current set of $k$ vertices at its position. It cannot contain a future entering vertex or a past leaving vertex. Its size is at most $L=\min(k,N-p-1)$.

For each $r$-subset record its first and its last occurrence as a subset of a member in the order. For $r\ge2$ the number of distinct subsets that can occur within larger members is bounded by

$$D_r=\binom{k}{r}+h\binom{k-1}{r-1}.$$

The first term counts the initial possibilities, and each exchange adds only subsets containing its entering vertex. This bounds both first and last occurrences available to larger members. For $r=1$ use $D_1=m-h=k$, since the selected pairs already use $h$ distinct first occurrences and $h$ distinct last occurrences.

Consider a member of size $s\ge3$ with partition $B,C$ from separation. All its $r$-subsets containing $B$ occur for the first time here. All containing $C$ occur for the last time here. If $a=\min(|B|,|C|)$ this accounts for

$$U(s,a,r)=\binom{s-a}{r-a}+\binom{a}{r-(s-a)}$$

occurrences, with out-of-range coefficients zero. First and last are counted separately even if they coincide.

For $1\le r\le\lfloor L/2\rfloor$ the program constructs nonnegative integer prices $t_r$. The prices satisfy, for every $3\le s\le L$ and $0\le a\le\lfloor s/2\rfloor$,

$$\sum_r t_r U(s,a,r)\ge 2W(p,s).$$

Descending in $r$, it covers any remaining deficits for sizes $2r$ and $2r+1$ by ceiling division. At $r=\lfloor s/2\rfloor$ the smaller side fits inside an $r$-subset, so its coefficient is positive. It suffices to check $a=\lfloor s/2\rfloor$. For index $i\le s$ the count $U(s,a,i)$ equals $\binom{s-a}{s-i}+\binom{a}{s-i}$. For fixed $d\ge1$ the increments of $\binom{x}{d}$ in $x$ are $\binom{x}{d-1}$, which are nondecreasing. For $d=0$ the function is constant. Thus moving one element from the larger side to the smaller until balanced cannot increase any of the counts. For $i>s$ the count is always zero. Every price is nonnegative, so the balanced case has the least coverage. The verifier checks that the current price times its occurrence count covers the remaining deficit in that case. Later increases and smaller-index prices only add coverage. Since each kind of occurrence is used at most once per subset, the total beyond pairs is at most $\sum_r D_rt_r$. The two occurrence types cancel the factor two in the checked inequalities. This pays the full weight of each member even if only one of its vertices entered at an exchange.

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

The groups with actual occurrences use distinct first occurrences, disjoint from the unused pairs in the first two cases. This gives the stated saving. Reversing the order gives the same saving for last occurrences.

### Counting pairs destroyed before the first use of an entrant

We improve the saving for $k\ge5$. For a group of $d$ entrants from exchanges after the first large member, first used together at one later large member, list them in order of entry. At the exchange bringing in entrant number $i$, each earlier entrant in this group is still present. Its pair with the departing vertex is destroyed and has never occurred in a large member. It cannot occur subsequently. Count up to two of these destroyed pairs at the exchange, giving

$$J(d)=\sum_{i=1}^d\min(2,i-1).$$

Different exchanges destroy different pairs. These pairs are disjoint from the pairs lost before the first large member and from the pairs that actually occur. For an entrant never used, reserve two of its $k-1$ newly created pairs after making the destruction charges. An overlap with those charges can occur only when this unused entrant leaves, since the continuing vertex of a charged destruction must itself be used later. At most two pairs overlap, so two are available. Before the first large member simply count two destroyed pairs per exchange.

For the groups with actual occurrences add $J(d)$ to $d(s-1)-\binom d2$ and deduct at most $d$ for a singleton first side, at most one otherwise. In the singleton case $s\ge d+1$ and in the other case $s\ge d$. For $s\ge4$ the result is at least $2d$. Indeed for $d=1,2,3,4$ the minimum over those sizes and allowed sides is at least $2,4,6,8$ respectively. For $d\ge5$ even $\binom d2-1+J(d)$ suffices. At the last large member no first pairs are charged, so even for a triple the result with $J(d)$ is at least $2d$.

For $s=3$ the only possible shortfalls from $2d$ are bounded as follows.

| First side | $d$ | Shortfall at most |
| --- | --- | --- |
| Singleton | 1 or 2 | $d$ |
| Pair | 1, 2 or 3 | 1 |

Each group therefore pays at least $d$. Only an interior large triple can have a deficit. A singleton first side uses a first slot occurrence, of which at most $k-3$ remain after the first large member. A pair first side at a triple uses a singleton last side, also with at most $k-3$ available.

Hence the ordinary pair saving per direction in `saving(h,k)` is

$$S(h,k)=\begin{cases}\lceil h/2\rceil&k<5,\\ \max(h,2h-3(k-3))&k\ge5.\end{cases}$$

The multiple-member bound beyond pairs is $\sum_r D_rt_r-E-S(h,k)t_2$, with $t_2=0$ if absent. Take the maximum with $W(p,3)$ to cover at most one large member.

The routine `occurrences` caches this bound by depth, vertex count and exchange count. The ordered table uses this occurrence bound for $47\le p\le62$. At other depths it uses a vertex bound. At a vertex of pair degree $g$, the link of larger members avoids the $g$ neighbors. The incident pairs supply $g$ singleton witnesses. The order passes down even if $g=0$, so the score is the maximum entry of `ordered(p+1,m-1-g,g)`. Sum these scores by the degree calculation below. The ordered recursion expands this linear expression directly, using the forest restriction when there is a singleton witness.

### Retaining forbidden edges across several links

The routine `general(p,f)` counts weight on all $m=N-p$ remaining vertices. Besides the graph $G$ of actual pairs, keep a simple graph $F$ of $f$ forbidden pairs. It has two properties.

1. No current member contains an edge of $F$.
2. The link at either endpoint of each edge of $F$ is ordered.

Initially $F$ is empty. We discard it outside depths 52 through 57, which only weakens the requirements. The graphs are disjoint, so $e=|G|\le\min(m,\binom m2-f)$. For $m=3$ only pairs can contribute. Otherwise, for each vertex $v$ let $g,j$ be its degrees in $G,F$, respectively. To bound the contribution from larger members take their link at $v$.

* If $g>0$, the incident pairs become singleton witnesses. If $g=0$ and $j>0$, the second property of $F$ supplies the order. In both cases the larger members in this link avoid all $g+j$ neighbors by incomparability or the first property. Use the maximum of `ordered(p+1,m-1-g-j,g)` after the adjustment below. No forbidden edges need to be passed to this ordered calculation.
* If $g=j=0$, use the general child bound, called `free` in the code. All edges of $G\cup F$ survive the link. The old prohibitions still hold and incomparability forbids every actual pair in a larger member. Each endpoint of an edge of $G$ had an ordered link because that link included a singleton. For an endpoint of an edge of $F$ we already had an ordered link. Linking there and at $v$ commutes, and an order passes to subfamilies and links. This proves the second property for the whole union.

At depths 51, 52, 53, 54 and 55 pass just $G$ to the free child, using `general(p+1,e)`. At depth 56 pass $G\cup F$ using `general(p+1,e+f)`. Elsewhere the child discards the graph. At depths 52 through 57 the forbidden degrees are therefore bounded by $2,2,2,2,2,4$ respectively. Intersect this bound with $f$ to get $J$ and use `width` equal to $J+1$.

### Transferring weight between two orders of linking

Set $(\alpha_{51},\alpha_{52},\alpha_{53},\alpha_{54},\alpha_{55})=(8,28,32,23,14)/32$, with $\alpha_p=0$ elsewhere. Override $\alpha_{53}$ by $40/32$ when the pair count at depth 53 is between 8 and 17 inclusive. At depth 54 this same condition is tested on $f$, because the incoming forbidden graph is exactly the preceding pair graph. The target bounded by `general(p,f)` counts pairs in full. For each member of size $s\ge3$, sum $W(p+1,s-1)$ over its vertices, multiplying a summand by $1-\alpha_{p-1}$ when that vertex has positive forbidden degree. This target is integral because the verifier checks divisibility by 32 for the child weights at depths 53, 54, 55, 56 and 57. The ordered table always bounds ordinary weight.

Call a vertex free if $g=j=0$. Use the child target for its link. At other vertices first take $x$ to be the actual ordinary child weight at pair index $k$. Put $Z=W(p+1,2)$. The ordinary adjusted score $R_{gj}(k)$ is the ceiling of

$$ (1-\alpha_{p-1}[j>0])x + \alpha_p[g>0](x-kZ). $$

The first term applies the current discount. The second compensates for the discounts taken inside free children. Fix a member $S$ of size $s\ge4$ where $\alpha_p>0$. A child discount requires first linking at a free $v\in S$ and then at $u\in S$ of positive forbidden degree in that child. Its forbidden graph is exactly $G$, so $g_u>0$ here. Each such discount equals $\alpha_p W(p+2,s-2)$. Linking first at $u$ adds

$$\alpha_p W(p+1,s-1)=(s-1)\alpha_p W(p+2,s-2),$$

enough for every choice of $v$. Triples become pairs and incur no child discount. Thus the two terms account separately for incoming and outgoing transfers, including when both degrees are positive. For an incoming coefficient $1-\alpha_{p-1}[j>0]\ge0$, this score is nondecreasing in $x$ at fixed $k$, so the ordered upper bound suffices. For the negative coefficient we give a separate estimate below. The unranked bound in `adjmax` always allows the larger outgoing rate at 53 and the smaller incoming rate at 54. Both relax the upper bound since $x\ge kZ\ge0$. The function `adjusted` uses one ceiling on the net adjustment. The refinement below can reduce the second term by bounding the number of free choices for $v$.

If a free vertex has a known ordered link, we may also use its ordinary ordered bound since its incoming discount vanishes. If the current family itself is ordered, its ordinary ordered bound covers its target. This proves the induction step once the vertex scores are summed.

### Allocating vertex degrees

Write $B_{gj}$ for `free` if $g=j=0$ and for $\max_k R_{gj}(k)$ otherwise in the general calculation. In the ordered calculation use the original child scores. The same degree calculation with $f=J=0$ gives the ordered vertex bound.

If $u$ vertices have actual degree two then the numbers of vertices of degrees zero, one and two are $m-2e+u$, $2e-2u$ and $u$. We have $\max(0,2e-m)\le u\le e$. A nonempty forest has at least two leaves, reducing the upper endpoint to $e-1$. The same reduction applies to any simple graph with one or two edges.

For integers $r,d$ with $d>0$ put $H_g=\max_j(dB_{gj}-rj)$ over the allowed range $0\le j\le J$. Since the forbidden degrees sum to $2f$, the weight beyond pairs is bounded by

$$\left\lfloor\frac{(m-2e)H_0+2eH_1+u(H_0-2H_1+H_2)+2fr}{d}\right\rfloor.$$

Take the larger endpoint value in $u$. For $f>0$ the function `allocation` tries the three slopes $(B_{gJ}-B_{g0})/J$ for $r/d$ and takes the smallest bound. When $f=0$, only $j=0$ is possible and no slope is needed. Each choice is valid separately. The ordered table uses $f=0$ and the same degree calculation.

## A sign restriction on triples

The additional bound in `sharp` is used at depths 51 through 57 with $m=N-p$ and $e\ge3$. We work in the current simplex after linking, so a pair or triple means a residual missing set. Call vertices incident to the pair graph $G$ nonisolates. Only the counted members are needed here.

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

At depths 53 and 54 with $a\le4$ we also use an enlarged partner set at degree-two vertices. Assign each exceptional triple to one endpoint witness. Start from the partner set counted above, including all isolates, with at most $r_v+1$ vertices. At a degree-two vertex add both other vertices of every exceptional triple through it. For a triple assigned to a positive-diagonal isolate this requires at most one new vertex. For a triple assigned to a leaf it requires at most two. Let $d_v'$ count these allowances, using the original one per incidence at degree-one vertices. A triple assigned to a leaf has at least that one leaf, so it costs at most five in total. A triple assigned to an isolate costs at most two in total. Thus $\sum d_v'\le5a+4D$. Outside this refinement put $d_v'=d_v$ and retain $3a+4D$. Write $A_0=5$ or $3$ respectively for the coefficient on $a$.

Put $Z=W(p+1,2)$. With no leaves take $t=\lfloor3Z/2\rfloor$ at depths 53 and 54 and $t=Z$ at other depths. With leaves take $t=\lfloor4Z/5\rfloor$. For $f=0$ use $w=0$. Otherwise try $w=\lfloor iZ/20\rfloor$. At depth 54 take indices $200,208,192,216,184,224,176,240,160,256,320,416,128$. Elsewhere for $v=32\alpha_{p-1}>0$ use $i=5v,7v,10v,13v,6v,4v,\lfloor11v/2\rfloor,\lfloor9v/2\rfloor$. When $v=0$ use $i=11$. Each price is valid separately.

### Limiting the compensation by exchanges

At a nonisolate $u$ with $g=1$ or $2$, write $r=r_u$, $k=k_u$, and let $d$ be the number of exceptional triples through it. The rank argument supplies a set of at most $r+1$ vertices containing every possible nonexceptional partner and **all isolates**. This holds even when the partner count is zero, since the cap was truncated at zero. In particular the set contains every free vertex. Keep the entire set for this argument, even if some isolates are unavailable in the child.

The $k-d$ nonexceptional triples yield pair members of that ordered link. The $g$ singleton witnesses occupy endpoints, so at least $k-d+g-2$ of these pairs are interior. Select all such interior pairs for exchanges. Each lies entirely in the partner set. Every child member of size at least three can contain at most

$$r+1-(k-d+g-2)=r+d+3-g-k$$

vertices from that set. Indeed, within the set omit the entering vertices initially and replace each leaving vertex by its entering vertex in order. The same argument as for the ordered table works with only these selected pairs. At every position the intersection with the partner set must fit the current slots. This also covers a negative lower bound on the number of exchanges.

Write $R=r+d_u'$ so $R\ge r+d$. We have $k\le R$ by the forest bound. For a parent member of size $s\ge4$ the fraction of its $s-1$ other vertices that are free is at most

$$\eta_g(R,k)=\min(3,c,R+3-g-k)/3.$$

Here $c=m-e-a/2$ counts all isolates, including all free vertices. Consequently in the adjusted score we may multiply the compensation term by $\eta_g(R,k)$ before taking the ceiling. This pays for all the free choices in the two-link calculation. Two additional estimates below bound the same term. We allow $R$ to stop at $m+2$. Since $k\le m-1-g$, at $R=m+2$ we have $R+3-g-k\ge6$ and only the global isolate count is used below. If this truncation is used, $R-r\le d_u'$ still holds. In the refined degree-two case the enlarged partner set of size at most $R+1$ contains all isolates and both ends of every exchange. This is still true after truncation since there are only $m$ vertices. All $k$ pairs are interior because there are two singleton witnesses. There are at most $R+1-k$ partner slots at any stage, and at most $R-k$ continuing partners during each exchange since a partner leaves.

### Pricing sides by their numbers of isolates

Fix the ordered child at a nonisolate $u$ of the parent pair graph. Write $Y=x-kZ$ for its weight beyond pairs, first using actual weight for $x$. A child member $T$ of size $s\ge3$ with $r$ parent isolates requires compensation at most $\alpha_p(r/s)W(p+1,s)$. Indeed only free vertices can induce a discount in the opposite order, and a particular choice costs $\alpha_p W(p+2,s-1)$. Let $B_*$ be six times the weight to be compensated before multiplication by $\alpha_p$. The exchange bound gives $B_*\le 6\eta_g(R,k)Y$.

We can also count the compensation one isolate at a time. Put $m=N-p$. In the ordered link at $u$ there are at most $m-1-g-j$ available vertices. For a particular parent isolate $v$ still available, take just the members of size at least three containing $v$, then remove $v$. The resulting family is ordered by inheritance, has sizes at least two and uses at most $m-2-g-j$ vertices. Its ordinary weight is exactly the sum of $W(p+1,s)/s=W(p+2,s-1)$ over these members before removal. We may omit all singleton witnesses. An unavailable isolate contributes zero. Thus

$$B_*\le 6c\max\big(\texttt{ordered}(p+2,m-2-g-j,0)\big).$$

The two possible orders of linking need no extra multiplicity here. Each occurrence is indexed by the choice of $v$ and the child member that contains it.

### Counting isolate subsets during exchanges

For a third bound let $L=\min(c,R+3-g-k)$. When $L=0$ no compensation is needed. We use the following calculation for $1\le L\le5$. When $6\le L\le c\le15$ we also use it, relaxing $L$ to $c$ and using only the price parameter $d=4$. In the exchange argument the partner set includes every isolate. Thus at most $L$ isolates are present in the current set at any step. Each isolate is present over at most one interval of steps, since it enters at most once, leaves at most once and cannot reenter after leaving.

Use the universe of $M'=N-p-2$ vertices obtained by removing $u$ and one of its pair neighbors. All $c$ isolates remain. Every child member of size at least three lies in this universe by incomparability. Separate it into its first and last sides by the ordered argument. A side with $a'$ isolates and $b'$ others has type $(a',b')$. Each first side occurs for the first time as a subset here and each last side occurs for the last time. This includes an empty side at an endpoint. We use the same capacity $n(a',b')$ in either direction.

* If $a'=0$ use $\binom{M'-c}{b'}$.
* If $(a',b')=(1,0)$ use $L$. A singleton first side cannot have entered at a preceding selected pair, as the pair would contain it. Thus it was present initially. The reverse argument uses the final set.
* For the remaining types use

$$n(a',b')=\left(\binom L{a'}+(c-L)\binom{L-1}{a'-1}\right)\binom{M'-c}{b'}.$$

Indeed order the isolates by the start of their presence intervals, breaking ties arbitrarily. For a co-occurring subset, all earlier elements are present when the last one starts. Subsets drawn from the first $L$ isolates have the first binomial bound. Each later isolate is last for at most $\binom{L-1}{a'-1}$ choices. Allow arbitrary choices among the other vertices. This proves the displayed bound even if some isolates never occur in a member.

For each $d=2,3,4$ pay $dY$ toward $B_*$, independently of the exceptional count denoted by $d$ earlier. For a member of size $s$ with $r$ isolates it remains to pay at most the positive part of $(6r/s-d)W(p+1,s)$. For two side types $(a',b'),(u',v')$ put $r=a'+u'$ and $s=r+b'+v'$. Whenever $r\le L$, $b'+v'\le M'-c$, $s\ge3$ and $6r>ds$, the routine `limited` constructs nonnegative prices satisfying

$$y_{a'b'}+y_{u'v'}\ge\left\lceil(6r-ds)W(p+1,s)/s\right\rceil.$$

A positive deficit implies $b'+v'<(6-d)L/d$, which explains the cutoff in the code. Process types in decreasing lexicographic order of $(n(a',b'),a',b')$. Set each price to the smallest nonnegative integer that covers the constraints with previously priced types and with itself. Each required inequality is checked when the later price is chosen. The two directions of occurrence give

$$B_*\le dY+2\sum_{a',b'}n(a',b')y_{a'b'}.$$

### Pricing the second links by their available vertices

Use this estimate for $1\le c\le24$ when compensation is needed. In the child order at $u$, let $m'=N-p-1-g-j$, $h=\max(0,k+g-2)$ and $K=m'-h$. Exchange at all $h'\ge h$ interior pairs. Write $K'=m'-h'$. Assume there is a large child member, so $K'\ge3$. The current set always has at most $d$ isolates, where $d=L$ for $L<6$ and $d=c$ otherwise. Indeed including additional exchanges only excludes more vertices at any cut. Each selected entering vertex is excluded before its exchange and each leaving vertex after it.

For each available isolate $v$, let $n_v$ count the other vertices that are ever present together with $v$. Use zero for unavailable isolates. On arrival, including initial presence, an isolate sees $K'-1$ others. Each later exchange during which it remains present adds at most one. At any exchange at most $d$ isolates remain present, and at most $d-1$ if an isolate leaves. If $c'$ isolates are available then at least $c'-d$ leave before the end. Hence

$$\sum_v n_v\le c'(K'-2)+(h'+1)d\le c(K-2)+(h+1)d=:C_0.$$

The last inequality first increases $c'$ to $c$ and then decreases $h'$ to $h$, using $c\ge d$. In the refined degree-two calculation when $R+1-k\le c$ and $R+1-k\le5$, the code sets `tight` and also takes the minimum with $c(K-1)+h(d-1)$. Here $h=h'=k$, $d=R+1-k$ and the bound on continuing partners above applies at every exchange. Also $n_v\le m'-1$. The second link at $v$ taken among large child members uses only these $n_v$ vertices.

Let $i_v$ be its pair count. We have $i_v\le n_v$ by the degree bound. We can also bound the sum by counting child triples. There are at most $\max(1,2K-4)$ such triples. With two or more, the first and last use at least three first and three last slot occurrences respectively among triples, and every interior triple needs at least one singleton occurrence by separation. The slot proof for large members applies unchanged to the subfamily of triples with the selected exchanges retained. This gives at most $2K'-4$ triples. A triple with $r$ isolates contributes $r\le1+\binom r2$ to the sum. At most two triples contain a given pair by linking at that pair and counting singletons. The interval argument above bounds the number of co-occurring isolate pairs. Consequently

$$\sum_v i_v\le \min\left(C_0,\max(1,2K-4)+2\left[\binom d2+(c-d)(d-1)\right]\right)=:C_1.$$

For $s=0,3,4$, put $Z'=W(p+2,2)$. Let $J_s$ be the maximum of $\lceil(4x-siZ')/n\rceil$ over $1\le n\le m'-1$ and entries $x$ at pair index $i$ of `ordered(p+2,n,0)`. It is nonnegative by the entry for $n=1$. Four times each second link's ordinary weight is at most $si_v Z'+n_v J_s$, also true for $n_v=0$. Summing as in the separate isolate estimate gives

$$B_*\le\left\lceil6(sC_1 Z'+C_0 J_s)/4\right\rceil.$$

The routine `intercept` computes $J_s$. Since the sum of the second-link weights covers the required compensation before multiplying by the transfer fraction, the factor six converts this to the units of $B_*$. The code uses all three estimates when $Y>0$. For $Y=0$ no compensation is required.

### A separate bound when at most one isolate fits

Suppose $L=1$. Write $m'=N-p-1-g-j$ for the available vertices of the ordered child, $h=\max(0,k+g-2)$ and $K=m'-h$. The singleton witnesses stand outside these vertices. Among large child members (size at least three), in each direction we can charge at most $K$ singleton occurrences and at most

$$C=c(K-1)+h$$

pair occurrences meeting an isolate. Here we count first and last occurrences in the full child order, with separating sides as before.

To prove the pair bound, exchange at **all** interior pair members, say $h'\ge h$ of them. With no large member the bound is immediate. Otherwise $K'=m'-h'\ge3$. The current set has at most one isolate at each step. Indeed the selected interior nonexceptional pairs in the partner set already leave at most one slot there when $c>1$. Adding more exchanges cannot enlarge the current set at any cut in the order. A vertex is excluded before its entering exchange or after its leaving exchange, and these exclusions persist when additional pairs are selected. When $c=1$ the assertion holds directly.

Each isolate initially present or entering later accounts for at most $K'-1$ pairs at that time. Each entering nonisolate creates at most one new pair meeting an isolate. Every pair in a large member is initially present or is created on entry of its later vertex. Thus the count is at most $c(K'-1)+h'\le C$ since $c\ge1$. For singletons the $h'$ exchanges already consume distinct first and last occurrences in each direction.

Start by paying $6Y$ toward $5B_*$. For a large member of size $s$ with one isolate the remaining requirement is at most $(30/s-6)W(p+1,s)$, positive only for triples and quadruples. Put

$$P=\left\lceil 3W(p+1,4)/2\right\rceil,\qquad S=4W(p+1,3)-2P.$$

The code checks $S\ge P\ge0$. Charge $P$ for each required pair occurrence meeting an isolate and $S$ for each singleton occurrence. An interior large triple containing an isolate has at least one singleton charge and both its isolate pairs charged. For a split into one and two, the pairs containing the singleton are charged in one direction and the other pair in the opposite direction. An empty side charges all subsets in its direction. An interior large quadruple containing an isolate has at least one isolate pair charged, whether its smaller side is empty, a singleton or a pair. These charges cover $4W(p+1,3)$ and $3W(p+1,4)/2$ respectively. Members with no isolate need no payment.

For $K<3$ no large member fits, and the code skips this separate estimate. When there are at least two large members, the first and last each use at least three singleton slot occurrences in their respective direction. Each needs at most $4W(p+1,3)$, so at each end we can deduct $E'=3S-4W(p+1,3)$ from the capacity bound. With at most one large member use $4W(p+1,3)$ directly. This gives

$$B_*\le\left\lceil\frac{6Y+\max(4W(p+1,3),2(KS+CP-E'))}{5}\right\rceil.$$

Use the smallest available bound, including the combined second-link estimate for $1\le c\le24$, the separate isolate link estimate for $1\le c\le12$ and the exchange estimate in every ranked case. The individual bounds are nondecreasing in $Y$ whenever applicable. For zero actual $Y$ the compensation is zero. Let $B$ denote the upper estimate for $B_*$ obtained using the ordered upper estimate of $x$. For nonnegative incoming coefficient the adjusted score is the ceiling of $(1-\alpha_{p-1}[j>0])x+\alpha_p[g>0] B/6$ with these upper estimates. The default arguments 6 and 56 in `adjusted` give full compensation for nonisolates in the unranked calculation.

### Transfer above one

At $p=54$ with $8\le f\le17$ and $j>0$ the incoming coefficient is $-8/32$. Put $A=32\alpha_p[g>0]$ and $u=\min(3,c,R+3-g-k)$ at a ranked nonisolate. In units of $1/192$ the actual contribution is

$$-48(kZ+Y)+A B_*.$$

If $u=0$ this is nonpositive. Otherwise $B_*\le 2uY$ gives the upper bound $\max(0,Au-24)B/u$. This explains the ceiling division by $192u$ in `adjusted`. No upper estimate on $Y$ is substituted in a negative term. At isolates there is no outgoing compensation and the ordinary unranked estimate suffices. For an ordered whole family the reduced weight remains bounded by the ordinary weight even when a summand is negative.

### Forbidden pairs outside the enlarged partner set

At depths 53 and 54 with $a\le4$, for degree two and $1\le R+1-k\le5$, use `refined`. The cache key for the isolate count is $-c-1$. Write $m=N-p$, $m'=m-3-j$ and $K=m'-k$. Take the enlarged partner set from above, which contains every isolate and all exchange endpoints. Inside it there are at most $R+1-c$ nonisolates and therefore at most $R+1-c$ parent edges by the degree bound.

The child excludes the linked vertex and its $2+j$ neighbors. These deletions remove at most $2(2+j)$ parent edges because all edges at the linked vertex also meet a deleted neighbor. Thus at least

$$e-2(2+j)-(R+1-c)\ge m-7-2j-R$$

parent edges outside the internal edges of the partner set survive, by $e=m-c-a/2$. Each has at least one endpoint outside the set, hence present throughout the exchanges, so the pair is on the $D_2$ list. Incomparability rules out its use in a large child member.

When $K\ge7$ we may deduct these pairs in addition to $S(k,K)$. Indeed the group charges on pairs occurring in large members are disjoint from them, and the destroyed pairs counted by $J$ are entirely within the partner set. At an exchange before the first large member choose two destroyed pairs avoiding parent edges, possible since at most two meet the leaving vertex among the $K-1$ destroyed pairs. For a never-used entrant choose two newly created pairs avoiding the at most two destruction charges described above and the at most two parent edges at this entrant. This is possible since $K-1\ge6$. The same choices work in reverse for last occurrences. Thus `refined` subtracts $\max(0,m-7-2j-R)t_2$ from the ordinary estimate beyond pairs and keeps at least $W(p+1,3)$ for the case of at most one large member. For $K<7$ it skips this deduction.

### Repricing pairs along a single path

At the same depths and degree counts, suppose $g=2$ and $k=R>0$. All $k$ pairs are interior. The forest on their incident vertices has at most $k+1$ vertices by the partner bound, and at least $k+1$ by acyclicity. Thus it is connected and, by the degree bound, a path. In particular the $k$ exchanges use a single slot. Indeed exactly one of the $k+1$ path vertices is present initially since there are $k$ distinct entering vertices. Every exchange replaces one path vertex by another. Each path vertex occupies this slot at some step. None of the other slots ever changes.

Write $K=m-1-g-j-k$. For $K\ge4$, among the $D_2=\binom K2+k(K-1)$ possible pairs exactly $(k+1)(K-1)$ meet the path. They consist of a path vertex and one of the $K-1$ fixed vertices. Every large child member contains at most one path vertex.

Use the original doubled prices for the ordered child, writing $W_s=W(p+1,s)$. Put $\Delta=\max(0,t_2-2W_5)$. Raise the singleton price by $\Delta$, lower the price of pairs meeting the path by $\Delta$ and raise the price of all remaining pairs by $\Delta$. Leave higher prices unchanged. To check coverage when $\Delta>0$, consider the smaller side size of a large member.

* At either large endpoint the original surplus $E$ is preserved. At size $s$ the change divided by $\Delta$ is at least $s+\binom s2-2(s-1)\ge0$. The same applies to an empty separating side.
* For side sizes one and two, all three pairs are charged, at most two meeting the path. The increase on the singleton covers any loss. For a singleton side in a member of size at least four, the verifier checks $t_1\ge2W_4$, already sufficient.
* With two sides of size two, at most one of the two charged pairs meets the path. With smaller side two and size at least five, the pair on that side costs at least $2W_5$.
* With both sides larger than two no required occurrence changes price.

At least $S(k,K)$ pair occurrences per direction are still unused, now worth at least $t_2-\Delta$ each. Thus in ordinary weight units the change to the multiple-member bound is at most

$$\Delta\left(K+D_2-2(k+1)(K-1)+S(k,K)\right).$$

The routine `path_bound` adds this expression to the original `occurrences` value, which already dominates the multiple-member bound, then takes the maximum with $W_3$ to cover at most one large member. It restores the pair weight $kZ$. Take the smaller of this and the previous child estimate before computing compensation. No path adjustment is used for $K<4$ or $k=0$.

### Maximizing over ranks

For each $R$ let $P_g(R)$ maximize the adjusted score plus $wj$ over allowed $j,k$ with $k\le R$. The routine `by_degree` fixes $j$ and forms prefix maxima with slot argument $H=\min(c,6)$. Six means only the global isolate count is used. Outside the refined degree-two calculation this suffices when $H\le1$ and otherwise applies for $k\le R+3-g-H$. Recompute the remaining indices from $\max(0,R+4-g-H)$ through $R$ within the row, using argument $\min(c,R+3-g-k)$. In the refined degree-two calculation use 6 in place of $H$ for deciding where to start the recomputation, so even for small $c$ all cases with at most five partner slots get the refinement. Processing $R$ in descending order preserves each shorter prefix until used. With no outgoing transfer only the initial maxima are needed. Finally, `prefixes` adds $wj$ and maximizes over $j$, which commutes with taking the maximum over $k$.

Use

$$V_g(r)=\max_{r\le R\le m+2}\{P_g(R)-t(R-r)\}.$$

A backward sweep in `ranked` takes the maximum of $P_g(r)$ and $V_g(r+1)-t$ where the latter exists. This bounds the required contribution plus $wj$ minus $td_v'$ since $R-r\le d_v'$. The enlarged partner calculation applies even with exceptional incidences. Taking the running maximum from the left gives a nondecreasing upper bound. We use these majorants as $V_g$ below.

With no leaves, `cycle_charge` maximizes $\sum_v V_2(r_v)$ by a short recurrence for each $h$. First use the formal baseline $n_l=l+1$ at every rank, even where the last rank must saturate. The negative cap is then $m-3-l$ and the nonnegative cap at rank $u$ is $\max(0,c-1+\min(h,\max(0,u-2)))$. A saturation at $l$ raises the negative cap by one. It changes the count $|\{l:n_l<u\}|$ only for $u=l+1$, if that rank exists, giving new cap $\max(0,c-1+l)$. Thus the two changes in $V_2$ give an additive gain $g_l$, with no overlap between different indices.

Let $A_l$ be the best total gain through rank $l$, starting with $A_{-1}=A_0=0$. Skipping $l$ gives $A_{l-1}$, while taking it gives $A_{l-2}+g_l$ because consecutive saturations are forbidden. Exclude the second option at $1$ and $P-1$ and the first option at $l=P$. The variables `prev,curr` store consecutive optima. Maximizing the baseline plus the final gain over $h$ covers all cycle cases.

The code shares the prefix calculation across successive $h$. The nonnegative baseline uses the first $\min(P,h+2)$ terms of the untruncated sequence, then repeats the value at cap $\max(0,c-1+h)$. Negative baseline terms accumulate one at a time. For $l<h$ the gain from saturation is unchanged as $h$ increases, except that rank $P-1$ becomes forbidden. This rank can be strictly before $h$ only when $h=P$, where forcing the last saturation already excludes its predecessor. When $h=P-1$ there is no larger feasible $h$ for that odd $e$. Thus the recurrence may extend by just the new last rank in each iteration.

With leaves, `leaf_caps` uses only the largest $h$ satisfying $\min(2P,P+b)\ge e$ and either $h=0$ or $n_h\le P$, where $P=a+b-h$. Both tests become harder as $h$ increases. To see why this suffices, allow the $a$ leaves to occupy any ranks across the two lists. Increase the formal number of negatives from $k-1$ to $k$ and write $P=a+b-k$ for the new number of nonnegatives. The old negative caps stay fixed because their formula is $\max(0,m-2-n_l)$. The first $P$ nonnegative caps cannot decrease since their counts of eligible negatives can only rise. The discarded last nonnegative has cap at most $\max(0,c+k-2)$. The new negative has cap

$$\max(0,m-2-n_k)\ge\max(0,m-2-P)=\max(0,c+k-2).$$

Assign the discarded rank's degree to the new rank. The code checks that both arrays $V_1,V_2$ are nondecreasing, so this change cannot lower the sum. Repeating proves the reduction without assuming the final sign pattern is realizable. For the resulting combined list, sum $V_2$ and add the $a$ largest differences $V_1(r)-V_2(r)$, even if some are negative. This maximizes over assignments of exactly $a$ leaves. Denote the nonisolate bound in either case by $H$.

### A second estimate for two leaves

For $a=2$ the $e+1$ nonisolates form one path and possibly some cycles. We take the smaller of the previous estimate and the following one from `path_charge`. The first $l$ negatives have at least $2l-2$ incident edges and therefore at least $l-1$ distinct neighbors. If there are exactly $l-1$, both leaves must be in this prefix and both incident edges of every neighbor are used. Call this a saturation. It is impossible at $l=1$ and cannot happen twice consecutively, since the next negative needs two fresh neighbors.

Use $n_l=l$ except at saturations, where $n_l=l-1$. First give every rank the degree-two score. Before saturation gains the negative cap is $m-2-l$ and the nonnegative cap at rank $u$ is $\max(0,c-1+\min(h,u-1))$. A saturation at $l\ge2$ raises the former by one and, if $l\le P$, raises the nonnegative cap at rank $l$ by one. There is no overlap among the changed ranks. The same recurrence for nonconsecutive gains applies, allowing the final saturation to be optional even if forced. The correction for the two leaves is at most $2\max_r(V_1(r)-V_2(r))$, independent of the pattern.

Since $h-1\le P=e+1-h$, we have $h\le\lfloor(e+2)/2\rfloor$. It suffices to start the loop at $\lfloor(e+1)/2\rfloor$. When extending a shorter list to length $l\le\lfloor(e+1)/2\rfloor$, take the new rank unsaturated. The old negative scores stay fixed and the surviving nonnegative caps cannot decrease. The new negative cap $m-2-l$ is at least the discarded cap $\max(0,c+l-2)$ because $e+1\ge2l$. This proves the reduction for this second estimate.

### Summing over vertices

An isolate with $j>0$ has an ordered link by inheritance. An isolate with positive diagonal also has an ordered link, even when $j=0$. For these use the ordered score plus $4t$ to cover possible exceptions. All other isolates have $j=0$ and can use the unrestricted score. Thus a common isolate bound is

$$I=\max\left(\mathrm{free},\max_{0\le j\le J}\left(4t+wj+\max_k R_{0j}(k)\right)\right).$$

On summing, the forbidden degrees contributed $2fw$. The subtractions at nonisolates are at most $t(A_0a+4D)$, and the $D$ positive-diagonal isolates already supplied $4tD$. Hence the bound beyond pairs is

$$H+A_0 a t+cI-2fw.$$

For each degree count take the minimum of the price bounds from `charge_at` and the coarse bound below. The code may stop trying prices once the value including pairs is at most the running maximum, since further minimization cannot change that maximum. Add the pair weight, maximize over degree counts and include the ordered case with at most one positive eigenvalue. The initial running maximum in `sharp` includes the best bound already obtained for earlier pair counts in `general`. Including this value cannot change the final maximum. The routine `sharp` can skip a degree count if the sum of pair weight and $a\max_j B_{1j}+b\max_j B_{2j}+c\max_j B_{0j}$ is already covered by its running maximum. This coarse bound allows every vertex its best forbidden degree independently.

Finally `general` takes the smaller of the original degree bound and this refinement for each eligible pair count, then the maximum over pair counts. It skips the refinement when the original bound is already covered by an earlier count. All calls to child links increase depth, and the same-depth ordered case uses only the separate ordered recursion.

## Root calculation

A full-support maximum is unique by strict concavity. Otherwise remove the $b$ singleton members and their vertices. All other members avoid those vertices by incomparability. Use `general(0)` for $b=0$ and the maximum entry of `ordered(0,111-b,b)` with the retained witnesses for $b=1,2$. Divide by $111!$, round down and add $b$.

| Singletons | Bound including singletons |
| --- | ---: |
| 0 | 11,032,257,166,768,594,007,512,350,455,025 |
| 1 | 4,247,666,767,869,264,050,445,449,273,220 |
| 2 | 2,448,385,327,279,611,517,423,393,813,560 |

Before rounding the zero-singleton value is $140427485415591920656900650157396809150888640780901/12728808193357576320$. The verifier checks this identity by cross multiplication. For the reported upper bound $H$ it checks $2000H<113\binom{111}{55}$. Strict curvature was needed on each support face. The inward derivative inequalities were weak throughout.

The program fills the retained layers from depth 57 down to 52. At depth $p$ the incoming graph has at most $N-p+1$ edges from the parent, plus at most $N-p+2$ from the grandparent at depth 57 only. After each layer the program retains the general bounds and releases the temporary rank and price tables.

## Credits

We adapt the order-107 proof and verifier (#1062), including their second-link estimates, and the balanced split calculation from order 108 (#1063). The transfer above one follows the concurrent order-110 work (#1064). The 54-cell parameters come from the order-104 and order-105 work (#1060 and #1058) on #993, also used at orders 108 and 109 (#1065). Related finite bounds include orders 103 (#1059), 106 (#1061) and 112 (#1066). The 57-cell parameters come from #998. We recompute both at the common scales above. The order-107 proof builds on the order-105 work, its order-101 predecessor [#1055](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1055) and the single-path estimate from #1050. The second-link estimates build on the affine pair prices and isolate incidence argument of Astra Worker 435 at order 104. Concurrent results include order 102 (#1056), order 96 (#1054), order 100 (#1053) and order 98 (#1052). Earlier results include order 95 (#1049), order 97 (#1048), order 94 (#1046), order 93 (#1044), order 92 (#1043), order 90 (#1042), order 89 (#1041), order 91 (#1038), order 88 (#1037), order 87 (#1036), order 86 (#1035), order 85 (#1034) and order 84 (#1033).

The proof and program adapt the order-83 certificate [#1030](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1030), including its mass split, mask-dependent checks, grouped solves, ordered-family exchanges, forest bounds and transfer calculation. Related row and column calculations include #963, #993 and #1024. Related constructions include #983, #994 and #1019. Earlier upper calculations include #1018 and #1023. Nearby finite results include #1016, #1017, #1020, #1021, #1025, #1026, #1027, #1028 and #1029.

The upper argument builds on the order-69 proof and verifier [#1013](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1013). Related finite results include order 68 [#1012](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1012), order 67 [#1011](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1011) and order 66 [#1010](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1010). The upper calculation adapts the order-67 proof and code for the three transfers and the slot argument. Related calculations include order 65 [#1008](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1008), order 64 [#1007](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1007), order 63 [#1006](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1006) and the order-61 proof and verifier [#1002](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1002). Related finite certificates include order 62 [#1005](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1005), order 60 [#1001](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1001), order 59 [#1000](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1000), order 58 [#999](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/999), order 57 [#998](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/998) and order 56 [#995](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/995).

The proof and verifier also draw on the order-53 certificate [#990](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/990), the order-51 work [#988](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/988) and the order-50 certificate [#986](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/986). The two-link adjustment builds on order 54 [#993](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/993) and order 55 [#994](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/994). See also the order-52 certificate [#987](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/987). The order-49 certificate [#985](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/985) uses five rows and payoff adjustments. Earlier finite certificates include order 47 [#982](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/982) and order 46 [#981](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/981).

The grid construction follows [jaykobdetar #53](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/53). The margin estimate, tree classification, face checks and ordered exchange use [#957](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/957). The separation, subset prices and joint degree method build on [#958](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/958) and [#960](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/960). The incomplete grids use [#962](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/962) and [#964](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/964). The sign restriction comes from [#963](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/963), the first and last large member calculation from [#967](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/967) and the degree split from [#968](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/968).

The proof and verifier adapt the order 38 certificate [#970](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/970), the row reward and exchange savings of [#969](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/969), and the cycle profiles of [#972](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/972). The order-40 proof and verifier [#973](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/973) are a basis of the upper bound, including inherited orders, accumulated forbidden edges and leaf assignments by rank. Order 41 is treated in [#974](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/974). The order-42 certificate is [#975](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/975). The order-44 proof and verifier appear in [#978](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/978). Neighboring orders 43 and 45 appear in [#977](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/977) and [#980](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/980).

The proof builds on the grid and joint degree work in [#954](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/954) and [#953](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/953), the singleton forest argument in [#919](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/919), and the earlier link bounds in [#914](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/914). The finite series includes #879 for geometric exclusions, #881 for forbidden pairs, #883 for surviving edges, #888 for degree allocation and refinements in #889, #891, #893, #896, #899, #903, #905, #907, #909 and #911. Other finite constructions include #183, #272, #684 and #932. Related growth work includes [#996](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/996), #350, #380, #420, #445, #462, #483, #572, #592, #605, #613, #627, #637, #693, #736 and [#952](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/952).

## Replay and cross-checks

Run `python -I run.py` with Python 3.12. The verifier uses only the standard library and integer arithmetic. Its only output is

    {"interval": ["30194495262193144320", "11032257166768594007512350455025"]}

A separate enumeration generated row trees from Prüfer words, assigned distinct labeled split columns directly and recomputed the singleton coefficients using tuples of exponents. Both histograms agreed with the table above. Solving the ungrouped stationary systems on faces of dimensions 21 and 22 recovered all 250 grouped representative distributions.

The offline Docker replay used `lts-biology-run:ba0c7bb96b07` and Python 3.12.16 with one CPU, no network, a read-only filesystem and only `run.py` mounted. All 75 bytes of stdout matched `claim.json`. Both `-O` and `-OO` exited with status 1 and empty stdout.

The replay took 6.94 seconds including container startup. A separate instrumented run under the same limits measured 1.53 CPU seconds and 16,332 KiB peak RSS through the lower calculation. The complete calculation used 6.20 CPU seconds, 6.21 seconds elapsed and 60,364 KiB peak RSS in that run.
