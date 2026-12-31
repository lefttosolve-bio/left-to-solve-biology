# Finite ESS bounds for 89 strategies

For the [maximum ESS problem](https://lefttosolve.com/biology/p/max-number-of-ess), let $U_{89}$ be the largest number of evolutionarily stable strategies for a rational symmetric payoff matrix of order 89. We prove

$$3{,}904{,}341{,}770{,}327{,}040\le U_{89}\le 3{,}728{,}377{,}505{,}551{,}178{,}463{,}726{,}861.$$

One explicit integer game has **exactly 3,904,341,770,327,040 ESSs**. The verifier checks that this count raised to the power 24 exceeds $15120^{89}$. The universal upper bound is **92.8181% below** the Sperner bound $\binom{89}{44}=51{,}913{,}710{,}643{,}776{,}705{,}684{,}835{,}560$, rounded to four decimal places. It applies to every real symmetric matrix, including inactive payoff ties. The exact optimum remains open.

We combine the 28-strategy grid of #53 with a shifted version of the 61-strategy game of #1002. The count uses labeled column assignments and exact payoff signs for every completion. We also solve for 2,000 representative distributions on the combined matrix. For the upper bound we count complements of supports. We refine the order-85 calculation in two places. We charge triples consisting entirely of free vertices against unused pair degrees in the other order of linking. When the allowed partners of a vertex form a single path of exchanges, we give pairs outside that path a separate price.

For symmetric payoffs, evolutionary stability is equivalent to strict local maximality. For a feasible unit direction $v$ from $x$, the payoff change at distance $t$ is $2t v^TAx+t^2v^TAv$. The ESS comparison with mutants on this ray requires $v^TAx\le0$ and, in case of equality, $v^TAv<0$. These conditions are necessary for a strict maximum. They suffice uniformly in $v$ because the feasible unit directions form a compact set, defined on the sphere by zero coordinate sum and nonnegative entries off the support. Near directions of equality the quadratic coefficient stays negative. On the compact remainder the linear coefficient is strictly negative and bounded away from zero, and the quadratic coefficient is bounded above.

## The matrix and the mass split

Take $A=\operatorname{diag}(A_1,A_2)$ with zero cross entries. The first 28 strategies are all cells $(r,c)$ of a four by seven grid in increasing order of $4c+r$, starting at zero. With brackets for indicators, set

$$(A_1)_{(r,c),(s,j)}=[r=s][c=j]-14{,}000{,}000([r=s]+[c=j]).$$

The remaining 61 strategies use the matrix $A_2$ specified below. Its entries are strictly negative, as checked by the verifier. We include a uniform shift of $-M$ in this block, which leaves its within-block payoff differences unchanged. For a distribution $x$ in the first block with row and column sums $R,C$, the objective satisfies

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

### The second block

Number rows $0,\ldots,4$ and columns $0,\ldots,19$. Retain cell $(i,c)$ when mask $m_c$ has bit $2^i$, in increasing order of $5c+i$. The column masks are

$$(7,7,7,11,11,11,13,13,14,19,19,21,21,22,25,25,26,28,28,30).$$

Use $L=10^{10}$, $R=10^{15}$, $M=200LR^2$, $q=(4,3,3,3,3)$ and $d=(1967,-450,883,-367,-2033)$. Set the row and column targets to

$$T_i=\frac{q_i L+4(L/5-d_i)}{20L},\qquad D_c=\frac1{20}.$$

For each mask $m$, the table gives $h^m_{ij}$ in lexicographic order of pairs of retained rows and shifts $u^m_i$ in increasing order of retained rows. The corresponding tuples in the verifier’s `DATA` include zeros for absent rows and pairs.

| Mask | Pair adjustments | Cell shifts |
| ---: | --- | --- |
| 7 | -46567, -48917, -47417 | -42833, -41183, -49250 |
| 11 | -44917, -45000, -47250 | -49250, -49250, 42500 |
| 13 | -49250, -45000, -47583 | -42500, -49250, 49250 |
| 14 | -34250, -39917, -35500 | -49250, -45083, 43500 |
| 19 | -25583, -24000, -31250 | -29917, -49250, 44167 |
| 21 | -34917, -33333, -37917 | -28833, -49250, 49250 |
| 22 | -23083, -29833, -24750 | -42750, -36083, 49250 |
| 25 | -26000, -24533, -31917 | -49250, 22300, 24300 |
| 26 | -3500, -9167, -15917 | -18750, 49250, 35250 |
| 28 | -23167, -24833, -31917 | -49250, 27000, 29000 |
| 30 | 49250, 25167, 15500, 41583, 35917, 8083 | -49250, 38417, -11250, -49250 |

Put $P^m_{ii}=0$, $P^m_{ij}=P^m_{ji}=L+5h^m_{ij}$ for $i<j$ and $a_{ic}=MT_i+u^{m_c}_i$. Extend the pair adjustments by zero for pairs involving an absent row, as in the code. With brackets denoting indicators, define

$$ (A_2)_{(i,c),(j,b)}=-M+a_{ic}+a_{jb}-M[i=j]-(M+20P^{m_c}_{ij})[c=b].$$

Since $20L$ divides $M$, all row rewards are integers. The verifier builds this matrix and checks its dimension, integrality and symmetry. For a distribution $x$, let $r,s$ denote its row and column margins and put $B_{(i,c),(j,b)}=20P^{m_c}_{ij}[c=b]$ and $u_{ic}=u_i^{m_c}$. On the simplex,

$$x^TA_2x=\text{constant}-M(\|r-T\|^2+\|s-D\|^2)+2u^Tx-x^TBx.$$

Here $|u_{ic}|\le L/100$ and $0.99L\le P^m_{ij}\le1.01L$ for different retained rows. In particular $0\le B_{kl}\le 40L$.

### Tree flows and the margin estimate

Consider any tree on the five rows. Give each of its four edges a different labeled column retaining its two endpoints. Assign the other sixteen columns as singletons, $q_i$ to row $i$, respecting the masks. This defines a candidate support. The following construction proves feasibility at margins $T,D$ for every candidate. The enumeration below finds such candidates, so it also proves existence of a comparison distribution for this block.

In units of $1/(20L)$ give each singleton mass $L$. The remaining demand at row $i$ is $20LT_i-q_i L$. Root the tree at row zero. Process edges from the leaves upwards. On the edge from parent $i$ to child $j$, give the child its remaining demand $b$, give the parent $a=L-b$ and subtract $a$ from the parent's demand. The routine `layout` checks both masses exceed $L/10$ and the final root demand is zero. It tests every four-edge subset of the ten row pairs, keeping exactly the 125 connected ones by reachability. Each row tree gives a bipartite tree by subdividing its edges with their assigned columns and attaching the singletons. This tree has 25 vertices and 24 edges.

Let $y$ be a comparison distribution with these target margins. At any local maximum $x$ on the second block simplex, or on a candidate face with $y$ on the same face, the derivative towards $y$ is nonpositive. Thus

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

Multiply payoff differences by $L$. Within column $c$ of mask $m$ the terms depending on the tested row $i$ are

$$v_i+Lu_i^m-\sum_jP^m_{ij}Y_{jc},\qquad v_i=LM(T_i-r_i).$$

All row potentials may be shifted by a common constant. Set $v_0=0$ by this convention. At a split column from parent $i$ to child $j$, active equality gives

$$v_j=v_i+L(u_i^m-u_j^m)+P^m_{ij}(Y_{ic}-Y_{jc}).$$

The routine `gaps` computes integer potentials $\widehat v$ with prescribed flows $a,b$ substituted for the two masses. Every root path has length at most four, so the error in each potential is at most $8(1.01L)\epsilon$. At each other retained row $k$ the computed gap relative to $i$ is

$$\widehat v_k-\widehat v_i+L(u_k^m-u_i^m)+P^m_{ij}b-P^m_{ki}a-P^m_{kj}b.$$

The error in this scaled difference is at most $(16+3)(1.01L)\epsilon<20L\epsilon<L$. Every computed split gap has absolute value greater than $400L$. At a singleton the computed inactive gap is at most the range of $\widehat v$ plus $2L^2/100$ minus $0.99L^2$. The range is checked below $0.9L^2$, and the same error bound applies. All singleton gaps are strictly negative. These estimates apply to every completion of a fixed tree and four split masks, even though the shifts can change the stationary masses in the singleton columns.

A positive inactive gap permits a profitable inward direction. With all gaps negative, the only feasible directions of zero derivative lie in the face, where the curvature is strictly negative. This proves that a candidate gives exactly one ESS if all split gaps are negative and none otherwise.

### Counting labeled supports

The routine `singleton_table` enumerates the $\binom{20}{4}=4{,}845$ unordered sets of four labeled split columns. It records their multiplicities by sorted tuple of masks. There are 686 such tuples. Permuting labels within each mask type carries any one set to any other of the same type, so the number of singleton completions is constant within each class.

Fix such a set $F$ and write $I_c$ for the rows retained in column $c$. The number of completions is

$$[z_0^4z_1^3z_2^3z_3^3z_4^3]\prod_{c\notin F}\left(\sum_{i\in I_c}z_i\right).$$

Each factor chooses the row of a particular labeled column. Split the 16 factors into two groups of eight. For each group, `poly` starts with coefficient one at the zero vector and multiplies by one factor at a time. It encodes an exponent vector $a$ by $\sum_i5^i a_i$. Discarding terms with $a_i>q_i$ is exact because exponents can only increase. All retained digits fit in base five. Subtracting a retained code from $\sum_i5^i q_i$ gives the complementary exponents without borrowing. The dot product of complementary coefficients counts the assignments. Every class has a positive count.

For each tree, enumerate an ordered mask tuple with the mask on each edge retaining both endpoints. Discard tuples whose sorted key is absent from the table. For a key occurring $b$ times in the enumeration of labeled sets, let $k_m$ count its copies of mask $m$. The number of placements on the tree is $b\prod_m k_m!$ because the labels within each mask can be bijected to their assigned edges in any order. Multiply by the completion count for that key. The split columns of a support recover its labeled tree and all other cells recover its singleton assignment, so there is no duplication.

There are 16,686 tree and ordered mask cases. The table counts placements and completions by the number of positive inactive gaps. The 2,910,158,484 completions with at least one positive gap are excluded from the product.

| Positive inactive gaps | Labeled split placements | Completed supports |
| ---: | ---: | ---: |
| 0 | 143,797 | 48,416,936,636 |
| 1 | 8,835 | 2,839,368,372 |
| 2 | 228 | 70,790,112 |
| Total | 152,860 | 51,327,095,120 |

### Direct integer checks on the matrix

For each of the 16 first-block trees we work directly with the ten active cells, one per group, with $F$ the identity and $A'$ the principal submatrix on the support. For each of the 125 second-block trees, the verifier finds one actual completion of a passing placement by assigning the singleton columns recursively. It solves for the distribution as follows.

Group the singleton cells of each row together and leave the eight split cells separate. This gives thirteen groups. For group totals $y$, put $F_{ig}=12/|g|$ on group $g$ and zero elsewhere. The distribution with equal masses in each group is $Fy/12$. Within a singleton group the terms depending on redistributing its fixed total are $2\sum u_i x_i-M\sum x_i^2$. Completing the square shifts the equal allocation by $(u_i-\bar u_g)/M$ at each cell. The gain on the affine space is independent of the group totals, so solving for those totals uses $A'=F^T(A_2)_{SS}F$.

With $b$ the last group, let $E$ have columns $e_i-e_b$ for all other groups. Write $y=e_b+Ev$. The system is

$$Hv=E^TA'e_b,\qquad H=-E^TA'E.$$

Bareiss elimination updates the upper triangle and augmented column by two by two determinants divided by the preceding leading minor, initially one. By the bordered minor identity the pivots are the leading minors. Positive pivots verify positive definiteness and every division checks its remainder. Back substitution recovers $(\det H)y$. In the first block this already gives the desired vector on the support. In the second block restoring the within-group shifts gives $z=12M(\det H)x$. The code checks the sum and exact support, equality of active entries of the block matrix times $z$ and strict inequality at every inactive cell.

### Combined representatives

Before combining blocks the verifier divides each vector and its active payoff by their common greatest divisor. Write $z_1,z_2$ for the integer vectors of two representatives with unnormalized active payoffs $-u,-v$. Then $z=(vz_1,uz_2)$ has equal active payoffs $-uv$. After normalization this is the unique split derived above. The code computes $A(z_1,0)$ and $A(0,z_2)$ once per representative and combines them by linearity. For every one of the $16\cdot125$ pairs it checks positivity on 34 coordinates, equality of the active payoffs and all 55 strict inactive inequalities.

For completeness, strict curvature on the combined face also follows directly. Using normalized distributions $x,y$ and values $-a,-b$, write any tangent vector as $(p+\alpha x,q-\alpha y)$ with $p,q$ of sum zero on their respective supports. Stationarity cancels both cross terms, leaving $p^TA_1p+q^TA_2q-(a+b)\alpha^2$, strictly negative for any nonzero tangent vector. This gives uniqueness of the stationary solution on every combined support. The two supports are recovered by intersection with the blocks, so the exact count is

$$80{,}640\cdot48{,}416{,}936{,}636=3{,}904{,}341{,}770{,}327{,}040.$$

## Geometry for the upper bound

Now $A$ is arbitrary and symmetric. Write $Q(v)=v^TAv$. On the support face of a strict local maximum the first derivative in every tangent direction is zero and $Q$ is negative definite on that tangent space. Otherwise there is a flat or upward curving line. Strict concavity on the face precludes any other local maximum there, even on its boundary. Thus supports are unique and incomparable. For distinct maxima $x,y$ we also have $Q(y-x)>0$, since a quadratic with strict local maxima at both ends of a segment must curve upward.

Use the complements of supports as members of an antichain. A link at $P$ keeps members containing $P$ and removes $P$ from each. The points are still strict maxima on the simplex with the coordinates of $P$ fixed to zero. Taking subfamilies is always allowed. Restricting the available vertices for missing sets does not require any more coordinates to be fixed to zero.

### Ordering and separation

Call a family ordered if the points can be ordered so every nonempty positive combination of forward displacements has positive $Q$. This property passes to subfamilies and links since the same displacements are used. A singleton member makes the family ordered. Indeed, if there is another point, $Q$ on the sum-zero space has a positive direction and is negative definite on the codimension-one subspace tangent to that singleton's facet. Completing the square gives coordinates $Q=s^2-\|u\|^2$. Use a common origin and order by $s$. For every forward difference $s>\|u\|$, a condition preserved by positive combinations. Families of size at most one need no comparison.

Fix an interior point $y$ in the order, with missing set $S$. Every other point $x$ has positive total mass on $S$ by incomparability. Restrict $x-y$ to $S$ and divide by that mass to get a probability vector. The convex hull of the earlier vectors is disjoint from that of the later vectors. Otherwise subtract the earlier convex combination of the full normalized displacements from the later one. The result has positive $Q$ by the order, yet vanishes on $S$ and is tangent at $y$.

Strictly separate the two compact convex hulls, for example by the perpendicular bisector of a shortest segment joining them. Since the vectors have sum one, absorb the threshold into the linear functional. It is positive on earlier vectors and negative on later ones. Partition $S$ into $B,C$ by putting positive coefficients in $B$, negative coefficients in $C$ and assigning zeros arbitrarily. Both parts are nonempty. No earlier member contains $B$ and no later member contains $C$. At the first point take $B$ empty, $C=S$, and at the last take the reverse, using incomparability.

In particular singletons must be endpoints. Every link has at most two singleton members, so linking at one vertex shows the graph of pair members has maximum degree two. An interior pair has one vertex entering, absent from all earlier members, and one leaving, absent from all later members. If there is a singleton, reverse the order if necessary to put it first. The earliest edge of a hypothetical cycle is interior because a singleton precedes it and the rest of the cycle follows it. The other cycle edge at its leaving vertex would then occur later, a contradiction. Thus the pair graph is a forest in that case.

## Counting by weight

Put $N=89$. At depth $p=|P|$ assign each residual member of size $s$ the integer weight

$$W(p,s)=\frac{N!\,s!}{(p+s)!},\qquad 1\le s<N-p.$$

Initially every member has weight $N!$. For $s\ge2$ the identity $sW(p+1,s-1)=W(p,s)$ counts its weight by summing over all its vertex links.

The tables count members of size at least two on $m$ available vertices. For a fixed pair count $e$ we bound their total weight. The ordered table returns all such bounds indexed by $e$, and the general table returns their maximum, using the adjusted targets at depths 41 through 44 defined below. Only realizable cases need to be covered. For $m<2$ or $p\ge N-2$ the weight is zero. Otherwise we include $eW(p,2)$ directly. All recursive links increase $p$ and decrease $m$.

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

The routine `occurrences` caches this bound by depth, vertex count and exchange count. At shallower depths the ordered table uses a vertex bound. At a vertex of pair degree $g$, the link of larger members avoids the $g$ neighbors. The incident pairs supply $g$ singleton witnesses. The order passes down even if $g=0$, so the score is the maximum entry of `ordered(p+1,m-1-g,g)`. At $p<35$ sum these scores by the degree calculation below. At $p\ge35$ use the occurrence bound alone. This stops the ordered recursion at that depth.

### Retaining forbidden edges across several links

The routine `general(p,f)` counts weight on all $m=N-p$ remaining vertices. Besides the graph $G$ of actual pairs, keep a simple graph $F$ of $f$ forbidden pairs. It has two properties.

1. No current member contains an edge of $F$.
2. The link at either endpoint of each edge of $F$ is ordered.

Initially $F$ is empty. We discard it outside depths 41 through 45, which only weakens the requirements. The graphs are disjoint, so $e=|G|\le\min(m,\binom m2-f)$. For $m=3$ only pairs can contribute. Otherwise, for each vertex $v$ let $g,j$ be its degrees in $G,F$, respectively. To bound the contribution from larger members take their link at $v$.

* If $g>0$, the incident pairs become singleton witnesses. If $g=0$ and $j>0$, the second property of $F$ supplies the order. In both cases the larger members in this link avoid all $g+j$ neighbors by incomparability or the first property. Use the maximum of `ordered(p+1,m-1-g-j,g)` after the adjustment below. No forbidden edges need to be passed to this ordered calculation.
* If $g=j=0$, use the general child bound, called `free` in the code. All edges of $G\cup F$ survive the link. The old prohibitions still hold and incomparability forbids every actual pair in a larger member. Each endpoint of an edge of $G$ had an ordered link because that link included a singleton. For an endpoint of an edge of $F$ we already had an ordered link. Linking there and at $v$ commutes, and an order passes to subfamilies and links. This proves the second property for the whole union.

At depths 40 through 43 pass just $G$ to the free child. At other depths pass the union $F\cup G$. Forgetting edges preserves both required properties. This gives at most $1,1,1,1,2$ layers of maximum degree two at depths 41 through 45 respectively. With $d_p$ the indicated number of layers and zero elsewhere, the forbidden degree satisfies $0\le j\le J=\min(f,2d_p)$. The code uses width $J+1$.

### Transferring weight between two orders of linking

The nonzero transfer rates are $(A_{40},B_{40})=(11,0)$, $(A_{41},B_{41})=(28,0)$, $(A_{42},B_{42})=(34,0)$ and $(A_{43},B_{43})=(0,38)$. Both entries are zero elsewhere. These letters denote integer numerators in this section.

The target of the general table counts pairs in full. For a member of size $s\ge3$, sum the ordinary vertex contributions $W(p+1,s-1)$, discounting each contribution whose vertex has $j>0$ by the fraction

$$\frac{A_{p-1}+[s=3]B_{p-1}}{60}.$$

In addition, at each vertex with $j>0$ the target includes a credit

$$C_{gj}=\frac{(A_{p-1}+B_{p-1})(2-g)}{180}W(p,3).$$

Take $C_{g0}=0$ and omit the term at depths with no incoming transfer. This credit pays for certain triples in the preceding calculation, as shown below. The target is integral since $W(p,3)=3W(p+1,2)$ at the relevant depths. For each nonzero rate at $p$ the verifier checks divisibility by 60 of every relevant $W(p+2,t)$ with $t\ge2$. For an incoming discount at depth $p+1$, the range is $2\le t\le N-p-3$, since the original missing set must be proper. The ordered table always uses ordinary weights. If the whole family is ordered, add $(2m-2e)W(p,3)$ to its ordinary bound at depths with incoming transfers. This dominates all credits because $\sum_v(2-g_v)=2m-2e$ and $A_{p-1}+B_{p-1}\le60$.

Consider a vertex $i$ with $g+j>0$ at depth $p$. Let $x$ be the ordinary weight of its ordered child excluding singleton witnesses, with $k$ pairs of weight $Z=W(p+1,2)$ each. Its contribution to the current target requires subtracting

$$[j>0](A_{p-1}x+B_{p-1}kZ)/60.$$

Also add $C_{gj}$ at this vertex. At free vertices, those with $g=j=0$, the general child bounds its own target. This includes credits for the current calculation, but the discounts may leave it below the ordinary weight needed. We compensate by adding weight at the ordered children as follows.

Fix a member $S$ of size $s\ge4$. Taking the link first at a free $v\in S$ and then at $i\in S$ incurs a discount only when $A_p+B_p>0$ and $i$ is incident to the new forbidden graph, exactly the current $G$. Thus $g_i>0$. We charge that discount to the link taken first at $i$. If $l$ vertices of $S$ are free, the required addition there for this member is

$$\frac{A_p+[s=4]B_p}{60}\ l W(p+2,s-2)
=\frac{A_p+[s=4]B_p}{60}\ \frac{l}{s-1}W(p+1,s-1).$$

A current triple becomes a child pair and needs no compensation. This accounts once for every discount incurred by a free child, independently of the incoming subtraction at the current depth. It proves the recursion by backward induction as long as we cover these additions.

Write $L=4$ for the default estimate $l/(s-1)\le1$. For $L\in\{0,1,2,3\}$ we require that at most $L$ vertices of each large member of the ordered child are free. We derive these limits below. For all $L$ we can save part of the transfer on triples by using the credits included in the free children.

### Paying for the extra discount on triples

Only triples in the ordered child can need the $B_p$ term. In that child there are $m'=N-p-1-g-j$ available vertices, $g$ singleton witnesses and $k$ pairs. Select $\max(0,k+g-2)$ interior pairs as in the exchange argument. There are

$$K=m'-\max(0,k+g-2)$$

slots. There can be at most $\max(0,2K-4)$ triples. Indeed if $K<3$ no large member fits. Otherwise first and last slot occurrences among large members have total budget $2K$. With two or more large members, the first and last together use at least six occurrences. Every triple strictly between them uses at least one more, because one side of its nonempty separation partition has size one. Allowing both ends to be triples gives $2K-6+2$. With at most one large member the bound also holds.

Consequently the triple weight is at most

$$T=\min\big(x-kZ,\max(0,2K-4)W(p+1,3)\big).$$

Fix this ordered child at $i$ with $g>0$. For each free vertex $v$ let $d_v$ be its degree in the child's graph of $k$ pairs. The number of child triples consisting entirely of free vertices is at most

$$2-g+\sum_{v\text{ free}}(2-d_v).$$

Indeed, each such triple requires at least one first or last occurrence of a free vertex, by separation at an interior position and directly at an endpoint. An interior pair uses a first occurrence at one vertex and a last occurrence at the other. An endpoint pair uses first occurrences at both vertices or last occurrences at both. These charges are distinct. Thus the sum alone bounds the available occurrences on free vertices. The verifier allows an extra $2-g$ as slack.

A triple with at most two free vertices requires at most two thirds of its full transfer. To cover the remaining third on the all-free triples, the credit at vertex $i$ of the free child at $v$ supplies

$$\frac{A_p+B_p}{180}(2-d_v)W(p+1,3).$$

Indeed $i$ is incident to that child's forbidden graph $G$, and its pair degree there equals $d_v$, since either order of linking counts the same parent triples containing $i,v$. For each ordered $i$ and free $v$ this credit is used at most once. Thus we need to cover only the additional $2-g$ possible triples locally.

Write $X=x-kZ$ and $P=\min(T,(2-g)W(p+1,3))$. For $g>0$ the code uses the following numerator $J_L$ for the local addition, with denominator $720=12\cdot60$.

$$
\begin{aligned}
J_0&=0,\\
J_1&=4(A_p+B_p)T+3A_p(X-T),\\
J_2&=2J_1,\\
J_3&=A_p(9X+3P)+B_p(8T+4P),\\
J_4&=A_p(8X+4\min(X,H+P))+B_p(8T+4P).
\end{aligned}
$$

For $L=0$ no addition is needed. For $L=1,2$, the free fraction is at most $L/3$ on triples and $L/4$ on larger members. For $L=3$, we use $3/4$ for the $A_p$ term except on the extra all-free triples and $2/3$ for the $B_p$ term with the same exception. The fraction beyond $3/4$ on triples covered by credits is at most the third already paid. At $L=4$ we use the full fraction on larger sizes and two thirds on triples except for the extra all-free triples.

Here $H$ is an independent bound on the weight of members of size at least four in the child. In the $A_p$ part of $J_4$, start with two thirds of $X$ and allow an additional third on the union of those members and the extra all-free triples. Its weight is at most both $X$ and $H+P$. The $B_p$ part only uses the upper bounds on triple weights. In $J_1,J_2$ substituting $T$ for the actual triple weight is safe since $4(A_p+B_p)\ge3A_p$.

To compute $H$, use the same $K$ slots and $h=\max(0,k+g-2)$ exchanges as for $T$. If $K<4$ use zero. Otherwise `other_bound` uses

$$H=2K W(p+1,4)+\sum_{r\ge2}t_r\left(\binom{K}{r}+h\binom{K-1}{r-1}\right),$$

where the prices are for depth $p+1$ and cap $K$. Repeat the doubled occurrence argument on members of size at least four. A partition with a side of size zero or one uses at least one singleton occurrence, now priced at $2W(p+1,4)$. All other partitions were already covered by prices of rank at least two. No deduction for end members or lost pairs is taken here.

The function `adjusted` returns

$$R_{gj}(k,L)=x-\left\lfloor\frac{[j>0](A_{p-1}x+B_{p-1}kZ)}{60}\right\rfloor
+\left\lceil\frac{[g>0]J_L}{720}\right\rceil+\lceil C_{gj}\rceil.$$

At fixed indices this score is nondecreasing in integer $x$. Increasing $x$ by one raises the subtracted floor by at most one, and the bonus cannot decrease because $T$, $P$ and $X-T$ are nondecreasing. Thus we may substitute the ordered upper entry for $x$. Write $R_{gj}(k)$ for the default with $L=4$. An ordered link with $g=j=0$ can always be charged its ordinary weight since neither adjustment is needed there.

### Allocating vertex degrees

Write $B_{gj}$ for `free` if $g=j=0$ and for $\max_k R_{gj}(k)$ otherwise in the general calculation. In the ordered calculation use the original child scores. The degree calculation applies both here and in the ordered recursion with $f=J=0$.

If $u$ vertices have actual degree two then the numbers of vertices of degrees zero, one and two are $m-2e+u$, $2e-2u$ and $u$. We have $\max(0,2e-m)\le u\le e$. A nonempty forest has at least two leaves, reducing the upper endpoint to $e-1$. The same reduction applies to any simple graph with one or two edges.

For integers $r,d$ with $d>0$ put $H_g=\max_j(dB_{gj}-rj)$ over the allowed range $0\le j\le J$. Since the forbidden degrees sum to $2f$, the weight beyond pairs is bounded by

$$\left\lfloor\frac{(m-2e)H_0+2eH_1+u(H_0-2H_1+H_2)+2fr}{d}\right\rfloor.$$

Take the larger endpoint value in $u$. For $f>0$ the function `allocation` tries the three slopes $(B_{gJ}-B_{g0})/J$ for $r/d$ and takes the smallest bound. When $f=0$, only $j=0$ is possible and no slope is needed. Each choice is valid separately. The ordered table uses $f=0$ and the same degree calculation.

## A sign restriction on triples

The additional bound in `sharp` is used at depths 40 through 45 with $m=N-p$ and $e\ge3$. We work in the current simplex after linking, so a pair or triple means a residual missing set. Call vertices incident to the pair graph $G$ nonisolates. Only the counted members are needed here.

A pair member gives a negative definite tangent space of codimension two in the sum-zero space $V$. Thus $Q$ has at most two positive eigenvalues there. With at most one positive eigenvalue the family is ordered. Indeed, if there are two or more points, diagonalize to $s^2-\|u\|^2$ with possible extra null coordinates and order by $s$ as before. The routine includes the ordered bound with the credit allowance for this case.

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

Rank the negatives by decreasing absolute value and the nonnegatives by decreasing value. Break ties arbitrarily. At most $d=\min(a,h)$ of the negatives are leaves. At most $H=b-(h-d)$ nonnegatives have degree two, since at least $h-d$ degree-two vertices are negative. Using these upper bounds together allows us to dispense with a separate loop over the actual number of negative leaves.

For the first $l$ negatives, the sum of degrees is at least $E_l=l+\max(0,l-d)$. Each neighbor must have value strictly above the absolute value of negative number $l$. If $l>d$, some negative in this prefix has two distinct neighbors. Each neighbor serves at most two edges, and at most $H$ neighbors can serve a second edge. Consequently at least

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

We can also use the partner count to sharpen the transfer. In the ordered link at $i$ let $Y$ consist of the allowed partners from the sign calculation, intersected with the available vertices. It contains every free vertex, since all isolates were allowed. We have $|Y|\le r+1$ even when the partner count is zero. All $u$ pairs from nonexceptional triples have both endpoints in $Y$. At most $2-g$ of these pairs occupy order endpoints because of the singleton witnesses. Select $\max(0,u+g-2)$ of the interior ones for exchanges, ignoring the other pairs for this argument.

Every selected exchange replaces one vertex of $Y$ by another. The initial set excludes each distinct entering vertex, so at every position the current set contains at most $r+1-\max(0,u+g-2)$ vertices of $Y$. Every large member in the link fits inside that current set. Use

$$L=\min(4,c,r+1-u+2-g).$$

The limit $c$ holds because every free vertex is an isolate. If $L<4$ and $L<c$, at most $L$ vertices of $Y$ are present in the current set at any time. This remains true for $u=0,g=1$, when the formula allows one extra vertex. In particular this limits the number of free vertices in each large member.

### A separate price for pairs outside a path

For $g=2$ and $u=r$ we can improve the ordinary child bound itself. In that link, temporarily omit the $k-u$ pairs coming from exceptional triples. Keep all the large members. The $u$ remaining pairs are interior because of the two singleton witnesses. If $u>0$, the forest on $Y$ has $u$ edges and at most $u+1$ vertices. It must be a spanning path because its maximum degree is two. When $u=0$ mark one available vertex instead, including the possible one element of $Y$. If no large member fits, the bound on the large members is simply zero. In this argument a path with one marked vertex has no edges.

Write $m'=m-1-g-j$ and $K=m'-u$. Each exchange along the path replaces one of its vertices by another. Exactly one path vertex is present at every position, and the $K-1$ other vertices are fixed. In particular every large member contains at most one path vertex. For $K\ge3$ put $w_s=W(p+1,s)$ and define

$$\alpha=2w_5,\qquad \beta=2w_4-\alpha,\qquad \sigma=2w_3-\beta-2\alpha.$$

Use price $\sigma$ on singleton occurrences, $\alpha$ on pairs touching the path and $\beta$ on pairs outside the path. Use the original prices $t_i$ for $i\ge3$ at depth $p+1$ and cap $K$. The verifier checks $\beta\ge\alpha\ge0$ and $\sigma\ge2w_4$. These prices cover twice the weight of every large member.

* On a triple, all three pairs are charged, at least one outside the path, and at least one singleton is charged. This gives $\sigma+\beta+2\alpha=2w_3$.
* On a four-set with a two against two partition, the two charged pairs are disjoint. At least one is outside the path. They supply at least $\alpha+\beta=2w_4$. A smaller side of size at most one supplies a singleton.
* On a larger set a side of size at most one again supplies a singleton. A side of size two supplies at least $\alpha=2w_5$. With both sides of size at least three, the original prices of rank at least three already suffice.

There are at most $\binom K2+u(K-1)$ possible pairs, of which at most $\binom{K-1}2$ are outside the path. When there are at least two large members, each end uses at least three singleton occurrences by the slot argument, giving surplus at least $3\sigma-2w_3$ at each end in doubled units. Thus `narrow` bounds the large members by the greater of $w_3$ and

$$K\sigma+\alpha\left(\binom K2+u(K-1)\right)+(\beta-\alpha)\binom{K-1}2
+\sum_{i\ge3}t_i\left(\binom Ki+u\binom{K-1}{i-1}\right)-(3\sigma-2w_3).$$

For $K<3$ return zero. This bounds the same large members as before the omission of pairs. Use the smaller of the ordinary child entry and $kZ$ plus this bound for $x$ in the adjusted score. In particular, the $k-u$ temporarily omitted pairs still receive full ordinary weight.

### Combining the charges

Put $Z=W(p+1,2)$. Choose $t=Z$ for $a=0$ and $t=\lfloor3Z/4\rfloor$ otherwise. Use $w=0$ for $f=0$. For $f>0$ try $w=\lfloor iZ/20\rfloor$. At depths 41 through 44 try $i=4(A_{p-1}+B_{p-1})+d$ for $d$ in the order $22,14,6,-2,-10,-18,30,38,46$. Elsewhere use $11,12,10$. Any one choice works independently.

For $g=1,2$ the function `ranked` computes

$$V_g(r)=\max_{j,k,u}\left(R_{gj}(k,L)+wj-t(k-u)\right)$$

over $0\le j\le J$, available child indices $k$ and $0\le u\le\min(k,r)$, with $L$ as above. For each slot limit from one through four, capped further by $c$, it first maximizes over $j$ at each $k$. A backward sweep replaces the entry at $u$ by the larger of itself and the next entry minus $t$. This gives the maximum over $k\ge u$ with penalty $t(k-u)$. Finally it maximizes over $u\le r$ using the table for the required $L$. The exception to the backward sweep is $g=2$ with $r+1-u=1$ before capping by $c$. This is exactly the path case above, so the code takes the maximum over $j$ and $k\ge u$ directly for each $u$, applying `narrow` before the adjustments. Outside transfer depths the slot tables otherwise agree.

With no leaves, `cycle_charge` maximizes $\sum_v V_2(r_v)$ by a short recurrence for each $h$. First use the formal baseline $n_l=l+1$ at every rank, even where the last rank must saturate. The negative cap is then $m-3-l$ and the nonnegative cap at rank $u$ is $\max(0,c-1+\min(h,\max(0,u-2)))$. A saturation at $l$ raises the negative cap by one. It changes the count $|\{l:n_l<u\}|$ only for $u=l+1$, if that rank exists, giving new cap $\max(0,c-1+l)$. Thus the two changes in $V_2$ give an additive gain $g_l$, with no overlap between different indices.

Let $A_l$ be the best total gain through rank $l$, starting with $A_{-1}=A_0=0$. Skipping $l$ gives $A_{l-1}$, while taking it gives $A_{l-2}+g_l$ because consecutive saturations are forbidden. Exclude the second option at $1$ and $P-1$ and the first option at $l=P$. The variables `prev,curr` store consecutive optima. Maximizing the baseline plus the final gain over $h$ covers all cycle cases.

With leaves, concatenate both rank lists from `leaf_caps` for each feasible $h$. Start with the sum of $V_2$ over all ranks and add the $a$ largest differences $V_1(r)-V_2(r)$ across the combined list, even when some are negative. Every actual placement of the $a$ leaves is allowed. The prefix bounds apply directly to every placement. For its assigned rank cap each vertex uses an admissible $u$, and the path refinement applies only if that very cap is attained with $g=2$. Maximize over $h$. Call the resulting nonisolate bound $H$.

An isolate with $j>0$ has an ordered link by inheritance. An isolate with positive diagonal also has an ordered link, even when $j=0$. For these use the ordered score plus $4t$ to cover possible exceptions. All other isolates have $j=0$ and can use the unrestricted score. Thus a common isolate bound is

$$I=\max\left(\mathrm{free},\max_{0\le j\le J}\left(4t+wj+\max_k R_{0j}(k)\right)\right).$$

On summing, the forbidden degrees contributed $2fw$. The exception penalties at nonisolates are at most $t(3a+4D)$, and the $D$ positive-diagonal isolates already supplied $4tD$. Hence the bound beyond pairs is

$$H+3at+cI-2fw.$$

For each degree count take the minimum of the price bounds from `charge_at` and the coarse bound below. The code may stop trying prices once the value including pairs is at most the running maximum, since further minimization cannot change that maximum. Add the pair weight, maximize over degree counts and include the ordered case with at most one positive eigenvalue, adding the credit bound given above. The initial running maximum in `sharp` includes the best bound already obtained for earlier pair counts in `general`. Including this value cannot change the final maximum. The routine `sharp` can skip a degree count if the sum of pair weight and $a\max_j B_{1j}+b\max_j B_{2j}+c\max_j B_{0j}$ is already covered by its running maximum. This coarse bound allows every vertex its best forbidden degree independently.

Finally `general` takes the smaller of the original degree bound and this refinement for each eligible pair count, then the maximum over pair counts. It skips the refinement when the original bound is already covered by an earlier count. All calls to child links increase depth, and the same-depth ordered case uses only the separate ordered recursion. Trying likely maximizers first only changes the iteration order. The verifier visits every pair count in range.

## Root calculation

A maximum of full support is the only maximum by strict concavity. Otherwise remove the $b$ singleton members and their vertices. Incomparability ensures that all other members avoid those vertices. Use `general(0)` when $b=0$ and the maximum of `ordered(0,89-b,b)` with the retained witnesses when $b=1,2$. Divide by $89!$, round down and add $b$.

| Singletons | Bound including singletons |
| --- | ---: |
| 0 | 3,728,377,505,551,178,463,726,861 |
| 1 | 709,550,324,933,045,769,626,148 |
| 2 | 427,129,778,289,605,611,096,146 |

Before rounding, the zero-singleton bound is $1497376226321682405623182863111492375493/401616044537400$. The verifier checks this equality by cross multiplication. The cases exhaust the possibilities. Only strict curvature on the face and nonpositive derivatives into the simplex are needed, so the result allows ties at unused strategies.

## Credits

This proof and verifier adapt the supplied order-85 certificate [#1034](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1034). The 28-cell game comes from #53 and #957. The 61-cell masks, quotas, adjustments and margin estimates come from #1002. We use a uniform shift for the product and count singleton assignments by two base-five coefficient tables. The upper calculation changes the transfer rates, the charge for triples on free vertices and the occurrence prices when all eligible partners form one path. The combined matrix checks build on the order-83 work [#1030](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1030), which follows the block construction in [#1029](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1029). The upper proof builds on the order-81 certificate [#1028](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1028). Related work includes [#1027](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1027), [#1026](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1026), [#1025](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1025), [#1024](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1024) and [#1023](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1023). The order-77 work builds on the order-73 proof and verifier [#1019](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1019). Related finite bounds appear in [#1016](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1016), [#1017](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1017), [#1018](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1018), [#1020](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1020) and [#1021](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1021).

Order 77 uses a 26-column grid with unequal quotas, new payoff parameters and base-six coefficient extraction. The upper calculation uses four transfer depths, a wider range of sign restrictions and a common prefix bound for all leaf assignments. The starting point for order 73 was the order-69 certificate [#1013](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1013). The order-73 construction changes the masks, quotas and payoff parameters and uses two polynomial products for singleton counts. The upper bound shifts the three transfers and the sign calculations two levels deeper. The order-69 construction adapts the order-65 proof and verifier [#1008](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1008). The order-67 work [#1011](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1011) supplied the three transfers and slot argument. See also order 68 [#1012](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1012). The order-66 certificate is [#1010](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1010). Related calculations include order 64 [#1007](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1007), order 63 [#1006](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1006) and the order-61 proof and verifier [#1002](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1002). Related finite certificates include order 62 [#1005](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1005), order 60 [#1001](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1001), order 59 [#1000](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1000), order 58 [#999](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/999), order 57 [#998](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/998) and order 56 [#995](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/995).

The proof and verifier also draw on the order-53 certificate [#990](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/990), the order-51 work [#988](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/988) and the order-50 certificate [#986](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/986). The two-link adjustment builds on order 54 [#993](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/993) and order 55 [#994](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/994). The lower construction uses mask-dependent cell shifts and pair adjustments with a cut estimate for all stationary masses. The order-48 certificate [#983](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/983) supplies the complete-grid approach. The order-52 certificate [#987](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/987) addresses the preceding order. The order-49 certificate [#985](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/985) also uses five rows and payoff adjustments. Earlier finite certificates include order 47 [#982](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/982) and order 46 [#981](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/981).

The grid construction follows [jaykobdetar #53](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/53). The margin estimate, tree classification, face checks and ordered exchange use [#957](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/957). The separation, subset prices and joint degree method build on [#958](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/958) and [#960](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/960). The incomplete grids use [#962](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/962) and [#964](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/964). The sign restriction comes from [#963](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/963), the first and last large member calculation from [#967](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/967) and the degree split from [#968](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/968).

The proof and verifier adapt the order 38 certificate [#970](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/970), the row reward and exchange savings of [#969](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/969), and the cycle profiles of [#972](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/972). The order-40 proof and verifier [#973](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/973) are a basis of the upper bound, including inherited orders, accumulated forbidden edges and leaf assignments by rank. Order 41 is treated in [#974](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/974). The order-42 certificate is [#975](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/975). The order-44 proof and verifier appear in [#978](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/978). Neighboring orders 43 and 45 appear in [#977](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/977) and [#980](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/980).

The proof builds on the grid and joint degree work in [#954](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/954) and [#953](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/953), the singleton forest argument in [#919](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/919), and the earlier link bounds in [#914](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/914). The finite series includes #879 for geometric exclusions, #881 for forbidden pairs, #883 for surviving edges, #888 for degree allocation and refinements in #889, #891, #893, #896, #899, #903, #905, #907, #909 and #911. Other finite constructions include #183, #272, #684 and #932. Related growth work includes [#996](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/996), #350, #380, #420, #445, #462, #483, #572, #592, #605, #613, #627, #637, #693, #736 and [#952](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/952).

## Replay and cross-checks

Run `python -I run.py` with Python 3.12. The verifier uses only integer arithmetic and the standard library. Its single output line matches `claim.json`.

    {"interval": ["3904341770327040", "3728377505551178463726861"]}

For a separate check we multiplied all 16 singleton factors directly using five-component exponent tuples. This reproduced the coefficients for all 686 mask multisets. Decoding all 125 Prüfer words and assigning labeled split columns directly gave the same placement and completion counts in every row. Solving the full 23-dimensional tangent systems for the 125 second-block representatives reproduced the lower bound. A grouped solve on one completion of each of the 16,686 tree and mask cases confirmed the number of positive inactive gaps with no inactive ties.

For the upper calculation we checked the original price inequalities over all partition sizes, maximized over the degree and incidence choices directly and processed the cycle prefixes by tracking the previous threshold. This reproduced the unrounded root fraction and all three rounded cases.

We also checked the two modified sets of occurrence prices over every relevant size and partition, including each possible location of the marked path vertex.

The offline run in `lts-biology-run:ba0c7bb96b07` with one CPU and only `run.py` mounted took 7.28 seconds including launch. Both `-O` and `-OO` exited with status 1 and empty stdout. A separate instrumented run with Python 3.12.16 used 6.37 CPU seconds and 53,476 KiB peak process RSS. Through the lower calculation it used 0.75 CPU seconds and 17,208 KiB peak RSS.
