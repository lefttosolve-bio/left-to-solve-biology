# Finite ESS bounds for 87 strategies

Let $U_{87}$ be the maximum number of evolutionarily stable strategies of a symmetric rational payoff matrix of order 87 in the [maximum ESS problem](https://lefttosolve.com/biology/p/max-number-of-ess). We prove

$$1{,}785{,}479{,}466{,}647{,}808\le U_{87}\le 969{,}442{,}263{,}789{,}537{,}469{,}887{,}898.$$

The integer game below has **exactly 1,785,479,466,647,808 ESSs**. This count raised to the 24th power exceeds $15120^{87}$. The upper bound is **92.6134% below** $\binom{87}{43}=13{,}124{,}252{,}690{,}842{,}425{,}594{,}480{,}900$, rounded to four decimal places. It covers all real symmetric games, including inactive payoff ties. The optimum remains open.

The first block uses the 33 cells of #963. On the 54 cells of #993, changing the row targets, cell rewards and pair penalties raises the second count from 2,950,442,368 to 3,002,309,504. We certify the inactive payoff signs for 3,672 tree and mask combinations and test 2,000 pairs of representatives directly on the 87-strategy matrix. The upper calculation uses four consecutive transfers of weight between vertex links and a sign restriction on triples at depths 39 through 45.

For symmetric payoffs, evolutionary stability is equivalent to strict local maximality. For a feasible unit direction $v$ from $x$, the payoff change at distance $t$ is $2t v^TAx+t^2v^TAv$. The ESS comparison with mutants on this ray requires $v^TAx\le0$ and, in case of equality, $v^TAv<0$. These conditions are necessary for a strict maximum. They suffice uniformly in $v$ because the feasible unit directions form a compact set, defined on the sphere by zero coordinate sum and nonnegative entries off the support. Near directions of equality the quadratic coefficient stays negative. On the compact remainder the linear coefficient is strictly negative and bounded away from zero, and the quadratic coefficient is bounded above.

## The matrix and the mass split

Take $A=\operatorname{diag}(A_1,A_2)$ with zero cross entries. The two blocks have sizes 33 and 54, respectively. Both have strictly negative objective values on their simplices. For the first block with row totals $R$ and column totals $C$ this follows from

$$\|x\|^2-10^6(\|R\|^2+\|C\|^2)\le 1-10^6/4<0.$$

Every entry of the second block is strictly negative, as the verifier checks. A uniform shift of $-M$ there leaves its internal payoff differences unchanged.

For normalized distributions $x,y$ in the respective blocks write their values as $-a,-b$, so $a,b>0$. A point $(t x,(1-t)y)$ has value

$$-at^2-b(1-t)^2=-\frac{ab}{a+b}-(a+b)\left(t-\frac{b}{a+b}\right)^2.$$

Neither endpoint can maximize locally, even if the absent distribution is chosen arbitrarily. In the interior the normalized distributions and the split vary continuously with the point. At a strict local maximum each normalized distribution must maximize strictly in its own block by varying it alone. The split must also equal $b/(a+b)$. Conversely, near a pair of strict maxima, changing either distribution strictly decreases its block value, with positive coefficient for every interior split. With both distributions fixed, any change from the optimal split strictly decreases the value. This proves a bijection.

### The first block

Use rows numbered 0 through 3. In columns 0 through 10 retain the rows specified by the following bit masks, with bit $2^r$ denoting row $r$.

$$(7,7,11,11,11,13,13,13,14,14,14).$$

List retained cells in increasing order of $4c+r$. For $M_1=10^6$, use the integer matrix

$$(A_1)_{(r,c),(s,d)}=[(r,c)=(s,d)]-M_1([r=s]+[c=d]).$$

Here brackets are indicators. Write $R,C$ for row and column totals of a distribution $x$. The objective is $\|x\|^2-M_1(\|R\|^2+\|C\|^2)$.

### Tree supports in the first block

There is a comparison distribution $y$ with exactly uniform margins. In units of $1/264$, its columns in the four mask groups are respectively $(9,9,6,0)$, $(8,8,0,8)$, $(8,0,9,7)$ and $(0,8,9,7)$. The verifier checks the row totals 66 and column totals 24 before normalization.

At a local maximum the derivative toward $y$ is nonpositive. Expanding and dividing by two gives

$$M_1\left(\sum_r(R_r-1/4)^2+\sum_c(C_c-1/11)^2\right)
\le \|x\|^2-y^Tx\le 1.$$

Every margin is within $1/1000$ of its uniform target. The bipartite graph of positive cells therefore uses every row and column. A component with $a$ rows and $b$ columns has equal mass on its two sides, so $|a/4-b/11|\le 15/1000<1/44$. Thus $11a=4b$, forcing connectivity. An alternating displacement around any cycle in either direction preserves all margins and has positive curvature. This rules out cycles. The support is a tree with 14 edges.

At least eight columns have degree one. No row can carry three such columns since $3(1/11-1/1000)>1/4+1/1000$. Each row therefore has exactly two singleton columns and the remaining three columns have degree two. Deleting the eight leaves and contracting the three two-cell columns gives a tree on the four rows. The verifier takes every three distinct row pairs and tests connectivity by propagating reachability from row zero for three passes. This yields 16 trees.

### Counting first-block supports

For each tree the eleven column masks consist of two copies of each singleton and one copy of each edge. On the full 44-cell grid, column permutations preserve the matrix. The verifier checks the ten adjacent transpositions and the equality of the 33-cell matrix to the stated principal submatrix. It verifies one support per tree on the full grid, as described below. Every labeling that fits the retained cells inherits the face test and strict inactive inequalities by permutation and restriction.

The routine `assignments` initially distinguishes the eleven copies. After each column, a table indexed by the set of used copies counts partial assignments. Each unused copy contained in that column's allowed mask gives exactly one extension. Dividing the final count by $2^4$ forgets the ordering of the two singleton copies at each row. Different trees are distinguished by the double columns. The counts per tree and their multiplicities give

$$3(29{,}916)+6(34{,}695)+6(41{,}715)+46{,}494=594{,}702.$$

The verifier also recovers a compatible column permutation for each tree by recursion. It moves the verified distribution to those columns and restricts it to the retained cells, checking that the whole mass survives. These 16 distributions enter the combined test below.

### The second block

Number rows $0,\ldots,4$ and columns $0,\ldots,17$. Retain cell $(i,c)$ when mask $m_c$ has bit $2^i$, in increasing order of $5c+i$. The column masks are

$$(7,7,13,13,14,14,14,21,21,22,22,25,25,26,26,26,26,28).$$

Use $L=10^{10}$, $R=10^{15}$, $M=180LR^2$, $q=(2,3,3,3,3)$ and $d=(-15675,-3675,7950,3450,7950)$. Set the row and column targets to

$$T_i=\frac{q_i L+4(L/5-d_i)}{18L},\qquad D_c=\frac1{18}.$$

For each mask $m$, the table gives $h^m_{ij}$ in lexicographic order of pairs of retained rows and shifts $u^m_i$ in increasing order of retained rows. The corresponding tuples in the verifier’s `DATA` include zeros for absent rows and pairs.

| Mask | Pair adjustments | Cell shifts |
| ---: | --- | --- |
| 7 | 87375, 142125, 150000 | 87375, 150000, 150000 |
| 13 | 65625, 25125, 73500 | 150000, 56625, 126000 |
| 14 | -63375, -67875, -70500 | 150000, -63375, 150000 |
| 21 | 51375, 19875, 59250 | 150000, 70875, 150000 |
| 22 | -55125, -50625, -66750 | 150000, -55125, 150000 |
| 25 | 42375, 10875, 63750 | 101250, 150000, 92250 |
| 26 | -93375, -88875, -80250 | 125250, 63750, 150000 |
| 28 | -122946, -91982, -97071 | -80357, 80571, 150000 |

Put $P^m_{ii}=0$, $P^m_{ij}=P^m_{ji}=L+5h^m_{ij}$ for $i<j$ and $a_{ic}=MT_i+u^{m_c}_i$. Extend the pair adjustments by zero for pairs involving an absent row, as in the code. With brackets denoting indicators, define

$$ (A_2)_{(i,c),(j,b)}=-M+a_{ic}+a_{jb}-M[i=j]-(M+18P^{m_c}_{ij})[c=b].$$

Because $18L$ divides $M$, each $MT_i$ is integral. The verifier builds this matrix and checks its dimension, integrality and symmetry. For a distribution $x$, let $r,s$ denote its row and column margins and put $B_{(i,c),(j,b)}=18P^{m_c}_{ij}[c=b]$ and $u_{ic}=u_i^{m_c}$. On the simplex,

$$x^TA_2x=\text{constant}-M(\|r-T\|^2+\|s-D\|^2)+2u^Tx-x^TBx.$$

Here $|u_{ic}|\le L/100$ and $0.99L\le P^m_{ij}\le1.01L$ for different retained rows. In particular $0\le B_{kl}\le 36L$.

### Tree flows and the margin estimate

Consider any tree on the five rows. Give each of its four edges a different labeled column retaining its two endpoints. Assign the other fourteen columns as singletons, $q_i$ to row $i$, respecting the masks. This defines a candidate support. The following construction proves feasibility at margins $T,D$ for every candidate. The enumeration below finds such candidates, so it also proves existence of a comparison distribution for the entire game.

In units of $1/(18L)$ give each singleton mass $L$. The remaining demand at row $i$ is $18LT_i-q_i L$. Root the tree at row zero. Process edges from the leaves upwards. On the edge from parent $i$ to child $j$, give the child its remaining demand $b$, give the parent $a=L-b$ and subtract $a$ from the parent's demand. The routine `layout` checks both masses exceed $L/10$ and the final root demand is zero. It tests every four-edge subset of the ten row pairs, keeping exactly the 125 connected ones by reachability. Each row tree gives a bipartite tree by subdividing its edges with their assigned columns and attaching the singletons. This tree has 23 vertices and 22 edges.

Let $y$ be a comparison distribution with these target margins. At any local maximum $x$ on the whole simplex, or on a candidate face with $y$ on the same face, the derivative towards $y$ is nonpositive. Thus

$$M(\|r-T\|^2+\|s-D\|^2)\le x^TBy-x^TBx+u^T(x-y)\le 37L.$$

Since $M\ge37LR^2$, each margin differs from its target by at most $1/R$. Each $T_i$ also differs from $T_i^0=(5q_i+4)/90$ by at most $1/20000$.

### Exhaustion of possible maxima

All margins are positive. A cycle in the bipartite support graph would give a two-sided motion alternating in sign on its edges and fixing both margins. Every cycle column contributes $36P^m_{ij}>0$ to the quadratic coefficient along this motion, contradicting local maximality.

In a connected component with row set $I$ and $b$ columns, the two sides have equal mass. Hence

$$\left|\sum_{i\in I} T_i^0-b/18\right|\le 2\cdot23/20000<1/90.$$

The difference is a multiple of $1/90$, so $5\sum_{i\in I}q_i+4|I|=5b$. Reducing modulo five forces $|I|$ to be divisible by five. Every component contains a row, hence the support is one tree with 22 edges. Its eighteen columns have total excess degree four above degree one. At least fourteen are singletons. Row $i$ cannot hold $q_i+1$ singletons, because

$$(q_i+1)(1/18-1/20000)>T_i^0+2/20000.$$

Since $\sum_i q_i=14$, each row has exactly $q_i$ singletons, and the other four columns each have degree two. Contracting the split columns gives precisely a tree on the five rows.

### A unique interior maximum on every candidate face

For a vector on a bipartite tree, each entry is the difference between the sums of row and column margins on one side of the cut obtained by removing that edge, up to sign. All internal entries cancel. For any tangent vector $v$ with margins $r_v,s_v$, Cauchy-Schwarz gives

$$\|v\|^2\le22\cdot23(\|r_v\|^2+\|s_v\|^2).$$

The maximum absolute row sum of the principal submatrix of $B$ on the support is below $36L$, since at most two active cells share any column and the diagonal vanishes. Thus $M>36L\cdot22\cdot23$ gives strict negative curvature on the face. Compactness and strict concavity give a unique maximum there.

Apply the cut identity to its difference from the target flow. With $Y=18Lx$, every active entry of $Y$ differs from its prescribed flow by at most

$$\epsilon=23\cdot18L/R.$$

This is smaller than $L/10$, so the face maximum is interior. Its active payoffs are all equal, since every difference of two active basis vectors is a two-sided feasible direction there.

### Exact inactive payoff signs

Multiply payoff differences by $L$. Within column $c$ of mask $m$ the terms depending on the tested row $i$ are

$$v_i+Lu_i^m-\sum_jP^m_{ij}Y_{jc},\qquad v_i=LM(T_i-r_i).$$

All row potentials may be shifted by a common constant. Set $v_0=0$ by this convention. At a split column from parent $i$ to child $j$, active equality gives

$$v_j=v_i+L(u_i^m-u_j^m)+P^m_{ij}(Y_{ic}-Y_{jc}).$$

The routine `gaps` computes integer potentials $\widehat v$ with prescribed flows $a,b$ substituted for the two masses. Every root path has length at most four, so the error in each potential is at most $8(1.01L)\epsilon$. At each other retained row $k$ the computed gap relative to $i$ is

$$\widehat v_k-\widehat v_i+L(u_k^m-u_i^m)+P^m_{ij}b-P^m_{ki}a-P^m_{kj}b.$$

The error in this scaled difference is at most $(16+3)(1.01L)\epsilon<20L\epsilon<L$. Every computed split gap has absolute value greater than $400L$. At a singleton the computed inactive gap is at most the range of $\widehat v$ plus $2L^2/100$ minus $0.99L^2$. The range is checked below $0.9L^2$, and the same error bound applies. All singleton gaps are strictly negative. These estimates apply to every completion of a fixed tree and four split masks, even though the shifts can change the stationary masses in the singleton columns.

A positive inactive gap permits a profitable inward direction. With all gaps negative, the only feasible directions of zero derivative lie in the face, where the curvature is strictly negative. This proves that a candidate gives exactly one ESS if all split gaps are negative and none otherwise.

### Choosing the payoff adjustments

One source of ties explains why both shifts and pair adjustments are useful. Start with $d,h,u$ all zero. Suppose a leaf $i$ joins a degree-two vertex $j$ in a column of mask $m$, and $j$ joins $k$ in a column of mask $n$. Suppose also that $m$ retains $k$. The target masses on the first edge in order $i,j$ are $4L/5,L/5$, and on the second in order $j,k$ they are $3L/5,2L/5$. The computed gap at $k$ in the first column is zero.

With the adjustments restored, the mass at $i$ becomes $4L/5-4d_i$, and the mass at $j$ on the second edge becomes $3L/5-4(d_i+d_j)$. Substituting in the gap formula, the coefficient of $L$ is

$$-4(3d_i+2d_j)+4(h^m_{ij}-h^m_{ik})-h^m_{jk}+h^n_{jk}+u_k^m-u_j^m+u_j^n-u_k^n.$$

To choose parameters we weighted these conditions by the number of completed supports in which they occur. We used linear optimization with slack variables and varied the weights to favor negative coefficients. Starting from the adjustments of #993, we searched for compatible sets of inequalities by relaxing some of them and imposing others. The search is separate from verification. The certificate uses only the resulting constants. It checks the full integer gap, including products of adjustments, at every unused retained row of every split column.

### Counting labeled supports

The routine `singleton_table` enumerates the $\binom{18}{4}=3{,}060$ unordered sets of four labeled split columns. It records their multiplicities by sorted tuple of masks. There are 253 such tuples. Permuting labels within each mask type carries any one set to any other of the same type, so the number of singleton completions is constant within each class.

Fix such a set $F$ and write $I_c$ for the rows retained in column $c$. The number of completions is

$$[z_0^2z_1^3z_2^3z_3^3z_4^3]\prod_{c\notin F}\left(\sum_{i\in I_c}z_i\right).$$

Each factor chooses the row of a particular labeled column. Split the 14 factors into two groups of seven. For each group, `poly` starts with coefficient one at the zero vector and multiplies by one factor at a time. It encodes an exponent vector $a$ by $\sum_i4^i a_i$. Discarding terms with $a_i>q_i$ is exact because exponents can only increase. All retained digits fit in base four. Subtracting a retained code from $\sum_i4^i q_i$ gives the complementary exponents without borrowing. The dot product of complementary coefficients counts the assignments. Every class has a positive count.

For each tree, enumerate an ordered mask tuple with the mask on each edge retaining both endpoints. Discard tuples whose sorted key is absent from the table. For a key occurring $b$ times in the enumeration of labeled sets, let $k_m$ count its copies of mask $m$. The number of placements on the tree is $b\prod_m k_m!$ because the labels within each mask can be bijected to their assigned edges in any order. Multiply by the completion count for that key. The split columns of a support recover its labeled tree and all other cells recover its singleton assignment, so there is no duplication.

There are 3,672 tree and ordered mask cases. The table groups them by the number of positive inactive gaps. Only the first row contributes.

| Positive inactive gaps | Labeled split placements | Completed supports |
| ---: | ---: | ---: |
| 0 | 74,300 | 3,002,309,504 |
| 1 | 3,244 | 130,245,024 |
| 2 | 28 | 1,051,856 |
| Total | 77,572 | 3,133,606,384 |

### Direct integer checks on the matrix

For each of the 16 first-block trees we work directly with the fourteen active cells on the full 44-cell grid, one per group, with $F$ the identity and $A'$ the principal submatrix on the support. For each of the 125 second-block trees, the verifier finds one actual completion of a passing placement by assigning the singleton columns recursively. It solves for the distribution as follows.

Group the singleton cells of each row together and leave the eight split cells separate. This gives thirteen groups. For group totals $y$, put $F_{ig}=6/|g|$ on group $g$ and zero elsewhere. The distribution with equal masses in each group is $Fy/6$. Within a singleton group the terms depending on redistributing its fixed total are $2\sum u_i x_i-M\sum x_i^2$. Completing the square shifts the equal allocation by $(u_i-\bar u_g)/M$ at each cell. The gain on the affine space is independent of the group totals, so solving for those totals uses $A'=F^T(A_2)_{SS}F$.

With $b$ the last group, let $E$ have columns $e_i-e_b$ for all other groups. Write $y=e_b+Ev$. The system is

$$Hv=E^TA'e_b,\qquad H=-E^TA'E.$$

Bareiss elimination updates the upper triangle and augmented column by two by two determinants divided by the preceding leading minor, initially one. By the bordered minor identity the pivots are the leading minors. Positive pivots verify positive definiteness and every division checks its remainder. Back substitution recovers $(\det H)y$. In the first block this already gives the desired vector on the support. In the second block restoring the within-group shifts gives $z=6M(\det H)x$. The code checks the sum and exact support, equality of active entries of the block matrix times $z$ and strict inequality at every inactive cell.

### Combined representatives

Before combining blocks the verifier divides each vector and its active payoff by their common greatest divisor. Write $z_1,z_2$ for the integer vectors of two representatives with unnormalized active payoffs $-u,-v$. Then $z=(vz_1,uz_2)$ has equal active payoffs $-uv$. After normalization this is the unique split derived above. The code computes $A(z_1,0)$ and $A(0,z_2)$ once per representative and combines them by linearity. For every one of the $16\cdot125$ pairs it checks positivity on 36 coordinates, equality of the active payoffs and all 51 strict inactive inequalities.

For completeness, strict curvature on the combined face also follows directly. Using normalized distributions $x,y$ and values $-a,-b$, write any tangent vector as $(p+\alpha x,q-\alpha y)$ with $p,q$ of sum zero on their respective supports. Stationarity cancels both cross terms, leaving $p^TA_1p+q^TA_2q-(a+b)\alpha^2$, strictly negative for any nonzero tangent vector. This gives uniqueness of the stationary solution on every combined support. The two supports are recovered by intersection with the blocks, so the exact count is

$$594{,}702\cdot3{,}002{,}309{,}504=1{,}785{,}479{,}466{,}647{,}808.$$

## Geometry for the upper bound

Now $A$ is arbitrary and symmetric. Write $Q(v)=v^TAv$. On the support face of a strict local maximum the first derivative in every tangent direction is zero and $Q$ is negative definite on that tangent space. Otherwise there is a flat or upward curving line. Strict concavity on the face precludes any other local maximum there, even on its boundary. Thus supports are unique and incomparable. For distinct maxima $x,y$ we also have $Q(y-x)>0$, since a quadratic with strict local maxima at both ends of a segment must curve upward.

Use the complements of supports as members of an antichain. A link at $P$ keeps members containing $P$ and removes $P$ from each. The points are still strict maxima on the simplex with the coordinates of $P$ fixed to zero. Taking subfamilies is always allowed. Restricting the available vertices for missing sets does not require any more coordinates to be fixed to zero.

### Ordering and separation

Call a family ordered if the points can be ordered so every nonempty positive combination of forward displacements has positive $Q$. This property passes to subfamilies and links since the same displacements are used. A singleton member makes the family ordered. Indeed, if there is another point, $Q$ on the sum-zero space has a positive direction and is negative definite on the codimension-one subspace tangent to that singleton's facet. Completing the square gives coordinates $Q=s^2-\|u\|^2$. Use a common origin and order by $s$. For every forward difference $s>\|u\|$, a condition preserved by positive combinations. Families of size at most one need no comparison.

Fix an interior point $y$ in the order, with missing set $S$. Every other point $x$ has positive total mass on $S$ by incomparability. Restrict $x-y$ to $S$ and divide by that mass to get a probability vector. The convex hull of the earlier vectors is disjoint from that of the later vectors. Otherwise subtract the earlier convex combination of the full normalized displacements from the later one. The result has positive $Q$ by the order, yet vanishes on $S$ and is tangent at $y$.

Strictly separate the two compact convex hulls, for example by the perpendicular bisector of a shortest segment joining them. Since the vectors have sum one, absorb the threshold into the linear functional. It is positive on earlier vectors and negative on later ones. Partition $S$ into $B,C$ by putting positive coefficients in $B$, negative coefficients in $C$ and assigning zeros arbitrarily. Both parts are nonempty. No earlier member contains $B$ and no later member contains $C$. At the first point take $B$ empty, $C=S$, and at the last take the reverse, using incomparability.

In particular singletons must be endpoints. Every link has at most two singleton members, so linking at one vertex shows the graph of pair members has maximum degree two. An interior pair has one vertex entering, absent from all earlier members, and one leaving, absent from all later members. If there is a singleton, reverse the order if necessary to put it first. The earliest edge of a hypothetical cycle is interior because a singleton precedes it and the rest of the cycle follows it. The other cycle edge at its leaving vertex would then occur later, a contradiction. Thus the pair graph is a forest in that case.

## Counting by weight

Put $N=87$. At depth $p=|P|$ assign each residual member of size $s$ the integer weight

$$W(p,s)=\frac{N!\,s!}{(p+s)!},\qquad 1\le s<N-p.$$

Initially every member has weight $N!$. For $s\ge2$ the identity $sW(p+1,s-1)=W(p,s)$ counts its weight by summing over all its vertex links.

The tables count members of size at least two on $m$ available vertices. For a fixed pair count $e$ we bound their total weight. The ordered table returns all such bounds indexed by $e$, and the general table returns their maximum, using the reduced weights at depths 40 through 43 defined below. Only realizable cases need to be covered. For $m<2$ or $p\ge N-2$ the weight is zero. Otherwise we include $eW(p,2)$ directly. All recursive links increase $p$ and decrease $m$.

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

The routine `occurrences` caches this bound by depth, vertex count and exchange count. The ordered table also applies a vertex bound. At a vertex of pair degree $g$, the link of larger members avoids the $g$ neighbors. The incident pairs supply $g$ singleton witnesses. The order passes down even if $g=0$, so the score is the maximum entry of `ordered(p+1,m-1-g,g)`. Sum these scores by the degree calculation below, using this vertex bound alone at $p<37$ and the smaller of the vertex and occurrence bounds at $p\ge37$. This saves work at shallow depths.

### Retaining forbidden edges across several links

The routine `general(p,f)` counts weight on all $m=N-p$ remaining vertices. Besides the graph $G$ of actual pairs, keep a simple graph $F$ of $f$ forbidden pairs. It has two properties.

1. No current member contains an edge of $F$.
2. The link at either endpoint of each edge of $F$ is ordered.

Initially $F$ is empty. We discard it outside depths 40 through 45, which only weakens the requirements. The graphs are disjoint, so $e=|G|\le\min(m,\binom m2-f)$. For $m=3$ only pairs can contribute. Otherwise, for each vertex $v$ let $g,j$ be its degrees in $G,F$, respectively. To bound the contribution from larger members take their link at $v$.

* If $g>0$, the incident pairs become singleton witnesses. If $g=0$ and $j>0$, the second property of $F$ supplies the order. In both cases the larger members in this link avoid all $g+j$ neighbors by incomparability or the first property. Use the maximum of `ordered(p+1,m-1-g-j,g)` after the adjustment below. No forbidden edges need to be passed to this ordered calculation.
* If $g=j=0$, use the general child bound, called `free` in the code. All edges of $G\cup F$ survive the link. The old prohibitions still hold and incomparability forbids every actual pair in a larger member. Each endpoint of an edge of $G$ had an ordered link because that link included a singleton. For an endpoint of an edge of $F$ we already had an ordered link. Linking there and at $v$ commutes, and an order passes to subfamilies and links. This proves the second property for the whole union.

At depths 39, 40, 41 and 42 pass just $G$ to the free child. At other depths pass the union $F\cup G$. Forgetting edges preserves both required properties. This gives at most $1,1,1,1,2,3$ layers of maximum degree two at depths 40 through 45 respectively. With $d_p$ the indicated number of layers and zero elsewhere, the forbidden degree satisfies $0\le j\le J=\min(f,2d_p)$. The code uses width $J+1$.

### Transferring weight between two orders of linking

The table of rates has $(A_{39},B_{39})=(8,0)$, $(A_{40},B_{40})=(18,0)$, $(A_{41},B_{41})=(28,0)$ and $(A_{42},B_{42})=(0,22)$, with both entries zero elsewhere. These letters denote integer numerators in this section.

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

The additional bound in `sharp` is used at depths 39 through 45 with $m=N-p$ and $e\ge3$. We work in the current simplex after linking, so a pair or triple means a residual missing set. Call vertices incident to the pair graph $G$ nonisolates. Only the counted members are needed here.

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

Put $Z=W(p+1,2)$. Choose $t=Z$ for $a=0$ and $t=\lfloor3Z/4\rfloor$ otherwise. Use $w=0$ for $f=0$. For $f>0$ try $w=\lfloor iZ/20\rfloor$. At depths 40 through 43 try $i=4(A_{p-1}+B_{p-1})+d$ for $d$ in the order $10,6,14,2,-2,-6,-10,-14,18,22$. Elsewhere use $11$. Any one choice works independently.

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

A maximum of full support is the only maximum by strict concavity. Otherwise remove the $b$ singleton members and their vertices. Incomparability ensures that all other members avoid those vertices. Use `general(0)` when $b=0$ and the maximum of `ordered(0,87-b,b)` with the retained witnesses when $b=1,2$. Divide by $87!$, round down and add $b$.

| Singletons | Bound including singletons |
| --- | ---: |
| 0 | 969,442,263,789,537,469,887,898 |
| 1 | 476,670,711,932,702,985,530,320 |
| 2 | 273,940,028,215,741,766,197,908 |

Before rounding the zero-singleton value is $273592777085242047431696008788452910901/282216679945200$. The verifier checks the rational identity by cross multiplication. These cases exhaust all possibilities. The proof allows inactive ties throughout.

## Credits

The proof and program adapt the supplied order-83 certificate [#1030](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1030), including its mass split, mask-dependent checks, grouped solves, ordered-family exchanges, forest bounds and transfer calculation. The first game and its counting argument come from #963. The second uses the retained cells and initial search parameters of #993 with the payoff adjustment method of #998 and #1024. Related constructions include #983, #994 and #1019. Earlier upper calculations include #1018 and #1023. Nearby finite results include #1016, #1017, #1020, #1021, #1025, #1026, #1027, #1028 and #1029.

The upper argument builds on the order-69 proof and verifier [#1013](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1013). Related finite results include order 68 [#1012](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1012), order 67 [#1011](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1011) and order 66 [#1010](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1010). The upper calculation adapts the order-67 proof and code for the three transfers and the slot argument. Related calculations include order 65 [#1008](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1008), order 64 [#1007](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1007), order 63 [#1006](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1006) and the order-61 proof and verifier [#1002](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1002). Related finite certificates include order 62 [#1005](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1005), order 60 [#1001](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1001), order 59 [#1000](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1000), order 58 [#999](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/999), order 57 [#998](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/998) and order 56 [#995](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/995).

The proof and verifier also draw on the order-53 certificate [#990](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/990), the order-51 work [#988](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/988) and the order-50 certificate [#986](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/986). The two-link adjustment builds on order 54 [#993](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/993) and order 55 [#994](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/994). The order-52 certificate [#987](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/987) addresses order 52. The order-49 certificate [#985](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/985) uses five rows and payoff adjustments. Earlier finite certificates include order 47 [#982](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/982) and order 46 [#981](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/981).

The grid construction follows [jaykobdetar #53](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/53). The margin estimate, tree classification, face checks and ordered exchange use [#957](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/957). The separation, subset prices and joint degree method build on [#958](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/958) and [#960](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/960). The incomplete grids use [#962](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/962) and [#964](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/964). The sign restriction comes from [#963](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/963), the first and last large member calculation from [#967](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/967) and the degree split from [#968](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/968).

The proof and verifier adapt the order 38 certificate [#970](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/970), the row reward and exchange savings of [#969](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/969), and the cycle profiles of [#972](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/972). The order-40 proof and verifier [#973](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/973) are a basis of the upper bound, including inherited orders, accumulated forbidden edges and leaf assignments by rank. Order 41 is treated in [#974](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/974). The order-42 certificate is [#975](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/975). The order-44 proof and verifier appear in [#978](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/978). Neighboring orders 43 and 45 appear in [#977](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/977) and [#980](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/980).

The proof builds on the grid and joint degree work in [#954](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/954) and [#953](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/953), the singleton forest argument in [#919](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/919), and the earlier link bounds in [#914](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/914). The finite series includes #879 for geometric exclusions, #881 for forbidden pairs, #883 for surviving edges, #888 for degree allocation and refinements in #889, #891, #893, #896, #899, #903, #905, #907, #909 and #911. Other finite constructions include #183, #272, #684 and #932. Related growth work includes [#996](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/996), #350, #380, #420, #445, #462, #483, #572, #592, #605, #613, #627, #637, #693, #736 and [#952](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/952).

## Replay and cross-checks

Run `python -I run.py` with Python 3.12. Only standard library functions and exact integer arithmetic are used. The only line of stdout is

    {"interval": ["1785479466647808", "969442263789537469887898"]}

An independent count generated the 125 trees from Prüfer words and assigned labeled split columns directly. It recomputed every singleton coefficient using five-component exponent tuples and reproduced all three rows of the count table. Direct solves on the full 21-dimensional face tangent spaces matched the 125 grouped solutions after normalization. For the upper bound a separate calculation checked every partition size in the price inequalities, maximized directly over forbidden degrees and triple counts, and tracked the previous neighbor bound through cycle prefixes. It reproduced the unrounded root ratio and all three integer cases.

The offline replay used Python 3.12.16 in `lts-biology-run:ba0c7bb96b07` with one CPU, networking disabled, a read-only filesystem and only `run.py` mounted. It took 8.81 seconds including launch. The 63 bytes of stdout matched `claim.json` exactly. Both `-O` and `-OO` exited with status 1 and empty stdout. A separate instrumented replay under the same limits measured 0.73 CPU seconds and 15,488 KiB peak RSS through the lower bound, and 6.66 CPU seconds and 60,840 KiB peak RSS for the full calculation.
