# Finite ESS bounds for 130 strategies

For the [maximum ESS problem](https://lefttosolve.com/biology/p/max-number-of-ess), let $U_{130}$ be the largest number of evolutionarily stable strategies of a rational symmetric payoff matrix of order 130. We prove

$$62{,}432{,}670{,}497{,}254{,}934{,}446{,}080\le U_{130}\le 4{,}536{,}864{,}978{,}920{,}926{,}205{,}647{,}756{,}327{,}013{,}648{,}358.$$

An explicit symmetric integer matrix has **exactly 62,432,670,497,254,934,446,080 ESSs**. The verifier checks that this count raised to the 24th power exceeds $15120^{130}$. Three independent choices determine a support. The payoff values on those supports determine the unique masses of the three blocks.

| Block | Strategies | ESSs |
| --- | ---: | ---: |
| Four rows, 15 columns | 45 | 76,143,744 |
| Five rows, 19 columns | 57 | 10,167,803,988 |
| Four rows, seven columns | 28 | 80,640 |

The upper endpoint is **95.227750 percent below** $\binom{130}{65}=95{,}067{,}625{,}827{,}960{,}698{,}145{,}584{,}333{,}020{,}095{,}113{,}100$, rounded to six decimal places. The upper proof applies to every real symmetric matrix, including games with inactive payoff ties. It restricts triple incidences at depths 60 through 67, transfers weight between orders of linking at depths 60 through 65 and accounts jointly for five-element members at depth 63. The exact optimum remains open.

For symmetric payoffs, evolutionary stability is equivalent to strict local maximality. For a feasible unit direction $v$ from $x$, the payoff change at distance $t$ is $2t v^TAx+t^2v^TAv$. The ESS comparison with mutants on this ray requires $v^TAx\le0$ and, in case of equality, $v^TAv<0$. These conditions are necessary for a strict maximum. They suffice uniformly in $v$ because the feasible unit directions form a compact set, defined on the sphere by zero coordinate sum and nonnegative entries off the support. Near directions of equality the quadratic coefficient stays negative. On the compact remainder the linear coefficient is strictly negative and bounded away from zero, and the quadratic coefficient is bounded above.

## The matrix and the mass split

Set $A=\operatorname{diag}(A_1,A_2,A_3)$ in the order above, with zero cross entries. The program constructs all 130 rows, checks symmetry, integrality and nonpositivity, and checks that every diagonal entry is strictly negative. Every block therefore has strictly negative value throughout its simplex.

Suppose the normalized distribution in block $i$ has value $-a_i<0$. For block masses $t_i$ let $b=(\sum_i 1/a_i)^{-1}$. Then

$$-\sum_i a_i t_i^2=-b-\sum_i a_i(t_i-b/a_i)^2.$$

Even if some blocks are absent, we may fix arbitrary distributions in them and move the masses toward this unique interior optimum. Hence a local maximum uses all blocks with the indicated masses. Varying one normalized distribution at a time shows that a strict maximum requires strict maxima in all three blocks. Conversely near this split the three normalized distributions vary continuously. Changing any of them strictly decreases the value at fixed positive masses, and with them fixed the mass optimum is strict. This proves a bijection between triples of strict block maxima and strict maxima of $A$.

## The four-row blocks

In blocks 1 and 3 use rows $0,1,2,3$ and columns $0,\ldots,w-1$. Retain $(i,c)$ if bit $2^i$ is set in its column mask, ordering the cells by increasing $4c+i$.

| Block | Width $w$ | Masks in order | Singletons per row $q$ |
| --- | ---: | --- | ---: |
| 1 | 15 | four 14s, four 13s, four 11s, three 7s | 3 |
| 3 | 7 | seven 15s | 1 |

Use $M_4=16{,}000{,}000$. With brackets for indicators the entries are

$$(A_t)_{(i,c),(j,b)}=[i=j][c=b]-M_4([i=j]+[c=b]),\qquad t\in\{1,3\}.$$

For row and column sums $r,s$ and uniform margins $T,D$, completing squares gives the objective up to a constant as

$$\|x\|^2-M_4(\|r-T\|^2+\|s-D\|^2).$$

### Exhaustion by trees

For block 3 use the uniform comparison distribution on the 28 cells. For block 1 work in units of $1/1440$. In each of the first twelve columns put 30 on row three and 33 on each of the other two retained cells. In each remaining column put 32 on each retained cell. The row sums are 360 and the column sums are 96, giving the target margins.

At a local maximum the derivative toward this comparison distribution $y$ is nonpositive, so

$$M_4(\|r-T\|^2+\|s-D\|^2)\le\|x\|^2-x^Ty\le1.$$

Each margin is positive and within $1/2000$ of its target. In the bipartite graph of positive cells a cycle permits a two-sided alternating motion with fixed margins and strictly positive quadratic coefficient, which is impossible. In any connected component with rows $I$ and $b$ columns the two sides have equal total mass. Thus

$$\left|\sum_{i\in I}T_i-b/w\right|\le(w+4)/2000<1/(4w).$$

This multiple of $1/(4w)$ must vanish. Reducing the numerator modulo four shows $4\mid |I|$, forcing connectivity. The tree has $w+3$ edges and at least $w-3$ singleton columns. No row can have $q+1$ singletons since $(q+1)(1/w-1/2000)>T_i+1/2000$. The quotas sum to $w-3$, so all are attained and each remaining column has degree two. Contracting these three columns gives a tree on the rows.

### Testing and counting the four-row supports

The routine `four` enumerates triples of distinct row pairs and keeps the 16 that connect all four rows by reachability from zero. For each tree start with multiplicities $(q,q,q,q,1,1,1)$ of the singleton masks and the three edge masks. The recursion `place` chooses a fitting mask of positive multiplicity for the next column, decrements its count and sums continuation counts. At zero remaining multiplicity it returns one. Columns are labeled, and identical singleton masks give a single choice regardless of multiplicity. The support recovers the row tree from the three double columns. Thus each support is counted once.

For each tree the recursion also returns one successful placement. On the complete $4w$-cell grid the exact face solve below checks negative tangent curvature, positive masses, equal active payoffs and strict inequalities at every inactive cell. The entry formula on the full grid uses only equality of column labels, so an arbitrary column permutation preserves it. Every placement of the same tree is such a permutation on the full grid, followed by deletion of unused cells to obtain the specified game. Deletion removes only inactive inequalities. Each counted support therefore has a strict local maximum, unique by strict concavity on its face.

For block 1 the counts per tree are 4,094,208 three times, 4,515,264 six times, 5,192,640 six times and 5,613,696 once, totaling 76,143,744. For block 3 all seven masks in each placement are distinct, giving $16\cdot7!=80{,}640$.

## The five-row block

Use $w=19$ columns, numbered from zero. In column $c$ of type $m_c$ retain the rows $i\in\{0,1,2,3,4\}$ with bit $2^i$ set. Only the low five bits determine the retained rows. Order cells by $5c+i$. The type sequence is

$$ (7, 13, 14, 14, 19, 21, 22, 22, 25, 25, 25, 25, 26, 26, 26, 39, 45, 46, 53).$$

Use $q=(3,3,3,3,3)$ and $d=(-235000, -585000, -960000, 890000, 890000)$. Define

$$L=10^{15},\quad R=10^{20},\quad M=10wLR^2,\quad T_i=\frac{q_iL+4L/5-4d_i}{wL},\quad D_c=\frac1w.$$

For each type the pair adjustments $h^m_{ij}$ follow lexicographic order on pairs of retained rows. The shifts $u_i^m$ follow increasing row order.

| Type | Pair adjustments | Cell shifts |
| ---: | --- | --- |
| 7 | 99370000, 93331667, 100000000 | 100000000, 100000000, 100000000 |
| 13 | 81431667, 84721667, 85446667 | 100000000, 94580000, 90778333 |
| 14 | 74971667, 80521667, 79046667 | 76838333, 100000000, 87238333 |
| 19 | 78271667, 80171667, 80521667 | 100000000, 75828333, 86228333 |
| 21 | 78871667, 81521667, 82246667 | 100000000, 97140000, 87578333 |
| 22 | 74971667, 80521667, 79046667 | 76838333, 100000000, 87238333 |
| 25 | 71521667, 71521667, 69346667 | 100000000, 77578333, 77578333 |
| 26 | 70121667, 70121667, 69346667 | 100000000, 100000000, 100000000 |
| 39 | 84470000, 77403333, 62585000 | 100000000, 71926667, 98608333 |
| 45 | 78871667, 81521667, 82246667 | 100000000, 97140000, 87578333 |
| 46 | 79371667, 91668333, 94126667 | 35733333, 63295000, 100000000 |
| 53 | 81431667, 84721667, 85446667 | 100000000, 94580000, 90778333 |

### Payoffs

Put $P^m_{ii}=0$, $P^m_{ij}=P^m_{ji}=L+5h^m_{ij}$ for $i<j$ and $a_{ic}=MT_i+u^{m_c}_i$. Extend the pair adjustments by zero for pairs involving an absent row, as in the code. With brackets denoting indicators, define

$$ (A_2)_{(i,c),(j,b)}=-M+a_{ic}+a_{jb}-M[i=j]-(M+wP^{m_c}_{ij})[c=b].$$

Since $wL$ divides $M$, all row rewards are integers. The verifier builds this matrix and checks its dimension, integrality and symmetry. For a distribution $x$, let $r,s$ denote its row and column margins and put $B_{(i,c),(j,b)}=wP^{m_c}_{ij}[c=b]$ and $u_{ic}=u_i^{m_c}$. On the simplex,

$$x^TA_2 x=\text{constant}-M(\|r-T\|^2+\|s-D\|^2)+2u^Tx-x^TBx.$$

Here $|u_{ic}|\le L/100$ and $0.99L\le P^m_{ij}\le1.01L$ for different retained rows. In particular $0\le B_{kl}\le 42L$.

### Tree flows and the margin estimate

Consider any tree on the five rows. Give each of its four edges a different labeled column retaining its two endpoints. Assign the other $w-4$ columns as singletons, $q_i$ to row $i$, respecting the types. This defines a candidate support. The following construction proves feasibility at margins $T,D$ for every candidate. The enumeration below finds such candidates, so it also proves existence of a comparison distribution for this block.

In units of $1/(wL)$ give each singleton mass $L$. The remaining demand at row $i$ is $wLT_i-q_i L$. Root the tree at row zero. Process edges from the leaves upwards. On the edge from parent $i$ to child $j$, give the child its remaining demand $b$, give the parent $a=L-b$ and subtract $a$ from the parent's demand. The routine `layout` checks both masses exceed $L/10$ and the final root demand is zero. It tests every four-edge subset of the ten row pairs, keeping exactly the 125 connected ones by reachability. Each row tree gives a bipartite tree by subdividing its edges with their assigned columns and attaching the singletons. This tree has $w+5$ vertices and $w+4$ edges.

Let $y$ be a comparison distribution with these target margins. At any local maximum $x$ on the block simplex, or on a candidate face with $y$ on the same face, the derivative towards $y$ is nonpositive. Thus

$$M(\|r-T\|^2+\|s-D\|^2)\le x^TBy-x^TBx+u^T(x-y)\le 43L.$$

Since $M\ge43LR^2$, each margin differs from its target by at most $1/R$. Each $T_i$ also differs from $(5q_i+4)/(5w)$ by at most $1/20000$.

### Exhaustion of possible maxima

All margins are positive. A cycle in the bipartite support graph would give a two-sided motion alternating in sign on its edges and fixing both margins. Every cycle column contributes $2wP^m_{ij}>0$ to the quadratic coefficient along this motion, contradicting local maximality.

In a connected component with row set $I$ and $b$ columns, the two sides have equal mass. Hence

$$\left|\sum_{i\in I}\frac{5q_i+4}{5w}-\frac bw\right|\le 2\cdot26/20000<1/(5w).$$

The difference is a multiple of $1/(5w)$ and must vanish. Reducing the numerator modulo five gives $4|I|\equiv0\pmod5$. Since every component contains rows, all five rows belong to one component. Hence the support is a tree with $w+4$ edges. At least $w-4$ columns have degree one. Row $i$ cannot contain $q_i+1$ singleton columns, since the verifier checks

$$(q_i+1)(1/w-1/20000)>(5q_i+4)/(5w)+2/20000.$$

As $\sum_i q_i=w-4$, every quota is attained. Each of the four other columns has degree two. Contracting those columns gives a simple tree on the five rows.

### A unique interior maximum on every candidate face

For a vector on a bipartite tree, each entry is the difference between the sums of row and column margins on one side of the cut obtained by removing that edge, up to sign. All internal entries cancel. For any tangent vector $v$ with margins $r_v,s_v$, Cauchy-Schwarz and the upper bounds of 25 edges and 26 vertices give

$$\|v\|^2\le25\cdot26(\|r_v\|^2+\|s_v\|^2).$$

The maximum absolute row sum of the principal submatrix of $B$ on the support is below $42L$, since at most two active cells share any column and the diagonal vanishes. Thus $M>42L\cdot25\cdot26$ gives strict negative curvature on the face. Compactness and strict concavity give a unique maximum there.

Apply the cut identity to its difference from the target flow. With $Y=wLx$, every active entry of $Y$ differs from its prescribed flow by at most

$$\epsilon=26\cdot wL/R.$$

This is smaller than $L/10$, so the face maximum is interior. Its active payoffs are all equal.

### Exact inactive payoff signs

Multiply payoff differences by $L$. Within column $c$ of type $m$ the terms depending on the tested row $i$ are

$$v_i+Lu_i^m-\sum_jP^m_{ij}Y_{jc},\qquad v_i=LM(T_i-r_i).$$

All row potentials may be shifted by a common constant. Set $v_0=0$ by this convention. At a split column from parent $i$ to child $j$, active equality gives

$$v_j=v_i+L(u_i^m-u_j^m)+P^m_{ij}(Y_{ic}-Y_{jc}).$$

The routine `gaps` computes integer potentials $\widehat v$ with prescribed flows $a,b$ substituted for the two masses. Every root path has length at most four, so the error in each potential is at most $8(1.01L)\epsilon$. At each other retained row $k$ the computed gap relative to $i$ is

$$\widehat v_k-\widehat v_i+L(u_k^m-u_i^m)+P^m_{ij}b-P^m_{ki}a-P^m_{kj}b.$$

The error in this scaled difference is at most $(16+3)(1.01L)\epsilon<20L\epsilon<L$. Every computed split gap has absolute value greater than $100L$. At a singleton the computed inactive gap is at most the range of $\widehat v$ plus $2L^2/100$ minus $0.99L^2$. The range is checked below $0.9L^2$, and the same error bound applies. All singleton gaps are strictly negative. These estimates apply to every completion of a fixed tree and four split types, even though the shifts can change the stationary masses in the singleton columns.

A positive inactive gap permits a profitable inward direction. With all gaps negative, the only feasible directions of zero derivative lie in the face, where the curvature is strictly negative. This proves that a candidate gives exactly one ESS if all split gaps are negative and none otherwise.

### Counting labeled supports

The routine `singleton_table` enumerates the $\binom{w}{4}$ unordered sets of four labeled split columns. It records their multiplicities by sorted tuple of types. There are 744 distinct tuples among 3,876 labeled sets. Permuting labels within each type carries any one set to any other of the same type, so the number of singleton completions is constant within each class.

Fix such a set $F$ and write $I_c$ for the rows retained in column $c$. The number of completions is

$$[\prod_{i=0}^4 z_i^{q_i}]\prod_{c\notin F}\left(\sum_{i\in I_c}z_i\right).$$

Each factor chooses the row of a particular labeled column. Split the $w-4$ factors after the seventh. For each group, `poly` starts with coefficient one at the zero vector and multiplies by one factor at a time. It encodes an exponent vector $a$ by $\sum_i4^i a_i$. Discarding terms with $a_i>q_i$ is exact because exponents can only increase. All retained digits fit in base four. Subtracting a retained code from $\sum_i4^i q_i$ gives the complementary exponents without borrowing. The dot product of complementary coefficients counts the assignments. Every class has a positive count.

For each tree, enumerate an ordered type tuple with the type on each edge retaining both endpoints. Discard tuples whose sorted key is absent from the table. For a key occurring $b$ times in the enumeration of labeled sets, let $k_m$ count its copies of type $m$. The number of placements on the tree is $b\prod_m k_m!$ because the labels within each type can be bijected to their assigned edges in any order. Multiply by the completion count for that key. The split columns of a support recover its labeled tree and all other cells recover its singleton assignment, so there is no duplication.

Each split column has one inactive cell. For each tree and each eligible ordered tuple of split types, the verifier counts positive inactive gaps on the four split columns. This takes 15,610 tests. Restoring the multiplicities gives the following counts.

| Positive gaps | Labeled split placements | Completed supports |
| ---: | ---: | ---: |
| 0 | 97,690 | 10,167,803,988 |
| 1 | 4,643 | 458,232,840 |
| 2 | 59 | 5,584,868 |
| 3 | 0 | 0 |
| 4 | 0 | 0 |

### Direct integer checks on the matrix

For each of the 125 row trees in the middle block, the verifier selects a passing placement and completes it by assigning the singleton columns recursively.

Group the singleton cells of each row together and leave the eight split cells separate. This gives thirteen groups. For group totals $y$, put $F_{ig}=3/|g|$ on group $g$ and zero elsewhere. The distribution with equal masses in each group is $Fy/3$. Within a singleton group the terms depending on redistributing its fixed total are $2\sum u_i x_i-M\sum x_i^2$. Completing the square shifts the equal allocation by $(u_i-\bar u_g)/M$ at each cell. The gain on the affine space is independent of the group totals, so solving for those totals uses $A'=F^T(A_2)_{SS}F$.

With $b$ the last group, let $E$ have columns $e_i-e_b$ for all other groups. Write $y=e_b+Ev$. The system is

$$Hv=E^TA'e_b,\qquad H=-E^TA'E.$$

Bareiss elimination updates the upper triangle and augmented column by two by two determinants divided by the preceding leading minor, initially one. By the bordered minor identity the pivots are the leading minors. Positive pivots verify positive definiteness and every division checks its remainder. Back substitution recovers $(\det H)y$. Restoring the within-group shifts gives $z=3M(\det H)x$. The code checks the sum and exact support, equality of active entries of the block matrix times $z$ and strict inequality at every inactive cell.

In the four-row blocks the same routine works directly on the active principal matrix of the full grid, with one coordinate per cell and no shifts. Positive leading minors of $H$ give negative curvature on the face. The strict inactive inequalities then imply strict local maximality by the direction test.

### Combined representatives

Divide each integer vector and its absolute active payoff by their common greatest divisor. For three such vectors $x,y,z$ with unnormalized active payoffs $-u,-v,-w$, the vector

$$(vw x,uw y,uv z)$$

has unnormalized active payoff $-uvw$ throughout the support. Normalizing gives the optimal mass split. For each middle-block tree index $i$ from 0 through 124 the verifier uses outer indices $i\bmod16$ and $(i+\lfloor i/16\rfloor)\bmod16$. This includes every tree of every block. For all 125 representatives it multiplies by the full matrix and checks positivity on 51 coordinates, active equality and all 79 strict inactive inequalities.

For any combined support write a tangent vector by blocks as $p_i+\alpha_i x_i$ where $x_i$ are normalized block maxima, $p_i$ have zero sum and $\sum_i\alpha_i=0$. Stationarity cancels the cross terms, leaving $\sum_i(p_i^TA_i p_i-a_i\alpha_i^2)$, negative for every nonzero tangent vector. The mass split argument covers every triple. Its supports are recovered by intersection with the three blocks, giving the exact count

$$76{,}143{,}744\cdot10{,}167{,}803{,}988\cdot80{,}640=62{,}432{,}670{,}497{,}254{,}934{,}446{,}080.$$

## Geometry for the upper bound

Now $A$ is arbitrary and symmetric. Write $Q(v)=v^TAv$. On the support face of a strict local maximum the first derivative in every tangent direction is zero and $Q$ is negative definite on that tangent space. Otherwise there is a flat or upward curving line. Strict concavity on the face precludes any other local maximum there, even on its boundary. Thus supports are unique and incomparable. For distinct maxima $x,y$ we also have $Q(y-x)>0$, since a quadratic with strict local maxima at both ends of a segment must curve upward.

Use the complements of supports as members of an antichain. A link at $P$ keeps members containing $P$ and removes $P$ from each. The points are still strict maxima on the simplex with the coordinates of $P$ fixed to zero. Taking subfamilies is always allowed. Restricting the available vertices for missing sets does not require any more coordinates to be fixed to zero.

### Ordering and separation

Call a family ordered if the points can be ordered so every nonempty positive combination of forward displacements has positive $Q$. This property passes to subfamilies and links since the same displacements are used. A singleton member makes the family ordered. Indeed, if there is another point, $Q$ on the sum-zero space has a positive direction and is negative definite on the codimension-one subspace tangent to that singleton's facet. Completing the square gives coordinates $Q=s^2-\|u\|^2$. Use a common origin and order by $s$. For every forward difference $s>\|u\|$, a condition preserved by positive combinations. Families of size at most one need no comparison.

Fix an interior point $y$ in the order, with missing set $S$. Every other point $x$ has positive total mass on $S$ by incomparability. Restrict $x-y$ to $S$ and divide by that mass to get a probability vector. The convex hull of the earlier vectors is disjoint from that of the later vectors. Otherwise subtract the earlier convex combination of the full normalized displacements from the later one. The result has positive $Q$ by the order, yet vanishes on $S$ and is tangent at $y$.

Strictly separate the two compact convex hulls, for example by the perpendicular bisector of a shortest segment joining them. Since the vectors have sum one, absorb the threshold into the linear functional. It is positive on earlier vectors and negative on later ones. Partition $S$ into $B,C$ by putting positive coefficients in $B$, negative coefficients in $C$ and assigning zeros arbitrarily. Both parts are nonempty. No earlier member contains $B$ and no later member contains $C$. At the first point take $B$ empty, $C=S$, and at the last take the reverse, using incomparability.

In particular singletons must be endpoints. Every link has at most two singleton members, so linking at one vertex shows the graph of pair members has maximum degree two. An interior pair has one vertex entering, absent from all earlier members, and one leaving, absent from all later members. If there is a singleton, reverse the order if necessary to put it first. The earliest edge of a hypothetical cycle is interior because a singleton precedes it and the rest of the cycle follows it. The other cycle edge at its leaving vertex would then occur later, a contradiction. Thus the pair graph is a forest in that case.

## Counting by weight

Put $N=130$. At depth $p=|P|$ assign each residual member of size $s$ the integer weight

$$W(p,s)=\frac{N!\,s!}{(p+s)!},\qquad 1\le s<N-p.$$

Initially every member has weight $N!$. For $s\ge2$ the identity $sW(p+1,s-1)=W(p,s)$ counts its weight by summing over all its vertex links.

The tables count members of size at least two on $m$ available vertices. For a fixed pair count $e$ we bound their total weight. The ordered table returns all such bounds indexed by $e$, and the general table returns their maximum, using the reduced weights at depths 61 through 66 defined below. Only realizable cases need to be covered. For $m<2$ or $p\ge N-2$ the weight is zero. Otherwise we include $eW(p,2)$ directly. All recursive links increase $p$ and decrease $m$.

### The ordered table and first and last occurrences

In `ordered(p,m,b)` we have an order as above and $b$ singleton witnesses on separate vertices outside the $m$ available ones. The witnesses participate in the order but are uncounted. The pair graph has at most $m$ edges, or $m-1$ with a witness. At most $2-b$ pairs occupy endpoints. Select $h=\max(0,e+b-2)$ interior pairs.

Start with the $k=m-h$ vertices that do not enter at a selected pair. Process selected pairs in order, replacing the leaving vertex by the entering one. No vertex enters twice or leaves twice, and if it does both it enters first. Thus every replacement is possible. Every member of size at least three is contained in the current set of $k$ vertices at its position. It cannot contain a future entering vertex or a past leaving vertex. Its size is at most $L=\min(k,N-p-1)$.

For each $r$-subset record its first and its last occurrence as a subset of a member in the order. For $r\ge2$ the number of distinct subsets that can occur within larger members is bounded by

$$D_r=\binom{k}{r}+h\binom{k-1}{r-1}.$$

The first term counts the initial possibilities, and each exchange adds only subsets containing its entering vertex. This bounds both first and last occurrences available to larger members. For $r=1$ use $D_1=m-h=k$, since the selected pairs already use $h$ distinct first occurrences and $h$ distinct last occurrences.

Consider a member of size $s\ge3$ with partition $B,C$ from separation. All its $r$-subsets containing $B$ occur for the first time here. All containing $C$ occur for the last time here. If $a=\min(|B|,|C|)$ this accounts for

$$U(s,a,r)=\binom{s-a}{r-a}+\binom{a}{r-(s-a)}$$

occurrences, with out-of-range coefficients zero. First and last are counted separately even if they coincide.

For $1\le r\le\lfloor L/2\rfloor$ the program constructs nonnegative integer prices $t_r$. The required inequality holds for every $3\le s\le L$ and $0\le a\le\lfloor s/2\rfloor$,

$$\sum_r t_r U(s,a,r)\ge 2W(p,s).$$

It suffices to check the most balanced partition for each size. For fixed $s,i$ put $d=s-i$. By binomial symmetry $U(s,a,i)=\binom{s-a}{d}+\binom{a}{d}$. The forward differences of $\binom{x}{d}$ are $\binom{x}{d-1}$ for $d\ge1$, nondecreasing in $x$ (and the function is constant for $d=0$). Transferring one unit from the larger side to the smaller until balanced therefore minimizes every occurrence count at once. All prices are nonnegative.

Descending in $r$, the verifier sets $a=r$ and covers any remaining deficits for sizes $2r$ and $2r+1$ by ceiling division. The check at each step compares the current price times the occurrence count to the remaining deficit. Later increases and smaller-index prices only add coverage. Since each kind of occurrence is used at most once per subset, the total beyond pairs is at most $\sum_r D_rt_r$. The two occurrence types cancel the factor two in the checked inequalities. This pays the full weight of each member even if only one of its vertices entered at an exchange.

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

The routine `occurrences` caches this bound by depth, vertex count and exchange count. The ordered table also applies a vertex bound. At a vertex of pair degree $g$, the link of larger members avoids the $g$ neighbors. The incident pairs supply $g$ singleton witnesses. The order passes down even if $g=0$, so the score is the maximum entry of `ordered(p+1,m-1-g,g)`. Sum these scores by the degree calculation below, using the vertex bound outside $56\le p\le71$. Within that range the code uses the occurrence bound alone.

### Retaining forbidden edges across several links

The routine `general(p,f)` counts weight on all $m=N-p$ remaining vertices. Besides the graph $G$ of actual pairs, keep a simple graph $F$ of $f$ forbidden pairs. It has two properties.

1. No current member contains an edge of $F$.
2. The link at either endpoint of each edge of $F$ is ordered.

Initially $F$ is empty. We discard it outside depths 61 through 67, which only weakens the requirements. The graphs are disjoint, so $e=|G|\le\min(m,\binom m2-f)$. For $m=3$ only pairs can contribute. Otherwise, for each vertex $v$ let $g,j$ be its degrees in $G,F$, respectively. To bound the contribution from larger members take their link at $v$.

* If $g>0$, the incident pairs become singleton witnesses. If $g=0$ and $j>0$, the second property of $F$ supplies the order. In both cases the larger members in this link avoid all $g+j$ neighbors by incomparability or the first property. Use the maximum of `ordered(p+1,m-1-g-j,g)` after the adjustment below. No forbidden edges need to be passed to this ordered calculation.
* If $g=j=0$, use the general child bound, called `free` in the code. All edges of $G\cup F$ survive the link. The old prohibitions still hold and incomparability forbids every actual pair in a larger member. Each endpoint of an edge of $G$ had an ordered link because that link included a singleton. For an endpoint of an edge of $F$ we already had an ordered link. Linking there and at $v$ commutes, and an order passes to subfamilies and links. This proves the second property for the whole union.

At depths 60 through 65 pass just $G$ to the free child, using `general(p+1,e)`. At depth 66 pass $G\cup F$ using `general(p+1,e+f)`. Elsewhere the child discards the graph. Use $J=0$ when $f=0$. For $f>0$ use $J=2$ at depths 61 through 66 and $J=4$ at depth 67, since each retained pair graph has maximum degree two. The code sets `width` to $J+1$. Allowing $j>f$ in the local maximizations only enlarges their domains.

### Transferring weight between two orders of linking

At depths 60 through 65 use the following outgoing coefficients $\alpha_p$, zero elsewhere.

$$(8,26,\beta(e),\gamma(e),16,12)/32,$$

$$\beta(e)=\begin{cases}64&1\le e\le21,\\52&22\le e\le24,\\43&25\le e\le30,\\32&\text{otherwise},\end{cases}\qquad
\gamma(e)=\begin{cases}62&3\le e\le21,\\55&22\le e\le29,\\41&30\le e\le32,\\37&33\le e\le37,\\25&e>52,\\32&\text{otherwise}.\end{cases}$$

These functions are `boost` and `up`. Their incoming versions at depths 63 and 64 use $f$ because exactly the previous pair graph was retained. The target bounded by `general(p,f)` counts pairs in full. For each member of size $s\ge3$, sum $W(p+1,s-1)$ over its vertices, multiplying a summand by $1-\alpha_{p-1}$ when that vertex has positive forbidden degree. This is integral since the verifier checks divisibility by 32 at the relevant depths. The ordered table bounds ordinary weight.

Call a vertex free if $g=j=0$. Use the child target for its link. At other vertices use the ordered child bound $x$ at pair index $k$. Put $Z=W(p+1,2)$. Before relaxing the coefficients, the expression to bound for the unranked score $R_{gj}(k)$ is the ceiling of

$$ (1-\alpha_{p-1}[j>0])x + \alpha_p[g>0](x-kZ). $$

The first term applies the current discount. The second compensates for the discounts taken inside free children. Fix a member $S$ of size $s\ge4$ where $\alpha_p>0$. A child discount requires first linking at a free $v\in S$ and then at $u\in S$ of positive forbidden degree in that child. Its forbidden graph is exactly $G$, so $g_u>0$ here. Each such discount equals $\alpha_p W(p+2,s-2)$. Linking first at $u$ adds

$$\alpha_p W(p+1,s-1)=(s-1)\alpha_p W(p+2,s-2),$$

enough for every choice of $v$. Triples become pairs and incur no child discount. Thus the two terms account separately for incoming and outgoing transfers, including when both degrees are positive.

For the unranked bound in `adjmax`, use incoming numerators 32 and 25 respectively at depths 63 and 64, and an outgoing numerator of 64 at depths 62 and 63. These relaxations only increase the score, since $x\ge kZ\ge0$. The resulting expression is nondecreasing in $x$. The ranked estimates use the actual rates.

If a free vertex has a known ordered link, we may also use its ordinary ordered bound since its incoming discount vanishes. If the current family itself is ordered, its ordinary ordered bound covers its target. This proves the induction step once the vertex scores are summed.

### Allocating vertex degrees

Write $B_{gj}$ for `free` if $g=j=0$ and for $\max_k R_{gj}(k)$ otherwise in the general calculation. In the ordered calculation use the original child scores. The degree calculation applies both here and in the ordered recursion with $f=J=0$.

If $u$ vertices have actual degree two then the numbers of vertices of degrees zero, one and two are $m-2e+u$, $2e-2u$ and $u$. We have $\max(0,2e-m)\le u\le e$. A nonempty forest has at least two leaves, reducing the upper endpoint to $e-1$. The same reduction applies to any simple graph with one or two edges.

For integers $r,d$ with $d>0$ put $H_g=\max_j(dB_{gj}-rj)$ over the allowed range $0\le j\le J$. Since the forbidden degrees sum to $2f$, the weight beyond pairs is bounded by

$$\left\lfloor\frac{(m-2e)H_0+2eH_1+u(H_0-2H_1+H_2)+2fr}{d}\right\rfloor.$$

Take the larger endpoint value in $u$. For $f>0$ the function `allocation` tries the three slopes $(B_{gJ}-B_{g0})/J$ for $r/d$ and takes the smallest bound. When $f=0$, only $j=0$ is possible and no slope is needed. Each choice is valid separately. The ordered table uses $f=0$ and the same degree calculation.

## A sign restriction on triples

The additional bound in `sharp` is used at depths 60 through 67 with $m=N-p$ and $e\ge3$. We work in the current simplex after linking, so a pair or triple means a residual missing set. Call vertices incident to the pair graph $G$ nonisolates. Only the counted members are needed here.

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

For some degree counts we enlarge the partner set at every degree-two vertex. Assign each exceptional triple to a single endpoint witness. At a degree-two vertex add both other vertices of each exceptional triple through it to the allowed partners, including the isolates already allowed. For a triple assigned to an isolate this requires at most one new vertex there. For a triple assigned to a leaf it requires at most two. Count these allowances, even if unnecessary, in $d'_v$. Still use one per incidence at degree-one vertices. A triple assigned to a leaf costs at most five in total since one vertex is itself a leaf. A triple assigned to an isolate costs at most two in total. Thus $d'_v\ge d_v$ and $\sum d'_v\le5a+4D$. Without enlargement take $d'_v=d_v$ and retain $3a+4D$. Write $A_1=5$ with enlargement and 3 otherwise.

The full calculation enlarges at depths 62 through 64 with $a\le4$ and $c<55$. At depth 65 it enlarges only for $a=0$. With no leaves the enlargement costs no additional allowance and may be used even in the cheaper calculation.

Put $Z=W(p+1,2)$. With no leaves take $t=\lfloor3Z/2\rfloor$ at depth 62 and $t=Z$ elsewhere. With leaves take $t=\lfloor42Z/50\rfloor$ at depth 63 and $t=\lfloor39Z/50\rfloor$ otherwise. Use $w=\lfloor iZ/20\rfloor$ for a nonnegative integer $i$. Each choice is valid separately.

### Limiting the compensation by exchanges

At a nonisolate $u$ with $g=1$ or $2$, write $r=r_u$, $k=k_u$, and let $d$ be the number of exceptional triples through it. The rank argument supplies a set of at most $r+1$ vertices containing every possible nonexceptional partner and **all isolates**. This holds even when the partner count is zero, since the cap was truncated at zero. In particular the set contains every free vertex. Keep the entire set for this argument, even if some isolates are unavailable in the child.

The $k-d$ nonexceptional triples yield pair members of that ordered link. The $g$ singleton witnesses occupy endpoints, so at least $k-d+g-2$ of these pairs are interior. Select all such interior pairs for exchanges. Each lies entirely in the partner set. Every child member of size at least three can contain at most

$$r+1-(k-d+g-2)=r+d+3-g-k$$

vertices from that set. Indeed, within the set omit the entering vertices initially and replace each leaving vertex by its entering vertex in order. The same argument as for the ordered table works with only these selected pairs. At every position the intersection with the partner set must fit the current slots. This also covers a negative lower bound on the number of exchanges.

Write $R=r+d'$. We have $k\le R$ by the forest bound. For a parent member of size $s\ge4$ the fraction of its $s-1$ other vertices that are free is at most

$$\eta_g(R,k)=\min(3,c,R+3-g-k)/3.$$

Here $c=m-e-a/2$ counts all isolates, including all free vertices. Consequently in the adjusted score we may multiply the compensation term by $\eta_g(R,k)$ before taking the ceiling. This pays for all the free choices in the two-link calculation. The additional estimates below bound the same term. We allow $R$ to stop at $m+2$. This truncation is safe. The enlarged set has size at most $m$ even after including all exception endpoints. At $R=m+2$ the slot allowance $R+3-g-k$ is at least $m-1-g-j-\max(0,k+g-2)$, the entire current set for the child exchanges used below. The truncated difference $R-r$ is at most $d'$. In the enlarged degree-two case all $k$ pairs are interior and use partners. Thus at any cut there are at most $R+1-k$ partners present, of which at most $R-k$ continue through an exchange.

### Pricing sides by their numbers of isolates

Fix the ordered child at a nonisolate $u$ of the parent pair graph. Write $Y=x-kZ$ for its weight beyond pairs, first using actual weight for $x$. A child member $T$ of size $s\ge3$ with $r$ parent isolates requires compensation at most $\alpha_p(r/s)W(p+1,s)$. Indeed only free vertices can induce a discount in the opposite order, and a particular choice costs $\alpha_p W(p+2,s-1)$. Let $B_*$ be six times the weight to be compensated before multiplication by $\alpha_p$. The exchange bound gives $B_*\le 6\eta_g(R,k)Y$.

We can also count the compensation one isolate at a time. Put $m=N-p$. In the ordered link at $u$ there are at most $m-1-g-j$ available vertices. For a particular parent isolate $v$ still available, take just the members of size at least three containing $v$, then remove $v$. The resulting family is ordered by inheritance, has sizes at least two and uses at most $m-2-g-j$ vertices. Its ordinary weight is exactly the sum of $W(p+1,s)/s=W(p+2,s-1)$ over these members before removal. We may omit all singleton witnesses. An unavailable isolate contributes zero. Thus

$$B_*\le 6c\max\big(\texttt{ordered}(p+2,m-2-g-j,0)\big).$$

The two possible orders of linking need no extra multiplicity here. Each occurrence is indexed by the choice of $v$ and the child member that contains it.

### Counting isolate subsets during exchanges

For a third bound let $L=\min(c,R+3-g-k)$. When $L=0$ no compensation is needed. We use the following calculation with $1\le L\le5$, and also at depths 62 through 64 with $6\le L\le8$. Any slot limit may be relaxed to $c$. In the exchange argument the partner set includes every isolate. Thus at most $L$ isolates are present in the current set at any step. Each isolate is present over at most one interval of steps, since it enters at most once, leaves at most once and cannot reenter after leaving.

Use the universe of $M'=N-p-2$ vertices obtained by removing $u$ and one of its pair neighbors. All $c$ isolates remain. Every child member of size at least three lies in this universe by incomparability. Separate it into its first and last sides by the ordered argument. A side with $a'$ isolates and $b'$ others has type $(a',b')$. Each first side occurs for the first time as a subset here and each last side occurs for the last time. This includes an empty side at an endpoint. We use the same capacity $n(a',b')$ in either direction.

* If $a'=0$ use $\binom{M'-c}{b'}$.
* If $(a',b')=(1,0)$ use $L$. A singleton first side cannot have entered at a preceding selected pair, as the pair would contain it. Thus it was present initially. The reverse argument uses the final set.
* For the remaining types use

$$n(a',b')=\left(\binom L{a'}+(c-L)\binom{L-1}{a'-1}\right)\binom{M'-c}{b'}.$$

Indeed order the isolates by the start of their presence intervals, breaking ties arbitrarily. For a co-occurring subset, all earlier elements are present when the last one starts. Subsets drawn from the first $L$ isolates have the first binomial bound. Each later isolate is last for at most $\binom{L-1}{a'-1}$ choices. Allow arbitrary choices among the other vertices. This proves the displayed bound even if some isolates never occur in a member.

For each $d=2,3,4$ (only $3,4$ for $L\ge6$) pay $dY$ toward $B_*$, independently of the exceptional count denoted by $d$ earlier. For a member of size $s$ with $r$ isolates it remains to pay at most the positive part of $(6r/s-d)W(p+1,s)$. For two side types $(a',b'),(u',v')$ put $r=a'+u'$ and $s=r+b'+v'$. Whenever $r\le L$, $b'+v'\le M'-c$, $s\ge3$ and $6r>ds$, the routine `limited` constructs nonnegative prices satisfying

$$y_{a'b'}+y_{u'v'}\ge\left\lceil(6r-ds)W(p+1,s)/s\right\rceil.$$

A positive deficit implies $b'+v'<(6-d)L/d$, which explains the cutoff in the code. Process types in decreasing lexicographic order of $(n(a',b'),a',b')$. Set each price to the smallest nonnegative integer that covers the constraints with previously priced types and with itself. Each required inequality is checked when the later price is chosen. The two directions of occurrence give

$$B_*\le dY+2\sum_{a',b'}n(a',b')y_{a'b'}.$$

### Pricing the second links by their available vertices

Use this estimate at depth 63 for $1\le c\le7$ and $j=0$ when compensation is needed. In the child order at $u$, let $m'=N-p-1-g-j$, $h=\max(0,k+g-2)$ and $K=m'-h$. Exchange at all $h'\ge h$ interior pairs. Write $K'=m'-h'$. Assume there is a large child member, so $K'\ge3$. The current set always has at most $d$ isolates, where $d$ is the slot bound used, at most $c$. Indeed including additional exchanges only excludes more vertices at any cut. Each selected entering vertex is excluded before its exchange and each leaving vertex after it.

For each available isolate $v$, let $n_v$ count the other vertices that are ever present together with $v$. Use zero for unavailable isolates. On arrival, including initial presence, an isolate sees $K'-1$ others. Each later exchange during which it remains present adds at most one. At any exchange at most $d$ isolates remain present, and at most $d-1$ if an isolate leaves. If $c'$ isolates are available then at least $c'-d$ leave before the end. Hence

$$\sum_v n_v\le c'(K'-2)+(h'+1)d\le c(K-2)+(h+1)d=:C_0.$$

The last inequality first increases $c'$ to $c$ and then decreases $h'$ to $h$, using $c\ge d$. For degree two without leaves when $R+1-k\le c$, the program also takes the minimum with $c(K-1)+h(d-1)$. Here $h=h'=k$, $d=R+1-k$ and the bound on continuing partners above applies at every exchange. Also $n_v\le m'-1$. The second link at $v$ taken among large child members uses only these $n_v$ vertices.

Let $i_v$ be its pair count. We have $i_v\le n_v$ by the degree bound. We can also bound the sum by counting child triples. There are at most $\max(1,2K-4)$ such triples. With two or more, the first and last use at least three first and three last slot occurrences respectively among triples, and every interior triple needs at least one singleton occurrence by separation. The slot proof for large members applies unchanged to the subfamily of triples with the selected exchanges retained. This gives at most $2K'-4$ triples. A triple with $r$ isolates contributes $r\le1+\binom r2$ to the sum. At most two triples contain a given pair by linking at that pair and counting singletons. The interval argument above bounds the number of co-occurring isolate pairs. Consequently

$$\sum_v i_v\le \min\left(C_0,\max(1,2K-4)+2\left[\binom d2+(c-d)(d-1)\right]\right)=:C_1.$$

For $s=3,4$, put $Z'=W(p+2,2)$. Let $J_s$ be the maximum of $\lceil(4x-siZ')/n\rceil$ over $1\le n\le m'-1$ and entries $x$ at pair index $i$ of `ordered(p+2,n,0)`. It is nonnegative by the entry for $n=1$. Four times each second link's ordinary weight is at most $si_v Z'+n_v J_s$, also true for $n_v=0$. Summing as in the separate isolate estimate gives

$$B_*\le\left\lceil6(sC_1 Z'+C_0 J_s)/4\right\rceil.$$

The routine `intercept` computes $J_s$. Since the sum of the second-link weights covers the required compensation before multiplying by the transfer fraction, the factor six converts this to the units of $B_*$. The code uses both estimates when $Y>0$. For $Y=0$ no compensation is required.

### A separate bound when at most one isolate fits

Suppose $L=1$. Write $m'=N-p-1-g-j$ for the available vertices of the ordered child, $h=\max(0,k+g-2)$ and $K=m'-h$. The singleton witnesses stand outside these vertices. Among large child members (size at least three), in each direction we can charge at most $K$ singleton occurrences and at most

$$C=c(K-1)+h$$

pair occurrences meeting an isolate. Use first and last occurrences among large members, counting slots for singletons as in the earlier end calculation. The verifier uses this bound for $K\ge3$.

To prove the pair bound, exchange at **all** interior pair members, say $h'\ge h$ of them. With no large member the bound is immediate. Otherwise $K'=m'-h'\ge3$. The current set has at most one isolate at each step. Indeed the selected interior nonexceptional pairs in the partner set already leave at most one slot there when $c>1$. Adding more exchanges cannot enlarge the current set at any cut in the order. A vertex is excluded before its entering exchange or after its leaving exchange, and these exclusions persist when additional pairs are selected. When $c=1$ the assertion holds directly.

Each isolate initially present or entering later accounts for at most $K'-1$ pairs at that time. Each entering nonisolate creates at most one new pair meeting an isolate. Every pair in a large member is initially present or is created on entry of its later vertex. Thus the count is at most $c(K'-1)+h'\le C$ since $c\ge1$. The same exchanges give $K'\le K$ singleton slots.

Start by paying $6Y$ toward $5B_*$. For a large member of size $s$ with one isolate the remaining requirement is at most $(30/s-6)W(p+1,s)$, positive only for triples and quadruples. Put

$$P=\left\lceil 3W(p+1,4)/2\right\rceil,\qquad S=4W(p+1,3)-2P.$$

The code checks $S\ge P\ge0$. Charge $P$ for each required pair occurrence meeting an isolate and $S$ for each singleton occurrence. An interior large triple containing an isolate has at least one singleton charge and both its isolate pairs charged. For a split into one and two, the pairs containing the singleton are charged in one direction and the other pair in the opposite direction. An empty side charges all subsets in its direction. An interior large quadruple containing an isolate has at least one isolate pair charged, whether its smaller side is empty, a singleton or a pair. These charges cover $4W(p+1,3)$ and $3W(p+1,4)/2$ respectively. Members with no isolate need no payment.

When there are at least two large members, the first and last each use at least three singleton slot occurrences in their respective direction. Each needs at most $4W(p+1,3)$, so at each end we can deduct $E'=3S-4W(p+1,3)$ from the capacity bound. With at most one large member use $4W(p+1,3)$ directly. This gives

$$B_*\le\left\lceil\frac{6Y+\max(4W(p+1,3),2(KS+CP-E'))}{5}\right\rceil.$$

### Sharing the calculation for many isolates

Use 70 for the isolate limit at depths 60 and 61, at depths 66 and 67, or whenever the cheaper calculation is selected. This dominates $m\le70$ in all calls to `sharp`. It disables estimates requiring a bounded isolate universe. At depths 62 through 65 the full calculation retains the exact count below 55. For $c\ge55$ replace it by $C=M'=N-p-2$, an upper bound since at least three vertices are nonisolates. Ranks and sums over vertices always use the true count.

For this shared case use $C$ for the isolate pool and independently $M'-55$ for its complement in `limited`. Both are upper bounds. The relevant slot limits are at most eight and do not change. The bounds on pairs meeting isolates, pairs of isolates and the one-slot charge are nondecreasing when $c$ increases to $C$. Estimates involving fewer than 39 isolates are disabled. The joint estimate uses only exact counts below 15.

With the shared limit at least 55, we omit enlargement for positive leaf counts. The leaf flag in `charge_at` is 0, 2 or 4 for the corresponding enlarged calculation. The flag 6 disables the leaf refinements. When using the cheaper calculation, the flag is 0 without leaves and 6 otherwise at depths 62 through 65.

### Two refinements of the ordered weight

We now detail how `adjusted` can lower the ordinary ordered estimate for $x$ before computing the compensation. Here $k$ counts pairs in the ordered child. Define

$$n=m-1-g-j,\qquad h=\max(0,k+g-2),\qquad K=n-h,\qquad w_s=W(p+1,s).$$

Select $h$ interior child pairs, including exceptional ones if needed. In these two refinements assume $K\ge4$. Use $s_0=R+3-g-k$ for the slot argument before taking the minimum with $c$. For a nonisolate of degree two in a graph without leaves, every exceptional triple through it has to be exceptional at an isolate. Such a triple adds at most one vertex outside the partner set. Consequently the union of endpoints of all $k$ pairs is contained in the partner set plus at most $d$ further vertices.

**Removing forbidden pairs.** For $K\ge7$ and $c<39$ the full calculation uses this at depths 62 through 65 with flag 0 or 2. After excluding the $g+j$ neighbors, at least $e-2(g+j)$ edges of $G$ survive, since the linked vertex itself now has no incident edges. Incomparability excludes them from every large child member. Some may already be absent from the $D_2$ possibilities. Both endpoints of such an absent edge must participate in exchanges, because any nonparticipating vertex is present throughout, and every vertex is present at some step. At most $2h$ vertices participate, so at most $2h$ edges can be absent, by the maximum degree of two.

When $a=0$ and $s_0<9$, at most $R+1-c=k+s_0+g-2-c$ participants can be nonisolates by the enlarged partner bound. Otherwise use $2h$. Let $D$ be the smaller of $2h$ and the applicable bound, floored at zero. Then at most $D$ parent edges have both ends participating. This leaves at least

$$L_0=\max(0,m-c-a/2-2(g+j)-D)$$

surviving parent edges with at least one nonparticipating vertex. Each is among the possible pairs and cannot occur in a large child member. We can deduct them in addition to $S(h,K)$. Indeed the destruction charges $J$ use two participants. Pairs actually occurring are never forbidden. A departure before the first large member destroys at least $K-1\ge6$ pairs, at most two forbidden. For a never-used entrant at most two of its new pairs are forbidden and at most two overlap with destruction charges, so two are still available. This works in reverse as well. After checking the original score uses the occurrence estimate, replace it by

$$\max(kZ+w_3,\ x-L_0 t_2),$$

where $t_2$ is the child pair price. The first term retains the case of at most one large member.

**One path of exchanges.** At depths 62 through 65 take the enlarged case with $g=2$ and $s_0=1$, regardless of $c$. Then $k=R=r+d'$. By the same pool argument, at most $k+1$ vertices support the $k$ pairs. If $k>0$, a forest of maximum degree two with this property is a single path. All $k$ pairs are interior because both ends of the order are occupied by singletons. The exchange argument within the path leaves room for only one path vertex at a time. When $k=0$ designate any one available vertex as the path. There are $K-1$ vertices outside it.

Put $b'=2w_5\le w_4$. In doubled units assign price $2w_3$ to each singleton, $b'$ to each pair and an additional $2(w_4-b')$ to each pair entirely outside the path. Keep the original prices for subset sizes at least three. An empty or singleton side covers its member by singleton charges. A two plus two split uses at least one outside pair, and a two plus larger split pays at least $2w_5$. If both sides have size at least three, the original higher prices already cover the member. At each end of the large members we can deduct two singleton charges when there are at least two large members, since at least three are available and one suffices. Thus an independent upper bound for $x-kZ$ is

$$(2K-4)w_3 + b'D_2 +2(w_4-b')\binom{K-1}{2}+\sum_{i\ge3}t_iD_i.$$

This also covers a single large member since $K\ge4$. Use the smaller of the available bounds.

**Second link on a path.** Under the same enlargement assumptions with $g=2$, $s_0=1$ at depths 62 through 65, take $1\le c\le19$. Here we allow any $K$. All isolates lie in the enlarged partner set of size at most $k+1$. For $k>0$ the path uses all $k+1$ vertices of that set. Thus any large member containing a given isolate uses no other path vertex. Even if the isolate is unavailable the bound remains valid, as its contribution is then zero. Removing that isolate leaves at most $n-k-1$ available vertices. For $k=0$ simply remove the isolate itself. The inherited order therefore gives

$$B_*\le 6c\max\big(\texttt{ordered}(p+2,n-k-1,0)\big).$$

The program tests the slot condition before limiting it by $c$. This matters when there is only one isolate.

### Additional compensation bound at depths 62 through 65

Use $1\le L=\min(c,s_0)\le8$ in the full calculation and $K\ge3$. Here we bound $20B_*$ directly. A child member of size $s\ge3$ containing $r$ isolates needs at most $120(r/s)w_s$. Use the first and last charges among large members, with singleton slots as before. The number of possible isolate pairs per direction is at most

$$I=\binom L2+(c-L)(L-1).$$

Indeed the presence intervals overlap at most $L$ at once. In order of starts, interval $i$ meets at most $\min(i-1,L-1)$ earlier intervals. More generally at most

$$J=\min(D_2,c(K-1)+Lh)$$

possible pairs meet at least one isolate. As in the one-isolate argument, use all $h'\ge h$ interior exchanges. At most $L$ isolates are present at any time by the partner pool bound. Each isolate present initially or entering later accounts for at most $n-h'-1$ pairs, and each entering nonisolate creates at most $L$ more. Substituting $h$ for $h'$ increases the estimate since $L\le c$. The original $D_i=\binom Ki+h\binom{K-1}{i-1}$ for $i\ge2$ still bound all possible subsets, as additional exchanges only remove possibilities.

Charge each singleton $S=40w_3-60w_4$ and each pair $b=24\min(5,L)w_5$. Raise the pair price to $30w_4$ when the pair meets an isolate and add another $40w_3$ when both are isolates. The verifier checks $S\ge120w_4$ and $30w_4\ge b$.

* A triple earns at least one singleton charge and all three pair charges. For $r=1$ at least two pair prices are raised. For $r=2$ one pair earns the extra $40w_3$, and for $r=3$ all three do. This covers $40rw_3$.
* For $s\ge4$ a singleton or empty side supplies at least $S$, enough by monotonicity of the weights. Two sides of size two collect at least $30w_4$ per isolate on their respective pairs. For $s\ge5$ a size-two side suffices by $r\le\min(s,L)$ and $s\ge5$.
* With both sides of size at least three, the ordinary prices for subset sizes at least three already pay $2w_s$. Multiplication by $20L$ covers $120(r/s)w_s$ since $s\ge6$.

At the first and last large members at least three singleton slot charges are available in the corresponding direction and only one is necessary. We can therefore remove four such charges in total when there are at least two large members. With only one member, $2K-4\ge2$ still supplies a singleton charge, and all its pairs can be charged in one direction. It follows that

$$20B_*\le (2K-4)S+80Iw_3+2(D_2 b+J(30w_4-b))+20L\sum_{i\ge3}t_iD_i.$$

The routine `higher` computes the last sum before multiplication. Round the resulting bound for $B_*$ up after division by 20.

### Separating triples from larger members in the compensation

When the slot limit after taking the minimum with $c$ is $1\le L\le3$, write $Y_3$ for the weight of child triples. Each can contain at most $L$ isolates, so it contributes at most $2L$ times its weight to $B_*$. Each larger member contributes at most $3L/2$ times its weight. Thus

$$B_*\le\frac{L}{2}(3Y+Y_3)\le\frac{L}{2}\left(3Y+\max(1,2K-4)w_3\right).$$

The second inequality uses the triple count from the second-link argument, which depends only on the $K$ slots and the order. It applies even when the second-link price calculation is skipped. Round up and minimize with the other estimates.

### Combining the transfer estimates

For this paragraph let $x=kZ+Y$ denote the actual child weight. Write $A_0=32\alpha_p[g>0]$ and $B_0=32\alpha_{p-1}[j>0]$ for the outgoing and incoming numerators. The required score before rounding, multiplied by 192, is

$$6(32-B_0)(kZ+Y)+A_0 B_*.$$

Each upper bound on $B_*$ is nondecreasing in $Y$. Use the smallest available, including the separate isolate link estimate for $1\le c\le12$. Let $H$ denote this bound evaluated at the upper estimate for $Y$. If $B_0\le32$, simply insert both upper estimates and take the ceiling after dividing by 192.

At depths 63 and 64 the ranked calculation can have $B_0>32$. Put $u=\min(3,c,s_0)$. When $u=0$, $B_*=0$ and the part beyond pairs is nonpositive. Otherwise $B_*\le2uY$, so

$$A_0B_*-6(B_0-32)Y\le\left(A_0-3(B_0-32)/u\right)B_*\le\max(0,A_0-3(B_0-32)/u)H.$$

Round up this last bound and divide by 192 with another upward rounding. This drops the nonpositive contribution from $kZ$. We can recover part of that contribution after summation.

### Charging triples meeting a forbidden endpoint

At depth 63 or 64 with incoming numerator $b_0>32$, let $J_+$ consist of the vertices with $j>0$. Its size is at least $f$ since the forbidden graph has maximum degree two here. In the full calculation use $u=f$ at both depths. The cheaper calculation omits this deduction.

At a nonisolate $v$ with $j=0$, its $k$ child pairs form a forest. The edges avoiding $J_+$ use at most $m-1-u$ vertices, so they number at most $m-2-u$ (positive at the rates in question). Every other edge corresponds to a triple meeting $J_+$. Counting over such $v$ uses each triple meeting $J_+$ at most twice. Hence

$$\sum_{v:g_v>0,\ j_v=0}\max(0,k_v-m+2+u)\le 2\sum_{v\in J_+} k_v.$$

Here $k_v$ counts triples even for isolates. At all vertices of $J_+$ we have dropped the negative pair term, including at isolates where the relaxed incoming rate in `adjmax` gives a nonnegative score. Thus `by_degree` may subtract

$$\left\lfloor\max(0,k-m+2+u)Z(b_0-32)/64\right\rfloor$$

at each nonisolate with $j=0$. This estimate concerns the pair contribution in each child, independently of any estimates on larger child members.

### Paying for five-element members across several links

Use the following refinement only in the full calculation at depth 63 with $f\le21$, $e>37$ and $c\le14$. Call nonisolates with $j=0$ active in this argument. All other nonisolates are called discounted. If there are any discounted vertices, the incoming numerator is 64. The outgoing numerator is at most 32. We keep the preceding treatment of child pairs. At active vertices we retain the compensation estimate already derived, using the original ordered upper bound for $Y$ there. We replace only the ordinary weight beyond pairs. At discounted vertices we set the whole score beyond pairs to zero, reserving the following slack.

In a discounted vertex link a large member of size $s$ contributes at most $(-1+r/s)w_s$ including compensation, where $r$ counts its parent isolates. This is nonpositive. For a parent five-set containing $l$ nonisolates, the child size is four and $r=5-l$. Each discounted vertex of this five-set therefore saves at least $(l-1)w_4/4$. We use that saving only for this member.

#### Relative orientations

In each nonisolate link use the order from the single positive direction. For two such vertices the orders on the common link agree up to reversal. Indeed all differences have positive quadratic form. On the sum-zero subspace with both coordinates zero there is at most one positive direction. When there is a difference, the positive cone there has two connected components, even in the presence of null directions. Each component is contained in a single component for either larger subspace. Negation interchanges components. The relative orientation is therefore fixed for every pair of distinct points in the common link. When there is no comparison, choose an arbitrary relative sign.

Fix a parent five-set $S$. For any three-subset $T$ of $S$ meeting the nonisolates, orient its link by its least numbered nonisolate. Record whether $S$ occurs first or last there, counting both if alone. Each such event gives the corresponding first or last pair occurrence in **every** nonisolate link based in $T$, by removing that link vertex and reversing if necessary. These pairs are in large members. For three nonisolates a negative product of the three relative signs forces both events, since another point containing $T$ would give a consistent comparison around the triangle.

In doubled units, at each active link charge

* $P=2w_3-\lfloor12w_4/7\rfloor$ for a first or last singleton slot,
* $(4+3d)w_4/7$ for a first or last pair, where $d$ is the number of isolates in the pair,
* the ordinary prices $t_i$ for $i\ge3$.

Use first and last among large members in the link, with the same slot convention as before. No event is charged twice in one direction in a given link. In particular, when several vertices force the same oriented occurrence at $T$, take its union once and pay the prices in the incident active links. All members containing $T$ occur in each of these links. Any first or last event forced by a separating side is a genuine endpoint in the common link, even if smaller members are retained.

An active child triple has a singleton charge and three pair charges, covering $2w_3$. For size at least five, a side of size at most one earns at least $P$, a side of size two earns at least $4w_4/7\ge2w_5$, and with both sides larger the higher prices suffice. Empty sides can use all singleton occurrences in their direction. These comparisons follow from the weight formula and $w_s$ decreasing. For a parent five-set if any active child has a side of size at most one, one singleton charge covers all active children of that member, as $P\ge10w_4$.

It remains to check size four in the child when all active splits are balanced. Number the five vertices with the $b$ active ones first, then the other $l-b$ nonisolates, then the isolates. Reversing an order interchanges its sides, so normalize the comparisons with vertex zero to be positive. In `endpoints` enumerate all signs on the remaining nonisolate pairs. Ten bits represent the triples, in lexicographic order. The lower half of the twenty-bit mask records first events and the upper half last events. Initialize with both events at each triangle of inconsistent signs.

For every nonisolate $i$, a balanced split into two pairs forces the first event on one pair together with $i$ and the last event on the other together with $i$. Reverse each bit according to the relative sign with the least nonisolate of that triple. The six choices enumerate ordered splits. At a discounted vertex also allow a singleton side. It forces all three pairs meeting that singleton in the same direction before reorientation. Allow either direction. An empty side forces at least these events too. Take bitwise unions successively over vertices, retaining all distinct masks. No choices need be imposed at isolates.

For one event at a triple containing $x$ active vertices and $y$ nonisolates, the sum of its incident prices in units of $w_4/21$ is $x(12+9(3-y))$. For each $1\le b\le l\le5$ and each sign pattern, the program checks the minimum sum $L_*$ on the resulting masks satisfies

$$4L_*+42(l-b)(l-1)\ge168b.$$

Dividing by four and using the doubled slack of the discounted vertices proves coverage of $2bw_4$. The case $b=0$ needs no check.

#### Capacity of the simultaneous charges

At an active link use $n,h,K$ as before with $j=0$. If $K<3$ there is no large child. Otherwise there are $K$ singleton slots per direction. The first and last large members can each save two singleton charges in their respective direction, since at least three are available and one suffices. This can also be done when there is just one large member by using the two directions separately. Any one singleton chosen for such an end covers that link's triple or the entire five-set as needed, since the other available pair charges for a triple are retained. For a single large triple the program allows the full weight $w_3$ directly.

For pairs use $D_2=\binom K2+h(K-1)$ per direction. With leaf flag at most four, remove at least

$$L_0=\max(0,m-c-a/2-2g-2h)$$

forbidden pairs by the participation argument. When $g=2$ and the rank-specific allowance $s_0\le8$ is used, we may replace $2h$ by $\min(2h,\max(0,k+s_0-c))$ there by enlargement. With flag six set $L_0=0$. Here there is no separate exchange saving, so this works already at $K=3$.

The total number of isolate incidences on possible pairs in a direction is bounded by $I=c(K-1)+hL-(c-L)$, using the sum of the $n_v$ proved in the second-link estimate. A pair of isolates contributes twice. Here $L$ is the allowed isolate count, or $c$ in the loose estimate. Without leaves at degree two when the rank-specific $s_0\le c$, also take the minimum with $c(K-1)+h(L-1)$ as above. Thus the active link can be assigned the following ordinary weight beyond pairs, after canceling the factor of two,

$$\max\left(w_3,(K-2)P+\left\lceil\frac{(4(D_2-L_0)+3I)w_4}{7}\right\rceil+\sum_{i\ge3}t_iD_i\right).$$

This accounting is valid in the sum. Each active link can independently use its loose or rank-specific capacity for the same charges. At a fixed degree count we compare the resulting sum with the separate coarse estimate only after summation.

### Maximizing over ranks

For each $R$ let $P_g(R)$ bound the maximum of $R_{gj}(k,R)+wj$ over allowed $j,k$ with $k\le R$, where the scores include the adjustments just described. For fixed $g,j$, `by_degree` computes `loose[k]` using slot argument 9 before limiting by the isolate count. Nine is a marker for using only the isolate count. In particular, when the count is greater than eight, estimates requiring a small slot bound are skipped. The basic fraction already allows full compensation.

Take prefix maxima of loose scores, floored at zero. Without an outgoing transfer these suffice. With a transfer use $D=9$ if the isolate limit is between 6 and 69 inclusive and $D=6$ otherwise. For $R+3-g-k\ge D$ retain the loose bound. For smaller allowances evaluate the rank-specific estimate too and take the minimum. Thus the prefix through $k=R+3-g-D$ is available immediately. Starting at $k=\max(0,R+4-g-D)$ only indices up to $R$ in the row need individual consideration. Skip a term if its loose bound is already covered. Processing $R$ in descending order preserves the shorter prefixes. Finally `ranked` maximizes over $j$ after adding $wj$.

At depths 62 through 65 with no leaves only degree-two scores enter. The unused degree-one array may be zero. For $j>0$ the zero floor also suffices in the joint calculation and when the incoming numerator is at least 32 and $c=0$. More generally the score for $j>0$ is nonpositive if $B_0>32$ and $A_0\le B_0-32$, by the bound on $A_0B_*-6(B_0-32)Y$ above. The score grid caches values at $j=0$ before the separate triple deduction, so it needs only the outgoing rate. For a lower bound $u$ on the forbidden endpoints, the deduction vanishes through $k=m-2-u$. Since the rank $R$ only considers $k\le R$, the prefix through $R=m-2-u$ can be copied from the calculation without that deduction.

Finally use

$$V_g(r)=\max_{r\le R\le m+2}\{P_g(R)-t(R-r)\}.$$

A backward sweep in `ranked` takes the maximum of $P_g(r)$ and $V_g(r+1)-t$ where the latter exists. For the actual vertex this bounds its required contribution plus $wj$ minus $td'$. The sum of these exceptional incidence counts $d'$ is at most $A_1a+4D$ by the same endpoint count above, including exceptions at vertices whose total triple count is already within their cap.

With no leaves, `cycle_charge` maximizes $\sum_v V_2(r_v)$ by a short recurrence for each $h$. First use the formal baseline $n_l=l+1$ at every rank, even where the last rank must saturate. The negative cap is then $m-3-l$ and the nonnegative cap at rank $u$ is $\max(0,c-1+\min(h,\max(0,u-2)))$. A saturation at $l$ raises the negative cap by one. It changes the count $|\{l:n_l<u\}|$ only for $u=l+1$, if that rank exists, giving new cap $\max(0,c-1+l)$. Thus the two changes in $V_2$ give an additive gain $g_l$, with no overlap between different indices.

Let $A_l$ be the best total gain through rank $l$, starting with $A_{-1}=A_0=0$. Skipping $l$ gives $A_{l-1}$, while taking it gives $A_{l-2}+g_l$ because consecutive saturations are forbidden. Exclude the second option at $1$ and $P-1$ and the first option at $l=P$. The variables `prev,curr` store consecutive optima. Maximizing the baseline plus the final gain over $h$ covers all cycle cases.

Only $h=\lfloor e/2\rfloor-1,\lfloor e/2\rfloor$ are needed in this cycle calculation. To extend a shorter list to length $l=h+1\le\lfloor e/2\rfloor-1$, keep the previous saturations and append an unsaturated rank. The new $P=e-l$ is at least $l+2$, so no previous saturation becomes forbidden. The first $P$ nonnegative caps cannot fall. The discarded last cap was at most $\max(0,c+l-2)$ and the new negative cap $m-3-l$ is at least this large. Monotonicity of the scores proves dominance.

With leaves, `leaf_caps` uses only the largest $h$ satisfying $\min(2P,P+b)\ge e$ and either $h=0$ or $n_h\le P$, where $P=a+b-h$. Both tests become harder as $h$ increases. To see why this suffices, allow the $a$ leaves to occupy any ranks across the two lists. Increase the formal number of negatives from $k-1$ to $k$ and write $P=a+b-k$ for the new number of nonnegatives. The old negative caps stay fixed because their formula is $\max(0,m-2-n_l)$. The first $P$ nonnegative caps cannot decrease since their counts of eligible negatives can only rise. The discarded last nonnegative has cap at most $\max(0,c+k-2)$. The new negative has cap

$$\max(0,m-2-n_k)\ge\max(0,m-2-P)=\max(0,c+k-2).$$

Assign the discarded rank's degree to the new rank. The code checks that both arrays $V_1,V_2$ are nondecreasing, so this change cannot lower the sum. Repeating proves the reduction without assuming the final sign pattern is realizable. For the resulting combined list, sum $V_2$ and add the $a$ largest differences $V_1(r)-V_2(r)$, even if some are negative. This maximizes over assignments of exactly $a$ leaves. Denote the nonisolate bound in either case by $H$.

### A second estimate for two leaves

For $a=2$ the $e+1$ nonisolates form one path and possibly some cycles. We take the smaller of the previous estimate and the following one from `path_charge`. The first $l$ negatives have at least $2l-2$ incident edges and therefore at least $l-1$ distinct neighbors. If there are exactly $l-1$, both leaves must be in this prefix and both degrees of every neighbor are used. Call this a saturation. It is impossible at $l=1$ and cannot happen twice consecutively, since the next negative needs two fresh neighbors.

Use $n_l=l$ except at saturations, where $n_l=l-1$. First give every rank the degree-two score. Before saturation gains the negative cap is $m-2-l$ and the nonnegative cap at rank $u$ is $\max(0,c-1+\min(h,u-1))$. A saturation at $l\ge2$ raises the former by one and, if $l\le P$, raises the nonnegative cap at rank $l$ by one. There is no overlap among the changed ranks. The same recurrence for nonconsecutive gains applies, allowing the final saturation to be optional even if forced. The correction for the two leaves is at most $2\max_r(V_1(r)-V_2(r))$, independent of the pattern.

Since $h-1\le P=e+1-h$, we have $h\le\lfloor(e+2)/2\rfloor$. It suffices to start the loop at $\lfloor(e+1)/2\rfloor$. When extending a shorter list to length $l\le\lfloor(e+1)/2\rfloor$, take the new rank unsaturated. The old negative scores stay fixed and the surviving nonnegative caps cannot decrease. The new negative cap $m-2-l$ is at least the discarded cap $\max(0,c+l-2)$ because $e+1\ge2l$. This proves the reduction for this second estimate.

### Saturation with several leaves

At depths 62 through 65 for $2\le a\le e/2$, use the following estimate in place of the preceding leaf calculations. Put $P=e+a/2-h$. Use the baseline neighbor bound

$$n_l=\max(\lceil l/2\rceil,l-a/2).$$

The first term uses the minimum degree one, and the second counts at least $2l-a$ incidences. For $l\ge a$, attaining $l-a/2$ requires every leaf in the negative prefix and exhausts both degrees of each neighbor. Thus the next negative needs two fresh neighbors. Such saturations cannot be consecutive. At each nonsaturation for $l\ge a$ we can increase the baseline by one. These increases preserve monotonicity of the neighbor bounds and affect disjoint ranks. Each lowers the corresponding negative cap by one and also lowers the nonnegative cap of rank $l-a/2+1$ by one if that rank exists, subject to truncation at zero.

First maximize the baseline sum by the unrestricted assignment of $a$ leaves as in `part`. For each affected cap $r$, deduct at least

$$\min_{g=1,2}\left(V_g(r)-V_g(\max(0,r-1))\right)$$

if the prefix does not saturate. Write $d_l$ for the sum of these losses at index $l$. The routine `many_leaves` calculates the minimum loss consistent with no two consecutive saturations. Start both variables at zero. For $l=a,\ldots,h$, simultaneously replace

$$(\mathrm{paid},\mathrm{best})\gets(\mathrm{best}+d_l,\min(\mathrm{best}+d_l,\mathrm{paid})).$$

The first value requires a nonsaturation at the last index, while the second allows either ending. Subtract the final second value from the baseline. This is safe for every assignment of degrees.

The condition $h-a/2\le P$ implies $h\le h_* =\lfloor(e+a)/2\rfloor$. It suffices to try $h_*$ and $h_*-1$. Extend any shorter list by one negative at a time through $h_*-1$, keeping its old changes and choosing a nonsaturation at each new index $l\ge a$. The new neighbor bound fits in $P=e+a/2-l$ since $l-a/2+1\le P$ there. Below $a$ the baseline also fits by $a\le e/2$. As above, the surviving nonnegative caps cannot fall and the new negative cap dominates the discarded nonnegative cap. This extension is on the actual lists of caps before applying the relaxed degree assignment and loss calculation.

### Summing over vertices

An isolate with $j>0$ has an ordered link by inheritance. An isolate with positive diagonal also has an ordered link, even when $j=0$. For these use the unranked ordered score plus $4t$ to cover possible exceptions. All other isolates have $j=0$ and can use the unrestricted score. Thus a common isolate bound is

$$I=\max\left(\mathrm{free},\max_{0\le j\le J}\left(4t+wj+\max_k R_{0j}(k)\right)\right).$$

On summing, the forbidden degrees contributed $2fw$. The subtractions at nonisolates are at most $t(A_1a+4D)$, and the $D$ positive-diagonal isolates already supplied $4tD$. Hence the bound beyond pairs is

$$H+A_1at+cI-2fw.$$

For each degree count take the smaller of this bound and the coarse bound. Add the pair weight, maximize over degree counts and include the ordered case with at most one positive eigenvalue. The initial running maximum in `sharp` includes the best bound already obtained for earlier pair counts in `general`. Including this value cannot change the final maximum. The routine `sharp` can skip a degree count if the sum of pair weight and $a\max_j B_{1j}+b\max_j B_{2j}+c\max_j B_{0j}$ is already covered by its running maximum. This coarse bound allows every vertex its best forbidden degree independently.

Finally `general` takes the smaller of the original degree bound and this refinement for each eligible pair count, then the maximum over pair counts. It skips the refinement when the original bound is already covered by an earlier count. All calls to child links increase depth, and the same-depth ordered case uses only the separate ordered recursion.

### Replay of the numerical choices

`FLOORS` gives starting values for running maxima at depths 61 through 67. For entry $v$ the starting value is $\lfloor v\,m!\binom{130}{65}/10^{11}\rfloor$, with zero used when absent. Any such initialization only increases a maximum. Every pair count is still checked or bounded by an already covered value.

For reproducibility `PLAN` stores the choices of prices from a preliminary search. Each token is a signed integer and a positive repetition count separated by a comma. `sharp` consumes one integer $z$ for each degree count not already covered by its coarse estimate. Take $i=|z|-1$ and use the cheaper calculation if $z>0$, the full calculation otherwise. The cheaper calculation uses the loose isolate universe and skips simultaneous pricing. Each choice independently supplies an upper estimate. No step depends on optimality of these choices. The verifier recomputes all the scores and checks exhaustion of the sequence.

In `rate` the successive base-100 digits from the right specify a variable outgoing numerator, a variable incoming numerator and the lower bound on forbidden endpoints for the triple deduction. Fixed rates use `TRANSFER`. In the full calculation at depth 63 the code adds 10 to `width` to disable the joint estimate outside $f\le21,e>37$, encoding the same instruction by adding 100 to small isolate limits for caching. It removes these markers before counting vertices. The program fills retained layers from depth 67 down through 61. Missing states are computed recursively and retained. Temporary arrays may be discarded between calls.

## Root calculation

A full-support maximum is unique by strict concavity. Otherwise remove the $b$ singleton members and their vertices. All other members avoid those vertices by incomparability. Use `general(0)` for $b=0$ and the maximum entry of `ordered(0,130-b,b)` with the retained witnesses for $b=1,2$. Divide by $130!$, round down and add $b$.

| Singletons | Bound including singletons |
| --- | ---: |
| 0 | 4,536,864,978,920,926,205,647,756,327,013,648,358 |
| 1 | 1,890,016,908,457,089,532,576,225,485,449,259,681 |
| 2 | 1,076,309,185,972,395,033,938,230,000,602,870,183 |

Before rounding, the first case gives $567108122365115775705969540876706044790024287/125000000$. The verifier checks this identity by cross multiplication and checks all three integer bounds. For their maximum $H$ it checks $125H<6\binom{130}{65}$.

## Credits

The order-126 proof and program [#1103](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1103) supplied the starting point for the tree test, grouped solves and ordered-family argument. We use the 45-strategy game of #980, the 57-strategy parameters of [order 127 #1104](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1104) and the full grid of #53. The upper proof and code adapt [order 124 #1101](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1101), shifting its depths by three and recomputing the degree prices, initial bounds and all root cases. The balanced partition shortcut also appears in the parallel order-129 work #1105. We credit order 125 #1102, the order-123 block calculations #1100, the five-set pricing of #1099, order 122 #1098, the asymptotic work #1097 and order 120 #1092. The finite link and grid calculations also build on #1086, #1080, #1072 and #1066.


Related finite calculations include orders 118 (#1096), 119 (#1095), 113 (#1089), 115 (#1090) and 116 (#1091). We also credit the grid of #998, the block and verification methods of the order-109 certificate (#1065), and the upper proof and code of the order-110 certificate (#1064). The path restriction for the second link also draws on #1050, the order-109 proof and the parallel order-113 calculation. The order-105 and order-107 certificates (#1058 and #1062) developed the grouped solves and second-link estimates. We also credit #1060, #1055, #1063, #1061, #1059, #1056, #1054, #1053, #1052, #1049, #1048, #1046, #1044, #1043, #1042, #1041, #1038, #1037, #1036, #1035, #1034, #1033 and the earlier `max-number-of-ess` contributions below.

The proof and program adapt the order-83 certificate [#1030](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1030), including its mass split, mask-dependent checks, grouped solves, ordered-family exchanges, forest bounds and transfer calculation. Related row and column calculations include #963, #993 and #1024. Related constructions include #983, #994 and #1019. Earlier upper calculations include #1018 and #1023. Nearby finite results include #1016, #1017, #1020, #1021, #1025, #1026, #1027, #1028 and #1029.

The upper argument builds on the order-69 proof and verifier [#1013](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1013). Related finite results include order 68 [#1012](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1012), order 67 [#1011](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1011) and order 66 [#1010](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1010). The upper calculation adapts the order-67 proof and code for the three transfers and the slot argument. Related calculations include order 65 [#1008](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1008), order 64 [#1007](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1007), order 63 [#1006](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1006) and the order-61 proof and verifier [#1002](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1002). Related finite certificates include order 62 [#1005](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1005), order 60 [#1001](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1001), order 59 [#1000](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1000), order 58 [#999](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/999), order 57 [#998](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/998) and order 56 [#995](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/995).

The proof and verifier also draw on the order-53 certificate [#990](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/990), the order-51 work [#988](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/988) and the order-50 certificate [#986](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/986). The two-link adjustment builds on order 54 [#993](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/993) and order 55 [#994](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/994). See also the order-52 certificate [#987](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/987). The order-49 certificate [#985](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/985) uses five rows and payoff adjustments. Earlier finite certificates include order 47 [#982](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/982) and order 46 [#981](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/981).

The grid construction follows [jaykobdetar #53](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/53). The margin estimate, tree classification, face checks and ordered exchange use [#957](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/957). The separation, subset prices and joint degree method build on [#958](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/958) and [#960](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/960). The incomplete grids use [#962](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/962) and [#964](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/964). The sign restriction comes from [#963](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/963), the first and last large member calculation from [#967](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/967) and the degree split from [#968](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/968).

The proof and verifier adapt the order 38 certificate [#970](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/970), the row reward and exchange savings of [#969](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/969), and the cycle profiles of [#972](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/972). The order-40 proof and verifier [#973](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/973) are a basis of the upper bound, including inherited orders, accumulated forbidden edges and leaf assignments by rank. Order 41 is treated in [#974](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/974). The order-42 certificate is [#975](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/975). The order-44 proof and verifier appear in [#978](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/978). Neighboring orders 43 and 45 appear in [#977](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/977) and [#980](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/980).

The proof builds on the grid and joint degree work in [#954](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/954) and [#953](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/953), the singleton forest argument in [#919](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/919), and the earlier link bounds in [#914](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/914). The finite series includes #879 for geometric exclusions, #881 for forbidden pairs, #883 for surviving edges, #888 for degree allocation and refinements in #889, #891, #893, #896, #899, #903, #905, #907, #909 and #911. Other finite constructions include #183, #272, #684 and #932. Related growth work includes [#996](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/996), #350, #380, #420, #445, #462, #483, #572, #592, #605, #613, #627, #637, #693, #736 and [#952](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/952).

## Replay and cross-checks

Run `python -I run.py` under Python 3.12. All computations use standard-library integers. The script needs no input files and prints

    {"interval": ["62432670497254934446080", "4536864978920926205647756327013648358"]}

A separate enumeration assigned labeled split columns directly, counted singleton completions by recursion on quotas, computed the flows by cutting tree edges and rooted potentials at row four. It reproduced all three counts and every row of the gap table. Solving on all 23 active cells of the middle block agreed with the grouped solve on all 125 representatives.

A slower upper replay tested all separating side sizes, expanded the cycle and two-leaf recurrences to all negative counts and scanned pair indices and rank extensions directly. It reproduced the unrounded identity and all three root cases.

In the offline image `lts-biology-run:ba0c7bb96b07` with Python 3.12.16, one CPU and only `run.py` mounted, the isolated command took 8.00 seconds including launch. All 83 bytes of stdout matched `claim.json`. Both `-O` and `-OO` exited with status 1 and empty stdout. A separate instrumented run used 0.56 CPU seconds and 18,084 KiB peak RSS through the lower calculation, and 6.17 CPU seconds and 105,164 KiB peak RSS overall.
