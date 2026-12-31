# Finite ESS bounds for 127 strategies

For the [maximum ESS problem](https://lefttosolve.com/biology/p/max-number-of-ess), let $U_{127}$ be the largest number of evolutionarily stable strategies for a rational symmetric payoff matrix of order 127. We prove

$$18{,}459{,}680{,}221{,}669{,}142{,}937{,}600\le U_{127}\le 586{,}546{,}755{,}706{,}081{,}258{,}011{,}579{,}707{,}116{,}090{,}440.$$

One explicit integer matrix attains the lower endpoint. It has three blocks of orders 42, 57 and 28. The 57-strategy block has 10,167,803,988 ESSs on 10,631,621,696 candidate supports. Its column types allow different payoffs even for identical sets of retained rows. The verifier checks that the product count raised to the 24th power exceeds $15120^{127}$.

The upper bound is **95.102140 percent below** the Sperner bound $\binom{127}{63}=11{,}975{,}573{,}020{,}964{,}041{,}433{,}067{,}793{,}888{,}190{,}275{,}875$, rounded to six decimal places. It applies to all real symmetric matrices, including games with inactive payoff ties. We restrict triple incidences at depths 58 through 65, transfer weight between orders of linking at depths 59 through 63 and share occurrence counts among links at depths 60 through 62. The optimum remains open.

For symmetric payoffs, evolutionary stability is equivalent to strict local maximality. For a feasible unit direction $v$ from $x$, the payoff change at distance $t$ is $2t v^TAx+t^2v^TAv$. The ESS comparison with mutants on this ray requires $v^TAx\le0$ and, in case of equality, $v^TAv<0$. These conditions are necessary for a strict maximum. They suffice uniformly in $v$ because the feasible unit directions form a compact set, defined on the sphere by zero coordinate sum and nonnegative entries off the support. Near directions of equality the quadratic coefficient stays negative. On the compact remainder the linear coefficient is strictly negative and bounded away from zero, and the quadratic coefficient is bounded above.

## The matrix and the mass split

Set $A=\operatorname{diag}(A_1,A_2,A_3)$ in the order given above, with zero cross entries. Each block has negative value everywhere on its simplex. For the middle block this follows from the entrywise check. For either four-row block below the squared row and column margins sum to at least $1/4+1/w$ by Cauchy-Schwarz. The positive terms total at most $1+2M_4/w$, less than $M_4(1/4+1/w)$ for both widths.

Suppose the normalized distribution in block $i$ has value $-a_i<0$. For block masses $t_i$ let $b=(\sum_i 1/a_i)^{-1}$. Then

$$-\sum_i a_i t_i^2=-b-\sum_i a_i(t_i-b/a_i)^2.$$

Even if some blocks are absent, we may fix arbitrary distributions in them and move the masses toward this unique interior optimum. Hence a local maximum uses all blocks with the indicated masses. Varying one normalized distribution at a time shows that a strict maximum requires strict maxima in all three blocks. Conversely near this split the three normalized distributions vary continuously. Changing any of them strictly decreases the value at fixed positive masses, and with them fixed the mass optimum is strict. This proves a bijection between triples of strict block maxima and strict maxima of $A$.

## The four-row blocks

Use rows $0,1,2,3$ and columns $0,\ldots,w-1$, keeping cell $(i,c)$ when bit $2^i$ is set in the column mask. Order the cells by $4c+i$.

| Block | Width $w$ | Masks in order | Singleton quotas $q$ |
| --- | ---: | --- | --- |
| 1 | 14 | five 14s, three 13s, three 11s, three 7s | $(2,3,3,3)$ |
| 3 | 7 | seven 15s | $(1,1,1,1)$ |

With $M_4=14{,}000{,}000$ and $a_i=(q_i-\min q)M_4/w$, the entries are

$$[(i,c)=(j,b)]-M_4([i=j]+[c=b])+a_i+a_j.$$

Denote row and column margins by $r,s$ and set $T_i=(4q_i+3)/(4w)$ and $D_c=1/w$. Up to a constant the objective is

$$\|x\|^2-M_4(\|r-T\|^2+\|s-D\|^2).$$

### Exhaustion by trees

For block 3 the uniform distribution has the prescribed margins. For block 1 use units of $1/1008$. Give each of the five columns of mask 14 masses $(0,24,24,24)$. In each other column give row zero 22 and each of the other two retained rows 25. Every column sums to 72 and the row sums are $(198,270,270,270)$, as required.

At a local maximum the derivative toward this comparison distribution $y$ is nonpositive, so

$$M_4(\|r-T\|^2+\|s-D\|^2)\le\|x\|^2-x^Ty\le1.$$

Each margin is positive and within $1/2000$ of its target. In the bipartite graph of positive cells a cycle permits a two-sided alternating motion with fixed margins and strictly positive quadratic coefficient, which is impossible. In any connected component with rows $I$ and $b$ columns the two sides have equal total mass. Thus

$$\left|\sum_{i\in I}T_i-b/w\right|\le(w+4)/2000<1/(4w).$$

This multiple of $1/(4w)$ must vanish. Reducing the numerator modulo four shows $4\mid |I|$, forcing connectivity. The tree has $w+3$ edges and at least $w-3$ singleton columns. No row can have $q_i+1$ singletons since $(q_i+1)(1/w-1/2000)>T_i+1/2000$. The quotas sum to $w-3$, so all are attained and each remaining column has degree two. Contracting these three columns gives a tree on the rows.

### Testing and counting the four-row supports

The routine `four` enumerates all 16 connected triples of row pairs. Put the singleton labels in row order, followed by the three pair labels of the tree. On the complete $4w$-cell grid, assign them in this order to consecutive columns. For this support the exact face solve described below checks negative tangent curvature, positive masses, equal active payoffs and strict inequalities at every inactive cell. The verifier checks invariance of the full matrix under adjacent column swaps, which generate all permutations. Thus the tests hold for any compatible placement after permutation and then restriction, which only drops inactive inequalities. Every placement yields one strict local maximum, unique on its support by strict concavity.

The recursion `place` assigns the next label to each unused column containing it, returns one for a complete assignment, and sums over choices. The set of occupied columns determines the next index and available choices. It also recovers a compatible permutation for each tree. Dividing by $\prod_i q_i!$ forgets the artificial order among singleton labels of the same row. Every support determines its row tree and its labels at each column. For block 1 the counts per tree are 845,640 once, 1,250,460 six times, 1,485,720 three times and 1,618,020 six times. Their sum is 22,513,680. For block 3 all labels differ, giving $16\cdot7!=80{,}640$.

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

has unnormalized active payoff $-uvw$ throughout. Normalizing gives the optimal mass split. The code tests every combination of the 16 first-block representatives and the 125 middle-block representatives. It chooses the third index by adding the first two indices modulo 16. For these 2,000 representatives it computes the full matrix product by linearity, checking positivity on 50 coordinates, active equality and all 77 strict inactive inequalities.

For any combined support write a tangent vector by blocks as $p_i+\alpha_i x_i$, where $x_i$ are normalized block maxima, $p_i$ have zero sum and $\sum_i\alpha_i=0$. Stationarity cancels the cross terms, leaving $\sum_i(p_i^TA_i p_i-a_i\alpha_i^2)$, negative for every nonzero tangent vector. The mass split and counting argument covers every triple, since the supports are recovered by intersection with the three blocks. Thus the exact count is

$$22{,}513{,}680\cdot 10{,}167{,}803{,}988\cdot80{,}640=18{,}459{,}680{,}221{,}669{,}142{,}937{,}600.$$

## Geometry for the upper bound

Now $A$ is arbitrary and symmetric. Write $Q(v)=v^TAv$. On the support face of a strict local maximum the first derivative in every tangent direction is zero and $Q$ is negative definite on that tangent space. Otherwise there is a flat or upward curving line. Strict concavity on the face precludes any other local maximum there, even on its boundary. Thus supports are unique and incomparable. For distinct maxima $x,y$ we also have $Q(y-x)>0$, since a quadratic with strict local maxima at both ends of a segment must curve upward.

Use the complements of supports as members of an antichain. A link at $P$ keeps members containing $P$ and removes $P$ from each. The points are still strict maxima on the simplex with the coordinates of $P$ fixed to zero. Taking subfamilies is always allowed. Restricting the available vertices for missing sets does not require any more coordinates to be fixed to zero.

### Ordering and separation

Call a family ordered if the points can be ordered so every nonempty positive combination of forward displacements has positive $Q$. This property passes to subfamilies and links since the same displacements are used. A singleton member makes the family ordered. Indeed, if there is another point, $Q$ on the sum-zero space has a positive direction and is negative definite on the codimension-one subspace tangent to that singleton's facet. Completing the square gives coordinates $Q=s^2-\|u\|^2$. Use a common origin and order by $s$. For every forward difference $s>\|u\|$, a condition preserved by positive combinations. Families of size at most one need no comparison.

Fix an interior point $y$ in the order, with missing set $S$. Every other point $x$ has positive total mass on $S$ by incomparability. Restrict $x-y$ to $S$ and divide by that mass to get a probability vector. The convex hull of the earlier vectors is disjoint from that of the later vectors. Otherwise subtract the earlier convex combination of the full normalized displacements from the later one. The result has positive $Q$ by the order, yet vanishes on $S$ and is tangent at $y$.

Strictly separate the two compact convex hulls, for example by the perpendicular bisector of a shortest segment joining them. Since the vectors have sum one, absorb the threshold into the linear functional. It is positive on earlier vectors and negative on later ones. Partition $S$ into $B,C$ by putting positive coefficients in $B$, negative coefficients in $C$ and assigning zeros arbitrarily. Both parts are nonempty. No earlier member contains $B$ and no later member contains $C$. At the first point take $B$ empty, $C=S$, and at the last take the reverse, using incomparability.

In particular singletons must be endpoints. Every link has at most two singleton members, so linking at one vertex shows the graph of pair members has maximum degree two. An interior pair has one vertex entering, absent from all earlier members, and one leaving, absent from all later members. If there is a singleton, reverse the order if necessary to put it first. The earliest edge of a hypothetical cycle is interior because a singleton precedes it and the rest of the cycle follows it. The other cycle edge at its leaving vertex would then occur later, a contradiction. Thus the pair graph is a forest in that case.

## Counting by weight

Put $N=127$. At depth $p=|P|$ assign each residual member of size $s$ the integer weight

$$W(p,s)=\frac{N!\,s!}{(p+s)!},\qquad 1\le s<N-p.$$

Initially every member has weight $N!$. For $s\ge2$ the identity $sW(p+1,s-1)=W(p,s)$ counts its weight by summing over all its vertex links.

The tables count members of size at least two on $m$ available vertices. For a fixed pair count $e$ we bound their total weight. The ordered table returns all such bounds indexed by $e$, and the general table returns their maximum, using the reduced weights at depths 60 through 64 defined below. Only realizable cases need to be covered. For $m<2$ or $p\ge N-2$ the weight is zero. Otherwise we include $eW(p,2)$ directly. All recursive links increase $p$ and decrease $m$.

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

The last groups concern pairs that occur, disjoint from the unused pairs in the first two cases. Different groups count different first occurrences. This proves the claimed saving. Reversing the order saves as many last occurrences. Together the two savings reduce the bound in ordinary weight units by $\lceil h/2\rceil t_2$ with $t_2=0$ when absent. The final bound beyond pairs for $L\ge3$ is

$$\max\left(W(p,3),\ \sum_r D_rt_r-E-\lceil h/2\rceil t_2\right).$$

The routine `occurrences` caches this bound by depth, vertex count and exchange count. The ordered table also applies a vertex bound. At a vertex of pair degree $g$, the link of larger members avoids the $g$ neighbors. The incident pairs supply $g$ singleton witnesses. The order passes down even if $g=0$, so the score is the maximum entry of `ordered(p+1,m-1-g,g)`. Sum these scores by the degree calculation below, using the vertex bound outside $55\le p\le70$. Within that range we use the occurrence bound alone, which also supplies the prices for the joint calculation.

### Retaining forbidden edges across several links

The routine `general(p,f)` counts weight on all $m=N-p$ remaining vertices. Besides the graph $G$ of actual pairs, keep a simple graph $F$ of $f$ forbidden pairs. It has two properties.

1. No current member contains an edge of $F$.
2. The link at either endpoint of each edge of $F$ is ordered.

Initially $F$ is empty. We discard it outside depths 59 through 65, which only weakens the requirements. The graphs are disjoint, so $e=|G|\le\min(m,\binom m2-f)$. For $m=3$ only pairs can contribute. Otherwise, for each vertex $v$ let $g,j$ be its degrees in $G,F$, respectively. To bound the contribution from larger members take their link at $v$.

* If $g>0$, the incident pairs become singleton witnesses. If $g=0$ and $j>0$, the second property of $F$ supplies the order. In both cases the larger members in this link avoid all $g+j$ neighbors by incomparability or the first property. Use the maximum of `ordered(p+1,m-1-g-j,g)` after the adjustment below. No forbidden edges need to be passed to this ordered calculation.
* If $g=j=0$, use the general child bound, called `free` in the code. All edges of $G\cup F$ survive the link. The old prohibitions still hold and incomparability forbids every actual pair in a larger member. Each endpoint of an edge of $G$ had an ordered link because that link included a singleton. For an endpoint of an edge of $F$ we already had an ordered link. Linking there and at $v$ commutes, and an order passes to subfamilies and links. This proves the second property for the whole union.

At depths 58 through 63 pass just $G$ to the free child, using `general(p+1,e)`. At depth 64 pass $G\cup F$ using `general(p+1,e+f)`. Elsewhere discard the graph. The forbidden degrees are bounded by two from depths 59 through 64 and by four at depth 65. Intersect the bound with $f$ to obtain $J$ and use `width` equal to $J+1$.

### Transferring weight between two orders of linking

Use the following outgoing rates $\alpha_p(e,s)$ for a parent member of size $s\ge4$, in units of $1/32$. Unlisted rates are zero.

| Depth $p$ | Pair count $e$ | $32\alpha_p(e,4)$ | $32\alpha_p(e,s)$ for $s\ge5$ |
| --- | --- | ---: | ---: |
| 59 | all | 18 | 18 |
| 60 | all | 44 | 44 |
| 61 | 3 through 25 | 58 | 56 |
| 61 | 26 through 42 | 56 | 32 |
| 61 | otherwise | 32 | 32 |
| 62 | at least 59 | 21 | 21 |
| 62 | otherwise | 32 | 32 |
| 63 | all | 24 | 24 |

The target of `general(p,f)` counts pairs in full. For each member of size $s\ge3$, sum $W(p+1,s-1)$ over its vertices, multiplying by $1-\alpha_{p-1}(f,s+1)$ at every marked vertex, meaning one with $j>0$. This may give negative terms. The verifier checks divisibility by 32 of the weights used for discounts. The ordered table always counts ordinary weight.

Call a vertex free if $g=j=0$. At such vertices use the child target. A discount in that child for member $S$ requires linking first at a free $v\in S$ and then at $u\in S$ with $g_u>0$, since the new forbidden graph is $G$. It costs $\alpha_p(e,s)W(p+2,s-2)$. When linking first at $u$, pay this amount for each possible $v$. A full $\alpha_p(e,s)W(p+1,s-1)$ suffices by the weight identity. Triples incur no child discount. We will also bound the number of free choices directly.

For a nonfree vertex use the ordered child bound $x$ at pair index $k$, and write $Z=W(p+1,2)$. The unranked score $R_{gj}(k)$ in `adjmax` rounds up

$$(1-\beta[j>0])x+\alpha[g>0](x-kZ).$$

Here $\beta$ is the incoming rate capped at one and minimized over sizes, and $\alpha$ an upper bound on outgoing rates, using $59/32$ at depth 61 and one at depth 62. The score is nondecreasing in $x$. In particular, capping the incoming discount at one drops a nonpositive remainder before substituting the upper bound for $x$. The dictionary `TRANSFER` stores the baseline numerators before the indicated changes. At depth 63 the incoming rate uses $f$ to distinguish 21 and 32. At a free vertex with a known order we may also bound its child target by ordinary weight. If the entire family is ordered, its ordinary bound covers the current target. Summing the scores therefore gives a valid induction step. The ranked calculation below uses more of the actual rates.

### Allocating vertex degrees

Write $B_{gj}$ for `free` if $g=j=0$ and for $\max_k R_{gj}(k)$ otherwise in the general calculation. In the ordered calculation use the original child scores. The degree calculation applies both here and in the ordered recursion with $f=J=0$.

If $u$ vertices have actual degree two then the numbers of vertices of degrees zero, one and two are $m-2e+u$, $2e-2u$ and $u$. We have $\max(0,2e-m)\le u\le e$. A nonempty forest has at least two leaves, reducing the upper endpoint to $e-1$. The same reduction applies to any simple graph with one or two edges.

For integers $r,d$ with $d>0$ put $H_g=\max_j(dB_{gj}-rj)$ over the allowed range $0\le j\le J$. Since the forbidden degrees sum to $2f$, the weight beyond pairs is bounded by

$$\left\lfloor\frac{(m-2e)H_0+2eH_1+u(H_0-2H_1+H_2)+2fr}{d}\right\rfloor.$$

Take the larger endpoint value in $u$. For $f>0$ the function `allocation` tries the three slopes $(B_{gJ}-B_{g0})/J$ for $r/d$ and takes the smallest bound. When $f=0$, only $j=0$ is possible and no slope is needed. Each choice is valid separately. The ordered table uses $f=0$ and evaluates this expression for the whole row. With $(a,y,z)$ the three ordinary child maxima, its value including pairs is $ma+e(W(p,2)+2(y-a))+u(a-2y+z)$. The sign of the last coefficient selects the endpoint.

## A sign restriction on triples

The additional bound in `sharp` is used at depths 58 through 65 with $m=N-p$ and $e\ge3$. We work in the current simplex after linking, so a pair or triple means a residual missing set. Call vertices incident to the pair graph $G$ nonisolates. Only the counted members are needed here.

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

Put $Z=W(p+1,2)$. With no leaves take $t=Z$ and with leaves take $t=\lfloor9Z/10\rfloor$. For $f=0$ use $w=0$. Otherwise try $w=\lfloor iZ/20\rfloor$. For $v=32\beta>0$ use $i=5v,7v,\lfloor17v/2\rfloor,10v,13v,6v,4v,\lfloor11v/2\rfloor,\lfloor9v/2\rfloor$. When $v=0$ use $i=11$. At depth 62 with $3\le f\le25$ instead use 120 through 360 in steps of 16. Each price is valid separately.

### Limiting the compensation by exchanges

At a nonisolate $u$ with $g=1$ or $2$, write $r=r_u$, $k=k_u$, and let $d$ be the number of exceptional triples through it. The rank argument supplies a set of at most $r+1$ vertices containing every possible nonexceptional partner and **all isolates**. This holds even when the partner count is zero, since the cap was truncated at zero. In particular the set contains every free vertex. Keep the entire set for this argument, even if some isolates are unavailable in the child.

The $k-d$ nonexceptional triples yield pair members of that ordered link. The $g$ singleton witnesses occupy endpoints, so at least $k-d+g-2$ of these pairs are interior. Select all such interior pairs for exchanges. Each lies entirely in the partner set. Every child member of size at least three can contain at most

$$r+1-(k-d+g-2)=r+d+3-g-k$$

vertices from that set. Indeed, within the set omit the entering vertices initially and replace each leaving vertex by its entering vertex in order. The same argument as for the ordered table works with only these selected pairs. At every position the intersection with the partner set must fit the current slots. This also covers a negative lower bound on the number of exchanges.

Write $R=r+d$. We have $k\le R$ by the forest bound. For a parent member of size $s\ge4$ the fraction of its $s-1$ other vertices that are free is at most

$$\eta_g(R,k)=\min(3,c,R+3-g-k)/3.$$

Here $c=m-e-a/2$ counts all isolates, including all free vertices. Consequently in the adjusted score we may multiply the compensation term by $\eta_g(R,k)$ before taking the ceiling. This pays for all the free choices in the two-link calculation. Further estimates below bound the same term. We allow $R$ to stop at $m+2$. Since $k\le m-1-g$, at $R=m+2$ we have $R+3-g-k\ge6$ and only the global isolate count is used below. If this truncation is used, $R-r\le d$ still holds.

### Pricing sides by their numbers of isolates

Fix the ordered child at a nonisolate $u$ of the parent pair graph. Write $Y=x-kZ$ for its weight beyond pairs, first using actual weight for $x$. A child member $T$ of size $s\ge3$ with $r$ parent isolates requires compensation at most $\alpha_p(r/s)W(p+1,s)$. Indeed only free vertices can induce a discount in the opposite order, and a particular choice costs $\alpha_p W(p+2,s-1)$. Let $B_*$ be six times the weight to be compensated before multiplication by $\alpha_p$. The exchange bound gives $B_*\le 6\eta_g(R,k)Y$.

We can also count the compensation one isolate at a time. Put $m=N-p$. In the ordered link at $u$ there are at most $m-1-g-j$ available vertices. For a particular parent isolate $v$ still available, take just the members of size at least three containing $v$, then remove $v$. The resulting family is ordered by inheritance, has sizes at least two and uses at most $m-2-g-j$ vertices. Its ordinary weight is exactly the sum of $W(p+1,s)/s=W(p+2,s-1)$ over these members before removal. We may omit all singleton witnesses. An unavailable isolate contributes zero. Thus

$$B_*\le 6c\max\big(\texttt{ordered}(p+2,m-2-g-j,0)\big).$$

The two possible orders of linking need no extra multiplicity here. Each occurrence is indexed by the choice of $v$ and the child member that contains it.

### Counting isolate subsets during exchanges

At depths 60 through 63 with $c\le54$, let $L=\min(c,R+3-g-k)$. When $L=0$ no compensation is needed. We use the following calculation for $1\le L\le5$. When $6\le L\le c\le26$ we also use it, relaxing $L$ to $c$ and using only the price parameter $d=4$. In the exchange argument the partner set includes every isolate. Thus at most $L$ isolates are present in the current set at any step. Each isolate is present over at most one interval of steps, since it enters at most once, leaves at most once and cannot reenter after leaving.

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

At depths 61 through 63 use this estimate for $1\le c\le16$ when compensation is needed. In the child order at $u$, let $m'=N-p-1-g-j$, $h=\max(0,k+g-2)$ and $K=m'-h$. Exchange at all $h'\ge h$ interior pairs. Write $K'=m'-h'$. Assume there is a large child member, so $K'\ge3$. The current set always has at most $d$ isolates, where $d=L$ for $L<6$ and $d=c$ otherwise. Indeed including additional exchanges only excludes more vertices at any cut. Each selected entering vertex is excluded before its exchange and each leaving vertex after it.

For each available isolate $v$, let $n_v$ count the other vertices that are ever present together with $v$. Use zero for unavailable isolates. On arrival, including initial presence, an isolate sees $K'-1$ others. Each later exchange during which it remains present adds at most one. At any exchange at most $d$ isolates remain present, and at most $d-1$ if an isolate leaves. If $c'$ isolates are available then at least $c'-d$ leave before the end. Hence

$$\sum_v n_v\le c'(K'-2)+(h'+1)d\le c(K-2)+(h+1)d=:C_0.$$

The last inequality first increases $c'$ to $c$ and then decreases $h'$ to $h$, using $c\ge d$. Also $n_v\le m'-1$. The second link at $v$ taken among large child members uses only these $n_v$ vertices.

Let $i_v$ be its pair count. We have $i_v\le n_v$ by the degree bound. We can also bound the sum by counting child triples. There are at most $\max(1,2K-4)$ such triples. With two or more, the first and last use at least three first and three last slot occurrences respectively among triples, and every interior triple needs at least one singleton occurrence by separation. The slot proof for large members applies unchanged to the subfamily of triples with the selected exchanges retained. This gives at most $2K'-4$ triples. A triple with $r$ isolates contributes $r\le1+\binom r2$ to the sum. At most two triples contain a given pair by linking at that pair and counting singletons. The interval argument above bounds the number of co-occurring isolate pairs. Consequently

$$\sum_v i_v\le \min\left(C_0,\max(1,2K-4)+2\left[\binom d2+(c-d)(d-1)\right]\right)=:C_1.$$

For $s=0,3,4$, put $Z'=W(p+2,2)$. Let $J_s$ be the maximum of $\lceil(4x-siZ')/n\rceil$ over $1\le n\le m'-1$ and entries $x$ at pair index $i$ of `ordered(p+2,n,0)`. It is nonnegative by the entry for $n=1$. Four times each second link's ordinary weight is at most $si_v Z'+n_v J_s$, also true for $n_v=0$. Summing as in the separate isolate estimate gives

$$B_*\le\left\lceil6(sC_1 Z'+C_0 J_s)/4\right\rceil.$$

The routine `intercept` computes $J_s$. The code uses all three estimates when $Y>0$. For $Y=0$ no compensation is required.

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

### Additional compensation bound at small isolate counts

Write $w_s=W(p+1,s)$ and $n=m-1-g-j$. Use $1\le L=\min(c,R+3-g-k)\le5$, $c\le24$ and $K\ge3$. Here $h=\max(0,k+g-2)$ and $K=n-h$. We bound $20B_*$ directly. A child member of size $s\ge3$ containing $r$ isolates needs at most $120(r/s)w_s$. Use the first and last charges among large members, with singleton slots as before. The number of possible isolate pairs per direction is at most

$$I=\binom L2+(c-L)(L-1).$$

Indeed the presence intervals overlap at most $L$ at once. In order of starts, interval $i$ meets at most $\min(i-1,L-1)$ earlier intervals. More generally at most

$$J=\min(D_2,c(K-1)+Lh)$$

possible pairs meet at least one isolate. As in the one-isolate argument, use all $h'\ge h$ interior exchanges. At most $L$ isolates are present at any time by the partner set bound. Each isolate present initially or entering later accounts for at most $n-h'-1$ pairs, and each entering nonisolate creates at most $L$ more. Substituting $h$ for $h'$ increases the estimate since $L\le c$. The original $D_i=\binom Ki+h\binom{K-1}{i-1}$ for $i\ge2$ still bound all possible subsets, as additional exchanges only remove possibilities.

Charge each singleton $S=40w_3-60w_4$ and each pair $b=24Lw_5$. Raise the pair price to $30w_4$ when the pair meets an isolate and add another $40w_3$ when both are isolates. The verifier checks $S\ge120w_4$ and $30w_4\ge b$.

* A triple earns at least one singleton charge and all three pair charges. For $r=1$ at least two pair prices are raised. For $r=2$ one pair earns the extra $40w_3$, and for $r=3$ all three do. This covers $40rw_3$.
* For $s\ge4$ a singleton or empty side supplies at least $S$, enough by monotonicity of the weights. Two sides of size two collect at least $30w_4$ per isolate on their respective pairs. For $s\ge5$ a size-two side suffices by $r\le L$.
* With both sides of size at least three, the ordinary prices for subset sizes at least three already pay $2w_s$. Multiplication by $20L$ covers $120(r/s)w_s$ since $s\ge6$.

At the first and last large members at least three singleton slot charges are available in the corresponding direction and only one is necessary. We can therefore remove four such charges in total when there are at least two large members. With only one member, $2K-4\ge2$ still supplies a singleton charge, and all its pairs can be charged in one direction. It follows that

$$20B_*\le (2K-4)S+80Iw_3+2(D_2 b+J(30w_4-b))+20L\sum_{i\ge3}t_iD_i.$$

The routine `higher` computes the last sum before multiplication. Round the resulting bound for $B_*$ up after division by 20.

### Combining the transfer estimates

Use the least of the applicable bounds on $B_*$, including the separate isolate estimate when $1\le c\le16$. They are nondecreasing in $Y$ and may use its ordinary upper bound. For depth 59 and for $c$ above the cutoffs 54, 53, 34, 23 at depths 60 through 63 respectively, use $m-2$ as an upper bound on $c$ in this calculation. This skips the detailed estimates and can only increase the exchange fraction and the one-isolate pair capacity. At depth 59 the `limited` calculation is also skipped. Use the actual $c$ for ranks and for summing scores.

With $A=32\alpha_p$ constant over sizes and $B=32\beta$, the score in units of $1/192$ is bounded by

$$6(32-B[j>0])x+A B_*.$$

Here the calculation is at nonisolates and uses the actual outgoing numerator, including 21 when applicable. At depth 61 let $B_4$ bound just the part of $B_*$ due to child triples. Besides $B_*$ itself we may use $2u\max(1,2K-4)w_3$ by the triple count above, with $u=\min(3,L)$, or zero for $K<3$. For $3\le e\le25$ use $56 B_*+2B_4$ in place of $A B_*$. For $26\le e\le42$ use $32B_*+24B_4$.

At depth 61 a marked nonisolate has a further discount of $12/32$ beyond the full ordinary weight. At depth 62 with $3\le f\le25$ a marked nonisolate has at least $24/32$ extra on child members of size at least three. Write $b$ for 12 or 24 respectively. We may therefore deduct $6bY$ in the same units. Since $B_*\le2uY$, replace the bound on $B_*$ by that bound times

$$\max(0,1-3b/(uA_{\max})),$$

rounded up, with zero used if $u=0$. Here $A_{\max}$ is the largest outgoing numerator. Indeed the compensation as a function of $B_*$ with the indicated minimum for $B_4$ is nondecreasing with slope at most $A_{\max}$. At the true $B_*$ the reduction thus costs at most $3bB_*/u$, covered by the discount. We can then substitute the upper bound. The program rounds the final score up. The special joint calculation below uses the extra discount differently.

At depth 62 with $3\le f\le42$, a marked vertex gives an additional discount on child pairs of $b'/32$, where $b'=26$ for $f\le25$ and 24 otherwise. There are at least $f$ marked vertices by the degree bound. At an unmarked nonisolate its child graph with $k$ edges has at least $2\max(0,k-m+1+f)$ marked incidences, since the other $m-1-f$ vertices have degree at most two. Each marked vertex of a parent triple can be counted by at most two other vertices of that triple. Thus we may subtract

$$\left\lfloor b'\max(0,k-m+1+f)Z/32\right\rfloor$$

from the unmarked score. We omit this saving for $c\ge14$. No part of this calculation consumes the extra discount on larger child members.

### A second link with one remaining slot

Use this refinement when there is an outgoing transfer and $1\le c\le12$. If $g=2$ and $k=R$, both endpoints are occupied by singleton witnesses. No truncation of $R$ occurred since $k\le m-1-g$. All $k-d=r$ nonexceptional pairs are interior and use the partner set of size at most $r+1$. For $r>0$ their forest needs at least $r+1$ vertices. When $r=0$ and there is an isolate the set also has size one. Consequently if $c>0$ the set has exactly $r+1$ vertices, including all isolates, and at most one of these vertices can occur in a large child member by the exchange argument.

After linking at a particular isolate, the other $r$ partners are unavailable. For $r>0$ all partners occur in the forest and are therefore disjoint from the $g$ singleton witnesses. For $r=0$ an isolate is still distinct from the witnesses. Ignoring the forbidden neighbors, this leaves at most $m-2-g-r=m-2-g-k+d$ vertices. The code checks for all needed $n$ that the maximum of `ordered(p+2,n,0)` is at most $nW(p+2,2)$. Thus we can use the additional compensation bound $\alpha_p c(m-2-g-k)W(p+2,2)$ at cost at most $2cdW(p+2,2)$. For $c=0$ compensation vanishes.

At depths 59, 62 and 63 one copy of $cdW(p+2,2)$ suffices since the rate is at most one. For depth 59 the estimate is skipped by the relaxed isolate count. At depths 60 and 61 two copies suffice even with the size-dependent rates. In the code this correction is paid whenever the actual isolate count is in range and the depth has a transfer, even when the estimate is skipped. The compensation as a function of its sixfold bound has slope at most $2/6$ in ordinary units, including after the marked-vertex reduction (the additive allowance in sixfold units is integral). Denote this allowance per exceptional incidence by $\delta$, using zero if no refinement is needed. The routine `charge_at` adds it to the final payment per incidence, leaving $t$ unchanged in the rank sweep.

### Sharing occurrences between links

The next calculation is used only when `joint` is true. This requires $60\le p\le62$, $f\le25$, $c\le17$ (at most 14 at depth 62), and $e>42$ at depth 61. Write $H$ for the unmarked nonisolates, $D$ for marked nonisolates and $I$ for isolates, locally reusing letters. In a fixed parent member use the same letters for the intersections and put $n=|H|+|D|$. Pair members in the child retain their previous scores. We price larger members in all the nonisolate links together.

There are two versions.

* In the ordinary version reprice only the ordinary weight at $H$, keeping the old, separate compensation calculation with the original $x$. Keep the previous scores at $D$ and add the fees below.
* The special version (`mode == 11`) has $p=62$, $3\le f\le25$ and $e\ge59$. Thus $c\le6$. Include the compensation in the joint prices. For a parent member of size $s+1$ with $s\ge3$, the required total for these links, in doubled units of $w_s$, is at most

$$2|H|+2(21/32)n|I|/s-2(24/32)|D|.$$

Indeed each nonisolate compensates at most $|I|$ free choices, and each marked nonisolate supplies the extra discount. If $H$ is empty this is nonpositive. The scores at $D$ need only supply the special fees below. No isolate's own link is charged here.

**Local budgets at $H$.** Use $K,h,D_r,t_r,E$ from the ordered child occurrence calculation, with $w_s=W(p+1,s)$. Write $d$ for the isolate slot bound, using $c$ if the slot argument reaches six. For $K\ge4$ put $q=t_3$ (zero if absent). Reduce $t_2$ to $P$, where

$$P=\lceil4w_4/7\rceil\quad\text{or, in the special version,}\quad P=\lceil5w_4/9\rceil-q.$$

Put $\Delta=t_2-P$ and raise $t_1$ to $S=t_1+3\Delta$. For $K=3$ use $q=P=t_2=\Delta=0$ and $S=t_1$. For $K<3$ no large member fits. Preserve the higher prices. The verifier checks $0\le\Delta$, $t_2\le w_4$, $100q\le w_4$, $S+3P+2q=2w_3$, $S\ge10w_4$, $32S\ge42w_3$, $4S\ge E+6\Delta+10w_4$ and, when $K\ge4$, $P\ge4w_5$.

At the first and last large members we may still reserve a surplus of $E+6\Delta$ per end. A triple at one end receives at least $3S+3P+2q$, and a larger member receives at least $4S$. If there is only one large member of size at least four, both full singleton budgets are available there. A lone triple has no five-set fees to supply. It can instead use the separate $w_3$ term of the maximum, with the extra special triple payments below. For a non-end triple the ordinary doubled payment is $S+3P+2q$. At size at least five an empty, singleton or size-two side covers even twice the ordinary requirement by the checked prices. If both sides have size at least three, higher charges alone cover $2w_s$ as before. For the special version multiply the higher budget by $1+(21/32)d/6$ since then $s\ge6$. This accounts for each $H$ share. Each $D$ share at those sizes is already nonpositive in the special version.

In a child order we charge only genuine first or last occurrences among large members, using slots for singletons as above. The number of pair occurrences per direction meeting an isolate, counted with multiplicity for two isolates, is at most

$$J=c(K-1)+hd-(c-d)$$

by the earlier $C_0$ argument. The number with two isolates is at most $B_2=\binom d2+(c-d)\max(0,d-1)$. At most $d$ singleton charges per direction can be on isolates when charging true singleton sides and the corresponding endpoint slots. Indeed first singleton sides have not entered at any previous exchange. At the first large member they and the isolates used there must fit together, since later first singleton sides have not left yet either. Reverse for last charges.

The list of $D_2$ possible pairs omits at most $2h$ surviving parent edges. In fact both vertices of an omitted edge participate in exchanges, involving at most $2h$ vertices in total, of degree at most two. Removing the linked vertex and its excluded neighbors loses at most $2(g+j)$ parent edges, since every edge at the linked vertex meets a deleted neighbor. Each surviving listed parent edge is forbidden in every large child member. We use the loss

$$L_0=\max(0,m-c-2(g+j)-2h-2)$$

and allow $(m-c)\max(0,a/2-2)w_4$ back globally in ordinary units, since $e=m-c-a/2$ and $P\le w_4$. We undo the original exchange loss $\lceil h/2\rceil t_2$ entirely to allow arbitrary extra endpoint pairs to be charged.

Thus in ordinary units the change to the multiple-member bound before extra fees is at most

$$\Delta(3K-D_2-6)+\lceil h/2\rceil t_2-L_0P.$$

The code weakens $-6$ to zero or $-3$ in the ordinary or special version respectively, adds the isolate pair fees below and keeps the maximum with $kZ+w_3$. For the special version the higher-price increase and triple fees go on top of the maximum. At $K=3$ only triples need consideration. The ordinary budget then stays unchanged.

### Parent sets of size four

Only the special version needs an extra payment here. Put $\alpha=21/32$. For $n\le2$, every $H$ link at the set contains at least two isolates. Reserve $2\alpha w_3(2/3)$ in doubled units per isolate pair in that triple. At most two triples contain each pair. This covers the $H$ compensation since $2\binom{|I|}2\ge|I|$, and each $D$ contribution is nonpositive. For $n=4$ no compensation is needed. For $n=3$ the required extra is at most $2\alpha w_3$, already covered if there is a $D$.

In the remaining case there are three $H$ vertices and one isolate. Pay $2\alpha w_3$ if a singleton charge is on the isolate in any of these links, including an endpoint slot. This needs at most $2d$ such payments per link. Otherwise none is a large endpoint. In each link a separating singleton must then be another $H$ vertex. A first or last occurrence of $j$ in the link of $i$ makes this member an endpoint among those containing $i,j$. This also gives a singleton charge at $i$ in the link of $j$. Indeed the two orders on the common subfamily coincide up to reversal. Each uses one positive direction, so after choosing any one forward displacement, the sign of its bilinear product with any other displacement determines the orientation in both orders. A subfamily of size one needs no comparison. In particular, use first and last in the full orders here, including intervening pair members. An actual first singleton cannot have entered at an earlier exchange, so it uses a first slot occurrence. The reverse applies to a last singleton.

Consequently on the three $H$ vertices the graph of these endpoint pairs has minimum degree one. Some vertex receives two singleton charges. The spare $S\ge2\alpha w_3$ pays the extra. For this argument the endpoint is among **all** members containing the two vertices, so both singleton charges are valid even with the selected pair exchanges. Altogether the special extra allowance per $H$ link in ordinary units is

$$\alpha w_3(2d+4B_2/3),$$

rounded up in `adjusted`.

### Parent sets of size five

Fix such a set $X$. A triple $T\subset X$ will be used when this occurrence of $X$ is first or last among members containing $T$ in the link of a nonisolate in $T$. By the common-order argument this makes an occurrence available at every $i\in H\cap T$ for the pair $T\setminus\{i\}$. All members containing $T$ here are large in these links by incomparability. Each available occurrence is used at most once, choosing just one direction in case both work.

If a link at $H$ has a singleton separating side or an empty side, or the member is at a large endpoint, it pays the entire requirement for $X$. Indeed $10w_4$ in doubled units covers all five shares, including the special compensation since $|H|+\alpha n(5-n)/4\le5$. The singleton price or the endpoint budget after surplus suffices. The same applies to any genuine full-order singleton occurrence there. We may therefore omit such cases. The following tests provide enough triples and additional singleton fees for all other cases.

* For $n\le3$ take the separating split of the four other vertices at each nonisolate. A balanced split supplies two triples by adjoining the linked vertex to each side. An empty side permits any balanced choice. At a $D$ vertex a singleton side supplies the three triples through the linked vertex and that singleton, and a singleton occurrence there. Take the union of the supplied triples. These are exactly the choices in `check_fives` for this range.
* For $n\ge4$ use the lifts of the five coordinate axes on $X$ with Gram matrix $C=(B_{XX})^{-1}$ as in the triple proof. Color an axis zero for nonpositive norm, and otherwise 1 or 2 for its positive cone. These colors can be assigned consistently. Any three axes lie in the one-positive-direction subspace obtained by fixing another nonisolate's coordinate. Thus any two positive axes have a nonzero product whose sign tests agreement of cones, with transitive agreement and consistent disagreement on every triple. Fixing one positive axis as a reference gives the two colors.
* Include $T=X\setminus\{i,j\}$ unless the two omitted axes have distinct nonzero colors. Indeed, for a nonisolate in $T$, earlier and later points both containing $T$ would project to opposite positive cones in the nonnegative quadrant of the two axes, by shrinking the negative tangent component as before. The same two-ray argument forces the two axes themselves to be positive and opposite. Also, if all three axes complementary to a pair have the same nonzero color, the set is an endpoint among members containing that pair in each applicable vertex link. Every projected displacement to another such member is a nonzero nonnegative combination in that cone. This supplies a true singleton occurrence. Omit the coloring if such a pair meets $H$, and otherwise count these singleton occurrences at $D$.

Here are the fees and the finite inequalities verified by the enumeration. All fees in this paragraph are in **doubled** units. For the ordinary version use units of $w_4/7$. A triple $T$ gives each $i\in H\cap T$ at least four units from $P$. Add three per isolate in $T$, budgeted by $3Jw_4/7$ in ordinary weight per link for both directions together. Add three more when the other two vertices are both in $D$. In that case, if either has forbidden degree one, use the occurrence at such a vertex in $D$ for this same $T$. A budget $D_2w_4$ in ordinary weight at each such vertex suffices by the two directions. If both have forbidden degree two there are at most $f$ such vertices. Use a global ordinary budget $(m-c)\binom f2\lceil3w_4/7\rceil$, since each fixed $T$ gives at most two occurrences. Each supplied singleton at $D$ adds nine units. There are at most $2K$ such occurrences per link, so the code's ordinary allowance $\lceil18K/7\rceil w_4$ suffices. With $u$ supplied singletons at $D$, the checked inequality is

$$9u+\sum_T |H\cap T|\left(4+3|I\cap T|+3[|D\cap T|=2]\right)\ge14|H|.$$

For the special version use units of $w_4/36$. A triple gives a base of 20 per $H$ incidence before subtracting $q$ in weight units. Add 7 per isolate when $n\ge4$ and 21 otherwise, plus 40 if there are two isolates in $T$. This costs at most

$$\left\lceil ((7[d\le1]+21[d>1])J+40B_2)w_4/36\right\rceil$$

in ordinary weight per $H$ link since $n\le3$ requires at least two isolate slots. For $n\ge4$, each supplied singleton at $D$ whose partner is an isolate gives another 72 units. At most $2c$ such occurrences per link need the fee. The code allows $4cw_4$ in ordinary units. For $n\le3$ no special singleton fees are used.

Write $M$ for the resulting total before subtracting $q$, and $l_i$ for the number of supplied triples through $i$. In each $H$ link at least four size-three occurrences are also available by separation of the four vertices. These cover up to four subtractions of $q$ at that vertex. Since $q$ may vary across links but $0\le100q\le w_4$, it suffices to check

$$M-\frac{36}{100}\sum_{i\in H}\max(0,l_i-4)\ \ge\ 72|H|+18n(5-n)\cdot21/32-72|D|\cdot24/32.$$

The program checks this and the zero-subtraction case using integer products. By relabeling it suffices to use initial segments for the nonisolates and $H$, enumerating every allowed split or coloring. The ordinary and special inequalities hold for each supplied configuration. The fees at a marked link use a separate budget from any occurrence estimate already used to bound its own weight. Only the new fees need to be counted against that budget. In particular all slot-dependent refinements use the same required charges on any actual member, so a link can use its better valid capacity bound without requiring agreement on the relaxation in any other link.

### A restriction on a long path

In the special case with no leaves, a degree-two vertex $i$ cannot have $k=R$ if its rank cap satisfies

$$r>m+2c-\lfloor e/2\rfloor.$$

Indeed equality $k=R$ gives $k-d=r$ nonexceptional edges, now writing $d$ for the exceptional count. Their forest on at most $r+1$ partners is a single path since $r>0$. Every edge is interior. Orient it from the leaving to the entering vertex. Each internal vertex enters before it leaves, so the edges run along the path in increasing order.

In the space with coordinate $i$ fixed to zero put

$$y_v=\frac{n_v-B_{iv}n_i}{\sqrt{B_{iv}^2-B_{vv}}}$$

for each path vertex $v$. For each edge $vw$, the projected Gram matrix before normalization is the inverse of the two-coordinate restriction of $C$ from the triple proof, by the Schur complement. That restriction has positive diagonals, negative off-diagonal and negative determinant. Its inverse has negative diagonals and negative off-diagonal with negative determinant. Thus the normalization is defined, $Q(y_v)=-1$ and $D(y_v,y_w)<-1$.

The vectors $y_v-y_w$ on successive directed edges are positive for $Q$ and in the same forward cone. For an edge after the first, the preceding member contains $v$ in its missing set and does not contain $w$. Its displacement from this member pairs negatively with $y_v-y_w$, since on this subspace the representatives test coordinates with positive scaling. For the first edge the next member gives a positive pairing with the forward displacement. The path has at least two edges under the displayed assumption.

For path vertices in order define $b(v,w)=\operatorname{arcosh}(-D(y_v,y_w))$. Differences over longer intervals stay in the same cone by addition. The distances are superadditive. For $v,w,z$ in order, project $y_v,y_z$ perpendicular to $y_w$. These projections are also the projections of the corresponding differences from $y_w$. Removing a negative axis preserves their opposite cones by continuous contraction. Their norms in the positive direction are $\sinh b(v,w)$ and $\sinh b(w,z)$. Their bilinear product is at most minus the product of these lengths, by diagonalizing with either positive vector as time axis. Adding back the $y_w$ components gives

$$-D(y_v,y_z)\ge\cosh b(v,w)\cosh b(w,z)+\sinh b(v,w)\sinh b(w,z).$$

For each nonisolate on the path write $B_{iv}=-\coth\rho_v$, $\rho_v>0$, possible by the triple sign proof. For two such vertices $B_{vw}<-1$ is equivalent to $b(v,w)>\rho_v+\rho_w$ by substitution. This holds on each edge between nonisolates. Remove the isolates on the path and their immediate neighbors, losing at most $3c$ vertices. Any two remaining vertices still satisfy the strict distance inequality, either directly or by using the first and last edges of the interval and superadditivity. Thus they form an independent set in $G$, since an edge requires a positive definite two-coordinate Gram matrix. Among nonisolates an independent set has size at most $m-c-e/2$ because the complement must cover the edges. Hence $r+1-3c\le m-c-e/2$, contradicting the assumed cap. This geometric argument needs no evaluation of transcendental functions in the verifier.

### Maximizing over ranks

For each $R$ bound the maximum $P_g(R)$ of the adjusted score plus $wj$ over $k\le R$ and allowed $j$. For fixed $g,j$ form prefix maxima floored at zero using the loose slot argument $H=\min(6,c)$ with the indicated relaxation of $c$. This always gives a valid score. Six uses the global count where a bound beyond six would matter. When there is outgoing compensation take $s=\max(2,H)$. The loose prefix suffices through $k=R+3-g-s$. Recompute later indices up to $R$ within the row using $\min(H,R+3-g-k)$, allowing the single-slot refinement at $k=R$. Keep the smaller of the two valid bounds. Skip an index if its loose score cannot improve the maximum. Processing $R$ downwards preserves the shorter prefixes. The routine `prefixes` adds $wj$ and maximizes over $j$. Without outgoing compensation only the loose prefix is needed.

Use

$$V_g(r)=\max_{r\le R\le m+2}\{P_g(R)-t(R-r)\}.$$

A backward sweep in `ranked` takes the maximum of $P_g(r)$ and $V_g(r+1)-t$ where the latter exists. For the actual vertex this bounds its required contribution plus $wj$ minus $(t+\delta)d$. The sum of these exceptional incidence counts $d$ is at most $3a+4D$ by the same endpoint count above, including exceptions at vertices whose total triple count is already within their cap.

For degree two in the long-path case compute a second suffix maximum excluding $k=R$ for every $R$ above the cutoff. Use this second bound for $r$ above the cutoff only. Take its running maximum with all preceding values, retaining a nondecreasing upper bound. This restriction is used only at the actual ranks in the no-leaf case. The monotone extension permits enlarging any rank cap in the following calculations.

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

An isolate with $j>0$ has an ordered link by inheritance. An isolate with positive diagonal also has an ordered link, even when $j=0$. For these use the ordered score plus $4(t+\delta)$ to cover possible exceptions. All other isolates have $j=0$ and can use the unrestricted score. Thus a common isolate bound is

$$I=\max\left(\mathrm{free},\max_{0\le j\le J}\left(4(t+\delta)+wj+\max_k R_{0j}(k)\right)\right).$$

On summing, the forbidden degrees contributed $2fw$. The subtractions at nonisolates are at most $(t+\delta)(3a+4D)$, and the $D$ positive-diagonal isolates already supplied $4(t+\delta)D$. Hence the bound beyond pairs is

$$H+3a(t+\delta)+cI-2fw+F_*,$$

where $F_*$ consists of the global fees for two marked vertices and for extra leaves in the joint calculation, zero otherwise.

For each degree count take the minimum of the price bounds from `charge_at` and the coarse bound below. The code may stop trying prices once the value including pairs is at most the running maximum, since further minimization cannot change that maximum. Add the pair weight, maximize over degree counts and include the ordered case with at most one positive eigenvalue. The initial running maximum in `sharp` includes the best bound already obtained for earlier pair counts in `general`. Including this value cannot change the final maximum. The routine `sharp` can skip a degree count if the sum of pair weight and $a\max_j B_{1j}+b\max_j B_{2j}+c\max_j B_{0j}$ is already covered by its running maximum. This coarse bound allows every vertex its best forbidden degree independently.

Finally `general` takes the smaller of the original degree bound and this refinement for each eligible pair count, then the maximum over pair counts. It skips the refinement when the original bound is already covered by an earlier count. All calls to child links increase depth, and the same-depth ordered case uses only the separate ordered recursion.

## Root calculation

A full-support maximum is unique by strict concavity. Otherwise remove the $b$ singleton members and their vertices. Incomparability ensures that the other members avoid them. Use `general(0)` for $b=0$ and the maximum entry of `ordered(0,127-b,b)` with the retained witnesses for $b=1,2$. Divide by $127!$, round down and add $b$.

| Singletons | Bound including singletons |
| --- | ---: |
| 0 | 586,546,755,706,081,258,011,579,707,116,090,440 |
| 1 | 270,356,919,847,206,882,086,462,360,569,551,957 |
| 2 | 153,374,676,344,796,789,290,468,508,129,476,338 |

Before rounding, the zero-singleton bound is $257102577354240059169274239382187980973686723/438332622$. The verifier checks the identity by cross multiplication. For the integer upper bound $H$ and $S=\binom{127}{63}$ it checks $48978596237 S < 10^{12}H < 48978596238 S$. The argument used only weak inward inequalities for arbitrary games.

The program evaluates retained layers from depth 65 down to 59. At depth $p$ there are at most $N-p+1$ forbidden edges from the parent, plus at most $N-p+2$ from the grandparent at depth 65 only. Once a layer is complete, its temporary tables can be discarded.

## Credits

We adapt the order-123 proof and verifier [#1100](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1100), including the grouped solves, sign restriction, transfers and joint occurrence prices. We move the central depth ranges up by two, use the occurrence estimate at depths 55 through 70 and set the high pair threshold to 59. All numerical checks are recomputed. We also credit #1099, #1098, #1097, #1096, #1095, #1092, #1090, #1086, #1080, #1072 and #1066 for related finite and growth results.

The two four-row blocks use #975 and #53. The new middle block uses the five-row construction of #998 with a different column layout and distinct types for some columns retaining the same rows. The column refinements and product checks also draw on the parallel order-124 (#1101), order-125 (#1102) and order-126 (#1103) calculations. Only the explicit integer parameters and exact checks are required for replay.

Related finite calculations include orders 113 (#1089), 115 (#1090) and 116 (#1091). We use the grid of #998, the block and verification methods of the order-109 certificate (#1065), and the upper proof and code of the order-110 certificate (#1064). The path restriction for the second link also draws on #1050, the order-109 proof and the parallel order-113 calculation. The order-105 and order-107 certificates (#1058 and #1062) developed the grouped solves and second-link estimates. We also credit #1060, #1055, #1063, #1061, #1059, #1056, #1054, #1053, #1052, #1049, #1048, #1046, #1044, #1043, #1042, #1041, #1038, #1037, #1036, #1035, #1034, #1033 and the earlier `max-number-of-ess` contributions below.

The proof and program adapt the order-83 certificate [#1030](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1030), including its mass split, mask-dependent checks, grouped solves, ordered-family exchanges, forest bounds and transfer calculation. Related row and column calculations include #963, #993 and #1024. Related constructions include #983, #994 and #1019. Earlier upper calculations include #1018 and #1023. Nearby finite results include #1016, #1017, #1020, #1021, #1025, #1026, #1027, #1028 and #1029.

The upper argument builds on the order-69 proof and verifier [#1013](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1013). Related finite results include order 68 [#1012](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1012), order 67 [#1011](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1011) and order 66 [#1010](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1010). The upper calculation adapts the order-67 proof and code for the three transfers and the slot argument. Related calculations include order 65 [#1008](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1008), order 64 [#1007](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1007), order 63 [#1006](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1006) and the order-61 proof and verifier [#1002](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1002). Related finite certificates include order 62 [#1005](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1005), order 60 [#1001](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1001), order 59 [#1000](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1000), order 58 [#999](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/999), order 57 [#998](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/998) and order 56 [#995](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/995).

The proof and verifier also draw on the order-53 certificate [#990](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/990), the order-51 work [#988](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/988) and the order-50 certificate [#986](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/986). The two-link adjustment builds on order 54 [#993](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/993) and order 55 [#994](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/994). See also the order-52 certificate [#987](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/987). The order-49 certificate [#985](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/985) uses five rows and payoff adjustments. Earlier finite certificates include order 47 [#982](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/982) and order 46 [#981](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/981).

The grid construction follows [jaykobdetar #53](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/53). The margin estimate, tree classification, face checks and ordered exchange use [#957](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/957). The separation, subset prices and joint degree method build on [#958](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/958) and [#960](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/960). The incomplete grids use [#962](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/962) and [#964](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/964). The sign restriction comes from [#963](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/963), the first and last large member calculation from [#967](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/967) and the degree split from [#968](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/968).

The proof and verifier adapt the order 38 certificate [#970](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/970), the row reward and exchange savings of [#969](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/969), and the cycle profiles of [#972](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/972). The order-40 proof and verifier [#973](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/973) are a basis of the upper bound, including inherited orders, accumulated forbidden edges and leaf assignments by rank. Order 41 is treated in [#974](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/974). The order-42 certificate is [#975](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/975). The order-44 proof and verifier appear in [#978](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/978). Neighboring orders 43 and 45 appear in [#977](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/977) and [#980](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/980).

The proof builds on the grid and joint degree work in [#954](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/954) and [#953](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/953), the singleton forest argument in [#919](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/919), and the earlier link bounds in [#914](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/914). The finite series includes #879 for geometric exclusions, #881 for forbidden pairs, #883 for surviving edges, #888 for degree allocation and refinements in #889, #891, #893, #896, #899, #903, #905, #907, #909 and #911. Other finite constructions include #183, #272, #684 and #932. Related growth work includes [#996](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/996), #350, #380, #420, #445, #462, #483, #572, #592, #605, #613, #627, #637, #693, #736 and [#952](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/952).

## Replay and cross-checks

Run `python -I run.py` under Python 3.12. The verifier uses only standard-library integer arithmetic. With assertions disabled it exits with code 1. The complete output in normal mode is

    {"interval": ["18459680221669142937600", "586546755706081258011579707116090440"]}

A separate enumeration used Prüfer words for the 125 trees, assigned labeled split columns directly, recovered the two flows by cutting each row edge and computed singleton coefficients with tuple exponents. It reproduced the split placement and completion counts in every row of the table. Direct solves on all 23 active cells agreed with the grouped vectors for all 125 middle-block representatives. An independent count assigning the three split columns first also reproduced both four-row totals.

For the upper calculation a slower replay tested every side size in the occurrence inequalities, scanned allowed pair indices for each rank, expanded the backward maximum and enumerated all negative counts in the cycle and two-leaf recurrences. It reproduced the rational root value and all three integer bounds.

The offline run used Python 3.12.16 in `lts-biology-run:ba0c7bb96b07` on one CPU with networking disabled, a read-only filesystem and only `run.py` mounted. It took 8.16 seconds including launch. A separate resource measurement in that image recorded 7.88 CPU seconds and 97,156 KiB peak RSS overall, including 1.74 CPU seconds and 19,676 KiB through the lower calculation. All 82 bytes of stdout matched `claim.json`. Both `-O` and `-OO` exited with status 1 and empty stdout.
