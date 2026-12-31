# Finite ESS bounds for 95 strategies

Let $U_{95}$ denote the largest number of evolutionarily stable strategies for a rational symmetric payoff matrix of order 95 in the [maximum ESS problem](https://lefttosolve.com/biology/p/max-number-of-ess). We prove

$$44{,}019{,}008{,}463{,}725{,}568\le U_{95}\le 212{,}306{,}067{,}080{,}896{,}668{,}167{,}133{,}540.$$

One integer matrix has exactly **44,019,008,463,725,568 ESSs**. Its count raised to the 24th power exceeds $15120^{95}$. The universal bound is **93.40159% below** $\binom{95}{47}=3{,}217{,}533{,}506{,}933{,}149{,}454{,}210{,}801{,}550$, rounded to five decimal places. It holds for real symmetric matrices and allows inactive payoff ties. The exact optimum remains open.

The first grid contributes 76,143,744 choices. For the second grid we use the column masks of #986 with new adjustments for each mask. Of 611,503,392 candidates, 578,104,072 pass the strict payoff tests. In the upper bound we count complements of supports. We use a transfer depending on the number of pairs, a count of exchanges along one path, and separate prices for subsets meeting isolated vertices.

For symmetric payoffs, evolutionary stability is equivalent to strict local maximality. For a feasible unit direction $v$ from $x$, the payoff change at distance $t$ is $2t v^TAx+t^2v^TAv$. The ESS comparison with mutants on this ray requires $v^TAx\le0$ and, in case of equality, $v^TAv<0$. These conditions are necessary for a strict maximum. They suffice uniformly in $v$ because the feasible unit directions form a compact set, defined on the sphere by zero coordinate sum and nonnegative entries off the support. Near directions of equality the quadratic coefficient stays negative. On the compact remainder the linear coefficient is strictly negative and bounded away from zero, and the quadratic coefficient is bounded above.

## The matrix and the mass split

Take $A=\operatorname{diag}(A_1,A_2)$ with zero cross entries. For the first 45 strategies use a restricted four by fifteen grid. For the remaining 50 use a restricted five by sixteen grid. The matrices below have strictly negative values on their respective simplices. For the first this follows from $\|x\|^2\le1$ and the sum of squared row totals being at least $1/4$. For the second the verifier checks every entry is negative.

For normalized distributions $x,y$ in the respective blocks write their values as $-a,-b$, so $a,b>0$. A point $(t x,(1-t)y)$ has value

$$-at^2-b(1-t)^2=-\frac{ab}{a+b}-(a+b)\left(t-\frac{b}{a+b}\right)^2.$$

Neither endpoint can maximize locally, even if the absent distribution is chosen arbitrarily. In the interior the normalized distributions and the split vary continuously with the point. At a strict local maximum each normalized distribution must maximize strictly in its own block by varying it alone. The split must also equal $b/(a+b)$. Conversely, near a pair of strict maxima, changing either distribution strictly decreases its block value, with positive coefficient for every interior split. With both distributions fixed, any change from the optimal split strictly decreases the value. This proves a bijection.

### The first block

Number the rows 0 through 3 and columns 0 through 14. Retain $(r,c)$ when bit $2^r$ is set in mask $L_c$. The final column gives a comparison distribution $y$ in units of $1/1440$.

| Columns | Mask | Retained rows | Masses in row order |
| --- | ---: | --- | --- |
| 0 through 3 | 14 | 1, 2, 3 | 0, 33, 33, 30 |
| 4 through 7 | 13 | 0, 2, 3 | 33, 0, 33, 30 |
| 8 through 11 | 11 | 0, 1, 3 | 33, 33, 0, 30 |
| 12 through 14 | 7 | 0, 1, 2 | 32, 32, 32, 0 |

Order the 45 retained cells by increasing $4c+r$. With brackets denoting indicators and $M=16{,}000{,}000$, define the first block, here written as $A$.

$$A_{(r,c),(s,j)}=[(r,c)=(s,j)]-M([r=s]+[c=j]).$$

Write $R,C$ for the row and column sums of a distribution on these cells. Let $T$ have four entries $1/4$ and $D$ have fifteen entries $1/15$. On the simplex the objective is

$$\|x\|^2-M(\|R\|^2+\|C\|^2)
=\|x\|^2-M(\|R-T\|^2+\|C-D\|^2)+\text{constant}.$$

The verifier checks the matrix is symmetric and integral. It checks that $y$ has exactly the retained support, with row sums $360/1440$ and column sums $96/1440$.

#### Why the support list is exhaustive

At a local maximum $x$ the feasible derivative toward $y$ is nonpositive. Differentiating the centered expression gives

$$M(\|R-T\|^2+\|C-D\|^2)\le \|x\|^2-y^Tx\le 1.$$

Every margin is within $1/4000$ of its target. In the bipartite graph of positive cells all 19 vertices therefore occur. A cycle would allow alternating signs around it, a two-sided feasible direction with zero margin changes and positive quadratic payoff. This excludes cycles.

In any connected component with $a$ rows and $b$ columns the two totals agree, giving

$$|a/4-b/15|\le 19/4000<1/60.$$

The difference is a multiple of $1/60$, hence zero. Coprimality forces $a=4$ and $b=15$. The graph is a tree with 18 edges.

There are at least twelve leaf columns because there are only three edges beyond one per column. A row cannot meet four leaf columns since

$$4(1/15-1/4000)>1/4+1/4000.$$

Thus every row meets exactly three leaf columns. The other three columns each have degree two. Contracting these three paths between rows and dropping the leaf columns gives a tree on the four rows. In particular its three pairs are distinct. The candidate shapes consist of three copies each of masks 1, 2, 4 and 8 and the three pair masks of a row tree. The verifier enumerates every connected triple of row pairs, obtaining 16 trees.

#### Proving and counting all labeled supports

The face tests use the complete 60-cell matrix first. Each tree needs just one representative there. The verifier looks for a fitting permutation of the list $(1,2,4,8,1,2,4,8,1,2,4,8)$ followed by the three pair masks. It tries each available compatible mask at the next column and recurses on the remainder. The code checks that every adjacent column swap preserves every matrix entry. These swaps generate all column permutations, which transport stationary points, payoff inequalities and tangent forms together. For a permuted support avoiding the deleted cells, restriction to the 45 retained strategies leaves its active face unchanged and discards only inactive inequalities. In particular the argument never requires permuting unequal columns of the reduced matrix as a symmetry of that matrix.

For each tree let $D$ be its seven distinct masks and $b_d$ their prescribed multiplicities. If column $j$ has allowed mask $L_j$, its choices are $d\in D$ with $d\subseteq L_j$. The number of distinct supports is the coefficient

$$\left[\prod_{d\in D}X_d^{b_d}\right]
\prod_{j=0}^{14}\left(\sum_{d\in D,\ d\subseteq L_j} X_d\right).$$

In `count`, after each column the dictionary counts choices by the vector of used multiplicities. Multiplying by the next factor increments one coordinate and adds the previous count. Counts above target can be discarded since exponents never decrease. Repeated copies of the same singleton carry no labels. Each choice specifies exactly one support and the three pair columns recover its tree, so different trees cannot overlap.

Permuting rows 0, 1 and 2 preserves the multiset of allowed masks and all quotas. The four orbits are stars centered in the first three rows, paths with row 3 as an endpoint, paths with row 3 internal, and the star centered at row 3. The code counts all sixteen trees separately.

| Pair masks of one tree | Trees | Supports per tree | Total |
| --- | ---: | ---: | ---: |
| 3, 5, 9 | 3 | 4,094,208 | 12,282,624 |
| 3, 5, 10 | 6 | 4,515,264 | 27,091,584 |
| 3, 9, 12 | 6 | 5,192,640 | 31,155,840 |
| 9, 10, 12 | 1 | 5,613,696 | 5,613,696 |
| All | 16 | | 76,143,744 |

The integer stationarity check for these representatives is detailed below. It verifies strict negative curvature, active equality, positivity and all strict inactive inequalities before restriction.

### The second block

Number rows $0,\ldots,4$ and columns $0,\ldots,15$. Retain cell $(i,c)$ when mask $m_c$ has bit $2^i$, in increasing order of $5c+i$. The masks are

$$(13,13,14,15,15,19,21,22,22,25,25,25,26,26,26,28).$$

Use $L=10^{10}$, $R=10^{14}$, $M=160LR^2$, $q=(2,2,2,3,3)$ and $d=(487,487,113,-75,-1012)$. The row and column targets are

$$T_i=\frac{q_i L+4(L/5-d_i)}{16L},\qquad D_c=\frac1{16}.$$

For each mask $m$, the table gives $h^m_{ij}$ in lexicographic order of pairs of retained rows and shifts $u^m_i$ in increasing order of retained rows. The corresponding tuples in the verifier’s `DATA` include zeros for absent rows and pairs.

| Mask | Pair adjustments | Cell shifts |
| ---: | --- | --- |
| 13 | 148594, 148031, 147656 | 144281, 142922, 150000 |
| 14 | 148875, 148313, 147938 | 150000, 142453, 150000 |
| 15 | 147562, 148594, 148312, 148875, 148312, 147938 | 143813, 150000, 142453, 150000 |
| 19 | 147375, 143250, 145312 | 145500, 150000, 140438 |
| 21 | 148594, 147281, 149719 | 143156, 141797, 150000 |
| 22 | 148875, 147562, 150000 | 149062, 141516, 150000 |
| 25 | 142313, 141375, 143813 | 150000, 150000, 150000 |
| 26 | 142125, 141188, 143813 | 150000, 144563, 144563 |
| 28 | 143391, 141328, 143813 | 150000, 150000, 150000 |

Put $P^m_{ii}=0$, $P^m_{ij}=P^m_{ji}=L+5h^m_{ij}$ for $i<j$ and $a_{ic}=MT_i+u^{m_c}_i$. Extend the pair adjustments by zero for pairs involving an absent row, as in the code. With brackets denoting indicators, define

$$ (A_2)_{(i,c),(j,b)}=-M+a_{ic}+a_{jb}-M[i=j]-(M+16P^{m_c}_{ij})[c=b].$$

Because $16L$ divides $M$, each $MT_i$ is integral. The verifier builds this matrix and checks its dimension, integrality and symmetry. For a distribution $x$, let $r,s$ denote its row and column margins and put $B_{(i,c),(j,b)}=16P^{m_c}_{ij}[c=b]$ and $u_{ic}=u_i^{m_c}$. On the simplex,

$$x^TA_2x=\text{constant}-M(\|r-T\|^2+\|s-D\|^2)+2u^Tx-x^TBx.$$

Here $|u_{ic}|\le L/100$ and $0.99L\le P^m_{ij}\le1.01L$ for different retained rows. In particular $0\le B_{kl}\le 32L$.

### Tree flows and the margin estimate

Consider any tree on the five rows. Give each of its four edges a different labeled column retaining its two endpoints. Assign the other twelve columns as singletons, $q_i$ to row $i$, respecting the masks. This defines a candidate support. The following construction proves feasibility at margins $T,D$ for every candidate. The enumeration below finds such candidates, so it also proves existence of a comparison distribution for the entire game.

In units of $1/(16L)$ give each singleton mass $L$. The remaining demand at row $i$ is $16LT_i-q_i L$. Root the tree at row zero. Process edges from the leaves upwards. On the edge from parent $i$ to child $j$, give the child its remaining demand $b$, give the parent $a=L-b$ and subtract $a$ from the parent's demand. The routine `layout` checks both masses exceed $L/10$ and the final root demand is zero. It tests every four-edge subset of the ten row pairs, keeping exactly the 125 connected ones by reachability. Each row tree gives a bipartite tree by subdividing its edges with their assigned columns and attaching the singletons. This tree has 21 vertices and 20 edges.

Let $y$ be a comparison distribution with these target margins. At any local maximum $x$ on the whole simplex, or on a candidate face with $y$ on the same face, the derivative towards $y$ is nonpositive. Thus

$$M(\|r-T\|^2+\|s-D\|^2)\le x^TBy-x^TBx+u^T(x-y)\le 39L.$$

Since $M\ge39LR^2$, each margin differs from its target by at most $1/R$. Each $T_i$ also differs from $T_i^0=(5q_i+4)/80$ by at most $1/20000$.

### Exhaustion of possible maxima

All margins are positive. A cycle in the bipartite support graph would give a two-sided motion alternating in sign on its edges and fixing both margins. Every cycle column contributes $32P^m_{ij}>0$ to the quadratic coefficient along this motion, contradicting local maximality.

In a connected component with row set $I$ and $b$ columns, the two sides have equal mass. Hence

$$\left|\sum_{i\in I} T_i^0-b/16\right|\le 2\cdot21/20000<1/80.$$

The difference is a multiple of $1/80$, so $5\sum_{i\in I}q_i+4|I|=5b$. Reducing modulo five forces $|I|$ to be divisible by five. Every component contains a row, hence the support is one tree with 20 edges. Its sixteen columns have total excess degree four above degree one. At least twelve are singletons. Row $i$ cannot hold $q_i+1$ singletons, because

$$(q_i+1)(1/16-1/20000)>T_i^0+2/20000.$$

Since $\sum_i q_i=12$, each row has exactly $q_i$ singletons, and the other four columns each have degree two. Contracting the split columns gives precisely a tree on the five rows.

### A unique interior maximum on every candidate face

For a vector on a bipartite tree, each entry is the difference between the sums of row and column margins on one side of the cut obtained by removing that edge, up to sign. All internal entries cancel. For any tangent vector $v$ with margins $r_v,s_v$, Cauchy-Schwarz gives

$$\|v\|^2\le20\cdot21(\|r_v\|^2+\|s_v\|^2).$$

The maximum absolute row sum of the principal submatrix of $B$ on the support is below $32L$, since at most two active cells share any column and the diagonal vanishes. Thus $M>32L\cdot20\cdot21$ gives strict negative curvature on the face. Compactness and strict concavity give a unique maximum there.

Apply the cut identity to its difference from the target flow. With $Y=16Lx$, every active entry of $Y$ differs from its prescribed flow by at most

$$\epsilon=21\cdot16L/R.$$

This is smaller than $L/10$, so the face maximum is interior. Its active payoffs are all equal, since every difference of two active basis vectors is a two-sided feasible direction there.

### Exact inactive payoff signs

Multiply payoff differences by $L$. Within column $c$ of mask $m$ the terms depending on the tested row $i$ are

$$v_i+Lu_i^m-\sum_jP^m_{ij}Y_{jc},\qquad v_i=LM(T_i-r_i).$$

All row potentials may be shifted by a common constant. Set $v_0=0$ by this convention. At a split column from parent $i$ to child $j$, active equality gives

$$v_j=v_i+L(u_i^m-u_j^m)+P^m_{ij}(Y_{ic}-Y_{jc}).$$

The routine `gaps` computes integer potentials $\widehat v$ with prescribed flows $a,b$ substituted for the two masses. Every root path has length at most four, so the error in each potential is at most $8(1.01L)\epsilon$. At each other retained row $k$ the computed gap relative to $i$ is

$$\widehat v_k-\widehat v_i+L(u_k^m-u_i^m)+P^m_{ij}b-P^m_{ki}a-P^m_{kj}b.$$

The error in this scaled difference is at most $(16+3)(1.01L)\epsilon<20L\epsilon<L$. Every computed split gap has absolute value greater than $100L$. At a singleton the computed inactive gap is at most the range of $\widehat v$ plus $2L^2/100$ minus $0.99L^2$. The range is checked below $0.9L^2$, and the same error bound applies. All singleton gaps are strictly negative. These estimates apply to every completion of a fixed tree and four split masks, even though the shifts can change the stationary masses in the singleton columns.

A positive inactive gap permits a profitable inward direction. With all gaps negative, the only feasible directions of zero derivative lie in the face, where the curvature is strictly negative. This proves that a candidate gives exactly one ESS if all split gaps are negative and none otherwise.

### Counting labeled supports

The routine `singleton_table` enumerates the $\binom{16}{4}=1{,}820$ unordered sets of four labeled split columns. It records their multiplicities by sorted tuple of masks. There are 292 such tuples. Permuting labels within each mask type carries any one set to any other of the same type, so the number of singleton completions is constant within each class.

Fix such a set $F$ and write $I_c$ for the rows retained in column $c$. The number of completions is

$$[z_0^2z_1^2z_2^2z_3^3z_4^3]\prod_{c\notin F}\left(\sum_{i\in I_c}z_i\right).$$

Each factor chooses the row of a particular labeled column. Split the 12 factors into two groups of six. For each group, `poly` starts with coefficient one at the zero vector and multiplies by one factor at a time. It encodes an exponent vector $a$ by $\sum_i4^i a_i$. Discarding terms with $a_i>q_i$ is exact because exponents can only increase. All retained digits fit in base four. Subtracting a retained code from $\sum_i4^i q_i$ gives the complementary exponents without borrowing. The dot product of complementary coefficients counts the assignments. Every class has a positive count.

For each tree, enumerate an ordered mask tuple with the mask on each edge retaining both endpoints. Discard tuples whose sorted key is absent from the table. For a key occurring $b$ times in the enumeration of labeled sets, let $k_m$ count its copies of mask $m$. The number of placements on the tree is $b\prod_m k_m!$ because the labels within each mask can be bijected to their assigned edges in any order. Multiply by the completion count for that key. The split columns of a support recover its labeled tree and all other cells recover its singleton assignment, so there is no duplication.

There are 8,199 feasible combinations of a tree and its ordered split masks. The verifier counts their labeled placements and completions by the number of positive inactive gaps. Only the first row contributes to the lower bound.

| Positive inactive gaps | Labeled split placements | Completed supports |
| ---: | ---: | ---: |
| 0 | 68,941 | 578,104,072 |
| 1 | 4,177 | 33,399,320 |
| 2 | 0 | 0 |
| Total | 73,118 | 611,503,392 |

### Direct integer checks on the matrix

For each of the 16 first-block trees we work directly with the eighteen active cells, one per group, with $F$ the identity and $A'$ the principal submatrix on the support. For each of the 125 second-block trees, the verifier finds one actual completion of a passing placement by assigning the singleton columns recursively. It solves for the distribution as follows.

Group the singleton cells of each row together and leave the eight split cells separate. This gives thirteen groups. For group totals $y$, put $F_{ig}=6/|g|$ on group $g$ and zero elsewhere. The distribution with equal masses in each group is $Fy/6$. Within a singleton group the terms depending on redistributing its fixed total are $2\sum u_i x_i-M\sum x_i^2$. Completing the square shifts the equal allocation by $(u_i-\bar u_g)/M$ at each cell. The gain on the affine space is independent of the group totals, so solving for those totals uses $A'=F^T(A_2)_{SS}F$.

With $b$ the last group, let $E$ have columns $e_i-e_b$ for all other groups. Write $y=e_b+Ev$. The system is

$$Hv=E^TA'e_b,\qquad H=-E^TA'E.$$

Bareiss elimination updates the upper triangle and augmented column by two by two determinants divided by the preceding leading minor, initially one. By the bordered minor identity the pivots are the leading minors. Positive pivots verify positive definiteness and every division checks its remainder. Back substitution recovers $(\det H)y$. In the first block this already gives the desired vector on the support. In the second block restoring the within-group shifts gives $z=6M(\det H)x$. The code checks the sum and exact support, equality of active entries of the block matrix times $z$ and strict inequality at every inactive cell.

### Combined representatives

Before combining blocks the verifier divides each vector and its active payoff by their common greatest divisor. Write $z_1,z_2$ for the integer vectors of two representatives with unnormalized active payoffs $-u,-v$. Then $z=(vz_1,uz_2)$ has equal active payoffs $-uv$. After normalization this is the unique split derived above. The code computes $A(z_1,0)$ and $A(0,z_2)$ once per representative and combines them by linearity. For every one of the $16\cdot125$ pairs it checks positivity on 38 coordinates, equality of the active payoffs and all 57 strict inactive inequalities.

For completeness, strict curvature on the combined face also follows directly. Using normalized distributions $x,y$ and values $-a,-b$, write any tangent vector as $(p+\alpha x,q-\alpha y)$ with $p,q$ of sum zero on their respective supports. Stationarity cancels both cross terms, leaving $p^TA_1p+q^TA_2q-(a+b)\alpha^2$, strictly negative for any nonzero tangent vector. This gives uniqueness of the stationary solution on every combined support. The two supports are recovered by intersection with the blocks, so the exact count is

$$76{,}143{,}744\cdot578{,}104{,}072=44{,}019{,}008{,}463{,}725{,}568.$$

## Geometry for the upper bound

Now $A$ is arbitrary and symmetric. Write $Q(v)=v^TAv$. On the support face of a strict local maximum the first derivative in every tangent direction is zero and $Q$ is negative definite on that tangent space. Otherwise there is a flat or upward curving line. Strict concavity on the face precludes any other local maximum there, even on its boundary. Thus supports are unique and incomparable. For distinct maxima $x,y$ we also have $Q(y-x)>0$, since a quadratic with strict local maxima at both ends of a segment must curve upward.

Use the complements of supports as members of an antichain. A link at $P$ keeps members containing $P$ and removes $P$ from each. The points are still strict maxima on the simplex with the coordinates of $P$ fixed to zero. Taking subfamilies is always allowed. Restricting the available vertices for missing sets does not require any more coordinates to be fixed to zero.

### Ordering and separation

Call a family ordered if the points can be ordered so every nonempty positive combination of forward displacements has positive $Q$. This property passes to subfamilies and links since the same displacements are used. A singleton member makes the family ordered. Indeed, if there is another point, $Q$ on the sum-zero space has a positive direction and is negative definite on the codimension-one subspace tangent to that singleton's facet. Completing the square gives coordinates $Q=s^2-\|u\|^2$. Use a common origin and order by $s$. For every forward difference $s>\|u\|$, a condition preserved by positive combinations. Families of size at most one need no comparison.

Fix an interior point $y$ in the order, with missing set $S$. Every other point $x$ has positive total mass on $S$ by incomparability. Restrict $x-y$ to $S$ and divide by that mass to get a probability vector. The convex hull of the earlier vectors is disjoint from that of the later vectors. Otherwise subtract the earlier convex combination of the full normalized displacements from the later one. The result has positive $Q$ by the order, yet vanishes on $S$ and is tangent at $y$.

Strictly separate the two compact convex hulls, for example by the perpendicular bisector of a shortest segment joining them. Since the vectors have sum one, absorb the threshold into the linear functional. It is positive on earlier vectors and negative on later ones. Partition $S$ into $B,C$ by putting positive coefficients in $B$, negative coefficients in $C$ and assigning zeros arbitrarily. Both parts are nonempty. No earlier member contains $B$ and no later member contains $C$. At the first point take $B$ empty, $C=S$, and at the last take the reverse, using incomparability.

In particular singletons must be endpoints. Every link has at most two singleton members, so linking at one vertex shows the graph of pair members has maximum degree two. An interior pair has one vertex entering, absent from all earlier members, and one leaving, absent from all later members. If there is a singleton, reverse the order if necessary to put it first. The earliest edge of a hypothetical cycle is interior because a singleton precedes it and the rest of the cycle follows it. The other cycle edge at its leaving vertex would then occur later, a contradiction. Thus the pair graph is a forest in that case.

## Counting by weight

Put $N=95$. At depth $p=|P|$ assign each residual member of size $s$ the integer weight

$$W(p,s)=\frac{N!\,s!}{(p+s)!},\qquad 1\le s<N-p.$$

Initially every member has weight $N!$. For $s\ge2$ the identity $sW(p+1,s-1)=W(p,s)$ counts its weight by summing over all its vertex links.

The tables count members of size at least two on $m$ available vertices. For a fixed pair count $e$ we bound their total weight. The ordered table returns all such bounds indexed by $e$, and the general table returns their maximum, using the reduced weights at depths 44 through 49 defined below. Only realizable cases need to be covered. For $m<2$ or $p\ge N-2$ the weight is zero. Otherwise we include $eW(p,2)$ directly. All recursive links increase $p$ and decrease $m$.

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

The routine `occurrences` caches this bound by depth, vertex count and exchange count. The ordered table also applies a vertex bound. At a vertex of pair degree $g$, the link of larger members avoids the $g$ neighbors. The incident pairs supply $g$ singleton witnesses. The order passes down even if $g=0$, so the score is the maximum entry of `ordered(p+1,m-1-g,g)`. Sum these scores by the degree calculation below, using this vertex bound alone at depths outside $40\le p\le53$ and the smaller of the vertex and occurrence bounds at $40\le p\le53$. This saves work at shallow depths.

### Retaining forbidden edges across several links

The routine `general(p,f)` counts weight on all $m=N-p$ remaining vertices. Besides the graph $G$ of actual pairs, keep a simple graph $F$ of $f$ forbidden pairs. It has two properties.

1. No current member contains an edge of $F$.
2. The link at either endpoint of each edge of $F$ is ordered.

Initially $F$ is empty. We discard it outside depths 44 through 50, which only weakens the requirements. The graphs are disjoint, so $e=|G|\le\min(m,\binom m2-f)$. For $m=3$ only pairs can contribute. Otherwise, for each vertex $v$ let $g,j$ be its degrees in $G,F$, respectively. To bound the contribution from larger members take their link at $v$.

* If $g>0$, the incident pairs become singleton witnesses. If $g=0$ and $j>0$, the second property of $F$ supplies the order. In both cases the larger members in this link avoid all $g+j$ neighbors by incomparability or the first property. Use the maximum of `ordered(p+1,m-1-g-j,g)` after the adjustment below. No forbidden edges need to be passed to this ordered calculation.
* If $g=j=0$, use the general child bound, called `free` in the code. All edges of $G\cup F$ survive the link. The old prohibitions still hold and incomparability forbids every actual pair in a larger member. Each endpoint of an edge of $G$ had an ordered link because that link included a singleton. For an endpoint of an edge of $F$ we already had an ordered link. Linking there and at $v$ commutes, and an order passes to subfamilies and links. This proves the second property for the whole union.

At depths 43 through 48 pass just $G$ to the free child using `general(p+1,e)`. At depth 49 pass $G\cup F$ using `general(p+1,e+f)`. Elsewhere the child discards the graph. Thus when $f>0$ use $J=2$ at depths 44 through 49 and $J=4$ at depth 50. Otherwise use $J=0$. We take `width` equal to $J+1$, allowing extra degrees even for $f<J$.

### Transferring weight between two orders of linking

For $p=43,\ldots,48$ use $\alpha_p=(8,27,32,23,16,10)/32$ respectively, except that at depth 45 with $e\le14$ use $38/32$. Elsewhere use zero. The incoming coefficient at depth 46 uses $f$ for this test, since this is exactly the preceding pair count. With $f=0$ the incoming term vanishes. The target bounded by `general(p,f)` counts pairs in full. For each member of size $s\ge3$, sum $W(p+1,s-1)$ over its vertices, multiplying a summand by $1-\alpha_{p-1}$ when that vertex has positive forbidden degree. This target is integral by the checked divisibility by 32 at child depths 45 through 50. The ordered table always bounds ordinary weight.

Call a vertex free if $g=j=0$. Use the child target for its link. At other vertices use the ordered child bound $x$ at pair index $k$. Put $Z=W(p+1,2)$. Write $\beta=\alpha_{p-1}[j>0]$ and define

$$J_\beta(x,k)=(1-\min(1,\beta))x-\max(0,\beta-1)kZ.$$

If the actual ordinary child weight is $x_0$, then $kZ\le x_0\le x$, so $(1-\beta)x_0\le J_\beta(x,k)$. In particular the transfer of $38/32$ at depth 45 gives a negative coefficient at depth 46. We use the exact pair contribution as a lower bound there. All transfers are bookkeeping identities on finite sums, so individual terms may be negative.

A sufficient unrefined adjusted score $R_{gj}(k)$ is the ceiling of

$$ J_\beta(x,k) + \alpha_p[g>0](x-kZ). $$

The first term applies the current discount. The second compensates for the discounts taken inside free children. Fix a member $S$ of size $s\ge4$ where $\alpha_p>0$. A child discount requires first linking at a free $v\in S$ and then at $u\in S$ of positive forbidden degree in that child. Its forbidden graph is exactly $G$, so $g_u>0$ here. Each such discount equals $\alpha_p W(p+2,s-2)$. Linking first at $u$ adds

$$\alpha_p W(p+1,s-1)=(s-1)\alpha_p W(p+2,s-2),$$

enough for every choice of $v$. Triples become pairs and incur no child discount. Thus the two terms account separately for incoming and outgoing transfers, including when both degrees are positive. At fixed $k$ this score is nondecreasing in $x$, so the ordered upper bound suffices. The function `adjusted` uses one ceiling on the net adjustment. The refinement below can reduce the second term by bounding the number of free choices for $v$.

In the coarse calculation we may use $38/32$ for the outgoing compensation at depth 45 regardless of $e$, since this only increases the payment. In the refined calculation a negative isolate-count argument flags this larger rate. Here $e\le14$ forces $c\ge50-28>0$.

If a free vertex has a known ordered link, we may also use its ordinary ordered bound since its incoming discount vanishes. If the current family itself is ordered, its ordinary ordered bound covers its target. This proves the induction step once the vertex scores are summed.

### Allocating vertex degrees

Write $B_{gj}$ for `free` if $g=j=0$ and for $\max_k R_{gj}(k)$ otherwise in the general calculation. In the ordered calculation use the original child scores. The degree calculation applies both here and in the ordered recursion with $f=J=0$.

If $u$ vertices have actual degree two then the numbers of vertices of degrees zero, one and two are $m-2e+u$, $2e-2u$ and $u$. We have $\max(0,2e-m)\le u\le e$. A nonempty forest has at least two leaves, reducing the upper endpoint to $e-1$. The same reduction applies to any simple graph with one or two edges.

For integers $r,d$ with $d>0$ put $H_g=\max_j(dB_{gj}-rj)$ over the allowed range $0\le j\le J$. Since the forbidden degrees sum to $2f$, the weight beyond pairs is bounded by

$$\left\lfloor\frac{(m-2e)H_0+2eH_1+u(H_0-2H_1+H_2)+2fr}{d}\right\rfloor.$$

Take the larger endpoint value in $u$. For $f>0$ the function `allocation` tries the three slopes $(B_{gJ}-B_{g0})/J$ for $r/d$ and takes the smallest bound. When $f=0$, only $j=0$ is possible and no slope is needed. Each choice is valid separately. The ordered table uses $f=0$ and the same degree calculation.

## A sign restriction on triples

The additional bound in `sharp` is used at depths 43 through 50 with $m=N-p$ and $e\ge3$. We work in the current simplex after linking, so a pair or triple means a residual missing set. Call vertices incident to the pair graph $G$ nonisolates. Only the counted members are needed here.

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

Put $Z=W(p+1,2)$. With no leaves take $t=Z$, otherwise $t=\lfloor17Z/20\rfloor$. For $f=0$ use $w=0$. Otherwise try $w=\lfloor iZ/20\rfloor$. For $v$ the previous depth's ordinary transfer numerator (using 32 at depth 45), try $i=5v,7v,10v,12v$ if $v>0$, or $i=11$ otherwise. At depth 46 with $1\le f\le20$ instead try $145,170,190,210,240,270$. Each price is valid separately.

### Limiting the compensation by exchanges

At a nonisolate $u$ with $g=1$ or $2$, write $r=r_u$, $k=k_u$, and let $d$ be the number of exceptional triples through it. The rank argument supplies a set of at most $r+1$ vertices containing every possible nonexceptional partner and **all isolates**. This holds even when the partner count is zero, since the cap was truncated at zero. In particular the set contains every free vertex. Keep the entire set for this argument, even if some isolates are unavailable in the child.

The $k-d$ nonexceptional triples yield pair members of that ordered link. The $g$ singleton witnesses occupy endpoints, so at least $k-d+g-2$ of these pairs are interior. Select all such interior pairs for exchanges. Each lies entirely in the partner set. Every child member of size at least three can contain at most

$$r+1-(k-d+g-2)=r+d+3-g-k$$

vertices from that set. Indeed, within the set omit the entering vertices initially and replace each leaving vertex by its entering vertex in order. The same argument as for the ordered table works with only these selected pairs. At every position the intersection with the partner set must fit the current slots. This also covers a negative lower bound on the number of exchanges.

For a degree-two vertex let $d'$ count its incident triples exceptional at some leaf. At degree one put $d'=0$. Each leaf endpoint accounts for at most two such degree-two incidences, so $\sum d'\le2a$. Write $R=r+d+d'$, using this additional allowance for the path estimate below. We have $k\le R$ by the forest bound. For a parent member of size $s\ge4$ the fraction of its $s-1$ other vertices that are free is at most

$$\eta_g(R,k)=\min(3,c,R+3-g-k)/3.$$

Here $c=m-e-a/2$ counts all isolates, including all free vertices. Consequently in the adjusted score we may multiply the compensation term by $\eta_g(R,k)$ before taking the ceiling. This pays for all the free choices in the two-link calculation. Further estimates below bound the same term. We allow $R$ to stop at $m+2$. Since $k\le m-1-g$, at $R=m+2$ we have $R+3-g-k\ge6$ and only the global isolate count is used below. If this truncation is used, $R-r\le d+d'$ still holds.

### Pricing sides by their numbers of isolates

Fix the ordered child at a nonisolate $u$ of the parent pair graph. Write $Y=x-kZ$ for its weight beyond pairs, first using actual weight for $x$. A child member $T$ of size $s\ge3$ with $r$ parent isolates requires compensation at most $\alpha_p(r/s)W(p+1,s)$. Indeed only free vertices can induce a discount in the opposite order, and a particular choice costs $\alpha_p W(p+2,s-1)$. Let $B_*$ be six times the weight to be compensated before multiplication by $\alpha_p$. The exchange bound gives $B_*\le 6\eta_g(R,k)Y$.

We can also count the compensation one isolate at a time. Put $m=N-p$. In the ordered link at $u$ there are at most $m-1-g-j$ available vertices. For a particular parent isolate $v$ still available, take just the members of size at least three containing $v$, then remove $v$. The resulting family is ordered by inheritance, has sizes at least two and uses at most $m-2-g-j$ vertices. Its ordinary weight is exactly the sum of $W(p+1,s)/s=W(p+2,s-1)$ over these members before removal. We may omit all singleton witnesses. An unavailable isolate contributes zero. Thus

$$B_*\le 6c\max\big(\texttt{ordered}(p+2,m-2-g-j,0)\big).$$

The two possible orders of linking need no extra multiplicity here. Each occurrence is indexed by the choice of $v$ and the child member that contains it.

### Counting isolate subsets during exchanges

For a third bound let $L=\min(c,R+3-g-k)$. When $L=0$ no compensation is needed. We use the following calculation for $1\le L\le5$ and also with $L=c\le16$ when the slot argument is unrestricted. In the exchange argument the partner set includes every isolate. Thus at most $L$ isolates are present in the current set at any step. Each isolate is present over at most one interval of steps, since it enters at most once, leaves at most once and cannot reenter after leaving.

Use the universe of $M'=N-p-2$ vertices obtained by removing $u$ and one of its pair neighbors. All $c$ isolates remain. Every child member of size at least three lies in this universe by incomparability. Separate it into its first and last sides by the ordered argument. A side with $a'$ isolates and $b'$ others has type $(a',b')$. Each first side occurs for the first time as a subset here and each last side occurs for the last time. This includes an empty side at an endpoint. We use the same capacity $n(a',b')$ in either direction.

* If $a'=0$ use $\binom{M'-c}{b'}$.
* If $(a',b')=(1,0)$ use $L$. A singleton first side cannot have entered at a preceding selected pair, as the pair would contain it. Thus it was present initially. The reverse argument uses the final set.
* For the remaining types use

$$n(a',b')=\left(\binom L{a'}+(c-L)\binom{L-1}{a'-1}\right)\binom{M'-c}{b'}.$$

Indeed order the isolates by the start of their presence intervals, breaking ties arbitrarily. For a co-occurring subset, all earlier elements are present when the last one starts. Subsets drawn from the first $L$ isolates have the first binomial bound. Each later isolate is last for at most $\binom{L-1}{a'-1}$ choices. Allow arbitrary choices among the other vertices. This proves the displayed bound even if some isolates never occur in a member.

For $d=2,3,4$ if $L<6$, or $d=3,4$ otherwise, pay $dY$ toward $B_*$, independently of the exceptional count denoted by $d$ earlier. For a member of size $s$ with $r$ isolates it remains to pay at most the positive part of $(6r/s-d)W(p+1,s)$. For two side types $(a',b'),(u',v')$ put $r=a'+u'$ and $s=r+b'+v'$. Whenever $r\le L$, $b'+v'\le M'-c$, $s\ge3$ and $6r>ds$, the routine `limited` constructs nonnegative prices satisfying

$$y_{a'b'}+y_{u'v'}\ge\left\lceil(6r-ds)W(p+1,s)/s\right\rceil.$$

A positive deficit implies $b'+v'<(6-d)L/d$, which explains the cutoff in the code. Process types in decreasing lexicographic order of $(n(a',b'),a',b')$. Set each price to the smallest nonnegative integer that covers the constraints with previously priced types and with itself. Each required inequality is checked when the later price is chosen. The two directions of occurrence give

$$B_*\le dY+2\sum_{a',b'}n(a',b')y_{a'b'}.$$

### Separating triples when few isolates fit

For $1\le L\le4$ we use one more bound on $B_*$. In the ordered child select $\max(0,k+g-2)$ interior pairs from all its pairs, independently of the partner set used above. The number of slots is

$$K=m-1-g-j-\max(0,k+g-2).$$

There are at most $\max(0,2K-4)$ child triples. None fits for $K<3$. Otherwise at most $2K$ first and last slot occurrences are available among large members, meaning members of size at least three. If there are at least two large members, the first and last together consume at least six of these occurrences. Every intervening triple consumes at least one more since one of its separating sides is a singleton. Even if both ends are triples, this leaves at most $2K-6+2$ triples in total. With at most one large member the same bound holds.

Put $T=\min(Y,\max(0,2K-4)W(p+1,3))$. At most $L$ isolates occur per large member. The free fraction is at most $L/3$ on triples and $L/4$ on other large members. Increasing the triple weight to $T$ can only increase this bound. Thus

$$B_*\le 6(LT/3+L(Y-T)/4)=L(3Y+T)/2.$$

The verifier rounds this estimate upward before taking the minimum. It is nondecreasing in $Y$.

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

### Pricing the isolate fraction directly

Write $w_s=W(p+1,s)$, $n=m-1-g-j$, $h=\max(0,k+g-2)$, $K=n-h$ and $D_i=\binom Ki+h\binom{K-1}{i-1}$ for $i\ge2$. For $K\ge3$, $1\le L\le4$ and $c\le10$ we bound $20B_*$ directly. A child member of size $s$ with $r$ isolates needs at most $120(r/s)w_s$. First and last charges use the earlier occurrence convention among large members. Use all interior pair exchanges when bounding occurrences. Their count $h'\ge h$ gives at most $K$ slots and at most $D_i$ possible subsets, since adding exchanges only removes possibilities at every position.

In each direction the number of possible pairs of isolates is at most $I=\binom L2+(c-L)(L-1)$ by the interval argument. Pairs meeting at least one isolate are bounded by

$$M_0=\min(c(K-1)+Lh,\ c(m-1-g)).$$

The first estimate follows from the preceding one-isolate calculation with at most $L$ isolates present at every step. Replacing $h'$ by $h$ is safe since $L\le c$. The second simply counts arbitrary other vertices. When the unrestricted slot argument is used, $L=c$ here.

Use singleton price $S=40w_3-60w_4$ and pair price $b=24Lw_5$, raised to $30w_4$ on pairs meeting an isolate. Add $40w_3$ on each pair of isolates. These prices are nonnegative with $30w_4\ge b$ and $S\ge120w_4$, by $w_{s+1}/w_s=(s+1)/(p+s+2)$ and $p\ge43$.

* A triple with a singleton side uses that slot and all three pair charges, as in the one-isolate count. One isolate gives at least two raised pair prices. A second adds an isolate pair. Three give three isolate pairs. This pays at least $40rw_3$ in every case.
* For $s\ge4$ a singleton side alone suffices. An empty side provides all singleton charges. With at least two large members use full singleton charges at both ends. Each end needs at most one singleton price plus the pair payments above. Thus we may save two singleton prices at each end, giving $(2K-4)S$. Even a single large member is covered since $K\ge3$. The verifier allows another $120w_4$ of slack.
* With two sides of size two, a pair containing one isolate pays $30w_4$, and a pair of isolates pays at least $60w_4$. With smaller side two and $s\ge5$, its price $b$ suffices.
* If both sides have size at least three, the ordinary prices $t_i$ for $i\ge3$ already cover $2w_s$ because $U(s,a,i)=0$ for $i<3$. Multiplying the ordinary capacity sum for these indices by $20L$ therefore suffices since $s\ge6$.

This gives a budget

$$(2K-4)S+120w_4+80Iw_3+2(D_2 b+M_0(30w_4-b))+20L\sum_{i\ge3}D_it_i.$$

Alternatively set $b'=24w_5$ keeping the raised price unchanged. It still covers a size-two side for $s\ge6$ since $20Lw_6\le b'$. At size five the only deficit occurs when the pair is disjoint from the isolates and the opposite triple contains at least two isolates. Charge that triple $b-b'$ extra. There are at most $I(m-3)$ such triple occurrences per direction by choosing two isolates and then a third vertex in the available universe. Thus we can deduct the positive part of $2(b-b')(D_2-M_0-I(m-3))$. Divide by 20 and round up.

### Combining the transfer estimates

Use the least available estimate for $B_*$. All these upper estimates are nondecreasing in $Y$. Write $A_0=32\alpha_p[g>0]$, $B_0=32\beta$, and let $l=\min(3,L)$, using $l=3$ for the unrefined estimate. The actual compensation quantity satisfies $B_*\le 2lY$. When $B_0>32$, the negative term $-(B_0-32)Y/32$ omitted in $J_\beta$ can therefore pay for part of the compensation. Use

$$A'=\max(0,A_0-\lfloor 3\max(0,B_0-32)/\max(1,l)\rfloor).$$

For $l=0$ there is no compensation. In other cases the deduction times $B_*/192$ is at most the omitted amount in absolute value. The score $R_{gj}(k,R)$ is the ceiling of $J_\beta(x,k)+A'B_*/192$ with the upper estimates substituted. The code uses `units` equal to 6 as a sentinel for no local restriction before taking the minimum with $c$. The default $c=60$ also skips the parent restrictions.

### Pair occurrences forbidden by the parent

This refinement is used only at depths 43 through 48 in `ranked`. Fix a nonisolate $u$ of degrees $g,j$ as above. In its child put

$$n=m-1-g-j,\qquad h=\max(0,k+g-2),\qquad K=n-h.$$

Select exactly $h$ interior pairs, allowing exceptional triples this time. Work only when $K\ge4$. In this range the verifier checks that the ordered score $x$ equals $kZ$ plus the occurrence bound. The remaining edges of the parent graph $G$ cannot occur as subsets of any large child member, by incomparability. Removing the $g+j$ excluded neighbors destroys at most $2(g+j)$ edges of $G$, after which $u$ is isolated. At least $e-2(g+j)$ edges remain.

Some of these forbidden pairs may already be absent from the list of $D_2$ possibilities. Both endpoints of any absent pair must participate in the selected exchanges. Indeed a vertex outside the exchanges is permanently present and every vertex is present at some step. There are at most $2h$ participating vertices. Moreover all participants from nonexceptional triples belong to the partner set. At most $r+1-c$ of that set are nonisolates, because all $c$ isolates belong to it. The exceptional exchanges add at most $2d$ more nonisolates. As $G$ has maximum degree two, the number of absent edges is at most

$$\min(2h,r+1-c+2d).$$

This loss of forbidden pairs is separate from the earlier saving of $\lceil h/2\rceil$ first occurrences and as many last occurrences. In that proof any uncharged pairs actually seen in large members cannot be edges of $G$. In each unused group of $K-1$ pairs about a leaving or entering vertex, at most two belong to $G$, leaving at least one other pair because $K\ge4$. Thus both deductions apply together.

For the actual rank $R=\min(m+2,r+d+d')$, write $s_0=\min(6,R+3-g-k)$. This is the argument `units` before taking its minimum with $c$. Put

$$D_0=\begin{cases}
2h & s_0=6,\\
\min(2h,\max(0,k+s_0+g-2-c)) & s_0<6.
\end{cases}$$

In the second branch there was no truncation and $k+s_0+g-2=R+1\ge r+d+1$, so at most $D_0+d$ edges are absent. The first branch is valid even without the $d$. Since $e=m-c-a/2$, the code's deduction of

$$L_0=\max(0,m-c-2(g+j)-D_0)$$

pairs overestimates the number we can certainly deduct by at most $a/2+d$. In `adjusted` we substitute

$$x'=\max(kZ+W(p+1,3),x-L_0t_2)$$

where $t_2$ is the child pair price. The maximum retains the case of at most one large member. Reducing $L_0$ to a valid deduction would increase $x'$ by at most $(a/2+d)t_2$.

To account for this difference let $\tau=\lfloor Z/64\rfloor$. Raising $x'$ by one integer unit raises the minimum bound on $B_*$ by at most six. In the rounded triple formula the increment is at most $2L$ for $L\le3$. For $L=4$ that candidate is always at least $6Y$ and can be ignored. Taking minima preserves this property. The slope of $J_\beta$ is at most one. Thus before the final ceiling the increase per lost pair is at most $(1+38/32)t_2\le\tau$, checked in the verifier. Since $\tau$ is integral, adding $(a/2+d)\tau$ to the rounded score suffices. We add this correction in the sum over vertices below. When no deduction is made the same correction is harmless.

### A second exchange deduction

Independently of forbidden pairs, for $K\ge4$ and at least two large members, at least $2h-2(2K-4)$ possible pairs have no charged first occurrence. The reverse order gives the same last-occurrence deduction. Use the larger of this and the previous deduction including parent pairs.

Use the $K$ slots for exactly $h$ exchanges. In each slot compress the sequence of occupants to those appearing in large members, keeping one placeholder if none appears. Each retained occupant can be kept throughout gaps up to the next retained occupant, with the first present from the start. This preserves every large member at its position. Each transition still exchanges a single occupant. Each omitted transition reduces the pair capacity by $K-1\ge2$, so it suffices to prove the estimate for the remaining transitions. Every entering occupant now appears in a large member after entry. It cannot be the singleton first side at its first such member because it entered at an actual pair in the original list before that member.

Group the entering occupants by first large use. For a group of size $d$ at a member of size $s$, at least $d(s-1)-\binom d2$ pairs have their first large use there. Additionally, for each two group entrants in chronological order, the earlier one was present when the later entered. Its pair with the displaced occupant was destroyed unused. These $\binom d2$ pairs are distinct across all groups, since a displaced occupant never returns and each destruction singles out the other occupant. At most $d$ of the first-use pairs are charged, by the singleton-side exclusion or because a larger first side charges at most one pair. No group begins at the first large member of the compressed list. Thus at least $d(s-2)$ pairs are uncharged. For $s=3$ the shortfall from $2d$ is at most two, even if $d=3$, since then at most one pair was charged. There are at most $2K-4$ triples. This proves the estimate. The code takes the minimum of the two resulting bounds on $x$, retaining the one-member case in each.

### When all exchanges lie on one path

For $g=2$ and $R=k$, the $k$ pair edges form a single path if $k>0$. Indeed truncation at $m+2$ is impossible in this case, $k\le r+d$, and $R=r+d+d'$, so $d'=0$. Each exceptional triple through this vertex must be exceptional at an isolate, hence has at least one other vertex in the partner pool. The pool together with at most $d$ more vertices thus contains all edges and has at most $r+1+d=k+1$ vertices. A forest of maximum degree two with $k$ edges needs at least $k+1$ vertices, proving the assertion. All its pairs are interior. Thus each large member uses at most one vertex of this path, by the exchange argument within its vertices. When $k=0$ designate any one available vertex instead. In both cases there are $K-1$ outside vertices.

For $K\ge4$, price in doubled weight units. Use $2w_3$ for a singleton, $b=2w_5$ for a pair, an additional $2(w_4-b)$ for an outside pair and the original prices $t_i$ for $i\ge3$. A member with a singleton or empty side is covered. As before we can deduct two singleton charges per end when there are at least two large members. A two plus two split has at least one outside pair and therefore receives at least $2w_4$. A split with smaller side two and total size at least five receives at least $2w_5$. The remaining splits need only prices of index at least three. In this calculation an empty side supplies all singleton charges. Each end uses at least three of these and needs at most one to cover its own weight. A single large member is covered by the same bound since $K\ge4$. Hence the ordinary weight beyond pairs is at most

$$(2K-4)w_3+D_2b+2(w_4-b)\binom{K-1}2+\sum_{i\ge3}D_it_i.$$

Alternatively replace $b$ throughout by $b'=2w_6$ when $K\ge6$, or zero otherwise. At size five a pair meeting the path leaves an outside triple opposite it. Price that triple an additional $b-b'$, at total ordinary cost at most $(b-b')\binom{K-1}3$. An outside pair itself still pays enough at size five since $2w_4-b'\ge2w_5$. This explains the saving in `adjusted`. Both estimates are independent of the parent-edge deductions, so take the minimum.

### Maximizing over ranks

For each $R$ let $P_g(R)$ maximize $R_{gj}(k,R)+wj$ over allowed $j,k$ with $k\le R$. The routine `prefixes` first forms prefix maxima with $s_0=6$. This suffices whenever $k\le R-g-3$, since then $R+3-g-k\ge6$. It recomputes the remaining indices from $\max(0,R-g-2)$ through $R$ within the available row, using $s_0=R+3-g-k$ and then $\min(c,s_0)$ for the isolate estimates. Processing $R$ in descending order preserves the shorter prefix until used. At depths with no outgoing transfer the prefix maxima alone suffice. All actual ranks satisfy $r\ge c-1$ since all isolates belong to the partner pool. The implementation extends the value at $\max(0,c-1)$ constantly to lower ranks before the backward sweep. Those ranks can occur in formal baselines, where only monotonicity is needed.

Finally use

$$V_g(r)=\max_{r\le R\le m+2}\{P_g(R)-t(R-r)\}.$$

A backward sweep takes the maximum of $P_g(r)$ and $V_g(r+1)-t$ where the latter exists. If the required contribution at the vertex is $X$, this gives $V_g(r)\ge X+wj-t(d+d')-(a/2+d)\tau$. If $r+d+d'>m+2$, use $R=m+2$. Indeed $k\le m-2-g-j$ by the forest bound on all child pairs, so the slot argument is still six, the coarser $2h$ bound still applies and the subtraction is no larger. The sum of these exceptional incidence counts $d$ is at most $3a+4D$ by the same endpoint count above, including exceptions at vertices whose total triple count is already within their cap.

With no leaves, `cycle_charge` maximizes $\sum_v V_2(r_v)$ by a short recurrence for each $h$. First use the formal baseline $n_l=l+1$ at every rank, even where the last rank must saturate. The negative cap is then $m-3-l$ and the nonnegative cap at rank $u$ is $\max(0,c-1+\min(h,\max(0,u-2)))$. A saturation at $l$ raises the negative cap by one. It changes the count $|\{l:n_l<u\}|$ only for $u=l+1$, if that rank exists, giving new cap $\max(0,c-1+l)$. Thus the two changes in $V_2$ give an additive gain $g_l$, with no overlap between different indices.

Let $A_l$ be the best total gain through rank $l$, starting with $A_{-1}=A_0=0$. Skipping $l$ gives $A_{l-1}$, while taking it gives $A_{l-2}+g_l$ because consecutive saturations are forbidden. Exclude the second option at $1$ and $P-1$ and the first option at $l=P$. The variables `prev,curr` store consecutive optima. Maximizing the baseline plus the final gain over $h$ covers all cycle cases.

With four or more leaves and $a>e/2$, `leaf_caps` uses only the largest $h$ satisfying $\min(2P,P+b)\ge e$ and either $h=0$ or $n_h\le P$, where $P=a+b-h$. Both tests become harder as $h$ increases. To see why this suffices, allow the $a$ leaves to occupy any ranks across the two lists. Increase the formal number of negatives from $k-1$ to $k$ and write $P=a+b-k$ for the new number of nonnegatives. The old negative caps stay fixed because their formula is $\max(0,m-2-n_l)$. The first $P$ nonnegative caps cannot decrease since their counts of eligible negatives can only rise. The discarded last nonnegative has cap at most $\max(0,c+k-2)$. The new negative has cap

$$\max(0,m-2-n_k)\ge\max(0,m-2-P)=\max(0,c+k-2).$$

Assign the discarded rank's degree to the new rank. The code checks that both arrays $V_1,V_2$ are nondecreasing, so this change cannot lower the sum. Repeating proves the reduction without assuming the final sign pattern is realizable. For the resulting combined list, sum $V_2$ and add the $a$ largest differences $V_1(r)-V_2(r)$, even if some are negative. This maximizes over assignments of exactly $a$ leaves. Write `part` for this last maximization on a given list.

### Two leaves

Here $a=2$, $a+b=e+1$, and there are $P=e+1-h$ nonnegatives. Among the first $l\ge2$ negatives there are at least $2l-2$ incidences. Thus we can start with $n_l=l-1$ and $n_1=1$. Call equality in the neighbor bound for $l\ge2$ a saturation. It requires both leaves in the prefix and uses up both degrees of each of the $l-1$ neighbors. If another negative follows, it must have degree two and need two new neighbors. Consequently consecutive saturations are impossible. At every nonsaturation with $l\ge2$ we may raise $n_l$ by one. These choices keep the list nondecreasing.

The condition $h-1\le P$ gives $h\le h_*=\lfloor(e+2)/2\rfloor$. It suffices to try $h_*$ and $h_*-1$. For any smaller count extend the formal list one rank at a time to $h_*-1$, using the raised bound $n_l=l$ at each new rank $l\ge2$. This introduces no consecutive saturations. Each new bound fits since $l\le e+1-l$. As in the previous rank argument, replacing the last nonnegative by this negative cannot decrease the score, allowing an arbitrary assignment of the two leaves. We need no realizability of the extended lists.

For fixed $h$ the baseline negative caps are $m-2-\max(1,l-1)$. The nonnegative cap at rank $u$ is $\max(0,c-1+[u\ge2]\min(h,u))$. Raising $n_l$ from $l-1$ to $l$ lowers the negative cap by one and the cap at nonnegative rank $l$ by one if present, truncating at zero. These ranks are disjoint for different $l$. At an affected rank of baseline cap $r$, for either degree the loss is at least

$$\min_{g=1,2}\{V_g(r)-V_g(\max(0,r-1))\}.$$

Let $\delta_l$ sum these losses for index $l$. In `two_leaves`, `paid` is the least total loss through the current index ending in a nonsaturation, and `best` allows either ending. Starting both at zero before index 2, update simultaneously by

$$\mathrm{paid}'=\mathrm{best}+\delta_l,\qquad
\mathrm{best}'=\min(\mathrm{paid}',\mathrm{paid}).$$

This allows a saturation only after a nonsaturation, with the initial index unrestricted. Subtracting the minimum loss from `part` on the baseline caps gives an upper bound for every degree assignment. Take the larger of the two counts of negatives. For $4\le a\le e/2$, `many_leaves` follows the same argument with $P=e+a/2-h$. Use the baseline $n_l=\max(\lceil l/2\rceil,l-a/2)$. For $l\ge a$, equality at $l-a/2$ requires every leaf among the first $l$ negatives and exhausts both degrees of every neighbor. Thus consecutive saturations are impossible. Increasing this baseline by one at a nonsaturation lowers the negative cap by one and affects only nonnegative rank $l-a/2+1$ if present. Apply the same minimum-loss recurrence starting at $l=a$. The final count satisfies $h\le h_*=\lfloor(e+a)/2\rfloor$ by $h-a/2\le P$. It suffices to try $h_*,h_*-1$ because for every newly appended rank $l\le h_*-1$ we can use the baseline below $a$ and $l-a/2+1$ from $a$ onwards, both at most $e+a/2-l$. This again uses the monotone replacement argument. Write $H$ for the nonisolate score in each case.

### Summing the vertex bounds

An isolate with $j>0$ has an ordered link by inheritance. An isolate with positive diagonal also has an ordered link, even when $j=0$. For these use the ordered score plus $4(t+\tau)$ to cover possible exceptions. All other isolates have $j=0$ and can use the unrestricted score. Thus a common isolate bound is

$$I=\max\left(\mathrm{free},\max_{0\le j\le J}\left(4(t+\tau)+wj+\max_k R_{0j}(k)\right)\right).$$

On summing, the forbidden degrees contributed $2fw$. The subtractions at nonisolates are at most $(t+\tau)(3a+4D)+2at+(m-c)(a/2)\tau$, and the $D$ positive-diagonal isolates already supplied $4(t+\tau)D$. Hence the bound beyond pairs is

$$H+3a(t+\tau)+2at+(m-c)(a/2)\tau+cI-2fw.$$

For each degree count take the minimum of the price bounds from `charge_at` and the coarse bound below. The code may stop trying prices once the value including pairs is at most the running maximum, since further minimization cannot change that maximum. Add the pair weight, maximize over degree counts and include the ordered case with at most one positive eigenvalue. The initial running maximum in `sharp` includes the best bound already obtained for earlier pair counts in `general`. Including this value cannot change the final maximum. The routine `sharp` can skip a degree count if the sum of pair weight and $a\max_j B_{1j}+b\max_j B_{2j}+c\max_j B_{0j}$ is already covered by its running maximum. This coarse bound allows every vertex its best forbidden degree independently.

Finally `general` takes the smaller of the original degree bound and this refinement for each eligible pair count, then the maximum over pair counts. It skips the refinement when the original bound is already covered by an earlier count. All calls to child links increase depth, and the same-depth ordered case uses only the separate ordered recursion.

## Root calculation

A full-support maximum is unique by strict concavity. Otherwise remove the $b$ singleton members and their vertices. All other members avoid those vertices by incomparability. Use `general(0)` for $b=0$ and the maximum entry of `ordered(0,95-b,b)` with the retained witnesses for $b=1,2$. Divide by $95!$, round down and add $b$.

| Singletons | Bound including singletons |
| --- | ---: |
| 0 | 212,306,067,080,896,668,167,133,540 |
| 1 | 89,201,020,004,286,444,952,227,820 |
| 2 | 51,611,069,576,447,872,542,324,103 |

Before rounding the zero-singleton value is $3371274446816892561656542830282213961039/15879312792000$. Strict negative curvature on the support face and nonpositive inward derivatives suffice throughout. No strict inactive inequalities are assumed for this universal result.

## Credits

This proof and verifier adapt the supplied order-90 certificate (#1042), including its sign argument, parent-pair deductions and combined matrix tests. The first block follows #980. The second uses the order-50 masks from #986 and the mask-dependent construction of #998. The one-isolate calculation builds on #1044 and #1046. Other related finite results include #1043, #1041, #1038, #1037, #1036, #1035, #1034, #1033, #1030 and #1029. We also credit the earlier max-number-of-ess PRs.

The transfers and pricing by side composition build on #1026. The order-80 certificate (#1027) supplies the ordered exchanges, sign restriction and forest bounds used in the subsequent calculations. Other predecessors include #1028, #1025, #1024, #1023, #1021, #1020, #1019, #1018, #1017, #1016 and the restricted grid of #983.

The upper argument builds on the order-69 proof and verifier [#1013](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1013). Related finite results include order 68 [#1012](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1012), order 67 [#1011](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1011) and order 66 [#1010](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1010). The upper calculation adapts the order-67 proof and code for transfers and the slot argument. Related calculations include order 65 [#1008](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1008), order 64 [#1007](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1007), order 63 [#1006](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1006) and the order-61 proof and verifier [#1002](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1002). Related finite certificates include order 62 [#1005](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1005), order 60 [#1001](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1001), order 59 [#1000](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1000), order 58 [#999](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/999), order 57 [#998](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/998) and order 56 [#995](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/995).

The proof and verifier also draw on the order-53 certificate [#990](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/990), the order-51 work [#988](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/988) and the order-50 certificate [#986](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/986). The two-link adjustment builds on order 54 [#993](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/993) and order 55 [#994](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/994). The order-52 certificate [#987](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/987) addresses order 52. The order-49 certificate [#985](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/985) uses five rows and payoff adjustments. Earlier finite certificates include order 47 [#982](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/982) and order 46 [#981](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/981).

The grid construction follows [jaykobdetar #53](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/53). The margin estimate, tree classification, face checks and ordered exchange use [#957](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/957). The separation, subset prices and joint degree method build on [#958](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/958) and [#960](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/960). The incomplete grids use [#962](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/962) and [#964](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/964). The sign restriction comes from [#963](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/963), the first and last large member calculation from [#967](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/967) and the degree split from [#968](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/968).

The proof and verifier adapt the order 38 certificate [#970](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/970), the row reward and exchange savings of [#969](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/969), and the cycle profiles of [#972](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/972). The order-40 proof and verifier [#973](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/973) are a basis of the upper bound, including inherited orders, accumulated forbidden edges and leaf assignments by rank. Order 41 is treated in [#974](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/974). The order-42 certificate is [#975](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/975). The order-44 proof and verifier appear in [#978](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/978). Neighboring orders 43 and 45 appear in [#977](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/977) and [#980](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/980).

The proof builds on the grid and joint degree work in [#954](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/954) and [#953](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/953), the singleton forest argument in [#919](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/919), and the earlier link bounds in [#914](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/914). The finite series includes #879 for geometric exclusions, #881 for forbidden pairs, #883 for surviving edges, #888 for degree allocation and refinements in #889, #891, #893, #896, #899, #903, #905, #907, #909 and #911. Other finite constructions include #183, #272, #684 and #932. Related growth work includes [#996](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/996), #350, #380, #420, #445, #462, #483, #572, #592, #605, #613, #627, #637, #693, #736 and [#952](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/952).

## Cross-checks and replay

A separate check solved the ungrouped systems on all 125 second-block representative supports. Their normalized coordinates agreed exactly with the grouped solutions. A second check evaluated the full occurrence-price inequalities over all partition sizes for every cap from three through $94-p$ at depths 40 through 53.

Run `python -I run.py` on Python 3.12 with assertions enabled. The only inputs are the integer data in the script. The sole output line is

    {"interval": ["44019008463725568", "212306067080896668167133540"]}

With only `run.py` mounted read-only in `lts-biology-run:ba0c7bb96b07`, the network-disabled one-CPU replay took 7.25 seconds including startup. Its output matched `claim.json` byte for byte. Both `-O` and `-OO` exited with status 1 and empty stdout. A separate instrumented replay under the same limits on Python 3.12.16 used 0.62 CPU seconds and 15,772 KiB peak RSS through the lower calculation, and 7.10 CPU seconds and 111,772 KiB peak RSS through both calculations.
