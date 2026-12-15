# Finite ESS bounds for 47 strategies

For the [maximum ESS problem](https://lefttosolve.com/biology/p/max-number-of-ess), let $U_{47}$ be the maximum number of strict local maxima of $x^T A x$ on the probability simplex over rational symmetric matrices of order 47. We prove

$$158{,}842{,}296 \le U_{47} \le 2{,}231{,}856{,}018{,}358.$$

The lower endpoint is the exact number of ESSs of the game below. The verifier checks $158{,}842{,}296^{24}>15{,}120^{47}$. The upper endpoint applies to every real symmetric matrix, including games with inactive payoff ties. It reduces the Sperner bound $\binom{47}{23}=16{,}123{,}801{,}841{,}550$ by **86.158 percent** rounded to three decimal places. The exact value of $U_{47}$ remains open.

The construction uses thirteen columns of three cells and two columns of four. The verifier solves sixteen representative face problems and counts all their admissible placements by tracking connected components on four rows. The upper calculation uses sign restrictions at depths 20 through 24 and carries forbidden pairs from one depth to the next through depth 24. A two-state recurrence handles the choices on cycles.

For clarity, the equivalence with ESS holds even for inactive ties. For every feasible unit direction $v$ at $x$, expand the payoff change as $2t v^TAx+t^2 v^TAv$. Strict local maximality requires $v^TAx\le0$, with $v^TAv<0$ whenever equality holds. These are exactly the two ESS tests against a mutant $x+tv$ by symmetry. Conversely the feasible unit directions form a compact set. On a neighborhood of the zero-linear-term directions the quadratic term is negative. On the remaining compact set the linear term is bounded strictly below zero and the quadratic term is bounded above. Thus the tests imply strict decrease for all sufficiently small positive distances, uniformly in direction. This argument also applies on every restricted simplex.

## A game with exactly 158,842,296 ESSs

Number the rows 0 through 3 and columns 0 through 14. Retain $(r,c)$ when bit $2^r$ is set in mask $L_c$. The final column gives a comparison distribution $y$ in units of $1/720$.

| Columns | Mask | Retained rows | Masses in row order |
| --- | ---: | --- | --- |
| 0 through 3 | 14 | 1, 2, 3 | 0, 16, 16, 16 |
| 4 through 6 | 13 | 0, 2, 3 | 16, 0, 16, 16 |
| 7 through 9 | 11 | 0, 1, 3 | 16, 16, 0, 16 |
| 10 through 12 | 7 | 0, 1, 2 | 16, 16, 16, 0 |
| 13 and 14 | 15 | 0, 1, 2, 3 | 18, 10, 10, 10 |

Order the 47 retained cells by increasing $4c+r$. With brackets denoting indicators and $M=16{,}000{,}000$, define

$$A_{(r,c),(s,j)}=[(r,c)=(s,j)]-M([r=s]+[c=j]).$$

Write $R,C$ for the row and column sums of a distribution on these cells. Let $T$ have four entries $1/4$ and $D$ have fifteen entries $1/15$. On the simplex the objective is

$$\|x\|^2-M(\|R\|^2+\|C\|^2)
=\|x\|^2-M(\|R-T\|^2+\|C-D\|^2)+\text{constant}.$$

The verifier checks the matrix is symmetric and integral. It checks that $y$ has exactly the retained support, with row sums $180/720$ and column sums $48/720$.

### Why the support list is exhaustive

At a local maximum $x$ the feasible derivative toward $y$ is nonpositive. Differentiating the centered expression gives

$$M(\|R-T\|^2+\|C-D\|^2)\le \|x\|^2-y^Tx\le 1.$$

Every margin is within $1/4000$ of its target. In the bipartite graph of positive cells all 19 vertices therefore occur. A cycle would allow alternating signs around it, a two-sided feasible direction with zero margin changes and positive quadratic payoff. This excludes cycles.

In any connected component with $a$ rows and $b$ columns the two totals agree, giving

$$|a/4-b/15|\le 19/4000<1/60.$$

The difference is a multiple of $1/60$, hence zero. Coprimality forces $a=4$ and $b=15$. The graph is a tree with 18 edges.

There are at least twelve leaf columns because there are only three edges beyond one per column. A row cannot meet four leaf columns since

$$4(1/15-1/4000)>1/4+1/4000.$$

Thus every row meets exactly three leaf columns. The other three columns each have degree two. Contracting these three paths between rows and dropping the leaf columns gives a tree on the four rows. In particular its three pairs are distinct. The candidate shapes consist of three copies each of masks 1, 2, 4 and 8 and the three pair masks of a row tree. The verifier enumerates every connected triple of row pairs, obtaining 16 trees.

### Proving and counting all labeled supports

The face tests use the complete 60-cell matrix first. Each tree needs just one representative there. The representative assigns masks in order $(1,2,4,8,1,2,4,8,1,2,4,8)$ followed by the three pair masks. The code checks that every adjacent column swap preserves every matrix entry. These swaps generate all column permutations, which transport stationary points, payoff inequalities and tangent forms together. For a permuted support avoiding the deleted cells, restriction to the 47 retained strategies leaves its active face unchanged and discards only inactive inequalities. In particular the argument never requires permuting unequal columns of the reduced matrix as a symmetry of that matrix.

The function `count` processes labeled columns from left to right. Its state stores the partition of the rows into connected components and the number of leaf columns attached to each row. Initially the components are singletons and all counts are zero. A component is encoded by its bit mask at each row in that component.

* Choosing one retained row increments its leaf count if that count is below three.
* Choosing an unordered pair of retained rows joins their components. The rows must be in different components to avoid creating a cycle.

The dictionary adds the previous multiplicity once for each allowed choice, even if different pairs yield the same new partition. By induction this counts partial supports exactly. At most twelve singletons and three merges are possible. After fifteen columns there must be three singletons at every row and one connected component. Conversely each admissible tree placement gives exactly one sequence of choices. This proves that the count includes precisely the supports verified above, with no extra labels on repeated singleton columns.

As a cross-check, fix a row tree and let $D$ be the set of its three pair masks and the four singleton masks. Set $b_d=1$ for pairs and $b_d=3$ for singletons. Counting placements for this tree separately gives the coefficient

$$\left[\prod_{d\in D}X_d^{b_d}\right]
\prod_{j=0}^{14}\left(\sum_{d\in D,\ d\subseteq L_j} X_d\right).$$

Permuting rows 1, 2 and 3 preserves the multiset of allowed masks. Grouping the sixteen coefficient counts by this symmetry gives the following totals.

| Pair masks of one tree | Trees | Supports per tree | Total |
| --- | ---: | ---: | ---: |
| 3, 5, 9 | 1 | 7,459,128 | 7,459,128 |
| 3, 5, 10 | 6 | 9,374,328 | 56,245,968 |
| 3, 6, 10 | 3 | 10,156,896 | 30,470,688 |
| 3, 6, 12 | 6 | 10,777,752 | 64,666,512 |
| All | 16 | | 158,842,296 |

### Exact face verification

Temporarily write $A$ for the full 60-cell matrix. For each of the 16 representative supports $S$, choose the last active index $b$ and let $E$ have columns $e_i-e_b$ for the other active indices. A stationary point $x=e_b+Eu$ satisfies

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

In particular singletons must be endpoints. Every link has at most two singleton members, so linking at one vertex shows the graph of pair members has maximum degree two. An interior pair has one vertex entering, absent from all earlier members, and one leaving, absent from all later members. If there is a singleton, reverse the order if necessary to put it first. The earliest edge of a hypothetical cycle is interior because a singleton precedes it and the rest of the cycle follows it. The other cycle edge at its leaving vertex would then occur later, a contradiction. Thus the pair graph is a forest in that case.

## Counting by weight

Put $N=47$. At depth $p=|P|$ assign each residual member of size $s$ the integer weight

$$W(p,s)=\frac{N!\,s!}{(p+s)!},\qquad 1\le s<N-p.$$

Initially every member has weight $N!$. For $s\ge2$ the identity $sW(p+1,s-1)=W(p,s)$ counts its weight by summing over all its vertex links.

The tables count members of size at least two on $m$ available vertices. For a fixed pair count $e$ we bound their total weight. The ordered table returns all such bounds indexed by $e$, and the general table returns their maximum. Only realizable cases need to be covered. For $m<2$ or $p\ge N-2$ the weight is zero. Otherwise we include $eW(p,2)$ directly. All recursive links increase $p$ and decrease $m$.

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

The ordered table also applies a vertex bound. At a vertex of pair degree $g$, the link of larger members avoids the $g$ neighbors. The incident pairs supply $g$ singleton witnesses. The order passes down even if $g=0$, so the score is the maximum entry of `ordered(p+1,m-1-g,g)`. Sum these scores by the degree calculation below, taking the smaller of this bound and the occurrence bound at depths $p\ge18$. At shallower depths we use just the vertex bound to save time.

### Retaining forbidden edges across several links

The routine `general(p,f)` counts weight on all $m=N-p$ remaining vertices. Besides the graph $G$ of actual pairs, keep a simple graph $F$ of $f$ forbidden pairs. It has two properties.

1. No current member contains an edge of $F$.
2. The link at either endpoint of each edge of $F$ is ordered.

Initially $F$ is empty. We discard it outside depths 21 through 24, which only weakens the requirements. The graphs are disjoint, so $e=|G|\le\min(m,\binom m2-f)$. For $m=3$ only pairs can contribute. Otherwise, for each vertex $v$ let $g,j$ be its degrees in $G,F$, respectively. To bound the contribution from larger members take their link at $v$.

* If $g>0$, the incident pairs become singleton witnesses. If $g=0$ and $j>0$, the second property of $F$ supplies the order. In both cases the larger members in this link avoid all $g+j$ neighbors by incomparability or the first property. Use the maximum of `ordered(p+1,m-1-g-j,g)`. No forbidden edges need to be passed to this ordered calculation.
* If $g=j=0$, use `general(p+1,e+f)`, called `free` in the code. All edges of $G\cup F$ survive. The old prohibitions still hold and incomparability forbids every actual pair in a larger member. Each endpoint of an edge of $G$ had an ordered link because that link included a singleton. For an endpoint of an edge of $F$ we already had an ordered link. Linking there and at $v$ commutes, and an order passes to subfamilies and links. This proves the second property for the whole union.

It follows inductively that $F$ at depth $p=21,22,23,24$ is a union of at most $p-20$ graphs of maximum degree two. Thus $j$ ranges from zero to $J=\min(f,\max(0,2(p-20)))$, inclusive, and `width` is $J+1$. Outside these depths $f=0$ after discarding. This argument uses all surviving edges together, even if several earlier graphs met at one vertex.

Write $B_{gj}$ for the child bounds just obtained. The degree calculation applies both here and in the ordered recursion with $f=J=0$.

If $u$ vertices have actual degree two then the numbers of vertices of degrees zero, one and two are $m-2e+u$, $2e-2u$ and $u$. We have $\max(0,2e-m)\le u\le e$. A nonempty forest has at least two leaves, reducing the upper endpoint to $e-1$. The same reduction applies to any simple graph with one or two edges.

For integers $r,d$ with $d>0$ put $H_g=\max_j(dB_{gj}-rj)$ over the allowed range $0\le j\le J$. Since the forbidden degrees sum to $2f$, the weight beyond pairs is bounded by

$$\left\lfloor\frac{(m-2e)H_0+2eH_1+u(H_0-2H_1+H_2)+2fr}{d}\right\rfloor.$$

Take the larger endpoint value in $u$. The function `allocation` tries zero and the slope between the two endpoints of each score row for $r/d$ and takes the smallest bound. Each choice is valid separately. The ordered table uses $f=0$ and the same degree calculation.

## A sign restriction on triples

The additional bound in `sharp` is used at depths 20 through 24 with $m=N-p$ and $e\ge3$. We work in the current simplex after linking, so a pair or triple means a residual missing set. Call vertices incident to the pair graph $G$ nonisolates. Only the counted members are needed here.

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

For any subset of $\{2,\ldots,h\}$ satisfying the exclusions, use $n_l=l$ on the subset and $n_l=l+1$ elsewhere. Discard patterns with a requirement exceeding $P$. In particular if $h=P$, saturation at $h$ is mandatory. The real saturation pattern occurs among the retained cases, with $D_l\ge n_l$. Every one of those $D_l$ neighbors has value greater than the absolute value of negative number $l$.

Apply the partner count and forest argument separately at each nonisolate. The resulting caps on nonexceptional triple counts are

$$r_l=m-2-n_l\quad\text{for negative rank }l,\qquad
r'_u=\max(0,c-1+|\{l:n_l<u\}|)\quad\text{for nonnegative rank }u.$$

Indeed the negative has at most $m-1-n_l$ partners. The nonnegative has at most $c+|\{l:n_l<u\}|$. The recurrence below optimizes over the patterns without listing them.

### Pricing the individual limits with and without leaves

Use $r_v$ for each nonisolate's cap on nonexceptional triples and $k_v$ for the total number of triples through it. Let $D$ be the number of isolates with positive diagonal. The exceptional triples imply

$$\sum_{v\text{ nonisolated}}\max(0,k_v-r_v)\le 3a+4D.$$

Indeed each leaf can account for one exceptional triple contributing at most three incidences. Each positive-diagonal isolate accounts for at most two, each with at most two nonisolated vertices. Degree-two vertices cannot have exceptional triples at their own endpoints.

Put $Z=W(p+1,2)$. Choose $t=Z$ when $a=0$ and $t=\lfloor 3Z/4\rfloor$ otherwise. For $f=0$ use $w=0$. Otherwise try $w=\lfloor iZ/20\rfloor$ for $i=10,11,12,13,14,15$. Any one choice works independently.

For $g=1,2$ and $0\le j\le J$, let $R_{gj}(k)$ denote entry $k$ of `ordered(p+1,m-1-g-j,g)`. Its index counts child pairs, exactly the triples at that vertex. The routine `ranked` computes

$$V_g(r)=\max_{j,k}\big(R_{gj}(k)+wj-t\max(0,k-r)\big)$$

over available indices. With no leaves, `cycle_charge` maximizes $\sum_v V_2(r_v)$ over all permitted patterns. Fix $h$ and first use the baseline $n_l=l+1$ at every rank, even if a final saturation will be mandatory. The negative cap at $l$ is $m-3-l$, and the nonnegative cap at $u$ is

$$\max(0,c-1+\min(h,\max(0,u-2))).$$

A saturation at $l$ raises the negative cap at $l$ by one. If $l<P$ it also raises the nonnegative cap at $u=l+1$ from $c+l-2$ to $c+l-1$, since exactly one more $n_l$ is strictly below $u$. Here $l\ge2$, so clipping does not interfere. All other caps stay fixed. Different saturations affect distinct entries. Let $g_l$ be the sum of the corresponding changes in $V_2$.

Start with $F_{-1}=F_0=0$. The best gain through rank $l$ is $F_l=\max(F_{l-1},F_{l-2}+g_l)$, because taking $l$ excludes $l-1$. At a forbidden rank use only the first term, and at $l=P$ use only the second. The two preceding values are `prev` and `curr` in the loop. Add $F_h$ to the baseline sum and maximize over $h$.

With leaves, use the two lists from `leaf_caps` for each feasible $h,d$. For a list with $l$ leaves, start with the sum of $V_2$ and add the $l$ largest differences $V_1(r)-V_2(r)$ in the list, even when some are negative. Indeed these are the best possible changes when assigning $l$ ranks to leaves. Use $l=d$ on the negatives and $l=a-d$ on the nonnegatives. This permits every actual assignment. Maximize the combined sum over $h,d$. Call the resulting nonisolate bound $H$.

An isolate with $j>0$ has an ordered link by inheritance. An isolate with positive diagonal also has an ordered link, even when $j=0$. For these use the ordered score plus $4t$ to cover possible exceptions. All other isolates have $j=0$ and can use the unrestricted score. Thus a common isolate bound is

$$I=\max\left(\mathrm{free},\max_{0\le j\le J}\left(4t+wj+\max\mathrm{ordered}(p+1,m-1-j,0)\right)\right).$$

On summing, the forbidden degrees contributed $2fw$. The subtractions at nonisolates are at most $t(3a+4D)$, and the $D$ positive-diagonal isolates already supplied $4tD$. Hence the bound beyond pairs is

$$H+3at+cI-2fw.$$

For each degree count take the minimum of the price bounds from `charge_at` and the coarse bound below. The code may stop trying prices once the value including pairs is at most the running maximum, since further minimization cannot change that maximum. Add the pair weight, maximize over degree counts and include the ordered case with at most one positive eigenvalue. The routine `sharp` can skip a degree count if the sum of pair weight and $a\max_j B_{1j}+b\max_j B_{2j}+c\max_j B_{0j}$ is already covered by its running maximum. This coarse bound allows every vertex its best forbidden degree independently.

Finally `general` takes the smaller of the original degree bound and this refinement for each eligible pair count, then the maximum over pair counts. It skips the refinement when the original bound is already covered by an earlier count. All calls to child links increase depth, and the same-depth ordered case uses only the separate ordered recursion.

## Root calculation

A maximum of full support is the only maximum by strict concavity. Otherwise remove the $b$ singleton members and their vertices. Incomparability ensures that all other members avoid those vertices. Use `general(0)` when $b=0$ and the maximum of `ordered(0,47-b,b)` with the retained witnesses when $b=1,2$. Divide by $47!$, round down and add $b$.

| Singletons | Bound including singletons |
| --- | ---: |
| 0 | 2,231,856,018,358 |
| 1 | 779,177,054,360 |
| 2 | 470,277,806,484 |

Before rounding the zero-singleton value is $83{,}262{,}736{,}548{,}896{,}846{,}693/37{,}306{,}500$. These cases exhaust all possibilities. The upper argument uses strict negative curvature on the active face, nonpositive inward derivatives and positivity along displacements between distinct maxima. Equal inactive payoffs are allowed throughout.

## Credits

The grid construction follows [jaykobdetar #53](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/53). The margin estimate, tree classification, face checks and ordered exchange use [#957](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/957). The separation, subset prices and joint degree method build on [#958](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/958) and [#960](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/960). The incomplete grids use [#962](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/962) and [#964](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/964). The sign restriction comes from [#963](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/963), the first and last large member calculation from [#967](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/967) and the degree split from [#968](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/968).

The proof and verifier adapt the order 38 certificate [#970](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/970), the row reward and exchange savings of [#969](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/969), and the cycle profiles of [#972](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/972). The order-40 proof and verifier [#973](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/973) are a basis of the upper bound, including inherited orders, accumulated forbidden edges and leaf assignments by rank. Order 41 is treated in [#974](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/974). The order-42 certificate [#975](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/975), order-43 certificate [#977](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/977) and order-44 certificate [#978](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/978) precede the supplied order-45 proof and verifier [#980](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/980), which are the direct basis for this certificate. The related order-46 result [#981](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/981) also counts supports via row components. The construction changes the column masks and comparison distribution. The verifier counts all row trees together and uses a recurrence for the cycle incidence bounds.

The proof builds on the grid and joint degree work in [#954](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/954) and [#953](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/953), the singleton forest argument in [#919](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/919), and the earlier link bounds in [#914](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/914). The finite series includes #879 for geometric exclusions, #881 for forbidden pairs, #883 for surviving edges, #888 for degree allocation and refinements in #889, #891, #893, #896, #899, #903, #905, #907, #909 and #911. Other finite constructions include #183, #272, #684 and #932. Related growth work includes #350, #380, #420, #445, #462, #483, #572, #592, #605, #613, #627, #637, #693, #736 and [#952](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/952).

## Replay and cross-checks

Run `python -I run.py` with Python 3.12. The verifier uses only standard library modules and integer arithmetic. It reads no external data. Its only output is the content of `claim.json`.

```json
{"interval": ["158842296", "2231856018358"]}
```

The independent coefficient calculation above reproduced the component count. A rational solve of $-A_{SS}u=\mathbf{1}$ followed by normalization on all sixteen full-grid representatives gave minimum active mass and minimum inactive payoff gap both above $1/61$. An upper calculation with explicit enumeration of saturation patterns and without the running-maximum shortcuts in `sharp` and `general` reproduced the unrounded zero-singleton value and all three integer bounds.

The offline one-CPU Docker replay on image `lts-biology-run:ba0c7bb96b07` with a read-only filesystem and only `run.py` mounted took 8.75 seconds including launch. Its stdout matched `claim.json` byte for byte. A separate timed run in the same sandbox on Python 3.12.16 used 2.629 CPU seconds and 22,268 KiB peak process RSS through both calculations. Through the lower bound it used 0.155 CPU seconds and 12,156 KiB peak RSS. Both `-O` and `-OO` exited with status 1 and empty stdout.
