# Finite ESS bounds for 38 strategies

For the [maximum ESS problem](https://lefttosolve.com/biology/p/max-number-of-ess), let $U_{38}$ denote the maximum number of strict local maxima of $x^TAx$ on the probability simplex over rational symmetric matrices of order 38. We prove

$$4{,}155{,}660 \le U_{38} \le 5{,}999{,}768{,}314.$$

The lower endpoint is the exact count for the game below. It satisfies $4{,}155{,}660^{24}>15{,}120^{38}$ by direct integer comparison. The upper endpoint holds for every real symmetric game, including games with inactive payoff ties. It cuts the Sperner bound $\binom{38}{19}=35{,}345{,}263{,}800$ by **83.03 percent** rounded to two decimal places. The exact value of $U_{38}$ remains open.

The proof uses 16 exact face tests and counts supports by multiplying one factor for each labeled column. The six deleted cells leave unequal row lengths, so we balance the margins with a nonuniform last column and count each row tree separately. For the upper bound we use the order 36 sign and forest argument with triple prices in units of one twenty-fifth of a child pair weight, rounded down. All computations in the certificate use integers.

## A game with exactly 4,155,660 ESSs

Number the rows of a four by eleven grid from 0 to 3. In column $c$ keep the rows specified by bits $2^r$ in mask $L_c$. We also specify a comparison distribution $y$ to classify all possible supports.

| Columns | Mask | Retained rows | Masses in row order, in units of 1/132 |
| --- | ---: | --- | --- |
| 0, 1 | 7 | 0, 1, 2 | 4, 4, 4, 0 |
| 2, 3 | 11 | 0, 1, 3 | 4, 4, 0, 4 |
| 4 | 13 | 0, 2, 3 | 4, 0, 4, 4 |
| 5 | 14 | 1, 2, 3 | 0, 4, 4, 4 |
| 6, 7, 8, 9 | 15 | 0, 1, 2, 3 | 3, 3, 3, 3 |
| 10 | 15 | 0, 1, 2, 3 | 1, 1, 5, 5 |

Order the 38 retained cells by increasing $4c+r$. With $M=10^6$, the entry for any two cells is

$$A_{(r,c),(s,d)}=[(r,c)=(s,d)]-M([r=s]+[c=d]).$$

Brackets denote indicators. This specifies the full symmetric integer matrix. The verifier checks that the comparison distribution has row totals $33/132=1/4$ and column totals $12/132=1/11$.

### Why every maximum has one of sixteen shapes

Write $R,C$ for the row and column totals of a local maximum $x$. Its payoff is $\|x\|^2-M(\|R\|^2+\|C\|^2)$. Taking the feasible derivative toward $y$ gives $(y-x)^TAx\le0$, so

$$M\left(\sum_r(R_r-1/4)^2+\sum_c(C_c-1/11)^2\right)
\le \|x\|^2-y^Tx\le 1.$$

Each margin is within $1/1000$ of uniform. Draw an edge from row to column for each cell of positive mass. All vertices occur. A cycle would give a feasible two-sided direction with alternating signs around it. Its margins vanish and its quadratic payoff is strictly positive, impossible at a local maximum.

A connected component with $a$ rows and $b$ columns has the same total mass on both sides. Thus $|a/4-b/11|\le 15/1000<1/44$. Coprimality forces $a=4,b=11$. The graph is a spanning tree with 14 edges. At least eight columns are leaves since there are only three edges beyond one per column. Three leaves on a common row are impossible because their combined mass is at least $3(1/11-1/1000)>1/4+1/1000$. Thus there are exactly two leaves per row and the other three columns each join two rows. Contracting these three columns gives a tree on four rows.

There are 16 choices for this last tree. Choose three distinct pairs of rows whose union covers all four rows. A cycle would be a triangle missing the fourth row. Each tree determines the multiset of column masks, with two copies each of 1, 2, 4 and 8, plus one copy of each of its three pair masks.

### Proving and counting all labeled supports

The face tests use the complete 44-cell matrix first. Each tree needs just one representative there. The code checks that every adjacent column swap preserves every matrix entry. These swaps generate all column permutations, which transport stationary points, payoff inequalities and tangent forms together. For a permuted support avoiding the deleted cells, restriction to the 38 retained strategies leaves its active face unchanged and discards only inactive inequalities. In particular the argument never requires permuting unequal columns of the reduced matrix as a symmetry of that matrix.

For each tree let $D$ be its seven distinct masks and $b_d$ their prescribed multiplicities. If column $j$ has allowed mask $L_j$, its choices are $d\in D$ with $d\subseteq L_j$. The number of distinct supports is the coefficient

$$\left[\prod_{d\in D}X_d^{b_d}\right]
\prod_{j=0}^{10}\left(\sum_{d\in D,\ d\subseteq L_j} X_d\right).$$

In `count`, after each column the dictionary counts choices by the vector of used multiplicities. Multiplying by the next factor increments one coordinate and adds the previous count. Counts above target can be discarded since exponents never decrease. The two copies of a singleton carry no labels. Each choice specifies exactly one support and the three pair columns recover its tree, so different trees cannot overlap.

There are four stars and twelve paths. Permutations within the two row groups $\{0,1\}$ and $\{2,3\}$ preserve the multiset of allowed masks. The table gives an example of each resulting type by its three pair masks. The verifier evaluates all sixteen coefficients directly.

| Pair masks of one tree | Trees | Supports per tree | Total |
| --- | ---: | ---: | ---: |
| 5, 6, 12 | 2 | 208,890 | 417,780 |
| 5, 10, 12 | 2 | 222,630 | 445,260 |
| 3, 5, 12 | 4 | 257,130 | 1,028,520 |
| 5, 6, 9 | 4 | 264,240 | 1,056,960 |
| 3, 5, 9 | 2 | 297,720 | 595,440 |
| 3, 5, 10 | 2 | 305,850 | 611,700 |
| All | 16 | | 4,155,660 |

### Exact face verification

Temporarily write $A$ for the full 44-cell matrix. For each of the 16 representative supports $S$, choose the last active index $b$ and let $E$ have columns $e_i-e_b$ for the other active indices. A stationary point $x=e_b+Eu$ satisfies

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

Put $N=38$. At depth $p=|P|$ assign each residual member of size $s$ the integer weight

$$W(p,s)=\frac{N!\,s!}{(p+s)!},\qquad 1\le s<N-p.$$

Initially every member has weight $N!$. For $s\ge2$ the identity $sW(p+1,s-1)=W(p,s)$ counts its weight by summing over all its vertex links.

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

### Charging the first and last large members

Call members of size at least three large. The first large member can use the full first-occurrence count for every subset size. The last large member can likewise use the full last-occurrence count. For $r\ge2$ we can simply record occurrences among large members only. The original first and last claims remain valid, and an entire large member occurs only once by incomparability.

For $r=1$ the budget is only $k$, so we need a separate argument. Give each of the $k$ initial vertices its own slot, and let the entering vertex inherit the slot of the leaving vertex at each selected exchange. Use first and last occurrences of slots among large members. A vertex claimed as first by separation cannot have entered at a preceding selected pair, since that pair would already contain it. Thus it is the original occupant of its slot, and this is the first large member using that slot. Reversing the exchanges proves the last claim. At the first large member all its slots are new, even if some have already changed occupants. At the last large member all its slots are used for the last time.

For the first large member of size $s$, this gives at least $U(s,0,r)$ charges for each $r$, including the last occurrence of the whole set when $r=s$. Reverse first and last at the other end. In doubled weight units the surplus at each end is therefore at least

$$E=\min_{3\le s\le L}\left(\sum_r t_r U(s,0,r)-2W(p,s)\right)\ge0.$$

With at least two large members the surplus is at least $2E$, so their total weight is at most $\sum_r D_rt_r-E$. With at most one, use $W(p,3)$ because $W(p,s)$ is nonincreasing in $s$. The code takes the larger of these bounds for $L\ge3$ and zero otherwise.

The ordered table also applies a vertex bound. At a vertex of pair degree $g$, the link of larger members avoids the $g$ neighbors. The incident pairs supply $g$ singleton witnesses. The order passes down even if $g=0$, so the score is the maximum entry of `ordered(p+1,m-1-g,g)`. Sum these scores by the degree calculation below, taking the smaller of this bound and the occurrence bound.

### Forbidden edges and joint degrees

The table `general(p,m,f)` requires no order. A graph $F$ of $f$ forbidden edges has maximum degree two. No member contains such an edge. Forgetting edges only enlarges the class being bounded. The verifier discards $F$ outside depths 17, 18 and 19. The actual pairs form a graph $G$ disjoint from $F$, so $e\le\min(m,\binom m2-f)$. If $m<3$, or $m=3$ with any edge of either graph, or $p=N-3$, no larger member is possible.

For a vertex with degrees $g$ in $G$ and $j$ in $F$, take the link of the larger members. Delete its neighbors in both graphs from the available list, leaving $m-1-g-j$ vertices. For $g>0$ use the ordered table with $g$ witnesses. For $g=0$ at least $e-2j$ edges of $G$ and $f-2j$ edges of $F$ survive, since every removed edge meets one of the $j$ neighbors. Surviving actual pairs are forbidden by incomparability. Use the general table retaining $\max(0,e-2j,f-2j)$ forbidden edges from the better graph. Maximize each child table over its pair count to get the score $B_{gj}$.

If $u$ vertices have actual degree two then the numbers of vertices of degrees zero, one and two are $m-2e+u$, $2e-2u$ and $u$. We have $\max(0,2e-m)\le u\le e$. A nonempty forest has at least two leaves, reducing the upper endpoint to $e-1$. The same reduction applies to any simple graph with one or two edges.

For integers $r,d$ with $d>0$ put $H_g=\max_j(dB_{gj}-rj)$ over the allowed range $0\le j\le\min(f,2,m-1-g)$. Since the forbidden degrees sum to $2f$, the weight beyond pairs is bounded by

$$\left\lfloor\frac{(m-2e)H_0+2eH_1+u(H_0-2H_1+H_2)+2fr}{d}\right\rfloor.$$

Take the larger endpoint value in $u$. The function `allocation` tries zero and every chord slope within each score row for $r/d$ and takes the smallest bound. Each choice is valid separately. The ordered table uses $f=0$ and the same degree calculation.

## A sign restriction on triples

The additional bound in `sharp` is used at depths 16 through 19 with $m=N-p$ and $e\ge3$. We work in the current simplex after linking, so a pair or triple means a residual missing set. Call vertices incident to the pair graph $G$ nonisolates. Only the counted members are needed here.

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

Let $a,b,c$ count vertices of degree one, two and zero in $G$. The routine `limits` enumerates $b$ as in the degree calculation, with $a=2(e-b)$ and $c=m-a-b$.

Among nonisolates, let $h$ have $q_i<0$ and let $P=a+b-h$ have $q_i\ge0$. Every edge has a positive sum, so the latter vertices meet every edge. Their total degree is at most $\min(2P,P+b)$, which must therefore be at least $e$.

Rank the negatives by decreasing absolute value and the nonnegatives by decreasing value. Break ties arbitrarily. Let $d$ of the $h$ negatives be leaves. Then $\max(0,h-b)\le d\le\min(a,h)$, and $H=b-(h-d)$ nonnegatives have degree two.

For the first $l$ negatives, the sum of degrees is at least $E_l=l+\max(0,l-d)$. Each neighbor must have value strictly above the absolute value of negative number $l$. If $l>d$, some negative in this prefix has two distinct neighbors. Each neighbor serves at most two edges, and only $H$ of the possible neighbors can serve a second edge. Consequently at least

$$n_l=\max\left(1+[l>d],\left\lceil E_l/2\right\rceil,E_l-H\right)$$

nonnegatives exceed this threshold. These lower bounds are nondecreasing, so checking $n_h\le P$ suffices when $h>0$.

By the claim, in nonexceptional triples the possible partners of negative number $l$ are limited to the other negatives, the last $P-n_l$ nonnegatives and the isolates. Nonnegative number $r$ can use only negatives with $n_l<r$ and the isolates. The code forms these respective bounds on partner counts,

$$h-1+P-n_l+c,\qquad |\{l:n_l<r\}|+c.$$

For each nonisolate, the triples through it give edges in a forest in its link because it has a singleton witness. Restricting to nonexceptional triples preserves the forest. With at most $z$ partners this gives at most $\max(0,z-1)$ edges. Sum over nonisolates and maximize over the sign counts. Add $3a$ to cover exceptional triples charged to degree-one vertices. Call the result $L$. If $D$ isolates have positive diagonal, at most $2D$ more exceptional triples need counting, each incident to at most two nonisolates. Thus the sum of all triple counts over nonisolates is at most $L+4D$.

### Pricing triple incidences together with forbidden degrees

Fix $a,b,c,L$. At degrees $g=1,2$ and forbidden degree $j$, use the same ordered child row as before but replace its score by $\max_k(\text{row}_k-tk)$, with $t\ge0$. Its pair count $k$ is precisely the number of triples through that vertex. At $g=0$ use the larger of the general child score and the ordered child maximum with zero witnesses plus $4t$. This second option covers an isolate with positive diagonal, whose link has an order. Adding $tL$ to the sum of the modified scores covers the original link weights by the preceding inequality.

For these three score rows $S_{gj}$ put $H_g=\max_j(S_{gj}+wj)$ for any integer $w$. The resulting bound beyond pairs is

$$tL+aH_1+bH_2+cH_0-2fw.$$

Here $j$ ranges from zero through $\min(f,2)$. The code tries $t=\lfloor iW(p+1,2)/25\rfloor$ for $i\in\{0,8,9,10,11,12,13,14,15,16\}$, and $w=0$ and the rounded-down negative chord slopes within the rows. Every choice gives a bound. For each degree count take the minimum, then maximize across counts and include the pair weight. Take the larger of this result and the case with at most one positive eigenvalue. Finally `general` takes the smaller of this bound and its original bound. All recursive calls to child links increase depth. The call to the ordered case at the same depth uses only the separate ordered recursion.

## Root calculation

A maximum of full support is the only maximum by strict concavity. Otherwise remove $b$ singleton members and their vertices. Incomparability ensures that the remaining members avoid those vertices. Use `general` at $b=0$ and `ordered` with the retained witnesses at $b=1,2$. Maximize over pair counts, divide by $38!$, round down and add $b$.

| Singletons | Bound including singletons |
| --- | ---: |
| 0 | 5,999,768,314 |
| 1 | 428,633,859 |
| 2 | 242,573,880 |

The zero-singleton value before rounding is $13{,}649{,}472{,}914{,}838/2275$. These cases exhaust the possibilities. The upper proof uses negative curvature on active faces, nonpositive inward derivatives and positivity along segments between distinct maxima. Equal payoffs at inactive coordinates are allowed throughout.

## Construction search and checks

In a separate search I enumerated all 746 sorted lists of eleven nonempty four-bit masks with 38 set bits in total. Choosing a lexicographically least representative under row permutations left 59 cases. For each choice of three columns for pairs I multiplied the number of allowed ordered assignments of three distinct edges covering the rows by the number of allowed assignments of the eight remaining columns to rows with multiplicities $(2,2,2,2)$. Summing over choices and maximizing over the 59 lists gave 4,155,660. This comparison concerns only the four by eleven deletion family. The certificate does not depend on search optimality.

As an independent count I processed columns in order, tracking the number of singleton copies remaining at each row and the connected components of the partial row graph. A pair must merge distinct components. The resulting count was again 4,155,660. Rational elimination of $-A_{SS}u=\mathbf 1$ on each full-grid representative gave, after normalization, minimum active mass and minimum inactive payoff gap both above $1/45$.

A separate upper calculation used complementary binomial coefficients for the occurrence costs. It enumerated the counts of degree-two vertices and used dynamic programming on total forbidden degree in place of the chord bounds. Using the same sign limits and triple prices, it reproduced all three root integers.

## Credits

The grid construction follows [jaykobdetar #53](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/53). The margin estimate, tree classification, exact face check and ordered exchange follow [#957](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/957). The order 33 proof adapted the separation, subset prices and joint degree calculation from [#958](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/958) using the compact order 31 implementation [#960](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/960). The incomplete grid search builds on [#962](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/962) and [#964](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/964). The sign restriction, incidence calculation and verifier structure come from [#963](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/963). The order 35 certificate [#967](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/967) supplied the first and last large member argument and its implementation. The companion order 36 certificate is the immediate source for the proof and verifier, including the split by degree among negative coordinates. Here we use its degree split and the column recurrence from #964 at order 38.

The proof builds on the grid and joint degree work in [#954](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/954) and [#953](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/953), the singleton forest argument in [#919](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/919), and the earlier link bounds in [#914](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/914). The finite series includes #879 for geometric exclusions, #881 for forbidden pairs, #883 for surviving edges, #888 for degree allocation and refinements in #889, #891, #893, #896, #899, #903, #905, #907, #909 and #911. Other finite constructions include #183, #272, #684 and #932. Related growth work includes #350, #380, #420, #445, #462, #483, #572, #592, #605, #613, #627, #637, #693, #736 and [#952](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/952).

## Replay

Run `python -I run.py` with Python 3.12. The verifier reads no data files. Its only output line matches `claim.json` byte for byte.

```json
{"interval": ["4155660", "5999768314"]}
```

The offline image `lts-biology-run:ba0c7bb96b07` with one CPU, a read-only filesystem and only `run.py` mounted took 4.09 seconds including launch. A separate instrumented replay on Python 3.12.16 used 2.07 CPU seconds and 12,800 KiB peak process RSS. Both `-O` and `-OO` exited with status 1 and empty stdout.
